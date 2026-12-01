"""The cell-type name columns: the join the munges make and the rewrite of a finished file.

Run: cd scripts && python -m pytest test_cell_type_names.py
"""

import gzip
import subprocess

import polars as pl
import pytest

from add_cell_type_names import add_names
from peak_utils import (
    CELL_TYPE_LABELS,
    CELL_TYPE_NAME_COLUMNS,
    OPEN_CHROMATIN_COLUMNS,
    add_cell_type_names,
    cell_type_names,
)

LABELS = (
    "resource\tcell_type\tname\tcontext\texclude\tsource\n"
    "atlas_a\tc1\tMicroglia\tadult brain\t\tpaper A\n"
    "atlas_a\tc2\tDoublets\tadult brain\tdoublets\tpaper A\n"
    "atlas_b\tc1\tCardiomyocytes\tfetal heart\t\tpaper B\n"
)


@pytest.fixture
def labels(tmp_path):
    path = tmp_path / "labels.tsv"
    path.write_text(LABELS)
    return path


def test_names_are_taken_from_the_rows_of_one_resource(labels):
    df = pl.DataFrame({"cell_type": ["c1", "c2", "c9", None]})

    out = add_cell_type_names(df, "atlas_a", labels)

    assert out.columns == ["cell_type", *CELL_TYPE_NAME_COLUMNS]
    assert out.rows() == [
        ("c1", "Microglia", "adult brain"),
        ("c2", "Doublets", "adult brain"),
        ("c9", None, None),
        (None, None, None),
    ]


def test_a_resource_without_rows_gets_null_columns(labels):
    out = add_cell_type_names(pl.DataFrame({"cell_type": ["c1"]}), "atlas_z", labels)

    assert out.rows() == [("c1", None, None)]
    assert out.schema[CELL_TYPE_NAME_COLUMNS[0]] == pl.Utf8


def test_a_lazy_frame_stays_lazy(labels):
    out = add_cell_type_names(pl.LazyFrame({"cell_type": ["c1"]}), "atlas_b", labels)

    assert isinstance(out, pl.LazyFrame)
    assert out.collect().rows() == [("c1", "Cardiomyocytes", "fetal heart")]


def test_a_label_listed_twice_is_refused(labels):
    labels.write_text(LABELS + "atlas_a\tc1\tMicroglia again\tadult brain\t\tpaper A\n")

    with pytest.raises(ValueError, match="more than once"):
        cell_type_names("atlas_a", labels)


def test_the_committed_table_has_one_row_per_label_and_a_name_on_each():
    table = pl.read_csv(CELL_TYPE_LABELS, separator="\t", infer_schema_length=0)

    assert table.columns == ["resource", "cell_type", "name", "context", "exclude", "source"]
    assert not table.select(pl.struct("resource", "cell_type").is_duplicated().any()).item()
    assert table.filter(pl.col("name").is_null() | pl.col("context").is_null()).height == 0
    # the doublet cluster is kept in the files and named, not dropped
    doublets = table.filter(pl.col("cell_type") == "corces_2020.Cluster18").row(0, named=True)
    assert doublets["name"] == "Doublets" and doublets["exclude"]


def _write_munged(path, columns, rows):
    body = "".join("\t".join(r) + "\n" for r in rows)
    with open(path, "wb") as fh:
        subprocess.run(["bgzip", "-c"], input=("#" + "\t".join(columns) + "\n" + body).encode(), stdout=fh, check=True)


def _read(path):
    with gzip.open(path, "rt") as fh:
        return [line.rstrip("\n").split("\t") for line in fh]


def _row(chrom, start, cell_type):
    base = OPEN_CHROMATIN_COLUMNS[: -len(CELL_TYPE_NAME_COLUMNS)]
    values = {"chrom": chrom, "start": start, "end": str(int(start) + 500), "cell_type": cell_type}
    return [values.get(c, "NA") for c in base]


def test_rewrite_appends_the_columns_and_keeps_rows_and_index(tmp_path):
    base = OPEN_CHROMATIN_COLUMNS[: -len(CELL_TYPE_NAME_COLUMNS)]
    rows = [_row("1", "100", "corces_2020.Cluster18"), _row("1", "100", "domcke_2020.x"), _row("23", "900", "NA")]
    src, dst = tmp_path / "in.tsv.gz", tmp_path / "out.tsv.gz"
    _write_munged(src, base, rows)

    seen = add_names(str(src), str(dst), "open_chromatin", "marderstein")

    out = _read(dst)
    assert out[0] == ["#chrom", *OPEN_CHROMATIN_COLUMNS[1:]]
    assert [r[: len(base)] for r in out[1:]] == rows
    assert [r[len(base):] for r in out[1:]] == [["Doublets", "adult brain"], ["NA", "NA"], ["NA", "NA"]]
    assert seen[("corces_2020.Cluster18", True)] == 1 and seen[("NA", False)] == 1
    # the interval index answers an overlap that a point index on start would miss
    hit = subprocess.run(["tabix", str(dst), "23:1000-1000"], capture_output=True, text=True, check=True).stdout
    assert hit.startswith("23\t900\t1400")


def test_rewrite_replaces_columns_that_are_already_there(tmp_path):
    rows = [_row("1", "100", "corces_2020.Cluster18") + ["stale name", "stale context"]]
    src, dst = tmp_path / "in.tsv.gz", tmp_path / "out.tsv.gz"
    _write_munged(src, OPEN_CHROMATIN_COLUMNS, rows)

    add_names(str(src), str(dst), "open_chromatin", "marderstein")

    assert _read(dst)[1][-2:] == ["Doublets", "adult brain"]


def test_rewrite_refuses_a_file_of_another_layout(tmp_path):
    src = tmp_path / "in.tsv.gz"
    _write_munged(src, ["chrom", "pos", "ref", "alt"], [["1", "100", "A", "G"]])

    with pytest.raises(ValueError, match="not a open_chromatin file"):
        add_names(str(src), str(tmp_path / "out.tsv.gz"), "open_chromatin", "marderstein")
