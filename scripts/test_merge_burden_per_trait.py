"""merge_burden_per_trait.py: per-trait gene burden files back into one gene-indexed file.

Run: cd scripts && python -m pytest test_merge_burden_per_trait.py
"""

import gzip
import subprocess
import sys

import pytest

import merge_burden_per_trait

HEADER = "#dataset\ttrait\tgene\tgene_id\tgene_chr\tgene_start_pos\tgene_end_pos\tannotation\tmlog10p_burden\tbeta\tse\ttotal_variants\ttotal_variants_pheno\tn_cases\tn_controls\ttrait_original\tflags"


def _row(trait, gene, chrom, start, annotation, mlog10p):
    return "\t".join(
        ["demo", trait.upper(), gene, f"ENSG{start}", str(chrom), str(start), str(start + 1000),
         annotation, str(mlog10p), "1.0e-01", "1.0e-02", "5", "5", "10", "90", trait, "NA"]
    )


def _write_trait(directory, trait, rows):
    path = directory / f"{trait}.tsv.gz"
    with open(path, "wb") as fh:
        subprocess.run(["bgzip", "-c"], input=(HEADER + "\n" + "\n".join(rows) + "\n").encode(), stdout=fh, check=True)
    subprocess.run(["tabix", "-s5", "-b6", "-e6", str(path)], check=True)


def _run(monkeypatch, *argv):
    monkeypatch.setattr(sys, "argv", ["merge_burden_per_trait.py", *argv])
    merge_burden_per_trait.main()


@pytest.fixture
def per_trait(tmp_path):
    directory = tmp_path / "per_trait"
    directory.mkdir()
    # chromosome 10 sorts before 2 as text and after it as a number; gene B starts before gene A
    _write_trait(directory, "t2", [
        _row("t2", "B", 2, 500, "pLoF", 0.2),
        _row("t2", "A", 2, 9000, "pLoF", 7.5),
        _row("t2", "C", 10, 100, "pLoF", 0.1),
    ])
    _write_trait(directory, "t1", [
        _row("t1", "B", 2, 500, "pLoF", 5.0),
        _row("t1", "A", 2, 9000, "missense|LC", 0.3),
        _row("t1", "A", 2, 9000, "pLoF", 0.4),
        _row("t1", "X", 23, 77, "pLoF", 1.1),
    ])
    return directory


def test_every_row_lands_once_in_locus_then_trait_order(tmp_path, per_trait, monkeypatch):
    out = tmp_path / "combined.tsv.gz"

    _run(monkeypatch, "--input-dir", str(per_trait), "--output", str(out), "--expect-rows", "7")

    with gzip.open(out, "rt") as fh:
        lines = fh.read().splitlines()
    assert lines[0] == HEADER
    keys = [(f[4], f[5], f[15], f[7]) for f in (line.split("\t") for line in lines[1:])]
    assert keys == [
        ("2", "500", "t1", "pLoF"),
        ("2", "500", "t2", "pLoF"),
        ("2", "9000", "t1", "missense|LC"),
        ("2", "9000", "t1", "pLoF"),
        ("2", "9000", "t2", "pLoF"),
        ("10", "100", "t2", "pLoF"),
        ("23", "77", "t1", "pLoF"),
    ]


def test_a_gene_point_query_returns_its_rows_from_every_trait(tmp_path, per_trait, monkeypatch):
    out = tmp_path / "combined.tsv.gz"
    _run(monkeypatch, "--input-dir", str(per_trait), "--output", str(out))

    hit = subprocess.run(["tabix", str(out), "2:9000-9000"], capture_output=True, text=True, check=True).stdout

    rows = [line.split("\t") for line in hit.splitlines()]
    assert {r[2] for r in rows} == {"A"}
    # the sub-threshold rows are the point of the file
    assert sorted(float(r[8]) for r in rows) == [0.3, 0.4, 7.5]


def test_a_row_count_other_than_expected_fails(tmp_path, per_trait, monkeypatch):
    with pytest.raises(SystemExit, match="expected 8 rows, merged 7"):
        _run(monkeypatch, "--input-dir", str(per_trait), "--output", str(tmp_path / "c.tsv.gz"), "--expect-rows", "8")


def test_inputs_with_different_headers_are_refused(tmp_path, per_trait, monkeypatch):
    path = per_trait / "t3.tsv.gz"
    with open(path, "wb") as fh:
        subprocess.run(["bgzip", "-c"], input=(HEADER + "\textra\n").encode(), stdout=fh, check=True)
    subprocess.run(["tabix", "-s5", "-b6", "-e6", str(path)], check=True)

    with pytest.raises(SystemExit, match="different header"):
        _run(monkeypatch, "--input-dir", str(per_trait), "--output", str(tmp_path / "c.tsv.gz"))
