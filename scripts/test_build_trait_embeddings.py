"""Offline tests of `build_trait_embeddings.py`: name normalisation, the trait table rules, the
reuse decision and the vector assembly of an incremental build, the pointer, and two builds end
to end (the second from the first) with a stand-in for the ONNX model."""

import hashlib
import json

import numpy as np
import pytest

import build_trait_embeddings as bte

DIM = 8


class FakeEmbedder:
    def __init__(self):
        self.embedded: list[str] = []

    def __call__(self, names):
        self.embedded.extend(names)
        out = np.array([
            np.random.default_rng(int.from_bytes(hashlib.sha256(n.encode()).digest()[:8], "big")).standard_normal(DIM)
            for n in names
        ])
        return (out / np.linalg.norm(out, axis=1, keepdims=True)).astype(np.float16)


@pytest.mark.parametrize("raw,expected", [
    ("Type_2_diabetes", "Type 2 diabetes"),
    ("  LDL   cholesterol\t(direct) ", "LDL cholesterol (direct)"),
    ("Crohn's disease", "Crohn's disease"),
    ("IBD", "IBD"),
    ("_ _", ""),
])
def test_normalise(raw, expected):
    assert bte.normalise(raw) == expected


def test_clean_traits_keeps_one_row_per_trait_and_names_the_nameless():
    rows = [
        {"resource": "a", "phenotype_code": "X", "phenotype_string": "First", "trait_type": "binary"},
        {"resource": "a", "phenotype_code": "X", "phenotype_string": "Second version", "trait_type": "binary"},
        {"resource": "b", "phenotype_code": "X", "phenotype_string": "First", "trait_type": None},
        {"resource": "a", "phenotype_code": "NO_NAME", "phenotype_string": "", "trait_type": "quantitative"},
        {"resource": "a", "phenotype_code": "", "phenotype_string": "orphan", "trait_type": ""},
        {"resource": "a", "phenotype_code": "T", "phenotype_string": "has\ta tab", "trait_type": ""},
    ]
    traits, dropped = bte.clean_traits(rows)
    assert [(t["resource"], t["phenotype_code"], t["phenotype_string"], t["trait_type"]) for t in traits] == [
        ("a", "X", "First", "binary"),
        ("b", "X", "First", ""),
        ("a", "NO_NAME", "NO_NAME", "quantitative"),
        ("a", "T", "has a tab", ""),
    ]
    assert dropped == {"duplicate_trait": 1, "no_phenotype_code": 1}


def test_index_names_shares_a_row_between_traits_with_one_normalised_name():
    traits = [
        {"phenotype_string": "LDL_cholesterol"}, {"phenotype_string": "Asthma"},
        {"phenotype_string": "LDL  cholesterol"}, {"phenotype_string": "asthma"},
    ]
    assert bte.index_names(traits) == ["Asthma", "LDL cholesterol", "asthma"]
    assert [t["name_index"] for t in traits] == [1, 0, 1, 2]


MODEL = {"model_sha256": "m", "tokenizer_sha256": "t", "pooling": "cls", "max_tokens": 512}


def previous_manifest(**model):
    return {"release": "r1", "model": MODEL | model, "normalisation": bte.NORMALISATION}


def test_reuse_needs_the_same_model_files_and_rule():
    assert bte.reusable(previous_manifest(), MODEL) is None
    assert "no previous" in bte.reusable(None, MODEL)
    assert "model_sha256" in bte.reusable(previous_manifest(model_sha256="other"), MODEL)
    assert "tokenizer_sha256" in bte.reusable(previous_manifest(tokenizer_sha256="other"), MODEL)
    assert "pooling" in bte.reusable(previous_manifest(pooling="mean"), MODEL)
    other_rule = previous_manifest() | {"normalisation": {"version": 0, "rule": "lower-cased"}}
    assert "normalisation" in bte.reusable(other_rule, MODEL)


def test_assemble_copies_known_names_and_embeds_only_new_ones():
    embed = FakeEmbedder()
    old_names = ["Asthma", "Gone", "Height"]
    old = embed(old_names)
    del embed.embedded[:]
    names = ["Asthma", "Brand new", "Height", "Zebra"]
    vectors, reused, embedded = bte.assemble(names, old_names, old, embed)
    assert (reused, embedded) == (2, 2)
    assert embed.embedded == ["Brand new", "Zebra"]
    assert np.array_equal(vectors[0], old[0]) and np.array_equal(vectors[2], old[2])
    assert np.array_equal(vectors[[1, 3]], FakeEmbedder()(["Brand new", "Zebra"]))
    assert vectors.dtype == np.float16


def test_assemble_with_nothing_new_never_calls_the_model():
    old = FakeEmbedder()(["A", "B"])

    def refuse(names):
        raise AssertionError("embedded")

    vectors, reused, embedded = bte.assemble(["B"], ["A", "B"], old, refuse)
    assert (reused, embedded) == (1, 0)
    assert np.array_equal(vectors[0], old[1])


def test_pointer_is_the_shape_results_api_reads():
    doc = json.loads(bte.pointer("2026-11-27-101500", "2026-11-27T10:20:00+00:00"))
    assert doc == {
        "release": "2026-11-27-101500",
        "uri": "gs://daly-genetics-results/trait_embeddings/releases/2026-11-27-101500/",
        "written_at": "2026-11-27T10:20:00+00:00",
    }
    with pytest.raises(ValueError):
        bte.pointer("latest", "2026-11-27T10:20:00+00:00")


def write_traits(path, rows):
    path.write_text("\t".join(bte.TRAIT_COLUMNS) + "\n" + "".join("\t".join(r) + "\n" for r in rows))
    return path


def run_build(tmp_path, monkeypatch, traits_file, release, previous=None, model=b"model"):
    model_dir = tmp_path / f"model-{release}"
    model_dir.mkdir()
    (model_dir / "model.onnx").write_bytes(model)
    (model_dir / "tokenizer.json").write_bytes(b"{}")
    embed = FakeEmbedder()
    monkeypatch.setattr(bte, "make_embedder", lambda *a: embed)
    argv = ["--traits", str(traits_file), "--out-dir", str(tmp_path / "out"), "--release", release,
            "--model-dir", str(model_dir), "--cache-dir", str(tmp_path / "cache")]
    bte.main(argv + (["--previous", str(previous)] if previous else []))
    out = tmp_path / "out" / release
    return out, json.loads((out / "manifest.json").read_text()), embed


ROWS = [
    ("finngen", "T2D", "Type 2 diabetes", "binary"),
    ("ukbb", "E11", "Type_2_diabetes", "binary"),
    ("ukbb", "50", "Height", "quantitative"),
    ("finngen", "ASTHMA", "Asthma", "binary"),
]


def test_second_build_reuses_the_first(tmp_path, monkeypatch):
    first, manifest1, embed1 = run_build(tmp_path, monkeypatch, write_traits(tmp_path / "t1.tsv", ROWS), "2026-01-01-000000")
    assert manifest1["counts"]["traits"] == 4 and manifest1["counts"]["names"] == 3
    assert manifest1["vectors"] | {"embedding_seconds": 0} == {
        "reused": 0, "embedded": 3, "embedding_seconds": 0, "previous_release": None, "previous_names_dropped": 0,
    }
    assert sorted(embed1.embedded) == ["Asthma", "Height", "Type 2 diabetes"]
    assert bte.read_names(first / "names.tsv") == ["Asthma", "Height", "Type 2 diabetes"]
    assert (first / "model" / "model.onnx").read_bytes() == b"model"

    # Asthma leaves, two traits arrive, one of them under a name already embedded
    rows2 = ROWS[:3] + [("ukbb", "LDL", "LDL cholesterol", "quantitative"), ("genebass", "h", "Height", "quantitative")]
    second, manifest2, embed2 = run_build(
        tmp_path, monkeypatch, write_traits(tmp_path / "t2.tsv", rows2), "2026-01-02-000000", previous=first
    )
    assert embed2.embedded == ["LDL cholesterol"]
    assert manifest2["vectors"] | {"embedding_seconds": 0} == {
        "reused": 2, "embedded": 1, "embedding_seconds": 0,
        "previous_release": "2026-01-01-000000", "previous_names_dropped": 1,
    }
    names1, names2 = bte.read_names(first / "names.tsv"), bte.read_names(second / "names.tsv")
    assert names2 == ["Height", "LDL cholesterol", "Type 2 diabetes"]
    v1, v2 = np.load(first / "vectors.f16.npy"), np.load(second / "vectors.f16.npy")
    for name in ("Height", "Type 2 diabetes"):
        assert np.array_equal(v2[names2.index(name)], v1[names1.index(name)])
    traits = [l.split("\t") for l in (second / "traits.tsv").read_text().splitlines()]
    assert traits[0] == bte.TRAIT_COLUMNS + ["name_index"]
    assert ["genebass", "h", "Height", "quantitative", "0"] in traits
    assert not any(t[1] == "ASTHMA" for t in traits)
    assert manifest2["files"]["vectors.f16.npy"] == bte.sha256(second / "vectors.f16.npy")


def test_another_model_file_embeds_everything_again(tmp_path, monkeypatch):
    traits = write_traits(tmp_path / "t.tsv", ROWS)
    first, _, _ = run_build(tmp_path, monkeypatch, traits, "2026-01-01-000000")
    _, manifest, embed = run_build(tmp_path, monkeypatch, traits, "2026-01-02-000000", previous=first, model=b"other")
    assert (manifest["vectors"]["reused"], manifest["vectors"]["embedded"]) == (0, 3)
    assert manifest["vectors"]["previous_release"] is None
    assert len(embed.embedded) == 3


def test_a_release_is_never_overwritten(tmp_path, monkeypatch):
    traits = write_traits(tmp_path / "t.tsv", ROWS)
    run_build(tmp_path, monkeypatch, traits, "2026-01-01-000000")
    (tmp_path / "model-2026-01-01-000000" / "model.onnx").unlink()
    (tmp_path / "model-2026-01-01-000000" / "tokenizer.json").unlink()
    (tmp_path / "model-2026-01-01-000000").rmdir()
    with pytest.raises(SystemExit, match="never overwritten"):
        run_build(tmp_path, monkeypatch, traits, "2026-01-01-000000")
