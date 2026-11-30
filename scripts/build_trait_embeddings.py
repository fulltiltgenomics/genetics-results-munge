#!/usr/bin/env python3
"""Build a trait-name embedding release: one vector per distinct trait name the results API serves.

results-api's `/trait_search` and `/trait_similarity` read the release; see
docs/trait-embeddings.md for what it is for and how the model was chosen.

Input: the trait universe, read from a running results API (`--api-base`): the distinct
`resource` values of `GET /datasets?include_stats=false`, then `GET /resource_metadata/{resource}`
for each (a TSV with phenotype_code, phenotype_string, trait_type; a 404 means the resource has
no phenotype metadata and is skipped). `--traits` reads the same four columns from a TSV instead,
for a rebuild without a server and for the tests.

Decisions:
  - a trait is (resource, phenotype_code); a metadata row repeating a pair already seen (the
    same phenotype in two versions of a resource) is dropped, first one wins
  - a trait whose phenotype_string is empty is named by its phenotype_code
  - the name is normalised before embedding (`normalise`): underscores to spaces, whitespace
    collapsed, stripped, case kept. Vectors are per distinct normalised name, so traits that
    share a name share a row of the matrix (`name_index`)
  - the model is the ONNX export shipped in the model's own Hugging Face repo, pinned by
    revision, run with onnxruntime; CLS pooling, L2-normalised, no query prefix (names are
    compared with names). The model files are copied into the release, because a query must be
    embedded by the same file that embedded the index
  - vectors are stored float16: cosine against the float32 vectors stays above 0.9999

Update path: `--previous <release dir | gs:// release uri>` reuses the vector of every name the
previous release already holds and embeds only the names it lacks. Traits that are gone are
simply not written. Reuse is refused, and everything is embedded again, unless the previous
manifest records the same model.onnx and tokenizer.json sha256, pooling and normalisation rule.

Output: `<out-dir>/<release>/` with traits.tsv, names.tsv, vectors.f16.npy, model/model.onnx,
model/tokenizer.json and manifest.json (written last). Nothing is uploaded here:
build_trait_embeddings.sh stages a release and writes the pointer, which `--pointer-for` prints.

Needs numpy, onnxruntime and tokenizers on top of requirements.txt (not torch).
"""

import argparse
import csv
import io
import json
import re
import shutil
import sys
import time
import urllib.error
import urllib.parse
import urllib.request
from datetime import datetime, timezone
from pathlib import Path

import numpy as np

from sumstat_utils import fetch, fetch_gs, sha256

MODEL_ID = "BAAI/bge-base-en-v1.5"
MODEL_REVISION = "a5beb1e3e68b9ab74eb54cfd186867f64f240e1a"
# path in the Hugging Face repo -> name in the release's model/ directory
MODEL_FILES = {"onnx/model.onnx": "model.onnx", "tokenizer.json": "tokenizer.json"}
POOLING = "cls"
MAX_TOKENS = 512
# bump when `normalise` changes: a previous release built under another rule is not reused
NORMALISATION = {
    "version": 1,
    "rule": "underscores to spaces, whitespace runs collapsed to one space, stripped, case kept",
}

BUCKET_ROOT = "gs://daly-genetics-results/trait_embeddings"
POINTER = "releases/CURRENT"
RELEASE_RE = re.compile(r"^[0-9]{4}-[0-9]{2}-[0-9]{2}-[0-9]{6}\Z")

TRAIT_COLUMNS = ["resource", "phenotype_code", "phenotype_string", "trait_type"]
TRAITS_FILE, NAMES_FILE, VECTORS_FILE, MANIFEST_FILE = (
    "traits.tsv", "names.tsv", "vectors.f16.npy", "manifest.json",
)


def normalise(name: str) -> str:
    return " ".join(name.replace("_", " ").split())


def clean_traits(rows) -> tuple[list[dict], dict]:
    """Rows with TRAIT_COLUMNS -> one row per (resource, phenotype_code), plus what was dropped."""
    seen, traits = set(), []
    dropped = {"duplicate_trait": 0, "no_phenotype_code": 0}
    for row in rows:
        resource, code = row["resource"], (row.get("phenotype_code") or "").strip()
        if not code:
            dropped["no_phenotype_code"] += 1
            continue
        if (resource, code) in seen:
            dropped["duplicate_trait"] += 1
            continue
        seen.add((resource, code))
        # tabs and newlines would break the TSV this goes into; the name is embedded normalised anyway
        string = " ".join((row.get("phenotype_string") or "").split()) or code
        traits.append({
            "resource": resource, "phenotype_code": code, "phenotype_string": string,
            "trait_type": (row.get("trait_type") or "").strip(),
        })
    return traits, dropped


def index_names(traits: list[dict]) -> list[str]:
    """Sorted distinct normalised names; sets each trait's name_index to its name's position."""
    names = sorted({normalise(t["phenotype_string"]) for t in traits})
    position = {n: i for i, n in enumerate(names)}
    for t in traits:
        t["name_index"] = position[normalise(t["phenotype_string"])]
    return names


def reusable(previous_manifest: dict | None, model: dict) -> str | None:
    """None when the previous release's vectors can be reused, else the reason they cannot."""
    if previous_manifest is None:
        return "no previous release"
    old = previous_manifest.get("model") or {}
    for key in ("model_sha256", "tokenizer_sha256", "pooling", "max_tokens"):
        if old.get(key) != model[key]:
            return f"previous release has model.{key}={old.get(key)!r}, this build {model[key]!r}"
    if previous_manifest.get("normalisation") != NORMALISATION:
        return "previous release was built under another normalisation rule"
    return None


def assemble(names: list[str], previous_names: list[str], previous_vectors, embed) -> tuple[np.ndarray, int, int]:
    """Vectors for `names`, in order: copied from the previous release where it has the name,
    from `embed(list_of_new_names)` otherwise. Returns (vectors, n_reused, n_embedded)."""
    old = {n: i for i, n in enumerate(previous_names)}
    new = [n for n in names if n not in old]
    embedded = embed(new) if new else np.zeros((0, 0), dtype=np.float16)
    dim = embedded.shape[1] if new else previous_vectors.shape[1]
    vectors = np.zeros((len(names), dim), dtype=np.float16)
    new_row = {n: i for i, n in enumerate(new)}
    for i, n in enumerate(names):
        vectors[i] = previous_vectors[old[n]] if n in old else embedded[new_row[n]]
    return vectors, len(names) - len(new), len(new)


def pointer(release: str, written_at: str, root: str = BUCKET_ROOT) -> str:
    """The `releases/CURRENT` object: results-api reads `release` and `uri`, the rest is for people."""
    if not RELEASE_RE.match(release):
        raise ValueError(f"release id {release!r} is not <YYYY-MM-DD>-<HHMMSS>")
    return json.dumps(
        {"release": release, "uri": f"{root}/releases/{release}/", "written_at": written_at}, indent=1
    )


# ---------------------------------------------------------------- inputs


def _get(url: str, timeout: int = 300) -> bytes | None:
    """Body of a GET; None on 404."""
    request = urllib.request.Request(url, headers={"User-Agent": "genetics-results-munge"})
    try:
        with urllib.request.urlopen(request, timeout=timeout) as response:
            return response.read()
    except urllib.error.HTTPError as err:
        if err.code == 404:
            return None
        raise


def traits_from_api(api_base: str) -> tuple[list[dict], list[str], list[str]]:
    """(metadata rows, resources that have metadata, resources that have none)."""
    api_base = api_base.rstrip("/")
    datasets = json.loads(_get(f"{api_base}/datasets?include_stats=false"))
    resources = sorted({d["resource"] for d in datasets})
    rows, with_metadata, without = [], [], []
    for resource in resources:
        body = _get(f"{api_base}/resource_metadata/{urllib.parse.quote(resource, safe='')}")
        if body is None:
            without.append(resource)
            continue
        table = list(csv.DictReader(io.StringIO(body.decode()), delimiter="\t", quoting=csv.QUOTE_NONE))
        for row in table:
            # the route is asked per resource; its own `resource` column is not what keys the trait
            row["resource"] = resource
        rows.extend(table)
        with_metadata.append(resource)
        print(f"  {resource}: {len(table)} metadata rows", file=sys.stderr)
    return rows, with_metadata, without


def traits_from_tsv(path: Path) -> list[dict]:
    with path.open(newline="") as fh:
        reader = csv.DictReader(fh, delimiter="\t", quoting=csv.QUOTE_NONE)
        missing = [c for c in TRAIT_COLUMNS if c not in (reader.fieldnames or [])]
        if missing:
            raise SystemExit(f"{path} lacks columns {missing}")
        return list(reader)


def load_previous(location: str, cache_dir: Path) -> tuple[dict, list[str], np.ndarray]:
    """(manifest, names, vectors) of a release directory, local or gs://."""
    base = location.rstrip("/")
    cache = cache_dir / "previous" / base.rsplit("/", 1)[-1]
    local = {f: fetch_gs(f"{base}/{f}", cache) for f in (MANIFEST_FILE, NAMES_FILE, VECTORS_FILE)}
    manifest = json.loads(Path(local[MANIFEST_FILE]).read_text())
    names = read_names(Path(local[NAMES_FILE]))
    vectors = np.load(local[VECTORS_FILE])
    if vectors.shape[0] != len(names):
        raise SystemExit(f"{location}: {vectors.shape[0]} vectors for {len(names)} names")
    return manifest, names, vectors


def read_names(path: Path) -> list[str]:
    with path.open(newline="") as fh:
        rows = list(csv.reader(fh, delimiter="\t", quoting=csv.QUOTE_NONE))
    if rows[0] != ["name_index", "name"] or [r[0] for r in rows[1:]] != [str(i) for i in range(len(rows) - 1)]:
        raise SystemExit(f"{path}: not a names.tsv (name_index must count from 0 in file order)")
    return [r[1] for r in rows[1:]]


def model_files(model_dir: Path | None, cache_dir: Path) -> dict[str, Path]:
    """Release name -> local path of each model file, from --model-dir or the pinned HF revision."""
    if model_dir is not None:
        return {name: model_dir / name for name in MODEL_FILES.values()}
    return {
        name: fetch(
            f"https://huggingface.co/{MODEL_ID}/resolve/{MODEL_REVISION}/{repo_path}",
            cache_dir / "model" / MODEL_REVISION / name, timeout=600,
        )
        for repo_path, name in MODEL_FILES.items()
    }


# ---------------------------------------------------------------- embedding


def make_embedder(model_path: Path, tokenizer_path: Path, threads: int, batch_size: int):
    import onnxruntime as ort
    from tokenizers import Tokenizer

    tokenizer = Tokenizer.from_file(str(tokenizer_path))
    tokenizer.enable_truncation(max_length=MAX_TOKENS)
    tokenizer.enable_padding()
    options = ort.SessionOptions()
    options.intra_op_num_threads = threads
    session = ort.InferenceSession(str(model_path), options, providers=["CPUExecutionProvider"])
    inputs = {i.name for i in session.get_inputs()}

    def embed(names: list[str]) -> np.ndarray:
        out = np.zeros((len(names), session.get_outputs()[0].shape[-1]), dtype=np.float16)
        # batches of similar length: padding to the longest name of a batch is what costs time
        order = sorted(range(len(names)), key=lambda i: len(names[i]))
        start = time.time()
        for done in range(0, len(order), batch_size):
            batch = order[done:done + batch_size]
            encoded = tokenizer.encode_batch([names[i] for i in batch])
            feed = {
                "input_ids": [e.ids for e in encoded],
                "attention_mask": [e.attention_mask for e in encoded],
                "token_type_ids": [e.type_ids for e in encoded],
            }
            feed = {k: np.array(v, dtype=np.int64) for k, v in feed.items() if k in inputs}
            cls = session.run(None, feed)[0][:, 0]
            out[batch] = cls / np.linalg.norm(cls, axis=1, keepdims=True)
            if (done // batch_size) % 50 == 0:
                rate = (done + len(batch)) / (time.time() - start)
                print(f"  embedded {done + len(batch)}/{len(names)} ({rate:.0f} names/s)", file=sys.stderr, flush=True)
        return out

    return embed


# ---------------------------------------------------------------- output


def write_tsv(path: Path, header: list[str], rows) -> None:
    with path.open("w", newline="") as fh:
        writer = csv.writer(fh, delimiter="\t", quoting=csv.QUOTE_NONE, quotechar=None, lineterminator="\n")
        writer.writerow(header)
        writer.writerows(rows)


def build(args) -> Path:
    release = args.release or datetime.now(timezone.utc).strftime("%Y-%m-%d-%H%M%S")
    if not RELEASE_RE.match(release):
        raise SystemExit(f"release id {release!r} is not <YYYY-MM-DD>-<HHMMSS>")
    out = args.out_dir / release
    if out.exists():
        raise SystemExit(f"{out} exists; a release is never overwritten")

    if args.traits:
        rows, source = traits_from_tsv(args.traits), {"traits_file": str(args.traits)}
    else:
        rows, resources, without = traits_from_api(args.api_base)
        source = {"api_base": args.api_base, "resources": resources, "resources_without_metadata": without}
    traits, dropped = clean_traits(rows)
    if not traits:
        raise SystemExit("no traits")
    names = index_names(traits)
    print(f"{len(traits)} traits, {len(names)} distinct names", file=sys.stderr)

    files = model_files(args.model_dir, args.cache_dir)
    model = {
        "id": MODEL_ID, "revision": MODEL_REVISION, "format": "onnx", "pooling": POOLING,
        "max_tokens": MAX_TOKENS, "query_prefix": None,
        "model_sha256": sha256(files["model.onnx"]), "tokenizer_sha256": sha256(files["tokenizer.json"]),
    }

    previous_manifest, previous_names, previous_vectors = None, [], None
    if args.previous:
        previous_manifest, previous_names, previous_vectors = load_previous(args.previous, args.cache_dir)
    refused = reusable(previous_manifest, model)
    if args.previous and refused:
        print(f"not reusing {args.previous}: {refused}", file=sys.stderr)
    if refused:
        previous_names, previous_vectors = [], None

    started = time.time()
    embed = make_embedder(files["model.onnx"], files["tokenizer.json"], args.threads, args.batch_size)
    vectors, n_reused, n_embedded = assemble(names, previous_names, previous_vectors, embed)
    seconds = round(time.time() - started, 1)
    norms = np.linalg.norm(vectors.astype(np.float32), axis=1)
    if not np.allclose(norms, 1.0, atol=1e-2):
        raise SystemExit(f"vectors are not unit length: norms span {norms.min():.4f}..{norms.max():.4f}")

    (out / "model").mkdir(parents=True)
    for name, path in files.items():
        shutil.copyfile(path, out / "model" / name)
    write_tsv(out / TRAITS_FILE, TRAIT_COLUMNS + ["name_index"],
              ([t[c] for c in TRAIT_COLUMNS] + [t["name_index"]] for t in traits))
    write_tsv(out / NAMES_FILE, ["name_index", "name"], enumerate(names))
    np.save(out / VECTORS_FILE, vectors)

    by_resource: dict[str, int] = {}
    for t in traits:
        by_resource[t["resource"]] = by_resource.get(t["resource"], 0) + 1
    manifest = {
        "release": release,
        "created_at": datetime.now(timezone.utc).isoformat(timespec="seconds"),
        "model": model,
        "dim": int(vectors.shape[1]),
        "dtype": "float16",
        "l2_normalised": True,
        "normalisation": NORMALISATION,
        "counts": {
            "traits": len(traits), "names": len(names), "resources": len(by_resource),
            "traits_by_resource": by_resource, "dropped_rows": dropped,
        },
        "vectors": {
            "reused": n_reused, "embedded": n_embedded, "embedding_seconds": seconds,
            "previous_release": previous_manifest.get("release") if previous_manifest and not refused else None,
            "previous_names_dropped": len(set(previous_names) - set(names)),
        },
        "source": source,
        "files": {
            f: sha256(out / f)
            for f in (TRAITS_FILE, NAMES_FILE, VECTORS_FILE, "model/model.onnx", "model/tokenizer.json")
        },
    }
    (out / MANIFEST_FILE).write_text(json.dumps(manifest, indent=1) + "\n")
    print(f"vectors: {n_reused} reused, {n_embedded} embedded in {seconds}s; "
          f"{manifest['vectors']['previous_names_dropped']} previous names dropped", file=sys.stderr)
    print(f"wrote {out}")
    return out


def main(argv=None) -> None:
    p = argparse.ArgumentParser(description=__doc__.split("\n\n")[0])
    source = p.add_mutually_exclusive_group(required=True)
    source.add_argument("--api-base", help="results API to enumerate traits from, e.g. http://127.0.0.1:2320/api/v1")
    source.add_argument("--traits", type=Path, help=f"TSV with {', '.join(TRAIT_COLUMNS)} instead of an API")
    source.add_argument("--pointer-for", metavar="RELEASE_DIR", type=Path,
                        help="print the releases/CURRENT pointer for this built release and exit")
    p.add_argument("--out-dir", type=Path, help="the release is written to <out-dir>/<release>/")
    p.add_argument("--previous", help="release directory (local or gs://) whose vectors are reused")
    p.add_argument("--release", help="release id, <YYYY-MM-DD>-<HHMMSS>; default: now, UTC")
    p.add_argument("--model-dir", type=Path,
                   help="directory holding model.onnx and tokenizer.json; default: download the pinned revision")
    p.add_argument("--cache-dir", type=Path, default=Path.home() / ".cache" / "trait_embeddings")
    p.add_argument("--threads", type=int, default=4)
    p.add_argument("--batch-size", type=int, default=32)
    args = p.parse_args(argv)

    if args.pointer_for:
        manifest = json.loads((args.pointer_for / MANIFEST_FILE).read_text())
        print(pointer(manifest["release"], datetime.now(timezone.utc).isoformat(timespec="seconds")))
        return
    if not args.out_dir:
        p.error("--out-dir is required")
    build(args)


if __name__ == "__main__":
    main()
