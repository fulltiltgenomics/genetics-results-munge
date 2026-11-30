# Trait-name embeddings

`scripts/build_trait_embeddings.{py,sh}` build a release holding one sentence-embedding
vector per distinct trait name the results API serves. results-api loads the release and
answers two questions from it: which served traits have a name close in meaning to a text
or to another trait (`/trait_search`), and how close a list of arbitrary names is to one
(`/trait_similarity`, used to ask whether a burden or exome trait is "the same disease" as a
GWAS trait whose name is worded differently).

The similarity is between **names**. It says nothing about genetic correlation, and two
names can be close for reasons a geneticist would not care about (a shared qualifier such as
"strict", a shared unit). Abbreviated codes served as names (`UC`, `CD`, `T2D`) are a known
weakness: every model tested places them poorly.

## The release

A directory `gs://daly-genetics-results/trait_embeddings/releases/<release>/`, the release id
being its build time in UTC (`<YYYY-MM-DD>-<HHMMSS>`):

| file | content |
|---|---|
| `traits.tsv` | `resource`, `phenotype_code`, `phenotype_string`, `trait_type`, `name_index`: one row per served trait |
| `names.tsv` | `name_index`, `name`: the distinct normalised names, `name_index` counting from 0 in file order |
| `vectors.f16.npy` | float16 matrix, row `i` is the L2-normalised vector of name `i` |
| `model/model.onnx`, `model/tokenizer.json` | the exact files that produced the vectors |
| `manifest.json` | model id, Hugging Face revision and file checksums, pooling, dimension, the normalisation rule, counts (per resource too), how many vectors were reused and how many embedded, the API base and resource list the traits came from, and the sha256 of every file |

`gs://daly-genetics-results/trait_embeddings/releases/CURRENT` is a small JSON object
(`release`, `uri`, `written_at`) written after everything else. results-api reads only the
pointer's `release` and `uri`, re-reads it periodically, and switches release without a
restart; the convention is the CELLxGENE cell-type expression release's.

The trait universe is every phenotype the API serves metadata for: the resources of
`GET /datasets`, then `GET /resource_metadata/{resource}` for each. A resource without
metadata is skipped and listed in the manifest. A trait is `(resource, phenotype_code)`; when
the metadata repeats a pair, the first row is kept. A trait with no `phenotype_string` is
named by its code.

A name is normalised before it is embedded: underscores become spaces, whitespace runs
collapse to one space, the ends are stripped, case is kept. Traits whose names normalise to
the same string share one vector. results-api applies the same rule to query text, and
refuses a release whose manifest names another rule version.

The model files travel with the release because a query has to be embedded by the same file
that embedded the index: results-api checks their checksums against the manifest and, at
load, that the model reproduces a sample of the stored vectors.

## The model

`BAAI/bge-base-en-v1.5` (MIT licence, 768 dimensions), the ONNX export in the model's own
Hugging Face repository at a pinned revision, run with ONNX Runtime: CLS pooling,
L2-normalised, and no query instruction prefix, since a name is compared with a name rather
than a question with a passage. Neither the build nor the API needs torch.

It was chosen by a benchmark on the suite's own data: 3,500 real trait names as the index,
16 disease and biomarker queries, a name counted relevant when it matched a regular
expression written for the query.

| model | precision@20 | precision@50 |
|---|---|---|
| `BAAI/bge-base-en-v1.5` | 0.847 | 0.568 |
| `FremyCompany/BioLORD-2023` | 0.819 | 0.544 |
| `BAAI/bge-small-en-v1.5` | 0.816 | 0.545 |
| `cambridgeltl/SapBERT-from-PubMedBERT-fulltext` | 0.809 | 0.529 |

The differences are within noise for 16 queries. bge-base was taken for its licence and
because it ships a ready ONNX export; the biomedical models did not earn their extra
handling.

Two things were measured and rejected or accepted on the way:

- **int8 dynamic quantisation** of the ONNX model (a quarter of the size) moves vectors too
  far: cosine to the fp32 vector was 0.966 to 0.98 on a sample of names, under the 0.99 that
  was required to adopt it. The release ships the fp32 model.
- **float16 storage** of the vectors is lossless for this purpose: cosine to the float32
  vector stays above 0.9999.

The ONNX pipeline here reproduces `sentence-transformers` on the same revision to a cosine
of 1.000000 on a sample of names, so the benchmark, which was run with sentence-transformers,
describes these vectors.

## Refreshing

When datasets or traits arrive, rebuild against an API that serves them:

```bash
API_BASE=http://127.0.0.1:4000/api/v1 scripts/build_trait_embeddings.sh            # build only
API_BASE=http://127.0.0.1:4000/api/v1 scripts/build_trait_embeddings.sh --stage    # build, upload, flip CURRENT
RELEASE_DIR=~/trait_embeddings_build/<release> scripts/build_trait_embeddings.sh --stage --dry-run
```

By default the build reuses the release `CURRENT` names (`PREVIOUS=current`): every name that
release already holds keeps its vector, only new names are embedded, and traits that are gone
are left out. The result is always a complete release, never a patch, so a server only ever
needs one directory. `PREVIOUS=none` embeds everything again; `PREVIOUS=<dir or gs:// uri>`
names another release to reuse. Reuse is refused, with the reason printed, when the previous
manifest records a different `model.onnx` or `tokenizer.json` checksum, pooling or
normalisation rule: changing `MODEL_REVISION` in the script is therefore all a model change
takes, and the next build embeds everything.

`manifest.json` → `vectors` records what happened (`reused`, `embedded`,
`previous_names_dropped`, `previous_release`), which is the thing to read after a refresh:
an unexpectedly large `embedded` means names changed wholesale upstream, an unexpectedly
large `previous_names_dropped` that a resource lost its metadata.

The build needs `numpy`, `onnxruntime` and `tokenizers` on top of `requirements.txt`. A full
build is CPU-bound in the model (tens of names per second on a few cores); an incremental one
takes seconds. `--traits <tsv>` builds from a TSV with the four trait columns instead of an
API. Staging writes every file create-only and refuses a release id already in the bucket.
results-api picks the new release up at its next pointer refresh.

Tests: `cd scripts && python -m pytest test_build_trait_embeddings.py`.
