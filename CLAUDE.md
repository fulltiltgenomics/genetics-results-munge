# genetics-results-munge

Turns external genetics results (GWAS sumstats, exome/burden results, QTLs, open
chromatin, colocalisation) into bgzipped, tabix-indexed TSVs that the results API
serves and BigQuery loads.


# Read the code first, this file second

The nearest existing script is the specification. Before writing or changing a munge,
read one that handles the same *shape* of input and follow it — its flags, its function
split, its output columns:

| input shape | read |
|---|---|
| GWAS sumstats aligned against gnomAD | `scripts/munge_aih.py` |
| exome variant / gene burden results | `scripts/munge_ibd_exome.py` |
| peak / open-chromatin BED-like tables | `scripts/munge_catlas.py` |
| FinnGen-format fine-mapping at scale | `wdl/munge_finngen_finemapping_results.wdl` |

Where the facts live: `README.md` says what exists and how to run it; `docs/` holds the
long-form derivations; each script's **header docstring** holds its source files, format
assumptions and flags; each script's column definition is in the script itself — its final
`select()`, or the output columns it hands a shared runner where a family shares one.
Don't restate any of that here — this file carries only what reading the code can't
tell you, which is mostly the things that fail *silently*.


# Before munging a new input

Read the actual bytes of the file. Source papers and READMEs are routinely wrong about
their own delivery. Establish these, then write what you found into the script's header
docstring (see `munge_aih.py` for the shape):

1. genome build — output is always GRCh38; lift over if it isn't (`munge_calderon.py`)
2. which allele the effect size refers to, and whether it is the reference allele
3. whether p underflows to 0, and whether beta/se are there to recover it from
4. chromosome coding, duplicate rows, indel representation, missing-value token
5. for anything carrying gene names: the gencode version, determined by match rate
   against `/mnt/disks/data/gencode.v*.annotation.genes.tsv` — never assumed

If any of these stays ambiguous, ask. A wrong guess here produces a file that loads,
indexes and queries fine while being wrong.


# Invariants

Break one of these and nothing errors — the data is just quietly wrong or unfindable.

**Statistics**
- `mlog10p` only, never a raw p-value; rounded to 4 decimals
- when p underflows to 0, recompute from beta/se with `sumstat_utils.z_mlog10p_expr()`
  (`scipy.special.log_ndtr`)
- `beta` and `se` formatted `:.3e`

**Coordinates**
- GRCh38, `#chr` as an integer, **X is 23, Y is 24, M/MT is 26** — in every family; 25 is not
  a code. `sumstat_utils.CHROM_CODES` is the one definition, applied through
  `chrom_code_expr()` (polars; `peak_utils.numeric_chrom_expr()` is the same function) or
  `chrom_code()` (one string). The helper returns a string: each script keeps its own cast,
  and with it the choice of what a contig without a code means (an error, or a row to drop).
  A script's own docstring may restate the coding for whoever reads that script, but a second
  implementation of it is the bug the helper exists to prevent — the only copies are in code
  that cannot import it (`genebass/`, python embedded in `wdl/`)
- the `chr` prefix is stripped **case-insensitively**, matching the BigQuery side, so every
  case variant of it names the same chromosome. A case-sensitive strip silently reclassifies
  an unbounded class of seqnames as scaffolds and drops them
- rows whose chr is null after the cast are malformed — drop them
- a non-canonical hg38 contig (alt/random/scaffold/Un) indexes fine and then fails the
  BigQuery chr INT64 load, so it is dropped after the numeric mapping, never before

**Alleles**
- `ref`/`alt` follow gnomAD, and `beta`/`af` are flipped when the source's effect allele
  turned out to be the reference. Each script's docstring states how it resolved this
  and what it dropped; indel representation is where this goes wrong, so state the
  decision explicitly rather than reusing another script's.

**Names** — `INFO` uppercase; `neff` lowercase; `n_cases`/`n_controls`,
`af_cases`/`af_controls`, `rsid`. The API maps these by exact string.

**Gene burden tabix is a point index** (`-s5 -b6 -e6`, both on `gene_start_pos`), so the
API finds a gene only if the file's coordinates come from exactly the `gencode_version`
configured for that dataset in the API's `gene_based_results.py`. Any other version
returns nothing, with no error. A new version also needs adding to `genes.py`'s
`gencode_versions` plus a regenerated mapping from
`create_gene_name_mapping_across_gencode_versions.py`.


# Output contract

Two shared modules own the write, one per family. A munge's own file should not build the
output itself: no bgzip pipe, no tabix *indexing* call, no chromosome mapping. Those are the
parts that got copied across the family and then had to be corrected across it. Running
`tabix` to *query* a finished file is a different thing and stays in the script — it is how
`--sample` proves the index answers the query the API will make.

- sumstats and exome/burden: `write_sumstat_output()` / `write_exome_output()` from
  `scripts/sumstat_utils.py`. bgzipped TSV + tabix index, plus a `mlog10p > 4` filtered
  companion with its own index (`mlog10p_col=None` skips the companion, for a product that
  carries no p-value at all — the ASC counts — not for skipping the filter on one that does). Write your own bgzip pipe only where the output's shape
  genuinely differs — rows that never fit one DataFrame, a product that is a directory of
  files rather than one file, or a product that carries no coordinates at all and therefore
  has no index for the shared writer to build — and say which in that script's docstring. Several already do;
  `grep -l '"bgzip"' scripts/*.py` is the live list, not a line here
- peak / open-chromatin / variant-effect tables: `scripts/peak_utils.py` — the numeric
  chromosome expression, the canonical-contig filter, the cell-type name columns
  (`add_cell_type_names()`, from `metadata/cell_type_labels.tsv`), and the sort → bgzip → tabix
  write. These files are read **by column position** by results-api and by the BigQuery loader,
  so a change to `OPEN_CHROMATIN_COLUMNS` or the variant-effect columns is a new `LAYOUT`: it
  is staged beside the served files, never over them, and the API schema, the loader's column
  list and the table schema move in the same change. A
  peak munge that stages re-exports `sumstat_utils.upload_to_gcs` rather than restating it,
  because that half really is identical. Staging itself is not universal here: some of these
  leave the upload to their `.sh` wrapper and have no `--stage` at all, so read the script's
  own flags instead of assuming
- **inputs, not just outputs: `sumstat_utils.fetch()` is the only cached downloader.** URL to
  a cache path, written to a `.part` sibling and renamed so an interrupt leaves nothing a
  later run mistakes for cached, `download=False` to refuse the network, `timeout=` where a
  source is slow enough to need it. `fetch_gs()` beside it is the same cache for `gs://`
  objects, which `fetch()` cannot speak (`billing_project=` for requester-pays buckets). It was copied once and the duplication detector found it;
  a munge that writes its own urllib block is that copy growing back
- **the index mode is a per-product choice and it fails silently.** Interval products
  (`open_chromatin`) take `INTERVAL_INDEX`; point products (`variant_effect`, MPRA) take
  `POINT_INDEX`. Point-indexing an interval file leaves the API's variant-overlap lookup
  returning nothing for peaks whose interval merely *contains* the position, with no error
- pick the writer by which resource you actually have, not by taste. The on-disk-sort path
  bounds RAM and pays for it in disk: a full uncompressed body, plus sort's own spill once it
  merges externally. The in-memory path bounds disk to the compressed output alone and pays
  for it by holding the whole frame. Every writer's docstring states which side it is on and
  what that costs — read those, not a list here; the list is what went stale first
- what stays in the script: `load_*`, the transform, and the column definition — the final
  `select()`, or the columns passed to a family's shared runner (`exome_utils.py` for the
  gene-burden and SCHEMA variant munges, `sumstat_utils.py` for the rsID-joined sumstats,
  `peak_utils.py` for the peak matrices). Those encode one paper's facts and are the reason
  the nearest script reads as its dataset's spec; a shared runner takes them as arguments
  and must not grow a per-paper branch
- gene burden datasets also ship unfiltered per-trait files, so that a gene's *null*
  result in a trait is still retrievable
- `--output` accepts `gs://`; staging to GCS is opt-in (`--stage`), never the default
- verify before staging: row counts at each filter step, a tabix query that returns a
  known variant, and the AF-vs-gnomAD plot (`--gnomad-af-plot`) where alleles were
  aligned. The peak munges take `--sample` for an end-to-end run on synthetic input.


# What changing an output touches

- **API** — column mappings live in `genetics-results-api/app/config/profiles/{finngen,daly}/summary_stats.py`.
  Both need updating for a new dataset or a renamed column.
- **BigQuery** — loaders and schemas live in `genetics-results-db`; check it in the same
  session rather than assuming it follows. `genetics-results-suite` is the spec of
  record for the suite as a whole.
- **Docs in this repo** — a doc is stale the moment it *enumerates* something the code
  no longer matches, so re-derive lists from the code instead of trusting them:

| changed | update |
|---|---|
| `scripts/munge_*`, `scripts/create_*` | `README.md` — dataset list, run instructions, flags |
| `scripts/sumstat_utils.py`, `scripts/peak_utils.py`, `scripts/exome_utils.py` | `CLAUDE.md` — the output contract above |
| `scripts/peak_utils.py` | `README.md` — the open-chromatin entry names it as the family's shared writer |
| `scripts/coloc/*` | `scripts/coloc/R14_UPDATE.md` |
| `scripts/encode/*` | `README.md` — the [ENCODE regulatory hub release](README.md#encode-regulatory-hub-release) section: run order, the biosample_id ledger, the output contract |
| `scripts/munge_gene_disease.{py,sh}` | `docs/gene-disease-associations.md` — the source files taken, the version-in-the-filename cutover, and the drop and dedup rules |
| `scripts/munge_rcnv.{py,sh}`, `scripts/rcnv_liftover_windows.py` | `docs/rcnv-dosage-sensitivity.md`, `docs/rcnv-sliding-windows.md` — the per-product column mappings and drop rules, and the liftOver measurement the windows product is gated on |
| `wdl/munge_finngen_finemapping_results*`, `wdl/qtl_file.wdl` | `README.md` |
| `wdl/create_pseudo_credible_sets*`, `wdl/autoreporting_*.json` | `docs/pseudo-credible-sets.md` |
| `scripts/build_gene_sets.{py,sh}`, `scripts/gene_set_bundle.py` | `docs/gene-sets.md` — the collections taken and refused, the licence table, the id mapping rules and floors, the bundle layout and staging; genetics-results-suite's `configs/datasets.yaml` pins the release it serves |
| `scripts/munge_decode_pqtl.py`, `scripts/decode_pqtl_phenotypes.py` | `docs/pseudo-credible-sets.md` — step 0 of the deCODE run: what the per-aptamer files carry, which aptamers enter the input array, where the trait names come from |
| `scripts/r14_meta_phenotypes.py` | `docs/r14-meta-serving.md` — which keys are omitted for quantitative traits, the `contributing_cohorts` naming, header-derived cohort presence and the TSV/header disagreement result |
| `scripts/build_trait_embeddings.{py,sh}` | `docs/trait-embeddings.md` — the release layout and pointer, the normalisation rule, the model and why it was chosen, what an incremental rebuild reuses and when it refuses to; results-api's `app/services/trait_embeddings.py` implements the same normalisation rule and reads the same file names |
| `scripts/protein_structure_contract.py` | `docs/protein-structure.md` — the release layout and pointer, the model file id, the window ownership and pair rules, the PAE encoding and its cutoff argument, what a variant's absence means, the view-spec |

`scripts/check-doc-drift.sh` warns (never blocks) on commits that skip this — its rules are
this repo's, its mechanism is `scripts/doc-drift-lib.sh`, a copy written by
genetics-results-suite's `scripts/vendor.py` and edited only there; it runs
from `.beads/hooks/pre-commit`, outside the beads-managed fence that beads rewrites.


# Working agreements

- Don't guess. Ask rather than infer an assumption about the data.
- Don't change code unrelated to the request; flag it instead.
- Re-read a file before editing it — it may have changed since you last read it.
- Interactive mode: stage changes and propose a commit message, don't commit.
  Autonomous mode (ralph wiggum): commit each completed task.
- When fixing a bug, explain what happened and *why* before changing anything.
