#!/bin/bash
# Reduce the gnomAD gene constraint table to the one-row-per-gene TSV the results-api's
# /gene_constraint/{gene} endpoint reads, then (behind --stage only) publish it.
#
# Source:
#   gs://gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv
#
# The output carries no coordinates, so it is not bgzipped or tabixed -- the API reads the plain
# TSV. See the .py header for which transcript stands for a gene, what is dropped and renamed.
#
# The output file name keeps the source's gnomAD version, so a later release lands beside this
# one rather than over it. Point the results-api profile at the new name to cut over.
#
# Run inside the genetics-results-munge Docker image (polars available).
# Staging to GCS is OFF by default; pass --stage explicitly only when ready to publish.
set -euo pipefail

SCRIPTS_DIR=$(dirname "$0")
SCRIPT="$SCRIPTS_DIR/munge_gene_constraint.py"

INPUT=${INPUT:-"gs://gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"}
CACHE_DIR=${CACHE_DIR:-"$HOME/gene_constraint_munge/cache"}
OUT_DIR=${OUT_DIR:-"$HOME/gene_constraint_munge/out"}

# GCS destinations (used only with --stage). Only the daly profile of the results-api names this
# file, so only its bucket is written; add a destination here when another profile takes it up.
GCS_DESTS=${GCS_DESTS:-"gs://daly-genetics-results/gnomad/"}

STAGE=false
for arg in "$@"; do
  [ "$arg" = "--stage" ] && STAGE=true
done

echo "=== Munging gnomAD gene constraint ==="
# the script names the output after the source file, so the path is read back rather than
# rebuilt here -- two spellings of the same version string is how they drift apart
OUTPUT=$(python3 "$SCRIPT" --input "$INPUT" --cache-dir "$CACHE_DIR" --out-dir "$OUT_DIR" \
  | sed -n 's/^wrote //p')
[ -n "$OUTPUT" ] && [ -f "$OUTPUT" ] || { echo "munge produced no output file" >&2; exit 1; }
echo "  $OUTPUT"

if [ "$STAGE" = true ]; then
  echo ""
  echo "=== Staging to GCS ==="
  for dest in $GCS_DESTS; do
    echo "  -> $dest"
    gcloud storage cp "$OUTPUT" "$dest"
  done
  echo "=== Staged ==="
  echo "Now point the results-api gene_constraint profile at $(basename "$OUTPUT")."
else
  echo ""
  echo "=== --stage not set: skipping GCS upload (produced $OUTPUT locally) ==="
fi
