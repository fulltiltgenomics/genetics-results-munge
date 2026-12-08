#!/bin/bash

# Reads the FinnGen single-cell SuSiE snp files of one modality and keeps the variants of
# good-purity credible sets (cs != -1, low_purity 0, the only ones the colocalization files
# reference after their filters): the columns munge_singlecell_coloc.py needs, one header,
# gzipped. The snp files carry every variant of every fine-mapped region (~300 GB for eQTL,
# ~180 GB for caQTL), so each is downloaded, filtered and deleted in turn; piping
# `gcloud storage cat` instead ran at a few MB/s a file, about ten times slower.
#
# In these files `trait` is the per-cell-type dataset and `region` the gene or peak; the
# fine-mapping region the colocalization names a credible set by comes from the colocQC file.

set -euo pipefail

if [ $# -lt 2 ]; then
    echo "Usage: $0 <gs://.../susie/*.SUSIE.snp.bgz glob> <output.tsv.gz> [parallel jobs]"
    exit 1
fi
glob=$1
output=$2
jobs=${3:-4}

files=$(gcloud storage ls "$glob")
[ -n "$files" ] || { echo "no files match $glob" >&2; exit 1; }
echo "$(echo "$files" | wc -l) files" >&2

tmp=$(mktemp -d -p .)
trap 'rm -rf "$tmp"' EXIT

# the column positions are fixed, so a file with another header fails the run
cat > "$tmp/filter.awk" <<'AWK'
BEGIN { FS = OFS = "\t" }
NR == 1 {
    if ($1 != "trait" || $2 != "region" || $5 != "chromosome" || $6 != "position" || $16 != "cs" || $18 != "low_purity") {
        print "unexpected header" > "/dev/stderr"; exit 1
    }
    next
}
$16 != "-1" && $18 == "0" { print $1, $2, $5, $6, $7, $8, $10, $11, $12, $16, $17, $18 }
AWK

extract() {
    local out="$tmp/$(basename "$1").tsv"
    gcloud storage cp -q "$1" "$out.bgz"
    bgzip -dc "$out.bgz" | mawk -f "$tmp/filter.awk" > "$out.part"
    rm "$out.bgz"
    mv "$out.part" "$out"
}
export -f extract
export tmp
echo "$files" | xargs -P "$jobs" -I{} bash -c 'set -euo pipefail; extract "$1"' _ {}

{
    printf 'dataset\ttrait\tchromosome\tposition\tallele1\tallele2\tbeta\tse\tp\tcs\tcs_specific_prob\tlow_purity\n'
    cat "$tmp"/*.tsv
} | gzip > "$output"
echo "$(zcat "$output" | tail -n +2 | wc -l) good-purity credible-set variants -> $output" >&2
