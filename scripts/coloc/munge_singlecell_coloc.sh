#!/bin/bash

# munge_singlecell_coloc.py, then the same sort, bgzip and tabix as munge_coloc_file.sh and
# munge_coloc_credset_file.sh, so the outputs merge with the other coloc files in the API.

set -euxo pipefail

SCRIPT_DIR="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"

if [ $# -ne 5 ]; then
    echo "Usage: $0 <colocQC.tsv.gz> <qtl_susie_cs.tsv.gz> <gwas SuSiE path template with {trait}> <gencode.genes.tsv> <output prefix>"
    exit 1
fi
prefix=$5

time python3 "${SCRIPT_DIR}/munge_singlecell_coloc.py" --qc "$1" --qtl-cs "$2" --gwas-susie "$3" --gene-table "$4" \
    --out-qc "$prefix.colocQC.munged.tsv" --out-credsets "$prefix.coloc.credsets.munged.tsv"

# both in byte order, which is what the API merges these files by: gene names mix upper and
# lower case
qc=$prefix.colocQC.munged.tsv
(head -1 "$qc"; tail -n +2 "$qc" | LC_ALL=C sort -T . -k19,19g -k20,20g -k21,21g -k5,5 -k7,7) | bgzip -@4 > "$qc.gz"
tabix -f -s 19 -b 20 -e 21 "$qc.gz"

cs=$prefix.coloc.credsets.munged.tsv
(head -1 "$cs"; tail -n +2 "$cs" | LC_ALL=C sort -T . -k6,6g -k7,7g -k8,8 -k9,9 -k3,3) | bgzip -@4 > "$cs.gz"
tabix -f -s 6 -b 7 -e 7 "$cs.gz"

rm -f "$qc" "$cs"
