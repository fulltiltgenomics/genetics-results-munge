#!/bin/sh
# genome-wide JASPAR motif-site munge: two streams under one memory cap each, logs and per-stream
# caches on the data disk.  The root disk is nearly full and an OOM kill takes the whole session down,
# hence the caps (2 x 3G stays inside a 10 GB budget) and nothing under /tmp.  Rerunnable: a
# chromosome whose json marker exists is skipped.
#
# streams are balanced by chromosome length, largest first (longest-processing-time greedy)
set -eu
SCRIPT=$(dirname "$0")/munge_motif_sites.py
PY=${PY:-/mnt/disks/data/venvs/munge/bin/python}
OUT=${OUT:-/mnt/disks/data/encode/out/tf_motif_sites}
LOGS=${LOGS:-/mnt/disks/data/encode/work/motif}
MEM=${MEM:-3G}
# a mirror (e.g. https://hgdownload-euro.soe.ucsc.edu/gbdb/hg38/jaspar/JASPAR2026.bb) when the primary
# host refuses; empty means the script's default
BIGBED=${BIGBED:-}
mkdir -p "$OUT" "$LOGS"

launch() {
    name=$1; shift
    args=""
    for c in "$@"; do args="$args --chr $c"; done
    [ -n "$BIGBED" ] && args="$args --bigbed $BIGBED"
    # shellcheck disable=SC2086
    nohup systemd-run --user --scope -p MemoryMax="$MEM" --unit="motif-$name-$$" \
        /usr/bin/time -v "$PY" "$SCRIPT" $args --out "$OUT" \
        --udc "$LOGS/udc/$name" --work "$LOGS/tmp/$name" > "$LOGS/$name.log" 2>&1 &
    echo "$name $!"
}

# two streams, not more: heavy parallel range requests may be what the primary host refused
launch a 1 4 5 23 9 11 12 15 17 20 19 22 21
launch b 2 3 6 7 8 10 13 14 16 18 24
