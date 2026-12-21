#!/bin/sh
# runs munge_ccre.py all, detached under a memory cap: an OOM kill on this machine otherwise takes the
# whole session with it.  Resumable: rerun after a failure and finished biosamples are skipped.
set -eu
PY=${PY:-/mnt/disks/data/venvs/munge/bin/python}
LOG=${LOG:-/mnt/disks/data/encode/work/ccre/munge_ccre.log}
mkdir -p "$(dirname "$LOG")"
here=$(cd "$(dirname "$0")" && pwd)
nohup systemd-run --user --scope -p MemoryMax=8G \
    "$PY" -u "$here/munge_ccre.py" all "$@" >>"$LOG" 2>&1 &
echo "pid $! log $LOG"
