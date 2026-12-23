#!/usr/bin/env python3
"""Download the ENCODE raw inputs named by manifest.tsv, verify them and archive them to GCS.

Fetched (portal files are md5-verified against the portal; UCSC files have no published md5 and are
checked by size against the server's Content-Length):
  - rE2G thresholded rE2G-model files and gene_list files for every re2g manifest row
  - ENCFF420VPZ, the agnostic cCRE BED
  - UCSC encode4/regulation: tfRpeak/TFrPeakClusters.bb and wgEncodeReg4TfChip_metadata.tsv
Archived: all of --rawdir, so build_manifest.py's outputs (the biosample_id ledger included) travel too.
Not fetched: the per-biosample cCRE files (streamed by the munge) and JASPAR2026.bb.

Idempotent: a local file whose size and md5 verify is kept, and the GCS step is an rsync that
never deletes.  Run build_manifest.py first.
"""
import argparse
import csv
import hashlib
import http.client
import json
import os
import subprocess
import sys
import time
import urllib.request
from concurrent.futures import ThreadPoolExecutor

PORTAL = "https://www.encodeproject.org"
UCSC = "https://hgdownload.soe.ucsc.edu/gbdb/hg38/encode4/regulation"
UCSC_FILES = ["tfRpeak/TFrPeakClusters.bb", "wgEncodeReg4TfChip_metadata.tsv"]
AGNOSTIC_CCRE_FILE = "ENCFF420VPZ"
GCS_PREFIX = "gs://daly-genetics-results/raw/encode"
WORKERS = 3


def md5_of(path):
    h = hashlib.md5()
    with open(path, "rb") as fh:
        while chunk := fh.read(1 << 22):
            h.update(chunk)
    return h.hexdigest()


def retrying(fn):
    for attempt in range(6):
        try:
            return fn()
        except (OSError, http.client.HTTPException) as e:
            if attempt == 5:
                raise
            wait = 5 * 2 ** attempt
            print(f"  retry in {wait}s: {e}", file=sys.stderr)
            time.sleep(wait)


def stream(url, dest):
    tmp = dest + ".part"
    with urllib.request.urlopen(url, timeout=120) as r, open(tmp, "wb") as out:
        while chunk := r.read(1 << 22):
            out.write(chunk)
    os.replace(tmp, dest)


def portal_ext(acc):
    req = urllib.request.Request(f"{PORTAL}/files/{acc}/?format=json&frame=object", headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=60) as r:
        return json.load(r)


def fetch_portal(job):
    acc, size, md5, ext, dest_dir = job
    name = f"{acc}{ext}"
    dest = os.path.join(dest_dir, name)
    if os.path.exists(dest) and os.path.getsize(dest) == size and md5_of(dest) == md5:
        return name, "kept"

    def go():
        stream(f"{PORTAL}/files/{acc}/@@download/{name}", dest)
        if md5_of(dest) != md5:
            os.remove(dest)
            raise OSError(f"md5 mismatch for {name}")
    retrying(go)
    return name, "downloaded"


def fetch_ucsc(rel, dest_dir):
    dest = os.path.join(dest_dir, os.path.basename(rel))
    url = f"{UCSC}/{rel}"
    def head_size():
        with urllib.request.urlopen(urllib.request.Request(url, method="HEAD"), timeout=60) as head:
            return int(head.headers["Content-Length"])
    size = retrying(head_size)
    if os.path.exists(dest) and os.path.getsize(dest) == size:
        return rel, "kept"
    retrying(lambda: stream(url, dest))
    if os.path.getsize(dest) != size:
        raise OSError(f"size mismatch for {rel}")
    return rel, "downloaded"


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--rawdir", default="/mnt/disks/data/encode/raw")
    ap.add_argument("--no-upload", action="store_true")
    args = ap.parse_args()

    dirs = {k: os.path.join(args.rawdir, k) for k in ("re2g", "ccre", "ucsc")}
    for d in dirs.values():
        os.makedirs(d, exist_ok=True)

    with open(os.path.join(args.rawdir, "manifest.tsv")) as fh:
        rows = [r for r in csv.DictReader(fh, delimiter="\t") if r["layer"] == "re2g"]
    jobs = []
    for r in rows:
        jobs.append((r["file_accession"], int(r["file_size"]), r["md5"], ".bed.gz", dirs["re2g"]))
        jobs.append((r["gene_list_accession"], int(r["gene_list_size"]), r["gene_list_md5"], ".bed.gz", dirs["re2g"]))
    agn = portal_ext(AGNOSTIC_CCRE_FILE)
    jobs.append((AGNOSTIC_CCRE_FILE, agn["file_size"], agn["md5sum"], ".bed.gz", dirs["ccre"]))

    failures = 0
    with ThreadPoolExecutor(WORKERS) as ex:
        results = list(ex.map(lambda j: _safe(fetch_portal, j), jobs))
        results += list(ex.map(lambda rel: _safe(fetch_ucsc, rel, dirs["ucsc"]), UCSC_FILES))
    for res in results:
        if isinstance(res, Exception):
            failures += 1
            print(f"FAILED: {res}", file=sys.stderr)
    kept = sum(1 for r in results if not isinstance(r, Exception) and r[1] == "kept")
    print(f"{len(results)} files: {kept} already present, {len(results) - kept - failures} downloaded, {failures} failed")
    if failures:
        sys.exit(1)

    if not args.no_upload:
        subprocess.run(["gcloud", "storage", "rsync", "--recursive", args.rawdir, GCS_PREFIX,
                        "--exclude", r".*\.part$"], check=True)


def _safe(fn, *a):
    try:
        return fn(*a)
    except Exception as e:  # one bad file must not hide the rest
        return e


if __name__ == "__main__":
    main()
