#!/usr/bin/env python3
"""Assemble one ENCODE release prefix from the munge outputs: count rows, write manifest.json, upload.

  assemble_release.py <release> [--out /mnt/disks/data/encode/out] [--dry-run]

Layout under gs://daly-genetics-results/encode/releases/<release>/, read from --out:
  ccre/*.json.gz             (assemble_ccre.py)
  ccre_gene_links/*.json.gz  (munge_re2g.py)
  encode_biosamples.tsv      (build_manifest.py)
  tf_motif_sites/*.tsv.gz    (munge_motif_sites.py)
  manifest.json              {"files": {table: [relative paths]}, "rows": {table: total}}, the shape
                             genetics-results-db's scripts/load_encode.sh reads

Rows are counted by decompressing every file, because load_encode.sh stages a table only when its
row count equals the manifest's; a count copied from a step's summary would let a truncated file
through that check. NDJSON rows are lines; TSV rows are lines less the header, and every file of a
TSV table must carry the same header. Where a data file has a `<stem>.json` marker with kept_rows
(munge_motif_sites.py writes one per finished chromosome), the count must equal it; for
tf_motif_sites the marker is mandatory, since a chromosome file without one is a run still in
progress. No gzip may exceed 4 GB (BigQuery refuses it).

Refuses a release prefix that already holds any object, and uploads with --no-clobber, so nothing in
GCS is overwritten or deleted. The manifest is uploaded last: a release whose upload died part-way has
no manifest, and load_encode.sh refuses it.

--dry-run counts and writes the manifest under --workdir without touching GCS.
"""
import argparse
import gzip
import json
import os
import subprocess
import sys
from concurrent.futures import ProcessPoolExecutor
from glob import glob

GCS_RELEASES = "gs://daly-genetics-results/encode/releases"
GZIP_LIMIT = 4 * 1024 ** 3
# table -> (glob relative to --out, has a header line)
TABLES = {
    "ccre": ("ccre/*.json.gz", False),
    "ccre_gene_links": ("ccre_gene_links/*.json.gz", False),
    "encode_biosamples": ("encode_biosamples.tsv", True),
    "tf_motif_sites": ("tf_motif_sites/*.tsv.gz", True),
}
MARKER_REQUIRED = {"tf_motif_sites"}


def count_lines(path):
    """Return (lines, first line) of a plain or gzipped file; a last line without a newline counts."""
    opener = gzip.open if path.endswith(".gz") else open
    n, last, first = 0, b"\n", None
    with opener(path, "rb") as f:
        while chunk := f.read(1 << 24):
            if first is None:
                first = chunk.split(b"\n", 1)[0]
            n += chunk.count(b"\n")
            last = chunk[-1:]
    return n + (last != b"\n"), first


def marker_rows(path):
    stem = path.removesuffix(".gz").rsplit(".", 1)[0]
    try:
        with open(stem + ".json") as f:
            return json.load(f)["kept_rows"]
    except FileNotFoundError:
        return None


def gcs_prefix_objects(uri):
    r = subprocess.run(["gcloud", "storage", "ls", uri + "/**"], capture_output=True, text=True)
    if r.returncode == 0:
        return r.stdout.split()
    if "matched no objects" in r.stderr:
        return []
    sys.exit(f"cannot list {uri}: {r.stderr.strip()}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("release")
    ap.add_argument("--out", default="/mnt/disks/data/encode/out")
    ap.add_argument("--workdir", default="/mnt/disks/data/encode/work/releases")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--dry-run", action="store_true")
    args = ap.parse_args()
    if not args.release or "/" in args.release:
        sys.exit(f"bad release name {args.release!r}")
    dest = f"{GCS_RELEASES}/{args.release}"

    # checked before the slow count so a name clash fails at once; checked again before uploading
    if not args.dry_run and gcs_prefix_objects(dest):
        sys.exit(f"{dest}/ already holds objects; pick a new release name")

    files = {}
    for table, (pattern, _) in TABLES.items():
        paths = sorted(glob(os.path.join(args.out, pattern)))
        if not paths:
            sys.exit(f"no files for {table} under {args.out}/{pattern}")
        for p in paths:
            if p.endswith(".gz") and os.path.getsize(p) > GZIP_LIMIT:
                sys.exit(f"{p} is over 4 GB")
        files[table] = paths

    every = [p for paths in files.values() for p in paths]
    with ProcessPoolExecutor(args.jobs) as pool:
        counted = dict(zip(every, pool.map(count_lines, every)))

    errors, rows = [], {}
    for table, (_, header) in TABLES.items():
        total, headers = 0, set()
        for p in files[table]:
            n, first = counted[p]
            if header:
                headers.add(first)
                n -= 1
            expect = marker_rows(p)
            if expect is None and table in MARKER_REQUIRED:
                errors.append(f"{p}: no json marker, so the munge has not finished this file")
            elif expect is not None and expect != n:
                errors.append(f"{p}: {n} rows, marker says {expect}")
            total += n
        if len(headers) > 1:
            errors.append(f"{table}: files disagree on the header line")
        rows[table] = total
        print(f"{table}: {len(files[table])} files, {total} rows", flush=True)
    if errors:
        sys.exit("\n".join(errors))

    manifest = {"files": {t: [os.path.relpath(p, args.out) for p in ps] for t, ps in files.items()},
                "rows": rows}
    local = os.path.join(args.workdir, args.release, "manifest.json")
    os.makedirs(os.path.dirname(local), exist_ok=True)
    with open(local, "w") as f:
        json.dump(manifest, f, indent=1)
        f.write("\n")
    print(f"manifest written to {local}")
    if args.dry_run:
        return

    if gcs_prefix_objects(dest):
        sys.exit(f"{dest}/ gained objects while counting; not uploading")
    for table, paths in files.items():
        rel_dir = os.path.dirname(manifest["files"][table][0])
        target = f"{dest}/{rel_dir}/" if rel_dir else f"{dest}/"
        subprocess.run(["gcloud", "storage", "cp", "--no-clobber", *paths, target], check=True)
    subprocess.run(["gcloud", "storage", "cp", "--no-clobber", local, f"{dest}/manifest.json"], check=True)

    uploaded = {u.removeprefix(dest + "/") for u in gcs_prefix_objects(dest)}
    missing = {p for ps in manifest["files"].values() for p in ps} - uploaded
    if missing or "manifest.json" not in uploaded:
        sys.exit(f"upload incomplete, missing: {sorted(missing) or ['manifest.json']}")
    print(f"release {dest}/ uploaded: {len(uploaded)} objects")


if __name__ == "__main__":
    main()
