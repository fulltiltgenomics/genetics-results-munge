#!/usr/bin/env python3
"""Final ccre load files: the cCRE activity intermediate plus per-cCRE TF evidence.

Reads --activity/chr<N>.json.gz (munge_ccre.py merge: one NDJSON object per cCRE with chr, ccre_start,
ccre_end, ccre_id, class, n_active_biosamples, activity) and --tf/chr<N>.tsv.gz (munge_tf_rpeaks.py:
ccre_id, tf, n_biosamples_bound, n_biosamples_tested, n_clusters, sorted by ccre_id then tf) and writes
--out/chr<N>.json.gz with the same objects plus n_tfs (0 when none) and tfs[{tf, n_biosamples_bound,
n_biosamples_tested}] sorted by tf.

Activity lines are extended as text rather than re-serialised: the activity arrays hold ~230M elements
and a json round trip of each line would dominate the run.  Every line's ccre_id is matched by regex and
one line in --parse-every is fully parsed to check the key set.

Every registry cCRE must come out exactly once: ids are checked against the agnostic registry BED, and
a TF-listed id that is not in the registry, or is listed on another chromosome, means the inputs come
from different registry versions and fails the run before any final-named file is written.  Every
chromosome with an activity file must have a TF file.  A run over fewer chromosome files than the
registry spans says so and skips the total-row check.
"""
import argparse
import gzip
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

CHR_CODE = {**{f"chr{i}": i for i in range(1, 23)}, "chrX": 23, "chrY": 24}
ACTIVITY_KEYS = ["chr", "ccre_start", "ccre_end", "ccre_id", "class", "n_active_biosamples", "activity"]
ID_RE = re.compile(r'"ccre_id":"([^"]+)"')


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def load_registry(path):
    by_code = {}
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.split("\t", 4)
            by_code.setdefault(CHR_CODE.get(f[0]), set()).add(f[3])
    return by_code


def load_tfs(path):
    """ccre_id -> (n_tfs, pre-rendered tfs array)."""
    out = {}
    rd = subprocess.Popen(["pigz", "-dc", str(path)], stdout=subprocess.PIPE, text=True)
    prev, items = None, []
    for line in rd.stdout:
        cid, tf, nb, nt, _ = line.rstrip("\n").split("\t")
        if cid != prev:
            if prev is not None:
                out[prev] = (len(items), ",".join(items))
            if cid in out:
                sys.exit(f"{path}: rows of {cid} are not contiguous, so the file is not sorted by ccre_id")
            prev, items = cid, []
        items.append(f'{{"tf":{json.dumps(tf)},"n_biosamples_bound":{int(nb)},"n_biosamples_tested":{int(nt)}}}')
    if prev is not None:
        out[prev] = (len(items), ",".join(items))
    if rd.wait() != 0:
        sys.exit(f"pigz -dc failed on {path}")
    return out


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--activity", type=Path, default=Path("/mnt/disks/data/encode/out/ccre_activity"))
    ap.add_argument("--tf", type=Path, default=Path("/mnt/disks/data/encode/out/tf_by_ccre"))
    ap.add_argument("--registry", type=Path, default=Path("/mnt/disks/data/encode/raw/ccre/ENCFF420VPZ.bed.gz"))
    ap.add_argument("--out", type=Path, default=Path("/mnt/disks/data/encode/out/ccre"))
    ap.add_argument("--parse-every", type=int, default=1000)
    args = ap.parse_args()

    registry = load_registry(args.registry)
    if None in registry:
        sys.exit("registry has chromosomes with no chr code")
    n_registry = sum(len(s) for s in registry.values())
    all_ids = set().union(*registry.values())

    present = {int(m.group(1)): p for p in args.activity.glob("chr*.json.gz")
               if (m := re.fullmatch(r"chr(\d+)\.json\.gz", p.name))}
    missing = sorted(set(registry) - set(present))
    extra = sorted(set(present) - set(registry))
    if extra:
        sys.exit(f"activity files for chromosomes the registry lacks: {extra}")
    tf_codes = {int(m.group(1)) for p in args.tf.glob("chr*.tsv.gz")
                if (m := re.fullmatch(r"chr(\d+)\.tsv\.gz", p.name))}
    if not tf_codes:
        sys.exit(f"no TF evidence files in {args.tf}")
    # a missing file would otherwise read as "no TFs" and write n_tfs 0 for a whole chromosome
    no_tf = sorted(set(present) - tf_codes)
    if no_tf:
        sys.exit(f"activity files exist for chr codes {no_tf} but {args.tf} has no TF file for them")
    args.out.mkdir(parents=True, exist_ok=True)

    total = with_tf = 0
    tf_not_in_registry, tf_on_other_chrom = 0, 0
    staged = []
    for code in sorted(present):
        t0 = time.time()
        tfs = load_tfs(args.tf / f"chr{code}.tsv.gz")
        expected = registry[code]
        seen = set()
        out_path = args.out / f"chr{code}.json.gz"
        tmp = out_path.with_suffix(".gz.part")
        rd = subprocess.Popen(["pigz", "-dc", str(present[code])], stdout=subprocess.PIPE)
        with open(tmp, "wb") as raw:
            wr = subprocess.Popen(["pigz", "-p", "2", "-6"], stdin=subprocess.PIPE, stdout=raw)
            buf = []
            for i, line in enumerate(rd.stdout):
                s = line.decode().rstrip("\n")
                m = ID_RE.search(s)
                if not m or not s.endswith("}"):
                    sys.exit(f"chr{code}: malformed line {i + 1}")
                cid = m.group(1)
                if i % args.parse_every == 0:
                    obj = json.loads(s)
                    if list(obj) != ACTIVITY_KEYS or obj["chr"] != code or obj["ccre_id"] != cid:
                        sys.exit(f"chr{code}: line {i + 1} keys {list(obj)} do not match {ACTIVITY_KEYS}")
                if cid in seen:
                    sys.exit(f"chr{code}: {cid} appears twice")
                if cid not in expected:
                    sys.exit(f"chr{code}: {cid} is not a registry cCRE of this chromosome")
                seen.add(cid)
                n, arr = tfs.pop(cid, (0, ""))
                with_tf += n > 0
                buf.append(f'{s[:-1]},"n_tfs":{n},"tfs":[{arr}]}}\n')
                if len(buf) >= 2000:
                    wr.stdin.write("".join(buf).encode())
                    buf = []
            wr.stdin.write("".join(buf).encode())
            wr.stdin.close()
            if wr.wait() != 0 or rd.wait() != 0:
                sys.exit(f"pigz failed on chr{code}")
        if seen != expected:
            sys.exit(f"chr{code}: {len(expected - seen)} registry cCREs missing from the activity file")
        for cid in tfs:
            if cid in all_ids:
                tf_on_other_chrom += 1
            else:
                tf_not_in_registry += 1
        staged.append((tmp, out_path))
        total += len(seen)
        log(f"chr{code}: {len(seen)} cCREs written, {len(tfs)} TF-listed ids unmatched, {time.time() - t0:.0f}s")

    # still check the registry membership of TF ids on chromosomes that had no activity file to join
    unread_tf = sorted(tf_codes - set(present))
    for code in unread_tf:
        tf_not_in_registry += sum(cid not in all_ids for cid in load_tfs(args.tf / f"chr{code}.tsv.gz"))
    summary = {
        "chromosomes_written": sorted(present),
        "chromosomes_missing_activity": missing,
        "rows_written": total,
        "registry_rows": n_registry,
        "ccres_with_tf": with_tf,
        "tf_listed_ids_not_in_registry": tf_not_in_registry,
        "tf_listed_ids_on_another_chromosome": tf_on_other_chrom,
        "tf_files_not_joined_for_lack_of_activity": unread_tf,
    }
    log(json.dumps(summary))
    if tf_not_in_registry or tf_on_other_chrom:
        for tmp, _ in staged:
            tmp.unlink()
        sys.exit("TF evidence names cCREs the registry does not place on that chromosome; "
                 "the inputs are from different registry versions, nothing written")
    for tmp, out_path in staged:
        os.replace(tmp, out_path)
    if missing:
        log(f"INCOMPLETE: no activity file for chr codes {missing}; the final run is still owed")
        sys.exit(3)
    if total != n_registry:
        sys.exit(f"wrote {total} rows, registry has {n_registry}")


if __name__ == "__main__":
    main()
