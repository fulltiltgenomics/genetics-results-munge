#!/usr/bin/env python3
"""JASPAR 2026 motif sites that lie inside an ENCODE4 TF ChIP-seq peak of the same factor.

Input: UCSC's JASPAR2026.bb (hg38, ~20 billion rows, 196 GB), streamed one window at a time through
bigBedToBed over its URL - it does not fit on disk.  Each window's rows pass through an awk filter that
drops every row whose TFName names no ChIP'd factor before Python sees it; Python then does the
containment test vectorised per factor.  The udc cache bigBedToBed keeps of the remote blocks is cleared
after every window, so the cache never holds more than one window.

Outputs under --out:

  chr<N>.tsv.gz     chr, site_start, site_end, strand, tf, motif_id, score, ccre_id - the
                    tf_motif_sites loader contract; sorted by site_start within each window.
  chr<N>.json       per-chromosome counts: input rows, rows surviving the name filter, kept rows,
                    kept-row score histograms with and without a cCRE, kept rows per factor, the TFName
                    census of every input row (for the name-match report), wall time, udc bytes,
                    window retries.  Written last, after the tsv is in place: it is the completion
                    marker, so a rerun skips a chromosome that has one and redoes one that has only a tsv.

A window whose bigBedToBed or awk fails is retried from scratch, with backoff, up to TRIES times; its
rows are held until it has streamed to the end, so a failed attempt adds nothing to the output.

Rules:
  name match   case-insensitive exact match of TFName to a ChIP factor in --factors.  A heterodimer
               matrix (TFName "A::B") matches each member separately: it is kept inside a peak of
               either, the output tf is the factor whose peak contains it, so a site inside peaks of
               both members gives two rows; motif_id is unchanged.  A homodimer ("A::A") gives one row.
  containment  the site lies entirely inside a peak: peak_start <= site_start and site_end <= peak_end,
               both 0-based half-open as in the sources.
  ccre_id      the registry cCRE the site overlaps by at least 1 bp, empty when none.  The registry is
               non-overlapping, but a site can still straddle two adjacent cCREs: then the one with the
               larger overlap wins, ties to the one with the lower start.
  score        the track's integer score, -log10(p) * 100 capped at 1000 (per the UCSC JASPAR track
               description: 0 = p 1, 1000 = p <= 1e-10); kept as is.
  windows      bigBedToBed returns every item overlapping a window, so an item is taken only in the
               window that holds its start - none is counted twice or lost at a boundary.
"""
import argparse
import collections
import gzip
import json
import os
import shutil
import subprocess
import sys
import time

import numpy as np
import pandas as pd

JASPAR_URL = "https://hgdownload.soe.ucsc.edu/gbdb/hg38/jaspar/JASPAR2026.bb"
DATA = "/mnt/disks/data/encode"
# with 1M-row chunks the python process stays under ~0.4 GB, so three streams fit a 10 GB budget
CHUNK_ROWS = 1_000_000
TRIES = 3
# minutes, not seconds: a UCSC outage fails every stream at once and outlasts a backoff of seconds
BACKOFF_SECONDS = (300, 900)

# the filter reads the factor list, drops rows starting before the window, counts every TFName and
# prints one line per matched member; census lines go to a separate file so the data pipe stays plain.
AWK_FILTER = r"""
BEGIN { FS = OFS = "\t"
        while ((getline f < ffile) > 0) F[toupper(f)] = 1 }
$2 < wstart { next }
{ census[$7]++; n = split(toupper($7), m, "::"); hit = 0
  for (i = 1; i <= n; i++)
    if ((m[i] in F) && !(m[i] in seen)) { seen[m[i]] = 1; hit = 1; print $2, $3, $6, $4, $5, m[i] }
  for (k in seen) delete seen[k]
  if (hit) survived++ }
END { for (k in census) print k, census[k] > cfile
      print "__survived__", survived + 0 > cfile }
"""


def chrom_name(code):
    return "chr" + {23: "X", 24: "Y"}.get(code, str(code))


def du_bytes(path):
    # block usage, not apparent size: udc keeps a sparse file as large as the whole bigBed
    out = subprocess.run(["du", "-s", "--block-size=1", path], capture_output=True, text=True, check=True)
    return int(out.stdout.split()[0])


def reset_dir(path):
    shutil.rmtree(path, ignore_errors=True)
    os.makedirs(path)


def chrom_size(bin_dir, udc, url, chrom):
    out = subprocess.run([f"{bin_dir}/bigBedInfo", f"-udcDir={udc}", "-chroms", url],
                         capture_output=True, text=True, check=True).stdout
    for line in out.splitlines():
        parts = line.split()
        if len(parts) == 3 and parts[0] == chrom:
            return int(parts[2])
    sys.exit(f"{chrom} not in {url}")


def load_factors(path):
    factors = pd.read_csv(path, sep="\t", usecols=["factor"])["factor"].tolist()
    upper = {}
    for f in factors:
        if f.upper() in upper:
            sys.exit(f"factors {upper[f.upper()]} and {f} collide case-insensitively")
        upper[f.upper()] = f
    return upper


def load_peaks(path):
    """factor -> (starts, running max of ends): a site is contained iff the running max end over the
    peaks starting at or before it reaches its end, which also handles overlapping peaks of a factor."""
    p = pd.read_csv(path, sep="\t", header=None, usecols=[1, 2, 3], names=["start", "end", "factor"],
                    dtype={"start": np.int64, "end": np.int64, "factor": str})
    index = {}
    for factor, g in p.groupby("factor", sort=False):
        g = g.sort_values("start", kind="stable")
        index[factor] = (g["start"].to_numpy(), np.maximum.accumulate(g["end"].to_numpy()))
    return index, len(p)


def load_ccres(path, chrom):
    c = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3], names=["chrom", "start", "end", "id"])
    c = c[c["chrom"] == chrom].sort_values("start")
    starts, ends = c["start"].to_numpy(), c["end"].to_numpy()
    if len(c) > 1 and (starts[1:] < ends[:-1]).any():
        sys.exit("cCRE registry overlaps itself; the larger-overlap rule below assumes it does not")
    return starts, ends, c["id"].to_numpy(dtype=object), int((ends - starts).min())


def assign_ccre(s, e, cs, ce, cid, min_len):
    """Larger overlap wins, ties to the lower start; candidates are the cCREs starting before the site
    end, newest first, as many as a site of this chunk's longest length could reach."""
    out = np.full(len(s), None, dtype=object)
    if len(s) == 0 or len(cs) == 0:
        return out
    last = np.searchsorted(cs, e, side="left") - 1
    best_ov = np.zeros(len(s), dtype=np.int64)
    best = np.full(len(s), -1, dtype=np.int64)
    reach = 2 + int((e - s).max()) // min_len
    # walk from the lowest-start candidate up, replacing only on a strictly larger overlap, so ties keep
    # the lower start
    for k in range(reach - 1, -1, -1):
        j = last - k
        ok = j >= 0
        jj = np.where(ok, j, 0)
        ov = np.where(ok, np.minimum(e, ce[jj]) - np.maximum(s, cs[jj]), 0)
        better = ov > best_ov
        best_ov = np.where(better, ov, best_ov)
        best = np.where(better, jj, best)
    has = best >= 0
    out[has] = cid[best[has]]
    return out


class WindowFailed(Exception):
    pass


def stream_window(args, chrom, wstart, wend, census, survived_box):
    cfile = os.path.join(args.work, f"census.{chrom}.{wstart}.tsv")
    bb = subprocess.Popen([f"{args.bin_dir}/bigBedToBed", f"-udcDir={args.udc}", f"-chrom={chrom}",
                           f"-start={wstart}", f"-end={wend}", args.bigbed, "/dev/stdout"],
                          stdout=subprocess.PIPE)
    awk = subprocess.Popen(["mawk", "-v", f"wstart={wstart}", "-v", f"ffile={args.factor_names}",
                            "-v", f"cfile={cfile}", AWK_FILTER], stdin=bb.stdout, stdout=subprocess.PIPE)
    bb.stdout.close()
    try:
        try:
            reader = pd.read_csv(awk.stdout, sep="\t", header=None, chunksize=CHUNK_ROWS,
                                 names=["start", "end", "strand", "motif", "score", "factor"],
                                 dtype={"start": np.int64, "end": np.int64, "strand": str, "motif": str,
                                        "score": np.int64, "factor": str})
            for chunk in reader:
                yield chunk
        except pd.errors.EmptyDataError:
            pass
        for proc, name in ((awk, "mawk"), (bb, "bigBedToBed")):
            if proc.wait() != 0:
                raise WindowFailed(f"{name} exited {proc.returncode} on {chrom}:{wstart}-{wend}")
    finally:
        for proc in (bb, awk):
            if proc.poll() is None:
                proc.kill()
                proc.wait()
        awk.stdout.close()
    with open(cfile) as fh:
        for line in fh:
            k, v = line.rstrip("\n").split("\t")
            if k == "__survived__":
                survived_box[0] += int(v)
            else:
                census[k] += int(v)
    os.remove(cfile)


def process_window(args, chrom, code, wstart, wend, upper, peaks, ccres):
    """Everything one window contributes, held back until the window has streamed to the end, so a
    failed attempt leaves nothing behind in the output or the counts."""
    census = collections.Counter()
    survived = [0]
    n_filtered = 0
    kept = []
    for chunk in stream_window(args, chrom, wstart, wend, census, survived):
        n_filtered += len(chunk)
        s, e = chunk["start"].to_numpy(), chunk["end"].to_numpy()
        keep = np.zeros(len(chunk), dtype=bool)
        for fu, idx in chunk.groupby("factor", sort=False).indices.items():
            ix = peaks.get(upper[fu])
            if ix is None:
                continue
            ps, pe_max = ix
            j = np.searchsorted(ps, s[idx], side="right") - 1
            ok = j >= 0
            keep[idx[ok]] = pe_max[j[ok]] >= e[idx[ok]]
        k = chunk[keep].copy()
        if len(k):
            kept.append(k)
    if not kept:
        return None, census, survived[0], n_filtered
    k = pd.concat(kept, ignore_index=True)
    k["tf"] = k["factor"].map(upper)
    k["ccre_id"] = assign_ccre(k["start"].to_numpy(), k["end"].to_numpy(), *ccres)
    # sorted per window rather than per chunk, so the row order does not depend on CHUNK_ROWS
    k = k.sort_values(["start", "end", "tf", "motif"], kind="stable")
    k.insert(0, "chr", code)
    return k, census, survived[0], n_filtered


def munge_chrom(args, code, upper):
    chrom = chrom_name(code)
    out_path = os.path.join(args.out, f"chr{code}.tsv.gz")
    json_path = os.path.join(args.out, f"chr{code}.json")
    # the json is the completion marker: written only after the tsv is in place
    if os.path.exists(json_path):
        print(f"{chrom}: {json_path} exists, skipped", flush=True)
        return
    t0 = time.time()
    peaks, n_peaks = load_peaks(os.path.join(args.peaks_dir, f"chr{code}.tsv.gz"))
    ccres = load_ccres(args.ccre, chrom)
    size = chrom_size(args.bin_dir, args.udc, args.bigbed, chrom)

    census = collections.Counter()
    survived = [0]
    n_filtered = n_kept = 0
    hist = {"ccre": np.zeros(1001, np.int64), "no_ccre": np.zeros(1001, np.int64)}
    per_factor = collections.Counter()
    udc_total = udc_peak = 0
    windows = []
    retries = []

    gz = subprocess.Popen(["pigz", "-p", "2", "-4", "-c"], stdin=subprocess.PIPE,
                          stdout=open(out_path + ".tmp", "wb"))
    gz.stdin.write(b"chr\tsite_start\tsite_end\tstrand\ttf\tmotif_id\tscore\tccre_id\n")

    for wstart in range(0, size, args.window):
        wend = min(wstart + args.window, size)
        tw = time.time()
        for attempt in range(1, TRIES + 1):
            try:
                k, w_census, w_survived, w_filtered = process_window(
                    args, chrom, code, wstart, wend, upper, peaks, ccres)
                break
            except Exception as exc:  # noqa: BLE001 - a dropped connection surfaces as any of several
                udc = du_bytes(args.udc)
                udc_total += udc
                udc_peak = max(udc_peak, udc)
                reset_dir(args.udc)
                retries.append({"start": wstart, "attempt": attempt, "error": repr(exc)[:500]})
                print(f"{chrom}:{wstart}-{wend} attempt {attempt} failed: {exc!r}", flush=True)
                if attempt == TRIES:
                    sys.exit(f"{chrom}:{wstart}-{wend} failed {TRIES} times")
                time.sleep(BACKOFF_SECONDS[attempt - 1])
        census.update(w_census)
        survived[0] += w_survived
        n_filtered += w_filtered
        if k is not None:
            in_ccre = k["ccre_id"].notna().to_numpy()
            sc = np.clip(k["score"].to_numpy(), 0, 1000)
            hist["ccre"] += np.bincount(sc[in_ccre], minlength=1001)
            hist["no_ccre"] += np.bincount(sc[~in_ccre], minlength=1001)
            per_factor.update(k["tf"].value_counts().to_dict())
            n_kept += len(k)
            k[["chr", "start", "end", "strand", "tf", "motif", "score", "ccre_id"]].to_csv(
                gz.stdin, sep="\t", header=False, index=False, na_rep="")
        udc = du_bytes(args.udc)
        udc_total += udc
        udc_peak = max(udc_peak, udc)
        reset_dir(args.udc)
        windows.append({"start": wstart, "end": wend, "seconds": round(time.time() - tw, 1), "udc_bytes": udc})
        print(f"{chrom}:{wstart}-{wend} {time.time() - tw:.1f}s udc {udc / 1e6:.0f} MB input "
              f"{sum(census.values()):,} filtered {n_filtered:,} kept {n_kept:,}", flush=True)

    gz.stdin.close()
    if gz.wait() != 0:
        sys.exit("pigz failed")
    os.replace(out_path + ".tmp", out_path)
    summary = {
        "chrom": chrom, "chr": code, "n_peaks": n_peaks,
        "input_rows": sum(census.values()), "rows_surviving_name_filter": survived[0],
        "member_rows_after_name_filter": n_filtered, "kept_rows": n_kept,
        "score_hist": {k: v.tolist() for k, v in hist.items()},
        "kept_per_factor": dict(per_factor.most_common()),
        "tfname_census": dict(census.most_common()),
        "wall_seconds": round(time.time() - t0, 1), "udc_bytes_total": udc_total,
        "udc_bytes_peak": udc_peak, "window": args.window, "windows": windows, "retries": retries,
    }
    with open(json_path + ".tmp", "w") as fh:
        json.dump(summary, fh)
    os.replace(json_path + ".tmp", json_path)
    print(json.dumps({k: v for k, v in summary.items()
                      if k not in ("score_hist", "kept_per_factor", "tfname_census", "windows")}), flush=True)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--chr", type=int, action="append", required=True, help="loader chr code, repeatable")
    ap.add_argument("--bigbed", default=JASPAR_URL)
    ap.add_argument("--factors", default=f"{DATA}/out/tf_factors.tsv")
    ap.add_argument("--peaks-dir", default=f"{DATA}/out/tf_peaks")
    ap.add_argument("--ccre", default=f"{DATA}/raw/ccre/ENCFF420VPZ.bed.gz")
    ap.add_argument("--bin-dir", default=f"{DATA}/bin")
    # both per process, so parallel streams neither empty each other's cache nor share temp files
    ap.add_argument("--udc", default=f"{DATA}/work/motif/udc/{os.getpid()}",
                    help="udc cache dir, emptied after every window and removed at exit; never under /tmp")
    ap.add_argument("--work", default=f"{DATA}/work/motif/tmp/{os.getpid()}")
    ap.add_argument("--out", required=True)
    # bigBedToBed holds a whole window's items in memory: 5 Mb peaked at 2.45 GB RSS, 2 Mb under 0.8 GB
    ap.add_argument("--window", type=int, default=2_000_000)
    args = ap.parse_args()

    for d in (args.udc, args.work, args.out):
        os.makedirs(d, exist_ok=True)
    upper = load_factors(args.factors)
    args.factor_names = os.path.join(args.work, "factor_names.txt")
    with open(args.factor_names, "w") as fh:
        fh.write("\n".join(upper) + "\n")
    try:
        for code in args.chr:
            munge_chrom(args, code, upper)
    finally:
        shutil.rmtree(args.udc, ignore_errors=True)
        shutil.rmtree(args.work, ignore_errors=True)


if __name__ == "__main__":
    main()
