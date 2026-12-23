#!/usr/bin/env python3
"""Per-cCRE TF evidence and per-factor peak intervals from UCSC's ENCODE4 TF rPeak clusters.

Input: TFrPeakClusters.bb (hg38 encode4/regulation/tfRpeak), read one chromosome at a time through UCSC
bigBedToBed so the multi-GB BED text never touches disk.  Fields are checked against the file's autoSql
before anything is parsed.

Outputs under --out:

  tf_by_ccre/chr<N>.tsv.gz   ccre_id, tf, n_biosamples_bound, n_biosamples_tested, n_clusters;
                             sorted by ccre_id, then tf.  <N> is the loader's chr code (X=23, Y=24),
                             taken from the chromosome of the peak that lists the cCRE.
  tf_peaks/chr<N>.tsv.gz     chrom (with chr prefix, as in the source), start, end, factor, ccre_ids
                             (comma list, empty when the peak lists none); every peak, sorted by start,
                             end, factor.  Kept for the motif step, not loaded.
  tf_factors.tsv             factor, n_experiments, n_biosamples_tested, n_peaks.
  tf_summary.json            the counts this script reports.

Counting rule.  "ubiquity" in the source is experiments with the peak / experiments for the factor, not
biosamples; json_table maps biosample term name -> {experiment: file} for the experiments that have the
peak.  So:
  n_biosamples_bound   size of the union, over every cluster of that factor listing the cCRE, of the
                       json_table biosample terms.  Several clusters of one factor can list one cCRE
                       (overlapping or adjacent peaks); a union, not a sum, so a biosample is never
                       counted twice.
  n_biosamples_tested  distinct biosample terms across every experiment of the factor anywhere in the
                       file - per factor, the same for every cCRE.  An experiment with no peak at all
                       would be invisible here; the per-factor experiment count is compared with the
                       ubiquity denominator and a difference fails the run.
Biosamples are ENCODE term names (e.g. K562), the only biosample key the file carries, so two donors of
one term count once.  Factor names are used as given.
"""
import argparse
import collections
import json
import os
import re
import subprocess
import sys
import time
from pathlib import Path

import numpy as np

CHR_CODE = {**{f"chr{i}": i for i in range(1, 23)}, "chrX": 23, "chrY": 24}
EXPECTED_FIELDS = ["chrom", "chromStart", "chromEnd", "name", "score", "strand", "thickStart", "thickEnd",
                   "color", "blockCount", "blockSizes", "chromStarts", "factor", "ubiquity", "cCRE", "exp",
                   "json_table"]
EXPECTED_ROWS = 21_853_840


def log(msg):
    print(time.strftime("%H:%M:%S"), msg, flush=True)


def autosql_fields(bin_dir, bb):
    out = subprocess.run([str(bin_dir / "bigBedInfo"), "-as", str(bb)], check=True, capture_output=True,
                         text=True).stdout
    body = out[out.index("(") + 1:out.rindex(")")]
    return [m.group(1) for m in re.finditer(r"^\s*\S+(?:\[\w+\])?\s+(\w+);", body, re.M)]


def chroms(bin_dir, bb):
    out = subprocess.run([str(bin_dir / "bigBedInfo"), "-chroms", str(bb)], check=True, capture_output=True,
                         text=True).stdout
    return [ln.split()[0] for ln in out.splitlines() if ln.startswith("\t")]


class Gz:
    """pigz writer that only appears under its final name once complete."""

    def __init__(self, path):
        self.path, self.tmp = path, path.with_suffix(path.suffix + ".part")
        self.raw = open(self.tmp, "wb")
        self.proc = subprocess.Popen(["pigz", "-p", "2", "-6"], stdin=subprocess.PIPE, stdout=self.raw)
        self.buf = []

    def write(self, s):
        self.buf.append(s)
        if len(self.buf) >= 5000:
            self.proc.stdin.write("".join(self.buf).encode())
            self.buf = []

    def close(self):
        self.proc.stdin.write("".join(self.buf).encode())
        self.proc.stdin.close()
        if self.proc.wait() != 0:
            raise RuntimeError(f"pigz failed for {self.path}")
        self.raw.close()
        os.replace(self.tmp, self.path)


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--bb", type=Path, default=Path("/mnt/disks/data/encode/raw/ucsc/TFrPeakClusters.bb"))
    ap.add_argument("--bin", type=Path, default=Path("/mnt/disks/data/encode/bin"),
                    help="directory holding bigBedToBed and bigBedInfo")
    ap.add_argument("--out", type=Path, default=Path("/mnt/disks/data/encode/out"))
    ap.add_argument("--chroms", help="comma list, for a test run; the row-count check is skipped")
    args = ap.parse_args()

    fields = autosql_fields(args.bin, args.bb)
    if fields != EXPECTED_FIELDS:
        sys.exit(f"autoSql fields differ from what this script parses: {fields}")
    all_chroms = chroms(args.bin, args.bb)
    unmapped = [c for c in all_chroms if c not in CHR_CODE]
    if unmapped:
        sys.exit(f"chromosomes with no chr code: {unmapped}")
    todo = args.chroms.split(",") if args.chroms else all_chroms

    by_ccre_dir, peaks_dir = args.out / "tf_by_ccre", args.out / "tf_peaks"
    by_ccre_dir.mkdir(parents=True, exist_ok=True)
    peaks_dir.mkdir(parents=True, exist_ok=True)

    factor_idx, factors = {}, []
    biosample_idx = {}
    factor_exps = collections.defaultdict(dict)  # factor -> experiment -> biosample index
    factor_denominators = collections.defaultdict(set)
    factor_peaks = collections.Counter()
    n_rows = n_no_ccre = bases = 0
    n_pairs = n_pairs_multi = 0
    ubiquity_mismatch = 0
    staged = []

    for chrom in todo:
        t0 = time.time()
        code = CHR_CODE[chrom]
        proc = subprocess.Popen([str(args.bin / "bigBedToBed"), f"-chrom={chrom}", str(args.bb), "stdout"],
                                stdout=subprocess.PIPE, text=True, bufsize=1 << 20)
        agg = {}  # (ccre_id, factor index) -> [biosample bitmask, n_clusters]
        peaks = Gz(peaks_dir / f"chr{code}.tsv.gz")
        group, group_start = [], None
        cov_start = cov_end = -1
        chrom_rows = 0
        for line in proc.stdout:
            f = line.rstrip("\n").split("\t")
            if len(f) != 17:
                sys.exit(f"{chrom}: {len(f)} fields in row {chrom_rows + 1}")
            if f[0] != chrom:
                sys.exit(f"bigBedToBed -chrom={chrom} returned {f[0]}")
            start, end, factor = int(f[1]), int(f[2]), f[12]
            chrom_rows += 1
            fi = factor_idx.get(factor)
            if fi is None:
                fi = factor_idx[factor] = len(factors)
                factors.append(factor)
            factor_peaks[factor] += 1
            num, den = (int(x) for x in f[13].split("/"))
            factor_denominators[factor].add(den)
            mask, n_exp = 0, 0
            exps = factor_exps[factor]
            # a duplicated term key in this column keeps only its last value
            for term, runs in json.loads(f[16]).items():
                bi = biosample_idx.get(term)
                if bi is None:
                    bi = biosample_idx[term] = len(biosample_idx)
                mask |= 1 << bi
                for exp in runs:
                    exps[exp] = bi
                    n_exp += 1
            if n_exp != num:
                ubiquity_mismatch += 1
            ccres = f[14]
            if not ccres:
                n_no_ccre += 1
            else:
                for cid in ccres.split(","):
                    key = (cid, fi)
                    cur = agg.get(key)
                    if cur is None:
                        agg[key] = [mask, 1]
                    else:
                        cur[0] |= mask
                        cur[1] += 1

            # source is sorted by start; finish the tie-break on (end, factor) within one start
            if group_start is not None and start < group_start:
                sys.exit(f"{chrom}: source not sorted by start at {start}")
            if start != group_start:
                for g in sorted(group):
                    peaks.write(f"{chrom}\t{g[0]}\t{g[1]}\t{g[2]}\t{g[3]}\n")
                group, group_start = [], start
            group.append((start, end, factor, ccres))

            if start > cov_end:
                bases += cov_end - cov_start
                cov_start, cov_end = start, end
            elif end > cov_end:
                cov_end = end
        for g in sorted(group):
            peaks.write(f"{chrom}\t{g[0]}\t{g[1]}\t{g[2]}\t{g[3]}\n")
        bases += cov_end - cov_start
        if proc.wait() != 0:
            sys.exit(f"bigBedToBed failed on {chrom}")
        peaks.close()
        n_rows += chrom_rows

        # n_biosamples_tested is only known once every chromosome is read, so stage bound counts first
        stage = by_ccre_dir / f"chr{code}.stage.tsv.gz"
        w = Gz(stage)
        for (cid, fi), (mask, nc) in sorted(agg.items(), key=lambda kv: (kv[0][0], factors[kv[0][1]])):
            w.write(f"{cid}\t{factors[fi]}\t{mask.bit_count()}\t{nc}\n")
            n_pairs += 1
            n_pairs_multi += nc > 1
        w.close()
        staged.append((code, stage))
        log(f"{chrom}: {chrom_rows} peaks, {len(agg)} (cCRE, factor) pairs, {time.time() - t0:.0f}s")
        del agg

    tested = {fac: len(set(exps.values())) for fac, exps in factor_exps.items()}
    factor_rows, den_mismatch = [], []
    for fac in factors:
        dens = factor_denominators[fac]
        if dens != {len(factor_exps[fac])}:
            den_mismatch.append((fac, sorted(dens), len(factor_exps[fac])))
        factor_rows.append((fac, len(factor_exps[fac]), tested[fac], factor_peaks[fac]))
    tmp = args.out / "tf_factors.tsv.part"
    with open(tmp, "w") as fh:
        fh.write("factor\tn_experiments\tn_biosamples_tested\tn_peaks\n")
        for r in sorted(factor_rows):
            fh.write("\t".join(map(str, r)) + "\n")
    os.replace(tmp, args.out / "tf_factors.tsv")

    tfs_per_ccre = []
    seen_ccre = set()
    duplicate_across_chroms = 0
    for code, stage in staged:
        w = Gz(by_ccre_dir / f"chr{code}.tsv.gz")
        rd = subprocess.Popen(["pigz", "-dc", str(stage)], stdout=subprocess.PIPE, text=True)
        prev, n = None, 0
        for line in rd.stdout:
            cid, fac, nb, nc = line.rstrip("\n").split("\t")
            w.write(f"{cid}\t{fac}\t{nb}\t{tested[fac]}\t{nc}\n")
            if cid != prev:
                if prev is not None:
                    tfs_per_ccre.append(n)
                if cid in seen_ccre:
                    duplicate_across_chroms += 1
                seen_ccre.add(cid)
                prev, n = cid, 0
            n += 1
        if prev is not None:
            tfs_per_ccre.append(n)
        if rd.wait() != 0:
            sys.exit(f"pigz -dc failed on {stage}")
        w.close()
        stage.unlink()

    # factors that collapse to one name once case and punctuation are dropped
    folded = collections.defaultdict(list)
    for fac in factors:
        folded[re.sub(r"[^a-z0-9]", "", fac.lower())].append(fac)
    near_dupes = sorted(sorted(v) for v in folded.values() if len(v) > 1)

    t = np.array(tfs_per_ccre) if tfs_per_ccre else np.zeros(1, int)
    summary = {
        "chromosomes": todo,
        "rows_read": n_rows,
        "rows_expected": EXPECTED_ROWS if not args.chroms else None,
        "peaks_without_ccre": n_no_ccre,
        "peaks_without_ccre_share": round(n_no_ccre / n_rows, 6) if n_rows else None,
        "distinct_factors": len(factors),
        "factors_differing_only_by_case_or_punctuation": near_dupes,
        "distinct_biosample_terms": len(biosample_idx),
        "distinct_ccres_with_tf": len(seen_ccre),
        "ccre_listed_on_two_chromosomes": duplicate_across_chroms,
        "ccre_factor_pairs": n_pairs,
        "ccre_factor_pairs_with_several_clusters": n_pairs_multi,
        "tfs_per_ccre": {"median": float(np.median(t)), "p90": float(np.percentile(t, 90)),
                         "mean": round(float(t.mean()), 3), "max": int(t.max())},
        "bases_covered": bases,
        "rows_where_json_table_experiments_differ_from_ubiquity_numerator": ubiquity_mismatch,
        "factors_whose_ubiquity_denominator_differs_from_experiments_seen": den_mismatch,
    }
    (args.out / "tf_summary.json").write_text(json.dumps(summary, indent=1) + "\n")
    log(json.dumps(summary, indent=1))
    for name, n in (("rows whose json_table experiments differ from the ubiquity numerator", ubiquity_mismatch),
                    ("factors whose ubiquity denominator differs from the experiments seen", len(den_mismatch)),
                    ("cCREs listed on two chromosomes", duplicate_across_chroms)):
        if n:
            sys.exit(f"{n} {name}: the tested denominator cannot be trusted")
    if not args.chroms and n_rows != EXPECTED_ROWS:
        sys.exit(f"read {n_rows} rows, expected {EXPECTED_ROWS}")


if __name__ == "__main__":
    main()
