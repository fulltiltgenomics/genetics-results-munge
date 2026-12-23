#!/usr/bin/env python3
"""Sizing measurement for the ENCODE layer, on a sample of biosamples.

Sets parameters for the ENCODE load, it does not gate it: the cCRE padding the tools use, the
size of the aggregated (cCRE, gene) link table, the size of the per-biosample cCRE activity
array, and the share of rE2G links that are self-promoter. Nothing here is loaded anywhere.

Stages, each re-runnable on its own:

  select     query the ENCODE portal and pick --n rE2G sets and --n per-biosample cCRE sets,
             stratified over organ (see `stratified_pick`), into <workdir>/selection_*.tsv
  download   fetch the selected thresholded rE2G files and the agnostic cCRE BED into <workdir>
  measure    print the four measurements; per-biosample cCRE files are streamed through
             `cut | sort | uniq -c` and never written to disk (each is ~33 MB gzipped; the sampled
             ones each carry every registry element)

Inputs not fetched here: <workdir>/variants.csv, the export of distinct chr,pos,ref,alt of
fine-mapped non-coding variants (credible_sets_v, pip >= 0.5, most_severe neither NULL nor a
coding or splice consequence). The query text is kept next to it as variants_query.sql.

Interval conventions: BED is 0-based half-open; a variant at 1-based `pos` is the base pos-1,
and an indel is placed at its VCF anchor base (the first REF base) only. Padding widens the cCRE by `pad` on each side.
"""

import argparse
import collections
import concurrent.futures
import csv
import gzip
import json
import random
import subprocess
import sys
import time
import urllib.request
from pathlib import Path

import numpy as np

PORTAL = "https://www.encodeproject.org"
RE2G_SEARCH = (
    "/search/?type=Annotation&status=released&assembly=GRCh38"
    "&annotation_type=element+gene+regulatory+interaction+predictions"
    "&software_used.software.name=distal-regulation-encode_re2g&format=json&limit=all"
)
CCRE_SEARCH = (
    "/search/?type=Annotation&status=released&assembly=GRCh38"
    "&annotation_type=candidate+Cis-Regulatory+Elements&encyclopedia_version=ENCODE+v4"
    "&format=json&limit=all"
)
FIELDS = [
    "accession", "biosample_ontology.term_name", "biosample_ontology.classification",
    "biosample_ontology.organ_slims", "files.accession", "files.submitted_file_name",
    "files.output_type", "files.file_format", "files.status", "files.file_size",
]
AGNOSTIC_CCRE = "ENCFF420VPZ"
INACTIVE_CLASSES = {"Unclassified", "Low-DNase"}
PADS = (0, 150)


def portal_json(path):
    url = PORTAL + path + "".join(f"&field={f}" for f in FIELDS)
    req = urllib.request.Request(url, headers={"Accept": "application/json"})
    with urllib.request.urlopen(req, timeout=300) as r:
        return json.load(r)["@graph"]


def download_url(acc):
    return f"{PORTAL}/files/{acc}/@@download/{acc}.bed.gz"


def stratified_pick(sets, n, seed):
    """Round-robin over organ strata, one set per stratum per round, no biosample term twice.

    The stratum is a set's first organ slim (classification when it has none). Strata are
    visited in a seeded random order each round so blood, which carries a third of the rE2G
    sets, gets one pick per round like every other organ rather than a third of the sample.
    """
    rng = random.Random(seed)
    strata = collections.defaultdict(list)
    for s in sets:
        strata[s["stratum"]].append(s)
    for members in strata.values():
        rng.shuffle(members)
    picked, terms = [], set()
    while len(picked) < n and any(strata.values()):
        order = sorted(strata)
        rng.shuffle(order)
        for k in order:
            while strata[k]:
                s = strata[k].pop()
                if s["term_name"] not in terms:
                    picked.append(s)
                    terms.add(s["term_name"])
                    break
            if len(picked) == n:
                break
    return picked


def describe(x):
    bo = x.get("biosample_ontology") or {}
    slims = bo.get("organ_slims") or []
    return {
        "set": x["accession"],
        "term_name": bo.get("term_name", ""),
        "classification": bo.get("classification", ""),
        "stratum": slims[0] if slims else bo.get("classification", "none"),
        "organ_slims": ",".join(slims),
    }


def cmd_select(args):
    re2g = []
    for x in portal_json(RE2G_SEARCH):
        files = [f for f in x.get("files", [])
                 if f.get("output_type") == "thresholded element gene links"
                 and f.get("status") == "released"
                 and "encode_e2g_predictions" in f.get("submitted_file_name", "")]
        if len(files) == 1:
            re2g.append({**describe(x), "file": files[0]["accession"], "size": files[0]["file_size"]})
    ccre = []
    for x in portal_json(CCRE_SEARCH):
        if not x.get("biosample_ontology"):
            continue  # the agnostic registry, measured separately
        files = [f for f in x.get("files", []) if f.get("file_format") == "bed" and f.get("status") == "released"]
        if len(files) == 1:
            ccre.append({**describe(x), "file": files[0]["accession"], "size": files[0]["file_size"]})
    print(f"eligible: {len(re2g)} rE2G sets, {len(ccre)} per-biosample cCRE sets")
    for name, sets in (("re2g", re2g), ("ccre", ccre)):
        picked = stratified_pick(sets, args.n, args.seed)
        out = args.workdir / f"selection_{name}.tsv"
        with open(out, "w", newline="") as fh:
            w = csv.DictWriter(fh, fieldnames=list(picked[0]), delimiter="\t")
            w.writeheader()
            w.writerows(picked)
        print(f"{name}: {len(picked)} sets over {len({p['stratum'] for p in picked})} strata -> {out}")


def read_selection(workdir, name):
    with open(workdir / f"selection_{name}.tsv") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def fetch(acc, dest):
    if dest.exists():
        return
    tmp = dest.with_suffix(".part")
    subprocess.run(["curl", "-sSfL", "--retry", "3", "-o", str(tmp), download_url(acc)], check=True)
    tmp.rename(dest)


def cmd_download(args):
    jobs = [(AGNOSTIC_CCRE, args.workdir / f"{AGNOSTIC_CCRE}.bed.gz")]
    jobs += [(s["file"], args.workdir / "re2g" / f"{s['file']}.bed.gz") for s in read_selection(args.workdir, "re2g")]
    (args.workdir / "re2g").mkdir(exist_ok=True)
    with concurrent.futures.ThreadPoolExecutor(6) as ex:
        list(ex.map(lambda j: fetch(*j), jobs))
    print(f"{len(jobs)} files present")


class Ccres:
    """Agnostic cCREs per chromosome as sorted start/end arrays.

    The lookups below rely on cCREs not overlapping one another, so that ends are sorted
    whenever starts are; `load` checks this rather than assuming it.
    """

    def __init__(self, path):
        by_chr = collections.defaultdict(lambda: ([], []))
        with gzip.open(path, "rt") as fh:
            for line in fh:
                c, s, e = line.split("\t", 3)[:3]
                by_chr[c][0].append(int(s))
                by_chr[c][1].append(int(e))
        self.start, self.end, self.offset = {}, {}, {}
        total = 0
        for c in sorted(by_chr):
            s, e = np.array(by_chr[c][0], dtype=np.int64), np.array(by_chr[c][1], dtype=np.int64)
            o = np.argsort(s, kind="stable")
            s, e = s[o], e[o]
            if np.any(s[1:] < e[:-1]):
                sys.exit(f"cCREs overlap on {c}: the sorted-array lookups below would be wrong")
            self.start[c], self.end[c], self.offset[c] = s, e, total
            total += len(s)
        self.n = total

    def overlapping(self, c, s, e, pad):
        """[lo, hi) index ranges of cCREs, widened by pad, that overlap each [s, e)."""
        if c not in self.start:
            z = np.zeros(len(s), dtype=np.int64)
            return z, z
        lo = np.searchsorted(self.end[c] + pad, s, side="right")
        hi = np.searchsorted(self.start[c] - pad, e, side="left")
        return lo, np.maximum(hi, lo)

    def distance(self, c, p):
        """Distance from each base p to the nearest cCRE (0 inside), and that cCRE's index."""
        st, en = self.start[c], self.end[c]
        k = np.clip(np.searchsorted(st, p, side="right") - 1, 0, len(st) - 1)
        best_d = np.full(len(p), np.iinfo(np.int64).max)
        best_k = k.copy()
        for cand in (k, np.minimum(k + 1, len(st) - 1)):
            d = np.maximum(0, np.maximum(st[cand] - p, p - (en[cand] - 1)))
            better = d < best_d
            best_d[better], best_k[better] = d[better], cand[better]
        return best_d, best_k


def load_variants(path):
    by_chr = collections.defaultdict(list)
    with open(path) as fh:
        next(fh)
        for line in fh:
            c, p = line.split(",", 2)[:2]
            by_chr["chrX" if c == "23" else f"chr{c}"].append(int(p) - 1)
    return {c: np.unique(np.array(v, dtype=np.int64)) for c, v in by_chr.items()}


def read_re2g(path):
    """Per chromosome: element start, end, gene id, self-promoter flag, element class."""
    rows = collections.defaultdict(lambda: ([], [], [], [], []))
    with gzip.open(path, "rt") as fh:
        header = next(fh).lstrip("#").rstrip("\n").split("\t")
        ix = {h: i for i, h in enumerate(header)}
        need = [ix["chr"], ix["start"], ix["end"], ix["TargetGene"], ix["isSelfPromoter"], ix["class"]]
        for line in fh:
            f = line.rstrip("\n").split("\t")
            c, s, e, g, sp, cl = (f[i] for i in need)
            r = rows[c]
            r[0].append(int(s)); r[1].append(int(e)); r[2].append(g); r[3].append(sp == "TRUE"); r[4].append(cl)
    return rows


def expand(lo, hi):
    """Concatenate arange(lo[i], hi[i]) for all i, with the row index each value came from."""
    n = hi - lo
    rep = np.repeat(np.arange(len(lo)), n)
    starts = np.repeat(lo - np.concatenate(([0], np.cumsum(n)[:-1])), n)
    return starts + np.arange(n.sum()), rep


def pct(x):
    return f"{100 * x:.1f}%"


def cmd_measure(args):
    t0 = time.time()
    ccres = Ccres(args.workdir / f"{AGNOSTIC_CCRE}.bed.gz")
    variants = load_variants(args.workdir / "variants.csv")
    n_var = sum(len(v) for v in variants.values())
    print(f"agnostic cCREs: {ccres.n:,}; distinct non-coding variant positions: {n_var:,}")

    sel = read_selection(args.workdir, "re2g")
    genes = {}
    pairs = {pad: np.zeros(0, dtype=np.int64) for pad in PADS}
    triples = {pad: 0 for pad in PADS}
    per_elem = {pad: [] for pad in PADS}
    rows_total = self_prom = 0
    class_rows, class_self = collections.Counter(), collections.Counter()
    in_elem = {c: np.zeros(len(v), dtype=bool) for c, v in variants.items()}
    # per variant: captured under each definition, by any element it falls in
    cap = {k: {c: np.zeros(len(v), dtype=bool) for c, v in variants.items()}
           for k in ("near0", "near150", "link0_near150")}
    growth = []
    for i, s in enumerate(sel, 1):
        rows = read_re2g(args.workdir / "re2g" / f"{s['file']}.bed.gz")
        new_keys = {pad: [] for pad in PADS}
        for c, (st, en, gs, sp, cl) in rows.items():
            st, en = np.array(st, dtype=np.int64), np.array(en, dtype=np.int64)
            gid = np.array([genes.setdefault(g, len(genes)) for g in gs], dtype=np.int64)
            rows_total += len(st)
            self_prom += sum(sp)
            for k, flag in zip(cl, sp):
                class_rows[k] += 1
                class_self[k] += flag
            for pad in PADS:
                lo, hi = ccres.overlapping(c, st, en, pad)
                cidx, row = expand(lo, hi)
                new_keys[pad].append((cidx + ccres.offset.get(c, 0)) * 1_000_000 + gid[row])
                triples[pad] += len(cidx)
                # cCREs per distinct element, not per (element, gene) row
                ue, first = np.unique(np.stack([st, en]), axis=1, return_index=True)
                per_elem[pad].append((hi - lo)[first])
            if c not in variants:
                continue
            v = variants[c]
            ue = np.unique(np.stack([st, en]), axis=1)
            es, ee = ue[0], ue[1]
            vlo = np.searchsorted(v, es, side="left")
            vhi = np.searchsorted(v, ee, side="left")
            vidx, erow = expand(vlo, vhi)
            if not len(vidx):
                continue
            in_elem[c][vidx] = True
            d, k = ccres.distance(c, v[vidx])
            cap["near0"][c][vidx[d == 0]] = True
            cap["near150"][c][vidx[d <= 150]] = True
            # stricter: the cCRE must overlap the element itself, unpadded, to be linked to it
            linked = (ccres.start[c][k] < ee[erow]) & (ccres.end[c][k] > es[erow])
            cap["link0_near150"][c][vidx[(d <= 150) & linked]] = True
        for pad in PADS:
            pairs[pad] = np.union1d(pairs[pad], np.unique(np.concatenate(new_keys[pad] or [np.zeros(0, np.int64)])))
        n_in = sum(int(x.sum()) for x in in_elem.values())
        growth.append((i, s["term_name"], n_in, len(pairs[0]), len(pairs[150]), triples[0]))
        print(f"  [{i:2d}] {s['file']} {s['term_name'][:40]:40s} rows={sum(len(r[0]) for r in rows.values()):>8,} "
              f"var_in_elem={n_in:>7,} pairs0={len(pairs[0]):>11,} pairs150={len(pairs[150]):>11,}", flush=True)

    print("\n(1) variants inside a thresholded rE2G element in any sampled biosample")
    n_in = sum(int(x.sum()) for x in in_elem.values())
    print(f"    {n_in:,} of {n_var:,} ({pct(n_in / n_var)})")
    for k, label in (("near0", "inside a cCRE (0 bp) that overlaps the element"),
                     ("near150", "within 150 bp of a cCRE (padded cCRE contains the variant)"),
                     ("link0_near150", "within 150 bp of a cCRE that overlaps the element unpadded")):
        n = sum(int((cap[k][c] & in_elem[c]).sum()) for c in in_elem)
        print(f"    captured, {label}: {n:,} ({pct(n / n_in)})")

    print("\n(2) cCREs per rE2G element (distinct elements, summed over files)")
    for pad in PADS:
        x = np.concatenate(per_elem[pad])
        print(f"    pad {pad:3d}: elements={len(x):,} mean={x.mean():.2f} median={np.median(x):.0f} "
              f"p90={np.percentile(x, 90):.0f} max={x.max()} no cCRE={pct((x == 0).mean())}")
    for pad in PADS:
        print(f"    pad {pad:3d}: (cCRE, rE2G row) hits={triples[pad]:,}; distinct (cCRE, gene)={len(pairs[pad]):,}")
    print("    growth: files, distinct (cCRE,gene) pad0, pad150")
    for g in growth:
        print(f"      {g[0]:2d} {g[3]:>11,} {g[4]:>11,}")
    xs = np.log([g[0] for g in growth[len(growth) // 2:]])
    for col, pad in ((3, 0), (4, 150)):
        ys = np.log([g[col] for g in growth[len(growth) // 2:]])
        b, a = np.polyfit(xs, ys, 1)
        print(f"    pad {pad}: power-law fit over the second half, exponent {b:.3f}; "
              f"extrapolated distinct pairs at 1,460 files ~ {np.exp(a + b * np.log(1460)):,.0f}; "
              f"rows per file {triples[pad] / len(sel):,.0f} -> x1,460 = {triples[pad] / len(sel) * 1460:,.0f}")

    print("\n(4) isSelfPromoter")
    print(f"    {self_prom:,} of {rows_total:,} rE2G rows ({pct(self_prom / rows_total)})")
    for k in sorted(class_rows):
        print(f"      class={k}: rows={class_rows[k]:,} self-promoter={class_self[k]:,}")
    print(f"\n(1,2,4) done in {time.time() - t0:.0f}s", flush=True)

    if not args.skip_ccre:
        measure_ccre_activity(args)
    print(f"\ntotal {time.time() - t0:.0f}s")


def count_classes(acc):
    """Stream one per-biosample cCRE file, counting (col 10, col 11) pairs; nothing is saved."""
    pipe = (f"curl -sSfL --retry 3 '{download_url(acc)}' | gzip -dc | cut -f10,11 | sort | uniq -c")
    out = subprocess.run(["bash", "-o", "pipefail", "-c", pipe], capture_output=True, text=True, check=True).stdout
    counts = collections.Counter()
    for line in out.splitlines():
        n, rest = line.strip().split(" ", 1)
        cls, _, sub = rest.partition("\t")
        counts[(cls, sub)] += int(n)
    return acc, counts


def measure_ccre_activity(args):
    sel = read_selection(args.workdir, "ccre")
    print(f"\n(3) active rows per per-biosample cCRE file, {len(sel)} files streamed")
    vocab, actives = collections.Counter(), []
    terms = {s["file"]: s for s in sel}
    with concurrent.futures.ThreadPoolExecutor(4) as ex:
        for acc, counts in ex.map(count_classes, [s["file"] for s in sel]):
            total = sum(counts.values())
            active = sum(n for (cls, _), n in counts.items() if cls not in INACTIVE_CLASSES)
            vocab.update(counts)
            actives.append(active)
            print(f"    {acc} {terms[acc]['term_name'][:40]:40s} rows={total:,} active={active:,}", flush=True)
    a = np.array(actives)
    print(f"    active rows: min={a.min():,} median={np.median(a):,.0f} mean={a.mean():,.0f} "
          f"p90={np.percentile(a, 90):,.0f} max={a.max():,}; x1,678 files at the mean = {a.mean() * 1678:,.0f}")
    print("    vocabulary (col 10 class / col 11 subclass: rows over all sampled files)")
    for (cls, sub), n in sorted(vocab.items(), key=lambda kv: -kv[1]):
        print(f"      {cls} / {sub}: {n:,}")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["select", "download", "measure"])
    ap.add_argument("--workdir", type=Path, default=Path("/mnt/disks/data/encode/sample"))
    ap.add_argument("--n", type=int, default=50)
    ap.add_argument("--seed", type=int, default=20261221)
    ap.add_argument("--skip-ccre", action="store_true", help="skip measurement (3), the streamed per-biosample files")
    args = ap.parse_args()
    args.workdir.mkdir(parents=True, exist_ok=True)
    {"select": cmd_select, "download": cmd_download, "measure": cmd_measure}[args.stage](args)


if __name__ == "__main__":
    main()
