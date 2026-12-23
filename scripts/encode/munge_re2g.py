#!/usr/bin/env python3
"""Munge the thresholded ENCODE-rE2G links into one row per (cCRE, gene): ccre_gene_links.

Input: the `re2g` rows of <raw>/encode_biosamples.tsv, each naming one annotation set's
thresholded prediction file and its gene list, both under <raw>/re2g/<ENCFF>.bed.gz (tab
separated with a `#chr` header despite the name), and the agnostic cCRE V4 registry.
Output: gzipped NDJSON shards <out>/chrNN-KKK.json.gz in the loader input contract the epic
names (chr 1-22, X=23, Y=24; 0-based half-open coordinates; null rather than NaN).

Stages:

  spill      read every set, map each element to every cCRE it overlaps (half-open, no
             padding), keep one record per (cCRE, gene, biosample) -- the highest-scoring
             row, with that row's ABC score -- and append them as packed binary records to
             one spill file per chromosome under <work>. The triples never sit in memory.
  aggregate  per chromosome, sort the spill and write one JSON object per (cCRE, gene).

Definitions, since the downstream tools lean on them:

- a gene is keyed by (Ensembl id, chromosome); (symbol, chromosome) is a fallback for a row
  with no Ensembl id, and the run stats' genes_symbol_keyed says whether any gene took it. When one key is seen with several symbols or TSSs, the pick is the
  one seen in the most annotation sets, ties broken by the smallest (symbol, TSS).
- distance_to_tss is max(0, ccre_start - tss, tss - (ccre_end - 1)): the TSS is a base, and
  a TSS inside [ccre_start, ccre_end) is 0. Its TSS is the picked rE2G TargetGeneTSS.
- is_nearest_gene: the gene universe is the union of every set's gene list (all rows, not
  only expressed genes; keyed as above, each key's TSS picked the same way, weighting a list
  by the number of sets that ship it). A row is true when the gene's universe TSS is at the
  minimum distance, by the formula above, from the cCRE over all universe TSSs on that
  chromosome, so every tied gene is true. It is null when the gene is not in the universe.
- is_self_promoter is true when any contributing rE2G row, in any biosample, has
  isSelfPromoter TRUE.
- scores are carried as float32 and written with 7 significant digits. A row whose Score is
  not finite is dropped before overlap; a non-finite ABC score is written as null.
"""

import argparse
import collections
import gzip
import json
import multiprocessing as mp
import shutil
import sys
import time
from pathlib import Path

import numpy as np
import pandas as pd

RAW = Path("/mnt/disks/data/encode/raw")
CHR_CODE = {f"chr{i}": i for i in range(1, 23)} | {"chrX": 23, "chrY": 24}
ABC_COLUMNS = ("ABC.Score.Feature", "ABCScore.Feature")
REQUIRED = ["#chr", "start", "end", "class", "TargetGene", "TargetGeneEnsemblID",
            "TargetGeneTSS", "isSelfPromoter", "Score"]
REC = np.dtype([("ccre", "<i4"), ("gene", "<i4"), ("bs", "<i2"), ("flags", "u1"),
                ("score", "<f4"), ("abc", "<f4")])
SP_TRUE, SP_FALSE = 1, 2
# packing limits of the aggregate sort key: (ccre << 32) | (gene << 12) | biosample
MAX_GENES, MAX_BIOSAMPLE = 1 << 20, 1 << 12
SHARD_BYTES = 900 * 1024 ** 2

# set in the parent before forking, read by workers
REG = {}
GENES = {}


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def load_registry(path):
    df = pd.read_csv(path, sep="\t", header=None, usecols=[0, 1, 2, 3],
                     names=["chr", "start", "end", "id"], dtype={"chr": str, "id": str})
    df["code"] = df["chr"].map(CHR_CODE)
    if df["code"].isna().any():
        sys.exit(f"registry has contigs outside chr1-22/X/Y: {sorted(df.loc[df.code.isna(), 'chr'].unique())}")
    df = df.sort_values(["code", "start"], kind="stable").reset_index(drop=True)
    code = df["code"].to_numpy(np.int64)
    start, end = df["start"].to_numpy(np.int64), df["end"].to_numpy(np.int64)
    same = code[1:] == code[:-1]
    if np.any(same & (start[1:] < end[:-1])):
        sys.exit("cCREs overlap one another: the sorted-array lookups would be wrong")
    bounds = {c: (int(np.searchsorted(code, c, "left")), int(np.searchsorted(code, c, "right")))
              for c in range(1, 25)}
    return {"code": code, "start": start, "end": end, "id": df["id"].to_numpy("S16"), "bounds": bounds}


def gene_key(ens, sym):
    return ens if ens not in ("", "NA") else "sym:" + sym


def read_columns(path):
    with gzip.open(path, "rt") as fh:
        header = fh.readline().rstrip("\n").split("\t")
    missing = [c for c in REQUIRED if c not in header]
    abc = [c for c in ABC_COLUMNS if c in header]
    if missing or len(abc) != 1:
        raise ValueError(f"{path.name}: missing {missing}, ABC columns present {abc}")
    return REQUIRED + abc


def spill_one(task):
    """One annotation set -> deduplicated (cCRE, local gene) records plus its counts."""
    bs, acc = task
    path = RAW / "re2g" / f"{acc}.bed.gz"
    cols = read_columns(path)
    # usecols keeps file order, so reorder before renaming by position
    df = pd.read_csv(path, sep="\t", usecols=cols, dtype=str, keep_default_na=False)[cols]
    df.columns = ["chr", "start", "end", "cls", "sym", "ens", "tss", "sp", "score", "abc"]
    st = collections.Counter(sets=1, rows=len(df))
    if not df["sp"].isin(["TRUE", "FALSE"]).all():
        raise ValueError(f"{acc}: isSelfPromoter values {sorted(df['sp'].unique())[:10]}")
    code = df["chr"].map(CHR_CODE)
    other = code.isna().to_numpy()
    st["rows_other_contig"] = int(other.sum())
    score = pd.to_numeric(df["score"], errors="coerce").to_numpy(np.float64)
    bad = ~np.isfinite(score)
    st["rows_nonfinite_score"] = int((bad & ~other).sum())
    keep = ~(other | bad)
    df, score = df[keep], score[keep]
    code = code[keep].to_numpy(np.int64)
    start = df["start"].astype(np.int64).to_numpy()
    end = df["end"].astype(np.int64).to_numpy()
    tss = df["tss"].astype(np.int64).to_numpy()
    abc = pd.to_numeric(df["abc"], errors="coerce").to_numpy(np.float64)
    st["rows_nonfinite_abc"] = int((~np.isfinite(abc)).sum())
    abc[~np.isfinite(abc)] = np.nan
    sp = (df["sp"] == "TRUE").to_numpy()
    st["rows_self_promoter"] = int(sp.sum())
    st["rows_sp_class_mismatch"] = int((sp != (df["cls"] == "promoter").to_numpy()).sum())

    keys = [gene_key(e, s) + f"\t{c}" for e, s, c in zip(df["ens"], df["sym"], code)]
    gcode, uniq = pd.factorize(pd.Series(keys))
    meta = (pd.DataFrame({"k": gcode, "sym": df["sym"].to_numpy(), "tss": tss})
            .drop_duplicates().itertuples(index=False, name=None))

    lo = np.zeros(len(start), np.int64)
    hi = np.zeros(len(start), np.int64)
    for c in np.unique(code):
        m = code == c
        a, b = REG["bounds"][c]
        lo[m] = a + np.searchsorted(REG["end"][a:b], start[m], "right")
        hi[m] = a + np.searchsorted(REG["start"][a:b], end[m], "left")
    hi = np.maximum(hi, lo)
    none = hi == lo
    st["rows_no_ccre"] = int(none.sum())
    elem = pd.DataFrame({"c": code, "s": start, "e": end, "none": none}).drop_duplicates(["c", "s", "e"])
    st["elements"] = len(elem)
    st["elements_no_ccre"] = int(elem["none"].sum())

    n = hi - lo
    row = np.repeat(np.arange(len(lo)), n)
    ccre = lo[row] + (np.arange(n.sum()) - np.repeat(np.cumsum(n) - n, n))
    st["hits"] = len(ccre)
    g = gcode[row].astype(np.int64)
    pair = ccre * len(uniq) + g
    o = np.lexsort((-score[row], pair))
    row, pair = row[o], pair[o]
    first = np.flatnonzero(np.r_[True, pair[1:] != pair[:-1]])
    flags = np.where(sp[row], SP_TRUE, SP_FALSE).astype(np.uint8)
    flags = np.bitwise_or.reduceat(flags, first) if len(first) else flags[:0]
    st["triples"] = len(first)
    st["triples_mixed_sp"] = int((flags == SP_TRUE | SP_FALSE).sum())
    r = row[first]
    out = {"ccre": ccre[o][first].astype(np.int32), "gene": g[o][first].astype(np.int32),
           "flags": flags, "score": score[r].astype(np.float32), "abc": abc[r].astype(np.float32)}
    return bs, out, list(uniq), list(meta), st


def read_gene_universe(sets):
    """(key, chr) -> {(symbol, tss): weight}, over distinct gene lists weighted by set count."""
    weight = collections.Counter(sets["gene_list_md5"])
    acc_of = dict(zip(sets["gene_list_md5"], sets["gene_list_accession"]))
    seen = collections.defaultdict(collections.Counter)
    for md5, w in sorted(weight.items()):
        path = RAW / "re2g" / f"{acc_of[md5]}.bed.gz"
        gl = pd.read_csv(path, sep="\t", usecols=["#chr", "Ensembl_ID", "symbol", "tss"],
                         dtype=str, keep_default_na=False)
        for c, e, s, t in gl.itertuples(index=False, name=None):
            if c in CHR_CODE:
                seen[(gene_key(e, s), CHR_CODE[c])][(s, int(t))] += w
    log(f"gene universe: {len(weight)} distinct gene lists over {len(sets)} sets, {len(seen)} genes")
    return seen


def pick(counter):
    return min(counter.items(), key=lambda kv: (-kv[1], kv[0]))[0]


def cmd_spill(args, sets):
    spill = args.work / "spill"
    shutil.rmtree(spill, ignore_errors=True)
    # gene ids follow worker completion order, so metadata from an earlier run does not
    # describe a new spill; a crash must leave nothing aggregate would accept
    for name in ("genes.json", "spill_stats.json"):
        (args.work / name).unlink(missing_ok=True)
    spill.mkdir(parents=True)
    fhs = {c: open(spill / f"chr{c:02d}.bin", "ab") for c in range(1, 25)}
    gid = {}
    obs = collections.defaultdict(collections.Counter)
    st = collections.Counter()
    tasks = list(zip(sets["biosample_id"].astype(int), sets["file_accession"]))
    if max(b for b, _ in tasks) >= MAX_BIOSAMPLE:
        sys.exit("biosample_id does not fit the 12-bit field of the aggregate sort key")
    with mp.Pool(args.jobs) as pool:
        for i, (bs, out, uniq, meta, s) in enumerate(pool.imap_unordered(spill_one, tasks, chunksize=2), 1):
            st.update(s)
            local = np.array([gid.setdefault(k, len(gid)) for k in uniq], dtype=np.int32)
            for k, sym, tss in meta:
                obs[int(local[k])][(sym, int(tss))] += 1
            rec = np.empty(len(out["ccre"]), REC)
            rec["ccre"], rec["gene"], rec["bs"] = out["ccre"], local[out["gene"]], bs
            rec["flags"], rec["score"], rec["abc"] = out["flags"], out["score"], out["abc"]
            chrom = REG["code"][rec["ccre"]]
            o = np.argsort(chrom, kind="stable")
            rec, chrom = rec[o], chrom[o]
            for c in np.unique(chrom):
                a, b = np.searchsorted(chrom, c, "left"), np.searchsorted(chrom, c, "right")
                rec[a:b].tofile(fhs[int(c)])
            if i % 100 == 0:
                log(f"spilled {i}/{len(tasks)} sets, {st['triples']:,} triples")
    for fh in fhs.values():
        fh.close()
    if len(gid) >= MAX_GENES:
        sys.exit("more genes than the 20-bit field of the aggregate sort key")
    genes = []
    for k, g in sorted(gid.items(), key=lambda kv: kv[1]):
        key, c = k.rsplit("\t", 1)
        sym, tss = pick(obs[g])
        genes.append({"key": key, "chr": int(c), "symbol": sym, "tss": tss,
                      "n_symbols": len({s for s, _ in obs[g]}), "n_tss": len({t for _, t in obs[g]}),
                      "obs": sum(obs[g].values()), "obs_off_pick": sum(obs[g].values()) - obs[g][(sym, tss)]})
    (args.work / "genes.json").write_text(json.dumps(genes))
    (args.work / "spill_stats.json").write_text(json.dumps(st, indent=1))
    log(f"spill done: {len(genes)} genes, " + ", ".join(f"{k}={v:,}" for k, v in sorted(st.items())))


def fmt(x):
    return "null" if x != x else f"{x:.7g}"


def check_spill(work):
    """Refuse a spill that is partial or that its genes.json does not belong to."""
    for name in ("genes.json", "spill_stats.json"):
        if not (work / name).exists():
            sys.exit(f"{work / name} is missing: the spill did not finish, run spill again")
    want = json.loads((work / "spill_stats.json").read_text())["triples"]
    sizes = [(work / "spill" / f"chr{c:02d}.bin").stat().st_size if (work / "spill" / f"chr{c:02d}.bin").exists() else 0
             for c in range(1, 25)]
    got, odd = divmod(sum(sizes), REC.itemsize)
    if odd or got != want:
        sys.exit(f"spill holds {sum(sizes)} bytes ({got} records of {REC.itemsize} bytes) but "
                 f"spill_stats.json records {want}: run spill again")


def aggregate_one(c):
    path = GENES["spill"] / f"chr{c:02d}.bin"
    rec = np.fromfile(path, dtype=REC)
    out = GENES["out"]
    for old in out.glob(f"chr{c:02d}-*.json.gz"):
        old.unlink()
    if len(rec) == 0:
        return c, None
    key = (rec["ccre"].astype(np.uint64) << np.uint64(32)) | (rec["gene"].astype(np.uint64) << np.uint64(12)) \
        | rec["bs"].astype(np.uint64)
    o = np.argsort(key)
    key = key[o]
    if np.any(key[1:] == key[:-1]):
        raise ValueError(f"chr{c}: a (cCRE, gene, biosample) triple appears twice in the spill")
    rec = rec[o]
    del o
    pair = key >> np.uint64(12)
    del key
    first = np.flatnonzero(np.r_[True, pair[1:] != pair[:-1]])
    del pair
    nb = np.diff(np.r_[first, len(rec)])
    maxs = np.maximum.reduceat(rec["score"], first)
    flags = np.bitwise_or.reduceat(rec["flags"], first)
    ccre = rec["ccre"][first].astype(np.int64)
    gene = rec["gene"][first].astype(np.int64)
    s, e = REG["start"][ccre], REG["end"][ccre]
    tss = GENES["tss"][gene]
    dist = np.maximum(0, np.maximum(s - tss, tss - (e - 1)))

    u = GENES["universe_by_chr"].get(c, np.zeros(0, np.int64))
    utss = GENES["universe_tss"][gene]
    nearest = np.full(len(first), -1, np.int8)
    if len(u):
        k = np.searchsorted(u, s, "left")
        right = np.where(k < len(u), u[np.minimum(k, len(u) - 1)] - (e - 1), np.iinfo(np.int64).max)
        left = np.where(k > 0, s - u[np.maximum(k - 1, 0)], np.iinfo(np.int64).max)
        mind = np.maximum(0, np.minimum(left, right))
        gd = np.maximum(0, np.maximum(s - utss, utss - (e - 1)))
        known = utss >= 0
        nearest[known] = (gd[known] == mind[known]).astype(np.int8)

    shard, nbytes, written = 0, 0, []

    def open_shard(k):
        p = out / f"chr{c:02d}-{k:03d}.json.gz"
        written.append(p)
        return p.open("wb"), p

    raw, p = open_shard(shard)
    gz = gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=6)
    bool_s = {-1: "null", 0: "false", 1: "true"}
    ids, syms, enss = REG["id"], GENES["symbol_json"], GENES["ensembl_json"]
    bs_all, sc_all, abc_all = rec["bs"], rec["score"], rec["abc"]
    bounds = np.r_[first, len(rec)]
    chunk = 50_000
    for g0 in range(0, len(first), chunk):
        g1 = min(g0 + chunk, len(first))
        a, b = int(bounds[g0]), int(bounds[g1])
        els = [f'{{"biosample_id":{x},"score":{y:.7g},"abc_score":{fmt(z)}}}'
               for x, y, z in zip(bs_all[a:b].tolist(), sc_all[a:b].tolist(), abc_all[a:b].tolist())]
        lines = []
        for cc, gg, ss, ee, tt, dd, ff, nn, nr, mx, lo, hi in zip(
                ccre[g0:g1].tolist(), gene[g0:g1].tolist(), s[g0:g1].tolist(),
                e[g0:g1].tolist(), tss[g0:g1].tolist(), dist[g0:g1].tolist(), flags[g0:g1].tolist(),
                nb[g0:g1].tolist(), nearest[g0:g1].tolist(), maxs[g0:g1].tolist(),
                (bounds[g0:g1] - a).tolist(), (bounds[g0 + 1:g1 + 1] - a).tolist()):
            lines.append(
                f'{{"chr":{c},"ccre_start":{ss},"ccre_end":{ee},"ccre_id":"{ids[cc].decode()}",'
                f'"symbol":{syms[gg]},"ensembl_gene_id":{enss[gg]},"gene_tss":{tt},"distance_to_tss":{dd},'
                f'"is_self_promoter":{"true" if ff & SP_TRUE else "false"},"is_nearest_gene":{bool_s[nr]},'
                f'"n_biosamples":{nn},"max_score":{mx:.7g},"biosamples":[{",".join(els[lo:hi])}]}}\n')
        gz.write("".join(lines).encode())
        if raw.tell() > SHARD_BYTES and g1 < len(first):
            gz.close()
            raw.close()
            nbytes += p.stat().st_size
            shard += 1
            raw, p = open_shard(shard)
            gz = gzip.GzipFile(fileobj=raw, mode="wb", compresslevel=6)
    gz.close()
    raw.close()
    nbytes += p.stat().st_size
    res = {"rows": len(first), "elements": len(rec), "nb_hist": np.bincount(nb).tolist(),
           "self_promoter": int((flags & SP_TRUE).astype(bool).sum()),
           "mixed_sp": int((flags == SP_TRUE | SP_FALSE).sum()),
           "nearest_true": int((nearest == 1).sum()), "nearest_false": int((nearest == 0).sum()),
           "nearest_null": int((nearest == -1).sum()), "bytes": nbytes, "shards": [x.name for x in written]}
    return c, res


def cmd_aggregate(args, sets):
    check_spill(args.work)
    genes = json.loads((args.work / "genes.json").read_text())
    universe = read_gene_universe(sets)
    utss = {k: pick(v)[1] for k, v in universe.items()}
    gl_tss_conflicts = sum(1 for v in universe.values() if len({t for _, t in v}) > 1)
    GENES["spill"], GENES["out"] = args.work / "spill", args.out
    GENES["tss"] = np.array([g["tss"] for g in genes], np.int64)
    GENES["universe_tss"] = np.array([utss.get((g["key"], g["chr"]), -1) for g in genes], np.int64)
    by_chr = collections.defaultdict(list)
    for (_, c), t in utss.items():
        by_chr[c].append(t)
    GENES["universe_by_chr"] = {c: np.sort(np.array(v, np.int64)) for c, v in by_chr.items()}
    GENES["symbol_json"] = [json.dumps(g["symbol"]) for g in genes]
    GENES["ensembl_json"] = ["null" if g["key"].startswith("sym:") else json.dumps(g["key"]) for g in genes]

    ens = [g for g in genes if not g["key"].startswith("sym:")]
    chrs_per_id = collections.Counter(g["key"] for g in ens)
    gene_report = {
        "genes": len(genes), "genes_with_ensembl": len(ens), "genes_symbol_keyed": len(genes) - len(ens),
        "ensembl_ids_multi_symbol": sum(g["n_symbols"] > 1 for g in ens),
        "ensembl_ids_multi_tss": sum(g["n_tss"] > 1 for g in ens),
        "ensembl_ids_on_several_chromosomes": sum(n > 1 for n in chrs_per_id.values()),
        "gene_set_observations": sum(g["obs"] for g in genes),
        "gene_set_observations_off_pick": sum(g["obs_off_pick"] for g in genes),
        "genes_not_in_gene_lists": int((GENES["universe_tss"] < 0).sum()),
        "genes_tss_differs_from_gene_list": int(((GENES["universe_tss"] >= 0) & (GENES["universe_tss"] != GENES["tss"])).sum()),
        "gene_list_keys_with_several_tss": gl_tss_conflicts, "gene_universe": len(utss),
    }
    log("genes: " + json.dumps(gene_report))
    args.out.mkdir(parents=True, exist_ok=True)
    order = sorted(range(1, 25), key=lambda c: -(GENES["spill"] / f"chr{c:02d}.bin").stat().st_size)
    per_chr = {}
    with mp.Pool(args.jobs, maxtasksperchild=1) as pool:
        for c, res in pool.imap_unordered(aggregate_one, order):
            per_chr[c] = res
            log(f"chr{c}: " + ("no rows" if res is None else
                               f"{res['rows']:,} rows, {res['elements']:,} elements, {res['bytes'] / 1e6:.0f} MB"))
    hist = collections.Counter()
    for r in per_chr.values():
        if r:
            hist.update(dict(enumerate(r["nb_hist"])))
    report = {"genes": gene_report, "per_chr": {c: per_chr[c] and {k: v for k, v in per_chr[c].items() if k != "nb_hist"}
                                                for c in sorted(per_chr)},
              "n_biosamples_hist": {k: v for k, v in sorted(hist.items()) if v}}
    for k in ("rows", "elements", "self_promoter", "mixed_sp", "nearest_true", "nearest_false", "nearest_null", "bytes"):
        report[k] = sum(r[k] for r in per_chr.values() if r)
    vals = np.array(sorted(report["n_biosamples_hist"]))
    cum = np.cumsum([report["n_biosamples_hist"][v] for v in vals])
    q = {p: int(vals[np.searchsorted(cum, p * cum[-1], "left")]) for p in (0.5, 0.9)}
    report["n_biosamples_summary"] = {"min": int(vals[0]), "median": q[0.5], "p90": q[0.9], "max": int(vals[-1])}
    (args.work / "aggregate_stats.json").write_text(json.dumps(report, indent=1))
    log("aggregate done: " + json.dumps({k: v for k, v in report.items() if k not in ("per_chr", "n_biosamples_hist", "genes")}))


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("stage", choices=["spill", "aggregate", "all"])
    ap.add_argument("--ccre", type=Path, default=RAW / "ccre" / "ENCFF420VPZ.bed.gz")
    ap.add_argument("--work", type=Path, default=Path("/mnt/disks/data/encode/work/re2g"))
    ap.add_argument("--out", type=Path, default=Path("/mnt/disks/data/encode/out/ccre_gene_links"))
    ap.add_argument("--jobs", type=int, default=3)
    ap.add_argument("--limit", type=int, help="first N sets only, for a trial run")
    args = ap.parse_args()
    args.work.mkdir(parents=True, exist_ok=True)
    sets = pd.read_csv(RAW / "encode_biosamples.tsv", sep="\t", dtype=str, keep_default_na=False)
    sets = sets[sets["layer"] == "re2g"].sort_values("biosample_id", key=lambda x: x.astype(int))
    if args.limit:
        sets = sets.head(args.limit)
    REG.update(load_registry(args.ccre))
    log(f"registry: {len(REG['start']):,} cCREs; {len(sets)} rE2G sets")
    t0 = time.time()
    if args.stage in ("spill", "all"):
        cmd_spill(args, sets)
    if args.stage in ("aggregate", "all"):
        cmd_aggregate(args, sets)
    log(f"elapsed {time.time() - t0:.0f} s")


if __name__ == "__main__":
    main()
