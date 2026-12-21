#!/usr/bin/env python3
"""Build the cCRE registry V4 activity intermediate and the loader-shaped encode_biosamples TSV.

  fetch       stream every per-biosample cCRE file named in encode_biosamples.tsv (layer ccre) and keep
              only its active rows (class neither Unclassified nor Low-DNase) as <ACC>.npy (row index
              into the agnostic registry, local class code) plus <ACC>.json (vocabulary, column 11,
              counts).  The 3.9 billion raw lines are filtered by mawk inside the pipe, so Python only
              parses the active rows.  A finished accession is skipped, so a rerun resumes.
  merge       one gzipped NDJSON per chromosome: chr, ccre_start, ccre_end, ccre_id, class,
              n_active_biosamples, activity[{biosample_id, class}] sorted by biosample_id.  This is an
              intermediate: the final ccre load file also needs n_tfs (NOT NULL) and tfs, which come
              from the TF evidence step.
  biosamples  encode_biosamples.tsv in the loader's column order, both layers.
  all         the three in order.

Per-biosample files are never stored: each is ~33 MB gz and there are 1,678 of them.
"""
import argparse
import csv
import gzip
import json
import os
import subprocess
import sys
import time
from concurrent.futures import ThreadPoolExecutor, as_completed
from pathlib import Path

import numpy as np

PORTAL = "https://www.encodeproject.org"
N_ELEMENTS = 2_348_854
INACTIVE = ("Unclassified", "Low-DNase")
WORKERS = 3
ROW_DTYPE = np.dtype([("idx", "<u4"), ("code", "u1")])
CHR_CODE = {**{f"chr{i}": i for i in range(1, 23)}, "chrX": 23, "chrY": 24}
BIOSAMPLE_COLUMNS = ["biosample_id", "layer", "annotation_accession", "file_accession", "biosample_term",
                     "ontology_id", "classification", "organ", "life_stage", "donor_accession", "model",
                     "classification_completeness", "description"]
LAYER = {"re2g": "rE2G", "ccre": "cCRE"}
MODEL = {"extended": "extended", "dnase_only": "DNase-only"}

# mawk prints one "row-index TAB class TAB id" line per active row, then a trailer with the total row
# count and every distinct column-11 value; the id lets Python check the row order against the registry
AWK = r"""
BEGIN { FS = OFS = "\t" }
{ c11[$11] = 1 }
$10 != "Unclassified" && $10 != "Low-DNase" { print NR - 1, $10, $4 }
END { s = ""; for (k in c11) s = s (s == "" ? "" : "|") k; print "#END", NR, s }
"""


def log(msg):
    print(f"{time.strftime('%H:%M:%S')} {msg}", flush=True)


def read_tsv(path):
    with open(path, newline="") as fh:
        return list(csv.DictReader(fh, delimiter="\t"))


def load_registry(path):
    chrom, start, end, ids, cls = [], [], [], [], []
    with gzip.open(path, "rt") as fh:
        for line in fh:
            f = line.rstrip("\n").split("\t")
            chrom.append(f[0])
            start.append(int(f[1]))
            end.append(int(f[2]))
            ids.append(f[3])
            cls.append(f[9])
    if len(ids) != N_ELEMENTS:
        sys.exit(f"registry has {len(ids)} rows, expected {N_ELEMENTS}")
    return chrom, np.array(start, np.int64), np.array(end, np.int64), np.array(ids), cls


def fetch_one(acc, outdir, registry_ids):
    url = f"{PORTAL}/files/{acc}/@@download/{acc}.bed.gz"
    # speed-limit aborts a stalled transfer; a truncated body makes gzip fail, which pipefail surfaces
    cmd = (f"set -o pipefail; curl -sSfL --connect-timeout 60 --speed-limit 20000 --speed-time 120 '{url}'"
           f" | gzip -dc | mawk '{AWK}'")
    p = subprocess.run(["bash", "-c", cmd], capture_output=True)
    if p.returncode != 0:
        raise RuntimeError(f"pipeline exit {p.returncode}: {p.stderr.decode(errors='replace').strip()[:300]}")
    lines = p.stdout.decode().splitlines()
    if not lines or not lines[-1].startswith("#END\t"):
        raise RuntimeError("no trailer")
    _, n_rows, c11 = lines[-1].split("\t")
    if int(n_rows) != N_ELEMENTS:
        raise RuntimeError(f"{n_rows} rows, expected {N_ELEMENTS}")
    if "|" in c11:
        raise RuntimeError(f"column 11 not constant: {c11}")
    body = lines[:-1]
    vocab, codes, idx = {}, np.empty(len(body), np.uint8), np.empty(len(body), np.uint32)
    for i, line in enumerate(body):
        r, cls, eid = line.split("\t")
        r = int(r)
        if registry_ids[r] != eid:
            raise RuntimeError(f"row {r} is {eid}, registry has {registry_ids[r]}")
        idx[i] = r
        codes[i] = vocab.setdefault(cls, len(vocab))
    if len(vocab) > 255:
        raise RuntimeError("class vocabulary exceeds uint8")
    arr = np.empty(len(body), ROW_DTYPE)
    arr["idx"], arr["code"] = idx, codes
    tmp = outdir / f"{acc}.npy.part"
    with open(tmp, "wb") as fh:
        np.save(fh, arr)
    os.replace(tmp, outdir / f"{acc}.npy")
    meta = {"file_accession": acc, "n_rows": int(n_rows), "n_active": len(body), "completeness": c11,
            "vocab": list(vocab), "class_counts": {k: int((codes == v).sum()) for k, v in vocab.items()}}
    (outdir / f"{acc}.json.part").write_text(json.dumps(meta))
    os.replace(outdir / f"{acc}.json.part", outdir / f"{acc}.json")
    return meta


def fetch_with_retry(acc, outdir, registry_ids):
    for attempt in range(6):
        try:
            return fetch_one(acc, outdir, registry_ids)
        except Exception as e:
            if attempt == 5:
                raise
            wait = 15 * 2 ** attempt
            log(f"{acc} attempt {attempt + 1} failed, retry in {wait}s: {e}")
            time.sleep(wait)


def ccre_rows(args):
    return [r for r in read_tsv(args.biosamples_in) if r["layer"] == "ccre"]


def cmd_fetch(args):
    outdir = args.work / "biosamples"
    outdir.mkdir(parents=True, exist_ok=True)
    rows = ccre_rows(args)
    todo = [r["file_accession"] for r in rows if not (outdir / f"{r['file_accession']}.json").exists()]
    log(f"fetch: {len(rows)} cCRE biosamples, {len(rows) - len(todo)} already done, {len(todo)} to fetch")
    if not todo:
        return
    _, _, _, registry_ids, _ = load_registry(args.registry)
    t0, done, failed = time.time(), 0, []
    with ThreadPoolExecutor(args.workers) as ex:
        futs = {ex.submit(fetch_with_retry, acc, outdir, registry_ids): acc for acc in todo}
        for fut in as_completed(futs):
            acc = futs[fut]
            try:
                meta = fut.result()
                done += 1
                rate = done / (time.time() - t0)
                log(f"{acc} active={meta['n_active']} {meta['completeness']} [{done}/{len(todo)},"
                    f" eta {(len(todo) - done) / rate / 60:.0f} min]")
            except Exception as e:
                failed.append(acc)
                log(f"{acc} FAILED: {e}")
    if failed:
        sys.exit(f"{len(failed)} accessions failed: {' '.join(failed)}")


def load_biosample_tables(args):
    outdir = args.work / "biosamples"
    tables = []
    for r in ccre_rows(args):
        acc = r["file_accession"]
        meta_path = outdir / f"{acc}.json"
        if not meta_path.exists():
            sys.exit(f"{acc} not fetched; run fetch first")
        meta = json.loads(meta_path.read_text())
        tables.append((int(r["biosample_id"]), meta, np.load(outdir / f"{acc}.npy", mmap_mode="r")))
    return tables


def merge_chrom(name, lo, hi, chrom_code, start, end, ids, cls, tables, frag_offset, frags, outpath):
    parts_idx, parts_key = [], []
    for k, (bid, _, arr) in enumerate(tables):
        a, b = np.searchsorted(arr["idx"], [lo, hi])
        if b > a:
            sl = np.asarray(arr[a:b])
            parts_idx.append(sl["idx"])
            parts_key.append(frag_offset[k] + sl["code"].astype(np.int64))
    idx = np.concatenate(parts_idx) if parts_idx else np.empty(0, np.uint32)
    key = np.concatenate(parts_key) if parts_key else np.empty(0, np.int64)
    del parts_idx, parts_key
    # fragment keys are laid out in biosample_id order, so sorting by key sorts activity by biosample_id
    order = np.lexsort((key, idx))
    idx, key = idx[order], key[order]
    del order
    bounds = np.searchsorted(idx, np.arange(lo, hi + 1))
    tmp = outpath.with_suffix(".part")
    n_act = 0
    with open(tmp, "wb") as raw:
        gz = subprocess.Popen(["pigz", "-p", "2", "-6"], stdin=subprocess.PIPE, stdout=raw)
        buf = []
        for j, r in enumerate(range(lo, hi)):
            a, b = bounds[j], bounds[j + 1]
            n = int(b - a)
            n_act += n
            buf.append(f'{{"chr":{chrom_code},"ccre_start":{start[r]},"ccre_end":{end[r]},"ccre_id":"{ids[r]}",'
                       f'"class":"{cls[r]}","n_active_biosamples":{n},"activity":[{",".join(frags[key[a:b]])}]}}\n')
            if len(buf) >= 2000:
                gz.stdin.write("".join(buf).encode())
                buf = []
        gz.stdin.write("".join(buf).encode())
        gz.stdin.close()
        if gz.wait() != 0:
            raise RuntimeError(f"pigz failed for {name}")
    os.replace(tmp, outpath)
    return hi - lo, n_act


def cmd_merge(args):
    chrom, start, end, ids, cls = load_registry(args.registry)
    tables = sorted(load_biosample_tables(args), key=lambda t: t[0])
    if len({t[0] for t in tables}) != len(tables):
        sys.exit("duplicate biosample_id among cCRE rows")
    frag_offset, frags = [], []
    for bid, meta, _ in tables:
        frag_offset.append(len(frags))
        frags.extend(json.dumps({"biosample_id": bid, "class": c}, separators=(",", ":")) for c in meta["vocab"])
    frags = np.array(frags, dtype=object)
    outdir = args.out / "ccre_activity"
    outdir.mkdir(parents=True, exist_ok=True)

    runs, i = [], 0
    while i < len(chrom):
        j = i
        while j < len(chrom) and chrom[j] == chrom[i]:
            j += 1
        runs.append((chrom[i], i, j))
        i = j
    if len({c for c, _, _ in runs}) != len(runs):
        sys.exit("registry chromosomes are not contiguous")
    unmapped = [(c, j - i) for c, i, j in runs if c not in CHR_CODE]
    for c, n in unmapped:
        log(f"UNMAPPED chromosome {c}: {n} cCREs not written")
    total_rows = total_act = 0
    for name, lo, hi in runs:
        if name not in CHR_CODE:
            continue
        t0 = time.time()
        code = CHR_CODE[name]
        n_rows, n_act = merge_chrom(name, lo, hi, code, start, end, ids, cls, tables, frag_offset, frags,
                                    outdir / f"chr{code}.json.gz")
        total_rows += n_rows
        total_act += n_act
        log(f"{name}: {n_rows} cCREs, {n_act} activity elements, {time.time() - t0:.0f}s")
    log(f"merge: {total_rows} cCREs written, {total_act} activity elements,"
        f" {sum(n for _, n in unmapped)} unmapped")


def cmd_biosamples(args):
    outdir = args.work / "biosamples"
    out_rows = []
    for r in read_tsv(args.biosamples_in):
        layer = r["layer"]
        completeness = ""
        if layer == "ccre":
            meta_path = outdir / f"{r['file_accession']}.json"
            if not meta_path.exists():
                sys.exit(f"{r['file_accession']} not fetched; run fetch first")
            completeness = json.loads(meta_path.read_text())["completeness"]
        out_rows.append([r["biosample_id"], LAYER[layer], r["annotation_accession"], r["file_accession"],
                         r["biosample_term_name"], r["ontology_id"], r["classification"], r["organ"],
                         r["life_stage"], r["donor_accession"], MODEL[r["model"]] if layer == "re2g" else "",
                         completeness, r["description"]])
    args.out.mkdir(parents=True, exist_ok=True)
    tmp = args.out / "encode_biosamples.tsv.part"
    with open(tmp, "w", newline="") as fh:
        w = csv.writer(fh, delimiter="\t", lineterminator="\n")
        w.writerow(BIOSAMPLE_COLUMNS)
        w.writerows(out_rows)
    os.replace(tmp, args.out / "encode_biosamples.tsv")
    log(f"biosamples: {len(out_rows)} rows")


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("command", choices=["fetch", "merge", "biosamples", "all"])
    ap.add_argument("--raw", type=Path, default=Path("/mnt/disks/data/encode/raw"))
    ap.add_argument("--work", type=Path, default=Path("/mnt/disks/data/encode/work/ccre"))
    ap.add_argument("--out", type=Path, default=Path("/mnt/disks/data/encode/out"))
    ap.add_argument("--workers", type=int, default=WORKERS)
    args = ap.parse_args()
    args.registry = args.raw / "ccre" / "ENCFF420VPZ.bed.gz"
    args.biosamples_in = args.raw / "encode_biosamples.tsv"
    if args.command in ("fetch", "all"):
        cmd_fetch(args)
    if args.command in ("merge", "all"):
        cmd_merge(args)
    if args.command in ("biosamples", "all"):
        cmd_biosamples(args)


if __name__ == "__main__":
    main()
