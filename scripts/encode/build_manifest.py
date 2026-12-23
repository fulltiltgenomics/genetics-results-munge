#!/usr/bin/env python3
"""Build the ENCODE manifest (rE2G + V4 cCRE annotation sets) and the encode_biosamples table file.

Source: ENCODE portal search API (https://www.encodeproject.org), released sets only.
  re2g : Annotation sets run with distal-regulation-encode_re2g. Per set we keep the
         "thresholded element gene links" file of the rE2G model (the same output_type also holds the
         ABC model's file, told apart by 'encode_e2g_predictions' in submitted_file_name) and the
         gene_list "elements reference" file. Archived sets never reach here: the search asks for
         status=released.
  ccre : per-biosample GRCh38 cCRE V4 sets (bed file), without the agnostic registry set.

Outputs (--outdir, default /mnt/disks/data/encode/raw):
  manifest.tsv          one row per annotation set per layer
  encode_biosamples.tsv manifest attributes plus an integer biosample_id
  biosample_ids.tsv     append-only ledger of annotation accession -> biosample_id, never shrinks

Downstream tables key on biosample_id, so an id must never change or be reused. Ids stay stable only
because the ledger (seeded from an existing encode_biosamples.tsv when it is absent) is read from
--outdir before assigning: known accessions keep their id, new ones get max+1 onward in sorted order.
That breaks if the ledger and encode_biosamples.tsv are both missing or replaced by an older copy
(ids restart from 1 or collide), so both files travel with the raw archive and are restored before a rerun.
A set that leaves the portal keeps its ledger row, so its id is never handed to another accession.

The annotation accession is the biosample key: the CellType column inside an rE2G file is a term name
shared by several donors.
"""
import argparse
import csv
import http.client
import json
import os
import sys
import time
import urllib.parse
import urllib.request

PORTAL = "https://www.encodeproject.org"
AGNOSTIC_CCRE_SET = "ENCSR800VNX"
EXPECTED = {"re2g": 1460, "ccre": 1678}

FILE_FIELDS = ["files.accession", "files.submitted_file_name", "files.file_size", "files.md5sum",
               "files.output_type", "files.file_format", "files.status"]
SET_FIELDS = ["accession", "description", "status", "donor", "biosample_ontology"]

MANIFEST_COLS = ["layer", "annotation_accession", "file_accession", "file_size", "md5",
                 "biosample_term_name", "ontology_id", "classification", "organ", "life_stage",
                 "donor_accession", "description", "model", "gene_list_accession",
                 "gene_list_size", "gene_list_md5"]


def search(params, fields):
    q = urllib.parse.urlencode(params + [("field", f) for f in fields] + [("format", "json"), ("limit", "all")])
    req = urllib.request.Request(f"{PORTAL}/search/?{q}", headers={"Accept": "application/json"})
    for attempt in range(5):
        try:
            with urllib.request.urlopen(req, timeout=300) as r:
                return json.load(r)["@graph"]
        except (OSError, http.client.IncompleteRead):
            if attempt == 4:
                raise
            time.sleep(5 * 2 ** attempt)


def donor_life_stages():
    rows = search([("type", "HumanDonor")], ["accession", "life_stage"])
    return {r["accession"]: r.get("life_stage", "") for r in rows}


def common(ann, life_stages):
    bo = ann.get("biosample_ontology") or {}
    donors = ann.get("donor") or []
    if isinstance(donors, str):
        donors = [donors]
    donors = [d.strip("/").split("/")[-1] for d in donors]
    return {
        "annotation_accession": ann["accession"],
        "biosample_term_name": bo.get("term_name", ""),
        "ontology_id": bo.get("term_id", ""),
        "classification": bo.get("classification", ""),
        "organ": ";".join(bo.get("organ_slims", [])),
        "life_stage": ";".join(sorted({life_stages[d] for d in donors if life_stages.get(d)})),
        "donor_accession": ";".join(donors),
        "description": ann["description"],
    }


def pick(files, **want):
    return [f for f in files if f["status"] == "released" and all(f.get(k) == v for k, v in want.items())]


def re2g_rows(life_stages):
    sets = search([("type", "Annotation"), ("software_used.software.name", "distal-regulation-encode_re2g"),
                   ("status", "released")], SET_FIELDS + FILE_FIELDS)
    rows, problems = [], []
    for ann in sets:
        files = ann.get("files", [])
        thr = [f for f in pick(files, output_type="thresholded element gene links")
               if "encode_e2g_predictions" in f["submitted_file_name"]]
        genes = [f for f in pick(files, output_type="elements reference") if "gene_list" in f["submitted_file_name"]]
        if len(thr) != 1 or len(genes) != 1:
            problems.append((ann["accession"], len(thr), len(genes)))
            continue
        t, g = thr[0], genes[0]
        row = common(ann, life_stages)
        row.update(layer="re2g", file_accession=t["accession"], file_size=t["file_size"], md5=t["md5sum"],
                   model="extended" if "(extended)" in ann["description"] else "dnase_only",
                   gene_list_accession=g["accession"], gene_list_size=g["file_size"], gene_list_md5=g["md5sum"])
        rows.append(row)
    return rows, problems


def ccre_rows(life_stages):
    sets = search([("type", "Annotation"), ("annotation_type", "candidate Cis-Regulatory Elements"),
                   ("encyclopedia_version", "ENCODE v4"), ("organism.scientific_name", "Homo sapiens"),
                   ("assembly", "GRCh38"), ("status", "released")], SET_FIELDS + FILE_FIELDS)
    rows, problems = [], []
    for ann in sets:
        if ann["accession"] == AGNOSTIC_CCRE_SET:
            continue
        beds = pick(ann.get("files", []), file_format="bed")
        if len(beds) != 1:
            problems.append((ann["accession"], len(beds), 0))
            continue
        b = beds[0]
        row = common(ann, life_stages)
        row.update(layer="ccre", file_accession=b["accession"], file_size=b["file_size"], md5=b["md5sum"],
                   model="", gene_list_accession="", gene_list_size="", gene_list_md5="")
        rows.append(row)
    return rows, problems


def assign_ids(accessions, known):
    """Return {accession: id}: known ids kept, unseen accessions numbered above every id ever issued."""
    ids = dict(known)
    nxt = max(ids.values(), default=0) + 1
    for acc in sorted(set(accessions) - set(ids)):
        ids[acc] = nxt
        nxt += 1
    return ids


def read_known_ids(outdir):
    # rejects one accession with two ids, not one id held by two accessions: a hand-edited ledger
    # with a duplicated id passes here and two biosamples then share it downstream
    known = {}
    for name, key in (("encode_biosamples.tsv", "annotation_accession"), ("biosample_ids.tsv", "annotation_accession")):
        path = os.path.join(outdir, name)
        if os.path.exists(path):
            with open(path, newline="") as fh:
                for r in csv.DictReader(fh, delimiter="\t"):
                    if known.setdefault(r[key], int(r["biosample_id"])) != int(r["biosample_id"]):
                        sys.exit(f"{name}: {r[key]} has a different id than another ledger source")
    return known


def write_tsv(path, cols, rows):
    # overwrites in place: a crash mid-write can truncate the ledger, and the archived copy in the
    # bucket is then the only intact one
    with open(path, "w", newline="") as fh:
        w = csv.DictWriter(fh, cols, delimiter="\t", extrasaction="ignore")
        w.writeheader()
        w.writerows(rows)


def main():
    ap = argparse.ArgumentParser(description=__doc__.split("\n")[0])
    ap.add_argument("--outdir", default="/mnt/disks/data/encode/raw")
    args = ap.parse_args()
    os.makedirs(args.outdir, exist_ok=True)

    known = read_known_ids(args.outdir)
    life_stages = donor_life_stages()
    all_rows = []
    for layer, fn in (("re2g", re2g_rows), ("ccre", ccre_rows)):
        rows, problems = fn(life_stages)
        print(f"{layer}: {len(rows)} sets (expected {EXPECTED[layer]})"
              + ("" if len(rows) == EXPECTED[layer] else "  ** DIFFERS **"), file=sys.stderr)
        for acc, n_file, n_gene in problems:
            print(f"  skipped {acc}: {n_file} matching files, {n_gene} gene lists", file=sys.stderr)
        all_rows += rows

    all_rows.sort(key=lambda r: (r["layer"], r["annotation_accession"]))
    write_tsv(os.path.join(args.outdir, "manifest.tsv"), MANIFEST_COLS, all_rows)
    ids = assign_ids([r["annotation_accession"] for r in all_rows], known)
    for r in all_rows:
        r["biosample_id"] = ids[r["annotation_accession"]]
    write_tsv(os.path.join(args.outdir, "encode_biosamples.tsv"), ["biosample_id"] + MANIFEST_COLS, all_rows)
    write_tsv(os.path.join(args.outdir, "biosample_ids.tsv"), ["annotation_accession", "biosample_id"],
              [dict(annotation_accession=a, biosample_id=i) for a, i in sorted(ids.items(), key=lambda kv: kv[1])])


if __name__ == "__main__":
    main()
