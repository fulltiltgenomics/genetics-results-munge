#!/usr/bin/env python3
"""Merge per-trait gene burden / exome result files into one combined tabixed file.

The inverse of `split_burden_per_trait.py`: input is a directory of `<trait>.tsv.gz` files,
each with its `.tbi`, as that script or `write_exome_output(per_trait_dir=...)` writes them;
output is one bgzipped TSV holding every row of every trait, sorted and indexed on the same
columns. For the gene burden layout that is the unfiltered, gene-indexed file
`/gene_based/{gene}` reads when asked for everything a gene has, where the
`mlog10p_burden > 4` companion only holds the hits.

The rows never fit one DataFrame (genebass is ~327M), so this does not go through
`write_exome_output`: it writes its own bgzip pipe. One sequence (chromosome) at a time,
each per-trait file is asked for that sequence through its index and the rows are handed to
an external `sort`, so what has to fit in RAM is sort's buffer and what has to fit on disk
is one chromosome's spill plus the compressed output. Sorting the whole export at once is
the shuffle the genebass conversion avoids; a chromosome of it is not.

Row order is the tabix columns, then the trait column, then the whole line, so the output
does not depend on the order the directory lists its files in.

Every input row is counted on its way into sort and again on its way out; the two must
agree, and `--expect-rows` checks them against a number from elsewhere (the BigQuery
`gene_burden_results` count for the dataset is loaded from the same per-trait files).

Usage:
  scripts/merge_burden_per_trait.py \
    --input-dir /mnt/disks/data/genebass_gene_burden/gene_burden_results_per_trait \
    --output /mnt/disks/data/genebass_gene_burden/gene_burden_results.unfiltered.tsv.gz \
    --expect-rows 327178721
"""

import argparse
import gzip
import os
import subprocess
import sys
from pathlib import Path

from split_burden_per_trait import _sort_columns
from sumstat_utils import upload_to_gcs

CHUNK = 1 << 20


def parse_args() -> argparse.Namespace:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input-dir", required=True, help="Local directory of per-trait files and their .tbi")
    parser.add_argument("--output", required=True, help="Combined output .tsv.gz (local)")
    parser.add_argument("--trait-col", type=int, default=16,
                        help="1-based column holding the trait key (default: 16, trait_original in the gene burden layout)")
    parser.add_argument("--tabix-args", default="-s5 -b6 -e6",
                        help="tabix -s/-b/-e args; also define the sort key (default: gene locus)")
    parser.add_argument("--suffix", default=".tsv.gz", help="Per-trait file suffix (default: .tsv.gz)")
    parser.add_argument("--tmp-dir", help="sort's scratch directory (default: next to --output)")
    parser.add_argument("--sort-mem", default="2G", help="sort's buffer size, as sort -S takes it (default: 2G)")
    parser.add_argument("--threads", type=int, default=2, help="bgzip compression threads (default: 2)")
    parser.add_argument("--expect-rows", type=int, help="Fail unless exactly this many rows were merged")
    parser.add_argument("--stage", help="gs:// path to upload the output and its index to (off by default)")
    return parser.parse_args()


def read_header(path: Path) -> bytes:
    with gzip.open(path, "rb") as f:
        header = f.readline()
    if not header.startswith(b"#"):
        raise ValueError(f"{path} does not start with a #-prefixed header line")
    return header


def list_sequences(files: list[Path]) -> list[str]:
    """Every sequence name any input's index knows, in numeric order."""
    seqs: set[str] = set()
    for path in files:
        out = subprocess.run(["tabix", "-l", str(path)], check=True, capture_output=True, text=True).stdout
        seqs.update(out.split())
    non_numeric = sorted(s for s in seqs if not s.isdigit())
    if non_numeric:
        # the output contract codes every chromosome as an integer; a name that is not one
        # would also have no defined place in the output's order
        raise ValueError(f"non-numeric sequence names in the inputs: {non_numeric}")
    return sorted(seqs, key=int)


def merge_sequence(seq: str, files: list[Path], sort_cmd: list[str], sink) -> tuple[int, int]:
    """Sort one sequence's rows from every input into `sink`. Returns (rows in, rows out)."""
    n_in = n_out = 0
    sorter = subprocess.Popen(sort_cmd, stdin=subprocess.PIPE, stdout=subprocess.PIPE,
                              env={**os.environ, "LC_ALL": "C"})
    try:
        for path in files:
            rows = subprocess.run(["tabix", str(path), seq], check=True, capture_output=True).stdout
            if rows:
                n_in += rows.count(b"\n")
                sorter.stdin.write(rows)
        # sort emits nothing before its input ends, so writing it all and then reading cannot
        # deadlock on a full pipe
        sorter.stdin.close()
        while chunk := sorter.stdout.read(CHUNK):
            n_out += chunk.count(b"\n")
            sink.write(chunk)
    finally:
        if not sorter.stdin.closed:
            sorter.stdin.close()
        rc = sorter.wait()
    if rc != 0:
        raise subprocess.CalledProcessError(rc, sort_cmd)
    return n_in, n_out


def main() -> None:
    args = parse_args()
    tabix_args = args.tabix_args.split()
    _, beg_i, end_i = _sort_columns(tabix_args)

    files = sorted(Path(args.input_dir).glob(f"*{args.suffix}"))
    if not files:
        raise SystemExit(f"no *{args.suffix} files in {args.input_dir}")
    missing = [p.name for p in files if not Path(f"{p}.tbi").exists()]
    if missing:
        raise SystemExit(f"{len(missing)} inputs have no .tbi, e.g. {missing[:3]}")

    header = read_header(files[0])
    differing = [p.name for p in files[1:] if read_header(p) != header]
    if differing:
        raise SystemExit(f"{len(differing)} inputs have a different header from {files[0].name}, e.g. {differing[:3]}")

    seqs = list_sequences(files)
    print(f"{len(files):,} per-trait files, {len(seqs)} sequences: {' '.join(seqs)}", flush=True)

    out_path = Path(args.output)
    out_path.parent.mkdir(parents=True, exist_ok=True)
    tmp_dir = args.tmp_dir or str(out_path.parent)
    sort_cmd = [
        "sort", "-t", "\t", "-S", args.sort_mem, "-T", tmp_dir,
        f"-k{beg_i + 1},{beg_i + 1}n", f"-k{end_i + 1},{end_i + 1}n", f"-k{args.trait_col},{args.trait_col}",
    ]

    total_in = total_out = 0
    with open(out_path, "wb") as out_fh:
        bgzip = subprocess.Popen(["bgzip", "-@", str(args.threads), "-c"], stdin=subprocess.PIPE, stdout=out_fh)
        try:
            bgzip.stdin.write(header)
            for seq in seqs:
                n_in, n_out = merge_sequence(seq, files, sort_cmd, bgzip.stdin)
                print(f"  {seq}: {n_in:,} rows", flush=True)
                if n_in != n_out:
                    raise RuntimeError(f"sequence {seq}: {n_in:,} rows went into sort and {n_out:,} came out")
                total_in += n_in
                total_out += n_out
        finally:
            # a raising merge must not leave bgzip running on a half-written output
            try:
                if not bgzip.stdin.closed:
                    bgzip.stdin.close()
            except BrokenPipeError:
                pass
            rc = bgzip.wait()
    if rc != 0:
        raise subprocess.CalledProcessError(rc, "bgzip -c")

    print(f"{total_out:,} rows from {len(files):,} per-trait files -> {out_path}")
    if args.expect_rows is not None and total_out != args.expect_rows:
        sys.exit(f"expected {args.expect_rows:,} rows, merged {total_out:,}")

    subprocess.run(["tabix", "-f"] + tabix_args + [str(out_path)], check=True)
    print(f"  indexed {out_path}.tbi (tabix {' '.join(tabix_args)})")

    if args.stage:
        upload_to_gcs(str(out_path), args.stage)


if __name__ == "__main__":
    main()
