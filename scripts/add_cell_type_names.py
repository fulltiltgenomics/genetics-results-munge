#!/usr/bin/env python3
"""Append the cell-type name columns to an already-munged open_chromatin / variant_effect file.

The munges write `cell_type_name` and `cell_type_context` themselves (`peak_utils.add_cell_type_names`).
This is for a file munged before they did, or before a label was added to
metadata/cell_type_labels.tsv, whose source inputs are not at hand: the two columns depend on
nothing but the row's own `cell_type` and the label table, so they can be written onto the
finished file and the result is the file a re-munge would produce.

Rows and their order are not touched, so nothing is sorted; the output is re-compressed and
re-indexed in the product's own index mode. An input that already ends in the two columns has
them replaced, which is how a corrected label reaches a published file.

The rows never fit one DataFrame for the larger atlases and nothing about them needs one, so
this streams lines through its own bgzip pipe rather than going through a `peak_utils` writer.

Usage:
  scripts/add_cell_type_names.py --product open_chromatin --resource marderstein \
    --input marderstein_open_chromatin.tsv.gz --output v2/marderstein_open_chromatin.tsv.gz
"""

import argparse
import subprocess
from collections import Counter

from munge_marderstein import VE_COLUMNS
from peak_utils import (
    CELL_TYPE_NAME_COLUMNS,
    INTERVAL_INDEX,
    OPEN_CHROMATIN_COLUMNS,
    POINT_INDEX,
    cell_type_names,
)

# column layout and index mode of each product; the index mode is not a free choice (see
# peak_utils.TabixIndex), so it is taken from the product rather than from a flag
PRODUCTS = {
    "open_chromatin": (OPEN_CHROMATIN_COLUMNS, INTERVAL_INDEX),
    "variant_effect": (VE_COLUMNS, POINT_INDEX),
}


def parse_args() -> argparse.Namespace:
    p = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    p.add_argument("--input", required=True, help="munged .tsv.gz (local)")
    p.add_argument("--output", required=True, help="output .tsv.gz (local)")
    p.add_argument("--product", required=True, choices=sorted(PRODUCTS))
    p.add_argument("--resource", required=True, help="resource the file belongs to, as the label table spells it")
    p.add_argument("--threads", type=int, default=2, help="bgzip compression threads (default: 2)")
    return p.parse_args()


def add_names(input_path: str, output_path: str, product: str, resource: str, threads: int = 2) -> Counter:
    """Write `input_path` with the two name columns to `output_path`. Returns rows per cell_type
    label, keyed by (label, whether the table named it)."""
    columns, index = PRODUCTS[product]
    base = columns[: -len(CELL_TYPE_NAME_COLUMNS)]
    names = {
        row["cell_type"].encode(): "\t".join(
            "NA" if not row[c] else row[c] for c in CELL_TYPE_NAME_COLUMNS
        ).encode()
        for row in cell_type_names(resource).iter_rows(named=True)
    }
    unnamed = b"\t".join([b"NA"] * len(CELL_TYPE_NAME_COLUMNS))
    cell_type_idx = base.index("cell_type")
    seen: Counter = Counter()

    with open(output_path, "wb") as out_fh:
        reader = subprocess.Popen(["gzip", "-cd", input_path], stdout=subprocess.PIPE)
        writer = subprocess.Popen(["bgzip", "-@", str(threads), "-c"], stdin=subprocess.PIPE, stdout=out_fh)
        try:
            header = reader.stdout.readline().rstrip(b"\n").decode().split("\t")
            if not header[0].startswith("#"):
                raise ValueError(f"{input_path} does not start with a #-prefixed header line")
            header[0] = header[0][1:]
            # an input that already carries the columns is cut back to the ones before them
            n_keep = len(base)
            if header not in (base, columns):
                raise ValueError(f"{input_path} is not a {product} file: its columns are {header}")
            writer.stdin.write(("#" + "\t".join(columns) + "\n").encode())
            for line in reader.stdout:
                fields = line.rstrip(b"\n").split(b"\t")
                if len(fields) != len(header):
                    raise ValueError(f"row with {len(fields)} fields under a {len(header)}-column header: {line[:200]!r}")
                label = fields[cell_type_idx]
                suffix = names.get(label)
                seen[(label.decode(), suffix is not None)] += 1
                writer.stdin.write(b"\t".join(fields[:n_keep]) + b"\t" + (suffix or unnamed) + b"\n")
        finally:
            # a raising loop must not leave bgzip running on a half-written output
            try:
                if not writer.stdin.closed:
                    writer.stdin.close()
            except BrokenPipeError:
                pass
            rc_w = writer.wait()
            reader.stdout.close()
            rc_r = reader.wait()
    if rc_r != 0:
        raise subprocess.CalledProcessError(rc_r, f"gzip -cd {input_path}")
    if rc_w != 0:
        raise subprocess.CalledProcessError(rc_w, "bgzip -c")

    subprocess.run(["tabix", "-f"] + index.args + [output_path], check=True)
    print(f"  indexed {output_path}.tbi ({index.label})")
    return seen


def main() -> None:
    args = parse_args()
    seen = add_names(args.input, args.output, args.product, args.resource, args.threads)

    named = {label: n for (label, hit), n in seen.items() if hit}
    unnamed = {label: n for (label, hit), n in seen.items() if not hit}
    print(f"{sum(seen.values()):,} rows -> {args.output}")
    print(f"  named:   {sum(named.values()):,} rows in {len(named)} cell_type labels")
    print(f"  unnamed: {sum(unnamed.values()):,} rows in {len(unnamed)} cell_type labels")
    listed = set(cell_type_names(args.resource)["cell_type"].to_list())
    absent = sorted(listed - set(named))
    if absent:
        print(f"  {len(absent)} labels the table lists for {args.resource} are not in the file: {' '.join(absent)}")


if __name__ == "__main__":
    main()
