#!/usr/bin/env python3
"""Reduce the gnomAD v4.1 gene constraint table to one row per gene, for the results-api's
`/gene_constraint/{gene}` endpoint.

The output carries no coordinates, so it is neither bgzipped nor tabixed -- the API reads the
plain TSV out of GCS once at startup and holds it in memory, as it does the gene-disease files.

Source (input):
  gs://gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv
  One row per transcript, 55 columns, described by the README.txt beside it. What the bytes say,
  as of the 2024-04-18 object this was written against:
    - 211,523 rows: 100,967 Ensembl transcripts (ENST) and 110,556 RefSeq (NM_/XM_). `gene_id`
      is an ENSG on the Ensembl rows and an Entrez number on the RefSeq rows, so the two halves
      share no gene key but the symbol. Neither id carries a version suffix.
    - autosomes only. `chromosome` takes chr1..chr22 on the Ensembl rows and no X or Y gene is in
      the file under either annotation (MECP2, DMD: no rows). The README does not say so.
    - missing is the literal `NA`, in the numeric columns and also in `gene`: 802 Ensembl rows
      have no symbol. No NaN, no inf, no empty fields.
    - `canonical` and `mane_select` are lowercase `true`/`false`. Every MANE Select transcript
      is also canonical.
    - floats are `%.4e` text (`1.3400e+00`); counts and the decile are plain integers.
    - `constraint_flags` is a JSON-style array, `[]` when nothing is flagged, else e.g.
      `["no_exp_lof","outlier_syn"]`.
    - `lof.oe_ci.upper_bin_decile` runs 0..9 with 0 the most constrained decile. The README says
      it is set on MANE Select transcripts, else on the canonical one; in the file it is missing
      on some MANE Select transcripts that do have a LOEUF, and on roughly a third of the
      canonical fallbacks that have one. The run prints both counts.
    - gencode version: not measured. Nothing here joins on the symbol, and the machine this was
      written on has no /mnt/disks/data/gencode.v*.annotation.genes.tsv to measure against.
      gnomAD documents v4.1 as GENCODE v39; `gene_id` is the stable key.

Output:
  <out-dir>/gnomad.v4.1.constraint_metrics.mane.tsv -- the source name with `.mane` inserted, so
  the gnomAD version stays in the file name and a later release does not overwrite this one.
  One row per Ensembl gene, taken from Ensembl transcripts only:
    - the gene's MANE Select transcript, or
    - where the gene has none, its canonical transcript.
  A gene with neither is dropped. On the object above that is 17,481 MANE Select + 1,142
  canonical = 18,623 genes kept and 5 dropped (CMC2, GSTM1, MYOCOS, NPIPB12, ZNF593OS), of
  18,628; the run prints the counts it actually got and they are what to trust.
  `gene_id` is asserted unique. `gene` is not unique and not always present: 508 kept rows have
  no symbol (left empty, reachable by `gene_id` only) and 5 symbols (PINX1, POLR2J3, MATR3,
  TBCE, SIGLEC5) each name two Ensembl genes. Both are printed by the run.

  Columns (OUTPUT_COLUMNS below is the definition; source name where it differs):
    gene, gene_id, transcript, mane_select, canonical,
    lof_obs, lof_exp, lof_oe            lof.obs, lof.exp, lof.oe (high-confidence pLoF)
    lof_oe_ci_lower                     lof.oe_ci.lower
    loeuf                               lof.oe_ci.upper
    loeuf_decile                        lof.oe_ci.upper_bin_decile, 0 = most constrained
    pli                                 lof.pLI
    mis_obs, mis_exp, mis_oe, mis_z     mis.obs, mis.exp, mis.oe, mis.z_score
    syn_z                               syn.z_score
    constraint_flags                    comma-joined, empty when the source has `[]`
  Numbers are written as the source spells them, after checking that each parses as its type.
  Missing values are empty fields.

Staging (off by default): the .sh wrapper uploads behind --stage; this script never uploads.
"""

import argparse
import sys
from pathlib import Path

import polars as pl

from sumstat_utils import fetch_gs

SOURCE = "gs://gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv"

# output name -> (source name, type the source text has to parse as; None for text)
OUTPUT_COLUMNS = {
    "gene": ("gene", None),
    "gene_id": ("gene_id", None),
    "transcript": ("transcript", None),
    "mane_select": ("mane_select", None),
    "canonical": ("canonical", None),
    "lof_obs": ("lof.obs", pl.Int64),
    "lof_exp": ("lof.exp", pl.Float64),
    "lof_oe": ("lof.oe", pl.Float64),
    "lof_oe_ci_lower": ("lof.oe_ci.lower", pl.Float64),
    "loeuf": ("lof.oe_ci.upper", pl.Float64),
    "loeuf_decile": ("lof.oe_ci.upper_bin_decile", pl.Int64),
    "pli": ("lof.pLI", pl.Float64),
    "mis_obs": ("mis.obs", pl.Int64),
    "mis_exp": ("mis.exp", pl.Float64),
    "mis_oe": ("mis.oe", pl.Float64),
    "mis_z": ("mis.z_score", pl.Float64),
    "syn_z": ("syn.z_score", pl.Float64),
    "constraint_flags": ("constraint_flags", None),
}

FLAGS_PATTERN = r'^\[("[a-z_]+"(,"[a-z_]+")*)?\]$'


def load(path: Path) -> pl.DataFrame:
    df = pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=["NA"], quote_char=None)
    missing = [source for source, _ in OUTPUT_COLUMNS.values() if source not in df.columns]
    if missing:
        raise SystemExit(f"{path}: missing columns {missing} -- the source layout changed")
    return df


def select_transcripts(df: pl.DataFrame) -> pl.DataFrame:
    """One Ensembl transcript per gene: MANE Select, else canonical."""
    ensembl = df.filter(pl.col("transcript").str.starts_with("ENST"))
    print(f"  source rows                  : {df.height}", file=sys.stderr)
    print(f"  Ensembl transcripts          : {ensembl.height}", file=sys.stderr)

    if not ensembl["gene_id"].str.contains(r"^ENSG\d+$").all():
        raise SystemExit("an Ensembl transcript row has a gene_id that is not a bare ENSG")
    for column in ("mane_select", "canonical"):
        if not ensembl[column].is_in(["true", "false"]).all():
            raise SystemExit(f"{column}: a value other than true/false")
    chromosomes = sorted(ensembl["chromosome"].unique().to_list(), key=lambda c: (len(c), c))
    print(f"  chromosomes                  : {' '.join(chromosomes)}", file=sys.stderr)

    mane = pl.col("mane_select") == "true"
    canonical = pl.col("canonical") == "true"
    kept = ensembl.filter(mane | (~mane.any().over("gene_id") & canonical))

    genes = ensembl["gene_id"].n_unique()
    n_mane = kept.filter(mane).height
    print(f"  Ensembl genes                : {genes}", file=sys.stderr)
    print(f"  kept, MANE Select            : {n_mane}", file=sys.stderr)
    print(f"  kept, canonical (no MANE)    : {kept.height - n_mane}", file=sys.stderr)
    dropped = ensembl.filter(~pl.col("gene_id").is_in(kept["gene_id"].implode()))
    dropped_genes = sorted(dropped["gene"].fill_null("").unique().to_list())
    print(
        f"  dropped, no MANE no canonical: {dropped['gene_id'].n_unique()} ({', '.join(dropped_genes)})",
        file=sys.stderr,
    )

    if kept["gene_id"].n_unique() != kept.height:
        raise SystemExit("gene_id is not unique: a gene has two MANE Select or two canonical transcripts")
    return kept


def transform(kept: pl.DataFrame) -> pl.DataFrame:
    for source, dtype in OUTPUT_COLUMNS.values():
        if dtype is not None:
            # strict: a value that is not a number of this type stops the run instead of
            # reaching the API, which casts these columns at startup
            kept[source].cast(dtype, strict=True)
    if not kept["constraint_flags"].str.contains(FLAGS_PATTERN).all():
        raise SystemExit("constraint_flags: a value that is not a JSON array of lowercase flag names")

    out = kept.select(
        [pl.col(source).alias(name) for name, (source, _) in OUTPUT_COLUMNS.items()]
    ).with_columns(
        # null rather than "": polars writes an empty string as a quoted `""` to keep it apart
        # from a null, and the field has to be plainly empty
        pl.col("constraint_flags").str.replace_all(r'[\[\]"]', "").replace("", None)
    )
    return out.sort(["gene", "gene_id"], nulls_last=True)


def report(out: pl.DataFrame) -> None:
    mane = pl.col("mane_select") == "true"
    has_loeuf = pl.col("loeuf").is_not_null()
    no_decile = pl.col("loeuf_decile").is_null()
    print(f"  genes written                : {out.height}", file=sys.stderr)
    print(f"  without a symbol             : {out['gene'].null_count()}", file=sys.stderr)
    shared = (
        out.filter(pl.col("gene").is_not_null())
        .group_by(pl.col("gene").str.to_uppercase())
        .len()
        .filter(pl.col("len") > 1)
    )
    print(
        f"  symbols naming >1 gene_id    : {shared.height} ({', '.join(sorted(shared['gene'].to_list()))})",
        file=sys.stderr,
    )
    print(f"  without LOEUF                : {out.filter(~has_loeuf).height}", file=sys.stderr)
    print(
        f"  LOEUF but no decile, MANE    : {out.filter(mane & has_loeuf & no_decile).height}",
        file=sys.stderr,
    )
    print(
        f"  LOEUF but no decile, canon.  : {out.filter(~mane & has_loeuf & no_decile).height}",
        file=sys.stderr,
    )
    flagged = out.filter(pl.col("constraint_flags").is_not_null())
    print(f"  with a constraint flag       : {flagged.height}", file=sys.stderr)
    counts = flagged.group_by("constraint_flags").len().sort("len", descending=True)
    for flags, n in counts.iter_rows():
        print(f"    {flags}: {n}", file=sys.stderr)


def main() -> None:
    parser = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    parser.add_argument("--input", default=SOURCE, help="gs:// URI or local path of the constraint table")
    parser.add_argument("--cache-dir", default=str(Path.home() / "gene_constraint_munge" / "cache"))
    parser.add_argument("--out-dir", default=str(Path.home() / "gene_constraint_munge" / "out"))
    args = parser.parse_args()

    source = fetch_gs(args.input, Path(args.cache_dir))
    out = transform(select_transcripts(load(source)))
    report(out)

    name = source.name.removesuffix(".tsv") + ".mane.tsv"
    output = Path(args.out_dir) / name
    output.parent.mkdir(parents=True, exist_ok=True)
    out.write_csv(output, separator="\t", null_value="")

    # the wrapper reads this line to learn the file name it has to stage
    print(f"wrote {output}")


if __name__ == "__main__":
    main()
