"""What every gene-indexed QTL credible set file (`*.qtl.tsv.gz`) shares: the credible set
schema, the output column order and the gene coordinates. The API takes the merged response
header from whichever qtl file it reads first, so the builders must not differ in these.
"""

import polars as pl

from sumstat_utils import chrom_code_expr

CS_SCHEMA = {
    "#dataset": pl.Utf8,
    "data_type": pl.Utf8,
    "trait": pl.Utf8,
    "trait_original": pl.Utf8,
    "cell_type": pl.Utf8,
    "chr": pl.Int8,
    "pos": pl.Int32,
    "ref": pl.Utf8,
    "alt": pl.Utf8,
    "mlog10p": pl.Float64,
    "beta": pl.Float64,
    "se": pl.Float64,
    "pip": pl.Float64,
    "cs_id": pl.Utf8,
    "cs_size": pl.Int32,
    "cs_min_r2": pl.Float64,
    "aaf": pl.Float64,
    "most_severe": pl.Utf8,
    "gene_most_severe": pl.Utf8,
}

OUTPUT_COLUMNS = list(CS_SCHEMA.keys()) + ["trait_chr", "trait_start", "trait_end"]


def gene_coordinates(gene_mapping_file: str) -> pl.LazyFrame:
    """Read GENCODE gene coordinates in the API's chromosome convention (X=23, no Y/MT)."""
    return (
        pl.scan_csv(
            gene_mapping_file,
            separator="\t",
            schema_overrides={
                "gene_id": pl.Utf8,
                "chrom": pl.Utf8,
                "gene_start": pl.Int32,
                "gene_end": pl.Int32,
                "gene_strand": pl.Utf8,
                "gene_name": pl.Utf8,
                "gene_type": pl.Utf8,
            },
        )
        .with_columns(
            chrom_code_expr("chrom").cast(pl.Int8).alias("trait_chr")
        )
        .filter(pl.col("trait_chr").lt(24))
        .rename({"gene_start": "trait_start", "gene_end": "trait_end"})
        .with_columns(pl.col("gene_id").str.split(".").list.first().alias("ensg"))
        .select("ensg", "gene_name", "trait_chr", "trait_start", "trait_end")
    )
