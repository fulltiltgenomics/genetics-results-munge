import os
import sys
from pathlib import Path

import polars as pl

# sumstat_utils lives one directory up, which is not on the path when this is run as a script
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from sumstat_utils import chrom_code_expr  # noqa: E402

from munge_coloc_file import FINNGEN_DATASETS, QUANT_DATA_TYPE
from munge_coloc_file_map_traits import GENE_ID_DATA_TYPES, GENE_TABLE_DATASETS, _build_lookups, read_gene_table

# R14 coloc credible set munging.
# Input columns: trait region rsid cs low_purity p beta se mlogp cs_specific_prob dataset tissue quant
# dataset/tissue/quant are now explicit columns (in R13 they were packed into one string).
#
# `trait` is the gene name for the rows the colocalization file names by gene (every eQTL
# Catalogue row, and the eQTL and sQTL rows of the other datasets), from the same lookups as
# munge_coloc_file_map_traits.py, so the two files agree on `trait`. `trait_original` keeps
# the raw id and is what the two files are joined on.

# FinnLiver is FinnGen-internal but a multi-quant molecular QTL, so its trait_original
# also gets the quant suffix (like eQTL Catalogue traits)
QUANT_TAG_FINNGEN = {"FinnLiver"}

finngen_name_map = {k: v[0] for k, v in FINNGEN_DATASETS.items()}
finngen_cell_type_map = {k: v[1] for k, v in FINNGEN_DATASETS.items()}


def main(filename, eqtl_cat_metadata_filename, output_filename, gene_table_filename):
    pheno_dir = os.path.join(os.path.dirname(os.path.abspath(eqtl_cat_metadata_filename)), "metadata")
    pheno_lookup, gene_lookup = (df.lazy() for df in _build_lookups(pheno_dir))

    # catalogue metadata: (study_label, sample_group, quant_method) -> (dataset_id, cell_type)
    # cell_type = tissue_label|condition_label with spaces replaced by underscores
    meta = (
        pl.read_csv(eqtl_cat_metadata_filename, separator="\t")
        .with_columns(
            pl.concat_str(pl.col("tissue_label"), pl.col("condition_label"), separator="|")
            .str.replace_all(" ", "_")
            .alias("cat_cell_type")
        )
        .select(
            pl.col("study_label").alias("dataset"),
            pl.col("sample_group").alias("tissue"),
            pl.col("quant_method").alias("quant"),
            pl.col("dataset_id").alias("cat_dataset"),
            "cat_cell_type",
        )
        .unique(subset=["dataset", "tissue", "quant"])
        .lazy()
    )

    data = (
        pl.scan_csv(
            filename,
            separator="\t",
            infer_schema_length=100000,
            schema_overrides={
                "trait": pl.Utf8,
                "p": pl.Float64,
                "beta": pl.Float64,
                "se": pl.Float64,
                "mlogp": pl.Float64,
                "low_purity": pl.Utf8,  # 0 / 1 / NA (NA for catalogue datasets)
                "dataset": pl.Utf8,
                "tissue": pl.Utf8,
                "quant": pl.Utf8,
            },
            null_values=["NA"],
        )
        # keep good and unknown-purity credible sets, drop only explicitly low purity (=1)
        .filter(pl.col("low_purity").ne("1").fill_null(True))
        .filter(pl.col("beta").is_not_null())
        .with_columns(
            pl.col("mlogp").round(4).alias("mlog10p"),
            pl.concat_str(pl.col("region"), pl.col("cs"), separator="_").alias("cs_id"),
            chrom_code_expr(pl.col("rsid").str.split("_").list.get(0)).cast(pl.Int8).alias("chr"),
            pl.col("rsid").str.split("_").list.get(1).cast(pl.Int32).alias("pos"),
            pl.col("rsid").str.split("_").list.get(2).alias("ref"),
            pl.col("rsid").str.split("_").list.get(3).alias("alt"),
            pl.col("quant").replace_strict(QUANT_DATA_TYPE, default=None).alias("data_type"),
            pl.col("dataset").is_in(list(FINNGEN_DATASETS.keys())).alias("_is_finngen"),
            # bare gene id from an ENSG-prefixed trait (ge/exon/txrev/majiq)
            pl.col("trait").str.extract(r"^(ENSG\d+)").alias("_gene_key"),
        )
        .join(meta, on=["dataset", "tissue", "quant"], how="left")
        .join(pheno_lookup, left_on="trait", right_on="phenotype_id", how="left")
        .join(gene_lookup, left_on="_gene_key", right_on="gene_key", how="left")
        .join(read_gene_table(gene_table_filename).lazy(), left_on="_gene_key", right_on="gene_key", how="left")
        .with_columns(
            pl.col("beta").map_elements(lambda x: f"{x:.3e}", return_dtype=pl.Utf8).alias("beta"),
            pl.col("se").map_elements(lambda x: f"{x:.3e}", return_dtype=pl.Utf8).alias("se"),
            pl.col("cs_specific_prob").round(4).alias("pip"),
            pl.when(pl.col("_is_finngen"))
            .then(pl.col("dataset").replace_strict(finngen_name_map, default=None))
            .otherwise(pl.col("cat_dataset"))
            .alias("#dataset"),
            pl.when(pl.col("_is_finngen"))
            .then(pl.col("dataset").replace_strict(finngen_cell_type_map, default=None))
            .otherwise(pl.col("cat_cell_type"))
            .alias("cell_type"),
            # quant suffix on trait_original for molecular QTLs (catalogue + FinnLiver)
            pl.when(~pl.col("_is_finngen") | pl.col("dataset").is_in(list(QUANT_TAG_FINNGEN)))
            .then(pl.concat_str(pl.col("trait"), pl.col("quant"), separator="|"))
            .otherwise(pl.col("trait"))
            .alias("trait_original"),
        )
        .with_columns(
            # mapped gene name; the raw trait is kept where nothing maps
            pl.when(pl.col("#dataset").is_in(GENE_TABLE_DATASETS) & pl.col("data_type").is_in(GENE_ID_DATA_TYPES))
            .then(pl.coalesce(pl.col("gene_by_table"), pl.col("trait")))
            .when(~pl.col("_is_finngen") | pl.col("data_type").is_in(GENE_ID_DATA_TYPES))
            .then(pl.coalesce(pl.col("gene_by_pheno"), pl.col("gene_by_id"), pl.col("trait")))
            .otherwise(pl.col("trait"))
            .alias("trait"),
        )
    )

    data.select(
        [
            "#dataset",
            "data_type",
            "trait",
            "trait_original",
            "cell_type",
            "chr",
            "pos",
            "ref",
            "alt",
            "mlog10p",
            "beta",
            "se",
            "pip",
            "cs_id",
        ]
    ).sink_csv(output_filename, separator="\t", null_value="NA")


if __name__ == "__main__":
    if len(sys.argv) != 5:
        print(
            "Usage: python munge_coloc_credset_file.py <filename> <eqtl_cat_metadata_filename> <output_filename> "
            "<gencode.v32.annotation.genes.tsv>"
        )
        sys.exit(1)
    main(sys.argv[1], sys.argv[2], sys.argv[3], sys.argv[4])
