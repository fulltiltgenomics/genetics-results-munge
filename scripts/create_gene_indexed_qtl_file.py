import polars as pl

from qtl_gene_index import CS_SCHEMA, gene_coordinates


def merge(
    data_file: str,
    gene_mapping: pl.LazyFrame,
    map_from_column: str,
    map_to_column: str,
) -> pl.LazyFrame:
    # lazy plan; sinked with the streaming engine (low memory) below. order does not
    # matter because the output is sorted by gene position afterwards.
    return (
        pl.scan_csv(
            data_file,
            separator="\t",
            schema_overrides=CS_SCHEMA,
            infer_schema_length=100000,  # make sure the columns are correct
            null_values=["NA"],
        )
        .join(
            gene_mapping,
            left_on=map_from_column,
            right_on=map_to_column,
            how="left",
        )
        .drop(["ensg", "gene_name"], strict=False)
    )


# data_file = "/mnt/disks/dist_data/FinnGen_Olink_1-4_credible_sets.tsv.gz"
# gene_mapping_file = "/mnt/disks/dist_data/gencode.v49.annotation.genes.tsv"
# map_from_column = "trait"
# map_to_column = "gene_name"

# data_file = "/mnt/disks/dist_data/FinnGen_snRNAseq_202509_credible_sets.tsv.gz"
# gene_mapping_file = "/mnt/disks/dist_data/gencode.v32.annotation.genes.tsv"
# map_from_column = "trait_original"
# map_to_column = "ensg"

# data_file = "/mnt/disks/dist_data/UKB_PPP_credible_sets.tsv.gz"
# gene_mapping_file = "/mnt/disks/dist_data/gencode.v49.annotation.genes.tsv"
# map_from_column = "trait"
# map_to_column = "gene_name"

# data_file = "/mnt/disks/data/eqtl_cat_r8_run/eQTL_Catalogue_R8.tsv"
# gene_mapping_file = "/mnt/disks/data/gencode.v39.annotation.genes.tsv"
# map_from_column = "trait"
# map_to_column = "gene_name"

# Open Targets QTL: gene names come from the same Ensembl 105 (GENCODE v39) metadata as
# eQTL Catalogue's; run on the consequence-stamped file
# data_file = "/mnt/disks/data/nigb/open_targets_qtl_26.09/Open_Targets_QTL_26.09_credible_sets.tsv.gz"
# gene_mapping_file = "/mnt/disks/data/gencode.v39.annotation.genes.tsv"
# map_from_column = "trait"
# map_to_column = "gene_name"

# deCODE pQTL pseudo credible sets: trait is the SomaScan target gene symbol, resolved with
# the same mapping table as the FinnGen SomaScan sets, whose API entry is gencode 49
data_file = "/mnt/disks/data/decode/deCODE_pQTL_2021_pseudo_credible_sets.mlog10p_2.r2_0.6.tsv.gz"
gene_mapping_file = "/mnt/disks/data/gencode.v49.annotation.genes.tsv"
map_from_column = "trait"
map_to_column = "gene_name"

gene_mapping = gene_coordinates(gene_mapping_file)

merged_lf = merge(
    data_file,
    gene_mapping,
    map_from_column,
    map_to_column,
)

out_base = data_file.removesuffix(".tsv.gz").removesuffix(".gz").removesuffix(".tsv")

# stream (low memory) the gene-mapped rows and, separately, the unmapped ones
merged_lf.filter(pl.col("trait_chr").is_not_null()).sink_csv(
    f"{out_base}.qtl.tsv", separator="\t", null_value="NA"
)
merged_lf.filter(pl.col("trait_chr").is_null()).sink_csv(
    f"{out_base}.qtl.unmapped.tsv", separator="\t", null_value="NA"
)

n_unmapped = (
    merged_lf.filter(pl.col("trait_chr").is_null())
    .select(pl.col("trait").n_unique())
    .collect()
    .item()
)
print(f"{n_unmapped} unmapped genes")

# eQTL Catalogue qtl schema is 19 data cols + trait_chr/trait_start/trait_end (cols 20-22):
# sort -T . -k20,20g -k21,21g -k22,22g -k6,6g -k7,7g -k8,8 -k9,9 -k3,3 <out>.qtl.tsv \
#   | bgzip -@4 > <out>.qtl.tsv.gz && tabix -f -s20 -b21 -e21 <out>.qtl.tsv.gz
