"""Munge a FinnGen single-cell colocalization release (GWAS against the per-cell-type FinnGen
snRNAseq eQTLs or ATACseq caQTLs) into the coloc pair (QC) and credible-set files the API and
BigQuery read, in the same schema as munge_coloc_file.py / munge_coloc_credset_file.py write for
R14.

Inputs, all from the release and the GWAS's own fine-mapping (see R14_UPDATE.md):
  - the release's `FinnGen-<GWAS>.<eQTL|caQTL>.colocQC.tsv.gz`: one row per tested pair, the
    dataset and modality packed into `dataset1`/`dataset2` (`FinnGen-R12--GWAS`,
    `integrated_gex_batch1_5.fgid.qc.predicted.celltype.l1.B.mean.inv.SAIGE--FinnGen_eQTL`),
    the hit stats in `hit1_info`/`hit2_info` as `beta,p`
  - the QTL side's good-purity credible-set variants, from extract_singlecell_susie_cs.sh
  - the GWAS side's SuSiE `*.SUSIE.snp.filter.tsv`, one per trait, found through a path template
  - a GENCODE gene table: eQTL traits are Ensembl gene ids, named by the annotation the release
    was quantified on (GENCODE v32 for batch 1-5, the version results-api serves the same
    snRNAseq credible sets with), so a gene has one name in coloc and credible-set views alike

Pairs pass the standard FinnGen filters (both credible sets good purity, probmass and log10bf
above 0.9). The credible-set file carries every good-purity credible set the QC file names, the
pairs the filters drop included: that is what the colocalization pipeline's own credible-set
export held.
"""

import argparse
import sys
import warnings
from pathlib import Path

import numpy as np
import polars as pl
from scipy.special import log_ndtr

# sumstat_utils lives one directory up, which is not on the path when this is run as a script
sys.path.insert(0, str(Path(__file__).resolve().parent.parent))
from sumstat_utils import chrom_code_expr  # noqa: E402

GWAS_DATASETS = {"FinnGen-R12--GWAS": "FinnGen_R12", "FinnGen-KANTA--GWAS": "FinnGen_kanta"}
QTL_MODALITIES = {"FinnGen_eQTL": ("FinnGen_snRNAseq", "eQTL"), "FinnGen_caQTL": ("FinnGen_ATACseq", "caQTL")}

QC_COLUMNS = [
    "#dataset1", "dataset2", "data_type1", "data_type2", "trait1", "trait1_original", "trait2",
    "trait2_original", "cell_type1", "cell_type2", "cs1_id", "cs2_id", "hit1", "hit2", "hit1_beta",
    "hit1_mlog10p", "hit2_beta", "hit2_mlog10p", "chr", "region_start_min", "region_end_max",
    "PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf", "nsnps", "nsnps1", "nsnps2",
    "cs1_log10bf", "cs2_log10bf", "clpp", "clpa", "cs1_size", "cs2_size", "cs_overlap", "topInOverlap",
]
CREDSET_COLUMNS = [
    "#dataset", "data_type", "trait", "trait_original", "cell_type", "chr", "pos", "ref", "alt",
    "mlog10p", "beta", "se", "pip", "cs_id",
]
REGION_RE = r"^chr([^:]+):(-?\d+)-(\d+)$"


def _sci(digits):
    return lambda x: None if x is None else f"{x:.{digits}e}"


def _variant_id(col):
    """chr1_100_A_G -> 1:100:A:G"""
    parts = pl.col(col).str.split("_")
    return pl.concat_str(
        chrom_code_expr(parts.list.get(0)), parts.list.get(1), parts.list.get(2), parts.list.get(3), separator=":"
    )


def _hit_stats(side):
    info = pl.col(f"hit{side}_info").str.split(",")
    beta = info.list.get(0, null_on_oob=True).cast(pl.Float64, strict=False)
    p = info.list.get(1, null_on_oob=True).cast(pl.Float64, strict=False)
    # hit_info carries no se, so a p that underflowed to 0 cannot be recomputed: capped
    mlog10p = pl.when(p == 0).then(pl.lit(308.0)).otherwise(-p.log10().round(4))
    return [beta.alias(f"hit{side}_beta"), mlog10p.alias(f"hit{side}_mlog10p")]


def _qtl_side(dataset_col):
    """(display dataset, data_type, per-cell-type dataset as the SuSiE files name it, cell_type)"""
    packed = pl.col(dataset_col)
    modality = packed.str.extract(r"--([^-]+)$")
    raw = packed.str.replace(r"--[^-]+$", "")
    return [
        modality.replace_strict({k: v[0] for k, v in QTL_MODALITIES.items()}, default=None).alias("qtl_dataset"),
        modality.replace_strict({k: v[1] for k, v in QTL_MODALITIES.items()}, default=None).alias("qtl_data_type"),
        raw.alias("qtl_raw_dataset"),
        raw.str.replace(r"^.*predicted\.celltype\.", "").str.replace(r"\.(mean\.inv\.SAIGE|sum\.inv)$", "").alias("cell_type"),
    ]


def read_gene_names(path):
    return (
        pl.read_csv(path, separator="\t", infer_schema_length=0)
        .select(pl.col("gene_id").str.replace(r"\..*$", "").alias("gene_key"), pl.col("gene_name").alias("gene_name"))
        .unique(subset="gene_key")
    )


def read_qc(path):
    qc = pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=["NA"])
    gwas = set(qc["dataset1"].unique())
    if not gwas <= GWAS_DATASETS.keys():
        raise ValueError(f"unknown GWAS dataset1 {gwas - GWAS_DATASETS.keys()}")
    qc = qc.with_columns(_qtl_side("dataset2"))
    if qc["qtl_dataset"].null_count() or qc["cell_type"].str.contains("--").any():
        raise ValueError("dataset2 not a FinnGen eQTL/caQTL per-cell-type dataset")
    return qc.with_columns(
        pl.col("dataset1").replace_strict(GWAS_DATASETS).alias("#dataset1"),
        pl.concat_str("region1", "cs1", separator="_").alias("cs1_id"),
        pl.concat_str("region2", "cs2", separator="_").alias("cs2_id"),
    )


def munge_qc(qc, gene_names):
    f64 = pl.Float64
    num = lambda c: pl.col(c).cast(f64, strict=False)  # noqa: E731
    region = lambda side, i: pl.col(f"region{side}").str.extract(REGION_RE, i)  # noqa: E731
    data = (
        qc.filter((pl.col("low_purity1") == "0") & (pl.col("low_purity2") == "0"))
        .filter((num("probmass_1") > 0.9) & (num("probmass_2") > 0.9))
        .filter((num("cs1_log10bf") > 0.9) & (num("cs2_log10bf") > 0.9))
        .with_columns(
            chrom_code_expr(region(1, 1)).cast(pl.Int8).alias("chr"),
            pl.min_horizontal(
                pl.max_horizontal(region(1, 2).cast(pl.Int64), pl.lit(1)),
                pl.max_horizontal(region(2, 2).cast(pl.Int64), pl.lit(1)),
            ).alias("region_start_min"),
            pl.max_horizontal(region(1, 3).cast(pl.Int64), region(2, 3).cast(pl.Int64)).alias("region_end_max"),
            _variant_id("hit1").alias("hit1"),
            _variant_id("hit2").alias("hit2"),
            *_hit_stats(1),
            *_hit_stats(2),
            pl.col("trait2").str.extract(r"^(ENSG\d+)").alias("gene_key"),
        )
        .join(gene_names, on="gene_key", how="left")
        .with_columns(
            pl.lit("GWAS").alias("data_type1"),
            pl.col("qtl_dataset").alias("dataset2"),
            pl.col("qtl_data_type").alias("data_type2"),
            pl.col("trait1").alias("trait1_original"),
            pl.col("trait2").alias("trait2_original"),
            pl.when(pl.col("qtl_data_type") == "eQTL")
            .then(pl.coalesce("gene_name", "trait2"))
            .otherwise(pl.col("trait2"))
            .alias("trait2"),
            pl.lit(None, pl.Utf8).alias("cell_type1"),
            pl.col("cell_type").alias("cell_type2"),
            *[num(c).map_elements(_sci(3), return_dtype=pl.Utf8).alias(c)
              for c in ["PP.H0.abf", "PP.H1.abf", "PP.H2.abf", "PP.H3.abf", "PP.H4.abf", "clpp", "clpa"]],
            *[pl.when(num(c).is_infinite()).then(1000.0).otherwise(num(c).round(4)).alias(c)
              for c in ["cs1_log10bf", "cs2_log10bf"]],
        )
    )
    return data.select(QC_COLUMNS)


def _credset_rows(variants, gene_names):
    """variant rows with #dataset, data_type, trait, trait_original, cell_type, cs_id and the
    SuSiE columns chromosome position allele1 allele2 beta se p cs_specific_prob."""
    with warnings.catch_warnings():
        warnings.filterwarnings("ignore", message="divide by zero encountered")
        z_mlog10p = ((-log_ndtr(-(pl.col("beta") / pl.col("se")).abs()) - np.log(2)) / np.log(10)).round(4)
    return (
        variants.with_columns(
            pl.col("beta").cast(pl.Float64, strict=False),
            pl.col("se").cast(pl.Float64, strict=False),
            pl.col("p").cast(pl.Float64, strict=False),
            pl.col("trait").str.extract(r"^(ENSG\d+)").alias("gene_key"),
        )
        .filter(pl.col("beta").is_not_null())
        .join(gene_names, on="gene_key", how="left")
        .with_columns(
            pl.col("trait").alias("trait_original"),
            pl.when(pl.col("data_type") == "eQTL").then(pl.coalesce("gene_name", "trait")).otherwise(pl.col("trait")).alias("trait"),
            chrom_code_expr("chromosome").cast(pl.Int8).alias("chr"),
            pl.col("position").cast(pl.Int32).alias("pos"),
            pl.col("allele1").alias("ref"),
            pl.col("allele2").alias("alt"),
            pl.when(pl.col("p").is_null() | (pl.col("p") == 0))
            .then(pl.when(pl.col("se").is_null() | (pl.col("se") == 0)).then(None).otherwise(z_mlog10p))
            .otherwise(-pl.col("p").log10().round(4))
            .alias("mlog10p"),
            pl.col("beta").map_elements(_sci(3), return_dtype=pl.Utf8),
            pl.col("se").map_elements(_sci(3), return_dtype=pl.Utf8),
            pl.col("cs_specific_prob").cast(pl.Float64).round(4).alias("pip"),
        )
        .select(CREDSET_COLUMNS)
    )


def munge_credsets(qc, qtl_cs_path, gwas_template, gene_names):
    qtl_sides = (
        qc.filter(pl.col("low_purity2") == "0")
        .select(
            pl.col("qtl_dataset").alias("#dataset"),
            pl.col("qtl_data_type").alias("data_type"),
            pl.col("qtl_raw_dataset").alias("dataset"),
            pl.col("trait2").alias("trait"),
            "cell_type",
            "cs2",
            "cs2_id",
        )
        .unique()
    )
    # a credible set is named by its fine-mapping region; one (dataset, trait, cs) in two regions
    # would put the same variants under two cs_ids
    clash = qtl_sides.group_by("dataset", "trait", "cs2").len().filter(pl.col("len") > 1)
    if clash.height:
        raise ValueError(f"{clash.height} QTL credible sets named by more than one region")
    qtl_variants = pl.read_csv(qtl_cs_path, separator="\t", infer_schema_length=0)
    qtl = qtl_sides.join(
        qtl_variants, left_on=["dataset", "trait", "cs2"], right_on=["dataset", "trait", "cs"], how="inner"
    ).rename({"cs2_id": "cs_id"})
    # the Kanta caQTL release names a few chr1 peak credible sets that its own SuSiE output lacks;
    # their pairs were never served, so they are dropped like a GWAS trait without fine-mapping
    lost = qtl_sides.join(qtl, on=["dataset", "trait", "cs2"], how="anti")
    if lost.height:
        print(f"{lost.height} of {qtl_sides.height} QTL credible sets have no SuSiE variants, their pairs left out: "
              + " ".join(sorted(f"{d}/{t}/{c}" for d, t, c in lost.select("dataset", "trait", "cs2").iter_rows())),
              file=sys.stderr)
        qc = qc.join(
            lost.select(pl.col("dataset").alias("qtl_raw_dataset"), pl.col("trait").alias("trait2"), "cs2"),
            on=["qtl_raw_dataset", "trait2", "cs2"], how="anti",
        )

    gwas_sides = (
        qc.filter(pl.col("low_purity1") == "0")
        .select("#dataset1", pl.col("trait1").alias("trait"), "region1", "cs1", "cs1_id")
        .unique()
    )
    frames, missing = [], []
    for trait in sorted(gwas_sides["trait"].unique()):
        path = Path(gwas_template.format(trait=trait))
        if not path.exists():
            missing.append(trait)
            continue
        frames.append(
            pl.read_csv(path, separator="\t", infer_schema_length=0, null_values=["NA"])
            .select("trait", "region", "cs", "chromosome", "position", "allele1", "allele2", "beta", "se", "p",
                    "cs_specific_prob")
        )
    gwas_variants = pl.concat(frames)
    gwas = gwas_sides.join(
        gwas_variants, left_on=["trait", "region1", "cs1"], right_on=["trait", "region", "cs"], how="inner"
    ).with_columns(
        pl.col("#dataset1").alias("#dataset"),
        pl.lit("GWAS").alias("data_type"),
        pl.lit(None, pl.Utf8).alias("cell_type"),
    ).rename({"cs1_id": "cs_id"})
    expected = gwas_sides.filter(~pl.col("trait").is_in(missing))
    found = gwas.select("trait", "region1", "cs1").unique().height
    if found != expected.height:
        raise ValueError(f"{expected.height - found} of {expected.height} GWAS credible sets have no SuSiE variants")
    if missing:
        print(f"no SuSiE file for {len(missing)} GWAS traits, their credible sets left out: {' '.join(missing)}",
              file=sys.stderr)
    # a pair whose GWAS credible set has no variants could not be looked up by variant
    qc = qc.filter(~pl.col("trait1").is_in(missing))
    return pl.concat([_credset_rows(qtl, gene_names), _credset_rows(gwas, gene_names)]), qc


def main(argv=None):
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    ap.add_argument("--qc", required=True, help="release colocQC.tsv.gz")
    ap.add_argument("--qtl-cs", required=True, help="extract_singlecell_susie_cs.sh output for the QC's modality")
    ap.add_argument("--gwas-susie", required=True, help="path template with {trait}, e.g. gwas/{trait}.SUSIE.snp.filter.tsv")
    ap.add_argument("--gene-table", required=True, help="gencode.vNN.annotation.genes.tsv")
    ap.add_argument("--out-qc", required=True)
    ap.add_argument("--out-credsets", required=True)
    args = ap.parse_args(argv)

    gene_names = read_gene_names(args.gene_table)
    qc = read_qc(args.qc)
    credsets, qc = munge_credsets(qc, args.qtl_cs, args.gwas_susie, gene_names)
    munge_qc(qc, gene_names).write_csv(args.out_qc, separator="\t", null_value="NA")
    credsets.write_csv(args.out_credsets, separator="\t", null_value="NA")


if __name__ == "__main__":
    main()
