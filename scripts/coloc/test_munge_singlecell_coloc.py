"""Tests for munge_singlecell_coloc.py on a release-shaped colocQC file."""

import polars as pl
import pytest

from munge_singlecell_coloc import CREDSET_COLUMNS, QC_COLUMNS, main

EQTL_B = "integrated_gex_batch1_5.fgid.qc.predicted.celltype.l1.B.mean.inv.SAIGE"
CAQTL_NK = "integrated_atac_batch1_5.fgid.predicted.celltype.l2.NK.sum.inv"


def _pair(trait1, dataset2, trait2, cs2="1", probmass_2="1", low_purity2="0", hit2_info="-0.5,1e-20"):
    return {
        "dataset1": "FinnGen-R12--GWAS", "dataset2": dataset2, "trait1": trait1, "trait2": trait2,
        "region1": "chr7:1000-3000000", "region2": "chr7:500-2000500", "cs1": "1", "cs2": cs2, "nsnps": "10",
        "hit1": "chr7_1500_A_G", "hit2": "chrX_1600_C_T", "PP.H0.abf": "0.001", "PP.H1.abf": "0.002",
        "PP.H2.abf": "0.003", "PP.H3.abf": "0.004", "PP.H4.abf": "0.99", "low_purity1": "0",
        "low_purity2": low_purity2, "nsnps1": "100", "nsnps2": "10", "cs1_log10bf": "Inf", "cs2_log10bf": "3.14159",
        "clpp": "0.5", "clpa": "NA", "cs1_size": "2", "cs2_size": "3", "cs_overlap": "1", "topInOverlap": "1,1",
        "probmass_1": "1", "probmass_2": probmass_2, "hit1_info": "0.1,0", "hit2_info": hit2_info,
        "colocRes": "x.sum.tsv.gz",
    }


def _qtl_variant(dataset, trait, cs, pos):
    return {"dataset": dataset, "trait": trait, "chromosome": "chr7", "position": str(pos), "allele1": "A",
            "allele2": "G", "beta": "0.25", "se": "0.05", "p": "1e-6", "cs": cs, "cs_specific_prob": "0.123456",
            "low_purity": "0"}


@pytest.fixture
def run(tmp_path):
    def _run(pairs, qtl_variants, gwas_traits=("T1D",)):
        qc = tmp_path / "qc.tsv"
        pl.DataFrame(pairs).write_csv(qc, separator="\t")
        qtl = tmp_path / "qtl.tsv"
        pl.DataFrame(qtl_variants).write_csv(qtl, separator="\t")
        genes = tmp_path / "genes.tsv"
        pl.DataFrame({"gene_id": ["ENSG00000106105.13"], "chrom": ["7"], "gene_start": ["1"], "gene_end": ["2"],
                      "gene_strand": ["+"], "gene_name": ["GARS"], "gene_type": ["protein_coding"]}).write_csv(genes, separator="\t")
        (tmp_path / "gwas").mkdir(exist_ok=True)
        for t in gwas_traits:
            pl.DataFrame({"trait": [t, t], "region": ["chr7:1000-3000000"] * 2, "v": ["7:1500:A:G", "7:1600:C:T"],
                          "cs": ["1", "-1"], "cs_specific_prob": ["0.99", "NA"], "chromosome": ["chr7"] * 2,
                          "position": ["1500", "1600"], "allele1": ["A", "C"], "allele2": ["G", "T"], "maf": ["0.1"] * 2,
                          "beta": ["0.1", "0.2"], "p": ["0", "0.5"], "se": ["0.01", "0.1"]}).write_csv(
                tmp_path / "gwas" / f"{t}.tsv", separator="\t")
        out_qc, out_cs = tmp_path / "out_qc.tsv", tmp_path / "out_cs.tsv"
        main(["--qc", str(qc), "--qtl-cs", str(qtl), "--gwas-susie", str(tmp_path / "gwas" / "{trait}.tsv"),
              "--gene-table", str(genes), "--out-qc", str(out_qc), "--out-credsets", str(out_cs)])
        read = lambda p: pl.read_csv(p, separator="\t", infer_schema_length=0, null_values=["NA"])  # noqa: E731
        return read(out_qc), read(out_cs)
    return _run


def test_qc_schema_names_and_formats(run):
    qc, _ = run(
        [_pair("T1D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000106105"),
         _pair("T1D", f"{CAQTL_NK}--FinnGen_caQTL", "chr7-1400-1900")],
        [_qtl_variant(EQTL_B, "ENSG00000106105", "1", 1550), _qtl_variant(CAQTL_NK, "chr7-1400-1900", "1", 1560)],
    )
    assert qc.columns == QC_COLUMNS
    eqtl, caqtl = qc.sort("data_type2", descending=True).rows(named=True)
    assert (eqtl["#dataset1"], eqtl["dataset2"], eqtl["data_type2"], eqtl["cell_type2"]) == (
        "FinnGen_R12", "FinnGen_snRNAseq", "eQTL", "l1.B")
    assert (eqtl["trait2"], eqtl["trait2_original"]) == ("GARS", "ENSG00000106105")
    assert (caqtl["dataset2"], caqtl["cell_type2"], caqtl["trait2"]) == ("FinnGen_ATACseq", "l2.NK", "chr7-1400-1900")
    assert (eqtl["hit1"], eqtl["hit2"], eqtl["hit1_mlog10p"], eqtl["hit2_mlog10p"]) == ("7:1500:A:G", "23:1600:C:T", "308.0", "20.0")
    assert (eqtl["chr"], eqtl["region_start_min"], eqtl["region_end_max"]) == ("7", "500", "3000000")
    assert (eqtl["PP.H4.abf"], eqtl["cs1_log10bf"], eqtl["cs2_log10bf"], eqtl["clpa"]) == ("9.900e-01", "1000.0", "3.1416", None)


def test_filtered_pair_dropped_but_its_credible_sets_kept(run):
    qc, cs = run(
        [_pair("T1D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000106105"),
         _pair("T1D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000000009", cs2="2", probmass_2="0.5"),
         _pair("T1D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000000010", low_purity2="1")],
        [_qtl_variant(EQTL_B, "ENSG00000106105", "1", 1550), _qtl_variant(EQTL_B, "ENSG00000000009", "2", 1551)],
    )
    assert qc["trait2_original"].to_list() == ["ENSG00000106105"]
    assert cs.columns == CREDSET_COLUMNS
    assert sorted(cs.filter(pl.col("data_type") == "eQTL")["trait_original"]) == ["ENSG00000000009", "ENSG00000106105"]
    qtl = cs.filter(pl.col("trait_original") == "ENSG00000106105").row(0, named=True)
    assert (qtl["trait"], qtl["cell_type"], qtl["cs_id"], qtl["beta"], qtl["mlog10p"], qtl["pip"]) == (
        "GARS", "l1.B", "chr7:500-2000500_1", "2.500e-01", "6.0", "0.1235")
    gwas = cs.filter(pl.col("data_type") == "GWAS").rows(named=True)
    assert len(gwas) == 1 and gwas[0]["#dataset"] == "FinnGen_R12" and gwas[0]["cell_type"] is None
    # p underflowed to 0: recomputed from beta/se, two-sided for z = 10
    assert float(gwas[0]["mlog10p"]) == pytest.approx(22.817, abs=1e-3)


def test_qtl_credible_set_without_susie_variants_left_out_with_its_pairs(run):
    qc, cs = run(
        [_pair("T1D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000106105"),
         _pair("T2D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000106105", cs2="2")],
        [_qtl_variant(EQTL_B, "ENSG00000106105", "1", 1550)],
        gwas_traits=("T1D", "T2D"),
    )
    assert qc["trait1"].to_list() == ["T1D"]
    assert cs["cs_id"].unique().sort().to_list() == ["chr7:1000-3000000_1", "chr7:500-2000500_1"]
    # T2D's credible set was named only by the dropped pair
    assert cs.filter(pl.col("data_type") == "GWAS")["trait"].to_list() == ["T1D"]


def test_gwas_trait_without_susie_file_left_out_of_both(run):
    qc, cs = run(
        [_pair("T1D", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000106105"),
         _pair("K11_GINGIVA", f"{EQTL_B}--FinnGen_eQTL", "ENSG00000106105")],
        [_qtl_variant(EQTL_B, "ENSG00000106105", "1", 1550)],
    )
    assert qc["trait1"].to_list() == ["T1D"]
    assert cs.filter(pl.col("data_type") == "GWAS")["trait"].to_list() == ["T1D"]
