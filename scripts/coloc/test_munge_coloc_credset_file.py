"""Tests for munge_coloc_credset_file.py: which traits become gene names."""

import gzip

import polars as pl

from munge_coloc_credset_file import main


def _gene_table(tmp_path):
    """GENCODE v32-style table: the snRNAseq genes are named from it, under names that differ
    from the eQTL Catalogue's so the test can tell which annotation named them"""
    path = tmp_path / "gencode.genes.tsv"
    pl.DataFrame(
        {"gene_id": ["ENSG03.9"], "chrom": ["1"], "gene_start": ["1"], "gene_end": ["2"], "gene_strand": ["+"],
         "gene_name": ["NADK_v32"], "gene_type": ["protein_coding"]}
    ).write_csv(path, separator="\t")
    return path


def _munged(tmp_path, rows):
    """Munge one credible set variant per (dataset, tissue, quant, trait)."""
    (tmp_path / "metadata").mkdir()
    phenotypes = pl.DataFrame(
        {
            "phenotype_id": ["ENSG01", "ENSG02.grp_1.contained.ENST0002", "seq.1.2"],
            "gene_id": ["ENSG01", "ENSG02", "ENSG03"],
            "gene_name": ["IL23R", "PARK7", "NADK"],
            "chromosome": ["1", "1", "1"],
        }
    )
    with gzip.open(tmp_path / "metadata" / "all_phenotype_metadata.tsv.gz", "wb") as f:
        phenotypes.write_csv(f, separator="\t")
    meta = tmp_path / "dataset_metadata.tsv"
    pl.DataFrame(
        {
            "study_label": ["GTEx", "Sun_2018"],
            "sample_group": ["liver", "plasma"],
            "quant_method": ["ge", "aptamer"],
            "dataset_id": ["QTD1", "QTD2"],
            "tissue_label": ["liver", "plasma"],
            "condition_label": ["naive", "naive"],
        }
    ).write_csv(meta, separator="\t")
    n = len(rows)
    raw = tmp_path / "in.tsv"
    pl.DataFrame(
        {
            "trait": [r[3] for r in rows],
            "region": ["chr1:1-2"] * n,
            "rsid": ["chr1_100_A_G"] * n,
            "cs": [1] * n,
            "low_purity": ["0"] * n,
            "p": [1e-9] * n,
            "beta": [0.1] * n,
            "se": [0.01] * n,
            "mlogp": [9.0] * n,
            "cs_specific_prob": [0.5] * n,
            "dataset": [r[0] for r in rows],
            "tissue": [r[1] for r in rows],
            "quant": [r[2] for r in rows],
        }
    ).write_csv(raw, separator="\t", null_value="NA")
    out = tmp_path / "out.tsv"
    main(str(raw), str(meta), str(out), str(_gene_table(tmp_path)))
    df = pl.read_csv(out, separator="\t", null_values=["NA"])
    return sorted(zip(df["#dataset"], df["trait"], df["trait_original"]))


def test_expression_traits_become_gene_names_and_keep_the_raw_original(tmp_path):
    assert _munged(
        tmp_path,
        [
            ("GTEx", "liver", "ge", "ENSG01"),  # catalogue: quant suffix on the original
            ("FIN-SingleCell-b1", "NA", "ge", "ENSG03.5"),  # named from the gene table, version ignored
            ("FinnLiver", "NA", "txrev", "ENSG02.grp_1.contained.ENST0002"),
            ("FinnLiver", "NA", "leafcutter", "ENSG02:s:1"),  # gene-id prefix
        ],
    ) == [
        ("FinnGen_snRNAseq", "NADK_v32", "ENSG03.5"),
        ("FinnLiver", "PARK7", "ENSG02.grp_1.contained.ENST0002|txrev"),
        ("FinnLiver", "PARK7", "ENSG02:s:1|leafcutter"),
        ("QTD1", "IL23R", "ENSG01|ge"),
    ]


def test_unknown_gene_id_keeps_the_raw_trait(tmp_path):
    assert _munged(tmp_path, [("FIN-SingleCell-b1", "NA", "ge", "ENSG99")]) == [
        ("FinnGen_snRNAseq", "ENSG99", "ENSG99")
    ]


def test_catalogue_protein_is_named_and_other_traits_are_left_alone(tmp_path):
    # the FinnGen protein trait equals a catalogue aptamer phenotype id and must not be renamed
    assert _munged(
        tmp_path,
        [("Sun_2018", "plasma", "aptamer", "seq.1.2"), ("FIN-R12-Somascan", "NA", "aptamer", "seq.1.2")],
    ) == [("FinnGen_SomaScan", "seq.1.2", "seq.1.2"), ("QTD2", "NADK", "seq.1.2|aptamer")]
