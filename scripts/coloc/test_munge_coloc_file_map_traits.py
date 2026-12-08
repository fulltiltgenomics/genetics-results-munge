"""Tests for munge_coloc_file_map_traits.py: which side-2 traits become gene names."""

import gzip

import polars as pl

from munge_coloc_file_map_traits import main


def _write_inputs(tmp_path, sides2):
    """An intermediate with one pair per (dataset2, data_type2, trait2), and the metadata."""
    (tmp_path / "metadata").mkdir()
    phenotypes = pl.DataFrame(
        {
            "phenotype_id": ["ENSG01", "ENST0001", "ENSG02.grp_1.contained.ENST0002", "seq.1.2"],
            "gene_id": ["ENSG01", "ENSG01", "ENSG02", "ENSG03"],
            "gene_name": ["IL23R", "IL23R", "PARK7", "NADK"],
            "chromosome": ["1", "1", "1", "1"],
        }
    )
    with gzip.open(tmp_path / "metadata" / "all_phenotype_metadata.tsv.gz", "wb") as f:
        phenotypes.write_csv(f, separator="\t")
    meta = tmp_path / "dataset_metadata.tsv"
    pl.DataFrame({"dataset_id": ["QTD1"], "quant_method": ["ge"]}).write_csv(meta, separator="\t")
    intermediate = tmp_path / "in.tsv"
    pl.DataFrame(
        {
            "#dataset1": ["FinnGen_R14"] * len(sides2),
            "dataset2": [s[0] for s in sides2],
            "data_type1": ["GWAS"] * len(sides2),
            "data_type2": [s[1] for s in sides2],
            "trait1": ["T1D"] * len(sides2),
            "trait2": [s[2] for s in sides2],
            "cell_type1": [None] * len(sides2),
            "cell_type2": ["x"] * len(sides2),
            "cs1_id": ["chr1:1-2_1"] * len(sides2),
        }
    ).write_csv(intermediate, separator="\t", null_value="NA")
    return intermediate, meta


def _gene_table(tmp_path):
    """GENCODE v32-style table: the snRNAseq genes are named from it, under names that differ
    from the eQTL Catalogue's so the test can tell which annotation named them"""
    path = tmp_path / "gencode.genes.tsv"
    pl.DataFrame(
        {"gene_id": ["ENSG03.9"], "chrom": ["1"], "gene_start": ["1"], "gene_end": ["2"], "gene_strand": ["+"],
         "gene_name": ["NADK_v32"], "gene_type": ["protein_coding"]}
    ).write_csv(path, separator="\t")
    return path


def _mapped(tmp_path, *sides2):
    intermediate, meta = _write_inputs(tmp_path, sides2)
    out = tmp_path / "out.tsv"
    main(str(intermediate), str(meta), str(out), str(_gene_table(tmp_path)))
    df = pl.read_csv(out, separator="\t", null_values=["NA"])
    return list(zip(df["trait2"], df["trait2_original"]))


def test_catalogue_trait_is_mapped_and_gets_the_quant_suffix(tmp_path):
    assert _mapped(tmp_path, ("QTD1", "eQTL", "ENSG01")) == [("IL23R", "ENSG01|ge")]


def test_non_catalogue_expression_traits_are_mapped_and_keep_the_raw_original(tmp_path):
    assert _mapped(
        tmp_path,
        ("FinnGen_snRNAseq", "eQTL", "ENSG03.5"),  # named from the gene table, version ignored
        ("FinnGen_snRNAseq", "eQTL", "ENSG01"),  # not in the gene table: the catalogue does not name it
        ("FinnLiver", "eQTL", "ENSG03"),  # FinnLiver is named by the catalogue, not the gene table
        ("FinnLiver", "eQTL", "ENST0001"),  # transcript id
        ("FinnLiver", "eQTL", "ENSG02.grp_1.contained.ENST0002"),  # txrev id
        ("FinnLiver", "sQTL", "ENSG02:s:1"),  # gene-id prefix
    ) == [
        ("NADK_v32", "ENSG03.5"),
        ("ENSG01", "ENSG01"),
        ("NADK", "ENSG03"),
        ("IL23R", "ENST0001"),
        ("PARK7", "ENSG02.grp_1.contained.ENST0002"),
        ("PARK7", "ENSG02:s:1"),
    ]


def test_unknown_gene_id_keeps_the_raw_trait(tmp_path):
    assert _mapped(tmp_path, ("FinnGen_snRNAseq", "eQTL", "ENSG99")) == [("ENSG99", "ENSG99")]


def test_other_non_catalogue_traits_are_left_alone(tmp_path):
    # the protein trait equals a catalogue aptamer phenotype id and must not be renamed
    assert _mapped(
        tmp_path,
        ("FinnGen_SomaScan", "pQTL", "seq.1.2"),
        ("FinnGen_kanta", "GWAS", "ENSG01"),
    ) == [("seq.1.2", "seq.1.2"), ("ENSG01", "ENSG01")]
