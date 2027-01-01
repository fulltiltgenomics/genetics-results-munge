# genetics-results-munge

This repository contains a WDL pipeline and scripts to harmonize and process human genetics GWAS and QTL results into a unified TSV format. The output files can be used directly or via APIs (see [genetics-results-api](https://github.com/fulltiltgenomics/genetics-results-api)).

Fine-mapping results from FinnGen, Open Targets and eQTL Catalogue are processed into credible set files. The repository also holds the munging of the other result types served alongside them: colocalization results, gene burden and exome variant results, external GWAS summary statistics and the pseudo credible sets derived from them, allele-specific methylation QTLs, rare-CNV dosage sensitivity, curated gene-disease associations, gnomAD gene constraint, and open chromatin, variant effect and MPRA datasets (see [other datasets](#other-datasets)).

## Table of Contents

- [Docker image](#docker-image)
- [WDL pipeline](#wdl-pipeline)
- [scripts](#scripts)
  - [Open Targets](#open-targets)
  - [Open Targets QTL](#open-targets-qtl)
  - [eQTL Catalogue](#eqtl-catalogue)
  - [PGC schizophrenia fine-mapping](#pgc-schizophrenia-fine-mapping)
  - [NMR metabolic trait fine-mapping](#nmr-metabolic-trait-fine-mapping)
  - [caQTL gene-indexed credible sets](#caqtl-gene-indexed-credible-sets)
  - [gene-indexed peak-to-gene table](#gene-indexed-peak-to-gene-table)
  - [other datasets](#other-datasets)
  - [per-trait burden files](#per-trait-burden-files)
- [outputs](#outputs)
  - [pseudo credible sets](#pseudo-credible-sets)
- [variant annotation](#variant-annotation)
- [CELLxGENE cell-type expression release](#cellxgene-cell-type-expression-release)
- [ENCODE regulatory hub release](#encode-regulatory-hub-release)

## Docker image

To run the WDL pipeline or scripts, first clone this repository and create a Docker image `genetics-results-munge`:

```
git clone https://github.com/fulltiltgenomics/genetics-results-munge
cd genetics-results-munge
docker build --network host -t genetics-results-munge .
```

## WDL pipeline

The [WDL](https://github.com/openwdl/wdl) munging pipeline [wdl/munge_finngen_finemapping_results.wdl](wdl/munge_finngen_finemapping_results.wdl) is used to process SuSiE fine-mapping results from the [FinnGen fine-mapping pipeline](https://github.com/FINNGEN/finemapping-pipeline). See [FinnGen documentation](https://docs.finngen.fi/finngen-data-specifics/green-library-data-aggregate-data/core-analysis-results-files/finemapping-results-format) for details on fine-mapping results format. The munging pipeline is run per resource: e.g. FinnGen core GWAS and lab value GWAS are processed in separate runs of the pipeline. JSON inputs to the pipeline (FinnGen core GWAS, Kanta lab value GWAS, drug purchase GWAS, Olink and SomaScan pQTLs, UKB-PPP pQTLs, snRNA-seq eQTLs, ATAC-seq caQTLs) are included in [wdl/](/wdl).

[Cromwell](https://cromwell.readthedocs.io/en/latest/) can be used to run the WDL pipeline.

Running the pipeline with the provided JSON inputs requires FinnGen green data and cloud access. However you can run the pipeline on publicly available data locally. 

First make sure you have Java 17+ installed and get Cromwell jar:

```
curl -LO https://github.com/broadinstitute/cromwell/releases/download/90/cromwell-90.jar
```

Download publicly available FinnGen R12 credible sets to `data/`:

```
mkdir -p data
gcloud storage cp gs://finngen-public-data-r12/finemap/summary/finngen_R12_*.SUSIE.snp.filter.tsv data/
gcloud storage cp gs://finngen-public-data-r12/finemap/summary/finngen_R12_*.SUSIE.cred.summary.tsv data/
```

Run the WDL pipeline (the input JSON points to the Docker image you created above, and the metadata file in the input JSON assumes you downloaded the files as above):

```
java -jar cromwell-90.jar run \
wdl/munge_finngen_finemapping_results.wdl \
-i wdl/munge_finngen_finemapping_results.local.json
```

Output files are written under `cromwell-executions/munge_finngen_finemapping_results`.

## scripts

There are scripts to munge data from Open Targets and eQTL Catalogue to the same format as the WDL pipeline does. These scripts are separate because of differences in the input data.

To run the scripts, make sure you have git, Docker and Google Cloud SDK installed, and a [Docker image created](#docker-image).

The single-cell expression pipeline in `scripts/cellxgene/` (planner, worker, roll-up, publisher, driver) is separate from these and is described under [CELLxGENE cell-type expression release](#cellxgene-cell-type-expression-release).

### Open Targets

Get the credible set and study parquet files of an Open Targets release into their own subdirectories of the data directory. They are on the EBI FTP site and in a requester pays bucket (see the [Open Targets website](https://platform.opentargets.org/downloads/credible_set/access) for other download options):

```
mkdir -p data/credible_set data/study_metadata
base=https://ftp.ebi.ac.uk/pub/databases/opentargets/platform/26.09/output
for pair in credible_set:credible_set study:study_metadata; do
    src=${pair%%:*}; dst=${pair##*:}
    curl -s $base/$src/ | grep -oE 'href="[^"]+\.parquet"' | cut -d'"' -f2 \
    | sed "s#^#$base/$src/#" | xargs -P 4 -n 1 wget -q -c -P data/$dst
done

# or, replacing [your_google_project_name] with your project name
BILLING_PROJECT=[your_google_project_name]
gcloud storage --billing-project $BILLING_PROJECT cp gs://open-targets-data-releases/26.09/output/credible_set/*.parquet data/credible_set/
gcloud storage --billing-project $BILLING_PROJECT cp gs://open-targets-data-releases/26.09/output/study/*.parquet data/study_metadata/
```

Run the Docker container you built, mounting the current directory (genetics-results-munge, root of this repository) in it:

```
docker run -v $(pwd):/munge -it genetics-results-munge /bin/bash
```

Inside the container, run the script:

```
cd /munge

scripts/create_open_targets_files.sh \
Open_Targets_26.09 \
data
```

Output files are written under `data`. Only non-FinnGen GWAS traits fine-mapped with SuSiE are included in the output files. `aaf`, `most_severe` and `gene_most_severe` are `NA` at this point: the release has no allele frequency, and consequence is stamped onto the munged files afterwards by `scripts/annotate_resource.sh`, which also regenerates the credible set stats that depend on it. The per-study files are named by study accession (`<accession>.SUSIE.munged.tsv`), which is the `trait_original` column.

### Open Targets QTL

`scripts/create_open_targets_qtl_files.sh` munges the QTL credible sets of the same release into files of their own, kept apart from the GWAS ones: the GTEx v10 (eQTL, transcript usage and sQTL) and IBDverse (single-cell eQTL) projects. The release's other QTL projects are eQTL Catalogue studies, which come from eQTL Catalogue itself (see below). The projects are listed in `PROJECTS` in `scripts/create_open_targets_qtl_files.py`.

It reads the same `credible_set` and `study_metadata` directories as the GWAS script, the GTEx tissue labels from [metadata/eqtl_catalogue_studies.tsv](metadata/eqtl_catalogue_studies.tsv), and eQTL Catalogue's Ensembl 105 gene metadata for gene names, which it downloads into the data directory when missing:

```
scripts/create_open_targets_qtl_files.sh \
Open_Targets_QTL_26.09 \
data
```

A study of the release is one molecular trait in one tissue, so the per-study files are instead split per project, tissue or cell type and quantification method, e.g. `GTEx_v10_lung_ge.SUSIE.munged.tsv` or `IBDverse_CD4+_CRM_ge.SUSIE.munged.tsv` under `data/opentargets_qtl_per_study/`. Unlike eQTL Catalogue it writes no credible set stats: nothing reads them for this dataset, and per gene they come to more than a million files. The merged file is `data/Open_Targets_QTL_26.09_credible_sets.tsv.gz`. The columns are filled as for eQTL Catalogue (see [outputs](#outputs)). The script appends to the per-study files, so it refuses to run over a directory that already has them. As for the GWAS files, `aaf`, `most_severe` and `gene_most_severe` are `NA` until `scripts/annotate_resource.sh` stamps them.

### eQTL Catalogue

Get eQTL Catalogue data and trait metadata, and the publicly available FinnGen variant annotations, which `aaf` is read from:

```
scripts/download_eqtl_catalogue_data_and_trait_metadata.sh
gcloud storage cp gs://finngen-public-data-r12/annotations/finnge_R12_annotated_variants_v1.gz data/
```

The datasets to munge are listed in [metadata/eqtl_catalogue_files.tsv](metadata/eqtl_catalogue_files.tsv) (headerless: dataset id, path to its credible set file), and their study, tissue and quantification metadata is read from [metadata/eqtl_catalogue_studies.tsv](metadata/eqtl_catalogue_studies.tsv). The committed file list is the R8 pilot (82 datasets, credible sets as parquet) with the paths of the machine it was run on, so edit them to point to where you downloaded the files. `download_eqtl_catalogue_data_and_trait_metadata.sh` fetches the R7 credible sets from the EBI FTP site (`.tsv.gz`, also accepted) and the phenotype metadata files that the gene name mapping needs.

Run the Docker container you built above, mounting the current directory in it:

```
docker run -v $(pwd):/munge -it genetics-results-munge /bin/bash
```

Inside the container, cut the annotation down to the two columns the script reads, `#variant` and `AF`, and run the script. The field numbers differ between FinnGen releases, so look them up first:

```
cd /munge

zcat data/finnge_R12_annotated_variants_v1.gz | head -1 | tr '\t' '\n' \
| grep -n -x -E '#variant|AF'

# for R12 those are fields 1 and 291
zcat data/finnge_R12_annotated_variants_v1.gz | cut -f1,291 | bgzip \
> data/finnge_R12_annotated_variants_v1.small.gz

scripts/create_eqtl_catalogue_files.sh \
eQTL_Catalogue_R8 \
data \
data/finnge_R12_annotated_variants_v1.small.gz
```

`most_severe` and `gene_most_severe` are `NA` in the output: consequence is stamped onto the munged files afterwards by `scripts/annotate_resource.sh`.

### PGC schizophrenia fine-mapping

`munge_pgc_scz_finemap.{py,sh}` converts the published FINEMAP 95 % credible sets of
[Trubetskoy et al. 2022](https://www.nature.com/articles/s41586-022-04434-5) (supplementary table
ST11a) into the credible set format. These are genuine fine-mapping results and are served
alongside the PGC schizophrenia [pseudo credible sets](#pseudo-credible-sets) under the same
resource, as dataset `PGC_SCZ_2022`.

ST11a is on GRCh37 and has no ref/alt alleles, so the GRCh38 locus, alleles and allele frequency
come from the munged wave 3 summary statistics matched on rsid, with the FinnGen variant annotation
locating the rsids those do not carry:

```
scripts/munge_pgc_scz_finemap.sh \
ST11a_95_perc_Credible_Sets.tsv \
data/daner_PGC_SCZ_w3_90_0418b.munged.tsv.gz \
data/R14_annotated_variants_v0.small.gz \
data/pgc_scz_finemap
```

The output has `NA` in `cs_min_r2` throughout and in `aaf` on chromosome X, `most_severe` and
`gene_most_severe` are `NA` until `scripts/annotate_resource.sh` stamps them, and its credible sets
can hold several independent signals because FINEMAP was run with more than one causal variant
allowed per locus. See [docs/pgc-scz-finemapping.md](docs/pgc-scz-finemapping.md) for the full
column mapping, the caveats and what is dropped.

### NMR metabolic trait fine-mapping

`munge_nmr_meta.{py,sh}` converts the published SuSiE credible sets of the EstBB-UKBB
Nightingale NMR metabolic trait meta-analysis
([Tambets et al. 2026](https://www.nature.com/articles/s41586-026-10532-5), 249 traits) into the
credible set format, as dataset `nmr_ukbb_est`. The fine-mapping file carries only a signed z
(of the reference allele) and the MAF, so `beta`, `se` and `mlog10p` come from the companion
lead-variant file where it has them and are derived elsewhere:

```
scripts/munge_nmr_meta.sh \
UKBB_EUR_fine_mapping_with_meta_EUR_lead_variants.parquet \
EUR_all_lead_variants.tsv.gz \
data/R14_annotated_variants_v0.small.gz \
data/nmr_meta
```

`nmr_meta_phenotypes.py` writes the phenotype metadata JSON from the same parquet. `cs_min_r2`
is `NA` throughout, and `most_severe` and `gene_most_severe` are `NA` until
`scripts/annotate_resource.sh` stamps them. See
[docs/nmr-metabolic-trait-finemapping.md](docs/nmr-metabolic-trait-finemapping.md) for the
column mapping, the allele orientation and the derivation.

### caQTL gene-indexed credible sets

The API's `/credible_sets_by_qtl_gene/{gene}` endpoint reads a gene-indexed copy of a QTL credible set file (`*.qtl.tsv.gz`) that carries the trait's gene coordinates in `trait_chr`/`trait_start`/`trait_end`. For eQTL/pQTL the trait is itself a gene (`create_gene_indexed_qtl_file.py`), but the FinnGen caQTL trait is a chromatin peak, so the gene link comes from the Open4Gene peak-to-gene table: each credible set row is joined to the genes its peak is linked to **in the same cell type** and emitted once per linked gene, with `trait` set to the linked gene symbol and `trait_original` keeping the peak id.

Run inside the Docker container built above (needs ~15 GB free disk in the data dir):

```
docker run -v $(pwd):/munge -it genetics-results-munge /bin/bash

cd /munge
scripts/create_caqtl_gene_indexed_qtl_file.sh data/caqtl
```

Inputs (credible sets, Open4Gene results, GENCODE v32 gene coordinates) are downloaded from GCS if not already in the data dir. Gene coordinates MUST come from the GENCODE version configured for the dataset in the API (`gencode_version: 32` for `finngen_caqtl`), because the API filters returned rows by an exact match on the trait start/end positions. Add `--stage` to upload the result and its tabix index to both profile buckets.

### gene-indexed peak-to-gene table

The Open4Gene peak-to-gene table is tabix-indexed on peak coordinates, which serves the API's `/peak_to_genes/{peak_id}` endpoint but has no inverse. This script writes a second copy with the linked gene's locus appended as three trailing columns and sorted on them, which backs `/gene_to_peaks/{gene}`:

```
docker run -v $(pwd):/munge -it genetics-results-munge /bin/bash

cd /munge
scripts/create_gene_indexed_peak_gene_file.sh data/atacseq
```

The appended columns exist only for the index — the API drops them and re-derives gene coordinates from the GENCODE version the request asks for, so both endpoints return the same columns. Add `--stage` to upload to both profile buckets.

### other datasets

Credible sets are not the only result type munged here. The scripts below write their own schemas, not the credible set columns described in [outputs](#outputs), and each one documents its source files, format assumptions and command line flags in its header comment:

- colocalization (`scripts/coloc/`): FinnGen colocalization credible set and QC files. [scripts/coloc/R14_UPDATE.md](scripts/coloc/R14_UPDATE.md) is the runbook, including where the eQTL Catalogue metadata for trait gene name mapping comes from. The FinnGen R12 and Kanta single-cell colocalizations (`FinnGen-{R12,KANTA}.{eQTL,caQTL}.*`) have a layout of their own: `munge_singlecell_coloc.sh` munges them from the KCO multiome release, rebuilding their credible-set files from the SuSiE output that `extract_singlecell_susie_cs.sh` extracts (see the runbook). `create_gene_indexed_coloc_file.sh <munged_coloc.tsv.gz> <gencode.genes.tsv> [trait_gene_map.tsv]` writes the gene-indexed copy (`*.gene.tsv.gz`) behind the API's `/colocalization_by_gene/{gene}`: the pairs with an eQTL, pQTL or sQTL side, once per such side, with that QTL's gene coordinates appended and indexed on them, so one read at a gene returns its cis and trans colocalizations. The header docstring of `create_gene_indexed_coloc_file.py` has the gene resolution rules; the optional map is a headerless `trait_original`, gene symbol table for platforms whose trait is a reagent id, e.g. cut from the served FinnGen SomaScan credible sets (`zcat FinnGen_SomaScan_credible_sets.tsv.gz | awk -F'\t' 'NR>1{print $4"\t"$3}' | sort -u`). The gencode file must be the version the API's coloc entry names in `gene_gencode_version`. Tests: `cd scripts && python -m pytest coloc/`.
- gene burden and exome variant results (`scripts/genebass/`): Genebass results read from a Hail MatrixTable. Hail is not in `requirements.txt` and not in the Docker image, so the export step runs on Dataproc or on a machine with Hail installed; the shell wrappers do the bgzip/tabix, per-trait split and `mlog10p > 4` filtering. See [per-trait burden files](#per-trait-burden-files) for what the gene burden run produces and how its combined unfiltered file is built.
- external GWAS summary statistics: `munge_pgc.py` (PGC schizophrenia wave 3 daner file), `munge_bip2024.py` (BIP 2024 multi-ancestry, per-ancestry HRC frequencies kept), `munge_gp2.py` (GP2 Parkinson's, already build 38), `munge_ibd.py` (IBD/CD/UC meta-analysis, one input file per chromosome), `munge_covid.py` (COVID-19 HGI freeze 7) and `munge_aih.py` (AIH autoimmune hypothyroidism meta-analysis, one file per phenotype, already build 38 with chrX coded 23; takes several `--input` files at once and resolves `A1`/`A0` against gnomAD). All of them harmonize to the sumstat schema described in [CLAUDE.md](CLAUDE.md) via `scripts/sumstat_utils.py` and most also draw an AF-AF plot against gnomAD with `--gnomad-af-plot`. The gnomAD file they read defaults to the served v4.1.1 sites file (`GNOMAD_DEFAULT` in the bucket, `GNOMAD_LOCAL_DEFAULT` on disk, both in `sumstat_utils.py`), which has one row per variant and codes X/Y as 23/24; `--gnomad-source any`, the default, takes whichever row a variant has (the genomes row where a file carries both), and `g` / `e` restrict to one callset, which on a one-row file drops every variant whose row came from the other. `filter_gnomad_by_rsid.py` is a standalone helper that pre-filters gnomAD by the rsids of a daner file so a rerun can skip the streaming step. `munge_gwas_catalog.py` munges a GWAS Catalog **harmonised** file (`harmonised/<GCST>.h.tsv.gz`): the harmoniser has already oriented `other_allele` to the reference and flipped the statistics, so it takes `ref`/`alt` as given, drops the rows whose `hm_code` says "Not harmonised", and streams the file line by line because a Catalog file can be 146M rows. `munge_gwas_catalog_submitted.py` munges the **submitted** file instead, for a study whose harmonised copy is incomplete (GCST90444202, Huerta-Chagoya et al. 2024 T2D: the harmoniser dropped chromosome X and 9.8M variants it could not match to its reference VCF): `normalize` trims padded alleles and sorts externally, `lookup` joins the rows to the gnomAD annotation table in BigQuery through a GCS external table, `orient` takes the allele matching the reference fasta as `ref` and lets gnomAD's frequency decide the insertion-or-deletion ambiguities, and `compare` counts its agreement with the harmonised-file munge, the independent check of the orientation. Neither draws an AF-AF plot itself; `check_sumstat_vs_gnomad.py` does that for any munged, indexed sumstat from a sample of random windows against the gnomAD sites file, and also counts the rows whose ref/alt gnomAD has the other way round, which is the orientation check the streaming munges cannot do inline.
- external pQTL summary statistics: `munge_decode_pqtl.py` splits the deCODE 2021 plasma pQTL delivery (one p < 0.005 file for all 4,907 SomaScan aptamers, already build 38 and aligned to gnomAD, carrying no allele frequency) into one munged sumstat per aptamer, keeping one row per variant where the alignment folded two indel representations together; `decode_pqtl_phenotypes.py` writes the aptamer-to-gene metadata (the autoreporting phenotype-info TSV and the pseudo-CS phenotype JSON) from the same mapping file the FinnGen SomaScan credible sets are named with. These exist only to feed the [pseudo credible sets](#pseudo-credible-sets); the API does not serve them.
- non-Genebass exome results: `munge_schema.py` (SCHEMA1, the 2021 SCHEMA release, gene burden: its Class I and Class II masks and the p-value-only `meta` row), `munge_schema2.py` (SCHEMA2 gene burden), `munge_bipex.py` (BipEx2 gene burden), `munge_ibd_exome.py` (IBD/CD/UC gene burden and variant results from one input each; the variant results are also written as one all-trait `IBD_exome_variant_results` file, which is what the API's by-gene, by-region and by-variant exome routes read; the gene burden rows take the study-level case count per trait from `--n-cases`, because the source's `n_cases` column is cases plus controls summed over the cohorts that tested the gene) and `munge_ibd_supp_burden.py` / `munge_ibd_supp_variants.py` (the 2026 IBD supplementary tables, whose case and control counts are passed on the command line). `munge_brava.{py,sh}` munges the BRaVa cross-ancestry exome meta-analysis gene burden results, one source file per (phenotype, meta-analysis stratum): only the `class=Burden` / `type=Inverse variance weighted` rows are kept, because they are the only ones carrying both an effect size and its standard error, and the mask and `max_MAF` are pasted into the `annotation` string as the source spells them. Trait names and sample sizes come from the `brava_pheno.json` that `brava_phenotypes.py` builds, not from the result files, and `--phenotypes`/`--strata` choose what a run covers — every trait of one run shares one combined file, so a partial re-run replaces it rather than adding to it. `--stage` publishes the combined filtered file and the per-trait files to `gs://daly-genetics-results/exome_results/brava/`. These reproduce the Genebass gene burden and exome variant column layouts. The gencode gene table every one of them joins to, and the command line and output layout of the SCHEMA, SCHEMA2 and BipEx2 scripts, come from `scripts/exome_utils.py`. `munge_als.py` munges the ALS exome supplementary table into a variant file with its own slightly different column set. The gene burden scripts take `--per-trait-dir` to also emit the [per-trait burden files](#per-trait-burden-files).
- count-based exome results: `munge_asc.py` munges the Autism Sequencing Consortium 2026 release (gene and variant files, medRxiv 10.64898/2026.08.24.26360398) into three BigQuery-only products — a long per-gene table of counts by variant class and inheritance mode, a per-gene Bayes factor / FDR table, and a per-variant allele count table. The release carries no p-value, effect size or allele frequency and the script derives none: every statistic and count is passed through as the source spells it (the statistics are read as strings for that reason), so these files do not reproduce the Genebass column layouts and are not served by the results API. Gene symbols and coordinates come from GENCODE v29, which the release's VEP 95 gene ids match completely. `--output-dir` may be a `gs://` path; the loader is `genetics-results-db/scripts/load_asc.sh`. `munge_exome_variant_counts.py --dataset SCHEMA1|SCHEMA2|BipEx2` writes the SCHEMA1, SCHEMA2 and BipEx2 variant files' allele counts into the same per-variant layout (every variant that has a gene, with the source's `in_analysis` flag as a column; columns a source lacks are `NA`). `genetics-results-db/scripts/load_exome_variant_counts.sh <dataset>` loads any of the three (`SCHEMA1`, `SCHEMA2` or `BipEx2`). SCHEMA1's rows without a consequence (missense without an MPC, or no annotation at all) are dropped. SCHEMA1 is GRCh37 and annotated on GENCODE v19: its variants are lifted to GRCh38 by `scripts/liftover_variants.py` (UCSC liftOver, then a check of every lifted variant against the GRCh38 reference; the module's docstring has the drop rules and the Picard cross-check), only its `meta` rows are kept, and a gene the v39 table no longer has keeps its v19 symbol. `munge_schema.py` treats genes the same way for the SCHEMA1 gene burden file, lifting the v19 span of such a gene.

  GENCODE v19 genes table: the `--gencode-backup` file has the columns of the v39 table (`gene_id chrom gene_start gene_end gene_strand gene_name gene_type`, chromosomes without `chr` and X, Y, M coded 23, 24, 26), one row per `gene` feature of `https://ftp.ebi.ac.uk/pub/databases/gencode/Gencode_human/release_19/gencode.v19.annotation.gtf.gz`.
- gnomAD missense constraint: `munge_gnomad_missense_constraint.py --product mpc|regions` munges the gnomAD v4.1.1 MPC scores (one row per possible missense SNV and transcript, read one chromosome at a time) and the missense constraint regions from `gs://gcp-public-data--gnomad/papers/2026-rmc` into two BigQuery-only files, adding each transcript's gene from a GENCODE v39 GTF; loaded by `genetics-results-db/scripts/load_gnomad_missense_constraint.sh`.
- allele-specific methylation QTLs: `normalize_asmqtl.py` left-aligns and trims the indel alleles with `bcftools norm` into a mapping TSV, which `munge_asmqtl.py` then applies while munging either of the two supplementary tables (CpG or MDS methylation QTLs, auto-detected from the header). `munge_asmqtl.sh` runs both steps for both tables.
- gnomAD gene constraint: `munge_gene_constraint.{py,sh}` reduces the gnomAD v4.1 per-transcript constraint table (`gs://gcp-public-data--gnomad/release/4.1/constraint/gnomad.v4.1.constraint_metrics.tsv`, Ensembl and RefSeq transcripts, autosomes only) to one row per Ensembl gene: the gene's MANE Select transcript, or its canonical transcript where it has none, dropping the genes with neither. It keeps the pLoF and missense observed/expected counts, LOEUF and its decile, pLI, the missense and synonymous Z scores and the constraint flags under plain snake_case names, and writes `gnomad.v4.1.constraint_metrics.mane.tsv`, named after the source so a later gnomAD release does not overwrite it. No coordinates, so no bgzip and no index: the results-api reads the plain TSV once at startup for `/gene_constraint/{gene}`. The script's header docstring records what the source bytes carry that its README does not say.
- open chromatin: `munge_calderon.{py,sh}` (Calderon 2019 immune ATAC-seq, hg19 and therefore the only one of these needing a liftOver to hg38), `munge_catlas.{py,sh}` (Zhang 2021 body-wide snATAC), `munge_epimap.{py,sh}` (EpiMap ChromHMM 18-state calls, active states only), `munge_li_brain.{py,sh}` (Li 2023 brain snATAC), `munge_rosmap.{py,sh}` (Xiong 2023 ROSMAP AD brain snATAC) and `munge_marderstein.{py,sh} --product open_chromatin` (Marderstein 2026 scATAC peaks). `build_li_brain_inputs.py` folds the 44 per-cell-type bed files and the gene-cCRE correlation bedpe into the two files `munge_li_brain.py` expects. All of these, and the variant effect and MPRA munges below, take their chromosome encoding and their sort/bgzip/tabix write from `scripts/peak_utils.py` — the peak-family counterpart to `scripts/sumstat_utils.py`.
- cell-type labels: [metadata/cell_type_labels.tsv](metadata/cell_type_labels.tsv) gives a readable name to the cell-type labels of the open-chromatin and variant-effect files that are a cluster number or an abbreviation (the Marderstein atlas's `corces_2020`, `trevino_2021`, `ameen_2022` and `encode_2024` contexts, the Li 2023 brain subclasses and the ROSMAP abbreviations). Columns: `resource` and `cell_type` as served, `name`, `context` (the tissue sampled), `exclude` (a reason, where the label is not a cell type: the Corces doublet cluster) and `source` (the publication each name was read from, with what it leaves open). A label with no row is readable as served or has no published name (the `domcke_2020` "Unknown" and marker-gene clusters). Every open-chromatin and variant-effect munge joins the table on (`resource`, `cell_type`) through `peak_utils.add_cell_type_names()` and writes `name` and `context` as its last two columns, `cell_type_name` and `cell_type_context`, NA where there is no row; `cell_type` stays the source's label, and a row the table marks `exclude` is kept and named, not dropped. The two columns depend on nothing else, so `add_cell_type_names.py --product open_chromatin|variant_effect --resource <resource> --input <munged file> --output <new file>` writes them onto a finished file (re-compressed and re-indexed in the product's index mode) when a label is added or corrected and the source inputs are not at hand. A file in this layout is staged under `<product>/<resource>/v2/` (`peak_utils.LAYOUT`), beside the file in the layout before it, because results-api and the BigQuery loader read these files by column position and have to move to it together. genetics-results-workflows also reads the table directly when it writes credible set bundles. Tests: `cd scripts && python -m pytest test_cell_type_names.py`.
- variant effect: `munge_marderstein.{py,sh}` with `--product chrombpnet` or `--product flare`. Its `--download` path reads Synapse and needs Synapse credentials: `SYNAPSE_AUTH_TOKEN` in the environment, or `~/.synapseConfig` when that is unset.
- MPRA: `munge_mpra.{py,sh}` reshapes the Siraj 2026 per-variant MPRA annotation from one row per variant to one row per variant and cell line.
- FinnGen R12 sex-specific GWAS phenotype metadata: `munge_sex_specific.{py,sh}` writes the dataset's 2,207-endpoint phenotype metadata JSON from the release's own per-sex sample-count table, which is all this release and the recessive one need: results-api serves both sets of summary statistics in place from the green library and nothing of theirs goes to BigQuery. See [docs/sex-specific-recessive-gwas.md](docs/sex-specific-recessive-gwas.md).
- classical HLA allele associations: `munge_hla.{py,sh}` rewrites a FinnGen release's imputed-HLA results (which model an allele as a variant, `ref='<absent>'` / `alt='A*02:01'`) into explicit `gene`/`allele` columns, joins each allele's imputation INFO from the `.snpstats` sidecar onto every row, and drops phenotypes that have no entry in the release phenotype metadata. It emits both artifacts the suite needs: per-phenotype tabix files for the results-api `/hla` endpoints and one combined TSV for the BigQuery `hla_associations` load, which is the only place the cross-phenotype question is answerable. See [docs/hla-allele-associations.md](docs/hla-allele-associations.md).
- rare-CNV dosage sensitivity, gene associations, segments and sliding windows: `munge_rcnv.{py,sh} --product scores` maps the Collins 2022 pHaplo/pTriplo scores from their Gencode v19 symbols to current symbols via the cross-version gene name mapping, falling back to HGNC for the genes Gencode no longer names, and writes the paper's published thresholds into the file as boolean columns. `--product genes` reshapes the same paper's 108 gene-based CNV association BEDs (54 phenotypes x DEL/DUP, 17,263 genes each) into one long table, symbol-resolved through the same functions, keeping the ~65% of rows that carry no meta-analysis as NA rows rather than dropping them. `--product segments` reads the 163 disease-associated segments from the Cell supplement's `mmc3.xlsx` (`Table S3`, the one input with no download URL — place it in the cache dir by hand) and lifts the segment span and every 95% credible interval to GRCh38 with the sliding-window measurement's own liftOver procedure, falling back for an interval that does not lift whole to the two published 200 kb windows that begin and end on its boundaries -- every borrowed window is checked for membership in the published window set, read from the sliding-window BEDs that are therefore a second input to this product (the 10 kb grid is necessary for membership and not sufficient), so the composed coordinate is the one the windows table carries for that window, while lifting the 1 bp endpoints instead would displace a boundary into a paralogous copy of the segmental duplication that flanks it. The GRCh37 pair is kept and GRCh38 is left NULL where a boundary window is itself split, partially deleted, or lifts to a length the shared ±10% filter rejects (6 of the 163 segments on the current chain); its HPO, credible-interval and gene lists stay `;`-joined for the BigQuery loader to split into arrays. `--product windows` streams the same paper's 108 sliding-window BEDs (54 phenotypes x DEL/DUP, the same 267,237 GRCh37 200 kb windows in each) into one long table, lifting the window set once with that same procedure and asserting it reproduces the measurement's 262,357 lifted / 4,880 dropped windows exactly; unlike the gene product it drops the rows whose meta-analysis produced no estimate, because the window set is fixed and a missing row already means "no estimate". The lifted windows are not a regular grid -- adjacent pairs can reorder in GRCh38 and not all keep a 200 kb width -- so `window_start_grch37`/`window_end_grch37` ride along and no consumer should derive a step or a width from the GRCh38 pair; see [docs/rcnv-sliding-windows.md](docs/rcnv-sliding-windows.md) for the liftOver measurement itself and the width distribution. Neither `scores` nor `genes` adds coordinates: the source has none, so those outputs are build-independent; none of the four needs a tabix index. `--product` is there because the same Zenodo record ships one more product (the gene feature matrix); that one is not implemented. See [docs/rcnv-dosage-sensitivity.md](docs/rcnv-dosage-sensitivity.md).
- curated gene-disease associations: `munge_gene_disease.{py,sh}` with `--product gencc` or `--product monarch` downloads the source and writes a TSV named after its version, so publishing never overwrites the file the deployments are still reading. GenCC is passed through unchanged — the round trip exists to fail here rather than in the API when the export stops parsing. Monarch concatenates the KG's causal and non-causal gene-disease exports, keeps `predicate` so the two stay distinguishable downstream, drops the non-gene, non-human and negated rows, and collapses the verbatim duplicates the sources carry. Neither output has coordinates, so neither is bgzipped or tabixed: the results-api reads the plain TSV once at startup. See [docs/gene-disease-associations.md](docs/gene-disease-associations.md).
- rsID lookup: `build_gnomad_rsid_index.py` turns the gnomAD v4.1.1 genomes and exomes sites exports (both, not the served one-row-per-variant file, whose surviving row hides whether the other callset saw carriers) into the `rs`-pseudo-contig tabix file that results-api's `/rsid/variants` (the `lookup_variants_by_rsid` tool) queries by rs number. It emits one row per (rsID, allele) — one rsID can name several alt alleles, and the previous build's one-row-per-rsID layout resolved a multi-allelic rsID to whichever alt sorted first, often an allele with no carriers — and drops an allele filtered `AC0` only when the same rsID has an observed one. Rows must be sorted by rs number for the index, and the input is far larger than memory, so it partitions into rs-number buckets on disk and merges them; peak disk is about the gzip size of the exploded rows plus the output. `--upload` copies the result to a bucket directory, under a new name: results-api treats the served file as immutable and caches its index per path.
- gnomAD annotation: `build_gnomad_annotation.py` streams the position-sorted gnomAD genomes+exomes sites file (or one genomes and one exomes file, merged by position) into two bgzip + tabix outputs: the sites file deduplicated to one row per variant, and a `chr pos ref alt most_severe gene_most_severe` consequence file for stream-merging against credible-set files. In both outputs `most_severe` and `gene_most_severe` are recomputed from the row's per-transcript `consequences` as the canonical-transcript consequence, protein-coding genes first, instead of VEP's worst-over-all-transcripts term the input carries; a gene VEP gives no symbol is written as its Ensembl gene id. Columns after `consequences` — the export's `spliceai_ds_max` and `pangolin_largest_ds` — pass through to the sites file unread. The header docstring states that rule and where it departs from gnomad_methods' `process_consequences`, which row of a genome/exome pair survives, the chromosome coding and the inputs it refuses. Tests: `cd scripts && python -m pytest test_build_gnomad_annotation.py`.
- protein structure: `munge_protein_structure.{py,sh}` turns the lab's AlphaFold reference bundle into a release per [docs/protein-structure.md](docs/protein-structure.md): model files copied unchanged, PAE as raw per-model `u8` objects, and gene-keyed residue and feature files, a position-keyed variant-to-residue map and gene-keyed per-residue missense predictor scores (`--predictors`, each source file pinned by sha256 and its licence recorded in the manifest), all tabix-indexed. Stages (`--stages pae,models,residues,features,variants,scores,manifest`) resume in the same `--workdir`; `--upload` verifies every local object against the manifest, refuses a release directory in the bucket that holds anything else, writes the release create-only under the rehearsal root (`gs://daly-genetics-results/protein_structure_staging/`), and flips its `releases/CURRENT` last, once the manifest read back from the bucket matches; `--copy-from` takes the structures and PAE objects bucket-to-bucket from an earlier release under the same checks. A rebuilt manifest needs a new release id (a new `--workdir`). The header docstring states the inputs and every decision the contract leaves open. Tests: `cd scripts && python -m pytest test_munge_protein_structure.py` (needs h5py, hdf5plugin and pyarrow).
- gene sets: `build_gene_sets.{py,sh}` downloads the MSigDB and Reactome collections the sandbox's enrichment analyses read, refusing KEGG and BioCarta sets, and `gene_set_bundle.py` maps their members to Ensembl and writes a versioned parquet bundle that `--stage` uploads for genetics-results-suite's sandbox build. See [docs/gene-sets.md](docs/gene-sets.md).
- trait-name embeddings: `build_trait_embeddings.{py,sh}` enumerate every phenotype a running results API serves metadata for, embed each distinct trait name with the `BAAI/bge-base-en-v1.5` ONNX model (onnxruntime, no torch) and write a release directory — the trait table, the name vectors, the model files and a manifest — that results-api's `/trait_search` and `/trait_similarity` load. A rebuild reuses the vectors of the release `releases/CURRENT` names and embeds only names it lacks (`PREVIOUS=none` to embed everything); `--stage` uploads the release to `gs://daly-genetics-results/trait_embeddings/releases/` create-only and writes the `CURRENT` pointer last. See [docs/trait-embeddings.md](docs/trait-embeddings.md). Tests: `cd scripts && python -m pytest test_build_trait_embeddings.py`.
- expression: `munge_gtex.py` (GTEx v10 median TPM, written both wide and one row per gene and tissue) and `munge_hpa.py` (HPA normal-tissue immunohistochemistry: `munge_hpa.py <normal_ihc_data.tsv> <HPA version> <gencode genes tsv>`, keeping the genes whose reliability is Enhanced, Supported or Approved; index the bgzipped output with `tabix -s 2 -b 3 -e 3`).
- gene-indexed QTL credible sets: `create_gene_indexed_qtl_file.py` for datasets whose QTL trait is a gene (the caQTL and peak-to-gene variants have their own sections above). It and the caQTL builder take the credible set schema and the gene coordinates from `qtl_gene_index.py`, because the API takes the merged response header from whichever `.qtl.tsv.gz` it reads first, so the builders must not differ in them.

- consequence stamping: `annotate_consequence.py` overwrites `most_severe` and `gene_most_severe` of an already served credible set file from the consequence file that `build_gnomad_annotation.py` writes, leaving every other byte of every row as it was, so an annotation refresh needs no re-munge. `--mode merge` is for the variant-sorted combined and per-trait files, `--mode lookup` for the gene-indexed `*.qtl.tsv.gz` copies, `--clear` writes `NA` to both columns, and `--verify ORIGINAL STAMPED` checks that nothing else changed. A bgzip input gets a bgzip output indexed with the settings read from the input's own index. Its header docstring has the guards and how the consequence file is read.
- stamping a whole resource: `annotate_resource.sh` runs `annotate_consequence.py` over every object under a served resource's prefix (combined file, gene-indexed QTL copies, per-trait files), regenerates the credible set stats from the stamped rows, and writes the result under a new prefix, never over a served path. It refuses an object it cannot classify, and checks before uploading that the original stats are reproduced from the original rows and that nothing outside the two annotation columns changed. `--dry-run` prints the classification; the header docstring of `annotate_resource.py` is the reference.
- BRaVa phenotype metadata: `brava_phenotypes.py` builds the pheweb-shaped JSON (`phenocode`, `phenostring`, `category`, `num_cases`/`num_controls` or `num_samples`) for the BRaVa exome-wide rare variant meta-analysis, one entry per (phenotype, stratum) that has a gene burden result file — the listing of `gs://daly-genetics-results/raw/brava/gene/` decides which, because the strata a phenotype has depend on its case counts. Descriptions, sex and per-biobank counts come from the preprint's supplementary workbook, downloaded by default. Every count is summed from the per-biobank tables so a phenotype's strata add up to its meta-analysis; Table S4 reproducing Table S6 exactly is the gate that proves the summing right, and Table S5's repeated rows are dropped even though that puts the quantitative sample sizes up to 30% below the published Table S7 totals — the deduplicated Height EUR sum is 710,271 against a largest per-variant NS of 710,270, and the raw sum is 920,670. `--check` prints a sample of the output beside those per-variant NS/NC maxima and never fails on it; `--stage` uploads to `gs://daly-genetics-results/mapping_files/brava_pheno.json`.
- FinnGen R14 core GWAS phenotype metadata: `r14_core_phenotypes.py` builds the pheweb-shaped JSON (`phenocode`, `phenostring`, `category`, `category_index`, `num_cases`, `num_controls`) for the `FinnGen_R14` dataset from the release's `finngen_R14_pheno_n.tsv`, which lists every released endpoint; the pheweb `pheno-list.json` it replaces lacked 97 of them. `--previous PREVIOUS_JSON` refuses to write unless every phenocode shared with the previously served file agrees on every field, so a regeneration can only add, and carries that file's pheweb-computed keys (`gc_lambda`, `num_gw_significant`, the `*_prev` counts) over per phenocode, so endpoints pheweb never saw have none; `--stage` uploads to `gs://finngen-commons/results_api_data/mapping_files/finngen_r14_pheno.json` (the daly copy under `gs://daly-genetics-results/mapping_files/` is mirrored by hand). Tests: `cd scripts && python -m pytest test_r14_core_phenotypes.py`.
- FinnGen R14 multi-cohort meta phenotype metadata: `r14_meta_phenotypes.py` converts the release's phenotype mapping TSV into the pheweb-shaped JSON the API serves for the `finngen_mvp_ukbb_aou` dataset, with each phenotype's `contributing_cohorts`, `cohort_families` and per-cohort counts. Cohort presence is taken from each phenotype's sumstats header (TSV cohorts the header lacks are dropped with a warning); `--stage` uploads to `gs://finngen-commons/results_api_data/mapping_files/finngen_r14_mvp_ukbb_aou_meta.json`. See [docs/r14-meta-serving.md](docs/r14-meta-serving.md). Tests: `cd scripts && python -m pytest test_r14_meta_phenotypes.py`.
- gene and trait metadata helpers: `gencode_to_gene_pos_tsv.py` (GENCODE GFF3 to a gene position TSV, given a release URL; `gencode_to_gene_pos_tsv_gff.py` writes the same TSV from a GTF, whose `key "value"` attributes the GFF3 parser cannot read), `gencode_to_exon_tsv_gff.py` (the same GFF3 to one row per exon — exon and coding bounds, plus the Ensembl-canonical and MANE Select flags — which the API filters to canonical to draw gene models; the chromosome encoding matches the gene position TSV so the two join on `chrom`), `create_gene_name_mapping_across_gencode_versions.py` (the cross-version `ensg -> name` table the API reads; its version list must match `gencode_versions` in the API's `genes.py`, and the output file name carries those versions) and `kanta_metadata_to_json.py`.

The open chromatin, variant effect, MPRA, HLA, rCNV and gene-disease wrappers write locally by default and only upload to the two profile buckets when given `--stage` (gene-disease takes `GCS_DESTS` to narrow that to one bucket). The gene constraint wrapper follows the same rule but stages to the daly bucket alone, the only profile that serves it; `GCS_DESTS` overrides that too. The expression and gene-indexed QTL scripts have their input paths hardcoded at the top of the script; the gene name mapping takes optional `[gencode_dir] [output_dir]` arguments, defaulting to `/mnt/disks/data`.

The sumstat and exome scripts read their input from `--input` (`--input-dir` for the per-chromosome IBD meta-analysis, `--gene-input`/`--variant-input` for the IBD exome) and write next to it unless given an `--output` or `--output-dir`, which may be a `gs://` path — then the file and its tabix index are uploaded there. [run_sumstats.sh](run_sumstats.sh) and [scripts/run_exome.sh](scripts/run_exome.sh) record the invocations for the datasets they cover; their input paths are absolute paths on the machine the munging was run on, so edit them to point at your own copies.

### per-trait burden files

Gene burden results are served by gene and by trait, and the munging produces a file for each:

| file | contents | consumer |
|---|---|---|
| `<dataset>_gene_results.munged.tsv.gz` (Genebass: `gene_burden_results.mlog10p_gt4.tsv.gz`, BRaVa: `BRaVa_gene_results.mlog10p_gt4.tsv.gz`) | every trait of the dataset, tabixed on the gene locus (`-s5 -b6 -e6`); for Genebass and BRaVa only the rows with `mlog10p_burden > 4` | the API's `/gene_based/{gene}` by default |
| Genebass `gene_burden_results.unfiltered.tsv.gz`, BRaVa `BRaVa_gene_results.tsv.gz` | every row of every trait, same tabix index | the API's `/gene_based/{gene}?min_mlog10p=<x>`, which is how a gene's sub-threshold rows across all traits are read |
| `gene_burden_per_trait/<trait_original>.tsv.gz` | one trait, unfiltered, same tabix index | the API's `/gene_based_results_by_phenotype/{resource}/{trait}` and the BigQuery `gene_burden_results` load |

`trait_original` names the per-trait file, so the IBD burden files are
`IBD` / `UC` / `CD` — the same group codes the IBD exome *variant* files carry — while
the display names (`Inflammatory bowel disease` etc.) go in `trait`.

For BRaVa `trait_original` is the phenocode, which carries the meta-analysis stratum:
`AFib.tsv.gz` is the cross-ancestry meta-analysis and `AFib|EUR.tsv.gz` one ancestry
stratum of the same phenotype, so the file name — and the trait the API is asked for —
contains a `|`.

Both files are indexed on a POINT — `-s5 -b6 -e6` takes begin and end from
`gene_start_pos` — so a gene lookup in the API only hits when the coordinates in the
file come from exactly the GENCODE version configured for that dataset. Pass
`--gencode` the version the API declares (genebass v35, SCHEMA2/BipEx2/BRaVa v39,
IBD exome v45); a mismatch returns nothing rather than erroring.

Genebass's unfiltered export is one row per gene x annotation x phenotype, hundreds of
millions of rows, so `convert_genebass_gene_results.py` exports it unsorted (sorting it in
Hail is a ~65 GB shuffle) straight to `.tsv.bgz`, and the three products are built from there:
the `mlog10p_burden > 4` file is small enough to sort with `sort`,
[scripts/split_burden_per_trait.py](scripts/split_burden_per_trait.py) streams the
export into one gzip temp file per trait and then sorts each one on its own
(~76k rows), and [scripts/merge_burden_per_trait.py](scripts/merge_burden_per_trait.py)
builds the combined unfiltered file back out of those per-trait files, asking each one for
one chromosome at a time through its index and sorting that chromosome with `sort`, so
neither RAM nor disk ever holds the whole export uncompressed. It counts the rows going
into and coming out of every sort and takes `--expect-rows` to check the total against a
number from elsewhere — BigQuery's `gene_burden_results` count for the dataset, which is
loaded from the same per-trait files. The other burden datasets are small enough for
`write_exome_output()` to write their combined file and per-trait copies directly when
given `--per-trait-dir`; BRaVa's combined file can also be rebuilt from its per-trait
directory with the merge script, which is what a run over a subset of its traits needs,
since `munge_brava.py --stage` stages a combined file holding only the traits of that run.

`split_burden_per_trait.py` also works on any other combined result file — pass
`--trait-col 19 --tabix-args "-s2 -b3 -e3"` for the exome variant layout.

The per-trait file name is the rows' `trait_original`, and results-api serves it under
exactly that code, so it must be the code the registry advertises (`SCZ`, not
`schizophrenia`). [scripts/relabel_traits.py](scripts/relabel_traits.py) rewrites the
`trait` / `trait_original` columns of an existing `.munged.tsv.gz` (gene or variant
layout, told apart by the header) and re-indexes it, for when the raw inputs are no longer
on hand; it refuses a row whose `trait_original` is not in its map.

## outputs

Both the WDL pipeline and the credible set scripts give output text files: 1) an uncompressed file for each trait or study, and 2) a bgzip-compressed tabixed file including all traits or studies. They also write per-trait credible set statistics (`*.stats.json` plus an aggregate `credible_set_stats.tsv`, see [scripts/credible_set_stats.py](scripts/credible_set_stats.py)), except for [Open Targets QTL](#open-targets-qtl). With `create_qtl_file = true` the WDL pipeline additionally writes a gene-indexed copy of the merged file (`*.qtl.tsv.gz`, indexed on the trait's gene locus) for the API's QTL gene lookups.

Columns in all output files:

```
dataset             e.g. "FinnGen_R13" (FinnGen core GWAS) or "QTD000570" (eQTL Catalogue)
data_type           GWAS/eQTL/pQTL/sQTL
trait               see below
trait_original      see below
cell_type           "NA" for GWAS, name of cell type for QTLs
chr                 variant chromosome as a number (1-22, X is 23, Y is 24, MT is 26)
pos                 variant chromosome position
ref                 variant reference allele
alt                 variant alternative allele
mlog10p             -log10(p-value)
beta                effect size beta for the alternative allele
se                  standard error of effect size
pip                 posterior inclusion probability
cs_id               credible set id
cs_size             credible set size
cs_min_r2           minimum LD r2 between variants in the credible set
aaf                 alternative allele frequency, joined from the variant annotation file;
                    NA for Open Targets, whose release has no per-variant frequency
                    (the fine-mapping results only have MAF, so the WDL pipeline leaves MAF
                    here when run without a variant annotation file)
most_severe         most severe variant consequence (VEP)
gene_most_severe    gene of most severe consequence
```

`trait` is the name a trait is shown and selected by, `trait_original` the identifier it has at its source. What that means depends on the resource:

- FinnGen-format fine-mapping (the WDL pipeline): `trait_original` is the phenotype code. With a phenotype metadata file `trait` is the phenostring with spaces replaced by underscores, falling back to the code for a phenotype the file does not name; without one both columns are the code. A trait mapping file (the pQTL reagent-to-gene tables) is applied the same way, and a trait it maps to a literal `NA` counts as one it does not name, so a SomaScan aptamer with no gene keeps its aptamer id as `trait`.
- Open Targets: `trait_original` is the study accession and `trait` is the study's `traitFromSource` followed by `_(<accession>)`, e.g. `Type_2_diabetes_(GCST004602)`. Many accessions share one trait name, so the suffix is what makes `trait` identify a study. Whitespace in the name becomes underscores and double quotes become single quotes; other punctuation and non-ASCII letters are kept as the source has them.
- QTL results: `trait` contains the gene name while `trait_original` contains the original QTL trait name depending on the dataset, e.g. ENSG gene id.

For eQTL Catalogue and Open Targets QTL, the `trait_original` column contains the QTL trait name and quantification method separated by `|`, e.g. `ENSG00000272211|ge`, and the `cell_type` column contains the name of the cell or tissue and condition separated by `|`, e.g. `plasmacytoid_dendritic_cell|naive`. The quantification method decides `data_type`: `ge`, `exon`, `tx` and `txrev` are eQTL, `leafcutter` and `majiq` sQTL. Open Targets QTL GTEx tissues carry the eQTL Catalogue tissue label of the same sample group, so GTEx v10 and the GTEx v8 studies of eQTL Catalogue have the same `cell_type`, e.g. `adipose|naive` for subcutaneous adipose. See [eQTL Catalogue metadata](https://github.com/eQTL-Catalogue/eQTL-Catalogue-resources/blob/master/data_tables/dataset_metadata.tsv) for metadata on the studies in eQTL Catalogue.

For Open Targets, `mlog10p` is set for about half of the variants: the release carries a per-variant p-value for some studies, and for the rest only the lead variant gets one, from the credible set level p-value. Every credible set has at least one variant with `mlog10p`. No Open Targets variants have an `se` value. This is about the GWAS credible sets only: in the Open Targets QTL files every variant has `mlog10p`, `beta` and `se`. Their `cs_min_r2` is `NA`: the release has no credible set purity for any QTL study.

There are no spaces in the output files and missing values are represented with `NA`.

### pseudo credible sets

For external GWAS that ship only summary statistics (no fine-mapping), credible sets are
approximated as *pseudo credible sets*: LD clumps around genome-wide-significant leads,
trimmed by LD and significance and given a heuristic PIP. These are produced in two steps —
the FinnGen autoreporting tool (LD clumping) followed by
[`wdl/create_pseudo_credible_sets.wdl`](wdl/create_pseudo_credible_sets.wdl). See
[docs/pseudo-credible-sets.md](docs/pseudo-credible-sets.md) for how they are defined and
which variants are excluded, and for the deCODE pQTL run, the one dataset whose input is a
QTL study rather than a GWAS.

## variant annotation

For FinnGen data, `most_severe` and `gene_most_severe` come from the FinnGen variant annotation joined in the munge, so a variant outside the FinnGen imputation panel has `NA` in both. For the resources that are not FinnGen data the munge writes `NA` (the WDL pipeline does so when its `clear_consequence` input is true, as it is for UKB-PPP), and `scripts/annotate_resource.sh` stamps both columns afterwards from the gnomAD consequence file that `build_gnomad_annotation.py` writes; a variant gnomAD does not hold stays `NA`.

## CELLxGENE cell-type expression release

Production runs are not started by hand: `scripts/cellxgene/driver.py run`, itself a Cloud Batch job
started weekly by Cloud Scheduler in the daly project, lists CELLxGENE Discover, plans
(`plan.py`, with a circuit breaker on plan size), runs one Batch task per dataset version
(`aggregate.py`, via `driver.py task`), publishes, loads BigQuery and only then writes
`releases/CURRENT`, the pointer results-api reads. Its docstring is the reference for the bucket
layout, the resume state, the lock and the exit codes; `--root cellxgene-staging` is a rehearsal
that leaves production's pointer alone (but not BigQuery). The infrastructure it runs on is the
suite's `terraform/expression.tf`.

`scripts/cellxgene/publish.py` reduces the per-dataset worker outputs to a release: a pooled
normal-tissue summary (postnatal: a dataset whose donors are all prenatal stays out of it, per
`rollup/development_stage.tsv`) and a per-dataset table as gene-point tabix files, `measured_genes.tsv.gz`,
the BigQuery load files under `bq/` (summary and per-dataset sharded by chromosome, plus groups,
datasets and `bq/measured_genes.tsv.gz`), and `manifest.json` with every file's sha256 and every
shard's row count — the loader refuses a release whose staged counts differ. Its header docstring
lists the files and holds the rules and thresholds; the `*_COLUMNS` constants are the column
definitions. The load step (`scripts/cellxgene/load_cellxgene.sh`) only hands over to
genetics-results-db's loader, which replaces every `cellxgene_*` table in one transaction.

The roll-up tables in `scripts/cellxgene/rollup/` are inputs pinned by checksum into every
release, so they are tracked even though `.gitignore` excludes `*.tsv`: a new one needs
`git add -f`, or the image builds without it.

### Refreshing by hand

The weekly Scheduler job is created paused, so until it is resumed every release is a Batch
submission from a workstation. `scripts/cellxgene/driver-by-hand.json` is the spec for that: the
same VM, network and service account as the scheduled `driver-batch-job.json`, but the image
pinned by digest (so a build pushed mid-run cannot change what the workers run), a run id that
names the lock holder, the job and `runs/<run-id>/`, and `--approve-large` (the plan-size breaker
is sized for a weekly delta, not a full build) with `--allow-partial` (a few datasets the worker
cannot read must not block the release).

1. Push munge `master` (and genetics-results-db `master` if the loader changed), then in the
   suite run `DEPLOY_ENV=daly scripts/build.sh cellxgene`. It clones both from GitHub and
   pushes `cellxgene:<YYYYMMDD>.<sha>` and `:latest`; take the digest from its output or
   `gcloud artifacts docker images describe`.
2. Fill the spec and submit it, with a run id that no earlier run used:

   ```bash
   IMAGE=us-central1-docker.pkg.dev/daly-finngenie/genetics-results/cellxgene@sha256:...
   RUN_ID=refresh-$(date -u +%Y%m%d)
   sed "s|@IMAGE@|$IMAGE|g; s|@RUN_ID@|$RUN_ID|g" scripts/cellxgene/driver-by-hand.json > /tmp/$RUN_ID.json
   gcloud batch jobs submit cxg-driver-$RUN_ID --project daly-finngenie --location us-central1 --config /tmp/$RUN_ID.json
   ```

3. Watch the task log, not the agent log (which only carries VM events); the job uid is in
   `gcloud batch jobs describe cxg-driver-$RUN_ID --location us-central1`:

   ```bash
   gcloud logging read 'labels.job_uid="<uid>" AND logName:"batch_task_logs"' --project daly-finngenie --limit 50 --order desc
   ```

   Exit codes and the lock are in the driver's docstring; `runs/<run-id>/report.json` has the
   per-dataset outcome.
4. Verify: `releases/CURRENT` names the new release with `bigquery_loaded` true,
   `cellxgene_datasets.release` in BigQuery agrees, and each cluster whose release pointer is set
   logs `cell-type expression: now serving release <release>` from results-api within its refresh
   interval (15 min).

A rerun after a failed publish goes straight to publish: the worker outputs under `agg/v<format>/` are the
resume state, and a run with nothing new does not republish (`publish_key`).

The image (`docker/cellxgene/Dockerfile`, built by the suite's `build.sh cellxgene`) takes
genetics-results-db as a second build context for the loader, and runs `--help` on every entry
point and on the loader at build time, so a missing module or dependency fails the build rather
than the first scheduled run.

- a cell with fewer than `aggregate.py`'s `MIN_GENES` genes detected is dropped before anything is
  aggregated (the depth rule of CZ CELLxGENE's own gene-expression pipeline; the release manifest
  records the value). That pipeline's low-value mask and expressing-cells mean are not adopted:
  `aggregate.py`'s header says why
- the **primary** metric is the cell-level `mean_log1p_cp10k`, with `frac_expressing` beside it;
  these are what rank cell types
- `donor_pseudobulk_mean_cp10k` is **secondary**: the donor-pseudobulk mean (per-donor CP10k
  averaged over donors), NA unless at least `--min-pseudobulk-donors` donors with a nonzero library (default 3) contribute; `donor_pseudobulk_n_donors` counts them
- the per-dataset table has rows only where some cell expressed the gene; a missing row is 0 when
  `measured_genes.tsv.gz` lists the gene for that dataset, and "not measured" otherwise
- a gs:// `--agg` needs `--datasets` / `--datasets-file`, the dataset_version_ids to publish, so
  superseded versions left in the prefix are never read

## ENCODE regulatory hub release

`scripts/encode/` builds the four load files behind the suite's ENCODE regulatory hub views
(daly only): the cCRE registry V4 with per-biosample activity and bound TFs, ENCODE-rE2G
enhancer-gene links per (cCRE, gene), the biosamples behind both, and JASPAR 2026 motif sites
inside ChIP-seq peaks of the same factor. What the views mean and why they are shaped as a
cCRE-keyed hub: genetics-results-suite `docs/project-spec.md`, "ENCODE regulatory hub". Each
script's header docstring holds its sources, rules, outputs and flags; the defaults put every
input, work and output directory under `/mnt/disks/data/encode/` (the data disk, because the
root disk is nearly full).

Run order, each step reading what the previous one wrote:

1. `build_manifest.py` — portal search into `manifest.tsv`, `encode_biosamples.tsv` and the
   `biosample_ids.tsv` ledger. **On a fresh machine restore `biosample_ids.tsv` and
   `encode_biosamples.tsv` from the raw archive first**: the ledger is what keeps every
   `biosample_id` fixed to one annotation set across rebuilds, and without it ids restart from 1.
2. `fetch_raw.py` — downloads and verifies what is archived (rE2G files, the agnostic cCRE BED,
   UCSC's TF rPeak clusters and their metadata, the manifest files) and rsyncs the raw directory,
   ledger included, to `gs://daly-genetics-results/raw/encode` without ever deleting there.
   Re-running keeps files that verify.
3. `munge_ccre.py all`, started through `run_munge_ccre.sh` — **streams** the per-biosample
   cCRE files (never stored: together they are tens of GB) and keeps only active rows. Resumable per
   biosample.
4. `munge_re2g.py all` — rE2G links mapped onto overlapping cCREs, through an on-disk spill per
   chromosome so the triples never sit in memory.
5. `munge_tf_rpeaks.py` — per-cCRE TF evidence and per-factor peak intervals from the rPeak
   bigBed; needs UCSC `bigBedToBed` / `bigBedInfo` in `--bin`.
6. `assemble_ccre.py` — joins steps 3 and 5 into the final `ccre` files and refuses inputs from
   different registry versions.
7. `munge_motif_sites.py`, started through `run_motif_sites.sh` — **streams** UCSC's
   JASPAR2026.bb over HTTP window by window (it does not fit on disk) and keeps sites inside a
   same-factor peak from step 5. A chromosome whose `chr<N>.json` marker exists is skipped, so a
   rerun resumes. `BIGBED=<url>` points both streams at a UCSC mirror (for example
   hgdownload-euro) when the primary host refuses; the script runs two streams and no more
   because heavy parallel range requests may be what the host refused.
8. `assemble_release.py <release>` — counts every table's rows from the files (and against the
   motif `chr<N>.json` markers), writes `manifest.json` and uploads both to
   `gs://daly-genetics-results/encode/releases/<release>/`; refuses a prefix that already exists.
   `--dry-run` only counts and writes the manifest locally. Load the prefix with
   genetics-results-db's `scripts/load_encode.sh`.

`measure_sample.py` is the laptop-scale sizing measurement the hub's design was checked against,
not a pipeline step.

Both runner scripts wrap the job in `systemd-run --user --scope -p MemoryMax=...` and detach
it, because an OOM kill on the build machine takes the whole session down; `MEM` sets the
motif runner's cap per stream. Logs go next to the work directories, not under `/tmp`.

**Output contract.** The files follow the loader input contract of genetics-results-db's
`scripts/load_encode.sh` (gzipped NDJSON for the two tables with arrays, TSV with a header for
the other two; chr 1-22, X=23, Y=24; 0-based half-open coordinates; no gzip over 4 GB). The
column definitions are that repo's `schemas/{ccre,ccre_gene_links,encode_biosamples,tf_motif_sites}.sql`,
and the scripts' docstrings say which output feeds which table. A release is a prefix
`gs://daly-genetics-results/encode/releases/<release>/` holding the four tables' files and a
`manifest.json` in the shape `load_encode.sh`'s header documents, written by step 8. The four
tables are always loaded together.
