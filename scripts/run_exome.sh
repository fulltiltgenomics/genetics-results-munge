GCS=gs://finngen-commons/results_api_data/exome_results5

# --per-trait-dir writes the unfiltered per-trait copy the API serves by trait and
# BigQuery is loaded from. SCHEMA1 and SCHEMA2 both call their trait "schizophrenia",
# so each has its own directory.

# --- SCHEMA1 (the 2021 release; GRCh37 and GENCODE v19, lifted to GRCh38) ---
# source: https://atgu-exome-browser-data.s3.amazonaws.com/SCHEMA/
# liftOver and the chain: see liftover_variants.py. The v19 genes table has the columns of the
# v39 one and is built from gencode.v19.annotation.gtf.gz (README, "GENCODE v19 genes table")
LIFT="--gencode-backup /mnt/disks/data/gencode.v19.annotation.genes.tsv --chain /mnt/disks/data/hg19ToHg38.over.chain.gz"
python3 munge_schema.py \
	--input /mnt/disks/data/SCHEMA1/SCHEMA_gene_results.tsv.bgz \
	$LIFT \
	--output-dir $GCS/schema1 \
	--per-trait-dir $GCS/schema1/gene_burden_per_trait

# --- SCHEMA1 variant counts (the release's p-values are not written; as the SCHEMA2 ones) ---
python3 munge_exome_variant_counts.py --dataset SCHEMA1 \
	--input /mnt/disks/data/SCHEMA1/SCHEMA_variant_results.tsv.bgz \
	$LIFT --fasta /mnt/disks/data/ref/hg38.fa \
	--output-dir $GCS/schema1

# --- SCHEMA2 gene burden ---
python3 munge_schema2.py \
	--input /mnt/disks/data/SCHEMA/SCHEMA2_gene_results.tsv.bgz \
	--output-dir $GCS/schema \
	--per-trait-dir $GCS/schema/gene_burden_per_trait

# --- SCHEMA2 variant counts (no p-values; BigQuery-only, loaded beside the ASC counts) ---
python3 munge_exome_variant_counts.py --dataset SCHEMA2 \
	--input /mnt/disks/data/SCHEMA/SCHEMA2_variant_results.tsv.bgz \
	--output-dir $GCS/schema

# --- BipEx gene burden ---
python3 munge_bipex.py \
	--input /mnt/disks/data/BibEx/BipEx2_gene_results.tsv.bgz \
	--output-dir $GCS/bipex \
	--per-trait-dir $GCS/bipex/gene_burden_per_trait

# --- BipEx2 variant counts (as the SCHEMA2 ones) ---
python3 munge_exome_variant_counts.py --dataset BipEx2 \
	--input /mnt/disks/data/BibEx/BipEx2_variant_results.tsv.bgz \
	--output-dir $GCS/bipex

# --- IBD exome (old dataset) gene + variant ---
python3 munge_ibd_exome.py \
	--gene-input /mnt/disks/data/IBD/IBD_gene_results.tsv.bgz \
	--n-cases 86213 44131 32748 \
	--variant-input /mnt/disks/data/IBD/IBD_variant_results.tsv.bgz \
	--output-dir $GCS/ibd \
	--per-trait-dir $GCS/ibd/gene_burden_per_trait

# --- IBD exome 2026 (supp tables) gene burden ---
GCS=gs://finngen-commons/results_api_data/exome_results3
python3 munge_ibd_supp_burden.py \
	--input /mnt/disks/data/IBD/Supplementary_Tables_-_ST7_Burden_test.tsv \
	--n-cases 86213 44131 32748 \
	--n-controls 478363 \
	--output-dir $GCS/ibd \
	--per-trait-dir $GCS/ibd/gene_burden_per_trait

# --- IBD exome 2026 (supp tables) variant results ---
python3 munge_ibd_supp_variants.py \
	--input /mnt/disks/data/IBD/Supplementary_Tables_-_ST4.83_Tier1_8_LD_unresolved.tsv \
	--input-extra /mnt/disks/data/IBD/Supplementary_Tables_-_ST5.17nsny_p3e7_5e6.tsv \
	--n-cases 86213 44131 32748 \
	--n-controls 478363 \
	--output-dir $GCS/ibd

# --- ASC 2026 autism exome counts (no p-values; three BigQuery-only products) ---
python3 munge_asc.py \
	--gene-input /mnt/disks/data/asc/ASC2_gene_results.tsv.bgz \
	--variant-input /mnt/disks/data/asc/ASC2_variant_results.tsv.bgz \
	--output-dir gs://finngen-commons/results_api_data/exome_results/asc

# --- Genebass gene burden (needs Hail; see scripts/genebass/) ---
# writes gene_burden_results.tsv.bgz (unfiltered, unsorted),
# gene_burden_results.mlog10p_gt4.tsv.gz, gene_burden_results_per_trait/ and
# gene_burden_results.unfiltered.tsv.gz (the per-trait files merged back into one
# gene-indexed file), and uploads all but the unsorted export to the given GCS dir
# scripts/genebass/convert_genebass_gene_results.sh \
# 	/mnt/disks/data/results.mt \
# 	/mnt/disks/data/genebass_gene_burden/gene_burden_results \
# 	pheno_blacklist.txt \
# 	gs://finngen-commons/results_api_data/exome_results/genebass

# --- BRaVa gene burden (scripts/munge_brava.sh is the wrapper; --stage publishes to
#     gs://daly-genetics-results/exome_results/brava/) ---
# every trait of a run shares one combined BRaVa_gene_results.tsv.gz and its mlog10p_gt4 companion, so the
# measurement run munged its 10 files in one invocation: AFib in all 7 strata plus three metas
python3 munge_brava.py \
	--phenotypes 'AFib|all' LDLC BreastCanc_F HF \
	--cache-dir ~/brava_munge/cache \
	--output-dir ~/brava_munge/out \
	--per-trait-dir ~/brava_munge/out/gene_burden_per_trait \
	--stage
