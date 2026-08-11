#!/usr/bin/env bash

# Copy to resources.sh, replace the placeholders, then run:
#   source resources.sh
#   bash WorkFlow.sh

export MUTXPLOR_REF_FASTA="/path/to/GRCh38_or_hg38.fa"
export MUTXPLOR_RNA_EDITING="/path/to/known_rna_editing_sites.hg38.tsv"
export MUTXPLOR_PON_VCF="/path/to/1000g_pon.hg38.vcf.gz"

# Optional overrides.
# export MUTXPLOR_TRIPLE_FILE="/path/to/Triple.csv"
# export MUTXPLOR_BAM="/path/to/input.bam"
# export MUTXPLOR_CELL_METADATA="/path/to/cell_barcode_annotations.tsv"
# export MUTXPLOR_OUTPUT_DIR="/path/to/output"
# export MUTXPLOR_PRE_ENV="MutXplor-Pre"
# export MUTXPLOR_INFERENCE_ENV="MutXplor-Inference"
