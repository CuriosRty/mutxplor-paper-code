#!/usr/bin/env bash

# Copy this file to config.sh and replace each placeholder with a local path.
# config.sh is excluded from version control.

# Optional Conda activation.
CONDA_SH="/path/to/miniconda3/etc/profile.d/conda.sh"
WES_CONDA_ENV="SNV"

# Executables.
BWA_BIN="bwa"
SAMTOOLS_BIN="samtools"
GATK_BIN="gatk"

# Inputs and working directories used by 1.pre_gatk.sh.
WES_RAW_DATA_DIR="/path/to/wes_fastq_root"
WES_OUTPUT_DIR="/path/to/wes_alignment_output"
WES_TMP_DIR="/path/to/temporary_directory"

# Shared GRCh38 resources.
GRCH38_FASTA="/path/to/GRCh38.fasta"
KNOWN_SNPS_VCF="/path/to/1000G_phase1.snps.high_confidence.hg38.vcf.gz"

# Inputs used by 2.gatk_mutect.sh.
SINGLECELL_DATA_ROOT="/path/to/project_data_root"
WGS_CALLING_REGIONS="/path/to/wgs_calling_regions.hg38.interval_list"
EXAC_COMMON_VCF="/path/to/small_exac_common_3.hg38.vcf.gz"
BWA_MEM_INDEX_IMAGE="/path/to/reference.fasta.img"
