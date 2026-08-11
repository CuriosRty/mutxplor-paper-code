#!/usr/bin/env bash
# Copy this file to config.sh, fill in the paths required by the callers you
# intend to run, and keep config.sh local. All reference resources are expected
# to be downloaded separately as described in the manuscript and repository
# README.

# Executables. Command names are sufficient when the tools are on PATH.
BWA_BIN="bwa"
SAMTOOLS_BIN="samtools"
BCFTOOLS_BIN="bcftools"
GATK_BIN="gatk"
VARSCAN_BIN="varscan"
PYTHON_BIN="python"
R_BIN="R"

# Reference FASTA used by bcftools, VarScan preprocessing, and MonoVar.
GATK_REF_FASTA=""

# 10x/Cell Ranger-compatible GRCh38 FASTA used by SComatic and Monopogen.
SCRNA_REF_FASTA=""

# Optional default output locations. Each script also accepts an output path.
BCFTOOLS_OUTPUT_DIR=""
VARSCAN_WORK_DIR=""
VARSCAN_TMP_DIR=""
VARSCAN_PILEUP_DIR=""
VARSCAN_OUTPUT_DIR=""
MONOVAR_OUTPUT_DIR=""

# Caller-specific installations and resources.
MONOVAR_SCRIPT=""
SCOMATIC_DIR=""
SCOMATIC_OUTPUT_ROOT=""
SCOMATIC_EDITING_FILE=""
SCOMATIC_PON_FILE=""
# The source analysis record skipped this stage and reused existing split BAMs.
# Set to 1 for a fresh run from INPUT_BAM and CELL_TYPE_TSV.
SCOMATIC_RUN_SPLIT="0"

MONOPOGEN_DIR=""
MONOPOGEN_APPS_DIR=""
MONOPOGEN_PANEL_DIR=""
MONOPOGEN_MAKE_CB_SCRIPT=""
# Alternatively, provide an already generated and verified CB.csv file.
MONOPOGEN_CB_CSV=""
MONOPOGEN_OUTPUT_ROOT=""
MONOPOGEN_PANEL_PREFIX="CCDG_14151_B01_GRM_WGS_2020-08-05_"
MONOPOGEN_PANEL_SUFFIX=".filtered.shapeit2-duohmm-phased.vcf.gz"

# Parallelism defaults retained from the analysis scripts.
MONOPOGEN_PREPROCESS_THREADS="48"
MONOPOGEN_FILTER_INDEX_JOBS="64"
MONOPOGEN_GERMLINE_THREADS="32"
MONOPOGEN_FEATUREINFO_JOBS="32"
MONOPOGEN_CELLSCAN_JOBS="24"
MONOPOGEN_LDREFINEMENT_JOBS="12"
