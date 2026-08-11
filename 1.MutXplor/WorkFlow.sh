#!/usr/bin/env bash
set -euo pipefail

# =====================================================
# MutXplor example workflow
# Detect somatic mutations from single-cell RNA-seq data
# =====================================================
#
# External reference resources are intentionally not distributed with this
# repository. Set these environment variables before running this script:
#   MUTXPLOR_REF_FASTA      GRCh38 FASTA (with a matching .fai index)
#   MUTXPLOR_RNA_EDITING    hg38 RNA-editing sites as tab-delimited chrom/pos
#   MUTXPLOR_PON_VCF        hg38 Panel of Normals in VCF format

if ! command -v conda >/dev/null 2>&1; then
  echo "Error: conda is required but was not found on PATH." >&2
  exit 2
fi

conda_base="$(conda info --base)"
# shellcheck source=/dev/null
source "$conda_base/etc/profile.d/conda.sh"

pre_env="${MUTXPLOR_PRE_ENV:-MutXplor-Pre}"
inference_env="${MUTXPLOR_INFERENCE_ENV:-MutXplor-Inference}"
conda activate "$pre_env"

# Global configuration
script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
basefolder="${MUTXPLOR_ROOT:-$script_dir}"
outputdir="${MUTXPLOR_OUTPUT_DIR:-$basefolder/test_data/test_run}"
refgenome="${MUTXPLOR_REF_FASTA:?Set MUTXPLOR_REF_FASTA to a GRCh38 FASTA file}"
rna_editing="${MUTXPLOR_RNA_EDITING:?Set MUTXPLOR_RNA_EDITING to the hg38 RNA-editing-site file}"
pon_vcf="${MUTXPLOR_PON_VCF:?Set MUTXPLOR_PON_VCF to the hg38 PON VCF file}"
triple_file="${MUTXPLOR_TRIPLE_FILE:-$basefolder/Script/Triple.csv}"
sampleid="${MUTXPLOR_SAMPLE_ID:-Example}"

# Input files
bam_input="${MUTXPLOR_BAM:-$basefolder/test_data/${sampleid}.scrnaseq.bam}"
cellmeta="${MUTXPLOR_CELL_METADATA:-$basefolder/test_data/${sampleid}.cell_barcode_annotations.tsv}"

for required_file in "$refgenome" "$rna_editing" "$pon_vcf" "$triple_file" "$bam_input" "$cellmeta"; do
  if [[ ! -r "$required_file" ]]; then
    echo "Error: required input is not readable: $required_file" >&2
    exit 2
  fi
done

# Output paths
step1_out="$outputdir/Step1"
step2_out="$outputdir/Step2"
step2_tmp="$outputdir/Step2tmp"
step3_out="$outputdir/Step3"
mkdir -p "$step1_out" "$step2_out" "$step2_tmp" "$step3_out"

# Step 1: low-quality read filtering
echo "=== Step 1: Filtering BAM file ==="
python "$basefolder/Script/S1_FilterOnlyBGO.py" \
  --bam "$bam_input" \
  --meta "$cellmeta" \
  --id "$sampleid" \
  --max_nM 5 \
  --max_NH 1 \
  --min_MQ 255 \
  --type E \
  --n_trim 10 \
  --outdir "$step1_out"

filtered_bam="$step1_out/${sampleid}.filtered.bam"

# Step 2: candidate-variant and basic-feature extraction
echo "=== Step 2: ATCG base counting ==="
python "$basefolder/Script/S2_Main_ATCG_V3.py" \
  --bam "$filtered_bam" \
  --id "$sampleid" \
  --ref "$refgenome" \
  --chrom all \
  --Cell_Cate "$cellmeta" \
  --out_folder "$step2_out" \
  --min_bq 20 \
  --min_dp 1 \
  --tmp_dir "$step2_tmp" \
  --nprocs 8

json_input="$step2_out/${sampleid}_Tumor_Mut01.json"
csv_output="$step3_out/${sampleid}_Final.csv"

# Step 3: feature supplementation and engineering
echo "=== Step 3: Feature extraction ==="
python "$basefolder/Script/S3_FeatureSup_V3.1.py" \
  -i "$json_input" \
  -o "$csv_output" \
  -s "$sampleid" \
  --vccmin 3 \
  --vdpmin 3 \
  --edit "$rna_editing" \
  --pon "$pon_vcf" \
  --triple "$triple_file"

# Step 4: model-based mutation prediction
conda activate "$inference_env"
echo "=== Step 4: Mutation prediction using trained model ==="
model_dir="$basefolder/Script"
model_name="${MUTXPLOR_MODEL_NAME:-MutXplor_model_v1.0}"
step4_out="$outputdir/Step4"
mkdir -p "$step4_out"

python "$basefolder/Script/S4_MutXplorModelCalling.py" \
  -m "$model_dir" \
  -n "$model_name" \
  -i "$csv_output" \
  -o "$step4_out"

echo "Prediction complete. Results saved in: $step4_out"
echo "=== Pipeline completed successfully ==="
