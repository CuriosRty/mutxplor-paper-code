#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

sample_id="${1:?Usage: 05_scomatic.sh SAMPLE_ID INPUT_BAM CELL_TYPE_TSV [OUTPUT_ROOT]}"
input_bam="${2:?Usage: 05_scomatic.sh SAMPLE_ID INPUT_BAM CELL_TYPE_TSV [OUTPUT_ROOT]}"
cell_type_tsv="${3:?Usage: 05_scomatic.sh SAMPLE_ID INPUT_BAM CELL_TYPE_TSV [OUTPUT_ROOT]}"
output_root="${4:-${SCOMATIC_OUTPUT_ROOT:-}}"

: "${SCOMATIC_DIR:?Set SCOMATIC_DIR in config.sh or the environment}"
: "${SCRNA_REF_FASTA:?Set SCRNA_REF_FASTA in config.sh or the environment}"
: "${output_root:?Provide OUTPUT_ROOT or set SCOMATIC_OUTPUT_ROOT}"

python_bin="${PYTHON_BIN:-python}"
editing_file="${SCOMATIC_EDITING_FILE:-${SCOMATIC_DIR}/RNAediting/AllEditingSites.hg38.txt}"
pon_file="${SCOMATIC_PON_FILE:-${SCOMATIC_DIR}/PoNs/PoN.scRNAseq.hg38.tsv}"
run_split="${SCOMATIC_RUN_SPLIT:-0}"

output_dir="${output_root}/${sample_id}"
output_dir1="${output_dir}/Step1_BamCellTypes"
output_dir2="${output_dir}/Step2_BaseCellCounts"
output_dir3="${output_dir}/Step3_BaseCellCountsMerged"
output_dir4="${output_dir}/Step4_VariantCalling"
mkdir -p "${output_dir1}" "${output_dir2}" "${output_dir3}" "${output_dir4}"

if [[ "${run_split}" == "1" ]]; then
  "${python_bin}" "${SCOMATIC_DIR}/scripts/SplitBam/SplitBamCellTypes.py" \
    --bam "${input_bam}" \
    --meta "${cell_type_tsv}" \
    --id "${sample_id}" \
    --n_trim 5 \
    --max_nM 5 \
    --max_NH 1 \
    --outdir "${output_dir1}"
elif [[ "${run_split}" != "0" ]]; then
  echo "SCOMATIC_RUN_SPLIT must be 0 or 1" >&2
  exit 2
fi

shopt -s nullglob
bam_files=("${output_dir1}"/*.bam)
if [[ ${#bam_files[@]} -eq 0 ]]; then
  echo "No BAM files found in ${output_dir1}" >&2
  exit 1
fi

for bam in "${bam_files[@]}"; do
  cell_type="$(basename -- "${bam}" | awk -F'.' '{print $(NF-1)}')"
  temp_dir="${output_dir2}/temp_${cell_type}"
  mkdir -p "${temp_dir}"
  "${python_bin}" "${SCOMATIC_DIR}/scripts/BaseCellCounter/BaseCellCounter.py" \
    --bam "${bam}" \
    --ref "${SCRNA_REF_FASTA}" \
    --chrom all \
    --out_folder "${output_dir2}" \
    --min_bq 30 \
    --tmp_dir "${temp_dir}" \
    --nprocs 90
  if [[ "${temp_dir}" == "${output_dir2}"/temp_* ]]; then
    rm -rf -- "${temp_dir}"
  fi
done

"${python_bin}" "${SCOMATIC_DIR}/scripts/MergeCounts/MergeBaseCellCounts.py" \
  --tsv_folder "${output_dir2}" \
  --outfile "${output_dir3}/${sample_id}.BaseCellCounts.AllCellTypes.tsv"

"${python_bin}" "${SCOMATIC_DIR}/scripts/BaseCellCalling/BaseCellCalling.step1.py" \
  --infile "${output_dir3}/${sample_id}.BaseCellCounts.AllCellTypes.tsv" \
  --outfile "${output_dir4}/${sample_id}" \
  --ref "${SCRNA_REF_FASTA}"

"${python_bin}" "${SCOMATIC_DIR}/scripts/BaseCellCalling/BaseCellCalling.step2.py" \
  --infile "${output_dir4}/${sample_id}.calling.step1.tsv" \
  --outfile "${output_dir4}/${sample_id}" \
  --editing "${editing_file}" \
  --pon "${pon_file}"
