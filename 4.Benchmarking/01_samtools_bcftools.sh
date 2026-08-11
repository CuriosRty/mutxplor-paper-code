#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

sample_id="${1:?Usage: 01_samtools_bcftools.sh SAMPLE_ID INPUT_BAM [OUTPUT_DIR]}"
input_bam="${2:?Usage: 01_samtools_bcftools.sh SAMPLE_ID INPUT_BAM [OUTPUT_DIR]}"
output_dir="${3:-${BCFTOOLS_OUTPUT_DIR:-}}"

: "${GATK_REF_FASTA:?Set GATK_REF_FASTA in config.sh or the environment}"
: "${output_dir:?Provide OUTPUT_DIR or set BCFTOOLS_OUTPUT_DIR}"

bcftools_bin="${BCFTOOLS_BIN:-bcftools}"
mkdir -p "${output_dir}"

echo "Processing sample: ${sample_id}" | tee -a "${output_dir}/${sample_id}_log.txt"
"${bcftools_bin}" mpileup -f "${GATK_REF_FASTA}" "${input_bam}" \
  | "${bcftools_bin}" call --threads 8 -vmO z -o "${output_dir}/${sample_id}.vcf.gz"

