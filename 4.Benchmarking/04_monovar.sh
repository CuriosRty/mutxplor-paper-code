#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

sample_id="${1:?Usage: 04_monovar.sh SAMPLE_ID BAM_LIST [OUTPUT_VCF]}"
bam_list="${2:?Usage: 04_monovar.sh SAMPLE_ID BAM_LIST [OUTPUT_VCF]}"

: "${GATK_REF_FASTA:?Set GATK_REF_FASTA in config.sh or the environment}"
: "${MONOVAR_SCRIPT:?Set MONOVAR_SCRIPT in config.sh or the environment}"

if [[ $# -ge 3 ]]; then
  output_vcf="$3"
else
  : "${MONOVAR_OUTPUT_DIR:?Provide OUTPUT_VCF or set MONOVAR_OUTPUT_DIR}"
  output_vcf="${MONOVAR_OUTPUT_DIR}/${sample_id}.vcf"
fi

samtools_bin="${SAMTOOLS_BIN:-samtools}"
python_bin="${PYTHON_BIN:-python}"
mkdir -p "$(dirname -- "${output_vcf}")"

"${samtools_bin}" mpileup -BQ0 -d10000 \
  -f "${GATK_REF_FASTA}" -q 40 -b "${bam_list}" \
  | "${python_bin}" "${MONOVAR_SCRIPT}" \
      -p 0.002 -a 0.2 -t 0.05 -m 2 \
      -f "${GATK_REF_FASTA}" -b "${bam_list}" -o "${output_vcf}"

