#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

sample_id="${1:?Usage: 03_varscan_call.sh SAMPLE_ID NORMAL_PILEUP TUMOR_PILEUP [OUTPUT_PREFIX]}"
normal_pileup="${2:?Usage: 03_varscan_call.sh SAMPLE_ID NORMAL_PILEUP TUMOR_PILEUP [OUTPUT_PREFIX]}"
tumor_pileup="${3:?Usage: 03_varscan_call.sh SAMPLE_ID NORMAL_PILEUP TUMOR_PILEUP [OUTPUT_PREFIX]}"

if [[ $# -ge 4 ]]; then
  output_prefix="$4"
else
  : "${VARSCAN_OUTPUT_DIR:?Provide OUTPUT_PREFIX or set VARSCAN_OUTPUT_DIR}"
  output_prefix="${VARSCAN_OUTPUT_DIR}/${sample_id}.mut"
fi

varscan_bin="${VARSCAN_BIN:-varscan}"
mkdir -p "$(dirname -- "${output_prefix}")"

"${varscan_bin}" somatic "${normal_pileup}" "${tumor_pileup}" "${output_prefix}"

