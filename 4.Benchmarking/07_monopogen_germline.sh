#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

: "${MONOPOGEN_DIR:?Set MONOPOGEN_DIR in config.sh or the environment}"
: "${SCRNA_REF_FASTA:?Set SCRNA_REF_FASTA in config.sh or the environment}"
: "${MONOPOGEN_PANEL_DIR:?Set MONOPOGEN_PANEL_DIR in config.sh or the environment}"

out_dir="${1:-}"
if [[ -z "${out_dir}" ]]; then
  : "${MONOPOGEN_OUTPUT_ROOT:?Provide RUN_DIR or set MONOPOGEN_OUTPUT_ROOT}"
  latest_run_file="${MONOPOGEN_OUTPUT_ROOT}/LATEST_RUN"
  [[ -s "${latest_run_file}" ]] || { echo "[ERROR] Missing ${latest_run_file}" >&2; exit 1; }
  out_dir="$(<"${latest_run_file}")"
fi

python_bin="${PYTHON_BIN:-python}"
apps_dir="${MONOPOGEN_APPS_DIR:-${MONOPOGEN_DIR}/apps}"
panel_dir="${MONOPOGEN_PANEL_DIR%/}/"
germline_threads="${MONOPOGEN_GERMLINE_THREADS:-32}"
log_dir="${out_dir}/logs"
mkdir -p "${log_dir}"

export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:${apps_dir}"

[[ -s "${out_dir}/region.lst" ]] || { echo "[ERROR] Missing ${out_dir}/region.lst (run preprocess first)" >&2; exit 1; }
[[ -s "${out_dir}/bam.lst" ]] || { echo "[ERROR] Missing ${out_dir}/bam.lst (run preprocess first)" >&2; exit 1; }

echo "[INFO] OUT=${out_dir}"
echo "[INFO] germline..."
"${python_bin}" "${MONOPOGEN_DIR}/src/Monopogen.py" germline \
  -a "${apps_dir}" -t "${germline_threads}" \
  -r "${out_dir}/region.lst" \
  -p "${panel_dir}" \
  -g "${SCRNA_REF_FASTA}" \
  -m 3 -s all -o "${out_dir}" \
  2>&1 | tee "${log_dir}/germline.log"

echo "[DONE] germline finished."

