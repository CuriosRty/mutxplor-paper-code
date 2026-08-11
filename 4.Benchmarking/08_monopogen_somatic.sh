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

OUT="${1:-}"
if [[ -z "${OUT}" ]]; then
  : "${MONOPOGEN_OUTPUT_ROOT:?Provide RUN_DIR or set MONOPOGEN_OUTPUT_ROOT}"
  latest_run_file="${MONOPOGEN_OUTPUT_ROOT}/LATEST_RUN"
  [[ -s "${latest_run_file}" ]] || { echo "[ERROR] Missing ${latest_run_file}" >&2; exit 1; }
  OUT="$(<"${latest_run_file}")"
fi

MONO="${MONOPOGEN_DIR}"
APPS="${MONOPOGEN_APPS_DIR:-${MONO}/apps}"
REF="${SCRNA_REF_FASTA}"
LOG_DIR="${OUT}/logs"
PYTHON_BIN="${PYTHON_BIN:-python}"
r_bin="${R_BIN:-R}"

SOM_FI_P="${MONOPOGEN_FEATUREINFO_JOBS:-32}"
SOM_SCAN_P="${MONOPOGEN_CELLSCAN_JOBS:-24}"
SOM_LD_P="${MONOPOGEN_LDREFINEMENT_JOBS:-12}"

mkdir -p "${LOG_DIR}"
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:${APPS}"
ulimit -n 65535 || true

[[ -s "${OUT}/region.lst" ]] || { echo "[ERROR] Missing ${OUT}/region.lst (run preprocess first)" >&2; exit 1; }
[[ -s "${OUT}/CB.csv" ]] || { echo "[ERROR] Missing ${OUT}/CB.csv (run preprocess first)" >&2; exit 1; }

if ! "${r_bin}" -q -e 'pkgs<-c("reshape2","data.table","ggplot2"); miss<-pkgs[!sapply(pkgs, requireNamespace, quietly=TRUE)]; if(length(miss)){quit(status=2)}' >/dev/null; then
  echo "[ERROR] Install R packages reshape2, data.table, and ggplot2 before running this stage" >&2
  exit 1
fi

run_one() {
  local step="$1"
  local chromosome="$2"
  local temp_file
  local status
  temp_file="$(mktemp)"
  echo "${chromosome}" > "${temp_file}"
  set +e
  "${PYTHON_BIN}" "${MONO}/src/Monopogen.py" somatic \
    -a "${APPS}" -r "${temp_file}" -t 1 \
    -i "${OUT}" -l "${OUT}/CB.csv" -s "${step}" -g "${REF}" \
    > "${LOG_DIR}/somatic_${step}.${chromosome}.log" 2>&1
  status=$?
  set -e
  rm -f -- "${temp_file}"
  return "${status}"
}

export -f run_one
export MONO APPS OUT REF LOG_DIR PYTHON_BIN

CHRS="$(<"${OUT}/region.lst")"

echo "[INFO] OUT=${OUT}"
echo "[INFO] somatic featureInfo P=${SOM_FI_P}"
printf '%s\n' ${CHRS} | xargs -I{} -P "${SOM_FI_P}" bash -lc 'run_one featureInfo "{}"'

echo "[INFO] somatic cellScan P=${SOM_SCAN_P}"
printf '%s\n' ${CHRS} | xargs -I{} -P "${SOM_SCAN_P}" bash -lc 'run_one cellScan "{}"'

echo "[INFO] somatic LDrefinement P=${SOM_LD_P}"
printf '%s\n' ${CHRS} | xargs -I{} -P "${SOM_LD_P}" bash -lc 'run_one LDrefinement "{}"'

echo "[DONE] somatic finished."

