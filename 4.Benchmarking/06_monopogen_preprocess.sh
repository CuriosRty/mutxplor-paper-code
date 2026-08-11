#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

input_bam="${1:?Usage: 06_monopogen_preprocess.sh INPUT_BAM FILTERED_MATRIX_DIR_OR_DASH [RUN_DIR] [SAMPLE_LABEL]}"
filtered_matrix_dir="${2:?Usage: 06_monopogen_preprocess.sh INPUT_BAM FILTERED_MATRIX_DIR_OR_DASH [RUN_DIR] [SAMPLE_LABEL]}"

: "${MONOPOGEN_DIR:?Set MONOPOGEN_DIR in config.sh or the environment}"
: "${SCRNA_REF_FASTA:?Set SCRNA_REF_FASTA in config.sh or the environment}"
: "${MONOPOGEN_PANEL_DIR:?Set MONOPOGEN_PANEL_DIR in config.sh or the environment}"
: "${MONOPOGEN_OUTPUT_ROOT:?Set MONOPOGEN_OUTPUT_ROOT in config.sh or the environment}"

python_bin="${PYTHON_BIN:-python}"
apps_dir="${MONOPOGEN_APPS_DIR:-${MONOPOGEN_DIR}/apps}"
panel_dir="${MONOPOGEN_PANEL_DIR%/}/"
panel_prefix="${MONOPOGEN_PANEL_PREFIX:-CCDG_14151_B01_GRM_WGS_2020-08-05_}"
panel_suffix="${MONOPOGEN_PANEL_SUFFIX:-.filtered.shapeit2-duohmm-phased.vcf.gz}"
preprocess_threads="${MONOPOGEN_PREPROCESS_THREADS:-48}"
filter_index_jobs="${MONOPOGEN_FILTER_INDEX_JOBS:-64}"

run_id="$(date +%F_%H%M%S)"
out_dir="${3:-${MONOPOGEN_OUTPUT_ROOT}/run_${run_id}}"
sample_label="${4:-sample}"
log_dir="${out_dir}/logs"
ref_fai="${SCRNA_REF_FASTA}.fai"

mkdir -p "${MONOPOGEN_OUTPUT_ROOT}" "${out_dir}" "${log_dir}"
ulimit -n 65535 || true
export LD_LIBRARY_PATH="${LD_LIBRARY_PATH:-}:${apps_dir}"

echo "[INFO] OUT=${out_dir}"
printf '%s\n' "${out_dir}" > "${MONOPOGEN_OUTPUT_ROOT}/LATEST_RUN"

[[ -d "${MONOPOGEN_DIR}" ]] || { echo "[ERROR] Monopogen not found: ${MONOPOGEN_DIR}" >&2; exit 1; }
[[ -x "${apps_dir}/samtools" ]] || { echo "[ERROR] apps/samtools missing" >&2; exit 1; }
[[ -s "${input_bam}" ]] || { echo "[ERROR] BAM not found: ${input_bam}" >&2; exit 1; }
[[ -s "${SCRNA_REF_FASTA}" && -s "${ref_fai}" ]] || { echo "[ERROR] REF/FAI missing" >&2; exit 1; }
[[ -d "${panel_dir}" ]] || { echo "[ERROR] PANEL dir missing: ${panel_dir}" >&2; exit 1; }

[[ -s "${panel_dir}${panel_prefix}chr22${panel_suffix}" ]] || {
  echo "[ERROR] panel chr22 not found: ${panel_dir}${panel_prefix}chr22${panel_suffix}" >&2
  exit 1
}

printf '%s,%s\n' "${sample_label}" "${input_bam}" > "${out_dir}/bam.lst"

[[ -s "${input_bam}.bai" ]] || "${apps_dir}/samtools" index "${input_bam}"

if [[ -n "${MONOPOGEN_CB_CSV:-}" ]]; then
  [[ -s "${MONOPOGEN_CB_CSV}" ]] || { echo "[ERROR] MONOPOGEN_CB_CSV not found" >&2; exit 1; }
  cp -- "${MONOPOGEN_CB_CSV}" "${out_dir}/CB.csv"
  echo "[INFO] copied pre-generated CB.csv"
else
  [[ -d "${filtered_matrix_dir}" ]] || { echo "[ERROR] filtered matrix directory not found" >&2; exit 1; }
  [[ -x "${MONOPOGEN_MAKE_CB_SCRIPT:-}" ]] || {
    echo "[ERROR] provide MONOPOGEN_MAKE_CB_SCRIPT or MONOPOGEN_CB_CSV" >&2
    exit 1
  }
  echo "[INFO] make_CB (all cells)..."
  bash "${MONOPOGEN_MAKE_CB_SCRIPT}" "${filtered_matrix_dir}" "${out_dir}" 0 \
    2>&1 | tee "${log_dir}/make_CB.log"
fi
[[ -s "${out_dir}/CB.csv" ]] || { echo "[ERROR] Missing ${out_dir}/CB.csv" >&2; exit 1; }

echo "[INFO] preProcess..."
"${python_bin}" "${MONOPOGEN_DIR}/src/Monopogen.py" preProcess \
  -b "${out_dir}/bam.lst" -o "${out_dir}" -a "${apps_dir}" -t "${preprocess_threads}" \
  2>&1 | tee "${log_dir}/preProcess.log"

echo "[INFO] index filtered BAMs..."
find "${out_dir}/Bam" -name '*.filter.bam' -type f -print0 \
  | xargs -0 -r -n 1 -P "${filter_index_jobs}" "${apps_dir}/samtools" index \
  2>&1 | tee "${log_dir}/index_filter_bam.log"

echo "[INFO] build final region.lst (chr1-22, panel-exists)..."
ls "${out_dir}/Bam"/chr*.filter.bam.lst 2>/dev/null \
  | sed -E 's#.*/##; s/\.filter\.bam\.lst$//' \
  | grep -E '^chr[0-9]+$' \
  | awk '{n=substr($1,4)+0; if(n>=1 && n<=22) printf("%03d\t%s\n", n, $1)}' \
  | sort -n | cut -f2 > "${out_dir}/region.from.preprocess.autosomes.lst"

: > "${out_dir}/region.lst"
while read -r chromosome; do
  panel_vcf="${panel_dir}${panel_prefix}${chromosome}${panel_suffix}"
  if [[ -s "${panel_vcf}" ]]; then
    echo "${chromosome}" >> "${out_dir}/region.lst"
    [[ -s "${panel_vcf}.tbi" ]] || "${apps_dir}/tabix" -p vcf "${panel_vcf}" || true
  else
    echo "[WARN] drop ${chromosome} (missing panel): ${panel_vcf}"
  fi
done < "${out_dir}/region.from.preprocess.autosomes.lst"

echo "[INFO] region.lst lines=$(wc -l < "${out_dir}/region.lst")"
head "${out_dir}/region.lst"
tail "${out_dir}/region.lst"
echo "[DONE] preprocess prepared. OUT=${out_dir}"
