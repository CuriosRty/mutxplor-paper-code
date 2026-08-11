#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_BENCHMARK_CONFIG:-${script_dir}/config.sh}"
if [[ -r "${config_file}" ]]; then
  # shellcheck source=/dev/null
  source "${config_file}"
fi

sample_id="${1:?Usage: 02_varscan_preprocess.sh SAMPLE_ID INPUT_FASTQ_GZ [WORK_DIR] [PILEUP_OUT]}"
input_fastq="${2:?Usage: 02_varscan_preprocess.sh SAMPLE_ID INPUT_FASTQ_GZ [WORK_DIR] [PILEUP_OUT]}"
work_dir="${3:-${VARSCAN_WORK_DIR:-}}"

: "${GATK_REF_FASTA:?Set GATK_REF_FASTA in config.sh or the environment}"
: "${work_dir:?Provide WORK_DIR or set VARSCAN_WORK_DIR}"

tmp_dir="${VARSCAN_TMP_DIR:-${work_dir}/tmp}"
if [[ $# -ge 4 ]]; then
  pileup_out="$4"
else
  : "${VARSCAN_PILEUP_DIR:?Provide PILEUP_OUT or set VARSCAN_PILEUP_DIR}"
  pileup_out="${VARSCAN_PILEUP_DIR}/${sample_id}.pileup"
fi

bwa_bin="${BWA_BIN:-bwa}"
samtools_bin="${SAMTOOLS_BIN:-samtools}"
gatk_bin="${GATK_BIN:-gatk}"

mkdir -p "${work_dir}" "${tmp_dir}" "$(dirname -- "${pileup_out}")"

"${bwa_bin}" mem -t 16 -M \
  -R "@RG\tID:QS${sample_id}\tLB:QS${sample_id}\tSM:${sample_id}\tPL:ILLUMINA" \
  "${GATK_REF_FASTA}" "${input_fastq}" \
  | "${samtools_bin}" view -S -b - > "${work_dir}/${sample_id}.align.sam"

"${samtools_bin}" fixmate -@ 16 -O bam \
  "${work_dir}/${sample_id}.align.sam" \
  "${work_dir}/${sample_id}.fixmate.bam"
"${samtools_bin}" sort -@ 16 -O bam \
  -o "${work_dir}/${sample_id}.sorted.bam" \
  -T "${tmp_dir}" \
  "${work_dir}/${sample_id}.fixmate.bam"

rm -f -- "${work_dir}/${sample_id}.fixmate.bam"

"${gatk_bin}" MarkDuplicates \
  -I "${work_dir}/${sample_id}.sorted.bam" \
  -O "${work_dir}/${sample_id}.dedup.bam" \
  -M "${work_dir}/${sample_id}_metrics.txt" \
  --TMP_DIR "${tmp_dir}"
"${samtools_bin}" index -@ 16 "${work_dir}/${sample_id}.dedup.bam"

"${samtools_bin}" mpileup -q 1 \
  -f "${GATK_REF_FASTA}" \
  "${work_dir}/${sample_id}.dedup.bam" \
  --output "${pileup_out}"

