#!/usr/bin/env bash
set -euo pipefail

script_dir="$(cd -- "$(dirname -- "${BASH_SOURCE[0]}")" && pwd)"
config_file="${MUTXPLOR_WES_CONFIG:-$script_dir/config.sh}"
if [[ ! -r "$config_file" ]]; then
  echo "Error: copy config.example.sh to config.sh and provide local paths." >&2
  exit 2
fi
# shellcheck source=/dev/null
source "$config_file"

if [[ -n "${CONDA_SH:-}" ]]; then
  # shellcheck source=/dev/null
  source "$CONDA_SH"
  conda activate "${WES_CONDA_ENV:-SNV}"
fi

: "${WES_RAW_DATA_DIR:?Set WES_RAW_DATA_DIR in config.sh}"
: "${WES_OUTPUT_DIR:?Set WES_OUTPUT_DIR in config.sh}"
: "${WES_TMP_DIR:?Set WES_TMP_DIR in config.sh}"
: "${GRCH38_FASTA:?Set GRCH38_FASTA in config.sh}"
: "${KNOWN_SNPS_VCF:?Set KNOWN_SNPS_VCF in config.sh}"

rawdata_path="$WES_RAW_DATA_DIR"
output_path="$WES_OUTPUT_DIR"
tmpdir="$WES_TMP_DIR"
ref="$GRCH38_FASTA"
known="$KNOWN_SNPS_VCF"
bwa="${BWA_BIN:-bwa}"
samtools="${SAMTOOLS_BIN:-samtools}"
GATK="${GATK_BIN:-gatk}"

mkdir -p "$output_path" "$tmpdir"

#${samtools} sort -n  -O bam -o  ${output_path}/${1}.sort.bam  -T ${tmpdir}  ${output_path}/${1}.bam
#${samtools} view -b -f 2 ${output_path}/${1}.sort.bam  > ${output_path}/${1}.paired.bam
#${samtools} fastq -1 ${output_path}/${1}_R1.fastq.gz -2 ${output_path}/${1}_R2.fastq.gz ${output_path}/${1}.paired.bam

#bwa alignment 
${bwa} mem -t 8 -M -R "@RG\tID:QS${1}\tLB:QS${1}\tSM:${1}\tPL:ILLUMINA" ${ref}  ${rawdata_path}/${1}/*_R1.fastq.gz  ${rawdata_path}/${1}/*_R2.fastq.gz| ${samtools} view -S -b -  > ${output_path}/${1}.align.sam


${samtools} fixmate -O bam ${output_path}/${1}.align.sam  ${output_path}/${1}.fixmate.bam 
${samtools} sort -O bam -o ${output_path}/${1}.sorted.bam -T ${tmpdir}  ${output_path}/${1}.fixmate.bam

rm ${output_path}/${1}.align.sam
rm ${output_path}/${1}.fixmate.bam



${GATK} MarkDuplicates -I ${output_path}/${1}.sorted.bam -O ${output_path}/${1}.dedup.bam -M ${output_path}/${1}_metrics.txt --TMP_DIR $tmpdir
${samtools} index -@ 12 ${output_path}/${1}.dedup.bam
rm ${output_path}/${1}.sorted.bam

${GATK} BaseRecalibrator -I ${output_path}/${1}.dedup.bam -R ${ref} --known-sites ${known} -O ${output_path}/${1}.recal_data.table --disable-sequence-dictionary-validation --tmp-dir $tmpdir 
${GATK} ApplyBQSR -R ${ref} -I ${output_path}/${1}.dedup.bam -bqsr ${output_path}/${1}.recal_data.table -O ${output_path}/${1}.BQSR.bam --disable-sequence-dictionary-validation --tmp-dir $tmpdir 

rm ${output_path}/${1}.dedup.bam

${samtools} index -@ 12 ${output_path}/${1}.BQSR.bam
