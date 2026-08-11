#!/usr/bin/env bash
set -euo pipefail

if [[ $# -lt 4 ]]; then
  echo "Usage: $0 COHORT TUMOR_ID NORMAL_ID SAMPLE_ID" >&2
  exit 2
fi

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

: "${SINGLECELL_DATA_ROOT:?Set SINGLECELL_DATA_ROOT in config.sh}"
: "${GRCH38_FASTA:?Set GRCH38_FASTA in config.sh}"
: "${WGS_CALLING_REGIONS:?Set WGS_CALLING_REGIONS in config.sh}"
: "${EXAC_COMMON_VCF:?Set EXAC_COMMON_VCF in config.sh}"
: "${BWA_MEM_INDEX_IMAGE:?Set BWA_MEM_INDEX_IMAGE in config.sh}"

cohort=$1
tumor=$2
normal=$3
sample=$4
GATK="${GATK_BIN:-gatk}"
ref="$GRCH38_FASTA"
datapath="$SINGLECELL_DATA_ROOT/WES/$cohort/SNP"
target_list="$WGS_CALLING_REGIONS"
exon_snp="$EXAC_COMMON_VCF"
tmpdir="$datapath/temp"
JAVAOPT="-Xms16g -Xmx32g" 
output_path="$datapath/gatk/$sample"
mkdir -p "$output_path"

mkdir -p $tmpdir
cd  $output_path


echo ${output_path}/${sample}_scomatic_1.vcf.gz >${output_path}/${sample}_vcf.list
for i in {2..8}
do
	echo ${output_path}/${sample}_scomatic_${i}.vcf.gz >>${output_path}/${sample}_vcf.list
done

echo ${output_path}"/"${sample}"_m2_1.bam" >${output_path}/${sample}_bam.list
for i in {2..8}
do 
	echo ${output_path}"/"${sample}"_m2_"${i}".bam" >>${output_path}/${sample}_bam.list
done

echo ${output_path}/${sample}_scomatic.vcf.gz

${GATK} --java-options "$JAVAOPT" MergeVcfs  -I $output_path/${sample}_vcf.list  -O ${output_path}/${sample}_scomatic.vcf.gz --TMP_DIR  $tmpdir
${GATK} --java-options "$JAVAOPT" SelectVariants  -R $ref -V ${output_path}/${sample}_scomatic.vcf.gz -select-type SNP -O ${output_path}/${sample}_scomatic.SNV.vcf.gz

${GATK} --java-options "$JAVAOPT" GatherBamFiles -I $output_path/${sample}_bam.list  -R $ref -O ${output_path}/${sample}_m2_raw.bam --TMP_DIR $tmpdir
${GATK} --java-options "$JAVAOPT" SortSam -R $ref -I $output_path/${sample}_m2_raw.bam -O  ${output_path}/${sample}_m2.bam -SORT_ORDER coordinate -VALIDATION_STRINGENCY LENIENT --TMP_DIR $tmpdir

rm ${output_path}/${sample}_m2_raw.bam

${GATK} --java-options "$JAVAOPT" BuildBamIndex -I ${output_path}/${sample}_m2.bam -VALIDATION_STRINGENCY LENIENT --TMP_DIR $tmpdir

f1r2_list=""
for i in {1..8}; do
    f1r2_list="${f1r2_list} -I ${output_path}/${sample}_f1r2_${i}.tar.gz"
done

JAVAOPT="-Xms4g -Xmx120g"
${GATK} --java-options "$JAVAOPT" LearnReadOrientationModel  ${f1r2_list} -O ${output_path}/${sample}.artifact.tar.gz

${GATK}	--java-options "$JAVAOPT" GetPileupSummaries  -R ${ref} -I ${datapath}/${2}.strelka.BQSR.bam -L $target_list -V $exon_snp -O ${output_path}/${sample}_tumor_getpileupsummaries.table
${GATK} --java-options "$JAVAOPT" GetPileupSummaries -R ${ref} -I ${datapath}/${3}.strelka.BQSR.bam -L $target_list -V $exon_snp -O ${output_path}/${sample}_normal_getpileupsummaries.table
${GATK} --java-options "$JAVAOPT" CalculateContamination -I ${output_path}/${sample}_tumor_getpileupsummaries.table -O ${output_path}/${sample}_calculatecontamination.table --tumor-segmentation  ${output_path}/${sample}_segments.table --matched-normal ${output_path}/${sample}_normal_getpileupsummaries.table --tmp-dir $tmpdir

stats_list=""
for i in {1..8}; do
    stats_list="${stats_list} -stats ${output_path}/${sample}_scomatic_${i}.vcf.gz.stats"
done

${GATK}  --java-options "$JAVAOPT" MergeMutectStats ${stats_list} -O ${output_path}/${sample}_somatic.vcf.gz.stats

${GATK} --java-options "$JAVAOPT" FilterMutectCalls -R ${ref} -V ${output_path}/${sample}_scomatic.vcf.gz --stats ${output_path}/${sample}_somatic.vcf.gz.stats --filtering-stats ${output_path}/${sample}_f1_somatic.vcf.gz.stats --tumor-segmentation  ${output_path}/${sample}_segments.table --contamination-table ${output_path}/${sample}_calculatecontamination.table --ob-priors ${output_path}/${sample}.artifact.tar.gz -O ${output_path}/${sample}_f1_scomatic.vcf.gz --tmp-dir $tmpdir

${GATK} --java-options "$JAVAOPT" FilterAlignmentArtifacts -R $ref --bwa-mem-index-image "$BWA_MEM_INDEX_IMAGE" -V ${output_path}/${sample}_f1_scomatic.vcf.gz -I ${output_path}/${sample}_m2.bam -O ${output_path}/${sample}_final.vcf.gz --tmp-dir $tmpdir
${GATK} --java-options "$JAVAOPT" SelectVariants  -R $ref -V ${output_path}/${sample}_final.vcf.gz -select-type SNP -O ${output_path}/${sample}_final.SNV.vcf.gz

