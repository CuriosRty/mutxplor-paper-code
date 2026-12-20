#!/usr/bin/env bash
# MutXplor v1.1.0: run one sample in order, using the v1.0 inference model.
set -euo pipefail
here="$(cd -- "$(dirname -- "$0")" && pwd)"
: "${MUTXPLOR_MODE:=fast}"
: "${MUTXPLOR_SAMPLE_ID:=Example}"
: "${MUTXPLOR_BAM:=}"
: "${MUTXPLOR_CELL_METADATA:=}"
: "${MUTXPLOR_RNA_EDITING:=}"
: "${MUTXPLOR_PON_VCF:=}"
: "${MUTXPLOR_TRIPLE_FILE:=$here/Script/Triple.csv}"
: "${MUTXPLOR_NPROCS:=8}"
: "${MUTXPLOR_STOP_AFTER:=4}"
: "${MUTXPLOR_BED:=}"
: "${MUTXPLOR_CACHE:=}"
: "${MUTXPLOR_PRE_PYTHON:=}"
: "${MUTXPLOR_INFERENCE_PYTHON:=}"
: "${MUTXPLOR_PRE_ENV:=MutXplor-Pre}"
: "${MUTXPLOR_INFERENCE_ENV:=MutXplor-Inference}"
mode="$MUTXPLOR_MODE"
id="$MUTXPLOR_SAMPLE_ID"
out="${MUTXPLOR_OUTPUT_DIR:?Set MUTXPLOR_OUTPUT_DIR to a new output directory}"
bam="${MUTXPLOR_BAM:-$here/test_data/$id.scrnaseq.bam}"
meta="${MUTXPLOR_CELL_METADATA:-$here/test_data/$id.cell_barcode_annotations.tsv}"
ref="${MUTXPLOR_REF_FASTA:?Set MUTXPLOR_REF_FASTA to the matching reference FASTA}"
edit="$MUTXPLOR_RNA_EDITING"
pon="$MUTXPLOR_PON_VCF"
triple="$MUTXPLOR_TRIPLE_FILE"
cores="$MUTXPLOR_NPROCS"
stop="$MUTXPLOR_STOP_AFTER"
case "$mode" in
 base) s1="$here/Script/S1_FilterOnlyBGO.py"; s2="$here/Script/S2_Main_ATCG_V3.py"; s3="$here/Script/S3_FeatureSup_V3.1.py" ;;
 fast) s1="$here/Script/fast/S1_exact.py"; s2="$here/Script/fast/S2_exact.py"; s3="$here/Script/fast/S3_exact.py" ;;
 *) echo 'MUTXPLOR_MODE must be fast or base' >&2; exit 2 ;;
esac
[[ "$id" =~ ^[a-zA-Z0-9_.-]+$ && "$cores" =~ ^[1-9][0-9]*$ && "$stop" =~ ^[234]$ ]] || exit 2
echo "MutXplor v1.1.0 | sample=$id mode=$mode workers=$cores through=S$stop"
extra=()
cache=()
if [[ -n "$MUTXPLOR_BED" ]]; then
    [[ -r "$MUTXPLOR_BED" ]] || { echo "Cannot read BED file: $MUTXPLOR_BED" >&2; exit 2; }
    extra+=(--bed "$MUTXPLOR_BED")
fi
if [[ "$mode" == fast && -n "$MUTXPLOR_CACHE" ]]; then
    s3="$here/Script/fast/S3_indexed.py"
    cache+=(--cache "$MUTXPLOR_CACHE")
fi
[[ -r "$ref" && -r "$ref.fai" && -r "$bam" && -r "$meta" ]] || { echo "Missing BAM, metadata or FASTA / FAI" >&2; exit 2; }
if [[ "$stop" != 2 ]]; then
    [[ -r "$edit" && -r "$pon" && -r "$triple" ]] || { echo 'Set the two references and Triple.csv' >&2; exit 2; }
fi
if [[ -n "$MUTXPLOR_PRE_PYTHON" ]]; then
    py="$MUTXPLOR_PRE_PYTHON"
else
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$MUTXPLOR_PRE_ENV"
    py=python
fi
mkdir -p -- "$(dirname -- "$out")"
mkdir -- "$out" || { echo 'Choose a NEW output directory per sample and run' >&2; exit 2; }
mkdir -- "$out/Step1" "$out/Step2" "$out/Step2tmp"
"$py" "$s1" --bam "$bam" --meta "$meta" --id "$id" --max_nM 5 --max_NH 1 --min_MQ 255 --type E --n_trim 10 --outdir "$out/Step1"
"$py" "$s2" --bam "$out/Step1/$id.filtered.bam" --id "$id" --ref "$ref" --chrom all --Cell_Cate "$meta" --out_folder "$out/Step2" --min_bq 20 --min_dp 1 --tmp_dir "$out/Step2tmp" --nprocs "$cores" "${extra[@]}"
[[ -s "$out/Step2/${id}_Tumor_Mut01.json" ]] || { echo "Step 2 returned no candidate JSON" >&2; exit 1; }
[[ "$stop" == 2 ]] && exit 0
mkdir -- "$out/Step3"
features="$out/Step3/${id}_Final.csv"
"$py" "$s3" -i "$out/Step2/${id}_Tumor_Mut01.json" -o "$features" -s "$id" --vccmin 3 --vdpmin 3 --edit "$edit" --pon "$pon" --triple "$triple" "${cache[@]}"
[[ "$stop" == 3 ]] && exit 0
if [[ -n "$MUTXPLOR_INFERENCE_PYTHON" ]]; then
    py="$MUTXPLOR_INFERENCE_PYTHON"
    if [[ "$py" == */* && "$py" != /* ]]; then py="$PWD/$py"; fi
else
    source "$(conda info --base)/etc/profile.d/conda.sh"
    conda activate "$MUTXPLOR_INFERENCE_ENV"
    py=python
fi
mkdir -- "$out/Step4"
features="$(realpath "$features")"
cd -- "$out/Step4"
"$py" "$here/Script/S4_MutXplorModelCalling.py" -m "$here/Script" -n MutXplor_model_v1.0 -i "$features" -o .
