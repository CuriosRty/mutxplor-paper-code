# MutXplor core workflow

This directory contains the four-step MutXplor inference workflow, the bundled trained model, scripts used for model development, and a small scRNA-seq example with reference outputs.

[Return to the repository README](../README.md).

**For accelerated inference**, use the [v1.1.0 guide](FAST.md) and [WorkFlow_exact.sh](WorkFlow_exact.sh). It accepts the same BAM, cell annotations and reference resources and requires a fresh output directory. The commands below describe the original [WorkFlow.sh](WorkFlow.sh) for reproducibility.

## Workflow overview

| Step | Script | Purpose | Main output |
| --- | --- | --- | --- |
| 1 | [S1_FilterOnlyBGO.py](Script/S1_FilterOnlyBGO.py) | Filter reads by cell barcode and alignment-quality tags | `<sample>.filtered.bam`, index, and report |
| 2 | [S2_Main_ATCG_V3.py](Script/S2_Main_ATCG_V3.py) | Count bases by cell group and extract candidate-read features | `<sample>_Tumor_Mut01.json` and supporting JSON files |
| 3 | [S3_FeatureSup_V3.1.py](Script/S3_FeatureSup_V3.1.py) | Remove PoN/RNA-editing sites and engineer model features | `<sample>_Final.csv` |
| 4 | [S4_MutXplorModelCalling.py](Script/S4_MutXplorModelCalling.py) | Apply the bundled PyCaret model | `all_predictions.csv` and `predicted_mutations.csv` |

The [WorkFlow.sh](WorkFlow.sh) wrapper runs these steps in order and switches from the preprocessing environment to the inference environment before Step 4.

## Platform and environment

Linux or WSL is recommended because the supplied wrapper is a Bash script and Step 2 depends on `bedtools` through `pybedtools`. Conda must be available on `PATH`.

The wrapper uses these environment names unless overridden:

- `MutXplor-Pre` for Steps 1-3;
- `MutXplor-Inference` for Step 4.

Core dependencies observed in the current source are:

- preprocessing: Python, `pysam`, `pandas`, `numpy`, `pybedtools`, and `bedtools`;
- inference: Python, `pandas`, and `pycaret`.

The bundled model's serialization metadata records Python 3.11.9, PyCaret 3.3.2, pandas 2.1.4, scikit-learn 1.4.2, NumPy 1.26.4, SciPy 1.11.4, and joblib 1.3.2. Use those versions as the inference compatibility baseline. Repository-level Conda specifications are provided in [`environment-preprocessing.yml`](../environment-preprocessing.yml), [`environment-inference.yml`](../environment-inference.yml), and [`environment-training.yml`](../environment-training.yml).

```bash
conda create -n MutXplor-Pre -c conda-forge -c bioconda \
  python pysam pandas numpy pybedtools bedtools scipy matplotlib seaborn

conda create -n MutXplor-Inference python=3.11.9 pip
conda activate MutXplor-Inference
python -m pip install \
  pycaret==3.3.2 pandas==2.1.4 scikit-learn==1.4.2 \
  numpy==1.26.4 scipy==1.11.4 joblib==1.3.2 xgboost==2.1.0
```

The bundled model is [MutXplor_model_v1.0.pkl](Script/MutXplor_model_v1.0.pkl). Both entry points use this model by default.

## Required inputs

### Coordinate-sorted scRNA-seq BAM

The BAM must be coordinate-sorted, indexed, and aligned to the same GRCh38/hg38 reference used by all external resources. The current workflow reads the following alignment tags:

- `CB`: cell barcode;
- `nM`: mismatch count;
- `NH`: number of reported alignments;
- `RE`: alignment region type, such as `E`, `I`, or `N`;
- `AS`: alignment score.

The wrapper's example settings retain reads with `nM <= 5`, `NH <= 1`, `MAPQ >= 255`, and `RE = E`, then set base qualities to zero for ten bases at both read ends. Reads missing required tags can be filtered out.

The supplied example files are [Example.scrnaseq.bam](test_data/Example.scrnaseq.bam) and [Example.scrnaseq.bam.bai](test_data/Example.scrnaseq.bam.bai).

### Cell-barcode annotations

The annotation file must be tab-delimited and contain these columns:

```text
Index	Cell_type
AAAGCAAGTAAACACA	Tumor
AAAGTAGTCCGTCATC	Normal
```

`Index` contains the cell barcode. A suffix such as `-1` is removed before matching. Step 2 uses the exact `Cell_type` values `Tumor` and `Normal`. Rows labelled `Unsure` are parsed but excluded from candidate counting in the current implementation; other biological labels must first be collapsed into one of the two analysis groups or deliberately excluded.

See [Example.cell_barcode_annotations.tsv](test_data/Example.cell_barcode_annotations.tsv).

### GRCh38/hg38 reference FASTA

Download a GRCh38/hg38 FASTA from the [UCSC Genome Browser hg38 download area](https://hgdownload.soe.ucsc.edu/goldenPath/hg38/bigZips/) and create or obtain its matching `.fai` index.

The manuscript identifies UCSC GRCh38/hg38 as the reference source but does not identify a specific FASTA flavor, patch release, accession, or checksum. Do not silently substitute a standard, latest-patch, or analysis-set FASTA. Select the reference compatible with the BAMs and verify that chromosome names match across the BAM header, FASTA, PoN, and RNA-editing table, including use of the `chr` prefix.

### GATK hg38 Panel of Normals

The study used the GATK public hg38 Panel of Normals generated from 1000 Genomes whole-genome sequencing data. The official GATK resource is documented on the [GATK Panel of Normals page](https://gatk.broadinstitute.org/hc/en-us/articles/360035890631-Panel-of-Normals-PON).

Download both the compressed VCF and its index:

```bash
gcloud storage cp \
  gs://gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz .
gcloud storage cp \
  gs://gatk-best-practices/somatic-hg38/1000g_pon.hg38.vcf.gz.tbi .
```

The Step 3 parser accepts either the downloaded gzip-compressed VCF or a decompressed copy. Preserve the `.tbi` alongside the official download for provenance, although the current parser reads the VCF sequentially and does not query the index:

```bash
export MUTXPLOR_PON_VCF=/absolute/path/to/1000g_pon.hg38.vcf.gz
```

### GRCh38 RNA-editing sites

Step 3 requires a tab-delimited text file. Comment lines may start with `#`; the first two data columns must be:

```text
#chrom	pos
chr1	123456
chr2	234567
```

Positions must be 1-based GRCh38/hg38 coordinates, and chromosome names must match the BAM and FASTA exactly. Additional columns are ignored.

The manuscript cites three source families for known RNA-editing sites:

- [REDIportal: a comprehensive database of A-to-I RNA editing events in humans](https://doi.org/10.1093/nar/gkw767);
- [Tan et al., 2017, Dynamic landscape and regulation of RNA editing in mammals](https://doi.org/10.1038/nature24041);
- [DARNED: a DAtabase of RNa EDiting in humans](https://doi.org/10.1093/bioinformatics/btq285).

The manuscript does not lock an exact merged release, download date, checksum, or hg18/hg19-to-GRCh38 harmonization recipe. This README therefore does not prescribe an invented merge. Users must supply a validated GRCh38-compatible table and record its upstream releases and checksum. Raw files from different genome builds must not be concatenated directly.

The bundled [Triple.csv](Script/Triple.csv) is not the RNA-editing-site file. It is a separate 64-row three-base sequence-context lookup with columns `Sequence` and `Dicar`, used during feature engineering.

## Run the supplied example

Set the three external resource paths and run the wrapper from this directory:

```bash
export MUTXPLOR_REF_FASTA=/absolute/path/to/GRCh38.fa
export MUTXPLOR_RNA_EDITING=/absolute/path/to/rna_editing.hg38.tsv
export MUTXPLOR_PON_VCF=/absolute/path/to/1000g_pon.hg38.vcf.gz

bash WorkFlow.sh
```

The wrapper uses [test_data/Example.scrnaseq.bam](test_data/Example.scrnaseq.bam) and [test_data/Example.cell_barcode_annotations.tsv](test_data/Example.cell_barcode_annotations.tsv) by default. It writes a fresh run to `test_data/test_run/` and does not overwrite the included [reference outputs](test_data/test_output/).

Configuration can be changed with environment variables:

| Variable | Default | Meaning |
| --- | --- | --- |
| `MUTXPLOR_PRE_ENV` | `MutXplor-Pre` | Conda environment for Steps 1-3 |
| `MUTXPLOR_INFERENCE_ENV` | `MutXplor-Inference` | Conda environment for Step 4 |
| `MUTXPLOR_ROOT` | directory containing `WorkFlow.sh` | Core workflow root |
| `MUTXPLOR_OUTPUT_DIR` | `test_data/test_run` | Output directory |
| `MUTXPLOR_REF_FASTA` | required | GRCh38/hg38 FASTA |
| `MUTXPLOR_RNA_EDITING` | required | GRCh38 RNA-editing-site table |
| `MUTXPLOR_PON_VCF` | required | hg38 PoN VCF (`.vcf` or `.vcf.gz`) |
| `MUTXPLOR_TRIPLE_FILE` | `Script/Triple.csv` | Sequence-context lookup |
| `MUTXPLOR_SAMPLE_ID` | `Example` | Sample/output prefix |
| `MUTXPLOR_BAM` | `test_data/<sample>.scrnaseq.bam` | Input BAM |
| `MUTXPLOR_CELL_METADATA` | `test_data/<sample>.cell_barcode_annotations.tsv` | Barcode annotation file |
| `MUTXPLOR_MODEL_NAME` | `MutXplor_model_v1.0` | Model basename without `.pkl` |

For a new sample, the shortest setup is:

```bash
export MUTXPLOR_SAMPLE_ID=Sample01
export MUTXPLOR_BAM=/absolute/path/to/Sample01.bam
export MUTXPLOR_CELL_METADATA=/absolute/path/to/Sample01.cell_types.tsv
export MUTXPLOR_OUTPUT_DIR=/absolute/path/to/Sample01_MutXplor

bash WorkFlow.sh
```

## Manual four-step commands

The wrapper is the recommended entry point. Equivalent commands are shown here for inspection and troubleshooting.

Create the output directories before running the individual scripts:

```bash
mkdir -p \
  test_data/test_run/Step1 \
  test_data/test_run/Step2 \
  test_data/test_run/Step2tmp \
  test_data/test_run/Step3 \
  test_data/test_run/Step4
```

### Step 1: filter the BAM

```bash
python Script/S1_FilterOnlyBGO.py \
  --bam test_data/Example.scrnaseq.bam \
  --meta test_data/Example.cell_barcode_annotations.tsv \
  --id Example \
  --max_nM 5 \
  --max_NH 1 \
  --min_MQ 255 \
  --type E \
  --n_trim 10 \
  --outdir test_data/test_run/Step1
```

Outputs include `Example.filtered.bam`, `Example.filtered.bam.bai`, and `Example.report.txt`.

### Step 2: extract candidates and basic features

```bash
python Script/S2_Main_ATCG_V3.py \
  --bam test_data/test_run/Step1/Example.filtered.bam \
  --id Example \
  --ref /absolute/path/to/GRCh38.fa \
  --chrom all \
  --Cell_Cate test_data/Example.cell_barcode_annotations.tsv \
  --out_folder test_data/test_run/Step2 \
  --min_bq 20 \
  --min_dp 1 \
  --tmp_dir test_data/test_run/Step2tmp \
  --nprocs 8
```

The Step 3 input is `test_data/test_run/Step2/Example_Tumor_Mut01.json`.

### Step 3: filter background sites and engineer features

```bash
python Script/S3_FeatureSup_V3.1.py \
  -i test_data/test_run/Step2/Example_Tumor_Mut01.json \
  -o test_data/test_run/Step3/Example_Final.csv \
  -s Example \
  --vccmin 3 \
  --vdpmin 3 \
  --edit /absolute/path/to/rna_editing.hg38.tsv \
  --pon /absolute/path/to/1000g_pon.hg38.vcf.gz \
  --triple Script/Triple.csv
```

### Step 4: apply the trained model

```bash
python Script/S4_MutXplorModelCalling.py \
  -m Script \
  -n MutXplor_model_v1.0 \
  -i test_data/test_run/Step3/Example_Final.csv \
  -o test_data/test_run/Step4
```

`all_predictions.csv` contains read-level predictions and scores. `predicted_mutations.csv` contains distinct positive sites with columns `Chrom`, `POS`, `Base`, and `Change`.

## Included reference outputs

Reference artifacts for the supplied example are organized by step:

- [Step 1](test_data/test_output/Step1/) - filtered BAM, BAI, and filtering report;
- [Step 2](test_data/test_output/Step2/) and [Step 2 temporary files](test_data/test_output/Step2tmp/) - candidate and interval JSON files;
- [Step 3](test_data/test_output/Step3/) - engineered feature CSV;
- [Step 4](test_data/test_output/Step4/) - all predictions and the final distinct mutation list.

The included [predicted_mutations.csv](test_data/test_output/Step4/predicted_mutations.csv) contains one reference call for the small example:

```text
Chrom,POS,Base,Change
chr10,97332670,A,G-A
```

Exact intermediate serialization or scores can vary if external resource releases or software versions differ. Validate a new environment against the same input resources before using it for analysis.

## Model development and training data

The [model-development record](Script/Train/README.md) contains the research scripts and notebook used for data preparation and model development. They are not invoked by `WorkFlow.sh` and are not required for inference. The BAM/feature-preparation scripts use the preprocessing environment; the PyCaret notebook uses the training environment.

## Source Data, citation, and support

The paper's figure Source Data are publicly archived in Figshare under CC BY 4.0: [https://doi.org/10.6084/m9.figshare.33201573.v1](https://doi.org/10.6084/m9.figshare.33201573.v1). The full 1:30 and 1:200 WES-supporting:WES-non-supporting model-training subsets are not included in this source-code repository; their archival Figshare location will be added when available. The formal article citation and archived software DOI will be added after publication/deposition.

MutXplor was developed by Tianyuan Ren (`392603151drcn@gmail.com`). Please use this repository's GitHub Issues page for questions and reproducibility reports.

MutXplor is released under the MIT License.
