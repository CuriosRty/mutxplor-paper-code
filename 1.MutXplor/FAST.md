# Accelerated inference in MutXplor v1.1.0

[WorkFlow_exact.sh](WorkFlow_exact.sh) processes one sample at a time. It runs the four steps in sequence, parallelizes windows within Step 2, and uses the [v1.0 model](Script/MutXplor_model_v1.0.pkl) for Step 4. The original [WorkFlow.sh](WorkFlow.sh) and the model-development scripts remain available.

## Run the example

Run the commands below from `1.MutXplor` in Bash. Prepare the [required resources](README.md#required-inputs) and set the three paths in a local copy of [resources.example.sh](resources.example.sh) named `resources.sh`. Keep that copy outside version control.

```bash
source ./resources.sh
MUTXPLOR_MODE=fast MUTXPLOR_SAMPLE_ID=Example \
  MUTXPLOR_BED="$PWD/test_data/Example.bed" \
  MUTXPLOR_OUTPUT_DIR="$PWD/test_data/test_run/example-fast" \
  bash WorkFlow_exact.sh
```

Use the bundled BAM and annotations for this check. Leave `MUTXPLOR_BAM` and `MUTXPLOR_CELL_METADATA` unset in the example configuration. [Example.bed](test_data/Example.bed) limits Step 2 to three windows. With the resources used for the release check, Step 3 produced nine feature rows and Step 4 reported one distinct site. The [reference outputs](test_data/test_output/) are available for inspection. Reference builds and package versions can affect the output.

## Run a full sample

Use an indexed, coordinate-sorted BAM and the matching tab-separated annotation file. Set the three reference paths as above. Give each sample a new output directory. If it already exists, the wrapper stops before writing analysis files.

```bash
unset MUTXPLOR_BED
export MUTXPLOR_SAMPLE_ID=Sample01
export MUTXPLOR_BAM=/absolute/path/to/Sample01.bam
export MUTXPLOR_CELL_METADATA=/absolute/path/to/Sample01.cell_types.tsv
export MUTXPLOR_OUTPUT_DIR=/absolute/path/to/results/Sample01
MUTXPLOR_MODE=fast MUTXPLOR_NPROCS=8 bash WorkFlow_exact.sh
```

| Setting | Default | Effect |
| --- | --- | --- |
| `MUTXPLOR_MODE` | `fast` | Executes one workflow. An explicit `base` selects the original scripts for comparison. |
| `MUTXPLOR_NPROCS` | `8` | Worker count within Step 2. |
| `MUTXPLOR_BED` | Unset | Limits Step 2 to supplied intervals. Step 1 processes the entire input. |
| `MUTXPLOR_STOP_AFTER` | `4` | Set to `2` or `3` to stop after that stage. |
| `MUTXPLOR_CACHE` | Unset | A prebuilt reference index for accelerated Step 3. Without it, Step 3 scans the reference tables. |
| `MUTXPLOR_PRE_ENV`, `MUTXPLOR_INFERENCE_ENV` | `MutXplor-Pre`, `MutXplor-Inference` | Conda environments for Steps 1–3 and Step 4. |
| `MUTXPLOR_PRE_PYTHON`, `MUTXPLOR_INFERENCE_PYTHON` | Unset | Absolute interpreter paths to use in place of the respective Conda activations. |

The wrapper locates scripts relative to its own directory. It uses the bundled model and supports the `MUTXPLOR_TRIPLE_FILE` override. Outputs include the filtered BAM under `Step1`, candidate JSON under `Step2`, window JSON under `Step2tmp`, the feature CSV under `Step3`, and both prediction CSVs under `Step4`. Keep intermediate files until verification is complete.

## Reuse reference tables

For multiple samples using the same RNA-editing and PoN files, build the index once in the preprocessing environment. Choose a new index directory outside the repository.

```bash
export MUTXPLOR_CACHE=/absolute/path/to/reference-index
python Script/fast/S3_indexed.py --build --cache "$MUTXPLOR_CACHE" \
  --edit "$MUTXPLOR_RNA_EDITING" --pon "$MUTXPLOR_PON_VCF"
```

Keep `MUTXPLOR_CACHE` set for subsequent runs. Each indexed run checks the source files and index contents. If a reference changes, build a fresh index. Use `unset MUTXPLOR_CACHE` to return to sequential reference scanning.

## Predict several existing feature tables

In the inference environment, [S4_batch.py](Script/fast/S4_batch.py) loads the original model once and processes each pair in the order given. Use separate, new output directories.

```bash
python Script/fast/S4_batch.py -m Script -n MutXplor_model_v1.0 \
  --pair /data/A/Step3/A_Final.csv /data/A/Step4 \
  --pair /data/B/Step3/B_Final.csv /data/B/Step4
```

## Verify two existing runs

Use the same sample ID, inputs, reference files, software versions, and interval selection for both runs. [verify_pair.py](verify_pair.py) reads existing outputs and does not launch a workflow.

```bash
python verify_pair.py /results/original /results/accelerated Sample01
```

The checker compares BAM and index bytes, both merged JSON files, the set and contents of all JSON shards, features and predictions. It excludes only the `Total_time` field of the Step 1 report and exits with an error on differences. Pass `--through 2` or `--through 3` for a partial check.

## Compatibility and limits

The accelerated scripts preserve the original filters, including `RE=E`, ten-base end masking, `min_bq=20`, `min_dp=1`, and the Step 3 thresholds of three supporting cells and three supporting reads. Step 2 inherits the original pysam pileup depth limit. Very deep loci can lose reads. Ordering ties between windows, compression libraries, floating-point formatting and line endings can affect byte comparisons. An empty or failed stage requires inspection before interpreting results.

The example was checked with Python 3.11.14, pysam 0.23.3, pybedtools 0.12.0, bedtools 2.31.1, pandas 3.0.2 and NumPy 2.4.0 on Linux for Steps 1–3. Keep `bedtools` on `PATH`. The original [preprocessing specification](../environment-preprocessing.yml) lists older versions. Step 4 was checked separately on Windows using Python 3.11.11, PyCaret 3.3.2, XGBoost 2.1.0, pandas 2.1.4 and NumPy 1.26.4. See the [inference specification](../environment-inference.yml) for the model's dependency versions.
