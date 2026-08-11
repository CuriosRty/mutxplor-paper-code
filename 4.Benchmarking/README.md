# Benchmark caller scripts

These scripts reproduce the peer-caller command lines used for benchmarking
MutXplor. They are analysis/reproduction utilities rather than the MutXplor
core workflow. The original concatenated shell file has been separated so that
each caller and each Monopogen stage has an independent entry point.

## Configuration

Activate the appropriate software environment before running a script. The
scripts do not activate a user-specific Conda installation and do not install
packages at runtime.

Copy the example configuration and fill only the variables needed by the
caller you plan to run:

```bash
cp config.example.sh config.sh
export MUTXPLOR_BENCHMARK_CONFIG="$PWD/config.sh"
```

`config.sh` is ignored by this directory's `.gitignore` so local paths are not
committed accidentally. Instead of creating it, every setting may be exported
as an environment variable. Reference genomes, panels, RNA-editing sites, and
other third-party resources must be downloaded separately from the sources and
versions stated in the manuscript.

Two FASTA variables are kept distinct because the original analyses used
different reference packages:

- `GATK_REF_FASTA`: assembly FASTA for bcftools, VarScan, and MonoVar.
- `SCRNA_REF_FASTA`: 10x/Cell Ranger-compatible FASTA for SComatic and
  Monopogen.

## Scripts

| Script | Invocation | Main output |
| --- | --- | --- |
| `01_samtools_bcftools.sh` | `SAMPLE_ID INPUT_BAM [OUTPUT_DIR]` | `SAMPLE_ID.vcf.gz` |
| `02_varscan_preprocess.sh` | `SAMPLE_ID INPUT_FASTQ_GZ [WORK_DIR] [PILEUP_OUT]` | deduplicated BAM and pileup |
| `03_varscan_call.sh` | `SAMPLE_ID NORMAL_PILEUP TUMOR_PILEUP [OUTPUT_PREFIX]` | VarScan somatic output set |
| `04_monovar.sh` | `SAMPLE_ID BAM_LIST [OUTPUT_VCF]` | MonoVar VCF |
| `05_scomatic.sh` | `SAMPLE_ID INPUT_BAM CELL_TYPE_TSV [OUTPUT_ROOT]` | SComatic Step4 calls |
| `06_monopogen_preprocess.sh` | `INPUT_BAM FILTERED_MATRIX_DIR [RUN_DIR] [SAMPLE_LABEL]` | Monopogen preprocessing run |
| `07_monopogen_germline.sh` | `[RUN_DIR]` | Monopogen germline results |
| `08_monopogen_somatic.sh` | `[RUN_DIR]` | Monopogen somatic results |

Arguments shown in brackets can be supplied by the corresponding value in
`config.sh`. Paths containing spaces are supported when quoted.

### SComatic

The split-BAM command in the source analysis file was surrounded by shell text
that was not a valid Bash comment and therefore did not run as a normal stage.
The public wrapper preserves that recorded state with `SCOMATIC_RUN_SPLIT=0`
and expects compatible BAMs in `Step1_BamCellTypes`. Set it to `1` for a fresh
run from the supplied input BAM and cell-type metadata. Filtering thresholds
and the SComatic commands are unchanged.

### Monopogen

Run the three Monopogen scripts in numerical order. The preprocess script
records its run directory in `MONOPOGEN_OUTPUT_ROOT/LATEST_RUN`; the germline
and somatic scripts use that directory when `RUN_DIR` is omitted. The custom
helper originally used to create `CB.csv` was not archived with the analysis
scripts. For an exact rerun, recover that helper and set
`MONOPOGEN_MAKE_CB_SCRIPT`, or supply its previously verified output through
`MONOPOGEN_CB_CSV`. When a pre-generated `CB.csv` is supplied, pass `-` as the
second positional argument. The repository does not infer or invent the
missing helper's transformation.

Before the somatic stage, install the R packages `reshape2`, `data.table`, and
`ggplot2`. The script checks for them and stops with an actionable error rather
than modifying the active environment.

## Safety and reproducibility notes

- Keep sample identifiers generic when publishing derived outputs.
- The preprocessing scripts remove only named intermediate files or temporary
  directories created inside the selected work directory.
- Retain the original tool versions when reproducing manuscript benchmarks;
  executable locations may be set in `config.sh` without editing the scripts.
