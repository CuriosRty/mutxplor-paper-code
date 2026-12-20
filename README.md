# MutXplor

MutXplor is a machine-learning workflow for de novo detection of somatic single-nucleotide variants (SNVs) from single-cell RNA sequencing (scRNA-seq) data. The core workflow filters tagged scRNA-seq alignments, extracts candidate reads and cell-aware features, removes known background sites, and applies the bundled trained model.

This public release contains the core software and the analysis workflows used to reproduce the accompanying paper. Only `1.MutXplor` is required for routine MutXplor inference; directories `2`-`4` are paper-reproduction workflows.

## Repository layout

- [1.MutXplor](1.MutXplor/) - core four-step inference workflow, trained model, training scripts, and a small example dataset.
- [2.WES pipeline](<2.WES pipeline/>) - WES processing and Mutect2 scripts used in construction of the paper's WES-supported reference calls.
- [3.scRNA&inferCNV](<3.scRNA&inferCNV/>) - scRNA-seq preprocessing, Seurat analysis, and inferCNV-related paper-reproduction scripts.
- [4.Benchmarking](4.Benchmarking/) - workflows used to run peer variant callers for the paper's benchmarking analyses.

The reproduction directories are provided for transparency and are not invoked by the core inference wrapper.

## Quick start

**New in v1.1.0** — [WorkFlow_exact.sh](1.MutXplor/WorkFlow_exact.sh) accelerates Steps 1–3 and uses the original Step 4 model. The [accelerated workflow guide](1.MutXplor/FAST.md) covers full samples, reusable reference indexes, and output verification. [WorkFlow.sh](1.MutXplor/WorkFlow.sh) remains available for the v1.0 workflow.

See the [core workflow README](1.MutXplor/README.md) for complete input formats, external resources, environment notes, commands, and expected outputs.

The included wrapper expects two Conda environments, named `MutXplor-Pre` and `MutXplor-Inference` by default, plus three user-supplied GRCh38 resources:

1. a GRCh38/hg38 FASTA with a matching `.fai` index;
2. a GRCh38 RNA-editing-site table whose first two tab-delimited columns are chromosome and 1-based position;
3. the GATK hg38 Panel of Normals as a VCF or gzip-compressed VCF.

Run the three intervals of the de-identified example after preparing the resources and environments.

```bash
cd 1.MutXplor

export MUTXPLOR_REF_FASTA=/absolute/path/to/GRCh38.fa
export MUTXPLOR_RNA_EDITING=/absolute/path/to/rna_editing.hg38.tsv
export MUTXPLOR_PON_VCF=/absolute/path/to/1000g_pon.hg38.vcf.gz

MUTXPLOR_MODE=fast MUTXPLOR_BED="$PWD/test_data/Example.bed" \
  MUTXPLOR_OUTPUT_DIR="$PWD/test_data/test_run/example-fast" \
  bash WorkFlow_exact.sh
```

Choose a fresh output directory on each run. The BED selection above applies only to this example command. Reference outputs are available under [test_data/test_output](1.MutXplor/test_data/test_output/).

## Software environment

The core preprocessing workflow uses `pysam`, `pandas`, `numpy`, and `pybedtools`; `pybedtools` also requires the `bedtools` executable. Model inference uses `pandas` and `pycaret`. Additional plotting and training dependencies are isolated in the training environment.

Conda environment specifications are provided for [preprocessing](environment-preprocessing.yml), [inference](environment-inference.yml), and [training](environment-training.yml). The bundled model's serialization metadata records Python 3.11.9, PyCaret 3.3.2, pandas 2.1.4, scikit-learn 1.4.2, NumPy 1.26.4, SciPy 1.11.4, and joblib 1.3.2; these versions are the compatibility baseline for inference.

## Data availability

- De-identified example inputs, expected outputs, and the sanitization scope are documented in [1.MutXplor/test_data](1.MutXplor/test_data/README.md).
- The paper's figure Source Data are publicly archived in Figshare under CC BY 4.0: [https://doi.org/10.6084/m9.figshare.33201573.v1](https://doi.org/10.6084/m9.figshare.33201573.v1).
- The full 1:30 and 1:200 WES-supporting:WES-non-supporting model-training subsets are not included in this source-code repository. Their archival Figshare location will be added here when available.
- Large sequencing datasets used in the study remain available from the repositories and accessions reported in the manuscript.

## Citation

The formal article citation and archived software DOI are pending. Citation information will be updated when they are available.

## Author and contact

MutXplor was developed by Tianyuan Ren (`392603151drcn@gmail.com`). For questions, reproducibility reports, and bug reports, please use this repository's GitHub Issues page.

## License

MutXplor is released under the MIT License.
