# scRNA-seq clustering and inferCNV workflow

This directory contains the Seurat and inferCNV workflow used for the
paper-level cell clustering and copy-number analyses. It is separate from the
four-step MutXplor mutation-calling workflow.

The manuscript reports Cell Ranger v7.1.0 for alignment to GRCh38 and Seurat v5
for downstream analysis. The R scripts additionally require:

- Seurat
- infercnv
- dplyr
- patchwork
- ggplot2
- reshape2
- cowplot
- stringr

Run the batch driver with a data directory containing one subdirectory per
sample:

```bash
Rscript 2.Batch_seu_infercnv.R /path/to/data /path/to/cellranger_gh38_srt.txt
```

If the second argument is omitted, the bundled
`cellranger_gh38_srt.txt` file is used. Before running the workflow, edit
`manual_ref_cluster_map` in the batch driver so the inferCNV reference clusters
match the samples being analyzed.

The marker-gene lists and the default fallback to cluster `0` are preserved
from the analysis record. Validate all gene symbols and reference-cluster
assignments against the intended dataset before reuse. The batch script may
offer to install missing R dependencies; for a reproducible rerun, prepare and
record a versioned R environment in advance.
