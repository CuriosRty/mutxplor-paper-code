# Batch Seurat/inferCNV driver.
# Usage:
#   Rscript 2.Batch_seu_infercnv.R DATA_DIR [GENE_ORDER_FILE]

library(dplyr)
library(Seurat)
library(patchwork)
library(ggplot2)
library(reshape2)
library(cowplot)
library(stringr)

if (!requireNamespace("BiocManager", quietly = TRUE)) install.packages("BiocManager")
if (!requireNamespace("infercnv", quietly = TRUE)) BiocManager::install("infercnv")
library(infercnv)


command_args <- commandArgs(trailingOnly = FALSE)
script_arg <- grep("^--file=", command_args, value = TRUE)
if (length(script_arg) != 1) {
  stop("Unable to determine the script directory")
}
script_dir <- dirname(normalizePath(sub("^--file=", "", script_arg)))
source(file.path(script_dir, "1.Seurat_Fin.R"))

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1) {
  stop("Usage: Rscript 2.Batch_seu_infercnv.R DATA_DIR [GENE_ORDER_FILE]")
}
data_dir <- normalizePath(args[[1]], mustWork = TRUE)
gene_order_file <- if (length(args) >= 2) {
  normalizePath(args[[2]], mustWork = TRUE)
} else {
  normalizePath(file.path(script_dir, "cellranger_gh38_srt.txt"), mustWork = TRUE)
}

sample_list <- list.dirs(path = data_dir, full.names = FALSE, recursive = FALSE)

manual_ref_cluster_map <- list(
  PatientA= "2",
  PatientB  = "1",
   PatientC = "1")

cnv_level <- "ALL"

for (sampleid in sample_list) {
  message("===== Processing sample: ", sampleid, " =====")
  setwd(data_dir)
  
  if (sampleid %in% names(manual_ref_cluster_map)) {
    cluster_ref <- manual_ref_cluster_map[[sampleid]]
  } else {
    cluster_ref <- "0"  
  }
  
  if (is.null(cluster_ref)) {
    message("Skipping CNV analysis (no suitable reference cluster)")
    seurat_analysis(
      sampleid,
      cnv_clusterid = NULL,
      gene_order_file = gene_order_file
    )
  } else {
    message("Using reference cluster: ", cluster_ref)
    
    seurat_analysis(
      sampleid,
      cnv_clusterid = cluster_ref,
      cnv_level = cnv_level,
      gene_order_file = gene_order_file
    )
  }
  
  message("===== Finished sample: ", sampleid, " =====\n")
}
