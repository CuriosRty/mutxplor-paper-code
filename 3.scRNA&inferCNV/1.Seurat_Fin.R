seurat_analysis <- function(
    sampleid,
    cnv_clusterid = NULL,
    cnv_level = "ALL",
    gene_order_file = Sys.getenv(
      "MUTXPLOR_GENE_ORDER_FILE",
      unset = "cellranger_gh38_srt.txt"
    )) {
  # Load required packages
  library(Seurat)
  library(patchwork)
  library(ggplot2)
  library(infercnv)

  message("Start analyzing sample:", sampleid)
  base_dir   <- getwd()
  gene_order_file <- normalizePath(gene_order_file, mustWork = TRUE)
  sample_dir <- file.path(base_dir, sampleid)
  setwd(sample_dir)
  message("Sample path:", sample_dir)

  # Create result subdirectory
  result_dir <- file.path(sample_dir, "result")
  if (!dir.exists(result_dir)) dir.create(result_dir)

  # 1. Construct Seurat object and perform QC
  data_raw <- Read10X(data.dir = sample_dir)
  data_seurat <- CreateSeuratObject(
    counts      = data_raw,
    project     = "data_cellranger",
    min.cells   = 3,
    min.features= 200
  )
  data_seurat[['percent.mt']] <- PercentageFeatureSet(data_seurat, pattern = "^MT-")
  data_seurat <- subset(
    data_seurat,
    subset = nFeature_RNA > 200 & nFeature_RNA < 5000 & percent.mt < 20
  )
  message("Cell × gene count after filtering: ", paste(dim(data_seurat), collapse = " x "))

  # 2. Normalization, HVGs, PCA
  data_seurat <- NormalizeData(data_seurat)
  data_seurat <- FindVariableFeatures(data_seurat, selection.method = "vst")
  all_genes <- rownames(data_seurat)
  data_seurat <- ScaleData(data_seurat, features = all_genes)
  data_seurat <- RunPCA(data_seurat, features = VariableFeatures(data_seurat))

  # 3. Select clustering dimensions
  message("Determine clustering dimensions (JackStraw & Elbow)…")
  data_seurat <- JackStraw(data_seurat, num.replicate = 100)
  data_seurat <- ScoreJackStraw(data_seurat, dims = 1:20)
  JackStrawPlot(data_seurat, dims = 1:20)
  ElbowPlot(data_seurat)

  # 4. Clustering & UMAP
  data_seurat <- FindNeighbors(data_seurat, dims = 1:20)
  data_seurat <- FindClusters(data_seurat, resolution = 0.5)
  message("Cell count per cluster:"); print(table(Idents(data_seurat)))
  data_seurat <- RunUMAP(data_seurat, dims = 1:20, label = TRUE)

  # 5. Save object & cluster info
  saveRDS(data_seurat, file = file.path(result_dir, paste0(sampleid, ".rds")))
  cty_df <- data.frame(
    cell    = colnames(data_seurat),
    cluster = as.character(Idents(data_seurat))
  )
  write.table(
    cty_df,
    file      = file.path(result_dir, paste0(sampleid, "_celltype.txt")),
    sep       = "\t",
    row.names = FALSE,
    quote     = FALSE
  )

  # 6. Export DEGs
  message("Export differentially expressed genes for each cluster")
  markers <- FindAllMarkers(
    object         = data_seurat,
    only.pos       = TRUE,
    min.pct        = 0.25,
    logfc.threshold= 0.25
  )
  write.csv(
    markers,
    file      = file.path(result_dir, paste0(sampleid, "_cluster_markers.csv")),
    row.names = FALSE
  )

  # 7. DotPlot & UMAP 
  dot_list <- list()
  marker_sets <- list(
  Total           = c("PTPRC", "MUC5A", "SFTPD", "KRT5", "EPCAM", "CDH5", "COL1A2", "ALDH1A1"),
  Other           = c("TOP2A", "MKI67", "MT1G", "MT1X", "MT1E", "MT2A"),
  T_NK_Cell       = c("XCL2", "CD2", "CD7", "CD3D", "CD3E", "NCR1", "KLRD1", "KIR2DL3", "GZMH", "IFNG", "CCL5"),
  CD8_T_Cell      = c("CD8B", "IL2", "GZMB", "GZMK", "PRF1", "TNFRSF4", "CD69", "BCL6", "MYC"),
  Ex_Mem          = c("CCR7", "IL17RA", "SELL", "LEF1", "TCF7", "TOX", "TBX21", "MKI67", "KLF2", "CD27"),
  Reacit_Tcell    = c("CD3D", "CD8A", "CD4", "ENTPD1", "ITGAE", "CXCL13", "PDCD1", "TIGIT", "LAG3", "HAVCR2", "CTLA4"),
  CD4_T           = c("CD3D", "CD4", "IL7R", "CD69", "IL2RA", "CD27", "FOXP3"),
  TH1_2           = c("TBX21", "IFNGCXCR3", "CCR5", "CD103", "PRDM1", "CXCL10", "GATA3", "IL4", "IL13", "CCR4"),
  TH17_9_22_25    = c("RORC", "IL17A", "IL17F", "IL17RB", "IL9", "IL10", "IL22", "IL25", "CCR6", "CCR10", "AHR"),
  GDT             = c("TRDC", "TRDV2", "TRGC1", "TRGC2", "TRGV9"),
  NK              = c("GNLY", "PRF1", "SPON2", "NCR1", "CAM1", "NKG7", "FCGR3A", "KLRF1"),
  Myeloid1        = c("AIF1", "FCN1", "LYZ", "MS4A7", "CD68", "S100A9", "S100A8", "CQ1A", "CQ1B", "CQ1C", "1L1B", "HLA_DRA", "HLA_DRB1", "HLA_DRB5"),
  Myeloid2        = c("MS4A6A", "CST3", "CD68", "LAMP3", "LYN", "CD300E", "TYROBP", "CD14"),
  Monocytes       = c("ITGAM", "AIF1", "CD68", "CD163", "S100A8", "S100A9", "LYZ", "CD14", "CCR2", "MS4A6A", "CD16", "FCGR3A", "FCGR3B", "CD33", "CX3CR1", "CD300E"),
  Mac1            = c("ITGAX", "CD68", "CD163", "CD14", "NOS2", "CXCL5", "CXCL9", "CXCL10", "CXCL11", "STAT1", "CD80", "CD86", "MMP7", "MARCO"),
  Mac2            = c("ITGAX", "CD68", "CD163", "CD14", "CD206", "CD209", "IL-10", "APOE", "CXCL12", "CCL18", "ARG1"),
  TAM             = c("ITGAX", "MAFN", "MAFB", "MAF", "MEF2A", "PA2G4", "OLR1", "CXCL2", "TMEM119", "P2PY12", "CX3CR1", "TREM2"),
  MonocyteLIKE_pDC= c("HLA-DQA1", "HLA-DQB1", "FCGR3A", "ITGAM", "ITGAX", "CLEC4L", "CLEC13D", "IRF4", "PSAP", "MAFB", "CX3CR1"),
  cDc_CD1C        = c("IRF4", "ID2", "CD1A", "CD1C", "CD1E", "CLEC10A", "FCGR2B", "S1RPA", "FCER1A", "PKIB"),
  cDc_BATF3       = c("BATF3", "ID2", "IRF8", "CSF1R", "XCR1", "CLEC9A", "THBD", "CDAM1", "DNASE1L3"),
  pDC             = c("IRF4", "IRF7", "IRF8", "LILRA4", "IL3RA", "XBP1", "TCF4", "GZMB", "PACSIN1", "JCHAIN", "CLEC4C", "CD304"),
  MregDc          = c("FSCN1", "CCR7", "CCL22", "CCL19", "CCL5", "MARCKSL1", "MREG", "BATF3", "IRF4", "XCR1", "CLEC9A"),
  Mast            = c("TPSAB1", "TPSB2", "TPSD1", "CPA3", "KIT", "GATA2", "EPAS1", "PBX1", "MS4A2", "ENPP3"),
  Neutrophil      = c("FCGR3B", "CSF3R", "S100A9", "S100A8", "NAMPT", "CMTM2", "CXCR2", "GOS2"),
  Bcell           = c("CD79A", "CD79B", "CD19", "MS4A1", "BANK1", "PAX5", "CD5", "CD38"),
  Plasma          = c("CD79A", "XBP1", "MZB1", "SDC1", "JCHAIN", "DERL3", "IGHG1", "IGHA1", "TNFRSF17"),
  Epithelial      = c("EPCAM", "ELF3", "MMP7", "PRAC1", "KRT5", "KRT18", "KRT19", "KRT4", "KRT7", "KRT8", "KRT13", "KRT14", "KRT17"),
  Endothelial     = c("ACKR1", "PLVAP", "VWF", "PECAM1", "CLDN5", "CD34", "CCL14", "CLEC14A", "ENPP2"),
  Fibroblasts     = c("DCN", "LUM", "COL3A1", "COL1A2", "COL1A1", "PDGFRA"),
  Smooth_muscle   = c("ACTA2", "ACTG2", "RGS5"),
  RBC_PLT         = c("HBA1", "HBA2", "HBB", "PPBP", "GP9")
  )

  for (nm in names(marker_sets)) {
    genes <- intersect(all_genes, marker_sets[[nm]])
    if (length(genes) > 0) {
      dot_list[[nm]] <- DotPlot(data_seurat, features = genes) + RotatedAxis() + ggtitle(nm)
    }
  }
  pdf(file.path(result_dir, paste0(sampleid, "_dotplot.pdf")), width = 20, height = 50)
  print(patchwork::wrap_plots(dot_list, ncol = 3))
  dev.off()

  pdf(file.path(result_dir, paste0(sampleid, "_UMAP.pdf")), width = 8, height = 8)
  print(DimPlot(data_seurat, reduction = "umap", label = TRUE) + ggtitle(sampleid))
  dev.off()

  # 8. (Optional) CNV analysis
  if (!is.null(cnv_clusterid)) {
    message("Start CNV analysis…")
    mtx <- GetAssayData(data_seurat, slot = "counts")
    levs <- levels(Idents(data_seurat))
    mid  <- length(levs) %/% 2
    if (cnv_level == "high") {
      subset_cells <- WhichCells(data_seurat, idents = levs[1:mid])
    } else if (cnv_level == "ALL") {
      subset_cells <- colnames(data_seurat)
    } else {
      subset_cells <- WhichCells(data_seurat, idents = levs[(mid+1):length(levs)])
    }
    cty_df2 <- data.frame(
      cell    = subset_cells,
      cluster = as.character(Idents(data_seurat)[subset_cells])
    )
    cty2_file <- file.path(result_dir, paste0(sampleid, "_cnv_celltype.txt"))
    write.table(
      cty_df2,
      file      = cty2_file,
      sep       = "\t",
      row.names = FALSE,
      col.names = FALSE,
      quote     = FALSE
    )
    infercnv_obj <- CreateInfercnvObject(
      raw_counts_matrix = mtx,
      annotations_file  = cty2_file,
      gene_order_file   = gene_order_file,
      ref_group_names   = cnv_clusterid,
      chr_exclude       = c()
    )
    out_cnv <- file.path(result_dir, paste0(sampleid, "_infercnv"))
    infercnv::run(
      infercnv_obj,
      cutoff           = 0.1,
      out_dir          = out_cnv,
      output_format    = "pdf",
      cluster_by_groups= TRUE,
      denoise          = TRUE,
      num_threads      = 20
    )
    message("CNV analysis results are saved in:", out_cnv)
  }
  setwd(base_dir)
  invisible(NULL)
}
