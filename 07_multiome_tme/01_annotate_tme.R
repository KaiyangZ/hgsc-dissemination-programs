#!/usr/bin/env Rscript
# Fig. 4a,b: RNA-based TME clustering, cell-type annotation and marker plots.
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac) 
  library(dplyr)
  library(ggplot2)
  library(harmony)
  library(SCpubr)
})
source("07_multiome_tme/functions/setup.R")

multiOme <- readRDS(cfg$multiome$object)
stopifnot(all(c("celltype", "treatment_phase", "cnv_leiden", "patient_id",
                "sample_id", "pct_counts_mt_RNA") %in% names(multiOme@meta.data)))

#  get meta data for TME cells
tme_meta <- subset(
  multiOme@meta.data,
  celltype %in% c("Stromal", "Immune") & treatment_phase == "p" &
    (cnv_leiden %in% c(0, 6, 7))
)

tme <- subset(multiOme, cells = rownames(tme_meta))

DefaultAssay(tme) <- "RNA"

tme <- tme %>%
  NormalizeData(verbose = FALSE)

VariableFeatures(tme) <- split(row.names(tme@meta.data), tme@meta.data$patient_id) %>%
  lapply(function(cells_use) {
    tme[, cells_use] %>%
      FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
      VariableFeatures()
  }) %>% unlist %>% unique

tme <- tme %>%
  ScaleData(verbose = FALSE, vars.to.regress = "pct_counts_mt_RNA") %>%
  RunPCA(features = VariableFeatures(tme), npcs = 100, verbose = FALSE)

# Patient harmonization and clustering.
set.seed(123)
harmonized <- RunHarmony(
  tme,
  assay.use = "RNA",
  reduction = "pca",
  group.by.vars = c("patient_id"),
  reduction.save = "harmony_rna"
)

harmonized <- RunUMAP(
  harmonized, reduction = "harmony_rna", dims = 1:30,
  reduction.name = "umap.harmony.rna", reduction.key = "rnaUMAP_harmonized_"
)

harmonized <- FindNeighbors(
  harmonized, reduction = "harmony_rna", dims = 1:30, verbose = FALSE
)
harmonized <- FindClusters(harmonized, verbose = FALSE, resolution = 5)

saveRDS(harmonized, file = int_file("harmonized.RDS"))
rm(multiOme, tme)

# Cluster markers.  
clst_markers <- presto:::wilcoxauc.Seurat(
  X = harmonized, group_by = "seurat_clusters", assay = "data", seurat_assay = "RNA"
)

clst_markers <- clst_markers[order(-clst_markers$logFC), ]

saveRDS(clst_markers, file = int_file("clst_markers.RDS"))

# Exclude the high-mitochondrial/ribosomal clusters and annotate.
harmonized <- subset(
  harmonized,
  cells = rownames(harmonized@meta.data)[
    which(!harmonized@meta.data$seurat_clusters %in% c("46", "49"))
  ]
)

harmonized@meta.data$celltype.tme <- plyr::revalue(
  harmonized@meta.data$seurat_clusters,
  c(
    "0" = "CAF", "1" = "Macrophage (SPP1+)",
    "2" = "Plasma cell", "3" = "NK cell",
    "4" = "CAF", "5" = "CAF",
    "6" = "CAF", "7" = "Resident fibroblast",
    "8" = "Macrophage (MS4A6A+)", "9" = "Macrophage (MS4A6A+)",
    "10" = "T cell", "11" = "B cell",
    "12" = "CAF", "13" = "T cell",
    "14" = "T cell", "15" = "CAF",
    "16" = "T cell", "17" = "Plasma cell",
    "18" = "T cell", "19" = "Vascular endothelial cell",
    "20" = "T cell", "21" = "T cell",
    "22" = "T cell", "23" = "CAF",
    "24" = "Macrophage (MS4A6A+)", "25" = "Macrophage (SPP1+)",
    "26" = "Macrophage (MS4A6A+)", "27" = "Pericyte",
    "28" = "T cell", "29" = "T cell",
    "30" = "Vascular endothelial cell", "31" = "T cell",
    "32" = "Macrophage (SPP1+)", "33" = "Macrophage (SPP1+)",
    "34" = "Plasma cell", "35" = "CAF",
    "36" = "Macrophage (SPP1+)", "37" = "Macrophage (MS4A6A+)",
    "38" = "T cell", "39" = "B cell",
    "40" = "T cell", "41" = "CAF",
    "42" = "Macrophage (SPP1+)", "43" = "NK cell",
    "44" = "T cell", "45" = "CAF",
    "47" = "Plasmacytoid dendritic cell", "48" = "Adipocytes",
    "50" = "CAF", "51" = "T cell",
    "52" = "Conventional dendritic cell", "53" = "B cell",
    "54" = "Macrophage (MS4A6A+)", "55" = "Lymphatic endothelial cell",
    "56" = "CAF", "57" = "Plasma cell"
  )
)

# cell-type colors.
ct.colors <- c(
  "B cell"                      = "red3",
  "Plasma cell"                 = "darkorange2",
  "Conventional dendritic cell" = "gold",
  "Plasmacytoid dendritic cell" = "khaki3",
  "NK cell"                     = "forestgreen",
  "T cell"                      = "chartreuse3",
  "Macrophage (SPP1+)"           = "deepskyblue3",
  "Macrophage (MS4A6A+)"         = "turquoise3",
  "Resident fibroblast"         = "sienna3",
  "CAF"                         = "magenta3",
  "Vascular endothelial cell"   = "royalblue3",
  "Lymphatic endothelial cell"   = "navy",
  "Adipocytes"                  = "tan3",
  "Pericyte"                    = "darkolivegreen3"
)

pdf(fig_file("UMAP_cellType.pdf"), width = 7.8, height = 5)
print(DimPlot(harmonized, reduction = "umap.harmony.rna", group.by = "celltype.tme",
              label = TRUE, repel = TRUE, label.size = 2.5, cols = ct.colors))
dev.off()

# Cell-type markers after exclusion and annotation.
ct_markers <- presto:::wilcoxauc.Seurat(
  X = harmonized, group_by = "celltype.tme", assay = "data", seurat_assay = "RNA"
)

ct_markers <- ct_markers[order(-ct_markers$logFC), ]

saveRDS(ct_markers, file = int_file("ct_markers.RDS"))

harmonized@meta.data$celltype.tme <- factor(
  harmonized@meta.data$celltype.tme,
  levels = c(
    "B cell", "Plasma cell",
    "Conventional dendritic cell", "Plasmacytoid dendritic cell",
    "NK cell", "T cell", "Macrophage (SPP1+)", "Macrophage (MS4A6A+)",
    "Resident fibroblast", "CAF",
    "Vascular endothelial cell", "Lymphatic endothelial cell",
    "Adipocytes", "Pericyte"
  )
)

markers <- list(
  "B cell" = c("MS4A1"),
  "Plasma cell" = c("PRDM1", "XBP1"),
  "Conventional dendritic cell" = c("CLEC9A", "XCR1"),
  "Plasmacytoid dendritic cell" = c("CLEC4C", "IL3RA"),
  "NK cell" = c("CD247", "GNLY", "KLRK1"),
  "T cell" = c("CD2", "PRKCQ", "CD3D"),
  "Macrophage (SPP1+)" = c("CD163", "MSR1", "SPP1"),
  "Macrophage (MS4A6A+)" = c("MS4A6A"),
  "Resident fibroblast" = c("DCN", "PDGFRA"),
  "CAF" = c("FAP", "COL11A1"),
  "Vascular endothelial cell" = c("CDH5", "VWF", "FLT1"),
  "Lymphatic endothelial cell" = c("PROX1", "FLT4"),
  "Adipocytes" = c("ADIPOQ", "PLIN1"),
  "Pericyte" = c("RGS5", "PDGFRB")
)


saveRDS(harmonized@meta.data, file = int_file("tme_meta.RDS"))

pdf(fig_file("dotplot_markers.pdf"), width = 12, height = 6)
print(SCpubr::do_DotPlot(sample = harmonized,
                       assay = "RNA",
                       group.by = "celltype.tme",
                       features = markers))
dev.off()
