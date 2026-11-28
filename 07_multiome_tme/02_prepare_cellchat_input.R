#!/usr/bin/env Rscript
# Combine the TME annotations and precomputed cancer-state assignments.
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
})
options(stringsAsFactors = FALSE)
source("07_multiome_tme/functions/setup.R")
source("07_multiome_tme/functions/cellchat_analysis.R")
source("07_multiome_tme/functions/cancer_metadata.R")

cancer.meta <- readRDS(cfg$multiome$cancer_metadata)
cancer.meta <- as_cellchat_cancer_metadata(cancer.meta)
tme.meta <- readRDS(int_file("tme_meta.RDS"))
multiOme <- readRDS(cfg$multiome$object)

stopifnot(all(c("cell", "group") %in% names(cancer.meta)),
          "celltype.tme" %in% names(tme.meta),
          "sample_id" %in% names(multiOme@meta.data),
          !anyNA(cancer.meta$cell), !anyDuplicated(cancer.meta$cell),
          !anyDuplicated(rownames(tme.meta)),
          all(cancer.meta$group %in% CANCER_STATES),
          all(tme.meta$celltype.tme %in% c(STROMA_CT, IMMUNE_CT)),
          !any(rownames(tme.meta) %in% cancer.meta$cell),
          all(c(rownames(tme.meta), cancer.meta$cell) %in% colnames(multiOme)))

multiOme@meta.data$patient_id <- gsub("_.*$", "", multiOme@meta.data$sample_id)
multiOme <- subset(multiOme, cells = c(rownames(tme.meta), cancer.meta$cell))
DefaultAssay(multiOme) <- "RNA"

# Use the multiome object's normalized RNA data.
data <- multiOme@assays$RNA$data
labels <- c(
  setNames(as.character(tme.meta$celltype.tme), rownames(tme.meta)),
  setNames(as.character(cancer.meta$group), cancer.meta$cell)
)
meta <- multiOme@meta.data
meta$celltype <- labels[rownames(meta)]
meta$samples <- meta$sample_id
stopifnot(identical(colnames(data), rownames(meta)), !anyNA(meta$celltype))

saveRDS(data, file = int_file("data.RDS"))
saveRDS(meta, file = int_file("meta.RDS"))
