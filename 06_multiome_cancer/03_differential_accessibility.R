#!/usr/bin/env Rscript
# Three program-high versus dual-low ATAC logistic-regression comparisons.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(dplyr)
  library(readr)
})

outdir <- table_file("DA_peaks_all")
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

ovca <- readRDS(int_file("harmonized.RDS"))
ovca@meta.data <- normalize_cancer_metadata(ovca@meta.data)

DefaultAssay(ovca) <- "ATAC"

Idents(ovca) <- ovca$cancer_state

run_da <- function(
    object,
    ident.1,
    ident.2,
    prefix,
    group.by = "cancer_state",
    assay = "ATAC",
    min_pct = 0
) {
  message("Running DA peaks: ", prefix)

  DefaultAssay(object) <- assay

  da <- FindMarkers(
    object = object,
    ident.1 = ident.1,
    ident.2 = ident.2,
    group.by = group.by,
    assay = assay,
    test.use = "LR",
    latent.vars = "nCount_ATAC",
    only.pos = FALSE,
    min.pct = min_pct,
    logfc.threshold = 0,
    verbose = TRUE
  )

  da <- da %>%
    tibble::rownames_to_column("peak") %>%
    arrange(p_val_adj)

  write_tsv(
    da,
    file.path(outdir, paste0(prefix, ".tsv"))
  )

  return(da)
}

library(future)

n_workers <- 10
plan(multisession, workers = n_workers)
options(future.globals.maxSize = 50 * 1024^3)

# Reset the future plan after the three comparisons below.

## Dual-high vs dual-low
res_hh_ll <- run_da(
  object = ovca,
  ident.1 = "dual-high",
  ident.2 = "dual-low",
  prefix = "HH_vs_LL"
)

## Mechano-EMP-high vs dual-low
res_lh_ll <- run_da(
  object = ovca,
  ident.1 = "Mechano-EMP-high",
  ident.2 = "dual-low",
  prefix = "LH_vs_LL"
)

## Mes-ECM-high vs dual-low
res_hl_ll <- run_da(
  object = ovca,
  ident.1 = "Mes-ECM-high",
  ident.2 = "dual-low",
  prefix = "HL_vs_LL"
)

plan(sequential)
