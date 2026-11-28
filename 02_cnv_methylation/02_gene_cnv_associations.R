#!/usr/bin/env Rscript
# Extended Data Fig. 2a–c,h: gene-level CNV associations.

library(dplyr)
library(tidyr)
library(scales)

source("02_cnv_methylation/functions/setup.R")

# load meta data
meta <- as.data.frame(readRDS(cfg$inputs$metadata))

# only take treatment-naïve samples
meta <- subset(meta, treatmentPhase == "p")
meta$patient = factor(meta$Patient)

rownames(meta) <- meta$Sample_name_unique

S <- readRDS(tp_int_file("sample_gm_scores.RDS"))
S <- S[meta$Sample_name_unique, ]

rownames(S) <- meta$sample[match(rownames(S), meta$Sample_name_unique) ]

## read gene-level CN data
cn_mat <- readRDS(paths$cnv_matrix)

cn_mat <- na.omit(cn_mat)

mods_pn_ls <- readRDS(tp_int_file("mods_pn_ls.RDS"))
geneInfo.v25 <- read.table(cfg$inputs$gene_info, header = T, stringsAsFactors=F, sep = "\t")

mods_pn_ls_ids <- lapply(mods_pn_ls, function(x) {
  x_id <- geneInfo.v25$geneID[match(x, geneInfo.v25$uniqName)]
  x_id <- gsub("\\..*$", "", x_id)
  return(x_id)
})
module_genes <- lapply(mods_pn_ls_ids, intersect, rownames(cn_mat))
module_genes <- do.call(rbind, lapply(names(module_genes), function(m) {
  data.frame(module = m, gene = module_genes[[m]], stringsAsFactors = FALSE)
}))

source("02_cnv_methylation/functions/gene_models.R")

res_local <- run_gene_associations(
  module_score_mat = t(S),
  omic_mat = as.matrix(cn_mat),
  sample_anno = meta,
  module_genes = module_genes,
  q1_gene_space = "module",
  parallel = TRUE,
  workers = 25,
  future_plan = "multicore",
  boot_seed = 123L
)


# use gene-level from res_local
res_local$Q1_gene_assoc$geneName <- geneInfo.v25$geneName[match(res_local$Q1_gene_assoc$gene, gsub("\\..*$", "", geneInfo.v25$geneID) ) ]


# Save gene-level results with stable IDs and labels.
saveRDS(res_local, int_file("cnv_gene_associations.RDS"))
gene_table <- add_program_annotations(res_local$Q1_gene_assoc)
write.table(gene_table, table_file("cnv_gene_associations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
source("02_cnv_methylation/functions/gene_plots.R")

# Cytoband annotation for the selected genes in each CNV panel.
suppressPackageStartupMessages({
  library(tibble)
  library(readr)
  library(ggplot2)
  library(ggrepel)
  library(GenomicRanges)
  library(IRanges)
  library(biomaRt)
})

cyto <- read_tsv(
  "https://hgdownload.soe.ucsc.edu/goldenPath/hg38/database/cytoBand.txt.gz",
  col_names = c("chr","start","end","band","stain"),
  show_col_types = FALSE
)

cyto_gr <- GRanges(
  seqnames = cyto$chr,
  ranges   = IRanges(start = cyto$start + 1, end = cyto$end),
  band     = cyto$band
)

options(timeout = 120)
# Direct connection setup for the GRCh38/hg38 Ensembl archive.
mart <- methods::new(
  "Mart",
  biomart = "ENSEMBL_MART_ENSEMBL",
  vschema = "default",
  host = paste0(
    "https://jun2026.archive.ensembl.org",
    ":443/biomart/martservice"
  )
)

# Retrieve the dataset metadata without calling useMart().
mart <- biomaRt::useDataset(
  dataset = "hsapiens_gene_ensembl",
  mart = mart,
  verbose = TRUE
)


source("02_cnv_methylation/functions/cytoband_annotation.R")
# Panels a, b, c and h of Extended Data Fig. 2.
panels <- data.frame(
  module = c("C01_neg", "C17_neg", "C20_pos", "C18_pos"),
  top_n = c(6L, 4L, 20L, 1L), stringsAsFactors = FALSE
)
for (i in seq_len(nrow(panels))) {
  id <- panels$module[i]
  d <- subset(res_local$Q1_gene_assoc, module == id)
  d <- d[order(-abs(d$beta)), ]
  plot_cnv_volcano(
    df = d, out_pdf = fig_file(paste0("cnv_", id, ".pdf")),
    title = paste("Gene-level CNV associations with", program_name(id)),
    fdr_col = "FDR_after_lmm_within_module", beta_col = "beta",
    top_n = panels$top_n[i], top_mode = "abs", mart = mart, cyto_gr = cyto_gr
  )
}
