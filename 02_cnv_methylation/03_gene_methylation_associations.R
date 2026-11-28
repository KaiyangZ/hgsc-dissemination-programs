#!/usr/bin/env Rscript
# Extended Data Fig. 2d–g,i: gene-level DNA-methylation associations.

library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(scales)

source("02_cnv_methylation/functions/setup.R")

# load meta data
meta <- as.data.frame(readRDS(cfg$inputs$metadata))

# load the score object
S <- readRDS(tp_int_file("sample_gm_scores.RDS"))

# load m-values
sample.anno <- readRDS(paths$methylation_metadata)
mval <- readRDS(paths$methylation_matrix)

# Match treatment-naïve RNA samples to the methylation cohort.
# Keep the shared metadata order; use the same explicit ID map as the joint analysis.
stopifnot(!anyNA(sample.anno$RNA_sample), !anyNA(sample.anno$sample),
          !anyDuplicated(sample.anno$RNA_sample), !anyDuplicated(sample.anno$sample))
meta <- subset(meta, treatmentPhase == "p" &
                     Sample_name_unique %in% sample.anno$RNA_sample)
rownames(meta) <- meta$Sample_name_unique
S <- S[meta$Sample_name_unique, , drop = FALSE]
rownames(S) <- sample.anno$sample[match(rownames(S), sample.anno$RNA_sample)]

# reg_mat: gene x sample methylation or CNV matrix
# scores: module x sample score matrix
# sample_anno: data.frame(sample, tissueSite, patient, etc.)
# module_genes: named list of module -> gene vector

mods_pn_ls <- readRDS(tp_int_file("mods_pn_ls.RDS"))
geneInfo.v25 <- read.table(cfg$inputs$gene_info, header = T, stringsAsFactors=F, sep = "\t")

mods_pn_ls_ids <- lapply(mods_pn_ls, function(x) {
  x_id <- geneInfo.v25$geneID[match(x, geneInfo.v25$uniqName)]
  x_id <- gsub("\\..*$", "", x_id)
  return(x_id)
})
module_genes <- lapply(mods_pn_ls_ids, intersect, rownames(mval))
module_genes <- do.call(rbind, lapply(names(module_genes), function(m) {
  data.frame(module = m, gene = module_genes[[m]], stringsAsFactors = FALSE)
}))

source("02_cnv_methylation/functions/gene_models.R")

res_local <- run_gene_associations(
  module_score_mat = t(S), # S was subset by sample rows above
  omic_mat = as.matrix(mval),
  sample_anno = sample.anno,
  module_genes = module_genes,
  q1_gene_space = "module",
  parallel = TRUE,
  workers = 25,
  future_plan = "multicore",
  boot_seed = 123L
)


### check gene-level results
res_local$Q1_gene_assoc$geneName <- geneInfo.v25$geneName[match(res_local$Q1_gene_assoc$gene, gsub("\\..*$", "", geneInfo.v25$geneID) ) ]


# Save gene-level results with stable IDs and labels.
saveRDS(res_local, int_file("methylation_gene_associations.RDS"))
gene_table <- add_program_annotations(res_local$Q1_gene_assoc)
write.table(gene_table, table_file("methylation_gene_associations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
source("02_cnv_methylation/functions/gene_plots.R")
# Panels d, e, f, g and i of Extended Data Fig. 2.
for (id in c("C08_pos", "C18_neg", "C04_pos", "C15_pos", "C18_pos")) {
  d <- subset(res_local$Q1_gene_assoc, module == id)

  if (id %in% c("C04_pos", "C15_pos")) {
    d <- d[order(-d$pR2_after_lmm), ]
  } else {
    d <- d[order(d$beta), ]
  }
  plot_methylation_volcano(
    df = d, out_pdf = fig_file(paste0("methylation_", id, ".pdf")),
    title = paste("Gene-level DNA methylation associations with", program_name(id)),
    fdr_col = "FDR_after_lmm_within_module", beta_col = "beta",
    top_n = 10, top_mode = "abs"
  )
}
