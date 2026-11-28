#!/usr/bin/env Rscript

source("01_tp_derivation/functions/setup.R")

# 1. Gene-set over-representation analysis
library(dplyr)
library(tidyr)

if (file.exists(cfg$inputs$msigdbr_snapshot)) {
  gsets <- read_input(cfg$inputs$msigdbr_snapshot)
} else {
  library(msigdbr)
  gs.react <- msigdbr(db_species = "HS", collection = "C2", subcollection = "CP:REACTOME" )
  gs.wiki <- msigdbr(db_species = "HS", collection = "C2", subcollection = "CP:WIKIPATHWAYS" )

  gs.hm <- msigdbr(db_species = "HS", collection = "H" )

  gsets <- rbind(gs.hm, gs.react,  gs.wiki)


}
stopifnot(is.data.frame(gsets), all(c("ensembl_gene", "gs_name") %in% names(gsets)))
saveRDS(gsets, int_file("msigdbr_gsets.RDS"))

# convert gs to list
gsets <- split(gsets$ensembl_gene, gsets$gs_name)

gset_size <- vapply(gsets, length, integer(1))

gsets <- gsets[
  gset_size >= 20 & gset_size <= 1000
]

# load gene modules
mods_pn_ls <- read_required(int_file("mods_pn_preORA.RDS"))

geneInfo <- read_gene_info()

# convert gene names in our gene modules to ensembl id
mods_pn_ls_id <- lapply(mods_pn_ls, function(x){
                    x = gsub("\\..*$", "", geneInfo$geneID[match(x, geneInfo$uniqName) ] )
                    return(x)
                   })

# get detected protein-coding genes as background
dec <- read_required(int_file("modelGeneVar.RDS"))

dec$geneID <- gsub("\\..*$", "", geneInfo$geneID[match(rownames(dec), geneInfo$uniqName ) ] )
N = nrow(dec)

bg_genes <- dec$geneID
if (anyNA(bg_genes) || anyDuplicated(bg_genes) || any(bg_genes == "", na.rm = TRUE)) {
  warning("ORA background contains missing/duplicate/empty IDs. ",
          "inspect the mapping before release. No automatic deduplication was applied.")
}

# restrict gene sets to the same universe
gsets_bg <- lapply(gsets, function(x) {
  x <- unique(as.character(x))
  intersect(x, bg_genes)
})

gset_size <- vapply(gsets_bg, length, integer(1))

gsets_bg <- gsets_bg[
  gset_size >= 20 & gset_size <= 1000
]

source("01_tp_derivation/functions/ora.R")

# run ORA
hyper_stats <- lapply(mods_pn_ls_id, run_ora_one, gsets_bg = gsets_bg, bg_genes = bg_genes)

saveRDS(hyper_stats, file = int_file("hyper_stats.RDS"))

# summarize ORA
alpha <- 0.01
min_overlap <- 5

ora_all <- bind_rows(hyper_stats, .id = "module") %>%
  mutate(
    neglog10FDR = -log10(pmax(padj, .Machine$double.xmin)),
    gene_ratio_label = paste0(K, "/", D),
    bg_ratio_label = paste0(S, "/", N)
  )

saveRDS(ora_all, int_file("ora_all.RDS"))

# significant enriched gene sets
ora_sig_df <- ora_all %>%
  filter(
    !is.na(padj),
    padj < alpha,
    K >= min_overlap,
    fold_enrichment > 1
  ) %>%
  arrange(module, padj, desc(fold_enrichment), desc(K))

# save top gene sets
make_top_list <- function(df, n) {
  split_df <- df %>%
    group_by(module) %>%
    slice_head(n = n) %>%
    ungroup()

  split(split_df$gset, split_df$module)
}

ora_top10 <- make_top_list(ora_sig_df, 10)

saveRDS(ora_top10, file = int_file("ora_top10.RDS"))

saveRDS(ora_sig_df, int_file("ora_significant.RDS"))

# 2. Program filtering and sample scoring
source("01_tp_derivation/functions/scoring.R")

W_flt <- read_required(int_file("W_preORA.RDS"))
mods_pn_flt <- read_required(int_file("mods_pn_preORA.RDS"))
ora_top10 <- read_required(int_file("ora_top10.RDS"))

keep_list <- ora_top10
stopifnot(is.list(keep_list), length(keep_list) > 0L, !is.null(names(keep_list)),
            !anyNA(names(keep_list)), !anyDuplicated(names(keep_list)))

all_candidates <- read_required(int_file("mods_pn_ls-k24.RDS"))
W_candidate <- read_required(int_file("W.RDS"))
batch_ids <- read_required(int_file("batch_associated_component_ids.RDS"))
ids <- names(all_candidates)
audit <- data.frame(
  program_id = ids, n_genes = lengths(all_candidates),
  passes_min_genes = ids %in% colnames(W_candidate),
  batch_associated = sub("_(pos|neg)$", "", ids) %in% batch_ids,
  tested_in_ora = ids %in% colnames(W_flt),
  passes_ora = ids %in% names(ora_top10),
  retained = ids %in% names(keep_list), stringsAsFactors = FALSE
)
audit$selection_source <- "ora_top10.RDS"
write.table(audit, table_file("program_selection_audit.tsv"), sep = "\t",
            quote = FALSE, row.names = FALSE)

# Preserve the order of W columns, including the final pre-scoring filter.
W_flt <- W_flt[, which(colnames(W_flt) %in% names(keep_list)), drop = FALSE]
mods_pn_flt <- mods_pn_flt[colnames(W_flt)]
saveRDS(W_flt, int_file("W-flt.RDS"))
saveRDS(mods_pn_flt, int_file("mods_pn_ls.RDS"))
saveRDS(keep_list, int_file("program_selection_used.RDS"))

logZn <- read_required(int_file("logZn-flt-10-10.RDS"))
validate_expression(logZn)
stopifnot(identical(rownames(logZn), rownames(W_flt)))
logZn.z <- scale(t(logZn))

# "raw" means coefficients before output z-scoring, not unnormalized RNA counts.
S_flt <- score_samples_qr(logZn.z, W_flt)
S_flt_raw <- score_samples_qr(logZn.z, W_flt, zscore_output = FALSE)
saveRDS(S_flt, int_file("sample_gm_scores.RDS"))
saveRDS(S_flt_raw, int_file("sample_gm_scores_raw.RDS"))

G <- crossprod(W_flt)
eig <- eigen(G, symmetric = TRUE, only.values = TRUE)$values
diagnostics <- list(lam_min = min(eig), lam_max = max(eig),
                    cond = if (min(eig) > 0) max(eig) / min(eig) else Inf,
                    max_offdiag = max(abs(G - diag(diag(G)))))

print(diagnostics)

