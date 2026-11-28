#!/usr/bin/env Rscript

source("01_tp_derivation/functions/setup.R")

run_batch_bootstrap <- FALSE # optional B = 2000 confidence intervals

source("01_tp_derivation/functions/batch_association.R")

meta <- read_input(cfg$inputs$metadata)
required <- c("Sample_name_unique", "batch", 
              "Patient", "tissueSite", "treatmentPhase")
stopifnot(all(required %in% names(meta)))

meta$patient <- meta$Patient
S_comp <- read_required(int_file("sample_component_scores.RDS"))

stopifnot(identical(rownames(S_comp), as.character(meta$Sample_name_unique)))
stopifnot(identical(colnames(S_comp), sprintf("C%02d", seq_len(ncol(S_comp)))))
if (anyNA(meta[, c("batch", "patient", "tissueSite", "treatmentPhase")])) {
  stop("Batch-model metadata contain missing values; resolve them before fitting.")
}
comp_res_pooled <- test_batch_matrix_pooled(
  S_comp, meta, id_prefix = "Comp", B = NULL, seed = 12345
)
saveRDS(comp_res_pooled, int_file("comp_res_pooled.RDS"))
write.table(comp_res_pooled, table_file("component_batch_associations.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

if (isTRUE(run_batch_bootstrap)) {
  comp_res_pooled_ci <- test_batch_matrix_pooled(
    S_comp, meta, id_prefix = "Comp", B = 2000, seed = 12345
  )
  saveRDS(comp_res_pooled_ci, int_file("comp_res_pooled-ci.RDS"))
}

batchy <- comp_res_pooled$feature_id[
  which(comp_res_pooled$R2_batch > 0.2 & comp_res_pooled$p_batch < 0.01)
]
batchy_ids <- sprintf("C%02d", as.integer(sub("^Comp_", "", batchy)))
saveRDS(batchy_ids, int_file("batch_associated_component_ids.RDS"))

# Subset the jointly estimated scores after batch exclusion.
S_component_filtered <- S_comp[, !colnames(S_comp) %in% batchy_ids, drop = FALSE]
saveRDS(S_component_filtered, int_file("sample_component_scores_batch_filtered.RDS"))

W <- read_required(int_file("W.RDS"))
mods_pn_ls <- read_required(int_file("mods_pn_ls-k24.RDS"))
keep <- !sub("_(pos|neg)$", "", colnames(W)) %in% batchy_ids
W_preora <- W[, keep, drop = FALSE]
saveRDS(W_preora, int_file("W_preORA.RDS"))
saveRDS(mods_pn_ls[colnames(W_preora)], int_file("mods_pn_preORA.RDS"))

# The display now uses the exact downstream exclusion rule (both conditions).
library(ggplot2)
d <- comp_res_pooled
d$excluded <- d$feature_id %in% batchy
d <- d[order(d$R2_batch), , drop = FALSE]
d$component <- factor(d$feature_id, levels = d$feature_id)
p <- ggplot(d, aes(R2_batch, component, color = excluded)) +
  geom_vline(xintercept = 0.2, linetype = "dashed") +
  geom_point(size = 2) +
  scale_color_manual(values = c(`FALSE` = "#3B3B3B", `TRUE` = "#D55E00"),
                     labels = c(`FALSE` = "Kept", `TRUE` = "Excluded")) +
  labs(x = expression(Delta * R^2 ~ "(batch)"), y = "ICA component", color = NULL) +
  theme_minimal(base_size = 12)
pdf(fig_file("batch_associations.pdf"), width = 5, height = 6)
print(p)
dev.off()

