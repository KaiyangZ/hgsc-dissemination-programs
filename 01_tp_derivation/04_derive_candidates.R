#!/usr/bin/env Rscript

source("01_tp_derivation/functions/setup.R")

source("01_tp_derivation/functions/loading_tests.R")
source("01_tp_derivation/functions/scoring.R")

logZn <- read_required(int_file("logZn-flt-10-10.RDS"))
ica_res <- read_required(int_file("out_deep_k24.RDS"))
validate_fit(ica_res, logZn)
logZn.z <- scale(t(logZn))

mods_stats <- compute_modules(ica_res$consensus_A, colnames(logZn.z), alpha_q = 1e-5)
saveRDS(mods_stats, int_file("loading_statistics.RDS"))
mods_pn_ls <- list()
for (i in seq_len(length(mods_stats))) {
  pos <- subset(mods_stats[[i]], decision & loading > 0)$gene
  neg <- subset(mods_stats[[i]], decision & loading < 0)$gene
  mods_pn_ls[[sprintf("C%02d_pos", i)]] <- pos
  mods_pn_ls[[sprintf("C%02d_neg", i)]] <- neg
}
saveRDS(mods_pn_ls, int_file("mods_pn_ls-k24.RDS"))

# Programs split the canonicalized components into positive and negative sides.
W_programs <- build_program_weights(
  ica_res$consensus_A, colnames(logZn.z), mods_stats,
  split_sign = TRUE, min_genes = 15, canonicalize_sign = TRUE,
  neg_as_magnitude = TRUE, norm = "l2"
)
rownames(W_programs) <- colnames(logZn.z)
saveRDS(W_programs, int_file("W.RDS"))

# Component scoring keeps both signs together and precedes batch testing.
W_components <- build_component_weights(
  ica_res$consensus_A, rownames(logZn), mod_list = mods_stats,
  use_mask = "significant", min_genes = 15,
  canonicalize_sign = TRUE, norm = "l2"
)
rownames(W_components) <- colnames(logZn.z)
saveRDS(W_components, int_file("W_components.RDS"))
S_scores <- score_samples_qr(logZn.z, W_components)
rownames(S_scores) <- rownames(logZn.z)
colnames(S_scores) <- colnames(W_components)
saveRDS(S_scores, int_file("sample_component_scores.RDS"))

pdf(fig_file("loading_distribution.pdf"))
par(mfrow = c(3, 4))
for (m in seq_len(ncol(ica_res$consensus_A))) {
  hist(abs(ica_res$consensus_A[, m]), breaks = 30,
       main = paste0("Comp ", m, ": |loading|"), xlab = "|w|",
       col = "lightgray", border = "white")
}
dev.off()
