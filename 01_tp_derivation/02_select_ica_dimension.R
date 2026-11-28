#!/usr/bin/env Rscript
# Extended Data Fig. 1a: ICA screening stability diagnostics.

source("01_tp_derivation/functions/setup.R")

n_workers <- 55L 

# 1. PCA parallel analysis
source("01_tp_derivation/functions/pca_parallel_analysis.R")

logZn <- read_required(int_file("logZn-flt-10-10.RDS"))

pca_kmax <- pca_parallel_k_par(
  t(logZn),
  B       = 200,
  q       = 0.95,
  center  = TRUE,
  scale.  = TRUE,
  j_max   = 150,
  n_workers = n_workers,
  seed    = 123
)

saveRDS(pca_kmax, file = int_file("pca_kmax.RDS"))

# 2. Consensus ICA screening
source("01_tp_derivation/functions/ica_consensus.R")

logZn <- read_required(int_file("logZn-flt-10-10.RDS"))
pa <- read_required(int_file("pca_kmax.RDS"))

logZn.z <- scale(t(logZn) )

# ceiling for k
k_max <- pa$k_max

# Reuse 150 PCs; gene_subsample = NULL uses all selected genes.
out_scan <- pick_k_fastica_icasso_par_pcareduced(
  X = logZn.z,
  k_grid = 2:k_max,
  k_max  = k_max,
  d      = 150,
  n_init = 100,
  n_workers = n_workers,
  seed   = 123,
  gene_subsample = NULL
)
saveRDS(out_scan, file = int_file("out_scan_2_ninit100.RDS"))

# 3. Diagnostic plots 
out_scan <- read_required(int_file("out_scan_2_ninit100.RDS"))

# Plot the screening diagnostics and mark the selected choice, k = 24.
k_table <- out_scan$table

library(ggplot2)
library(dplyr)
library(tidyr)
library(scales)

# Mean component stability
pdf(fig_file("stability.pdf"), width = 3, height = 3)
print(
ggplot(k_table, aes(k, stab_mean)) +
  geom_vline(xintercept = 24, linetype = "dashed", linewidth = 0.4, color = "red") +
  geom_point(size = 0.6) +
  geom_point(
    data = subset( k_table, k == 24),
    aes(x = k, y = stab_mean),
    shape = 8,
    size = 2.2,
    stroke = 0.8
  ) +
  labs(y = "Average component stability", x = "k") +
  coord_cartesian(ylim = c(0, 1)) +
  theme_bw()
)
dev.off()

# Fraction of components with stability >= 0.75
compute_frac_stable <- function(stab_by_k, ks, thresholds = 0.75) {
  stopifnot(length(stab_by_k) == length(ks))
  purrr::map2_df(stab_by_k, ks, ~{
    cs <- .x
    tibble(thr = thresholds,
           frac = purrr::map_dbl(thresholds, ~mean(cs >= .x, na.rm = TRUE)),
           n_stable = purrr::map_int(thresholds, ~sum(cs >= .x, na.rm = TRUE)),
           n_comp = sum(is.finite(cs))) %>%
      mutate(k = .y)
  })
}

df_frac <- compute_frac_stable(out_scan$stab_by_k, out_scan$table$k)

pdf(fig_file("frac_stable.pdf"), width = 3, height = 3)
print(
ggplot(df_frac, aes(x = k, y = frac)) +
  geom_vline(xintercept = 24, linetype = "dashed", linewidth = 0.4, color = "red") +
  geom_point(size = 0.6) +
  geom_point(
    data = subset(df_frac,thr == 0.75 & k == 24),
    aes(x = k, y = frac),
    shape = 8,
    size = 2.2,
    stroke = 0.8
  ) +
  scale_y_continuous(labels = scales::percent_format(accuracy = 1), limits = c(0,1)) +
  labs(x = "k", y = "Fraction stable components") +
  theme_bw()
)
dev.off()

saveRDS(24L, int_file("selected_k.RDS"))
write.table(k_table, table_file("ica_screening.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

