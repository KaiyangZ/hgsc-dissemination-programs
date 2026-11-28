#!/usr/bin/env Rscript
# Fig. 5c: cancer-proximal stromal-cell proportions.
source("08_histomorphology/functions/setup.R")

library(dplyr)
library(tidyr)
library(purrr)
library(lme4)
library(lmerTest)
library(emmeans)
library(broom.mixed)

source("08_histomorphology/functions/local_proportion_models.R")

# run
tumor_meta <- read_tumor_meta()
local_dens_stats <- readRDS(int_file("local_dens_stats.RDS"))

out <- run_all_pairs_lmm(
  local_dens_stats = local_dens_stats,
  tumor_meta = tumor_meta,
  metrics = "prop_mean_center_avg",
  radii_keep = c(16, 32, 64, 128, 256),
  other_fixed = "low",
  min_n_centers_used = 500L,
  min_frac_nonzero = 0.0,
  do_block_lrt = TRUE,
  global_bh = TRUE
)

# plotting
source("08_histomorphology/functions/plot_local_proportions.R")

c04_colors = c("low" = "#85c8dd", "high" = "#d69045")
c15_colors = c("low" = "#85c8dd", "high" = "#F096A2")

emm_c15_flt <- out$radius_emm %>%
  dplyr::filter(
    center_class == "neoplastic",
    neighbor_class == "connective",
    metric == "prop_mean_center_avg",
    prog == "C15pos",
    other_fixed == "low"
  )

contr_c15_flt <- out$radius_contrasts %>%
  dplyr::filter(
    center_class == "neoplastic",
    neighbor_class == "connective",
    metric == "prop_mean_center_avg",
    prog == "C15pos",
    other_fixed == "low"
  )

emm_c04_flt <- out$radius_emm %>%
  dplyr::filter(
    center_class == "neoplastic",
    neighbor_class == "connective",
    metric == "prop_mean_center_avg",
    prog == "C04pos",
    other_fixed == "low"
  )

contr_c04_flt <- out$radius_contrasts %>%
  dplyr::filter(
    center_class == "neoplastic",
    neighbor_class == "connective",
    metric == "prop_mean_center_avg",
    prog == "C04pos",
    other_fixed == "low"
  )

pl_3 <- plot_emm_three_groups(
  emm_c15_df  = emm_c15_flt,
  emm_c04_df  = emm_c04_flt,
  contr_c15_df = contr_c15_flt,
  contr_c04_df = contr_c04_flt,
  x_var = "radius_um",
  p_var = "p_bh_within_pair",
  y_lab = "prop_mean_center_avg (EMM ±95% CI)",
  x_digits = 0,
  group_colors = c(
    "dual-low" = "#85c8dd",
    "Mes-ECM-high" = "#d69045",
    "Mechano-EMP-high" = "#F096A2"
  )
)

ggplot2::ggsave(fig_file("neoplastic_connective_prop_mean_center_avg_EMM.pdf"),
                pl_3, width = 6.2, height = 4.6, useDingbats = FALSE)


