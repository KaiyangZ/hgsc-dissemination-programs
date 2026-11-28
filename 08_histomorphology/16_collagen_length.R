#!/usr/bin/env Rscript
# Fig. 5g: mean collagen-fiber length.
source("08_histomorphology/functions/setup.R")

library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(lme4)
library(lmerTest)
library(emmeans)

# NOTE: Collagen edge length was quantified as the mean major-axis length of detected collagen edge components and is reported in pixels.

# ============================================================
# INPUTS expected:
#   collagen_stats: one row per patch with at least:
#     rna (tumor id), slide (slide id),
#     CollagenFiberEdges.Morphology.MajorAxisLength.Mean, cancer_ratio, stroma_ratio
#   tumor_meta: one row per tumor with at least:
#     sample (tumor id), C15pos_status (Mechano-EMP status), C04pos_status (Mes-ECM status)
# ============================================================

# CollagenFiberEdges.Morphology.MajorAxisLength.Mean: fiber length

tumor_meta <- read_tumor_meta()
collagen_stats <- readRDS(int_file("collagen_stats.RDS"))

# -----------------------------
# Config
# -----------------------------
tau_sum_min <- 0.80                # stability filter on (cancer+stroma)

# QC thresholds for "supported" EMM grid points
qc_min_tumors  <- 5L
qc_min_patches <- 200L

# -----------------------------
# Helpers
# -----------------------------
source("08_histomorphology/functions/collagen_support.R")

# ============================================================
# 1) Patch table
# ============================================================
patch_df <- collagen_stats %>%
  mutate(
    cs_sum = cancer_ratio + stroma_ratio,
    ts_balance = ifelse(cs_sum > 0, cancer_ratio / cs_sum, NA_real_)
  ) %>%
  filter(
    is.finite(CollagenFiberEdges.Morphology.MajorAxisLength.Mean),
    is.finite(ts_balance),
    is.finite(cs_sum),
    stroma_ratio > 0,          # collagen features extracted only when stroma>0
    cs_sum >= tau_sum_min
  )

# Patch-level modeling table (cancer_ratio/(cancer_ration + stroma_ratio))
mod_df <- patch_df %>%
  rename(sample = rna) %>%
  inner_join(tumor_meta, by = "sample") %>%
  group_by(sample) %>%
  mutate(
    ts_mean_tumor = mean(ts_balance, na.rm = TRUE)
  ) %>%
  ungroup() %>%
  mutate(
    C15_status = factor(C15pos_status, levels = c("low","high")),
    C04_status = factor(C04pos_status, levels = c("low","high"))
  )

mod_df <- mod_df %>%
  mutate(
    norm_edges = .data[["CollagenFiberEdges.Counts.NormNoOfEdges"]],
    log_norm_edges = log1p(norm_edges)
  ) %>%
  filter(is.finite(log_norm_edges) )

ts_ref <- median(mod_df$ts_balance, na.rm = TRUE)
mod_df <- mod_df %>% mutate(ts_c = ts_balance - ts_ref)

# Status model
fit_stat <- lmer(
  CollagenFiberEdges.Morphology.MajorAxisLength.Mean ~ ts_c * C15_status + ts_c * C04_status + cs_sum + log_norm_edges +
    (1 | sample) + (1 | sample:slide),
  data = mod_df, REML = TRUE
)

cs0 <- median(mod_df$cs_sum, na.rm = TRUE)
logE0 <- median(mod_df$log_norm_edges, na.rm = TRUE)

source("08_histomorphology/functions/plot_collagen.R")

# ============================================================
#  Three-state EMMs across supported local compositions, with P values
#    Each comparison holds the other program at "low"
# ============================================================

# fixed, more interpretable grid in TS space
ts_w_grid_all <- seq(0.05, 0.95, by = 0.05)

# spacing is constant now
grid_step <- 0.05
eps <- 0.5 * grid_step   # = 0.025, i.e. ±0.025 window around each grid point

message("\nFixed grid step = ", grid_step, "  eps = ", eps)

# ---- C15: fix C04_status = low ----
c04_colors = c("low" = "#85c8dd", "high" = "#d69045")
c15_colors = c("low" = "#85c8dd", "high" = "#F096A2")

qc_C15 <- compute_qc_support(
  mod_df = mod_df,
  ts_grid = ts_w_grid_all,
  eps = eps,
  status_var = "C15_status",
  other_fixed = list(C04_status = "low")
)

ts_w_grid_C15 <- qc_C15 %>% filter(ok) %>% pull(ts_grid) %>% sort()
message("\nSupported C15 ts_balance points: ", length(ts_w_grid_C15), " / ", length(ts_w_grid_all))
print(qc_C15)

# ---- C04: fix C15_status = low ----
qc_C04 <- compute_qc_support(
  mod_df = mod_df,
  ts_grid = ts_w_grid_all,
  eps = eps,
  status_var = "C04_status",
  other_fixed = list(C15_status = "low")
)

ts_w_grid_C04 <- qc_C04 %>% filter(ok) %>% pull(ts_grid) %>% sort()
message("\nSupported C04 ts_balance points: ", length(ts_w_grid_C04), " / ", length(ts_w_grid_all))
print(qc_C04)

# plot in one figure
ts_w_grid_3 <- sort(intersect(ts_w_grid_C15, ts_w_grid_C04))
message("\nSupported 3-group ts_balance points: ", length(ts_w_grid_3))

# ---- one EMM object over the interaction ----
emm_int_3 <- emmeans(
  fit_stat, ~ C15_status * C04_status | ts_c,
  at = list(
    ts_c = ts_w_grid_3 - ts_ref,
    cs_sum = cs0,
    log_norm_edges = logE0
  )
)

p_3 <- plot_emm_three_groups_with_p(
  emm_int_3,
  x_var = "ts_balance",
  x_offset = ts_ref,
  y_lab = "Collagen length (EMM ±95% CI)",
  group_levels = c("dual-low", "Mes-ECM-high", "Mechano-EMP-high") ,
  group_colors = c(
    "dual-low" = "#85c8dd",
    "Mes-ECM-high"     = "#d69045",
    "Mechano-EMP-high"     = "#F096A2"
  )
)

ggsave(fig_file("collagen_len_EMM_supported.pdf"), p_3,
       width = 12, height = 5, useDingbats = FALSE)


saveRDS(list(model = fit_stat, data = mod_df, emm = emm_int_3,
             qc_C15 = qc_C15, qc_C04 = qc_C04, ts_ref = ts_ref),
        int_file("collagen_length_results.RDS"))
