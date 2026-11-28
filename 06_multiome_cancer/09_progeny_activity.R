#!/usr/bin/env Rscript
# Paired PROGENy pathway activities; Fig. 3k,m and Extended Data Fig. 7e.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(decoupleR)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(ggplot2)
})

min_cells <- 10
min_pairs <- 3

ref_status <- "dual-low"
contrasts_use <- c(
  "Mes-ECM-high",   
  "Mechano-EMP-high",  
  "dual-high"  
)

# bubble-plot settings:
#   plot_effect_metric: "mean_delta" or "dz"
#   plot_fdr_scope:     "global" or "within"
#plot_effect_metric <- "mean_delta"
plot_effect_metric <- "dz"
plot_fdr_scope <- "global"

# load data and run PROGENy
ovca <- readRDS( int_file("harmonized.RDS")) # cancer

net <- decoupleR::get_progeny(
  organism = "human",
  top = 500
)

saveRDS(net, int_file("PROGENy_network_used.RDS"))

# Run MLM on the cell-level normalized expression matrix.
# cell-level scores are aggregated to sample-state pseudobulks.
acts <- decoupleR::run_mlm(
  mat = as.matrix(ovca@assays$RNA$data),
  net = net,
  .source = "source",
  .target = "target",
  .mor = "weight",
  minsize = 5
)

saveRDS(acts, file = int_file("PROGENy_cell_level_activities.RDS"))

rm(ovca)

# prepare metadata
meta <- readRDS(int_file("metaInfo.RDS")) # cancer, pair with harmonized.RDS
meta <- normalize_cancer_metadata(meta)

meta <- meta %>%
  transmute(
    condition = as.character(cell),
    patient_id = as.character(patient_id),
    tissue = as.character(tissue),
    cancer_state = as.character(cancer_state)
  )

acts <- acts %>%
  transmute(
    condition = as.character(condition),
    source = as.character(source),
    activity = as.numeric(score)
  ) %>%
  left_join(meta, by = "condition")

# create sample-state pseudobulk pathway scores

# One pseudobulk per:
#   patient_id x tissue x cancer_state
# For each PROGENy pathway, the pseudobulk score is the mean of the
# cell-level pathway scores. Groups with fewer than min_cells are removed.

pb_sample_long <- acts %>%
  group_by(patient_id, tissue, cancer_state, source) %>%
  summarise(
    n_cells = n_distinct(condition),
    pathway_activity = mean(activity),
    .groups = "drop"
  ) %>%
  filter(n_cells >= min_cells) %>%
  mutate(
    sample = paste(patient_id, tissue, sep = "||"),
    .before = cancer_state
  ) %>%
  arrange(patient_id, tissue, cancer_state, source)

# wide version
pb_sample <- pb_sample_long %>%
  pivot_wider(
    id_cols = c(
      patient_id,
      tissue,
      sample,
      cancer_state,
      n_cells
    ),
    names_from = source,
    values_from = pathway_activity
  )

saveRDS(pb_sample, file = int_file("PROGENy_pb_sample.RDS"))

# =========================================================
# compute matched sample deltas
#    delta = contrast pseudobulk - matched dual-low pseudobulk
# =========================================================

make_sample_delta <- function(
    pb_long,
    contrast_status,
    ref_status = "dual-low"
) {
  comp <- pb_long %>%
    filter(cancer_state == contrast_status) %>%
    transmute(
      patient_id,
      tissue,
      sample,
      source,
      n_cells_comp = n_cells,
      activity_comp = pathway_activity
    )

  ref <- pb_long %>%
    filter(cancer_state == ref_status) %>%
    transmute(
      patient_id,
      tissue,
      sample,
      source,
      n_cells_ref = n_cells,
      activity_ref = pathway_activity
    )

  inner_join(
    comp,
    ref,
    by = c("patient_id", "tissue", "sample", "source")
  ) %>%
    mutate(
      comparison = factor(paste0(contrast_status, " vs ", ref_status),
                          levels = comparison_levels),
      delta = activity_comp - activity_ref,
      .before = 1
    ) %>%
    arrange(source, patient_id, tissue)
}

sample_delta <- map_dfr(
  contrasts_use,
  ~ make_sample_delta(
    pb_long = pb_sample_long,
    contrast_status = .x,
    ref_status = ref_status
  )
)

saveRDS(
  sample_delta,
  file = int_file("PROGENy_sample_psdbk_matched_deltas_vs_LL.RDS")
)

write.table(
  sample_delta,
  file = table_file("PROGENy_sample_psdbk_matched_deltas_vs_LL.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# inspect available matched patient-tissue units
message("Matched patient-tissue units per comparison:")
print(
  sample_delta %>%
    distinct(comparison, sample) %>%
    count(comparison, name = "n_matched_sample")
)

message("Matched patient-tissue units per comparison and tissue:")
print(
  sample_delta %>%
    distinct(comparison, patient_id, tissue, sample) %>%
    count(comparison, tissue, name = "n_matched_sample")
)

message("Matched units and cell counts:")
print(
  sample_delta %>%
    distinct(
      comparison,
      patient_id,
      tissue,
      sample,
      n_cells_comp,
      n_cells_ref
    ) %>%
    arrange(comparison, patient_id, tissue)
)

# One-sample t-tests across matched patient-tissue deltas

# For each pathway and comparison, test H0: mean(delta) = 0.
# This is equivalent to a paired t-test on the matched pseudobulk scores.
# dz is the paired standardized effect size:
#   dz = mean(delta) / sd(delta)

safe_direction_consistency <- function(delta) {
  delta <- delta[is.finite(delta)]
  n <- length(delta)

  if (n == 0) {
    return(NA_real_)
  }

  max(
    sum(delta > 0),
    sum(delta < 0)
  ) / n
}

safe_delta_test <- function(delta, min_pairs = 3) {
  delta <- delta[is.finite(delta)]

  n <- length(delta)
  mean_delta <- if (n > 0) mean(delta) else NA_real_
  sd_delta <- if (n > 1) sd(delta) else NA_real_

  base_result <- tibble(
    n_pairs = n,
    mean_delta = mean_delta,
    sd_delta = sd_delta,
    dz = ifelse(
      is.finite(sd_delta) && sd_delta > 0,
      mean_delta / sd_delta,
      NA_real_
    ),
    n_pos = sum(delta > 0),
    n_neg = sum(delta < 0),
    direction_consistency = safe_direction_consistency(delta)
  )

  if (n < min_pairs || !is.finite(sd_delta) || sd_delta == 0) {
    return(
      base_result %>%
        mutate(
          t_stat = NA_real_,
          p_value = NA_real_
        )
    )
  }

  tt <- t.test(delta, mu = 0)

  base_result %>%
    mutate(
      t_stat = unname(tt$statistic),
      p_value = tt$p.value
    )
}

res_sample <- sample_delta %>%
  group_by(comparison, source) %>%
  group_modify(
    ~ safe_delta_test(.x$delta, min_pairs = min_pairs)
  ) %>%
  ungroup() %>%
  group_by(comparison) %>%
  mutate(
    FDR_within_comparison = p.adjust(p_value, method = "BH"),
    neg_log10FDR_within = -log10(
      pmax(FDR_within_comparison, .Machine$double.xmin)
    )
  ) %>%
  ungroup() %>%
  mutate(
    FDR_global = p.adjust(p_value, method = "BH"),
    neg_log10FDR_global = -log10(
      pmax(FDR_global, .Machine$double.xmin)
    )
  ) %>%
  arrange(comparison, FDR_global, source)

saveRDS(
  res_sample,
  file = int_file("PROGENy_sample_psdbk_delta_ttest_vs_LL.RDS")
)

write.table(
  res_sample,
  file = table_file("PROGENy_sample_psdbk_delta_ttest_vs_LL.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# Separate bubble plot for each comparison

# x-axis: PROGENy pathway
# y-axis: paired mean delta or dz
# color: comparison
# size: -log10(global FDR) or -log10(within-comparison FDR)

comparison_colors <- c(
  "Mechano-EMP-high vs dual-low" = "#F096A2",
  "Mes-ECM-high vs dual-low" = "#d69045",
  "dual-high vs dual-low" = "#BA98C6"
)

comparison_file_tags <- c(
  "Mechano-EMP-high vs dual-low" = "MechanoEMP_vs_dualLow",
  "Mes-ECM-high vs dual-low" = "MesECM_vs_dualLow",
  "dual-high vs dual-low" = "dualHigh_vs_dualLow"
)

if (!plot_effect_metric %in% c("mean_delta", "dz")) {
  stop("plot_effect_metric must be either 'mean_delta' or 'dz'.")
}

if (!plot_fdr_scope %in% c("global", "within")) {
  stop("plot_fdr_scope must be either 'global' or 'within'.")
}

plot_effect_label <- switch(
  plot_effect_metric,
  mean_delta = "Paired mean delta in PROGENy activity",
  dz = expression(paste("Paired standardized effect, ", d[z]))
)

plot_fdr_col <- switch(
  plot_fdr_scope,
  global = "neg_log10FDR_global",
  within = "neg_log10FDR_within"
)

plot_fdr_label <- switch(
  plot_fdr_scope,
  global = expression(-log[10]~"global FDR"),
  within = expression(-log[10]~"within-comparison FDR")
)

# Use the same dot-size scale in all three separate plots.
# Pathways are ordered independently within each comparison according to the
# selected effect metric (mean_delta or dz), from lowest to highest.
# Statistical significance is defined using the selected FDR scope:
#   solid point: FDR <= 0.05
#   open circle: FDR > 0.05
plot_fdr_raw_col <- switch(
  plot_fdr_scope,
  global = "FDR_global",
  within = "FDR_within_comparison"
)

plot_df <- res_sample %>%
  mutate(
    plot_effect = .data[[plot_effect_metric]],
    plot_size = .data[[plot_fdr_col]],
    plot_fdr = .data[[plot_fdr_raw_col]],
    significance = case_when(
      !is.na(plot_fdr) & plot_fdr <= 0.05 ~ "FDR <= 0.05",
      !is.na(plot_fdr) & plot_fdr > 0.05 ~ "FDR > 0.05",
      TRUE ~ NA_character_
    )
  ) %>%
  filter(
    is.finite(plot_effect),
    is.finite(plot_size),
    !is.na(significance)
  )

# Shared size limits ensure that identical -log10(FDR) values have identical
# point sizes in all three plots.
max_plot_size <- max(plot_df$plot_size, na.rm = TRUE)
if (!is.finite(max_plot_size) || max_plot_size <= 0) {
  max_plot_size <- 1
}

plot_progeny_comparison <- function(comparison_name) {
  df <- plot_df %>%
    filter(comparison == comparison_name) %>%
    arrange(desc(plot_effect), source) %>%
    mutate(
      source = factor(source, levels = unique(source)),
      significance = factor(
        significance,
        levels = c("FDR <= 0.05", "FDR > 0.05")
      )
    )

  if (nrow(df) == 0) {
    warning("No finite results available for: ", comparison_name)
    return(NULL)
  }

  ggplot(
    df,
    aes(
      x = source,
      y = plot_effect,
      color = comparison,
      size = plot_size,
      shape = significance
    )
  ) +
    geom_hline(
      yintercept = 0,
      linetype = "dashed",
      linewidth = 0.4,
      color = "grey50"
    ) +
    geom_point(alpha = 0.95, stroke = 0.7) +
    scale_color_manual(
      values = comparison_colors,
      guide = "none"
    ) +
    scale_shape_manual(
      name = NULL,
      values = c(
        "FDR <= 0.05" = 16,
        "FDR > 0.05" = 1
      ),
      drop = FALSE
    ) +
    scale_size_continuous(
      name = plot_fdr_label,
      limits = c(0, max_plot_size),
      range = c(0.8, 5.2)
    ) +
    scale_x_discrete(drop = FALSE) +
    labs(
      x = "PROGENy pathway",
      y = plot_effect_label,
      title = comparison_name
    ) +
    theme_classic(base_size = 11) +
    theme(
      axis.text.x = element_text(
        angle = 45,
        hjust = 1,
        vjust = 1,
        color = "black"
      ),
      axis.text.y = element_text(color = "black"),
      axis.line = element_line(linewidth = 0.4),
      axis.ticks = element_line(linewidth = 0.35),
      plot.title = element_text(face = "bold", hjust = 0.5),
      legend.position = "right"
    )
}

for (cmp in names(comparison_file_tags)) {
  p <- plot_progeny_comparison(cmp)

  if (!is.null(p)) {
    output_file <- fig_file(paste0(
      "PROGENy_",
      comparison_file_tags[[cmp]],
      "_",
      plot_effect_metric,
      "_size_",
      plot_fdr_scope,
      "FDR.pdf"
    ))

    ggsave(
      filename = output_file,
      plot = p,
      width = 5,
      height = 3
    )
  }
}
