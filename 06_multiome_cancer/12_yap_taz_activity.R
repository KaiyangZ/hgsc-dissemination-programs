#!/usr/bin/env Rscript
# Paired YAP/TAZ mechanoregulation scores; Fig. 3h.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(UCell)
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(stringr)

  library(ggplot2)
  library(ggrepel)
  library(gghalves)
  library(ggpubr)
})

# load UCell scores
ovca <- readRDS(int_file("harmonized.RDS")) # cancer
ovca@meta.data <- normalize_cancer_metadata(ovca@meta.data)

# WP_MECHANOREGULATION_AND_PATHOLOGY_OF_YAPTAZ_VIA_HIPPO_AND_NONHIPPO_MECHANISMS from c2.all.v7.5.1.symbols.gmt
gset_mecha <- list()
gset_mecha[["YAP/TAZ Mechanoregulation"]] <-
    readLines(file.path(cfg$annotations_dir, "YAP_TAZ_Mechanoregulation.txt"))[-1]

DefaultAssay(ovca) <- "RNA"

ovca <- AddModuleScore_UCell(ovca, features =  gset_mecha )

meta <- ovca@meta.data
# UCell appends _UCell to the signature name. The supplied script referenced
# an undefined gsets vector; make that input and its plotting label explicit.
score_column <- paste0(names(gset_mecha), "_UCell")
stopifnot(length(score_column) == 1L, score_column %in% colnames(meta))
gsets <- names(gset_mecha)
meta[[gsets]] <- meta[[score_column]]

rm(ovca)

# =========================================================
# 1. Pseudobulk mean function
# =========================================================
make_score_psdbk <- function(score_df, group_vars, gsets, min_cells = 1) {

  group_df <- score_df %>%
    select(all_of(group_vars)) %>%
    mutate(across(everything(), as.character))

  group_id <- interaction(group_df, drop = TRUE, sep = "||")

  score_mat <- score_df %>%
    select(all_of(gsets)) %>%
    as.matrix()

  summed <- rowsum(
    score_mat,
    group = group_id,
    reorder = FALSE
  )

  n_cells_tab <- table(group_id)
  n_cells <- as.numeric(n_cells_tab[rownames(summed)])

  mean_mat <- sweep(summed, 1, n_cells, "/")

  pb_meta <- as_tibble(
    do.call(rbind, strsplit(rownames(mean_mat), "\\|\\|")),
    .name_repair = "minimal"
  ) %>%
    setNames(group_vars) %>%
    mutate(n_cells = n_cells)

  pb <- bind_cols(
    pb_meta,
    as_tibble(mean_mat, .name_repair = "minimal")
  ) %>%
    filter(n_cells >= min_cells)

  return(pb)
}

# =========================================================
# 2. Make patient-tissue-state pseudobulk
# =========================================================

min_cells <- 10
ref_status <- "dual-low"

contrasts_use <- c(
  "Mechano-EMP-high",
  "Mes-ECM-high",
  "dual-high"
)

pb_sample <- make_score_psdbk(
  score_df = meta,
  group_vars = c("patient_id", "tissue", "cancer_state"),
  gsets = gsets,
  min_cells = min_cells
) %>%
  mutate(
    pat_tissue = paste(patient_id, tissue, sep = "||")
  )


# =========================================================
# 3. Compute matched patient-tissue deltas
#    delta = contrast pseudobulk - matched dual-low pseudobulk
# =========================================================

make_sample_delta <- function(
    pb,
    contrast_status,
    ref_status = "dual-low"
) {
  gset_cols <- setdiff(
    colnames(pb),
    c("patient_id", "tissue", "pat_tissue", "cancer_state", "n_cells")
  )

  comp <- pb %>%
    filter(cancer_state == contrast_status) %>%
    select(patient_id, tissue, pat_tissue, n_cells, all_of(gset_cols)) %>%
    rename(n_cells_comp = n_cells)

  ref <- pb %>%
    filter(cancer_state == ref_status) %>%
    select(patient_id, tissue, pat_tissue, n_cells, all_of(gset_cols)) %>%
    rename(n_cells_ref = n_cells)

  matched <- inner_join(
    comp,
    ref,
    by = c("patient_id", "tissue", "pat_tissue"),
    suffix = c("_comp", "_ref")
  )

  delta_mat <- map_dfc(gset_cols, function(gset) {
    tibble(
      !!gset := matched[[paste0(gset, "_comp")]] -
        matched[[paste0(gset, "_ref")]]
    )
  })

  bind_cols(
    matched %>%
      select(patient_id, tissue, pat_tissue, n_cells_comp, n_cells_ref),
    delta_mat
  ) %>%
    mutate(
      comparison = factor(paste0(contrast_status, " vs ", ref_status),
                          levels = comparison_levels),
      .before = 1
    )
}

sample_delta <- map_dfr(
  contrasts_use,
  ~ make_sample_delta(
    pb = pb_sample,
    contrast_status = .x,
    ref_status = ref_status
  )
)


# =========================================================
# 4. Inspect available matched patient-tissue units
# =========================================================

print(
  sample_delta %>%
    count(comparison)
)

print(
  sample_delta %>%
    count(comparison, tissue)
)

print(
  sample_delta %>%
    select(comparison, patient_id, tissue, pat_tissue, n_cells_comp, n_cells_ref) %>%
    arrange(comparison, patient_id, tissue)
)


# =========================================================
# 5. Test across matched patient-tissue deltas
#    One-sample t-test on deltas; equivalent to paired t-test
# =========================================================

safe_direction_consistency <- function(delta) {
  delta <- delta[is.finite(delta)]
  n <- length(delta)

  if (n == 0) {
    return(NA_real_)
  }

  max(
    sum(delta > 0, na.rm = TRUE),
    sum(delta < 0, na.rm = TRUE)
  ) / n
}

test_sample_delta <- function(
    sample_delta,
    min_pairs = 3
) {
  meta_cols <- c(
    "comparison",
    "pat_tissue",
    "patient_id",
    "tissue",
    "n_cells_comp",
    "n_cells_ref"
  )

  gset_cols <- setdiff(colnames(sample_delta), meta_cols)

  res <- sample_delta %>%
    group_split(comparison) %>%
    map_dfr(function(df) {
      cmp <- unique(df$comparison)

      map_dfr(gset_cols, function(gset) {
        delta <- df[[gset]]
        delta <- delta[is.finite(delta)]

        n <- length(delta)
        sd_delta <- sd(delta, na.rm = TRUE)

        if (n < min_pairs || is.na(sd_delta) || sd_delta == 0) {
          return(tibble(
            gset = gset,
            comparison = cmp,
            n_pairs = n,
            mean_delta = mean(delta, na.rm = TRUE),
            sd_delta = sd_delta,
            t_stat = NA_real_,
            p_value = NA_real_,
            n_pos = sum(delta > 0, na.rm = TRUE),
            n_neg = sum(delta < 0, na.rm = TRUE),
            direction_consistency = safe_direction_consistency(delta)
          ))
        }

        tt <- t.test(delta, mu = 0)

        tibble(
          gset = gset,
          comparison = cmp,
          n_pairs = n,
          mean_delta = mean(delta),
          sd_delta = sd_delta,
          t_stat = unname(tt$statistic),
          p_value = tt$p.value,
          n_pos = sum(delta > 0),
          n_neg = sum(delta < 0),
          direction_consistency = safe_direction_consistency(delta)
        )
      })
    }) %>%
    group_by(comparison) %>%
    mutate(
      FDR_within_comparison = p.adjust(p_value, method = "BH"),
      neg_log10FDR_within = -log10(pmax(FDR_within_comparison, .Machine$double.xmin)),
      signed_log10FDR_within = sign(mean_delta) * neg_log10FDR_within
    ) %>%
    ungroup() %>%
    mutate(
      FDR_global = p.adjust(p_value, method = "BH"),
      neg_log10FDR_global = -log10(pmax(FDR_global, .Machine$double.xmin)),
      signed_log10FDR_global = sign(mean_delta) * neg_log10FDR_global
    ) %>%
    arrange(comparison, FDR_global)

  return(res)
}

res_sample <- test_sample_delta(
  sample_delta = sample_delta,
  min_pairs = 3
)

# =========================================================
# 6. Export
# =========================================================

write.table(
  res_sample,
  file = table_file("YAP_TAZ_sample_psdbk_delta_ttest_vs_LL.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  sample_delta,
  file = table_file("YAP_TAZ_sample_psdbk_matched_deltas_vs_LL.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

# violin+boxplot for gsets of interest
state_cols <- c(
  "dual-low"          = "#85c8dd",
  "Mes-ECM-high"     = "#d69045",
  "Mechano-EMP-high" = "#F096A2",
  "dual-high"        = "#BA98C6"
)

pb_pat_gset <- pb_sample %>%
  filter(cancer_state %in% cancer_state_levels) %>%
  select(patient_id, tissue, pat_tissue, cancer_state, all_of(gsets)) %>%
  pivot_longer(
    cols = all_of(gsets),
    names_to = "gset",
    values_to = "score"
  ) %>%
  mutate(
    cancer_state = factor(cancer_state, levels = plot_state_levels)
  )

ypos_manual <- tibble(
  gset = c(
    rep("YAP/TAZ Mechanoregulation", 3)
  ),
  group2 = c("Mes-ECM-high", "Mechano-EMP-high", "dual-high"),
  y.position = c( 0.2, 0.21, 0.22 )
)

p_pb_sample_gset <- res_sample %>%
  filter(
    gset %in% gsets,
    comparison %in% c(
      "Mes-ECM-high vs dual-low",
      "Mechano-EMP-high vs dual-low",
      "dual-high vs dual-low"
    )
  ) %>%
  mutate(
    group1 = "dual-low",
    group2 = case_when(
      comparison == "Mes-ECM-high vs dual-low" ~ "Mes-ECM-high",
      comparison == "Mechano-EMP-high vs dual-low" ~ "Mechano-EMP-high",
      comparison == "dual-high vs dual-low" ~ "dual-high"
    ),
    label = paste0("P = ", signif(p_value, 2))
  ) %>%
  left_join(
    ypos_manual,
    by = c("gset", "group2")
  )

pdf(fig_file("mechano_gset_violin_paired.pdf"), width = 3, height = 3.6)
ggplot(pb_pat_gset, aes(x = cancer_state, y = score)) +

  geom_line(
    aes(group = pat_tissue),
    color = "grey60",
    linewidth = 0.25,
    alpha = 0.45
  ) +

  gghalves::geom_half_violin(
    aes(fill = cancer_state),
    side = "r",
    width = 0.75,
    trim = FALSE,
    alpha = 0.35,
    color = NA
  ) +

  geom_point(
    aes(fill = cancer_state),
    shape = 21,
    size = 2,
    stroke = 0.25,
    color = "black",
    alpha = 0.9,
    position = position_jitter(width = 0.04, height = 0)
  ) +
  geom_boxplot(
    width = 0.14,
    outlier.shape = NA,
    fill = "white",
    color = "black",
    linewidth = 0.35,
    alpha = 0.2
  ) +
  ggpubr::stat_pvalue_manual(
    p_pb_sample_gset,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.35,
    size = 3
  ) +

  facet_wrap(~ gset, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = state_cols) +
  scale_x_discrete(expand = expansion(mult = c(0.03, 0.03))) +
  labs(
    x = NULL,
    y = "Pseudobulk score"
  ) +

  theme_classic(base_size = 11) +
  theme(
    axis.text.x = element_text(angle = 30, hjust = 1, color = "black"),
    axis.text.y = element_text(color = "black"),
    axis.line = element_line(linewidth = 0.4),
    axis.ticks = element_line(linewidth = 0.35),
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "none"
  )

dev.off()


saveRDS(pb_sample, int_file("YAP_TAZ_pb_sample.RDS"))
