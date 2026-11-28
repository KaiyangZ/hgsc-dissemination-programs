#!/usr/bin/env Rscript
# Paired TF-activity analysis and Fig. 3d,e; global BH across all TF-contrast tests.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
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

# =========================================================
# 0. Check alignment between TFact and metadata
# =========================================================

TFact <- read.table(
  gzfile(linger_file("TF_activity_cell population.tsv.gz")),
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  row.names = 1,
  check.names = FALSE
)

meta <- readRDS(int_file("metaInfo.RDS")) # cancer
meta <- normalize_cancer_metadata(meta)

stopifnot(all.equal(gsub("\\.", "-", colnames(TFact)), meta$cell) == TRUE)

# =========================================================
# 1. Pseudobulk mean function
# =========================================================

make_tfact_psdbk <- function(TFact_mat, meta_df, group_vars, min_cells = 1) {
  stopifnot(ncol(TFact_mat) == nrow(meta_df))

  group_df <- meta_df %>%
    select(all_of(group_vars)) %>%
    mutate(across(everything(), as.character))

  group_id <- interaction(group_df, drop = TRUE, sep = "||")

  # cells x TF
  X <- t(TFact_mat)

  summed <- rowsum(X, group = group_id, reorder = FALSE)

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

pb_sample <- make_tfact_psdbk(
  TFact_mat = TFact,
  meta_df = meta,
  group_vars = c("patient_id", "tissue", "cancer_state"),
  min_cells = min_cells
) %>%
  mutate(
    pat_tissue = paste(patient_id, tissue, sep = "||")
  )

saveRDS(pb_sample, file = int_file("pb_sample.RDS"))

# =========================================================
# 3. Compute matched sample deltas
#    delta = contrast pseudobulk - matched dual-low pseudobulk
# =========================================================

make_sample_delta <- function(
    pb,
    contrast_status,
    ref_status = "dual-low"
) {
  tf_cols <- setdiff(
    colnames(pb),
    c("patient_id", "tissue", "pat_tissue", "cancer_state", "n_cells")
  )

  comp <- pb %>%
    filter(cancer_state == contrast_status) %>%
    select(patient_id, tissue, pat_tissue, n_cells, all_of(tf_cols)) %>%
    rename(n_cells_comp = n_cells)

  ref <- pb %>%
    filter(cancer_state == ref_status) %>%
    select(patient_id, tissue, pat_tissue, n_cells, all_of(tf_cols)) %>%
    rename(n_cells_ref = n_cells)

  matched <- inner_join(
    comp,
    ref,
    by = c("patient_id", "tissue", "pat_tissue"),
    suffix = c("_comp", "_ref")
  )

  delta_mat <- map_dfc(tf_cols, function(tf) {
    tibble(
      !!tf := matched[[paste0(tf, "_comp")]] -
        matched[[paste0(tf, "_ref")]]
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

saveRDS(sample_delta, file = int_file("sample_delta.RDS"))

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

  tf_cols <- setdiff(colnames(sample_delta), meta_cols)

  res <- sample_delta %>%
    group_split(comparison) %>%
    map_dfr(function(df) {
      cmp <- unique(df$comparison)

      map_dfr(tf_cols, function(tf) {
        delta <- df[[tf]]
        delta <- delta[is.finite(delta)]

        n <- length(delta)
        sd_delta <- sd(delta, na.rm = TRUE)

        if (n < min_pairs || is.na(sd_delta) || sd_delta == 0) {
          return(tibble(
            TF = tf,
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
          TF = tf,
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
  file = table_file("TFact_sample_psdbk_delta_ttest_vs_LL.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

write.table(
  sample_delta,
  file = table_file("TFact_sample_psdbk_matched_deltas_vs_LL.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

make_hl_lh_sample <- function(
    res_sample,
    fdr_up = 0.05,
    fdr_notup = 0.2,
    fdr_type = c("global", "within")
) {

  fdr_type <- match.arg(fdr_type)

  if (fdr_type == "global") {
    fdr_col <- "FDR_global"
    slog_col <- "signed_log10FDR_global"
  } else {
    fdr_col <- "FDR_within_comparison"
    slog_col <- "signed_log10FDR_within"
  }

  lh_name <- "Mechano-EMP-high vs dual-low"
  hl_name <- "Mes-ECM-high vs dual-low"

  lh_df <- res_sample %>%
    filter(comparison == lh_name)

  hl_df <- res_sample %>%
    filter(comparison == hl_name)

  hl_df %>%
    transmute(
      TF,
      t_hl = t_stat,
      mean_delta_hl = mean_delta,
      sd_delta_hl = sd_delta,
      n_pairs_hl = n_pairs,
      n_pos_hl = n_pos,
      n_neg_hl = n_neg,
      direction_consistency_hl = direction_consistency,
      FDR_hl = .data[[fdr_col]],
      signed_log10FDR_hl = .data[[slog_col]]
    ) %>%
    inner_join(
      lh_df %>%
        transmute(
          TF,
          t_lh = t_stat,
          mean_delta_lh = mean_delta,
          sd_delta_lh = sd_delta,
          n_pairs_lh = n_pairs,
          n_pos_lh = n_pos,
          n_neg_lh = n_neg,
          direction_consistency_lh = direction_consistency,
          FDR_lh = .data[[fdr_col]],
          signed_log10FDR_lh = .data[[slog_col]]
        ),
      by = "TF"
    ) %>%
    mutate(
      sig_hl = !is.na(FDR_hl) & FDR_hl < fdr_up,
      sig_lh = !is.na(FDR_lh) & FDR_lh < fdr_up,

      notup_hl = !is.na(FDR_hl) & FDR_hl > fdr_notup,
      notup_lh = !is.na(FDR_lh) & FDR_lh > fdr_notup,

      hl_up   = sig_hl & t_hl > 0,
      lh_up   = sig_lh & t_lh > 0,
      hl_down = sig_hl & t_hl < 0,
      lh_down = sig_lh & t_lh < 0,

      sig = hl_up | lh_up | hl_down | lh_down,

      label_score = abs(t_hl) + abs(t_lh),
      label_score_delta = abs(mean_delta_hl) + abs(mean_delta_lh),

      pattern = case_when(
        lh_up & hl_up       ~ "both_up",
        lh_down & hl_down   ~ "both_down",

        lh_up & hl_down     ~ "LH_up_HL_down",
        lh_down & hl_up     ~ "LH_down_HL_up",

        lh_up & notup_hl    ~ "LH_up_HL_notUp",
        hl_up & notup_lh    ~ "LH_notUp_HL_up",

  lh_down & !hl_down  ~ "LH_down_HL_notDown",
    hl_down & !lh_down  ~ "LH_notDown_HL_down",

        TRUE                ~ "other"
      )
    )
}

hl_lh <- make_hl_lh_sample(
  res_sample,
  fdr_up = 0.05,
  fdr_notup = 0.2,
  fdr_type = "global"
)

saveRDS(hl_lh, file = int_file("hl_lh_TFact.RDS"))


# scatter plot
## highlight:
## Mes-ECM: LEF1, NFAT-family factors, and developmental regulators such as HOXD9
## Mechano-EMP:
### hybrid epithelial-mesenchymal regulatory state: TWIST2, ZEB1, SNAI2, TWIST1,
###     GATA6, ELF3, ELF4, ELF1, FOXA1, FOXA2, GRHL1
### stress / inflammatory / mechanotransductive regulators: TEAD1, JUN, JUNB, ATF3, ATF4, JDP2, NR4A2, STAT1, STAT3, REL, NFKB1, BHLHE40, BHLHE41

tf_lab <- list(

  "Partial EMT regulators" = c(
    "TWIST2", "ZEB1", "SNAI2", "TWIST1"
  ),

  "Epithelial-associated regulators" = c(
    "ELF3", "ELF4", "ELF1", "FOXA1", "FOXA2", "GRHL1"
  ),

  "Mechanotransductive stress-response regulators" = c(
    "TEAD1", "JUN", "JUNB", "ATF3", "ATF4", "JDP2",
    "STAT1", "STAT3", "REL", "NFKB1", "FOSB", "HIF1A"
  ),

  "Mes-ECM signal/developmental regulators" = c(
    "LEF1", "NFATC1", "NFATC2", "GLI2", "GLI3",
    "HOXD9", "RARB", "ONECUT2", "POU3F3"
  )
)

tf_lab_df <- bind_rows(
  lapply(names(tf_lab), function(cat) {
    data.frame(
      TF = tf_lab[[cat]],
      category = cat,
      stringsAsFactors = FALSE
    )
  })
)

hl_lh_plt <- hl_lh %>%
  filter(
    !is.na(signed_log10FDR_lh),
    !is.na(signed_log10FDR_hl)
  ) %>%
  left_join(tf_lab_df, by = "TF") %>%
  mutate(
    category = ifelse(is.na(category), "Other", category),
    category = factor(
      category,
      levels = c(
        "Other",
        "Partial EMT regulators",
        "Epithelial-associated regulators",
        "Mechanotransductive stress-response regulators",
        "Mes-ECM signal/developmental regulators"
      )
    )
  )

hl_lh_lab <- hl_lh_plt %>%
  filter(category != "Other")

# -----------------------------
# Colors
# -----------------------------
category_cols <- c(
  "Other" = "grey80",
  "Partial EMT regulators" = "#7B3294",
  "Epithelial-associated regulators" = "#1B9E77",
  "Mechanotransductive stress-response regulators" = "#D95F02",
  "Mes-ECM signal/developmental regulators" = "#386CB0"
)

pdf(fig_file("hl_lh_slog10FDR.pdf"), width = 7, height = 5) # Fig. 3e

ggplot(
  hl_lh_plt,
  aes(
    x = signed_log10FDR_hl,
    y = signed_log10FDR_lh
  )
) +
  # background points
  geom_point(
    data = subset(hl_lh_plt, category == "Other"),
    color = "grey85",
    shape = 16,
    size = 1.5,
    alpha = 0.7
  ) +

  # highlighted TF points
  geom_point(
    data = subset(hl_lh_plt, category != "Other"),
    aes(color = category),
    shape = 16,
    size = 2.2,
    alpha = 0.95
  ) +

  geom_vline(
    xintercept = c(log10(0.05), -log10(0.05)),
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_hline(
    yintercept = c(log10(0.05), -log10(0.05)),
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +

  geom_text_repel(
    data = hl_lh_lab,
    aes(label = TF, color = category),
    size = 3,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size = 0.3,
    min.segment.length = 0,
    max.overlaps = Inf,
    show.legend = FALSE
  ) +

  scale_color_manual(
    values = category_cols,
    breaks = names(category_cols)[names(category_cols) != "Other"],
    name = NULL
  ) +

  coord_equal() +
  xlim(-3.8, 3.8) +
  ylim(-3.8, 3.8) +

  labs(
    x = "signed -log10(FDR): Mes-ECM-high vs dual-low",
    y = "signed -log10(FDR): Mechano-EMP-high vs dual-low"
  ) +

  theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.ticks = element_line(linewidth = 0.4, color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "right",
    legend.text = element_text(size = 9)
  )
dev.off()

# violin+boxplot for exemplary TFs of the shared regulatory signature
tf_show <- c("TEAD1", "FOSB")

state_cols <- c(
  "dual-low"          = "#85c8dd",
  "Mes-ECM-high"     = "#d69045",
  "Mechano-EMP-high" = "#F096A2",
  "dual-high"        = "#BA98C6"
)

pb_pat_exa <- pb_sample %>%
  filter(cancer_state %in% cancer_state_levels) %>%
  select(patient_id, tissue, pat_tissue, cancer_state, all_of(tf_show)) %>%
  pivot_longer(
    cols = all_of(tf_show),
    names_to = "TF",
    values_to = "TF_activity"
  ) %>%
  mutate(
    cancer_state = factor(cancer_state, levels = plot_state_levels)
  )

ypos_manual <- tibble::tibble(
  TF = c("TEAD1", "FOSB"),
  y_start_frac = c(0.20, 0.20),
  y_end_frac   = c(0.55, 0.55)
)

p_pb_pat_exa <- res_sample %>%
  filter(
    TF %in% tf_show,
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
    label = paste0("FDR = ", signif(FDR_global, 2))
  ) %>%
  left_join(
    pb_pat_exa %>%
      group_by(TF) %>%
      summarise(
        ymax = max(TF_activity, na.rm = TRUE),
        yrange = diff(range(TF_activity, na.rm = TRUE)),
        .groups = "drop"
      ),
    by = "TF"
  ) %>%
  left_join(ypos_manual, by = "TF") %>%
  group_by(TF) %>%
  mutate(
    y.position = ymax + yrange * seq(
      y_start_frac[1],
      y_end_frac[1],
      length.out = n()
    )
  ) %>%
  ungroup()

pdf(fig_file("TFact_TEAD1_FOSB_violin_paired.pdf"), width = 5, height = 3.6) # Fig. 3d
ggplot(pb_pat_exa, aes(x = cancer_state, y = TF_activity)) +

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
    p_pb_pat_exa,
    label = "label",
    xmin = "group1",
    xmax = "group2",
    y.position = "y.position",
    tip.length = 0.01,
    bracket.size = 0.35,
    size = 3
  ) +

  facet_wrap(~ TF, scales = "free_y", nrow = 1) +
  scale_fill_manual(values = state_cols) +
  scale_x_discrete(expand = expansion(mult = c(0.03, 0.03))) +
  labs(
    x = NULL,
    y = "Pseudobulk TF activity"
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
