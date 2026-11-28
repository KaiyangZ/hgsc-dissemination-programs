#!/usr/bin/env Rscript
# Fig. 5b: global cellular composition and stromal-cell proportions.
source("08_histomorphology/functions/setup.R")

# ============================================================
# Global composition (cancer/stroma/immune) from cell counts
#   - glob_prop: long table with columns: slide, rna, cell_type, n_cells
#   - tumor_meta: per-sample metadata with Mes-ECM and Mechano-EMP statuses
#
# Analyses:
#  1) pooled per-sample ternary plots:
#       (a) C15 high vs low, holding C04 low (Mechano-EMP-high vs dual-low) 
#       (b) C04 high vs low, holding C15 low (Mes-ECM-high vs dual-low)
#  2) slide-level LMM + EMMs (aligned with CFOD/local density LMM style)
# ============================================================

library(dplyr)
library(tidyr)
library(ggplot2)
library(lme4)
library(lmerTest)
library(emmeans)
library(scales)
library(ggtern)

glob_prop <- readRDS(int_file("glob_num.RDS"))

tumor_meta <- read_tumor_meta()

## -----------------------------
## 0) helpers
## -----------------------------

# Expect glob_prop$cell_type includes: neoplastic, connective, immune, dead
# We'll compute denom excluding dead.
make_slide_props <- function(glob_prop){
  gp <- glob_prop %>%
    mutate(cell_type = as.character(cell_type)) %>%
    # keep the four classes if present; "dead" excluded from denominator later
    group_by(rna, slide, cell_type) %>%
    summarise(n_cells = sum(n_cells, na.rm = TRUE), .groups = "drop")

  # wide counts; missing types become 0
  w <- gp %>%
    tidyr::pivot_wider(
      names_from = cell_type,
      values_from = n_cells,
      values_fill = 0
    )

  for (nm in c("neoplastic","connective","immune","dead")) {
    if (!nm %in% names(w)) w[[nm]] <- 0
  }

  w %>%
    mutate(
      denom_live = neoplastic + connective + immune,
      prop_cancer = ifelse(denom_live > 0, neoplastic / denom_live, NA_real_),
      prop_stroma = ifelse(denom_live > 0, connective / denom_live, NA_real_),
      prop_immune = ifelse(denom_live > 0, immune / denom_live, NA_real_)
    )
}

# -----------------------------
# construct slide-level proportions + merge meta
# -----------------------------
slide_w <- make_slide_props(glob_prop)

# join tumor_meta: rna is sample id
slide_df <- slide_w %>%
  left_join(tumor_meta, by = c("rna" = "sample"))

# minimal QC: drop slides without meta or without any live cells
slide_df <- slide_df %>%
  filter(!is.na(C15pos_status), !is.na(C04pos_status), is.finite(denom_live), denom_live > 0)

# -----------------------------
# pooled per-sample composition + ternary plots
# -----------------------------
# Pool across slides within sample: sum counts, then compute proportions
sample_df <- slide_df %>%
  group_by(rna) %>%
  summarise(
    neoplastic = sum(neoplastic, na.rm = TRUE),
    connective = sum(connective, na.rm = TRUE),
    immune     = sum(immune, na.rm = TRUE),
    dead       = sum(dead, na.rm = TRUE),
    denom_live = neoplastic + connective + immune,
    prop_cancer = neoplastic / denom_live,
    prop_stroma = connective / denom_live,
    prop_immune = immune / denom_live,
    # bring meta (should be unique per rna)
    C15pos_status = dplyr::first(C15pos_status),
    C04pos_status = dplyr::first(C04pos_status),
    .groups = "drop"
  ) %>%
  filter(is.finite(denom_live), denom_live > 0)

# --- Ternary plots ---
c04_colors = c("low" = "#85c8dd", "high" = "#d69045")
c15_colors = c("low" = "#85c8dd", "high" = "#F096A2")

df_tern <- sample_df %>%
  mutate(
    group = dplyr::case_when(
      C15pos_status == "low"  & C04pos_status == "low"  ~ "dual-low",
      C15pos_status == "high" & C04pos_status == "low"  ~ "Mechano-EMP-high",
      C15pos_status == "low"  & C04pos_status == "high" ~ "Mes-ECM-high",
      TRUE ~ NA_character_
    ),
    group = factor(group, levels = c(
      "dual-low",
      "Mechano-EMP-high",
      "Mes-ECM-high"
    ))
  ) %>%
  filter(!is.na(group))

group_cols_3 <- c(
  "dual-low" = "#85c8dd",
  "Mechano-EMP-high"     = c15_colors[["high"]],
  "Mes-ECM-high"     = c04_colors[["high"]]
)

pdf(fig_file("tern_density.pdf"), width = 5.5, height = 4)
print(ggtern(df_tern, aes(x = prop_cancer, y = prop_stroma, z = prop_immune)) +
  stat_density_tern(
    geom = "polygon",
    n = 200,
    aes(fill = group, alpha = after_stat(level))
  ) +
  geom_point(aes(color = group), size = 0.45, alpha = 0.7) +
  labs(x = "Cancer", y = "Stroma", z = "Immune") +
  scale_fill_manual(values = adjustcolor(group_cols_3, 0.65)) +
  scale_color_manual(values = adjustcolor(group_cols_3, 0.75)) +
  theme_bw() +
  theme(legend.position = "right"))
dev.off()

# -----------------------------
# slide-level LMM + EMMs
# -----------------------------
# Fit the manuscript stromal-proportion model.

# Prepare modeling dataframe
mod_df <- slide_df %>%
  transmute(
    rna, slide,
    C15pos_status = factor(C15pos_status, levels = c("low","high")),
    C04pos_status = factor(C04pos_status, levels = c("low","high")),    
    prop_cancer, prop_stroma, prop_immune
  ) %>%
  filter(is.finite(prop_cancer), is.finite(prop_stroma), is.finite(prop_immune))

# Fit models
fit_comp_models <- function(df, y){
  fml <- as.formula(paste0(y, " ~ C15pos_status + C04pos_status + (1|rna) "))
  lmer(fml, data = df, REML = TRUE)
}

m_stroma <- fit_comp_models(mod_df, "prop_stroma")

# EMMs: estimated marginal means for C15 (adjusting for C04), on response (proportion) scale
source("08_histomorphology/functions/plot_emm_three_groups.R")

# two comparisons in one figure
# --- three-group EMMs from ONE grid ---
emm_stroma <- emmeans(m_stroma, ~ C15pos_status * C04pos_status)

# keep the 3 cells we want
emm_stroma_df <- as.data.frame(emm_stroma) %>%
  mutate(
    C15pos_status = factor(C15pos_status, levels = c("low","high")),
    C04pos_status = factor(C04pos_status, levels = c("low","high"))
  ) %>%
  filter(
    (C15pos_status == "low"  & C04pos_status == "low")  |  
    (C15pos_status == "high" & C04pos_status == "low")  | 
    (C15pos_status == "low"  & C04pos_status == "high")  
  ) %>%
  mutate(
    group = dplyr::case_when(
      C15pos_status == "low"  & C04pos_status == "low"  ~ "dual-low",
      C15pos_status == "high" & C04pos_status == "low"  ~ "Mechano-EMP-high",
      C15pos_status == "low"  & C04pos_status == "high" ~ "Mes-ECM-high"
    ),
    group = factor(group, levels = c(
      "dual-low",
      "Mechano-EMP-high",
      "Mes-ECM-high"
    ))
  ) %>%
  transmute(
    group,
    emmean,
    lower.CL,
    upper.CL,
    SE, df
  )

# build the cell labels in the SAME order as the grid rows
cell_lab <- with(as.data.frame(emm_stroma),
                 paste(C15pos_status, C04pos_status, sep = "."))

make_contrast <- function(ref, target, labs) {
  v <- setNames(rep(0, length(labs)), labs)
  v[target] <-  1
  v[ref]    <- -1
  v
}

con_stroma <- contrast(
  emm_stroma,
  method = list(
    "Mechano-EMP-high vs dual-low" = make_contrast("low.low", "high.low", cell_lab),
    "Mes-ECM-high vs dual-low" = make_contrast("low.low", "low.high", cell_lab)
  )
)

con_stroma_df <- as.data.frame(con_stroma)

# colors per 3 groups
group_colors <- c(
  "dual-low" = "#85c8dd",   # same as "low" baseline color
  "Mechano-EMP-high"     = c15_colors[["high"]],
  "Mes-ECM-high"     = c04_colors[["high"]]
)

emm_stroma_df <- emm_stroma_df %>%
  mutate(group = factor(group, levels = c(
  "dual-low",
  "Mes-ECM-high",
  "Mechano-EMP-high"
)))

# shared ylim (optional)
p3 <- plot_emm_three_groups(
  emm_df   = emm_stroma_df,
  contr_df = con_stroma_df,
  y_lab    = "Stroma proportion EMM (±95% CI)",
  group_colors = group_colors
) + theme(axis.text.x = element_text(angle = 60, hjust=1) )

pdf(fig_file("stroma_emm.pdf"), width = 2.5, height = 5)
print(p3)
dev.off()


saveRDS(list(model = m_stroma, slide_data = slide_df, sample_data = sample_df,
             emm = emm_stroma, contrasts = con_stroma),
        int_file("global_stroma_results.RDS"))
write.csv(emm_stroma_df, table_file("global_stroma_emm.csv"), row.names = FALSE)
write.csv(con_stroma_df, table_file("global_stroma_contrasts.csv"), row.names = FALSE)

