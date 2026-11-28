#!/usr/bin/env Rscript
# Extended Data Fig. 10: cancer-cell nuclear texture.
source("08_histomorphology/functions/setup.R")

library(lme4)
library(lmerTest)
library(broom.mixed)
library(dplyr)
library(purrr)

library(emmeans)

tumor_meta <- read_tumor_meta()
chrom_clump_stats <- readRDS(int_file("chrom_clump_stats.RDS"))

cell_type_focus = "neoplastic" # cell type of interest

tau_sum_min <- 0.80                # stability filter on (cancer+stroma)

# patch table
patch_df <- chrom_clump_stats %>%
  mutate(
    cs_sum = cancer_ratio + stroma_ratio
  ) %>%
  filter(
    is.finite(cs_sum),
    is.finite(nuclei_count),
    cs_sum >= tau_sum_min,
    cell_type == cell_type_focus
  ) %>%
  distinct()

# modeling table
mod_df <- patch_df %>%
  rename(sample = rna) %>%
  inner_join(tumor_meta, by = "sample") %>%
  mutate(
    C15pos_status = factor(C15pos_status, levels = c("low","high")),
    C04pos_status = factor(C04pos_status, levels = c("low","high")),
    sample = factor(sample),
    slide  = factor(slide)
  )

saveRDS(mod_df, file = int_file("nuclear_texture_model_data.RDS"))

rm(chrom_clump_stats)

# plotting
source("08_histomorphology/functions/plot_emm_three_groups.R")

nc0 <- median(mod_df$nuclei_count, na.rm = TRUE)

for (metric in c("patch_count_rel_mean", "largest_patch_frac_rel_mean")) {

  form <- as.formula(
    paste0(metric,
           " ~ C15pos_status + C04pos_status + log1p(nuclei_count) + ",
           "(1|sample) + (1|sample:slide)")
  )

  fit <- lmer(
    form,
    data = mod_df,
    weights = sqrt(nuclei_count),
    REML = TRUE,
    control = lmerControl(
      optimizer = "bobyqa",
      optCtrl = list(maxfun = 2e5)
    )
  )

  emm_3 <- emmeans(
    fit,
    ~ C15pos_status * C04pos_status,
    at = list(nuclei_count = nc0)
  )

  emm_df <- as.data.frame(emm_3) %>%
    mutate(
      C15pos_status = factor(C15pos_status, levels = c("low","high")),
      C04pos_status = factor(C04pos_status, levels = c("low","high"))
    ) %>%
    filter(
      (C15pos_status == "low"  & C04pos_status == "low")  |  # Ref
      (C15pos_status == "high" & C04pos_status == "low")  |  # C15-high, C04 low
      (C15pos_status == "low"  & C04pos_status == "high")    # C04-high, C15 low
    ) %>%
    mutate(
      group = dplyr::case_when(
        C15pos_status == "low"  & C04pos_status == "low"  ~ "dual-low",
        C15pos_status == "high" & C04pos_status == "low"  ~ "Mechano-EMP-high",
        C15pos_status == "low"  & C04pos_status == "high" ~ "Mes-ECM-high"
      ),
      group = factor(group, levels = c(
        "dual-low",
        "Mes-ECM-high",
        "Mechano-EMP-high"
      ))
    )

  # Accept either emmeans CI naming convention without changing inference.
  if (!all(c("lower.CL", "upper.CL") %in% names(emm_df))) {
    emm_df$lower.CL <- emm_df$asymp.LCL
    emm_df$upper.CL <- emm_df$asymp.UCL
  }

  # C15 varies fastest in this EMM grid: dual-low, Mechano-EMP-high,
  # Mes-ECM-high, dual-high. Match each label to the corresponding vector.
  contr_df <- as.data.frame(
    summary(
      contrast(
        emm_3,
        method = list(
          "Mechano-EMP-high vs dual-low" = c(-1, 1, 0, 0),
          "Mes-ECM-high vs dual-low" = c(-1, 0, 1, 0)
        )
      ),
      infer = TRUE,
    )
  )

  group_colors <- c(
    "dual-low" = "#85c8dd",   
    "Mes-ECM-high"     = "#d69045",
    "Mechano-EMP-high"     = "#F096A2"
  )

  p <- plot_emm_three_groups(
    emm_df   = emm_df,
    contr_df = contr_df,
    y_lab    = paste0(metric, " EMM (±95% CI)"),
    group_colors = group_colors
  ) + theme(axis.text.x = element_text(angle = 60, hjust=1) )

  pdf(fig_file(paste0(metric, ".pdf")), width = 2.5, height = 5)
  print(p)
  dev.off()

}


