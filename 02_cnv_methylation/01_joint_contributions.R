#!/usr/bin/env Rscript
# Fig. 1c and Extended Data Fig. 3b: joint molecular contributions and residual site variance.
source("02_cnv_methylation/functions/setup.R")

# load CNV data
cnv_mat <- readRDS(paths$cnv_matrix)

cnv_mat <- na.omit(cnv_mat)

# load methylation data
mval <- readRDS(paths$methylation_matrix)
meta_meth <- readRDS(paths$methylation_metadata)

# take overlapped sample
meta <- meta_meth
cnv_mat <- cnv_mat[, meta_meth$sample]

# load transcriptional program scores
S <- readRDS(tp_int_file("sample_gm_scores.RDS"))

S <- S[meta$RNA_sample, ]

rownames(S) <- meta$sample

# driver attribution
source("02_cnv_methylation/functions/joint_models.R")

# module_score_mat: modules x samples
# cnv_mat: genes x samples
# meth_mat: regions x samples
# sample_anno: sample, patient, tissueSite

mods_pn_ls <- readRDS(tp_int_file("mods_pn_ls.RDS"))
geneInfo.v25 <- read.table(cfg$inputs$gene_info, header = T, stringsAsFactors=F, sep = "\t")

mods_pn_ls_ids <- lapply(mods_pn_ls, function(x){
                                x_id <- geneInfo.v25$geneID[match(x, geneInfo.v25$uniqName) ]
                                x_id <- gsub("\\..*$", "", x_id)
                                return(x_id)
                        }
                        )

module_feat <- do.call(
                  rbind,
                  lapply(names(mods_pn_ls_ids ), function(m){
                    data.frame(
                        module = m,
                        feature = mods_pn_ls_ids[[m]],
                        stringsAsFactors = FALSE
                    )
                  })
                )

res_l <- run_driver_attribution_overlap(
  module_score_mat = t(S),
  cnv_mat = as.matrix(cnv_mat),
  meth_mat = as.matrix(mval),
  sample_anno = meta,
  module_feat = module_feat,
  pc_space = "module",
  pc_cumvar_target = 0.30,
  n_pcs_max = 10L,
  min_pcs = 1L,
  q_fdr = 0.05
)

saveRDS(res_l, file = int_file("joint_contributions.RDS"))


library(dplyr)
library(tidyr)
library(ggplot2)
library(ggrepel)
library(scales)
library(tibble)

res_l_summary <- add_program_annotations(res_l$driver_table)
res_l_summary$mod_name <- res_l_summary$program_name
res_l_summary$mb <- res_l_summary$program_block
write.table(res_l_summary, table_file("joint_contributions.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)

# figures
mytheme <- function(base_size = 10) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1, color = "black"),
      plot.title = element_text(size = base_size + 1, face = "bold"),
      plot.subtitle = element_text(size = base_size - 1),
      legend.title = element_text(size = base_size - 1),
      legend.text = element_text(size = base_size - 2),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold")
    )
}

# Conditional CNV versus methylation coupling map
intrinsic_df <- res_l_summary %>%
  filter(
    is.finite(eff_C_total),
    is.finite(eff_M_total),
    is.finite(eff_joint)
  ) %>%
  mutate(
    label = mod_name,

    conditional_class = case_when(
      FDR_C_given_M < 0.01 & FDR_M_given_C < 0.01 ~
        "Both unique effects",

      FDR_C_given_M < 0.01 & FDR_M_given_C >= 0.01 ~
        "Unique CNV effect",

      FDR_C_given_M >= 0.01 & FDR_M_given_C < 0.01 ~
        "Unique methylation effect",

      FDR_joint < 0.01 & FDR_C_given_M >= 0.01 & FDR_M_given_C >= 0.01 ~
        "Shared/correlated coupling",

      TRUE ~
        "Weak or no coupling"
    ),

    conditional_class = factor(
      conditional_class,
      levels = c(
        "Unique CNV effect",
        "Unique methylation effect",
        "Both unique effects",
        "Shared/correlated coupling",
        "Weak or no coupling"
      )
    )
  )

intrinsic_max_axis <- max(
  intrinsic_df$eff_C_total,
  intrinsic_df$eff_M_total,
  na.rm = TRUE
)

intrinsic_total_plt <- ggplot(
  intrinsic_df,
  aes(
    x = eff_C_total,
    y = eff_M_total
  )
) +
  geom_abline(
    slope = 1,
    intercept = 0,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey45"
  ) +
  geom_point(
    aes(
      color = mb,
      size = eff_joint,
      shape = conditional_class
    ),
    alpha = 0.9,
    stroke = 0.75
  ) +
  geom_text_repel(
    aes(label = label),
    size = 2.0,
    min.segment.length = 0,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    segment.linewidth = 0.25,
    show.legend = FALSE
  ) +
  scale_color_manual(values = mb.colors, drop = FALSE) +
  scale_size_continuous(
    range = c(0.8, 5.0),
    name = "Joint CNV/methylation\neffect size"
  ) +
  scale_shape_manual(
    values = c(
      "Unique CNV effect" = 17,
      "Unique methylation effect" = 15,
      "Both unique effects" = 16,
      "Shared/correlated coupling" = 18,
      "Weak or no coupling" = 1
    )
  ) +
  coord_equal(
    xlim = c(0, intrinsic_max_axis * 1.1),
    ylim = c(0, intrinsic_max_axis * 1.1),
    expand = TRUE
  ) +
  labs(
    title = "CNV and DNA methylation coupling of transcriptional programs",
    x = "Total CNV contribution\n(LR effect size)",
    y = "Total DNA methylation contribution\n(LR effect size)",
    color = "Program class",
    shape = "Conditional evidence"
  ) +
  mytheme(base_size = 10)

ggsave(
  filename = fig_file("intrinsic_CNV_methylation_coupling_map.pdf"),
  plot = intrinsic_total_plt,
  width = 6.6,
  height = 5.6,
  useDingbats = FALSE
)

# conditional FDR support map
fdr_cutoff <- 0.01
fdr_cut_line <- -log10(fdr_cutoff)

cond_fdr_df <- res_l_summary %>%
  filter(
    is.finite(FDR_C_given_M),
    is.finite(FDR_M_given_C),
    is.finite(FDR_joint),
    is.finite(eff_joint)
  ) %>%
  mutate(
    label = mod_name,

    neglog10_FDR_C_given_M = -log10(FDR_C_given_M),
    neglog10_FDR_M_given_C = -log10(FDR_M_given_C),
    neglog10_FDR_joint     = -log10(FDR_joint),

    conditional_support = case_when(
      FDR_C_given_M < fdr_cutoff & FDR_M_given_C < fdr_cutoff ~
        "Both conditional support",

      FDR_C_given_M < fdr_cutoff & FDR_M_given_C >= fdr_cutoff ~
        "CNV conditional support",

      FDR_C_given_M >= fdr_cutoff & FDR_M_given_C < fdr_cutoff ~
        "Methylation conditional support",

      FDR_joint < fdr_cutoff &
        FDR_C_given_M >= fdr_cutoff &
        FDR_M_given_C >= fdr_cutoff ~
        "Joint-only/non-separable support",

      TRUE ~
        "No strong conditional support"
    ),

    conditional_support = factor(
      conditional_support,
      levels = c(
        "CNV conditional support",
        "Methylation conditional support",
        "Both conditional support",
        "Joint-only/non-separable support",
        "No strong conditional support"
      )
    )
  )

axis_max_fdr <- ceiling(
  max(
    cond_fdr_df$neglog10_FDR_C_given_M,
    cond_fdr_df$neglog10_FDR_M_given_C,
    na.rm = TRUE
  ) * 1.05
)

cond_fdr_plt <- ggplot(
  cond_fdr_df,
  aes(
    x = neglog10_FDR_C_given_M,
    y = neglog10_FDR_M_given_C
  )
) +
  geom_vline(
    xintercept = fdr_cut_line,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_hline(
    yintercept = fdr_cut_line,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey50"
  ) +
  geom_point(
    aes(
      color = mb,
      size = neglog10_FDR_joint,
      shape = conditional_support
    ),
    alpha = 0.9,
    stroke = 0.75
  ) +
  geom_text_repel(
    aes(label = label),
    size = 2.0,
    min.segment.length = 0,
    max.overlaps = Inf,
    box.padding = 0.35,
    point.padding = 0.25,
    segment.linewidth = 0.25,
    show.legend = FALSE
  ) +
  scale_color_manual(values = mb.colors, drop = FALSE) +
  scale_size_continuous(
    range = c(0.8, 5.0),
    name = expression(-log[10] * "(FDR joint)")
  ) +
  scale_shape_manual(
    values = c(
      "CNV conditional support" = 17,
      "Methylation conditional support" = 15,
      "Both conditional support" = 16,
      "Joint-only/non-separable support" = 18,
      "No strong conditional support" = 1
    )
  ) +
  coord_equal(
    xlim = c(0, axis_max_fdr),
    ylim = c(0, axis_max_fdr),
    expand = TRUE
  ) +
  labs(
    title = "Conditional CNV and DNA methylation support across transcriptional programs",
    x = expression(-log[10] * "(FDR for CNV | methylation)"),
    y = expression(-log[10] * "(FDR for methylation | CNV)"),
    color = "Program class",
    shape = "Conditional evidence"
  ) +
  mytheme(base_size = 10)

ggsave(
  filename = fig_file("conditional_FDR_support_map.pdf"),
  plot = cond_fdr_plt,
  width = 6.6,
  height = 5.6,
  useDingbats = FALSE
)

# Residual anatomical variance after CNV/methylation adjustment
focal_modules <- c("C04_pos", "C15_pos", "C09_pos") # C04_pos: Mes-ECM; C15_pos: Mechano-EMP; C09_pos: NF-κB-Inflammatory

site_resid_df <- res_l_summary %>%
  filter(module %in% focal_modules) %>%
  mutate(
    program = factor(
      module,
      levels = c("C09_pos", "C15_pos", "C04_pos"),
      labels = program_name(c("C09_pos", "C15_pos", "C04_pos"))
    ),
    baseline = 1,
    cnv_adj = site_var_C / site_var_0,
    meth_adj = site_var_M / site_var_0,
    joint_adj = site_var_B / site_var_0
  ) %>%
  select(
    module, mod_name, program, mb,
    baseline, cnv_adj, meth_adj, joint_adj
  ) %>%
  pivot_longer(
    cols = c(baseline, cnv_adj, meth_adj, joint_adj),
    names_to = "adjustment",
    values_to = "residual_fraction"
  ) %>%
  mutate(
    adjustment = factor(
      adjustment,
      levels = c("baseline", "cnv_adj", "meth_adj", "joint_adj"),
      labels = c(
        "Unadjusted",
        "CNV-adjusted",
        "DNA methylation-adjusted",
        "Joint-adjusted"
      )
    )
  )

joint_labels <- site_resid_df %>%
  filter(adjustment == "Joint-adjusted") %>%
  mutate(
    label = paste0(round(100 * residual_fraction), "% remaining")
  )

site_resid_plt <- ggplot(
  site_resid_df,
  aes(
    x = residual_fraction,
    y = program,
    group = program
  )
) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey45"
  ) +
  geom_line(
    aes(color = mb),
    linewidth = 0.6,
    alpha = 0.7,
    show.legend = FALSE
  ) +
  geom_point(
    aes(
      shape = adjustment,
      fill = mb
    ),
    color = "black",      # point border
    size = 2.6,
    stroke = 0.6
  ) +
  geom_text(
    data = joint_labels,
    aes(label = label),
    hjust = -0.05,
    size = 3.1,
    show.legend = FALSE
  ) +
  scale_color_manual(values = mb.colors, drop = FALSE) +
  scale_fill_manual(values = mb.colors, drop = FALSE) +
  scale_shape_manual(
    values = c(
      "Unadjusted" = 21,                 # filled circle
      "CNV-adjusted" = 24,               # filled triangle
      "DNA methylation-adjusted" = 22,   # filled square
      "Joint-adjusted" = 23              # filled diamond
    )
  ) +
  scale_x_continuous(
    labels = percent_format(accuracy = 1),
    breaks = seq(0, 1.2, 0.25),
    expand = expansion(mult = c(0.02, 0.18))
  ) +
  coord_cartesian(
    xlim = c(
      0,
      max(1.10, max(site_resid_df$residual_fraction, na.rm = TRUE) * 1.05)
    )
  ) +
  labs(
    title = "Residual anatomical variance after CNV and DNA methylation adjustment",
    x = "Fraction of tissue-site variance remaining",
    y = NULL,
    fill = "Program class",
    shape = "Adjustment"
  ) +
  guides(
    color = "none"
  ) +
  mytheme(base_size = 10)

ggsave(
  filename = fig_file("site_variance_remaining_C04_C15_C09.pdf"),
  plot = site_resid_plt,
  width = 7,
  height = 2.6,
  useDingbats = FALSE
)

# Residual fractions were calculated relative to the unadjusted tissue-site variance. Values greater than 1 indicate that the adjusted estimate exceeded the unadjusted estimate and were interpreted as no evidence of attenuation.

write.table(site_resid_df, table_file("residual_site_variance.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cond_fdr_df, table_file("conditional_support.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
