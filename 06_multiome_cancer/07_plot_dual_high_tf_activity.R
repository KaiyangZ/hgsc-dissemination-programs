#!/usr/bin/env Rscript
# Signed-FDR TF rank plot; Extended Data Fig. 7c.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(tibble)
  library(stringr)

  library(ggplot2)
  library(ggrepel)
  library(ggpubr)
})

res_sample <- read.table(table_file("TFact_sample_psdbk_delta_ttest_vs_LL.tsv"),
                             sep = "\t", header = TRUE, stringsAsFactors = FALSE)
res_sample$comparison <- normalize_state_comparisons(res_sample$comparison)
hl_lh <- readRDS(int_file("hl_lh_TFact.RDS"))

# take HH vs LL
hhvsll <- res_sample %>%
       filter( comparison == "dual-high vs dual-low" & mean_delta != 0) %>%
       #arrange(FDR_global)
       arrange(-mean_delta)

# dot plot with mean_delta as y-axis, and rank (decreasing) is x axis, and colored by neg_log10FDR_global

# representative TFs to label
label_tfs <- c(
  # shared mechanotransductive / TEAD-AP1 core
  "TEAD1", "FOSB", "JUNB", "ATF3",
  # inflammatory / stress-adaptive / Mechano-EMP-like layer
  "NFKB1", "RELA", "CEBPB", "DDIT3", "BHLHE40", "HIF1A",
  # TGFβ / EMT / mesenchymal remodeling
  "SMAD3", "TWIST2",
  # developmental
  "SOX11",
  # epithelial / lineage-associated context
  "ELF4"
)

# add HL/LH pattern to HH vs LL table
pattern_df <- hl_lh %>%
  dplyr::select(TF, pattern) %>%
  distinct()

hh_plt_df <- hhvsll %>%
  left_join(pattern_df, by = "TF") %>%
  mutate(
    # rank by decreasing HH-vs-LL effect
    rank = rank(-mean_delta, ties.method = "first"),

    sig_global = case_when(
      FDR_global < 0.05 ~ "FDR < 0.05",
      TRUE ~ "n.s."
    ),

    label = if_else(TF %in% label_tfs, TF, NA_character_)
  )

#x: TF rank by decreasing signed_log10FDR_global
#y: signed_log10FDR_global
#color: mean_delta
hh_plt_df <- hh_plt_df %>%
  mutate(
    # rank by decreasing signed_log10FDR_global
    rank_FDR = rank(-signed_log10FDR_global, ties.method = "first")
  )

p_hh_tf_rank2 <- ggplot(
  hh_plt_df[order(abs(hh_plt_df$mean_delta) ), ],
  aes(
    x = rank_FDR,
    y = signed_log10FDR_global,
    color = mean_delta
  )
) +
  geom_hline(yintercept = 0, linewidth = 0.35, linetype = "dashed", color = "grey60") +
  geom_hline(yintercept = -log10(0.05), linewidth = 0.35, linetype = "dashed", color = "red") +

  geom_point(
    #aes(shape = pattern_simple, size = neg_log10FDR_global),
    aes(shape = sig_global),
    alpha = 1,
    stroke = 0.25
  ) +

  geom_text_repel(
    aes(label = label),
    size = 2,
    max.overlaps = Inf,
    min.segment.length = 0,
    box.padding = 0.15,
    segment.linewidth = 0.2,
    ylim = c(-log10(0.05) + 0.15, Inf),
    na.rm = TRUE
  ) +

  scale_color_gradient2(
    low = "#2166AC",
    mid = "grey88",
    high = "#B2182B",
    midpoint = 0,
    name = "Average paired TF activity difference"
  ) +

  scale_shape_manual(
    values = c(
      "FDR < 0.05" = 16,
      "n.s." = 1
    ),
  ) +

  labs(
    x = "TF rank",
    y = "Signed -log10(FDR)"
  ) +

  theme_classic(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold"),
    axis.text.x = element_blank(),
    axis.ticks.x = element_blank(),
    legend.position = "right"
  )

ggsave(fig_file("hh_TFact_rank.pdf"), p_hh_tf_rank2, width = 7, height =  4)
