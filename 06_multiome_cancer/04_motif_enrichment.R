#!/usr/bin/env Rscript
# Motif enrichment and DA displays; Fig. 3b,c,i and Extended Data Fig. 7a.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(JASPAR2020)
  library(TFBSTools)
  library(motifmatchr)
  library(BSgenome.Hsapiens.UCSC.hg38)
  library(Matrix)
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(ggpubr)
  library(ggrepel)
  library(patchwork)
  library(scales)
  library(eulerr)

})

# -------------------------
# Input / output
# -------------------------
ovca <- readRDS(int_file("harmonized.RDS")) # cancer
ovca@meta.data <- normalize_cancer_metadata(ovca@meta.data)


outdir <- table_file("DA_peak_motif")
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

DefaultAssay(ovca) <- "ATAC"

Idents(ovca) <- ovca$cancer_state

da_hh_ll <- read.table(table_file("DA_peaks_all/HH_vs_LL.tsv"), header = T, sep = "\t", stringsAsFactors = F)
da_hl_ll <- read.table(table_file("DA_peaks_all/HL_vs_LL.tsv"), header = T, sep = "\t", stringsAsFactors = F)
da_lh_ll <- read.table(table_file("DA_peaks_all/LH_vs_LL.tsv"), header = T, sep = "\t", stringsAsFactors = F)

# -------------------------
# Helper function
# -------------------------
find_motif <- function(
    object,
    da,
    prefix,
    assay = "ATAC",
    fdr_thresh = 0.01,
    logfc_thresh = 0,
    min_pct = 0.1
) {
  # Peaks more accessible in ident.1
  peaks_up <- da %>%
    filter(
      p_val_adj < fdr_thresh,
      avg_log2FC > logfc_thresh,
      pct.1 > min_pct
    ) %>%
    pull(peak)

  # Peaks more accessible in ident.2
  peaks_down <- da %>%
    filter(
      p_val_adj < fdr_thresh,
      avg_log2FC < -logfc_thresh,
      pct.2 > min_pct
    ) %>%
    pull(peak)

  message(prefix, ": up peaks = ", length(peaks_up))
  message(prefix, ": down peaks = ", length(peaks_down))

  motif_up <- if (length(peaks_up) >= 10) {
    FindMotifs(object = object, features = peaks_up, assay = assay)
  } else {
    warning(prefix, ": fewer than 10 up peaks; skipping motif enrichment")
    NULL
  }

  motif_down <- if (length(peaks_down) >= 10) {
    FindMotifs(object = object, features = peaks_down, assay = assay)
  } else {
    warning(prefix, ": fewer than 10 down peaks; skipping motif enrichment")
    NULL
  }

  if (!is.null(motif_up)) {
    write_tsv(motif_up, file.path(outdir, paste0(prefix, "_motifs_up.tsv")))
  }

  if (!is.null(motif_down)) {
    write_tsv(motif_down, file.path(outdir, paste0(prefix, "_motifs_down.tsv")))
  }

  list(
    peaks_up = peaks_up,
    peaks_down = peaks_down,
    motif_up = motif_up,
    motif_down = motif_down
  )

}

# fdr_thresh = 0.01, logfc_thresh = 0.2, min_pct = 0.03
# Dual-high vs dual-low
res_hh_ll <- find_motif(
  object = ovca,
  da = da_hh_ll,
  prefix = "HH_vs_LL",
  assay = "ATAC",
  fdr_thresh = 0.01,
  logfc_thresh = 0.2,
  min_pct = 0.03
)

# Mechano-EMP-high vs dual-low
res_lh_ll <- find_motif(
  object = ovca,
  da = da_lh_ll,
  prefix = "LH_vs_LL",
  assay = "ATAC",
  fdr_thresh = 0.01,
  logfc_thresh = 0.2,
  min_pct = 0.03
)

# Mes-ECM-high vs dual-low
res_hl_ll <- find_motif(
  object = ovca,
  da = da_hl_ll,
  prefix = "HL_vs_LL",
  assay = "ATAC",
  fdr_thresh = 0.01,
  logfc_thresh = 0.2,
  min_pct = 0.03
)

saveRDS(res_lh_ll, file = int_file("res_lh_ll.RDS"))
saveRDS(res_hl_ll, file = int_file("res_hl_ll.RDS"))
saveRDS(res_hh_ll, file = int_file("res_hh_ll.RDS"))

rm(ovca)

make_signed_motif_df <- function(
    mtf_up,
    mtf_dn,
    comparison_name,
    fdr_thresh = 0.05
) {

  up <- mtf_up %>%
    mutate(
      direction = "up",
      signed_log10FDR = -log10(pmax(p.adjust, .Machine$double.xmin)),
      signed_log2FE = log2(fold.enrichment),
      sig = fold.enrichment > 1 & p.adjust < fdr_thresh
    )

  dn <- mtf_dn %>%
    mutate(
      direction = "down",
      signed_log10FDR = log10(pmax(p.adjust, .Machine$double.xmin)),
      signed_log2FE = -log2(fold.enrichment),
      sig = fold.enrichment > 1 & p.adjust < fdr_thresh
    )

  bind_rows(up, dn) %>%
    mutate(
      motif_TF = motif.name,
      comparison = comparison_name,
      abs_log10FDR = abs(signed_log10FDR),
      abs_log2FE = abs(signed_log2FE)
    ) %>%
    group_by(motif, motif_TF) %>%
    arrange(
      desc(sig),
      p.adjust,
      desc(abs_log2FE),
      .by_group = TRUE
    ) %>%
    slice(1) %>%
    ungroup()
}

make_hl_lh_comparison <- function(hl_mtf, lh_mtf, log2FE_thresh = 0) {
  hl_mtf %>%
    select(
      motif, motif_TF,
      signed_log10FDR_hl = signed_log10FDR,
      signed_log2FE_hl = signed_log2FE,
      p_adjust_hl = p.adjust,
      sig_hl = sig
    ) %>%
    inner_join(
      lh_mtf %>%
        select(
          motif, motif_TF,
          signed_log10FDR_lh = signed_log10FDR,
          signed_log2FE_lh = signed_log2FE,
          p_adjust_lh = p.adjust,
          sig_lh = sig
        ),
      by = c("motif", "motif_TF")
    ) %>%
    mutate(
      hl_up   = sig_hl & signed_log2FE_hl > log2FE_thresh,
      hl_down = sig_hl & signed_log2FE_hl < -log2FE_thresh,
      lh_up   = sig_lh & signed_log2FE_lh > log2FE_thresh,
      lh_down = sig_lh & signed_log2FE_lh < -log2FE_thresh,

      label_score = abs(signed_log10FDR_hl) + abs(signed_log10FDR_lh),

      pattern = case_when(
        lh_up & hl_up       ~ "both_up",
        lh_down & hl_down   ~ "both_down",
        lh_up & hl_down     ~ "LH_up_HL_down",
        lh_down & hl_up     ~ "LH_down_HL_up",
        lh_up & !hl_up      ~ "LH_up_HL_notUp",
        hl_up & !lh_up      ~ "LH_notUp_HL_up",
        lh_down & !hl_down  ~ "LH_down_HL_notDown",
        hl_down & !lh_down  ~ "LH_notDown_HL_down",
        TRUE                ~ "other"
      )
    ) %>%
    arrange(desc(label_score))
}


# logFC > 0.2
# pct > 0.03
# DA-peak adjusted P < 0.01; motif FDR < 0.05

mtf_hl_ll_up <- read.table(paste0(outdir, "/HL_vs_LL_motifs_up.tsv"), header = T, sep = "\t", stringsAsFactors = F)
mtf_hl_ll_dn <- read.table(paste0(outdir, "/HL_vs_LL_motifs_down.tsv"), header = T, sep = "\t", stringsAsFactors = F)

mtf_lh_ll_up <- read.table(paste0(outdir, "/LH_vs_LL_motifs_up.tsv"), header = T, sep = "\t", stringsAsFactors = F)
mtf_lh_ll_dn <- read.table(paste0(outdir, "/LH_vs_LL_motifs_down.tsv"), header = T, sep = "\t", stringsAsFactors = F)


mtf_hl <- make_signed_motif_df(
  mtf_up = mtf_hl_ll_up,
  mtf_dn = mtf_hl_ll_dn,
  comparison_name = "HL_vs_LL",
  fdr_thresh = 0.05
)

mtf_lh <- make_signed_motif_df(
  mtf_up = mtf_lh_ll_up,
  mtf_dn = mtf_lh_ll_dn,
  comparison_name = "LH_vs_LL",
  fdr_thresh = 0.05
)

hl_lh_motif <- make_hl_lh_comparison(
  hl_mtf = mtf_hl,
  lh_mtf = mtf_lh,
  log2FE_thresh = 0.2
)

table(hl_lh_motif$pattern)


# scatter plot on motif enrichment to show shared motif signature (TEAD-AP-1),
#   & motifs uniquely enriched in Mes-ECM-high or Mechano-EMP-high cells

hl_lh_motif <- hl_lh_motif %>%
  mutate(
    pattern2 = case_when(
      lh_up & hl_up        ~ "both_up",
      lh_down & hl_down    ~ "both_down",
      lh_up & !hl_up       ~ "Mechano_EMP_uniq_up",
      hl_up & !lh_up       ~ "Mes_ECM_uniq_up",

      TRUE                 ~ "other"
    )
  )

saveRDS(hl_lh_motif, file = int_file("hl_lh_motif.RDS"))

pattern.cols <- c(
  "both_up" = "#960f08",
  "both_down" = "#4575B4",
  "Mechano_EMP_uniq_up" = "#F096A2",
  "Mes_ECM_uniq_up" = "#d69045"
)

hl_lh_lab <- subset(hl_lh_motif, motif_TF %in% c(
  # shared TEAD/AP-1 gain
  "TEAD1", "TEAD2", "TEAD3", "TEAD4",
  "FOSB::JUN", "FOSL2::JUN(var.2)", "FOSL2::JUND(var.2)",
  "ATF3", "ATF2",

  # shared GC-rich/promoter-associated loss
  "KLF15", "KLF14", "SP1", "SP3", "EGR1", "EGR3", "NFYA", "NFYB",

  # Mechano-EMP-specific enhancer extension
  "FOSL1", "FOSL2", "BATF", "BATF3",
  "NFE2", "MAF", "REL", "ELF5",

  # limited Mes-ECM-biased motifs
  "FOSL1::JUN(var.2)", "CREB3L4(var.2)", "CENPB", "GSC"

) )

pdf(fig_file("hl_lh_motif_slog2FE.pdf"), width = 6, height = 4.2)
ggplot(hl_lh_motif, aes(x = signed_log2FE_hl, y = signed_log2FE_lh)) +

  # motifs not in shared motif signature
  geom_point(
    data = subset(hl_lh_motif, !pattern2 %in% c("both_up", "both_down", "Mechano_EMP_uniq_up", "Mes_ECM_uniq_up") ),
    shape = 1,
    size = 1.2,
    stroke = 0.4,
    color = "grey60"
  ) +

  # shared motif signature
  geom_point(
    data = subset(hl_lh_motif, pattern2 %in% c("both_up", "both_down", "Mechano_EMP_uniq_up", "Mes_ECM_uniq_up") ),
    aes(color = pattern2, alpha = 0.7),
    shape = 16,
    size = 1.8
  ) +

  geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", linewidth = 0.4, color = "grey50") +
  geom_hline(yintercept = c(-0.2, 0.2), linetype = "dashed", linewidth = 0.4, color = "grey50") +

  geom_text_repel(
    data = hl_lh_lab,
    aes(label = motif_TF, color = pattern2),
    size = 3,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size = 0.3,
    min.segment.length = 0,
    max.overlaps = Inf
  ) +

  scale_color_manual(
    name = NULL,
    values = pattern.cols,
    breaks = c(
      "both_up",
      "both_down",
      "Mechano_EMP_uniq_up",
      "Mes_ECM_uniq_up"
    ),
    labels = c(
      "Shared activation",
      "Shared depletion",
      "Mechano-EMP-specific",
      "Mes-ECM-specific"
    ),
    na.value = "grey80"
  ) +

  coord_equal() +
  xlim(-1.6, 1.6) +
  ylim(-1.6, 1.6) +

  labs(
    x = "signed log2FE: Mes-ECM-high vs Ref",
    y = "signed log2FE: Mechano-EMP-high vs Ref"
  ) +

  theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.ticks = element_line(linewidth = 0.4, color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "right"
  )

dev.off()

# make barplots showing motif enrichment for exemplary TFs
mtf_hh_ll_up <- read.table(paste0(outdir, "/HH_vs_LL_motifs_up.tsv"), header = T, sep = "\t", stringsAsFactors = F)
mtf_hh_ll_dn <- read.table(paste0(outdir, "/HH_vs_LL_motifs_down.tsv"), header = T, sep = "\t", stringsAsFactors = F)

mtf_hh <- make_signed_motif_df(
  mtf_up = mtf_hh_ll_up,
  mtf_dn = mtf_hh_ll_dn,
  comparison_name = "HH_vs_LL",
  fdr_thresh = 0.05
)

# Build long table
mtf_all <- bind_rows(
  mtf_hl,
  mtf_lh,
  mtf_hh
) %>%
  mutate(
    comparison = recode(
      comparison,
      HL_vs_LL = "Mes-ECM-high vs dual-low",
      LH_vs_LL = "Mechano-EMP-high vs dual-low",
      HH_vs_LL = "dual-high vs dual-low"
    ),
    comparison = factor(
      comparison,
      levels = c(
        "dual-high vs dual-low",
        "Mechano-EMP-high vs dual-low",
        "Mes-ECM-high vs dual-low"
      )
    )
  )

plot_df <- mtf_all %>%
  filter(
    motif_TF %in% c("TEAD1", "FOSB::JUN")
  ) %>%
  mutate(motif_TF = factor(motif_TF, levels = c("TEAD1", "FOSB::JUN") ) )

p <- ggplot(
  plot_df,
  aes(
    x = abs(signed_log10FDR),
    y = comparison,
    fill = signed_log2FE
  )
) +
  geom_col(
    width = 0.7,
    color = "black",
    linewidth = 0.2
  ) +
  geom_vline(
    xintercept = -log10(0.05),
    linetype = "dashed",
    linewidth = 0.4,
    color = "grey40"
  ) +
  facet_grid(
    ~ motif_TF,
    scales = "free_x",
    space = "fixed"
  ) +
  scale_fill_gradientn(
    colours = c("#0d4d91", "white", "#960000"),
    values = scales::rescale(
      c(-1.6, 0, 1.2),
      from = c(-1.6, 1.2)
    ),
    limits = c(-1.6, 1.2),
    oob = scales::squish,
    name = expression("signed log"[2]*"FE")
  ) +
  labs(
    x = expression(-log[10]("FDR"))
  ) +
  theme_classic(base_size = 10) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    legend.position = "right"
  )

ggsave(
  fig_file("shared_motif_up_down_barplots.pdf"),
  p,
  width = 8,
  height = 1.5
)


# get & visualize shared and state-specific peaks
# get peaks


prep_da <- function(
    da,
    suffix,
    fdr_thresh = 0.01,
    lfc_thresh = 0,
    min_pct = 0.1
) {
  da %>%
    as.data.frame() %>%
    transmute(
      peak,
      !!paste0("avg_log2FC_", suffix) := avg_log2FC,
      !!paste0("FDR_", suffix) := p_val_adj,
      !!paste0("pct1_", suffix) := pct.1,
      !!paste0("pct2_", suffix) := pct.2,
      !!paste0("gained_", suffix) :=
        p_val_adj < fdr_thresh & avg_log2FC > lfc_thresh & pct.1 > min_pct,
      !!paste0("depleted_", suffix) :=
        p_val_adj < fdr_thresh & avg_log2FC < -lfc_thresh & pct.2 > min_pct,
      !!paste0("signed_log10FDR_", suffix) :=
        sign(avg_log2FC) * -log10(pmax(p_val_adj, .Machine$double.xmin))
    )
}


da_hl_ll.2 <- prep_da(da_hl_ll, "hl", fdr_thresh = 0.01, lfc_thresh = 0.2, min_pct = 0.03)
da_lh_ll.2 <- prep_da(da_lh_ll, "lh", fdr_thresh = 0.01, lfc_thresh = 0.2, min_pct = 0.03)
da_hh_ll.2 <- prep_da(da_hh_ll, "hh", fdr_thresh = 0.01, lfc_thresh = 0.2, min_pct = 0.03)

rm(da_hh_ll, da_hl_ll, da_lh_ll)

da_all <- da_hl_ll.2 %>%
  full_join(da_lh_ll.2, by = "peak") %>%
  full_join(da_hh_ll.2, by = "peak") %>%
  mutate(
    peak_class = case_when(
      gained_hl & gained_lh ~ "shared gained",
      gained_hl & !gained_lh ~ "HL-specific gained",
      gained_lh & !gained_hl ~ "LH-specific gained",
      depleted_hl & depleted_lh ~ "shared depleted",
      TRUE ~ "other"
    ),
    peak_class = factor(
      peak_class,
      levels = c(
        "shared gained",
        "HL-specific gained",
        "LH-specific gained",
        "shared depleted",
        "other"
      )
    )
  )

# -----------------------------
# volcano plots for DA peaks
# -----------------------------
make_volcano_density <- function(df, fc_col, fdr_col, title = NULL) {
  plot_df <- df %>%
    mutate(
      log2FC = .data[[fc_col]],
      neglog10FDR = -log10(pmax(.data[[fdr_col]], .Machine$double.xmin))
    )

  ggplot(plot_df, aes(x = log2FC, y = neglog10FDR)) +
    stat_binhex(bins = 100) +
    geom_vline(xintercept = 0, linetype = "dashed",
               linewidth = 0.2, color = "grey50") +
    scale_fill_viridis_c(trans = "log10", name = "Peak count") +
    labs(
      title = title,
      x = "Average log2 fold change",
      y = "-log10(FDR)"
    ) +
    theme_classic(base_size = 8) +
    theme(
      plot.title = element_text(size = 9, face = "bold"),
      axis.title = element_text(size = 8),
      axis.text = element_text(size = 7),
      legend.title = element_text(size = 7),
      legend.text = element_text(size = 6)
    )
}

volc_lh_df <- da_lh_ll.2 %>%
  transmute(
    comparison = "Mechano-EMP-high vs dual-low",
    log2FC = avg_log2FC_lh,
    neglog10FDR = -log10(pmax(FDR_lh, .Machine$double.xmin))
  )

volc_hl_df <- da_hl_ll.2 %>%
  transmute(
    comparison = "Mes-ECM-high vs dual-low",
    log2FC = avg_log2FC_hl,
    neglog10FDR = -log10(pmax(FDR_hl, .Machine$double.xmin))
  )

volc_all <- bind_rows(volc_lh_df, volc_hl_df)

xlim_shared <- range(volc_all$log2FC, finite = TRUE)
ylim_shared <- range(volc_all$neglog10FDR, finite = TRUE)

p_lh <- make_volcano_density(
  da_lh_ll.2,
  fc_col = "avg_log2FC_lh",
  fdr_col = "FDR_lh",
  title = "Mechano-EMP-high vs dual-low"
) +
  coord_cartesian(xlim = xlim_shared, ylim = ylim_shared)

p_hl <- make_volcano_density(
  da_hl_ll.2,
  fc_col = "avg_log2FC_hl",
  fdr_col = "FDR_hl",
  title = "Mes-ECM-high vs dual-low"
) +
  coord_cartesian(xlim = xlim_shared, ylim = ylim_shared)

p_volcano <- p_hl + p_lh + plot_layout(guides = "collect") &
  theme(legend.position = "right")

ggsave(fig_file("da_peaks_volcano_density_HL_LH.pdf"), p_volcano, width = 5, height = 2.3)

# venn diagram
# convert to list of peak IDs
peak_gain_list <- list("Mes-ECM" = da_all$peak[which( da_all$gained_hl ) ],
           "Mechano-EMP" = da_all$peak[which(da_all$gained_lh) ])

pdf(fig_file("peaks_up_venn_fdr_lfc_pct.pdf"))
plot(
  euler(peak_gain_list),
  fills = list(fill = c("Mes-ECM" = "#d69045", "Mechano-EMP" = "#F096A2"), alpha = 0.7),
  edges = list(col = "white", lwd = 1),
  labels = list(font = 2),
  quantities = list(font = 1.2),
  main = NULL
)
dev.off()

# Preserve signed motif tables for all three comparisons.
saveRDS(mtf_hh, int_file("hh_signed_motifs.RDS"))
write_tsv(mtf_hh, table_file("HH_signed_motifs.tsv"))
write_tsv(hl_lh_motif, table_file("HL_LH_signed_motifs.tsv"))

# Extended Data Fig. 7a: dual-high signed motif enrichment (mtf_HH.R).
mtf_hh <- mtf_hh[order(mtf_hh$p.adjust), ]


mtf_hh$hl_lh_pattern <- hl_lh_motif$pattern2[match(mtf_hh$motif, hl_lh_motif$motif) ]

# volcano plot on motif enrichment
mtf_hh_lab <- subset(mtf_hh, motif_TF %in% c(
  # shared TEAD/AP-1 gain
  "TEAD1", "TEAD2", "TEAD3", "TEAD4",
  "FOSB::JUN", "FOSL2::JUN(var.2)", "FOSL2::JUND(var.2)",
  "ATF3", "ATF2",

  # shared GC-rich/promoter-associated loss
  "KLF15", "KLF14", "SP1", "SP3", "EGR1", "EGR3", "NFYA", "NFYB",

  # Mechano-EMP-specific enhancer extension
  "FOSL1", "FOSL2", "BATF", "BATF3",
  "NFE2", "MAF", "REL",

  # limited Mes-ECM-biased motifs
  "FOSL1::JUN(var.2)", "CREB3L4(var.2)"

) )

pattern.cols <- c(
  "both_up" = "#960f08",
  "both_down" = "#4575B4",
  "Mechano_EMP_uniq_up" = "#F096A2",
  "Mes_ECM_uniq_up" = "#d69045"
)

pdf(fig_file("hh_mtf_vcn.pdf"), width = 6, height = 4.2)
ggplot(mtf_hh, aes(x = signed_log2FE, y = abs_log10FDR)) +

  # motifs not in shared motif signature
  geom_point(
    data = subset(mtf_hh, !hl_lh_pattern %in% c("both_up", "both_down", "Mechano_EMP_uniq_up", "Mes_ECM_uniq_up") ),
    shape = 1,
    size = 1.2,
    stroke = 0.4,
    color = "grey60"
  ) +

  # shared motif signature
  geom_point(
    data = subset(mtf_hh, hl_lh_pattern %in% c("both_up", "both_down", "Mechano_EMP_uniq_up", "Mes_ECM_uniq_up") ),
    aes(color = hl_lh_pattern, alpha = 0.7),
    shape = 16,
    size = 1.8
  ) +

  geom_vline(xintercept = c(-0.2, 0.2), linetype = "dashed", linewidth = 0.4, color = "grey50") +
  geom_hline(yintercept = -log10(0.05) , linetype = "dashed", linewidth = 0.4, color = "grey50") +

  geom_text_repel(
    data = mtf_hh_lab,
    aes(label = motif_TF, color = hl_lh_pattern),
    size = 3,
    box.padding = 0.35,
    point.padding = 0.2,
    segment.color = "grey60",
    segment.size = 0.3,
    min.segment.length = 0,
    max.overlaps = Inf
  ) +

  scale_color_manual(
    name = NULL,
    values = pattern.cols,
    breaks = c(
      "both_up",
      "both_down",
      "Mechano_EMP_uniq_up",
      "Mes_ECM_uniq_up"
    ),
    labels = c(
      "Shared activation",
      "Shared depletion",
      "Mechano-EMP-specific",
      "Mes-ECM-specific"
    ),
    na.value = "grey80"
  ) +

  labs(
    x = "signed log2FE",
    y = "-log10FDR"
  ) +

  theme_classic(base_size = 11) +
  theme(
    axis.line = element_line(linewidth = 0.4, color = "black"),
    axis.ticks = element_line(linewidth = 0.4, color = "black"),
    axis.text = element_text(color = "black"),
    legend.position = "right"
  )

dev.off()
