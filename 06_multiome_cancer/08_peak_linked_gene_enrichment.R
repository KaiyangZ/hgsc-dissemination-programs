#!/usr/bin/env Rscript
# ORA of upregulated genes linked to gained peaks; Fig. 3j,l and Extended Data Fig. 7b.

source("06_multiome_cancer/functions/setup.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(readr)
  library(ggplot2)
  library(ggpubr)
  library(ggrepel)
  library(patchwork)
  library(ggnewscale)
})


links <- readRDS(int_file("links.RDS"))
gene_gr <- readRDS(int_file("gene.coords.RDS"))

da_hh_ll <- read.table(table_file("DA_peaks_all/HH_vs_LL.tsv"), header = T, sep = "\t", stringsAsFactors = F)
da_hl_ll <- read.table(table_file("DA_peaks_all/HL_vs_LL.tsv"), header = T, sep = "\t", stringsAsFactors = F)
da_lh_ll <- read.table(table_file("DA_peaks_all/LH_vs_LL.tsv"), header = T, sep = "\t", stringsAsFactors = F)

deg_hh_ll <- readRDS(int_file("markers_rna.1.RDS"))
deg_hl_ll <- readRDS(int_file("markers_rna.3.RDS"))
deg_lh_ll <- readRDS(int_file("markers_rna.2.RDS"))

# get & visualize shared and state-specific peaks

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

# find genes asscociated with the gained peaks in each state
gene_gain_hh <- unique( subset(links, peak %in% da_hh_ll.2$peak[which(da_hh_ll.2$gained_hh == TRUE) ] & score > 0 )$gene )

gene_gain_hl <- unique( subset(links, peak %in% da_hl_ll.2$peak[which(da_hl_ll.2$gained_hl == TRUE) ] & score > 0)$gene )

gene_gain_lh <- unique( subset(links, peak %in% da_lh_ll.2$peak[which(da_lh_ll.2$gained_lh == TRUE) ] & score > 0)$gene )

# take degs into account
deg_hh_ll_up <- rownames(subset( deg_hh_ll, p_val_adj < 0.01 & pct.1 > 0.03 & avg_log2FC > 0.2 ) )
deg_hl_ll_up <- rownames(subset( deg_hl_ll, p_val_adj < 0.01 & pct.1 > 0.03 & avg_log2FC > 0.2 ) )
deg_lh_ll_up <- rownames(subset( deg_lh_ll, p_val_adj < 0.01 & pct.1 > 0.03 & avg_log2FC > 0.2 ) )

deg_da_gain_hh = intersect(deg_hh_ll_up, gene_gain_hh)
deg_da_gain_hl = intersect(deg_hl_ll_up, gene_gain_hl)
deg_da_gain_lh = intersect(deg_lh_ll_up, gene_gain_lh)

# remove ribosomal genes

deg_da_gain_hh.id = gene_gr$gene_id[match(deg_da_gain_hh[!grepl("^RPL|^RPS", deg_da_gain_hh) ], gene_gr$gene_name) ]
deg_da_gain_hl.id = gene_gr$gene_id[match(deg_da_gain_hl[!grepl("^RPL|^RPS", deg_da_gain_hl) ], gene_gr$gene_name) ]
deg_da_gain_lh.id = gene_gr$gene_id[match(deg_da_gain_lh[!grepl("^RPL|^RPS", deg_da_gain_lh) ], gene_gr$gene_name) ]

da_genes <- list(gain_hh = deg_da_gain_hh.id,
                 gain_hl = deg_da_gain_hl.id,
                 gain_lh = deg_da_gain_lh.id)

# ORA

gsets <- readRDS(cfg$multiome_cancer$msigdb_gene_sets)

stopifnot(
  is.list(gsets), !is.data.frame(gsets), length(gsets) > 0L,
  !is.null(names(gsets)), !anyDuplicated(names(gsets)),
  all(vapply(gsets, is.character, logical(1)))
)

# ----------------------------
# ORA settings
# ----------------------------
bg_genes <- gene_gr$gene_id

N <- length(bg_genes)

# restrict gene sets to the same universe
gsets_bg <- lapply(gsets, function(x) {
  x <- unique(as.character(x))
  intersect(x, bg_genes)
})

gset_size <- vapply(gsets_bg, length, integer(1))

gsets_bg <- gsets_bg[
  gset_size >= 20 & gset_size <= 1000
]

# ----------------------------
# ORA function
# ----------------------------

run_ora_one <- function(genes, gsets_bg, bg_genes) {

  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  genes <- intersect(genes, bg_genes)

  D <- length(genes)
  N <- length(bg_genes)

  ov_list <- lapply(gsets_bg, intersect, y = genes)

  K <- vapply(ov_list, length, integer(1))
  S <- vapply(gsets_bg, length, integer(1))

  expected <- D * S / N

  pval <- rep(NA_real_, length(gsets_bg))
  ok <- D > 0 & S > 0 & N > S

  pval[ok] <- phyper(
    q = K[ok] - 1,
    m = S[ok],
    n = N - S[ok],
    k = D,
    lower.tail = FALSE
  )

  padj <- rep(NA_real_, length(pval))
  padj[!is.na(pval)] <- p.adjust(pval[!is.na(pval)], method = "BH")

  fold_enrichment <- ifelse(expected > 0, K / expected, NA_real_)
  gene_ratio <- ifelse(D > 0, K / D, NA_real_)
  bg_ratio <- S / N

  ov_genes <- vapply(ov_list, paste, collapse = ",", character(1))
  ov <- paste0(K, "/", S, " | ", ov_genes)

  stats <- data.frame(
    gset = names(gsets_bg),
    pval = pval,
    padj = padj,
    K = K,
    S = S,
    D = D,
    N = N,
    expected = expected,
    fold_enrichment = fold_enrichment,
    gene_ratio = gene_ratio,
    bg_ratio = bg_ratio,
    ov = ov,
    ov_genes = ov_genes,
    stringsAsFactors = FALSE
  )

  rownames(stats) <- stats$gset

  stats
}

# run ORA
hyper_stats <- lapply(da_genes, run_ora_one, gsets_bg = gsets_bg, bg_genes = bg_genes)

saveRDS(hyper_stats, file = int_file("hyper_stats.RDS"))

# summarize ORA
alpha <- 0.05
min_overlap <- 5

ora_all <- bind_rows(hyper_stats, .id = "comparison") %>%
  mutate(
    neglog10FDR = -log10(pmax(padj, .Machine$double.xmin)),
    gene_ratio_label = paste0(K, "/", D),
    bg_ratio_label = paste0(S, "/", N)
  )

# significant enriched gene sets
ora_sig_df <- ora_all %>%
  filter(
    !is.na(padj),
    padj < alpha,
    K >= min_overlap,
    fold_enrichment > 1
  ) %>%
  arrange(comparison, padj, desc(fold_enrichment), desc(K))

ora_sig <- split(ora_sig_df$gset, ora_sig_df$comparison)

saveRDS(ora_sig, file = int_file("ora_sig.RDS"))

# plot representative gene sets per DA-gene list
rep_gsets <- list(
  gain_hl = c(
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION",
    "REACTOME_COLLAGEN_FORMATION",
    "WP_FOCAL_ADHESION_PI3KAKTMTORSIGNALING",
    "REACTOME_SIGNALING_BY_TGF_BETA_RECEPTOR_COMPLEX"
  ),

  gain_lh = c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_HYPOXIA",
    "REACTOME_EPH_EPHRIN_SIGNALING",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "HALLMARK_APICAL_JUNCTION"
  ),

  gain_hh = c(
    "HALLMARK_TNFA_SIGNALING_VIA_NFKB",
    "HALLMARK_EPITHELIAL_MESENCHYMAL_TRANSITION",
    "HALLMARK_HYPOXIA",
    "HALLMARK_APICAL_JUNCTION",
    "REACTOME_EXTRACELLULAR_MATRIX_ORGANIZATION"
  )
)

saveRDS(rep_gsets, file = int_file("rep_gsets.RDS"))

rep_tbl <- bind_rows(
  lapply(names(rep_gsets), function(comp) {
    tibble(
      comparison = comp,
      gset = rep_gsets[[comp]],
      rep_rank = seq_along(rep_gsets[[comp]])
    )
  })
)

ora_rep_df <- rep_tbl %>%
  left_join(
    ora_all,
    by = c("comparison", "gset")
  )

rep_not_sig <- ora_rep_df %>%
  filter(
    !is.na(pval),
    is.na(padj) | padj >= alpha | K < min_overlap | fold_enrichment <= 1
  ) %>%
  dplyr::select(
    comparison,
    gset,
    padj,
    K,
    S,
    fold_enrichment
  )

rep_not_sig


ora_bar_df <- ora_rep_df %>%
  filter(
    !is.na(padj),
    padj < alpha,
    K >= min_overlap,
    fold_enrichment > 1
  ) %>%
  mutate(
    comparison = factor(comparison, levels = c("gain_hl", "gain_lh", "gain_hh"))
  )

# Order gene sets within each comparison by fold enrichment.
# For y-axis factors, lower levels appear at the bottom, so arrange ascending
# to make the highest fold enrichment appear at the top.
ora_bar_df <- ora_bar_df %>%
  arrange(comparison, fold_enrichment) %>%
  mutate(
    gset_plot = paste(comparison, gset, sep = "___"),
    gset_plot = factor(gset_plot, levels = unique(gset_plot))
  )

ora_bar_df <- ora_bar_df %>%
  mutate(
    sig_star = case_when(
      padj < 1e-4 ~ "****",
      padj < 1e-3 ~ "***",
      padj < 1e-2 ~ "**",
      padj < 0.05 ~ "*",
      TRUE ~ ""
    )
  ) %>%
  group_by(comparison) %>%
  mutate(
    x_star = 0.03 * max(fold_enrichment, na.rm = TRUE)
  ) %>%
  ungroup()


df_hl <- ora_bar_df %>% filter(comparison == "gain_hl")
df_lh <- ora_bar_df %>% filter(comparison == "gain_lh")
df_hh <- ora_bar_df %>% filter(comparison == "gain_hh")

comp_cols <- c(
  gain_hh = "#37014a",  
  gain_hl = "#693701",  
  gain_lh = "#781d29"  
)

p_ora_rep <- ggplot() +
  geom_col(
    data = df_hl,
    aes(x = fold_enrichment, y = gset_plot, fill = neglog10FDR),
    width = 0.75
  ) +
  scale_fill_gradient(
    low = "white", 
    high = comp_cols["gain_hl"], 
    limits = c(0, max(df_hl$neglog10FDR, na.rm = TRUE)),
    name = expression(-log[10]("FDR"))
  ) +
  ggnewscale::new_scale_fill() +

  geom_col(
    data = df_lh,
    aes(x = fold_enrichment, y = gset_plot, fill = neglog10FDR),
    width = 0.75
  ) +
  scale_fill_gradient(
    low = "white", 
    high = comp_cols["gain_lh"], 
    limits = c(0, max(df_lh$neglog10FDR, na.rm = TRUE)),
    name = expression(-log[10]("FDR"))
  ) +
  ggnewscale::new_scale_fill() +

  geom_col(
    data = df_hh,
    aes(x = fold_enrichment, y = gset_plot, fill = neglog10FDR),
    width = 0.75
  ) +
  scale_fill_gradient(
    low = "white", 
    high = comp_cols["gain_hh"], 
    limits = c(0, max(df_hh$neglog10FDR, na.rm = TRUE)),
    name = expression(-log[10]("FDR"))
  ) +

  geom_text(
    data = ora_bar_df,
    aes(
      x = x_star,
      y = gset_plot,
      label = sig_star
    ),
    inherit.aes = FALSE,
    hjust = 0,
    vjust = 0.5,
    size = 5,
    fontface = "bold",
    color = "black"
  ) +

  facet_wrap(~ comparison, scales = "free_y") +
  scale_y_discrete(
    labels = function(x) sub("^.*___", "", x)
  ) +
  labs(
    x = "Fold enrichment",
    y = NULL
  ) +
  theme_classic(base_size = 12) +
  theme(
    strip.background = element_blank(),
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 13),
    axis.text.x = element_text(size = 13),
    axis.line.y = element_blank(),
    axis.ticks.y = element_blank(),
    legend.position = "right"
  )

ggsave(
  filename = fig_file("ora_rep_gs_barplot.pdf"),
  plot = p_ora_rep,
  width = 25,
  height = 2.5
)

saveRDS(ora_rep_df, file = int_file("ora_rep_gs.RDS"))
saveRDS(ora_bar_df, file = int_file("ora_rep_gs_plot_df.RDS"))

saveRDS(ora_all, file = int_file("ora_all.RDS"))
saveRDS(ora_sig_df, file = int_file("ora_sig_df.RDS"))
