#!/usr/bin/env Rscript
# Dual-high activated TF co-regulatory network; Extended Data Fig. 7d.

source("06_multiome_cancer/functions/setup.R")

# -----------------------------------------------------------------------------
# TF-TF co-regulatory similarity network among TFs up in HH
#
#   1. Sparse target-regulatory matrix before computing TF-TF similarity.
#   2. Sparse TF-TF graph using kNN edges plus high global similarity edges.
#   3. Node fill color = differential TF evidence.
#   4. Node size = regulatory strength from the TF-target regulatory matrix.
#   5. Weighted force-directed layout
# -----------------------------------------------------------------------------

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(purrr)
  library(scales)

  library(igraph)
  library(tidygraph)
  library(ggraph)
  library(ggplot2)
  library(ggrepel)
  library(shadowtext)
})

set.seed(123)

# Keep the top target genes per TF before calculating TF-TF similarity.
# The call uses q = 0.80, retaining approximately the strongest 20% positive regulatory
# links per TF, while min_targets_per_tf prevents small TFs from disappearing.
target_weight_quantile <- 0.80
min_targets_per_tf    <- 100

# Sparse TF-TF network construction.
# k_nn = number of nearest co-regulatory neighbors retained per TF.
# global_edge_quantile keeps very strong TF-TF similarities globally.
k_nn                 <- 5
global_edge_quantile <- 0.80
min_edge_similarity  <- 0

# Label only the strongest / most differential TFs,
# here I label all
top_n_labels <- 50

# -----------------------------------------------------------------------------
# Helper functions
# -----------------------------------------------------------------------------

source("06_multiome_cancer/functions/network_helpers.R")

plot_tf_network <- function(g,
                            layout_name = "fr",
                            plot_title = "TF-TF co-regulatory similarity network",
                            plot_subtitle = NULL) {

  diff_max <- max(igraph::vertex_attr(g, "neg_log10FDR_global"), na.rm = TRUE)

  if (!is.finite(diff_max) || diff_max <= 0) {
    diff_max <- 1
  }

  # Create layout explicitly so x/y coordinates are available
  if (layout_name %in% c("fr", "kk")) {
    lay <- ggraph::create_layout(
      g,
      layout = layout_name,
      weights = igraph::E(g)$weight
    )
  } else {
    lay <- ggraph::create_layout(
      g,
      layout = layout_name
    )
  }

  label_y_offset <- 0.035 * diff(range(lay$y, na.rm = TRUE))

  ggraph(lay) +
    geom_edge_link(
      aes(width = similarity),
      colour = "grey70",
      lineend = "round",
      show.legend = TRUE
    ) +
    scale_edge_width(
      range = c(0.3, 1.5),
      name = "Co-regulatory\nsimilarity"
    ) +
    geom_node_point(
      aes(
        size = reg_strength_plot,
        fill = neg_log10FDR_global
      ),
      shape = 21,
      colour = "grey20",
      stroke = 0.25,
      alpha = 0.95
    ) +
    scale_size_continuous(
      range = c(3, 15),
      name = "Regulatory\nstrength"
    ) +
    scale_fill_gradientn(
      colours = c("white", "#FDBB84", "#E34A33", "#7F0000"),
      limits = c(0, diff_max),
      oob = scales::squish,
      name = "Differential\nTF evidence",
      na.value = "grey85"
    ) +
    shadowtext::geom_shadowtext(
      data = lay,
      aes(
        x = x,
        y = y - label_y_offset,
        label = label
      ),
      size = 5,
      colour = "grey10",
      bg.colour = "white",
      bg.r = 0.07,
      hjust = 0.5,
      vjust = 0,
      show.legend = FALSE
    ) +
    theme_void() +
    labs(
      title = plot_title,
      subtitle = plot_subtitle
    ) +
    theme(
      plot.title = element_text(hjust = 0.5, face = "bold", size = 14),
      plot.subtitle = element_text(hjust = 0.5, size = 10),
      legend.position = "right"
    )
}

# -----------------------------------------------------------------------------
# Load data
# -----------------------------------------------------------------------------
res_sample = read.table( table_file("TFact_sample_psdbk_delta_ttest_vs_LL.tsv"), sep = "\t", header = T, stringsAsFactors = F)
res_sample$comparison <- normalize_state_comparisons(res_sample$comparison)

# take HH vs LL
hh_up_tfs <- res_sample %>%
         filter( comparison == "dual-high vs dual-low" & mean_delta > 0 & FDR_global < 0.05) %>%
   pull(TF)

# Load global trans-regulatory network.
glb_reg <- read.table(
  linger_file("cell_population_trans_regulatory.txt"),
  row.names = 1,
  header = TRUE,
  sep = "\t",
  stringsAsFactors = FALSE,
  check.names = FALSE
)

reg_hh_up_raw <- glb_reg[, hh_up_tfs, drop = FALSE]

# Keep only target genes with at least one positive regulatory weight.
reg_hh_up_raw <- as.matrix(reg_hh_up_raw)
storage.mode(reg_hh_up_raw) <- "numeric"
reg_hh_up_raw[!is.finite(reg_hh_up_raw)] <- 0
reg_hh_up_raw[reg_hh_up_raw < 0] <- 0
reg_hh_up_raw <- reg_hh_up_raw[rowSums(reg_hh_up_raw, na.rm = TRUE) > 0,
                                   colSums(reg_hh_up_raw, na.rm = TRUE) > 0,
                                   drop = FALSE]

message("Raw regulatory matrix: ",
        nrow(reg_hh_up_raw), " target genes x ",
        ncol(reg_hh_up_raw), " TFs")

# -----------------------------------------------------------------------------
# Sparse TF-target regulatory matrix
# -----------------------------------------------------------------------------

reg_hh_up_sparse <- sparsify_reg_by_tf(
  reg_hh_up_raw,
  q = target_weight_quantile,
  min_targets = min_targets_per_tf
)

message("Sparse regulatory matrix: ",
        nrow(reg_hh_up_sparse), " target genes x ",
        ncol(reg_hh_up_sparse), " TFs")

# -----------------------------------------------------------------------------
# TF-TF co-regulatory similarity
# -----------------------------------------------------------------------------

tf_sim_cos <- cosine_similarity(reg_hh_up_sparse)
tf_edges_cos <- tf_sim_to_edges(tf_sim_cos)

write.table(
  tf_edges_cos,
  table_file("dual_high_all_pairwise_cosine_edges.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("All pairwise TF-TF edges: ", nrow(tf_edges_cos))
message("Top TF-TF similarities:")
print(tf_edges_cos %>% slice_head(n = 20))

# -----------------------------------------------------------------------------
# Node metadata
# -----------------------------------------------------------------------------

reg_strength_df <- tibble(
  TF = colnames(reg_hh_up_sparse),
  reg_strength = colSums(reg_hh_up_sparse, na.rm = TRUE),
  n_strong_targets = colSums(reg_hh_up_sparse > 0, na.rm = TRUE)
)

node_df <- res_sample %>%
  filter(comparison == "dual-high vs dual-low") %>%
  filter(TF %in% colnames(reg_hh_up_sparse)) %>%
  left_join(reg_strength_df, by = "TF") %>%
  mutate(
    reg_strength_plot = log1p(reg_strength),
    rank_diff = rank_desc(neg_log10FDR_global),
    rank_reg = rank_desc(reg_strength),
    label_by_initial_evidence = rank_diff <= top_n_labels | rank_reg <= top_n_labels
  )

# -----------------------------------------------------------------------------
# Sparse network construction
# -----------------------------------------------------------------------------

edges_plot <- make_sparse_edges_from_similarity(
  tf_sim_cos,
  k = k_nn,
  global_q = global_edge_quantile,
  min_similarity = min_edge_similarity
)

write.table(
  edges_plot,
  table_file("dual_high_sparse_network_edges.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Sparse network edges: ", nrow(edges_plot))

vertices <- node_df %>%
  rename(name = TF)

g <- graph_from_data_frame(
  d = edges_plot %>% select(TF1, TF2, similarity),
  vertices = vertices,
  directed = FALSE
)

g <- simplify(
  g,
  remove.multiple = TRUE,
  remove.loops = TRUE,
  edge.attr.comb = list(
    similarity = "max",
    "ignore"
  )
)

E(g)$weight <- E(g)$similarity

# -----------------------------------------------------------------------------
# Network modules and node-level network metrics
# -----------------------------------------------------------------------------

if (vcount(g) >= 2 && ecount(g) >= 1) {
  cl <- cluster_louvain(g, weights = E(g)$weight)
  V(g)$module <- factor(membership(cl)[V(g)$name])
} else {
  V(g)$module <- factor(1)
}

V(g)$network_degree <- degree(g)
V(g)$network_strength <- strength(g, weights = E(g)$weight)

# Add graph-informed labels: label strongest differential/regulatory TFs and hubs.
rank_network_strength <- rank_desc(V(g)$network_strength)
label_node <- V(g)$label_by_initial_evidence | rank_network_strength <= top_n_labels
V(g)$label <- ifelse(label_node, V(g)$name, "")

node_export <- igraph::as_data_frame(g, what = "vertices") %>%
  tibble::as_tibble() %>%
  dplyr::arrange(
    module,
    dplyr::desc(neg_log10FDR_global),
    dplyr::desc(reg_strength)
  )

write.table(
  node_export,
  table_file("dual_high_network_nodes.tsv"),
  sep = "\t",
  quote = FALSE,
  row.names = FALSE
)

message("Network summary:")
message("  Nodes: ", vcount(g))
message("  Edges: ", ecount(g))
message("  Components: ", components(g)$no)
message("  Modules: ", length(unique(V(g)$module)))

# -----------------------------------------------------------------------------
# Plot main network
# -----------------------------------------------------------------------------

subtitle_txt <- paste0(
  "Edges: kNN k=", k_nn,
  " plus global top ", round((1 - global_edge_quantile) * 100), "% similarities; ",
  "node fill: ", "-log10(global FDR) for HH vs LL", "; ",
  "node size: log1p(sum retained TF-target weights)"
)

p_net <- plot_tf_network(
  g,
  layout_name = "fr",
  plot_subtitle = subtitle_txt
)

ggsave(
  fig_file("network_FR_HH.pdf"),
  p_net,
  width = 9,
  height = 8
)
