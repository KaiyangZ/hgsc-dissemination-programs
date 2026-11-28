#!/usr/bin/env Rscript
# Fig. 4c,d and Extended Data Fig. 8: summaries and chord plots.
suppressPackageStartupMessages({
  library(CellChat)
  library(dplyr)
  library(tidyr)
  library(ggplot2)
  library(grid)
})
source("07_multiome_tme/functions/setup.R")
source("07_multiome_tme/functions/cellchat_analysis.R")
source("07_multiome_tme/functions/cellchat_plots.R")

cellchat <- readRDS(int_file("cellchat.RDS"))
lr_sets <- readRDS(int_file("lr_sets.RDS"))
all_up <- lr_sets$all_up
mech_up <- lr_sets$mech_up
mes_up <- lr_sets$mes_up
TME_TYPES <- setdiff(levels(cellchat@idents), CANCER_STATES)

tme.colors <- c(
  "B cell"                      = "red3",
  "Plasma cell"                 = "darkorange2",
  "Conventional dendritic cell" = "gold",
  "Plasmacytoid dendritic cell" = "khaki3",
  "NK cell"                     = "forestgreen",
  "T cell"                      = "chartreuse3",
  "Macrophage (SPP1+)"           = "deepskyblue3",
  "Macrophage (MS4A6A+)"         = "turquoise3",
  "Resident fibroblast"         = "sienna3",
  "CAF"                         = "magenta3",
  "Vascular endothelial cell"   = "royalblue3",
  "Lymphatic endothelial cell"   = "navy",
  "Adipocytes"                  = "tan3",
  "Pericyte"                    = "darkolivegreen3"
)

cnc.colors <- c("dual-low" = "#85c8dd", "Mechano-EMP-high" = "#F096A2", "Mes-ECM-high" = "#d69045", "dual-high" = "#BA98C6")

MAIN_STATES <- c("Mes-ECM-high", "Mechano-EMP-high")

TME_MAIN <- c(
  "CAF",
  "Pericyte",
  "Vascular endothelial cell",
  "Lymphatic endothelial cell",
  "Macrophage (MS4A6A+)",
  "Macrophage (SPP1+)"
)

LR_CATEGORY_LEVELS <- c(
  "Trophic/guidance signaling",
  "Matrix adhesion/remodeling",
  "Mechanosensory SDC4 signaling",
  "Vascular/immunoregulatory coupling"
)

LR_CATEGORY_COLORS <- c(
  "Trophic/guidance signaling" = "grey70",
  "Matrix adhesion/remodeling" = "#08726E",
  "Mechanosensory SDC4 signaling" = "firebrick3",
  "Vascular/immunoregulatory coupling" = "blue3"
)

# Fig. 4c: all TME populations; Fig. 4d: the six selected populations.
lr_sets_chord <- make_combined_lr_df(
  mes_up = mes_up,
  mech_up = mech_up,
  tme_keep = TME_MAIN
)

lr_sets_diff <- make_combined_lr_df(
  mes_up = mes_up,
  mech_up = mech_up,
  tme_keep = TME_TYPES
)

p_lr_directionality_dot <- plot_lr_directionality(
  lr_df = lr_sets_diff,
  cellchat = cellchat,
  tme_order = TME_TYPES,
  stroma_tme = STROMA_CT,
  immune_tme = IMMUNE_CT
)

ggsave(
  fig_file("LR_directionality_dot.pdf"),
  p_lr_directionality_dot,
  width = 5.5,
  height = 4.9,
  useDingbats = FALSE
)

write.csv(
  attr(p_lr_directionality_dot, "summary_df"),
  table_file("LR_directionality_dot.csv"),
  row.names = FALSE
)

p_lr_category_dotplot <- plot_lr_category_count_dotplot(
  lr_sets_chord, file = fig_file("LR_count_dotplot_by_category.pdf")
)

# Extended Data Fig. 8: four groups in each direction.
panel_specs <- list(
  list(
    name = "CAF",
    targets = "CAF",
    compartment = "stroma",
    file_stub = "CAF"
  ),
  list(
    name = "Endothelium",
    targets = c("Vascular endothelial cell", "Lymphatic endothelial cell"),
    compartment = "stroma",
    file_stub = "Endothelium"
  ),
  list(
    name = "Pericyte",
    targets = "Pericyte",
    compartment = "stroma",
    file_stub = "Pericyte"
  ),
  list(
    name = "Macrophage",
    targets = c("Macrophage (SPP1+)", "Macrophage (MS4A6A+)"),
    compartment = "immune",
    file_stub = "Macrophage"
  )
)

for (spec in panel_specs) {
  message("Plotting combined c2t chord: ", spec$name)

  plot_combined_chord(
    cellchat = cellchat,
    targets = spec$targets,
    sources_use = CANCER_STATES,
    targets_use = spec$targets,
    all_up = all_up,
    mech_up = mech_up,
    mes_up = mes_up,
    direction = "c2t",
    compartment = spec$compartment,
    tme.colors = tme.colors,
    cnc.colors = cnc.colors,
    file = fig_file(paste0("LRs_cancer2", spec$file_stub, "_combinedChord.pdf")),
    width = 5.5,
    height = 5.5,
    thresh = 0.05
  )

  message("Plotting combined t2c chord: ", spec$name)

  plot_combined_chord(
    cellchat = cellchat,
    targets = spec$targets,
    sources_use = spec$targets,
    targets_use = CANCER_STATES,
    all_up = all_up,
    mech_up = mech_up,
    mes_up = mes_up,
    direction = "t2c",
    compartment = spec$compartment,
    tme.colors = tme.colors,
    cnc.colors = cnc.colors,
    file = fig_file(paste0("LRs_", spec$file_stub, "2cancer_combinedChord.pdf")),
    width = 5.5,
    height = 5.5,
    thresh = 0.05
  )
}
