#!/usr/bin/env Rscript
# CellChat inference and direction-specific differential detection versus dual-low.
suppressPackageStartupMessages(library(CellChat))
options(stringsAsFactors = FALSE)
options(future.globals.maxSize = 8 * 1024^3)
source("07_multiome_tme/functions/setup.R")
source("07_multiome_tme/functions/cellchat_analysis.R")

data <- readRDS(int_file("data.RDS"))
meta <- readRDS(int_file("meta.RDS"))
stopifnot(identical(colnames(data), rownames(meta)), !anyNA(meta$celltype))

cellchat <- createCellChat(
  object = data,
  meta = meta,
  group.by = "celltype"
)

CellChatDB <- CellChatDB.human

CellChatDB.use <- subsetDB(CellChatDB)
cellchat@DB <- CellChatDB.use

cellchat <- subsetData(cellchat)
cellchat <- identifyOverExpressedGenes(cellchat)
cellchat <- identifyOverExpressedInteractions(cellchat)
cellchat <- computeCommunProb(cellchat, type = "triMean")
cellchat <- filterCommunication(cellchat, min.cells = 10)

df.net <- subsetCommunication(cellchat)
saveRDS(df.net, file = int_file("df.net.RDS"))

cellchat <- computeCommunProbPathway(cellchat)
cellchat <- aggregateNet(cellchat)

cellchat@idents <- factor(cellchat@idents, levels = CELLTYPE_LEVELS)

# =========================
# Differential LR extraction
# significant in target_states but not in dual-low
# =========================
TME_TYPES <- setdiff(levels(cellchat@idents), CANCER_STATES)

all_up <- compute_lr_sets(
  cellchat = cellchat,
  target_states = c("Mes-ECM-high", "Mechano-EMP-high", "dual-high"),
  tme_types = TME_TYPES
)

mech_up <- compute_lr_sets(
  cellchat = cellchat,
  target_states = c("Mechano-EMP-high", "dual-high"),
  tme_types = TME_TYPES
)

mes_up <- compute_lr_sets(
  cellchat = cellchat,
  target_states = c("Mes-ECM-high", "dual-high"),
  tme_types = TME_TYPES
)

saveRDS(cellchat, file = int_file("cellchat.RDS"))
saveRDS(list(all_up = all_up, mech_up = mech_up, mes_up = mes_up),
        file = int_file("lr_sets.RDS"))
