#!/usr/bin/env Rscript

source("01_tp_derivation/functions/setup.R")

# load bulk data
library(dplyr)

meta <- read_input(cfg$inputs$metadata)

# load data
source("01_tp_derivation/functions/prism_normalization.R")

root <- cfg$inputs$prism_root
for (f in c("G.tsv.gz", "Z.tsv.gz", "W.tsv.gz")) require_input(file.path(root, "out", f))

G <- as.matrix(read.table(file.path(root, 'out/G.tsv.gz'), sep = '\t', header = T, row.names = 1L))
Z <- as.matrix(read.table(file.path(root, 'out/Z.tsv.gz'), sep = '\t', header = T, row.names = 1L ))
W <- read.table(file.path(root, 'out/W.tsv.gz'), sep = '\t', header = T, row.names = 1L)

Zn <- rsm.normalize.Z(Z, G, W)

Zn = Zn[, paste0(meta$Sample_name_unique, ".EOC") ]
colnames(Zn) <- gsub("\\.EOC", "", colnames(Zn))

geneInfo <- read_gene_info()

rownames(Zn) <- geneInfo$uniqName[match(rownames(Zn), geneInfo$geneID) ]

saveRDS(Zn, file = int_file("Zn_EOC.RDS"))

Z = Z[, paste0(meta$Sample_name_unique, ".EOC") ]
colnames(Z) <- gsub("\\.EOC", "", colnames(Z))

rownames(Z) <- geneInfo$uniqName[match(rownames(Z), geneInfo$geneID) ]

rm( W, G)

# get hvgs
library(scran)
library(ggplot2)

logZn <- log1p(Zn)

logZn <- logZn[which(rownames(logZn) %in% geneInfo$uniqName[which(geneInfo$geneType == "protein_coding")] & rowSums(Z >= 10) >= 10), ]

saveRDS(logZn, file = int_file("logZn-prot-10-10.RDS"))

rm(Zn, Z)

dec <- modelGeneVar(logZn)

dec$hvg <- (dec$p.value < 0.2) & (dec$bio > 0)
# ORA uses all eligible protein-coding genes, before HVG selection.
saveRDS(dec, int_file("modelGeneVar.RDS"))

pdf(fig_file("modelGeneVar.pdf"))
print(
ggplot(dec, aes(x = mean, y = total)) +
  geom_point(data = subset(dec,  hvg), alpha = 0.9,  size = 0.5, color = "red") +
  geom_point(data = subset(dec, !hvg), alpha = 0.35, size = 0.5, color = "black") +
  stat_function(fun = S4Vectors::metadata(dec)$trend, linewidth = 0.5, color = "blue") +
  labs(
    x = "Mean log-expression",
    y = "Variance",
    title = sprintf("HVGs by residual variance: p-value < %.2g  |  n=%d", 0.2, sum(dec$hvg))
  ) +
  theme_bw()
)
dev.off()

hvgs <- rownames(dec)[which(dec$hvg)]

logZn <- logZn[which(rownames(logZn) %in% hvgs), ]

saveRDS(logZn, file = int_file("logZn-flt-10-10.RDS"))


