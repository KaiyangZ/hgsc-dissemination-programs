#!/usr/bin/env Rscript
# CCN1/CCN2 coverage and TEAD peak highlights; Fig. 3g.

source("06_multiome_cancer/functions/setup.R")
suppressPackageStartupMessages({
  library(Seurat)
  library(Signac)
  library(GenomicRanges)
  library(IRanges)
  library(plyr)
  library(ggplot2)
  library(patchwork)
})

harmonized <- readRDS(int_file("harmonized.RDS"))
harmonized@meta.data <- normalize_cancer_metadata(harmonized@meta.data)
DefaultAssay(harmonized) <- "ATAC"
links <- readRDS(int_file("links.RDS"))
gene.coords <- readRDS(int_file("gene.coords.RDS"))

peaks2granges <- function(gr, gene_coords, gene_name, distance = 50000) {

  peak_split <- do.call(rbind, strsplit(gr$peak, "-", fixed = TRUE))

  peak_gr <- GRanges(
    seqnames = peak_split[, 1],
    ranges = IRanges(
      start = as.integer(peak_split[, 2]),
      end   = as.integer(peak_split[, 3])
    ),
    strand = strand(gr),
    mcols(gr)
  )

  peak2TSS <- Signac:::DistanceToTSS(
    peaks    = peak_gr,
    genes    = gene_coords,
    distance = distance
  )

  peak_gr <- peak_gr[as.logical(peak2TSS[, gene_name]), ]

  return(peak_gr)
}

# differential accessible peaks
# dual-high VS dual-low
da_peak.1 <- FindMarkers(
  object = harmonized,
  ident.1 = "dual-high",
  ident.2 = "dual-low",
  only.pos = FALSE,
  min.pct = 0.0,
  group.by = "cancer_state"
)

closest_genes_da_peak.1 <- ClosestFeature(harmonized, regions = rownames(da_peak.1))

closest_genes_da_peak.1 <- cbind(da_peak.1, closest_genes_da_peak.1)

saveRDS(closest_genes_da_peak.1, file = int_file("closest_genes_da_peak.1.RDS"))

# Mechano-EMP-high VS dual-low
da_peak.2 <- FindMarkers(
  object = harmonized,
  ident.1 = "Mechano-EMP-high",
  ident.2 = "dual-low",
  only.pos = FALSE,
  min.pct = 0.0,
  group.by = "cancer_state"
)

closest_genes_da_peak.2 <- ClosestFeature(harmonized, regions = rownames(da_peak.2))

closest_genes_da_peak.2 <- cbind(da_peak.2, closest_genes_da_peak.2)

saveRDS(closest_genes_da_peak.2, file = int_file("closest_genes_da_peak.2.RDS"))

# Mes-ECM-high VS dual-low
da_peak.3 <- FindMarkers(
  object = harmonized,
  ident.1 = "Mes-ECM-high",
  ident.2 = "dual-low",
  only.pos = FALSE,
  min.pct = 0.0,
  group.by = "cancer_state"
)

closest_genes_da_peak.3 <- ClosestFeature(harmonized, regions = rownames(da_peak.3))

closest_genes_da_peak.3 <- cbind(da_peak.3, closest_genes_da_peak.3)

saveRDS(closest_genes_da_peak.3, file = int_file("closest_genes_da_peak.3.RDS"))

closest_genes_da_peak.1.flt <- subset( closest_genes_da_peak.1, p_val_adj < 0.01 & gene_biotype == "protein_coding" & avg_log2FC > 0.25 )
closest_genes_da_peak.2.flt <- subset( closest_genes_da_peak.2, p_val_adj < 0.01 & gene_biotype == "protein_coding" & avg_log2FC > 0.25 )
closest_genes_da_peak.3.flt <- subset( closest_genes_da_peak.3, p_val_adj < 0.01 & gene_biotype == "protein_coding" & avg_log2FC > 0.25 )

# find which peaks contains the TEAD motifs
motifs.tead <- ConvertMotifID(harmonized, name = c("TEAD1", "TEAD2", "TEAD3", "TEAD4") )

# find which promoter peaks contain the motif
# up
peaks.tead.up <- GetMotifData(object = harmonized)[unique(c( rownames(closest_genes_da_peak.1.flt), rownames(closest_genes_da_peak.2.flt), rownames(closest_genes_da_peak.3.flt) ) ), motifs.tead]

peaks.tead.up <- peaks.tead.up[rowSums(peaks.tead.up) > 0, ]

peaks.tead.up.flt.1 <- closest_genes_da_peak.1[which(rownames(closest_genes_da_peak.1) %in% rownames(peaks.tead.up) ) ,]
peaks.tead.up.flt.2 <- closest_genes_da_peak.2[which(rownames(closest_genes_da_peak.2) %in% rownames(peaks.tead.up) ) ,]
peaks.tead.up.flt.3 <- closest_genes_da_peak.3[which(rownames(closest_genes_da_peak.3) %in% rownames(peaks.tead.up) ) ,]


harmonized$cancer_state <- factor(harmonized$cancer_state, levels = plot_state_levels)

gp.colors <- c(
  "dual-low"       = "#85c8dd",
  "Mechano-EMP-high"  = "#F096A2",
  "Mes-ECM-high"   = "#d69045",
  "dual-high"      = "#BA98C6"
)

# CCN1
ccn1_tead_gr <- subset(links, gene == "CCN1" & peak %in% unique( c( peaks.tead.up.flt.1$query_region, peaks.tead.up.flt.2$query_region, peaks.tead.up.flt.3$query_region)) )

ccn1_tead_peak_gr <- peaks2granges(ccn1_tead_gr, gene_coords = gene.coords, gene_name = "CCN1", distance = 50000)

pdf(fig_file("CoveragePlot_C04pos_C15pos_CCN1.pdf"), width = 5.2, height = 3.5)
print(CoveragePlot(
  object = harmonized,
  region = "CCN1",
  features = "CCN1",
  expression.assay = "RNA",
  group.by = "cancer_state",
  extend.upstream = 2000,
  extend.downstream = 35000,
  region.highlight = ccn1_tead_peak_gr,
  links = TRUE
) & scale_fill_manual(values = gp.colors))
dev.off()

# CCN2
ccn2_tead_gr <- subset(links, gene == "CCN2" & peak %in% unique( c( peaks.tead.up.flt.1$query_region, peaks.tead.up.flt.2$query_region, peaks.tead.up.flt.3$query_region)))

ccn2_tead_peak_gr <- peaks2granges(ccn2_tead_gr, gene_coords = gene.coords, gene_name = "CCN2", distance = 50000)

pdf(fig_file("CoveragePlot_C04pos_C15pos_CCN2.pdf"), width = 5.2, height = 3.5)
print(CoveragePlot(
  object = harmonized,
  region = "CCN2",
  features = "CCN2",
  expression.assay = "RNA",
  group.by = "cancer_state",
  extend.upstream = 2000,
  extend.downstream = 35000,
  region.highlight = ccn2_tead_peak_gr,
  links = TRUE
) & scale_fill_manual(values = gp.colors))
dev.off()
