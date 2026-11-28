#!/usr/bin/env Rscript
# Cancer states, Fig. 3a UMAP/density plots, RNA markers and link annotations.

source("06_multiome_cancer/functions/setup.R")

library(Seurat)
library(Signac)
library(JASPAR2020)
library(TFBSTools)
library(motifmatchr)
library(BSgenome.Hsapiens.UCSC.hg38)

library(plyr)
library(dplyr)
library(tidyr)
library(ggplot2)
library(patchwork)
library(ggrepel)
library(cowplot)
library(harmony)
library(ggrastr)
library(ggpubr)
library(RColorBrewer)

multiOme <- readRDS(cfg$multiome$object)

# only take cancer cells
cancer_meta_1 = subset(multiOme@meta.data, celltype == "Cancer" & treatment_phase == "p" & (!cnv_leiden %in% c(0, 6, 7) ) )

# also take stroma cells that have CNV profiles clustered with cancer cells
cancer_meta_2 = subset(multiOme@meta.data, celltype %in% c("Endothelial", "Stromal") & treatment_phase == "p" & (!cnv_leiden %in% c(0, 6, 7) ) )

cancer <- subset(multiOme, cells = c( rownames(cancer_meta_1), rownames(cancer_meta_2) ) )

DefaultAssay(cancer) <- "RNA"

cancer <- cancer %>%
    NormalizeData(verbose = FALSE)

VariableFeatures(cancer) <- split(row.names(cancer@meta.data), cancer@meta.data$patient_id) %>% lapply(function(cells_use) {
    cancer[,cells_use] %>%
        FindVariableFeatures(selection.method = "vst", nfeatures = 2000) %>%
        VariableFeatures()
}) %>% unlist %>% unique

cancer <- cancer %>%
    ScaleData(verbose = FALSE, vars.to.regress = "pct_counts_mt_RNA") %>%
    RunPCA(features = VariableFeatures(cancer), npcs = 100, verbose = FALSE)

# harmonize patients
# rna
set.seed(123)
harmonized <- RunHarmony(cancer,
                     assay.use = "RNA",
                     reduction = "pca",
                     group.by.vars = c("patient_id"),
                     reduction.save = "harmony_rna")

harmonized <- RunUMAP(harmonized, reduction = 'harmony_rna', dims = 1:50, reduction.name = "umap.harmony.rna", reduction.key = "rnaUMAP_harmonized_")

rm(cancer, multiOme)

# Score cells for transcriptional programs
library(UCell)

mods_pn_ls <- readRDS(cfg$multiome_cancer$program_genes)

DefaultAssay(harmonized) <- "RNA"
harmonized <- AddModuleScore_UCell(harmonized, features = mods_pn_ls)


# find threshold to define Mechano-EMP status
source("06_multiome_cancer/functions/find_knee.R")

pdf(fig_file("hist_C15pos_Ucell_knee.pdf"))
thr_c15pos <- find_knee(harmonized@meta.data$C15_pos_UCell,
                decreasing  = TRUE,
                plot        = TRUE,
                min_n       = 20,
                smooth_dist = TRUE,
                smooth_k    = 5,
                trim_prop   = 0.05)

dev.off()

harmonized@meta.data$C15_status <- ifelse(harmonized@meta.data$C15_pos_UCell > thr_c15pos$threshold, "high", "low" )

pdf(fig_file("UMAPs_c15pos-UCell-q99-o.pdf"), height = 5, width = 5.5)
FeaturePlot(object = harmonized,
        features = "C15_pos_UCell",
        reduction = 'umap.harmony.rna',
        pt.size = 0.001,
        order = T,
        min.cutoff = 'q1',
        max.cutoff = 'q99',
        raster = F
        ) &
        scale_color_gradientn(colours=rev(rainbow(5)))
dev.off()

# find threshold to define Mes-ECM status
pdf(fig_file("hist_C04pos_Ucell_knee.pdf"))
thr_c04pos <- find_knee(harmonized@meta.data$C04_pos_UCell,
                decreasing  = TRUE,
                plot        = TRUE,
                min_n       = 20,
                smooth_dist = TRUE,
                smooth_k    = 5,
                trim_prop   = 0.05)

dev.off()

harmonized@meta.data$C04_status <- ifelse(harmonized@meta.data$C04_pos_UCell > thr_c04pos$threshold, "high", "low" )

# project C04_pos to UMAP
pdf(fig_file("UMAPs_c04pos-UCell-q99-o.pdf"), height = 5, width = 5.5)
FeaturePlot(object = harmonized,
        features = "C04_pos_UCell",
        reduction = 'umap.harmony.rna',
        pt.size = 0.001,
        order = T,
        min.cutoff = 'q1',
        max.cutoff = 'q99',
        raster = F
        ) &
        scale_color_gradientn(colours=rev(rainbow(5)))
dev.off()

# C04_pos/C04A is Mes-ECM; C15_pos/C15A is Mechano-EMP.
harmonized$cancer_state <- factor(
  dplyr::case_when(
    harmonized$C04_status == "low" & harmonized$C15_status == "low" ~ "dual-low",
    harmonized$C04_status == "low" & harmonized$C15_status == "high" ~ "Mechano-EMP-high",
    harmonized$C04_status == "high" & harmonized$C15_status == "low" ~ "Mes-ECM-high",
    harmonized$C04_status == "high" & harmonized$C15_status == "high" ~ "dual-high",
    TRUE ~ NA_character_
  ),
  levels = cancer_state_levels
)
# Remove a stale combined-state column if inherited from the input object.
harmonized@meta.data[["C04_C15_status"]] <- NULL

saveRDS(harmonized, file = int_file("harmonized.RDS"))
# Export full final metadata; derive cell IDs from row names when absent.
# The plotting-only metadata must not overwrite this downstream input.
cancer_metadata <- harmonized@meta.data
if (!"cell" %in% colnames(cancer_metadata)) {
  cancer_metadata$cell <- rownames(cancer_metadata)
} else {
  stopifnot(identical(as.character(cancer_metadata$cell), rownames(cancer_metadata)))
}
saveRDS(cancer_metadata, file = int_file("metaInfo.RDS"))
saveRDS(list(C04_pos = thr_c04pos, C15_pos = thr_c15pos), file = int_file("state_thresholds.RDS"))
write.table(as.data.frame(table(harmonized$cancer_state)),
            table_file("state_cell_counts.tsv"), sep = "\t", quote = FALSE, row.names = FALSE)

# call RNA markers
# dual-high VS dual-low
markers_rna.1 <- FindMarkers(object = harmonized,
           ident.1 = rownames(harmonized@meta.data)[which(harmonized@meta.data$cancer_state == "dual-high")],
           ident.2 = rownames(harmonized@meta.data)[which(harmonized@meta.data$cancer_state == "dual-low")],
           slot = 'data',
           assay = 'RNA')

saveRDS(markers_rna.1, file = int_file("markers_rna.1.RDS"))

# Mechano-EMP-high VS dual-low
markers_rna.2 <- FindMarkers(object = harmonized,
           ident.1 = rownames(harmonized@meta.data)[which(harmonized@meta.data$cancer_state == "Mechano-EMP-high")],
           ident.2 = rownames(harmonized@meta.data)[which(harmonized@meta.data$cancer_state == "dual-low")],
           slot = 'data',
           assay = 'RNA')

saveRDS(markers_rna.2, file = int_file("markers_rna.2.RDS"))

# Mes-ECM-high VS dual-low
markers_rna.3 <- FindMarkers(object = harmonized,
           ident.1 = rownames(harmonized@meta.data)[which(harmonized@meta.data$cancer_state == "Mes-ECM-high")],
           ident.2 = rownames(harmonized@meta.data)[which(harmonized@meta.data$cancer_state == "dual-low")],
           slot = 'data',
           assay = 'RNA')

saveRDS(markers_rna.3, file = int_file("markers_rna.3.RDS"))

## make coverage plot for CCN1/2, highlighting TEAD motifs
DefaultAssay(harmonized) <- "ATAC"

links <- Links(harmonized)

saveRDS(links, file = int_file("links.RDS"))

annot <- Annotation(object = harmonized[["ATAC"]])
gene.coords <- Signac:::CollapseToLongestTranscript( ranges = annot )
gene.coords <- gene.coords[gene.coords$gene_name %in% rownames(harmonized@assays$RNA$data)]

saveRDS(gene.coords, file = int_file("gene.coords.RDS"))


# Fig. 3a: joint score density (from plot.R).
harmonized <- readRDS(int_file("harmonized.RDS")) # cancer

meta <- harmonized@meta.data
meta <- meta[, !grepl("_ols$", colnames(meta) ) ]

# Avoid a duplicate column if upstream metadata already carries cell IDs.
if ("cell" %in% colnames(meta)) {
  stopifnot(identical(as.character(meta$cell), rownames(meta)))
  meta$cell <- NULL
}
meta <- meta%>%
  as.data.frame() %>%
  tibble::rownames_to_column("cell") %>%
  dplyr::select(cell, patient_id, tissue, cancer_state, C15_pos_UCell, C04_pos_UCell)

# load knee-detected cutoffs
cutoffs <- readRDS(int_file("state_thresholds.RDS"))
cut_C04 <- cutoffs$C04_pos
cut_C15 <- cutoffs$C15_pos

cut_C04 <- cut_C04$threshold
cut_C15 <- cut_C15$threshold

# Two-dimensional density
xlim_use <- range(meta$C04_pos_UCell, na.rm = TRUE)
ylim_use <- range(meta$C15_pos_UCell, na.rm = TRUE)

# power transform 
pow025 <- scales::trans_new(
  name = "pow025",
  transform = function(x) x^0.25,
  inverse   = function(x) x^(1/0.25)
)

pal <- rev(rainbow(10, end = 4/6))

p_center <- ggplot(meta, aes(C04_pos_UCell, C15_pos_UCell)) +
  stat_density_2d(
    aes(fill = after_stat(density)),
    geom = "raster",
    contour = FALSE,
    n = 200
  ) +
  scale_fill_gradientn(
    colors = pal,
    trans  = pow025,
    name   = "Density"
  ) +
  geom_vline(xintercept = cut_C04, linetype = 2, linewidth = 0.4) +
  geom_hline(yintercept = cut_C15, linetype = 2, linewidth = 0.4) +
  coord_cartesian(xlim = xlim_use, ylim = ylim_use, expand = FALSE) +
  labs(x = "Mes-ECM score", y = "Mechano-EMP score") +
  theme_classic() +
  theme(
    panel.border = element_rect(colour = "black", fill = NA),
    legend.position = "bottom"
  )

pdf(fig_file("c15_c04_score_density_2d.pdf"), width = 4, height = 4.2)
p_center
dev.off()
