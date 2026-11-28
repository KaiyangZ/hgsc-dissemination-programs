#!/usr/bin/env Rscript
# Fig. 2g–i: CSI associations for omentum, peritoneum and ascites.

source("04_csi/functions/setup.R")
suppressPackageStartupMessages({ library(dplyr); library(ggplot2) })

adn2asc_tCSI <- readRDS(int_file("adn2asc_tCSI.RDS"))
adn2ome_tCSI <- readRDS(int_file("adn2ome_tCSI.RDS"))
adn2per_tCSI <- readRDS(int_file("adn2per_tCSI.RDS"))

objs <- list(adn2asc = adn2asc_tCSI, adn2ome = adn2ome_tCSI, adn2per = adn2per_tCSI) 

# collect driver res from objects 
driver_stats <- list()

for (o in names(objs) ){
  drivers_o <- objs[[o]]$drivers
  drivers_o$edge <- o

  driver_stats[[o]] <- drivers_o
}

driver_stats <- do.call("rbind", driver_stats)

saveRDS(driver_stats, file = int_file("driver_stats.RDS") )

# Attach program annotations  
program_annotations <- read.delim(
  file.path(cfg$annotations_dir, "tp_program_annotations.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot(!anyDuplicated(program_annotations$program_id))
mod_annot_df <- data.frame(
  mod_id = program_annotations$program_id,
  mod_name = program_annotations$program_name,
  mb = program_annotations$block
)
stopifnot(!anyNA(match(driver_stats$feature, mod_annot_df$mod_id)))
mb.colors <- with(program_annotations,
  setNames(block_color[!duplicated(block)], block[!duplicated(block)]))

driver_stats$module <- mod_annot_df$mod_name[match(driver_stats$feature, mod_annot_df$mod_id) ]
driver_stats$mb <- mod_annot_df$mb[match(driver_stats$feature, mod_annot_df$mod_id) ]

write.table(driver_stats, table_file("program_csi_associations.tsv"),
  sep = "\t", quote = FALSE, row.names = FALSE)

# focus on adn -> .. 
# adn -> ome & adn -> per & adn -> asc
driver_stats.src_adn <- driver_stats %>%
  filter(edge %in% c("adn2ome", "adn2per", "adn2asc") )  %>%
  mutate(edge = factor(edge, levels = c("adn2ome", "adn2per", "adn2asc") )
  )

pdf(fig_file("drivers_volcano_src_adn.pdf"), width = 11, height = 3)
p <- ggplot(driver_stats.src_adn, aes(x = effect_logit, y = -log10(FDR), fill = mb)) +
  geom_hline(yintercept = -log10(0.01), linetype = 2, linewidth = 0.4) +
  geom_vline(xintercept = 0, linetype = 3, linewidth = 0.3) +
  geom_point(alpha = 0.7, size = 3, shape = 21, stroke = 0.2) +
  ggrepel::geom_text_repel(
    data = ~ dplyr::filter(.x, FDR < 0.01 & effect_logit < 0), # only label the drivers with FDR < 0.01
    aes(label = module),
    color = "black",
    size = 3,
    nudge_x = -0.5, # shift left 
    nudge_y = 0.3,
    hjust = 1, # right-align label text 
    direction = "y",
    max.overlaps = Inf
  ) +
  ggrepel::geom_text_repel(
    data = ~ dplyr::filter(.x, FDR < 0.01 & effect_logit > 0), # only label the drivers with FDR < 0.01
    aes(label = module),
    color = "black",
    size = 3,
    nudge_x = 0.5, # shift right 
    nudge_y = 0.3,
    hjust = 0, # right-align label text 
    direction = "y",
    max.overlaps = Inf
  ) +
  facet_wrap(~edge, nrow = 1, axes = "all_y" ) +  #, scales = "free_y") + 
  labs(x = "Effect size (logit scale)", y = "-log10(FDR)") +
  scale_fill_manual(
    name   = "TP block",
    values = mb.colors
  ) +
  theme_classic(base_size = 11) +
  theme(
    axis.title.x = element_text(size = 12),
    axis.title.y = element_text(size = 12),
    axis.text.x  = element_text(size = 10),
    axis.text.y  = element_text(size = 10),
    strip.text   = element_text(size = 12)
  )
print(p)
dev.off()
