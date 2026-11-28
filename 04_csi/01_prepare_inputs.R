#!/usr/bin/env Rscript

source("04_csi/functions/setup.R")
suppressPackageStartupMessages(library(dplyr))

meta <- readRDS(cfg$inputs$metadata)
S_comp <- readRDS(tp_file("sample_component_scores.RDS"))
batch_R2 <- readRDS(tp_file("comp_res_pooled.RDS"))
S_gm <- readRDS(tp_file("sample_gm_scores.RDS"))
check_csi_inputs(meta, S_comp, S_gm)
stopifnot(all(c("feature_id", "R2_batch", "p_batch") %in% names(batch_R2)))

# Input preparation 
comp_batchy <- batch_R2$feature_id[which(batch_R2$R2_batch > 0.2 & batch_R2$p_batch < 0.01)]
comp_batchy <- paste0("C", sprintf("%02d", as.integer(gsub("Comp_", "", comp_batchy))))
S_comp <- S_comp[, setdiff(colnames(S_comp), comp_batchy), drop = FALSE]

meta <- meta %>%
  bind_cols(., S_comp, S_gm) %>%
  rename(sample_id = Ovcabase_name, site = tissueSite, patient = Patient) %>%
  filter(treatmentPhase == "p")


meta <- meta %>% mutate(site = factor(site)) %>% arrange(patient, site)
stopifnot(all(c("Adn", "Ome", "Per", "Asc") %in% levels(meta$site)))
saveRDS(meta, int_file("csi_metadata.RDS"))
