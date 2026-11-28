#!/usr/bin/env Rscript

source("04_csi/functions/setup.R")
suppressPackageStartupMessages({
    library(dplyr); library(tidyr); library(purrr); library(stringr)
    library(readr); library(tibble); library(stats)
    library(lmtest); library(sandwich); library(DescTools)
    library(betareg); library(MASS)
  })
source("04_csi/functions/csi_models.R")
source("04_csi/functions/program_associations.R")
source("04_csi/functions/csi_workflow.R")

# 2,000 parallel patient bootstrap replicates, 
# 30 workers, and LOMO point estimates without a second bootstrap.
# Use the same parallel route and package environment for exact reproduction.
RNGkind("L'Ecuyer-CMRG"); set.seed(777)

meta <- readRDS(int_file("csi_metadata.RDS"))
OUTDIR <- file.path(output_dir, "int")

# Adn -> Asc
adn2asc_tCSI <- run_csi(meta, source_site="Adn", mode="edge", target_site="Asc", direction="out",
  feat_regex_sim="^C[0-9]+$", sim_method="pearson",
  feat_regex_drivers="^C[0-9]+_", covars=character(0),
  engine="beta", min_n=30,
  csi_prior_mode_pairwise="uniform",
  csi_post_temp=1.8, csi_max_p=180,
  B_boot=2000, seed_boot=42, 
  bootstrap_parallel=TRUE,
  bootstrap_workers=30,
  use_outcome_cache=TRUE,
  run_lomo_for_sig_csi=TRUE,
  B_lomo_boot=0,
  OUTDIR=file.path(OUTDIR,"adn2asc_tCSI_edge"))

# Adn -> Ome
adn2ome_tCSI <- run_csi(meta, source_site="Adn", mode="edge", target_site="Ome", direction="out",
  feat_regex_sim="^C[0-9]+$", sim_method="pearson",
  feat_regex_drivers="^C[0-9]+_", covars=character(0),
  engine="beta", min_n=30,
  csi_prior_mode_pairwise="uniform",
  csi_post_temp=1.8, csi_max_p=180,
  B_boot=2000, seed_boot=42, 
  bootstrap_parallel=TRUE,
  bootstrap_workers=30,
  use_outcome_cache=TRUE,
  run_lomo_for_sig_csi=TRUE,
  B_lomo_boot=0,
  OUTDIR=file.path(OUTDIR,"adn2ome_tCSI_edge"))

# Adn -> Per
adn2per_tCSI <- run_csi(meta, source_site="Adn", mode="edge", target_site="Per", direction="out",
  feat_regex_sim="^C[0-9]+$", sim_method="pearson",
  feat_regex_drivers="^C[0-9]+_", covars=character(0),
  engine="beta", min_n=30,
  csi_prior_mode_pairwise="uniform",
  csi_post_temp=1.8, csi_max_p=180,
  B_boot=2000, seed_boot=42, 
  bootstrap_parallel=TRUE,
  bootstrap_workers=30,
  use_outcome_cache=TRUE,
  run_lomo_for_sig_csi=TRUE,
  B_lomo_boot=0,
  OUTDIR=file.path(OUTDIR,"adn2per_tCSI_edge"))

saveRDS(adn2asc_tCSI, file = file.path(OUTDIR, "adn2asc_tCSI.RDS")  ) 
saveRDS(adn2ome_tCSI, file = file.path(OUTDIR, "adn2ome_tCSI.RDS")  ) 
saveRDS(adn2per_tCSI, file = file.path(OUTDIR, "adn2per_tCSI.RDS")  )
