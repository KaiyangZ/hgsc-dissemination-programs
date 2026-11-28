#!/usr/bin/env Rscript

source("01_tp_derivation/functions/setup.R")

source("01_tp_derivation/functions/ica_consensus.R")

n_workers <- 55L

# k = 24 was selected based on stability  
logZn <- read_required(int_file("logZn-flt-10-10.RDS"))
logZn.z <- scale(t(logZn))
k_star <- 24
out_deep <- deep_icasso_at_k(
  X = logZn.z, k = k_star, d = max(150, k_star),
  n_init = 300, n_workers = n_workers
)
saveRDS(out_deep, int_file("out_deep_k24.RDS"))
