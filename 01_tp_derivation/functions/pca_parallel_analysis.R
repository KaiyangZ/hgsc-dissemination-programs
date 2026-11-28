#!/usr/bin/env Rscript 

# Parallel parallel-analysis for PCA
# Requires: irlba, matrixStats, and either parallel (mclapply) or future.apply

library(irlba)
library(matrixStats)
library(future.apply)

pca_parallel_k_par <- function(X, B=200, q=0.95, center=TRUE, scale.=TRUE,
                               j_max=NULL, n_workers=parallel::detectCores(logical=FALSE),
                               backend="multicore", seed=1L) {
  stopifnot(is.matrix(X))
  n <- nrow(X); p <- ncol(X)
  if (is.null(j_max)) j_max <- min(n - 1L, 100L)
  j_max <- max(1L, min(j_max, n - 1L, p))

  Z <- scale(X, center = center, scale = scale.)
  
  old_kind <- RNGkind()
  RNGkind("L'Ecuyer-CMRG")
  set.seed(seed)

  sv_obs <- irlba::irlba(Z, nv = j_max, nu = 0, tol = 1e-5, maxit = 1000)$d
  lam_obs <- (sv_obs^2) / (n - 1)

  perm_worker <- function(i) {
    Zb <- Z
    for (j in seq_len(p)) Zb[, j] <- Zb[sample.int(n), j]
    sv <- irlba::irlba(Zb, nv = j_max, nu = 0, tol = 1e-5, maxit = 1000)$d
    (sv^2) / (n - 1)
  }

  future::plan(future::multicore, workers = n_workers)

  lam_perm_list <- future.apply::future_lapply(seq_len(B), perm_worker, future.seed = seed)
  future::plan(future::sequential)
  RNGkind(old_kind[1], old_kind[2], old_kind[3])  # restore

  lam_perm <- do.call(cbind, lam_perm_list)
  thr <- matrixStats::rowQuantiles(lam_perm, probs = q, na.rm = TRUE)
  k_max <- sum(lam_obs > thr)

  list(k_max = k_max, lam_obs = lam_obs, thr = as.numeric(thr), j_max = j_max, B = B, q = q)
}


