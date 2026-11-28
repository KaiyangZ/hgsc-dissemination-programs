#!/usr/bin/env Rscript

# ============================================================
# ICA k-selection with Icasso (PCA-reduced inputs)
# ============================================================

# ---- RNG: set once ----
set.seed(123)
RNGkind("L'Ecuyer-CMRG")   

# ---- Libraries ----
library(fastICA)
library(future)
library(future.apply)
library(irlba)
library(withr)            

# ================
# PCA reduction 
# ================
# Returns PCA scores (samples x d) and rotation (genes x d).
compute_pca_reduction <- function(X, d, seed = NULL) {
  n <- nrow(X); p <- ncol(X)
  d <- max(2L, min(as.integer(d), n - 1L, p))
  prfun <- function() irlba::prcomp_irlba(X, n = d, center = FALSE, scale. = FALSE)

  pr <- if (is.null(seed)) prfun() else withr::with_seed(seed, prfun())
  list(scores = pr$x, rotation = pr$rotation, d = d, sdev = pr$sdev)
}

# =========================
# Run ICA on PCA scores and map back to gene loadings
# =========================
# Returns A_genes: (genes x k)
run_fastica_from_scores <- function(Tsc, V, k, fun="logcosh", alg.typ="deflation",
                                    maxit=1000, tol=1e-4) {
  fit <- fastICA(Tsc, n.comp = k, fun = fun, alg.typ = alg.typ, maxit = maxit, tol = tol)
  A_d <- fit$A
  # Ensure A_d is d x k
  if (nrow(A_d) != ncol(V) && ncol(A_d) == ncol(V)) A_d <- t(A_d)
  if (nrow(A_d) != ncol(V)) {
    stop(sprintf("Unexpected ICA A dims: %dx%d; expected d=%d rows",
                 nrow(A_d), ncol(A_d), ncol(V)))
  }
  V %*% A_d
}

ica_runs_parallel_scores <- function(Tsc, V, k, n_init, fun="logcosh", alg.typ="deflation",
                                     maxit=1000, tol=1e-4, seed=1L) {
  future_lapply(
    seq_len(n_init),
    function(i) run_fastica_from_scores(Tsc, V, k, fun=fun, alg.typ=alg.typ,
                                        maxit=maxit, tol=tol),
    # Use a deterministic stream per element; seed can be any integer
    future.seed = as.numeric(seed)
  )
}

# =========================
# Icasso: exact metric d = 1 - |cor| 
# =========================
.icasso_cluster_corr_kmedoids <- function(
  A_list,
  gene_subsample = NULL,   # integer indices; or single number = count; or (0,1)=fraction
  max_iter = 50,
  init = c("kpp","random"),
  verbose = FALSE,
  seed = NULL
){
  init <- match.arg(init)
  k  <- ncol(A_list[[1]])
  pF <- nrow(A_list[[1]])
  B  <- length(A_list)
  m  <- k * B

  # Normalize/construct gene_subsample deterministically
  norm_gene_subsample <- function(gs, pF, default_n = 2000L, seed = NULL) {
    if (is.null(gs)) return(seq_len(pF))
    # If user passes integer indices, use as-is after sanitizing
    if (length(gs) > 1L) {
      idx <- sort(unique(as.integer(gs))); idx <- idx[idx >= 1L & idx <= pF]
      return(if (length(idx) >= 2L) idx else seq_len(pF))
    }
    # If a single number: count or fraction
    pick_fun <- function() {
      if (gs > 0 && gs < 1) {
        n <- max(2L, floor(gs * pF))
        sample.int(pF, n)
      } else {
        n <- max(2L, min(as.integer(gs), pF))
        sample.int(pF, n)
      }
    }
    if (is.null(seed)) pick_fun() else withr::with_seed(seed, pick_fun())
  }

  idxG <- norm_gene_subsample(gene_subsample, pF, seed = seed)
  p <- length(idxG); if (p < 2L) stop("gene_subsample must contain at least 2 genes.")

  # Stack components (subsampled genes) as columns: p x m
  M_sub <- do.call(cbind, lapply(A_list, function(A) A[idxG, , drop = FALSE]))

  # Z-score columns; cor(x,y) = (Zx^T Zy)/(p-1)
  Z <- scale(M_sub, center = TRUE, scale = TRUE)
  sds <- attr(Z, "scaled:scale")
  if (any(!is.finite(sds) | sds == 0)) {
    bad <- which(!is.finite(sds) | sds == 0)
    Z[, bad] <- 0
  }
  attr(Z, "scaled:center") <- NULL
  attr(Z, "scaled:scale")  <- NULL

  # bookkeeping map column j -> (run, comp)
  bookkeeping <- data.frame(
    run_id  = rep(seq_len(B), each = k),
    comp_id = rep(seq_len(k),  times = B)
  )

  # distances to medoids (m x k) in one BLAS call
  dist_to_medoids <- function(medoids) {
    S <- abs(t(crossprod(Z[, medoids, drop = FALSE], Z))) / (p - 1)  # m x k
    1 - S
  }

  # init medoids (k-medoids++) deterministically from 'seed'
  choose_init <- function() {
    if (init == "random") {
      sample.int(m, k)
    } else {
      medoids <- integer(k)
      medoids[1] <- sample.int(m, 1)
      dmin <- dist_to_medoids(medoids[1])[, 1]
      for (j in 2:k) {
        probs <- (dmin^2) / sum(dmin^2)
        cand  <- sample.int(m, 1, prob = probs)
        medoids[j] <- cand
        Dj <- dist_to_medoids(medoids[j])[, 1]
        dmin <- pmin(dmin, Dj)
      }
      medoids
    }
  }
  medoids <- if (is.null(seed)) choose_init() else withr::with_seed(seed, choose_init())

  # Lloyd-style k-medoids in exact metric
  labels <- integer(m)
  for (iter in seq_len(max_iter)) {
    Dmk <- dist_to_medoids(medoids)
    new_labels <- max.col(-Dmk, ties.method = "first")
    changed <- sum(new_labels != labels)
    labels  <- new_labels

    medoids_new <- medoids
    for (c in seq_len(k)) {
      idx <- which(labels == c)
      if (length(idx) <= 1) next
      Zc <- Z[, idx, drop = FALSE]
      Sc <- abs(crossprod(Zc)) / (p - 1)   # n_c x n_c
      tot_diss <- colSums(1 - Sc)
      medoids_new[c] <- idx[which.min(tot_diss)]
    }
    if (verbose) message(sprintf("iter %d: reassigned %d, medoid moves %d",
                                 iter, changed, sum(medoids_new != medoids)))
    if (all(medoids_new == medoids)) break
    medoids <- medoids_new
  }

  # Cluster stability (mean off-diagonal |cor| within cluster)
  cluster_stability <- numeric(k)
  for (c in seq_len(k)) {
    idx <- which(labels == c)
    if (length(idx) <= 1) {
      cluster_stability[c] <- NA_real_
    } else {
      Zc <- Z[, idx, drop = FALSE]
      Sc <- abs(crossprod(Zc)) / (p - 1)
      cluster_stability[c] <- mean(Sc[upper.tri(Sc)], na.rm = TRUE)
    }
  }
  # Silhouette per item in the same metric (cluster-wise blocks only)
  sil <- rep(NA_real_, m)
  idx_list <- lapply(seq_len(k), function(c) which(labels == c))
  for (c in seq_len(k)) {
    idx_c <- idx_list[[c]]; n_c <- length(idx_c)
    if (n_c == 0) next
    Zc <- Z[, idx_c, drop = FALSE]
    Sc <- abs(crossprod(Zc)) / (p - 1); diag(Sc) <- NA_real_
    a_i <- rowMeans(1 - Sc, na.rm = TRUE)
    b_i <- rep(Inf, n_c)
    for (d in seq_len(k)) if (d != c) {
      idx_d <- idx_list[[d]]; if (length(idx_d) == 0) next
      Zd <- Z[, idx_d, drop = FALSE]
      Scd <- abs(crossprod(Zc, Zd)) / (p - 1)
      b_i <- pmin(b_i, rowMeans(1 - Scd))
    }
    sil[idx_c] <- (b_i - a_i) / pmax(a_i, b_i)
  }

  # Consensus loadings in FULL gene space: align to medoid sign, then average
  A_cons <- matrix(NA_real_, nrow = pF, ncol = k)
  for (c in seq_len(k)) {
    idx <- which(labels == c)
    if (length(idx) == 0) next
    j_med <- medoids[c]
    r_med <- bookkeeping$run_id[j_med]; c_med <- bookkeeping$comp_id[j_med]
    v_med <- A_list[[r_med]][, c_med]
    acc <- 0
    for (j in idx) {
      rj <- bookkeeping$run_id[j]; cj <- bookkeeping$comp_id[j]
      vj <- A_list[[rj]][, cj]
      sgn <- sign(sum(vj * v_med, na.rm = TRUE)); if (!is.finite(sgn) || sgn == 0) sgn <- 1
      acc <- acc + sgn * vj
    }
    A_cons[, c] <- acc / length(idx)
  }
  list(
    labels            = labels,
    medoids           = medoids,
    cluster_stability = cluster_stability,
    silhouette        = sil,
    consensus_A       = A_cons
  )
}

# =========================
# Main: pick k via Icasso sweep using PCA-reduced ICA
# =========================
pick_k_fastica_icasso_par_pcareduced <- function(
  X,                   # SAMPLES x GENES
  k_grid,              # vector of k to try (<= k_max)
  k_max,               # ceiling from PA/MP
  d = 150,             # #PCs for ICA subspace; keep >= max(k_grid)
  n_init = 30,         # restarts per k
  fun = "logcosh",
  alg.typ = "deflation",
  maxit = 1000,
  tol = 1e-4,
  n_workers = max(1L, floor(parallel::detectCores(logical = FALSE) / 2)),
  seed = 1L,
  gene_subsample = 2000,     # speed: count/proportion/indices; NULL = all genes
  return_runs = FALSE        # WARNING: large if TRUE
){
  stopifnot(is.matrix(X))
  # Cap k grid and d
  k_grid <- sort(unique(k_grid[k_grid <= k_max]))
  if (!length(k_grid)) stop("All k in k_grid exceed k_max.")
  d <- max(as.integer(max(k_grid)), as.integer(d))
  d <- min(d, nrow(X) - 1L, ncol(X))

  # Pin BLAS threads to 1 (avoid oversubscription)
  old_env <- Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
  Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
  on.exit(do.call(Sys.setenv, as.list(c(old_env, list()))), add = TRUE)

  # Derive internal seeds from master seed to keep streams separate
  seed_pca_base    <- seed * 1000L + 7L
  seed_icasso_base <- seed * 1000L + 17L

  # Compute PCA once (deterministic)
  pca <- compute_pca_reduction(X, d = d, seed = seed_pca_base)
  Tsc <- pca$scores; V <- pca$rotation

  # Choose future backend (linux uses multicore)
  backend <- if (.Platform$OS.type == "unix" && !(Sys.info()[["sysname"]] %in% c("Darwin")))
    future::multicore else future::multisession
  old_plan <- future::plan(backend, workers = n_workers)
  on.exit(future::plan(old_plan), add = TRUE)

  # Results
  res <- data.frame(
    k = k_grid,
    stab_median = NA_real_,
    stab_mean   = NA_real_,
    stab_mean_trim0.05 = NA_real_,
    stab_q25    = NA_real_,
    stab_q75    = NA_real_,
    stab_min    = NA_real_,
    stab_max    = NA_real_,
    sil_median  = NA_real_
  )
  consensus_list <- vector("list", length(k_grid))
  stab_by_k <- vector("list", length(k_grid))
  sil_by_k  <- vector("list", length(k_grid))
  runs_store <- if (return_runs) vector("list", length(k_grid)) else NULL

  # Sweep k
  for (i in seq_along(k_grid)) {
    k <- k_grid[i]

    # ICA restarts (deterministic per k)
    A_list <- ica_runs_parallel_scores(
      Tsc, V, k, n_init,
      fun=fun, alg.typ=alg.typ, maxit=maxit, tol=tol,
      seed = seed + i
    )

    # Icasso clustering in exact metric (deterministic init + subsampling)
    ic <- .icasso_cluster_corr_kmedoids(
      A_list,
      gene_subsample = gene_subsample,  # pass fixed indices from caller or a count/fraction
      max_iter = 50,
      init = "kpp",
      seed = seed_icasso_base + i
    )

    cs <- ic$cluster_stability
    sw <- ic$silhouette

    res$stab_median[i] <- median(cs, na.rm = TRUE)
    res$stab_mean[i]   <- mean(cs, na.rm = TRUE)
    res$stab_mean_trim0.05[i]   <- mean(cs, na.rm = TRUE, trim = 0.05)
    res$stab_q25[i]    <- as.numeric(quantile(cs, 0.25, na.rm = TRUE))
    res$stab_q75[i]    <- as.numeric(quantile(cs, 0.75, na.rm = TRUE))
    res$stab_min[i]    <- min(cs, na.rm = TRUE)
    res$stab_max[i]    <- max(cs, na.rm = TRUE)
    res$sil_median[i]  <- median(sw, na.rm = TRUE)

    consensus_list[[i]] <- ic$consensus_A
    stab_by_k[[i]] <- cs
    sil_by_k[[i]]  <- sw

    if (return_runs) {
        runs_store[[i]] <- list(
            A_list = A_list,
            icasso = list(
            cluster_stability = cs,
            silhouette = sw,
            medoids = ic$medoids
            )
            )
        }
  }

  list(
    k_max          = k_max,
    d_used         = d,
    table          = res,                 # diagnostics per k
    consensus_by_k = consensus_list,      # each is GENES x k consensus loadings
    stab_by_k      = stab_by_k,
    sil_by_k       = sil_by_k,
    pca            = list(scores = Tsc, rotation = V, d = d),
    runs           = runs_store
  )
}

# =========================
# Deep run at chosen k* (many restarts; full genes)
# =========================
deep_icasso_at_k <- function(
  X, k, d, n_init = 300, fun="logcosh", alg.typ="deflation",
  maxit=1000, tol=1e-4, n_workers = max(1L, floor(parallel::detectCores(logical = FALSE) / 2)),
  seed = 1L
){
  # Derive internal seeds
  seed_pca    <- seed * 1000L + 7L
  seed_icasso <- seed * 1000L + 17L

  # PCA once
  pca <- compute_pca_reduction(X, d = d, seed = seed_pca)
  Tsc <- pca$scores; V <- pca$rotation

  # parallel plan
  backend <- if (.Platform$OS.type == "unix" && !(Sys.info()[["sysname"]] %in% c("Darwin")))
    future::multicore else future::multisession
  old_plan <- future::plan(backend, workers = n_workers)
  on.exit(future::plan(old_plan), add = TRUE)

  # BLAS threads = 1
  old_env <- Sys.getenv(c("OMP_NUM_THREADS","OPENBLAS_NUM_THREADS","MKL_NUM_THREADS","VECLIB_MAXIMUM_THREADS"))
  Sys.setenv(OMP_NUM_THREADS="1", OPENBLAS_NUM_THREADS="1", MKL_NUM_THREADS="1", VECLIB_MAXIMUM_THREADS="1")
  on.exit(do.call(Sys.setenv, as.list(c(old_env, list()))), add = TRUE)

  A_list <- ica_runs_parallel_scores(Tsc, V, k, n_init,
                                     fun=fun, alg.typ=alg.typ, maxit=maxit, tol=tol,
                                     seed=seed)
  ic <- .icasso_cluster_corr_kmedoids(
    A_list,
    gene_subsample = NULL,  # full genes
    max_iter = 50,
    init = "kpp",
    seed = seed_icasso
  )
  list(consensus_A = ic$consensus_A, icasso = ic, pca = pca, A_list = A_list)
}
