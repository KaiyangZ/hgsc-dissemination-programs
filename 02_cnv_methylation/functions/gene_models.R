# Gene-level associations 
suppressPackageStartupMessages({
  library(lme4)
  library(future)
  library(future.apply)
})
options(contrasts = c("contr.sum", "contr.poly"))
stop_quiet <- function(...) stop(paste0(...), call. = FALSE)

is_convergence_warning <- function(warns) {
  if (length(warns) == 0) return(FALSE)
  pat <- paste(
    "failed to converge",
    "model failed to converge",
    "degenerate Hessian",
    "non[- ]positive definite",
    "max\\|grad\\|",
    "convergence code",
    sep = "|"
  )
  any(grepl(pat, warns, ignore.case = TRUE))
}

safe_lmer <- function(formula, data, REML = FALSE, singular_tol = 1e-4) {
  warns <- character(0)
  err_msg <- NULL

  fit <- tryCatch(
    withCallingHandlers(
      lme4::lmer(
        formula, data = data, REML = REML,
        control = lme4::lmerControl(
          optimizer = "bobyqa",
          optCtrl = list(maxfun = 2e5),
          check.rankX = "stop.deficient"
        )
      ),
      warning = function(w) {
        warns <<- c(warns, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ),
    error = function(e) {
      err_msg <<- conditionMessage(e)
      NULL
    }
  )

  conv_ok <- TRUE
  if (!is.null(fit)) {

    oi <- fit@optinfo

    # lme4 convergence messages (if present)
    lme4_msgs <- tryCatch(oi$conv$lme4$messages, error = function(e) NULL)
    if (!is.null(lme4_msgs) && length(lme4_msgs) > 0) conv_ok <- FALSE

    # optimizer convergence: can be numeric/integer OR a list with $message
    opt <- tryCatch(oi$conv$opt, error = function(e) NULL)
    if (!is.null(opt)) {
      if (is.list(opt)) {
        opt_msg <- opt$message
        if (!is.null(opt_msg) && nzchar(opt_msg)) conv_ok <- FALSE
      } else {
        # atomic status code: 0 usually means OK
        if (is.numeric(opt) || is.integer(opt)) {
          if (length(opt) >= 1 && is.finite(opt[1]) && opt[1] != 0) conv_ok <- FALSE
        }
      }
    }

    # warning-based flag
    if (is_convergence_warning(warns)) conv_ok <- FALSE

  } else {
    conv_ok <- FALSE
  }

  singular <- if (!is.null(fit)) lme4::isSingular(fit, tol = singular_tol) else NA
  ok_flag <- !is.null(fit) && conv_ok

  list(
    fit = fit,
    warns = c(warns, if (!is.null(err_msg)) paste0("ERROR: ", err_msg) else character(0)),
    qc = list(ok = ok_flag, conv_ok = conv_ok, singular = singular)
  )
}

partial_r2_lr <- function(LR, n) {
  if (!is.finite(LR) || !is.finite(n) || n <= 0) return(NA_real_)
  1 - exp(-LR / n)
}

get_lrt <- function(fit0, fit1) {
  an <- tryCatch(anova(fit0, fit1), error = function(e) NULL)
  if (is.null(an) || nrow(an) != 2) return(list(LR = NA_real_, df = NA_integer_, p = NA_real_))
  LR <- as.numeric(an$Chisq[2])

  if ("Df" %in% colnames(an)) {
    ddf <- as.integer(an$Df[2])
  } else if ("df" %in% colnames(an)) {
    ddf <- as.integer(an$df[2])
  } else {
    ddf <- as.integer(length(lme4::fixef(fit1)) - length(lme4::fixef(fit0)))
  }

  p <- as.numeric(an$`Pr(>Chisq)`[2])
  list(LR = LR, df = ddf, p = p)
}

attach_scaled_x <- function(df, x_vec) {
  dd <- df
  dd$x_raw <- as.numeric(x_vec)

  ok <- is.finite(dd$score) & is.finite(dd$x_raw) & !is.na(dd$tissueSite) & !is.na(dd$patient)
  dd <- dd[ok, , drop = FALSE]
  if (nrow(dd) < 5) return(list(dd = dd, ok = FALSE, mu = NA_real_, sd = NA_real_))

  mu <- mean(dd$x_raw, na.rm = TRUE)
  sdv <- stats::sd(dd$x_raw, na.rm = TRUE)
  if (!is.finite(sdv) || sdv <= 0) return(list(dd = dd, ok = FALSE, mu = mu, sd = sdv))

  dd$x_sc <- (dd$x_raw - mu) / sdv
  list(dd = dd, ok = TRUE, mu = mu, sd = sdv)
}

set_future_plan <- function(future_plan = c("multicore","multisession","sequential"),
                            workers = 1L) {
  future_plan <- match.arg(future_plan)
  workers <- as.integer(workers)
  if (!is.finite(workers) || workers < 1L) workers <- 1L

  if (future_plan == "sequential" || workers == 1L) {
    future::plan(future::sequential)
  } else if (future_plan == "multicore") {
    # Linux-friendly, copy-on-write
    future::plan(future::multicore, workers = workers)
  } else {
    future::plan(future::multisession, workers = workers)
  }

  invisible(NULL)
}

q1_gene <- function(df, x_vec, singular_tol = 1e-4) {
  tmp <- attach_scaled_x(df, x_vec)
  dd <- tmp$dd
  if (!tmp$ok) return(NULL)

  dd$tissueSite <- droplevels(factor(dd$tissueSite))
  dd$patient <- droplevels(factor(dd$patient))
  if (nlevels(dd$tissueSite) < 2 || nlevels(dd$patient) < 2) return(NULL)

  # BEFORE: OLS baseline (kept)
  lm_fit <- tryCatch(stats::lm(score ~ x_sc, data = dd), error = function(e) NULL)
  r2_before_ols <- if (!is.null(lm_fit)) summary(lm_fit)$r.squared else NA_real_
  p_before_ols <- if (!is.null(lm_fit)) {
    sm <- summary(lm_fit)$coefficients
    if ("x_sc" %in% rownames(sm)) as.numeric(sm["x_sc", "Pr(>|t|)"]) else NA_real_
  } else NA_real_

  # BEFORE: LMM-consistent (ML LRT)
  base0 <- safe_lmer(score ~ (1|patient), data = dd, REML = FALSE, singular_tol = singular_tol)
  full0 <- safe_lmer(score ~ x_sc + (1|patient), data = dd, REML = FALSE, singular_tol = singular_tol)

  lrt0 <- list(LR = NA_real_, df = NA_integer_, p = NA_real_)
  n0 <- NA_integer_
  pR2_before_lmm <- NA_real_
  if (!is.null(base0$fit) && !is.null(full0$fit)) {
    lrt0 <- get_lrt(base0$fit, full0$fit)
    n0 <- length(lme4::getME(full0$fit, "y"))
    pR2_before_lmm <- partial_r2_lr(lrt0$LR, n0)
  }

  # AFTER: ML-LRT in LMM (accounting for site + patient)
  base1 <- safe_lmer(score ~ tissueSite + (1|patient), data = dd, REML = FALSE, singular_tol = singular_tol)
  full1 <- safe_lmer(score ~ tissueSite + x_sc + (1|patient), data = dd, REML = FALSE, singular_tol = singular_tol)

  lrt1 <- list(LR = NA_real_, df = NA_integer_, p = NA_real_)
  n1 <- NA_integer_
  pR2_after_lmm <- NA_real_
  beta <- se <- NA_real_

  if (!is.null(base1$fit) && !is.null(full1$fit)) {
    lrt1 <- get_lrt(base1$fit, full1$fit)
    n1 <- length(lme4::getME(full1$fit, "y"))
    pR2_after_lmm <- partial_r2_lr(lrt1$LR, n1)

    sm <- tryCatch(summary(full1$fit), error = function(e) NULL)
    if (!is.null(sm) && "x_sc" %in% rownames(sm$coefficients)) {
      beta <- unname(sm$coefficients["x_sc", "Estimate"])
      se   <- unname(sm$coefficients["x_sc", "Std. Error"])
    }
  }

  list(
    # OLS
    r2_before_ols = r2_before_ols,
    p_before_ols  = p_before_ols,

    # LMM-consistent BEFORE
    LR_before_lmm   = lrt0$LR,
    df_before_lmm   = lrt0$df,
    p_before_lmm    = lrt0$p,
    pR2_before_lmm  = pR2_before_lmm,
    n_before_lmm    = n0,

    # LMM-consistent AFTER
    LR_after_lmm    = lrt1$LR,
    df_after_lmm    = lrt1$df,
    p_after_lmm     = lrt1$p,
    pR2_after_lmm   = pR2_after_lmm,
    n_after_lmm     = n1,

    beta = beta,
    se   = se,

    qc = list(
      before_base = base0$qc, before_full = full0$qc,
      after_base  = base1$qc, after_full  = full1$qc
    )
  )
}

run_gene_module <- function(m, samples, anno, module_score_mat, omic_mat,
                            module_genes, singular_tol, q1_gene_space) {
  # ---- per-module df ----
  df <- data.frame(
    sample = samples,
    score = as.numeric(module_score_mat[m, samples]),
    patient = anno$patient,
    tissueSite = anno$tissueSite,
    stringsAsFactors = FALSE
  )

  # ---- Gene lists ----
  genes_all <- rownames(omic_mat)

  genes_mod <- unique(as.character(module_genes$gene[module_genes$module == m]))
  genes_mod <- intersect(genes_mod, genes_all)

  genes_q1 <- if (q1_gene_space == "all") genes_all else genes_mod

  # ---- Q1 over genes_q1 ----
  q1_rows_m <- list()
  if (length(genes_q1) > 0L) {
    for (g in genes_q1) {
      x <- as.numeric(omic_mat[g, samples])
      res1 <- q1_gene(df, x, singular_tol = singular_tol)

      if (is.null(res1)) {
        q1_rows_m[[length(q1_rows_m) + 1L]] <- data.frame(
          module = m, gene = g,
          R2_before_ols = NA_real_, p_before_ols = NA_real_,
          LR_before_lmm = NA_real_, df_before_lmm = NA_integer_, p_before_lmm = NA_real_,
          pR2_before_lmm = NA_real_, n_before_lmm = NA_integer_,
          LR_after_lmm = NA_real_, df_after_lmm = NA_integer_, p_after_lmm = NA_real_,
          pR2_after_lmm = NA_real_, n_after_lmm = NA_integer_,
          beta = NA_real_, se = NA_real_,
          before_base_conv_ok = NA, before_full_conv_ok = NA,
          before_base_singular = NA, before_full_singular = NA,
          after_base_conv_ok = NA, after_full_conv_ok = NA,
          after_base_singular = NA, after_full_singular = NA
        )
      } else {
        q1_rows_m[[length(q1_rows_m) + 1L]] <- data.frame(
          module = m, gene = g,
          R2_before_ols = res1$r2_before_ols, p_before_ols = res1$p_before_ols,
          LR_before_lmm = res1$LR_before_lmm, df_before_lmm = res1$df_before_lmm, p_before_lmm = res1$p_before_lmm,
          pR2_before_lmm = res1$pR2_before_lmm, n_before_lmm = res1$n_before_lmm,
          LR_after_lmm = res1$LR_after_lmm, df_after_lmm = res1$df_after_lmm, p_after_lmm = res1$p_after_lmm,
          pR2_after_lmm = res1$pR2_after_lmm, n_after_lmm = res1$n_after_lmm,
          beta = res1$beta, se = res1$se,
          before_base_conv_ok = res1$qc$before_base$conv_ok,
          before_full_conv_ok = res1$qc$before_full$conv_ok,
          before_base_singular = res1$qc$before_base$singular,
          before_full_singular = res1$qc$before_full$singular,
          after_base_conv_ok = res1$qc$after_base$conv_ok,
          after_full_conv_ok = res1$qc$after_full$conv_ok,
          after_base_singular = res1$qc$after_base$singular,
          after_full_singular = res1$qc$after_full$singular
        )
      }
    }
  }
  Q1_m <- if (length(q1_rows_m)) do.call(rbind, q1_rows_m) else data.frame()

  Q1_m
}

run_gene_associations <- function(module_score_mat, omic_mat, sample_anno,
                                  module_genes, singular_tol = 1e-4,
                                  q1_gene_space = c("all", "module"),
                                  parallel = TRUE, workers = 8L,
                                  future_plan = c("multicore", "multisession", "sequential"),
                                  boot_seed = 1L) {
  q1_gene_space <- match.arg(q1_gene_space)
  future_plan <- match.arg(future_plan)
  RNGkind("L'Ecuyer-CMRG")
  # ---- validate inputs ----
  req_cols <- c("sample", "patient", "tissueSite")
  if (!all(req_cols %in% colnames(sample_anno))) {
    stop_quiet("sample_anno must contain columns: ", paste(req_cols, collapse = ", "))
  }
  if (!is.matrix(module_score_mat) || is.null(colnames(module_score_mat))) {
    stop_quiet("module_score_mat must be a matrix with colnames = sample IDs.")
  }
  if (!is.matrix(omic_mat) || is.null(colnames(omic_mat))) {
    stop_quiet("omic_mat must be a matrix with colnames = sample IDs.")
  }
  if (!all(c("module","gene") %in% colnames(module_genes))) {
    stop_quiet("module_genes must have columns: module, gene")
  }

  samples <- colnames(module_score_mat)
  if (!all(samples %in% colnames(omic_mat))) stop_quiet("All module_score_mat samples must exist in omic_mat colnames.")
  if (!all(samples %in% sample_anno$sample)) stop_quiet("All module_score_mat samples must exist in sample_anno$sample.")

  anno <- sample_anno[match(samples, sample_anno$sample), , drop = FALSE]
  if (any(is.na(anno$sample))) stop_quiet("Internal error: match(samples, sample_anno$sample) produced NA.")
  if (any(is.na(anno$patient))) stop_quiet("Found NA patient IDs; violates stated data invariant.")
  if (any(is.na(anno$tissueSite))) stop_quiet("Found NA tissueSite; this pipeline requires non-missing tissueSite.")


  modules <- rownames(module_score_mat)
  if (is.null(modules)) modules <- paste0("Module_", seq_len(nrow(module_score_mat)))
  if (isTRUE(parallel) && as.integer(workers) > 1L) {
    set_future_plan(future_plan = future_plan, workers = workers)
    per_mod <- future.apply::future_lapply(
      modules, run_gene_module, samples = samples, anno = anno,
      module_score_mat = module_score_mat, omic_mat = omic_mat,
      module_genes = module_genes, singular_tol = singular_tol,
      q1_gene_space = q1_gene_space, future.seed = boot_seed
    )
  } else {
    future::plan(future::sequential)
    per_mod <- lapply(
      modules, run_gene_module, samples = samples, anno = anno,
      module_score_mat = module_score_mat, omic_mat = omic_mat,
      module_genes = module_genes, singular_tol = singular_tol,
      q1_gene_space = q1_gene_space
    )
  }
  Q1 <- do.call(rbind, per_mod)
  # ---- Q1 FDRs ----
  if (is.data.frame(Q1) && nrow(Q1) > 0) {
    Q1$FDR_before_lmm_global <- stats::p.adjust(Q1$p_before_lmm, method = "BH")
    Q1$FDR_after_lmm_global  <- stats::p.adjust(Q1$p_after_lmm,  method = "BH")

    Q1$FDR_before_lmm_within_module <- NA_real_
    Q1$FDR_after_lmm_within_module  <- NA_real_
    for (mm in unique(Q1$module)) {
      idx <- which(Q1$module == mm)
      Q1$FDR_before_lmm_within_module[idx] <- stats::p.adjust(Q1$p_before_lmm[idx], method = "BH")
      Q1$FDR_after_lmm_within_module[idx]  <- stats::p.adjust(Q1$p_after_lmm[idx],  method = "BH")
    }

    # Optional/secondary
    Q1$FDR_before_ols_global <- stats::p.adjust(Q1$p_before_ols, method = "BH")
  }


  future::plan(future::sequential)
  list(Q1_gene_assoc = Q1)
}
