# Joint sample-level models.  
suppressPackageStartupMessages({
  library(lme4)
  library(emmeans)
})
stop_quiet <- function(...) stop(paste0(...), call. = FALSE)

qc_na <- function() list(ok = NA, conv_ok = NA, singular = NA)

lr_effect_size <- function(LR, n_eff) {
  # must be scalar numeric
  if (!is.numeric(LR) || length(LR) != 1){
    warning("lr_effect_size(): LR is not a numeric scalar; returning NA")
	return(NA_real_)
  }
  if (!is.numeric(n_eff) || length(n_eff) != 1) return(NA_real_)
  if (is.na(LR) || is.na(n_eff)) return(NA_real_)
  if (!is.finite(LR) || !is.finite(n_eff)) return(NA_real_)
  if (n_eff <= 0) return(NA_real_)

  1 - exp(-LR / n_eff)
}

safe_var0 <- function(x) {
  if (is.null(x)) return(NA_real_)
  x <- as.numeric(x)
  x <- x[is.finite(x)]
  if (length(x) < 2) return(NA_real_)
  vv <- stats::var(x)
  if (!is.finite(vv)) return(NA_real_)
  max(0, vv)
}

get_patient_var <- function(fit) {
  if (is.null(fit)) return(NA_real_)
  vc <- tryCatch(lme4::VarCorr(fit), error = function(e) NULL)
  if (is.null(vc)) return(NA_real_)
  vv <- tryCatch(as.numeric(vc[["patient"]][1, 1]), error = function(e) NA_real_)
  if (!is.finite(vv)) NA_real_ else max(0, vv)
}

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
    lme4_msgs <- tryCatch(oi$conv$lme4$messages, error = function(e) NULL)
    if (!is.null(lme4_msgs) && length(lme4_msgs) > 0) conv_ok <- FALSE

    opt <- tryCatch(oi$conv$opt, error = function(e) NULL)
    if (!is.null(opt)) {
      if (is.list(opt)) {
        opt_msg <- opt$message
        if (!is.null(opt_msg) && nzchar(opt_msg)) conv_ok <- FALSE
      } else {
        if ((is.numeric(opt) || is.integer(opt)) && length(opt) >= 1 &&
            is.finite(opt[1]) && opt[1] != 0) conv_ok <- FALSE
      }
    }
    if (is_convergence_warning(warns)) conv_ok <- FALSE
  } else {
    conv_ok <- FALSE
  }

  singular <- if (!is.null(fit)) lme4::isSingular(fit, tol = singular_tol) else NA
  ok_flag <- !is.null(fit) && conv_ok

  list(
    fit = fit,
    warns = c(
      warns,
      if (!is.null(err_msg)) paste0("ERROR: ", err_msg) else character(0)
    ),
    qc = list(ok = ok_flag, conv_ok = conv_ok, singular = singular)
  )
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

fixed_effect_rank <- function(formula, data) {
  ff <- lme4::nobars(formula)
  mm <- stats::model.matrix(ff, data = data)
  qr(mm)$rank
}

n_eff_from_fit <- function(fit, fallback_n) {
  if (is.null(fit)) return(as.integer(fallback_n))
  y <- tryCatch(lme4::getME(fit, "y"), error = function(e) NULL)
  if (is.null(y)) return(as.integer(fallback_n))
  as.integer(length(y))
}

pair_ok_for_lrt <- function(mA, mB) {
  if (is.null(mA$fit) || is.null(mB$fit)) return(FALSE)
  if (!isTRUE(mA$qc$conv_ok) || !isTRUE(mB$qc$conv_ok)) return(FALSE)

  nA <- tryCatch(stats::nobs(mA$fit), error = function(e) NA_integer_)
  nB <- tryCatch(stats::nobs(mB$fit), error = function(e) NA_integer_)
  if (!is.finite(nA) || !is.finite(nB) || nA != nB) return(FALSE)
  TRUE
}

get_lrt_qc <- function(mA, mB) {
  if (!pair_ok_for_lrt(mA, mB)) return(list(LR = NA_real_, df = NA_integer_, p = NA_real_))
  get_lrt(mA$fit, mB$fit)
}

compute_pcs <- function(omic_mat, samples,
                        n_pcs_max = 20L,
                        features = NULL,
                        pc_cumvar_target = NULL,
                        min_pcs = 2L) {

  if (!is.null(features)) {
    features <- intersect(as.character(features), rownames(omic_mat))
    if (length(features) < 2) stop_quiet("Not enough features after subsetting for PCA.")
    omic_mat <- omic_mat[features, , drop = FALSE]
  }

  X <- omic_mat[, samples, drop = FALSE]

  keep_finite <- apply(X, 1, function(v) all(is.finite(v)))
  Xk <- X[keep_finite, , drop = FALSE]
  if (nrow(Xk) < 2) stop_quiet("Not enough finite features to run PCA.")

  sds <- apply(Xk, 1, stats::sd)
  Xk <- Xk[is.finite(sds) & sds > 0, , drop = FALSE]
  if (nrow(Xk) < 2) stop_quiet("Not enough non-constant finite features to run PCA.")

  Xm <- t(scale(t(Xk), center = TRUE, scale = TRUE))
  if (any(!is.finite(Xm))) stop_quiet("Non-finite values after scaling in PCA input.")

  n_samp <- ncol(Xm)
  n_feat <- nrow(Xm)
  max_rank <- max(1L, min(n_samp - 1L, n_feat))

  n_pcs_max <- as.integer(min(as.integer(n_pcs_max), max_rank))
  if (!is.null(pc_cumvar_target)) {
    pc_cumvar_target <- as.numeric(pc_cumvar_target)
    if (!is.finite(pc_cumvar_target) || pc_cumvar_target <= 0 || pc_cumvar_target > 1) {
      stop_quiet("pc_cumvar_target must be in (0, 1].")
    }
  }
  pc <- stats::prcomp(t(Xm), center = FALSE, scale. = FALSE, rank. = max_rank)

  ve <- (pc$sdev ^ 2)
  ve <- ve / sum(ve)
  cumvar <- cumsum(ve)

  if (is.null(pc_cumvar_target)) {
    k_raw <- n_pcs_max
  } else {
    k_raw <- which(cumvar >= pc_cumvar_target)[1]
    if (is.na(k_raw)) k_raw <- max_rank
    k_raw <- max(k_raw, as.integer(min_pcs))
    k_raw <- min(k_raw, n_pcs_max)
  }

  k <- as.integer(k_raw)
  scores <- pc$x[, seq_len(k), drop = FALSE]

  rownames(scores) <- rownames(pc$x)[seq_len(nrow(scores))]
  colnames(scores) <- paste0("PC", seq_len(k))

  cumvar_at_k <- cumvar[k]
  target_reached <- if (is.null(pc_cumvar_target)) NA else (is.finite(cumvar_at_k) && cumvar_at_k >= pc_cumvar_target - 1e-12)

  list(
    scores = scores,
    keep_features = rownames(Xk),
    n_pcs = k,
    var_explained = ve[seq_len(max_rank)],
    cumvar = cumvar[seq_len(max_rank)],
    k_selected = k,
    cumvar_at_k_selected = cumvar_at_k,
    pc_cumvar_target = pc_cumvar_target,
    target_reached = target_reached,
    pca_features_finite_n = sum(keep_finite),
    pca_features_nonconstant_n = nrow(Xk),
    pca_features_requested_n = if (is.null(features)) nrow(omic_mat) else length(features),
    max_rank = max_rank
  )
}

balanced_site_means <- function(fit, at = NULL) {
  if (is.null(fit)) return(NULL)
  mf <- tryCatch(model.frame(fit), error = function(e) NULL)
  if (is.null(mf) || !("tissueSite" %in% names(mf))) return(NULL)

  em <- tryCatch(
    emmeans::emmeans(fit, ~ tissueSite, weights = "equal", at = at),
    error = function(e) NULL
  )
  if (is.null(em)) return(NULL)

  vv <- as.data.frame(em)
  lev <- levels(droplevels(mf$tissueSite))
  out <- setNames(rep(NA_real_, length(lev)), lev)
  out[vv$tissueSite] <- vv$emmean
  out
}

pc_means_at <- function(dd, pc_terms) {
  at <- lapply(pc_terms, function(nm) mean(dd[[nm]], na.rm = TRUE))
  names(at) <- pc_terms
  at
}

site_spread_from_fit <- function(fit, dd, pc_terms = NULL) {
  if (is.null(fit)) return(NA_real_)
  if (is.null(pc_terms) || length(pc_terms) == 0) {
    m <- balanced_site_means(fit)
    return(safe_var0(m))
  }
  at <- pc_means_at(dd, pc_terms)
  m <- balanced_site_means(fit, at = at)
  safe_var0(m)
}

prop_reduction <- function(v_base, v_new) {
  if (!is.finite(v_base) || v_base <= 0) return(NA_real_)
  if (!is.finite(v_new)) return(NA_real_)
  1 - (v_new / v_base)
}

fit_ok_for_reml_estimand <- function(m) {
  !is.null(m$fit) && isTRUE(m$qc$conv_ok)
}

compute_q3q4_joint_estimands <- function(dd, cnv_terms, meth_terms,
                                        singular_tol = 1e-4) {
  if (nrow(dd) < 5) {
    return(list(
      site_var_0 = NA_real_, site_var_C = NA_real_, site_var_M = NA_real_, site_var_B = NA_real_,
      prop_site_C_total = NA_real_, prop_site_M_total = NA_real_, prop_site_B_total = NA_real_,
      prop_site_C_given_M = NA_real_, prop_site_M_given_C = NA_real_,
      site_residual_after_joint = NA_real_,
      pat_var_0 = NA_real_, pat_var_C = NA_real_, pat_var_M = NA_real_, pat_var_B = NA_real_,
      prop_pat_C_total = NA_real_, prop_pat_M_total = NA_real_, prop_pat_B_total = NA_real_,
      prop_pat_C_given_M = NA_real_, prop_pat_M_given_C = NA_real_,
      pat_residual_after_joint = NA_real_,
      qc = list(reml0 = qc_na(), remlC = qc_na(), remlM = qc_na(), remlB = qc_na())
    ))
  }

  dd$tissueSite <- droplevels(factor(dd$tissueSite))
  dd$patient <- droplevels(factor(dd$patient))
  if (nlevels(dd$tissueSite) < 2 || nlevels(dd$patient) < 2) {
    return(list(
      site_var_0 = NA_real_, site_var_C = NA_real_, site_var_M = NA_real_, site_var_B = NA_real_,
      prop_site_C_total = NA_real_, prop_site_M_total = NA_real_, prop_site_B_total = NA_real_,
      prop_site_C_given_M = NA_real_, prop_site_M_given_C = NA_real_,
      site_residual_after_joint = NA_real_,
      pat_var_0 = NA_real_, pat_var_C = NA_real_, pat_var_M = NA_real_, pat_var_B = NA_real_,
      prop_pat_C_total = NA_real_, prop_pat_M_total = NA_real_, prop_pat_B_total = NA_real_,
      prop_pat_C_given_M = NA_real_, prop_pat_M_given_C = NA_real_,
      pat_residual_after_joint = NA_real_,
      qc = list(reml0 = qc_na(), remlC = qc_na(), remlM = qc_na(), remlB = qc_na())
    ))
  }

  f0 <- stats::as.formula("score ~ tissueSite + (1|patient)")
  fC <- stats::as.formula(paste0("score ~ tissueSite + ", paste(cnv_terms, collapse = " + "), " + (1|patient)"))
  fM <- stats::as.formula(paste0("score ~ tissueSite + ", paste(meth_terms, collapse = " + "), " + (1|patient)"))
  fB <- stats::as.formula(paste0(
    "score ~ tissueSite + ",
    paste(c(cnv_terms, meth_terms), collapse = " + "),
    " + (1|patient)"
  ))

  reml0 <- safe_lmer(f0, data = dd, REML = TRUE, singular_tol = singular_tol)
  remlC <- safe_lmer(fC, data = dd, REML = TRUE, singular_tol = singular_tol)
  remlM <- safe_lmer(fM, data = dd, REML = TRUE, singular_tol = singular_tol)
  remlB <- safe_lmer(fB, data = dd, REML = TRUE, singular_tol = singular_tol)

  site_var_0 <- if (fit_ok_for_reml_estimand(reml0)) site_spread_from_fit(reml0$fit, dd, NULL) else NA_real_
  site_var_C <- if (fit_ok_for_reml_estimand(remlC)) site_spread_from_fit(remlC$fit, dd, cnv_terms) else NA_real_
  site_var_M <- if (fit_ok_for_reml_estimand(remlM)) site_spread_from_fit(remlM$fit, dd, meth_terms) else NA_real_
  site_var_B <- if (fit_ok_for_reml_estimand(remlB)) site_spread_from_fit(remlB$fit, dd, c(cnv_terms, meth_terms)) else NA_real_

  prop_site_C_total   <- prop_reduction(site_var_0, site_var_C)
  prop_site_M_total   <- prop_reduction(site_var_0, site_var_M)
  prop_site_B_total   <- prop_reduction(site_var_0, site_var_B)
  prop_site_M_given_C <- prop_reduction(site_var_C, site_var_B)
  prop_site_C_given_M <- prop_reduction(site_var_M, site_var_B)
  site_residual_after_joint <- if (is.finite(site_var_0) && site_var_0 > 0 && is.finite(site_var_B)) site_var_B / site_var_0 else NA_real_

  pat_var_0 <- if (fit_ok_for_reml_estimand(reml0)) get_patient_var(reml0$fit) else NA_real_
  pat_var_C <- if (fit_ok_for_reml_estimand(remlC)) get_patient_var(remlC$fit) else NA_real_
  pat_var_M <- if (fit_ok_for_reml_estimand(remlM)) get_patient_var(remlM$fit) else NA_real_
  pat_var_B <- if (fit_ok_for_reml_estimand(remlB)) get_patient_var(remlB$fit) else NA_real_

  prop_pat_C_total   <- prop_reduction(pat_var_0, pat_var_C)
  prop_pat_M_total   <- prop_reduction(pat_var_0, pat_var_M)
  prop_pat_B_total   <- prop_reduction(pat_var_0, pat_var_B)
  prop_pat_M_given_C <- prop_reduction(pat_var_C, pat_var_B)
  prop_pat_C_given_M <- prop_reduction(pat_var_M, pat_var_B)
  pat_residual_after_joint <- if (is.finite(pat_var_0) && pat_var_0 > 0 && is.finite(pat_var_B)) pat_var_B / pat_var_0 else NA_real_

  list(
    site_var_0 = site_var_0, site_var_C = site_var_C, site_var_M = site_var_M, site_var_B = site_var_B,
    prop_site_C_total = prop_site_C_total,
    prop_site_M_total = prop_site_M_total,
    prop_site_B_total = prop_site_B_total,
    prop_site_C_given_M = prop_site_C_given_M,
    prop_site_M_given_C = prop_site_M_given_C,
    site_residual_after_joint = site_residual_after_joint,

    pat_var_0 = pat_var_0, pat_var_C = pat_var_C, pat_var_M = pat_var_M, pat_var_B = pat_var_B,
    prop_pat_C_total = prop_pat_C_total,
    prop_pat_M_total = prop_pat_M_total,
    prop_pat_B_total = prop_pat_B_total,
    prop_pat_C_given_M = prop_pat_C_given_M,
    prop_pat_M_given_C = prop_pat_M_given_C,
    pat_residual_after_joint = pat_residual_after_joint,

    qc = list(reml0 = reml0$qc, remlC = remlC$qc, remlM = remlM$qc, remlB = remlB$qc)
  )
}

fit_driver_models_one_module <- function(df, pcs_cnv, pcs_meth,
                                         singular_tol = 1e-4,
                                         safety_margin = 8L) {

  if (!all(df$sample %in% rownames(pcs_cnv))) return(NULL)
  if (!all(df$sample %in% rownames(pcs_meth))) return(NULL)

  dd <- df
  cnv_terms  <- colnames(pcs_cnv)
  meth_terms <- colnames(pcs_meth)

  dd <- cbind(dd, pcs_cnv[df$sample, , drop = FALSE])
  dd <- cbind(dd, pcs_meth[df$sample, , drop = FALSE])

  ok <- is.finite(dd$score) & !is.na(dd$tissueSite) & !is.na(dd$patient)
  ok <- ok & apply(dd[, cnv_terms, drop = FALSE], 1, function(v) all(is.finite(v)))
  ok <- ok & apply(dd[, meth_terms, drop = FALSE], 1, function(v) all(is.finite(v)))
  dd <- dd[ok, , drop = FALSE]
  if (nrow(dd) < 3) return(NULL)

  dd$tissueSite <- droplevels(factor(dd$tissueSite))
  dd$patient <- droplevels(factor(dd$patient))

  n_site <- nlevels(dd$tissueSite)
  n_pat  <- nlevels(dd$patient)
  if (n_site < 2 || n_pat < 2) return(NULL)

  # --- min-N gate based on fixed-effect rank of JOINT model ---
  n_pre <- nrow(dd)
  fB_full <- stats::as.formula(paste0(
    "score ~ tissueSite + ",
    paste(c(cnv_terms, meth_terms), collapse = " + "),
    " + (1|patient)"
  ))
  rankB <- tryCatch(fixed_effect_rank(fB_full, dd), error = function(e) NA_integer_)
  min_n_req <- if (is.finite(rankB)) as.integer(rankB + as.integer(safety_margin)) else NA_integer_

  if (!is.finite(min_n_req) || n_pre <= min_n_req) {
    return(list(
      dd = dd,
      qc_gate = list(min_n_req = min_n_req, n = n_pre, pass = FALSE, rankB = rankB),
      fits = NULL,
      q3q4 = NULL
    ))
  }

  # ---- compute Q3/Q4-style estimands (REML) on this dd ----
  q3q4 <- compute_q3q4_joint_estimands(
    dd = dd,
    cnv_terms = cnv_terms,
    meth_terms = meth_terms,
    singular_tol = singular_tol
  )

  # Formulas (ML fits for LRT)
  f0 <- stats::as.formula("score ~ tissueSite + (1|patient)")
  fC <- stats::as.formula(paste0("score ~ tissueSite + ", paste(cnv_terms, collapse = " + "), " + (1|patient)"))
  fM <- stats::as.formula(paste0("score ~ tissueSite + ", paste(meth_terms, collapse = " + "), " + (1|patient)"))
  fB <- fB_full

  # Patient-adjusted models without tissueSite; useful for sensitivity analyses
  fP  <- stats::as.formula("score ~ (1|patient)")
  fPC <- stats::as.formula(paste0("score ~ ", paste(cnv_terms, collapse = " + "), " + (1|patient)"))
  fPM <- stats::as.formula(paste0("score ~ ", paste(meth_terms, collapse = " + "), " + (1|patient)"))
  fPB <- stats::as.formula(paste0("score ~ ", paste(c(cnv_terms, meth_terms), collapse = " + "), " + (1|patient)"))

  # Fit (ML)
  m0  <- safe_lmer(f0,  data = dd, REML = FALSE, singular_tol = singular_tol)
  mC  <- safe_lmer(fC,  data = dd, REML = FALSE, singular_tol = singular_tol)
  mM  <- safe_lmer(fM,  data = dd, REML = FALSE, singular_tol = singular_tol)
  mB  <- safe_lmer(fB,  data = dd, REML = FALSE, singular_tol = singular_tol)
  mP  <- safe_lmer(fP,  data = dd, REML = FALSE, singular_tol = singular_tol)
  mPC <- safe_lmer(fPC, data = dd, REML = FALSE, singular_tol = singular_tol)
  mPM <- safe_lmer(fPM, data = dd, REML = FALSE, singular_tol = singular_tol)
  mPB <- safe_lmer(fPB, data = dd, REML = FALSE, singular_tol = singular_tol)

  base_fit_ok <- !is.null(m0$fit)
  both_fit_ok <- !is.null(mB$fit)

  # ---- baseline fit NULL guard ----
  if (!base_fit_ok) {
    return(list(
      n = NA_integer_,
      n_site = n_site,
      n_pat = n_pat,
      qc_gate = list(min_n_req = min_n_req, n = n_pre, pass = TRUE, rankB = rankB),

      LR_C_total = NA_real_, df_C_total = NA_integer_, p_C_total = NA_real_, eff_C_total = NA_real_,
      LR_M_total = NA_real_, df_M_total = NA_integer_, p_M_total = NA_real_, eff_M_total = NA_real_,
      LR_joint   = NA_real_, df_joint   = NA_integer_, p_joint   = NA_real_, eff_joint   = NA_real_,
      LR_C_given_M = NA_real_, df_C_given_M = NA_integer_, p_C_given_M = NA_real_, eff_C_given_M = NA_real_,
      LR_M_given_C = NA_real_, df_M_given_C = NA_integer_, p_M_given_C = NA_real_, eff_M_given_C = NA_real_,

      LR_C_no_site_adjustment = NA_real_, df_C_no_site_adjustment = NA_integer_,
      p_C_no_site_adjustment = NA_real_, eff_C_no_site_adjustment = NA_real_,
      LR_M_no_site_adjustment = NA_real_, df_M_no_site_adjustment = NA_integer_,
      p_M_no_site_adjustment = NA_real_, eff_M_no_site_adjustment = NA_real_,
      LR_site_total = NA_real_, df_site_total = NA_integer_,
      p_site_total = NA_real_, eff_site_total = NA_real_,
      LR_site_given_CNV_METH = NA_real_, df_site_given_CNV_METH = NA_integer_,
      p_site_given_CNV_METH = NA_real_, eff_site_given_CNV_METH = NA_real_,

      qc = list(
        fits = list(base_fit_ok = base_fit_ok, both_fit_ok = both_fit_ok),
        base = m0$qc, cnv = mC$qc, meth = mM$qc, both = mB$qc,
        warns = list(base = m0$warns, cnv = mC$warns, meth = mM$warns, both = mB$warns),
        tests = list(C_total_ok=FALSE, M_total_ok=FALSE, joint_ok=FALSE, C_given_M_ok=FALSE, M_given_C_ok=FALSE)
      ),
      dd = dd,
      q3q4 = q3q4
    ))
  }

  # ---- joint fit NULL guard ----
  if (!both_fit_ok) {
    n_eff <- n_eff_from_fit(m0$fit, fallback_n = nrow(dd))
    return(list(
      n = n_eff,
      n_site = n_site,
      n_pat = n_pat,
      qc_gate = list(min_n_req = min_n_req, n = n_pre, pass = TRUE, rankB = rankB),

      LR_C_total = NA_real_, df_C_total = NA_integer_, p_C_total = NA_real_, eff_C_total = NA_real_,
      LR_M_total = NA_real_, df_M_total = NA_integer_, p_M_total = NA_real_, eff_M_total = NA_real_,
      LR_joint   = NA_real_, df_joint   = NA_integer_, p_joint   = NA_real_, eff_joint   = NA_real_,
      LR_C_given_M = NA_real_, df_C_given_M = NA_integer_, p_C_given_M = NA_real_, eff_C_given_M = NA_real_,
      LR_M_given_C = NA_real_, df_M_given_C = NA_integer_, p_M_given_C = NA_real_, eff_M_given_C = NA_real_,

      LR_C_no_site_adjustment = NA_real_, df_C_no_site_adjustment = NA_integer_,
      p_C_no_site_adjustment = NA_real_, eff_C_no_site_adjustment = NA_real_,
      LR_M_no_site_adjustment = NA_real_, df_M_no_site_adjustment = NA_integer_,
      p_M_no_site_adjustment = NA_real_, eff_M_no_site_adjustment = NA_real_,
      LR_site_total = NA_real_, df_site_total = NA_integer_,
      p_site_total = NA_real_, eff_site_total = NA_real_,
      LR_site_given_CNV_METH = NA_real_, df_site_given_CNV_METH = NA_integer_,
      p_site_given_CNV_METH = NA_real_, eff_site_given_CNV_METH = NA_real_,

      qc = list(
        fits = list(base_fit_ok = TRUE, both_fit_ok = FALSE),
        base = m0$qc, cnv = mC$qc, meth = mM$qc, both = mB$qc,
        warns = list(base = m0$warns, cnv = mC$warns, meth = mM$warns, both = mB$warns),
        tests = list(C_total_ok=FALSE, M_total_ok=FALSE, joint_ok=FALSE, C_given_M_ok=FALSE, M_given_C_ok=FALSE)
      ),
      dd = dd,
      q3q4 = q3q4
    ))
  }

  n_eff <- n_eff_from_fit(m0$fit, fallback_n = nrow(dd))

  # LRTs (QC-aware: each test requires both models to pass CONV)
  lrt_C_total     <- get_lrt_qc(m0, mC)  # m0 vs mC: CNV after tissueSite + patient
  lrt_M_total     <- get_lrt_qc(m0, mM)  # m0 vs mM: methylation after tissueSite + patient
  lrt_joint       <- get_lrt_qc(m0, mB)  # m0 vs mB: CNV + methylation after tissueSite + patient
  lrt_C_given_M   <- get_lrt_qc(mM, mB)  # mM vs mB: CNV after methylation + tissueSite + patient
  lrt_M_given_C   <- get_lrt_qc(mC, mB)  # mC vs mB: methylation after CNV + tissueSite + patient

  # Sensitivity LRTs using the same LR-based effect-size scale
  lrt_C_no_site_adjustment <- get_lrt_qc(mP, mPC) # CNV after patient, without tissueSite adjustment
  lrt_M_no_site_adjustment <- get_lrt_qc(mP, mPM) # methylation after patient, without tissueSite adjustment
  lrt_site_total           <- get_lrt_qc(mP, m0)  # tissueSite after patient
  lrt_site_given_CNV_METH  <- get_lrt_qc(mPB, mB) # tissueSite after patient + CNV + methylation

  list(
    n = n_eff,
    n_site = n_site,
    n_pat = n_pat,
    qc_gate = list(min_n_req = min_n_req, n = n_pre, pass = TRUE, rankB = rankB),

    LR_C_total = lrt_C_total$LR, df_C_total = lrt_C_total$df, p_C_total = lrt_C_total$p,
    eff_C_total = lr_effect_size(lrt_C_total$LR, n_eff),

    LR_M_total = lrt_M_total$LR, df_M_total = lrt_M_total$df, p_M_total = lrt_M_total$p,
    eff_M_total = lr_effect_size(lrt_M_total$LR, n_eff),

    LR_joint = lrt_joint$LR, df_joint = lrt_joint$df, p_joint = lrt_joint$p,
    eff_joint = lr_effect_size(lrt_joint$LR, n_eff),

    LR_C_given_M = lrt_C_given_M$LR, df_C_given_M = lrt_C_given_M$df, p_C_given_M = lrt_C_given_M$p,
    eff_C_given_M = lr_effect_size(lrt_C_given_M$LR, n_eff),

    LR_M_given_C = lrt_M_given_C$LR, df_M_given_C = lrt_M_given_C$df, p_M_given_C = lrt_M_given_C$p,
    eff_M_given_C = lr_effect_size(lrt_M_given_C$LR, n_eff),

    LR_C_no_site_adjustment = lrt_C_no_site_adjustment$LR,
    df_C_no_site_adjustment = lrt_C_no_site_adjustment$df,
    p_C_no_site_adjustment  = lrt_C_no_site_adjustment$p,
    eff_C_no_site_adjustment = lr_effect_size(lrt_C_no_site_adjustment$LR, n_eff),

    LR_M_no_site_adjustment = lrt_M_no_site_adjustment$LR,
    df_M_no_site_adjustment = lrt_M_no_site_adjustment$df,
    p_M_no_site_adjustment  = lrt_M_no_site_adjustment$p,
    eff_M_no_site_adjustment = lr_effect_size(lrt_M_no_site_adjustment$LR, n_eff),

    LR_site_total = lrt_site_total$LR,
    df_site_total = lrt_site_total$df,
    p_site_total  = lrt_site_total$p,
    eff_site_total = lr_effect_size(lrt_site_total$LR, n_eff),

    LR_site_given_CNV_METH = lrt_site_given_CNV_METH$LR,
    df_site_given_CNV_METH = lrt_site_given_CNV_METH$df,
    p_site_given_CNV_METH  = lrt_site_given_CNV_METH$p,
    eff_site_given_CNV_METH = lr_effect_size(lrt_site_given_CNV_METH$LR, n_eff),

    qc = list(
      fits = list(base_fit_ok = base_fit_ok, both_fit_ok = both_fit_ok),
      base = m0$qc, cnv = mC$qc, meth = mM$qc, both = mB$qc,
      warns = list(base = m0$warns, cnv = mC$warns, meth = mM$warns, both = mB$warns),
      tests = list(
        C_total_ok   = pair_ok_for_lrt(m0, mC),
        M_total_ok   = pair_ok_for_lrt(m0, mM),
        joint_ok     = pair_ok_for_lrt(m0, mB),
        C_given_M_ok = pair_ok_for_lrt(mM, mB),
        M_given_C_ok = pair_ok_for_lrt(mC, mB),
        C_no_site_adjustment_ok = pair_ok_for_lrt(mP, mPC),
        M_no_site_adjustment_ok = pair_ok_for_lrt(mP, mPM),
        site_total_ok = pair_ok_for_lrt(mP, m0),
        site_given_CNV_METH_ok = pair_ok_for_lrt(mPB, mB)
      )
    ),
    dd = dd,
    q3q4 = q3q4
  )
}

label_driver_fdr <- function(FDR_C_given_M, FDR_M_given_C, FDR_joint,
                             eff_C_given_M, eff_M_given_C,
                             q = 0.05, min_delta_eff = 0.01) {

  if (!is.finite(min_delta_eff) || min_delta_eff < 0) min_delta_eff <- 0

  if (!is.finite(FDR_joint) || FDR_joint >= q) return("none")
  if (!is.finite(FDR_C_given_M) || !is.finite(FDR_M_given_C)) return("undetermined")

  C_sig <- (FDR_C_given_M < q)
  M_sig <- (FDR_M_given_C < q)

  if (C_sig && !M_sig) return("CNV-driven")
  if (M_sig && !C_sig) return("Meth-driven")

  if (C_sig && M_sig) {
    eC <- eff_C_given_M
    eM <- eff_M_given_C
    if (!is.finite(eC) || !is.finite(eM)) return("both")
    if ((eC - eM) >= min_delta_eff) return("CNV-driven (both)")
    if ((eM - eC) >= min_delta_eff) return("Meth-driven (both)")
    return("both")
  }
  "shared/correlated"
}

get_module_features <- function(mod, module_feat, omic_features,
                                module_col = "module",
                                feature_col = NULL) {
  if (is.null(module_feat)) return(character(0))

  # ---- case 1: data.frame/tibble with module + feature/gene ----
  if (is.data.frame(module_feat) && module_col %in% colnames(module_feat)) {

    # auto-detect feature column if not provided
    if (is.null(feature_col)) {
      if ("feature" %in% colnames(module_feat)) {
        feature_col <- "feature"
      } else if ("gene" %in% colnames(module_feat)) {
        feature_col <- "gene"
      } else {
        stop_quiet("module_feat is a data.frame but has no 'feature' or 'gene' column.")
      }
    } else {
      if (!feature_col %in% colnames(module_feat)) {
        stop_quiet("feature_col = '", feature_col, "' not found in module_feat.")
      }
    }

    feats <- module_feat[[feature_col]][module_feat[[module_col]] == mod]
    feats <- as.character(feats)

  # ---- case 2: named list(mod -> features) ----
  } else if (is.list(module_feat) && !is.null(names(module_feat)) && mod %in% names(module_feat)) {
    feats <- as.character(module_feat[[mod]])

  } else {
    stop_quiet(
      "module_feat must be either:\n",
      "  (A) a data.frame/tibble with columns: '", module_col, "' and ('feature' or 'gene'), or\n",
      "  (B) a named list: names = modules, values = feature vectors."
    )
  }

  feats <- feats[!is.na(feats) & nzchar(feats)]
  feats <- intersect(feats, as.character(omic_features))
  if (length(feats) < 2) return(character(0))
  unique(feats)
}

run_driver_attribution_overlap <- function(
  module_score_mat,          # modules x samples
  cnv_mat,                   # features x samples
  meth_mat,                  # features x samples (M-values)
  sample_anno,               # sample, patient, tissueSite

  module_feat = NULL,
  pc_space = c("all", "module"),

  n_pcs_max = 20L,
  pc_cumvar_target = NULL,
  min_pcs = 2L,
  k_pcs = 5L, # used only when pc_cumvar_target is NULL

  singular_tol = 1e-4,
  q_fdr = 0.05,
  min_delta_eff = 0.01,
  safety_margin = 8L
) {
  req_cols <- c("sample", "patient", "tissueSite")
  if (!all(req_cols %in% colnames(sample_anno))) {
    stop_quiet("sample_anno must contain columns: ", paste(req_cols, collapse = ", "))
  }
  if (!is.matrix(module_score_mat) || is.null(colnames(module_score_mat))) {
    stop_quiet("module_score_mat must be a matrix with colnames = sample IDs.")
  }
  if (!is.matrix(cnv_mat) || is.null(colnames(cnv_mat))) stop_quiet("cnv_mat must be matrix with colnames.")
  if (!is.matrix(meth_mat) || is.null(colnames(meth_mat))) stop_quiet("meth_mat must be matrix with colnames.")

  pc_space <- match.arg(pc_space)
  if (pc_space == "module" && is.null(module_feat)) {
    stop_quiet("pc_space = 'module' requires module_feat (named list or data.frame module/feature).")
  }

  n_pcs_max <- as.integer(n_pcs_max)
  if (!is.finite(n_pcs_max) || n_pcs_max < 1) stop_quiet("n_pcs_max must be a positive integer.")

  if (!is.null(pc_cumvar_target)) {
    pc_cumvar_target <- as.numeric(pc_cumvar_target)
    if (!is.finite(pc_cumvar_target) || pc_cumvar_target <= 0 || pc_cumvar_target > 1) {
      stop_quiet("pc_cumvar_target must be in (0, 1].")
    }
    min_pcs <- as.integer(min_pcs)
    if (!is.finite(min_pcs) || min_pcs < 1) stop_quiet("min_pcs must be a positive integer.")
  } else {
    k_pcs <- as.integer(k_pcs)
    if (!is.finite(k_pcs) || k_pcs < 1) stop_quiet("k_pcs must be a positive integer.")
  }

  samples_all <- colnames(module_score_mat)
  samples_overlap <- intersect(samples_all, intersect(colnames(cnv_mat), colnames(meth_mat)))
  if (length(samples_overlap) < 20) stop_quiet("Too few overlap samples: ", length(samples_overlap))

  anno0 <- sample_anno[match(samples_overlap, sample_anno$sample), , drop = FALSE]
  if (any(is.na(anno0$sample))) stop_quiet("Some overlap samples not found in sample_anno.")
  if (any(is.na(anno0$patient))) stop_quiet("Found NA patient IDs in overlap.")
  if (any(is.na(anno0$tissueSite))) stop_quiet("Found NA tissueSite in overlap.")

  # Global PCs only when pc_space == "all"
  pcs_cnv <- pcs_meth <- NULL
  pcs_cnv_obj <- pcs_meth_obj <- NULL

  if (pc_space == "all") {
    if (is.null(pc_cumvar_target)) {
      pcs_cnv_obj  <- compute_pcs(cnv_mat,  samples = samples_overlap,
                                  n_pcs_max = k_pcs, pc_cumvar_target = NULL)
      pcs_meth_obj <- compute_pcs(meth_mat, samples = samples_overlap,
                                  n_pcs_max = k_pcs, pc_cumvar_target = NULL)
    } else {
      pcs_cnv_obj  <- compute_pcs(cnv_mat,  samples = samples_overlap,
                                  n_pcs_max = n_pcs_max, pc_cumvar_target = pc_cumvar_target, min_pcs = min_pcs)
      pcs_meth_obj <- compute_pcs(meth_mat, samples = samples_overlap,
                                  n_pcs_max = n_pcs_max, pc_cumvar_target = pc_cumvar_target, min_pcs = min_pcs)
    }

    pcs_cnv  <- pcs_cnv_obj$scores
    pcs_meth <- pcs_meth_obj$scores
    colnames(pcs_cnv)  <- paste0("CNV_PC",  seq_len(ncol(pcs_cnv)))
    colnames(pcs_meth) <- paste0("METH_PC", seq_len(ncol(pcs_meth)))
  }

  modules <- rownames(module_score_mat)
  if (is.null(modules)) {
    modules <- paste0("Module_", seq_len(nrow(module_score_mat)))
    rownames(module_score_mat) <- modules
  }

  # ---------- main (sample-level) driver table ----------
  rows <- vector("list", length(modules))
  names(rows) <- modules

  for (i in seq_along(modules)) {
    m <- modules[i]

    # Create base_row FIRST (fixes base_row-before-defined bug)
    base_row <- data.frame(
      module = m,
      n = NA_integer_, n_site = NA_integer_, n_pat = NA_integer_,
      min_n_req = NA_integer_, min_n_pass = NA,

      eff_C_total = NA_real_, p_C_total = NA_real_,
      eff_M_total = NA_real_, p_M_total = NA_real_,
      eff_joint = NA_real_, p_joint = NA_real_,
      eff_C_given_M = NA_real_, p_C_given_M = NA_real_,
      eff_M_given_C = NA_real_, p_M_given_C = NA_real_,

      # Sensitivity LRT effect sizes on the same LR-based scale
      eff_C_no_site_adjustment = NA_real_, p_C_no_site_adjustment = NA_real_,
      eff_M_no_site_adjustment = NA_real_, p_M_no_site_adjustment = NA_real_,
      eff_site_total = NA_real_, p_site_total = NA_real_,
      eff_site_given_CNV_METH = NA_real_, p_site_given_CNV_METH = NA_real_,

      # Q3/Q4 estimands
      site_var_0 = NA_real_, site_var_C = NA_real_, site_var_M = NA_real_, site_var_B = NA_real_,
      prop_site_C_total = NA_real_, prop_site_M_total = NA_real_, prop_site_B_total = NA_real_,
      prop_site_C_given_M = NA_real_, prop_site_M_given_C = NA_real_,
      site_residual_after_joint = NA_real_,
      site_attn_CNV_total = NA_real_, site_attn_METH_total = NA_real_,
      site_attn_joint_total = NA_real_,

      pat_var_0 = NA_real_, pat_var_C = NA_real_, pat_var_M = NA_real_, pat_var_B = NA_real_,
      prop_pat_C_total = NA_real_, prop_pat_M_total = NA_real_, prop_pat_B_total = NA_real_,
      prop_pat_C_given_M = NA_real_, prop_pat_M_given_C = NA_real_,
      pat_residual_after_joint = NA_real_,

      # placeholders for FDR
      FDR_C_total = NA_real_, FDR_M_total = NA_real_, FDR_joint = NA_real_,
      FDR_C_given_M = NA_real_, FDR_M_given_C = NA_real_,

      driver = NA_character_,
      qc_label = NA_character_,  # QC_fail / ok / ok_singular / min_n_fail

      base_conv_ok = NA, cnv_conv_ok = NA, meth_conv_ok = NA, both_conv_ok = NA,
      base_singular = NA, cnv_singular = NA, meth_singular = NA, both_singular = NA,
      base_fit_ok = NA, both_fit_ok = NA,

      cnv_k_selected = NA_integer_,
      meth_k_selected = NA_integer_,

      stringsAsFactors = FALSE
    )

    df <- data.frame(
      sample = samples_overlap,
      score = as.numeric(module_score_mat[m, samples_overlap]),
      patient = anno0$patient,
      tissueSite = anno0$tissueSite,
      stringsAsFactors = FALSE
    )

    res <- NULL

    if (pc_space == "module") {
      feats_m_cnv  <- get_module_features(m, module_feat, rownames(cnv_mat))
      feats_m_meth <- get_module_features(m, module_feat, rownames(meth_mat))

      # Correct gating: both CNV and Meth need enough features
      if (length(feats_m_cnv) < 2 || length(feats_m_meth) < 2) {
        base_row$qc_label <- "QC_fail"
        base_row$driver <- "QC_fail"
        rows[[i]] <- base_row
        next
      }

      # Compute module-specific PCs
      if (is.null(pc_cumvar_target)) {
        pcs_cnv_obj_i  <- compute_pcs(cnv_mat,  samples = samples_overlap,
                                      n_pcs_max = k_pcs, features = feats_m_cnv,
                                      pc_cumvar_target = NULL)
        pcs_meth_obj_i <- compute_pcs(meth_mat, samples = samples_overlap,
                                      n_pcs_max = k_pcs, features = feats_m_meth,
                                      pc_cumvar_target = NULL)
      } else {
        pcs_cnv_obj_i  <- compute_pcs(cnv_mat,  samples = samples_overlap,
                                      n_pcs_max = n_pcs_max, features = feats_m_cnv,
                                      pc_cumvar_target = pc_cumvar_target, min_pcs = min_pcs)
        pcs_meth_obj_i <- compute_pcs(meth_mat, samples = samples_overlap,
                                      n_pcs_max = n_pcs_max, features = feats_m_meth,
                                      pc_cumvar_target = pc_cumvar_target, min_pcs = min_pcs)
      }

      pcs_cnv_i  <- pcs_cnv_obj_i$scores
      pcs_meth_i <- pcs_meth_obj_i$scores
      colnames(pcs_cnv_i)  <- paste0("CNV_PC",  seq_len(ncol(pcs_cnv_i)))
      colnames(pcs_meth_i) <- paste0("METH_PC", seq_len(ncol(pcs_meth_i)))

      base_row$cnv_k_selected  <- as.integer(pcs_cnv_obj_i$k_selected)
      base_row$meth_k_selected <- as.integer(pcs_meth_obj_i$k_selected)

      res <- fit_driver_models_one_module(
        df, pcs_cnv_i, pcs_meth_i,
        singular_tol = singular_tol,
        safety_margin = safety_margin
      )
    } else {
      res <- fit_driver_models_one_module(
        df, pcs_cnv, pcs_meth,
        singular_tol = singular_tol,
        safety_margin = safety_margin
      )
      if (!is.null(pcs_cnv_obj))  base_row$cnv_k_selected  <- as.integer(pcs_cnv_obj$k_selected)
      if (!is.null(pcs_meth_obj)) base_row$meth_k_selected <- as.integer(pcs_meth_obj$k_selected)
    }

    if (is.null(res)) {
      base_row$qc_label <- "QC_fail"
      base_row$driver <- "QC_fail"
      rows[[i]] <- base_row
      next
    }

    if (!is.null(res$qc_gate) && isFALSE(res$qc_gate$pass)) {
      base_row$min_n_req  <- as.integer(res$qc_gate$min_n_req)
      base_row$min_n_pass <- FALSE
      base_row$qc_label   <- "min_n_fail"
      base_row$driver     <- "none"
      rows[[i]] <- base_row
      next
    }

    if (is.null(res$qc) || is.null(res$qc$base) || is.null(res$qc$both)) {
      base_row$qc_label <- "QC_fail"
      base_row$driver <- "QC_fail"
      rows[[i]] <- base_row
      next
    }

    # populate stats
    base_row$n <- as.integer(res$n)
    base_row$n_site <- as.integer(res$n_site)
    base_row$n_pat <- as.integer(res$n_pat)
    base_row$min_n_req  <- as.integer(res$qc_gate$min_n_req)
    base_row$min_n_pass <- TRUE

    base_row$eff_C_total <- res$eff_C_total
    base_row$p_C_total   <- res$p_C_total
    base_row$eff_M_total <- res$eff_M_total
    base_row$p_M_total   <- res$p_M_total
    base_row$eff_joint   <- res$eff_joint
    base_row$p_joint     <- res$p_joint
    base_row$eff_C_given_M <- res$eff_C_given_M
    base_row$p_C_given_M   <- res$p_C_given_M
    base_row$eff_M_given_C <- res$eff_M_given_C
    base_row$p_M_given_C   <- res$p_M_given_C

    base_row$eff_C_no_site_adjustment <- res$eff_C_no_site_adjustment
    base_row$p_C_no_site_adjustment   <- res$p_C_no_site_adjustment
    base_row$eff_M_no_site_adjustment <- res$eff_M_no_site_adjustment
    base_row$p_M_no_site_adjustment   <- res$p_M_no_site_adjustment
    base_row$eff_site_total <- res$eff_site_total
    base_row$p_site_total   <- res$p_site_total
    base_row$eff_site_given_CNV_METH <- res$eff_site_given_CNV_METH
    base_row$p_site_given_CNV_METH   <- res$p_site_given_CNV_METH

    # per-model QC
    base_row$base_conv_ok <- res$qc$base$conv_ok
    base_row$cnv_conv_ok  <- res$qc$cnv$conv_ok
    base_row$meth_conv_ok <- res$qc$meth$conv_ok
    base_row$both_conv_ok <- res$qc$both$conv_ok

    base_row$base_singular <- res$qc$base$singular
    base_row$cnv_singular  <- res$qc$cnv$singular
    base_row$meth_singular <- res$qc$meth$singular
    base_row$both_singular <- res$qc$both$singular

    base_row$base_fit_ok <- isTRUE(res$qc$fits$base_fit_ok)
    base_row$both_fit_ok <- isTRUE(res$qc$fits$both_fit_ok)

    if (!is.null(res$q3q4)) {
      base_row$site_var_0 <- res$q3q4$site_var_0
      base_row$site_var_C <- res$q3q4$site_var_C
      base_row$site_var_M <- res$q3q4$site_var_M
      base_row$site_var_B <- res$q3q4$site_var_B

      base_row$prop_site_C_total <- res$q3q4$prop_site_C_total
      base_row$prop_site_M_total <- res$q3q4$prop_site_M_total
      base_row$prop_site_B_total <- res$q3q4$prop_site_B_total
      base_row$prop_site_C_given_M <- res$q3q4$prop_site_C_given_M
      base_row$prop_site_M_given_C <- res$q3q4$prop_site_M_given_C
      base_row$site_residual_after_joint <- res$q3q4$site_residual_after_joint

      # Reader-friendly aliases for manuscript/supplementary reporting
      base_row$site_attn_CNV_total   <- res$q3q4$prop_site_C_total
      base_row$site_attn_METH_total  <- res$q3q4$prop_site_M_total
      base_row$site_attn_joint_total <- res$q3q4$prop_site_B_total

      base_row$pat_var_0 <- res$q3q4$pat_var_0
      base_row$pat_var_C <- res$q3q4$pat_var_C
      base_row$pat_var_M <- res$q3q4$pat_var_M
      base_row$pat_var_B <- res$q3q4$pat_var_B

      base_row$prop_pat_C_total <- res$q3q4$prop_pat_C_total
      base_row$prop_pat_M_total <- res$q3q4$prop_pat_M_total
      base_row$prop_pat_B_total <- res$q3q4$prop_pat_B_total
      base_row$prop_pat_C_given_M <- res$q3q4$prop_pat_C_given_M
      base_row$prop_pat_M_given_C <- res$q3q4$prop_pat_M_given_C
      base_row$pat_residual_after_joint <- res$q3q4$pat_residual_after_joint
    }

    if (!isTRUE(base_row$base_fit_ok) || !isTRUE(base_row$both_fit_ok) ||
        !isTRUE(base_row$base_conv_ok) || !isTRUE(base_row$both_conv_ok)) {
      base_row$qc_label <- "QC_fail"
      base_row$driver <- "QC_fail"
    } else if (isTRUE(base_row$base_singular) || isTRUE(base_row$both_singular)) {
      base_row$qc_label <- "ok_singular"
      base_row$driver <- NA_character_
    } else {
      base_row$qc_label <- "ok"
      base_row$driver <- NA_character_
    }

    rows[[i]] <- base_row
  }

  out <- do.call(rbind, rows)

  # QC_fail => set tests to NA
  qc_fail <- out$qc_label %in% c("QC_fail")
  if (any(qc_fail, na.rm = TRUE)) {
    cols_na <- c("eff_C_total","p_C_total","eff_M_total","p_M_total",
                 "eff_joint","p_joint","eff_C_given_M","p_C_given_M",
                 "eff_M_given_C","p_M_given_C",
                 "eff_C_no_site_adjustment","p_C_no_site_adjustment",
                 "eff_M_no_site_adjustment","p_M_no_site_adjustment",
                 "eff_site_total","p_site_total",
                 "eff_site_given_CNV_METH","p_site_given_CNV_METH")
    for (cc in cols_na) out[[cc]][qc_fail] <- NA
  }

  # Multiple testing correction across modules
  out$FDR_C_given_M <- stats::p.adjust(out$p_C_given_M, method = "BH")
  out$FDR_M_given_C <- stats::p.adjust(out$p_M_given_C, method = "BH")
  out$FDR_joint     <- stats::p.adjust(out$p_joint, method = "BH")
  out$FDR_C_total   <- stats::p.adjust(out$p_C_total, method = "BH")
  out$FDR_M_total   <- stats::p.adjust(out$p_M_total, method = "BH")

  if (any(qc_fail, na.rm = TRUE)) {
    out$FDR_C_given_M[qc_fail] <- NA_real_
    out$FDR_M_given_C[qc_fail] <- NA_real_
    out$FDR_joint[qc_fail]     <- NA_real_
    out$FDR_C_total[qc_fail]   <- NA_real_
    out$FDR_M_total[qc_fail]   <- NA_real_
  }

  ok_for_label <- out$qc_label %in% c("ok", "ok_singular")
  if (any(ok_for_label, na.rm = TRUE)) {
    out$driver[ok_for_label] <- mapply(
      label_driver_fdr,
      FDR_C_given_M = out$FDR_C_given_M[ok_for_label],
      FDR_M_given_C = out$FDR_M_given_C[ok_for_label],
      FDR_joint     = out$FDR_joint[ok_for_label],
      eff_C_given_M = out$eff_C_given_M[ok_for_label],
      eff_M_given_C = out$eff_M_given_C[ok_for_label],
      MoreArgs = list(q = q_fdr, min_delta_eff = min_delta_eff),
      USE.NAMES = FALSE
    )
  }

  # ---- meta: guard global PC objects when in module mode ----
  meta_list <- list(
    n_overlap = length(samples_overlap),
    overlap_samples = samples_overlap,

    pc_space = pc_space,
    pca_mode = if (is.null(pc_cumvar_target)) "fixed_k" else "cumvar_target",
    k_pcs_fixed = if (is.null(pc_cumvar_target)) k_pcs else NA_integer_,
    n_pcs_max = n_pcs_max,
    pc_cumvar_target = pc_cumvar_target,
    min_pcs = min_pcs,

    q_fdr = q_fdr,
    min_delta_eff = min_delta_eff,
    singular_tol = singular_tol,
    safety_margin = safety_margin,
    min_n_rule = "n_pre > rank(fixed-effect design of joint model) + safety_margin"
  )

  if (pc_space == "all") {
    meta_list <- c(meta_list, list(
      cnv_k_selected = pcs_cnv_obj$k_selected,
      cnv_cumvar_at_k = pcs_cnv_obj$cumvar_at_k_selected,
      cnv_target_reached = pcs_cnv_obj$target_reached,

      meth_k_selected = pcs_meth_obj$k_selected,
      meth_cumvar_at_k = pcs_meth_obj$cumvar_at_k_selected,
      meth_target_reached = pcs_meth_obj$target_reached,

      cnv_pc_terms = colnames(pcs_cnv),
      meth_pc_terms = colnames(pcs_meth),

      cnv_pc_var_explained = pcs_cnv_obj$var_explained,
      cnv_pc_cumvar = pcs_cnv_obj$cumvar,

      meth_pc_var_explained = pcs_meth_obj$var_explained,
      meth_pc_cumvar = pcs_meth_obj$cumvar
    ))
  } else {
    meta_list <- c(meta_list, list(
      cnv_k_selected = NA_integer_,
      cnv_cumvar_at_k = NA_real_,
      cnv_target_reached = NA,
      meth_k_selected = NA_integer_,
      meth_cumvar_at_k = NA_real_,
      meth_target_reached = NA,
      cnv_pc_terms = NULL,
      meth_pc_terms = NULL,
      cnv_pc_var_explained = NULL,
      cnv_pc_cumvar = NULL,
      meth_pc_var_explained = NULL,
      meth_pc_cumvar = NULL
    ))
  }

  list(
    driver_table = out,
    meta = meta_list
  )
}
