#!/usr/bin/env Rscript


## =========================
##  Libraries
## =========================
suppressPackageStartupMessages({
  library(lme4)
  library(lmerTest)
  library(dplyr)
})

## =========================
##  Helpers
## =========================

.clean_meta <- function(df){
  df <- droplevels(as.data.frame(df))
  df$batch          <- factor(df$batch)
  df$tissueSite     <- factor(df$tissueSite)
  df$treatmentPhase <- factor(df$treatmentPhase)
  df$patient        <- factor(df$patient)
  df
}

# Likelihood-ratio p-value for 'batch' (ML fit), safe fallback when lmerTest isn't used
.get_p_batch_lrt <- function(data, form_full, form_red){
  full_ml <- tryCatch(
    lme4::lmer(form_full, data = data, REML = FALSE,
               control = lme4::lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=1e5))),
    error = function(e) NULL
  )
  red_ml  <- tryCatch(
    lme4::lmer(form_red,  data = data, REML = FALSE,
               control = lme4::lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=1e5))),
    error = function(e) NULL
  )
  if (is.null(full_ml) || is.null(red_ml)) return(NA_real_)
  aa <- tryCatch(anova(red_ml, full_ml), error = function(e) NULL)
  if (is.null(aa)) return(NA_real_)
  # last row compares reduced vs full
  p <- suppressWarnings(aa$`Pr(>Chisq)`[nrow(aa)])
  if (length(p) == 0) NA_real_ else as.numeric(p)
}

get_p_batch <- function(fit_reml, data, form_full, form_red){

  if (requireNamespace("lmerTest", quietly = TRUE)) {
    aa <- tryCatch(
      lmerTest::anova(fit_reml),
      error = function(e) NULL
    )

    if (!is.null(aa) && "batch" %in% rownames(aa)) {
      p <- suppressWarnings(aa["batch", "Pr(>F)"])

      if (!is.null(p) && is.finite(p)) {
        return(list(
          p = as.numeric(p),
          method = "Satterthwaite"
        ))
      }
    }
  }

  p <- .get_p_batch_lrt(data, form_full, form_red)

  list(
    p = p,
    method = "LRT"
  )
}

# Nakagawa marginal R^2 for Gaussian LMMs
r2_marginal_lmm_manual <- function(fit) {
  X    <- lme4::getME(fit, "X")
  beta <- lme4::fixef(fit)
  if (is.null(beta) || is.null(X)) return(NA_real_)
  var_f <- stats::var(as.numeric(X %*% beta))  # intercept contributes 0 variance

  vc <- lme4::VarCorr(fit)
  var_re <- if (length(vc)) {
    sum(vapply(vc, function(x){
      sd <- attr(x, "stddev"); sum(sd^2)  # sum diagonal variances for each RE term
    }, numeric(1)))
  } else 0

  sigma2 <- stats::sigma(fit)^2  # residual variance (stats::sigma works for lmerMod)
  denom  <- var_f + var_re + sigma2
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  var_f / denom
}

# ΔR^2 for 'batch'
delta_R2_batch_point <- function(form_full, form_red, data){
  fit_full <- tryCatch(
    lme4::lmer(form_full, data = data, REML = TRUE,
               control = lme4::lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=1e5))),
    error = function(e) NULL
  )
  fit_red  <- tryCatch(
    lme4::lmer(form_red,  data = data, REML = TRUE,
               control = lme4::lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=1e5))),
    error = function(e) NULL
  )
  if (is.null(fit_full) || is.null(fit_red)) return(NA_real_)

  r2_full <- r2_marginal_lmm_manual(fit_full)
  r2_red  <- r2_marginal_lmm_manual(fit_red)
  if (!is.finite(r2_full) || !is.finite(r2_red)) return(NA_real_)
  pmax(r2_full - r2_red, 0)  # clamp tiny negatives
}

## =========================
##  Bootstrap (stratified by batch), target B successes
## =========================

boot_delta_R2_batch <- function(form_full, form_red, data, B = NULL, seed = 123L,
                                verbose = TRUE, max_mult = 10L) {
  df <- .clean_meta(data)

  # Point estimate (full dataset)
  est <- delta_R2_batch_point(form_full, form_red, df)
  if (is.null(B) || B < 2) {
    if (verbose) message("[boot] B is NULL/<2 → no CI")
    return(list(estimate = est, CI = c(NA_real_, NA_real_), n_success = 0L))
  }

  # Stratify patient resampling by batch to preserve ≥2 batch levels
  pats_df <- unique(df[, c("patient","batch")], incomparables = FALSE)
  pats_df <- pats_df[order(pats_df$batch, pats_df$patient), , drop = FALSE]  # deterministic order
  strata  <- split(pats_df$patient, pats_df$batch, drop = TRUE)

  set.seed(as.integer(seed))
  deltas      <- numeric(B); deltas[] <- NA_real_
  successes   <- 0L
  attempts    <- 0L
  max_attempt <- as.integer(max_mult) * as.integer(B)

  # Identify multi-level fixed effects in the full data; guards enforce ≥2 levels in resamples
  need_batch      <- nlevels(df$batch) > 1L
  need_tissue     <- nlevels(df$tissueSite) > 1L
  need_phase      <- nlevels(df$treatmentPhase) > 1L

  while (successes < B && attempts < max_attempt) {
    attempts <- attempts + 1L

    # draw patients within each batch stratum with replacement
    samp_pat <- unlist(lapply(strata, function(v) if (length(v)) sample(v, length(v), TRUE) else character()), use.names = FALSE)
    idx  <- unlist(lapply(samp_pat, function(p) which(df$patient == p)), use.names = FALSE)
    df_b <- droplevels(df[idx, , drop = FALSE])

    # Guards: require ≥2 levels in each fixed factor that is multi-level in the full data
    if (need_batch  && nlevels(df_b$batch)          < 2L) next
    if (need_tissue && nlevels(df_b$tissueSite)     < 2L) next
    if (need_phase  && nlevels(df_b$treatmentPhase) < 2L) next

    dR2 <- delta_R2_batch_point(form_full, form_red, df_b)
    if (!is.finite(dR2)) next

    successes <- successes + 1L
    deltas[successes] <- dR2
  }

  if (verbose) message("[boot] target B = ", B, ", successes = ", successes, "/", attempts)

  CI <- if (successes >= 2L) as.numeric(quantile(deltas[seq_len(successes)], c(0.025, 0.975)))
        else c(NA_real_, NA_real_)
  list(estimate = est, CI = CI, n_success = successes)
}

## =========================
##  Fitters (pooled & per-phase)
## =========================

# POOLED: score ~ batch + tissueSite + treatmentPhase + (1|patient)
fit_one_pooled <- function(score, meta, B = NULL, seed = 12345L, verbose = TRUE){
  df <- .clean_meta(cbind(meta, score = as.numeric(score)))
  if (nlevels(df$batch) < 2L) {
    if (verbose) message("[pooled] only one batch level → NA")
    return(tibble(p_batch = NA_real_, R2_batch = NA_real_, R2_CI_low = NA_real_,
                  R2_CI_high = NA_real_, isSingular = NA, conv = "Only one batch in pooled data"))
  }

  form_full <- reformulate(c("batch","tissueSite","treatmentPhase","(1|patient)"), response = "score")
  form_red  <- reformulate(c("tissueSite","treatmentPhase","(1|patient)"),        response = "score")
  environment(form_full) <- baseenv()
  environment(form_red)  <- baseenv()

  # REML fit (for p via lmerTest if available)
  fit <- lme4::lmer(form_full, data = df, REML = TRUE,
                    control = lme4::lmerControl(optimizer="bobyqa", optCtrl=list(maxfun=1e5)))

  ptest <- get_p_batch(fit, df, form_full, form_red)

  p_batch  <- ptest$p
  p_method <- ptest$method

  bd <- boot_delta_R2_batch(form_full, form_red, df, B = B, seed = seed, verbose = verbose)

  tibble(
    p_batch    = p_batch,
    p_method   = p_method,
    R2_batch   = bd$estimate,
    R2_CI_low  = bd$CI[1],
    R2_CI_high = bd$CI[2],
    isSingular = lme4::isSingular(fit),
    conv       = if (length(fit@optinfo$conv$lme4$messages))
                   paste(fit@optinfo$conv$lme4$messages, collapse="; ") else ""
  )

}

## =========================
##  Matrix wrappers
## =========================

# Run pooled test over all columns of S (n samples x k components)
test_batch_matrix_pooled <- function(S, meta, id_prefix = "Comp", B = NULL, seed = 12345L, verbose = TRUE){
  stopifnot(nrow(S) == nrow(meta))
  res <- vector("list", ncol(S))
  for (j in seq_len(ncol(S))) {
    out <- fit_one_pooled(S[, j], meta, B = B, seed = seed, verbose = verbose)
    out$feature_id <- sprintf("%s_%d", id_prefix, j)
    res[[j]] <- out
  }
  ans <- dplyr::bind_rows(res) |> dplyr::relocate(feature_id)
  if (!"p_batch" %in% names(ans)) ans$p_batch <- NA_real_  
  ans |> dplyr::mutate(FDR_batch = p.adjust(p_batch, method = "BH"))
}
