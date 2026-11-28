# variance decomposition and site EMM calculations.
library(lme4)
library(lmerTest)
library(emmeans)
library(dplyr)
library(tidyr)
library(performance)

options(contrasts = c("contr.sum", "contr.poly"))

qprobs <- c(`2.5%` = 0.025, `50%` = 0.5, `97.5%` = 0.975)

safe_var <- function(x){
  x <- as.numeric(x); x <- x[is.finite(x)]
  if (length(unique(x)) < 2) 0 else stats::var(x)
}

ci_percentile <- function(p) unname(quantile(p, qprobs, na.rm = TRUE))

ci_basic <- function(p, p_hat) {
  q <- unname(quantile(p, c(.025,.975), na.rm = TRUE))
  c(2*p_hat - q[2], p_hat, 2*p_hat - q[1]) # includes p_hat by construction
}

ci_logit_percentile <- function(p) {
  p <- pmax(pmin(p, 1-1e-9), 1e-9)
  plogis(unname(quantile(qlogis(p), qprobs, na.rm = TRUE)))
}

analyze_module <- function(dat,
  test_rand_effect = TRUE,  # ranova() test for (1|patient)
  do_boot = TRUE,           # enable bootstrap for CIs
  boot_n = 2000, seed = 1,  
  boot_parallel = "no") {

  dat <- dat %>%
    mutate(patient = factor(patient),
      tissueSite = droplevels(factor(tissueSite)))
  stopifnot(all(c("score","patient","tissueSite") %in% names(dat)))

  ## Fit (REML for variance components)
  fit_REML <- lmer(score ~ tissueSite + (1|patient), data = dat, REML = TRUE)

  ## Fixed-effect test for tissueSite (ML comparison)
  fit_ML       <- update(fit_REML, REML = FALSE)
  fit_no_ts_ML <- lmer(score ~ (1|patient), data = dat, REML = FALSE)
  lrt_tissueSite <- anova(fit_no_ts_ML, fit_ML)

  ## ranova() test for (1|patient)
  ranova_patient <- if (test_rand_effect) try(lmerTest::ranova(fit_REML), silent = TRUE) else NULL

  ## Variance components (REML)
  vc <- as.data.frame(VarCorr(fit_REML))
  v_pat <- vc$vcov[vc$grp=="patient"  & vc$var1=="(Intercept)"]
  v_res <- vc$vcov[vc$grp=="Residual"]

  ## Fixed-effect variance: sample-weighted vs balanced (equal-n EMMs)
  v_fix_sw  <- safe_var(predict(fit_REML, re.form = NA))                # as-sampled
  emm_ts    <- emmeans(fit_REML, ~ tissueSite, weights = "equal")
  v_fix_bal <- safe_var(as.numeric(as.data.frame(emm_ts)$emmean))       # equal-n across sites

  ## Matched totals & proportions
  v_tot_sw  <- v_fix_sw  + v_pat + v_res
  v_tot_bal <- v_fix_bal + v_pat + v_res

  parts_sw <- tibble(
    view     = "sample_weighted",
    part     = c("tissueSite_fixed","patient_RE","residual"),
    var_comp = c(v_fix_sw, v_pat, v_res)
  ) |>
    mutate(totvar = v_tot_sw,
      prop   = var_comp / totvar)

  parts_bal <- tibble(
    view     = "balanced_equal_n",
    part     = c("tissueSite_fixed_bal","patient_RE","residual"),
    var_comp = c(v_fix_bal, v_pat, v_res)
  ) |>
    mutate(totvar = v_tot_bal,
      prop   = var_comp / totvar)

  parts <- bind_rows(parts_sw, parts_bal)

  ## ICC (conditional on tissueSite)
  ICC <- v_pat / (v_pat + v_res)

  ## Semi-partial ΔR² (use ML fits for comparability)
  r2_full      <- performance::r2_nakagawa(fit_ML)
  R2_marg_full <- r2_full$R2_marginal
  R2_cond_full <- r2_full$R2_conditional
  r2_no_ts     <- performance::r2_nakagawa(fit_no_ts_ML)
  delta_R2_site    <- R2_marg_full - r2_no_ts$R2_marginal
  delta_R2_patient <- R2_cond_full - R2_marg_full
  delta_r2 <- tibble(
    term    = c("tissueSite_fixed","patient_RE"),
    deltaR2 = c(delta_R2_site, delta_R2_patient),
    R2_marginal_full    = R2_marg_full,
    R2_conditional_full = R2_cond_full
  )

  ## EMMs & pairwise contrasts for tissueSite
  emm_df <- as.data.frame(emm_ts)
  ctrst  <- contrast(emm_ts, method = "revpairwise", adjust = "BH") %>% summary(infer = TRUE)

  ## ---- Parametric bootstrap (unconditional; use.u = FALSE) ----
  boot <- NULL
  if (do_boot) {
    set.seed(seed)

    vc_fun <- function(fit) {
      vc <- as.data.frame(VarCorr(fit))
      v_pat <- vc$vcov[vc$grp=="patient" & vc$var1=="(Intercept)"]
      v_res <- vc$vcov[vc$grp=="Residual"]
      v_fix_sw  <- safe_var(predict(fit, re.form = NA))
      emm_ts    <- emmeans(fit, ~ tissueSite, weights = "equal")
      v_fix_bal <- safe_var(as.numeric(as.data.frame(emm_ts)$emmean))
      c(v_fix_sw = v_fix_sw, v_fix_bal = v_fix_bal, v_pat = v_pat, v_res = v_res)
    }

    b <- bootMer(fit_REML, vc_fun,
      nsim = boot_n,
      use.u = FALSE,            
      type = "parametric",
      parallel = boot_parallel)

    draws <- as.data.frame(b$t)
    names(draws) <- c("v_fix_sw","v_fix_bal","v_pat","v_res")
    draws$tot_sw  <- draws$v_fix_sw  + draws$v_pat + draws$v_res
    draws$tot_bal <- draws$v_fix_bal + draws$v_pat + draws$v_res
    draws$prop_site_sw  <- draws$v_fix_sw  / draws$tot_sw
    draws$prop_pat_sw   <- draws$v_pat     / draws$tot_sw
    draws$prop_site_bal <- draws$v_fix_bal / draws$tot_bal
    draws$prop_pat_bal  <- draws$v_pat     / draws$tot_bal

    # REML point proportions (balanced view) from this same fit
    p_site_hat <- v_fix_bal / (v_fix_bal + v_pat + v_res)
    p_pat_hat  <- v_pat     / (v_fix_bal + v_pat + v_res)

    # CI bundles for proportions (balanced view)
    site_pct   <- ci_percentile(draws$prop_site_bal)
    site_basic <- ci_basic(draws$prop_site_bal, p_site_hat)
    site_logit <- ci_logit_percentile(draws$prop_site_bal)

    pat_pct    <- ci_percentile(draws$prop_pat_bal)
    pat_basic  <- ci_basic(draws$prop_pat_bal,  p_pat_hat)
    pat_logit  <- ci_logit_percentile(draws$prop_pat_bal)

    # Also keep variance quantiles if needed
    var_q <- sapply(draws[, c("v_fix_sw","v_fix_bal","v_pat","v_res"), drop = FALSE],
      function(x) unname(quantile(x, qprobs, na.rm = TRUE)))

    boot <- list(
      draws = draws,
      var_q = var_q,
      # generic proportion quantiles (percentile) for both views
      prop_q = sapply(draws[, c("prop_site_sw","prop_pat_sw","prop_site_bal","prop_pat_bal"), drop = FALSE],
        function(x) unname(quantile(x, qprobs, na.rm = TRUE))),
      # CI sets anchored to REML point for the balanced view
      prop_balanced = list(
        point      = c(site = p_site_hat, patient = p_pat_hat),
        percentile = list(site = site_pct,   patient = pat_pct),
        basic      = list(site = site_basic, patient = pat_basic),
        logit_pct  = list(site = site_logit, patient = pat_logit)
      )
    )
  }

  list(
    fit = fit_REML,
    parts = parts,
    ICC = ICC,
    lrt_tissueSite = lrt_tissueSite,
    ranova_patient = ranova_patient,
    delta_r2 = delta_r2,
    emmeans = emm_df,
    contrasts = ctrst,
    boot = boot
  )
}

variance_partition_modules <- function(S.melt,
  test_rand_effect = TRUE,
  do_boot = TRUE,
  boot_n = 2000, seed = 1, boot_parallel = "no") {
  stopifnot(all(c("module","patient","tissueSite","score") %in% names(S.melt)))
  modules <- levels(factor(S.melt$module))

  res_list <- vector("list", length(modules)); names(res_list) <- modules
  for (m in modules) {
    datm <- subset(S.melt, module == m, drop = FALSE)
    outm <- analyze_module(datm, test_rand_effect = test_rand_effect,
      do_boot = do_boot, boot_n = boot_n, seed = seed,
      boot_parallel = boot_parallel)
    outm$parts     <- mutate(outm$parts, module = m, .before = 1)
    outm$emmeans   <- mutate(outm$emmeans, module = m, .before = 1)
    outm$contrasts <- mutate(outm$contrasts, module = m, .before = 1)
    outm$delta_r2  <- mutate(outm$delta_r2, module = m, .before = 1)
    res_list[[m]]  <- outm
  }

  list(
    results_per_module = res_list,
    parts       = bind_rows(lapply(res_list, `[[`, "parts")),
    emmeans     = bind_rows(lapply(res_list, `[[`, "emmeans")),
    contrasts   = bind_rows(lapply(res_list, `[[`, "contrasts")),
    delta_r2    = bind_rows(lapply(res_list, `[[`, "delta_r2")),
    meta        = tibble(module = modules,
      ICC = sapply(res_list, `[[`, "ICC"))
  )
}
