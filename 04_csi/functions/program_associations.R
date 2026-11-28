# Program associations and patient bootstrap. 

## ---------------- Drivers -----------------------------------------------------
# Stronger boundary detector (eps=1e-4, variance guard)
is_boundary_heavy <- function(y, eps = 1e-4, min_unique = 6, max_prop_01 = 0.10){
  y <- as.numeric(y[is.finite(y)])
  if (!length(y)) return(TRUE)
  prop01 <- mean(y <= eps | y >= 1 - eps)
  v <- stats::var(y)
  (prop01 > max_prop_01) || (length(unique(round(y, 6))) < min_unique) || (!is.finite(v) || v < 1e-5)
}
# Stronger clip for SV input to beta
smithson <- function(y) smithson_verkuilen(clip01(y, 1e-4))
logit_clip <- function(p, eps = 1e-5) qlogis(pmin(pmax(p, eps), 1 - eps))
inv_logit  <- function(eta) plogis(eta)

collapse_source_site <- function(meta, site_source, feat_regex, covars=character()){
  require_cols(meta, c("patient","site"), "meta")
  feats <- grep(feat_regex, names(meta), value=TRUE)
  if (!length(feats)) stop("No driver features match '", feat_regex, "'.")

  need <- unique(c("patient", "site", covars, feats))
  X0 <- meta %>%
    dplyr::filter(site == site_source) %>%
    dplyr::select(dplyr::any_of(need))
  if (!nrow(X0)) stop("No rows for site=", site_source)

  ## Summarise feature/covariate values per patient at the source site.
  num_cols <- setdiff(names(X0)[vapply(X0, is.numeric, TRUE)], c("patient", "site"))
  oth_cols <- setdiff(names(X0), c("patient", "site", num_cols))

  mode_value <- function(x){
    x <- x[!is.na(x)]
    if (!length(x)) return(NA)
    ux <- unique(x)
    ux[which.max(tabulate(match(x, ux)))]
  }

  Xc <- X0 %>%
    dplyr::group_by(patient) %>%
    dplyr::summarise(
      dplyr::across(dplyr::all_of(num_cols), ~ median(.x, na.rm=TRUE)),
      dplyr::across(dplyr::all_of(oth_cols), mode_value),
      .groups="drop"
    )

  for (cc in intersect(oth_cols, names(Xc))) {
    if (is.character(Xc[[cc]]) || is.factor(Xc[[cc]])) {
      lv <- unique(Xc[[cc]][!is.na(Xc[[cc]])])
      if (length(lv) >= 2 && length(lv) <= 15) Xc[[cc]] <- factor(Xc[[cc]])
      else Xc[[cc]] <- NULL
    }
  }
  Xc
}

fit_drivers <- function(meta, y_tbl, site_source="Adn",
  feat_regex="^C[0-9]+_", covars=character(),
  engine=c("beta","quasi"), min_n=40L,
  feature_subset=NULL){

  engine <- match.arg(engine)
  require_cols(y_tbl, c("patient","Y"), "y_tbl")

  muffle_betareg_opt_warnings <- function(expr){
    withCallingHandlers(
      expr,
      warning = function(w){
        msg <- conditionMessage(w)
        if (grepl("optimization failed to converge", msg, fixed = TRUE)) {
          invokeRestart("muffleWarning")
        }
      }
    )
  }

  compute_ame <- function(pred_fun, df){
    df1 <- df; df1$feat_z <- df1$feat_z + 1  # +1 SD
    mu0 <- as.numeric(pred_fun(df))
    mu1 <- as.numeric(pred_fun(df1))
    mean(mu1 - mu0, na.rm=TRUE)
  }

  Xp <- collapse_source_site(meta, site_source, feat_regex, covars)
  dat0 <- dplyr::inner_join(y_tbl, Xp, by="patient") %>% tidyr::drop_na(Y)
  if (!nrow(dat0) || isTRUE(all.equal(sd(dat0$Y, na.rm=TRUE), 0))) return(tibble::tibble())

  feats <- grep(feat_regex, names(dat0), value=TRUE)
  if (!is.null(feature_subset)) feats <- intersect(feats, feature_subset)
  if (!length(feats)) stop("No driver features matched '", feat_regex, "' at site=", site_source,
    if (!is.null(feature_subset)) " after applying feature_subset." else ".")

  out <- purrr::map_dfr(feats, function(f){

      df <- dat0 %>%
        dplyr::transmute(
          patient, Y,
          feat = .data[[f]],
          dplyr::across(all_of(present(covars, dat0)), identity)
        ) %>% tidyr::drop_na(feat, Y)

      n_eff <- dplyr::n_distinct(df$patient)
      if (n_eff < min_n) return(NULL)
      if (sd(df$Y, na.rm=TRUE) < 1e-6) return(NULL)

      df <- dplyr::mutate(
        df,
        feat_z = Zsd(feat),
        Yc     = clip01(Y, 1e-6),
        Yb     = smithson(clip01(Y, 1e-6))   # stronger clip path into SV
      )

      covs <- present(covars, df); rhs <- paste(c("feat_z", covs), collapse=" + ")
      engine_use <- engine
      # Skip beta entirely when outcome is boundary-heavy or near-constant
      if (engine == "beta" && is_boundary_heavy(df$Y)) engine_use <- "quasi"

      ## QUASI (hardened) -----------------------------------------------------
      quasi_path <- function(tag="quasi"){
        df$Yc <- pmin(pmax(df$Yc, 1e-5), 1 - 1e-5)
        form  <- as.formula(paste("Yc ~", rhs))
        use_brglm <- requireNamespace("brglm2", quietly = TRUE)

        fit <- try(
          glm(form, data=df,
            family = quasibinomial("logit"),
            method = if (use_brglm) brglm2::brglmFit else "glm.fit",
            control = glm.control(maxit = 2000, epsilon = 1e-10)),
          silent = TRUE
        )
        if (inherits(fit, "try-error") || !isTRUE(fit$converged)) {
          fit <- try(
            glm(form, data=df,
              family = quasibinomial("logit"),
              control = glm.control(maxit = 5000, epsilon = 1e-12)),
            silent = TRUE
          )
        }
        if (inherits(fit, "try-error") || !isTRUE(fit$converged)) return(NULL)

        V  <- tryCatch(sandwich::vcovHC(fit, type="HC3"), error=function(e) vcov(fit))
        ct <- lmtest::coeftest(fit, vcov.=V)
        if (!"feat_z" %in% rownames(ct)) return(NULL)

        est <- unname(ct["feat_z","Estimate"]); se <- unname(ct["feat_z","Std. Error"])
        p   <- unname(ct["feat_z","Pr(>|z|)"])
        ame <- compute_ame(function(newd) predict(fit, newdata=newd, type="response"), df)
        r2  <- suppressWarnings(as.numeric(DescTools::PseudoR2(fit, which="McFadden"))); if (!is.finite(r2)) r2 <- NA_real_

        tibble::tibble(
          feature=f, engine=if (tag=="quasi" && requireNamespace("brglm2", quietly=TRUE)) "quasi(brglm2)" else tag,
          effect_logit=est, se=se, p_primary=p, AME_per1SD=as.numeric(ame),
          n_patients=n_eff, R2_McFadden=r2
        )
      }

      ## BETA -----------------------------------------------------------------
      if (engine_use == "beta") {
        fit_beta <- try(
          muffle_betareg_opt_warnings(
            betareg::betareg(
              as.formula(paste("Yb ~", rhs)), data=df,
              type = "BR",
              control = betareg::betareg.control(maxit = 5000, reltol = 1e-12)
            )
          ),
          silent = TRUE
        )
        beta_ok <- FALSE
        if (!inherits(fit_beta, "try-error")) {
          beta_ok <- isTRUE(fit_beta$converged)
          if (beta_ok) {
            co <- tryCatch(coef(fit_beta), error=function(e) NA)
            pr <- tryCatch(predict(fit_beta, type="response"), error=function(e) NA)
            beta_ok <- all(is.finite(unlist(co))) && all(is.finite(pr))
          }
        }
        if (beta_ok) {
          V  <- tryCatch(sandwich::vcovHC(fit_beta, type="HC2"), error=function(e) vcov(fit_beta))
          ct <- lmtest::coeftest(fit_beta, vcov.=V)
          if (!"feat_z" %in% rownames(ct)) return(NULL)
          est <- unname(ct["feat_z","Estimate"]); se <- unname(ct["feat_z","Std. Error"])
          p   <- unname(ct["feat_z","Pr(>|z|)"])

          n_eff_beta <- sum(is.finite(df$Y))  # effective n used by model/data
          pred_beta <- function(newd){
            mu_t <- as.numeric(predict(fit_beta, newdata=newd, type="response"))
            inv_smithson(mu_t, n_eff_beta)  # back-transform to original Y scale
          }
          ame <- compute_ame(pred_beta, df)
          r2  <- suppressWarnings(as.numeric(DescTools::PseudoR2(fit_beta, which="McFadden"))); if (!is.finite(r2)) r2 <- NA_real_

          return(tibble::tibble(
              feature=f, engine="beta",
              effect_logit=est, se=se, p_primary=p, AME_per1SD=as.numeric(ame),
              n_patients=n_eff, R2_McFadden=r2
            ))
        } else {
          res_q <- quasi_path("beta→quasi")
          if (!is.null(res_q)) return(res_q)
        }
      }

      ## FINAL FALLBACK: OLS on logit(Y) + HC3 --------------------------------
      eta   <- logit_clip(df$Yc, eps = 1e-5)
      formL <- as.formula(paste("eta ~", rhs))
      fitL  <- try(lm(formL, data = cbind(df, eta = eta)), silent = TRUE)
      if (inherits(fitL, "try-error")) return(NULL)
      VL  <- tryCatch(sandwich::vcovHC(fitL, type="HC3"), error=function(e) vcov(fitL))
      ctL <- lmtest::coeftest(fitL, vcov.=VL); if (!"feat_z" %in% rownames(ctL)) return(NULL)
      est <- unname(ctL["feat_z","Estimate"]); se <- unname(ctL["feat_z","Std. Error"]); p <- unname(ctL["feat_z","Pr(>|t|)"])
      pred_lm <- function(newd){ inv_logit(as.numeric(predict(fitL, newdata=newd, type="response"))) }
      ame <- compute_ame(pred_lm, df)
      r2  <- tryCatch(summary(fitL)$r.squared, error = function(e) NA_real_); if (!is.finite(r2)) r2 <- NA_real_
      tibble::tibble(feature=f, engine="ols-logit", effect_logit=est, se=se, p_primary=p,
        AME_per1SD=as.numeric(ame), n_patients=n_eff, R2_McFadden=r2)
    })

  if (!nrow(out)) return(out)
  if (!"p_primary" %in% names(out)) out$p_primary <- NA_real_
  if (!"p_part1"   %in% names(out)) out$p_part1   <- NA_real_
  out$FDR <- p.adjust(dplyr::coalesce(out$p_primary, out$p_part1), method="BH")
  out
}

bootstrap_drivers <- function(B=400, seed=1, meta, y_tbl, ...,
  parallel=FALSE, workers=NULL){
  pats_all <- unique(y_tbl$patient)

  one_boot <- function(b){
    boot_ids <- sample(pats_all, replace=TRUE)

    y_b <- dplyr::inner_join(
      tibble::tibble(patient=boot_ids, .rid=seq_along(boot_ids)),
      y_tbl, by="patient", multiple="all"
    ) %>%
      dplyr::arrange(.rid) %>%
      dplyr::select(-.rid)

    res_b <- fit_drivers(meta, y_b, ...)

    if (!nrow(res_b)) {
      return(tibble::tibble(
          .boot = b,
          feature = character(),
          engine = character(),
          p_use = numeric(),
          AME = numeric()
        ))
    }

    if (!"p_primary"        %in% names(res_b)) res_b$p_primary        <- NA_real_
    if (!"p_part1"          %in% names(res_b)) res_b$p_part1          <- NA_real_
    if (!"AME_per1SD"       %in% names(res_b)) res_b$AME_per1SD       <- NA_real_
    if (!"AME_per1SD_part1" %in% names(res_b)) res_b$AME_per1SD_part1 <- NA_real_

    res_b %>%
      dplyr::mutate(
        p_use = dplyr::coalesce(.data[["p_primary"]], .data[["p_part1"]]),
        AME   = dplyr::coalesce(.data[["AME_per1SD"]], .data[["AME_per1SD_part1"]]),
        .boot = b
      ) %>%
      dplyr::select(.boot, feature, engine, p_use, AME)
  }

  if (isTRUE(parallel)) {
    if (!requireNamespace("future", quietly=TRUE) || !requireNamespace("furrr", quietly=TRUE)) {
      warning("parallel=TRUE requested, but future/furrr is not installed; falling back to sequential bootstrap.")
    } else {
      if (is.null(workers)) workers <- max(1L, parallel::detectCores(logical=FALSE) - 1L)

      old_plan <- future::plan()
      on.exit(future::plan(old_plan), add=TRUE)
      future::plan(future::multisession, workers=workers)

      out <- furrr::future_map_dfr(
        seq_len(B), one_boot,
        .options = furrr::furrr_options(
          seed = seed,
          packages = c("dplyr","tidyr","purrr","stringr","tibble",
            "lmtest","sandwich","DescTools","betareg","MASS")
        )
      )
      attr(out, "B") <- B
      attr(out, "boot_ids") <- seq_len(B)
      return(out)
    }
  }

  set.seed(seed)
  out <- purrr::map_dfr(seq_len(B), one_boot)
  attr(out, "B") <- B
  attr(out, "boot_ids") <- seq_len(B)
  out
}

summarise_boot <- function(res_main, res_boot){
  if (is.null(res_main) || !nrow(res_main)) return(res_main)

  B_total <- attr(res_boot, "B") %||% NA_integer_

  if (is.null(res_boot) || !nrow(res_boot)) {
    if (!is.finite(B_total)) B_total <- NA_integer_

    return(
      res_main %>%
        dplyr::mutate(
          AME_lo = NA_real_,
          AME_hi = NA_real_,
          sel_freq_raw = 0,
          sel_freq_fdr = 0,
          sel_freq_top10 = 0,
          boot_fit_n = 0L,
          boot_B_total = B_total
        )
    )
  }

  need <- c(".boot","feature","engine","p_use","AME")
  miss <- setdiff(need, names(res_boot))
  if (length(miss)) stop("summarise_boot(): res_boot missing columns: ", paste(miss, collapse=", "))

  if (!is.finite(B_total)) B_total <- dplyr::n_distinct(res_boot$.boot)

  sel <- res_boot %>%
    dplyr::group_by(.boot) %>%
    dplyr::mutate(
      p_use_clean = ifelse(is.finite(p_use), p_use, NA_real_),
      sel_BH_10 = p.adjust(p_use_clean, method = "BH") < 0.10,
      sel_p_05  = p_use_clean < 0.05,
      rank_p    = rank(p_use_clean, ties.method = "min", na.last = "keep"),
      top10     = rank_p <= 10
    ) %>%
    dplyr::ungroup()

  agg <- sel %>%
    dplyr::group_by(feature) %>%
    dplyr::summarise(
      AME_lo = if (all(!is.finite(AME))) NA_real_ else as.numeric(quantile(AME, 0.025, na.rm=TRUE)),
      AME_hi = if (all(!is.finite(AME))) NA_real_ else as.numeric(quantile(AME, 0.975, na.rm=TRUE)),

      ## Denominator is all requested bootstrap iterations.
      sel_freq_raw   = sum(sel_p_05,  na.rm=TRUE) / B_total,
      sel_freq_fdr   = sum(sel_BH_10, na.rm=TRUE) / B_total,
      sel_freq_top10 = sum(top10,     na.rm=TRUE) / B_total,

      boot_fit_n = dplyr::n_distinct(.boot),
      boot_B_total = B_total,
      .groups="drop"
    )

  dplyr::left_join(res_main, agg, by="feature") %>%
    dplyr::mutate(
      sel_freq_raw   = dplyr::coalesce(sel_freq_raw, 0),
      sel_freq_fdr   = dplyr::coalesce(sel_freq_fdr, 0),
      sel_freq_top10 = dplyr::coalesce(sel_freq_top10, 0),
      boot_fit_n     = dplyr::coalesce(boot_fit_n, 0L),
      boot_B_total   = dplyr::coalesce(boot_B_total, B_total)
    )
}

