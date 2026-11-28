# phase-by-site mixed models and inference.
suppressPackageStartupMessages({
    library(lme4)
    library(lmerTest)   # df methods for emmeans (Satterthwaite)
    library(emmeans)
    library(dplyr)
    library(tidyr)
    library(purrr)
    library(tibble)
  })

options(contrasts = c("contr.sum", "contr.poly"))

# =========================================================
# emmeans df method + limits
# =========================================================
emmeans::emm_options(
  lmer.df = "satterthwaite",
  pbkrtest.limit = 0,   # Satterthwaite setting; disable the KR path
  lmerTest.limit = 2e5
)

# =========================================================
# Helpers
# =========================================================
.safe_factor <- function(x) droplevels(factor(x))

.validate_levels <- function(x, allowed, varname) {
  xx <- as.character(x)
  bad <- setdiff(unique(xx[!is.na(xx)]), allowed)
  if (length(bad)) stop(sprintf("'%s' has unexpected values: %s",
      varname, paste(bad, collapse = ", ")))
  invisible(TRUE)
}

.set_levels <- function(dat,
  site_levels  = c("Adn","Ome","Per","Asc"),
  phase_levels = c("treatment-naïve","post-NACT","relapse")) {
  stopifnot(all(c("patient","tissueSite","treatmentPhase") %in% names(dat)))
  .validate_levels(dat$tissueSite, site_levels, "tissueSite")
  .validate_levels(dat$treatmentPhase, phase_levels, "treatmentPhase")

  dat$tissueSite     <- factor(as.character(dat$tissueSite),     levels = site_levels)
  dat$treatmentPhase <- factor(as.character(dat$treatmentPhase), levels = phase_levels)
  dat$patient        <- .safe_factor(dat$patient)
  dat
}

.sites_with_both_phases <- function(cell_counts_completed, lv, nmin_infer) {
  cell_counts_completed %>%
    filter(treatmentPhase %in% lv) %>%
    group_by(tissueSite) %>%
    summarise(ok = all(n >= nmin_infer), .groups = "drop") %>%
    filter(ok) %>%
    pull(tissueSite) %>%
    as.character()
}

.standardise_pcol <- function(df) {
  if ("p.value" %in% names(df)) return(df)
  if ("p.value." %in% names(df)) return(dplyr::rename(df, p.value = `p.value.`))
  if ("Pr(>|t|)" %in% names(df)) return(dplyr::rename(df, p.value = `Pr(>|t|)`))
  df
}

.rank_info_tbl <- function(fit, program) {
  X <- lme4::getME(fit, "X")
  X_rank <- qr(X)$rank
  X_p    <- ncol(X)
  tibble(
    program = program,
    X_rank = X_rank,
    X_p = X_p,
    rank_deficient = (X_rank < X_p),
    singular = lme4::isSingular(fit, tol = 1e-5)
  )
}

.fit_lmer <- function(formula, data, REML = FALSE,
  rank_check = c("drop", "stop")) {

  rank_check <- match.arg(rank_check)
  check_rankX <- if (rank_check == "drop") "message+drop.cols" else "stop.deficient"

  suppressMessages(
    lmer(
      formula, data = data, REML = REML,
      na.action = na.omit,
      control = lmerControl(
        optimizer = "bobyqa",
        optCtrl = list(maxfun = 2e5),
        check.rankX = check_rankX,
        check.conv.singular = "message"
      )
    )
  )
}

.lrt_tbl <- function(fit_small, fit_large, program, label) {
  a <- tryCatch(anova(fit_small, fit_large), error = function(e) NULL)
  if (is.null(a) || nrow(a) < 2) {
    return(tibble(program = program, test = label, df = NA_integer_, Chisq = NA_real_, p = NA_real_))
  }
  df2    <- suppressWarnings(a$Df[2])
  chisq2 <- suppressWarnings(a$Chisq[2])
  p2     <- suppressWarnings(a$`Pr(>Chisq)`[2])
  if (!is.finite(df2) || df2 <= 0) p2 <- NA_real_
  tibble(program = program, test = label, df = df2, Chisq = chisq2, p = p2)
}

.add_emm_ci <- function(x, level = 0.95) {
  # x is an emmGrid from contrast(), pairs(), etc.
  a <- .standardise_pcol(as.data.frame(x)) %>% as_tibble()
  b <- as.data.frame(confint(x, level = level)) %>% as_tibble()

  # Find common ID columns to join on (contrast labels, by-vars, etc.)
  key <- intersect(names(a), names(b))
  key <- setdiff(key, c("estimate","SE","df","t.ratio","p.value",
      "lower.CL","upper.CL"))

  if (length(key) == 0) {
    stop("No common key columns found to merge emmeans summary with confint().")
  }

  a %>%
    left_join(b %>% select(all_of(key), lower.CL, upper.CL), by = key)
}

.fit_one_program <- function(dat, score_col,
  phase_pairs = list(
    "treatment-naïve_vs_post-NACT" = c("treatment-naïve","post-NACT"),
    "treatment-naïve_vs_relapse" = c("treatment-naïve", "relapse"),
    "post-NACT_vs_relapse"         = c("post-NACT","relapse")
  ),
  site_levels  = c("Adn","Ome","Per","Asc"),
  phase_levels = c("treatment-naïve","post-NACT","relapse"),
  nmin_infer = 3,     # inference inclusion threshold
  nmin_report  = 3,     # reporting flag only
  keep_omnibus_lrt = TRUE) {

  stopifnot(all(c("patient","tissueSite","treatmentPhase", score_col) %in% names(dat)))

  df <- dat %>%
    transmute(
      patient,
      tissueSite     = factor(as.character(tissueSite),     levels = site_levels),
      treatmentPhase = factor(as.character(treatmentPhase), levels = phase_levels),
      score          = .data[[score_col]]
    ) %>%
    filter(is.finite(score)) %>%
    mutate(patient = .safe_factor(patient))

  # completed counts (structural zeros => n=0)
  cell_counts <- df %>%
    count(tissueSite, treatmentPhase, name = "n") %>%
    tidyr::complete(tissueSite, treatmentPhase = phase_levels, fill = list(n = 0)) %>%
    mutate(program = score_col)

  fit_full  <- .fit_lmer(score ~ tissueSite * treatmentPhase + (1|patient), data = df, REML = FALSE, rank_check = "drop")
  rank_info <- .rank_info_tbl(fit_full, score_col)
  fe_terms  <- names(lme4::fixef(fit_full))

  # omnibus LRTs (only meaningful if fixed-effect design is not rank-deficient)
  omnibus_lrt <- tibble()

  if (isTRUE(keep_omnibus_lrt)) {
    # Try to fit the full interaction model with stop.deficient
    fit_full_lrt <- tryCatch(
      .fit_lmer(score ~ tissueSite * treatmentPhase + (1|patient),
        data = df, REML = FALSE, rank_check = "stop"),
      error = function(e) NULL
    )

    if (is.null(fit_full_lrt)) {

      omnibus_lrt <- tibble(
        program = score_col,
        test    = c("Omnibus site main effect (LRT; additive)",
          "Omnibus phase main effect (LRT; additive)",
          "Omnibus sitexphase interaction (LRT)"),
        df = NA_integer_, Chisq = NA_real_, p = NA_real_,
        status = "skipped_nonestimable_full_model",
        reason = "Full interaction model not full-rank under stop.deficient; omnibus LRTs skipped."
      )

    } else {

      # Reduced models (all must also be full-rank to use LRTs)
      fit_noint <- .fit_lmer(score ~ tissueSite + treatmentPhase + (1|patient),
        data = df, REML = FALSE, rank_check = "stop")
      fit_nosite <- .fit_lmer(score ~ treatmentPhase + (1|patient),
        data = df, REML = FALSE, rank_check = "stop")
      fit_nophase <- .fit_lmer(score ~ tissueSite + (1|patient),
        data = df, REML = FALSE, rank_check = "stop")

      omnibus_lrt <- bind_rows(
        .lrt_tbl(fit_nosite,  fit_noint,    score_col, "Omnibus site main effect (LRT; additive)"),
        .lrt_tbl(fit_nophase, fit_noint,    score_col, "Omnibus phase main effect (LRT; additive)"),
        .lrt_tbl(fit_noint,   fit_full_lrt, score_col, "Omnibus sitexphase interaction (LRT)")
      ) %>%
        mutate(status = "ok", reason = NA_character_)
    }

  }

  # EMMs by site for reporting/plots 
  emm_site_phase <- emmeans(fit_full, ~ treatmentPhase | tissueSite, weights = "equal")
  emm_df <- as.data.frame(emm_site_phase) %>%
    as_tibble() %>%
    mutate(program = score_col)

  within_all <- list()
  between_all <- list()
  global_phase_all <- list()
  solid_vs_asc_all <- list()
  persolid_vs_asc_all <- list()
  within_diff_emm_all <- list()

  for (nm in names(phase_pairs)) {
    lv <- phase_pairs[[nm]]
    phase_A <- lv[1]
    phase_B <- lv[2]

    ok_sites0 <- .sites_with_both_phases(cell_counts, lv = lv, nmin_infer = nmin_infer)

    # pre-create empty outputs with status
    within_all[[nm]] <- tibble()
    between_all[[nm]] <- tibble()

    global_phase_all[[nm]] <- tibble(
      program = score_col, phase_comp = nm, phase_A = phase_A, phase_B = phase_B,
      n_sites = 0L,
      sites_used = NA_character_,
      estimate = NA_real_, SE = NA_real_, df = NA_real_, t = NA_real_, p.value = NA_real_,
      method = "equal-weight mean of within-site phase diffs (supported sites only; emmeans contrast)",
      status = "no_supported_sites",
      reason = sprintf("No sites with BOTH phases having n >= nmin_infer (%d)", nmin_infer)
    )

    solid_vs_asc_all[[nm]] <- tibble(
      program = score_col, phase_comp = nm, phase_A = phase_A, phase_B = phase_B,
      contrast_label = "mean(Adn,Ome,Per) - Asc",
      estimate = NA_real_, SE = NA_real_, df = NA_real_, t.ratio = NA_real_, p.value = NA_real_,
      lower.CL = NA_real_, upper.CL = NA_real_,
      status = "not_estimable",
      reason = NA_character_
    )

    persolid_vs_asc_all[[nm]] <- tibble(
      program = score_col, phase_comp = nm, phase_A = phase_A, phase_B = phase_B,
      contrast_label = NA_character_,
      estimate = NA_real_, SE = NA_real_, df = NA_real_, t.ratio = NA_real_, p.value = NA_real_,
      lower.CL = NA_real_, upper.CL = NA_real_,
      status = "not_estimable",
      reason = NA_character_
    )

    within_diff_emm_all[[nm]] <- tibble(
      program = score_col, phase_comp = nm, phase_A = phase_A, phase_B = phase_B,
      group = NA_character_,
      estimate = NA_real_, SE = NA_real_, df = NA_real_, t.ratio = NA_real_, p.value = NA_real_,
      lower.CL = NA_real_, upper.CL = NA_real_,
      status = "not_estimable",
      reason = NA_character_
    )

    if (length(ok_sites0) < 1) next

    # counts for reporting
    cell_counts_pair <- df %>%
      filter(treatmentPhase %in% lv) %>%
      count(tissueSite, treatmentPhase, name = "n") %>%
      tidyr::complete(tissueSite, treatmentPhase = lv, fill = list(n = 0))

    cnt_A <- cell_counts_pair %>% filter(treatmentPhase == phase_A) %>% select(tissueSite, n_A = n)
    cnt_B <- cell_counts_pair %>% filter(treatmentPhase == phase_B) %>% select(tissueSite, n_B = n)

    # EMMs restricted to supported sites + the two phases
    # ---- Pairwise refit: restrict to the two phases and candidate supported sites ----
    df_pair0 <- df %>%
      filter(treatmentPhase %in% lv, tissueSite %in% ok_sites0) %>%
      droplevels()

    df_pair0$treatmentPhase <- factor(df_pair0$treatmentPhase, levels = lv)

    # If nothing left (shouldn't happen if ok_sites0 computed correctly, but safe)
    if (nrow(df_pair0) == 0) next

    # Refit the 2-phase model for this pair (much less rank-deficiency)
    fit_pair <- tryCatch(
      .fit_lmer(score ~ tissueSite * treatmentPhase + (1|patient),
        data = df_pair0, REML = FALSE, rank_check = "drop"),
      error = function(e) NULL
    )
    if (is.null(fit_pair)) {
      global_phase_all[[nm]] <- global_phase_all[[nm]] %>%
        mutate(status = "fit_failed",
          reason = "Pairwise lmer fit failed.")
      next
    }
    # EMMs for this pair model
    emm_ps2 <- emmeans(
      fit_pair,
      ~ treatmentPhase | tissueSite,
      weights = "equal"
    )

    # within-site contrast: phase_A - phase_B
    within2 <- contrast(
      emm_ps2,
      method = list(phase_diff = c(1, -1)),
      by = "tissueSite",
      adjust = "none"
    )

    # drop non-estimable sites (now based on the pairwise model)
    within_raw <- .add_emm_ci(within2, level = 0.95)

    ok_sites <- within_raw %>%
      filter(is.finite(estimate), is.finite(SE)) %>%
      pull(tissueSite) %>% as.character() %>% unique()

    if (length(ok_sites) < 1) {
      global_phase_all[[nm]] <- global_phase_all[[nm]] %>%
        mutate(status = "no_estimable_within_site_contrasts",
          reason = "Within-site phase contrasts were non-estimable for all supported sites (pairwise refit).")
      next
    }

    # If estimability dropped some sites, refit again on estimable sites only (clean covariance)
    if (!setequal(ok_sites, ok_sites0)) {

      df_pair <- df %>%
        filter(treatmentPhase %in% lv, tissueSite %in% ok_sites) %>%
        droplevels()

      df_pair$treatmentPhase <- factor(df_pair$treatmentPhase, levels = lv)

      fit_pair <- tryCatch(
        .fit_lmer(score ~ tissueSite * treatmentPhase + (1|patient),
          data = df_pair, REML = FALSE, rank_check = "drop"),
        error = function(e) NULL
      )
      if (is.null(fit_pair)) {
        global_phase_all[[nm]] <- global_phase_all[[nm]] %>%
          mutate(status = "fit_failed",
            reason = "Pairwise lmer fit failed.")
        next
      }

      emm_ps2 <- emmeans(fit_pair, ~ treatmentPhase | tissueSite, weights = "equal")

      within2 <- contrast(
        emm_ps2,
        method = list(phase_diff = c(1, -1)),
        by = "tissueSite",
        adjust = "none"
      )

      within_raw <- .add_emm_ci(within2, level = 0.95)
    }

    within_df <- within_raw %>%
      mutate(
        program = score_col,
        phase_comp = nm,
        phase_A = phase_A,
        phase_B = phase_B
      ) %>%
      left_join(cnt_A, by = "tissueSite") %>%
      left_join(cnt_B, by = "tissueSite") %>%
      mutate(
        min_n = pmin(n_A, n_B),
        low_n = (min_n < nmin_report)
      ) %>%
      filter(is.finite(estimate), is.finite(SE))

    within_all[[nm]] <- within_df

    # ---- Solid (Adn/Ome/Per) mean vs Asc contrast on within-site phase diffs ----
    site_order <- within_raw %>%
      filter(is.finite(estimate), is.finite(SE)) %>%
      pull(tissueSite) %>%
      as.character() %>%
      unique()

    k <- length(site_order)
    w_global <- setNames(rep(1 / k, k), site_order)

    need <- c("Adn","Ome","Per","Asc")
    if (all(need %in% site_order)) {

      w <- setNames(rep(0, k), site_order)
      w[c("Adn","Ome","Per")] <-  1/3
      w["Asc"]               <- -1

      solid_vs_asc <- contrast(
        within2,
        method = list(solid_mean_minus_asc = unname(w[site_order])),
        by = NULL,
        adjust = "none"
      )

      solid_vs_asc_all[[nm]] <- .add_emm_ci(solid_vs_asc, level = 0.95) %>%
        mutate(
          program = score_col,
          phase_comp = nm,
          phase_A = phase_A,
          phase_B = phase_B,
          contrast_label = "mean(Adn,Ome,Per) - Asc",
          status = "ok",
          reason = NA_character_
        )

    } else {
      solid_vs_asc_all[[nm]] <- solid_vs_asc_all[[nm]] %>%
        mutate(
          status = "not_estimable",
          reason = sprintf("Need Adn,Ome,Per,Asc within-site contrasts; have: %s",
            paste(site_order, collapse = ","))
        )
    }

    # ---- Each solid site vs Asc on within-site diffs ----
    if ("Asc" %in% site_order) {
      solids <- intersect(c("Adn","Ome","Per"), site_order)

      if (length(solids) > 0) {
        contrast_list <- list()

        for (s in solids) {
          w <- setNames(rep(0, k), site_order)
          w[s]   <-  1
          w["Asc"] <- -1
          contrast_list[[paste0(s, " - Asc")]] <- unname(w[site_order])
        }

        persolid_vs_asc <- contrast(within2, method = contrast_list, by = NULL, adjust = "none")

        persolid_vs_asc_all[[nm]] <- .add_emm_ci(persolid_vs_asc, level = 0.95) %>%
          mutate(
            program = score_col,
            phase_comp = nm,
            phase_A = phase_A,
            phase_B = phase_B,
            contrast_label = as.character(contrast),
            status = "ok",
            reason = NA_character_
          )

      } else {
        persolid_vs_asc_all[[nm]] <- persolid_vs_asc_all[[nm]] %>%
          mutate(
            status = "not_estimable",
            reason = sprintf("No solid sites among Adn/Ome/Per in supported sites; have: %s",
              paste(site_order, collapse = ","))
          )
      }
    } else {
      persolid_vs_asc_all[[nm]] <- persolid_vs_asc_all[[nm]] %>%
        mutate(
          status = "not_estimable",
          reason = sprintf("Asc not in supported sites; have: %s", paste(site_order, collapse = ","))
        )
    }

    # ---- EMMs (linear functions) of within-site diffs: SolidMean and Asc ----
    if (all(need %in% site_order)) {

      w_solid <- setNames(rep(0, k), site_order)
      w_solid[c("Adn","Ome","Per")] <- 1/3

      w_asc <- setNames(rep(0, k), site_order)
      w_asc["Asc"] <- 1

      emm_within_groups <- contrast(
        within2,
        method = list(
          SolidMean = unname(w_solid[site_order]),
          Asc       = unname(w_asc[site_order])
        ),
        by = NULL,
        adjust = "none"
      )

      within_diff_emm_all[[nm]] <- .add_emm_ci(emm_within_groups, level = 0.95) %>%
        mutate(
          program = score_col,
          phase_comp = nm,
          phase_A = phase_A,
          phase_B = phase_B,
          group = as.character(contrast),
          status = "ok",
          reason = NA_character_
        ) #%>%

    } else {
      within_diff_emm_all[[nm]] <- within_diff_emm_all[[nm]] %>%
        mutate(
          status = "not_estimable",
          reason = sprintf("Need Adn,Ome,Per,Asc within-site contrasts; have: %s",
            paste(site_order, collapse = ","))
        )
    }

    # ---- Global phase effect ----
    global_con <- contrast(
      within2,
      method = list(global_avg = unname(w_global[site_order])),
      by = NULL,
      adjust = "none"
    )

    gdf <- .add_emm_ci(global_con, level = 0.95) %>%
      transmute(
        program = score_col,
        phase_comp = nm,
        phase_A = phase_A,
        phase_B = phase_B,
        n_sites = k,
        sites_used = paste(site_order, collapse = ";"),
        estimate = estimate,
        SE = SE,
        df = if ("df" %in% names(.)) df else NA_real_,
        t = t.ratio,
        p.value = p.value,
        lower.CL = lower.CL,
        upper.CL = upper.CL,
        method = "equal-weight mean of within-site phase diffs (supported sites only; emmeans contrast)",
        status = "ok",
        reason = NA_character_
      )

    global_phase_all[[nm]] <- gdf

    # ---- Site-dependent phase effect: DoD between sites ----
    if (k < 2) {
      between_all[[nm]] <- tibble(
        program = score_col, phase_comp = nm, phase_A = phase_A, phase_B = phase_B,
        estimate = NA_real_, SE = NA_real_, df = NA_real_, t.ratio = NA_real_, p.value = NA_real_,
        contrast = NA_character_, site1 = NA_character_, site2 = NA_character_,
        status = "no_site_dependence_possible",
        reason = "Need >=2 supported sites with estimable within-site contrasts."
      )
      next
    }

    between2 <- pairs(within2, by = NULL, adjust = "none")

    between_df <- .add_emm_ci(between2, level = 0.95) %>%
      mutate(
        program = score_col,
        phase_comp = nm,
        phase_A = phase_A,
        phase_B = phase_B,
        status = "ok",
        reason = NA_character_
      ) %>%
      tidyr::extract(
        contrast,
        into = c("site1", "site2"),
        regex = "^\\s*(.*?)\\s*-\\s*(.*?)\\s*$",
        remove = FALSE
      ) %>%
      mutate(
        site1 = sub("^\\s*phase_diff\\s+", "", site1),
        site2 = sub("^\\s*phase_diff\\s+", "", site2)
      ) %>%
      left_join(cnt_A, by = c("site1" = "tissueSite")) %>% rename(n_A_site1 = n_A) %>%
      left_join(cnt_B, by = c("site1" = "tissueSite")) %>% rename(n_B_site1 = n_B) %>%
      left_join(cnt_A, by = c("site2" = "tissueSite")) %>% rename(n_A_site2 = n_A) %>%
      left_join(cnt_B, by = c("site2" = "tissueSite")) %>% rename(n_B_site2 = n_B) %>%
      mutate(
        min_n_site1 = pmin(n_A_site1, n_B_site1),
        min_n_site2 = pmin(n_A_site2, n_B_site2),
        min_n_pair  = pmin(min_n_site1, min_n_site2),
        low_n_pair  = (min_n_pair < nmin_report)
      ) %>%
      filter(is.finite(estimate), is.finite(SE))

    between_all[[nm]] <- between_df
  }

  list(
    fit_full = fit_full,
    rank_info = rank_info,
    fe_terms = fe_terms,
    cell_counts = cell_counts,
    emm = emm_df,

    within_site_phase_diffs = within_all,
    global_phase_effect = global_phase_all,
    site_dependent_phase_effect = between_all,

    solid_vs_asc = solid_vs_asc_all,
    persolid_vs_asc = persolid_vs_asc_all,
    within_diff_emm = within_diff_emm_all,
    omnibus_lrt = omnibus_lrt
  )
}

run_phase_site_inference <- function(df,
  score_cols,
  site_levels  = c("Adn","Ome","Per","Asc"),
  phase_levels = c("treatment-naïve","post-NACT","relapse"),
  phase_pairs = list(
    "post-NACT_vs_treatment-naïve" = c("post-NACT","treatment-naïve"),
    "relapse_vs_treatment-naïve"   = c("relapse","treatment-naïve"),
    "relapse_vs_post-NACT"         = c("relapse","post-NACT")
  ),
  nmin_infer = 3,
  nmin_report  = 3,
  keep_omnibus_lrt = TRUE) {

  stopifnot(all(c("patient","tissueSite","treatmentPhase") %in% names(df)))
  stopifnot(all(score_cols %in% names(df)))

  # enforce factor levels once
  dat <- df %>%
    select(patient, tissueSite, treatmentPhase, all_of(score_cols)) %>%
    .set_levels(site_levels = site_levels, phase_levels = phase_levels)

  res <- purrr::map(score_cols, ~ .fit_one_program(
      dat = dat,
      score_col = .x,
      phase_pairs = phase_pairs,
      site_levels = site_levels,
      phase_levels = phase_levels,
      nmin_infer = nmin_infer,
      nmin_report  = nmin_report,
      keep_omnibus_lrt = keep_omnibus_lrt
    ))
  names(res) <- score_cols

  # ------------------------
  # PRIMARY tables
  # ------------------------
  within_all <- bind_rows(lapply(names(res), function(pr) {
        tl <- res[[pr]]$within_site_phase_diffs
        bind_rows(lapply(names(tl), function(nm) tl[[nm]]))
      }))

  # Within-site FDR: adjust across programs within each (phase_comp, tissueSite)
  if (nrow(within_all) > 0 && "p.value" %in% names(within_all)) {
    within_all <- within_all %>%
      group_by(phase_comp, tissueSite) %>%
      mutate(
        FDR = {
          ptmp <- p.value
          p.adj <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          p.adj[ok] <- p.adjust(ptmp[ok], method = "BH")
          p.adj
        }
      ) %>%
      ungroup()

  }

  global_phase_all <- bind_rows(lapply(names(res), function(pr) {
        tl <- res[[pr]]$global_phase_effect
        bind_rows(lapply(names(tl), function(nm) tl[[nm]]))
      }))

  # global FDR
  if (nrow(global_phase_all) > 0 && "p.value" %in% names(global_phase_all)) {
    global_phase_all <- global_phase_all %>%
      group_by(phase_comp) %>%
      mutate(
        FDR = {
          ptmp <- ifelse(status == "ok", p.value, NA_real_)
          p.adj <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          p.adj[ok] <- p.adjust(ptmp[ok], method = "BH")
          p.adj
        }
      ) %>%
      ungroup()
  }

  between_all <- bind_rows(lapply(names(res), function(pr) {
        tl <- res[[pr]]$site_dependent_phase_effect
        bind_rows(lapply(names(tl), function(nm) tl[[nm]]))
      }))

  # DoD FDR:
  # adjust across ALL (program x contrast) tests within each phase_comp
  if (nrow(between_all) > 0 && "p.value" %in% names(between_all)) {
    between_all <- between_all %>%
      group_by(phase_comp) %>%
      mutate(
        FDR = {
          ptmp <- ifelse(status == "ok", p.value, NA_real_)
          p.adj <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          p.adj[ok] <- p.adjust(ptmp[ok], method = "BH")
          p.adj
        }
      ) %>%
      ungroup()
  }

  # ------------------------
  # Diagnostics
  # ------------------------
  emm_all <- bind_rows(lapply(res, `[[`, "emm"))
  cell_counts_all <- bind_rows(lapply(res, `[[`, "cell_counts"))
  rank_info_all <- bind_rows(lapply(res, `[[`, "rank_info"))
  fe_terms_all <- bind_rows(lapply(names(res), function(pr) {
        tibble(program = pr, fe_terms = paste(res[[pr]]$fe_terms, collapse = "; "))
      }))

  solid_vs_asc_all <- bind_rows(lapply(names(res), function(pr) {
        tl <- res[[pr]]$solid_vs_asc
        bind_rows(lapply(names(tl), function(nm) tl[[nm]]))
      }))

  # FDR across programs within each phase_comp (valid tests only)
  if (nrow(solid_vs_asc_all) > 0 && "p.value" %in% names(solid_vs_asc_all)) {
    solid_vs_asc_all <- solid_vs_asc_all %>%
      group_by(phase_comp) %>%
      mutate(
        FDR = {
          ptmp <- ifelse(status == "ok", p.value, NA_real_)
          p.adj <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          p.adj[ok] <- p.adjust(ptmp[ok], method = "BH")
          p.adj
        }
      ) %>%
      ungroup()
  }

  # ------------------------
  # persolid_vs_asc (Adn-Asc, Ome-Asc, Per-Asc on within-site diffs)
  # ------------------------
  persolid_vs_asc_all <- bind_rows(lapply(names(res), function(pr) {
        tl <- res[[pr]]$persolid_vs_asc
        bind_rows(lapply(names(tl), function(nm) tl[[nm]]))
      }))

  if (nrow(persolid_vs_asc_all) > 0 && "p.value" %in% names(persolid_vs_asc_all)) {
    persolid_vs_asc_all <- persolid_vs_asc_all %>%
      group_by(phase_comp) %>%
      mutate(
        FDR = {
          ptmp <- ifelse(status == "ok", p.value, NA_real_)
          p.adj <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          p.adj[ok] <- p.adjust(ptmp[ok], method = "BH")
          p.adj
        }
      ) %>%
      ungroup()
  }

  # ------------------------
  # within_diff_emm (SolidMean and Asc EMMs of within-site diffs)
  # ------------------------
  within_diff_emm_all <- bind_rows(lapply(names(res), function(pr) {
        tl <- res[[pr]]$within_diff_emm
        bind_rows(lapply(names(tl), function(nm) tl[[nm]]))
      }))

  # Optional FDR: adjust across programs within each (phase_comp, group)
  if (nrow(within_diff_emm_all) > 0 && "p.value" %in% names(within_diff_emm_all)) {
    within_diff_emm_all <- within_diff_emm_all %>%
      group_by(phase_comp, group) %>%
      mutate(
        FDR = {
          ptmp <- ifelse(status == "ok", p.value, NA_real_)
          p.adj <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          p.adj[ok] <- p.adjust(ptmp[ok], method = "BH")
          p.adj
        }
      ) %>%
      ungroup()
  }

  omnibus_lrt_all <- bind_rows(lapply(res, `[[`, "omnibus_lrt"))
  if (nrow(omnibus_lrt_all) > 0) {
    omnibus_lrt_all <- omnibus_lrt_all %>%
      mutate(
        FDR = {
          ptmp <- ifelse(status == "ok", p, NA_real_)
          out <- rep(NA_real_, length(ptmp))
          ok <- is.finite(ptmp)
          out[ok] <- p.adjust(ptmp[ok], method = "BH")
          out
        }
      )
  }

  list(
    results = res,

    # Phase-effect summaries
    global_phase_effect = global_phase_all,          # averaged across supported sites
    within_site_phase_effect = within_all,           # site-specific phase contrasts
    site_dependent_phase_effect = between_all,       # DoD contrasts

    # Model outputs / diagnostics
    emm_all = emm_all,
    cell_counts_all = cell_counts_all,
    rank_info_all = rank_info_all,
    fe_terms_all = fe_terms_all,
    omnibus_lrt_all = omnibus_lrt_all,
    solid_vs_asc = solid_vs_asc_all,

    # Ascites contrasts and group-level summaries
    solid_vs_asc = solid_vs_asc_all,
    persolid_vs_asc  = persolid_vs_asc_all,
    within_diff_emm = within_diff_emm_all,

    nmin_infer = nmin_infer,
    nmin_report  = nmin_report,
    phase_pairs  = phase_pairs,
    site_levels  = site_levels,
    phase_levels = phase_levels

  )
}
