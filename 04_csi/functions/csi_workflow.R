# CSI runner, outcome cache and leave-one-component-out sensitivity.

run_lomo_csi_sensitivity <- function(meta, base_res,
  source_site="Adn", mode=c("any","edge"), target_site=NULL,
  direction=c("out","in"),
  feat_regex_sim="^C[0-9]+$", sim_method=c("pearson","cosine"),
  feat_regex_drivers="^C[0-9]+_", covars=character(),
  engine=c("beta","quasi"), min_n=40L,
  csi_prior_mode_pairwise="uniform", csi_prior_blend_alpha=0.5,
  csi_max_p=150, csi_post_temp=1.8,
  sig_fdr=0.10, sig_p=0.05,
  B_lomo_boot=0L, seed_lomo_boot=119,
  OUTDIR="out"){
  mode <- match.arg(mode); direction <- match.arg(direction)
  sim_method <- match.arg(sim_method); engine <- match.arg(engine)
  if (is.null(base_res) || !nrow(base_res)) return(tibble())

  ## Make downstream LOMO summaries robust to engine-specific columns.
  if (!"p_primary" %in% names(base_res)) base_res$p_primary <- NA_real_
  if (!"p_part1" %in% names(base_res)) base_res$p_part1 <- NA_real_
  if (!"AME_per1SD" %in% names(base_res)) base_res$AME_per1SD <- NA_real_
  if (!"AME_per1SD_part1" %in% names(base_res)) base_res$AME_per1SD_part1 <- NA_real_
  if (!"effect_logit" %in% names(base_res)) base_res$effect_logit <- NA_real_
  if (!"FDR" %in% names(base_res)) base_res$FDR <- p.adjust(dplyr::coalesce(base_res$p_primary, base_res$p_part1), method="BH")

  p_use <- dplyr::coalesce(base_res$p_primary, base_res$p_part1)
  sig_tbl <- base_res %>%
    dplyr::mutate(.p_use_lomo_screen = p_use,
      module_id = module_id_from_feature(feature)) %>%
    dplyr::filter(is.finite(.p_use_lomo_screen),
      (.data$FDR < sig_fdr | .data$.p_use_lomo_screen < sig_p),
      !is.na(module_id)) %>%
    dplyr::distinct(feature, module_id, .keep_all=TRUE)
  if (!nrow(sig_tbl)) return(tibble())
  message("LOMO CSI sensitivity: ", dplyr::n_distinct(sig_tbl$module_id),
    " significant module(s); ", nrow(sig_tbl), " significant feature(s).")

  out_rows <- purrr::pmap_dfr(
    list(sig_tbl$feature, sig_tbl$module_id),
    function(feature_i, module_i){
      excl <- module_exclude_regex(module_i)
      lomo_dir <- file.path(OUTDIR, paste0("lomo_CSI_exclude_", module_i, "__test_", feature_i))
      dir.create(lomo_dir, recursive=TRUE, showWarnings=FALSE)

      SIM_lomo <- build_site_similarity_LOO(meta, feat_regex=feat_regex_sim,
        method=sim_method, exclude_regex=excl)
      y_lomo <- make_csi_outcome(SIM_lomo, meta,
        source_site=source_site, mode=mode, target_site=target_site,
        direction=direction,
        csi_prior_mode_pairwise=csi_prior_mode_pairwise,
        csi_prior_blend_alpha=csi_prior_blend_alpha,
        csi_max_p=csi_max_p, csi_post_temp=csi_post_temp,
        csi_feat_regex=feat_regex_sim,
        csi_exclude_regex=excl,
        outdir=lomo_dir)
      y_tbl_lomo <- y_lomo$dat
      if (!nrow(y_tbl_lomo) || dplyr::n_distinct(y_tbl_lomo$patient) < min_n) return(NULL)
      readr::write_csv(y_tbl_lomo, file.path(lomo_dir, "per_patient_CSI_LOMO.csv"))

      main_lomo <- fit_drivers(meta, y_tbl_lomo, site_source=source_site,
        feat_regex=feat_regex_drivers, covars=covars,
        engine=engine, min_n=min_n,
        feature_subset=feature_i)
      if (!nrow(main_lomo)) return(NULL)
      if (B_lomo_boot > 0) {
        boot_lomo <- bootstrap_drivers(B=B_lomo_boot, seed=seed_lomo_boot,
          meta=meta, y_tbl=y_tbl_lomo,
          site_source=source_site,
          feat_regex=feat_regex_drivers,
          covars=covars, engine=engine, min_n=min_n,
          feature_subset=feature_i)
        main_lomo <- summarise_boot(main_lomo, boot_lomo)
      }
      main_lomo %>%
        dplyr::mutate(
          lomo_module_excluded = module_i,
          lomo_exclude_regex = excl,
          lomo_feature_tested = feature_i,
          B_lomo_boot = B_lomo_boot
        )
    }
  )
  if (nrow(out_rows)) {
    if (!"p_primary" %in% names(out_rows)) out_rows$p_primary <- NA_real_
    if (!"p_part1" %in% names(out_rows)) out_rows$p_part1 <- NA_real_
    if (!"AME_per1SD" %in% names(out_rows)) out_rows$AME_per1SD <- NA_real_
    if (!"AME_per1SD_part1" %in% names(out_rows)) out_rows$AME_per1SD_part1 <- NA_real_
    if (!"effect_logit" %in% names(out_rows)) out_rows$effect_logit <- NA_real_

    out_rows <- out_rows %>%
      dplyr::mutate(source_site=source_site, mode=mode, direction=direction,
        target_site=ifelse(mode=="edge", target_site, NA_character_),
        outcome_variant="CSI_LOMO") %>%
      dplyr::left_join(
        base_res %>%
          dplyr::mutate(
            full_p_use = dplyr::coalesce(.data[["p_primary"]], .data[["p_part1"]]),
            full_AME_per1SD = dplyr::coalesce(.data[["AME_per1SD"]], .data[["AME_per1SD_part1"]])
          ) %>%
          dplyr::select(feature, full_effect_logit = effect_logit,
            full_AME_per1SD, full_p_use, full_FDR = FDR),
        by="feature"
      ) %>%
      dplyr::mutate(
        lomo_p_use = dplyr::coalesce(.data[["p_primary"]], .data[["p_part1"]]),
        lomo_AME_per1SD = dplyr::coalesce(.data[["AME_per1SD"]], .data[["AME_per1SD_part1"]]),
        same_direction_logit =
        is.finite(effect_logit) &
        is.finite(full_effect_logit) &
        sign(effect_logit) == sign(full_effect_logit),
        same_direction_AME =
        is.finite(lomo_AME_per1SD) &
        is.finite(full_AME_per1SD) &
        sign(lomo_AME_per1SD) == sign(full_AME_per1SD),
        AME_retention = abs(lomo_AME_per1SD) / pmax(abs(full_AME_per1SD), 1e-12),
        LOMO_supported = same_direction_AME & is.finite(AME_retention) & AME_retention >= 0.5
      )

    readr::write_csv(out_rows, file.path(OUTDIR, "drivers_CSI_LOMO_sensitivity.csv"))
  }
  out_rows
}


safe_cache_component <- function(x){
  x <- as.character(x)
  x[is.na(x) | !nzchar(x)] <- "NA"
  x <- gsub("[^A-Za-z0-9._-]+", "-", x)
  x <- gsub("-+", "-", x)
  x
}

outcome_cache_files <- function(OUTDIR, source_site, mode, target_site=NULL,
  direction=NULL,
  feat_regex_sim=NULL,
  sim_method=NULL,
  csi_prior_mode_pairwise=NULL,
  csi_prior_blend_alpha=NULL,
  csi_max_p=NULL,
  csi_post_temp=NULL){
  outcome <- "CSI"
  target_part <- if (mode == "edge") target_site else "any"

  parts <- c(
    outcome    = outcome,
    source     = source_site,
    mode       = mode,
    target     = target_part,
    direction  = direction %||% "NA",
    sim_method = sim_method %||% "NA",
    feat_sim   = feat_regex_sim %||% "NA"
  )

  if (outcome == "CSI") {
    parts <- c(parts,
      csi_prior_mode_pairwise = csi_prior_mode_pairwise %||% "NA",
      csi_prior_blend_alpha   = csi_prior_blend_alpha %||% "NA",
      csi_max_p               = csi_max_p %||% "NA",
      csi_post_temp           = csi_post_temp %||% "NA"
    )
  }

  key <- paste(paste0(names(parts), "-", safe_cache_component(parts)), collapse="__")

  list(
    per_patient = file.path(OUTDIR, sprintf("per_patient__%s.csv", key)),
    per_edge    = file.path(OUTDIR, sprintf("per_edge__%s.csv", key)),
    manifest    = file.path(OUTDIR, sprintf("outcome_cache_manifest__%s.txt", key))
  )
}
read_outcome_cache <- function(cache_files){
  if (!file.exists(cache_files$per_patient)) return(NULL)
  y_tbl <- suppressMessages(readr::read_csv(cache_files$per_patient, show_col_types=FALSE))
  per_edge <- if (file.exists(cache_files$per_edge)) {
    suppressMessages(readr::read_csv(cache_files$per_edge, show_col_types=FALSE))
  } else {
    tibble::tibble()
  }
  list(dat=y_tbl, per_edge=per_edge)
}

run_csi <- function(meta,
  source_site="Adn", mode=c("any","edge"), target_site=NULL,
  direction=c("out","in"),
  feat_regex_sim="^C[0-9]+$", sim_method=c("pearson","cosine"),
  feat_regex_drivers="^C[0-9]+_", covars=character(),
  engine=c("beta","quasi"), min_n=40L,
  B_boot=600, seed_boot=17,
  # Unified tCSI controls:
  csi_prior_mode_pairwise="uniform", csi_prior_blend_alpha=0.5, csi_max_p=150,
  csi_post_temp=1.8,
  run_lomo_for_sig_csi=TRUE, lomo_sig_fdr=0.10, lomo_sig_p=0.05,
  B_lomo_boot=0L, seed_lomo_boot=119,
  use_outcome_cache=TRUE, overwrite_outcome_cache=TRUE,
  bootstrap_parallel=FALSE, bootstrap_workers=NULL,
  OUTDIR="out"){

  mode <- match.arg(mode); direction <- match.arg(direction)
  sim_method <- match.arg(sim_method); engine <- match.arg(engine)
  outcome <- "CSI"

  require_cols(meta, c("patient","site"), "meta")
  dir.create(OUTDIR, recursive=TRUE, showWarnings=FALSE)

  RNGkind("L'Ecuyer-CMRG"); set.seed(101)

  meta_for_outcome <- meta

  cache_files <- outcome_cache_files(
    OUTDIR = OUTDIR,
    source_site = source_site,
    mode = mode,
    target_site = target_site,
    direction = direction,
    feat_regex_sim = feat_regex_sim,
    sim_method = sim_method,
    csi_prior_mode_pairwise = csi_prior_mode_pairwise,
    csi_prior_blend_alpha = csi_prior_blend_alpha,
    csi_max_p = csi_max_p,
    csi_post_temp = csi_post_temp
  )
  y <- NULL
  if (isTRUE(use_outcome_cache) && !isTRUE(overwrite_outcome_cache)) {
    y <- read_outcome_cache(cache_files)
    if (!is.null(y)) message("Using cached outcome: ", cache_files$per_patient)
  }

  if (is.null(y)) {
    SIM <- build_site_similarity_LOO(meta, feat_regex=feat_regex_sim, method=sim_method, exclude_regex=NULL)

    # Coverage & per-patient usable edge counts
    try(readr::write_csv(
        SIM %>% dplyr::group_by(from, to) %>% dplyr::summarise(cov = mean(is.finite(w_sim) & w_sim>0), .groups="drop"),
        file.path(OUTDIR, "similarity_coverage.csv")
      ), silent=TRUE)
    try(readr::write_csv(
        SIM %>% dplyr::group_by(patient) %>% dplyr::summarise(k_edges_usable = sum(is.finite(w_sim) & w_sim>0), .groups="drop"),
        file.path(OUTDIR, "similarity_edges_per_patient.csv")
      ), silent=TRUE)

    y <- make_csi_outcome(SIM, meta_for_outcome,
      source_site=source_site, mode=mode, target_site=target_site,
      direction=direction,
      csi_prior_mode_pairwise=csi_prior_mode_pairwise,
      csi_prior_blend_alpha=csi_prior_blend_alpha,
      csi_max_p=csi_max_p, csi_post_temp=csi_post_temp,
      csi_feat_regex=feat_regex_sim,
      csi_exclude_regex=NULL,
      outdir=OUTDIR)

    readr::write_csv(y$dat, cache_files$per_patient)
    if (!is.null(y$per_edge) && nrow(y$per_edge)) readr::write_csv(y$per_edge, cache_files$per_edge)
    if (!is.null(cache_files$manifest)) {
      writeLines(
        c(
          paste0("outcome=", outcome),
          paste0("source_site=", source_site),
          paste0("mode=", mode),
          paste0("target_site=", target_site %||% "NA"),
          paste0("direction=", direction),
          paste0("feat_regex_sim=", feat_regex_sim),
          paste0("sim_method=", sim_method),
          paste0("csi_prior_mode_pairwise=", csi_prior_mode_pairwise),
          paste0("csi_prior_blend_alpha=", csi_prior_blend_alpha),
          paste0("csi_max_p=", csi_max_p),
          paste0("csi_post_temp=", csi_post_temp)
        ),
        con = cache_files$manifest
      )
    }
  }

  y_tbl   <- y$dat
  per_edge<- y$per_edge %||% tibble::tibble()

  n_pat <- dplyr::n_distinct(y_tbl$patient)

  if (!n_pat || n_pat < min_n) {
    warning("Insufficient patients (n=", n_pat, ") for driver modeling; returning outcomes only.")
    # Provenance JSON even for outcomes-only runs
    try({
        prov <- list(
          timestamp = as.character(Sys.time()),
          RNGkind   = paste(RNGkind(), collapse="/"),
          Rversion  = paste(R.version$major, R.version$minor, sep="."),
          packages  = sapply(sort(loadedNamespaces()), function(p) as.character(utils::packageVersion(p)))
        )
        if (requireNamespace("jsonlite", quietly = TRUE)) {
          jsonlite::write_json(prov, file.path(OUTDIR, "provenance.json"), pretty=TRUE, auto_unbox=TRUE)
        }
      }, silent=TRUE)
    return(list(drivers=tibble(), per_patient=y_tbl, per_edge=per_edge))
  }

  res_main <- fit_drivers(meta, y_tbl, site_source=source_site,
    feat_regex=feat_regex_drivers, covars=covars,
    engine=engine, min_n=min_n)
  res_boot <- bootstrap_drivers(B=B_boot, seed=seed_boot, meta=meta, y_tbl=y_tbl,
    site_source=source_site, feat_regex=feat_regex_drivers,
    covars=covars, engine=engine, min_n=min_n,
    parallel=bootstrap_parallel, workers=bootstrap_workers)
  rng_str <- paste(RNGkind(), collapse="/")
  res <- summarise_boot(res_main, res_boot) %>%
    dplyr::mutate(source_site=source_site, mode=mode, direction=direction,
      target_site=ifelse(mode=="edge", target_site, NA_character_),
      driver_engine_requested=engine,
      B_boot=B_boot,
      feat_regex_sim=feat_regex_sim, feat_regex_drivers=feat_regex_drivers,
      outcome_variant=outcome, RNGkind=rng_str)

  lomo_res <- tibble()
  if (nrow(res)) {
    readr::write_csv(res, file.path(OUTDIR, sprintf("drivers_%s__%s__%s.csv",
          outcome, source_site, if (mode=="edge") paste0("edge_",target_site) else "any")))
    # simple engine mix diagnostic
    try({
        engine_mix <- res_main %>%
          dplyr::count(engine, name="n_features") %>%
          dplyr::mutate(n_total = sum(n_features), frac = n_features / n_total)
        readr::write_csv(engine_mix, file.path(OUTDIR, "drivers_engine_mix.csv"))
      }, silent=TRUE)

    if (isTRUE(run_lomo_for_sig_csi) && outcome == "CSI") {
      message("Running leave-one-module-out CSI sensitivity for significant drivers, if any...")
      lomo_res <- run_lomo_csi_sensitivity(
        meta=meta, base_res=res,
        source_site=source_site, mode=mode, target_site=target_site, direction=direction,
        feat_regex_sim=feat_regex_sim, sim_method=sim_method,
        feat_regex_drivers=feat_regex_drivers, covars=covars,
        engine=engine, min_n=min_n,
        csi_prior_mode_pairwise=csi_prior_mode_pairwise,
        csi_prior_blend_alpha=csi_prior_blend_alpha,
        csi_max_p=csi_max_p, csi_post_temp=csi_post_temp,
        sig_fdr=lomo_sig_fdr, sig_p=lomo_sig_p,
        B_lomo_boot=B_lomo_boot, seed_lomo_boot=seed_lomo_boot,
        OUTDIR=OUTDIR
      )
    }
  }

  # Provenance JSON
  try({
      prov <- list(
        timestamp = as.character(Sys.time()),
        RNGkind   = paste(RNGkind(), collapse="/"),
        Rversion  = paste(R.version$major, R.version$minor, sep="."),
        packages  = sapply(sort(loadedNamespaces()), function(p) as.character(utils::packageVersion(p)))
      )
      if (requireNamespace("jsonlite", quietly = TRUE)) {
        jsonlite::write_json(prov, file.path(OUTDIR, "provenance.json"), pretty=TRUE, auto_unbox=TRUE)
      }
    }, silent=TRUE)

  list(drivers=res, drivers_lomo=lomo_res, per_patient=y_tbl, per_edge=per_edge)
}
