# =========================
# Helpers
# =========================

# Extract tidy fixed effects (Satterthwaite df from lmerTest)
tidy_fixef <- function(fit, pair_id, metric) {
  if (is.null(fit)) {
    return(tibble(
      pair_id = pair_id, metric = metric,
      term = NA_character_, estimate = NA_real_, std.error = NA_real_,
      df = NA_real_, statistic = NA_real_, p.value = NA_real_
    ))
  }
  broom.mixed::tidy(fit, effects = "fixed") %>%
    transmute(
      pair_id = pair_id,
      metric = metric,
      term = term,
      estimate = estimate,
      std.error = std.error,
      df = df,
      statistic = statistic,
      p.value = p.value
    )
}

# Optional: block LRTs for interaction blocks (radius_f:C15_status and radius_f:C04_status)
lrt_blocks <- function(fit_reml, pair_id, metric,
                       drop_terms = c("radius_f:C15_status", "radius_f:C04_status")) {
  if (is.null(fit_reml)) {
    return(tibble(pair_id = pair_id, metric = metric, block = drop_terms,
                  LR = NA_real_, df = NA_integer_, p.value = NA_real_))
  }
  fit_ml <- tryCatch(update(fit_reml, REML = FALSE), error = function(e) NULL)
  if (is.null(fit_ml)) {
    return(tibble(pair_id = pair_id, metric = metric, block = drop_terms,
                  LR = NA_real_, df = NA_integer_, p.value = NA_real_))
  }

  map_dfr(drop_terms, function(bt) {
    f0 <- tryCatch(update(fit_ml, as.formula(paste(". ~ . -", bt))), error = function(e) NULL)
    if (is.null(f0)) {
      return(tibble(pair_id = pair_id, metric = metric, block = bt,
                    LR = NA_real_, df = NA_integer_, p.value = NA_real_))
    }
    an <- tryCatch(anova(f0, fit_ml), error = function(e) NULL)
    if (is.null(an) || nrow(an) != 2) {
      return(tibble(pair_id = pair_id, metric = metric, block = bt,
                    LR = NA_real_, df = NA_integer_, p.value = NA_real_))
    }
    tibble(
      pair_id = pair_id,
      metric = metric,
      block = bt,
      LR = as.numeric(an$Chisq[2]),
      df = as.integer(an$Df[2]),
      p.value = as.numeric(an$`Pr(>Chisq)`[2])
    )
  })
}

# Per-radius high-low contrasts for one program status (holding the other fixed)
radius_contrasts_one_program <- function(fit, df_pair, metric,
                                         prog = c("C15pos", "C04pos"),
                                         other_fixed = "low") {
  prog <- match.arg(prog)

  pid <- if ("pair_id" %in% names(df_pair) && nrow(df_pair) > 0) unique(df_pair$pair_id)[1] else NA_character_

  if (is.null(fit) || is.null(df_pair) || nrow(df_pair) == 0) return(tibble())

  status_var <- if (prog == "C15pos") "C15_status" else "C04_status"
  other_var  <- if (prog == "C15pos") "C04_status" else "C15_status"

  # must exist in data + model
  if (!all(c(status_var, other_var, "radius_f", "radius_um") %in% names(df_pair))) return(tibble())

  # levels must exist in the *data used for fit*
  if (dplyr::n_distinct(df_pair[[status_var]]) < 2) return(tibble())
  if (!other_fixed %in% levels(df_pair[[other_var]])) return(tibble())

  # EMMs for status within radius, CONDITIONING on other_var = other_fixed
  emm <- tryCatch(
    emmeans::emmeans(
      fit,
      stats::as.formula(paste0("~ ", status_var, " | radius_f")),
      at = setNames(list(other_fixed), other_var)
    ),
    error = function(e) NULL
  )
  if (is.null(emm)) return(tibble())

  contr <- as.data.frame(emmeans::contrast(emm, "revpairwise")) %>%
    dplyr::mutate(
      radius_um = as.numeric(as.character(radius_f))
    ) %>%
    dplyr::transmute(
      pair_id = pid,
      metric = metric,
      prog = prog,
      other_fixed = other_fixed,
      radius_um = radius_um,
      contrast = contrast,
      estimate = estimate,
      SE = SE,
      df = df,
      t.ratio = t.ratio,
      p.value = p.value
    )

  contr
}

radius_emm_one_program <- function(fit, df_pair, metric,
                                   prog = c("C15pos", "C04pos"),
                                   other_fixed = "low") {
  prog <- match.arg(prog)

  pid <- if ("pair_id" %in% names(df_pair) && nrow(df_pair) > 0) unique(df_pair$pair_id)[1] else NA_character_
  if (is.null(fit) || is.null(df_pair) || nrow(df_pair) == 0) return(tibble())

  status_var <- if (prog == "C15pos") "C15_status" else "C04_status"
  other_var  <- if (prog == "C15pos") "C04_status" else "C15_status"

  if (!all(c(status_var, other_var, "radius_f") %in% names(df_pair))) return(tibble())
  if (dplyr::n_distinct(df_pair[[status_var]]) < 2) return(tibble())
  if (!other_fixed %in% levels(df_pair[[other_var]])) return(tibble())

  emm <- tryCatch(
    emmeans::emmeans(
      fit,
      stats::as.formula(paste0("~ ", status_var, " | radius_f")),
      at = setNames(list(other_fixed), other_var)  
    ),
    error = function(e) NULL
  )
  if (is.null(emm)) return(tibble())

  as.data.frame(emm) %>%
    dplyr::mutate(
      pair_id = pid,
      metric = metric,
      prog = prog,
      other_fixed = other_fixed,
      radius_um = as.numeric(as.character(radius_f)),
      status = as.character(.data[[status_var]])
    ) %>%
    dplyr::select(pair_id, metric, prog, other_fixed, radius_um, status,
                  emmean, SE, df, lower.CL, upper.CL)
}

`%||%` <- function(a, b) if (!is.null(a)) a else b

# =========================
# Main wrapper
# =========================

run_all_pairs_lmm <- function(local_dens_stats,
                              tumor_meta,
                              metrics = c("prop_mean_center_avg"),
                              radii_keep = c(16, 32, 64, 128, 256),
                              other_fixed = "low",
                              min_n_centers_used = 500L,
                              min_frac_nonzero = 0.0,
                              do_block_lrt = TRUE,
                              global_bh = TRUE) {

  # Build modeling table
  df0 <- local_dens_stats %>%
    rename(sample = rna) %>%
    inner_join(tumor_meta, by = "sample") %>%
    mutate(
      C15_status = factor(C15pos_status, levels = c("low", "high")),
      C04_status = factor(C04pos_status, levels = c("low", "high")),
      radius_um  = as.numeric(radius_um),
      radius_f   = factor(radius_um, levels = radii_keep, ordered = TRUE), 
      pair_id    = paste0(center_class, "__", neighbor_class)
    ) %>%
    filter(
      !is.na(sample), !is.na(slide),
      is.finite(radius_um),
      radius_um %in% radii_keep,
      n_centers_used >= min_n_centers_used,
      frac_centers_with_nonzero_total >= min_frac_nonzero
    )

  # Keep only rows where metric is finite
  keep_cols <- c("sample", "slide", "center_class", "neighbor_class", "pair_id",
                 "radius_um", "radius_f", "C15_status", "C04_status",
                 metrics)
  df0 <- df0 %>% select(any_of(keep_cols))

  # Identify all pairs present
  pairs <- df0 %>%
    distinct(pair_id, center_class, neighbor_class) %>%
    arrange(pair_id)

  message("Pairs: ", nrow(pairs), " | rows: ", nrow(df0),
          " | tumors: ", n_distinct(df0$sample), " | slides: ", n_distinct(df0$slide))

  # Loop pairs x metrics
  res <- tidyr::crossing(pairs, tibble(metric = metrics)) %>%
    mutate(
      fit = purrr::pmap(
        list(pair_id, metric),
        function(pair_id_i, metric_i) {
  
          d <- df0 %>% filter(.data$pair_id == pair_id_i)
          if (!metric_i %in% names(d)) return(NULL)
  
          d <- d[is.finite(d[[metric_i]]), , drop = FALSE]
  
          if (nrow(d) < 10) return(NULL)
          if (dplyr::n_distinct(d$sample) < 2) return(NULL)
          if (dplyr::n_distinct(d$slide) < 2) return(NULL)
          if (dplyr::n_distinct(d$radius_f) < 2) return(NULL)
          if (dplyr::n_distinct(d$C15_status) < 2 || dplyr::n_distinct(d$C04_status) < 2) return(NULL)
  
          form <- as.formula(paste0(
            metric_i,
            " ~ radius_f * C15_status + radius_f * C04_status + (1 | sample) + (1 | sample:slide)"
          ))
  
          lmer(form, d, REML = TRUE)
        }
      )
    ) %>%
    mutate(
      fit_ok = !purrr::map_lgl(fit, is.null),
      is_singular = purrr::map_lgl(fit, ~ !is.null(.x) && lme4::isSingular(.x, tol = 1e-5)),
      conv_ok = purrr::map_lgl(fit, ~ {
        if (is.null(.x)) return(FALSE)
        oo <- tryCatch(lme4::getME(.x, "optinfo"), error = function(e) NULL)
        if (is.null(oo)) return(NA)
        is.null(oo$conv$lme4$messages) && is.null(oo$conv$opt$messages)
      })
    )
  
  fixed_tbl <- res %>%
    transmute(center_class, neighbor_class, fit, pair_id_in = pair_id, metric_in = metric) %>%
    mutate(tidy = purrr::pmap(list(fit, pair_id_in, metric_in), tidy_fixef)) %>%
    select(-fit, -pair_id_in, -metric_in) %>%
    tidyr::unnest(tidy) %>%
    relocate(pair_id, metric, center_class, neighbor_class, .before = term) %>%
    left_join(res %>% select(pair_id, metric, fit_ok, is_singular, conv_ok),
              by = c("pair_id", "metric"))
  
  lrt_tbl <- tibble()
  if (isTRUE(do_block_lrt)) {
    lrt_tbl <- res %>%
      transmute(center_class, neighbor_class, fit, pair_id_in = pair_id, metric_in = metric) %>%
      mutate(lrt = purrr::pmap(list(fit, pair_id_in, metric_in), lrt_blocks)) %>%
      select(-fit, -pair_id_in, -metric_in) %>%
      tidyr::unnest(lrt) %>%
      relocate(pair_id, metric, center_class, neighbor_class, .before = block) %>%
      left_join(res %>% select(pair_id, metric, fit_ok, is_singular, conv_ok),
                by = c("pair_id", "metric"))
  }

  # Per-radius contrasts (C15pos, C04pos) with other fixed
  contr_tbl <- res %>%
    transmute(center_class, neighbor_class, pair_id_in = pair_id, metric_in = metric, fit) %>%
    mutate(
      df_pair = purrr::map(pair_id_in, ~ df0 %>% filter(.data$pair_id == .x))
    ) %>%
    mutate(
      contr_C15 = purrr::pmap(
        list(fit, df_pair, metric_in),
        function(fit_i, df_i, metric_i) {
          radius_contrasts_one_program(
            fit = fit_i,
            df_pair = df_i,
            metric = metric_i,
            prog = "C15pos",
            other_fixed = other_fixed
          )
        }
      ),
      contr_C04 = purrr::pmap(
        list(fit, df_pair, metric_in),
        function(fit_i, df_i, metric_i) {
          radius_contrasts_one_program(
            fit = fit_i,
            df_pair = df_i,
            metric = metric_i,
            prog = "C04pos",
            other_fixed = other_fixed
          )
        }
      )
    ) %>%
    select(center_class, neighbor_class, pair_id_in, metric_in, contr_C15, contr_C04) %>%
    tidyr::pivot_longer(cols = c(contr_C15, contr_C04), names_to = "which", values_to = "tbl") %>%
    select(-which) %>%
    select(-pair_id_in, -metric_in) %>%      
    tidyr::unnest(tbl) %>%
    relocate(pair_id, metric, center_class, neighbor_class, .before = prog)

  # FDR
  contr_tbl <- contr_tbl %>%
    group_by(pair_id, metric, prog, other_fixed) %>%
    mutate(p_bh_within_pair = p.adjust(p.value, method = "BH")) %>%
    ungroup()
  
  if (isTRUE(global_bh)) {
    contr_tbl <- contr_tbl %>%
      mutate(p_bh_global = p.adjust(p.value, method = "BH"))
  }

  # Paired EMMs (low/high) at each radius (for plotting)
  emm_tbl <- res %>%
    transmute(center_class, neighbor_class, pair_id_in = pair_id, metric_in = metric, fit) %>%
    mutate(
      df_pair = purrr::map(pair_id_in, ~ df0 %>% dplyr::filter(.data$pair_id == .x))
    ) %>%
    mutate(
      emm_C15 = purrr::pmap(
        list(fit, df_pair, metric_in),
        function(fit_i, df_i, metric_i) {
          radius_emm_one_program(
            fit = fit_i,
            df_pair = df_i,
            metric = metric_i,
            prog = "C15pos",
            other_fixed = other_fixed
          )
        }
      ),
      emm_C04 = purrr::pmap(
        list(fit, df_pair, metric_in),
        function(fit_i, df_i, metric_i) {
          radius_emm_one_program(
            fit = fit_i,
            df_pair = df_i,
            metric = metric_i,
            prog = "C04pos",
            other_fixed = other_fixed
          )
        }
      )
    ) %>%
    dplyr::select(center_class, neighbor_class, pair_id_in, metric_in, emm_C15, emm_C04) %>%
    tidyr::pivot_longer(cols = c(emm_C15, emm_C04), names_to = "which", values_to = "tbl") %>%
    dplyr::select(-which) %>%
    dplyr::select(-pair_id_in, -metric_in) %>%
    tidyr::unnest(tbl) %>%
    dplyr::relocate(pair_id, metric, center_class, neighbor_class, .before = prog)

  # Add simple counts for context (slides/tumors per pair/metric)
  counts_tbl <- tidyr::crossing(pairs, tibble(metric = metrics)) %>%
    mutate(
      n_rows = purrr::map2_int(pair_id, metric, function(pid, m) {
        d <- df0 %>% dplyr::filter(.data$pair_id == pid)
        if (!m %in% names(d)) return(0L)
        d <- d[is.finite(d[[m]]), , drop = FALSE]
        nrow(d)
      }),
      n_slides = purrr::map2_int(pair_id, metric, function(pid, m) {
        d <- df0 %>% dplyr::filter(.data$pair_id == pid)
        if (!m %in% names(d)) return(0L)
        d <- d[is.finite(d[[m]]), , drop = FALSE]
        dplyr::n_distinct(d$slide)
      }),
      n_tumors = purrr::map2_int(pair_id, metric, function(pid, m) {
        d <- df0 %>% dplyr::filter(.data$pair_id == pid)
        if (!m %in% names(d)) return(0L)
        d <- d[is.finite(d[[m]]), , drop = FALSE]
        dplyr::n_distinct(d$sample)
      })
    )
  
  fixed_tbl <- fixed_tbl %>% left_join(counts_tbl, by = c("pair_id", "center_class", "neighbor_class", "metric"))
  if (nrow(lrt_tbl) > 0) lrt_tbl <- lrt_tbl %>% left_join(counts_tbl, by = c("pair_id", "center_class", "neighbor_class", "metric"))
  contr_tbl <- contr_tbl %>% left_join(counts_tbl, by = c("pair_id", "center_class", "neighbor_class", "metric"))

  list(
    fixed_effects = fixed_tbl,
    lrt_blocks = lrt_tbl,
    radius_contrasts = contr_tbl,
    radius_emm = emm_tbl, 
    counts = counts_tbl
  )
}

