# Support rules shared by scripts 14–16.
compute_qc_support <- function(mod_df, ts_grid, eps,
                               status_var = c("C15_status","C04_status"),
                               other_fixed = NULL) {

  status_var <- match.arg(status_var)
  df <- mod_df %>%
    filter(is.finite(ts_balance)) %>%
    select(sample, slide, ts_balance, all_of(status_var),
           any_of(c("C15_status","C04_status")))

  # optionally fix the other status (e.g. C04_status == "low")
  if (!is.null(other_fixed)) {
    nm <- names(other_fixed)
    stopifnot(length(nm) == 1L)
    df <- df %>% filter(.data[[nm]] == other_fixed[[1]])
  }

  qc_long <- bind_rows(lapply(ts_grid, function(g) {
    df %>%
      filter(abs(ts_balance - g) <= eps) %>%
      group_by(ts_grid = g, .data[[status_var]]) %>%
      summarise(
        n_patches = n(),
        n_tumors  = n_distinct(sample),
        n_slides  = n_distinct(slide),
        .groups = "drop"
      )
  }))

  # Ensure both levels exist in wide form (low/high)
  qc_wide <- qc_long %>%
    rename(status = all_of(status_var)) %>%
    mutate(status = as.character(status)) %>%
    pivot_wider(
      names_from = status,
      values_from = c(n_patches, n_tumors, n_slides),
      values_fill = 0
    )

  # Robust column access
  getcol <- function(prefix, lvl) paste0(prefix, "_", lvl)
  for (lvl in c("low","high")) {
    for (prefix in c("n_patches","n_tumors","n_slides")) {
      nm <- getcol(prefix, lvl)
      if (!nm %in% names(qc_wide)) qc_wide[[nm]] <- 0
    }
  }

  qc_wide %>%
    mutate(
      ok_tumors  = (.data[[getcol("n_tumors","low")]]  >= qc_min_tumors &
                     .data[[getcol("n_tumors","high")]] >= qc_min_tumors),
      ok_patches = (.data[[getcol("n_patches","low")]]  >= qc_min_patches &
                     .data[[getcol("n_patches","high")]] >= qc_min_patches),
      ok = ok_tumors & ok_patches
    ) %>%
    arrange(ts_grid)
}

