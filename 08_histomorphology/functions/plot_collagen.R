#!/usr/bin/env Rscript

mytheme <- function(base_size = 12) {
  theme_classic(base_size = base_size) +
    theme(
      axis.title = element_text(size = base_size),
      axis.text  = element_text(size = base_size - 1),
      plot.title = element_text(size = base_size, face = "bold", hjust = 0),
      legend.title = element_text(size = base_size - 1),
      legend.text  = element_text(size = base_size - 1),
      legend.position = "top",
      legend.direction = "horizontal"
    )
}

format_p_exact <- function(p, digits = 3, sci_cut = 1e-4) {
  ifelse(is.na(p), NA_character_,
         ifelse(p < sci_cut,
                sprintf("%.*e", max(1, digits - 1), p),
                formatC(p, format = "f", digits = digits)))
}

plot_emm_three_groups_with_p <- function(emm_int,
                                           group_levels,
                                           x_var = "ts_balance",
                                           x_offset = 0,
                                           title = "",
                                           y_lab = "EMM (±95% CI)",
                                           base_size = 12,
                                           x_digits = 2,
                                           digits = 3,
                                           sci_cut = 1e-4,
                                           dodge = 0.26,
                                           bracket_nudge = 0.03,
                                           tip_frac = 0.12,
                                           group_colors = c(
                                             "dual-low" = "grey30",
                                             "Mechano-EMP-high"     = "red3",
                                             "Mes-ECM-high"     = "royalblue3"
                                           )) {

  if (inherits(emm_int, "data.frame")) {
    stop("emm_int must be an emmGrid (output of emmeans), not a data.frame.")
  }

  emm_df <- as.data.frame(emm_int)

  # ---- CI columns ----
  if (all(c("lower.CL","upper.CL") %in% names(emm_df))) {
    lcl_col <- "lower.CL"; ucl_col <- "upper.CL"
  } else if (all(c("asymp.LCL","asymp.UCL") %in% names(emm_df))) {
    lcl_col <- "asymp.LCL"; ucl_col <- "asymp.UCL"
  } else {
    stop("No recognized CI columns found in emmeans table.")
  }

  # ---- allow plotting ts_balance even if conditioning var is ts_c ----
  if (!x_var %in% names(emm_df)) {
    if (x_var == "ts_balance" && "ts_c" %in% names(emm_df)) {
      emm_df$ts_balance <- as.numeric(emm_df$ts_c) + x_offset
    } else {
      stop("x_var not found in emmeans table.")
    }
  }

  emm_df[[x_var]] <- as.numeric(emm_df[[x_var]])

  # ---- define the 3 groups from the 2x2 interaction ----
  if (!all(c("C15_status","C04_status") %in% names(emm_df))) {
    stop("emmeans grid must contain C15_status and C04_status.")
  }

  emm_df <- emm_df %>%
    mutate(
      group = dplyr::case_when(
        C15_status == "low"  & C04_status == "low"  ~ "dual-low",
        C15_status == "high" & C04_status == "low"  ~ "Mechano-EMP-high",
        C15_status == "low"  & C04_status == "high" ~ "Mes-ECM-high",
        TRUE ~ NA_character_
      )
    ) %>%
    filter(!is.na(group))

  emm_df$group <- factor(emm_df$group, levels = group_levels)

  # ---- discrete x-index from numeric x ----
  x_vals <- sort(unique(emm_df[[x_var]]))
  x_vals <- x_vals[is.finite(x_vals)]
  x_labs <- sprintf(paste0("%.", x_digits, "f"), x_vals)

  emm_df <- emm_df %>%
    mutate(
      x_index = match(round(.data[[x_var]], 8), round(x_vals, 8))
    )

  # ---- manual x positions (so bracket endpoints are exact) ----
  off_map <- c(
    "dual-low" = -dodge,
    "Mes-ECM-high"     =  0,
    "Mechano-EMP-high"     =  dodge
  )

  emm_df <- emm_df %>%
    mutate(x_plot = x_index + unname(off_map[as.character(group)]))

  # ---- build contrasts (explicit) vs Ref at each ts_c ----
  # Determine the emmeans ordering of the 2x2 cells so contrast vectors are correct.
  grid0 <- emm_int@grid
  combo_all <- unique(paste(grid0$C04_status, grid0$C15_status, sep = "|"))
  # Expect 4 combos in emmeans internal order.
  if (length(combo_all) < 4) {
    stop("Unexpected: fewer than 4 interaction cells in emm_int grid.")
  }

  idx_ref   <- match("low|low",  combo_all)
  idx_C04hi <- match("high|low", combo_all)
  idx_C15hi <- match("low|high", combo_all)

  if (any(is.na(c(idx_ref, idx_C04hi, idx_C15hi)))) {
    stop("Could not find required cells: low|low, high|low, low|high in emmeans grid ordering.")
  }

  v_C04 <- rep(0, length(combo_all)); v_C04[idx_ref] <- -1; v_C04[idx_C04hi] <-  1
  v_C15 <- rep(0, length(combo_all)); v_C15[idx_ref] <- -1; v_C15[idx_C15hi] <-  1

  contr_raw <- as.data.frame(
    emmeans::contrast(
      emm_int,
      method = list(
        "Mes-ECM-high vs dual-low" = v_C04,
        "Mechano-EMP-high vs dual-low" = v_C15
      ),
      by = "ts_c"
    )
  )

  # Ensure x_var exists in contrast df too
  if (!x_var %in% names(contr_raw)) {
    if (x_var == "ts_balance" && "ts_c" %in% names(contr_raw)) {
      contr_raw$ts_balance <- as.numeric(contr_raw$ts_c) + x_offset
    } else {
      stop("Contrast table missing x_var.")
    }
  }

  contr_raw[[x_var]] <- as.numeric(contr_raw[[x_var]])
  contr_raw <- contr_raw %>%
    mutate(
      x_index = match(round(.data[[x_var]], 8), round(x_vals, 8)),
      label = format_p_exact(p.value, digits = digits, sci_cut = sci_cut)
    ) %>%
    filter(!is.na(x_index))

  # ---- bracket y positions: stack 2 brackets per x ----
  y_by_x <- emm_df %>%
    group_by(x_index) %>%
    summarise(
      ymax = max(.data[[ucl_col]], na.rm = TRUE),
      ymin = min(.data[[lcl_col]], na.rm = TRUE),
      .groups = "drop"
    ) %>%
    mutate(
      yr = (ymax - ymin + 1e-9),
      y0 = ymax + bracket_nudge * yr,
      tip = tip_frac * yr
    )

  # map bracket endpoints
  x_ref <- -dodge
  x_C04 <-  0
  x_C15 <-  dodge

  contr_plot <- contr_raw %>%
    left_join(y_by_x, by = "x_index") %>%
    mutate(
      comp = as.character(contrast),
      stack = ifelse(grepl("^Mes-ECM-high", comp), 0L, 1L),
      y = y0 + stack * (0.85 * tip),
      x1 = x_index + x_ref,
      x2 = ifelse(grepl("^Mes-ECM-high", comp), x_index + x_C04, x_index + x_C15),
      xmid = (x1 + x2) / 2
    )

  # Show all available P values. Composition support is filtered upstream.
  # ---- plot ----
  p <- ggplot() +
    geom_errorbar(
      data = emm_df,
      aes(x = x_plot, y = emmean, ymin = .data[[lcl_col]], ymax = .data[[ucl_col]], color = group),
      width = 0, linewidth = 0.7
    ) +
    geom_point(
      data = emm_df,
      aes(x = x_plot, y = emmean, shape = group, color = group),
      size = 2.6
    ) +
    #geom_line(
    #  data = emm_df,
    #  aes(x = x_plot, y = emmean, group = group, color = group),
    #  linewidth = 0.6, alpha = 0.8
    #) +
    scale_x_continuous(breaks = seq_along(x_vals), labels = x_labs) +
    scale_color_manual(values = group_colors) +
    labs(x = x_var, y = y_lab, title = title, color = NULL, shape = NULL) +
    theme_classic(base_size = base_size) +
    theme(
      legend.position = "top",
      legend.direction = "horizontal",
      plot.title = element_text(face = "bold", hjust = 0)
    )

  if (nrow(contr_plot) > 0) {
    p <- p +
      geom_segment(
        data = contr_plot,
        aes(x = x1, xend = x2, y = y, yend = y),
        inherit.aes = FALSE, linewidth = 0.35
      ) +
      geom_segment(
        data = contr_plot,
        aes(x = x1, xend = x1, y = y, yend = y - tip),
        inherit.aes = FALSE, linewidth = 0.35
      ) +
      geom_segment(
        data = contr_plot,
        aes(x = x2, xend = x2, y = y, yend = y - tip),
        inherit.aes = FALSE, linewidth = 0.35
      ) +
      geom_text(
        data = contr_plot,
        aes(x = xmid, y = y + 0.15 * tip, label = label),
        inherit.aes = FALSE, size = 3
      )
  }

  p
}

