#!/usr/bin/env Rscript

library(ggplot2)

# =========================
# Plot paired EMM (low/high) dots + CI, with p-value labels from the saved contrasts
#   - Uses *saved* EMM table (out$radius_emm) + *saved* contrast table (out$radius_contrasts)
#   - status_colors = NULL is supported
# =========================

mytheme <- function(base_size = 12) {
  ggplot2::theme_classic(base_size = base_size) +
    ggplot2::theme(
      axis.title = ggplot2::element_text(size = base_size),
      axis.text  = ggplot2::element_text(size = base_size - 1),
      plot.title = ggplot2::element_text(size = base_size, face = "bold", hjust = 0),
      legend.title = ggplot2::element_text(size = base_size - 1),
      legend.text  = ggplot2::element_text(size = base_size - 1),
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

plot_emm_three_groups <- function(emm_c15_df,
                                  emm_c04_df,
                                  contr_c15_df,
                                  contr_c04_df,
                                  x_var = "radius_um",
                                  title = "",
                                  y_lab = "Estimated marginal mean (±95% CI)",
                                  p_var = "p_bh_within_pair",
                                  digits = 3,
                                  sci_cut = 1e-4,
                                  dodge = 0.36,
                                  bracket_dx = dodge,
                                  tip_inset = 0.06,
                                  bracket_nudge = 0.03,
                                  bracket_stack = 0.08,
                                  tip_frac = 0.12,
                                  label_lift_stack1 = 0.15,
                                  label_lift_stack2 = 0.45,
                                  base_size = 12,
                                  x_digits = 0,
                                  x_label = NULL,
                                  show_lines = FALSE,
                                  group_colors = NULL,
                                  group_order = c(
                                    "dual-low",
                                    "Mes-ECM-high",
                                    "Mechano-EMP-high"
                                  )) {

  stopifnot(is.data.frame(emm_c15_df), is.data.frame(emm_c04_df),
            is.data.frame(contr_c15_df), is.data.frame(contr_c04_df))

  need_emm <- c(x_var, "status", "emmean")
  if (!all(need_emm %in% names(emm_c15_df))) stop("emm_c15_df must contain: ", paste(need_emm, collapse=", "))
  if (!all(need_emm %in% names(emm_c04_df))) stop("emm_c04_df must contain: ", paste(need_emm, collapse=", "))
  if (!all(c(x_var, p_var) %in% names(contr_c15_df))) stop("contr_c15_df must contain: ", x_var, ", ", p_var)
  if (!all(c(x_var, p_var) %in% names(contr_c04_df))) stop("contr_c04_df must contain: ", x_var, ", ", p_var)

  get_ci_cols <- function(df) {
    if (all(c("lower.CL","upper.CL") %in% names(df))) return(c("lower.CL","upper.CL"))
    if (all(c("asymp.LCL","asymp.UCL") %in% names(df))) return(c("asymp.LCL","asymp.UCL"))
    stop("EMM df must have CI cols: lower.CL/upper.CL or asymp.LCL/asymp.UCL")
  }

  ci_c15 <- get_ci_cols(emm_c15_df)
  ci_c04 <- get_ci_cols(emm_c04_df)

  ref_group <- "dual-low"
  c15_group <- "Mechano-EMP-high"
  c04_group <- "Mes-ECM-high"

  ref_df <- emm_c15_df %>%
    dplyr::filter(.data$status == "low") %>%
    dplyr::transmute(
      !!x_var := as.numeric(.data[[x_var]]),
      group = ref_group,
      emmean = .data$emmean,
      lcl = .data[[ci_c15[1]]],
      ucl = .data[[ci_c15[2]]]
    )

  c15_hi_df <- emm_c15_df %>%
    dplyr::filter(.data$status == "high") %>%
    dplyr::transmute(
      !!x_var := as.numeric(.data[[x_var]]),
      group = c15_group,
      emmean = .data$emmean,
      lcl = .data[[ci_c15[1]]],
      ucl = .data[[ci_c15[2]]]
    )

  c04_hi_df <- emm_c04_df %>%
    dplyr::filter(.data$status == "high") %>%
    dplyr::transmute(
      !!x_var := as.numeric(.data[[x_var]]),
      group = c04_group,
      emmean = .data$emmean,
      lcl = .data[[ci_c04[1]]],
      ucl = .data[[ci_c04[2]]]
    )

  emm3 <- dplyr::bind_rows(ref_df, c15_hi_df, c04_hi_df) %>%
    dplyr::filter(is.finite(.data[[x_var]]), is.finite(emmean), is.finite(lcl), is.finite(ucl))

  emm3$group <- factor(emm3$group, levels = group_order)

  x_vals <- sort(unique(emm3[[x_var]]))
  x_labs <- sprintf(paste0("%.", x_digits, "f"), x_vals)
  emm3$x_index <- match(round(emm3[[x_var]], 8), round(x_vals, 8))

  if (is.null(x_label)) x_label <- x_var

  # derive point/bracket offsets from group order
  n_groups <- length(group_order)
  group_x_offset <- stats::setNames(
    seq(-bracket_dx, bracket_dx, length.out = n_groups),
    group_order
  )

  mk_bracket <- function(contr_df, left_group, right_group, stack_i) {
    contr_df %>%
      dplyr::mutate(
        .x_value = as.numeric(.data[[x_var]]),
        x_index = match(round(.x_value, 8), round(x_vals, 8)),
        label = format_p_exact(.data[[p_var]], digits = digits, sci_cut = sci_cut),
        xmin0 = x_index + group_x_offset[[left_group]],
        xmax0 = x_index + group_x_offset[[right_group]],
        xmin = pmin(xmin0, xmax0) + tip_inset,
        xmax = pmax(xmin0, xmax0) - tip_inset,
        xmid = (xmin + xmax) / 2,
        stack_i = stack_i
      ) %>%
      dplyr::select(x_index, xmin, xmax, xmid, label, stack_i)
  }

  br_c04 <- mk_bracket(
    contr_c04_df,
    left_group  = ref_group,
    right_group = c04_group,
    stack_i = 1
  )

  br_c15 <- mk_bracket(
    contr_c15_df,
    left_group  = ref_group,
    right_group = c15_group,
    stack_i = 2
  )

  br_all <- dplyr::bind_rows(br_c04, br_c15) %>%
    dplyr::filter(!is.na(x_index))

  y_by_x <- emm3 %>%
    dplyr::group_by(x_index) %>%
    dplyr::summarise(
      ymax = max(ucl, na.rm = TRUE),
      ymin = min(lcl, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    dplyr::mutate(
      yr  = ymax - ymin + 1e-9,
      y0  = ymax + bracket_nudge * yr,
      tip = tip_frac * yr
    )

  br_all <- br_all %>%
    dplyr::left_join(y_by_x, by = "x_index") %>%
    dplyr::mutate(
      y = y0 + (stack_i - 1) * bracket_stack * yr,
      label_y = y + ifelse(stack_i == 2, label_lift_stack2, label_lift_stack1) * tip
    )

  pd <- ggplot2::position_dodge(width = 2 * dodge)

  p <- ggplot2::ggplot(
    emm3,
    ggplot2::aes(x = x_index, y = emmean, color = group, shape = group, group = group)
  ) +
    ggplot2::geom_errorbar(
      ggplot2::aes(ymin = lcl, ymax = ucl),
      width = 0, linewidth = 0.7, position = pd
    ) +
    ggplot2::geom_point(size = 2.6, position = pd) +
    ggplot2::scale_x_continuous(breaks = seq_along(x_vals), labels = x_labs) +
    ggplot2::labs(x = x_label, y = y_lab, title = title, color = NULL, shape = NULL) +
    mytheme(base_size)

  if (isTRUE(show_lines)) {
    p <- p + ggplot2::geom_line(linewidth = 0.6, alpha = 0.7, position = pd)
  }

  if (!is.null(group_colors)) {
    p <- p + ggplot2::scale_color_manual(values = group_colors, limits = group_order)
  } else {
    p <- p + ggplot2::scale_color_brewer(palette = "Dark2")
  }

  p <- p + ggplot2::guides(
    color = ggplot2::guide_legend(override.aes = list(linetype = 0))
  )

  if (nrow(br_all) > 0) {
    p <- p +
      ggplot2::geom_segment(
        data = br_all,
        ggplot2::aes(x = xmin, xend = xmax, y = y, yend = y),
        inherit.aes = FALSE, linewidth = 0.35
      ) +
      ggplot2::geom_segment(
        data = br_all,
        ggplot2::aes(x = xmin, xend = xmin, y = y, yend = y - tip),
        inherit.aes = FALSE, linewidth = 0.35
      ) +
      ggplot2::geom_segment(
        data = br_all,
        ggplot2::aes(x = xmax, xend = xmax, y = y, yend = y - tip),
        inherit.aes = FALSE, linewidth = 0.35
      ) +
      ggplot2::geom_text(
        data = br_all,
        ggplot2::aes(x = xmid, y = label_y, label = label),
        inherit.aes = FALSE, size = 3
      )
  }

  p
}

