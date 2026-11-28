library(ggplot2)
library(dplyr)

plot_emm_three_groups <- function(emm_df,
                                  contr_df,
                                  title = "",
                                  y_lab = "EMM stroma proportion (±95% CI)",
                                  digits = 3,
                                  sci_cut = 1e-4,
                                  base_size = 12,
                                  group_colors = NULL,
                                  ylim = NULL,
                                  bracket_nudge = 0.06,
                                  tip_frac = 0.10,
                                  second_bracket_extra = 0.10) {

  stopifnot(is.data.frame(emm_df), is.data.frame(contr_df))

  req1 <- c("group", "emmean", "lower.CL", "upper.CL")
  if (!all(req1 %in% names(emm_df))) {
    stop("emm_df must contain: ", paste(req1, collapse = ", "))
  }

  if (!all(c("contrast", "p.value") %in% names(contr_df))) {
    stop("contr_df must contain: contrast, p.value")
  }

  format_p_exact <- function(p, digits = 3, sci_cut = 1e-4) {
    ifelse(
      is.na(p), NA_character_,
      ifelse(
        p < sci_cut,
        sprintf("%.*e", max(1, digits - 1), p),
        formatC(p, format = "f", digits = digits)
      )
    )
  }

  # Preserve user-defined group order
  if (!is.factor(emm_df$group)) {
    group_order <- unique(emm_df$group)
    emm_df <- emm_df %>%
      mutate(group = factor(group, levels = group_order))
  } else {
    group_order <- levels(emm_df$group)
  }

  # x positions inferred from factor levels
  x_ref <- match("dual-low", group_order)
  x_c04 <- match("Mes-ECM-high", group_order)
  x_c15 <- match("Mechano-EMP-high", group_order)

  if (any(is.na(c(x_ref, x_c04, x_c15)))) {
    stop("Could not find one or more required group labels in emm_df$group.")
  }

  # y range
  ymax <- max(emm_df$upper.CL, na.rm = TRUE)
  ymin <- min(emm_df$lower.CL, na.rm = TRUE)
  yr   <- ymax - ymin + 1e-9

  y0  <- ymax + bracket_nudge * yr
  tip <- tip_frac * yr
  y1  <- y0 + second_bracket_extra * yr

  # p-labels from contrasts
  p_c15 <- contr_df %>%
    filter(grepl("^Mechano-EMP-high vs dual-low", contrast)) %>%
    slice(1) %>%
    pull(p.value)

  p_c04 <- contr_df %>%
    filter(grepl("^Mes-ECM-high vs dual-low", contrast)) %>%
    slice(1) %>%
    pull(p.value)

  lab_c15 <- format_p_exact(p_c15, digits = digits, sci_cut = sci_cut)
  lab_c04 <- format_p_exact(p_c04, digits = digits, sci_cut = sci_cut)

  p <- ggplot(emm_df, aes(x = group, y = emmean, color = group, shape = group)) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
                  width = 0, linewidth = 1.2) +
    geom_point(size = 3.5) +
    labs(x = NULL, y = y_lab, title = title) +
    theme_classic(base_size = base_size) +
    theme(
      legend.position = "none",
      axis.text.x = element_text(size = base_size - 1)
    )

  if (!is.null(group_colors)) {
    p <- p + scale_color_manual(values = group_colors, limits = group_order)
  } else {
    p <- p + scale_color_brewer(palette = "Dark2")
  }

  # Helper for adding a bracket
  add_bracket <- function(p, x1, x2, y, tip, label) {
    br <- data.frame(
      xmin = min(x1, x2),
      xmax = max(x1, x2),
      xmid = mean(c(x1, x2)),
      y = y,
      tip = tip,
      label = label
    )

    p +
      geom_segment(data = br,
                   aes(x = xmin, xend = xmax, y = y, yend = y),
                   inherit.aes = FALSE, linewidth = 0.35) +
      geom_segment(data = br,
                   aes(x = xmin, xend = xmin, y = y, yend = y - tip),
                   inherit.aes = FALSE, linewidth = 0.35) +
      geom_segment(data = br,
                   aes(x = xmax, xend = xmax, y = y, yend = y - tip),
                   inherit.aes = FALSE, linewidth = 0.35) +
      geom_text(data = br,
                aes(x = xmid, y = y + 0.15 * tip, label = label),
                inherit.aes = FALSE, size = 3)
  }

  # Ref vs C04-high
  if (length(lab_c04) > 0 && !is.na(lab_c04)) {
    p <- add_bracket(p, x_ref, x_c04, y0, tip, lab_c04)
  }

  # Ref vs C15-high
  if (length(lab_c15) > 0 && !is.na(lab_c15)) {
    p <- add_bracket(p, x_ref, x_c15, y1, tip, lab_c15)
  }

  if (!is.null(ylim)) {
    p <- p + coord_cartesian(ylim = ylim)
  }

  p
}


