# Balanced site/patient proportions and the Fig. 2a dumbbell plot.
library(dplyr)
library(tidyr)
library(ggplot2)
library(scales)
library(ggtext)

make_dd_noci <- function(out_noCI) {
  stopifnot(all(c("parts","results_per_module") %in% names(out_noCI)))
  # pull balanced view only
  bal <- out_noCI$parts %>%
    filter(view == "balanced_equal_n",
      part %in% c("tissueSite_fixed_bal","patient_RE")) %>%
    select(module, part, prop) %>%
    pivot_wider(names_from = part, values_from = prop) %>%
  # rename for convenience
    rename(site = tissueSite_fixed_bal, patient = patient_RE) %>%
    mutate(site = as.numeric(site), patient = as.numeric(patient)) %>%
    tidyr::drop_na(site, patient)

  # order modules by site proportion (desc) for prettier plot
  bal$module <- factor(bal$module, levels = bal$module[order(-bal$site)])
  bal
}

plot_dumbbell_noci <- function(dd,
  y_lab_col   = "module",
  y_color_col = NULL) {

  stopifnot(all(c("module", "site", "patient") %in% names(dd)))
  stopifnot(y_lab_col %in% names(dd))
  if (!is.null(y_color_col)) {
    stopifnot(y_color_col %in% names(dd))
  }

  # add y_label (and optionally y_color)
  if (is.null(y_color_col)) {
    dd <- dd %>%
      mutate(
        y_label = .data[[y_lab_col]]
      )
  } else {
    dd <- dd %>%
      mutate(
        y_label = .data[[y_lab_col]],
        y_color = .data[[y_color_col]]
      )
  }

  # long format for endpoints
  dd_long <- bind_rows(
    transform(dd[, c("y_label", "site")],
        kind = "Site",    prop = site)[, c("y_label","kind","prop")],
    transform(dd[, c("y_label", "patient")],
        kind = "Patient", prop = patient)[, c("y_label","kind","prop")]
  )

  cols <- c("Site" = "#F03B20",
    "Patient" = "#2C7FB8")

  p <- ggplot() +
    geom_segment(
      data = dd,
      aes(y = y_label, yend = y_label, x = site, xend = patient),
      linewidth = 0.6, alpha = 0.45
    ) +
    geom_point(
      data = dd_long,
      aes(x = prop, y = y_label, color = kind),
      size = 2.8
    ) +
    scale_color_manual(values = cols) +
    scale_x_continuous(labels = percent_format(accuracy = 1)) +
    labs(
      x = "Proportion of total variance",
      y = NULL, color = NULL,
      title = "Site vs Patient heterogeneity"
    ) +
    theme_minimal(base_size = 12) +
    theme(
      panel.grid.major.y = element_blank(),
      legend.position = "top"
    )

  # ---- y-axis labels: colored or plain ----
  if (is.null(y_color_col)) {
    # default discrete y scale, black labels
    p <- p + theme(axis.text.y = element_text(color = "black"))
  } else {
    # colored labels via ggtext
    y_vals <- sort(unique(dd$y_label))
    lab_map <- setNames(
      sprintf(
        "<span style='color:%s'>%s</span>",
        vapply(
          y_vals,
          function(lbl) dd$y_color[match(lbl, dd$y_label)],
          character(1)
        ),
        y_vals
      ),
      y_vals
    )

    p <- p +
      scale_y_discrete(labels = lab_map) +
      theme(axis.text.y = ggtext::element_markdown())
  }

  p
}
