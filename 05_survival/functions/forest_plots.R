# forest-plot helpers

.theme_forest <- function(base_size = 10) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.major.y = element_blank(),
      panel.grid.minor = element_blank(),

      panel.border = element_blank(),

      axis.line.x.bottom = element_line(),
      axis.line.y.left   = element_line(),

      strip.background = element_rect(fill = "grey95", colour = NA),
      strip.text = element_text(face = "bold"),

      axis.title.y = element_blank(),
      legend.position = "bottom",
      plot.title = element_text(face = "bold")
    )
}

get_prog_order_by_site <- function(df_order, site_levels) {
  map(
    site_levels,
    ~ df_order %>%
      filter(tissueSite == .x) %>%
      arrange(p) %>%
      pull(prog_name) %>%
      unique()
  ) %>%
    set_names(site_levels)
}

get_size_scale <- function(df, n = 4) {
  lim <- c(0, max(df$nlogFDR, na.rm = TRUE))
  brk <- pretty(lim, n = n)
  brk <- brk[brk > 0 & brk <= lim[2]]
  list(limits = lim, breaks = brk)
}

plot_site_forest <- function(
    df,
    site,
    title = site,
    prog_order_by_site = NULL,
    size_limits = NULL, 
    size_breaks = NULL 
) {

  df_site <- df %>%
    filter(tissueSite == site)

  if (!is.null(prog_order_by_site)) {
    prog_order <- prog_order_by_site[[site]]
  } else {
    prog_order <- df_site %>%
      arrange(p) %>%
      pull(prog_name) %>%
      unique()
  }

  df_site <- df_site %>%
    mutate(
      prog_name = factor(prog_name, levels = rev(prog_order)),
      x_annot = max(upper, na.rm = TRUE) * 1.35
    )

  ggplot(
    df_site,
    aes(x = HR, y = prog_name, color = prog_block)
  ) +
    geom_vline(xintercept = 1, linetype = "dashed", color = "grey45") +
    geom_errorbarh(
      aes(xmin = lower, xmax = upper),
      height = 0.16,
      linewidth = 0.45
    ) +
    geom_point(
      aes(size = nlogFDR, shape = sig),
      stroke = 0.35
    ) +
    geom_text(
      aes(x = x_annot, label = label),
      hjust = 0,
      size = 2.8,
      color = "black"
    ) +
    scale_x_log10(
      breaks = c(0.5, 0.75, 1, 1.5, 2, 3, 4),
      labels = label_number(accuracy = 0.01)
    ) +
    scale_color_manual(values = mb.colors, drop = FALSE) +
    scale_shape_manual(
      name = NULL,
      values = c("yes" = 16, "no" = 21)
    ) +
    scale_size_continuous(
      name   = expression(-log[10](FDR)),
      range  = c(1.2, 5),
      limits = size_limits,
      breaks = size_breaks
    ) + 
    coord_cartesian(clip = "off") +
    labs(
      title = title,
      x = "Hazard ratio"
    ) +
    .theme_forest() +
    theme(
      plot.margin = margin(5.5, 80, 5.5, 5.5)
    )
}
