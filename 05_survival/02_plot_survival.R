#!/usr/bin/env Rscript
# Fig. 2j–m and Extended Data Fig. 5: site-specific Cox forest plots.

source("05_survival/functions/setup.R")
suppressPackageStartupMessages({
  library(dplyr)
  library(ggplot2)
  library(purrr)
  library(scales)
  library(patchwork)
})
source("05_survival/functions/forest_plots.R")

cox_base_ts <- readRDS(int_file("cox_base_ts.RDS"))
cox_full_ts <- readRDS(int_file("cox_full_ts.RDS"))

# Both figures use the program order from the treatment-adjusted model.
# Point-size scales remain separate for the two model sets, as in surv.R.
site_levels <- c("Adn", "Ome", "Per", "Asc")

prog_order_by_site <- get_prog_order_by_site(
  df_order = cox_base_ts,
  site_levels = site_levels
)

size_uni <- get_size_scale(cox_base_ts)

size_adj <- get_size_scale(cox_full_ts)

size_uni$breaks <- c(0.5, 1.5, 2.5)

size_adj$breaks <- c(0.5, 1.0, 1.5)

p_uni_list <- map(
  site_levels,
  ~ plot_site_forest(
    df = cox_base_ts,
    site = .x,
    prog_order_by_site = prog_order_by_site,
    size_limits = size_uni$limits, 
    size_breaks = size_uni$breaks 
  )
)

p_uni_forest <- wrap_plots(p_uni_list, ncol = 2, guides = "collect") &
  theme(legend.position = "right")

p_adj_list <- map(
  site_levels,
  ~ plot_site_forest(
    df = cox_full_ts,
    site = .x,
    prog_order_by_site = prog_order_by_site,
    size_limits = size_adj$limits, 
    size_breaks = size_adj$breaks 
  )
)

p_adj_forest <- wrap_plots(p_adj_list, ncol = 2, guides = "collect") &
  theme(legend.position = "right")

ggsave(
  filename = fig_file("cox_treatment_adjusted.pdf"),
  plot = p_uni_forest,
  width = 10,
  height = 4.5,
  units = "in",
  device = cairo_pdf
)

ggsave(
  filename = fig_file("cox_fully_adjusted.pdf"),
  plot = p_adj_forest,
  width = 10,
  height = 4.5,
  units = "in",
  device = cairo_pdf
)
