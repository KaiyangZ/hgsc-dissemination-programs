# Site EMMs and within-site phase differences with P values.

library(dplyr)
library(tidyr)
library(stringr)
library(ggplot2)
library(ggpubr)

## ---- palette ----
pal_okabe_ito <- c("#E69F00","#56B4E9","#009E73",
  "#F0E442","#0072B2","#D55E00","#CC79A7")

## ---- helper: exact p-value formatting (no "<") ----
format_p_exact <- function(p, digits = 3, sci_cut = 1e-4) {
  ifelse(is.na(p), NA_character_,
    ifelse(p < sci_cut,
      sprintf("%.*e", max(1, digits - 1), p),  # scientific if tiny
      formatC(p, format = "f", digits = digits)))
}

## ---- main plotter: Estimates ± CI with supplied P-value brackets ----
# Expects:
#   emm: data.frame with columns  module, tissueSite, emmean, lower.CL, upper.CL
#   contr: data.frame with columns module, contrast ("A - B"), p.value, ...
plot_emm_with_p <- function(emm, contr,
  modules,
  module_var = "module",
  x_var      = "tissueSite",
  y_var      = "emmean",
  y_lab      = "Estimated marginal mean (±95% CI)",
  palette    = pal_okabe_ito,
  title = "Module scores by tissue site (EMMeans ± 95% CI)",
  # p-value options:
  p_max   = 0.05,  # only draw brackets with p.adj < p_max; set Inf to show all
  digits  = 3,     # decimals for p label
  sci_cut = 1e-4,  # switch to scientific below this
  ncols   = NULL   # number of facet columns
) {

  # keep only requested modules actually present, but PRESERVE order in `modules`
  mods_present <- unique(emm[[module_var]])
  mods_use <- as.character(modules)           # <-- coerce to character to freeze order
  mods_use <- mods_use[mods_use %in% mods_present]

  if (!length(mods_use)) {
    stop("None of the requested modules are present in `emmeans`.")
  }

  emm_f   <- emm   %>% filter(.data[[module_var]] %in% mods_use)
  contr_f <- contr %>% filter(.data[[module_var]] %in% mods_use)

  # enforce module order for facets
  emm_f[[module_var]] <- factor(emm_f[[module_var]], levels = mods_use)

  # make x (tissueSite) a factor *within module* using its appearance order in emm
  emm_f <- emm_f %>%
    group_by(.data[[module_var]]) %>%
    mutate(!!x_var := factor(.data[[x_var]], levels = unique(.data[[x_var]]))) %>%
    ungroup()

  # ---- prepare contrasts: parse "A - B" -> group1/group2; copy supplied p.value to the plotting field p.adj; apply threshold
  add_df <- contr_f %>%
    mutate(contrast = as.character(contrast)) %>%
    tidyr::separate_wider_delim(
      contrast, "-", names = c("group1","group2"),
      too_few = "align_start"
    ) %>%
    mutate(
      group1 = str_trim(group1),
      group2 = str_trim(group2),
      p.adj  = .data[["p.value"]],  # used as supplied: BH for site EMMs, nominal for treatment DoD
      label  = format_p_exact(p.adj, digits = digits, sci_cut = sci_cut)
    ) %>%
    filter(p.adj < p_max)

  # keep only contrasts whose group1/group2 exist in emm for that module (robust to label mismatches)
  if (nrow(add_df)) {
    valid_sites <- emm_f %>%
      distinct(.data[[module_var]], .data[[x_var]]) %>%
      group_by(.data[[module_var]]) %>%
      summarize(ts_levels = list(.data[[x_var]]), .groups = "drop")

    add_df <- add_df %>%
      left_join(valid_sites, by = module_var) %>%
      rowwise() %>%
      mutate(ok = all(c(group1, group2) %in% ts_levels)) %>%
      ungroup() %>%
      filter(ok) %>%
      select(-ts_levels, -ok)
  }

  # compute per-module y positions to stack brackets above the CI range
  if (nrow(add_df)) {
    y_limits <- emm_f %>%
      group_by(.data[[module_var]]) %>%
      summarize(ymax = max(upper.CL, na.rm = TRUE),
        ymin = min(lower.CL, na.rm = TRUE),
        .groups = "drop") %>%
      mutate(step = 0.08 * (ymax - ymin + 1e-9))

    add_df <- add_df %>%
      left_join(y_limits, by = module_var) %>%
      group_by(.data[[module_var]]) %>%
      arrange(p.adj, .by_group = TRUE) %>%       # stack by significance (optional)
      mutate(row = row_number(),
        y.position = ymax + step * row) %>%
      ungroup()
  }

  # ---- base plot (colored by tissueSite)
  p <- ggplot(emm_f, aes(x = .data[[x_var]], y = .data[[y_var]], color = .data[[x_var]])) +
    geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL),
      width = 0, linewidth = 0.8) +
    geom_point(size = 3) +
    scale_color_manual(values = palette, name = "Tissue site") +
    labs(x = NULL, y = y_lab, title = title) +
    facet_wrap(as.formula(paste("~", module_var)),
      scales = "free",
      ncol   = ncols) +
    theme_classic(base_size = 12) +
    theme(
      axis.text.x      = element_text(angle = 30, hjust = 1),
      strip.background = element_blank(),
      strip.text       = element_text(face = "bold"),
      legend.position  = "top"
    )

  # add brackets (if any pass p_max and are valid)
  if (nrow(add_df)) {
    p <- p + stat_pvalue_manual(
      add_df,
      label         = "label",      # exact p-values
      xmin          = "group1",     # use category names
      xmax          = "group2",
      y.position    = "y.position",
      tip.length    = 0.01,
      step.increase = 0,
      bracket.size  = 0.4,
      size          = 3
    )
  }

  p
}
