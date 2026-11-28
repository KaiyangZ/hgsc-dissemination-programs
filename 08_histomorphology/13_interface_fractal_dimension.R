#!/usr/bin/env Rscript
# Fig. 5d: cancer–stroma interface nuclear fractal dimension.
source("08_histomorphology/functions/setup.R")

suppressPackageStartupMessages({
  library(dplyr)
  library(tidyr)
  library(purrr)
  library(lme4)
  library(lmerTest)
  library(emmeans)
  library(broom.mixed)
  library(ggplot2)
  library(gghalves)
})

# ============================================================
# Inputs
# ============================================================

tumor_meta <- read_tumor_meta()

slides <- read.table(paths$slides_metadata, sep = "\t", header = T, stringsAsFactors = F)

nuclei_shape_dir <- paths$interface_morphology

# ============================================================
# Config
# ============================================================

interface_keep <- c(16, 32, 64)
min_n_cells <- 100L

metrics <- c(
  "mean_eccentricity",
  "mean_fractal_dimension"
)

cancer_regions <- c(
  "cancer_cell_inside_cancer_area_excluding_interface",
  "cancer_cell_at_interface"
)

region_cols <- c(
  inside = adjustcolor("#5b2e85"),
  interface = "#68bee3"
)

# ============================================================
# Helpers
# ============================================================

mytheme <- function(base_size = 8) {
  theme_classic(base_size = base_size) +
    theme(
      axis.text = element_text(color = "black"),
      axis.title = element_text(color = "black"),
      plot.title = element_text(face = "bold", hjust = 0),
      legend.title = element_blank()
    )
}

p_to_star <- function(p) {
  case_when(
    is.na(p) ~ NA_character_,
    p < 0.001 ~ "***",
    p < 0.01  ~ "**",
    p < 0.05  ~ "*",
    TRUE ~ "ns"
  )
}

# ============================================================
# Read nuclear-shape files
# ============================================================

nuclei_shape_df <- map_dfr(slides$slide_name, function(s) {

  s_f <- file.path(
    nuclei_shape_dir,
    paste0(s, "_nuclear_shape_summary_multiscale_interfaces.csv")
  )

  if (!file.exists(s_f)) {
    message("Missing nuclear shape file: ", s)
    return(NULL)
  }

  x <- read.csv(
    s_f,
    stringsAsFactors = FALSE,
    check.names = FALSE
  )

  if (!"slide_name" %in% names(x)) {
    x$slide_name <- s
  }

  x %>%
    mutate(
      slide = slide_name,
      sample = slides$rna[match(slide_name, slides$slide_name)]
    )
})

saveRDS(nuclei_shape_df, file = int_file("nuclei_shape_df.RDS"))

# ============================================================
# Build long-format analysis table
# ============================================================
meta_df <- tumor_meta %>%
  select(
    sample,
    C15pos_status,
    C04pos_status
  ) %>%
  distinct()

df0 <- nuclei_shape_df %>%
  filter(
    region %in% cancer_regions,
    interface_um %in% interface_keep,
    n_cells >= min_n_cells
  ) %>%
  mutate(
    interface_um = as.numeric(interface_um),
    region_short = case_when(
      region == "cancer_cell_inside_cancer_area_excluding_interface" ~ "inside",
      region == "cancer_cell_at_interface" ~ "interface",
      TRUE ~ NA_character_
    )
  ) %>%
  inner_join(meta_df, by = "sample") %>%
  mutate(
    sample = factor(sample),
    slide = factor(slide),
    region_short = factor(region_short, levels = c("inside", "interface")),
    C15_status = factor(C15pos_status, levels = c("low", "high")),
    C04_status = factor(C04pos_status, levels = c("low", "high")),
    interface_f = factor(interface_um, levels = interface_keep, ordered = TRUE)
  )

message(
  "\nRows after filtering/join: ", nrow(df0),
  " | samples: ", n_distinct(df0$sample),
  " | slides: ", n_distinct(df0$slide),
  " | widths: ", paste(sort(unique(df0$interface_um)), collapse = ", ")
)

# ============================================================
# Region EMM model:
#    inside vs interface fractal_dimension by interface width
# ============================================================

fd_long_df <- df0 %>%
  filter(
    is.finite(mean_fractal_dimension),
    region_short %in% c("inside", "interface")
  ) %>%
  mutate(
    region_short = factor(region_short, levels = c("inside", "interface")),
    interface_f = factor(interface_um, levels = interface_keep, ordered = TRUE)
  )

fit_region_fd <- lmer(
  mean_fractal_dimension ~ region_short * interface_f +
    (1 | sample) + (1 | sample:slide),
  data = fd_long_df,
  REML = TRUE
)

emm_region <- emmeans(
  fit_region_fd,
  ~ region_short | interface_f
)

emm_region_tbl <- as.data.frame(emm_region) %>%
  mutate(
    interface_um = as.numeric(as.character(interface_f)),
    region_short = factor(region_short, levels = c("inside", "interface")),
    interface_f = factor(interface_um, levels = interface_keep, ordered = TRUE)
  )

contrast_region <- contrast(
  emm_region,
  method = list("interface - inside" = c(-1, 1)),
  by = "interface_f"
)

contrast_region_tbl <- as.data.frame(
  summary(contrast_region, infer = TRUE)
) %>%
  mutate(
    interface_um = as.numeric(as.character(interface_f)),
    p_bh = p.adjust(p.value, method = "BH"),
    p_lab = p_to_star(p_bh)
  )

saveRDS(
  list(
    fit = fit_region_fd,
    emm = emm_region,
    contrast = contrast_region,
    emm_tbl = emm_region_tbl,
    contrast_tbl = contrast_region_tbl
  ),
  file = int_file("fd_region_EMM_model_results.RDS")
)

# ============================================================
# Mirrored raincloud plot with region EMMs
#    No jittered raw points; numeric x-position controls spacing
# ============================================================

x_pos_map <- c(
  inside = 0.93,
  interface = 1.07
)

plot_region_df <- fd_long_df %>%
  mutate(
    interface_um = as.numeric(as.character(interface_f)),
    region_short = factor(region_short, levels = c("inside", "interface")),
    interface_f = factor(interface_um, levels = interface_keep, ordered = TRUE),
    x_pos = unname(x_pos_map[as.character(region_short)])
  )

inside_df <- plot_region_df %>%
  filter(region_short == "inside")

interface_df <- plot_region_df %>%
  filter(region_short == "interface")

emm_region_plot_tbl <- emm_region_tbl %>%
  mutate(
    region_short = factor(region_short, levels = c("inside", "interface")),
    interface_f = factor(interface_um, levels = interface_keep, ordered = TRUE),
    x_pos = unname(x_pos_map[as.character(region_short)])
  )

pval_df <- plot_region_df %>%
  group_by(interface_um) %>%
  summarise(
    y_max = max(mean_fractal_dimension, na.rm = TRUE),
    y_min = min(mean_fractal_dimension, na.rm = TRUE),
    .groups = "drop"
  ) %>%
  mutate(
    y_range = y_max - y_min,
    y_lab = y_max + 0.08 * y_range,
    interface_f = factor(interface_um, levels = interface_keep, ordered = TRUE),
    x_inside = x_pos_map[["inside"]],
    x_interface = x_pos_map[["interface"]],
    x_mid = mean(c(x_pos_map[["inside"]], x_pos_map[["interface"]]))
  ) %>%
  left_join(
    contrast_region_tbl %>%
      select(interface_um, p_bh, p_lab),
    by = "interface_um"
  )

p_region_raincloud <- ggplot() +

  # -------------------------
  # Inside: half-violin to left
  # -------------------------
  gghalves::geom_half_violin(
    data = inside_df,
    aes(
      x = x_pos,
      y = mean_fractal_dimension,
      fill = region_short,
      color = region_short
    ),
    side = "l",
    width = 0.20,
    alpha = 0.35,
    linewidth = 0.25,
    trim = FALSE,
    adjust = 0.8
  ) +

  geom_boxplot(
    data = inside_df,
    aes(
      x = x_pos,
      y = mean_fractal_dimension,
      fill = region_short,
      color = region_short
    ),
    width = 0.045,
    outlier.shape = NA,
    alpha = 0.45,
    linewidth = 0.25
  ) +

  # -------------------------
  # Interface: half-violin to right
  # -------------------------
  gghalves::geom_half_violin(
    data = interface_df,
    aes(
      x = x_pos,
      y = mean_fractal_dimension,
      fill = region_short,
      color = region_short
    ),
    side = "r",
    width = 0.20,
    alpha = 0.35,
    linewidth = 0.25,
    trim = FALSE,
    adjust = 0.8
  ) +

  geom_boxplot(
    data = interface_df,
    aes(
      x = x_pos,
      y = mean_fractal_dimension,
      fill = region_short,
      color = region_short
    ),
    width = 0.045,
    outlier.shape = NA,
    alpha = 0.45,
    linewidth = 0.25
  ) +

  # -------------------------
  # EMM ± 95% CI
  # -------------------------
  geom_errorbar(
    data = emm_region_plot_tbl,
    aes(
      x = x_pos,
      ymin = lower.CL,
      ymax = upper.CL
    ),
    inherit.aes = FALSE,
    width = 0.018,
    linewidth = 0.5,
    color = "black"
  ) +

  geom_point(
    data = emm_region_plot_tbl,
    aes(
      x = x_pos,
      y = emmean
    ),
    inherit.aes = FALSE,
    size = 2.2,
    shape = 21,
    fill = "white",
    color = "black",
    stroke = 0.55
  ) +

  # -------------------------
  # p-value bracket
  # -------------------------
  geom_segment(
    data = pval_df,
    aes(
      x = x_inside,
      xend = x_interface,
      y = y_lab,
      yend = y_lab
    ),
    inherit.aes = FALSE,
    linewidth = 0.3
  ) +

  geom_text(
    data = pval_df,
    aes(
      x = x_mid,
      y = y_lab,
      label = p_lab
    ),
    inherit.aes = FALSE,
    vjust = -0.3,
    size = 3
  ) +

  facet_wrap(
    ~ interface_f,
    nrow = 1,
    labeller = labeller(
      interface_f = function(x) paste0(x, " µm")
    ),
    scales = "free"
  ) +

  scale_x_continuous(
    breaks = unname(x_pos_map),
    labels = c("Inside", "Interface"),
    limits = c(0.82, 1.18)
  ) +

  scale_fill_manual(values = region_cols) +
  scale_color_manual(values = region_cols) +

  labs(
    x = NULL,
    y = "Mean nuclear fractal_dimension"
  ) +

  mytheme(base_size = 11) +
  theme(
    legend.position = "none",
    strip.background = element_blank(),
    strip.text = element_text(face = "bold")
  )

ggsave(
  filename = fig_file("fd_raincloud_EMM.pdf"),
  plot = p_region_raincloud,
  width = 4,
  height = 3,
  useDingbats = FALSE
)

