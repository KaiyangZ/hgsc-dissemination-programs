#!/usr/bin/env Rscript
# Fig. 2b–e and Extended Data Fig. 3a
source("03_heterogeneity_and_treatment/functions/setup.R")
source("03_heterogeneity_and_treatment/functions/emm_plots.R")

out <- readRDS(int_file("site_heterogeneity.RDS"))

emm_df <- out$emmeans %>%
  mutate(mod_name = factor( mod_annot_df$mod_name[match(module, mod_annot_df$mod_id) ], levels = mod_levels_b) ,
    mb = mod_annot_df$mb[match(module, mod_annot_df$mod_id) ]
  )

ctst_df <- out$contrasts %>%
  mutate(mod_name = factor( mod_annot_df$mod_name[match(module, mod_annot_df$mod_id) ], levels = mod_levels_b),
    mb = mod_annot_df$mb[match(module, mod_annot_df$mod_id) ]
  )

pdf(fig_file("site_emmeans.pdf"), height = 20, width = 10)
print(plot_emm_with_p(emm = emm_df, contr = ctst_df,
    modules = mod_levels_b,
    module_var = "mod_name",
    p_max = 0.05,
    digits = 3, sci_cut = 1e-4,
    palette = ts.colors,
    ncols = 4
  ))
dev.off()

# circle plot

baseline <- min(emm_df$emmean, na.rm = TRUE)
y_max <- max(emm_df$emmean - baseline, na.rm = TRUE) + 0.1

label_df <- data.frame(
  mod_name = factor(mod_levels_b, levels = mod_levels_b),
  id = seq_along(mod_levels_b)
) %>%
  mutate(
    angle = 90 - 360 * (id - 0.5) / n(),
    hjust = ifelse(angle < -90, 1, 0),
    angle = ifelse(angle < -90, angle + 180, angle)
  )

cp_site <- ggplot(
  emm_df,
  aes(
    x = mod_name,
    y = emmean - baseline,
    fill = mb
  )
) +
  geom_col(
    colour = "black",
    linewidth = 0.25,
    width = 0.9
  ) +
  geom_text(
    data = label_df,
    aes(
      x = mod_name,
      y = y_max - 1,
      label = mod_name,
      angle = angle,
      hjust = hjust
    ),
    inherit.aes = FALSE,
    size = 4
  ) +
  coord_polar(start = 0, clip = "off") +
  facet_wrap( ~ tissueSite, ncol = 2 ) +
  scale_fill_manual(
    values = mb.colors
  ) +
  ylim( 0, y_max + 0.01 ) +
  labs( x = NULL, y = NULL, fill = "Program class" ) +
  theme_minimal(base_size = 11) +
  theme(
    panel.grid.major.x = element_line(
      color = "grey90",
      linewidth = 0.3
    ),
    panel.grid.major.y = element_line(
      color = "grey90",
      linewidth = 0.3
    ),
    axis.text.x = element_blank(),
    axis.text.y = element_blank(),
    axis.ticks = element_blank(),

    strip.text = element_text(
      face = "bold",
      size = 12
    ),

    legend.position = "bottom",
    panel.spacing = grid::unit(3, "lines")
  )

ggsave(
  fig_file("site_activity_circle.pdf"),
  cp_site,
  width = 8,
  height = 8,
  useDingbats = FALSE
)
