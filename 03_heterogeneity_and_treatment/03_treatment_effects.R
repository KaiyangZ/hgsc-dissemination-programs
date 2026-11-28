#!/usr/bin/env Rscript
# Extended Data Fig. 4a–f: within-site treatment effects and solid–ascites contrasts.
source("03_heterogeneity_and_treatment/functions/setup.R")
source("03_heterogeneity_and_treatment/functions/treatment_models.R")
source("03_heterogeneity_and_treatment/functions/emm_plots.R")

inputs <- read_shared_inputs()
meta <- inputs$meta
S <- inputs$S

meta$tissueSite <- factor( meta$tissueSite, levels = c("Adn", "Ome", "Per", "Asc"))

meta$treatmentPhase <- factor( plyr::revalue(meta$treatmentPhase, c("p" = "treatment-naïve", "i" = "post-NACT", "r" = "relapse") ), levels = c("treatment-naïve", "post-NACT", "relapse") )

meta$patient = meta$Patient


meta <- cbind(meta, S)

out <- run_phase_site_inference(
  df = meta,
  score_cols = colnames(S),
  nmin_infer = 3,    
  nmin_report  = 3, 
  keep_omnibus_lrt = TRUE
)

saveRDS(out, int_file("treatment_effects.RDS"))

# plotting helpers 
.theme_forest <- function(base_size = 11){
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major.y = element_blank(),
      strip.background = element_rect(fill = "grey95"),
      axis.title.y = element_blank()
    )
}

.neglog10_safe <- function(p){
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p) & p > 0
  out[ok] <- -log10(p[ok])
  out
}

.order_programs_by_site <- function(df, site) {
  df %>%
    filter(
      tissueSite == site,
      is.finite(estimate)
    ) %>%
    arrange(desc(estimate)) %>%
    pull(prog_name)
}

# Extended Data Fig. 4a–d: post-NACT minus treatment-naïve.
phase_to_plot <- "post-NACT_vs_treatment-naïve"
dfB <- out$within_site_phase_effect %>%
  filter(phase_comp == phase_to_plot) %>%
  filter(is.finite(estimate), is.finite(SE)) %>%
  mutate( prog_name = mod_annot_df$mod_name[match( program, mod_annot_df$mod_id)],
    prog_block = mod_annot_df$mb[match(program, mod_annot_df$mod_id)]
  )

# Order programs by the post-NACT effect in Adn
prog_order_B <- .order_programs_by_site(
  df = dfB,
  site = "Adn"
)

pB <- dfB %>%
  mutate(
    prog_name  = factor(prog_name, levels = prog_order_B),
    nlogFDR  = .neglog10_safe(FDR),
    tissueSite = factor(tissueSite, levels = out$site_levels),
    low_n = if ("low_n" %in% names(.)) low_n else FALSE,
    sig = ifelse(FDR <= 0.05, "FDR ≤ 0.05", "FDR > 0.05")
  ) %>%
  ggplot(aes(x = estimate, y = prog_name, color = prog_block, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = lower.CL, xmax = upper.CL),
    height = 0.15, linewidth = 0.4) +
  geom_point(aes(size = nlogFDR, alpha = !low_n),
    stroke = 0.3) +
  facet_wrap(~ tissueSite, nrow = 1, scales = "free_y") +
  scale_shape_manual(
    name = NULL,
    values = c("FDR ≤ 0.05" = 16,
      "FDR > 0.05" = 21)
  ) +
  scale_size_continuous(name = expression(-log[10]("FDR")), range = c(1.0, 4.8)) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.35), guide = "none") +
  scale_color_manual(values = mb.colors) +
  labs(
    x = paste0("Within-site phase effect (", phase_to_plot, ")"),
    title = "Within-site phase effects"
  ) +
  .theme_forest()

pdf(fig_file("post_nact_within_site.pdf"), width = 15.9, height = 4.5)
print(pB)
dev.off()

# Extended Data Fig. 4e contains these five programs. Fit/FDR tables still use all programs.
panel_programs <- c("Chromatin-Mitosis", "CCNE1-FOXM1", "Replication-Repair",
  "Epithelial Cohesion", "Inflammatory Restraint")
contr_C2 <- out$persolid_vs_asc %>%
  filter(phase_comp == phase_to_plot, status == "ok") %>%
  filter(is.finite(estimate), is.finite(SE)) %>%
  mutate( prog_name = mod_annot_df$mod_name[match( program, mod_annot_df$mod_id)],
    prog_block = mod_annot_df$mb[match(program, mod_annot_df$mod_id)]
  )

emm_C2 <- out$within_site_phase_effect %>%
  filter(phase_comp == phase_to_plot) %>%
  mutate(prog_name = mod_annot_df$mod_name[match( program, mod_annot_df$mod_id)],
    prog_block = mod_annot_df$mb[match( program, mod_annot_df$mod_id)]
  )

# p.value here is nominal (adjust = "none" in the model helper); FDR is stored separately.

pdf(fig_file("post_nact_solid_vs_ascites_contrasts.pdf"), width = 8.7, height = 7.5)
print(plot_emm_with_p(emm = emm_C2, contr = contr_C2,
    modules = panel_programs,
    module_var = "prog_name",
    x_var      = "tissueSite",
    y_var      = "estimate",
    y_lab      = "Within-site phase difference \n (post-NACT - treatment-naïve)",
    palette    = ts.colors,
    title = NULL,
    # p-value options:
    p_max   = 0.2,  # only draw brackets with p.val < p_max; set Inf to show all
    digits  = 3,     # decimals for p label
    sci_cut = 1e-4,  # switch to scientific below this
    ncols   = 5   # number of facet columns
  ))
dev.off()

# Extended Data Fig. 4e
dfD <- out$emm_all %>%
  mutate(
    tissueSite = factor(tissueSite, levels = out$site_levels),
    ts_type = factor(plyr::revalue(tissueSite, c("Adn" = "Solid", "Ome" = "Solid", "Per" = "Solid", "Asc" = "Ascites" ) ), levels = c("Solid", "Ascites")  ),
    treatmentPhase = factor(treatmentPhase, levels = out$phase_levels),
    prog_name = mod_annot_df$mod_name[match(program, mod_annot_df$mod_id)],
    prog_block = mod_annot_df$mb[match(program, mod_annot_df$mod_id)]
  ) %>%
  filter(prog_name %in% panel_programs)

# Keep only the two phases in the contrast
phase_lv <- out$phase_pairs[[phase_to_plot]]
dfD_pair <- dfD %>% filter(treatmentPhase %in% phase_lv) %>% droplevels()

# one annotation row per facet
pD <- dfD_pair %>%
  ggplot(aes(x = treatmentPhase, y = emmean, group = tissueSite, linetype = ts_type, color = tissueSite)) +
  geom_line(linewidth = 0.6) +
  geom_point(size = 2) +
  geom_errorbar(aes(ymin = lower.CL, ymax = upper.CL), width = 0.12, linewidth = 0.5) +
  facet_wrap(~ prog_name, nrow = 1, scales = "free",
    axes = "all", axis.labels = "all" ) +
  labs(
    x = "Treatment phase",
    y = "Estimated marginal mean",
    linetype = "Tissue site",
    title = paste0("Site x phase interaction (", phase_to_plot, ")")
  ) +
  theme_bw(base_size = 11) +
  theme(
    axis.text.x      = element_text(angle = 30, hjust = 1),
    strip.background = element_blank(),
    strip.text       = element_text(face = "bold"),
    legend.position  = "top"
  ) +
  scale_color_manual(values = adjustcolor( ts.colors, alpha = 0.7), name = "Tissue site") +
  scale_linetype_manual(values = c("Solid" = "solid", "Ascites" = "dotdash") )

pdf(fig_file("post_nact_site_phase_emmeans.pdf"), width = 10.3, height = 4)
print(pD)
dev.off()

# Extended Data Fig. 4f: relapse minus treatment-naïve; supported sites follow nmin_infer.
phase_to_plot2 <- "relapse_vs_treatment-naïve"

# =========================================================
# Within-Site Phase Effect (faceted by site)
# Forest plot across modules, facet by tissueSite
# =========================================================
dfB2 <- out$within_site_phase_effect %>%
  filter(phase_comp == phase_to_plot2) %>%
  filter(is.finite(estimate), is.finite(SE)) %>%
  mutate( prog_name = mod_annot_df$mod_name[match(program, mod_annot_df$mod_id)],
    prog_block = mod_annot_df$mb[match(program, mod_annot_df$mod_id)]
  )

# Order programs by the relapse effect in Asc
prog_order_B2 <- .order_programs_by_site(
  df = dfB2,
  site = "Asc"
)

pB2 <- dfB2 %>%
  mutate(
    prog_name  = factor(prog_name, levels = prog_order_B2),
    nlogFDR  = .neglog10_safe(FDR),
    tissueSite = factor(tissueSite, levels = out$site_levels),
    low_n = if ("low_n" %in% names(.)) low_n else FALSE,
    sig = ifelse(FDR <= 0.05, "FDR ≤ 0.05", "FDR > 0.05")
  ) %>%
  ggplot(aes(x = estimate, y = prog_name, color = prog_block, shape = sig)) +
  geom_vline(xintercept = 0, linetype = "dashed") +
  geom_errorbarh(aes(xmin = lower.CL, xmax = upper.CL),
    height = 0.15, linewidth = 0.4) +
  geom_point(aes(size = nlogFDR, alpha = !low_n),
    stroke = 0.3) +
  facet_wrap(~ tissueSite, nrow = 1, scales = "free_y") +
  scale_shape_manual(
    name = NULL,
    values = c("FDR ≤ 0.05" = 16,
      "FDR > 0.05" = 21)
  ) +
  scale_size_continuous(name = expression(-log[10]("FDR")), range = c(1.0, 4.8)) +
  scale_alpha_manual(values = c("TRUE" = 1, "FALSE" = 0.35), guide = "none") +
  scale_color_manual(values = mb.colors) +
  labs(
    x = paste0("Within-site phase effect (", phase_to_plot2, ")"),
    title = "Within-site phase effects"
  ) +
  .theme_forest()

pdf(fig_file("relapse_within_site.pdf"), width = 9.5, height = 4.5)
print(pB2)
dev.off()
