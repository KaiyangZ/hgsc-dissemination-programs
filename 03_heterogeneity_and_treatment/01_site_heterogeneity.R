#!/usr/bin/env Rscript
# Fig. 2a: site and patient variance in treatment-naïve tumors.
source("03_heterogeneity_and_treatment/functions/setup.R")
source("03_heterogeneity_and_treatment/functions/site_models.R")
source("03_heterogeneity_and_treatment/functions/site_plots.R")

inputs <- read_shared_inputs()
meta <- subset(inputs$meta, treatmentPhase == "p")
S <- inputs$S

S.pri = reshape2::melt(S) %>%
  dplyr::rename(sample = Var1, module = Var2, score = value) %>%
  mutate(patient  = meta$Patient[match(sample, meta$Sample_name_unique) ],
    treatmentPhase = meta$treatmentPhase[match(sample, meta$Sample_name_unique)],
    tissueSite = factor( meta$tissueSite[match(sample, meta$Sample_name_unique)], levels = c("Adn", "Ome", "Per", "Asc")  )
  ) %>%
  filter(treatmentPhase == "p")

out <- variance_partition_modules(S.pri, test_rand_effect = TRUE, do_boot = FALSE)

saveRDS(out, int_file("site_heterogeneity.RDS"))

dd <- make_dd_noci(out)
mod_levels <- levels(dd$module)

dd <- dd %>%
  mutate(mod_name = mod_annot_df$mod_name[match(module, mod_annot_df$mod_id) ],
    mb = mod_annot_df$mb[match(module, mod_annot_df$mod_id) ]
  )

dd$mod_name <- factor(dd$mod_name, levels = mod_annot_df$mod_name[match( mod_levels, mod_annot_df$mod_id) ] )

dd$mb_color <- mb.colors[dd$mb]

pdf(fig_file("site_patient_variance.pdf"), width = 5.5, height = 6)
print(plot_dumbbell_noci(dd, y_lab_col = "mod_name", y_color_col = "mb_color"))
dev.off()
