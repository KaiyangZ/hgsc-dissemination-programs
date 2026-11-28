#!/usr/bin/env Rscript

source("05_survival/functions/setup.R")
suppressPackageStartupMessages({
  library(survival)
  library(dplyr)
  library(broom)
})
source("05_survival/functions/cox_models.R")

meta <- readRDS(cfg$inputs$metadata)
S <- readRDS(file.path(cfg$results_dir, "01_tp_derivation", "int", "sample_gm_scores.RDS"))
if (is.null(cfg$inputs$clinical)) {
  stop('Add clinical = "data/clin.RDS" to inputs in the shared root config.R.')
}
clin <- readRDS(cfg$inputs$clinical)
check_survival_inputs(meta, S, clin)

S.pri <- reshape2::melt(S) %>%
  dplyr::rename(c(
    "sample" = "Var1",
    "prog"   = "Var2",
    "score"  = "value"
  )) %>%
  mutate(
    patient = meta$Patient[match(sample, meta$Sample_name_unique)],
    tissueSite = meta$tissueSite[match(sample, meta$Sample_name_unique)],
    treatmentPhase = meta$treatmentPhase[match(sample, meta$Sample_name_unique)],
    prog_name = mod_annot_df$mod_name[match(prog, mod_annot_df$mod_id)],
    prog_block = mod_annot_df$mb[match(prog, mod_annot_df$mod_id)]
  ) %>%
  filter(treatmentPhase == "p") %>%
  mutate(
    SBS3 = clin$HR.signature.SBS3.pretreatment.WGS[match(patient, clin$Patient)],
    residual = clin$residual[match(patient, clin$Patient)],
    Treatment.strategy = clin$Treatment.strategy[match(patient, clin$Patient)],

    FIGO_stage = case_when(
      clin$Stage_FIGO2014[match(patient, clin$Patient)] %in% c("IC2", "IIB") ~ "I_II",
      clin$Stage_FIGO2014[match(patient, clin$Patient)] %in% c("IIIA1", "IIIB", "IIIC") ~ "III",
      clin$Stage_FIGO2014[match(patient, clin$Patient)] %in% c("IVA", "IVB") ~ "IV",
      TRUE ~ NA_character_
    ),
    FIGO_stage = ordered(FIGO_stage, levels = c("I_II", "III", "IV")),
    Age = clin$Age.at.Diagnosis[match(patient, clin$Patient)], 
    osObj = clin$osObj[match(patient, clin$Patient)]
  )

# dissemination-associated programs from CSI 
tp_dis <- c("C09_pos", "C15_pos", "C22_pos", "C04_pos", "C06_pos", "C14_pos", "C17_neg", "C01_neg")

cox_base_ts <- run_within_site_cox(
  S.pri, tp_dis
)

cox_full_ts <- run_within_site_cox(
  S.pri, tp_dis,
  adj.SBS3.resid = TRUE,
  adj.stage = TRUE,
  adj.age = TRUE
)

saveRDS(S.pri, int_file("survival_data.RDS"))
saveRDS(cox_base_ts, int_file("cox_base_ts.RDS"))
saveRDS(cox_full_ts, int_file("cox_full_ts.RDS"))
write.table(cox_base_ts, table_file("cox_treatment_adjusted.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
write.table(cox_full_ts, table_file("cox_fully_adjusted.tsv"),
            sep = "\t", quote = FALSE, row.names = FALSE)
