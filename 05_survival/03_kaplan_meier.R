#!/usr/bin/env Rscript
# Fig. 2j,k,m: Kaplan–Meier curves for Adn, Ome and Asc.

source("05_survival/functions/setup.R")
suppressPackageStartupMessages({
  library(maxstat)
  library(survival)
  library(survminer)
  library(dplyr)
})

meta <- readRDS(cfg$inputs$metadata)
S <- readRDS(file.path(cfg$results_dir, "01_tp_derivation", "int", "sample_gm_scores.RDS"))
if (is.null(cfg$inputs$clinical)) {
  stop('Add clinical = "data/clin.RDS" to inputs in the shared root config.R.')
}
clin <- readRDS(cfg$inputs$clinical)

stopifnot(all(c("Sample_name_unique", "Patient", "tissueSite", "treatmentPhase") %in% names(meta)),
          all(c("Patient", "osObj") %in% names(clin)),
          !anyNA(meta$Sample_name_unique), !anyDuplicated(meta$Sample_name_unique),
          !anyNA(clin$Patient), !anyDuplicated(clin$Patient),
          is.matrix(S), is.numeric(S),
          !is.null(rownames(S)), !is.null(colnames(S)),
          !anyNA(rownames(S)), !anyDuplicated(rownames(S)),
          !anyNA(colnames(S)), !anyDuplicated(colnames(S)),
          all(c("C04_pos", "C15_pos") %in% colnames(S)),
          !anyNA(match(rownames(S), meta$Sample_name_unique)),
          inherits(clin$osObj, "Surv"), NROW(clin$osObj) == nrow(clin))

meta.pri <- subset(meta, treatmentPhase == "p")

meta.pri$tissueSite <- factor(meta.pri$tissueSite, levels = c("Adn", "Ome", "Per", "Asc") ) 

S.pri <- reshape2::melt(S) %>%
                dplyr::rename(c("sample" = "Var1", "module" = "Var2", "score" = "value")) %>%
                mutate(patient = meta$Patient[match(sample, meta$Sample_name_unique) ],
                       tissueSite = meta$tissueSite[match(sample, meta$Sample_name_unique) ],
                       treatmentPhase = meta$treatmentPhase[match(sample, meta$Sample_name_unique) ]
                        ) %>%
                filter(treatmentPhase == "p") 

mod = "C04_pos" # Mes-ECM 

# Adn 
meta.adn <- subset(meta.pri, tissueSite == "Adn")

S.adn <- subset(S.pri, tissueSite == "Adn" & module == mod )

clin_adn = subset(clin, Patient %in% S.adn$patient)

clin_adn[[mod]] = S.adn$score[match(clin_adn$Patient, S.adn$patient) ]

# get cutoff using maxstat
ms_adn <- maxstat.test( as.formula( paste("osObj ~",  mod)), data = clin_adn, smethod="LogRank", pmethod="exactGauss")
    
clin_adn[[paste0(mod, "_status") ]] <- factor( ifelse( clin_adn[[mod]] > ms_adn$estimate, "high", "low" ), levels = c("low", "high") )


meta.adn$C04pos_score <- S.adn$score[match(meta.adn$Sample_name_unique, S.adn$sample)]

meta.adn$C04pos_status <- ifelse( meta.adn$C04pos_score > ms_adn$estimate, "high", "low" ) 

saveRDS(meta.adn, file = int_file("meta.adn.RDS"))

# KM plots
pdf(fig_file("KM-OS-Mes-ECM-Adn.pdf"), height = 5.5, width = 5.5, onefile = F)
p <- ggsurvplot(
           survfit(as.formula( paste0("osObj ~",  mod, "_status")), clin_adn), 
           risk.table = TRUE,
           pval = TRUE,
           conf.int = F,
           xlim = c(0, 120),
           break.time.by = 12,
           risk.table.y.text.col = T,
           risk.table.y.text = FALSE,
           legend = "right",
           ylab = "Overall survival",
           xlab = "Month",
           palette = c("royalblue3", "red3"),
           title = "Mes-ECM-Adn")
print(p)
dev.off()

mod = "C15_pos" # Mechano-EMP 

# Ome
meta.ome <- subset(meta.pri, tissueSite == "Ome")

S.ome <- subset(S.pri, tissueSite == "Ome" & module == mod )

clin_ome = subset(clin, Patient %in% S.ome$patient)

clin_ome[[mod]] = S.ome$score[match(clin_ome$Patient, S.ome$patient) ]

# get optimal cutoff using maxstat
ms_ome <- maxstat.test( as.formula( paste("osObj ~",  mod)), data = clin_ome, smethod="LogRank", pmethod="exactGauss")
    
clin_ome[[paste0(mod, "_status") ]] <- factor( ifelse( clin_ome[[mod]] > ms_ome$estimate, "high", "low"), levels = c("low", "high") )


meta.ome$C15pos_score <- S.ome$score[match(meta.ome$Sample_name_unique, S.ome$sample)]

meta.ome$C15pos_status <- ifelse( meta.ome$C15pos_score > ms_ome$estimate, "high", "low" ) 

saveRDS(meta.ome, file = int_file("meta.ome.RDS"))

pdf(fig_file("KM-OS-Mechano-EMP-Ome.pdf"), height = 5.5, width = 5.5, onefile = F)
p <- ggsurvplot(
           survfit(as.formula( paste0("osObj ~",  mod, "_status")), clin_ome),
           risk.table = TRUE,
           pval = TRUE,
           conf.int = F,
           xlim = c(0, 120),
           break.time.by = 12,
           risk.table.y.text.col = T,
           risk.table.y.text = FALSE,
           legend = "right",
           ylab = "Overall survival",
           xlab = "Month",
           palette = c("royalblue3", "red3"),
           title = "Mechano-EMP-Ome")
print(p)
dev.off()

# Asc
meta.asc <- subset(meta.pri, tissueSite == "Asc")

S.asc <- subset(S.pri, tissueSite == "Asc" & module == mod )

clin_asc = subset(clin, Patient %in% S.asc$patient)

clin_asc[[mod]] = S.asc$score[match(clin_asc$Patient, S.asc$patient) ]

# get optimal cutoff using maxstat
ms_asc <- maxstat.test( as.formula( paste("osObj ~",  mod)), data = clin_asc, smethod="LogRank", pmethod="exactGauss")
    
clin_asc[[paste0(mod, "_status") ]] <- factor( ifelse(clin_asc[[mod]] > ms_asc$estimate, "high", "low"), levels = c("low", "high")   )


meta.asc$C15pos_score <- S.asc$score[match(meta.asc$Sample_name_unique, S.asc$sample)]

meta.asc$C15pos_status <- ifelse( meta.asc$C15pos_score > ms_asc$estimate, "high", "low" ) 

saveRDS(meta.asc, file = int_file("meta.asc.RDS"))

pdf(fig_file("KM-OS-Mechano-EMP-Asc.pdf"), height = 5.5, width = 5.5, onefile = F)
p <- ggsurvplot(
           survfit(as.formula( paste0("osObj ~",  mod, "_status")), clin_asc),
           risk.table = TRUE,
           pval = TRUE,
           conf.int = F,
           xlim = c(0, 120),
           break.time.by = 12,
           risk.table.y.text.col = T,
           risk.table.y.text = FALSE,
           legend = "right",
           ylab = "Overall survival",
           xlab = "Month",
           palette = c("royalblue3", "red3"),
           title = "Mechano-EMP-Asc")
print(p)
dev.off()
