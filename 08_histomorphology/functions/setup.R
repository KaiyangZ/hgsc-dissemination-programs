# Paths and state labels.
source("config.R")
paths <- cfg$histomorphology
output_dir <- file.path(cfg$results_dir, "08_histomorphology")
for (d in c("int", "tables", "figures")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
table_file <- function(name) file.path(output_dir, "tables", name)
fig_file <- function(name) file.path(output_dir, "figures", name)

histology_group <- function(C04_status, C15_status) {
  # C04_pos/C04A = Mes-ECM; C15_pos/C15A = Mechano-EMP.
  group <- rep(NA_character_, length(C04_status))
  group[which(C04_status == "low" & C15_status == "low")] <- "dual-low"
  group[which(C04_status == "low" & C15_status == "high")] <- "Mechano-EMP-high"
  group[which(C04_status == "high" & C15_status == "low")] <- "Mes-ECM-high"
  group[which(C04_status == "high" & C15_status == "high")] <- "dual-high"
  factor(group, levels = c("dual-low", "Mechano-EMP-high", "Mes-ECM-high", "dual-high"))
}

read_tumor_meta <- function() {
  x <- readRDS(paths$tumor_metadata)
  required <- c("sample", "C04pos_status", "C15pos_status")
  if (!all(required %in% names(x))) {
    stop("tumor_meta.RDS must contain sample, C04pos_status and C15pos_status. Supply the high/low assignments.")
  }
  if (anyNA(x$sample) || anyDuplicated(x$sample)) {
    stop("tumor_meta.RDS must have one row per nonmissing sample ID.")
  }
  for (nm in c("C04pos_status", "C15pos_status")) {
    if (any(!is.na(x[[nm]]) & !x[[nm]] %in% c("low", "high"))) {
      stop("Unexpected status labels in ", nm, "; expected low/high.")
    }
  }
  x$group <- histology_group(x$C04pos_status, x$C15pos_status)
  x$C04_C15_status <- NULL
  x
}
