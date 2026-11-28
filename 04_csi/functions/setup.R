# Shared repository paths; run numbered scripts from the repository root.
source("config.R")
output_dir <- file.path(cfg$results_dir, "04_csi")
for (d in c("int", "tables", "figures")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
table_file <- function(name) file.path(output_dir, "tables", name)
fig_file <- function(name) file.path(output_dir, "figures", name)
tp_file <- function(name) file.path(cfg$results_dir, "01_tp_derivation", "int", name)

check_csi_inputs <- function(meta, S_comp, S_gm) {
  required <- c("Sample_name_unique", "Ovcabase_name", "Patient",
    "tissueSite", "treatmentPhase")
  stopifnot(all(required %in% names(meta)),
    !anyNA(meta$Sample_name_unique), !anyDuplicated(meta$Sample_name_unique))
  for (S in list(S_comp, S_gm)) {
    stopifnot(is.matrix(S), is.numeric(S),
      !is.null(rownames(S)), !is.null(colnames(S)),
      !anyNA(colnames(S)), !anyDuplicated(colnames(S)))
    if (!identical(rownames(S), as.character(meta$Sample_name_unique))) {
      stop("Metadata and both score matrices must contain the same samples in the same order.")
    }
  }
  stopifnot(all(grepl("^C[0-9]+$", colnames(S_comp))),
    all(grepl("^C[0-9]+_", colnames(S_gm))))
  combined_names <- c(names(meta), colnames(S_comp), colnames(S_gm))
  if (anyDuplicated(combined_names)) stop("Metadata and score column names overlap.")
  is_primary <- !is.na(meta$treatmentPhase) & meta$treatmentPhase == "p"
  stopifnot(!anyNA(meta$Patient[is_primary]), !anyNA(meta$tissueSite[is_primary]))
  invisible(TRUE)
}
