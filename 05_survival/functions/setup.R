# Shared paths and program labels. Run from the repository root.
source("config.R")
output_dir <- file.path(cfg$results_dir, "05_survival")
for (d in c("int", "tables", "figures")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
table_file <- function(name) file.path(output_dir, "tables", name)
fig_file <- function(name) file.path(output_dir, "figures", name)

program_annotations <- read.delim(
  file.path(cfg$annotations_dir, "tp_program_annotations.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
stopifnot(!anyNA(program_annotations$program_id),
          !anyDuplicated(program_annotations$program_id))
mod_annot_df <- data.frame(
  mod_id = program_annotations$program_id,
  mod_name = program_annotations$program_name,
  mb = program_annotations$block,
  stringsAsFactors = FALSE
)
mb.colors <- with(program_annotations,
  setNames(block_color[!duplicated(block)], block[!duplicated(block)]))

check_survival_inputs <- function(meta, S, clin) {
  meta_cols <- c("Sample_name_unique", "Patient", "tissueSite", "treatmentPhase")
  clin_cols <- c("Patient", "HR.signature.SBS3.pretreatment.WGS", "residual",
                 "Treatment.strategy", "Stage_FIGO2014", "Age.at.Diagnosis", "osObj")
  stopifnot(all(meta_cols %in% names(meta)), all(clin_cols %in% names(clin)),
            !anyNA(meta$Sample_name_unique), !anyDuplicated(meta$Sample_name_unique),
            !anyNA(clin$Patient), !anyDuplicated(clin$Patient),
            is.matrix(S), is.numeric(S),
            !is.null(rownames(S)), !is.null(colnames(S)),
            !anyNA(rownames(S)), !anyDuplicated(rownames(S)),
            !anyNA(colnames(S)), !anyDuplicated(colnames(S)))
  if (anyNA(match(rownames(S), meta$Sample_name_unique))) {
    stop("Some score rows have no match in the shared metadata.")
  }
  if (anyNA(match(colnames(S), program_annotations$program_id))) {
    stop("Score columns must use the program IDs in the shared annotation table.")
  }
  if (!inherits(clin$osObj, "Surv") || NROW(clin$osObj) != nrow(clin)) {
    stop("clin$osObj must contain the Surv outcome, aligned with clinical rows.")
  }
  invisible(TRUE)
}
