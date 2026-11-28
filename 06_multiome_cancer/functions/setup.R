# Shared paths. Run each numbered script from the repository root.
source("config.R")
if (is.null(cfg$multiome_cancer)) {
  stop("Missing multiome_cancer paths in the repository-root config.R.")
}
output_dir <- file.path(cfg$results_dir, "06_multiome_cancer")
for (d in c("int", "tables", "figures")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
table_file <- function(name) file.path(output_dir, "tables", name)
fig_file <- function(name) file.path(output_dir, "figures", name)
linger_file <- function(name) file.path(cfg$multiome_cancer$linger_run_dir, "out", name)

# state names: C04_pos/C04A = Mes-ECM; C15_pos/C15A = Mechano-EMP.
cancer_state_levels <- c("dual-low", "Mechano-EMP-high", "Mes-ECM-high", "dual-high")

plot_state_levels <- c("dual-low", "Mes-ECM-high", "Mechano-EMP-high", "dual-high")
comparison_levels <- paste(c("dual-high", "Mes-ECM-high", "Mechano-EMP-high"), "vs dual-low")


legacy_cancer_states <- c(
  "C04A_low_C15A_low" = "dual-low",
  "C04A_low_C15A_high" = "Mechano-EMP-high",
  "C04A_high_C15A_low" = "Mes-ECM-high",
  "C04A_high_C15A_high" = "dual-high"
)

normalize_cancer_metadata <- function(meta) {
  columns <- intersect(c("cancer_state", "C04_C15_status"), colnames(meta))
  if (!length(columns)) stop("Metadata must contain cancer_state or legacy C04_C15_status.")
  converted <- lapply(columns, function(column) {
    x <- as.character(meta[[column]])
    old <- !is.na(x) & x %in% names(legacy_cancer_states)
    x[old] <- unname(legacy_cancer_states[x[old]])
    if (any(!is.na(x) & !x %in% cancer_state_levels)) {
      stop("Unrecognized cancer-state values in ", column, ".")
    }
    x
  })
  if (length(converted) == 2L && !identical(converted[[1]], converted[[2]])) {
    stop("cancer_state and legacy C04_C15_status disagree.")
  }
  meta$cancer_state <- factor(converted[[1]], levels = cancer_state_levels)
  meta[["C04_C15_status"]] <- NULL
  meta
}

normalize_state_comparisons <- function(x) {
  x <- as.character(x)
  for (old in names(legacy_cancer_states)) {
    x <- gsub(old, legacy_cancer_states[[old]], x, fixed = TRUE)
  }
  x
}
