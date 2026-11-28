# Shared paths. Run all scripts from the repository root.
source("config.R")
output_dir <- file.path(cfg$results_dir, "07_multiome_tme")
for (d in c("int", "tables", "figures")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
table_file <- function(name) file.path(output_dir, "tables", name)
fig_file <- function(name) file.path(output_dir, "figures", name)
