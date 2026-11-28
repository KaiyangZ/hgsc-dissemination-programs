# Run each numbered script in a separate R process from the repository root.
source("config.R")
paths <- cfg$cnv_methylation
output_dir <- file.path(cfg$results_dir, "02_cnv_methylation")
for (d in c("int", "tables", "figures")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
table_file <- function(name) file.path(output_dir, "tables", name)
fig_file <- function(name) file.path(output_dir, "figures", name)
tp_int_file <- function(name) file.path(cfg$results_dir, "01_tp_derivation", "int", name)

program_annotations <- read.delim(
  file.path(cfg$annotations_dir, "tp_program_annotations.tsv"),
  check.names = FALSE, stringsAsFactors = FALSE
)
program_name <- function(id) {
  program_annotations$program_name[match(id, program_annotations$program_id)]
}
add_program_annotations <- function(x) {
  i <- match(x$module, program_annotations$program_id)
  if (anyNA(i)) stop("Unknown program IDs in results; check the shared annotation table.")
  x$program_name <- program_annotations$program_name[i]
  x$program_block <- program_annotations$block[i]
  x
}
mb.colors <- with(program_annotations,
  setNames(block_color[!duplicated(block)], block[!duplicated(block)]))
