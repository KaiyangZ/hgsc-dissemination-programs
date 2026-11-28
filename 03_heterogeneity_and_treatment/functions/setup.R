# Shared paths and labels; run numbered scripts from the repository root.
source("config.R")
output_dir <- file.path(cfg$results_dir, "03_heterogeneity_and_treatment")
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
mod_levels_b <- program_annotations$program_name[order(program_annotations$display_order)]
mb.colors <- with(program_annotations,
  setNames(block_color[!duplicated(block)], block[!duplicated(block)]))
ts.colors <- c(Adn = "#7FC97F", Ome = "#FFD92F", Per = "#FC8D62", Asc = "#8DA0CB")

add_program_annotations <- function(x, id_col = "module") {
  i <- match(x[[id_col]], program_annotations$program_id)
  if (anyNA(i)) stop("Unknown program IDs; check the shared annotation table.")
  x$program_name <- program_annotations$program_name[i]
  x$program_block <- program_annotations$block[i]
  x
}

read_shared_inputs <- function() {
  meta <- readRDS(cfg$inputs$metadata)
  S <- readRDS(file.path(cfg$results_dir, "01_tp_derivation", "int", "sample_gm_scores.RDS"))
  stopifnot(all(c("Sample_name_unique", "Patient", "tissueSite", "treatmentPhase") %in% names(meta)),
    is.matrix(S), is.numeric(S),
    !is.null(rownames(S)), !is.null(colnames(S)),
    !anyNA(meta$Sample_name_unique), !anyDuplicated(meta$Sample_name_unique),
    !anyNA(rownames(S)), !anyDuplicated(rownames(S)),
    !anyNA(colnames(S)), !anyDuplicated(colnames(S)))
  # tp.R binds metadata and scores by row position. 
  # do not reorder, drop samples, or rescale scores.
  if (!identical(as.character(meta$Sample_name_unique), rownames(S))) {
    stop("Metadata sample IDs and score row names must match in the same order. ",
      "Use the shared metadata and its corresponding folder 01 score matrix.")
  }
  if (anyNA(match(colnames(S), program_annotations$program_id))) {
    stop("Score columns must use the program IDs in the shared annotation table.")
  }
  list(meta = meta, S = S)
}
