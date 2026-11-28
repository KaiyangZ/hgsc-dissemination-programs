# Paths and small input/annotation helpers for this analysis.
if (!file.exists("config.R") || !dir.exists("01_tp_derivation/functions")) {
  stop("Run Rscript from the repository root containing config.R and 01_tp_derivation/.")
}
source("config.R")
output_dir <- file.path(cfg$results_dir, "01_tp_derivation")
for (d in c("int", "figures", "tables", "sessions")) {
  dir.create(file.path(output_dir, d), recursive = TRUE, showWarnings = FALSE)
}
int_file <- function(name) file.path(output_dir, "int", name)
fig_file <- function(name) file.path(output_dir, "figures", name)
table_file <- function(name) file.path(output_dir, "tables", name)
resource_file <- function(name) file.path(cfg$annotations_dir, name)

require_input <- function(path) {
  if (!is.character(path) || length(path) != 1L || !file.exists(path)) {
    stop("Required input is missing: ", path, ". See config.R and 01_tp_derivation/README.md.")
  }
  invisible(path)
}
read_required <- function(path) {
  require_input(path)
  readRDS(path)
}
read_input <- read_required

read_gene_info <- function() {
  require_input(cfg$inputs$gene_info)
  x <- read.table(cfg$inputs$gene_info, header = TRUE, sep = "\t", stringsAsFactors = FALSE)
  stopifnot(all(c("geneID", "uniqName", "geneType") %in% names(x)))
  x
}

validate_expression <- function(x) {
  stopifnot(is.matrix(x), is.numeric(x), all(is.finite(x)),
            !is.null(rownames(x)), !is.null(colnames(x)),
            !anyNA(rownames(x)), !anyNA(colnames(x)),
            !anyDuplicated(rownames(x)), !anyDuplicated(colnames(x)))
  invisible(x)
}

validate_fit <- function(fit, x) {
  validate_expression(x)
  A <- fit$consensus_A
  stopifnot(is.matrix(A), nrow(A) == nrow(x), ncol(A) == 24L, all(is.finite(A)))
  if (!is.null(rownames(A)) && !identical(rownames(A), rownames(x))) {
    stop("ICA loading rows do not match expression gene order. Restore matching inputs.")
  }
  invisible(fit)
}

read_annotations <- function() {
  path <- resource_file("tp_program_annotations.tsv")
  require_input(path)
  x <- read.delim(path, check.names = FALSE, stringsAsFactors = FALSE)
  x <- x[order(x$display_order), , drop = FALSE]
  stopifnot(!anyDuplicated(x$program_id), !anyDuplicated(x$program_name),
            !anyNA(x), nrow(x) == 25L)
  x
}

load_plot_annotations <- function(program_ids) {
  a <- read_annotations()
  if (!setequal(program_ids, a$program_id)) {
    stop("Retained program IDs differ from the annotation table.")
  }
  list(
    mod_annot_df = data.frame(mod_id = a$program_id, mod_name = a$program_name,
                              mb = a$block, stringsAsFactors = FALSE),
    mod_annot_s = setNames(a$program_name, a$program_id),
    mb.colors = setNames(a$block_color[!duplicated(a$block)], a$block[!duplicated(a$block)])
  )
}

read_markers <- function(panel) {
  path <- resource_file("tp_representative_markers.tsv")
  require_input(path)
  d <- read.delim(path, stringsAsFactors = FALSE)
  d <- d[d$panel == panel, , drop = FALSE]
  ids <- unique(d$program_id)
  setNames(lapply(ids, function(id) {
    s <- d[d$program_id == id, , drop = FALSE]
    s$gene[order(s$marker_rank)]
  }), ids)
}

