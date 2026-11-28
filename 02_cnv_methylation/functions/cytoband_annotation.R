getBM_no_cache <- local({
  f <- biomaRt::getBM

  local_env <- new.env(parent = environment(f))
  local_env$.createHash <- function(...) "cache-disabled"
  environment(f) <- local_env

  function(...) {
    f(..., useCache = FALSE)
  }
})

annotate_cytoband <- function(ids, mart, cyto_gr) {
  ids <- unique(as.character(ids))
  ids <- ids[!is.na(ids) & nzchar(ids)]
  if (length(ids) == 0) {
    return(tibble(ensembl_gene_id = character(0), cytoband = character(0)))
  }

  gene_df <- getBM_no_cache(
    attributes = c(
      "ensembl_gene_id", "chromosome_name",
      "start_position", "end_position"
    ),
    filters = "ensembl_gene_id",
    values = ids,
    mart = mart
  ) %>%
    dplyr::filter(
      chromosome_name %in% c(as.character(1:22), "X", "Y")
    ) %>%
    dplyr::mutate(chr = paste0("chr", chromosome_name))

  if (nrow(gene_df) == 0) {
    return(tibble(ensembl_gene_id = ids, cytoband = NA_character_))
  }

  mid <- floor((gene_df$start_position + gene_df$end_position) / 2)

  gene_gr <- GRanges(
    seqnames = gene_df$chr,
    ranges   = IRanges(start = mid, end = mid),
    ensembl_gene_id = gene_df$ensembl_gene_id
  )

  hits <- findOverlaps(gene_gr, cyto_gr)

  out <- tibble(
    ensembl_gene_id = mcols(gene_gr)$ensembl_gene_id[queryHits(hits)],
    cytoband = paste0(
      sub("^chr","", as.character(seqnames(cyto_gr)[subjectHits(hits)])),
      mcols(cyto_gr)$band[subjectHits(hits)]
    )
  ) %>%
    distinct()

  # ensure all input IDs present
  tibble(ensembl_gene_id = ids) %>%
    left_join(out, by = "ensembl_gene_id")
}
