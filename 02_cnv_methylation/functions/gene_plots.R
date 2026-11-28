plot_cnv_volcano <- function(df,
                         out_pdf,
                         title,
                         fdr_col = "FDR_after_lmm_within_module",
                         beta_col = "beta",
                         gene_id_col = "gene",      # ensembl id
                         gene_name_col = "geneName",
                         top_n = 4,
                         top_mode = c("abs", "pos", "neg"),
                         mart,
                         cyto_gr,
                         width = 4,
                         height = 4) {
  top_mode <- match.arg(top_mode)

  stopifnot(all(c(fdr_col, beta_col, gene_id_col, gene_name_col) %in% names(df)))

  dd <- df %>%
    mutate(
      .beta = .data[[beta_col]],
      .fdr  = .data[[fdr_col]],
      .gid  = as.character(.data[[gene_id_col]]),
      .gname= as.character(.data[[gene_name_col]])
    )

  # choose top genes
  ord <- dplyr::case_when(
    top_mode == "abs" ~ order(abs(dd$.beta), decreasing = TRUE, na.last = NA),
    top_mode == "pos" ~ order(dd$.beta, decreasing = TRUE, na.last = NA),
    top_mode == "neg" ~ order(dd$.beta, decreasing = FALSE, na.last = NA)
  )

  top_ids <- dd$.gid[ord]
  top_ids <- head(top_ids, top_n)

  # cytoband annotation only for top genes
  cb <- annotate_cytoband(top_ids, mart = mart, cyto_gr = cyto_gr)

  dd <- dd %>%
    left_join(cb, by = c(".gid" = "ensembl_gene_id")) %>%
    mutate(
      is_top = .gid %in% top_ids,
      label = ifelse(is_top,
                     ifelse(!is.na(cytoband),
                            paste0(.gname, " (", cytoband, ")"),
                            .gname),
                     NA_character_),
      y = -log10(.fdr)
    )

  pdf(out_pdf, width = width, height = height)
  print(
    ggplot(dd, aes(x = .beta, y = y)) +
      geom_point(color = "grey70", size = 2, alpha = 0.7) +
      geom_point(data = subset(dd, is_top), color = "#D73027", size = 3) +
      geom_text_repel(
        data = subset(dd, is_top),
        aes(label = label),
        size = 3,
        hjust = 1,
        nudge_x = -0.03,
        direction = "y",
        segment.color = "grey50",
        min.segment.length = 0,
        max.overlaps = Inf
      ) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank()) +
      labs(
        title = title,
        x = "Standardized effect size (β)",
        y = "-log10FDR"
      )
  )
  dev.off()

  invisible(dd)
}

plot_methylation_volcano <- function(df,
                         out_pdf,
                         title,
                         fdr_col = "FDR_after_lmm_within_module",
                         beta_col = "beta",
                         gene_id_col = "gene",      # ensembl id
                         gene_name_col = "geneName",
                         top_n = 4,
                         top_mode = c("abs", "pos", "neg"),
                         width = 4,
                         height = 4) {
  top_mode <- match.arg(top_mode)

  stopifnot(all(c(fdr_col, beta_col, gene_id_col, gene_name_col) %in% names(df)))

  dd <- df %>%
    mutate(
      .beta = .data[[beta_col]],
      .fdr  = .data[[fdr_col]],
      .gid  = as.character(.data[[gene_id_col]]),
      .gname= as.character(.data[[gene_name_col]])
    )

  # choose top genes
  ord <- dplyr::case_when(
    top_mode == "abs" ~ order(abs(dd$.beta), decreasing = TRUE, na.last = NA),
    top_mode == "pos" ~ order(dd$.beta, decreasing = TRUE, na.last = NA),
    top_mode == "neg" ~ order(dd$.beta, decreasing = FALSE, na.last = NA)
  )

  top_ids <- dd$.gid[ord]
  top_ids <- head(top_ids, top_n)

  dd <- dd %>%
    mutate(
      is_top = .gid %in% top_ids,
      label = ifelse(is_top,
                     .gname,
                     NA_character_),
      y = -log10(.fdr)
    )

  pdf(out_pdf, width = width, height = height)
  print(
    ggplot(dd, aes(x = .beta, y = y)) +
      geom_point(color = "grey70", size = 2, alpha = 0.7) +
      geom_point(data = subset(dd, is_top), color = "#D73027", size = 3) +
      geom_text_repel(
        data = subset(dd, is_top),
        aes(label = label),
        size = 3,
        hjust = 1,
        nudge_x = -0.03,
        direction = "y",
        segment.color = "grey50",
        min.segment.length = 0,
        max.overlaps = Inf
      ) +
      theme_minimal(base_size = 12) +
      theme(panel.grid.minor = element_blank()) +
      labs(
        title = title,
        x = "Standardized effect size (β)",
        y = "-log10FDR"
      )
  )
  dev.off()

  invisible(dd)
}
