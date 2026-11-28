run_ora_one <- function(genes, gsets_bg, bg_genes) {

  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & genes != ""]
  genes <- intersect(genes, bg_genes)

  D <- length(genes)
  N <- length(bg_genes)

  ov_list <- lapply(gsets_bg, intersect, y = genes)

  K <- vapply(ov_list, length, integer(1))
  S <- vapply(gsets_bg, length, integer(1))

  expected <- D * S / N

  pval <- rep(NA_real_, length(gsets_bg))
  ok <- D > 0 & S > 0 & N > S

  pval[ok] <- phyper(
    q = K[ok] - 1,
    m = S[ok],
    n = N - S[ok],
    k = D,
    lower.tail = FALSE
  )
  padj <- rep(NA_real_, length(pval))
  padj[!is.na(pval)] <- p.adjust(pval[!is.na(pval)], method = "BH")

  fold_enrichment <- ifelse(expected > 0, K / expected, NA_real_)
  gene_ratio <- ifelse(D > 0, K / D, NA_real_)
  bg_ratio <- S / N

  ov_genes <- vapply(ov_list, paste, collapse = ",", character(1))
  ov <- paste0(K, "/", S, " | ", ov_genes)

  stats <- data.frame(
    gset = names(gsets_bg),
    pval = pval,
    padj = padj,
    K = K,
    S = S,
    D = D,
    N = N,
    expected = expected,
    fold_enrichment = fold_enrichment,
    gene_ratio = gene_ratio,
    bg_ratio = bg_ratio,
    ov = ov,
    ov_genes = ov_genes,
    stringsAsFactors = FALSE
  )

  rownames(stats) <- stats$gset

  stats
}
