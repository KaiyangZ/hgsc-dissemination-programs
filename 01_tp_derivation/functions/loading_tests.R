# Flip component sign so the top-10% (by |loading|) sum positive
canonicalize_component <- function(w, top_frac = 0.10) {
  if (!is.numeric(w)) return(w)
  p <- length(w); if (p == 0) return(w)
  k_top <- max(1L, floor(top_frac * p))
  idx <- utils::head(order(abs(w), decreasing = TRUE), k_top)
  s <- sum(w[idx], na.rm = TRUE)
  if (is.finite(s) && s < 0) -w else w
}

# Robust null scale (σ0) that won't collapse on sparse vectors.
# Prefer robustbase::Qn if available; else use central-IQR fallback.
robust_sigma0 <- function(w) {
  s <- NA_real_
  if (requireNamespace("robustbase", quietly = TRUE)) {
    s <- tryCatch(robustbase::Qn(w, constant = 1), error = function(e) NA_real_)
  }
  if (!is.finite(s) || s <= .Machine$double.eps) {
    absw <- abs(w)
    central <- w[absw <= stats::quantile(absw, 0.6, na.rm = TRUE)]
    s <- stats::IQR(central, na.rm = TRUE) / 1.349
    if (!is.finite(s) || s <= .Machine$double.eps) {
      nz <- w[w != 0]
      s <- if (length(nz) >= 10) stats::IQR(nz, na.rm = TRUE) / 1.349 else stats::sd(w, na.rm = TRUE)
      if (!is.finite(s) || s <= .Machine$double.eps) s <- 1.0
    }
  }
  s
}

# significant loadings
compute_modules <- function(A, genes, alpha_q = 1e-5) {
  if (!is.matrix(A)) A <- as.matrix(A)
  p <- nrow(A); k <- ncol(A)
  if (length(genes) != p) stop("length(genes) must equal nrow(A)")
  if (k < 1L || p < 1L) stop("A must be p x k with p,k >= 1")
  A_ref <- apply(A, 2, canonicalize_component)
  results <- vector("list", k)
  for (m in seq_len(k)) {
    w <- A_ref[, m]
    sigma0 <- robust_sigma0(w)
    z <- w / sigma0
    z[!is.finite(z)] <- 0
    pvals <- 2 * pnorm(-abs(z))
    q <- p.adjust(pvals, "BH")
    decision <- (q <= alpha_q)
    df <- data.frame(gene = genes, loading = w, z = z, q = q,
                     decision = decision, stringsAsFactors = FALSE)
    df <- df[order(abs(df$loading), decreasing = TRUE), ]
    rownames(df) <- NULL
    results[[m]] <- df
  }
  names(results) <- paste0("component_", seq_len(k))
  results
}
