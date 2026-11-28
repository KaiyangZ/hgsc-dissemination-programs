# Weight construction and joint QR least-squares scoring.

build_program_weights <- function(
  A, genes, mod_list,
  split_sign = TRUE,
  min_genes = 10,
  canonicalize_sign = FALSE,   # flip each component once for consistent orientation
  neg_as_magnitude = FALSE,    
  norm = c("l2","l1","none")   # column normalization
){
  norm <- match.arg(norm)
  if (!is.matrix(A)) A <- as.matrix(A)
  p <- nrow(A); k <- ncol(A)
  if (length(genes) != p) stop("length(genes) must equal nrow(A)")
  if (length(mod_list) != k) stop("mod_list must have one data.frame per component")

  # Optionally orient once for consistent "pos/neg" semantics
  if (canonicalize_sign) {
    if (!exists("canonicalize_component", mode = "function"))
      stop("canonicalize_component() not found but canonicalize_sign=TRUE.")
    A <- apply(A, 2, canonicalize_component)
  }

  Wcols <- list()
  meta  <- list()

  for (m in seq_len(k)) {
    dfm <- mod_list[[m]]
    if (!all(c("gene","decision") %in% names(dfm)))
      stop("Each mod_list[[m]] must have columns: gene, decision")

    sel_idx <- match(dfm$gene[dfm$decision], genes)
    sel_idx <- sel_idx[!is.na(sel_idx)]
    if (length(sel_idx) < min_genes) next

    w_full <- A[, m]

    if (split_sign) {
      pos_idx <- sel_idx[ w_full[sel_idx] > 0 ]
      neg_idx <- sel_idx[ w_full[sel_idx] < 0 ]

      if (length(pos_idx) >= min_genes) {
        v <- numeric(p); v[pos_idx] <- w_full[pos_idx]
        s <- switch(norm,
                    l2   = sqrt(sum(v^2)),
                    l1   = sum(abs(v)),
                    none = 1)
        if (!is.finite(s) || s <= .Machine$double.eps) next
        v <- v / s
        nm <- sprintf("C%02d_pos", m)
        Wcols[[nm]] <- v
        meta[[nm]]  <- list(component = m, side = "pos",
                            n_genes = length(pos_idx),
                            neg_as_magnitude = FALSE, norm = norm)
      }

      if (length(neg_idx) >= min_genes) {
        v <- numeric(p)
        if (neg_as_magnitude) {
          # magnitude-style "down": make weights positive
          v[neg_idx] <- abs(w_full[neg_idx])
          side_lbl <- "neg"
        } else {
          # signed "neg": keep negative weights
          v[neg_idx] <- w_full[neg_idx]
          side_lbl <- "neg"
        }
        s <- switch(norm,
                    l2   = sqrt(sum(v^2)),
                    l1   = sum(abs(v)),
                    none = 1)
        if (!is.finite(s) || s <= .Machine$double.eps) next
        v <- v / s
        nm <- sprintf("C%02d_%s", m, side_lbl)
        Wcols[[nm]] <- v
        meta[[nm]]  <- list(component = m, side = side_lbl,
                            n_genes = length(neg_idx),
                            neg_as_magnitude = neg_as_magnitude, norm = norm)
      }

    } else {
      # single module per component (uses signed loadings on all selected genes)
      v <- numeric(p); v[sel_idx] <- w_full[sel_idx]
      s <- switch(norm,
                  l2   = sqrt(sum(v^2)),
                  l1   = sum(abs(v)),
                  none = 1)
      if (!is.finite(s) || s <= .Machine$double.eps) next
      v <- v / s
      nm <- sprintf("C%02d", m)
      Wcols[[nm]] <- v
      meta[[nm]]  <- list(component = m, side = "both",
                          n_genes = length(sel_idx),
                          neg_as_magnitude = FALSE, norm = norm)
    }
  }

  if (!length(Wcols)) stop("No modules passed min_genes.")
  W <- do.call(cbind, Wcols)
  attr(W, "colmap") <- do.call(
    rbind,
    lapply(names(Wcols), function(nm) {
      z <- meta[[nm]]
      data.frame(module = nm,
                 component = z$component,
                 side = z$side,
                 n_genes = z$n_genes,
                 neg_as_magnitude = z$neg_as_magnitude,
                 norm = z$norm,
                 stringsAsFactors = FALSE)
    })
  )
  colnames(W) <- names(Wcols)
  W
}

build_component_weights <- function(
  A, genes, mod_list = NULL,
  use_mask = c("significant","none"),  # "significant" = only called genes; "none" = all genes
  min_genes = 10,                      # only applies when use_mask="significant"
  canonicalize_sign = FALSE,           # flip columns once for consistent orientation?
  norm = c("l2","l1","none")           # column normalization
){
  use_mask <- match.arg(use_mask)
  norm     <- match.arg(norm)
  if (!is.matrix(A)) A <- as.matrix(A)
  p <- nrow(A); k <- ncol(A)
  stopifnot(length(genes) == p)

  # Optional: orient once for consistent direction (else keep original signs)
  if (canonicalize_sign) {
    if (!exists("canonicalize_component", mode = "function"))
      stop("canonicalize_component() not found but canonicalize_sign=TRUE.")
    A <- apply(A, 2, canonicalize_component)
  }

  Wcols <- list()
  meta  <- list()

  for (m in seq_len(k)) {
    w <- A[, m]

    if (use_mask == "significant") {
      if (is.null(mod_list) || length(mod_list) != k)
        stop("mod_list of length k is required when use_mask='significant'.")
      dfm <- mod_list[[m]]
      if (!all(c("gene","decision") %in% names(dfm)))
        stop("Each mod_list[[m]] must have columns: gene, decision")
      idx <- match(dfm$gene[dfm$decision], genes)
      idx <- idx[!is.na(idx)]
      if (length(idx) < min_genes) next  # skip tiny modules
      v <- numeric(p); v[idx] <- w[idx]  # keep signed loadings, zeros elsewhere
      mask_info <- paste0(length(idx), " genes (significant)")
    } else {
      v <- w  # use all genes, signed
      mask_info <- "all genes"
    }

    s <- switch(norm,
                l2   = sqrt(sum(v^2)),
                l1   = sum(abs(v)),
                none = 1)
    if (!is.finite(s) || s <= .Machine$double.eps) next
    v <- v / s

    nm <- sprintf("C%02d", m)
    Wcols[[nm]] <- v
    meta[[nm]] <- list(component = m, mask = mask_info, norm = norm)
  }

  if (!length(Wcols)) stop("No components produced non-empty weights (check min_genes/masks).")
  W <- do.call(cbind, Wcols)
  colnames(W) <- names(Wcols)

  # provenance
  attr(W, "colmap") <- do.call(
    rbind,
    lapply(names(Wcols), function(nm) {
      z <- meta[[nm]]
      data.frame(module = nm,
                 component = z$component,
                 mask = z$mask,
                 norm = z$norm,
                 stringsAsFactors = FALSE)
    })
  )
  W
}


score_samples_qr <- function(X, W, center=TRUE, scale.=TRUE, zscore_output=TRUE){
  stopifnot(is.matrix(X), is.matrix(W), ncol(X)==nrow(W))
  if (center || scale.) X <- scale(X, center=center, scale=scale.)
  qrW <- qr(W)                              
  S   <- t(qr.coef(qrW, t(X)))              # solves W %*% s = x (per sample) in LS sense
  if (zscore_output) S <- scale(S, TRUE, TRUE)
  S
}
