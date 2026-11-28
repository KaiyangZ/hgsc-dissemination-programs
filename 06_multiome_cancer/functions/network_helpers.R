
row_min2 <- function(a, b) {
  x <- cbind(a, b)
  apply(x, 1, function(z) {
    z <- z[is.finite(z)]
    if (length(z) == 0) NA_real_ else min(z)
  })
}

neglog10 <- function(p, floor_value = 1e-300) {
  p <- suppressWarnings(as.numeric(p))
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p) & !is.na(p)
  out[ok] <- -log10(pmax(p[ok], floor_value))
  out
}

rank_desc <- function(x) {
  rank(-x, ties.method = "min", na.last = "keep")
}

cosine_similarity <- function(mat) {
  mat <- as.matrix(mat)
  storage.mode(mat) <- "numeric"
  mat[!is.finite(mat)] <- 0

  denom <- sqrt(colSums(mat^2, na.rm = TRUE))
  mat_norm <- sweep(mat, 2, denom, "/")
  mat_norm[, denom == 0 | !is.finite(denom)] <- 0
  mat_norm[!is.finite(mat_norm)] <- 0

  sim <- crossprod(mat_norm)
  sim <- as.matrix(sim)
  diag(sim) <- 1
  sim[!is.finite(sim)] <- 0

  sim
}

tf_sim_to_edges <- function(sim_mat) {
  sim_mat <- as.matrix(sim_mat)

  idx <- which(upper.tri(sim_mat), arr.ind = TRUE)

  tibble(
    TF1 = rownames(sim_mat)[idx[, 1]],
    TF2 = colnames(sim_mat)[idx[, 2]],
    similarity = sim_mat[idx]
  ) %>%
    filter(is.finite(similarity), !is.na(similarity)) %>%
    arrange(desc(similarity))
}

sparsify_reg_by_tf <- function(reg, q = 0.90, min_targets = 100) {
  reg <- as.matrix(reg)
  storage.mode(reg) <- "numeric"
  reg[!is.finite(reg)] <- 0

  out <- reg * 0

  for (tf in colnames(reg)) {
    x <- reg[, tf]
    pos_idx <- which(is.finite(x) & x > 0)

    if (length(pos_idx) == 0) next

    cutoff <- as.numeric(quantile(x[pos_idx], q, na.rm = TRUE))
    keep <- which(x >= cutoff & x > 0)

    # Ensure each TF retains at least min_targets strongest targets where possible.
    if (length(keep) < min_targets) {
      keep <- pos_idx[order(x[pos_idx], decreasing = TRUE)]
      keep <- keep[seq_len(min(min_targets, length(keep)))]
    }

    out[keep, tf] <- x[keep]
  }

  out <- out[rowSums(out, na.rm = TRUE) > 0,
             colSums(out, na.rm = TRUE) > 0,
             drop = FALSE]

  out
}

make_sparse_edges_from_similarity <- function(sim_mat,
                                              k = 4,
                                              global_q = 0.90,
                                              min_similarity = 0) {
  sim_mat <- as.matrix(sim_mat)
  diag(sim_mat) <- NA_real_

  all_edges <- tf_sim_to_edges(sim_mat)

  if (nrow(all_edges) == 0) {
    return(tibble(TF1 = character(), TF2 = character(), similarity = numeric()))
  }

  global_cut <- as.numeric(quantile(all_edges$similarity, global_q, na.rm = TRUE))

  edges_global <- all_edges %>%
    filter(similarity >= global_cut, similarity >= min_similarity)

  tf_names <- colnames(sim_mat)

  edges_knn <- map_dfr(tf_names, function(tf) {
    x <- sim_mat[tf, ]
    x[tf] <- NA_real_
    ok <- which(is.finite(x) & !is.na(x) & x >= min_similarity)

    if (length(ok) == 0) {
      return(tibble(TF1 = character(), TF2 = character(), similarity = numeric()))
    }

    keep <- ok[order(x[ok], decreasing = TRUE)]
    keep <- keep[seq_len(min(k, length(keep)))]

    tibble(
      TF1 = tf,
      TF2 = names(x)[keep],
      similarity = as.numeric(x[keep])
    )
  })

  bind_rows(edges_global, edges_knn) %>%
    filter(TF1 != TF2, is.finite(similarity), !is.na(similarity)) %>%
    mutate(
      a = pmin(TF1, TF2),
      b = pmax(TF1, TF2)
    ) %>%
    transmute(
      TF1 = a,
      TF2 = b,
      similarity = similarity
    ) %>%
    group_by(TF1, TF2) %>%
    summarise(similarity = max(similarity, na.rm = TRUE), .groups = "drop") %>%
    arrange(desc(similarity))
}
