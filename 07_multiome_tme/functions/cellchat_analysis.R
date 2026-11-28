# CellChat group labels and differential-detection helpers.
# Internal state IDs are retained in all calculations and saved objects.
CANCER_STATES <- c(
  "dual-low", "Mes-ECM-high", "Mechano-EMP-high", "dual-high"
)

STROMA_CT <- c(
  "CAF", "Resident fibroblast",
  "Vascular endothelial cell", "Lymphatic endothelial cell",
  "Pericyte", "Adipocytes"
)

IMMUNE_CT <- c(
  "Macrophage (MS4A6A+)", "Macrophage (SPP1+)",
  "T cell", "NK cell", "B cell", "Plasma cell",
  "Conventional dendritic cell", "Plasmacytoid dendritic cell"
)

CELLTYPE_LEVELS <- c(
  CANCER_STATES,
  "CAF", "Resident fibroblast",
  "Vascular endothelial cell", "Lymphatic endothelial cell", "Pericyte",
  "Adipocytes",
  "Macrophage (MS4A6A+)", "Macrophage (SPP1+)",
  "T cell", "NK cell", "B cell", "Plasma cell",
  "Conventional dendritic cell", "Plasmacytoid dendritic cell"
)

intersect_lr_by_target_state <- function(df, celltypes, target_states) {
  out <- vector("list", length(celltypes))
  names(out) <- celltypes

  for (ct in celltypes) {
    df_ct <- subset(df, tme == ct & target_state %in% target_states)

    if (nrow(df_ct) == 0) {
      out[[ct]] <- character(0)
      next
    }

    split_lr <- split(df_ct$lr, df_ct$target_state)

    if (!all(target_states %in% names(split_lr))) {
      out[[ct]] <- character(0)
    } else {
      out[[ct]] <- Reduce(intersect, split_lr[target_states])
    }
  }

  out
}

extract_lr_cancer_tme <- function(cellchat_p,
  target_states = c("Mes-ECM-high", "Mechano-EMP-high", "dual-high"),
  dual_low = "dual-low",
  tme_types = NULL,
  lr_names = NULL,
  direction = c("either", "target_to_tme", "tme_to_target", "both"),
  p_sig = 0.05,
  require_finite = TRUE) {
  direction <- match.arg(direction)

  stopifnot(length(dim(cellchat_p)) == 3)

  celltypes <- dimnames(cellchat_p)[[1]]
  stopifnot(!is.null(celltypes))
  stopifnot(identical(dimnames(cellchat_p)[[1]], dimnames(cellchat_p)[[2]]))

  if (is.null(lr_names)) {
    lr_names <- dimnames(cellchat_p)[[3]]
    if (is.null(lr_names)) {
      lr_names <- paste0("LR_", seq_len(dim(cellchat_p)[3]))
    }
  }

  stopifnot(all(target_states %in% celltypes))
  stopifnot(dual_low %in% celltypes)

  if (is.null(tme_types)) {
    cancer_like <- unique(c(target_states, dual_low))
    tme_types <- setdiff(celltypes, cancer_like)
  } else {
    stopifnot(all(tme_types %in% celltypes))
  }

  get_sig_mask <- function(p_a_to_b, p_b_to_a) {
    ok <- if (require_finite) {
      is.finite(p_a_to_b) & is.finite(p_b_to_a)
    } else {
      rep(TRUE, length(p_a_to_b))
    }

    sig <- switch(
      direction,
      target_to_tme = (p_a_to_b < p_sig),
      tme_to_target = (p_b_to_a < p_sig),
      either = (p_a_to_b < p_sig) | (p_b_to_a < p_sig),
      both = (p_a_to_b < p_sig) & (p_b_to_a < p_sig)
    )

    ok & sig
  }

  get_nonsig_mask <- function(p_a_to_b, p_b_to_a) {
    ok <- if (require_finite) {
      is.finite(p_a_to_b) & is.finite(p_b_to_a)
    } else {
      rep(TRUE, length(p_a_to_b))
    }

    nonsig <- switch(
      direction,
      target_to_tme = (p_a_to_b >= p_sig),
      tme_to_target = (p_b_to_a >= p_sig),
      either = (p_a_to_b >= p_sig) & (p_b_to_a >= p_sig),
      both = (p_a_to_b >= p_sig) | (p_b_to_a >= p_sig)
    )

    ok & nonsig
  }

  out <- list()
  k <- 1L

  for (ts in target_states) {
    for (tme in tme_types) {
      p_t_ab <- cellchat_p[ts,  tme, ]
      p_t_ba <- cellchat_p[tme, ts,  ]
      sig_target <- get_sig_mask(p_t_ab, p_t_ba)

      p_d_ab <- cellchat_p[dual_low, tme, ]
      p_d_ba <- cellchat_p[tme, dual_low, ]
      nonsig_duallow <- get_nonsig_mask(p_d_ab, p_d_ba)

      keep <- sig_target & nonsig_duallow
      if (!any(keep)) next

      out[[k]] <- data.frame(
        target_state    = ts,
        tme             = tme,
        direction       = direction,
        lr              = lr_names[keep],
        p_target_to_tme = as.numeric(p_t_ab[keep]),
        p_tme_to_target = as.numeric(p_t_ba[keep]),
        p_dual_to_tme   = as.numeric(p_d_ab[keep]),
        p_tme_to_dual   = as.numeric(p_d_ba[keep]),
        stringsAsFactors = FALSE
      )
      k <- k + 1L
    }
  }

  if (length(out) == 0L) {
    return(data.frame(
      target_state = character(),
      tme = character(),
      direction = character(),
      lr = character(),
      p_target_to_tme = numeric(),
      p_tme_to_target = numeric(),
      p_dual_to_tme = numeric(),
      p_tme_to_dual = numeric(),
      stringsAsFactors = FALSE
    ))
  }

  do.call(rbind, out)
}

compute_lr_sets <- function(cellchat, target_states, tme_types) {
  c2t <- extract_lr_cancer_tme(
    cellchat@net$pval,
    target_states = target_states,
    tme_types = tme_types,
    direction = "target_to_tme"
  )

  t2c <- extract_lr_cancer_tme(
    cellchat@net$pval,
    target_states = target_states,
    tme_types = tme_types,
    direction = "tme_to_target"
  )

  list(
    c2t = c2t,
    t2c = t2c,
    c2t_stroma = intersect_lr_by_target_state(c2t, STROMA_CT, target_states),
    c2t_immune = intersect_lr_by_target_state(c2t, IMMUNE_CT, target_states),
    t2c_stroma = intersect_lr_by_target_state(t2c, STROMA_CT, target_states),
    t2c_immune = intersect_lr_by_target_state(t2c, IMMUNE_CT, target_states)
  )
}
