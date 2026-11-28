# CSI utilities, leave-one-patient-out similarity and pairwise LDA.
# Retained numerical expressions are from seeding_drivers_tCSI_LOMO_parallel.R.

`%||%` <- function(a, b) { if (is.null(a)) return(b); if (is.atomic(a) && length(a)==1L && is.na(a)) return(b); a }
clip01 <- function(x, eps=1e-6) pmin(pmax(as.numeric(x), eps), 1 - eps)
smithson_verkuilen <- function(y) { n <- sum(is.finite(y)); if (n<=1) return(y); (y*(n-1)+0.5)/n }
inv_smithson <- function(mu, n_eff){ (n_eff*mu - 0.5) / pmax(n_eff-1, 1) }
safe_sd <- function(x){ s <- sd(x, na.rm=TRUE); if (!is.finite(s) || s==0) NA_real_ else s }
present <- function(nms, in_df) intersect(nms, names(in_df))
require_cols <- function(df, cols, nm="data"){
  miss <- setdiff(cols, names(df)); if (length(miss)) stop(nm," missing: ",paste(miss,collapse=", "))
  invisible(TRUE)
}
Zsd <- function(x){
  m <- mean(x, na.rm=TRUE)
  s <- sd(x, na.rm=TRUE); if (!is.finite(s) || s == 0) s <- 1
  (x - m) / s
}

module_id_from_feature <- function(feature){
  x <- as.character(feature)
  out <- stringr::str_extract(x, "^C[0-9]+[A-Za-z]?")
  out[is.na(out) | !nzchar(out)] <- NA_character_
  out
}
exclude_feature_cols <- function(cols, exclude_regex=NULL){
  if (is.null(exclude_regex) || !nzchar(exclude_regex)) return(cols)
  cols[!grepl(exclude_regex, cols)]
}
module_exclude_regex <- function(module_id){
  if (is.na(module_id) || !nzchar(module_id)) return(NULL)
  paste0("^", module_id, "($|_)")
}

## ---------------- LOO similarity --------------------------------------------
build_site_similarity_LOO <- function(meta, feat_regex="^C[0-9]+$", method=c("pearson","cosine"),
  exclude_regex=NULL){
  method <- match.arg(method); require_cols(meta, c("patient","site"), "meta")
  feat_cols <- grep(feat_regex, names(meta), value=TRUE)
  feat_cols <- exclude_feature_cols(feat_cols, exclude_regex)
  if (!length(feat_cols)) stop("No similarity features match '", feat_regex,
    "' after applying exclude_regex=", exclude_regex %||% "<none>", ".")
  Sps <- meta %>% dplyr::group_by(patient, site) %>%
    dplyr::summarise(across(all_of(feat_cols), ~ median(.x, na.rm=TRUE)), .groups="drop")

  pats  <- unique(Sps$patient)
  sites <- sort(unique(Sps$site))
  S_list <- split(Sps, Sps$site)

  sim_fun <- function(a,b,method){
    idx <- is.finite(a)&is.finite(b); if (!any(idx)) return(NA_real_)
    a<-a[idx]; b<-b[idx]
    if (method=="cosine") {
      den <- sqrt(sum(a*a))*sqrt(sum(b*b)); if (den<=0) return(NA_real_)
      sum(a*b)/den
    } else {
      (stats::cor(a,b,use="complete.obs")+1)/2
    }
  }

  out <- vector("list", length(pats)*length(sites)^2); k <- 0L
  for (pi in pats) {
    src_i <- Sps[Sps$patient==pi, , drop=FALSE]
    for (from_site in sites) {
      a_row <- src_i[src_i$site==from_site, feat_cols, drop=FALSE]
      if (!nrow(a_row)) next; a_vec <- as.numeric(a_row[1, ])
      for (to_site in sites) {
        if (identical(to_site, from_site)) next
        Bdf  <- S_list[[as.character(to_site)]]
        B_loo <- Bdf[Bdf$patient!=pi, feat_cols, drop=FALSE]
        if (!nrow(B_loo)) next
        cB <- vapply(B_loo, function(col) median(col, na.rm=TRUE), numeric(1))
        w <- sim_fun(a_vec, cB, method)
        if (is.finite(w)) {
          # keep row even if w<0; zero-weight negatives
          w <- pmin(pmax(w, 0), 0.999)
          k <- k+1L
          out[[k]] <- tibble(patient=pi, from=as.character(from_site), to=as.character(to_site), w_sim=w)
        }
      }
    }
  }
  dplyr::bind_rows(out)
}
log_sim_coverage <- function(sim_tbl, source_site, outdir=NULL, prefix="similarity_coverage.csv"){
  cov <- sim_tbl %>% dplyr::filter(from==source_site) %>%
    dplyr::group_by(to) %>% dplyr::summarise(cov = mean(is.finite(w_sim) & w_sim > 0), .groups="drop")
  if (nrow(cov)) {
    msg <- paste0("LOO similarity coverage (usable, w>0) for from=", source_site, ": ",
      paste(sprintf("%s=%.1f%%", cov$to, 100*cov$cov), collapse=", "))
    message(msg)
    if (!is.null(outdir)) try(readr::write_csv(cov, file.path(outdir,prefix)), silent=TRUE)
  }
}

## ---------------- CSI (unified pairwise) -------------------------------------
Fscore_1way <- function(x, g){
  m <- tapply(x, g, function(v) mean(v, na.rm=TRUE))
  n <- tapply(x, g, function(v) sum(is.finite(v)))
  m_all <- mean(x, na.rm=TRUE)
  kb <- sum(n * (m - m_all)^2, na.rm=TRUE) / (length(m) - 1 + 1e-9)
  kw <- sum(tapply(x, g, function(v) sum((v - mean(v, na.rm=TRUE))^2, na.rm=TRUE)), na.rm=TRUE) /
  (sum(n) - length(m) + 1e-9)
  kb / (kw + 1e-9)
}
soften_post <- function(p, T=1){
  P <- as.matrix(p)
  if (T <= 1) return(P)
  P[P <= 1e-12] <- 1e-12
  E <- exp(log(P)/T)
  E / rowSums(E)
}
build_CSI_LOPO <- function(meta, feat_regex="^C[0-9]+$", exclude_regex=NULL,
  pair_from=NULL, pair_to=NULL,
  prior_mode=c("uniform","empirical","blend"),
  prior_blend_alpha=0.5,
  max_p=150,
  post_temp=1.8,
  diag_out=NULL) {
  prior_mode <- match.arg(prior_mode)
  require_cols(meta, c("patient","site"), "meta")
  feat_cols <- grep(feat_regex, names(meta), value=TRUE)
  feat_cols <- exclude_feature_cols(feat_cols, exclude_regex)
  if (!length(feat_cols)) stop("CSI: no features match '", feat_regex,
    "' after applying exclude_regex=", exclude_regex %||% "<none>", ".")
  if (is.null(pair_from) || is.null(pair_to) || identical(pair_from, pair_to))
  stop("build_CSI_LOPO(): pair_from and pair_to must be two distinct sites.")

  Sps <- meta %>% dplyr::group_by(patient, site) %>%
    dplyr::summarise(across(all_of(feat_cols), ~ median(.x, na.rm=TRUE)), .groups="drop")

  pats  <- unique(Sps$patient)
  keep_sites <- unique(c(pair_from, pair_to))
  out   <- vector("list", length(pats)); k <- 0L
  # diagnostics
  n_skipped_singleton <- 0L

  for (pi in pats) {
    trn <- Sps %>% dplyr::filter(patient != pi, site %in% keep_sites)
    tst <- Sps %>% dplyr::filter(patient == pi, site %in% keep_sites)
    if (!nrow(tst) || !nrow(trn)) next

    sdv_all <- vapply(trn[feat_cols], safe_sd, numeric(1))
    use_feats <- feat_cols[is.finite(sdv_all) & sdv_all > 0]
    if (length(use_feats) < 3L) next

    ## Discriminative top-k by ANOVA-F (fallback: variance)
    grp_full <- droplevels(factor(trn$site))
    keep_lvls0 <- names(which(table(grp_full) >= 2L))
    keep0 <- grp_full %in% keep_lvls0
    tr0   <- trn[keep0, , drop=FALSE]
    grp0  <- droplevels(factor(tr0$site))
    if (nlevels(grp0) < 2L) { n_skipped_singleton <- n_skipped_singleton + 1L; next }

    Fv <- try(vapply(as.data.frame(tr0[use_feats]), Fscore_1way, numeric(1), g=grp0), silent=TRUE)
    if (inherits(Fv, "try-error") || !length(Fv) || !any(is.finite(Fv))) {
      vtr <- vapply(trn[use_feats], var, numeric(1), na.rm=TRUE)
      use_feats2 <- names(sort(vtr, decreasing=TRUE))[seq_len(min(max_p, sum(is.finite(vtr))))]
    } else {
      use_feats2 <- names(sort(Fv, decreasing=TRUE))[seq_len(min(max_p, sum(is.finite(Fv))))]
    }

    Xtr <- as.matrix(trn[, use_feats2, drop=FALSE])
    mu  <- colMeans(Xtr, na.rm=TRUE)
    sdv <- apply(Xtr, 2, sd, na.rm=TRUE); sdv[!is.finite(sdv) | sdv == 0] <- 1
    Ztr <- sweep(sweep(Xtr, 2, mu, "-"), 2, sdv, "/")
    Zts <- sweep(sweep(as.matrix(tst[, use_feats2, drop=FALSE]), 2, mu, "-"), 2, sdv, "/")

    grp_tr <- droplevels(factor(trn$site))
    keep_lvls <- names(which(table(grp_tr) >= 2L))
    keep <- grp_tr %in% keep_lvls
    Ztr  <- Ztr[keep, , drop=FALSE]
    grp_tr <- droplevels(grp_tr[keep])
    if (nlevels(grp_tr) < 2L) { n_skipped_singleton <- n_skipped_singleton + 1L; next }

    # Priors (pairwise)
    if (prior_mode == "empirical") {
      pri_tbl <- prop.table(table(grp_tr)); pri <- as.numeric(pri_tbl); names(pri) <- names(pri_tbl)
    } else if (prior_mode == "uniform") {
      K <- nlevels(grp_tr); pri <- rep(1/K, K); names(pri) <- levels(grp_tr)
    } else { # blend
      emp <- prop.table(table(grp_tr))
      unif <- rep(1/nlevels(grp_tr), nlevels(grp_tr)); names(unif) <- names(emp)
      pri <- prior_blend_alpha*as.numeric(unif) + (1-prior_blend_alpha)*as.numeric(emp)
      names(pri) <- names(emp)
    }

    fit <- try(MASS::lda(x = Ztr, grouping = grp_tr, prior = pri, tol = 1e-4), silent = TRUE)
    if (inherits(fit, "try-error")) next
    post <- try(predict(fit, newdata = Zts)$posterior, silent = TRUE); if (inherits(post, "try-error")) next
    post <- soften_post(post, T = post_temp)

    for (r in seq_len(nrow(tst))) {
      src_site <- as.character(tst$site[r]); tgt_site <- setdiff(keep_sites, src_site)
      if (!length(tgt_site) || !tgt_site %in% colnames(post)) next
      k <- k + 1L
      out[[k]] <- tibble(patient = tst$patient[r], from = src_site, to = tgt_site, csi_edge = as.numeric(post[r, tgt_site]))
    }
  }
  if (!is.null(diag_out)) {
    try(readr::write_csv(tibble(n_skipped_singleton = n_skipped_singleton),
        file.path(diag_out, sprintf("csi_pairwise_train_class_balance__%s_vs_%s.csv", pair_from, pair_to))),
      silent=TRUE)
  }
  dplyr::bind_rows(out)
}

make_csi_outcome <- function(sim_tbl, meta,
  source_site="Adn", mode=c("any","edge"), target_site=NULL,
  direction=c("out","in"),
  # Unified CSI controls:
  csi_prior_mode_pairwise="uniform",   # uniform|empirical|blend
  csi_prior_blend_alpha=0.5,
  csi_max_p=150,
  csi_post_temp=1.8,
  csi_feat_regex="^C[0-9]+$",
  csi_exclude_regex=NULL,
  outdir=NULL){
  mode <- match.arg(mode); direction <- match.arg(direction)

  if (mode=="edge") {
    CSI <- build_CSI_LOPO(
      meta, feat_regex=csi_feat_regex, exclude_regex=csi_exclude_regex,
      pair_from = if (direction=="out") source_site else target_site,
      pair_to   = if (direction=="out") target_site else source_site,
      prior_mode = csi_prior_mode_pairwise,
      prior_blend_alpha = csi_prior_blend_alpha,
      max_p = csi_max_p,
      post_temp = csi_post_temp,
      diag_out = outdir
    )
    base <- CSI %>% dplyr::filter(if (direction=="out") from==source_site else to==source_site)
    # strict edge filter matching direction
    base <- dplyr::filter(base, if (direction=="out") to == target_site else from == target_site)
  } else {
    to_sites <- setdiff(sort(unique(meta$site)), source_site)
    CSI_list <- lapply(to_sites, function(ts) build_CSI_LOPO(
        meta, feat_regex=csi_feat_regex, exclude_regex=csi_exclude_regex,
        pair_from = source_site, pair_to = ts,
        prior_mode = csi_prior_mode_pairwise,
        prior_blend_alpha = csi_prior_blend_alpha,
        max_p = csi_max_p,
        post_temp = csi_post_temp,
        diag_out = outdir
      ))
    CSI <- dplyr::bind_rows(CSI_list)
    base <- CSI %>% dplyr::filter(if (direction=="out") from==source_site else to==source_site)
  }

  dd <- base %>%
    dplyr::left_join(sim_tbl, by=c("patient","from","to")) %>%
    dplyr::mutate(Y_edge = clip01(csi_edge))

  if (length(unique(dd$from)) == 1L) log_sim_coverage(sim_tbl, unique(dd$from), outdir)

  if (!is.null(outdir)) {
    try(
      dd %>% dplyr::group_by(patient) %>%
        dplyr::summarise(k_edges_usable = sum(is.finite(w_sim) & w_sim>0), .groups="drop") %>%
        readr::write_csv(file.path(outdir, "csi_edges_per_patient.csv")),
      silent = TRUE
    )
  }

  out_raw <- dd %>%
    dplyr::group_by(patient) %>%
    dplyr::summarise(
      Y = {
        p_loc <- clip01(Y_edge); w_loc <- as.numeric(w_sim)
        ok_w  <- is.finite(w_loc) & (w_loc > 0)
        ok    <- ok_w & is.finite(p_loc)
        if (any(ok)) sum(w_loc[ok] * p_loc[ok]) / sum(w_loc[ok]) else NA_real_
      },
      k_edges = {
        p_loc <- clip01(Y_edge); w_loc <- as.numeric(w_sim)
        ok_w  <- is.finite(w_loc) & (w_loc > 0)
        ok    <- ok_w & is.finite(p_loc)
        sum(ok)
      },
      .groups="drop"
    )

  if (!is.null(outdir)) try({
      out_raw %>%
        dplyr::mutate(is_na = !is.finite(Y)) %>%
        dplyr::summarise(n_patients = dplyr::n(), n_na = sum(is_na), frac_na = mean(is_na)) %>%
        readr::write_csv(file.path(outdir, "csi_anyout_na_drop_summary.csv"))
    }, silent=TRUE)

  out <- out_raw %>% dplyr::filter(is.finite(Y))
  per_edge <- dd %>% dplyr::select(patient, from, to, Y_edge)
  return(list(dat=out, per_edge=per_edge))
}
