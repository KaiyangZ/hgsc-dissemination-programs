# Site-specific Cox models and within-site multiple-testing correction.

.neglog10_safe <- function(p) {
  out <- rep(NA_real_, length(p))
  ok <- is.finite(p) & p > 0
  out[ok] <- -log10(p[ok])
  out
}

.fit_cox_one <- function(
    dat,
    adj.SBS3.resid = FALSE,
    adj.stage = FALSE,
    adj.age = FALSE
) {

  covars <- c("score", "Treatment.strategy")

  if (adj.SBS3.resid) {
    covars <- c(covars, "SBS3", "residual")
  }

  if (adj.stage) {
    covars <- c(covars, "FIGO_stage")
  }

  if (adj.age) {
    covars <- c(covars, "Age")
  }

  fml <- reformulate(
    covars,
    response = "osObj"
  )

  fit <- tryCatch(
    coxph(fml, data = dat),
    error = function(e) NULL
  )

  if (is.null(fit)) {
    return(tibble(
      estimate  = NA_real_,
      conf.low  = NA_real_,
      conf.high = NA_real_,
      p.value   = NA_real_,
      N         = NA_integer_
    ))
  }

  tidy(fit, exponentiate = TRUE, conf.int = TRUE) %>%
    filter(term == "score") %>%
    transmute(
      estimate,
      conf.low,
      conf.high,
      p.value,
      N = nobs(fit)
    )
}

run_within_site_cox <- function(
    S.pri,
    tp_dis,
    adj.SBS3.resid = FALSE,
    adj.stage = FALSE,
    adj.age = FALSE
) {

  prog_annot <- S.pri %>%
    distinct(prog, prog_name, prog_block)

  S.pri %>%
    filter(prog %in% tp_dis) %>%
    group_by(tissueSite, prog) %>%
    group_modify(~ {

      res <- .fit_cox_one(
        .x,
        adj.SBS3.resid = adj.SBS3.resid,
        adj.stage = adj.stage,
        adj.age = adj.age
      )

      tibble(
        N     = res$N,
        HR    = res$estimate,
        lower = res$conf.low,
        upper = res$conf.high,
        p     = res$p.value
      )
    }) %>%
    ungroup() %>%
    left_join(prog_annot, by = "prog") %>%
    group_by(tissueSite) %>%
    mutate(
      FDR     = p.adjust(p, method = "BH"),
      nlogFDR = .neglog10_safe(FDR),
      sig     = ifelse(p <= 0.05 & FDR <= 0.2, "yes", "no"),
      label = sprintf("p = %.2g, FDR = %.2g", p, FDR)
    ) %>%
    ungroup()
}
