# row order and cell membership
as_cellchat_cancer_metadata <- function(meta) {
  columns <- intersect(c("group", "cancer_state", "C04_C15_status"), names(meta))
  if (!length(columns)) {
    stop("Cancer metadata must contain group, cancer_state or C04_C15_status.")
  }
  aliases <- c(
    "dual-low" = "dual-low",
    "mes-ECM-high" = "Mes-ECM-high",
    "mech-EMP-high" = "Mechano-EMP-high",
    "dual-high" = "dual-high",
    "Mes-ECM-high" = "Mes-ECM-high",
    "Mechano-EMP-high" = "Mechano-EMP-high",
    "C04A_low_C15A_low" = "dual-low",
    "C04A_high_C15A_low" = "Mes-ECM-high",
    "C04A_low_C15A_high" = "Mechano-EMP-high",
    "C04A_high_C15A_high" = "dual-high"
  )
  converted <- lapply(columns, function(column) {
    values <- unname(aliases[as.character(meta[[column]])])
    if (anyNA(values)) stop("Missing or unrecognized cancer states in ", column, ".")
    values
  })
  if (!all(vapply(converted, identical, logical(1), converted[[1]]))) {
    stop("Cancer-state metadata columns disagree; supply matching assignments.")
  }
  # Leave valid historical group columns (including factor levels) unchanged.
  if (!("group" %in% names(meta)) ||
      !identical(as.character(meta$group), converted[[1]])) {
    meta$group <- converted[[1]]
  }
  meta
}
