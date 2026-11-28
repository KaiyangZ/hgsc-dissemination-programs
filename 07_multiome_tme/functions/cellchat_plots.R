# LR summarization and plotting functions.
make_pairlr_df <- function(x) {
  x <- unique(x)
  x <- x[!is.na(x) & nzchar(x)]
  if (length(x) == 0) return(NULL)
  data.frame(interaction_name = sort(x), stringsAsFactors = FALSE)
}

flatten_targets <- function(x, targets) {
  unique(unlist(x[targets], use.names = FALSE))
}

# ---------------------------------------------------------
# LR set extraction
# ---------------------------------------------------------

get_three_panel_lr_sets <- function(targets,
  all_up,
  mech_up,
  mes_up,
  direction = c("c2t", "t2c"),
  compartment = c("stroma", "immune")) {
  direction <- match.arg(direction)
  compartment <- match.arg(compartment)

  slot_name <- paste0(direction, "_", compartment)

  if (length(targets) == 1) {
    top <- all_up[[slot_name]][[targets]]

    mech_only <- setdiff(
      mech_up[[slot_name]][[targets]],
      all_up[[slot_name]][[targets]]
    )

    mes_only <- setdiff(
      mes_up[[slot_name]][[targets]],
      all_up[[slot_name]][[targets]]
    )
  } else {
    top <- flatten_targets(all_up[[slot_name]], targets)

    mech_only <- setdiff(
      flatten_targets(mech_up[[slot_name]], targets),
      flatten_targets(all_up[[slot_name]], targets)
    )

    mes_only <- setdiff(
      flatten_targets(mes_up[[slot_name]], targets),
      flatten_targets(all_up[[slot_name]], targets)
    )
  }

  list(
    top = unique(top),
    middle = unique(mech_only),
    bottom = unique(mes_only)
  )
}

get_union_lr_set <- function(targets,
  all_up,
  mech_up,
  mes_up,
  direction = c("c2t", "t2c"),
  compartment = c("stroma", "immune")) {
  lr_sets <- get_three_panel_lr_sets(
    targets = targets,
    all_up = all_up,
    mech_up = mech_up,
    mes_up = mes_up,
    direction = direction,
    compartment = compartment
  )

  union_set <- sort(unique(c(
    lr_sets$top,
    lr_sets$middle,
    lr_sets$bottom
  )))

  list(
    union = union_set,
    components = lr_sets
  )
}

make_color_use <- function(cellchat, tme.colors, cnc.colors) {
  idents <- levels(cellchat@idents)

  color.use <- rep("grey80", length(idents))
  names(color.use) <- idents

  # assign cell-type colors
  overlap_ct <- intersect(names(tme.colors), idents)
  color.use[overlap_ct] <- tme.colors[overlap_ct]

  # assign cancer-state colors
  overlap_gp <- intersect(names(cnc.colors), idents)
  color.use[overlap_gp] <- cnc.colors[overlap_gp]

  color.use
}

build_chord_net <- function(cellchat,
  sources_use,
  targets_use,
  lr_vec,
  thresh = 0.05) {
  lr_df <- make_pairlr_df(lr_vec)

  if (is.null(lr_df) || nrow(lr_df) == 0) {
    return(NULL)
  }

  # Build full net exactly like CellChat does internally
  prob <- slot(cellchat, "net")$prob
  pval <- slot(cellchat, "net")$pval
  prob[pval > thresh] <- 0

  net <- reshape2::melt(prob, value.name = "prob")
  colnames(net)[1:3] <- c("source", "target", "interaction_name")

  cols.default <- c(
    "interaction_name_2", "pathway_name",
    "ligand", "receptor", "annotation", "evidence"
  )

  cols.common <- intersect(cols.default, colnames(cellchat@LR$LRsig))

  pairLR <- dplyr::select(
    cellchat@LR$LRsig,
    dplyr::all_of(cols.common)
  )

  idx <- match(net$interaction_name, rownames(pairLR))
  temp <- pairLR[idx, , drop = FALSE]
  net <- cbind(net, temp)

  # Apply LR filter
  net <- subset(net, interaction_name %in% lr_df$interaction_name)

  # Apply source filter
  if (!is.null(sources_use)) {
    if (is.numeric(sources_use)) {
      sources_use <- levels(cellchat@idents)[sources_use]
    }
    net <- subset(net, source %in% sources_use)
  }

  # Apply target filter
  if (!is.null(targets_use)) {
    if (is.numeric(targets_use)) {
      targets_use <- levels(cellchat@idents)[targets_use]
    }
    net <- subset(net, target %in% targets_use)
  }

  net <- subset(net, prob > 0)

  if (is.null(net) || nrow(net) == 0) {
    return(NULL)
  }

  net
}

# Local CellChat function with a fixed label-track height.
netVisual_chord_gene_fixed <- local({
  f <- CellChat::netVisual_chord_gene
  plot_env <- new.env(parent = environment(f))

  # Override CellChat's automatic label-width calculation.
  plot_env$chordDiagram <- function(..., preAllocateTracks = NULL) {
    circlize::chordDiagram(
      ...,
      preAllocateTracks = list(track.height = 0.4)
    )
  }

  # Trim displayed labels while preserving unique sector identifiers.
  plot_env$circos.text <- function(x, y, labels, ...) {
    circlize::circos.text(
      x = x,
      y = y,
      labels = trimws(labels),
      ...
    )
  }

  environment(f) <- plot_env
  f
})

plot_chord_from_net <- function(cellchat,
  sources_use,
  targets_use,
  lr_vec,
  cnc.colors,
  tme.colors,
  file,
  width = 9,
  height = 9,
  thresh = 0.05,
  lab.cex = 0.9,
  small.gap = 1,
  big.gap = 12,
  transparency = 0.35,
  directional = 1,
  link.target.prop = TRUE,
  reduce = -1,
  show.legend = TRUE,
  legend.pos.x = 20,
  legend.pos.y = 20,
  title.name = NULL) {
  net_df <- build_chord_net(
    cellchat = cellchat,
    sources_use = sources_use,
    targets_use = targets_use,
    lr_vec = lr_vec,
    thresh = thresh
  )

  if (is.null(net_df) || nrow(net_df) == 0) {
    message("Skipping ", file, ": no valid/significant interactions after filtering.")
    return(invisible(NULL))
  }

  color.use <- make_color_use(cellchat, tme.colors, cnc.colors)

  net_plt_df <- net_df

  net_plt_df$ligand <- trimws(as.character(net_plt_df$ligand))
  net_plt_df$receptor <- trimws(as.character(net_plt_df$receptor))

  # identify names shared by ligand and receptor sectors
  shared_names <- intersect(
    unique(net_plt_df$ligand),
    unique(net_plt_df$receptor)
  )

  # add spaces only to receptors with overlapping names
  needs_suffix <- net_plt_df$receptor %in% shared_names
  n_sender_types <- length(unique(as.character(net_plt_df$source)))

  net_plt_df$receptor[needs_suffix] <- paste0(
    net_plt_df$receptor[needs_suffix],
    strrep(" ", n_sender_types + 1L)
  )

  pdf(file, width = width, height = height, onefile = TRUE)
  netVisual_chord_gene_fixed(
    object = cellchat,
    slot.name = "net",
    net = net_plt_df,
    color.use = color.use,
    sources.use = sources_use,
    targets.use = targets_use,
    lab.cex = lab.cex,
    small.gap = small.gap,
    big.gap = big.gap,
    annotationTrackHeight = c(0.03),
    link.visible = TRUE,
    scale = FALSE,
    directional = directional,
    link.target.prop = link.target.prop,
    reduce = reduce,
    transparency = transparency,
    link.border = NA,
    title.name = title.name,
    legend.pos.x = legend.pos.x,
    legend.pos.y = legend.pos.y,
    show.legend = show.legend,
    thresh = thresh
  )
  dev.off()

  invisible(net_df)
}

# ---------------------------------------------------------
# one wrapper per target group / direction
# ---------------------------------------------------------
plot_combined_chord <- function(cellchat,
  targets,
  sources_use,
  targets_use,
  all_up,
  mech_up,
  mes_up,
  direction = c("c2t", "t2c"),
  compartment = c("stroma", "immune"),
  tme.colors,
  cnc.colors,
  file,
  width = 9,
  height = 9,
  thresh = 0.05) {
  direction <- match.arg(direction)
  compartment <- match.arg(compartment)

  lr_union <- get_union_lr_set(
    targets = targets,
    all_up = all_up,
    mech_up = mech_up,
    mes_up = mes_up,
    direction = direction,
    compartment = compartment
  )

  plot_chord_from_net(
    cellchat = cellchat,
    sources_use = sources_use,
    targets_use = targets_use,
    lr_vec = lr_union$union,
    tme.colors = tme.colors,
    cnc.colors = cnc.colors,
    file = file,
    width = width,
    height = height,
    thresh = thresh
  )

  invisible(lr_union)
}

lr_list_to_df <- function(x, flow, target_state, tme_keep = NULL) {
  out <- bind_rows(lapply(names(x), function(ct) {
    lr <- x[[ct]]
    if (length(lr) == 0) return(NULL)

    data.frame(
      target_state = target_state,
      tme = ct,
      flow = flow,
      lr = lr,
      stringsAsFactors = FALSE
    )
  }))

  if (is.null(out) || nrow(out) == 0) {
    return(data.frame(
      target_state = character(0),
      tme = character(0),
      flow = character(0),
      lr = character(0)
    ))
  }

  if (!is.null(tme_keep)) {
    out <- out %>% filter(tme %in% tme_keep)
  }

  out
}

make_combined_lr_df <- function(mes_up, mech_up, tme_keep = NULL) {
  bind_rows(
    lr_list_to_df(mes_up$c2t_stroma,  "Cancer \u2192 TME", "Mes-ECM-high",  tme_keep),
    lr_list_to_df(mes_up$c2t_immune,  "Cancer \u2192 TME", "Mes-ECM-high",  tme_keep),
    lr_list_to_df(mes_up$t2c_stroma,  "TME \u2192 Cancer", "Mes-ECM-high",  tme_keep),
    lr_list_to_df(mes_up$t2c_immune,  "TME \u2192 Cancer", "Mes-ECM-high",  tme_keep),

    lr_list_to_df(mech_up$c2t_stroma, "Cancer \u2192 TME", "Mechano-EMP-high", tme_keep),
    lr_list_to_df(mech_up$c2t_immune, "Cancer \u2192 TME", "Mechano-EMP-high", tme_keep),
    lr_list_to_df(mech_up$t2c_stroma, "TME \u2192 Cancer", "Mechano-EMP-high", tme_keep),
    lr_list_to_df(mech_up$t2c_immune, "TME \u2192 Cancer", "Mechano-EMP-high", tme_keep)
  ) %>%
    distinct(target_state, tme, flow, lr)
}

extract_lr_prob <- function(cellchat) {
  prob_arr <- cellchat@net$prob

  prob_df <- as.data.frame(as.table(prob_arr), stringsAsFactors = FALSE)

  colnames(prob_df) <- c("source", "target", "lr", "prob")

  prob_df %>%
    mutate(
      source = as.character(source),
      target = as.character(target),
      lr     = as.character(lr),
      prob   = as.numeric(prob)
    )
}

# add LR probabilities to lr_sets_diff
add_lr_prob <- function(lr_df, cellchat) {
  prob_df <- extract_lr_prob(cellchat)

  lr_df2 <- lr_df %>%
    mutate(
      source = ifelse(flow == "Cancer \u2192 TME", target_state, tme),
      target = ifelse(flow == "Cancer \u2192 TME", tme, target_state)
    ) %>%
    left_join(
      prob_df,
      by = c("source", "target", "lr")
    )

  missing_prob <- lr_df2 %>%
    filter(is.na(prob))

  if (nrow(missing_prob) > 0) {
    warning(
      nrow(missing_prob),
      " LR rows could not be matched to cellchat@net$prob. ",
      "Writing LR_directionality_missing_prob.csv"
    )

    write.csv(
      missing_prob,
      table_file("LR_directionality_missing_prob.csv"),
      row.names = FALSE
    )
  }

  lr_df2
}

plot_lr_directionality <- function(lr_df,
  cellchat,
  states = MAIN_STATES,
  tme_order = TME_TYPES,
  stroma_tme = STROMA_CT,
  immune_tme = IMMUNE_CT) {

  lr_prob <- add_lr_prob(lr_df, cellchat) %>%
    filter(
      target_state %in% states,
      tme %in% tme_order
    ) %>%
    distinct(target_state, tme, flow, lr, source, target, .keep_all = TRUE)

  summary_df <- lr_prob %>%
    group_by(target_state, tme, flow) %>%
    summarise(
      n_lr = n_distinct(lr),
      sum_weight = sum(prob, na.rm = TRUE),
      mean_weight = mean(prob, na.rm = TRUE),
      .groups = "drop"
    ) %>%
    complete(
      target_state = states,
      tme = tme_order,
      flow = c("Cancer \u2192 TME", "TME \u2192 Cancer"),
      fill = list(
        n_lr = 0,
        sum_weight = 0,
        mean_weight = NA_real_
      )
    ) %>%
    mutate(
      log2_n_lr = log2(n_lr + 1),
      tme_class = case_when(
        tme %in% stroma_tme ~ "Stroma / vascular",
        tme %in% immune_tme ~ "Immune",
        TRUE ~ "Other"
      ),
      target_state = factor(target_state, levels = states),
      tme = factor(tme, levels = rev(tme_order)),
      flow = factor(flow, levels = c("Cancer \u2192 TME", "TME \u2192 Cancer")),
      tme_class = factor(tme_class, levels = c("Stroma / vascular", "Immune", "Other"))
    )

  p <- ggplot(summary_df, aes(x = flow, y = tme)) +
    geom_point(
      aes(size = sum_weight, fill = log2_n_lr),
      shape = 21,
      color = "black",
      stroke = 0.25,
      alpha = 0.95
    ) +
    geom_text(
      aes(label = ifelse(n_lr > 0, n_lr, "")),
      size = 2.8,
      color = "black"
    ) +
    facet_grid(
      tme_class ~ target_state,
      scales = "free_y",
      space = "free_y"
    ) +
    scale_fill_distiller(
      palette = "Spectral",
      direction = -1,
      name = expression(log[2] * "(nLR + 1)")
    ) +
    scale_size_continuous(
      range = c(1.5, 9),
      name = "Interaction strength"
    ) +
    labs(
      x = NULL,
      y = NULL
    ) +
    theme_classic(base_size = 11) +
    theme(
      strip.background = element_blank(),
      strip.text = element_text(face = "bold"),
      axis.text.x = element_text(angle = 35, hjust = 1),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right",
      panel.spacing.y = unit(0.6, "lines")
    )

  attr(p, "summary_df") <- summary_df
  p
}

classify_lr_category <- function(lr) {
  lr2 <- toupper(gsub("\\s+", "", lr))
  lr2 <- gsub("[–—-]", "_", lr2)
  lr2 <- gsub("[()+/]", "_", lr2)
  lr2 <- gsub("_+", "_", lr2)

  dplyr::case_when(
    grepl("_SDC4", lr2) ~ "Mechanosensory SDC4 signaling",

    grepl("EFNB2_EPH", lr2) ~ "Vascular/immunoregulatory coupling",
    grepl("APP_CD74", lr2) ~ "Vascular/immunoregulatory coupling",
    grepl("GAS6_MERTK", lr2) ~ "Vascular/immunoregulatory coupling",
    grepl("MIF_CD74", lr2) ~ "Vascular/immunoregulatory coupling",
    grepl("ANXA1_FPR3", lr2) ~ "Vascular/immunoregulatory coupling",

    grepl("^TGFB2_", lr2) ~ "Matrix adhesion/remodeling",
    grepl("COL.*ITG|LAMA.*ITG|LAMC.*ITG", lr2) ~ "Matrix adhesion/remodeling",
    grepl("COL.*CD44|LAMA.*CD44|LAMC.*CD44", lr2) ~ "Matrix adhesion/remodeling",
    grepl("LAMA.*SV2B|LAMC.*SV2B", lr2) ~ "Matrix adhesion/remodeling",
    grepl("FN1.*ITG|FN1.*CD44", lr2) ~ "Matrix adhesion/remodeling",

    grepl("FGF7_FGFR", lr2) ~ "Trophic/guidance signaling",
    grepl("FGF2_FGFR", lr2) ~ "Trophic/guidance signaling",
    grepl("FLRT2_UNC5D", lr2) ~ "Trophic/guidance signaling",
    grepl("MPZL1_MPZL1", lr2) ~ "Trophic/guidance signaling",
    grepl("SLIT2_ROBO", lr2) ~ "Trophic/guidance signaling",
    grepl("SEMA", lr2) ~ "Trophic/guidance signaling",
    grepl("LRRC4C_NTNG1", lr2) ~ "Trophic/guidance signaling",
    grepl("NCAM1_FGFR", lr2) ~ "Trophic/guidance signaling",

    TRUE ~ "Other"
  )
}

plot_lr_category_count_dotplot <- function(lr_df,
  states = MAIN_STATES,
  tme_order = TME_MAIN,
  file = "LR_count_dotplot_by_category.pdf") {

  lr_cat <- lr_df %>%
    filter(
      target_state %in% states,
      tme %in% tme_order
    ) %>%
    distinct(target_state, tme, flow, lr) %>%
    mutate(lr_category = classify_lr_category(lr))

  if (any(lr_cat$lr_category == "Other")) {
    write.csv(
      lr_cat %>% filter(lr_category == "Other"),
      table_file("LR_count_dotplot_by_category_unclassified.csv"),
      row.names = FALSE
    )
    warning("Some LR pairs were classified as Other. Check LR_count_dotplot_by_category_unclassified.csv")
  }

  count_cat <- lr_cat %>%
    filter(lr_category %in% LR_CATEGORY_LEVELS) %>%
    count(target_state, flow, tme, lr_category, name = "n_lr") %>%
    complete(
      target_state = states,
      flow = c("Cancer \u2192 TME", "TME \u2192 Cancer"),
      tme = tme_order,
      lr_category = LR_CATEGORY_LEVELS,
      fill = list(n_lr = 0)
    ) %>%
    mutate(
      target_state = factor(target_state, levels = states),
      flow = factor(flow, levels = c("Cancer \u2192 TME", "TME \u2192 Cancer")),
      tme = factor(tme, levels = rev(tme_order)),
      lr_category = factor(lr_category, levels = LR_CATEGORY_LEVELS)
    )

  write.csv(
    count_cat,
    table_file(basename(sub("\\.pdf$", ".csv", file))),
    row.names = FALSE
  )

  p <- ggplot(count_cat %>% filter(n_lr > 0),
              aes(x = lr_category, y = tme)) +
    geom_point(
      aes(size = n_lr, fill = lr_category),
      shape = 21,
      color = "black",
      stroke = 0.25,
      alpha = 0.95
    ) +
    facet_grid(flow ~ target_state) +
    scale_fill_manual(values = LR_CATEGORY_COLORS, drop = FALSE) +
    scale_size(range = c(2, 8), breaks = pretty(count_cat$n_lr, n = 4)) +
    labs(
      title = "LR interaction categories shown in combinedChord plots",
      x = NULL,
      y = NULL,
      size = "LR pairs",
      fill = "Interaction category"
    ) +
    theme_classic(base_size = 10) +
    theme(
      plot.title = element_text(face = "bold", size = 11),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = 8.5),
      axis.text.x = element_text(angle = 90, hjust = 1, vjust = 0.5, size = 11),
      axis.text.y = element_text(size = 11),
      axis.line = element_blank(),
      axis.ticks = element_blank(),
      legend.position = "right"
    )

  ggsave(file, p, width = 6.5, height = 6.2, useDingbats = FALSE)
  p
}
