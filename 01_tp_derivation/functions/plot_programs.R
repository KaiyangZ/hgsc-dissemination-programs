# Fig. 1b and Extended Data Fig. 1b,c; also exports Supplementary Table 1.

plot_program_overview <- function() {
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ComplexHeatmap)
  library(RColorBrewer)
  library(circlize)
  library(grid)
  library(ggplot2)


  W <- read_required(int_file("W-flt.RDS"))

  # keep genes used by any kept module
  drop_all_zero_rows <- function(W) {
    keep <- rowSums(abs(W) > 0) > 0
    W[keep, , drop = FALSE]
  }

  # drop all-zero genes (safe; doesn't change scores)
  W <- drop_all_zero_rows(W)

  # highlight selected genes
  markers <- read_markers("overview")
  saveRDS(markers, int_file("markers.RDS"))

  # load genes in each program
  mods_pn_ls <- read_required(int_file("mods_pn_ls.RDS"))

  # load program annotations
  annotations <- load_plot_annotations(colnames(W))
  mod_annot_df <- annotations$mod_annot_df
  mb.colors <- annotations$mb.colors

  colnames(W) <- mod_annot_df$mod_name[match(colnames(W), mod_annot_df$mod_id) ]

  W <- W[, mod_annot_df$mod_name]

  g_o <- setNames( lapply(mod_annot_df$mod_name, function(j) {

    W_j <- W[mods_pn_ls[[mod_annot_df$mod_id[which(mod_annot_df$mod_name == j) ]]], j]
    o <- order(abs(W_j), decreasing = TRUE)
    names(W_j)[o]
  }), colnames(W) )

  W_o <- W[unlist(g_o),  ]

  names(markers) = mod_annot_df$mod_name[match(names(markers), mod_annot_df$mod_id) ]

  markers = markers[colnames(W_o) ]

  names( mods_pn_ls) = mod_annot_df$mod_name[match(names(mods_pn_ls), mod_annot_df$mod_id) ]

  mods_pn_ls = mods_pn_ls[colnames(W_o) ]

  # Use the shared program-block colors.

  module_order <- colnames(W_o)

  mod_info <- mod_annot_df %>%
    arrange(match(mod_name, module_order))

  block_cols <- mb.colors[as.character(mod_info$mb)]

  ra_prog <- rowAnnotation(
    program = anno_block(
      gp         = gpar(fill = block_cols),
      labels     = mod_info$mod_name,
      labels_gp  = gpar(fontsize = 9, col = "black"),
      labels_rot = 0,                      # horizontal text
      which      = "row"
    ),
    annotation_width = unit(6.5, "cm")
  )

  markers.df <- lapply(markers, function(x){
    data.frame(
      text     = paste(x, collapse = ", "),
      fontsize = 8,
      col      = "black"
    )
  })

  markers_g2c <- factor(
    rep(names(markers), sapply(mods_pn_ls[names(markers)], length)),
    levels = names(markers)
  )

  markers_ra <- rowAnnotation(
    textbox = anno_textbox(
      markers_g2c,
      markers.df,
      background_gp = gpar(fill = "white"),
      word_wrap     = TRUE,
      add_new_line  = TRUE,
      line_space    = unit(1.2, "mm"),
      max_width     = unit(6, "cm")
    ),
    annotation_width = unit(7, "cm")
  )

  row_split <- factor(
    rep(names(markers), sapply(mods_pn_ls[names(markers)], length)),
    levels = names(markers)
  )

  # left annot: map each gene row's program to its program block
  row_left <- as.character(mod_annot_df$mb[match(as.character(row_split), mod_annot_df$mod_name ) ] )

  stopifnot(
    length(row_left) == nrow(W_o),
    !anyNA(row_left),
    all(row_left %in% names(mb.colors))
  )

  ra_block <- rowAnnotation(
    `Program block` = factor(row_left, levels = unique(row_left)),
    col = list(`Program block` = mb.colors),
    simple_anno_size = unit(3, "mm"),
    show_annotation_name = FALSE,
    annotation_legend_param = list(
      `Program block` = list(
        title = "Program block",
        ncol = 2,
        labels_gp = gpar(fontsize = 8),
        title_gp = gpar(fontsize = 9, fontface = "bold")
      )
    )
  )

  pdf(fig_file("w_markers.pdf"), width = 12, height = 11)
  hm <- Heatmap(
    W_o,
    rev(brewer.pal(n = 11, name = "Spectral")),
    width = ncol(W_o) * unit(4, "mm"),
    show_row_names    = FALSE,
    show_column_names = TRUE,
    cluster_rows      = FALSE,
    cluster_columns   = FALSE,
    left_annotation   = ra_block,
    right_annotation  = c(markers_ra, ra_prog),
    row_split         = row_split,
    row_gap           = unit(0.5, "mm"),
    column_title      = "Normalized gene weights",
    column_title_gp   = gpar(fontface = "bold"),
    use_raster        = TRUE,
    raster_device     = "png"
  )
  draw(
    hm,
    heatmap_legend_side = "bottom",
    annotation_legend_side = "bottom",
    padding = unit(c(5, 10, 5, 5), "mm" )
  )
  dev.off()

  # write modules in file

  max_len <- max(lengths(mods_pn_ls))

  pad_list <- lapply(mods_pn_ls, function(x) {
    length(x) <- max_len
    x
  })

  mods_df <- as.data.frame(pad_list, stringsAsFactors = FALSE)

  write.table(mods_df, file = table_file("module_genes.tsv"),
              sep = "\t", quote = FALSE, row.names = FALSE)


  weights <- data.frame(Gene = rownames(W), W, check.names = FALSE)

  openxlsx::write.xlsx(
    list(
      "Program gene sets"         = mods_df,
      "Normalized gene weights" = weights
    ),
    file = table_file("supplementaryTable1.xlsx"),
    rowNames = FALSE,
    colWidths = "auto",
    overwrite = TRUE
  )
}

plot_marker_loadings <- function() {
  library(dplyr)
  library(tidyr)
  library(tibble)
  library(ggplot2)
  W <- read_required(int_file("W-flt.RDS"))
  annotations <- load_plot_annotations(colnames(W))
  mod_annot_df <- annotations$mod_annot_df
  mb.colors <- annotations$mb.colors
  W <- W[rowSums(abs(W) > 0) > 0, , drop = FALSE]
  colnames(W) <- mod_annot_df$mod_name[match(colnames(W), mod_annot_df$mod_id)]
  W <- W[, mod_annot_df$mod_name, drop = FALSE]

  #' dotplots showing loadings of representative markers
  block_order <- unique(mod_annot_df$mb)
  mod_order   <- mod_annot_df$mod_name

  # convert W to long format once
  W_long <- as.data.frame(W, check.names = FALSE) %>%
    tibble::rownames_to_column("gene") %>%
    tidyr::pivot_longer(
      cols = -gene,
      names_to = "program",
      values_to = "weight"
    ) %>%
    dplyr::mutate(
      program = factor(program, levels = mod_order)
    )

  # representative markers 
  markers3 <- read_markers("compact")
  names(markers3) <- mod_annot_df$mod_name[match(names(markers3), mod_annot_df$mod_id)]

  marker3_tbl <- dplyr::bind_rows(
    lapply(names(markers3), function(p) {
      g <- unique(markers3[[p]])
      tibble::tibble(
        marker_program = p,
        gene = g,
        marker_rank = seq_along(g)
      )
    })
  ) %>%
    dplyr::mutate(
      marker_block = mod_annot_df$mb[
        match(marker_program, mod_annot_df$mod_name)
      ],
      marker_program = factor(marker_program, levels = mod_order),
      marker_block = factor(marker_block, levels = block_order)
    ) %>%
    dplyr::filter(!is.na(marker_block))

  # function to make dotplot dataframe
  make_marker_dot_df <- function(marker3_tbl,
                                 W_long,
                                 columns = c("same_block", "all_programs")) {

    columns <- match.arg(columns)

    dot_list <- lapply(block_order, function(block_name) {

      mt <- marker3_tbl %>%
        dplyr::filter(marker_block == block_name)

      if (nrow(mt) == 0) {
        return(NULL)
      }

      programs_to_show <- if (columns == "same_block") {
        mod_annot_df$mod_name[mod_annot_df$mb == block_name]
      } else {
        mod_order
      }

      programs_to_show <- programs_to_show[programs_to_show %in% mod_order]

      if (length(programs_to_show) == 0) {
        return(NULL)
      }

      d <- mt[
        rep(seq_len(nrow(mt)), each = length(programs_to_show)),
        ,
        drop = FALSE
      ]

      d$program <- rep(programs_to_show, times = nrow(mt))

      d
    })

    dot_df <- dplyr::bind_rows(dot_list)

    dot_df <- dot_df %>%
      dplyr::mutate(
        program = factor(program, levels = mod_order)
      ) %>%
      dplyr::left_join(
        W_long,
        by = c(
          "gene" = "gene",
          "program" = "program"
        )
      ) %>%
      dplyr::filter(!is.na(weight)) %>%
      dplyr::mutate(
        gene_facet = paste(marker_program, gene, sep = "___"),
        marker_program = factor(marker_program, levels = mod_order),
        marker_block = factor(marker_block, levels = block_order),
        program = factor(program, levels = mod_order)
      )

    gene_levels <- marker3_tbl %>%
      dplyr::mutate(
        gene_facet = paste(marker_program, gene, sep = "___"),
        marker_block = factor(marker_block, levels = block_order),
        marker_program = factor(marker_program, levels = mod_order)
      ) %>%
      dplyr::arrange(marker_block, marker_program, marker_rank) %>%
      dplyr::pull(gene_facet) %>%
      unique()

    dot_df <- dot_df %>%
      dplyr::mutate(
        gene_facet = factor(gene_facet, levels = rev(gene_levels))
      )

    dot_df
  }

  # ------------------------------------------------------------
  # all-marker compact dotplot
  # ------------------------------------------------------------
  marker3_tbl <- marker3_tbl %>%
    dplyr::left_join(
      W_long,
      by = c(
        "gene" = "gene",
        "marker_program" = "program"
      )
    ) %>%
    dplyr::arrange(
      marker_program,
      dplyr::desc(weight),
      marker_rank
    ) %>%
    dplyr::select(
      marker_program,
      gene,
      marker_rank,
      marker_block
    ) %>%
    dplyr::arrange(
      marker_block,
      marker_program,
      marker_rank
    )

  dot_df_all_3 <- make_marker_dot_df(
    marker3_tbl = marker3_tbl,
    W_long = W_long,
    columns = "all_programs"
  )

  # plotting function: all selected markers in one dotplot
  plot_marker_loading_all <- function(dot_df,
                                      mb.colors,
                                      weight_lim = NULL,
                                      min_weight = 0,
                                      gap_size = 0.20) {
    d <- dot_df %>%
      dplyr::filter(
        !is.na(weight),
        weight >= min_weight
      )

    if (nrow(d) == 0) {
      return(NULL)
    }

    if (is.null(weight_lim)) {
      weight_lim <- max(d$weight, na.rm = TRUE)
    }

    if (!is.finite(weight_lim) || weight_lim <= 0) {
      weight_lim <- 1
    }

    # program layout with small gaps between module blocks
    programs_to_show <- mod_order[
      mod_order %in% as.character(unique(d$program))
    ]

    prog_df <- mod_annot_df %>%
      dplyr::filter(mod_name %in% programs_to_show) %>%
      dplyr::transmute(
        program = mod_name,
        program_block = mb
      ) %>%
      dplyr::mutate(
        program = factor(program, levels = mod_order)
      ) %>%
      dplyr::arrange(program) %>%
      dplyr::mutate(
        program = as.character(program)
      )

    block_id <- cumsum(
      c(
        TRUE,
        prog_df$program_block[-1] != prog_df$program_block[-nrow(prog_df)]
      )
    )

    prog_df <- prog_df %>%
      dplyr::mutate(
        block_id = block_id,
        x = dplyr::row_number() + (block_id - 1) * gap_size,
        program_block = factor(program_block, levels = names(mb.colors))
      )

    x_limits <- range(prog_df$x, na.rm = TRUE) + c(-0.5, 0.5)

    block_span <- prog_df %>%
      dplyr::group_by(program_block, block_id) %>%
      dplyr::summarise(
        xmin = min(x) - 0.5,
        xmax = max(x) + 0.5,
        .groups = "drop"
      ) %>%
      dplyr::arrange(block_id)

    boundary_x <- if (nrow(block_span) > 1) {
      (head(block_span$xmax, -1) + tail(block_span$xmin, -1)) / 2
    } else {
      numeric(0)
    }

    # join x positions to dotplot data
    d <- d %>%
      dplyr::mutate(
        program = as.character(program)
      ) %>%
      dplyr::select(-dplyr::any_of(c("x", "block_id", "program_block"))) %>%
      dplyr::left_join(
        prog_df %>%
          dplyr::select(program, x, program_block),
        by = "program"
      ) %>%
      dplyr::filter(!is.na(x))

    # add module-block annotation bar as an extra facet row
    anno_facet <- "Module block"
    anno_y <- "__module_block__"

    anno_df <- prog_df %>%
      dplyr::mutate(
        marker_block = anno_facet,
        gene_facet = anno_y
      )

    facet_levels <- c(
      block_order[block_order %in% as.character(unique(d$marker_block))],
      anno_facet
    )

    d <- d %>%
      dplyr::mutate(
        marker_block = factor(as.character(marker_block), levels = facet_levels),
        gene_facet = factor(
          as.character(gene_facet),
          levels = levels(dot_df$gene_facet)
        )
      )

    anno_df <- anno_df %>%
      dplyr::mutate(
        marker_block = factor(marker_block, levels = facet_levels),
        gene_facet = factor(gene_facet, levels = anno_y)
      )

    # separator layer
    separator_layer <- if (length(boundary_x) > 0) {
      geom_vline(
        xintercept = boundary_x,
        colour = "grey75",
        linewidth = 0.25
      )
    } else {
      NULL
    }

    # plot
    ggplot() +
      geom_point(
        data = d,
        aes(
          x = x,
          y = gene_facet,
          size = weight,
          colour = weight
        ),
        alpha = 0.95
      ) +
      # annotation bar: one tile per program, aligned to the same x-axis
      geom_tile(
        data = anno_df,
        aes(
          x = x,
          y = gene_facet,
          fill = program_block
        ),
        width = 1,
        height = 0.75
      ) +
      # subtle line between program blocks
      separator_layer +
      facet_grid(
        marker_block ~ .,
        scales = "free_y",
        space = "free_y",
        switch = "y"
      ) +
      scale_x_continuous(
        breaks = prog_df$x,
        labels = prog_df$program,
        limits = x_limits,
        expand = c(0, 0)
      ) +
      scale_y_discrete(
        labels = function(x) {
          ifelse(
            x == anno_y,
            "",
            gsub("___", " | ", x)
          )
        }
      ) +
      scale_size_continuous(
        name = "Weight",
        range = c(0.6, 4.8),
        limits = c(0, weight_lim)
      ) +

      scale_colour_gradientn(
        name = "Weight",
        colours = c(
          "#F7FBFF",
          "#C6DBEF",
          "#6BAED6",
          "#2171B5",
          "#08306B"
        ),
        limits = c(0, weight_lim)
      ) +
      scale_fill_manual(
        values = mb.colors,
        drop = FALSE,
        guide = "none"
      ) +
      labs(
        title = "Representative marker loadings",
        x = NULL,
        y = NULL
      ) +

      theme_bw(base_size = 9) +
      theme(
        panel.grid.major = element_line(linewidth = 0.2, colour = "grey90"),
        panel.grid.minor = element_blank(),

        axis.text.x = element_text(
          angle = 90,
          hjust = 1,
          vjust = 0.5,
          size = 11,
          colour = "black"
        ),
        axis.text.y = element_text(
          size = 9.5,
          colour = "black"
        ),
        axis.ticks = element_blank(),

        strip.placement = "outside",
        strip.background = element_rect(fill = "grey95", colour = "grey80"),
        strip.text.y.left = element_text(
          angle = 0,
          size = 10.5,
          colour = "black"
        ),
        plot.title = element_text(face = "bold", hjust = 0),
        plot.subtitle = element_text(size = 8.5),
        legend.position = "right"
      )
  }

  # save all-marker top-3 dotplot as one PDF page
  weight_lim_all <- max(dot_df_all_3$weight, na.rm = TRUE)

  if (!is.finite(weight_lim_all) || weight_lim_all <= 0) {
    weight_lim_all <- 1
  }

  p_all_3 <- plot_marker_loading_all(
    dot_df = dot_df_all_3,
    mb.colors = mb.colors,
    weight_lim = weight_lim_all,
    min_weight = 0,
    gap_size = 0.20
  )

  n_gene_all <- dplyr::n_distinct(dot_df_all_3$gene_facet)
  n_prog_all <- dplyr::n_distinct(dot_df_all_3$program)

  pdf_height_all <- max(10, 0.19 * n_gene_all)
  pdf_width_all  <- max(10, 0.35 * n_prog_all)

  cairo_pdf(
    file = fig_file("marker_loading_dotplots.pdf"),
    width = pdf_width_all,
    height = pdf_height_all,
    onefile = FALSE
  )
  print(p_all_3)
  dev.off()
}

plot_program_ora <- function() {
  library(dplyr)
  library(tidyr)
  W <- read_required(int_file("W-flt.RDS"))
  annotations <- load_plot_annotations(colnames(W))
  mod_annot_df <- annotations$mod_annot_df
  mod_annot_s <- annotations$mod_annot_s
  mb.colors <- annotations$mb.colors
  ora_all <- read_required(int_file("ora_all.RDS"))
  ora_top10 <- read_required(int_file("ora_top10.RDS"))

  # visualization
  library(ComplexHeatmap)
  library(circlize)
  library(grid)

  ora_top10_v <- unique(unlist(ora_top10, use.names = FALSE))

  # build module x gene-set matrix of -log10(FDR)
  ora_hm_df <- ora_all %>%
    dplyr::filter(
      module %in% names(ora_top10),
      gset %in% ora_top10_v
    ) %>%
    dplyr::select(module, gset, neglog10FDR) %>%
    dplyr::mutate(
      neglog10FDR = ifelse(is.na(neglog10FDR), 0, neglog10FDR)
    )

  ora_hm_mat <- ora_hm_df %>%
    tidyr::pivot_wider(
      names_from = module,
      values_from = neglog10FDR,
      values_fill = 0
    ) %>%
    tibble::column_to_rownames("gset") %>%
    as.matrix()

  require_input(resource_file("tp_representative_gene_sets.tsv"))
  gsets_rep_df <- read.delim(resource_file("tp_representative_gene_sets.tsv"), stringsAsFactors = FALSE)
  gsets.labels <- unique(gsets_rep_df$gene_set)

  # heatmap
  ora_top10_v.o <- unique(unlist(ora_top10[names(mod_annot_s)], use.names = FALSE))

  missing_programs <- setdiff(names(mod_annot_s), colnames(ora_hm_mat))
  if (length(missing_programs)) stop("No qualifying ORA sets for annotated programs: ",
                                      paste(missing_programs, collapse = ", "))
  ora_hm_mat_top10.o = ora_hm_mat[ora_top10_v.o, names(mod_annot_s), drop = FALSE]

  gsets.labels <- gsets.labels[gsets.labels %in% rownames(ora_hm_mat_top10.o)]
  colnames(ora_hm_mat_top10.o) <- unname(mod_annot_s[colnames(ora_hm_mat_top10.o) ] )

  # module block annotation for columns
  col_block <- mod_annot_df$mb[match(names(mod_annot_s), mod_annot_df$mod_id)]
  names(col_block) <- unname(mod_annot_s[names(mod_annot_s)])

  ha_col_block <- HeatmapAnnotation(
    `Module block` = col_block,
    col = list(`Module block` = mb.colors),
    which = "column",
    annotation_name_side = "left",
    annotation_name_gp = gpar(fontsize = 9),
    simple_anno_size = unit(4, "mm"),
    show_legend = TRUE
  )

  pdf(fig_file("gm_ora-hm-top10-ordered.pdf"), width = 14, height = 9.5)
  hm <- Heatmap(
    ora_hm_mat_top10.o,
    cluster_columns = FALSE,
    cluster_rows = FALSE,
    name = "-log10FDR",

    bottom_annotation = ha_col_block,

    right_annotation = rowAnnotation(
      foo = anno_mark(
        at = match(gsets.labels, rownames(ora_hm_mat_top10.o)),
        labels = gsets.labels,
        labels_gp = gpar(fontsize = 8)
      )
    ),

    heatmap_legend_param = list(
      legend_height = unit(6, "cm"),
      # Explicitly show the FDR = 0.05 threshold
      at = c(0, -log10(0.05), -log10(0.01), 10, 20, 30),
      labels = c(
        "0",
        "1.30 (FDR = 0.05)",
        "2",
        "10",
        "20",
        "30"
      ),
      # Border around the continuous color key
      border = "black",
      labels_gp = gpar(fontsize = 10),
      title_position = "lefttop-rot",
      title_gp = gpar(fontsize = 12)
    ),

    column_gap = unit(0, "mm"),
    row_gap = unit(0, "mm"),
    show_column_names = TRUE,
    show_row_names = FALSE,

    col = circlize::colorRamp2(
      c(0, -log10(0.05), -log10(0.01), 10, 20, 30),
      c("white", "white", "orange", "red", "darkred", "black")
    ),

    border_gp = gpar(col = "black", lwd = 0.8),
    border = TRUE
  )

  draw(hm)
  dev.off()
}
