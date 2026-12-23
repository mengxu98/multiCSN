#' Normalize an ATAC assay to a Signac ChromatinAssay
#'
#' @md
#' @param object A `Seurat` object.
#' @param peak_assay Name of the assay to normalize. Defaults to
#'   `Params(object)$peak_assay` or `"ATAC"` when present.
#' @param new_assay Optional assay name to write to. Defaults to overwriting
#'   `peak_assay`.
#' @param fragments Optional fragment object/path passed to
#'   `Signac::CreateChromatinAssay()`.
#' @param annotation Optional gene annotation `GRanges`. Defaults to the
#'   current assay annotation when available.
#' @param genome Optional genome metadata forwarded to
#'   `Signac::CreateChromatinAssay()`.
#' @param sep Separator used in peak names.
#'
#' @return A `Seurat` object with a `ChromatinAssay`.
#' @export
normalize_chromatin_assay <- function(
  object,
  peak_assay = NULL,
  new_assay = NULL,
  fragments = NULL,
  annotation = NULL,
  genome = NULL,
  sep = c("-", "-")
) {
  if (!methods::is(object, "Seurat")) {
    log_message(
      "normalize_chromatin_assay: object must be a Seurat object",
      message_type = "error"
    )
  }

  peak_assay <- peak_assay %ss%
    (tryCatch(Params(object)$peak_assay, error = function(e) NULL) %ss%
      if ("ATAC" %in% names(object@assays)) "ATAC" else NULL)
  if (is.null(peak_assay) || !peak_assay %in% names(object@assays)) {
    log_message(
      "normalize_chromatin_assay: unable to identify peak assay",
      message_type = "error"
    )
  }
  new_assay <- new_assay %ss% peak_assay

  assay_obj <- object[[peak_assay]]
  annotation <- annotation %ss%
    tryCatch(Signac::Annotation(assay_obj), error = function(e) NULL)

  if (inherits(assay_obj, "ChromatinAssay")) {
    if (!is.null(annotation)) {
      Signac::Annotation(assay_obj) <- annotation
    }
    if (!is.null(fragments)) {
      Signac::Fragments(assay_obj) <- fragments
    }
    object[[new_assay]] <- assay_obj
    return(object)
  }

  counts <- tryCatch(
    Seurat::GetAssayData(object, assay = peak_assay, layer = "counts"),
    error = function(e) NULL
  )
  if (is.null(counts) || nrow(counts) == 0) {
    log_message(
      "normalize_chromatin_assay: counts layer is required to create a ChromatinAssay",
      message_type = "error"
    )
  }

  peak_ranges <- tryCatch(
    string_to_ranges(rownames(counts), sep = if (missing(sep)) NULL else sep),
    error = function(e) NULL
  )
  if (is.null(peak_ranges) || length(peak_ranges) != nrow(counts)) {
    log_message(
      "normalize_chromatin_assay: failed to parse peak coordinates from rownames",
      message_type = "error"
    )
  }

  chrom_assay <- Signac::CreateChromatinAssay(
    counts = counts,
    ranges = peak_ranges,
    sep = sep,
    genome = genome,
    fragments = fragments,
    annotation = annotation
  )

  data_layer <- tryCatch(
    Seurat::GetAssayData(object, assay = peak_assay, layer = "data"),
    error = function(e) NULL
  )
  if (!is.null(data_layer) && all(dim(data_layer) == dim(counts))) {
    data_layer <- data_layer[rownames(counts), colnames(counts), drop = FALSE]
    rownames(data_layer) <- rownames(chrom_assay)
    chrom_assay <- SeuratObject::SetAssayData(
      object = chrom_assay,
      layer = "data",
      new.data = data_layer
    )
  }

  object[[new_assay]] <- chrom_assay
  object
}

resolve_peak_assay_for_locus <- function(object, peak_assay = NULL) {
  assay_names <- names(object@assays)
  chromatin_assays <- assay_names[vapply(
    object@assays,
    function(x) inherits(x, "ChromatinAssay"),
    logical(1)
  )]
  peak_assay <- peak_assay %ss%
    if ("ATAC" %in% chromatin_assays) {
      "ATAC"
    } else {
      NULL
    }
  peak_assay <- peak_assay %ss%
    (tryCatch(Params(object)$peak_assay, error = function(e) NULL))
  if (
    !is.null(peak_assay) &&
      peak_assay %in% assay_names &&
      !inherits(object[[peak_assay]], "ChromatinAssay") &&
      length(chromatin_assays) > 0
  ) {
    peak_assay <- if ("ATAC" %in% chromatin_assays) {
      "ATAC"
    } else {
      chromatin_assays[[1]]
    }
  }
  peak_assay <- peak_assay %ss%
    if (length(chromatin_assays) > 0) chromatin_assays[[1]] else NULL
  peak_assay <- peak_assay %ss% if ("ATAC" %in% assay_names) "ATAC" else NULL
  if (is.null(peak_assay) || !peak_assay %in% names(object@assays)) {
    log_message(
      "Unable to find a peak assay for locus plotting",
      message_type = "error"
    )
  }
  peak_assay
}

build_gene_peak_map_local <- function(
  object,
  genes,
  peak_assay = NULL,
  upstream = 100000,
  downstream = 0,
  only_tss = FALSE
) {
  peak_assay <- resolve_peak_assay_for_locus(object, peak_assay)
  genes <- unique(as.character(genes))
  genes <- genes[!is.na(genes) & nzchar(genes)]
  if (length(genes) == 0) {
    return(NULL)
  }

  gene_annot <- Signac::Annotation(object[[peak_assay]])
  if (is.null(gene_annot)) {
    log_message(
      "Peak assay is missing genomic annotations",
      message_type = "error"
    )
  }
  gene_annot <- gene_annot[gene_annot$gene_name %in% genes]
  gene_annot <- gene_annot[!duplicated(gene_annot$gene_name)]
  if (length(gene_annot) == 0) {
    return(NULL)
  }

  peak_ranges <- string_to_ranges(rownames(object[[peak_assay]]))
  peak_gene <- find_peaks_near_genes(
    peaks = peak_ranges,
    genes = gene_annot,
    method = "Signac",
    upstream = upstream,
    downstream = downstream,
    only_tss = only_tss
  )
  peak_gene[, intersect(colnames(peak_gene), genes), drop = FALSE]
}

#' Plot TF-supported peak overlap across ordered states
#'
#' @md
#' @param object A `Seurat` object.
#' @param key_target_tbl Output of [prioritize_features()] with `type = "targets"` and `strategy = "integrated"`.
#' @param tfs TFs to visualize.
#' @param pseudotime_column Pseudotime column used for state assignment.
#' @param peak_assay Peak assay name.
#' @param top_targets_per_tf Number of target genes retained per TF.
#'
#' @return A `ggplot` object.
#' @export
plot_tf_peak_overlap_scenic_style <- function(
  object,
  key_target_tbl,
  tfs,
  pseudotime_column,
  peak_assay = NULL,
  top_targets_per_tf = 6
) {
  check_r(
    c("ComplexHeatmap", "circlize", "patchwork", "thisplot"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  peak_assay <- resolve_peak_assay_for_locus(object, peak_assay)
  tfs <- unique(as.character(tfs))
  tfs <- tfs[!is.na(tfs) & nzchar(tfs)]
  if (
    length(tfs) == 0 || is.null(key_target_tbl) || nrow(key_target_tbl) == 0
  ) {
    log_message(
      "plot_tf_peak_overlap_scenic_style: tfs and key_target_tbl are required",
      message_type = "error"
    )
  }

  target_tbl <- key_target_tbl[key_target_tbl$tf %in% tfs, , drop = FALSE]
  if (nrow(target_tbl) == 0) {
    log_message(
      "plot_tf_peak_overlap_scenic_style: no TF-target rows remained after filtering",
      message_type = "error"
    )
  }
  target_tbl <- do.call(
    rbind,
    lapply(split(target_tbl, target_tbl$tf), function(df) {
      df <- df[order(df$target_score, decreasing = TRUE), , drop = FALSE]
      df[seq_len(min(top_targets_per_tf, nrow(df))), , drop = FALSE]
    })
  )
  rownames(target_tbl) <- NULL

  gene_peak_map <- build_gene_peak_map_local(
    object,
    genes = unique(target_tbl$target),
    peak_assay = peak_assay
  )
  peak_tf <- build_peak_tf_incidence(object, tfs = tfs)
  if (is.null(gene_peak_map) || is.null(peak_tf)) {
    log_message(
      "plot_tf_peak_overlap_scenic_style: unable to construct peak support matrices",
      message_type = "error"
    )
  }

  common_peaks <- intersect(rownames(gene_peak_map), rownames(peak_tf))
  gene_peak_map <- gene_peak_map[common_peaks, , drop = FALSE]
  peak_tf <- peak_tf[common_peaks, tfs, drop = FALSE]

  tf_peak_sets <- lapply(tfs, function(tf) {
    genes_use <- unique(target_tbl$target[target_tbl$tf == tf])
    genes_use <- intersect(genes_use, colnames(gene_peak_map))
    if (length(genes_use) == 0 || !tf %in% colnames(peak_tf)) {
      return(character(0))
    }
    gp_sub <- gene_peak_map[, genes_use, drop = FALSE]
    motif_peaks <- rownames(peak_tf)[as.vector(peak_tf[, tf]) > 0]
    linked_peaks <- rownames(gp_sub)[Matrix::rowSums(gp_sub != 0) > 0]
    intersect(motif_peaks, linked_peaks)
  })
  names(tf_peak_sets) <- tfs
  tf_peak_sets <- tf_peak_sets[lengths(tf_peak_sets) > 0]
  if (length(tf_peak_sets) == 0) {
    log_message(
      "plot_tf_peak_overlap_scenic_style: no TF-supported peak sets available",
      message_type = "error"
    )
  }

  state_levels <- get_ordered_state_levels(unique(as.character(
    key_target_tbl$anchor_state
  )))
  group_sets <- list()
  tf_names <- names(tf_peak_sets)
  for (tf in tf_names) {
    other_peaks <- unique(unlist(
      tf_peak_sets[setdiff(tf_names, tf)],
      use.names = FALSE
    ))
    group_sets[[paste0(tf, " only")]] <- setdiff(
      tf_peak_sets[[tf]],
      other_peaks
    )
  }
  if (length(tf_names) >= 2) {
    pair_idx <- utils::combn(tf_names, 2, simplify = FALSE)
    for (pair in pair_idx) {
      pair_peaks <- Reduce(intersect, tf_peak_sets[pair])
      if (length(pair_peaks) > 0) {
        group_sets[[paste(pair, collapse = " + ")]] <- pair_peaks
      }
    }
  }
  group_sets <- group_sets[lengths(group_sets) > 0]
  if (length(group_sets) == 0) {
    log_message(
      "plot_tf_peak_overlap_scenic_style: no overlap groups available",
      message_type = "error"
    )
  }

  heat_df <- do.call(
    rbind,
    lapply(names(group_sets), function(group_name) {
      peaks_use <- group_sets[[group_name]]
      do.call(
        rbind,
        lapply(state_levels, function(sid) {
          acc <- compute_state_peak_accessibility(
            object,
            state_id = sid,
            peaks = peaks_use,
            pseudotime_column = pseudotime_column,
            peak_assay = peak_assay
          )
          data.frame(
            group = group_name,
            state_id = sid,
            mean_accessibility = mean(acc, na.rm = TRUE),
            n_peaks = length(peaks_use),
            stringsAsFactors = FALSE
          )
        })
      )
    })
  )

  heat_df$group <- factor(heat_df$group, levels = rev(names(group_sets)))
  heat_df$state_id <- factor(heat_df$state_id, levels = state_levels)

  heatmap_panel(
    heatmap_table_matrix(heat_df, "group", "state_id", "mean_accessibility"),
    name = "ATAC",
    col = c("white", "#08519C"),
    title = "TF peak-set overlap panel",
    row_title = "Peak-set group",
    column_title = "State",
    cell_labels = heatmap_table_matrix(heat_df, "group", "state_id", "n_peaks")
  )
}

ensure_state_group_column <- function(
  object,
  pseudotime_column,
  column_name = NULL,
  include_unassigned = FALSE
) {
  column_name <- column_name %ss% paste0("codex_state_", pseudotime_column)
  if (column_name %in% colnames(object@meta.data)) {
    return(list(object = object, column = column_name))
  }

  state_df <- assign_cells_to_states(
    object,
    pseudotime_column = pseudotime_column,
    keep_only = TRUE,
    inferable_only = FALSE
  )
  object[[column_name]] <- "unassigned"
  if (!is.null(state_df) && nrow(state_df) > 0) {
    idx <- match(state_df$cell, colnames(object))
    idx <- idx[!is.na(idx)]
    object@meta.data[idx, column_name] <- as.character(
      state_df$state_id[match(colnames(object)[idx], state_df$cell)]
    )
    state_levels <- get_ordered_state_levels(unique(as.character(
      state_df$state_id
    )))
    object[[column_name]][, 1] <- factor(
      object[[column_name]][, 1],
      levels = c(state_levels, "unassigned")
    )
  }

  if (isFALSE(include_unassigned)) {
    keep <- as.character(object[[column_name]][, 1]) != "unassigned"
    keep[is.na(keep)] <- FALSE
    object <- object[, keep, drop = FALSE]
  }

  list(object = object, column = column_name)
}

build_signac_links_for_target <- function(
  object,
  target_gene,
  key_target_tbl,
  tfs = NULL,
  pseudotime_column,
  peak_assay = NULL
) {
  peak_assay <- resolve_peak_assay_for_locus(object, peak_assay)
  target_gene <- as.character(target_gene[[1]])
  target_tbl <- key_target_tbl[
    key_target_tbl$target == target_gene,
    ,
    drop = FALSE
  ]
  if (!is.null(tfs)) {
    target_tbl <- target_tbl[target_tbl$tf %in% tfs, , drop = FALSE]
  }
  if (nrow(target_tbl) == 0) {
    log_message(
      "No target records found for {target_gene}",
      message_type = "error"
    )
  }

  tfs_use <- unique(target_tbl$tf)
  state_levels <- get_ordered_state_levels(unique(as.character(
    target_tbl$anchor_state
  )))
  gene_peak_map <- build_gene_peak_map_local(
    object,
    genes = target_gene,
    peak_assay = peak_assay
  )
  peak_tf <- build_peak_tf_incidence(object, tfs = tfs_use)
  if (is.null(gene_peak_map) || is.null(peak_tf)) {
    log_message(
      "Unable to construct peak-to-gene or peak-to-TF mappings",
      message_type = "error"
    )
  }

  common_peaks <- intersect(rownames(gene_peak_map), rownames(peak_tf))
  gene_peak_map <- gene_peak_map[common_peaks, target_gene, drop = FALSE]
  peak_tf <- peak_tf[common_peaks, tfs_use, drop = FALSE]
  peak_keep <- rownames(gene_peak_map)[Matrix::rowSums(gene_peak_map != 0) > 0]
  if (length(peak_keep) == 0) {
    log_message(
      "No linked peaks found for {target_gene}",
      message_type = "error"
    )
  }

  gene_annot <- Signac::Annotation(object[[peak_assay]])
  gene_gr <- gene_annot[gene_annot$gene_name == target_gene]
  gene_gr <- gene_gr[1]
  gene_mid <- floor(
    (GenomicRanges::start(gene_gr) + GenomicRanges::end(gene_gr)) / 2
  )

  link_df <- do.call(
    rbind,
    lapply(seq_len(nrow(target_tbl)), function(i) {
      tf <- target_tbl$tf[[i]]
      tf_score <- as.numeric(target_tbl$target_score[[i]] %ss% 0)
      tf_peak_support <- as.numeric(target_tbl$peak_support[[i]] %ss% 0)
      peaks_tf <- rownames(peak_tf)[as.vector(peak_tf[, tf, drop = FALSE]) > 0]
      peaks_tf <- intersect(peaks_tf, peak_keep)
      if (length(peaks_tf) == 0) {
        return(NULL)
      }

      do.call(
        rbind,
        lapply(peaks_tf, function(pk) {
          acc_by_state <- vapply(
            state_levels,
            function(sid) {
              acc <- compute_state_peak_accessibility(
                object,
                state_id = sid,
                peaks = pk,
                pseudotime_column = pseudotime_column,
                peak_assay = peak_assay
              )
              as.numeric(acc[[1]] %ss% 0)
            },
            numeric(1)
          )
          peak_ranges <- string_to_ranges(pk)
          peak_mid <- floor(
            (GenomicRanges::start(peak_ranges) +
              GenomicRanges::end(peak_ranges)) /
              2
          )
          data.frame(
            peak = pk,
            tf = tf,
            chr = as.character(GenomicRanges::seqnames(peak_ranges)),
            peak_start = GenomicRanges::start(peak_ranges),
            peak_end = GenomicRanges::end(peak_ranges),
            peak_mid = peak_mid,
            gene = target_gene,
            gene_mid = gene_mid,
            score = tf_score +
              0.25 * tf_peak_support +
              max(acc_by_state, na.rm = TRUE),
            stringsAsFactors = FALSE
          )
        })
      )
    })
  )
  if (is.null(link_df) || nrow(link_df) == 0) {
    log_message(
      "No TF-supported links found for {target_gene}",
      message_type = "error"
    )
  }

  link_df_raw <- link_df
  link_df <- stats::aggregate(
    score ~ peak + chr + peak_start + peak_end + peak_mid + gene + gene_mid,
    data = link_df_raw,
    FUN = max
  )
  tf_map <- stats::aggregate(
    tf ~ peak + chr + peak_start + peak_end + peak_mid + gene + gene_mid,
    data = link_df_raw,
    FUN = function(x) paste(sort(unique(as.character(x))), collapse = ", ")
  )
  tf_n <- stats::aggregate(
    tf ~ peak + chr + peak_start + peak_end + peak_mid + gene + gene_mid,
    data = link_df_raw,
    FUN = function(x) length(unique(as.character(x)))
  )
  link_df <- merge(
    link_df,
    tf_map,
    by = c(
      "peak",
      "chr",
      "peak_start",
      "peak_end",
      "peak_mid",
      "gene",
      "gene_mid"
    ),
    all.x = TRUE,
    sort = FALSE
  )
  link_df <- merge(
    link_df,
    tf_n,
    by = c(
      "peak",
      "chr",
      "peak_start",
      "peak_end",
      "peak_mid",
      "gene",
      "gene_mid"
    ),
    all.x = TRUE,
    sort = FALSE
  )
  colnames(link_df)[colnames(link_df) == "tf.x"] <- "tf_label"
  colnames(link_df)[colnames(link_df) == "tf.y"] <- "tf_n"
  link_df <- link_df[
    order(
      -link_df$score,
      -link_df$tf_n,
      abs(link_df$peak_mid - link_df$gene_mid)
    ),
    ,
    drop = FALSE
  ]

  links_gr <- GenomicRanges::GRanges(
    seqnames = link_df$chr,
    ranges = IRanges::IRanges(
      start = pmin(link_df$peak_mid, link_df$gene_mid),
      end = pmax(link_df$peak_mid, link_df$gene_mid)
    )
  )
  links_gr$score <- link_df$score
  links_gr$gene <- link_df$gene
  links_gr$peak <- link_df$peak
  links_gr$peak_start <- link_df$peak_start
  links_gr$peak_end <- link_df$peak_end
  links_gr$target_gene <- target_gene
  links_gr$tf_label <- link_df$tf_label
  links_gr$tf_n <- link_df$tf_n

  list(links = links_gr, gene = gene_gr, link_table = link_df)
}

build_peak_pseudocoverage_plot <- function(
  object,
  region,
  group_column,
  peak_assay,
  title = "Pseudo-coverage",
  n_bins = 200,
  normalize_by_group = TRUE
) {
  peak_ranges <- string_to_ranges(rownames(object[[peak_assay]]))
  region_gr <- string_to_ranges(region)
  hits <- GenomicRanges::findOverlaps(peak_ranges, region_gr)
  if (length(hits) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = "No peaks in region",
          size = 5
        )
    )
  }

  peak_idx <- unique(S4Vectors::queryHits(hits))
  peaks_use <- rownames(object[[peak_assay]])[peak_idx]
  peak_sub <- peak_ranges[peak_idx]
  counts <- Seurat::GetAssayData(object, assay = peak_assay, layer = "counts")[
    peaks_use,
    ,
    drop = FALSE
  ]
  groups <- as.character(object@meta.data[[group_column]])
  groups[is.na(groups) | !nzchar(groups)] <- "unassigned"
  group_levels <- unique(groups)
  region_start <- GenomicRanges::start(region_gr)
  region_end <- GenomicRanges::end(region_gr)
  bin_edges <- seq(region_start, region_end, length.out = n_bins + 1)
  peak_mid <- floor(
    (GenomicRanges::start(peak_sub) + GenomicRanges::end(peak_sub)) / 2
  )
  bin_id <- cut(
    peak_mid,
    breaks = bin_edges,
    include.lowest = TRUE,
    labels = FALSE
  )
  bin_centers <- floor((bin_edges[-1] + bin_edges[-length(bin_edges)]) / 2)

  cov_df <- do.call(
    rbind,
    lapply(group_levels, function(grp) {
      cell_idx <- which(groups == grp)
      if (length(cell_idx) == 0) {
        return(NULL)
      }
      vals <- Matrix::rowMeans(counts[, cell_idx, drop = FALSE])
      bin_vals <- tapply(vals, bin_id, sum, na.rm = TRUE)
      y <- numeric(length(bin_centers))
      if (length(bin_vals) > 0) {
        y[as.integer(names(bin_vals))] <- as.numeric(bin_vals)
      }
      if (isTRUE(normalize_by_group) && max(y, na.rm = TRUE) > 0) {
        y <- y / max(y, na.rm = TRUE)
      }
      data.frame(
        group = grp,
        x = bin_centers,
        value = y,
        stringsAsFactors = FALSE
      )
    })
  )
  if (is.null(cov_df) || nrow(cov_df) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = "No grouped counts available",
          size = 5
        )
    )
  }

  cov_df$group <- factor(cov_df$group, levels = rev(group_levels))
  ggplot2::ggplot(cov_df, ggplot2::aes(x = x, y = value)) +
    ggplot2::geom_area(fill = "#A2D2E2", alpha = 0.9, linewidth = 0) +
    ggplot2::geom_line(color = "#4A4A4A", linewidth = 0.25) +
    ggplot2::facet_grid(group ~ ., scales = "free_y", switch = "y") +
    ggplot2::theme_bw() +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.placement = "outside",
      panel.grid = ggplot2::element_blank(),
      axis.text.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank()
    ) +
    ggplot2::labs(
      title = title,
      x = "Genomic position",
      y = if (isTRUE(normalize_by_group)) {
        "Scaled peak counts"
      } else {
        "Mean peak counts"
      }
    )
}

build_gene_model_plot <- function(
  gene_gr,
  region,
  gene_label = NULL
) {
  region_gr <- string_to_ranges(region)
  gene_label <- gene_label %ss% as.character(gene_gr$gene_name[[1]] %ss% "gene")
  gene_df <- data.frame(
    start = GenomicRanges::start(gene_gr),
    end = GenomicRanges::end(gene_gr),
    gene = gene_label,
    stringsAsFactors = FALSE
  )
  ggplot2::ggplot(gene_df) +
    ggplot2::geom_segment(
      ggplot2::aes(x = start, xend = end, y = 0, yend = 0),
      linewidth = 1.2,
      color = "#20894D"
    ) +
    ggplot2::geom_point(
      ggplot2::aes(x = (start + end) / 2, y = 0),
      size = 2,
      color = "#20894D"
    ) +
    ggplot2::annotate(
      "text",
      x = mean(c(gene_df$start, gene_df$end)),
      y = -0.15,
      label = gene_label,
      size = 4,
      color = "#20894D"
    ) +
    ggplot2::coord_cartesian(
      xlim = c(GenomicRanges::start(region_gr), GenomicRanges::end(region_gr)),
      ylim = c(-0.25, 0.25),
      clip = "off"
    ) +
    ggplot2::theme_void()
}

build_link_arc_plot <- function(
  link_table,
  region,
  title = "Links",
  top_n = 8,
  show_tf_labels = TRUE
) {
  region_gr <- string_to_ranges(region)
  if (is.null(link_table) || nrow(link_table) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = "No links available",
          size = 5
        )
    )
  }

  arc_df <- link_table
  arc_df <- arc_df[
    arc_df$peak_mid >= GenomicRanges::start(region_gr) &
      arc_df$peak_mid <= GenomicRanges::end(region_gr),
    ,
    drop = FALSE
  ]
  if (nrow(arc_df) == 0) {
    return(
      ggplot2::ggplot() +
        ggplot2::theme_void() +
        ggplot2::annotate(
          "text",
          x = 0.5,
          y = 0.5,
          label = "No links inside region",
          size = 5
        )
    )
  }
  arc_df <- arc_df[order(arc_df$peak_mid), , drop = FALSE]
  if (!is.null(top_n) && nrow(arc_df) > top_n) {
    arc_df <- arc_df[
      order(
        -arc_df$score,
        -arc_df$tf_n,
        abs(arc_df$peak_mid - arc_df$gene_mid)
      ),
      ,
      drop = FALSE
    ]
    arc_df <- arc_df[seq_len(top_n), , drop = FALSE]
    arc_df <- arc_df[order(arc_df$peak_mid), , drop = FALSE]
  }
  arc_df$curve_y <- seq(0.12, 0.35, length.out = nrow(arc_df))
  arc_df$label_y <- 0.505

  label_df <- NULL
  if (isTRUE(show_tf_labels)) {
    label_source <- arc_df[order(-arc_df$score, -arc_df$tf_n), , drop = FALSE]
    label_df <- label_source[!duplicated(label_source$tf_label), , drop = FALSE]
    label_df <- label_df[nzchar(label_df$tf_label), , drop = FALSE]
    label_df$label_y <- seq(0.505, 0.535, length.out = nrow(label_df))
  }

  p <- ggplot2::ggplot(arc_df) +
    ggplot2::geom_curve(
      ggplot2::aes(
        x = peak_mid,
        y = curve_y,
        xend = gene_mid,
        yend = curve_y,
        color = score
      ),
      curvature = 0.22,
      linewidth = 0.85,
      alpha = 0.95
    ) +
    ggplot2::geom_rect(
      ggplot2::aes(
        xmin = peak_start,
        xmax = peak_end,
        ymin = 0.40,
        ymax = 0.49
      ),
      fill = "#A2D2E2",
      alpha = 0.85,
      color = NA
    ) +
    ggplot2::coord_cartesian(
      xlim = c(GenomicRanges::start(region_gr), GenomicRanges::end(region_gr)),
      ylim = c(0, 0.52),
      clip = "off"
    ) +
    ggplot2::scale_color_gradient(low = "#9ECAE1", high = "#08519C") +
    ggplot2::theme_void() +
    ggplot2::labs(title = title, color = "Score")
  if (isTRUE(show_tf_labels) && !is.null(label_df) && nrow(label_df) > 0) {
    p <- p +
      ggplot2::geom_text(
        data = label_df,
        ggplot2::aes(x = peak_mid, y = label_y, label = tf_label),
        size = 2.5,
        angle = 90,
        vjust = -0.1,
        hjust = 0,
        color = "grey20"
      )
  }
  p
}

#' Plot a target-gene locus using Signac when available, with robust fallbacks
#'
#' @md
#' @param object A `Seurat` object.
#' @param target_gene Target gene symbol.
#' @param key_target_tbl Output of [prioritize_features()] with `type = "targets"` and `strategy = "integrated"`.
#' @param tfs Optional TF subset used to build links.
#' @param pseudotime_column Pseudotime column used for state assignment.
#' @param assay RNA assay used for expression tracks when `CoveragePlot()`
#'   is available.
#' @param peak_assay Peak assay name.
#' @param extend_upstream,extend_downstream Genomic extension around the gene.
#' @param auto_extend Whether to expand the plotting window to include all
#'   inferred linked peaks for the target gene.
#' @param include_unassigned Whether to keep unassigned cells in grouped tracks.
#' @param top_links Maximum number of links shown in fallback link plots.
#' @param show_tf_labels Whether to display TF labels above linked peaks in the
#'   fallback link panel.
#' @param normalize_tracks Whether to scale each grouped pseudo-coverage track
#'   to a maximum of 1 in fallback mode.
#'
#' @return A patchwork/ggplot object.
#' @export
plot_target_locus_signac <- function(
  object,
  target_gene,
  key_target_tbl,
  tfs = NULL,
  pseudotime_column,
  assay = "RNA",
  peak_assay = NULL,
  extend_upstream = 5000,
  extend_downstream = 5000,
  auto_extend = TRUE,
  include_unassigned = FALSE,
  top_links = 8,
  show_tf_labels = TRUE,
  normalize_tracks = TRUE
) {
  check_r(
    c("patchwork", "thisplot"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  peak_assay <- resolve_peak_assay_for_locus(object, peak_assay)
  state_info <- ensure_state_group_column(
    object = object,
    pseudotime_column = pseudotime_column,
    include_unassigned = include_unassigned
  )
  object <- state_info$object

  link_res <- build_signac_links_for_target(
    object = object,
    target_gene = target_gene,
    key_target_tbl = key_target_tbl,
    tfs = tfs,
    pseudotime_column = pseudotime_column,
    peak_assay = peak_assay
  )

  region_chr <- as.character(GenomicRanges::seqnames(link_res$gene))
  if (isTRUE(auto_extend) && nrow(link_res$link_table) > 0) {
    region_start <- min(
      GenomicRanges::start(link_res$gene),
      link_res$link_table$peak_start,
      na.rm = TRUE
    ) -
      extend_upstream
    region_end <- max(
      GenomicRanges::end(link_res$gene),
      link_res$link_table$peak_end,
      na.rm = TRUE
    ) +
      extend_downstream
  } else {
    region_start <- GenomicRanges::start(link_res$gene) - extend_upstream
    region_end <- GenomicRanges::end(link_res$gene) + extend_downstream
  }
  gene_region <- paste0(
    region_chr,
    "-",
    max(1, region_start),
    "-",
    region_end
  )

  fragments_ok <- FALSE
  fragments_obj <- tryCatch(
    Signac::Fragments(object[[peak_assay]]),
    error = function(e) NULL
  )
  if (!is.null(fragments_obj) && length(fragments_obj) > 0) {
    fragments_ok <- TRUE
  }
  chromatin_assay_ok <- inherits(object[[peak_assay]], "ChromatinAssay")

  if (isTRUE(chromatin_assay_ok)) {
    old_links <- tryCatch(
      Signac::Links(object[[peak_assay]]),
      error = function(e) NULL
    )
    Signac::Links(object[[peak_assay]]) <- link_res$links
    on.exit(
      {
        if (is.null(old_links)) {
          Signac::Links(object[[peak_assay]]) <- GenomicRanges::GRanges()
        } else {
          Signac::Links(object[[peak_assay]]) <- old_links
        }
      },
      add = TRUE
    )
  }

  if (isTRUE(fragments_ok) && isTRUE(chromatin_assay_ok)) {
    return(
      Signac::CoveragePlot(
        object = object,
        region = gene_region,
        assay = peak_assay,
        expression.assay = assay,
        annotation = TRUE,
        peaks = TRUE,
        links = TRUE,
        group.by = state_info$column,
        extend.upstream = 0,
        extend.downstream = 0
      ) +
        patchwork::plot_annotation(
          title = paste0("Signac locus plot: ", target_gene),
          subtitle = "CoveragePlot with annotation, peaks, and custom peak-gene links"
        )
    )
  }

  p_cov <- build_peak_pseudocoverage_plot(
    object = object,
    region = gene_region,
    group_column = state_info$column,
    peak_assay = peak_assay,
    title = paste0("Signac locus plot: ", target_gene),
    normalize_by_group = normalize_tracks
  )
  if (isTRUE(chromatin_assay_ok)) {
    p_links <- tryCatch(
      Signac::LinkPlot(
        object = object,
        region = gene_region,
        assay = peak_assay,
        min.cutoff = 0
      ),
      error = function(e) NULL
    )
    p_annot <- tryCatch(
      Signac::AnnotationPlot(
        object = object[[peak_assay]],
        region = gene_region
      ),
      error = function(e) NULL
    )
  } else {
    p_links <- NULL
    p_annot <- NULL
  }

  if (is.null(p_links) || is.null(p_annot)) {
    p_links <- build_link_arc_plot(
      link_table = link_res$link_table,
      region = gene_region,
      title = "Peak-gene links",
      top_n = top_links,
      show_tf_labels = show_tf_labels
    )
    p_annot <- build_gene_model_plot(
      gene_gr = link_res$gene,
      region = gene_region,
      gene_label = target_gene
    )
  }

  p_cov / p_links / p_annot + patchwork::plot_layout(heights = c(4.2, 1.9, 1.0))
}

#' Plot a multi-track cis-regulatory locus with peak-to-TSS links
#'
#' Draws a compact publication-style genomic locus view combining stacked
#' accessibility coverage tracks, peak-to-TSS regulatory arcs with signed
#' distance labels (\eqn{\Delta}TSS in kb), optional external binding
#' (ChIP-seq/UniBind) and TF motif tracks, and a strand-aware gene exon model.
#' Implemented in pure `ggplot2` without requiring raw fragment files.
#'
#' @md
#' @param coverage Data frame with columns `start`, `end`,
#'   `signal` (or `cpm`), and optional `group` identifying
#'   coverage tracks (e.g., cell states or Control vs Perturbed).
#' @param peaks Data frame with columns `start`, `end`, and optional
#'   logical/integer `selected` indicating chosen versus alternative peaks.
#' @param exons Data frame with columns `start` and `end` defining
#'   exons of the target gene.
#' @param tss Numeric genomic coordinate of the target transcription start site.
#' @param chrom Chromosome label used on the x-axis (e.g., `"chr5"` or
#'   `"Chr5"`).
#' @param gene Optional target gene symbol displayed on the gene model track.
#' @param strand Gene strand (`"+"` or `"-"`) used for signed
#'   \eqn{\Delta}TSS distances and directional gene body arrows.
#' @param window Optional length-2 numeric genomic window `c(start, end)`.
#'   Defaults to the combined span of `coverage`, `peaks`, and
#'   `exons`.
#' @param binding Optional data frame with columns `start` and `end`
#'   giving external binding intervals (e.g., ChIP-seq or UniBind).
#' @param motifs Optional data frame with columns `start` and `end`
#'   giving TF motif match positions.
#' @param show_links Logical; draw peak-to-TSS link arcs above coverage tracks.
#' @param show_delta_tss Logical; annotate signed peak-to-TSS distances (kb).
#' @param track_order Optional character vector specifying top-to-bottom order
#'   of `coverage$group`.
#' @param track_colors Optional named vector of colors for coverage tracks.
#' @param selected_color Color for selected peaks and arcs.
#' @param alt_color Color for non-selected alternative peaks and arcs.
#' @param binding_color Color for external binding track intervals.
#' @param motif_color Color for motif match ticks.
#' @param binding_label Track label for `binding` (e.g., `"ChIP"` or
#'   `"UniBind"`).
#' @param motif_label Track label for `motifs`.
#' @param unit_label Coverage scale label (default `"CPM"`).
#' @param base_size Base text size in points.
#' @param base_family Font family.
#'
#' @return A `ggplot2` object.
#' @export
plot_regulatory_locus <- function(
  coverage,
  peaks,
  exons,
  tss,
  chrom = "Chr",
  gene = "Gene",
  strand = "+",
  window = NULL,
  binding = NULL,
  motifs = NULL,
  show_links = TRUE,
  show_delta_tss = TRUE,
  track_order = NULL,
  track_colors = NULL,
  selected_color = "#D70440",
  alt_color = "#7D929F",
  binding_color = "#298A7C",
  motif_color = "#C83C23",
  binding_label = "Binding",
  motif_label = "Motif",
  unit_label = "CPM",
  base_size = 7.0,
  base_family = "sans"
) {
  cov_df <- as.data.frame(coverage, stringsAsFactors = FALSE)
  if (!"signal" %in% names(cov_df) && "cpm" %in% names(cov_df)) {
    cov_df$signal <- cov_df$cpm
  }
  if (!all(c("start", "end", "signal") %in% names(cov_df))) {
    log_message(
      "{.arg coverage} must contain {.arg start}, {.arg end}, and {.arg signal} (or {.arg cpm})",
      message_type = "error"
    )
  }
  if (!"group" %in% names(cov_df)) {
    cov_df$group <- "ATAC"
  }
  pk_df <- as.data.frame(peaks, stringsAsFactors = FALSE)
  if (!all(c("start", "end") %in% names(pk_df))) {
    log_message(
      "{.arg peaks} must contain {.arg start} and {.arg end} columns",
      message_type = "error"
    )
  }
  if (nrow(pk_df) == 0L) {
    pk_df$selected <- logical(0)
  } else if (!"selected" %in% names(pk_df)) {
    pk_df$selected <- rep(TRUE, nrow(pk_df))
  } else {
    pk_df$selected <- !is.na(pk_df$selected) & as.logical(pk_df$selected)
  }
  ex_df <- as.data.frame(exons, stringsAsFactors = FALSE)
  if (!all(c("start", "end") %in% names(ex_df))) {
    log_message(
      "{.arg exons} must contain {.arg start} and {.arg end} columns",
      message_type = "error"
    )
  }

  if (is.null(window)) {
    lo <- min(c(cov_df$start, pk_df$start, ex_df$start, tss), na.rm = TRUE)
    hi <- max(c(cov_df$end, pk_df$end, ex_df$end, tss), na.rm = TRUE)
  } else {
    lo <- as.numeric(window[1L])
    hi <- as.numeric(window[2L])
  }
  span <- max(hi - lo, 1)

  if (is.null(track_order)) {
    track_order <- if (is.factor(cov_df$group)) {
      levels(cov_df$group)
    } else {
      unique(as.character(cov_df$group))
    }
  }
  n_tracks <- length(track_order)
  if (is.null(track_colors)) {
    pal <- c("#3769aa", "#52a080", "#7965b2", "#dd8026", "#cd0545")
    track_colors <- stats::setNames(
      rep(pal, length.out = n_tracks),
      track_order
    )
  }

  # Vertical track layout (bottom to top)
  y_cursor <- 0.70
  y_gene <- y_cursor
  y_cursor <- y_cursor + 1.10

  has_motifs <- !is.null(motifs) && nrow(motifs) > 0L
  y_motif <- NA_real_
  if (has_motifs) {
    y_motif <- y_cursor
    y_cursor <- y_cursor + 1.00
  }

  has_binding <- !is.null(binding) && nrow(binding) > 0L
  y_binding <- NA_real_
  if (has_binding) {
    y_binding <- y_cursor
    y_cursor <- y_cursor + 1.00
  }

  h_atac <- 1.45
  gap_atac <- 0.22
  y_atac <- rev(y_cursor + (seq_len(n_tracks) - 1L) * (h_atac + gap_atac))
  names(y_atac) <- track_order
  y_top_atac <- max(y_atac) + h_atac

  y_link_base <- NA_real_
  y_dtss <- y_top_atac + 0.65
  if (isTRUE(show_links)) {
    y_link_base <- y_top_atac + 0.35
    y_dtss <- y_link_base + 1.95
  }
  ylim_top <- if (isTRUE(show_delta_tss)) {
    y_dtss + 0.65
  } else {
    (if (isTRUE(show_links)) y_link_base + 1.85 else y_top_atac + 0.35)
  }

  ymax <- max(cov_df$signal, na.rm = TRUE) * 1.15
  if (!is.finite(ymax) || ymax <= 0) {
    ymax <- 1
  }

  p <- ggplot2::ggplot()

  # Highlight candidate peak spans
  sel_pk <- pk_df[pk_df$selected, , drop = FALSE]
  if (nrow(sel_pk) > 0L) {
    p <- p +
      ggplot2::geom_rect(
        data = sel_pk,
        ggplot2::aes(xmin = start / 1e6, xmax = end / 1e6),
        ymin = 0,
        ymax = ylim_top,
        fill = selected_color,
        alpha = 0.12,
        inherit.aes = FALSE
      )
  }

  # Coverage tracks
  cov_polys <- do.call(
    rbind,
    lapply(track_order, function(g0) {
      sub <- cov_df[as.character(cov_df$group) == g0, , drop = FALSE]
      if (nrow(sub) == 0L) {
        return(NULL)
      }
      sub <- sub[order(sub$start), , drop = FALSE]
      yy <- y_atac[[g0]]
      data.frame(
        group = factor(g0, levels = track_order),
        x = (sub$start + sub$end) / 2e6,
        ymin = yy,
        ymax = yy + h_atac * sub$signal / ymax,
        stringsAsFactors = FALSE
      )
    })
  )
  base_lines <- data.frame(
    y = unname(y_atac),
    label = track_order,
    y_lbl = unname(y_atac) + h_atac * 0.40,
    stringsAsFactors = FALSE
  )
  p <- p +
    ggplot2::geom_segment(
      data = base_lines,
      ggplot2::aes(x = lo / 1e6, xend = hi / 1e6, y = y, yend = y),
      colour = "#D1D9E0",
      linewidth = 0.35,
      inherit.aes = FALSE
    ) +
    ggplot2::geom_ribbon(
      data = cov_polys,
      ggplot2::aes(
        x = x,
        ymin = ymin,
        ymax = ymax,
        fill = group,
        colour = group
      ),
      linewidth = 0.2,
      alpha = 0.92,
      inherit.aes = FALSE
    ) +
    ggplot2::scale_fill_manual(values = track_colors, guide = "none") +
    ggplot2::scale_colour_manual(values = track_colors, guide = "none") +
    ggplot2::annotate(
      "text",
      x = (hi - span * 0.008) / 1e6,
      y = y_top_atac,
      label = sprintf("0\u2013%.1f %s", ymax, unit_label),
      hjust = 1,
      vjust = 1,
      size = base_size * 0.28,
      colour = "#354E6B",
      family = base_family
    )

  # Track labels on left margin
  lbl_rows <- data.frame(
    y = c(base_lines$y_lbl, y_gene),
    text = c(base_lines$label, gene),
    face = c(rep("plain", nrow(base_lines)), "italic"),
    stringsAsFactors = FALSE
  )
  if (has_binding) {
    b_df <- as.data.frame(binding, stringsAsFactors = FALSE)
    b_df <- b_df[b_df$end >= lo & b_df$start <= hi, , drop = FALSE]
    p <- p +
      ggplot2::geom_segment(
        x = lo / 1e6,
        xend = hi / 1e6,
        y = y_binding,
        yend = y_binding,
        colour = "#D1D9E0",
        linewidth = 0.35
      )
    if (nrow(b_df) > 0L) {
      p <- p +
        ggplot2::geom_rect(
          data = b_df,
          ggplot2::aes(
            xmin = pmax(lo, start) / 1e6,
            xmax = pmin(hi, end) / 1e6
          ),
          ymin = y_binding - 0.26,
          ymax = y_binding + 0.26,
          fill = binding_color,
          colour = binding_color,
          linewidth = 0.25,
          inherit.aes = FALSE
        )
    }
    lbl_rows <- rbind(
      lbl_rows,
      data.frame(
        y = y_binding,
        text = binding_label,
        face = "plain",
        stringsAsFactors = FALSE
      )
    )
  }
  if (has_motifs) {
    m_df <- unique(as.data.frame(motifs, stringsAsFactors = FALSE)[,
      c("start", "end"),
      drop = FALSE
    ])
    m_df <- m_df[m_df$end >= lo & m_df$start <= hi, , drop = FALSE]
    p <- p +
      ggplot2::geom_segment(
        x = lo / 1e6,
        xend = hi / 1e6,
        y = y_motif,
        yend = y_motif,
        colour = "#D1D9E0",
        linewidth = 0.35
      )
    if (nrow(m_df) > 0L) {
      p <- p +
        ggplot2::geom_segment(
          data = m_df,
          ggplot2::aes(x = (start + end) / 2e6, xend = (start + end) / 2e6),
          y = y_motif - 0.28,
          yend = y_motif + 0.28,
          colour = motif_color,
          linewidth = 0.65,
          inherit.aes = FALSE
        )
    }
    lbl_rows <- rbind(
      lbl_rows,
      data.frame(
        y = y_motif,
        text = motif_label,
        face = "plain",
        stringsAsFactors = FALSE
      )
    )
  }

  # Gene exon model
  ex_vis <- ex_df[ex_df$end >= lo & ex_df$start <= hi, , drop = FALSE]
  g_lo <- max(lo, min(ex_df$start))
  g_hi <- min(hi, max(ex_df$end))
  p <- p +
    ggplot2::geom_segment(
      x = g_lo / 1e6,
      xend = g_hi / 1e6,
      y = y_gene,
      yend = y_gene,
      colour = "#142334",
      linewidth = 0.6
    )
  if (g_hi > g_lo) {
    arr_x <- seq(g_lo, g_hi, length.out = 8L)[2:7] / 1e6
    p <- p +
      ggplot2::annotate(
        "point",
        x = arr_x,
        y = rep(y_gene, length(arr_x)),
        shape = if (identical(strand, "-")) "<" else ">",
        size = 1.8,
        colour = "#142334"
      )
  }
  if (nrow(ex_vis) > 0L) {
    p <- p +
      ggplot2::geom_rect(
        data = ex_vis,
        ggplot2::aes(xmin = pmax(lo, start) / 1e6, xmax = pmin(hi, end) / 1e6),
        ymin = y_gene - 0.25,
        ymax = y_gene + 0.25,
        fill = "#142334",
        colour = "#142334",
        linewidth = 0.25,
        inherit.aes = FALSE
      )
  }

  # Link arcs and delta TSS labels
  fmt_dist <- function(pos) {
    delta <- (pos - tss) * (if (identical(strand, "-")) -1 else 1) / 1000
    if (abs(delta) < 0.05) {
      return("0")
    }
    s <- if (abs(delta) < 2) {
      sprintf("%+.1f", delta)
    } else {
      sprintf("%+.0f", delta)
    }
    gsub("-", "\u2212", s, fixed = TRUE)
  }

  if (isTRUE(show_links)) {
    p <- p +
      ggplot2::geom_segment(
        x = lo / 1e6,
        xend = hi / 1e6,
        y = y_link_base,
        yend = y_link_base,
        colour = "#D1D9E0",
        linewidth = 0.32
      )
    v_seq <- seq(0, 1, length.out = 60L)
    pk_ord <- pk_df[order(pk_df$selected), , drop = FALSE]
    arc_list <- vector("list", nrow(pk_ord))
    for (i in seq_len(nrow(pk_ord))) {
      mid <- (pk_ord$start[i] + pk_ord$end[i]) / 2
      if (!(pk_ord$start[i] <= tss && tss <= pk_ord$end[i])) {
        arc_h <- 0.38 + 1.15 * sqrt(abs(mid - tss) / max(span * 0.65, 1))
        arc_list[[i]] <- data.frame(
          arc_id = i,
          x = (mid + (tss - mid) * v_seq) / 1e6,
          y = y_link_base + sin(pi * v_seq) * arc_h,
          selected = pk_ord$selected[i],
          stringsAsFactors = FALSE
        )
      }
    }
    arc_list <- arc_list[!vapply(arc_list, is.null, logical(1L))]
    if (length(arc_list) > 0L) {
      arc_df <- do.call(rbind, arc_list)
      if (any(!arc_df$selected)) {
        p <- p +
          ggplot2::geom_path(
            data = arc_df[!arc_df$selected, , drop = FALSE],
            ggplot2::aes(x = x, y = y, group = arc_id),
            colour = "#BACCD9",
            linewidth = 0.50,
            inherit.aes = FALSE
          )
      }
      if (any(arc_df$selected)) {
        p <- p +
          ggplot2::geom_path(
            data = arc_df[arc_df$selected, , drop = FALSE],
            ggplot2::aes(x = x, y = y, group = arc_id),
            colour = selected_color,
            linewidth = 0.85,
            inherit.aes = FALSE
          )
      }
    }
    p <- p +
      ggplot2::geom_point(
        data = pk_ord,
        ggplot2::aes(x = (start + end) / 2e6, y = y_link_base),
        colour = ifelse(pk_ord$selected, selected_color, alt_color),
        size = 1.6,
        inherit.aes = FALSE
      ) +
      ggplot2::annotate(
        "point",
        x = tss / 1e6,
        y = y_link_base,
        shape = 25,
        fill = "#142334",
        colour = "#142334",
        size = 1.8
      )
    lbl_rows <- rbind(
      lbl_rows,
      data.frame(
        y = y_link_base + 0.65,
        text = "Link",
        face = "plain",
        stringsAsFactors = FALSE
      )
    )
  } else {
    p <- p +
      ggplot2::annotate(
        "point",
        x = tss / 1e6,
        y = y_gene + 0.42,
        shape = 25,
        fill = "#142334",
        colour = "#142334",
        size = 1.6
      )
  }

  if (isTRUE(show_delta_tss) && nrow(pk_df) > 0L) {
    pk_lbl <- data.frame(
      x = (pk_df$start + pk_df$end) / 2e6,
      selected = pk_df$selected,
      dist_lbl = vapply((pk_df$start + pk_df$end) / 2, fmt_dist, character(1L)),
      stringsAsFactors = FALSE
    )
    p <- p +
      ggplot2::geom_text(
        data = pk_lbl,
        ggplot2::aes(x = x, y = y_dtss, label = dist_lbl),
        colour = ifelse(pk_lbl$selected, selected_color, "#354E6B"),
        fontface = ifelse(pk_lbl$selected, "bold", "plain"),
        size = base_size * 0.30,
        family = base_family,
        inherit.aes = FALSE
      )
    lbl_rows <- rbind(
      lbl_rows,
      data.frame(
        y = y_dtss,
        text = "\u0394TSS (kb)",
        face = "plain",
        stringsAsFactors = FALSE
      )
    )
  }

  chrom_clean <- sub("^chr", "Chr", as.character(chrom), ignore.case = TRUE)
  p +
    ggplot2::scale_x_continuous(
      limits = c(lo / 1e6, hi / 1e6),
      expand = c(0, 0)
    ) +
    ggplot2::scale_y_continuous(
      limits = c(0, ylim_top),
      breaks = lbl_rows$y,
      labels = lbl_rows$text,
      expand = c(0, 0)
    ) +
    ggplot2::labs(x = paste0(chrom_clean, " (Mb)"), y = NULL) +
    ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      axis.line.y = ggplot2::element_blank(),
      axis.ticks.y = ggplot2::element_blank(),
      axis.line.x = ggplot2::element_line(linewidth = 0.4, colour = "#354E6B"),
      axis.ticks.x = ggplot2::element_line(linewidth = 0.4, colour = "#354E6B"),
      axis.text.y = ggplot2::element_text(
        size = base_size * 0.92,
        colour = "#142334"
      ),
      axis.text.x = ggplot2::element_text(
        size = base_size * 0.92,
        colour = "#142334"
      ),
      plot.margin = ggplot2::margin(2, 4, 2, 2)
    )
}

#' Plot peak-centered external signal metaprofiles
#'
#' Visualizes binned coverage or enrichment profiles centered on ATAC peak
#' midpoints comparing multiCSN-selected peaks against unselected motif peaks,
#' with \eqn{\pm} confidence bands and optional multi-panel faceting.
#'
#' @md
#' @param data Data frame or `data.table` containing binned signal values.
#' @param distance_col Column name for signed bin midpoint distance (bp).
#' @param value_col Column name for mean coverage or signal percentage.
#' @param se_col Optional column name for standard errors (draws a ribbon of
#'   `value +/- ci_mult * se`).
#' @param group_col Column name distinguishing selected versus background peak
#'   sets.
#' @param facet_col Optional column name for faceting across regulators or
#'   peak sets.
#' @param group_colors Optional named vector of colors for `group_col`.
#' @param distance_scale Scaling divisor applied to `distance_col`
#'   (default `1000` for kb).
#' @param x_breaks Numeric x-axis tick positions in scaled units.
#' @param x_label,y_label Axis titles.
#' @param ci_mult Confidence interval multiplier (default `1.96`).
#' @param nrow Number of facet rows.
#' @param scales Facet scales passed to `ggplot2::facet_wrap()`.
#' @param label_parsed Logical; parse facet titles as plotmath expressions.
#' @param base_size Base text size in points.
#' @param base_family Font family.
#'
#' @return A `ggplot2` object.
#' @export
plot_peak_metaprofile <- function(
  data,
  distance_col = "bin_mid",
  value_col = "pct",
  se_col = "se",
  group_col = "group",
  facet_col = NULL,
  group_colors = c(
    "multiCSN selected" = "#2C4D75",
    "Unselected motif" = "#94A3B8"
  ),
  distance_scale = 1000,
  x_breaks = c(-2, 0, 2),
  x_label = "Distance from ATAC peak center (kb)",
  y_label = "ChIP coverage (%)",
  ci_mult = 1.96,
  nrow = 1L,
  scales = "free_y",
  label_parsed = FALSE,
  base_size = 6.8,
  base_family = "sans"
) {
  df <- as.data.frame(data)
  if (!all(c(distance_col, value_col, group_col) %in% names(df))) {
    log_message(
      "{.arg data} must contain {.arg distance_col}, {.arg value_col}, and {.arg group_col}",
      message_type = "error"
    )
  }
  df$.x <- as.numeric(df[[distance_col]]) / distance_scale
  df$.y <- as.numeric(df[[value_col]])
  df$.grp <- df[[group_col]]
  has_se <- !is.null(se_col) && se_col %in% names(df)
  if (has_se) {
    se_v <- as.numeric(df[[se_col]])
    df$.ymin <- pmax(0, df$.y - ci_mult * se_v)
    df$.ymax <- df$.y + ci_mult * se_v
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .x, y = .y, colour = .grp, fill = .grp)
  ) +
    ggplot2::geom_vline(
      xintercept = 0,
      linetype = "dashed",
      colour = "#B2BFC3",
      linewidth = 0.35
    )
  if (has_se) {
    p <- p +
      ggplot2::geom_ribbon(
        ggplot2::aes(ymin = .ymin, ymax = .ymax),
        alpha = 0.20,
        colour = NA
      )
  }
  p <- p + ggplot2::geom_line(linewidth = 0.72)

  if (!is.null(facet_col) && facet_col %in% names(df)) {
    labeller_fn <- if (isTRUE(label_parsed)) {
      ggplot2::label_parsed
    } else {
      "label_value"
    }
    p <- p +
      ggplot2::facet_wrap(
        stats::as.formula(paste("~", facet_col)),
        nrow = nrow,
        scales = scales,
        labeller = labeller_fn
      )
  }

  x_labels <- vapply(
    x_breaks,
    function(b) {
      if (b < 0) {
        paste0("\u2212", abs(b))
      } else if (b > 0) {
        paste0("+", b)
      } else {
        "0"
      }
    },
    character(1L)
  )

  p <- p +
    ggplot2::scale_x_continuous(breaks = x_breaks, labels = x_labels) +
    ggplot2::scale_y_continuous(
      limits = c(0, NA),
      expand = ggplot2::expansion(mult = c(0, 0.04))
    ) +
    ggplot2::labs(x = x_label, y = y_label, colour = NULL, fill = NULL)

  if (!is.null(group_colors)) {
    p <- p +
      ggplot2::scale_colour_manual(values = group_colors, name = NULL) +
      ggplot2::scale_fill_manual(values = group_colors, name = NULL)
  }

  p +
    ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        size = base_size * 0.96,
        colour = "#142334",
        margin = ggplot2::margin(b = 1.8)
      ),
      axis.line = ggplot2::element_line(linewidth = 0.4, colour = "#354E6B"),
      axis.ticks = ggplot2::element_line(linewidth = 0.4, colour = "#354E6B"),
      panel.grid.major = ggplot2::element_line(
        colour = "#EAEEF1",
        linewidth = 0.3
      ),
      legend.position = "bottom",
      legend.direction = "horizontal",
      legend.text = ggplot2::element_text(size = base_size * 0.87),
      legend.key.width = grid::unit(4.2, "mm"),
      legend.key.height = grid::unit(1.8, "mm"),
      legend.margin = ggplot2::margin(-4, 0, -1, 0),
      panel.spacing = grid::unit(3.2, "mm"),
      plot.margin = ggplot2::margin(1, 3, 0, 2)
    )
}
