#' @include set_class.R
#' @include set_generics.R
NULL


edge_uniqueness_list <- function(grnDFs, tfs, weight_column) {
  if (length(grnDFs) < 2) {
    log_message(
      "edge_uniqueness requires at least two networks in the list",
      message_type = "error"
    )
  }
  genes <- unlist(
    lapply(grnDFs, function(x) union(x$target, x$regulator)),
    use.names = FALSE
  )
  genes <- unique(genes)
  tfs <- intersect(genes, tfs)
  if (length(tfs) == 0) {
    log_message(
      "No regulators in tfs appear in the networks",
      message_type = "error"
    )
  }

  adj_list <- sapply(names(grnDFs), function(x) NULL)

  check_r("igraph", install = FALSE, strict = TRUE, verbose = FALSE)
  for (df in names(adj_list)) {
    graph <- igraph::graph_from_data_frame(
      grnDFs[[df]][, c("regulator", "target", weight_column)],
      directed = TRUE
    )
    addvtcs <- setdiff(genes, igraph::V(graph)$name)
    graph <- igraph::add_vertices(graph, length(addvtcs), name = addvtcs)
    adj <- igraph::as_adjacency_matrix(graph, attr = weight_column)

    adj <- adj[tfs, ]
    adj <- t(as.matrix(adj))

    adj_list[[df]] <- adj
  }

  full_df <- as.data.frame(as.table(as.matrix(adj_list[[1]])))
  full_df <- full_df[, 1:2]
  colnames(full_df) <- c("target", "regulator")

  for (df in names(adj_list)) {
    add <- as.data.frame(as.table(as.matrix(adj_list[[df]])))
    colnames(add) <- c("target", "regulator", df)

    full_df <- merge(full_df, add, by = c("target", "regulator"))
  }

  full_df$min <- apply(
    full_df[, !names(full_df) %in% c("target", "regulator")],
    1,
    FUN = min
  )
  full_df$max <- apply(
    full_df[, !names(full_df) %in% c("target", "regulator")],
    1,
    FUN = max
  )

  full_df$diff <- full_df$max - full_df$min

  full_df <- full_df[order(full_df$diff, decreasing = TRUE), ]

  full_df
}

#' @title Edge uniqueness across multiple GRNs
#' @md
#' @name edge_uniqueness
#' @param object Named list of GRN data.frames (regulator, target, weight) or CSNObject.
#' @param ... Additional parameters to other functions.
#' @return An edge uniqueness table or the object with this table stored.
#' @rdname edge_uniqueness
#' @export
setGeneric(
  name = "edge_uniqueness",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("edge_uniqueness")
  }
)

#' @md
#' @param tfs Transcription factors to restrict rows of adjacency.
#' @param weight_column Column name for edge weights.
#' @rdname edge_uniqueness
#' @export
setMethod(
  "edge_uniqueness",
  signature(object = "list"),
  function(object, tfs, weight_column) {
    edge_uniqueness_list(object, tfs, weight_column)
  }
)

#' @md
#' @param network Name of dynamic network in `object@networks`.
#' @param celltypes States to include; `NULL` for all.
#' @param weight_cutoff Passed to `export_csn`.
#' @param tfs If `NULL`, uses `object@metadata$tfs`.
#' @rdname edge_uniqueness
#' @export
setMethod(
  "edge_uniqueness",
  signature(object = "Seurat"),
  function(
    object,
    network = NULL,
    celltypes = NULL,
    tfs = NULL,
    weight_column = "weight",
    weight_cutoff = NULL
  ) {
    network <- csn_resolve_network(
      object,
      network = network,
      celltypes = celltypes,
      preferred = "dynamic",
      verbose = TRUE,
      caller = "edge_uniqueness"
    )
    nets <- GetNetwork(object, network = network)
    if (is.null(nets) || !is.list(nets) || length(nets) < 2) {
      log_message(
        "edge_uniqueness requires a dynamic network with at least two states",
        message_type = "error"
      )
    }
    if (is.null(celltypes)) {
      celltypes <- names(nets)
    }
    celltypes <- intersect(celltypes, names(nets))
    if (length(celltypes) < 2) {
      log_message(
        "Need at least two states with networks for edge_uniqueness",
        message_type = "error"
      )
    }

    grnDFs <- lapply(celltypes, function(sid) {
      df <- export_csn(nets[[sid]], weight_cutoff = weight_cutoff)
      if (is.null(df) || nrow(df) == 0) {
        return(NULL)
      }
      df <- as.data.frame(df)
      df[, c("regulator", "target", weight_column), drop = FALSE]
    })
    ok <- !sapply(grnDFs, is.null)
    grnDFs <- grnDFs[ok]
    names(grnDFs) <- celltypes[ok]
    if (length(grnDFs) < 2) {
      log_message(
        "Fewer than two non-empty networks after export",
        message_type = "error"
      )
    }

    if (is.null(tfs)) {
      tfs <- csn_get_tfs(object)
    }
    if (is.null(tfs) || length(tfs) == 0) {
      log_message(
        "Supply tfs= or initialize TFs with {.fn find_motifs}",
        message_type = "error"
      )
    }

    res <- edge_uniqueness_list(grnDFs, tfs, weight_column)
    state <- read_csn_state(object, init = TRUE)
    edge_uniqueness <- state$edge_uniqueness %ss% list()
    edge_uniqueness[[network]] <- list(
      method = "edge_uniqueness",
      celltypes = names(grnDFs),
      tfs = tfs,
      weight_column = weight_column,
      weight_cutoff = weight_cutoff,
      df = res
    )
    state$edge_uniqueness <- edge_uniqueness
    write_csn_state(object, state)
  }
)

#' @rdname edge_uniqueness
#' @export
setMethod(
  "edge_uniqueness",
  signature(object = "CSNObject"),
  function(object, ...) {
    stop_csnobject_runtime()
  }
)


#' Compute a dynamic difference network
#'
#' @md
#' @param edgeDF the result of running edge_uniqueness
#' @param states list of state gene assignments
#' @param condition condition of interest, should be one of the treatment (aka network name) or column names in edgeDF
#' @param type "on" or "off" specifies either finding edges that are active in the condition network but off others or inactive in condition network but active in others
#' @param diff_thresh edge difference threshold to determine if edge is uniquely on or off
#' @param condition_thresh edge weight theshold in condition network to keep or filter out in difference network
#'
#' @return list of dataframes representing the dynamic difference network
#'
#' @export
dynamic_difference_network <- function(
  edgeDF,
  states,
  condition,
  type,
  diff_thresh = 3,
  condition_thresh = 6
) {
  states <- normalize_state_data(states)
  edgeDF <- edgeDF[edgeDF$diff != 0, ]

  states <- lapply(states, function(x) {
    x$mean_expression <- NULL
    x
  })

  temp <- vector(mode = "list", length = length(names(states[[1]])))
  names(temp) <- names(states[[1]])

  for (e in names(states)) {
    temp <- Map(c, temp, states[[e]])
  }

  states <- sapply(temp, unique)

  dynamic_edges <- list()
  for (state in names(states)) {
    dynamic_edges[[state]] <- edgeDF[edgeDF$regulator %in% states[[state]], ]
  }

  edgeDF <- dynamic_edges

  conditions <- names(edgeDF[[1]])[
    !(names(edgeDF[[1]]) %in% c("target", "regulator", "min", "max", "diff"))
  ]
  if (!(condition %in% conditions)) {
    log_message("condition not in network", message_type = "error")
  }
  diffnet <- lapply(edgeDF, function(x) {
    x[, c("target", "regulator", condition, "diff")]
  })
  diffnet <- lapply(diffnet, function(x) x[x$diff > diff_thresh, ])

  if (type == "on") {
    diffnet <- Map(function(x, y) x[x$regulator %in% y, ], diffnet, states)
    diffnet <- lapply(diffnet, function(x) {
      x[x[, condition] >= condition_thresh, ]
    })
  } else if (type == "off") {
    diffnet <- lapply(diffnet, function(x) {
      x[x[, condition] < condition_thresh, ]
    })
  } else {
    log_message("type should be 'on' or 'off'", message_type = "error")
  }

  diffnet
}


#' Perform community detection on a dynamic network
#'
#' @md
#' @param diffnet diffnet
#' @param method community detection method, currently only "louvain"
#' @param use_weights whether or not to use edge weights (for weighted graphs)
#' @param weight_column if using weights, name of the column containing edge weights
#'
#' @return community assignments of nodes in the dynamic network
#'
#' @export
diffnet_community_detection <- function(
  diffnet,
  method = "louvain",
  use_weights = FALSE,
  weight_column = NULL
) {
  if (!identical(method, "louvain")) {
    log_message("Only the Louvain method is supported", message_type = "error")
  }
  check_r("igraph", install = FALSE, strict = TRUE, verbose = FALSE)
  lapply(diffnet, function(edges) {
    graph <- igraph::graph_from_data_frame(edges, directed = FALSE)
    weights <- NA
    if (use_weights) {
      column <- if (is.null(weight_column)) "weight" else weight_column
      if (!column %in% igraph::edge_attr_names(graph)) {
        log_message(
          "Missing edge weight column {.val {column}}",
          message_type = "error"
        )
      }
      weights <- igraph::edge_attr(graph, column)
    }
    igraph::cluster_louvain(graph, weights = weights)
  })
}


#' Adds interaction type to dynamic differential network
#'
#' @md
#' @param diffnet diffnet
#' @param type "on" or "off" depending on the type of differential network. If "on" will assign type based on grnDF_on. Otherwise interaction assigned from grnDF_offlist.
#' @param grnDF_on the static network in which diffnet edges are active
#' @param grnDF_offlist list of static networks in which diffnet edges are inactive
#'
#' @return community assignments of nodes in the dynamic network
#'
#' @export
add_type <- function(
  diffnet,
  type,
  grnDF_on,
  grnDF_offlist
) {
  diffnet <- diffnet[sapply(diffnet, function(x) dim(x)[1]) > 0]
  fun <- function(x, y) {
    merge(x, y, by = c("target", "regulator"), all.x = TRUE)
  }
  if (type == "on") {
    added <- lapply(diffnet, fun, grnDF_on[, c("target", "regulator", "corr")])
    added <- lapply(
      added,
      transform,
      interaction = ifelse(corr < 0, "repression", "activation")
    )
  } else if (type == "off") {
    added <- diffnet
    for (i in 1:length(grnDF_offlist)) {
      added <- lapply(
        added,
        fun,
        grnDF_offlist[[i]][, c("target", "regulator", "corr")]
      )
    }
    added <- lapply(added, function(x) {
      cols <- colnames(x)[grepl("corr", colnames(x))]
      x$interaction <- NA
      x[
        (rowSums((x[, cols] >= 0) | (is.na(x[, cols])), na.rm = TRUE)) ==
          length(cols),
        "interaction"
      ] <- "activation"
      x[
        (rowSums((x[, cols] < 0) | (is.na(x[, cols])), na.rm = TRUE)) ==
          length(cols),
        "interaction"
      ] <- "repression"
      x
    })
  } else {
    log_message("invalid type", message_type = "error")
  }

  added
}


#' Computes frobenius distance in a pairwise manner between two sets of networks
#'
#' @md
#' @param netlist1 list of grnDFs
#' @param netlist2 list of grnDFs
#' @param weight_column	column name containing edge weights
#' @param compare_within_netlist1 whether or not to do pairwise comparisons between networks in netlist1
#' @param compare_within_netlist2 whether or not to do pairwise comparisons between networks in netlist2
#'
#' @return dataframe of frobenius distances
#'
#' @export
compute_frobenius_distance <- function(
  netlist1,
  netlist2,
  weight_column = "weight",
  compare_within_netlist1 = TRUE,
  compare_within_netlist2 = TRUE
) {
  check_r("reshape2", install = FALSE, strict = TRUE, verbose = FALSE)
  as_matrix <- function(edges) {
    mat <- reshape2::acast(edges, regulator ~ target, value.var = weight_column)
    mat[is.na(mat)] <- 0
    mat
  }
  distance <- function(x, y) {
    rows <- union(rownames(x), rownames(y))
    cols <- union(colnames(x), colnames(y))
    delta <- matrix(0, length(rows), length(cols), dimnames = list(rows, cols))
    delta[rownames(x), colnames(x)] <- x
    delta[rownames(y), colnames(y)] <- delta[
      rownames(y),
      colnames(y),
      drop = FALSE
    ] -
      y
    norm(delta, "F")
  }
  compare_network_pairs(
    lapply(netlist1, as_matrix),
    lapply(netlist2, as_matrix),
    compare_within_netlist1,
    compare_within_netlist2,
    distance,
    "score"
  )
}


#' Computes Jaccard similarity between top regulators in two sets of networks
#'
#' @md
#' @param netlist1 list of grnDFs
#' @param netlist2 list of grnDFs
#' @param n_regs the number of top regulators to compare from each network
#' @param compare_within_netlist1 whether or not to do pairwise comparisons between networks in netlist1
#' @param compare_within_netlist2 whether or not to do pairwise comparisons between networks in netlist2
#'
#' @return dataframe of Jaccard similarities of top regulators
#'
#' @export
compute_JI_topregs <- function(
  netlist1,
  netlist2,
  n_regs = 15,
  compare_within_netlist1 = TRUE,
  compare_within_netlist2 = TRUE
) {
  if (
    !is.numeric(n_regs) ||
      length(n_regs) != 1L ||
      !is.finite(n_regs) ||
      n_regs < 1 ||
      n_regs != floor(n_regs)
  ) {
    log_message(
      "Supply a positive integer for {.arg n_regs}",
      message_type = "error"
    )
  }
  top_genes <- function(network) {
    utils::head(calculate_gene_rank(network)$gene, n_regs)
  }
  jaccard <- function(x, y) {
    length(intersect(x, y)) / length(union(x, y))
  }
  compare_network_pairs(
    lapply(netlist1, top_genes),
    lapply(netlist2, top_genes),
    compare_within_netlist1,
    compare_within_netlist2,
    jaccard,
    "jaccard"
  )
}

compare_network_pairs <- function(
  first,
  second,
  within_first,
  within_second,
  metric,
  column
) {
  pairs <- function(x, y, group) {
    if (group == "cross_comparison") {
      indices <- expand.grid(
        X1 = seq_along(x),
        X2 = seq_along(y),
        KEEP.OUT.ATTRS = FALSE
      )
    } else {
      if (length(x) < 2L) {
        return(NULL)
      }
      indices <- data.frame(t(utils::combn(seq_along(x), 2L)))
    }
    indices[[column]] <- vapply(
      seq_len(nrow(indices)),
      function(i) {
        metric(x[[indices$X1[i]]], y[[indices$X2[i]]])
      },
      numeric(1)
    )
    indices$group <- rep(group, nrow(indices))
    indices
  }
  rbind(
    if (within_first) pairs(first, first, "netlist1"),
    if (within_second) pairs(second, second, "netlist2"),
    pairs(first, second, "cross_comparison")
  )
}


#' Plot the dynamic differential network
#'
#' @md
#' @param grn the dynamic network
#' @param tfs TFs
#' @param only_TFs whether or not to only plot TFs and exclude non-regulators
#' @param order the order in which to plot states, or which states to plot
#'
#' @return plot
#'
#' @export
plot_dyn_diffnet <- function(
  grn,
  tfs,
  only_TFs = TRUE,
  order = NULL
) {
  check_r(
    c("ggnetwork", "gridExtra", "igraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  g <- list()

  if (!is.null(order)) {
    grn <- grn[order]
  }

  for (i in 1:length(grn)) {
    df <- grn[[i]]

    if (only_TFs) {
      df <- df[df$target %in% tfs, ]
    }
    if (nrow(df) == 0) {
      next
    }

    net <- igraph::graph_from_data_frame(
      df[, c("regulator", "target", "interaction")],
      directed = FALSE
    )
    layout <- igraph::layout_with_fr(net)
    rownames(layout) <- igraph::V(net)$name
    layout_ordered <- layout[igraph::V(net)$name, ]
    tfnet <- ggnetwork::ggnetwork(net, layout = layout_ordered, cell.jitter = 0)
    tfnet$is_regulator <- as.character(tfnet$name %in% tfs)

    cols <- c("activation" = "blue", "repression" = "red")
    g[[i]] <- ggplot() +
      ggnetwork::geom_edges(
        data = tfnet,
        aes(x = x, y = y, xend = xend, yend = yend, color = interaction),
        size = 0.75,
        curvature = 0.1,
        alpha = .6
      ) +
      scale_color_manual(values = cols) +
      ggnetwork::geom_nodes(
        data = tfnet,
        aes(x = x, y = y, xend = xend, yend = yend),
        color = "darkgray",
        size = 6,
        alpha = .5
      ) +
      ggnetwork::geom_nodes(
        data = tfnet[tfnet$is_regulator == "TRUE", ],
        aes(x = x, y = y, xend = xend, yend = yend),
        color = "#894276",
        size = 6,
        alpha = .8
      ) +
      ggnetwork::geom_nodelabel_repel(
        data = tfnet,
        aes(x = x, y = y, label = name),
        size = 2.5,
        color = "#4994C4"
      ) +
      ggnetwork::theme_blank() +
      ggtitle(names(grn)[i])

    g[[i]] <- g[[i]] + theme(legend.position = "none")
  }
  g <- g[!sapply(g, is.null)]
  do.call(gridExtra::grid.arrange, g)
}


#' Plot the dynamic differential network but colored by communities and optionally faded by betweenness
#'
#' @md
#' @param grn the dynamic network
#' @param tfs TFs
#' @param only_TFs whether or not to only plot TFs and exclude non-regulators
#' @param order the order in which to plot states, or which states to plot
#' @param compute_betweenness whether or not to fade nodes by betweenness
#'
#' @return plot
#'
#' @export
plot_diffnet_detail <- function(
  grn,
  tfs,
  only_TFs = TRUE,
  order = NULL,
  compute_betweenness = TRUE
) {
  check_r(
    c("RColorBrewer", "ggnetwork", "gridExtra", "igraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  g <- list()

  if (!is.null(order)) {
    grn <- grn[order]
  }

  if (
    any(
      sapply(grn, function(x) {
        ("interaction" %in% names(x))
      }) ==
        FALSE
    )
  ) {
    grn <- add_interaction_type(grn)
  }

  for (i in 1:length(grn)) {
    df <- grn[[i]]

    if (only_TFs) {
      df <- df[df$target %in% tfs, ]
    }
    if (nrow(df) == 0) {
      next
    }

    df <- df[, c("regulator", "target", "weight", "interaction")]

    net <- igraph::graph_from_data_frame(df, directed = FALSE)

    if (compute_betweenness) {
      b <- igraph::betweenness(net, directed = FALSE, normalized = TRUE)
      b <- as.data.frame(b)
      colnames(b) <- "betweenness"
      b$gene <- rownames(b)
      b <- b[, c("gene", "betweenness")]
      c <- as.data.frame(as.table(igraph::membership(igraph::cluster_louvain(
        net
      ))))
      colnames(c) <- c("gene", "communities")
      vtx_features <- merge(b, c, by = "gene", all = TRUE)
    } else {
      c <- as.data.frame(as.table(igraph::membership(igraph::cluster_louvain(
        net
      ))))
      colnames(c) <- c("gene", "communities")
      vtx_features <- c
    }

    layout <- igraph::layout_with_fr(net)
    rownames(layout) <- igraph::V(net)$name
    layout_ordered <- layout[igraph::V(net)$name, ]
    tfnet <- ggnetwork::ggnetwork(net, layout = layout_ordered, cell.jitter = 0)
    tfnet$is_regulator <- as.character(tfnet$name %in% tfs)
    if (compute_betweenness) {
      tfnet$betweenness <- vtx_features$betweenness[match(
        tfnet$name,
        vtx_features$gene
      )]
    }
    tfnet$communities <- as.factor(vtx_features$communities[match(
      tfnet$name,
      vtx_features$gene
    )])

    cols <- c("activation" = "blue", "repression" = "red")
    num_cols2 <- length(unique(tfnet$communities))
    if (num_cols2 <= 8) {
      cols2 <- RColorBrewer::brewer.pal(num_cols2, "Set1")
    } else {
      cols2 <- grDevices::colorRampPalette(RColorBrewer::brewer.pal(8, "Set1"))(
        num_cols2
      )
    }
    names(cols2) <- unique(tfnet$communities)
    cols <- c(cols, cols2)

    if (compute_betweenness) {
      g[[i]] <- ggplot() +
        ggnetwork::geom_edges(
          data = tfnet,
          aes(x = x, y = y, xend = xend, yend = yend, color = interaction),
          size = 0.75,
          curvature = 0.1,
          alpha = .6
        ) +
        scale_color_manual(values = cols) +
        ggnetwork::geom_nodes(
          data = tfnet,
          aes(x = x, y = y, xend = xend, yend = yend),
          color = "darkgray",
          size = 6,
          alpha = .5
        ) +
        ggnetwork::geom_nodes(
          data = tfnet[tfnet$is_regulator == "TRUE", ],
          aes(
            x = x,
            y = y,
            xend = xend,
            yend = yend,
            color = communities,
            alpha = betweenness + .5
          ),
          size = 6
        ) +
        ggnetwork::geom_nodelabel_repel(
          data = tfnet,
          aes(x = x, y = y, label = name),
          size = 2.5,
          color = "#4994C4"
        ) +
        ggnetwork::theme_blank() +
        ggtitle(names(grn)[i])
    } else {
      g[[i]] <- ggplot() +
        ggnetwork::geom_edges(
          data = tfnet,
          aes(x = x, y = y, xend = xend, yend = yend, color = interaction),
          size = 0.75,
          curvature = 0.1,
          alpha = .6
        ) +
        scale_color_manual(values = cols) +
        ggnetwork::geom_nodes(
          data = tfnet,
          aes(x = x, y = y, xend = xend, yend = yend),
          color = "darkgray",
          size = 6,
          alpha = .5
        ) +
        ggnetwork::geom_nodes(
          data = tfnet[tfnet$is_regulator == "TRUE", ],
          aes(x = x, y = y, xend = xend, yend = yend, color = communities),
          alpha = .5,
          size = 6
        ) +
        ggnetwork::geom_nodelabel_repel(
          data = tfnet,
          aes(x = x, y = y, label = name),
          size = 2.5,
          color = "#4994C4"
        ) +
        ggnetwork::theme_blank() +
        ggtitle(names(grn)[i])
    }

    g[[i]] <- g[[i]] + theme(legend.position = "none")
  }
  g <- g[!sapply(g, is.null)]
  do.call(gridExtra::grid.arrange, g)
}
