#' @title quick plot of dynamic networks
#'
#' @md
#' @param network the result of running split_network_by_states
#' @param regulators regulators
#' @param only_TFs plot only regulator network
#' @param network_order which states or transitions to plot
#' @param weight_threshold weight_threshold
#'
#' @return plot
#'
#' @export
plot_dynamic_network <- function(
  network,
  regulators,
  only_TFs = TRUE,
  network_order = NULL,
  weight_threshold = NULL
) {
  check_r(
    c("ggnetwork", "gridExtra", "igraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  network <- normalize_state_data(network)
  plot_list <- list()

  network_order <- normalize_state_labels(network_order)
  if (!is.null(network_order)) {
    network <- network[network_order]
  }

  for (i in 1:length(network)) {
    network_table <- network[[i]]

    colnames(network_table) <- c("regulator", "target", "weight")
    if (only_TFs) {
      network_table <- network_table[network_table$regulator %in% regulators, ]
    }
    if (!is.null(weight_threshold)) {
      network_table <- network_table[
        abs(network_table$weight) > weight_threshold,
      ]
    }
    network_table$interaction <- "Activation"
    network_table$interaction[network_table$weight < 0] <- "Repression"

    net <- igraph::graph_from_data_frame(
      network_table[, c("regulator", "target", "interaction")],
      directed = FALSE
    )
    layout <- igraph::layout_with_fr(net)
    rownames(layout) <- igraph::V(net)$name
    layout_ordered <- layout[igraph::V(net)$name, ]
    network_plot_data <- ggnetwork::ggnetwork(
      net,
      layout = layout_ordered,
      cell.jitter = 0
    )
    network_plot_data$is_regulator <- as.character(
      network_plot_data$name %in% regulators
    )

    cols <- c("Activation" = "blue", "Repression" = "red")
    plot_list[[i]] <- ggplot() +
      ggnetwork::geom_edges(
        data = network_plot_data,
        aes(x = x, y = y, xend = xend, yend = yend, color = interaction),
        linewidth = 0.75,
        curvature = 0.1,
        alpha = 0.6
      ) +
      ggnetwork::geom_nodes(
        data = network_plot_data,
        aes(x = x, y = y),
        color = "darkgray",
        size = 6,
        alpha = 0.5
      ) +
      ggnetwork::geom_nodes(
        data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
        aes(x = x, y = y),
        color = "#894276",
        size = 6,
        alpha = 0.8
      ) +
      scale_color_manual(values = cols) +
      ggnetwork::geom_nodelabel_repel(
        data = network_plot_data[network_plot_data$is_regulator == "FALSE", ],
        aes(x = x, y = y, label = name),
        size = 2,
        color = "#4994C4"
      ) +
      ggnetwork::geom_nodelabel_repel(
        data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
        aes(x = x, y = y, label = name),
        size = 3.5,
        color = "black"
      ) +
      ggnetwork::theme_blank() +
      ggtitle(names(network)[i])

    common_legend <- get_legend(plot_list[[i]])
    plot_list[[i]] <- plot_list[[i]] + theme(legend.position = "none")
  }

  plot_list$legend <- common_legend
  do.call(gridExtra::grid.arrange, plot_list)
}


#' Plot the dynamic differential network but colored by communities and optionally faded by igraph::betweenness
#'
#' @md
#' @param network the dynamic network
#' @param regulators regulators
#' @param top_edges top_edges
#' @param only_TFs whether or not to only plot regulators and exclude non-regulators
#' @param network_order the network_order in which to plot states, or which states to plot
#' @param communities community assignments or the result of running find_commumities.
#' The names in this object should match the names of the state networks in network.
#' If NULL, it will be automatically run.
#' @param compute_betweenness whether or not to fade nodes by igraph::betweenness
#'
#' @return plot
#'
#' @export
plot_detail_network <- function(
  network,
  regulators,
  top_edges = NULL,
  only_TFs = TRUE,
  network_order = NULL,
  communities = NULL,
  compute_betweenness = TRUE
) {
  check_r(
    c("RColorBrewer", "ggnetwork", "gridExtra", "igraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  network <- normalize_state_data(network)
  communities <- normalize_state_data(communities)
  plot_list <- list()

  if (!is.null(communities)) {
    if (names(communities) != names(network)) {
      names(communities) <- names(network)
    }
  }

  network_order <- normalize_state_labels(network_order)
  if (!is.null(network_order)) {
    network <- network[network_order]
    if (!is.null(communities)) {
      communities <- communities[network_order]
    }
  }

  if (
    any(
      sapply(network, function(x) {
        ("interaction" %in% names(x))
      }) ==
        FALSE
    )
  ) {
    network <- add_interaction_type(network)
  }

  for (i in seq_len(length(network))) {
    log_message("Plotting for {i}/{length(network)} networks")

    network_table <- network[[i]]

    if (!is.null(top_edges)) {
      network_table <- network_table[1:top_edges, ]
    }

    if (only_TFs) {
      network_table <- network_table[network_table$target %in% regulators, ]
    }
    if (nrow(network_table) == 0) {
      next
    }

    network_table <- network_table[, c(
      "regulator",
      "target",
      "weight",
      "interaction"
    )]
    network_table$weight <- abs(network_table$weight)

    net <- igraph::graph_from_data_frame(
      network_table,
      directed = FALSE
    )

    if (compute_betweenness) {
      betweenness <- igraph::betweenness(
        net,
        directed = FALSE,
        normalized = TRUE
      )
      betweenness <- as.data.frame(betweenness)
      colnames(betweenness) <- "betweenness"
      betweenness$gene <- rownames(betweenness)
      if (!is.null(communities)) {
        communities <- communities
      } else {
        communities <- as.data.frame(
          as.table(
            igraph::membership(igraph::cluster_louvain(net))
          )
        )
      }
      colnames(communities) <- c("gene", "communities")
      vtx_features <- merge(betweenness, communities, by = "gene", all = TRUE)
    } else {
      if (!is.null(communities)) {
        communities <- communities
      } else {
        communities <- as.data.frame(
          as.table(
            igraph::membership(igraph::cluster_louvain(net))
          )
        )
      }
      colnames(communities) <- c("gene", "communities")
      vtx_features <- communities
    }

    layout <- igraph::layout_with_fr(net)
    rownames(layout) <- igraph::V(net)$name
    layout_ordered <- layout[igraph::V(net)$name, ]

    network_plot_data <- ggnetwork::ggnetwork(
      net,
      layout = layout_ordered,
      cell.jitter = 0
    )

    network_plot_data$is_regulator <- as.character(
      network_plot_data$name %in% regulators
    )
    if (compute_betweenness) {
      network_plot_data$betweenness <- vtx_features$betweenness[match(
        network_plot_data$name,
        vtx_features$gene
      )]
    }
    network_plot_data$communities <- as.factor(
      vtx_features$communities[match(network_plot_data$name, vtx_features$gene)]
    )

    cols <- c("Activation" = "blue", "Repression" = "red")
    num_cols2 <- length(unique(network_plot_data$communities))
    if (num_cols2 <= 8) {
      cols2 <- RColorBrewer::brewer.pal(num_cols2, "Set1")
    } else {
      cols2 <- grDevices::colorRampPalette(
        RColorBrewer::brewer.pal(8, "Set1")
      )(num_cols2)
    }
    names(cols2) <- unique(network_plot_data$communities)
    cols <- c(cols, cols2)

    p <- ggplot() +
      ggnetwork::geom_edges(
        data = network_plot_data,
        aes(
          x = x,
          y = y,
          xend = xend,
          yend = yend,
          linewidth = weight,
          color = interaction
        ),
        curvature = 0.1,
        alpha = 0.6
      ) +
      scale_color_manual(values = cols) +
      ggnetwork::geom_nodes(
        data = network_plot_data[network_plot_data$is_regulator == "FALSE", ],
        aes(x = x, y = y),
        color = "darkgray",
        alpha = 0.5,
        size = 6
      )
    if (compute_betweenness) {
      p <- p +
        ggnetwork::geom_nodes(
          data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
          aes(x = x, y = y, color = communities, alpha = betweenness),
          size = 6
        )
    } else {
      p <- p +
        ggnetwork::geom_nodes(
          data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
          aes(x = x, y = y, color = communities),
          alpha = .5,
          size = 6
        )
    }
    p <- p +
      ggnetwork::geom_nodelabel_repel(
        data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
        aes(x = x, y = y, label = name),
        size = 2.5,
        color = "#894276"
      ) +
      ggnetwork::geom_nodelabel_repel(
        data = network_plot_data[network_plot_data$is_regulator == "FALSE", ],
        aes(x = x, y = y, label = name),
        size = 2.5,
        color = "#4994C4"
      ) +
      ggnetwork::theme_blank() +
      ggtitle(names(network)[i]) +
      theme(legend.position = "none")

    plot_list[[i]] <- p
  }
  plot_list <- plot_list[!sapply(plot_list, is.null)]

  do.call(gridExtra::grid.arrange, plot_list)
}

ranked_network_genes <- function(ranks, column = "page_rank") {
  genes <- if ("gene" %in% names(ranks)) {
    as.character(ranks$gene)
  } else {
    rownames(ranks)
  }
  if (
    is.null(genes) ||
      anyNA(genes) ||
      anyDuplicated(genes) ||
      !is.numeric(ranks[[column]]) ||
      any(!is.finite(ranks[[column]]))
  ) {
    log_message(
      "Supply unique genes and finite {.val {column}} scores in {.arg gene_ranks}",
      message_type = "error"
    )
  }
  genes[order(ranks[[column]], decreasing = TRUE)]
}

#' @title Plot top regulators and targets across networks
#'
#' @md
#' @param network_list A list of network tables with regulator, target and weight columns.
#' @param gene_ranks Optional per-network tables from [compute_pagerank()].
#' @param regulators regulators
#' @param targets targets
#' @param regulators_num number of top regulators to plot
#' @param targets_num number of top targets to plot for each regulator
#' @param network_order which states or transitions to plot
#' @param method How to select regulators. Use `"weight"` for the input network
#'   order or `"page_rank"` for ranks supplied in `gene_ranks` or computed by
#'   [calculate_gene_rank()].
#'
#' @return A patchwork of the selected networks with a shared legend.
#'
#' @export
plot_top_features <- function(
  network_list,
  gene_ranks = NULL,
  regulators = NULL,
  targets = NULL,
  regulators_num = NULL,
  targets_num = NULL,
  network_order = NULL,
  method = "weight"
) {
  check_r(
    c("ggnetwork", "igraph", "patchwork"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  if (is.null(names(network_list))) {
    names(network_list) <- as.character(seq_along(network_list))
  }
  if (is.data.frame(gene_ranks) && length(network_list) == 1L) {
    gene_ranks <- list(gene_ranks)
  }
  if (!is.null(gene_ranks) && is.null(names(gene_ranks))) {
    names(gene_ranks) <- names(network_list)
  }
  network_list <- normalize_state_data(network_list)
  gene_ranks <- normalize_state_data(gene_ranks)
  plot_list <- list()

  network_order <- normalize_state_labels(network_order)
  if (!is.null(network_order)) {
    network_list <- network_list[network_order]
  }

  method <- match.arg(method, c("weight", "page_rank"))
  common_legend <- NULL
  for (state in names(network_list)) {
    network_table <- network_list[[state]]
    if (is.null(network_table) || !nrow(network_table)) {
      next
    }
    log_message("Plotting network {.val {state}}")
    if (method == "page_rank") {
      ranks <- if (is.null(gene_ranks)) {
        calculate_gene_rank(network_table)
      } else {
        gene_ranks[[state]]
      }
      ranked <- ranked_network_genes(ranks)
    }
    top_regulators <- if (!is.null(regulators)) {
      intersect(regulators, network_table$regulator)
    } else if (method == "page_rank") {
      intersect(ranked, network_table$regulator)
    } else {
      unique(network_table$regulator)
    }
    if (!is.null(regulators_num)) {
      top_regulators <- utils::head(top_regulators, regulators_num)
    }
    if (!length(top_regulators)) {
      next
    }
    network_table_plot <- map_dfr_list(top_regulators, function(x) {
      edges <- network_table[network_table$regulator == x, , drop = FALSE]
      selected <- if (!is.null(targets)) {
        intersect(targets, edges$target)
      } else if (method == "page_rank") {
        intersect(ranked, edges$target)
      } else {
        unique(edges$target)
      }
      if (!is.null(targets_num)) {
        selected <- utils::head(selected, targets_num)
      }
      edges[edges$target %in% selected, , drop = FALSE]
    })
    if (!nrow(network_table_plot)) {
      next
    }
    i <- length(plot_list) + 1L
    network_table_plot <- add_interaction_type(network_table_plot)
    network_table_plot$weight <- abs(network_table_plot$weight)
    net <- igraph::graph_from_data_frame(
      network_table_plot,
      directed = FALSE
    )

    layout <- igraph::layout_with_fr(net)
    rownames(layout) <- igraph::V(net)$name
    layout_ordered <- layout[igraph::V(net)$name, ]
    network_plot_data <- ggnetwork::ggnetwork(
      net,
      layout = layout_ordered,
      cell.jitter = 0
    )

    network_plot_data$is_regulator <- as.character(
      network_plot_data$name %in% top_regulators
    )

    cols <- c("Activation" = "#3366cc", "Repression" = "#ff0066")

    plot_list[[i]] <- ggplot() +
      ggnetwork::geom_edges(
        data = network_plot_data,
        aes(
          x = x,
          y = y,
          xend = xend,
          yend = yend,
          color = interaction
        ),
        linewidth = 0.75,
        curvature = 0.1,
        alpha = 0.6
      ) +
      ggnetwork::geom_nodes(
        data = network_plot_data[network_plot_data$is_regulator == "FALSE", ],
        aes(x = x, y = y),
        color = "darkgray",
        size = 6,
        alpha = 0.8
      ) +
      ggnetwork::geom_nodes(
        data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
        aes(x = x, y = y),
        color = "#894276",
        size = 6,
        alpha = 0.8
      ) +
      scale_color_manual(values = cols) +
      ggnetwork::geom_nodelabel_repel(
        data = network_plot_data[network_plot_data$is_regulator == "FALSE", ],
        aes(x = x, y = y, label = name),
        size = 2,
        color = "#4994C4"
      ) +
      ggnetwork::geom_nodelabel_repel(
        data = network_plot_data[network_plot_data$is_regulator == "TRUE", ],
        aes(x = x, y = y, label = name),
        size = 2.5,
        color = "#894276"
      ) +
      ggnetwork::theme_blank() +
      ggtitle(state)

    if (
      is.null(common_legend) |
        length(unique(network_table_plot$interaction)) == 2
    ) {
      common_legend <- get_legend(plot_list[[i]])
    }

    plot_list[[i]] <- plot_list[[i]] + theme(legend.position = "none")
  }
  if (!length(plot_list)) {
    log_message(
      "No edges match the selected regulators and targets",
      message_type = "error"
    )
  }
  plot_list$legend <- common_legend

  patchwork::wrap_plots(plot_list)
}

select_target_networks <- function(
  network,
  targets,
  gene_ranks,
  weight_column,
  regulators_num
) {
  ktgraph <- list()
  for (state in names(network)) {
    network_table <- network[[state]]
    tgs <- intersect(targets, network_table$target)
    if (!length(tgs)) {
      next
    }
    ranks <- gene_ranks[[state]]
    if (is.null(ranks) && weight_column == "page_rank") {
      ranks <- calculate_gene_rank(network_table)
    }
    by_gene <- weight_column %in% names(ranks)
    if (by_gene) {
      ranked <- ranked_network_genes(ranks, weight_column)
    } else if (!weight_column %in% names(network_table)) {
      log_message(
        "Unknown {.arg weight_column} {.val {weight_column}}",
        message_type = "error"
      )
    }
    network_table$interaction <- ifelse(
      network_table$weight < 0,
      "Repression",
      "Activation"
    )
    ktgraph[[state]] <- map_dfr_list(tgs, function(target) {
      edges <- network_table[network_table$target == target, , drop = FALSE]
      if (by_gene) {
        rows <- match(intersect(ranked, edges$regulator), edges$regulator)
      } else {
        rows <- order(edges[[weight_column]], decreasing = TRUE)
      }
      edges[
        utils::head(rows, regulators_num),
        c("regulator", "target", "interaction"),
        drop = FALSE
      ]
    })
  }
  ktgraph <- Filter(function(edges) nrow(edges) > 0L, ktgraph)
  if (!length(ktgraph)) {
    log_message("No matching target edges", message_type = "error")
  }
  ktgraph
}

state_expression <- function(states, state, index) {
  if (is.null(states)) {
    return(NULL)
  }
  if (is.data.frame(states$mean_expression)) {
    return(states$mean_expression)
  }
  if (!is.null(names(states))) {
    return(states[[state]]$mean_expression)
  }
  if (!is.na(index) && index <= length(states)) states[[index]]$mean_expression
}

#' quick plot of top regulators given targets in dynamic networks based on reconstruction weight, colored by expression and interaction type
#'
#' @md
#' @param network the result of running split_network_by_states
#' @param targets targets
#' @param states_list result of running assign_genes_to_states
#' @param weight_column column name containing reconstruction weights to use
#' @param gene_ranks gene_ranks
#' @param regulators_num number of top regulators to plot
#' @param network_order which states or transitions to plot
#' @param fixed_layout whether or not to fix node positions across state networks
#' @param layout_alg layout algorithm if fixed_layout. Defaults to FR. Ignored if fixed_layout==FALSE.
#' @param declutter if TRUE, will only label nodes with active interactions in given network
#'
#' @return plot
#'
#' @export
plot_targets_with_top_regulators_detail <- function(
  network,
  targets,
  states_list,
  weight_column = "weight",
  gene_ranks = NULL,
  regulators_num = 5,
  network_order = NULL,
  fixed_layout = TRUE,
  layout_alg = "fr",
  declutter = TRUE
) {
  check_r(
    c("ggnetwork", "gridExtra", "igraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  network <- normalize_state_data(network)
  original_order <- names(network)
  states_list <- normalize_state_data(states_list)
  gene_ranks <- normalize_state_data(gene_ranks)
  plot_list <- list()

  network_order <- normalize_state_labels(network_order)
  if (!is.null(network_order)) {
    network <- network[network_order]
  }

  ktgraph <- select_target_networks(
    network,
    targets,
    gene_ranks,
    weight_column,
    regulators_num
  )
  network <- network[names(ktgraph)]

  if (fixed_layout) {
    agg <- dplyr::bind_rows(ktgraph)[, c("regulator", "target", "interaction")]
    agg <- agg[!duplicated(agg), ]
    agg <- igraph::graph_from_data_frame(agg, directed = FALSE)
    agg <- igraph::delete_vertices(
      agg,
      v = igraph::V(agg)$name[is.na(igraph::V(agg)$name)]
    )

    if (layout_alg == "sugiyama") {
      layout <- igraph::layout_with_sugiyama(agg)
      layout <- layout$layout
    } else if (layout_alg == "mds") {
      layout <- igraph::layout_with_mds(agg)
    } else if (layout_alg == "lefttoright") {
      layout <- igraph::layout_with_mds(agg)
      agg_vtcs <- data.frame(name = igraph::V(agg)$name)

      temp_splits <- list()
      for (i in 1:length(ktgraph)) {
        temp_splits[[i]] <- union(ktgraph[[i]]$regulator, ktgraph[[i]]$target)
      }

      rownames(agg_vtcs) <- agg_vtcs$name
      agg_vtcs$avg_state <- NA
      for (row in rownames(agg_vtcs)) {
        agg_vtcs[row, "avg_state"] <- mean(which(sapply(
          temp_splits,
          FUN = function(x) row %in% x
        )))
      }

      layout[, 1] <- jitter(agg_vtcs$avg_state, factor = 5)
    } else {
      layout <- igraph::layout_with_fr(agg)
    }

    rownames(layout) <- igraph::V(agg)$name
  }

  for (i in seq_along(network)) {
    state <- names(network)[i]
    edges_to_keep <- ktgraph[[state]]
    mean_expression <- state_expression(
      states_list,
      state,
      match(state, original_order)
    )
    if (is.null(mean_expression)) {
      log_message(
        "Missing expression data for {.val {state}}",
        message_type = "error"
      )
    }

    if (fixed_layout) {
      net <- igraph::graph_from_data_frame(
        edges_to_keep[, c("regulator", "target", "interaction")],
        directed = FALSE
      )

      addvtcs <- igraph::V(agg)$name[
        !(igraph::V(agg)$name %in% igraph::V(net)$name)
      ]
      net <- igraph::add_vertices(
        net,
        length(addvtcs),
        attr = list(name = addvtcs)
      )
    } else {
      net <- igraph::graph_from_data_frame(
        edges_to_keep[, c("regulator", "target", "interaction")],
        directed = FALSE
      )
    }

    net <- igraph::delete_vertices(
      net,
      v = igraph::V(net)$name[is.na(igraph::V(net)$name)]
    )
    net <- igraph::delete_vertices(
      net,
      v = igraph::V(net)$name[igraph::V(net)$name == "NA"]
    )

    endpoints <- state_endpoints(state)
    expression_from <- mean_expression[mean_expression$state == endpoints[1L], ]
    expression_to <- mean_expression[mean_expression$state == endpoints[2L], ]
    if (endpoints[1L] == endpoints[2L]) {
      igraph::V(net)$expression <- expression_from$mean_expression[match(
        igraph::V(net)$name,
        expression_from$gene
      )]
    } else {
      igraph::V(net)$expression <- ifelse(
        igraph::V(net)$name %in% edges_to_keep$regulator,
        expression_from$mean_expression[match(
          igraph::V(net)$name,
          expression_from$gene
        )],
        expression_to$mean_expression[match(
          igraph::V(net)$name,
          expression_to$gene
        )]
      )
    }

    if (fixed_layout) {
      layout_ordered <- layout[igraph::V(net)$name, ]
      network_plot_data <- ggnetwork::ggnetwork(
        net,
        layout = layout_ordered,
        cell.jitter = 0
      )
    } else {
      layout <- igraph::layout_with_fr(net)
      rownames(layout) <- igraph::V(net)$name
      layout_ordered <- layout[igraph::V(net)$name, ]
      network_plot_data <- ggnetwork::ggnetwork(
        net,
        layout = layout_ordered,
        cell.jitter = 0
      )
    }

    network_plot_data$type <- "regulator"
    network_plot_data$type[
      network_plot_data$name %in% targets
    ] <- "known target"
    network_plot_data$type <- factor(
      network_plot_data$type,
      levels = c("regulator", "known target")
    )

    network_plot_data <- network_plot_data[!(is.na(network_plot_data$name)), ]

    cols <- c("Activation" = "blue", "Repression" = "red")

    plot_list[[i]] <- ggplot() +
      ggnetwork::geom_edges(
        data = network_plot_data,
        aes(x = x, y = y, xend = xend, yend = yend, color = interaction),
        linewidth = 0.75,
        curvature = 0.1,
        alpha = .6
      ) +
      ggnetwork::geom_nodes(
        data = network_plot_data,
        aes(x = x, y = y, shape = type, size = expression, alpha = expression),
        color = "black"
      ) +
      scale_color_manual(values = cols) +
      ggnetwork::theme_blank() +
      ggtitle(names(network)[i])

    if (declutter) {
      keep <- union(edges_to_keep$regulator, edges_to_keep$target)
      plot_list[[i]] <- plot_list[[i]] +
        ggnetwork::geom_nodelabel_repel(
          data = network_plot_data[network_plot_data$name %in% keep, ],
          aes(x = x, y = y, label = name),
          size = 2.5,
          color = "#4994C4"
        )
    } else {
      plot_list[[i]] <- plot_list[[i]] +
        ggnetwork::geom_nodelabel_repel(
          data = network_plot_data,
          aes(x = x, y = y, label = name),
          size = 2.5,
          color = "#4994C4"
        )
    }

    common_legend <- get_legend(plot_list[[i]])

    plot_list[[i]] <- plot_list[[i]] + theme(legend.position = "none")
  }

  plot_list[sapply(plot_list, is.null)] <- NULL

  plot_list$legend <- common_legend
  do.call(gridExtra::grid.arrange, plot_list)
}


#' Updated plot of top regulators given targets in dynamic networks based on a weight column.
#' Top regulators computed for each state, but maintained in plot across states if present in state subnetwork.
#'
#' @md
#' @param network the result of running split_network_by_states
#' @param targets targets
#' @param states result of running assign_genes_to_states
#' @param weight_column column name containing reconstruction weights to use
#' @param gene_ranks gene_ranks
#' @param regulators_num number of top regulators to plot
#' @param network_order which states or transitions to plot
#' @param fixed_layout whether or not to fix node positions across state networks
#' @param declutter if TRUE, will only label nodes with active interactions in given network
#' @param show_expression if TRUE, size and shade of node indicates mean expression in a given state.
#' @param node_size node_size
#' @param label_size label_size
#' @param title_size title_size
#' @param legend_size legend_size
#'
#' @return plot
#'
#' @export
plot_targets_and_regulators <- function(
  network,
  targets,
  states = NULL,
  weight_column = "weight",
  gene_ranks = NULL,
  regulators_num = 5,
  network_order = NULL,
  fixed_layout = TRUE,
  declutter = TRUE,
  show_expression = TRUE,
  node_size = 5,
  label_size = 2,
  title_size = 10,
  legend_size = 8
) {
  check_r(
    c("ggnetwork", "gridExtra", "igraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  network <- normalize_state_data(network)
  original_order <- names(network)
  states <- normalize_state_data(states)
  use_expression <- show_expression
  gene_ranks <- normalize_state_data(gene_ranks)
  plot_list <- list()

  network_order <- normalize_state_labels(network_order)
  if (!is.null(network_order)) {
    network <- network[network_order]
  }

  ktgraph <- select_target_networks(
    network,
    targets,
    gene_ranks,
    weight_column,
    regulators_num
  )
  network <- network[names(ktgraph)]

  agg <- dplyr::bind_rows(ktgraph)[, c("regulator", "target", "interaction")]
  agg <- agg[!duplicated(agg), ]
  agg_net <- igraph::graph_from_data_frame(agg, directed = FALSE)
  agg_net <- igraph::delete_vertices(
    agg_net,
    v = igraph::V(agg_net)$name[is.na(igraph::V(agg_net)$name)]
  )

  if (fixed_layout) {
    layout <- igraph::layout_with_fr(agg_net)
    rownames(layout) <- igraph::V(agg_net)$name
  }

  for (i in seq_along(network)) {
    state <- names(network)[i]
    edges_to_keep <- ktgraph[[state]]
    mean_expression <- state_expression(
      states,
      state,
      match(state, original_order)
    )
    show_expression <- use_expression && !is.null(mean_expression)

    keys <- c("regulator", "target")
    to_add <- dplyr::anti_join(agg, edges_to_keep, by = keys)
    to_add <- dplyr::semi_join(to_add, network[[state]], by = keys)
    edges_to_keep <- rbind(edges_to_keep, to_add)

    if (fixed_layout) {
      net <- igraph::graph_from_data_frame(
        edges_to_keep[, c("regulator", "target", "interaction")],
        directed = FALSE
      )

      addvtcs <- igraph::V(agg_net)$name[
        !(igraph::V(agg_net)$name %in% igraph::V(net)$name)
      ]
      net <- igraph::add_vertices(
        net,
        length(addvtcs),
        attr = list(name = addvtcs)
      )
    } else {
      net <- igraph::graph_from_data_frame(
        edges_to_keep[, c("regulator", "target", "interaction")],
        directed = FALSE
      )
    }

    net <- igraph::delete_vertices(
      net,
      v = igraph::V(net)$name[is.na(igraph::V(net)$name)]
    )
    net <- igraph::delete_vertices(
      net,
      v = igraph::V(net)$name[igraph::V(net)$name == "NA"]
    )

    if (show_expression) {
      endpoints <- state_endpoints(state)
      expression_from <- mean_expression[
        mean_expression$state == endpoints[1L],
      ]
      expression_to <- mean_expression[mean_expression$state == endpoints[2L], ]
      if (endpoints[1L] == endpoints[2L]) {
        igraph::V(net)$expression <- expression_from$mean_expression[match(
          igraph::V(net)$name,
          expression_from$gene
        )]
      } else {
        igraph::V(net)$expression <- ifelse(
          igraph::V(net)$name %in% edges_to_keep$regulator,
          expression_from$mean_expression[match(
            igraph::V(net)$name,
            expression_from$gene
          )],
          expression_to$mean_expression[match(
            igraph::V(net)$name,
            expression_to$gene
          )]
        )
      }
    }

    if (fixed_layout) {
      layout_ordered <- layout[igraph::V(net)$name, ]
      network_plot_data <- ggnetwork::ggnetwork(
        net,
        layout = layout_ordered,
        cell.jitter = 0
      )
    } else {
      layout <- igraph::layout_with_fr(net)
      rownames(layout) <- igraph::V(net)$name
      layout_ordered <- layout[igraph::V(net)$name, ]
      network_plot_data <- ggnetwork::ggnetwork(
        net,
        layout = layout_ordered,
        cell.jitter = 0
      )
    }

    network_plot_data$type <- "regulator"
    network_plot_data$type[
      network_plot_data$name %in% targets
    ] <- "known target"
    network_plot_data$type <- factor(
      network_plot_data$type,
      levels = c("regulator", "known target")
    )

    network_plot_data <- network_plot_data[!(is.na(network_plot_data$name)), ]

    cols <- c("Activation" = "blue", "Repression" = "red")

    plot_list[[i]] <- ggplot() +
      ggnetwork::geom_edges(
        data = network_plot_data,
        aes(x = x, y = y, xend = xend, yend = yend, color = interaction),
        linewidth = 0.75,
        curvature = 0.1,
        alpha = 0.6
      )

    if (show_expression) {
      plot_list[[i]] <- plot_list[[i]] +
        ggnetwork::geom_nodes(
          data = network_plot_data,
          aes(
            x = x,
            y = y,
            shape = type,
            size = expression,
            alpha = expression
          ),
          color = "black"
        )
    } else {
      plot_list[[i]] <- plot_list[[i]] +
        ggnetwork::geom_nodes(
          data = network_plot_data,
          aes(x = x, y = y, shape = type),
          color = "darkgray",
          size = node_size,
          alpha = 0.8
        ) +
        ggnetwork::geom_nodes(
          data = network_plot_data[network_plot_data$type == "regulator", ],
          aes(x = x, y = y, shape = type),
          color = "#894276",
          size = node_size,
          alpha = 0.8
        )
    }

    plot_list[[i]] <- plot_list[[i]] +
      scale_color_manual(values = cols) +
      ggnetwork::theme_blank() +
      ggtitle(names(network)[i])

    if (declutter) {
      keep <- union(edges_to_keep$regulator, edges_to_keep$target)
      plot_list[[i]] <- plot_list[[i]] +
        ggnetwork::geom_nodelabel_repel(
          data = network_plot_data[network_plot_data$name %in% keep, ],
          aes(x = x, y = y, label = name),
          size = label_size,
          color = "#4994C4"
        )
    } else {
      plot_list[[i]] <- plot_list[[i]] +
        ggnetwork::geom_nodelabel_repel(
          data = network_plot_data,
          aes(x = x, y = y, label = name),
          size = label_size,
          color = "#4994C4"
        )
    }

    plot_list[[i]] <- plot_list[[i]] +
      theme(
        legend.key.size = unit(legend_size / 8, "lines"),
        legend.key.width = unit(legend_size / 8, "lines"),
        legend.title = element_text(size = legend_size),
        legend.text = element_text(size = legend_size),
        plot.title = element_text(size = title_size)
      )

    common_legend <- get_legend(plot_list[[i]])

    plot_list[[i]] <- plot_list[[i]] + theme(legend.position = "none")
  }

  plot_list[sapply(plot_list, is.null)] <- NULL

  plot_list$legend <- common_legend
  do.call(gridExtra::grid.arrange, plot_list)
}


get_legend <- function(plot_list) {
  tmp <- ggplot_gtable(ggplot_build(plot_list))
  leg <- which(sapply(tmp$grobs, function(x) x$name) == "guide-box")
  legend <- tmp$grobs[[leg]]
  return(legend)
}


#' plots results of findDynGenes
#'
#' @md
#' @inheritParams hm_dyn_state
#' @param geneAnn geneAnn
#' @param dynRes dynRes
#'
#' @return A ComplexHeatmap heatmap object.
#'
#' @export
hm_dyn_clust <- function(
  matrix,
  dynRes,
  geneAnn,
  row_cols,
  limits = c(0, 10),
  toScale = FALSE,
  fontsize_row = 4
) {
  check_r(
    c("ComplexHeatmap", "RColorBrewer"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  dynRes <- normalize_state_data(dynRes)
  geneAnn <- normalize_state_data(geneAnn)
  meta_data <- dynRes$cells
  t1 <- meta_data$pseudotime
  names(t1) <- as.vector(meta_data$cell_name)
  grps <- as.vector(meta_data$group)
  names(grps) <- as.vector(meta_data$cell_name)

  ord1 <- sort(t1)

  matrix <- matrix[, names(ord1)]
  grps <- grps[names(ord1)]

  genes <- rownames(geneAnn)

  missingGenes <- setdiff(genes, rownames(matrix))
  if (length(missingGenes) > 0) {
    cat("Missing genes: ", paste0(missingGenes, collapse = ","), "\n")
    genes <- intersect(genes, rownames(matrix))
  }

  value <- matrix[genes, ]
  if (toScale) {
    if (class(value)[1] != "matrix") {
      value <- t(scale(Matrix::t(value)))
    } else {
      value <- t(scale(t(value)))
    }
  }
  value[value < limits[1]] <- limits[1]
  value[value > limits[2]] <- limits[2]
  groupNames <- unique(grps)
  cells <- names(grps)

  xcol <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(
    n = 11,
    name = "Paired"
  )))(length(groupNames))
  names(xcol) <- groupNames
  names(row_cols) <- unique(as.vector(geneAnn$state))
  anno_colors <- list(group = xcol, state = row_cols)
  xx <- data.frame(group = as.factor(grps))
  rownames(xx) <- cells

  geneX <- as.data.frame(geneAnn[, "state"])
  rownames(geneX) <- rownames(geneAnn)
  colnames(geneX) <- "state"

  val_col <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(
    n = 11,
    name = "Spectral"
  )))(25)

  square_heatmap_cells(ComplexHeatmap::pheatmap(
    value,
    name = if (toScale) "z-score" else "Expression",
    cluster_cols = FALSE,
    cluster_rows = FALSE,
    color = val_col,
    show_colnames = FALSE,
    annotation_row = geneX,
    annotation_col = xx,
    annotation_names_col = FALSE,
    annotation_names_row = FALSE,
    annotation_colors = anno_colors,
    fontsize_row = fontsize_row
  ))
}

#' plots results of findDynGenes
#'
#' @md
#' @param matrix expression matrix
#' @param dynRes result of running findDynGenes
#' @param cluster cluster
#' @param topX topX
#' @param cRow cRow
#' @param cCol cCol
#' @param limits limits
#' @param toScale toScale
#' @param fontsize_row fontsize_row
#' @param geneAnn geneAnn
#' @param anno_colors anno_colors
#' @param show_rownames show_rownames
#' @param filename filename
#' @param width width
#' @param height height
#'
#' @return A ComplexHeatmap heatmap object.
#'
#' @export
hm_dyn <- function(
  matrix,
  dynRes,
  cluster = "cluster",
  topX = 25,
  cRow = FALSE,
  cCol = FALSE,
  limits = c(0, 10),
  toScale = FALSE,
  fontsize_row = 4,
  geneAnn = FALSE,
  anno_colors = NULL,
  show_rownames = TRUE,
  filename = NA,
  width = NA,
  height = NA
) {
  check_r(
    c("ComplexHeatmap", "RColorBrewer", "viridis"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  dynRes <- normalize_state_data(dynRes)
  geneAnn <- normalize_state_data(geneAnn)
  anno_colors <- normalize_state_data(anno_colors)
  colors <- NULL
  if (!is.null(anno_colors)) {
    colors <- anno_colors
  }

  meta_data <- dynRes$meta_data
  t1 <- meta_data$pseudotime
  names(t1) <- as.vector(meta_data$cells)
  grps <- as.vector(meta_data[, cluster])
  names(grps) <- as.vector(meta_data$cells)

  ord1 <- sort(t1)

  matrix <- matrix[, names(ord1)]
  grps <- grps[names(ord1)]

  genes <- dynRes$genes[1:topX]

  missingGenes <- setdiff(genes, rownames(matrix))
  if (length(missingGenes) > 0) {
    cat("Missing genes: ", paste0(missingGenes, collapse = ","), "\n")
    genes <- intersect(genes, rownames(matrix))
  }

  peakTime <- apply(matrix[genes, ], 1, which.max)
  genes_ordered <- names(sort(peakTime))

  value <- matrix[genes_ordered, ]
  if (toScale) {
    if (class(value)[1] != "matrix") {
      value <- t(scale(Matrix::t(value)))
    } else {
      value <- t(scale(t(value)))
    }
  }
  value[value < limits[1]] <- limits[1]
  value[value > limits[2]] <- limits[2]
  groupNames <- unique(grps)
  cells <- names(grps)

  xcol <- grDevices::colorRampPalette(
    rev(RColorBrewer::brewer.pal(n = 11, name = "Paired"))
  )(length(groupNames))
  names(xcol) <- groupNames
  anno_colors <- list(
    group = xcol,
    pseudotime = viridis::magma(length(ord1) / 2, direction = -1)
  )
  xx <- data.frame(group = as.factor(grps), pseudotime = ord1)

  if (!is.null(meta_data$state)) {
    states <- as.vector(meta_data$state)
    names(states) <- as.vector(meta_data$cells)
    states <- states[names(ord1)]
    xx <- cbind(xx, data.frame(state = states))
  }

  rownames(xx) <- cells
  val_col <- grDevices::colorRampPalette(
    rev(RColorBrewer::brewer.pal(n = 11, name = "Spectral"))
  )(25)
  ht <- square_heatmap_cells(ComplexHeatmap::pheatmap(
    value,
    name = if (toScale) "z-score" else "Expression",
    cluster_rows = cRow,
    cluster_cols = cCol,
    color = val_col,
    show_colnames = FALSE,
    show_rownames = show_rownames,
    annotation_row = if (is.data.frame(geneAnn)) geneAnn else NA,
    annotation_names_row = is.data.frame(geneAnn),
    annotation_col = xx,
    annotation_names_col = FALSE,
    annotation_colors = colors %ss% anno_colors,
    fontsize_row = fontsize_row,
    border_color = if (is.data.frame(geneAnn)) "grey60" else NA
  ))
  if (!is.na(filename)) {
    device <- switch(
      tolower(sub("^.*[.]", "", filename)),
      pdf = grDevices::pdf,
      png = grDevices::png,
      jpeg = grDevices::jpeg,
      jpg = grDevices::jpeg,
      tiff = grDevices::tiff,
      tif = grDevices::tiff,
      bmp = grDevices::bmp,
      log_message(
        "hm_dyn: filename must end in pdf, png, jpeg, tiff, or bmp",
        message_type = "error"
      )
    )
    device_args <- list(
      filename,
      width = if (is.na(width)) 7 else width,
      height = if (is.na(height)) 7 else height
    )
    if (!identical(device, grDevices::pdf)) {
      device_args$units <- "in"
      device_args$res <- 300
    }
    do.call(device, device_args)
    on.exit(grDevices::dev.off(), add = TRUE)
    ComplexHeatmap::draw(ht)
  }
  ht
}


#' heatmap
#'
#' @md
#' @param matrix expression matrix
#' @param state_result result of running findDynGenes
#' @param row_cols row_cols
#' @param limits limits
#' @param toScale toScale
#' @param fontsize_row fontsize_row
#' '
#' @return A ComplexHeatmap heatmap object.
#'
#' @export
hm_dyn_state <- function(
  matrix,
  state_result,
  row_cols,
  limits = c(0, 10),
  toScale = FALSE,
  fontsize_row = 4
) {
  check_r(
    c("ComplexHeatmap", "RColorBrewer"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  state_result <- normalize_state_data(state_result)
  meta_data <- state_result$cells
  t1 <- meta_data$pseudotime
  names(t1) <- as.vector(meta_data$cell_name)
  grps <- as.vector(meta_data$state)
  names(grps) <- as.vector(meta_data$cell_name)
  ord1 <- sort(t1)
  matrix <- matrix[, names(ord1)]
  grps <- grps[names(ord1)]

  geneTab <- state_result$genes
  genes <- rownames(geneTab)

  missingGenes <- setdiff(genes, rownames(matrix))
  if (length(missingGenes) > 0) {
    cat("Missing genes: ", paste0(missingGenes, collapse = ","), "\n")
    genes <- intersect(genes, rownames(matrix))
  }

  genes_ordered <- rownames(geneTab)[order(geneTab$peakTime)]
  value <- matrix[genes_ordered, ]

  if (toScale) {
    if (class(value)[1] != "matrix") {
      value <- t(scale(Matrix::t(value)))
    } else {
      value <- t(scale(t(value)))
    }
  }
  value[value < limits[1]] <- limits[1]
  value[value > limits[2]] <- limits[2]
  groupNames <- unique(grps)
  cells <- names(grps)

  xcol <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(
    n = 11,
    name = "Paired"
  )))(length(groupNames))
  names(xcol) <- groupNames

  names(row_cols) <- unique(as.vector(geneTab$state))
  anno_colors <- list(group = xcol, state = row_cols)
  xx <- data.frame(group = as.factor(grps))
  rownames(xx) <- cells

  geneX <- as.data.frame(geneTab[, "state"])
  rownames(geneX) <- rownames(geneTab)
  colnames(geneX) <- "state"

  val_col <- grDevices::colorRampPalette(rev(RColorBrewer::brewer.pal(
    n = 11,
    name = "Spectral"
  )))(25)

  n_states <- length(unique(meta_data$state))

  c_gaps <- rep(0, n_states - 1)
  state_tally <- table(meta_data$state)
  c_gaps[1] <- state_tally[1]
  for (i in seq(2, length(state_tally) - 1)) {
    c_gaps[i] <- c_gaps[i - 1] + state_tally[i]
  }

  g_gaps <- length(unique(meta_data$state))
  state_tally <- table(geneTab$state)
  g_gaps[1] <- state_tally[1]
  for (i in seq(2, length(state_tally) - 1)) {
    g_gaps[i] <- g_gaps[i - 1] + state_tally[i]
  }

  square_heatmap_cells(ComplexHeatmap::pheatmap(
    value,
    name = if (toScale) "z-score" else "Expression",
    cluster_cols = FALSE,
    cluster_rows = FALSE,
    color = val_col,
    show_colnames = FALSE,
    annotation_row = geneX,
    annotation_col = xx,
    annotation_names_col = FALSE,
    annotation_names_row = FALSE,
    annotation_colors = anno_colors,
    fontsize_row = fontsize_row,
    gaps_row = g_gaps
  ))
}
