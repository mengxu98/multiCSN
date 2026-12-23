#' @include set_class.R
#' @include set_generics.R

#' @title Plot static networks
#'
#' @md
#' @param network_table The weight data table of network.
#' @param regulators A character vector of regulators to include.
#' @param targets A character vector of targets to include.
#' @param legend_position The position of legend. Default is `"right"`.
#' @param theme_use Theme function name or choice: `"theme_this"`,
#' `"theme_blank"`, or `"theme_void"`.
#' Default is `"theme_this"`.
#' @param cols Optional named color vector for Interaction (`Activation` and `Repression`).
#' Default is `c("Activation" = "#1F78B4", "Repression" = "#E31A1C")`.
#' @param palette Palette name used by `thisplot::palette_colors()`. Default is `"Chinese"`.
#' @param palcolor Optional named color vector overriding default node colors.
#' @param aspect.ratio Aspect ratio of panel. Default is `1`.
#' @param label.size Label text size. Default is `3.5`.
#' @param label.fg Label foreground text color. Default is `"black"`.
#' @param label.bg Label outline/background color. Default is `"white"`.
#' @param label.bg.r Label outline radius. Default is `0.12`.
#' @param tf_nodes Optional character vector of focal TF nodes. When supplied,
#' these nodes are drawn as diamonds and other nodes as circles.
#' @param node_state Optional node-state mapping. Supply either a named character
#' vector or a data.frame with columns `name` and `state`.
#' @param state_colors Optional named vector of colors for `node_state`.
#' @param node_size Optional named numeric vector of node sizes.
#' @param label_nodes Optional character vector of nodes to label. Default labels all nodes.
#' @param seed Optional integer seed for the force-directed layout.
#' @param edge_alpha Edge alpha. Default is `0.7`.
#'
#' @return A ggplot2 object
#' @export
#'
#' @examples
#' data(example_matrix, package = "inferCSN")
#' network_table <- inferCSN::inferCSN(example_matrix)
#' plot_static_networks(
#'   network_table,
#'   regulators = "g1"
#' )
#' plot_static_networks(
#'   network_table,
#'   targets = "g1"
#' )
#' plot_static_networks(
#'   network_table,
#'   regulators = "g2",
#'   targets = "g3"
#' )
plot_static_networks <- function(
  network_table,
  regulators = NULL,
  targets = NULL,
  legend_position = "right",
  theme_use = c("theme_this", "theme_blank", "theme_void"),
  cols = NULL,
  palette = "Chinese",
  palcolor = NULL,
  aspect.ratio = 1,
  label.size = 3.5,
  label.fg = "black",
  label.bg = "white",
  label.bg.r = 0.12,
  tf_nodes = NULL,
  node_state = NULL,
  state_colors = NULL,
  node_size = NULL,
  label_nodes = NULL,
  seed = NULL,
  edge_alpha = 0.7
) {
  check_r(
    c("ggnetwork", "igraph", "thisplot"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  theme_use <- if (is.character(theme_use)) theme_use[1] else "theme_this"
  network_table <- inferCSN::network_format(
    network_table,
    regulators = regulators,
    targets = targets
  )

  use_tf_shapes <- !is.null(tf_nodes)
  if (is.null(tf_nodes)) {
    tf_nodes <- regulators
  }
  tf_nodes <- intersect(as.character(tf_nodes), network_table$regulator)
  tf_nodes <- unique(c(tf_nodes, setdiff(regulators, tf_nodes)))

  state_map <- NULL
  if (!is.null(node_state)) {
    if (is.data.frame(node_state)) {
      if (!all(c("name", "state") %in% names(node_state))) {
        log_message(
          "{.arg node_state} data.frame must contain {.arg name} and {.arg state} columns",
          message_type = "error"
        )
      }
      state_map <- stats::setNames(
        as.character(node_state$state),
        as.character(node_state$name)
      )
    } else if (is.character(node_state) && !is.null(names(node_state))) {
      state_map <- node_state
    } else {
      log_message(
        "{.arg node_state} must be a named character vector or a data.frame with {.arg name} and {.arg state} columns",
        message_type = "error"
      )
    }
  }

  if (!is.null(node_size) && is.null(names(node_size))) {
    log_message(
      "{.arg node_size} must be a named numeric vector",
      message_type = "error"
    )
  }

  net <- igraph::graph_from_data_frame(
    network_table[, c("regulator", "target", "weight", "Interaction")],
    directed = FALSE
  )

  if (!is.null(seed)) {
    withr::local_seed(seed)
  }
  layout <- igraph::layout_with_fr(net)
  rownames(layout) <- igraph::V(net)$name
  layout_ordered <- layout[igraph::V(net)$name, ]
  regulator_network <- ggnetwork::ggnetwork(
    net,
    layout = layout_ordered,
    cell.jitter = 0
  )

  regulator_network$is_regulator <- as.character(
    regulator_network$name %in% regulators
  )
  node_network <- regulator_network[
    !duplicated(regulator_network[, c("x", "y", "name")]),
    ,
    drop = FALSE
  ]
  label_names <- if (is.null(label_nodes)) {
    node_network$name
  } else {
    intersect(as.character(label_nodes), node_network$name)
  }
  label_network <- node_network[
    node_network$name %in% label_names,
    ,
    drop = FALSE
  ]

  if (is.null(cols)) {
    cols <- c("Activation" = "#1F78B4", "Repression" = "#E31A1C")
  }

  node_colors <- thisplot::palette_colors(
    c("Regulator", "Target"),
    palette = palette,
    palcolor = palcolor
  )
  reg_col <- node_colors[["Regulator"]]
  tgt_col <- node_colors[["Target"]]

  hybrid <- use_tf_shapes || !is.null(state_map)

  add_static_labels <- function(plot, data, size, fontface) {
    if (isTRUE(thisutils::check_pkg_status("ggrepel"))) {
      geom_text_repel_fn <- thisutils::get_namespace_fun(
        "ggrepel",
        "geom_text_repel"
      )
      plot +
        geom_text_repel_fn(
          data = data,
          aes(x = x, y = y, label = name),
          size = size,
          fontface = fontface,
          color = label.fg,
          bg.color = label.bg,
          bg.r = label.bg.r,
          segment.colour = NA,
          max.overlaps = Inf,
          show.legend = FALSE
        )
    } else {
      plot +
        ggnetwork::geom_nodetext(
          data = data,
          aes(x = x, y = y, label = name),
          size = size,
          fontface = fontface,
          color = label.fg
        )
    }
  }

  g <- ggplot() +
    ggnetwork::geom_edges(
      data = regulator_network,
      aes(
        x = x,
        y = y,
        xend = xend,
        yend = yend,
        linewidth = weight,
        color = Interaction
      ),
      linewidth = 0.65,
      curvature = 0.08,
      alpha = edge_alpha
    )

  if (hybrid) {
    node_rows <- node_network
    node_rows$is_tf <- node_rows$name %in% tf_nodes
    node_rows$node_type <- ifelse(node_rows$is_tf, "Focal TF", "Target")
    node_rows$node_size <- ifelse(node_rows$is_tf, 6.4, 3.0)
    if (!is.null(node_size)) {
      mapped_size <- unname(node_size[node_rows$name])
      use_size <- !is.na(mapped_size)
      node_rows$node_size[use_size] <- mapped_size[use_size]
    }
    if (!is.null(state_map)) {
      node_rows$peak_state <- unname(state_map[node_rows$name])
      state_levels <- if (
        !is.null(state_colors) && !is.null(names(state_colors))
      ) {
        names(state_colors)
      } else {
        unique(stats::na.omit(node_rows$peak_state))
      }
      node_rows$peak_state <- factor(
        node_rows$peak_state,
        levels = state_levels
      )
      if (is.null(state_colors)) {
        state_colors <- thisplot::palette_colors(
          state_levels,
          palette = palette,
          palcolor = palcolor
        )
        if (is.null(names(state_colors))) {
          names(state_colors) <- state_levels
        }
      } else if (is.null(names(state_colors))) {
        names(state_colors) <- state_levels
      }
      group_col <- "Peak state"
      node_rows[[group_col]] <- as.character(node_rows$peak_state)
      group_colors <- state_colors
    } else {
      group_col <- "Node type"
      node_rows[[group_col]] <- node_rows$node_type
      group_colors <- c("Focal TF" = reg_col, "Target" = tgt_col)
    }
    if (!use_tf_shapes) {
      node_rows$node_type <- "Node"
      group_colors <- c("Node" = reg_col)
    }
    node_rows$label_size <- ifelse(
      node_rows$is_tf,
      label.size,
      max(1, label.size - 0.7)
    )
    node_rows$label_face <- ifelse(node_rows$is_tf, "bold", "plain")
    node_rows <- node_rows[order(node_rows$is_tf), , drop = FALSE]
    return(thisplot::plot_network(
      edge = as.data.frame(network_table[, c(
        "regulator",
        "target",
        "weight",
        "Interaction"
      )]),
      node = as.data.frame(node_rows[, c(
        "name",
        group_col,
        "node_type",
        "node_size",
        "label_size",
        "label_face"
      )]),
      from = "regulator",
      to = "target",
      weight = "weight",
      edge_group = "Interaction",
      edge_palcolor = cols,
      node_group = group_col,
      node_palcolor = group_colors,
      node_shape = "node_type",
      node_shape_values = c("Focal TF" = 23, "Target" = 21, "Node" = 21),
      node_size = "node_size",
      layout = "fr",
      seed = seed,
      edge_curvature = 0.08,
      edge_alpha = edge_alpha,
      label = TRUE,
      label_nodes = label_names,
      label.size = label.size,
      label_size = "label_size",
      label_face = "label_face",
      label.fg = label.fg,
      label.bg = label.bg,
      label.bg.r = label.bg.r,
      aspect.ratio = aspect.ratio,
      legend.position = legend_position,
      theme_use = theme_use
    ))
  } else {
    g <- g +
      ggnetwork::geom_nodes(
        data = regulator_network[regulator_network$is_regulator == "FALSE", ],
        aes(x = x, y = y),
        color = "grey50",
        fill = tgt_col,
        shape = 21,
        stroke = 0.35,
        size = 3.5,
        alpha = 0.8
      ) +
      ggnetwork::geom_nodes(
        data = regulator_network[regulator_network$is_regulator == "TRUE", ],
        aes(x = x, y = y),
        color = "black",
        fill = reg_col,
        shape = 21,
        stroke = 0.5,
        size = 6,
        alpha = 0.95
      ) +
      scale_color_manual(values = cols)
    g <- add_static_labels(g, label_network, label.size, "bold")
  }

  if (identical(theme_use, "theme_this")) {
    g <- g +
      thisplot::theme_this(aspect.ratio = aspect.ratio) +
      theme(
        axis.line = element_blank(),
        axis.text = element_blank(),
        axis.ticks = element_blank(),
        axis.title = element_blank(),
        legend.position = legend_position
      )
  } else if (identical(theme_use, "theme_blank")) {
    g <- g +
      thisplot::theme_blank(add_coord = FALSE) +
      theme(aspect.ratio = aspect.ratio, legend.position = legend_position)
  } else {
    g <- g +
      theme_void() +
      theme(aspect.ratio = aspect.ratio, legend.position = legend_position)
  }
  g <- g + theme(panel.border = element_blank())

  return(g)
}

#' @title Plot contrast networks
#'
#' @md
#' @param network_table The weight data table of network.
#' @param degree_value Degree value to filter nodes.
#' Default is `0`.
#' @param weight_value Weight value to filter edges.
#' Default is `0`.
#' @param cols Named vector of colors for edge interactions. Default uses `c("Activation" = "#1F78B4", "Repression" = "#E31A1C")`.
#' @param regulator_color Color of regulator nodes. Default is `"#894276"`.
#' @param target_color Color of target nodes. Default is `"#A3BBDB"`.
#' @param label.size Node label font size. Default is `3.5`.
#' @param base_family Font family for graph theme. Default is `""`.
#' @param legend_position The position of legend.
#' Default is `"bottom"`.
#'
#' @return
#' A ggplot2 object.
#' @export
#'
#' @examples
#' data(example_matrix, package = "inferCSN")
#' network_table <- inferCSN::inferCSN(example_matrix)
#' plot_contrast_networks(network_table[1:50, ])
plot_contrast_networks <- function(
  network_table,
  degree_value = 0,
  weight_value = 0,
  cols = NULL,
  regulator_color = "#894276",
  target_color = "#A3BBDB",
  label.size = 3.5,
  base_family = "",
  legend_position = "bottom"
) {
  check_r(
    c("ggraph", "tidygraph"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  if (is.null(cols)) {
    cols <- c("Activation" = "#1F78B4", "Repression" = "#E31A1C")
  }

  formatted <- inferCSN::network_format(network_table)
  formatted$abs_weight <- abs(as.numeric(formatted$weight))
  graph <- formatted |>
    tidygraph::as_tbl_graph() |>
    dplyr::mutate(
      degree = tidygraph::centrality_degree(mode = "out"),
      is_regulator = name %in% formatted$regulator
    )
  graph <- graph |> dplyr::filter(degree > degree_value)
  graph <- graph |>
    tidygraph::activate(edges) |>
    dplyr::filter(weight > weight_value)

  g <- ggraph::ggraph(graph, layout = "linear", circular = TRUE) +
    ggraph::geom_edge_arc(
      aes(
        edge_colour = Interaction,
        edge_width = abs_weight,
        edge_alpha = abs_weight
      ),
      arrow = arrow(length = unit(2.5, "mm"), type = "closed"),
      end_cap = ggraph::circle(3, "mm")
    ) +
    ggraph::scale_edge_width(range = c(0.4, 1.3)) +
    ggraph::scale_edge_alpha(range = c(0.4, 0.9)) +
    ggraph::scale_edge_colour_manual(values = cols) +
    ggraph::geom_node_point(aes(size = degree, color = is_regulator)) +
    scale_color_manual(
      values = c(`TRUE` = regulator_color, `FALSE` = target_color),
      labels = c(`TRUE` = "Regulator", `FALSE` = "Target"),
      name = "Node type"
    ) +
    ggraph::geom_node_text(
      aes(label = name),
      repel = TRUE,
      size = label.size,
      fontface = "bold"
    ) +
    ggraph::facet_edges(~Interaction) +
    coord_fixed() +
    guides(
      edge_colour = guide_legend(title = "Interaction", order = 1),
      color = guide_legend(title = "Node type", order = 2),
      size = guide_legend(title = "Degree", order = 3),
      edge_width = guide_legend(title = "Edge weight", order = 4),
      edge_alpha = "none"
    ) +
    theme_void(base_family = base_family) +
    theme(
      plot.margin = margin(10, 20, 10, 20),
      strip.text = element_text(
        size = 12,
        face = "bold",
        margin = margin(b = 8)
      ),
      legend.position = legend_position,
      legend.box = "vertical",
      legend.margin = margin(t = 8)
    )

  return(g)
}

#' @title Plot dynamic networks
#'
#' @md
#' @param object Network table (data.frame with regulator, target, weight, celltype) or CSNObject.
#' @param ... Additional parameters to other functions.
#' @rdname plot_dynamic_networks
#' @export
setGeneric(
  name = "plot_dynamic_networks",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plot_dynamic_networks")
  }
)

#' @md
#' @param object CSNObject with dynamic network.
#' @param network Name of the network; default uses `DefaultNetwork(object)`.
#' @param celltypes Character vector of states/cell types; `NULL` for all.
#' @param weight_cutoff Numeric threshold for edge weight filtering.
#' @rdname plot_dynamic_networks
#' @export
setMethod(
  "plot_dynamic_networks",
  signature(object = "Seurat"),
  function(
    object,
    network = NULL,
    celltypes = NULL,
    weight_cutoff = NULL,
    celltypes_order = NULL,
    ntop = 10,
    filter_by_ntop = TRUE,
    ...
  ) {
    check_r(
      c("ggnetwork", "thisplot"),
      install = FALSE,
      strict = TRUE,
      verbose = FALSE
    )
    network <- csn_resolve_network(
      object,
      network = network,
      celltypes = celltypes,
      preferred = "dynamic",
      verbose = TRUE,
      caller = "plot_dynamic_networks"
    )
    nets <- GetNetwork(object, network = network)
    if (is.null(nets) || !is.list(nets)) {
      log_message(
        "No dynamic network found. Ensure object has a network with multiple states",
        message_type = "error"
      )
    }
    if (is.null(celltypes)) {
      celltypes <- names(nets)
    }
    celltypes <- intersect(celltypes, names(nets))
    if (length(celltypes) == 0) {
      log_message(
        "No matching cell types/states in network",
        message_type = "error"
      )
    }
    dyn_list <- lapply(celltypes, function(sid) {
      net <- nets[[sid]]
      df <- export_csn(net, weight_cutoff = weight_cutoff)
      if (is.null(df) || nrow(df) == 0) {
        return(NULL)
      }
      df <- df[, c("regulator", "target", "weight"), drop = FALSE]
      df$celltype <- sid
      df
    })
    dyn_list <- dyn_list[!sapply(dyn_list, is.null)]
    if (length(dyn_list) == 0) {
      log_message("No network edges to plot", message_type = "error")
    }
    dyn_table <- dplyr::bind_rows(dyn_list)
    if (is.null(celltypes_order)) {
      celltypes_order <- celltypes
    }
    plot_dynamic_networks(
      dyn_table,
      celltypes_order = celltypes_order,
      ntop = ntop,
      filter_by_ntop = filter_by_ntop,
      ...
    )
  }
)

#' @rdname plot_dynamic_networks
#' @export
setMethod(
  "plot_dynamic_networks",
  signature(object = "CSNObject"),
  function(object, ...) {
    stop_csnobject_runtime()
  }
)

#' @md
#' @param object Data.frame with columns regulator, target, weight, celltype.
#' @param celltypes_order The order of cell types.
#' @param ntop The number of top regulators to show (labels and edge filtering).
#' When `filter_by_ntop=TRUE`, only edges from top `ntop` regulators are plotted to avoid huge networks.
#' Default is `10`.
#' @param filter_by_ntop Logical. If `TRUE` (default), filter edges to top `ntop` regulators per celltype.
#' @param title The title of figure.
#' Default is `NULL`.
#' @param theme_use Theme function name or choice: `"theme_this"`, `"theme_blank"`, or `"theme_void"`.
#' Default is `"theme_this"`.
#' @param theme_type Legacy theme choice: `"theme_void"`,
#' `"theme_blank"`, or `"theme_facet"`.
#' @param plot_type The type of figure.
#' Could be `"ggplot"`, `"animate"`, or `"ggplotly"`.
#' Default is `"ggplot"`.
#' @param layout The layout of figure.
#' Could be `"anchor"` (temporally aligned coordinates across states),
#' `"fruchtermanreingold"` or `"kamadakawai"`.
#' Default is `"anchor"`.
#' @param align_nodes Logical. If `TRUE` (default), anchor node positions across all states
#' based on the union graph to ensure temporal coherence and avoid jumping nodes.
#' @param cols Optional named color vector for Interaction (`Activation` and `Repression`).
#' Default is `c("Activation" = "#1F78B4", "Repression" = "#E31A1C")`.
#' @param palette Palette name used by `thisplot::palette_colors()`. Default is `"Chinese"`.
#' @param palcolor Optional named color vector overriding default node colors.
#' @param regulator_color Fill color for regulator nodes. Default is `NULL` (resolved via `palette`).
#' @param target_color Fill color for target nodes. Default is `NULL` (resolved via `palette`).
#' @param aspect.ratio Numeric aspect ratio for panels. Default is `1`.
#' @param aspect_ratio Alias for `aspect.ratio`.
#' @param label.size Label text size. Default is `3.5`.
#' @param label.fg Label foreground text color. Default is `"black"`.
#' @param label.bg Label outline/background color. Default is `"white"`.
#' @param label.bg.r Label outline radius. Default is `0.12`.
#' @param nrow The number of rows of figure (for `facet_wrap` when `combine=TRUE`).
#' Default is `2`.
#' @param ncol Integer or `NULL`. Number of columns for `facet_wrap`.
#' @param byrow Logical. If `TRUE`, fill facets by row (`as.table=TRUE` in `facet_wrap`).
#' @param combine Logical. If `TRUE` (default), return a single faceted plot; if `FALSE`, return a named list of plots per celltype.
#' @param figure_save Whether to save the figure file.
#' Default is `FALSE`.
#' @param figure_name The name of figure file.
#' Default is `NULL`.
#' @param figure_width The width of figure.
#' Default is `6`.
#' @param figure_height The height of figure.
#' Default is `6`.
#' @param seed The seed random use to plot network.
#' Default is `1`.
#'
#' @return
#' A dynamic figure object.
#' @rdname plot_dynamic_networks
#' @export
#'
#' @examples
#' data(example_matrix, package = "inferCSN")
#' network <- inferCSN::inferCSN(example_matrix, verbose = FALSE)
#' network$celltype <- rep(
#'   c("cluster5", "cluster3", "cluster2", "cluster1", "cluster6"),
#'   length.out = nrow(network)
#' )
#'
#' celltypes_order <- c(
#'   "cluster5", "cluster3",
#'   "cluster2", "cluster1",
#'   "cluster6"
#' )
#'
#' plot_dynamic_networks(
#'   network,
#'   celltypes_order = celltypes_order
#' )
#'
#' plot_dynamic_networks(
#'   network,
#'   celltypes_order = celltypes_order[1:3]
#' )
#'
#' plot_dynamic_networks(
#'   network,
#'   celltypes_order = celltypes_order,
#'   plot_type = "ggplotly"
#' )
setMethod(
  "plot_dynamic_networks",
  signature(object = "data.frame"),
  function(
    object,
    celltypes_order = NULL,
    ntop = 10,
    filter_by_ntop = TRUE,
    title = NULL,
    theme_use = "theme_this",
    theme_type = NULL,
    plot_type = "ggplot",
    layout = "anchor",
    align_nodes = TRUE,
    cols = NULL,
    palette = "Chinese",
    palcolor = NULL,
    regulator_color = NULL,
    target_color = NULL,
    aspect.ratio = 1,
    aspect_ratio = NULL,
    label.size = 3.5,
    label.fg = "black",
    label.bg = "white",
    label.bg.r = 0.12,
    nrow = 2,
    ncol = NULL,
    byrow = TRUE,
    combine = TRUE,
    figure_save = FALSE,
    figure_name = NULL,
    figure_width = 6,
    figure_height = 6,
    seed = 1
  ) {
    check_r(
      c("ggnetwork", "thisplot"),
      install = FALSE,
      strict = TRUE,
      verbose = FALSE
    )
    network_table <- as.data.frame(object)
    names(network_table)[1:4] <- c("regulator", "target", "weight", "celltype")
    if (is.null(celltypes_order)) {
      celltypes_order <- unique(network_table$celltype)
    }
    network_table$regulator <- as.character(network_table$regulator)
    network_table$target <- as.character(network_table$target)
    celltypes_list <- unique(intersect(celltypes_order, network_table$celltype))

    if (!is.null(aspect_ratio)) {
      aspect.ratio <- aspect_ratio
    }
    if (!is.null(theme_type)) {
      theme_use <- theme_type
    }

    if (filter_by_ntop) {
      network_table <- map_dfr_list(
        celltypes_list,
        .f = function(x) {
          sub <- network_table[which(network_table$celltype == x), ]
          if (nrow(sub) == 0) {
            return(sub)
          }
          top_regs <- sub |>
            dplyr::group_by(regulator) |>
            dplyr::summarise(n = dplyr::n(), .groups = "drop") |>
            dplyr::arrange(dplyr::desc(n)) |>
            utils::head(ntop) |>
            dplyr::pull(regulator)
          sub[sub$regulator %in% top_regs, , drop = FALSE]
        }
      )
    } else {
      network_table <- map_dfr_list(
        celltypes_list,
        .f = function(x) network_table[which(network_table$celltype == x), ]
      )
    }

    nodes <- unique(
      c(network_table$regulator, network_table$target)
    )
    dnodes <- data.frame(id = 1:length(nodes), label = nodes)
    edges <- dplyr::left_join(
      network_table,
      dnodes,
      by = c("regulator" = "label")
    ) |>
      dplyr::rename(from = id) |>
      dplyr::left_join(
        dnodes,
        by = c("target" = "label")
      ) |>
      dplyr::rename(to = id) |>
      dplyr::select(from, to, weight, celltype)
    edges$Interaction <- ifelse(
      edges$weight > 0,
      "Activation",
      "Repression"
    )
    edges$weight <- abs(edges$weight)

    edges <- edges[edges$from != edges$to, , drop = FALSE]
    if (nrow(edges) == 0) {
      log_message(
        "No edges remaining after removing self-loops. Check network_table",
        message_type = "error"
      )
    }

    dedges <- edges |>
      dplyr::group_by(from, to, celltype) |>
      dplyr::summarise(
        weight = mean(weight, na.rm = TRUE),
        Interaction = dplyr::first(Interaction),
        .groups = "drop"
      )
    dnodes$label <- gsub("\\.", "-", dnodes$label)
    check_r("network", install = FALSE, strict = TRUE, verbose = FALSE)
    network_data <- network::network(
      dedges,
      vertex.attr = dnodes,
      matrix.type = "edgelist",
      ignore.eval = FALSE,
      directed = TRUE,
      multiple = TRUE
    )

    withr::local_seed(seed)
    layout <- if (is.character(layout)) layout[1] else "anchor"
    if (!layout %in% c("anchor", "fruchtermanreingold", "kamadakawai")) {
      layout <- "anchor"
    }

    if (identical(layout, "anchor") || isTRUE(align_nodes)) {
      check_r(
        c("igraph", "scales"),
        install = FALSE,
        strict = TRUE,
        verbose = FALSE
      )
      union_g <- igraph::graph_from_data_frame(
        dedges[, c("from", "to", "weight"), drop = FALSE],
        directed = FALSE,
        vertices = data.frame(name = dnodes$id)
      )
      if (identical(layout, "kamadakawai")) {
        layout_mat <- igraph::layout_with_kk(union_g)
      } else {
        layout_mat <- igraph::layout_with_fr(union_g)
      }
      layout_mat[, 1] <- scales::rescale(layout_mat[, 1], to = c(0, 1))
      layout_mat[, 2] <- scales::rescale(layout_mat[, 2], to = c(0, 1))
      rownames(layout_mat) <- as.character(dnodes$id)
      layout_param <- layout_mat
    } else {
      layout_param <- layout
    }

    ggnetwork_data <- ggnetwork::ggnetwork(
      network_data,
      arrow.size = 0.1,
      arrow.gap = 0.015,
      by = "celltype",
      weights = "weight",
      layout = layout_param
    )

    nodes_data <- map_dfr_list(
      celltypes_list,
      .f = function(x) {
        nodes_data_celltype <- network_table[
          which(network_table$celltype == x),
        ] |>
          dplyr::group_by(
            regulator
          ) |>
          dplyr::summarise(
            targets_num = dplyr::n()
          ) |>
          dplyr::arrange(
            dplyr::desc(targets_num)
          ) |>
          as.data.frame()
        nodes_data_celltype$label_genes <- as.character(
          nodes_data_celltype$regulator
        )
        if (nrow(nodes_data_celltype) > ntop) {
          cf <- nodes_data_celltype$targets_num[ntop]
          nodes_data_celltype$label_genes[which(
            nodes_data_celltype$targets_num < cf
          )] <- ""
        } else if (nrow(nodes_data_celltype) == 0) {
          return()
        }
        nodes_data_celltype$celltype <- x

        return(nodes_data_celltype)
      }
    )

    names(nodes_data)[1] <- "label"
    ggnetwork_data <- merge(
      ggnetwork_data,
      nodes_data,
      by = c("label", "celltype"),
      all.x = TRUE
    )
    ggnetwork_data$targets_num[which(is.na(ggnetwork_data$targets_num))] <- 0
    ggnetwork_data$label_genes[which(is.na(ggnetwork_data$label_genes))] <- ""
    ggnetwork_data$celltype <- factor(
      ggnetwork_data$celltype,
      levels = celltypes_order
    )
    ggnetwork_data$is_regulator <- as.character(
      ggnetwork_data$label %in% network_table$regulator
    )

    if (is.null(cols)) {
      cols <- c("Activation" = "#1F78B4", "Repression" = "#E31A1C")
    }

    node_colors <- thisplot::palette_colors(
      c("Regulator", "Target"),
      palette = palette,
      palcolor = palcolor
    )
    reg_col <- if (!is.null(regulator_color)) {
      regulator_color
    } else {
      node_colors[["Regulator"]]
    }
    tgt_col <- if (!is.null(target_color)) {
      target_color
    } else {
      node_colors[["Target"]]
    }

    plot_type <- match.arg(
      plot_type,
      c("ggplot", "animate", "ggplotly")
    )
    p <- ggplot(ggnetwork_data, aes(x, y, xend = xend, yend = yend))
    if (plot_type == "ggplotly") {
      check_r("plotly", install = FALSE, strict = TRUE, verbose = FALSE)
      p <- p +
        ggnetwork::geom_edges(
          aes(color = Interaction),
          linewidth = 0.65,
          arrow = arrow(length = unit(3, "pt"), type = "closed")
        )
    } else {
      p <- p +
        ggnetwork::geom_edges(
          aes(color = Interaction, alpha = weight),
          linewidth = 0.65,
          arrow = arrow(length = unit(3.5, "pt"), type = "closed")
        )
    }

    node_df_fun <- function(is_reg) {
      function(df) {
        sub_df <- df[df$is_regulator == as.character(is_reg), , drop = FALSE]
        sub_df[
          !duplicated(sub_df[, c("celltype", "x", "y", "label")]),
          ,
          drop = FALSE
        ]
      }
    }
    label_df_fun <- function(df) {
      sub_df <- df[nzchar(as.character(df$label_genes)), , drop = FALSE]
      if (nrow(sub_df) == 0) {
        return(sub_df)
      }
      sub_df[
        !duplicated(sub_df[, c("celltype", "x", "y", "label_genes")]),
        ,
        drop = FALSE
      ]
    }

    p <- p +
      ggnetwork::geom_nodes(
        data = node_df_fun(FALSE),
        aes(size = pmax(targets_num, 1)),
        color = "grey55",
        fill = tgt_col,
        shape = 21,
        stroke = 0.35,
        alpha = 0.75
      ) +
      ggnetwork::geom_nodes(
        data = node_df_fun(TRUE),
        aes(size = pmax(targets_num, 3)),
        color = "grey15",
        fill = reg_col,
        shape = 21,
        stroke = 0.5,
        alpha = 0.95
      )

    if (isTRUE(thisutils::check_pkg_status("ggrepel"))) {
      geom_text_repel_fn <- thisutils::get_namespace_fun(
        "ggrepel",
        "geom_text_repel"
      )
      p <- p +
        geom_text_repel_fn(
          data = label_df_fun,
          aes(label = label_genes),
          color = label.fg,
          bg.color = label.bg,
          bg.r = label.bg.r,
          size = label.size,
          fontface = "bold",
          max.overlaps = 50,
          box.padding = 0.35,
          point.padding = 0.25
        )
    } else {
      p <- p +
        ggnetwork::geom_nodetext(
          data = label_df_fun,
          aes(label = label_genes),
          color = label.fg,
          size = label.size,
          fontface = "bold"
        )
    }

    p <- p +
      scale_size_continuous(range = c(2.5, 6.5), guide = "none") +
      scale_color_manual(values = cols)

    if (!is.null(title)) {
      p <- p + ggtitle(title)
    }

    theme_use <- if (is.character(theme_use)) theme_use[1] else "theme_this"
    if (identical(theme_use, "theme_facet")) {
      p <- p + ggnetwork::theme_facet()
    } else if (!is.null(theme_type) && identical(theme_use, "theme_blank")) {
      p <- p + ggnetwork::theme_blank()
    } else if (identical(theme_use, "theme_this")) {
      p <- p +
        thisplot::theme_this(aspect.ratio = aspect.ratio) +
        theme(
          axis.line = element_blank(),
          axis.text = element_blank(),
          axis.ticks = element_blank(),
          axis.title = element_blank(),
          legend.position = "bottom"
        )
    } else if (identical(theme_use, "theme_blank")) {
      p <- p +
        thisplot::theme_blank(add_coord = FALSE) +
        theme(aspect.ratio = aspect.ratio, legend.position = "bottom")
    } else {
      p <- p +
        theme_void() +
        theme(aspect.ratio = aspect.ratio, legend.position = "bottom")
    }
    p <- p + theme(panel.border = element_blank())

    if (plot_type == "ggplot") {
      if (combine) {
        p <- p +
          facet_wrap(~celltype, nrow = nrow, ncol = ncol, as.table = byrow)
        if (figure_save) {
          if (is.null(figure_name)) {
            figure_name <- "networks.pdf"
          }
          ggsave(
            figure_name,
            p,
            width = figure_width,
            height = figure_height
          )
        }
      } else {
        plot_list <- lapply(celltypes_list, function(ct) {
          p_sub <- p %+% ggnetwork_data[ggnetwork_data$celltype == ct, ]
          p_sub + ggtitle(ct)
        })
        names(plot_list) <- celltypes_list
        return(plot_list)
      }
    }

    if (plot_type == "animate") {
      check_r("gganimate", install = FALSE, strict = TRUE, verbose = FALSE)
      p <- p + gganimate::transition_states(states = celltype)
      p <- gganimate::animate(
        p,
        render = gganimate::gifski_renderer()
      )
      if (figure_save) {
        if (is.null(figure_name)) {
          figure_name <- "networks.gif"
        }
        gganimate::anim_save(figure_name, animation = p)
      }
    }

    if (plot_type == "ggplotly") {
      p$theme$aspect.ratio <- NULL
      if (combine) {
        p <- p +
          facet_wrap(~celltype, nrow = nrow, ncol = ncol, as.table = byrow)
        p <- plotly::ggplotly(p)
      } else {
        plot_list <- lapply(celltypes_list, function(ct) {
          p_sub <- p %+% ggnetwork_data[ggnetwork_data$celltype == ct, ]
          plotly::ggplotly(p_sub + ggtitle(ct))
        })
        names(plot_list) <- celltypes_list
        return(plot_list)
      }
    }

    return(p)
  }
)

#' Plot a circular state-sectored signed regulatory network
#'
#' Arranges transcription factors and target genes around a circle partitioned
#' by cell state, connecting regulators to targets with quadratic Bezier chords
#' colored by interaction sign and weighted by edge magnitude.
#'
#' @md
#' @param edges Data frame or `data.table` with columns `regulator`,
#'   `target`, and `weight` (plus optional `direction`; when
#'   omitted, `sign(weight)` is used).
#' @param nodes Optional data frame with columns `name` and `state`
#'   (plus optional `kind`, `is_tf`, and `size`). When omitted,
#'   nodes are inferred from `edges` and placed in a single sector.
#' @param state_order Optional character vector specifying the clockwise order
#'   of state sectors.
#' @param tf_nodes Optional character vector of focal transcription factors
#'   drawn as diamonds (overrides `nodes$is_tf` / `nodes$kind`).
#' @param state_colors Optional named vector of colors for states.
#' @param sign_colors Named length-2 color vector for `"Positive"` and
#'   `"Negative"` interactions.
#' @param gap_angle Angular gap (radians) between adjacent state sectors.
#' @param start_angle Starting angle (radians) of the first sector.
#' @param tension Quadratic Bezier pull toward the origin (`0` = straight
#'   chord, `1` = through origin).
#' @param label_size Text size for target gene labels.
#' @param tf_label_size Text size for TF labels (defaults to
#'   `label_size * 1.1`).
#' @param point_size Point size for target nodes.
#' @param tf_point_size Point size for TF diamond nodes.
#' @param arc_width Line width of outer state sector arcs.
#' @param linewidth_range Length-2 numeric range for chord line widths.
#' @param alpha_range Length-2 numeric range for chord alpha transparency.
#' @param legend_position Legend position passed to `ggplot2::theme()`.
#' @param base_size Base text size in points.
#' @param base_family Font family.
#'
#' @return A `ggplot2` object.
#' @export
plot_circular_network <- function(
  edges,
  nodes = NULL,
  state_order = NULL,
  tf_nodes = NULL,
  state_colors = NULL,
  sign_colors = c(Positive = "#C85A53", Negative = "#3B75A9"),
  gap_angle = 0.22,
  start_angle = pi * 0.72,
  tension = 0.56,
  label_size = 1.85,
  tf_label_size = NULL,
  point_size = 1.65,
  tf_point_size = 2.40,
  arc_width = 1.8,
  linewidth_range = c(0.16, 0.72),
  alpha_range = c(0.16, 0.58),
  legend_position = "bottom",
  base_size = 6.8,
  base_family = "sans"
) {
  ed <- as.data.frame(edges, stringsAsFactors = FALSE)
  if (!all(c("regulator", "target", "weight") %in% names(ed))) {
    log_message(
      "{.arg edges} must contain {.arg regulator}, {.arg target}, and {.arg weight} columns",
      message_type = "error"
    )
  }
  ed$weight <- as.numeric(ed$weight)
  ed <- ed[is.finite(ed$weight) & ed$weight != 0, , drop = FALSE]
  if (nrow(ed) == 0L) {
    log_message(
      "{.arg edges} has no finite non-zero interactions to plot",
      message_type = "error"
    )
  }
  if (!"direction" %in% names(ed)) {
    ed$direction <- sign(ed$weight)
  }

  if (is.null(nodes)) {
    all_names <- unique(c(as.character(ed$regulator), as.character(ed$target)))
    nodes_df <- data.frame(
      name = all_names,
      state = "All",
      is_tf = if (!is.null(tf_nodes)) {
        all_names %in% tf_nodes
      } else {
        all_names %in% unique(as.character(ed$regulator))
      },
      size = 1,
      stringsAsFactors = FALSE
    )
  } else {
    nodes_df <- as.data.frame(nodes, stringsAsFactors = FALSE)
    if (!"name" %in% names(nodes_df)) {
      log_message(
        "{.arg nodes} must contain a {.arg name} column",
        message_type = "error"
      )
    }
    if (!"state" %in% names(nodes_df)) {
      nodes_df$state <- "All"
    }
    if (!is.null(tf_nodes)) {
      nodes_df$is_tf <- nodes_df$name %in% tf_nodes
    } else if (!"is_tf" %in% names(nodes_df)) {
      if ("kind" %in% names(nodes_df)) {
        nodes_df$is_tf <- grepl(
          "TF",
          as.character(nodes_df$kind),
          ignore.case = TRUE
        )
      } else {
        nodes_df$is_tf <- nodes_df$name %in% unique(as.character(ed$regulator))
      }
    }
    nodes_df$is_tf <- !is.na(nodes_df$is_tf) & as.logical(nodes_df$is_tf)
    if (!"size" %in% names(nodes_df)) {
      nodes_df$size <- 1
    }
  }

  if (is.null(state_order)) {
    state_order <- if (is.factor(nodes_df$state)) {
      levels(nodes_df$state)
    } else {
      unique(as.character(nodes_df$state))
    }
  }
  state_order <- state_order[state_order %in% as.character(nodes_df$state)]
  nodes_df <- nodes_df[
    as.character(nodes_df$state) %in% state_order,
    ,
    drop = FALSE
  ]
  if (nrow(nodes_df) == 0L) {
    log_message("No nodes match {.arg state_order}", message_type = "error")
  }
  nodes_df$state <- factor(as.character(nodes_df$state), levels = state_order)
  ord <- order(
    nodes_df$state,
    -as.integer(nodes_df$is_tf),
    -as.numeric(nodes_df$size),
    as.character(nodes_df$name)
  )
  nodes_df <- nodes_df[ord, , drop = FALSE]

  n_states <- length(state_order)
  gap_use <- if (n_states > 1L) gap_angle else 0
  avail_ang <- 2 * pi - n_states * gap_use
  cur <- start_angle
  sector_arcs <- vector("list", n_states)
  node_angles <- numeric(nrow(nodes_df))
  for (k in seq_len(n_states)) {
    st <- state_order[k]
    idx <- which(as.character(nodes_df$state) == st)
    n_k <- length(idx)
    span <- avail_ang * (n_k / nrow(nodes_df))
    angs <- if (n_k == 1L) {
      cur - span / 2
    } else {
      seq(cur - span * 0.04, cur - span * 0.96, length.out = n_k)
    }
    node_angles[idx] <- angs
    arc_seq <- seq(cur, cur - span, length.out = 60L)
    sector_arcs[[k]] <- data.frame(
      state = factor(st, levels = state_order),
      x = 1.07 * cos(arc_seq),
      y = 1.07 * sin(arc_seq),
      mid_ang = cur - span / 2,
      stringsAsFactors = FALSE
    )
    cur <- cur - span - gap_use
  }

  nodes_df$ang <- node_angles
  nodes_df$x <- cos(node_angles)
  nodes_df$y <- sin(node_angles)
  nodes_df$deg <- (node_angles * 180 / pi) %% 360
  nodes_df$on_left <- nodes_df$deg > 90 & nodes_df$deg < 270
  nodes_df$text_ang <- ifelse(
    nodes_df$on_left,
    nodes_df$deg + 180,
    nodes_df$deg
  )
  nodes_df$hjust_v <- ifelse(nodes_df$on_left, 1, 0)
  nodes_df$lx <- 1.15 * cos(node_angles)
  nodes_df$ly <- 1.15 * sin(node_angles)
  arcs_df <- do.call(rbind, sector_arcs)

  reg_idx <- match(as.character(ed$regulator), as.character(nodes_df$name))
  tgt_idx <- match(as.character(ed$target), as.character(nodes_df$name))
  keep_ed <- !is.na(reg_idx) & !is.na(tgt_idx)
  ed_plot <- ed[keep_ed, , drop = FALSE]
  if (nrow(ed_plot) == 0L) {
    log_message(
      "No edges match node names in {.arg nodes}",
      message_type = "error"
    )
  }
  ed_plot$x0 <- nodes_df$x[reg_idx[keep_ed]]
  ed_plot$y0 <- nodes_df$y[reg_idx[keep_ed]]
  ed_plot$x1 <- nodes_df$x[tgt_idx[keep_ed]]
  ed_plot$y1 <- nodes_df$y[tgt_idx[keep_ed]]
  ed_plot$edge_id <- seq_len(nrow(ed_plot))
  ed_plot$sign_lbl <- factor(
    ifelse(ed_plot$direction > 0, "Positive", "Negative"),
    levels = c("Positive", "Negative")
  )
  ed_plot$abs_w <- abs(ed_plot$weight)

  t_seq <- seq(0, 1, length.out = 28L)
  chords_df <- do.call(
    rbind,
    lapply(seq_len(nrow(ed_plot)), function(i) {
      cx <- (1 - tension) * (ed_plot$x0[i] + ed_plot$x1[i]) / 2
      cy <- (1 - tension) * (ed_plot$y0[i] + ed_plot$y1[i]) / 2
      bx <- (1 - t_seq)^2 *
        ed_plot$x0[i] +
        2 * (1 - t_seq) * t_seq * cx +
        t_seq^2 * ed_plot$x1[i]
      by <- (1 - t_seq)^2 *
        ed_plot$y0[i] +
        2 * (1 - t_seq) * t_seq * cy +
        t_seq^2 * ed_plot$y1[i]
      data.frame(
        edge_id = ed_plot$edge_id[i],
        x = bx,
        y = by,
        sign_lbl = ed_plot$sign_lbl[i],
        abs_w = ed_plot$abs_w[i],
        stringsAsFactors = FALSE
      )
    })
  )

  if (is.null(state_colors)) {
    default_pal <- c(
      "#3569A8",
      "#55A07B",
      "#7966A8",
      "#DE9036",
      "#C34B34",
      "#00887E"
    )
    state_colors <- stats::setNames(
      rep(default_pal, length.out = n_states),
      state_order
    )
  }
  if (is.null(tf_label_size)) {
    tf_label_size <- label_size * 1.11
  }

  nodes_tgt <- nodes_df[!nodes_df$is_tf, , drop = FALSE]
  nodes_tf <- nodes_df[nodes_df$is_tf, , drop = FALSE]

  ggplot2::ggplot() +
    ggplot2::geom_path(
      data = chords_df,
      ggplot2::aes(
        x = x,
        y = y,
        group = edge_id,
        colour = sign_lbl,
        linewidth = abs_w,
        alpha = abs_w
      )
    ) +
    ggplot2::geom_path(
      data = arcs_df,
      ggplot2::aes(x = x, y = y, group = state, colour = state),
      linewidth = arc_width,
      lineend = "round",
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = nodes_tgt,
      ggplot2::aes(x = x, y = y, fill = state),
      shape = 21,
      size = point_size,
      colour = "white",
      stroke = 0.28,
      show.legend = FALSE
    ) +
    ggplot2::geom_point(
      data = nodes_tf,
      ggplot2::aes(x = x, y = y, fill = state),
      shape = 23,
      size = tf_point_size,
      colour = "#1E2732",
      stroke = 0.38,
      show.legend = FALSE
    ) +
    ggplot2::geom_text(
      data = nodes_tgt,
      ggplot2::aes(
        x = lx,
        y = ly,
        label = name,
        angle = text_ang,
        hjust = hjust_v
      ),
      size = label_size,
      fontface = "italic",
      colour = "#3C4654",
      family = base_family
    ) +
    ggplot2::geom_text(
      data = nodes_tf,
      ggplot2::aes(
        x = lx,
        y = ly,
        label = name,
        angle = text_ang,
        hjust = hjust_v
      ),
      size = tf_label_size,
      fontface = "italic",
      colour = "#142334",
      family = base_family
    ) +
    ggplot2::scale_colour_manual(
      values = c(state_colors, sign_colors),
      breaks = names(sign_colors),
      name = "Sign"
    ) +
    ggplot2::scale_fill_manual(values = state_colors, guide = "none") +
    ggplot2::scale_linewidth_continuous(
      range = linewidth_range,
      guide = "none"
    ) +
    ggplot2::scale_alpha_continuous(range = alpha_range, guide = "none") +
    ggplot2::coord_equal(
      xlim = c(-1.60, 1.60),
      ylim = c(-1.54, 1.56),
      clip = "off"
    ) +
    ggplot2::theme_void(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      legend.position = legend_position,
      legend.direction = "horizontal",
      legend.title = ggplot2::element_text(
        size = base_size * 0.88,
        face = "plain"
      ),
      legend.text = ggplot2::element_text(size = base_size * 0.86),
      legend.key.width = grid::unit(3.2, "mm"),
      legend.margin = ggplot2::margin(-7, 0, -1, 0),
      plot.margin = ggplot2::margin(1, 2, 1, 2)
    )
}
