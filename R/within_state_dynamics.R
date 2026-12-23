#' Build a natural cubic spline design for within-state dynamics
#'
#' Constructs interior knots, a well-supported reporting interval, a natural
#' cubic spline basis evaluated across cells, and an evaluation grid matrix
#' suitable for [fit_within_state_dynamics()].
#'
#' @md
#' @param pseudotime Numeric vector of cell pseudotime values within a single
#'   state.
#' @param rule Interval selection rule for reporting dynamic curves:
#'   `"density"` selects contiguous histogram bins around the median with
#'   at least `minimum` cells; `"quantile"` uses the 10th to 90th
#'   percentiles.
#' @param width Bin width used when `rule = "density"`. Defaults to
#'   `5` for 0--100 scaled pseudotime and `diff(range_limits) / 20`
#'   for other scales (e.g., `[0, 1]`).
#' @param minimum Minimum number of cells per bin when `rule = "density"`.
#' @param points Number of equally spaced evaluation points across the
#'   reporting interval.
#' @param knots Optional numeric vector of interior spline knots. Defaults to
#'   the 25th, 50th, and 75th percentiles of `pseudotime`.
#' @param range_limits Optional length-2 numeric vector defining bin boundaries
#'   for `rule = "density"`. Defaults to `c(0, 100)` when
#'   `pseudotime` lies inside `[0, 100]`, or `range(pseudotime)`
#'   otherwise.
#'
#' @return A list containing `design` (metadata list), `basis`
#'   (numeric matrix of spline basis values per cell), `grid` (numeric
#'   evaluation grid), and `grid_basis` (intercept-augmented basis matrix
#'   evaluated on `grid`).
#' @export
build_spline_design <- function(
  pseudotime,
  rule = c("density", "quantile"),
  width = NULL,
  minimum = 300L,
  points = 51L,
  knots = NULL,
  range_limits = NULL
) {
  rule <- match.arg(rule)
  time <- as.numeric(pseudotime)
  if (!length(time) || any(!is.finite(time))) {
    log_message(
      "{.arg pseudotime} must be a non-empty finite numeric vector",
      message_type = "error"
    )
  }
  points <- as.integer(points)
  if (is.na(points) || points < 2L) {
    log_message("{.arg points} must be an integer >= 2", message_type = "error")
  }
  if (is.null(knots)) {
    knots <- unname(stats::quantile(time, c(0.25, 0.5, 0.75)))
  }
  if (identical(rule, "quantile")) {
    limits <- unname(stats::quantile(time, c(0.1, 0.9)))
    note <- "10th to 90th percentile"
  } else {
    is_pct_scale <- min(time) >= 0 && max(time) <= 100 && max(time) > 1
    if (is.null(range_limits)) {
      range_limits <- if (is_pct_scale) c(0, 100) else range(time)
    }
    if (is.null(width)) {
      width <- if (is_pct_scale) {
        5
      } else {
        max(diff(range_limits) / 20, .Machine$double.eps)
      }
    }
    breaks <- seq(range_limits[1L], range_limits[2L], by = width)
    if (length(breaks) < 2L || utils::tail(breaks, 1L) < range_limits[2L]) {
      breaks <- unique(c(breaks, range_limits[2L]))
    }
    bins <- length(breaks) - 1L
    locate <- function(values) {
      pmin.int(
        pmax.int(findInterval(values, breaks, rightmost.closed = TRUE), 1L),
        bins
      )
    }
    counts <- tabulate(locate(time), nbins = bins)
    centre <- locate(stats::median(time))
    left <- centre
    while (left > 1L && counts[left - 1L] >= minimum) {
      left <- left - 1L
    }
    right <- centre
    while (right < bins && counts[right + 1L] >= minimum) {
      right <- right + 1L
    }
    limits <- c(breaks[left], breaks[right + 1L])
    note <- paste0(
      "contiguous ",
      signif(width, 4),
      "-unit bins with at least ",
      minimum,
      " nuclei around the median"
    )
  }

  design <- list(
    nuclei = length(time),
    boundary_left = min(time),
    knot1 = if (length(knots) >= 1L) knots[1L] else NA_real_,
    knot2 = if (length(knots) >= 2L) knots[2L] else NA_real_,
    knot3 = if (length(knots) >= 3L) knots[3L] else NA_real_,
    boundary_right = max(time),
    reported_from = limits[1L],
    reported_to = limits[2L],
    range_rule = note
  )
  basis_obj <- splines::ns(
    time,
    knots = knots,
    Boundary.knots = c(design$boundary_left, design$boundary_right)
  )
  grid <- seq(
    design$reported_from,
    design$reported_to,
    length.out = as.integer(points)
  )
  grid_basis <- as.matrix(cbind(1, stats::predict(basis_obj, grid)))
  list(
    design = design,
    basis = as.matrix(basis_obj),
    grid = grid,
    grid_basis = grid_basis
  )
}

#' Stratified bootstrap row indices along pseudotime
#'
#' Samples cell indices with replacement within equal-quantile pseudotime
#' strata so bootstrap resamples preserve coverage across the state trajectory.
#'
#' @md
#' @param pseudotime Numeric vector of cell pseudotime values.
#' @param strata Positive integer number of quantile strata.
#'
#' @return Integer vector of 1-based row indices of the same length as
#'   `pseudotime`.
#' @export
stratified_bootstrap_rows <- function(pseudotime, strata = 10L) {
  time <- as.numeric(pseudotime)
  strata <- as.integer(strata)
  if (!length(time) || any(!is.finite(time))) {
    log_message(
      "{.arg pseudotime} must be a non-empty finite numeric vector",
      message_type = "error"
    )
  }
  if (is.na(strata) || strata < 1L) {
    log_message(
      "{.arg strata} must be a positive integer",
      message_type = "error"
    )
  }
  brks <- stats::quantile(time, seq(0, 1, length.out = strata + 1L))
  group <- pmin.int(
    pmax.int(findInterval(time, brks, rightmost.closed = TRUE), 1L),
    strata
  )
  index <- unlist(
    lapply(split(seq_along(time), group), function(pos) {
      if (length(pos) == 1L) pos else sample(pos, length(pos), replace = TRUE)
    }),
    use.names = FALSE
  )
  as.integer(index)
}

#' Fit within-state conditional spline varying-coefficient dynamics
#'
#' Evaluates time-varying regulatory coefficients \eqn{\beta_{r \to t}(u)} along
#' pseudotime within a cell state, conditional on all other regulators selected
#' for the same target and a baseline spline trend. Uses the compiled C++
#' block-wise Cholesky/FWL solver.
#'
#' @md
#' @param predictors Sparse `dgCMatrix` (cells by candidate regulators).
#' @param response Sparse `dgCMatrix` (cells by targets).
#' @param edges Data frame or `data.table` with columns `regulator`
#'   and `target` (and optionally `static_beta`).
#' @param basis Numeric spline basis matrix (cells by spline degrees of
#'   freedom), typically from [build_spline_design()].
#' @param grid_basis Intercept-augmented spline basis matrix evaluated on the
#'   reporting grid (grid points by `ncol(basis) + 1`).
#' @param grid Optional numeric vector of reporting grid coordinates (length
#'   `nrow(grid_basis)`) used to compute `change_time`.
#' @param rows Optional integer vector of 1-based cell row indices (e.g., for
#'   bootstrap resampling or sub-window evaluation). When provided, `basis`
#'   must correspond either to the full cell rows of `predictors` (it will
#'   be subset to `rows` automatically) or already to `rows` when
#'   `length(rows) != nrow(predictors)`.
#' @param cores Number of parallel worker processes across target blocks.
#' @param block_size Number of targets per block.
#' @param tolerance Optional minimum variance fraction threshold enforced inside
#'   the C++ kernel (default `0`, returning raw fractions for downstream
#'   filtering).
#' @param static_min_fraction Minimum conditioning variance fraction required
#'   for `static_estimable`.
#' @param local_min_fraction Minimum local spline variance fraction required
#'   for `estimable`.
#'
#' @return A `data.table` with fitted spline coefficients (`beta0`,
#'   `b1`..`bd`), curve summaries (`beta_start`,
#'   `beta_end`, `delta`, `amplitude`, `beta_min`,
#'   `beta_max`, `change_time_index`, `change_time`),
#'   `delta_bic_dynamic`, `status`, `static_beta_spline`,
#'   `static_fraction`, `local_fraction`, `static_estimable`, and
#'   `estimable`.
#' @export
fit_within_state_dynamics <- function(
  predictors,
  response,
  edges,
  basis,
  grid_basis,
  grid = NULL,
  rows = NULL,
  cores = 1L,
  block_size = 1024L,
  tolerance = 0,
  static_min_fraction = 0.01,
  local_min_fraction = 1e-3
) {
  if (!inherits(predictors, "dgCMatrix")) {
    predictors <- methods::as(predictors, "dgCMatrix")
  }
  if (!inherits(response, "dgCMatrix")) {
    response <- methods::as(response, "dgCMatrix")
  }
  if (nrow(predictors) != nrow(response)) {
    log_message(
      "{.arg predictors} and {.arg response} must have the same number of rows (cells)",
      message_type = "error"
    )
  }
  if (
    !is.null(rownames(predictors)) &&
      !is.null(rownames(response)) &&
      !identical(rownames(predictors), rownames(response))
  ) {
    log_message(
      "{.arg predictors} and {.arg response} must have identical cell row order",
      message_type = "error"
    )
  }
  edges_dt <- data.table::as.data.table(edges)
  if (!all(c("regulator", "target") %in% names(edges_dt))) {
    log_message(
      "{.arg edges} must contain {.arg regulator} and {.arg target} columns",
      message_type = "error"
    )
  }
  has_static <- "static_beta" %in% names(edges_dt)
  basis <- as.matrix(basis)
  storage.mode(basis) <- "double"
  grid_basis <- as.matrix(grid_basis)
  storage.mode(grid_basis) <- "double"
  if (ncol(basis) < 1L || nrow(basis) < 2L) {
    log_message(
      "{.arg basis} must have at least 2 rows and 1 column",
      message_type = "error"
    )
  }
  if (nrow(grid_basis) < 2L || ncol(grid_basis) != ncol(basis) + 1L) {
    log_message(
      "{.arg grid_basis} must have at least 2 rows and {.code ncol(basis) + 1} columns",
      message_type = "error"
    )
  }
  if (!is.null(grid) && length(grid) != nrow(grid_basis)) {
    log_message(
      "{.arg grid} length must equal {.code nrow(grid_basis)}",
      message_type = "error"
    )
  }
  if (!is.null(rows)) {
    rows <- as.integer(rows)
    if (anyNA(rows) || any(rows < 1L) || any(rows > nrow(predictors))) {
      log_message(
        "{.arg rows} must be valid 1-based row indices within {.arg predictors}",
        message_type = "error"
      )
    }
    if (nrow(basis) == nrow(predictors)) {
      basis <- basis[rows, , drop = FALSE]
    } else if (nrow(basis) != length(rows)) {
      log_message(
        "{.arg basis} row count must match either {.code nrow(predictors)} or {.code length(rows)}",
        message_type = "error"
      )
    }
  } else if (nrow(basis) != nrow(predictors)) {
    log_message(
      "{.arg basis} row count must match {.code nrow(predictors)} when {.arg rows} is NULL",
      message_type = "error"
    )
  }
  if (any(!is.finite(basis)) || any(!is.finite(grid_basis))) {
    log_message(
      "{.arg basis} and {.arg grid_basis} must contain only finite values",
      message_type = "error"
    )
  }

  d <- ncol(basis)
  stat_names <- c(
    "beta0",
    paste0("b", seq_len(d)),
    "beta_start",
    "beta_end",
    "delta",
    "amplitude",
    "beta_min",
    "beta_max",
    "change_time_index",
    "delta_bic_dynamic",
    "status",
    "static_beta_spline",
    "static_fraction",
    "local_fraction"
  )
  if (nrow(edges_dt) == 0L) {
    empty_cols <- list(regulator = character(0), target = character(0))
    if (has_static) {
      empty_cols$static_beta <- numeric(0)
    }
    for (nm in stat_names) {
      empty_cols[[nm]] <- if (nm == "change_time_index") {
        integer(0)
      } else if (nm == "status") {
        character(0)
      } else {
        numeric(0)
      }
    }
    empty_cols$change_time <- numeric(0)
    empty_cols$static_estimable <- logical(0)
    empty_cols$estimable <- logical(0)
    return(data.table::as.data.table(empty_cols))
  }

  data.table::setorderv(edges_dt, c("target", "regulator"))
  runs <- rle(as.character(edges_dt$target))
  offsets <- c(0L, cumsum(runs$lengths))
  regulator_columns <- match(
    as.character(edges_dt$regulator),
    colnames(predictors)
  )
  response_columns <- match(runs$values, colnames(response))
  if (anyNA(regulator_columns) || anyNA(response_columns)) {
    log_message(
      "All {.arg edges} regulators and targets must be present in matrix column names",
      message_type = "error"
    )
  }

  block_size <- max(1L, as.integer(block_size))
  cores <- max(1L, as.integer(cores))
  if (.Platform$OS.type == "windows") {
    cores <- 1L
  }
  partitions <- split(
    seq_along(response_columns),
    ceiling(seq_along(response_columns) / block_size)
  )

  compute_block <- function(part) {
    first <- part[1L]
    last <- part[length(part)]
    index <- seq.int(offsets[first] + 1L, offsets[last + 1L])
    values <- within_state_dynamics_block_cpp(
      predictors = predictors,
      response = response,
      regulators = regulator_columns[index],
      targets = response_columns[part],
      offsets = offsets[first:(last + 1L)] - offsets[first],
      basis = basis,
      grid_basis = grid_basis,
      rows = rows,
      tolerance = as.numeric(tolerance)
    )
    out <- data.table::data.table(
      regulator = edges_dt$regulator[index],
      target = edges_dt$target[index]
    )
    if (has_static) {
      data.table::set(
        out,
        j = "static_beta",
        value = edges_dt$static_beta[index]
      )
    }
    cbind(out, data.table::as.data.table(values))
  }

  pieces <- if (cores > 1L && length(partitions) > 1L) {
    parallel::mclapply(
      partitions,
      compute_block,
      mc.cores = min(cores, length(partitions)),
      mc.preschedule = FALSE
    )
  } else {
    lapply(partitions, compute_block)
  }
  broken <- !vapply(pieces, data.table::is.data.table, logical(1L))
  if (any(broken)) {
    msgs <- unique(vapply(
      pieces[broken],
      function(piece) {
        cond <- attr(piece, "condition")
        if (is.list(cond)) cond$message else as.character(piece)
      },
      character(1L)
    ))
    log_message(
      "Within-state dynamics block failed: {paste(msgs, collapse = \"; \")}",
      message_type = "error"
    )
  }

  result <- data.table::rbindlist(pieces)
  prefix_cols <- if (has_static) 3L else 2L
  status_labels <- c(
    "insufficient_variation",
    "insufficient_residual_df",
    "singular_conditioning_set",
    "no_residual_variation",
    "singular_spline",
    "ok"
  )
  data.table::setnames(
    result,
    seq.int(prefix_cols + 1L, ncol(result)),
    stat_names
  )
  cti <- as.integer(result[["change_time_index"]])
  data.table::set(result, j = "change_time_index", value = cti)
  st_chr <- status_labels[as.integer(result[["status"]])]
  data.table::set(result, j = "status", value = st_chr)
  ct_val <- if (!is.null(grid) && length(grid) >= 2L) {
    ifelse(
      !is.na(cti) & cti >= 1L & cti < length(grid),
      (grid[cti] + grid[cti + 1L]) / 2,
      NA_real_
    )
  } else {
    rep(NA_real_, nrow(result))
  }
  data.table::set(result, j = "change_time", value = ct_val)
  sf <- result[["static_fraction"]]
  lf <- result[["local_fraction"]]
  st_est <- st_chr == "ok" & !is.na(sf) & sf >= static_min_fraction
  data.table::set(result, j = "static_estimable", value = st_est)
  data.table::set(
    result,
    j = "estimable",
    value = st_est & !is.na(lf) & lf >= local_min_fraction
  )
  result[]
}

#' Plot within-state dynamic coefficient trajectories
#'
#' Visualizes time-varying regulatory coefficients \eqn{\beta(u)} along
#' pseudotime with optional bootstrap confidence bands and multi-panel faceting.
#'
#' @md
#' @param curves Data frame with pseudotime, fitted coefficient, optional
#'   confidence band columns, and optional state/facet columns.
#' @param pseudotime_col Column name for pseudotime.
#' @param beta_col Column name for fitted coefficient values.
#' @param lower_col,upper_col Optional column names for lower and upper
#'   confidence bounds (drawn as a shaded ribbon when both exist).
#' @param state_col Optional column name mapping curves to discrete states for
#'   color encoding.
#' @param facet_col Optional column name used to facet curves across panels.
#' @param state_colors Optional named vector of colors for `state_col`.
#' @param nrow,ncol Optional facet grid layout dimensions.
#' @param scales Facet scales specification passed to
#'   `ggplot2::facet_wrap()`.
#' @param label_parsed Logical; if `TRUE`, parse facet labels as plotmath
#'   expressions.
#' @param zero_line Logical; draw a dashed horizontal reference line at 0.
#' @param x_label,y_label Axis titles.
#' @param base_size Base text size in points.
#' @param base_family Font family.
#'
#' @return A `ggplot2` object.
#' @export
plot_within_state_curves <- function(
  curves,
  pseudotime_col = "pseudotime",
  beta_col = "beta",
  lower_col = "q05",
  upper_col = "q95",
  state_col = "cell_type",
  facet_col = NULL,
  state_colors = NULL,
  nrow = NULL,
  ncol = NULL,
  scales = "free",
  label_parsed = FALSE,
  zero_line = TRUE,
  x_label = "Pseudotime",
  y_label = "Coefficient",
  base_size = 7.0,
  base_family = "sans"
) {
  df <- as.data.frame(curves)
  if (!all(c(pseudotime_col, beta_col) %in% names(df))) {
    log_message(
      "{.arg curves} must contain {.arg pseudotime_col} and {.arg beta_col}",
      message_type = "error"
    )
  }
  df$.pt <- as.numeric(df[[pseudotime_col]])
  df$.beta <- as.numeric(df[[beta_col]])
  has_state <- !is.null(state_col) && state_col %in% names(df)
  has_ci <- !is.null(lower_col) &&
    !is.null(upper_col) &&
    all(c(lower_col, upper_col) %in% names(df))
  if (has_state) {
    df$.state <- df[[state_col]]
  } else {
    df$.state <- "State"
  }
  if (has_ci) {
    df$.lo <- as.numeric(df[[lower_col]])
    df$.hi <- as.numeric(df[[upper_col]])
  }

  p <- ggplot2::ggplot(
    df,
    ggplot2::aes(x = .pt, y = .beta, colour = .state, fill = .state)
  )
  if (isTRUE(zero_line)) {
    p <- p +
      ggplot2::geom_hline(
        yintercept = 0,
        linetype = "dashed",
        colour = "#9AA7B1",
        linewidth = 0.35
      )
  }
  if (has_ci) {
    ci_df <- df[is.finite(df$.lo) & is.finite(df$.hi), , drop = FALSE]
    if (nrow(ci_df) > 0L) {
      p <- p +
        ggplot2::geom_ribbon(
          data = ci_df,
          ggplot2::aes(ymin = .lo, ymax = .hi),
          alpha = 0.22,
          colour = NA
        )
    }
  }
  p <- p + ggplot2::geom_line(linewidth = 0.72)

  if (!is.null(state_colors)) {
    p <- p +
      ggplot2::scale_colour_manual(
        values = state_colors,
        guide = if (has_state && is.null(facet_col)) "legend" else "none"
      ) +
      ggplot2::scale_fill_manual(values = state_colors, guide = "none")
  } else if (!has_state || !is.null(facet_col)) {
    p <- p +
      ggplot2::scale_colour_discrete(guide = "none") +
      ggplot2::scale_fill_discrete(guide = "none")
  }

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
        ncol = ncol,
        scales = scales,
        labeller = labeller_fn
      )
  }

  p +
    ggplot2::labs(x = x_label, y = y_label, colour = NULL) +
    ggplot2::theme_classic(base_size = base_size, base_family = base_family) +
    ggplot2::theme(
      strip.background = ggplot2::element_blank(),
      strip.text = ggplot2::element_text(
        size = base_size * 0.92,
        colour = "#142334"
      ),
      axis.line = ggplot2::element_line(linewidth = 0.4, colour = "#354E6B"),
      axis.ticks = ggplot2::element_line(linewidth = 0.4, colour = "#354E6B"),
      panel.grid.major = ggplot2::element_line(
        colour = "#EAEEF1",
        linewidth = 0.3
      ),
      legend.position = "bottom"
    )
}
