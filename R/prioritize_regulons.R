#' Prioritize signed regulons and their target genes
#'
#' Shortlists regulators and individual targets from an existing network. Each
#' regulator is split into positive and negative regulons according to the sign
#' of its fitted weights.
#'
#' @param network A data frame, such as the \code{tf_gene} or \code{triplets}
#'   table returned by \code{\link{fit_layered_network}}. Must contain
#'   non-empty \code{regulator} and \code{target} identifiers and a signed
#'   weight column. Optional \code{region} and \code{context} columns record
#'   supporting regions and contexts.
#' @param weight_column Name of the column containing finite, nonzero signed
#'   weights.
#' @param min_targets Minimum number of distinct targets in a signed regulon.
#' @param scores Optional data frame containing one finite numeric \code{score}
#'   per \code{regulator} and numeric \code{direction} (\code{1} or \code{-1}).
#' @param top_tfs Maximum number of ranked signed regulons to return across the
#'   whole table, or \code{NULL} to return all eligible regulons.
#' @param top_targets Maximum number of targets to return per signed regulon,
#'   or \code{NULL} to return all targets.
#'
#' @return A named list with data frames \code{regulons} and \code{targets}.
#' @export
prioritize_regulons <- function(
  network, weight_column = "weight", min_targets = 10L, scores = NULL,
  top_tfs = NULL, top_targets = NULL
) {
  validate_count <- function(x, arg, minimum, optional = FALSE) {
    if (optional && is.null(x)) {
      return(invisible(NULL))
    }
    if (length(x) != 1L || !is.numeric(x) || !is.null(dim(x)) ||
      !is.finite(x) || x < minimum || x != floor(x)) {
      stop(arg, " must be a whole number greater than or equal to ", minimum, ".", call. = FALSE)
    }
  }
  get_ids <- function(x, arg, allow_missing = FALSE, allow_numeric = FALSE) {
    if (!is.null(dim(x)) || !(is.character(x) || is.factor(x) || (allow_numeric && is.numeric(x)))) {
      stop(arg, " must contain identifiers.", call. = FALSE)
    }
    if (is.numeric(x)) {
      if (any(is.infinite(x))) {
        stop(arg, " must contain finite identifiers or missing values.", call. = FALSE)
      }
      return(x)
    }
    x <- as.character(x)
    missing <- is.na(x) | !nzchar(x)
    if (!allow_missing && any(missing)) {
      stop(arg, " must contain non-empty identifiers.", call. = FALSE)
    }
    x[missing] <- NA_character_
    x
  }
  signed_key <- function(regulator, direction) {
    paste0(ifelse(direction > 0L, "+", "-"), regulator, recycle0 = TRUE)
  }

  validate_count(min_targets, "min_targets", 1L)
  validate_count(top_tfs, "top_tfs", 0L, optional = TRUE)
  validate_count(top_targets, "top_targets", 0L, optional = TRUE)
  if (!is.character(weight_column) || length(weight_column) != 1L ||
    is.na(weight_column) || !nzchar(weight_column)) {
    stop("weight_column must be a single column name.", call. = FALSE)
  }
  required <- c("regulator", "target", weight_column)
  if (!is.data.frame(network) || anyDuplicated(names(network)) || !all(required %in% names(network))) {
    stop("network must be a data frame with columns: ", paste(required, collapse = ", "), ".", call. = FALSE)
  }
  weight <- network[[weight_column]]
  if (!is.numeric(weight) || !is.null(dim(weight)) || any(!is.finite(weight) | weight == 0)) {
    stop("The network weight column must contain finite, nonzero numbers.", call. = FALSE)
  }
  regulator <- get_ids(network[["regulator"]], "network regulator")
  target <- get_ids(network[["target"]], "network target")
  direction <- as.integer(sign(weight))
  region <- if ("region" %in% names(network)) get_ids(network[["region"]], "network region", TRUE)
  context <- if ("context" %in% names(network)) get_ids(network[["context"]], "network context", TRUE, TRUE)

  if (!is.null(scores)) {
    required <- c("regulator", "direction", "score")
    if (!is.data.frame(scores) || anyDuplicated(names(scores)) || !all(required %in% names(scores))) {
      stop("scores must be a data frame with columns: regulator, direction, score.", call. = FALSE)
    }
    score_regulator <- get_ids(scores[["regulator"]], "scores regulator")
    score_direction <- scores[["direction"]]
    score <- scores[["score"]]
    if (!is.numeric(score_direction) || !is.null(dim(score_direction)) ||
      !all(score_direction %in% c(-1L, 1L))) {
      stop("scores direction must contain only -1 or 1.", call. = FALSE)
    }
    if (!is.numeric(score) || !is.null(dim(score)) || any(!is.finite(score))) {
      stop("scores score must contain finite numbers.", call. = FALSE)
    }
    score_key <- signed_key(score_regulator, score_direction)
    if (anyDuplicated(score_key)) {
      stop("scores must contain one row per regulator and direction.", call. = FALSE)
    }
  }

  edge_order <- order(regulator, -direction, target, -abs(weight), method = "radix")
  edge_key <- signed_key(regulator[edge_order], direction[edge_order])
  edge_target <- target[edge_order]
  edge_abs_weight <- abs(weight[edge_order])
  n_edges <- length(edge_order)
  before <- seq_len(max(0L, n_edges - 1L))
  after <- before + 1L
  starts <- if (n_edges) {
    which(c(TRUE, edge_key[before] != edge_key[after] | edge_target[before] != edge_target[after]))
  } else {
    integer()
  }
  best <- edge_order[starts]
  targets <- data.frame(
    regulator = regulator[best], direction = direction[best], target = target[best],
    rank = integer(length(best)), weight = as.numeric(weight[best]),
    abs_weight = as.numeric(abs(weight[best])),
    n_regions = rep.int(NA_integer_, length(best)), n_contexts = rep.int(NA_integer_, length(best)),
    stringsAsFactors = FALSE
  )
  targets$best_regions <- rep(list(character()), length(best))
  if (!is.null(region) || !is.null(context)) {
    edge_groups <- rep.int(seq_along(starts), diff(c(starts, n_edges + 1L)))
    edges_by_target <- unname(split(seq_along(edge_order), edge_groups))
    count_ids <- function(ids) {
      ids <- ids[edge_order]
      vapply(edges_by_target, function(i) length(unique(ids[i][!is.na(ids[i])])), integer(1L))
    }
    if (!is.null(region)) {
      targets$n_regions <- count_ids(region)
      region <- region[edge_order]
      targets$best_regions <- lapply(edges_by_target, function(i) {
        sort(unique(region[i][edge_abs_weight[i] == edge_abs_weight[i[1L]]]), method = "radix")
      })
    }
    if (!is.null(context)) {
      targets$n_contexts <- count_ids(context)
    }
  }

  target_order <- order(targets$regulator, -targets$direction, -targets$abs_weight, targets$target, method = "radix")
  targets <- targets[target_order, , drop = FALSE]
  target_key <- edge_key[starts][target_order]
  modules <- rle(target_key)
  module_ids <- rep.int(seq_along(modules$lengths), modules$lengths)
  module_start <- which(!duplicated(module_ids))
  targets$rank <- sequence(modules$lengths)
  regulons <- data.frame(
    regulator = targets$regulator[module_start], direction = targets$direction[module_start],
    rank = integer(length(module_start)), n_targets = modules$lengths,
    median_abs_weight = unname(vapply(split(targets$abs_weight, module_ids), stats::median, numeric(1L))),
    score = rep.int(NA_real_, length(module_start)), stringsAsFactors = FALSE
  )
  if (!is.null(scores)) {
    regulons$score <- as.numeric(score[match(modules$values, score_key)])
  }

  eligible <- which(regulons$n_targets >= min_targets)
  priority <- if (is.null(scores)) rep.int(0, length(module_start)) else regulons$score
  rankable <- !is.na(priority)
  module_order <- eligible[order(
    -priority[eligible], ifelse(rankable, -regulons$n_targets, 0L)[eligible],
    ifelse(rankable, -regulons$median_abs_weight, 0)[eligible],
    regulons$regulator[eligible], -regulons$direction[eligible], method = "radix"
  )]
  regulons$rank[module_order] <- replace(seq_along(module_order), !rankable[module_order], NA_integer_)
  if (!is.null(top_tfs)) {
    module_order <- module_order[!is.na(regulons$rank[module_order]) & regulons$rank[module_order] <= top_tfs]
  }
  target_module_order <- match(module_ids, module_order)
  keep <- which(!is.na(target_module_order))
  if (!is.null(top_targets)) {
    keep <- keep[targets$rank[keep] <= top_targets]
  }
  targets <- targets[keep[order(target_module_order[keep], targets$rank[keep], method = "radix")], , drop = FALSE]
  regulons <- regulons[module_order, , drop = FALSE]
  rownames(regulons) <- rownames(targets) <- NULL
  list(regulons = regulons, targets = targets)
}
