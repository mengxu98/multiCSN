#' Classify edges between two network states
#'
#' Merges two endpoint tables on their key columns and labels every edge as
#' gained, lost, sign-stable or sign-flipped. This is the shared reduction behind
#' the state-transition, donor-deletion and cell-budget summaries.
#'
#' @md
#' @param previous,next_state Endpoint tables with the key columns and a signed
#'   direction column.
#' @param keys Key columns identifying an edge.
#' @param direction_column Column holding the signed direction in both tables.
#' @param labels Named character vector with the class names for
#'   `gained`, `lost`, `stable` and `flip`.
#' @param from,to Optional state names added as `previous_state`,
#'   `next_state` and `transition` (`"from -> to"`) columns.
#'
#' @return A `data.table` with the key columns,
#'   `previous_direction`, `next_direction` and `topology_class`;
#'   edges present in only one state have `NA` on the other side.
#' @export
#'
#' @examples
#' early <- data.frame(regulator = c("A", "B"), target = "X", direction = c(1, -1))
#' late <- data.frame(regulator = c("B", "C"), target = "X", direction = c(1, 1))
#' classify_edge_transitions(
#'   early, late, c("regulator", "target"),
#'   from = "early", to = "late"
#' )
classify_edge_transitions <- function(previous, next_state, keys = c("regulator", "target"),
                                      direction_column = "direction",
                                      labels = c(
                                        gained = "gained", lost = "lost",
                                        stable = "shared_sign_stable",
                                        flip = "shared_sign_flip"
                                      ),
                                      from = NULL, to = NULL) {
  if (!all(c("gained", "lost", "stable", "flip") %in% names(labels))) {
    log_message("Transition labels must name gained, lost, stable and flip", message_type = "error")
  }
  prepare <- function(table, label) {
    if (!is.data.frame(table)) {
      log_message("{label} must be a data frame or data.table", message_type = "error")
    }
    table <- data.table::as.data.table(data.table::copy(table))
    table <- table[, c(keys, direction_column), with = FALSE]
    if (anyNA(table[, keys, with = FALSE]) || anyDuplicated(table[, keys, with = FALSE])) {
      log_message("{label} has missing or duplicated edge keys", message_type = "error")
    }
    table
  }
  previous <- prepare(previous, "previous")
  next_state <- prepare(next_state, "next_state")
  data.table::setnames(previous, direction_column, "previous_direction")
  data.table::setnames(next_state, direction_column, "next_direction")
  merged <- merge(previous, next_state, by = keys, all = TRUE, sort = FALSE)
  data.table::set(
    merged,
    j = "topology_class",
    value = data.table::fifelse(
      is.na(merged$previous_direction), labels[["gained"]],
      data.table::fifelse(
        is.na(merged$next_direction), labels[["lost"]],
        data.table::fifelse(
          merged$previous_direction == merged$next_direction,
          labels[["stable"]], labels[["flip"]]
        )
      )
    )
  )
  if (!is.null(from) || !is.null(to)) {
    if (length(from) != 1L || length(to) != 1L) {
      log_message(
        "{.arg from} and {.arg to} must both be single state names",
        message_type = "error"
      )
    }
    data.table::set(merged, j = "previous_state", value = rep(as.character(from), nrow(merged)))
    data.table::set(merged, j = "next_state", value = rep(as.character(to), nrow(merged)))
    data.table::set(merged, j = "transition", value = rep(paste0(from, " -> ", to), nrow(merged)))
  }
  merged[]
}
