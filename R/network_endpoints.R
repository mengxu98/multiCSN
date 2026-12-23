#' Endpoint tables of a layered multi-omic network
#'
#' The five endpoint tables written by [fit_layered_network()] share
#' one contract: a file name, a key column set and a signed weight. This
#' function returns that contract so writers, readers and validators cannot
#' drift apart.
#'
#' @md
#' @return A data frame with columns `endpoint` and `file` plus a list
#'   column `keys` holding the key columns of each endpoint.
#' @export
network_endpoints <- function() {
  spec <- data.frame(
    endpoint = c(
      "TF-gene",
      "TF-region",
      "region-gene",
      "factorized-chain",
      "mediated-TF-gene"
    ),
    file = c(
      "tf_gene.tsv",
      "tf_region.tsv",
      "region_gene.tsv",
      "triplets.tsv",
      "mediated_tf_gene.tsv"
    ),
    stringsAsFactors = FALSE
  )
  spec$keys <- list(
    c("regulator", "target"),
    c("regulator", "region"),
    c("region", "target"),
    c("regulator", "region", "target"),
    c("regulator", "target")
  )
  spec
}

network_endpoint_files <- function(format = "tsv", accounting = FALSE) {
  stems <- sub("[.]tsv$", "", network_endpoints()$file)
  if (isTRUE(accounting)) {
    stems <- c(
      stems,
      "tf_gene_accounting",
      "tf_region_accounting",
      "region_gene_accounting",
      "endpoint_summary"
    )
  }
  paste0(stems, ".", format)
}

#' Write the endpoint tables of a layered network
#'
#' @md
#' @param fit A result of [fit_layered_network()].
#' @param root Output directory.
#' @param format File format: tsv, csv, tsv.gz or csv.gz.
#' @param overwrite Replace existing files.
#' @return The written paths, invisibly.
#' @export
write_network_endpoints <- function(
  fit,
  root,
  format = c("tsv", "csv", "tsv.gz", "csv.gz"),
  overwrite = FALSE
) {
  format <- match.arg(format)
  spec <- network_endpoints()
  tables <- c(
    fit[sub("[.]tsv$", "", spec$file)],
    list(
      tf_gene_accounting = fit$accounting$tf_gene,
      tf_region_accounting = fit$accounting$tf_region,
      region_gene_accounting = fit$accounting$region_gene,
      endpoint_summary = fit$summary
    )
  )
  if (any(vapply(tables, is.null, logical(1)))) {
    log_message("Incomplete layered fit", message_type = "error")
  }
  for (i in seq_len(nrow(spec))) {
    check_endpoint_keys(tables[[i]], spec$keys[[i]], spec$endpoint[[i]])
  }
  tables$tf_region_accounting <- as.data.frame(tables$tf_region_accounting)
  names(tables$tf_region_accounting)[
    names(tables$tf_region_accounting) == "region"
  ] <- "target"
  paths <- file.path(root, paste0(names(tables), ".", format))
  if (!isTRUE(overwrite) && any(file.exists(paths))) {
    log_message("Output files already exist", message_type = "error")
  }
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  for (i in seq_along(tables)) {
    write_endpoint_table(tables[[i]], paths[[i]], format)
  }
  invisible(stats::setNames(paths, names(tables)))
}

#' Read layered network endpoints from a result directory
#'
#' @md
#' @param root Directory holding the endpoint files of one fitted network.
#' @param endpoints Endpoints to read; defaults to all five.
#' @param direction Return only the key columns plus a `direction` column
#'   holding the sign of `weight_column` (finite, non-zero).
#' @param format File format: tsv, csv, tsv.gz or csv.gz. Detected from the
#'   files in `root` when `NULL`.
#' @param weight_column Name of the signed weight column.
#' @param validate Check that key columns are present, complete and unique.
#' @param simplify Return the table itself when one endpoint is requested.
#'
#' @return A named list of `data.table`s, one per endpoint. When a single
#'   endpoint is requested with `simplify = TRUE`, that table.
#' @export
read_network_endpoints <- function(
  root,
  endpoints = NULL,
  direction = FALSE,
  weight_column = "weight",
  validate = TRUE,
  format = NULL,
  simplify = FALSE
) {
  spec <- network_endpoints()
  if (is.null(endpoints)) {
    endpoints <- spec$endpoint
  }
  unknown <- setdiff(endpoints, spec$endpoint)
  if (length(unknown)) {
    log_message(
      "Unknown endpoint(s): {paste(unknown, collapse = \", \")}",
      message_type = "error"
    )
  }
  if (!dir.exists(root)) {
    log_message(
      "Result directory does not exist: {.file {root}}",
      message_type = "error"
    )
  }
  format <- detect_endpoint_format(root, format)
  output <- vector("list", length(endpoints))
  names(output) <- endpoints
  for (index in seq_along(endpoints)) {
    endpoint <- endpoints[[index]]
    spec_row <- spec[spec$endpoint == endpoint, , drop = FALSE]
    keys <- spec_row$keys[[1L]]
    path <- file.path(root, sub("[.]tsv$", paste0(".", format), spec_row$file))
    table <- read_endpoint_table(path, keys)
    columns <- if (isTRUE(direction)) c(keys, weight_column) else keys
    check_endpoint_keys(table, keys, endpoint, columns, validate)
    if (isTRUE(direction)) {
      values <- suppressWarnings(as.numeric(table[[weight_column]]))
      if (any(!is.finite(values) | values == 0)) {
        log_message(
          "{endpoint} endpoint weights must be finite and non-zero",
          message_type = "error"
        )
      }
      table <- table[, keys, with = FALSE]
      data.table::set(table, j = "direction", value = sign(values))
    }
    output[[index]] <- table
  }
  if (isTRUE(simplify) && length(output) == 1L) {
    return(output[[1L]])
  }
  output
}

#' Validate a layered network result directory
#'
#' Checks that every endpoint and accounting table is present and non-empty,
#' that the endpoint keys are complete and unique, and that the row counts
#' match `endpoint_summary`.
#'
#' @md
#' @inheritParams read_network_endpoints
#' @param error Signal an error on the first problem; otherwise return
#'   `FALSE`.
#' @return `TRUE` (invisibly) for a complete result.
#' @export
validate_network_endpoints <- function(root, format = NULL, error = TRUE) {
  tryCatch(
    {
      if (!dir.exists(root)) {
        log_message(
          "Result directory does not exist: {.file {root}}",
          message_type = "error"
        )
      }
      format <- detect_endpoint_format(root, format)
      paths <- file.path(
        root,
        network_endpoint_files(format, accounting = TRUE)
      )
      sizes <- file.size(paths)
      if (anyNA(sizes) || any(sizes == 0)) {
        log_message(
          "Incomplete network output: {.file {root}}",
          message_type = "error"
        )
      }
      summary <- read_endpoint_table(utils::tail(paths, 1L))
      spec <- network_endpoints()
      if (
        anyDuplicated(names(summary)) ||
          !all(c("endpoint", "selected") %in% names(summary)) ||
          anyNA(summary$endpoint) ||
          anyDuplicated(summary$endpoint) ||
          !setequal(summary$endpoint, spec$endpoint) ||
          !is.numeric(summary$selected) ||
          any(!is.finite(summary$selected)) ||
          any(
            summary$selected < 0 | summary$selected != floor(summary$selected)
          )
      ) {
        log_message(
          "Invalid endpoint summary: {.file {root}}",
          message_type = "error"
        )
      }
      accounting_paths <- paths[seq.int(nrow(spec) + 1L, length(paths) - 1L)]
      for (index in seq_len(nrow(spec))) {
        endpoint <- spec$endpoint[[index]]
        table <- read_network_endpoints(
          root,
          endpoints = endpoint,
          format = format,
          simplify = TRUE
        )
        if (anyDuplicated(names(table))) {
          log_message(
            "{endpoint} endpoint has duplicated column names",
            message_type = "error"
          )
        }
        if (
          nrow(table) != summary$selected[match(endpoint, summary$endpoint)]
        ) {
          log_message(
            "Endpoint count mismatch: {endpoint} in {.file {root}}",
            message_type = "error"
          )
        }
        if (index > length(accounting_paths)) {
          next
        }
        accounting <- tryCatch(
          read_endpoint_table(
            accounting_paths[[index]],
            c("endpoint", "target")
          ),
          error = function(problem) {
            log_message(
              "Invalid {endpoint} accounting table: {conditionMessage(problem)}",
              message_type = "error"
            )
          }
        )
        if (
          anyDuplicated(names(accounting)) ||
            !all(
              c("endpoint", "target", "n_selected") %in% names(accounting)
            ) ||
            anyNA(accounting$endpoint) ||
            any(accounting$endpoint != endpoint) ||
            anyNA(accounting$target) ||
            any(!nzchar(accounting$target)) ||
            anyDuplicated(accounting$target) ||
            (nrow(accounting) > 0L &&
              (!is.numeric(accounting$n_selected) ||
                any(!is.finite(accounting$n_selected)) ||
                any(
                  accounting$n_selected < 0 |
                    accounting$n_selected != floor(accounting$n_selected)
                )))
        ) {
          log_message(
            "Invalid {endpoint} accounting table: {.file {root}}",
            message_type = "error"
          )
        }
        target_key <- spec$keys[[index]][[2L]]
        positions <- match(table[[target_key]], accounting$target)
        if (
          anyNA(positions) ||
            any(
              tabulate(positions, nbins = nrow(accounting)) !=
                accounting$n_selected
            )
        ) {
          log_message(
            "Invalid {endpoint} accounting counts: {.file {root}}",
            message_type = "error"
          )
        }
      }
      invisible(TRUE)
    },
    error = function(problem) {
      if (isTRUE(error)) {
        log_message("{conditionMessage(problem)}", message_type = "error")
      }
      FALSE
    }
  )
}

detect_endpoint_format <- function(root, format = NULL) {
  formats <- c("tsv", "csv", "tsv.gz", "csv.gz")
  if (!is.null(format)) {
    return(match.arg(format, formats))
  }
  present <- formats[file.exists(file.path(root, paste0("tf_gene.", formats)))]
  if (length(present) > 1L) {
    log_message(
      "Several endpoint formats in {.file {root}}; set {.arg format}",
      message_type = "error"
    )
  }
  if (!length(present)) "tsv" else present
}

check_endpoint_keys <- function(
  table,
  keys,
  endpoint,
  columns = keys,
  validate = TRUE
) {
  missing <- setdiff(columns, names(table))
  if (length(missing)) {
    log_message(
      "{endpoint} endpoint lacks column(s): {paste(missing, collapse = \", \")}",
      message_type = "error"
    )
  }
  if (isTRUE(validate)) {
    key_list <- stats::setNames(lapply(keys, function(k) table[[k]]), keys)
    has_na <- any(vapply(key_list, anyNA, logical(1)))
    if (
      has_na || any(vapply(key_list, function(x) any(!nzchar(x)), logical(1)))
    ) {
      log_message(
        "{endpoint} endpoint has missing or duplicated keys",
        message_type = "error"
      )
    }
    if (length(key_list[[1L]]) > 1L) {
      dt <- data.table::setDT(key_list)
      if (anyDuplicated(dt, by = keys) > 0L) {
        log_message(
          "{endpoint} endpoint has missing or duplicated keys",
          message_type = "error"
        )
      }
    }
  }
  invisible(NULL)
}

write_endpoint_table <- function(table, path, format, nThread = NULL) {
  sep <- if (startsWith(format, "csv")) "," else "\t"
  threads <- if (is.null(nThread)) {
    data.table::getDTthreads()
  } else {
    as.integer(nThread)
  }
  data.table::fwrite(
    table,
    path,
    sep = sep,
    quote = "auto",
    na = "NA",
    nThread = max(1L, threads),
    compress = if (endsWith(format, ".gz")) "gzip" else "none"
  )
  invisible(path)
}

read_endpoint_table <- function(path, keys = character()) {
  if (!file.exists(path)) {
    log_message(
      "Endpoint file does not exist: {.file {path}}",
      message_type = "error"
    )
  }
  sep <- if (grepl("[.]csv([.]gz)?$", path)) "," else "\t"
  if (endsWith(path, ".gz") && !R.utils::isGzipped(path, method = "content")) {
    log_message("Invalid gzip file: {.file {path}}", message_type = "error")
  }
  col_classes <- if (length(keys)) {
    stats::setNames(rep("character", length(keys)), keys)
  } else {
    NULL
  }
  problem <- NULL
  result <- withCallingHandlers(
    data.table::fread(
      file = path,
      sep = sep,
      colClasses = col_classes,
      data.table = TRUE,
      showProgress = FALSE
    ),
    warning = function(w) {
      problem <<- conditionMessage(w)
      invokeRestart("muffleWarning")
    }
  )
  if (!is.null(problem)) {
    log_message(
      "Invalid table {basename(path)}: {problem}",
      message_type = "error"
    )
  }
  result
}
