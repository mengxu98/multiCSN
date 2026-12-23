#' @include utils_sparse_blocks.R set_class.R
NULL

empty_tf_gene_edges <- function() {
  data.frame(
    regulator = character(),
    target = character(),
    standardized_beta = numeric(),
    deletion_delta_bic = numeric(),
    stringsAsFactors = FALSE
  )
}


empty_region_gene_edges <- function() {
  data.frame(
    region = character(),
    target = character(),
    standardized_beta = numeric(),
    deletion_delta_bic = numeric(),
    stringsAsFactors = FALSE
  )
}

empty_shared_accounting <- function() {
  data.frame(
    endpoint = character(),
    target = character(),
    n_candidates = integer(),
    n_selected = integer(),
    rss = numeric(),
    bic = numeric(),
    status = character(),
    stringsAsFactors = FALSE
  )
}

empty_region_gene_accounting <- function() {
  data.frame(
    endpoint = character(),
    target = character(),
    n_candidates = integer(),
    n_selected = integer(),
    status = character(),
    seconds = numeric(),
    stringsAsFactors = FALSE
  )
}

layered_rbind <- function(parts, empty) {
  parts <- parts[!vapply(parts, is.null, logical(1))]
  parts <- parts[vapply(parts, nrow, integer(1)) > 0L]
  if (!length(parts)) {
    return(empty())
  }
  as.data.frame(data.table::rbindlist(parts, use.names = TRUE))
}

layered_standardize_design <- function(x) {
  x <- as.matrix(x)
  storage.mode(x) <- "double"
  means <- colMeans(x)
  centered <- sweep(x, 2L, means, "-")
  scales <- sqrt(colSums(centered^2) / (nrow(centered) - 1L))
  variable <- is.finite(scales) & scales > 0
  list(
    matrix = sweep(
      centered[, variable, drop = FALSE],
      2L,
      scales[variable],
      "/"
    ),
    variable = variable,
    means = means,
    scales = scales
  )
}

layered_response_statistics <- function(response, n_obs) {
  means <- as.numeric(Matrix::colSums(response)) / n_obs
  sumsq <- as.numeric(Matrix::colSums(response^2))
  centered_ss <- pmax(0, sumsq - n_obs * means^2)
  scales <- sqrt(centered_ss / (n_obs - 1L))
  list(
    means = means,
    scales = scales,
    variable = is.finite(scales) & scales > 0
  )
}

layered_lapply <- function(x, fun, cores = 1L) {
  cores <- as.integer(cores)
  if (cores <= 1L || length(x) <= 1L) {
    return(lapply(x, fun))
  }
  result <- thisutils::parallelize_fun(
    x,
    fun,
    cores = cores,
    backend = getOption(
      "multicsn.parallel_backend",
      if (.Platform$OS.type == "windows") "psock" else "fork"
    ),
    throw_error = FALSE,
    verbose = FALSE,
    progress = FALSE
  )
  failed <- which(vapply(result, inherits, logical(1), "parallelize_error"))
  if (length(failed)) {
    first <- result[[failed[[1L]]]]
    suffix <- if (length(failed) > 1L) {
      paste0(" (", length(failed), " tasks failed)")
    } else {
      ""
    }
    log_message(
      "Layered parallel task {first$index} failed: {first$error}{suffix}",
      message_type = "error"
    )
  }
  result
}

layered_checkpoint <- function(root, name, ...) {
  if (is.null(root)) {
    return(NULL)
  }
  file.path(root, name, ...)
}

layered_package_identity <- function(root) {
  paths <- sort(
    unique(c(
      file.path(root, c("DESCRIPTION", "NAMESPACE")),
      list.files(file.path(root, "R"), full.names = TRUE, recursive = TRUE),
      list.files(file.path(root, "libs"), full.names = TRUE, recursive = TRUE)
    )),
    method = "radix"
  )
  paths <- paths[file.exists(paths) & !dir.exists(paths)]
  hashes <- vapply(
    paths,
    function(path) {
      digest::digest(file = path, algo = "sha256")
    },
    character(1),
    USE.NAMES = FALSE
  )
  stats::setNames(hashes, substring(paths, nchar(root) + 2L))
}

layered_sha256 <- function(x) {
  digest::digest(
    serialize(x, NULL, xdr = FALSE, version = 3L),
    algo = "sha256",
    serialize = FALSE
  )
}

layered_prepare_checkpoint <- function(root, inputs, settings) {
  if (is.null(root)) {
    return(invisible(NULL))
  }
  dir.create(root, recursive = TRUE, showWarnings = FALSE)
  manifest <- file.path(root, "layered_checkpoint_identity.rds")
  if (!file.exists(manifest)) {
    parts <- file.path(
      root,
      c("tf_gene_parts", "tf_region_parts", "region_gene_parts")
    )
    has_parts <- any(vapply(
      parts,
      function(path) {
        dir.exists(path) && length(list.files(path, recursive = TRUE)) > 0L
      },
      logical(1)
    ))
    if (has_parts) {
      log_message(
        "Layered checkpoints have no identity; use a new checkpoint directory",
        message_type = "error"
      )
    }
  }
  fitting_settings <- settings[setdiff(
    names(settings),
    c("cores", "checkpoint_dir", "verbose", "response_chunk", "target_chunk")
  )]
  package_info <- lapply(c("multiCSN", "inferCSN"), function(pkg) {
    layered_package_identity(system.file(package = pkg))
  })
  identity <- layered_sha256(list(
    packages = package_info,
    settings = fitting_settings,
    cells = inputs$cells,
    features = inputs$features,
    regulators = inputs$regulators,
    tf_region_names = inputs$tf_region_names,
    gene_by_cell = inputs$gene_by_cell,
    all_peak_by_cell = inputs$all_peak_by_cell,
    peaks2gene = inputs$peaks2gene,
    peak_tf_gate = inputs$peak_tf_gate
  ))
  if (file.exists(manifest)) {
    previous <- tryCatch(readRDS(manifest), error = function(e) NULL)
    if (!is.list(previous) || !identical(previous$sha256, identity)) {
      log_message(
        "Layered checkpoints belong to a different input or fit configuration; use a new checkpoint directory",
        message_type = "error"
      )
    }
  } else {
    temporary <- tempfile("layered-identity-", tmpdir = root)
    on.exit(unlink(temporary), add = TRUE)
    saveRDS(list(sha256 = identity), temporary)
    if (!file.rename(temporary, manifest)) {
      log_message(
        "Could not write layered checkpoint identity",
        message_type = "error"
      )
    }
  }
  invisible(identity)
}

layered_candidate_functions <- function(
  gene_by_cell,
  peaks2gene,
  peak_tf_gate,
  features,
  regulators,
  min_detected,
  endpoint = c("tf_gene", "tf_region"),
  gate_rows = NULL
) {
  endpoint <- match.arg(endpoint)
  if (is.null(gate_rows)) {
    gate_rows <- row_compressed_matrix(peak_tf_gate)
  }
  gate_values <- as.numeric(gate_rows@x)
  if (identical(endpoint, "tf_region")) {
    region_candidates <- function(response_index) {
      positive_sparse_row(gate_rows@p, gate_rows@j, gate_values, response_index)
    }
    attr(region_candidates, "batch_candidates") <- function(indices) {
      batch_positive_sparse_rows(
        gate_rows@p,
        gate_rows@j,
        gate_values,
        as.integer(indices)
      )
    }
    return(region_candidates)
  }
  peaks2gene_rows <- row_compressed_matrix(peaks2gene)
  domain_values <- as.numeric(peaks2gene_rows@x)
  gate_row_of_region <- match(colnames(peaks2gene), rownames(peak_tf_gate))
  gene_positions <- match(features, rownames(peaks2gene))
  self_of <- match(features, regulators)
  target_detected <- as.numeric(Matrix::rowSums(
    gene_by_cell[features, , drop = FALSE] != 0
  ))
  tf_detected <- if (min_detected > 0L) {
    as.numeric(Matrix::rowSums(gene_by_cell[regulators, , drop = FALSE] != 0))
  } else {
    numeric()
  }
  n_reg <- length(regulators)
  gene_candidates <- function(target_index) {
    if (min_detected > 0L && target_detected[[target_index]] < min_detected) {
      return(integer())
    }
    gene_row <- gene_positions[[target_index]]
    candidates <- integer()
    if (!is.na(gene_row)) {
      candidates <- sparse_candidate_union(
        peaks2gene_rows@p,
        peaks2gene_rows@j,
        domain_values,
        gate_rows@p,
        gate_rows@j,
        gate_values,
        gate_row_of_region,
        gene_row,
        n_reg
      )
    }
    self <- self_of[[target_index]]
    if (!is.na(self)) {
      candidates <- setdiff(candidates, self)
    }
    if (min_detected > 0L) {
      candidates <- candidates[tf_detected[candidates] >= min_detected]
    }
    as.integer(candidates)
  }
  attr(gene_candidates, "batch_candidates") <- function(indices) {
    batch_sparse_candidate_unions(
      peaks2gene_rows@p,
      peaks2gene_rows@j,
      domain_values,
      gate_rows@p,
      gate_rows@j,
      gate_values,
      as.integer(gate_row_of_region),
      as.integer(gene_positions),
      as.integer(self_of),
      target_detected,
      tf_detected,
      as.integer(min_detected),
      as.integer(indices),
      as.integer(n_reg)
    )
  }
  gene_candidates
}

candidate_crossprod_compatible <- function() {
  delta <- 2^-27
  design <- matrix(rep(c(-1, 1 + delta), 7L), nrow = 2L)
  response <- Matrix::sparseMatrix(
    i = c(1L, 2L, 1L, 2L),
    j = c(1L, 1L, 2L, 2L),
    x = rep(c(1, 1 - delta), 2L),
    dims = c(2L, 2L)
  )
  all(as.matrix(Matrix::crossprod(design, response)) == 0)
}

fit_layered_shared_design <- function(
  design,
  response,
  response_names,
  candidate_function,
  endpoint,
  settings,
  checkpoint_root = NULL,
  gram = NULL
) {
  if (!length(response_names) || !ncol(design)) {
    edges <- data.frame(
      feature = character(),
      target = character(),
      standardized_beta = numeric(),
      deletion_delta_bic = numeric(),
      stringsAsFactors = FALSE
    )
    accounting <- if (length(response_names)) {
      data.frame(
        endpoint = endpoint,
        target = response_names,
        n_candidates = integer(length(response_names)),
        n_selected = integer(length(response_names)),
        rss = rep(NA_real_, length(response_names)),
        bic = rep(NA_real_, length(response_names)),
        status = "no_variable_candidate",
        stringsAsFactors = FALSE
      )
    } else {
      empty_shared_accounting()
    }
    return(list(edges = edges, accounting = accounting))
  }
  n_obs <- nrow(design)
  if (is.null(gram)) {
    gram <- crossprod(design)
  }
  response_stats <- layered_response_statistics(response, n_obs)
  chunk_size <- as.integer(settings$response_chunk)
  chunk_starts <- seq.int(1L, length(response_names), by = chunk_size)
  part_root <- gsub("-", "_", tolower(endpoint))
  use_candidate_crossprod <- (identical(endpoint, "TF-region") ||
    identical(endpoint, "TF-gene")) &&
    is.matrix(design) &&
    is.double(design) &&
    methods::is(response, "dgCMatrix") &&
    nrow(response) == n_obs &&
    all(is.finite(design)) &&
    candidate_crossprod_compatible()
  design_t <- if (use_candidate_crossprod) t(design) else NULL
  batch_cand_fn <- attr(candidate_function, "batch_candidates", exact = TRUE)
  chunk_results <- layered_lapply(
    seq_along(chunk_starts),
    function(chunk_index) {
      first <- chunk_starts[[chunk_index]]
      last <- min(length(response_names), first + chunk_size - 1L)
      indices <- first:last
      cache_path <- layered_checkpoint(
        checkpoint_root,
        paste0(part_root, "_parts"),
        sprintf("chunk_%06d_%06d.rds", first, last)
      )
      if (!is.null(cache_path) && file.exists(cache_path)) {
        return(readRDS(cache_path))
      }
      variable <- response_stats$variable[indices]
      scales <- response_stats$scales[indices]
      candidates <- if (!is.null(batch_cand_fn)) {
        batch_cand_fn(indices)
      } else {
        lapply(indices, candidate_function)
      }
      if (use_candidate_crossprod) {
        xty <- sparse_candidate_crossprod(
          design,
          response@p,
          response@i,
          response@x,
          indices,
          candidates,
          scales,
          variable,
          design_t
        )
      } else {
        response_block <- if (methods::is(response, "dgCMatrix")) {
          column_compressed_block(response, indices)
        } else {
          response[, indices, drop = FALSE]
        }
        xty <- as.matrix(Matrix::crossprod(design, response_block))
        if (any(variable)) {
          xty[, variable] <- sweep(
            xty[, variable, drop = FALSE],
            2L,
            scales[variable],
            "/"
          )
        }
        if (any(!variable)) xty[, !variable] <- 0
      }
      if (isTRUE(settings$exclude_response_alias)) {
        candidates <- filter_affine_aliases_cpp(
          xty,
          candidates,
          as.integer(n_obs),
          1e-10
        )
      }
      ebic_val <- if (is.null(settings$ebic_gamma)) {
        0
      } else {
        as.numeric(settings$ebic_gamma)
      }
      fit <- inferCSN::fit_greedy_l0_batch(
        gram = gram,
        xty = xty,
        response_ss = ifelse(variable, n_obs - 1, 0),
        candidates = candidates,
        n_obs = n_obs,
        max_support_size = settings$max_support_size,
        min_improvement = settings$min_improvement,
        cores = 1L,
        ebic_gamma = ebic_val
      )
      edge_table <- if (length(fit$predictor_index)) {
        data.frame(
          feature = colnames(design)[fit$predictor_index],
          target = response_names[indices][fit$target_index],
          standardized_beta = as.numeric(fit$standardized_beta),
          deletion_delta_bic = as.numeric(fit$deletion_delta_bic),
          stringsAsFactors = FALSE
        )
      } else {
        data.frame(
          feature = character(),
          target = character(),
          standardized_beta = numeric(),
          deletion_delta_bic = numeric(),
          stringsAsFactors = FALSE
        )
      }
      accounting <- data.frame(
        endpoint = endpoint,
        target = response_names[indices],
        n_candidates = as.integer(fit$candidate_size),
        n_selected = as.integer(fit$support_size),
        rss = as.numeric(fit$rss),
        bic = as.numeric(fit$bic),
        status = as.character(fit$status),
        stringsAsFactors = FALSE
      )
      result <- list(edges = edge_table, accounting = accounting)
      if (!is.null(cache_path)) {
        dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
        saveRDS(result, cache_path)
      }
      result
    },
    cores = settings$cores
  )
  failures <- vapply(
    chunk_results,
    function(x) is.null(x$edges),
    logical(1)
  )
  if (any(failures)) {
    log_message(
      "Layered fit failed for {sum(failures)} {endpoint} chunk(s)",
      message_type = "error"
    )
  }
  edges <- layered_rbind(
    lapply(chunk_results, `[[`, "edges"),
    function() empty_tf_gene_edges()
  )
  accounting <- layered_rbind(
    lapply(chunk_results, `[[`, "accounting"),
    empty_shared_accounting
  )
  list(edges = edges, accounting = accounting)
}

fit_layered_region_gene <- function(
  peak_by_cell,
  gene_by_cell,
  features,
  peaks2gene,
  settings,
  checkpoint_root = NULL
) {
  n_obs <- ncol(gene_by_cell)
  n_features <- length(features)
  if (n_features == 0L) {
    return(list(
      edges = empty_region_gene_edges(),
      accounting = empty_region_gene_accounting()
    ))
  }
  peak_rows <- row_compressed_matrix(peak_by_cell)
  domain_rows <- row_compressed_matrix(peaks2gene)
  gene_rows <- row_compressed_matrix(gene_by_cell)
  peak_means <- as.numeric(Matrix::rowSums(peak_by_cell)) / n_obs
  peak_centered_ss <- pmax(
    0,
    as.numeric(Matrix::rowSums(peak_by_cell^2)) - n_obs * peak_means^2
  )
  peak_scales <- sqrt(peak_centered_ss / (n_obs - 1L))
  peak_variable <- is.finite(peak_scales) & peak_scales > 0
  peak_names <- rownames(peak_by_cell)
  domain_to_peak_row <- match(colnames(peaks2gene), peak_names)
  genes_to_domain_row <- match(features, rownames(peaks2gene))
  genes_to_gene_row <- match(features, rownames(gene_by_cell))
  ebic_val <- if (is.null(settings$ebic_gamma)) {
    0
  } else {
    as.numeric(settings$ebic_gamma)
  }
  max_batch_peaks <- if (is.null(settings$region_gene_max_peaks)) {
    256L
  } else {
    as.integer(settings$region_gene_max_peaks)
  }

  use_cpp_csr <- methods::is(peak_rows, "dgRMatrix") &&
    methods::is(gene_rows, "dgRMatrix")
  if (methods::is(domain_rows, "dgRMatrix")) {
    cand_info <- batch_region_gene_candidates(
      domain_rows@p,
      domain_rows@j,
      domain_rows@x,
      as.integer(domain_to_peak_row),
      as.integer(genes_to_domain_row),
      peak_variable
    )
    all_cands <- cand_info$cands
    all_status <- cand_info$status
    all_ncand <- cand_info$ncand
    first_peak <- cand_info$first_peak
    last_peak <- cand_info$last_peak
  } else {
    all_cands <- vector("list", n_features)
    all_status <- rep("no_domain_peak", n_features)
    all_ncand <- integer(n_features)
    first_peak <- rep.int(NA_integer_, n_features)
    last_peak <- rep.int(NA_integer_, n_features)
    for (t_idx in seq_len(n_features)) {
      domain_row <- genes_to_domain_row[[t_idx]]
      if (is.na(domain_row)) {
        next
      }
      rows <- domain_to_peak_row[row_compressed_nonzero(
        domain_rows,
        domain_row
      )]
      rows <- rows[!is.na(rows)]
      if (!length(rows)) {
        next
      }
      var_rows <- rows[peak_variable[rows]]
      if (!length(var_rows)) {
        all_status[[t_idx]] <- "no_variable_domain_peak"
        next
      }
      var_rows <- sort(unique(var_rows))
      all_cands[[t_idx]] <- var_rows
      all_ncand[[t_idx]] <- length(var_rows)
      first_peak[[t_idx]] <- var_rows[[1L]]
      last_peak[[t_idx]] <- var_rows[[length(var_rows)]]
    }
  }

  feature_order <- order(
    is.na(first_peak),
    first_peak,
    last_peak,
    seq_len(n_features)
  )
  target_chunk <- if (is.null(settings$target_chunk)) {
    256L
  } else {
    as.integer(settings$target_chunk)
  }
  target_chunk <- max(1L, min(n_features, target_chunk))
  task_starts <- seq.int(1L, n_features, by = target_chunk)

  fit_batch <- function(ord_positions) {
    indices <- feature_order[ord_positions]
    m <- length(indices)
    batch_started <- proc.time()[["elapsed"]]
    cand_list <- all_cands[indices]
    status_vec <- all_status[indices]
    n_cand_vec <- all_ncand[indices]
    n_sel_vec <- integer(m)

    non_empty <- which(n_cand_vec > 0L)
    if (!length(non_empty)) {
      elapsed <- (proc.time()[["elapsed"]] - batch_started) / m
      return(list(
        edges = empty_region_gene_edges(),
        accounting = list2DF(list(
          endpoint = rep.int("region-gene", m),
          target = features[indices],
          n_candidates = n_cand_vec,
          n_selected = n_sel_vec,
          status = status_vec,
          seconds = rep(elapsed, m)
        ))
      ))
    }

    sub_batches <- list()
    cur_pos <- integer()
    cur_peaks <- integer()
    cur_max_peak <- -1L
    for (pos in non_empty) {
      p_rows <- cand_list[[pos]]
      if (length(cur_pos) > 0L) {
        overlaps <- p_rows[[1L]] <= cur_max_peak
        if (overlaps) {
          merged_peaks <- sort(unique(c(cur_peaks, p_rows)))
          if (length(merged_peaks) <= max_batch_peaks) {
            cur_pos <- c(cur_pos, pos)
            cur_peaks <- merged_peaks
            cur_max_peak <- max(cur_max_peak, p_rows[[length(p_rows)]])
            next
          }
        }
        sub_batches[[length(sub_batches) + 1L]] <- list(
          pos = cur_pos,
          peaks = cur_peaks
        )
      }
      cur_pos <- pos
      cur_peaks <- p_rows
      cur_max_peak <- p_rows[[length(p_rows)]]
    }
    if (length(cur_pos) > 0L) {
      sub_batches[[length(sub_batches) + 1L]] <- list(
        pos = cur_pos,
        peaks = cur_peaks
      )
    }

    edge_parts <- vector("list", length(sub_batches))
    for (b_idx in seq_along(sub_batches)) {
      sb <- sub_batches[[b_idx]]
      sb_pos <- sb$pos
      u_peaks <- sb$peaks
      y_rows <- genes_to_gene_row[indices[sb_pos]]
      if (use_cpp_csr) {
        y_st <- csr_row_stats(
          gene_rows@p,
          gene_rows@x,
          as.integer(y_rows),
          as.integer(n_obs)
        )
        y_means <- y_st$means
        y_scales <- y_st$scales
        y_valid <- y_st$valid
      } else {
        y_block <- row_compressed_block(gene_rows, y_rows)
        y_means <- as.numeric(Matrix::colSums(y_block)) / n_obs
        y_ss_c <- pmax(
          0,
          as.numeric(Matrix::colSums(y_block^2)) - n_obs * y_means^2
        )
        y_scales <- sqrt(y_ss_c / (n_obs - 1L))
        y_valid <- is.finite(y_scales) & y_scales > 0
      }
      if (any(!y_valid)) {
        status_vec[sb_pos[!y_valid]] <- "constant_response"
      }
      valid_local <- which(y_valid)
      if (!length(valid_local)) {
        next
      }

      valid_pos <- sb_pos[valid_local]
      if (length(valid_local) < length(sb_pos)) {
        u_peaks <- sort(unique(unlist(cand_list[valid_pos], use.names = FALSE)))
      }
      u_means <- peak_means[u_peaks]
      u_scales <- peak_scales[u_peaks]
      if (use_cpp_csr) {
        gx <- sparse_region_gene_gram_xty(
          peak_rows@p,
          peak_rows@j,
          peak_rows@x,
          gene_rows@p,
          gene_rows@j,
          gene_rows@x,
          as.integer(u_peaks),
          as.integer(y_rows[valid_local]),
          u_means,
          u_scales,
          y_means[valid_local],
          y_scales[valid_local],
          as.integer(n_obs)
        )
        gram <- gx$gram
        xty <- gx$xty
      } else {
        peak_block <- row_compressed_block(peak_rows, u_peaks)
        raw_gram <- as.matrix(Matrix::crossprod(peak_block))
        gram <- (raw_gram - n_obs * tcrossprod(u_means)) / tcrossprod(u_scales)
        gram <- (gram + t(gram)) / 2
        diag(gram) <- n_obs - 1
        y_sub <- y_block[, valid_local, drop = FALSE]
        raw_xty <- as.matrix(Matrix::crossprod(peak_block, y_sub))
        xty <- (raw_xty - n_obs * tcrossprod(u_means, y_means[valid_local])) /
          tcrossprod(u_scales, y_scales[valid_local])
      }
      mapped_cands <- lapply(valid_pos, function(p_i) {
        match(cand_list[[p_i]], u_peaks)
      })

      fit <- inferCSN::fit_greedy_l0_batch(
        gram = gram,
        xty = xty,
        response_ss = rep(n_obs - 1, length(valid_pos)),
        candidates = mapped_cands,
        n_obs = n_obs,
        max_support_size = settings$max_support_size,
        min_improvement = settings$min_improvement,
        cores = 1L,
        ebic_gamma = ebic_val
      )
      status_vec[valid_pos] <- as.character(fit$status)
      n_sel_vec[valid_pos] <- as.integer(fit$support_size)
      if (length(fit$predictor_index)) {
        edge_parts[[b_idx]] <- list2DF(list(
          region = peak_names[u_peaks[fit$predictor_index]],
          target = features[indices[valid_pos[fit$target_index]]],
          standardized_beta = as.numeric(fit$standardized_beta),
          deletion_delta_bic = as.numeric(fit$deletion_delta_bic)
        ))
      }
    }

    elapsed <- (proc.time()[["elapsed"]] - batch_started) / m
    list(
      edges = layered_rbind(edge_parts, empty_region_gene_edges),
      accounting = list2DF(list(
        endpoint = rep.int("region-gene", m),
        target = features[indices],
        n_candidates = n_cand_vec,
        n_selected = n_sel_vec,
        status = status_vec,
        seconds = rep(elapsed, m)
      ))
    )
  }

  chunk_results <- layered_lapply(
    seq_along(task_starts),
    function(task_index) {
      first <- task_starts[[task_index]]
      last <- min(n_features, first + target_chunk - 1L)
      cache_path <- layered_checkpoint(
        checkpoint_root,
        "region_gene_parts",
        sprintf("chunk_%06d_%06d.rds", first, last)
      )
      if (!is.null(cache_path) && file.exists(cache_path)) {
        return(readRDS(cache_path))
      }
      res <- fit_batch(first:last)
      if (!is.null(cache_path)) {
        dir.create(dirname(cache_path), recursive = TRUE, showWarnings = FALSE)
        saveRDS(res, cache_path)
      }
      res
    },
    cores = settings$cores
  )

  failures <- vapply(
    chunk_results,
    function(x) is.null(x) || is.null(x$accounting),
    logical(1)
  )
  if (any(failures)) {
    log_message(
      "Layered region-gene fit failed for {sum(failures)} chunk(s)",
      message_type = "error"
    )
  }
  edges_out <- layered_rbind(
    lapply(chunk_results, `[[`, "edges"),
    empty_region_gene_edges
  )
  if (nrow(edges_out) > 1L) {
    edges_out <- edges_out[
      order(match(edges_out$target, features)),
      ,
      drop = FALSE
    ]
    rownames(edges_out) <- NULL
  }
  acc_out <- layered_rbind(
    lapply(chunk_results, `[[`, "accounting"),
    empty_region_gene_accounting
  )
  acc_out <- acc_out[match(features, acc_out$target), , drop = FALSE]
  rownames(acc_out) <- NULL
  list(
    edges = edges_out,
    accounting = acc_out
  )
}

layered_inputs <- function(
  object,
  cell_group,
  cells,
  regulators,
  targets,
  min_peak_cells,
  upstream,
  downstream,
  tf_region_scope,
  renormalize,
  sort_regulators,
  verbose
) {
  params <- Params(object)
  rna_assay <- params$rna_assay
  peak_assay <- params$peak_assay
  if (is.null(peak_assay)) {
    log_message(
      "A layered multi-omic fit requires a chromatin accessibility assay",
      message_type = "error"
    )
  }
  check_layered_assay_layers(
    object,
    c(rna_assay, peak_assay),
    layers = if (isTRUE(renormalize)) c("data", "counts") else "data"
  )
  catalogue <- if (is.null(cell_group)) {
    NULL
  } else {
    get_attribute(object, celltypes = cell_group, attribute = "cells")
  }
  selected <- if (is.null(cells)) catalogue else as.character(cells)
  if (is.null(selected) || !length(selected)) {
    log_message("No cells selected for the layered fit", message_type = "error")
  }
  if (!is.null(catalogue)) {
    outside <- setdiff(selected, catalogue)
    if (length(outside)) {
      log_message(
        "Selected cells are not part of the '{cell_group}' catalogue: {paste(utils::head(outside, 3L), collapse = \", \")}",
        message_type = "error"
      )
    }
  }
  if (isTRUE(renormalize)) {
    thisutils::log_message(
      "Re-normalizing RNA and chromatin for the selected cells",
      verbose = verbose
    )
    object <- subset(object, cells = selected)
    object <- Seurat::NormalizeData(object, assay = rna_assay, verbose = FALSE)
    object <- Signac::RunTFIDF(object, assay = peak_assay, verbose = FALSE)
  }
  gene_layer <- get_layer_data(object, assay = rna_assay, layer = "data")
  peak_layer <- get_layer_data(object, assay = peak_assay, layer = "data")
  peaks_requested <- get_attribute(
    object,
    celltypes = cell_group,
    attribute = "peaks"
  )
  if (is.null(peaks_requested)) {
    peaks_requested <- rownames(peak_layer)
  }
  targets_requested <- targets
  if (is.null(targets_requested)) {
    targets_requested <- get_attribute(
      object,
      celltypes = cell_group,
      attribute = "genes"
    )
  }
  if (is.null(targets_requested)) {
    targets_requested <- rownames(gene_layer)
  }
  regulators_requested <- regulators
  if (is.null(regulators_requested)) {
    regulators_requested <- get_attribute(object, attribute = "tfs")
  }
  gene_by_cell <- gene_layer[, selected, drop = FALSE]
  peak_by_cell <- peak_layer[peaks_requested, selected, drop = FALSE]
  gene_annotation <- get_peak_annotation(object, peak_assay)
  features <- sort(unique(intersect(
    intersect(unique(gene_annotation$gene_name), targets_requested),
    rownames(gene_by_cell)
  )))
  regulators <- intersect(regulators_requested, rownames(gene_by_cell))
  if (isTRUE(sort_regulators)) {
    regulators <- sort(regulators)
  }
  if (!length(features) || !length(regulators)) {
    log_message(
      "The layered fit requires both target genes and transcription factors",
      message_type = "error"
    )
  }
  regions <- NetworkRegions(object)
  peaks2motif <- regions@motifs@data[peaks_requested, , drop = FALSE]
  motif2tf <- regions@motifs2tfs[, regulators, drop = FALSE]
  peak_ranges <- parse_peak_ranges(peaks_requested)
  names(peak_ranges) <- peaks_requested
  thisutils::log_message(
    "Selecting candidate regulatory regions near ",
    length(features),
    " genes",
    verbose = verbose
  )
  peaks_near_gene <- find_peaks_near_genes(
    peaks = peak_ranges,
    method = "Signac",
    genes = gene_annotation[
      gene_annotation$gene_name %in% features,
      ,
      drop = FALSE
    ],
    upstream = upstream,
    downstream = downstream,
    only_tss = FALSE
  )
  peaks2gene <- collapse_peak_gene_domains(peaks_near_gene)
  observed <- Matrix::rowSums(peak_by_cell != 0) >= min_peak_cells
  domain_peak <- Matrix::colSums(peaks2gene != 0) > 0 &
    observed[colnames(peaks2gene)]
  peaks2gene <- peaks2gene[, domain_peak, drop = FALSE]
  domain_peak_names <- as.character(colnames(peaks2gene))
  all_peak_by_cell <- peak_by_cell
  peak_by_cell <- peak_by_cell[domain_peak_names, , drop = FALSE]
  motif_peak <- Matrix::rowSums(
    peaks2motif[domain_peak_names, , drop = FALSE] != 0
  ) >
    0
  tf_region_names <- if (identical(tf_region_scope, "domain_peaks")) {
    domain_peak_names[motif_peak]
  } else {
    peaks_requested[observed & Matrix::rowSums(peaks2motif != 0) > 0]
  }
  motif_use <- intersect(colnames(peaks2motif), rownames(motif2tf))
  peak_tf_gate <- peaks2motif[tf_region_names, motif_use, drop = FALSE] %*%
    motif2tf[motif_use, regulators, drop = FALSE]
  peak_tf_gate[is.na(peak_tf_gate)] <- 0
  peak_tf_gate[peak_tf_gate < 0] <- 0
  peak_tf_gate <- methods::as(peak_tf_gate, "generalMatrix")
  if (!identical(tf_region_scope, "domain_peaks")) {
    keep <- Matrix::rowSums(peak_tf_gate != 0) > 0
    tf_region_names <- tf_region_names[keep]
    peak_tf_gate <- peak_tf_gate[tf_region_names, , drop = FALSE]
  }
  thisutils::log_message(
    "Layered fit input: ",
    length(selected),
    " cells, ",
    length(features),
    " target genes, ",
    length(regulators),
    " transcription factors, ",
    length(tf_region_names),
    " candidate regions",
    verbose = verbose
  )
  list(
    object = object,
    cells = selected,
    features = features,
    regulators = regulators,
    gene_by_cell = gene_by_cell,
    peak_by_cell = peak_by_cell,
    all_peak_by_cell = all_peak_by_cell,
    peaks2gene = peaks2gene,
    peak_tf_gate = peak_tf_gate,
    tf_region_names = tf_region_names
  )
}

fit_layered_core <- function(inputs, settings) {
  gene_by_cell <- inputs$gene_by_cell
  features <- inputs$features
  regulators <- inputs$regulators
  tf_design_info <- layered_standardize_design(
    Matrix::t(gene_by_cell[regulators, , drop = FALSE])
  )
  tf_design <- tf_design_info$matrix
  regulators <- colnames(tf_design)
  peak_tf_gate <- inputs$peak_tf_gate[, regulators, drop = FALSE]
  gate_rows <- row_compressed_matrix(peak_tf_gate)
  tf_gram <- crossprod(tf_design)
  tf_gene_candidate <- layered_candidate_functions(
    gene_by_cell = gene_by_cell,
    peaks2gene = inputs$peaks2gene,
    peak_tf_gate = peak_tf_gate,
    features = features,
    regulators = regulators,
    min_detected = settings$min_detected,
    endpoint = "tf_gene",
    gate_rows = gate_rows
  )
  tf_region_candidate <- layered_candidate_functions(
    gene_by_cell = gene_by_cell,
    peaks2gene = inputs$peaks2gene,
    peak_tf_gate = peak_tf_gate,
    features = features,
    regulators = regulators,
    min_detected = settings$min_detected,
    endpoint = "tf_region",
    gate_rows = gate_rows
  )
  t_tfg0 <- proc.time()[["elapsed"]]
  thisutils::log_message(
    "Fitting the TF-gene layer",
    verbose = settings$verbose
  )
  tf_gene <- fit_layered_shared_design(
    tf_design,
    Matrix::t(gene_by_cell[features, , drop = FALSE]),
    features,
    tf_gene_candidate,
    "TF-gene",
    settings,
    settings$checkpoint_dir,
    gram = tf_gram
  )
  t_tfg <- proc.time()[["elapsed"]] - t_tfg0
  names(tf_gene$edges)[names(tf_gene$edges) == "feature"] <- "regulator"
  t_tfr0 <- proc.time()[["elapsed"]]
  thisutils::log_message(
    "Fitting the TF-region layer",
    verbose = settings$verbose
  )
  tf_region <- fit_layered_shared_design(
    tf_design,
    Matrix::t(inputs$all_peak_by_cell[inputs$tf_region_names, , drop = FALSE]),
    inputs$tf_region_names,
    tf_region_candidate,
    "TF-region",
    settings,
    settings$checkpoint_dir,
    gram = tf_gram
  )
  t_tfr <- proc.time()[["elapsed"]] - t_tfr0
  names(tf_region$edges)[names(tf_region$edges) == "feature"] <- "regulator"
  names(tf_region$edges)[names(tf_region$edges) == "target"] <- "region"
  names(tf_region$accounting)[
    names(tf_region$accounting) == "target"
  ] <- "region"
  t_rg0 <- proc.time()[["elapsed"]]
  thisutils::log_message(
    "Fitting the region-gene layer",
    verbose = settings$verbose
  )
  region_gene <- fit_layered_region_gene(
    inputs$peak_by_cell,
    gene_by_cell,
    features,
    inputs$peaks2gene,
    settings,
    settings$checkpoint_dir
  )
  t_rg <- proc.time()[["elapsed"]] - t_rg0
  tf_gene$edges$weight <- network_ordinal_weight(
    sign(tf_gene$edges$standardized_beta),
    tf_gene$edges$deletion_delta_bic
  )
  tf_region$edges$weight <- network_ordinal_weight(
    sign(tf_region$edges$standardized_beta),
    tf_region$edges$deletion_delta_bic
  )
  region_gene$edges$weight <- network_ordinal_weight(
    sign(region_gene$edges$standardized_beta),
    region_gene$edges$deletion_delta_bic
  )
  t_ch0 <- proc.time()[["elapsed"]]
  thisutils::log_message(
    "Assembling factorized chains",
    verbose = settings$verbose
  )
  chains <- factorized_chain_support(
    tf_region$edges,
    region_gene$edges,
    tf_gene$edges
  )
  mediated <- strongest_mediated_projection(chains)
  t_ch <- proc.time()[["elapsed"]] - t_ch0
  list(
    tf_gene = tf_gene$edges,
    tf_region = tf_region$edges,
    region_gene = region_gene$edges,
    triplets = chains,
    mediated_tf_gene = mediated,
    accounting = list(
      tf_gene = tf_gene$accounting,
      tf_region = tf_region$accounting,
      region_gene = region_gene$accounting
    ),
    timings = c(
      tf_gene = t_tfg,
      tf_region = t_tfr,
      region_gene = t_rg,
      chains = t_ch
    ),
    summary = data.frame(
      endpoint = c(
        "TF-gene",
        "TF-region",
        "region-gene",
        "factorized-chain",
        "mediated-TF-gene"
      ),
      selected = c(
        nrow(tf_gene$edges),
        nrow(tf_region$edges),
        nrow(region_gene$edges),
        nrow(chains),
        nrow(mediated)
      ),
      stringsAsFactors = FALSE
    )
  )
}

layered_store <- function(object, fit, network_name, cell_group, settings) {
  entry <- function(coefficients, metrics, regulators, targets, endpoint) {
    parameters <- settings
    parameters$endpoint <- endpoint
    methods::new(
      "Network",
      params = parameters,
      regulators = as.character(regulators),
      targets = as.character(targets),
      metrics = as.data.frame(metrics),
      coefficients = as.data.frame(coefficients),
      network = as.data.frame(coefficients)
    )
  }
  layers <- list(
    tf_gene = list(
      edges = fit$tf_gene,
      accounting = fit$accounting$tf_gene,
      regulators = unique(fit$tf_gene$regulator),
      targets = unique(fit$tf_gene$target)
    ),
    tf_region = list(
      edges = fit$tf_region,
      accounting = fit$accounting$tf_region,
      regulators = unique(fit$tf_region$regulator),
      targets = unique(fit$tf_region$region)
    ),
    region_gene = list(
      edges = fit$region_gene,
      accounting = fit$accounting$region_gene,
      regulators = unique(fit$region_gene$region),
      targets = unique(fit$region_gene$target)
    )
  )
  for (layer in names(layers)) {
    value <- layers[[layer]]
    layer_name <- paste0(network_name, "_", layer)
    network <- entry(
      value$edges,
      value$accounting,
      value$regulators,
      value$targets,
      layer_name
    )
    object <- csn_set_network_entry(
      object,
      network = layer_name,
      celltype = cell_group,
      value = network
    )
  }
  object
}

#' Fit a layered multi-omic gene regulatory network
#'
#' Fits the layered multiCSN model on single-cell multiome data: a
#' transcription-factor-to-gene layer, a transcription-factor-to-region layer and
#' a region-to-gene layer, each solved as independent per-target Greedy-l0
#' problems, followed by the factorized chain projection that links the three
#' layers. By default only the selected cells are used and the expression layers
#' stored in the object are taken as-is.
#'
#' A typical workflow is [prepare_candidates()] followed by
#' `fit_layered_network(object, cell_group = "state", output_dir = "out")`.
#' Two presets cover the common designs: `"state"` fits cell states that
#' share one normalization, and `"timepoint"` re-normalizes each group,
#' requires every target and TF to be detected in 20 cells and drops affine
#' response aliases. Arguments supplied explicitly override the preset.
#'
#' @md
#' @param object A Seurat object with chromatin accessibility and gene expression
#'   assays plus the multiCSN state (see [initiate_object()]).
#' @param cell_group Catalogue key (cell type, state or timepoint) used to select
#'   cells, peaks and target genes.
#' @param preset Default settings for `min_detected`,
#'   `tf_region_scope`, `exclude_response_alias`, `renormalize`
#'   and `sort_regulators`: `"state"` or `"timepoint"`.
#'   `NULL` keeps the individual defaults.
#' @param cells Optional character vector of exact cells to fit; when supplied the
#'   fit uses exactly these cells and validates them against `cell_group`.
#' @param regulators,targets Optional character vectors restricting the
#'   transcription factors and target genes.
#' @param min_detected Minimum number of cells in which a target gene or a
#'   transcription factor must be detected; `0` disables the filter.
#' @param min_peak_cells Minimum number of cells in which a candidate regulatory
#'   region must be detected.
#' @param upstream,downstream Window in base pairs used to assign candidate
#'   regions to genes.
#' @param tf_region_scope Candidate regions of the TF-region layer:
#'   `"motif_peaks"` fits every motif-carrying accessible region, while
#'   `"domain_peaks"` restricts the layer to regions inside gene domains.
#' @param exclude_response_alias Drop candidates whose standardized cross-product
#'   with the response is an affine alias (|r| >= 1 - 1e-10).
#' @param renormalize Re-normalize RNA counts and re-run TF-IDF on the selected
#'   cells before fitting.
#' @param response_chunk Number of responses fitted per task in the shared-design layers.
#' @param target_chunk Number of region-gene targets fitted per task; larger values
#'   amortise the fork cost of the parallel backend.
#' @param max_support_size,min_improvement Greedy-l0 stopping rules forwarded to
#'   `inferCSN::fit_greedy_l0_batch()`.
#' @param ebic_gamma Non-negative extended BIC penalty weight for each layer.
#'   Zero uses standard BIC.
#' @param sort_regulators Sort the transcription factors before fitting.
#' @param cores Number of workers used per chunk (fork on Unix, PSOCK on Windows).
#' @param checkpoint_dir Optional directory storing per-chunk checkpoints so an
#'   interrupted fit can resume. Existing checkpoints are reused only when the
#'   selected inputs and fitting settings match. A SHA-256 identity is computed
#'   when checkpointing is enabled; `NULL` keeps everything in memory.
#' @param store Store the three layers as `Network` entries in the returned
#'   object.
#' @param network_name Name of the stored network entries.
#' @param output_dir Optional directory receiving the endpoint tables (see
#'   [write_network_endpoints()]). The tables are written to a
#'   temporary sibling directory and published only after the fit completes. Use
#'   `checkpoint_dir` to retain resumable checkpoints. An existing
#'   `output_dir` is never overwritten.
#' @param format File format of `output_dir`.
#' @param verbose Print progress messages.
#' @return A list with `tf_gene`, `tf_region`, `region_gene`,
#'   `triplets`, `mediated_tf_gene`, `accounting`, `summary`,
#'   `settings`, `cells` and, when `store = TRUE`, `object`.
#'   With `output_dir` the list is returned invisibly and also holds the
#'   written `paths`.
#' @export
fit_layered_network <- function(
  object,
  cell_group = NULL,
  cells = NULL,
  regulators = NULL,
  targets = NULL,
  min_detected = 0L,
  min_peak_cells = 3L,
  upstream = 1e5,
  downstream = 0L,
  tf_region_scope = c("motif_peaks", "domain_peaks"),
  exclude_response_alias = FALSE,
  renormalize = FALSE,
  response_chunk = 1024L,
  target_chunk = 256L,
  max_support_size = NULL,
  min_improvement = 1e-10,
  sort_regulators = FALSE,
  cores = 1L,
  checkpoint_dir = NULL,
  store = FALSE,
  network_name = "multiCSN",
  verbose = TRUE,
  preset = NULL,
  output_dir = NULL,
  format = c("tsv", "csv", "tsv.gz", "csv.gz"),
  ebic_gamma = 0
) {
  format <- match.arg(format)
  if (
    !is.numeric(ebic_gamma) ||
      length(ebic_gamma) != 1L ||
      !is.finite(ebic_gamma) ||
      ebic_gamma < 0
  ) {
    log_message(
      "{.arg ebic_gamma} must be a finite non-negative number",
      message_type = "error"
    )
  }
  if (!is.null(preset)) {
    supplied <- names(match.call())[-1L]
    defaults <- layered_preset(preset)
    for (name in setdiff(names(defaults), supplied)) {
      assign(name, defaults[[name]])
    }
  }
  tf_region_scope <- match.arg(tf_region_scope)
  min_detected <- as.integer(min_detected)
  min_peak_cells <- as.integer(min_peak_cells)
  response_chunk <- as.integer(response_chunk)
  target_chunk <- as.integer(target_chunk)
  cores <- as.integer(cores)
  if (is.na(min_detected) || min_detected < 0L) {
    log_message(
      "{.arg min_detected} must be a non-negative integer",
      message_type = "error"
    )
  }
  if (is.na(min_peak_cells) || min_peak_cells < 1L) {
    log_message(
      "{.arg min_peak_cells} must be a positive integer",
      message_type = "error"
    )
  }
  if (is.na(response_chunk) || response_chunk < 1L) {
    log_message(
      "{.arg response_chunk} must be a positive integer",
      message_type = "error"
    )
  }
  if (length(target_chunk) != 1L || is.na(target_chunk) || target_chunk < 1L) {
    log_message(
      "{.arg target_chunk} must be a positive integer",
      message_type = "error"
    )
  }
  if (is.na(cores) || cores < 1L) {
    log_message(
      "{.arg cores} must be a positive integer",
      message_type = "error"
    )
  }
  settings <- list(
    cell_group = cell_group,
    min_detected = min_detected,
    min_peak_cells = min_peak_cells,
    upstream = upstream,
    downstream = downstream,
    tf_region_scope = tf_region_scope,
    exclude_response_alias = isTRUE(exclude_response_alias),
    renormalize = isTRUE(renormalize),
    response_chunk = response_chunk,
    target_chunk = target_chunk,
    max_support_size = max_support_size,
    min_improvement = min_improvement,
    ebic_gamma = as.numeric(ebic_gamma),
    sort_regulators = isTRUE(sort_regulators),
    cores = cores,
    checkpoint_dir = checkpoint_dir,
    verbose = isTRUE(verbose)
  )
  if (!is.null(output_dir)) {
    output_dir <- normalizePath(output_dir, mustWork = FALSE)
    if (file.exists(output_dir)) {
      log_message(
        "Output exists and will not be overwritten: {.file {output_dir}}",
        message_type = "error"
      )
    }
  }
  inputs <- layered_inputs(
    object = object,
    cell_group = cell_group,
    cells = cells,
    regulators = regulators,
    targets = targets,
    min_peak_cells = min_peak_cells,
    upstream = upstream,
    downstream = downstream,
    tf_region_scope = tf_region_scope,
    renormalize = renormalize,
    sort_regulators = sort_regulators,
    verbose = verbose
  )
  layered_prepare_checkpoint(checkpoint_dir, inputs, settings)
  fit <- fit_layered_core(inputs, settings)
  result <- c(
    fit,
    list(
      settings = settings,
      cells = inputs$cells,
      targets = inputs$features,
      regulators = inputs$regulators
    )
  )
  if (isTRUE(store)) {
    result$object <- layered_store(
      inputs$object,
      fit,
      network_name,
      cell_group,
      settings
    )
  }
  if (!is.null(output_dir)) {
    dir.create(dirname(output_dir), recursive = TRUE, showWarnings = FALSE)
    tables <- tempfile(".network-tables-", tmpdir = dirname(output_dir))
    if (!dir.create(tables)) {
      log_message(
        "Could not create a staging directory for {.file {output_dir}}",
        message_type = "error"
      )
    }
    on.exit(unlink(tables, recursive = TRUE), add = TRUE)
    write_network_endpoints(result, tables, format = format)
    if (file.exists(output_dir) || !file.rename(tables, output_dir)) {
      log_message(
        "Could not publish the network tables to {.file {output_dir}}",
        message_type = "error"
      )
    }
    result$paths <- file.path(
      output_dir,
      basename(
        network_endpoint_files(format, accounting = TRUE)
      )
    )
    thisutils::log_message(
      "Network tables written to ",
      output_dir,
      verbose = verbose
    )
    return(invisible(result))
  }
  result
}

layered_preset <- function(preset) {
  preset <- match.arg(preset, c("state", "timepoint"))
  switch(
    preset,
    state = list(
      min_detected = 0L,
      tf_region_scope = "domain_peaks",
      exclude_response_alias = FALSE,
      renormalize = FALSE,
      sort_regulators = TRUE
    ),
    timepoint = list(
      min_detected = 20L,
      tf_region_scope = "motif_peaks",
      exclude_response_alias = TRUE,
      renormalize = TRUE,
      sort_regulators = FALSE
    )
  )
}
