#' Get pseudotime information
#' @md
#' @param object The input data (matrix, Seurat, etc.)
#' @param ... Additional parameters to other functions.
#' @return Pseudotime information corresponding to cells
#' @export
get_pseudotime <- function(object, ...) {
  UseMethod("get_pseudotime")
}

#' @md
#' @param meta_data Input meta data.
#' @param embeddings Embeddings information
#' @param cluster_column The column used for slingshot.
#' @param cores Number of cores to use for parallel processing. Default is 1.
#' @param seed Random seed for reproducibility. Default is 1.
#' @param start_cluster The start cluster.
#' @param end_cluster The end cluster.
#' @param verbose Logical indicating whether to print progress messages. Default is TRUE.
#' @rdname get_pseudotime
#' @export
#' @method get_pseudotime default
get_pseudotime.default <- function(
  object,
  meta_data = NULL,
  embeddings = NULL,
  cluster_column = "cluster",
  cores = 1,
  seed = 1,
  start_cluster = NULL,
  end_cluster = NULL,
  verbose = TRUE,
  ...
) {
  if (is.null(meta_data)) {
    cells <- rownames(object)
    if (is.null(cells)) {
      cells <- paste0("cell_", rep(1:nrow(object)))
      rownames(object) <- cells
    }
    meta_data <- data.frame(
      cells = cells,
      cluster = "cluster"
    )
    rownames(meta_data) <- cells
  } else {
    if (!cluster_column %in% colnames(meta_data)) {
      meta_data$cluster <- "cluster"
    } else {
      meta_data$cluster <- meta_data[, cluster_column]
    }
  }

  check_r(
    c("slingshot", if (is.null(embeddings)) "uwot"),
    install = FALSE,
    strict = TRUE,
    verbose = FALSE
  )
  if (is.null(embeddings)) {
    withr::local_seed(seed)
    embeddings <- suppressMessages(
      get_namespace_fun("uwot", "umap")(object, n_threads = cores)
    )
  }

  thisutils::log_message("Running {.pkg slingshot}", verbose = verbose)
  pseudotime_res <- get_namespace_fun("slingshot", "slingshot")(
    embeddings,
    clusterLabels = meta_data$cluster,
    start.clus = start_cluster,
    end.clus = end_cluster
  )
  pseudotime_res <- get_namespace_fun("slingshot", "slingPseudotime")(
    pseudotime_res
  )
  pseudotime_res <- apply(
    pseudotime_res,
    2,
    function(x) {
      thisutils::normalization(x)
    }
  ) |>
    as.data.frame()
  colnames(pseudotime_res) <- paste0(
    "pseudotime_slingshot",
    1:ncol(pseudotime_res)
  )
  pseudotime_res <- cbind.data.frame(
    cluster = meta_data$cluster,
    pseudotime_res
  )

  return(pseudotime_res)
}

#' @md
#' @param layer The layer used for slingshot.
#' @param reduction The reduction used for slingshot.
#' @rdname get_pseudotime
#' @export
#' @method get_pseudotime Seurat
get_pseudotime.Seurat <- function(
  object,
  layer = "data",
  cluster_column = "cluster",
  reduction = "umap",
  start_cluster = NULL,
  end_cluster = NULL,
  ...
) {
  embeddings <- Seurat::Embeddings(object, reduction = reduction)

  result <- get_pseudotime(
    Seurat::GetAssay(object, layer = layer),
    meta_data = object@meta.data,
    embeddings = embeddings,
    cluster_column = cluster_column,
    start_cluster = start_cluster,
    end_cluster = end_cluster,
    ...
  )
  result <- result[colnames(object), ]
  object <- Seurat::AddMetaData(object, result)

  return(object)
}
