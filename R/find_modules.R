#' @include set_class.R
#' @include utils_object.R
#' @title Find TF modules in regulatory network
#'
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#'
#' @rdname find_modules
#' @export find_modules
setGeneric(
  "find_modules",
  signature = "object",
  function(object, ...) {
    standardGeneric("find_modules")
  }
)

#' @md
#' @param rsq_thresh Float indicating the \eqn{R^2} threshold on the adjusted p-value.
#' @param nvar_thresh Integer indicating the minimum number of variables in the model.
#' @param min_genes_per_module Integer indicating the minimum number of genes in a module.
#' @param verbose Print messages.
#'
#' @return A Network object.
#'
#' @rdname find_modules
#' @export
#' @method find_modules Network
setMethod(
  f = "find_modules",
  signature = "Network",
  definition = function(
    object,
    rsq_thresh = 0.1,
    nvar_thresh = 10,
    min_genes_per_module = 5,
    verbose = TRUE,
    ...
  ) {
    fit_method <- NetworkParams(object)$method

    if (!identical(fit_method, "greedy_l0")) {
      log_message(
        "find_modules() requires a greedy_l0 network, not {.val {fit_method}}",
        message_type = "error"
      )
    }

    models_use <- metrics(object) |>
      dplyr::filter(r_squared > rsq_thresh & nvariables > nvar_thresh) |>
      dplyr::pull(target) |>
      unique()

    modules <- coef(object) |>
      dplyr::filter(target %in% models_use)

    modules <- modules |>
      dplyr::filter(coefficient != 0)

    modules <- modules |>
      dplyr::group_by(target) |>
      dplyr::mutate(nvars = dplyr::n()) |>
      dplyr::group_by(target, tf) |>
      dplyr::mutate(tf_sites_per_gene = dplyr::n()) |>
      dplyr::group_by(target) |>
      dplyr::mutate(
        tf_per_gene = length(unique(tf)),
        peak_per_gene = length(unique(region))
      ) |>
      dplyr::group_by(tf) |>
      dplyr::mutate(gene_per_tf = length(unique(target))) |>
      dplyr::group_by(target, tf)

    modules <- modules |>
      dplyr::reframe(
        coefficient = sum(coefficient),
        n_regions = peak_per_gene,
        n_genes = gene_per_tf,
        n_tfs = tf_per_gene,
        regions = paste(region, collapse = ";")
      )

    modules <- modules |>
      dplyr::distinct() |>
      dplyr::arrange(tf)

    module_pos <- modules |>
      dplyr::filter(coefficient > 0) |>
      dplyr::group_by(tf) |>
      dplyr::filter(dplyr::n() > min_genes_per_module) |>
      dplyr::group_split()
    names(module_pos) <- map_chr_list(
      module_pos,
      function(x) x$tf[[1]]
    )
    module_pos <- map_list(module_pos, function(x) x$target)

    module_neg <- modules |>
      dplyr::filter(coefficient < 0) |>
      dplyr::group_by(tf) |>
      dplyr::filter(dplyr::n() > min_genes_per_module) |>
      dplyr::group_split()
    names(module_neg) <- map_chr_list(
      module_neg,
      function(x) x$tf[[1]]
    )
    module_neg <- map_list(module_neg, function(x) x$target)

    regions_pos <- modules |>
      dplyr::filter(coefficient > 0) |>
      dplyr::group_by(tf) |>
      dplyr::filter(dplyr::n() > min_genes_per_module) |>
      dplyr::group_split()
    names(regions_pos) <- map_chr_list(
      regions_pos,
      function(x) x$tf[[1]]
    )
    regions_pos <- map_list(
      regions_pos,
      function(x) {
        unlist(stringr::str_split(x$regions, ";"))
      }
    )

    regions_neg <- modules |>
      dplyr::filter(coefficient < 0) |>
      dplyr::group_by(tf) |>
      dplyr::filter(dplyr::n() > min_genes_per_module) |>
      dplyr::group_split()
    names(regions_neg) <- map_chr_list(
      regions_neg,
      function(x) x$tf[[1]]
    )
    regions_neg <- map_list(
      regions_neg,
      function(x) {
        unlist(stringr::str_split(x$regions, ";"))
      }
    )

    module_feats <- list(
      "genes_pos" = module_pos,
      "genes_neg" = module_neg,
      "regions_pos" = regions_pos,
      "regions_neg" = regions_neg
    )

    thisutils::log_message(
      "Found {.val {length(unique(modules$tf))}} TF modules",
      verbose = verbose,
      message_type = "success"
    )

    module_meta <- dplyr::select(
      modules,
      tf,
      target,
      tidyselect::everything()
    )
    object@modules@meta <- module_meta
    object@modules@features <- module_feats
    object@modules@params <- list(
      rsq_thresh = rsq_thresh,
      nvar_thresh = nvar_thresh,
      min_genes_per_module = min_genes_per_module
    )

    return(object)
  }
)

#' @md
#' @param object An object.
#' @param network Name of the network to use.
#'
#' @rdname find_modules
#' @method find_modules CSNObject
#'
#' @return A CSNObject object
#' @export
setMethod(
  f = "find_modules",
  signature = "Seurat",
  definition = function(
    object,
    network = NULL,
    rsq_thresh = 0.1,
    nvar_thresh = 10,
    min_genes_per_module = 5,
    verbose = TRUE,
    ...
  ) {
    network <- csn_resolve_network(
      object,
      network = network,
      preferred = "active",
      verbose = verbose,
      caller = "find_modules"
    )
    params <- Params(object)
    regions <- NetworkRegions(object)

    nets_active <- GetNetwork(object, network = network)
    is_dynamic <- FALSE
    if (is.list(nets_active) && length(nets_active) > 0) {
      first_net <- nets_active[[1]]
      if (
        !is.null(first_net) &&
          methods::is(first_net, "Network") &&
          identical(
            tryCatch(first_net@params$network_type, error = function(e) NULL),
            "dynamic"
          )
      ) {
        is_dynamic <- TRUE
      }
    }
    if (is_dynamic && length(nets_active) > 0) {
      cell_types <- names(nets_active)
    } else {
      cell_types <- tryCatch(
        names(csn_get_attributes(object)),
        error = function(e) NULL
      )
      if (is.null(cell_types) || length(cell_types) == 0) {
        cell_types <- csn_celltypes(object)
      }
    }
    if (is.null(cell_types) || length(cell_types) == 0) {
      log_message(
        "No cell types or states found. Check multiCSN network state and attributes",
        message_type = "error"
      )
    }

    net_obj <- GetNetwork(
      object,
      network = network,
      celltypes = cell_types
    )

    n_total <- length(cell_types)
    net_obj <- imap_list(
      net_obj,
      function(x, i) {
        ct <- cell_types[i]
        if (is.null(x)) {
          thisutils::log_message(
            "Skipping {.val {ct}} ({i}/{n_total}): no network",
            verbose = verbose,
            message_type = "warning"
          )
          return(NULL)
        }
        thisutils::log_message(
          "find_modules: {.val {ct}} ({i}/{n_total})",
          verbose = verbose
        )
        find_modules(
          x,
          rsq_thresh = rsq_thresh,
          nvar_thresh = nvar_thresh,
          min_genes_per_module = min_genes_per_module
        )
      }
    )

    modules_list <- imap_list(
      net_obj,
      function(x, i) {
        if (is.null(x)) {
          return(NULL)
        }
        modules <- x@modules
        if (is.null(params$peak_assay) || length(regions@ranges) == 0) {
          peaks_pos <- vector(
            "list",
            length(modules@features$genes_pos %ss% list())
          )
          peaks_neg <- vector(
            "list",
            length(modules@features$genes_neg %ss% list())
          )
        } else {
          reg2peaks <- rownames(
            csn_get_assay(object, assay = params$peak_assay)
          )[regions@peaks]
          names(reg2peaks) <- ranges_to_string(regions@ranges)
          peaks_pos <- modules@features$regions_pos |>
            map_list(
              function(r) unique(reg2peaks[r])
            )
          peaks_neg <- modules@features$regions_neg |>
            map_list(
              function(r) unique(reg2peaks[r])
            )
        }
        modules@features[["peaks_pos"]] <- peaks_pos
        modules@features[["peaks_neg"]] <- peaks_neg
        modules
      }
    )
    names(modules_list) <- cell_types

    for (celltype in cell_types) {
      mod <- modules_list[[celltype]]
      net <- GetNetwork(object, network = network, celltypes = celltype)[[1]]
      if (is.null(mod) || is.null(net)) {
        next
      }
      net@modules <- mod
      object <- csn_set_network_entry(object, network, celltype, net)
    }

    return(object)
  }
)

#' @rdname find_modules
#' @export
setMethod(
  f = "find_modules",
  signature = "CSNObject",
  definition = function(object, ...) {
    stop_csnobject_runtime()
  }
)
