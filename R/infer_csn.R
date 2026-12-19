#' @title inferring cell-type specific gene regulatory network
#'
#' @description Infers cell-specific gene regulatory networks. Matrix methods come from
#' `inferCSN`; `Network` and `Seurat` methods are implemented here.
#'
#' @md
#' @param object Expression matrix, `Network`, `Seurat`, or `CSNObject`.
#'   Matrix input is handled by [inferCSN::inferCSN()].
#' @param pseudotime Optional pseudotime vector or branch matrix for matrix input.
#'   For `Seurat` objects, a single column name is treated as `pseudotime_column`.
#' @param regulators,targets Optional gene subsets.
#' @param max_support_size Optional support-size limit for matrix inference.
#' @param lag_fraction Fractional lag used when `lag_steps` is `NULL`.
#' @param lag_steps Optional integer lag for matrix inference.
#' @param ebic_gamma Non-negative extended BIC penalty weight for matrix input.
#'   Zero uses standard BIC.
#' @param cores Number of workers.
#' @param verbose Whether to report progress.
#' @param ... Additional parameters to other functions.
#'
#' @docType methods
#' @rdname inferCSN
#' @return A regulator-target edge table for matrix input, a `Network` object, or a `Seurat` object.
#' @details The Seurat method with chromatin peaks fits TF-by-region interaction
#' predictors through `fit_models`; projecting those coefficients does not
#' fit independent TF-gene, TF-region and region-gene models. For factorized
#' analyses, fit the three endpoint responses independently and use
#' `factorized_chain_support` to assemble their selected supports.
#' @export
#'
#' @examples
#' data("example_matrix", package = "inferCSN")
#' network_table_1 <- inferCSN(
#'   example_matrix
#' )
#'
#' network_table_2 <- inferCSN(
#'   example_matrix,
#'   cores = 2
#' )
#'
#' head(network_table_1)
#'
#' identical(
#'   network_table_1,
#'   network_table_2
#' )
#'
#' inferCSN(
#'   example_matrix,
#'   regulators = c("g1", "g2"),
#'   targets = c("g3", "g4")
#' )
inferCSN <- methods::getGeneric(
  "inferCSN",
  where = asNamespace("inferCSN")
)
