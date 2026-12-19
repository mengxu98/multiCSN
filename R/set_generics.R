#' @include set_class.R
NULL

#' @title Get any attribute from a CSNObject object
#'
#' @md
#' @param object A CSNObject object
#' @param ... Additional parameters to other functions.
#'
#' @return A character vector of regulatory genes
#' @export
#'
#' @rdname get_attribute
setGeneric(
  name = "get_attribute",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("get_attribute")
  }
)

#' @title Get active network
#'
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#'
#' @return The name of the active network.
#' @export
#'
#' @rdname DefaultNetwork
setGeneric(
  name = "DefaultNetwork",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("DefaultNetwork")
  }
)

#' @title Get summary of seurat assay
#'
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#'
#' @return A summary of the selected assay.
#' @export
#'
#' @rdname GetAssaySummary
setGeneric(
  name = "GetAssaySummary",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("GetAssaySummary")
  }
)

#' @title Get network
#'
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#'
#' @return The requested network or a named list of networks by cell type.
#' @export
#'
#' @rdname GetNetwork
setGeneric(
  name = "GetNetwork",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("GetNetwork")
  }
)

#' @title Get network graph
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The graph stored for the selected network.
#' @export
#'
#' @rdname NetworkGraph
setGeneric(
  name = "NetworkGraph",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("NetworkGraph")
  }
)

#' @title Get gene ranks from Network/CSNObject
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#' @return The stored gene rankings, or NULL if unavailable.
#' @rdname GeneRanks
#' @export
setGeneric(
  name = "GeneRanks",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("GeneRanks")
  }
)

#' @title Get stored shortest-path results from Network/CSNObject
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#' @return The stored shortest paths, or NULL if unavailable.
#' @rdname ShortestPaths
#' @export
setGeneric(
  name = "ShortestPaths",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("ShortestPaths")
  }
)

#' @title Get stored edge_uniqueness results from CSNObject
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#' @return The stored edge uniqueness results, or NULL if unavailable.
#' @rdname EdgeUniqueness
#' @export
setGeneric(
  name = "EdgeUniqueness",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("EdgeUniqueness")
  }
)

#' @title Get stored extract_genes_transition results from CSNObject
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#' @return The stored transition-specific gene sets, or NULL if unavailable.
#' @rdname ExtractGenesTransition
#' @export
setGeneric(
  name = "ExtractGenesTransition",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("ExtractGenesTransition")
  }
)

#' @title Get network modules
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The modules of the selected network.
#' @export
#'
#' @rdname NetworkModules
setGeneric(
  name = "NetworkModules",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("NetworkModules")
  }
)

#' @title Get network parameters
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The parameters used to construct the selected network.
#' @export
#'
#' @rdname NetworkParams
setGeneric(
  name = "NetworkParams",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("NetworkParams")
  }
)

#' @title Get network regions
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The regions associated with the network.
#' @export
#'
#' @rdname NetworkRegions
setGeneric(
  name = "NetworkRegions",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("NetworkRegions")
  }
)

#' @title Get network TFs
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The motif-to-transcription-factor assignments for the network.
#' @export
#'
#' @rdname NetworkTFs
setGeneric(
  name = "NetworkTFs",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("NetworkTFs")
  }
)

#' @title Get parameters
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The parameters stored in the object.
#' @export
#'
#' @rdname Params
setGeneric(
  name = "Params",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("Params")
  }
)

#' @title Embed perturbation
#'
#' @md
#' @param object The input data.
#'
#' @export
#'
#' @rdname embedPerturbation
setGeneric(
  name = "embedPerturbation",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("embedPerturbation")
  }
)

#' @title Export CSN
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname export_csn
setGeneric(
  name = "export_csn",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("export_csn")
  }
)

#' @title Get network graph
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname get_network_graph
setGeneric(
  name = "get_network_graph",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("get_network_graph")
  }
)

#' @title Get TF network
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname get_tf_network
setGeneric(
  name = "get_tf_network",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("get_tf_network")
  }
)

#' @title Initiate object
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname initiate_object
setGeneric(
  name = "initiate_object",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("initiate_object")
  }
)

#' @title Metrics
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @return The stored network metrics or a list of metrics by cell type.
#' @export
#'
#' @rdname metrics
setGeneric(
  name = "metrics",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("metrics")
  }
)

#' @title Plot perturbation
#'
#' @md
#' @param object The input data.
#'
#' @export
#'
#' @rdname plotPerturbation
setGeneric(
  name = "plotPerturbation",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plotPerturbation")
  }
)

#' @title Plot perturbation trajectory
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname plotPerturbationTrajectory
setGeneric(
  name = "plotPerturbationTrajectory",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plotPerturbationTrajectory")
  }
)

#' @title Plot goodness of fit
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname plot_gof
setGeneric(
  name = "plot_gof",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plot_gof")
  }
)

#' @title Plot module metrics
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname plot_module_metrics
setGeneric(
  name = "plot_module_metrics",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plot_module_metrics")
  }
)

#' @title Plot network graph
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname plot_network_graph
setGeneric(
  name = "plot_network_graph",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plot_network_graph")
  }
)

#' @title Plot TF network
#'
#' @md
#' @param object The input data.
#' @param ... Additional parameters to other functions.
#'
#' @export
#'
#' @rdname plot_tf_network
setGeneric(
  name = "plot_tf_network",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("plot_tf_network")
  }
)

#' @title Predict perturbation
#'
#' @md
#' @param object The input data.
#'
#' @export
#'
#' @rdname predictPerturbation
setGeneric(
  name = "predictPerturbation",
  signature = c("object"),
  def = function(object, ...) {
    standardGeneric("predictPerturbation")
  }
)
#' @title Initiate the `CSNObject` object
#' @md
#' @param object The input data, a seurat object.
#' @param ... Additional parameters to other functions.
#' @rdname initiate_object
#' @export initiate_object
setGeneric(
  "initiate_object",
  signature = "object",
  function(object, ...) {
    standardGeneric("initiate_object")
  }
)

#' @title Get network regions
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname NetworkRegions
#' @export NetworkRegions
setGeneric(
  "NetworkRegions",
  signature = "object",
  function(object, ...) {
    standardGeneric("NetworkRegions")
  }
)

#' @title Get network modules
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname NetworkModules
#' @export NetworkModules
setGeneric(
  "NetworkModules",
  signature = "object",
  function(object, ...) {
    standardGeneric("NetworkModules")
  }
)

#' @title Get network parameters
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname NetworkParams
#' @export NetworkParams
setGeneric(
  "NetworkParams",
  signature = "object",
  function(object, ...) {
    standardGeneric("NetworkParams")
  }
)

#' @title Get network graph
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname NetworkGraph
#' @export NetworkGraph
setGeneric(
  "NetworkGraph",
  signature = "object",
  function(object, ...) {
    standardGeneric("NetworkGraph")
  }
)

#' @title Get network
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname GetNetwork
#' @export GetNetwork
setGeneric(
  "GetNetwork",
  signature = "object",
  function(object, ...) {
    standardGeneric("GetNetwork")
  }
)

#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname Params
#' @export Params
setGeneric(
  "Params",
  signature = "object",
  function(object, ...) {
    standardGeneric("Params")
  }
)

#' @title Get network TFs
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname NetworkTFs
#' @export NetworkTFs
setGeneric(
  "NetworkTFs",
  signature = "object",
  function(object, ...) {
    standardGeneric("NetworkTFs")
  }
)

#' @title Get any attribute from a CSNObject
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname get_attribute
#' @export get_attribute
setGeneric(
  "get_attribute",
  signature = "object",
  function(object, ...) {
    standardGeneric("get_attribute")
  }
)

#' @title Get active network name
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname DefaultNetwork
#' @export DefaultNetwork
setGeneric(
  "DefaultNetwork",
  signature = "object",
  function(object, ...) {
    standardGeneric("DefaultNetwork")
  }
)

#' @md
#' @param value Name of the active network to set.
#' @rdname DefaultNetwork
#' @export DefaultNetwork<-
setGeneric(
  "DefaultNetwork<-",
  signature = "object",
  function(object, ..., value) {
    standardGeneric("DefaultNetwork<-")
  }
)

#' @title Get metrics
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname metrics
#' @export metrics
setGeneric(
  "metrics",
  signature = "object",
  function(object, ...) {
    standardGeneric("metrics")
  }
)

#' @title Get summary of seurat assay
#' @md
#' @param object The input data, a csn object.
#' @param ... Additional parameters to other functions.
#' @rdname GetAssaySummary
#' @export GetAssaySummary
setGeneric(
  "GetAssaySummary",
  signature = "object",
  function(object, ...) {
    standardGeneric("GetAssaySummary")
  }
)

#' @title Export network from CSN object
#' @description Export network data from a CSN object with optional filtering
#' @md
#' @param object A CSNObject object
#' @param ... Additional parameters to other functions.
#' @return A list of network data frames by cell type
#' @export
setGeneric(
  "export_csn",
  function(object, ...) {
    standardGeneric("export_csn")
  }
)
