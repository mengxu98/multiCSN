#' @title Plot goodness-of-fit
#' @md
#' @param object CSNObject or Network
#' @param ... Additional parameters to other functions.
#' @rdname plot_gof
#' @export
setGeneric("plot_gof", function(object, ...) standardGeneric("plot_gof"))

#' @title Plot module metrics
#' @md
#' @param object CSNObject or Network
#' @param ... Additional parameters to other functions.
#' @rdname plot_module_metrics
#' @export
setGeneric("plot_module_metrics", function(object, ...) {
  standardGeneric("plot_module_metrics")
})

#' @title Get network graph
#' @md
#' @param object CSNObject or Network
#' @param ... Additional parameters to other functions.
#' @rdname get_network_graph
#' @export
setGeneric("get_network_graph", function(object, ...) {
  standardGeneric("get_network_graph")
})

#' @title Plot network graph
#' @md
#' @param object CSNObject or Network
#' @param ... Additional parameters to other functions.
#' @rdname plot_network_graph
#' @export
setGeneric("plot_network_graph", function(object, ...) {
  standardGeneric("plot_network_graph")
})

#' @title Get TF network
#' @md
#' @param object CSNObject or Network
#' @param ... Additional parameters to other functions.
#' @rdname get_tf_network
#' @export
setGeneric("get_tf_network", function(object, ...) {
  standardGeneric("get_tf_network")
})

#' @title Plot TF network
#' @md
#' @param object CSNObject or Network
#' @param ... Additional parameters to other functions.
#' @rdname plot_tf_network
#' @export
setGeneric("plot_tf_network", function(object, ...) {
  standardGeneric("plot_tf_network")
})
