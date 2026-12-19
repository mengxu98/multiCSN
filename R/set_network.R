#' @include set_class.R
#' @title Set Network object
#' @description Set or replace a network in a CSNObject.
#' @md
#' @param object CSNObject
#' @param network Network object to set
#' @param name Character, name of the network (optional)
#' @return Updated CSNObject
#' @export
SetNetwork <- function(object, network, name = NULL) {
  if (methods::is(object, "Seurat")) {
    name <- name %ss% DefaultNetwork(object)
    if (is.null(name) || !nzchar(name)) {
      log_message("No active network specified", message_type = "error")
    }
    return(csn_set_networks(object, name, network))
  }

  if (is.null(name)) {
    name <- object@active_network
  }

  if (is.null(name)) {
    log_message("No active network specified", message_type = "error")
  }

  object@networks[[name]] <- network
  object@active_network <- name
  return(object)
}
