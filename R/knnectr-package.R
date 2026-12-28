#' knnectr: neighbours, layouts and dendrograms for large sparse tables
#'
#' @description Start with \code{\link{knn_neighbors}} to find the nearest
#'   neighbours of each neuron, and pass the result to \code{\link{knn_ward}},
#'   \code{\link{knn_average}} or \code{\link{knn_umap}}. Use
#'   \code{\link{combine_features}} first to compare neurons by both their
#'   inputs and outputs.
#'
#' @section Options: The number of threads is taken from
#'   \code{getOption("Ncpus")} or else the environment variable
#'   \code{OMP_THREAD_LIMIT}, and is 2 if neither is set.
#'
#' @importFrom methods as
#' @importFrom Matrix drop0
#' @keywords internal
"_PACKAGE"
