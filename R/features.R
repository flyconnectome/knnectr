#' Combine inputs and outputs into one table for comparing neurons
#'
#' @description Makes a table whose cosine similarity is the weighted average of
#'   the similarities of the inputs and of the outputs, as calculated by
#'   \code{coconat::prepare_cosine_matrix} and
#'   \code{coconatfly::cf_cosine_plot}. Use it with \code{metric = "cosine"} in
#'   \code{\link{knn_neighbors}} and \code{\link{knn_ward}}.
#'
#' @details Each neuron's inputs and outputs are scaled to length 1, multiplied
#'   by the square root of their weight and stacked. Neurons without any inputs
#'   or without any outputs also get a feature of their own, so that the missing
#'   side counts as a similarity of 0 to all others.
#'
#' @param inputs A (sparse) matrix with one column per neuron and one row per
#'   input partner
#' @param outputs A (sparse) matrix with one row per neuron and one column per
#'   output partner. Neurons must be in the same order as in \code{inputs}.
#' @param weights How much inputs and outputs count. By default the total of
#'   each table, i.e. the number of input and output synapses.
#'
#' @return A \code{dgCMatrix} with one column per neuron
#' @export
#' @examples
#' set.seed(1)
#' inputs <- Matrix::rsparsematrix(300, 100, density = 0.1, rand.x = runif)
#' outputs <- Matrix::rsparsematrix(100, 400, density = 0.1, rand.x = runif)
#' x <- combine_features(inputs, outputs)
#' nn <- knn_neighbors(x, n_neighbors = 10)
combine_features <- function(inputs, outputs, weights = c(sum(inputs), sum(outputs))) {
  inputs <- item_matrix(inputs)
  outputs <- item_matrix(outputs, transpose = TRUE)
  if (ncol(inputs) != ncol(outputs) ||
      !identical(colnames(inputs), colnames(outputs)))
    stop("The columns of `inputs` and rows of `outputs` must be the same neurons ",
         "in the same order")
  if (!is.numeric(weights) || length(weights) != 2L || !all(is.finite(weights)) ||
      any(weights < 0) || sum(weights) == 0)
    stop("`weights` must be two numbers that are not negative")
  share <- sqrt(weights / sum(weights))
  unit <- function(x) scale_items(x, sqrt(Matrix::colSums(x^2)))
  x <- as(rbind(unname(unit(inputs)) * share[1], unname(unit(outputs)) * share[2]),
          "CsparseMatrix")
  colnames(x) <- colnames(inputs)
  missing <- 1 - Matrix::colSums(x^2)
  pad_items(x, ifelse(missing > 1e-10, sqrt(pmax(missing, 0)), 0))
}
