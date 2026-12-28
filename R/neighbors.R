#' Exact nearest neighbours between the columns of a sparse matrix
#'
#' @description Finds the nearest neighbours of each column (or row) of a
#'   matrix, such as the neurons most similar to each neuron by their
#'   connectivity. The result can be passed to \code{\link{knn_ward}},
#'   \code{\link{knn_average}} and \code{\link{knn_umap}}, or to
#'   \code{uwot::umap(nn_method = )}.
#'
#' @details All pairs are compared, so the neighbours are exact, but the
#'   distances are never held in memory together. Distances are calculated in
#'   single precision, which is good to about 1e-6 for the cosine distance. The
#'   result does not depend on the number of threads. A search cannot be
#'   interrupted.
#'
#'   With \code{"cosine"} and \code{"correlation"}, columns without values are 1
#'   away from all others. The same is true of
#'   \code{"normalised_weighted_jaccard"}, which scales each column to sum to 1
#'   and equals \code{1 - coconat::jaccard_sim(x, weighted = TRUE, normalise =
#'   TRUE)}. It needs values that are not negative.
#'
#'   Of equally near neighbours, those that follow the item are kept, starting
#'   over at the first after the last.
#'
#' @param x A (sparse) matrix, typically an adjacency matrix
#' @param n_neighbors The number of neighbours. As in \pkg{uwot}, this includes
#'   the item itself. No more than the number of items are returned.
#' @param metric The distance to use
#' @param groups An optional vector with the group of each item, such as the
#'   dataset it comes from. If given, finds \code{n_neighbors - 1} other items
#'   in \emph{every} group. Without this, neighbours may all come from the same
#'   group if groups differ systematically.
#' @param transpose When \code{FALSE} (the default) compares columns. When
#'   \code{TRUE} compares rows.
#' @param threads Number of threads. The default \code{NULL} uses
#'   \code{getOption("Ncpus")}, or 2 if that is not set.
#'
#' @return A list with two matrices, which have one row per item and one column
#'   per neighbour, nearest first. The first column is the item itself.
#'   \itemize{
#'     \item \code{idx} The numbers of the neighbours, \code{NA} where a group
#'       has too few items.
#'     \item \code{dist} Their distances.
#'   }
#' @export
#' @seealso \code{\link{combine_features}} to compare both inputs and outputs
#' @examples
#' # 200 neurons with 500 partners
#' set.seed(1)
#' x <- Matrix::rsparsematrix(500, 200, density = 0.05, rand.x = runif)
#' nn <- knn_neighbors(x, n_neighbors = 10)
#' nn$idx[1:3, ]
#' nn$dist[1:3, ]
knn_neighbors <- function(x, n_neighbors = 50,
                          metric = c("cosine", "euclidean", "manhattan",
                                     "correlation", "chebyshev",
                                     "normalised_weighted_jaccard"),
                          groups = NULL, transpose = FALSE, threads = NULL) {
  metric <- match.arg(metric)
  x <- item_matrix(x, transpose = transpose)
  n <- ncol(x)
  k <- min(positive_int(n_neighbors, "n_neighbors"), n) - 1L
  if (k < 1L)
    stop("`n_neighbors` must be at least 2, as it includes the item itself")
  if (is.null(groups)) {
    codes <- integer(n)
    n_groups <- 1L
  } else {
    if (length(groups) != n || anyNA(groups))
      stop("`groups` must have one value for each of the ", n, " items")
    groups <- match(groups, unique(groups))
    codes <- groups - 1L
    n_groups <- max(groups)
  }
  if (as.numeric(n) * k * n_groups >= 2^32)
    stop("Too many neighbours in total. Use a smaller `n_neighbors` or fewer `groups`.")

  jaccard <- identical(metric, "normalised_weighted_jaccard")
  if (jaccard) {
    if (any(x@x < 0))
      stop("Weighted Jaccard needs values that are not negative")
    total <- Matrix::colSums(x)
    # Empty items would otherwise be nearer to others than unrelated ones are
    x <- pad_items(scale_items(x, total), as.numeric(total == 0))
  }
  # the order of Metric in knnect
  code <- switch(metric, euclidean = 0L, cosine = 1L, manhattan = 2L,
                 correlation = 3L, chebyshev = 4L, normalised_weighted_jaccard = 2L)
  res <- rs_neighbors(x@p, x@i, x@x, nrow(x), k, code, codes, n_groups,
                      knnectr_threads(threads))
  if (jaccard) {
    # Totals are 1, so sum(min) = 1 - d/2 and sum(max) = 1 + d/2
    d <- pmin(res$dist, 2)
    res$dist <- 2 * d / (2 + d)
  }
  nms <- if (!is.null(colnames(x))) list(colnames(x), NULL)
  nn <- lapply(res, matrix, nrow = n, dimnames = nms)
  structure(nn, metric = metric, grouped = n_groups > 1L)
}
