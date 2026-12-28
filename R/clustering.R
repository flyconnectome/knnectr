#' Dendrograms from nearest neighbours
#'
#' @description \code{knn_ward} clusters items with Ward's method, using the
#'   original table and its nearest neighbours. This is the best choice in most
#'   cases.
#'
#'   \code{knn_average} uses average linkage and needs only the neighbours, so
#'   it works with any distance, including ones from elsewhere such as NBLAST.
#'   It splits off outliers first, so cut it at a height and not into a number
#'   of clusters.
#'
#' @details Only clusters linked by at least one pair of neighbours are joined.
#'   The result is that of \code{\link{hclust}} if every pair is linked, and
#'   otherwise an approximation that gets better with more neighbours. Large
#'   clusters near the top of the tree are the most affected. Clusters without
#'   any links between them are joined at the top.
#'
#'   \code{knn_ward} with the cosine distance gives the same heights as
#'   \code{hclust(as.dist(1 - coconat::cosine_sim(x)), method = "ward.D")}. This
#'   is Ward's method proper on columns scaled to length 1, as twice the cosine
#'   distance is then the squared Euclidean distance. With the Euclidean
#'   distance, heights are those of \code{hclust(dist(t(x)), method =
#'   "ward.D2")}.
#'
#'   As not all pairs are considered, a merge can be closer than the one before
#'   it. It then gets the height of the one before.
#'
#' @param nn Nearest neighbours, as returned by \code{\link{knn_neighbors}}
#' @param metric The distance to use, which should be the same as for \code{nn}
#' @inheritParams knn_neighbors
#'
#' @return An \code{\link{hclust}} object
#' @export
#' @examples
#' set.seed(1)
#' x <- Matrix::rsparsematrix(500, 200, density = 0.05, rand.x = runif)
#' nn <- knn_neighbors(x, n_neighbors = 50)
#' hc <- knn_ward(x, nn)
#' table(cutree(hc, k = 5))
knn_ward <- function(x, nn = knn_neighbors(x, metric = metric, transpose = transpose),
                     metric = c("cosine", "euclidean"), transpose = FALSE) {
  metric <- match.arg(metric)
  nn <- check_nn(nn)
  x <- item_matrix(x, transpose = transpose)
  if (ncol(x) != nn$n)
    stop("`x` has ", ncol(x), " items, but `nn` has ", nn$n)
  warn_if_slow(nn$idx)
  cosine <- identical(metric, "cosine")
  res <- rs_ward(x@p, x@i, x@x, nrow(x), nn$idx, cosine)
  # knnect gives the Euclidean distance between columns of length 1
  if (cosine) res$height <- res$height^2 / 2
  make_hclust(res, labels = colnames(x), method = if (cosine) "ward.D" else "ward.D2",
              dist.method = metric, call = match.call())
}

#' @param far The distance of pairs that are not neighbours, which should be
#'   that of unrelated items. Larger distances count as this. The default
#'   \code{NULL} is 1 for the cosine, correlation and Jaccard distances. Others
#'   need a value.
#' @rdname knn_ward
#' @export
knn_average <- function(nn, far = NULL) {
  metric <- attr(nn, "metric")
  nn <- check_nn(nn)
  if (is.null(far)) {
    if (!isTRUE(metric %in% c("cosine", "correlation", "normalised_weighted_jaccard")))
      stop("Please give `far`, the distance of unrelated items")
    far <- 1
  }
  if (!is.numeric(far) || length(far) != 1L || !is.finite(far) || far <= 0)
    stop("`far` must be a number above 0")
  warn_if_slow(nn$idx)
  res <- rs_average(nn$idx, nn$dist, nn$n, far)
  make_hclust(res, labels = nn$names, method = "average", dist.method = metric,
              call = match.call())
}

make_hclust <- function(res, labels, method, dist.method, call) {
  structure(list(merge = matrix(res$merge, ncol = 2), height = res$height,
                 order = res$order, labels = labels, method = method, call = call,
                 dist.method = dist.method), class = "hclust")
}

warn_if_slow <- function(idx) {
  most <- max(tabulate(idx))
  if (most > 10000L)
    warning("One item is a neighbour of ", most, " others, so this can take minutes. ",
            "Such items often have hardly any values, and leaving them out helps.",
            call. = FALSE)
}
