#' A two-dimensional layout from nearest neighbours (UMAP)
#'
#' @description Places similar items near each other in two dimensions.
#'   Arguments have the same names and defaults as in \code{uwot::umap2}, and
#'   \code{nn} can be exchanged with its \code{nn_method} argument.
#'
#' @details Follows the UMAP algorithm of the Python package umap-learn. Layouts
#'   are meant to be of the same quality as those of umap-learn and \pkg{uwot},
#'   but are not identical to either. This function runs on one core. It can be
#'   interrupted.
#'
#'   \code{seed} is separate from R's own random numbers: \code{\link{set.seed}}
#'   has no effect on the layout, which in turn does not change R's random
#'   state.
#'
#' @param n_neighbors How many of the neighbours in \code{nn} to use, including
#'   the item itself. The default \code{NULL} uses the nearest 15, so the same
#'   \code{nn} can serve for a dendrogram with more. If \code{nn} was made with
#'   \code{groups}, it uses all of them, since the nearest might not cover every
#'   group.
#' @param init Where to start from: \code{"spectral"} for the large-scale
#'   structure of the neighbours, or a matrix with two columns and one row per
#'   item. Use another layout of the same items to get one that can be compared
#'   with it.
#' @param min_dist,spread How tightly points are packed. \code{min_dist} can be
#'   up to \code{spread}.
#' @param n_epochs Number of rounds. The default \code{NULL} uses 500 for up to
#'   10,000 items and 200 for more, and 200 more with \code{dens_lambda}.
#' @param set_op_mix_ratio How to combine "i lists j as a neighbour" with the
#'   reverse: 1 if either is enough and 0 if both are needed
#' @param dens_lambda How strongly to keep differences in density (densMAP), as
#'   in umap-learn, which suggests 2. Not the same scale as \code{dens_scale} in
#'   \pkg{uwot}. The default of 0 does not use this.
#' @param seed A whole number. The same seed always gives the same layout.
#' @inheritParams knn_ward
#'
#' @return A matrix with two columns and one row per item
#' @export
#' @examples
#' set.seed(1)
#' x <- Matrix::rsparsematrix(500, 200, density = 0.05, rand.x = runif)
#' nn <- knn_neighbors(x, n_neighbors = 15)
#' xy <- knn_umap(nn)
#' plot(xy)
#' \dontrun{
#' # the same neighbours with uwot
#' xy2 <- uwot::umap2(X = NULL, nn_method = nn)
#' }
knn_umap <- function(nn, n_neighbors = NULL, init = "spectral", min_dist = 0.1,
                     spread = 1, n_epochs = NULL, set_op_mix_ratio = 1,
                     dens_lambda = 0, seed = 42) {
  grouped <- isTRUE(attr(nn, "grouped"))
  nn <- check_nn(nn)
  k <- if (!is.null(n_neighbors)) positive_int(n_neighbors, "n_neighbors") - 1L
       else if (grouped) ncol(nn$idx)
       else min(14L, ncol(nn$idx))
  if (k < 1L || k > ncol(nn$idx))
    stop("`n_neighbors` must be from 2 to ", ncol(nn$idx) + 1L,
         ", the number of columns in `nn`")
  if (identical(init, "spectral")) {
    init <- NULL
  } else {
    if (!is.matrix(init) || !is.numeric(init) || !identical(dim(init), c(nn$n, 2L)) ||
        !all(is.finite(init)))
      stop("`init` must be \"spectral\" or a matrix of ", nn$n, " rows and 2 columns")
    storage.mode(init) <- "double"
  }
  is_number <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!is_number(min_dist) || !is_number(spread) || min_dist < 0 || spread <= 0 ||
      min_dist > spread)
    stop("`spread` must be a number above 0, and `min_dist` from 0 to `spread`")
  if (!is_number(set_op_mix_ratio) || set_op_mix_ratio < 0 || set_op_mix_ratio > 1)
    stop("`set_op_mix_ratio` must be a number from 0 to 1")
  if (!is_number(dens_lambda) || dens_lambda < 0)
    stop("`dens_lambda` must be a number of 0 or more")
  if (!is_number(seed))
    stop("`seed` must be a whole number")
  if (!is.null(n_epochs)) n_epochs <- positive_int(n_epochs, "n_epochs")

  keep <- seq_len(k)
  run <- rs_umap_start(nn$idx[, keep, drop = FALSE], nn$dist[, keep, drop = FALSE], nn$n,
                       init, set_op_mix_ratio, min_dist, spread, n_epochs, dens_lambda,
                       as.integer(seed))
  done <- 0L
  while (done < run$n_epochs) {
    done <- rs_umap_step(run$layout, 5L)
    Sys.sleep(0) # lets R notice an interrupt
  }
  matrix(rs_umap_layout(run$layout), ncol = 2,
         dimnames = if (!is.null(nn$names)) list(nn$names, NULL))
}
