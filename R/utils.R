# Follows natcpp_threads() so that both packages use the same settings
knnectr_threads <- function(threads = NULL) {
  if (!is.null(threads)) return(positive_int(threads, "threads"))
  n <- getOption("Ncpus")
  if (is.null(n)) n <- Sys.getenv("OMP_THREAD_LIMIT")
  n <- suppressWarnings(as.integer(n))[1]
  if (is.na(n) || n < 1L) 2L else n
}

positive_int <- function(x, name) {
  if (!is.numeric(x) || length(x) != 1L || is.na(x) || x < 1 || x != round(x))
    stop("`", name, "` must be a whole number above 0", call. = FALSE)
  as.integer(x)
}

#' Convert a table to a dgCMatrix with one column per item
#' @noRd
item_matrix <- function(x, transpose = FALSE) {
  if (!is.matrix(x) && !inherits(x, "Matrix"))
    stop("I don't recognise that as a matrix!", call. = FALSE)
  if (!inherits(x, "dgCMatrix"))
    x <- as(as(as(x, "dMatrix"), "generalMatrix"), "CsparseMatrix")
  if (!all(is.finite(x@x)))
    stop("x contains missing or infinite values. Please remove or replace them first.",
         call. = FALSE)
  if (transpose) x <- Matrix::t(x)
  if (ncol(x) < 2L)
    stop("Need at least 2 items to compare", call. = FALSE)
  # stored zeros are not partners
  drop0(x)
}

#' Add a feature of its own to each item with \code{values} above 0
#'
#' Changes the length or total of an item without making it any more like
#' others.
#' @noRd
pad_items <- function(x, values) {
  w <- which(values > 0)
  if (!length(w)) return(x)
  pad <- Matrix::sparseMatrix(i = seq_along(w), j = w, x = values[w],
                              dims = c(length(w), ncol(x)))
  rn <- if (!is.null(rownames(x))) c(rownames(x), rep("", length(w)))
  nms <- list(rn, colnames(x))
  x <- as(rbind(unname(x), pad), "CsparseMatrix")
  dimnames(x) <- nms
  x
}

scale_items <- function(x, by) {
  by[by == 0] <- 1
  x@x <- x@x / rep.int(by, diff(x@p))
  x
}

#' Check neighbours and leave out the first column, which is each item itself
#' @noRd
check_nn <- function(nn) {
  if (!is.list(nn) || !is.matrix(nn$idx) || !is.matrix(nn$dist) ||
      !identical(dim(nn$idx), dim(nn$dist)))
    stop("`nn` must be a list with matrices `idx` and `dist` of the same size, ",
         "as returned by knn_neighbors()", call. = FALSE)
  n <- nrow(nn$idx)
  if (n < 2L || ncol(nn$idx) < 2L)
    stop("`nn` must have at least 2 items and 1 neighbour for each", call. = FALSE)
  if (!isTRUE(all(nn$idx[, 1] == seq_len(n))))
    stop("The first column of `nn$idx` must be each item itself, i.e. 1:n",
         call. = FALSE)
  idx <- nn$idx[, -1, drop = FALSE]
  storage.mode(idx) <- "integer"
  dist <- nn$dist[, -1, drop = FALSE]
  storage.mode(dist) <- "double"
  if (any(idx < 1L | idx > n, na.rm = TRUE))
    stop("`nn$idx` must have numbers from 1 to ", n, call. = FALSE)
  if (anyNA(dist[!is.na(idx)]) || any(dist < 0, na.rm = TRUE))
    stop("`nn$dist` must not have missing or negative distances", call. = FALSE)
  list(idx = idx, dist = dist, n = n, names = rownames(nn$idx))
}
