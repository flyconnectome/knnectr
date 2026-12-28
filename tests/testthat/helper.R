# Neurons in columns, of `types` planted types that share most of their partners
planted <- function(n = 120, types = 6, features = 300, seed = 1) {
  set.seed(seed)
  type <- rep_len(seq_len(types), n)
  p <- matrix(stats::runif(features * types)^8, features)
  x <- matrix(stats::rpois(features * n, 6 * p[, type]), features)
  dimnames(x) <- list(paste0("f", seq_len(features)), paste0("n", seq_len(n)))
  list(x = as(as(x, "CsparseMatrix"), "generalMatrix"), type = type)
}

cosine_dist <- function(x) {
  x <- as.matrix(x)
  len <- sqrt(colSums(x^2))
  d <- 1 - crossprod(x) / outer(len, len)
  d[is.nan(d)] <- 1
  d
}

# Distances of the k nearest other items, one row per item
nearest <- function(d, k) {
  d <- as.matrix(d)
  diag(d) <- Inf
  unname(t(apply(d, 1, function(v) sort(v)[seq_len(k)])))
}

# Neighbours of a full distance matrix that link every pair
all_pairs <- function(x, ...) knn_neighbors(x, n_neighbors = ncol(x), ...)
