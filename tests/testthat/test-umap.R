same_type_share <- function(xy, type, k = 5) {
  d <- as.matrix(dist(xy))
  diag(d) <- Inf
  near <- apply(d, 1, function(v) order(v)[seq_len(k)])
  mean(matrix(type[near], k) == rep(type, each = k))
}

test_that("planted types stay together", {
  p <- planted()
  nn <- knn_neighbors(p$x, 15)
  xy <- knn_umap(nn)
  expect_equal(dim(xy), c(120, 2))
  expect_equal(rownames(xy), colnames(p$x))
  expect_true(all(is.finite(xy)))
  expect_gt(same_type_share(xy, p$type), 0.95)
  expect_gt(same_type_share(knn_umap(nn, dens_lambda = 2), p$type), 0.95)
})

test_that("only the seed decides the layout", {
  nn <- knn_neighbors(planted()$x, 30)
  set.seed(1)
  before <- .Random.seed
  xy <- knn_umap(nn, n_epochs = 50)
  expect_identical(.Random.seed, before)
  set.seed(2)
  expect_identical(knn_umap(nn, n_epochs = 50), xy)
  expect_false(identical(knn_umap(nn, n_epochs = 50, seed = 1), xy))
  # uses the nearest 15 of 30
  nearest15 <- lapply(nn, function(m) m[, 1:15])
  expect_identical(knn_umap(nearest15, n_epochs = 50), xy)
  expect_false(identical(knn_umap(nn, n_neighbors = 30, n_epochs = 50), xy))
})

test_that("a mirrored start gives a mirrored layout", {
  p <- planted()
  nn <- knn_neighbors(p$x, 15)
  for (direction in c(1, -1)) {
    xy <- knn_umap(nn, init = cbind(direction * p$type * 100, 0))
    middle <- tapply(xy[, 1], p$type, mean)
    expect_gt(direction * cor(middle, 1:6), 0.7)
  }
})

test_that("missing neighbours are allowed", {
  p <- planted()
  nn <- knn_neighbors(p$x, 4, groups = rep(1:2, c(118, 2)))
  expect_true(anyNA(nn$idx))
  xy <- knn_umap(nn)
  expect_true(all(is.finite(xy)))
  # all groups are used, unless asked for less
  expect_identical(knn_umap(nn, n_neighbors = 7), xy)
  nn$idx[5, -1] <- NA
  expect_true(all(is.finite(knn_umap(nn, n_epochs = 20))))
})

test_that("invalid input is refused", {
  nn <- knn_neighbors(planted()$x, 5)
  expect_error(knn_umap(nn, n_neighbors = 6), "from 2 to 5")
  expect_error(knn_umap(nn, init = matrix(0, 3, 2)), "120 rows")
  expect_error(knn_umap(nn, init = "pca"), "spectral")
  expect_error(knn_umap(nn, min_dist = 2), "min_dist")
  expect_error(knn_umap(nn, n_epochs = 0), "whole number")
})

test_that("neighbours can be exchanged with uwot", {
  skip_if_not_installed("uwot")
  p <- planted()
  nn <- knn_neighbors(p$x, 15)
  xy <- uwot::umap2(X = NULL, nn_method = nn, seed = 1, verbose = FALSE)
  expect_equal(rownames(xy), colnames(p$x))
  expect_gt(same_type_share(xy, p$type), 0.95)
  # and the other way round
  theirs <- uwot::umap2(t(as.matrix(p$x)), n_neighbors = 15, nn_method = "fnn",
                        ret_nn = TRUE, verbose = FALSE)$nn[[1]]
  ours <- knn_neighbors(p$x, 15, metric = "euclidean")
  expect_equal(unname(theirs$dist), unname(ours$dist), tolerance = 1e-4)
  expect_gt(same_type_share(knn_umap(theirs), p$type), 0.95)
})
