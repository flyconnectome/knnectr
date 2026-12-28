test_that("neighbours match brute force for every metric", {
  x <- planted()$x
  x[, c(3, 50)] <- 0
  x <- Matrix::drop0(x)
  m <- as.matrix(x)
  correlation <- suppressWarnings(1 - stats::cor(m))
  correlation[is.na(correlation)] <- 1
  minmax <- function(i, j) sum(pmin(m[, i], m[, j])) / sum(pmax(m[, i], m[, j]))
  scaled <- sweep(m, 2, pmax(colSums(m), 1), "/")
  jaccard <- outer(1:120, 1:120, Vectorize(function(i, j) {
    top <- sum(pmax(scaled[, i], scaled[, j]))
    if (top == 0) 1 else 1 - sum(pmin(scaled[, i], scaled[, j])) / top
  }))
  expected <- list(
    cosine = cosine_dist(m), euclidean = dist(t(m)), manhattan = dist(t(m), "manhattan"),
    correlation = correlation, chebyshev = dist(t(m), "maximum"),
    normalised_weighted_jaccard = jaccard
  )
  for (metric in names(expected)) {
    nn <- knn_neighbors(x, n_neighbors = 11, metric = metric)
    d <- as.matrix(expected[[metric]])
    expect_equal(unname(nn$dist[, -1]), nearest(d, 10), tolerance = 1e-5, info = metric)
    # the neighbours named are at the distances given
    at <- cbind(c(row(nn$idx[, -1])), c(nn$idx[, -1]))
    expect_equal(unname(d)[at], c(unname(nn$dist[, -1])), tolerance = 1e-5, info = metric)
  }
})

test_that("results have the format of uwot", {
  x <- planted()$x
  nn <- knn_neighbors(x, n_neighbors = 5)
  expect_named(nn, c("idx", "dist"))
  expect_equal(dim(nn$idx), c(120, 5))
  expect_equal(dim(nn$dist), c(120, 5))
  expect_type(nn$idx, "integer")
  expect_equal(unname(nn$idx[, 1]), 1:120)
  expect_true(all(nn$dist[, 1] == 0))
  expect_equal(rownames(nn$idx), colnames(x))
  # more neighbours than there are items
  expect_equal(ncol(knn_neighbors(x, n_neighbors = 500)$idx), 120)
})

test_that("neighbours can be found in every group", {
  p <- planted()
  groups <- rep(c("b", "a", "small"), c(60, 58, 2))
  nn <- knn_neighbors(p$x, n_neighbors = 4, groups = groups)
  expect_equal(dim(nn$idx), c(120, 1 + 3 * 3))
  counts <- function(g) rowSums(matrix(groups[nn$idx[, -1]] == g, 120), na.rm = TRUE)
  expect_true(all(counts("a") == 3))
  expect_true(all(counts("b") == 3))
  # not enough items in the small one, so some are missing
  expect_equal(unname(counts("small")), rep(c(2, 1), c(118, 2)))
  expect_identical(is.na(nn$idx), is.na(nn$dist))
  d <- cosine_dist(p$x)
  diag(d) <- Inf
  in_a <- unname(t(apply(d[, groups == "a"], 1, function(v) sort(v)[1:3])))
  found <- t(sapply(1:120, function(i) nn$dist[i, -1][which(groups[nn$idx[i, -1]] == "a")]))
  expect_equal(unname(found), in_a, tolerance = 1e-5)
  expect_error(knn_neighbors(p$x, groups = 1:3), "one value for each")
})

test_that("form of the table and threads do not matter", {
  x <- planted()$x
  nn <- knn_neighbors(x, n_neighbors = 5)
  expect_identical(knn_neighbors(Matrix::t(x), n_neighbors = 5, transpose = TRUE), nn)
  expect_identical(knn_neighbors(as.matrix(x), n_neighbors = 5), nn)
  expect_identical(knn_neighbors(as(x, "TsparseMatrix"), n_neighbors = 5), nn)
  expect_identical(knn_neighbors(x, n_neighbors = 5, threads = 1), nn)
  # stored zeros are not partners
  y <- x
  y@x[1:10] <- 0
  expect_identical(knn_neighbors(y, n_neighbors = 5),
                   knn_neighbors(Matrix::drop0(y), n_neighbors = 5))
})

test_that("equal items do not all have the same neighbours", {
  x <- matrix(1, 3, 50)
  nn <- knn_neighbors(x, n_neighbors = 4)
  expect_true(all(nn$dist < 1e-6))
  expect_equal(tabulate(nn$idx[, -1], 50), rep(3, 50))
})

test_that("invalid input is refused", {
  x <- planted()$x
  y <- x
  y@x[1] <- NA
  expect_error(knn_neighbors(y), "missing or infinite")
  expect_error(knn_neighbors(-x, metric = "normalised_weighted_jaccard"), "not negative")
  expect_error(knn_neighbors(as.data.frame(as.matrix(x))), "recognise")
  expect_error(knn_neighbors(x, n_neighbors = 1), "at least 2")
  expect_error(knn_neighbors(x, n_neighbors = 2.5), "whole number")
  expect_error(knn_neighbors(x[, 1, drop = FALSE]), "at least 2 items")
})

test_that("weighted Jaccard matches coconat", {
  skip_if_not_installed("coconat")
  skip_if_not("jaccard_sim" %in% getNamespaceExports("coconat") &&
                "normalise" %in% names(formals(coconat::jaccard_sim)))
  x <- planted()$x
  d <- suppressWarnings(
    coconat::jaccard_sim(x, weighted = TRUE, normalise = TRUE, distance = TRUE))
  nn <- knn_neighbors(x, n_neighbors = 11, metric = "normalised_weighted_jaccard")
  expect_equal(unname(nn$dist[, -1]), nearest(d, 10), tolerance = 1e-5)
})
