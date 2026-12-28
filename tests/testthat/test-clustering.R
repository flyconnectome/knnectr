expect_same_tree <- function(object, expected) {
  expect_equal(object$height, expected$height, tolerance = 1e-5)
  expect_equal(as.matrix(cophenetic(object)), as.matrix(cophenetic(expected)),
               tolerance = 1e-5)
}

test_that("dendrograms match hclust if every pair is linked", {
  x <- planted()$x
  d <- as.dist(cosine_dist(x))
  nn <- all_pairs(x)
  expect_same_tree(knn_ward(x, nn), hclust(d, method = "ward.D"))
  expect_same_tree(knn_average(nn), hclust(d, method = "average"))
  nn <- all_pairs(x, metric = "euclidean")
  euclidean <- dist(t(as.matrix(x)))
  expect_same_tree(knn_ward(x, nn, metric = "euclidean"), hclust(euclidean, "ward.D2"))
  expect_same_tree(knn_average(nn, far = 1e6), hclust(euclidean, "average"))
})

test_that("results are complete hclust objects", {
  p <- planted()
  for (hc in list(knn_ward(p$x, knn_neighbors(p$x, 10)),
                  knn_average(knn_neighbors(p$x, 10)))) {
    expect_s3_class(hc, "hclust")
    expect_equal(sort(hc$order), 1:120)
    expect_equal(hc$labels, colnames(p$x))
    expect_false(is.unsorted(hc$height))
    # as.dendrogram and rect.hclust need items to be next to each other in order
    expect_equal(labels(as.dendrogram(hc)), hc$labels[hc$order])
  }
})

test_that("few neighbours are enough to find planted types", {
  p <- planted()
  hc <- knn_ward(p$x, knn_neighbors(p$x, 10))
  expect_equal(nrow(unique(cbind(cutree(hc, 6), p$type))), 6)
  # rows instead of columns, and neighbours found on the way
  tx <- Matrix::t(p$x)
  expect_same_tree(knn_ward(tx, transpose = TRUE), knn_ward(p$x))
})

test_that("items without links are joined at the top", {
  x <- Matrix::Diagonal(6)
  hc <- knn_ward(x, knn_neighbors(x, 2))
  expect_equal(length(hc$height), 5)
  expect_equal(sort(hc$order), 1:6)
  two <- knn_ward(x[, 1:2], knn_neighbors(x[, 1:2], 2))
  expect_equal(two$merge, matrix(c(-1L, -2L), 1))
  expect_equal(two$height, 1, tolerance = 1e-6)
})

test_that("invalid input is refused", {
  x <- planted()$x
  nn <- knn_neighbors(x, 5)
  expect_error(knn_ward(x[, 1:10], nn), "10 items, but `nn` has 120")
  expect_error(knn_average(knn_neighbors(x, 5, metric = "euclidean")), "far")
  expect_error(knn_average(list(idx = 1)), "must be a list")
  unlisted <- list(idx = nn$idx[, -1], dist = nn$dist[, -1])
  expect_error(knn_ward(x, unlisted), "each item itself")
})
