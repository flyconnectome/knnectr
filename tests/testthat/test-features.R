test_that("combined table gives the weighted average of cosine similarities", {
  inputs <- planted(seed = 1)$x
  outputs <- planted(features = 200, seed = 2)$x
  inputs[, 1:5] <- 0
  outputs[, 4:9] <- 0 # items 4 and 5 have neither
  w <- c(sum(inputs), sum(outputs))
  d <- (cosine_dist(inputs) * w[1] + cosine_dist(outputs) * w[2]) / sum(w)
  x <- combine_features(inputs, Matrix::t(outputs))
  expect_s4_class(x, "dgCMatrix")
  expect_equal(colnames(x), colnames(inputs))
  other <- row(d) != col(d)
  expect_equal(unname(cosine_dist(x)[other]), unname(d[other]))

  nn <- knn_neighbors(x, 11)
  expect_equal(unname(nn$dist[, -1]), nearest(d, 10), tolerance = 1e-5)
  hc <- hclust(as.dist(d), method = "ward.D")
  expect_equal(knn_ward(x, all_pairs(x))$height, hc$height, tolerance = 1e-5)

  equal <- combine_features(inputs, Matrix::t(outputs), weights = c(1, 1))
  d <- (cosine_dist(inputs) + cosine_dist(outputs)) / 2
  expect_equal(unname(cosine_dist(equal)[other]), unname(d[other]))
})

test_that("combined table matches coconat", {
  skip_if_not_installed("coconat")
  inputs <- planted(seed = 1)$x
  outputs <- Matrix::t(planted(features = 200, seed = 2)$x)
  sim <- coconat::prepare_cosine_matrix(list(
    cin = coconat::cosine_sim(inputs), cout = coconat::cosine_sim(outputs, transpose = TRUE),
    win = sum(inputs), wout = sum(outputs)))
  nn <- knn_neighbors(combine_features(inputs, outputs), 11)
  expect_equal(unname(nn$dist[, -1]), nearest(1 - sim, 10), tolerance = 1e-5)
})

test_that("neurons must match", {
  x <- planted()$x
  expect_error(combine_features(x, Matrix::t(x[, 120:1])), "same neurons")
  expect_error(combine_features(x, x), "same neurons")
  expect_error(combine_features(x, Matrix::t(x), weights = c(-1, 2)), "not negative")
})
