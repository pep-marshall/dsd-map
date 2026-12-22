test_that("log2_intensities refuses data that are already on a log scale", {
  expect_error(log2_intensities(matrix(c(20, 21, 22, 23), 2)), "already log-transformed")
})

test_that("log2_intensities refuses zeros and negative values", {
  expect_error(log2_intensities(matrix(c(0, 1e5, 2e5, 3e5), 2)), "Non-positive")
})

test_that("log2_intensities transforms raw intensities", {
  x <- matrix(c(1024, 2048, 4096, 8192), 2)
  expect_equal(log2_intensities(x), log2(x))
})

test_that("median_centre gives every sample the same median and keeps differences within a sample", {
  x <- cbind(a = c(1, 2, 3, 10), b = c(5, 6, 7, 20))
  y <- median_centre(x)
  expect_equal(unname(apply(y, 2, median)), rep(mean(c(2.5, 6.5)), 2))
  expect_equal(unname(y[, "a"] - y[1, "a"]), unname(x[, "a"] - x[1, "a"]))
})

test_that("impute_half_min fills missing values with the row minimum minus 1 (half on the raw scale)", {
  x <- rbind(c(10, NA, 12), c(5, 6, NA))
  y <- impute_half_min(x)
  expect_equal(y[1, 2], 9)
  expect_equal(y[2, 3], 4)
  expect_false(anyNA(y))
})
