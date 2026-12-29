test_that("RLR rescales residuals while RlrMA preserves them", {
  r <- 1:7
  # These residuals are orthogonal to both the intercept and the reference.
  e <- c(1, -1, -1, 0, 1, 1, -1)
  x <- cbind(ref = r, copy = r, sample = 2 + 0.8 * r + e)
  expect_equal(normalize_rlr(x)[, 3], r + e / 0.8)
  expect_equal(normalize_rlrma(x)[, 3], r + e)
})

test_that("matched features reproduce the PRONE regression definitions", {
  set.seed(41)
  x <- matrix(rnorm(600, 18, 2), 100, dimnames = list(paste0("f", 1:100), letters[1:6]))
  x[1, ] <- NA
  x[3, 2] <- NA
  x[6, 3] <- 0
  x[10, 4] <- 45
  reference <- apply(x, 1, median, na.rm = TRUE)
  a <- b <- x
  for (j in 1:ncol(x)) {
    y <- x[, j]
    fit <- MASS::rlm(y ~ reference, na.action = na.exclude)
    a[, j] <- (y - coef(fit)[1]) / coef(fit)[2]
    diff_fit <- MASS::rlm(I(y - reference) ~ reference, na.action = na.exclude)
    b[, j] <- y - predict(diff_fit)
  }
  expect_equal(normalize_rlr(x), a, tolerance = 1e-10)
  expect_equal(normalize_rlrma(x), b, tolerance = 1e-10)
  expect_error(normalize_rlr(cbind(1:4, 1:4, rep(2, 4))), "slope")
  expect_error(normalize_rlrma(matrix(1, 5, 3)), "distinct")
})

test_that("LoessF reproduces the fast cyclic correction and trend in limma", {
  skip_if_not_installed("limma")
  r <- seq(10, 25, length.out = 144)
  x <- cbind(A = r + sin(r), B = r - 0.1 * cos(r), C = 1.1 * r + sin(3 * r))
  rownames(x) <- paste0("p", seq_along(r))
  x[6, 1] <- NA
  x[10, ] <- NA
  x <- x[order(sin(2 * r)), ]
  expected <- limma::normalizeCyclicLoess(x, method = "fast")
  expect_equal(normalize_loessf(x), expected, tolerance = 1e-10)
  expect_equal(x - normalize_loessf(x), x - expected, tolerance = 1e-10)
})
