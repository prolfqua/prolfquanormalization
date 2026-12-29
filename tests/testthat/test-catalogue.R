test_that("the catalogue describes both matrix scales and preserves identities", {
  methods <- normalization_methods()
  expect_identical(names(methods), c("tic", "median", "pqn", "rlr", "rlrma", "loessf"))
  x <- cbind(A = 1:32, B = (1:32)^1.1, C = (1:32)^0.9)
  rownames(x) <- paste0("r", 1:32)
  x[2, 3] <- NA
  for (name in names(methods)) {
    entry <- methods[[name]]
    expect_true(is.character(entry$label) && length(entry$label) == 1L && nzchar(entry$label))
    scale <- if (name %in% c("tic", "median", "pqn")) "raw" else "log2"
    expect_identical(entry$input_scale, scale)
    expect_identical(entry$output_scale, scale)
    result <- entry$fun(if (scale == "raw") x else log2(x))
    expect_identical(dimnames(result), dimnames(x))
    expect_identical(is.na(result), is.na(x))
  }
})
