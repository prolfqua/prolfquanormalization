#' Correct intensity-dependent bias in log2 matrices
#'
#' @param x Numeric matrix of log2 intensities, features in rows and samples
#'   in columns. NA indicates a missing measurement. Zero is a valid log2 value.
#' @return A normalized log2 matrix retaining the input dimensions, identifiers
#'   and missing entries.
#' @details RLR fits each sample against the feature-wise median with
#'   [MASS::rlm()] and inverts the fitted line. RlrMA regresses the difference
#'   from that reference on the reference and subtracts the fitted difference.
#'   LoessF performs three iterations of fast cyclic loess, using the mean
#'   log2 intensity of each feature as the reference in each iteration.
#' @references [PRONE normalization methods](https://doi.org/10.1093/bib/bbaf201).
#' @examples
#' r <- seq(8, 20, length.out = 100)
#' x <- cbind(A = r, B = 1 + r * 0.8, C = r + sin(r))
#' normalize_rlr(x)
#' normalize_rlrma(x)
#' normalize_loessf(x)
#' @export
normalize_rlr <- function(x) {
  robust_normalize(x, differences = FALSE)
}

#' @rdname normalize_rlr
#' @export
normalize_rlrma <- function(x) {
  robust_normalize(x, differences = TRUE)
}

robust_normalize <- function(x, differences) {
  check_matrix(x)
  reference <- apply(x, 1L, stats::median, na.rm = TRUE)
  for (j in seq_len(ncol(x))) {
    observed <- !is.na(x[, j])
    r <- reference[observed]
    y <- x[observed, j]
    if (length(unique(r)) < 2L) stop("Need two distinct reference values for sample column ", j, ".")
    response <- if (differences) y - r else y
    fit <- MASS::rlm(cbind(1, r), response)
    if (differences) {
      x[observed, j] <- y - fit$fitted.values
    } else {
      slope <- fit$coefficients[2L]
      if (abs(slope) < sqrt(.Machine$double.eps)) stop("Zero RLR slope for sample column ", j, ".")
      x[observed, j] <- (y - fit$coefficients[1L]) / slope
    }
  }
  x
}

#' @rdname normalize_rlr
#' @export
normalize_loessf <- function(x) {
  check_matrix(x)
  # limma's fast cyclic loess with its adaptive span and no prior weights.
  span <- min(1, 0.3 + 0.7 * (50 / nrow(x))^(1 / 3))
  for (iteration in seq_len(3L)) {
    reference <- rowMeans(x, na.rm = TRUE)
    for (j in seq_len(ncol(x))) {
      idx <- which(!is.na(x[, j]))
      idx <- idx[order(reference[idx])]
      difference <- x[idx, j] - reference[idx]
      trend <- stats::lowess(reference[idx], difference, f = span)$y
      x[idx, j] <- x[idx, j] - trend
    }
  }
  x
}
