#' Estimate sample divisors from raw intensities
#'
#' @param x Numeric matrix with features in rows and samples in columns.
#'   Raw intensities must be nonnegative. Use NA for absent measurements.
#'   Measured zeros participate in the calculation.
#' @param method One of `"tic"`, `"median"` or `"pqn"`.
#' @return A list with a positive `divisor` per column. For PQN, `tic` and
#'   `quotient` are the two factors whose product is the divisor.
#' @details TIC matches the median of the sample totals. Median normalization
#'   matches the median of the sample medians. Probabilistic quotient normalization
#'   (PQN) first applies TIC, then divides each column by its median ratio
#'   to the row medians of the TIC-normalized matrix. Rows with missing or
#'   zero reference intensities cannot contribute ratios.
#' @references [Dieterle et al. (2006), probabilistic quotient normalization](https://doi.org/10.1021/ac051632c).
#' @examples
#' x <- cbind(A = c(1, 2, 3), B = c(2, 4, 6))
#' normalization_factors(x, "pqn")
#' normalize_median(x)
#' @export
normalization_factors <- function(x, method) {
  check_matrix(x)
  if (any(x < 0, na.rm = TRUE)) stop("Raw intensities must be nonnegative.")
  method <- match.arg(method, c("tic", "median", "pqn"))
  level <- if (method == "median") apply(x, 2L, stats::median, na.rm = TRUE) else colSums(x, na.rm = TRUE)
  check_divisor(level)
  initial <- level / stats::median(level)
  check_divisor(initial)
  if (method != "pqn") return(list(divisor = initial))

  scaled <- sweep(x, 2L, initial, "/")
  reference <- apply(scaled, 1L, stats::median, na.rm = TRUE)
  reference[is.na(reference) | reference == 0] <- NA_real_
  quotient <- apply(scaled / reference, 2L, stats::median, na.rm = TRUE)
  divisor <- initial * quotient
  check_divisor(divisor)
  list(divisor = divisor, tic = initial, quotient = quotient)
}

check_matrix <- function(x) {
  if (!is.matrix(x) || !is.numeric(x) || !length(x)) stop("Expected a nonempty numeric matrix.")
  if (any(is.infinite(x))) stop("Intensities must be finite or missing.")
  if (any(colSums(!is.na(x)) == 0L)) stop("Every sample needs at least one observation.")
}

check_divisor <- function(x) {
  bad <- which(!is.finite(x) | x <= 0)
  if (length(bad)) {
    stop("No finite positive divisor for sample column(s) ", toString(bad), ".")
  }
}

#' Normalize raw intensity matrices
#'
#' @inheritParams normalization_factors
#' @return A matrix in the original linear units with the same dimensions,
#'   identifiers and missing entries as `x`. See [normalization_factors()]
#'   for the divisors and definition of each method.
#' @examples
#' x <- cbind(A = c(1, 2, 3), B = c(2, 4, 6))
#' normalize_tic(x)
#' normalize_median(x)
#' normalize_pqn(x)
#' @export
normalize_tic <- function(x) {
  sweep(x, 2L, normalization_factors(x, "tic")$divisor, "/")
}

#' @rdname normalize_tic
#' @export
normalize_median <- function(x) {
  sweep(x, 2L, normalization_factors(x, "median")$divisor, "/")
}

#' @rdname normalize_tic
#' @export
normalize_pqn <- function(x) {
  sweep(x, 2L, normalization_factors(x, "pqn")$divisor, "/")
}
