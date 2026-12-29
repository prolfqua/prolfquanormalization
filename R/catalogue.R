#' Available matrix normalization methods
#'
#' @return A named list of entries with a matrix function `fun` and
#'   `input_scale` and `output_scale` strings, either `"raw"` or `"log2"`.
#' @examples
#' methods <- normalization_methods()
#' methods$tic$fun(cbind(a = 1:5, b = 2:6))
#' @export
normalization_methods <- function() {
  entry <- function(fun, scale) list(fun = fun, input_scale = scale, output_scale = scale)
  list(
    tic = entry(normalize_tic, "raw"),
    median = entry(normalize_median, "raw"),
    pqn = entry(normalize_pqn, "raw"),
    rlr = entry(normalize_rlr, "log2"),
    rlrma = entry(normalize_rlrma, "log2"),
    loessf = entry(normalize_loessf, "log2")
  )
}
