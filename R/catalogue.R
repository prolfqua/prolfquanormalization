#' Available matrix normalization methods
#'
#' @return A named list of entries with a display `label`, a matrix function `fun` and
#'   `input_scale` and `output_scale` strings, either `"raw"` or `"log2"`.
#' @examples
#' methods <- normalization_methods()
#' methods$tic$fun(cbind(a = 1:5, b = 2:6))
#' @export
normalization_methods <- function() {
  entry <- function(fun, scale, label) {
    list(fun = fun, input_scale = scale, output_scale = scale, label = label)
  }
  list(
    tic = entry(normalize_tic, "raw", "TIC \u00b7 Total ion current"),
    median = entry(normalize_median, "raw", "Median scaling"),
    pqn = entry(normalize_pqn, "raw", "PQN \u00b7 Probabilistic quotient"),
    rlr = entry(normalize_rlr, "log2", "RLR \u00b7 Robust linear regression"),
    rlrma = entry(normalize_rlrma, "log2", "RlrMA \u00b7 Robust regression of differences"),
    loessf = entry(normalize_loessf, "log2", "LoessF \u00b7 Fast cyclic loess")
  )
}
