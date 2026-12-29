# prolfquanormalization

Normalize a numeric matrix with features in rows and samples in columns. Run `make install` from this directory to install the R package. It works independently of prolfqua.

```r
library(prolfquanormalization)
x <- cbind(A = c(1, 2, 3), B = c(2, 4, 6), C = c(1, 2, 15))
normalization_factors(x, "pqn")
normalize_pqn(x)
```

| Input and output | Functions |
|---|---|
| Raw intensities | `normalize_tic()`, `normalize_median()`, `normalize_pqn()` |
| Log2 intensities | `normalize_rlr()`, `normalize_rlrma()`, `normalize_loessf()` |

Use `NA` for non-detections. A literal zero counts as a measured value. TIC matches the median sample total and median normalization matches the median of sample medians. PQN applies TIC and then divides by the median quotient relative to the feature-wise reference. `normalization_factors()` reports both components. Samples with an undefined or nonpositive divisor raise an error.

RLR inverts a robust regression against the feature-wise median. RlrMA subtracts the fitted difference from the same reference. LoessF applies three passes of fast cyclic loess. The tests compare the regression and smoothing results with the [PRONE definitions](https://github.com/daisybio/PRONE/blob/4cb766caeb22e372288b7696af266032962e5854/R/NormalizationMethods.R#L439-L652) using MASS and limma.

## Optional LFQData integration

With the updated prolfqua installed, loading both packages in either order makes the additional method names available.

```r
library(prolfqua)
library(prolfquanormalization)
list_normalization_methods()
normalized <- transform_lfqdata(lfq, method = "pqn")
```

The LFQData interface treats raw zeros as non-detections. Supply raw data for `tic`, `median` and `pqn`. For `rlr`, `rlrma` and `loessf`, supply raw or log2 data. Each returns a log2 response. The default remains `robscale`.
