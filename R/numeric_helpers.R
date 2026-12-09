# SPDX-License-Identifier: GPL-2.0-only
## Pooled standard error and the monotone spline used by the scale calibration.

## Pooled standard error of the difference of two row means (the denominator of
## the pooled two-sample t statistic).
##   s_p^2 = ((n1 - 1) var1 + (n2 - 1) var2) / ((n1 - 1) + (n2 - 1)),  se = s_p sqrt(1/n1 + 1/n2)
## A group with a single column has variance NaN, and the result is NaN.
pooled_se <- function(x1, x2) {
  n1 <- ncol(x1); n2 <- ncol(x2)
  d1 <- n1 - 1; d2 <- n2 - 1
  sqrt((d1 * rvar(x1) + d2 * rvar(x2)) / (d1 + d2)) * sqrt(1 / n1 + 1 / n2)
}

## Monotone version of a smoothing-spline fit, evaluated at new points.  `fit` has components x (sorted knots) and y (fitted
## values), as returned by smooth.spline().
##   * returns one value per element of `at`, for any number of knots >= 2;
##   * decreasing = FALSE works on -y and negates the result (non-decreasing fit);
##   * y is replaced by its smallest non-increasing majorant (running maximum from
##     the right); missing values are an error;
##   * points inside the knot range: linear interpolation (stats::approx);
##   * points below / above the knot range: linear extrapolation from the first /
##     last knot with the least-squares slope of the first / last 20 knots (or of
##     all knots if there are fewer; stats::lsfit), evaluated by stats::approx between
##     that knot and the most extreme requested point.
monotone_spline_at <- function(fit, at, decreasing = TRUE) {
  kx <- fit$x
  m <- length(kx)
  if (m < 2) stop("monotone_spline_at: needs at least 2 knots")
  ky <- if (decreasing) fit$y else -fit$y
  if (anyNA(ky)) stop("monotone_spline_at: missing fitted values")
  ky <- rev(cummax(rev(ky)))
  lo_k <- min(kx); hi_k <- max(kx)
  lo_a <- min(at); hi_a <- max(at)
  below <- at < lo_k
  above <- at > hi_k
  inside <- !(below | above)
  out <- at
  if (any(inside)) out[inside] <- stats::approx(kx, ky, at[inside])$y
  if (any(below)) {
    j <- seq_len(min(20L, m))
    b <- stats::lsfit(kx[j], ky[j])$coef[2]
    out[below] <- stats::approx(c(lo_a, kx[1]), c(ky[1] - b * (kx[1] - lo_a), ky[1]), at[below])$y
  }
  if (any(above)) {
    j <- m - 0:(min(20L, m) - 1L)
    b <- stats::lsfit(kx[j], ky[j])$coef[2]
    out[above] <- stats::approx(c(kx[m], hi_a), c(ky[m], ky[m] - b * (kx[m] - hi_a)), at[above])$y
  }
  if (decreasing) out else -out
}

## The scale calibration step shared by both CT estimators: map simulated scales
## `from` to observed scales `to` with a monotone smoothing spline, evaluated at `at`.
## If smooth.spline() fails, the error says why: fewer than 4 distinct values, or the
## actual smooth.spline() failure (for example "smoothing parameter value too small"
## when an outlying scale makes the automatic smoothing choice fail).
scale_map <- function(from, to, at, label) {
  fit <- tryCatch(stats::smooth.spline(from, to), error = function(e) {
    k <- length(unique(from))
    stop(if (k < 4L)
           sprintf("%s: the scale calibration needs at least 4 distinct simulated scale values (%d here, from %d feature(s) with within-class variance)",
                   label, k, length(from))
         else
           sprintf("%s: the smoothing spline of the scale calibration failed (%s) for %d simulated scale values (%d distinct, range %.3g to %.3g; observed scales %.3g to %.3g); outlying scales can cause this",
                   label, conditionMessage(e), length(from), k, min(from), max(from), min(to), max(to)), call. = FALSE)
  })
  monotone_spline_at(fit, at, FALSE)
}
