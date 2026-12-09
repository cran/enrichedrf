## Comparison with frozen reference files; sourced by the tests that use them.
##
## The references were produced on Windows with R 4.5.  R >= 4.6 changed two elementary
## operations in the last bit: sqrt() on vectors (the correctly rounded operation instead
## of the x87 C library) and x^3, x^4 for |x| <= 11 (multiplication instead of powl()).
## Those differences pass through the fits of the conditional tests, so a frozen value can
## legitimately differ in its last bits.  Hence:
##   * where the arithmetic is the one that wrote the references, the comparison is exact;
##   * elsewhere non-double values (features, classes, labels, counts, RNG states) must
##     still be identical, as must names, dimensions and the NA pattern, and doubles
##     must agree to ref_tol, relative to each value.
## Comparisons between engines in one session do not use this: they stay identical().
## Largest relative change measured with the new arithmetic: 2.1e-10, for -log(q) weights with q
## close to 1, whose relative error is amplified by 1 / |log(q)|; p-values moved by at most 2e-11.
## A change of the algorithm or of the random stream moves values by far more than ref_tol.
ref_tol <- 1e-8

legacy_arith <- function() {
  s <- sqrt(c(0x1.2dbe483p-4, 0x1.459d56b2p-1))
  p <- c(0x1.d57552e8p-2, -0x1.8f9803e2p+0)^3
  identical(s, c(0x1.15eea19d9e736p-2, 0x1.984e9d4130d7p-1)) &&
    identical(p, c(0x1.8aaf7aa3621fap-4, -0x1.e6cb952e2a3a6p+1))
}
ref_exact <- legacy_arith()
cat(sprintf("[ref_compare] %s; legacy arithmetic: %s; comparison: %s; quantreg %s\n", R.version.string, ref_exact,
            if (ref_exact) "exact" else sprintf("relative tolerance %g for doubles", ref_tol), as.character(utils::packageVersion("quantreg"))))

## Compares a .Random.seed with one frozen by an R without binom.kind.  R-devel records the
## new rbinom() kind in the first element, RNG + 100 N01 + 10000 Sample + 100000 Binom; the
## package never draws with rbinom().  The generator state (every element but the first, which
## reveals any change in the number of draws) must be identical, and the first element must be
## the frozen code plus exactly the current binomial kind; without binom.kind, all identical.
ref_binom_code <- function() {
  k <- RNGkind()
  if (length(k) < 4L) NA_integer_ else match(k[4L], c("Buggy BTPE", "BTPE")) - 1L
}
ref_same_rng <- function(a, b, label = deparse(substitute(a))[1], binom = ref_binom_code()) {
  if (identical(a, b)) return(invisible(TRUE))
  fail <- function(what) stop(sprintf("RNG state differs from reference: %s; %s (first element %s, frozen %s; RNGkind: %s)",
                                      label, what, format(a[1L]), format(b[1L]), paste(RNGkind(), collapse = ", ")), call. = FALSE)
  if (!is.integer(a) || !is.integer(b) || length(a) != length(b) || !identical(attributes(a), attributes(b))) fail("different type or length")
  d <- which(a[-1L] != b[-1L])
  if (length(d)) fail(sprintf("generator state: %d of %d elements differ, first at position %d", length(d), length(a) - 1L, d[1L] + 1L))
  if (is.na(binom) || b[1L] >= 100000L || a[1L] != b[1L] + 100000L * binom) fail("RNG kind code differs")
  cat(sprintf("[ref_compare] %s: generator state identical; kind code %d = frozen %d + 100000 * binom kind %d\n", label, a[1L], b[1L], binom))
  invisible(TRUE)
}

## NULL if a and b agree, otherwise a description of the first difference
ref_first_diff <- function(a, b, path = "value") {
  if (is.list(a) && is.list(b)) {
    if (!identical(names(a), names(b)) || length(a) != length(b)) return(paste0(path, ": different names or length"))
    if (!identical(attributes(a)[c("row.names", "dim", "dimnames")], attributes(b)[c("row.names", "dim", "dimnames")])) return(paste0(path, ": different row names or dimensions"))
    for (i in seq_along(a)) {
      el <- if (is.null(names(a))) sprintf("[[%d]]", i) else paste0("$", names(a)[i])
      d <- ref_first_diff(a[[i]], b[[i]], paste0(path, el))
      if (!is.null(d)) return(d)
    }
    return(NULL)
  }
  if (!is.double(a) || !is.double(b)) return(if (identical(a, b)) NULL else paste0(path, ": discrete value differs"))
  if (!identical(attributes(a), attributes(b)) || length(a) != length(b)) return(paste0(path, ": different names, dimensions or length"))
  if (!identical(is.na(a), is.na(b)) || !identical(is.nan(a), is.nan(b))) return(paste0(path, ": different NA pattern"))
  ok <- !is.na(a)
  if (!identical(a[ok] == Inf, b[ok] == Inf) || !identical(a[ok] == -Inf, b[ok] == -Inf)) return(paste0(path, ": different infinite values"))
  ok <- ok & is.finite(a)
  ad <- abs(a[ok] - b[ok]); rel <- ifelse(ad == 0, 0, ad / pmax(abs(a[ok]), abs(b[ok])))
  if (any(rel > ref_tol)) return(sprintf("%s: %d of %d values differ beyond the tolerance; first index %d; max abs %.3g; max rel %.3g", path, sum(rel > ref_tol), length(rel), which(ok)[which(rel > ref_tol)[1]], max(ad), max(rel)))
  if (any(ad > 0)) cat(sprintf("[ref_compare] %s: %d of %d values differ; max abs %.3g; max rel %.3g\n", path, sum(ad > 0), length(ad), max(ad), max(rel)))
  NULL
}

## Stops, with the first difference, unless a agrees with its frozen reference b.
ref_same <- function(a, b, label = deparse(substitute(a))[1]) {
  if (ref_exact) {
    if (!identical(a, b)) {
      ref_tol <<- 0
      stop("differs from reference: ", label, "; ", ref_first_diff(a, b), call. = FALSE)
    }
    return(invisible(TRUE))
  }
  d <- ref_first_diff(a, b)
  if (!is.null(d)) stop("differs from reference: ", label, "; ", d, call. = FALSE)
  invisible(TRUE)
}
