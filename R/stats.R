# SPDX-License-Identifier: GPL-2.0-only
## Statistical helpers.  Their exact arithmetic and operation order define the results.

toarray <- function(x) array(unlist(x), dim(x), dimnames(x))

## Row sums as one sequential left-to-right sum over the columns, in double precision;
## with column weights w, the sum of w[j] * x[, j] (each product rounded, then added).
## This is the operation order of the compiled engines (src/ct_core.cpp).  It is not
## left to %*%, whose order depends on the BLAS R is linked to: the reference BLAS
## sums in this order, but an optimised BLAS (vecLib/Accelerate, OpenBLAS, MKL) may
## sum blockwise or fuse multiply-adds, which changes the last bits and made the "R"
## engine differ from "rcpp_idx" / "rcpp_fused".  Unnamed result, as c(x %*% w).
rsum <- function(x, w = NULL) {
  s <- numeric(nrow(x))
  if (is.null(w)) for (j in seq_len(ncol(x))) s <- s + x[, j]
  else for (j in seq_len(ncol(x))) s <- s + w[j] * x[, j]
  unname(s)
}
rmean <- function(x, n = ncol(x)) rsum(x) / n
rvar <- function(x, n = ncol(x)) rsum((x - rmean(x))^2) / (n - 1)
rsd <- function(x) sqrt(rvar(x))

## pooled within-group SD (erf rsp): one sequential sum over both groups' columns
rsp <- function(x, y, n = ncol(x), m = ncol(y))
  sqrt(rsum(cbind((x - rmean(x))^2, (y - rmean(y))^2)) / (n + m - 2))

## two-sample t (pooled standard error, pooled_se()) with fixed thresholds |num| < 1e-6 & den < 1e-6 -> t = 0
rtt2 <- function(x1, x2, fu = 0, paired = FALSE, num.thresh = 10^(-6), denom.thresh = 10^(-6)) {
  if (paired | missing(x2)) {
    if (missing(x2)) x <- x1 else x <- x2 - x1
    num <- rmean(x)
    den <- t(array(fu, c(nrow(x1), length(fu)))) + rsd(x) / sqrt(ncol(x))
  } else {
    if (!is.matrix(x1)) x1 <- matrix(x1, ncol = 1)
    if (!is.matrix(x2)) x2 <- matrix(x2, ncol = 1)
    num <- (rmean(x1) - rmean(x2))
    den <- (t(array(fu, c(nrow(x1), length(fu)))) + pooled_se(x1, x2))
  }
  i <- abs(num) < num.thresh & den < denom.thresh
  num[i] <- 0
  den[i] <- 1
  tt <- c(num / den)
  cbind(T = tt, Pval = 2 - 2 * pt(abs(tt), ncol(x1) + ncol(x2) - 2))
}

## Welch two-sample t for rows of x and y: the statistic of both CT estimators, for
## observed and simulated data (test weighting uses rtt2, pooled).
## Same thresholds as rtt2: |num| < 1e-6 & den < 1e-6 gives t = 0.
welch_t <- function(x, y) {
  num <- rmean(x) - rmean(y)
  den <- sqrt(rvar(x) / ncol(x) + rvar(y) / ncol(y))
  i <- abs(num) < 1e-6 & den < 1e-6
  num[i] <- 0
  den[i] <- 1
  c(num / den)
}

## CT p-values from the CT output (T, quantile curves, Sp)
ctpval <- function(x.ct, nch = 6, tol = 10^(-10)) {
  out <- x.ct[, 1, drop = FALSE]
  isp <- !is.na(c(out)) & abs(c(out)) > tol
  xx <- x.ct[isp, , drop = FALSE]
  out[!isp, ] <- 1
  p <- ncol(xx)
  pr <- 2:(p - 1)
  x <- log(xx[, pr, drop = FALSE])
  p2 <- p - 2
  u <- as.numeric(substring(dimnames(x.ct)[[2]][pr], nch))
  y <- log(-log(1 - u))
  xm <- c(x %*% rep(1, p2) / p2)
  x2 <- (x - xm)^2 %*% rep(1, p2)
  xy <- (x - xm) %*% (y - mean(y))
  b <- xy / x2
  m <- mean(y) - b * xm
  out[isp, ] <- exp(-exp(m + b * log(abs(xx[, 1]))))
  out
}

## q-values from p-values: sort the p-values,
## average each with the next larger one (the largest is kept), multiply by
## n / rank, cap at 1 and floor at 0.001.  Returned in the original order.
qvalues <- function(x) {
  n <- length(x)
  o <- sort.list(x)
  u <- x[o]
  u <- c((u[-1] + u[-n]) / 2, u[n])
  u[o] <- u / (1:n) * n
  u[u > 1] <- 1
  u[u < 0.001] <- 0.001
  u
}
## q-values -> raw weights, then forced monotone (non-increasing) in the p-value.
##   transform = "neglog":  -log(q)        in [0, log(1000)]; q = 1 gives weight 0
##   transform = "inverse": 1/q - offset   in [1 - offset, 1000 - offset]
wfda <- function(x, offset = 0.99, transform = "inverse") {
  u <- qvalues(x)
  u <- switch(transform, inverse = 1 / u - offset, neglog = -log(u), stop("unknown q_transform: ", transform))
  fmonotone(u, -x)
}
fmonotone <- function(i, ii, n = length(i)) {
  i <- i[sort.list(ii)]
  for (j in seq_len(n)[-1]) i[j] <- max(i[j], i[j - 1])
  i[rank(ii)]
}

## weighted candidate-feature sampling without replacement (unchanged)
rsample <- function(p, mtry, w) {
  k <- NULL
  if (!is.matrix(w)) return(sample(1:p, mtry, replace = FALSE, prob = w))
  for (i in 1:ncol(w)) k <- c(k, sample(1:p, mtry, replace = FALSE, prob = w[, i]))
  sample(k, mtry, replace = FALSE)
}

## CT feature classification, scale-free
ct_gene_class <- function(x, y, xsd = rsd(cbind(x, y)), spw = rsp(x, y), rel = 1e-8) {
  cx <- rowSums(x != x[, 1]) == 0; cy <- rowSums(y != y[, 1]) == 0
  const <- (cx & cy & (x[, 1] == y[, 1])) | (!is.na(xsd) & !(xsd > 0))
  out <- ifelse(is.na(xsd) | is.na(const), "na", ifelse(const, "constant",
           ifelse((cx & cy) | !(spw > rel * xsd), "perfect", "kept")))
  unname(out)
}

## exact-uniform residual indices from one uniform each (lattice sampler); one-time per-process grid check; other RNG kinds -> sample.int()
lattice_grid_ok <- function(U, sc, lec) {
  k <- U[seq_len(min(64L, length(U)))] * sc
  if (lec) all(abs(k - round(k)) < 1e-3) else sum(k != floor(k)) <= 1L
}
lattice_index <- function(L, N) {
  if (L < 1) stop("lattice_index: empty population")
  kind <- RNGkind()[1]
  if (kind == "L'Ecuyer-CMRG") { K <- 4294967087; sc <- 4294967088; lec <- TRUE }
  else if (kind == "Mersenne-Twister") { K <- 4294967296; sc <- 4294967296; lec <- FALSE }
  else return(sample.int(L, N, replace = TRUE))
  m <- floor(K / L)
  guard <- .erf_env$lattice_guard
  if (!isTRUE(guard[[kind]])) {
    U <- runif(N)
    if (!lattice_grid_ok(U, sc, lec))
      stop("lattice sampler: unif_rand() output is not on the expected grid in this R build; use sampler = \"sample.int\"")
    assign(kind, TRUE, envir = guard)
    idx <- if (lec) floor((floor(U * sc + 0.5) - 1) / m) + 1 else floor(floor(U * sc) / m) + 1
  } else idx <- if (lec) floor((floor(runif(N) * sc + 0.5) - 1) / m) + 1 else floor(floor(runif(N) * sc) / m) + 1
  bad <- idx > L
  if (!any(bad)) return(idx)
  out <- idx[!bad]
  while (length(out) < N) out <- c(out, lattice_index(L, N - length(out)))
  out
}
