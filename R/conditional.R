# SPDX-License-Identifier: GPL-2.0-only
## Conditional-test algorithms other than the quantile-regression CT in R/ct.R:
##   ct_block()    conditional t,  block quantile envelope
##   cf_quantreg() conditional F,  quantile regression
##   cf_block()    conditional F,  block quantile envelope
## plus the one-way ANOVA used for F statistics.  Each has three engines: "R" (pure-R
## reference), "rcpp_idx" (residuals drawn in R, statistics in C++) and "rcpp_fused"
## (drawing and statistics in C++, src/ct_core.cpp); same random stream, same results.
## All functions take features in ROWS and samples in COLUMNS, and return the
## matrix form of ct2(): columns T (statistic), Curve<level>..., Sp, for all
## features, with attribute "perfect"; non-kept features have zero rows.

## ---- one-way ANOVA per row ------------------------------------------------------------
## F statistics, within-class sums of squares and the root mean square error
## sqrt(SSW / (n - k)).  g: factor without
## empty levels.
anova_rows <- function(x, g) {
  nk <- tabulate(g); k <- length(nk); n <- ncol(x); gi <- as.integer(g)
  ## class means, rows x classes; sums as in rsum() (sequential, independent of the BLAS)
  cm <- matrix(0, nrow(x), k, dimnames = list(rownames(x), NULL))
  for (cl in seq_len(k)) cm[, cl] <- rsum(x[, gi == cl, drop = FALSE]) / nk[cl]
  xm <- rmean(x)
  bss <- rsum((cm - xm)^2, nk)
  ssw <- rowSums((x - cm[, as.integer(g), drop = FALSE])^2)  # direct, never negative
  list(F = (bss / (k - 1)) / (ssw / (n - k)), ssw = ssw, bss = bss, rmse = sqrt(ssw / (n - k)), df1 = k - 1, df2 = n - k)
}

## feature classes for F statistics, scale-free as ct_gene_class():
## "constant" (no variation at all), "perfect" (no within-class variation
## relative to the overall SD: classes separated without error) or "kept"
f_gene_class <- function(x, g, a = anova_rows(x, g), rel = 1e-8) {
  xsd <- rsd(x)
  const <- rowSums(x != x[, 1]) == 0 | !(xsd > 0)
  out <- ifelse(const, "constant", ifelse(!(a$rmse > rel * xsd), "perfect", "kept"))
  unname(out)
}

## p-values of the one-way ANOVA F test (weighting = "test" with >= 3 classes):
## constant features p = 1, perfect separators p = 0 (as the t-test path gives them)
runf <- function(x, gr) {
  g <- droplevels(factor(gr))
  a <- anova_rows(x, g)
  cl <- f_gene_class(x, g, a)
  p <- stats::pf(a$F, a$df1, a$df2, lower.tail = FALSE)      # upper tail keeps precision for large F
  p[cl == "constant"] <- 1
  p[cl == "perfect"] <- 0
  p
}

## check used by the CF block algorithm: smooth.spline() must have enough distinct knots
checked_spline <- function(fit, at, decreasing, what) {
  if (length(fit$x) < 20L)
    stop(sprintf("%s: only %d distinct values for the monotone smoothing step (at least 20 are needed); use more features or method = 'quantreg'",
                 what, length(fit$x)), call. = FALSE)
  monotone_spline_at(fit, at, decreasing)
}

## ---- quantile envelope (block estimator) ---------------------------------------------
## x, y: simulated log scale and log statistic; x0: observed log scale.  Blocks of m
## points by x; per-level smooth of the block quantile about the block median,
## rescaled to the empirical coverage; returned at x0 on the log scale.
quantile_envelope <- function(x, y, x0, qi, m = 20L, dg = 8) {
  ok <- is.finite(x) & is.finite(y)                          # log(0) would stop smooth.spline()
  if (!all(ok)) { x <- x[ok]; y <- y[ok] }
  n <- length(x); n1 <- n %/% m
  if (n1 <= dg) stop(sprintf("method = 'block': %d usable simulated values are too few for the quantile envelope", n), call. = FALSE)
  i <- sort(sample(n, m * n1))
  i <- sort.list(x)[i]
  xp <- array(x[i], c(m, n1))
  yb <- array(y[i], c(m, n1))
  ybs <- apply(yb, 2, sort)
  xq <- apply(yb, 2, stats::quantile, qi)
  if (length(qi) == 1L) xq <- matrix(xq, 1L)
  xp2 <- colMeans(xp)
  xmed <- ybs[round(m / 2), ]
  xq <- t(t(xq) - xmed)
  ymed <- stats::predict(stats::smooth.spline(xp2, xmed, df = dg), x)$y
  y1 <- y - ymed
  one <- function(j) {
    sp <- stats::smooth.spline(xp2, xq[j, ], df = dg)
    w <- stats::predict(sp, x)$y
    kc <- stats::quantile(y1 / w, if (qi[j] > 0.5) qi[j] else 1 - qi[j])
    stats::predict(stats::smooth.spline(x, w * kc + ymed), x0)$y
  }
  do.call(cbind, lapply(seq_along(qi), one))
}

## ---- conditional t, block estimator -----------------------------------------------------
ct_block <- function(x, y, qi = c(0.5, 0.9, 0.95, 0.99, 0.999), engine = "rcpp_fused") {
  if (!is.matrix(x)) x <- matrix(x, ncol = 1)
  if (!is.matrix(y)) y <- matrix(y, ncol = 1)
  x <- toarray(x); y <- toarray(y)
  xsd <- rsd(cbind(x, y)); spw <- rsp(x, y)
  gc_ <- ct_gene_class(x, y, xsd, spw)
  perfect <- gc_ == "perfect"; isp <- gc_ == "kept"
  nr <- sum(isp)
  if (nr < 60L) stop(sprintf("ct_test(method = 'block') needs at least 60 features with within-class variance (has %d); use method = 'quantreg'", nr), call. = FALSE)
  xx <- x[isp, , drop = FALSE]; yy <- y[isp, , drop = FALSE]; xsp <- spw[isp]
  dd <- dim(xx); dy <- dim(yy)
  xt <- welch_t(xx, yy)                                      # Welch t, observed and simulated
  pool <- abs(xt) < 1
  if (!any(pool)) stop("CT block: empty null residual pool -- no feature has |t| < 1", call. = FALSE)
  u <- cbind(xx[pool, , drop = FALSE], yy[pool, , drop = FALSE])
  u <- (u - rmean(u)) / rsd(u)
  L <- length(u)
  n1 <- dd[2]; n2 <- dy[2]
  blk <- function(d) {                                       # a pool smaller than the block is resampled
    N <- prod(d)
    if (L >= N) array(sample(u), d) else array(u[sample.int(L, N, replace = TRUE)], d)
  }
  blk_idx <- function(d) {
    N <- prod(d)
    array(if (L >= N) sample.int(L)[seq_len(N)] else sample.int(L, N, replace = TRUE), d)
  }
  ## nb simulated blocks with scales s: pooled SDs (final = FALSE) or list(t, sp) (final = TRUE)
  sim <- function(s, nb, final) {
    if (engine == "rcpp_fused") return(.Call(C_ct_block_sim, u, nr, n1, n2, s, as.integer(nb), as.integer(final)))
    if (engine == "rcpp_idx") {
      i1 <- i2 <- vector("list", nb)
      for (i in seq_len(nb)) { i1[[i]] <- blk_idx(dd); i2[[i]] <- blk_idx(dy) }
      return(.Call(C_ct_stats_idx, u, as.integer(do.call(rbind, i1)), as.integer(do.call(rbind, i2)), nr * as.integer(nb), n1, n2, rep(s, nb), as.integer(final)))
    }
    a1 <- a2 <- vector("list", nb)
    for (i in seq_len(nb)) { a1[[i]] <- blk(dd) * s; a2[[i]] <- blk(dy) * s }
    x1 <- do.call(rbind, a1); x2 <- do.call(rbind, a2)
    if (final) list(t = welch_t(x1, x2), sp = rsp(x1, x2)) else rsp(x1, x2)
  }
  sxps <- sort(xsp); xspp <- xsp
  for (l in 1:20) {
    xsp0 <- xspp
    xsps <- sample(xsp0, replace = FALSE)
    xsp1 <- sim(xsps, 10L, FALSE)
    xsps <- sort(xsp1)[(1:nr) * 10 - 5]
    xspp <- scale_map(xsps, sxps, sort(xsp0), "CT block")
  }
  xsps <- sample(xspp, replace = FALSE)
  fb <- sim(xsps, 3L, TRUE)
  xt1 <- fb$t; xsp1 <- fb$sp
  cur <- quantile_envelope(log(xsp1), log(abs(xt1)), log(xsp), qi)
  out <- cbind(abs(xt), exp(cur), xsp)
  res <- array(0, c(nrow(x), ncol(out)), dimnames = list(rownames(x), c("T", paste("Curve", qi, sep = ""), "Sp")))
  res[isp, ] <- out
  attr(res, "perfect") <- perfect
  res
}

## ---- conditional F, quantile-regression estimator -------------------------------------------
cf_quantreg <- function(x, gr, qi = c(0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99, 0.999), sampler = "sample.int", engine = "rcpp_fused") {
  draw <- if (sampler == "lattice") lattice_index else function(L, N) sample.int(L, N, replace = TRUE)
  kind <- RNGkind()[1]; lec <- as.integer(kind == "L'Ecuyer-CMRG")
  smp_code <- if (sampler == "lattice" && kind %in% c("Mersenne-Twister", "L'Ecuyer-CMRG")) 1L else 0L
  x <- toarray(x); g <- droplevels(factor(gr))
  a <- anova_rows(x, g); cl <- f_gene_class(x, g, a)
  perfect <- cl == "perfect"; isp <- cl == "kept"
  if (!any(isp)) stop("CF: no feature has positive within-class variance in this sample", call. = FALSE)
  xx <- x[isp, , drop = FALSE]; xt <- a$F[isp]; xsp <- a$rmse[isp]
  n <- nrow(xx); mx <- ncol(xx)
  pool <- xt < 1.5
  if (!any(pool)) stop("CF: empty null residual pool -- no feature has F < 1.5", call. = FALSE)
  u <- xx[pool, , drop = FALSE]
  u <- (u - rmean(u)) / rsd(u)
  L <- length(u)
  gi <- as.integer(g) - 1L; nc <- nlevels(g)
  sim <- function(R, s) {                                    # R simulated features, scales s recycled along the rows
    if (engine == "rcpp_fused") return(.Call(C_cf_sim_draw, u, as.integer(R), mx, s, gi, nc, smp_code, lec))
    z <- array(u[draw(L, R * mx)], c(R, mx)) * s
    if (engine == "rcpp_idx") .Call(C_cf_stats, z, gi, nc) else anova_rows(z, g)
  }
  k <- 10
  xspp <- sxps <- sort(xsp)
  flo <- sxps[1] / 10
  for (l in 1:5) {
    xsp1 <- sim(k * 2 * n, rep(xspp, 2))$rmse
    xsps <- sort(xsp1)[(1:n) * 2 * k - k]
    xspp <- sort(pmax(xspp + 1 / l * (sxps - xsps), flo))    # scales stay positive
  }
  k <- 30; kk <- 40000
  xsps <- sample(xspp, replace = FALSE)
  a1 <- sim(n * k, xsps)
  kk <- min(jj <- length(a1$rmse), kk)
  i <- if (jj == kk) seq_len(jj) else round(seq(from = jj / kk, to = jj + 1 - jj / kk, length = kk))
  l1 <- log(a1$rmse[i]); l2 <- log(abs(a1$F[i]))
  ok <- is.finite(l1 + l2)
  if (sum(ok) < 50L) stop("CF: too few usable simulated values for the quantile regression", call. = FALSE)
  l1 <- l1[ok]; l2 <- l2[ok]
  ccc <- quantreg::rq(l2 ~ l1 + I(l1^2) + I(l1^3), qi)$coef
  m1 <- log(xsp)
  out <- cbind(xt, exp(cbind(1, m1, m1^2, m1^3) %*% ccc), xsp)
  res <- array(0, c(nrow(x), ncol(out)), dimnames = list(rownames(x), c("T", paste("Curve", qi, sep = ""), "Sp")))
  res[isp, ] <- out
  attr(res, "perfect") <- perfect
  res
}

## ---- conditional F, block estimator ---------------------------------------------------------
cf_block <- function(x, gr, qi = 0.5 + c(0.25, 0.5, 0.9, 0.975, 0.99, 0.999) / 2, engine = "rcpp_fused") {
  x <- toarray(x); g <- droplevels(factor(gr))
  a <- anova_rows(x, g); cl <- f_gene_class(x, g, a)
  perfect <- cl == "perfect"; isp <- cl == "kept"
  nr <- sum(isp)
  if (nr < 20L) stop(sprintf("cf_test(method = 'block') needs at least 20 features with within-class variance (has %d); use method = 'quantreg'", nr), call. = FALSE)
  o <- sort.list(g)                                          # columns sorted by class
  xx <- x[isp, o, drop = FALSE]; sgr <- g[o]; xf <- a$F[isp]; xmse <- a$rmse[isp]
  nk <- tabulate(sgr); lv <- seq_along(nk); idx <- as.integer(sgr)
  ## residuals centred within class and standardized; columns sorted by class
  r <- xx
  for (i in lv) { j <- idx == i; r[, j] <- xx[, j, drop = FALSE] - rmean(xx[, j, drop = FALSE]) }
  r <- r / xmse
  sim <- function(scales, reps) {                            # reps simulations, one after the other
    if (engine == "rcpp_fused") return(.Call(C_cf_sim_perm, r, nk, scales, as.integer(reps)))
    fs <- ss <- vector("list", reps)
    for (b in seq_len(reps)) {
      z <- matrix(0, nr, ncol(r))
      for (i in lv) { j <- idx == i; z[, j] <- array(sample(r[, j, drop = FALSE]), c(nr, nk[i])) }
      a <- if (engine == "rcpp_idx") .Call(C_cf_stats, z * scales, idx - 1L, length(nk)) else anova_rows(z * scales, sgr)
      fs[[b]] <- a$F; ss[[b]] <- a$rmse
    }
    list(F = unlist(fs), rmse = unlist(ss))
  }
  xmses <- sample(xmse, replace = FALSE)
  v <- sim(xmses, 10L)$rmse
  xmses <- sort(v)[(1:nr) * 10 - 5]
  sxmse <- sort(xmse)
  xspp <- checked_spline(smooth.spline(xmses, sxmse), sxmse, FALSE, "CF block")
  xmses <- sample(xspp, replace = FALSE)
  b <- sim(xmses, 20L); f1 <- b$F; s1 <- b$rmse
  ok <- is.finite(f1) & is.finite(s1) & s1 > 0 & f1 > 0
  f1 <- f1[ok]; s1 <- s1[ok]
  i <- sort.list(s1)
  n <- length(s1)
  mm <- 1000L
  if (n %/% mm < 20L) mm <- n %/% 20L                        # at least 20 blocks
  n1 <- n %/% mm; n <- mm * n1
  s2 <- array(s1[i][seq_len(n)], c(mm, n1)); f2 <- array(f1[i][seq_len(n)], c(mm, n1))
  xq <- apply(f2, 2, stats::quantile, qi)
  xp <- log(colMeans(s2))
  cur <- do.call(cbind, lapply(seq_along(qi), function(q)
    checked_spline(smooth.spline(xp, log(xq[q, ]), df = 7), log(xmse), TRUE, "CF block")))
  out <- cbind(xf, exp(cur), xmse)
  res <- array(0, c(nrow(x), ncol(out)), dimnames = list(rownames(x), c("T", paste("Curve", qi, sep = ""), "Sp")))
  res[isp, ] <- out
  attr(res, "perfect") <- perfect
  res
}

## ---- p-values for a conditional test, shared by the standalone functions and erf() ----------
finish_cond <- function(ct, x, label) {
  p <- ctpval(ct)
  p[attr(ct, "perfect")] <- 0
  bad <- which(!is.finite(p))
  if (length(bad)) {
    nm <- rownames(x)[bad]; if (is.null(nm)) nm <- bad
    stop(sprintf("%s weights: %d non-finite p-value(s) (features %s); the conditional curves could not be evaluated for them",
                 label, length(bad), paste(utils::head(nm, 5), collapse = ", ")))
  }
  list(ct = ct, p = p)
}
ct_block_pvalues <- function(x, gr, engine = "rcpp_fused") {
  y1 <- as.numeric(factor(gr))
  finish_cond(ct_block(x[, y1 == 1, drop = FALSE], x[, y1 == 2, drop = FALSE], engine = engine), x, "CT")
}
cf_pvalues <- function(x, gr, method = "quantreg", sampler = "lattice", engine = "rcpp_fused")
  finish_cond(if (method == "block") cf_block(x, gr, engine = engine) else cf_quantreg(x, gr, sampler = sampler, engine = engine), x, "CF")
