# SPDX-License-Identifier: GPL-2.0-only
## Conditional-t (CT) and test weights: ct2()/runct()/runt()/wcomp().  The statistic of
## ct2() is Welch's t, for the observed and the simulated data, conditioned on the pooled
## SD; runt() uses the pooled t.
##
## engine = "R"          pure-R reference
##          "rcpp_idx"   residual indices drawn in R, statistics in C++
##          "rcpp_fused" sampling + statistics in C++ (default; same random
##                       stream as "R" for the same sampler)
## sampler = "sample.int" (R's default index sampler) or "lattice" (exact-uniform,
##          one uniform per index; a different stream than "sample.int").

## Minimum CT fitting budget.  The final null simulation and the quantile regression use
## target = max(fit_points, min(nr, 10000)) points (nr = usable features), with nr * Mf
## simulated rows, Mf = ceiling(target / nr).  The scale calibration is not affected.
check_fit_points <- function(v) {
  if (!is.numeric(v) || length(v) != 1 || !is.finite(v) || v != round(v) || v < 1 || v > 1e7)
    stop("ct_fit_points must be a whole number of points between 1 and 1e7", call. = FALSE)
  as.integer(v)
}
ct_fit_target <- function(nr, fit_points) {
  max(as.integer(fit_points), min(nr, 10000L))
}

ct2 <- function(x, y, qi = c(0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99, 0.999, .9999), sampler = "sample.int", engine = "rcpp_fused",
                fit_points = 5000L) {
  kind <- RNGkind()[1]
  lec <- kind == "L'Ecuyer-CMRG"
  lat <- sampler == "lattice" && kind %in% c("Mersenne-Twister", "L'Ecuyer-CMRG")
  smp_code <- if (lat) 1L else 0L
  draw <- if (sampler == "lattice") lattice_index else function(L, N) sample.int(L, N, replace = TRUE)
  if (!is.matrix(x)) x <- matrix(x, ncol = 1)
  if (!is.matrix(y)) y <- matrix(y, ncol = 1)
  x <- toarray(x)
  y <- toarray(y)
  xsd <- rsd(cbind(x, y))
  spw <- rsp(x, y)
  gc_ <- ct_gene_class(x, y, xsd, spw)
  perfect <- gc_ == "perfect"
  isp <- gc_ == "kept"
  if (!any(isp)) stop("CT weights: no gene with positive within-class variance in this in-bag sample")
  if (sum(isp) < 5L) stop(sprintf("CT weights: only %d feature(s) with within-class variance; the quantile curves are cubic in the scale and need at least 5", sum(isp)), call. = FALSE)
  xx <- x[isp, , drop = FALSE]
  yy <- y[isp, , drop = FALSE]
  xsp <- spw[isp]
  nr <- nrow(xx); dd <- dim(xx); dy <- dim(yy)
  n1 <- dd[2]; n2 <- dy[2]
  target <- ct_fit_target(nr, fit_points)
  Mf <- as.integer(ceiling(target / nr))                      # 1 unless more points than features are needed
  Rf <- nr * Mf
  xt <- welch_t(xx, yy)
  xspp <- xsp
  pool <- abs(xt) < 1
  if (!any(pool)) stop("CT weights: empty null residual pool -- no gene has |t| < 1 in this in-bag sample")
  u <- cbind(xx[pool, , drop = FALSE], yy[pool, , drop = FALSE])
  u <- (u - rmean(u)) / rsd(u)
  L <- length(u)
  d1 <- c(2 * nr, n1); N1 <- prod(d1)
  d2 <- c(2 * nr, n2); N2 <- prod(d2)
  sxps <- sort(xsp)
  for (l in 1:5) {
    xsp0 <- xspp
    xsps <- sample(xsp0, replace = FALSE)
    xsps2 <- rep(xsps, 2)
    if (engine == "rcpp_fused") {
      xsp1 <- .Call(C_ct_sim_blocks, u, 2L * nr, n1, n2, xsps2, 5L, smp_code, as.integer(lec))
    } else {
      xsp1 <- vector("list", 5)
      for (i in 1:5) {
        if (engine == "rcpp_idx") {
          i1 <- draw(L, N1); i2 <- draw(L, N2)
          xsp1[[i]] <- .Call(C_ct_stats_idx, u, as.integer(i1), as.integer(i2), 2L * nr, n1, n2, xsps2, 0L)
        } else {
          x1 <- u[draw(L, N1)]; dim(x1) <- d1; x1 <- x1 * xsps2
          x2 <- u[draw(L, N2)]; dim(x2) <- d2; x2 <- x2 * xsps2
          xsp1[[i]] <- rsp(x1, x2)
        }
      }
      xsp1 <- unlist(xsp1, use.names = FALSE)
    }
    xsps <- sort(xsp1)[(1:nr) * 10 - 5]
    xspp <- scale_map(xsps, sxps, sort(xsp0), "CT")
  }
  xsps <- sample(xspp, replace = FALSE)
  sf <- if (Mf == 1L) xsps else rep(xsps, Mf)                 # scales of the Rf final rows
  if (engine == "rcpp_fused") {
    fb <- .Call(C_ct_sim_final, u, Rf, n1, n2, sf, smp_code, as.integer(lec))
    xt1 <- fb$t; xsp1 <- fb$sp
  } else if (engine == "rcpp_idx") {
    i1 <- draw(L, if (Mf == 1L) prod(dd) else Rf * n1); i2 <- draw(L, if (Mf == 1L) prod(dy) else Rf * n2)
    fb <- .Call(C_ct_stats_idx, u, as.integer(i1), as.integer(i2), Rf, n1, n2, sf, 1L)
    xt1 <- fb$t; xsp1 <- fb$sp
  } else {
    xnn1 <- u[draw(L, if (Mf == 1L) prod(dd) else Rf * n1)]; dim(xnn1) <- c(Rf, n1); xnn1 <- xnn1 * sf
    xnn2 <- u[draw(L, if (Mf == 1L) prod(dy) else Rf * n2)]; dim(xnn2) <- c(Rf, n2); xnn2 <- xnn2 * sf
    xt1 <- welch_t(xnn1, xnn2)
    xsp1 <- rsp(xnn1, xnn2)
  }
  i <- sample(length(xsp1), min(length(xsp1), target))
  l1 <- log(xsp1[i])
  l2 <- log(abs(xt1[i]))
  bad <- !is.finite(l1) | !is.finite(l2)
  if (any(bad))                                              # explicit: nothing is discarded or retried
    stop(sprintf("CT weights: %d of %d simulated null statistics have |t| = 0 (%d) or a zero pooled SD (%d), so their logarithm is -Inf and the quantile regression cannot be fitted. This happens when the residual pool is very small (%d values from %d feature(s)): two simulated groups can then have exactly equal means. No result is returned.",
                 sum(bad), length(bad), sum(xt1[i] == 0), sum(xsp1[i] == 0), L, sum(pool)), call. = FALSE)
  ccc <- quantreg::rq(l2 ~ l1 + I(l1^2) + I(l1^3), qi)$coef
  m1 <- log(xsp)
  out <- cbind(abs(xt), exp(cbind(1, m1, m1^2, m1^3) %*% ccc), xsp)
  dimnames(out) <- list(rownames(xx), c("T", paste("Curve", qi, sep = ""), "Sp"))
  pts <- c(usable_features = nr, fit_target = target, final_points = length(xsp1), fit_points = length(i),
           calib_points_per_iteration = 10 * nr, residual_pool_values = L)
  if (all(isp)) { attr(out, "perfect") <- perfect; attr(out, "points") <- pts; return(out) }
  res <- array(0, c(nrow(x), ncol(out)), dimnames = list(rownames(x), colnames(out)))
  res[isp, ] <- out
  attr(res, "perfect") <- perfect
  attr(res, "points") <- pts
  res
}

## CT statistics and p-values for features in ROWS of x (columns = samples).
## Used by erf() (through runct) and by ct_test(); returns the ct2() output and
## the p-values (perfect separators 0; constant features 1).
ct_pvalues <- function(x, gr, sampler = "sample.int", engine = "rcpp_fused", fit_points = 5000L) {
  y1 <- as.numeric(factor(gr))
  ct <- ct2(x[, y1 == 1, drop = FALSE], x[, y1 == 2, drop = FALSE], sampler = sampler, engine = engine, fit_points = fit_points)
  p <- ctpval(ct)
  p[attr(ct, "perfect")] <- 0
  bad <- which(!is.finite(p))
  if (length(bad)) {
    nm <- rownames(x)[bad]; if (is.null(nm)) nm <- bad
    stop(sprintf("CT weights: %d non-finite p-value(s) (genes %s); the CT curves could not be evaluated for them",
                 length(bad), paste(utils::head(nm, 5), collapse = ", ")))
  }
  list(ct = ct, p = p, points = attr(ct, "points"))
}
runct <- function(x, gr, sampler = "sample.int", engine = "rcpp_fused", fit_points = 5000L) {
  r <- ct_pvalues(x, gr, sampler, engine, fit_points)
  structure(r$p, points = r$points)
}

runt <- function(x, gr) {
  y1 <- as.numeric(factor(gr))
  rtt2(x[, y1 == 1, drop = FALSE], x[, y1 == 2, drop = FALSE])[, 2]
}

## p-values -> q-values -> raw weights -> normalized weights (sum 1).
## wcomp() is what erf() uses per tree; weight_steps() returns the intermediate
## quantities for the same computation (used by ct_test()).
weight_steps <- function(p, offset = 0.99, transform = "inverse") {
  raw <- wfda(p, offset, transform)
  s <- sum(raw)
  if (!is.finite(s) || !(s > 0))
    stop(sprintf("feature weights: the %s-transformed q-values sum to %s; no feature has a positive weight (all q-values are 1?)",
                 transform, format(s)), call. = FALSE)
  list(p = p, q = qvalues(p), raw = raw, weight = raw / s)
}
wcomp <- function(x, gr, offset = 0.99, fun = runt, transform = "inverse") {
  u <- fun(x, gr)
  w <- weight_steps(u, offset, transform)$weight
  if (!is.null(attr(u, "points"))) attr(w, "points") <- attr(u, "points")
  w
}

## ct_test()/cf_test(): the same steps, but if -log(q) is 0 for every feature (all
## q-values equal to 1) the statistics are still returned, with normalized weights NA and a
## status.  Only that case is caught; every other failure of weight_steps() is an error.
weight_status <- function(p, offset, transform) {
  raw <- wfda(p, offset, transform)
  s <- sum(raw)
  if (is.finite(s) && s > 0)
    return(list(p = p, q = qvalues(p), raw = raw, weight = raw / s, available = TRUE, status = "available", reason = NA_character_))
  if (transform == "neglog" && isTRUE(all(raw == 0)))
    return(list(p = p, q = qvalues(p), raw = raw, weight = rep(NA_real_, length(p)), available = FALSE, status = "all_zero",
                reason = "every q-value is 1, so -log(q) = 0 for every feature and the weights cannot be normalized"))
  weight_steps(p, offset, transform)                            # stops with its own error
}
