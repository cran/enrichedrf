## Monotone spline with few knots, Welch's t in both CT estimators, compiled CF engines.
## Frozen reference outputs in tests/ref_engines.rds.
library(enrichedrf)
source("ref_compare.R")
R <- readRDS("ref_engines.rds")
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
near <- function(a, b, tol = 1e-9) stopifnot(isTRUE(all.equal(unname(a), unname(b), tolerance = tol)))
err <- function(expr, pat) { e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e))) }
warns <- function(expr, pat) { w <- character(0); v <- withCallingHandlers(expr, warning = function(z) { w <<- c(w, conditionMessage(z)); invokeRestart("muffleWarning") })
  if (!any(grepl(pat, w))) stop("expected a warning matching ", pat); v }

## ---- 1. short-scale defect ----------------------------------------------------------------
m <- enrichedrf:::monotone_spline_at
for (k in c(4, 7, 12, 19, 20, 21, 40)) for (dec in c(TRUE, FALSE)) {
  fit <- list(x = sort(runif(k, 1, 3)), y = (if (dec) -1 else 1) * sort(runif(k)))
  at <- c(0.5, seq(1, 3, length.out = 9), 3.7)
  z <- m(fit, at, dec)
  stopifnot(length(z) == length(at), !anyNA(z), all(diff(z) * (if (dec) -1 else 1) >= -1e-12))     # aligned and monotone
  ins <- at >= min(fit$x) & at <= max(fit$x)
  stopifnot(isTRUE(all.equal(z[ins], stats::approx(fit$x, fit$y, at[ins])$y)))                     # interpolation at the requested points
}
stopifnot(inherits(try(m(list(x = 1, y = 1), 1:2), silent = TRUE), "try-error"))
## ties: fewer knots than requested points used to give a result of the wrong length
fit <- stats::smooth.spline(rep(1:6, each = 3), c(1, 2, 2, 3, 4, 4, 5, 6, 6, 7, 8, 8, 9, 10, 10, 11, 12, 12))
stopifnot(length(fit$x) == 6L, length(m(fit, seq(0, 7, length.out = 18), FALSE)) == 18L)
## ct_test end to end, every engine: one row per feature, feasible from 5 features on
set.seed(4); xs <- matrix(rnorm(12 * 19), 12, 19, dimnames = list(NULL, paste0("g", 1:19))); gs <- rep(c("a", "b"), each = 6)
for (p in c(5, 8, 19)) for (e in c("rcpp_fused", "R", "rcpp_idx")) {
  z <- warns(ct_test(xs[, 1:p], gs, seed = 2, engine = e, ct_fit_points = 1L), "only .* fitted points")
  stopifnot(nrow(z$table) == p, identical(z$table$feature, colnames(xs)[1:p]), !anyNA(z$table$p_value), abs(sum(z$table$weight) - 1) < 1e-12)
}
stopifnot(identical(warns(ct_test(xs, gs, seed = 2, engine = "R", ct_fit_points = 1L), "only")$table, warns(ct_test(xs, gs, seed = 2, ct_fit_points = 1L), "only")$table))
## no warning from 20 features on
set.seed(4); x20 <- matrix(rnorm(12 * 20), 12, 20)
w <- character(0); invisible(withCallingHandlers(ct_test(x20, gs, seed = 2), warning = function(z) { w <<- c(w, conditionMessage(z)); invokeRestart("muffleWarning") }))
stopifnot(!any(grepl("only .* fitted points", w)))
## constant features do not count; too few usable features stop with an explanation
xc <- xs[, 1:8]; xc[, 1:4] <- 1
err(suppressWarnings(ct_test(xc, gs, seed = 2)), "only 4 feature\\(s\\) with within-class variance")
err(suppressWarnings(ct_test(xs[, 1:3], gs, seed = 2)), "need at least 5")
fw <- warns(erf(xs, gs, weighting = "conditional", ct_fit_points = 1L, ntree = 3, seed = 1, min_inbag = 8, node_min = 8, minsplit = 4, minbucket = 2), "only 19 fitted points")
stopifnot(fw$statistic == "CT")

## ---- 2. Welch's t in both CT estimators -----------------------------------------------------
x2 <- t(R$x2); j48 <- c(R$ub$a, R$ub$b)
near(enrichedrf:::welch_t(R$x2[, R$ub$a], R$x2[, R$ub$b]), R$dn$rttest, 1e-12)
## against an explicit formula, unequal group sizes
a <- R$x2[1:5, 1:4]; b <- R$x2[1:5, 5:12]
near(enrichedrf:::welch_t(a, b), vapply(1:5, function(i) unname(stats::t.test(a[i, ], b[i, ])$statistic), 0), 1e-10)
## fixed thresholds as reference: both groups equal and constant give t = 0
stopifnot(enrichedrf:::welch_t(matrix(2, 1, 3), matrix(2, 1, 4)) == 0)
## quantreg vs reference ct2(), same random numbers, every engine, balanced and unbalanced
y6 <- rep(c("a", "b"), each = 6); y48 <- rep(c("a", "b"), c(4, 8))
for (e in c("R", "rcpp_idx", "rcpp_fused")) {
  set.seed(R$seeds[["ct2_bal"]]); near(ct_test(x2, y6, sampler = "sample.int", engine = e, ct_fit_points = 1L)$table$p_value, R$dn$ct2_bal)
  set.seed(R$seeds[["ct2_unbal"]]); near(ct_test(x2[j48, ], y48, sampler = "sample.int", engine = e, ct_fit_points = 1L)$table$p_value, R$dn$ct2_unbal)
}
## block vs reference ct(): balanced, and unbalanced with a large enough pool
set.seed(R$seeds[["ct_bal"]]); near(ct_test(x2, y6, method = "block")$table$p_value, R$dn$ct_bal[, 1])
y57 <- rep(c("a", "b"), c(5, 7))
set.seed(R$seeds[["ct_57"]]); a <- ct_test(x2, y57, method = "block")
near(a$table$p_value, R$dn$ct_57[, 1]); near(a$table$statistic, abs(R$dn$ct_57[, 2])); near(a$table$sp, R$dn$ct_57[, "Sp"])
## with a pool smaller than the block (4 + 8) reference recycles and the package resamples :
## the statistic is the same, the curves differ on purpose
set.seed(R$seeds[["ct_unbal"]]); a <- ct_test(x2[j48, ], y48, method = "block")
near(a$table$statistic, abs(R$dn$ct_unbal[, 2])); stopifnot(!isTRUE(all.equal(a$table$p_value, unname(R$dn$ct_unbal[, 1]))))
## the observed statistic of both estimators is Welch, not pooled, for unequal groups
pt0 <- abs(enrichedrf:::rtt2(R$x2[, R$ub$a], R$x2[, R$ub$b])[, 1]); wt <- abs(R$dn$rttest)
for (mm in c("quantreg", "block")) { s <- ct_test(x2[j48, ], y48, seed = 1, method = mm)$table$statistic; near(s, wt, 1e-12); stopifnot(!isTRUE(all.equal(s, unname(pt0)))) }
## the simulated statistic too: compiled and R engines use it (same bits, unbalanced)
for (smp in c("sample.int", "lattice")) for (e in c("rcpp_idx", "rcpp_fused"))
  stopifnot(identical(ct_test(x2[j48, ], y48, seed = 3, sampler = smp, engine = "R")$table, ct_test(x2[j48, ], y48, seed = 3, sampler = smp, engine = e)$table))
## ordinary T weighting stays pooled
stopifnot(identical(enrichedrf:::runt(R$x2[1:9, j48], y48), enrichedrf:::rtt2(R$x2[1:9, R$ub$a], R$x2[1:9, R$ub$b])[, 2]))

## ---- 3. compiled CF ---------------------------------------------------------------------------
## the three engines give the same bits, and the same bits as the R code of frozen
x3 <- R$x3; y3 <- R$y3
for (mm in c("quantreg", "block")) for (tr in c("neglog", "inverse")) {
  o <- R$v03[[paste("cf", mm, tr, sep = "_")]]
  for (e in c("R", "rcpp_idx", "rcpp_fused")) {
    z <- cf_test(x3, y3, seed = 5, method = mm, q_transform = tr, engine = e)
    ref_same(z$table[, names(o)], o, paste("cf", mm, tr, e)); stopifnot(identical(z$settings$engine, e))
  }
  ef <- R$v03[[paste("erf_cf", mm, tr, sep = "_")]]
  f <- erf(x3, y3, weighting = "conditional", method = mm, q_transform = tr, ntree = 8, seed = 7, keep_weights = TRUE)
  ref_same(f$oob$prob, ef$prob, "erf_cf prob"); ref_same(f$tree_weights, ef$w, "erf_cf weights"); ref_same(predict(f, x3[1:4, ] + 0.1, type = "prob"), ef$test, "erf_cf test")
  stopifnot(identical(f$conditional$engine, "rcpp_fused"))
}
ref_same(cf_test(x3, y3, seed = 5, sampler = "sample.int")$table[, names(R$v03$cf_sampleint)], R$v03$cf_sampleint, "cf_sampleint")
## statistics: C++ against the R reference, unequal classes, constant rows, one huge row
gi <- rep(0:2, c(3, 5, 4)); g <- factor(gi); set.seed(8); z <- matrix(rnorm(12 * 300), 300, 12); z[7, ] <- 2; z[8, ] <- gi; z[9, ] <- z[9, ] * 1e8
b <- .Call(enrichedrf:::C_cf_stats, z, as.integer(gi), 3L); a <- enrichedrf:::anova_rows(z, g)
stopifnot(identical(b$F, unname(a$F)), identical(b$rmse, unname(a$rmse)))
## sampling: same stream as the R engines, MT and L'Ecuyer, and the RNG state moves on identically
u <- rnorm(50)
for (k in c("Mersenne-Twister", "L'Ecuyer-CMRG")) for (smp in 0:1) {
  RNGkind(k); set.seed(3); s <- runif(4)
  set.seed(3); a <- .Call(enrichedrf:::C_cf_sim_draw, u, 8L, 12L, s, as.integer(gi), 3L, smp, as.integer(k != "Mersenne-Twister")); sa <- .Random.seed
  set.seed(3); draw <- if (smp == 1L) enrichedrf:::lattice_index else function(L, N) sample.int(L, N, replace = TRUE)
  zz <- array(u[draw(50, 96)], c(8, 12)) * s; sb <- .Random.seed; r <- enrichedrf:::anova_rows(zz, g)
  stopifnot(identical(a$F, unname(r$F)), identical(a$rmse, unname(r$rmse)), identical(sa, sb))
}
RNGkind("Mersenne-Twister")
## permutation: same draws as sample()
rm <- matrix(rnorm(60), 5, 12); nk <- c(3L, 5L, 4L); s <- runif(5)
set.seed(4); a <- .Call(enrichedrf:::C_cf_sim_perm, rm, nk, s, 2L); sa <- .Random.seed
set.seed(4); fs <- ss <- list()
for (b in 1:2) { zz <- matrix(0, 5, 12); for (i in 1:3) { j <- rep(1:3, nk) == i; zz[, j] <- array(sample(rm[, j]), c(5, nk[i])) }
  q <- enrichedrf:::anova_rows(zz * s, factor(rep(1:3, nk))); fs[[b]] <- q$F; ss[[b]] <- q$rmse }
stopifnot(identical(a$F, unname(unlist(fs))), identical(a$rmse, unname(unlist(ss))), identical(sa, .Random.seed))
## serial = parallel, compiled CF, both estimators; the R reference stays available
xn <- x3[1:3, ] + 0.05
for (mm in c("quantreg", "block")) {
  s1 <- erf(x3, y3, weighting = "conditional", method = mm, ntree = 6, seed = 3)
  s2 <- erf(x3, y3, weighting = "conditional", method = mm, ntree = 6, seed = 3, workers = 2, chunk_size = 1)
  s3 <- erf(x3, y3, weighting = "conditional", method = mm, ntree = 6, seed = 3, engine = "R")
  stopifnot(identical(s1$oob$prob, s2$oob$prob), identical(s1$oob$prob, s3$oob$prob), identical(predict(s1, xn, type = "prob"), predict(s2, xn, type = "prob")),
            identical(s3$conditional$engine, "R"))
}
## the block CT records its engine; test and equal weighting match their references
fb <- suppressWarnings(erf(x2, y6, weighting = "conditional", method = "block", ntree = 2, seed = 1, minsplit = 4, minbucket = 2, min_inbag = 8, node_min = 8))
stopifnot(identical(fb$conditional$engine, "rcpp_fused"))
for (tr in c("neglog", "inverse")) {
  f <- erf(x3, y3, weighting = "test", q_transform = tr, ntree = 12, seed = 7, keep_weights = TRUE)
  ref_same(f$oob$prob, R$v03[[paste("erf_F", tr, sep = "_")]]$prob, paste("erf_F", tr, "prob"))
  ref_same(f$tree_weights, R$v03[[paste("erf_F", tr, sep = "_")]]$w, paste("erf_F", tr, "weights"))
}
cat("Welch and CF engine tests passed\n")
