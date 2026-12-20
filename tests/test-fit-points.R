## (1) minimum CT fitting budget ct_fit_points; (2) ct_test() returns its statistics when
## the neglog weights are all zero.  Frozen outputs and RNG states in tests/ref_fit_points.rds;
## ct_fit_points = 1L fits min(usable features, 10000) points.
library(enrichedrf)
source("ref_compare.R")
R <- readRDS("ref_fit_points.rds")$ref; d <- readRDS("ref_standard.rds")$data
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
mk <- function(p, s) { set.seed(s); x <- matrix(rnorm(12 * p), 12, p, dimnames = list(NULL, paste0("g", 1:p))); x[7:12, 1:20] <- x[7:12, 1:20] + 2; x }
g6 <- rep(c("a", "b"), each = 6)
call_state <- function(x, y, ...) { set.seed(99); w <- character(0)
  t <- withCallingHandlers(ct_test(x, y, ...), warning = function(z) { w <<- c(w, conditionMessage(z)); invokeRestart("muffleWarning") })
  list(res = t, table = t$table, rng_after = .Random.seed, warnings = w) }
err <- function(expr, pat) { e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e))) }

## ---- 1. fitted points: max(ct_fit_points, min(usable features, 10000)) --------------------
tg <- enrichedrf:::ct_fit_target
stopifnot(tg(2000L, 5000L) == 5000L, tg(8000L, 5000L) == 8000L, tg(20000L, 5000L) == 10000L, tg(59L, 20000L) == 20000L,
          tg(30000L, 20000L) == 20000L, tg(59L, 1L) == 59L, tg(20000L, 1L) == 10000L, tg(5000L, 5000L) == 5000L)
for (v in list(0, -1, 2.5, NA, "x", c(1, 2), Inf)) err(ct_test(d$x, d$y, ct_fit_points = v), "ct_fit_points must be")
err(erf(d$x, d$y, weighting = "conditional", ct_fit_points = 0), "ct_fit_points must be")
## counts recorded: 59 usable features -> 85 x 59 = 5015 simulated, 5000 fitted; explicit 20000
a <- call_state(d$x, d$y)
pt <- a$res$settings$points
stopifnot(pt[["usable_features"]] == 59, pt[["fit_target"]] == 5000, pt[["final_points"]] == 5015, pt[["fit_points"]] == 5000,
          pt[["calib_points_per_iteration"]] == 590, a$res$settings$ct_fit_points == 5000L, length(a$warnings) == 0)
b <- call_state(d$x, d$y, ct_fit_points = 20000)
stopifnot(b$res$settings$points[["fit_points"]] == 20000, b$res$settings$points[["final_points"]] == 59 * 339)
stopifnot(!identical(a$table, R$small$table))                                  # the new default changes small-p results
## the three engines agree when extra points are simulated
for (e in c("R", "rcpp_idx")) stopifnot(identical(call_state(d$x, d$y, engine = e)$table, a$table))
## block and CF ignore the budget
stopifnot(is.na(ct_test(t(readRDS("ref_engines.rds")$x2), g6, seed = 1, method = "block")$settings$ct_fit_points))

## ---- ct_fit_points = 1L: results and the RNG state afterwards ---------------------------
for (nm in c("small", "small_inv", "small_R", "small_idx")) {
  args <- switch(nm, small = list(), small_inv = list(q_transform = "inverse"), small_R = list(engine = "R"), small_idx = list(engine = "rcpp_idx"))
  z <- do.call(call_state, c(list(d$x, d$y, ct_fit_points = 1L), args))
  ref_same(z$table[, setdiff(names(R[[nm]]$table), "abs_t")], R[[nm]]$table[, setdiff(names(R[[nm]]$table), "abs_t")], nm)
  ref_same_rng(z$rng_after, R[[nm]]$rng_after, nm)
  if (nm == "small") rng_small <- z$rng_after else stopifnot(identical(z$rng_after, rng_small))   # same session: exact
}
f <- suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 8, seed = 4, keep_weights = TRUE, ct_fit_points = 1L))
## Tree weights.  A neglog weight is -log(q) normalized over the tree, and d(-log q) = -dq/q: its absolute error is the
## relative error of q, whatever the size of the weight, so last-bit differences of the p-values give every weight of
## a tree an error of the same absolute order.  Relative to a small weight (q near 1) the error is amplified by
## 1/|log q| (14 for tree 7, feature g46, element 406; up to 2.8e4 in this fixture), which can exceed the shared
## relative tolerance ref_tol although nothing changed but roundoff.  Off the reference arithmetic, each tree's weights
## are therefore compared with an absolute tolerance of 1e-7 x that tree's largest frozen weight.  Measured: 1-ulp
## changes of the residual pool give at most 6.1e-9 on this scale (and leave the OOB output bit-identical); R 4.5.2 on
## Apple Silicon about 3e-10; a real change (default fit budget, other sampler) about 1.  The reference setup stays exact.
W <- R$erf_small$w
if (ref_exact) ref_same(f$tree_weights, W, "erf_small weights") else {
  stopifnot(identical(attributes(f$tree_weights), attributes(W)), identical(is.na(f$tree_weights), is.na(W)))
  scaled <- sweep(abs(f$tree_weights - W), 2, apply(abs(W), 2, max), "/")
  cat(sprintf("[erf_small weights] max |difference| / largest weight of its tree: %.3g (tolerance 1e-7); max abs %.3g; elements beyond the shared relative tolerance: %d\n",
              max(scaled), max(abs(f$tree_weights - W)), sum(abs(f$tree_weights - W) > ref_tol * pmax(abs(W), abs(f$tree_weights)))))
  if (any(scaled > 1e-7)) stop(sprintf("erf_small weights differ from the reference beyond 1e-7 of their tree's largest weight (max %.3g, element %d)",
                                       max(scaled), which.max(scaled)), call. = FALSE)
}
## OOB probabilities: a separate assertion, with the shared comparison
ref_same(f$oob$prob, R$erf_small$prob, "erf_small prob")
stopifnot(identical(f$conditional$fit_points, 1L),
          all(f$conditional$points[, "fit_points"] == f$conditional$points[, "usable_features"]))
## very few fitted points give a warning; the default budget does not
set.seed(4); xs <- matrix(rnorm(12 * 12), 12, 12)
stopifnot(any(grepl("fitted points", call_state(xs, g6, ct_fit_points = 1L)$warnings)), !length(call_state(xs, g6)$warnings))

## ---- no extra points needed (5000 to 10000 and > 10000 features) ---------------------------
x6000 <- mk(6000, 1); x10500 <- mk(10500, 2)
for (case in list(list(x6000, "p6000", 6000), list(x10500, "p10500", 10000))) {
  z <- call_state(case[[1]], g6)
  ref_same(z$table[, c("p_value", "weight")], R[[case[[2]]]]$table, case[[2]])
  ref_same_rng(z$rng_after, R[[case[[2]]]]$rng_after, case[[2]])
  stopifnot(            z$res$settings$points[["fit_points"]] == case[[3]], z$res$settings$points[["final_points"]] == ncol(case[[1]]))
}
f <- erf(x6000, g6, weighting = "conditional", ntree = 3, seed = 4, keep_weights = TRUE, bootstrap = FALSE, minsplit = 4, minbucket = 2, node_min = 6)
ref_same(f$tree_weights, R$erf_6000$w, "erf_6000 weights"); ref_same(predict(f, x6000[1:3, ], type = "prob"), R$erf_6000$prob, "erf_6000 prob")
stopifnot(all(f$conditional$points[, "fit_points"] == 6000))
## an explicit minimum above the features adds points even there
stopifnot(call_state(x6000, g6, ct_fit_points = 20000)$res$settings$points[["fit_points"]] == 20000)

## ---- erf(): budget used per tree, serial = parallel ------------------------------------------
f1 <- suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 4, seed = 2, keep_weights = TRUE))
f2 <- suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 4, seed = 2, keep_weights = TRUE, workers = 2))
stopifnot(identical(f1$tree_weights, f2$tree_weights), identical(f1$conditional$fit_points, 5000L), nrow(f1$conditional$points) == 4, all(f1$conditional$points[, "fit_points"] == 5000),
          identical(f1$conditional$points, f2$conditional$points))
## the weights of tree 1 are those of ct_test() on its in-bag sample with the same budget
assign(".Random.seed", enrichedrf:::erf_tree_seeds(2, 1)[[1]], envir = globalenv())
id <- integer(0); while (length(id) < f1$control$min_inbag || any(tabulate(as.integer(d$y[id]), nbins = 2L) < 2L)) id <- unique(sample(nrow(d$x), replace = TRUE))
stopifnot(identical(unname(f1$tree_weights[, 1]), suppressWarnings(ct_test(d$x[id, ], d$y[id]))$table$weight)); set.seed(1)
## not CT-quantreg: nothing recorded
fT <- suppressWarnings(erf(d$x, d$y, weighting = "test", ntree = 2, seed = 1)); stopifnot(is.na(fT$conditional$fit_points), is.null(fT$conditional$points))

## ---- 2. all-zero neglog weights ----------------------------------------------------------------
## integer features whose two groups hold the same values in another order: every group mean is
## exactly equal, t = 0, p = 1 and q = 1 for every feature, so -log(q) = 0 everywhere
set.seed(7); xz <- sapply(1:8, function(j) { v <- sample(1:20, 6); c(v, rev(v)) }); colnames(xz) <- paste0("z", 1:8)
z <- call_state(xz, g6)
tb <- z$table
stopifnot(!z$res$weight_status$available, z$res$weight_status$status == "all_zero", grepl("every q-value is 1", z$res$weight_status$reason),
          any(grepl("weights are unavailable", z$warnings)), all(tb$p_value == 1), all(tb$q_value == 1), all(tb$raw_weight == 0), all(is.na(tb$weight)),
          !anyNA(tb$statistic), nrow(z$res$curves) == 8)
out <- capture.output(print(z$res)); stopifnot(any(grepl("weights unavailable", out)), any(grepl("by p-value", out)))
## the same data with "inverse": weights available, identical statistics and p-values
zi <- call_state(xz, g6, q_transform = "inverse")
stopifnot(zi$res$weight_status$available, identical(zi$table$p_value, tb$p_value), abs(sum(zi$table$weight) - 1) < 1e-12)
## a normal result reports availability
stopifnot(isTRUE(a$res$weight_status$available), a$res$weight_status$status == "available", is.na(a$res$weight_status$reason))
out <- capture.output(print(a$res)); stopifnot(any(grepl("by weight", out)), any(grepl("5015 final, 5000 fitted", out)))
## erf() keeps its explicit error (no silent fallback)
err(erf(xz, g6, weighting = "conditional", ntree = 1, seed = 1, bootstrap = FALSE, minsplit = 4, minbucket = 2, node_min = 4), "sum to 0")
## the exception does not hide other numerical errors: the zero-|t| stop is still an error
## Deterministic: one simulated |t| is set to exactly 0 inside ct2() just before its fit points are logged; ct_test()
## must stop with the zero-statistic error for every engine.
ns <- asNamespace("enrichedrf"); b <- as.list(body(ns$ct2))
at_l1 <- which(vapply(b, function(e) identical(e, quote(l1 <- log(xsp1[i]))), NA)); stopifnot(length(at_l1) == 1L)
trace("ct2", where = ns, print = FALSE, tracer = quote(xt1[i[1L]] <- 0), at = at_l1)
for (e in c("rcpp_fused", "rcpp_idx", "R")) err(suppressWarnings(ct_test(d$x, d$y, seed = 11, engine = e, ct_fit_points = 1L)), "\\|t\\| = 0 \\(1\\)")
untrace("ct2", where = ns)
## The seeded fixture: its simulation yields an exact |t| = 0 on some platforms only (R 4.6.2 on Apple Silicon; on R 4.5.2
## there the same statistic is 1.8e-16 and ct_test() returns a result), so either outcome is accepted, each consistent.
FX <- readRDS("ref_numerical.rds")
r <- tryCatch(suppressWarnings(ct_test(FX$zero_t_x, g6, seed = FX$zero_t_seed, ct_fit_points = 1L)), error = identity)
if (inherits(r, "error")) stopifnot(grepl("|t| = 0", conditionMessage(r), fixed = TRUE), grepl("No result is returned", conditionMessage(r), fixed = TRUE)) else
  stopifnot(nrow(r$table) == ncol(FX$zero_t_x), !anyNA(r$table$p_value))
## ... and invalid weights other than "all exactly zero" are errors
e <- tryCatch({ enrichedrf:::weight_status(c(0.5, NaN, 0.2), 0.99, "neglog"); NULL }, error = function(e) conditionMessage(e))
stopifnot(!is.null(e))
stopifnot(enrichedrf:::weight_status(c(1, 1, 1), 0.99, "neglog")$status == "all_zero",
          enrichedrf:::weight_status(c(1, 1, 1), 0.99, "inverse")$available)
cat("ct_fit_points tests passed\n")
