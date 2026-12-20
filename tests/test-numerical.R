## frozen: two failures explain themselves; successful results are unchanged from frozen.
## Fixtures (tests/ref_numerical.rds): the simulated and observed scales of a real failing case
## from the calibration experiment, frozen outputs, and data on which frozen crashed in quantreg.
library(enrichedrf)
noabs <- function(z) z[setdiff(names(z), "abs_t")]
FX <- readRDS("ref_numerical.rds"); d <- readRDS("ref_standard.rds")$data
msg <- function(expr) tryCatch({ expr; NA_character_ }, error = function(e) conditionMessage(e))
## 1. scale_map(): a monotone calibration map, one value per requested point; a smooth.spline() failure is reported
sm <- enrichedrf:::scale_map
is_map <- function(z, n) length(z) == n && is.double(z) && all(is.finite(z)) && !is.unsorted(z)
## success path: an exactly linear relation is reproduced, inside and outside the range of the knots
at <- c(0.5, 3.3, 7, 12); z <- sm(1:10, 2 * (1:10) + 1, at, "CT")
stopifnot(is_map(z, 4L), isTRUE(all.equal(z, 2 * at + 1, tolerance = 1e-10)))
stopifnot(is_map(sm(FX$scale_from[-19], FX$scale_to[-19], 1:3, "CT"), 3L))              # the real case without its outlier
## an underlying spline error (here non-finite input, which smooth.spline() rejects on every platform) is
## reported with smooth.spline()'s own message, the estimator label and the data that caused it
bad <- FX$scale_to; bad[19] <- Inf
e0 <- conditionMessage(tryCatch(stats::smooth.spline(FX$scale_from, bad), error = identity))
m <- msg(sm(FX$scale_from, bad, 1:3, "CT block"))
stopifnot(!is.na(m), startsWith(m, "CT block: the smoothing spline of the scale calibration failed ("), grepl(e0, m, fixed = TRUE),
          grepl("for 19 simulated scale values (19 distinct, range 0.493 to 5.46; observed scales 0.565 to Inf)", m, fixed = TRUE),
          !grepl("needs at least 4 distinct", m))
m <- msg(sm(c(1, 1, 2, 2, 3, 3), 1:6, 1:6, "CT"))
stopifnot(grepl("needs at least 4 distinct simulated scale values \\(3 here", m))
## the real case with an outlying scale: whether the automatic smoothing choice of smooth.spline() fails
## ("smoothing parameter value too small") depends on the last bits of the platform's arithmetic, so
## either outcome is accepted, each with its contract
r <- tryCatch(sm(FX$scale_from, FX$scale_to, sort(FX$scale_to), "CT"), error = identity)
if (inherits(r, "error")) {
  m <- conditionMessage(r)
  stopifnot(startsWith(m, "CT: the smoothing spline of the scale calibration failed ("), grepl("19 simulated scale values (19 distinct", m, fixed = TRUE),
            !grepl("needs at least 4 distinct", m))
} else stopifnot(is_map(r, 19L))
cat("scale_map() on the outlying case:", if (inherits(r, "error")) conditionMessage(r) else "fitted", "\n")
## 2. a simulated |t| of exactly 0: explicit error, the same for every engine; no crash inside quantreg
g <- rep(c("a", "b"), each = 6)
stopifnot(grepl("foreign function call", FX$e040))                         # the raw quantreg failure
## ct2() is traced in the namespace: on exit (also on error) each call records engine, sampler, pool, the
## simulated null statistics used for the fit and their exact zeros.  quantreg::rq() calls are counted.
ns <- asNamespace("enrichedrf")
rq_count <- new.env(); rq_count$n <- 0L
trace("rq", where = asNamespace("quantreg"), print = FALSE, tracer = quote(rq_count$n <- rq_count$n + 1L))
ct2_log <- new.env(); ct2_log$calls <- list()
ct2_exit <- quote({
  .sel <- get0("i", inherits = FALSE); .t <- get0("xt1", inherits = FALSE); .s <- get0("xsp1", inherits = FALSE)
  .fin <- !is.null(get0("l1", inherits = FALSE))                         # reached the selection of fit points
  ct2_log$calls[[length(ct2_log$calls) + 1L]] <- list(engine = engine, sampler = sampler, lattice = lat, pool = get0("L", inherits = FALSE),
    n_sim = if (.fin) length(.sel) else NA_integer_, zero_t = if (.fin) sum(.t[.sel] == 0) else NA_integer_,
    zero_sp = if (.fin) sum(.s[.sel] == 0) else NA_integer_, abs_t = if (.fin) sort(abs(.t[.sel])) else NULL)
})
traced_call <- function(fun, tracer = NULL, at = NULL) {
  ct2_log$calls <- list(); rq_count$n <- 0L
  if (is.null(tracer)) trace("ct2", where = ns, print = FALSE, exit = ct2_exit) else trace("ct2", where = ns, print = FALSE, exit = ct2_exit, tracer = tracer, at = at)
  on.exit(untrace("ct2", where = ns))
  tryCatch(suppressWarnings(fun()), error = identity)
}
traced_erf <- function(tracer = NULL, at = NULL, ...) traced_call(function() erf(...), tracer, at)
b <- as.list(body(ns$ct2))
at_l1 <- which(vapply(b, function(e) identical(e, quote(l1 <- log(xsp1[i]))), NA))   # just before the fit points are logged
stopifnot(length(at_l1) == 1L)
zero_msg <- function(n_bad, n_sim, zt, zs) sprintf("CT weights: %d of %d simulated null statistics have |t| = 0 (%d) or a zero pooled SD (%d), so their logarithm is -Inf", n_bad, n_sim, zt, zs)
## (a) ct_test() on the seeded fixture.  Whether its final simulation contains an exact |t| = 0 depends on the
## platform's last bits (R 4.6.2 on Apple Silicon: yes; R 4.5.2 there: not with every engine), so each engine's
## outcome is reported and checked for consistency with what ct2() simulated: an error naming exactly the traced
## zero counts, raised before quantreg::rq() is called, or a result when there was no zero.
for (e in c("rcpp_fused", "rcpp_idx", "R")) {
  r <- traced_call(function() ct_test(FX$zero_t_x, g, seed = FX$zero_t_seed, engine = e, ct_fit_points = 1L))
  stopifnot(length(ct2_log$calls) == 1L); z <- ct2_log$calls[[1]]
  cat(sprintf("[ct_test zero-|t| fixture] engine %s: %s | simulated null statistics %s; exact |t| = 0: %s; zero pooled SD: %s; quantreg::rq() calls: %d\n",
              e, if (inherits(r, "error")) paste0("error (", paste(class(r), collapse = ", "), "): ", conditionMessage(r))
                 else sprintf("returned a result (%d features, %d p-values)", nrow(r$table), sum(!is.na(r$table$p_value))),
              format(z$n_sim), format(z$zero_t), format(z$zero_sp), rq_count$n))
  if (length(z$abs_t)) cat("[ct_test zero-|t| fixture] smallest |t|:", sprintf("%a", utils::head(z$abs_t, 3)), "\n")
  stopifnot(identical(z$engine, e))
  if (inherits(r, "error")) {
    m <- conditionMessage(r)
    stopifnot(z$zero_t + z$zero_sp >= 1L, startsWith(m, zero_msg(z$zero_t + z$zero_sp, z$n_sim, z$zero_t, z$zero_sp)), grepl("exactly equal means", m),
              grepl("No result is returned", m), !grepl("foreign function", m), rq_count$n == 0L)
  } else stopifnot(z$zero_t == 0L, z$zero_sp == 0L, rq_count$n == 1L, nrow(r$table) == ncol(FX$zero_t_x))
}
## (b) deterministic, every engine: one simulated |t| is set to exactly 0 inside ct2(), just before its fit points are
## logged.  The real validation of ct_test() must reject it with its explanation, before quantreg::rq() is called.
for (e in c("rcpp_fused", "rcpp_idx", "R")) {
  r <- traced_call(function() ct_test(d$x, d$y, seed = 11, engine = e, ct_fit_points = 1L), tracer = quote(xt1[i[1L]] <- 0), at = at_l1)
  z <- ct2_log$calls[[1]]
  stopifnot(inherits(r, "simpleError"), is.null(conditionCall(r)), length(ct2_log$calls) == 1L, identical(z$engine, e), identical(z$zero_t, 1L), identical(z$zero_sp, 0L))
  m <- conditionMessage(r)
  stopifnot(startsWith(m, zero_msg(1L, z$n_sim, 1L, 0L)), grepl("exactly equal means", m), grepl("No result is returned.", m, fixed = TRUE),
            !grepl("foreign function", m), rq_count$n == 0L)
}
## without the injected zero the same calls reach quantreg::rq() once and return their tables
for (e in c("rcpp_fused", "rcpp_idx", "R")) {
  r <- traced_call(function() ct_test(d$x, d$y, seed = 11, engine = e, ct_fit_points = 1L))
  stopifnot(!inherits(r, "error"), rq_count$n == 1L, ct2_log$calls[[1]]$zero_t == 0L)
}
## ... and erf() stops with the same explanation (no silent fallback, no retry).
## (a) the seeded fixture.  Whether its final simulation contains an exact |t| = 0 depends on the last bits
## of the calibrated scales (a 1-ulp change of the scales decides it), so it differs between platforms: it is
## reported, and only checked for consistency between what ct2() simulated and what erf() did.
r <- traced_erf(x = FX$zero_t_x, y = g, weighting = "conditional", ct_fit_points = 1L, bootstrap = FALSE, ntree = 1, seed = 2, minsplit = 4, minbucket = 2, node_min = 4)
cat(sprintf("[erf zero-|t| fixture] %s | %s | %s\n", R.version.string, R.version$platform, utils::sessionInfo()$running))
cat("[erf zero-|t| fixture] erf():", if (inherits(r, "error")) paste0("error; class ", paste(class(r), collapse = ", "), "; message: ", conditionMessage(r))
                                     else paste("returned a fitted model of class", class(r)[1], "with", r$ntree, "tree(s)"), "\n")
for (z in ct2_log$calls) {
  cat(sprintf("[erf zero-|t| fixture] root-node ct2(): engine %s, sampler %s (lattice %s), pool %s values; simulated null statistics %s; exact |t| = 0: %s; zero pooled SD: %s\n",
              z$engine, z$sampler, z$lattice, format(z$pool), format(z$n_sim), format(z$zero_t), format(z$zero_sp)))
  if (length(z$abs_t)) cat("[erf zero-|t| fixture] sorted |t|:", sprintf("%a", z$abs_t), "\n")
}
stopifnot(length(ct2_log$calls) == 1L)                                     # one tree, one weighting call, no retry
z <- ct2_log$calls[[1]]
stopifnot(identical(z$engine, "rcpp_fused"), identical(z$sampler, "lattice"), identical(z$n_sim, 8L))
if (inherits(r, "error")) {
  stopifnot(z$zero_t + z$zero_sp >= 1L,
            grepl(sprintf("CT weights: %d of 8 simulated null statistics have |t| = 0 (%d) or a zero pooled SD (%d)", z$zero_t + z$zero_sp, z$zero_t, z$zero_sp), conditionMessage(r), fixed = TRUE),
            grepl("No result is returned", conditionMessage(r), fixed = TRUE))
} else stopifnot(inherits(r, "erf"), z$zero_t == 0L, z$zero_sp == 0L)
## (b) deterministic: one simulated |t| is set to exactly 0 inside ct2(), just before its fit points are logged.
## ct2() raises its zero-statistic error, and erf() must stop with that error unchanged: same class and message,
## not wrapped in another call, after exactly one weighting call (no retry, no other tree, no fallback weights).
for (e in c("rcpp_fused", "rcpp_idx", "R")) {
  r <- traced_erf(tracer = quote(xt1[i[1L]] <- 0), at = at_l1, x = d$x, y = d$y, weighting = "conditional", engine = e, ntree = 3, seed = 5, ct_fit_points = 1L)
  stopifnot(inherits(r, "simpleError"), is.null(conditionCall(r)), length(ct2_log$calls) == 1L, identical(ct2_log$calls[[1]]$engine, e),
            identical(ct2_log$calls[[1]]$zero_t, 1L), identical(ct2_log$calls[[1]]$zero_sp, 0L))
  m <- conditionMessage(r); n_sim <- ct2_log$calls[[1]]$n_sim
  stopifnot(startsWith(m, sprintf("CT weights: 1 of %d simulated null statistics have |t| = 0 (1) or a zero pooled SD (0), so their logarithm is -Inf", n_sim)),
            grepl("No result is returned.", m, fixed = TRUE), !grepl("foreign function", m))
}
## without the injected zero, the same calls fit (the zero alone caused the error)
stopifnot(inherits(suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 3, seed = 5, ct_fit_points = 1L)), "erf"))
untrace("rq", where = asNamespace("quantreg"))
## 3. successful results are bit-identical to the frozen outputs (ct_fit_points = 1L)
source("ref_compare.R")
ref_same(suppressWarnings(ct_test(d$x, d$y, seed = 11, ct_fit_points = 1L))$table, noabs(FX$v040$ct_q), "ct_q")
ref_same(ct_test(t(readRDS("ref_engines.rds")$x2), rep(c("a", "b"), each = 6), seed = 11, method = "block")$table, noabs(FX$v040$ct_b), "ct_b")
ref_same(suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 3, keep_weights = TRUE, ct_fit_points = 1L))$tree_weights, FX$v040$erf_ct, "erf_ct")
cat("numerical-failure tests passed\n")
