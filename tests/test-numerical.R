## frozen: two failures explain themselves; successful results are unchanged from frozen.
## Fixtures (tests/ref_numerical.rds): the simulated and observed scales of a real failing case
## from the calibration experiment, frozen outputs, and data on which frozen crashed in quantreg.
library(enrichedrf)
noabs <- function(z) z[setdiff(names(z), "abs_t")]
FX <- readRDS("ref_numerical.rds"); d <- readRDS("ref_standard.rds")$data
msg <- function(expr) tryCatch({ expr; NA_character_ }, error = function(e) conditionMessage(e))
## 1. scale_map(): the actual smooth.spline() failure is reported
m <- msg(enrichedrf:::scale_map(FX$scale_from, FX$scale_to, sort(FX$scale_to), "CT"))
stopifnot(!is.na(m), grepl("smoothing parameter value too small", m), grepl("19 simulated scale values \\(19 distinct", m),
          !grepl("needs at least 4 distinct", m))
m <- msg(enrichedrf:::scale_map(c(1, 1, 2, 2, 3, 3), 1:6, 1:6, "CT"))
stopifnot(grepl("needs at least 4 distinct simulated scale values \\(3 here", m))
stopifnot(length(enrichedrf:::scale_map(FX$scale_from[-19], FX$scale_to[-19], 1:3, "CT")) == 3L)   # without the outlier it fits
## 2. a simulated |t| of exactly 0: explicit error, the same for every engine; no crash inside quantreg
g <- rep(c("a", "b"), each = 6)
stopifnot(grepl("foreign function call", FX$e040))                         # the raw quantreg failure
for (e in c("rcpp_fused", "rcpp_idx", "R")) {
  m <- msg(suppressWarnings(ct_test(FX$zero_t_x, g, seed = FX$zero_t_seed, engine = e, ct_fit_points = 1L)))
  stopifnot(grepl("\\|t\\| = 0", m), grepl("exactly equal means", m), grepl("No result is returned", m), !grepl("foreign function", m))
}
## ... and erf() stops with the same explanation (no silent fallback, no retry)
m <- msg(suppressWarnings(erf(FX$zero_t_x, g, weighting = "conditional", ct_fit_points = 1L, bootstrap = FALSE, ntree = 1, seed = 2, minsplit = 4, minbucket = 2, node_min = 4)))
stopifnot(grepl("1 of 8 simulated null statistics have \\|t\\| = 0", m), grepl("No result is returned", m))
## 3. successful results are bit-identical to the frozen outputs (ct_fit_points = 1L)
source("ref_compare.R")
ref_same(suppressWarnings(ct_test(d$x, d$y, seed = 11, ct_fit_points = 1L))$table, noabs(FX$v040$ct_q), "ct_q")
ref_same(ct_test(t(readRDS("ref_engines.rds")$x2), rep(c("a", "b"), each = 6), seed = 11, method = "block")$table, noabs(FX$v040$ct_b), "ct_b")
ref_same(suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 3, keep_weights = TRUE, ct_fit_points = 1L))$tree_weights, FX$v040$erf_ct, "erf_ct")
cat("numerical-failure tests passed\n")
