## Two-class test weighting against frozen outputs (tests/ref_conditional.rds): OOB scores,
## labels, per-tree weights and predictions, both transformations.
library(enrichedrf)
source("ref_compare.R")
R <- readRDS("ref_conditional.rds"); d <- readRDS("ref_standard.rds")$data
for (tr in c("neglog", "inverse")) {
  f <- suppressWarnings(erf(d$x, d$y, weighting = "test", q_transform = tr, ntree = 15, seed = 2026, keep_weights = TRUE))
  o <- R$v02[[paste("T", tr, sep = "_")]]
  ref_same(f$oob$prob, o$prob, paste("T", tr, "prob")); ref_same(f$tree_weights, o$weights, paste("T", tr, "weights"))
  ref_same(predict(f, d$x[1:6, ] + 0.1, type = "prob"), o$test, paste("T", tr, "test"))
  stopifnot(identical(as.character(f$oob$class), o$cls), identical(f$statistic, "t"), identical(f$weighting, "test"))
}
f <- suppressWarnings(erf(d$x, d$y, weighting = "conditional", ntree = 3, seed = 1))
stopifnot(identical(f$conditional$method, "quantreg"), identical(f$conditional$engine, "rcpp_fused"), identical(f$conditional$sampler, "lattice"), identical(f$conditional$statistic, "CT"))
e <- suppressWarnings(erf(d$x, d$y, ntree = 3, seed = 1)); stopifnot(identical(e$statistic, "none"), is.na(e$conditional$method))
cat("two-class test weighting matches its reference\n")
