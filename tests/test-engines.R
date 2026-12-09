## R and compiled CT engines agree exactly under the same sampler (same random stream)
library(enrichedrf)
d <- readRDS("ref_standard.rds")$data
xn <- d$x[1:4, ]
for (smp in c("sample.int", "lattice")) {
  fr <- erf(d$x, d$y, weighting = "conditional", ntree = 4, seed = 3, engine = "R", sampler = smp)
  fi <- erf(d$x, d$y, weighting = "conditional", ntree = 4, seed = 3, engine = "rcpp_idx", sampler = smp)
  ff <- erf(d$x, d$y, weighting = "conditional", ntree = 4, seed = 3, engine = "rcpp_fused", sampler = smp)
  stopifnot(identical(fr$oob$prob, ff$oob$prob), identical(fr$oob$prob, fi$oob$prob),
            identical(predict(fr, xn, type = "prob"), predict(ff, xn, type = "prob")))
  cat("CT engines agree with sampler", smp, "\n")
}
## the CT weights themselves: R vs C++ on one sample, same RNG state
tx <- t(d$x); grp <- d$y
set.seed(7); wR <- enrichedrf:::wcomp(tx, grp, 0.99, fun = function(x, g) enrichedrf:::runct(x, g, "sample.int", "R"))
set.seed(7); wC <- enrichedrf:::wcomp(tx, grp, 0.99, fun = function(x, g) enrichedrf:::runct(x, g, "sample.int", "rcpp_fused"))
stopifnot(identical(wR, wC), abs(sum(wC) - 1) < 1e-12, all(wC > 0))
