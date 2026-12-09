## Frozen reference forests: with q_transform = "inverse" OOB class scores and labels must
## be identical to tests/ref_standard.rds.  Equal weighting does not use q-values and must
## agree for both q_transform values.  Conditional-t forests are covered by test-interface.R.
library(enrichedrf)
source("ref_compare.R")
R <- readRDS("ref_standard.rds"); d <- R$data
for (nm in setdiff(names(R$runs), grep("^CT", names(R$runs), value = TRUE))) {
  a <- R$runs[[nm]]
  f <- erf(d$x, d$y, weighting = if (is.null(a$www)) "equal" else c(T = "test")[[a$www]], q_transform = "inverse", ntree = R$ntree, seed = R$seed,
           engine = if (is.null(a$engine)) "rcpp_fused" else a$engine,
           sampler = if (is.null(a$sampler)) "lattice" else a$sampler)
  ref_same(unname(f$oob$prob), R$ref[[nm]]$prob, paste(nm, "prob"))
  stopifnot(identical(as.character(f$oob$class), R$ref[[nm]]$res),
            identical(as.numeric(f$oob$noob), as.numeric(R$ref[[nm]]$noob)),
            isTRUE(all.equal(f$oob$error, R$ref[[nm]]$err)))
  cat(nm, "identical to its reference\n")
}
## equal weighting ignores q_transform
fe <- erf(d$x, d$y, ntree = R$ntree, seed = R$seed)
ref_same(unname(fe$oob$prob), R$ref$equal$prob, "equal prob"); stopifnot(is.na(fe$q_transform))
## tree-control defaults; the q-value transformation defaults to -log(q)
stopifnot(identical(formals(erf)$q_transform, quote(c("neglog", "inverse"))))
f <- erf(d$x, d$y, ntree = 2)
stopifnot(f$control$minsplit == 10, f$control$minbucket == 4, f$control$minority_stop == 3, f$control$max_levels == 12,
          f$control$node_min == floor(nrow(d$x) / 2 + 2) + 1, f$control$min_inbag == floor(nrow(d$x) / 2 + 2) + 1,
          f$control$child_count == "rows", f$mtry == ceiling(sqrt(ncol(d$x))), f$offset == 0.99)
