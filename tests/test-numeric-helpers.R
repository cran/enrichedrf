## pooled_se() and monotone_spline_at() reproduce the frozen pooled-SE reference and
## the frozen spline reference (exactly with the reference arithmetic, see ref_compare.R)
library(enrichedrf)
source("ref_compare.R")
L <- readRDS("ref_helpers.rds")
for (nm in names(L$rssp$cases)) {
  a <- L$rssp$cases[[nm]]
  ref_same(enrichedrf:::pooled_se(a[[1]], a[[2]]), L$rssp$ref[[nm]], paste("pooled_se", nm))
}
stopifnot(all(is.nan(L$rssp$ref$onecol)))                   # 1-column group: NaN, as in reference
nk20 <- 0L
for (nm in names(L$smdecreasing$cases)) {
  a <- L$smdecreasing$cases[[nm]]
  out <- enrichedrf:::monotone_spline_at(a$fit, a$w, a$decreasing)
  stopifnot(length(out) == length(a$w), !anyNA(out))           # always aligned with the requested points
  if (length(a$fit$x) >= 20L) { nk20 <- nk20 + 1L
    ref_same(out, L$smdecreasing$ref[[nm]], paste("monotone_spline_at case", nm))
  } else stopifnot(identical(L$smdecreasing$ref[[nm]], a$fit$y)) # reference: values at the knots, the frozen correction
}
stopifnot(nk20 >= 30L)
## missing fitted values are an error, as in reference
stopifnot(inherits(try(enrichedrf:::monotone_spline_at(list(x = 1:25, y = c(NA, 25:2)), 1:5), silent = TRUE), "try-error"))
d <- readRDS("ref_standard.rds")$data
invisible(erf(d$x, d$y, weighting = "conditional", ntree = 2, seed = 1)); invisible(ct_test(d$x, d$y, seed = 1))
cat(length(L$rssp$cases), "rssp and", nk20, "smdecreasing cases (>= 20 knots) identical to the reference\n")
