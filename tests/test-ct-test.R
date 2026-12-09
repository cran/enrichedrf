## ct_test(): standalone CT, and agreement with the CT weights used inside erf()
library(enrichedrf)
d <- readRDS("ref_standard.rds")$data; x <- d$x; y <- d$y
set.seed(11); before <- .Random.seed

## structure, reproducibility, caller RNG untouched
a <- ct_test(x, y, seed = 2026)
b <- ct_test(x, y, seed = 2026)
stopifnot(identical(.Random.seed, before), inherits(a, "erf_ct"), identical(a, b),
          identical(a$table$feature, colnames(x)), nrow(a$curves) == ncol(x),
          all(c("feature", "class", "statistic", "sp", "p_value", "q_value", "raw_weight", "weight") %in% names(a$table)),
          abs(sum(a$table$weight) - 1) < 1e-12, all(a$table$p_value >= 0 & a$table$p_value <= 1),
          all(a$table$q_value >= 0.001 & a$table$q_value <= 1), a$settings$lattice_used)
stopifnot(!identical(a$table$p_value, ct_test(x, y, seed = 2027)$table$p_value))
## informative features (1:6 shifted) get small p-values / large weights
stopifnot(mean(a$table$weight[1:6]) > mean(a$table$weight[-(1:7)]))
## transformations act on the same p- and q-values
ai <- ct_test(x, y, seed = 2026, q_transform = "inverse")
stopifnot(identical(ai$table$p_value, a$table$p_value), identical(ai$table$q_value, a$table$q_value),
          isTRUE(all.equal(ai$table$raw_weight, enrichedrf:::wfda(a$table$p_value, 0.99, "inverse"))),
          !identical(ai$table$weight, a$table$weight))
## engines agree for the same sampler
stopifnot(identical(ct_test(x, y, seed = 5, engine = "R")$table, ct_test(x, y, seed = 5)$table))
## seed = NULL uses and advances the current stream
set.seed(3); s1 <- ct_test(x, y); set.seed(3); s2 <- ct_test(x, y)
stopifnot(identical(s1$table, s2$table))
stopifnot(identical(ct_test(x, y, seed = 99)$table, { set.seed(99, kind = "L'Ecuyer-CMRG"); r <- ct_test(x, y)$table; RNGkind("Mersenne-Twister"); r }))

## agreement with erf(): bootstrap = FALSE -> tree t computes CT on all samples, on stream t
stream <- enrichedrf:::erf_tree_seeds(2026, 3)
for (tr in c("neglog", "inverse")) {
  f <- erf(x, y, weighting = "conditional", ntree = 3, seed = 2026, bootstrap = FALSE, q_transform = tr, keep_weights = TRUE)
  for (t in 1:3) stopifnot(identical(unname(f$tree_weights[, t]), ct_test(x, y, seed = stream[[t]], q_transform = tr)$table$weight))
}
## agreement with erf() with the bootstrap: replay tree 1's in-bag draw, then CT on the same stream
f <- erf(x, y, weighting = "conditional", ntree = 2, seed = 7, keep_weights = TRUE)
s <- enrichedrf:::erf_tree_seeds(7, 1)[[1]]
assign(".Random.seed", s, envir = globalenv())
n <- nrow(x); id <- integer(0)
while (length(id) < f$control$min_inbag || any(tabulate(as.integer(y[id]), nbins = 2L) < 2L)) id <- unique(sample(n, replace = TRUE))
stopifnot(identical(sort(id), f$forest$trees[[1]]$inbag))
w1 <- ct_test(x[id, ], y[id])$table$weight                 # seed = NULL: continues the replayed stream
stopifnot(identical(unname(f$tree_weights[, 1]), w1))
set.seed(11)

## classes: constant and perfectly separating features
xc <- x; xc[, 2] <- 5; xc[, 3] <- ifelse(y == "A", 0, 1)   # feature 2 constant, feature 3 separates the classes perfectly
k <- ct_test(xc, y, seed = 1)
stopifnot(k$table$class[2] == "constant", k$table$p_value[2] == 1, k$table$class[3] == "perfect", k$table$p_value[3] == 0,
          is.na(k$table$statistic[2]), is.na(k$curves[3, 1]), k$table$weight[3] == max(k$table$weight))

## input errors
err <- function(expr, pat) { e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e))) }
err(ct_test(x, factor(rep(c("a", "b", "c"), 8))), "exactly two classes")
err(ct_test(x, factor(c("a", rep("b", 23)))), ">= 2 samples per class")
xn <- x; xn[1, 1] <- NA; err(ct_test(xn, y), "NA")
err(ct_test(x, y, seed = c(1, 2)), "seed must be")
err(ct_test(x, y, offset = 1), "offset")
cat("ct_test tests passed\n")
