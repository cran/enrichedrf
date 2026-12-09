## q-value -> weight transformations: "inverse" (1/q - offset, frozen) and
## "neglog" (-log q, default; normalization, monotonicity, edge cases.
library(enrichedrf)
source("ref_compare.R")
qvalues <- enrichedrf:::qvalues; wfda <- enrichedrf:::wfda; weight_steps <- enrichedrf:::weight_steps
L <- readRDS("ref_helpers.rds")

## 1. "inverse" reproduces the frozen outputs (exactly with the reference arithmetic, see ref_compare.R; ties, zeros, ones, tiny, n = 1, n = 3)
for (nm in names(L$wfda$p)) {
  p <- L$wfda$p[[nm]]
  ref_same(wfda(p, 0.99, "inverse"), L$wfda$ref[[nm]]$k099, paste("wfda 0.99", nm))
  ref_same(wfda(p, 0.5, "inverse"), L$wfda$ref[[nm]]$k05, paste("wfda 0.5", nm))
}
## ... and so do the complete T and CT weight vectors on fixed data (frozen used reference)
d <- readRDS("ref_standard.rds")$data; tx <- t(d$x)
ref_same(enrichedrf:::wcomp(tx, d$y, 0.99, fun = enrichedrf:::runt, transform = "inverse"), L$wcomp$T, "wcomp T")
## (the CT weight vector is not compared: CT uses Welch's t, see test-welch-cf-engines.R)

## 2. q-values: midpoint with the next larger p, times n / rank, in [0.001, 1]
set.seed(1); p <- runif(200)
q <- qvalues(p); o <- order(p); ps <- p[o]
stopifnot(all(q >= 0.001 & q <= 1),
          isTRUE(all.equal(q[o], pmin(1, pmax(0.001, c((ps[-1] + ps[-200]) / 2, ps[200]) * 200 / (1:200))))))
stopifnot(all(qvalues(c(0, 0, 1e-300, 0.5)) >= 0.001), qvalues(c(0, 0, 0)) == 0.001)   # zero / tiny p -> q floored at 0.001

## 3. "neglog": -log(q) before the monotone step; bounds; q = 1 -> weight 0
raw <- wfda(p, transform = "neglog")
stopifnot(all(raw >= 0), all(raw <= -log(0.001) + 1e-12))
r0 <- -log(q); k <- order(-p)                          # monotone step: running max in order of decreasing p
stopifnot(isTRUE(all.equal(raw[k], cummax(r0[k]))))
stopifnot(identical(wfda(c(1, 1, 1), transform = "neglog"), c(0, 0, 0)))
stopifnot(max(wfda(c(0, 0, runif(8)), transform = "neglog")) == -log(0.001))   # two zero p-values: q floored at 0.001
## inverse bounds: [1 - offset, 1000 - offset]
ri <- wfda(c(0, runif(50), 1), 0.99, "inverse")
stopifnot(min(ri) >= 0.01 - 1e-12, max(ri) <= 999.01 + 1e-9)

## 4. both: non-increasing in p (smaller p never gets a smaller weight); ties get equal weights
for (tr in c("neglog", "inverse")) {
  w <- wfda(p, 0.99, tr); oo <- order(p)
  stopifnot(all(diff(w[oo]) <= 1e-12))
  wt <- wfda(c(0.2, 0.2, 0.2, 0.9, 0.01), 0.99, tr); stopifnot(length(unique(wt[1:3])) == 1)
}

## 5. normalization: weights sum to 1; all-zero weights are an error, not silently replaced
for (tr in c("neglog", "inverse")) { s <- weight_steps(p, 0.99, tr); stopifnot(abs(sum(s$weight) - 1) < 1e-12, identical(s$q, q)) }
e <- try(weight_steps(c(1, 1, 1, 1), 0.99, "neglog"), silent = TRUE)
stopifnot(inherits(e, "try-error"), grepl("sum to 0", e))
stopifnot(abs(sum(weight_steps(c(1, 1, 1, 1), 0.99, "inverse")$weight) - 1) < 1e-12)   # inverse: 0.01 each -> equal weights
stopifnot(inherits(try(wfda(p, 0.99, "sqrt"), silent = TRUE), "try-error"))

## 6. erf(): default is neglog; the two transformations give different forests; the
##    forest with neglog is reproducible and its stored per-tree weights are -log(q)-based
fn <- erf(d$x, d$y, weighting = "test", ntree = 15, seed = 3, keep_weights = TRUE)
fi <- erf(d$x, d$y, weighting = "test", ntree = 15, seed = 3, q_transform = "inverse", keep_weights = TRUE)
fn2 <- erf(d$x, d$y, weighting = "test", ntree = 15, seed = 3, q_transform = "neglog")
stopifnot(identical(fn$q_transform, "neglog"), identical(fi$q_transform, "inverse"),
          identical(fn$oob$prob, fn2$oob$prob), !identical(fn$tree_weights, fi$tree_weights),
          identical(dim(fn$tree_weights), c(ncol(d$x), 15L)), all(abs(colSums(fn$tree_weights) - 1) < 1e-12),
          all(fn$tree_weights >= 0), all(fi$tree_weights > 0))
## the weights of tree 1 are those of wcomp() on tree 1's in-bag sample, taken in
## the order of the bootstrap draw (the stored $inbag is sorted; summation order
## matters in the last bit), so the draw is replayed on tree 1's stream
assign(".Random.seed", enrichedrf:::erf_tree_seeds(3, 1)[[1]], envir = globalenv())
id <- integer(0)
while (length(id) < fi$control$min_inbag || any(tabulate(as.integer(d$y[id]), nbins = 2L) < 2L)) id <- unique(sample(nrow(d$x), replace = TRUE))
stopifnot(identical(sort(id), fi$forest$trees[[1]]$inbag))
for (tr in c("inverse", "neglog")) {
  w1 <- enrichedrf:::wcomp(tx[, id, drop = FALSE], d$y[id], 0.99, fun = enrichedrf:::runt, transform = tr)
  stopifnot(identical(unname((if (tr == "inverse") fi else fn)$tree_weights[, 1]), unname(w1)))
}
set.seed(4)

## 7. too few positive -log(q) weights for mtry -> informative error (no silent fallback)
set.seed(2)
xz <- cbind(matrix(1, 24, 30), d$x[, 1:2])                 # 30 constant features (p = 1, q = 1) + 2 informative
colnames(xz) <- paste0("z", 1:32)
e <- try(erf(xz, d$y, weighting = "test", mtry = 6, ntree = 2, seed = 1), silent = TRUE)
stopifnot(inherits(e, "try-error"), grepl("positive weight", e) || grepl("sum to 0", e))
fz <- suppressWarnings(erf(xz, d$y, weighting = "test", mtry = 6, ntree = 2, seed = 1, q_transform = "inverse"))   # inverse: always positive
stopifnot(inherits(fz, "erf"))
cat("q-transformation tests passed\n")
