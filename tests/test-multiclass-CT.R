## Stage 3: weighting = "conditional" uses conditional F with three or more classes; both
## conditional estimators; agreement of erf() with the standalone functions.
library(enrichedrf)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(32)
lev <- c("zeta", "alpha", "mid")
y <- factor(rep(lev, c(12, 15, 18)), levels = lev)
n <- length(y); p <- 150
x <- matrix(rnorm(n * p), n, p, dimnames = list(paste0("s", 1:n), paste0("g", 1:p)))
x[y == "alpha", 1:8] <- x[y == "alpha", 1:8] + 2.5; x[y == "mid", 9:16] <- x[y == "mid", 9:16] - 2.5
replay <- function(fit, seed, t, yy) {                       # the bootstrap draw of tree t, leaving the RNG on its stream
  assign(".Random.seed", enrichedrf:::erf_tree_seeds(seed, t)[[t]], envir = globalenv())
  id <- integer(0)
  while (length(id) < fit$control$min_inbag || any(tabulate(as.integer(yy[id]), nbins = nlevels(yy)) < 2L)) id <- unique(sample(length(yy), replace = TRUE))
  stopifnot(identical(sort(id), fit$forest$trees[[t]]$inbag))
  id
}

for (m in c("quantreg", "block")) for (tr in c("neglog", "inverse")) {
  f <- erf(x, y, weighting = "conditional", method = m, q_transform = tr, ntree = 12, seed = 7, keep_weights = TRUE)
  ## what was actually used is recorded
  stopifnot(identical(f$weighting, "conditional"), identical(f$statistic, "CF"), identical(f$conditional$statistic, "CF"), identical(f$conditional$method, m),
            identical(f$conditional$engine, "rcpp_fused"), identical(f$conditional$sampler, if (m == "block") "permutation" else "lattice"), identical(f$q_transform, tr))
  ## identical to cf_test() on the in-bag samples of each tree, on the stream of that tree
  for (t in 1:2) {
    id <- replay(f, 7, t, y)
    w <- cf_test(x[id, ], y[id], q_transform = tr, method = m)$table$weight
    stopifnot(identical(unname(f$tree_weights[, t]), w))
  }
  set.seed(1)
  stopifnot(identical(colnames(f$oob$prob), lev),
            all(abs(colSums(f$tree_weights) - 1) < 1e-12), mean(rowMeans(f$tree_weights)[1:16]) > 2 * mean(rowMeans(f$tree_weights)[-(1:16)]))
}
## print shows the actual statistic
f <- erf(x, y, weighting = "conditional", ntree = 12, seed = 7, keep_weights = TRUE)
out <- capture.output(print(f)); stopifnot(any(grepl("conditional F", out)), any(grepl("method quantreg", out)))
## weights come from in-bag samples only (out-of-bag sample changed -> same weights)
oob1 <- setdiff(seq_len(n), f$forest$trees[[1]]$inbag); x2 <- x; x2[oob1[1], ] <- x2[oob1[1], ] + 10
f2 <- erf(x2, y, weighting = "conditional", ntree = 1, seed = 7, keep_weights = TRUE)
stopifnot(identical(f2$tree_weights[, 1], f$tree_weights[, 1]))
## serial = parallel, for both estimators, with predictions; serialization
xn <- x[c(1, 20, 40), ] + 0.05
for (m in c("quantreg", "block")) {
  s <- erf(x, y, weighting = "conditional", method = m, ntree = 8, seed = 3)
  q <- erf(x, y, weighting = "conditional", method = m, ntree = 8, seed = 3, workers = 2)
  stopifnot(identical(s$oob$prob, q$oob$prob), identical(predict(s, xn, type = "prob"), predict(q, xn, type = "prob")), identical(q$statistic, "CF"))
  tf <- tempfile(); saveRDS(s, tf); g <- readRDS(tf); unlink(tf); stopifnot(identical(predict(g, xn, type = "prob"), predict(s, xn, type = "prob")))
}
## prediction and class order
fq <- erf(x, y, weighting = "conditional", ntree = 30, seed = 2)
pp <- predict(fq, xn, type = "prob")
stopifnot(identical(colnames(pp), lev), all(abs(rowSums(pp) - 1) < 1e-12), identical(as.character(predict(fq, xn)), c("zeta", "alpha", "mid")))
## binary: method = "block" is the conditional t of ct_test(method = "block") ...
yb <- droplevels(y[y != "mid"]); xb <- x[y != "mid", ]
fb <- suppressWarnings(erf(xb, yb, weighting = "conditional", method = "block", ntree = 6, seed = 5, keep_weights = TRUE))
stopifnot(identical(fb$statistic, "CT"), identical(fb$conditional$method, "block"), identical(fb$conditional$engine, "rcpp_fused"), identical(fb$conditional$sampler, "permutation"))
id <- replay(fb, 5, 1, yb); stopifnot(identical(unname(fb$tree_weights[, 1]), ct_test(xb[id, ], yb[id], method = "block")$table$weight))
## ... and the default is the compiled quantile-regression CT of ct_test()
fd <- suppressWarnings(erf(xb, yb, weighting = "conditional", ntree = 6, seed = 5, keep_weights = TRUE))
stopifnot(identical(fd$conditional$method, "quantreg"), identical(fd$conditional$engine, "rcpp_fused"), !identical(fd$tree_weights, fb$tree_weights))
id <- replay(fd, 5, 1, yb); stopifnot(identical(unname(fd$tree_weights[, 1]), ct_test(xb[id, ], yb[id])$table$weight))
set.seed(1)
## zero variance in training data: constant and perfect features
xz <- x; xz[, 2] <- 1; xz[, 3] <- as.numeric(y)
fz <- erf(xz, y, weighting = "conditional", ntree = 6, seed = 4, keep_weights = TRUE)
stopifnot(!anyNA(fz$tree_weights), rowMeans(fz$tree_weights)[3] >= max(rowMeans(fz$tree_weights)) - 1e-12, all(fz$tree_weights[2, ] <= fz$tree_weights[3, ]))
## a failure inside a tree is an error, never a silent fallback
err <- function(expr, pat) { e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e))) }
err(erf(x[, 1:10], y, weighting = "conditional", method = "block", ntree = 2, seed = 1), "at least 20 features")
y1 <- factor(c("a", rep("b", 22), rep("c", 22))); err(erf(x, y1, weighting = "conditional"), ">= 2 training samples per class")
xna <- x; xna[2, 2] <- NA; err(erf(xna, y, weighting = "conditional"), "no NA")
cat("multiclass CT (conditional F) tests passed\n")
