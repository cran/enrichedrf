## predict() on new data; the stored forest reproduces the training OOB scores;
## serialization; column matching.
library(enrichedrf)
d <- readRDS("ref_standard.rds")$data
x <- d$x; y <- d$y
f <- erf(x, y, weighting = "test", ntree = 12, seed = 5)
## OOB scores recomputed from the stored trees (each tree applied to its own OOB rows)
X <- enrichedrf:::erf_newdata(f, x)
sc <- matrix(0, nrow(x), 2); cnt <- numeric(nrow(x))
for (tr in f$forest$trees) {
  o <- setdiff(seq_len(nrow(x)), tr$inbag)
  sc[o, ] <- sc[o, ] + enrichedrf:::predict_tree(tr, X)[o, , drop = FALSE]; cnt[o] <- cnt[o] + 1
}
stopifnot(identical(unname(sc / cnt), unname(f$oob$prob)))
## new samples
set.seed(99)
xn <- matrix(rnorm(5 * ncol(x)), 5, dimnames = list(paste0("new", 1:5), colnames(x)))
p <- predict(f, xn, type = "prob"); cl <- predict(f, xn)
stopifnot(is.matrix(p), identical(dim(p), c(5L, 2L)), identical(colnames(p), levels(y)), identical(rownames(p), rownames(xn)),
          all(abs(rowSums(p) - 1) < 1e-12), all(p >= 0), is.factor(cl), identical(levels(cl), levels(y)),
          identical(as.character(cl), levels(y)[max.col(p, ties.method = "first")]))
## no newdata -> OOB predictions
stopifnot(identical(predict(f), f$oob$class), identical(predict(f, type = "prob"), f$oob$prob))
## columns matched by name: permuted / extra columns give the same result; data frame input
xp <- cbind(extra = 1, xn[, rev(colnames(xn))])
stopifnot(identical(predict(f, xp, type = "prob"), p), identical(predict(f, as.data.frame(xn), type = "prob"), p))
stopifnot(inherits(try(predict(f, xn[, -3]), silent = TRUE), "try-error"))
## unnamed training columns -> positional matching
xu <- unname(x); fu <- erf(xu, y, ntree = 3, seed = 1)
stopifnot(identical(dim(predict(fu, unname(xn), type = "prob")), c(5L, 2L)),
          inherits(try(predict(fu, unname(xn)[, -1]), silent = TRUE), "try-error"))
## serialization round trip (predictions identical in a fresh object)
tf <- tempfile(fileext = ".rds"); saveRDS(f, tf); g <- readRDS(tf); unlink(tf)
stopifnot(identical(predict(g, xn, type = "prob"), p), identical(predict(g, xn), cl))
## keep_forest = FALSE: OOB kept, prediction refused with a clear message
h <- erf(x, y, ntree = 3, seed = 1, keep_forest = FALSE)
e <- try(predict(h, xn), silent = TRUE); stopifnot(inherits(e, "try-error"), grepl("keep_forest", e))
cat("predict tests passed\n")
