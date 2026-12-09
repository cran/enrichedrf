## input validation and diagnostics
library(enrichedrf)
d <- readRDS("ref_standard.rds")$data
x <- d$x; y <- d$y
err <- function(expr, pat) {
  e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e)))
}
err(erf(x, replace(y, 2, NA)), "y contains NA")
err(erf(x[, 1:5], y[-1]), "length\\(y\\)")
err(erf(x, factor(rep("A", nrow(x)))), "at least two classes")
xna <- x; xna[3, 4] <- NA
err(erf(xna, y, weighting = "test"), "no NA")
err(erf(xna, y, weighting = "conditional"), "no NA")
y3 <- factor(rep(c("a", "b", "c"), length.out = nrow(x)))
err(erf(x, y, feature_weights = rep(-1, ncol(x))), "non-negative")
err(erf(x, y, feature_weights = c(1, rep(0, ncol(x) - 1))), "positive")
err(erf(x, y, feature_weights = rep(NA_real_, ncol(x))), "finite")
err(erf(x, y, feature_weights = 1:3), "length ncol")
err(erf(x, y, mtry = 0), "mtry must")
err(erf(x, y, offset = 1), "offset")
err(erf(x, y, ntrees = 3), "unused argument")
err(erf(x, y, minsplit = 0), "minsplit")
xc <- as.data.frame(x); xc$g1 <- as.character(xc$g1); err(erf(xc, y), "numeric")
xi <- x; xi[1, 1] <- Inf; err(erf(xi, y), "infinite")
## equal weighting tolerates NA in x (rpart surrogates) and 3 classes
f3 <- erf(xna, y3, ntree = 4, seed = 1)
stopifnot(identical(colnames(f3$oob$prob), c("a", "b", "c")), nlevels(predict(f3, x[1:3, ])) == 3)
## custom weights: zero-weight features are never candidates
w <- c(rep(1, 10), rep(0, ncol(x) - 10))
fw <- erf(x, y, feature_weights = w, mtry = 3, ntree = 5, seed = 1)
used <- unique(unlist(lapply(fw$forest$trees, function(t) unlist(lapply(t$nodes, function(n) n$fit$vars)))))
stopifnot(fw$weighting == "custom", all(used %in% paste0("f", 1:10)))
## very small n: the default controls are infeasible -> clear error, no silent change
xs <- x[1:4, ]; ys <- factor(c("A", "A", "B", "B"))
err(erf(xs, ys), "min_inbag")
## explicit small-sample settings are honoured; trees that cannot split are reported
f0 <- withCallingHandlers(erf(xs, ys, bootstrap = FALSE, ntree = 3), warning = function(w) {
  stopifnot(grepl("could not split at the root", conditionMessage(w))); invokeRestart("muffleWarning") })
stopifnot(f0$diagnostics$nosplit_root_trees == 3, !f0$oob$available, all(predict(f0, xs, type = "prob") == 0.5))
err(predict(f0), "no OOB")
x8 <- rbind(x[y == "A", ][1:4, ], x[y == "B", ][1:4, ]); y8 <- factor(rep(c("A", "B"), each = 4))
f8 <- suppressWarnings(erf(x8, y8, weighting = "test", ntree = 20, seed = 1, minsplit = 4, minbucket = 2))
stopifnot(f8$control$minsplit == 4, f8$control$minbucket == 2, f8$diagnostics$nosplit_root_trees == 0)
## absent OOB coverage: with 1 tree most samples are never out-of-bag -> warning, NA predictions
w1 <- NULL
f1 <- withCallingHandlers(erf(x, y, ntree = 1, seed = 1),
                          warning = function(w) { w1 <<- conditionMessage(w); invokeRestart("muffleWarning") })
stopifnot(grepl("never out-of-bag", w1), anyNA(f1$oob$class), length(f1$diagnostics$never_oob) == sum(is.na(f1$oob$class)))
## a feature named "y" is safe (internal names f1..fp)
xy <- x; colnames(xy)[1] <- "y"
fy <- erf(xy, y, ntree = 2, seed = 1)
stopifnot(identical(dim(predict(fy, xy, type = "prob")), dim(fy$oob$prob)))
cat("edge-case tests passed\n")
