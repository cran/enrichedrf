## Stage 2: weighting = "test" with three or more classes uses one-way ANOVA F p-values.
library(enrichedrf)
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
set.seed(31)
lev <- c("zeta", "alpha", "mid")                             # class order is deliberately not alphabetical
y <- factor(rep(lev, c(12, 15, 18)), levels = lev)
n <- length(y); p <- 120
x <- matrix(rnorm(n * p), n, p, dimnames = list(paste0("s", 1:n), paste0("g", 1:p)))
x[y == "alpha", 1:8] <- x[y == "alpha", 1:8] + 2.5; x[y == "mid", 9:16] <- x[y == "mid", 9:16] - 2.5

## the statistic actually used is recorded; class order and probabilities
f <- erf(x, y, weighting = "test", ntree = 40, seed = 1, keep_weights = TRUE)
stopifnot(identical(f$weighting, "test"), identical(f$statistic, "F"), is.na(f$conditional$statistic), identical(f$levels, lev),
          identical(colnames(f$oob$prob), lev), identical(levels(f$oob$class), lev), identical(rownames(f$oob$prob), rownames(x)))
ok <- !is.na(f$oob$class)
stopifnot(all(abs(rowSums(f$oob$prob[ok, ]) - 1) < 1e-12), all(f$oob$prob[ok, ] >= 0),
          identical(as.character(f$oob$class[ok]), lev[max.col(f$oob$prob[ok, ], ties.method = "first")]),
          identical(dim(f$oob$confusion), c(3L, 3L)), identical(rownames(f$oob$confusion), lev), f$oob$error < 0.25)
out <- capture.output(print(f)); stopifnot(any(grepl("one-way ANOVA F", out)))
## prediction: class order, probabilities, informative features chosen more often
xn <- x[c(1, 20, 40), ] + 0.05; pp <- predict(f, xn, type = "prob"); pc <- predict(f, xn)
stopifnot(identical(colnames(pp), lev), all(abs(rowSums(pp) - 1) < 1e-12), identical(levels(pc), lev),
          identical(as.character(pc), lev[max.col(pp, ties.method = "first")]), identical(as.character(pc), c("zeta", "alpha", "mid")))
stopifnot(mean(rowMeans(f$tree_weights)[1:16]) > 2 * mean(rowMeans(f$tree_weights)[-(1:16)]))
## every tree has >= 2 distinct in-bag samples per class
for (t in f$forest$trees) stopifnot(all(tabulate(as.integer(y[t$inbag]), nbins = 3L) >= 2L))
## weights come from the in-bag samples only: changing a sample that is out-of-bag in
## tree 1 leaves the weights of tree 1 exactly unchanged; changing an in-bag sample does not
oob1 <- setdiff(seq_len(n), f$forest$trees[[1]]$inbag); x2 <- x; x2[oob1[1], ] <- x2[oob1[1], ] + 10
f2 <- erf(x2, y, weighting = "test", ntree = 1, seed = 1, keep_weights = TRUE)
x3 <- x; x3[f$forest$trees[[1]]$inbag[1], ] <- x3[f$forest$trees[[1]]$inbag[1], ] + 10
f3 <- erf(x3, y, weighting = "test", ntree = 1, seed = 1, keep_weights = TRUE)
stopifnot(identical(f2$tree_weights[, 1], f$tree_weights[, 1]), !identical(f3$tree_weights[, 1], f$tree_weights[, 1]))
## the weights are the transformed ANOVA q-values (replayed on the stream of tree 1, in draw order)
assign(".Random.seed", enrichedrf:::erf_tree_seeds(1, 1)[[1]], envir = globalenv())
id <- integer(0); while (length(id) < f$control$min_inbag || any(tabulate(as.integer(y[id]), nbins = 3L) < 2L)) id <- unique(sample(n, replace = TRUE))
stopifnot(identical(sort(id), f$forest$trees[[1]]$inbag))
w1 <- enrichedrf:::wcomp(t(x)[, id], y[id], 0.99, fun = enrichedrf:::runf, transform = "neglog")
stopifnot(identical(unname(f$tree_weights[, 1]), unname(w1)))
set.seed(1)
## ANOVA p-values against stats::aov
p1 <- enrichedrf:::runf(t(x), y)
stopifnot(isTRUE(all.equal(unname(p1[1:6]), vapply(1:6, function(j) summary(stats::aov(x[, j] ~ y))[[1]][1, "Pr(>F)"], 0))))
## both transformations, reproducibility, serial = parallel, serialization
fi <- erf(x, y, weighting = "test", q_transform = "inverse", ntree = 40, seed = 1, keep_weights = TRUE)
stopifnot(identical(fi$q_transform, "inverse"), !identical(fi$tree_weights, f$tree_weights), all(fi$tree_weights > 0),
          identical(erf(x, y, weighting = "test", ntree = 40, seed = 1)$oob$prob, f$oob$prob))
fp <- erf(x, y, weighting = "test", ntree = 40, seed = 1, workers = 2)
stopifnot(identical(fp$oob$prob, f$oob$prob), identical(predict(fp, xn, type = "prob"), pp), identical(fp$statistic, "F"))
tf <- tempfile(); saveRDS(f, tf); g <- readRDS(tf); unlink(tf); stopifnot(identical(predict(g, xn, type = "prob"), pp))
## four classes, unbalanced, a class of 2 samples; numeric-looking labels keep their factor order
y4 <- factor(c(rep("10", 2), rep("2", 8), rep("33", 15), rep("1", 20)), levels = c("10", "2", "33", "1"))
x4 <- x; x4[y4 == "10", 20:25] <- x4[y4 == "10", 20:25] + 3
f4 <- suppressWarnings(erf(x4, y4, weighting = "test", ntree = 30, seed = 2, minority_stop = 1L))
stopifnot(identical(colnames(f4$oob$prob), levels(y4)), identical(f4$statistic, "F"), all(tabulate(as.integer(y4[f4$forest$trees[[3]]$inbag]), nbins = 4L) >= 2L),
          identical(colnames(predict(f4, x4[1:2, ], type = "prob")), levels(y4)))
## unused levels are dropped; exactly two used levels of a three-level factor is the t path
y2 <- factor(rep(c("a", "b"), c(22, 23)), levels = c("a", "b", "unused"))
stopifnot(identical(suppressWarnings(erf(x, y2, weighting = "test", ntree = 3, seed = 1))$statistic, "t"))
## zero variance: constant features, features constant within classes
xz <- x; xz[, 2] <- 1; xz[, 3] <- as.numeric(y)
fz <- erf(xz, y, weighting = "test", ntree = 20, seed = 3, keep_weights = TRUE)
pz <- enrichedrf:::runf(t(xz), y)
stopifnot(pz[2] == 1, pz[3] == 0, !anyNA(fz$tree_weights), rowMeans(fz$tree_weights)[3] >= max(rowMeans(fz$tree_weights)) - 1e-12)
## per-class requirements
err <- function(expr, pat) { e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e))) }
y1 <- factor(c("a", rep("b", 22), rep("c", 22)))
err(erf(x, y1, weighting = "test"), ">= 2 training samples per class")
err(erf(x[1:30, ], factor(rep(c("a", "b", "c", "d", "e", "f"), each = 5)), weighting = "test", max_boot_attempts = 1L, min_inbag = 2, mtry = 5), "probability about")
ysm <- factor(rep(letters[1:12], each = 2))
err(erf(matrix(rnorm(24 * 10), 24), ysm, weighting = "test", min_inbag = 2), "probability about")
xna <- x; xna[2, 2] <- NA; err(erf(xna, y, weighting = "test"), "no NA")
## bootstrap = FALSE: all samples in every tree, identical weights in every tree
fb <- erf(x, y, weighting = "test", ntree = 3, seed = 1, bootstrap = FALSE, keep_weights = TRUE)
stopifnot(identical(fb$tree_weights[, 1], fb$tree_weights[, 3]), !fb$oob$available, identical(colnames(predict(fb, xn, type = "prob")), lev))
cat("multiclass T (ANOVA F) tests passed\n")
