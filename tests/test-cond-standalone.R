## Stage 1: the four standalone conditional algorithms.
## References (tests/ref_conditional.rds, reference generator enrichedrf frozen
## ct_test() tables, and reference ct(), cF(), and cF2() with its typo patched, on
## clean, balanced data with the same random numbers.  reference is not needed here.
library(enrichedrf)
R <- readRDS("ref_conditional.rds")
d <- readRDS("ref_standard.rds")$data
RNGkind("Mersenne-Twister", "Inversion", "Rejection")
near <- function(a, b, tol = 1e-9) stopifnot(isTRUE(all.equal(unname(a), unname(b), tolerance = tol)))

## --- default ct_test(): quantreg, table columns ------------------------
a <- ct_test(d$x, d$y, seed = 2026)
stopifnot(a$settings$method == "quantreg", is.numeric(a$table$statistic))

## --- ct_test(method = "block") vs reference ct(): same design, same random numbers.  Balanced
##     groups; test-welch-cf-engines.R covers unbalanced groups.
y2 <- rep(c("a", "b"), each = 6)
set.seed(R$seeds[["ct"]]); a <- ct_test(t(R$x2), y2, method = "block", q_transform = "inverse")
near(a$table$p_value, R$ct_ref[, 1]); near(a$table$statistic, abs(R$ct_ref[, 2])); near(a$table$sp, R$ct_ref[, "Sp"])
near(a$curves, R$ct_ref[, grep("^Curve", colnames(R$ct_ref))])
stopifnot(identical(colnames(a$curves), paste0("q", c(0.5, 0.9, 0.95, 0.99, 0.999))), a$settings$sampler == "permutation", a$settings$engine == "rcpp_fused")

## --- cf_test(method = "block") vs reference cF2(): the curves are the same; they
##     are labelled with their true levels ; sp is root MSE (n - k) 
set.seed(R$seeds[["cf2"]]); b <- cf_test(t(R$x3), R$g3, method = "block", q_transform = "inverse")
near(b$table$statistic, R$cf2_ref[, "T"]); near(b$table$sp * sqrt(15 / 17), R$cf2_ref[, "Sp"])
near(b$curves, R$cf2_ref[, grep("^Fcut", colnames(R$cf2_ref))])
stopifnot(identical(colnames(b$curves), paste0("q", 0.5 + c(0.25, 0.5, 0.9, 0.975, 0.99, 0.999) / 2)), b$settings$engine == "rcpp_fused")

## --- cf_test(method = "quantreg") vs reference cF(): differs only through , which changes
##     the start of the scale iteration; p-values stay very close
set.seed(R$seeds[["cf"]]); cc <- cf_test(t(R$x3), R$g3, sampler = "sample.int", q_transform = "inverse")
stopifnot(max(abs(cc$table$p_value - c(R$cf_ref))) < 0.02, cor(cc$table$p_value, c(R$cf_ref), method = "spearman") > 0.999)
## ... and with reference's denominator restored it is the reference, up to rounding
ns <- asNamespace("enrichedrf"); f <- get("cf_quantreg", ns); e <- new.env(parent = ns)
e$anova_rows <- function(x, g) { a <- get("anova_rows", ns)(x, g); a$rmse <- sqrt(a$ssw / (ncol(x) - 1)); a }
environment(f) <- e
set.seed(R$seeds[["cf"]]); near(c(enrichedrf:::ctpval(f(R$x3, R$g3, sampler = "sample.int", engine = "R"))), c(R$cf_ref))

## --- consistent structure for all four algorithms ------------------------------------------
gx <- factor(rep(c("u", "v", "w"), c(6, 7, 9)))
set.seed(5); xm <- matrix(rnorm(22 * 300), 22, 300, dimnames = list(NULL, paste0("g", 1:300))); xm[gx == "w", 1:15] <- xm[gx == "w", 1:15] + 3
out <- list(ct_q = ct_test(xm[gx != "w", ], droplevels(gx[gx != "w"]), seed = 1), ct_b = ct_test(xm[gx != "w", ], droplevels(gx[gx != "w"]), seed = 1, method = "block"),
            cf_q = cf_test(xm, gx, seed = 1), cf_b = cf_test(xm, gx, seed = 1, method = "block"))
for (r in out) {
  stopifnot(inherits(r, "erf_cond_test"), all(c("feature", "class", "statistic", "sp", "p_value", "q_value", "raw_weight", "weight") %in% names(r$table)),
            identical(r$table$feature, colnames(xm)), nrow(r$curves) == 300, identical(rownames(r$curves), colnames(xm)),
            all(r$table$p_value >= 0 & r$table$p_value <= 1), all(r$table$q_value >= 0.001 & r$table$q_value <= 1), abs(sum(r$table$weight) - 1) < 1e-12,
            all(c("statistic", "method", "levels", "n", "q_transform", "offset", "seed", "rng_kind", "engine") %in% names(r$settings)))
  capture.output(print(r))
}
stopifnot(identical(out$cf_q$settings$levels, c("u", "v", "w")), identical(out$cf_q$settings$n, c(6L, 7L, 9L)),
          out$cf_q$settings$statistic == "CF", out$ct_b$settings$statistic == "CT")
## informative features rank first; reproducible; caller's RNG restored; q_transform shares p and q
set.seed(9); s0 <- .Random.seed
for (m in c("quantreg", "block")) {
  r <- cf_test(xm, gx, seed = 1, method = m); stopifnot(mean(r$table$weight[1:15]) > 3 * mean(r$table$weight[-(1:15)]))
  stopifnot(identical(r$table, cf_test(xm, gx, seed = 1, method = m)$table), identical(.Random.seed, s0))
  ri <- cf_test(xm, gx, seed = 1, method = m, q_transform = "inverse")
  stopifnot(identical(ri$table$p_value, r$table$p_value), identical(ri$table$q_value, r$table$q_value), !identical(ri$table$weight, r$table$weight))
}
## F statistic = one-way ANOVA; for two classes F = t^2 and the ANOVA p equals the t-test p
aov_f <- vapply(1:5, function(j) summary(stats::aov(xm[, j] ~ gx))[[1]][1, "F value"], 0)
near(out$cf_q$table$statistic[1:5], aov_f); near(out$cf_q$table$sp[1:5]^2, vapply(1:5, function(j) summary(stats::aov(xm[, j] ~ gx))[[1]][2, "Mean Sq"], 0))
x2c <- xm[gx != "w", ]; g2c <- droplevels(gx[gx != "w"])
t2 <- enrichedrf:::runt(t(x2c), g2c); f2 <- enrichedrf:::runf(t(x2c), g2c)
near(f2, t2, 1e-9)
stopifnot(all(cf_test(x2c, g2c, seed = 2)$settings$n == c(6, 7)))     # cf_test also accepts two classes
## the class labels do not depend on column order: permuted samples give the same F and sp
o <- sample(22); r1 <- cf_test(xm[o, ], gx[o], seed = 1, method = "block")
near(r1$table$statistic, out$cf_b$table$statistic); near(r1$table$sp, out$cf_b$table$sp)

## --- edge cases: constant and perfectly separating features ------------------------------
xe <- xm; xe[, 2] <- 5; xe[, 3] <- as.numeric(gx) * 2                  # constant; classes separated exactly
for (m in c("quantreg", "block")) {
  k <- cf_test(xe, gx, seed = 3, method = m)
  stopifnot(k$table$class[2] == "constant", k$table$p_value[2] == 1, k$table$class[3] == "perfect", k$table$p_value[3] == 0,
            is.na(k$table$statistic[2]), is.na(k$curves[3, 1]), !anyNA(k$table$p_value), !anyNA(k$table$weight),
            k$table$weight[3] == max(k$table$weight), k$table$weight[2] == min(k$table$weight))
}
xb <- xm[gx != "w", ]; xb[, 2] <- 5; xb[, 3] <- as.numeric(g2c)
k <- ct_test(xb, g2c, seed = 3, method = "block")
stopifnot(k$table$class[2] == "constant", k$table$p_value[2] == 1, k$table$class[3] == "perfect", k$table$p_value[3] == 0)
## unbalanced data with a small residual pool: block CT resamples instead of recycling 
xu <- matrix(rnorm(14 * 200), 14, 200); gu <- factor(rep(c("a", "b"), c(11, 3)))
stopifnot(!anyNA(ct_test(xu, gu, seed = 4, method = "block")$table$p_value))

## --- input errors -------------------------------------------------------------------------
err <- function(expr, pat) { e <- tryCatch({ expr; NULL }, error = function(e) conditionMessage(e))
  if (is.null(e) || !grepl(pat, e)) stop(sprintf("expected an error matching '%s', got: %s", pat, format(e))) }
err(ct_test(xm, gx), "exactly two classes")
err(cf_test(xm, factor(rep("a", 22))), "at least two classes")
err(cf_test(xm, factor(c("a", rep("b", 11), rep("c", 10)))), ">= 2 samples per class")
xn <- xm; xn[1, 1] <- NA; err(cf_test(xn, gx), "NA")
xi <- xm; xi[1, 1] <- Inf; err(cf_test(xi, gx), "infinite")
err(cf_test(xm, gx, seed = c(1, 2)), "seed must be")
err(cf_test(xm, gx, offset = 1), "offset")
err(cf_test(xm[, 1:10], gx, method = "block"), "at least 20 features")          # [C4]
err(ct_test(xm[gx != "w", 1:30], g2c, method = "block"), "at least 60 features")
err(cf_test(xe[, 2:3], gx), "no feature has positive within-class variance")
cat("standalone conditional tests passed\n")
