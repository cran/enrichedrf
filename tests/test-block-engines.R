## Block conditional-t engines: "R", "rcpp_idx" and "rcpp_fused" agree bit for bit under the
## same random stream, at the level of intermediate statistics, curves, p-values and weights.
library(enrichedrf)
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
rsp <- enrichedrf:::rsp; welch_t <- enrichedrf:::welch_t
C_sim <- enrichedrf:::C_ct_block_sim; C_idx <- enrichedrf:::C_ct_stats_idx

## ---- one simulation step: the R definition and both compiled routines ---------------------
r_step <- function(u, s, n1, n2, nb, final) {
  L <- length(u); nr <- length(s); dd <- c(nr, n1); dy <- c(nr, n2)
  blk <- function(d) { N <- prod(d); if (L >= N) array(sample(u), d) else array(u[sample.int(L, N, replace = TRUE)], d) }
  a1 <- a2 <- vector("list", nb)
  for (i in seq_len(nb)) { a1[[i]] <- blk(dd) * s; a2[[i]] <- blk(dy) * s }
  x1 <- do.call(rbind, a1); x2 <- do.call(rbind, a2)
  if (final) list(t = welch_t(x1, x2), sp = rsp(x1, x2)) else rsp(x1, x2)
}
idx_step <- function(u, s, n1, n2, nb, final) {
  L <- length(u); nr <- length(s)
  bi <- function(d) { N <- prod(d); array(if (L >= N) sample.int(L)[seq_len(N)] else sample.int(L, N, replace = TRUE), d) }
  i1 <- i2 <- vector("list", nb)
  for (i in seq_len(nb)) { i1[[i]] <- bi(c(nr, n1)); i2[[i]] <- bi(c(nr, n2)) }
  .Call(C_idx, u, as.integer(do.call(rbind, i1)), as.integer(do.call(rbind, i2)), nr * as.integer(nb), as.integer(n1), as.integer(n2), rep(s, nb), as.integer(final))
}
fused_step <- function(u, s, n1, n2, nb, final) .Call(C_sim, u, length(s), as.integer(n1), as.integer(n2), s, as.integer(nb), as.integer(final))
## Exact comparison of an engine's result with the R reference, one component at a time, so that a
## failure names the case and what differs: RNG state, structure (types, names, attributes) or values.
## All are compared exactly.  Row sums in the R engine are sequential double sums (rsum(), R/stats.R),
## the order of the compiled engines, so the engines agree bit for bit whatever BLAS R uses.
step_diff <- function(a, b) {
  if (!identical(a$rng, b$rng)) return("final RNG state differs")
  shape <- function(v) if (is.list(v)) list(attributes(v), lapply(v, function(z) list(typeof(z), length(z), attributes(z)))) else list(typeof(v), length(v), attributes(v))
  if (!identical(shape(a$v), shape(b$v))) return("structure (type, length, names or attributes) differs")
  va <- if (is.list(a$v)) a$v else list(sp = a$v); vb <- if (is.list(b$v)) b$v else list(sp = b$v)
  out <- character()
  for (k in names(va)) if (!identical(va[[k]], vb[[k]])) {
    d <- abs(va[[k]] - vb[[k]])
    out <- c(out, sprintf("values of %s: %d of %d differ, max abs %.3g, max rel %.3g", k, sum(!(d == 0) | xor(is.na(va[[k]]), is.na(vb[[k]])), na.rm = TRUE),
                          length(d), max(d, na.rm = TRUE), max(d / pmax(abs(va[[k]]), abs(vb[[k]])), na.rm = TRUE)))
  }
  if (length(out)) paste(out, collapse = "; ") else NULL
}
step_cases <- function(cases) {
  fails <- character()
  for (cs in cases) for (nb in c(10L, 3L)) for (final in c(FALSE, TRUE)) {
    L <- length(cs[[1]]); nr <- cs[[2]]; n1 <- cs[[3]]; n2 <- cs[[4]]
    run <- function(f) { set.seed(5); v <- f(cs[[1]], cs[[5]][seq_len(nr)], n1, n2, nb, final); list(v = v, rng = .Random.seed) }
    a <- run(r_step); b <- run(idx_step); c <- run(fused_step)
    lab <- sprintf("L = %d, nr = %d, n1 = %d (%s), n2 = %d (%s), nb = %d, final = %s", L, nr,
                   n1, if (L >= nr * n1) "without replacement" else "with replacement", n2, if (L >= nr * n2) "without replacement" else "with replacement", nb, final)
    for (e in c("rcpp_idx", "rcpp_fused")) {             # each engine checked on its own
      d <- step_diff(a, if (e == "rcpp_idx") b else c)
      if (!is.null(d)) fails <- c(fails, sprintf("R vs %s [%s]: %s", e, lab, d))
    }
  }
  if (length(fails)) stop("block engines differ:\n  ", paste(fails, collapse = "\n  "), call. = FALSE)
}
set.seed(1); u <- rnorm(3000); s <- rexp(40)
small <- u[1:200]                                    # pool smaller than a block (40 x 9 = 360): resampled
step_cases(list(list(u, 40, 9, 12, s), list(u, 40, 5, 20, s), list(small, 40, 9, 12, s), list(u[1:400], 40, 9, 12, s)))
## the R reference and rcpp_idx draw the same indices (sample(u) uses sample.int(length(u))), and the RNG ends in the same state
for (cs in list(c(3000, 360), c(200, 360), c(400, 480))) {
  set.seed(5); ir <- if (cs[1] >= cs[2]) match(sample(u[seq_len(cs[1])])[seq_len(cs[2])], u) else match(u[sample.int(cs[1], cs[2], replace = TRUE)], u); sr <- .Random.seed
  set.seed(5); ii <- if (cs[1] >= cs[2]) sample.int(cs[1])[seq_len(cs[2])] else sample.int(cs[1], cs[2], replace = TRUE)
  stopifnot(identical(ir, ii), identical(sr, .Random.seed))
}
## sampling of all three engines, independently of the arithmetic: a pool of small integers, power-of-two
## scales and group sizes 8 and 16 make every sum exact, so identical results mean identical draws,
## for permutation (pool >= block) and resampling (pool < block) of each group
set.seed(2); ui <- as.numeric(sample(0:15, 3000, replace = TRUE)); si <- 2^sample(-2:2, 40, replace = TRUE)
step_cases(list(list(ui, 40, 8, 16, si), list(ui[1:300], 40, 8, 16, si), list(ui[1:400], 40, 8, 16, si)))
## the agreement does not depend on how %*% sums: R's internal long-double matrix product instead of the BLAS
op <- options(matprod = "internal")
step_cases(list(list(u, 40, 9, 12, s), list(small, 40, 9, 12, s)))
options(op)

## ---- ct_test(method = "block"): tables, curves and RNG state ------------------------------
mk <- function(n1, n2, p, s) { set.seed(s); x <- matrix(rnorm((n1 + n2) * p), n1 + n2, p, dimnames = list(NULL, paste0("g", 1:p))); x[seq_len(n2) + n1, 1:12] <- x[seq_len(n2) + n1, 1:12] + 2
  list(x = x, y = rep(c("a", "b"), c(n1, n2))) }
for (d in list(mk(8, 8, 100, 1), mk(5, 12, 120, 2), mk(20, 13, 400, 3))) for (tr in c("neglog", "inverse")) {
  run <- function(e) { set.seed(9); r <- ct_test(d$x, d$y, method = "block", q_transform = tr, engine = e); list(table = r$table, curves = r$curves, status = r$weight_status, rng = .Random.seed) }
  a <- run("R"); b <- run("rcpp_idx"); c <- run("rcpp_fused")
  stopifnot(identical(a, b), identical(a, c))
}
op <- options(matprod = "internal")                  # also with a %*% that sums differently from the BLAS
d <- mk(8, 8, 100, 1)
tabs <- lapply(c("R", "rcpp_idx", "rcpp_fused"), function(e) ct_test(d$x, d$y, method = "block", seed = 4, engine = e)$table)
stopifnot(identical(tabs[[1]], tabs[[2]]), identical(tabs[[1]], tabs[[3]]))
options(op)
for (e in c("R", "rcpp_idx", "rcpp_fused")) stopifnot(identical(ct_test(mk(8, 8, 100, 1)$x, mk(8, 8, 100, 1)$y, method = "block", seed = 1, engine = e)$settings$engine, e))
## non-default sampler has no effect on the block method
dd <- mk(8, 8, 100, 1)
stopifnot(identical(ct_test(dd$x, dd$y, method = "block", seed = 2)$table, ct_test(dd$x, dd$y, method = "block", seed = 2, sampler = "sample.int")$table))

## ---- erf(): weights, OOB and predictions; serial = parallel ---------------------------------
d <- mk(14, 16, 150, 4)
fits <- lapply(c("R", "rcpp_idx", "rcpp_fused"), function(e) suppressWarnings(erf(d$x, d$y, weighting = "conditional", method = "block", engine = e, ntree = 10, seed = 3, keep_weights = TRUE)))
for (f in fits[-1]) stopifnot(identical(f$tree_weights, fits[[1]]$tree_weights), identical(f$oob$prob, fits[[1]]$oob$prob), identical(predict(f, d$x[1:3, ], type = "prob"), predict(fits[[1]], d$x[1:3, ], type = "prob")))
stopifnot(identical(vapply(fits, function(f) f$conditional$engine, ""), c("R", "rcpp_idx", "rcpp_fused")), identical(fits[[1]]$conditional$sampler, "permutation"))
par <- suppressWarnings(erf(d$x, d$y, weighting = "conditional", method = "block", ntree = 10, seed = 3, keep_weights = TRUE, workers = 2))
stopifnot(identical(par$tree_weights, fits[[3]]$tree_weights), identical(par$oob$prob, fits[[3]]$oob$prob))
cat("block engine tests passed\n")
