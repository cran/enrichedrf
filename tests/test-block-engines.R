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
set.seed(1); u <- rnorm(3000); s <- rexp(40)
small <- u[1:200]                                    # pool smaller than a block (40 x 9 = 360): resampled
cases <- list(list(u, 40, 9, 12), list(u, 40, 5, 20), list(small, 40, 9, 12), list(u[1:400], 40, 9, 12))
for (cs in cases) for (nb in c(10L, 3L)) for (final in c(FALSE, TRUE)) {
  run <- function(f) { set.seed(5); v <- f(cs[[1]], s[seq_len(cs[[2]])], cs[[3]], cs[[4]], nb, final); list(v = v, rng = .Random.seed) }
  a <- run(r_step); b <- run(idx_step); c <- run(fused_step)
  stopifnot(identical(a, b), identical(a, c))
}

## ---- ct_test(method = "block"): tables, curves and RNG state ------------------------------
mk <- function(n1, n2, p, s) { set.seed(s); x <- matrix(rnorm((n1 + n2) * p), n1 + n2, p, dimnames = list(NULL, paste0("g", 1:p))); x[seq_len(n2) + n1, 1:12] <- x[seq_len(n2) + n1, 1:12] + 2
  list(x = x, y = rep(c("a", "b"), c(n1, n2))) }
for (d in list(mk(8, 8, 100, 1), mk(5, 12, 120, 2), mk(20, 13, 400, 3))) for (tr in c("neglog", "inverse")) {
  run <- function(e) { set.seed(9); r <- ct_test(d$x, d$y, method = "block", q_transform = tr, engine = e); list(table = r$table, curves = r$curves, status = r$weight_status, rng = .Random.seed) }
  a <- run("R"); b <- run("rcpp_idx"); c <- run("rcpp_fused")
  stopifnot(identical(a, b), identical(a, c))
}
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
