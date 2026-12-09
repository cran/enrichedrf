# SPDX-License-Identifier: GPL-2.0-only
## ct_test() and cf_test(): conditional-t (two classes) and conditional-F (two or more
## classes) statistics, curves, p-values, q-values and feature weights for one data set,
## without fitting a forest.  They run the computation erf(weighting = "conditional")
## performs on each tree's in-bag sample, through the same internal functions:
##   ct_test(method = "quantreg")  ct2()          (R/ct.R)
##   ct_test(method = "block")     ct_block()     (R/conditional.R)
##   cf_test(method = "quantreg")  cf_quantreg()
##   cf_test(method = "block")     cf_block()

## the quantile-regression CT with very few fitted points
ct_few_message <- function(k)
  sprintf("CT (quantreg) with only %d fitted points: the conditional quantile curves are poorly estimated and the p-values are too small. Use a larger ct_fit_points (default 5000).", k)

## common input checks; returns list(tx = features in rows, y, features)
cond_input <- function(x, y, fun, exact2) {
  if (!(is.matrix(x) || is.data.frame(x))) stop("x must be a numeric matrix or data frame (rows = samples, columns = features)")
  if (is.data.frame(x) && !all(vapply(x, is.numeric, NA))) stop("all columns of x must be numeric")
  if (!is.data.frame(x) && !is.numeric(x)) stop("x must be numeric")
  if (anyNA(x)) stop(sprintf("x contains NA; %s needs complete data", fun))
  if (any(is.infinite(as.matrix(x)))) stop("x contains infinite values")
  if (length(y) != nrow(x)) stop(sprintf("length(y) = %d but nrow(x) = %d", length(y), nrow(x)))
  if (anyNA(y)) stop("y contains NA")
  y <- droplevels(factor(y))
  if (exact2 && nlevels(y) != 2) stop(sprintf("%s needs exactly two classes; y has %d (use cf_test() for more)", fun, nlevels(y)))
  if (!exact2 && nlevels(y) < 2) stop(sprintf("%s needs at least two classes; y has %d", fun, nlevels(y)))
  if (any(table(y) < 2)) stop(sprintf("%s needs >= 2 samples per class", fun))
  if (ncol(x) < 2) stop("x needs at least 2 features")
  list(tx = toarray(t(x)), y = y, features = if (is.null(colnames(x))) paste0("f", seq_len(ncol(x))) else colnames(x))
}

## random numbers: NULL = current stream (advanced); number = L'Ecuyer-CMRG seed;
## 7 integers = an L'Ecuyer-CMRG .Random.seed.  Returns a restore function (or NULL).
cond_seed <- function(seed) {
  if (is.null(seed)) return(NULL)
  msg <- "seed must be a finite number, a 7-integer L'Ecuyer-CMRG .Random.seed vector, or NULL"
  if (!(is.numeric(seed) && all(is.finite(seed)) && (length(seed) == 1L || (length(seed) == 7L && all(seed == round(seed)))))) stop(msg)
  restore <- erf_save_rng()
  set.seed(if (length(seed) == 1L) seed else 1L, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  if (length(seed) == 7L) assign(".Random.seed", as.integer(seed), envir = globalenv())
  restore
}

check_offset <- function(offset)
  if (!is.numeric(offset) || length(offset) != 1 || !is.finite(offset) || offset >= 1) stop("offset must be a finite number < 1")

## the common output: table, curves, weight status, settings
cond_output <- function(res, features, classes, q_transform, offset, settings, class_name, fun_name) {
  ws <- weight_status(res$p, offset, q_transform)
  if (!ws$available)
    warning(sprintf("%s: normalized weights are unavailable (%s); statistics, p-values and q-values are returned, weight = NA. q_transform = \"inverse\" gives positive weights.",
                    fun_name, ws$reason), call. = FALSE)
  kept <- classes == "kept"
  ct <- res$ct
  stat <- ifelse(kept, ct[, "T"], NA_real_)
  tab <- data.frame(feature = features, class = classes, statistic = unname(stat), sp = unname(ifelse(kept, ct[, "Sp"], NA_real_)),
                    p_value = unname(ws$p), q_value = unname(ws$q), raw_weight = unname(ws$raw), weight = unname(ws$weight),
                    stringsAsFactors = FALSE)
  curves <- ct[, grep("^Curve", colnames(ct)), drop = FALSE]
  curves[!kept, ] <- NA
  dimnames(curves) <- list(features, sub("^Curve", "q", colnames(curves)))
  structure(list(table = tab, curves = curves,
                 weight_status = list(available = ws$available, status = ws$status, reason = ws$reason),
                 settings = c(list(q_transform = q_transform, offset = offset), settings)),
            class = c(class_name, "erf_cond_test"))
}

ct_test <- function(x, y, method = c("quantreg", "block"), q_transform = c("neglog", "inverse"), offset = 0.99, seed = NULL,
                    engine = c("rcpp_fused", "R", "rcpp_idx"), sampler = c("lattice", "sample.int"), ct_fit_points = 5000L) {
  q_transform <- match.arg(q_transform); engine <- match.arg(engine); sampler <- match.arg(sampler); method <- match.arg(method)
  ct_fit_points <- check_fit_points(ct_fit_points)
  d <- cond_input(x, y, "ct_test()", TRUE)
  check_offset(offset)
  restore <- cond_seed(seed); if (!is.null(restore)) on.exit(restore())
  rng <- RNGkind()
  qr <- method == "quantreg"
  r <- if (qr) ct_pvalues(d$tx, d$y, sampler = sampler, engine = engine, fit_points = ct_fit_points) else ct_block_pvalues(d$tx, d$y, engine)
  j1 <- as.numeric(d$y) == 1
  cls <- ct_gene_class(d$tx[, j1, drop = FALSE], d$tx[, !j1, drop = FALSE])
  if (qr && ct_fit_target(sum(cls == "kept"), ct_fit_points) < 20L) warning(ct_few_message(ct_fit_target(sum(cls == "kept"), ct_fit_points)), call. = FALSE)
  cond_output(r, d$features, cls, q_transform, offset,
              list(levels = levels(d$y), n = as.vector(table(d$y)), statistic = "CT", method = method, engine = engine, sampler = if (qr) sampler else "permutation",
                   ct_fit_points = if (qr) ct_fit_points else NA, points = if (qr) r$points else NULL,
                   seed = seed, rng_kind = rng, lattice_used = qr && sampler == "lattice" && rng[1] %in% c("Mersenne-Twister", "L'Ecuyer-CMRG")),
              "erf_ct", "ct_test()")
}

cf_test <- function(x, y, method = c("quantreg", "block"), q_transform = c("neglog", "inverse"), offset = 0.99, seed = NULL,
                    engine = c("rcpp_fused", "R", "rcpp_idx"), sampler = c("lattice", "sample.int")) {
  q_transform <- match.arg(q_transform); sampler <- match.arg(sampler); method <- match.arg(method); engine <- match.arg(engine)
  d <- cond_input(x, y, "cf_test()", FALSE)
  check_offset(offset)
  restore <- cond_seed(seed); if (!is.null(restore)) on.exit(restore())
  rng <- RNGkind()
  r <- cf_pvalues(d$tx, d$y, method, sampler, engine)
  cls <- f_gene_class(d$tx, d$y)
  qr <- method == "quantreg"
  cond_output(r, d$features, cls, q_transform, offset,
              list(levels = levels(d$y), n = as.vector(table(d$y)), statistic = "CF", method = method, engine = engine, sampler = if (qr) sampler else "permutation",
                   seed = seed, rng_kind = rng, lattice_used = qr && sampler == "lattice" && rng[1] %in% c("Mersenne-Twister", "L'Ecuyer-CMRG")),
              "erf_cf", "cf_test()")
}

print.erf_cond_test <- function(x, n = 10, ...) {
  s <- x$settings; tb <- x$table
  cat(sprintf("Conditional-%s test (method %s): %d features | classes %s (n = %s) | engine %s, sampler %s | q_transform %s\n",
              if (s$statistic == "CT") "t" else "F", s$method, nrow(tb), paste(s$levels, collapse = " vs "), paste(s$n, collapse = "/"),
              s$engine, s$sampler, if (s$q_transform == "inverse") sprintf("inverse (1/q - %g)", s$offset) else "neglog (-log q)"))
  cat(sprintf("  features: %s\n", paste(names(table(tb$class)), table(tb$class), sep = " ", collapse = ", ")))
  if (!is.null(s$points)) cat(sprintf("  simulated points: %d final, %d fitted (minimum budget %s)\n", as.integer(s$points[["final_points"]]),
                                      as.integer(s$points[["fit_points"]]), format(s$ct_fit_points)))
  ws <- x$weight_status
  if (isTRUE(ws$available)) {
    cat(sprintf("  top %d by weight:\n", min(n, nrow(tb))))
    print(utils::head(tb[order(-tb$weight, tb$p_value), ], n), row.names = FALSE, digits = 4)
  } else {
    cat(sprintf("  weights unavailable (%s): %s\n  top %d by p-value:\n", ws$status, ws$reason, min(n, nrow(tb))))
    print(utils::head(tb[order(tb$p_value), ], n), row.names = FALSE, digits = 4)
  }
  invisible(x)
}
