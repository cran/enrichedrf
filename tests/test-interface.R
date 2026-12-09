## The public interface gives the frozen numerical results (tests/ref_interface.rds).
library(enrichedrf)
R <- readRDS("ref_interface.rds"); d2 <- R$data$d2; d3 <- R$data$d3; new <- R$data$new; new3 <- R$data$new3
cols <- c("feature", "class", "statistic", "sp", "p_value", "q_value", "raw_weight", "weight")
tab <- function(r) r$table[, cols]
source("ref_compare.R")
same <- function(a, b, nm) ref_same(a, b, nm)
fit <- function(d, xn, ...) { f <- suppressWarnings(erf(d$x, d$y, ntree = 12, seed = 11, keep_weights = TRUE, ...))
  list(prob = f$oob$prob, cls = as.character(f$oob$class), noob = f$oob$noob, w = f$tree_weights, new = predict(f, xn, type = "prob"), statistic = f$statistic) }
for (tr in c("neglog", "inverse")) {
  key <- function(s) paste0(s, "_", tr)
  same(tab(ct_test(d2$x, d2$y, seed = 3, q_transform = tr)), R[[key("ct_quantreg")]], key("ct_quantreg"))
  same(tab(ct_test(d2$x, d2$y, seed = 3, q_transform = tr, method = "block")), R[[key("ct_block")]], key("ct_block"))
  same(tab(cf_test(d3$x, d3$y, seed = 3, q_transform = tr)), R[[key("cf_quantreg")]], key("cf_quantreg"))
  same(tab(cf_test(d3$x, d3$y, seed = 3, q_transform = tr, method = "block")), R[[key("cf_block")]], key("cf_block"))
  same(fit(d2, new, weighting = "test", q_transform = tr), R[[key("erf_t")]], key("erf_t"))
  same(fit(d3, new3, weighting = "test", q_transform = tr), R[[key("erf_f")]], key("erf_f"))
  same(fit(d2, new, weighting = "conditional", q_transform = tr), R[[key("erf_ct")]], key("erf_ct"))
  same(fit(d2, new, weighting = "conditional", q_transform = tr, method = "block"), R[[key("erf_ctb")]], key("erf_ctb"))
  same(fit(d3, new3, weighting = "conditional", q_transform = tr), R[[key("erf_cf")]], key("erf_cf"))
  same(fit(d3, new3, weighting = "conditional", q_transform = tr, method = "block"), R[[key("erf_cfb")]], key("erf_cfb"))
}
same(fit(d3, new3), R$erf_equal, "erf_equal")
same(fit(d2, new, weighting = "test", q_transform = "inverse", offset = 0.5, mtry = 20), R$erf_inverse_offset, "offset and mtry")
same(tab(ct_test(d2$x, d2$y, seed = 3, ct_fit_points = 1L)), R$ct_small_budget, "ct_fit_points = 1L")
same(tab(ct_test(d2$x, d2$y, seed = 3, method = "block", engine = "R")), R$ct_block_R, "block, engine R")

## names recorded in the model
f <- suppressWarnings(erf(d2$x, d2$y, weighting = "conditional", ntree = 2, seed = 1, offset = 0.9, mtry = 5))
stopifnot(identical(f$weighting, "conditional"), identical(f$statistic, "CT"), f$offset == 0.9, f$mtry == 5L,
          identical(f$conditional$engine, "rcpp_fused"), identical(f$conditional$method, "quantreg"), identical(f$conditional$fit_points, 5000L),
          all(c("final_points", "fit_points") %in% colnames(f$conditional$points)), is.null(f$ct), is.null(f$CONS), is.null(f$nv))
stopifnot(identical(names(formals(ct_test))[1:7], c("x", "y", "method", "q_transform", "offset", "seed", "engine")),
          all(c("offset", "mtry", "engine", "sampler", "method") %in% names(formals(erf))), !any(c("CONS", "nv", "ct_engine", "ct_sampler", "cond_method") %in% names(formals(erf))))
e <- tryCatch(erf(d2$x, d2$y, weighting = "T"), error = function(e) conditionMessage(e)); stopifnot(grepl("should be one of", e))
e <- tryCatch(ct_test(d2$x, d2$y, ct_fit_points = "many"), error = function(e) conditionMessage(e)); stopifnot(grepl("whole number", e))
b <- ct_test(d2$x, d2$y, seed = 3, method = "block", engine = "rcpp_idx")
stopifnot(identical(b$settings$engine, "rcpp_idx"), identical(b$settings$sampler, "permutation"))

## ---- OOB access without a stored forest ---------------------------------------------------
kf <- suppressWarnings(erf(d2$x, d2$y, ntree = 12, seed = 11, keep_forest = FALSE)); ka <- suppressWarnings(erf(d2$x, d2$y, ntree = 12, seed = 11))
stopifnot(is.null(kf$forest), identical(predict(kf), predict(ka)), identical(predict(kf, type = "prob"), predict(ka, type = "prob")), identical(predict(kf, type = "prob"), kf$oob$prob))
e <- tryCatch(predict(kf, new), error = function(e) conditionMessage(e)); stopifnot(grepl("keep_forest", e))
nb <- suppressWarnings(erf(d2$x, d2$y, ntree = 2, seed = 1, keep_forest = FALSE, bootstrap = FALSE))
e <- tryCatch(predict(nb), error = function(e) conditionMessage(e)); stopifnot(grepl("no OOB", e))
cat("interface tests passed\n")
