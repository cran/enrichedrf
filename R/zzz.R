# SPDX-License-Identifier: GPL-2.0-only
## Package-level, per-process state.  Created when the namespace is loaded in a
## process (master or PSOCK worker) and never copied between processes:
##   lattice_guard : one-time check that unif_rand() output lies on the expected
##                   grid (lattice sampler, see R/stats.R)
##   worker_state  : invariant training state sent once to a worker per erf() call
##   pred_rpart    : rpart's internal tree-traversal routine (see below)
## and, in the compiled code, the accumulator of the within-class sums of squares
## (set below from capabilities("long.double"), see src/ct_core.cpp).
.erf_env <- new.env(parent = emptyenv())

.onLoad <- function(libname, pkgname) {
  .erf_env$lattice_guard <- new.env(parent = emptyenv())
  .erf_env$worker_state <- NULL
  ## rpart does not export its row-routing routine.  The algorithm routes
  ## every node row (including out-of-bag and new rows) with it, exactly as
  ## predict.rpart() does internally; it is looked up once here.
  .erf_env$pred_rpart <- utils::getFromNamespace("pred.rpart", "rpart")
  ## anova_rows() sums the within-class squares with rowSums(), which accumulates in
  ## long double only if R was built with it (not under --disable-long-double); the
  ## compiled CF statistics use the same accumulator so the engines stay identical.
  .Call(C_set_rowsums_long_double, isTRUE(capabilities("long.double")))
  invisible(NULL)
}
