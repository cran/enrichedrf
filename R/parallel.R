# SPDX-License-Identifier: GPL-2.0-only
## PSOCK parallel execution.  Every worker loads the installed enrichedrf namespace
## (and with it the package's own compiled code -- no manual DLL handling); the
## invariant training state is sent once per erf() call; trees are computed on
## their own pre-assigned L'Ecuyer-CMRG streams, so results do not depend on the
## number of workers, the chunking or the scheduling order.

erf_cluster <- function(workers) {
  if (length(workers) != 1 || !is.finite(workers) || workers < 1 || workers != round(workers))
    stop("workers must be a positive integer")
  cl <- parallel::makePSOCKcluster(as.integer(workers))
  ok <- FALSE
  on.exit(if (!ok) parallel::stopCluster(cl))
  init_workers(cl)
  ok <- TRUE
  cl
}

## make a user-supplied (or own) cluster usable: same library paths as the master,
## package namespace loaded, single-threaded numerical libraries
init_workers <- function(cl) {
  lp <- .libPaths()
  fun <- function(lp) {
    .libPaths(lp)
    Sys.setenv(OMP_NUM_THREADS = "1", OMP_THREAD_LIMIT = "1", OPENBLAS_NUM_THREADS = "1", MKL_NUM_THREADS = "1")
    ok <- suppressPackageStartupMessages(requireNamespace("enrichedrf", quietly = TRUE))
    if (ok) get("worker_setup", envir = asNamespace("enrichedrf"))()
    list(ok = ok, pid = Sys.getpid())
  }
  environment(fun) <- globalenv()                    # do not serialize this frame (it holds the cluster)
  res <- parallel::clusterCall(cl, fun, lp)
  bad <- !vapply(res, function(z) isTRUE(z$ok), NA)
  if (any(bad)) stop(sprintf("package enrichedrf could not be loaded on %d worker(s); install it in a library visible to the workers", sum(bad)))
  invisible(vapply(res, function(z) as.integer(z$pid), 0L))
}

worker_setup <- function() {
  options(enrichedrf.worker = TRUE)
  invisible(NULL)
}

set_worker_state <- function(st) {
  .erf_env$worker_state <- st
  invisible(NULL)
}

erf_task <- function(task) {
  st <- .erf_env$worker_state
  if (is.null(st)) stop("enrichedrf worker has no training state")
  lapply(seq_along(task$t), function(k) { r <- erf_tree(task$seeds[[k]], st); r$t <- task$t[k]; r })
}
