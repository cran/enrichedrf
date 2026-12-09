# SPDX-License-Identifier: GPL-2.0-only
## erf(): training interface.  weighting = "test" and "conditional" dispatch on the
## number of classes (two: pooled t / conditional t; three or more: one-way ANOVA F /
## conditional F); the statistic and estimator used are recorded in the model.

erf <- function(x, y, weighting = c("equal", "test", "conditional"), q_transform = c("neglog", "inverse"), offset = 0.99,
                feature_weights = NULL, ntree = 100L, mtry = NULL, seed = 1L,
                engine = c("rcpp_fused", "R", "rcpp_idx"), sampler = c("lattice", "sample.int"),
                method = c("quantreg", "block"), ct_fit_points = 5000L,
                minsplit = 10L, minbucket = 4L, min_inbag = NULL, node_min = NULL, child_count = c("rows", "labelled"),
                minority_stop = 3L, max_levels = 12L, bootstrap = TRUE, max_boot_attempts = 100000L,
                workers = 0L, cl = NULL, chunk_size = NULL, keep_forest = TRUE, keep_weights = FALSE) {
  cl_call <- match.call()
  T0 <- proc.time()[["elapsed"]]
  weighting <- match.arg(weighting); q_transform <- match.arg(q_transform)
  engine <- match.arg(engine); sampler <- match.arg(sampler); method <- match.arg(method)
  ct_fit_points <- check_fit_points(ct_fit_points)
  child_count <- match.arg(child_count)
  if (!is.logical(keep_weights) || length(keep_weights) != 1 || is.na(keep_weights)) stop("keep_weights must be TRUE or FALSE")
  pr <- erf_prepare(x, y, weighting, feature_weights, ntree, mtry, offset, engine, sampler, minsplit, minbucket, min_inbag, node_min,
                    child_count, minority_stop, max_levels, bootstrap, max_boot_attempts, keep_forest, q_transform, keep_weights, method, ct_fit_points)
  st <- pr$st; n <- st$n; y <- st$y; ntree <- pr$ntree
  seeds <- erf_tree_seeds(seed, ntree)
  timing <- c(prepare = proc.time()[["elapsed"]] - T0, setup = 0, transfer = 0, compute = 0, aggregate = 0, total = 0)
  if (isTRUE(getOption("enrichedrf.worker"))) { workers <- 0L; cl <- NULL }       # no nested parallelism
  own <- FALSE
  if (is.null(cl) && workers >= 1) {
    t1 <- proc.time()[["elapsed"]]; cl <- erf_cluster(workers); own <- TRUE
    timing["setup"] <- proc.time()[["elapsed"]] - t1
    on.exit(parallel::stopCluster(cl), add = TRUE)
  }
  if (is.null(cl)) {
    restore <- erf_save_rng(); on.exit(restore(), add = TRUE)
    t1 <- proc.time()[["elapsed"]]
    trees <- lapply(seq_len(ntree), function(t) { r <- erf_tree(seeds[[t]], st); r$t <- t; r })
    timing["compute"] <- proc.time()[["elapsed"]] - t1
    used <- 0L
  } else {
    if (!own) init_workers(cl)
    used <- length(cl)
    t1 <- proc.time()[["elapsed"]]; parallel::clusterCall(cl, set_worker_state, st); timing["transfer"] <- proc.time()[["elapsed"]] - t1
    on.exit(try(parallel::clusterCall(cl, set_worker_state, NULL), silent = TRUE), add = TRUE, after = FALSE)
    cs <- if (is.null(chunk_size)) max(1L, ceiling(ntree / (4L * used))) else as.integer(chunk_size)
    grp <- split(seq_len(ntree), ceiling(seq_len(ntree) / cs))
    tasks <- lapply(grp, function(ix) list(t = ix, seeds = seeds[ix]))
    t1 <- proc.time()[["elapsed"]]
    out <- parallel::clusterApplyLB(cl, tasks, erf_task)
    timing["compute"] <- proc.time()[["elapsed"]] - t1
    trees <- unlist(out, recursive = FALSE)
  }
  stopifnot(identical(vapply(trees, `[[`, 0L, "t"), seq_len(ntree)))

  ## ---- OOB aggregation in tree-index order ----
  t1 <- proc.time()[["elapsed"]]
  nl <- nlevels(y)
  res <- matrix(0, n, nl)
  nid0 <- numeric(n)
  for (t in seq_len(ntree)) {
    r <- trees[[t]]
    res[r$nid, ] <- res[r$nid, ] + r$score
    nid0[r$nid] <- nid0[r$nid] + 1
  }
  res <- res / nid0
  dimnames(res) <- list(pr$sample_names, levels(y))
  never <- nid0 == 0
  lab <- levels(y)[max.col(replace(res, never, 0), ties.method = "first")]
  lab[never] <- NA
  err <- if (any(!never)) mean(lab != as.character(y), na.rm = TRUE) else NA_real_
  timing["aggregate"] <- proc.time()[["elapsed"]] - t1
  timing["total"] <- proc.time()[["elapsed"]] - T0

  ## ---- diagnostics ----
  nosplit <- vapply(trees, function(r) isTRUE(r$nosplit_root), NA)
  no_oob_tree <- vapply(trees, function(r) length(r$nid) == 0L, NA)
  diag <- list(nosplit_root_trees = sum(nosplit), trees_without_oob = sum(no_oob_tree), never_oob = which(never),
               oob_available = bootstrap, tree_seconds = vapply(trees, `[[`, 0, "sec"), tree_pid = vapply(trees, `[[`, 0L, "pid"))
  if (diag$nosplit_root_trees > 0)
    warning(sprintf("%d of %d trees could not split at the root; they predict their in-bag class proportions. With very small samples, tree and sampling controls (minsplit, minbucket, node_min, min_inbag, bootstrap) must be set explicitly -- see ?erf.",
                    diag$nosplit_root_trees, ntree), call. = FALSE)
  if (bootstrap && length(diag$never_oob))
    warning(sprintf("%d of %d training samples were never out-of-bag (OOB prediction NA, excluded from the OOB error); increase ntree for full OOB coverage.",
                    length(diag$never_oob), n), call. = FALSE)
  oob <- if (bootstrap) list(available = TRUE, prob = res, class = factor(lab, levels = levels(y)), noob = nid0, error = err,
                             confusion = table(predicted = factor(lab, levels = levels(y)), true = y, useNA = "ifany"))
         else list(available = FALSE, reason = "bootstrap = FALSE: every tree uses all training samples, so there are no out-of-bag samples")
  structure(list(
    call = cl_call, levels = levels(y), n = n, p = st$dat$p, sample_names = pr$sample_names,
    feature_names = pr$feature_names, internal_names = pr$internal_names, weighting = pr$weighting_used, ntree = ntree,
    statistic = st$statistic,
    mtry = st$mtry, offset = st$offset, q_transform = if (pr$weighting_used %in% c("test", "conditional")) q_transform else NA_character_, seed = seed,
    control = c(st$ctl, list(min_inbag = st$min_inbag, bootstrap = bootstrap, max_boot_attempts = st$max_boot_attempts)),
    conditional = c(cond_record(st$statistic, method, engine, sampler),
           if (st$statistic == "CT" && method == "quantreg")
             list(fit_points = ct_fit_points, points = do.call(rbind, lapply(trees, `[[`, "points")))
           else list(fit_points = NA, points = NULL)),
    oob = oob,
    forest = if (keep_forest) list(trees = lapply(trees, function(r) r$tree)) else NULL,
    tree_weights = if (keep_weights && st$weighted)
                     structure(do.call(cbind, lapply(trees, `[[`, "weights")),
                               dimnames = list(if (is.null(pr$feature_names)) pr$internal_names else pr$feature_names, paste0("tree", seq_len(ntree))))
                   else NULL,
    diagnostics = diag, timing = timing, workers_used = used,
    versions = list(enrichedrf = as.character(utils::packageVersion("enrichedrf")), R = R.version.string,
                    rpart = as.character(utils::packageVersion("rpart")),
                    quantreg = as.character(utils::packageVersion("quantreg")))), class = "erf")
}

## ---- argument checks and invariant state ------------------------------------------
erf_prepare <- function(x, y, weighting, weights, ntree, mtry, offset, engine, sampler, minsplit, minbucket, min_inbag, node_min,
                        child_count, minority_stop, max_levels, bootstrap, max_boot_attempts, keep_forest,
                        q_transform = "inverse", keep_weights = FALSE, method = "quantreg", ct_fit_points = 5000L) {
  if (!(is.matrix(x) || is.data.frame(x))) stop("x must be a numeric matrix or data frame (rows = samples, columns = features)")
  if (is.data.frame(x)) {
    if (!all(vapply(x, is.numeric, NA))) stop("all columns of x must be numeric (enrichedrf supports numeric features only)")
  } else if (!is.numeric(x)) stop("x must be numeric")
  n <- nrow(x); p <- ncol(x)
  if (n < 2 || p < 1) stop("x must have at least 2 rows and 1 column")
  if (any(is.infinite(as.matrix(x)))) stop("x contains infinite values")
  if (length(y) != n) stop(sprintf("length(y) = %d but nrow(x) = %d", length(y), n))
  if (anyNA(y)) stop("y contains NA; remove unlabelled training samples")
  y <- droplevels(factor(y))
  if (nlevels(y) < 2) stop("y must contain at least two classes")
  chk_int <- function(v, nm, lo) if (length(v) != 1 || !is.finite(v) || v != round(v) || v < lo) stop(sprintf("%s must be an integer >= %d", nm, lo))
  chk_int(ntree, "ntree", 1); ntree <- as.integer(ntree)
  if (is.null(mtry)) mtry <- ceiling(sqrt(p))
  if (length(mtry) != 1 || !is.finite(mtry) || mtry < 1 || mtry > p || mtry != round(mtry)) stop("mtry must be an integer in 1..ncol(x)")
  if (!is.numeric(offset) || length(offset) != 1 || !is.finite(offset) || offset >= 1)
    stop("offset must be a finite number < 1 (with q_transform = 'inverse' the weights are 1/q - offset >= 1 - offset)")
  chk_int(minsplit, "minsplit", 1); chk_int(minbucket, "minbucket", 1); chk_int(minority_stop, "minority_stop", 0)
  chk_int(max_levels, "max_levels", 1); chk_int(max_boot_attempts, "max_boot_attempts", 1)
  if (!is.logical(bootstrap) || length(bootstrap) != 1 || is.na(bootstrap)) stop("bootstrap must be TRUE or FALSE")
  minn <- n / 2 + 2
  if (is.null(node_min)) node_min <- floor(minn) + 1      # a node needs more than n/2 + 2 labelled samples
  chk_int(node_min, "node_min", 1)
  if (bootstrap) {
    if (is.null(min_inbag)) min_inbag <- floor(minn) + 1  # more than n/2 + 2 distinct in-bag samples
    chk_int(min_inbag, "min_inbag", 1)
    if (min_inbag > n)
      stop(sprintf("the bootstrap needs >= %d distinct in-bag samples%s, but n = %d. For very small samples set min_inbag (and node_min, minsplit, minbucket) explicitly, or use bootstrap = FALSE -- see ?erf.",
                   min_inbag, if (missing_default(min_inbag, minn)) " (default: more than n/2 + 2)" else "", n))
    ps <- boot_success_prob(n, min_inbag)
    if (ps < 1e-6) stop(sprintf("a bootstrap draw of n = %d has >= %d distinct samples with probability %.2g only; choose a smaller min_inbag or bootstrap = FALSE", n, min_inbag, ps))
  } else min_inbag <- NA_integer_
  ## weights
  custom <- !is.null(weights)
  if (custom) {
    if (!is.numeric(weights)) stop("feature_weights must be numeric")
    if (NROW(weights) != p) stop("feature_weights must have length ncol(x) (or nrow = ncol(x) for a matrix)")
    if (any(!is.finite(weights))) stop("feature_weights must be finite (no NA/NaN/Inf)")
    if (any(weights < 0)) stop("feature_weights must be non-negative")
    npos <- if (is.matrix(weights)) colSums(weights > 0) else sum(weights > 0)
    if (any(npos < mtry)) stop(sprintf("feature_weights need at least mtry = %d positive entries (have %s)", mtry, paste(npos, collapse = ",")))
    www <- weights; weighting_used <- "custom"
  } else if (weighting == "equal") { www <- rep(1, p) / p; weighting_used <- "equal"
  } else {
    www <- weighting; weighting_used <- weighting
    if (any(table(y) < 2)) stop(sprintf("weighting = '%s' needs >= 2 training samples per class", weighting))
    if (anyNA(x)) stop(sprintf("weighting = '%s' needs complete training x (no NA); impute first or use weighting = 'equal'", weighting))
    if (nlevels(y) > 2 && bootstrap) {                    # every class needs >= 2 distinct in-bag samples in every tree
      pc <- class_boot_prob(n, as.vector(table(y)))
      if (pc < 10 / max_boot_attempts)
        stop(sprintf("a bootstrap draw has >= 2 distinct samples in all %d classes with probability about %.2g only (smallest class: %d samples); use larger classes, a larger max_boot_attempts or bootstrap = FALSE",
                     nlevels(y), pc, min(table(y))))
    }
  }
  weighted <- is.character(www)
  if (weighted && www == "conditional" && nlevels(y) == 2 && method == "quantreg" && ct_fit_target(p, ct_fit_points) < 20L)
    warning(ct_few_message(ct_fit_target(p, ct_fit_points)), call. = FALSE)
  tx <- toarray(t(x))
  sample_names <- rownames(x)
  feature_names <- colnames(x)
  ## internal column names f1..fp: syntactic and never equal to the response name
  ## used in rpart's formula
  xm <- as.matrix(x); storage.mode(xm) <- "double"
  internal_names <- paste0("f", seq_len(p))
  dimnames(xm) <- list(NULL, internal_names)
  ## columns with <= 2 distinct values first (stable); all training rows count
  catpred <- apply(xm, 2, function(z) length(unique(z)) <= 2)
  ord <- sort.list(catpred, decreasing = TRUE)
  dat <- list(m = xm[, ord, drop = FALSE], n = n, p = p)
  ymat <- y; dim(ymat) <- c(length(ymat), 1)
  ctl <- list(minsplit = as.integer(minsplit), minbucket = as.integer(minbucket), node_min = as.integer(node_min), child_count = child_count,
              minority_stop = as.integer(minority_stop), max_levels = as.integer(max_levels))
  st <- list(n = n, mtry = as.integer(mtry), offset = offset, ord = ord, dat = dat, tx = tx, y = y, ymat = ymat, weighted = weighted,
             www = if (weighted) www else NULL,
             ww_fixed = if (weighted) NULL else (if (is.matrix(www)) www[ord, , drop = FALSE] else www[ord]),
             sampler = sampler, engine = engine, ctl = ctl, bootstrap = bootstrap, min_inbag = as.integer(min_inbag),
             max_boot_attempts = as.integer(max_boot_attempts), keep_forest = keep_forest,
             q_transform = q_transform, keep_weights = keep_weights, nclass = nlevels(y), method = method, ct_fit_points = ct_fit_points,
             statistic = if (weighted) switch(weighting_used, test = if (nlevels(y) == 2) "t" else "F", conditional = if (nlevels(y) == 2) "CT" else "CF") else "none")
  list(st = st, ntree = ntree, sample_names = sample_names, feature_names = feature_names, internal_names = internal_names,
       weighting_used = weighting_used)
}
missing_default <- function(min_inbag, minn) identical(as.numeric(min_inbag), floor(minn) + 1)

## what was actually used for conditional weights: statistic, estimator, engine, sampler
cond_record <- function(statistic, method, engine, sampler) {
  cond <- statistic %in% c("CT", "CF")
  list(statistic = if (cond) statistic else NA_character_, method = if (cond) method else NA_character_,
       engine = if (!cond) NA_character_ else engine,
       sampler = if (!cond) NA_character_ else if (method == "block") "permutation" else sampler)
}

## the per-tree p-value function: t (two classes) or one-way ANOVA F (three or more)
## for weighting = "test"; conditional t or conditional F for weighting = "conditional"
stat_fun <- function(st) {
  switch(st$statistic,
         t = runt,
         F = runf,
         CT = if (st$method == "block") function(x, gr) ct_block_pvalues(x, gr, st$engine)$p
              else function(x, gr) runct(x, gr, sampler = st$sampler, engine = st$engine, fit_points = st$ct_fit_points),
         CF = function(x, gr) cf_pvalues(x, gr, st$method, st$sampler, st$engine)$p)
}

## approximate P(every class has >= 2 distinct samples in one bootstrap draw of n)
## (per-class probabilities multiplied, ignoring the weak dependence between classes)
class_boot_prob <- function(n, nk) {
  p0 <- ((n - nk) / n)^n
  p1 <- nk * (((n - nk + 1) / n)^n - p0)
  prod(pmax(1 - p0 - p1, 0))
}

## exact P(a bootstrap draw of n samples contains >= m distinct samples)
boot_success_prob <- function(n, m) {
  p <- c(1, rep(0, n))
  for (b in seq_len(n)) {
    q <- numeric(n + 1)
    for (k in 0:(n - 1)) { q[k + 1] <- q[k + 1] + p[k + 1] * k / n; q[k + 2] <- q[k + 2] + p[k + 1] * (n - k) / n }
    q[n + 1] <- q[n + 1] + p[n + 1]; p <- q
  }
  sum(p[(0:n) >= m])
}

## ---- one tree on its own stream ------------------------------------------------------
erf_tree <- function(seed, st) {
  assign(".Random.seed", seed, envir = globalenv())
  t0 <- proc.time()[["elapsed"]]
  n <- st$n
  if (!st$bootstrap) id <- seq_len(n) else {
    id <- integer(0); att <- 0L
    while (length(id) < st$min_inbag || (st$weighted && any(tabulate(as.integer(st$y[id]), nbins = st$nclass) < 2L))) {
      att <- att + 1L
      if (att > st$max_boot_attempts)
        stop(sprintf("bootstrap: no in-bag sample with >= %d distinct samples%s after %d attempts", st$min_inbag,
                     if (st$weighted) " and >= 2 per class" else "", st$max_boot_attempts))
      id <- unique(sample(n, replace = TRUE))
    }
  }
  w <- NULL; pts <- NULL
  ww <- if (is.null(st$ww_fixed)) {
          w <- wcomp(st$tx[, id, drop = FALSE], st$y[id], st$offset, fun = stat_fun(st), transform = st$q_transform)
          pts <- attr(w, "points"); attr(w, "points") <- NULL
          npos <- sum(w > 0)
          if (npos < st$mtry)
            stop(sprintf("%s weights (q_transform = '%s'): only %d feature(s) have a positive weight in this tree's in-bag sample, fewer than mtry = %d; with 'neglog' a q-value of 1 gives weight 0. Use a smaller mtry or q_transform = 'inverse'.",
                         st$statistic, st$q_transform, npos, st$mtry), call. = FALSE)
          w[st$ord]
        } else st$ww_fixed
  nid <- sort(c(1:n)[-id])
  yy <- st$ymat
  yy[nid] <- NA
  g <- grow_tree(st$dat, yy, st$ctl, ww, st$mtry)
  list(nid = nid, score = g$pred[nid, , drop = FALSE], nosplit_root = g$structure$nosplit_root,
       tree = if (st$keep_forest) c(g$structure, list(inbag = sort(as.integer(id)))) else NULL,
       weights = if (isTRUE(st$keep_weights)) w else NULL, points = pts,
       sec = proc.time()[["elapsed"]] - t0, pid = Sys.getpid())
}

## per-tree L'Ecuyer-CMRG streams: stream t = nextRNGStream^t(seed); caller's RNG restored
erf_tree_seeds <- function(seed, ntree) {
  if (length(seed) != 1 || !is.finite(seed)) stop("seed must be a single finite number")
  restore <- erf_save_rng(); on.exit(restore())
  set.seed(seed, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
  s <- get(".Random.seed", envir = globalenv())
  seeds <- vector("list", ntree)
  for (t in seq_len(ntree)) { s <- parallel::nextRNGStream(s); seeds[[t]] <- s }
  seeds
}
erf_save_rng <- function() {
  kind <- RNGkind()
  had <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old <- if (had) get(".Random.seed", envir = globalenv()) else NULL
  function() {
    if (had) assign(".Random.seed", old, envir = globalenv())
    else {
      suppressWarnings(RNGkind(kind[1], kind[2], kind[3]))
      if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
    }
  }
}

print.erf <- function(x, ...) {
  cat(sprintf("Enriched random forest (enrichedrf %s)\n", x$versions$enrichedrf))
  qt <- if (!is.null(x$q_transform) && !is.na(x$q_transform))
          sprintf(", q_transform %s", if (x$q_transform == "inverse") sprintf("inverse (1/q - %g)", x$offset) else "neglog (-log q)") else ""
  cat(sprintf("  %d trees | weighting: %s%s%s | mtry = %d | %d samples x %d features | classes: %s\n", x$ntree, x$weighting,
              if (identical(x$weighting, "conditional")) sprintf(" = %s (method %s, engine %s, sampler %s)", if (x$statistic == "CF") "conditional F" else "conditional t", x$conditional$method, x$conditional$engine, x$conditional$sampler)
              else if (identical(x$weighting, "test")) sprintf(" = %s", if (x$statistic == "F") "one-way ANOVA F" else "t-test") else "", qt,
              x$mtry, x$n, x$p, paste(x$levels, collapse = ", ")))
  if (isTRUE(x$oob$available)) {
    cat(sprintf("  OOB error: %s (%d of %d samples with an OOB prediction)\n", if (is.na(x$oob$error)) "NA" else sprintf("%.4f", x$oob$error),
                sum(!is.na(x$oob$class)), x$n))
    print(x$oob$confusion)
  } else cat("  OOB: not available (", x$oob$reason, ")\n", sep = "")
  cat(sprintf("  trees without a root split: %d | trees without OOB samples: %d | seed: %s\n",
              x$diagnostics$nosplit_root_trees, x$diagnostics$trees_without_oob, format(x$seed)))
  invisible(x)
}
