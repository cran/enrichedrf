# SPDX-License-Identifier: GPL-2.0-only
## One ERF tree.  Nodes are processed level by level (at most ctl$max_levels levels).  At
## every non-terminal node mtry candidate features are drawn by weighted sampling (before
## the stopping check); a node with at least ctl$node_min labelled samples fits an rpart
## tree (cp = 0, minsplit, minbucket, xval = 0) on its candidates; ALL rows of the node
## (labelled and unlabelled) receive that subtree's class probabilities and are routed to
## two children by its root split.  A child is terminal if its size (rows, or labelled
## samples with ctl$child_count = "labelled") is below ctl$node_min or at most
## ctl$minority_stop labelled samples lie outside its largest class; children that split
## again overwrite their rows' probabilities.  A root that cannot split predicts its
## in-bag class proportions.

## trimmed rpart object: exactly what rpart's row-routing routine needs, plus the
## class labels of the node (no terms/call/environment, so it serializes small)
strip_fit <- function(tr, vars) {
  list(frame = tr$frame, splits = tr$splits, csplit = tr$csplit,
       control = list(usesurrogate = tr$control$usesurrogate), vars = vars, ylev = attr(tr, "ylevels"))
}

## class probabilities (full level set `lev`) and root-split side for rows M
route_fit <- function(fit, M, lev) {
  wh <- .erf_env$pred_rpart(fit, M)
  fr <- fit$frame
  node <- as.integer(row.names(fr))[wh]
  while (any(big <- node > 3L)) node[big] <- node[big] %/% 2L
  nc <- length(fit$ylev)
  out <- matrix(0, nrow(M), length(lev), dimnames = list(NULL, lev))
  out[, fit$ylev] <- fr$yval2[wh, 1L + nc + seq_len(nc), drop = FALSE]
  list(side = node, pred = out)
}

rnode_fit <- function(dat, id0, v0, y, ctl) {
  M <- dat$m[id0, v0, drop = FALSE]
  x <- as.data.frame(M)
  lev <- levels(y)
  y <- factor(as.character(y))
  tr <- rpart::rpart(y ~ ., data = x, control = rpart::rpart.control(cp = 0., minsplit = ctl$minsplit, minbucket = ctl$minbucket, xval = 0))
  fr <- tr$frame
  if (nrow(fr) < 2L) {
    nc <- length(levels(y))
    rp <- setNames(numeric(length(lev)), lev); rp[levels(y)] <- fr$yval2[1L, 1L + nc + seq_len(nc)]
    out <- matrix(rp, nrow(x), length(lev), byrow = TRUE, dimnames = list(NULL, lev))
    return(list(side = NULL, pred = out, root_prob = rp))
  }
  fit <- strip_fit(tr, colnames(M))
  r <- route_fit(fit, M, lev)
  list(side = r$side, pred = r$pred, fit = fit)
}

grow_tree <- function(dat, y, ctl, ww, mtry) {
  n <- dat$n
  p <- dat$p
  lev <- levels(y)
  rr <- list(list(id = 1:n, status = "FU"))
  k0 <- 0
  nosplit_root <- FALSE
  root_prob <- NULL
  pr <- array(-1, c(n, nlevels(y)))
  for (j in seq_len(ctl$max_levels)) {
    k <- k0 + 1; k0 <- length(rr)
    if (k0 >= k) for (i in k:k0) if (rr[[i]]$status != "TE") {
      id0 <- rr[[i]]$id
      v0 <- sort(rsample(p, mtry, ww))
      if (sum(!is.na(y[id0])) < ctl$node_min) {
        rr[[i]]$status <- "TE"
        if (i == 1L) {        # root not allowed to split: only with explicit settings (min_inbag < node_min)
          tb <- table(y[id0]); root_prob <- setNames(as.numeric(tb) / sum(tb), lev)
          pr[id0, ] <- matrix(root_prob, length(id0), length(lev), byrow = TRUE); nosplit_root <- TRUE
        }
      } else {
        w <- rnode_fit(dat, id0, v0, y[id0], ctl)
        if (is.null(w$side)) {
          if (i == 1L) { pr[id0, ] <- w$pred; nosplit_root <- TRUE; root_prob <- w$root_prob }
          rr[[i]]$status <- "TE"
        } else {
          pr[id0, ] <- w$pred
          rr[[i]]$fit <- w$fit
          idL <- id0[w$side == 2L]; idR <- id0[w$side == 3L]
          size <- if (ctl$child_count == "rows") function(ids) length(ids) else function(ids) sum(!is.na(y[ids]))
          stL <- if (size(idL) < ctl$node_min || (sum(!is.na(y[idL])) - max(table(y[idL]))) <= ctl$minority_stop) "TE" else "FU"
          stR <- if (size(idR) < ctl$node_min || (sum(!is.na(y[idR])) - max(table(y[idR]))) <= ctl$minority_stop) "TE" else "FU"
          rr[[length(rr) + 1L]] <- list(id = idL, status = stL)
          rr[[length(rr) + 1L]] <- list(id = idR, status = stR)
          rr[[i]]$children <- c(length(rr) - 1L, length(rr))
        }
      }
    }
  }
  ## keep only what prediction needs (no row indices)
  nodes <- lapply(rr, function(z) list(fit = z$fit, children = z$children))
  list(pred = pr, structure = list(nodes = nodes, root_prob = root_prob, nosplit_root = nosplit_root, levels = lev))
}

## predict one stored tree on rows of X (columns named with the internal names)
predict_tree <- function(tree, X) {
  lev <- tree$levels
  pr <- matrix(-1, nrow(X), length(lev), dimnames = list(NULL, lev))
  if (!is.null(tree$root_prob) && is.null(tree$nodes[[1]]$fit)) {
    pr[] <- matrix(tree$root_prob, nrow(X), length(lev), byrow = TRUE)
    return(pr)
  }
  visit <- function(i, rows) {
    nd <- tree$nodes[[i]]
    if (is.null(nd$fit) || !length(rows)) return(invisible(NULL))
    r <- route_fit(nd$fit, X[rows, nd$fit$vars, drop = FALSE], lev)
    pr[rows, ] <<- r$pred
    if (!is.null(nd$children)) {
      visit(nd$children[1], rows[r$side == 2L])
      visit(nd$children[2], rows[r$side == 3L])
    }
    invisible(NULL)
  }
  visit(1L, seq_len(nrow(X)))
  pr
}
