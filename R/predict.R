# SPDX-License-Identifier: GPL-2.0-only
## predict(): every stored tree is applied to the new samples and the class scores
## are averaged over trees -- the same per-tree scores and the same aggregation
## (mean over trees, max.col(ties = "first")) as the training OOB predictions, but
## with all trees, because a new sample is out-of-bag for every tree.

predict.erf <- function(object, newdata, type = c("class", "prob"), ...) {
  type <- match.arg(type)
  if (missing(newdata) || is.null(newdata)) {
    if (!isTRUE(object$oob$available)) stop("newdata is missing and no OOB predictions are available (bootstrap = FALSE)")
    return(if (type == "class") object$oob$class else object$oob$prob)
  }
  if (is.null(object$forest)) stop("this model was fitted with keep_forest = FALSE; refit with keep_forest = TRUE to predict new samples")
  X <- erf_newdata(object, newdata)
  lev <- object$levels
  sc <- matrix(0, nrow(X), length(lev))
  for (tr in object$forest$trees) sc <- sc + predict_tree(tr, X)
  sc <- sc / length(object$forest$trees)
  dimnames(sc) <- list(rownames(newdata), lev)
  if (type == "prob") return(sc)
  factor(lev[max.col(sc, ties.method = "first")], levels = lev)
}

## check and arrange new samples: columns matched by name when the training data
## had column names (extra columns ignored), otherwise by position
erf_newdata <- function(object, newdata) {
  if (is.null(dim(newdata))) stop("newdata must be a matrix or data frame with samples in rows")
  if (is.data.frame(newdata) && !all(vapply(newdata, is.numeric, NA))) stop("all columns of newdata must be numeric")
  if (!is.data.frame(newdata) && !is.numeric(newdata)) stop("newdata must be numeric")
  fn <- object$feature_names
  if (!is.null(fn) && !is.null(colnames(newdata))) {
    miss <- setdiff(fn, colnames(newdata))
    if (length(miss)) stop(sprintf("newdata lacks %d training feature(s): %s", length(miss), paste(utils::head(miss, 5), collapse = ", ")))
    newdata <- newdata[, fn, drop = FALSE]
  } else if (ncol(newdata) != object$p) {
    stop(sprintf("newdata has %d columns but the model was trained on %d (unnamed columns are matched by position)", ncol(newdata), object$p))
  }
  X <- as.matrix(newdata); storage.mode(X) <- "double"
  if (any(is.infinite(X))) stop("newdata contains infinite values")
  if (anyNA(X)) warning("newdata contains NA; rpart routes missing values with surrogate splits (or the majority direction) and the class scores of such samples should be interpreted with care", call. = FALSE)
  dimnames(X) <- list(NULL, object$internal_names)
  X
}
