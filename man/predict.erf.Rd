\name{predict.erf}
\alias{predict.erf}
\title{Predict with an enriched random forest}
\description{
Returns out-of-bag results for the training samples, or class predictions and class
scores for new samples, from a fitted \code{\link{erf}} model.
}
\usage{
\method{predict}{erf}(object, newdata, type = c("class", "prob"), \dots)
}
\arguments{
  \item{object}{a fitted \code{"erf"} object.}
  \item{newdata}{numeric matrix or data frame of new samples (rows), preprocessed like
    the training data.  If the training data had column names, columns are matched by
    name and missing features are an error; otherwise they are matched by position.  If
    missing, the out-of-bag results are returned.}
  \item{type}{\code{"class"} (factor) or \code{"prob"} (matrix with one column per class).}
  \item{\dots}{ignored.}
}
\details{
Out-of-bag results are stored in the model, so \code{predict(object)} works with
\code{keep_forest = FALSE}.  It is an error if no out-of-bag results exist
(\code{bootstrap = FALSE}).  Prediction on new data needs the stored forest, so it is an
error with \code{keep_forest = FALSE}.

Every tree routes each new sample through its nodes and returns the class scores of the
deepest fitted node reached.  The scores are averaged over all trees and the class is the
highest-scoring one (ties: first level).  \code{NA} in \code{newdata} are routed by
\code{rpart}'s surrogate and majority rules, with a warning.
}
\value{A factor (\code{type = "class"}) or a numeric matrix (\code{type = "prob"}).}
\seealso{\code{\link{erf}}}
\examples{
set.seed(1)
y <- factor(rep(c("A", "B"), 15))
x <- matrix(rnorm(30 * 20), 30, 20, dimnames = list(NULL, paste0("g", 1:20)))
x[y == "B", 1:3] <- x[y == "B", 1:3] + 2
fit <- erf(x, y, ntree = 20, seed = 1)
head(predict(fit))                       # out-of-bag classes
predict(fit, x[1:4, ], type = "prob")    # new samples
}
