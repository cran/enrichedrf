\name{erf}
\alias{erf}
\alias{print.erf}
\title{Fit an enriched random forest}
\description{
Trains an enriched random forest: a forest of classification trees in which the
candidate features at every node are drawn by weighted sampling without
replacement.  The sampling weights are equal, computed per tree from in-bag
q-values, or supplied by the user.
}
\usage{
erf(x, y, weighting = c("equal", "test", "conditional"),
    q_transform = c("neglog", "inverse"), offset = 0.99, feature_weights = NULL,
    ntree = 100L, mtry = NULL, seed = 1L,
    engine = c("rcpp_fused", "R", "rcpp_idx"),
    sampler = c("lattice", "sample.int"), method = c("quantreg", "block"),
    ct_fit_points = 5000L, minsplit = 10L, minbucket = 4L, min_inbag = NULL,
    node_min = NULL, child_count = c("rows", "labelled"), minority_stop = 3L,
    max_levels = 12L, bootstrap = TRUE, max_boot_attempts = 100000L,
    workers = 0L, cl = NULL, chunk_size = NULL, keep_forest = TRUE,
    keep_weights = FALSE)

\method{print}{erf}(x, \dots)
}
\arguments{
  \item{x}{numeric matrix or data frame of numeric columns; rows are samples,
    columns are features.  For \code{print}: a fitted model.}
  \item{y}{class labels (coerced with \code{factor()}), one per row of \code{x},
    no \code{NA}, at least two classes.  Unused levels are dropped.}
  \item{weighting}{\code{"equal"}, \code{"test"} or \code{"conditional"}; see
    \sQuote{Weighting}.  Ignored when \code{feature_weights} is given.}
  \item{q_transform}{transformation of q-values into raw weights:
    \code{"neglog"} (\eqn{-\log q}, default) or \code{"inverse"}
    (\eqn{1/q - \mathrm{offset}}).}
  \item{offset}{constant of the \code{"inverse"} transformation; must be below 1.}
  \item{feature_weights}{optional fixed non-negative weights: a vector of length
    \code{ncol(x)}, or a matrix with \code{ncol(x)} rows and one weight vector per
    column, with at least \code{mtry} positive entries.}
  \item{ntree}{number of trees.}
  \item{mtry}{number of candidate features per node; default
    \code{ceiling(sqrt(ncol(x)))}.}
  \item{seed}{seed of the per-tree random-number streams.}
  \item{engine}{computation of the conditional simulation: \code{"rcpp_fused"}
    (drawing and statistics compiled, default), \code{"rcpp_idx"} (drawing in R,
    statistics compiled) or \code{"R"}.  The three give identical results under the
    same random stream.}
  \item{sampler}{residual resampler of \code{method = "quantreg"}:
    \code{"lattice"} (default) or \code{"sample.int"}.  The two use the random stream
    differently, so they give different forests.}
  \item{method}{conditional estimator: \code{"quantreg"} (quantile regression,
    default) or \code{"block"} (quantiles over blocks of the conditioning variable).}
  \item{ct_fit_points}{minimum fitted points of the two-class quantile-regression
    conditional t; see \code{\link{ct_test}}.}
  \item{minsplit, minbucket}{passed to \code{rpart.control()} for each node
    subtree (with \code{cp = 0}, \code{xval = 0}).}
  \item{min_inbag}{minimum number of distinct in-bag samples of a bootstrap draw;
    default \code{floor(n/2 + 2) + 1}.  Draws are repeated until it is reached.}
  \item{node_min}{a node is split only if it has at least \code{node_min} labelled
    samples; a child is terminal if its size is below \code{node_min}.  Default
    \code{floor(n/2 + 2) + 1}.}
  \item{child_count}{how a child's size is counted: \code{"rows"} (all rows routed
    to it, including out-of-bag rows; default) or \code{"labelled"} (in-bag rows only).}
  \item{minority_stop}{a child is terminal if at most this many in-bag samples lie
    outside its largest class.}
  \item{max_levels}{maximum number of node levels per tree.}
  \item{bootstrap}{\code{TRUE}: each tree uses a bootstrap sample.  \code{FALSE}:
    each tree uses all samples, and no out-of-bag estimates exist.}
  \item{max_boot_attempts}{maximum bootstrap redraws per tree before an error.}
  \item{workers}{number of PSOCK workers started for this call (0 = serial).}
  \item{cl}{an existing cluster, e.g. from \code{\link{erf_cluster}}; takes
    precedence over \code{workers}.}
  \item{chunk_size}{trees per parallel task; default \code{ceiling(ntree / (4 * workers))}.}
  \item{keep_forest}{store the trees, as needed for prediction on new data.
    Out-of-bag results remain available without them.}
  \item{keep_weights}{store each tree's normalized q-value-based weights in
    \code{$tree_weights}.}
  \item{\dots}{ignored.}
}
\section{Weighting}{
The statistic depends on \code{weighting} and the number of classes, and is
recorded in \code{$statistic}:
\tabular{lll}{
  \tab two classes \tab three or more classes \cr
  \code{"test"} \tab pooled two-sample t (\code{"t"}) \tab one-way ANOVA F (\code{"F"}) \cr
  \code{"conditional"} \tab conditional t (\code{"CT"}) \tab conditional F (\code{"CF"})
}
\code{"test"} and \code{"conditional"} need complete \code{x} and at least 2
samples per class; every bootstrap draw is repeated until each class has at least
2 distinct in-bag samples.  \code{erf()} stops if that is very unlikely.
Equal weighting accepts \code{NA} in \code{x}, which \code{rpart} handles through
surrogate splits.

Which arguments apply:
\tabular{lllll}{
  argument \tab equal or fixed \tab \code{"test"} \tab \code{"conditional"}, quantreg \tab \code{"conditional"}, block \cr
  \code{q_transform} \tab no \tab yes \tab yes \tab yes \cr
  \code{offset} \tab no \tab inverse only \tab inverse only \tab inverse only \cr
  \code{method} \tab no \tab no \tab yes \tab yes \cr
  \code{engine} \tab no \tab no \tab yes \tab yes \cr
  \code{sampler} \tab no \tab no \tab yes \tab no (permutes residuals) \cr
  \code{ct_fit_points} \tab no \tab no \tab two classes only \tab no
}
}
\section{Algorithm}{
For each tree:
\enumerate{
  \item \strong{Bootstrap.}  \eqn{n} indices are drawn with replacement and reduced
    to the distinct in-bag samples; multiplicities are not used as training weights.
  \item \strong{Weights.}  For \code{"test"} and \code{"conditional"}, weights are
    computed once per tree from its in-bag samples and used at all of its nodes.
  \item \strong{Nodes.}  Out-of-bag samples stay in the tree as unlabelled rows.  At
    each node \code{mtry} candidates are drawn with probabilities proportional to the
    weights.  A node with at least \code{node_min} labelled samples fits an
    \code{rpart} subtree on its candidates and labelled samples.  Every row of the
    node, labelled or not, receives the predictions of that subtree and is sent to one
    of two children by the subtree's root split only.  Further outer recursion starts
    from those children, and deeper nodes overwrite the predictions of their rows.
    A tree whose root cannot split predicts its in-bag class proportions.
  \item \strong{Stopping.}  A child is terminal if its size is below \code{node_min}
    (with \code{child_count = "rows"} out-of-bag rows count) or if at most
    \code{minority_stop} in-bag samples lie outside its largest class.
}
Features with at most two distinct values, counted over all training rows including
each tree's out-of-bag rows, are placed first in the internal feature order.

The out-of-bag score of a sample is its mean class score over the trees for which it
was out-of-bag; the out-of-bag class is the highest-scoring class (ties: first level).
Samples that are never out-of-bag get \code{NA} and are excluded from the error.
\code{predict()} applies the same per-tree scoring to new samples with all trees.
}
\section{Feature weights}{
On the in-bag samples of each tree:
\enumerate{
  \item \strong{p-values.}  \code{"test"}: pooled t, or one-way ANOVA F.  A two-class
    feature whose mean difference and standard error are both below \eqn{10^{-6}} has
    \eqn{p = 1}; constant ANOVA features have \eqn{p = 1} and features without
    within-class variation \eqn{p = 0}.  \code{"conditional"}: as in
    \code{\link{ct_test}} and \code{\link{cf_test}}.
  \item \strong{q-values.}  With \eqn{m} sorted p-values, each value except the
    largest is replaced by its mean with the next larger one; rank \eqn{i} is
    multiplied by \eqn{m / i}; the result is capped at 1 and floored at 0.001.
  \item \strong{Raw weights.}  \eqn{-\log q}, from 0 to \eqn{\log 1000}, or
    \eqn{1/q - \mathrm{offset}}, from \eqn{1 - \mathrm{offset}} to
    \eqn{1000 - \mathrm{offset}}.
  \item \strong{Monotonicity.}  A running maximum over decreasing p-values ensures
    that a smaller p-value never has a smaller weight.
  \item \strong{Normalization.}  Weights are divided by their sum.
}
\code{erf()} stops if a tree's weights sum to zero, which happens with
\code{"neglog"} when all q-values are 1, or if fewer than \code{mtry} features have a
positive weight.
}
\section{Input requirements}{
Values are used as given: normalization, filtering, imputation and batch correction
are the user's responsibility.  Infinite values are an error.  The defaults do not
depend on the sample size: with \eqn{n \le 4} the default \code{min_inbag} is
infeasible and \code{erf()} stops, and with about 8 samples \code{minsplit = 10}
usually prevents a root split, which gives a warning.  Set the tree controls
explicitly for such data.
}
\section{Reproducibility}{
Tree \eqn{t} uses its own L'Ecuyer-CMRG stream, obtained by applying
\code{parallel::nextRNGStream} \eqn{t} times to \code{set.seed(seed, kind =
"L'Ecuyer-CMRG")}.  Results therefore do not depend on serial or parallel execution,
the number of workers or \code{chunk_size}.  The caller's random-number state is
restored.  Software versions are recorded in \code{$versions}.
}
\value{
An object of class \code{"erf"}, a list with:
  \item{oob}{\code{available}; if \code{TRUE}, \code{prob}, \code{class}, \code{noob}
    (trees for which each sample was out-of-bag), \code{error} and \code{confusion};
    otherwise \code{reason}.}
  \item{forest}{the stored trees and in-bag indices, or \code{NULL} with
    \code{keep_forest = FALSE}.}
  \item{tree_weights}{with \code{keep_weights = TRUE} and q-value-based weighting, the
    normalized weights (features \eqn{\times} trees); otherwise \code{NULL}.}
  \item{weighting}{\code{"equal"}, \code{"test"}, \code{"conditional"} or \code{"custom"}.}
  \item{statistic}{the statistic used: \code{"t"}, \code{"F"}, \code{"CT"}, \code{"CF"},
    or \code{"none"} for equal or fixed weights.}
  \item{conditional}{for conditional weighting, the \code{statistic}, \code{method},
    \code{engine} and \code{sampler} used (\code{"permutation"} for block methods),
    otherwise \code{NA}.  For the two-class quantile-regression estimator also
    \code{fit_points} and \code{points}, a matrix with one row per tree: usable features,
    target, final simulated points, fitted points, scale-calibration points per
    iteration and residual-pool values.}
  \item{diagnostics}{\code{nosplit_root_trees}, \code{trees_without_oob},
    \code{never_oob}, per-tree seconds and process ids.}
  \item{levels, n, p, mtry, offset, q_transform, seed, control}{the settings used.}
  \item{feature_names, internal_names, sample_names, call, timing, workers_used, versions}{bookkeeping.}
}
\references{
Ghosh, D., and Cabrera, J. (2022). Enriched Random Forest for High Dimensional Genomic
Data. \emph{IEEE/ACM Transactions on Computational Biology and Bioinformatics},
19(5), 2817--2828. \doi{10.1109/TCBB.2021.3089417}
}
\seealso{\code{\link{predict.erf}}, \code{\link{ct_test}}, \code{\link{cf_test}}, \code{\link{erf_cluster}}}
\examples{
set.seed(1)
n <- 30; p <- 40
y <- factor(rep(c("A", "B"), length.out = n))
x <- matrix(rnorm(n * p), n, p, dimnames = list(NULL, paste0("g", 1:p)))
x[y == "B", 1:4] <- x[y == "B", 1:4] + 1.5

fit <- erf(x, y, weighting = "test", ntree = 30, seed = 2026)
fit
fit$oob$error
xnew <- matrix(rnorm(3 * p), 3, p, dimnames = list(NULL, colnames(x)))
predict(fit, xnew)
predict(fit, xnew, type = "prob")
\donttest{
fit_c <- erf(x, y, weighting = "conditional", ntree = 30, seed = 2026, keep_weights = TRUE)
fit_c$statistic
round(head(sort(rowMeans(fit_c$tree_weights), decreasing = TRUE)), 3)

y3 <- factor(rep(c("A", "B", "C"), each = 10))
x3 <- x; x3[y3 == "C", 5:8] <- x3[y3 == "C", 5:8] + 1.5
fit3 <- erf(x3, y3, weighting = "conditional", ntree = 30, seed = 2026)
fit3$statistic
}
}
