\name{cf_test}
\alias{cf_test}
\title{Conditional-F test and feature weights}
\description{
Computes conditional-F statistics, quantile curves, p-values, q-values and feature
weights for two or more classes without fitting a forest.  This is the computation
\code{\link{erf}(weighting = "conditional")} performs on each tree's in-bag samples
when there are three or more classes.
}
\usage{
cf_test(x, y, method = c("quantreg", "block"), q_transform = c("neglog", "inverse"),
        offset = 0.99, seed = NULL, engine = c("rcpp_fused", "R", "rcpp_idx"),
        sampler = c("lattice", "sample.int"))
}
\arguments{
  \item{x}{numeric matrix or data frame; rows are samples, columns are features; at
    least 2 features, with no \code{NA} or infinite values.}
  \item{y}{class labels: at least two classes and at least 2 samples per class.}
  \item{method}{\code{"quantreg"} (quantile regression, default) or \code{"block"}
    (quantiles over blocks of the conditioning variable).}
  \item{q_transform, offset}{transformation of q-values into weights, as in
    \code{\link{erf}}.  \code{offset} is used only by \code{"inverse"}.}
  \item{seed}{random numbers, as in \code{\link{ct_test}}.}
  \item{engine}{\code{"rcpp_fused"} (default), \code{"rcpp_idx"} or \code{"R"}, as in
    \code{\link{ct_test}}; available for both methods.}
  \item{sampler}{residual resampler of \code{method = "quantreg"}: \code{"lattice"}
    or \code{"sample.int"}.  Not used by \code{method = "block"}.}
}
\details{
The statistic is the one-way ANOVA \eqn{F}, conditioned on the root mean square error
\eqn{s = \sqrt{SSW/(n-k)}}.  Features with no variation are \code{"constant"}
(\eqn{p = 1}).  Features with zero or negligible within-class variance, that is,
\eqn{s \le 10^{-8}} times the overall standard deviation, are \code{"perfect"}
(\eqn{p = 0}).  The others are \code{"kept"}.
\describe{
  \item{\code{method = "quantreg"}}{The residual pool holds the standardized values of
    the features with \eqn{F < 1.5}.  Five iterations adjust the scales.  A final
    simulation gives 30 pairs \eqn{(s, F)} per feature, of which at most 40,000 are
    used; quantile regressions of \eqn{\log F} on a cubic in \eqn{\log s} are fitted at
    the levels 0.2, 0.4, 0.6, 0.8, 0.9, 0.95, 0.99 and 0.999.}
  \item{\code{method = "block"}}{Residuals are centred within class, standardized by
    \eqn{s} and permuted within class.  The scales are adjusted once with a monotone
    smoothing spline.  Twenty simulations are sorted by \eqn{s} and cut into blocks of
    1000 (or 20 blocks with fewer features); block quantiles of \eqn{F} are smoothed
    against \eqn{\log s} and made non-increasing, at the levels 0.625, 0.75, 0.95,
    0.9875, 0.995 and 0.9995.  At least 20 kept features are required.}
}
The p-value comes from a Gumbel-type fit through the curve values.  q-values and weights
are described in \code{\link{erf}}, section \sQuote{Feature weights}.  All-zero
\code{"neglog"} weights are handled as in \code{\link{ct_test}}.
}
\value{
An object of class \code{c("erf_cf", "erf_cond_test")} with the structure of
\code{\link{ct_test}}; \code{table$statistic} is \eqn{F} and \code{table$sp} is
\eqn{s}.
}
\references{
Ghosh, D., and Cabrera, J. (2022). Enriched Random Forest for High Dimensional Genomic
Data. \emph{IEEE/ACM Transactions on Computational Biology and Bioinformatics},
19(5), 2817--2828. \doi{10.1109/TCBB.2021.3089417}
}
\seealso{\code{\link{ct_test}}, \code{\link{erf}}}
\examples{
set.seed(1)
y <- factor(rep(c("A", "B", "C"), each = 8))
x <- matrix(rnorm(24 * 300), 24, 300, dimnames = list(NULL, paste0("g", 1:300)))
x[y == "C", 1:10] <- x[y == "C", 1:10] + 2.5
cf <- cf_test(x, y, seed = 2026)
cf
head(cf$table, 3)
}
