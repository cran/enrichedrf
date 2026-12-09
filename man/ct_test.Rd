\name{ct_test}
\alias{ct_test}
\alias{print.erf_cond_test}
\title{Conditional-t test and feature weights}
\description{
Computes conditional-t statistics, quantile curves, p-values, q-values and feature
weights for a two-class data set without fitting a forest.  This is the computation
\code{\link{erf}(weighting = "conditional")} performs on each tree's in-bag samples
when there are two classes.
}
\usage{
ct_test(x, y, method = c("quantreg", "block"), q_transform = c("neglog", "inverse"),
        offset = 0.99, seed = NULL, engine = c("rcpp_fused", "R", "rcpp_idx"),
        sampler = c("lattice", "sample.int"), ct_fit_points = 5000L)

\method{print}{erf_cond_test}(x, n = 10, \dots)
}
\arguments{
  \item{x}{numeric matrix or data frame; rows are samples, columns are features; at
    least 2 features, with no \code{NA} or infinite values.  For \code{print}: a
    \code{ct_test} or \code{cf_test} result.}
  \item{y}{class labels with exactly two classes and at least 2 samples per class.}
  \item{method}{\code{"quantreg"} (quantile regression, default) or \code{"block"}
    (quantile envelope over blocks of the pooled SD).}
  \item{q_transform, offset}{transformation of q-values into weights, as in
    \code{\link{erf}}.  \code{offset} is used only by \code{"inverse"}.}
  \item{seed}{\code{NULL} (the current stream is used and advanced), a number
    (\code{set.seed(seed, kind = "L'Ecuyer-CMRG")}, and the caller's state is
    restored), or a 7-integer L'Ecuyer-CMRG \code{.Random.seed}.}
  \item{engine}{\code{"rcpp_fused"} (drawing and statistics compiled, default),
    \code{"rcpp_idx"} (drawing in R, statistics compiled) or \code{"R"}; available for
    both methods.  The engines give identical results under the same random stream.}
  \item{sampler}{residual resampler of \code{method = "quantreg"}: \code{"lattice"}
    (default) or \code{"sample.int"}.  With generators other than Mersenne-Twister
    and L'Ecuyer-CMRG the lattice sampler falls back to \code{sample.int}.  Not used by
    \code{method = "block"}, which permutes residuals.}
  \item{ct_fit_points}{minimum number of simulated points fitted by
    \code{method = "quantreg"}; see \sQuote{Details}.  Not used by \code{"block"}.}
  \item{n}{number of rows to print.}
  \item{\dots}{ignored.}
}
\details{
For each feature, Welch's two-sample t statistic and the pooled within-class standard
deviation \eqn{s_p} are computed.  The null distribution of \eqn{|t|} is modelled
conditional on \eqn{s_p}, with Welch's t used for observed and simulated data.

\strong{Feature classes.}  \code{"constant"}: no variation at all.  \code{"perfect"}:
zero or negligible within-class variance, that is, both classes constant, or
\eqn{s_p \le 10^{-8}} times the overall standard deviation.  Constant features get
\eqn{p = 1} and perfect features \eqn{p = 0}.  All other features are \code{"kept"} and
simulated.

\strong{Residual pool.}  Standardized values of the kept features with \eqn{|t| < 1}.

\strong{\code{method = "quantreg"}.}  Five scale-calibration iterations of resampling,
each simulating 10 points per kept feature, match the simulated distribution of
\eqn{s_p} to the observed one.  With \eqn{u} kept features, the final null simulation
fits \code{max(ct_fit_points, min(u, 10000))} points and has
\eqn{u \lceil \mathrm{points}/u \rceil} rows: for example, by default 2,000 features fit
5,000 points, 8,000 fit 8,000, and 20,000 fit 10,000.  Quantile regressions of
\eqn{\log |t|} on a cubic in \eqn{\log s_p} are fitted at the levels 0.2, 0.4, 0.6,
0.8, 0.9, 0.95, 0.99, 0.999 and 0.9999.  At least 5 kept features are required, and
fewer than 20 fitted points give a warning.  The counts used are recorded in
\code{settings$points}.

\strong{\code{method = "block"}.}  Residuals are permuted (a pool smaller than a block
is resampled with replacement).  Twenty iterations of ten blocks adjust the scales and
three final blocks give the simulated pairs, which are sorted by \eqn{s_p} and cut into
blocks of 20.  Block quantiles of \eqn{|t|}, measured from the block median, are
smoothed against \eqn{\log s_p} at the levels 0.5, 0.9, 0.95, 0.99 and 0.999.  At least
60 kept features are required.

The p-value of a feature comes from a Gumbel-type fit through its curve values.
q-values and weights are described in \code{\link{erf}}, section \sQuote{Feature weights}.

\strong{Failure conditions.}  An error is raised if no feature has within-class
variance, the residual pool is empty, a p-value is not finite, or (quantile regression)
a simulated \eqn{|t|} or pooled SD is exactly 0.  If \code{"neglog"} weights are all
zero because every q-value is 1, the statistics, p-values, q-values and raw weights are
still returned, with \code{weight = NA}, a warning and
\code{weight_status$available = FALSE}.  \code{q_transform = "inverse"} gives positive
weights in that case.
}
\value{
An object of class \code{c("erf_ct", "erf_cond_test")}: a list with
  \item{table}{one row per feature: \code{feature}, \code{class}, \code{statistic}
    (\eqn{|t|}) and \code{sp} (\eqn{s_p}; \code{NA} unless kept), \code{p_value},
    \code{q_value}, \code{raw_weight} (after the monotone step) and \code{weight}
    (normalized).}
  \item{curves}{fitted quantile curves at each feature's \eqn{s_p}, features
    \eqn{\times} levels (\code{NA} unless kept).}
  \item{weight_status}{\code{available}, \code{status} (\code{"available"} or
    \code{"all_zero"}) and \code{reason}.}
  \item{settings}{\code{q_transform}, \code{offset}, class \code{levels} and sizes
    \code{n}, \code{statistic}, \code{method}, \code{engine}, \code{sampler}
    (\code{"permutation"} for block), \code{ct_fit_points} and \code{points} (usable
    features, target, final simulated points, fitted points, scale-calibration points
    per iteration, residual-pool values; quantile regression only), \code{seed},
    \code{rng_kind} and \code{lattice_used}.}
}
\references{
Ghosh, D., and Cabrera, J. (2022). Enriched Random Forest for High Dimensional Genomic
Data. \emph{IEEE/ACM Transactions on Computational Biology and Bioinformatics},
19(5), 2817--2828. \doi{10.1109/TCBB.2021.3089417}
}
\seealso{\code{\link{cf_test}}, \code{\link{erf}}}
\examples{
set.seed(1)
y <- factor(rep(c("A", "B"), each = 6))
x <- matrix(rnorm(12 * 200), 12, 200, dimnames = list(NULL, paste0("g", 1:200)))
x[y == "B", 1:5] <- x[y == "B", 1:5] + 2
ct <- ct_test(x, y, seed = 2026)
ct
head(ct$table)
ct$settings$points
ct_b <- ct_test(x, y, seed = 2026, method = "block")
ct_b$settings$engine
}
