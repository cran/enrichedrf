\name{enrichedrf-package}
\alias{enrichedrf-package}
\alias{enrichedrf}
\docType{package}
\title{Enriched random forests}
\description{
Enriched random forests for classification with equal, test-based, conditional or
user-supplied feature weighting.
\describe{
  \item{\code{\link{erf}}}{trains a forest.}
  \item{\code{\link{predict.erf}}}{returns out-of-bag results or predictions for new samples.}
  \item{\code{\link{ct_test}}, \code{\link{cf_test}}}{conditional t and F statistics and weights without a forest.}
  \item{\code{\link{erf_cluster}}}{creates parallel workers.}
}}
\references{
Ghosh, D., and Cabrera, J. (2022). Enriched Random Forest for High Dimensional Genomic
Data. \emph{IEEE/ACM Transactions on Computational Biology and Bioinformatics},
19(5), 2817--2828. \doi{10.1109/TCBB.2021.3089417}
}
\keyword{package}
