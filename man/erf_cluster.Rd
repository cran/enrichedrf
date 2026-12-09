\name{erf_cluster}
\alias{erf_cluster}
\title{Create a PSOCK cluster for erf()}
\description{
Starts \code{workers} PSOCK worker processes that load the installed
\pkg{enrichedrf} namespace (including its compiled code), with the master's
library paths and single-threaded numerical libraries.  Reuse the cluster
across \code{\link{erf}} calls with \code{cl =} and stop it with
\code{parallel::stopCluster()}.
}
\usage{erf_cluster(workers)}
\arguments{\item{workers}{number of worker processes.}}
\details{
\code{erf(..., workers = k)} creates and stops such a cluster itself.  A
cluster created otherwise (e.g. \code{parallel::makePSOCKcluster}) can also be
passed as \code{cl}; it is initialized on use.  Results are identical to serial
execution (see \code{\link{erf}}, \sQuote{Reproducibility}).  \code{erf()} called
inside a worker runs serially.
}
\value{A \code{cluster} object.}
\examples{
\donttest{
set.seed(1)
y <- factor(rep(c("A", "B"), 15))
x <- matrix(rnorm(30 * 20), 30, 20)
cl <- erf_cluster(2)
f_par <- erf(x, y, ntree = 20, seed = 3, cl = cl)
parallel::stopCluster(cl)
f_ser <- erf(x, y, ntree = 20, seed = 3)
identical(f_par$oob$prob, f_ser$oob$prob)
}
}
