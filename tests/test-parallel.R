## serial / parallel reproducibility; caller's RNG state untouched
library(enrichedrf)
d <- readRDS("ref_standard.rds")$data
set.seed(123); before <- .Random.seed
s <- erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 42)
stopifnot(identical(.Random.seed, before))
s2 <- erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 42)
s3 <- erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 43)
stopifnot(identical(s$oob$prob, s2$oob$prob), !identical(s$oob$prob, s3$oob$prob))
p1 <- erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 42, workers = 2)
stopifnot(identical(s$oob$prob, p1$oob$prob), p1$workers_used == 2L, identical(.Random.seed, before))
cl <- erf_cluster(2)
p2 <- erf(d$x, d$y, weighting = "conditional", ntree = 6, seed = 42, cl = cl, chunk_size = 1)
p3 <- erf(d$x, d$y, weighting = "equal", ntree = 6, seed = 42, cl = cl, chunk_size = 4)
parallel::stopCluster(cl)
e3 <- erf(d$x, d$y, weighting = "equal", ntree = 6, seed = 42)
xn <- d$x[1:6, ]
stopifnot(identical(s$oob$prob, p2$oob$prob), identical(e3$oob$prob, p3$oob$prob),
          identical(predict(s, xn, type = "prob"), predict(p2, xn, type = "prob")))
cat("serial and parallel forests identical\n")
