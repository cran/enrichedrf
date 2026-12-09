# enrichedrf

Enriched random forests for classification. Candidate features at each node are drawn by
weighted sampling, with weights that are equal, derived per tree from in-bag q-values,
or supplied by the user.

* Weighting by pooled t or ANOVA F (`"test"`), or by conditional t or conditional F
(`"conditional"`), for two or more classes.
* Compiled simulation engines for the conditional tests, which are also available as
`ct\_test()` and `cf\_test()`.
* Reproducible per-tree random streams; serial and parallel runs give the same forest.

## Installation

Source installation requires R >= 4.1 and a C++ toolchain.
Install the dependencies from CRAN, then select the local source tarball:

```r
install.packages(c("rpart", "quantreg", "Rcpp"))
install.packages(file.choose(), repos = NULL, type = "source")
library(enrichedrf)
```

Alternatively, from a terminal with R and the dependencies available:

```sh
R CMD INSTALL enrichedrf\_0.1.0.tar.gz
```

## Input

`x` is a numeric matrix or data frame. **Rows are samples and columns are features.**
`y` holds one class label per row and has at least two classes. Use a factor to
set the class order. Keep feature names unique and consistent between training
and prediction data.

## Preprocessing is your responsibility

The package uses the values as given. Before calling `erf()`:

* normalize, transform, filter and batch-correct the data as your analysis requires;
* encode categorical variables as numeric columns;
* remove or impute missing values: `"test"` and `"conditional"` weighting need complete
`x`, and `ct\_test()` and `cf\_test()` always do. Equal weighting accepts `NA`, which
`rpart` handles through surrogate splits. Infinite values are always rejected;
* preprocess new samples in the same way as the training samples; estimate any
learned preprocessing steps from training data alone.

## Weighting options

`weighting` selects the p-values behind the sampling weights. The number of classes
selects the statistic, which is recorded in `fit$statistic`.

|`weighting`|Two classes|Three or more classes|
|-|-|-|
|`"equal"`|none|none|
|`"test"`|pooled t|ANOVA F|
|`"conditional"`|conditional t (CT)|conditional F (CF)|

`"conditional"` compares each statistic with a simulated null distribution, conditional
on the feature's within-class variability. `method` chooses the estimator (`"quantreg"`
or `"block"`), and `engine` chooses where the simulation runs (`"rcpp\_fused"`,
`"rcpp\_idx"` or `"R"`). Exact agreement between engines was verified on the tested Windows configuration. `sampler` applies only to
`"quantreg"`, and `ct\_fit\_points` only to two-class `"quantreg"`. `feature\_weights`
supplies fixed weights instead.

## Training, OOB evaluation and prediction

```r
library(enrichedrf)
set.seed(1)
n <- 40; p <- 100
y <- factor(rep(c("A", "B"), length.out = n))
x <- matrix(rnorm(n \* p), n, p, dimnames = list(NULL, paste0("g", 1:p)))
x\[y == "B", 1:5] <- x\[y == "B", 1:5] + 1.5

# Train
fit <- erf(x, y, weighting = "conditional", ntree = 50, seed = 2026, keep\_weights = TRUE)
fit

# Out-of-bag evaluation
fit$oob$error
fit$oob$confusion
head(predict(fit))                 # out-of-bag classes
head(predict(fit, type = "prob"))  # out-of-bag class scores

# Prediction on new samples
xnew <- matrix(rnorm(3 \* p), 3, p, dimnames = list(NULL, colnames(x)))
predict(fit, xnew)
predict(fit, xnew, type = "prob")

# Inspect weights
fit$statistic                       # the statistic actually used
dim(fit$tree\_weights)               # features x trees
round(head(sort(rowMeans(fit$tree\_weights), decreasing = TRUE)), 4)

```

With `keep\_forest = FALSE` the out-of-bag results above remain available, but prediction
on new samples is an error. With `bootstrap = FALSE` no out-of-bag results exist.

## Standalone conditional tests

Use `ct\_test()` for two classes or `cf\_test()` for two or more classes, without
training a forest. Both return feature statistics, p-values, q-values, weights
and fitted quantile curves.

```r
ct <- ct\_test(x, y, method = "quantreg", seed = 2026)
head(ct$table\[order(ct$table$p\_value), ])

# Three-class illustration using the numeric matrix defined above
y3 <- factor(rep(c("A", "B", "C"), length.out = nrow(x)))
cf <- cf\_test(x, y3, method = "quantreg", seed = 2026)
head(cf$table\[order(cf$table$p\_value), ])
```

`method = "block"` selects the alternative block estimator. Both methods support
`engine = "R"`, `"rcpp\_idx"` or `"rcpp\_fused"` (default). For quantreg,
`sampler = "lattice"` (default) or `"sample.int"` selects residual resampling;
block uses residual permutations and ignores `sampler`.

For two-class quantreg CT only, `ct\_fit\_points = 5000L` sets a minimum final-fit
budget. With `u` usable features the number fitted is
`max(ct\_fit\_points, min(u, 10000))`; the default does not reduce larger existing
budgets. This setting does not apply to CF or block methods.

## From p-values to sampling weights

Each tree computes its weights once, from its in-bag samples:

1. **p-value** for each feature, from the statistic in the table above.
2. **q-value.** Sort the `m` p-values. Replace each value except the largest by its mean
with the next larger value. Multiply the resulting value at rank `i` by
`m / i`, cap at 1, floor at 0.001, and restore the original feature order.
3. **Raw weight.** `q\_transform = "neglog"` (default) gives `-log(q)`;
`q\_transform = "inverse"` gives `1/q - offset` (default `offset = 0.99`).
4. **Monotonicity.** A running maximum over decreasing p-values ensures that a smaller
p-value never has a smaller weight.
5. **Normalization.** Weights are divided by their sum.

`erf()` stops if a tree's weights sum to zero or fewer than `mtry` features have a
positive weight. `ct\_test()` and `cf\_test()` return their statistics with `weight = NA`
and a warning when all `"neglog"` weights are zero.

## Sampling weights are not variable importance

A sampling weight measures one feature's marginal evidence in one tree's in-bag sample,
and it only sets how often that feature becomes a candidate. It does not measure how
much the feature contributed to the forest's splits or predictions, so it should not be
reported as variable importance.

## How a tree is grown

* **Bootstrap.** A draw is reduced to its distinct in-bag samples. Multiplicities are not
training weights.
* **Outer nodes.** Out-of-bag samples stay in the tree as unlabelled rows. A node draws
`mtry` candidates and fits an `rpart` subtree on its labelled rows. All rows of the node
receive that subtree's predictions and go to one of two children by its root split
only. Further outer recursion starts from those children, and deeper nodes overwrite
the predictions of their rows.
* **Out-of-bag covariates.** They count in the feature ordering (features with at most two
distinct values come first) and, with `child\_count = "rows"`, in the child size rules.

## Function help

See `?erf`, `?predict.erf`, `?ct\_test`, `?cf\_test` and `?erf\_cluster` for full
argument and return-value descriptions. `erf()` defaults to 100 trees,
`mtry = ceiling(sqrt(ncol(x)))`, and serial execution (`workers = 0L`).
Use `workers = 2L` for a two-worker run; per-tree random streams make serial
and parallel results reproducible under the same software configuration.

## Reference

Ghosh, D., and Cabrera, J. (2022). "Enriched Random Forest for High Dimensional Genomic
Data." *IEEE/ACM Transactions on Computational Biology and Bioinformatics*, 19(5),
2817–2828. DOI: [10.1109/TCBB.2021.3089417](https://doi.org/10.1109/TCBB.2021.3089417).

## License

GPL-2

