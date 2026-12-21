# Distributed scalar-on-function quantile regression

How does a curve predict the median or upper quartile of a response? In our air quality study, each curve records a site's monthly particulate matter concentrations over one year. The response is the site's annual concentration in the next year.

We developed `distFQR` to fit these models when observations are split across sites or blocks. Sites can estimate different principal components. We therefore reconstruct each slope on the same grid before averaging. The package also accepts cubic B-splines and common scores.

[Download distFQR 0.2.0](./distFQR_0.2.0.tar.gz?raw=true) · [Reference manual](./distFQR_Manual.pdf) · [Paper code and data](./Code_and_data.zip?raw=true)

## Installation

Download the source archive and leave it compressed. In R 4.1.0 or later, set the working directory to the download folder and run the following commands. The package uses libraries included with R.

```r
install.packages("distFQR_0.2.0.tar.gz", repos = NULL, type = "source")
library(distFQR)
packageVersion("distFQR")
```

## Predict three quantiles from curves

The example uses 600 simulated training curves on three blocks and 200 independent test curves. Each row of `x` is a curve measured at 101 ordered grid points. We fit Gaussian convolution-smoothed quantile regression (SQR) with five local principal components.

```r
train <- dfqr_sim(600, "POS", "normal", seed = 71)
test  <- dfqr_sim(200, "POS", "normal", seed = 73)
tau <- c(0.25, 0.50, 0.75)
blocks <- rep(1:3, each = 200)

fit <- dfqr(train$x, train$y, train$grid, tau, blocks = blocks,
            representation = "fpca", method = "SQR")
pred <- predict(fit, test$x)
head(data.frame(observed = test$y, pred))
plot(fit, xlab = "Time", ylab = "Estimated slope")
```

The prediction columns correspond to the lower quartile, median and upper quartile. For new curves, keep the training grid and column order. For observations from known sites, use site identifiers as the block labels.

## Compare SQR with ordinary quantile regression

Keep the same blocks, data and quantiles for both methods. At each quantile, a smaller mean pinball loss indicates better prediction on this test sample.

```r
qr_fit <- dfqr(train$x, train$y, train$grid, tau, blocks = blocks,
               representation = "fpca", method = "QR")
rbind(SQR = pinball_loss(test$y, pred, tau),
      QR  = pinball_loss(test$y, predict(qr_fit, test$x), tau))
scores <- dfqr_metrics(test$y, pred, tau, truth = test$true_q)
scores
attr(scores, "crossing_rate")
```

The simulation supplies the true conditional quantiles. Omit `truth` for observed data.

## Select a bandwidth on training folds

This short example compares three bandwidth multipliers with a spline representation. Test curves enter only after selection.

```r
tuned <- cv_dfqr(train$x, train$y, train$grid, tau, blocks = blocks,
                 representation = "bspline", p = 5, nbasis = 20,
                 multipliers = c(0.25, 0.5, 1), folds = 3, repeats = 1)
tuned$cv$selected
pinball_loss(test$y, predict(tuned, test$x), tau)
```

## Pointwise intervals for the smoothed slope

Version 0.2.0 adds pointwise inference for a prespecified bandwidth and fixed common scores. Here we use the first five known scores of the simulated curves and estimate the median slope at the midpoint of the grid.

```r
fixed <- dfqr(train$scores[, 1:5], train$y, train$grid, tau = 0.5,
              blocks = blocks, representation = "scores",
              basis = train$basis[, 1:5], weights = "size",
              h = 0.2, inference = TRUE)
ci <- dfqr_pointwise(fixed, level = 0.95)
ci[ci$grid == 0.5, ]
```

These limits concern the smoothed population slope at one grid point. They do not account for bandwidth selection or estimation of principal components. Use `dfqr_interval()` for a future response and `dfqr_interval_score()` to assess coverage, width and interval score.

## Reproduce the paper's results

Download [Code_and_data.zip](./Code_and_data.zip?raw=true), extract it to a writable directory and open `README.txt`. Work on a copy because the plotting scripts write files. From the directory containing `check_summary.R`, run these commands in a terminal.

```sh
Rscript --vanilla check_summary.R
Rscript --vanilla run_all.R
```

The first command checks selected simulation and application summaries. The second repeats these checks and regenerates the figures from stored results. The plotting environment used R 4.4.1 and `fda.usc` 2.2.0. See `training/README.txt` and `Tecator/README.txt` for separate fitting instructions.

The study used several implementations, including `quantreg` and `conquer` for selected comparisons. The archive preserves the study scripts. Installing version 0.2.0 does not rerun the study. The installed example `02_check_table4.R` checks 48 records from the first replication of the common-score experiment. Locate it with `system.file("examples", package = "distFQR")`.

## Function guide

| Task | Functions |
| --- | --- |
| Simulate curves and responses | `dfqr_sim()` |
| Fit, combine and inspect models | `dfqr()`, `dfqr_combine()`, `coef()`, `plot()` |
| Choose and inspect bandwidths | `dfqr_bandwidth()`, `cv_dfqr()`, `bandwidth_profile()` |
| Predict and score quantiles | `predict()`, `pinball_loss()`, `dfqr_metrics()` |
| Estimate pointwise slope intervals | `dfqr_pointwise()` |
| Construct and evaluate prediction intervals | `dfqr_interval()`, `dfqr_interval_score()` |

## Authors and use

Xiaojing Liu, Ping Yu and Jianhong Shi  
School of Mathematical Science, Shanxi Normal University, Taiyuan, China  
Contact [Ping Yu](mailto:ypxye@sina.com).

The package terms are in `LICENSE` inside the source archive. Consult the original data providers' terms before redistributing study data.
