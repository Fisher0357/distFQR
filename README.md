# Distributed Scalar-on-Function Quantile Regression with Convolution Smoothing

**Xiaojing Liu, Ping Yu and Jianhong Shi**  
School of Mathematical Science, Shanxi Normal University, Taiyuan, China

`distFQR` estimates conditional quantiles of a scalar response from functional predictors. For example, a site's monthly pollution profile can be used to predict the median and upper quartile of its average concentration the following year.

We fit local regressions on separate blocks of curves. Because principal components can differ across blocks, we reconstruct each slope on a shared grid before averaging. The package supports functional principal components, cubic B-splines and precomputed scores.

[Download distFQR 0.1.0](./distFQR_0.1.0.tar.gz?raw=true) · [Reference manual (PDF)](./distFQR_Manual.pdf)

## Installation

Use R 4.1.0 or later. All dependencies are bundled with R. Save the source archive without extracting it, then run the following commands in R from the download directory.

```r
install.packages("distFQR_0.1.0.tar.gz", repos = NULL, type = "source")
library(distFQR)
```

## Predict quantiles from curves

We generate 600 training curves and 200 independent test curves with a varying error scale. Each curve is observed at 101 grid points. The model uses five local principal components in each of three blocks.

```r
library(distFQR)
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

The three prediction columns give the lower quartile, median and upper quartile. For your own data, supply one curve per row and one measurement time per column. Use the same increasing grid and column order for all samples.

## Compare smoothed and ordinary quantile regression

Keep the training blocks and test sample fixed. At each quantile, the smaller mean pinball loss indicates better prediction on this test sample.

```r
qr_fit <- dfqr(train$x, train$y, train$grid, tau, blocks = blocks,
               representation = "fpca", method = "QR")
rbind(SQR = pinball_loss(test$y, pred, tau),
      QR  = pinball_loss(test$y, predict(qr_fit, test$x), tau))
```

## Select a bandwidth

To fit a spline model, use training folds to choose the bandwidth multiplier before evaluating the held-out curves.

```r
tuned <- cv_dfqr(train$x, train$y, train$grid, tau, blocks = blocks,
                 representation = "bspline", p = 5, nbasis = 20,
                 multipliers = c(0.25, 0.5, 1), folds = 3, repeats = 1)
tuned$cv$selected
pinball_loss(test$y, predict(tuned, test$x), tau)
```

## Function guide

| Task | Functions |
| --- | --- |
| Generate curves with known conditional quantiles | `dfqr_sim()` |
| Fit a model and inspect slope functions | `dfqr()`, `coef()`, `plot()` |
| Aggregate models fitted at separate sites | `dfqr_combine()` |
| Choose a bandwidth and inspect validation loss | `dfqr_bandwidth()`, `cv_dfqr()`, `bandwidth_profile()` |
| Predict and evaluate quantiles | `predict()`, `pinball_loss()` |
| Construct prediction intervals | `dfqr_interval()` |

## Reproducibility and contact

After installation, run `system.file("examples", package = "distFQR")` to locate the example scripts. The common-score example checks 48 records from the first replication of the Table 4 experiment. The full simulation archive and observational datasets are separate from these examples.

For questions, contact [Ping Yu](mailto:ypxye@sina.com). The authors have authorized public posting of this version on GitHub. See `LICENSE` inside the source archive for terms.
