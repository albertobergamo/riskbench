# Rolling one-step-ahead VaR forecasts

For each period t = `window` + 1, ..., T, forecasts the one-period VaR
of the portfolio from the `window` rows of history that precede t (rows
`t - window` to `t - 1`), so the forecast for t never uses data from t
or later. The realised portfolio return is `sum(returns[t, ] * w)`;
portfolio returns are aggregated linearly, which is exact for simple
returns. An exception occurs when the realised return is strictly below
`-var`.

## Usage

``` r
var_forecast(
  returns,
  weights,
  window,
  type = c("parametric", "historical"),
  method = "ewma",
  level = 0.99,
  lambda = 0.94,
  ridge = 0
)
```

## Arguments

- returns:

  A numeric T x N matrix of asset returns without `NA`, `NaN` or
  infinite values (row T the most recent), as for
  [`cov_model()`](https://albertobergamo.github.io/riskbench/reference/cov_model.md).

- weights:

  A finite numeric vector of length N (constant weights), or a finite K
  x N matrix with K = T - `window`, whose row k holds the weights for
  forecast k.

- window:

  A single integer-valued number, `2 <= window < T`: the number of
  history rows used for each forecast.

- type:

  `"parametric"` (default) or `"historical"`.

- method, lambda, ridge:

  Covariance model arguments, see
  [`cov_model()`](https://albertobergamo.github.io/riskbench/reference/cov_model.md);
  used only when `type = "parametric"`.

- level:

  Confidence level, see
  [`var_parametric()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md).

## Value

A data frame with one row per forecast and columns `index` (the row t of
`returns`), `label` (`rownames(returns)[t]`, only if `returns` has row
names), `realised`, `var` and `exception` (logical). Attributes: `type`,
`method` (`NA_character_` for historical), `level` and `window`.

## Details

With `type = "parametric"` the VaR is
`var_parametric(cov_model(history, method, lambda, ridge), w, level)`
(zero mean, horizon 1). With `type = "historical"` it is
`var_historical(history %*% w, level)`; `method`, `lambda` and `ridge`
are then ignored.

## Examples

``` r
set.seed(1)
r <- matrix(rnorm(300 * 4, sd = 0.01), 300, 4)
w <- rep(1 / 4, 4)
f <- var_forecast(r, w, window = 100, method = "ewma", level = 0.99)
head(f)
#>   index      realised         var exception
#> 1   101  2.203678e-03 0.009888478     FALSE
#> 2   102  1.255319e-02 0.009717308     FALSE
#> 3   103 -6.186738e-03 0.011866529     FALSE
#> 4   104 -9.031179e-05 0.012049077     FALSE
#> 5   105 -5.312170e-03 0.011681933     FALSE
#> 6   106 -4.037873e-03 0.011685927     FALSE
sum(f$exception)
#> [1] 3
h <- var_forecast(r, w, window = 100, type = "historical", level = 0.95)
mean(h$exception)
#> [1] 0.045
```
