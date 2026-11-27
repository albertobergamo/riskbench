# Value-at-Risk and Expected Shortfall

Parametric (normal) and historical VaR and ES. Losses are positive
numbers: a VaR of 0.02 means a loss of 2% of portfolio value.

## Usage

``` r
var_parametric(sigma, weights, level = 0.99, horizon = 1, mu = NULL)

es_parametric(sigma, weights, level = 0.99, horizon = 1, mu = NULL)

var_historical(returns, level = 0.99)

es_historical(returns, level = 0.99)
```

## Arguments

- sigma:

  A finite, symmetric (within `1e-12` relative) numeric N x N covariance
  matrix of the asset returns over one period.

- weights:

  A finite numeric vector of length N.

- level:

  Confidence level: a single number in (0.5, 1) for the parametric
  functions, in (0, 1) for the historical ones.

- horizon:

  A single finite number \> 0, in the periods of `sigma`.

- mu:

  `NULL` (zero mean) or a finite numeric vector of length N with the
  one-period mean returns.

- returns:

  A non-empty, finite numeric vector of portfolio returns.

## Value

A single number (a positive value denotes a loss).

## Details

Assumptions of the parametric functions: portfolio returns are normal
with covariance `sigma` and mean `horizon * mu`; the horizon is handled
by square-root-of-time scaling of the standard deviation (and linear
scaling of the mean); `mu = NULL` means a zero mean. With
`z = qnorm(level)` and `sigma_p = sqrt(w' sigma w)`:

- VaR = `z * sigma_p * sqrt(horizon) - horizon * w'mu`;

- ES =
  `sigma_p * sqrt(horizon) * dnorm(z) / (1 - level) - horizon * w'mu`.

A portfolio variance that is negative by more than
`1e-12 * max(abs(sigma))` is an error; a smaller negative value
(rounding) is set to zero.

The historical functions use the empirical distribution of `returns`.
With `p = round(1 - level, 12)` and `x_(1) <= ... <= x_(n)` the sorted
returns, VaR is `-x_(k)` with `k = max(1, ceiling(n * p - 1e-9))`: the
type-1 quantile (no interpolation) in exact decimal arithmetic. It is
computed explicitly because `stats::quantile(type = 1)` can return
`x_(k + 1)` when the floating-point product `n * p` lies just above an
integer (for example `n = 100`, `level = 0.93`). ES is minus the mean of
the returns at or below `x_(k)`.

## Examples

``` r
sigma <- matrix(c(4e-4, 1e-4, 1e-4, 9e-4), 2)
w <- c(0.6, 0.4)
var_parametric(sigma, w, level = 0.99)
#> [1] 0.04264266
es_parametric(sigma, w, level = 0.99, horizon = 10)
#> [1] 0.1544905

set.seed(1)
r <- rnorm(500, sd = 0.01)
var_historical(r, level = 0.95)
#> [1] 0.01637281
es_historical(r, level = 0.95)
#> [1] 0.02094423
```
