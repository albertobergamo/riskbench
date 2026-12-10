# Validation report for a set of VaR models

Runs
[`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md)
and
[`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md)
for each model of a set and collects the results in one table, with a
quantile-loss column that ranks the models. The backtests test the
calibration of each model separately; the quantile loss compares them.

## Usage

``` r
validation_report(
  returns,
  weights,
  window,
  models = c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip", "historical"),
  level = 0.99,
  n_sim = 9999,
  seed = 1
)

# S3 method for class 'riskbench_report'
print(x, ...)
```

## Arguments

- returns, weights, window:

  As in
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md).

- models:

  Either a character vector whose elements are among `"sample"`,
  `"ewma"`, `"lw_identity"`, `"lw_cc"`, `"rmt_clip"` (a parametric model
  with that
  [`cov_model()`](https://albertobergamo.github.io/riskbench/reference/cov_model.md)
  method, lambda 0.94, ridge 0) and `"historical"`, the elements being
  the model names (`names(models)` is ignored); or a named list whose
  names are the model names and whose elements are lists with element
  names among `type` (`"parametric"`, the default, or `"historical"`),
  `method` (required for a parametric model, one of the five methods),
  `lambda` (default 0.94, only with method `"ewma"`, a single number in
  (0, 1)) and `ridge` (default 0, a single finite number \>= 0). A
  historical model has no other element. Model names must be unique.

- level:

  A single number in (0.5, 1).

- n_sim, seed:

  As in
  [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md).

- x:

  A `"riskbench_report"` object.

- ...:

  Ignored.

## Value

A list of class `"riskbench_report"` with

- `summary`: a data frame with one row per model, in the given order,
  and columns `model`, `type`, `method` (`NA` for historical), `lambda`
  (the lambda used for method `"ewma"`, `NA` otherwise), `ridge` (`NA`
  for historical), `n`, `exceptions`, `expected`, `rate`, `mean_var`
  (the mean forecast VaR), `qloss`, `kupiec_lr`, `kupiec_p_exact`,
  `lr_ind`, `p_ind_mc`, `lr_cc`, `p_cc_mc`, `cesr_exceptions`,
  `cesr_breach`, `basel_zone` and `basel_plus_factor` (from `n` on,
  except `mean_var` and `qloss`, the values of the backtest);

- `forecasts`: named list of the
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md)
  data frames;

- `backtests`: named list of the `"riskbench_backtest"` objects;

- `settings`: list with `level`, `window`, `n_sim` and `seed` (possibly
  `NULL`).

The print method returns `x` invisibly.

## Details

For each model, in the given order, the forecasts are
`var_forecast(returns, weights, window, type, method, level, lambda, ridge)`
(a historical model uses `type = "historical"` and no method, lambda or
ridge) and the backtest is
`backtest_var(forecasts, n_sim = n_sim, seed = seed)`. All models use
the same `n_sim` and `seed`; with a non-`NULL` seed they share the Monte
Carlo draws and the caller's random state is unchanged.

The quantile loss is `qloss = mean((alpha - I_t) * u_t)` with
`alpha = 1 - level`, `u_t = realised_t + var_t` and `I_t` the exception
indicator (realised return strictly below `-var_t`): the pinball loss of
the forecast alpha-quantile `-var_t`. It is a consistent scoring
function for quantiles (Gneiting 2011); lower is better.

All arguments are validated before any forecast is computed: `models`
first, then `level`, `n_sim` and `seed`; `returns`, `weights` and
`window` are validated by
[`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md),
whose errors propagate unchanged.

## References

Gneiting, T. (2011). Making and evaluating point forecasts. *Journal of
the American Statistical Association* 106(494), 746-762.
[doi:10.1198/jasa.2011.r10138](https://doi.org/10.1198/jasa.2011.r10138)

## Examples

``` r
set.seed(1)
r <- matrix(rnorm(400 * 4, sd = 0.01), 400, 4)
w <- rep(1 / 4, 4)
rep <- validation_report(r, w, window = 100, n_sim = 199)
rep
#> VaR validation report: level 0.99, window 100, 300 forecasts, 6 models
#> model        exceptions  kupiec_p  cc_p_mc      cesr   basel  mean_var      qloss
#> sample            5 / 3    0.3815     0.34  5 BREACH  yellow   0.01209  0.0001459
#> ewma              5 / 3    0.3815     0.34         4   green   0.01196  0.0001588
#> lw_identity       4 / 3    0.7748     0.56         3   green   0.01183  0.0001484
#> lw_cc             5 / 3    0.3815     0.34  5 BREACH  yellow   0.01209  0.0001459
#> rmt_clip          4 / 3    0.7748     0.56         3   green   0.01188  0.0001486
#> historical        4 / 3    0.7748     0.56         3   green   0.01262  0.0001547
#> Lowest quantile loss: sample
rep$summary[, c("model", "exceptions", "kupiec_p_exact", "qloss")]
#>         model exceptions kupiec_p_exact        qloss
#> 1      sample          5      0.3815385 0.0001458828
#> 2        ewma          5      0.3815385 0.0001587976
#> 3 lw_identity          4      0.7748301 0.0001484160
#> 4       lw_cc          5      0.3815385 0.0001459269
#> 5    rmt_clip          4      0.7748301 0.0001485502
#> 6  historical          4      0.7748301 0.0001547025
models <- list(ewma97 = list(method = "ewma", lambda = 0.97),
               hist = list(type = "historical"))
validation_report(r, w, window = 100, models = models, level = 0.95,
                  n_sim = 199)
#> VaR validation report: level 0.95, window 100, 300 forecasts, 2 models
#> model   exceptions  kupiec_p  cc_p_mc  cesr  basel  mean_var      qloss
#> ewma97     18 / 15     0.508    0.785   n/a    n/a  0.008509  0.0005506
#> hist       15 / 15         1    0.575   n/a    n/a  0.008729  0.0005501
#> Lowest quantile loss: hist
```
