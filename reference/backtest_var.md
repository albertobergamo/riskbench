# Backtests of VaR exceptions

`backtest_var()` tests a series of VaR exceptions (realised return
strictly below minus VaR) with the Kupiec (1995) proportion-of-failures
test, the Christoffersen (1998) independence and conditional-coverage
tests, the CESR/10-788 rule and the Basel traffic-light zones.
`basel_zone()` returns the zone and plus factor for a number of
exceptions in 250 observations at 99%.

## Usage

``` r
backtest_var(x, level = NULL, n_sim = 9999, seed = 1)

basel_zone(exceptions)

# S3 method for class 'riskbench_backtest'
print(x, ...)
```

## Arguments

- x:

  For `backtest_var()`, a logical vector of exceptions (no `NA`, length
  at least 2) or a data frame returned by
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md),
  whose logical column `exception` is used. For the print method, a
  `"riskbench_backtest"` object.

- level:

  A single number in (0, 1). Required when `x` is a vector; when `x` is
  a data frame and `level` is `NULL` it is taken from
  `attr(x, "level")`. When x is a data frame, a supplied level overrides
  attr(x, "level").

- n_sim:

  A single integer-valued number, at least 99: the number of Monte Carlo
  sequences.

- seed:

  `NULL` (use the current random stream) or a single finite number.

- exceptions:

  A single integer-valued number, at least 0: the number of exceptions
  in 250 observations at 99%.

- ...:

  Ignored.

## Value

`backtest_var()` returns a list of class `"riskbench_backtest"` with
`n`, `exceptions`, `rate`, `expected`, `level`, `kupiec` (`lr`,
`p_asymptotic`, `p_exact`), `christoffersen` (`n00`, `n01`, `n10`,
`n11`, `lr_ind`, `p_ind_asymptotic`, `p_ind_mc`, `lr_cc`,
`p_cc_asymptotic`, `p_cc_mc`), `cesr` (`window` = 250L, `exceptions`,
`breach`), `basel` (`zone`, `plus_factor`), `n_sim` and `seed`.
`basel_zone()` returns `list(zone, plus_factor)`: green for 0-4
exceptions (plus factor 0), yellow for 5 (0.40), 6 (0.50), 7 (0.65), 8
(0.75) and 9 (0.85), red for 10 or more (1.00). The print method returns
`x` invisibly.

## Details

With `p = 1 - level`, `n` observations and `x` exceptions:

- **Kupiec**: \`LR_uc = -2 \[(n - x) ln(1 - p) + x ln p - (n - x) ln(1 -
  x/n)

  - x ln(x/n)\]`with`0 ln 0 =
    0`. `p_asymptotic`is the upper tail of a chi-squared(1);`p_exact`sums the binomial probabilities of all counts`k`whose`LR_uc(k)`is at least`LR_uc(x) -
    1e-12\`.

- **Christoffersen**: transition counts `n00`, `n01`, `n10`, `n11` over
  `t = 2..n`; `LR_ind` compares the first-order Markov likelihood with
  the one that has a common exception probability (it is 0 when there
  are no exceptions after the first observation or no non-exceptions
  before the last); `LR_cc = LR_uc + LR_ind`. Asymptotic p-values use
  chi-squared(1) and chi-squared(2).

- **Monte Carlo p-values**: `n_sim` iid Bernoulli(`p`) sequences give
  the null distribution of `LR_cc`; then `n_sim` iid Bernoulli(`x/n`)
  sequences give that of `LR_ind` (conditional on the observed rate;
  `NA` when `x = 0` or `x = n`).
  `p_mc = (1 + #{LR* >= LR - 1e-12}) / (n_sim + 1)`.

- **CESR/10-788**: only at level 0.99 and with at least 250
  observations; the exceptions among the last 250 observations are
  counted and a breach is flagged when there are more than 4. Basel zone
  and plus factor refer to the same count. Otherwise these entries are
  `NA`.

When `seed` is not `NULL` the generator is seeded for the computation
and the caller's random state is restored afterwards.

\[(n - x) ln(1 - p) + x ln p - (n - x) ln(1 - x/n)

- x ln(x/n)\]:
  R:(n%20-%20x)%20ln(1%20-%20p)%20+%20x%20ln%20p%20-%20(n%20-%20x)%20ln(1%20-%20x/n)%0A%20%20-%20x%20ln(x/n)

## References

Kupiec, P. (1995). Techniques for verifying the accuracy of risk
measurement models. *Journal of Derivatives* 3(2), 73-84.
[doi:10.3905/jod.1995.407942](https://doi.org/10.3905/jod.1995.407942)

Christoffersen, P. (1998). Evaluating interval forecasts. *International
Economic Review* 39(4), 841-862.
[doi:10.2307/2527341](https://doi.org/10.2307/2527341)

Basel Committee on Banking Supervision (1996). *Supervisory framework
for the use of "backtesting" in conjunction with the internal models
approach to market risk capital requirements*.

CESR (2010). *CESR's guidelines on risk measurement and the calculation
of global exposure and counterparty risk for UCITS*, CESR/10-788.

## Examples

``` r
set.seed(1)
r <- matrix(rnorm(400 * 3, sd = 0.01), 400, 3)
f <- var_forecast(r, rep(1 / 3, 3), window = 100, level = 0.99)
bt <- backtest_var(f, n_sim = 999)
bt
#> VaR backtest at level 0.99
#> n = 300, exceptions = 4 (expected 3, rate 0.01333)
#> Kupiec LR_uc = 0.3048, p asymptotic = 0.5809, p exact = 0.7748
#> Christoffersen LR_ind = 0.1085 (p asymptotic = 0.7419, p MC = 0.585)
#> Christoffersen LR_cc = 0.4133 (p asymptotic = 0.8133, p MC = 0.554, n_sim = 999)
#> CESR 4/250: 3 exceptions in the last 250, no breach
#> Basel zone: green (plus factor 0.00)
bt$kupiec$p_exact
#> [1] 0.7748301
basel_zone(6)
#> $zone
#> [1] "yellow"
#> 
#> $plus_factor
#> [1] 0.5
#> 
```
