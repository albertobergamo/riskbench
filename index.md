# riskbench

[![R-CMD-check](https://github.com/albertobergamo/riskbench/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/albertobergamo/riskbench/actions/workflows/R-CMD-check.yaml)
![version](https://img.shields.io/badge/version-0.2.3-blue)[![licence](https://img.shields.io/badge/licence-GPL--3-blue)](https://github.com/albertobergamo/riskbench/blob/main/LICENSE.md)

![Rolling count of 99% VaR exceptions over the last 250 forecasts for
the US 30-industry fund, 2008-2025: EWMA, sample covariance and
historical simulation against the Basel bands and the CESR
limit](reference/figures/README-traffic-light.png)

Rolling count of 99% VaR exceptions over the last 250 forecasts for the
US 30-industry fund, 2008-2025: EWMA, sample covariance and historical
simulation against the Basel bands and the CESR limit

**Case study.** Daily data 2007-2025 from the Kenneth R. French Data
Library: a US 30-industry fund and a European equity fund, each held
with equal weights and as a UCITS 5/10/40 minimum-variance portfolio,
backtested with six VaR models. In all four runs every model has more
99% exceptions than expected and EWMA ranks first by quantile loss, yet
EWMA spends the most days above the UCITS CESR limit (70-74% of days,
against 33-43% for historical simulation). Calibration and ranking
answer different questions. The design was committed before the data
were downloaded. [Read the case
study](https://albertobergamo.github.io/riskbench/articles/case-study.html)
· [Website](https://albertobergamo.github.io/riskbench/)

Test coverage 100% (covr 4.1.0, 9 December 2026) and 100 of 100 mutants
killed
([AUDIT.md](https://github.com/albertobergamo/riskbench/blob/main/AUDIT.md)).

Companion package:
[ucitsfolio](https://albertobergamo.github.io/ucitsfolio/) builds and
backtests UCITS 5/10/40 portfolios; riskbench validates the risk models
behind them.

riskbench benchmarks portfolio risk models against each other and
validates them with standard backtests, in the way a risk-management or
model-validation function uses a challenger model. It estimates
covariance matrices with several methods, turns them into Value-at-Risk
and expected-shortfall forecasts without look-ahead, backtests those
forecasts (Kupiec, Christoffersen, the UCITS CESR/10-788 rule and the
Basel traffic-light zones), builds a minimum-variance portfolio under
the UCITS 5/10/40 issuer limits (branch-and-bound global optimum;
optimality checked against full enumeration on 1,328 instances, see
AUDIT O7), and ranks models by quantile loss in a single validation
report.

Functions:

- Covariance models:
  [`cov_model()`](https://albertobergamo.github.io/riskbench/reference/cov_model.md)
  (sample, exponentially weighted, Ledoit-Wolf towards a scaled identity
  or towards constant correlation, random-matrix eigenvalue clipping).
- VaR, ES and rolling forecasts:
  [`var_parametric()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md),
  [`es_parametric()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md),
  [`var_historical()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md),
  [`es_historical()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md),
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md).
- Backtests:
  [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md)
  (Kupiec exact and asymptotic, Christoffersen with Monte Carlo
  p-values, CESR 4/250, Basel zones) and
  [`basel_zone()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md).
- Portfolio construction:
  [`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
  (issuer-level minimum-variance portfolio under the UCITS 5/10/40 rule)
  and
  [`ucits_compliance()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md).
- Validation:
  [`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md)
  (forecasts, backtests, CESR/Basel and quantile-loss ranking for a set
  of models).

The vignette “A VaR challenger in practice” works through a complete
example on synthetic data.

## Installation

From GitHub:

``` r

# install.packages("remotes")
remotes::install_github("albertobergamo/riskbench", build_vignettes = TRUE)
```

or, from a copy of the source, `R CMD INSTALL riskbench` (or
`devtools::install()` inside the source folder).

## Example

``` r

library(riskbench)
set.seed(1)
r <- matrix(rnorm(400 * 4, sd = 0.01), 400, 4)
w <- rep(1 / 4, 4)
rep <- validation_report(r, w, window = 100, n_sim = 199)
rep
rep$summary[, c("model", "exceptions", "kupiec_p_exact", "qloss")]
models <- list(ewma97 = list(method = "ewma", lambda = 0.97),
               hist = list(type = "historical"))
validation_report(r, w, window = 100, models = models, level = 0.95,
                  n_sim = 199)
```

## How the numbers are checked

- Fixtures: the tests compare results with stored values from reference
  implementations.
- Independent oracles: properties and alternative computations (for
  example a brute-force search for the UCITS portfolio and direct
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md)
  and
  [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md)
  calls for the report) must agree with the package.
- Mutation testing: deliberate faults are introduced one at a time and
  the test suite must detect each one.
- `R CMD check` runs clean.

The full audit (mutant table, coverage, and every claim with its
evidence) is in
[AUDIT.md](https://github.com/albertobergamo/riskbench/blob/main/AUDIT.md).

## Scope and limits

- Linear, long-only portfolios of assets with return histories
  (equities, ETFs, multi-asset). No derivatives, no non-linear pricing,
  no liquidity or counterparty risk.
- A challenger and benchmarking tool. Not a certified risk system;
  regulatory use requires the firm’s own validation.
- Defaults follow market convention (EWMA with lambda = 0.94 as in
  RiskMetrics; one-day 99% VaR), not the author’s study. In that
  pre-registered study on weekly data (working paper in preparation;
  main sample 2021–24, with a pre-registered replication on 2025–26),
  Ledoit-Wolf constant-correlation shrinkage gave better-calibrated VaR
  than an EWMA baseline on a capped minimum-variance portfolio, with no
  gain on the equal-weight portfolio. Daily regulatory VaR is a separate
  study; until it is done, documentation makes no daily claim.
- Data: users bring their own returns. Examples and tests use synthetic
  data only.

## Licence

GPL-3
