# riskbench: Benchmarking and Validation of Portfolio Risk Models

Benchmarks portfolio risk models against each other and validates them
with standard backtests, in the way a risk-management or
model-validation function uses a challenger model. Covariance models:
sample, exponentially weighted, Ledoit-Wolf shrinkage towards a scaled
identity or towards constant correlation, and random-matrix eigenvalue
clipping. Value-at-Risk and expected shortfall (parametric normal and
historical), rolling one-step-ahead forecasts without look-ahead, and
backtests: Kupiec and Christoffersen tests with exact and Monte Carlo
p-values, the CESR/10-788 rule (more than 4 exceptions in 250 days) and
the Basel traffic-light zones. An exact minimum-variance portfolio under
the UCITS 5/10/40 issuer limits, and a validation report that ranks
models by quantile loss.

## See also

Useful links:

- <https://albertobergamo.github.io/riskbench/>

- <https://github.com/albertobergamo/riskbench>

- Report bugs at <https://github.com/albertobergamo/riskbench/issues>

## Author

**Maintainer**: Alberto Bergamo <albibergamo@gmail.com>

Authors:

- Alberto Bergamo <albibergamo@gmail.com>
