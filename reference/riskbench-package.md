# riskbench: Benchmarking and Validation of Portfolio Risk Models

Benchmarks portfolio risk models against each other and validates them
with standard backtests, in the way a risk-management or
model-validation function uses a challenger model. Covariance models:
sample, exponentially weighted, Ledoit-Wolf shrinkage towards a scaled
identity or towards constant correlation, and random-matrix eigenvalue
clipping (Ledoit and Wolf (2004)
[doi:10.1016/S0047-259X(03)00096-4](https://doi.org/10.1016/S0047-259X%2803%2900096-4)
; Laloux, Cizeau, Bouchaud and Potters (1999)
[doi:10.1103/PhysRevLett.83.1467](https://doi.org/10.1103/PhysRevLett.83.1467)
). Value-at-Risk and expected shortfall (parametric normal and
historical), rolling one-step-ahead forecasts without look-ahead, and
backtests: Kupiec and Christoffersen tests (Kupiec (1995)
[doi:10.3905/jod.1995.407942](https://doi.org/10.3905/jod.1995.407942) ;
Christoffersen (1998)
[doi:10.2307/2527341](https://doi.org/10.2307/2527341) ) with exact and
Monte Carlo p-values, the CESR/10-788 rule (more than 4 exceptions in
250 days) and the Basel traffic-light zones. A minimum-variance
portfolio under the UCITS 5/10/40 issuer limits, and a validation report
that ranks models by quantile loss (Gneiting (2011)
[doi:10.1198/jasa.2011.r10138](https://doi.org/10.1198/jasa.2011.r10138)
).

## See also

Useful links:

- <https://albertobergamo.github.io/riskbench/>

- <https://github.com/albertobergamo/riskbench>

- Report bugs at <https://github.com/albertobergamo/riskbench/issues>

## Author

**Maintainer**: Alberto Bergamo <albibergamo@gmail.com>

Authors:

- Alberto Bergamo <albibergamo@gmail.com>
