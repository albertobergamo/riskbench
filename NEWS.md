# riskbench 0.1.0

First release.

* M1: cov_model() with five methods
* M2: var_parametric(), es_parametric(), var_historical(), es_historical(), var_forecast()
* M3: backtest_var() (Kupiec exact and asymptotic, Christoffersen with Monte Carlo p-values, CESR 4/250, Basel zones) and basel_zone()
* M4: ucits_gmv() (exact issuer-level minimum-variance portfolio under the UCITS 5/10/40 rule, branch and bound) and ucits_compliance()
* M5: validation_report() (forecasts, backtests, CESR/Basel and quantile-loss ranking for a set of models)
* Vignette "A VaR challenger in practice"
