# A VaR challenger in practice

This vignette walks through a challenger exercise on simulated data. The
data are synthetic: they show how the functions work together and are
not evidence about real markets or about which model is better in
general.

## 1. Data

``` r

library(riskbench)

set.seed(2)
n_obs <- 750
N <- 20
e <- matrix(rt(n_obs * N, 6), n_obs, N) / sqrt(6 / 4)
C <- chol((1 - 0.4) * diag(N) + 0.4)
vol <- c(rep(0.008, 300), seq(0.008, 0.016, length.out = 100), rep(0.016, 350))
r <- (e %*% C) * vol
w <- rep(1 / N, N)
```

The matrix `r` holds 750 daily returns of 20 assets, each treated as its
own issuer. The innovations are Student t with 6 degrees of freedom
scaled to unit variance, the correlation between any two assets is 0.4,
and the daily volatility is 0.8% for rows 1-300, rises linearly to 1.6%
over rows 301-400 and stays there. The portfolio holds equal weights of
5%.

## 2. The validation report

``` r

rep <- validation_report(r, w, window = 250, n_sim = 999)
rep
#> VaR validation report: level 0.99, window 250, 500 forecasts, 6 models
#> model        exceptions   kupiec_p  cc_p_mc      cesr   basel  mean_var      qloss
#> sample           17 / 5   1.73e-05    0.001  5 BREACH  yellow   0.01945   0.000335
#> ewma             12 / 5    0.01178    0.015         4   green   0.02193  0.0002876
#> lw_identity      18 / 5  4.601e-06    0.001  5 BREACH  yellow    0.0191  0.0003435
#> lw_cc            17 / 5   1.73e-05    0.001  5 BREACH  yellow   0.01946  0.0003348
#> rmt_clip         17 / 5   1.73e-05    0.001  5 BREACH  yellow   0.01944  0.0003351
#> historical        9 / 5     0.1069    0.125         2   green   0.02171  0.0002991
#> Lowest quantile loss: ewma
```

Each model forecasts the one-day 99% VaR of the portfolio from the
previous 250 rows only, so the forecast period is rows 251-750 (500
days). The plot shows the realised portfolio return with minus the VaR
of the `"ewma"` and `"sample"` models; filled and open circles mark
their exceptions.

``` r

fe <- rep$forecasts$ewma
fs <- rep$forecasts$sample
ex_e <- as.logical(fe$exception)
ex_s <- as.logical(fs$exception)
plot(fe$index, fe$realised, type = "h", col = "grey60",
     ylim = range(fe$realised, -fe$var, -fs$var),
     xlab = "Row of r", ylab = "Portfolio return")
lines(fe$index, -fe$var, col = "firebrick", lwd = 1.5)
lines(fs$index, -fs$var, col = "steelblue", lwd = 1.5, lty = 2)
points(fe$index[ex_e], fe$realised[ex_e], pch = 19, col = "firebrick")
points(fs$index[ex_s], fs$realised[ex_s], pch = 1, cex = 1.6, col = "steelblue")
legend("bottomleft", bty = "n", cex = 0.85,
       legend = c("realised return", "-VaR ewma", "-VaR sample",
                  "exception ewma", "exception sample"),
       col = c("grey60", "firebrick", "steelblue", "firebrick", "steelblue"),
       lty = c(1, 1, 2, NA, NA), lwd = c(1, 1.5, 1.5, NA, NA),
       pch = c(NA, NA, NA, 19, 1))
```

![Realised portfolio return with minus VaR of the ewma and sample models
and their exceptions](var-challenger_files/figure-html/plot-1.png)

## 3. Reading the report

An exception is a day on which the realised return is strictly below
minus the VaR. At 99% the expected number of exceptions over the 500
forecast days is 5.

- **Kupiec** (`kupiec_p_exact`) tests whether the exception rate equals
  1%, with an exact binomial p-value; **Christoffersen** (`p_ind_mc`,
  `p_cc_mc`) tests whether exceptions are independent from one day to
  the next, alone and jointly with the rate, with Monte Carlo p-values
  (`n_sim = 999`). A small p-value is evidence against the model.
- **CESR/10-788** (`cesr_exceptions`, `cesr_breach`): more than 4
  exceptions in the most recent 250 business days at 99% triggers review
  and reporting. In this simulated example, sample, lw_identity, lw_cc,
  rmt_clip breach the rule and ewma, historical do not.
- **Basel traffic light** (`basel_zone`, `basel_plus_factor`): green,
  yellow or red according to the number of exceptions in 250 days, with
  the corresponding plus factor.
- **Quantile loss** (`qloss`) ranks the models: lower is better. The
  backtests use only the exception indicator; the quantile loss uses the
  size of every forecast error, on days with and without an exception.
  In this simulated example the lowest quantile loss is that of ewma
  (2.876^{-4}), and ewma does not breach the CESR rule. This describes
  one simulated path; it is not a claim that this model is better in
  general.

## 4. Custom models

Models can be given as a named list. Each element sets the method and
its parameters; here an exponentially weighted covariance with lambda
0.97 and a Ledoit-Wolf constant-correlation covariance with a ridge of
1e-6, at a 97.5% level.

``` r

models <- list(ewma97 = list(method = "ewma", lambda = 0.97),
               lw_cc = list(method = "lw_cc", ridge = 1e-6))
validation_report(r, w, window = 250, models = models, level = 0.975, n_sim = 999)
#> VaR validation report: level 0.975, window 250, 500 forecasts, 2 models
#> model   exceptions   kupiec_p  cc_p_mc  cesr  basel  mean_var      qloss
#> ewma97   21 / 12.5    0.03002     0.02   n/a    n/a   0.01827  0.0006114
#> lw_cc    28 / 12.5  0.0001296    0.001   n/a    n/a    0.0164  0.0006654
#> Lowest quantile loss: ewma97
```

## 5. Portfolio construction

The exact minimum-variance portfolio under the UCITS 5/10/40 rule is
estimated from the first 250 rows only, so the backtest of rows 251-750
that follows has no look-ahead.

``` r

sigma <- cov_model(r[1:250, ], "lw_cc")
w_gmv <- ucits_gmv(sigma)
round(w_gmv, 4)
#>  [1] 0.0971 0.0263 0.0183 0.0324 0.0368 0.0500 0.0391 0.1000 0.0355 0.0250
#> [11] 0.0500 0.0500 0.0403 0.1000 0.0319 0.0500 0.1000 0.0500 0.0172 0.0500
#> attr(,"exposures")
#>          1          2          3          4          5          6          7 
#> 0.09712186 0.02631536 0.01831704 0.03239122 0.03677195 0.05000000 0.03913623 
#>          8          9         10         11         12         13         14 
#> 0.10000000 0.03545004 0.02501641 0.05000000 0.05000000 0.04030081 0.10000000 
#>         15         16         17         18         19         20 
#> 0.03193437 0.05000000 0.10000000 0.05000000 0.01724471 0.05000000 
#> attr(,"large_share")
#> [1] 0.3971219
#> attr(,"objective")
#> [1] 2.764191e-05
#> attr(,"nodes")
#> [1] 41
#> attr(,"binding")
#> [1] TRUE
ucits_compliance(w_gmv)
#> $exposures
#>          1          2          3          4          5          6          7 
#> 0.09712186 0.02631536 0.01831704 0.03239122 0.03677195 0.05000000 0.03913623 
#>          8          9         10         11         12         13         14 
#> 0.10000000 0.03545004 0.02501641 0.05000000 0.05000000 0.04030081 0.10000000 
#>         15         16         17         18         19         20 
#> 0.03193437 0.05000000 0.10000000 0.05000000 0.01724471 0.05000000 
#> 
#> $large_share
#> [1] 0.3971219
#> 
#> $max_exposure
#> [1] 0.1
#> 
#> $compliant
#> [1] TRUE
var_gmv <- var_parametric(sigma, w_gmv)
var_ew <- var_parametric(sigma, w)
c(gmv = var_gmv, equal_weight = var_ew)
#>          gmv equal_weight 
#>   0.01223091   0.01236070
```

The GMV portfolio is compliant with the 5/10/40 rule. On the covariance
it was estimated from, its in-sample parametric 99% VaR is 1.223%,
against 1.236% for equal weights. It cannot be higher up to solver
tolerance, because equal weights are themselves feasible; this is an
in-sample comparison and says nothing about out-of-sample risk.

``` r

validation_report(r, w_gmv, window = 250, models = c("ewma", "historical"), n_sim = 999)
#> VaR validation report: level 0.99, window 250, 500 forecasts, 2 models
#> model       exceptions  kupiec_p  cc_p_mc  cesr  basel  mean_var      qloss
#> ewma            13 / 5  0.008471    0.011     4  green   0.02204  0.0002968
#> historical      13 / 5  0.008471    0.011     3  green   0.02175  0.0003011
#> Lowest quantile loss: ewma
```

## 6. Limits

- The data are synthetic. They illustrate the mechanics of the package
  and are not evidence about real markets.
- Parametric VaR assumes normally distributed returns; the simulated
  returns above are deliberately fat-tailed.
- The package covers linear, long-only portfolios of assets with return
  histories: no derivatives, no non-linear pricing, no liquidity or
  counterparty risk.
- riskbench is a challenger and benchmarking tool, not a certified risk
  system; regulatory use requires the firm’s own validation.
- Defaults follow market convention (EWMA with lambda = 0.94 as in
  RiskMetrics; one-day 99% VaR), not the author’s study. In that
  pre-registered study on weekly data (working paper in preparation;
  main sample 2021–24, with a pre-registered replication on 2025–26),
  Ledoit-Wolf constant-correlation shrinkage gave better-calibrated VaR
  than an EWMA baseline on a capped minimum-variance portfolio, with no
  gain on the equal-weight portfolio. Daily regulatory VaR is a separate
  study; until it is done, documentation makes no daily claim.
