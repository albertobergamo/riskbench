# Case study: three crises and the CESR rule

## 1. Data, funds and the order of commits

The data are daily value-weighted returns from the [Kenneth R. French
Data
Library](https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/data_library.html),
used as published, with returns divided by 100 and international returns
in US dollars:

- US: 30 industries: the “30 Industry Portfolios \[Daily\]”, 30 assets,
  5031 rows from 2006 to 2025
  (<https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/30_Industry_Portfolios_daily_CSV.zip>);
- Europe: 25 size/value portfolios: the “25 European Portfolios Formed
  on Size and Book-to-Market (5 x 5) \[Daily\]”, 25 assets, 5218 rows
  from 2006 to 2025
  (<https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/Europe_25_Portfolios_ME_BE-ME_daily_CSV.zip>).
  The European file has about 260 rows a year (staggered national
  holidays); windows and counts are in rows.

The sample files are in `inst/extdata/` and their provenance (download
date, sha256) is recorded in `data-raw/PROVENANCE.md`.

Each universe defines a hypothetical fund with constant equal weights;
the UCITS variant (section 7) holds, from the first trading day of each
year, the minimum-variance portfolio under the UCITS 5/10/40 limits of
[`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
computed on the Ledoit-Wolf constant-correlation covariance of the
previous 250 rows. Each of the four runs (two funds, two weightings) is

``` r

validation_report(returns, weights, window = 250, level = 0.99, n_sim = 9999, seed = 1)
```

with the six default models. The first forecast is for 2007-01-03 and
the last for 2025-12-31: 4780 forecasts for the US fund and 4958 for the
European fund.

The order of work is recorded in the git history: the design of this
case study (models, funds, episodes, views and reading rules) was
committed in 262adc2 before any data were downloaded; the data were
committed in f93cd33 before any result was computed; the results came
after. Every number below was first reproduced by an independent Python
reference and compared with the package output (6378 quantities, all
equal within the stated tolerances) before this article was written. All
statements describe these data and this period only.

## 2. Full-period results

Equal-weight funds, 4780 (US) and 4958 (Europe) daily 99% VaR forecasts.
“Days above CESR limit” is the share of days on which more than 4 of the
last 250 forecasts were exceptions.

| Model | Exceptions | Expected | Kupiec exact p | Days above CESR limit | Quantile loss (x 1e4) |
|:---|---:|---:|---:|---:|---:|
| sample | 125 | 47.8 | 8.1e-21 | 59.7% | 5.694 |
| ewma | 118 | 47.8 | 7.1e-18 | 73.8% | 4.288 |
| lw_identity | 130 | 47.8 | 4.4e-23 | 59.9% | 5.767 |
| lw_cc | 125 | 47.8 | 8.1e-21 | 59.7% | 5.687 |
| rmt_clip | 125 | 47.8 | 8.1e-21 | 59.7% | 5.700 |
| historical | 79 | 47.8 | 4.3e-05 | 37.0% | 5.131 |

US: 30 industries {.table}

| Model | Exceptions | Expected | Kupiec exact p | Days above CESR limit | Quantile loss (x 1e4) |
|:---|---:|---:|---:|---:|---:|
| sample | 120 | 49.6 | 1.7e-17 | 54.8% | 4.777 |
| ewma | 127 | 49.6 | 2.9e-20 | 73.1% | 4.008 |
| lw_identity | 122 | 49.6 | 7.0e-18 | 54.9% | 4.824 |
| lw_cc | 120 | 49.6 | 1.7e-17 | 54.8% | 4.778 |
| rmt_clip | 120 | 49.6 | 1.7e-17 | 54.8% | 4.774 |
| historical | 73 | 49.6 | 0.0021 | 42.5% | 4.411 |

Europe: 25 size/value portfolios {.table}

On these data and this period, in each of the four runs (both funds,
equal weights and the UCITS variant) every model has more exceptions
than expected and a Kupiec exact p-value below 0.05 (the largest of the
24 p-values is 0.0265).

The model “ewma” has the lowest quantile loss in all four runs.

The model “ewma” also has the largest share of days above the CESR limit
in all four runs.

The model “historical” has the smallest share of days above the CESR
limit in all four runs.

## 3. The traffic light over time (F1)

![F1. Exceptions among the last 250 forecasts, equal-weight
funds.](case-study_files/figure-html/f1-1.png)

F1. Exceptions among the last 250 forecasts, equal-weight funds.

## 4. Three episodes (F2)

Exceptions per model in the three episodes fixed in the design,
equal-weight funds, with the expected count (1% of the days in the
episode).

| Fund | Episode | Days | Expected | sample | ewma | lw_identity | lw_cc | rmt_clip | historical |
|:---|:---|---:|:---|---:|---:|---:|---:|---:|---:|
| US: 30 industries | Global financial crisis (2008-09-01 to 2009-06-30) | 209 | 2.1 | 18 | 6 | 18 | 18 | 18 | 11 |
| US: 30 industries | COVID-19 (2020-02-17 to 2020-06-30) | 94 | 0.9 | 11 | 7 | 13 | 11 | 11 | 8 |
| US: 30 industries | Inflation shock (2022-01-01 to 2022-12-31) | 251 | 2.5 | 11 | 5 | 11 | 11 | 11 | 8 |
| Europe: 25 size/value portfolios | Global financial crisis (2008-09-01 to 2009-06-30) | 217 | 2.2 | 10 | 5 | 11 | 10 | 10 | 5 |
| Europe: 25 size/value portfolios | COVID-19 (2020-02-17 to 2020-06-30) | 97 | 1.0 | 11 | 5 | 11 | 11 | 11 | 6 |
| Europe: 25 size/value portfolios | Inflation shock (2022-01-01 to 2022-12-31) | 260 | 2.6 | 14 | 10 | 14 | 14 | 14 | 7 |

In the 2008-09 episode “ewma” has fewer exceptions than “sample” in both
equal-weight funds (6 against 18 in the US fund, 5 against 10 in the
European fund).

![F2. COVID-19, 2020-01-15 to 2020-06-30: realised daily return (bars),
minus the VaR of three models (lines) and their exceptions (points),
equal-weight funds.](case-study_files/figure-html/f2-1.png)

F2. COVID-19, 2020-01-15 to 2020-06-30: realised daily return (bars),
minus the VaR of three models (lines) and their exceptions (points),
equal-weight funds.

## 5. Calendar years (F3)

Exceptions per model and calendar year, equal-weight funds. A calendar
year has about 250 trading days (about 260 rows in the European file),
so the Basel zone of each year’s count is an approximation of the
250-day traffic light.

![F3. Exceptions per model and calendar year; tile colour = Basel zone
of the count.](case-study_files/figure-html/f3-1.png)

F3. Exceptions per model and calendar year; tile colour = Basel zone of
the count.

## 6. Calibration against ranking (F4)

The backtests and the CESR count measure calibration; the quantile loss
ranks the models. F4 puts the two side by side for all four runs.

![F4. Share of days above the CESR limit against quantile loss, one
point per model and weighting.](case-study_files/figure-html/f4-1.png)

F4. Share of days above the CESR limit against quantile loss, one point
per model and weighting.

One reading of F4, not tested here: with lambda = 0.94 the EWMA
estimator has a half-life of about 11 trading days, so its VaR rises
quickly when volatility jumps, which limits clustered exceptions in a
crisis, and falls quickly in calm periods, which spreads its exceptions
over more 250-day windows. Historical simulation moves slowly in both
directions.

## 7. The UCITS variant (F5, F6)

Over the full period the UCITS variant has a lower realised annualised
volatility than equal weights in both funds (16.7% against 20.9% in the
US fund, 15.9% against 17.9% in the European fund).

![F5. Realised annualised volatility (sd x sqrt(252)) per calendar
year.](case-study_files/figure-html/f5-1.png)

F5. Realised annualised volatility (sd x sqrt(252)) per calendar year.

![F6. UCITS 5/10/40 minimum-variance weights per year, US fund (blank =
not held).](case-study_files/figure-html/f6-1.png)

F6. UCITS 5/10/40 minimum-variance weights per year, US fund (blank =
not held).

Backtest of the UCITS variant (same settings as section 2).

| Model | Exceptions | Expected | Kupiec exact p | Days above CESR limit | Quantile loss (x 1e4) |
|:---|---:|---:|---:|---:|---:|
| sample | 122 | 47.8 | 1.9e-19 | 58.6% | 4.729 |
| ewma | 112 | 47.8 | 4.6e-15 | 70.0% | 3.561 |
| lw_identity | 125 | 47.8 | 8.1e-21 | 59.1% | 4.775 |
| lw_cc | 122 | 47.8 | 1.9e-19 | 58.6% | 4.729 |
| rmt_clip | 121 | 47.8 | 3.9e-19 | 58.6% | 4.706 |
| historical | 74 | 47.8 | 0.0005 | 38.8% | 4.279 |

US: 30 industries, UCITS variant {.table}

| Model | Exceptions | Expected | Kupiec exact p | Days above CESR limit | Quantile loss (x 1e4) |
|:---|---:|---:|---:|---:|---:|
| sample | 118 | 49.6 | 1.4e-16 | 53.7% | 4.418 |
| ewma | 128 | 49.6 | 1.8e-20 | 74.0% | 3.695 |
| lw_identity | 120 | 49.6 | 1.7e-17 | 53.8% | 4.460 |
| lw_cc | 118 | 49.6 | 1.4e-16 | 53.7% | 4.414 |
| rmt_clip | 118 | 49.6 | 1.4e-16 | 53.7% | 4.408 |
| historical | 66 | 49.6 | 0.0265 | 33.3% | 4.073 |

Europe: 25 size/value portfolios, UCITS variant {.table}

## 8. What the case study does not show

- The funds are hypothetical: value-weighted research portfolios are not
  investable funds, and there are no transaction costs, fees or
  rebalancing frictions.
- The parametric models give a normal VaR at daily frequency; fat tails
  and volatility clustering are not modelled beyond what each covariance
  estimator captures.
- There is one historical path per fund. The results describe these data
  and this period; they do not establish that any model is better in
  general.
- This case study is not the Phase 2 evidence: the pre-registered daily
  study will use a different universe (multi-asset UCITS ETFs including
  bonds), fixed before its data are seen; the overlap in market episodes
  is acknowledged.
