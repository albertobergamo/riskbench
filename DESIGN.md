# riskbench — design (fixed before any code)

Written 25 November 2026 (M2-M4 sections and milestone numbering added
the same day, each before its code; M5, M6, M7 and showcase sections
added 26 November 2026, each before its code or data). This file is the
specification; code, tests and documentation follow it. Changes to it
are made by Alberto, recorded in NEWS.md, and never silently by an
agent.

## 1. Purpose

riskbench benchmarks portfolio risk models against each other and
validates them with standard backtests, in the way a risk-management or
model-validation function uses a challenger model. Typical uses: -
UCITS: compare the fund’s VaR model with alternatives; count
overshootings against the CESR/10-788 rule (more than 4 in the most
recent 250 business days at 99% triggers review and reporting). - Banks
and other regimes: the same backtests (Kupiec, Christoffersen),
Basel-style traffic-light zones. - Portfolio construction: a
minimum-variance portfolio under the UCITS 5/10/40 rule
(branch-and-bound global optimum; checked against full enumeration on
the instances in tools/validate_ucits_gmv.R), to compare with
heuristics.

## 2. Scope of v0.1 and stated limits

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
  study; until it is done, documentation makes no daily claim. (Revised
  at M7.)
- Data: users bring their own returns. Examples and tests use synthetic
  data only.

## 3. API by milestone (exported functions)

| M | Function | Definition (numerics are binding) |
|----|----|----|
| M1 | `cov_model(returns, method, lambda = 0.94, ridge = 0)` | `returns`: numeric T x N matrix, no NA/Inf, T \>= 2, N \>= 2 (N \>= 1 for `"sample"` and `"ewma"`). Methods below. `ridge * I` is added to every method’s output. Output: symmetric N x N matrix, dimnames from `colnames(returns)`, attribute `"method"`; LW methods also carry `"shrinkage"` (the intensity delta); `"ewma"` carries `"lambda"`. |
| M2 | [`var_parametric()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md), [`es_parametric()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md), [`var_historical()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md), [`es_historical()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md), [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md) | see “M2 VaR, ES and rolling forecasts” below |
| M3 | [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md), [`basel_zone()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md) | Kupiec LR_uc with exact binomial p-value, Christoffersen LR_ind and LR_cc with asymptotic and Monte Carlo p-values, CESR 4/250 flag, Basel zones verified against the BCBS text; specified at M3 |
| M4 | [`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md), [`ucits_compliance()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md) | see “M4 UCITS 5/10/40 minimum-variance portfolio” below |
| M5 | [`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md) | see “M5 validation report” below |

### M1 covariance methods (x_t = row t of `returns`, t = 1..T, row T the most recent)

- `"sample"`: [`stats::cov`](https://rdrr.io/r/stats/cor.html)
  (denominator T - 1).
- `"ewma"`: weights w_t = (1 - lambda) lambda^(T - t), normalised to sum
  to 1; mu = sum_t w_t x_t; S = sum_t w_t (x_t - mu)(x_t - mu)’.
  `lambda` in (0, 1).
- `"lw_identity"`: Ledoit and Wolf (2004a), shrinkage towards m I on the
  1/T-normalised demeaned sample covariance s, m = tr(s)/N, d2 = \|\|s -
  m I\|\|\_F^2 / N, b2bar = T^-2 sum_t \|\|x_t x_t’ - s\|\|\_F^2 / N (x
  demeaned), b2 = min(b2bar, d2), delta = b2 / d2; result delta m I +
  (1 - delta) s. (Equals scikit-learn `ledoit_wolf`.)
- `"lw_cc"`: Ledoit and Wolf (2004b), shrinkage towards the
  constant-correlation target, exactly as the authors’ `covCor` with
  demeaning (effective n = T - 1); delta clamped to \[0, 1\]; if
  gammahat = \|\|S - F\|\|\_F^2 is exactly 0 (the target equals S,
  e.g. N = 2), delta = 1.
- `"rmt_clip"`: correlation of the T - 1 sample covariance; eigenvalues
  at or below (1 + sqrt(N/T))^2 replaced by their mean; matrix rebuilt,
  rescaled to unit diagonal, mapped back with the sample standard
  deviations.

### M2 VaR, ES and rolling forecasts (losses are positive numbers)

- `var_parametric(sigma, weights, level = 0.99, horizon = 1, mu = NULL)`:
  sigma_p = sqrt(w’ sigma w); z = qnorm(level); VaR = z sigma_p
  sqrt(horizon) - horizon w’mu (mu = NULL means 0). Normal returns,
  square-root-of-time scaling (stated in the docs as an assumption).
  `sigma` numeric N x N, finite, symmetric within 1e-12 relative;
  `weights` finite, length N; `mu` NULL or finite, length N; `level`
  single number in (0.5, 1); `horizon` single finite number \> 0. w’
  sigma w below 0 by more than 1e-12 \* max\|sigma\| is an error;
  between that and 0 it is set to 0.
- `es_parametric(...)`, same arguments: ES = sigma_p sqrt(horizon)
  dnorm(z) / (1 - level) - horizon w’mu.
- `var_historical(returns, level = 0.99)`: minus the type-1 empirical
  quantile at p = `round(1 - level, 12)` (no interpolation), computed
  explicitly (revised at M7): with x\_(1) \<= … \<= x\_(n) the sorted
  returns, k = max(1, ceiling(n p - 1e-9)) and VaR = -x\_(k). This
  equals the type-1 definition in exact decimal arithmetic and does not
  depend on how a given R version applies `fuzz` in
  [`stats::quantile()`](https://rdrr.io/r/stats/quantile.html).
  [`es_historical()`](https://albertobergamo.github.io/riskbench/reference/var_parametric.md):
  minus the mean of the returns at or below x\_(k). `returns` a
  non-empty finite numeric vector; `level` in (0, 1).
- `var_forecast(returns, weights, window, type = c("parametric", "historical"), method = "ewma", level = 0.99, lambda = 0.94, ridge = 0)`:
  one-step-ahead forecasts without look-ahead. For k = 1..K, K = T -
  window, t = window + k: history = rows (t - window)..(t - 1); w_k =
  `weights` (a length-N vector, constant) or row k of a K x N matrix;
  parametric: VaR_t = var_parametric(cov_model(history, method, lambda,
  ridge), w_k, level) (mu 0, horizon 1); historical: VaR_t =
  var_historical(history %*% w_k, level); realised_t = sum(returns\[t,
  \]* w_k); exception_t = realised_t \< -VaR_t (strict). `window`
  integer \>= 2 and \< T. `method`, `lambda` and `ridge` are used only
  by “parametric”. Returns a data.frame with columns `index` (t),
  `realised`, `var`, `exception`, plus `label` (the rownames of
  `returns` at t) when `returns` has rownames; attributes `type`,
  `method` (NA for historical), `level`, `window`. Portfolio returns are
  aggregated linearly (w’r), exact for simple returns.

### M3 backtests (exceptions: realised return strictly below minus VaR)

- `backtest_var(x, level = NULL, n_sim = 9999, seed = 1)`. `x`: a
  logical vector of exceptions (no NA, length \>= 2) or a data.frame
  returned by
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md)
  (its logical column `exception` is used; when `level` is NULL it is
  taken from the attribute “level”; a supplied `level` overrides the
  attribute). `level`: single number in (0, 1), required for a vector.
  `n_sim`: single integer-valued number \>= 99. `seed`: NULL (use the
  current random stream) or a single finite number; when not NULL the
  generator is seeded for the computation and the caller’s random state
  is restored afterwards. p = 1 - level, n, x = number of exceptions,
  rate = x / n, expected = n p.
  - Kupiec: LR_uc = -2 \[(n - x) ln(1 - p) + x ln p - (n - x) ln(1 -
    x/n) - x ln(x/n)\], with 0 ln 0 = 0; `p_asymptotic` = chi-squared(1)
    upper tail; `p_exact` = sum of dbinom(k, n, p) over k = 0..n with
    LR_uc(k) \>= LR_uc(x) - 1e-12.
  - Christoffersen: transition counts n00, n01, n10, n11 over t = 2..n;
    pi01 = n01/(n00 + n01), pi11 = n11/(n10 + n11) (0 when the
    denominator is 0), pi = (n01 + n11)/(n - 1); LR_ind = -2 \[ln
    L(pi) - ln L(pi01, pi11)\] with 0 ln 0 = 0, and LR_ind = 0 when
    n01 + n11 = 0 or n00 + n10 = 0; LR_cc = LR_uc + LR_ind; asymptotic
    p-values chi-squared(1) and chi-squared(2).
  - Monte Carlo p-values: first n_sim iid Bernoulli(p) sequences of
    length n (for LR_cc), then n_sim iid Bernoulli(x/n) sequences (for
    LR_ind); sequence j is 1{u \< prob} for the j-th consecutive block
    of n uniforms from `runif`, and the sequences are generated in
    blocks of at most max(1, floor(2^20 / n)) sequences (revised at M7:
    memory, identical draws and results); p_mc = (1 + \#{LR\* \>= LR -
    1e-12}) / (n_sim + 1); `p_ind_mc` is NA when x = 0 or x = n.
  - CESR/10-788: only when level = 0.99 (within 1e-12) and n \>= 250:
    exceptions among the last 250 observations and `breach` = that count
    \> 4; otherwise NA. Basel: same applicability, zone and plus factor
    of that count.
  - Value: a list of class “riskbench_backtest”: n, exceptions, rate,
    expected, level, kupiec (lr, p_asymptotic, p_exact), christoffersen
    (n00, n01, n10, n11, lr_ind, p_ind_asymptotic, p_ind_mc, lr_cc,
    p_cc_asymptotic, p_cc_mc), cesr (window = 250L, exceptions, breach),
    basel (zone, plus_factor), n_sim, seed; with a print method.
- `basel_zone(exceptions)`: a single integer-valued number \>= 0
  (exceptions in 250 observations at 99%). BCBS (1996): green 0-4 (plus
  factor 0), yellow 5 (0.40), 6 (0.50), 7 (0.65), 8 (0.75), 9 (0.85),
  red 10 or more (1.00). Returns list(zone, plus_factor).

### M4 UCITS 5/10/40 minimum-variance portfolio (issuer level; branch-and-bound global optimum; checked against full enumeration on the instances in tools/validate_ucits_gmv.R)

- `ucits_gmv(sigma, issuers = NULL, upper = 1, single = 0.05, max = 0.10, aggregate = 0.40)`
  solves min w’ sigma w s.t. sum w = 1, 0 \<= w_i \<= upper_i, issuer
  exposures e_g = sum\_{i in g} w_i \<= max, and the sum of the
  exposures above `single` at most `aggregate`. `sigma`: finite,
  symmetric within 1e-12 relative, positive definite (else an error
  suggesting `cov_model(..., ridge = )`). `issuers`: NULL (each asset
  its own issuer) or a length-N vector without NA, compared as
  character. `upper`: one number or length N, each in (0, 1\]. 0 \<
  single \< max \<= 1, 0 \< aggregate \<= 1.
- Algorithm (binding; constants TOL = 1e-9, SLACK = 1e-11, EPS = 1e-10,
  MAX_NODES = 200000, the last returned by the internal function
  `ucits_max_nodes()` so that tests can lower it): work on S = sigma /
  mean(diag(sigma)). Issuer states: small (e_g \<= single), big (e_g \<=
  max, counted in the aggregate), free (e_g \<= max, counted through s_g
  \>= e_g - single, s_g \>= 0). An issuer with min(sum of its `upper`,
  max) \<= single + 1e-15 starts small, the others free. Node
  relaxation: QP in (w, s) with Hessian blockdiag(2 S, EPS I),
  constraints sum w = 1 (equality), 0 \<= w_i \<= upper_i + SLACK, e_g
  \<= ub_g + SLACK with ub_g = single (small) or max (big, free), s_g
  \>= 0, s_g \>= e_g - single (free) or s_g \<= 0 (small, big),
  sum\_{big} e_g + sum\_{free} s_g \<= aggregate + SLACK; solved by
  [`quadprog::solve.QP`](https://rdrr.io/pkg/quadprog/man/solve.QP.html);
  an error from solve.QP means the node is infeasible (it may also be
  declared infeasible without calling solve.QP when sum_i min(upper_i +
  SLACK, ub\_{g(i)} + SLACK) \< 1 - 1e-12 or sum_g (ub_g + SLACK) \< 1 -
  1e-12). Best-first by node objective (ties by creation order); a child
  is queued only if its objective is \< best. `nodes` = number of nodes
  taken from the queue. Skip a taken node whose objective is \>= best -
  1e-13 max(1, \|best\|). A node whose solution has sum\_{e_g \>
  single + TOL} e_g \<= aggregate + TOL and max e_g \<= max + TOL is the
  incumbent for its subtree. Otherwise branch on the free issuer with
  the largest exposure above single + TOL: child “big” first, then
  “small”; if there is none, stop with a numerical-failure error. More
  than MAX_NODES nodes is an error. No incumbent (or an infeasible root)
  is the error “no portfolio satisfies the constraints”. Polish: with B
  = issuers whose incumbent exposure exceeds single + TOL, solve the
  exact QP (no SLACK, no s): bounds, e_g \<= max for g in B and \<=
  single otherwise, sum\_{g in B} e_g \<= aggregate; keep the incumbent
  only if solve.QP fails. Finally clip to \[0, upper\] and divide by the
  sum.
- Value: the weight vector (names from colnames(sigma)) with attributes
  `exposures` (named by issuer, in order of first appearance),
  `large_share`, `objective` (w’ sigma w on the unscaled sigma),
  `nodes`, and `binding`: TRUE when the capped minimum-variance
  portfolio (same problem without the aggregate rule) violates the
  aggregate rule. Post-condition (added at the M4 code review): before
  returning, a check that \|sum w - 1\|, -min w, max e_g - max and the
  large share - aggregate are all \<= 1e-8 stops with a
  numerical-failure error otherwise.
- `ucits_compliance(weights, issuers = NULL, single = 0.05, max = 0.10, aggregate = 0.40, tol = 1e-9)`:
  list with `exposures` (named), `large_share` (sum of exposures \>
  single + tol), `max_exposure`, and `compliant` (max_exposure \<= max +
  tol, large_share \<= aggregate + tol, all weights \>= -tol, \|sum -
  1\| \<= tol). An exposure exactly equal to `single` is not large.
- Validation evidence: the reference (tools/fixtures/ucits_ref.py)
  equals the Tesi_Trading asset-level branch-and-bound for one asset per
  issuer, brute force over every admissible set of large issuers (16-18
  issuers, with per-asset caps) and SCIP on the same support.

### M5 validation report (forecasts, backtests and a loss ranking for a set of models)

- `validation_report(returns, weights, window, models = c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip", "historical"), level = 0.99, n_sim = 9999, seed = 1)`.
  `returns`, `weights`, `window`: as in
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md),
  which validates them (its errors propagate unchanged). `level`: a
  single number in (0.5, 1). `n_sim`, `seed`: the rules of
  [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md),
  with its messages.
- `models` is either
  1.  a character vector, each element one of `"sample"`, `"ewma"`,
      `"lw_identity"`, `"lw_cc"`, `"rmt_clip"` (a parametric model with
      that
      [`cov_model()`](https://albertobergamo.github.io/riskbench/reference/cov_model.md)
      method, lambda 0.94, ridge 0) or `"historical"`; the elements are
      the model names (`names(models)` is ignored); or
  2.  a list whose names are the model names; each element is a list
      with element names among `type`, `method`, `lambda`, `ridge`:
      `type` is `"parametric"` (the default when absent) or
      `"historical"`; a parametric model needs `method`, one of the five
      methods; `lambda` (default 0.94) is allowed only with method
      `"ewma"` and must be a single number in (0, 1); `ridge`
      (default 0) must be a single finite number \>= 0; a historical
      model has no other element.
- Validation order, all before any forecast is computed: `models`, then
  `level`, `n_sim`, `seed`; within `models` the checks run in the order
  listed and the first failure stops. Messages (verbatim; `<m>` is the
  model name; names in a list are separated by “,” without quotes):
  - not a non-empty character vector or list:
    `models must be a non-empty character vector or a non-empty list`
  - character form: an NA element: `models must not contain NA`; an
    unknown element:
    `model '<m>': unknown model; use one of sample, ewma, lw_identity, lw_cc, rmt_clip, historical`
  - list form: names missing, empty or NA:
    `every element of models must have a non-empty name`
  - both forms: `model names must be unique`
  - list form, per element in this order: not a list:
    `model '<m>': must be a list`; a non-empty element without names or
    with an empty or NA name:
    `model '<m>': every element must be named`; a repeated element name:
    `model '<m>': duplicated element(s) <names, comma-separated>` (both
    revised at M7); other element names:
    `model '<m>': unknown element(s) <names, comma-separated>; allowed: type, method, lambda, ridge`;
    `type` not a single string equal to one of the two:
    `model '<m>': type must be "parametric" or "historical"`; historical
    with any other element:
    `model '<m>': a historical model takes no method, lambda or ridge`;
    parametric without a valid `method` (a single string among the
    five):
    `model '<m>': a parametric model needs method, one of sample, ewma, lw_identity, lw_cc, rmt_clip`;
    `lambda` with another method:
    `model '<m>': lambda applies only to method "ewma"`; invalid
    `lambda`: `model '<m>': lambda must be a single number in (0, 1)`;
    invalid `ridge`:
    `model '<m>': ridge must be a single finite number >= 0`
  - `level must be a single number in (0.5, 1)`
- Computation, for each model in the given order:
  `f = var_forecast(returns, weights, window, type, method, level, lambda, ridge)`
  (for a historical model `type = "historical"` and no method, lambda or
  ridge); `b = backtest_var(f, n_sim = n_sim, seed = seed)`. All models
  use the same `n_sim` and `seed`; with a non-NULL seed they share the
  Monte Carlo draws and the caller’s random state is unchanged.
- Quantile loss: alpha = 1 - level, u_t = realised_t + var_t, I_t =
  exception_t (strict, as in M2); `qloss` = mean over t of (alpha - I_t)
  u_t, the pinball loss of the forecast alpha-quantile -var_t. It is a
  consistent scoring function for quantiles (Gneiting 2011, JASA
  106(494)): lower is better, and it ranks models, whereas the backtests
  test the calibration of each model separately.
- Value: a list of class `"riskbench_report"` with `summary`,
  `forecasts` (named list of the
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md)
  data frames), `backtests` (named list of the `"riskbench_backtest"`
  objects), `settings` (list with `level`, `window`, `n_sim`, `seed`;
  `seed` may be NULL). `summary` is a data frame, one row per model in
  the given order, default row names, columns in this order (type):
  `model` (chr), `type` (chr), `method` (chr, NA for historical),
  `lambda` (dbl, the lambda used when method is “ewma”, NA otherwise),
  `ridge` (dbl, NA for historical), `n` (int), `exceptions` (int),
  `expected` (dbl), `rate` (dbl), `mean_var` (dbl, the mean of var_t),
  `qloss` (dbl), `kupiec_lr`, `kupiec_p_exact`, `lr_ind`, `p_ind_mc`,
  `lr_cc`, `p_cc_mc` (dbl), `cesr_exceptions` (int), `cesr_breach`
  (lgl), `basel_zone` (chr), `basel_plus_factor` (dbl); from `n` on
  (except `mean_var` and `qloss`) the values are those of `b`. Column
  types hold also when every value of a column is NA.
- Print method: line 1
  `VaR validation report: level <level>, window <window>, <n> forecasts, <M> models`;
  then one table row per model, in order, with columns `model`,
  `exceptions` (`<count> / <expected>`), `kupiec_p` (exact), `cc_p_mc`,
  `cesr` (the count in the last 250, followed by `BREACH` when breached;
  `n/a` when not applicable), `basel` (zone or `n/a`), `mean_var`,
  `qloss`; numbers with 4 significant digits; last line
  `Lowest quantile loss: <model>` (the first minimiser). Returns `x`
  invisibly.
- Validation evidence: the reference (tools/fixtures/report_ref.py,
  written from this file, no Tesi_Trading import) reproduces the M1, M2
  and M3 fixtures and scikit-learn’s ledoit_wolf within 4e-15; its
  quantile loss equals the independent form mean max(alpha u,
  (alpha - 1) u); its Monte Carlo code reproduces four M3 references
  within 4 standard errors. The fixture data are free of near-ties (min
  \|realised + var\| = 1.8e-5) and use historical windows with
  non-integer window x (1 - level).

### M6 vignette, README, NEWS and release 0.1.0 (no new exported code)

- DESCRIPTION: `Version: 0.1.0`; Description (verbatim): “Benchmarks
  portfolio risk models against each other and validates them with
  standard backtests, in the way a risk-management or model-validation
  function uses a challenger model. Covariance models: sample,
  exponentially weighted, Ledoit-Wolf shrinkage towards a scaled
  identity or towards constant correlation, and random-matrix eigenvalue
  clipping. Value-at-Risk and expected shortfall (parametric normal and
  historical), rolling one-step-ahead forecasts without look-ahead, and
  backtests: Kupiec and Christoffersen tests with exact and Monte Carlo
  p-values, the CESR/10-788 rule (more than 4 exceptions in 250 days)
  and the Basel traffic-light zones. A minimum-variance portfolio under
  the UCITS 5/10/40 issuer limits, and a validation report that ranks
  models by quantile loss.”; Suggests adds `knitr`, `rmarkdown`;
  `VignetteBuilder: knitr`. Nothing else in DESCRIPTION changes.
  (Revised at publication, 26 November 2026: `URL` and `BugReports`
  point to <https://github.com/albertobergamo/riskbench>; LICENSE.md
  holds the GPL-3 text and is excluded from the build.)
- `vignettes/var-challenger.Rmd`, title “A VaR challenger in practice”,
  engine knitr::rmarkdown, output rmarkdown::html_vignette. Synthetic
  data only, no network, exported API and base R only, builds in under
  60 seconds (n_sim = 999). Sections, in this order:
  1.  Data: T = 750 daily returns of N = 20 assets, each its own issuer:
      Student t with 6 degrees of freedom scaled to unit variance
      (`rt`), equicorrelation 0.4, volatility 0.8% for rows 1-300,
      rising linearly to 1.6% over rows 301-400, 1.6% afterwards; equal
      weights. One fixed `set.seed(k)`: k is the smallest integer in
      1..50 for which every guard below holds (found once outside the
      vignette; k and the guard values are reported; if no k in 1..50
      passes, stop and report: the data design is not changed by the
      implementer).
  2.  `validation_report(r, w, window = 250, n_sim = 999)` with the six
      default models; the printed report; one base graphics plot of the
      realised portfolio return with -VaR of `"ewma"` and of `"sample"`
      over the forecast period, exceptions marked.
  3.  Reading the report: Kupiec and Christoffersen p-values, the
      CESR/10-788 rule (more than 4 exceptions in the last 250 days at
      99% triggers review and reporting), the Basel zones, and the
      quantile loss as the ranking (lower is better; backtests use only
      the exception indicator, the quantile loss uses the size of every
      forecast error).
  4.  Custom models: the list form with `ewma` at lambda 0.97 and
      `lw_cc` with ridge 1e-6, `level = 0.975`.
  5.  Portfolio construction:
      `ucits_gmv(cov_model(r[1:250, ], "lw_cc"))` (weights from the
      first 250 rows only, so the later backtest has no look-ahead),
      [`ucits_compliance()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md),
      the in-sample parametric VaR of the GMV and of the equal-weight
      portfolio on the same covariance, and
      `validation_report(r, w_gmv, window = 250, models = c("ewma", "historical"), n_sim = 999)`.
  6.  Limits: synthetic data illustrate the mechanics and are not
      evidence about real markets; parametric VaR assumes normal
      returns; linear long-only portfolios; a challenger tool, not a
      certified risk system; the evidence behind the defaults is the
      weekly pre-registered study, and the package makes no claim about
      daily regulatory VaR.
- Claims rule: every number in the prose comes from inline R code; the
  prose makes only these data-dependent claims, each asserted by
  [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) in a chunk with
  `echo = FALSE` (the guards): G1 at least one model breaches the CESR
  rule and at least one does not; G2 the model with the lowest quantile
  loss does not breach; G3 the GMV portfolio is compliant
  (`ucits_compliance()$compliant`); G4 its in-sample parametric VaR is
  at most that of the equal-weight portfolio times (1 + 1e-8)
  (guaranteed up to solver tolerance: equal weights are feasible). No
  claim that one model is better in general.
- README.md: what the package does (one paragraph and the function list
  by milestone), installation (revised at publication:
  `remotes::install_github("albertobergamo/riskbench")`, or from source
  with `R CMD INSTALL` or `devtools::install()`), the
  [`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md)
  example from its help page, how the numbers are checked (fixtures from
  reference implementations, independent oracles, mutation testing,
  `R CMD check` clean), scope and limits as in section 2, licence GPL-3.
- NEWS.md: heading `# riskbench 0.1.0`, the line “First release.”, the
  milestone bullets M1-M5 unchanged, and
  `* Vignette "A VaR challenger in practice"`.
- `.gitignore` adds `inst/doc`, `doc`, `Meta`; `.Rbuildignore` adds
  `^doc$`, `^Meta$`.

### M7 audit (fixes, coverage, claims against evidence)

Items, each with its tests; the sections above carry the binding
definitions (“revised at M7”). - A1 `skip_if_not_installed("jsonlite")`
as the first line of the fixture tests U1, U2 (test-var.R) and U3
(test-var-forecast.R). - A2 Monte Carlo in blocks (M3): an internal
`bt_mc_pvalues(x, p, lr_cc, lr_ind, n_sim, chunk)` returns
`c(p_cc_mc, p_ind_mc)`;
[`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md)
calls it with chunk = max(1, floor(2^20 / n)). For any seed and any
chunk \>= 1 its result is identical to the M3 single-matrix
computation. - A3 Documentation of `backtest_var(level)`: a supplied
level overrides `attr(x, "level")` (behaviour unchanged). - A4
[`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
error paths tested with
[`testthat::local_mocked_bindings()`](https://testthat.r-lib.org/reference/local_mocked_bindings.html):
MAX_NODES (via `ucits_max_nodes()`), the numerical failure with no free
issuer to branch on, and the post-condition failure. - A5
[`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md)
element names: the two checks added in the M5 section. - A6 Historical
VaR at near-integer n p (M2): explicit order statistic. Fixture
`quantile_edges.json` (generator tools/fixtures/gen_m7_quantile.py,
exact rational arithmetic) holds 9 point cases (4 where the double n p
lies just above an integer, so a ceiling on the double or numpy’s
inverted_cdf picks x\_(k+1)) and a 60-step rolling historical forecast
at level 0.93, window 100, one asset with weight 1. The M2 fixtures
already agree with the explicit rule. - A7 Claims: the section-2 wording
on defaults and evidence, copied in the same words into README.md
(“Scope and limits”) and the vignette (section 6). - A8 Vignette: the
variable `T` renamed `n_obs` (it masked `TRUE`); nothing else changes,
and the guards still pass. - Coverage with covr (not added to
DESCRIPTION), per file, with the uncovered lines of R/ listed. -
AUDIT.md (written by the reviewer after the code review, excluded from
the build): the mutant table M1-M7, coverage, every claim in
DESCRIPTION, README, vignette and help pages with its evidence, and the
status of each open item.

## 4. Test strategy (every milestone)

1.  Expected values from reference implementations validated in the
    pre-registered study, cross-checked against independent oracles
    before they are written: scikit-learn (LW identity), the authors’
    covCor (LW constant correlation). Fixtures live in
    `tests/testthat/fixtures/` with the generator in `tools/fixtures/`;
    both are read-only for agents.
2.  Properties: symmetry, positive semi-definiteness where guaranteed,
    scale (c^2) and permutation equivariance, input errors.
3.  Mutation check: each milestone lists mutants; every mutant must make
    at least one test fail. Survivors are reported.
4.  `R CMD check`: 0 errors, 0 warnings.

## 5. Milestones and DONE lines

- M1 covariance models — DONE when fixtures match (tolerance 1e-10),
  properties pass, all M1 mutants killed, check clean.
- M2 VaR, ES and rolling forecasts — DONE when fixtures match (1e-12
  point values, 1e-10 forecasts), the no-look-ahead property holds, all
  M2 mutants killed, check clean.
- M3 backtests — DONE when deterministic fixture values match (1e-9
  relative, absolute near 0), Monte Carlo p-values are within 4 standard
  errors (+ 2/n_sim) of the 200,000-draw references, the seed leaves the
  caller’s random stream unchanged, all M3 mutants killed, check clean.
- M4 UCITS GMV (branch-and-bound global optimum; checked against full
  enumeration on the instances in tools/validate_ucits_gmv.R) — DONE
  when fixture weights match (1e-8) with objectives (1e-10 relative), an
  in-R brute force agrees, infeasibility is reported, all M4 mutants
  killed, check clean.
- M5 validation report — DONE when deterministic fixture values match
  (mean_var, qloss and the forecasts 1e-10 relative; LR and p values
  1e-9 relative, absolute below 1; counts, flags, zones, names and model
  settings exactly), the report’s forecasts and backtests are identical
  to direct
  [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md)
  and
  [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md)
  calls, Monte Carlo p-values are within 4 standard errors (+ 2/n_sim)
  of the 200,000-draw references, the caller’s random stream is
  unchanged with a non-NULL seed, all M5 mutants killed, check clean.
- M6 vignette, README, NEWS, 0.1.0 — DONE when the vignette builds
  inside `R CMD check` with every guard passing, the README example
  runs, DESCRIPTION, NEWS and the ignore files are as specified, check
  clean.
- M7 audit — DONE when A1-A8 are in place with their tests, the new
  fixtures match exactly (order statistics), A2 is identical to the M3
  computation for every tested seed and chunk, all M7 mutants are
  killed, coverage is reported, the whole suite and check are clean, and
  AUDIT.md is committed.

## 6. Provenance

Reference code: Tesi_Trading repository (branch thesis-mark2.0),
python_scripts/cov_estimators.py, checks/ref_covCor.py,
results/replication/exploratory/explore.py. Fixture files record the
generator’s sha256.

## 7. Showcase v0.2 (design fixed on 26 November 2026, before any of its data was downloaded)

### S1 case study on public daily data

- Data, Kenneth R. French Data Library, daily, value-weighted returns in
  percent as published (international returns in US dollars):
  - Fund A universe: “30 Industry Portfolios \[Daily\]” (US),
    <https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/30_Industry_Portfolios_daily_CSV.zip>
  - Fund B universe: “25 European Portfolios Formed on Size and
    Book-to-Market (5 x 5) \[Daily\]”,
    <https://mba.tuck.dartmouth.edu/pages/faculty/ken.french/ftp/Europe_25_Portfolios_ME_BE-ME_daily_CSV.zip>
    The raw zips go to data-raw/french/ (not committed); their sha256,
    the download date and the first lines of each file are recorded in
    data-raw/PROVENANCE.md. The first block of each file (the
    value-weighted returns) is used. Sample: every row dated 2006-01-01
    to 2025-12-31. Returns are divided by 100. An asset with any missing
    code (-99.99 or -999) in the sample is dropped and named in
    PROVENANCE.md. The two samples are stored as
    inst/extdata/french_us30_daily.csv.gz and
    inst/extdata/french_eu25_daily.csv.gz (column `date` in ISO format,
    then the assets), with the source and its citation in the article
    and the README.
- Funds: equal weights over the assets of each universe, constant
  (linear aggregation as in M2). The funds are hypothetical: no costs,
  value-weighted research portfolios are not investable funds.
- Backtest, per fund:
  `validation_report(returns, w, window = 250, level = 0.99, n_sim = 9999, seed = 1)`
  with the six default models. Forecasts start on the first trading day
  of 2007, with the 250 rows before it as the first window (clarified on
  26 November 2026 after inspecting only the dates and before any result
  was computed: the 251st row falls in December 2006, where the UCITS
  variant has no weights; earlier rows are not used). The European
  sample has about 260 rows a year (staggered national holidays; no row
  is all zeros) and is used as published: the 250-row windows and the
  CESR count are in rows.
- Fixed views: (1) the full-period report; (2) exceptions per model and
  expected count in three episodes: global financial crisis 2008-09-01
  to 2009-06-30, COVID-19 2020-02-17 to 2020-06-30, inflation shock
  2022-01-01 to 2022-12-31; (3) exceptions per model and calendar year
  2007-2025 with the Basel zone of that count (a calendar year has about
  250 trading days; the article says so); (4) the rolling count of
  exceptions over the last 250 forecasts per model and the share of days
  on which it exceeds 4 (CESR); (5) the quantile-loss ranking.
- UCITS variant, per fund: on the first trading day of each calendar
  year from 2007, weights = `ucits_gmv(cov_model(r, "lw_cc"))` with r
  the 250 rows before that day and each asset its own issuer; held until
  the next year’s first trading day; backtested with
  [`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md)
  and the resulting K x N weights matrix (same settings); reported next
  to equal weights: the realised annualised volatility (sd x sqrt(252))
  per year and over the full period, and the backtest summary.
- Reading rules (binding): both funds, all six models and all fixed
  views are reported; no model, period or view is added, dropped or
  chosen after the results are seen; statements are descriptive (“on
  these data and this period”); no statement that a model is better in
  general; the results are not the Phase 2 evidence.
- Phase 2 separation: the pre-registered daily study (Phase 2) will use
  a different universe (multi-asset UCITS ETFs including bonds), fixed
  before its data are seen; the overlap in market episodes is
  acknowledged.
- Validation: every number published in the article is reproduced by the
  Python reference (report_ref.py, ucits_ref.py) and stored in
  tests/testthat/fixtures/case_study.json; a script compares the package
  output with it before the article is committed.

### S2 results in R, article and figures (specified 26 November 2026, after the S1 reference results)

- `tools/case_study_run.R` (run by hand, not part of the package): loads
  the package, reads the two extdata files, runs the four backtests of
  S1 (two funds x equal weights and UCITS variant, `n_sim = 9999`,
  `seed = 1`), computes the fixed views exactly as
  tools/fixtures/gen_case_study.py, compares them with
  tests/testthat/fixtures/case_study.json (counts, dates, zones and
  model names exactly; LR and p values 1e-9 relative, absolute below 1;
  mean VaR, quantile loss, VaR checksums and realised volatility 1e-10
  relative; UCITS weights 1e-8 absolute) and stops on any mismatch; only
  then it writes `vignettes/articles/case-study-results.rds` (the four
  reports, the yearly UCITS weights and the views) and
  `man/figures/README-traffic-light.png`.
- `vignettes/articles/case-study.Rmd`, title “Case study: three crises
  and the CESR rule”, a pkgdown article (not built by R CMD check):
  reads the .rds only, so it builds in seconds and has no network
  access. Every number in the prose is inline R code. Every
  data-dependent sentence is asserted by
  [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) in a chunk with
  `echo = FALSE`. Sections: (1) data, funds and the order of commits
  (design 262adc2, then data f93cd33, then results); (2) full-period
  results per fund (exceptions and expected, Kupiec exact p, share of
  days above the CESR limit, quantile loss); (3) F1;
  4.  the three episodes (table) and F2; (5) F3; (6) calibration against
      ranking: F4; (7) the UCITS variant: F5, F6 and its backtest
      table; (8) what the case study does not show (hypothetical funds,
      no costs, normal VaR at daily frequency, one historical path, not
      the Phase 2 evidence, no claim that a model is better in general).
- Figures (ggplot2, in Suggests; Okabe-Ito colours for models; Basel
  colours green \#2E7D32, amber \#F9A825, red \#C62828; one facet per
  fund, labelled “US: 30 industries” and “Europe: 25 size/value
  portfolios”):
  - F1 traffic light: rolling count of exceptions over the last 250
    forecasts per model, equal-weight funds, background bands 0-4 green,
    5-9 amber, 10 or more red, a dashed line at the CESR limit (more
    than 4).
  - F2 COVID-19 zoom, 2020-01-15 to 2020-06-30: realised daily return as
    bars, minus the VaR of “ewma”, “sample” and “historical” as lines,
    exceptions as points.
  - F3 heatmap, model x calendar year 2007-2025: tile colour = Basel
    zone of the year’s count, label = count.
  - F4 calibration against ranking: x = share of days above the CESR
    limit, y = quantile loss, one labelled point per model, equal-weight
    and UCITS variants as shapes.
  - F5 realised annualised volatility per year, equal weights against
    the UCITS variant.
  - F6 UCITS weights, asset x year heatmap, US fund.
- README figure: F1 for the US fund only, 1600 x 900 px, saved by the
  run script.

### S3 website and continuous integration

- pkgdown with Bootstrap 5 (`_pkgdown.yml`): home = README; navbar: Get
  started (the vignette), Case study (the article), Reference (grouped:
  covariance models; VaR and forecasts; backtests; UCITS; validation
  report), Audit (link to AUDIT.md on GitHub), News. Deployed to GitHub
  Pages (<https://albertobergamo.github.io/riskbench/>) by the r-lib
  pkgdown workflow; R-CMD-check workflow (r-lib check-standard) on
  macOS, Windows and Ubuntu.
- DESCRIPTION: `Version: 0.2.0`; `URL` adds the site; Suggests adds
  `ggplot2`. `.Rbuildignore` adds `^_pkgdown\.yml$`, `^docs$`,
  `^pkgdown$`, `^\.github$`, `^vignettes/articles$`.

### S4 README

- Top: the F1 figure, then one paragraph with the case study’s headline
  in descriptive words (numbers from the fixture, each checked by the
  run script), badges (R-CMD-check, version, licence; coverage 100% as
  text with the date of the audit), links to the site and the case
  study. The rest of the README is kept.
