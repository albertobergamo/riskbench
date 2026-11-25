# riskbench — design (fixed before any code)

Written 25 November 2026. This file is the specification; code, tests and documentation follow it. Changes to it are made
by Alberto, recorded in NEWS.md, and never silently by an agent.

## 1. Purpose
riskbench benchmarks portfolio risk models against each other and validates them with standard backtests, in the way a
risk-management or model-validation function uses a challenger model. Typical uses:
- UCITS: compare the fund's VaR model with alternatives; count overshootings against the CESR/10-788 rule (more than 4 in
  the most recent 250 business days at 99% triggers review and reporting).
- Banks and other regimes: the same backtests (Kupiec, Christoffersen), Basel-style traffic-light zones.
- Portfolio construction: an exact minimum-variance portfolio under the UCITS 5/10/40 rule, to compare with heuristics.

## 2. Scope of v0.1 and stated limits
- Linear, long-only portfolios of assets with return histories (equities, ETFs, multi-asset). No derivatives, no
  non-linear pricing, no liquidity or counterparty risk.
- A challenger and benchmarking tool. Not a certified risk system; regulatory use requires the firm's own validation.
- Evidence behind the defaults: the pre-registered study in the author's working paper (weekly data, 2021–24 and a
  replication on 2025–26). Daily regulatory VaR is a separate study; until it is done, documentation makes no daily claim.
- Data: users bring their own returns. Examples and tests use synthetic data only.

## 3. API by milestone (exported functions)
| M | Function | Definition (numerics are binding) |
|---|---|---|
| M1 | `cov_model(returns, method, lambda = 0.94, ridge = 0)` | `returns`: numeric T x N matrix, no NA/Inf, T >= 2, N >= 2 (N >= 1 for `"sample"` and `"ewma"`). Methods below. `ridge * I` is added to every method's output. Output: symmetric N x N matrix, dimnames from `colnames(returns)`, attribute `"method"`; LW methods also carry `"shrinkage"` (the intensity delta); `"ewma"` carries `"lambda"`. |
| M2 | `var_parametric()`, `var_historical()`, `es_*()`, `backtest_var()` | specified at M2 (Kupiec LR_uc, Christoffersen LR_ind and LR_cc with asymptotic and Monte Carlo p-values, CESR 4/250 flag, Basel zones verified against the BCBS text) |
| M3 | `ucits_gmv()` | exact minimum-variance under 5/10/40 by branch-and-bound (quadprog node QPs), specified at M3 |
| M4 | `validation_report()` | specified at M4 |

### M1 covariance methods (x_t = row t of `returns`, t = 1..T, row T the most recent)
- `"sample"`: `stats::cov` (denominator T - 1).
- `"ewma"`: weights w_t = (1 - lambda) lambda^(T - t), normalised to sum to 1; mu = sum_t w_t x_t;
  S = sum_t w_t (x_t - mu)(x_t - mu)'. `lambda` in (0, 1).
- `"lw_identity"`: Ledoit and Wolf (2004a), shrinkage towards m I on the 1/T-normalised demeaned sample covariance s,
  m = tr(s)/N, d2 = ||s - m I||_F^2 / N, b2bar = T^-2 sum_t ||x_t x_t' - s||_F^2 / N (x demeaned), b2 = min(b2bar, d2),
  delta = b2 / d2; result delta m I + (1 - delta) s. (Equals scikit-learn `ledoit_wolf`.)
- `"lw_cc"`: Ledoit and Wolf (2004b), shrinkage towards the constant-correlation target, exactly as the authors' `covCor`
  with demeaning (effective n = T - 1); delta clamped to [0, 1]; if gammahat = ||S - F||_F^2 is exactly 0 (the target equals S, e.g. N = 2), delta = 1.
- `"rmt_clip"`: correlation of the T - 1 sample covariance; eigenvalues at or below (1 + sqrt(N/T))^2 replaced by their mean;
  matrix rebuilt, rescaled to unit diagonal, mapped back with the sample standard deviations.

## 4. Test strategy (every milestone)
1. Expected values from reference implementations validated in the pre-registered study, cross-checked against
   independent oracles before they are written: scikit-learn (LW identity), the authors' covCor (LW constant correlation).
   Fixtures live in `tests/testthat/fixtures/` with the generator in `tools/fixtures/`; both are read-only for agents.
2. Properties: symmetry, positive semi-definiteness where guaranteed, scale (c^2) and permutation equivariance, input errors.
3. Mutation check: each milestone lists mutants; every mutant must make at least one test fail. Survivors are reported.
4. `R CMD check`: 0 errors, 0 warnings.

## 5. Milestones and DONE lines
- M1 covariance models — DONE when fixtures match (tolerance 1e-10), properties pass, all M1 mutants killed, check clean.
- M2 VaR, ES and backtests. M3 exact UCITS GMV. M4 validation report. M5 vignette "A VaR challenger in practice", README,
  NEWS, version 0.1.0. M6 audit (coverage, mutant table, claims against evidence).

## 6. Provenance
Reference code: Tesi_Trading repository (branch thesis-mark2.0), python_scripts/cov_estimators.py, checks/ref_covCor.py,
results/replication/exploratory/explore.py. Fixture files record the generator's sha256.
