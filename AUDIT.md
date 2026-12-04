# riskbench 0.1.0 — audit (M7)

26 November 2026. Author: Alberto Bergamo. Reviewer: Claude, independent
of the agent that wrote the code (Claude Code). State: commit c0d0c24
(M7), the O1 tests (commit 88031df), the publication changes (8350ca7)
and the v0.2 showcase (section 7). R 4.5.2 (2025-10-31),
aarch64-apple-darwin20, covr 3.6.5.

## 1. Summary

- `R CMD check --as-cran` (devtools, without the PDF manual): 0 errors,
  0 warnings, 0 notes. The vignette is rebuilt inside the check, so its
  four guards (G1-G4) hold.
- Tests: 1625 expectations pass, none skipped.
- Coverage: 100% of R/ lines (99.53% at M7; the three remaining lines
  are covered by the O1 tests, section 3).
- Mutation testing: 83 of 83 counted mutants killed over M1-M7 and O1; 2
  equivalent mutants declared in advance (section 2).
- Claims: every claim in DESCRIPTION, README, the vignette and the help
  pages maps to a test, a fixture or a cited source (section 4). Two
  wordings were corrected during review (section 5, F2 and F5).

## 2. Mutation testing

Rule: a mutant is KILLED only if the test run completes and at least one
test fails; a failure caused by an error that the mutated code raises
counts. Mutants are applied one at a time; file checksums are equal
before and after the run.

| Milestone | Mutants | Killed | Record |
|----|----|----|----|
| M1 [`cov_model()`](https://albertobergamo.github.io/riskbench/reference/cov_model.md) | 14 | 14 | commit 566861d |
| M2 VaR, ES, [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md) | 13 | 13 | commit 8738acd |
| M3 [`backtest_var()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md), [`basel_zone()`](https://albertobergamo.github.io/riskbench/reference/backtest_var.md) | 14 | 14 | commit f793f8a |
| M4 [`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md), [`ucits_compliance()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md) | 28 | 28 | tools/mutate_m4.R on R/ucits.R at 898b826 (13 on the code before the O7 fix, 15 on the fix), plus 4 equivalent, see below |
| M5 [`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md) | 19 | 19 | commit 15d8181; 11 numeric mutants pretested in Python (tools/fixtures/pretest_m5.py) |
| M6 vignette, README | – | – | no new code |
| M7 audit fixes | 10 | 10 | commit c0d0c24 |
| O1 coverage tests | 2 | 2 | this commit (plus 1 equivalent, see below) |
| **Total** | **100** | **100** |  |

Two mutants were declared equivalent in advance and are not counted: in
M5, a non-strict exception indicator in the quantile loss changes
nothing, because u_t = realised_t + var_t = 0 at a tie (the Python
pretest confirmed it); in O1, deleting the infeasible-root check in
[`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
(R/ucits.R:66) changes nothing, because with no incumbent the same error
is raised after the loop (the run confirmed it: it survived).

The original M4 mutant set (11 mutants, M4 code review) was not
recorded; the set in tools/mutate_m4.R (3 December 2026) replaces it.
Declared equivalent in advance: E1, the pre-check at R/ucits.R:251 (the
largest attainable total at line 263 is never above it, so line 263
rejects every node line 251 rejects); E2, the free issuer a queued node
branches on (line 109; both children together cover the node’s subtree).
Declared equivalent after the run: O2 (line 104) and O4 (line 133). The
queue pops its minimum (line 92 `k <- which.min(q_f)`), and an accepted
node’s `f` is the objective of its own relaxation point (lines 267,
293), which line 112 has just found feasible. So at the first acceptance
every queued bound is \>= best_f, line 104 skips every later node for
both the original and O2 (best_f \> 0), and no child is created after it
(line 115 [`next`](https://rdrr.io/r/base/Control.html)), so line 133
only ever compares with best_f = Inf, where O4 is identical.

## 3. Coverage (covr, test suite)

| File             | Coverage    |
|------------------|-------------|
| R/backtest.R     | 100.00%     |
| R/report.R       | 100.00%     |
| R/var.R          | 100.00%     |
| R/var_forecast.R | 100.00%     |
| R/ucits.R        | 100.00%     |
| R/cov_model.R    | 100.00%     |
| **Total**        | **100.00%** |

At M7 three lines on error or degenerate paths were uncovered; the O1
tests cover them (test-cov-model T10, test-ucits U10 and U11): -
R/cov_model.R:105, the `"lw_identity"` early return when the demeaned
sample covariance is exactly m I (d2 = 0). - R/ucits.R:66, an infeasible
root relaxation (for example fewer than 10 issuers, so the 10% caps sum
to less than 1). The infeasible fixture case is detected deeper in the
tree (“no incumbent”), not at the root. - R/ucits.R:167, non-finite
`single`, `max` or `aggregate`.

## 4. Claims against evidence

| \# | Where | Claim | Evidence | Status |
|----|----|----|----|----|
| C1 | DESCRIPTION, README | Five covariance models | test-cov-model T1-T9; cov_models.json from the study’s references within 1e-10; oracles scikit-learn `ledoit_wolf` and the authors’ covCor (DESIGN M1) | holds |
| C2 | DESCRIPTION, README | Parametric (normal) and historical VaR and ES | test-var U1, U2, U9; var_models.json; quantile_edges.json (exact rational arithmetic) | holds |
| C3 | DESCRIPTION, README, vignette | Rolling one-step-ahead forecasts without look-ahead | test-var-forecast U3 (fixtures), U4 (perturbing row t leaves forecasts up to t unchanged) | holds |
| C4 | DESCRIPTION, README | Kupiec and Christoffersen tests, exact and Monte Carlo p-values | test-backtest B1 (1e-9), B2 (within 4 SE of 200,000-draw references), B3, B9 (block Monte Carlo identical to M3) | holds |
| C5 | DESCRIPTION, README, vignette | CESR/10-788: more than 4 exceptions in 250 days at 99% | B1, B6. Source: CESR guidelines, Box 17 point 6 (text on the ESMA site): senior management and, where applicable, the competent authority are informed at least quarterly when overshootings exceed 4 at 99% over the most recent 250 business days | holds; see O4 |
| C6 | DESCRIPTION, README, vignette | Basel traffic-light zones and plus factors | B6. Source: BCBS (1996); the same addends appear in CRR Art. 366, Table 1 | holds |
| C7 | DESCRIPTION, README | Minimum-variance portfolio under the UCITS 5/10/40 issuer limits (README: branch-and-bound global optimum; optimality checked against full enumeration) | test-ucits U1 (weights 1e-8, objectives 1e-10): the 14 fixture cases (13 feasible, 1 infeasible), expected values from tools/fixtures/ucits_ref.py, which shared the O7 defect until f24c679, so not an independent check; U4 (in-R brute force, one quadprog QP per large-issuer set, a set whose QP errors is skipped): 4 synthetic instances with 8-10 issuers and thresholds 0.15/0.25/0.50, 2 binding, none of them a fixture case or exactly tight; reference against brute force and SCIP (DESIGN M4, “16-18 issuers, with per-asset caps”): the instances, scripts and outputs are not in the repo, so which cases they covered is not determinable from the repo; post-condition U9(iii), U15 | held after fix, verified against enumeration on 1,628 instances (tools/validate_ucits_gmv.R: tight single-asset N = 16, 19, 24 x 300 seeds against the closed-form vertex optimum; tight multi-asset N = 16 x 100, near-tight N = 18 with slack 1e-12 to 1e-6 x 200, slack N = 20 x 20, 8 enumerable fixture cases against tools/oracle_ucits_gmv.R; 100 sigma perturbations of 1e-12 without a support change); see O7 |
| C8 | DESCRIPTION, README, vignette | Validation report ranking models by quantile loss | test-report V1-V7; report.json; quantile loss checked against the max-form pinball loss (Gneiting 2011) | holds |
| C9 | README | How the numbers are checked (fixtures, oracles, mutation testing, clean check) | sections 1-2 of this file | holds |
| C10 | README, vignette, DESIGN §2 | Defaults follow market convention (EWMA lambda 0.94, one-day 99% VaR) | [`var_forecast()`](https://albertobergamo.github.io/riskbench/reference/var_forecast.md) defaults `method = "ewma"`, `lambda = 0.94`, `level = 0.99`, horizon 1 | holds |
| C11 | README, vignette, DESIGN §2 | In the author’s pre-registered weekly study, Ledoit-Wolf constant correlation gave better-calibrated VaR than an EWMA baseline on a capped minimum-variance portfolio, with no gain on equal weights | Locked analysis on branch thesis-mark2.0 (PREREG_H2 locked a626da8/56c3032; test 42c7277): established on QLIKE; 99% exceptions 8.2% (EWMA baseline) and 2.2% (Ledoit-Wolf) against 1% expected; no gain on the equal-weight portfolio. For the 2025-26 replication only its pre-registration is claimed, not its outcome. The working paper is “in preparation” | holds; wording revised at M7 (F2) |
| C12 | README, vignette | No claim about daily regulatory VaR | no such statement in DESCRIPTION, README, vignette or help pages | holds |
| C13 | vignette | G1-G4 (which models breach CESR; the lowest quantile loss does not breach; GMV compliant; GMV in-sample VaR at most equal weights) | [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) in hidden chunks, run on every build; seed 2 is the first in 1..50 that passes | holds |
| C14 | vignette | Kupiec p-value exact binomial; Christoffersen p-values Monte Carlo | R/backtest.R; DESIGN M3 | holds; corrected at M6 review (F5) |
| C15 | help `var_historical` | Explicit type-1 order statistic; `stats::quantile(type = 1)` can return x\_(k+1) | test-var U9; R 4.5.2 returns rank k+1 at all 4 edge points (F1) | holds |
| C16 | help `backtest_var` | A supplied `level` overrides `attr(x, "level")` | B5 | holds |

## 5. Findings during review

- F1 Historical VaR depended on how `stats::quantile(type = 1)` rounds n
  p. On R 4.5.2 it returns x\_(k+1) at n = 100 and 200 (level 0.93), 600
  (0.915) and 750 (0.916). With levels of three decimals in \[0.900,
  0.999\] and n \<= 5000, 88 (level, n) pairs are affected; none at the
  standard levels 0.9, 0.95, 0.975, 0.99, 0.995, 0.999. Fixed with an
  explicit order statistic. The M2 fixtures are unchanged and still
  match.
- F2 DESIGN §2, README and the vignette said “evidence behind the
  defaults: the pre-registered study”, but the study favours Ledoit-Wolf
  constant correlation while the default is EWMA, and the working paper
  is not public. Reworded (C10, C11).
- F3 The M3 Monte Carlo allocated an n x n_sim matrix (about 200 MB for
  ten daily years). Now computed in blocks with identical draws and
  identical results (B9).
- F4 The node limit, the no-free-issuer numerical failure and the
  post-condition of
  [`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
  were untested. Now tested with mocked bindings (U9).
- F5 Vignette: the Kupiec p-value was described as Monte Carlo (fixed at
  M6 review); the variable `T` masked `TRUE` (renamed `n_obs`).
- F6
  [`validation_report()`](https://albertobergamo.github.io/riskbench/reference/validation_report.md)
  accepted unnamed or duplicated elements inside a model (the first
  duplicate won silently). Now rejected (V6).
- F7 Reviewer’s own errors: the M4 prompt suggested brute-force
  thresholds 0.08/0.15/0.40, which are infeasible with 8-10 issuers (the
  implementer used 0.15/0.25/0.50); the M6 prompt forbade changes to
  man/ although `devtools::document()` regenerates riskbench-package.Rd
  from DESCRIPTION.

## 6. Open items

- O1 Tests for the three uncovered lines (section 3): closed.
- O2 ucitsfolio (separate package) also calls
  `stats::quantile(type = 1)` and is exposed to F1: closed in ucitsfolio
  0.2.1 (commit c217aab: explicit type-1 order statistic, edge cases in
  tests/testthat/test-metrics.R, R CMD check 0/0/0).
- O3 The daily regulatory VaR study (Phase 2) comes before any daily
  claim.
- O4 No new field. CESR/10-788 Box 18 point 5 requires a model review
  when the percentage of overshootings “appears to be too high”, not
  when the count is zero. Explanatory text 60 lets the competent
  authority act where the number of overshootings “is not in line with
  the confidence interval”; the measures it names (stricter criteria,
  scaling VaR up, disallowing the model) address too many overshootings.
  The count 0 stays visible. Zero exceptions in 250 days at 99% give
  LR_uc = 5.03 (asymptotic p = 0.025, exact p = 0.095); the package
  reports both p-values and applies no cutoff. `cesr$breach` stays
  `count > 4` (Box 18 point 6).
- O5 The check ran without the PDF manual; run `R CMD check` with the
  manual (needs LaTeX) before any CRAN submission.
- O6 Publication: public repository
  <https://github.com/albertobergamo/riskbench> from 26 November 2026;
  README installs with `remotes::install_github()`. Closed.
- O7
  [`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
  missed the optimum on exactly tight 5/10/40 budgets. Found by the
  enumeration oracle tools/oracle_ucits_gmv.R: on fixture
  `tight_16issuers_0` the package (and the fixture) gave {I2, I4, I5,
  I11} at 3.04754103230776e-05, the optimum is {I2, I3, I5, I11} at
  2.98745103237365e-05. Cause: at nodes whose largest attainable total
  weight is exactly 1,
  [`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
  rejected the relaxation (“constraints are inconsistent”, SLACK =
  1e-11) and the `tryCatch` returned NULL, which the branching loop
  treated as infeasible, so the optimal child was dropped (30 of 200
  random tight 16-issuer instances were wrong). Fix (R/ucits.R only):
  exact feasibility test from the largest attainable total; nodes whose
  exposures that total determines are solved with equalities and no
  slack; other failures are retried once with the constraints widened to
  1e-10; a non-leaf node that still fails is queued at its parent’s
  bound, a leaf raises an error. Tests U1 (fixture corrected from the
  oracle), U12-U14. Validation (tools/validate_ucits_gmv.R), 0 failures
  (support mismatch or relative gap \> 1e-8): tight single-asset N = 16,
  19, 24 (300 seeds each, closed form, largest gap 9.1e-10); tight
  multi-asset N = 16 (100); near-tight N = 18 with slack 1e-12, 1e-10,
  1e-8, 1e-6 (50 each); slack N = 20 (20); 100 relative 1e-12
  perturbations of sigma on `tight_16issuers_0` (support never flips);
  the 8 enumerable fixture cases. Closed. Why the old C7 checks missed
  it: U1 compared the package with fixtures from
  tools/fixtures/ucits_ref.py, whose `_node` had the same defect (lines
  41-42: a quadprog error returns None; line 85: None is not queued), so
  package and fixture agreed by sharing the bug; U4’s brute force
  covered 4 non-tight synthetic instances, not `tight_16issuers_0`;
  whether the pre-generation brute-force and SCIP checks (DESIGN M4)
  included `tight_16issuers_0` is not determinable from the repo. Now:
  the reference retries (f24c679), the oracle raises instead of dropping
  a candidate, U12 and U17 test exactly tight budgets against closed
  forms, U14 and U17-U20 test every failure path, and tools/mutate_m4.R
  reproduces the mutant table. Not verified against the oracle (budget
  slack, no zero-volume nodes; not proven): the 6 fixture cases with
  more than 1e6 candidate issuer sets, singleton_n32_0 to
  singleton_n32_3 (sum of C(32, k), k \<= 7: 4.5e6 each), nonbinding_n30
  (C(30, k), k \<= 7: 2.8e6) and custom_thresholds_n30 (C(30, k), k \<=
  8: 8.7e6). On every node the solver evaluates for them the largest
  attainable total is \>= 1.35 and no node QP fails (measured 3 December
  2026).

## 7. Showcase v0.2: case study, website, README (S1-S4)

- Order of work, in the public git history: design 262adc2 (before any
  download), data and one clarification f93cd33 (forecast start on the
  first trading day of 2007, decided after inspecting only the dates),
  Python reference results bb593d8, R results and article bb87e1d.
- Data: data-raw/PROVENANCE.md (URLs, zip and csv sha256, release
  202609, no asset dropped). Every stored value equals the published
  percent divided by 100 exactly (checked cell by cell). Returns in US
  dollars for Europe (French’s description of the developed-market
  portfolios).
- R against Python: tools/case_study_run.R compares 6378 quantities with
  tests/testthat/fixtures/case_study.json; all equal within the DESIGN
  tolerances; a perturbed fixture is rejected (test of the test).
  Excluded: the 38 branch-and- bound node counts (solver search paths
  differ; the weights agree within 1e-8; not published). The Monte Carlo
  p-values in the article come from the package (validated at M3, M5,
  M7) and are not recomputed by the reference.
- No R code changed in S1-S4: tests, coverage and the mutant table of
  sections 1-3 are unchanged; check 0/0/0.

| \# | Where | Claim | Evidence | Status |
|----|----|----|----|----|
| C17 | README | In all four runs every model has more 99% exceptions than expected and EWMA ranks first by quantile loss | fixture: 24 of 24 summaries above expected; qloss ranking first = ewma in 4 of 4 runs; article guards H1, H2 | holds |
| C18 | README | EWMA spends the most days above the CESR limit: 70-74% of days, against 33-43% for historical simulation | fixture rolling shares: ewma 0.700, 0.731, 0.738, 0.740; historical 0.333, 0.370, 0.388, 0.425; guards H3, H4 | holds |
| C19 | README, article | The design was committed before the data were downloaded | commits 262adc2 (design) and f93cd33 (data), pushed in that order on 26 November 2026 | holds |
| C20 | article | H1-H6 (exceptions above expected and Kupiec p \< 0.05 everywhere; ewma best qloss; ewma largest and historical smallest CESR share; UCITS variant lower volatility; ewma fewer GFC exceptions than sample) | [`stopifnot()`](https://rdrr.io/r/base/stopifnot.html) in hidden chunks, run on every build of the site | holds |
| C21 | article | “One reading of F4”: EWMA (lambda 0.94) has a half-life of about 11 trading days | ln 0.5 / ln 0.94 = 11.2; the mechanism is labelled as an interpretation “not tested here” | holds as labelled |

Closed (cosmetic): F4 label overlap, fixed in PR \#1 (labels placed by
hand, legend order fixed). Open (cosmetic): the site also publishes
AGENTS.md and DESIGN.md as pages (not linked in the navbar); both are
public in the repository anyway.

## 8. Reproduction

- Fixtures: `python tools/fixtures/gen_m5_report.py <repo> <out>`,
  `python tools/fixtures/gen_m7_quantile.py <out>` (Python 3.13, numpy
  2.5.5, scipy 1.18.1, scikit-learn 1.9.1); earlier generators need the
  Tesi_Trading references. `python tools/fixtures/gen_m4_ucits.py <out>`
  (regenerated 3 December 2026 with Python 3.13.2, numpy 2.5.5, quadprog
  0.1.14, after the 1e-10 retry was added to
  tools/fixtures/ucits_ref.py; against the previous file every case
  keeps its support, weights within 5.1e-16 and objectives within
  2.7e-15 relative, except tight_16issuers_0, now the oracle optimum).
  `sha256_generator` hashes gen_m4_ucits.py, `sha256_reference` hashes
  ucits_ref.py. Each fixture records the sha256 of its generator.
- Check:
  `_R_CHECK_SYSTEM_CLOCK_=0 Rscript -e 'devtools::document(); devtools::test(); devtools::check(document = FALSE, error_on = "warning")'`.
- Coverage:
  `Rscript -e 'print(covr::package_coverage(), group = "filename")'`.
