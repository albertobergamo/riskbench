# Changelog

## riskbench 0.2.3

- README links to files outside the package (LICENSE.md, AUDIT.md) now
  point to GitHub.

## riskbench 0.2.2

- Method references with DOIs in DESCRIPTION and the help pages.

## riskbench 0.2.1

- [`ucits_gmv()`](https://albertobergamo.github.io/riskbench/reference/ucits_gmv.md)
  now returns the global optimum on exactly tight 5/10/40 budgets (for
  example 16 issuers, where four exposures at 10% and twelve at 5% are
  the only feasible pattern). Node relaxations that
  [`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
  rejected as inconsistent were treated as infeasible and dropped, so
  the result could be suboptimal; the fixture case `tight_16issuers_0`
  had recorded such a result and now holds the enumeration optimum.
  Nodes with fixed exposures are solved with equalities; other failed
  node QPs are retried, queued at the parent’s bound or, at a leaf,
  reported with an error. Checked against full enumeration on 1,328
  instances with tools/validate_ucits_gmv.R (oracle
  tools/oracle_ucits_gmv.R).
- AUDIT.md O4: no new field. CESR/10-788 Box 18 point 5 requires a model
  review when overshootings appear too high, not at a count of zero.
  Explanatory text 60 is the ground for authority measures aimed at too
  many overshootings. `cesr$breach` stays count \> 4 (Box 18 point 6).
- Case study figure F4: each label has a fixed nudge and alignment, so
  names no longer sit on each other or get clipped at the panel edge.
- A second CI workflow, R-CMD-check-manual.yaml, runs R CMD check
  –as-cran with the PDF manual.
- Test coverage re-measured with covr 4.1.0: 100%, with two tests for
  branches that covr 4 counts separately.

## riskbench 0.2.0

- Case study on daily data from the Kenneth R. French Data Library (US
  30 industries, Europe 25 size/value portfolios, 2007-2025): article
  “Case study: three crises and the CESR rule”, data in inst/extdata,
  reference results in tests/testthat/fixtures/case_study.json.
- pkgdown website and continuous integration (R-CMD-check on macOS,
  Windows and Ubuntu).

## riskbench 0.1.0

First release.

- M1: cov_model() with five methods
- M2: var_parametric(), es_parametric(), var_historical(),
  es_historical(), var_forecast()
- M3: backtest_var() (Kupiec exact and asymptotic, Christoffersen with
  Monte Carlo p-values, CESR 4/250, Basel zones) and basel_zone()
- M4: ucits_gmv() (exact issuer-level minimum-variance portfolio under
  the UCITS 5/10/40 rule, branch and bound) and ucits_compliance()
- M5: validation_report() (forecasts, backtests, CESR/Basel and
  quantile-loss ranking for a set of models)
- Vignette “A VaR challenger in practice”
- M7 audit: var_historical() uses an explicit type-1 order statistic
  (independent of the R version at near-integer n \* p); Monte Carlo
  backtests run in blocks (identical results, bounded memory);
  validation_report() rejects unnamed or duplicated model elements; the
  documentation of defaults and evidence is corrected.
- Published at <https://github.com/albertobergamo/riskbench>; the GPL-3
  licence text is in LICENSE.md.
