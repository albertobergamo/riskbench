# Minimum-variance portfolio under the UCITS 5/10/40 rule

`ucits_gmv()` solves, at issuer level, `min w' sigma w` subject to
`sum(w) = 1`, `0 <= w_i <= upper_i`, issuer exposures
`e_g = sum_{i in g} w_i <= max` and
`sum(e_g : e_g > single) <= aggregate`. `ucits_compliance()` checks a
given weight vector against the same rules.

## Usage

``` r
ucits_gmv(
  sigma,
  issuers = NULL,
  upper = 1,
  single = 0.05,
  max = 0.1,
  aggregate = 0.4
)

ucits_compliance(
  weights,
  issuers = NULL,
  single = 0.05,
  max = 0.1,
  aggregate = 0.4,
  tol = 1e-09
)
```

## Arguments

- sigma:

  A finite, symmetric (within 1e-12 relative), positive definite
  covariance matrix. Use `cov_model(..., ridge = )` to regularise.

- issuers:

  `NULL` (each asset is its own issuer) or a vector of length
  `nrow(sigma)` without `NA`, compared as character.

- upper:

  A single number or a vector of length `nrow(sigma)`, each in (0, 1\]:
  per-asset upper bounds.

- single, max, aggregate:

  The thresholds, with `0 < single < max <= 1` and `0 < aggregate <= 1`.
  An exposure is *large* when it exceeds `single`.

- weights:

  A finite numeric vector of portfolio weights.

- tol:

  Tolerance for the large-exposure, cap, sign and budget checks.

## Value

`ucits_gmv()` returns the weight vector (named by `colnames(sigma)`)
with attributes `exposures` (named by issuer, in order of first
appearance), `large_share`, `objective` (`w' sigma w` on the unscaled
`sigma`), `nodes` (nodes taken from the queue) and `binding` (`TRUE`
when the capped minimum-variance portfolio, i.e. without the aggregate
rule, violates the aggregate rule). It stops with an error when no
portfolio satisfies the constraints, or when a node QP fails twice at a
leaf of the search tree. `ucits_compliance()` returns a list with
`exposures` (named), `large_share` (sum of exposures above
`single + tol`), `max_exposure` and `compliant`.

## Details

The solver is a best-first branch and bound over the issuers that may
exceed `single`. Every node is a convex quadratic programme solved with
[`quadprog::solve.QP()`](https://rdrr.io/pkg/quadprog/man/solve.QP.html)
on `sigma / mean(diag(sigma))`: issuers that are still undecided enter
the aggregate constraint through `s_g >= e_g - single`, `s_g >= 0`, a
valid relaxation. A node whose solution satisfies the rule is an
incumbent; otherwise the undecided issuer with the largest exposure
above `single` is branched on (large, then small). The final weights
solve the exact quadratic programme on the support found. The constants
are `TOL = 1e-9`, `SLACK = 1e-11` (node relaxations only), `EPS = 1e-10`
(curvature of the `s` variables) and `MAX_NODES = 200000`.

A node is infeasible exactly when its largest attainable total weight is
below 1 (tolerance 1e-12). When that total equals 1 and determines the
exposures (e.g. 16 issuers: four at 10% and twelve at 5%), only the
within-issuer allocation is solved, with equalities and no slack. Any
other failed node QP is retried once with the constraints widened to
`1e-10`; a node that still fails is queued at its parent's bound, or, if
it is a leaf, reported with an error. No node is dropped silently. The
result is the branch-and-bound global optimum; checked against full
enumeration on the instances in tools/validate_ucits_gmv.R.

## Examples

``` r
set.seed(1)
x <- matrix(rnorm(300 * 24, sd = 0.01), 300, 24)
sigma <- cov_model(x, "sample", ridge = 1e-6)
issuers <- rep(1:20, length.out = 24)
w <- ucits_gmv(sigma, issuers)
attr(w, "large_share")
#> [1] 0.4
ucits_compliance(w, issuers)$compliant
#> [1] TRUE
ucits_compliance(c(0.5, 0.5), c("a", "b"))$compliant
#> [1] FALSE
```
