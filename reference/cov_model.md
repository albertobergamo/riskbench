# Covariance models

Estimates an N x N covariance matrix from a T x N matrix of returns.

## Usage

``` r
cov_model(
  returns,
  method = c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip"),
  lambda = 0.94,
  ridge = 0
)
```

## Arguments

- returns:

  A numeric T x N matrix of returns (rows = periods, row T the most
  recent), without `NA`, `NaN` or infinite values. Needs T \>= 2, and N
  \>= 2 for `"lw_identity"`, `"lw_cc"` and `"rmt_clip"`.

- method:

  One of

  - `"sample"`: the sample covariance,
    [`stats::cov()`](https://rdrr.io/r/stats/cor.html) (denominator T -
    1);

  - `"ewma"`: exponentially weighted covariance in the RiskMetrics
    style, with weights proportional to `lambda^(T - t)` normalised to
    sum to one, weighted mean and weighted demeaned cross-products;

  - `"lw_identity"`: Ledoit and Wolf (2004a) analytic shrinkage towards
    a scaled identity, computed on the 1/T-normalised demeaned
    covariance;

  - `"lw_cc"`: Ledoit and Wolf (2004b) analytic shrinkage towards the
    constant-correlation target, as in the authors' `covCor` with
    demeaning (effective sample size T - 1), intensity clamped to \[0,
    1\]; if the target equals the sample covariance the intensity is 1;

  - `"rmt_clip"`: random-matrix eigenvalue clipping (Laloux et al.,
    1999): eigenvalues of the sample correlation at or below
    `(1 + sqrt(N / T))^2` are replaced by their mean, the matrix is
    rebuilt, rescaled to unit diagonal and mapped back with the sample
    standard deviations.

- lambda:

  Decay factor in (0, 1), used only by `"ewma"`.

- ridge:

  A single finite number \>= 0. `ridge * diag(N)` is added to the result
  of every method.

## Value

A symmetric N x N matrix with dimnames taken from `colnames(returns)`.
Attributes: `"method"`; `"shrinkage"` (the intensity delta) for
`"lw_identity"` and `"lw_cc"`; `"lambda"` for `"ewma"`.

## References

Ledoit, O. and Wolf, M. (2004a). A well-conditioned estimator for
large-dimensional covariance matrices. *Journal of Multivariate
Analysis*, 88(2), 365-411.
[doi:10.1016/S0047-259X(03)00096-4](https://doi.org/10.1016/S0047-259X%2803%2900096-4)

Ledoit, O. and Wolf, M. (2004b). Honey, I shrunk the sample covariance
matrix. *Journal of Portfolio Management*, 30(4), 110-119.
[doi:10.3905/jpm.2004.110](https://doi.org/10.3905/jpm.2004.110)

Laloux, L., Cizeau, P., Bouchaud, J.-P. and Potters, M. (1999). Noise
dressing of financial correlation matrices. *Physical Review Letters*,
83(7), 1467-1470.
[doi:10.1103/PhysRevLett.83.1467](https://doi.org/10.1103/PhysRevLett.83.1467)

## Examples

``` r
set.seed(1)
r <- matrix(rnorm(60 * 5, sd = 0.01), 60, 5,
            dimnames = list(NULL, paste0("A", 1:5)))
s <- cov_model(r, "lw_cc")
attr(s, "shrinkage")
#> [1] 0.9120301
cov_model(r, "ewma", lambda = 0.97, ridge = 1e-8)
#>               A1            A2            A3            A4            A5
#> A1  7.029846e-05  2.422216e-07 -5.025725e-06 -3.458331e-06  1.562612e-05
#> A2  2.422216e-07  7.193398e-05 -7.105118e-06  1.395006e-05  1.125175e-05
#> A3 -5.025725e-06 -7.105118e-06  1.126387e-04  9.756538e-07 -1.196132e-05
#> A4 -3.458331e-06  1.395006e-05  9.756538e-07  1.090096e-04 -3.004932e-05
#> A5  1.562612e-05  1.125175e-05 -1.196132e-05 -3.004932e-05  9.005153e-05
#> attr(,"method")
#> [1] "ewma"
#> attr(,"lambda")
#> [1] 0.97
```
