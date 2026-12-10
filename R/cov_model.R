#' Covariance models
#'
#' Estimates an N x N covariance matrix from a T x N matrix of returns.
#'
#' @param returns A numeric T x N matrix of returns (rows = periods, row T the
#'   most recent), without `NA`, `NaN` or infinite values. Needs T >= 2, and
#'   N >= 2 for `"lw_identity"`, `"lw_cc"` and `"rmt_clip"`.
#' @param method One of
#'   * `"sample"`: the sample covariance, [stats::cov()] (denominator T - 1);
#'   * `"ewma"`: exponentially weighted covariance in the RiskMetrics style,
#'     with weights proportional to `lambda^(T - t)` normalised to sum to one,
#'     weighted mean and weighted demeaned cross-products;
#'   * `"lw_identity"`: Ledoit and Wolf (2004a) analytic shrinkage towards a
#'     scaled identity, computed on the 1/T-normalised demeaned covariance;
#'   * `"lw_cc"`: Ledoit and Wolf (2004b) analytic shrinkage towards the
#'     constant-correlation target, as in the authors' `covCor` with
#'     demeaning (effective sample size T - 1), intensity clamped to
#'     \[0, 1\]; if the target equals the sample covariance the intensity is 1;
#'   * `"rmt_clip"`: random-matrix eigenvalue clipping (Laloux et al., 1999):
#'     eigenvalues of the sample correlation at or below
#'     `(1 + sqrt(N / T))^2` are replaced by their mean, the matrix is rebuilt,
#'     rescaled to unit diagonal and mapped back with the sample standard
#'     deviations.
#' @param lambda Decay factor in (0, 1), used only by `"ewma"`.
#' @param ridge A single finite number >= 0. `ridge * diag(N)` is added to the
#'   result of every method.
#' @return A symmetric N x N matrix with dimnames taken from
#'   `colnames(returns)`. Attributes: `"method"`; `"shrinkage"` (the intensity
#'   delta) for `"lw_identity"` and `"lw_cc"`; `"lambda"` for `"ewma"`.
#' @references
#' Ledoit, O. and Wolf, M. (2004a). A well-conditioned estimator for
#' large-dimensional covariance matrices. *Journal of Multivariate Analysis*,
#' 88(2), 365-411. \doi{10.1016/S0047-259X(03)00096-4}
#'
#' Ledoit, O. and Wolf, M. (2004b). Honey, I shrunk the sample covariance
#' matrix. *Journal of Portfolio Management*, 30(4), 110-119. \doi{10.3905/jpm.2004.110}
#'
#' Laloux, L., Cizeau, P., Bouchaud, J.-P. and Potters, M. (1999). Noise
#' dressing of financial correlation matrices. *Physical Review Letters*,
#' 83(7), 1467-1470. \doi{10.1103/PhysRevLett.83.1467}
#' @examples
#' set.seed(1)
#' r <- matrix(rnorm(60 * 5, sd = 0.01), 60, 5,
#'             dimnames = list(NULL, paste0("A", 1:5)))
#' s <- cov_model(r, "lw_cc")
#' attr(s, "shrinkage")
#' cov_model(r, "ewma", lambda = 0.97, ridge = 1e-8)
#' @export
cov_model <- function(returns,
                      method = c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip"),
                      lambda = 0.94, ridge = 0) {
  method <- match.arg(method)
  if (!is.matrix(returns) || !is.numeric(returns))
    stop("returns must be a numeric matrix (T x N)", call. = FALSE)
  if (anyNA(returns) || !all(is.finite(returns)))
    stop("returns must not contain NA, NaN or infinite values", call. = FALSE)
  if (nrow(returns) < 2) stop("returns needs at least 2 rows", call. = FALSE)
  if (method %in% c("lw_identity", "lw_cc", "rmt_clip") && ncol(returns) < 2)
    stop("method '", method, "' needs returns with at least 2 columns", call. = FALSE)
  if (method == "ewma" &&
      (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) ||
       lambda <= 0 || lambda >= 1))
    stop("lambda must be a single number in (0, 1)", call. = FALSE)
  if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) || ridge < 0)
    stop("ridge must be a single finite number >= 0", call. = FALSE)
  if (method %in% c("lw_cc", "rmt_clip") && any(apply(returns, 2, stats::var) == 0))
    stop("returns has a zero-variance column, which method '", method,
         "' does not allow", call. = FALSE)

  res <- switch(method,
    sample      = list(cov = cov_sample(returns)),
    ewma        = list(cov = cov_ewma(returns, lambda)),
    lw_identity = cov_lw_identity(returns),
    lw_cc       = cov_lw_cc(returns),
    rmt_clip    = list(cov = cov_rmt_clip_m1(returns)))
  out <- res$cov + ridge * diag(ncol(returns))
  out <- (out + t(out)) / 2
  if (!is.null(colnames(returns)))
    dimnames(out) <- list(colnames(returns), colnames(returns))
  attr(out, "method") <- method
  if (!is.null(res$delta)) attr(out, "shrinkage") <- res$delta
  if (method == "ewma") attr(out, "lambda") <- lambda
  out
}

cov_sample <- function(x) {
  unname(stats::cov(x))
}

cov_ewma <- function(x, lambda) {
  n_obs <- nrow(x)
  w <- (1 - lambda) * lambda^(n_obs - seq_len(n_obs))
  w <- w / sum(w)
  mu <- colSums(w * x)
  xc <- sweep(x, 2, mu)
  crossprod(w * xc, xc)
}

cov_lw_identity <- function(x) {
  n_obs <- nrow(x); p <- ncol(x)
  x <- sweep(x, 2, colMeans(x))
  s <- crossprod(x) / n_obs
  m <- sum(diag(s)) / p
  d2 <- sum((s - m * diag(p))^2) / p
  if (d2 == 0) return(list(cov = s, delta = 0))
  # b2bar = T^-2 sum_t ||x_t x_t' - s||_F^2 / p
  xsx <- rowSums((x %*% s) * x)
  fro <- rowSums(x^2)^2 - 2 * xsx + sum(s^2)
  b2bar <- sum(fro) / n_obs^2 / p
  b2 <- min(b2bar, d2)
  delta <- b2 / d2
  list(cov = delta * m * diag(p) + (1 - delta) * s, delta = delta)
}

cov_lw_cc <- function(x) {
  n_obs <- nrow(x); p <- ncol(x)
  x <- sweep(x, 2, colMeans(x))
  n <- n_obs - 1
  s <- crossprod(x) / n
  v <- diag(s)
  sv <- sqrt(v)
  rbar <- (sum(s / outer(sv, sv)) - p) / (p * (p - 1))
  target <- rbar * outer(sv, sv)
  diag(target) <- v
  y <- x^2
  phi_mat <- crossprod(y) / n - 2 * crossprod(x) * s / n + s^2
  phi <- sum(phi_mat)
  term1 <- crossprod(x^3, x) / n
  term2 <- v * s            # v_i * s_ij (row-wise recycling)
  theta_mat <- term1 - term2
  diag(theta_mat) <- 0
  rho <- sum(diag(phi_mat)) + rbar * sum(outer(1 / sv, sv) * theta_mat)
  gamma <- sum((s - target)^2)
  delta <- if (gamma == 0) 1 else max(0, min(1, (phi - rho) / gamma / n))
  list(cov = delta * target + (1 - delta) * s, delta = delta)
}

cov_rmt_clip_m1 <- function(x) {
  n_obs <- nrow(x); p <- ncol(x)
  sds <- apply(x, 2, stats::sd)
  e <- eigen(stats::cor(x), symmetric = TRUE)
  edge <- (1 + sqrt(p / n_obs))^2
  vals <- e$values
  low <- vals <= edge
  if (any(low)) vals[low] <- mean(vals[low])
  cc <- e$vectors %*% (vals * t(e$vectors))
  d <- sqrt(diag(cc))
  cc <- cc / outer(d, d)
  cc * outer(sds, sds)
}
