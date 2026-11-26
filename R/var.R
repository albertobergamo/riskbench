#' Value-at-Risk and Expected Shortfall
#'
#' Parametric (normal) and historical VaR and ES. Losses are positive numbers:
#' a VaR of 0.02 means a loss of 2% of portfolio value.
#'
#' Assumptions of the parametric functions: portfolio returns are normal with
#' covariance `sigma` and mean `horizon * mu`; the horizon is handled by
#' square-root-of-time scaling of the standard deviation (and linear scaling of
#' the mean); `mu = NULL` means a zero mean. With `z = qnorm(level)` and
#' `sigma_p = sqrt(w' sigma w)`:
#'
#' * VaR = `z * sigma_p * sqrt(horizon) - horizon * w'mu`;
#' * ES = `sigma_p * sqrt(horizon) * dnorm(z) / (1 - level) - horizon * w'mu`.
#'
#' A portfolio variance that is negative by more than
#' `1e-12 * max(abs(sigma))` is an error; a smaller negative value (rounding)
#' is set to zero.
#'
#' The historical functions use the empirical distribution of `returns`.
#' With `p = round(1 - level, 12)` and `x_(1) <= ... <= x_(n)` the sorted
#' returns, VaR is `-x_(k)` with `k = max(1, ceiling(n * p - 1e-9))`: the
#' type-1 quantile (no interpolation) in exact decimal arithmetic. It is
#' computed explicitly because `stats::quantile(type = 1)` can return
#' `x_(k + 1)` when the floating-point product `n * p` lies just above an
#' integer (for example `n = 100`, `level = 0.93`). ES is minus the mean of the
#' returns at or below `x_(k)`.
#'
#' @param sigma A finite, symmetric (within `1e-12` relative) numeric N x N
#'   covariance matrix of the asset returns over one period.
#' @param weights A finite numeric vector of length N.
#' @param level Confidence level: a single number in (0.5, 1) for the parametric
#'   functions, in (0, 1) for the historical ones.
#' @param horizon A single finite number > 0, in the periods of `sigma`.
#' @param mu `NULL` (zero mean) or a finite numeric vector of length N with the
#'   one-period mean returns.
#' @param returns A non-empty, finite numeric vector of portfolio returns.
#' @return A single number (a positive value denotes a loss).
#' @examples
#' sigma <- matrix(c(4e-4, 1e-4, 1e-4, 9e-4), 2)
#' w <- c(0.6, 0.4)
#' var_parametric(sigma, w, level = 0.99)
#' es_parametric(sigma, w, level = 0.99, horizon = 10)
#'
#' set.seed(1)
#' r <- rnorm(500, sd = 0.01)
#' var_historical(r, level = 0.95)
#' es_historical(r, level = 0.95)
#' @export
var_parametric <- function(sigma, weights, level = 0.99, horizon = 1, mu = NULL) {
  p <- check_parametric_args(sigma, weights, level, horizon, mu)
  stats::qnorm(level) * p$sd * sqrt(horizon) - horizon * p$mean
}

#' @rdname var_parametric
#' @export
es_parametric <- function(sigma, weights, level = 0.99, horizon = 1, mu = NULL) {
  p <- check_parametric_args(sigma, weights, level, horizon, mu)
  z <- stats::qnorm(level)
  p$sd * sqrt(horizon) * stats::dnorm(z) / (1 - level) - horizon * p$mean
}

#' @rdname var_parametric
#' @export
var_historical <- function(returns, level = 0.99) {
  check_historical_args(returns, level)
  -hist_quantile(returns, level)
}

#' @rdname var_parametric
#' @export
es_historical <- function(returns, level = 0.99) {
  check_historical_args(returns, level)
  q <- hist_quantile(returns, level)
  -mean(returns[returns <= q])
}

hist_quantile <- function(returns, level) {
  x <- sort(returns)
  k <- max(1, ceiling(length(x) * round(1 - level, 12) - 1e-9))
  x[k]
}

check_historical_args <- function(returns, level) {
  if (!is.numeric(returns) || length(returns) < 1L || !all(is.finite(returns)))
    stop("returns must be a non-empty, finite numeric vector", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    stop("level must be a single number in (0, 1)", call. = FALSE)
  invisible(TRUE)
}

# Shared validator: returns the portfolio standard deviation (one period) and
# the portfolio mean (one period, 0 when mu is NULL).
check_parametric_args <- function(sigma, weights, level, horizon, mu) {
  if (!is.matrix(sigma) || !is.numeric(sigma) || nrow(sigma) != ncol(sigma) ||
      nrow(sigma) < 1L)
    stop("sigma must be a numeric square matrix", call. = FALSE)
  if (!all(is.finite(sigma)))
    stop("sigma must be finite", call. = FALSE)
  scale <- max(abs(sigma))
  if (max(abs(sigma - t(sigma))) > 1e-12 * scale)
    stop("sigma must be symmetric", call. = FALSE)
  n <- nrow(sigma)
  if (!is.numeric(weights) || length(weights) != n || !all(is.finite(weights)))
    stop("weights must be a finite numeric vector of length nrow(sigma)", call. = FALSE)
  if (!is.null(mu) &&
      (!is.numeric(mu) || length(mu) != n || !all(is.finite(mu))))
    stop("mu must be NULL or a finite numeric vector of length nrow(sigma)", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0.5 || level >= 1)
    stop("level must be a single number in (0.5, 1)", call. = FALSE)
  if (!is.numeric(horizon) || length(horizon) != 1L || !is.finite(horizon) ||
      horizon <= 0)
    stop("horizon must be a single finite number > 0", call. = FALSE)
  w <- as.numeric(weights)
  pv <- as.numeric(crossprod(w, sigma %*% w))
  if (pv < -1e-12 * scale)
    stop("portfolio variance is negative", call. = FALSE)
  list(sd = sqrt(max(pv, 0)),
       mean = if (is.null(mu)) 0 else sum(w * mu))
}
