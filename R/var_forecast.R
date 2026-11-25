#' Rolling one-step-ahead VaR forecasts
#'
#' For each period t = `window` + 1, ..., T, forecasts the one-period VaR of the
#' portfolio from the `window` rows of history that precede t (rows
#' `t - window` to `t - 1`), so the forecast for t never uses data from t or
#' later. The realised portfolio return is `sum(returns[t, ] * w)`; portfolio
#' returns are aggregated linearly, which is exact for simple returns. An
#' exception occurs when the realised return is strictly below `-var`.
#'
#' With `type = "parametric"` the VaR is `var_parametric(cov_model(history,
#' method, lambda, ridge), w, level)` (zero mean, horizon 1). With
#' `type = "historical"` it is `var_historical(history %*% w, level)`;
#' `method`, `lambda` and `ridge` are then ignored.
#'
#' @param returns A numeric T x N matrix of asset returns without `NA`, `NaN`
#'   or infinite values (row T the most recent), as for [cov_model()].
#' @param weights A finite numeric vector of length N (constant weights), or a
#'   finite K x N matrix with K = T - `window`, whose row k holds the weights
#'   for forecast k.
#' @param window A single integer-valued number, `2 <= window < T`: the number
#'   of history rows used for each forecast.
#' @param type `"parametric"` (default) or `"historical"`.
#' @param method,lambda,ridge Covariance model arguments, see [cov_model()];
#'   used only when `type = "parametric"`.
#' @param level Confidence level, see [var_parametric()].
#' @return A data frame with one row per forecast and columns `index` (the row
#'   t of `returns`), `label` (`rownames(returns)[t]`, only if `returns` has
#'   row names), `realised`, `var` and `exception` (logical). Attributes:
#'   `type`, `method` (`NA_character_` for historical), `level` and `window`.
#' @examples
#' set.seed(1)
#' r <- matrix(rnorm(300 * 4, sd = 0.01), 300, 4)
#' w <- rep(1 / 4, 4)
#' f <- var_forecast(r, w, window = 100, method = "ewma", level = 0.99)
#' head(f)
#' sum(f$exception)
#' h <- var_forecast(r, w, window = 100, type = "historical", level = 0.95)
#' mean(h$exception)
#' @export
var_forecast <- function(returns, weights, window,
                         type = c("parametric", "historical"),
                         method = "ewma", level = 0.99,
                         lambda = 0.94, ridge = 0) {
  type <- match.arg(type)
  if (!is.matrix(returns) || !is.numeric(returns))
    stop("returns must be a numeric matrix (T x N)", call. = FALSE)
  if (anyNA(returns) || !all(is.finite(returns)))
    stop("returns must not contain NA, NaN or infinite values", call. = FALSE)
  n_obs <- nrow(returns)
  n_assets <- ncol(returns)
  if (!is.numeric(window) || length(window) != 1L || !is.finite(window) ||
      window != round(window) || window < 2 || window >= n_obs)
    stop("window must be a single integer-valued number with 2 <= window < nrow(returns)",
         call. = FALSE)
  n_fc <- n_obs - window
  if (!is.numeric(weights) || !all(is.finite(weights)))
    stop("weights must be a finite numeric vector or matrix", call. = FALSE)
  if (is.matrix(weights)) {
    if (nrow(weights) != n_fc || ncol(weights) != n_assets)
      stop("a weights matrix must be K x N with K = nrow(returns) - window",
           call. = FALSE)
  } else if (length(weights) != n_assets) {
    stop("a weights vector must have length ncol(returns)", call. = FALSE)
  }

  var_t <- realised <- numeric(n_fc)
  method_used <- NA_character_
  for (k in seq_len(n_fc)) {
    t <- window + k
    w <- if (is.matrix(weights)) weights[k, ] else weights
    history <- returns[(t - window):(t - 1), , drop = FALSE]
    if (type == "parametric") {
      sigma <- cov_model(history, method, lambda, ridge)
      method_used <- attr(sigma, "method")
      var_t[k] <- var_parametric(sigma, w, level)
    } else {
      var_t[k] <- var_historical(as.numeric(history %*% w), level)
    }
    realised[k] <- sum(returns[t, ] * w)
  }
  idx <- as.integer(window) + seq_len(n_fc)
  out <- data.frame(index = idx)
  if (!is.null(rownames(returns))) out$label <- rownames(returns)[idx]
  out$realised <- realised
  out$var <- var_t
  out$exception <- realised < -var_t
  attr(out, "type") <- type
  attr(out, "method") <- if (type == "parametric") method_used else NA_character_
  attr(out, "level") <- level
  attr(out, "window") <- window
  out
}
