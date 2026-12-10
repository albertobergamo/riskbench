#' Backtests of VaR exceptions
#'
#' `backtest_var()` tests a series of VaR exceptions (realised return strictly
#' below minus VaR) with the Kupiec (1995) proportion-of-failures test, the
#' Christoffersen (1998) independence and conditional-coverage tests, the
#' CESR/10-788 rule and the Basel traffic-light zones. `basel_zone()` returns
#' the zone and plus factor for a number of exceptions in 250 observations at
#' 99%.
#'
#' With `p = 1 - level`, `n` observations and `x` exceptions:
#'
#' * **Kupiec**: `LR_uc = -2 [(n - x) ln(1 - p) + x ln p - (n - x) ln(1 - x/n)
#'   - x ln(x/n)]` with `0 ln 0 = 0`. `p_asymptotic` is the upper tail of a
#'   chi-squared(1); `p_exact` sums the binomial probabilities of all counts
#'   `k` whose `LR_uc(k)` is at least `LR_uc(x) - 1e-12`.
#' * **Christoffersen**: transition counts `n00`, `n01`, `n10`, `n11` over
#'   `t = 2..n`; `LR_ind` compares the first-order Markov likelihood with the
#'   one that has a common exception probability (it is 0 when there are no
#'   exceptions after the first observation or no non-exceptions before the
#'   last); `LR_cc = LR_uc + LR_ind`. Asymptotic p-values use chi-squared(1)
#'   and chi-squared(2).
#' * **Monte Carlo p-values**: `n_sim` iid Bernoulli(`p`) sequences give the
#'   null distribution of `LR_cc`; then `n_sim` iid Bernoulli(`x/n`) sequences
#'   give that of `LR_ind` (conditional on the observed rate; `NA` when `x = 0`
#'   or `x = n`). `p_mc = (1 + #{LR* >= LR - 1e-12}) / (n_sim + 1)`.
#' * **CESR/10-788**: only at level 0.99 and with at least 250 observations;
#'   the exceptions among the last 250 observations are counted and a breach
#'   is flagged when there are more than 4. Basel zone and plus factor refer
#'   to the same count. Otherwise these entries are `NA`.
#'
#' When `seed` is not `NULL` the generator is seeded for the computation and
#' the caller's random state is restored afterwards.
#'
#' @param x For `backtest_var()`, a logical vector of exceptions (no `NA`,
#'   length at least 2) or a data frame returned by [var_forecast()], whose
#'   logical column `exception` is used. For the print method, a
#'   `"riskbench_backtest"` object.
#' @param level A single number in (0, 1). Required when `x` is a vector; when
#'   `x` is a data frame and `level` is `NULL` it is taken from
#'   `attr(x, "level")`. When x is a data frame, a supplied level overrides
#'   attr(x, "level").
#' @param n_sim A single integer-valued number, at least 99: the number of
#'   Monte Carlo sequences.
#' @param seed `NULL` (use the current random stream) or a single finite number.
#' @param exceptions A single integer-valued number, at least 0: the number of
#'   exceptions in 250 observations at 99%.
#' @param ... Ignored.
#' @return `backtest_var()` returns a list of class `"riskbench_backtest"` with
#'   `n`, `exceptions`, `rate`, `expected`, `level`, `kupiec` (`lr`,
#'   `p_asymptotic`, `p_exact`), `christoffersen` (`n00`, `n01`, `n10`,
#'   `n11`, `lr_ind`, `p_ind_asymptotic`, `p_ind_mc`, `lr_cc`,
#'   `p_cc_asymptotic`, `p_cc_mc`), `cesr` (`window` = 250L, `exceptions`,
#'   `breach`), `basel` (`zone`, `plus_factor`), `n_sim` and `seed`.
#'   `basel_zone()` returns `list(zone, plus_factor)`: green for 0-4
#'   exceptions (plus factor 0), yellow for 5 (0.40), 6 (0.50), 7 (0.65),
#'   8 (0.75) and 9 (0.85), red for 10 or more (1.00). The print method
#'   returns `x` invisibly.
#' @references
#' Kupiec, P. (1995). Techniques for verifying the accuracy of risk measurement
#' models. *Journal of Derivatives* 3(2), 73-84. \doi{10.3905/jod.1995.407942}
#'
#' Christoffersen, P. (1998). Evaluating interval forecasts. *International
#' Economic Review* 39(4), 841-862. \doi{10.2307/2527341}
#'
#' Basel Committee on Banking Supervision (1996). *Supervisory framework for
#' the use of "backtesting" in conjunction with the internal models approach to
#' market risk capital requirements*.
#'
#' CESR (2010). *CESR's guidelines on risk measurement and the calculation of
#' global exposure and counterparty risk for UCITS*, CESR/10-788.
#' @examples
#' set.seed(1)
#' r <- matrix(rnorm(400 * 3, sd = 0.01), 400, 3)
#' f <- var_forecast(r, rep(1 / 3, 3), window = 100, level = 0.99)
#' bt <- backtest_var(f, n_sim = 999)
#' bt
#' bt$kupiec$p_exact
#' basel_zone(6)
#' @export
backtest_var <- function(x, level = NULL, n_sim = 9999, seed = 1) {
  if (is.data.frame(x)) {
    if (!"exception" %in% names(x) || !is.logical(x$exception))
      stop("a data frame x must have a logical column 'exception'", call. = FALSE)
    if (is.null(level)) level <- attr(x, "level")
    if (is.null(level))
      stop("level is NULL and x has no 'level' attribute", call. = FALSE)
    x <- x$exception
  } else if (is.null(level)) {
    stop("level is required when x is a vector", call. = FALSE)
  }
  if (!is.logical(x) || !is.null(dim(x)))
    stop("x must be a logical vector or a data frame with a logical column 'exception'",
         call. = FALSE)
  if (anyNA(x)) stop("x must not contain NA", call. = FALSE)
  if (length(x) < 2L) stop("x must have length at least 2", call. = FALSE)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0 || level >= 1)
    stop("level must be a single number in (0, 1)", call. = FALSE)
  if (!is.numeric(n_sim) || length(n_sim) != 1L || !is.finite(n_sim) ||
      n_sim != round(n_sim) || n_sim < 99)
    stop("n_sim must be a single integer-valued number >= 99", call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)))
    stop("seed must be NULL or a single finite number", call. = FALSE)

  x <- as.logical(x)
  n <- length(x)
  n_exc <- sum(x)
  p <- 1 - level

  if (!is.null(seed)) {
    had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
    if (had_seed) old_seed <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit({
      if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
      else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE))
        rm(".Random.seed", envir = globalenv())
    }, add = TRUE)
    set.seed(seed)
  }

  # Kupiec
  lr_uc <- bt_lr_uc(n_exc, n, p)
  kupiec <- list(
    lr = lr_uc,
    p_asymptotic = stats::pchisq(lr_uc, df = 1, lower.tail = FALSE),
    p_exact = {
      k <- 0:n
      lr_k <- bt_lr_uc(k, n, p)
      sum(stats::dbinom(k, n, p)[lr_k >= lr_uc - 1e-12])
    }
  )

  # Christoffersen
  a <- x[-n]
  b <- x[-1L]
  n00 <- sum(!a & !b)
  n01 <- sum(!a & b)
  n10 <- sum(a & !b)
  n11 <- sum(a & b)
  lr_ind <- bt_lr_ind(n00, n01, n10, n11)
  lr_cc <- lr_uc + lr_ind

  # Monte Carlo
  mc <- bt_mc_pvalues(x, p, lr_cc, lr_ind, n_sim,
                      chunk = max(1L, floor(2^20 / n)))
  p_cc_mc <- mc[1L]
  p_ind_mc <- mc[2L]

  christoffersen <- list(
    n00 = n00, n01 = n01, n10 = n10, n11 = n11,
    lr_ind = lr_ind,
    p_ind_asymptotic = stats::pchisq(lr_ind, df = 1, lower.tail = FALSE),
    p_ind_mc = p_ind_mc,
    lr_cc = lr_cc,
    p_cc_asymptotic = stats::pchisq(lr_cc, df = 2, lower.tail = FALSE),
    p_cc_mc = p_cc_mc
  )

  # CESR / Basel
  if (abs(level - 0.99) < 1e-12 && n >= 250L) {
    last <- sum(x[(n - 249L):n])
    cesr <- list(window = 250L, exceptions = last, breach = last > 4)
    basel <- basel_zone(last)
  } else {
    cesr <- list(window = 250L, exceptions = NA_integer_, breach = NA)
    basel <- list(zone = NA_character_, plus_factor = NA_real_)
  }

  structure(list(n = n, exceptions = n_exc, rate = n_exc / n, expected = n * p,
                 level = level, kupiec = kupiec, christoffersen = christoffersen,
                 cesr = cesr, basel = basel, n_sim = n_sim, seed = seed),
            class = "riskbench_backtest")
}

#' @rdname backtest_var
#' @export
basel_zone <- function(exceptions) {
  if (!is.numeric(exceptions) || length(exceptions) != 1L ||
      !is.finite(exceptions) || exceptions != round(exceptions) || exceptions < 0)
    stop("exceptions must be a single integer-valued number >= 0", call. = FALSE)
  plus <- c(0.40, 0.50, 0.65, 0.75, 0.85)
  if (exceptions <= 4) {
    list(zone = "green", plus_factor = 0)
  } else if (exceptions <= 9) {
    list(zone = "yellow", plus_factor = plus[exceptions - 4])
  } else {
    list(zone = "red", plus_factor = 1)
  }
}

#' @rdname backtest_var
#' @export
print.riskbench_backtest <- function(x, ...) {
  f <- function(v) trimws(formatC(v, digits = 4, format = "g"))
  k <- x$kupiec
  ch <- x$christoffersen
  cat("VaR backtest at level ", x$level, "\n", sep = "")
  cat("n = ", x$n, ", exceptions = ", x$exceptions, " (expected ",
      f(x$expected), ", rate ", f(x$rate), ")\n", sep = "")
  cat("Kupiec LR_uc = ", f(k$lr), ", p asymptotic = ", f(k$p_asymptotic),
      ", p exact = ", f(k$p_exact), "\n", sep = "")
  cat("Christoffersen LR_ind = ", f(ch$lr_ind), " (p asymptotic = ",
      f(ch$p_ind_asymptotic), ", p MC = ", f(ch$p_ind_mc), ")\n", sep = "")
  cat("Christoffersen LR_cc = ", f(ch$lr_cc), " (p asymptotic = ",
      f(ch$p_cc_asymptotic), ", p MC = ", f(ch$p_cc_mc), ", n_sim = ",
      x$n_sim, ")\n", sep = "")
  if (is.na(x$cesr$breach)) {
    cat("CESR 4/250: not applicable (needs level 0.99 and n >= 250)\n")
    cat("Basel zone: not applicable\n")
  } else {
    cat("CESR 4/250: ", x$cesr$exceptions, " exceptions in the last 250, ",
        if (x$cesr$breach) "BREACH" else "no breach", "\n", sep = "")
    cat("Basel zone: ", x$basel$zone, " (plus factor ",
        format(x$basel$plus_factor, nsmall = 2), ")\n", sep = "")
  }
  invisible(x)
}

# x * log(y) with 0 * log(0) = 0 (vectorised)
bt_xlogy <- function(x, y) {
  out <- numeric(length(x))
  nz <- x != 0
  out[nz] <- x[nz] * log(rep_len(y, length(x))[nz])
  out
}

# Kupiec LR_uc for x exceptions in n observations under probability p
bt_lr_uc <- function(x, n, p) {
  -2 * (bt_xlogy(n - x, 1 - p) + bt_xlogy(x, p) -
          bt_xlogy(n - x, 1 - x / n) - bt_xlogy(x, x / n))
}

# Christoffersen LR_ind from transition counts (vectorised)
bt_lr_ind <- function(n00, n01, n10, n11) {
  d0 <- n00 + n01
  d1 <- n10 + n11
  pi01 <- ifelse(d0 > 0, n01 / pmax(d0, 1), 0)
  pi11 <- ifelse(d1 > 0, n11 / pmax(d1, 1), 0)
  pi_all <- (n01 + n11) / (d0 + d1)
  ll0 <- bt_xlogy(n00 + n10, 1 - pi_all) + bt_xlogy(n01 + n11, pi_all)
  ll1 <- bt_xlogy(n00, 1 - pi01) + bt_xlogy(n01, pi01) +
    bt_xlogy(n10, 1 - pi11) + bt_xlogy(n11, pi11)
  out <- -2 * (ll0 - ll1)
  out[(n01 + n11) == 0 | (n00 + n10) == 0] <- 0
  out
}

# Monte Carlo p-values of LR_cc (Bernoulli(p) sequences) and LR_ind
# (Bernoulli(x/n) sequences, NA when x = 0 or x = n). Sequences are drawn in
# blocks of at most `chunk` columns of n uniforms each, all LR_cc blocks
# first, so the draws equal those of a single n x n_sim matrix per test.
bt_mc_pvalues <- function(x, p, lr_cc, lr_ind, n_sim, chunk) {
  n <- length(x)
  n_exc <- sum(x)
  count_ge <- function(prob, stat, obs) {
    count <- 0
    done <- 0
    while (done < n_sim) {
      size <- min(chunk, n_sim - done)
      m <- matrix(stats::runif(n * size) < prob, nrow = n, ncol = size)
      s0 <- m[-n, , drop = FALSE]
      s1 <- m[-1L, , drop = FALSE]
      sim <- stat(colSums(m), colSums(!s0 & !s1), colSums(!s0 & s1),
                  colSums(s0 & !s1), colSums(s0 & s1))
      count <- count + sum(sim >= obs - 1e-12)
      done <- done + size
    }
    (1 + count) / (n_sim + 1)
  }
  p_cc_mc <- count_ge(p, function(k, n00, n01, n10, n11)
    bt_lr_uc(k, n, p) + bt_lr_ind(n00, n01, n10, n11), lr_cc)
  p_ind_mc <- if (n_exc == 0L || n_exc == n) NA_real_ else
    count_ge(n_exc / n, function(k, n00, n01, n10, n11)
      bt_lr_ind(n00, n01, n10, n11), lr_ind)
  c(p_cc_mc, p_ind_mc)
}
