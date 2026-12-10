#' Validation report for a set of VaR models
#'
#' Runs [var_forecast()] and [backtest_var()] for each model of a set and
#' collects the results in one table, with a quantile-loss column that ranks
#' the models. The backtests test the calibration of each model separately;
#' the quantile loss compares them.
#'
#' For each model, in the given order, the forecasts are
#' `var_forecast(returns, weights, window, type, method, level, lambda, ridge)`
#' (a historical model uses `type = "historical"` and no method, lambda or
#' ridge) and the backtest is `backtest_var(forecasts, n_sim = n_sim,
#' seed = seed)`. All models use the same `n_sim` and `seed`; with a non-`NULL`
#' seed they share the Monte Carlo draws and the caller's random state is
#' unchanged.
#'
#' The quantile loss is `qloss = mean((alpha - I_t) * u_t)` with
#' `alpha = 1 - level`, `u_t = realised_t + var_t` and `I_t` the exception
#' indicator (realised return strictly below `-var_t`): the pinball loss of
#' the forecast alpha-quantile `-var_t`. It is a consistent scoring function
#' for quantiles (Gneiting 2011); lower is better.
#'
#' All arguments are validated before any forecast is computed: `models`
#' first, then `level`, `n_sim` and `seed`; `returns`, `weights` and `window`
#' are validated by [var_forecast()], whose errors propagate unchanged.
#'
#' @param returns,weights,window As in [var_forecast()].
#' @param models Either a character vector whose elements are among
#'   `"sample"`, `"ewma"`, `"lw_identity"`, `"lw_cc"`, `"rmt_clip"` (a
#'   parametric model with that [cov_model()] method, lambda 0.94, ridge 0)
#'   and `"historical"`, the elements being the model names (`names(models)`
#'   is ignored); or a named list whose names are the model names and whose
#'   elements are lists with element names among `type` (`"parametric"`, the
#'   default, or `"historical"`), `method` (required for a parametric model,
#'   one of the five methods), `lambda` (default 0.94, only with method
#'   `"ewma"`, a single number in (0, 1)) and `ridge` (default 0, a single
#'   finite number >= 0). A historical model has no other element. Model
#'   names must be unique.
#' @param level A single number in (0.5, 1).
#' @param n_sim,seed As in [backtest_var()].
#' @param x A `"riskbench_report"` object.
#' @param ... Ignored.
#' @return A list of class `"riskbench_report"` with
#'   * `summary`: a data frame with one row per model, in the given order,
#'     and columns `model`, `type`, `method` (`NA` for historical), `lambda`
#'     (the lambda used for method `"ewma"`, `NA` otherwise), `ridge` (`NA`
#'     for historical), `n`, `exceptions`, `expected`, `rate`, `mean_var` (the
#'     mean forecast VaR), `qloss`, `kupiec_lr`, `kupiec_p_exact`, `lr_ind`,
#'     `p_ind_mc`, `lr_cc`, `p_cc_mc`, `cesr_exceptions`, `cesr_breach`,
#'     `basel_zone` and `basel_plus_factor` (from `n` on, except `mean_var`
#'     and `qloss`, the values of the backtest);
#'   * `forecasts`: named list of the [var_forecast()] data frames;
#'   * `backtests`: named list of the `"riskbench_backtest"` objects;
#'   * `settings`: list with `level`, `window`, `n_sim` and `seed` (possibly
#'     `NULL`).
#'
#'   The print method returns `x` invisibly.
#' @references
#' Gneiting, T. (2011). Making and evaluating point forecasts. *Journal of the
#' American Statistical Association* 106(494), 746-762. \doi{10.1198/jasa.2011.r10138}
#' @examples
#' set.seed(1)
#' r <- matrix(rnorm(400 * 4, sd = 0.01), 400, 4)
#' w <- rep(1 / 4, 4)
#' rep <- validation_report(r, w, window = 100, n_sim = 199)
#' rep
#' rep$summary[, c("model", "exceptions", "kupiec_p_exact", "qloss")]
#' models <- list(ewma97 = list(method = "ewma", lambda = 0.97),
#'                hist = list(type = "historical"))
#' validation_report(r, w, window = 100, models = models, level = 0.95,
#'                   n_sim = 199)
#' @export
validation_report <- function(returns, weights, window,
                              models = c("sample", "ewma", "lw_identity",
                                         "lw_cc", "rmt_clip", "historical"),
                              level = 0.99, n_sim = 9999, seed = 1) {
  specs <- vr_models(models)
  if (!is.numeric(level) || length(level) != 1L || !is.finite(level) ||
      level <= 0.5 || level >= 1)
    stop("level must be a single number in (0.5, 1)", call. = FALSE)
  if (!is.numeric(n_sim) || length(n_sim) != 1L || !is.finite(n_sim) ||
      n_sim != round(n_sim) || n_sim < 99)
    stop("n_sim must be a single integer-valued number >= 99", call. = FALSE)
  if (!is.null(seed) && (!is.numeric(seed) || length(seed) != 1L || !is.finite(seed)))
    stop("seed must be NULL or a single finite number", call. = FALSE)

  forecasts <- backtests <- vector("list", length(specs))
  names(forecasts) <- names(backtests) <- names(specs)
  for (i in seq_along(specs)) {
    s <- specs[[i]]
    f <- if (s$type == "historical") {
      var_forecast(returns, weights, window, type = "historical", level = level)
    } else {
      var_forecast(returns, weights, window, "parametric", s$method, level,
                   s$lambda, s$ridge)
    }
    forecasts[[i]] <- f
    backtests[[i]] <- backtest_var(f, n_sim = n_sim, seed = seed)
  }

  summary <- vr_summary(specs, forecasts, backtests, level)
  structure(list(summary = summary, forecasts = forecasts,
                 backtests = backtests,
                 settings = list(level = level, window = window,
                                 n_sim = n_sim, seed = seed)),
            class = "riskbench_report")
}

#' @rdname validation_report
#' @export
print.riskbench_report <- function(x, ...) {
  f <- function(v) trimws(formatC(v, digits = 4, format = "g"))
  s <- x$summary
  cat("VaR validation report: level ", x$settings$level, ", window ",
      x$settings$window, ", ", s$n[1L], " forecasts, ", nrow(s), " models\n",
      sep = "")
  cesr <- ifelse(is.na(s$cesr_breach), "n/a",
                 paste0(s$cesr_exceptions, ifelse(s$cesr_breach %in% TRUE, " BREACH", "")))
  cols <- list(
    model = s$model,
    exceptions = paste0(s$exceptions, " / ", f(s$expected)),
    kupiec_p = f(s$kupiec_p_exact),
    cc_p_mc = f(s$p_cc_mc),
    cesr = cesr,
    basel = ifelse(is.na(s$basel_zone), "n/a", s$basel_zone),
    mean_var = f(s$mean_var),
    qloss = f(s$qloss)
  )
  cols <- lapply(names(cols), function(nm) {
    format(c(nm, cols[[nm]]), justify = if (nm == "model") "left" else "right")
  })
  lines <- do.call(paste, c(cols, sep = "  "))
  cat(lines, sep = "\n")
  cat("Lowest quantile loss: ", s$model[which.min(s$qloss)], "\n", sep = "")
  invisible(x)
}

vr_methods <- c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip")

# Validates `models` and returns a named list of list(type, method, lambda,
# ridge) in the given order (method, lambda and ridge NULL for historical).
vr_models <- function(models) {
  if (!(is.character(models) || is.list(models)) || length(models) == 0L)
    stop("models must be a non-empty character vector or a non-empty list",
         call. = FALSE)
  if (is.character(models)) {
    if (anyNA(models)) stop("models must not contain NA", call. = FALSE)
    for (m in models) {
      if (!m %in% c(vr_methods, "historical"))
        stop("model '", m, "': unknown model; use one of sample, ewma, ",
             "lw_identity, lw_cc, rmt_clip, historical", call. = FALSE)
    }
    if (anyDuplicated(models)) stop("model names must be unique", call. = FALSE)
    out <- lapply(models, function(m) {
      if (m == "historical") list(type = "historical")
      else list(type = "parametric", method = m, lambda = 0.94, ridge = 0)
    })
    names(out) <- unname(models)
    return(out)
  }
  nms <- names(models)
  if (is.null(nms) || anyNA(nms) || any(nms == ""))
    stop("every element of models must have a non-empty name", call. = FALSE)
  if (anyDuplicated(nms)) stop("model names must be unique", call. = FALSE)
  out <- lapply(nms, function(m) vr_model_spec(m, models[[m]]))
  names(out) <- nms
  out
}

vr_model_spec <- function(m, el) {
  err <- function(...) stop("model '", m, "': ", ..., call. = FALSE)
  if (!is.list(el)) err("must be a list")
  en <- names(el)
  if (length(el) && (is.null(en) || anyNA(en) || any(en == "")))
    err("every element must be named")
  dup <- unique(en[duplicated(en)])
  if (length(dup))
    err("duplicated element(s) ", paste(dup, collapse = ", "))
  if (is.null(en)) en <- rep("", length(el))
  bad <- en[!en %in% c("type", "method", "lambda", "ridge")]
  if (length(bad))
    err("unknown element(s) ", paste(bad, collapse = ", "),
        "; allowed: type, method, lambda, ridge")
  type <- if ("type" %in% en) el$type else "parametric"
  if (!is.character(type) || length(type) != 1L || is.na(type) ||
      !type %in% c("parametric", "historical"))
    err('type must be "parametric" or "historical"')
  if (type == "historical") {
    if (any(c("method", "lambda", "ridge") %in% en))
      err("a historical model takes no method, lambda or ridge")
    return(list(type = "historical"))
  }
  method <- el$method
  if (!is.character(method) || length(method) != 1L || is.na(method) ||
      !method %in% vr_methods)
    err("a parametric model needs method, one of sample, ewma, lw_identity, ",
        "lw_cc, rmt_clip")
  lambda <- 0.94
  if ("lambda" %in% en) {
    if (method != "ewma") err('lambda applies only to method "ewma"')
    lambda <- el$lambda
    if (!is.numeric(lambda) || length(lambda) != 1L || !is.finite(lambda) ||
        lambda <= 0 || lambda >= 1)
      err("lambda must be a single number in (0, 1)")
  }
  ridge <- 0
  if ("ridge" %in% en) {
    ridge <- el$ridge
    if (!is.numeric(ridge) || length(ridge) != 1L || !is.finite(ridge) ||
        ridge < 0)
      err("ridge must be a single finite number >= 0")
  }
  list(type = "parametric", method = method, lambda = lambda, ridge = ridge)
}

# Builds the summary data frame; every column through vapply so the types
# hold when all values are NA.
vr_summary <- function(specs, forecasts, backtests, level) {
  sp <- function(fun, type) vapply(specs, fun, type, USE.NAMES = FALSE)
  bt <- function(fun, type) vapply(backtests, fun, type, USE.NAMES = FALSE)
  fc <- function(fun) vapply(forecasts, fun, numeric(1), USE.NAMES = FALSE)
  hist <- function(s) s$type == "historical"
  data.frame(
    model = names(specs),
    type = sp(function(s) s$type, character(1)),
    method = sp(function(s) if (hist(s)) NA_character_ else s$method, character(1)),
    lambda = sp(function(s) {
      if (!hist(s) && s$method == "ewma") as.numeric(s$lambda) else NA_real_
    }, numeric(1)),
    ridge = sp(function(s) if (hist(s)) NA_real_ else as.numeric(s$ridge), numeric(1)),
    n = bt(function(b) as.integer(b$n), integer(1)),
    exceptions = bt(function(b) as.integer(b$exceptions), integer(1)),
    expected = bt(function(b) as.numeric(b$expected), numeric(1)),
    rate = bt(function(b) as.numeric(b$rate), numeric(1)),
    mean_var = fc(function(f) mean(f$var)),
    qloss = fc(function(f) mean(((1 - level) - f$exception) * (f$realised + f$var))),
    kupiec_lr = bt(function(b) as.numeric(b$kupiec$lr), numeric(1)),
    kupiec_p_exact = bt(function(b) as.numeric(b$kupiec$p_exact), numeric(1)),
    lr_ind = bt(function(b) as.numeric(b$christoffersen$lr_ind), numeric(1)),
    p_ind_mc = bt(function(b) as.numeric(b$christoffersen$p_ind_mc), numeric(1)),
    lr_cc = bt(function(b) as.numeric(b$christoffersen$lr_cc), numeric(1)),
    p_cc_mc = bt(function(b) as.numeric(b$christoffersen$p_cc_mc), numeric(1)),
    cesr_exceptions = bt(function(b) as.integer(b$cesr$exceptions), integer(1)),
    cesr_breach = bt(function(b) as.logical(b$cesr$breach), logical(1)),
    basel_zone = bt(function(b) as.character(b$basel$zone), character(1)),
    basel_plus_factor = bt(function(b) as.numeric(b$basel$plus_factor), numeric(1)),
    stringsAsFactors = FALSE
  )
}
