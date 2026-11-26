close <- function(a, b, tol = 1e-9) abs(a - b) <= tol * max(1, abs(b))

rel_close <- function(a, b, tol = 1e-10) all(abs(a - b) <= tol * abs(b))

summary_cols <- c("model", "type", "method", "lambda", "ridge", "n", "exceptions",
                  "expected", "rate", "mean_var", "qloss", "kupiec_lr",
                  "kupiec_p_exact", "lr_ind", "p_ind_mc", "lr_cc", "p_cc_mc",
                  "cesr_exceptions", "cesr_breach", "basel_zone",
                  "basel_plus_factor")

summary_classes <- c("character", "character", "character", "numeric", "numeric",
                     "integer", "integer", "numeric", "numeric", "numeric",
                     "numeric", "numeric", "numeric", "numeric", "numeric",
                     "numeric", "numeric", "integer", "logical", "character",
                     "numeric")

synthetic <- function() {
  set.seed(21)
  list(r = matrix(stats::rnorm(160 * 3, sd = 0.01), 160, 3), w = rep(1 / 3, 3))
}

test_that("V1 fixtures: summary, forecasts and Monte Carlo p-values match", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("report.json")
  for (cn in names(fx$cases)) {
    cs <- fx$cases[[cn]]
    rep <- validation_report(cs$returns, cs$weights, cs$window, cs$models,
                             cs$level, n_sim = 9999, seed = 1)
    s <- rep$summary
    e <- cs$summary
    # (a)
    expect_identical(names(s), summary_cols, info = cn)
    expect_identical(unname(vapply(s, function(v) class(v)[1], "")),
                     summary_classes, info = cn)
    # (b)
    for (col in c("model", "type", "method", "lambda", "ridge", "n", "exceptions"))
      expect_identical(s[[col]], e[[col]], info = paste(cn, col))
    expect_identical(s$cesr_exceptions, as.integer(e$cesr_exceptions), info = cn)
    expect_identical(s$cesr_breach, as.logical(e$cesr_breach), info = cn)
    expect_identical(s$basel_zone, as.character(e$basel_zone), info = cn)
    # (c)
    for (col in c("mean_var", "qloss"))
      expect_true(rel_close(s[[col]], e[[col]]), info = paste(cn, col))
    # (d)
    for (col in c("expected", "rate", "kupiec_lr", "kupiec_p_exact", "lr_ind",
                  "lr_cc", "basel_plus_factor")) {
      a <- s[[col]]
      b <- as.numeric(e[[col]])
      expect_identical(is.na(a), is.na(b), info = paste(cn, col))
      ok <- !is.na(b)
      expect_true(all(mapply(close, a[ok], b[ok])), info = paste(cn, col))
    }
    for (m in s$model) {
      f <- rep$forecasts[[m]]
      ef <- cs$forecasts[[m]]
      # (e)
      expect_true(rel_close(f$var, ef$var), info = paste(cn, m, "var"))
      expect_true(rel_close(f$realised, ef$realised), info = paste(cn, m, "realised"))
      expect_identical(f$exception, ef$exception, info = paste(cn, m))
      expect_identical(f$index, ef$index, info = paste(cn, m))
      # (f)
      ref <- cs$mc_ref[[m]]
      row <- s[s$model == m, ]
      for (p in c("p_cc_mc", "p_ind_mc")) {
        r <- ref[[paste0(p, "_ref")]]
        if (is.null(r)) {
          expect_true(is.na(row[[p]]), info = paste(cn, m, p))
        } else {
          expect_false(is.na(row[[p]]), info = paste(cn, m, p))
          expect_lte(abs(row[[p]] - r), 4 * sqrt(r * (1 - r) / 9999) + 2 / 9999,
                     label = paste(cn, m, p))
        }
      }
    }
  }
})

test_that("V2 the report is composed of direct var_forecast() and backtest_var() calls", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("report.json")
  cs <- fx$cases$A_regime_99
  r <- cs$returns
  w <- cs$weights
  models <- list(e97 = list(method = "ewma", lambda = 0.97),
                 lr = list(method = "lw_cc", ridge = 1e-6),
                 h = list(type = "historical"))
  rep <- validation_report(r, w, 250, models, n_sim = 499, seed = 7)
  direct <- list(
    e97 = var_forecast(r, w, 250, method = "ewma", level = 0.99, lambda = 0.97),
    lr = var_forecast(r, w, 250, method = "lw_cc", level = 0.99, ridge = 1e-6),
    h = var_forecast(r, w, 250, type = "historical", level = 0.99)
  )
  for (m in names(models)) {
    expect_identical(rep$forecasts[[m]], direct[[m]], info = m)
    b <- backtest_var(direct[[m]], n_sim = 499, seed = 7)
    expect_identical(rep$backtests[[m]], b, info = m)
    row <- rep$summary[rep$summary$model == m, ]
    expect_identical(row$p_cc_mc, b$christoffersen$p_cc_mc, info = m)
    expect_identical(row$p_ind_mc, b$christoffersen$p_ind_mc, info = m)
  }
  expect_identical(rep$settings, list(level = 0.99, window = 250, n_sim = 499, seed = 7))
  rep0 <- validation_report(r, w, 250, models["h"], n_sim = 499, seed = NULL)
  expect_true("seed" %in% names(rep0$settings))
  expect_null(rep0$settings$seed)
})

test_that("V3 the character shorthand equals the list form", {
  d <- synthetic()
  a <- validation_report(d$r, d$w, 100, c("ewma", "historical"), n_sim = 199)
  b <- validation_report(d$r, d$w, 100,
                         list(ewma = list(method = "ewma"),
                              historical = list(type = "historical")),
                         n_sim = 199)
  expect_identical(a, b)
  x <- validation_report(d$r, d$w, 100, c(x = "ewma"), n_sim = 199)
  expect_identical(x$summary$model, "ewma")
  expect_identical(names(x$forecasts), "ewma")
})

test_that("V4 a seeded report leaves the caller's random stream unchanged", {
  d <- synthetic()
  set.seed(5); a <- runif(3)
  set.seed(5)
  invisible(validation_report(d$r, d$w, 100, c("ewma", "historical"),
                              n_sim = 199, seed = 1))
  b <- runif(3)
  expect_identical(a, b)
  set.seed(5)
  invisible(validation_report(d$r, d$w, 100, c("ewma", "historical"),
                              n_sim = 199, seed = NULL))
  b <- runif(3)
  expect_false(identical(a, b))
})

test_that("V5 summary column types hold when values are NA", {
  d <- synthetic()
  h <- validation_report(d$r, d$w, 100, "historical", level = 0.95, n_sim = 199)$summary
  expect_identical(h$method, NA_character_)
  expect_identical(h$lambda, NA_real_)
  expect_identical(h$ridge, NA_real_)
  expect_identical(h$cesr_exceptions, NA_integer_)
  expect_identical(h$cesr_breach, NA)
  expect_identical(h$basel_zone, NA_character_)
  expect_identical(h$basel_plus_factor, NA_real_)
  s <- validation_report(d$r, d$w, 100, "sample", n_sim = 199)$summary
  expect_identical(s$lambda, NA_real_)
  expect_identical(s$ridge, 0)
})

test_that("V6 every validation rule raises its error, in the specified order", {
  d <- synthetic()
  vr <- function(models, ...) validation_report(d$r, d$w, 100, models, n_sim = 199, ...)
  m0 <- "models must be a non-empty character vector or a non-empty list"
  expect_error(vr(character(0)), m0, fixed = TRUE)
  expect_error(vr(list()), m0, fixed = TRUE)
  expect_error(vr(NULL), m0, fixed = TRUE)
  expect_error(vr(1), m0, fixed = TRUE)
  expect_error(vr(c("ewma", NA)), "models must not contain NA", fixed = TRUE)
  expect_error(vr(c("ewma", "foo")),
               "model 'foo': unknown model; use one of sample, ewma, lw_identity, lw_cc, rmt_clip, historical",
               fixed = TRUE)
  mn <- "every element of models must have a non-empty name"
  expect_error(vr(list(list(method = "ewma"))), mn, fixed = TRUE)
  expect_error(vr(list(a = list(method = "ewma"), list(method = "sample"))), mn,
               fixed = TRUE)
  expect_error(vr(stats::setNames(list(list(method = "ewma")), NA)), mn, fixed = TRUE)
  expect_error(vr(c("ewma", "ewma")), "model names must be unique", fixed = TRUE)
  expect_error(vr(list(a = list(method = "ewma"), a = list(method = "sample"))),
               "model names must be unique", fixed = TRUE)
  expect_error(vr(list(a = "ewma")), "model 'a': must be a list", fixed = TRUE)
  me <- "model 'a': every element must be named"
  expect_error(vr(list(a = list("ewma"))), me, fixed = TRUE)
  expect_error(vr(list(a = list(method = "ewma", 1))), me, fixed = TRUE)
  expect_error(vr(list(a = list(method = "ewma", method = "sample"))),
               "model 'a': duplicated element(s) method", fixed = TRUE)
  expect_error(vr(list(a = list(method = "ewma", foo = 1, bar = 2))),
               "model 'a': unknown element(s) foo, bar; allowed: type, method, lambda, ridge",
               fixed = TRUE)
  mt <- 'model \'a\': type must be "parametric" or "historical"'
  expect_error(vr(list(a = list(type = "x"))), mt, fixed = TRUE)
  expect_error(vr(list(a = list(type = NA_character_))), mt, fixed = TRUE)
  expect_error(vr(list(a = list(type = c("parametric", "historical")))), mt, fixed = TRUE)
  mh <- "model 'a': a historical model takes no method, lambda or ridge"
  expect_error(vr(list(a = list(type = "historical", method = "sample"))), mh, fixed = TRUE)
  expect_error(vr(list(a = list(type = "historical", ridge = 0))), mh, fixed = TRUE)
  mm <- "model 'a': a parametric model needs method, one of sample, ewma, lw_identity, lw_cc, rmt_clip"
  expect_error(vr(list(a = list())), mm, fixed = TRUE)
  expect_error(vr(list(a = list(type = "parametric", method = "foo"))), mm, fixed = TRUE)
  expect_error(vr(list(a = list(method = c("ewma", "sample")))), mm, fixed = TRUE)
  expect_error(vr(list(a = list(method = NA_character_))), mm, fixed = TRUE)
  expect_error(vr(list(a = list(method = "sample", lambda = 0.9))),
               'model \'a\': lambda applies only to method "ewma"', fixed = TRUE)
  ml <- "model 'a': lambda must be a single number in (0, 1)"
  for (l in list(0, 1, "a", c(0.9, 0.8), NA_real_))
    expect_error(vr(list(a = list(method = "ewma", lambda = l))), ml, fixed = TRUE)
  mr <- "model 'a': ridge must be a single finite number >= 0"
  for (rg in list(-1, Inf, "a", c(0, 1)))
    expect_error(vr(list(a = list(method = "sample", ridge = rg))), mr, fixed = TRUE)
  mlev <- "level must be a single number in (0.5, 1)"
  expect_error(vr("ewma", level = 0.5), mlev, fixed = TRUE)
  expect_error(vr("ewma", level = 1), mlev, fixed = TRUE)
  expect_error(vr("ewma", level = "a"), mlev, fixed = TRUE)
  expect_error(validation_report(d$r, d$w, 100, "ewma", n_sim = 98),
               "n_sim must be a single integer-valued number >= 99", fixed = TRUE)
  expect_error(validation_report(d$r, d$w, 100, "ewma", n_sim = 199, seed = "a"),
               "seed must be NULL or a single finite number", fixed = TRUE)
  # order: models, then level, all before var_forecast()
  expect_error(validation_report("x", d$w, 10, models = "foo"),
               "model 'foo': unknown model; use one of sample, ewma, lw_identity, lw_cc, rmt_clip, historical",
               fixed = TRUE)
  expect_error(validation_report("x", d$w, 10, level = 2), mlev, fixed = TRUE)
  expect_error(validation_report(d$r, d$w, 1, "ewma", n_sim = 199),
               "window must be a single integer-valued number with 2 <= window < nrow(returns)",
               fixed = TRUE)
})

test_that("V7 print shows the header, every model and the loss ranking", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("report.json")
  cs <- fx$cases$A_regime_99
  rep <- validation_report(cs$returns, cs$weights, cs$window, cs$models,
                           cs$level, n_sim = 199)
  out <- capture.output(vis <- withVisible(print(rep)))
  expect_identical(out[1], "VaR validation report: level 0.99, window 250, 350 forecasts, 6 models")
  txt <- paste(out, collapse = "\n")
  for (m in cs$models) expect_true(grepl(m, txt, fixed = TRUE), info = m)
  expect_true(grepl("BREACH", txt, fixed = TRUE))
  expect_true(grepl("Lowest quantile loss: ewma", txt, fixed = TRUE))
  expect_false(vis$visible)
  expect_identical(vis$value, rep)
  cb <- fx$cases$B_matrix_95
  rb <- validation_report(cb$returns, cb$weights, cb$window, cb$models,
                          cb$level, n_sim = 199)
  expect_true(grepl("n/a", paste(capture.output(print(rb)), collapse = "\n"),
                    fixed = TRUE))
})
