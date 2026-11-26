load_var_fixture <- function() {
  jsonlite::read_json(test_path("fixtures", "var_models.json"))
}
to_mat <- function(rows) do.call(rbind, lapply(rows, function(r) unlist(r)))

test_that("U1 parametric VaR and ES match fixtures", {
  skip_if_not_installed("jsonlite")
  fx <- load_var_fixture()$parametric
  expect_gt(length(fx), 0)
  for (cs in fx) {
    sigma <- to_mat(cs$sigma)
    w <- unlist(cs$weights)
    mu <- if (is.null(cs$mu)) NULL else unlist(cs$mu)
    expect_equal(var_parametric(sigma, w, cs$level, cs$horizon, mu), cs$var,
                 tolerance = 1e-12)
    expect_equal(es_parametric(sigma, w, cs$level, cs$horizon, mu), cs$es,
                 tolerance = 1e-12)
  }
})

test_that("U2 historical VaR and ES match fixtures", {
  skip_if_not_installed("jsonlite")
  fx <- load_var_fixture()$historical
  expect_gt(length(fx), 0)
  for (cs in fx) {
    r <- unlist(cs$returns)
    expect_equal(var_historical(r, cs$level), cs$var, tolerance = 1e-12)
    expect_equal(es_historical(r, cs$level), cs$es, tolerance = 1e-12)
  }
})

test_that("U7a input validation of the point functions", {
  s <- matrix(c(4e-4, 1e-4, 1e-4, 9e-4), 2)
  w <- c(0.5, 0.5)
  for (f in list(var_parametric, es_parametric)) {
    expect_error(f(s[, 1, drop = FALSE], w), "square matrix")
    expect_error(f(matrix(c(1L, 0L, 0L, 1L), 2), w), NA)
    expect_error(f("a", w), "square matrix")
    expect_error(f(matrix(c(1, 2, 3, 4, 5, 6), 2), w), "square matrix")
    expect_error(f(matrix(c(1, NA, NA, 1), 2), w), "finite")
    expect_error(f(matrix(c(1, Inf, Inf, 1), 2), w), "finite")
    expect_error(f(matrix(c(1, 0.5, 0.6, 1), 2), w), "symmetric")
    expect_error(f(s, c(1, 2, 3)), "weights")
    expect_error(f(s, c(1, NA)), "weights")
    expect_error(f(s, "a"), "weights")
    expect_error(f(s, w, mu = c(0, 0, 0)), "mu")
    expect_error(f(s, w, mu = c(0, NA)), "mu")
    expect_error(f(s, w, level = 0.5), "level")
    expect_error(f(s, w, level = 1), "level")
    expect_error(f(s, w, level = c(0.9, 0.95)), "level")
    expect_error(f(s, w, level = NA_real_), "level")
    expect_error(f(s, w, level = "a"), "level")
    expect_error(f(s, w, horizon = 0), "horizon")
    expect_error(f(s, w, horizon = -1), "horizon")
    expect_error(f(s, w, horizon = c(1, 2)), "horizon")
    expect_error(f(s, w, horizon = Inf), "horizon")
    expect_error(f(matrix(c(1, -1 - 1e-10, -1 - 1e-10, 1), 2), c(1, 1)),
                 "portfolio variance is negative")
  }
  expect_equal(var_parametric(matrix(c(1, -1 - 1e-14, -1 - 1e-14, 1), 2),
                              c(1, 1)), 0)
  expect_equal(es_parametric(matrix(c(1, -1 - 1e-14, -1 - 1e-14, 1), 2),
                             c(1, 1)), 0)
  r <- c(-0.02, 0.01, 0.03, -0.01)
  for (f in list(var_historical, es_historical)) {
    expect_error(f(numeric(0)), "returns")
    expect_error(f(c(r, NA)), "returns")
    expect_error(f(c(r, Inf)), "returns")
    expect_error(f("a"), "returns")
    expect_error(f(r, level = 0), "level")
    expect_error(f(r, level = 1), "level")
    expect_error(f(r, level = c(0.9, 0.95)), "level")
    expect_error(f(r, level = NA_real_), "level")
  }
})

test_that("U8 relations between the measures", {
  s <- matrix(c(4e-4, 1e-4, 1e-4, 9e-4), 2)
  w <- c(0.6, 0.4)
  for (lv in c(0.9, 0.95, 0.99))
    expect_gte(es_parametric(s, w, lv), var_parametric(s, w, lv))
  expect_equal(var_parametric(s, w, 0.99, horizon = 4),
               2 * var_parametric(s, w, 0.99, horizon = 1))
  expect_equal(var_parametric(s, 3 * w, 0.99), 3 * var_parametric(s, w, 0.99))
  set.seed(7)
  r <- rnorm(400, sd = 0.01)
  for (lv in c(0.9, 0.95, 0.99))
    expect_gte(es_historical(r, lv), var_historical(r, lv))
})

test_that("U9 historical VaR, ES and forecast at near-integer n p match exactly", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("quantile_edges.json")
  pts <- fx$points
  expect_identical(nrow(pts), 9L)
  for (i in seq_len(nrow(pts))) {
    r <- pts$returns[[i]]
    info <- paste("point", i)
    expect_identical(var_historical(r, pts$level[i]), pts$var[i], info = info)
    expect_equal(es_historical(r, pts$level[i]), pts$es[i], tolerance = 1e-12,
                 info = info)
  }
  fc <- fx$forecast
  out <- var_forecast(matrix(fc$returns), 1, fc$window, type = "historical",
                      level = fc$level)
  expect_identical(out$var, fc$var)
  expect_identical(out$realised, fc$realised)
  expect_identical(out$exception, fc$exception)
  expect_identical(out$index, fc$index)
})
