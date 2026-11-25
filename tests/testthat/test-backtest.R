close <- function(a, b, tol = 1e-9) abs(a - b) <= tol * max(1, abs(b))

or_na <- function(v, na) if (is.null(v)) na else v

test_that("B1 deterministic fixture values match for every case", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("backtests.json")
  for (nm in names(fx$cases)) {
    cs <- fx$cases[[nm]]
    r <- backtest_var(cs$exceptions, cs$level, n_sim = 99)
    info <- nm
    expect_true(close(r$kupiec$lr, cs$kupiec_lr), info = info)
    expect_true(close(r$kupiec$p_asymptotic, cs$kupiec_p_asymptotic), info = info)
    expect_true(close(r$kupiec$p_exact, cs$kupiec_p_exact), info = info)
    expect_true(close(r$christoffersen$lr_ind, cs$lr_ind), info = info)
    expect_true(close(r$christoffersen$lr_cc, cs$lr_cc), info = info)
    expect_true(close(r$christoffersen$p_ind_asymptotic, cs$p_ind_asymptotic), info = info)
    expect_true(close(r$christoffersen$p_cc_asymptotic, cs$p_cc_asymptotic), info = info)
    expect_true(close(r$rate, cs$rate), info = info)
    expect_true(close(r$expected, cs$expected), info = info)
    expect_identical(r$n, cs$n, info = info)
    expect_identical(r$exceptions, cs$x, info = info)
    expect_identical(r$christoffersen$n00, cs$n00, info = info)
    expect_identical(r$christoffersen$n01, cs$n01, info = info)
    expect_identical(r$christoffersen$n10, cs$n10, info = info)
    expect_identical(r$christoffersen$n11, cs$n11, info = info)
    expect_identical(r$cesr$exceptions,
                     or_na(cs$cesr_exceptions_last250, NA_integer_), info = info)
    expect_identical(r$cesr$breach, or_na(cs$cesr_breach, NA), info = info)
    expect_identical(r$basel$zone, or_na(cs$basel_zone, NA_character_), info = info)
    expect_identical(r$basel$plus_factor,
                     or_na(cs$basel_plus_factor, NA_real_), info = info)
  }
})

test_that("B2 Monte Carlo p-values are within 4 standard errors of the references", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("backtests.json")
  n_sim <- 9999
  tol <- function(r) 4 * sqrt(r * (1 - r) / n_sim) + 2 / n_sim
  for (nm in names(fx$cases)) {
    cs <- fx$cases[[nm]]
    r <- backtest_var(cs$exceptions, cs$level, n_sim = n_sim, seed = 1)
    expect_lte(abs(r$christoffersen$p_cc_mc - cs$p_cc_mc_ref), tol(cs$p_cc_mc_ref),
               label = paste(nm, "p_cc_mc"))
    if (is.null(cs$p_ind_mc_ref)) {
      expect_true(is.na(r$christoffersen$p_ind_mc), info = nm)
    } else {
      expect_false(is.na(r$christoffersen$p_ind_mc), info = nm)
      expect_lte(abs(r$christoffersen$p_ind_mc - cs$p_ind_mc_ref),
                 tol(cs$p_ind_mc_ref), label = paste(nm, "p_ind_mc"))
    }
  }
})

test_that("B3 the +1 rule gives exactly 1 / (n_sim + 1) for extreme cases", {
  skip_if_not_installed("jsonlite")
  fx <- load_fixture("backtests.json")
  for (nm in c("clustered_extreme_n250", "ones_n20_level95")) {
    cs <- fx$cases[[nm]]
    r <- backtest_var(cs$exceptions, cs$level, n_sim = 9999)
    expect_equal(r$christoffersen$p_cc_mc, 1 / 10000, tolerance = 0, info = nm)
  }
})

test_that("B4 seeding is reproducible and leaves the caller's stream unchanged", {
  set.seed(3)
  x <- runif(250) < 0.02
  r1 <- backtest_var(x, 0.99, n_sim = 999, seed = 1)
  r2 <- backtest_var(x, 0.99, n_sim = 999, seed = 1)
  expect_identical(r1, r2)
  set.seed(5); a <- runif(3)
  set.seed(5); invisible(backtest_var(x, 0.99, n_sim = 999, seed = 1)); b <- runif(3)
  expect_identical(a, b)
  set.seed(5); invisible(backtest_var(x, 0.99, n_sim = 999, seed = NULL)); b <- runif(3)
  expect_false(identical(a, b))
})

test_that("B4 a missing .Random.seed stays missing after a seeded call", {
  if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) {
    saved <- get(".Random.seed", envir = globalenv(), inherits = FALSE)
    on.exit(assign(".Random.seed", saved, envir = globalenv()), add = TRUE)
    rm(".Random.seed", envir = globalenv())
  }
  invisible(backtest_var(c(TRUE, FALSE, FALSE, FALSE), 0.9, n_sim = 99, seed = 2))
  expect_false(exists(".Random.seed", envir = globalenv(), inherits = FALSE))
})

test_that("B5 a var_forecast() data frame equals the vector input", {
  set.seed(11)
  r <- matrix(rnorm(300 * 3, sd = 0.01), 300, 3)
  f <- var_forecast(r, rep(1 / 3, 3), 100, level = 0.99)
  expect_identical(backtest_var(f, n_sim = 199),
                   backtest_var(f$exception, 0.99, n_sim = 199))
  expect_identical(backtest_var(f, level = 0.95, n_sim = 199),
                   backtest_var(f$exception, 0.95, n_sim = 199))
})

test_that("B6 basel_zone follows the BCBS table and validates its input", {
  ex <- c(0, 4, 5, 6, 7, 8, 9, 10, 11)
  zones <- c("green", "green", rep("yellow", 5), "red", "red")
  plus <- c(0, 0, 0.40, 0.50, 0.65, 0.75, 0.85, 1, 1)
  for (i in seq_along(ex)) {
    z <- basel_zone(ex[i])
    expect_identical(z$zone, zones[i])
    expect_equal(z$plus_factor, plus[i], tolerance = 0)
  }
  expect_error(basel_zone(-1), "integer-valued")
  expect_error(basel_zone(2.5), "integer-valued")
  expect_error(basel_zone(NA), "integer-valued")
  expect_error(basel_zone(c(1, 2)), "integer-valued")
  expect_error(basel_zone("a"), "integer-valued")
})

test_that("B7 every validation rule raises an error", {
  x <- c(FALSE, TRUE, FALSE, FALSE)
  expect_error(backtest_var(x), "level is required")
  expect_error(backtest_var(c(x, NA), 0.99), "NA")
  expect_error(backtest_var(TRUE, 0.99), "length at least 2")
  expect_error(backtest_var(c(1, 0, 1), 0.99), "logical")
  expect_error(backtest_var(data.frame(a = 1), 0.99), "exception")
  expect_error(backtest_var(data.frame(exception = c(1, 0)), 0.99), "exception")
  expect_error(backtest_var(data.frame(exception = x)), "attribute")
  expect_error(backtest_var(x, 1), "level")
  expect_error(backtest_var(x, 0), "level")
  expect_error(backtest_var(x, c(0.9, 0.95)), "level")
  expect_error(backtest_var(x, "a"), "level")
  expect_error(backtest_var(x, 0.99, n_sim = 98), "n_sim")
  expect_error(backtest_var(x, 0.99, n_sim = 100.5), "n_sim")
  expect_error(backtest_var(x, 0.99, n_sim = c(100, 200)), "n_sim")
  expect_error(backtest_var(x, 0.99, n_sim = NA_real_), "n_sim")
  expect_error(backtest_var(x, 0.99, seed = c(1, 2)), "seed")
  expect_error(backtest_var(x, 0.99, seed = Inf), "seed")
  expect_error(backtest_var(x, 0.99, seed = "a"), "seed")
})

test_that("B8 print shows the main sections and returns its argument invisibly", {
  set.seed(2)
  x <- runif(300) < 0.02
  bt <- backtest_var(x, 0.99, n_sim = 199)
  expect_output(print(bt), "Kupiec")
  expect_output(print(bt), "Christoffersen")
  expect_output(print(bt), "CESR")
  expect_output(print(bt), "Basel")
  vis <- NULL
  capture.output(vis <- withVisible(print(bt)))
  expect_false(vis$visible)
  out <- vis
  expect_identical(out$value, bt)
  bt2 <- backtest_var(x[1:100], 0.95, n_sim = 199)
  expect_output(print(bt2), "not applicable")
})
