test_that("U3 forecasts match fixtures", {
  skip_if_not_installed("jsonlite")
  fx <- jsonlite::read_json(test_path("fixtures", "var_models.json"))
  ret <- do.call(rbind, lapply(fx$forecast_returns, unlist))
  wmat <- do.call(rbind, lapply(fx$forecast_weights_matrix, unlist))
  expect_gt(length(fx$forecast), 0)
  for (cs in fx$forecast) {
    k <- nrow(ret) - cs$window
    w <- if (cs$weights == "constant") rep(1 / 6, 6) else wmat[seq_len(k), ]
    args <- list(returns = ret, weights = w, window = cs$window,
                 type = cs$type, level = cs$level)
    if (cs$type == "parametric") args$method <- cs$method
    if (!is.null(cs[["lambda"]])) args$lambda <- cs[["lambda"]]
    if (!is.null(cs[["ridge"]])) args$ridge <- cs[["ridge"]]
    out <- do.call(var_forecast, args)
    expect_equal(out$var, unlist(cs$var), tolerance = 1e-10)
    expect_equal(out$realised, unlist(cs$realised), tolerance = 1e-10)
    expect_identical(out$exception, unlist(cs$exception))
    expect_identical(out$index, as.integer(unlist(cs$index)))
  }
})

test_that("U4 no look-ahead", {
  set.seed(11)
  r <- matrix(rnorm(80 * 3, sd = 0.01), 80, 3)
  w <- c(0.5, 0.3, 0.2)
  window <- 20
  k <- 10
  t <- window + k
  for (type in c("parametric", "historical")) {
    base <- var_forecast(r, w, window, type = type, level = 0.95)
    r2 <- r
    r2[t, ] <- r2[t, ] + 0.5
    pert <- var_forecast(r2, w, window, type = type, level = 0.95)
    expect_identical(pert$var[seq_len(k)], base$var[seq_len(k)])
    expect_false(identical(pert$realised[k], base$realised[k]))
  }
})

test_that("U5 strict exception tie", {
  r <- matrix(c(-0.03, 0.01, 0.02, 0, -0.03), ncol = 1)
  out <- var_forecast(r, 1, window = 4, type = "historical", level = 0.9)
  expect_equal(nrow(out), 1L)
  expect_equal(out$var, 0.03)
  expect_equal(out$realised, -0.03)
  expect_false(out$exception)
})

test_that("U6 label column and attributes", {
  set.seed(3)
  r <- matrix(rnorm(40 * 2, sd = 0.01), 40, 2)
  w <- c(0.5, 0.5)
  a <- var_forecast(r, w, 10)
  expect_identical(names(a), c("index", "realised", "var", "exception"))
  rownames(r) <- paste0("d", 1:40)
  b <- var_forecast(r, w, 10, level = 0.95, lambda = 0.9)
  expect_identical(names(b), c("index", "label", "realised", "var", "exception"))
  expect_identical(b$label, rownames(r)[b$index])
  expect_identical(b$index, 11:40)
  expect_setequal(names(attributes(b)), c("names", "class", "row.names",
                                          "type", "method", "level", "window"))
  expect_identical(attr(b, "type"), "parametric")
  expect_identical(attr(b, "method"), "ewma")
  expect_equal(attr(b, "level"), 0.95)
  expect_equal(attr(b, "window"), 10)
  h <- var_forecast(r, w, 10, type = "historical", method = "sample")
  expect_identical(attr(h, "type"), "historical")
  expect_identical(attr(h, "method"), NA_character_)
  expect_setequal(names(attributes(h)), c("names", "class", "row.names",
                                          "type", "method", "level", "window"))
})

test_that("U7b input validation of var_forecast", {
  set.seed(5)
  r <- matrix(rnorm(30 * 3, sd = 0.01), 30, 3)
  w <- rep(1 / 3, 3)
  expect_error(var_forecast(as.data.frame(r), w, 10), "numeric matrix")
  expect_error(var_forecast(matrix("a", 30, 3), w, 10), "numeric matrix")
  r_na <- r; r_na[3, 2] <- NA
  expect_error(var_forecast(r_na, w, 10), "NA")
  r_inf <- r; r_inf[3, 2] <- Inf
  expect_error(var_forecast(r_inf, w, 10), "infinite")
  expect_error(var_forecast(r, w, 1), "window")
  expect_error(var_forecast(r, w, 30), "window")
  expect_error(var_forecast(r, w, 10.5), "window")
  expect_error(var_forecast(r, w, c(10, 11)), "window")
  expect_error(var_forecast(r, w, NA_real_), "window")
  expect_error(var_forecast(r, w, "a"), "window")
  expect_error(var_forecast(r, w[1:2], 10), "weights")
  expect_error(var_forecast(r, c(w[1:2], NA), 10), "weights")
  expect_error(var_forecast(r, "a", 10), "weights")
  expect_error(var_forecast(r, matrix(1 / 3, 19, 3), 10), "weights")
  expect_error(var_forecast(r, matrix(1 / 3, 20, 2), 10), "weights")
  wm <- matrix(1 / 3, 20, 3); wm[2, 2] <- Inf
  expect_error(var_forecast(r, wm, 10), "weights")
  expect_error(var_forecast(r, w, 10, type = "foo"), "arg")
  expect_error(var_forecast(r, w, 10, method = "foo"), "arg")
  expect_error(var_forecast(r, w, 10, lambda = 1), "lambda")
  expect_error(var_forecast(r, w, 10, ridge = -1), "ridge")
  expect_error(var_forecast(r, w, 10, level = 0.4), "level")
  expect_error(var_forecast(r, w, 10, type = "historical", level = 1), "level")
  # method, lambda, ridge are ignored for historical
  expect_error(var_forecast(r, w, 10, type = "historical", method = "foo",
                            lambda = 5, ridge = -1), NA)
})
