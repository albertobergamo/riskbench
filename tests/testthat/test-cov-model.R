methods_all <- c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip")

fixture_cases <- function() {
  skip_if_not_installed("jsonlite")
  load_fixture("cov_models.json")$cases
}

plain <- function(m) {
  attributes(m) <- list(dim = dim(m))
  m
}

test_that("T1 fixtures match, every case and key", {
  cases <- fixture_cases()
  specs <- list(
    list("sample", list(method = "sample")),
    list("sample_ridge1e-6", list(method = "sample", ridge = 1e-6)),
    list("ewma_0.94", list(method = "ewma", lambda = 0.94)),
    list("ewma_0.94_ridge1e-6", list(method = "ewma", lambda = 0.94, ridge = 1e-6)),
    list("ewma_0.97", list(method = "ewma", lambda = 0.97)),
    list("lw_identity", list(method = "lw_identity")),
    list("lw_cc", list(method = "lw_cc")),
    list("rmt_clip", list(method = "rmt_clip")))
  for (cn in names(cases)) {
    cs <- cases[[cn]]
    r <- as.matrix(cs$returns)
    for (sp in specs) {
      out <- do.call(cov_model, c(list(returns = r), sp[[2]]))
      expect_equal(plain(out), plain(as.matrix(cs[[sp[[1]]]])), tolerance = 1e-10,
                   label = paste(cn, sp[[1]]))
    }
    expect_equal(attr(cov_model(r, "lw_identity"), "shrinkage"), cs$lw_identity_delta,
                 tolerance = 1e-12, label = paste(cn, "lw_identity_delta"))
    expect_equal(attr(cov_model(r, "lw_cc"), "shrinkage"), cs$lw_cc_delta,
                 tolerance = 1e-12, label = paste(cn, "lw_cc_delta"))
  }
})

test_that("T2 symmetry", {
  for (cs in fixture_cases()) {
    r <- as.matrix(cs$returns)
    for (m in methods_all) {
      out <- unname(cov_model(r, m))
      expect_identical(out, t(out))
    }
  }
})

test_that("T3 positive semi-definiteness", {
  for (cs in fixture_cases()) {
    r <- as.matrix(cs$returns)
    for (m in methods_all) {
      ev <- eigen(unname(cov_model(r, m)), symmetric = TRUE, only.values = TRUE)$values
      expect_gte(min(ev), -1e-12 * max(ev))
    }
  }
})

test_that("T4 scale equivariance", {
  for (cs in fixture_cases()) {
    r <- as.matrix(cs$returns)
    for (m in methods_all) {
      a <- cov_model(r, m); b <- cov_model(3 * r, m)
      expect_equal(plain(b), 9 * plain(a), tolerance = 1e-10)
      expect_equal(attr(b, "shrinkage"), attr(a, "shrinkage"))
    }
  }
})

test_that("T5 permutation equivariance", {
  for (cs in fixture_cases()) {
    r <- as.matrix(cs$returns)
    set.seed(42)
    p <- sample(ncol(r))
    for (m in methods_all) {
      a <- plain(cov_model(r, m)); b <- plain(cov_model(r[, p], m))
      expect_equal(b, a[p, p], tolerance = 1e-10)
    }
  }
})

test_that("T6 ridge adds ridge * I", {
  for (cs in fixture_cases()) {
    r <- as.matrix(cs$returns)
    for (m in methods_all) {
      d <- plain(cov_model(r, m, ridge = 1e-4)) - plain(cov_model(r, m))
      expect_equal(d, 1e-4 * diag(ncol(r)), tolerance = 1e-14)
    }
  }
})

test_that("T7 dimnames propagate", {
  set.seed(1)
  r <- matrix(rnorm(30 * 4), 30, 4, dimnames = list(NULL, c("a", "b", "c", "d")))
  for (m in methods_all) {
    expect_identical(dimnames(cov_model(r, m)), list(colnames(r), colnames(r)))
    expect_null(dimnames(cov_model(unname(r), m)))
  }
})

test_that("T8 validation errors", {
  set.seed(1)
  r <- matrix(rnorm(20 * 3), 20, 3)
  expect_error(cov_model(as.data.frame(r)), "numeric matrix")
  expect_error(cov_model(matrix("a", 3, 3)), "numeric matrix")
  expect_error(cov_model(c(1, 2, 3)), "numeric matrix")
  for (bad in c(NA, NaN, Inf, -Inf)) {
    rb <- r; rb[2, 2] <- bad
    expect_error(cov_model(rb), "NA, NaN or infinite")
  }
  expect_error(cov_model(r[1, , drop = FALSE]), "at least 2 rows")
  for (m in c("lw_identity", "lw_cc", "rmt_clip"))
    expect_error(cov_model(r[, 1, drop = FALSE], m), "at least 2 columns")
  expect_no_error(cov_model(r[, 1, drop = FALSE], "sample"))
  expect_no_error(cov_model(r[, 1, drop = FALSE], "ewma"))
  for (l in list(0, 1, -0.1, 1.5, NA_real_, c(0.9, 0.95), "a"))
    expect_error(cov_model(r, "ewma", lambda = l), "lambda")
  expect_no_error(cov_model(r, "sample", lambda = 5))
  for (rg in list(-1, NA_real_, Inf, c(0, 1), "a"))
    expect_error(cov_model(r, ridge = rg), "ridge")
  rz <- r; rz[, 2] <- 1
  expect_error(cov_model(rz, "lw_cc"), "zero-variance")
  expect_error(cov_model(rz, "rmt_clip"), "zero-variance")
  expect_error(cov_model(r, "nope"))
})

test_that("T9 attributes exactly as specified", {
  set.seed(1)
  r <- matrix(rnorm(30 * 4), 30, 4)
  extra <- function(x) sort(setdiff(names(attributes(x)), c("dim", "dimnames")))
  expect_identical(extra(cov_model(r, "sample")), "method")
  expect_identical(extra(cov_model(r, "ewma")), c("lambda", "method"))
  expect_identical(extra(cov_model(r, "lw_identity")), c("method", "shrinkage"))
  expect_identical(extra(cov_model(r, "lw_cc")), c("method", "shrinkage"))
  expect_identical(extra(cov_model(r, "rmt_clip")), "method")
  expect_identical(attr(cov_model(r, "ewma", lambda = 0.9), "lambda"), 0.9)
  for (m in methods_all) expect_identical(attr(cov_model(r, m), "method"), m)
})

test_that("T10 lw_identity returns the sample covariance with shrinkage 0 when it is exactly m I", {
  x <- cbind(c(1, -1, 1, -1), c(1, 1, -1, -1))
  s <- cov_model(x, "lw_identity")
  expect_identical(as.numeric(s), c(1, 0, 0, 1))
  expect_identical(attr(s, "shrinkage"), 0)
})

test_that("T11 lw_cc sets shrinkage to 1 when the target equals the sample covariance", {
  x <- cbind(c(1, -1, 1, -1), c(1, 1, -1, -1))
  s <- cov_model(x, "lw_cc")
  expect_identical(attr(s, "shrinkage"), 1)
})
