skip_if_not_installed("jsonlite")

run_case <- function(cs) {
  ucits_gmv(cs$sigma, cs$issuers, cs$upper, cs$single, cs$max, cs$aggregate)
}

test_that("U1 fixture weights, objectives, exposures and binding match", {
  fx <- load_fixture("ucits_gmv.json")
  for (nm in names(fx$cases)) {
    cs <- fx$cases[[nm]]
    if (isTRUE(cs$infeasible)) next
    w <- run_case(cs)
    expect_lte(max(abs(as.numeric(w) - cs$weights)), 1e-8, label = nm)
    expect_lte(abs(attr(w, "objective") - cs$objective) / cs$objective, 1e-10,
               label = nm)
    ex <- unlist(cs$exposures)
    expect_identical(names(attr(w, "exposures")), names(ex), label = nm)
    expect_lte(max(abs(attr(w, "exposures") - ex)), 1e-8, label = nm)
    expect_identical(attr(w, "binding"), cs$binding, label = nm)
    expect_true(ucits_compliance(w, cs$issuers, cs$single, cs$max,
                                 cs$aggregate)$compliant, label = nm)
  }
})

test_that("U2 the infeasible case is reported", {
  fx <- load_fixture("ucits_gmv.json")
  cs <- fx$cases$infeasible_15issuers
  expect_true(cs$infeasible)
  expect_error(run_case(cs), "no portfolio satisfies the constraints")
})

test_that("U3 ucits_compliance matches the fixture entries", {
  comp <- jsonlite::read_json(test_path("fixtures", "ucits_gmv.json"),
                              simplifyVector = FALSE)$compliance
  expect_length(comp, 4)
  for (k in seq_along(comp)) {
    cc <- comp[[k]]
    r <- ucits_compliance(unlist(cc$weights), unlist(cc$issuers))
    ex <- unlist(cc$exposures)
    info <- paste("entry", k)
    expect_identical(names(r$exposures), names(ex), info = info)
    expect_lte(max(abs(r$exposures - ex)), 1e-12, label = info)
    expect_lte(abs(r$large_share - unlist(cc$large_share)), 1e-12, label = info)
    expect_lte(abs(r$max_exposure - unlist(cc$max_exposure)), 1e-12, label = info)
    expect_identical(r$compliant, unlist(cc$compliant), info = info)
  }
})

# Independent brute force: enumerate every admissible set B of large issuers.
brute_min <- function(sigma, issuers, upper, single, cap, aggregate) {
  S <- sigma / mean(diag(sigma))
  n <- nrow(S)
  lab <- unique(as.character(issuers))
  G <- length(lab)
  A <- outer(lab, as.character(issuers), "==") * 1
  best <- Inf
  for (k in 0:min(G, floor(aggregate / single + 1e-12))) {
    sets <- if (k == 0) list(integer(0)) else utils::combn(G, k, simplify = FALSE)
    for (B in sets) {
      ub <- rep(single, G)
      ub[B] <- cap
      rows <- rbind(rep(1, n), diag(n), -diag(n), -A)
      b <- c(1, rep(0, n), -upper, -ub)
      if (k > 0) {
        rows <- rbind(rows, -colSums(A[B, , drop = FALSE]))
        b <- c(b, -aggregate)
      }
      sol <- tryCatch(quadprog::solve.QP(2 * S, rep(0, n), t(rows), b, meq = 1),
                      error = function(e) NULL)
      if (!is.null(sol)) best <- min(best, sol$value)
    }
  }
  best
}

make_instance <- function(seed, G, n, caps = FALSE) {
  set.seed(seed)
  issuers <- c(seq_len(G), sample(G, n - G, replace = TRUE))
  Fm <- matrix(rnorm(n * 2), n, 2)
  sigma <- (Fm %*% t(Fm) * 0.2 + diag(runif(n, 0.2, 2.5))) * 1e-3
  upper <- rep(1, n)
  if (caps) upper[sample(n, 3)] <- 0.04
  list(sigma = sigma, issuers = issuers, upper = upper)
}

# Thresholds 0.15 / 0.25 / 0.50: with at most 3 large issuers (each above 0.15,
# together at most 0.50) the admissible sets are few; 8-10 issuers stay feasible.
test_that("U4 ucits_gmv equals an independent brute force over large-issuer sets", {
  specs <- list(
    list(seed = 11, G = 8, n = 10, caps = FALSE),
    list(seed = 12, G = 9, n = 11, caps = FALSE),
    list(seed = 13, G = 10, n = 12, caps = TRUE),
    list(seed = 14, G = 10, n = 12, caps = FALSE)
  )
  binding <- logical(length(specs))
  for (k in seq_along(specs)) {
    sp <- specs[[k]]
    ins <- make_instance(sp$seed, sp$G, sp$n, sp$caps)
    w <- ucits_gmv(ins$sigma, ins$issuers, ins$upper, single = 0.15,
                   max = 0.25, aggregate = 0.50)
    bf <- brute_min(ins$sigma, ins$issuers, ins$upper, 0.15, 0.25, 0.50)
    scaled <- attr(w, "objective") / mean(diag(ins$sigma))
    expect_true(is.finite(bf))
    expect_lte(abs(scaled - bf) / bf, 1e-9, label = paste("instance", k))
    binding[k] <- attr(w, "binding")
  }
  expect_true(any(binding))
})

test_that("U5 issuers = NULL is the same as one issuer per asset; names are kept", {
  fx <- load_fixture("ucits_gmv.json")
  cs <- fx$cases$singleton_n32_0
  sg <- cs$sigma
  colnames(sg) <- rownames(sg) <- paste0("A", seq_len(nrow(sg)))
  w0 <- ucits_gmv(sg)
  w1 <- ucits_gmv(sg, seq_len(nrow(sg)))
  expect_lte(max(abs(w0 - w1)), 1e-12)
  expect_identical(names(w0), colnames(sg))
  expect_lte(max(abs(as.numeric(w0) - cs$weights)), 1e-8)
})

test_that("U6 invalid inputs are rejected with informative errors", {
  sg <- diag(6) * 1e-3 + 1e-4
  expect_error(ucits_gmv(1:3), "square numeric matrix")
  asym <- sg
  asym[1, 2] <- asym[1, 2] + 1e-3
  expect_error(ucits_gmv(asym), "symmetric")
  nonfinite <- sg
  nonfinite[1, 1] <- NA
  expect_error(ucits_gmv(nonfinite), "finite")
  npd <- sg
  npd[1, 1] <- -1e-3
  expect_error(ucits_gmv(npd), "ridge")
  sing <- matrix(1e-3, 6, 6)
  expect_error(ucits_gmv(sing), "ridge")
  expect_error(ucits_gmv(sg, issuers = 1:5), "one entry per asset")
  expect_error(ucits_gmv(sg, issuers = c(1:5, NA)), "NA")
  expect_error(ucits_gmv(sg, upper = 0), "upper")
  expect_error(ucits_gmv(sg, upper = 1.5), "upper")
  expect_error(ucits_gmv(sg, upper = c(1, 1)), "upper")
  expect_error(ucits_gmv(sg, single = 0.1, max = 0.1), "single < max")
  expect_error(ucits_gmv(sg, single = 0, max = 0.1), "single < max")
  expect_error(ucits_gmv(sg, max = 1.2), "single < max")
  expect_error(ucits_gmv(sg, aggregate = 0), "aggregate")
  expect_error(ucits_gmv(sg, aggregate = 1.1), "aggregate")
  expect_error(ucits_compliance("a"), "weights")
  expect_error(ucits_compliance(c(0.5, NA)), "weights")
  expect_error(ucits_compliance(c(0.5, 0.5), issuers = 1), "one entry per asset")
  expect_error(ucits_compliance(c(0.5, 0.5), tol = -1), "tol")
})

test_that("U7 attributes are consistent", {
  fx <- load_fixture("ucits_gmv.json")
  for (nm in c("grouped_n20_17issuers_0", "asset_caps_1", "nonbinding_n30")) {
    cs <- fx$cases[[nm]]
    w <- run_case(cs)
    e <- attr(w, "exposures")
    nd <- attr(w, "nodes")
    expect_true(nd >= 1 && nd == round(nd), label = nm)
    expect_identical(names(e), unique(cs$issuers), label = nm)
    expect_equal(attr(w, "large_share"), sum(e[e > cs$single + 1e-9]),
                 tolerance = 1e-12)
    expect_equal(sum(w), 1, tolerance = 1e-12)
  }
})

test_that("U8 an exposure equal to single is not large", {
  r <- ucits_compliance(rep(0.05, 20), seq_len(20))
  expect_equal(r$large_share, 0)
  expect_true(r$compliant)
  r2 <- ucits_compliance(c(0.5, 0.5), c("a", "b"))
  expect_false(r2$compliant)
})

test_that("U9 error paths: node limit, no free issuer, post-condition", {
  fx <- load_fixture("ucits_gmv.json")
  cs <- fx$cases$singleton_n32_0
  expect_true(cs$binding)
  w <- run_case(cs)
  expect_gt(attr(w, "nodes"), 1)
  local({
    local_mocked_bindings(ucits_max_nodes = function() 1)
    expect_error(run_case(cs), "branch and bound exceeded 1 nodes", fixed = TRUE)
  })
  sigma20 <- diag(seq(1, 2, length.out = 20)) * 1e-4
  local({
    local_mocked_bindings(ucits_node = function(S, upper, A, state, ...)
      list(w = c(0.5, 0.5, rep(0, ncol(A) - 2)), f = 0))
    expect_error(ucits_gmv(sigma20),
                 "numerical failure: infeasible relaxation point with no free issuer to branch on",
                 fixed = TRUE)
  })
  local({
    local_mocked_bindings(ucits_polish = function(S, upper, A, ...)
      c(1, rep(0, ncol(A) - 1)))
    expect_error(ucits_gmv(sigma20),
                 "numerical failure: returned weights violate the constraints",
                 fixed = TRUE)
  })
})

test_that("U10 an infeasible root is reported", {
  expect_error(ucits_gmv(diag(5) * 1e-4), "no portfolio satisfies the constraints",
               fixed = TRUE)
})

test_that("U11 non-finite thresholds are rejected", {
  sigma20 <- diag(seq(1, 2, length.out = 20)) * 1e-4
  msg <- "`single`, `max` and `aggregate` must be single finite numbers"
  expect_error(ucits_gmv(sigma20, single = NA_real_), msg, fixed = TRUE)
  expect_error(ucits_gmv(sigma20, max = Inf), msg, fixed = TRUE)
  expect_error(ucits_gmv(sigma20, aggregate = NaN), msg, fixed = TRUE)
})
