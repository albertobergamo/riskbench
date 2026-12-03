# Validation of ucits_gmv() against full enumeration (not run by R CMD check).
#
# Run from the package root:  Rscript tools/validate_ucits_gmv.R
# Prints one line per family; per-instance details go to
# /tmp/validate_ucits_gmv_detail.log. A failure is a package error, a support
# mismatch (large issuers: exposure > single + 1e-9) or a relative objective
# gap above 1e-8.

suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = FALSE))
source("tools/oracle_ucits_gmv.R")
cores <- max(1L, parallel::detectCores() - 1L)
detail <- file("/tmp/validate_ucits_gmv_detail.log", "w")
GAP <- 1e-8

factor_sigma <- function(seed, n) {
  set.seed(seed)
  B <- matrix(rnorm(n * 3), n, 3)
  (B %*% diag(c(0.04, 0.02, 0.01)) %*% t(B) + diag(runif(n, 0.01, 0.05))) * 1e-2
}

# Tight single-asset budget: the optimum is the best of the C(N, k) vertices.
closed_form <- function(sigma, single, cap, k) {
  N <- nrow(sigma)
  sets <- utils::combn(N, k)
  d <- cap - single
  r <- rowSums(sigma)
  t2 <- colSums(matrix(r[sets], nrow = k))
  t3 <- 0
  for (a in seq_len(k)) for (b in seq_len(k)) t3 <- t3 + sigma[cbind(sets[a, ], sets[b, ])]
  f <- single^2 * sum(sigma) + 2 * single * d * t2 + d^2 * t3
  j <- which.min(f)
  w <- rep(single, N)
  w[sets[, j]] <- cap
  list(objective = sum(w * (sigma %*% w)), large = as.character(sets[, j]))
}

compare <- function(id, run_pkg, ref, single) {
  ref <- tryCatch(ref, error = function(e) conditionMessage(e))
  if (is.character(ref)) {
    return(data.frame(id = id, ok = FALSE, gap = NA, support = FALSE, nodes = NA,
                      msg = ref))
  }
  w <- tryCatch(run_pkg(), error = function(e) conditionMessage(e))
  if (is.character(w)) {
    return(data.frame(id = id, ok = FALSE, gap = NA, support = FALSE, nodes = NA,
                      msg = w))
  }
  e <- attr(w, "exposures")
  large <- names(e)[e > single + 1e-9]
  gap <- abs(attr(w, "objective") - ref$objective) / ref$objective
  sup <- setequal(large, ref$large)
  data.frame(id = id, ok = sup && gap <= GAP, gap = gap, support = sup,
             nodes = attr(w, "nodes"), msg = "")
}

report <- function(family, res, t0) {
  res <- do.call(rbind, res)
  writeLines(paste(family, res$id, res$ok, signif(res$gap, 3), res$support,
                   res$nodes, res$msg), detail)
  bad <- res$id[!res$ok]
  cat(sprintf("%-44s n=%4d  fail=%d  max_gap=%.2e  max_nodes=%s  %.0fs%s\n", family,
              nrow(res), length(bad), suppressWarnings(max(res$gap, na.rm = TRUE)),
              suppressWarnings(max(res$nodes, na.rm = TRUE)),
              as.numeric(Sys.time() - t0, units = "secs"),
              if (length(bad)) paste0("  FAILED: ", paste(head(bad, 10), collapse = " ")) else ""))
  flush.console()
  invisible(length(bad))
}

fails <- 0

# 1. Tight single-asset families, closed-form oracle.
for (fam in list(c(16, 0.05), c(19, 0.04), c(24, 0.03))) {
  N <- fam[1]
  sg <- fam[2]
  t0 <- Sys.time()
  res <- parallel::mclapply(1:300, function(s) {
    seed <- 10000 * N + s
    sigma <- factor_sigma(seed, N)
    compare(paste0("seed=", seed), function() ucits_gmv(sigma, single = sg),
            closed_form(sigma, sg, 0.10, 4), sg)
  }, mc.cores = cores)
  fails <- fails + report(sprintf("tight single N=%d %.2f/0.10/0.40 (closed)", N, sg),
                          res, t0)
}

# 2. Tight multi-asset: 16 issuers over 20 assets, enumeration oracle.
t0 <- Sys.time()
res <- parallel::mclapply(1:100, function(s) {
  seed <- 500000 + s
  sigma <- factor_sigma(seed, 20)
  set.seed(seed)
  iss <- paste0("I", c(1:16, sample(16, 4, replace = TRUE)))
  compare(paste0("seed=", seed), function() ucits_gmv(sigma, iss),
          oracle_ucits_gmv(sigma, iss), 0.05)
}, mc.cores = cores)
fails <- fails + report("tight multi N=16 (20 assets) (oracle)", res, t0)

# 3. Near-tight: 18 single-asset issuers; two assets get upper bounds u1, u2 < single
#    with u1 + u2 = single + delta, so the largest attainable total is 1 + delta.
for (delta in c(1e-12, 1e-10, 1e-8, 1e-6)) {
  t0 <- Sys.time()
  res <- parallel::mclapply(1:50, function(s) {
    seed <- 600000 + 1000 * round(-log10(delta)) + s
    sigma <- factor_sigma(seed, 18)
    set.seed(seed)
    upper <- rep(1, 18)
    j <- sample(18, 2)
    upper[j[1]] <- 0.05 * runif(1, 0.2, 0.8)
    upper[j[2]] <- 0.05 - upper[j[1]] + delta
    compare(paste0("seed=", seed), function() ucits_gmv(sigma, upper = upper),
            oracle_ucits_gmv(sigma, upper = upper), 0.05)
  }, mc.cores = cores)
  fails <- fails + report(sprintf("near-tight N=18 delta=%g (oracle)", delta), res, t0)
}

# 4. Slack: 20 single-asset issuers at the default thresholds.
t0 <- Sys.time()
res <- parallel::mclapply(1:20, function(s) {
  seed <- 700000 + s
  sigma <- factor_sigma(seed, 20)
  compare(paste0("seed=", seed), function() ucits_gmv(sigma),
          oracle_ucits_gmv(sigma), 0.05)
}, mc.cores = cores)
fails <- fails + report("slack N=20 defaults (oracle)", res, t0)

fx <- jsonlite::read_json("tests/testthat/fixtures/ucits_gmv.json", simplifyVector = TRUE)

# 5. Relative 1e-12 symmetric perturbations of sigma on tight_16issuers_0.
cs <- fx$cases$tight_16issuers_0
ref <- oracle_ucits_gmv(cs$sigma, cs$issuers, cs$upper, cs$single, cs$max, cs$aggregate)
t0 <- Sys.time()
res <- parallel::mclapply(1:100, function(s) {
  set.seed(800000 + s)
  Z <- matrix(rnorm(length(cs$sigma)), nrow(cs$sigma))
  Z <- (Z + t(Z)) / 2
  sigma <- cs$sigma * (1 + 1e-12 * Z)
  r <- compare(paste0("seed=", 800000 + s),
               function() ucits_gmv(sigma, cs$issuers, cs$upper, cs$single, cs$max,
                                    cs$aggregate),
               ref, cs$single)
  r$ok <- r$support  # only the support is required to stay fixed here
  r
}, mc.cores = cores)
fails <- fails + report("tight_16issuers_0 sigma x (1 + 1e-12 Z)", res, t0)

# 6. Every enumerable fixture case (at most 2e5 candidate issuer sets).
t0 <- Sys.time()
res <- list()
skipped <- character(0)
for (nm in names(fx$cases)) {
  cs <- fx$cases[[nm]]
  G <- length(unique(cs$issuers))
  k_max <- sum(seq_len(G) * cs$single < cs$aggregate)
  if (sum(choose(G, 0:k_max)) > 2e5) {
    skipped <- c(skipped, nm)
    next
  }
  run <- function() ucits_gmv(cs$sigma, cs$issuers, cs$upper, cs$single, cs$max,
                              cs$aggregate)
  if (isTRUE(cs$infeasible)) {
    p <- tryCatch({run(); "solved"}, error = function(e) "error")
    o <- tryCatch({oracle_ucits_gmv(cs$sigma, cs$issuers, cs$upper, cs$single, cs$max,
                                    cs$aggregate); "solved"}, error = function(e) "error")
    res[[nm]] <- data.frame(id = nm, ok = p == "error" && o == "error", gap = NA,
                            support = NA, nodes = NA, msg = "infeasible")
    next
  }
  res[[nm]] <- compare(nm, run, oracle_ucits_gmv(cs$sigma, cs$issuers, cs$upper,
                                                 cs$single, cs$max, cs$aggregate),
                       cs$single)
}
fails <- fails + report(sprintf("fixtures (%s)", paste(names(res), collapse = ",")),
                        res, t0)
cat("fixtures skipped (not enumerable):", paste(skipped, collapse = ", "), "\n")
cat("TOTAL FAILURES:", fails, "\n")
close(detail)
