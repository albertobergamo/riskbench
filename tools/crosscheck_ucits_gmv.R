# Independent cross-check of ucits_gmv() (not run by R CMD check; tools/ is in
# .Rbuildignore). The reference shares no code with R/ucits.R or
# tools/oracle_ucits_gmv.R and uses different solvers: enumeration of every set
# S of large issuers with |S| <= k_max (largest k with k * single < aggregate),
# one QP per set,
#   min w' sigma w  s.t.  sum w = 1, 0 <= w <= upper,
#   e_g <= max (g in S), e_g <= single (g not in S), sum_{g in S} e_g <= aggregate,
# solved by OSQP (eps_abs = eps_rel = 1e-10, polishing, max_iter = 1e5; OSQP 1.0
# names the `polish` setting `polishing`). A QP whose OSQP status is not
# "solved" is re-solved by Clarabel (tolerances 1e-10; "AlmostSolved" is re-solved
# at Clarabel's default 1e-8; any other outcome is an error). Sets whose largest
# attainable total, sum_{g not in S} min(single, U_g) + min(aggregate,
# sum_{g in S} min(max, U_g)) with U_g the summed upper bounds of issuer g, is
# below 1 - 1e-12 are infeasible and skipped; every other set is solved.
# Criteria: same support (exposure > single + 1e-9) and relative objective gap
# <= 1e-8. Families: near-tight N = 18 (slack 1e-12, 1e-10, 1e-8, 1e-6; 20 seeds
# each) and tight multi-asset N = 16 issuers over 20 assets (20 seeds); the
# instances are those of tools/validate_ucits_gmv.R (same seeds, re-implemented).
# Requires osqp and clarabel. Run from the package root:
#   Rscript tools/crosscheck_ucits_gmv.R    (details: /tmp/crosscheck_ucits_gmv.log)
suppressMessages(pkgload::load_all(".", quiet = TRUE, export_all = FALSE))
stopifnot(requireNamespace("osqp"), requireNamespace("clarabel"))
cores <- max(1L, parallel::detectCores() - 1L)
GAP <- 1e-8

osqp_pars <- osqp::osqpSettings(eps_abs = 1e-10, eps_rel = 1e-10, polishing = TRUE,
                                max_iter = 100000L, verbose = FALSE)
clarabel_pars <- clarabel::clarabel_control(verbose = FALSE, tol_gap_abs = 1e-10,
                                            tol_gap_rel = 1e-10, tol_feas = 1e-10)
csc <- function(M) as(as(Matrix::Matrix(M, sparse = TRUE), "generalMatrix"), "CsparseMatrix")

# One set S (logical over issuers): returns list(w, status).
solve_set <- function(P, M, upper, ub, agg_row, aggregate) {
  n <- ncol(M)
  A <- rbind(rep(1, n), diag(n), M, agg_row)
  l <- c(1, rep(0, n), rep(-Inf, nrow(M)), if (length(agg_row)) -Inf)
  u <- c(1, upper, ub, if (length(agg_row)) aggregate)
  r <- osqp::solve_osqp(P, rep(0, n), A, l, u, osqp_pars)
  st <- r$info$status
  if (identical(st, "solved")) return(list(w = r$x, status = "osqp:solved"))
  # Clarabel: A x + s = b, s in {0} x R+^m
  Ac <- rbind(rep(1, n), diag(n), -diag(n), M, agg_row)
  bc <- c(1, upper, rep(0, n), ub, if (length(agg_row)) aggregate)
  cr <- clarabel::clarabel(A = csc(Ac), b = bc, q = rep(0, n), P = csc(P),
                           cones = list(z = 1L, l = length(bc) - 1L),
                           control = clarabel_pars)
  cs <- names(clarabel::solver_status_descriptions())[cr$status]
  stat <- paste0("osqp:", st, " -> clarabel:", cs)
  if (identical(cs, "AlmostSolved")) {
    # re-solve at Clarabel's default tolerances (1e-8)
    cr <- clarabel::clarabel(A = csc(Ac), b = bc, q = rep(0, n), P = csc(P),
                             cones = list(z = 1L, l = length(bc) - 1L),
                             control = clarabel::clarabel_control(verbose = FALSE))
    cs <- names(clarabel::solver_status_descriptions())[cr$status]
    stat <- paste0(stat, " -> clarabel(1e-8):", cs)
  }
  # a screened-in set is feasible: never drop it silently
  if (!identical(cs, "Solved")) stop("cross-check: QP not solved (", stat, ")")
  list(w = cr$x, status = stat)
}

crosscheck_gmv <- function(sigma, issuers = NULL, upper = 1, single = 0.05,
                           max = 0.10, aggregate = 0.40) {
  n <- nrow(sigma)
  iss <- if (is.null(issuers)) as.character(seq_len(n)) else as.character(issuers)
  grp <- unique(iss)
  M <- t(vapply(grp, function(g) as.numeric(iss == g), numeric(n)))
  upper <- rep_len(upper, n)
  U <- as.numeric(M %*% upper)
  P <- 2 * sigma / mean(diag(sigma))
  k_max <- sum(seq_along(grp) * single < aggregate)
  best <- list(f = Inf)
  status <- character(0)
  for (k in 0:k_max) {
    sets <- if (k == 0) matrix(integer(0), 0, 1) else utils::combn(length(grp), k)
    for (j in seq_len(ncol(sets))) {
      inS <- seq_along(grp) %in% sets[, j]
      total <- sum(pmin(single, U)[!inS]) + min(aggregate, sum(pmin(max, U)[inS]))
      if (total < 1 - 1e-12) next
      ub <- ifelse(inS, max, single)
      agg_row <- if (k > 0) colSums(M[inS, , drop = FALSE]) else numeric(0)
      s <- solve_set(P, M, upper, ub, agg_row, aggregate)
      status <- c(status, s$status)
      f <- sum(s$w * (sigma %*% s$w))
      if (f < best$f) best <- list(f = f, w = s$w)
    }
  }
  if (!is.finite(best$f)) stop("cross-check: no feasible set")
  e <- as.numeric(M %*% best$w)
  list(objective = best$f, large = grp[e > single + 1e-9], status = table(status))
}

factor_sigma <- function(seed, n) {
  set.seed(seed)
  B <- matrix(rnorm(n * 3), n, 3)
  (B %*% diag(c(0.04, 0.02, 0.01)) %*% t(B) + diag(runif(n, 0.01, 0.05))) * 1e-2
}

compare <- function(id, inst) {
  xc <- tryCatch(do.call(crosscheck_gmv, inst), error = function(e) conditionMessage(e))
  w <- tryCatch(do.call(ucits_gmv, inst), error = function(e) conditionMessage(e))
  if (is.character(xc) || is.character(w)) {
    return(list(row = data.frame(id = id, ok = FALSE, gap = NA, support = FALSE,
                                 msg = paste(if (is.character(xc)) xc, if (is.character(w)) w)),
                status = table(character(0))))
  }
  e <- attr(w, "exposures")
  large <- names(e)[e > inst$single + 1e-9]
  gap <- abs(attr(w, "objective") - xc$objective) / xc$objective
  sup <- setequal(large, xc$large)
  list(row = data.frame(id = id, ok = sup && gap <= GAP, gap = gap, support = sup, msg = ""),
       status = xc$status)
}

families <- list()
for (delta in c(1e-12, 1e-10, 1e-8, 1e-6)) {
  families[[sprintf("near-tight N=18 slack=%g", delta)]] <- lapply(1:20, function(s) {
    seed <- 600000 + 1000 * round(-log10(delta)) + s
    sigma <- factor_sigma(seed, 18)
    set.seed(seed)
    upper <- rep(1, 18)
    j <- sample(18, 2)
    upper[j[1]] <- 0.05 * runif(1, 0.2, 0.8)
    upper[j[2]] <- 0.05 - upper[j[1]] + delta
    list(id = paste0("seed=", seed),
         inst = list(sigma = sigma, issuers = NULL, upper = upper, single = 0.05,
                     max = 0.10, aggregate = 0.40))
  })
}
families[["tight multi N=16 (20 assets)"]] <- lapply(1:20, function(s) {
  seed <- 500000 + s
  sigma <- factor_sigma(seed, 20)
  set.seed(seed)
  iss <- paste0("I", c(1:16, sample(16, 4, replace = TRUE)))
  list(id = paste0("seed=", seed),
       inst = list(sigma = sigma, issuers = iss, upper = 1, single = 0.05, max = 0.10,
                   aggregate = 0.40))
})

log <- file("/tmp/crosscheck_ucits_gmv.log", "w")
fails <- 0
for (fam in names(families)) {
  t0 <- Sys.time()
  out <- parallel::mclapply(families[[fam]], function(x) compare(x$id, x$inst),
                            mc.cores = cores)
  res <- do.call(rbind, lapply(out, `[[`, "row"))
  st <- unlist(lapply(out, function(o) setNames(as.integer(o$status), names(o$status))))
  st <- tapply(st, names(st), sum)
  writeLines(paste(fam, res$id, res$ok, signif(res$gap, 3), res$support, res$msg), log)
  bad <- res$id[!res$ok]
  fails <- fails + length(bad)
  cat(sprintf("%-32s n=%2d fail=%d max_gap=%.2e %4.0fs | QPs: %s%s\n", fam, nrow(res),
              length(bad), suppressWarnings(max(res$gap, na.rm = TRUE)),
              as.numeric(Sys.time() - t0, units = "secs"),
              paste(names(st), st, sep = "=", collapse = ", "),
              if (length(bad)) paste0("  FAILED: ", paste(bad, collapse = " ")) else ""))
}
close(log)
cat("TOTAL FAILURES:", fails, "\n")
