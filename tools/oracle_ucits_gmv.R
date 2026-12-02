# Enumeration oracle for riskbench::ucits_gmv() (R + quadprog only).
#
# Every issuer set S with |S| <= k_max (largest k with k * single < aggregate)
# is a candidate set of large issuers. For each S the convex QP
#   min w' sigma w  s.t.  sum(w) = 1, 0 <= w <= upper,
#   e_g <= max (g in S), e_g <= single (g not in S), sum_{g in S} e_g <= aggregate
# is solved; the optimum is the best S. Sets whose caps cannot sum to 1 are
# screened out. When the caps of S sum to exactly 1 (tolerance 1e-12) the
# feasible set has no interior and quadprog may reject the inequality form;
# the QP is then solved with the implied equalities instead: issuers outside S
# at min(single, U_g), and either every issuer in S at min(max, U_g) (when
# these sum to at most `aggregate`) or the exposures in S summing to
# `aggregate` with e_g <= min(max, U_g). Any other QP failure on a screened-in
# set is an error: the oracle never drops a candidate silently.
#
# Usage: source("tools/oracle_ucits_gmv.R"); oracle_ucits_gmv(sigma, issuers, ...)

oracle_ucits_gmv <- function(sigma, issuers = NULL, upper = 1, single = 0.05,
                             max = 0.10, aggregate = 0.40, tight_tol = 1e-12) {
  n <- nrow(sigma)
  iss <- if (is.null(issuers)) as.character(seq_len(n)) else as.character(issuers)
  lab <- unique(iss)
  G <- length(lab)
  A <- outer(lab, iss, "==") * 1
  upper <- rep_len(as.numeric(upper), n)
  U <- as.numeric(A %*% upper)
  c_big <- pmin(max, U)
  c_small <- pmin(single, U)
  S <- sigma / mean(diag(sigma))
  k_max <- 0L
  while (k_max + 1L <= G && (k_max + 1L) * single < aggregate) k_max <- k_max + 1L

  best <- list(objective = Inf)
  n_qp <- 0L
  n_tight <- 0L
  for (k in 0:k_max) {
    sets <- if (k == 0L) matrix(integer(0), 0, 1) else utils::combn(G, k)
    tot_small <- sum(c_small)
    totals <- vapply(seq_len(ncol(sets)), function(j) {
      s <- sets[, j]
      min(aggregate, sum(c_big[s])) + tot_small - sum(c_small[s])
    }, numeric(1))
    for (j in which(totals >= 1 - tight_tol)) {
      inS <- seq_len(G) %in% sets[, j]
      r <- oracle_set_qp(S, A, upper, U, inS, c_big, c_small, single, max,
                         aggregate, totals[j], tight_tol)
      n_qp <- n_qp + 1L
      n_tight <- n_tight + r$tight
      w <- r$w
      f <- as.numeric(crossprod(w, sigma %*% w))
      if (f < best$objective) {
        best <- list(objective = f, weights = w, set = lab[inS])
      }
    }
  }
  if (!is.finite(best$objective)) stop("oracle: no feasible issuer set", call. = FALSE)
  e <- as.numeric(A %*% best$weights)
  names(e) <- lab
  best$exposures <- e
  best$large <- lab[e > single + 1e-9]
  best$n_qp <- n_qp
  best$n_tight <- n_tight
  best$k_max <- k_max
  best
}

oracle_set_qp <- function(S, A, upper, U, inS, c_big, c_small, single, max,
                          aggregate, total, tight_tol) {
  n <- ncol(A)
  ub <- ifelse(inS, max, single)
  rows <- rbind(rep(1, n), diag(n), -diag(n), -A)
  b <- c(1, rep(0, n), -upper, -ub)
  if (any(inS)) {
    rows <- rbind(rows, -colSums(A[inS, , drop = FALSE]))
    b <- c(b, -aggregate)
  }
  sol <- tryCatch(quadprog::solve.QP(2 * S, rep(0, n), t(rows), b, meq = 1)$solution,
                  error = function(e) NULL)
  if (!is.null(sol)) return(list(w = sol, tight = FALSE))
  if (abs(total - 1) > tight_tol) {
    stop("oracle: QP failed on a non-tight issuer set {",
         paste(which(inS), collapse = ","), "}", call. = FALSE)
  }
  determined <- sum(c_big[inS]) <= aggregate + tight_tol
  fixed <- !inS | determined
  target <- ifelse(inS, c_big, c_small)
  list(w = oracle_tight_qp(S, A, upper, U, fixed, target, c_big, aggregate, tight_tol),
       tight = TRUE)
}

# Minimum variance on a tight set: exposures of `fixed` issuers equal `target`;
# the other issuers (the group) have exposures summing to `group_total`, each
# at most `c_big`.
oracle_tight_qp <- function(S, A, upper, U, fixed, target, c_big, group_total,
                            tight_tol) {
  n <- ncol(A)
  w <- numeric(n)
  pinned_g <- fixed & (rowSums(A) == 1 | target >= U - tight_tol)
  for (g in which(pinned_g)) {
    idx <- which(A[g, ] == 1)
    w[idx] <- if (length(idx) == 1L) target[g] else upper[idx] * target[g] / U[g]
  }
  fr <- colSums(A[!pinned_g, , drop = FALSE]) > 0
  if (!any(fr)) return(w)
  nf <- sum(fr)
  eq_g <- fixed & !pinned_g
  grp <- !fixed
  rows <- rbind(A[eq_g, fr, drop = FALSE])
  b <- target[eq_g]
  if (any(grp)) {
    rows <- rbind(rows, colSums(A[grp, fr, drop = FALSE]), -A[grp, fr, drop = FALSE])
    b <- c(b, group_total, -c_big[grp])
  }
  meq <- sum(eq_g) + any(grp)
  rows <- rbind(rows, diag(nf), -diag(nf))
  b <- c(b, rep(0, nf), -upper[fr])
  d <- -2 * as.numeric(S[fr, !fr, drop = FALSE] %*% w[!fr])
  sol <- quadprog::solve.QP(2 * S[fr, fr, drop = FALSE], d, t(rows), b,
                            meq = meq)$solution
  w[fr] <- sol
  w
}
