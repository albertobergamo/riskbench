#' Minimum-variance portfolio under the UCITS 5/10/40 rule
#'
#' `ucits_gmv()` solves, at issuer level,
#' `min w' sigma w` subject to `sum(w) = 1`, `0 <= w_i <= upper_i`, issuer
#' exposures `e_g = sum_{i in g} w_i <= max` and
#' `sum(e_g : e_g > single) <= aggregate`. `ucits_compliance()` checks a given
#' weight vector against the same rules.
#'
#' The solver is a best-first branch and bound over the issuers that may
#' exceed `single`. Every node is a convex quadratic programme solved with
#' [quadprog::solve.QP()] on `sigma / mean(diag(sigma))`: issuers that are
#' still undecided enter the aggregate constraint through
#' `s_g >= e_g - single`, `s_g >= 0`, a valid relaxation. A node whose solution
#' satisfies the rule is an incumbent; otherwise the undecided issuer with the
#' largest exposure above `single` is branched on (large, then small). The
#' final weights solve the exact quadratic programme on the support found. The
#' constants are `TOL = 1e-9`, `SLACK = 1e-11` (node relaxations only),
#' `EPS = 1e-10` (curvature of the `s` variables) and `MAX_NODES = 200000`.
#'
#' A node is infeasible exactly when its largest attainable total weight is
#' below 1 (tolerance 1e-12). When that total equals 1 and determines the
#' exposures (e.g. 16 issuers: four at 10% and twelve at 5%), only the
#' within-issuer allocation is solved, with equalities and no slack. Any other
#' failed node QP is retried once with the constraints widened to `1e-10`; a
#' node that still fails is queued at its parent's bound, or, if it is a leaf,
#' reported with an error. No node is dropped silently. The result is the
#' branch-and-bound global optimum; checked against full enumeration on the
#' instances in tools/validate_ucits_gmv.R.
#'
#' @param sigma A finite, symmetric (within 1e-12 relative), positive definite
#'   covariance matrix. Use `cov_model(..., ridge = )` to regularise.
#' @param issuers `NULL` (each asset is its own issuer) or a vector of length
#'   `nrow(sigma)` without `NA`, compared as character.
#' @param upper A single number or a vector of length `nrow(sigma)`, each in
#'   (0, 1]: per-asset upper bounds.
#' @param single,max,aggregate The thresholds, with `0 < single < max <= 1` and
#'   `0 < aggregate <= 1`. An exposure is *large* when it exceeds `single`.
#' @param weights A finite numeric vector of portfolio weights.
#' @param tol Tolerance for the large-exposure, cap, sign and budget checks.
#' @return `ucits_gmv()` returns the weight vector (named by
#'   `colnames(sigma)`) with attributes `exposures` (named by issuer, in order
#'   of first appearance), `large_share`, `objective` (`w' sigma w` on the
#'   unscaled `sigma`), `nodes` (nodes taken from the queue) and `binding`
#'   (`TRUE` when the capped minimum-variance portfolio, i.e. without the
#'   aggregate rule, violates the aggregate rule). It stops with an error when
#'   no portfolio satisfies the constraints, or when a node QP fails twice at a
#'   leaf of the search tree.
#'   `ucits_compliance()` returns a list with `exposures` (named),
#'   `large_share` (sum of exposures above `single + tol`), `max_exposure` and
#'   `compliant`.
#' @examples
#' set.seed(1)
#' x <- matrix(rnorm(300 * 24, sd = 0.01), 300, 24)
#' sigma <- cov_model(x, "sample", ridge = 1e-6)
#' issuers <- rep(1:20, length.out = 24)
#' w <- ucits_gmv(sigma, issuers)
#' attr(w, "large_share")
#' ucits_compliance(w, issuers)$compliant
#' @export
ucits_gmv <- function(sigma, issuers = NULL, upper = 1, single = 0.05,
                      max = 0.10, aggregate = 0.40) {
  TOL <- 1e-9
  SLACK <- 1e-11
  MAX_NODES <- ucits_max_nodes()
  v <- ucits_check_inputs(sigma, issuers, upper, single, max, aggregate)
  n <- nrow(sigma)
  labels <- v$labels
  A <- v$A
  upper <- v$upper
  cap <- max
  S <- sigma / mean(diag(sigma))
  G <- length(labels)

  cap_g <- pmin(as.numeric(A %*% upper), cap)
  root <- ifelse(cap_g <= single + 1e-15, 0L, -1L)
  r <- ucits_node(S, upper, A, root, single, cap, aggregate, SLACK)
  if (is.null(r)) stop("no portfolio satisfies the constraints", call. = FALSE)
  if (is.null(r$w)) {
    if (all(root != -1L)) ucits_leaf_failure(labels, root)
    r$f <- -Inf
  }

  best_w <- NULL
  best_f <- Inf
  q_f <- r$f
  q_cnt <- 0
  q_state <- list(root)
  q_w <- list(r$w)
  cnt <- 0
  nodes <- 0
  while (length(q_f) > 0) {
    k <- which.min(q_f)
    f <- q_f[k]
    st <- q_state[[k]]
    w <- q_w[[k]]
    q_f <- q_f[-k]
    q_cnt <- q_cnt[-k]
    q_state <- q_state[-k]
    q_w <- q_w[-k]
    nodes <- nodes + 1
    if (nodes > MAX_NODES) {
      stop("branch and bound exceeded ", MAX_NODES, " nodes", call. = FALSE)
    }
    if (is.finite(best_f) && f >= best_f - 1e-13 * base::max(1, abs(best_f))) next
    if (is.null(w)) {
      # Node whose QP failed twice, queued at its parent's bound: branch on the
      # free issuer with the largest attainable exposure.
      fr <- which(st == -1L)
      g <- fr[which.max(cap_g[fr])]
    } else {
      e <- as.numeric(A %*% w)
      if (sum(e[e > single + TOL]) <= aggregate + TOL && base::max(e) <= cap + TOL) {
        best_w <- w
        best_f <- f
        next
      }
      above <- which(st == -1L & e > single + TOL)
      if (length(above) == 0L) {
        stop("numerical failure: infeasible relaxation point with no free issuer to branch on",
             call. = FALSE)
      }
      g <- above[which.max(e[above])]
    }
    for (val in c(1L, 0L)) {
      ch <- st
      ch[g] <- val
      rr <- ucits_node(S, upper, A, ch, single, cap, aggregate, SLACK)
      if (is.null(rr)) next
      if (is.null(rr$w)) {
        if (all(ch != -1L)) ucits_leaf_failure(labels, ch)
        rr$f <- f
      }
      if (rr$f < best_f) {
        cnt <- cnt + 1
        q_f <- c(q_f, rr$f)
        q_cnt <- c(q_cnt, cnt)
        q_state[[length(q_state) + 1L]] <- ch
        q_w[length(q_w) + 1L] <- list(rr$w)
      }
    }
  }
  if (is.null(best_w)) stop("no portfolio satisfies the constraints", call. = FALSE)

  B <- as.numeric(A %*% best_w) > single + TOL
  w <- ucits_polish(S, upper, A, B, single, cap, aggregate, best_w)
  w <- pmin(pmax(w, 0), upper)
  w <- w / sum(w)

  e <- as.numeric(A %*% w)
  names(e) <- labels
  names(w) <- colnames(sigma)
  ucits_check_weights(w, e, single, cap, aggregate)
  capped <- ucits_capped(S, upper, A, cap)
  ec <- as.numeric(A %*% capped)
  attr(w, "exposures") <- e
  attr(w, "large_share") <- sum(e[e > single + TOL])
  attr(w, "objective") <- as.numeric(crossprod(w, sigma %*% w))
  attr(w, "nodes") <- as.integer(nodes)
  attr(w, "binding") <- sum(ec[ec > single + TOL]) > aggregate + TOL
  w
}

#' @rdname ucits_gmv
#' @examples
#' ucits_compliance(c(0.5, 0.5), c("a", "b"))$compliant
#' @export
ucits_compliance <- function(weights, issuers = NULL, single = 0.05, max = 0.10,
                             aggregate = 0.40, tol = 1e-9) {
  if (!is.numeric(weights) || length(weights) < 1L || any(!is.finite(weights))) {
    stop("`weights` must be a non-empty finite numeric vector", call. = FALSE)
  }
  n <- length(weights)
  if (!ucits_scalar(tol) || tol < 0) {
    stop("`tol` must be a single non-negative number", call. = FALSE)
  }
  ucits_check_thresholds(single, max, aggregate)
  iss <- ucits_issuers(issuers, n)
  labels <- unique(iss)
  A <- outer(labels, iss, "==") * 1
  w <- as.numeric(weights)
  e <- as.numeric(A %*% w)
  names(e) <- labels
  large <- sum(e[e > single + tol])
  mx <- base::max(e)
  list(exposures = e, large_share = large, max_exposure = mx,
       compliant = mx <= max + tol && large <= aggregate + tol &&
         all(w >= -tol) && abs(sum(w) - 1) <= tol)
}

ucits_scalar <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)

ucits_check_thresholds <- function(single, max, aggregate) {
  if (!ucits_scalar(single) || !ucits_scalar(max) || !ucits_scalar(aggregate)) {
    stop("`single`, `max` and `aggregate` must be single finite numbers", call. = FALSE)
  }
  if (!(single > 0 && single < max && max <= 1)) {
    stop("thresholds must satisfy 0 < single < max <= 1", call. = FALSE)
  }
  if (!(aggregate > 0 && aggregate <= 1)) {
    stop("`aggregate` must be in (0, 1]", call. = FALSE)
  }
  invisible(TRUE)
}

ucits_issuers <- function(issuers, n) {
  if (is.null(issuers)) return(as.character(seq_len(n)))
  if (length(issuers) != n) {
    stop("`issuers` must have one entry per asset (length ", n, ")", call. = FALSE)
  }
  if (anyNA(issuers)) stop("`issuers` must not contain NA", call. = FALSE)
  as.character(issuers)
}

ucits_check_inputs <- function(sigma, issuers, upper, single, max, aggregate) {
  if (!is.matrix(sigma) || !is.numeric(sigma) || nrow(sigma) != ncol(sigma) ||
      nrow(sigma) < 1L) {
    stop("`sigma` must be a square numeric matrix", call. = FALSE)
  }
  if (any(!is.finite(sigma))) stop("`sigma` must be finite", call. = FALSE)
  if (base::max(abs(sigma - t(sigma))) > 1e-12 * base::max(abs(sigma))) {
    stop("`sigma` must be symmetric", call. = FALSE)
  }
  n <- nrow(sigma)
  if (!is.numeric(upper) || !(length(upper) %in% c(1L, n)) ||
      any(!is.finite(upper)) || any(upper <= 0) || any(upper > 1)) {
    stop("`upper` must be one number or a vector of length ", n,
         ", each in (0, 1]", call. = FALSE)
  }
  upper <- rep_len(as.numeric(upper), n)
  ucits_check_thresholds(single, max, aggregate)
  iss <- ucits_issuers(issuers, n)
  ok <- tryCatch({
    chol(sigma)
    TRUE
  }, error = function(e) FALSE)
  if (!ok || any(diag(sigma) <= 0)) {
    stop("`sigma` must be positive definite; consider cov_model(..., ridge = )",
         call. = FALSE)
  }
  labels <- unique(iss)
  list(labels = labels, A = outer(labels, iss, "==") * 1, upper = upper)
}

# Node relaxation in (w, s). state: 0 small, 1 big, -1 free. NULL if infeasible;
# list(w = NULL, f = NA) if the QP failed on the original and on the widened
# constraints (the caller queues or reports the node, it never drops it).
ucits_node <- function(S, upper, A, state, single, cap, aggregate, SLACK) {
  G <- nrow(A)
  n <- ncol(A)
  ub_g <- ifelse(state == 0L, single, cap) + SLACK
  if (sum(pmin(upper + SLACK, as.numeric(crossprod(A, ub_g)))) < 1 - 1e-12 ||
      sum(ub_g) < 1 - 1e-12) {
    return(NULL)
  }
  # Largest attainable total weight: issuer exposures up to min(cap, U_g)
  # (up to min(single, U_g) when small); large and free-above-single exposure
  # shares the aggregate budget. The relaxation is feasible iff this is >= 1.
  U <- as.numeric(A %*% upper)
  c_g <- pmin(cap, U)
  small <- pmin(single, U)
  bucket <- sum(c_g[state == 1L]) + sum(pmax(c_g - single, 0)[state == -1L])
  total <- sum(small[state != 1L]) + base::min(aggregate, bucket)
  if (total < 1 - 1e-12) return(NULL)
  if (total <= 1 + 1e-12 && bucket <= aggregate + 1e-12) {
    # Exactly tight and the maximiser is unique: the exposures are fixed.
    w <- ucits_fixed(S, upper, A, U, ifelse(state == 0L, small, c_g), state)
    if (!is.null(w)) return(list(w = w, f = as.numeric(crossprod(w, S %*% w))))
  }
  fr <- state == -1L
  Z <- function(r, c) matrix(0, r, c)
  rows <- rbind(
    c(rep(1, n), rep(0, G)),
    cbind(diag(n), Z(n, G)),
    cbind(-diag(n), Z(n, G)),
    cbind(-A, Z(G, G)),
    cbind(Z(G, n), diag(G)),
    cbind(-A * fr, diag(G) * ifelse(fr, 1, -1)),
    c(-colSums(A[state == 1L, , drop = FALSE]), -as.numeric(fr))
  )
  D <- diag(EPS_S, n + G)
  D[seq_len(n), seq_len(n)] <- 2 * S
  # Retry once with every inequality widened to 1e-10. That is below TOL =
  # 1e-9, so a retried point that the caller finds infeasible still has a
  # free issuer above single + TOL (the "no free issuer" stop is unreachable).
  for (sl in c(SLACK, SLACK_RETRY)) {
    ub_g <- ifelse(state == 0L, single, cap) + sl
    b <- c(1, rep(0, n), -(upper + sl), -ub_g, rep(0, G),
           ifelse(fr, -single, 0), -(aggregate + sl))
    sol <- tryCatch(ucits_qp(D, rep(0, n + G), t(rows), b, 1, state),
                    error = function(e) NULL)
    if (!is.null(sol)) {
      w <- sol[seq_len(n)]
      return(list(w = w, f = as.numeric(crossprod(w, S %*% w))))
    }
  }
  list(w = NULL, f = NA_real_)
}

# Minimum variance with every issuer exposure fixed at `target`: only the
# within-issuer allocation is free (equalities, no slack). Assets of
# single-asset issuers and of issuers at their summed upper bound are pinned.
# NULL if the QP fails.
ucits_fixed <- function(S, upper, A, U, target, state) {
  w <- numeric(ncol(A))
  pin_g <- rowSums(A) == 1 | target >= U - 1e-12
  for (g in which(pin_g)) {
    idx <- which(A[g, ] == 1)
    w[idx] <- if (length(idx) == 1L) target[g] else upper[idx] * target[g] / U[g]
  }
  fr <- colSums(A[!pin_g, , drop = FALSE]) > 0
  if (!any(fr)) return(w)
  Af <- A[!pin_g, fr, drop = FALSE]
  nf <- sum(fr)
  rows <- rbind(Af, diag(nf), -diag(nf))
  b <- c(target[!pin_g], rep(0, nf), -upper[fr])
  d <- -2 * as.numeric(S[fr, !fr, drop = FALSE] %*% w[!fr])
  sol <- tryCatch(ucits_qp(2 * S[fr, fr, drop = FALSE], d, t(rows), b, nrow(Af), state),
                  error = function(e) NULL)
  if (is.null(sol)) return(NULL)
  w[fr] <- sol
  w
}

# The node QP solver (a function so that tests can make it fail). `state` is
# not used by the solver; it identifies the node to test doubles.
ucits_qp <- function(D, d, Amat, bvec, meq, state) {
  quadprog::solve.QP(D, d, Amat, bvec, meq = meq)$solution
}

ucits_leaf_failure <- function(labels, state) {
  stop("numerical failure: the quadratic programme failed twice at the leaf node ",
       "with large issuers {", paste(labels[state == 1L], collapse = ", "), "}",
       call. = FALSE)
}

EPS_S <- 1e-10
SLACK_RETRY <- 1e-10

# Node limit of the branch and bound (a function so that tests can lower it).
ucits_max_nodes <- function() 200000

# Exact QP on the support B of large issuers (no slack, no s).
ucits_polish <- function(S, upper, A, B, single, cap, aggregate, w_inc) {
  n <- ncol(A)
  ub_g <- ifelse(B, cap, single)
  rows <- rbind(rep(1, n), diag(n), -diag(n), -A)
  b <- c(1, rep(0, n), -upper, -ub_g)
  if (any(B)) {
    rows <- rbind(rows, -colSums(A[B, , drop = FALSE]))
    b <- c(b, -aggregate)
  }
  tryCatch(
    quadprog::solve.QP(2 * S, rep(0, n), t(rows), b, meq = 1)$solution,
    error = function(e) w_inc)
}

# Capped minimum-variance portfolio (no aggregate rule), for `binding`.
ucits_capped <- function(S, upper, A, cap) {
  n <- ncol(A)
  rows <- rbind(rep(1, n), diag(n), -diag(n), -A)
  b <- c(1, rep(0, n), -upper, rep(-cap, nrow(A)))
  quadprog::solve.QP(2 * S, rep(0, n), t(rows), b, meq = 1)$solution
}

# Defensive check of the returned weights (sum 1 and active constraints).
ucits_check_weights <- function(w, e, single, cap, aggregate, tol = 1e-8) {
  if (abs(sum(w) - 1) > tol || any(w < -tol) || base::max(e) > cap + tol ||
      sum(e[e > single + tol]) > aggregate + tol) {
    stop("numerical failure: returned weights violate the constraints", call. = FALSE)
  }
  invisible(TRUE)
}
