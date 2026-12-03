# M4 mutation check on R/ucits.R (AGENTS.md procedure): record the sha256,
# apply one mutant at a time, run tests/testthat/test-ucits.R, record
# KILLED/SURVIVED, restore, and verify the sha256 at the end.
# Run from the package root: Rscript tools/mutate_m4.R
# A mutant is KILLED only if the test run completes and at least one test
# fails or errors (AUDIT.md section 2). Not run by R CMD check (tools/ is in
# .Rbuildignore). The original M4 mutant set was not recorded; this set
# (written 3 December 2026 against commit 898b826) replaces it.
# OLD = code before the tight-budget fix (0c1619a), NEW = code it added.
# EQUIV: declared equivalent (reason in AUDIT.md section 2).

mutants <- read.table(header = TRUE, sep = "~", strip.white = TRUE,
                      quote = "", comment.char = "", stringsAsFactors = FALSE, text = "
id  ~ code ~ equiv ~ line ~ from ~ to
O1  ~ OLD ~ no             ~ 112 ~ <= aggregate + TOL &&                     ~ <= aggregate + 0.05 &&
O2  ~ OLD ~ after the run  ~ 104 ~ f >= best_f - 1e-13                       ~ f >= 0.5 * best_f - 1e-13
O3  ~ OLD ~ no             ~ 124 ~ c(1L, 0L)                                 ~ c(1L)
O4  ~ OLD ~ after the run  ~ 133 ~ rr$f < best_f                             ~ rr$f < 0.9 * best_f
O5  ~ OLD ~ no             ~ 345 ~ ifelse(B, cap, single)                    ~ ifelse(B, cap, cap)
O6  ~ OLD ~ no             ~ 350 ~ b <- c(b, -aggregate)                     ~ b <- c(b, -1)
O7  ~ OLD ~ no             ~ 75  ~ ifelse(cap_g <= single + 1e-15, 0L, -1L)  ~ ifelse(cap_g <= cap, 0L, -1L)
O8  ~ OLD ~ no             ~ 183 ~ e[e > single + tol]                       ~ e[e >= single - tol]
O9  ~ OLD ~ no             ~ 186 ~ mx <= max + tol &&                        ~ TRUE &&
O10 ~ OLD ~ no             ~ 159 ~ > aggregate + TOL                         ~ >= 0
O11 ~ OLD ~ no             ~ 288 ~ -(aggregate + sl)                         ~ -(1 + sl)
O12 ~ OLD ~ no             ~ 157 ~ crossprod(w, sigma %*% w)                 ~ crossprod(w, S %*% w)
O13 ~ OLD ~ no             ~ 367 ~ base::max(e) > cap + tol ||               ~ FALSE ||
E1  ~ OLD ~ in advance     ~ 251 ~ < 1 - 1e-12 ||                            ~ < -1 ||
N1  ~ NEW ~ no             ~ 263 ~ if (total < 1 - 1e-12) return(NULL)       ~ if (FALSE) return(NULL)
N2  ~ NEW ~ no             ~ 263 ~ total < 1 - 1e-12                         ~ total < 1 + 1e-12
N3  ~ NEW ~ no             ~ 264 ~ if (total <= 1 + 1e-12 &&                 ~ if (FALSE &&
N4  ~ NEW ~ no             ~ 264 ~ && bucket <= aggregate + 1e-12            ~ && TRUE
N5  ~ NEW ~ no             ~ 266 ~ ifelse(state == 0L, small, c_g)           ~ ifelse(state == 1L, c_g, small)
N6  ~ NEW ~ no             ~ 305 ~ rowSums(A) == 1 | target >= U - 1e-12     ~ rowSums(A) == 1
N7  ~ NEW ~ no             ~ 308 ~ upper[idx] * target[g] / U[g]             ~ target[g] / length(idx)
N8  ~ NEW ~ no             ~ 316 ~ d <- -2 *                                 ~ d <- 2 *
N9  ~ NEW ~ no             ~ 317 ~ b, nrow(Af), state)                       ~ b, 0, state)
N10 ~ NEW ~ no             ~ 267 ~ if (!is.null(w)) return(                  ~ if (TRUE) return(
N11 ~ NEW ~ no             ~ 285 ~ c(SLACK, SLACK_RETRY)                     ~ c(SLACK)
N12 ~ NEW ~ no             ~ 337 ~ SLACK_RETRY <- 1e-10                      ~ SLACK_RETRY <- 1e-11
N13 ~ NEW ~ no             ~ 296 ~ list(w = NULL, f = NA_real_)              ~ NULL
N14 ~ NEW ~ no             ~ 131 ~ rr$f <- f                                 ~ rr$f <- Inf
N15 ~ NEW ~ no             ~ 130 ~ if (all(ch != -1L)) ucits_leaf_failure(labels, ch) ~ NULL
N16 ~ NEW ~ no             ~ 79  ~ if (all(root != -1L)) ucits_leaf_failure(labels, root) ~ NULL
N17 ~ NEW ~ no             ~ 80  ~ r$f <- -Inf                               ~ r$f <- Inf
E2  ~ NEW ~ in advance     ~ 109 ~ fr[which.max(cap_g[fr])]                  ~ fr[which.min(cap_g[fr])]
")
mutants$line <- as.integer(mutants$line)

f <- "R/ucits.R"
stopifnot(file.exists(f), file.exists("tests/testthat/test-ucits.R"))
orig <- readLines(f)
sha <- function() sub(" .*", "", system2("shasum", c("-a", "256", f), stdout = TRUE))
sha0 <- sha()
on.exit(writeLines(orig, f), add = TRUE)
run_tests <- paste0(
  "suppressMessages(devtools::load_all(quiet = TRUE)); ",
  "r <- as.data.frame(testthat::test_file('tests/testthat/test-ucits.R', reporter = 'silent', ",
  "stop_on_failure = FALSE)); bad <- r$failed > 0 | r$error; ",
  "cat('RESULT', sum(bad), sub(' .*', '', r$test[bad]), '\\n')")
rows <- vector("list", nrow(mutants))
for (i in seq_len(nrow(mutants))) {
  m <- mutants[i, ]
  hits <- gregexpr(m$from, orig[m$line], fixed = TRUE)[[1]]
  if (sum(hits > 0) != 1L) stop("mutant ", m$id, ": pattern not found once on line ", m$line)
  mut <- orig
  mut[m$line] <- sub(m$from, m$to, orig[m$line], fixed = TRUE)
  writeLines(mut, f)
  out <- suppressWarnings(system2("timeout", c("300", "Rscript", "-e", shQuote(run_tests)),
                                  stdout = TRUE, stderr = TRUE))
  writeLines(orig, f)
  rl <- grep("^RESULT", out, value = TRUE)
  if (length(rl) == 0L) {
    verdict <- "NO-RUN"
    by <- ""
  } else {
    p <- strsplit(trimws(sub("^RESULT ", "", rl)), " +")[[1]]
    verdict <- if (as.integer(p[1]) > 0) "KILLED" else "SURVIVED"
    by <- paste(p[-1], collapse = ",")
  }
  rows[[i]] <- data.frame(id = m$id, code = m$code, line = m$line, equiv = m$equiv,
                          result = verdict, killed_by = by)
  cat(sprintf("%-4s %-3s %4d %-14s %-8s %s\n", m$id, m$code, m$line, m$equiv, verdict, by))
}
res <- do.call(rbind, rows)
sha1 <- sha()
nonequiv_surv <- res$result != "KILLED" & res$equiv == "no"
cat("\nkilled", sum(res$result == "KILLED"), "of", nrow(res),
    "| non-equivalent survivors:", sum(nonequiv_surv),
    if (any(nonequiv_surv)) paste0("(", paste(res$id[nonequiv_surv], collapse = ", "), ")"),
    "\nsha256 before", sha0, "\nsha256 after ", sha1, "\nequal:", identical(sha0, sha1), "\n")
