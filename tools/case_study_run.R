# case_study_run.R -- riskbench S2 (DESIGN.md section 7): runs the four S1 backtests in R, computes the fixed
# views exactly as tools/fixtures/gen_case_study.py, compares them with tests/testthat/fixtures/case_study.json and,
# only if everything matches, writes vignettes/articles/case-study-results.rds and man/figures/README-traffic-light.png.
# Run by hand from the repository root: Rscript tools/case_study_run.R
devtools::load_all(quiet = TRUE)
stopifnot(requireNamespace("jsonlite", quietly = TRUE), requireNamespace("ggplot2", quietly = TRUE))

FIXTURE <- "tests/testthat/fixtures/case_study.json"
MODELS <- c("sample", "ewma", "lw_identity", "lw_cc", "rmt_clip", "historical")
LEVEL <- 0.99
WINDOW <- 250L
EPISODES <- list(gfc = c("2008-09-01", "2009-06-30"), covid = c("2020-02-17", "2020-06-30"),
                 inflation_2022 = c("2022-01-01", "2022-12-31"))
YEARS <- 2007:2025
FUNDS <- c("us30", "eu25")
t_start <- Sys.time()

load_fund <- function(key) {
  path <- file.path("inst", "extdata", paste0("french_", key, "_daily.csv.gz"))
  d <- utils::read.csv(path, check.names = FALSE, stringsAsFactors = FALSE,
                       colClasses = c(date = "character"))
  R <- as.matrix(d[, -1, drop = FALSE])
  list(path = path, dates = d$date, R = R, names = colnames(R))
}

# Views of one model, as views() in gen_case_study.py.
model_views <- function(dates_f, f) {
  exc <- as.logical(f$exception)
  ep <- lapply(EPISODES, function(ab) {
    m <- dates_f >= ab[1] & dates_f <= ab[2]
    list(n = sum(m), exceptions = sum(exc[m]), expected = sum(m) * (1 - LEVEL))
  })
  yr <- lapply(YEARS, function(y) {
    m <- substr(dates_f, 1, 4) == as.character(y)
    c <- sum(exc[m])
    list(n = sum(m), exceptions = c, zone = basel_zone(c)$zone)
  })
  names(yr) <- as.character(YEARS)
  n <- length(exc)
  cs <- c(0L, cumsum(as.integer(exc)))
  roll <- cs[(WINDOW + 1L):(n + 1L)] - cs[1:(n - WINDOW + 1L)]   # count over forecasts k-249..k, k >= 250
  rd <- dates_f[WINDOW:n]
  breach <- roll > 4
  rolling <- list(days = length(roll), share_above_4 = mean(breach), max = max(roll),
                  max_date = rd[which.max(roll)],
                  first_above_4 = if (any(breach)) rd[which(breach)[1]] else NULL,
                  last_value = roll[length(roll)])
  v <- f$var
  list(views = list(episodes = ep, years = yr, rolling = rolling,
                    var_checksum = list(sum = sum(v), first = v[1], last = v[length(v)]),
                    exception_dates = dates_f[exc]),
       series = data.frame(date = rd, roll = roll, stringsAsFactors = FALSE))
}

summary_row <- function(s) {
  row <- as.list(s)
  row[vapply(row, function(x) length(x) == 1L && is.na(x), logical(1))] <- list(NULL)
  row
}

run_one <- function(history, dates_f, weights) {
  rep <- validation_report(history, weights, window = WINDOW, level = LEVEL, n_sim = 9999, seed = 1)
  stopifnot(identical(rep$summary$model, MODELS))
  out <- list(); series <- list(); minmargin <- Inf
  for (m in MODELS) {
    f <- rep$forecasts[[m]]
    stopifnot(nrow(f) == length(dates_f))
    minmargin <- min(minmargin, min(abs(f$realised + f$var)))
    mv <- model_views(dates_f, f)
    out[[m]] <- c(list(summary = summary_row(rep$summary[rep$summary$model == m, ])), mv$views)
    series[[m]] <- mv$series
  }
  realised <- rep$forecasts[[MODELS[length(MODELS)]]]$realised
  ranking <- rep$summary$model[order(rep$summary$qloss)]
  vol <- lapply(YEARS, function(y) stats::sd(realised[substr(dates_f, 1, 4) == as.character(y)]) * sqrt(252))
  names(vol) <- as.character(YEARS)
  vol$full <- stats::sd(realised) * sqrt(252)
  list(report = rep, rolling_series = series,
       view = list(models = out, qloss_ranking = ranking, realised_vol = vol, first_forecast = dates_f[1],
                   last_forecast = dates_f[length(dates_f)], n_forecasts = length(dates_f),
                   min_abs_realised_plus_var = minmargin))
}

sha256 <- function(path) strsplit(system2("shasum", c("-a", "256", shQuote(path)), stdout = TRUE), " ")[[1]][1]

results <- list(); views <- list(settings = list(level = LEVEL, window = WINDOW, models = MODELS,
                                                 episodes = EPISODES), funds = list())
for (key in FUNDS) {
  fd <- load_fund(key)
  R <- fd$R; dates <- fd$dates; N <- ncol(R)
  i0 <- which(substr(dates, 1, 4) == "2007")[1]
  history <- R[(i0 - WINDOW):nrow(R), , drop = FALSE]
  dates_f <- dates[i0:nrow(R)]
  # yearly UCITS weights
  winfo <- list(); Wy <- matrix(NA_real_, length(YEARS), N, dimnames = list(as.character(YEARS), fd$names))
  for (y in YEARS) {
    iy <- which(substr(dates, 1, 4) == as.character(y))[1]
    w <- ucits_gmv(cov_model(R[(iy - WINDOW):(iy - 1L), , drop = FALSE], "lw_cc"))
    e <- attr(w, "exposures")
    Wy[as.character(y), ] <- as.numeric(w)
    winfo[[as.character(y)]] <- list(first_day = dates[iy], weights = as.numeric(w), nodes = attr(w, "nodes"),
                                     large_share = sum(e[e > 0.05 + 1e-9]), max_exposure = max(e),
                                     n_held = sum(w > 1e-8))
  }
  W <- Wy[substr(dates_f, 1, 4), , drop = FALSE]
  rownames(W) <- NULL
  cat(key, ": equal weights ...\n", sep = "")
  ew <- run_one(history, dates_f, rep(1 / N, N))
  cat(key, ": UCITS variant ...\n", sep = "")
  gmv <- run_one(history, dates_f, W)
  results[[key]] <- list(dates_f = dates_f, ew = ew, gmv = gmv, ucits_weights = Wy)
  views$funds[[key]] <- list(assets = fd$names, n_assets = N, rows = nrow(R), first_forecast_row = i0,
                             ew = ew$view, gmv = gmv$view, gmv_weights = winfo, data_sha256 = sha256(fd$path))
}
t_run <- Sys.time()

# ---- comparison with the fixture --------------------------------------------------------------------------------
EXACT_NUM <- c("n", "exceptions", "days", "max", "last_value", "cesr_exceptions", "nodes", "n_held",
               "n_forecasts", "rows", "n_assets", "first_forecast_row", "window")
LR_P <- c("kupiec_lr", "kupiec_p_exact", "lr_ind", "lr_cc")
WEIGHTS <- c("weights", "large_share", "max_exposure")
SKIP_TOP <- c("generator", "sha256_generator", "sha256_reference")   # describe the Python files, not the results
# Branch-and-bound node counts are solver diagnostics: the R and Python searches take different paths to the same
# weights (compared at 1e-8), the article does not publish them and DESIGN.md gives them no tolerance. Excluded by
# decision of the maintainer (26 November 2026).
SKIP_KEYS <- "nodes"

compare_tree <- function(ref, got, path, key, counter) {
  where <- paste(path, collapse = "/")
  fail <- function(...) stop("case study mismatch at ", where, ": ", ..., call. = FALSE)
  if (is.null(ref)) {
    if (!(is.null(got) || (length(got) == 1L && is.na(got)))) fail("expected null, got ", format(got))
    counter$n <- counter$n + 1L
    return(invisible())
  }
  if (is.list(ref) && !is.null(names(ref))) {
    if (!is.list(got)) fail("expected an object")
    for (k in names(ref)) {
      if ((length(path) == 0L && k %in% SKIP_TOP) || k %in% SKIP_KEYS) next
      if (!(k %in% names(got))) fail("missing element '", k, "'")
      compare_tree(ref[[k]], got[[k]], c(path, k), k, counter)
    }
    return(invisible())
  }
  if (is.list(ref)) {                                  # JSON array
    if (length(got) != length(ref)) fail("length ", length(got), " instead of ", length(ref))
    if (length(ref) && all(vapply(ref, function(x) length(x) == 1L && !is.list(x), logical(1)))) {
      for (i in seq_along(ref)) compare_tree(ref[[i]], if (is.list(got)) got[[i]] else got[i],
                                             c(path, i), key, counter)
    } else {
      for (i in seq_along(ref)) compare_tree(ref[[i]], got[[i]], c(path, i), key, counter)
    }
    return(invisible())
  }
  if (length(got) != 1L) fail("expected a scalar, got length ", length(got))
  if (is.character(ref) || is.logical(ref)) {
    if (!identical(as.vector(got), ref) && !(is.character(ref) && identical(as.character(got), ref)))
      fail("'", format(got), "' instead of '", ref, "'")
  } else {
    got <- as.numeric(got); ref <- as.numeric(ref)
    if (!is.finite(got)) fail("non-finite value ", got)
    ok <- if (key %in% EXACT_NUM) {
      got == ref
    } else if (key %in% LR_P) {
      abs(got - ref) <= 1e-9 * max(1, abs(ref))          # 1e-9 relative, absolute below 1
    } else if (key %in% WEIGHTS) {
      abs(got - ref) <= 1e-8
    } else if (ref == 0) {
      got == 0
    } else {
      abs(got - ref) <= 1e-10 * abs(ref)
    }
    if (!ok) fail(format(got, digits = 17), " instead of ", format(ref, digits = 17))
  }
  counter$n <- counter$n + 1L
  invisible()
}

compare_with <- function(fixture_path) {
  ref <- jsonlite::fromJSON(fixture_path, simplifyVector = FALSE)
  counter <- new.env(); counter$n <- 0L
  compare_tree(ref, views, character(0), "", counter)
  counter$n
}

# Test of the test: a copy of the fixture with one count changed must be rejected.
mut <- jsonlite::fromJSON(FIXTURE, simplifyVector = FALSE)
mut$funds$us30$ew$models$ewma$summary$exceptions <- mut$funds$us30$ew$models$ewma$summary$exceptions + 1L
tmp <- tempfile(fileext = ".json")
writeLines(jsonlite::toJSON(mut, auto_unbox = TRUE, digits = NA, null = "null"), tmp)
msg <- tryCatch({ compare_with(tmp); NULL }, error = function(e) conditionMessage(e))
unlink(tmp)
if (is.null(msg)) stop("test of the test failed: the mutated fixture was accepted", call. = FALSE)
cat("Test of the test: comparison stopped as expected:\n  ", msg, "\n", sep = "")

n_compared <- compare_with(FIXTURE)
cat("Comparison with ", FIXTURE, ": ", n_compared, " quantities compared, all equal within tolerance\n", sep = "")

# ---- outputs ----------------------------------------------------------------------------------------------------
dir.create("vignettes/articles", showWarnings = FALSE, recursive = TRUE)
dir.create("man/figures", showWarnings = FALSE, recursive = TRUE)
out <- list(
  created = "tools/case_study_run.R",
  fund_labels = c(us30 = "US: 30 industries", eu25 = "Europe: 25 size/value portfolios"),
  models = MODELS, level = LEVEL, window = WINDOW, episodes = EPISODES, years = YEARS,
  dates = lapply(results, `[[`, "dates_f"),
  reports = lapply(results, function(r) list(ew = r$ew$report, gmv = r$gmv$report)),
  rolling = lapply(results, function(r) list(ew = r$ew$rolling_series, gmv = r$gmv$rolling_series)),
  ucits_weights = lapply(results, `[[`, "ucits_weights"),
  views = views,
  n_compared = n_compared
)
saveRDS(out, "vignettes/articles/case-study-results.rds", compress = "xz")

okabe_ito <- c(sample = "#E69F00", ewma = "#56B4E9", lw_identity = "#009E73", lw_cc = "#0072B2",
               rmt_clip = "#D55E00", historical = "#CC79A7")
s <- out$rolling$us30$ew
readme_models <- c("ewma", "sample", "historical")
f1 <- do.call(rbind, lapply(readme_models, function(m) data.frame(date = as.Date(s[[m]]$date), roll = s[[m]]$roll,
                                                                  model = m)))
f1$model <- factor(f1$model, levels = readme_models)
bands <- data.frame(ymin = c(-Inf, 4.5, 9.5), ymax = c(4.5, 9.5, Inf),
                    fill = c("#2E7D32", "#F9A825", "#C62828"))
p <- ggplot2::ggplot(f1, ggplot2::aes(date, roll, colour = model)) +
  ggplot2::geom_rect(data = bands, ggplot2::aes(xmin = min(f1$date), xmax = max(f1$date), ymin = ymin, ymax = ymax),
                     fill = bands$fill, alpha = 0.12, inherit.aes = FALSE) +
  ggplot2::geom_hline(yintercept = 4.5, linetype = "dashed") +
  ggplot2::geom_step(linewidth = 0.5) +
  ggplot2::scale_colour_manual(values = okabe_ito[readme_models]) +
  ggplot2::labs(x = NULL, y = "Exceptions in the last 250 forecasts", colour = "Model",
                title = "When does a VaR model breach the UCITS CESR limit?",
                subtitle = paste0("US 30-industry fund, daily 99% VaR, exceptions in the last 250 forecasts, 2008-2025.\n",
                                 "lw_identity, lw_cc and rmt_clip lie on or near the sample line."),
                caption = "Bands: Basel green 0-4, amber 5-9, red 10+. Dashed line: CESR limit (more than 4).") +
  ggplot2::theme_minimal(base_size = 11) +
  ggplot2::theme(legend.position = "bottom", plot.subtitle = ggplot2::element_text(size = 9))
ggplot2::ggsave("man/figures/README-traffic-light.png", p, width = 1600 / 200, height = 900 / 200, dpi = 200,
                units = "in", bg = "white")

t_end <- Sys.time()
cat(sprintf("Backtests and views: %.1f s; total: %.1f s\n", as.numeric(difftime(t_run, t_start, units = "secs")),
            as.numeric(difftime(t_end, t_start, units = "secs"))))
