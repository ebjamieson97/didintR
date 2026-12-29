# Data and functions shared by the tests.
# PANEL has 12 regions observed 2001-2008, covariates x1 (continuous) and x2 (binary) whose
# distributions drift over time at region-specific rates. Regions s01 and s02 are treated in
# 2004, s03 and s04 in 2006 and s05 in 2007; s06 to s12 are never treated.

PANEL <- read.csv(test_path("data", "panel.csv"), stringsAsFactors = FALSE)
TREATED <- c("s01", "s02", "s03", "s04", "s05")
TIMES <- c(2004, 2004, 2006, 2006, 2007)
# Policy A: s01, s02 (2004) and s05 (2007); policy B: s03, s04 (2006)
POLICIES <- c("A", "A", "B", "B", "A")
COVARIATES <- c("x1", "x2")
CONTROLS <- setdiff(sort(unique(PANEL$region)), TREATED)
AGGS <- c("cohort", "simple", "region", "rgt", "time", "calendar")
POLICY_AGGS <- c("policy", "policy_gt", "policy_cohort", "policy_calendar", "policy_time")
POLICY_WEIGHTINGS <- c("equal", "treated_obs", "treated_cells", "treated_regions")

# SURVEY is simulated individual-level data with a binary outcome and binary covariates, numeric
# region codes and ten treated regions with seven different treatment times
SURVEY_TREATED <- c(34, 57, 58, 59, 61, 64, 71, 72, 85, 88)
SURVEY_TIMES <- c(2000, 1998, 1993, 1997, 1999, 1996, 1991, 1998, 1997, 2000)
SURVEY_CONTROLS <- c(11, 23, 33, 46, 54, 62, 73, 82, 91, 95)
SURVEY_COVARIATES <- c("male", "asian", "black")
SURVEY <- local({
  set.seed(20261226)
  data <- expand.grid(person = 1:30, state = c(SURVEY_TREATED, SURVEY_CONTROLS), year = 1989:2000)
  n <- nrow(data)
  data$male <- as.integer(runif(n) < 0.5)
  data$asian <- as.integer(runif(n) < 0.2)
  data$black <- as.integer(data$asian == 0 & runif(n) < 0.3)
  p <- 0.35 + 0.002 * data$state - 0.05 * data$male + 0.1 * data$asian - 0.01 * (data$year - 1989) * data$black
  data$coll <- as.integer(runif(n) < p)
  data
})

quiet <- function(expr) suppressWarnings(expr)

# The checks that repeat over many combinations of options use fewer of them on CRAN
on_cran <- !identical(Sys.getenv("NOT_CRAN"), "true")
fewer_on_cran <- function(all, few) if (on_cran) few else all

# didint() on PANEL, without warnings; panel_table() returns the wide table
panel_didint <- function(data = PANEL, treated_regions = TREATED, treatment_times = TIMES, ..., nperm = 9, seed = 1234) {
  quiet(didint("y", "region", "year", data, treated_regions = treated_regions, treatment_times = treatment_times,
               nperm = nperm, seed = seed, ...))
}
panel_table <- function(...) as.data.frame(panel_didint(...))

# The messages of the warnings that a call raises
warnings_of <- function(expr) {
  messages <- character(0)
  withCallingHandlers(expr, warning = function(w) {
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  messages
}

year_of <- function(date) as.integer(format(date, "%Y"))
as_year_date <- function(year) as.Date(paste0(year, "-01-01"))

# Equal up to an absolute difference, with missing values in the same places
expect_close <- function(object, expected, tolerance = 1e-10) {
  object <- unname(as.vector(object))
  expected <- unname(as.vector(expected))
  expect_identical(length(object), length(expected))
  expect_identical(is.na(object), is.na(expected))
  difference <- abs(object - expected)
  expect_lt(max(c(0, difference), na.rm = TRUE), tolerance)
}
# Equal up to a relative difference
expect_relative <- function(object, expected, tolerance = 1e-8) {
  expect_close(object / expected, rep(1, length(object)), tolerance)
}

is_missing_value <- function(x) is.na(x) & !is.nan(x)

# The first stage as didint() computes it, called directly
first_stage_of <- function(data, ccc, covariates = NULL, edgecase = FALSE, treated_regions = TREATED,
                           treatment_times = TIMES, warn = TRUE, ...) {
  prepared <- data.frame(region_71X9yTx = data$region, time_71X9yTx = as_year_date(data$year),
                         time_dmG5fpM = as_year_date(data$year), outcome_71X9yTx = data$y, stringsAsFactors = FALSE)
  for (covariate in covariates) prepared[[covariate]] <- as.numeric(data[[covariate]])
  first_stage(prepared, ccc, covariates, "hc1", edgecase, treatment_times = as_year_date(treatment_times),
              match_to_these_dates = as_year_date(sort(unique(data$year))), treated_regions = treated_regions, warn = warn, ...)
}

# The long differences and the ATT(r,t) table of a first stage
second_stage_of <- function(first, data, use_pre_controls = FALSE, weighting = "both", integration = NULL,
                            treated_regions = TREATED, treatment_times = TIMES, policies = NULL) {
  diffs <- construct_diff_df(first, treated_regions, as_year_date(treatment_times), as_year_date(sort(unique(data$year))),
                             use_pre_controls)
  att_rt <- build_att_rt(diffs$diff_df, weighting, "hc1", first$vcov_lambda, integration = integration, policies = policies)
  list(diff_df = diffs$diff_df, long_diffs = rbind(diffs$diff_df, diffs$ri_diff_df), att_rt = att_rt)
}

# A small deterministic panel: regions s1..s8 observed 2001-2006 with cell sizes that vary by
# region and period; y = region effect + period effect + treatment effect + within-cell noise
small_panel <- function(cohorts, n_regions = 8, years = 2001:2006, effect = 0, noise = 0, shock = NULL) {
  rows <- list()
  for (i in seq_len(n_regions)) for (k in seq_along(years)) {
    r <- paste0("s", i)
    g <- cohorts[r]
    n <- 2 + (i + 2 * k) %% 4 + (if (i == 1 && k >= 4) 5 else 0)
    y <- i + 0.5 * k^2 + noise * sin(37 * i + 11 * k + 3 * seq_len(n))
    if (!is.na(g) && years[k] >= g) y <- y + effect * (1 + 0.5 * (years[k] - g))
    if (!is.null(shock) && r == shock$region && years[k] == shock$year) y <- y + shock$size
    rows[[length(rows) + 1]] <- data.frame(region = r, year = years[k], y = y, stringsAsFactors = FALSE)
  }
  do.call(rbind, rows)
}
small_table <- function(data, cohorts, ..., nperm = 19) {
  panel_table(data, names(cohorts), unname(cohorts), ..., nperm = nperm)
}
STAGGERED <- c(s1 = 2003, s2 = 2003, s3 = 2005, s4 = 2005)

# OLS of y on a constant and the covariates within one cell, leaving out covariates that are
# constant in the cell: coefficients (0 for a covariate left out) and their HC covariance
cell_rows <- function(data, r, year) data[data$region == r & data$year == year, ]
cell_xbar <- function(data, r, year) colMeans(cell_rows(data, r, year)[COVARIATES])
cell_ols <- function(data, r, year, hc = "hc1") {
  rows <- cell_rows(data, r, year)
  kept <- which(vapply(COVARIATES, function(covariate) length(unique(rows[[covariate]])) > 1, TRUE))
  X <- cbind(1, as.matrix(rows[COVARIATES[kept]]))
  XXinv <- solve(crossprod(X))
  beta <- drop(XXinv %*% crossprod(X, rows$y))
  resid <- drop(rows$y - X %*% beta)
  scale <- if (hc == "hc1") nrow(X) / (nrow(X) - ncol(X)) else 1
  V <- scale * XXinv %*% crossprod(X * resid) %*% XXinv
  positions <- c(1, 1 + kept)
  out <- list(beta = numeric(3), V = matrix(0, 3, 3))
  out$beta[positions] <- beta
  out$V[positions, positions] <- V
  out
}
