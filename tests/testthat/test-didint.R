# Tests of didint() and didint_plot() on simulated survey data

survey_didint <- function(data = SURVEY, treatment_times = SURVEY_TIMES, treated_regions = SURVEY_TREATED, ..., nperm = 19) {
  quiet(didint("coll", "state", "year", data, treated_regions = treated_regions, treatment_times = treatment_times,
               covariates = SURVEY_COVARIATES, seed = 1234, nperm = nperm, ...))
}

# The survey data with 15% of the values missing in every column used
with_missing_values <- function() {
  data <- SURVEY
  set.seed(1234)
  for (column in c("asian", "black", "male", "coll", "year", "state")) data[[column]][runif(nrow(data)) < 0.15] <- NA
  data
}

test_that("every aggregation, model and jackknife gives finite results on simulated survey data", {
  models <- c(cohort = "region", simple = "hom", rgt = "add", region = "time", time = "int", calendar = "int")
  for (agg in names(models)) for (truejack in c(FALSE, TRUE)) for (notyet in c(FALSE, TRUE)) {
    if (notyet && !truejack) next
    result <- survey_didint(agg = agg, ccc = models[[agg]], truejack = truejack, notyet = notyet)
    expect_true(all(is.finite(c(result$agg$att, result$agg$se, result$agg$jknife_se, result$agg$ri_pval, result$sub$att))))
  }
  # Common adoption
  for (truejack in c(FALSE, TRUE)) {
    result <- survey_didint(treatment_times = SURVEY_TIMES[1], truejack = truejack)
    expect_true(all(is.finite(unlist(result$agg[-1]))))
  }
})

test_that("rows with missing values are dropped", {
  data <- with_missing_values()
  complete <- data[complete.cases(data[c("asian", "black", "male", "coll", "year", "state")]), ]
  for (treatment_times in list(SURVEY_TIMES, SURVEY_TIMES[1])) for (truejack in c(FALSE, TRUE)) {
    result <- survey_didint(data, treatment_times, truejack = truejack)
    expect_true(is.finite(result$agg$att))
    expect_identical(as.data.frame(result), as.data.frame(survey_didint(complete, treatment_times, truejack = truejack)))
  }
})

test_that("agg = \"none\" raises an informative error", {
  expect_error(survey_didint(agg = "none"), "agg = \"none\" has been removed")
})

test_that("a gvar column, a time column of strings, and start_date, end_date and freq", {
  reference <- as.data.frame(survey_didint())
  with_gvar <- SURVEY
  with_gvar$gvar <- SURVEY_TIMES[match(SURVEY$state, SURVEY_TREATED)]
  expect_identical(as.data.frame(survey_didint(with_gvar, NULL, NULL, gvar = "gvar")), reference)
  strings <- SURVEY
  strings$year <- as.character(strings$year)
  result <- survey_didint(strings, as.character(SURVEY_TIMES), date_format = "yyyy", start_date = "1989", end_date = "2000", freq = "yearly")
  expect_identical(as.data.frame(result), reference)
})

test_that("didint_plot() on simulated survey data", {
  plot_survey <- function(data = SURVEY, ...) {
    quiet(didint_plot("coll", "state", "year", data, treatment_times = SURVEY_TIMES, covariates = SURVEY_COVARIATES, ...))
  }
  for (data in list(SURVEY, with_missing_values())) {
    # With the treated regions: every kind of plot data
    x <- plot_survey(data, treated_regions = SURVEY_TREATED)
    expect_identical(available_plot_types(x), PLOT_TYPES)
    expect_false(anyNA(x$conditional$lambda))
  }
  # Without them only the conditional data can be prepared
  x <- plot_survey(ccc = c("hom", "region"), plot_type = "conditional")
  expect_identical(available_plot_types(x), "conditional")
  expect_setequal(x$conditional$ccc, c("hom", "region"))
  # Event study rows are sorted by ccc option and by period relative to treatment
  x <- plot_survey(treated_regions = SURVEY_TREATED, plot_type = "event", ccc = c("int", "hom"))
  expect_identical(available_plot_types(x), "event")
  expect_identical(order(x$event$ccc, x$event$time_since_treatment), seq_len(nrow(x$event)))
  expect_identical(unique(x$event$ccc), c("hom", "int"))
})

test_that("edgecase gives finite SEs for two-row ATT(r,t) regressions, with identical estimates", {
  # Two treated regions in different cohorts and one control, so that every ATT(r,t) regression
  # has two rows. Sub-aggregates with a single ATT(r,t) report its SE; those with several get
  # their SE from the spread of their ATT(r,t)'s either way.
  data <- SURVEY[SURVEY$state %in% c(71, 88, 11), ]
  run <- function(...) as.data.frame(survey_didint(data, ..., nperm = 1))
  for (ccc in c("int", "region", "time", "hom")) {
    for (agg in AGGS) {
      suffix <- SUB_AGG_SPECS[[agg]]$suffix
      se <- paste0("se_", suffix)
      edge <- run(c(2000, 1991), c(88, 71), ccc = ccc, agg = agg, edgecase = TRUE)
      no_edge <- run(c(2000, 1991), c(88, 71), ccc = ccc, agg = agg)
      expect_true(all(is.finite(edge[[se]])))
      expect_true(any(is_missing_value(no_edge[[se]])))
      expect_close(edge[[suffix]], no_edge[[suffix]])
      expect_close(edge$agg_att[1], no_edge$agg_att[1])
      both <- !is.na(no_edge[[se]])
      expect_close(edge[[se]][both], no_edge[[se]][both])
    }
    # Common adoption with one control and many periods: the regression has residuals to build
    # its standard error from, so edgecase changes nothing
    edge <- run(1991, 71, ccc = ccc, edgecase = TRUE)
    expect_true(is.finite(edge$se_agg_att))
    expect_identical(edge, run(1991, 71, ccc = ccc))
  }
})
