# Tests of the tables of plot data that didint_plot() returns, against direct computations. The
# periods 2001 to 2008 of the panel are numbered 0 to 7.

plot_object <- function(data = PANEL, treated_regions = TREATED, treatment_times = TIMES, covariates = COVARIATES, ...) {
  quiet(didint_plot("y", "region", "year", data, treated_regions = treated_regions, treatment_times = treatment_times,
                    covariates = covariates, ...))
}
TREATMENT_PERIOD <- structure(TIMES - 2001, names = TREATED)

# The control regions of the treated region r in a period: the never-treated regions and, with
# notyet, the regions of later cohorts that are not yet treated, as in didint()
plot_controls <- function(r, period, notyet) {
  c(CONTROLS, if (notyet) TREATED[TREATMENT_PERIOD > max(period, TREATMENT_PERIOD[[r]])])
}
# Regression of the outcome on the covariates in every cell, evaluated at covariate values x
CELL_BETA <- new.env()
predicted <- function(region, period, x) {
  key <- paste(region, period)
  if (is.null(CELL_BETA[[key]])) CELL_BETA[[key]] <- cell_ols(PANEL, region, 2001 + period)$beta
  sum(CELL_BETA[[key]] * c(1, x))
}
CELL_N <- table(PANEL$region, PANEL$year)
cell_n <- function(region, period) as.vector(CELL_N[cbind(match(region, rownames(CELL_N)), period + 1)])
# The value of every row of a table of integrated changes
expected_changes <- function(table, reference) {
  vapply(seq_len(nrow(table)), function(i) {
    x <- cell_xbar(PANEL, table$treated_region_covars[i], 2001 + table$period[i])
    predicted(table$region[i], table$period[i], x) - predicted(table$region[i], reference[i], x)
  }, 0)
}
# The rows (treated region, period, region) that a table of changes must have, in order
expected_rows <- function(periods_of, notyet) {
  unlist(lapply(TREATED, function(r) lapply(periods_of(r), function(period) paste(r, period, c(r, plot_controls(r, period, notyet))))))
}

test_that("didint_plot() returns a table for each kind of plot", {
  x <- plot_object()
  expect_s3_class(x, "didint_plot")
  expect_identical(available_plot_types(x), PLOT_TYPES)
  expect_identical(x$specs$plot_types, PLOT_TYPES)
  columns <- list(conditional = c("region", "time", "period", "ccc", "lambda", "n"),
                  conditional2 = c("region", "time", "period", "ccc", "delta", "n", "treated_region", "base_period", "treat_period"),
                  integrated = c("region", "time", "period", "delta", "n", "treated_region_covars", "treat_period"),
                  integrated2 = c("region", "time", "period", "delta", "n", "treated_region_covars", "base_period", "treat_period"))
  for (type in names(columns)) {
    expect_identical(names(x[[type]]), columns[[type]])
    # no missing values, and dates and period numbers go together
    expect_false(anyNA(x[[type]]))
    expect_identical(x[[type]]$time, as.character(2001 + x[[type]]$period))
  }
  expect_identical(names(x$event), c("ccc", "time_since_treatment", "y", "se", "ci_lower", "ci_upper", "ngroup"))
  expect_identical(names(x$event_lambdas), c("ccc", "region", "time_since_treatment", "lambda", "n"))

  # The specification that the plots use
  specs <- x$specs
  expect_identical(specs[c("outcome", "covariates", "treated_regions", "treatment_times", "period", "start_date", "end_date", "notyet")],
                   list(outcome = "y", covariates = COVARIATES, treated_regions = TREATED, treatment_times = as.character(TIMES),
                        period = "1 year", start_date = "2001", end_date = "2008", notyet = FALSE))
  expect_equal(specs$treatment_periods, unname(TREATMENT_PERIOD))
  expect_identical(specs$period_labels, as.character(2001:2008))
  expect_setequal(specs$ccc, c("add", "hom", "int", "none", "region", "time"))
  expect_true(plot_object(notyet = TRUE)$specs$notyet)

  # plot_type selects the kinds of plot data: only their tables are filled, with the same data
  some <- plot_object(plot_type = c("integrated2", "Event"))
  expect_identical(available_plot_types(some), c("event", "integrated2"))
  expect_identical(some$specs$plot_types, c("event", "integrated2"))
  expect_identical(some[c("event", "event_lambdas", "integrated2")], x[c("event", "event_lambdas", "integrated2")])
  for (type in c("conditional", "conditional2", "integrated")) {
    expect_equal(nrow(some[[type]]), 0)
    one <- plot_object(plot_type = type)
    expect_identical(available_plot_types(one), type)
    expect_identical(one[[type]], x[[type]])
  }
  expect_setequal(plot_object(plot_type = "conditional2")$specs$ccc, c("add", "hom", "none", "region", "time"))
})

test_that("kinds of plot data that the arguments do not allow", {
  # With "all" they are left out; asked for by name, they are an error
  expect_identical(available_plot_types(plot_object(ccc = "hom")), c("event", "conditional", "conditional2"))
  integrated_only <- plot_object(ccc = "int")
  expect_identical(available_plot_types(integrated_only), c("event", "integrated", "integrated2"))
  expect_identical(unique(integrated_only$event$ccc), "int")
  expect_error(plot_object(ccc = "hom", plot_type = "integrated2"), "needs \"int\" among the 'ccc' options")
  expect_error(plot_object(ccc = "int", plot_type = c("event", "conditional")), "needs a 'ccc' option other than \"int\"")
  expect_error(plot_object(plot_type = "histogram"), "not a valid 'plot_type'")
  expect_error(plot_object(ccc = "homm"), "not a valid 'ccc' option")
  expect_error(plot_object(ci = 1.5), "'ci' must be between 0 and 1")

  # Without the treated regions: only the conditional data, with a warning under "all"; an error
  # if another kind is asked for by name
  without_treated <- function(...) {
    didint_plot("y", "region", "year", PANEL, treatment_times = TIMES, covariates = COVARIATES, ...)
  }
  options <- c("hom", "none")
  expect_warning(without_treated(ccc = options), "Only the conditional parallel trends data are prepared")
  expect_silent(unknown <- without_treated(ccc = options, plot_type = "conditional"))
  expect_identical(available_plot_types(unknown), "conditional")
  expect_length(unknown$specs$treated_regions, 0)
  expect_equal(unknown$specs$treatment_periods, c(3, 5, 6))
  expect_identical(unknown$specs$treatment_times, c("2004", "2006", "2007"))
  expect_error(without_treated(ccc = options, plot_type = c("conditional", "event")), "need the treated regions")
  expect_error(without_treated(ccc = "int", plot_type = "integrated"), "need the treated regions")
  expect_output(print(unknown), "not specified (treatment times: 2004, 2006, 2007)", fixed = TRUE)

  # The observations of a region treated at or before the first date are dropped, as in didint()
  early <- plot_object(treated_regions = c(TREATED, "s06"), treatment_times = c(TIMES, 2001))
  expect_equal(early, plot_object(PANEL[PANEL$region != "s06", ]))
  messages <- warnings_of(didint_plot("y", "region", "year", PANEL, treated_regions = c(TREATED, "s06"),
                                      treatment_times = c(TIMES, 2001), covariates = COVARIATES))
  expect_match(messages, "Their observations are dropped: s06", all = FALSE)
})

test_that("printing the plot data", {
  x <- plot_object()
  text <- capture.output(print(x))
  expect_match(text, "DID-INT plot data", all = FALSE)
  expect_match(text, "s01 (2004)", fixed = TRUE, all = FALSE)
  expect_match(text, "never-treated regions", all = FALSE)
  for (type in PLOT_TYPES) expect_match(text, sprintf("  %-12s   %d rows", type, nrow(x[[type]])), fixed = TRUE, all = FALSE)
  expect_true(all(nchar(text) <= 110))
  expect_identical(wrapped_list(c("aa", "bb", "cc"), 2, width = 6), "aa, bb,\n  cc")
})

test_that("conditional data: the first-stage estimates", {
  x <- plot_object()
  expect_equal(nrow(x$conditional), 5 * 12 * 8)
  expect_equal(x$conditional$n, cell_n(x$conditional$region, x$conditional$period))
  # Under "none" the lambdas are the cell means
  none <- x$conditional[x$conditional$ccc == "none", ]
  means <- tapply(PANEL$y, list(PANEL$region, PANEL$year), mean)
  expect_close(none$lambda, means[cbind(none$region, none$time)])
  for (ccc in c("hom", "time", "region", "add")) {
    rows <- x$conditional[x$conditional$ccc == ccc, ]
    first <- first_stage_of(PANEL, ccc, COVARIATES)
    expect_close(rows$lambda, first$lambda_df$lambda[match(paste(rows$region, rows$time), paste(first$fit$region, year_of(first$fit$time)))])
  }
  # The conditional data do not depend on the other kinds of plot data, and the integrated data
  # do not depend on the other ccc options
  options <- c("hom", "time", "region", "add", "none")
  for (other in list(plot_object(ccc = options), plot_object(plot_type = "conditional"), plot_object(treated_regions = NULL, ccc = options))) {
    expect_identical(other$conditional, x$conditional)
  }
  expect_identical(plot_object(ccc = "int")$integrated, x$integrated)
})

test_that("tables of changes: conditional2, integrated and integrated2", {
  for (notyet in c(FALSE, TRUE)) {
    x <- plot_object(notyet = notyet)
    # conditional2: the change in lambda since the pre-treatment period of the treated region, for
    # that region and its control regions, in every other period
    other_periods <- function(r) setdiff(0:7, TREATMENT_PERIOD[[r]] - 1)
    for (ccc in c("none", "hom", "time", "region", "add")) {
      levels <- x$conditional[x$conditional$ccc == ccc, ]
      lambda <- region_by_period(levels, "lambda")
      rows <- x$conditional2[x$conditional2$ccc == ccc, ]
      now <- cbind(rows$region, rows$period)
      base <- cbind(rows$region, rows$base_period)
      expect_equal(rows$delta, lambda[now] - lambda[base])
      expect_identical(paste(rows$treated_region, rows$period, rows$region), expected_rows(other_periods, notyet))
    }
    rows <- x$conditional2
    expect_equal(rows$n, cell_n(rows$region, rows$period) + cell_n(rows$region, rows$base_period))
    expect_equal(rows$base_period, rows$treat_period - 1)
    expect_equal(rows$treat_period, unname(TREATMENT_PERIOD[rows$treated_region]))

    # integrated: the change in the predicted outcome since the previous period, at the covariate
    # means of the treated region; integrated2: the same since the pre-treatment period
    for (type in c("integrated", "integrated2")) {
      rows <- x[[type]]
      reference <- if (type == "integrated") rows$period - 1 else rows$base_period
      expect_close(rows$delta, expected_changes(rows, reference), 1e-8)
      expect_equal(rows$n, cell_n(rows$region, rows$period) + cell_n(rows$region, reference))
      expect_equal(rows$treat_period, unname(TREATMENT_PERIOD[rows$treated_region_covars]))
      expect_identical(paste(rows$treated_region_covars, rows$period, rows$region),
                       expected_rows(if (type == "integrated") function(r) 1:7 else other_periods, notyet))
    }
    expect_equal(x$integrated2$base_period, x$integrated2$treat_period - 1)
    # In the first treated period the change since the pre-treatment period is the change since the
    # previous period
    first_treated <- function(table) table$delta[table$period == table$treat_period]
    expect_close(first_treated(x$integrated), first_treated(x$integrated2))
  }

  # The control regions with notyet = TRUE are those of didint(): for s01 (treated in period 3),
  # s03 and s04 until period 4, s05 until period 5, and never s02 (the same cohort). For s03
  # (treated in period 5): s05 in period 5 and before, and never s01, s02 or s04.
  controls_of <- function(table, r) table[table$treated_region_covars == r & table$region != r, ]
  s01 <- controls_of(x$integrated, "s01")
  expect_equal(s01$period[s01$region == "s03"], 1:4)
  expect_equal(s01$period[s01$region == "s05"], 1:5)
  expect_false("s02" %in% s01$region)
  s03 <- controls_of(x$integrated2, "s03")
  expect_equal(s03$period[s03$region == "s05"], c(0, 1, 2, 3, 5))
  expect_length(intersect(s03$region, c("s01", "s02", "s04")), 0)
})

test_that("the integrated changes and the ATT(r,t)'s of didint()", {
  # In the first treated period the change is the integrated long difference itself, so ATT(r,g) is
  # the treated region's change minus the mean of its controls' changes: equally weighted under
  # weighting = "none", weighted by n under "both"
  integrated <- plot_object(ccc = "int", plot_type = "integrated")$integrated
  rows <- integrated[integrated$period == integrated$treat_period, ]
  for (weighting in c("none", "both")) {
    rgt <- panel_table(covariates = COVARIATES, agg = "rgt", weighting = weighting)
    for (r in TREATED) {
      own <- rows$treated_region_covars == r & rows$region == r
      controls <- rows$treated_region_covars == r & rows$region != r
      w <- if (weighting == "both") rows$n[controls] else rep(1, sum(controls))
      expect_close(rows$delta[own] - sum(w * rows$delta[controls]) / sum(w), rgt$att_rgt[rgt$region == r & rgt$gvar == rgt$t], 1e-8)
    }
  }
  # Without covariates the changes are those of the cell means, whatever the treated region
  table <- plot_object(ccc = "int", plot_type = "integrated", covariates = NULL)$integrated
  means <- tapply(PANEL$y, list(PANEL$region, PANEL$year), mean)
  expect_close(table$delta, means[cbind(table$region, table$time)] - means[cbind(table$region, as.character(2000 + table$period))])
})

test_that("gvar, and regions that are not observed in every period", {
  # gvar gives the treated regions as well
  data <- PANEL
  data$gvar <- ifelse(data$region %in% TREATED, TIMES[match(data$region, TREATED)], 0)
  expect_identical(plot_object(data, NULL, NULL, gvar = "gvar"), plot_object())

  # A region that is not observed in a period has no change into or out of that period, and a
  # treated region that is not observed in a period has no rows for it
  gap <- PANEL[!(PANEL$region == "s07" & PANEL$year == 2004) & !(PANEL$region == "s01" & PANEL$year == 2006), ]
  table <- plot_object(gap, ccc = "int", plot_type = "integrated")$integrated
  s07 <- table[table$treated_region_covars == "s02" & table$region == "s07", ]
  expect_identical(s07$time, c("2002", "2003", "2006", "2007", "2008"))
  s01 <- table[table$treated_region_covars == "s01", ]
  expect_false("2006" %in% s01$time)
  expect_identical(s01$time[s01$region == "s01"], c("2002", "2003", "2004", "2005", "2008"))
  expect_true("2007" %in% s01$time[s01$region == "s06"])

  # A treated region that is not observed in its pre-treatment period has no changes since that
  # period
  gap <- PANEL[!(PANEL$region == "s01" & PANEL$year == 2003), ]
  x <- plot_object(gap, plot_type = c("conditional2", "integrated2"))
  expect_setequal(x$conditional2$treated_region, TREATED[-1])
  expect_setequal(x$integrated2$treated_region_covars, TREATED[-1])
})

test_that("event study data", {
  x <- plot_object()
  # The first stage is that of the other plot data and of didint(), on all regions: the lambdas of
  # the treated regions are those of the conditional table
  lambdas <- x$event_lambdas[x$event_lambdas$ccc != "int", ]
  position <- match(paste(lambdas$ccc, lambdas$region, TREATMENT_PERIOD[lambdas$region] + lambdas$time_since_treatment),
                    paste(x$conditional$ccc, x$conditional$region, x$conditional$period))
  expect_equal(nrow(lambdas), 5 * 5 * 8)
  expect_identical(lambdas$lambda, x$conditional$lambda[position])
  expect_equal(lambdas$n, x$conditional$n[position])
  expect_setequal(x$event_lambdas$region, TREATED)

  # The estimates are the means of the treated regions' lambdas, weighted by their numbers of
  # observations, with the standard error of a weighted regression on a constant
  for (i in seq_len(nrow(x$event))) {
    group <- x$event_lambdas[x$event_lambdas$ccc == x$event$ccc[i] & x$event_lambdas$time_since_treatment == x$event$time_since_treatment[i], ]
    expect_equal(x$event$y[i], weighted.mean(group$lambda, group$n))
    expect_equal(x$event$ngroup[i], nrow(group))
    if (nrow(group) > 1) {
      se <- final_regression_results(matrix(1, nrow(group), 1), group$lambda, group$n, "hc1")$beta_hat_se
      expect_equal(c(x$event$se[i], x$event$ci_upper[i]), c(se, x$event$y[i] + qt(0.975, nrow(group) - 1) * se))
    }
  }
  # Unweighted, and with another confidence level
  unweighted <- plot_object(plot_type = "event", weights = FALSE, ccc = "none")$event
  none <- x$event_lambdas[x$event_lambdas$ccc == "none", ]
  expect_equal(unweighted$y, as.vector(tapply(none$lambda, none$time_since_treatment, mean)))
  narrower <- plot_object(plot_type = "event", ci = 0.9)$event
  expect_identical(narrower$y, x$event$y)
  expect_true(all(narrower$ci_lower > x$event$ci_lower, na.rm = TRUE))
})
