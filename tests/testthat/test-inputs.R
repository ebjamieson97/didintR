# Tests of input handling and of degenerate data: the kinds of data frames and columns accepted,
# covariates without within-cell variation or collinear within a cell, treatment times outside
# the sample, period detection, duplicated treated regions, gvar columns, date formats and the
# argument shapes that didint_plot() accepts

without_cohort <- structure(TIMES, names = TREATED)
gvar_column <- function(never) {
  gvar <- TIMES[match(PANEL$region, TREATED)]
  gvar[is.na(gvar)] <- never
  gvar
}

test_that("tibbles, data.tables, factors and region labels of every type give the same results", {
  reference <- panel_table(covariates = COVARIATES, agg = "region")
  same <- function(...) expect_identical(panel_table(..., covariates = COVARIATES, agg = "region"), reference)
  factors <- PANEL
  factors$region <- factor(PANEL$region, levels = rev(sort(unique(PANEL$region))))
  same(factors)
  integers <- PANEL
  integers$year <- as.integer(PANEL$year)
  integers$x2 <- as.integer(PANEL$x2)
  same(integers)
  same(treated_regions = factor(TREATED))
  if (requireNamespace("tibble", quietly = TRUE)) same(tibble::as_tibble(PANEL))
  if (requireNamespace("data.table", quietly = TRUE)) same(data.table::as.data.table(PANEL))

  # Numbers as region labels, given as numbers or as strings. Sorting by label keeps the order.
  numbered <- PANEL
  numbered$region <- 100 + as.numeric(substr(PANEL$region, 2, 3))
  numbers <- 100 + as.numeric(substr(TREATED, 2, 3))
  by_number <- panel_table(numbered, numbers, covariates = COVARIATES, agg = "region")
  expect_identical(by_number$region, as.character(numbers))
  expect_identical(by_number[names(by_number) != "region"], reference[names(reference) != "region"])
  numbered$region <- as.integer(numbered$region)
  expect_identical(panel_table(numbered, numbers, covariates = COVARIATES, agg = "region"), by_number)
  numbered$region <- as.character(numbered$region)
  expect_identical(panel_table(numbered, as.character(numbers), covariates = COVARIATES, agg = "region"), by_number)
})

test_that("the caller's data is left as it was", {
  data <- PANEL
  data$sex <- factor(ifelse(data$x2 == 1, "female", "male"))
  before <- unserialize(serialize(data, NULL))
  panel_didint(data, covariates = c("x1", "sex"))
  quiet(didint_plot("y", "region", "year", data, treated_regions = TREATED, treatment_times = TIMES, covariates = c("x1", "sex")))
  expect_identical(data, before)
  if (requireNamespace("data.table", quietly = TRUE)) {
    table <- data.table::as.data.table(data)
    panel_didint(table, covariates = c("x1", "sex"))
    expect_identical(table, data.table::as.data.table(before))
  }
})

test_that("a two-category string covariate equals its numeric dummy", {
  # "female" is the reference category (first in sorted order), so the dummy is 1 - x2
  data <- PANEL
  data$sex <- ifelse(data$x2 == 1, "female", "male")
  if (data$sex[1] == "female") data$sex <- ifelse(data$x2 == 1, "male", "female")
  expect_close(panel_table(data, covariates = c("x1", "sex"), agg = "rgt")$att_rgt, panel_table(covariates = COVARIATES, agg = "rgt")$att_rgt)
})

test_that("a covariate that is constant within every cell changes nothing", {
  # A covariate measured at the region-period level is absorbed by the cell dummies. Its values
  # here are ones whose within-cell demeaning is not exact in floating point.
  data <- PANEL
  cell <- match(paste(data$region, data$year), unique(paste(data$region, data$year)))
  data$unemp <- round(3 + 6 * abs(sin(12.9898 * cell)), 1)
  data$income <- round(30000 + 30000 * abs(sin(78.233 * cell)), 2)
  rgt <- function(...) panel_table(..., agg = "rgt")
  for (ccc in c("hom", "region", "time", "add", "int")) {
    without <- rgt(data, ccc = ccc)
    expect_close(rgt(data, ccc = ccc, covariates = "unemp")$att_rgt, without$att_rgt)
    expect_close(rgt(data, ccc = ccc, covariates = c("unemp", "income"))$att_rgt, without$att_rgt)
    base <- rgt(data, ccc = ccc, covariates = COVARIATES)
    both <- rgt(data, ccc = ccc, covariates = c(COVARIATES, "unemp", "income"))
    expect_close(both$att_rgt, base$att_rgt)
    expect_close(both$agg_att[1], base$agg_att[1])
  }
  # The estimates do not depend on edgecase either (two treated regions with different treatment
  # times and one control, so that every ATT(r,t) has a single control)
  trio <- data[data$region %in% c("s01", "s03", "s06"), ]
  for (ccc in c("hom", "region", "time")) {
    run <- function(edgecase) rgt(trio, c("s01", "s03"), c(2004, 2006), ccc = ccc, covariates = c("x1", "unemp"), edgecase = edgecase)
    expect_close(run(TRUE)$att_rgt, run(FALSE)$att_rgt)
    expect_false(anyNA(run(TRUE)$se_att_rgt))
    expect_true(all(is_missing_value(run(FALSE)$se_att_rgt)))
  }
  # Region-period level data (one observation per cell): no covariate has within-cell variation,
  # so every ccc gives the estimates without covariates
  aggregated <- aggregate(cbind(y, x1, x2) ~ region + year, PANEL, mean)
  without <- panel_table(aggregated, agg = "cohort")
  for (ccc in c("hom", "region", "time", "add", "int")) {
    expect_close(panel_table(aggregated, ccc = ccc, agg = "cohort", covariates = COVARIATES)$att_cohort, without$att_cohort)
  }
})

test_that("ccc = \"int\": covariates that are collinear with the intercept within a cell", {
  # A factor covariate whose reference category does not occur in one cell: that cell's dummies
  # add up to one. One of them must be dropped there, so that adding a constant to every outcome
  # changes no estimate.
  data <- PANEL
  data$cat <- c("u", "v", "w")[1 + seq_len(nrow(data)) %% 3]
  in_cell <- data$region == "s06" & data$year == 2005
  data$cat[in_cell] <- c("v", "w")[1 + seq_len(sum(in_cell)) %% 2]
  # The covariates kept in a cell: the pruning rule applied to the cell's centered covariates
  kept_in_cell <- function(W) which(prune_covariate_columns(sweep(W, 2, colMeans(W)))$kept)
  expect_equal(kept_in_cell(cbind(data$cat[in_cell] == "v", data$cat[in_cell] == "w") + 0), 1)

  # Collinearity is recognized through the rounding error that centering leaves behind, with a
  # tolerance wide enough not to depend on the processor: three dummies that add up to one, and
  # a covariate that is another one plus a large constant. The covariate listed last is the one
  # dropped. Covariates that are not collinear are all kept.
  third <- seq_len(sum(in_cell)) %% 3
  expect_equal(kept_in_cell(cbind(third == 0, third == 1, third == 2) + 0), 1:2)
  x1 <- PANEL$x1[in_cell]
  expect_equal(kept_in_cell(cbind(x1, 1000 + 3 * x1)), 1)
  expect_equal(kept_in_cell(cbind(x1, 1e6 + x1 / 7)), 1)
  expect_equal(kept_in_cell(cbind(x1, PANEL$x2[in_cell])), 1:2)
  expect_equal(kept_in_cell(cbind(x1, x1^2)), 1:2)

  rgt <- function(data, ...) panel_table(data, ccc = "int", agg = "rgt", ...)$att_rgt
  shift <- function(data) transform(data, y = y + 100)
  with_cat <- function(data) rgt(data, covariates = "cat", ref = c(cat = "u"))
  expect_close(with_cat(shift(data)), with_cat(data), 1e-8)
  expect_identical(rgt(data, covariates = "cat", ref = list(cat = "u")), with_cat(data))
  # Numeric covariates with x2 an exact linear function of x1 plus a constant in one cell
  numeric <- PANEL
  numeric$x2[in_cell] <- 2 + 3 * numeric$x1[in_cell]
  expect_close(rgt(shift(numeric), covariates = COVARIATES), rgt(numeric, covariates = COVARIATES), 1e-8)
  # A cell with as many observations as coefficients before the collinear dummy is dropped
  expect_true(all(is.finite(with_cat(data[!in_cell | cumsum(in_cell) <= 3, ]))))
})

test_that("hc4 with weighted regressions and few controls", {
  # The single treated row of an ATT(r,t) regression has leverage 1, which rounding can put just
  # above 1. Its HC4 standard error is NaN, as for HC2 and HC3, and nothing errors.
  for (n_controls in 2:7) for (weighting in c("both", "none")) {
    data <- PANEL[PANEL$region %in% c(TREATED, CONTROLS[seq_len(n_controls)]), ]
    rgt <- panel_table(data, hc = "hc4", weighting = weighting, agg = "rgt")
    expect_true(all(is.nan(rgt$se_att_rgt)))
    expect_true(is.finite(rgt$se_agg_att[1]))
    expect_true(is.finite(panel_table(data, hc = "hc4", weighting = weighting, agg = "cohort")$se_agg_att[1]))
  }
})

test_that("treatment times outside the sample", {
  # A region treated at or before the first period is treated throughout: it is neither a treated
  # region of the analysis nor a valid control, and its observations are dropped
  rgt <- function(...) panel_table(..., agg = "rgt")
  times <- c(2004, 2004, 2006, 2006, 2001)
  always_treated <- rgt(treatment_times = times)
  expect_identical(always_treated, rgt(PANEL[PANEL$region != "s05", ], TREATED[1:4], times[1:4]))
  expect_gt(max(abs(always_treated$att_rgt - rgt(treated_regions = TREATED[1:4], treatment_times = times[1:4])$att_rgt)), 1e-6)
  run <- function(data, time, times) {
    didint("y", "region", time, data, treated_regions = TREATED, treatment_times = times, nperm = 9, seed = 1234, agg = "rgt")
  }
  expect_match(warnings_of(run(PANEL, "year", times)), "treated at or before the first date", all = FALSE)
  # The same through start_date
  windowed <- rgt(start_date = 2005)
  expect_setequal(windowed$region, c("s03", "s04", "s05"))
  expect_identical(windowed, rgt(PANEL[!PANEL$region %in% c("s01", "s02") & PANEL$year >= 2005, ], TREATED[3:5], TIMES[3:5]))

  # A region treated after the last date is untreated throughout and serves as a control
  dated <- PANEL
  dated$date <- as_year_date(PANEL$year)
  dates <- as_year_date(TIMES)
  late <- c(dates[1:4], as.Date("2008-06-01"))
  messages <- warnings_of(later <- as.data.frame(run(dated, "date", late)))
  expect_match(messages, "treated after the last date", all = FALSE)
  expect_false("s05" %in% later$region)
  without <- quiet(didint("y", "region", "date", dated, treated_regions = TREATED[1:4], treatment_times = dates[1:4], nperm = 9,
                          seed = 1234, agg = "rgt"))
  expect_identical(later, as.data.frame(without))
  # No treated region within the sample
  expect_error(rgt(treated_regions = "s01", treatment_times = 2001), "None of the treated regions")
})

test_that("automatic period length", {
  length_of <- function(...) period_string(get_max_period(as.Date(c(...))))
  years <- function(...) period_string(get_max_period(as_year_date(c(...))))
  expect_identical(years(2001:2008), "1 year")
  expect_identical(years(2001, 2003, 2005, 2007), "2 years")
  expect_identical(years(1995, 2000, 2005, 2010), "5 years")   # gaps of 1826, 1827, 1826 days
  expect_identical(years(1990, 2000, 2010, 2020), "10 years")
  expect_identical(years(2001, 2007, 2013), "6 years")
  expect_identical(years(1999, 2006, 2013), "7 years")
  expect_identical(years(1896, 1900, 1904), "4 years")         # 1900 is not a leap year
  expect_identical(length_of("2001-01-01", "2002-02-05"), "2 years")   # 400 days: rounded up
  expect_identical(length_of("2001-01-01", "2001-02-01", "2001-03-01"), "1 month")
  expect_identical(length_of("2001-01-01", "2001-01-08"), "1 week")

  # Five-yearly data gives the estimates of the yearly data it was relabelled from
  relabel <- function(year) 2001 + 5 * (year - 2001)
  five_yearly <- panel_didint(transform(PANEL, year = relabel(year)), TREATED, relabel(TIMES), agg = "rgt")
  expect_identical(five_yearly$specs$period, "5 years")
  expect_close(five_yearly$sub$att, panel_table(agg = "rgt")$att_rgt)
})

test_that("a treated region can only be listed once", {
  expect_error(panel_table(treated_regions = c(TREATED, "s01"), treatment_times = c(TIMES, 2004)), "listed more than once")
  expect_error(panel_table(treated_regions = c(TREATED, "s01"), treatment_times = c(TIMES, 2005)), "listed more than once")
  expect_error(panel_table(treatment_times = c(2004, 2006)), "same length")
  # A gvar column that is not constant within a region
  data <- PANEL
  data$gvar <- gvar_column(0)
  data$gvar[match("s01", data$region)] <- 2005
  expect_error(panel_table(data, NULL, NULL, gvar = "gvar"), "more than one value in the 'gvar' column")
})

test_that("gvar columns: numbers, dates, and rows with a missing region", {
  reference <- panel_table(agg = "rgt")
  data <- PANEL
  for (never in c(0, NA)) {
    data$gvar <- gvar_column(never)
    expect_identical(panel_table(data, NULL, NULL, gvar = "gvar", agg = "rgt"), reference)
  }
  # Blank text marks a never-treated region too
  text <- PANEL
  text$year <- as.character(text$year)
  by_text <- lapply(c("0", "", "  "), function(never) {
    text$gvar <- as.character(gvar_column(never))
    panel_table(text, NULL, NULL, gvar = "gvar", agg = "rgt", date_format = "yyyy")
  })
  expect_identical(by_text[[2]], by_text[[1]])
  expect_identical(by_text[[3]], by_text[[1]])
  # A Date time column with a Date gvar column that is missing for never-treated regions
  data$date <- as_year_date(PANEL$year)
  data$gdate <- as.Date(ifelse(is.na(data$gvar), NA, paste0(data$gvar, "-01-01")))
  dated <- quiet(didint("y", "region", "date", data, gvar = "gdate", agg = "rgt", nperm = 9, seed = 1234))
  expect_close(dated$sub$att, reference$att_rgt)
  # Rows with a missing region are dropped, with gvar as with treated_regions
  data$gvar <- gvar_column(0)
  gone <- seq(1, nrow(data), by = 17)
  data$region[gone] <- NA
  expect_close(panel_table(data, NULL, NULL, gvar = "gvar", agg = "rgt")$att_rgt, panel_table(PANEL[-gone, ], agg = "rgt")$att_rgt)
})

test_that("the ways to give hc, freq_multiplier and dates, and date formats", {
  reference <- panel_table(agg = "cohort", hc = "hc1")
  for (hc in list(1, 1L, "HC1")) expect_identical(panel_table(agg = "cohort", hc = hc), reference)
  expect_identical(panel_table(agg = "cohort", freq = "year", freq_multiplier = 1), reference)
  expect_identical(panel_table(agg = "cohort", start_date = 2001, end_date = 2008), reference)
  expect_error(panel_table(freq = "year", freq_multiplier = 0), "freq_multiplier")
  expect_error(panel_table(hc = 7), "'hc' must be one of")

  # Date formats are not case sensitive, and an unrecognized one is an error
  data <- PANEL
  data$date <- as_year_date(PANEL$year)
  run <- function(date_format) {
    quiet(didint("y", "region", "date", data, treated_regions = TREATED, treatment_times = as_year_date(TIMES), agg = "cohort",
                 nperm = 9, seed = 1234, freq = "year", date_format = date_format))
  }
  lower <- run("yyyy-mm-dd")
  expect_identical(c(lower$specs$start_date, lower$specs$end_date), c("2001-01-01", "2008-01-01"))
  expect_identical(run("YYYY-MM-DD")$table, lower$table)
  expect_error(run("garbage"), "date_format")

  # String dates in the data and in treatment_times
  data$text <- paste0(data$year, "/06/15")
  text <- quiet(didint("y", "region", "text", data, treated_regions = TREATED, treatment_times = paste0(TIMES, "/01/01"),
                       date_format = "yyyy/mm/dd", freq = "year", agg = "cohort", nperm = 9, seed = 1234))
  expect_close(text$sub$att, reference$att_cohort)
})

test_that("didint_plot() accepts the argument shapes that didint() accepts", {
  plot_data <- function(...) quiet(didint_plot("y", "region", "year", PANEL, ...))
  pair <- c("s01", "s02")
  for (plot_type in c("all", "event")) {
    vectors <- plot_data(treated_regions = pair, treatment_times = c(2004, 2004), plot_type = plot_type, covariates = COVARIATES)
    # A single treatment time for several treated regions
    expect_identical(plot_data(treated_regions = pair, treatment_times = 2004, plot_type = plot_type, covariates = COVARIATES), vectors)
    expect_error(plot_data(treated_regions = c(pair, "s03"), treatment_times = c(2004, 2006), plot_type = plot_type), "same length")
    expect_error(plot_data(treated_regions = c("s01", "s01"), treatment_times = c(2004, 2004), plot_type = plot_type),
                 "listed more than once")
  }
  expect_error(plot_data(treated_regions = "s01", treatment_times = 2004, ccc = "homm"), "not a valid 'ccc' option")
})

test_that("randomization inference needs every region's long difference", {
  # s1 is the only region treated in 2003 and is not observed in 2006. That period only matters
  # for the 2005 cohort, where s1 could not stand in as a treated region: the randomization
  # inference is not performed.
  cohorts <- c(s1 = 2003, s3 = 2005)
  data <- small_panel(cohorts, effect = 1, noise = 0.3)
  expect_false(is.na(small_table(data, cohorts, agg = "cohort")$ri_pval_agg_att[1]))
  with_gap <- small_table(data[!(data$region == "s1" & data$year == 2006), ], cohorts, agg = "cohort")
  expect_true(all(is_missing_value(c(with_gap$ri_pval_att_cohort, with_gap$ri_pval_agg_att[1], with_gap$nperm[1]))))
})

test_that("the jackknife with a cohort or a policy of a single region gives no warning", {
  # Deleting the only treated region of a cohort leaves that cohort's ATT undefined, so it has no
  # jackknife SE, and the aggregate is defined over the other cohorts: its jackknife SE is
  # reported
  cohorts <- c(s1 = 2003, s2 = 2003, s3 = 2005)
  data <- small_panel(cohorts, effect = 1, noise = 0.3)
  run <- function(...) {
    didint("y", "region", "year", data, treated_regions = names(cohorts), treatment_times = unname(cohorts), nperm = 399, seed = 1234, ...)
  }
  for (agg in c("cohort", "simple", "time", "calendar")) expect_false(any(grepl("jackknife", tolower(warnings_of(run(agg = agg))))))
  result <- quiet(run(agg = "cohort"))
  expect_identical(is.na(result$sub$jknife_se), c(FALSE, TRUE))
  expect_false(is.na(result$agg$jknife_se) || is.na(result$agg$jknife_pval))
  messages <- warnings_of(pooled <- run(treated_policies = c("A", "A", "B"), agg = "policy", combine_policies = TRUE))
  expect_false(any(grepl("jackknife", tolower(messages))))
  expect_identical(is.na(pooled$agg$jknife_se), c(FALSE, FALSE, TRUE))
})

test_that("treatment times inside the last period", {
  # Monthly data in yearly periods: observations from a treatment time inside the last year on are
  # in a period of their own, for every region, as if they were from the next year
  monthly <- expand.grid(month = 1:12, year = 2001:2004, region = letters[1:6], stringsAsFactors = FALSE)
  i <- match(monthly$region, letters)
  monthly$date <- as.Date(sprintf("%d-%02d-01", monthly$year, monthly$month))
  late <- monthly$date >= as.Date("2004-10-01")
  monthly$y <- sin(37 * i + 5 * monthly$year + monthly$month) / 10 + (late & monthly$region == "a")
  monthly$x <- cos(11 * i * monthly$month + monthly$year)
  yearly <- monthly
  yearly$date <- ifelse(late, 2005, monthly$year)
  run <- function(data, times, ...) {
    as.data.frame(quiet(didint("y", "region", "date", data, treated_regions = c("a", "b"), treatment_times = times,
                               covariates = "x", nperm = 9, seed = 1, ...)))
  }
  times <- as.Date(c("2004-10-01", "2003-01-01"))
  same <- function(...) {
    # (apart from the last date of the data)
    dated <- run(monthly, times, ..., freq = "year")
    relabelled <- run(yearly, c(2005, 2003), ...)
    expect_identical(c(dated$end_date[1], relabelled$end_date[1]), c("2004", "2005"))
    dated$end_date <- relabelled$end_date <- NULL
    expect_equal(dated, relabelled)
  }
  for (ccc in c("hom", "int")) {
    same(ccc = ccc, agg = "rgt")
    same(ccc = ccc, notyet = TRUE)
  }
  effect <- quiet(didint("y", "region", "date", monthly, treated_regions = "a", treatment_times = times[1], freq = "year", nperm = 5))
  expect_equal(effect$agg$att, 1, tolerance = 0.2)

  # Two dates that the automatic period length puts in one period
  two <- data.frame(region = rep(c("a", "b", "c"), each = 4), date = rep(as.Date(c("2020-01-01", "2020-01-11")), 6),
                    y = c(1, 5, 2, 6, 0, 1, 1, 2, 3, 3, 4, 4))
  result <- quiet(didint("y", "region", "date", two, treated_regions = "a", treatment_times = as.Date("2020-01-11"), nperm = 5))
  expect_equal(result$agg$att, 3.5)
})

test_that("categories do not depend on the order of the rows", {
  # Four categories, not all of them in every cell, so that under "int" cells drop some
  i <- seq_len(nrow(PANEL))
  panel <- PANEL
  panel$cat <- c("w", "a", "m", "e")[1 + (i * i + i %/% 7) %% 4]
  for (ccc in c("hom", "int")) for (ref in list(NULL, c(cat = "m"))) {
    run <- function(data) panel_table(data, ccc = ccc, agg = "rgt", covariates = c("cat", "x1"), ref = ref)$att_rgt
    original <- run(panel)
    expect_equal(run(panel[rev(i), ]), original, tolerance = 1e-8)
    for (first in c("w", "a", "m", "e")) {
      expect_equal(run(panel[order(panel$cat != first), ]), original, tolerance = 1e-8)
    }
  }
  expect_identical(process_covariates("cat", panel, NULL)$covariates_to_include, c("cat_e", "cat_m", "cat_w"))
  expect_identical(process_covariates("cat", panel, c(cat = "m"))$covariates_to_include, c("cat_a", "cat_e", "cat_w"))
})

test_that("categorical covariates: factor, order of the levels, blank text, a single category", {
  panel <- PANEL
  i <- seq_len(nrow(panel))
  code <- (i * i + i %/% 7) %% 4
  panel$code <- c(2L, 10L, 1L, 3L)[1 + code]            # sorted as numbers: 1, 2, 3, 10
  panel$letter <- c("b", "d", "a", "c")[1 + code]       # the same categories in the same order
  panel$flag <- code == 1
  panel$flag_text <- as.character(panel$flag)
  names_of <- function(covariates, ref = NULL, factor = NULL) {
    process_covariates(covariates, working_data(panel, "y", "region", "year", covariates), ref, factor)$covariates_to_include
  }
  expect_identical(names_of("code", factor = "code"), c("code_2", "code_3", "code_10"))
  expect_identical(names_of("code", ref = list(code = 3), factor = "code"), c("code_1", "code_2", "code_10"))
  expect_identical(names_of("flag", factor = "flag"), "flag_not_0")
  expect_identical(names_of("code"), "code")
  for (ccc in c("hom", "int", "add")) {
    run <- function(...) panel_table(panel, ccc = ccc, agg = "rgt", ...)
    expected <- run(covariates = c("letter", "x1"))
    expect_identical(run(covariates = c("code", "x1"), factor = "code"), expected)
    expect_identical(run(covariates = c("code", "x1"), factor = ~code), expected)
    expect_identical(run(covariates = c("code", "x1"), factor = list("code"), ref = c(code = 3)),
                     run(covariates = c("letter", "x1"), ref = c(letter = "c")))
    expect_identical(run(covariates = "flag", factor = "flag"), run(covariates = "flag_text"))
  }
  plotted <- function(...) quiet(didint_plot("y", "region", "year", panel, treated_regions = TREATED, treatment_times = TIMES, ...))
  expect_identical(plotted(covariates = "code", factor = "code")$integrated2, plotted(covariates = "letter")$integrated2)
  expect_identical(check_factor(~ a + b), c("a", "b"))
  expect_identical(check_factor(c(~a, ~b)), c("a", "b"))
  expect_error(check_factor(1), "'factor' must be a character vector")
  expect_true("'factor' contains 'cod', which is not one of the 'covariates'. It is ignored." %in%
                warnings_of(didint("y", "region", "year", panel, treated_regions = TREATED, treatment_times = TIMES,
                                   covariates = "code", factor = "cod", nperm = 5)))
  expect_identical(panel_table(panel, covariates = "code", factor = "cod"), panel_table(panel, covariates = "code"))
  expect_error(panel_table(panel, covariates = "code", factor = "code", ref = c(code = 7)), "Reference category '7' not found")

  # The levels of a factor decide the order
  panel$levels <- factor(panel$letter, levels = c("c", "a", "d", "b", "unused"))
  expect_identical(names_of("levels"), c("levels_a", "levels_d", "levels_b"))
  panel$renamed <- unname(c(c = "p", a = "q", d = "r", b = "s")[panel$letter])
  expect_identical(panel_table(panel, covariates = "levels"), panel_table(panel, covariates = "renamed"))

  # Blank text is missing
  without <- blank <- panel
  without$letter[c(3, 8)] <- NA
  blank$letter[c(3, 8)] <- c("", "  ")
  blank$levels <- factor(blank$letter)
  expected <- panel_table(without, covariates = "letter")
  expect_identical(panel_table(blank, covariates = "letter"), expected)
  expect_identical(panel_table(blank, covariates = "levels"), expected)
  call <- function(data, ...) {
    didint("y", "region", "year", data, treated_regions = TREATED, treatment_times = TIMES, nperm = 5, seed = 1, ...)
  }
  expect_match(paste(warnings_of(call(blank, covariates = "letter")), collapse = "\n"), "blank text in the 'letter' column")

  # A covariate with a single category is left out
  panel$one <- "a"
  panel$number_one <- 1
  expect_match(paste(warnings_of(call(panel, covariates = c("one", "x1", "number_one"), factor = "number_one")), collapse = "\n"),
               "only one category and are left out: one, number_one")
  result <- quiet(call(panel, covariates = c("one", "x1")))
  expect_identical(result$specs$covariates, "x1")
  expect_identical(as.data.frame(result), as.data.frame(quiet(call(panel, covariates = "x1"))))
  result <- quiet(call(panel, covariates = "one", ref = c(one = "a")))
  expect_identical(result$specs$covariates, character(0))
  expect_identical(as.data.frame(result), as.data.frame(quiet(call(panel))))
})

test_that("a cell with a constant outcome has no edge-case standard error under int", {
  # Its covariate slopes and residuals are zero, and so is its estimated variance
  for (scale in c(1, 0.1, 12345.678, 1e6 / 3)) {
    data <- PANEL[PANEL$region %in% c("s01", "s03", "s06"), ]
    data$y <- data$y * scale
    data$y[data$region == "s06" & data$year == 2005] <- scale
    result <- panel_table(data, treated_regions = c("s01", "s03"), treatment_times = c(2004, 2006), covariates = "x1", ccc = "int",
                          agg = "rgt", edgecase = TRUE)
    # s03 is compared with the control's 2005, its period before treatment, and s01 with it in 2005
    expect_identical(is.na(result$se_att_rgt), result$region == "s03" | substr(as.character(result$t), 1, 4) == "2005")
  }
})

test_that("dates outside the range used, regions not in the data and regions treated late", {
  set.seed(1)
  yearly <- expand.grid(i = 1:3, year = c(1990, 2000:2006), region = c("A", "B", "C", "D"), stringsAsFactors = FALSE)
  yearly$y <- rnorm(nrow(yearly))
  recent <- yearly[yearly$year >= 2000, ]
  run <- function(data, regions, times, ...) {
    quiet(didint("y", "region", "year", data, treated_regions = regions, treatment_times = times, nperm = 9, seed = 1, ...))
  }
  reference <- run(recent, c("A", "B"), c(2002, 2004))

  # A date before start_date does not change the automatic period length
  expect_identical(as.data.frame(run(yearly, c("A", "B"), c(2002, 2004), start_date = 2000)), as.data.frame(reference))
  plotted <- quiet(didint_plot("y", "region", "year", yearly, treated_regions = c("A", "B"), treatment_times = c(2002, 2004),
                               start_date = 2000))
  expect_identical(plotted$specs$period_labels, as.character(2000:2006))

  # Regions treated after the last date are controls, whatever notyet and end_date
  for (notyet in c(FALSE, TRUE)) {
    only_a_b <- run(recent, c("A", "B"), c(2002, 2004), notyet = notyet)$agg$att
    expect_identical(run(recent, c("A", "B", "C", "D"), c(2002, 2004, 2010, 2011), notyet = notyet)$agg$att, only_a_b)
    expect_identical(run(recent, c("A", "B", "C"), c(2002, 2004, 2008), notyet = notyet, end_date = 2010)$agg$att, only_a_b)
  }
  expect_error(run(recent, c("A", "B", "C", "D"), c(2002, 2004, 2005, 2006)), "No control regions were found")
  # and one treated before the first date is dropped, also with an earlier start_date
  expect_equal(run(recent, c("A", "B"), c(1997, 2003), start_date = 1995)$agg$att,
               run(recent[recent$region != "A", ], "B", 2003)$agg$att)

  # A listed region that is not in the data does not move the observations of the others
  monthly <- expand.grid(month = 1:12, y = 2000:2005, region = c("A", "B", "C", "D"), stringsAsFactors = FALSE)
  monthly$year <- as.Date(sprintf("%d-%02d-01", monthly$y, monthly$month))
  monthly$y <- rnorm(nrow(monthly))
  monthly$policy <- ifelse(monthly$region == "A", "p", "q")
  times <- as.Date(c("2002-01-01", "2004-01-01", "2003-07-01"))
  expect_identical(run(monthly, c("A", "B", "ZZ"), times, freq = "year")$agg, run(monthly, c("A", "B"), times[1:2], freq = "year")$agg)
  expect_identical(run(monthly, c("A", "B", "ZZ"), times, freq = "year", agg = "policy", pvar = "policy")$agg,
                   run(monthly, c("A", "B"), times[1:2], freq = "year", agg = "policy", pvar = "policy")$agg)

  # The dates of the results are those of the data, not of the extra period or the grid
  times <- as.Date(c("2002-01-01", "2005-07-01"))
  late <- run(monthly, c("A", "B"), times, freq = "year")$specs
  expect_identical(c(late$start_date, late$end_date), c("2000", "2005"))
  late <- run(monthly, c("A", "B"), times, freq = "year", date_format = "yyyy-mm-dd")$specs
  expect_identical(c(late$start_date, late$end_date), c("2000-01-01", "2005-12-01"))
})

test_that("treated regions that enter no estimate", {
  # s05 (treated in 2007) is not observed in 2006, the period before its treatment
  panel <- PANEL[!(PANEL$region == "s05" & PANEL$year == 2006), ]
  without <- PANEL[PANEL$region != "s05", ]
  for (ccc in c("hom", "int")) {
    run <- function(...) panel_table(..., ccc = ccc, covariates = "x1")
    # left out of everything, the first stage and the randomization inference included
    expect_identical(run(panel), run(without, TREATED[1:4], TIMES[1:4]))
    # a control for the earlier cohorts: it stays, and randomization inference is not possible
    notyet <- run(panel, notyet = TRUE)
    expect_false(is.na(notyet$agg_att[1]))
    expect_true(is.na(notyet$ri_pval_agg_att[1]))
  }
  # Without never-treated regions the last cohort has no ATT(r,t) for lack of controls: it is
  # still a control for the others, and randomization inference is possible
  all_treated <- PANEL[PANEL$region %in% TREATED, ]
  expect_false(is.na(panel_table(all_treated, notyet = TRUE)$ri_pval_agg_att[1]))
  messages <- warnings_of(didint("y", "region", "year", panel, treated_regions = TREATED, treatment_times = TIMES, nperm = 5))
  expect_true(any(grepl("left out of the analysis: s05", messages)))
  plotted <- function(data, regions, times) {
    quiet(didint_plot("y", "region", "year", data, treated_regions = regions, treatment_times = times, covariates = "x1"))
  }
  expect_identical(plotted(panel, TREATED, TIMES), plotted(without, TREATED[1:4], TIMES[1:4]))
})

test_that("infinite values, fractional years, reference categories and names", {
  panel <- PANEL
  for (column in c("y", "x1", "year")) {
    infinite <- missing_value <- panel
    infinite[3, column] <- -Inf
    missing_value[3, column] <- NA
    expect_identical(panel_table(infinite, covariates = "x1"), panel_table(missing_value, covariates = "x1"))
  }
  infinite <- panel
  infinite$y[3] <- Inf
  messages <- warnings_of(didint("y", "region", "year", infinite, treated_regions = TREATED, treatment_times = TIMES, nperm = 5))
  expect_true(any(grepl("infinite values in the 'outcome' column", messages)))
  expect_identical(infinite$y[3], Inf)

  # Never-treated regions coded as infinite in gvar
  panel$g <- gvar_column(Inf)
  by_gvar <- quiet(didint("y", "region", "year", panel, gvar = "g", nperm = 5, seed = 1))
  expect_equal(by_gvar$agg$att, panel_didint()$agg$att)
  panel$g <- 0
  expect_error(didint("y", "region", "year", panel, gvar = "g"), "No treated regions were found")

  # Fractional years
  fractional <- panel
  fractional$year[1] <- fractional$year[1] + 0.75
  expect_error(panel_table(fractional), "fractional years in the 'time' column")
  expect_error(panel_table(treatment_times = TIMES + 0.5), "fractional years in the treatment times")
  expect_error(panel_table(start_date = 2001.5), "fractional years in 'start_date'")
  expect_error(panel_table(treatment_times = c(Inf, TIMES[-1])), "cannot contain missing or infinite")
  expect_error(panel_table(treatment_times = c(NA, TIMES[-1])), "cannot contain missing or infinite")

  # ref
  i <- seq_len(nrow(panel))
  panel$cat <- c("a", "b", "c")[1 + (i^2 + i %/% 5) %% 3]
  expect_error(panel_table(panel, covariates = "cat", ref = c(Cat = "b")), "not one of the 'covariates'")
  expect_error(panel_table(panel, covariates = c("cat", "x1"), ref = c(x1 = "b")), "not a categorical covariate")

  # A dummy with the name of another covariate
  panel$cat_b <- panel$other <- panel$x2
  expect_equal(panel_table(panel, covariates = c("cat_b", "cat"))$agg_att, panel_table(panel, covariates = c("other", "cat"))$agg_att)
  expect_equal(panel_table(panel, covariates = c("cat", "cat_b"))$agg_att, panel_table(panel, covariates = c("cat", "other"))$agg_att)

  expect_error(panel_table(panel[0, ]), "The data have no rows")
  panel$y <- NA_real_
  expect_error(panel_table(panel), "No observations are left")
})

test_that("date-times and seeds that R cannot use are clear errors", {
  dated <- PANEL
  dated$date <- as.Date(paste0(PANEL$year, "-01-01"))
  dated$datetime <- as.POSIXct(dated$date)
  times <- as.Date(paste0(TIMES, "-01-01"))
  run <- function(time = "date", treatment_times = times, ...) {
    quiet(didint("y", "region", time, dated, treated_regions = TREATED, treatment_times = treatment_times, nperm = 5, ...))
  }
  expect_error(run("datetime"), "'time' column. Convert them to dates with as.Date")
  expect_error(run(treatment_times = as.POSIXct(times)), "'treatment_times'. Convert them to dates with as.Date")
  expect_error(run(start_date = as.POSIXct("2001-01-01")), "'start_date'. Convert them to dates with as.Date")
  expect_error(didint_plot("y", "region", "datetime", dated, treated_regions = TREATED, treatment_times = times), "with as.Date")
  expect_error(run(seed = 1e10), "'seed' must be a positive integer, no larger than")
})

test_that("a cell that a covariate fits exactly has no edge-case standard error", {
  data <- data.frame(region = rep(c("A", "B"), each = 12), year = rep(rep(c(2000, 2001), each = 6), 2), x = rep(c(0, 1, 0, 1, 1, 0), 4),
                     y = c(0, 1, 1, 0, 1, 0, 1, 1, 0, 0, 1, 0, 1, 0, 1, 0, 0, 1, 0, 0, 1, 1, 1, 0))    # y = 1 - x in (B, 2000)
  run <- function(ccc) {
    panel_table(data, treated_regions = "A", treatment_times = 2001, covariates = "x", ccc = ccc, edgecase = TRUE)$se_agg_att[1]
  }
  exact <- data$region == "B" & data$year == 2000
  expect_true(is.na(run("int")))
  data$x[data$region == "B" & data$year == 2001] <- 0
  for (constant in c(1, 0.3, 1 / 3)) {
    data$y[exact] <- constant
    expect_true(is.na(run("region")))
  }
  # A small but genuine variance still counts
  data$y[exact] <- 1 + 1e-6 * c(1, 2, 0, 4, 1, 3)
  expect_gt(run("region"), 0)
})

plot_tables <- function(...) unclass(quiet(didint_plot("y", "region", "year", ...)))

test_that("covariates can have the names of internal columns, and a repeated name is used once", {
  panel <- PANEL
  names <- c("outcome", "demeaned_outcome", "date", "lambda", "n")
  panel[names] <- PANEL$x1
  renamed <- data.frame(region = PANEL$region, year = PANEL$year, response = PANEL$y, y = PANEL$x1)
  for (ccc in c("hom", "time", "region", "add", "int")) {
    expected <- panel_table(panel, covariates = "x1", ccc = ccc)
    for (name in names) expect_identical(panel_table(panel, covariates = name, ccc = ccc), expected)
    expect_identical(as.data.frame(quiet(didint("response", "region", "year", renamed, treated_regions = TREATED, treatment_times = TIMES,
                                                covariates = "y", ccc = ccc, nperm = 9, seed = 1234))), expected)
    twice <- panel_didint(panel, covariates = c("x1", "x1"), ccc = ccc)
    expect_identical(as.data.frame(twice), expected)
    expect_identical(twice$specs$covariates, "x1")
  }
})

test_that("a ccc option given twice is used once", {
  plotted <- function(ccc) plot_tables(PANEL, treated_regions = TREATED, treatment_times = TIMES, covariates = "x1", ccc = ccc)
  expect_identical(plotted(c("hom", "HOM", "int", "hom")), plotted(c("hom", "int")))
  expect_identical(plotted(c("all", "all")), plotted("all"))
})

test_that("months can have one or two digits", {
  panel <- PANEL
  month <- function(year) ifelse(year < 2006, paste0("2001m", year - 1993), paste0("2002m", year - 2005))
  panel$when <- month(PANEL$year)
  run <- function() quiet(didint("y", "region", "when", panel, treated_regions = TREATED, treatment_times = month(TIMES),
                                 date_format = "yyyym00", nperm = 9, seed = 1234))
  expect_length(unique(nchar(panel$when)), 2)
  expect_close(run()$agg$att, panel_didint()$agg$att)
  panel$when[1] <- "2001"
  expect_error(run(), "must look like 2001m9 or 2001m12, but found 2001 in the 'time' column")
})

test_that("month-end dates give periods that end with the month", {
  for (case in list(list("2001-06-01", 3), list("2001-02-01", 1), list("2001-04-01", 1), list("2001-02-01", 12), list("2000-11-01", 6))) {
    step <- case[[2]]
    starts <- seq(as.Date(case[[1]]), by = paste(step, "months"), length.out = 8)
    ends <- as.Date(vapply(starts, function(day) as.numeric(seq(as.Date(day, origin = "1970-01-01"), by = "month", length.out = 2)[2]) - 1, 0),
                    origin = "1970-01-01")
    run <- function(dates, ...) {
      panel <- PANEL
      panel$when <- dates[PANEL$year - 2000]
      quiet(didint("y", "region", "when", panel, treated_regions = TREATED, treatment_times = dates[TIMES - 2000], covariates = "x1",
                   agg = "rgt", nperm = 9, seed = 1, ...))
    }
    for (options in list(list(), list(freq = "month", freq_multiplier = step))) {
      by_start <- do.call(run, c(list(starts), options))
      by_end <- do.call(run, c(list(ends), options))
      expect_identical(by_end$agg, by_start$agg)
      expect_identical(by_end$sub$att, by_start$sub$att)
    }
    panel <- PANEL
    panel$when <- ends[PANEL$year - 2000]
    plotted <- quiet(didint_plot("y", "region", "when", panel, treated_regions = TREATED, treatment_times = ends[TIMES - 2000],
                                 freq = "month", freq_multiplier = step, plot_type = "conditional"))
    expect_identical(sort(unique(plotted$conditional$time)), format(ends, "%Y/%m/%d"))
  }
})

test_that("two treatment times within one period give a warning", {
  monthly <- expand.grid(i = 1:2, date = seq(as.Date("2001-01-01"), as.Date("2008-12-01"), by = "month"), region = c("a", "b", "c", "d"),
                         stringsAsFactors = FALSE)
  monthly$y <- sin(seq_len(nrow(monthly)))
  warned <- function(times, freq = "year", f = didint, ...) {
    messages <- warnings_of(f("y", "region", "date", monthly, treated_regions = c("a", "b"), treatment_times = as.Date(times), freq = freq, ...))
    grep("THE ESTIMATES MAY BE BIASED", messages, value = TRUE)
  }
  expect_match(warned(c("2004-03-01", "2004-10-01"), nperm = 5), "count as treated: b. Use a shorter period length", fixed = TRUE)
  expect_length(warned(c("2008-03-01", "2008-10-01"), nperm = 5), 1)
  expect_length(warned(c("2004-03-01", "2004-10-01"), f = didint_plot), 1)
  expect_length(warned(c("2004-03-01", "2004-10-01"), freq = "month", nperm = 5), 0)
  expect_length(warned(c("2004-03-01", "2004-03-01"), nperm = 5), 0)
  expect_length(warned(c("2004-03-01", "2005-10-01"), nperm = 5), 0)
})

test_that("treated regions not observed before, or from, their treatment time are left out", {
  without <- PANEL[PANEL$region != "s01", ]
  for (observed in list(PANEL$year >= 2004, PANEL$year < 2004)) {
    partial <- PANEL[PANEL$region != "s01" | observed, ]
    run <- function(times) didint("y", "region", "year", partial, treated_regions = TREATED, treatment_times = times, nperm = 5)
    expect_match(warnings_of(run(TIMES)), "No ATT can be computed .* left out of the analysis: s01$", all = FALSE)
    expect_match(warnings_of(run(2004)), "not observed both before and from their treatment time.* left out of the analysis: s01$", all = FALSE)
    expect_identical(panel_table(partial, covariates = "x1"),
                     panel_table(without, covariates = "x1", treated_regions = TREATED[-1], treatment_times = TIMES[-1]))
    expect_identical(panel_table(partial, covariates = "x1", treatment_times = 2004),
                     panel_table(without, covariates = "x1", treated_regions = TREATED[-1], treatment_times = 2004))
    expect_error(panel_table(partial, treated_regions = "s01", treatment_times = 2004),
                 "None of the treated regions is observed both before and from its treatment time")
    expect_identical(plot_tables(partial, treated_regions = TREATED, treatment_times = 2004),
                     plot_tables(without, treated_regions = TREATED[-1], treatment_times = 2004))
  }
})

test_that("spaces around region names are ignored", {
  spaces <- PANEL
  spaces$region <- ifelse(seq_len(nrow(PANEL)) %% 2 == 0, paste0(PANEL$region, " "), paste0(" ", PANEL$region))
  spaces$g <- gvar_column(0)
  factors <- spaces
  factors$region <- factor(spaces$region)
  for (data in list(spaces, factors)) {
    expect_identical(panel_table(data, covariates = "x1"), panel_table(covariates = "x1"))
    expect_identical(panel_table(data, NULL, NULL, gvar = "g", covariates = "x1"), panel_table(covariates = "x1"))
  }
  expect_identical(panel_table(treated_regions = paste0(TREATED, " ")), panel_table())
  # also the non-breaking space
  spaces$region <- ifelse(PANEL$year > 2004, paste0(PANEL$region, "\u00a0"), PANEL$region)
  expect_identical(panel_table(spaces, covariates = "x1"), panel_table(covariates = "x1"))
  expect_identical(panel_table(treated_regions = paste0(TREATED, "\u00a0")), panel_table())
})

test_that("blank dates, freq_multiplier without freq, and the hint about start_date", {
  # Blank text in the time column is missing
  blank <- missing <- PANEL
  blank$year <- missing$year <- as.character(PANEL$year)
  blank$year[1:3] <- c("", "  ", "")
  missing$year[1:3] <- NA
  call <- function(data) panel_table(data, treatment_times = as.character(TIMES), date_format = "yyyy")
  expect_identical(call(blank), call(missing))
  expect_true("Found blank text in the 'time' column. Treating it as missing." %in%
                warnings_of(didint("y", "region", "year", blank, treated_regions = TREATED, treatment_times = as.character(TIMES),
                                   date_format = "yyyy", nperm = 5)))

  # freq_multiplier has no effect without freq
  expect_true("'freq_multiplier' is only used together with 'freq'. It is ignored." %in%
                warnings_of(didint("y", "region", "year", PANEL, treated_regions = TREATED, treatment_times = TIMES, nperm = 5,
                                   freq_multiplier = 2)))
  expect_identical(panel_table(freq_multiplier = 2), panel_table())

  # Dates on 1 July with periods from 1 January on: the period before a treatment in May is empty
  july <- PANEL
  july$date <- as.Date(paste0(PANEL$year, "-07-01"))
  dated <- function(times, start_date = NULL) {
    didint("y", "region", "date", july, treated_regions = c("s01", "s03"), treatment_times = as.Date(times), start_date = start_date,
           nperm = 5, seed = 1)
  }
  may <- c("2004-05-01", "2006-05-01")
  hint <- "because of 'start_date': the periods start on 2001-01-01, but the first date in the data used is 2001-07-01"
  expect_error(quiet(dated(may, 2001)), hint, fixed = TRUE)
  expect_match(warnings_of(dated(c("2004-05-01", "2006-01-01"), 2001)), hint, fixed = TRUE, all = FALSE)
  expect_identical(as.data.frame(quiet(dated(may, as.Date("2000-07-01")))), as.data.frame(quiet(dated(may))))
  # also when the treatment is on the date of the data
  expect_match(warnings_of(dated(c("2004-07-01", "2005-07-01"), 2001)), hint, fixed = TRUE, all = FALSE)

  # The messages write dates as the user does
  july$text <- format(july$date, "%m/%d/%Y")
  expect_error(quiet(didint("y", "region", "text", july, treated_regions = c("s01", "s03"), treatment_times = c("05/01/2004", "05/01/2006"),
                            date_format = "mm/dd/yyyy", start_date = "01/01/2001", nperm = 5)),
               "the periods start on 01/01/2001, but the first date in the data used is 07/01/2001", fixed = TRUE)
  late <- function(time, times) {
    warnings_of(didint("y", "region", time, july, treated_regions = c("s01", "s03", "s04"), treatment_times = times, nperm = 5))
  }
  expect_match(late("year", c(2004, 2006, 2010)), "last date of the data used (2008)", fixed = TRUE, all = FALSE)
  expect_match(late("date", as.Date(c("2004-01-01", "2006-01-01", "2010-01-01"))), "last date of the data used (2008-07-01)", fixed = TRUE, all = FALSE)
})

test_that("matrix columns, and 64-bit integers without the bit64 package, are errors", {
  data <- PANEL
  data$x1 <- cbind(PANEL$x1, PANEL$x1^2)
  expect_error(panel_table(data, covariates = c("x1", "x2")), "'x1' is a matrix with several columns")
  data$x1 <- scale(PANEL$x1)
  expect_close(panel_table(data, covariates = "x1", agg = "rgt")$att_rgt, panel_table(covariates = "x1", agg = "rgt")$att_rgt)
  skip_if(isNamespaceLoaded("bit64"))
  data$x1 <- structure(PANEL$x1, class = "integer64")
  expect_error(panel_table(data, covariates = "x1"), "64-bit integers")
})

test_that("a blank region name is missing", {
  rows <- which(PANEL$region == "s01")[1:7]
  blank <- missing <- PANEL
  blank$region[rows] <- c("", " ", "", "", "", "", "")
  missing$region[rows] <- NA
  expect_true("Found blank text in the 'region' column. Treating it as missing." %in%
                warnings_of(didint("y", "region", "year", blank, treated_regions = TREATED, treatment_times = TIMES, nperm = 5)))
  expect_identical(panel_table(blank), panel_table(missing))
  blank$g <- TIMES[match(PANEL$region, TREATED)]
  expect_identical(as.data.frame(quiet(didint("y", "region", "year", blank, gvar = "g", nperm = 9, seed = 1234))), panel_table(missing))
})

test_that("plot data without rows, whole numbers among fractions, and unusual arguments", {
  # Quarterly data with monthly periods: no region is observed in two consecutive periods
  quarterly <- PANEL
  quarterly$when <- seq(as.Date("2010-01-01"), by = "3 months", length.out = 8)[PANEL$year - 2000]
  plotted <- quiet(didint_plot("y", "region", "when", quarterly, treated_regions = TREATED, freq = "month",
                               treatment_times = quarterly$when[match(TIMES, PANEL$year)]))
  expect_identical(nrow(plotted$integrated), 0L)
  expect_gt(nrow(plotted$conditional), 0)
  for (format in DATE_FORMATS) expect_identical(parse_date_to_string_didint(as.Date(character(0)), format), character(0))

  panel <- PANEL
  panel$w <- c(-2, 0.5, 3)[1 + seq_len(nrow(PANEL))^2 %% 3 + (seq_len(nrow(PANEL)) %% 5 == 0)]
  names_of <- function(ref) process_covariates("w", panel, ref, "w")$covariates_to_include
  expect_identical(names_of(NULL), c("w_0.5", "w_3"))
  expect_identical(names_of(list(w = 3)), c("w_-2", "w_0.5"))
  expect_identical(names_of(list(w = "-2")), c("w_0.5", "w_3"))

  panel$f <- factor(ifelse(seq_len(nrow(PANEL)) %% 50 == 0, NA, ifelse(PANEL$x2 == 1, "a", "b")))
  with_level <- panel
  with_level$f <- addNA(panel$f)
  expect_identical(panel_table(with_level, covariates = "f"), panel_table(panel, covariates = "f"))
  expect_error(panel_table(panel, covariates = "f", ref = list(f = c("a", "b"))), "one reference category for each covariate, but does not for 'f'")
  expect_error(panel_table(panel, covariates = "f", ref = list(f = NULL)), "one reference category for each covariate")
  expect_error(panel_table(treatment_times = as.list(TIMES)), "must be vectors, not lists")
  panel$l <- as.list(PANEL$x1)
  expect_error(panel_table(panel, covariates = "l"), "The column 'l' is a list")
  expect_error(panel_table(treated_regions = c("s01", NA), treatment_times = 2004), "'treated_regions' cannot contain missing")
  p <- quiet(didint_plot("y", "region", "year", PANEL, treated_regions = TREATED, treatment_times = TIMES))
  expect_error(plot_layout(p, facet = c("ccc", "region")), "'facet' must be")
})
