# Tests of what each kind of plot shows (the layouts of plot_layout()) and of plot(), which draws
# them. The periods 2001 to 2008 of the panel are numbered 0 to 7.

plot_object <- function(treated_regions = TREATED, treatment_times = TIMES, ...) {
  quiet(didint_plot("y", "region", "year", PANEL, treated_regions = treated_regions, treatment_times = treatment_times,
                    covariates = COVARIATES, ...))
}
FULL <- plot_object()
TREATMENT_PERIODS <- TIMES - 2001
REGION_TITLES <- paste0(TREATED, " (treated ", TIMES, ")")
ALL_TICKS <- list(periods = 0:7, labels = as.character(2001:2008))

# The points of one panel of a layout, optionally of one line or of one kind of line
panel_series <- function(layout, panel, group = NULL, role = NULL) {
  keep <- layout$series$panel == panel
  if (!is.null(group)) keep <- keep & layout$series$group == group
  if (!is.null(role)) keep <- keep & layout$series$role == role
  layout$series[keep, ]
}
value_at <- function(series, period) series$y[series$x == period]
# The lambdas and numbers of observations of a ccc option, as matrices of regions by periods
levels_of <- function(plot, ccc) {
  rows <- plot$conditional[plot$conditional$ccc == ccc, ]
  list(lambda = region_by_period(rows, "lambda"), n = region_by_period(rows, "n"))
}
expect_ticks <- function(layout, periods = 0:7) {
  expect_equal(layout$xticks, list(periods = periods, labels = as.character(2001 + periods)))
}
# In a layout of changes since the pre-treatment period, the treated region's change minus the
# average change of its controls is ATT(r,t) of didint() in every treated period, and both are
# zero in the pre-treatment period
expect_gaps_are_atts <- function(layout, rgt) {
  for (panel in seq_along(TREATED)) {
    own <- panel_series(layout, panel, role = "treated")
    average <- panel_series(layout, panel, role = "control_mean")
    expect_equal(own$x, 0:7)
    expect_equal(average$x, 0:7)
    expect_identical(unique(own$group), TREATED[panel])
    base <- TREATMENT_PERIODS[panel] - 1
    expect_identical(c(value_at(own, base), value_at(average, base)), c(0, 0))
    estimates <- rgt[rgt$region == TREATED[panel], ]
    expect_equal(nrow(estimates), 8 - TREATMENT_PERIODS[panel])
    in_estimates <- match(year_of(estimates$t) - 2001, own$x)
    expect_close((own$y - average$y)[in_estimates], estimates$att_rgt, 1e-8)
  }
}
rgt_table <- function(...) panel_table(covariates = COVARIATES, agg = "rgt", ...)

test_that("event study layout", {
  # One panel per ccc option with the estimates of the data; an interval needs 3 treated regions
  layout <- plot_layout(FULL, plot_type = "event")
  options <- c("none", "hom", "time", "region", "add", "int")
  expect_identical(layout[c("plot_type", "title", "subtitle")], list(plot_type = "event", title = "Event study", subtitle = ""))
  expect_null(layout$xticks)
  expect_identical(layout$panels, unname(PLOT_CCC_LABELS[options]))
  expect_equal(layout$vlines, data.frame(panel = 1:6, x = 0))
  for (panel in seq_along(options)) {
    rows <- FULL$event[FULL$event$ccc == options[panel], ]
    series <- panel_series(layout, panel)
    expect_true(all(series$role == "estimate"))
    expect_equal(series$x, rows$time_since_treatment)
    expect_identical(series$y, rows$y)
    expect_identical(series$lower, ifelse(rows$ngroup < 3, NA, rows$ci_lower))
    expect_identical(series$upper, ifelse(rows$ngroup < 3, NA, rows$ci_upper))
  }
  expect_true(anyNA(layout$series$lower) && !all(is.na(layout$series$lower)))
  expect_named(layout$legend_extras, c("band", "no_interval"))
  expect_identical(layout$legend_extras[["band"]], "95% confidence interval")
  expect_identical(plot_layout(plot_object(plot_type = "event", ci = 0.9))$legend_extras[["band"]], "90% confidence interval")
  with_two <- plot_layout(FULL, plot_type = "event", groupmin = 2)
  expect_identical(with_two$series$lower, FULL$event$ci_lower[order(match(FULL$event$ccc, options))])

  # The outcome is labelled as adjusted for covariates unless only ccc = "none" is shown
  expect_identical(layout$ylabel, "y (covariate-adjusted)")
  expect_identical(plot_layout(FULL, plot_type = "event", ccc = "none")$ylabel, "y")

  # Selected treated regions: the means are those of these regions. Under "none" and "int" the
  # lambdas of a region do not depend on the other regions, so the result is that of
  # didint_plot() for these regions alone.
  alone <- plot_object(c("s01", "s03"), c(2004, 2006), plot_type = "event", ccc = c("none", "int"))
  selected <- plot_layout(FULL, plot_type = "event", treated_regions = c("s03", "s01"), ccc = c("int", "none"), groupmin = 2)
  expect_identical(selected$panels, unname(PLOT_CCC_LABELS[c("none", "int")]))
  for (panel in 1:2) {
    rows <- alone$event[alone$event$ccc == c("none", "int")[panel], ]
    series <- panel_series(selected, panel)
    expect_equal(series$x, rows$time_since_treatment)
    expect_close(series$y, rows$y)
    expect_close(series$lower, rows$ci_lower)
    expect_close(series$upper, rows$ci_upper)
  }
  # weights = FALSE: the treated regions count equally, whatever was chosen in didint_plot()
  expect_equal(plot_layout(FULL, plot_type = "event", weights = FALSE, ccc = "none")$series$y,
               plot_object(plot_type = "event", weights = FALSE, ccc = "none")$event$y)

  # A single treated region (no intervals) and a window of periods; the legend only explains what
  # is in the window
  one <- plot_layout(FULL, plot_type = "event", treated_regions = "s05", window = c(-2, 1))
  expect_equal(sort(unique(one$series$x)), -2:1)
  expect_true(all(is.na(one$series$lower)))
  expect_named(plot_layout(FULL, plot_type = "event", window = c(-1, 1))$legend_extras, "band")
  few <- plot_layout(FULL, plot_type = "event", groupmin = 5)$series
  bare <- Find(function(t) all(is.na(few$lower[few$x == t])), sort(unique(few$x)))
  expect_named(plot_layout(FULL, plot_type = "event", groupmin = 5, window = c(bare, bare))$legend_extras, "no_interval")
})

test_that("what cannot be drawn", {
  conditional <- plot_object(plot_type = "conditional")
  hom <- plot_object(ccc = "hom")
  event <- function(...) plot_layout(FULL, plot_type = "event", ...)
  expect_error(plot_layout(FULL, plot_type = "trends"), "'plot_type' must be")
  expect_error(plot_layout(conditional, plot_type = "event"), "plot_type = \"event\" were not prepared")
  expect_error(plot_layout(plot_object(ccc = "int"), plot_type = "conditional"), "plot_type = \"conditional\" were not prepared")
  expect_error(plot_layout(hom, plot_type = "integrated"), "plot_type = \"integrated\" were not prepared")
  expect_error(plot_layout(hom, plot_type = "integrated2"), "plot_type = \"integrated2\" were not prepared")
  expect_error(event(treated_regions = "s09"), "Not among the treated regions")
  expect_error(plot_layout(hom, plot_type = "event", ccc = "time"), "No data to plot for ccc = \"time\"")
  expect_error(event(window = c(3, 1)), "'window' must be")
  expect_error(event(window = c(50, 60)), "No data within 'window'")
  expect_error(plot_layout(FULL, facet = "cohort"), "'facet' must be")
  expect_error(plot_layout(FULL, controls = "mean"), "'controls' must be")
  for (plot_type in c("integrated", "integrated2")) {
    expect_error(plot_layout(FULL, plot_type = plot_type, ccc = "hom"), "cannot select another option")
    expect_error(plot_layout(FULL, plot_type = plot_type, ccc = c("int", "hom")), "cannot select another option")
    for (ccc in c("int", "all", "ALL")) {
      expect_identical(plot_layout(FULL, plot_type = plot_type, ccc = ccc), plot_layout(FULL, plot_type = plot_type))
    }
  }
})

test_that("conditional parallel trends layout, one panel per ccc option", {
  options <- c("none", "hom", "time", "region", "add")
  layout <- plot_layout(FULL)
  expect_identical(layout[c("plot_type", "title", "subtitle", "ylabel", "legend_title")],
                   list(plot_type = "conditional", title = "Conditional parallel trends: y means (covariate-adjusted) by period",
                        subtitle = "", ylabel = "y (covariate-adjusted)", legend_title = "Treated region"))
  expect_identical(layout$panels, unname(PLOT_CCC_LABELS[options]))
  expect_ticks(layout)
  unadjusted <- plot_layout(FULL, ccc = "none")
  expect_identical(c(unadjusted$title, unadjusted$ylabel), c("Conditional parallel trends: y means by period", "y"))

  # A line for every region: the treated regions each in their colour, the others as controls
  expect_equal(nrow(unique(layout$series[c("panel", "group", "label", "role", "color")])), 5 * 12)
  for (panel in seq_along(options)) {
    lambda <- levels_of(FULL, options[panel])$lambda
    for (region in rownames(lambda)) {
      series <- panel_series(layout, panel, group = region)
      treated <- region %in% TREATED
      expect_identical(unique(series$role), if (treated) "treated" else "control")
      expect_identical(unique(series$label), if (treated) region else "Control regions")
      expect_equal(unique(series$color), match(region, TREATED, nomatch = 0))
      expect_equal(series$x, 0:7)
      expect_identical(series$y, unname(lambda[region, ]))
    }
    expect_equal(layout$vlines$x[layout$vlines$panel == panel], c(3, 5, 6))
  }

  # Selected treated regions keep their colours; the other treated regions are left out
  selected <- plot_layout(FULL, treated_regions = "s03", ccc = "hom")
  expect_setequal(selected$series$group, c("s03", CONTROLS))
  expect_equal(unique(panel_series(selected, 1, group = "s03")$color), 3)
  expect_equal(selected$vlines$x, 5)
  expect_identical(plot_layout(FULL, ccc = "all")$panels, layout$panels)
  expect_ticks(plot_layout(FULL, window = c(2, 5)), 2:5)
  expect_length(plot_layout(FULL, treated_regions = "s05", window = c(0, 3))$legend_extras, 0)

  # Without the treated regions every region is drawn alike, and all treatment periods are marked
  unknown <- plot_object(NULL, ccc = c("hom", "none"), plot_type = "conditional")
  alike <- plot_layout(unknown)
  expect_identical(unique(alike$series$role), "region")
  expect_length(unique(alike$series$group), 12)
  expect_equal(alike$vlines$x, c(3, 5, 6, 3, 5, 6))
  expect_error(plot_layout(unknown, treated_regions = "s01"), "were not given to didint_plot")
  expect_error(plot_layout(unknown, facet = "region", ccc = "hom"), "needs the treated regions")
  expect_error(plot_layout(unknown, plot_type = "conditional2"), "plot_type = \"conditional2\" were not prepared")

  # A region treated throughout is neither a treated region nor a control region
  early <- plot_object(c(TREATED, "s06"), c(TIMES, 2001), ccc = "none")
  expect_false("s06" %in% plot_layout(early)$series$group)
  expect_false("s06" %in% plot_layout(early, facet = "region", controls = "separate")$series$group)
})

test_that("many treated regions: colours, selection by number and the order of the panels", {
  many <- quiet(didint_plot("coll", "state", "year", SURVEY, treated_regions = SURVEY_TREATED, treatment_times = SURVEY_TIMES, ccc = "none",
                            plot_type = c("conditional", "conditional2")))
  coloured <- function(layout) unique(layout$series[layout$series$role == "treated", c("group", "label", "color")])
  regions <- as.character(sort(SURVEY_TREATED))
  expect_equal(coloured(plot_layout(many)), data.frame(group = regions, label = regions, color = 1:10), ignore_attr = TRUE)
  expect_equal(coloured(plot_layout(many, treated_regions = c(71, 58)))[c("group", "color")], data.frame(group = c("58", "71"), color = c(3, 7)),
               ignore_attr = TRUE)
  # Panels of treated regions run from the earliest treated region to the latest
  expect_identical(plot_layout(many, facet = "region")$panels,
                   c("71 (treated 1991)", "58 (treated 1993)", "64 (treated 1996)", "59 (treated 1997)", "85 (treated 1997)",
                     "57 (treated 1998)", "72 (treated 1998)", "61 (treated 1999)", "34 (treated 2000)", "88 (treated 2000)"))
  expect_identical(plot_layout(many, plot_type = "conditional2", treated_regions = c(34, 71, 64))$panels,
                   c("71 (treated 1991)", "64 (treated 1996)", "34 (treated 2000)"))
})

test_that("conditional parallel trends layout, one panel per treated region", {
  x <- plot_object(ccc = c("hom", "int"))
  hom <- levels_of(x, "hom")
  lambda <- hom$lambda
  n <- hom$n

  # The treated region next to the average control region. The average starts at the controls'
  # weighted mean and then adds the weighted mean of their changes, with weights n_t + n_{t-1}
  layout <- plot_layout(x, plot_type = "conditional", facet = "region")
  expect_identical(layout$panels, REGION_TITLES)
  expect_identical(c(layout$title, layout$subtitle),
                   c("Conditional parallel trends: y means (covariate-adjusted) by period", "ccc = \"hom\""))
  expect_equal(layout$vlines, data.frame(panel = 1:5, x = TREATMENT_PERIODS))
  weights <- n[CONTROLS, -1] + n[CONTROLS, -8]
  changes <- colSums(weights * (lambda[CONTROLS, -1] - lambda[CONTROLS, -8])) / colSums(weights)
  for (panel in 1:5) {
    own <- panel_series(layout, panel, role = "treated")
    expect_identical(unique(own$group), TREATED[panel])
    expect_identical(own$y, unname(lambda[TREATED[panel], ]))
    average <- panel_series(layout, panel, role = "control_mean")
    expect_identical(unique(average$label), "Control regions (mean, weighted by observations)")
    expect_equal(average$x, 0:7)
    expect_equal(average$y[1], weighted.mean(lambda[CONTROLS, 1], n[CONTROLS, 1]))
    expect_equal(diff(average$y), unname(changes))
  }

  # With equal weights and the same controls in every period, it is the mean of the controls'
  # lambdas
  equal <- plot_layout(x, plot_type = "conditional", facet = "region", weights = FALSE, treated_regions = "s04")
  expect_identical(equal$panels, "s04 (treated 2006)")
  average <- panel_series(equal, 1, role = "control_mean")
  expect_identical(unique(average$label), "Control regions (mean)")
  expect_equal(average$y, unname(colMeans(lambda[CONTROLS, ])))

  # One line per control region instead
  separate <- plot_layout(x, plot_type = "conditional", facet = "region", controls = "separate")
  for (panel in 1:5) {
    controls <- panel_series(separate, panel, role = "control")
    expect_setequal(controls$group, CONTROLS)
    expect_identical(controls$y, lambda[cbind(controls$group, controls$x)])
    expect_equal(nrow(panel_series(separate, panel, role = "treated")), 8)
  }

  # notyet = TRUE: a region of a later cohort is a control up to the period before its treatment,
  # as in didint(). For s01 (treated in period 3): s03 and s04 until period 4, s05 until period 5,
  # and never s02 (the same cohort).
  with_notyet <- plot_object(ccc = "hom", notyet = TRUE)
  separate <- plot_layout(with_notyet, facet = "region", controls = "separate", treated_regions = "s01")
  shown <- function(region) panel_series(separate, 1, group = region, role = "control")$x
  expect_equal(shown("s03"), 0:4)
  expect_equal(shown("s05"), 0:5)
  expect_equal(shown("s07"), 0:7)
  expect_length(shown("s02"), 0)
  controls_at <- function(period) c(CONTROLS, TREATED[TREATMENT_PERIODS > max(period, 3)])
  average <- panel_series(plot_layout(with_notyet, facet = "region", weights = FALSE, treated_regions = "s01"), 1, role = "control_mean")
  expect_equal(average$y[1], mean(lambda[controls_at(0), 1]))
  expect_equal(diff(average$y), vapply(1:7, function(period) {
    controls <- controls_at(period)
    mean(lambda[controls, period + 1] - lambda[controls, period])
  }, 0))

  # The average only depends on the controls' changes: shifting the lambdas of each region by a
  # constant moves the whole line by a constant, also when the set of controls changes
  shifted <- lambda + 10 * seq_len(nrow(lambda))
  for (weights in c(TRUE, FALSE)) {
    average <- average_of_controls(lambda, n, controls_at, 0:7, weights)
    expect_equal(average$periods, 0:7)
    expect_equal(diff(average_of_controls(shifted, n, controls_at, 0:7, weights)$values), diff(average$values))
  }
  # Where no control has a change, the line starts again from the controls' mean; periods without
  # any control have no value
  gaps <- rbind(a = c("0" = 1, "1" = 2, "2" = NA, "3" = 7, "4" = 8), b = c(3, 3, NA, 9, NA))
  average <- average_of_controls(gaps, 1 + 0 * gaps, function(period) c("a", "b"), 0:4, TRUE)
  expect_equal(average, list(periods = c(0, 1, 3, 4), values = c(2, 2.5, 8, 9)))
})

test_that("several ccc options: a row of panels per treated region, a column per option", {
  # Each panel is as in the plot of its option alone
  options <- c("none", "hom", "time", "region", "add")
  for (arguments in list(list(plot_type = "conditional", facet = "region"),
                         list(plot_type = "conditional", facet = "region", controls = "separate"), list(plot_type = "conditional2"))) {
    layout_of <- function(...) do.call(plot_layout, c(list(FULL), arguments, list(...)))
    grid <- layout_of()
    expect_equal(grid$ncols, length(options))
    expect_identical(grid$subtitle, "")
    expect_identical(grid$panels, paste0(rep(REGION_TITLES, each = 5), ", ccc = \"", options, "\""))
    for (i in seq_along(options)) {
      alone <- layout_of(ccc = options[i])
      expect_null(alone$ncols)
      expect_identical(alone$subtitle, paste0("ccc = \"", options[i], "\""))
      in_grid <- grid$series[(grid$series$panel - 1) %% 5 + 1 == i, ]
      expect_equal(in_grid[-1], alone$series[-1], ignore_attr = TRUE)
      expect_equal((in_grid$panel - i) / 5 + 1, alone$series$panel)
    }
    two <- layout_of(ccc = c("region", "hom"), treated_regions = "s05")
    expect_identical(two$panels, c("s05 (treated 2007), ccc = \"hom\"", "s05 (treated 2007), ccc = \"region\""))
    expect_equal(two$ncols, 2)
    expect_equal(two$vlines, data.frame(panel = 1:2, x = 6))
  }
})

test_that("layouts of changes since the pre-treatment period: the gaps are the ATT(r,t)'s", {
  # With the controls weighted by their numbers of observations under weighting = "both" and equally
  # under "none", with and without the not-yet-treated regions as controls
  for (notyet in c(FALSE, TRUE)) {
    x <- plot_object(notyet = notyet, ccc = c("hom", "add", "int"), plot_type = c("conditional2", "integrated2"))
    for (weights in c(TRUE, FALSE)) for (ccc in c("hom", "add", "int")) {
      layout <- if (ccc == "int") {
        plot_layout(x, plot_type = "integrated2", weights = weights)
      } else {
        plot_layout(x, plot_type = "conditional2", ccc = ccc, weights = weights)
      }
      expect_identical(layout$panels, REGION_TITLES)
      expect_equal(layout$vlines$x, TREATMENT_PERIODS)
      expect_ticks(layout)
      expect_gaps_are_atts(layout, rgt_table(ccc = ccc, weighting = if (weights) "both" else "none", notyet = notyet))
    }
  }

  # Titles and labels
  conditional2 <- plot_layout(FULL, plot_type = "conditional2", ccc = "region")
  expect_identical(conditional2[c("title", "subtitle", "ylabel")],
                   list(title = "Conditional parallel trends: changes since the pre-treatment period", subtitle = "ccc = \"region\"",
                        ylabel = "Change in y (covariate-adjusted)"))
  expect_identical(plot_layout(FULL, plot_type = "conditional2", ccc = "none")$ylabel, "Change in y")
  integrated2 <- plot_layout(FULL, plot_type = "integrated2")
  expect_identical(integrated2[c("title", "subtitle", "ylabel")],
                   list(title = "Integrated parallel trends: changes since the pre-treatment period", subtitle = "",
                        ylabel = "Change in predicted y"))
  # a title of one's own replaces both lines
  custom <- plot_layout(FULL, plot_type = "conditional2", ccc = "region", title = "My title")
  expect_identical(c(custom$title, custom$subtitle), c("My title", ""))
  expect_identical(plot_layout(FULL, plot_type = "integrated2", title = "")$title, "")

  # One line per control region, each through zero in the pre-treatment period
  tables <- list(conditional2 = FULL$conditional2[FULL$conditional2$ccc == "hom" & FULL$conditional2$treated_region == "s05", ],
                 integrated2 = FULL$integrated2[FULL$integrated2$treated_region_covars == "s05", ])
  for (plot_type in names(tables)) {
    layout <- plot_layout(FULL, plot_type = plot_type, controls = "separate", treated_regions = "s05",
                          ccc = if (plot_type == "conditional2") "hom")
    expect_identical(layout$panels, "s05 (treated 2007)")
    expect_setequal(layout$series$group, c("s05", CONTROLS))
    at_base <- layout$series$x == 5
    expect_identical(layout$series$y[at_base], rep(0, 1 + length(CONTROLS)))
    rows <- tables[[plot_type]]
    others <- layout$series[!at_base, ]
    expect_identical(others$y, rows$delta[match(paste(others$group, others$x), paste(rows$region, rows$period))])
    expect_identical(layout$series$role == "treated", layout$series$group == "s05")
  }
})

test_that("integrated parallel trends layout, changes since the previous period", {
  # In its first treated period, a treated region's change minus the average of its controls'
  # changes is its ATT(r,g) under ccc = "int"
  for (weights in c(TRUE, FALSE)) {
    layout <- plot_layout(FULL, plot_type = "integrated", weights = weights)
    expect_identical(layout[c("title", "ylabel", "panels")],
                     list(title = "Integrated parallel trends: changes since the previous period", ylabel = "Change in predicted y",
                          panels = REGION_TITLES))
    expect_equal(layout$vlines$x, TREATMENT_PERIODS)
    expect_ticks(layout, 1:7)
    rgt <- rgt_table(ccc = "int", weighting = if (weights) "both" else "none")
    for (panel in 1:5) {
      own <- panel_series(layout, panel, role = "treated")
      average <- panel_series(layout, panel, role = "control_mean")
      expect_equal(list(own$x, average$x), list(1:7, 1:7))
      g <- TREATMENT_PERIODS[panel]
      expect_close(value_at(own, g) - value_at(average, g), rgt$att_rgt[rgt$region == TREATED[panel] & rgt$t == rgt$gvar], 1e-8)
    }
  }
  # One line per control region instead, with the deltas of the data
  separate <- plot_layout(FULL, plot_type = "integrated", controls = "separate", treated_regions = c("s05", "s02"))
  expect_identical(separate$panels, c("s02 (treated 2004)", "s05 (treated 2007)"))
  for (panel in 1:2) {
    rows <- FULL$integrated[FULL$integrated$treated_region_covars == c("s02", "s05")[panel], ]
    series <- panel_series(separate, panel)
    expect_equal(nrow(series), nrow(rows))
    expect_identical(series$y, rows$delta[match(paste(series$group, series$x), paste(rows$region, rows$period))])
  }
  # notyet = TRUE adds the not-yet-treated regions of later cohorts to the controls of the average
  with_notyet <- plot_object(ccc = "int", notyet = TRUE, plot_type = "integrated")
  layout <- plot_layout(with_notyet, weights = FALSE, treated_regions = "s01")
  expect_identical(layout$plot_type, "integrated")
  others <- with_notyet$integrated[with_notyet$integrated$treated_region_covars == "s01" & with_notyet$integrated$region != "s01", ]
  expect_equal(panel_series(layout, 1, role = "control_mean")$y, as.vector(tapply(others$delta, others$period, mean)))
  expect_equal(as.vector(table(others$period))[c(1, 7)], length(CONTROLS) + c(3, 0))
})

test_that("plot() draws every kind of plot with ggplot2", {
  skip_if_not_installed("ggplot2")
  x <- plot_object(notyet = TRUE)
  cases <- list(
    list(list(), 5),
    list(list(plot_type = "event"), 6),
    list(list(plot_type = "event", ccc = c("none", "int"), treated_regions = c("s01", "s03", "s05"), window = c(-3, 2), groupmin = 2), 2),
    # a confidence interval in a single period (drawn as a bar)
    list(list(plot_type = "event", ccc = "hom", window = c(1, 4), groupmin = 5), 1),
    list(list(plot_type = "conditional", treated_regions = "s03", ccc = "hom"), 1),
    list(list(facet = "region", ccc = "add"), 5),
    list(list(facet = "region", ccc = c("hom", "add"), treated_regions = c("s01", "s04", "s05")), 6),
    list(list(facet = "region", ccc = "region", controls = "separate", weights = FALSE), 5),
    list(list(plot_type = "conditional2", ccc = "hom"), 5),
    list(list(plot_type = "conditional2", ccc = "time", controls = "separate", treated_regions = "s04"), 1),
    list(list(plot_type = "conditional2", treated_regions = c("s01", "s04")), 10),
    list(list(plot_type = "integrated"), 5),
    list(list(plot_type = "integrated", controls = "separate", treated_regions = c("s01", "s05")), 2),
    list(list(plot_type = "integrated2"), 5),
    list(list(plot_type = "integrated2", controls = "separate", weights = FALSE, treated_regions = c("s03", "s02")), 2))
  cases <- fewer_on_cran(cases, cases[c(1, 3, 10, 13, 15)])
  file <- tempfile(fileext = ".pdf")
  grDevices::pdf(file, width = 9, height = 7)
  device <- grDevices::dev.cur()
  on.exit({
    grDevices::dev.off(device)
    unlink(file)
  })
  for (case in cases) {
    drawn <- do.call(plot, c(list(x), case[[1]]))
    expect_s3_class(drawn, "ggplot")
    expect_equal(nrow(ggplot2::ggplot_build(drawn)$layout$layout), case[[2]])
    expect_error(print(drawn), NA)
  }

  # The title is drawn with the ccc option on a line under it; a title of one's own, or none,
  # replaces both
  labels_of <- function(...) plot(x, plot_type = "conditional2", ccc = "hom", ...)$labels[c("title", "subtitle")]
  expect_identical(labels_of(), list(title = "Conditional parallel trends: changes since the pre-treatment period",
                                     subtitle = "ccc = \"hom\""))
  expect_identical(labels_of(title = "Mine")$title, "Mine")
  expect_null(labels_of(title = "Mine")$subtitle)
  expect_null(labels_of(title = "")$title)

  # Appearance: number of columns, size and theme
  drawn <- plot(x, plot_type = "integrated", ncols = 1, size = c(5, 11), theme = ggplot2::theme_minimal())
  expect_equal(max(ggplot2::ggplot_build(drawn)$layout$layout$COL), 1)
  expect_error(plot(x, ncols = 0), "'ncols' must be")
  expect_error(plot(plot_object(plot_type = "conditional"), plot_type = "event"), "were not prepared")
})

test_that("every coloured line can be told from the others", {
  # also when there are more of them than colours
  expect_false(anyDuplicated(paste(series_color(1:48), series_linetype(1:48))) > 0)
  expect_length(unique(series_color(1:16)), 16)
  expect_true(all(series_linetype(1:16) == "solid"))
})

test_that("the horizontal axis has a tick at every period and labels that are drawn", {
  skip_if_not_installed("ggplot2")
  layout <- plot_layout(FULL, plot_type = "event")
  periods <- seq(min(layout$series$x), max(layout$series$x))
  labelled <- tick_positions(layout, 150)
  axis <- axis_ticks(layout, 150)
  expect_equal(axis$breaks, periods)
  expect_equal(periods[axis$labels != ""], labelled$positions)
  expect_identical(axis$labels[axis$labels != ""], labelled$labels)
  # In a panel that is too narrow only the labelled periods have a tick
  narrow <- axis_ticks(layout, 30)
  expect_equal(narrow$breaks, tick_positions(layout, 30)$positions)

  # The labels are in the drawing, also when the first period has none
  grDevices::pdf(NULL)
  device <- grDevices::dev.cur()
  on.exit(grDevices::dev.off(device))
  grob <- ggplot2::ggplotGrob(plot(FULL, plot_type = "event", ccc = "hom"))
  drawn <- grid::grid.force(grob)
  text_of <- function(x) c(if (inherits(x, "text")) as.character(x$label), unlist(lapply(c(x$grobs, x$children), text_of)))
  expect_true("0" %in% text_of(drawn$grobs[[grep("^axis-b", drawn$layout$name)[1]]]))
})

test_that("a panel title that is too long is split before the ccc option", {
  expect_identical(wrap_panel_title("Homogeneous (ccc = \"hom\")", 200), "Homogeneous (ccc = \"hom\")")
  expect_identical(wrap_panel_title("Homogeneous (ccc = \"hom\")", 90), "Homogeneous\n(ccc = \"hom\")")
  expect_identical(wrap_panel_title("s01 (treated 2004), ccc = \"hom\"", 110), "s01 (treated 2004),\nccc = \"hom\"")
})
