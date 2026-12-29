###########################################################################################
# plots.R: the object that didint_plot() returns and the layouts of its plots             #
#                                                                                         #
#   Section 1: Display                                                                    #
#   Section 2: Plot layouts: the arguments of plot() and what each plot shows             #
#   Section 3: Event study layout                                                         #
#   Section 4: Conditional parallel trends layouts                                        #
#   Section 5: Layouts of changes: conditional2, integrated and integrated2               #
#                                                                                         #
# The layouts are plain tables of lines and reference marks. They are drawn with ggplot2  #
# (draw_plot.R).                                                                          #
###########################################################################################


###########################################################################################
# Section 1: Display                                                                      #
###########################################################################################

# The kinds of plot data of didint_plot() and of plots of plot(), each with its table in a
# didint_plot object
PLOT_TYPES <- c("event", "conditional", "conditional2", "integrated", "integrated2")

# The ccc options in the order of their panels, and the titles of the panels
PLOT_CCC_ORDER <- c("none", "hom", "time", "region", "add", "int")
PLOT_CCC_LABELS <- c(none = "No covariates (ccc = \"none\")", hom = "Homogeneous (ccc = \"hom\")",
                     time = "Time-varying (ccc = \"time\")", region = "Region-varying (ccc = \"region\")",
                     add = "Two one-way (ccc = \"add\")", int = "Two-way (ccc = \"int\")")

# The kinds of plots that the data of a didint_plot object allow
available_plot_types <- function(plot) PLOT_TYPES[vapply(PLOT_TYPES, function(type) nrow(plot[[type]]) > 0, TRUE)]

wrapped_list <- function(items, indent, width = 72) {

  # The items separated by commas, on lines of at most `width` characters, with the lines
  # after the first one indented
  lines <- character(0)
  line <- ""
  for (item in items) {
    if (nchar(line) > 0 && nchar(line) + 2 + nchar(item) > width) {
      lines <- c(lines, paste0(line, ","))
      line <- item
    } else {
      line <- if (nchar(line) == 0) item else paste0(line, ", ", item)
    }
  }
  paste(c(lines, line), collapse = paste0("\n", strrep(" ", indent)))
}

#' Display plot data
#'
#' Shows a summary of the data that [didint_plot()] prepared: the specification and the tables,
#' one for each kind of plot.
#'
#' @param x A `didint_plot` object, returned by [didint_plot()].
#' @param ... Not used.
#'
#' @returns `x`, invisibly.
#'
#' @examples
#' # Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
#' set.seed(1)
#' data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
#'                     stringsAsFactors = FALSE)
#' data$x <- rnorm(nrow(data))
#' data$y <- 0.5 * data$x + rnorm(nrow(data))
#' trends <- didint_plot("y", "region", "year", data,
#'                       treated_regions = c("a", "b", "c", "d"),
#'                       treatment_times = c(2004, 2004, 2006, 2006),
#'                       covariates = "x", ccc = c("none", "hom"))
#' print(trends)
#' @export
print.didint_plot <- function(x, ...) {

  # Summary: the specification and the tables of plot data
  specs <- x$specs
  types <- available_plot_types(x)
  line <- function(label, ...) cat(sprintf("  %-18s", label), ..., "\n", sep = "")
  cat("DID-INT plot data\n")
  line("Outcome:", specs$outcome)
  if (length(specs$covariates) > 0) {
    line("Covariates:", paste(specs$covariates, collapse = ", "))
  }
  line("ccc options:", paste(specs$ccc[order(match(specs$ccc, PLOT_CCC_ORDER))], collapse = ", "))
  if (length(specs$treated_regions) == 0) {
    line("Treated regions:", "not specified (treatment times: ", paste(specs$treatment_times, collapse = ", "), ")")
  } else {
    line("Treated regions:", wrapped_list(paste0(specs$treated_regions, " (", specs$treatment_times, ")"), 20))
    line("Controls:", if (specs$notyet) "never-treated and not-yet-treated regions" else "never-treated regions")
  }
  line("Periods:", specs$period, ", from ", specs$start_date, " to ", specs$end_date)
  cat("\nTables of plot data, each drawn with plot(x, plot_type = ...) (see ?plot.didint_plot)\n")
  for (type in types) {
    cat("  ", formatC(type, width = -max(nchar(types))), "   ", nrow(x[[type]]), " rows: ",
        paste(names(x[[type]]), collapse = ", "), "\n", sep = "")
  }
  invisible(x)
}


###########################################################################################
# Section 2: Plot layouts: the arguments of plot() and what each plot shows               #
###########################################################################################

new_plot_layout <- function(plot_type, title, subtitle, xlabel, ylabel, legend_title, panels, series, vlines, xticks,
                            legend_extras, ncols = NULL) {

  # What a plot shows, independently of the plotting package that draws it.
  #   title, subtitle: the title of the figure and a second line under it (may be empty)
  #   panels:  the titles of the panels, in order
  #   series:  one row per point, with the panel (its number), the line the point belongs to
  #            (`group`), the entry of the legend that the line belongs to (`label`), what the
  #            line is (`role`: "estimate", "treated", "region", "control" or "control_mean"), the
  #            number of its colour among the coloured lines (`color`, 0 for control lines; a
  #            treated region keeps its number whichever treated regions are shown), its
  #            coordinates (`x`, `y`) and, for an event study, the confidence bounds
  #   vlines:  the vertical reference lines (first treated periods), by panel
  #   xticks:  for a period axis, the period numbers and the labels of their dates
  #   legend_extras: entries of the legend for marks other than the lines, as a character vector
  #            of labels named by their kind: "band" (confidence interval), "no_interval"
  #            (estimate without one) or "vline" (vertical reference line)
  #   ncols:   the number of columns of panels that suits the plot (a grid of treated regions by
  #            ccc options has one column per option), or NULL to let the drawing decide
  list(plot_type = plot_type, title = title, subtitle = subtitle, xlabel = xlabel, ylabel = ylabel,
       legend_title = legend_title, panels = panels, series = series, vlines = vlines, xticks = xticks,
       legend_extras = legend_extras, ncols = ncols)
}

layout_line <- function(panel, group, label, role, color, x, y, lower = NA_real_, upper = NA_real_) {

  # The points of one line, as rows of the table of series
  data.frame(panel = rep(panel, length(x)), group = rep(group, length(x)), label = rep(label, length(x)),
             role = rep(role, length(x)), color = rep(color, length(x)), x = x, y = y, lower = rep_len(lower, length(x)),
             upper = rep_len(upper, length(x)), stringsAsFactors = FALSE)
}

plot_layout <- function(plot, plot_type = NULL, treated_regions = NULL, ccc = NULL, facet = "ccc", controls = "average",
                        weights = NULL, window = NULL, groupmin = 3, title = NULL) {

  # The layout of the plot that the arguments of plot() ask for
  plot_type <- check_plot_type(plot, plot_type)
  treated <- selected_treated_regions(plot, treated_regions)
  facet <- tolower(trimws(facet))
  if (length(facet) != 1 || !(facet %in% c("ccc", "region"))) {
    stop("'facet' must be \"ccc\" or \"region\".", call. = FALSE)
  }
  controls <- tolower(trimws(controls))
  if (length(controls) != 1 || !(controls %in% c("average", "separate"))) {
    stop("'controls' must be \"average\" or \"separate\".", call. = FALSE)
  }
  if (!is.null(weights)) check_flag(weights, "weights")
  window <- check_window(window)
  average_weights <- is.null(weights) || weights

  layout <- if (plot_type == "event") {
    event_layout(plot, treated, ccc, weights, groupmin)
  } else if (plot_type == "conditional" && facet == "ccc") {
    conditional_layout(plot, treated, ccc)
  } else if (plot_type == "conditional") {
    conditional_region_layout(plot, treated, ccc, controls, average_weights)
  } else {
    changes_layout(plot, plot_type, treated, ccc, controls, average_weights)
  }
  layout <- apply_window(layout, window)

  # A title given by the user replaces the title and the line under it
  if (!is.null(title)) {
    layout$title <- title
    layout$subtitle <- ""
  }
  layout
}

# What each kind of plot data needs from didint_plot(), for the message when it is missing
PLOT_TYPE_NEEDS <- c(event = "the treated regions",
                     conditional = "a 'ccc' option other than \"int\"",
                     conditional2 = "the treated regions and a 'ccc' option other than \"int\"",
                     integrated = "the treated regions and \"int\" among the 'ccc' options",
                     integrated2 = "the treated regions and \"int\" among the 'ccc' options")

check_plot_type <- function(plot, plot_type) {

  # The plot type asked for, or the default one for the data: the conditional parallel trends
  # if the data have them, otherwise the first kind that they have
  available <- available_plot_types(plot)
  if (length(available) == 0) {
    stop("The plot data are empty.", call. = FALSE)
  }
  if (is.null(plot_type)) {
    return(if ("conditional" %in% available) "conditional" else available[1])
  }
  plot_type <- tolower(trimws(plot_type))
  if (length(plot_type) != 1 || !(plot_type %in% PLOT_TYPES)) {
    stop("'plot_type' must be one of: ", quoted_list(PLOT_TYPES), ".", call. = FALSE)
  }
  if (!(plot_type %in% available)) {
    stop("The data for plot_type = \"", plot_type, "\" were not prepared. Call didint_plot() with plot_type = \"all\" (the ",
         "default) or including \"", plot_type, "\"; these data need ", PLOT_TYPE_NEEDS[[plot_type]], ".", call. = FALSE)
  }
  plot_type
}

selected_treated_regions <- function(plot, treated_regions) {

  # The treated regions to show: all of them, or those given in `treated_regions` (strings or
  # numbers)
  known <- plot$specs$treated_regions
  if (is.null(treated_regions)) {
    return(known)
  }
  if (length(known) == 0) {
    stop("'treated_regions' cannot be used here: the treated regions were not given to didint_plot().", call. = FALSE)
  }
  selected <- unique(region_string(plain_column(treated_regions)))
  if (length(selected) == 0) {
    stop("'treated_regions' is empty.", call. = FALSE)
  }
  unknown <- setdiff(selected, known)
  if (length(unknown) > 0) {
    stop("Not among the treated regions of the plot data: ", paste(unknown, collapse = ", "), ". The treated regions are: ",
         paste(known, collapse = ", "), ".", call. = FALSE)
  }
  # in the order of the plot data
  known[known %in% selected]
}

selected_ccc <- function(available, ccc) {

  # The ccc options to show, in the order of the panels: those in the data, or those given in `ccc`
  available <- PLOT_CCC_ORDER[PLOT_CCC_ORDER %in% available]
  if (is.null(ccc)) {
    return(available)
  }
  selected <- unique(clean_option(ccc))
  if (identical(selected, "all")) {
    return(available)
  }
  unknown <- setdiff(selected, available)
  if (length(unknown) > 0) {
    stop("No data to plot for ccc = ", quoted_list(unknown), ". The options that can be plotted here are: ",
         paste(available, collapse = ", "), ".", call. = FALSE)
  }
  available[available %in% selected]
}

grid_panel_title <- function(plot, r, option, n_options) {

  # Title of the panel of treated region r under a ccc option, in a plot of n_options options
  # (the option is named only when there are several; `option` is NULL for "int")
  region_title <- treated_region_titles(plot, r)
  if (n_options == 1) region_title else paste0(region_title, ", ", ccc_subtitle(option))
}

# A grid of treated regions by ccc options has a column per option
grid_columns <- function(options) if (length(options) == 1) NULL else length(options)

check_window <- function(window) {

  # `window` as a pair of numbers (first, last), or NULL
  if (is.null(window)) {
    return(NULL)
  }
  if (!is.numeric(window) || length(window) != 2 || anyNA(window) || window[1] > window[2]) {
    stop("'window' must be a pair of numbers c(first, last), with first <= last.", call. = FALSE)
  }
  window
}

apply_window <- function(layout, window) {

  # Keep what lies within the window of the horizontal axis
  if (is.null(window)) {
    return(layout)
  }
  inside <- function(x) x >= window[1] & x <= window[2]
  layout$series <- layout$series[inside(layout$series$x), ]
  if (nrow(layout$series) == 0) {
    stop("No data within 'window' = c(", window[1], ", ", window[2], ").", call. = FALSE)
  }
  if (!is.null(layout$xticks)) {
    keep <- inside(layout$xticks$periods)
    layout$xticks <- lapply(layout$xticks, function(ticks) ticks[keep])
  }
  # the legend only explains marks that are still there
  layout$vlines <- layout$vlines[inside(layout$vlines$x), ]
  kind <- names(layout$legend_extras)
  layout$legend_extras <- layout$legend_extras[(kind != "band" | !all(is.na(layout$series$lower))) &
                                                 (kind != "no_interval" | anyNA(layout$series$lower)) &
                                                 (kind != "vline" | nrow(layout$vlines) > 0)]
  layout
}

# Whether the outcome shown is adjusted for covariates: not without covariates, nor when only
# ccc = "none" is shown
is_adjusted <- function(plot, options) length(plot$specs$covariates) > 0 && any(options != "none")

# Label of a vertical axis that shows the outcome (`prefix` precedes its name)
outcome_label <- function(plot, options, prefix = "") {
  paste0(prefix, plot$specs$outcome, if (is_adjusted(plot, options)) " (covariate-adjusted)" else "")
}

# The line under the title of a plot that shows a single ccc option
ccc_subtitle <- function(option) paste0("ccc = \"", option, "\"")

sorted_regions <- function(regions) regions[custom_sort_order(regions)]

period_ticks <- function(plot, periods) {

  # The period numbers that are plotted, with the labels of their dates
  periods <- sort(unique(periods))
  list(periods = periods, labels = plot$specs$period_labels[periods + 1])
}

by_treatment_time <- function(plot, treated) {

  # The treated regions from the earliest treated to the latest (those treated at the same
  # time in the order of their names), the order of their panels
  treated <- sorted_regions(treated)
  treated[order(plot$specs$treatment_periods[match(treated, plot$specs$treated_regions)])]
}

treated_region_titles <- function(plot, treated) {

  # Titles of the panels of treated regions: the region and when it is first treated
  paste0(treated, " (treated ", plot$specs$treatment_times[match(treated, plot$specs$treated_regions)], ")")
}

control_mean_label <- function(weights) {
  if (weights) "Control regions (mean, weighted by observations)" else "Control regions (mean)"
}


###########################################################################################
# Section 3: Event study layout                                                           #
###########################################################################################

event_layout <- function(plot, treated, ccc, weights, groupmin) {

  # One panel per ccc option: the mean of the treated regions' lambdas by period relative to
  # treatment, with its confidence interval where at least `groupmin` treated regions are
  # behind it (an interval from very few regions is too wide to be of use). When only some of
  # the treated regions are selected (or another weighting is asked for), the means are
  # computed again from the lambdas of those regions.
  specs <- plot$specs
  if (is.null(weights)) {
    weights <- specs$weights
  }
  table <- if (identical(treated, specs$treated_regions) && weights == specs$weights) {
    plot$event
  } else {
    event_study_data(plot$event_lambdas[plot$event_lambdas$region %in% treated, ], weights, specs$ci, specs$hc)
  }
  options <- selected_ccc(unique(table$ccc), ccc)

  series <- do.call(rbind, lapply(seq_along(options), function(panel) {
    rows <- table[table$ccc == options[panel], ]
    enough <- rows$ngroup >= groupmin
    layout_line(panel, options[panel], "Mean of the treated regions", "estimate", 1, rows$time_since_treatment, rows$y,
                lower = ifelse(enough, rows$ci_lower, NA), upper = ifelse(enough, rows$ci_upper, NA))
  }))
  vlines <- data.frame(panel = seq_along(options), x = rep(0, length(options)))

  # The legend explains the band and, if some estimates have no interval, their marker
  legend_extras <- if (!all(is.na(series$lower))) c(band = paste0(format(100 * specs$ci), "% confidence interval"))
  if (anyNA(series$lower)) {
    legend_extras <- c(legend_extras, no_interval = paste0("No interval (fewer than ", max(groupmin, 2), " treated regions)"))
  }
  new_plot_layout("event", "Event study", "", "Periods relative to treatment", outcome_label(plot, options), "",
                  unname(PLOT_CCC_LABELS[options]), series, vlines, NULL, legend_extras)
}


###########################################################################################
# Section 4: Conditional parallel trends layouts                                          #
###########################################################################################

conditional_title <- function(plot, options) {

  # Title of the plots of the lambdas themselves
  paste0("Conditional parallel trends: ", plot$specs$outcome, " means",
         if (is_adjusted(plot, options)) " (covariate-adjusted)" else "", " by period")
}

conditional_layout <- function(plot, treated, ccc) {

  # One panel per ccc option, with the lambdas of every region as a line (Karim & Webb 2025,
  # eq. 45). The selected treated regions are each in their own colour and the regions that
  # are never treated are drawn as control regions; treated regions that are not selected are
  # left out. When the treated regions are not known, every
  # region is drawn alike. Vertical lines mark the first treated periods.
  specs <- plot$specs
  options <- selected_ccc(unique(plot$conditional$ccc), ccc)
  known <- length(specs$treated_regions) > 0

  rows <- plot$conditional[plot$conditional$ccc %in% options, ]
  rows <- rows[!(rows$region %in% setdiff(specs$treated_regions, treated)), ]
  panel <- match(rows$ccc, options)
  rows <- rows[order(panel, match(rows$region, unique(rows$region)), rows$period), ]

  # Each treated region has a colour, which it keeps when only some of them are selected
  is_treated <- rows$region %in% treated
  series <- data.frame(
    panel = match(rows$ccc, options), group = rows$region,
    label = if (!known) "Regions" else ifelse(is_treated, rows$region, "Control regions"),
    role = if (!known) "region" else ifelse(is_treated, "treated", "control"),
    color = if (!known) 1 else match(rows$region, sorted_regions(specs$treated_regions), nomatch = 0),
    x = rows$period, y = rows$lambda, lower = NA_real_, upper = NA_real_, stringsAsFactors = FALSE)

  # First treated periods of the selected treated regions (or all treatment periods)
  treatment_periods <- if (known) specs$treatment_periods[specs$treated_regions %in% treated] else specs$treatment_periods
  treatment_periods <- sort(unique(treatment_periods))
  vlines <- data.frame(panel = rep(seq_along(options), each = length(treatment_periods)),
                       x = rep(treatment_periods, length(options)))
  new_plot_layout("conditional", conditional_title(plot, options), "", "Time", outcome_label(plot, options),
                  if (known) "Treated region" else "", unname(PLOT_CCC_LABELS[options]), series, vlines,
                  period_ticks(plot, series$x),
                  c(vline = if (length(treatment_periods) == 1) "First treated period" else "First treated periods"))
}

control_regions_of <- function(plot, regions) {

  # The control regions of a treated region r, as a function of the period: among `regions`, the
  # never-treated regions and, with `notyet`, the regions of later cohorts that are not yet
  # treated in that period, as in didint() (see control_comparisons).
  specs <- plot$specs
  never_treated <- sorted_regions(setdiff(regions, specs$treated_regions))
  later <- sorted_regions(intersect(specs$treated_regions, regions))
  later_period <- specs$treatment_periods[match(later, specs$treated_regions)]
  function(r, period) {
    if (!specs$notyet) {
      return(never_treated)
    }
    c(never_treated, later[later_period > max(period, specs$treatment_periods[match(r, specs$treated_regions)])])
  }
}

average_of_controls <- function(lambda, n, controls_at, periods, weights) {

  # The line of the average control region, built from changes, as didint() compares the
  # change of a treated region with the average of its controls' changes. It starts at the
  # controls' average lambda in the first period, and each later period adds the average of
  # the controls' changes since the previous period: over the controls of that period
  # (`controls_at(period)`) observed in both periods, weighted by their numbers of
  # observations in the two periods or equally. With the same controls and weights in every
  # period this is the average of the controls' lambdas. Unlike an average of the lambdas,
  # it does not move when the set of controls or their weights change, nor with shifts of
  # the lambdas that are constant within a region.
  # Where no control has a change (a gap in the data), the line starts again from the
  # controls' average lambda.
  # `lambda` and `n` are matrices with a row per region and a column per period, both named,
  # with NA for what is not observed.
  # Returns the periods that have a value, and the values.
  values <- rep(NA_real_, length(periods))
  level <- NA
  for (i in seq_along(periods)) {
    regions <- controls_at(periods[i])
    now <- as.character(periods[i])
    before <- as.character(periods[i] - 1)
    change <- if (before %in% colnames(lambda)) lambda[regions, now] - lambda[regions, before] else rep(NA_real_, length(regions))
    changing <- regions[!is.na(change)]
    if (!is.na(level) && length(changing) > 0) {
      w <- if (weights) n[changing, now] + n[changing, before] else rep(1, length(changing))
      level <- level + sum(change[!is.na(change)] * w) / sum(w)
    } else {
      observed <- regions[!is.na(lambda[regions, now])]
      w <- if (weights) n[observed, now] else rep(1, length(observed))
      level <- if (length(observed) > 0) sum(lambda[observed, now] * w) / sum(w) else NA
    }
    values[i] <- level
  }
  list(periods = periods[!is.na(values)], values = values[!is.na(values)])
}

region_by_period <- function(rows, column) {

  # A column of plot data as a matrix with a row per region and a column per period (NA where
  # there is no data)
  regions <- unique(rows$region)
  periods <- sort(unique(rows$period))
  values <- matrix(NA_real_, length(regions), length(periods), dimnames = list(regions, periods))
  values[cbind(match(rows$region, regions), match(rows$period, periods))] <- rows[[column]]
  values
}

conditional_region_layout <- function(plot, treated, ccc, controls, weights) {

  # One panel per treated region (the earliest treated first) and ccc option, a row of panels
  # per treated region: the lambdas of the treated region and of its control regions, the latter
  # as one line per control region or as their average (see average_of_controls). A region
  # that is not yet treated is a control up to the period before its treatment.
  specs <- plot$specs
  if (length(specs$treated_regions) == 0) {
    stop("facet = \"region\" needs the treated regions: call didint_plot() with 'treated_regions' or 'gvar'.", call. = FALSE)
  }
  options <- selected_ccc(unique(plot$conditional$ccc), ccc)
  grid <- expand.grid(option = options, r = by_treatment_time(plot, treated), stringsAsFactors = FALSE)

  # the lambdas, numbers of observations, periods and control regions under each option
  by_option <- lapply(structure(options, names = options), function(option) {
    rows <- plot$conditional[plot$conditional$ccc == option, ]
    list(lambda = region_by_period(rows, "lambda"), n = region_by_period(rows, "n"), periods = sort(unique(rows$period)),
         controls_at = control_regions_of(plot, unique(rows$region)))
  })
  series <- do.call(rbind, lapply(seq_len(nrow(grid)), function(panel) {
    r <- grid$r[panel]
    shown <- by_option[[grid$option[panel]]]
    lambda <- shown$lambda
    observed_line <- function(region, label, role, color, periods) {
      y <- lambda[region, as.character(periods)]
      layout_line(panel, region, label, role, color, periods[!is.na(y)], unname(y[!is.na(y)]))
    }
    if (controls == "average") {
      average <- average_of_controls(lambda, shown$n, function(period) shown$controls_at(r, period), shown$periods, weights)
      control_lines <- layout_line(panel, "Control regions", control_mean_label(weights), "control_mean", 0, average$periods,
                                   average$values)
    } else {
      controls_in <- lapply(shown$periods, function(period) shown$controls_at(r, period))
      control_lines <- do.call(rbind, lapply(sorted_regions(unique(unlist(controls_in))), function(region) {
        is_control <- vapply(controls_in, function(regions) region %in% regions, TRUE)
        observed_line(region, "Control regions", "control", 0, shown$periods[is_control])
      }))
    }
    rbind(control_lines, observed_line(r, "Treated region", "treated", 1, shown$periods))
  }))

  panel_titles <- vapply(seq_len(nrow(grid)), function(i) grid_panel_title(plot, grid$r[i], grid$option[i], length(options)), "")
  vlines <- data.frame(panel = seq_len(nrow(grid)), x = specs$treatment_periods[match(grid$r, specs$treated_regions)])
  new_plot_layout("conditional", conditional_title(plot, options), if (length(options) == 1) ccc_subtitle(options) else "",
                  "Time", outcome_label(plot, options), "", panel_titles, series, vlines, period_ticks(plot, series$x),
                  c(vline = "First treated period"), grid_columns(options))
}


###########################################################################################
# Section 5: Layouts of changes: conditional2, integrated and integrated2                 #
###########################################################################################

with_base_period <- function(periods, values, base) {

  # The points of a line of changes since the period `base`, with the point of `base` itself,
  # where the change is zero
  before <- sum(periods < base)
  list(x = append(periods, base, before), y = append(values, 0, before))
}

changes_layout <- function(plot, plot_type, treated, ccc, controls, weights) {

  # One panel per treated region r, the earliest treated first: the change in the outcome of r
  # next to the changes of its control regions, from the table of the plot type.
  #   "conditional2": the change in lambda since the period before the treatment of r, under
  #                   the ccc options other than "int"; with several options, one panel per
  #                   treated region and option, a row of panels per treated region
  #   "integrated":   the change in the predicted outcome since the previous period, at the
  #                   covariate means of r (Karim & Webb 2025, eqs. 36-38)
  #   "integrated2":  the same since the period before the treatment of r
  # In the two plots of changes since the period before treatment, the change is zero in
  # that period for every region, and the treated region's change minus the average of its
  # controls is ATT(r,t) in every treated period t and a placebo estimate before treatment.
  # The controls are drawn as their average in each period, weighted by their numbers of
  # observations in the two periods (the weights of didint()) or equally, or as one line per
  # control region.
  rows <- plot[[plot_type]]
  long <- plot_type != "integrated"
  if (plot_type == "conditional2") {
    options <- selected_ccc(unique(rows$ccc), ccc)
    treated_column <- "treated_region"
    title <- "Conditional parallel trends: changes since the pre-treatment period"
    subtitle <- if (length(options) == 1) ccc_subtitle(options) else ""
    ylabel <- outcome_label(plot, options, prefix = "Change in ")
  } else {
    if (!is.null(ccc) && !identical(unique(clean_option(ccc)), "int") && !identical(unique(clean_option(ccc)), "all")) {
      stop("The integrated parallel trends plot is that of ccc = \"int\"; 'ccc' cannot select another option.", call. = FALSE)
    }
    options <- "int"
    rows$ccc <- rep("int", nrow(rows))
    treated_column <- "treated_region_covars"
    title <- paste("Integrated parallel trends: changes since the", if (long) "pre-treatment period" else "previous period")
    subtitle <- ""
    ylabel <- paste("Change in predicted", plot$specs$outcome)
  }

  grid <- expand.grid(option = options, r = by_treatment_time(plot, treated), stringsAsFactors = FALSE)
  # a panel needs data of the treated region itself
  is_own <- rows$region == rows[[treated_column]]
  grid <- grid[paste(grid$option, grid$r) %in% paste(rows$ccc, rows$region)[is_own], ]
  if (nrow(grid) == 0) {
    stop("No data of plot_type = \"", plot_type, "\" for the selected treated regions.", call. = FALSE)
  }
  series <- do.call(rbind, lapply(seq_len(nrow(grid)), function(panel) {
    r <- grid$r[panel]
    region_rows <- rows[rows[[treated_column]] == r & rows$ccc == grid$option[panel], ]
    region_rows <- region_rows[order(region_rows$period), ]
    own <- region_rows[region_rows$region == r, ]
    others <- region_rows[region_rows$region != r, ]
    line <- function(group, label, role, color, periods, values) {
      points <- if (long) with_base_period(periods, values, own$base_period[1]) else list(x = periods, y = values)
      layout_line(panel, group, label, role, color, points$x, points$y)
    }
    control_lines <- NULL
    if (nrow(others) > 0 && controls == "average") {
      periods <- sort(unique(others$period))
      w <- if (weights) others$n else rep(1, nrow(others))
      in_period <- match(others$period, periods)
      means <- block_sums(others$delta * w, in_period) / block_sums(w, in_period)
      control_lines <- line("Control regions", control_mean_label(weights), "control_mean", 0, periods, means)
    } else if (nrow(others) > 0) {
      control_lines <- do.call(rbind, lapply(sorted_regions(unique(others$region)), function(region) {
        control_rows <- others[others$region == region, ]
        line(region, "Control regions", "control", 0, control_rows$period, control_rows$delta)
      }))
    }
    rbind(control_lines, line(r, "Treated region", "treated", 1, own$period, own$delta))
  }))

  panel_titles <- vapply(seq_len(nrow(grid)), function(i) grid_panel_title(plot, grid$r[i], grid$option[i], length(options)), "")
  vlines <- data.frame(panel = seq_len(nrow(grid)),
                       x = plot$specs$treatment_periods[match(grid$r, plot$specs$treated_regions)])
  new_plot_layout(plot_type, title, subtitle, "Time", ylabel, "", panel_titles, series, vlines, period_ticks(plot, series$x),
                  c(vline = "First treated period"), grid_columns(options))
}
