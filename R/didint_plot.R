###########################################################################################
# didint_plot.R: data for parallel trends and event study plots (drawn as plots.R         #
# describes)                                                                              #
#                                                                                         #
#   Section 1: didint_plot(), the main function                                           #
#   Section 2: Parallel trends data (conditional and integrated)                          #
#   Section 3: Event study data                                                           #
###########################################################################################


###########################################################################################
# Section 1: didint_plot(), the main function                                             #
###########################################################################################

#' Data for parallel trends and event study plots
#'
#' Prepares the data for parallel trends plots and event study plots. The result holds one table
#' per kind of plot and is drawn with [plot()][plot.didint_plot], which needs the package
#' ggplot2.
#'
#' @details
#' `didint_plot()` prepares the data for five kinds of plots (the `plot_type` argument), all from
#' the first-stage estimates `lambda(r,t)` of Karim & Webb (2025, eq. 45), the mean of the outcome
#' for each region and period, adjusted for covariates as each `ccc` option specifies and
#' estimated on all regions as in [didint()]:
#'
#' - `"conditional"`: conditional parallel trends, the `lambda(r,t)` of every region and period
#'   under every `ccc` option except `"int"`.
#' - `"conditional2"`: for each treated region, the change in `lambda` of that region and of its
#'   control regions since the period before the treated region's treatment (the pre-treatment
#'   period). These are the differences from which `didint()` computes its estimates under
#'   staggered adoption.
#' - `"integrated"`: integrated parallel trends (`ccc = "int"`), the diagnostic of Karim & Webb
#'   (2025, eqs. 36-38). The outcome is regressed on the covariates separately in every
#'   region-period cell. For each treated region, the change from one period to the next in the
#'   predicted outcome is computed for that region and for its control regions, all evaluated at
#'   the treated region's covariate means in the later period.
#' - `"integrated2"`: the same changes measured from the pre-treatment period of the treated
#'   region, which are the integrated differences from which `didint()` computes its estimates
#'   under `ccc = "int"` and staggered adoption.
#' - `"event"`: event study, the `lambda(r,t)` of the treated regions averaged by period relative
#'   to treatment, for each `ccc` option.
#'
#' In `"conditional2"` and `"integrated2"`, the change of a treated region minus the average
#' change of its control regions is its ATT in a treated period, and a placebo estimate in a
#' period before treatment.
#'
#' Under common adoption (every treated region treated at the same time) `didint()` compares the
#' periods from treatment on with all the pre-treatment periods, not with the period before
#' treatment, so `"conditional2"` and `"integrated2"` are not prepared.
#'
#' The arguments `treated_regions` and `treatment_times` should be entered such that the first
#' element of `treated_regions` is the region treated at the date entered as the first element
#' of `treatment_times`, and so on.
#'
#' @inheritParams didint
#' @param covariates A character vector with the names of the covariates, or `NULL`. Numeric
#'   columns are used as they are; character and factor columns are turned into dummies. As in
#'   `didint()`, a covariate that is a linear combination of covariates listed before it is
#'   dropped wherever the covariate slopes are estimated (except under `ccc = "add"`). A warning
#'   names the dropped covariates under `ccc = "hom"`, `"region"` and `"time"`; under `"int"`
#'   they are dropped without a warning.
#' @param treated_regions A vector of strings or numbers with the treated regions, of the same
#'   type as the column named by `region`. Every kind of plot data except `"conditional"` needs
#'   the treated regions. For `"conditional"` they are optional (`treatment_times` is not); with
#'   them, the plot tells the treated regions from the control regions.
#' @param ccc Which versions of DID-INT to use: `"all"`, or any combination of `"none"`, `"hom"`,
#'   `"time"`, `"region"`, `"add"` and `"int"`. `"none"` uses the unadjusted means of the outcome.
#'   `"int"` is the option of the integrated parallel trends data (`"integrated"` and
#'   `"integrated2"`), and every other option gives conditional parallel trends data
#'   (`"conditional"` and `"conditional2"`). The event study uses every option given.
#' @param plot_type The kinds of plot data to prepare: `"all"`, or any combination of `"event"`,
#'   `"conditional"`, `"conditional2"`, `"integrated"` and `"integrated2"`. With `"all"`, the kinds
#'   that the other arguments do not allow are left out: without the treated regions only
#'   `"conditional"` is prepared (with a warning), and under common adoption `"conditional2"` and
#'   `"integrated2"` are not. Asking by name for a kind that cannot be prepared is an error.
#' @param notyet The control regions of a treated region are the never-treated regions and, with
#'   `notyet = TRUE`, also the regions of later cohorts while they are not yet treated, as in
#'   `didint()`. This applies to `"conditional2"`, `"integrated"` and `"integrated2"`, and to the
#'   plots that compare a treated region with its control regions.
#' @param weights Whether the event study estimates are averages of the regions' means weighted by
#'   the regions' numbers of observations (`TRUE`) or simple averages (`FALSE`).
#' @param ci The level of the confidence intervals of the event study.
#' @param hc Which heteroskedasticity-consistent covariance matrix estimator to use for the event
#'   study: `0`, `1`, `2`, `3` or `4` (or `"hc0"`, `"hc1"`, `"hc2"`, `"hc3"`, `"hc4"`).
#'
#' @returns An object of class `didint_plot`: a list with one data frame for each kind of plot data
#'   that was prepared, in the element of the same name; the others are empty. In the
#'   parallel trends tables `time` is the date of a period and `period` its number, counted from 0.
#'
#' - `conditional`: one row per region, period and `ccc` option, with the region's mean outcome in
#'   that period, adjusted for the covariates as the `ccc` option specifies (`lambda`), and the
#'   number of observations of the region in that period (`n`).
#' - `conditional2`: one row per `ccc` option, treated region (`treated_region`), region (`region`:
#'   that treated region itself or one of its control regions) and period other than the
#'   pre-treatment period of `treated_region` (`base_period`), with the change in the region's
#'   `lambda` since that period (`delta`), the number of observations of the region in the two
#'   periods (`n`), and the period in which `treated_region` is first treated (`treat_period`).
#' - `integrated`: one row per treated region (`treated_region_covars`), region (`region`: that
#'   treated region itself or one of its control regions) and period from the second one on, with
#'   the change in the region's predicted outcome since the previous period, evaluated at the
#'   covariate means of `treated_region_covars` (`delta`), the number of observations of the
#'   region in the two periods (`n`), and `treat_period`.
#' - `integrated2`: as `integrated`, with the change measured from the pre-treatment period of
#'   `treated_region_covars` (`base_period`), for every other period.
#' - `event`: one row per `ccc` option and period relative to treatment (`time_since_treatment`),
#'   with the mean of the treated regions' `lambda` values (`y`), its standard error (`se`), the
#'   bounds of its confidence interval (`ci_lower`, `ci_upper`) and the number of treated regions
#'   behind it (`ngroup`).
#' - `event_lambdas`: the `lambda` of each treated region behind `event`.
#' - `specs`: a list with the specification.
#'
#' @references
#' Karim & Webb (2025). "Good Controls Gone Bad: Difference-in-Differences with Covariates".
#' <https://arxiv.org/abs/2412.14447>
#'
#' @seealso [plot.didint_plot()] draws the plots.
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
#'                       covariates = "x", ccc = c("none", "hom", "int"))
#' trends
#' head(trends$conditional)
#' head(trends$event)
#' @export
didint_plot <- function(outcome,
                        region,
                        time,
                        data,
                        gvar = NULL,
                        treated_regions = NULL,
                        treatment_times = NULL,
                        date_format = NULL,
                        covariates = NULL,
                        factor = NULL,
                        ref = NULL,
                        ccc = "all",
                        plot_type = "all",
                        notyet = FALSE,
                        weights = TRUE,
                        ci = 0.95,
                        freq = NULL,
                        freq_multiplier = 1,
                        start_date = NULL,
                        end_date = NULL,
                        hc = "hc1") {

  #--------------------------------------------------------------------------------------
  # Step 1: Check the arguments
  #--------------------------------------------------------------------------------------

  data_type_check(data)
  check_column_name(outcome, "outcome")
  check_column_name(region, "region")
  check_column_name(time, "time")
  if (!is.null(gvar)) check_column_name(gvar, "gvar")
  covariates <- check_covariates(covariates)
  factor <- check_factor(factor)
  ref <- check_ref(ref)
  check_flag(notyet, "notyet")
  check_flag(weights, "weights")
  date_format <- check_date_format(date_format)
  freq_multiplier <- check_positive_integer(freq_multiplier, "freq_multiplier")
  if (is.null(freq) && freq_multiplier != 1) {
    warning("'freq_multiplier' is only used together with 'freq'. It is ignored.", call. = FALSE)
  }

  # The ccc options
  ccc <- unique(clean_option(ccc))
  ccc_options <- c("hom", "time", "region", "int", "add", "none")
  if (identical(ccc, "all")) {
    ccc <- ccc_options
  }
  unknown <- ccc[!(ccc %in% ccc_options)]
  if (length(unknown) > 0) {
    stop(unknown[1], " is not a valid 'ccc' option. Try any combination of: ", paste(ccc_options, collapse = ", "),
         call. = FALSE)
  }

  # The kinds of plot data to prepare. With "all", the kinds that the other arguments do not
  # allow are left out; a kind that is asked for by name and cannot be prepared is an error.
  requested <- requested_plot_types(plot_type)
  plot_types <- requested$types
  all_types <- requested$all
  leave_out <- function(types, ...) {
    if (length(types) > 0 && !all_types) {
      stop("plot_type = \"", types[1], "\" ", ..., call. = FALSE)
    }
    plot_types <<- setdiff(plot_types, types)
  }
  if (all(ccc == "int")) {
    leave_out(intersect(plot_types, c("conditional", "conditional2")), "needs a 'ccc' option other than \"int\".")
  }
  if (!("int" %in% ccc)) {
    leave_out(intersect(plot_types, c("integrated", "integrated2")), "needs \"int\" among the 'ccc' options.")
  }

  # Every kind except "conditional" needs to know which regions are treated
  if (is.null(gvar) && !is.null(treatment_times) && is.null(treated_regions)) {
    if (all_types && "conditional" %in% plot_types) {
      warning("Only the conditional parallel trends data are prepared: the other plot data need the treated regions. ",
              "Specify 'treated_regions' (or 'gvar') to include them.", call. = FALSE)
      plot_types <- "conditional"
    } else if (!identical(plot_types, "conditional")) {
      stop("The plot data other than those of plot_type = \"conditional\" need the treated regions: specify 'treated_regions' ",
           "(or 'gvar').", call. = FALSE)
    }
  }

  # The HC covariance estimator and the confidence level are those of the event study
  hc <- hc_checks(hc)
  if ("event" %in% plot_types && (!is.numeric(ci) || length(ci) != 1 || is.na(ci) || ci < 0 || ci >= 1)) {
    stop("'ci' must be between 0 and 1", call. = FALSE)
  }

  # Treated regions and their treatment times, from gvar or from treated_regions and treatment_times
  needs_treated_regions <- !identical(plot_types, "conditional")
  treated <- gvar_or_treatment_times(gvar, treatment_times, treated_regions, data, region,
                                     event = needs_treated_regions, check = "didint_plot")
  treated_regions <- treated$treated_regions
  has_treated_regions <- !is.null(treated_regions)

  start_date <- start_end_date_checks(start_date, "start_date", date_format)
  end_date <- start_end_date_checks(end_date, "end_date", date_format)

  #--------------------------------------------------------------------------------------
  # Step 2: Clean the data and match its dates to periods
  #--------------------------------------------------------------------------------------

  # Work on a copy of the columns that are needed; `data` itself is not changed
  data_copy <- working_data(data, outcome, region, time, covariates)

  # Check that the specified columns exist and can be processed
  validated <- validate_data(data_copy, outcome, region, time, covariates, treated$treatment_times, date_format,
                             warn_missing_covariates = TRUE)
  data_copy <- validated$data_copy

  # Treated regions (when given) and treatment times as vectors of the same length
  treated <- check_treated_regions(treated_regions, validated$treatment_times)

  if (has_treated_regions) {
    # The region column and treated_regions must both be numbers or both be strings
    validate_region_types(treated$treated_regions, data_copy, region)
  }

  # Drop rows with missing values
  data_copy <- check_missing_vals(data_copy, region, time, covariates)
  data_copy$region_71X9yTx <- data_copy[[region]]

  # Convert dates to Date objects and keep the data between start_date and end_date
  dated <- validate_and_convert_dates(data_copy, time, treated$treatment_times, date_format, freq, start_date, end_date)
  treated$treatment_times <- dated$treatment_times

  # Leave out the treated regions that are not in the data, before their treatment times can
  # affect the periods
  if (has_treated_regions) {
    treated <- validate_treated_regions(treated$treated_regions, treated$treatment_times, dated$data_copy)
  }

  # How dates are written in warnings and errors
  message_date <- message_date_label(dated$data_copy[[time]], date_format)

  # Build the period grid and match every date and treatment time to a period on it
  matched <- perform_date_matching(dated$data_copy, dated$all_times, dated$freq, freq_multiplier, dated$start_date,
                                   dated$end_date, treated$treatment_times, treated$treated_regions, message_date)
  data_copy <- matched$data_copy
  treated_regions <- matched$treated_regions
  treatment_times <- matched$treatment_times
  period_dates <- matched$match_to_these_dates
  period <- matched$period
  if (needs_treated_regions && length(treated_regions) == 0) {
    stop("None of the treated regions has a treatment time within the data used (after its first date and no later ",
         "than its last date).", call. = FALSE)
  }

  # Leave out the treated regions that enter no estimate, as didint() does
  if (has_treated_regions && length(unique(treatment_times)) > 1) {
    used <- drop_unused_treated_regions(data_copy, treated_regions, treatment_times, period_dates, notyet,
                                        hint = start_date_hint(dated$start_date, dated$all_times, period_dates, message_date))
    data_copy <- used$data_copy
    treated_regions <- used$treated_regions
    treatment_times <- used$treatment_times
  }
  if (has_treated_regions && length(unique(treatment_times)) == 1) {
    used <- drop_treated_regions_without_window(data_copy, treated_regions, treatment_times)
    data_copy <- used$data_copy
    treated_regions <- used$treated_regions
    treatment_times <- used$treatment_times
    if (needs_treated_regions && length(treated_regions) == 0) {
      stop("None of the treated regions is observed both before and from its treatment time.", call. = FALSE)
    }
  }

  # Under common adoption (every treated region first treated in the same period) didint()
  # estimates the ATT by one regression on region and period effects, in which every
  # pre-treatment period is part of the base. The changes since the period before treatment
  # ("conditional2" and "integrated2") are then not the differences behind its estimate,
  # and they are not prepared.
  if (has_treated_regions && length(unique(treatment_times)) == 1) {
    for (type in intersect(c("conditional2", "integrated2"), plot_types)) {
      leave_out(type, "is not available under common adoption (every treated region treated at ",
                "the same time): didint() then compares the periods from treatment on with all the pre-treatment ",
                "periods, not with the period before treatment. Use plot_type = \"", sub("2", "", type), "\" instead.")
    }
  }

  # Regions as strings from here on (as are treated_regions)
  as_strings <- validate_string_treated_regions(data_copy, treated_regions = treated_regions)
  data_copy <- as_strings$data_copy
  treated_regions <- as_strings$treated_regions

  # The period of each observation
  data_copy$time_dmG5fpM <- data_copy$time_71X9yTx

  # Convert categorical covariates into numeric dummy variable columns
  processed <- process_covariates(covariates, data_copy, ref, factor)
  covariates <- processed$covariates

  #--------------------------------------------------------------------------------------
  # Step 3: First stage for each ccc option: lambda_{r,t}, the covariate-adjusted mean
  # outcome of each region and period (Karim & Webb 2025, eq. 45), estimated on all regions
  # as in didint()
  #--------------------------------------------------------------------------------------

  # The ccc options that the requested plot data use: the event study uses all of them, the
  # conditional data every option but "int", the integrated data "int"
  needs_conditional <- any(c("conditional", "conditional2") %in% plot_types)
  needs_integrated <- any(c("integrated", "integrated2") %in% plot_types)
  needed_ccc <- ccc[if ("event" %in% plot_types) rep(TRUE, length(ccc)) else ifelse(ccc == "int", needs_integrated, needs_conditional)]

  # The lambdas of every ccc option, one below the other. The cell-by-cell regressions of
  # "int", with their covariate slopes and covariate means, are also used for the
  # integrated data.
  firsts <- lapply(needed_ccc, function(option) {
    first <- first_stage(processed$data_copy, option, processed$covariates_to_include, hc, FALSE)
    # Under "add" the plotted lambdas can depend on the least-squares solution used
    if (option == "add") {
      warn_additive_identification(first$fit)
    }
    first
  })
  int_first <- if ("int" %in% needed_ccc) firsts[[match("int", needed_ccc)]]
  cells <- firsts[[1]]$fit
  master_lambda <- do.call(rbind, lapply(firsts, function(first) cbind(first$lambda_df, n = first$fit$n)))
  conditional_lambda <- master_lambda[master_lambda$ccc != "int", ]

  #--------------------------------------------------------------------------------------
  # Step 4: Arrange the first-stage estimates into the table of each kind of plot data
  #--------------------------------------------------------------------------------------

  if (is.null(date_format) || date_format == "yyyy") {
    date_format <- assume_date_format(period)
  }
  date_label <- function(date) parse_date_to_string_didint(date, date_format)

  # What each treated region is compared with, in every period
  comparisons <- if (has_treated_regions) {
    control_comparisons(cells, treated_regions, treatment_times, notyet, period_dates)
  }

  nothing <- data.frame()
  table_of <- function(type, make) if (type %in% plot_types) make() else nothing
  conditional <- table_of("conditional", function() conditional_trends_data(conditional_lambda, period_dates, date_label))
  conditional2 <- table_of("conditional2", function() conditional_long_differences(conditional_lambda, cells, comparisons, date_label))
  integrated <- table_of("integrated", function() integrated_trends_data(int_first, comparisons, date_label))
  integrated2 <- table_of("integrated2", function() integrated_long_differences(int_first, comparisons, date_label))
  event_lambdas <- table_of("event", function() event_study_lambdas(master_lambda, treated_regions, treatment_times, period_dates))
  event <- table_of("event", function() event_study_data(event_lambdas, weights, ci, hc))

  #--------------------------------------------------------------------------------------
  # Step 5: Return the tables as a didint_plot object, with what its plots need to know
  #--------------------------------------------------------------------------------------

  # Treatment periods, numbered from 0 like the `period` columns: those of the treated regions
  # when the regions are known, otherwise the distinct ones
  treatment_periods <- date_index(treatment_times, period_dates) - 1
  if (!has_treated_regions) {
    keep <- order(treatment_periods)
    keep <- keep[!duplicated(treatment_periods[keep])]
    treatment_times <- treatment_times[keep]
    treatment_periods <- treatment_periods[keep]
  }
  specs <- list(outcome = outcome, plot_types = plot_types, ccc = needed_ccc, covariates = as.character(covariates),
                treated_regions = as.character(treated_regions), treatment_times = date_label(treatment_times),
                treatment_periods = treatment_periods,
                period_labels = date_label(period_dates), notyet = notyet, weights = weights, ci = ci, hc = hc,
                period = period_string(period), start_date = date_label(min(data_copy$date_71X9yTx)),
                end_date = date_label(max(data_copy$date_71X9yTx)))
  structure(list(conditional = conditional, conditional2 = conditional2, integrated = integrated,
                 integrated2 = integrated2, event = event, event_lambdas = event_lambdas, specs = specs),
            class = "didint_plot")
}

# A character option (or several) in lower case and without white space
clean_option <- function(option) unname(gsub("\\s", "", tolower(option)))

requested_plot_types <- function(plot_type) {

  # The kinds of plot data asked for with the `plot_type` argument, and whether that was "all"
  types <- unique(clean_option(plot_type))
  if (identical(types, "all")) {
    return(list(types = PLOT_TYPES, all = TRUE))
  }
  unknown <- types[!(types %in% PLOT_TYPES)]
  if (length(unknown) > 0) {
    stop("\"", unknown[1], "\" is not a valid 'plot_type'. Try \"all\" or any combination of: ",
         paste(PLOT_TYPES, collapse = ", "), call. = FALSE)
  }
  list(types = PLOT_TYPES[PLOT_TYPES %in% types], all = FALSE)
}


###########################################################################################
# Section 2: Parallel trends data (conditional and integrated)                            #
###########################################################################################

control_comparisons <- function(cells, treated_regions, treatment_times, notyet, period_dates) {

  # For every treated region r and every period t in which it is observed, the regions j that
  # are compared: r itself and its control regions, the never-treated regions and, with
  # `notyet`, the regions of later cohorts that are not yet treated in t. From the treatment of
  # r on these are the controls of didint(); before it, they are the regions that are untreated
  # both in t and in the periods around the treatment of r. `cells` is the covariate fit of a
  # first stage.
  # Returns one row per (r, t, j), in that order: the regions `treated_region` and `region`, the
  # date `t`, the numbers (from 0) of the period (`period`), of the period in which r is first
  # treated (`treat_period`) and of the period before it (`base_period`), and the first-stage
  # cells (r,t) (`target`), (j,t) (`cell`), (j,t-1) (`cell_previous`) and (j,g-1) (`cell_base`),
  # which are NA if they are not observed.
  sorted <- custom_sort_order(treated_regions)
  later_times <- as.numeric(treatment_times[sorted])
  later <- treated_regions[sorted]
  never_treated <- sorted_regions(setdiff(unique(cells$region), treated_regions))
  dates <- sort(unique(cells$time))

  rows <- lapply(seq_along(later), function(i) {
    candidates <- c(later[i], never_treated, if (notyet) later)
    treated_from <- c(Inf, rep(Inf, length(never_treated)), if (notyet) later_times)
    t <- rep(dates, each = length(candidates))
    keep <- treated_from > pmax(as.numeric(t), later_times[i])
    data.frame(treated_region = later[i], region = rep(candidates, length(dates))[keep], t = t[keep],
               g = treatment_times[sorted][i], stringsAsFactors = FALSE)
  })
  rows <- do.call(rbind, rows)

  period <- date_index(rows$t, period_dates)
  treat_period <- date_index(rows$g, period_dates)
  previous <- period_dates[ifelse(period > 1, period - 1, NA)]
  base <- period_dates[treat_period - 1]
  rows$period <- period - 1
  rows$treat_period <- treat_period - 1
  rows$base_period <- treat_period - 2
  rows$target <- find_cell(cells, rows$treated_region, rows$t)
  rows$target_base <- find_cell(cells, rows$treated_region, base)
  rows$cell <- find_cell(cells, rows$region, rows$t)
  rows$cell_previous <- find_cell(cells, rows$region, previous)
  rows$cell_base <- find_cell(cells, rows$region, base)
  rows
}

conditional_trends_data <- function(lambda_df, period_dates, date_label) {

  # The conditional parallel trends data: the lambda of every region and period under every
  # ccc option other than "int" (Karim & Webb 2025, eq. 45), with the number of observations
  # of the region in that period and the period number (from 0)
  data.frame(region = lambda_df$region, time = date_label(lambda_df$time),
             period = date_index(lambda_df$time, period_dates) - 1, ccc = lambda_df$ccc, lambda = lambda_df$lambda,
             n = lambda_df$n, stringsAsFactors = FALSE)
}

conditional_long_differences <- function(lambda_df, cells, comparisons, date_label) {

  # The long differences of didint() under the ccc options other than "int" (the difference of
  # a region's lambda between a period and the period before treatment), for every period
  # instead of the treated periods only. For every ccc option and treated region r, with g - 1
  # the period before its treatment, and every other period t:
  #   delta_{j,t} = lambda_{j,t} - lambda_{j,g-1}
  # for j = r and for each control region j of r in t. For t at or after the treatment of r
  # these are the differences behind ATT(r,t); for earlier t they are the same comparison
  # where no effect is expected.
  # Returns one row per (ccc option, treated region, region, period) for which the region and
  # the treated region are observed in both periods, with n = n_{j,t} + n_{j,g-1} (the weight
  # of a control's long difference in didint()).
  rows <- comparisons[with(comparisons, period != base_period & !is.na(target) & !is.na(target_base) & !is.na(cell) &
                             !is.na(cell_base)), ]
  tables <- lapply(unique(lambda_df$ccc), function(option) {
    lambda <- lambda_df$lambda[lambda_df$ccc == option]
    data.frame(region = rows$region, time = date_label(rows$t), period = rows$period, ccc = rep(option, nrow(rows)),
               delta = lambda[rows$cell] - lambda[rows$cell_base], n = cells$n[rows$cell] + cells$n[rows$cell_base],
               treated_region = rows$treated_region, base_period = rows$base_period, treat_period = rows$treat_period,
               stringsAsFactors = FALSE)
  })
  do.call(rbind, tables)
}

predicted_outcome <- function(first, cell, target) {

  # The outcome that the regression of each cell predicts at the covariate means of the cell
  # `target`: lambda_{j,t} + gamma_{j,t}' xbar_{r,t}
  first$lambda_df$lambda[cell] +
    rowSums(first$fit$slopes[cell, , drop = FALSE] * first$fit$xbar[target, , drop = FALSE])
}

integrated_trends_data <- function(first, comparisons, date_label) {

  # The data of the integrated parallel trends plot of Karim & Webb (2025, eqs. 36-38).
  # `first` holds the intercept lambda_{j,t}, the covariate slopes gamma_{j,t} and
  # the covariate means xbar_{j,t} from the regression of the outcome on the covariates in
  # every region-period cell (eq. 36; the first stage under ccc = "int").
  # For every treated region r and every period t that has a preceding period t-1, the change
  # in the predicted outcome of region j, evaluated at the covariate means of r in period t, is
  #   delta_{j -> r,t} = (lambda_{j,t} + gamma_{j,t}' xbar_{r,t}) - (lambda_{j,t-1} + gamma_{j,t-1}' xbar_{r,t})
  # for j = r (eq. 37) and for each control region j of r in t (eq. 38). These are the
  # integrated long differences of didint() under ccc = "int" (eqs. 46-47), taken from one
  # period to the next instead of from the period before treatment.
  # Returns one row per (treated region, region, period) for which both cells of the region and
  # the cell (r,t) of the treated region are observed, with n = n_{j,t} + n_{j,t-1}, the
  # observations behind the change.
  rows <- comparisons[with(comparisons, !is.na(target) & !is.na(cell) & !is.na(cell_previous)), ]
  data.frame(region = rows$region, time = date_label(rows$t), period = rows$period,
             delta = predicted_outcome(first, rows$cell, rows$target) - predicted_outcome(first, rows$cell_previous, rows$target),
             n = first$fit$n[rows$cell] + first$fit$n[rows$cell_previous], treated_region_covars = rows$treated_region,
             treat_period = rows$treat_period, stringsAsFactors = FALSE)
}

integrated_long_differences <- function(first, comparisons, date_label) {

  # The integrated long differences of didint() under ccc = "int" (Karim & Webb 2025, eqs.
  # 46-47), for every period instead of the treated periods only. For every treated region r,
  # with g - 1 the period before its treatment, and every other period t:
  #   delta_{j -> r,t} = (lambda_{j,t} + gamma_{j,t}' xbar_{r,t}) - (lambda_{j,g-1} + gamma_{j,g-1}' xbar_{r,t})
  # for j = r and for each control region j of r in t. For t at or after the treatment of r
  # these are the long differences behind ATT(r,t); for earlier t they are the same
  # comparison where no effect is expected.
  # Returns one row per (treated region, region, period) for which the region is observed in
  # both periods and the cell (r,t) of the treated region is observed, with
  # n = n_{j,t} + n_{j,g-1} (the weight of a control's long difference in didint()).
  rows <- comparisons[with(comparisons, period != base_period & !is.na(target) & !is.na(target_base) & !is.na(cell) &
                             !is.na(cell_base)), ]
  data.frame(region = rows$region, time = date_label(rows$t), period = rows$period,
             delta = predicted_outcome(first, rows$cell, rows$target) - predicted_outcome(first, rows$cell_base, rows$target),
             n = first$fit$n[rows$cell] + first$fit$n[rows$cell_base], treated_region_covars = rows$treated_region,
             base_period = rows$base_period, treat_period = rows$treat_period, stringsAsFactors = FALSE)
}


###########################################################################################
# Section 3: Event study data                                                             #
###########################################################################################

event_study_lambdas <- function(master_lambda, treated_regions, treatment_times, period_dates) {

  # The lambda of every treated region and period under every ccc option, with the period
  # relative to the region's treatment (`time_since_treatment`) and the number of observations
  # of the region in that period (`n`). The event study averages these.
  treated_rows <- master_lambda[master_lambda$region %in% treated_regions, ]
  treatment_period <- date_index(treatment_times, period_dates)[match(treated_rows$region, treated_regions)]
  data.frame(ccc = treated_rows$ccc, region = treated_rows$region,
             time_since_treatment = date_index(treated_rows$time, period_dates) - treatment_period,
             lambda = treated_rows$lambda, n = treated_rows$n, stringsAsFactors = FALSE)
}

event_study_data <- function(event_lambdas, weights, ci, hc) {

  # For each ccc option and each period relative to treatment: the mean of the treated
  # regions' lambdas (`y`), with its HC standard error and confidence interval from the
  # regression of those lambdas on a constant, and the number of regions behind it (`ngroup`).
  # With `weights`, a region is weighted by its share of the observations of the regions
  # observed at the same period relative to treatment; otherwise the regions count equally.
  # Rows are sorted by ccc option and period.
  key_columns <- c("ccc", "time_since_treatment")
  event_data <- unique(event_lambdas[key_columns])
  event_data <- event_data[order(event_data$ccc, event_data$time_since_treatment, method = "radix"), ]
  rownames(event_data) <- NULL
  group <- match(group_keys(event_lambdas, key_columns), group_keys(event_data, key_columns))
  estimates <- lapply(split(seq_along(group), group), function(rows) {
    ngroup <- length(rows)
    estimate <- final_regression_results(matrix(1, ngroup, 1), event_lambdas$lambda[rows],
                                         W = if (weights) event_lambdas$n[rows] else rep(1, ngroup), hc = hc)
    # a standard error needs at least two regions
    margin <- if (ngroup >= 2) stats::qt(1 - (1 - ci) / 2, ngroup - 1) * estimate$beta_hat_se else NA_real_
    data.frame(y = estimate$beta_hat, se = estimate$beta_hat_se, ci_lower = estimate$beta_hat - margin,
               ci_upper = estimate$beta_hat + margin, ngroup = ngroup)
  })
  cbind(event_data, do.call(rbind, unname(estimates)))
}
