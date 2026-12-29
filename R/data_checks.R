###########################################################################################
# data_checks.R: argument checks and data cleaning shared by didint() and didint_plot()   #
#                                                                                         #
#   Section 1: Checks of single arguments                                                 #
#   Section 2: Treatment assignment (gvar, treated_regions, treatment_times, policies)    #
#   Section 3: Columns, missing values and regions                                        #
#   Section 4: Dates                                                                      #
#   Section 5: Covariates                                                                 #
###########################################################################################


###########################################################################################
# Section 1: Checks of single arguments                                                   #
###########################################################################################

data_type_check <- function(data) {
  if (!is.data.frame(data)) {
    stop("'data' needs to be a data frame (a data.frame, a tibble or a data.table).", call. = FALSE)
  }
  if (nrow(data) == 0) {
    stop("The data have no rows.", call. = FALSE)
  }
}

check_flag <- function(value, name) {

  # A TRUE/FALSE argument
  if (!is.logical(value) || length(value) != 1 || is.na(value)) {
    stop("'", name, "' must be either TRUE or FALSE.", call. = FALSE)
  }
  value
}

check_column_name <- function(value, name) {

  # An argument that names one column of the data
  if (!is.character(value) || length(value) != 1 || is.na(value)) {
    stop("'", name, "' must be the name of a column, as a single string.", call. = FALSE)
  }
  value
}

hc_checks <- function(hc) {

  # The HC covariance estimator as one of "hc0", ..., "hc4", from a number or a string
  if (length(hc) != 1 || is.na(hc)) {
    stop("'hc' must be one of 0, 1, 2, 3, or 4.", call. = FALSE)
  }
  if (is.numeric(hc)) {
    hc <- round(hc)
    if (!(hc %in% 0:4)) {
      stop("'hc' must be one of 0, 1, 2, 3, or 4.", call. = FALSE)
    }
    hc <- paste0("hc", hc)
  }
  hc <- tolower(gsub("\\s", "", hc))
  options <- c("hc0", "hc1", "hc2", "hc3", "hc4")
  if (!(hc %in% options)) {
    stop("'hc' must be one of ", paste(options, collapse = ","), call. = FALSE)
  }
  hc
}

# Values in double quotes separated by commas, for messages
quoted_list <- function(values) paste0("\"", values, "\"", collapse = ", ")

check_option <- function(value, name, options) {

  # A string argument in lower case, after checking that it is one of the options
  if (is.character(value) && length(value) == 1 && !is.na(value)) {
    value <- tolower(value)
    if (value %in% options) {
      return(value)
    }
  }
  stop("'", name, "' must be one of ", quoted_list(options), call. = FALSE)
}

check_positive_integer <- function(value, name) {

  # A numeric argument rounded to an integer, which must be at least 1
  if (!is.numeric(value) || length(value) != 1 || !is.finite(value) || round(value) < 1) {
    stop("'", name, "' must be a positive integer.", call. = FALSE)
  }
  round(value)
}

check_seed <- function(seed) {

  # The seed as a whole number that set.seed() accepts
  seed <- check_positive_integer(seed, "seed")
  if (seed > .Machine$integer.max) {
    stop("'seed' must be a positive integer, no larger than ", .Machine$integer.max, ".", call. = FALSE)
  }
  seed
}

check_ri_kernel_cutoff <- function(ri_kernel_cutoff) {

  # The kernel smoothing cutoff as a non-negative integer; NULL or FALSE turn kernel
  # smoothing off (the same as 0)
  if (is.null(ri_kernel_cutoff) || isFALSE(ri_kernel_cutoff)) {
    return(0)
  }
  if (!is.numeric(ri_kernel_cutoff) || length(ri_kernel_cutoff) != 1 || is.na(ri_kernel_cutoff) ||
      round(ri_kernel_cutoff) < 0) {
    stop("'ri_kernel_cutoff' must be a non-negative integer, or NULL or FALSE to turn kernel smoothing off.",
         call. = FALSE)
  }
  round(ri_kernel_cutoff)
}

check_date_format <- function(date_format) {

  # The date format in lower case (as the date parsing and printing expect it), after checking
  # that it is a supported format or at least only made of years, months, days and separators.
  # NULL if none was given.
  if (is.null(date_format)) {
    return(NULL)
  }
  if (is.character(date_format) && length(date_format) == 1 && !is.na(date_format)) {
    date_format <- tolower(date_format)
    if (date_format %in% DATE_FORMATS || grepl("^[ymd/. -]+$", date_format)) {
      return(date_format)
    }
  }
  stop("'date_format' was not recognized. Try one of ", quoted_list(DATE_FORMATS), ".", call. = FALSE)
}

check_treated_regions <- function(treated_regions, treatment_times) {

  # `treated_regions` and `treatment_times` as vectors of the same length, with each region
  # listed once. A single treatment time applies to every treated region. `treated_regions`
  # may be NULL (didint_plot does not always need it).
  if (length(treatment_times) == 0) {
    stop("'treatment_times' must have at least one entry.", call. = FALSE)
  }
  if (is.null(treated_regions)) {
    return(list(treated_regions = NULL, treatment_times = treatment_times))
  }

  if (length(treatment_times) == 1 && length(treated_regions) > 1) {
    treatment_times <- rep(treatment_times, length(treated_regions))
  }
  if (length(treatment_times) != length(treated_regions)) {
    stop("'treatment_times' should either be the same length as the 'treated_regions' vector or of length 1.",
         call. = FALSE)
  }
  if (anyDuplicated(treated_regions)) {
    repeated <- unique(treated_regions[treated_regions %in% treated_regions[duplicated(treated_regions)]])
    stop("Each treated region can only have one treatment time, but the following regions are listed more than ",
         "once in 'treated_regions' (or have more than one value in the 'gvar' column): ",
         paste(region_string(repeated), collapse = ", "), ".", call. = FALSE)
  }
  list(treated_regions = treated_regions, treatment_times = treatment_times)
}

check_covariates <- function(covariates) {

  # The names of the covariates, NULL if there are none
  if (is.null(covariates) || length(covariates) == 0) {
    return(NULL)
  }
  if (!is.character(covariates) || anyNA(covariates)) {
    stop("'covariates' must be a character vector with the names of columns.", call. = FALSE)
  }
  unique(unname(covariates))
}

check_factor <- function(factor) {

  # The covariates to treat as categorical, from a character vector, from a formula such as
  # ~ educ + race, or from a list of these
  if (is.null(factor)) {
    return(NULL)
  }
  if (inherits(factor, "formula")) {
    return(all.vars(factor))
  }
  if (is.character(factor) && !anyNA(factor)) {
    return(unname(factor))
  }
  if (is.list(factor) && all(vapply(factor, function(x) is.character(x) || inherits(x, "formula"), NA))) {
    return(unique(unlist(lapply(factor, check_factor))))
  }
  stop("'factor' must be a character vector with the names of covariates, for example c(\"educ\", \"race\"), or a formula, ",
       "for example ~ educ + race.", call. = FALSE)
}

check_ref <- function(ref) {

  # The reference categories, one for each covariate, as a list named by covariate
  if (is.null(ref)) {
    return(NULL)
  }
  if (!(is.list(ref) || is.atomic(ref)) || is.null(names(ref)) || any(names(ref) == "")) {
    stop("'ref' must be a named list or a named character vector, for example c(industry = \"retail\").", call. = FALSE)
  }
  ref <- as.list(ref)
  single <- vapply(ref, function(category) is.atomic(category) && length(category) == 1 && !is.na(category), NA)
  if (!all(single)) {
    stop("'ref' must give one reference category for each covariate, but does not for '", names(ref)[!single][1], "'.",
         call. = FALSE)
  }
  ref
}

check_whole_years <- function(years, name) {

  # Numeric dates are years. A fractional one (such as 2003.75 for a quarter) is not rounded,
  # which could put the observation in the wrong year.
  fractional <- years[which(abs(years - round(years)) > 1e-6)]
  if (length(fractional) > 0) {
    stop("Found fractional years in ", name, " (such as ", number_string(fractional[1]),
         "). Use whole years, or dates (see the 'date_format' argument).", call. = FALSE)
  }
}

check_not_datetime <- function(x, name) {

  # Date-times (POSIXct, POSIXlt) are not dates: which day they fall on depends on the time zone
  if (inherits(x, "POSIXt")) {
    stop("Found date-times (", class(x)[1], ") in ", name, ". Convert them to dates with as.Date().", call. = FALSE)
  }
}

start_end_date_checks <- function(date_value, date_name, date_format) {

  # 'start_date' or 'end_date' as a Date, from a year, a string or a Date
  if (is.null(date_value)) {
    return(NULL)
  }
  check_not_datetime(date_value, paste0("'", date_name, "'"))
  date_value <- plain_column(date_value)
  if (length(date_value) != 1 || is.na(date_value)) {
    stop("'", date_name, "' must be a single date.", call. = FALSE)
  }
  if (is.infinite(date_value)) {
    stop("'", date_name, "' cannot be missing or infinite.", call. = FALSE)
  }
  if (inherits(date_value, "Date")) {
    return(date_value)
  }
  if (is.numeric(date_value)) {
    check_whole_years(date_value, paste0("'", date_name, "'"))
    date_value <- round(date_value)
    if (nchar(number_string(date_value)) != 4) {
      stop("If '", date_name, "' is a number it must be 4 digits long.", call. = FALSE)
    }
    return(year_date(date_value))
  }
  if (is.null(date_format)) {
    stop("If '", date_name, "' is entered as a string, please specify 'date_format'.", call. = FALSE)
  }
  parse_string_to_date_didint(date_value, date_format)
}

plain_column <- function(x) {

  # A column (or an argument) as a plain numeric, character or Date vector: factors as strings,
  # logicals as 0/1, Dates as whole days, and numbers without the attributes that some packages
  # add to them (such as the value labels of data read from Stata files)
  # (without the bit64 package, 64-bit integers would be read as other numbers)
  if (inherits(x, "integer64") && !isNamespaceLoaded("bit64")) {
    stop("The data have 64-bit integers (class integer64), which R can only read with the bit64 package. ",
         "Load it with library(bit64).", call. = FALSE)
  }
  if (is.factor(x)) {
    as.character(x)
  } else if (inherits(x, "Date")) {
    structure(floor(as.numeric(unclass(x))), class = "Date")
  } else if (is.numeric(x) || is.logical(x)) {
    as.numeric(x)
  } else if (is.character(x)) {
    as.vector(unclass(x))
  } else {
    x
  }
}

# Every kind of white space, as in trimws() (also the non-breaking space of web pages and Excel)
WHITESPACE <- "[\\h\\v]"

# Region names as plain values, without spaces before or after them
region_values <- function(x) {
  x <- plain_column(x)
  if (is.character(x)) trimws(x, whitespace = WHITESPACE) else x
}

# Numbers as strings without a decimal point or an exponent when they are whole ("100000", not
# "1e+05")
number_string <- function(x) {
  ifelse(is.finite(x) & x == round(x), format(x, scientific = FALSE, trim = TRUE, digits = 15), as.character(x))
}

# Region names as strings
region_string <- function(x) {
  if (is.numeric(x)) {
    values <- unique(x)
    vapply(values, number_string, "", USE.NAMES = FALSE)[match(x, values)]
  } else {
    as.character(x)
  }
}

# Keep some rows of a data frame, given as numbers or as a logical vector (faster than `[`, and
# the row names are always 1, 2, ...)
take_rows <- function(data, rows) {
  if (is.logical(rows)) {
    rows <- which(rows)
  }
  columns <- lapply(unclass(data), function(column) column[rows])
  attributes(columns) <- list(names = names(data), class = "data.frame", row.names = .set_row_names(length(rows)))
  columns
}


###########################################################################################
# Section 2: Treatment assignment (gvar, treated_regions, treatment_times, policies)      #
###########################################################################################

gvar_or_treatment_times <- function(gvar, treatment_times, treated_regions, data, region,
                                    event = FALSE, check = "estimate_didint") {

  # The treated regions and their treatment times, from the `gvar` column or from the
  # `treated_regions` and `treatment_times` arguments (one or the other)
  if (is.null(gvar)) {
    # treatment_times method being used
    if (is.null(treatment_times)) {
      stop("If 'gvar' is not specified, then 'treatment_times' must be specified!", call. = FALSE)
    }

    # Check treated_regions only when needed
    if (is.null(treated_regions) && (event || check == "estimate_didint")) {
      stop("If 'gvar' is not specified, then 'treated_regions' must also be specified!", call. = FALSE)
    }
    if (is.list(treated_regions) || (is.list(treatment_times) && !inherits(treatment_times, "POSIXt"))) {
      stop("'treated_regions' and 'treatment_times' must be vectors, not lists.", call. = FALSE)
    }
    if (!is.null(treated_regions)) {
      treated_regions <- region_values(treated_regions)
      if (any(is.na(treated_regions) | is.infinite(treated_regions))) {
        stop("'treated_regions' cannot contain missing or infinite values.", call. = FALSE)
      }
    }
    check_not_datetime(treatment_times, "'treatment_times'")
    return(list(treated_regions = treated_regions, treatment_times = plain_column(treatment_times)))
  }

  # gvar method is being used: a region is treated if its gvar is not missing and not 0 (an
  # infinite one counts as missing)
  if (!is.null(treatment_times) || !is.null(treated_regions)) {
    stop("If 'gvar' is specified, do not specify 'treatment_times' and 'treated_regions'!", call. = FALSE)
  }
  missing_cols <- setdiff(c(region, gvar), names(data))
  if (length(missing_cols) > 0) {
    stop("The following columns could not be found in the data ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  regions <- region_values(data[[region]])
  check_not_datetime(data[[gvar]], "the 'gvar' column")
  times <- plain_column(data[[gvar]])
  infinite <- is.infinite(times)
  if (any(infinite)) {
    warning("Found infinite values in the 'gvar' column. They are treated as missing: those regions count as never treated.",
            call. = FALSE)
  }
  never_treated <- if (is.numeric(times)) times == 0 else if (is.character(times)) is_blank(times) | times %in% c("0", "0.0") else FALSE
  mask <- !is.na(regions) & !is_blank(regions) & !is.na(times) & !infinite & !never_treated
  if (!any(mask)) {
    stop("No treated regions were found: every value of the 'gvar' column is missing or 0.", call. = FALSE)
  }
  regions <- regions[mask]
  times <- times[mask]
  first <- !duplicated(data.frame(regions, times))
  list(treated_regions = regions[first], treatment_times = times[first])
}

# Policy label of every treated region when neither `pvar` nor `treated_policies` is given
DEFAULT_POLICY <- "1"

normalize_policy_label <- function(value) {

  # Policy labels as strings, or NA for "no policy": missing, 0, "0" or ""
  value <- plain_column(value)
  label <- if (is.numeric(value)) region_string(value) else trimws(as.character(value), whitespace = WHITESPACE)
  label[is.na(value) | label %in% c("", "0", "0.0")] <- NA
  label
}

policy_assignments <- function(pvar, treated_policies, treated_regions, gvar, data, region) {

  # Policy of each treated region, as a vector named by the regions (as strings). Mirrors gvar /
  # treatment_times: `pvar` names a column holding each region's policy, `treated_policies`
  # gives one policy per element of `treated_regions`; use one or the other. Without either,
  # every treated region has the same policy.
  region_names <- region_string(treated_regions)
  if (!is.null(pvar) && !is.null(treated_policies)) {
    stop("Specify either 'pvar' or 'treated_policies', not both!", call. = FALSE)
  }
  if (is.null(pvar) && is.null(treated_policies)) {
    return(structure(rep(DEFAULT_POLICY, length(region_names)), names = region_names))
  }

  if (!is.null(treated_policies)) {
    if (!is.null(gvar)) {
      stop("'treated_policies' is matched to 'treated_regions' by position, so it cannot be used with 'gvar'. ",
           "Use 'pvar' instead.", call. = FALSE)
    }
    if (length(treated_policies) == 1 && length(region_names) > 1) {
      treated_policies <- rep(treated_policies, length(region_names))
    }
    if (length(treated_policies) != length(region_names)) {
      stop("'treated_policies' should either be the same length as the 'treated_regions' vector or of length 1.",
           call. = FALSE)
    }
    labels <- normalize_policy_label(treated_policies)
    if (anyNA(labels)) {
      stop("Every treated region needs a policy: 'treated_policies' cannot contain missing, 0, \"0\" or \"\".",
           call. = FALSE)
    }
    return(structure(labels, names = region_names))
  }

  # pvar: the policy must be constant within a region and present for every treated region
  if (!(pvar %in% names(data))) {
    stop("The 'pvar' column ", pvar, " could not be found in the data.", call. = FALSE)
  }
  if (!(region %in% names(data))) {
    stop("The following columns could not be found in the data ", region, call. = FALSE)
  }
  region_column <- region_values(data[[region]])
  policy_column <- data[[pvar]]
  assignments <- vapply(seq_along(treated_regions), function(i) {
    rows <- which(region_column == treated_regions[i])
    if (length(rows) == 0) {
      return(NA_character_)    # not in the data: ignored, with a warning (validate_treated_regions)
    }
    labels <- unique(normalize_policy_label(policy_column[rows]))
    labels <- labels[!is.na(labels)]
    if (length(labels) == 0) {
      stop("No policy found in the 'pvar' column ", pvar, " for treated region ", region_names[i], ".", call. = FALSE)
    } else if (length(labels) > 1) {
      stop("The 'pvar' column ", pvar, " is not constant within region ", region_names[i], ": found ",
           paste(labels, collapse = ", "), ".", call. = FALSE)
    }
    labels
  }, "")
  structure(assignments, names = region_names)
}

validate_treated_regions <- function(treated_regions, treatment_times, data_copy) {

  # Drop, with a warning, the treated regions that are not in the data
  regions <- unique(data_copy$region_71X9yTx)
  missing_regions <- setdiff(treated_regions, regions)
  if (length(missing_regions) > 0) {
    warning("The following 'treated_regions' could not be found in the data ",
            paste(region_string(missing_regions), collapse = ", "), ".\nOnly found the following regions ",
            paste(region_string(regions), collapse = ", "), call. = FALSE)
    keep_mask <- !(treated_regions %in% missing_regions)
    treated_regions <- treated_regions[keep_mask]
    treatment_times <- treatment_times[keep_mask]
    if (length(treated_regions) == 0) {
      stop("No valid 'treated_regions' were found in the data.", call. = FALSE)
    }
  }
  list(treated_regions = treated_regions, treatment_times = treatment_times)
}

drop_treated_regions_without_window <- function(data_copy, treated_regions, treatment_times) {

  # Under common adoption, drop the treated regions that are not observed both before their
  # treatment time and from it on: they say nothing about the change at treatment
  keep <- vapply(seq_along(treated_regions), function(i) {
    region_dates <- data_copy$time_71X9yTx[data_copy$region_71X9yTx == treated_regions[i]]
    min(region_dates) < treatment_times[i] && treatment_times[i] <= max(region_dates)
  }, NA)
  if (!all(keep)) {
    warning("The following treated regions are not observed both before and from their treatment time. They are left out of ",
            "the analysis: ", paste(region_string(treated_regions[!keep]), collapse = ", "), call. = FALSE)
    data_copy <- take_rows(data_copy, !(data_copy$region_71X9yTx %in% treated_regions[!keep]))
    treated_regions <- treated_regions[keep]
    treatment_times <- treatment_times[keep]
  }
  list(data_copy = data_copy, treated_regions = treated_regions, treatment_times = treatment_times)
}

drop_unused_treated_regions <- function(data_copy, treated_regions, treatment_times, match_to_these_dates,
                                        use_pre_controls, hint = "") {

  # Under staggered adoption, drop the treated regions that enter no estimate: no ATT(r,t) can
  # be computed for them (for example because they are not observed in the period before their
  # treatment) and they are not a control for another cohort either. They are left out of the
  # first stage and of the inference as well. `hint` is added to the warning (see start_date_hint).

  # observed[i, p]: does region i have observations in period p?
  regions <- unique(data_copy$region_71X9yTx)
  n_periods <- length(match_to_these_dates)
  observed <- matrix(FALSE, length(regions), n_periods)
  observed[cbind(match(data_copy$region_71X9yTx, regions), date_index(data_copy$time_71X9yTx, match_to_these_dates))] <- TRUE

  # Treatment period of every region (0 without one)
  treated_from <- rep(0, length(regions))
  treated_from[match(treated_regions, regions)] <- date_index(treatment_times, match_to_these_dates)

  # Regions with an ATT(r,t), and the controls of those ATT(r,t)'s
  has_att <- is_control <- rep(FALSE, length(regions))
  for (g in unique(treated_from[treated_from > 0])) {
    for (t in g:n_periods) {
      both_periods <- observed[, g - 1] & observed[, t]
      treated <- both_periods & treated_from == g
      controls <- both_periods & (treated_from == 0 | (use_pre_controls & treated_from > t))
      if (any(treated) && any(controls)) {
        has_att <- has_att | treated
        is_control <- is_control | controls
      }
    }
  }

  # (without any ATT the error comes with the long differences)
  unused <- regions[treated_from > 0 & !has_att & !is_control]
  if (any(has_att) && length(unused) > 0) {
    keep <- !(treated_regions %in% unused)
    warning("No ATT can be computed for the following treated regions, because there are no observations of them (or of ",
            "any control region) in the period before their treatment and in a period from their treatment on. They are ",
            "left out of the analysis: ", paste(region_string(treated_regions[!keep]), collapse = ", "), hint, call. = FALSE)
    data_copy <- take_rows(data_copy, !(data_copy$region_71X9yTx %in% unused))
    treated_regions <- treated_regions[keep]
    treatment_times <- treatment_times[keep]
  }
  list(data_copy = data_copy, treated_regions = treated_regions, treatment_times = treatment_times)
}


###########################################################################################
# Section 3: Columns, missing values and regions                                          #
###########################################################################################

working_data <- function(data, outcome, region, time, covariates) {

  # A copy of the columns that the analysis uses, as plain vectors (see plain_column). The
  # caller's data is not changed. Columns that do not exist are reported by validate_data.
  columns <- intersect(unique(c(outcome, region, time, covariates)), names(data))
  data_copy <- lapply(columns, function(column) {
    values <- data[[column]]
    if (is.list(values) && !inherits(values, "POSIXt")) {
      stop("The column '", column, "' is a list. It must be a vector of numbers, strings or dates, or a factor.",
           call. = FALSE)
    }
    if (NCOL(values) > 1) {
      stop("The column '", column, "' is a matrix with several columns. Make each of them a column of the data.",
           call. = FALSE)
    }
    # (a covariate that is a factor stays one: its levels give the order of the categories)
    if (is.factor(values) && !(column %in% c(outcome, region, time))) {
      # NA as a level (see addNA) is a missing value like any other
      if (anyNA(levels(values))) base::factor(values, levels = levels(values)[!is.na(levels(values))]) else values
    } else if (column == region) {
      region_values(values)
    } else {
      plain_column(values)
    }
  })
  attributes(data_copy) <- list(names = columns, class = "data.frame", row.names = .set_row_names(nrow(data)))
  data_copy
}

validate_data <- function(data_copy, outcome, region, time, covariates, treatment_times, date_format,
                          warn_missing_covariates = TRUE) {

  # Ensure the specified outcome, region, and time columns exist in the data
  required <- c(outcome, region, time)
  missing_cols <- required[!(required %in% names(data_copy))]
  if (length(missing_cols) > 0) {
    stop("The following columns could not be found in the data ", paste(missing_cols, collapse = ", "), call. = FALSE)
  }

  # Ensure the outcome variable is a numeric variable and create outcome column
  if (!is.numeric(data_copy[[outcome]])) {
    stop("Column '", outcome, "' must be numeric, but found ", class(data_copy[[outcome]])[1], call. = FALSE)
  }
  data_copy$outcome_71X9yTx <- data_copy[[outcome]]
  check_not_datetime(data_copy[[time]], "the 'time' column")
  data_copy <- infinite_to_missing(data_copy, "outcome_71X9yTx", "'outcome'")
  data_copy <- infinite_to_missing(data_copy, time, "'time'")
  data_copy <- blank_to_missing(data_copy, region, "'region'")
  data_copy <- blank_to_missing(data_copy, time, "'time'")

  # Check that the specified covariates exist
  if (!is.null(covariates)) {
    missing_cov <- covariates[!(covariates %in% names(data_copy))]
    if (length(missing_cov) > 0) {
      stop("The following covariates could not be found in the data ", paste(missing_cov, collapse = ", "),
           call. = FALSE)
    }
    for (cov in covariates) {
      data_copy <- infinite_to_missing(data_copy, cov, paste0("'", cov, "'"))
      data_copy <- blank_to_missing(data_copy, cov, paste0("'", cov, "'"))
    }
  } else if (warn_missing_covariates) {
    warning("No covariates specified!", call. = FALSE)
  }

  # Ensure that treatment_times, if a number, are all 4 digit entries
  if (any(is.na(treatment_times) | is.infinite(treatment_times))) {
    stop("'treatment_times' cannot contain missing or infinite values.", call. = FALSE)
  }
  treatment_times_numeric <- is.numeric(treatment_times)
  if (treatment_times_numeric) {
    check_whole_years(treatment_times, "the treatment times")
    treatment_times <- round(treatment_times)
    if (!is.null(date_format) && date_format != "yyyy") {
      stop("If 'treatment_times' are entered as a number, the 'date_format' must be \"yyyy\".", call. = FALSE)
    }
    unique_lengths <- unique(nchar(region_string(treatment_times)))
    if (length(unique_lengths) > 1) {
      stop("Detected multiple unique date_formats in 'treatment_times'.", call. = FALSE)
    }
    if (length(unique_lengths) == 1 && unique_lengths != 4) {
      stop("If 'treatment_times' are entered as numbers, they must all be 4 digits long in 'yyyy' date_format. ",
           "'treatment_times' found are ", paste(region_string(treatment_times), collapse = ", "), call. = FALSE)
    }
    treatment_times <- year_date(treatment_times)
  }

  # A numeric time column must hold 4 digit years
  time_column_numeric <- is.numeric(data_copy[[time]])
  if (time_column_numeric) {
    check_whole_years(data_copy[[time]], "the 'time' column")
    data_copy[[time]] <- round(data_copy[[time]])
    unique_times <- unique(data_copy[[time]])
    unique_time_lengths <- unique(nchar(region_string(unique_times[!is.na(unique_times)])))
    if (length(unique_time_lengths) != 1 || unique_time_lengths[1] != 4) {
      stop("The 'time' column was found to be numeric but consisting of values of ambiguous date formatting ",
           "(i.e. not consistent 4 digit entries.\nFound entries of the following lengths ",
           paste(unique_time_lengths, collapse = ", "), call. = FALSE)
    }
  }

  if (xor(time_column_numeric, treatment_times_numeric)) {
    stop("If 'time' column is numeric or 'treatment_times' is numeric, then both must be numeric.", call. = FALSE)
  }

  list(data_copy = data_copy, treatment_times = treatment_times)
}

infinite_to_missing <- function(data_copy, column, label) {

  # Infinite values (the result of log(0) or of a division by zero) become missing, with a warning
  infinite <- is.infinite(data_copy[[column]])
  if (any(infinite)) {
    warning("Found infinite values in the ", label, " column (they can come from a division by zero or from log(0)). ",
            "Treating them as missing.", call. = FALSE)
    data_copy[[column]][infinite] <- NA
  }
  data_copy
}

# Text that is empty or has only spaces
is_blank <- function(x) if (is.character(x)) !is.na(x) & trimws(x, whitespace = WHITESPACE) == "" else rep(FALSE, length(x))

blank_to_missing <- function(data_copy, column, label) {

  # Text that is empty or has only spaces is not a category, a region or a date but missing, with a warning
  values <- data_copy[[column]]
  if (is.character(values) || is.factor(values)) {
    blank <- is_blank(as.character(values))
    if (any(blank)) {
      warning("Found blank text in the ", label, " column. Treating it as missing.", call. = FALSE)
      data_copy[[column]][blank] <- NA
    }
  }
  data_copy
}

drop_missing_rows <- function(data_copy, column, label) {

  # Drop the rows where `column` is missing (NA or NaN), with a warning that names the column
  # as `label`
  is_missing <- is.na(data_copy[[column]])
  if (any(is_missing)) {
    warning("Found missing values in the ", label, " column. Dropping those rows.", call. = FALSE)
    data_copy <- take_rows(data_copy, !is_missing)
  }
  data_copy
}

check_missing_vals <- function(data_copy, region, time, covariates) {

  # Drop the rows with a missing outcome, region, time or covariate
  data_copy <- drop_missing_rows(data_copy, "outcome_71X9yTx", "'outcome'")
  data_copy <- drop_missing_rows(data_copy, region, "'region'")
  data_copy <- drop_missing_rows(data_copy, time, "'time'")
  for (cov in covariates) {
    data_copy <- drop_missing_rows(data_copy, cov, paste0("'", cov, "'"))
  }
  if (nrow(data_copy) == 0) {
    stop("No observations are left after dropping those with missing values.", call. = FALSE)
  }
  data_copy
}

validate_region_types <- function(treated_regions, data_copy, region) {

  # Validate that treated_regions and the region column have compatible types.
  # Both must be either numeric or string types.
  both <- function(is_type) is_type(treated_regions) && is_type(data_copy[[region]])
  if (!both(is.numeric) && !both(is.character)) {
    stop("'treated_regions' and the 'region' column (", region, ") must both be numerical or both be strings.\n",
         "Instead, found 'treated_regions' ", class(treated_regions)[1], " and '", region, "' ",
         class(data_copy[[region]])[1], ".", call. = FALSE)
  }
}

validate_string_treated_regions <- function(data_copy, treated_regions = NULL) {

  # Convert the regions (and the treated regions) to strings
  data_copy$region_71X9yTx <- region_string(data_copy$region_71X9yTx)
  if (is.null(treated_regions)) {
    return(list(data_copy = data_copy, treated_regions = NULL))
  }
  treated_regions <- region_string(treated_regions)
  check_regions <- unique(data_copy$region_71X9yTx)
  missing_regions <- setdiff(treated_regions, check_regions)
  if (length(missing_regions) > 0) {
    stop("The regions ", quoted_list(missing_regions), " could not be found among the regions in the data ",
         quoted_list(check_regions), call. = FALSE)
  }
  list(data_copy = data_copy, treated_regions = treated_regions)
}


###########################################################################################
# Section 4: Dates                                                                        #
###########################################################################################

get_sep_info <- function(dates) {

  # Positions and types of the separators (/ or -) in date strings, each as one string per date
  found <- gregexpr("[/-]", dates)
  separators <- regmatches(dates, found)
  list(positions = vapply(found, paste, "", collapse = " "),
       types = vapply(separators, function(s) paste(unique(s), collapse = " "), ""),
       n_types = vapply(separators, function(s) length(unique(s)), 0L))
}

check_date_strings <- function(dates, name) {

  # Check that every date string has the separators of the first one, in the same positions
  distinct <- unique(dates)
  info <- get_sep_info(distinct)
  if (info$n_types[1] > 1) {
    stop("First date in ", name, " uses mixed separators: - and /.", call. = FALSE)
  }
  wrong <- which(info$positions != info$positions[1] | info$n_types > 1 | info$types != info$types[1])
  if (length(wrong) == 0) {
    return(invisible(NULL))
  }
  date <- distinct[wrong[1]]
  i <- match(date, dates)
  if (info$positions[wrong[1]] != info$positions[1]) {
    stop(i, " Separator positions differs from the first date in ", name, " in date entry ", i, " ", date, call. = FALSE)
  }
  if (info$n_types[wrong[1]] > 1) {
    stop(i, " Date found in ", name, " (entry ", i, ") which uses multiple separator types ", date, call. = FALSE)
  }
  stop(i, " Date found in ", name, " (entry ", i, " ", date, ") which uses different separator types from first date.",
       call. = FALSE)
}

check_year_month_strings <- function(dates, name) {

  # Dates in the format "yyyym00" have one or two digits for the month, so their lengths differ
  wrong <- dates[!grepl("^[0-9]{4}[mM][0-9]{1,2}$", dates)]
  if (length(wrong) > 0) {
    stop("With date_format = \"yyyym00\" every date must look like 2001m9 or 2001m12, but found ", wrong[1], " in ", name,
         ".", call. = FALSE)
  }
}

validate_and_convert_dates <- function(data_copy, time, treatment_times, date_format, freq, start_date, end_date) {

  # Validate date formats in time column and treatment_times, convert to Date objects,
  # validate freq argument, and filter data by date range.
  time_column <- data_copy[[time]]
  distinct_times <- unique(time_column)
  time_is_string <- is.character(time_column)
  treatment_is_string <- is.character(treatment_times)

  # Check that time column entries are all in the same date format
  year_month <- identical(date_format, "yyyym00")
  if (time_is_string && year_month) {
    check_year_month_strings(distinct_times, "the 'time' column")
  } else if (time_is_string || is.numeric(time_column)) {
    if (length(unique(nchar(region_string(distinct_times)))) != 1) {
      stop("Dates in the 'time' column are not all the same length!", call. = FALSE)
    }
  }
  if (time_is_string) {
    check_date_strings(time_column, "'time' column")
  }

  # Check that treatment_times, if strings, are entered in the same date format
  if (treatment_is_string) {
    check_date_strings(treatment_times, "'treatment_times'")
    if (year_month) {
      check_year_month_strings(treatment_times, "'treatment_times'")
    }
  }

  # Check that time column and treatment_times have the same date format if they are both strings
  if (time_is_string && treatment_is_string) {
    if (nchar(treatment_times[1]) != nchar(time_column[1]) && !year_month) {
      stop("'treatment_times' and 'time' column were found to have date strings with different lengths.",
           call. = FALSE)
    }
    info <- get_sep_info(c(time_column[1], treatment_times[1]))
    if (info$positions[1] != info$positions[2]) {
      stop("'treatment_times' and 'time' column have different separator positions.", call. = FALSE)
    }
    if (info$types[1] != info$types[2]) {
      stop("'treatment_times' and 'time' column have different separator types.", call. = FALSE)
    }
  }

  # Make sure the time column is a Date object
  if (is.numeric(time_column)) {
    dates <- year_date(distinct_times)
  } else if (time_is_string) {
    if (is.null(date_format)) {
      stop("If 'time' column is a string column, must specify the 'date_format' argument.", call. = FALSE)
    }
    dates <- parse_string_to_date_didint(distinct_times, date_format)
  } else if (inherits(time_column, "Date")) {
    dates <- distinct_times
  } else {
    stop("'time' column must be a string, Date, or numeric column.", call. = FALSE)
  }
  data_copy$time_71X9yTx <- dates[match(time_column, distinct_times)]

  # Convert treatment_times to Date objects
  if (!inherits(treatment_times, "Date")) {
    if (is.null(date_format)) {
      stop("If 'treatment_times' are entered as strings, please specify 'date_format'.", call. = FALSE)
    }
    treatment_times <- parse_string_to_date_didint(treatment_times, date_format)
  }
  # Check freq args
  if (!is.null(freq)) {
    freq_options <- c("week", "weeks", "weekly", "day", "days", "daily", "month", "months", "monthly", "year", "years",
                      "yearly")
    freq <- tolower(freq)
    if (length(freq) != 1 || !(freq %in% freq_options)) {
      stop("'freq' was not set to a valid option. Try one of ", quoted_list(freq_options), call. = FALSE)
    }
  }

  # Keep the data between start_date and end_date (by default, the first and last dates in the data).
  # all_times holds the dates that are kept: the others do not affect the length of the periods.
  all_times <- sort(unique(dates))
  if (is.null(start_date)) {
    start_date <- min(all_times)
  }
  if (is.null(end_date)) {
    end_date <- max(all_times)
  }
  inside <- data_copy$time_71X9yTx >= start_date & data_copy$time_71X9yTx <= end_date
  if (!any(inside)) {
    stop("After filtering by 'start_date' and 'end_date' found only 0 rows of data!", call. = FALSE)
  }
  if (!all(inside)) {
    data_copy <- take_rows(data_copy, inside)
    all_times <- all_times[all_times >= start_date & all_times <= end_date]
  }

  list(data_copy = data_copy, treatment_times = treatment_times, start_date = start_date, end_date = end_date,
       all_times = all_times, freq = freq)
}


###########################################################################################
# Section 5: Covariates                                                                   #
###########################################################################################

process_covariates <- function(covariates, data_copy, ref, factor = NULL) {

  # Convert categorical covariates into numeric dummy variable columns, one per category other
  # than the reference category (`ref`, or the first category). Columns of strings and factors
  # are categorical, and so are the numeric columns named in `factor`. The categories are in the
  # order of the levels of a factor and sorted otherwise, so that the order of the dummies,
  # which decides which one is dropped when they are collinear, does not depend on the order of
  # the rows (nor on the locale, with method = "radix").
  # A covariate with a single category is left out, with a warning. A dummy whose name is that
  # of another covariate gets an underscore after its name. A name in `factor` that is not a
  # covariate is ignored, with a warning.
  # Returns the data, the names of the covariate columns to use, and the covariates without
  # those left out.
  covariates_to_include <- single_category <- character(0)
  is_text <- function(cov) is.character(data_copy[[cov]]) || is.factor(data_copy[[cov]])
  is_categorical <- function(cov) is_text(cov) || (cov %in% factor && is.numeric(data_copy[[cov]]))
  for (name in unique(factor)) {
    if (!(name %in% covariates)) {
      warning("'factor' contains '", name, "', which is not one of the 'covariates'. It is ignored.", call. = FALSE)
    }
  }
  for (name in sort(as.character(unique(names(ref))), method = "radix")) {
    if (!(name %in% covariates)) {
      stop("'ref' gives a reference category for '", name, "', which is not one of the 'covariates'.", call. = FALSE)
    } else if (!is_categorical(name)) {
      stop("'ref' gives a reference category for '", name, "', which is not a categorical covariate.", call. = FALSE)
    }
  }
  dummy_name <- function(name) {
    while (name %in% c(covariates, covariates_to_include)) {
      name <- paste0(name, "_")
    }
    name
  }
  for (cov in covariates) {
    column <- data_copy[[cov]]
    if (is_categorical(cov)) {
      if (is.factor(column)) {
        categories <- intersect(levels(column), unique(as.character(column)))
        column <- as.character(column)
      } else {
        categories <- sort(unique(column), method = "radix")
      }
      labels <- category_label(categories)
      if (length(categories) < 2) {
        single_category <- c(single_category, cov)
        next
      }

      reference <- 1
      if (cov %in% names(ref)) {
        refcat <- category_label(plain_column(ref[[cov]]))
        reference <- match(refcat, labels)
        if (is.na(reference)) {
          stop("Reference category '", refcat, "' not found in column '", cov, "'.", call. = FALSE)
        }
      }

      if (length(categories) > 2) {
        for (i in seq_along(categories)[-reference]) {
          newcol <- dummy_name(paste0(cov, "_", labels[i]))
          data_copy[[newcol]] <- as.numeric(column == categories[i])
          covariates_to_include <- c(covariates_to_include, newcol)
        }
      } else {
        # One dummy for the non-reference category
        newcol <- dummy_name(paste0(cov, "_not_", labels[reference]))
        data_copy[[newcol]] <- as.numeric(column != categories[reference])
        covariates_to_include <- c(covariates_to_include, newcol)
      }
    } else if (is.numeric(column)) {
      covariates_to_include <- c(covariates_to_include, cov)
    } else {
      stop(cov, " column was found to be (", class(column)[1], ") neither numeric nor a string or factor!",
           call. = FALSE)
    }
  }
  if (length(single_category) > 0) {
    warning("The following covariates have only one category and are left out: ",
            paste(single_category, collapse = ", "), call. = FALSE)
  }
  list(data_copy = data_copy, covariates_to_include = covariates_to_include,
       covariates = covariates[!(covariates %in% single_category)])
}

# Categories as strings
category_label <- function(x) region_string(x)
