###########################################################################################
# date_helpers.R: parsing dates and matching them to periods                              #
#                                                                                         #
#   Section 1: Converting between strings and dates                                       #
#   Section 2: The period grid and the matching of dates to periods                       #
###########################################################################################


###########################################################################################
# Section 1: Converting between strings and dates                                         #
###########################################################################################

# Date formats that the 'date_format' argument accepts. The last two are how Stata prints dates
# as strings, for example 25dec1991 and 1991m12.
DATE_FORMATS <- c("yyyy/mm/dd", "yyyy-mm-dd", "yyyymmdd", "yyyy/dd/mm", "yyyy-dd-mm",
                  "yyyyddmm", "dd/mm/yyyy", "dd-mm-yyyy", "ddmmyyyy", "mm/dd/yyyy",
                  "mm-dd-yyyy", "mmddyyyy", "mm/yyyy", "mm-yyyy", "mmyyyy", "yyyy",
                  "ddmonyyyy", "yyyym00")

MONTH_ABBREVIATIONS <- c("jan", "feb", "mar", "apr", "may", "jun", "jul", "aug", "sep", "oct", "nov", "dec")

make_date <- function(year, month, day) {

  # Dates from numbers; NA for a combination that is not a date
  as.Date(ISOdate(year, month, day))
}

# The first day of a year
year_date <- function(year) make_date(year, 1, 1)

parse_string_to_date_didint <- function(date, date_format) {

  # Convert strings to dates according to the specified date_format
  if (!(date_format %in% DATE_FORMATS)) {
    stop("Please specify a date_format listed here ", quoted_list(DATE_FORMATS), ".", call. = FALSE)
  }

  # The pattern of the format, and the order of the year, month and day in it
  if (date_format == "ddmonyyyy") {
    # Formats such as 25dec1991, which is what dates sometimes look like when converting to
    # strings in Stata
    pattern <- "^(\\d{2})([a-z]{3})(\\d+)$"
    parts <- c("d", "m", "y")
  } else if (date_format == "yyyym00") {
    # Another common Stata formatting of dates when converted to strings
    pattern <- "^(\\d+)m(\\d+)$"
    parts <- c("y", "m")
  } else {
    runs <- regmatches(date_format, gregexpr("y+|m+|d+", date_format))[[1]]
    parts <- substr(runs, 1, 1)
    has_separator <- grepl("[/-]", date_format)
    pattern <- date_format
    for (run in runs) {
      pattern <- sub(run, if (has_separator) "(\\\\d+)" else paste0("(\\\\d{", nchar(run), "})"), pattern)
    }
    pattern <- paste0("^", pattern, "$")
  }

  # Each distinct string is parsed once
  distinct <- unique(date)
  matched <- regmatches(tolower(distinct), regexec(pattern, tolower(distinct)))
  output <- structure(rep(NA_real_, length(distinct)), class = "Date")
  found <- lengths(matched) > 0
  if (any(found)) {
    pieces <- do.call(rbind, matched[found])[, -1, drop = FALSE]
    colnames(pieces) <- parts
    month <- if (date_format == "ddmonyyyy") match(pieces[, "m"], MONTH_ABBREVIATIONS) else
      if ("m" %in% parts) as.numeric(pieces[, "m"]) else 1
    day <- if ("d" %in% parts) as.numeric(pieces[, "d"]) else 1
    output[found] <- make_date(as.numeric(pieces[, "y"]), month, day)
  }
  if (anyNA(output)) {
    stop("Unable to parse the date \"", distinct[is.na(output)][1], "\" with date_format = \"", date_format, "\".",
         call. = FALSE)
  }
  output[match(date, distinct)]
}

parse_date_to_string_didint <- function(date, date_format) {

  # Dates as strings in any of the formats above, including the Stata formats (e.g. 25dec2020
  # or 2020m12)
  if (length(date) == 0) {
    return(character(0))
  }
  parts <- as.POSIXlt(date)
  year <- sprintf("%04d", as.integer(parts$year + 1900))
  month <- as.integer(parts$mon + 1)
  day <- as.integer(parts$mday)
  if (date_format == "ddmonyyyy") {
    return(paste0(sprintf("%02d", day), MONTH_ABBREVIATIONS[month], year))
  } else if (date_format == "yyyym00") {
    return(paste0(year, "m", month))
  }
  # Every run of y, m or d is replaced by the number, padded to the length of the run
  tokens <- regmatches(date_format, gregexpr("y+|m+|d+|[^ymd]+", date_format))[[1]]
  pieces <- lapply(tokens, function(token) {
    width <- nchar(token)
    switch(substr(token, 1, 1),
           y = if (width >= 4) formatC(year, width = width, flag = "0") else substr(year, 5 - width, 4),
           m = formatC(month, width = width, flag = "0", format = "d"),
           d = formatC(day, width = width, flag = "0", format = "d"),
           token)
  })
  do.call(paste0, pieces)
}


###########################################################################################
# Section 2: The period grid and the matching of dates to periods                         #
#                                                                                         #
# The analysis runs on a grid of evenly spaced periods from start_date to end_date. Each  #
# observation is matched to the latest grid date at or before its own date, except that   #
# an observation at or after a treatment time that falls between two grid dates is        #
# matched to the later one. Treatment times are matched to the first grid date at or      #
# after them.                                                                             #
###########################################################################################

# Position of dates in a vector of dates (the number of a period on the grid)
date_index <- function(date, dates) match(as.numeric(date), as.numeric(dates))

# A period length: a number of years, months, weeks or days
new_period <- function(value, unit) list(value = value, unit = unit)

period_string <- function(period) {
  paste0(number_string(period$value), " ", period$unit, if (period$value == 1) "" else "s")
}

is_month_end <- function(date) as.POSIXlt(date + 1)$mday == 1

period_grid <- function(start_date, period, end_date, month_ends = FALSE) {

  # start_date, start_date + 1 period, start_date + 2 periods, ... up to end_date. A step of
  # months or years that lands on a day that the month does not have goes to its last day.
  # With `month_ends` (every date in the data is the last day of a month) steps of months or
  # years always go to the last day: 30 June plus six months is 30 December, which would leave
  # 31 December to the next period.
  if (period$unit %in% c("day", "week")) {
    step <- period$value * if (period$unit == "week") 7 else 1
    return(start_date + seq(0, by = step, length.out = floor(as.numeric(end_date - start_date) / step) + 1))
  }
  start <- as.POSIXlt(start_date)
  end <- as.POSIXlt(end_date)
  step <- period$value * if (period$unit == "year") 12 else 1
  n_months <- (end$year - start$year) * 12 + end$mon - start$mon
  months <- start$mon + seq(0, by = step, length.out = floor(n_months / step) + 1)
  year <- start$year + 1900 + months %/% 12
  first_of_month <- make_date(year, months %% 12 + 1, 1)
  first_of_next <- make_date(year + (months %% 12 == 11), (months + 1) %% 12 + 1, 1)
  last_day <- as.numeric(first_of_next - first_of_month)
  grid <- first_of_month + pmin(if (month_ends) 31 else start$mday, last_day) - 1
  grid[grid <= end_date]
}

message_date_label <- function(times, date_format) {

  # The function that writes dates in the warnings and errors the way the user writes them: in
  # the given `date_format`, as years if the time column holds years, or else as yyyy-mm-dd.
  # (A date other than 1 January is written in full also if the time column holds years.)
  if (is.numeric(times) || identical(date_format, "yyyy")) {
    function(date) ifelse(format(date, "%m-%d") == "01-01", format(date, "%Y"), format(date))
  } else if (is.null(date_format)) {
    format
  } else {
    function(date) parse_date_to_string_didint(date, date_format)
  }
}

perform_date_matching <- function(data_copy, all_times, freq, freq_multiplier, start_date, end_date,
                                  treatment_times, treated_regions, date_label = format) {

  # Build the period grid (of the given `freq`, or of the longest gap between dates in the data)
  # and match the dates of the observations and the treatment times to it.
  # A region whose treatment time is not within the sample is not a treated region of the
  # analysis and is removed from `treated_regions`, with a warning:
  #   - treated at or before the first date: it is treated throughout, so it has no
  #     pre-treatment period and is not a valid control either. Its observations are removed
  #     from the data.
  #   - treated after the last date: it is untreated throughout and serves as a control.
  # The first and last dates are those of the observations, also when `start_date` and
  # `end_date` leave a wider range. The dates themselves stay in the column date_71X9yTx.
  if (length(all_times) < 2) {
    stop("The data need at least two different dates.", call. = FALSE)
  }

  # Do date matching procedure
  month_ends <- all(is_month_end(all_times))
  if (!is.null(freq)) {
    max_dist <- max(diff(as.numeric(all_times)))
    period <- parse_freq(freq_multiplier, freq)
    match_to_these_dates <- period_grid(start_date, period, end_date, month_ends)
    if (length(match_to_these_dates) < 2) {
      stop("With a period length of ", period_string(period), " there is only one period between ", date_label(start_date),
           " and ", date_label(end_date), ".", call. = FALSE)
    }
    if (max_dist > max(diff(as.numeric(match_to_these_dates)))) {
      warning("The specified period length ", period_string(period),
              " is less than the maximum observed period length (", max_dist, " days).", call. = FALSE)
    }
  } else {
    period <- get_max_period(all_times)
    match_to_these_dates <- period_grid(start_date, period, end_date, month_ends)
  }

  # Treatment times outside the sample
  first_date <- all_times[1]
  last_date <- all_times[length(all_times)]
  already_treated <- treatment_times <= first_date
  treated_later <- treatment_times > last_date
  if (!is.null(treated_regions)) {
    if (any(already_treated)) {
      regions <- paste(region_string(treated_regions[already_treated]), collapse = ", ")
      warning("The following regions are treated at or before the first date of the data used (", date_label(first_date),
              "), so they have no pre-treatment period and cannot serve as controls. Their observations are dropped: ",
              regions, call. = FALSE)
      data_copy <- take_rows(data_copy, !(data_copy$region_71X9yTx %in% treated_regions[already_treated]))
    }
    if (any(treated_later)) {
      warning("The following regions are treated after the last date of the data used (", date_label(last_date),
              "), so they are untreated throughout and are used as controls: ",
              paste(region_string(treated_regions[treated_later]), collapse = ", "), call. = FALSE)
    }
  }
  in_sample <- !already_treated & !treated_later

  # A treatment time after the last date of the grid falls inside the last period. One more
  # period is added after it, which takes the observations from the treatment time on, as the
  # next period does when a treatment time falls inside an earlier period (see match_date).
  n_periods <- length(match_to_these_dates)
  if (any(treatment_times[in_sample] > match_to_these_dates[n_periods])) {
    longest <- period$value * c(day = 1, week = 7, month = 31, year = 366)[[period$unit]]
    match_to_these_dates <- period_grid(start_date, period, end_date + longest, month_ends)[seq_len(n_periods + 1)]
  }

  # Match each distinct date once, then every observation through the lookup
  data_copy$date_71X9yTx <- data_copy$time_71X9yTx
  distinct <- unique(data_copy$time_71X9yTx)
  matched_date <- match_date(distinct, match_to_these_dates, treatment_times[in_sample])
  data_copy$time_71X9yTx <- matched_date[date_index(data_copy$time_71X9yTx, distinct)]
  if (!is.null(treated_regions)) {
    treated_regions <- treated_regions[in_sample]
  }
  exact_treatment_times <- treatment_times[in_sample]
  treatment_times <- match_treatment_time(exact_treatment_times, match_to_these_dates)
  if (!is.null(treated_regions)) {
    warn_shared_treatment_period(data_copy, treated_regions, exact_treatment_times, treatment_times)
  }

  list(data_copy = data_copy, treatment_times = treatment_times, treated_regions = treated_regions,
       match_to_these_dates = match_to_these_dates, period = period)
}

start_date_hint <- function(start_date, all_times, period_dates, date_label = format) {

  # What to add to a message about ATTs that cannot be computed when the reason can be that the
  # periods, counted from `start_date`, do not line up with the dates in the data. A treatment
  # time then can leave the period before it without data. Empty if they do line up (as they
  # always do without a `start_date`).
  first_date <- min(all_times)
  if (start_date >= first_date || first_date %in% period_dates) {
    return("")
  }
  paste0("\nThis can be because of 'start_date': the periods start on ", date_label(start_date), ", but the first date in the data used is ",
         date_label(first_date), ". If a region is treated after a period starts but no later than that period's data, those data are ",
         "moved to the next period, which can leave the period before treatment empty. Try leaving out 'start_date', or set it to ",
         date_label(first_date), ".")
}

warn_shared_treatment_period <- function(data_copy, treated_regions, exact_treatment_times, treatment_times) {

  # When two regions are treated at different times within one period, the observations from
  # the earlier of the two times on belong to the next period (see match_date). Those of the
  # region treated later then count as treated from before its own treatment time.
  affected <- vapply(seq_along(treated_regions), function(i) {
    exact <- exact_treatment_times[i]
    if (!any(exact_treatment_times[treatment_times == treatment_times[i]] < exact)) {
      return(FALSE)
    }
    rows <- which(data_copy$region_71X9yTx == treated_regions[i])
    any(data_copy$date_71X9yTx[rows] < exact & data_copy$time_71X9yTx[rows] >= treatment_times[i])
  }, NA)
  if (any(affected)) {
    warning("THE ESTIMATES MAY BE BIASED: the following regions are treated later than another region within the same ",
            "period, so some of their observations from before their treatment count as treated: ",
            paste(region_string(treated_regions[affected]), collapse = ", "),
            ". Use a shorter period length ('freq') that keeps these treatment times apart.", call. = FALSE)
  }
}

parse_freq <- function(value, period_type) {
  unit <- c(week = "week", weeks = "week", weekly = "week", day = "day", days = "day", daily = "day",
            month = "month", months = "month", monthly = "month", year = "year", years = "year", yearly = "year")
  if (!(period_type %in% names(unit))) {
    stop("Unsupported period type ", period_type, ", try day(s), week(s), month(s), or year(s).", call. = FALSE)
  }
  new_period(value, unit[[period_type]])
}

match_date <- function(t, periods, treatment_times) {

  # The period of each date in t: the last period that is <= t, or the next one if a treatment
  # time falls between the two and t is at or after it
  position <- pmax(findInterval(as.numeric(t), as.numeric(periods)), 1)
  for (i in which(position < length(periods))) {
    between <- treatment_times[treatment_times > periods[position[i]] & treatment_times < periods[position[i] + 1]]
    if (length(between) > 0 && t[i] >= min(between)) {
      position[i] <- position[i] + 1
    }
  }
  periods[position]
}

match_treatment_time <- function(t, periods) {

  # The first period at or after each treatment time
  periods[findInterval(as.numeric(t), as.numeric(periods), left.open = TRUE) + 1]
}

get_max_period <- function(times) {

  # This function simply returns the maximum period length found in the data

  # Longest distance between dates, in days
  days <- max(diff(as.numeric(times)))

  # Return a period that is AT LEAST as large as the max gap
  # This ensures no "empty" periods in the grid
  if (days >= 365) {
    # A gap of k whole years is 365k days plus the leap days that fall in it, so it is
    # within a day of 365.2425k. Such a gap is k years; any other gap is rounded up.
    whole_years <- round(days / 365.2425)
    if (abs(days - 365.2425 * whole_years) < 1) {
      return(new_period(whole_years, "year"))
    }
    new_period(ceiling(days / 365), "year")
  } else if (days >= 28) {
    new_period(ceiling(days / 31), "month")
  } else if (days >= 7) {
    new_period(ceiling(days / 7), "week")
  } else {
    new_period(days, "day")
  }
}

assume_date_format <- function(period) {

  # Date format for the output when none was specified: years for yearly periods, full dates otherwise
  if (period$unit == "year") "yyyy" else "yyyy/mm/dd"
}
