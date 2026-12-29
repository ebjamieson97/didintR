###########################################################################################
# results.R: the object that didint() returns                                             #
#                                                                                         #
#   Section 1: Building it from the table of results                                      #
#   Section 2: Display                                                                    #
#   Section 3: Accessors (coef, stderror) and conversion to a data frame                  #
###########################################################################################


###########################################################################################
# Section 1: Building it from the table of results                                        #
###########################################################################################

# Columns of the `agg` and `sub` tables, with the prefix that the same quantity carries in the
# wide table of results (for example "se" is "se_att_cohort" there)
ESTIMATE_COLUMNS <- c(att = "", se = "se_", pval = "pval_", jknife_se = "jknifese_", jknife_pval = "jknifepval_",
                      ri_pval = "ri_pval_")

estimate_columns <- function(table, name, rows) {

  # The estimate named `name` in the wide table (for example "agg_att") with its inference, taken
  # from the given rows, as columns named as in ESTIMATE_COLUMNS
  columns <- as.list(table)[paste0(ESTIMATE_COLUMNS, name)]
  names(columns) <- names(ESTIMATE_COLUMNS)
  as.data.frame(lapply(columns, function(column) column[rows]))
}

new_didint <- function(table, att_rt, specs) {

  # Arrange the wide table of results (one row per sub-aggregate, top-level estimates on the
  # first row or on the first row of each policy) into the tables of a didint object
  agg_option <- specs$agg
  labelled <- function(labels, estimates) cbind(data.frame(estimate = labels, stringsAsFactors = FALSE), estimates)
  top_level <- function() labelled("Aggregate ATT", estimate_columns(table, "agg_att", 1))

  if (agg_option == "none") {
    # Common adoption without policies: the table is the aggregate ATT alone. There are no
    # sub-aggregates, so `sub` has the usual columns and no rows.
    agg <- top_level()
    sub <- empty_columns(0, c(names(ESTIMATE_COLUMNS), "weight"))
  } else {
    spec <- SUB_AGG_SPECS[[agg_option]]

    # Sub-aggregates: their key columns, then the estimate with its inference and its weight
    sub <- cbind(table[names(spec$keys)], estimate_columns(table, spec$suffix, seq_len(nrow(table))), weight = table$weights)

    # Top-level estimates
    if (!is_policy_agg(agg_option)) {
      agg <- top_level()
    } else {
      policies <- unique(table$policy)
      first_rows <- match(policies, table$policy)
      agg <- labelled(paste("Policy", policies), estimate_columns(table, "att_p", first_rows))
      if (specs$combine_policies) {
        agg$policy_weight <- table$policy_weights[first_rows]
        pooled <- labelled("Pooled ATT", estimate_columns(table, "att_pool", 1))
        pooled$policy_weight <- NA_real_
        agg <- rbind(pooled, agg)
      }
    }
  }

  # The ATT of each treated region and period; the policy only matters for the policy
  # aggregations
  if (!is_policy_agg(agg_option)) {
    att_rt$policy <- NULL
  }
  structure(list(agg = agg, sub = sub, att_rt = att_rt, specs = specs, table = table), class = "didint")
}


###########################################################################################
# Section 2: Display                                                                      #
###########################################################################################

MODEL_LABELS <- c(hom = "Homogeneous DID-INT", region = "Region-Varying DID-INT", time = "Time-Varying DID-INT",
                  add = "Two One-Way DID-INT", int = "Two-Way DID-INT")

GROUP_LABELS <- c(cohort = "treatment time", simple = "treatment time and period", region = "treated region",
                  rgt = "treated region and period", time = "periods since treatment", calendar = "period",
                  policy = "policy", policy_gt = "policy, treatment time and period",
                  policy_cohort = "policy and treatment time", policy_calendar = "policy and period",
                  policy_time = "policy and periods since treatment")

# Number of sub-aggregate ATTs printed in the summary; the rest are in the `sub` element
MAX_ROWS_SHOWN <- 20

#' Display the results of didint()
#'
#' `print()` and `summary()` show the specification, the aggregate ATT (or the ATT of each policy)
#' and the sub-aggregate ATTs, with their standard errors and p-values. The columns are described
#' in [didint()].
#'
#' @param x,object A `didint` object, returned by [didint()].
#' @param digits Number of significant digits shown.
#' @param n Number of sub-aggregate ATTs shown.
#' @param ... Not used.
#'
#' @returns `print()` returns `x`, and `summary()` returns an object of class `summary.didint`
#'   whose `print()` method shows the summary with every sub-aggregate ATT.
#'
#' @examples
#' # Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
#' set.seed(1)
#' data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
#'                     stringsAsFactors = FALSE)
#' data$x <- rnorm(nrow(data))
#' data$y <- 0.5 * data$x + rnorm(nrow(data))
#' result <- didint("y", "region", "year", data,
#'                  treated_regions = c("a", "b", "c", "d"),
#'                  treatment_times = c(2004, 2004, 2006, 2006),
#'                  nperm = 399, seed = 1)
#' print(result, digits = 3)
#' @export
print.didint <- function(x, digits = 5, n = MAX_ROWS_SHOWN, ...) {

  # Summary: the specification, the top-level estimates and the sub-aggregate ATTs
  specs <- x$specs
  show_table <- function(table) print(table, digits = digits, row.names = FALSE, right = TRUE)
  line <- function(label, ...) cat(sprintf("  %-18s", label), ..., "\n", sep = "")
  has_covariates <- length(specs$covariates) > 0

  cat("DID-INT results\n")
  line("Outcome:", specs$outcome)
  line("Model:", if (has_covariates) paste0(MODEL_LABELS[[specs$ccc]], " (ccc = \"", specs$ccc, "\")") else "No covariates")
  if (has_covariates) {
    line("Covariates:", paste(specs$covariates, collapse = ", "))
  }
  if (specs$adoption == "common") {
    line("Adoption:", "common (one regression on region and period effects", if (specs$agg == "policy") " per policy)" else ")")
  } else {
    line("Aggregation:", "\"", specs$agg, "\" (by ", GROUP_LABELS[[specs$agg]], ")")
  }
  line("Weighting:", "\"", specs$weighting, "\"")
  line("Controls:", if (specs$notyet) "never-treated and not-yet-treated regions" else "never-treated regions")
  line("Periods:", specs$period, ", from ", specs$start_date, " to ", specs$end_date)
  line("Standard errors:", toupper(specs$hc), " (se) and jackknife (jknife_se)")
  line("Permutations:", if (is.na(specs$nperm)) {
    "randomization inference was not performed"
  } else {
    paste0(number_string(specs$nperm), " (seed ", number_string(specs$seed), ")")
  })

  cat("\n", if (!is_policy_agg(specs$agg)) "Aggregate ATT" else if (specs$combine_policies) "Pooled ATT and ATT by policy" else
    "ATT by policy", "\n", sep = "")
  show_table(x$agg)

  # For agg = "policy" the sub-aggregates are the policies' ATTs shown above, and common
  # adoption without policies has none
  if (!(specs$agg %in% c("policy", "none"))) {
    n_sub <- nrow(x$sub)
    cat("\nSub-aggregate ATTs by ", GROUP_LABELS[[specs$agg]], " (", n_sub, ")\n", sep = "")
    show_table(utils::head(x$sub, n))
    if (n_sub > n) {
      cat("  ... and ", n_sub - n, " more; see the `sub` element for all of them\n", sep = "")
    }
  }
  invisible(x)
}

#' @rdname print.didint
#' @export
summary.didint <- function(object, ...) {
  structure(list(result = object), class = "summary.didint")
}

#' @rdname print.didint
#' @export
print.summary.didint <- function(x, digits = 5, ...) {
  print(x$result, digits = digits, n = Inf)
  invisible(x)
}


###########################################################################################
# Section 3: Accessors (coef, stderror) and conversion to a data frame                    #
###########################################################################################

estimates_table <- function(result, level) {

  # The table of top-level estimates ("agg") or of sub-aggregate ATTs ("sub")
  if (!identical(level, "agg") && !identical(level, "sub")) {
    stop("'level' must be \"agg\" or \"sub\".", call. = FALSE)
  }
  result[[level]]
}

estimate_labels <- function(result, level) {

  # Labels of the estimates: a sub-aggregate is labelled by the values of its key columns
  table <- estimates_table(result, level)
  if (level == "agg") {
    return(table$estimate)
  }
  if (result$specs$agg == "none") {
    return(character(0))
  }
  do.call(paste, c(unname(lapply(table[result_columns(result$specs$agg)], as.character)), sep = "; "))
}

#' Estimates and standard errors of didint() results
#'
#' `coef()` returns the ATT estimates and `stderror()` their standard errors, as named vectors.
#'
#' @param object A `didint` object, returned by [didint()].
#' @param level `"agg"` for the top-level estimates (the aggregate ATT or, for the policy
#'   aggregations, the pooled ATT and the ATT of each policy) or `"sub"` for the sub-aggregate
#'   ATTs.
#' @param type `"hc"` for heteroskedasticity-consistent standard errors or `"jackknife"` for
#'   jackknife standard errors.
#' @param ... Not used.
#'
#' @returns A numeric vector named by the estimates.
#'
#' @examples
#' # Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
#' set.seed(1)
#' data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
#'                     stringsAsFactors = FALSE)
#' data$x <- rnorm(nrow(data))
#' data$y <- 0.5 * data$x + rnorm(nrow(data))
#' result <- didint("y", "region", "year", data,
#'                  treated_regions = c("a", "b", "c", "d"),
#'                  treatment_times = c(2004, 2004, 2006, 2006),
#'                  nperm = 399, seed = 1)
#' coef(result)
#' coef(result, level = "sub")
#' stderror(result, level = "sub")
#' @export
coef.didint <- function(object, level = "agg", ...) {
  table <- estimates_table(object, level)
  structure(table$att, names = estimate_labels(object, level))
}

#' @rdname coef.didint
#' @export
stderror <- function(object, ...) UseMethod("stderror")

#' @rdname coef.didint
#' @export
stderror.didint <- function(object, level = "agg", type = "hc", ...) {
  if (!identical(type, "hc") && !identical(type, "jackknife")) {
    stop("'type' must be \"hc\" or \"jackknife\".", call. = FALSE)
  }
  table <- estimates_table(object, level)
  structure(if (type == "hc") table$se else table$jknife_se, names = estimate_labels(object, level))
}

#' Every result of didint() in one table
#'
#' @param x A `didint` object, returned by [didint()].
#' @param row.names,optional,... Not used.
#'
#' @returns The wide table of results (the element `table` of `x`), a data frame with one row per
#'   sub-aggregate ATT. Its columns are described in [didint()].
#'
#' @examples
#' # Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
#' set.seed(1)
#' data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
#'                     stringsAsFactors = FALSE)
#' data$x <- rnorm(nrow(data))
#' data$y <- 0.5 * data$x + rnorm(nrow(data))
#' result <- didint("y", "region", "year", data,
#'                  treated_regions = c("a", "b", "c", "d"),
#'                  treatment_times = c(2004, 2004, 2006, 2006),
#'                  nperm = 399, seed = 1)
#' as.data.frame(result)
#' @export
as.data.frame.didint <- function(x, row.names = NULL, optional = FALSE, ...) {
  x$table
}
