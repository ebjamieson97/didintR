# Comparison with DiDInt.jl: estimates, standard errors, p-values, warnings and error messages of
# calls on the test panel, stored in data/reference.rds. Each entry holds the function and its
# arguments, the messages, the tables of the result, and the randomization inference draws
# of the stored results, which are used here in place of the package's own.

reference <- readRDS(test_path("data", "reference.rds"))

one_line <- function(text) trimws(gsub("\\s+", " ", gsub("[][]", "", text)))

# Make the randomization inference use stored draws: positions of regions are translated from the
# order of the stored draws to that of the package
use_draws <- function(draws) {
  recorded_draws$assignments <- function(regions) {
    order <- match(regions, draws$regions)
    list(L = draws$L[, order, drop = FALSE], P = draws$P[, order, drop = FALSE])
  }
  if (!is.null(draws$picks)) {
    recorded_draws$stand_ins <- function(regions) matrix(c(0L, match(draws$regions, regions))[draws$picks + 1L], nrow(draws$picks))
  }
}
stop_using_draws <- function() recorded_draws$assignments <- recorded_draws$stand_ins <- NULL

expect_same_table <- function(table, expected, label) {
  expect_identical(names(table), names(expected), label = label)
  expect_identical(nrow(table), nrow(expected), label = label)
  for (column in names(expected)) {
    value <- table[[column]]
    want <- expected[[column]]
    if (is.character(want) || inherits(value, "Date")) {
      expect_identical(as.character(value), as.character(want), label = paste(label, column))
    } else {
      value <- as.numeric(value)
      expect_identical(is.nan(value), is.nan(want), label = paste(label, column))
      expect_identical(is.na(value), is.na(want), label = paste(label, column))
      # within 1e-10, or 1e-8 in relative terms
      expect_true(all(abs(value - want) <= pmax(1e-10, 1e-8 * abs(want)), na.rm = TRUE), label = paste(label, column))
    }
  }
}

test_that("results, warnings and errors are those of DiDInt.jl", {
  for (id in names(reference)) {
    case <- reference[[id]]
    call <- c(list(PANEL[c("region", "year", "x1", "x2", "y")]), case$args)
    names(call)[1] <- "data"
    call <- c(as.list(structure(case$columns, names = c("outcome", "region", "time"))), call)
    if (!is.null(case$draws)) use_draws(case$draws)
    result <- NULL
    messages <- warnings_of(result <- tryCatch(do.call(case$func, call), error = identity))
    stop_using_draws()
    expect_identical(one_line(messages), one_line(case$warnings), label = paste(id, "warnings"))
    if (length(case$error) > 0) {
      expect_s3_class(result, "error")
      expect_identical(one_line(conditionMessage(result)), one_line(case$error), label = paste(id, "error"))
    } else {
      for (name in names(case$tables)) expect_same_table(result[[name]], case$tables[[name]], paste(id, name))
    }
  }
})
