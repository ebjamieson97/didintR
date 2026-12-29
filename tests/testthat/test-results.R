# Tests of the object that didint() returns: its tables hold the same numbers as the wide table
# of results, and its display, accessors and conversion to a data frame work

result_didint <- function(...) panel_didint(..., nperm = 29)
RESULT_COLUMNS <- c(att = "", se = "se_", pval = "pval_", jknife_se = "jknifese_", jknife_pval = "jknifepval_", ri_pval = "ri_pval_")

test_that("the tables of the result match the wide table", {
  for (agg in AGGS) for (weighting in c("both", "none")) {
    result <- result_didint(agg = agg, weighting = weighting, covariates = COVARIATES)
    expect_s3_class(result, "didint")
    table <- result$table
    suffix <- SUB_AGG_SPECS[[agg]]$suffix
    expect_identical(result$agg$estimate, "Aggregate ATT")
    for (column in names(RESULT_COLUMNS)) {
      expect_identical(result$agg[[column]], table[[paste0(RESULT_COLUMNS[[column]], "agg_att")]][1])
      expect_identical(result$sub[[column]], table[[paste0(RESULT_COLUMNS[[column]], suffix)]])
    }

    # Sub-aggregates: the key columns of the aggregation, then the estimates and the weight
    keys <- result_columns(agg)
    expect_identical(names(result$sub), c(keys, names(RESULT_COLUMNS), "weight"))
    for (key in keys) expect_identical(result$sub[[key]], table[[key]])
    if (weighting == "both") expect_equal(result$sub$weight, table$weights) else expect_true(all(is.na(result$sub$weight)))

    # The ATT of each treated region and period, and the specification
    expect_identical(names(result$att_rt), c("region", "gvar", "t", "g1", "periods_post_treat", "att", "se", "pval", "n_t", "n",
                                             "n_controls"))
    expect_setequal(result$att_rt$region, TREATED)
    if (agg == "rgt") expect_equal(result$att_rt$att, result$sub$att)
    specs <- result$specs
    expect_identical(unlist(specs[c("agg", "ccc", "weighting", "period", "start_date", "end_date", "adoption")], use.names = FALSE),
                     c(agg, "int", weighting, "1 year", "2001", "2008", "staggered"))
    expect_identical(specs$covariates, COVARIATES)
    expect_equal(c(specs$nperm, specs$seed), c(29, 1234))
    expect_true(all(table$adoption == "staggered"))
  }
})

test_that("results of the policy aggregations", {
  for (agg in POLICY_AGGS) {
    # Without pooling: one row per policy
    result <- result_didint(agg = agg, treated_policies = POLICIES)
    first_rows <- match(c("A", "B"), result$table$policy)
    expect_identical(result$agg$estimate, c("Policy A", "Policy B"))
    expect_false("policy_weight" %in% names(result$agg))
    for (column in names(RESULT_COLUMNS)) {
      expect_identical(result$agg[[column]], result$table[[paste0(RESULT_COLUMNS[[column]], "att_p")]][first_rows])
    }
    expect_true("policy" %in% names(result$att_rt))
    expect_identical(names(result$sub)[1], "policy")

    # With pooling: the pooled ATT first, and each policy's weight in it
    pooled <- result_didint(agg = agg, treated_policies = POLICIES, combine_policies = TRUE, policy_weighting = "treated_obs")
    expect_identical(pooled$agg$estimate, c("Pooled ATT", "Policy A", "Policy B"))
    expect_equal(pooled$agg$att[1], pooled$table$att_pool[1])
    expect_equal(pooled$agg$ri_pval[1], pooled$table$ri_pval_att_pool[1])
    expect_true(is.na(pooled$agg$policy_weight[1]))
    expect_equal(sum(pooled$agg$policy_weight[2:3]), 1)
    expect_equal(pooled$agg$att[1], sum(pooled$agg$policy_weight[2:3] * pooled$agg$att[2:3]))
  }
})

test_that("coef(), stderror() and as.data.frame()", {
  result <- result_didint(agg = "cohort")
  expect_identical(unname(coef(result)), result$agg$att)
  expect_identical(unname(coef(result, level = "sub")), result$sub$att)
  expect_identical(unname(stderror(result)), result$agg$se)
  expect_identical(unname(stderror(result, level = "sub", type = "jackknife")), result$sub$jknife_se)
  expect_named(coef(result), "Aggregate ATT")
  expect_named(coef(result, level = "sub"), c("2004-01-01", "2006-01-01", "2007-01-01"))
  expect_identical(names(coef(result_didint(agg = "time"), level = "sub"))[1:2], c("0", "1"))
  expect_identical(names(coef(result_didint(agg = "rgt"), level = "sub"))[1], "s01; 2004-01-01; 2004-01-01")
  expect_error(coef(result, level = "all"), "level")
  expect_error(stderror(result, type = "bootstrap"), "type")
  expect_identical(as.data.frame(result), result$table)
  expect_s3_class(as.data.frame(result), "data.frame", exact = TRUE)
  expect_s3_class(result$table$treatment_time, "Date")
  # Without weights for the sub-aggregates the weights are missing
  for (weighting in c("none", "diff")) for (agg in c("cohort", "policy_cohort")) {
    unweighted <- result_didint(agg = agg, weighting = weighting)
    expect_true(all(is.na(unweighted$table$weights)) && all(is.na(unweighted$sub$weight)))
  }
})

printed <- function(x) paste(capture.output(print(x)), collapse = "\n")

test_that("printing a result", {
  result <- result_didint(agg = "cohort", covariates = "x1", ccc = "hom", notyet = TRUE)
  text <- printed(result)
  for (expected in c("DID-INT results", "Outcome:          y", "Homogeneous DID-INT (ccc = \"hom\")", "Covariates:       x1",
                     "\"cohort\" (by treatment time)", "never-treated and not-yet-treated regions", "1 year, from 2001 to 2008",
                     "HC1", "29 (seed 1234)", "Aggregate ATT", "Sub-aggregate ATTs by treatment time (3)", "jknife_se", "ri_pval")) {
    expect_true(grepl(expected, text, fixed = TRUE), label = expected)
  }
  expect_output(expect_invisible(print(result)))
  expect_output(print(summary(result)), "DID-INT results")
  expect_match(printed(result_didint(agg = "cohort")), "No covariates")

  # Long tables of sub-aggregates are cut off, with a pointer to the full table
  survey_result <- quiet(didint("coll", "state", "year", SURVEY, treated_regions = SURVEY_TREATED, treatment_times = SURVEY_TIMES,
                               agg = "rgt", nperm = 9, seed = 1234))
  n_sub <- nrow(survey_result$sub)
  expect_gt(n_sub, 20)
  expect_match(printed(survey_result), paste0("... and ", n_sub - 20, " more; see"), fixed = TRUE)
  expect_false(grepl("more; see", printed(result_didint(agg = "rgt"))))

  # Policy aggregations
  pooled <- printed(result_didint(agg = "policy", treated_policies = POLICIES, combine_policies = TRUE))
  expect_match(pooled, "Pooled ATT and ATT by policy")
  expect_false(grepl("Sub-aggregate ATTs", pooled))
  by_policy <- printed(result_didint(agg = "policy_time", treated_policies = POLICIES))
  expect_match(by_policy, "ATT by policy")
  expect_match(by_policy, "Sub-aggregate ATTs by policy and periods since treatment")
})
