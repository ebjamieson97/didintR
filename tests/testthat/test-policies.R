# Tests of policies and the policy aggregations

policy_table <- function(data = PANEL, treated_regions = TREATED, treatment_times = TIMES, ...) {
  panel_table(data, treated_regions, treatment_times, nperm = 29, ...)
}
label_of <- structure(POLICIES, names = TREATED)
# The policy of every row's region, "" for a never-treated region
policy_column <- function() ifelse(PANEL$region %in% TREATED, label_of[PANEL$region], "")

test_that("without policy arguments the policy aggregations equal their other counterparts", {
  # One policy, so policy_cohort = cohort and so on, and the policy's ATT equals the aggregate
  # ATT, with the same inference
  counterparts <- c(policy_cohort = "cohort", policy_gt = "simple", policy_calendar = "calendar", policy_time = "time")
  for (policy_agg in names(counterparts)) for (weighting in c("both", "none")) for (notyet in c(FALSE, TRUE)) {
    agg <- counterparts[[policy_agg]]
    with_policy <- policy_table(agg = policy_agg, weighting = weighting, use_pre_controls = notyet)
    without <- policy_table(agg = agg, weighting = weighting, use_pre_controls = notyet)
    expect_true(all(with_policy$policy == "1"))
    suffix <- SUB_AGG_SPECS[[agg]]$suffix
    for (column in c(suffix, inference_columns(suffix))) expect_close(with_policy[[column]], without[[column]])
    policy_columns <- c("att_p", inference_columns("att_p"))
    agg_columns <- c("agg_att", inference_columns("agg_att"))
    for (j in seq_along(policy_columns)) expect_close(with_policy[[policy_columns[j]]], without[[agg_columns[j]]])
    expect_false("agg_att" %in% names(with_policy))
  }
})

test_that("pvar and treated_policies agree, and policies do not change other aggregations", {
  data <- PANEL
  data$policy_string <- policy_column()
  data$policy_number <- match(data$policy_string, c("A", "B"), nomatch = 0)   # 0 for never-treated regions
  by_vector <- policy_table(agg = "policy_cohort", treated_policies = POLICIES)
  expect_identical(policy_table(data, agg = "policy_cohort", pvar = "policy_string"), by_vector)
  by_number <- policy_table(data, agg = "policy_cohort", pvar = "policy_number")
  expect_identical(by_number$policy, chartr("AB", "12", by_vector$policy))
  expect_close(by_number$att_p, by_vector$att_p)
  # Controls do not depend on policy, so any other aggregation ignores the policies
  for (notyet in c(FALSE, TRUE)) {
    expect_identical(policy_table(agg = "rgt", treated_policies = POLICIES, use_pre_controls = notyet),
                     policy_table(agg = "rgt", use_pre_controls = notyet))
  }
})

test_that("a not-yet-treated region of another policy is a control with use_pre_controls only", {
  # s1 is treated in 2003 (policy p1) and s2 in 2005 (policy p2); s3 and s4 are never treated.
  # For s1 in 2003 and 2004, s2 is not yet treated.
  cohorts <- c(s1 = 2003, s2 = 2005)
  data <- small_panel(cohorts, n_regions = 4, effect = 1, noise = 0.3)
  mean_of <- function(r, year) mean(data$y[data$region == r & data$year == year])
  for (notyet in c(FALSE, TRUE)) {
    att_rt <- second_stage_of(first_stage_of(data, "int"), data, notyet, "none", treated_regions = names(cohorts),
                              treatment_times = unname(cohorts), policies = c(s1 = "p1", s2 = "p2"))$att_rt
    controls <- if (notyet) c("s2", "s3", "s4") else c("s3", "s4")
    row <- att_rt[att_rt$region == "s1" & year_of(att_rt$t) == 2003, ]
    expect_identical(row$policy, "p1")
    expect_equal(row$n_controls, length(controls))
    change <- function(r) mean_of(r, 2003) - mean_of(r, 2002)
    expect_close(row$att, change("s1") - mean(vapply(controls, change, 0)))
    # Once s2 is treated (2005 on) it is no longer a control for s1
    expect_equal(att_rt$n_controls[att_rt$region == "s1" & year_of(att_rt$t) == 2005], 2)
  }
})

test_that("each policy's ATT and the pooled ATT under every policy_weighting", {
  # With weighting = "both", a policy's ATT is the n_t-weighted mean of its ATT(r,t)'s, whatever
  # the policy aggregation
  rgt <- policy_table(agg = "rgt")
  n_t <- mapply(function(r, t) sum(PANEL$region == r & PANEL$year == t), rgt$region, year_of(rgt$t))
  row_policy <- label_of[rgt$region]
  by_policy <- function(x) as.vector(tapply(x, row_policy, sum))
  expected_att_p <- by_policy(n_t * rgt$att_rgt) / by_policy(n_t)
  expected_omega <- list(equal = c(0.5, 0.5), treated_obs = by_policy(n_t) / sum(n_t),
                         treated_cells = by_policy(rep(1, nrow(rgt))) / nrow(rgt), treated_regions = c(3, 2) / 5)
  for (agg in POLICY_AGGS) for (policy_weighting in POLICY_WEIGHTINGS) {
    results <- policy_table(agg = agg, treated_policies = POLICIES, combine_policies = TRUE, policy_weighting = policy_weighting)
    first_rows <- match(c("A", "B"), results$policy)
    att_p <- results$att_p[first_rows]
    omega <- expected_omega[[policy_weighting]]
    expect_close(att_p, expected_att_p)
    expect_close(results$policy_weights[first_rows], omega)
    expect_close(results$att_pool[1], sum(omega * att_p))
    # HC SE of the pool: weighted regression of the two estimates on a constant (one degree of
    # freedom)
    expect_equal(results$se_att_pool[1], final_regression_results(matrix(1, 2, 1), att_p, omega, "hc1")$beta_hat_se)
    expect_false(is.na(results$jknifese_att_pool[1]) || is.na(results$ri_pval_att_pool[1]))
  }
})

test_that("checks of the policy arguments", {
  # No pooled columns without combine_policies; a policy_weighting other than the default is an
  # error then
  results <- policy_table(agg = "policy_cohort", treated_policies = POLICIES)
  expect_false(any(grepl("pool", names(results)) | names(results) == "policy_weights"))
  expect_error(policy_table(agg = "policy_cohort", treated_policies = POLICIES, policy_weighting = "treated_obs"),
               "'policy_weighting' only applies")
  # With any other aggregation, combine_policies has nothing to pool and is ignored
  cohort <- policy_table(agg = "cohort")
  expect_identical(policy_table(agg = "cohort", combine_policies = TRUE), cohort)
  expect_identical(policy_table(agg = "cohort", treated_policies = POLICIES, combine_policies = TRUE,
                                policy_weighting = "treated_obs"), cohort)
  # With a policy aggregation but no policies there is one policy, whose ATT is the pooled ATT
  single <- policy_table(agg = "policy_cohort", combine_policies = TRUE)
  expect_equal(single$att_pool[1], single$att_p[1])
  for (option in c("inverse_variance", "treated_states")) {
    expect_error(policy_table(agg = "policy", combine_policies = TRUE, policy_weighting = option), "'policy_weighting' must be one of")
  }

  data <- PANEL
  data$policy <- policy_column()
  data$gvar <- TIMES[match(data$region, TREATED)]
  expect_error(policy_table(data, agg = "policy", pvar = "policy", treated_policies = POLICIES), "either 'pvar' or 'treated_policies'")
  expect_error(policy_table(data, NULL, NULL, agg = "policy", gvar = "gvar", treated_policies = POLICIES), "cannot be used with 'gvar'")
  expect_error(policy_table(agg = "policy", treated_policies = c("A", "B")), "same length")
  expect_error(policy_table(agg = "policy", treated_policies = c("A", "A", "", "B", "A")), "Every treated region needs a policy")
  inconsistent <- data
  inconsistent$policy[match("s01", data$region)] <- "B"
  expect_error(policy_table(inconsistent, agg = "policy", pvar = "policy"), "not constant within region")
  no_policy <- data
  no_policy$policy[data$region == "s03"] <- ""
  expect_error(policy_table(no_policy, agg = "policy", pvar = "policy"), "No policy found")
  # gvar with pvar works and matches the vectors
  expect_close(policy_table(data, NULL, NULL, agg = "policy", gvar = "gvar", pvar = "policy")$att_p,
               policy_table(agg = "policy", treated_policies = POLICIES)$att_p)
})

test_that("the jackknife needs at least 2 treated regions per policy", {
  # Policy B has a single treated region (s05): no jackknife SE for its ATT, but the other
  # policy's ATT and the pooled ATT still get one
  results <- policy_table(agg = "policy_cohort", treated_policies = c("A", "A", "A", "A", "B"), combine_policies = TRUE)
  first_rows <- match(c("A", "B"), results$policy)
  expect_identical(is.na(results$jknifese_att_p[first_rows]), c(FALSE, TRUE))
  expect_false(is.na(results$jknifese_att_pool[1]))
})

test_that("no jackknife standard error for a policy whose ATT needs a certain region", {
  # Data in which removing one region leaves the ATT of policy B undefined
  # Staggered: in 2003, the period before s01 is treated, only s01 and s05 are observed, so s05
  # (policy B as well, treated in 2007) is the only control of s01, and the only other treated
  # region of B
  staggered <- PANEL[PANEL$region != "s02" & (PANEL$year != 2003 | PANEL$region %in% c("s01", "s05")), ]
  # Common adoption: s01 and s02 (B) are observed in 2001 and 2008, which only s06 and s07
  # together connect
  observed <- list(s01 = c(2001, 2008), s02 = c(2001, 2008), s06 = c(2001, 2006), s07 = c(2006, 2008))
  observed[c("s03", "s04", "s08", "s09", "s10")] <- list(c(2002, 2007))
  common <- PANEL[mapply(function(region, year) year %in% observed[[region]], PANEL$region, PANEL$year), ]
  for (agg in POLICY_AGGS) for (truejack in c(FALSE, TRUE)) {
    run <- function(data, regions, times, ...) {
      policy_table(data, regions, times, agg = agg, treated_policies = c("B", "A", "A", "B"), combine_policies = TRUE,
                   truejack = truejack, ccc = "hom", ...)
    }
    for (results in list(run(staggered, c("s01", "s03", "s04", "s05"), c(2004, 2006, 2006, 2007), notyet = TRUE),
                         run(common, c("s01", "s03", "s04", "s02"), 2005, freq = "year"))) {
      first_rows <- match(c("A", "B"), results$policy)
      expect_true(all(is.finite(results$att_p[first_rows])))
      expect_identical(is.na(results$jknifese_att_p[first_rows]), c(FALSE, TRUE))
      expect_identical(is.na(results$jknifepval_att_p[first_rows]), c(FALSE, TRUE))
      expect_false(is.na(results$jknifese_att_pool[1]))
    }
  }
})
