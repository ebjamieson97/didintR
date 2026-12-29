# Tests of the ATT(r,t)'s and of how they are averaged, on the small deterministic panel

suffix_of <- function(agg) SUB_AGG_SPECS[[agg]]$suffix

test_that("parallel trends without noise give a zero effect, whatever the options", {
  data <- small_panel(STAGGERED)
  for (agg in AGGS) for (weighting in c("both", "att", "diff", "none")) for (notyet in c(FALSE, TRUE)) {
    table <- small_table(data, STAGGERED, agg = agg, weighting = weighting, use_pre_controls = notyet)
    expect_close(table[[suffix_of(agg)]], rep(0, nrow(table)))
    expect_close(table$agg_att[1], 0)
  }
})

test_that("an ATT(r,t) is weighted by n_{r,t} under att/both and by 1 under diff/none", {
  cohorts <- c(s1 = 2004, s2 = 2004, s3 = 2005)
  data <- small_panel(cohorts, n_regions = 6, effect = 1, noise = 0.3)
  for (weighting in c("both", "att", "diff", "none")) {
    rgt <- small_table(data, cohorts, agg = "rgt", weighting = weighting)
    n_t <- mapply(function(r, t) sum(data$region == r & data$year == t), rgt$region, year_of(rgt$t))
    expect_gt(length(unique(n_t)), 1)
    u <- if (weighting %in% c("both", "att")) n_t else rep(1, nrow(rgt))
    expect_equal(as.numeric(treated_unit_weights(list(n_t = n_t), weighting)), as.numeric(u))

    # Every sub-aggregate is the u-weighted mean of its ATT(r,t)'s
    group_mean <- function(group) as.vector(rowsum(u * rgt$att_rgt, group) / rowsum(u, group))
    cohort <- small_table(data, cohorts, agg = "cohort", weighting = weighting)
    expect_close(cohort$att_cohort, group_mean(as.numeric(rgt$gvar)))
    simple <- small_table(data, cohorts, agg = "simple", weighting = weighting)
    expect_close(simple$att_gt, group_mean(as.numeric(rgt$gvar) * 1e6 + as.numeric(rgt$t)))
    by_region <- small_table(data, cohorts, agg = "region", weighting = weighting)
    expect_close(by_region$att_r, group_mean(rgt$region))
  }
})

test_that("under att/both the aggregate ATT is the same for every agg", {
  # Karim & Webb (2026, eq. 49) with the weights of eq. 84
  data <- small_panel(STAGGERED, effect = 1, noise = 0.3)
  for (weighting in c("att", "both")) for (notyet in c(FALSE, TRUE)) {
    agg_atts <- vapply(AGGS, function(agg) {
      small_table(data, STAGGERED, agg = agg, weighting = weighting, use_pre_controls = notyet)$agg_att[1]
    }, 0)
    expect_close(agg_atts, rep(agg_atts[1], length(AGGS)))
  }
})

test_that("a group with a single ATT(r,t) reports its standard error; HC2 to HC4 are NaN there", {
  cohorts <- c(s1 = 2003, s3 = 2005)
  data <- small_panel(cohorts, effect = 1, noise = 0.3)
  simple <- small_table(data, cohorts, agg = "simple")
  rgt <- small_table(data, cohorts, agg = "rgt")
  j <- match(paste(simple$gvar, simple$time), paste(rgt$gvar, rgt$t))
  expect_identical(simple$se_att_gt, rgt$se_att_rgt[j])
  expect_identical(simple$pval_att_gt, rgt$pval_att_rgt[j])
  for (hc in c("hc2", "hc3", "hc4")) {
    expect_true(all(is.nan(small_table(data, cohorts, agg = "rgt", hc = hc)$se_att_rgt)))
  }
})

test_that("the base is g - 1 under staggered and every pre-treatment period under common adoption", {
  # Staggered adoption: a shock in an earlier pre-treatment period of a treated region leaves
  # every estimate unchanged
  data <- small_panel(STAGGERED, effect = 1, noise = 0.3)
  shocked <- small_panel(STAGGERED, effect = 1, noise = 0.3, shock = list(region = "s1", year = 2001, size = 5))
  for (agg in c("rgt", "cohort")) {
    expect_close(small_table(shocked, STAGGERED, agg = agg)[[suffix_of(agg)]],
                 small_table(data, STAGGERED, agg = agg)[[suffix_of(agg)]])
  }

  # Common adoption: without weights, a shock of 5 in one of the three pre-treatment periods of
  # one of the three treated regions lowers the ATT by 5 / 9
  common <- c(s1 = 2004, s2 = 2004, s3 = 2004)
  data <- small_panel(common, effect = 1, noise = 0.3)
  shocked <- small_panel(common, effect = 1, noise = 0.3, shock = list(region = "s1", year = 2002, size = 5))
  base <- small_table(data, common, weighting = "none")
  expect_close(small_table(shocked, common, weighting = "none")$agg_att, base$agg_att - 5 / 9)
  expect_gt(abs(small_table(shocked, common)$agg_att - small_table(data, common)$agg_att), 0.1)
  # Every agg gives that one regression, and one treatment time applies to every treated region
  for (agg in AGGS) expect_identical(small_table(data, common, agg = agg, weighting = "none"), base)
  expect_identical(panel_table(data, names(common), 2004, weighting = "none", nperm = 19), base)
})

test_that("the jackknife needs 2 treated and 2 control regions, overall and per sub-aggregate", {
  # Cohort 2003 has two treated regions, cohort 2005 one: only cohort 2003 gets a jackknife SE
  cohorts <- c(s1 = 2003, s2 = 2003, s3 = 2005)
  data <- small_panel(cohorts, n_regions = 6, effect = 1, noise = 0.3)
  table <- small_table(data, cohorts, agg = "cohort")
  expect_identical(is_missing_value(table$jknifese_att_cohort), c(FALSE, TRUE))
  expect_false(is.na(table$jknifese_agg_att[1]))
  # With a single control region no jackknife is computed at all
  table <- small_table(data[data$region %in% c("s1", "s2", "s3", "s4"), ], cohorts, agg = "cohort")
  expect_true(all(is_missing_value(c(table$jknifese_att_cohort, table$jknifese_agg_att[1], table$jknifepval_agg_att[1]))))
})

test_that("a control that misses a period is left out of that period only", {
  data <- small_panel(STAGGERED, effect = 1, noise = 0.3)
  gap <- data[!(data$region == "s6" & data$year == 2005), ]
  with_gap <- small_table(gap, STAGGERED, agg = "rgt")
  full <- small_table(data, STAGGERED, agg = "rgt")
  without_s6 <- small_table(data[data$region != "s6", ], STAGGERED, agg = "rgt")
  expect_identical(with_gap[c("region", "t")], full[c("region", "t")])
  in_2005 <- year_of(with_gap$t) == 2005
  expect_true(any(in_2005) && !all(in_2005))
  expect_close(with_gap$att_rgt[in_2005], without_s6$att_rgt[in_2005])
  expect_close(with_gap$att_rgt[!in_2005], full$att_rgt[!in_2005])
  expect_gt(max(abs(with_gap$att_rgt[in_2005] - full$att_rgt[in_2005])), 1e-6)

  # Randomization inference needs every region's long difference in every period
  expect_true(all(is_missing_value(c(with_gap$ri_pval_att_rgt, with_gap$ri_pval_agg_att[1], with_gap$nperm[1]))))
  expect_false(is.na(full$ri_pval_agg_att[1]))
  result <- panel_didint(gap, names(STAGGERED), unname(STAGGERED), agg = "cohort")
  expect_true(is.na(result$specs$nperm))
  expect_output(print(result), "randomization inference was not performed")
})

test_that("without never-treated regions, not-yet-treated regions are the only controls", {
  data <- small_panel(STAGGERED, n_regions = 4, effect = 1, noise = 0.3)
  notyet <- small_table(data, STAGGERED, agg = "rgt", notyet = TRUE)
  expect_setequal(paste(notyet$region, year_of(notyet$t)), c("s1 2003", "s1 2004", "s2 2003", "s2 2004"))
  # The same ATT(r,t)'s from the data up to 2004, where s3 and s4 are never treated
  early <- data[data$year <= 2004, ]
  second <- second_stage_of(first_stage_of(early, "int"), early, treated_regions = c("s1", "s2"), treatment_times = c(2003, 2003))
  expect_identical(notyet$region, second$att_rt$region)
  expect_close(notyet$att_rgt, second$att_rt$att)
  expect_close(notyet$agg_att[1], sum(second$att_rt$n_t * second$att_rt$att) / sum(second$att_rt$n_t))
})
