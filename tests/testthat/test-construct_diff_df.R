# Tests of the long differences and of the edge-case standard error.
# A small hand-built two-cohort design: A treated 2005, B treated 2007, C and D never treated,
# periods 2003-2008. Every lambda and every cell size is distinct, so a row computed at the
# wrong cell cannot match the hand-computed value by accident.

design_regions <- c("A", "B", "C", "D")
# lambda_{r,t} = 100 r + t^2 and n_{r,t} = 2 r + t, with r and t the region and period positions
design_lambda <- function(r, year) 100 * match(r, design_regions) + (year - 2002)^2
design_n <- function(r, year) 2 * match(r, design_regions) + (year - 2002)
design_data <- function() {
  cells <- expand.grid(year = 2003:2008, region = design_regions, stringsAsFactors = FALSE)
  rows <- cells[rep(seq_len(nrow(cells)), design_n(cells$region, cells$year)), ]
  rows$y <- design_lambda(rows$region, rows$year)
  rows
}
design_first <- function() first_stage_of(design_data(), "int", treated_regions = c("A", "B"), treatment_times = c(2005, 2007))
design_diffs <- function(use_pre_controls) {
  construct_diff_df(design_first(), c("A", "B"), as_year_date(c(2005, 2007)), as_year_date(2003:2008), use_pre_controls)
}

expect_hand_computed <- function(rows, first) {
  t <- year_of(rows$t)
  g1 <- year_of(rows$g1)
  expect_equal(rows$diff, design_lambda(rows$region, t) - design_lambda(rows$region, g1))
  expect_equal(rows$n, design_n(rows$region, t) + design_n(rows$region, g1))
  expect_equal(rows$n_t, design_n(rows$region, t))
  expect_equal(first$lambda_df$region[rows$index_t], rows$region)
  expect_equal(first$lambda_df$time[rows$index_t], rows$t)
  expect_equal(first$lambda_df$region[rows$index_g1], rows$region)
  expect_equal(first$lambda_df$time[rows$index_g1], rows$g1)
}

test_that("placebo rows are computed at their own (t, g1) cell", {
  first <- design_first()
  diffs <- design_diffs(FALSE)
  # A's placebo rows are B's cohort cells and vice versa
  a <- diffs$ri_diff_df[diffs$ri_diff_df$region == "A", ]
  b <- diffs$ri_diff_df[diffs$ri_diff_df$region == "B", ]
  expect_setequal(paste(year_of(a$t), year_of(a$g1)), c("2007 2006", "2008 2006"))
  expect_setequal(paste(year_of(b$t), year_of(b$g1)), paste(2005:2008, 2004))
  expect_true(all(year_of(a$treated_time) == 2007) && all(year_of(b$treated_time) == 2005))
  # A few rows checked by hand: lambda_{A,2007} - lambda_{A,2006} = 25 - 16, and so on
  a_2007 <- a[year_of(a$t) == 2007, ]
  expect_equal(a_2007$diff, 9)
  expect_equal(a_2007$n, (2 + 5) + (2 + 4))
  expect_equal(a_2007$n_t, 2 + 5)
  expect_equal(b$diff[year_of(b$t) == 2008], 36 - 4)
  expect_hand_computed(diffs$ri_diff_df, first)
  expect_hand_computed(diffs$diff_df, first)
})

test_that("use_pre_controls moves the correct not-yet-treated rows to the controls", {
  first <- design_first()
  diffs <- design_diffs(TRUE)
  # B is not yet treated in 2005 and 2006, so it is a control for A's cells at those t
  b <- diffs$diff_df[diffs$diff_df$region == "B" & diffs$diff_df$treat == 0, ]
  expect_setequal(paste(year_of(b$t), year_of(b$g1)), c("2005 2004", "2006 2004"))
  # B's rows from 2007 on for A's cells stay placebo-only
  expect_setequal(year_of(diffs$ri_diff_df$t[diffs$ri_diff_df$region == "B"]), c(2007, 2008))
  expect_hand_computed(diffs$diff_df, first)
  expect_hand_computed(diffs$ri_diff_df, first)
})

test_that("a not-yet-treated region of another policy is a control with use_pre_controls only", {
  long_diff <- function(r) design_lambda(r, 2005) - design_lambda(r, 2004)
  for (use_pre_controls in c(FALSE, TRUE)) {
    controls <- if (use_pre_controls) c("B", "C", "D") else c("C", "D")
    att_rt <- build_att_rt(design_diffs(use_pre_controls)$diff_df, "none", "hc1", NULL, policies = c(A = "p1", B = "p2"))
    row <- att_rt[att_rt$region == "A" & year_of(att_rt$t) == 2005, ]
    expect_identical(row$policy, "p1")
    expect_equal(row$n_controls, length(controls))
    expect_close(row$att, long_diff("A") - mean(long_diff(controls)))
    # Once B is treated (2007 on) it is no longer a control for A
    expect_equal(att_rt$n_controls[att_rt$region == "A" & year_of(att_rt$t) == 2007], 2)
  }
})

test_that("the engine reproduces the regression-based estimates of this design", {
  regions <- unique(design_diffs(FALSE)$diff_df$region)
  policies <- c(A = "p1", B = "p2")
  for (use_pre_controls in c(FALSE, TRUE)) {
    diffs <- design_diffs(use_pre_controls)
    long_diffs <- rbind(diffs$diff_df, diffs$ri_diff_df)
    for (weighting in c("both", "att", "diff", "none")) {
      att_rt <- build_att_rt(diffs$diff_df, weighting, "hc1", NULL, policies = policies)
      engine <- build_engine(long_diffs, att_rt_cells(att_rt), regions, weighting)
      observed <- assignment_row(regions, c("A", "B"), as_year_date(c(2005, 2007)), policies, c(p1 = 1L, p2 = 2L))
      L <- matrix(observed$L, 1)
      P <- matrix(observed$P, 1)
      for (agg in AGGS) {
        results <- aggregate_att(sub_aggregate_results(att_rt, agg, weighting, "hc1"), agg, weighting, "hc1")
        est <- engine_estimates(engine, results, agg, weighting, use_pre_controls, L, (P > 0) + 0L)
        expect_close(est$sub, results[[SUB_AGG_SPECS[[agg]]$suffix]])
        expect_close(est$top, results$agg_att[1])
      }
      for (agg in POLICY_AGGS) for (policy_weighting in POLICY_WEIGHTINGS) {
        results <- sub_aggregate_results(att_rt, agg, weighting, "hc1", pooled = TRUE)
        results <- policy_att_results(results, att_rt, agg, weighting, "hc1",
                                      list(labels = policies, pooled = TRUE, weighting = policy_weighting))
        est <- engine_estimates(engine, results, agg, weighting, use_pre_controls, L, P, policy_names = c("p1", "p2"),
                                policy_weighting = policy_weighting)
        expect_close(est$sub, results[[SUB_AGG_SPECS[[agg]]$suffix]])
        expect_close(est$att_p, results$att_p[match(c("p1", "p2"), results$policy)])
        expect_close(est$top, results$att_pool[1])
      }
    }
  }
})

test_that("edge_case_se is the delta-method standard error with cross-region covariances", {
  # Var(ATT) for ATT = (lambda_{r,t} - lambda_{r,g1}) - (lambda_{c,t} - lambda_{c,g1}) is
  # a' V a with a = (-1, +1, +1, -1) on (r g1, r t, c g1, c t)
  M <- matrix(c(1, 0.4, 0.3, 0.2, 0.2, 1.5, 0.1, 0.3, 0.1, 0.2, 1.2, 0.4, 0.3, 0.1, 0.5, 0.9), 4)
  V <- M %*% t(M)
  a <- c(-1, 1, 1, -1)
  expected <- sqrt(drop(t(a) %*% V %*% a))
  expect_equal(edge_case_se(c(1, 3), c(2, 4), V), expected)
  expect_equal(edge_case_se(c(3, 1), c(4, 2), V), expected)
})
