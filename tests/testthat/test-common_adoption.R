# Tests of the second stage under common adoption: one regression of the first-stage estimates
# on region effects, period effects and the treatment indicator (the UN-DID paper, Section 5.1).
# The reference is a brute-force implementation: a first stage from one dense regression per
# ccc, second-stage outcomes from the written-out formulas, and the second stage as a dense
# weighted regression on dummy variables. Regions s01 to s04 are treated in 2005 here.

COMMON_TREATED <- c("s01", "s02", "s03", "s04")
COMMON_YEAR <- 2005
# Policy A: s01 and s02; policy B: s03 and s04
COMMON_POLICIES <- c("A", "A", "B", "B")
ALL_REGIONS <- sort(unique(PANEL$region))

common_didint <- function(data = PANEL, treated = COMMON_TREATED, year = COMMON_YEAR, ..., nperm = 199) {
  panel_didint(data, treated, year, ..., nperm = nperm)
}
common_table <- function(...) as.data.frame(common_didint(...))
without_cells <- function(...) PANEL[!paste(PANEL$region, PANEL$year) %in% c(...), ]
cv3j <- function(estimates) sqrt((length(estimates) - 1) / length(estimates) * sum((estimates - mean(estimates))^2))

# First stage from one dense regression of y on cell dummies and the covariate terms of the ccc.
# Returns the cells (region, year, n, lambda) with the matrices gamma and xbar, one row per cell.
# Under "int" the regression is run cell by cell instead, so that a covariate that does not vary
# within a cell can be left out of that cell's regression (slope zero), as didint() does.
reference_first_stage <- function(data, ccc, covariates) {
  cells <- unique(data[c("region", "year")])
  cells <- cells[order(cells$region, cells$year), ]
  row_cell <- match(paste(data$region, data$year), paste(cells$region, cells$year))
  X <- matrix(as.numeric(unlist(data[covariates])), nrow(data), length(covariates))
  p <- ncol(X)
  cells$n <- tabulate(row_cell)
  cells$xbar <- rowsum(X, row_cell) / cells$n
  cells$gamma <- matrix(0, nrow(cells), p)
  cells$lambda <- 0
  if (ccc == "int") {
    for (k in seq_len(nrow(cells))) {
      rows <- row_cell == k
      beta <- lm.fit(cbind(1, X[rows, , drop = FALSE]), data$y[rows])$coefficients
      beta[is.na(beta)] <- 0
      cells$lambda[k] <- beta[1]
      cells$gamma[k, ] <- beta[-1]
    }
    return(cells)
  }
  # Blocks that share slopes, for each additive part of the slopes
  region_block <- match(cells$region, unique(cells$region))
  year_block <- match(cells$year, sort(unique(cells$year)))
  parts <- switch(ccc, hom = list(rep(1L, nrow(cells))), region = list(region_block), time = list(year_block),
                  add = list(region_block, year_block))
  design <- outer(row_cell, seq_len(nrow(cells)), "==") + 0
  for (blocks in parts) for (b in seq_len(max(blocks))) design <- cbind(design, X * (blocks[row_cell] == b))
  beta <- lm.fit(design, data$y)$coefficients
  beta[is.na(beta)] <- 0
  cells$lambda <- beta[seq_len(nrow(cells))]
  offset <- nrow(cells)
  for (blocks in parts) {
    slopes <- matrix(beta[offset + seq_len(max(blocks) * p)], max(blocks), p, byrow = TRUE)
    cells$gamma <- cells$gamma + slopes[blocks, , drop = FALSE]
    offset <- offset + max(blocks) * p
  }
  cells
}

# Second-stage outcome of every cell. Under "int" the fitted outcome at covariate means of the
# treated regions' post-treatment cells (their own, by period, or pooled); otherwise lambda.
reference_outcomes <- function(cells, treated, year, ccc, weighted) {
  if (ccc != "int") return(cells$lambda)
  is_treated <- cells$region %in% treated
  post <- cells$year >= year
  average <- function(rows) {
    w <- if (weighted) cells$n[rows] else rep(1, sum(rows))
    colSums(w * cells$xbar[rows, , drop = FALSE]) / sum(w)
  }
  vapply(seq_len(nrow(cells)), function(k) {
    x <- if (is_treated[k] && post[k]) cells$xbar[k, ] else if (is_treated[k]) average(is_treated & post & cells$region == cells$region[k]) else
      if (post[k]) average(is_treated & post & cells$year == cells$year[k]) else average(is_treated & post)
    cells$lambda[k] + sum(cells$gamma[k, ] * x)
  }, 0)
}

# The second stage as a dense weighted regression on region dummies, period dummies and D
reference_second_stage <- function(cells, treated, year, ccc, weighted, hc = "hc1") {
  D <- cells$region %in% treated & cells$year >= year
  X <- cbind(outer(cells$region, unique(cells$region), "=="), outer(cells$year, sort(unique(cells$year))[-1], "=="), D) + 0
  final_regression_results(X, reference_outcomes(cells, treated, year, ccc, weighted), if (weighted) cells$n, hc)
}
reference_att <- function(...) reference_second_stage(...)$beta_hat

CCC_CASES <- list(list("int", character(0)), list("int", COVARIATES), list("hom", COVARIATES), list("region", COVARIATES),
                  list("time", COVARIATES), list("add", COVARIATES))
as_argument <- function(covariates) if (length(covariates) > 0) covariates

test_that("the ATT, its HC standard error and p-value match a dense regression", {
  for (case in CCC_CASES) {
    ccc <- case[[1]]
    cells <- reference_first_stage(PANEL, ccc, case[[2]])
    for (weighting in c("both", "att", "diff", "none")) for (hc in c("hc0", "hc1", "hc2", "hc3", "hc4")) {
      if (hc != "hc1" && weighting %in% c("att", "diff")) next
      expected <- reference_second_stage(cells, COMMON_TREATED, COMMON_YEAR, ccc, weighting != "none", hc)
      result <- common_didint(covariates = as_argument(case[[2]]), ccc = ccc, weighting = weighting, hc = hc, nperm = 2)
      expect_relative(result$agg$att, expected$beta_hat)
      expect_relative(result$agg$se, expected$beta_hat_se)
      expect_relative(result$agg$pval, expected$pval_att, 1e-6)
    }
  }
  # Every weighting other than "none" gives the regression weighted by the cells' observations
  atts <- vapply(c("both", "att", "diff", "none"), function(w) common_didint(covariates = COVARIATES, weighting = w, nperm = 2)$agg$att, 0)
  expect_identical(unname(atts[2:3]), unname(atts[c(1, 1)]))
  expect_false(atts[[1]] == atts[[4]])
})

test_that("an unbalanced panel matches the dense regression", {
  # Regions that miss periods, before and after treatment, among the treated and the controls
  data <- without_cells("s01 2002", "s02 2007", "s03 2005", "s06 2001", "s06 2008", "s09 2005", "s11 2003")
  for (case in CCC_CASES[1:3]) for (weighting in c("both", "none")) {
    cells <- reference_first_stage(data, case[[1]], case[[2]])
    expected <- reference_second_stage(cells, COMMON_TREATED, COMMON_YEAR, case[[1]], weighting != "none")
    result <- common_didint(data, covariates = as_argument(case[[2]]), ccc = case[[1]], weighting = weighting, nperm = 2)
    expect_relative(result$agg$att, expected$beta_hat)
    expect_relative(result$agg$se, expected$beta_hat_se)
  }
})

test_that("without covariates the weighted ATT is that of the pooled regression on the observations", {
  # With the cells weighted by their numbers of observations, the regression on the first-stage
  # estimates is algebraically the regression of the individual observations on region effects,
  # period effects and the treatment indicator (the UN-DID paper, Section 5.1), whether or not
  # every region is observed in every period
  for (data in list(PANEL, without_cells("s01 2002", "s02 2007", "s06 2001", "s09 2005"))) {
    D <- as.numeric(data$region %in% COMMON_TREATED & data$year >= COMMON_YEAR)
    pooled <- coef(lm(data$y ~ factor(data$region) + factor(data$year) + D))[["D"]]
    for (weighting in c("both", "att", "diff")) expect_relative(common_didint(data, weighting = weighting, nperm = 2)$agg$att, pooled)
    expect_gt(abs(common_didint(data, weighting = "none", nperm = 2)$agg$att - pooled), 1e-6)
  }
})

test_that("without weights the ATT is the mean of the ATT(r,t)'s based on the pre-treatment average", {
  # ATT(r,t) with every fitted outcome evaluated at xbar_{r,t} and the average of the
  # pre-treatment periods as the base, for treated region r and period t
  att_rt <- function(cells, r, t, controls, year, region_weight = NULL, period_weight = NULL) {
    x <- cells$xbar[cells$region == r & cells$year == t, ]
    mu <- cells$lambda + drop(cells$gamma %*% x)
    pre <- sort(unique(cells$year[cells$year < year]))
    v <- if (is.null(period_weight)) rep(1, length(pre)) else period_weight[as.character(pre)]
    a <- if (is.null(region_weight)) rep(1, length(controls)) else region_weight[controls]
    value <- function(j, y) mu[cells$region == j & cells$year == y]
    change <- function(j) value(j, t) - sum(v * vapply(pre, function(q) value(j, q), 0)) / sum(v)
    change(r) - sum(a * vapply(controls, change, 0)) / sum(a)
  }
  mean_att <- function(data, ccc, covariates) {
    cells <- reference_first_stage(data, ccc, covariates)
    pairs <- expand.grid(r = COMMON_TREATED, t = 2005:2008, stringsAsFactors = FALSE)
    mean(mapply(function(r, t) att_rt(cells, r, t, setdiff(ALL_REGIONS, COMMON_TREATED), COMMON_YEAR), pairs$r, pairs$t))
  }
  for (case in CCC_CASES[c(1, 2, 5)]) {
    result <- common_didint(covariates = as_argument(case[[2]]), ccc = case[[1]], weighting = "none", nperm = 2)
    expect_relative(result$agg$att, mean_att(PANEL, case[[1]], case[[2]]))
  }
  # With one pre-treatment period that base is the period before treatment, the base of the
  # staggered case
  one_pre <- PANEL[PANEL$year >= COMMON_YEAR - 1, ]
  expect_relative(common_didint(one_pre, covariates = COVARIATES, weighting = "none", nperm = 2)$agg$att,
                  mean_att(one_pre, "int", COVARIATES))

  # Weights that are a region factor times a period factor: the weighted regression is the
  # weighted mean of ATT(r,t)'s whose bases and control means carry the same weights
  set.seed(20261207)
  region_factor <- c(r1 = 1, r2 = 2, r3 = 3, r4 = 2, r5 = 1, r6 = 3)
  period_factor <- c("2001" = 2, "2002" = 4, "2003" = 3, "2004" = 2, "2005" = 5)
  grid <- expand.grid(region = names(region_factor), year = 2001:2005, stringsAsFactors = FALSE)
  data <- grid[rep(seq_len(nrow(grid)), 3 * region_factor[grid$region] * period_factor[as.character(grid$year)]), ]
  data$x1 <- rnorm(nrow(data)) + 0.3 * region_factor[data$region]
  data$y <- rnorm(nrow(data)) + (0.2 + 0.1 * (data$year - 2000)) * data$x1 + 0.5 * (data$region %in% c("r1", "r2") & data$year >= 2004)
  cells <- reference_first_stage(data, "int", "x1")
  pairs <- expand.grid(r = c("r1", "r2"), t = 2004:2005, stringsAsFactors = FALSE)
  atts <- mapply(function(r, t) att_rt(cells, r, t, c("r3", "r4", "r5", "r6"), 2004, region_factor, period_factor), pairs$r, pairs$t)
  weights <- region_factor[pairs$r] * period_factor[as.character(pairs$t)]
  result <- common_didint(data, c("r1", "r2"), 2004, covariates = "x1", weighting = "both", nperm = 2)
  expect_relative(result$agg$att, sum(weights * atts) / sum(weights))
})

test_that("agg is ignored except for the policy aggregations", {
  reference <- common_table(covariates = COVARIATES, agg = "cohort")
  expect_identical(names(reference), c("agg_att", "se_agg_att", "pval_agg_att", "jknifese_agg_att", "jknifepval_agg_att",
                                       "ri_pval_agg_att", "nperm", "adoption", "period", "start_date", "end_date"))
  expect_identical(reference$adoption, "common")
  for (agg in AGGS) expect_identical(common_table(covariates = COVARIATES, agg = agg), reference)
  # notyet has nothing to add: no region is treated later
  expect_identical(common_table(covariates = COVARIATES, notyet = TRUE), reference)
  # Policies are ignored by the other aggregations
  expect_identical(common_table(covariates = COVARIATES, treated_policies = COMMON_POLICIES), reference)

  # A single treated region is common adoption too
  single <- common_didint(treated = "s02", covariates = COVARIATES)
  cells <- reference_first_stage(PANEL, "int", COVARIATES)
  expect_relative(single$agg$att, reference_att(cells, "s02", COMMON_YEAR, "int", TRUE))
  expect_identical(single$specs$adoption, "common")

  # Treatment times given per region, or through gvar, are common adoption when they are equal
  expect_identical(common_table(year = rep(COMMON_YEAR, 4), covariates = COVARIATES), reference)
  with_gvar <- PANEL
  with_gvar$g <- ifelse(PANEL$region %in% COMMON_TREATED, COMMON_YEAR, 0)
  expect_identical(common_table(with_gvar, NULL, NULL, gvar = "g", covariates = COVARIATES), reference)

  # Two treatment times are staggered adoption, with sub-aggregates as before
  staggered <- common_didint(year = c(2005, 2005, 2006, 2006), covariates = COVARIATES)
  expect_identical(staggered$specs$adoption, "staggered")
  expect_equal(nrow(staggered$sub), 2)
})

test_that("the result object under common adoption", {
  result <- common_didint(covariates = COVARIATES)
  expect_identical(result$specs[c("adoption", "agg", "notyet")], list(adoption = "common", agg = "none", notyet = FALSE))
  expect_identical(result$agg$estimate, "Aggregate ATT")
  expect_equal(nrow(result$sub), 0)
  expect_identical(names(result$sub), c("att", "se", "pval", "jknife_se", "jknife_pval", "ri_pval", "weight"))
  expect_equal(nrow(result$att_rt), 0)
  expect_identical(coef(result), c("Aggregate ATT" = result$agg$att))
  expect_identical(unname(stderror(result, type = "jackknife")), result$agg$jknife_se)
  expect_length(coef(result, level = "sub"), 0)
  expect_true(all(is.finite(unlist(result$agg[-1]))))
  text <- paste(capture.output(print(result)), collapse = "\n")
  expect_match(text, "Adoption: +common")
  expect_false(grepl("Aggregation:|Sub-aggregate", text))
})

test_that("the jackknife deletes one region at a time", {
  for (case in CCC_CASES[2:4]) for (weighting in c("both", "none")) {
    cells <- reference_first_stage(PANEL, case[[1]], case[[2]])
    delete_one <- vapply(ALL_REGIONS, function(h) {
      reference_att(cells[cells$region != h, ], setdiff(COMMON_TREATED, h), COMMON_YEAR, case[[1]], weighting != "none")
    }, 0)
    result <- common_didint(covariates = COVARIATES, ccc = case[[1]], weighting = weighting, nperm = 2)
    expect_relative(result$agg$jknife_se, cv3j(delete_one))
  }
  # truejack re-estimates the first stage without the deleted region
  for (ccc in c("hom", "time")) {
    delete_one <- vapply(ALL_REGIONS, function(h) {
      cells <- reference_first_stage(PANEL[PANEL$region != h, ], ccc, COVARIATES)
      reference_att(cells, setdiff(COMMON_TREATED, h), COMMON_YEAR, ccc, TRUE)
    }, 0)
    result <- common_didint(covariates = COVARIATES, ccc = ccc, truejack = TRUE, nperm = 2)
    approximate <- common_didint(covariates = COVARIATES, ccc = ccc, nperm = 2)
    expect_relative(result$agg$jknife_se, cv3j(delete_one))
    expect_false(result$agg$jknife_se == approximate$agg$jknife_se)
    expect_identical(result$agg$att, approximate$agg$att)
  }
  # Fewer than two treated or two control regions: no jackknife, with a warning
  messages <- warnings_of(few <- didint("y", "region", "year", PANEL, treated_regions = "s01", treatment_times = COMMON_YEAR,
                                        seed = 1, nperm = 399))
  expect_true(any(grepl("Need at least 2 treated regions and 2 control regions", messages)))
  expect_true(is.na(few$agg$jknife_se) && is.na(few$agg$jknife_pval))
  one_control <- PANEL[PANEL$region %in% c(COMMON_TREATED, "s05"), ]
  expect_true(is.na(common_didint(one_control, nperm = 2)$agg$jknife_se))
})

test_that("randomization inference re-estimates the regression for every assignment", {
  code <- (ALL_REGIONS %in% COMMON_TREATED) + 0L
  placebos_of <- function(ccc, covariates, weighted, nperm) {
    cells <- reference_first_stage(PANEL, ccc, covariates)
    L <- with_seed(1234, ri_assignment_draws(code, code, nperm))$L
    apply(L, 1, function(drawn) reference_att(cells, ALL_REGIONS[drawn == 1], COMMON_YEAR, ccc, weighted))
  }
  for (case in CCC_CASES[2:3]) for (weighting in c("both", "none")) {
    result <- common_didint(covariates = COVARIATES, ccc = case[[1]], weighting = weighting)
    placebos <- placebos_of(case[[1]], COVARIATES, weighting != "none", 199)
    expect_equal(result$agg$ri_pval, ri_pvalue(placebos, result$agg$att))
    expect_equal(result$specs$nperm, 199)
  }
  # All 494 alternative assignments of four treated regions among twelve are enumerated
  exact <- common_table(covariates = COVARIATES, nperm = 999)
  expect_equal(exact$nperm, choose(12, 4) - 1)
  expect_identical(common_table(covariates = COVARIATES, nperm = 999, seed = 99), exact)

  # Few permutations: the kernel-smoothed p-value
  placebos <- placebos_of("int", COVARIATES, TRUE, 50)
  smoothed <- common_didint(covariates = COVARIATES, nperm = 50)
  expect_equal(smoothed$agg$ri_pval, ri_pvalue_kernel(placebos, smoothed$agg$att))
  expect_equal(common_didint(covariates = COVARIATES, nperm = 50, ri_kernel_cutoff = 0)$agg$ri_pval,
               ri_pvalue(placebos, smoothed$agg$att))

  # A region without data before the treatment time could not be treated: no randomization
  # inference
  no_pre <- PANEL[!(PANEL$region == "s07" & PANEL$year < COMMON_YEAR), ]
  messages <- warnings_of(result <- didint("y", "region", "year", no_pre, treated_regions = COMMON_TREATED,
                                           treatment_times = COMMON_YEAR, seed = 1, nperm = 399))
  expect_true(any(grepl("Randomization inference cannot be performed", messages)))
  expect_true(is.na(result$agg$ri_pval) && is.na(result$specs$nperm))
  expect_true(is.finite(result$agg$att) && is.finite(result$agg$jknife_se))
})

test_that("policy aggregations: one regression per policy", {
  treated_of <- function(p) COMMON_TREATED[COMMON_POLICIES == p]
  # The cells of a policy's regression: its treated regions and the controls
  policy_cells <- function(cells, p) cells[!cells$region %in% setdiff(COMMON_TREATED, treated_of(p)), ]
  for (case in CCC_CASES[2:3]) for (weighting in c("both", "none")) {
    cells <- reference_first_stage(PANEL, case[[1]], COVARIATES)
    weighted <- weighting != "none"
    result <- common_didint(covariates = COVARIATES, ccc = case[[1]], weighting = weighting, agg = "policy",
                            treated_policies = COMMON_POLICIES)
    expect_identical(c(result$specs$agg, result$specs$adoption, result$agg$estimate), c("policy", "common", "Policy A", "Policy B"))
    for (i in 1:2) {
      p <- c("A", "B")[i]
      expected <- reference_second_stage(policy_cells(cells, p), treated_of(p), COMMON_YEAR, case[[1]], weighted)
      expect_relative(result$agg$att[i], expected$beta_hat)
      expect_relative(result$agg$se[i], expected$beta_hat_se)
      expect_relative(result$agg$pval[i], expected$pval_att, 1e-6)
      # Jackknife: every region is deleted in turn; deleting a treated region of the other policy
      # leaves the estimate unchanged
      delete_one <- vapply(ALL_REGIONS, function(h) {
        kept <- policy_cells(cells, p)
        reference_att(kept[kept$region != h, ], setdiff(treated_of(p), h), COMMON_YEAR, case[[1]], weighted)
      }, 0)
      expect_relative(result$agg$jknife_se[i], cv3j(delete_one))
    }
  }

  # Every policy aggregation gives the layout of agg = "policy"
  by_policy <- common_table(covariates = COVARIATES, agg = "policy", treated_policies = COMMON_POLICIES)
  expect_identical(by_policy$policy, c("A", "B"))
  expect_true("att_p" %in% names(by_policy) && !"agg_att" %in% names(by_policy))
  for (agg in POLICY_AGGS[-1]) {
    expect_identical(common_table(covariates = COVARIATES, agg = agg, treated_policies = COMMON_POLICIES), by_policy)
  }

  # The pooled ATT is the weighted mean of the policies' ATTs
  post_n <- function(p) sum(PANEL$region %in% treated_of(p) & PANEL$year >= COMMON_YEAR)
  omegas <- list(equal = c(1, 1), treated_obs = c(post_n("A"), post_n("B")), treated_cells = c(8, 8), treated_regions = c(2, 2))
  pooled_didint <- function(...) {
    common_didint(covariates = COVARIATES, agg = "policy", treated_policies = COMMON_POLICIES, combine_policies = TRUE, ...)
  }
  for (policy_weighting in names(omegas)) {
    agg <- pooled_didint(policy_weighting = policy_weighting)$agg
    w <- omegas[[policy_weighting]]
    expect_identical(agg$estimate, c("Pooled ATT", "Policy A", "Policy B"))
    expect_equal(agg$att[1], sum(w * agg$att[2:3]) / sum(w))
    expect_equal(agg$policy_weight[2:3], w / sum(w))
    expect_true(all(is.finite(c(agg$jknife_se, agg$ri_pval))))
  }

  # Randomization inference moves a region's policy with its treatment
  cells <- reference_first_stage(PANEL, "int", COVARIATES)
  code <- match(ALL_REGIONS, COMMON_TREATED, nomatch = 0)
  code[code > 0] <- c(1, 1, 2, 2)[code]
  code <- as.integer(code)
  P <- with_seed(1234, ri_assignment_draws((code > 0) + 0L, code, 199))$P
  placebos <- vapply(1:2, function(p) apply(P, 1, function(drawn) {
    other <- ALL_REGIONS[drawn != p & drawn > 0]
    reference_att(cells[!cells$region %in% other, ], ALL_REGIONS[drawn == p], COMMON_YEAR, "int", TRUE)
  }), numeric(199))
  agg <- pooled_didint()$agg
  for (p in 1:2) expect_equal(agg$ri_pval[p + 1], ri_pvalue(placebos[, p], agg$att[p + 1]))
  expect_equal(agg$ri_pval[1], ri_pvalue(rowMeans(placebos), agg$att[1]))

  # A policy with a single treated region has no jackknife standard error; the pooled ATT does
  lone <- common_didint(covariates = COVARIATES, agg = "policy", treated_policies = c("A", "A", "A", "B"), combine_policies = TRUE)
  expect_identical(is.na(lone$agg$jknife_se), c(FALSE, FALSE, TRUE))
})

test_that("two regions and two periods: the edge-case standard error", {
  # One treated region, one control, one period before treatment and one after: the regression
  # fits its four cells exactly, and its ATT is the difference in differences of the lambdas
  data <- PANEL[PANEL$region %in% c("s01", "s05") & PANEL$year %in% c(2004, 2005), ]
  for (case in CCC_CASES[1:3]) for (weighting in c("both", "none")) {
    run <- function(edgecase) {
      common_didint(data, "s01", covariates = as_argument(case[[2]]), ccc = case[[1]], weighting = weighting, nperm = 2,
                    edgecase = edgecase)$agg
    }
    cells <- reference_first_stage(data, case[[1]], case[[2]])
    v <- reference_outcomes(cells, "s01", COMMON_YEAR, case[[1]], TRUE)   # s01 2004, s01 2005, s05 2004, s05 2005
    expect_relative(run(FALSE)$att, v[2] - v[1] - (v[4] - v[3]))
    expect_equal(run(TRUE)$att, run(FALSE)$att)
    expect_true(is.na(run(FALSE)$se) && is.na(run(TRUE)$pval))
    expect_true(is.finite(run(TRUE)$se) && run(TRUE)$se > 0)
  }
  # The standard error is the one that the same four cells give as an ATT(r,t)
  first <- first_stage_of(data, "hom", COVARIATES, TRUE, "s01", COMMON_YEAR, common_adoption = TRUE)
  att_rt <- second_stage_of(first, data, treated_regions = "s01", treatment_times = COMMON_YEAR)$att_rt
  edge <- common_didint(data, "s01", covariates = COVARIATES, ccc = "hom", nperm = 2, edgecase = TRUE)
  expect_relative(edge$agg$se, att_rt$se)
  # With more periods the regression has residuals and edgecase changes nothing
  more <- PANEL[PANEL$region %in% c("s01", "s05"), ]
  expect_identical(common_table(more, "s01", covariates = COVARIATES, nperm = 2, edgecase = TRUE),
                   common_table(more, "s01", covariates = COVARIATES, nperm = 2))
})

test_that("warnings under common adoption", {
  messages_of <- function(data, ...) {
    warnings_of(didint("y", "region", "year", data, treated_regions = COMMON_TREATED, treatment_times = COMMON_YEAR,
                       seed = 1, nperm = 399, ...))
  }
  expect_one <- function(messages, pattern) {
    expect_length(messages, 1)
    expect_match(messages, pattern)
  }
  # In the panel itself x2 does not vary in two control cells, (s05, 2008) and (s12, 2006)
  expect_one(messages_of(PANEL, covariates = COVARIATES),
             "Under ccc = \"int\", the ATT estimate rests on the assumption that some covariates have no effect in 2 region-period cells: x2\\.")
  # A panel without such cells says nothing
  panel <- PANEL
  for (cell in list(list("s05", 2008), list("s12", 2006))) {
    first_row <- which(panel$region == cell[[1]] & panel$year == cell[[2]])[1]
    panel$x2[first_row] <- 1 - panel$x2[first_row]
  }
  expect_length(messages_of(panel, covariates = COVARIATES), 0)
  constant_in <- function(r, year) {
    panel$x2[panel$region == r & panel$year == year] <- 1
    messages_of(panel, covariates = COVARIATES)
  }
  message <- "have no effect in 1 region-period cell: x2\\. These covariates do not vary within those cells"
  expect_one(constant_in("s08", 2003), message)
  # The same in a treated cell from the treatment time on affects nothing: it is evaluated at
  # its own means. Before the treatment time it is evaluated at the region's later means.
  expect_length(constant_in("s02", 2006), 0)
  expect_one(constant_in("s02", 2002), message)

  # ccc = "add": a covariate that only varies between the cells of one region leaves that
  # region's slope undetermined, and the ATT with it
  data <- PANEL
  data$z <- ifelse(data$region == "s01", (data$year - 2000)^2, data$x1)
  expect_one(messages_of(data, covariates = "z", ccc = "add"),
             "Under ccc = \"add\".*The ATT estimate is affected: it depends on the solution used\\. Covariates involved: z\\.")
  # A covariate that is constant within a region and over time shifts all of its lambdas alike,
  # which the region effect absorbs: nothing is said
  data$z <- ifelse(data$region == "s01", 3, data$x1)
  expect_length(messages_of(data, covariates = "z", ccc = "add"), 0)
})

test_that("the projection on region and period effects", {
  set.seed(7)
  R <- 9
  n_periods <- 6
  W <- matrix(runif(R * n_periods) + 0.5, R)
  W[cbind(c(2, 5, 5, 8), c(3, 1, 6, 2))] <- 0
  Y <- matrix(rnorm(R * n_periods), R)
  treated <- 1:R <= 3
  indicator <- function(regions, periods) outer(regions + 0, periods + 0)
  D <- indicator(treated, 1:n_periods >= 4)
  projection <- two_way_projection(W)

  # Dense counterpart: one row per cell with weight
  used <- which(W > 0)
  Z <- cbind(outer(row(W)[used], 1:R, "=="), outer(col(W)[used], 2:n_periods, "==")) + 0
  sw <- sqrt(W[used])
  fit <- lm.wfit(Z, Y[used], W[used])
  expect_equal(fixed_effects_fit(projection, Y)[used], unname(fit$fitted.values))
  expect_equal(projection$n_effects, fit$rank)
  leverage <- rowSums((sw * Z) %*% solve(crossprod(sw * Z)) * (sw * Z))
  expect_equal(fixed_effects_leverage(projection)[used], leverage)
  expect_equal(second_stage_coefficient(projection, Y, D), unname(lm.wfit(cbind(Z, D[used]), Y[used], W[used])$coefficients[R + n_periods]))

  # Two groups of regions and periods that share no cell: each has its own reference period
  W2 <- matrix(0, 6, 6)
  W2[1:3, 1:3] <- W2[4:6, 4:6] <- 1
  split <- two_way_projection(W2)
  expect_equal(split$n_effects, 6 + 6 - 2)
  Y2 <- matrix(rnorm(36), 6)
  for (block in list(1:3, 4:6)) {
    m <- Y2[block, block]
    expect_equal(fixed_effects_fit(split, Y2)[block, block], outer(rowMeans(m), colMeans(m), "+") - mean(m))
  }

  # Not identified: no control region, no cell before treatment, or no treated cell
  all_treated <- indicator(rep(TRUE, R), 1:n_periods >= 4)
  always <- indicator(treated, rep(TRUE, n_periods))
  for (unidentified in list(all_treated, always, 0 * W)) expect_true(is.nan(second_stage_coefficient(projection, Y, unidentified)))

  # The share of the treatment indicator that the region and period effects leave unexplained is
  # far from the tolerance on both sides: rounding error where it is not identified, and still
  # large when the weights differ by a factor of a million
  unexplained <- function(W, D) {
    projection <- two_way_projection(W)
    sum(W * (D - fixed_effects_fit(projection, D)) * D) / sum(W * D)
  }
  expect_lt(abs(unexplained(W, all_treated)), TREATMENT_IDENTIFICATION_RTOL / 100)
  expect_lt(abs(unexplained(W, always)), TREATMENT_IDENTIFICATION_RTOL / 100)
  for (block in list(list(1:3, 1:3), list(4:9, 4:6))) {
    uneven <- W
    uneven[block[[1]], block[[2]]] <- 1e-6 * uneven[block[[1]], block[[2]]]
    expect_gt(unexplained(uneven, D), TREATMENT_IDENTIFICATION_RTOL * 100)
  }
})

test_that("didint_plot() under common adoption", {
  plot_data <- function(treatment_times = COMMON_YEAR, ...) {
    quiet(didint_plot("y", "region", "year", PANEL, treated_regions = COMMON_TREATED, treatment_times = treatment_times,
                      covariates = COVARIATES, ...))
  }
  # The changes since the period before treatment are not the differences behind the ATT of
  # common adoption: "all" leaves them out, and asking for one by name is an error
  everything <- plot_data()
  expect_setequal(everything$specs$plot_types, c("event", "conditional", "integrated"))
  expect_equal(c(nrow(everything$conditional2), nrow(everything$integrated2)), c(0, 0))
  expect_true(all(c(nrow(everything$conditional), nrow(everything$integrated), nrow(everything$event)) > 0))
  expect_error(plot_data(plot_type = "conditional2"), "plot_type = \"conditional2\" is not available under common adoption")
  expect_error(plot_data(plot_type = c("integrated", "integrated2")),
               "plot_type = \"integrated2\" is not available under common adoption")
  expect_identical(plot_data(plot_type = c("event", "conditional", "integrated")), everything)
  # With two treatment times every kind is prepared
  staggered <- plot_data(c(2005, 2005, 2006, 2006))
  expect_length(staggered$specs$plot_types, 5)
  expect_true(nrow(staggered$conditional2) > 0 && nrow(staggered$integrated2) > 0)
})
