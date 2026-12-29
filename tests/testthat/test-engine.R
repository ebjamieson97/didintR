# Tests of the batched engine behind randomization inference and the jackknife, of the draws
# and of the randomization inference p-values

policy_label <- structure(POLICIES, names = TREATED)
policy_code <- c(A = 1L, B = 2L)
treated_time <- as_year_date(TIMES)

# A slow reference for the engine: the ATT(r,t)'s of one assignment (region => treatment year),
# one at a time and in closed form, from the long differences of every region in every cell
loop_att_rt <- function(cells, long_diffs, times, regions, weighting, use_pre_controls, integration = NULL) {
  rows <- list()
  for (k in seq_len(nrow(cells))) {
    here <- long_diffs[long_diffs$t == cells$t[k] & long_diffs$g1 == cells$g1[k] & long_diffs$region %in% regions, ]
    here <- here[!is.na(here$diff), ]
    label <- times[here$region]
    t <- year_of(cells$t[k])
    control <- is.na(label) | (use_pre_controls & t < label)
    v <- if (weighting %in% c("diff", "both")) here$n else rep(1, nrow(here))
    if (!any(control)) next
    for (i in which(!is.na(label) & label == year_of(cells$gvar[k]))) {
      delta <- here$diff
      if (!is.null(integration)) {
        slopes <- integration$slopes[here$index_t, , drop = FALSE] - integration$slopes[here$index_g1, , drop = FALSE]
        delta <- delta + drop(slopes %*% integration$xbar[here$index_t[i], ])
      }
      att <- delta[i] - sum(v[control] * delta[control]) / sum(v[control])
      rows[[length(rows) + 1]] <- data.frame(region = here$region[i], gvar = cells$gvar[k], t = cells$t[k], g1 = cells$g1[k],
                                             periods_post_treat = cells$periods_post_treat[k], att = att, n_t = here$n_t[i],
                                             stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, rows)
}

# The sub-aggregates of a loop table, in the order of the rows of `results`, and the top-level
# estimates (aggregate ATT, or each policy's ATT and the pooled ATT)
loop_estimates <- function(loop, results, agg, weighting, policies, policy_weighting) {
  loop$policy <- if (is_policy_agg(agg)) unname(policies[loop$region]) else DEFAULT_POLICY
  weighted <- weighting %in% c("att", "both")
  u <- if (weighted) loop$n_t else rep(1, nrow(loop))
  key <- group_keys(loop, group_columns(agg))
  num <- tapply(u * loop$att, key, sum)
  den <- tapply(u, key, sum)
  weight <- tapply(loop$n_t, key, sum)
  sub <- num / den
  mean_of <- function(keys) {
    if (length(keys) == 0) return(NaN)
    w <- if (weighted) weight[keys] else rep(1, length(keys))
    sum(w * sub[keys]) / sum(w)
  }
  wanted <- group_keys(results, result_columns(agg))
  out <- list(sub = ifelse(wanted %in% names(sub), sub[wanted], NaN))
  if (is_policy_agg(agg)) {
    out$att_p <- vapply(c("A", "B"), function(p) mean_of(unique(key[loop$policy == p])), 0)
    omega <- vapply(c("A", "B"), function(p) switch(policy_weighting, equal = 1, treated_obs = sum(loop$n_t[loop$policy == p]),
                                                    treated_cells = sum(loop$policy == p),
                                                    treated_regions = length(unique(loop$region[loop$policy == p]))), 0)
    defined <- is.finite(out$att_p)
    out$top <- sum((omega * out$att_p)[defined]) / sum(omega[defined])
  } else {
    out$top <- mean_of(unique(key))
  }
  out
}

observed_results <- function(second, agg, weighting, policies = policy_label, policy_weighting = "equal") {
  results <- sub_aggregate_results(second$att_rt, agg, weighting, "hc1", pooled = is_policy_agg(agg))
  if (is_policy_agg(agg)) {
    policy_att_results(results, second$att_rt, agg, weighting, "hc1",
                       list(labels = policies, pooled = TRUE, weighting = policy_weighting))
  } else {
    aggregate_att(results, agg, weighting, "hc1")
  }
}

test_that("the engine reproduces every observed estimate", {
  for (case in list(list("int", NULL), list("int", COVARIATES), list("hom", COVARIATES), list("time", COVARIATES))) {
    first <- first_stage_of(PANEL, case[[1]], case[[2]])
    integration <- if (case[[1]] == "int" && !is.null(case[[2]])) first$fit
    for (notyet in c(FALSE, TRUE)) for (weighting in fewer_on_cran(c("both", "att", "diff", "none"), "both")) {
      for (agg in c(AGGS, POLICY_AGGS)) {
        policy_agg <- is_policy_agg(agg)
        second <- second_stage_of(first, PANEL, notyet, weighting, integration, policies = if (policy_agg) policy_label)
        regions <- unique(second$long_diffs$region)
        engine <- build_engine(second$long_diffs, att_rt_cells(second$att_rt), regions, weighting, integration = integration)
        row <- assignment_row(regions, TREATED, treated_time, if (policy_agg) policy_label else structure(rep(DEFAULT_POLICY, 5), names = TREATED),
                              if (policy_agg) policy_code else structure(1L, names = DEFAULT_POLICY))
        policy_weighting <- if (agg == "policy_cohort") "treated_regions" else if (agg == "policy_time") "treated_cells" else "treated_obs"
        results <- observed_results(second, agg, weighting, policy_weighting = policy_weighting)
        est <- engine_estimates(engine, results, agg, weighting, notyet, matrix(row$L, 1), matrix(row$P, 1),
                                policy_names = if (policy_agg) c("A", "B") else DEFAULT_POLICY, policy_weighting = policy_weighting)
        expect_close(est$sub, results[[SUB_AGG_SPECS[[agg]]$suffix]])
        expect_close(est$top, if (policy_agg) results$att_pool[1] else results$agg_att[1])
        if (policy_agg) expect_close(est$att_p, results$att_p[match(c("A", "B"), results$policy)])
      }
    }
  }
})

test_that("the engine matches the loop on random assignments and on delete-one samples", {
  skip_on_cran()
  set.seed(20260501)
  for (covariates in list(NULL, COVARIATES)) {
    first <- first_stage_of(PANEL, "int", covariates)
    integration <- if (!is.null(covariates)) first$fit
    for (notyet in c(FALSE, TRUE)) for (weighting in c("both", "none")) {
      second <- second_stage_of(first, PANEL, notyet, weighting, integration, policies = policy_label)
      regions <- unique(second$long_diffs$region)
      cells <- att_rt_cells(second$att_rt)
      engine <- build_engine(second$long_diffs, cells, regions, weighting, integration = integration)
      row <- assignment_row(regions, TREATED, treated_time, policy_label, policy_code)
      draws <- ri_assignment_draws(row$L, row$P, 6)
      expect_false(draws$exact)
      n <- length(regions)
      deleted <- list(L = matrix(row$L, n, n, byrow = TRUE), P = matrix(row$P, n, n, byrow = TRUE))
      active <- !diag(n)

      # The loop's table of every draw and of every deletion
      draw_tables <- lapply(1:6, function(b) {
        drawn <- draws$L[b, ] != NEVER_TREATED
        times <- structure(year_of(as.Date(draws$L[b, drawn] - 719163L, origin = "1970-01-01")), names = regions[drawn])
        list(loop = loop_att_rt(cells, second$long_diffs, times, regions, weighting, notyet, integration),
             policies = structure(c("A", "B")[draws$P[b, drawn]], names = regions[drawn]))
      })
      delete_tables <- lapply(regions, function(h) {
        times <- structure(TIMES, names = TREATED)
        loop_att_rt(cells, second$long_diffs, times[names(times) != h], setdiff(regions, h), weighting, notyet, integration)
      })

      for (agg in setdiff(c(AGGS, POLICY_AGGS), c("region", "rgt"))) {
        policy_agg <- is_policy_agg(agg)
        results <- observed_results(second, agg, weighting)
        policy_names <- if (policy_agg) c("A", "B") else DEFAULT_POLICY
        codes <- function(P) if (policy_agg) P else (P > 0) + 0L
        compare <- function(est, b, expected) {
          expect_close(est$sub[b, ], expected$sub)
          expect_close(est$top[b], expected$top)
          if (policy_agg) expect_close(est$att_p[b, ], expected$att_p)
        }
        est <- engine_estimates(engine, results, agg, weighting, notyet, draws$L, codes(draws$P), policy_names = policy_names,
                                policy_weighting = "treated_obs")
        for (b in 1:6) {
          compare(est, b, loop_estimates(draw_tables[[b]]$loop, results, agg, weighting, draw_tables[[b]]$policies, "treated_obs"))
        }
        est <- engine_estimates(engine, results, agg, weighting, notyet, deleted$L, codes(deleted$P), active = active,
                                policy_names = policy_names, policy_weighting = "treated_obs")
        for (h in seq_len(n)) {
          compare(est, h, loop_estimates(delete_tables[[h]], results, agg, weighting, policy_label, "treated_obs"))
        }
      }
    }
  }
})

test_that("region-level randomization inference uses one stand-in region in every period", {
  first <- first_stage_of(PANEL, "int")
  set.seed(99)
  for (notyet in c(FALSE, TRUE)) for (weighting in c("both", "none")) for (agg in c("region", "rgt")) {
    second <- second_stage_of(first, PANEL, notyet, weighting)
    results <- observed_results(second, agg, weighting)
    regions <- unique(second$long_diffs$region)
    cells <- att_rt_cells(second$att_rt)
    engine <- build_engine(second$long_diffs, cells, regions, weighting)
    row <- assignment_row(regions, TREATED, treated_time, structure(rep("1", 5), names = TREATED), c("1" = 1L))
    L <- ri_assignment_draws(row$L, row$P, 10)$L
    cohorts <- period_code(treated_time)
    picks <- draw_stand_ins(L, matrix(TRUE, nrow(L), ncol(L)), cohorts)
    for (j in seq_along(cohorts)) expect_true(all(L[cbind(1:10, picks[, j])] == cohorts[j]))
    expect_gt(length(unique(picks[, 1])), 1)

    est <- region_level_ri_estimates(engine, results, agg, weighting, notyet, L, TREATED, treated_time, picks = picks)
    for (b in 1:10) {
      drawn <- L[b, ] != NEVER_TREATED
      times <- structure(year_of(as.Date(L[b, drawn] - 719163L, origin = "1970-01-01")), names = regions[drawn])
      loop <- loop_att_rt(cells, second$long_diffs, times, regions, weighting, notyet)
      u <- if (weighting == "both") loop$n_t else rep(1, nrow(loop))
      rows_of <- function(i) {
        stand_in <- loop$region == regions[picks[b, match(results$region[i], TREATED)]]
        if (agg == "region") stand_in else stand_in & loop$t == results$t[i]
      }
      stats <- vapply(seq_len(nrow(results)), function(i) sum((u * loop$att)[rows_of(i)]) / sum(u[rows_of(i)]), 0)
      weight <- vapply(seq_len(nrow(results)), function(i) if (weighting == "both") sum(loop$n_t[rows_of(i)]) else 1, 0)
      expect_close(est$sub[b, ], stats)
      expect_close(est$top[b], sum((weight * stats)[is.finite(stats)]) / sum(weight[is.finite(stats)]))
    }
  }
})

test_that("arrangements are ranked and unranked in lexicographic order", {
  # Counts (3, 1, 1): 5!/3! = 20 arrangements
  counts <- c(3, 1, 1)
  expect_equal(n_arrangements(counts), 20)
  arrangements <- unrank_arrangements(0:19, counts)
  expect_equal(arrangements[1, ], c(1, 1, 1, 2, 3))
  expect_equal(arrangements[20, ], c(3, 2, 1, 1, 1))
  keys <- apply(arrangements, 1, paste, collapse = "")
  expect_false(is.unsorted(keys, strictly = TRUE))
  expect_true(all(apply(arrangements, 1, function(a) identical(as.numeric(sort(a)), c(1, 1, 1, 2, 3)))))
  expect_equal(apply(arrangements, 1, rank_arrangement, counts = counts), 0:19)

  # Large counts still round-trip while their number is exact in double precision
  counts <- c(20, 5, 4, 3)
  total <- n_arrangements(counts)
  expect_equal(total, round(exp(lfactorial(32) - sum(lfactorial(counts)))), tolerance = 1e-9)
  ranks <- c(0, floor(total / 3), total - 1)
  arrangements <- unrank_arrangements(ranks, counts)
  for (i in 1:3) {
    expect_equal(tabulate(arrangements[i, ], 4), counts)
    expect_identical(rank_arrangement(arrangements[i, ], counts), ranks[i])
  }
})

joint_labels <- function(L, P) paste(L, P)

test_that("the alternative assignments are distinct and never the observed one", {
  # Five regions, one treated in period 10 with policy 1 and one in period 20 with policy 2:
  # 20 arrangements, 19 alternatives
  L <- c(10L, 20L, 0L, 0L, 0L)
  P <- c(1L, 2L, 0L, 0L, 0L)
  check <- function(draws, n, exact, L, P) {
    expect_identical(draws$exact, exact)
    expect_equal(dim(draws$L), c(n, length(L)))
    rows <- vapply(seq_len(n), function(b) paste(joint_labels(draws$L[b, ], draws$P[b, ]), collapse = ";"), "")
    expect_false(anyDuplicated(rows) > 0)
    expect_false(paste(joint_labels(L, P), collapse = ";") %in% rows)
    # A region's policy moves with its treatment time: every draw has the observed joint labels
    for (b in seq_len(n)) expect_identical(sort(joint_labels(draws$L[b, ], draws$P[b, ])), sort(joint_labels(L, P)))
  }
  set.seed(1)
  check(ri_assignment_draws(L, P, 100), 19, TRUE, L, P)
  # Exactly as many alternatives as nperm are still enumerated; one fewer is sampled
  check(ri_assignment_draws(L, P, 19), 19, TRUE, L, P)
  check(ri_assignment_draws(L, P, 18), 18, FALSE, L, P)
  # Two regions share period 10 but differ in policy: 4!/2! = 12 arrangements
  check(ri_assignment_draws(c(10L, 10L, 0L, 0L), c(1L, 2L, 0L, 0L), 100), 11, TRUE, c(10L, 10L, 0L, 0L), c(1L, 2L, 0L, 0L))

  # Sampled draws from the panel's assignment (23,760 arrangements)
  regions <- sort(unique(PANEL$region))
  row <- assignment_row(regions, TREATED, treated_time, policy_label, policy_code)
  draws <- ri_assignment_draws(row$L, row$P, 200)
  check(draws, 200, FALSE, row$L, row$P)

  # So many arrangements (about 1e31) that their numbers are not exact: random shuffles
  L <- rep(c(0L, 10L, 20L, 30L), c(60, 15, 10, 5))
  expect_false(is.finite(n_arrangements(c(60, 15, 10, 5))))
  check(ri_assignment_draws(L, (L > 0) + 0L, 700), 700, FALSE, L, (L > 0) + 0L)
})

test_that("every alternative assignment is drawn about equally often", {
  L <- c(10L, 10L, 0L, 0L)
  set.seed(7)
  keys <- replicate(3000, {
    draws <- ri_assignment_draws(L, (L > 0) + 0L, 2)
    apply(draws$L, 1, paste, collapse = " ")
  })
  counts <- table(keys)
  expect_length(counts, 5)
  expect_true(all(abs(counts - 1200) < 150))
  # Shuffles are uniform as well
  shuffled <- shuffle_arrangements(c(2, 2, 1, 1), 4)
  expect_equal(nrow(unique(shuffled)), 4)
})

placebos <- c(-0.21, 0.05, 0.33, -0.12, 0.47, -0.38, 0.09, 0.26, -0.02, 0.15, -0.29, 0.41, -0.07)

test_that("the randomization inference p-value counts ties, including those up to rounding", {
  # 0.3 - 5.55e-17 and 0.1 + 0.2 are ties up to rounding; -0.3 is an exact tie in |T*|
  att_ri <- c(0.3 - 5.551115123125783e-17, 0.1 + 0.2, -0.3, 0.31, -0.5, 0.29, 0)
  expect_identical(ri_pvalue(att_ri, 0.3), (1 + 5) / (7 + 1))
  expect_identical(ri_pvalue(att_ri, -0.3), (1 + 5) / (7 + 1))
  # Placebo estimates that are not finite are left out
  expect_identical(ri_pvalue(c(att_ri, NaN, Inf), 0.3), (1 + 5) / (7 + 1))
  expect_true(is_missing_value(ri_pvalue(NaN, 0.3)))
  expect_true(is_missing_value(ri_pvalue(c(0.1, -0.2), NaN)))
  expect_equal(ri_pvalue(placebos, 0.44), 2 / 14)
  # An observed estimate that is zero up to rounding: every placebo is at least as large. Small
  # estimates that are not zero are still compared as they are.
  zeros_included <- c(0, 0, 0.25, -0.5, 1e-17, 0.75)
  for (observed in c(0, -8.3e-17, 2.2e-16)) expect_equal(ri_pvalue(zeros_included, observed), 1)
  for (scale in c(1e-9, 1, 1e9)) expect_equal(ri_pvalue(scale * zeros_included, scale * 1e-4), 4 / 7)
})

test_that("the kernel-smoothed p-value", {
  expect_close(sd(placebos), 0.2671, 5e-5)
  expect_close(1.575 * sd(placebos) * 13^(-4 / 9), 0.1346, 5e-5)
  expect_close(ri_pvalue_kernel(placebos, 0.44), 0.1412, 5e-5)
  smoothed <- vapply(seq(0.40, 0.50, by = 0.02), function(statistic) ri_pvalue_kernel(placebos, statistic), 0)
  expect_close(smoothed, c(0.191, 0.165, 0.141, 0.120, 0.100, 0.083), 5e-4)
  expect_identical(ri_pvalue_kernel(placebos, -0.44), ri_pvalue_kernel(placebos, 0.44))
  expect_identical(ri_pvalue_kernel(c(placebos, NaN), 0.44), ri_pvalue_kernel(placebos, 0.44))
  # A single placebo, or placebos without any spread: the ordinary p-value, ties counted as hits
  expect_identical(ri_pvalue_kernel(0.3, 0.3), 1)
  expect_identical(ri_pvalue_kernel(rep(0.3, 3), 0.1 + 0.2), 1)
  expect_identical(ri_pvalue_kernel(rep(0.3, 3), 0.5), 1 / 4)
  expect_identical(ri_pvalue_kernel(rep(0.1 + 0.2, 10), 0.3), 1)
  expect_true(is_missing_value(ri_pvalue_kernel(NaN, 0.3)))
  expect_true(is_missing_value(ri_pvalue_kernel(c(0.1, -0.2, 0.3), NaN)))
})

test_that("exact and sampled randomization inference, kernel smoothing and nperm in didint()", {
  # Six regions, one treated: 5 alternatives, all enumerated. The placebo estimates are those
  # obtained by treating each of the other regions instead.
  data <- small_panel(c(s1 = 2004), n_regions = 6, effect = 1, noise = 0.6)
  run <- function(region = "s1", ...) panel_table(data, region, 2004, ...)
  exact <- run(nperm = 999)
  expect_equal(exact$nperm, 5)
  estimates <- vapply(2:6, function(i) run(paste0("s", i), nperm = 2)$agg_att, 0)
  smoothed <- ri_pvalue_kernel(estimates, exact$agg_att)
  expect_close(exact$ri_pval_agg_att, smoothed)
  # Exact inference does not depend on the seed or on asking for more permutations
  expect_identical(run(nperm = 50, seed = 99)$ri_pval_agg_att, exact$ri_pval_agg_att)
  # Smoothing applies when fewer than ri_kernel_cutoff alternatives are used (here 5)
  expect_close(run(nperm = 999, ri_kernel_cutoff = 6)$ri_pval_agg_att, smoothed)
  for (off in list(5, 0, NULL, FALSE)) {
    expect_close(run(nperm = 999, ri_kernel_cutoff = off)$ri_pval_agg_att, ri_pvalue(estimates, exact$agg_att))
  }
  expect_error(run(ri_kernel_cutoff = -1), "ri_kernel_cutoff")
  expect_error(run(ri_kernel_cutoff = TRUE), "ri_kernel_cutoff")
  # A sample of 3 of the 5 is smoothed too, unless smoothing is off
  sampled <- run(nperm = 3)
  expect_equal(sampled$nperm, 3)
  expect_true(all(abs(sampled$ri_pval_agg_att - (1:4) / 4) > 1e-8))
  expect_true(run(nperm = 3, ri_kernel_cutoff = FALSE)$ri_pval_agg_att %in% ((1:4) / 4))

  # Staggered adoption: 420 arrangements, 419 alternatives, all enumerated, so that every
  # p-value lies on the grid 1/420
  data <- small_panel(STAGGERED, effect = 1, noise = 0.6)
  for (agg in c(AGGS, "policy_cohort")) {
    table <- small_table(data, STAGGERED, agg = agg, nperm = 999)
    expect_equal(table$nperm[1], 419)
    top <- if (agg == "policy_cohort") table$ri_pval_att_p[1] else table$ri_pval_agg_att[1]
    p <- c(top, table[[paste0("ri_pval_", SUB_AGG_SPECS[[agg]]$suffix)]])
    expect_close(p * 420, round(p * 420), 1e-8)
    expect_true(all(p >= 1 / 420 & p <= 1))
  }
})

test_that("a seed makes the draws reproducible and leaves the random number generator alone", {
  data <- small_panel(STAGGERED, effect = 1, noise = 0.6)
  set.seed(42)
  before <- .Random.seed
  first_run <- small_table(data, STAGGERED, agg = "rgt", nperm = 149)
  expect_identical(.Random.seed, before)
  runif(3)
  expect_identical(small_table(data, STAGGERED, agg = "rgt", nperm = 149), first_run)
  # also when another kind of generator is in use, and when no random number was drawn yet
  kind <- RNGkind("Wichmann-Hill")
  before <- .Random.seed
  expect_identical(small_table(data, STAGGERED, agg = "rgt", nperm = 149), first_run)
  expect_identical(.Random.seed, before)
  RNGkind(kind[1])
  rm(".Random.seed", envir = globalenv())
  expect_identical(small_table(data, STAGGERED, agg = "rgt", nperm = 149), first_run)
  expect_false(exists(".Random.seed", envir = globalenv()))
  expect_identical(RNGkind(), kind)
  # without a seed, one is drawn from the generator
  set.seed(5)
  first_seed <- panel_didint(data, names(STAGGERED), unname(STAGGERED), seed = NULL)$specs$seed
  set.seed(5)
  expect_identical(panel_didint(data, names(STAGGERED), unname(STAGGERED), seed = NULL)$specs$seed, first_seed)
})

test_that("more permutations than one batch", {
  expect_lt(RI_BATCH_SIZE, 620)
  first <- first_stage_of(PANEL, "int")
  second <- second_stage_of(first, PANEL)
  regions <- unique(second$long_diffs$region)
  engine <- build_engine(second$long_diffs, att_rt_cells(second$att_rt), regions, "both")
  row <- assignment_row(regions, TREATED, treated_time, structure(rep("1", 5), names = TREATED), c("1" = 1L))
  draws <- with_seed(77, ri_assignment_draws(row$L, row$P, 620))
  for (agg in c("cohort", "simple")) {
    results <- observed_results(second, agg, "both")
    est <- engine_estimates(engine, results, agg, "both", FALSE, draws$L, draws$P)
    table <- panel_table(agg = agg, nperm = 620, seed = 77)
    suffix <- SUB_AGG_SPECS[[agg]]$suffix
    expect_equal(table$nperm[1], 620)
    expect_equal(table$ri_pval_agg_att[1], ri_pvalue(est$top, results$agg_att[1]))
    expect_equal(table[[paste0("ri_pval_", suffix)]],
                 vapply(seq_len(nrow(results)), function(i) ri_pvalue(est$sub[, i], results[[suffix]][i]), 0))
  }
})

test_that("the true jackknife equals deleting each region from the data", {
  regions <- unique(PANEL$region)
  run <- function(...) panel_table(..., covariates = COVARIATES, nperm = 2)
  for (ccc in c("hom", "time", "add")) {
    full <- run(ccc = ccc, truejack = TRUE)
    deleted <- vapply(regions, function(r) {
      run(PANEL[PANEL$region != r, ], TREATED[TREATED != r], TIMES[TREATED != r], ccc = ccc)$agg_att[1]
    }, 0)
    n <- length(regions)
    # CV3J: centered at the mean of the delete-one estimates
    expect_relative(full$jknifese_agg_att[1], sqrt((n - 1) / n * sum((deleted - mean(deleted))^2)))
    expect_gt(abs(full$jknifese_agg_att[1] - run(ccc = ccc)$jknifese_agg_att[1]), 1e-8)
  }
  # Under "int" and "region" a deletion does not change the other regions' first stage
  for (ccc in c("int", "region")) expect_identical(run(ccc = ccc, truejack = TRUE), run(ccc = ccc, truejack = FALSE))
})
