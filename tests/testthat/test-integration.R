# Tests of the integrated estimator

integration_table <- function(data = PANEL, cohorts = NULL, ..., covariates = COVARIATES) {
  treated <- if (is.null(cohorts)) TREATED else names(cohorts)
  times <- if (is.null(cohorts)) TIMES else unname(cohorts)
  panel_table(data, treated, times, covariates = covariates, nperm = 19, ...)
}

test_that("ATT(r,t) and aggregates match reference numbers of an independent implementation", {
  # Estimates with weighting = "both" and covariates x1 and x2, computed with another program
  reference <- read.csv(test_path("data", "integrated_reference.csv"), stringsAsFactors = FALSE)
  for (ccc in c("hom", "region", "time", "int")) for (notyet in c(FALSE, TRUE)) {
    ref <- reference[reference$ccc == ccc & reference$notyet == notyet, ]
    level <- function(name) ref[ref$level == name, ]
    estimate <- function(agg) integration_table(ccc = ccc, agg = agg, weighting = "both", use_pre_controls = notyet)

    rgt <- estimate("rgt")
    ref_rt <- level("att_rt")
    expect_equal(nrow(rgt), nrow(ref_rt))
    expect_close(rgt$att_rgt[match(paste(ref_rt$region, ref_rt$t), paste(rgt$region, year_of(rgt$t)))], ref_rt$estimate, 1e-8)
    simple <- estimate("simple")
    ref_gt <- level("att_gt")
    expect_close(simple$att_gt[match(paste(ref_gt$g, ref_gt$t), paste(year_of(simple$gvar), year_of(simple$time)))],
                 ref_gt$estimate, 1e-8)
    cohort <- estimate("cohort")
    ref_g <- level("att_g")
    expect_close(cohort$att_cohort[match(ref_g$g, year_of(cohort$treatment_time))], ref_g$estimate, 1e-8)
    expect_close(cohort$agg_att[1], level("att")$estimate, 1e-8)
    region <- estimate("region")
    ref_r <- level("att_r")
    expect_close(region$att_r[match(ref_r$region, region$region)], ref_r$estimate, 1e-8)
  }
})

test_that("integration changes ATT(r,t) only under ccc = \"int\"", {
  for (ccc in c("hom", "region", "time", "add", "int")) for (notyet in c(FALSE, TRUE)) {
    first <- first_stage_of(PANEL, ccc, COVARIATES)
    second <- second_stage_of(first, PANEL, notyet)
    plain <- second$att_rt
    integrated <- second_stage_of(first, PANEL, notyet, integration = first$fit)$att_rt

    # Size of the covariate terms that integration adds to the treated regions' long differences
    treated_rows <- second$diff_df[second$diff_df$treat == 1, ]
    slope_terms <- vapply(seq_len(nrow(treated_rows)), function(i) {
      slope_change_term(first$fit, treated_rows$index_t[i], treated_rows$index_g1[i], treated_rows$index_t[i])
    }, 0)
    if (ccc %in% c("hom", "region")) {
      # Slopes do not change over time: the term is zero in every long difference
      expect_lt(max(abs(slope_terms)), 1e-10)
    } else {
      expect_gt(max(abs(slope_terms)), 1e-3)
    }
    if (ccc == "int") {
      expect_gt(max(abs(integrated$att - plain$att)), 1e-3)
    } else {
      # For "time" and "add" the terms are nonzero but cancel between treated and controls
      expect_close(integrated$att, plain$att)
      expect_close(integrated$se, plain$se)
    }
  }
  # Without covariates every ccc gives the cell-mean estimator
  no_covariates <- function(ccc) integration_table(ccc = ccc, agg = "rgt", covariates = NULL)$att_rgt
  expect_close(no_covariates("add"), no_covariates("int"))
  expect_close(no_covariates("time"), no_covariates("int"))
})

test_that("integrated long differences match a direct computation of DID-INT eqs. 46-47", {
  regions <- sort(unique(PANEL$region))
  years <- sort(unique(PANEL$year))
  cells <- expand.grid(year = years, region = regions, stringsAsFactors = FALSE)
  cell_key <- paste(cells$region, cells$year)

  # Direct first stage: one regression of y on cell dummies and the covariates interacted with
  # period dummies ("time"), or with region dummies and period dummies ("add"). Dummies that the
  # others already span are left out by lm.fit(), which sets their coefficients to missing.
  dummy_regression <- function(ccc) {
    X <- as.matrix(PANEL[COVARIATES])
    cell_dummies <- outer(paste(PANEL$region, PANEL$year), cell_key, "==") + 0
    by_block <- function(blocks, labels) do.call(cbind, lapply(labels, function(label) X * (blocks == label)))
    slopes <- if (ccc == "time") by_block(PANEL$year, years) else cbind(by_block(PANEL$region, regions), by_block(PANEL$year, years))
    beta <- lm.fit(cbind(cell_dummies, slopes), PANEL$y)$coefficients
    beta[is.na(beta)] <- 0
    n_regions <- if (ccc == "time") 0 else length(regions)
    block <- function(b) beta[length(cell_key) + (b - 1) * 2 + 1:2]
    list(lambda = function(r, year) beta[match(paste(r, year), cell_key)],
         gamma = function(r, year) {
           block(n_regions + match(year, years)) + if (ccc == "time") 0 else block(match(r, regions))
         })
  }
  # Direct first stage for "int": a separate regression in every cell
  cell_regressions <- list(lambda = function(r, year) cell_ols(PANEL, r, year)$beta[1],
                           gamma = function(r, year) cell_ols(PANEL, r, year)$beta[2:3])

  for (ccc in c("time", "add", "int")) {
    first <- first_stage_of(PANEL, ccc, COVARIATES)
    index <- function(r, year) which(first$fit$region == r & first$fit$time == as_year_date(year))
    direct <- if (ccc == "int") cell_regressions else dummy_regression(ccc)
    # Long differences of the treated region itself (eq. 46) and of controls evaluated at the
    # treated region's covariate means (eq. 47)
    for (case in list(list("s01", "s01", 2006, 2003), list("s01", "s07", 2006, 2003), list("s03", "s11", 2008, 2005),
                      list("s05", "s05", 2007, 2006), list("s05", "s09", 2008, 2006))) {
      target <- case[[1]]; source <- case[[2]]; t <- case[[3]]; g1 <- case[[4]]
      expected <- direct$lambda(source, t) - direct$lambda(source, g1) +
        sum((direct$gamma(source, t) - direct$gamma(source, g1)) * cell_xbar(PANEL, target, t))
      lambda <- first$lambda_df$lambda
      actual <- lambda[index(source, t)] - lambda[index(source, g1)] +
        slope_change_term(first$fit, index(source, t), index(source, g1), index(target, t))
      expect_close(actual, expected, 1e-8)
    }
  }

  # didint() under "int": ATT(r,t) is the treated region's integrated long difference minus the
  # n-weighted mean of the never-treated regions' integrated long differences (eq. 48)
  rgt <- integration_table(ccc = "int", agg = "rgt", weighting = "both")
  for (i in which(rgt$region %in% c("s01", "s05"))) {
    t <- year_of(rgt$t[i])
    g1 <- year_of(rgt$gvar[i]) - 1
    xbar <- cell_xbar(PANEL, rgt$region[i], t)
    long_difference <- function(r) sum((cell_ols(PANEL, r, t)$beta - cell_ols(PANEL, r, g1)$beta) * c(1, xbar))
    n <- vapply(CONTROLS, function(r) nrow(cell_rows(PANEL, r, t)) + nrow(cell_rows(PANEL, r, g1)), 0L)
    changes <- vapply(CONTROLS, long_difference, 0)
    expect_close(rgt$att_rgt[i], long_difference(rgt$region[i]) - sum(n * changes) / sum(n), 1e-8)
  }
})

# Region s01 (treated 2004) with a single control (s06). Region s03, treated in 2006, makes the
# adoption staggered, so that s01 has an ATT(r,t) in every period from 2004 on.
edge_panel <- PANEL[PANEL$region %in% c("s01", "s03", "s06"), ]
edge_cohorts <- c(s01 = 2004, s03 = 2006)

test_that("edge-case SE under int with covariates: the variance conditional on the covariates", {
  for (hc in c("hc0", "hc1")) {
    edge <- integration_table(edge_panel, edge_cohorts, ccc = "int", agg = "rgt", edgecase = TRUE, hc = hc)
    no_edge <- integration_table(edge_panel, edge_cohorts, ccc = "int", agg = "rgt", edgecase = FALSE, hc = hc)
    expect_true(all(is_missing_value(no_edge$se_att_rgt)))
    expect_close(edge$att_rgt, no_edge$att_rgt)
    for (i in which(edge$region == "s01")) {
      t <- year_of(edge$t[i])
      cells <- list(cell_ols(edge_panel, "s01", t, hc), cell_ols(edge_panel, "s01", 2003, hc),
                    cell_ols(edge_panel, "s06", t, hc), cell_ols(edge_panel, "s06", 2003, hc))
      a <- c(1, cell_xbar(edge_panel, "s01", t))
      # The ATT is the combination of the four cells' fitted values at xbar
      fitted <- vapply(cells, function(cell) sum(a * cell$beta), 0)
      expect_close(edge$att_rgt[i], fitted[1] - fitted[2] - fitted[3] + fitted[4], 1e-8)
      # Var(ATT(r,t) | X) = sum over the four cells of a' V_k a with a = (1, xbar)
      variance <- sum(vapply(cells, function(cell) drop(t(a) %*% cell$V %*% a), 0))
      expect_relative(edge$se_att_rgt[i], sqrt(variance))
      # An edge-case SE has no p-value
      expect_true(is.na(edge$pval_att_rgt[i]))
    }
  }
})

test_that("edge-case SE under int without covariates: the sum of the four variances of the means", {
  mean_variance <- function(r, year, hc) {
    y <- cell_rows(edge_panel, r, year)$y
    n <- length(y)
    (if (hc == "hc1") n / (n - 1) else 1) * sum((y - mean(y))^2) / n^2
  }
  edge <- function(...) integration_table(edge_panel, edge_cohorts, agg = "rgt", edgecase = TRUE, covariates = NULL, ...)
  for (hc in c("hc0", "hc1")) {
    table <- edge(ccc = "int", hc = hc)
    for (i in which(table$region == "s01")) {
      t <- year_of(table$t[i])
      variance <- mean_variance("s01", t, hc) + mean_variance("s01", 2003, hc) + mean_variance("s06", t, hc) +
        mean_variance("s06", 2003, hc)
      expect_relative(table$se_att_rgt[i], sqrt(variance))
    }
    # ... and under HC0 it is the same for every ccc, as none of them has covariates to adjust
    # for. (Under HC1 the degrees-of-freedom factor is that of the regression that estimates the
    # cells together: one per cell for "int", fewer for the others.)
    if (hc == "hc0") {
      for (ccc in c("hom", "region", "time")) expect_relative(edge(ccc = ccc, hc = hc)$se_att_rgt, table$se_att_rgt)
    }
  }
})

test_that("edge-case SE under int tracks the sampling SD of ATT(r,t) given the covariates", {
  skip_on_cran()
  # A short Monte Carlo. Two regions (A treated in 2002, C control), two periods, and
  # cell-specific slopes that do not cancel. The covariates are drawn once and held fixed; only
  # the errors are redrawn, so the sampling SD is the one conditional on the covariates.
  set.seed(20260115)
  cells <- data.frame(region = c("A", "A", "C", "C"), year = c(2001, 2002, 2001, 2002), intercept = c(0, 1, 0.3, 0.6),
                      slope = c(0.5, 1.5, 1, 0.2), x_mean = c(0, 0.8, 0.2, 0.5), stringsAsFactors = FALSE)
  design <- cells[rep(1:4, each = 60), ]
  design$x1 <- design$x_mean + rnorm(240)
  design$x2 <- rnorm(240)
  signal <- design$intercept + design$slope * design$x1 + 0.3 * design$x2
  draw_panel <- function() cbind(design[c("region", "year", "x1", "x2")], y = signal + rnorm(240))
  a <- c(1, cell_xbar(design, "A", 2002))
  direct_att <- function(data) {
    fitted <- mapply(function(r, year) sum(a * cell_ols(data, r, year)$beta), cells$region, cells$year)
    fitted[[2]] - fitted[[1]] - (fitted[[4]] - fitted[[3]])
  }
  sampling_sd <- sd(replicate(600, direct_att(draw_panel())))
  ses <- replicate(15, {
    data <- draw_panel()
    table <- integration_table(data, c(A = 2002), ccc = "int", edgecase = TRUE)
    expect_close(table$agg_att, direct_att(data), 1e-8)
    table$se_agg_att
  })
  expect_true(mean(ses) / sampling_sd > 0.85 && mean(ses) / sampling_sd < 1.15)
})
