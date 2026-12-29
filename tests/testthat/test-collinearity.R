# Tests of how collinear covariates are handled in the first stage.
# Under ccc = "hom", "region", "time" and "int", a covariate that is a linear combination of
# covariates listed before it is dropped wherever the slopes are estimated, and the regular and
# the edge-case procedure use the same covariates. Under "hom", "region" and "time" a warning
# names the dropped covariates. Under "int" a warning is given only for the ATT(r,t)'s that
# depend on a dropped covariate. Under ccc = "add" no covariate is dropped, and a warning is
# given if the ATTs depend on which least-squares solution of the first stage is used.

contains <- function(message, text) grepl(text, message, fixed = TRUE)
dropped_warnings <- function(expr) {
  messages <- warnings_of(expr)
  messages[contains(messages, "were dropped") | contains(messages, "ccc = \"int\"")]
}
rank_warnings <- function(expr) {
  messages <- warnings_of(expr)
  messages[contains(messages, "has rank")]
}
panel_call <- function(data, covariates, ...) {
  didint("y", "region", "year", data, treated_regions = TREATED, treatment_times = TIMES, covariates = covariates, nperm = 9,
         seed = 1234, ...)
}
rgt_of <- function(data, covariates, ccc) quiet(panel_call(data, covariates, ccc = ccc, agg = "rgt"))$sub$att
region_number <- as.numeric(substr(PANEL$region, 2, 3))
with_z <- function(z) {
  data <- PANEL
  data$z <- as.numeric(z)
  data
}
in_cell <- PANEL$region == "s06" & PANEL$year == 2005
slopes_of <- function(first, r, year) first$fit$slopes[first$fit$region == r & first$fit$time == as_year_date(year), ]

# 2 regions x 2 periods with 20 observations per cell, region A treated in 2002 (common
# adoption, where the ATT is the difference in differences of the four lambdas), and
# x2 = 2 x1 + c_{r,t} with c = (0, 1, 3, -2): after demeaning within cells x2 is exactly 2 x1,
# but the two covariates differ by constants that are not additive in region and period.
two_by_two_panel <- function(scale = 1) {
  data <- data.frame(region = rep(c("A", "B"), each = 40), year = rep(c(2001, 2002, 2001, 2002), each = 20), stringsAsFactors = FALSE)
  i <- seq_len(80)
  a <- data$region == "A"
  late <- data$year == 2002
  data$x1 <- 2 * sin(12.9898 * i) + a + 0.5 * late
  data$x2 <- scale * (2 * data$x1 + rep(c(0, 1, 3, -2), each = 20))
  data$y <- 1 + a + 0.4 * late + 0.7 * data$x1 + 0.5 * (a & late) + 0.3 * sin(78.233 * i)
  data
}

# Under ccc = "int": the ATT(r,t)'s that depend on a covariate dropped from a cell's regression,
# with the treated region and period, the region and period of the cell, and the covariate
dropped_effects <- function(data, covariates) {
  first <- first_stage_of(data, "int", covariates, warn = FALSE)
  effects <- dropped_covariate_effects(first$fit, second_stage_of(first, data)$diff_df)
  data.frame(region = first$fit$region[effects$att], t = year_of(first$fit$time[effects$att]), cell_region = first$fit$region[effects$cell],
             cell_year = year_of(first$fit$time[effects$cell]), covariate = covariates[effects$covariate], stringsAsFactors = FALSE)
}

test_that("2 x 2 example: a covariate collinear with another up to cell-specific constants", {
  run <- function(scale = 1, covariates = COVARIATES, ...) panel_table(two_by_two_panel(scale), "A", 2002, covariates = covariates, ...)
  for (ccc in c("hom", "region", "time", "int")) {
    base <- run(ccc = ccc)$agg_att
    # x2 is dropped: the estimates are those with x1 alone, whatever the units of x2
    expect_close(base, run(ccc = ccc, covariates = "x1")$agg_att)
    for (scale in c(10, 100)) expect_close(run(scale, ccc = ccc)$agg_att, base)

    # The order of the covariates decides which one is dropped, and the estimate differs
    reversed <- run(ccc = ccc, covariates = c("x2", "x1"))$agg_att
    expect_close(reversed, run(ccc = ccc, covariates = "x2")$agg_att)
    expect_gt(abs(reversed - base), 1e-3)

    # One warning, which names the dropped covariate
    message <- dropped_warnings(didint("y", "region", "year", two_by_two_panel(), treated_regions = "A", treatment_times = 2002,
                                       ccc = ccc, covariates = COVARIATES, nperm = 9, seed = 1234))
    expect_length(message, 1)
    expect_true(contains(message, "x2") && !contains(message, "x1"))
    expect_true(contains(message, "order in which they are entered in 'covariates'"))

    # The edge-case procedure uses the same covariates: same lambdas and ATT, and its standard
    # error is computed, equal to the one with x1 alone
    edge <- run(ccc = ccc, edgecase = TRUE)
    expect_close(edge$agg_att, base)
    expect_true(is.finite(edge$se_agg_att) && edge$se_agg_att > 0)
    expect_relative(edge$se_agg_att, run(ccc = ccc, covariates = "x1", edgecase = TRUE)$se_agg_att)
    for (scale in c(1, 10, 100)) {
      stage <- function(edgecase) first_stage_of(two_by_two_panel(scale), ccc, COVARIATES, edgecase, "A", 2002, warn = FALSE)
      expect_close(stage(TRUE)$lambda_df$lambda, stage(FALSE)$lambda_df$lambda)
      expect_close(stage(TRUE)$fit$slopes, stage(FALSE)$fit$slopes)
      expect_true(all(stage(FALSE)$fit$slopes[, 2] == 0))
    }
  }
})

test_that("the estimates without collinear covariates match stored values", {
  # Aggregate ATT, cohort ATTs and the standard error of the aggregate ATT, from DiDInt.jl
  reference <- list(
    hom = c(0.32255093073673835, 0.4064516769203454, 0.3608603795575715, -0.1861596066093344, 0.08964016312937668),
    region = c(0.32434005687427997, 0.4118183131818078, 0.35860275841851486, -0.18725819074089992, 0.09095480699246158),
    time = c(0.34692742156698286, 0.40656155496421037, 0.3534909673855189, 0.05376169718720666, 0.055297047869979285),
    add = c(0.3455123412203705, 0.40744108833446363, 0.34248610921914313, 0.07364763960166432, 0.05414024433071098),
    int = c(0.30545835353863815, 0.3437628706680567, 0.3432756093706496, 0.005918601091867316, 0.05092743240024002))
  for (ccc in names(reference)) {
    messages <- warnings_of(result <- panel_call(PANEL, COVARIATES, ccc = ccc, agg = "cohort"))
    expect_relative(c(result$agg$att, result$sub$att, result$agg$se), reference[[ccc]], 1e-9)
    # No covariate is dropped as collinear, and "add" finds no rank deficiency beyond the
    # expected one. Under "int" one cell cannot use x2, which is binary and takes a single value
    # there, and the ATT(r,t)'s that use that cell are reported.
    messages <- messages[!contains(messages, "nperm")]
    if (ccc == "int") {
      expect_length(messages, 1)
      # x2 does not vary in that cell: only that reason is given, without the sentence on order
      expect_true(contains(messages, "6 ATT(r,t) estimates rest on the assumption"))
      expect_true(contains(messages, "certain region-period cells: x2.") && !contains(messages, "x1"))
      expect_true(contains(messages, "These covariates do not vary within those cells, so"))
      expect_false(contains(messages, "collinear") || contains(messages, "order"))
    } else {
      expect_length(messages, 0)
    }
    # A covariate may have any name, also one that looks like an internal column
    renamed <- PANEL
    names(renamed)[names(renamed) == "x2"] <- "x1_demeaned"
    expect_identical(quiet(panel_call(renamed, c("x1", "x1_demeaned"), ccc = ccc, agg = "cohort"))$sub$att, result$sub$att)
  }
})

test_that("ccc = \"int\": the covariate listed last is the one dropped in a cell", {
  # x2 is an exact linear function of x1 in one cell, with a much smaller scale than x1
  small <- PANEL
  small$x2[in_cell] <- 2 + 0.01 * small$x1[in_cell]
  result <- quiet(panel_call(small, COVARIATES, agg = "cohort"))
  expect_relative(c(result$agg$att, result$sub$att), c(0.3055077428073193, 0.343887425165474, 0.3432365661247329, 0.005918601091867316), 1e-9)

  # With a larger scale than x1 it is still x2 that is dropped in that cell, and with the
  # covariates listed the other way round it is x1. Elsewhere both covariates are kept.
  large <- PANEL
  large$x2[in_cell] <- 2 + 3 * large$x1[in_cell]
  first <- first_stage_of(large, "int", COVARIATES)
  unchanged <- first_stage_of(PANEL, "int", COVARIATES)
  expect_identical(slopes_of(first, "s06", 2005) == 0, c(FALSE, TRUE))
  expect_false(slopes_of(unchanged, "s06", 2005)[2] == 0)
  other <- !(first$fit$region == "s06" & first$fit$time == as_year_date(2005))
  expect_equal(first$fit$slopes[other, ], unchanged$fit$slopes[other, ])
  expect_identical(slopes_of(first_stage_of(large, "int", c("x2", "x1")), "s06", 2005) == 0, c(FALSE, TRUE))
  # The first stage itself does not warn. The ATT(r,t)'s that depend on the dropped covariate are
  # those that use the cell: s06 is a control, in period 2005 for the 2004 cohort and in the base
  # period 2005 of the 2006 cohort
  expect_length(warnings_of(first_stage_of(large, "int", COVARIATES)), 0)
  effects_in_cell <- function(effects) effects[effects$cell_region == "s06" & effects$cell_year == 2005, ]
  effects <- effects_in_cell(dropped_effects(large, COVARIATES))
  expect_setequal(paste(effects$region, effects$t), c("s01 2005", "s02 2005", paste("s03", 2006:2008), paste("s04", 2006:2008)))
  expect_true(all(effects$covariate == "x2"))
  expect_true(all(effects_in_cell(dropped_effects(large, c("x2", "x1")))$covariate == "x1"))
  expect_equal(nrow(effects_in_cell(dropped_effects(PANEL, COVARIATES))), 0)
  # Rescaling x2 changes nothing
  expect_close(rgt_of(transform(large, x2 = 1000 * x2), COVARIATES, "int"), rgt_of(large, COVARIATES, "int"))

  # A factor whose reference category "u" does not occur in one cell: the dummies of "v" and "w"
  # add up to one there, and the dummy listed last ("w") is dropped in that cell only
  data <- PANEL
  data$cat <- c("u", "v", "w")[1 + seq_len(nrow(data)) %% 3]
  data$cat[in_cell] <- c("v", "w", "w")[1 + seq_len(sum(in_cell)) %% 3]
  data$cat_v <- as.numeric(data$cat == "v")
  data$cat_w <- as.numeric(data$cat == "w")
  first <- first_stage_of(data, "int", c("cat_v", "cat_w"))
  expect_identical(slopes_of(first, "s06", 2005) == 0, c(FALSE, TRUE))
  expect_false(any(first$fit$slopes[other, ] == 0))
  message <- dropped_warnings(panel_call(data[!names(data) %in% c("cat_v", "cat_w")], "cat", ccc = "int", ref = c(cat = "u")))
  expect_length(message, 1)
  expect_true(contains(message, "cells: cat_w.") && !contains(message, "cat_v"))
  expect_true(contains(message, "are collinear with other covariates within those cells, so"))
  expect_true(contains(message, "order in which they are entered in 'covariates'"))

  # A cell with fewer observations than covariates plus one keeps at most (observations - 1)
  # covariates, the ones listed first
  tiny <- PANEL[!in_cell | cumsum(in_cell) <= 2, ]
  tiny$x3 <- tiny$x1^2
  slopes <- slopes_of(first_stage_of(tiny, "int", c("x1", "x2", "x3")), "s06", 2005)
  expect_identical(slopes == 0, c(FALSE, TRUE, TRUE))
})

test_that("covariates without within-cell variation are dropped", {
  data <- PANEL
  cell <- match(paste(data$region, data$year), unique(paste(data$region, data$year)))
  data$unemp <- round(3 + 6 * abs(sin(12.9898 * cell)), 1)
  covariates <- c("x1", "unemp", "x2")
  for (ccc in c("hom", "region", "time", "int")) {
    # unemp has slope 0 everywhere, and the other slopes are those without it
    slopes <- first_stage_of(data, ccc, covariates, warn = FALSE)$fit$slopes
    expect_true(all(slopes[, 2] == 0))
    expect_close(slopes[, c(1, 3)], first_stage_of(data, ccc, COVARIATES, warn = FALSE)$fit$slopes)
    # Under "hom", "region" and "time" the cell dummies absorb it: no warning
    if (ccc != "int") expect_length(dropped_warnings(panel_call(data, covariates, ccc = ccc)), 0)
  }
  # Under "int" every cell other than the treated one is evaluated at the treated cell's
  # covariate means, where unemp takes another value: the ATT(r,t)'s depend on it
  effects <- dropped_effects(data, covariates)
  expect_true("unemp" %in% effects$covariate && !"x1" %in% effects$covariate)
})

test_that("the pruning rule", {
  # A column of zeros is neither kept nor reported as collinear
  X <- cbind(c(1, -1, 2, -2), 0, c(2, -2, 4, -4), c(1, 1, -1, -1))
  rule <- function(X) {
    pruned <- prune_covariate_columns(X)
    list(kept = which(pruned$kept), collinear = which(pruned$collinear))
  }
  expect_identical(rule(X), list(kept = c(1L, 4L), collinear = 3L))
  # ... and it does not depend on the units of the columns
  expect_identical(rule(sweep(X, 2, c(1e-6, 1, 1e6, 1e3), "*")), rule(X))
  # A column that is nearly, but not within the tolerance, a combination of others is kept
  expect_identical(rule(cbind(X[, 1], X[, 1] + 1e-5 * X[, 4])), list(kept = 1:2, collinear = integer(0)))
  expect_identical(rule(cbind(X[, 1], X[, 1] + 1e-9 * X[, 4])), list(kept = 1L, collinear = 2L))
  # The basis of what the block leaves undetermined: a unit vector for a column of zeros, and
  # the coefficients of the linear combination for a collinear column
  basis <- null_space_basis(prune_covariate_columns(X))$vectors
  expect_equal(basis, rbind(c(0, 1, 0, 0), c(-2, 0, 1, 0)))
  expect_lt(max(abs(X %*% t(basis))), 1e-12)
})

test_that("ccc = \"int\": a warning only when a dropped covariate changes an ATT(r,t)", {
  # A cell's slopes are evaluated at the covariate means of the treated cell. A covariate dropped
  # from the cell's regression matters only if those means lie outside what the cell's own data
  # determine. x1 varies in every cell; z is added to it.
  int_warnings <- function(data, covariates) {
    messages <- warnings_of(panel_call(data, covariates, ccc = "int"))
    messages[contains(messages, "ccc = \"int\"")]
  }
  n_att <- length(rgt_of(PANEL, "x1", "int"))
  all_affected <- paste(n_att, "ATT(r,t) estimates rest on the assumption")
  z1 <- c("x1", "z")

  # No covariate is dropped: no warning
  expect_equal(nrow(dropped_effects(PANEL, "x1")), 0)
  expect_length(int_warnings(PANEL, "x1"), 0)
  # A covariate that has the same value in every cell: dropped in every cell, but no ATT(r,t)
  # depends on it
  same <- with_z(rep(4, nrow(PANEL)))
  expect_equal(nrow(dropped_effects(same, z1)), 0)
  expect_length(int_warnings(same, z1), 0)
  expect_close(rgt_of(same, z1, "int"), rgt_of(PANEL, "x1", "int"))

  # ... and one that takes a different value in every cell: every ATT(r,t) depends on it
  differ <- with_z(PANEL$year - 2000 + region_number)
  effects <- dropped_effects(differ, z1)
  expect_length(unique(paste(effects$region, effects$t)), n_att)
  expect_true(all(effects$covariate == "z"))
  # the treated cell itself is evaluated at its own means and is never listed
  expect_false(any(effects$region == effects$cell_region & effects$t == effects$cell_year))
  message <- int_warnings(differ, z1)
  expect_length(message, 1)
  expect_true(contains(message, all_affected) && contains(message, "cells: z.") && !contains(message, "x1"))
  expect_true(contains(message, "do not vary within those cells, so"))
  expect_true(contains(message, paste(" ATT(r,t)'s affected, by region and period: s01 (2004 to 2008); s02 (2004 to 2008);",
                                      "s03 (2006 to 2008); s04 (2006 to 2008); s05 (2007 to 2008).")))
  # A range stops at a period whose ATT(r,t) is not affected
  cells <- data.frame(region = c("a", "a", "a", "a", "b", "c"), t = c(4, 2, 3, 1, 3, 3), treat = c(1, 1, 1, 1, 1, 0), index_t = c(4, 2, 3, 1, 7, 11))
  expect_identical(affected_att_list(data.frame(att = c(7, 4, 2, 1, 2)), cells, as.character), "a (1 to 2, 4); b (3)")

  # A covariate that only depends on the period: the cells of period t share the treated cell's
  # value, the cells of the base period do not
  effects <- dropped_effects(with_z(PANEL$year), z1)
  expect_gt(nrow(effects), 0)
  expect_true(all(effects$cell_year != effects$t))

  # Collinear covariates whose relation also holds at the treated cell's means: no warning,
  # whatever the units and however large the constant
  for (relation in list(c(2, 3), c(2000, 3), c(2, 1e6))) {
    holds <- with_z(relation[1] * PANEL$x1 + relation[2])
    expect_equal(nrow(dropped_effects(holds, z1)), 0)
    expect_length(int_warnings(holds, z1), 0)
  }
  # Collinear within every cell, but with a constant that differs from cell to cell: the relation
  # does not hold at the treated cell's means, and the covariate listed last is named
  breaks <- with_z(2 * PANEL$x1 + sin(PANEL$year + 3 * region_number))
  effects <- dropped_effects(breaks, z1)
  expect_length(unique(paste(effects$region, effects$t)), n_att)
  expect_true(all(effects$covariate == "z"))
  expect_true(all(dropped_effects(breaks, c("z", "x1"))$covariate == "x1"))
  message <- int_warnings(breaks, z1)
  expect_length(message, 1)
  expect_true(contains(message, all_affected) && contains(message, "cells: z."))
  expect_true(contains(message, "are collinear with other covariates within those cells"))
  expect_true(contains(message, "order in which they are entered in 'covariates'"))
  # With both reasons (x2 does not vary in one cell of the panel), both are given and the
  # covariates are listed in the order of 'covariates'
  message <- int_warnings(breaks, c("x1", "x2", "z"))
  expect_length(message, 1)
  expect_true(contains(message, "cells: x2, z."))
  expect_true(contains(message, "do not vary within those cells or are collinear with other covariates there"))
  expect_true(contains(message, "order in which they are entered in 'covariates'"))
})

test_that("ccc = \"add\": rank deficiency beyond the split between regions and periods", {
  z1 <- c("x1", "z")
  add_warnings <- function(data, covariates = z1) rank_warnings(panel_call(data, covariates, ccc = "add"))
  add_att <- function(data, covariates = z1) rgt_of(data, covariates, "add")
  # A covariate that varies within every cell and is not related to x1
  noise <- 2 * sin(12.9898 * seq_len(nrow(PANEL)))

  # The ATT(r,t)'s of another least-squares solution of the first stage: the package's solution
  # with `move` added to the slopes of one region. The move must leave every fitted value
  # unchanged (checked here), so both solutions fit equally well.
  att_of_moved_solution <- function(data, region, move) {
    first <- first_stage_of(data, "add", z1)
    X <- as.matrix(data[z1])
    within <- X - apply(X, 2, function(x) ave(x, data$region, data$year))
    expect_lt(max(abs(within[data$region == region, ] %*% move)), 1e-8)
    moved <- first$fit$region == region
    first$lambda_df$lambda[moved] <- first$lambda_df$lambda[moved] - drop(first$fit$xbar[moved, ] %*% move)
    second_stage_of(first, data)$att_rt$att
  }
  # Well-behaved covariates: no warning
  expect_length(add_warnings(PANEL, COVARIATES), 0)
  expect_length(add_warnings(with_z(noise)), 0)

  # A covariate that is constant within the cells of one region and over time. That region's
  # slope is not determined, and any value of it shifts all of the region's lambdas by the same
  # amount, which cancels in its long differences: the lambdas are not unique, the ATTs are, and
  # nothing is said. This holds for a treated region and for a control region.
  for (region in c("s01", "s07")) {
    flat <- with_z(ifelse(PANEL$region == region, 5, noise))
    expect_gt(length(first_stage_of(flat, "add", z1)$fit$lambda_shifts), 0)
    expect_length(add_warnings(flat), 0)
    # another solution, with any slope of z in that region, gives the same ATTs
    expect_close(att_of_moved_solution(flat, region, c(0, 1)), add_att(flat))
  }

  # A covariate that is constant within each cell of one region but changes over time: the
  # lambdas of that region shift by different amounts, and the ATTs depend on the solution. For a
  # control region, every ATT(r,t) that uses it is affected.
  moving <- with_z(ifelse(PANEL$region == "s07", (PANEL$year - 2000)^2, noise))
  message <- add_warnings(moving)
  expect_length(message, 1)
  expect_true(contains(message, "ATT estimates are affected") && contains(message, "Covariates involved: z."))
  expect_gt(max(abs(att_of_moved_solution(moving, "s07", c(0, 1)) - add_att(moving))), 1e-3)

  # A covariate without any within-cell variation that differs across periods
  cell_level <- with_z(PANEL$year)
  message <- add_warnings(cell_level)
  expect_length(message, 1)
  expect_true(contains(message, "ATT estimates are affected"))
  # ... and one that is the same in every cell: it shifts the lambdas by amounts that are additive
  # in region and period, so the ATTs are unaffected
  constant <- with_z(rep(4, nrow(PANEL)))
  expect_length(add_warnings(constant), 0)
  expect_close(add_att(constant), add_att(PANEL, "x1"))

  # Covariates that are collinear within cells: unaffected if the relation is the same
  # everywhere, affected if its constant differs from cell to cell
  same_relation <- with_z(2 * PANEL$x1 + 3)
  expect_length(add_warnings(same_relation), 0)
  expect_close(att_of_moved_solution(same_relation, "s07", c(-2, 1)), add_att(same_relation))
  # ... also when the covariate has a large mean, so that demeaning leaves rounding error of about
  # 1e-10 of its size: the rank is decided by the same relative tolerance as the pruning rule, the
  # covariate counts as collinear, and the estimates do not depend on the order of the rows (which
  # changes the rounding, as another platform would)
  large_mean <- with_z(2 * PANEL$x1 + 1e6)
  expect_length(add_warnings(large_mean), 0)
  expect_close(add_att(large_mean), add_att(PANEL, "x1"), 1e-7)
  n <- nrow(PANEL)
  reordered <- large_mean[ifelse(seq_len(n) %% 2 == 1, (seq_len(n) + 1) %/% 2, n - seq_len(n) %/% 2 + 1), ]
  expect_close(add_att(reordered), add_att(large_mean), 1e-7)
  cell_constants <- with_z(2 * PANEL$x1 + sin(PANEL$year + 3 * region_number))
  message <- add_warnings(cell_constants)
  expect_length(message, 1)
  expect_true(contains(message, "ATT estimates are affected"))
  expect_gt(max(abs(att_of_moved_solution(cell_constants, "s07", c(-2, 1)) - add_att(cell_constants))), 1e-3)

  # The warning is given once, and not again by the true jackknife's re-estimations
  expect_length(rank_warnings(panel_call(cell_level, z1, ccc = "add", truejack = TRUE)), 1)

  # didint_plot() shows the lambdas themselves and says when they are not uniquely determined
  plot_warnings <- function(data) {
    rank_warnings(didint_plot("y", "region", "year", data, treated_regions = TREATED, treatment_times = TIMES, ccc = "add", covariates = z1))
  }
  expect_length(plot_warnings(with_z(noise)), 0)
  message <- plot_warnings(cell_level)
  expect_length(message, 1)
  expect_true(contains(message, "not uniquely determined"))
})

test_that("the change in the ATT(r,t)'s when the lambdas move", {
  # A shift that is the same in every period of a region cancels, and a shift of a control's
  # lambda in period t moves the ATTs of that period by its share of the control weights
  first <- first_stage_of(PANEL, "add", "x1")
  diff_df <- second_stage_of(first, PANEL)$diff_df
  by_region <- ifelse(first$fit$region == "s07", 3, ifelse(first$fit$region == "s01", -2, 0))
  expect_lt(max(abs(additive_att_shifts(by_region, diff_df, "both"))), 1e-12)
  one_cell <- (first$fit$region == "s07" & first$fit$time == as_year_date(2006)) + 0
  treated <- diff_df[diff_df$treat == 1, ]
  # s07 is a control: period 2006 is t for the ATT(r,2006)'s and the base period of the 2007
  # cohort
  expected <- ((year_of(treated$g1) == 2006) - (year_of(treated$t) == 2006)) / length(CONTROLS)
  expect_close(additive_att_shifts(one_cell, diff_df, "none"), expected, 1e-12)
})

test_that("a panel that falls apart into groups of regions observed in disjoint sets of periods", {
  # The expected rank under ccc = "add" is one less per covariate and group
  components <- function(regions, years) {
    count_panel_components(cell_index(data.frame(region_71X9yTx = regions, time_dmG5fpM = as_year_date(years), stringsAsFactors = FALSE)))
  }
  expect_equal(components(c("A", "A", "B", "B"), c(2001, 2002, 2001, 2002)), 1)
  expect_equal(components(c("A", "A", "B", "C", "C"), c(2001, 2002, 2002, 2003, 2004)), 2)
  expect_equal(components(c("A", "B", "C"), 2001:2003), 3)
  split_panel <- PANEL[(PANEL$region <= "s06") == (PANEL$year <= 2004), ]
  expect_length(rank_warnings(first <- first_stage_of(split_panel, "add", COVARIATES)), 0)
  expect_length(first$fit$lambda_shifts, 0)
})

test_that("the true jackknife re-estimates with its own pruning, without repeating warnings", {
  # x3 is collinear with x1 within cells; each jackknife replicate drops it as the full sample
  # does, so the jackknife standard error is the one with x1 alone
  data <- PANEL
  data$x3 <- 2 * data$x1 + sin(data$year + 3)
  for (ccc in c("hom", "time")) {
    run <- function(covariates) panel_call(data, covariates, ccc = ccc, agg = "cohort", truejack = TRUE)
    expect_length(dropped_warnings(with_x3 <- run(c("x1", "x3"))), 1)
    only_x1 <- quiet(run("x1"))
    expect_relative(with_x3$agg$att, only_x1$agg$att)
    expect_relative(with_x3$agg$jknife_se, only_x1$agg$jknife_se)
  }
})

test_that("add equals the regression with dummies when cells have fewer observations than covariates", {
  # Three observations per cell and four covariates: demeaning leaves at most two directions per cell, and
  # what is left of the other covariates is rounding error, which must not enter the slopes
  set.seed(20)
  data <- expand.grid(copy = 1:3, year = 2001:2006, region = sprintf("r%02d", 1:12), stringsAsFactors = FALSE)
  covariates <- paste0("v", 1:4)
  for (v in covariates) data[[v]] <- rnorm(nrow(data), 5)
  data$y <- rnorm(nrow(data)) + data$v1 - data$v3
  cell <- factor(paste(data$region, data$year))
  design <- cbind(model.matrix(~ 0 + cell), do.call(cbind, lapply(covariates, function(v) {
    data[[v]] * cbind(model.matrix(~ 0 + region, data), model.matrix(~ 0 + factor(year), data))
  })))
  beta <- qr.coef(qr(design), data$y)[seq_len(nlevels(cell))]
  names(beta) <- levels(cell)
  change <- function(r, t) beta[[paste(r, t)]] - beta[[paste(r, 2003)]]
  expected <- sapply(2004:2006, function(t) change("r01", t) - mean(sapply(sprintf("r%02d", 3:12), change, t = t)))
  result <- quiet(didint("y", "region", "year", data, treated_regions = c("r01", "r02"), treatment_times = c(2004, 2005),
                         covariates = covariates, ccc = "add", weighting = "none", agg = "rgt", nperm = 9, seed = 1))
  expect_equal(result$att_rt$att[result$att_rt$region == "r01"], expected, tolerance = 1e-9)
})
