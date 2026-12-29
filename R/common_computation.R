###########################################################################################
# common_computation.R: the first stage, shared by didint() and didint_plot()             #
#                                                                                         #
#   Section 1: Least squares and HC covariance estimators                                 #
#   Section 2: First-stage results beyond the lambdas (the covariate fit)                 #
#   Section 3: The first stage: lambda_{r,t} for every region and period                  #
#   Section 4: The first stage with covariances, for edge-case standard errors            #
#                                                                                         #
# The first stage of DID-INT (Karim & Webb 2026, eq. 45) is the regression                #
#   Y_i = sum_{r,t} lambda_{r,t} I(r,t) + f(X_i) + e_i,                                   #
# where I(r,t) marks the observations of region r in period t (a "cell") and f(X) is      #
# linear in the covariates with slopes that are common to all cells ("hom"), vary by      #
# region ("region"), by period ("time"), by region plus period ("add") or by cell ("int").#
# lambda_{r,t} is the covariate-adjusted mean outcome of the cell.                        #
#                                                                                         #
# Everything here works on all cells at once: rows are assigned a cell number, and sums   #
# over cells (or over regions or periods) are computed with rowsum().                     #
###########################################################################################


###########################################################################################
# Section 1: Least squares and HC covariance estimators                                   #
###########################################################################################

safe_solve <- function(X, Y) {

  # Least-squares coefficients of Y on X, or NA (with a warning) if they cannot be computed
  tryCatch(qr.coef(qr(X, tol = 1e-12), Y), error = function(e) {
    warning(conditionMessage(e), call. = FALSE)
    rep(NA_real_, ncol(X))
  })
}

hc_omega <- function(resid, h, n, k, hc) {

  # Diagonal of the matrix Omega of the HC covariance estimators below, from the residuals and
  # the leverages h (the diagonal of the hat matrix) of a regression with n rows and k
  # coefficients. n and k can differ by row, when several regressions are handled at once.
  omega <- switch(hc,
    hc0 = resid^2,
    hc1 = (n / (n - k)) * resid^2,
    hc2 = resid^2 / (1 - h),
    hc3 = resid^2 / (1 - h)^2,
    # k / n is the mean of the leverages. Rounding can put a leverage of 1 slightly above 1;
    # without pmax the power of a negative base would be NaN
    hc4 = resid^2 / pmax(1 - h, 0)^pmin(4, h / (k / n))
  )

  # A row with leverage 1 (such as the single treated row of an ATT(r,t) regression) leaves
  # HC2-HC4 undefined. Rounding can put h a hair below 1 and turn 0/0 into an arbitrary
  # finite number, so such rows are set to NaN and the SE is NaN.
  if (hc %in% c("hc2", "hc3", "hc4")) {
    omega[h > 1 - 1e-10] <- NaN
  }
  omega
}

compute_hc_covariance <- function(X, resid, hc) {

  # Heteroskedasticity-consistent covariance matrix of least-squares coefficients,
  # (X'X)^-1 X' Omega X (X'X)^-1 with Omega diagonal: HC0 (White 1980), HC1-HC3 (MacKinnon &
  # White 1985) or HC4 (Cribari-Neto 2004)
  XXinv <- solve(crossprod(X), tol = 0)
  XXXinv <- X %*% XXinv
  h <- rowSums(XXXinv * X)
  omega_diag <- hc_omega(resid, h, nrow(X), ncol(X), hc)
  crossprod(XXXinv, omega_diag * XXXinv)
}


###########################################################################################
# Section 2: First-stage results beyond the lambdas (the covariate fit)                   #
###########################################################################################

# The first stage returns its estimates other than the cell intercepts lambda as a list, the
# "covariate fit". The cells are numbered from 1, sorted by region and period, and every element
# with one row per cell is in that order:
#   covariates       names of the covariates, in the order of the columns below
#   region, time     region and period (a Date) of every cell
#   n                number of observations of every cell
#   slopes           covariate slopes gamma_{r,t} implied by the ccc (0 for a covariate dropped
#                    in that cell)
#   xbar             covariate means of the cell; the integrated long differences need both
#                    (Karim & Webb 2026, eqs. 46-47)
#   cell_vcov        for the cells of an edge case under ccc = "int", the HC covariance of
#                    (lambda, gamma) from the cell's regression, which edge_case_se_integrated
#                    needs (a list indexed by the cell number)
# The other elements describe what the data leave undetermined:
#   null_space       under ccc = "int", for every cell whose regression drops covariates, the
#                    directions in which that cell's slopes can move without changing its fit
#                    (see null_space_basis)
#   covariate_scale  the root mean square of every covariate over the data, the unit in which
#                    differences between covariate means are judged (see
#                    dropped_covariate_effects)
#   lambda_shifts    under ccc = "add", for every direction in which the additive slopes are
#                    undetermined and the lambdas change, the change in every cell's lambda and
#                    the covariates involved (see additive_lambda_shifts)
#   additive_rank    the rank of the first-stage design and the rank expected; empty, as
#                    lambda_shifts, when the lambdas are uniquely determined

# Number of the cell of each region (string) and period (Date), or NA if it is not observed
find_cell <- function(fit, region, time) {
  cell_position(fit$region, fit$time, region, time)
}

# Position of each (region, time) pair among the pairs (regions, times), or NA
cell_position <- function(regions, times, region, time) {
  region_names <- unique(regions)
  base <- length(region_names) + 1
  code <- function(r, t) match(r, region_names) + base * as.numeric(t)
  match(code(region, time), code(regions, times), incomparables = NA)
}

# Relative tolerance of the checks of what the data leave undetermined (dropped_covariate_effects
# under ccc = "int", additive_lambda_shifts and additive_att_shifts under ccc = "add"):
# a change smaller than this share of the size of the quantities involved counts as zero
IDENTIFICATION_RTOL <- 1e-8


###########################################################################################
# Section 3: The first stage: lambda_{r,t} for every region and period                    #
###########################################################################################

cell_index <- function(data) {

  # The cells (region, period) of the data, numbered in the order of their region and period:
  #   cell          the cell of every observation
  #   regions, dates  the distinct regions and periods, sorted
  #   region, date  the region and period of every cell, as positions in `regions` and `dates`
  #   n             the number of observations of every cell
  regions <- sort(unique(data$region_71X9yTx), method = "radix")
  dates <- sort(unique(data$time_dmG5fpM))
  code <- (match(data$region_71X9yTx, regions) - 1) * length(dates) + date_index(data$time_dmG5fpM, dates)
  codes <- sort(unique(code))
  cell <- match(code, codes)
  list(cell = cell, regions = regions, dates = dates,
       region = as.integer((codes - 1) %/% length(dates) + 1), date = as.integer((codes - 1) %% length(dates) + 1),
       n = tabulate(cell, length(codes)))
}

# Sums of the rows of a matrix (or of the elements of a vector) within blocks 1, 2, ..., all of
# which must occur in `block`
block_sums <- function(x, block) {
  sums <- rowsum(x, block, reorder = TRUE)
  dimnames(sums) <- NULL
  if (is.matrix(x)) sums else sums[, 1]
}

covariate_matrix <- function(data, covariates) {
  matrix(as.numeric(unlist(unclass(data)[covariates], use.names = FALSE)), nrow = nrow(data), ncol = length(covariates))
}

first_stage <- function(data_working, ccc, covariates_to_include, hc, edgecase,
                        treatment_times = NULL, match_to_these_dates = NULL, treated_regions = NULL,
                        use_pre_controls = FALSE, common_adoption = FALSE, warn = TRUE) {

  # Estimate lambda_{r,t} for every cell under the chosen ccc (Karim & Webb 2026, eq. 45).
  # Returns a list with
  #   lambda_df    one row per cell: region, time, lambda, lambda_index, ccc
  #   vcov_lambda  the covariance matrix of the lambdas, indexed by lambda_index. It is only
  #                computed with `edgecase`, for the cells that an edge-case standard error
  #                needs (zero elsewhere); otherwise it is NULL
  #   fit          the covariate slopes and covariate means of every cell (see Section 2)
  # The lambdas are not estimated from the one large regression. The slopes are estimated from
  # outcomes and covariates demeaned within cells (the Frisch-Waugh-Lovell theorem) and
  # lambda_{r,t} = ybar_{r,t} - gamma' xbar_{r,t}, which gives the lambdas of the large
  # regression. Under "int" this is each cell's own regression.
  # `warn = FALSE` silences the warnings about collinear covariates (used when the first
  # stage is re-estimated for the jackknife, after the full sample has been reported on).

  # Outcome and covariate means of every cell
  cells <- cell_index(data_working)
  y <- data_working$outcome_71X9yTx
  X <- covariate_matrix(data_working, covariates_to_include)
  p <- ncol(X)
  ybar <- block_sums(y, cells$cell) / cells$n
  xbar <- if (p > 0) block_sums(X, cells$cell) / cells$n else matrix(0, length(cells$n), 0)
  fit <- list(covariates = covariates_to_include, region = cells$regions[cells$region], time = cells$dates[cells$date],
              n = cells$n, slopes = matrix(0, length(cells$n), p), xbar = xbar, cell_vcov = list(),
              null_space = NULL, covariate_scale = numeric(0), lambda_shifts = list(), additive_rank = NULL)

  # With covariates: the outcome and the covariates demeaned within cells, the covariates that
  # each slope block keeps, and the slopes of every cell. The kept covariates are determined
  # once, here, and used by the regular and the edge-case procedure alike, so that both
  # estimate the same model.
  # Without covariate adjustment (no covariates, or ccc = "none", which is used by didint_plot)
  # the slopes stay zero and lambda is the cell mean of the outcome.
  # (demean_covariates makes the demeaned outcome exactly zero in a cell where it is constant)
  demeaned <- list(y = demean_covariates(cbind(y), cells$cell, cbind(ybar))[, 1], X = X, block = cells$cell, orthogonal = NULL)
  if (ccc != "none" && p > 0) {
    demeaned$X <- demean_covariates(X, cells$cell, xbar)
    fit$covariate_scale <- sqrt(colMeans(X^2))
    if (ccc == "add") {
      additive <- estimate_additive_slopes(demeaned, cells, null_space = warn)
      fit$slopes <- additive$gamma_regions[cells$region, , drop = FALSE] + additive$gamma_times[cells$date, , drop = FALSE]
      # What the data leave undetermined beyond the split of the slopes between regions and periods
      if (warn) {
        fit <- additive_lambda_shifts(fit, additive, cells)
      }
    } else {
      block_of_cell <- slope_block(ccc, cells)
      demeaned$block <- block_of_cell[cells$cell]
      demeaned$orthogonal <- kept_covariates(demeaned, ccc, covariates_to_include, cells, warn = warn)
      # Under "int": what the cells that drop covariates leave undetermined, for the check
      # of which ATT(r,t)'s that affects (warn_dropped_covariates_int)
      if (ccc == "int") {
        fit$null_space <- null_space_basis(demeaned$orthogonal)
      }
      fit$slopes <- estimate_slopes(demeaned)[block_of_cell, , drop = FALSE]
    }
  }

  lambda <- ybar - rowSums(fit$slopes * xbar)
  lambda_df <- data.frame(region = fit$region, time = fit$time, lambda = lambda, lambda_index = seq_along(lambda),
                          ccc = ccc, stringsAsFactors = FALSE)

  # With `edgecase`, the cells behind an ATT(r,t) with a single control (if there are any) get
  # the covariances of their lambdas from first_stage_edgecase, together with every cell that
  # shares slopes with them. Under common adoption the edge case is another one (see
  # find_edgecase_cells_common).
  vcov_lambda <- NULL
  if (edgecase) {
    edgecase_cells <- if (common_adoption) {
      find_edgecase_cells_common(cells, treated_regions)
    } else {
      find_edgecase_cells(cells, treated_regions, treatment_times, match_to_these_dates, use_pre_controls)
    }
    if (length(edgecase_cells) > 0) {
      # The size of the largest term of the fit of each observation, for the rounding error in its residual
      demeaned$term_size <- pmax(abs(y), abs(lambda)[cells$cell])
      for (j in seq_len(p)) {
        demeaned$term_size <- pmax(demeaned$term_size, abs(X[, j] * fit$slopes[cells$cell, j]))
      }
      covariances <- first_stage_edgecase(demeaned, ccc, cells, edgecase_cells, hc, fit)
      vcov_lambda <- covariances$vcov_lambda
      fit$cell_vcov <- covariances$cell_vcov
    }
  }
  list(lambda_df = lambda_df, vcov_lambda = vcov_lambda, fit = fit)
}

demean_covariates <- function(X, cell, xbar) {

  # Every covariate demeaned within cells.
  # A covariate that does not vary within a cell (for example one measured at the region-period
  # level) is absorbed by the cell dummies. Its demeaned values are set to exactly zero:
  # subtracting the mean of identical values can leave rounding noise of about 1e-17, and a
  # regression on a column of pure rounding noise returns an arbitrary slope.
  first_row <- match(seq_len(nrow(xbar)), cell)
  constant <- block_sums((X != X[first_row[cell], , drop = FALSE]) + 0, cell) == 0
  demeaned <- X - xbar[cell, , drop = FALSE]
  if (any(constant)) {
    demeaned[constant[cell, , drop = FALSE]] <- 0
  }
  demeaned
}

estimate_slopes <- function(demeaned) {

  # ccc = "hom", "region", "time" or "int": the slopes of every slope block (one row per block),
  # from the regression of the demeaned outcome on the block's kept covariates, demeaned; there
  # is no intercept, as both sides are demeaned. The kept covariates are linearly independent,
  # so the least-squares solution is unique. A covariate that is not kept has slope 0.
  # With the covariates orthogonalized as X = Q R (prune_covariate_columns) the slopes solve
  # R gamma = Q'y.
  back_substitute(demeaned$orthogonal, block_sums(demeaned$orthogonal$Q * demeaned$y, demeaned$block))
}

back_substitute <- function(orthogonal, rhs, block = seq_len(nrow(rhs))) {

  # Solve R b = rhs[i, ] for every row i of rhs, with R the upper triangular matrix of the block
  # block[i] and with b zero in the positions of the columns that the block does not keep
  p <- ncol(rhs)
  R <- orthogonal$R
  solution <- matrix(0, nrow(rhs), p)
  for (j in rev(seq_len(p))) {
    value <- rhs[, j]
    for (k in seq_len(p - j) + j) {
      value <- value - R[block, j, k] * solution[, k]
    }
    kept <- orthogonal$kept[block, j]
    solution[kept, j] <- value[kept] / R[block, j, j][kept]
  }
  solution
}

estimate_additive_slopes <- function(demeaned, cells, null_space = TRUE) {

  # ccc = "add": region slopes gamma_r and period slopes gamma_t are estimated jointly, from the
  # regression of the demeaned outcome on a design with one block of covariate columns per
  # region followed by one per period. An observation of region r in period t has its demeaned
  # covariates in the block of r and in the block of t.
  # This design is always rank deficient: adding a constant to every region's slope of a
  # covariate and subtracting it from every period's slope leaves the slope of every cell,
  # gamma_r + gamma_t, unchanged. Every least-squares solution therefore gives the same
  # lambdas, and no covariate is dropped. The solution returned is a basic one: the coefficients
  # of the columns that are linearly dependent on the columns before them are zero.
  # The regression is solved in three steps that never build the large design:
  #   1. The rows of a cell are replaced by the triangular factor of its covariates (at most
  #      one row per covariate), which leaves the least-squares problem unchanged.
  #   2. The region columns are orthogonalized. Each occurs in the rows of one region only, so
  #      all regions are handled at once.
  #   3. The period columns, after removing what the region columns explain, are reduced to one
  #      triangular matrix, region by region, and orthogonalized.
  # A column counts as linearly dependent on the columns before it when less than
  # COLLINEARITY_RTOL of it (in norm) is left once they are removed: the same scale-free rule as
  # prune_covariate_columns. (With a much smaller tolerance, rounding error in demeaning, for
  # example of a covariate with a large mean that is collinear with another, would count as a
  # genuine covariate.)
  # Returns a list with
  #   gamma_regions, gamma_times  the slopes, as matrices with one row per region and period
  #   directions           a basis of the directions in which the solution can move without
  #                        changing the fit, each a list with d_regions and d_times, in the
  #                        layout of the slopes (only computed with `null_space = TRUE`;
  #                        additive_lambda_shifts uses it)
  #   rank, expected_rank  the rank of the design and the rank that the split between regions
  #                        and periods alone would leave
  n_regions <- length(cells$regions)
  n_times <- length(cells$dates)
  n_cells <- length(cells$n)
  p <- ncol(demeaned$X)

  # Step 1. X = Q R in every cell: rows (cell, i) with covariates R[i, ] and outcome Q[, i]'y.
  # The tolerance only drops what is left of a column that is dependent on the columns before
  # it to machine precision, as in a cell with no more observations than covariates. That
  # remainder is rounding error, which is not orthogonal to the earlier columns: as a column
  # of Q it would spoil the projection of the columns after it.
  within <- prune_covariate_columns(demeaned$X, cells$cell, n_cells, rtol = 1e-14)
  row_cell <- rep(seq_len(n_cells), times = p)
  rows_x <- matrix(aperm(within$R, c(1, 2, 3)), n_cells * p, p)
  rows_y <- as.vector(block_sums(within$Q * demeaned$y, cells$cell))
  nonzero <- rowSums(rows_x != 0) > 0 | seq_along(rows_y) <= n_cells
  row_cell <- row_cell[nonzero]
  rows_x <- rows_x[nonzero, , drop = FALSE]
  rows_y <- rows_y[nonzero]
  row_region <- cells$region[row_cell]
  row_time <- cells$date[row_cell]

  # Step 2. The region columns
  by_region <- prune_covariate_columns(rows_x, row_region, n_regions)

  # What the region columns leave of the columns of a matrix with the given rows
  remove_regions <- function(D, rows) {
    for (pass in 1:2) {
      for (j in seq_len(p)) {
        q <- by_region$Q[rows, j]
        coefficients <- rowsum(q * D, row_region[rows], reorder = TRUE)
        D <- D - q * coefficients[match(row_region[rows], as.integer(rownames(coefficients))), , drop = FALSE]
      }
    }
    D
  }

  # Step 3. The period columns, and the outcome as the last column. Column (t - 1) p + j holds
  # covariate j in the rows of period t.
  n_columns <- n_times * p
  triangle <- matrix(0, 0, n_columns + 1)
  chunk <- (cumsum(as.numeric(tabulate(row_region, n_regions)) * n_columns) %/% 2e6)[row_region]
  for (rows in split(seq_along(row_region), chunk)) {
    D <- matrix(0, length(rows), n_columns + 1)
    for (j in seq_len(p)) {
      D[cbind(seq_along(rows), (row_time[rows] - 1) * p + j)] <- rows_x[rows, j]
    }
    D[, n_columns + 1] <- rows_y[rows]
    triangle <- qr.R(qr(rbind(triangle, remove_regions(D, rows)), tol = 0))
  }
  column_norms <- as.vector(t(sqrt(block_sums(rows_x^2, row_time))))
  by_time <- prune_covariate_columns(triangle[, seq_len(n_columns), drop = FALSE], norms = column_norms)
  gamma_times <- as.vector(back_substitute(by_time, crossprod(triangle[, n_columns + 1], by_time$Q)))

  # The region slopes that go with given period slopes (as rows by period) and outcomes
  region_slopes <- function(period_slopes, outcome) {
    left <- outcome - rowSums(rows_x * period_slopes[row_time, , drop = FALSE])
    back_substitute(by_region, block_sums(by_region$Q * left, row_region))
  }
  by_period <- function(coefficients) matrix(coefficients, n_times, p, byrow = TRUE)
  gamma_times <- by_period(gamma_times)
  gamma_regions <- region_slopes(gamma_times, rows_y)

  # The null space: one direction per dependent column
  directions <- list()
  if (null_space) {
    for (free in split_rows(null_space_basis(by_region))) {
      d_regions <- matrix(0, n_regions, p)
      d_regions[free$block, ] <- free$vector
      directions <- c(directions, list(list(d_regions = d_regions, d_times = matrix(0, n_times, p))))
    }
    for (free in split_rows(null_space_basis(by_time))) {
      d_times <- by_period(free$vector)
      directions <- c(directions, list(list(d_regions = region_slopes(d_times, 0), d_times = d_times)))
    }
  }

  # The split between regions and periods costs one rank per covariate and per connected
  # component of the graph that links each region to the periods it is observed in (one
  # component, unless the panel falls apart into groups of regions observed in disjoint sets
  # of periods)
  components <- if (null_space) count_panel_components(cells) else 1
  list(gamma_regions = gamma_regions, gamma_times = gamma_times, directions = directions,
       rank = sum(by_region$kept) + sum(by_time$kept),
       expected_rank = p * (n_regions + n_times - components))
}

additive_lambda_shifts <- function(fit, additive, cells) {

  # ccc = "add": find the directions in which the least-squares solution is undetermined and
  # that change the lambdas, and record them in `fit`.
  # Moving the solution along a null-space direction d changes the slopes of cell (r,t) by
  # d_r + d_t and its lambda by -(d_r + d_t)' xbar_{r,t}. For the split between regions and
  # periods d_r + d_t = 0 in every cell, so the lambdas do not change: that direction is
  # harmless and is skipped. Any other direction changes some lambdas; whether it changes
  # an ATT is checked once the ATT(r,t)'s are known (warn_additive_identification).
  # A lambda counts as changed when the change exceeds IDENTIFICATION_RTOL times
  # sum_i w_i scale_i, with w_i the largest entry of d for covariate i and scale_i the root
  # mean square of covariate i over the data. The covariates recorded as involved are those
  # whose own term of the change, (d_r + d_t)_i xbar_i, exceeds the same threshold in some cell.
  for (direction in additive$directions) {
    weight <- pmax(column_max(abs(direction$d_regions)), column_max(abs(direction$d_times)))

    # Each covariate's term of the change in every cell's lambda, and the changes themselves
    terms <- (direction$d_regions[cells$region, , drop = FALSE] + direction$d_times[cells$date, , drop = FALSE]) * fit$xbar
    shift <- -rowSums(terms)
    threshold <- IDENTIFICATION_RTOL * sum(weight * fit$covariate_scale)
    if (max(abs(shift)) > threshold) {
      involved <- fit$covariates[column_max(abs(terms)) > threshold]
      fit$lambda_shifts <- c(fit$lambda_shifts, list(list(shift = shift, covariates = involved)))
    }
  }
  if (length(fit$lambda_shifts) > 0) {
    fit$additive_rank <- c(additive$rank, additive$expected_rank)
  }
  fit
}

column_max <- function(x) vapply(seq_len(ncol(x)), function(j) max(x[, j]), 0)

period_groups <- function(linked) {

  # `linked` is a logical matrix with a row per region and a column per period. In the graph whose
  # nodes are the regions and the periods, with a link between a region and every period it is
  # observed in, the connected component of every period, as the number of the component's first
  # period. Regions and periods take the smallest label among their neighbours until nothing
  # changes; a period without any region is its own component.
  group <- seq_len(ncol(linked))
  used <- colSums(linked) > 0
  if (any(rowSums(linked) == sum(used))) {
    # A region observed in every period links them all
    group[used] <- which(used)[1]
    return(group)
  }
  repeat {
    region_group <- rep(Inf, nrow(linked))
    for (t in which(used)) {
      region_group[linked[, t]] <- pmin(region_group[linked[, t]], group[t])
    }
    new_group <- group
    for (t in which(used)) {
      new_group[t] <- min(region_group[linked[, t]])
    }
    if (all(new_group == group)) {
      return(group)
    }
    group <- new_group
  }
}

count_panel_components <- function(cells) {

  # Number of connected components of that graph for the cells of the data
  linked <- matrix(FALSE, length(cells$regions), length(cells$dates))
  linked[cbind(cells$region, cells$date)] <- TRUE
  length(unique(period_groups(linked)))
}

# Relative tolerance of the collinearity rule in prune_covariate_columns: a covariate is
# dropped when less than this share of it (in norm) is left after removing what the
# covariates before it explain. 1e-7 is also the tolerance of lm().
COLLINEARITY_RTOL <- 1e-7

# Relative tolerance for a cell that an edge-case regression fits exactly (first_stage_edgecase):
# residuals below this share of the largest term of the fit are rounding error
EXACT_FIT_RTOL <- 1e-11

# The slope block of every cell, numbered from 1: the observations that share one set of
# covariate slopes are all the data ("hom"), a region ("region"), a period ("time") or a cell
# ("int")
slope_block <- function(ccc, cells) {
  switch(ccc, hom = rep(1L, length(cells$n)), region = cells$region, time = cells$date, int = seq_along(cells$n))
}

kept_covariates <- function(demeaned, ccc, covariates, cells, warn = TRUE) {

  # The covariates that each slope block keeps under ccc = "hom", "region", "time" and "int",
  # with the kept covariates orthogonalized (see prune_covariate_columns).
  # When the demeaned covariates of a block are linearly dependent, its slopes, and with them
  # the lambdas, are not determined by the data. The ATTs would only be unaffected if the
  # lambdas could change by amounts that are additive in region and period, which cancel in
  # the long differences; collinear covariates do not have that form in general. Redundant
  # covariates are therefore dropped, by the rule of prune_covariate_columns, and have slope
  # 0 in that block.
  # Under "hom", "region" and "time" a warning names every covariate that was dropped although
  # it varies within cells.
  # Under "int" the block is a cell and demeaning within the cell is centering at the cell
  # means, as needed for a regression with an intercept: covariates can be collinear with the
  # intercept without being collinear with each other (the dummies of a factor whose
  # reference category does not occur in the cell add up to one). No warning is given here:
  # whether a dropped covariate affects an ATT(r,t) depends on where the cell's slopes are
  # evaluated, which is checked once the ATT(r,t)'s are known (warn_dropped_covariates_int).
  # ccc = "add" keeps every covariate (see estimate_additive_slopes).
  orthogonal <- prune_covariate_columns(demeaned$X, demeaned$block, max(demeaned$block))
  if (warn && ccc != "int" && any(orthogonal$collinear)) {
    # Blocks in the order in which they appear in the data
    labels <- switch(ccc, hom = "", region = cells$regions, time = format(cells$dates))
    appearance <- unique(demeaned$block)
    collinear_blocks <- lapply(seq_along(covariates), function(j) {
      labels[appearance[orthogonal$collinear[appearance, j]]]
    })
    warn_collinear_covariates(covariates, collinear_blocks, ccc)
  }
  orthogonal
}

prune_covariate_columns <- function(X, block = rep(1L, nrow(X)), n_blocks = 1, norms = NULL,
                                    rtol = COLLINEARITY_RTOL) {

  # Which columns of X (covariates demeaned within cells) to keep in each block of rows, going
  # through them in order, which is the order in which the user listed the covariates
  # (with the dummies of a factor in its place). A column is kept if it is not, up to the
  # relative tolerance `rtol`, a linear combination of the columns kept before it:
  # the norm of what is left of it after projecting on those columns must exceed the
  # tolerance times its own norm (or `norms`, if given). This is a Gram-Schmidt
  # orthogonalization without column pivoting, so the decision does not depend on the units of
  # the covariates, only on their order. (Each column is orthogonalized twice, which keeps the
  # result accurate to rounding error when columns are nearly dependent.)
  # All blocks are handled at once. Returns a list with
  #   kept, collinear  which columns are kept and which are dropped as collinear, as logical
  #                    matrices with one row per block. A column of zeros (a covariate without
  #                    any within-cell variation in the block, which the cell dummies absorb)
  #                    is in neither.
  #   Q                the kept columns orthonormalized within blocks (0 for the others)
  #   R                R[b, , ] is the triangular matrix of block b, with X = Q R there
  p <- ncol(X)
  kept <- collinear <- matrix(FALSE, n_blocks, p)
  Q <- matrix(0, nrow(X), p)
  R <- array(0, c(n_blocks, p, p))
  one_block <- n_blocks == 1
  for (j in seq_len(p)) {
    column <- X[, j]
    column_norm <- sqrt(block_sums(column^2, block))
    if (j > 1) {
      before <- seq_len(j - 1)
      Q_before <- Q[, before, drop = FALSE]
      for (pass in 1:2) {
        if (one_block) {
          coefficients <- crossprod(column, Q_before)
          column <- column - as.vector(Q_before %*% t(coefficients))
        } else {
          coefficients <- block_sums(Q_before * column, block)
          column <- column - rowSums(Q_before * coefficients[block, , drop = FALSE])
        }
        R[, before, j] <- R[, before, j] + as.vector(coefficients)
      }
    }
    remainder <- sqrt(block_sums(column^2, block))
    reference <- if (is.null(norms)) column_norm else norms[j]
    kept[, j] <- reference > 0 & remainder > rtol * reference
    collinear[, j] <- reference > 0 & !kept[, j]
    scale <- ifelse(kept[, j], 1 / remainder, 0)
    scale[!is.finite(scale)] <- 0
    Q[, j] <- column * scale[block]
    R[, j, j] <- ifelse(kept[, j], remainder, 0)
  }
  list(kept = kept, collinear = collinear, Q = Q, R = R)
}

null_space_basis <- function(orthogonal) {

  # A basis of the null space of the columns of every block, consistent with the columns that
  # prune_covariate_columns keeps: one basis vector per dropped column j. If column j is zero
  # (the covariate does not vary in the block), the vector is the unit vector e_j. Otherwise
  # column j is a linear combination of the kept columns before it, x_j = sum_i c_i x_i, and
  # the vector is e_j - sum_i c_i e_i. Adding any multiple of a basis vector to the block's
  # slopes leaves its fitted values on its own data unchanged.
  # Returns a list with the block, the dropped column, whether that column is collinear with
  # others (rather than zero), and the basis vectors as the rows of a matrix; sorted by block
  # and column.
  p <- ncol(orthogonal$kept)
  dropped <- which(!orthogonal$kept, arr.ind = TRUE)
  dropped <- dropped[order(dropped[, 1], dropped[, 2]), , drop = FALSE]
  block <- unname(dropped[, 1])
  column <- unname(dropped[, 2])
  collinear <- orthogonal$collinear[cbind(block, column)]
  vectors <- matrix(0, length(block), p)
  if (any(collinear)) {
    # Coefficients of the dropped column on the kept columns before it: R c = (its column of R)
    rhs <- matrix(orthogonal$R[cbind(rep(block, p), rep(seq_len(p), each = length(block)), rep(column, p))], ncol = p)
    rhs[!collinear, ] <- 0
    vectors <- -back_substitute(orthogonal, rhs, block)
  }
  vectors[cbind(seq_along(block), column)] <- 1
  list(block = block, column = column, collinear = collinear, vectors = vectors)
}

# The basis vectors of null_space_basis one by one
split_rows <- function(basis) {
  lapply(seq_along(basis$block), function(i) list(block = basis$block[i], vector = basis$vectors[i, ]))
}

warn_collinear_covariates <- function(covariates, collinear_blocks, ccc) {

  # One warning that names every covariate dropped as collinear and where it was dropped
  # (ccc = "hom", "region" and "time")
  descriptions <- character(0)
  for (j in seq_along(covariates)) {
    blocks <- collinear_blocks[[j]]
    if (length(blocks) == 0) next
    if (ccc == "hom") {
      descriptions <- c(descriptions, covariates[j])
    } else {
      shown <- paste(if (ccc == "region") "region" else "period", utils::head(blocks, 3), collapse = ", ")
      more <- if (length(blocks) > 3) paste0(" and ", length(blocks) - 3, " more") else ""
      descriptions <- c(descriptions, paste0(covariates[j], " (", shown, more, ")"))
    }
  }
  warning("Under ccc = \"", ccc, "\", collinear covariates were dropped",
          if (ccc == "hom") "" else " where their slopes are estimated", ": ", paste(descriptions, collapse = "; "),
          ". Which of the collinear covariates is dropped depends on the order in which they are entered in ",
          "'covariates', and the estimates can depend on that choice.", call. = FALSE)
}


###########################################################################################
# Section 4: The first stage with covariances, for edge-case standard errors              #
#                                                                                         #
# An ATT(r,t) with a single control c is a combination of the lambdas of four cells,      #
# (r, g1), (r, t), (c, g1) and (c, t), and its edge-case standard error needs their       #
# covariances. Those come from regressions of the outcome on cell dummies and the         #
# covariates, in blocks that follow the ccc: one regression per cell ("int"), per region  #
# ("region"), per period ("time") or a single one ("hom").                                #
###########################################################################################

find_edgecase_cells <- function(cells, treated_regions, treatment_times, match_to_these_dates, use_pre_controls) {

  # The cells (region, period) behind every ATT(r,t) that has exactly one valid control,
  # whatever the agg: for treated region r, period t and control c, the cells (r, g1), (r, t),
  # (c, g1) and (c, t). Returns the numbers of the cells.
  periods <- as.numeric(match_to_these_dates)
  cell_of <- matrix(NA_integer_, length(cells$regions), length(periods))
  cell_of[cbind(cells$region, date_index(cells$dates, match_to_these_dates)[cells$date])] <- seq_along(cells$n)
  treated_time <- rep(Inf, length(cells$regions))
  treated_time[match(treated_regions, cells$regions)] <- as.numeric(treatment_times)

  found <- integer(0)
  for (r in match(treated_regions, cells$regions)) {
    first <- match(treated_time[r], periods)
    for (t in first:length(periods)) {
      if (is.na(cell_of[r, t]) || is.na(cell_of[r, first - 1])) next

      # Valid controls: never-treated regions and, with use_pre_controls, regions not yet
      # treated at t, observed in both t and g1
      is_control <- is.infinite(treated_time) | (use_pre_controls & periods[t] < treated_time)
      control <- which(is_control & !is.na(cell_of[, t]) & !is.na(cell_of[, first - 1]))
      if (length(control) == 1) {
        found <- c(found, cell_of[c(r, control), c(first - 1, t)])
      }
    }
  }
  unique(found)
}

find_edgecase_cells_common <- function(cells, treated_regions) {

  # Under common adoption the ATT comes from one regression on region and period effects,
  # which has residuals to build a standard error from unless it has as many coefficients
  # as cells: one treated region, one control region, one period before treatment and one
  # after (see two_by_two_se). With policies there is one regression per policy, each on the
  # policy's treated regions and the controls. So the edge case can only arise when the data
  # have two periods and a single control region; every cell is then returned.
  two_periods <- length(cells$dates) == 2
  one_control <- length(setdiff(cells$regions, treated_regions)) == 1
  if (two_periods && one_control) seq_along(cells$n) else integer(0)
}

first_stage_edgecase <- function(demeaned, ccc, cells, edgecase_cells, hc, fit) {

  # HC covariance matrix of the lambdas of the edge-case cells, and of every cell that shares
  # slopes with one of them, from regressions of the outcome on cell dummies and the
  # covariates. Cells in different blocks are estimated separately, so their covariances are
  # zero. The blocks are the slope blocks of the ccc, and each regression includes the
  # covariates that its block keeps (see kept_covariates).
  # In terms of the demeaned covariates X = Q R of a block, the regression's coefficients are
  #   gamma = R^-1 Q'y   and   lambda_c = ybar_c - xbar_c' gamma,
  # so observation i has the weight w_i = R^-1 q_i in gamma and 1(i in c) / n_c - w_i' xbar_c in
  # lambda_c, its leverage is 1 / n_c + q_i' q_i, and the HC covariance matrix is the sum over i
  # of omega_i times the outer product of these weights.
  p <- length(fit$covariates)
  block_of_cell <- slope_block(ccc, cells)
  blocks <- unique(block_of_cell[edgecase_cells])
  n_cells <- length(cells$n)
  vcov_lambda <- matrix(0, n_cells, n_cells)
  cell_vcov <- list()

  rows <- which(block_of_cell[cells$cell] %in% blocks)
  cell <- cells$cell[rows]
  block <- block_of_cell[cell]
  if (p > 0) {
    Q <- demeaned$orthogonal$Q[rows, , drop = FALSE]
    w <- back_substitute(demeaned$orthogonal, Q, block)
    n_kept <- rowSums(demeaned$orthogonal$kept)
    resid <- demeaned$y[rows] - rowSums(demeaned$X[rows, , drop = FALSE] * fit$slopes[cell, , drop = FALSE])
  } else {
    Q <- w <- matrix(0, length(rows), 0)
    n_kept <- rep(0, max(block_of_cell))
    resid <- demeaned$y[rows]
  }

  # A cell that the regression fits exactly (such as one with a single observation, or one where
  # a covariate explains the outcome completely) has residuals of zero. Rounding leaves about
  # 1e-16 of the size of the terms of the fit, which edge_case_se would take for a variance, so
  # such residuals are set to exactly zero.
  largest <- function(x, group, n_groups) {
    result <- rep(0, n_groups)
    by_group <- tapply(x, group, max)
    result[as.integer(names(by_group))] <- by_group
    result
  }
  term_size <- largest(demeaned$term_size[rows], block, max(block_of_cell))
  largest_residual <- largest(abs(resid), cell, n_cells)
  resid[(largest_residual <= EXACT_FIT_RTOL * term_size[block_of_cell])[cell]] <- 0

  # Without residual degrees of freedom the covariance matrix (and so the edge-case SE) cannot
  # be computed
  n <- as.vector(tapply(cells$n, factor(block_of_cell, levels = seq_len(max(block_of_cell))), sum))
  k <- tabulate(block_of_cell, max(block_of_cell)) + n_kept
  omega <- hc_omega(resid, 1 / cells$n[cell] + rowSums(Q^2), n[block], k[block], hc)

  for (b in blocks) {
    in_block <- which(block == b)
    members <- which(block_of_cell == b)
    n_member <- cells$n[members]
    if (n[b] <= k[b] || anyNA(omega[in_block])) {
      V <- matrix(NaN, length(members), length(members))
      V_gamma <- matrix(NaN, p, p)
      V_lambda_gamma <- matrix(NaN, length(members), p)
    } else {
      omega_b <- omega[in_block]
      local_cell <- match(cell[in_block], members)
      w_b <- w[in_block, , drop = FALSE]
      xbar_b <- fit$xbar[members, , drop = FALSE]
      V_gamma <- crossprod(w_b, omega_b * w_b)
      cross <- if (p > 0) block_sums(omega_b * w_b, local_cell) / n_member else matrix(0, length(members), 0)
      V_lambda_gamma <- cross - xbar_b %*% V_gamma
      V <- diag(block_sums(omega_b, local_cell) / n_member^2, length(members)) -
        tcrossprod(cross, xbar_b) - tcrossprod(xbar_b, cross) + xbar_b %*% tcrossprod(V_gamma, xbar_b)
    }
    vcov_lambda[members, members] <- V

    # Under "int" with covariates the block is one cell. Keep the HC covariance of its
    # (lambda, gamma), with zero rows and columns for dropped covariates:
    # edge_case_se_integrated needs it.
    if (ccc == "int" && p > 0) {
      cell_vcov[[as.character(members)]] <- rbind(cbind(V, V_lambda_gamma), cbind(t(V_lambda_gamma), V_gamma))
    }
  }
  list(vcov_lambda = vcov_lambda, cell_vcov = cell_vcov)
}
