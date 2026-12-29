###########################################################################################
# common_adoption.R: the second stage under common adoption                               #
#                                                                                         #
#   Section 1: The region-period cells                                                    #
#   Section 2: The regression on region effects, period effects and the treatment         #
#   Section 3: Second-stage outcomes and the ATT of an assignment                         #
#   Section 4: The estimates and their HC standard errors                                 #
#   Section 5: Jackknife                                                                  #
#   Section 6: Randomization inference                                                    #
#   Section 7: Warnings about what the first stage leaves undetermined                    #
#   Section 8: The whole second stage, as didint() calls it                               #
#                                                                                         #
# When every treated region is first treated in the same period g, the ATT is the         #
# coefficient beta of one regression of the first-stage estimates on region effects,      #
# period effects and the treatment indicator D_{j,t} = 1(j is treated, t >= g):           #
#   v_{j,t} = alpha_j + theta_t + beta D_{j,t} + u_{j,t}                                  #
# (Karim, Webb, Austin & Strumpf 2026, Section 5.1, eq. 42), weighted by the cells'       #
# numbers of observations (their eq. 41) unless weighting = "none". The outcome v_{j,t}   #
# is lambda_{j,t} for every ccc except "int" with covariates, where it is the cell's      #
# fitted outcome at covariate means of the treated regions (see second_stage_outcomes).   #
# The first stage is the same as under staggered adoption.                                #
#                                                                                         #
# Papers referred to in the comments:                                                     #
#   Karim, Webb, Austin & Strumpf (2026), "Difference-in-Differences with Unpoolable      #
#       Data" (the UN-DID paper)                                                          #
#   Karim & Webb (2025), "Good Controls Gone Bad: Difference-in-Differences with          #
#       Covariates" (the DID-INT paper)                                                   #
###########################################################################################


###########################################################################################
# Section 1: The region-period cells                                                      #
###########################################################################################

common_adoption_cells <- function(first, treatment_time, integrated = FALSE) {

  # First-stage estimates of every cell as (region x period) matrices, from the result of
  # first_stage(): rows follow `regions`, columns `periods` (the periods that have data, in
  # order). Entries of cells without data are zero and flagged in `observed`. `post` marks the
  # periods from the treatment period on, `n` holds the numbers of observations n_{j,t}, and
  # `lambda_index` the number of the cell (its position in the covariance matrix of the
  # lambdas). `slopes` and `xbar` hold the covariate slopes gamma_{j,t} and covariate means
  # xbar_{j,t}; their third dimension is empty unless the outcomes are `integrated` (ccc = "int"
  # with covariates).
  lambda_df <- first$lambda_df
  fit <- first$fit
  regions <- unique(lambda_df$region)
  periods <- sort(unique(lambda_df$time))
  R <- length(regions)
  n_periods <- length(periods)
  p <- if (integrated) length(fit$covariates) else 0
  position <- cbind(match(lambda_df$region, regions), date_index(lambda_df$time, periods))
  by_cell <- function(values) {
    filled <- matrix(0, R, n_periods)
    filled[position] <- values
    filled
  }
  slopes <- xbar <- array(0, c(R, n_periods, p))
  for (i in seq_len(p)) {
    slopes[, , i] <- by_cell(fit$slopes[, i])
    xbar[, , i] <- by_cell(fit$xbar[, i])
  }
  list(regions = regions, periods = periods, post = periods >= treatment_time, observed = by_cell(1) == 1,
       lambda = by_cell(lambda_df$lambda), n = by_cell(fit$n), lambda_index = by_cell(lambda_df$lambda_index),
       slopes = slopes, xbar = xbar)
}

second_stage_weights <- function(cells, included, weighted) {

  # Weight of every cell in the second-stage regression of the regions `included`: its
  # number of observations n_{j,t} (Karim, Webb, Austin & Strumpf 2026, eq. 41; the common
  # denominator of those weights does not affect the estimate), or 1 if not `weighted`.
  # Cells without data and cells of other regions have weight zero.
  (if (weighted) cells$n else cells$observed) * included
}

# D_{j,t}: 1 in the cells of the `treated` regions from the treatment period on
treatment_indicator <- function(cells, treated) outer(treated + 0, cells$post + 0)


###########################################################################################
# Section 2: The regression on region effects, period effects and the treatment           #
#                                                                                         #
# The regression has one observation per cell and one dummy per region and per period,    #
# so it is never formed as a matrix. By the Frisch-Waugh-Lovell theorem                   #
#   beta = sum_{j,t} w_{j,t} Dres_{j,t} v_{j,t} / sum_{j,t} w_{j,t} Dres_{j,t} D_{j,t},   #
# where Dres is what is left of D after the weighted projection on the region and period  #
# effects. That projection solves the normal equations                                    #
#   a_j alpha_j + sum_t w_{j,t} theta_t = sum_t w_{j,t} y_{j,t}      (one per region)     #
#   sum_j w_{j,t} alpha_j + c_t theta_t = sum_j w_{j,t} y_{j,t}      (one per period)     #
# with a_j and c_t the sums of the weights of a region and of a period. Eliminating the   #
# alphas leaves a system in the thetas alone, H theta = b with                            #
# H = diag(c) - W' diag(1/a) W, of the size of the number of periods.                     #
###########################################################################################

two_way_projection <- function(W) {

  # The weighted projection on region and period effects for the cell weights W (regions x
  # periods, zero for cells that are not used). H is singular: within every group of regions
  # and periods that are linked through cells, the period effects are only determined up to a
  # constant. One period of every group has its effect set to zero (as does a period without
  # cells) and the system is solved for the others (`free`), which loses nothing: every
  # solution gives the same fitted values. `n_effects` is the number of independent region
  # and period effects: regions + periods - groups.
  region_weight <- rowSums(W)
  period_weight <- colSums(W)
  inverse_region_weight <- ifelse(region_weight > 0, 1 / region_weight, 0)

  # The first period of every group is its reference period; the others are free
  groups <- period_groups(W > 0)
  free <- which(period_weight > 0 & groups != seq_along(groups))
  n_groups <- length(unique(groups[period_weight > 0]))
  n_effects <- sum(region_weight > 0) + sum(period_weight > 0) - n_groups

  H <- H_inverse <- matrix(0, 0, 0)
  if (length(free) > 0) {
    H <- (diag(period_weight, length(period_weight)) - crossprod(W, inverse_region_weight * W))[free, free, drop = FALSE]
    H_inverse <- tryCatch(solve(H, tol = 0), error = function(e) matrix(NaN, length(free), length(free)))
  }
  list(W = W, inverse_region_weight = inverse_region_weight, free = free, H = H, H_inverse = H_inverse,
       n_effects = n_effects)
}

fixed_effects_fit <- function(projection, Y) {

  # Fitted values alpha_j + theta_t of the weighted regression of Y (regions x periods) on
  # region and period effects. Y must be finite in every cell, used or not.
  W <- projection$W
  WY <- W * Y
  region_sums <- rowSums(WY)
  theta <- numeric(ncol(W))
  if (length(projection$free) > 0) {
    b <- (colSums(WY) - as.vector(crossprod(W, projection$inverse_region_weight * region_sums)))[projection$free]
    solution <- projection$H_inverse %*% b
    # One step of iterative refinement, which removes the rounding error of the inverse
    solution <- solution + projection$H_inverse %*% (b - projection$H %*% solution)
    theta[projection$free] <- solution
  }
  alpha <- projection$inverse_region_weight * (region_sums - as.vector(W %*% theta))
  outer(alpha, theta, "+")
}

# The treatment effect is identified when the region and period effects do not explain the
# treatment indicator: sum w Dres D must exceed this share of sum w D. Where the effects
# explain D exactly (no control region, no pre-treatment cell of the treated regions, ...) the
# ratio is rounding error, at most 1e-15 in the cases tried; where they do not, it was at
# least 1e-7 even when the cell weights differ by a factor of 1e6.
TREATMENT_IDENTIFICATION_RTOL <- 1e-11

treatment_residual <- function(projection, D) {

  # Dres, what is left of the treatment indicator after the projection on region and period
  # effects, and sum w Dres D = sum w Dres^2, the denominator of beta. The denominator is NaN
  # when the treatment effect is not identified.
  Dres <- D - fixed_effects_fit(projection, D)
  WD <- projection$W * D
  denominator <- sum(WD * Dres)
  identified <- is.finite(denominator) && denominator > TREATMENT_IDENTIFICATION_RTOL * sum(WD)
  list(Dres = Dres, denominator = if (identified) denominator else NaN)
}

second_stage_coefficient <- function(projection, Y, D) {

  # beta of the weighted regression of Y on region effects, period effects and D (Karim,
  # Webb, Austin & Strumpf 2026, eq. 42); NaN if it is not identified
  residual <- treatment_residual(projection, D)
  sum(projection$W * residual$Dres * Y) / residual$denominator
}

second_stage_regression <- function(projection, Y, D, hc) {

  # beta of the same regression with its HC standard error and its two-sided p-value from a
  # t distribution with n - k degrees of freedom: n cells and k = `n_effects` + 1
  # coefficients. The standard error and p-value are missing without residual degrees of
  # freedom, and all three when beta is not identified.
  # The variance is the element of the sandwich (X'X)^-1 X' Omega X (X'X)^-1 that belongs to
  # beta, with the rows of the regression scaled by the square roots of their weights. After
  # partialling out the region and period effects it is
  #   sum_i d_i^2 omega_i / (sum_i d_i^2)^2,   d_i = sqrt(w_i) Dres_i,
  # where omega_i is the squared scaled residual e_i^2 = w_i (Yres_i - beta Dres_i)^2 with the
  # adjustment of the chosen estimator (see hc_omega). HC2-HC4 use the
  # leverages, which are those of the region and period effects plus d_i^2 / sum d^2.
  failed <- list(att = NA_real_, se = NA_real_, pval = NA_real_)
  W <- projection$W
  residual <- treatment_residual(projection, D)
  Dres <- residual$Dres
  denominator <- residual$denominator
  if (!is.finite(denominator)) {
    return(failed)
  }
  Yres <- Y - fixed_effects_fit(projection, Y)
  beta <- sum(W * Dres * Yres) / denominator
  if (!is.finite(beta)) {
    return(failed)
  }

  used <- which(W > 0)
  n <- length(used)
  k <- projection$n_effects + 1
  if (n <= k) {
    return(list(att = beta, se = NA_real_, pval = NA_real_))
  }

  w <- W[used]
  d2 <- w * Dres[used]^2
  e <- sqrt(w) * (Yres[used] - beta * Dres[used])
  h <- if (hc %in% c("hc2", "hc3", "hc4")) fixed_effects_leverage(projection)[used] + d2 / denominator
  omega <- hc_omega(e, h, n, k, hc)
  se <- sqrt(sum(d2 * omega)) / denominator
  list(att = beta, se = se, pval = t_pvalue(beta / se, n - k))
}

fixed_effects_leverage <- function(projection) {

  # Leverage of every cell in the weighted regression on region and period effects alone:
  # w_{j,t} z' (Z'WZ)^- z for the cell's row z of dummies. With G the inverse of H over the
  # free periods (zero elsewhere), the blocks of the inverse of the normal equations give
  #   z' (Z'WZ)^- z = 1/a_j + (W G W')_{jj} / a_j^2 - 2 (W G)_{j,t} / a_j + G_{t,t}.
  W <- projection$W
  G <- matrix(0, ncol(W), ncol(W))
  G[projection$free, projection$free] <- projection$H_inverse
  WG <- W %*% G
  ainv <- projection$inverse_region_weight
  W * (ainv + ainv^2 * rowSums(WG * W) - 2 * ainv * WG + rep(diag(G), each = nrow(W)))
}


###########################################################################################
# Section 3: Second-stage outcomes and the ATT of an assignment                           #
###########################################################################################

treated_covariate_means <- function(cells, treated, weighted) {

  # Averages of the covariate means xbar_{r,t} of the treated regions' post-treatment cells,
  # weighted by the cells' observations if `weighted` and equally otherwise:
  #   own[r, ]        over the post-treatment periods of treated region r
  #   by_period[t, ]  over the treated regions, in post-treatment period t
  #   pooled          over all of those cells
  # A treated region without a post-treatment cell, and a period without a treated cell, get
  # the pooled means.
  p <- dim(cells$xbar)[3]
  weight <- (if (weighted) cells$n else cells$observed + 0) * outer(treated, cells$post)
  own_weight <- rowSums(weight)
  period_weight <- colSums(weight)
  own <- matrix(0, nrow(weight), p)
  by_period <- matrix(0, ncol(weight), p)
  pooled <- numeric(p)
  for (i in seq_len(p)) {
    weighted_x <- weight * cells$xbar[, , i]
    pooled[i] <- sum(weighted_x) / sum(own_weight)
    own[, i] <- ifelse(own_weight > 0, rowSums(weighted_x) / own_weight, pooled[i])
    by_period[, i] <- ifelse(period_weight > 0, colSums(weighted_x) / period_weight, pooled[i])
  }
  list(own = own, by_period = by_period, pooled = pooled)
}

evaluation_points <- function(cells, means, treated, i) {

  # Values of covariate i at which every cell (j, t) is evaluated (see second_stage_outcomes)
  pre <- !cells$post
  x <- cells$xbar[, , i]
  dim(x) <- dim(cells$lambda)
  x[treated, pre] <- means$own[treated, i]
  x[!treated, pre] <- means$pooled[i]
  x[!treated, cells$post] <- rep(means$by_period[cells$post, i], each = sum(!treated))
  x
}

second_stage_outcomes <- function(cells, treated, included, weighted) {

  # The outcome v_{j,t} of every cell in the second-stage regression. Without integration it
  # is lambda_{j,t}: for every ccc but "int" the covariate term gamma_{j,t}' x at any common x
  # is a region effect plus a period effect, which the regression absorbs.
  # Under ccc = "int" with covariates it is the cell's fitted outcome
  #   mu_{j,t}(x) = lambda_{j,t} + gamma_{j,t}' x
  # at covariate means of the treated regions after treatment, so that every comparison is
  # made for the population of the treated regions (Karim & Webb 2025, eqs. 46-47):
  #   treated region r, t >= g:   x = xbar_{r,t}, which gives the cell's mean outcome
  #   treated region r, t <  g:   x = the average of xbar_{r,t'} over r's periods t' >= g
  #   control region,   t >= g:   x = the average of xbar_{r,t} over the treated regions r
  #   control region,   t <  g:   x = the average of xbar_{r,t'} over all treated cells
  # Each cell gets the average of the covariate means it is compared at. As mu is linear in
  # x, without weights and with every region observed in every period beta is then exactly
  # the mean over treated regions r and periods t >= g of the integrated ATT(r,t) that takes
  # the average of the pre-treatment periods as its base.
  p <- dim(cells$slopes)[3]
  if (p == 0) {
    return(cells$lambda)
  }
  means <- treated_covariate_means(cells, treated & included, weighted)
  V <- cells$lambda
  used <- included & cells$observed
  for (i in seq_len(p)) {
    V <- V + used * cells$slopes[, , i] * evaluation_points(cells, means, treated, i)
  }
  V
}

common_adoption_att <- function(cells, treated, controls, weighted, projection = NULL) {

  # The ATT of the `treated` regions against the `controls`: beta of the second-stage
  # regression on the cells of those regions (NaN if it is not identified). `projection` can
  # be passed when it has already been computed for these regions.
  included <- treated | controls
  if (is.null(projection)) {
    projection <- two_way_projection(second_stage_weights(cells, included, weighted))
  }
  second_stage_coefficient(projection, second_stage_outcomes(cells, treated, included, weighted),
                           treatment_indicator(cells, treated))
}

policy_pool_weight <- function(cells, treated, policy_weighting) {

  # Weight of a policy with these treated regions in the pooled ATT across policies, from
  # its treated cells (as policy_pool_weights): 1, their observations, their number, or the
  # number of treated regions that have one
  if (policy_weighting == "equal") {
    return(1)
  }
  treated_cells <- cells$observed & outer(treated, cells$post)
  switch(policy_weighting,
         treated_obs = sum(cells$n[treated_cells]),
         treated_cells = sum(treated_cells),
         treated_regions = sum(rowSums(treated_cells) > 0))
}

common_adoption_estimates <- function(cells, policy_code, n_policies, weighted, policy_weighting,
                                      active = rep(TRUE, length(policy_code)), projection = NULL) {

  # Every estimate for one assignment: `policy_code` gives each region the code of its policy
  # (1 when policies play no role) or 0 if it is a control, and `active` switches regions off
  # (the jackknife deletions). Each policy's ATT comes from the regression on its own treated
  # regions and the controls. Returns the policies' ATTs (NaN where not identified) and their
  # weighted mean over the policies that have one, the pooled ATT; with one policy that is
  # its ATT.
  controls <- policy_code == 0 & active
  att_p <- rep(NaN, n_policies)
  omega <- numeric(n_policies)
  for (p in seq_len(n_policies)) {
    treated <- policy_code == p & active
    if (!any(treated)) next
    att_p[p] <- common_adoption_att(cells, treated, controls, weighted, projection)
    omega[p] <- policy_pool_weight(cells, treated, policy_weighting)
  }
  defined <- is.finite(att_p)
  top <- if (any(defined)) sum(omega[defined] * att_p[defined]) / sum(omega[defined]) else NaN
  list(att_p = att_p, top = top)
}


###########################################################################################
# Section 4: The estimates and their HC standard errors                                   #
###########################################################################################

common_adoption_results <- function(cells, policy_code, policy_names, by_policy, weighting, hc, policy,
                                    vcov_lambda = NULL, integration = NULL) {

  # The table of results under common adoption, with the estimates and their HC standard
  # errors and p-values (the jackknife and the randomization inference fill their columns
  # later). Without policies it has one row, the aggregate ATT (agg_att). With a policy
  # aggregation it has the layout of agg = "policy": one row per policy with its ATT (att_p)
  # and, with `policy$pooled`, the pooled ATT across policies (att_pool) on the first row.
  weighted <- weighting != "none"
  controls <- policy_code == 0
  estimates <- lapply(seq_along(policy_names), function(p) {
    treated <- policy_code == p
    included <- treated | controls
    projection <- two_way_projection(second_stage_weights(cells, included, weighted))
    estimate <- second_stage_regression(projection, second_stage_outcomes(cells, treated, included, weighted),
                                        treatment_indicator(cells, treated), hc)
    if (!is.na(estimate$att) && is_missing(estimate$se)) {
      estimate$se <- two_by_two_se(cells, treated, controls, vcov_lambda, integration)
    }
    estimate
  })
  column <- function(name) vapply(estimates, function(estimate) estimate[[name]], 0)
  if (all(is.na(column("att")))) {
    stop("Could not estimate the ATT: the regression on region and period effects does not identify the treatment effect. ",
         "It needs treated and control regions that are observed both before and from the treatment time.", call. = FALSE)
  }

  if (!by_policy) {
    results <- empty_columns(1, c("agg_att", "se_agg_att", "pval_agg_att", "jknifese_agg_att", "jknifepval_agg_att",
                                  "ri_pval_agg_att", "nperm"))
    results$agg_att <- column("att")
    results$se_agg_att <- column("se")
    results$pval_agg_att <- column("pval")
    return(results)
  }

  results <- init_results("policy", data.frame(policy = policy_names, stringsAsFactors = FALSE), pooled = policy$pooled)
  results$att_p <- column("att")
  results$se_att_p <- column("se")
  results$pval_att_p <- column("pval")

  # The pooled ATT across policies and its HC standard error, as under staggered adoption,
  # with the policies' weights from their treated cells
  treated_cells <- which(cells$observed & outer(policy_code > 0, cells$post), arr.ind = TRUE)
  treated_table <- data.frame(region = cells$regions[treated_cells[, 1]],
                              policy = policy_names[policy_code[treated_cells[, 1]]],
                              n_t = cells$n[treated_cells], stringsAsFactors = FALSE)
  policy_att_results(results, treated_table, "policy", weighting, hc, policy)
}

two_by_two_se <- function(cells, treated, controls, vcov_lambda, integration) {

  # Edge-case standard error under common adoption. With one treated region, one control
  # region, one period before treatment and one after, the regression has four cells and
  # four coefficients and leaves no residuals. Its beta is then the difference in differences
  # of the four cells, the ATT(r,t) of the staggered case, and its variance can be recovered
  # from the first stage in the same way (see edge_case_se and edge_case_se_integrated).
  # Returns NA in any other case, and without the first-stage covariances (edgecase = FALSE).
  if (is.null(vcov_lambda) || sum(treated) != 1 || sum(controls) != 1 || length(cells$periods) != 2 || sum(cells$post) != 1) {
    return(NA_real_)
  }
  pair <- c(which(treated), which(controls))
  if (!all(cells$observed[pair, ])) {
    return(NA_real_)
  }
  index_g1 <- cells$lambda_index[pair, which(!cells$post)]
  index_t <- cells$lambda_index[pair, which(cells$post)]
  if (is.null(integration)) {
    edge_case_se(index_g1, index_t, vcov_lambda)
  } else {
    edge_case_se_integrated(integration, index_g1, index_t)
  }
}


###########################################################################################
# Section 5: Jackknife                                                                    #
###########################################################################################

common_adoption_jackknife <- function(results, cells, policy_code, policy_names, by_policy, weighting, policy,
                                      refit = NULL) {

  # Delete-one-region (cluster) jackknife of the second-stage regression (Karim, Webb, Austin
  # & Strumpf 2026, Section 5.1): each region is deleted in turn and every estimate is
  # recomputed without it, and the delete-one estimates give the CV3J standard error (see
  # jackknife_se_pval). Deleting a region leaves the other regions' first-stage estimates
  # unchanged under ccc = "int" and "region", or is taken to under truejack = FALSE. With
  # truejack = TRUE, `refit(h)` returns the cells from a first stage re-estimated without
  # region h (the regions in their order, without h).
  # As under staggered adoption, a jackknife needs at least 2 treated and 2 control regions,
  # and a policy's ATT at least 2 treated regions of that policy and an estimate for every
  # deletion. The aggregate and pooled ATTs use the deletions that leave them defined.
  if (sum(policy_code == 0) < 2 || sum(policy_code > 0) < 2) {
    warning("Need at least 2 treated regions and 2 control regions to do jackknife procedure.", call. = FALSE)
    return(results)
  }

  weighted <- weighting != "none"
  R <- length(cells$regions)
  n_policies <- length(policy_names)
  policy_jacks <- matrix(NaN, R, n_policies)
  top_jacks <- rep(NaN, R)
  for (h in seq_len(R)) {
    est <- if (is.null(refit)) {
      common_adoption_estimates(cells, policy_code, n_policies, weighted, policy$weighting, active = seq_len(R) != h)
    } else {
      common_adoption_estimates(refit(h), policy_code[-h], n_policies, weighted, policy$weighting)
    }
    policy_jacks[h, ] <- est$att_p
    top_jacks[h] <- est$top
  }

  if (!by_policy) {
    results[1, c("jknifese_agg_att", "jknifepval_agg_att")] <- jackknife_se_pval(top_jacks[is.finite(top_jacks)], results$agg_att[1])
    return(results)
  }
  for (p in seq_len(n_policies)) {
    if (sum(policy_code == p) >= 2 && !is_missing(results$att_p[p]) && all(is.finite(policy_jacks[, p]))) {
      results[p, c("jknifese_att_p", "jknifepval_att_p")] <- jackknife_se_pval(policy_jacks[, p], results$att_p[p])
    }
  }
  if (policy$pooled) {
    results[1, c("jknifese_att_pool", "jknifepval_att_pool")] <-
      jackknife_se_pval(top_jacks[is.finite(top_jacks)], results$att_pool[1])
  }
  results
}


###########################################################################################
# Section 6: Randomization inference                                                      #
###########################################################################################

common_adoption_ri <- function(results, cells, policy_code, policy_names, by_policy, weighting, policy, nperm,
                               ri_kernel_cutoff) {

  # Randomization inference (MacKinnon & Webb 2020) under common adoption: the treated
  # regions' labels (with their policies) are given to other regions, and every estimate is
  # recomputed for each alternative assignment. The draws, the statistic (the estimate
  # itself) and the p-values are those of the staggered case (see randomization_inference).
  # Under ccc = "int" with covariates the outcomes of the regression depend on which regions
  # are treated, so they are recomputed for every assignment; the first stage is not.
  weighted <- weighting != "none"
  n_policies <- length(policy_names)
  P <- ri_draws(cells$regions, as.integer(policy_code > 0), policy_code, nperm)$P
  nperm <- check_number_of_draws(nrow(P), nperm)

  # With one policy every assignment uses all the regions, so the projection on region and
  # period effects is the same for all of them
  shared <- if (n_policies == 1) two_way_projection(second_stage_weights(cells, rep(TRUE, length(cells$regions)), weighted))
  att_ri <- numeric(nperm)
  att_ri_policy <- matrix(0, nperm, n_policies)
  for (b in seq_len(nperm)) {
    est <- common_adoption_estimates(cells, P[b, ], n_policies, weighted, policy$weighting, projection = shared)
    att_ri_policy[b, ] <- est$att_p
    att_ri[b] <- est$top
  }

  pvalue <- ri_pvalue_function(nperm, ri_kernel_cutoff)
  if (!by_policy) {
    results$ri_pval_agg_att[1] <- pvalue(att_ri, results$agg_att[1])
  } else {
    for (p in seq_len(n_policies)) {
      results$ri_pval_att_p[p] <- pvalue(att_ri_policy[, p], results$att_p[p])
    }
    if (policy$pooled) {
      results$ri_pval_att_pool[1] <- pvalue(att_ri, results$att_pool[1])
    }
  }
  results$nperm[1] <- nperm
  results
}

check_prior_to_common_ri <- function(cells) {

  # Randomization inference treats every region in turn, so every region needs data both
  # before and from the treatment time. Returns FALSE, with a warning, if one does not.
  randomize <- all(rowSums(cells$observed[, cells$post, drop = FALSE]) > 0 &
                     rowSums(cells$observed[, !cells$post, drop = FALSE]) > 0)
  if (!randomize) {
    warning("Randomization inference cannot be performed.\nNot every region has data both before and from the treatment ",
            "time, which the randomization inference procedure needs.", call. = FALSE)
  }
  randomize
}


###########################################################################################
# Section 7: Warnings about what the first stage leaves undetermined                      #
###########################################################################################

dropped_covariate_cells <- function(fit, cells, policy_code, n_policies, weighted) {

  # ccc = "int": the cells whose second-stage outcome depends on which covariates the cell's
  # regression drops, the common adoption counterpart of dropped_covariate_effects. A cell k
  # that drops covariates has slopes that its data do not determine along the vectors n of
  # its null space, and its fitted outcome at x is the same for all of those slopes if and
  # only if n' (x - xbar_k) = 0 (within the same tolerance). A treated cell from the treatment
  # period on is evaluated at its own means and is never affected.
  # Returns one row per affected cell and responsible covariate: the number of the cell, the
  # position of the covariate, and whether it was dropped for being collinear with covariates
  # entered before it (TRUE) or for not varying in the cell (FALSE).
  null_space <- fit$null_space
  effects <- data.frame(cell = integer(0), covariate = integer(0), collinear = logical(0))
  if (length(null_space$block) == 0) {
    return(effects)
  }
  j <- match(fit$region[null_space$block], cells$regions)
  t <- date_index(fit$time[null_space$block], cells$periods)
  tolerance <- IDENTIFICATION_RTOL * as.vector(abs(null_space$vectors) %*% fit$covariate_scale)
  controls <- policy_code == 0
  for (p in seq_len(n_policies)) {
    treated <- policy_code == p
    means <- treated_covariate_means(cells, treated, weighted)
    distance <- 0
    for (i in seq_along(fit$covariates)) {
      x <- evaluation_points(cells, means, treated, i)[cbind(j, t)]
      distance <- distance + null_space$vectors[, i] * (x - fit$xbar[null_space$block, i])
    }
    fails <- (treated | controls)[j] & !(treated[j] & cells$post[t]) & abs(distance) > tolerance
    effects <- rbind(effects, data.frame(cell = null_space$block[fails], covariate = null_space$column[fails],
                                         collinear = null_space$collinear[fails]))
  }
  effects
}

warn_dropped_covariates_common <- function(fit, cells, policy_code, n_policies, weighted) {

  # One warning with the number of cells found by dropped_covariate_cells and the covariates
  # responsible, worded like warn_dropped_covariates_int
  effects <- dropped_covariate_cells(fit, cells, policy_code, n_policies, weighted)
  if (nrow(effects) == 0) {
    return(invisible(NULL))
  }
  n_cells <- length(unique(effects$cell))
  text <- dropped_covariates_text(fit, effects)
  warning("Under ccc = \"int\", the ATT estimate rests on the assumption that some covariates have no effect in ",
          n_cells, " region-period cell", if (n_cells == 1) "" else "s", ": ", text$covariates,
          ". These covariates ", text$reason, ", so their effects there cannot be estimated, yet the cells are ",
          "evaluated at covariate means of the treated regions, where the covariates take other values.", text$order,
          call. = FALSE)
}

warn_additive_identification_common <- function(fit, cells, policy_code, n_policies, weighted) {

  # ccc = "add": one warning if the first-stage regression leaves the ATT undetermined, the
  # common adoption counterpart of warn_additive_identification. The ATT is linear in the
  # lambdas, so its change when the lambdas move along one of the directions that the first
  # stage leaves open is the regression's beta for the shifts themselves. Nothing is said
  # when no direction changes an estimate by more than IDENTIFICATION_RTOL times the largest
  # shift of a lambda.
  affecting <- Filter(function(direction) {
    shift <- matrix(0, nrow(cells$lambda), ncol(cells$lambda))
    shift[cells$observed] <- direction$shift[cells$lambda_index[cells$observed]]
    for (p in seq_len(n_policies)) {
      treated <- policy_code == p
      projection <- two_way_projection(second_stage_weights(cells, treated | policy_code == 0, weighted))
      change <- second_stage_coefficient(projection, shift, treatment_indicator(cells, treated))
      if (isTRUE(abs(change) > IDENTIFICATION_RTOL * max(abs(direction$shift)))) {
        return(TRUE)
      }
    }
    FALSE
  }, fit$lambda_shifts)
  if (length(affecting) == 0) {
    return(invisible(NULL))
  }
  text <- additive_warning_text(fit)
  warning(text$opening, "The ATT estimate is affected: it depends on the solution used. Covariates involved: ",
          text$involved(affecting), ".", text$causes, call. = FALSE)
}


###########################################################################################
# Section 8: The whole second stage, as didint() calls it                                 #
###########################################################################################

common_adoption_second_stage <- function(first, data_copy, treatment_time, policy, by_policy, ccc,
                                         covariates_to_include, weighting, hc, truejack, nperm, ri_kernel_cutoff) {

  # The table of results under common adoption: the estimates with their HC standard errors,
  # then the jackknife and the randomization inference. `first` is the result of first_stage().
  # `policy$labels` gives the policy of every treated region; every other region is a control.
  # Also returns whether the randomization inference could be performed.
  integration <- if (ccc == "int" && length(covariates_to_include) > 0) first$fit
  cells <- common_adoption_cells(first, treatment_time, integrated = !is.null(integration))
  policy_names <- sort(unique(unname(policy$labels)), method = "radix")
  policy_code <- match(policy$labels[cells$regions], policy_names, nomatch = 0L)
  n_policies <- length(policy_names)
  weighted <- weighting != "none"

  # Warn where the data leave the ATT undetermined, as under staggered adoption
  if (!is.null(integration)) {
    warn_dropped_covariates_common(integration, cells, policy_code, n_policies, weighted)
  }
  if (ccc == "add") {
    warn_additive_identification_common(first$fit, cells, policy_code, n_policies, weighted)
  }

  results <- common_adoption_results(cells, policy_code, policy_names, by_policy, weighting, hc, policy,
                                     vcov_lambda = first$vcov_lambda, integration = integration)

  # With truejack the first stage is re-estimated without the deleted region. That decides
  # anew which collinear covariates to drop and does not repeat the full sample's warnings.
  refit <- if (truejack) function(h) {
    data_h <- take_rows(data_copy, data_copy$region_71X9yTx != cells$regions[h])
    common_adoption_cells(first_stage(data_h, ccc, covariates_to_include, "hc0", FALSE, warn = FALSE), treatment_time)
  }
  results <- common_adoption_jackknife(results, cells, policy_code, policy_names, by_policy, weighting, policy, refit = refit)

  randomize <- check_prior_to_common_ri(cells)
  if (randomize) {
    results <- common_adoption_ri(results, cells, policy_code, policy_names, by_policy, weighting, policy, nperm,
                                  ri_kernel_cutoff)
  }
  list(results = results, randomize = randomize)
}
