###########################################################################################
# batched_engine.R: the estimates for many treatment assignments at once                  #
#                                                                                         #
#   Section 1: The engine's data                                                          #
#   Section 2: Permutations of the treatment assignment                                   #
#   Section 3: Estimates for every assignment                                             #
#   Section 4: Randomization inference for "region" and "rgt"                             #
#                                                                                         #
# The jackknife and the randomization inference recompute every estimate many times: once #
# per deleted region, once per permutation of the treatment assignment. Every estimate is #
# a weighted mean of ATT(r,t)'s, and for any assignment of treatment times to regions     #
#   ATT(r,t) = Delta_{r,t} - sum_c v_c Delta_{c->r,t} / sum_c v_c                         #
# (Karim & Webb 2026, eq. 48) is built from first-stage quantities that do not depend on  #
# the assignment: the lambdas, the slopes and the covariate means. The engine stores      #
# those once, as (region x cell) matrices, and evaluates all assignments at once: one row #
# of the assignment matrix `L` per assignment. One matrix product gives the control means #
# of every assignment, and the ATT(r,t)'s are then computed only for the (assignment,     #
# region) pairs that are treated.                                                         #
###########################################################################################


###########################################################################################
# Section 1: The engine's data                                                            #
###########################################################################################

# Label of a never-treated region in an assignment matrix. Treated regions carry the code of
# their treatment period, which is positive and ordered like the dates.
NEVER_TREATED <- 0L

# The code of a date: the number of days from 0000-12-31
period_code <- function(date) as.integer(date) + 719163L

build_engine <- function(long_diffs, cells, regions, weighting, integration = NULL) {

  # First-stage quantities per region (rows, in the fixed order `regions`) and cell (columns, the
  # rows of `cells`, which has the columns gvar, t, g1 and periods_post_treat), from the long
  # differences of every region in every cell. Entries without a long difference are zero and
  # flagged in `valid`:
  #   cohort, period  period codes of each cell's cohort g and period t
  #   Dint            a region's own integrated long difference (Karim & Webb 2026, eq. 46)
  #   Xb              R x K x p array: covariate means xbar_{r,t}
  #   U               weight u of a region's ATT(r,t) in its sub-aggregate
  #   NT              n_{r,t}, which weight the sub-aggregates in the aggregate
  #   valid           whether the region has a long difference in the cell
  #   control_terms   what the control means are made of, one column per cell for each of: the
  #                   weight v of a region's long difference as a control, v times the intercept
  #                   difference lambda_{r,t} - lambda_{r,g1}, and v times each covariate's
  #                   slope difference gamma_{r,t} - gamma_{r,g1}
  # `integration` is only given under ccc = "int" with covariates: for every other ccc the
  # covariate term of the integrated long differences cancels in ATT(r,t), so the slope
  # differences and Xb are left out and the engine skips them, which changes nothing in the results.
  n_regions <- length(regions)
  n_cells <- nrow(cells)
  p <- if (is.null(integration)) 0 else length(integration$covariates)
  long_diffs <- take_rows(long_diffs, !is.na(long_diffs$diff))
  position <- match(paste(rep(regions, n_cells), rep(as.numeric(cells$t), each = n_regions),
                          rep(as.numeric(cells$g1), each = n_regions)),
                    paste(long_diffs$region, as.numeric(long_diffs$t), as.numeric(long_diffs$g1)))
  valid <- matrix(!is.na(position), n_regions, n_cells)
  region_by_cell <- function(values) {
    values <- values[position]
    values[!valid] <- 0
    matrix(as.numeric(values), n_regions, n_cells)
  }
  Dlambda <- Dint <- region_by_cell(long_diffs$diff)
  N <- region_by_cell(long_diffs$n)
  NT <- region_by_cell(long_diffs$n_t)

  # Control weights v = n under weighting = "diff"/"both", else 1, and the weights u of the
  # ATT(r,t)'s within their sub-aggregates (see treated_unit_weights)
  V <- if (weighting %in% c("diff", "both")) N else valid + 0
  U <- matrix(treated_unit_weights(list(n_t = as.vector(NT)), weighting), n_regions, n_cells)

  control_terms <- list(V, V * Dlambda)
  Xb <- array(0, c(n_regions, n_cells, p))
  for (j in seq_len(p)) {
    DGamma <- region_by_cell(integration$slopes[long_diffs$index_t, j] - integration$slopes[long_diffs$index_g1, j])
    Xb[, , j] <- region_by_cell(integration$xbar[long_diffs$index_t, j])
    Dint <- Dint + DGamma * Xb[, , j]
    control_terms[[j + 2]] <- V * DGamma
  }

  list(regions = regions, cells = cells, cohort = period_code(cells$gvar), period = period_code(cells$t),
       Dint = Dint, Xb = Xb, U = U, NT = NT, valid = valid, control_terms = do.call(cbind, control_terms))
}

assignment_row <- function(regions, treated_regions, treatment_times, policy_label, policy_code) {

  # One assignment in the engine's coding: for each region its treatment period (NEVER_TREATED
  # if it has none) and the code of its policy (0 if it has none)
  position <- match(regions, treated_regions)
  L <- period_code(treatment_times)[position]
  P <- unname(policy_code[policy_label[treated_regions]])[position]
  L[is.na(position)] <- NEVER_TREATED
  P[is.na(position)] <- 0L
  list(L = L, P = P)
}

policy_coding <- function(results, agg, policy_labels) {

  # Integer codes of the policies. The policies that have estimates come first, in the order
  # of the results, so that code j is the j-th reported policy; a policy without any estimate
  # still gets its own code, so that the draws keep it apart from the others. A non-policy
  # aggregation has the single default policy (every treated region carries it).
  names <- if (is_policy_agg(agg)) unique(results$policy) else DEFAULT_POLICY
  others <- sort(setdiff(unique(unname(policy_labels)), names), method = "radix")
  all_names <- c(names, others)
  list(names = names, code = structure(seq_along(all_names), names = all_names))
}


###########################################################################################
# Section 2: Permutations of the treatment assignment                                     #
#                                                                                         #
# An assignment gives every region a label: its (treatment period, policy), or "never     #
# treated". The alternative assignments are the distinct rearrangements of the observed   #
# labels across regions. They are numbered 0, 1, 2, ... in lexicographic order, so that   #
# drawing distinct integers gives distinct assignments: a multiset-permutation ranking    #
# (see Knuth, The Art of Computer Programming, Vol. 4A, Section 7.2.1.2). When there are  #
# too many assignments for their numbers to be exact in double precision, the labels are  #
# shuffled instead.                                                                       #
###########################################################################################

# Largest whole number up to which every whole number is exact in double precision
MAX_EXACT <- 2^53

n_arrangements <- function(counts) {

  # Number of distinct arrangements of a multiset with these label counts, or Inf when it (times
  # the number of positions) is too large for exact arithmetic
  total <- 1
  position <- 0
  for (count in counts) {
    for (i in seq_len(count)) {
      position <- position + 1
      if (total * position > MAX_EXACT) {
        return(Inf)
      }
      total <- total * position / i
    }
  }
  if (total * sum(counts) > MAX_EXACT) Inf else total
}

unrank_arrangements <- function(k, counts) {

  # The k-th arrangements (0-based, lexicographic order) of a multiset with counts[j] copies
  # of label j, for a vector k: a matrix with the label of each position (columns) in each
  # arrangement (rows). Of the `total` arrangements of what is left, total * counts[j] /
  # remaining start with label j; skip those blocks until k falls inside one.
  n <- length(k)
  left <- matrix(counts, n, length(counts), byrow = TRUE)
  total <- rep(n_arrangements(counts), n)
  arrangement <- matrix(0L, n, sum(counts))
  for (position in seq_len(ncol(arrangement))) {
    remaining <- ncol(arrangement) - position + 1
    undecided <- rep(TRUE, n)
    new_total <- total
    for (j in seq_along(counts)) {
      block <- total * left[, j] / remaining
      here <- undecided & k < block
      arrangement[here, position] <- j
      left[here, j] <- left[here, j] - 1
      new_total[here] <- block[here]
      undecided <- undecided & !here
      k[undecided] <- k[undecided] - block[undecided]
    }
    total <- new_total
  }
  arrangement
}

rank_arrangement <- function(arrangement, counts) {

  # Position (0-based) of an arrangement in the order unrank_arrangements uses; needed once,
  # to exclude the observed assignment from the draws
  remaining <- sum(counts)
  total <- n_arrangements(counts)
  position <- 0
  for (label in arrangement) {
    for (j in seq_len(label - 1)) {
      position <- position + total * counts[j] / remaining
    }
    total <- total * counts[label] / remaining
    counts[label] <- counts[label] - 1
    remaining <- remaining - 1
  }
  position
}

shuffle_arrangements <- function(arrangement, n) {

  # n distinct random rearrangements of the labels, none equal to the given arrangement: random
  # orders of the positions, drawn again wherever an arrangement repeats. Two arrangements are
  # compared through a random linear combination of their labels.
  size <- length(arrangement)
  shuffled <- matrix(0L, 0, size)
  signature_weights <- stats::runif(size)
  observed_signature <- sum(arrangement * signature_weights)
  signatures <- observed_signature
  while (nrow(shuffled) < n) {
    missing <- n - nrow(shuffled)
    drawn <- order(rep(seq_len(missing), each = size), stats::runif(missing * size)) - rep((seq_len(missing) - 1) * size, each = size)
    drawn <- matrix(arrangement[drawn], missing, size, byrow = TRUE)
    signature <- vapply(seq_len(missing), function(b) sum(drawn[b, ] * signature_weights), 0)
    new <- !duplicated(signature) & !(signature %in% signatures)
    shuffled <- rbind(shuffled, drawn[new, , drop = FALSE])
    signatures <- c(signatures, signature[new])
  }
  shuffled
}

ri_assignment_draws <- function(L_observed, P_observed, nperm) {

  # Alternative assignments for randomization inference: rearrangements of the regions' joint
  # (treatment period, policy) labels, so a region's policy and treatment time move together,
  # never equal to the observed assignment. If there are at most `nperm` alternatives they are
  # all enumerated (exact randomization inference); otherwise `nperm` distinct ones are drawn
  # uniformly, as distinct integers that are then unranked into arrangements. The numbering of
  # arrangements is one-to-one, so uniform integers give uniform assignments. The observed
  # assignment is left out by drawing from one integer fewer and adding 1 to every draw at or
  # above the observed assignment's own number.
  # Returns the draws as matrices L and P (one row per draw, one column per region) and
  # whether every alternative was enumerated.
  labels <- unique(data.frame(L = L_observed, P = P_observed))
  labels <- labels[order(labels$L, labels$P), ]
  arrangement <- match(paste(L_observed, P_observed), paste(labels$L, labels$P))
  counts <- tabulate(arrangement, nrow(labels))
  n_alternatives <- n_arrangements(counts) - 1

  exact <- n_alternatives <= nperm
  if (is.finite(n_alternatives)) {
    observed_rank <- rank_arrangement(arrangement, counts)
    ranks <- if (exact) seq_len(n_alternatives) - 1 else sample.int(n_alternatives, nperm) - 1
    # ranks at or above the observed one are shifted past it
    drawn <- unrank_arrangements(ranks + (ranks >= observed_rank), counts)
  } else {
    drawn <- shuffle_arrangements(arrangement, nperm)
  }
  list(L = matrix(labels$L[drawn], nrow(drawn)), P = matrix(labels$P[drawn], nrow(drawn)), exact = exact)
}


###########################################################################################
# Section 3: Estimates for every assignment                                               #
###########################################################################################

control_means <- function(engine, L, active, use_pre_controls) {

  # For every assignment (row of L) and cell, the weighted mean of the long differences of the
  # controls: the never-treated regions and, with use_pre_controls, the regions not yet treated
  # at t. The control mean for a treated region r is a + bb' xbar_{r,t}: a is the weighted mean of
  # the controls' intercept differences, bb that of their slope differences, so integrating
  # over r's covariates (Karim & Webb 2026, eq. 47) costs one more product. `active` switches
  # regions off as treated regions and as controls (the jackknife deletions).
  # Returns `weight`, the sum of the control weights (0 without any control), `a`, both B x K, and
  # `bb`, B x K x p.
  B <- nrow(L)
  K <- length(engine$cohort)
  p <- dim(engine$Xb)[3]
  is_control <- function(t) {
    controls <- L == NEVER_TREATED
    if (!is.null(t)) controls <- controls | L > t
    if (!is.null(active)) controls <- controls & active
    controls + 0
  }
  if (use_pre_controls) {
    # The controls depend on the period of the cell
    sums <- matrix(0, B, K * (p + 2))
    for (t in unique(engine$period)) {
      columns <- as.vector(outer(which(engine$period == t), (0:(p + 1)) * K, "+"))
      sums[, columns] <- is_control(t) %*% engine$control_terms[, columns, drop = FALSE]
    }
  } else {
    sums <- is_control(NULL) %*% engine$control_terms
  }
  weight <- sums[, seq_len(K), drop = FALSE]
  means <- sums[, -seq_len(K), drop = FALSE] / as.vector(weight)
  list(weight = weight, a = means[, seq_len(K), drop = FALSE],
       bb = array(means[, -seq_len(K)], c(B, K, p)))
}

engine_cell <- function(engine, k, treated, controls) {

  # ATT(r,t) in cell k = (g, t), for every (assignment, region) pair that is treated in period g
  # (`treated`, from treated_pairs), has a long difference and has a control. Returns the pairs
  # as vectors b (assignment) and r (region), with their ATT(r,t)'s.
  pairs <- treated[[as.character(engine$cohort[k])]]
  defined <- engine$valid[pairs$r, k] & controls$weight[pairs$b, k] > 0
  if (all(defined)) {
    b <- pairs$b
    r <- pairs$r
  } else {
    b <- pairs$b[defined]
    r <- pairs$r[defined]
  }
  att <- engine$Dint[r, k] - controls$a[b, k]
  for (j in seq_len(dim(engine$Xb)[3])) {
    att <- att - controls$bb[b, k, j] * engine$Xb[r, k, j]
  }
  list(b = b, r = r, att = att)
}

treated_pairs <- function(engine, L, active) {

  # The (assignment, region) pairs that the assignments treat in each cohort's period
  cohorts <- unique(engine$cohort)
  pairs <- lapply(cohorts, function(g) {
    is_treated <- L == g
    if (!is.null(active)) is_treated <- is_treated & active
    position <- which(is_treated) - 1L
    list(b = position %% nrow(L) + 1L, r = position %/% nrow(L) + 1L)
  })
  names(pairs) <- cohorts
  pairs
}

weighted_mean_of_defined <- function(values, weights) {

  # Row by row, the weighted mean of the entries of `values` that are defined (not NaN);
  # NaN for a row without any
  defined <- !is.nan(values)
  values[!defined] <- 0
  w <- weights * defined
  rowSums(w * values) / rowSums(w)
}

# Weights of the sub-aggregates in the aggregate ATT: their sums of n_t under weighting =
# "att"/"both", equal otherwise
level2_weights <- function(nt, weighting) {
  if (weighting %in% c("att", "both")) nt else matrix(1, nrow(nt), ncol(nt))
}

grouped_estimates <- function(engine, results, agg, weighting, use_pre_controls, L, P, active, policy_names,
                              policy_weighting) {

  # Estimates of a cell-based aggregation ("simple", "cohort", "time", "calendar" and the
  # policy aggregations) for every assignment. An ATT(r,t) belongs to the
  # group of its cell within the policy of its region; the non-policy aggregations are the
  # one-policy case. Per group: num = sum of u ATT(r,t), den = sum of u, nt = sum of n_t.
  # Returns, with one row per assignment:
  #   sub    the sub-aggregates num / den, in the order of the rows of `results` (NaN if undefined)
  #   att_p  each policy's ATT, the weighted mean of its defined sub-aggregates
  #   top    the aggregate ATT, or for a policy aggregation the pooled ATT across policies
  B <- nrow(L)
  group_cols <- setdiff(group_columns(agg), "policy")
  cell_keys <- group_keys(engine$cells, group_cols)
  keys <- unique(cell_keys)
  cell_group <- match(cell_keys, keys)
  n_groups <- length(keys)
  n_policies <- length(policy_names)

  # sums[b, c, p, ] holds num, den, nt and the number of ATT(r,t)'s
  sums <- matrix(0, B * n_groups * n_policies, 4)
  has_att <- matrix(FALSE, B, ncol(L))
  count_regions <- is_policy_agg(agg) && policy_weighting == "treated_regions"
  controls <- control_means(engine, L, active, use_pre_controls)
  treated <- treated_pairs(engine, L, active)
  for (k in seq_along(engine$cohort)) {
    cell <- engine_cell(engine, k, treated, controls)
    if (length(cell$b) == 0) next
    policy <- P[cbind(cell$b, cell$r)]
    counted <- policy >= 1 & policy <= n_policies
    if (count_regions) {
      has_att[cbind(cell$b, cell$r)] <- TRUE
    }
    u <- engine$U[cell$r, k]
    code <- cell$b + B * ((cell_group[k] - 1) + n_groups * (policy - 1))
    added <- rowsum(cbind(u * cell$att, u, engine$NT[cell$r, k], 1)[counted, , drop = FALSE], code[counted], reorder = FALSE)
    rows <- as.numeric(rownames(added))
    sums[rows, ] <- sums[rows, ] + added
  }
  by_group <- function(column) array(sums[, column], c(B, n_groups, n_policies))
  num <- by_group(1)
  den <- by_group(2)
  nt <- by_group(3)
  sub_groups <- num / den
  sub_groups[den <= 0] <- NaN

  # Each policy's ATT_p; with one policy, the aggregate ATT
  slice <- function(values, p) matrix(values[, , p], B, n_groups)
  att_p <- matrix(0, B, n_policies)
  for (p in seq_len(n_policies)) {
    att_p[, p] <- weighted_mean_of_defined(slice(sub_groups, p), level2_weights(slice(nt, p), weighting))
  }

  # Pooled ATT across the policies that have an estimate, with the weights omega_p
  # recomputed from the assignment's own ATT(r,t)'s: equal, the policy's treated observations,
  # its number of ATT(r,t)'s, or its number of treated regions
  if (is_policy_agg(agg)) {
    sum_over_groups <- function(values) {
      matrix(vapply(seq_len(n_policies), function(p) rowSums(slice(values, p)), numeric(B)), B, n_policies)
    }
    omega <- switch(policy_weighting,
      equal = matrix(1, B, n_policies),
      treated_obs = sum_over_groups(nt),
      treated_cells = sum_over_groups(by_group(4)),
      treated_regions = matrix(vapply(seq_len(n_policies), function(p) rowSums(has_att & P == p) + 0, numeric(B)), B, n_policies)
    )
    top <- weighted_mean_of_defined(att_p, omega)
  } else {
    top <- att_p[, 1]
  }

  # Sub-aggregates in the order of the results rows
  result_group <- match(group_keys(results, result_columns(agg)[group_columns(agg) != "policy"]), keys)
  result_policy <- if (is_policy_agg(agg)) match(results$policy, policy_names) else rep(1L, nrow(results))
  sub <- matrix(NaN, B, nrow(results))
  for (i in which(!is.na(result_group) & !is.na(result_policy))) {
    sub[, i] <- sub_groups[, result_group[i], result_policy[i]]
  }
  list(sub = sub, att_p = att_p, top = top)
}

region_sums <- function(engine, L, active, use_pre_controls, each_cell = NULL) {

  # For every assignment (row) and region (column): the sums over the region's ATT(r,t)'s of
  # u ATT(r,t), of u and of n_t. A region has ATT(r,t)'s only in the cells of the cohort the
  # assignment gives it, so num / den is its u-weighted mean ATT (the "region" sub-aggregate).
  # `each_cell`, if given, is a function called with every cell's number and ATT(r,t)'s.
  num <- den <- nt <- matrix(0, nrow(L), ncol(L))
  controls <- control_means(engine, L, active, use_pre_controls)
  treated <- treated_pairs(engine, L, active)
  for (k in seq_along(engine$cohort)) {
    cell <- engine_cell(engine, k, treated, controls)
    if (length(cell$b) == 0) next
    pair <- cell$b + nrow(L) * (cell$r - 1)
    u <- engine$U[cell$r, k]
    num[pair] <- num[pair] + u * cell$att
    den[pair] <- den[pair] + u
    nt[pair] <- nt[pair] + engine$NT[cell$r, k]
    if (!is.null(each_cell)) each_cell(k, cell)
  }
  list(num = num, den = den, nt = nt)
}

# Cell of each results row of agg = "rgt"
result_cells <- function(engine, results) {
  match(group_keys(results, c("gvar", "t")), group_keys(engine$cells, c("gvar", "t")))
}

region_estimates <- function(engine, results, agg, weighting, use_pre_controls, L, active) {

  # Estimates of the region-level aggregations for every assignment, each region keeping its
  # own estimates (used by the jackknife; randomization inference uses stand-in regions
  # instead, see region_level_ri_estimates). "region": a region's u-weighted mean ATT(r,t);
  # "rgt": the ATT(r,t) itself. Returns the sub-aggregates in the order of the results rows
  # (NaN if undefined) and the aggregate ATT, the weighted mean of all defined
  # sub-aggregates.
  B <- nrow(L)
  row_region <- match(results$region, engine$regions)
  sub <- matrix(NaN, B, nrow(results))
  if (agg == "region") {
    sums <- region_sums(engine, L, active, use_pre_controls)
    sub_regions <- sums$num / sums$den
    present <- !is.na(row_region)
    sub[, present] <- sub_regions[, row_region[present]]
    return(list(sub = sub, top = weighted_mean_of_defined(sub_regions, level2_weights(sums$nt, weighting))))
  }

  row_cell <- result_cells(engine, results)
  top_num <- top_den <- numeric(B)
  region_sums(engine, L, active, use_pre_controls, function(k, cell) {
    w <- if (weighting %in% c("att", "both")) engine$NT[cell$r, k] else rep(1, length(cell$r))
    added <- rowsum(cbind(w * cell$att, w), cell$b, reorder = FALSE)
    rows <- as.integer(rownames(added))
    top_num[rows] <<- top_num[rows] + added[, 1]
    top_den[rows] <<- top_den[rows] + added[, 2]
    for (i in which(row_cell == k & !is.na(row_region))) {
      own <- cell$r == row_region[i]
      sub[cell$b[own], i] <<- cell$att[own]
    }
  })
  list(sub = sub, top = top_num / top_den)
}

engine_estimates <- function(engine, results, agg, weighting, use_pre_controls, L, P, active = NULL,
                             policy_names = DEFAULT_POLICY, policy_weighting = "equal") {

  # Every estimate of the chosen aggregation for every assignment: row b of each output
  # belongs to row b of L (treatment periods) and P (policies). At the observed assignment
  # it reproduces the estimates of sub_aggregate_results, aggregate_att and policy_att_results.
  if (agg %in% c("region", "rgt")) {
    est <- region_estimates(engine, results, agg, weighting, use_pre_controls, L, active)
    return(list(sub = est$sub, att_p = matrix(est$top, ncol = 1), top = est$top))
  }
  grouped_estimates(engine, results, agg, weighting, use_pre_controls, L, P, active, policy_names, policy_weighting)
}


###########################################################################################
# Section 4: Randomization inference for "region" and "rgt"                               #
#                                                                                         #
# These aggregations have one treated region per sub-aggregate, and a permutation does not#
# say which region takes the place of which treated region. So in every permutation each  #
# observed treated region gets a stand-in: a region picked at random among those that the #
# permutation gives its treatment time.                                                   #
###########################################################################################

draw_stand_ins <- function(L, has_att, cohorts) {

  # For each draw (row) and each observed treated region (column, with observed cohort
  # cohorts[j]): one region picked at random among those the draw assigns that cohort and
  # that have an ATT(r,t) in the draw; 0 if there is none. That region stands in for the
  # treated region in every period. (Every candidate gets a random number, and the largest wins.)
  picks <- matrix(0L, nrow(L), length(cohorts))
  for (j in seq_along(cohorts)) {
    score <- matrix(stats::runif(length(L)), nrow(L))
    candidate <- L == cohorts[j] & has_att
    score[!candidate] <- -1
    picks[, j] <- max.col(score, ties.method = "first")
    picks[rowSums(candidate) == 0, j] <- 0L
  }
  picks
}

region_level_ri_estimates <- function(engine, results, agg, weighting, use_pre_controls, L, treated_regions,
                                      treatment_times, picks = NULL) {

  # Placebo statistics of agg = "region" and "rgt". For each observed
  # treated region i with cohort g_i, every draw picks one region at random among those it
  # assigns g_i; that region stands in for i in every period. The statistic is the stand-in's
  # u-weighted mean ATT(r,t) ("region") or its ATT(r,t) in each of i's periods ("rgt"), and the
  # aggregate is the weighted mean of the draw's statistics. `picks` fixes the
  # stand-ins instead of drawing them (for tests).
  B <- nrow(L)
  cells <- vector("list", length(engine$cohort))
  sums <- region_sums(engine, L, NULL, use_pre_controls,
                      if (agg == "rgt") function(k, cell) cells[[k]] <<- cell)
  treated <- unique(results$region)
  if (is.null(picks)) {
    picks <- draw_stand_ins(L, sums$den > 0, period_code(treatment_times)[match(treated, treated_regions)])
  }
  row_treated <- match(results$region, treated)

  stats <- matrix(NaN, B, nrow(results))
  level2 <- matrix(0, B, nrow(results))
  row_cell <- if (agg == "rgt") result_cells(engine, results)
  for (i in seq_len(nrow(results))) {
    stand_in <- picks[, row_treated[i]]
    b <- which(stand_in > 0)
    pair <- b + B * (stand_in[b] - 1)
    if (agg == "region") {
      stats[b, i] <- sums$num[pair] / sums$den[pair]
      level2[b, i] <- sums$nt[pair]
    } else {
      cell <- cells[[row_cell[i]]]
      found <- match(pair, cell$b + B * (cell$r - 1))
      b <- b[!is.na(found)]
      stats[b, i] <- cell$att[found[!is.na(found)]]
      level2[b, i] <- engine$NT[stand_in[b], row_cell[i]]
    }
  }
  list(sub = stats, top = weighted_mean_of_defined(stats, level2_weights(level2, weighting)))
}
