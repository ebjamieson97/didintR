###########################################################################################
# estimate_didint.R: the DID-INT estimator                                                #
#                                                                                         #
#   Section 1: didint(), the main function                                                #
#   Section 2: Long differences                                                           #
#   Section 3: ATT(r,t), sub-aggregates and the aggregate ATT                             #
#   Section 4: Regressions and edge-case standard errors                                  #
#   Section 5: Jackknife                                                                  #
#   Section 6: Randomization inference                                                    #
#                                                                                         #
# The first stage is in common_computation.R, the argument and data checks are in         #
# data_checks.R and date_helpers.R, and the engine that recomputes the estimates for      #
# the jackknife and the randomization inference is in batched_engine.R. The second        #
# stage under common adoption, a single regression, is in common_adoption.R.              #
#                                                                                         #
# Papers referred to in the comments:                                                     #
#   Karim & Webb (2026), "Good Controls Gone Bad: Difference-in-Differences with          #
#       Covariates" (the DID-INT paper; equation numbers are from this paper)             #
#   Karim, Webb, Austin & Strumpf (2026), "Difference-in-Differences with Unpoolable      #
#       Data" (the UN-DID paper)                                                          #
#   Austin, Strumpf, Karim & Webb (2026), "Which Policy Works, and Where?"                #
#   Callaway & Sant'Anna (2021), "Difference-in-Differences with multiple time periods"   #
#   MacKinnon & Webb (2020), "Randomization inference for difference-in-differences       #
#       with few treated clusters"                                                        #
#   Racine & MacKinnon (2007), "Inference via kernel smoothing of bootstrap P values"     #
#   MacKinnon, Nielsen & Webb (2023), "Cluster-robust inference: A guide to empirical     #
#       practice" and "Fast and reliable jackknife and bootstrap methods for              #
#       cluster-robust inference"                                                         #
###########################################################################################


###########################################################################################
# Section 1: didint(), the main function                                                  #
###########################################################################################

#' Integrated difference-in-differences (DID-INT)
#'
#' Estimates the average effect of treatment on the treated (ATT) while accounting for
#' covariates whose effects on the outcome may vary by region, by time, or by both region and
#' time.
#'
#' @details
#' Under staggered adoption (treated regions with different treatment times) the estimator of
#' Karim & Webb (2026) is computed in five steps:
#'
#' 1. First stage: a covariate-adjusted mean of the outcome, `lambda(r,t)`, is estimated for
#'    every region `r` and period `t`, with the covariate effects restricted as the `ccc`
#'    argument specifies.
#' 2. Long differences: for every region, the change in `lambda` between a period `t` and the
#'    period just before a cohort's treatment time.
#' 3. ATT(r,t): for each treated region `r` and each period `t` from its treatment time on, its
#'    long difference minus the weighted mean of the long differences of its controls: the
#'    never-treated regions and, with `notyet = TRUE`, the regions not yet treated at `t`.
#' 4. Sub-aggregate ATTs: weighted means of the ATT(r,t)'s within the groups of the chosen `agg`.
#' 5. Aggregate ATT: the weighted mean of the sub-aggregate ATTs.
#'
#' With `combine_policies = TRUE`, an optional sixth step pools the ATTs of different policies.
#'
#' Under common adoption (every treated region treated at the same time) the first stage is the
#' same and steps 2 to 5 are replaced by one regression, as in Karim, Webb, Austin & Strumpf
#' (2026, Section 5.1): the first-stage estimates of every region and period are regressed on
#' region effects, period effects and the treatment indicator, and the coefficient of the
#' treatment indicator is the ATT. It compares the periods from treatment on with all the
#' pre-treatment periods, instead of with the period just before treatment. Under `ccc = "int"`
#' with covariates the regression uses each cell's fitted outcome at covariate means of the
#' treated regions, which keeps the integration of Karim & Webb (2026). There are no ATT(r,t)'s
#' and no sub-aggregate ATTs: the result is the aggregate ATT or, with a policy aggregation, the
#' ATT of each policy, from one such regression per policy on that policy's treated regions and
#' the controls.
#'
#' The arguments `treated_regions` and `treatment_times` should be entered such that the first
#' element of `treated_regions` is the region treated at the date entered as the first element
#' of `treatment_times`, and so on. A single treatment time applies to every treated region.
#'
#' @section Inference:
#' An ATT(r,t) is estimated from one treated region and its controls, and the treated region's
#' leverage is 1, so its HC2, HC3 and HC4 standard errors are `NaN`. The HC standard error of a
#' sub-aggregate or aggregate comes from the spread of the estimates it averages and treats them
#' as independent; estimates that share control regions are not, so it can be too small. The
#' jackknife and the randomization inference do not rely on that independence. Under common
#' adoption the HC standard error is that of the treatment indicator's coefficient in the
#' regression on region and period effects, which has one observation per region-period cell.
#'
#' A jackknife needs at least two treated and two control regions, overall and for each
#' estimate, and the sub-aggregates of `"region"` and `"rgt"`, which each have a single treated
#' region, never have jackknife standard errors. Estimates that cannot be computed are `NA`.
#'
#' @section The wide table:
#' The `table` element of the result (also returned by `as.data.frame()`) has one row per
#' sub-aggregate ATT:
#'
#' - The columns identifying the sub-aggregate: `treatment_time` (`"cohort"`); `g1`, `time` and
#'   `gvar` (`"simple"`: the period before treatment, the period, and the treatment time);
#'   `region` (`"region"`); `region`, `gvar` and `t` (`"rgt"`); `periods_post_treat` (`"time"`);
#'   `t` (`"calendar"`). The policy aggregations add a `policy` column.
#' - The sub-aggregate ATT, in `att_cohort`, `att_gt`, `att_r`, `att_rgt`, `att_t`,
#'   `att_calendar` or `att_p`, and its inference in the columns with the same name prefixed by
#'   `se_` and `pval_` (HC standard error and p-value), `jknifese_` and `jknifepval_` (jackknife
#'   standard error and p-value) and `ri_pval_` (randomization inference p-value).
#' - The aggregate ATT, `agg_att`, with the same prefixes, on the first row. For the policy
#'   aggregations each policy's ATT is in `att_p` on the first row of that policy and, with
#'   `combine_policies = TRUE`, the pooled ATT is in `att_pool` on the first row and each
#'   policy's weight in it is in `policy_weights`.
#' - `nperm`: the number of permutations used in the randomization inference (first row).
#' - `weights`: the weight of each sub-aggregate in the aggregate ATT (for the policy
#'   aggregations, in its policy's ATT). It is `NA` when the sub-aggregates are weighted
#'   equally, under `weighting = "none"` or `"diff"`, and for `agg = "policy"`.
#' - `adoption`: `"common"` if every treated region has the same treatment time, otherwise
#'   `"staggered"`.
#' - `period`, `start_date` and `end_date`: the period length and the date range of the data used.
#'
#' Under common adoption the table has a single row with `agg_att`, its inference columns,
#' `nperm`, `adoption`, `period`, `start_date` and `end_date`; with a policy aggregation it has
#' the columns of `agg = "policy"`, one row per policy.
#'
#' @param outcome Name of the column with the outcome of interest.
#' @param region Name of the column with the region of each observation.
#' @param time Name of the column with the date of each observation.
#' @param data The data: a data.frame, or an object that extends it such as a tibble or a
#'   data.table. It is not changed.
#' @param gvar Name of the column with the time of first treatment of each region (missing,
#'   `0` or `""` for never-treated regions). Use either `gvar`, or `treated_regions` and
#'   `treatment_times`.
#' @param treated_regions A vector of strings or numbers with the treated regions, of the same
#'   type as the column named by `region`.
#' @param treatment_times A vector with the treatment times of the `treated_regions`: strings,
#'   Dates or 4 digit years.
#' @param pvar Name of the column with the policy each region adopts (constant within a region;
#'   missing, `0`, `"0"` or `""` for never-treated regions). Use either `pvar` or
#'   `treated_policies`.
#' @param treated_policies A vector with the policies of the `treated_regions`, in the same
#'   order. It cannot be combined with `gvar` (use `pvar` instead). If neither `pvar` nor
#'   `treated_policies` is given, every treated region has the same policy. Policies only matter
#'   for the policy aggregations: controls are never-treated regions (and, with `notyet`,
#'   not-yet-treated regions) whatever their policy.
#' @param date_format Date format (for example `"yyyy"` or `"yyyy-mm-dd"`) of the string dates in
#'   the time column and in the `start_date`, `end_date` and `treatment_times` arguments.
#' @param covariates A character vector with the names of the covariates, or `NULL`. Numeric
#'   columns are used as they are; character and factor columns are turned into dummies. The
#'   order of the covariates matters when covariates are collinear: under `ccc = "hom"`,
#'   `"region"`, `"time"` and `"int"`, a covariate that is a linear combination of covariates
#'   listed before it is dropped wherever the covariate slopes are estimated (in all the data, in
#'   each region, in each period, or in each region-period cell). A warning names the dropped
#'   covariates under `"hom"`, `"region"` and `"time"`, and under `"int"` the ATT(r,t)'s that
#'   depend on a dropped covariate.
#' @param ccc Which version of DID-INT to use, that is, how the effects of the covariates may
#'   vary: `"hom"` (not at all), `"time"` (by period), `"region"` (by region), `"add"` (by region
#'   plus by period) or `"int"` (by region-period cell). The long differences are the integrated
#'   ones of Karim & Webb (2026, eqs. 46-47): the change in a region's covariate slopes is
#'   evaluated at the treated region's covariate means. That covariate term cancels in every
#'   ATT(r,t) except under `"int"`, so only `"int"` estimates with covariates depend on it.
#' @param agg The aggregation method. Each option groups the ATT(r,t)'s differently: `"cohort"`
#'   (by treatment time), `"simple"` (by treatment time and period), `"region"` (by treated
#'   region), `"rgt"` (no grouping: one ATT per treated region and period), `"time"` (by periods
#'   since treatment), `"calendar"` (by period), and the policy aggregations `"policy"`,
#'   `"policy_gt"`, `"policy_cohort"`, `"policy_calendar"` and `"policy_time"`. Every
#'   sub-aggregate is a weighted mean of ATT(r,t) estimates, and the aggregate ATT is a weighted
#'   mean of the sub-aggregates, so it can differ across `agg` options (it does not under
#'   `weighting = "att"` or `"both"`). The policy aggregations form the same sub-aggregates
#'   within each policy (`"policy"` has one per policy) and report each policy's ATT instead of
#'   the aggregate ATT. Unlike the group effects of Callaway & Sant'Anna (2021), which weight a
#'   cohort's post-treatment periods equally, `"cohort"` weights them as `weighting` specifies.
#'   Under common adoption there are no sub-aggregates and `agg` only decides whether one ATT is
#'   estimated (every option that is not a policy aggregation) or one per policy (every policy
#'   aggregation).
#' @param weighting Which of the three averages behind an estimate are weighted by numbers of
#'   observations: the controls' long differences within each ATT(r,t) (first), the ATT(r,t)'s
#'   within each sub-aggregate ATT (second), and the sub-aggregate ATTs within the aggregate ATT
#'   (third). `"diff"` weights the first, `"att"` the second and third, `"both"` all three, and
#'   `"none"` none. Under common adoption there is one regression instead of three averages:
#'   `"none"` weights its region-period cells equally, and every other option weights them by
#'   their numbers of observations.
#' @param combine_policies With a policy aggregation, also report the pooled estimate across
#'   policies, the `policy_weighting`-weighted mean of the policies' ATTs, with its own
#'   inference. Its HC standard error has (number of policies - 1) degrees of freedom, so two
#'   policies give one degree of freedom. With a non-policy aggregation there is nothing to pool
#'   and the argument is ignored.
#' @param policy_weighting Weight of each policy in the pooled ATT: `"equal"` (the typical
#'   policy), `"treated_obs"` (the policy's treated observations), `"treated_cells"` (its number
#'   of treated region-periods) or `"treated_regions"` (its number of treated regions). Only used
#'   with `combine_policies = TRUE`.
#' @param factor The covariates that are categorical although their categories are coded as
#'   numbers: a character vector such as `c("educ", "race")` or a formula such as
#'   `~ educ + race`. Character and factor covariates are always categorical. A categorical
#'   covariate becomes one dummy variable for every category but one.
#' @param ref A named list or named character vector with the reference (baseline) category of
#'   categorical covariates, for example `c(industry = "retail")`. By default the reference
#'   category is the first level of a factor, and otherwise the first category in sorted order.
#' @param freq The length of a period of the analysis: `"year"`, `"month"`, `"week"` or
#'   `"day"`. By default the longest gap between dates in the data.
#' @param freq_multiplier An integer by which `freq` is multiplied, for example `freq = "year"`
#'   and `freq_multiplier = 2` for two-year periods.
#' @param start_date,end_date Data before `start_date` or after `end_date` are dropped, and the
#'   periods are counted from `start_date`. A Date, a 4 digit year, or a string in the format
#'   `date_format`. A year stands for its first day: `end_date = 2002` drops the data after 1
#'   January 2002.
#' @param nperm The number of unique permutations (not including the observed assignment of
#'   treatment times) used in the randomization inference. If no more than `nperm` unique
#'   permutations exist, all of them are used.
#' @param ri_kernel_cutoff When the randomization inference uses fewer than `ri_kernel_cutoff`
#'   permutations (because `nperm` is that small, or because no more unique permutations exist),
#'   its p-values are kernel-smoothed (Racine & MacKinnon 2007) instead of counting the placebo
#'   estimates at least as large as the observed one. Set it to `NULL`, `FALSE` or `0` to never
#'   smooth.
#' @param seed A positive integer that sets the random numbers of the randomization inference. The
#'   same seed gives the same permutations, as long as the regions are in the same order. When a seed is given, the state of R's random number
#'   generator is left untouched; by default a seed is drawn from it.
#' @param use_pre_controls,notyet Whether pre-treatment periods of treated regions are used as
#'   controls. The two are aliases; `notyet` is used if both are given. It has no effect under
#'   common adoption, where no region is treated later than another.
#' @param hc Which heteroskedasticity-consistent covariance matrix estimator to use: `0`, `1`,
#'   `2`, `3` or `4` (or `"hc0"`, `"hc1"`, `"hc2"`, `"hc3"`, `"hc4"`).
#' @param truejack Whether the jackknife re-estimates the first stage for every deleted region.
#'   Only relevant for `ccc = "add"`, `"time"` and `"hom"`, where the covariate effects depend on
#'   all regions, so that deleting a region changes the `lambda` of the others.
#' @param edgecase Whether to compute the standard error of an ATT(r,t) with a single control
#'   region from the variances and covariances of the first-stage estimates. (With at least two
#'   control regions the standard error comes from the regression of the long differences on a
#'   constant and the treatment indicator.) Under `ccc = "int"` with covariates the ATT also
#'   depends on the treated region's covariate means, which this standard error treats as fixed.
#'   Every `edgecase` standard error assumes that observations in different region-period cells
#'   are independent, as in repeated cross-sections. With panel data, where the same individuals
#'   are observed in several periods, it omits the covariances between a region's periods and is
#'   generally biased. Not available for `ccc = "add"`. Under common adoption the regression
#'   lacks residual degrees of freedom only with one treated region, one control region, one
#'   period before treatment and one from treatment on; `edgecase` gives the standard error in
#'   that case and changes nothing otherwise.
#'
#' @returns An object of class `didint`. Printing it shows a summary of the specification, the
#'   aggregate ATT and the sub-aggregate ATTs. It is a list with the elements
#'
#' - `agg`: the aggregate ATT (for the policy aggregations, the ATT of each policy and, with
#'   `combine_policies = TRUE`, the pooled ATT).
#' - `sub`: the sub-aggregate ATTs of the chosen `agg`, with the weight of each in the aggregate
#'   ATT (`NA` when they are weighted equally). It has no rows under common adoption, unless a
#'   policy aggregation is used.
#' - `att_rt`: the ATT of each treated region in each period from its treatment time on, with the
#'   number of control regions behind it (`n_controls`) and the treated region's numbers of
#'   observations (`n_t` in period `t`; `n` in period `t` and in the period before treatment,
#'   `g1`, together). It has no rows under common adoption.
#' - `specs`: a list with the specification that was estimated, including the period length, the
#'   date range and the number of permutations used. `adoption` is `"common"` or `"staggered"`.
#' - `table`: every result in one wide table (see below).
#'
#' In `agg` and `sub` the estimates are in the column `att`, with `se` and `pval` (HC standard
#' error and p-value), `jknife_se` and `jknife_pval` (jackknife standard error and p-value) and
#' `ri_pval` (randomization inference p-value). [coef()][coef.didint] and [stderror()] return the
#' estimates and standard errors as vectors.
#'
#' @references
#' Karim & Webb (2026). "Good Controls Gone Bad: Difference-in-Differences with Covariates".
#' <https://arxiv.org/abs/2412.14447>
#'
#' Karim, Webb, Austin & Strumpf (2026). "Difference-in-Differences with Unpoolable Data".
#' <https://arxiv.org/abs/2403.15910>
#'
#' MacKinnon & Webb (2020). "Randomization inference for difference-in-differences with few
#' treated clusters". \doi{10.1016/j.jeconom.2020.04.024}
#'
#' Racine & MacKinnon (2007). "Inference via kernel smoothing of bootstrap P values".
#' \doi{10.1016/j.csda.2006.11.013}
#'
#' Callaway & Sant'Anna (2021). "Difference-in-Differences with multiple time periods".
#' \doi{10.1016/j.jeconom.2020.12.001}
#'
#' @seealso [didint_plot()] for parallel trends and event study plots.
#'
#' @examples
#' # Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
#' set.seed(1)
#' data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
#'                     stringsAsFactors = FALSE)
#' data$x <- rnorm(nrow(data))
#' data$y <- 0.5 * data$x + rnorm(nrow(data))
#'
#' result <- didint("y", "region", "year", data,
#'                  treated_regions = c("a", "b", "c", "d"),
#'                  treatment_times = c(2004, 2004, 2006, 2006),
#'                  covariates = "x", nperm = 399, seed = 1)
#' result
#' result$sub
#' coef(result)
#'
#' # One ATT per number of periods since treatment, with not-yet-treated regions as controls
#' didint("y", "region", "year", data,
#'        treated_regions = c("a", "b", "c", "d"),
#'        treatment_times = c(2004, 2004, 2006, 2006),
#'        covariates = "x", ccc = "hom", agg = "time", notyet = TRUE,
#'        nperm = 399, seed = 1)
#' @export
didint <- function(outcome,
                   region,
                   time,
                   data,
                   gvar = NULL,
                   treated_regions = NULL,
                   treatment_times = NULL,
                   pvar = NULL,
                   treated_policies = NULL,
                   date_format = NULL,
                   covariates = NULL,
                   ccc = "int",
                   agg = "cohort",
                   weighting = "both",
                   combine_policies = FALSE,
                   policy_weighting = "equal",
                   factor = NULL,
                   ref = NULL,
                   freq = NULL,
                   freq_multiplier = 1,
                   start_date = NULL,
                   end_date = NULL,
                   nperm = 999,
                   ri_kernel_cutoff = 99,
                   seed = NULL,
                   use_pre_controls = FALSE,
                   notyet = NULL,
                   hc = "hc1",
                   truejack = FALSE,
                   edgecase = FALSE) {

  #--------------------------------------------------------------------------------------
  # Step 1: Check the arguments
  #--------------------------------------------------------------------------------------

  hc <- hc_checks(hc)
  data_type_check(data)
  check_column_name(outcome, "outcome")
  check_column_name(region, "region")
  check_column_name(time, "time")
  if (!is.null(gvar)) check_column_name(gvar, "gvar")
  if (!is.null(pvar)) check_column_name(pvar, "pvar")
  covariates <- check_covariates(covariates)
  factor <- check_factor(factor)
  ref <- check_ref(ref)
  date_format <- check_date_format(date_format)
  freq_multiplier <- check_positive_integer(freq_multiplier, "freq_multiplier")
  if (is.null(freq) && freq_multiplier != 1) {
    warning("'freq_multiplier' is only used together with 'freq'. It is ignored.", call. = FALSE)
  }
  check_flag(combine_policies, "combine_policies")
  check_flag(truejack, "truejack")
  check_flag(edgecase, "edgecase")

  # Let notyet override use_pre_controls
  check_flag(use_pre_controls, "use_pre_controls")
  if (!is.null(notyet)) {
    use_pre_controls <- check_flag(notyet, "notyet")
  }

  # Treated regions and their treatment times, from gvar or from treated_regions and treatment_times
  treated <- gvar_or_treatment_times(gvar, treatment_times, treated_regions, data, region,
                                     event = FALSE, check = "estimate_didint")
  treated_regions <- treated$treated_regions
  treatment_times <- treated$treatment_times

  # Policy of each treated region, from pvar or treated_policies
  region_policies <- policy_assignments(pvar, treated_policies, treated_regions, gvar, data, region)

  start_date <- start_end_date_checks(start_date, "start_date", date_format)
  end_date <- start_end_date_checks(end_date, "end_date", date_format)

  ccc <- check_option(ccc, "ccc", c("hom", "time", "region", "add", "int"))
  if (is.null(seed)) {
    seed <- sample.int(1000000, 1)
  }
  seed <- check_seed(seed)
  nperm <- check_positive_integer(nperm, "nperm")
  ri_kernel_cutoff <- check_ri_kernel_cutoff(ri_kernel_cutoff)

  if (identical(tolower(agg), "none")) {
    stop("agg = \"none\" has been removed; every agg reports the aggregate ATT in agg_att. Use e.g. agg = \"simple\".",
         call. = FALSE)
  }
  agg <- check_option(agg, "agg", c("cohort", "region", "simple", "rgt", "time", "calendar",
                                    "policy", "policy_gt", "policy_cohort", "policy_calendar", "policy_time"))
  weighting <- check_option(weighting, "weighting", c("both", "none", "att", "diff"))

  # Pooling across policies only exists for the policy aggregations; with any other agg,
  # combine_policies has nothing to pool and is ignored
  policy_weighting <- check_option(policy_weighting, "policy_weighting",
                                   c("equal", "treated_obs", "treated_cells", "treated_regions"))
  if (!combine_policies && policy_weighting != "equal") {
    stop("'policy_weighting' only applies when 'combine_policies = TRUE'.", call. = FALSE)
  }
  if (!is_policy_agg(agg)) {
    combine_policies <- FALSE
  }

  #--------------------------------------------------------------------------------------
  # Step 2: Clean the data and match its dates to periods
  #--------------------------------------------------------------------------------------

  # Work on a copy of the columns that are needed; `data` itself is not changed
  data_copy <- working_data(data, outcome, region, time, covariates)

  # Check that the specified columns exist and can be processed
  validated <- validate_data(data_copy, outcome, region, time, covariates, treatment_times, date_format,
                             warn_missing_covariates = FALSE)
  data_copy <- validated$data_copy

  # Treated regions and treatment times as vectors of the same length, each region listed once.
  # A single treatment time applies to every treated region.
  treated <- check_treated_regions(treated_regions, validated$treatment_times)
  treated_regions <- treated$treated_regions
  treatment_times <- treated$treatment_times

  # Drop rows with missing values
  data_copy <- check_missing_vals(data_copy, region, time, covariates)

  # The region column and treated_regions must both be numbers or both be strings
  validate_region_types(treated_regions, data_copy, region)
  data_copy$region_71X9yTx <- data_copy[[region]]
  if (length(unique(data_copy$region_71X9yTx)) == 1) {
    stop("Not enough non-missing observations: found only 1 region after dropping missing observations.", call. = FALSE)
  }

  # Convert dates to Date objects and keep the data between start_date and end_date
  dated <- validate_and_convert_dates(data_copy, time, treatment_times, date_format, freq, start_date, end_date)

  # Leave out the treated regions that are not in the data, before their treatment times can
  # affect the periods
  treated <- validate_treated_regions(treated_regions, dated$treatment_times, dated$data_copy)

  # How dates are written in warnings and errors
  message_date <- message_date_label(dated$data_copy[[time]], date_format)

  # Build the period grid and match every date and treatment time to a period on it
  matched <- perform_date_matching(dated$data_copy, dated$all_times, dated$freq, freq_multiplier, dated$start_date,
                                   dated$end_date, treated$treatment_times, treated$treated_regions, message_date)
  data_copy <- matched$data_copy
  treated_regions <- matched$treated_regions
  treatment_times <- matched$treatment_times
  match_to_these_dates <- matched$match_to_these_dates
  period <- matched$period
  if (length(treated_regions) == 0) {
    stop("None of the treated regions has a treatment time within the data used (after its first date and no later ",
         "than its last date).", call. = FALSE)
  }

  # Added to the messages about ATTs that cannot be computed
  hint <- start_date_hint(dated$start_date, dated$all_times, match_to_these_dates, message_date)

  # Make sure control regions exist (among them the regions treated after the last date).
  # Not-yet-treated regions can only serve as controls when there are at least two treatment times.
  if (length(setdiff(unique(data_copy$region_71X9yTx), treated_regions)) == 0) {
    if (!use_pre_controls) {
      stop("No control regions were found.", call. = FALSE)
    } else if (length(unique(treatment_times)) == 1) {
      stop("No valid control regions were found.", call. = FALSE)
    }
  }

  # Leave out the treated regions that enter no estimate, for example because they are not
  # observed before their treatment time
  if (length(unique(treatment_times)) > 1) {
    used <- drop_unused_treated_regions(data_copy, treated_regions, treatment_times, match_to_these_dates, use_pre_controls,
                                        hint = hint)
    data_copy <- used$data_copy
    treated_regions <- used$treated_regions
    treatment_times <- used$treatment_times
  }

  # Common adoption: every treated region is first treated in the same period. The second
  # stage is then a single regression that gives the aggregate ATT, or one per policy with a
  # policy aggregation; there are no sub-aggregates and no not-yet-treated regions.
  common_adoption <- length(unique(treatment_times)) == 1
  if (common_adoption) {
    used <- drop_treated_regions_without_window(data_copy, treated_regions, treatment_times)
    data_copy <- used$data_copy
    treated_regions <- used$treated_regions
    treatment_times <- used$treatment_times
    if (length(treated_regions) == 0) {
      stop("None of the treated regions is observed both before and from its treatment time.", call. = FALSE)
    }
    agg <- if (is_policy_agg(agg)) "policy" else "none"
    use_pre_controls <- FALSE
  }

  # Regions as strings from here on (as are treated_regions)
  as_strings <- validate_string_treated_regions(data_copy, treated_regions = treated_regions)
  data_copy <- as_strings$data_copy
  treated_regions <- as_strings$treated_regions

  # The period of each observation
  data_copy$time_dmG5fpM <- data_copy$time_71X9yTx

  # Convert categorical covariates into numeric dummy variable columns
  processed <- process_covariates(covariates, data_copy, ref, factor)
  covariates <- processed$covariates
  data_copy <- processed$data_copy
  covariates_to_include <- processed$covariates_to_include

  # The edgecase standard errors are not available for ccc = "add" (its first stage is rank deficient)
  if (edgecase && ccc == "add") {
    warning("'edgecase' standard errors are not available for the 'ccc = add' option.", call. = FALSE)
    edgecase <- FALSE
  }

  # Under "int" and "region" deleting a region does not change the other regions' estimates, so
  # the jackknife never needs to re-estimate the first stage
  if (ccc %in% c("int", "region")) {
    truejack <- FALSE
  }

  #--------------------------------------------------------------------------------------
  # Step 3: First stage. lambda_{r,t}, the covariate-adjusted mean outcome of each region
  # and period (Karim & Webb 2026, eq. 45)
  #--------------------------------------------------------------------------------------

  first <- first_stage(data_copy, ccc, covariates_to_include, hc, edgecase, treatment_times = treatment_times,
                       match_to_these_dates = match_to_these_dates, treated_regions = treated_regions,
                       use_pre_controls = use_pre_controls, common_adoption = common_adoption)

  # Policies of the treated regions. They only enter the policy aggregations: controls do not
  # depend on policy, so every other agg treats all treated regions as having one policy.
  policy <- default_policy_options(treated_regions)
  if (is_policy_agg(agg)) {
    policy <- list(labels = region_policies[treated_regions], pooled = combine_policies, weighting = policy_weighting)
  }

  if (common_adoption) {

    #--------------------------------------------------------------------------------------
    # Steps 4 to 6 under common adoption: one regression of the first-stage estimates on
    # region effects, period effects and the treatment indicator gives the ATT (Karim, Webb,
    # Austin & Strumpf 2026, Section 5.1), with its HC standard error, its jackknife and its
    # randomization inference. There are no ATT(r,t)'s.
    #--------------------------------------------------------------------------------------

    second <- with_seed(seed, common_adoption_second_stage(first, data_copy, treatment_times[1], policy, is_policy_agg(agg),
                                                           ccc, covariates_to_include, weighting, hc, truejack, nperm,
                                                           ri_kernel_cutoff))
    results <- second$results
    randomize <- second$randomize
    att_rt <- empty_att_rt()

  } else {

    # Integrated long differences (Karim & Webb 2026, eqs. 46-47) add a covariate term to each
    # long difference. It cancels in ATT(r,t) for every ccc except "int": it is zero for "hom"
    # and "region", and for "time" and "add" the treated region and its controls carry the same
    # time slopes at the same covariate means. So it is only applied under "int" with covariates.
    integration <- if (ccc == "int" && length(covariates_to_include) > 0) first$fit

    #--------------------------------------------------------------------------------------
    # Step 4: Long differences of the lambdas
    #--------------------------------------------------------------------------------------

    # diff_df holds the long differences of the treated regions and of their controls;
    # ri_diff_df the extra ones that randomization inference needs
    long_diffs <- construct_diff_df(first, treated_regions, treatment_times, match_to_these_dates, use_pre_controls,
                                    hint = hint)
    diff_df <- long_diffs$diff_df
    ri_diff_df <- long_diffs$ri_diff_df

    # Randomization inference is only possible if every region has every long difference
    # and every treated region is observed in the period before its treatment
    base_periods <- date_index(treatment_times, match_to_these_dates) - 1
    observed <- paste(data_copy$region_71X9yTx, date_index(data_copy$time_71X9yTx, match_to_these_dates))
    has_base_period <- all(paste(treated_regions, base_periods) %in% observed)
    randomize <- check_prior_to_ri(diff_df, ri_diff_df, has_base_period)

    #--------------------------------------------------------------------------------------
    # Step 5: ATT(r,t) for every treated region and post-treatment period (Karim & Webb 2026,
    # eq. 48), then the sub-aggregates of the chosen agg and the aggregate ATT, all weighted
    # means of ATT(r,t)'s (eq. 49)
    #--------------------------------------------------------------------------------------

    # Warn where the data leave an ATT(r,t) undetermined: under "int", the ATT(r,t)'s that
    # depend on covariates dropped from a cell's regression; under "add", rank deficiency
    # beyond the split of the slopes between regions and periods
    if (!is.null(integration)) {
      warn_dropped_covariates_int(integration, diff_df, message_date)
    }
    if (ccc == "add") {
      warn_additive_identification(first$fit, diff_df, weighting)
    }

    att_rt <- build_att_rt(diff_df, weighting, hc, first$vcov_lambda, integration = integration, policies = policy$labels)
    results <- sub_aggregate_results(att_rt, agg, weighting, hc, pooled = policy$pooled)
    if (is_policy_agg(agg)) {
      # Each policy's ATT and, with combine_policies, the pooled ATT across policies
      results <- policy_att_results(results, att_rt, agg, weighting, hc, policy)
    } else {
      results <- aggregate_att(results, agg, weighting, hc)
    }

    #--------------------------------------------------------------------------------------
    # Step 6: Jackknife and randomization inference. Both recompute the same weighted means,
    # on each deletion of a region and on each permutation of the treatment assignment.
    #--------------------------------------------------------------------------------------

    results <- jackknife_procedure(results, att_rt, diff_df, agg, weighting, use_pre_controls, truejack, data_copy, ccc,
                                   covariates_to_include, treated_regions, treatment_times, match_to_these_dates,
                                   integration = integration, policy = policy)
    if (randomize) {
      results <- with_seed(seed, randomization_inference(results, att_rt, rbind(diff_df, ri_diff_df), agg, weighting,
                                                         use_pre_controls, treated_regions, treatment_times, nperm,
                                                         ri_kernel_cutoff, integration = integration, policy = policy))
    }
  }

  #--------------------------------------------------------------------------------------
  # Step 7: Add the adoption type, the period length and the date range to the results
  #--------------------------------------------------------------------------------------

  results$adoption <- if (common_adoption) "common" else "staggered"
  if (is.null(date_format) || date_format == "yyyy") {
    date_format <- assume_date_format(period)
  }
  results$period <- period_string(period)
  results$start_date <- parse_date_to_string_didint(min(data_copy$date_71X9yTx), date_format)
  results$end_date <- parse_date_to_string_didint(max(data_copy$date_71X9yTx), date_format)

  #--------------------------------------------------------------------------------------
  # Step 8: Return the results, arranged into a didint object (see results.R)
  #--------------------------------------------------------------------------------------

  specs <- list(outcome = outcome, covariates = as.character(covariates), ccc = ccc, agg = agg,
                adoption = results$adoption[1], weighting = weighting, notyet = use_pre_controls, hc = hc,
                truejack = truejack, edgecase = edgecase, combine_policies = combine_policies,
                policy_weighting = policy_weighting, nperm = if (randomize) results$nperm[1] else NA_real_,
                ri_kernel_cutoff = ri_kernel_cutoff, seed = seed, period = results$period[1],
                start_date = results$start_date[1], end_date = results$end_date[1])
  new_didint(results, att_rt, specs)
}


###########################################################################################
# Section 2: Long differences                                                             #
#                                                                                         #
# A long difference is the change in a region's lambda between a period t and g1, the     #
# period just before a cohort's treatment time g (Karim & Webb 2026, eq. 46). Each        #
# (t, g1) pair is a "cell" of cohort g. The treated regions of cohort g and their         #
# controls each have one long difference per cell.                                        #
###########################################################################################

long_difference_rows <- function(first, region, t, g1, treated_time, treat) {

  # Long differences of the regions in the cells (t, g1) of the cohorts treated_time (vectors of
  # the same length):
  #   diff       lambda_{r,t} - lambda_{r,g1} (NA if the region is not observed in t or g1)
  #   n          observations behind the long difference, n_{r,t} + n_{r,g1}
  #   n_t        observations in period t, n_{r,t}
  #   index_g1, index_t  numbers of the first-stage cells (r,g1) and (r,t): the positions of
  #              their lambdas in the covariance matrix of the lambdas, and their rows in the
  #              covariate fit
  # `treat` labels the rows: 1 treated, 0 control, -1 only used by randomization inference.
  fit <- first$fit
  index_t <- find_cell(fit, region, t)
  index_g1 <- find_cell(fit, region, g1)
  lambda <- first$lambda_df$lambda
  n_t <- ifelse(is.na(index_t), 0, fit$n[index_t])
  n_g1 <- ifelse(is.na(index_g1), 0, fit$n[index_g1])
  data.frame(region = region, treated_time = treated_time, t = t, g1 = g1, diff = lambda[index_t] - lambda[index_g1],
             treat = rep(treat, length(region)), n = n_t + n_g1, n_t = n_t, index_g1 = index_g1, index_t = index_t,
             stringsAsFactors = FALSE)
}

# A number that identifies each (t, g1) cell of a table
cell_code <- function(df) as.numeric(df$t) * 1e7 + as.numeric(df$g1)

cells_with_pairs <- function(diff_df) {

  # The rows in (t, g1) cells that have both a treated and a control long difference
  code <- cell_code(diff_df)
  code %in% intersect(code[diff_df$treat == 1], code[diff_df$treat == 0])
}

construct_diff_df <- function(first, treated_regions, treatment_times, match_to_these_dates, use_pre_controls,
                              jackknife = FALSE, without = NULL, hint = "") {

  # Build the long differences behind every ATT(r,t), from the result of first_stage(). Returns
  # a list with
  #   diff_df     the long differences of the treated regions in their own cohort's cells
  #               (treat = 1) and those of their controls in the same cells (treat = 0)
  #   ri_diff_df  the long differences of the treated regions in the cells of the other cohorts
  #               (treat = -1), which randomization inference needs to give a region another
  #               region's treatment time
  # With `jackknife = TRUE` the region `without` has been deleted: only diff_df is returned.
  if (jackknife) {
    keep <- treated_regions != without
    treated_regions <- treated_regions[keep]
    treatment_times <- treatment_times[keep]
  }
  lambda_df <- first$lambda_df

  # Treated regions: one long difference for every period after g1 in which the region is observed
  base_periods <- match_to_these_dates[date_index(treatment_times, match_to_these_dates) - 1]
  treated_rows <- lapply(seq_along(treated_regions), function(i) {
    t <- sort(lambda_df$time[lambda_df$region == treated_regions[i] & lambda_df$time > base_periods[i]])
    list(which = rep(i, length(t)), t = t)
  })
  which_region <- unlist(lapply(treated_rows, function(rows) rows$which))
  t <- do.call(c, lapply(treated_rows, function(rows) rows$t))
  diff_df <- if (length(which_region) == 0) {
    long_difference_rows(first, character(0), lambda_df$time[0], lambda_df$time[0], lambda_df$time[0], 1)
  } else {
    long_difference_rows(first, treated_regions[which_region], t, base_periods[which_region], treatment_times[which_region], 1)
  }

  # Control regions: the same cells as the treated regions
  cells <- diff_df[!duplicated(diff_df[c("t", "g1", "treated_time")]), c("t", "g1", "treated_time")]
  control_regions <- setdiff(unique(lambda_df$region), treated_regions)
  in_cells <- function(regions, cells, treat) {
    which_cell <- rep(seq_len(nrow(cells)), length(regions))
    long_difference_rows(first, rep(regions, each = nrow(cells)), cells$t[which_cell], cells$g1[which_cell],
                         cells$treated_time[which_cell], treat)
  }
  diff_df <- rbind(diff_df, in_cells(control_regions, cells, 0))

  # Treated regions in the cells of the other cohorts, for randomization inference (and, with
  # use_pre_controls, as not-yet-treated controls)
  ri_diff_df <- diff_df[0, ]
  if (!jackknife || use_pre_controls) {
    ri_diff_df <- do.call(rbind, c(list(ri_diff_df), lapply(seq_along(treated_regions), function(i) {
      in_cells(treated_regions[i], cells[cells$treated_time != treatment_times[i], ], -1)
    })))
  }

  # With use_pre_controls, a treated region is a control in the cells of other cohorts whose
  # period t comes before its own treatment time: move those rows to diff_df
  if (use_pre_controls) {
    ri_diff_df$treat[ri_diff_df$t < treatment_times[match(ri_diff_df$region, treated_regions)]] <- 0
    diff_df <- rbind(diff_df, ri_diff_df[ri_diff_df$treat == 0, ])
    ri_diff_df <- ri_diff_df[ri_diff_df$treat == -1, ]
    if (length(control_regions) == 0) {
      # Without never-treated regions, drop the cells that have no treated-control pair
      diff_df <- diff_df[cells_with_pairs(diff_df), ]
      ri_diff_df <- ri_diff_df[cell_code(ri_diff_df) %in% cell_code(diff_df), ]
    }
  }

  # Drop missing long differences, and then the cells left without a treated-control pair
  if (anyNA(diff_df$diff)) {
    diff_df <- diff_df[!is.na(diff_df$diff), ]
    diff_df <- diff_df[cells_with_pairs(diff_df), ]
    if (nrow(diff_df) == 0 && !jackknife) {
      stop("Could not find a single pair of non-missing valued treated & untreated differences for the same (g,t) group.\n",
           "Unable to compute any ATTs.", hint, call. = FALSE)
    }
    ri_diff_df <- ri_diff_df[cell_code(ri_diff_df) %in% cell_code(diff_df) & !is.na(ri_diff_df$diff), ]
  }

  # Periods since treatment
  add_time_since_treatment <- function(df) {
    df$time_since_treatment <- date_index(df$t, match_to_these_dates) - date_index(df$treated_time, match_to_these_dates)
    rownames(df) <- NULL
    df
  }
  diff_df <- add_time_since_treatment(diff_df)
  if (jackknife) {
    return(diff_df)
  }
  list(diff_df = diff_df, ri_diff_df = add_time_since_treatment(ri_diff_df))
}

check_prior_to_ri <- function(diff_df, ri_diff_df, has_base_period) {

  # Randomization inference gives every region every cohort's treatment time in turn, so it
  # needs each region's long difference in every cell. Returns FALSE, with a warning, if a
  # region lacks one, or if a treated region (which is then only used as a not-yet-treated
  # control) is not observed in the period before its own treatment.
  region <- c(diff_df$region, ri_diff_df$region)
  cell <- c(cell_code(diff_df), cell_code(ri_diff_df))
  available <- !is.na(c(diff_df$diff, ri_diff_df$diff))
  pairs <- unique(data.frame(region = region, cell = cell)[available, ])
  randomize <- has_base_period && nrow(pairs) == length(unique(region)) * length(unique(cell))
  if (!randomize) {
    warning("Randomization inference cannot be performed.\nDid not find all the non-missing values for differences ",
            "required to implement randomization inference procedure.", call. = FALSE)
  }
  randomize
}


###########################################################################################
# Section 3: ATT(r,t), sub-aggregates and the aggregate ATT                               #
#                                                                                         #
# ATT(r,t) is estimated for every treated region r and post-treatment period t (Karim &   #
# Webb 2026, eq. 48). Every sub-aggregate is a weighted mean of ATT(r,t)'s and the        #
# aggregate ATT a weighted mean of sub-aggregates (eq. 49; Callaway & Sant'Anna 2021),    #
# so no regression ever pools long differences from different cells.                      #
###########################################################################################

# For each aggregation: the suffix of its sub-aggregate columns (att_cohort, se_att_cohort, ...)
# and its key columns, as the names of the columns of the ATT(r,t) table named by the columns of
# the results. The key columns define the groups of ATT(r,t)'s that are averaged.
SUB_AGG_SPECS <- list(
  cohort   = list(suffix = "att_cohort", keys = c(treatment_time = "gvar")),
  simple   = list(suffix = "att_gt", keys = c(g1 = "g1", time = "t", gvar = "gvar")),
  region   = list(suffix = "att_r", keys = c(region = "region")),
  rgt      = list(suffix = "att_rgt", keys = c(region = "region", gvar = "gvar", t = "t")),
  time     = list(suffix = "att_t", keys = c(periods_post_treat = "periods_post_treat")),
  calendar = list(suffix = "att_calendar", keys = c(t = "t")),
  # Policy aggregations (Austin, Strumpf, Karim & Webb 2026): the same groups within each
  # policy. "policy" has one sub-aggregate per policy, the policy's ATT itself.
  policy          = list(suffix = "att_p", keys = c(policy = "policy")),
  policy_gt       = list(suffix = "att_gt", keys = c(policy = "policy", g1 = "g1", time = "t", gvar = "gvar")),
  policy_cohort   = list(suffix = "att_cohort", keys = c(policy = "policy", treatment_time = "gvar")),
  policy_calendar = list(suffix = "att_calendar", keys = c(policy = "policy", t = "t")),
  policy_time     = list(suffix = "att_t", keys = c(policy = "policy", periods_post_treat = "periods_post_treat"))
)

is_policy_agg <- function(agg) startsWith(agg, "policy")

# Columns that define the groups of an aggregation: in the ATT(r,t) table, and in the results
group_columns <- function(agg) unname(SUB_AGG_SPECS[[agg]]$keys)
result_columns <- function(agg) names(SUB_AGG_SPECS[[agg]]$keys)

# One string per row that identifies the values of the given columns (all rows are the same
# without any column)
group_keys <- function(table, columns) {
  if (length(columns) == 0) {
    return(rep("", nrow(table)))
  }
  do.call(paste, c(lapply(columns, function(column) {
    values <- table[[column]]
    if (is.character(values)) values else as.numeric(values)
  }), sep = "\r"))
}

# Inference columns reported for an estimate column, e.g. "att_p" -> "se_att_p", ...
inference_columns <- function(estimate) paste0(c("se_", "pval_", "jknifese_", "jknifepval_", "ri_pval_"), estimate)

# Policy options when none are given: one common policy, no pooling
default_policy_options <- function(treated_regions) {
  list(labels = structure(rep(DEFAULT_POLICY, length(treated_regions)), names = treated_regions),
       pooled = FALSE, weighting = "equal")
}

att_rt_cells <- function(att_rt) {

  # The (cohort, period) cells of the observed ATT(r,t)'s, with their base period and event time
  cells <- unique(att_rt[c("gvar", "t", "g1", "periods_post_treat")])
  cells[order(cells$gvar, cells$t), ]
}

# A value that is missing (NA) rather than undefined (NaN)
is_missing <- function(x) is.na(x) & !is.nan(x)

empty_columns <- function(nrows, names) {

  # A data frame of numeric columns filled with NA
  as.data.frame(matrix(NA_real_, nrows, length(names), dimnames = list(NULL, names)))
}

init_results <- function(agg, groups, pooled = FALSE) {

  # Results data frame with the public column names in their order: key columns, sub-aggregate
  # ATT, top-level ATT and its inference, sub-aggregate inference, weights. `groups` holds the
  # key columns, one row per sub-aggregate.
  # The top-level ATT is the aggregate ATT (agg_att) for the non-policy aggregations. For the
  # policy aggregations it is each policy's ATT (att_p, on the first row of the policy; for
  # agg = "policy" it is the sub-aggregate itself) and, with `pooled`, the pooled ATT across
  # policies (att_pool) with each policy's weight in it (policy_weights).
  suffix <- SUB_AGG_SPECS[[agg]]$suffix
  if (!is_policy_agg(agg)) {
    top_level <- c("agg_att", "se_agg_att", "pval_agg_att", "jknifese_agg_att", "jknifepval_agg_att", "ri_pval_agg_att")
  } else {
    top_level <- c(if (agg != "policy") c("att_p", inference_columns("att_p")),
                   if (pooled) c("att_pool", inference_columns("att_pool")))
  }
  names(groups) <- result_columns(agg)
  cbind(groups, empty_columns(nrow(groups), c(suffix, top_level, "nperm", inference_columns(suffix), "weights",
                                              if (pooled) "policy_weights")))
}

control_weights <- function(n, weighting) {

  # Weights of the long differences in an ATT(r,t) regression: their observation counts n
  # under weighting = "diff" or "both", otherwise unweighted (NULL). The treated region's own
  # weight cancels, so these only weight the controls against each other.
  if (weighting %in% c("diff", "both")) n / sum(n) else NULL
}

slope_change_term <- function(fit, index_t, index_g1, target) {

  # Covariate term of integrated long differences (Karim & Webb 2026, eqs. 46-47):
  # (gamma_{source,t} - gamma_{source,g1})' xbar_{target,t}, the change in the source region's
  # slopes evaluated at the target (treated) region's period-t covariate means. Because f(X) is
  # linear, integrating over the target's covariate distribution reduces to its mean.
  # `index_t` and `index_g1` are the cells of the source regions, `target` the target's cell in t.
  as.vector((fit$slopes[index_t, , drop = FALSE] - fit$slopes[index_g1, , drop = FALSE]) %*% fit$xbar[target, ])
}

all_matches <- function(x, table) {

  # Every pair (i, j) with x[i] == table[j], as a list of two vectors
  positions <- split(seq_along(table), match(table, unique(table)))
  found <- match(x, unique(table))
  i <- which(!is.na(found))
  matches <- positions[found[i]]
  list(i = rep(i, lengths(matches)), j = unlist(matches, use.names = FALSE))
}

dropped_covariate_effects <- function(fit, diff_df) {

  # ccc = "int": the ATT(r,t)'s that depend on which covariates a cell's regression drops.
  # A cell k that drops covariates (they do not vary there, or are collinear with covariates
  # listed before them) has slopes that its data do not determine: any multiple of a vector
  # n in the null space of its centered covariates can be added to them without changing its
  # fit. Its fitted value at covariate values x, ybar_k + gamma_k' (x - xbar_k), is the same
  # for all of those slopes if and only if n' (x - xbar_k) = 0 for every such n.
  # In ATT(r,t) the cells (r,g1), (c,t) and (c,g1) of the treated region r and of each of its
  # controls c are evaluated at x = xbar_{r,t} (Karim & Webb 2026, eqs. 46-47). The treated
  # cell (r,t) is evaluated at its own means and is never affected.
  # The condition is tested with a relative tolerance: |n' (xbar_{r,t} - xbar_k)| must not
  # exceed IDENTIFICATION_RTOL times sum_i |n_i| scale_i, where scale_i is the root mean
  # square of covariate i over the data.
  # Returns one row per ATT(r,t), cell and responsible covariate that fails it: the cell (r,t),
  # the cell k, the position of the covariate, and whether it was dropped for being collinear
  # with covariates entered before it (TRUE) or for not varying in the cell (FALSE).
  null_space <- fit$null_space
  if (length(null_space$block) == 0) {
    return(data.frame(att = integer(0), cell = integer(0), covariate = integer(0), collinear = logical(0)))
  }

  # Every (ATT(r,t), cell) pair, with the ATT(r,t) given by its treated cell (r,t)
  treated <- diff_df[diff_df$treat == 1, ]
  controls <- diff_df[diff_df$treat == 0, ]
  compared <- all_matches(cell_code(treated), cell_code(controls))
  pairs <- unique(data.frame(att = treated$index_t[c(seq_len(nrow(treated)), compared$i, compared$i)],
                             cell = c(treated$index_g1, controls$index_t[compared$j], controls$index_g1[compared$j])))

  # Every basis vector of the null space of those cells
  tested <- all_matches(pairs$cell, null_space$block)
  att <- pairs$att[tested$i]
  vectors <- null_space$vectors[tested$j, , drop = FALSE]
  distance <- rowSums(vectors * (fit$xbar[att, , drop = FALSE] - fit$xbar[pairs$cell[tested$i], , drop = FALSE]))
  tolerance <- IDENTIFICATION_RTOL * as.vector(abs(vectors) %*% fit$covariate_scale)
  fails <- abs(distance) > tolerance
  data.frame(att = att, cell = pairs$cell[tested$i], covariate = null_space$column[tested$j],
             collinear = null_space$collinear[tested$j])[fails, ]
}

dropped_covariates_text <- function(fit, effects) {

  # The parts of the ccc = "int" warnings that name the covariates and why they were dropped.
  # The reasons given are only those that occur: not varying within a cell, or being collinear
  # with covariates entered before them.
  any_constant <- any(!effects$collinear)
  any_collinear <- any(effects$collinear)
  reason <- if (any_constant && any_collinear) {
    "do not vary within those cells or are collinear with other covariates there"
  } else if (any_constant) {
    "do not vary within those cells"
  } else {
    "are collinear with other covariates within those cells"
  }
  order <- if (any_collinear) {
    paste0(" Which of the collinear covariates is dropped depends on the order in which they are ",
           "entered in 'covariates'.")
  } else {
    ""
  }
  list(covariates = paste(fit$covariates[sort(unique(effects$covariate))], collapse = ", "), reason = reason, order = order)
}

affected_att_list <- function(effects, diff_df, date_label) {

  # The ATT(r,t)'s found by dropped_covariate_effects as text, by treated region with the
  # periods in parentheses, such as "34 (2000); 57 (1998 to 2000, 2002)". A range has every
  # period from its first to its last that has an ATT for that region.
  treated <- diff_df[diff_df$treat == 1, ]
  treated <- treated[!duplicated(treated$index_t), ]
  treated <- treated[order(treated$region, treated$t, method = "radix"), ]
  affected <- treated$index_t %in% effects$att
  labels <- date_label(treated$t)
  by_region <- vapply(unique(treated$region[affected]), function(region) {
    rows <- which(treated$region == region)
    runs <- rle(affected[rows])
    last <- rows[cumsum(runs$lengths)][runs$values]
    first <- last - runs$lengths[runs$values] + 1
    paste0(region, " (", paste(ifelse(first == last, labels[first], paste(labels[first], "to", labels[last])), collapse = ", "), ")")
  }, "")
  paste(by_region, collapse = "; ")
}

warn_dropped_covariates_int <- function(fit, diff_df, date_label = format) {

  # One warning with the ATT(r,t)'s found by dropped_covariate_effects and the
  # covariates responsible. Nothing is said about covariates that are dropped without affecting
  # any ATT(r,t).
  effects <- dropped_covariate_effects(fit, diff_df)
  if (nrow(effects) == 0) {
    return(invisible(NULL))
  }
  n_att <- length(unique(effects$att))
  text <- dropped_covariates_text(fit, effects)
  warning("Under ccc = \"int\", ", n_att, " ATT(r,t) estimate", if (n_att == 1) " rests" else "s rest",
          " on the assumption that some covariates have no effect in certain region-period cells: ", text$covariates,
          ". These covariates ", text$reason, ", so their effects there cannot be estimated, yet the cells are ",
          "evaluated at the treated region's covariate means, where the covariates take other values.", text$order,
          " ATT(r,t)'s affected, by region and period: ", affected_att_list(effects, diff_df, date_label), ".", call. = FALSE)
}

additive_att_shifts <- function(shift, diff_df, weighting) {

  # The change in every ATT(r,t) when each cell's lambda changes by shift[cell] (ccc = "add",
  # where ATT(r,t) only depends on the lambdas): the change in the treated region's long
  # difference minus the weighted mean of the changes in its controls' long differences,
  # with the weights that build_att_rt uses. Returns one value per treated long difference,
  # NA if it has no control.
  change <- shift[diff_df$index_t] - shift[diff_df$index_g1]
  code <- cell_code(diff_df)
  treated <- diff_df$treat == 1
  control <- diff_df$treat == 0
  v <- if (weighting %in% c("diff", "both")) diff_df$n else rep(1, nrow(diff_df))
  sums <- rowsum(cbind(v * change, v)[control, , drop = FALSE], match(code[control], unique(code[control])), reorder = TRUE)
  change[treated] - (sums[, 1] / sums[, 2])[match(code[treated], unique(code[control]))]
}

additive_warning_text <- function(fit) {

  # The parts of the ccc = "add" warning that do not depend on what is affected: how it
  # opens, the list of the covariates behind a set of directions, and the likely causes
  opening <- paste0("Under ccc = \"add\" the covariate slopes are less well determined than usual: the first-stage regression ",
                    "has rank ", fit$additive_rank[1], " where ", fit$additive_rank[2], " is expected. The covariate-adjusted ",
                    "means (the lambdas) are therefore not uniquely determined: they depend on which of the equally good ",
                    "least-squares solutions is used. ")
  involved <- function(shifts) paste(unique(unlist(lapply(shifts, function(shift) shift$covariates))), collapse = ", ")
  causes <- paste0(" Likely causes: a covariate that does not vary within any region-period cell of some region or of some ",
                   "period, or covariates that are collinear within cells.")
  list(opening = opening, involved = involved, causes = causes)
}

warn_additive_identification <- function(fit, diff_df = NULL, weighting = "both") {

  # ccc = "add": one warning if the first-stage regression leaves the ATT(r,t)'s undetermined.
  # For every direction in which the lambdas can move (see additive_lambda_shifts), the
  # ATT(r,t)'s are recomputed with the lambdas moved along it. Under "add" the ATT(r,t)'s are
  # linear in the lambdas, so the change is the ATT(r,t) of the shifts themselves, and since
  # every least-squares solution is the package's solution plus a combination of these
  # directions, the ATTs are unique if and only if no direction changes them. An ATT(r,t)
  # counts as changed when it moves by more than IDENTIFICATION_RTOL times the largest shift
  # of a lambda. If none changes, nothing is said: the lambdas are not unique, but every
  # solution gives the same ATTs (for example a covariate that is constant within the cells
  # of a region and over time shifts every lambda of that region by the same amount, which
  # cancels in its long differences).
  # Without `diff_df` (didint_plot, which shows the lambdas themselves) the warning only says
  # that the lambdas are not uniquely determined.
  if (length(fit$lambda_shifts) == 0) {
    return(invisible(NULL))
  }
  text <- additive_warning_text(fit)
  if (is.null(diff_df)) {
    warning(text$opening, "Covariates involved: ", text$involved(fit$lambda_shifts), ".", text$causes, call. = FALSE)
    return(invisible(NULL))
  }

  moved <- lapply(fit$lambda_shifts, function(direction) {
    changes <- additive_att_shifts(direction$shift, diff_df, weighting)
    !is.na(changes) & abs(changes) > IDENTIFICATION_RTOL * max(abs(direction$shift))
  })
  affecting <- fit$lambda_shifts[vapply(moved, any, TRUE)]
  n_changed <- sum(Reduce(`|`, moved))
  if (n_changed == 0) {
    return(invisible(NULL))
  }
  warning(text$opening, "The ATT estimates are affected: ", n_changed, " ATT(r,t) estimate",
          if (n_changed == 1) " depends" else "s depend", " on the solution used. Covariates involved: ",
          text$involved(affecting), ".", text$causes, call. = FALSE)
}

empty_att_rt <- function() {

  # The ATT(r,t) table without any rows
  date <- as.Date(character(0))
  data.frame(region = character(0), gvar = date, t = date, g1 = date, periods_post_treat = integer(0),
             att = numeric(0), se = numeric(0), pval = numeric(0), n_t = numeric(0), n = numeric(0),
             n_controls = integer(0), stringsAsFactors = FALSE)
}

build_att_rt <- function(diff_df, weighting, hc, vcov_lambda, integration = NULL, policies = NULL) {

  # The ATT(r,t) table: one row per treated region r and post-treatment period t, with
  #   ATT(r,t) = long difference of r - weighted mean of the long differences of its controls
  # (Karim & Webb 2026, eq. 48). It is computed as the treat coefficient of the weighted
  # regression of the long differences on [1, treat], using r's long difference and those of
  # the controls in the same (t, g1) cell, which also gives its HC standard error.
  # With `integration`, every long difference in the regression gains its covariate term
  # evaluated at r's covariate means (eqs. 46-47), so a control's long difference depends
  # on the treated region it is compared with.
  # The single treated row has leverage 1, so HC2-HC4 standard errors are NaN. With exactly
  # two rows (one control) the regression SE is degenerate and the edge-case SE is used
  # instead. An (r,t) without a control or whose regression cannot be estimated is dropped.
  # `policies` gives each treated region's policy (one common policy if not given); the
  # controls do not depend on it.
  treated <- diff_df[diff_df$treat == 1, ]
  treated <- treated[order(treated$region, treated$treated_time, treated$t, method = "radix"), ]
  nrows <- nrow(treated)
  att_rt <- data.frame(region = treated$region, gvar = treated$treated_time, t = treated$t, g1 = treated$g1,
                       periods_post_treat = treated$time_since_treatment,
                       policy = if (is.null(policies)) rep(DEFAULT_POLICY, nrows) else unname(policies[treated$region]),
                       att = rep(NA_real_, nrows), se = rep(NA_real_, nrows), pval = rep(NA_real_, nrows),
                       n_t = treated$n_t, n = treated$n, n_controls = integer(nrows), stringsAsFactors = FALSE)

  # The control long differences of each (t, g1) cell
  is_control <- diff_df$treat == 0
  control_rows <- split(which(is_control), cell_code(diff_df)[is_control])
  control_rows <- control_rows[match(cell_code(treated), as.numeric(names(control_rows)))]

  for (i in seq_len(nrows)) {
    controls <- control_rows[[i]]
    att_rt$n_controls[i] <- length(controls)
    if (length(controls) == 0) next
    Y <- c(treated$diff[i], diff_df$diff[controls])
    X <- cbind(1, c(1, rep(0, length(controls))))
    index_t <- c(treated$index_t[i], diff_df$index_t[controls])
    index_g1 <- c(treated$index_g1[i], diff_df$index_g1[controls])
    if (!is.null(integration)) {
      Y <- Y + slope_change_term(integration, index_t, index_g1, treated$index_t[i])
    }
    estimate <- final_regression_results(X, Y, W = control_weights(c(treated$n[i], diff_df$n[controls]), weighting), hc = hc)
    att_rt$att[i] <- estimate$beta_hat
    att_rt$se[i] <- if (length(Y) != 2) {
      estimate$beta_hat_se
    } else if (is.null(integration)) {
      edge_case_se(index_g1, index_t, vcov_lambda)
    } else {
      edge_case_se_integrated(integration, index_g1, index_t)
    }
    att_rt$pval[i] <- estimate$pval_att
  }
  att_rt <- att_rt[att_rt$n_controls > 0 & !is_missing(att_rt$att), ]
  if (nrow(att_rt) == 0) {
    stop("Could not estimate a single ATT(r,t): no treated region has a long difference with a valid control in the same period.",
         call. = FALSE)
  }
  rownames(att_rt) <- NULL
  att_rt
}

treated_unit_weights <- function(att_rt, weighting) {

  # Weight u_{r,t} of each ATT(r,t) within its sub-aggregate: n_{r,t}, the treated region's
  # observations in period t, under weighting = "att" or "both", and 1 otherwise. With these
  # weights a sub-aggregate is the effect on the average treated observation of its group
  # (the weights pi_{r|g,t} of Austin, Strumpf, Karim & Webb 2026, Section 3.1).
  # The three averages and what `weighting` weights in each:
  #   weighting   control c in an ATT(r,t)   ATT(r,t) in a sub-aggregate   sub-aggregate j in the aggregate
  #   "both"      n_{c,t} + n_{c,g1}         n_{r,t}                       N_j = sum of its n_{r,t}
  #   "att"       1                          n_{r,t}                       N_j
  #   "diff"      n_{c,t} + n_{c,g1}         1                             1
  #   "none"      1                          1                             1
  if (weighting %in% c("att", "both")) att_rt$n_t else rep(1, length(att_rt$n_t))
}

sub_aggregate_results <- function(att_rt, agg, weighting, hc, pooled = FALSE) {

  # Each sub-aggregate is the u-weighted mean of the ATT(r,t)'s in its group (for the policy
  # aggregations, the same groups within each policy).
  # Its HC SE comes from the weighted regression of those ATT(r,t)'s on a constant. This treats
  # them as independent, which can understate the SE when they share controls; the jackknife
  # and the randomization inference do not have that problem.
  # A group with a single ATT(r,t) reports that ATT(r,t)'s own SE and p-value. The weight of a
  # group in the aggregate ATT (the second weighting level) is the sum of its n_t under
  # weighting = "att"/"both".
  suffix <- SUB_AGG_SPECS[[agg]]$suffix
  group_cols <- group_columns(agg)
  u <- treated_unit_weights(att_rt, weighting)

  # Groups in output order: by key, except regions, which use custom_sort_order
  groups <- unique(att_rt[group_cols])
  if (agg == "region") {
    groups <- groups[custom_sort_order(groups$region), , drop = FALSE]
  } else {
    groups <- groups[do.call(order, c(unname(lapply(groups, function(x) if (is.character(x)) x else as.numeric(x))),
                                      method = "radix")), , drop = FALSE]
  }
  rownames(groups) <- NULL
  group_of <- match(group_keys(att_rt, group_cols), group_keys(groups, group_cols))

  estimates <- lapply(seq_len(nrow(groups)), function(i) {
    in_group <- which(group_of == i)
    if (length(in_group) == 1) {
      return(c(att_rt$att[in_group], att_rt$se[in_group], att_rt$pval[in_group]))
    }
    unlist(final_regression_results(matrix(1, length(in_group), 1), att_rt$att[in_group], W = u[in_group], hc = hc))
  })
  estimates <- do.call(rbind, estimates)

  results <- init_results(agg, groups, pooled = pooled)
  results[[suffix]] <- estimates[, 1]
  results[[paste0("se_", suffix)]] <- estimates[, 2]
  results[[paste0("pval_", suffix)]] <- estimates[, 3]
  if (weighting %in% c("att", "both")) {
    results$weights <- block_sums(att_rt$n_t, group_of)
  }
  results
}

custom_sort_order <- function(regions) {

  # Order of region names: names that are not integers first, alphabetically, then integer names
  # in numeric order
  is_integer <- grepl("^[+-]?[0-9]+$", regions)
  number <- rep(0, length(regions))
  number[is_integer] <- as.numeric(regions[is_integer])
  order(is_integer, ifelse(is_integer, "", tolower(regions)), number, method = "radix")
}

mean_of_estimates <- function(table, rows, columns, W, hc) {

  # The weighted mean of the estimates in the given rows of `table`, computed as the weighted
  # regression of the estimates on a constant, which also gives its HC SE. The mean of a single
  # estimate reports that estimate's own SE and p-value. `columns` names the columns of the
  # estimate, its SE and its p-value.
  if (length(rows) == 1) {
    return(unlist(table[rows, columns], use.names = FALSE))
  }
  unlist(final_regression_results(matrix(1, length(rows), 1), table[[columns[1]]][rows], W = W, hc = hc), use.names = FALSE)
}

# Names of the columns of an estimate, its HC standard error and its p-value
hc_columns <- function(estimate) paste0(c("", "se_", "pval_"), estimate)

aggregate_att <- function(results, agg, weighting, hc) {

  # Aggregate ATT: the weighted mean of the sub-aggregate ATTs. Their weights are their sums of
  # n_t, scaled to sum to one, under weighting = "att"/"both", and equal otherwise.
  weighted <- weighting %in% c("att", "both")
  if (weighted) {
    results$weights <- results$weights / sum(results$weights)
  }
  results[1, hc_columns("agg_att")] <- mean_of_estimates(results, seq_len(nrow(results)), hc_columns(SUB_AGG_SPECS[[agg]]$suffix),
                                                         if (weighted) results$weights, hc)
  results
}

policy_pool_weights <- function(table, policies, policy_weighting) {

  # Weight omega_p of each policy in the pooled ATT, from a table of ATT(r,t)'s: "equal" 1,
  # "treated_obs" the policy's treated observations (sum of n_t), "treated_cells" its number
  # of ATT(r,t)'s, "treated_regions" its number of treated regions. Normalized to sum to 1.
  weights <- vapply(policies, function(p) {
    rows <- table$policy == p
    switch(policy_weighting,
           equal = 1,
           treated_obs = sum(table$n_t[rows]),
           treated_cells = sum(rows) + 0,
           treated_regions = length(unique(table$region[rows])) + 0)
  }, 0, USE.NAMES = FALSE)
  weights / sum(weights)
}

policy_att_results <- function(results, att_rt, agg, weighting, hc, policy) {

  # Top-level estimates of the policy aggregations (Austin, Strumpf, Karim & Webb 2026). Each
  # policy's ATT_p is the weighted mean of that policy's sub-aggregates, with its HC SE from
  # the weighted regression of those sub-aggregates on a constant, as aggregate_att does across
  # all sub-aggregates (a single sub-aggregate reports its own SE). It is written on the first
  # row of the policy. For agg = "policy" the sub-aggregate is ATT_p itself.
  policies <- unique(results$policy)
  first_rows <- match(policies, results$policy)

  # Weights of the sub-aggregates, normalized within each policy. agg = "policy" has no
  # sub-aggregates below the policy's ATT, so it has none.
  weighted <- weighting %in% c("att", "both") && agg != "policy"
  if (weighted) {
    results$weights <- results$weights / stats::ave(results$weights, results$policy, FUN = sum)
  } else {
    results$weights <- NA_real_
  }
  if (agg != "policy") {
    for (p in seq_along(policies)) {
      rows <- which(results$policy == policies[p])
      results[rows[1], hc_columns("att_p")] <- mean_of_estimates(results, rows, hc_columns(SUB_AGG_SPECS[[agg]]$suffix),
                                                                 if (weighted) results$weights[rows], hc)
    }
  }

  # Pooled ATT across policies: ATT_pool = sum_p omega_p ATT_p, with its HC SE from the
  # weighted regression of the ATT_p's on a constant (number of policies - 1 degrees of
  # freedom). With a single policy it is that policy's ATT.
  if (policy$pooled) {
    omega <- policy_pool_weights(att_rt, policies, policy$weighting)
    results$policy_weights[first_rows] <- omega
    results[1, hc_columns("att_pool")] <- mean_of_estimates(results, first_rows, hc_columns("att_p"), omega, hc)
  }
  results
}


###########################################################################################
# Section 4: Regressions and edge-case standard errors                                    #
###########################################################################################

# Two-sided p-value of a t statistic
t_pvalue <- function(statistic, df) 2 * stats::pt(-abs(statistic), df)

final_regression_results <- function(X, Y, W = NULL, hc = "hc1") {

  # Least squares of Y on X, weighted by W if weights are given, for the small second-stage
  # regressions (an ATT(r,t) from long differences, a sub-aggregate from ATT(r,t)'s, the
  # aggregate from sub-aggregates). Rows with a missing value are dropped. Returns the last
  # coefficient ("beta_hat"), its HC standard error ("beta_hat_se") and its two-sided p-value
  # from a t distribution with n - k degrees of freedom ("pval_att"). The standard error and
  # p-value are missing when there are no residual degrees of freedom.
  failed <- list(beta_hat = NA_real_, beta_hat_se = NA_real_, pval_att = NA_real_)

  # Drop rows with missing values
  valid <- !is_missing(Y) & rowSums(is_missing(X)) == 0
  if (!is.null(W)) {
    valid <- valid & !is_missing(W)
    W <- W[valid]
  }
  if (!all(valid)) {
    X <- X[valid, , drop = FALSE]
    Y <- Y[valid]
  }

  n <- length(Y)
  k <- ncol(X)
  if (n < k) {
    warning("Insufficient observations after dropping missing values (n = ", n, ", k = ", k, ")", call. = FALSE)
    return(failed)
  }

  # Weighted least squares is ordinary least squares on rows scaled by the square root of
  # their (normalized) weights
  if (!is.null(W)) {
    sw <- sqrt(W / sum(W))
    X <- X * sw
    Y <- Y * sw
  }
  beta_hat <- safe_solve(X, Y)
  if (anyNA(beta_hat)) {
    return(failed)
  }
  if (n == k) {
    return(list(beta_hat = beta_hat[k], beta_hat_se = NA_real_, pval_att = NA_real_))
  }
  resid <- Y - as.vector(X %*% beta_hat)
  beta_hat_se <- sqrt(compute_hc_covariance(X, resid, hc)[k, k])
  list(beta_hat = beta_hat[k], beta_hat_se = beta_hat_se, pval_att = t_pvalue(beta_hat[k] / beta_hat_se, n - k))
}

# Edge case: an ATT(r,t) with exactly one control c. Its regression has two rows and two
# parameters, fits both rows exactly, and has no residuals to build a standard error from.
# With edgecase = TRUE the variance is instead recovered from the first stage:
#   ATT(r,t) = (lambda_{r,t} - lambda_{r,g1}) - (lambda_{c,t} - lambda_{c,g1}),
# a combination of four first-stage estimates whose covariances the first stage can provide.
# Both functions below assume that observations in different region-period cells are
# independent, as in repeated cross-sections. With panel data the same individuals appear in a
# region's g1 and t cells, their estimates are correlated, and that covariance is omitted.

edge_case_se <- function(index_g1, index_t, vcov_lambda) {

  # Edge-case SE without integrated covariate terms (every ccc without covariates; "hom",
  # "region" and "time" with covariates). With a = (-1, 1, 1, -1) on (lambda_{r,g1},
  # lambda_{r,t}, lambda_{c,g1}, lambda_{c,t}),
  #   Var(ATT) = a' V a
  #            = the four variances - 2 Cov(lambda_{r,g1}, lambda_{r,t}) - 2 Cov(lambda_{c,g1}, lambda_{c,t})
  #              - 2 Cov(diff_r, diff_c),
  # where V is the covariance matrix of the lambdas (vcov_lambda) and diff_r, diff_c are the
  # two long differences. Which covariances are nonzero depends on the ccc (under "int" all
  # of them are zero, as every cell is estimated separately), so one formula serves them all.
  # `index_g1` and `index_t` are the positions of the lambdas in periods g1 and t, for the
  # treated region and then for the control.
  # Without the covariance matrix (edgecase = FALSE) the SE is missing.
  if (is.null(vcov_lambda)) {
    return(NA_real_)
  }
  index <- c(index_g1[1], index_t[1], index_g1[2], index_t[2])
  V <- vcov_lambda[index, index]

  # If any of the variance terms for lambda are 0, NaN, or Inf then the var(ATT) is not computable
  if (has_zero_or_undefined_variance(diag(V))) {
    return(NA_real_)
  }
  a <- c(-1, 1, 1, -1)
  sqrt(sum(a * (V %*% a)))
}

# A variance below this share of the largest of the four counts as zero
ZERO_VARIANCE_RTOL <- 1e-20

has_zero_or_undefined_variance <- function(variances) {

  # Is one of the four variances NaN, infinite or zero? Rounding can leave a tiny number in
  # place of a zero, so a variance counts as zero next to a much larger one.
  !all(is.finite(variances)) || min(variances) <= ZERO_VARIANCE_RTOL * max(variances)
}

edge_case_se_integrated <- function(fit, index_g1, index_t) {

  # Edge-case SE of an integrated ATT(r,t) with a single control under ccc = "int" with
  # covariates, where the covariate terms of the long differences (Karim & Webb 2026,
  # eqs. 46-47) do not cancel. With xbar = xbar_{r,t}, the covariate means of the treated
  # cell, ATT(r,t) combines the fitted values of four cells' regressions at xbar:
  #   ATT(r,t) = (lambda_{r,t} + gamma_{r,t}' xbar) - (lambda_{r,g1} + gamma_{r,g1}' xbar)
  #            - (lambda_{c,t} + gamma_{c,t}' xbar) + (lambda_{c,g1} + gamma_{c,g1}' xbar).
  # The variance is taken conditional on the observed covariates, so xbar is fixed. The four
  # regressions use separate observations and are independent, so the variances of the four
  # fitted values add up:
  #   Var(ATT(r,t) | X) = sum over the 4 cells k of
  #                       Var(lambda_k) + 2 xbar' Cov(gamma_k, lambda_k) + xbar' Var(gamma_k) xbar
  #                     = sum over k of a' V_k a,   a = (1, xbar),
  # with V_k the HC covariance of cell k's (lambda, gamma). The sampling variability of
  # xbar_{r,t} itself is not included. Without covariates this is the sum of the four
  # Var(lambda_k), which is what edge_case_se computes.
  # Like every edge-case SE it assumes that the cells are independent, which holds for
  # repeated cross-sections but not for panel data.
  # `index_g1` and `index_t` are the cells in periods g1 and t, for the treated region and then
  # for the control.
  covariances <- fit$cell_vcov[as.character(c(index_t, index_g1))]
  if (any(vapply(covariances, is.null, TRUE))) {
    return(NA_real_)
  }
  a <- c(1, fit$xbar[index_t[1], ])
  variances <- vapply(covariances, function(V) sum(a * (V %*% a)), 0)

  # As in edge_case_se, the variance is not computable if that of any cell is 0, NaN or Inf
  if (has_zero_or_undefined_variance(variances)) NA_real_ else sqrt(sum(variances))
}


###########################################################################################
# Section 5: Jackknife                                                                    #
###########################################################################################

jackknife_procedure <- function(results, att_rt, diff_df, agg, weighting, use_pre_controls, truejack, data_copy, ccc,
                                covariates_to_include, treated_regions, treatment_times, match_to_these_dates,
                                integration = NULL, policy = default_policy_options(treated_regions)) {

  # Delete-one-region (cluster) jackknife: the CV3J variance estimator, centered at the mean
  # of the delete-one estimates (MacKinnon, Nielsen & Webb 2023; Karim & Webb 2026, eq. 87).
  # Each region is deleted as a treated
  # region and as a control, and the same weighted means are recomputed, at every level of the
  # output: the sub-aggregates, the aggregate ATT or each policy's ATT, and the pooled ATT.
  # Deleting a region leaves the other regions' lambdas and slopes unchanged under ccc = "int"
  # and "region", or is taken to under truejack = FALSE, so the batched engine evaluates all
  # deletions in one pass. With truejack = TRUE (ccc not "int" or "region") the first stage is
  # re-estimated without the region, since its lambdas then depend on the other regions.

  # A jackknife needs at least 2 treated and 2 control regions; otherwise every jackknife
  # SE and p-value stays missing
  n_treated <- length(unique(diff_df$region[diff_df$treat == 1]))
  n_control <- length(unique(diff_df$region[diff_df$treat == 0]))
  if (n_control < 2 || n_treated < 2) {
    warning("Need at least 2 treated regions and 2 control regions to do jackknife procedure.", call. = FALSE)
    return(results)
  }

  # PART ONE: THE DELETE-ONE ESTIMATES, ONE ROW PER DELETED REGION
  # top_jacks holds the aggregate ATT, or for the policy aggregations the pooled ATT;
  # policy_jacks holds each policy's ATT_p; sub_jacks the sub-aggregates
  cells <- att_rt_cells(att_rt)
  all_regions <- unique(diff_df$region)
  n_regions <- length(all_regions)
  coding <- policy_coding(results, agg, policy$labels)
  if (!truejack) {
    # Fast jackknife: every row of the assignment matrix is the observed assignment, and
    # row h switches region h off as a treated region and as a control. The weights
    # renormalize automatically.
    engine <- build_engine(diff_df, cells, all_regions, weighting, integration = integration)
    observed <- assignment_row(all_regions, treated_regions, treatment_times, policy$labels, coding$code)
    est <- engine_estimates(engine, results, agg, weighting, use_pre_controls,
                            matrix(observed$L, n_regions, n_regions, byrow = TRUE),
                            matrix(observed$P, n_regions, n_regions, byrow = TRUE),
                            active = diag(n_regions) == 0, policy_names = coding$names, policy_weighting = policy$weighting)
    sub_jacks <- est$sub
    policy_jacks <- est$att_p
    top_jacks <- est$top
  } else {
    # True jackknife: re-estimate the first stage without region h, rebuild the long
    # differences, and evaluate the observed assignment of the remaining regions. The
    # re-estimation decides anew which collinear covariates to drop, as removing a region
    # can create or remove collinearity; it does not repeat the full sample's warnings.
    sub_jacks <- matrix(NaN, n_regions, nrow(results))
    policy_jacks <- matrix(NaN, n_regions, length(coding$names))
    top_jacks <- rep(NaN, n_regions)
    for (h in seq_len(n_regions)) {
      without <- all_regions[h]
      first_h <- first_stage(take_rows(data_copy, data_copy$region_71X9yTx != without), ccc, covariates_to_include, "hc0",
                             FALSE, warn = FALSE)
      diff_h <- construct_diff_df(first_h, treated_regions, treatment_times, match_to_these_dates, use_pre_controls,
                                  jackknife = TRUE, without = without)
      remaining <- all_regions[-h]
      engine_h <- build_engine(diff_h, cells, remaining, weighting, integration = if (!is.null(integration)) first_h$fit)
      observed <- assignment_row(remaining, treated_regions, treatment_times, policy$labels, coding$code)
      est <- engine_estimates(engine_h, results, agg, weighting, use_pre_controls, matrix(observed$L, 1), matrix(observed$P, 1),
                              policy_names = coding$names, policy_weighting = policy$weighting)
      sub_jacks[h, ] <- est$sub
      policy_jacks[h, ] <- est$att_p
      top_jacks[h] <- est$top
    }
  }

  # PART TWO: JACKKNIFE STANDARD ERRORS AND P-VALUES
  # Whether a set of ATT(r,t)'s involves at least 2 treated regions and their cells at least 2
  # control regions
  control <- diff_df$treat == 0
  control_code <- cell_code(diff_df)[control]
  control_region <- diff_df$region[control]
  att_rt_code <- cell_code(att_rt)
  enough_regions <- function(in_group) {
    length(unique(att_rt$region[in_group])) >= 2 &&
      length(unique(control_region[control_code %in% att_rt_code[in_group]])) >= 2
  }
  # The jackknife SE and p-value from the delete-one estimates that are defined
  jackknife_columns <- function(estimate) paste0(c("jknifese_", "jknifepval_"), estimate)

  # Sub-aggregates. A sub-aggregate gets no jackknife SE unless its ATT(r,t)'s involve at
  # least 2 treated regions and their cells at least 2 control regions, and every deletion
  # leaves it defined. The single-region sub-aggregates of "region" and "rgt" never do.
  suffix <- SUB_AGG_SPECS[[agg]]$suffix
  att_rt_keys <- group_keys(att_rt, group_columns(agg))
  results_keys <- group_keys(results, result_columns(agg))
  for (i in which(colSums(!is.finite(sub_jacks)) == 0)) {
    if (enough_regions(att_rt_keys == results_keys[i])) {
      results[i, jackknife_columns(suffix)] <- jackknife_se_pval(sub_jacks[, i], results[[suffix]][i])
    }
  }

  # Aggregate ATT, over the deletions that leave it defined. A deletion that removes every
  # treated region of a sub-aggregate leaves that sub-aggregate undefined (so it has no
  # jackknife SE, above), and the aggregate for that deletion is the mean over the remaining
  # sub-aggregates.
  if (!is_policy_agg(agg)) {
    results[1, jackknife_columns("agg_att")] <- jackknife_se_pval(top_jacks[is.finite(top_jacks)], results$agg_att[1])
    return(results)
  }

  # Each policy's ATT_p, if the policy has at least 2 treated regions, its cells at least 2
  # control regions, and every deletion leaves it defined (for agg = "policy" it is the
  # sub-aggregate handled above)
  if (agg != "policy") {
    for (j in seq_along(coding$names)) {
      if (enough_regions(att_rt$policy == coding$names[j]) && all(is.finite(policy_jacks[, j]))) {
        row <- match(coding$names[j], results$policy)
        results[row, jackknife_columns("att_p")] <- jackknife_se_pval(policy_jacks[, j], results$att_p[row])
      }
    }
  }

  # Pooled ATT across policies. A deletion that removes a policy's only treated region leaves
  # the pool defined over the other policies.
  if (policy$pooled) {
    results[1, jackknife_columns("att_pool")] <- jackknife_se_pval(top_jacks[is.finite(top_jacks)], results$att_pool[1])
  }
  results
}

jackknife_se_pval <- function(estimates, full_sample) {

  # Jackknife SE sqrt((n-1)/n * sum_h (theta_h - theta_bar)^2) over the n delete-one estimates
  # theta_h, centered at their mean theta_bar (the CV3J estimator of MacKinnon, Nielsen & Webb
  # 2023; Karim & Webb 2026, eq. 87), and the two-sided p-value of the full-sample estimate
  # from a t(n-1) distribution
  n <- length(estimates)
  if (n < 2) {
    return(c(NA_real_, NA_real_))
  }
  se <- sqrt(sum((estimates - mean(estimates))^2) * ((n - 1) / n))
  c(se, t_pvalue(full_sample / se, n - 1))
}


###########################################################################################
# Section 6: Randomization inference                                                      #
###########################################################################################

# Number of permutations that randomization inference evaluates at a time
RI_BATCH_SIZE <- 500

# Alternative assignments to use instead of random ones, for tests: `assignments`, a function of
# the regions that returns the matrices L and P of ri_assignment_draws, and `stand_ins`, a
# function of the regions that returns the stand-ins of draw_stand_ins for every draw
recorded_draws <- new.env(parent = emptyenv())

ri_draws <- function(regions, L_observed, P_observed, nperm) {
  if (!is.null(recorded_draws$assignments)) {
    return(recorded_draws$assignments(regions))
  }
  ri_assignment_draws(L_observed, P_observed, nperm)
}

with_seed <- function(seed, expr) {

  # Evaluate an expression with R's random number generator set by `seed`, and leave the
  # generator afterwards as it was before
  global <- globalenv()
  old_state <- global$.Random.seed
  old_kind <- RNGkind()
  on.exit({
    if (is.null(old_state)) {
      do.call(RNGkind, as.list(old_kind))
      rm(".Random.seed", envir = global)
    } else {
      global$.Random.seed <- old_state
    }
  })
  set.seed(seed, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
  expr
}

check_number_of_draws <- function(n_draws, nperm) {

  # The number of permutations used, with warnings if there are fewer than asked for or few
  if (n_draws < nperm) {
    warning("'nperm' was set to ", number_string(nperm), " but only ", n_draws,
            " unique permutations exist.\nSetting 'nperm' to ", n_draws, ".", call. = FALSE)
    nperm <- n_draws
  }
  if (nperm < 399) {
    warning("'nperm' is less than 399!", call. = FALSE)
  }
  nperm
}

randomization_inference <- function(results, att_rt, long_diffs, agg, weighting, use_pre_controls, treated_regions,
                                    treatment_times, nperm, ri_kernel_cutoff, integration = NULL,
                                    policy = default_policy_options(treated_regions)) {

  # Randomization inference (MacKinnon & Webb 2020): give the observed (treatment time, policy)
  # labels to other regions, recompute the same estimates for each alternative assignment, and
  # compare them with the observed estimates. A p-value is reported at every level of the
  # output: every sub-aggregate, the aggregate ATT or each policy's ATT, and the pooled ATT.
  # long_diffs holds every region's long difference in every cell. The first stage does not
  # depend on the assignment, so the batched engine evaluates all permutations from the same
  # lambdas, slopes and covariate means.

  # PART ONE: THE ALTERNATIVE ASSIGNMENTS OF THE (TREATMENT TIME, POLICY) LABELS
  # All of them if there are at most `nperm`, otherwise `nperm` distinct random ones
  regions <- unique(long_diffs$region)
  engine <- build_engine(long_diffs, att_rt_cells(att_rt), regions, weighting, integration = integration)
  original_treated <- unique(long_diffs[long_diffs$treat == 1, c("region", "treated_time")])
  coding <- policy_coding(results, agg, policy$labels)
  observed <- assignment_row(regions, original_treated$region, original_treated$treated_time, policy$labels, coding$code)
  draws <- ri_draws(regions, observed$L, observed$P, nperm)
  nperm <- check_number_of_draws(nrow(draws$L), nperm)

  # PART TWO: COMPUTE THE PLACEBO SUB-AGGREGATE AND TOP-LEVEL ATTS FOR EVERY PERMUTATION
  # att_ri holds the placebo aggregate ATT, or for the policy aggregations the pooled ATT;
  # att_ri_policy holds each policy's placebo ATT_p. The statistic is the estimate itself (not
  # a t-statistic), and a placebo sub-aggregate is compared with the observed sub-aggregate
  # that has the same key. "region" and "rgt" have one treated region per sub-aggregate and use
  # stand-in regions instead (see region_level_ri_estimates).
  att_ri <- numeric(nperm)
  att_ri_policy <- matrix(0, nperm, length(coding$names))
  att_ri_sub <- matrix(0, nperm, nrow(results))
  for (batch in split(seq_len(nperm), (seq_len(nperm) - 1) %/% RI_BATCH_SIZE)) {
    L <- draws$L[batch, , drop = FALSE]
    if (agg %in% c("region", "rgt")) {
      picks <- if (!is.null(recorded_draws$stand_ins)) recorded_draws$stand_ins(regions)[batch, , drop = FALSE]
      est <- region_level_ri_estimates(engine, results, agg, weighting, use_pre_controls, L, treated_regions,
                                       treatment_times, picks = picks)
    } else {
      est <- engine_estimates(engine, results, agg, weighting, use_pre_controls, L, draws$P[batch, , drop = FALSE],
                              policy_names = coding$names, policy_weighting = policy$weighting)
      att_ri_policy[batch, ] <- est$att_p
    }
    att_ri_sub[batch, ] <- est$sub
    att_ri[batch] <- est$top
  }

  # PART THREE: COMPUTE P-VALS BASED ON THE PLACEBO ESTIMATES
  pvalue <- ri_pvalue_function(nperm, ri_kernel_cutoff)
  suffix <- SUB_AGG_SPECS[[agg]]$suffix
  results[[paste0("ri_pval_", suffix)]] <- vapply(seq_len(nrow(results)), function(i) {
    pvalue(att_ri_sub[, i], results[[suffix]][i])
  }, 0)
  if (!is_policy_agg(agg)) {
    results$ri_pval_agg_att[1] <- pvalue(att_ri, results$agg_att[1])
  } else {
    if (agg != "policy") {
      for (j in seq_along(coding$names)) {
        row <- match(coding$names[j], results$policy)
        results$ri_pval_att_p[row] <- pvalue(att_ri_policy[, j], results$att_p[row])
      }
    }
    if (policy$pooled) {
      results$ri_pval_att_pool[1] <- pvalue(att_ri, results$att_pool[1])
    }
  }
  # nperm is the number of permutations used
  results$nperm[1] <- nperm
  results
}

ri_pvalue_function <- function(nperm, ri_kernel_cutoff) {

  # The kernel-smoothed p-value when fewer than ri_kernel_cutoff permutations were used,
  # whether they are all the permutations that exist or a sample of them; otherwise the
  # ordinary p-value (Karim & Webb 2026, Section 11.6). With a single permutation there is
  # nothing to smooth.
  if (nperm >= 2 && nperm < ri_kernel_cutoff) ri_pvalue_kernel else ri_pvalue
}

# Tolerance for ties between a placebo estimate and the observed estimate, relative to the
# largest of them in absolute value
RI_TIE_RTOL <- sqrt(.Machine$double.eps)

ri_pvalue <- function(att_ri, observed) {

  # RI p-value p = (1 + #{|T*| >= |T|}) / (S + 1) over the S finite placebo estimates T*,
  # the more conservative of the two versions in MacKinnon & Webb (2020).
  # Ties count as hits. A placebo assignment that leaves a group's treated regions and
  # its controls unchanged (common with use_pre_controls = TRUE) reproduces the observed
  # estimate exactly in exact arithmetic, but the two are computed along different paths
  # and can differ by rounding (~1e-16). Treating |T*| as a tie when it is within
  # RI_TIE_RTOL times the largest estimate (observed or placebo) of |T| keeps the count
  # deterministic, also when T is zero up to rounding: every |T*| is then a hit, and p = 1. Returns NA if there is no finite placebo estimate or if
  # the observed estimate is not finite.
  finite_att_ri <- att_ri[is.finite(att_ri)]
  n_placebo <- length(finite_att_ri)
  if (n_placebo == 0 || !is.finite(observed)) {
    return(NA_real_)
  }
  tolerance <- RI_TIE_RTOL * max(abs(observed), abs(finite_att_ri))
  n_hits <- sum(abs(finite_att_ri) >= abs(observed) - tolerance)
  (1 + n_hits) / (n_placebo + 1)
}

ri_pvalue_kernel <- function(att_ri, observed) {

  # Kernel-smoothed RI p-value (Racine & MacKinnon 2007):
  #   p = 1 - (1/S) sum_j Phi((|T| - |T*_j|) / h),   h = 1.575 sd(T*) S^(-4/9),
  # over the S finite placebo estimates T*, with Phi the standard normal CDF and sd the sample
  # standard deviation of the signed T*. With few permutations the ordinary p-value can only
  # take a few values; smoothing the indicator |T*| >= |T| lets it move continuously with T.
  # Falls back to the ordinary p-value if S < 2 or if the T* do not vary (their sd is zero up
  # to rounding, or not finite). Returns NA if the observed estimate is not finite.
  finite_att_ri <- att_ri[is.finite(att_ri)]
  n_placebo <- length(finite_att_ri)
  if (n_placebo == 0 || !is.finite(observed)) {
    return(NA_real_)
  }
  sd <- if (n_placebo >= 2) stats::sd(finite_att_ri) else NaN
  if (!isTRUE(is.finite(sd) && sd > RI_TIE_RTOL * max(abs(finite_att_ri)))) {
    return(ri_pvalue(att_ri, observed))
  }
  h <- 1.575 * sd * n_placebo^(-4 / 9)
  1 - mean(stats::pnorm((abs(observed) - abs(finite_att_ri)) / h))
}
