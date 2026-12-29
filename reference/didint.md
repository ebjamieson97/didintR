# Integrated difference-in-differences (DID-INT)

Estimates the average effect of treatment on the treated (ATT) while
accounting for covariates whose effects on the outcome may vary by
region, by time, or by both region and time.

## Usage

``` r
didint(
  outcome,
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
  edgecase = FALSE
)
```

## Arguments

- outcome:

  Name of the column with the outcome of interest.

- region:

  Name of the column with the region of each observation.

- time:

  Name of the column with the date of each observation.

- data:

  The data: a data.frame, or an object that extends it such as a tibble
  or a data.table. It is not changed.

- gvar:

  Name of the column with the time of first treatment of each region
  (missing, `0` or `""` for never-treated regions). Use either `gvar`,
  or `treated_regions` and `treatment_times`.

- treated_regions:

  A vector of strings or numbers with the treated regions, of the same
  type as the column named by `region`.

- treatment_times:

  A vector with the treatment times of the `treated_regions`: strings,
  Dates or 4 digit years.

- pvar:

  Name of the column with the policy each region adopts (constant within
  a region; missing, `0`, `"0"` or `""` for never-treated regions). Use
  either `pvar` or `treated_policies`.

- treated_policies:

  A vector with the policies of the `treated_regions`, in the same
  order. It cannot be combined with `gvar` (use `pvar` instead). If
  neither `pvar` nor `treated_policies` is given, every treated region
  has the same policy. Policies only matter for the policy aggregations:
  controls are never-treated regions (and, with `notyet`,
  not-yet-treated regions) whatever their policy.

- date_format:

  Date format (for example `"yyyy"` or `"yyyy-mm-dd"`) of the string
  dates in the time column and in the `start_date`, `end_date` and
  `treatment_times` arguments.

- covariates:

  A character vector with the names of the covariates, or `NULL`.
  Numeric columns are used as they are; character and factor columns are
  turned into dummies. The order of the covariates matters when
  covariates are collinear: under `ccc = "hom"`, `"region"`, `"time"`
  and `"int"`, a covariate that is a linear combination of covariates
  listed before it is dropped wherever the covariate slopes are
  estimated (in all the data, in each region, in each period, or in each
  region-period cell). A warning names the dropped covariates under
  `"hom"`, `"region"` and `"time"`, and under `"int"` the ATT(r,t)'s
  that depend on a dropped covariate.

- ccc:

  Which version of DID-INT to use, that is, how the effects of the
  covariates may vary: `"hom"` (not at all), `"time"` (by period),
  `"region"` (by region), `"add"` (by region plus by period) or `"int"`
  (by region-period cell). The long differences are the integrated ones
  of Karim & Webb (2025, eqs. 46-47): the change in a region's covariate
  slopes is evaluated at the treated region's covariate means. That
  covariate term cancels in every ATT(r,t) except under `"int"`, so only
  `"int"` estimates with covariates depend on it.

- agg:

  The aggregation method. Each option groups the ATT(r,t)'s differently:
  `"cohort"` (by treatment time), `"simple"` (by treatment time and
  period), `"region"` (by treated region), `"rgt"` (no grouping: one ATT
  per treated region and period), `"time"` (by periods since treatment),
  `"calendar"` (by period), and the policy aggregations `"policy"`,
  `"policy_gt"`, `"policy_cohort"`, `"policy_calendar"` and
  `"policy_time"`. Every sub-aggregate is a weighted mean of ATT(r,t)
  estimates, and the aggregate ATT is a weighted mean of the
  sub-aggregates, so it can differ across `agg` options (it does not
  under `weighting = "att"` or `"both"`). The policy aggregations form
  the same sub-aggregates within each policy (`"policy"` has one per
  policy) and report each policy's ATT instead of the aggregate ATT.
  Unlike the group effects of Callaway & Sant'Anna (2021), which weight
  a cohort's post-treatment periods equally, `"cohort"` weights them as
  `weighting` specifies. Under common adoption there are no
  sub-aggregates and `agg` only decides whether one ATT is estimated
  (every option that is not a policy aggregation) or one per policy
  (every policy aggregation).

- weighting:

  Which of the three averages behind an estimate are weighted by numbers
  of observations: the controls' long differences within each ATT(r,t)
  (first), the ATT(r,t)'s within each sub-aggregate ATT (second), and
  the sub-aggregate ATTs within the aggregate ATT (third). `"diff"`
  weights the first, `"att"` the second and third, `"both"` all three,
  and `"none"` none. Under common adoption there is one regression
  instead of three averages: `"none"` weights its region-period cells
  equally, and every other option weights them by their numbers of
  observations.

- combine_policies:

  With a policy aggregation, also report the pooled estimate across
  policies, the `policy_weighting`-weighted mean of the policies' ATTs,
  with its own inference. Its HC standard error has (number of
  policies - 1) degrees of freedom, so two policies give one degree of
  freedom. With a non-policy aggregation there is nothing to pool and
  the argument is ignored.

- policy_weighting:

  Weight of each policy in the pooled ATT: `"equal"` (the typical
  policy), `"treated_obs"` (the policy's treated observations),
  `"treated_cells"` (its number of treated region-periods) or
  `"treated_regions"` (its number of treated regions). Only used with
  `combine_policies = TRUE`.

- factor:

  The covariates that are categorical although their categories are
  coded as numbers: a character vector such as `c("educ", "race")` or a
  formula such as `~ educ + race`. Character and factor covariates are
  always categorical. A categorical covariate becomes one dummy variable
  for every category but one.

- ref:

  A named list or named character vector with the reference (baseline)
  category of categorical covariates, for example
  `c(industry = "retail")`. By default the reference category is the
  first level of a factor, and otherwise the first category in sorted
  order.

- freq:

  The length of a period of the analysis: `"year"`, `"month"`, `"week"`
  or `"day"`. By default the longest gap between dates in the data.

- freq_multiplier:

  An integer by which `freq` is multiplied, for example `freq = "year"`
  and `freq_multiplier = 2` for two-year periods.

- start_date, end_date:

  Data before `start_date` or after `end_date` are dropped, and the
  periods are counted from `start_date`. A Date, a 4 digit year, or a
  string in the format `date_format`. A year stands for its first day:
  `end_date = 2002` drops the data after 1 January 2002.

- nperm:

  The number of unique permutations (not including the observed
  assignment of treatment times) used in the randomization inference. If
  no more than `nperm` unique permutations exist, all of them are used.

- ri_kernel_cutoff:

  When the randomization inference uses fewer than `ri_kernel_cutoff`
  permutations (because `nperm` is that small, or because no more unique
  permutations exist), its p-values are kernel-smoothed (Racine &
  MacKinnon 2007) instead of counting the placebo estimates at least as
  large as the observed one. Set it to `NULL`, `FALSE` or `0` to never
  smooth.

- seed:

  A positive integer that sets the random numbers of the randomization
  inference. The same seed gives the same permutations, as long as the
  regions are in the same order. When a seed is given, the state of R's
  random number generator is left untouched; by default a seed is drawn
  from it.

- use_pre_controls, notyet:

  Whether pre-treatment periods of treated regions are used as controls.
  The two are aliases; `notyet` is used if both are given. It has no
  effect under common adoption, where no region is treated later than
  another.

- hc:

  Which heteroskedasticity-consistent covariance matrix estimator to
  use: `0`, `1`, `2`, `3` or `4` (or `"hc0"`, `"hc1"`, `"hc2"`, `"hc3"`,
  `"hc4"`).

- truejack:

  Whether the jackknife re-estimates the first stage for every deleted
  region. Only relevant for `ccc = "add"`, `"time"` and `"hom"`, where
  the covariate effects depend on all regions, so that deleting a region
  changes the `lambda` of the others.

- edgecase:

  Whether to compute the standard error of an ATT(r,t) with a single
  control region from the variances and covariances of the first-stage
  estimates. (With at least two control regions the standard error comes
  from the regression of the long differences on a constant and the
  treatment indicator.) Under `ccc = "int"` with covariates the ATT also
  depends on the treated region's covariate means, which this standard
  error treats as fixed. Every `edgecase` standard error assumes that
  observations in different region-period cells are independent, as in
  repeated cross-sections. With panel data, where the same individuals
  are observed in several periods, it omits the covariances between a
  region's periods and is generally biased. Not available for
  `ccc = "add"`. Under common adoption the regression lacks residual
  degrees of freedom only with one treated region, one control region,
  one period before treatment and one from treatment on; `edgecase`
  gives the standard error in that case and changes nothing otherwise.

## Value

An object of class `didint`. Printing it shows a summary of the
specification, the aggregate ATT and the sub-aggregate ATTs. It is a
list with the elements

- `agg`: the aggregate ATT (for the policy aggregations, the ATT of each
  policy and, with `combine_policies = TRUE`, the pooled ATT).

- `sub`: the sub-aggregate ATTs of the chosen `agg`, with the weight of
  each in the aggregate ATT (`NA` when they are weighted equally). It
  has no rows under common adoption, unless a policy aggregation is
  used.

- `att_rt`: the ATT of each treated region in each period from its
  treatment time on, with the number of control regions behind it
  (`n_controls`) and the treated region's numbers of observations (`n_t`
  in period `t`; `n` in period `t` and in the period before treatment,
  `g1`, together). It has no rows under common adoption.

- `specs`: a list with the specification that was estimated, including
  the period length, the date range and the number of permutations used.
  `adoption` is `"common"` or `"staggered"`.

- `table`: every result in one wide table (see below).

In `agg` and `sub` the estimates are in the column `att`, with `se` and
`pval` (HC standard error and p-value), `jknife_se` and `jknife_pval`
(jackknife standard error and p-value) and `ri_pval` (randomization
inference p-value).
[coef()](https://ebjamieson97.github.io/didintR/reference/coef.didint.md)
and
[`stderror()`](https://ebjamieson97.github.io/didintR/reference/coef.didint.md)
return the estimates and standard errors as vectors.

## Details

Under staggered adoption (treated regions with different treatment
times) the estimator of Karim & Webb (2025) is computed in five steps:

1.  First stage: a covariate-adjusted mean of the outcome,
    `lambda(r,t)`, is estimated for every region `r` and period `t`,
    with the covariate effects restricted as the `ccc` argument
    specifies.

2.  Long differences: for every region, the change in `lambda` between a
    period `t` and the period just before a cohort's treatment time.

3.  ATT(r,t): for each treated region `r` and each period `t` from its
    treatment time on, its long difference minus the weighted mean of
    the long differences of its controls: the never-treated regions and,
    with `notyet = TRUE`, the regions not yet treated at `t`.

4.  Sub-aggregate ATTs: weighted means of the ATT(r,t)'s within the
    groups of the chosen `agg`.

5.  Aggregate ATT: the weighted mean of the sub-aggregate ATTs.

With `combine_policies = TRUE`, an optional sixth step pools the ATTs of
different policies.

Under common adoption (every treated region treated at the same time)
the first stage is the same and steps 2 to 5 are replaced by one
regression, as in Karim, Webb, Austin & Strumpf (2026, Section 5.1): the
first-stage estimates of every region and period are regressed on region
effects, period effects and the treatment indicator, and the coefficient
of the treatment indicator is the ATT. It compares the periods from
treatment on with all the pre-treatment periods, instead of with the
period just before treatment. Under `ccc = "int"` with covariates the
regression uses each cell's fitted outcome at covariate means of the
treated regions, which keeps the integration of Karim & Webb (2025).
There are no ATT(r,t)'s and no sub-aggregate ATTs: the result is the
aggregate ATT or, with a policy aggregation, the ATT of each policy,
from one such regression per policy on that policy's treated regions and
the controls.

The arguments `treated_regions` and `treatment_times` should be entered
such that the first element of `treated_regions` is the region treated
at the date entered as the first element of `treatment_times`, and so
on. A single treatment time applies to every treated region.

## Inference

An ATT(r,t) is estimated from one treated region and its controls, and
the treated region's leverage is 1, so its HC2, HC3 and HC4 standard
errors are `NaN`. The HC standard error of a sub-aggregate or aggregate
comes from the spread of the estimates it averages and treats them as
independent; estimates that share control regions are not, so it can be
too small. The jackknife and the randomization inference do not rely on
that independence. Under common adoption the HC standard error is that
of the treatment indicator's coefficient in the regression on region and
period effects, which has one observation per region-period cell.

A jackknife needs at least two treated and two control regions, overall
and for each estimate, and the sub-aggregates of `"region"` and `"rgt"`,
which each have a single treated region, never have jackknife standard
errors. Estimates that cannot be computed are `NA`.

## The wide table

The `table` element of the result (also returned by
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html)) has one
row per sub-aggregate ATT:

- The columns identifying the sub-aggregate: `treatment_time`
  (`"cohort"`); `g1`, `time` and `gvar` (`"simple"`: the period before
  treatment, the period, and the treatment time); `region` (`"region"`);
  `region`, `gvar` and `t` (`"rgt"`); `periods_post_treat` (`"time"`);
  `t` (`"calendar"`). The policy aggregations add a `policy` column.

- The sub-aggregate ATT, in `att_cohort`, `att_gt`, `att_r`, `att_rgt`,
  `att_t`, `att_calendar` or `att_p`, and its inference in the columns
  with the same name prefixed by `se_` and `pval_` (HC standard error
  and p-value), `jknifese_` and `jknifepval_` (jackknife standard error
  and p-value) and `ri_pval_` (randomization inference p-value).

- The aggregate ATT, `agg_att`, with the same prefixes, on the first
  row. For the policy aggregations each policy's ATT is in `att_p` on
  the first row of that policy and, with `combine_policies = TRUE`, the
  pooled ATT is in `att_pool` on the first row and each policy's weight
  in it is in `policy_weights`.

- `nperm`: the number of permutations used in the randomization
  inference (first row).

- `weights`: the weight of each sub-aggregate in the aggregate ATT (for
  the policy aggregations, in its policy's ATT). It is `NA` when the
  sub-aggregates are weighted equally, under `weighting = "none"` or
  `"diff"`, and for `agg = "policy"`.

- `adoption`: `"common"` if every treated region has the same treatment
  time, otherwise `"staggered"`.

- `period`, `start_date` and `end_date`: the period length and the date
  range of the data used.

Under common adoption the table has a single row with `agg_att`, its
inference columns, `nperm`, `adoption`, `period`, `start_date` and
`end_date`; with a policy aggregation it has the columns of
`agg = "policy"`, one row per policy.

## References

Karim & Webb (2025). "Good Controls Gone Bad: Difference-in-Differences
with Covariates". <https://arxiv.org/abs/2412.14447>

Karim, Webb, Austin & Strumpf (2026). "Difference-in-Differences with
Unpoolable Data". <https://arxiv.org/abs/2403.15910>

MacKinnon & Webb (2020). "Randomization inference for
difference-in-differences with few treated clusters".
[doi:10.1016/j.jeconom.2020.04.024](https://doi.org/10.1016/j.jeconom.2020.04.024)

Racine & MacKinnon (2007). "Inference via kernel smoothing of bootstrap
P values".
[doi:10.1016/j.csda.2006.11.013](https://doi.org/10.1016/j.csda.2006.11.013)

Callaway & Sant'Anna (2021). "Difference-in-Differences with multiple
time periods".
[doi:10.1016/j.jeconom.2020.12.001](https://doi.org/10.1016/j.jeconom.2020.12.001)

## See also

[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
for parallel trends and event study plots.

## Examples

``` r
# Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
set.seed(1)
data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
                    stringsAsFactors = FALSE)
data$x <- rnorm(nrow(data))
data$y <- 0.5 * data$x + rnorm(nrow(data))

result <- didint("y", "region", "year", data,
                 treated_regions = c("a", "b", "c", "d"),
                 treatment_times = c(2004, 2004, 2006, 2006),
                 covariates = "x", nperm = 399, seed = 1)
result
#> DID-INT results
#>   Outcome:          y
#>   Model:            Two-Way DID-INT (ccc = "int")
#>   Covariates:       x
#>   Aggregation:      "cohort" (by treatment time)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 2001 to 2008
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1)
#> 
#> Aggregate ATT
#>       estimate       att      se    pval jknife_se jknife_pval ri_pval
#>  Aggregate ATT -0.037049 0.16777 0.86163   0.16792     0.82942  0.8075
#> 
#> Sub-aggregate ATTs by treatment time (2)
#>  treatment_time      att       se     pval jknife_se jknife_pval ri_pval weight
#>      2004-01-01 -0.17126 0.083806 0.071353   0.22322     0.45908  0.4275  0.625
#>      2006-01-01  0.18664 0.076331 0.058286   0.11281     0.12627  0.3850  0.375
result$sub
#>   treatment_time        att         se       pval jknife_se jknife_pval ri_pval
#> 1     2004-01-01 -0.1712624 0.08380567 0.07135254 0.2232156   0.4590841  0.4275
#> 2     2006-01-01  0.1866387 0.07633126 0.05828565 0.1128139   0.1262703  0.3850
#>   weight
#> 1  0.625
#> 2  0.375
coef(result)
#> Aggregate ATT 
#>   -0.03704949 

# One ATT per number of periods since treatment, with not-yet-treated regions as controls
didint("y", "region", "year", data,
       treated_regions = c("a", "b", "c", "d"),
       treatment_times = c(2004, 2004, 2006, 2006),
       covariates = "x", ccc = "hom", agg = "time", notyet = TRUE,
       nperm = 399, seed = 1)
#> DID-INT results
#>   Outcome:          y
#>   Model:            Homogeneous DID-INT (ccc = "hom")
#>   Covariates:       x
#>   Aggregation:      "time" (by periods since treatment)
#>   Weighting:        "both"
#>   Controls:         never-treated and not-yet-treated regions
#>   Periods:          1 year, from 2001 to 2008
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1)
#> 
#> Aggregate ATT
#>       estimate       att       se   pval jknife_se jknife_pval ri_pval
#>  Aggregate ATT -0.053049 0.042839 0.2833   0.13621     0.70438   0.675
#> 
#> Sub-aggregate ATTs by periods since treatment (5)
#>  periods_post_treat         att       se     pval jknife_se jknife_pval ri_pval
#>                   0  0.00076119 0.091865 0.993909   0.11851    0.994990  0.9975
#>                   1 -0.07329082 0.167350 0.691038   0.19644    0.716169  0.6675
#>                   2 -0.00572544 0.132924 0.968350   0.17791    0.974904  0.9700
#>                   3  0.03737085 0.249741 0.905439   0.36384    0.920039  0.9325
#>                   4 -0.30525105 0.031929 0.066348   0.12632    0.034216  0.2200
#>  weight
#>   0.250
#>   0.250
#>   0.250
#>   0.125
#>   0.125
```
