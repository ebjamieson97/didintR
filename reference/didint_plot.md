# Data for parallel trends and event study plots

Prepares the data for parallel trends plots and event study plots. The
result holds one table per kind of plot and is drawn with
[plot()](https://ebjamieson97.github.io/didintR/reference/plot.didint_plot.md),
which needs the package ggplot2.

## Usage

``` r
didint_plot(
  outcome,
  region,
  time,
  data,
  gvar = NULL,
  treated_regions = NULL,
  treatment_times = NULL,
  date_format = NULL,
  covariates = NULL,
  factor = NULL,
  ref = NULL,
  ccc = "all",
  plot_type = "all",
  notyet = FALSE,
  weights = TRUE,
  ci = 0.95,
  freq = NULL,
  freq_multiplier = 1,
  start_date = NULL,
  end_date = NULL,
  hc = "hc1"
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
  type as the column named by `region`. Every kind of plot data except
  `"conditional"` needs the treated regions. For `"conditional"` they
  are optional (`treatment_times` is not); with them, the plot tells the
  treated regions from the control regions.

- treatment_times:

  A vector with the treatment times of the `treated_regions`: strings,
  Dates or 4 digit years.

- date_format:

  Date format (for example `"yyyy"` or `"yyyy-mm-dd"`) of the string
  dates in the time column and in the `start_date`, `end_date` and
  `treatment_times` arguments.

- covariates:

  A character vector with the names of the covariates, or `NULL`.
  Numeric columns are used as they are; character and factor columns are
  turned into dummies. As in
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md),
  a covariate that is a linear combination of covariates listed before
  it is dropped wherever the covariate slopes are estimated (except
  under `ccc = "add"`). A warning names the dropped covariates under
  `ccc = "hom"`, `"region"` and `"time"`; under `"int"` they are dropped
  without a warning.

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

- ccc:

  Which versions of DID-INT to use: `"all"`, or any combination of
  `"none"`, `"hom"`, `"time"`, `"region"`, `"add"` and `"int"`. `"none"`
  uses the unadjusted means of the outcome. `"int"` is the option of the
  integrated parallel trends data (`"integrated"` and `"integrated2"`),
  and every other option gives conditional parallel trends data
  (`"conditional"` and `"conditional2"`). The event study uses every
  option given.

- plot_type:

  The kinds of plot data to prepare: `"all"`, or any combination of
  `"event"`, `"conditional"`, `"conditional2"`, `"integrated"` and
  `"integrated2"`. With `"all"`, the kinds that the other arguments do
  not allow are left out: without the treated regions only
  `"conditional"` is prepared (with a warning), and under common
  adoption `"conditional2"` and `"integrated2"` are not. Asking by name
  for a kind that cannot be prepared is an error.

- notyet:

  The control regions of a treated region are the never-treated regions
  and, with `notyet = TRUE`, also the regions of later cohorts while
  they are not yet treated, as in
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).
  This applies to `"conditional2"`, `"integrated"` and `"integrated2"`,
  and to the plots that compare a treated region with its control
  regions.

- weights:

  Whether the event study estimates are averages of the regions' means
  weighted by the regions' numbers of observations (`TRUE`) or simple
  averages (`FALSE`).

- ci:

  The level of the confidence intervals of the event study.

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

- hc:

  Which heteroskedasticity-consistent covariance matrix estimator to use
  for the event study: `0`, `1`, `2`, `3` or `4` (or `"hc0"`, `"hc1"`,
  `"hc2"`, `"hc3"`, `"hc4"`).

## Value

An object of class `didint_plot`: a list with one data frame for each
kind of plot data that was prepared, in the element of the same name;
the others are empty. In the parallel trends tables `time` is the date
of a period and `period` its number, counted from 0.

- `conditional`: one row per region, period and `ccc` option, with the
  region's mean outcome in that period, adjusted for the covariates as
  the `ccc` option specifies (`lambda`), and the number of observations
  of the region in that period (`n`).

- `conditional2`: one row per `ccc` option, treated region
  (`treated_region`), region (`region`: that treated region itself or
  one of its control regions) and period other than the pre-treatment
  period of `treated_region` (`base_period`), with the change in the
  region's `lambda` since that period (`delta`), the number of
  observations of the region in the two periods (`n`), and the period in
  which `treated_region` is first treated (`treat_period`).

- `integrated`: one row per treated region (`treated_region_covars`),
  region (`region`: that treated region itself or one of its control
  regions) and period from the second one on, with the change in the
  region's predicted outcome since the previous period, evaluated at the
  covariate means of `treated_region_covars` (`delta`), the number of
  observations of the region in the two periods (`n`), and
  `treat_period`.

- `integrated2`: as `integrated`, with the change measured from the
  pre-treatment period of `treated_region_covars` (`base_period`), for
  every other period.

- `event`: one row per `ccc` option and period relative to treatment
  (`time_since_treatment`), with the mean of the treated regions'
  `lambda` values (`y`), its standard error (`se`), the bounds of its
  confidence interval (`ci_lower`, `ci_upper`) and the number of treated
  regions behind it (`ngroup`).

- `event_lambdas`: the `lambda` of each treated region behind `event`.

- `specs`: a list with the specification.

## Details

`didint_plot()` prepares the data for five kinds of plots (the
`plot_type` argument), all from the first-stage estimates `lambda(r,t)`
of Karim & Webb (2026, eq. 45), the mean of the outcome for each region
and period, adjusted for covariates as each `ccc` option specifies and
estimated on all regions as in
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md):

- `"conditional"`: conditional parallel trends, the `lambda(r,t)` of
  every region and period under every `ccc` option except `"int"`.

- `"conditional2"`: for each treated region, the change in `lambda` of
  that region and of its control regions since the period before the
  treated region's treatment (the pre-treatment period). These are the
  differences from which
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
  computes its estimates under staggered adoption.

- `"integrated"`: integrated parallel trends (`ccc = "int"`), the
  diagnostic of Karim & Webb (2026, eqs. 36-38). The outcome is
  regressed on the covariates separately in every region-period cell.
  For each treated region, the change from one period to the next in the
  predicted outcome is computed for that region and for its control
  regions, all evaluated at the treated region's covariate means in the
  later period.

- `"integrated2"`: the same changes measured from the pre-treatment
  period of the treated region, which are the integrated differences
  from which
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
  computes its estimates under `ccc = "int"` and staggered adoption.

- `"event"`: event study, the `lambda(r,t)` of the treated regions
  averaged by period relative to treatment, for each `ccc` option.

In `"conditional2"` and `"integrated2"`, the change of a treated region
minus the average change of its control regions is its ATT in a treated
period, and a placebo estimate in a period before treatment.

Under common adoption (every treated region treated at the same time)
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
compares the periods from treatment on with all the pre-treatment
periods, not with the period before treatment, so `"conditional2"` and
`"integrated2"` are not prepared.

The arguments `treated_regions` and `treatment_times` should be entered
such that the first element of `treated_regions` is the region treated
at the date entered as the first element of `treatment_times`, and so
on.

## References

Karim & Webb (2026). "Good Controls Gone Bad: Difference-in-Differences
with Covariates". <https://arxiv.org/abs/2412.14447>

## See also

[`plot.didint_plot()`](https://ebjamieson97.github.io/didintR/reference/plot.didint_plot.md)
draws the plots.

## Examples

``` r
# Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
set.seed(1)
data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
                    stringsAsFactors = FALSE)
data$x <- rnorm(nrow(data))
data$y <- 0.5 * data$x + rnorm(nrow(data))
trends <- didint_plot("y", "region", "year", data,
                      treated_regions = c("a", "b", "c", "d"),
                      treatment_times = c(2004, 2004, 2006, 2006),
                      covariates = "x", ccc = c("none", "hom", "int"))
trends
#> DID-INT plot data
#>   Outcome:          y
#>   Covariates:       x
#>   ccc options:      none, hom, int
#>   Treated regions:  a (2004), b (2004), c (2006), d (2006)
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 2001 to 2008
#> 
#> Tables of plot data, each drawn with plot(x, plot_type = ...) (see ?plot.didint_plot)
#>   event          30 rows: ccc, time_since_treatment, y, se, ci_lower, ci_upper, ngroup
#>   conditional    192 rows: region, time, period, ccc, lambda, n
#>   conditional2   504 rows: region, time, period, ccc, delta, n, treated_region, base_period, treat_period
#>   integrated     252 rows: region, time, period, delta, n, treated_region_covars, treat_period
#>   integrated2    252 rows: region, time, period, delta, n, treated_region_covars, base_period, treat_period
head(trends$conditional)
#>   region time period  ccc     lambda  n
#> 1      a 2001      0 none  0.2485235 20
#> 2      a 2002      1 none  0.2410777 20
#> 3      a 2003      2 none  0.3440854 20
#> 4      a 2004      3 none  0.4644947 20
#> 5      a 2005      4 none -0.1965688 20
#> 6      a 2006      5 none  0.2690323 20
head(trends$event)
#>   ccc time_since_treatment           y         se    ci_lower  ci_upper ngroup
#> 1 hom                   -5  0.01962458 0.03989374 -0.48727350 0.5265227      2
#> 2 hom                   -4 -0.13052353 0.20525518 -2.73853787 2.4774908      2
#> 3 hom                   -3  0.02964578 0.06345250 -0.17228838 0.2315799      4
#> 4 hom                   -2  0.13591522 0.05976894 -0.05429624 0.3261267      4
#> 5 hom                   -1  0.10051894 0.11101412 -0.25277752 0.4538154      4
#> 6 hom                    0  0.16838126 0.14017186 -0.27770817 0.6144707      4
```
