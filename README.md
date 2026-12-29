
<!-- README.md is generated from README.Rmd. Please edit that file -->

# didintR

<!-- badges: start -->

[![R-CMD-check](https://github.com/ebjamieson97/didintR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ebjamieson97/didintR/actions/workflows/R-CMD-check.yaml)
[![Codecov test
coverage](https://codecov.io/gh/ebjamieson97/didintR/graph/badge.svg)](https://app.codecov.io/gh/ebjamieson97/didintR)
[![CRAN
status](https://www.r-pkg.org/badges/version/didintR)](https://CRAN.R-project.org/package=didintR)
<!-- badges: end -->

Integrated difference-in-differences!

**didintR** introduces two functions:

-   `didint()`, which is used for estimating the average effect of
    treatment on the treated (ATT) while accounting for various
    violations of the common causal covariates (CCC) assumption
-   `didint_plot()`, which prepares and draws parallel trends plots that
    help determine which CCC violation should be accounted for when
    using `didint()`, as well as event study plots. The plots are drawn
    with [ggplot2](https://ggplot2.tidyverse.org); the data behind them
    are returned as well, for use with any other plotting package.

To learn more about the common causal covariates assumption and
integrated difference-in-differences please see [Karim & Webb
(2025)](https://arxiv.org/abs/2412.14447).

**didintR** is a native R version of the Julia package
[DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl), with the same
functions, arguments and results. It does not need Julia.

See more detailed documentation in `vignette("didintR")` (examples) and
`vignette("details")` (methods and computation).

## Installation

``` r
install.packages("didintR")
```

## `didint()` - Estimate ATT

The function `didint()` estimates the ATT while adjusting for covariates
that may vary by region, time, or both. It works for both staggered and
common adoption, and reports heteroskedasticity-robust and jackknife
standard errors along with randomization inference p-values. Under
common adoption (every treated region treated at the same time) the ATT
comes from a single regression of the first-stage estimates on region
effects, period effects and a treatment indicator, as in
[UN-DID](https://arxiv.org/abs/2403.15910), and only the aggregate ATT
(or the ATT of each policy) is reported.

``` r
library(didintR)

# Load the example data: college attendance in U.S. states, ten of which adopted merit
# scholarships
merit <- read.csv("https://raw.githubusercontent.com/ebjamieson97/DiDInt.jl/main/test/data/merit.csv")

# Define treated regions and their respective treatment times
treated_regions <- c(34, 57, 58, 59, 61, 64, 71, 72, 85, 88)
treated_times <- c(2000, 1998, 1993, 1997, 1999, 1996, 1991, 1998, 1997, 2000)

# Run DID-INT model
result <- didint("coll", "state", "year", merit,
                 treatment_times = treated_times,
                 treated_regions = treated_regions,
                 seed = 1234, ccc = "region",
                 covariates = c("male", "asian", "black"),
                 agg = "cohort", nperm = 399)
result
#> DID-INT results
#>   Outcome:          coll
#>   Model:            Region-Varying DID-INT (ccc = "region")
#>   Covariates:       male, asian, black
#>   Aggregation:      "cohort" (by treatment time)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1234)
#> 
#> Aggregate ATT
#>       estimate      att        se       pval jknife_se jknife_pval ri_pval
#>  Aggregate ATT 0.046241 0.0076988 0.00095924  0.012352  0.00046902   0.105
#> 
#> Sub-aggregate ATTs by treatment time (7)
#>  treatment_time        att        se     pval jknife_se jknife_pval ri_pval
#>      1991-01-01  0.0553354 0.0222024 0.034291        NA          NA  0.4475
#>      1993-01-01  0.0504489 0.0161905 0.016939        NA          NA  0.5250
#>      1996-01-01  0.0424116 0.0255707 0.172536        NA          NA  0.5625
#>      1997-01-01  0.0606879 0.0236147 0.037012  0.032876    0.070819  0.2775
#>      1998-01-01  0.0398137 0.0406649 0.372511  0.081340    0.626647  0.5925
#>      1999-01-01  0.0017362 0.0035057 0.707256        NA          NA  0.9825
#>      2000-01-01 -0.0253317 0.0333203 0.586179  0.097144    0.795346  0.7750
#>    weight
#>  0.201796
#>  0.191535
#>  0.075673
#>  0.321077
#>  0.108593
#>  0.035485
#>  0.065840
```

``` r
# The estimates are stored as data frames...
result$agg          # the aggregate ATT with its standard errors and p-values
result$sub          # the sub-aggregate ATTs
result$att_rt       # the ATT of each treated region in each period

# ...are available as vectors...
coef(result)
stderror(result)
coef(result, level = "sub")      # the seven cohort ATTs

# ...and can be collected in one wide table
as.data.frame(result)
```

Other aggregations are available through the `agg` argument (`"cohort"`,
`"simple"`, `"region"`, `"rgt"`, `"time"`, `"calendar"`), as are
separate ATTs by policy when treated regions adopt different policies
(`"policy"`, `"policy_gt"`, `"policy_cohort"`, `"policy_calendar"`,
`"policy_time"`). See `vignette("didintR")` for details.

## `didint_plot()` - Parallel Trends and Event Study Plots

The `didint_plot()` function prepares the data for parallel trends plots
and event study plots. It returns an object that holds a table for each
kind of plot and can be drawn with `plot()` (see [Plots](#plots) below).

``` r
# Prepare the data for every kind of plot
plot_data <- didint_plot("coll", "state", "year", merit,
                         treatment_times = treated_times,
                         treated_regions = treated_regions,
                         covariates = c("asian", "black", "male"))
plot_data
#> DID-INT plot data
#>   Outcome:          coll
#>   Covariates:       asian, black, male
#>   ccc options:      none, hom, time, region, add, int
#>   Treated regions:  34 (2000), 57 (1998), 58 (1993), 59 (1997), 61 (1999), 64 (1996),
#>                     71 (1991), 72 (1998), 85 (1997), 88 (2000)
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 1989 to 2000
#> 
#> Tables of plot data, each drawn with plot(x, plot_type = ...) (see ?plot.didint_plot)
#>   event          126 rows: ccc, time_since_treatment, y, se, ci_lower, ci_upper, ngroup
#>   conditional    3060 rows: region, time, period, ccc, lambda, n
#>   conditional2   23100 rows: region, time, period, ccc, delta, n, treated_region, base_period, treat_period
#>   integrated     4620 rows: region, time, period, delta, n, treated_region_covars, treat_period
#>   integrated2    4620 rows: region, time, period, delta, n, treated_region_covars, base_period, treat_period

# Conditional parallel trends: the covariate-adjusted mean outcome (lambda) of every region
# and period, for every ccc option except "int"
head(plot_data$conditional, 4)
#>   region time period ccc    lambda  n
#> 1     11 1989      0 hom 0.4678955 39
#> 2     11 1990      1 hom 0.3169124 35
#> 3     11 1991      2 hom 0.4459362 33
#> 4     11 1992      3 hom 0.5799970 32

# Integrated parallel trends (ccc = "int"): for each treated region (treated_region_covars),
# the change since the previous period in the predicted outcome (delta) of that region and of
# its control regions, all evaluated at that treated region's covariate means
head(plot_data$integrated, 4)
#>   region time period       delta   n treated_region_covars treat_period
#> 1     34 1990      1 -0.07915233 375                    34           11
#> 2     11 1990      1 -0.12594083  74                    34           11
#> 3     12 1990      1  0.02230951  72                    34           11
#> 4     13 1990      1 -0.16049467  64                    34           11

# Event study: the mean of the treated regions by period relative to treatment
head(plot_data$event, 4)
#>   ccc time_since_treatment         y         se   ci_lower  ci_upper ngroup
#> 1 add                  -11 0.5172800 0.10455204 -0.8111796 1.8457396      2
#> 2 add                  -10 0.4391954 0.05496423  0.2027033 0.6756874      3
#> 3 add                   -9 0.4721264 0.02897626  0.3916754 0.5525774      5
#> 4 add                   -8 0.4382998 0.03012804  0.3645791 0.5120205      7
```

The `conditional2` and `integrated2` tables hold the same comparisons as
changes since the period before each treated region's treatment (they
are not prepared under common adoption, where `didint()` compares with
all the pre-treatment periods). The `plot_type` argument of
`didint_plot()` selects the kinds of plot data to prepare, for example
`plot_type = c("event", "integrated2")`.

## Plots

`plot()` draws the result of `didint_plot()`. Its `plot_type` argument
chooses the plot, and it returns a `ggplot` object. ggplot2 needs to be
installed. One of each:

``` r
# Event study: the mean of the treated regions by period relative to treatment
plot(plot_data, plot_type = "event", size = c(9, 5.5))
```

<img src="man/figures/README-event-1.png" alt="Event study plot" width="100%" />

``` r
# Conditional parallel trends: the covariate-adjusted mean outcome of every region, under
# each ccc option
plot(plot_data, plot_type = "conditional", size = c(9, 6))
```

<img src="man/figures/README-conditional-1.png" alt="Conditional parallel trends plot" width="100%" />

``` r
# Conditional parallel trends as changes since the pre-treatment period, here for treated
# region 72 under each ccc option: the gap between the lines is the ATT after treatment and a
# placebo estimate before
plot(plot_data, plot_type = "conditional2", treated_regions = 72, size = c(9, 3.5))
```

<img src="man/figures/README-conditional2-1.png" alt="Conditional parallel trends plot of changes since the pre-treatment period" width="100%" />

``` r
# Integrated parallel trends (ccc = "int"): each treated region next to the average of its
# control regions, as changes since the previous period
plot(plot_data, plot_type = "integrated", size = c(9, 6.5))
```

<img src="man/figures/README-integrated-1.png" alt="Integrated parallel trends plot" width="100%" />

``` r
# Integrated parallel trends as changes since the pre-treatment period
plot(plot_data, plot_type = "integrated2", size = c(9, 6.5))
```

<img src="man/figures/README-integrated2-1.png" alt="Integrated parallel trends plot of changes since the pre-treatment period" width="100%" />

There are more options: selecting treated regions and `ccc` options, one
panel per treated region for the conditional parallel trends, each
control region instead of their average, equal weights, and
not-yet-treated regions as controls. They are shown in
`vignette("didintR")`.

## Citations

-   Karim & Webb (2025). ["Good Controls Gone Bad:
    Difference-in-Differences with
    Covariates".](https://arxiv.org/abs/2412.14447)
-   MacKinnon & Webb (2020). ["Randomization inference for
    difference-in-differences with few treated
    clusters".](https://doi.org/10.1016/j.jeconom.2020.04.024)
