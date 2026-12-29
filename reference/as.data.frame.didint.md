# Every result of didint() in one table

Every result of didint() in one table

## Usage

``` r
# S3 method for class 'didint'
as.data.frame(x, row.names = NULL, optional = FALSE, ...)
```

## Arguments

- x:

  A `didint` object, returned by
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).

- row.names, optional, ...:

  Not used.

## Value

The wide table of results (the element `table` of `x`), a data frame
with one row per sub-aggregate ATT. Its columns are described in
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).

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
                 nperm = 399, seed = 1)
as.data.frame(result)
#>   treatment_time att_cohort     agg_att se_agg_att pval_agg_att
#> 1     2004-01-01 -0.2008083 -0.06422643  0.1707273    0.7709339
#> 2     2006-01-01  0.1634100          NA         NA           NA
#>   jknifese_agg_att jknifepval_agg_att ri_pval_agg_att nperm se_att_cohort
#> 1        0.1959106          0.7491912            0.66   399    0.10111307
#> 2               NA                 NA              NA    NA    0.08671608
#>   pval_att_cohort jknifese_att_cohort jknifepval_att_cohort ri_pval_att_cohort
#> 1      0.07830227           0.3116996             0.5326256              0.365
#> 2      0.11820296           0.1183691             0.1948354              0.475
#>   weights  adoption period start_date end_date
#> 1   0.625 staggered 1 year       2001     2008
#> 2   0.375 staggered 1 year       2001     2008
```
