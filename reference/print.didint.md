# Display the results of didint()

[`print()`](https://rdrr.io/r/base/print.html) and
[`summary()`](https://rdrr.io/r/base/summary.html) show the
specification, the aggregate ATT (or the ATT of each policy) and the
sub-aggregate ATTs, with their standard errors and p-values. The columns
are described in
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).

## Usage

``` r
# S3 method for class 'didint'
print(x, digits = 5, n = MAX_ROWS_SHOWN, ...)

# S3 method for class 'didint'
summary(object, ...)

# S3 method for class 'summary.didint'
print(x, digits = 5, ...)
```

## Arguments

- x, object:

  A `didint` object, returned by
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).

- digits:

  Number of significant digits shown.

- n:

  Number of sub-aggregate ATTs shown.

- ...:

  Not used.

## Value

[`print()`](https://rdrr.io/r/base/print.html) returns `x`, and
[`summary()`](https://rdrr.io/r/base/summary.html) returns an object of
class `summary.didint` whose
[`print()`](https://rdrr.io/r/base/print.html) method shows the summary
with every sub-aggregate ATT.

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
print(result, digits = 3)
#> DID-INT results
#>   Outcome:          y
#>   Model:            No covariates
#>   Aggregation:      "cohort" (by treatment time)
#>   Weighting:        "both"
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 2001 to 2008
#>   Standard errors:  HC1 (se) and jackknife (jknife_se)
#>   Permutations:     399 (seed 1)
#> 
#> Aggregate ATT
#>       estimate     att    se  pval jknife_se jknife_pval ri_pval
#>  Aggregate ATT -0.0642 0.171 0.771     0.196       0.749    0.66
#> 
#> Sub-aggregate ATTs by treatment time (2)
#>  treatment_time    att     se   pval jknife_se jknife_pval ri_pval weight
#>      2004-01-01 -0.201 0.1011 0.0783     0.312       0.533   0.365  0.625
#>      2006-01-01  0.163 0.0867 0.1182     0.118       0.195   0.475  0.375
```
