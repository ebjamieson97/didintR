# Estimates and standard errors of didint() results

[`coef()`](https://rdrr.io/r/stats/coef.html) returns the ATT estimates
and `stderror()` their standard errors, as named vectors.

## Usage

``` r
# S3 method for class 'didint'
coef(object, level = "agg", ...)

stderror(object, ...)

# S3 method for class 'didint'
stderror(object, level = "agg", type = "hc", ...)
```

## Arguments

- object:

  A `didint` object, returned by
  [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).

- level:

  `"agg"` for the top-level estimates (the aggregate ATT or, for the
  policy aggregations, the pooled ATT and the ATT of each policy) or
  `"sub"` for the sub-aggregate ATTs.

- ...:

  Not used.

- type:

  `"hc"` for heteroskedasticity-consistent standard errors or
  `"jackknife"` for jackknife standard errors.

## Value

A numeric vector named by the estimates.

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
coef(result)
#> Aggregate ATT 
#>   -0.06422643 
coef(result, level = "sub")
#> 2004-01-01 2006-01-01 
#> -0.2008083  0.1634100 
stderror(result, level = "sub")
#> 2004-01-01 2006-01-01 
#> 0.10111307 0.08671608 
```
