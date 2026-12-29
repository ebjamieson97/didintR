# Display plot data

Shows a summary of the data that
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
prepared: the specification and the tables, one for each kind of plot.

## Usage

``` r
# S3 method for class 'didint_plot'
print(x, ...)
```

## Arguments

- x:

  A `didint_plot` object, returned by
  [`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md).

- ...:

  Not used.

## Value

`x`, invisibly.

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
                      covariates = "x", ccc = c("none", "hom"))
print(trends)
#> DID-INT plot data
#>   Outcome:          y
#>   Covariates:       x
#>   ccc options:      none, hom
#>   Treated regions:  a (2004), b (2004), c (2006), d (2006)
#>   Controls:         never-treated regions
#>   Periods:          1 year, from 2001 to 2008
#> 
#> Tables of plot data, each drawn with plot(x, plot_type = ...) (see ?plot.didint_plot)
#>   event          20 rows: ccc, time_since_treatment, y, se, ci_lower, ci_upper, ngroup
#>   conditional    192 rows: region, time, period, ccc, lambda, n
#>   conditional2   504 rows: region, time, period, ccc, delta, n, treated_region, base_period, treat_period
```
