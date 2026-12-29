# didintR

<!-- badges: start -->
[![R-CMD-check](https://github.com/ebjamieson97/didintR/actions/workflows/R-CMD-check.yaml/badge.svg)](https://github.com/ebjamieson97/didintR/actions/workflows/R-CMD-check.yaml)
[![Codecov test coverage](https://codecov.io/gh/ebjamieson97/didintR/graph/badge.svg)](https://app.codecov.io/gh/ebjamieson97/didintR)
[![CRAN status](https://www.r-pkg.org/badges/version/didintR)](https://CRAN.R-project.org/package=didintR)
<!-- badges: end -->

Welcome to the **didintR** documentation!

**didintR** is a package for implementing integrated difference-in-differences (DID-INT), a method developed by [Karim & Webb (2025)](https://doi.org/10.48550/arXiv.2412.14447). **didintR** allows for unbiased estimation of the average effect of treatment on the treated (ATT) in cases when the common causal covariates (CCC) assumption is violated. That is, it allows for unbiased estimation of the ATT when the effects of covariates on the outcome of interest vary by region, time, or both. Further, **didintR** works for both staggered adoption and common adoption scenarios (assuming that once treated, always treated), and can report separate ATTs for each policy when treated regions adopt different policies.

**didintR** introduces two functions: one for estimation (`didint()`), and one for parallel trends and event study plots (`didint_plot()`). The syntax for these functions can be found [here](reference/index.html).

Some further details (a look under the hood) can be found on this [page](articles/details.html). Topics covered on this page include everything ranging from weighting options, aggregation methods, standard errors, computation of p-values via the randomization inference procedure described in [MacKinnon and Webb (2020)](https://doi.org/10.1016/j.jeconom.2020.04.024), and how **didintR** processes dates and builds periods.

Examples can be found [here](articles/didintR.html), including [examples of every plot](articles/didintR.html#plotting-examples)!

Changes between versions of the package are listed in the [changelog](news/index.html).

**didintR** is a native R version of the Julia package [DiDInt.jl](https://ebjamieson97.github.io/DiDInt.jl/stable/), with the same functions, arguments and results. It does not need Julia.

## Installation

The package can be installed from GitHub:

```r
# install.packages("remotes")
remotes::install_github("ebjamieson97/didintR")
```
