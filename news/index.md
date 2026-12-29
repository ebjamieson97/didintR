# Changelog

## didint 0.12.0

- First release: a native R version of version 0.12.0 of the Julia
  package [DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl).
  - [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
    estimates the average effect of treatment on the treated (ATT) by
    integrated difference-in-differences under staggered and common
    adoption, with heteroskedasticity-robust and jackknife standard
    errors and randomization inference p-values.
  - [`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
    prepares the data for parallel trends plots and event study plots,
    which [`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws
    with ggplot2.
