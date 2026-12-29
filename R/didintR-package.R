#' didintR: Integrated Difference-in-Differences
#'
#' @description
#' Implements integrated difference-in-differences (DID-INT), a method developed by Karim &
#' Webb (2025), which allows for unbiased estimation of the average effect of treatment on the
#' treated (ATT) when the effects of covariates on the outcome vary by region, time, or both.
#'
#' @details
#' - [didint()] estimates the ATT under staggered or common adoption, with
#'   heteroskedasticity-robust and jackknife standard errors and randomization inference
#'   p-values.
#' - [didint_plot()] prepares the data for parallel trends plots and event study plots, which
#'   [plot()][plot.didint_plot] draws.
#'
#' `vignette("didintR")` shows worked examples and `vignette("details")` describes the method and
#' its computation. The package is a native version of the Julia package
#' [DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl).
#'
#' @references
#' Karim & Webb (2025). "Good Controls Gone Bad: Difference-in-Differences with Covariates".
#' <https://arxiv.org/abs/2412.14447>
#'
#' MacKinnon & Webb (2020). "Randomization inference for difference-in-differences with few
#' treated clusters". \doi{10.1016/j.jeconom.2020.04.024}
#'
#' @author Eric Jamieson
#'
#' @keywords internal
"_PACKAGE"

## usethis namespace: start
## usethis namespace: end
NULL
