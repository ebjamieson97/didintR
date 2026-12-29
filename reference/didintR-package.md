# didintR: Integrated Difference-in-Differences

Implements integrated difference-in-differences (DID-INT), a method
developed by Karim & Webb (2025), which allows for unbiased estimation
of the average effect of treatment on the treated (ATT) when the effects
of covariates on the outcome vary by region, time, or both.

## Details

- [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
  estimates the ATT under staggered or common adoption, with
  heteroskedasticity-robust and jackknife standard errors and
  randomization inference p-values.

- [`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
  prepares the data for parallel trends plots and event study plots,
  which
  [plot()](https://ebjamieson97.github.io/didintR/reference/plot.didint_plot.md)
  draws.

[`vignette("didintR")`](https://ebjamieson97.github.io/didintR/articles/didintR.md)
shows worked examples and
[`vignette("details")`](https://ebjamieson97.github.io/didintR/articles/details.md)
describes the method and its computation. The package is a native
version of the Julia package
[DiDInt.jl](https://github.com/ebjamieson97/DiDInt.jl).

## References

Karim & Webb (2025). "Good Controls Gone Bad: Difference-in-Differences
with Covariates". <https://arxiv.org/abs/2412.14447>

MacKinnon & Webb (2020). "Randomization inference for
difference-in-differences with few treated clusters".
[doi:10.1016/j.jeconom.2020.04.024](https://doi.org/10.1016/j.jeconom.2020.04.024)

## See also

Useful links:

- <https://ebjamieson97.github.io/didintR/>

- <https://github.com/ebjamieson97/didintR>

- Report bugs at <https://github.com/ebjamieson97/didintR/issues>

## Author

Eric Jamieson
