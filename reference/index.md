# Package index

## `didint()` - Estimate ATT

Estimates the ATT while adjusting for covariates that may vary by
region, time, or both. The result prints a summary, stores the estimates
as data frames, and gives them as vectors or as one wide table.

- [`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
  : Integrated difference-in-differences (DID-INT)
- [`print(`*`<didint>`*`)`](https://ebjamieson97.github.io/didintR/reference/print.didint.md)
  [`summary(`*`<didint>`*`)`](https://ebjamieson97.github.io/didintR/reference/print.didint.md)
  [`print(`*`<summary.didint>`*`)`](https://ebjamieson97.github.io/didintR/reference/print.didint.md)
  : Display the results of didint()
- [`coef(`*`<didint>`*`)`](https://ebjamieson97.github.io/didintR/reference/coef.didint.md)
  [`stderror()`](https://ebjamieson97.github.io/didintR/reference/coef.didint.md)
  : Estimates and standard errors of didint() results
- [`as.data.frame(`*`<didint>`*`)`](https://ebjamieson97.github.io/didintR/reference/as.data.frame.didint.md)
  : Every result of didint() in one table

## `didint_plot()` - Parallel Trends and Event Study Plots

Prepares the data for parallel trends plots and event study plots, which
[`plot()`](https://rdrr.io/r/graphics/plot.default.html) draws with
ggplot2.

- [`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
  : Data for parallel trends and event study plots
- [`plot(`*`<didint_plot>`*`)`](https://ebjamieson97.github.io/didintR/reference/plot.didint_plot.md)
  : Draw parallel trends and event study plots
- [`print(`*`<didint_plot>`*`)`](https://ebjamieson97.github.io/didintR/reference/print.didint_plot.md)
  : Display plot data
