# Draw parallel trends and event study plots

Draws one of the plots of the data prepared by
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
(event study, conditional parallel trends or integrated parallel
trends). The package ggplot2 must be installed.

## Usage

``` r
# S3 method for class 'didint_plot'
plot(
  x,
  plot_type = NULL,
  treated_regions = NULL,
  ccc = NULL,
  facet = "ccc",
  controls = "average",
  weights = NULL,
  window = NULL,
  groupmin = 3,
  ncols = NULL,
  size = NULL,
  title = NULL,
  theme = NULL,
  ...
)
```

## Arguments

- x:

  A `didint_plot` object, returned by
  [`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md).

- plot_type:

  One of the kinds of plot data that `x` holds. By default the
  conditional parallel trends if `x` has them, otherwise the first kind
  that it has.

  - `"event"`: the event study, one panel per `ccc` option.

  - `"conditional"`: the conditional parallel trends, the mean outcome
    (adjusted for covariates) by period (see `facet`).

  - `"conditional2"`: the conditional parallel trends as changes since
    the pre-treatment period, one panel per treated region and `ccc`
    option: the change in the treated region's adjusted mean outcome
    since the period before its treatment, next to the average change of
    its control regions.

  - `"integrated"`: the integrated parallel trends of `ccc = "int"`, one
    panel per treated region, as changes since the previous period.

  - `"integrated2"`: the same as changes since the pre-treatment period.

- treated_regions:

  The treated region(s) to show. By default all of them.

- ccc:

  The `ccc` option(s) to show in an event study or a conditional
  parallel trends plot. By default all of those in the data. The
  integrated parallel trends plots are those of `"int"`.

- facet:

  For `plot_type = "conditional"`: `"ccc"` draws one panel per `ccc`
  option with a line for every region; `"region"` draws one panel per
  treated region and `ccc` option (a row of panels per treated region),
  comparing the treated region with its control regions.
  `"conditional2"` is always drawn that way. `ccc` selects the options
  in both.

- controls:

  In the panels of a treated region (every plot type except `"event"`
  and `"conditional"` with `facet = "ccc"`): `"average"` draws one line
  for the average of the control regions, `"separate"` a line for each
  control region.

- weights:

  Whether the average of the control regions weights them by their
  numbers of observations (`TRUE`, the default) or equally (`FALSE`).
  For an event study: whether the treated regions are weighted by their
  numbers of observations; the default is the choice made in
  [`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md).

- window:

  A pair `c(first, last)` that limits the horizontal axis: periods
  relative to treatment for an event study, period numbers (the `period`
  column) otherwise.

- groupmin:

  The smallest number of treated regions behind an estimate of an event
  study for its confidence interval to be drawn. Intervals that rest on
  very few regions are too wide to be of use.

- ncols:

  Number of columns of panels. By default one per `ccc` option when the
  panels are those of treated regions under several options, otherwise
  about the square root of the number of panels.

- size:

  The size at which the figure will be shown or saved,
  `c(width, height)` in inches. A ggplot2 figure takes the size of the
  device it is drawn on (see
  [`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)),
  so `size` does not set it: its width decides how many dates are
  labelled, on how many rows the legend is laid out and how large the
  title is. By default a width of 7 inches is assumed.

- title:

  Title of the figure; `""` for none.

- theme:

  A ggplot2 theme that replaces the default look.

- ...:

  Not used.

## Value

A ggplot object, to which other ggplot2 components can be added.

## Details

The control regions of a treated region are the never-treated regions
and, if
[`didint_plot()`](https://ebjamieson97.github.io/didintR/reference/didint_plot.md)
was called with `notyet = TRUE`, the regions of later cohorts while they
are not yet treated, as in
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md).
Panels of treated regions are ordered from the earliest treated region
to the latest. A dotted vertical line marks the first treated period.

In the plots of `"conditional2"` and `"integrated2"` both lines are zero
in the pre-treatment period. The gap between them is the treated
region's ATT in each treated period, as
[`didint()`](https://ebjamieson97.github.io/didintR/reference/didint.md)
estimates it, and a placebo estimate in each period before treatment,
which is close to zero if the trends were parallel before treatment.

## References

Karim & Webb (2026). "Good Controls Gone Bad: Difference-in-Differences
with Covariates". <https://arxiv.org/abs/2412.14447>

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
                      covariates = "x", ccc = c("none", "hom", "int"))

# Conditional parallel trends, one panel per ccc option
plot(trends)


# Event study
plot(trends, plot_type = "event")


# Integrated parallel trends of two treated regions
plot(trends, plot_type = "integrated", treated_regions = c("a", "c"))
```
