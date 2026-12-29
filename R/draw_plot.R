###########################################################################################
# draw_plot.R: drawing a didint_plot object with ggplot2                                  #
#                                                                                         #
#   Section 1: plot(), the method for a didint_plot object                                #
#   Section 2: Colours and theme                                                          #
#   Section 3: Drawing a layout: panels, lines, reference lines and legend                #
#   Section 4: Axis ticks                                                                 #
#                                                                                         #
# ggplot2 is only needed here. What a plot shows is decided in plots.R (plot_layout);     #
# here it is only drawn.                                                                  #
###########################################################################################


###########################################################################################
# Section 1: plot(), the method for a didint_plot object                                  #
###########################################################################################

#' Draw parallel trends and event study plots
#'
#' Draws one of the plots of the data prepared by [didint_plot()] (event study, conditional
#' parallel trends or integrated parallel trends). The package ggplot2 must be installed.
#'
#' @details
#' The control regions of a treated region are the never-treated regions and, if `didint_plot()`
#' was called with `notyet = TRUE`, the regions of later cohorts while they are not yet treated,
#' as in [didint()]. Panels of treated regions are ordered from the earliest treated region to the
#' latest. A dotted vertical line marks the first treated period.
#'
#' In the plots of `"conditional2"` and `"integrated2"` both lines are zero in the pre-treatment
#' period. The gap between them is the treated region's ATT in each treated period, as `didint()`
#' estimates it, and a placebo estimate in each period before treatment, which is close to zero
#' if the trends were parallel before treatment.
#'
#' @param x A `didint_plot` object, returned by [didint_plot()].
#' @param plot_type One of the kinds of plot data that `x` holds. By default the conditional
#'   parallel trends if `x` has them, otherwise the first kind that it has.
#'   - `"event"`: the event study, one panel per `ccc` option.
#'   - `"conditional"`: the conditional parallel trends, the mean outcome (adjusted for
#'     covariates) by period (see `facet`).
#'   - `"conditional2"`: the conditional parallel trends as changes since the pre-treatment
#'     period, one panel per treated region and `ccc` option: the change in the treated region's
#'     adjusted mean outcome since the period before its treatment, next to the average change of
#'     its control regions.
#'   - `"integrated"`: the integrated parallel trends of `ccc = "int"`, one panel per treated
#'     region, as changes since the previous period.
#'   - `"integrated2"`: the same as changes since the pre-treatment period.
#' @param treated_regions The treated region(s) to show. By default all of them.
#' @param ccc The `ccc` option(s) to show in an event study or a conditional parallel trends plot.
#'   By default all of those in the data. The integrated parallel trends plots are those of
#'   `"int"`.
#' @param facet For `plot_type = "conditional"`: `"ccc"` draws one panel per `ccc` option with a line
#'   for every region; `"region"` draws one panel per treated region and `ccc` option (a row of
#'   panels per treated region), comparing the treated region with its control regions.
#'   `"conditional2"` is always drawn that way. `ccc` selects the options in both.
#' @param controls In the panels of a treated region (every plot type except `"event"` and
#'   `"conditional"` with `facet = "ccc"`): `"average"` draws one line for the average of the
#'   control regions, `"separate"` a line for each control region.
#' @param weights Whether the average of the control regions weights them by their numbers of
#'   observations (`TRUE`, the default) or equally (`FALSE`). For an event study: whether the
#'   treated regions are weighted by their numbers of observations; the default is the choice
#'   made in `didint_plot()`.
#' @param window A pair `c(first, last)` that limits the horizontal axis: periods relative to
#'   treatment for an event study, period numbers (the `period` column) otherwise.
#' @param groupmin The smallest number of treated regions behind an estimate of an event study
#'   for its confidence interval to be drawn. Intervals that rest on very few regions are too wide
#'   to be of use.
#' @param ncols Number of columns of panels. By default one per `ccc` option when the panels are
#'   those of treated regions under several options, otherwise about the square root of the number
#'   of panels.
#' @param size The size at which the figure will be shown or saved, `c(width, height)` in inches.
#'   A ggplot2 figure takes the size of the device it is drawn on (see [ggplot2::ggsave()]), so
#'   `size` does not set it: its width decides how many dates are labelled, on how many rows the
#'   legend is laid out and how large the title is. By default a width of 7 inches is assumed.
#' @param title Title of the figure; `""` for none.
#' @param theme A ggplot2 theme that replaces the default look.
#' @param ... Not used.
#'
#' @returns A ggplot object, to which other ggplot2 components can be added.
#'
#' @references
#' Karim & Webb (2025). "Good Controls Gone Bad: Difference-in-Differences with Covariates".
#' <https://arxiv.org/abs/2412.14447>
#'
#' @examplesIf requireNamespace("ggplot2", quietly = TRUE)
#' # Simulated data: 12 regions observed for 8 years, of which 4 are treated from 2004 or 2006 on
#' set.seed(1)
#' data <- expand.grid(person = 1:20, region = letters[1:12], year = 2001:2008,
#'                     stringsAsFactors = FALSE)
#' data$x <- rnorm(nrow(data))
#' data$y <- 0.5 * data$x + rnorm(nrow(data))
#' trends <- didint_plot("y", "region", "year", data,
#'                       treated_regions = c("a", "b", "c", "d"),
#'                       treatment_times = c(2004, 2004, 2006, 2006),
#'                       covariates = "x", ccc = c("none", "hom", "int"))
#'
#' # Conditional parallel trends, one panel per ccc option
#' plot(trends)
#'
#' # Event study
#' plot(trends, plot_type = "event")
#'
#' # Integrated parallel trends of two treated regions
#' plot(trends, plot_type = "integrated", treated_regions = c("a", "c"))
#' @export
plot.didint_plot <- function(x,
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
                             ...) {

  if (!requireNamespace("ggplot2", quietly = TRUE)) {
    stop("Drawing the plots needs the package ggplot2. Install it with install.packages(\"ggplot2\"). The plot data ",
         "themselves are the tables of the object (for example x$conditional).", call. = FALSE)
  }
  layout <- plot_layout(x, plot_type = plot_type, treated_regions = treated_regions, ccc = ccc, facet = facet,
                        controls = controls, weights = weights, window = window, groupmin = groupmin, title = title)
  if (!is.null(ncols) && (!is.numeric(ncols) || length(ncols) != 1 || is.na(ncols) || ncols < 1)) {
    stop("'ncols' must be at least 1.", call. = FALSE)
  }
  if (!is.null(size) && (!is.numeric(size) || length(size) != 2 || anyNA(size) || any(size <= 0))) {
    stop("'size' must be a pair of positive numbers c(width, height), in inches.", call. = FALSE)
  }
  draw_layout(layout, ncols, size, if (is.null(theme)) didint_theme() else theme)
}


###########################################################################################
# Section 2: Colours and theme                                                            #
###########################################################################################

# Colours of the lines that are told apart by colour (treated regions, estimates), in a fixed
# order; of the event study estimates and their confidence band; of the control regions' lines
# and of their average; of the vertical line at the first treated period; and of text, axes
# and grid
SERIES_COLORS <- c("#2a78d6", "#eb6834", "#1baf7a", "#eda100", "#e87ba4", "#008300", "#6250d6", "#e34948",
                   "#8c5a2b", "#12a5c9", "#9a9c00", "#a23b8f", "#0d366b", "#7ac74f", "#7b1f1f", "#00695c")
SERIES_LINETYPES <- c("solid", "dashed", "dotdash")
ESTIMATE_COLOR <- "black"
ESTIMATE_BAND_COLOR <- "steelblue"
CONTROL_COLOR <- "grey75"
CONTROL_MEAN_COLOR <- "grey30"
TREATMENT_LINE_COLOR <- "black"
TEXT_COLOR <- "black"
SECONDARY_TEXT_COLOR <- "grey30"
AXIS_COLOR <- "grey20"
GRID_COLOR <- "grey92"
STRIP_COLOR <- "grey85"

# Widths of the lines (treated regions, estimates and averages; single regions; control
# regions; the reference lines) and of the bar of a single confidence interval, and the size
# of the markers
LINE_WIDTH <- 0.9
REGION_LINE_WIDTH <- 0.7
CONTROL_LINE_WIDTH <- 0.4
TREATMENT_LINE_WIDTH <- 0.7
INTERVAL_BAR_WIDTH <- 3.5
MARKER_SIZE <- 2.3

# The colour of the coloured line number `index`, and its line type: when there are more
# lines than colours, the colours are used again with another type
series_color <- function(index) SERIES_COLORS[(index - 1) %% length(SERIES_COLORS) + 1]
series_linetype <- function(index) {
  SERIES_LINETYPES[((index - 1) %/% length(SERIES_COLORS)) %% length(SERIES_LINETYPES) + 1]
}

didint_theme <- function() {

  # The default look, that of the plots of didintrjl: white panels with a dark frame and light
  # horizontal grid lines, and a grey strip with the title in bold above each panel
  element_text <- ggplot2::element_text
  element_line <- ggplot2::element_line
  element_rect <- ggplot2::element_rect
  ggplot2::theme_bw(base_size = 12) +
    ggplot2::theme(
      text = element_text(colour = TEXT_COLOR),
      plot.title.position = "panel",
      panel.grid.major.y = element_line(colour = GRID_COLOR, linewidth = 0.5),
      panel.grid.major.x = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      panel.border = element_rect(colour = AXIS_COLOR, fill = NA, linewidth = 0.5),
      panel.spacing = ggplot2::unit(9, "pt"),
      axis.ticks = element_line(colour = AXIS_COLOR, linewidth = 0.5),
      axis.text = element_text(colour = SECONDARY_TEXT_COLOR, size = 10),
      axis.title.x = element_text(margin = ggplot2::margin(t = 7)),
      axis.title.y = element_text(margin = ggplot2::margin(r = 7)),
      strip.background = element_rect(fill = STRIP_COLOR, colour = AXIS_COLOR, linewidth = 0.5),
      strip.text = element_text(face = "bold", size = 9, colour = TEXT_COLOR),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      legend.title = element_text(size = 10, face = "bold"),
      legend.key = ggplot2::element_blank(),
      legend.key.width = ggplot2::unit(24, "pt"),
      legend.key.height = ggplot2::unit(14, "pt"),
      legend.margin = ggplot2::margin(0, 0, 0, 0))
}


###########################################################################################
# Section 3: Drawing a layout: panels, lines, reference lines and legend                  #
###########################################################################################

# Lines with at most this many points are drawn with markers
MAX_POINTS_WITH_MARKERS <- 30

# Size of the title (in points), and the width of a character of it relative to that size
# (an estimate for the bold font, used to make the title fit the figure)
TITLE_FONTSIZE <- 13
TITLE_CHARACTER_WIDTH <- 0.6

# A legend with more entries than this is not drawn, and the number of entries on a row of it
MAX_LEGEND_ENTRIES <- 40
LEGEND_ENTRIES_PER_ROW <- 7

# Estimated width (in points) of an entry of the legend: its mark and gaps, and each
# character of its label
LEGEND_MARK_WIDTH <- 40
LEGEND_CHARACTER_WIDTH <- 5.2

# Width of the figure (in inches) when `size` is not given: that of R's default device
DEFAULT_WIDTH <- 7

draw_layout <- function(layout, ncols, size, theme) {

  # The figure: a title (with a second line under it), a grid of panels that share their axes
  # (one panel per element of `layout$panels`, filled row by row), the axis labels and a legend
  # below the panels
  n_panels <- length(layout$panels)
  if (is.null(ncols)) {
    ncols <- if (!is.null(layout$ncols)) layout$ncols else if (n_panels <= 3) n_panels else ceiling(sqrt(n_panels))
  }
  ncols <- min(as.integer(ncols), n_panels)
  width <- 72 * (if (is.null(size)) DEFAULT_WIDTH else size[1])
  panel_width <- (width - 50) / ncols
  with_markers <- draws_markers(layout)

  # The legend has as many rows as its entries need to fit the width of the figure, and a
  # title that is too long for the figure is drawn smaller
  legend <- legend_contents(layout, with_markers)
  has_legend <- nrow(legend) >= 2 && nrow(legend) <= MAX_LEGEND_ENTRIES
  legend_rows <- legend_rows_for(legend$label, layout$legend_title, width - 30)
  title_width <- TITLE_CHARACTER_WIDTH * TITLE_FONTSIZE * nchar(layout$title)
  title_fontsize <- if (title_width <= width - 45) TITLE_FONTSIZE else max(7, TITLE_FONTSIZE * (width - 45) / title_width)

  # The lines are told apart by the entry of the legend that they belong to (their label)
  color <- structure(legend$color, names = legend$label)
  linetype <- structure(legend$linetype, names = legend$label)
  shape <- structure(legend$shape, names = legend$label)
  fill <- structure(legend$fill, names = legend$label)
  guide <- if (has_legend) ggplot2::guide_legend(nrow = legend_rows) else "none"
  manual <- function(scale, values, ...) {
    scale(name = if (layout$legend_title == "") NULL else layout$legend_title, values = values, breaks = legend$label,
          limits = legend$label, guide = guide, ...)
  }

  panel_titles <- vapply(layout$panels, wrap_panel_title, "", width = panel_width, USE.NAMES = FALSE)
  names(panel_titles) <- seq_len(n_panels)
  none_if_empty <- function(text) if (text == "") NULL else text
  ggplot2::ggplot() +
    drawing_layers(layout, with_markers) +
    legend_layer(legend) +
    ggplot2::facet_wrap("panel", ncol = ncols, labeller = ggplot2::as_labeller(panel_titles)) +
    axis_ticks(layout, panel_width) +
    manual(ggplot2::scale_colour_manual, color) +
    manual(ggplot2::scale_linetype_manual, linetype) +
    manual(ggplot2::scale_shape_manual, shape, na.translate = FALSE) +
    manual(ggplot2::scale_fill_manual, fill, na.value = NA) +
    ggplot2::labs(title = none_if_empty(layout$title), subtitle = none_if_empty(layout$subtitle), x = layout$xlabel,
                  y = layout$ylabel) +
    theme +
    # the title and the line under it, centred above the panels
    ggplot2::theme(plot.title = ggplot2::element_text(hjust = 0.5, face = "bold", size = title_fontsize),
                   plot.subtitle = ggplot2::element_text(hjust = 0.5, size = 10, colour = SECONDARY_TEXT_COLOR))
}

wrap_panel_title <- function(title, width) {

  # The title of a panel, on as many lines as it needs in a panel of that width (in points);
  # a title that does not fit on one line is first split before the ccc option
  characters <- max(8, floor(width / 4.8))
  if (nchar(title) > characters) {
    title <- strsplit(title, " (?=\\(?ccc = )", perl = TRUE)[[1]]
  }
  paste(strwrap(title, width = characters + 1), collapse = "\n")
}

legend_rows_for <- function(labels, title, width) {

  # The number of rows of the legend: the smallest number, with at most
  # LEGEND_ENTRIES_PER_ROW entries on a row, for which the legend is estimated to fit in
  # `width`. The entries fill the legend column by column.
  entry_width <- LEGEND_MARK_WIDTH + LEGEND_CHARACTER_WIDTH * nchar(labels)
  n <- length(labels)
  for (rows in seq_len(n)) {
    column <- (seq_len(n) - 1) %/% rows
    if (n <= rows * LEGEND_ENTRIES_PER_ROW &&
        sum(tapply(entry_width, column, max)) + LEGEND_CHARACTER_WIDTH * nchar(title) <= width) {
      return(rows)
    }
  }
  max(n, 1)
}

draws_markers <- function(layout) {

  # Markers are drawn on the lines of estimates, and on those of a treated region and of the
  # average control region when a panel compares the two, unless the lines have many points
  marked <- layout$series[layout$series$role %in% c("estimate", "treated", "control_mean"), ]
  if (nrow(marked) == 0) {
    return(FALSE)
  }
  points <- table(marked$group, marked$panel)
  max(colSums(points > 0)) <= 2 && max(points) <= MAX_POINTS_WITH_MARKERS
}

drawing_layers <- function(layout, with_markers) {

  # The layers of the plot, from back to front: the reference lines, the control regions,
  # their average, then the treated regions or the estimates. None of them has an entry in the
  # legend (see legend_layer).
  .data <- ggplot2::.data
  series <- layout$series
  series$line <- paste(series$panel, series$group)
  aes_line <- ggplot2::aes(x = .data$x, y = .data$y, group = .data$line, colour = .data$label, linetype = .data$label)
  aes_point <- ggplot2::aes(x = .data$x, y = .data$y, colour = .data$label)
  lines_of <- function(rows, ...) {
    if (nrow(rows) > 0) ggplot2::geom_line(aes_line, data = rows, show.legend = FALSE, ...)
  }
  points_of <- function(rows, ...) {
    if (nrow(rows) > 0) ggplot2::geom_point(aes_point, data = rows, show.legend = FALSE, ...)
  }

  layers <- list()
  if (nrow(layout$vlines) > 0) {
    layers <- list(ggplot2::geom_vline(ggplot2::aes(xintercept = .data$x), data = layout$vlines, linetype = "dotted",
                                       colour = TREATMENT_LINE_COLOR, linewidth = TREATMENT_LINE_WIDTH))
  }
  for (role in c("control", "region", "control_mean", "estimate", "treated")) {
    rows <- series[series$role == role, ]
    layers <- c(layers, if (role == "control") {
      list(lines_of(rows, linewidth = CONTROL_LINE_WIDTH, alpha = 0.8))
    } else if (role == "region") {
      list(lines_of(rows, linewidth = REGION_LINE_WIDTH, alpha = 0.85))
    } else if (role == "estimate" && nrow(rows) > 0) {
      # An estimate with its confidence interval, a black line in a light band, and a square
      # instead of a circle where there is no interval
      has_interval <- !is.na(rows$lower) & !is.na(rows$upper)
      c(confidence_band(rows, has_interval),
        list(lines_of(rows, linewidth = LINE_WIDTH), points_of(rows[has_interval, ], size = MARKER_SIZE, shape = 16),
             points_of(rows[!has_interval, ], size = MARKER_SIZE, shape = 15)))
    } else {
      list(lines_of(rows, linewidth = LINE_WIDTH), if (with_markers) points_of(rows, size = MARKER_SIZE, shape = 16))
    })
  }
  layers[!vapply(layers, is.null, TRUE)]
}

confidence_band <- function(rows, has_interval) {

  # The confidence intervals: a band over each run of periods that have an interval (a bar
  # for a single period, which a band cannot show)
  .data <- ggplot2::.data
  previous <- c(FALSE, has_interval[-length(has_interval)] & rows$panel[-1] == rows$panel[-nrow(rows)])
  rows$run <- cumsum(has_interval & !previous)
  rows <- rows[has_interval, ]
  single <- rows$run %in% as.integer(names(which(table(rows$run) == 1)))
  aes_band <- ggplot2::aes(x = .data$x, ymin = .data$lower, ymax = .data$upper, group = .data$run)
  list(if (any(!single)) ggplot2::geom_ribbon(aes_band, data = rows[!single, ], fill = ESTIMATE_BAND_COLOR, alpha = 0.2),
       if (any(single)) ggplot2::geom_linerange(aes_band, data = rows[single, ], colour = ESTIMATE_BAND_COLOR, alpha = 0.2,
                                                linewidth = INTERVAL_BAR_WIDTH))
}

legend_contents <- function(layout, with_markers) {

  # The entries of the legend, one row each: one per label of the lines, the coloured lines
  # first (in the order of their colours), then the average of the control regions, then the
  # control regions; then the other marks (confidence band, estimates without an interval,
  # vertical reference lines). An entry has a line unless its line type is "blank", a marker
  # unless its shape is NA, and a filled box unless its fill is NA.
  order_of <- c(estimate = 1, treated = 1, region = 1, control_mean = 2, control = 3)
  lines <- unique(layout$series[c("label", "role", "color")])
  lines <- lines[order(order_of[lines$role], lines$color), ]
  lines <- lines[!duplicated(lines$label), ]
  role <- lines$role
  colored <- role %in% c("treated", "region")
  color <- c(estimate = ESTIMATE_COLOR, treated = NA, region = NA, control_mean = CONTROL_MEAN_COLOR,
             control = CONTROL_COLOR)[role]
  color[colored] <- series_color(lines$color[colored])
  linetype <- rep("solid", nrow(lines))
  linetype[role == "treated"] <- series_linetype(lines$color[role == "treated"])
  has_marker <- role == "estimate" | (with_markers & role %in% c("treated", "control_mean"))

  extras <- layout$legend_extras
  kind <- names(extras)
  data.frame(label = c(lines$label, unname(extras)),
             color = c(unname(color), ifelse(kind == "no_interval", ESTIMATE_COLOR, TREATMENT_LINE_COLOR)),
             linetype = c(linetype, ifelse(kind == "vline", "dotted", "blank")),
             shape = c(ifelse(has_marker, 16, NA), ifelse(kind == "no_interval", 15, NA)),
             fill = c(rep(NA_character_, nrow(lines)), ifelse(kind == "band", ESTIMATE_BAND_COLOR, NA)),
             stringsAsFactors = FALSE)
}

legend_layer <- function(legend) {

  # A layer that draws nothing in the panels and has every entry of the legend, so that the
  # lines and the other marks share one legend
  .data <- ggplot2::.data
  entries <- data.frame(label = legend$label, panel = 1, x = NA_real_, y = NA_real_)
  ggplot2::geom_pointrange(
    ggplot2::aes(x = .data$x, y = .data$y, ymin = .data$y, ymax = .data$y, colour = .data$label, linetype = .data$label,
                 shape = .data$label, fill = .data$label),
    data = entries, na.rm = TRUE, show.legend = TRUE, key_glyph = draw_legend_key)
}

draw_legend_key <- function(data, params, size) {

  # The mark of an entry of the legend: a box, a line and a marker, those that it has
  grobs <- list()
  if (!is.null(data$fill) && !is.na(data$fill)) {
    grobs <- list(grid::rectGrob(height = 0.8, gp = grid::gpar(fill = grDevices::adjustcolor(data$fill, 0.2), col = NA)))
  }
  if (!is.null(data$linetype) && !(data$linetype %in% c("blank", 0))) {
    grobs <- c(grobs, list(grid::segmentsGrob(0.05, 0.5, 0.95, 0.5,
                                              gp = grid::gpar(col = data$colour, lty = data$linetype, lineend = "butt",
                                                              lwd = LINE_WIDTH * ggplot2::.pt))))
  }
  if (!is.null(data$shape) && !is.na(data$shape)) {
    grobs <- c(grobs, list(grid::pointsGrob(0.5, 0.5, pch = data$shape, gp = grid::gpar(col = data$colour, fontsize = 8))))
  }
  do.call(grid::grobTree, grobs)
}


###########################################################################################
# Section 4: Axis ticks                                                                   #
###########################################################################################

# The smallest distance (in points) between the ticks of successive periods
PERIOD_TICK_SPACING <- 5

axis_ticks <- function(layout, panel_width) {

  # The horizontal axis, with labels that fit in a panel of the given width (in points), and a
  # tick at every period if they are not too close together
  ticks <- tick_positions(layout, panel_width)
  periods <- if (is.null(layout$xticks)) seq(ceiling(min(layout$series$x)), floor(max(layout$series$x))) else layout$xticks$periods
  every_period <- length(periods) <= panel_width / PERIOD_TICK_SPACING
  if (every_period) {
    ticks <- list(positions = periods, labels = ifelse(periods %in% ticks$positions, ticks$labels[match(periods, ticks$positions)], ""))
  }
  ggplot2::scale_x_continuous(breaks = ticks$positions, labels = ticks$labels,
                              # (this check drops every label if the first one is empty)
                              guide = ggplot2::guide_axis(check.overlap = !every_period))
}

tick_positions <- function(layout, panel_width) {

  # For a period axis: the labels of the dates, at every k-th period. For an event study:
  # whole numbers of periods, at multiples of a round step.
  if (!is.null(layout$xticks)) {
    positions <- layout$xticks$periods
    labels <- layout$xticks$labels
    label_width <- 6.2 * (max(nchar(labels)) + 2)
    step <- max(1, ceiling(length(positions) / max(2, floor(panel_width / label_width))))
    keep <- seq(1, length(positions), by = step)
    return(list(positions = positions[keep], labels = labels[keep]))
  }
  range_x <- range(layout$series$x)
  max_ticks <- max(2, floor(panel_width / 30))
  steps <- c(1, 2, 5, 10, 20, 50, 100, 200, 500, 1000, 1e9)
  step <- steps[diff(range_x) / steps + 1 <= max_ticks][1]
  multiples <- seq(ceiling(range_x[1] / step), length.out = max(0, floor(range_x[2] / step) - ceiling(range_x[1] / step) + 1))
  list(positions = multiples * step, labels = as.character(multiples * step))
}
