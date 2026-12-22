#' Plot Solomon posttest cell means in base graphics (deprecated)
#'
#' `r lifecycle::badge("deprecated")`
#' `plot_solomon()` is replaced by [plot_solomon_means()], which draws the
#' same means and intervals with ggplot2, as every other plot in the package
#' does. `plot_solomon()` still works, with a deprecation warning, and still
#' draws in base graphics and returns the cell summaries invisibly.
#'
#' `plot_solomon()` draws the four-group design only. For a design with
#' several treatments, use [plot_solomon_means()] with `control`. Its table
#' holds the same means and n as [plot_solomon_means()] draws.
#'
#' The pretested groups are drawn on the left and the unpretested groups on
#' the right, each labeled by its own codes: `"Pre"` or `"Un"` from
#' `pretested`, and `"C"` or `"T"` from `treat`. Before solomonR 0.9.0 the
#' labels were set in a fixed order over cells sorted by their codes,
#' unpretested first, so that `"Pre"` stood over the unpretested groups, and
#' `"C"` over whichever condition sorted first (issue #198).
#'
#' A row with a missing `y`, `treat`, or `pretested` is left out, as in
#' [plot_solomon_means()]; before solomonR 0.9.0 such a row stopped the
#' figure with an error.
#'
#' @param y Numeric vector of posttest scores.
#' @param treat Treatment indicator coded 0 = control and 1 = treatment (or
#'   logical). Other codings, such as 1/2 or condition labels, are refused,
#'   as [plot_solomon_means()] refuses them without `control`.
#' @param pretested Pretest indicator coded 0 = not pretested and 1 =
#'   pretested (or logical).
#' @return Invisibly, a data frame with one row for each cell, in the columns
#'   `pretested`, `treat`, `n`, `mean`, `sd`, `se`, the limits `lo` and `hi`
#'   of the 95% interval, and `x`, the position of the cell on the axis
#'   (1 and 2 for the pretested control and treatment, 4 and 5 for the
#'   unpretested). The rows are sorted by `pretested` and then `treat`. It
#'   is a tibble grouped by `pretested`, as dplyr groups one; it is made with
#'   dplyr where dplyr is installed and with base R and tibble where it is
#'   not. Without dplyr's methods, `as.data.frame()` keeps its `groups`
#'   attribute, and taking rows of the table or changing its `pretested`
#'   column does not update its groups, so a table changed in that way gives
#'   wrong groups if it is later used with dplyr.
#' @examples
#' # Use plot_solomon_means() instead:
#' plot_solomon_means(y_post, treat, pretested, data = solomon_example)
#' @export
plot_solomon <- function(y, treat, pretested) {
  lifecycle::deprecate_warn("0.8.0", "plot_solomon()", "plot_solomon_means()")
  n_conditions <- length(unique(stats::na.omit(as.vector(treat))))
  if (n_conditions > 2L) {
    stop(structure(
      class = c("solomonR_ngroup_unsupported", "error", "condition"),
      list(
        message = paste0(
          "`plot_solomon()` draws a Solomon four-group design: one treatment ",
          "and a control. `treat` has ", n_conditions, " conditions. Use ",
          "`plot_solomon_means(y_post, treat, pretested, control = )` for ",
          "designs with several treatments."
        ),
        call = NULL
      )
    ))
  }
  # The indicators are checked as plot_solomon_means() checks them, so that
  # each cell is placed and labelled by its 0/1 codes, not by the order in
  # which its values sort (W1 and W2 of issue #198).
  treat <- .solomon_indicator(treat, "treat")
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(y = y, treat = treat, pretested = pretested)
  # The participants come from .solomon_participants(), as those of the other
  # figures of the data do, so that the counts and means agree (row U1 of
  # issue #198). A missing score or code leaves the row out; it gave a mean
  # of NA, which stopped plot() on its axis limits, or a cell of NA (row B2).
  people <- .solomon_participants(list(k = 1L, treat = treat), pretested, y)
  kept <- people$rows[people$rows$analyzed, , drop = FALSE]
  code <- function(x) factor(x[kept$cell], levels = c(0L, 1L))
  df <- data.frame(y = kept$y, treat = code(people$cells$treat),
                   pretested = code(people$cells$pretested))
  # Where dplyr, a suggested package since #84, is installed, the cells are
  # made with it, as before, and its methods keep the groups of the table
  # up to date when the user changes it. Elsewhere, the helpers of
  # R/solomon_tables.R make the same table with base R and tibble.
  with_dplyr <- .has_dplyr()
  agg <- if (with_dplyr) {
    dplyr::summarise(dplyr::group_by(df, pretested, treat),
                     n=dplyr::n(), mean=mean(y), sd=stats::sd(y))
  } else {
    .cell_summaries(df)
  }
  agg$se <- agg$sd / sqrt(agg$n)
  crit <- stats::qt(0.975, df = agg$n - 1)
  agg$lo <- agg$mean - crit * agg$se
  agg$hi <- agg$mean + crit * agg$se
  # base R plot to avoid extra deps
  op <- graphics::par(mar = c(4, 4, 1, 1))
  on.exit(graphics::par(op))
  ord <- with(agg, order(pretested, treat))
  agg <- agg[ord,]
  # The rows, sorted by their 0/1 codes, are the unpretested control and
  # treatment, then the pretested control and treatment. The pretested groups
  # are drawn on the left, as in plot_solomon_means(), with a gap between the
  # pretest conditions.
  xpos <- c(4, 5, 1, 2)
  # Not `agg$x <- xpos` without dplyr: .set_cell_positions() keeps the error
  # of a missing or an extra cell, call included, as dplyr's method gave it.
  if (with_dplyr) agg$x <- xpos else agg <- .set_cell_positions(agg, xpos)
  # No default x axis: its numbers 1 to 5 were printed over the labels, as
  # in "Pr1:C" (issue #198).
  graphics::plot(NA, xlim=c(.5,5.5), ylim=range(c(agg$lo, agg$hi)), xaxt = "n",
       xlab="Group (Pretested vs Unpretested; Control vs Treat)", ylab="Posttest means, 95% t intervals of each mean")
  graphics::segments(agg$x, agg$lo, agg$x, agg$hi)
  graphics::points(agg$x, agg$mean, pch=19)
  # Each cell's label comes from its own row.
  labels <- paste0(ifelse(agg$pretested == "1", "Pre", "Un"), ":",
                   ifelse(agg$treat == "1", "T", "C"))
  graphics::axis(1, at = agg$x, labels = labels)
  invisible(if (with_dplyr) agg else .group_by_pretested(agg))
}
