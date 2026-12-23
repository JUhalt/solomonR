# Plot Solomon posttest cell means in base graphics (deprecated)

**\[deprecated\]** `plot_solomon()` is replaced by
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md),
which draws the same means and intervals with ggplot2, as every other
plot in the package does. `plot_solomon()` still works, with a
deprecation warning, and still draws in base graphics and returns the
cell summaries invisibly.

## Usage

``` r
plot_solomon(y, treat, pretested)
```

## Arguments

- y:

  Numeric vector of posttest scores.

- treat:

  Treatment indicator coded 0 = control and 1 = treatment (or logical).
  Other codings, such as 1/2 or condition labels, are refused, as
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  refuses them without `control`.

- pretested:

  Pretest indicator coded 0 = not pretested and 1 = pretested (or
  logical).

## Value

Invisibly, a data frame with one row for each cell, in the columns
`pretested`, `treat`, `n`, `mean`, `sd`, `se`, the limits `lo` and `hi`
of the 95% interval, and `x`, the position of the cell on the axis (1
and 2 for the pretested control and treatment, 4 and 5 for the
unpretested). The rows are sorted by `pretested` and then `treat`. It is
a tibble grouped by `pretested`, as dplyr groups one; it is made with
dplyr where dplyr is installed and with base R and tibble where it is
not. Without dplyr's methods,
[`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) keeps its
`groups` attribute, and taking rows of the table or changing its
`pretested` column does not update its groups, so a table changed in
that way gives wrong groups if it is later used with dplyr.

## Details

`plot_solomon()` draws the four-group design only. For a design with
several treatments, use
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
with `control`. Its table holds the same means and n as
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
draws.

The pretested groups are drawn on the left and the unpretested groups on
the right, each labeled by its own codes: `"Pre"` or `"Un"` from
`pretested`, and `"C"` or `"T"` from `treat`. Before solomonR 0.9.0 the
labels were set in a fixed order over cells sorted by their codes,
unpretested first, so that `"Pre"` stood over the unpretested groups,
and `"C"` over whichever condition sorted first (issue \#198).

A row with a missing `y`, `treat`, or `pretested` is left out, as in
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md);
before solomonR 0.9.0 such a row stopped the figure with an error.

## Examples

``` r
# Use plot_solomon_means() instead:
plot_solomon_means(y_post, treat, pretested, data = solomon_example)
```
