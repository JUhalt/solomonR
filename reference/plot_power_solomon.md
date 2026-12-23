# Power curves for a Solomon design

**\[stable\]** Draws power against sample size for each Solomon
estimand, so the effect of cell size, effect size, pretest-posttest
correlation, and sensitization on a planned study can be seen rather
than read from a table. A horizontal line marks the target power, and
each curve is annotated with the design
[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
returns for that target.

## Usage

``` r
plot_power_solomon(
  n = seq(10, 150, by = 10),
  delta = 0.3,
  sens = 0,
  rho = 0.5,
  sigma = 1,
  alpha = 0.05,
  estimand = c("ate", "sensitization", "pretested", "unpretested"),
  allocation = c(1, 1, 1, 1),
  target = 0.8,
  method = c("analytic", "simulation"),
  sims = 500,
  seed = NULL
)
```

## Arguments

- n:

  Sizes of the smallest cell to plot, at least two whole numbers. Other
  cells follow `allocation`.

- delta, sens, rho:

  Treatment effect among unpretested participants, sensitization, and
  pretest-posttest correlation, as in
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md).
  At most one of them may have more than one value; that one is shown by
  color, line type, and the shape of the points. Curves with the same
  power lie on top of each other, and the caption says so. `rho` must be
  strictly between -1 and 1: at either limit the pretest predicts the
  posttest exactly, and the power for the pretested groups is not
  defined.

- sigma:

  Posttest residual standard deviation in all cells.

- alpha:

  Two-sided significance level. Default is 0.05.

- estimand:

  Estimands to plot: any of `"ate"`, `"sensitization"`, `"pretested"`,
  and `"unpretested"`.

- allocation:

  Relative cell sizes for `n1` to `n4`, as in
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md).

- target:

  Target power marked on the figure. Default is 0.80. Use `NULL` to omit
  the target line and the planned designs.

- method:

  `"analytic"` (default) or `"simulation"`, for the curves and the
  planned designs.

- sims:

  Replications per point when `method = "simulation"`.

- seed:

  Optional seed for `method = "simulation"`.

## Value

A ggplot object.

## Details

Curves use the normal-theory power calculations validated for
[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
by default, and are drawn through every whole number of participants (or
200 of them, for a wider range), with points at the sizes in `n`. They
start at the smallest planned design when it is smaller than every size
in `n`. With `method = "simulation"`, each point is the rejection rate
of the package's own GLM test from
[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md),
shown with a band of two Monte Carlo standard errors, and the lines join
the points.

The crosses come from
[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
with the same method as the curves, and for simulated curves with the
same `sims` and `seed`. No design larger than the largest size in `n` is
considered. With one curve in each panel, the caption names the
estimands whose target is not reached by then; with several, it says
what a curve without a cross means. A cross on a simulated curve can lie
a little off the straight line between two points, and stands to the
left of the curve when the planned design is smaller than every size in
`n`. The search of
[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
starts at the design that normal theory gives and considers none
smaller, so a simulated curve can reach the target at a size below its
cross, or without any design planned within the sizes plotted. The
caption says so in the second case.

Power differs sharply between estimands: the sensitization contrast has
four times the sampling variance of the average treatment effect, so its
curve rises far more slowly. The figure is faceted by estimand to keep
that difference visible.

**True effects of 0.** When the true effect of an estimand is 0, as that
of the sensitization contrast is with the default `sens = 0`, the rate
of significant results is not power but the Type I error rate of the
test, whatever the sample size. The panel says so, and no design is
planned for it. To see the power for sensitization, give `sens` the
smallest value that would matter. Effects of less than 1e-8 of `sigma`
count as 0: only rounding leaves them, as in `seq(-0.3, 0.3, by = 0.1)`.

The subtitle gives the planning values, with `delta` and `sens` also in
posttest standard deviations (divided by `sigma`) unless `sigma` is 1,
when the two are the same. Of three or more values it gives the smallest
and the largest, and the key gives them all. The alternative text of the
figure
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html))
gives the power at the smallest and the largest size, and the planned
size, for every curve.

**Size of the figure.** The figure is laid out to be drawn at least 7
inches wide and 4.5 inches high, as in the vignettes. Draw it 5 inches
high or more when it has several curves in each panel or simulated
curves: the key and the longer caption take height from the panels.

## See also

[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md),
[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)

## Examples

``` r
plot_power_solomon(n = seq(10, 200, by = 10), delta = 0.4, sens = 0.2)

plot_power_solomon(n = seq(10, 200, by = 10), delta = 0.4, rho = c(0, 0.5, 0.8),
                   estimand = c("ate", "pretested"))

```
