# Plot permutation distribution for a Solomon contrast

**\[stable\]** Draws the permutation distribution of the test statistic.
The test is two-sided, so dashed lines mark both plus and minus the
observed statistic, and the bars of both tails are filled: the filled
bars hold exactly the statistics the p-value counts. The subtitle
reports the same p-value as
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
to three decimals without the leading zero, or as "p \< .001", and says
whether it came from every possible allocation or from sampled
permutations; when every allocation was used, it also gives the smallest
p-value the design can reach.

## Usage

``` r
plot_perm(perm)
```

## Arguments

- perm:

  An object returned by `perm_solomon(..., return_dist = TRUE)`.

## Value

A ggplot object

## Details

**The filled bars.** A statistic counts toward the p-value when it is at
least as extreme as the observed one in either direction, ties included,
by the rule of
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
(Phipson & Smyth, 2010), and each statistic is filled by that rule. The
bars are centered on zero and, when the observed statistic is not close
to zero, their widths are chosen so that plus and minus the observed
statistic are bar edges; otherwise the bar at zero is split into the
part that counts and the part that does not. The caption gives the
numbers behind the p-value: b / M when every allocation was used, and
(b + 1) / (m + 1) otherwise. It says so when no statistic counts and no
bar is dark.

**The p-value** is the object's `p_perm`. An object without it is
recounted from `z_perm` by the rule of
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
with the tie window and the unit's floor that the object records
(`tie_tolerance` and `tie_scale`), over the entries that are not `NA`
(permutations left out). An object saved by solomonR 0.8.2 or earlier
records neither and is recounted as `plot_perm()` recounted it then:
with a window of a relative 1e-10 and, for the difference statistic, the
largest permuted difference as the unit, with no floor.

**The smallest attainable p-value** is the share of allocations tied
with the most extreme one. With few clusters it can be above .05, and
then no result of the study could be significant at that level.

**Infinite statistics** (an emptied or constant arm, or separation; at
the cluster level, constant arms) count in the p-value but have no place
on the axis. They are drawn as one bar to the right of the axis, off its
scale, labeled with their number; the sign of an infinite statistic is
not recorded. The caption says how many there are, and whether the
observed statistic is infinite, in which case no line marks it and only
the infinite statistics count.

**The scale.** The x axis names the statistic: the contrast divided by
its standard error, or, for `statistic = "difference"`, the contrast
itself and its scale, such as outcome units or log odds ratios. An
object saved by an earlier version of solomonR does not record the
scale, and its axis says "scale of the fit". A contrast is given with as
many decimals as show three significant digits of the largest one in the
figure, and at least two; above six decimals it is given as in 2.66e-05.

**Pretest x Treatment** is adjusted for the pretest unless the fit chose
`sensitization_contrast = "unadjusted"` (see
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).
The caption and the alternative text then say so.

The alternative text of the figure
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html))
gives the observed statistic, the counts, and the p-value.

## References

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero: Calculating exact p-values when permutations are randomly drawn.
*Statistical Applications in Genetics and Molecular Biology, 9*(1),
Article 39. https://doi.org/10.2202/1544-6115.1585

## Examples

``` r
fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
perm <- perm_solomon(fit, reps = 199, seed = 1, return_dist = TRUE)
plot_perm(perm)
```
