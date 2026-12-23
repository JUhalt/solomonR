# Plot a tipping-point analysis

**\[experimental\]** Plots the pooled estimate of a Solomon contrast,
with its confidence interval, against the offset added to the imputed
posttests, from
[`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md).
Dashed lines mark the offsets at which the conclusion changes, and a
dotted line marks offset 0, where the posttests are assumed to be
missing at random (MAR). The upper axis gives the offsets in pooled
within-group standard deviations of the observed posttests.

## Usage

``` r
plot_tipping_point(tipping)
```

## Arguments

- tipping:

  A result from
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md).

## Value

A ggplot object.

## Details

**Where the dashed lines stand.** `tipping$tipping` is the first offset
*tried* at which the conclusion differs from the one under MAR, so the
change itself lies between that offset and the one tried before it. The
conclusion changes where a confidence limit reaches 0, and the dashed
line stands where that limit does, by linear interpolation between those
two offsets. The caption names the two offsets and the interpolated
value. When the estimate is significant at both offsets with opposite
signs, both limits reach 0 between them; each has a dashed line, and the
caption says that the conclusion reverses.

**Where the label "MAR" stands.** Beside the dotted line, on the side
with more offsets, unless a dashed line there is so near that it would
run through the label. With a dashed line that near on both sides there
is no room for the label, and only the caption says what the dotted line
is.

**Why a straight line.** Every offset uses the same imputation draws, so
the completed posttests of imputation *k* are \\y_k + \delta v\\, where
*v* is 1 for an imputed posttest of a shifted group and 0 otherwise.
Each contrast is a linear function of the posttests, so each estimate,
and their mean, is exactly linear in the offset \\\delta\\. The
confidence limits are not. The slope is the same in every imputation, so
the between-imputation variance does not depend on the offset, but the
within-imputation variance is a quadratic function of it, and the
degrees of freedom change with both. The interpolated crossing is
therefore an approximation, better the closer the offsets tried are to
each other. In 40 simulated data sets it was within 0.001 standard
deviations of the exact crossing with offsets 0.1 standard deviations
apart, the default spacing, and within 0.01 with offsets 0.5 apart. In
20 more data sets each, the error was at most 0.004 with offsets 1
standard deviation apart and 0.023 with offsets 2 apart, reversals
included.

**Monte Carlo error.** The crossing also carries the error of a finite
number of imputations, which is often larger (see
[`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md),
"Common random numbers").

The alternative text of the figure
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html))
gives the estimate, its interval, and its p-value under MAR, the
estimates at the first and last offsets, and the offsets at which the
conclusion changes.

## See also

[`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)

## Examples

``` r
d <- solomon_example
set.seed(82)
d$y_post[sample(nrow(d), 20)] <- NA
tp <- tipping_point_solomon(y_post, treat, pretested, y_pre, groups = "treatment",
                            deltas = seq(-10, 10, by = 2.5), m = 10, seed = 1, data = d)
plot_tipping_point(tp)
```
