# Plot Solomon posttest cell means

**\[stable\]** Displays the posttest mean of each of the four Solomon
groups with its confidence interval, with the pretested and unpretested
groups side by side. Intervals use the t distribution with n - 1 degrees
of freedom within each group. For the model-adjusted means behind the
sensitization contrast, see
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md);
for pretest-to-posttest change, see
[`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md).

## Usage

``` r
plot_solomon_means(
  y_post,
  treat,
  pretested,
  conf_level = 0.95,
  control = NULL,
  data = NULL
)
```

## Arguments

- y_post:

  Numeric posttest scores, or a 0/1 (or logical) outcome.

- treat:

  Treatment indicator coded 0 = control and 1 = treatment; or, for a
  design with several treatments, a factor or character vector of
  conditions, with the control named by `control`.

- pretested:

  Pretest indicator coded 0 = not pretested and 1 = pretested.

- conf_level:

  Confidence level for the intervals. Default is 0.95.

- control:

  The control condition, when `treat` is a factor or character vector.
  With two conditions the figure is the same as with a 0/1 `treat`.

- data:

  Optional data frame. When supplied, the other data arguments are
  looked up in it first, as bare column names (`y_post = post`) or as
  strings (`y_post = "post"`).

## Value

A ggplot object. Its `data` element holds the group summaries: `n`,
`mean`, `sd`, `se`, and the interval limits `lo` and `hi` (for a 0/1
outcome, `mean` is the proportion and `lo` and `hi` are the Wilson
limits). Its `treat` column is 0/1 for a four-group design and holds the
condition for a design with several treatments.

## Details

For an outcome scored 0/1 (or logical), the figure shows the proportion
of each group with Wilson's (1927) score interval, which stays within 0
and 1, as the t interval of a mean does not.

## Data the figure can draw

Each row must be one participant's posttest score. The figure stops with
an error of class `solomonR_summary_data_error` when every group has a
single score, as in a table of group means: analyze such a table with
[`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md).
It cannot tell rows that repeat a participant (long data, with one row
per occasion) or participants in clusters from independent participants:
each row is counted as one participant, and the intervals assume
independent participants. Give one row per participant, and for
clustered data draw the figures of a fit made with `robust = "CR2"`,
such as
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
and
[`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md).

## Designs with several treatments

For a Solomon N-group design, with k treatments and a control each with
and without a pretest (Steyn, 2009), give `treat` as a factor or
character vector of conditions and name the control with `control`. Each
panel then shows the k + 1 conditions, the control first, as with the
four-group design.

## References

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
https://doi.org/10.18848/1833-1874/CGP/v03i01/37588

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical Association,
22*(158), 209–212. https://doi.org/10.1080/01621459.1927.10502953

## See also

[`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md),
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)

## Examples

``` r
plot_solomon_means(y_post, treat, pretested, data = solomon_example)


# A six-group design: two treatments and a control.
plot_solomon_means(post_behavior, condition, pretested,
                   control = "Control", data = mai2020)
```
