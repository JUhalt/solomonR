# Plot Solomon posttest cell means

**\[stable\]** Displays the posttest mean of each Solomon group with its
confidence interval over the participants' scores, with the pretested
and unpretested groups side by side. For the model-adjusted means behind
the sensitization contrast, see
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md);
for pretest-to-posttest change, see
[`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md).

## Usage

``` r
plot_solomon_means(
  y_post = NULL,
  treat = NULL,
  pretested = NULL,
  conf_level = 0.95,
  control = NULL,
  data = NULL,
  fit = NULL,
  cluster = NULL,
  id = NULL,
  show_individuals = TRUE
)
```

## Arguments

- y_post:

  Numeric posttest scores, or a 0/1 (or logical) outcome. A fit given
  here is used as `fit`.

- treat:

  Treatment indicator coded 0 = control and 1 = treatment; or, for a
  design with several treatments, a factor or character vector of
  conditions, with the control named by `control`.

- pretested:

  Pretest indicator coded 0 = not pretested and 1 = pretested.

- conf_level:

  Confidence level for the intervals. Default is 0.95, or the level of
  `fit`.

- control:

  The control condition, when `treat` is a factor or character vector.
  With two conditions the figure is the same as with a 0/1 `treat`, with
  the conditions under their own names.

- data:

  Optional data frame. When supplied, the other data arguments are
  looked up in it first, as bare column names (`y_post = post`) or as
  strings (`y_post = "post"`).

- fit:

  Optional fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  or
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  used instead of the data.

- cluster:

  Optional cluster identifiers, one for each row, for cluster-robust
  intervals. A fit brings its own.

- id:

  Optional participant identifiers, one for each row, used only to
  refuse data in which a participant has several rows.

- show_individuals:

  Logical; draw a point for each participant? Default `TRUE`. `FALSE`
  draws the means and intervals alone.

## Value

A ggplot object. Its `data` element holds the group summaries: `n` (the
participants in the mean), `mean`, `sd`, `se`, the interval limits `lo`
and `hi`, `n_data` (the participants in the data), `clusters`, `df`, and
`no_interval` (why a group has no interval, or `NA`). For a 0/1 outcome,
`mean` is the proportion and `lo` and `hi` are the Wilson limits. With
clusters, `se` is the CR2 standard error. Its `treat` column is 0/1 for
a four-group design and holds the condition for a design with several
treatments. Its alternative text, which
[`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html)
returns, gives every mean with its interval.

## Details

Each point is a participant, so that the reader sees the scores that a
mean and an interval summarize, as Weissgerber et al. (2015) recommend.
In two experiments of Zhang et al. (2023), data scientists and faculty
shown the participants' scores with the error bars judged the size of an
effect more accurately than those shown the error bars alone. The points
are spread by a fixed rule, not at random, so the same data give the
same figure. The mean, a diamond, stands at the tick of its condition,
beside the points. Under each group is its n. Colors are those of Okabe
and Ito (2008), the control first; the shape of the points marks the
condition too, so that color is never the only sign. For the means
alone, as the figure was drawn before solomonR 0.9.0, use
`show_individuals = FALSE`.

Data can be given as columns or as a fit from
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
(one treatment or several) or
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).
With a fit, the means are the observed means of the participants the
model analyzed, the counts are those of
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
and a participant with a posttest whom the model did not analyze is
drawn as an open point. The caption counts, by reason, those who were
not analyzed, and those who belong to no group because their treatment
or pretest assignment is missing. The means of a count model with an
exposure are of the counts as observed, not of rates, and the caption
says so.

## Intervals

The intervals are of each mean. They do not test any contrast: two
groups can differ at the .05 level while their 95% intervals overlap
(Payton et al., 2003). For the contrasts, see
[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md).
The caption names the method:

- t with n - 1 degrees of freedom, for scores.

- Wilson's (1927) score interval, for an outcome scored 0/1 (or
  logical). The figure then shows proportions, with the counts under
  each group in place of points. The limits stay within 0 and 1, as the
  t interval's do not.

- With `cluster`, or a fit made with `cluster`: the cluster-robust CR2
  standard error with Satterthwaite degrees of freedom (Pustejovsky &
  Tipton, 2018), group by group. For a 0/1 outcome its limits are set on
  the logit scale, so that they stay within 0 and 1. An interval that
  takes the participants of a cluster as independent is usually too
  narrow.

Some groups have no interval, and the caption names them with the
reason: a group with one participant (but for a 0/1 outcome without
clusters) or one cluster, a group whose scores are all alike, and, with
clusters, a group whose cluster means are all equal. The estimated
standard error of the last two is 0. Their interval would have no width,
though equal means of a few clusters often arise by chance.

## Data the figure can draw

Each row must be one participant's posttest score. The figure stops with
an error of class

- `solomonR_summary_data_error` when every group has a single score, as
  in a table of group means: analyze such a table with
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md);

- `solomonR_empty_group_error` when a group has no participant whose
  posttest can enter its mean, with the reason: no participants, no
  observed posttest, or, with `cluster`, no cluster IDs;

- `solomonR_long_data_error` when `id` shows that participants have more
  than one row (long data, with one row per occasion). Without `id`,
  such rows cannot be told from different participants, and each is
  counted as one;

- `solomonR_figure_fit_error` for a result that does not hold the
  participants' scores, such as a fit from
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  or
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md).

## Designs with several treatments

For a Solomon N-group design, with k treatments and a control each with
and without a pretest (Steyn, 2009), give `treat` as a factor or
character vector of conditions and name the control with `control`. Each
panel then shows the k + 1 conditions, the control first, as with the
four-group design. With more than three conditions the two panels are
set one above the other; such a figure is best drawn about 6 inches
high. Long names, and a long name of the outcome, are set on several
lines.

## References

Okabe, M., & Ito, K. (2008). *Color universal design (CUD): How to make
figures and presentations that are friendly to colorblind people*.
J\*Fly. https://jfly.uni-koeln.de/color/

Payton, M. E., Greenstone, M. H., & Schenker, N. (2003). Overlapping
confidence intervals or standard error intervals: What do they mean in
terms of statistical significance? *Journal of Insect Science, 3*,
Article 34. https://doi.org/10.1093/jis/3.1.34

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. https://doi.org/10.1080/07350015.2016.1247004

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
https://doi.org/10.18848/1833-1874/CGP/v03i01/37588

Weissgerber, T. L., Milic, N. M., Winham, S. J., & Garovic, V. D.
(2015). Beyond bar and line graphs: Time for a new data presentation
paradigm. *PLOS Biology, 13*(4), Article e1002128.
https://doi.org/10.1371/journal.pbio.1002128

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical Association,
22*(158), 209–212. https://doi.org/10.1080/01621459.1927.10502953

Zhang, S., Heck, P. R., Meyer, M. N., Chabris, C. F., Goldstein, D. G.,
& Hofman, J. M. (2023). An illusion of predictability in scientific
results: Even experts confuse inferential uncertainty and outcome
variability. *Proceedings of the National Academy of Sciences, 120*(33),
Article e2302491120. https://doi.org/10.1073/pnas.2302491120

## See also

[`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md),
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)

## Examples

``` r
plot_solomon_means(y_post, treat, pretested, data = solomon_example)


# From a fit: the participants the model analyzed.
fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
plot_solomon_means(fit)


# A six-group design: two treatments and a control.
plot_solomon_means(post_behavior, condition, pretested,
                   control = "Control", data = mai2020)


# The means and intervals alone.
plot_solomon_means(y_post, treat, pretested, data = solomon_example,
                   show_individuals = FALSE)
```
