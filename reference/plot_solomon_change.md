# Pretest-to-posttest change in a Solomon design

**\[stable\]** Draws each group's scores at the occasions it was
observed at, with their means and confidence intervals. In the pretested
groups a line joins the pretest and the posttest of each participant
and, in black, the group's two means. The unpretested groups have a
posttest only: their missing pretest is the experimental manipulation
(Solomon, 1949), not missing data, so their panels have no column for
it.

## Usage

``` r
plot_solomon_change(
  y_post = NULL,
  treat = NULL,
  pretested = NULL,
  y_pre = NULL,
  show_individuals = TRUE,
  conf_level = 0.95,
  control = NULL,
  data = NULL,
  fit = NULL,
  id = NULL
)
```

## Arguments

- y_post:

  Numeric posttest scores. A fit given here is used as `fit`.

- treat:

  Treatment indicator coded 0 = control and 1 = treatment; or, for a
  design with several treatments, a factor or character vector of
  conditions, with the control named by `control`.

- pretested:

  Pretest indicator coded 0 = unpretested and 1 = pretested.

- y_pre:

  Numeric pretest scores, missing by design for unpretested
  participants.

- show_individuals:

  Logical; draw the participants' scores? Default `TRUE`. `FALSE` draws
  the means alone, on one pair of axes.

- conf_level:

  Confidence level for the intervals. Default is 0.95, or the level of
  `fit`.

- control:

  The control condition, when `treat` is a factor or character vector.
  With two conditions the figure is the same as with a 0/1 `treat`; with
  `show_individuals = FALSE`, its legend and its caption have the
  conditions' own names.

- data:

  Optional data frame. When supplied, the other data arguments are
  looked up in it first, as bare column names (`y_post = post`) or as
  strings (`y_post = "post"`).

- fit:

  Optional fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  or
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  made with a pretest, used instead of the data.

- id:

  Optional participant identifiers, one for each row, used only to
  refuse data in which a participant has several rows.

## Value

A ggplot object. Its `data` element holds the means, one row for each
group and occasion: `group`, `condition`, `time`, `mean`, the limits
`lo` and `hi`, `n` (the scores in the mean), `design`, `n_observed` (the
scores observed), `n_data` (the participants in the data), `df`, and
`no_interval` (why a mean has no interval, or `NA`). Its alternative
text, which
[`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html)
returns, gives every mean with its interval.

## Details

Scores that are missing though they were due, which differ from a
pretest absent by design, are drawn as crosses in a band below the
scores, as in the missing-data figures of Tierney and Cook (2023), and
counted in the caption. Under each column is the n of its mean, of the
participants in the group ("27 of 50"). Reports of a trial should give
the losses of each group with their reasons (Hopewell et al., 2025, item
22b). No missing score is imputed; see
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md).

Filled points are in the means and open points are not:

- The posttest mean is that of every observed posttest.

- The pretest mean is that of the pretested participants who have a
  posttest too, so that the line between a group's means describes the
  participants whose outcome is known. The pretests of the others are
  open.

- With a `fit`, both means are those of the participants the model
  analyzed.

A pretested group in which no participant has both scores has no pretest
mean, and the caption names it. The points are spread by a fixed rule,
not at random. Colors are those of Okabe and Ito (2008), the control
first; the shape marks the condition too, and a group keeps both
whichever groups are drawn.

With `show_individuals = FALSE` the figure shows the means alone, on one
pair of axes, as it was drawn by default before solomonR 0.9.0: color
and shape mark the condition, and an open point an unpretested group.
The caption gives the n of the means and says whose scores they leave
out. The legend sets long names on several lines. A color scale added to
such a figure `p` needs the same `labels`, which are
`ggplot2::get_guide_data(p, "colour")$.label`; otherwise the shapes get
a legend of their own.

Both occasions share one scale. When one of them is scored 0/1 and the
other is not, as for a pretest score and a posttest passed or failed,
the lines do not show an amount of change, and the caption says so. For
such data,
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
shows the posttest on its own scale. Other differences of scale, such as
a count of events after a questionnaire score, cannot be recognized in
the numbers: the lines and the alternative text then show a difference
that is not an amount of change. For a fit of a count model, the
alternative text says so.

A change reading of this figure applies only to the pretested groups.
The Solomon contrasts the package reports compare posttests, adjusting
for the pretest where one exists; see
[`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
for the estimand behind each analysis.

## Intervals

Each interval is of one mean. The intervals of the pretest and the
posttest of the same participants say nothing of their change, because
the two scores are correlated (Cumming et al., 2007, Rule 8). They use t
with n - 1 degrees of freedom; Wilson's (1927) score interval for an
occasion scored 0/1; and, for a fit made with `cluster`, the
cluster-robust CR2 standard error with Satterthwaite degrees of freedom
(Pustejovsky & Tipton, 2018). The caption names the means without an
interval, with the reasons that
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
explains.

## Data the figure can draw

Each row must be one participant's scores. The figure stops with an
error of class

- `solomonR_summary_data_error` when every group has a single posttest,
  as in a table of group means: analyze such a table with
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md);

- `solomonR_long_data_error` when `id` shows that participants have more
  than one row (long data, with one row per occasion). Without `id`,
  such rows cannot be told from different participants, and each is
  counted as one;

- `solomonR_figure_fit_error` for a result that does not hold the
  participants' scores, such as a fit from
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  or
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md).

The intervals of data assume independent participants. For clustered
data, give a fit made with `cluster`.

## Designs with several treatments

For a Solomon N-group design, with k treatments and a control each with
and without a pretest (Steyn, 2009), give `treat` as a factor or
character vector of conditions and name the control with `control`. The
figure then shows all 2(k + 1) groups, the control first, under the
names that
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
gives them. With more than three conditions the pretested groups are set
above the unpretested ones, which needs a figure about 6 inches high.

## References

Cumming, G., Fidler, F., & Vaux, D. L. (2007). Error bars in
experimental biology. *The Journal of Cell Biology, 177*(1), 7–11.
https://doi.org/10.1083/jcb.200611141

Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S.
N., . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
Updated guideline for reporting randomised trials. *BMJ, 389*, Article
e081124. https://doi.org/10.1136/bmj-2024-081124

Okabe, M., & Ito, K. (2008). *Color universal design (CUD): How to make
figures and presentations that are friendly to colorblind people*.
J\*Fly. https://jfly.uni-koeln.de/color/

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. https://doi.org/10.1080/07350015.2016.1247004

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
https://doi.org/10.1037/h0062958

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
https://doi.org/10.18848/1833-1874/CGP/v03i01/37588

Tierney, N., & Cook, D. (2023). Expanding tidy data principles to
facilitate missing data exploration, visualization and assessment of
imputations. *Journal of Statistical Software, 105*(7), 1–31.
https://doi.org/10.18637/jss.v105.i07

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical Association,
22*(158), 209–212. https://doi.org/10.1080/01621459.1927.10502953

## See also

[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md),
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)

## Examples

``` r
plot_solomon_change(y_post, treat, pretested, y_pre, data = solomon_example)


# A six-group design in which 78 participants have no posttest.
plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
                    control = "Control", data = mai2020)


# The means alone.
plot_solomon_change(y_post, treat, pretested, y_pre, data = solomon_example,
                    show_individuals = FALSE)

```
