# Schematic of a Solomon design

**\[stable\]** Draws the Solomon (1949) four-group design in the
notation of Campbell and Stanley (1963/1966, p. 6): each row is a
randomized group (R), O marks an observation (pretest or posttest), and
X marks the treatment. Groups 1 and 2 are pretested; Groups 3 and 4 are
not, by design, so their missing pretest is part of the experiment
rather than missing data.

## Usage

``` r
plot_solomon_design(
  y_post = NULL,
  treat = NULL,
  pretested = NULL,
  fit = NULL,
  control = NULL,
  treatments = NULL,
  data = NULL,
  x = deprecated(),
  cluster = NULL,
  id = NULL
)
```

## Arguments

- y_post:

  Optional numeric posttest scores, with `treat` and `pretested`. A fit
  from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  given here is used as `fit`.

- treat:

  Treatment indicator coded 0 = control and 1 = treatment, when `y_post`
  is given; or, for a design with several treatments, a factor or
  character vector of conditions, with the control named by `control`.

- pretested:

  Pretest indicator coded 0 = unpretested and 1 = pretested, when
  `y_post` is given.

- fit:

  Optional fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  or
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  used instead of `y_post`, `treat`, and `pretested`. Other results do
  not hold the participants and are refused with an error of class
  `solomonR_figure_fit_error`.

- control:

  The control condition, when `treat` is a factor or character vector.
  With `treatments`, an optional label for the control (default
  `"Control"` with treatment labels, `"control"` with a number).

- treatments:

  For the teaching schematic without data: the number of treatments, or
  a character vector of treatment labels. `NULL` (the default) or `1`
  draws the four-group design.

- data:

  Optional data frame. When supplied, the other data arguments are
  looked up in it first, as bare column names (`y_post = post`) or as
  strings (`y_post = "post"`).

- x:

  **\[deprecated\]** Use `y_post` or `fit`.

- cluster:

  Optional cluster identifiers, one for each row of the data given as
  `y_post`, `treat`, and `pretested`. A fit brings its own.

- id:

  Optional participant identifiers, one for each row of those data, used
  only to refuse data in which a participant has several rows.

## Value

A ggplot object. The rows are drawn at the positions 1, 2, and so on,
from the bottom, on a continuous y scale labeled with the groups. In the
plot's data, `row` is a factor of the group labels whose levels run from
the bottom row to the top, so `as.integer(row)` is a group's position. A
layer added by group label maps `y` to that position, for example
`y = match(label, levels(p$data$row))` for a plot `p`. Its alternative
text, which
[`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html)
returns, gives every row in words, with its numbers.

## Details

Called with no data, the function draws the generic schematic used for
teaching. Given data or a fitted model, it labels each group with its
size and posttest mean, or, for an outcome scored 0/1, with the
proportion and its counts, as in "proportion .70 (51/73)". Groups with
no participants, or with fewer than two observed posttest scores, are
flagged, using the same rule as
[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md).
So is a group with two observed posttest scores or more of which fewer
than two are in its mean, because the others have no cluster ID or, for
a fit, were not analyzed; the caption then gives both numbers.

## Who is counted

Each group's label gives the participants in the data and, where some of
them are not in the mean, how many are: "n = 35; 24 analyzed". Trial
reports are asked for both numbers in each group (Hopewell et al., 2025;
Schulz et al., 2010). For data, those in the mean have a posttest ("24
posttests"); for a fit, they are the participants the model analyzed,
the counts of
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
and the caption gives the reasons for the others. When some pretested
participants have no pretest score, the number who have one stands under
the pretest O of each pretested group ("30 of 35"). For a count model
with an exposure, the means are of the counts as observed, and the
caption says so. Participants whose treatment or pretest assignment is
missing belong to no group; the caption gives their number.

With `cluster`, or a fit made with `cluster`, the label gives the number
of clusters too, "6 clusters, n = 60", as reports of cluster randomized
trials should (Campbell et al., 2012). These are the clusters of all the
participants in the group, while
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
counts those with a participant in the mean. R (clusters) marks a design
in which each cluster is in one group only. The function takes this to
mean that whole clusters were assigned to the groups; the data cannot
show it, because clusters formed after the participants were assigned,
such as therapy groups, look the same. When a participant has a posttest
but no cluster ID, and so is not in the mean, the label gives the n of
the mean ("mean of 27: 55.48") in place of the number of posttests. In
designs with eight groups or more, whose rows are low, the caption says
what the notes under the symbols would. With ten groups or more, whose
labels have one line, "4 clusters, 22 of 24" gives the participants in
the mean, of those in the group.

Each row of the data is counted as one participant. The function cannot
tell rows that repeat a participant (long data, with one row per
occasion) from different participants without `id`; with it, such data
are refused with an error of class `solomonR_long_data_error`.

## Layout

The key and the caption are broken into lines for a figure at least 7
inches wide. The group sizes and means are given the width they need
beside the schematic, so that they are not cut off at the edge of the
figure, also when a theme is added to the returned plot. With up to
eight groups, each group's size and mean are set on two lines; with ten
or more, whose rows are shorter, on one.

## Designs with several treatments

A Solomon N-group design crosses k treatments and a control with
pretesting, giving 2(k + 1) groups: six for two treatments and eight for
three (Steyn, 2009). The rows run in the order solomonR uses for these
designs: the pretested treatment groups, the pretested control group,
then the unpretested groups in the same order. With two or more
treatments, X1, X2, and so on mark the treatments, and the subtitle
gives the key. Long condition names are set on two lines; with ten
groups or more, the rows have the marks of the key ("Group 1: pretested,
X1") in their place.

To draw such a design, give a fit from
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with several treatments, or data with `treat` as a factor or character
vector of conditions and the control named by `control`. For the
teaching schematic without data, give `treatments`: the number of
treatments (`treatments = 2`) or their labels
(`treatments = c("RP", "GS")`).

## References

Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
quasi-experimental designs for research*. Rand McNally. (Original work
published 1963)

Campbell, M. K., Piaggio, G., Elbourne, D. R., Altman, D. G., & CONSORT
Group. (2012). Consort 2010 statement: Extension to cluster randomised
trials. *BMJ, 345*, Article e5661. https://doi.org/10.1136/bmj.e5661

Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S.
N., . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
Updated guideline for reporting randomised trials. *BMJ, 389*, Article
e081124. https://doi.org/10.1136/bmj-2024-081124

Schulz, K. F., Altman, D. G., Moher, D., & CONSORT Group. (2010).
CONSORT 2010 statement: Updated guidelines for reporting parallel group
randomised trials. *BMJ, 340*, Article c332.
https://doi.org/10.1136/bmj.c332

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
https://doi.org/10.1037/h0062958

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
https://doi.org/10.18848/1833-1874/CGP/v03i01/37588

## Examples

``` r
plot_solomon_design()

plot_solomon_design(y_post, treat, pretested, data = solomon_example)


# From a fit: how many participants the model analyzed.
fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                       control = "Control", data = mai2020)
plot_solomon_design(fit)


# A six-group design: two treatments and a control.
plot_solomon_design(treatments = 2)

plot_solomon_design(post_behavior, condition, pretested,
                    control = "Control", data = mai2020)

```
