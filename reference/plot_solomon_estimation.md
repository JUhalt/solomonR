# Solomon estimation plot

**\[stable\]** Draws the participants a fit analyzed beside every
contrast it estimates, and so answers the three questions of the Solomon
design on one figure, each with the interval of its own test: Did the
treatment work, with a pretest and without one? Did taking the pretest
change the outcome? Did taking the pretest change the treatment's effect
(sensitization)?

## Usage

``` r
plot_solomon_estimation(
  fit,
  bounds = NULL,
  alpha = 0.05,
  marginal = NULL,
  pretest_effects = TRUE,
  show_individuals = TRUE
)
```

## Arguments

- fit:

  A fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  or
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md).

- bounds:

  Optional equivalence bounds for the sensitization contrast, as one
  positive number or `c(lower, upper)`, on the scale of the contrast.
  Use the bounds of
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  fixed before the data were examined. Not available with `marginal` or
  for a fit from summary data, which
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  does not test (error class `solomonR_bounds_error`).

- alpha:

  Significance level of each one-sided test when `bounds` is given, as
  in
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).
  Default is 0.05.

- marginal:

  Optional result of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  for the same fit, with a binary outcome or a count. Panel B then draws
  its risk differences or rate differences, and panel A its risks or
  rates as bars. The figure does not compute it, because the bootstrap
  draws random numbers. It has to come from `fit` (otherwise an error of
  class `solomonR_marginal_mismatch_error`), and to hold differences
  (`solomonR_marginal_scale_error`). The intervals of the bootstrap are
  percentile intervals, while its p-values use the bootstrap standard
  error, so an interval and its p-value can disagree about zero; the
  caption says so.

- pretest_effects:

  Logical; if `TRUE` (default), draw the block of pretest effects. (The
  default in
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  is `FALSE`.)

- show_individuals:

  Logical; if `TRUE` (default), draw a point for each participant
  analyzed. A binary outcome has no points: its proportions are the
  whole of the data.

## Value

A ggplot object, with alternative text made from the numbers
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html))
and the attribute `height_in` (see "Size"). Every error of the figure's
own also has the class `solomonR_estimation_plot_error`.

## What the figure shows

**Panel A** has a row for each group. A point is a participant the fit
analyzed. The model compares the pretested groups at one pretest score,
the fit's pretest center, so each pretested participant's posttest is
moved to that center along the fitted slope; with covariates, every
participant's posttest is moved to the covariates' means as well. The
bar of a group is its adjusted mean, and after the move it is also the
mean of the group's points. The points are partial residuals around
adjusted means, a known device (Breheny & Burchett, 2017; Fox &
Weisberg, 2018; Lüdecke, 2018); what is particular to the Solomon design
is where they are moved to. On the right is the number analyzed, "n = 27
of 50" when some participants were not, and the caption gives the
reasons. Points with a circle around them are pretested participants
kept without a pretest by `missing_pretest = "indicator"`. Where no
points are drawn, for a binary outcome or with
`show_individuals = FALSE`, the caption gives their number without a
circle. Open diamonds are the means of the clusters.

**Panel B** has a row for each contrast of the fit, with its estimate,
its interval, and its p-value unchanged from the fit's `effects` table,
in three blocks: treatment effects, pretest effects, and sensitization,
the Pretest x Treatment contrast. That contrast is the difference
between the two treatment effects, and also between the two pretest
effects, which its label writes out. Every row is on the same axis with
the same zero, because positions along a common scale are read most
accurately (Heer & Bostock, 2010).

**No group has an interval.** The intervals of two means do not show
whether the means differ, and still less whether two differences do: a
test of sensitization has a row and an interval of its own. Judging an
interaction from the significance of its parts is a common error (Gelman
& Stern, 2006; Nieuwenhuis et al., 2011).

The figure draws no random numbers: points are spread by the rank of
their scores.

## Which fits it draws

- A fit of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  of four groups or of several treatments and a control. With several
  treatments, every comparison of the fit is drawn. A treatment minus
  the control has that treatment's color and shape, whatever name
  `contrasts` gives the comparison; any other comparison is black. The
  adjusted p-value is given in parentheses where it differs. The
  intervals are not adjusted: each is that of the unadjusted test.
  Intervals that match the adjusted p-values are easily obtained for the
  Bonferroni procedure but hard to derive for Holm's (Strassburger &
  Bretz, 2008).

- A fit of
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).

- A fit of
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md),
  which has no participants: panel A then shows each group's mean, one
  standard deviation either way, and n.

With a link other than the identity, the model's values for the groups
are not on the outcome's scale, so panel A shows the observed scores, or
the observed proportions of a binary outcome, without bars, and panel B
the contrasts on the scale of the link. For a binary outcome or a count,
`marginal` puts both panels on the outcome's scale. On a link scale a
section sign marks the contrasts that do not compare like with like when
the fit has a pretest score, for which
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
warns (Daniel et al., 2021).

When the pretested participants kept without a pretest all have the same
binary outcome, or a count of 0 (leaving aside those with a level of a
covariate that only such participants have), the pretest effects are
infinite on the link scale (see "Pretested participants without a
pretest" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).
The figure then draws the other contrasts, and the caption names the
pretest effects as not estimated; `marginal` draws them too.

For a fit with `sensitization_contrast = "unadjusted"` (issue \#143),
the Pretest x Treatment row comes from the model without the pretest. It
is then not the difference between the effects drawn above it, so its
label names it and writes no difference.

Other fits stop with an error of class `solomonR_unsupported_fit_error`.
[`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
draws the contrasts of the structural equation models, and
[`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
the classic sequence of tests.

## Equivalence bounds

With `bounds`, each Pretest x Treatment row has a gray band at the
bounds, outlined by dashed lines, and the 1 - 2 `alpha` interval of
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
as a thick bar over the fit's interval; the outcome of the two one-sided
tests is given on the right (Lakens, 2017; Schuirmann, 1987).

## Size

The figure is laid out for a width of 7 inches. Its height depends on
the number of rows and on the length of the caption, and the attribute
`height_in` of the result gives it in inches: use it as `height` in
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html),
or round it up for `fig.height` in a document. At the default height of
most documents the rows run into each other. With several treatments,
`pretest_effects = FALSE` makes the figure lower. Before ggplot2 4.0.0
the two panels have the same height, so allow more. The figures of this
page on the package's website would have one height for all, so they are
not drawn there;
[`vignette("getting-started", package = "solomonR")`](https://juhalt.github.io/solomonR/articles/getting-started.md)
shows the figure at its size.

## Relation to other figures

Estimation plots that show the data beside a difference between
differences exist in the packages dabestr (Ho et al., 2025) and esci
(Calin-Jageman, 2026). This one is made for the Solomon design: the
analyzed participants, adjusted to the pretest center so that each
group's mean is the model's adjusted mean, beside every treatment,
testing, and sensitization contrast on one axis, with the intervals of
the package's tests.

## References

Breheny, P., & Burchett, W. (2017). Visualization of regression models
using visreg. *The R Journal, 9*(2), 56–71.
https://doi.org/10.32614/RJ-2017-046

Calin-Jageman, R. (2026). *esci: Estimation statistics with confidence
intervals* (Version 1.0.10) \[R package\].
https://doi.org/10.32614/CRAN.package.esci

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. https://doi.org/10.1002/bimj.201900297

Fox, J., & Weisberg, S. (2018). Visualizing fit and lack of fit in
complex regression models with predictor effect plots and partial
residuals. *Journal of Statistical Software, 87*(9), 1–27.
https://doi.org/10.18637/jss.v087.i09

Gelman, A., & Stern, H. (2006). The difference between "significant" and
"not significant" is not itself statistically significant. *The American
Statistician, 60*(4), 328–331. https://doi.org/10.1198/000313006X152649

Heer, J., & Bostock, M. (2010). Crowdsourcing graphical perception:
Using Mechanical Turk to assess visualization design. In *Proceedings of
the SIGCHI Conference on Human Factors in Computing Systems* (pp.
203–212). Association for Computing Machinery.
https://doi.org/10.1145/1753326.1753357

Ho, J. W., Lian, K. S., Castillo, A. R., Wang, Z., Liao, J. Y., Low, F.,
& Tumkaya, T. (2025). *dabestr: Data analysis using bootstrap-coupled
estimation* (Version 2025.3.15) \[R package\].
https://doi.org/10.32614/CRAN.package.dabestr

Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362. https://doi.org/10.1177/1948550617697177

Lüdecke, D. (2018). ggeffects: Tidy data frames of marginal effects from
regression models. *Journal of Open Source Software, 3*(26), Article
772. https://doi.org/10.21105/joss.00772

Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011).
Erroneous analyses of interactions in neuroscience: A problem of
significance. *Nature Neuroscience, 14*(9), 1105–1107.
https://doi.org/10.1038/nn.2886

Schuirmann, D. J. (1987). A comparison of the two one-sided tests
procedure and the power approach for assessing the equivalence of
average bioavailability. *Journal of Pharmacokinetics and
Biopharmaceutics, 15*(6), 657–680. https://doi.org/10.1007/BF01068419

Strassburger, K., & Bretz, F. (2008). Compatible simultaneous lower
confidence bounds for the Holm procedure and other Bonferroni-based
closed tests. *Statistics in Medicine, 27*(24), 4914–4927.
https://doi.org/10.1002/sim.3338

## See also

[`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
for the contrasts alone,
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
for the adjusted means as lines, and
[`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
for the observed scores.

## Examples

``` r
if (FALSE) { # !identical(Sys.getenv("IN_PKGDOWN"), "true")
fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_demo)
p <- plot_solomon_estimation(fit)
p

# The height at which it is laid out, for a width of 7 inches.
attr(p, "height_in")

# Illustrative bounds only; fix them before examining the data.
plot_solomon_estimation(fit, bounds = 5)

# A six-group design, without the pretest effects.
fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                        control = "Control", data = mai2020)
plot_solomon_estimation(fit6, pretest_effects = FALSE)

# A binary outcome, as risk differences.
d <- transform(solomon_example, passed = as.integer(y_post > 55))
passed <- fit_solomon_glm(passed, treat, pretested, family = binomial(), data = d)
plot_solomon_estimation(passed, marginal = marginal_solomon(passed, method = "delta"))

# Published group means and standard deviations.
published <- with(lana1959, solomon_from_summary(n, mean, sd, treat = treat,
                                                 pretested = pretested))
plot_solomon_estimation(published)
}
```
