# Forest plot of the Solomon contrasts

**\[stable\]** Plots the four Solomon contrasts from a fitted model: the
average treatment effect across pretest conditions, the Pretest x
Treatment sensitization contrast, and the treatment effects among
pretested and unpretested participants, each with its confidence
interval and a reference line at zero.
[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
draws the same contrasts beside the participants, with their numbers.

## Usage

``` r
plot_solomon_effects(fit, bounds = NULL, alpha = 0.05, pretest_effects = FALSE)
```

## Arguments

- fit:

  A fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  or
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md).

- bounds:

  Optional equivalence bounds for the sensitization contrast, as one
  positive number or `c(lower, upper)`, on the scale of the contrast,
  drawn as a shaded band on that row with the TOST interval (see
  "Equivalence bounds"). Use the same bounds as
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  fixed before the data were examined.

- alpha:

  Significance level of each one-sided test when `bounds` is supplied,
  as in
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).
  The thick interval has confidence level 1 - 2 `alpha`. Default is
  0.05.

- pretest_effects:

  Logical; if `TRUE`, also draw the pretest effects of the fit (see
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)):
  among treated participants, among controls, and their average. Default
  is `FALSE`. (The default in
  [`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
  is `TRUE`.)

## Value

A ggplot object, with alternative text made from the numbers
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html)).

## Details

Estimates and intervals are taken unchanged from the fitted object, so
the figure agrees with its printed output, and the caption states the
confidence level, the reference distribution, and the inference the
model used. For
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
that is its default Satterthwaite inference (Satterthwaite, 1946; Welch,
1947) or van Engelenburg's (1999) large-sample Wald inference, and for
[`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
it is the one that its `inference` names: for the four-group model
Satterthwaite inference as above, for the ANCOVA mode the small-sample
corrections of Ozenne et al. (2020), or lavaan's Wald inference.
Contrasts a model does not estimate are omitted and named in the caption
rather than drawn as zero. When the degrees of freedom differ from
contrast to contrast, as with cluster-robust (CR2) standard errors, each
row gives its own.

The label of Pretest x Treatment writes it out as the treatment effect
with a pretest minus the one without and, with `pretest_effects = TRUE`,
also as the pretest effect with the treatment minus the one without. Its
interval, not the gap between the two effects, shows whether they
differ: without any sensitization, one of the two is often significant
and the other not, so that comparing their significance misleads (Gelman
& Stern, 2006). On the scale of a link, a section sign marks the
contrasts that do not compare like with like when the fit has a pretest
score, for which
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
warns (Daniel et al., 2021).

For a fit with `sensitization_contrast = "unadjusted"` (issue \#143),
the Pretest x Treatment row comes from the model without the pretest, so
it is not the difference between the two treatment effects drawn, and
the caption says so. Its label then writes no difference.

## Designs with several treatments

For a fit from
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with several treatments and a control, the figure has one panel for each
of the four contrasts and one row in each panel for each comparison,
such as `"RP vs Control"`, in the order of the fit. The intervals are
the unadjusted ones the fit reports. The caption names the adjustment
the fit applied to its p-values, by default Holm's (1979) procedure, and
says that the intervals are not adjusted. With `bounds`, the band and
the equivalence interval are drawn on every Pretest x Treatment row, and
the caption gives each comparison's TOST outcome, not adjusted for the
other comparisons.

With `pretest_effects = TRUE`, the pretest effects have a panel each,
with one row for each condition. The figure then has seven panels and
needs a height of about 8.5 inches for two treatments, or 9.5 with
`bounds`. More treatments, and names that make labels of several lines,
need more: four treatments with long names and cluster-robust standard
errors about 10 inches, and 13 with the pretest effects. All pairs of
conditions (`contrasts = "pairwise"`) need the most: with such names and
the pretest effects, at least about 11 inches for two treatments, 16 for
three, and 23 for four, and 1 inch more with `bounds`.

## Equivalence bounds

With `bounds`, the Pretest x Treatment row shows the two one-sided tests
(TOST) of
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).
Equivalence holds when the 1 - 2 `alpha` interval, the 90% interval when
`alpha = 0.05`, lies inside the bounds (Schuirmann, 1987; Lakens, 2017),
so that interval is drawn as a thick bar inside the thin `conf_level`
interval of the fit, over a shaded band whose edges, at the bounds, are
dashed lines. The thin interval is the one the fit reports for the test
against zero; a 95% interval can cross a bound when the 90% interval
does not, and the contrast is still statistically equivalent. The
caption states both confidence levels, the scale of the bounds, and the
TOST outcome: equivalent, trivial, different, or inconclusive (Lakens,
2017). On a fit with a pretest covariate and a noncollapsible link, such
as the logit, the figure gives the warning that
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
gives (`solomonR_link_scale_warning`): on that scale the Pretest x
Treatment contrast is nonzero whenever the pretest predicts the outcome,
even without sensitization.

A fit from
[`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
does not take `bounds`:
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
does not accept it, and no one-sided test of its contrasts has been
validated.

## References

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. https://doi.org/10.1002/bimj.201900297

Gelman, A., & Stern, H. (2006). The difference between "significant" and
"not significant" is not itself statistically significant. *The American
Statistician, 60*(4), 328–331. https://doi.org/10.1198/000313006X152649

Holm, S. (1979). A simple sequentially rejective multiple test
procedure. *Scandinavian Journal of Statistics, 6*(2), 65–70.
https://www.jstor.org/stable/4615733

Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362. https://doi.org/10.1177/1948550617697177

Ozenne, B., Fisher, P. M., & Budtz-Jørgensen, E. (2020). Small sample
corrections for Wald tests in latent variable models. *Journal of the
Royal Statistical Society Series C: Applied Statistics, 69*(4), 841–861.
https://doi.org/10.1111/rssc.12414

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
https://doi.org/10.2307/3002019

Schuirmann, D. J. (1987). A comparison of the two one-sided tests
procedure and the power approach for assessing the equivalence of
average bioavailability. *Journal of Pharmacokinetics and
Biopharmaceutics, 15*(6), 657–680. https://doi.org/10.1007/BF01068419

van Engelenburg, G. (1999). *Statistical analysis for the Solomon
four-group design* (Research Report 99-06). University of Twente. ERIC.
https://eric.ed.gov/?id=ED435692

Welch, B. L. (1947). The generalization of "Student's" problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. https://doi.org/10.1093/biomet/34.1-2.28

## Examples

``` r
fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
plot_solomon_effects(fit)


# Illustrative bounds only; fix them before examining the data. The thick
# bar is the 90% interval of the equivalence test.
plot_solomon_effects(fit, bounds = 7.5)


# A six-group design: two treatments and a control.
fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                        control = "Control", data = mai2020)
plot_solomon_effects(fit6)

```
