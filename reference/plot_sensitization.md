# Pretest sensitization figure

**\[stable\]** Draws the model-adjusted posttest means of the groups as
two lines, one with a pretest and one without, across the control and
the treatments, so that sensitization appears as lines that are not
parallel. Use it to see the pattern of the means. In a study of experts,
readers identified interactions more rapidly in line graphs than in bar
graphs, but line graphs had no overall benefit for them (Peebles & Ali,
2015). The figure does not show how certain the interaction is, because
no interval of a mean tests it.
[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
draws the interval of the Pretest x Treatment contrast itself, and any
equivalence bounds.

## Usage

``` r
plot_sensitization(fit, bounds = NULL, alpha = 0.05, show_observed = TRUE)
```

## Arguments

- fit:

  A fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  or
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).
  A fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  made by an earlier version of solomonR, which stored a character
  covariate as character, stops with an error of class
  `solomonR_collation_error` when the collation in force sorts that
  covariate's values, among the participants the model used, in a
  different order than the R session that made the fit, whatever
  contrasts the fit was made under (issue \#170). Refit it, or draw it
  under that collation.

- bounds:

  Optional equivalence bounds for the sensitization contrast, as one
  positive number or `c(lower, upper)`. When supplied, the caption
  reports the outcome of
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  with these bounds, which should be fixed before the data are examined.
  Not available for a design with several treatments.

- alpha:

  Significance level for the equivalence test when `bounds` is supplied.
  Default is 0.05.

- show_observed:

  Logical; if `TRUE` (default), overlay the observed cell means of the
  participants the model analyzed as crosses, under the adjusted means.

## Value

A ggplot object, with alternative text made from the numbers
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html)).

## Details

The treatment effect among pretested participants is adjusted for the
pretest, so the sensitization contrast that
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
by default, or
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
reports is not the difference of differences among raw cell means. The
figure therefore draws model-adjusted means: pretested groups are
evaluated at the mean pretest score among pretested participants (the
usual ANCOVA adjusted mean), unpretested groups without a pretest, and
any covariates at their sample means. With missing posttests that mean
is the fit's pretest center, chosen by `pretest_center` in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md);
when the two centers differ, the caption names the center used and gives
the other (issue \#135). For a fit with `missing_pretest = "indicator"`,
the default of linear, logistic, and Poisson fits, that keeps pretested
participants without a pretest (issue \#142), the pretested groups'
means also have the indicator at its mean among the pretested
participants analyzed, and the unpretested groups' at 0, so that the
differences between the plotted means are the fit's pretest effects; the
caption gives the number kept. With one such participant the pretested
groups' means have no HC3 interval, by the rule of "HC3 at leverage 1"
in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
When every such participant has the same binary outcome, as a single one
always does, or a count of 0, those means are infinite on the model's
scale, and the figure stops with an error of class
`solomonR_missing_pretest_separation_error`;
[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
draws such a fit. In both cases, those with a level of a covariate that
only such participants have do not count. With
`missing_pretest = "drop"`, the figure leaves them out, as the fit does;
see "Pretested participants without a pretest" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
for what each handling assumes. Because neither model has a
treatment-by-pretest-score term, the difference of differences among
these adjusted means equals the fitted Pretest x Treatment estimate
exactly. Observed cell means are shown as crosses for comparison. They
are the means of the participants the model analyzed, so that they leave
out those the fit left out, such as pretested participants without a
pretest under `missing_pretest = "drop"`.

For a fit with `sensitization_contrast = "unadjusted"` (issue \#143),
whose primary Pretest x Treatment is unadjusted for the pretest, the
figure draws instead the cell means of the model without the pretest, on
the participants the fit analyzed. Their difference of differences is
that contrast, and the caption says so. That model has no pretest and no
indicator, so what is said above of the pretest center and of
participants without a pretest does not apply to this figure, and
without covariates or an exposure its means are the observed means of
the participants analyzed. The crosses are also those participants'
means.

Intervals for the adjusted means use the covariance matrix and reference
distribution of the model whose means are drawn:

- for
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  t with residual degrees of freedom, Satterthwaite t for CR2, or the
  normal distribution for binomial and Poisson models. The means of a
  model whose link is not the identity, such as a binomial model with
  the logit link, a Poisson model, or a Gaussian model with a log link,
  are shown on the link scale, which the y axis names, and the observed
  means, on the outcome's scale, are not drawn. With a pretest score,
  the caption names the contrasts among the drawn means that do not
  compare like with like, for which
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  warns (Daniel et al., 2021);

- for
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  t with the residual degrees of freedom of the cell's pretest condition
  under its default Satterthwaite inference (the Welch-Satterthwaite
  degrees of freedom of Satterthwaite, 1946, and Welch, 1947, reduce to
  these for a single condition), or the normal distribution under van
  Engelenburg's (1999) large-sample Wald inference
  (`inference = "wald"`).

With cluster-robust (CR2) standard errors, each mean has its own degrees
of freedom, and the caption names the means with fewer than 4, where
Tipton (2015) advises that p-values not be trusted.

The sensitization estimate and interval in the subtitle are taken
unchanged from the fit. Under HC3, a mean or a test that depends on a
participant whose leverage is 1 has no interval or result, and the
subtitle and the caption say so (see "HC3 at leverage 1" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).

## Designs with several treatments

For a fit from
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with several treatments and a control, the figure shows the
model-adjusted mean of every condition with and without a pretest,
adjusted as above, the control first, as for one treatment. Pretest
sensitization to a treatment appears as a gap between the two lines that
is not the gap at the control: for each treatment, the difference
between the two gaps equals its fitted Pretest x Treatment estimate. The
subtitle reports the omnibus Pretest x Condition test of the fit, which
asks whether pretesting changes the effect of any treatment. `bounds` is
not available for these fits; test equivalence one comparison at a time
with
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).

## References

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. https://doi.org/10.1002/bimj.201900297

Peebles, D., & Ali, N. (2015). Expert interpretation of bar and line
graphs: The role of graphicacy in reducing the effect of graph format.
*Frontiers in Psychology, 6*, Article 1673.
https://doi.org/10.3389/fpsyg.2015.01673

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
https://doi.org/10.2307/3002019

Tipton, E. (2015). Small sample adjustments for robust variance
estimation with meta-regression. *Psychological Methods, 20*(3),
375–393. https://doi.org/10.1037/met0000011

van Engelenburg, G. (1999). *Statistical analysis for the Solomon
four-group design* (Research Report 99-06). University of Twente. ERIC.
https://eric.ed.gov/?id=ED435692

Welch, B. L. (1947). The generalization of "Student's" problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. https://doi.org/10.1093/biomet/34.1-2.28

## See also

[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md),
[`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md),
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)

## Examples

``` r
fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
plot_sensitization(fit)

plot_sensitization(fit, bounds = 5)


ml <- with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre))
plot_sensitization(ml)


# A six-group design: two treatments and a control.
fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                        control = "Control", data = mai2020)
plot_sensitization(fit6)

```
