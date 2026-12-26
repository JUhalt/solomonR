# Equivalence test for a Solomon contrast

**\[stable\]** Tests whether a Solomon contrast, by default the Pretest
x Treatment (sensitization) contrast, is small enough to be considered
negligible, using the two one-sided tests (TOST) procedure (Schuirmann,
1987; Lakens, 2017). A nonsignificant sensitization test is not evidence
that sensitization is absent; an equivalence test against a prespecified
smallest effect size of interest (SESOI) can provide that evidence.

## Usage

``` r
equivalence_solomon(
  fit,
  bounds,
  contrast = "Pretest x Treatment",
  alpha = 0.05,
  comparison = NULL,
  object = deprecated()
)
```

## Arguments

- fit:

  A fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  or
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).

- bounds:

  Equivalence bounds on the scale of the contrast (see "Choosing
  equivalence bounds"): one positive number `delta`, giving
  `c(-delta, delta)`, or `c(lower, upper)` with `lower < 0 < upper`.
  There is no default; bounds must be chosen in advance.

- contrast:

  Solomon contrast to test: one of the contrasts of `fit$effects`,
  including the pretest effects (`"Pretest effect | control"`,
  `"Pretest effect | treated"`, and `"Pretest main effect"`). Default is
  `"Pretest x Treatment"`.

- alpha:

  Significance level for each one-sided test. Default is 0.05.

- comparison:

  For a design with several treatments, the comparison to test, one of
  the `comparison` values of `fit$effects` (see "Designs with several
  treatments"). Leave it `NULL` for a four-group design.

- object:

  **\[deprecated\]** Use `fit`.

## Value

An object of class `solomon_equivalence`, a list with:

- `contrast`: the label of the contrast tested.

- `bounds`, `alpha`, and `scale`: the equivalence bounds, the
  significance level, and the scale of the contrast (such as
  `"outcome units"` or `"log odds ratio"`).

- `estimate`, `std.error`, and `df`: the estimate of the contrast, its
  standard error, and the degrees of freedom of the tests (`Inf` for a
  normal reference distribution), as in the `effects` table of the fit.

- `inference`: a description of the covariance and the reference
  distribution.

- `t_lower`, `p_lower`, `t_upper`, and `p_upper`: the two one-sided
  tests, against the lower and the upper bound.

- `p_equivalence`: the equivalence p-value, the larger of `p_lower` and
  `p_upper`.

- `statistic` and `p_zero`: the two-sided test against zero.

- `conf_level`, `conf.low`, and `conf.high`: the 1 - 2 `alpha` interval
  that matches the equivalence test, and its level.

- `conf_level_zero`, `conf.low_zero`, and `conf.high_zero`: the 1 -
  `alpha` interval that matches the test against zero, and its level.

- `equivalent`, `different`, and `exceeds_bounds`: the logical results.

- `outcome` and `interpretation`: the outcome (see "Outcomes") and a
  plain-language reading of it.

- `comparison`, `weights` (its weights over the conditions), and
  `conditions` (those of the fit), for a design with several treatments.

The result is for one contrast, with several tests and two intervals, so
it is a list of values and not an effects table, and it has no
[`tidy()`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
method. `contrast`, `estimate`, `std.error`, `statistic`, `df`,
`conf.low`, `conf.high`, and `conf_level` have the names and the
meanings of the columns of one; see
[solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md).

## Choosing equivalence bounds

The bounds define the smallest effect size of interest and should be set
before the data are examined, for example in a preregistration (Lakens,
2017; Lakens et al., 2018). Justify them substantively, such as the
smallest change in posttest scores that would alter a conclusion, or
from prior research.

Bounds are on the scale of the contrast, which the printed result names:
outcome units for a linear model (an identity link) and for
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
log odds ratios for a logistic model, and log rate ratios for a Poisson
or negative-binomial model. Bounds must be set on the scale of the
estimand (Lakens, 2017): bounds of 0.5 on a logistic fit are odds ratios
of 0.61 to 1.65. To use a standardized SESOI (for example, d = 0.2),
multiply it by a standard deviation fixed in advance, such as one
reported in prior studies. Do not use the standard deviation of the
current data: the same standardized bound then implies different raw
bounds in different samples (Lakens, 2017).

## Link scales

With a pretest covariate, some link-scale contrasts do not compare like
with like, and a classed warning (`solomonR_link_scale_warning`) says
so:

- the Pretest x Treatment contrast on a noncollapsible link, such as the
  logit, compares a treatment effect conditional on the pretest
  (pretested participants) with a marginal one (unpretested
  participants), which differ whenever the pretest predicts the outcome,
  even without sensitization (Daniel et al., 2021). The log link is
  collapsible, so its Pretest x Treatment contrast, a ratio of rate
  ratios, is not affected.

- the pretest effects on any link but the identity compare the pretested
  participants' fitted mean at the mean pretest with the unpretested
  participants' mean, which differ under a nonlinear link even when the
  pretest has no effect; see the section "The pretest effect" of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
estimates these contrasts on a common scale, from standardized risks or
rates.

## Missing posttests

With a pretest covariate and missing posttests, a pretest effect depends
on the mean pretest at which the pretested groups are compared, the
`pretest_center` of the fit; see "The pretest effect when posttests are
missing" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
The test uses the fit's own estimate, at the center it was fitted with,
so equivalence of a pretest effect holds only under that center's
assumption; `fit$pretest_sensitivity` gives the estimate at the other
center. When posttests are lost depending on the posttest itself, both
centers understate a real pretest effect (a true effect of 0.3 gave
0.234 at the default center and 0.174 at the observed center in a
derivation reported on issue \#135), which makes a false finding of
equivalence more likely at either center. The treatment contrasts,
Pretest x Treatment among them, do not depend on the center.

Pretest x Treatment does depend on whether it is adjusted for the
pretest when the treatment changes who drops out (issue \#143; see
"Pretest x Treatment when posttests are missing" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).
The test uses the fit's primary contrast, which `sensitization_contrast`
chose, and the print names it. Equivalence of Pretest x Treatment then
holds only under that contrast's assumption: for the adjusted contrast,
that the unpretested groups' completers are balanced on baseline between
the arms; for the unadjusted one, that both pretest conditions of each
arm lost the same kinds of participants.

## Pretested participants without a pretest

The test needs the standard error of the contrast, and stops when the
fit has none. In a fit that keeps pretested participants without a
pretest (`missing_pretest = "indicator"`, the default of linear,
logistic, and Poisson fits of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)),
a pretest effect has no standard error in two cases: under HC3, when
exactly one such participant is kept, and in a logistic or a count fit,
when all of them have the same binary outcome, as a single one always
does, or a count of 0. A participant with a level of a covariate that
only such participants have does not count in either case, because that
level takes up their outcome: of two kept, one with such a level leaves
the other as the only one. `robust = "none"` does not help in the second
case. `missing_pretest = "drop"` gives a standard error in both, under
another assumption (see "Pretested participants without a pretest" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).
The treatment contrasts, Pretest x Treatment among them, keep their
standard errors.

## Inference

Each one-sided test uses the estimate, standard error, and reference
distribution of the fitted model: t with the model's degrees of freedom
for
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
(Satterthwaite degrees of freedom with CR2; for Pretest x Treatment with
`sensitization_contrast = "unadjusted"`, all three are those of the
model without the pretest); for
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
t with residual or Welch-Satterthwaite degrees of freedom
(Satterthwaite, 1946; Welch, 1947) under its default Satterthwaite
inference, or the normal distribution under van Engelenburg's (1999)
large-sample Wald inference (`inference = "wald"`). The equivalence
p-value is the larger of the two one-sided p-values, and the matching
interval has confidence level 1 - 2 `alpha` (90\\ The conventional
two-sided test against zero is reported alongside, with its 1 - `alpha`
interval.

## Outcomes

Combining the equivalence test with the test against zero gives four
outcomes (Lakens, 2017):

- `"equivalent"`: statistically equivalent and not different from zero;

- `"trivial"`: different from zero but statistically equivalent, so
  smaller than the smallest effect size of interest;

- `"different"`: different from zero and not statistically equivalent;

- `"inconclusive"`: neither different from zero nor statistically
  equivalent.

`exceeds_bounds` is `TRUE` when the 1 - 2 `alpha` interval lies entirely
beyond one bound, which rejects effects no larger than the smallest
effect size of interest in that direction (a minimum-effect test; Murphy
& Myors, 1999).

## Designs with several treatments

For a
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
fit of a design with several treatments (class `solomon_ngroup`), name
the comparison to test with `comparison`, such as `"RP vs Control"`; it
may be left out only when the fit has a single comparison. The test uses
that comparison's estimate of the chosen contrast and its standard
error. It is not adjusted for the other comparisons of the design. For
the pretest effects, `comparison` names the condition: a treatment for
`"Pretest effect | treated"`; the control and `"All conditions"` (for
`"Pretest main effect"`) are chosen automatically.

## References

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. https://doi.org/10.1002/bimj.201900297

Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362. https://doi.org/10.1177/1948550617697177

Lakens, D., Scheel, A. M., & Isager, P. M. (2018). Equivalence testing
for psychological research: A tutorial. *Advances in Methods and
Practices in Psychological Science, 1*(2), 259–269.
https://doi.org/10.1177/2515245918770963

Murphy, K. R., & Myors, B. (1999). Testing the hypothesis that
treatments have negligible effects: Minimum-effect tests in the general
linear model. *Journal of Applied Psychology, 84*(2), 234–248.
https://doi.org/10.1037/0021-9010.84.2.234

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
data(solomon_example)
fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))

# Illustrative bounds only: half a standard deviation (5 points) on this
# test. In a real study, justify the smallest effect size of interest and
# fix the bounds before examining the data.
equivalence_solomon(fit, bounds = 5)
#> Solomon equivalence test (TOST)
#> Contrast: Pretest x Treatment, adjusted for the pretest
#> Equivalence bounds (outcome units): [-5.000, 5.000]; alpha = 0.05
#> Inference: HC3 heteroskedasticity-consistent; t tests (df = 115)
#> 
#> Estimate = -1.940 (SE = 3.168)
#> 90% CI [-7.193, 3.313] (equivalence); 95% CI [-8.214, 4.335] (test against zero)
#> 
#> Lower bound test:   t(115) = 0.97, p = 0.168
#> Upper bound test:   t(115) = -2.19, p = 0.015
#> Equivalence (TOST): p = 0.168
#> Test against zero:  t(115) = -0.61, p = 0.541
#> 
#> Conclusion: Inconclusive: the contrast is neither different from zero nor
#>   statistically equivalent.
#> Equivalence bounds must be justified and fixed before the data are examined;
#> see ?equivalence_solomon.

# A six-group design: test one comparison at a time. The bounds here are
# again illustrative only.
fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                        control = "Control", data = mai2020)
equivalence_solomon(fit6, bounds = 0.3, comparison = "RP vs Control")
#> Solomon equivalence test (TOST)
#> Contrast: Pretest x Treatment, adjusted for the pretest
#> Comparison: RP vs Control
#> Equivalence bounds (outcome units): [-0.300, 0.300]; alpha = 0.05
#> Inference: HC3 heteroskedasticity-consistent; t tests (df = 126)
#> 
#> Estimate = -0.290 (SE = 0.156)
#> 90% CI [-0.549, -0.030] (equivalence); 95% CI [-0.599, 0.020] (test against zero)
#> 
#> Lower bound test:   t(126) = 0.07, p = 0.474
#> Upper bound test:   t(126) = -3.77, p = <.001
#> Equivalence (TOST): p = 0.474
#> Test against zero:  t(126) = -1.85, p = 0.066
#> 
#> Conclusion: Inconclusive: the contrast is neither different from zero nor
#>   statistically equivalent.
#> Equivalence bounds must be justified and fixed before the data are examined;
#> see ?equivalence_solomon.
```
