# Marginal Solomon contrasts for binary and count outcomes

**\[stable\]** Estimates the Solomon contrasts for a binary outcome as
risk differences, risk ratios, or odds ratios, and for a count outcome
as rate differences or rate ratios, comparing marginal risks or rates in
every cell.

## Usage

``` r
marginal_solomon(
  fit,
  scale = c("difference", "ratio", "odds_ratio"),
  method = c("bootstrap", "delta", "cluster_summary"),
  R = 999,
  seed = NULL,
  conf_level = fit$conf_level,
  pretest_center = fit$pretest_center
)
```

## Arguments

- fit:

  A fit from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  with `family = binomial()` (logit link), `family = poisson()` (log
  link), or `family = "negative_binomial"`, with HC3 or model-based
  covariance, or, for binary outcomes, CR2 covariance. Designs with
  several treatments are not supported; see
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
  A fit made by an earlier version of solomonR, which stored a character
  covariate as character, stops with an error of class
  `solomonR_collation_error` when the collation in force sorts that
  covariate's values, among the participants the model used, in a
  different order than the R session that made the fit, whatever
  contrasts the fit was made under (issue \#170). Refit it, or analyze
  it under that collation. `method = "cluster_summary"` does not use the
  covariates and does not stop.

- scale:

  One or more of `"difference"`, `"ratio"`, and, for binary outcomes,
  `"odds_ratio"`. For count outcomes the default is
  `c("difference", "ratio")`.

- method:

  `"bootstrap"` (default for binary outcomes), `"delta"` (the only
  method for count outcomes, and the default for clustered fits), or
  `"cluster_summary"` (clustered binary fits, risk differences only; see
  Clustered fits).

- R:

  Number of bootstrap resamples (at least 99). Default 999.

- seed:

  Optional integer seed for the bootstrap. The global random number
  state is restored afterwards.

- conf_level:

  Confidence level. Defaults to the fit's.

- pretest_center:

  For a fit with a pretest covariate, the pretested participants the
  pretested cells are standardized over (issue \#135): `"analyzed"`, the
  pretested participants in the model; or `"observed"`, every pretested
  participant with a pretest and the model's other covariates, with or
  without an outcome or a recorded condition, except those with a
  covariate level that no participant in the model has (see "Missing
  outcomes" in Details). Defaults to the fit's `pretest_center`
  (`"analyzed"` for fits made before it existed). The centering constant
  itself plays no role.

## Value

An object of class `solomon_marginal`, a list with:

- `effects`: one row for each scale and contrast, in the columns
  `scale`, `contrast`, `estimate`, `std.error`, `statistic`, `df`,
  `p.value`, `conf.low`, and `conf.high`. On each scale the rows are the
  four treatment contrasts, `ATE (avg over pretest)`,
  `Pretest x Treatment`, `Treatment | pretested`, and
  `Treatment | unpretested`, followed by the three pretest effects,
  `Pretest effect | control`, `Pretest effect | treated`, and
  `Pretest main effect`; `method = "cluster_summary"` gives the four
  treatment contrasts. The estimate and the interval are on the
  reporting scale (a difference or a ratio). The standard error and the
  test statistic are on the analysis scale, the difference or the log of
  the ratio, so for a ratio `statistic` is `log(estimate) / std.error`.
  `df` is `Inf` for a normal reference distribution, which every fit
  without CR2 covariance uses.

- `conf_level`: the confidence level of the intervals.

- `risks` (binary outcomes) or `rates` (counts, per unit of exposure):
  the value in each of the four cells (`cell`, `treat`, `pretested`, and
  `risk` or `rate`). The other of the two is `NULL`.

- `outcome`: `"binary"` or `"count"`.

- `method`: the method of inference, and `vcov`, a description of the
  covariance the delta method used (`NA` for the other methods).

- `hc3_leverage`: with `method = "delta"` and a fit whose `hc3_leverage`
  names participants whose leverage is 1, their row numbers; absent
  otherwise.

- `R` and `failures`: with `method = "bootstrap"`, the number of
  resamples and the number that failed.

- `dispersion` and `theta`: as in the fit.

- `pretest_adjusted`: whether the fit adjusted for the pretest.

- `pretest_center`: the set the pretested cells were standardized over,
  `"analyzed"` or `"observed"`. Absent with
  `method = "cluster_summary"`, which uses neither set, so that
  `pretest_center` is ignored there.

- `standardized`: the numbers of pretested participants each set holds
  (`analyzed` and `observed`), with those that
  `missing_pretest = "indicator"` keeps without a pretest, who are in
  both and whose number `n_missing_pretest` gives; of those outside the
  model, how many have no outcome (`no_outcome`) and, when there are
  any, how many have no recorded condition, with an outcome or without
  (`no_condition`, the last number); and how many pretested participants
  with a pretest are outside the model and left out of the `observed`
  set because they lack a covariate (`missing_covariate`, whatever their
  other covariates) or else have a covariate level that no participant
  in the model has (`unseen_level`). Absent with
  `method = "cluster_summary"`.

- `attrition`: each Solomon group's `n`, outcomes missing
  (`posttest_missing`), and `share`, from the fit, for the attrition
  line of the print and the report; `NULL` for fits made before 1.0.0.

- `pretest_sensitivity`: for a fit with a pretest covariate, every
  contrast under both sets, a list with `effects` (keyed by `scale` and
  `center`; the other set's standard errors and intervals are `NA` under
  the bootstrap), `difference` (the estimates under the `analyzed` and
  `observed` sets and their `difference`), `differ`, and `note`, which
  says when the standard errors of the other set are not given for want
  of clusters (CR2 fits), and how many pretested participants were left
  out of the `observed` set and why (`NULL` when neither applies);
  `NULL` without a pretest covariate and with
  `method = "cluster_summary"`. Outside the stable interface (see
  [solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md)).

- `design` and `clusters` (the number of clusters in each cell), with
  `method = "cluster_summary"`.

- `missing_pretest`, `n_missing_pretest`, `missing_pretest_share`, and
  `missing_pretest_arm_check`: as in the fit (see "Pretested
  participants without a pretest" there); absent for fits made before
  they existed. `missing_pretest_covariate_rows` and
  `missing_pretest_exposure_rows`, the second with
  `missing_pretest_exposure_covariate`, also as in the fit, are here
  only when they are not empty.

- `missing_pretest_sensitivity`: when a pretested participant analyzed
  lacks a pretest, a list with `effects` (each pretest effect on each
  `scale`, `kept` and `dropped`, and their `difference`) and the fit's
  `posttests`, `separation`, `one`, and, if it has it, `separated_by`;
  otherwise `NULL`. Outside the stable interface (see
  [solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md)).

- `indicator_refits`: with `method = "bootstrap"` and a fit with the
  indicator, the number of resamples refitted without it because they
  drew no participant kept without a pretest (`none_kept`), and the
  number whose kept participants all had the same outcome
  (`shared_outcome`). The resamples that failed are counted in
  `failures`.

- `sensitization_check`: for a fit with a pretest covariate (see
  "Standardized and unadjusted contrasts"), a list with `estimates`
  (Pretest x Treatment and Treatment \| pretested on each `scale`,
  `"standardized"` and `"unadjusted"` in `analysis`, in the columns of
  an effects table), `missing` (whether an outcome is missing), `arms`
  and `tests` (the selection diagnostic of the fit's
  `sensitization_check`), `unpretested_complete`, `covariates`,
  `exposure`, `family`, and `contrast` (those of the fit's
  `sensitization_check`), `method` (`"delta"`, that of the unadjusted
  rows), `failed` (whether the fit without the pretest failed, in which
  case those rows are `NA`), and, only when the fit left out a
  participant for a missing exposure, `missing_exposure`, `TRUE`; absent
  otherwise, and for fits made before it existed. Outside the stable
  interface (see
  [solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md)).

The `effects` table, `conf_level`, and
[`tidy()`](https://juhalt.github.io/solomonR/reference/solomon_output.md),
which returns the table, are the stable interface of the result; see
[solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md).

## Details

A logistic model that adjusts for the pretest estimates, among pretested
participants, a treatment effect conditional on the pretest, but among
unpretested participants a marginal effect, because they have no
pretest. Odds ratios are noncollapsible: when the pretest predicts the
outcome, a conditional and a marginal odds ratio differ even without
confounding (Daniel et al., 2021). The logit-scale Pretest x Treatment
contrast of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
can therefore be nonzero when there is no sensitization. This function
compares like with like.

Marginal risks are estimated by standardization (Daniel et al., 2021;
Localio et al., 2007). In the pretested cells, each pretested
participant's risk is predicted under treatment and under control from
the fitted logistic model and averaged over all pretested participants.
In the unpretested cells the same is done over the unpretested
participants; without covariates, these are the observed cell
proportions. The contrasts are then:

- `Treatment | pretested` and `Treatment | unpretested`: the treatment
  effect within each pretest condition;

- `Pretest x Treatment`: their difference on the chosen scale (a
  difference of risk differences, or a ratio of risk ratios or of odds
  ratios);

- `ATE (avg over pretest)`: the effect in a population with equal
  numbers of pretested and unpretested participants, computed from the
  averaged risks;

- `Pretest effect | control` and `Pretest effect | treated`: the
  pretested cell compared with the unpretested cell, among control and
  among treated participants (issue \#104);

- `Pretest main effect`: the pretest effect in a population with equal
  numbers of treated and control participants, computed from the
  averaged risks.

The pretest effects compare two different sets of participants, because
the unpretested participants have no pretest from which to predict their
risk had they been pretested. Each set is standardized over its own
participants, and with random assignment both estimate the same
population: the expected pretest of the unpretested participants equals
that of the pretested ones (Solomon, 1949, p. 141). Both risks are then
marginal, so the comparison is on a common scale, unlike the link-scale
pretest effects of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

**Missing outcomes** (issue \#135). When outcomes are missing, the
pretested cells can be standardized over two sets of pretested
participants, which `pretest_center` chooses, as it chooses the center
of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
(see "The pretest effect when posttests are missing" there, for what
each assumes): by default over the pretested participants in the model
(`"analyzed"`), or over every pretested participant with a pretest and
the model's covariates (`"observed"`). The `"observed"` set leaves out a
participant outside the model whose risks (or rates) cannot be
predicted: one who lacks a covariate, which the model needs, or one
whose factor, character, or ordered covariate has a level that no
participant in the model has (issue \#171), for which the model has no
coefficient. Such a participant is in the observed center of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
but not in this set. `standardized` counts them; one who lacks a
covariate is counted as such, whatever their other covariates. The
print,
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
and `pretest_sensitivity$note` say how many were left out and why,
naming the covariates they lack and every level the model does not have.
Where the print and the report name the `"observed"` set, they then give
it as, for example, "97 of the 100 pretested participants with a
pretest": in the lines on both sets, which they give when the two sets
differ, and in the first line of the print at
`pretest_center = "observed"`. When no participant beyond the model is
left in the `"observed"` set, the two sets are the same; the report then
names neither set, nor does the print at the default center, so only the
note gives the number left out. The default does not use these
participants. On the risk or rate scale the choice moves Treatment \|
pretested, the average treatment effect, and Pretest x Treatment as well
as the pretest effects, because a marginal risk depends on the
participants it is averaged over; only Treatment \| unpretested does not
move. Whenever the two sets differ, the print gives the moved contrasts
under both, with their difference, and `pretest_sensitivity` returns
every contrast under both: with full inference for the other set under
the delta method, and estimates only under the bootstrap, so that the
resamples are those of the set used. No delta line is given on these
scales, because no verified source gives one there.

**Standardized and unadjusted contrasts** (issue \#143). For a fit with
a pretest covariate, the result also gives Pretest x Treatment and
Treatment \| pretested from the observed proportions (or rates) of the
four groups among the participants analyzed: the unadjusted 2 x 2
contrasts, with delta-method standard errors from the fit without the
pretest and the covariates, beside the standardized ones, whatever
`method` is. For a fit with covariates, the unadjusted Pretest x
Treatment of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
is another contrast, because its model keeps them. So it is for a
negative-binomial fit with an exposure: the rates that model estimates
need not equal the observed ones, because it weights participants with
different exposures otherwise. (The rates of a Poisson or quasi-Poisson
fit without covariates equal them.) For a fit with
`sensitization_contrast = "unadjusted"`, the unadjusted contrast is the
one named as primary, and `effects` still gives the standardized one;
the print and
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
say so. The reporting guidance asks for unadjusted and adjusted
estimates side by side (Moher et al., 2010, item 18). Treatment \|
pretested is standardized over the pretested participants, while
Treatment \| unpretested has no pretest to standardize over, so when
treatment changes who drops out the standardized Pretest x Treatment
carries the unpretested contrast's selection, and the unadjusted one is
protected when both pretest conditions of each arm lose the same kinds
of participants; see "Pretest x Treatment when posttests are missing" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
In the simulation study described there, with a binary outcome and loss
by baseline in the control groups only, the unadjusted Pretest x
Treatment and the unadjusted pretest effects were unbiased as risk
differences; the study does not judge their tests or intervals. When the
fit dropped participants without a pretest, the unadjusted contrasts
also assume that these would have had the same mean outcome as the
others of their pretested group. Both contrasts are marginal, so they
compare like with like on every scale (Daniel et al., 2021). When
outcomes are missing, the print adds what each compares and the
selection shifts of the pretested arms. No bias of the standardized
contrasts is given on these scales, because no linear identity or
verified source supplies one. Fits made before this element existed give
it neither.

Sensitization depends on the scale: an effect can be modified on the
risk-difference scale and not on the ratio scale, or the reverse. Report
the scale with every result.

Intervals use a nonparametric bootstrap by default, resampling
participants within each of the four Solomon cells and reporting
percentile intervals; Daniel et al. (2021) and Localio et al. (2007)
found the bootstrap performed better than the delta method, which is
available as `method = "delta"` (using the fit's covariance matrix, with
covariates held fixed). p-values use the bootstrap or delta-method
standard error on the analysis scale: risk differences, log risk ratios,
or log odds ratios.

Bootstrap resamples in which the logistic fit fails are excluded and
counted: those with a Solomon cell of only events or only non-events, a
fitted probability within 1e-8 of 0 or 1, a design not of full rank (as
when a resample lacks a level of a factor or makes nearly collinear
covariates collinear), or no convergence in 25 iterations by the rule of
[`stats::glm.control()`](https://rdrr.io/r/stats/glm.control.html). When
more than 10% fail, intervals are not reported, and the warning gives
the failures by reason. Each resample is refitted by iteratively
reweighted least squares from the model's coefficients, with full steps.
Where a step takes fitted probabilities to 0 or 1, the refit stops and
the resample fails;
[`stats::glm.fit()`](https://rdrr.io/r/stats/glm.html) would instead
halve a step that makes the deviance infinite (Marschner, 2011). So a
fitted probability near 0 or 1 comes from complete or quasicomplete
separation (Albert & Anderson, 1984) or near separation, from an extreme
covariate value, or from a refit that diverged. A refit that does not
converge is fitted again with the intercept, the pretesting indicator,
the pretest, and the covariates replaced by the orthonormal columns of
their QR decomposition (Golub, 1965). These span the same space, and the
treatment terms are kept, so in exact arithmetic it is the same fit
(Green, 1984). With nearly collinear covariates, rounding error can keep
a refit from converging, and the new columns let it converge. The new
columns are formed whenever
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
fitted the model, since it stops at a term collinear with the others. A
refit whose design is not of full rank at the tolerance of
[`qr()`](https://rdrr.io/r/base/qr.html) (1e-11) is not fitted again,
and the resample counts as failed. In the new columns, a direction that
a resample makes collinear is carried only by rounding error, and a
refit could converge on it. Rounding error can also keep a design that
is not of full rank above that tolerance, as when a covariate is
computed from others, such as a time of testing that is the time of
enrollment plus a delay, with the times in seconds. So before a refit
that did not converge is fitted again, its resample is checked by the
collinearity check of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
(see "Covariates" there), applied to the rows of the resample with the
weights and rounding error of the model's own fit: a resample on whose
rows a term is collinear with the others by that check counts as failed,
as a design not of full rank, and is not fitted again. A refit that
converged is not checked. Just inside that check, rounding error can
also make nearly collinear covariates collinear on some resamples, at
the tolerance of [`qr()`](https://rdrr.io/r/base/qr.html) or by the
check, and those resamples fail too, though an exact reparameterization
of the covariates would fit them. A resample can also fail as a design
not of full rank when only one of its participants departs from a
relation that holds among the covariates of all the others: the refit
moves that participant's fitted probability toward the observed outcome,
and the participant's weight in the refit vanishes before the
probability comes within 1e-8 of 0 or 1. The new columns cannot help
with a treatment term nearly collinear with the other terms, because the
contrasts are read from the treatment coefficients. They are computed in
floating point, so they span the old ones only to within about the unit
roundoff times the condition number of the columns they replace (Higham,
2002, Theorem 19.4 and Chapter 20). A refit in them is accurate to about
that, as the model's own fit is, and a resample with a fitted
probability near the 1e-8 limit can be counted as failed, or not,
differently than in exact arithmetic. For the refits that still do not
converge, the warning gives the largest condition number of their
weighted design: the rounding error of each step grows with it (Higham,
2002, Chapter 20). A bootstrap whose refits all converge is computed as
before.

**Pretested participants without a pretest.** For a fit with
`missing_pretest = "indicator"`, the default of logistic and Poisson
fits (see "Pretested participants without a pretest" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)),
the pretested cells average the predictions of the pretested
participants analyzed, each at their own value of the indicator, so they
describe all the pretested participants analyzed, with a pretest or
without; on the risk and rate scales that is the indicator at its mean.
With `pretest_center = "observed"` and pretested participants with a
pretest outside the model, the pretested cells are standardized in two
strata: the participants kept without a pretest weigh their share, m, of
the pretested participants analyzed, and every pretested participant
with a pretest, in the model or not, weighs 1 - m. On the identity scale
that reproduces the fit's shift between the centers, and the result does
not depend on whether the data keep rows without an outcome. The two
strata are a judgment, by analogy with the fit (the decision record
posted on issue \#142, section 5). The delta method stacks the means of
the strata and m with the model's estimating equations (Stefanski &
Boos, 2002). The participants kept then stand for those analyzed only,
so the pretested cells are off even when pretests were lost completely
at random; `missing_pretest = "drop"` is right in that case (see "The
observed center" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).
The print and
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
say so, also of the contrasts under `"observed"` that they give beside
those of the default.

With exactly one participant kept without a pretest, the indicator fits
that participant exactly, at a leverage of 1. For a count fit under HC3,
the contrasts that weight that participant's own rate then have no
standard error, test, or interval: the pretest effects on both scales,
the rate differences of Treatment \| pretested, Pretest x Treatment, and
the average treatment effect, and the rate ratio of the average
treatment effect. The rate ratios of the other two keep theirs, because
the indicator cancels in them. The print says why; `robust = "none"` in
the fit gives all of them. This does not arise when that participant's
count is 0, nor in a logistic fit, because the outcome of a single
participant is then separated (below).

The bootstrap's refits treat the indicator by what a resample holds. A
resample that draws no participant kept without a pretest is refitted
without the indicator, as a fit without such participants is; before, it
failed as a design not of full rank. When every kept participant in a
resample has the same outcome, the indicator's coefficient has no finite
estimate (Albert & Anderson, 1984). Their fitted risks are then set to
that outcome, the limit of the maximum-likelihood fit, and the other
participants are refitted without them, so the checks of a refit above
apply to the others' fitted risks. The same limit gives the estimates
when the kept participants of the data share an outcome.
`indicator_refits` counts the resamples each rule took. The rule is a
derivation in the decision record; the validation study below used it.

**What the validation study of issue \#142 found.** It had 24 scenarios
with a binary outcome and 24 with a count, with 5,000 data sets each, 50
or 200 participants per group, and 15% or 33% of the pretests missing,
completely at random or by the pretest, with no posttest lost or some
lost by baseline alike in all groups; see the article "Missing Pretests:
Validating the Default". The default met the rules posted before the run
on both scales. The numbers here are for all seven contrasts; the rules,
and the counts in the article, leave out Treatment \| unpretested:

- **Logistic fits** (the bootstrap with 999 resamples). No risk
  difference was off by more than 0.005 and no log risk ratio by more
  than 0.018. The 95% intervals held the true value in 93.3% to 95.4% of
  the data sets, and the tests of a true effect of 0 rejected in 4.9% to
  6.3%. In 51% of the cases the coverage was below 95% by a one-sided
  binomial test at .05, where chance would give 5%, so these intervals
  are slightly too narrow. That comes from the bootstrap, not from the
  missing pretests: on average they held the true value in 94.4% of the
  data sets with 50 participants per group and 94.6% with 200, and in
  94.4% and 94.6% when every pretest was observed. The lowest coverage
  was a documented limitation of the study: Treatment \| pretested with
  50 per group, 15% of the pretests lost by the pretest, and posttests
  lost by baseline, 93.3% for the risk difference and 93.5% for the risk
  ratio, against 93.4% and 93.6% with every pretest observed.

- **Poisson fits** (the delta method). No log rate ratio was off by more
  than 0.010, and no rate difference by more than 0.032, with a mean
  count of 3 in the untreated, unpretested group. The intervals held the
  true value in 94.2% to 96.0% of the data sets, and the tests rejected
  in 4.0% to 5.8%.

- **With `missing_pretest = "drop"`** and pretests lost by the pretest,
  the pretest effects were off by up to 0.075 as risk differences and
  0.19 as log risk ratios, and by up to 0.46 as rate differences and
  0.10 as log rate ratios.

The study did not try binary or count outcomes when the loss of pretests
depended on the treatment condition. For linear fits the default is then
badly biased; "Pretested participants without a pretest" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
gives the size and what to do.

Whenever a pretested participant analyzed lacks a pretest, under either
handling, the print gives the pretest effects on each scale with them
kept and dropped, the second from a fit of the other handling
standardized in the same way, and `missing_pretest_sensitivity` returns
them.

For the pretest effects, the pretested and the unpretested risks are
standardized over different participants, so the sampling variance of
each standardization does not cancel, as it does for the treatment
contrasts, which standardize both arms over the same participants. The
delta method therefore adds it for the pretest effects, with its
covariance with the coefficients under HC3 or CR2 covariance, by
stacking the estimating equations of the standardized means with those
of the model (Stefanski & Boos, 2002), as
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
does for the mean pretest; for clustered fits, the degrees of freedom
are combined by the Welch-Satterthwaite formula (Satterthwaite, 1946;
Welch, 1947). The bootstrap resamples participants and so includes this
variance.

Under HC3, a delta-method contrast that depends on a participant whose
leverage is 1 has an `NA` standard error, interval, and p-value, as in
the fit (see "HC3 at leverage 1" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).

Count outcomes: for a fit with `family = poisson()` or
`family = "negative_binomial"`, rates per unit of exposure are
standardized in the same way and compared as rate differences or rate
ratios. Log-link rate ratios are collapsible (Daniel et al., 2021), so
without other covariates the rate ratios of Treatment \| pretested, of
Treatment \| unpretested, and of the Pretest x Treatment adjusted for
the pretest agree with the fitted model's coefficients. That of the
average treatment effect need not, because it compares averaged rates,
and the model averages log rates. Rate differences depend on the
covariate distribution. The pretest effects' rate ratios do not agree
with the model's pretest effects when the pretest is a covariate,
because the model compares a rate at the mean pretest with a marginal
rate. For counts, intervals use the delta method with the fit's (by
default robust HC3) covariance, which Cameron and Trivedi (2013)
recommend under overdispersion; a bootstrap for counts has not been
evaluated and is not offered. The fit's Pearson dispersion statistic,
and for negative-binomial fits the estimated theta, are printed for
description. No published Solomon study with a count outcome has been
identified, so this use of count-data methods is a solomonR extension.

Clustered fits: for binary outcomes fitted with `robust = "CR2"`, the
delta-method standard errors use the CR2 cluster-robust covariance (Bell
& McCaffrey, 2002), and intervals and tests use the t distribution with
Satterthwaite degrees of freedom for the delta method's linear
approximation (Pustejovsky & Tipton, 2018). Applying those degrees of
freedom to the linearized contrast is a solomonR extension. Only the
delta method is offered, because the bootstrap resamples participants
rather than clusters, and a classed warning flags degrees of freedom
below 4 (Tipton, 2015).

In the package's simulation of cluster-randomized Solomon designs (issue
\#64; 4 to 47 clusters per cell or arm, intracluster correlations of
0.02 and 0.10), these intervals met the coverage and Type I error
tolerances for risk differences in 140 of 144 scenario-contrasts and for
odds ratios in 137 of 144. The four risk-difference shortfalls, with
coverage from 0.935 to 0.961, all had an intracluster correlation of
0.10: 4 or 10 clusters per arm with pretesting assigned within clusters,
15 and 47 clusters per arm with pretesting within clusters, and 15, 15,
47, and 47 clusters per cell. Risk-ratio intervals met the tolerances in
111 of 144 and were conservative with 4 clusters per cell or arm
(coverage up to 0.973). A normal reference distribution undercovered
(coverage down to 0.880), so it is not used for clustered fits.

In the three shortfalls with pretesting assigned within clusters, the
unweighted comparison of cluster-level summaries (Hayes & Moulton, 2017,
pp. 211–215) met the tolerances, so a cluster-level analysis is the
recommended alternative for risk differences in such designs when
clustering is strong. `method = "cluster_summary"` computes it, as the
study did: the unweighted mean of the cluster proportions in each arm,
compared with a t interval that uses separate variances and
Satterthwaite degrees of freedom. It gives the four treatment contrasts
only, the comparisons of treated and control clusters that the study
validated. With pretesting assigned within clusters, each cluster
contributes its pretested and unpretested proportions, and treated and
control clusters are compared. It warns when an arm has fewer than four
clusters, the minimum Hayes and Moulton (2017, p. 128) recommend. The
differences were small, and the cluster-level comparison met the
tolerances less often across all scenarios (119 of 144), mostly by
covering more than 96% of the time with 4 clusters per cell or arm.
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
gives a cluster-level randomization test. Clustered count fits have not
been validated and are refused; for them, the log rate-ratio contrasts
of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with CR2 covariance and
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
account for clustering. With `method = "cluster_summary"`, a fit made by
an earlier version of solomonR whose clusters include an empty ID (`""`
or only white space) for a participant in the model, which CR2 fits now
refuse, stops with an error of class `solomonR_cluster_error`.

The package's simulation validation of this function is described on
issue \#43 (binary outcomes), issue \#44 (count outcomes), issue \#62
(negative-binomial fits), and issue \#64 (clustered fits).

## References

Albert, A., & Anderson, J. A. (1984). On the existence of maximum
likelihood estimates in logistic regression models. *Biometrika, 71*(1),
1–10. https://doi.org/10.1093/biomet/71.1.1

Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard
errors for linear regression with multi-stage samples. *Survey
Methodology, 28*(2), 169–181.

Cameron, A. C., & Trivedi, P. K. (2013). *Regression analysis of count
data* (2nd ed.). Cambridge University Press.
https://doi.org/10.1017/CBO9781139013567

Campbell, D. T. (1957). Factors relevant to the validity of experiments
in social settings. *Psychological Bulletin, 54*(4), 297–312.
https://doi.org/10.1037/h0040950

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. https://doi.org/10.1002/bimj.201900297

Golub, G. (1965). Numerical methods for solving linear least squares
problems. *Numerische Mathematik, 7*(3), 206–216.
https://doi.org/10.1007/BF01436075

Green, P. J. (1984). Iteratively reweighted least squares for maximum
likelihood estimation, and some robust and resistant alternatives.
*Journal of the Royal Statistical Society: Series B (Methodological),
46*(2), 149–170. https://doi.org/10.1111/j.2517-6161.1984.tb01288.x

Hayes, R. J., & Moulton, L. H. (2017). *Cluster randomised trials* (2nd
ed.). Chapman and Hall/CRC. https://doi.org/10.4324/9781315370286

Higham, N. J. (2002). *Accuracy and stability of numerical algorithms*
(2nd ed.). Society for Industrial and Applied Mathematics.
https://doi.org/10.1137/1.9780898718027

Localio, A. R., Margolis, D. J., & Berlin, J. A. (2007). Relative risks
and confidence intervals were easily computed indirectly from
multivariable logistic regression. *Journal of Clinical Epidemiology,
60*(9), 874–882. https://doi.org/10.1016/j.jclinepi.2006.12.001

Marschner, I. C. (2011). glm2: Fitting generalized linear models with
convergence problems. *The R Journal, 3*(2), 12–15.
https://doi.org/10.32614/RJ-2011-012

Moher, D., Hopewell, S., Schulz, K. F., Montori, V., Gøtzsche, P. C.,
Devereaux, P. J., Elbourne, D., Egger, M., & Altman, D. G. (2010).
CONSORT 2010 explanation and elaboration: Updated guidelines for
reporting parallel group randomised trials. *BMJ, 340*, Article c869.
https://doi.org/10.1136/bmj.c869

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. https://doi.org/10.1080/07350015.2016.1247004

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
https://doi.org/10.2307/3002019

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
https://doi.org/10.1037/h0062958

Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation.
*The American Statistician, 56*(1), 29–38.
https://doi.org/10.1198/000313002753631330

Tipton, E. (2015). Small sample adjustments for robust variance
estimation with meta-regression. *Psychological Methods, 20*(3),
375–393. https://doi.org/10.1037/met0000011

Welch, B. L. (1947). The generalization of "Student's" problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. https://doi.org/10.1093/biomet/34.1-2.28

## See also

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
[`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md)

## Examples

``` r
d <- solomon_example
d$passed <- as.integer(d$y_post > 55)
fit <- with(d, fit_solomon_glm(passed, treat, pretested, y_pre,
                               family = binomial()))
#> Warning: With the logit link and a pretest covariate, the Pretest x Treatment contrast compares a treatment effect conditional on the pretest (pretested participants) with a marginal one (unpretested participants). These differ whenever the pretest predicts the outcome, even without sensitization (Daniel et al., 2021). Use marginal_solomon() to compare the effects on a common scale.
marginal_solomon(fit, method = "delta")
#> Marginal Solomon contrasts for a binary outcome
#> Risks standardized over the pretest among pretested participants.
#> 95% delta-method intervals (HC3 heteroskedasticity-consistent; normal-reference tests covariance).
#> 
#> Marginal risks:
#>                    cell  risk
#>    Pretested, treatment 0.538
#>      Pretested, control 0.499
#>  Unpretested, treatment 0.533
#>    Unpretested, control 0.300
#> 
#> Risk difference:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    0.136   -0.027     0.300   0.102
#>       Pretest x Treatment   -0.194   -0.521     0.132   0.244
#>     Treatment | pretested    0.039   -0.170     0.249   0.715
#>   Treatment | unpretested    0.233   -0.017     0.484   0.068
#>  Pretest effect | control    0.199   -0.042     0.440   0.106
#>  Pretest effect | treated    0.004   -0.242     0.251   0.972
#>       Pretest main effect    0.101   -0.080     0.283   0.272
#> 
#> Risk ratio:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    1.341    0.934     1.926   0.112
#>       Pretest x Treatment    0.607    0.278     1.321   0.208
#>     Treatment | pretested    1.078    0.717     1.622   0.717
#>   Treatment | unpretested    1.778    0.916     3.450   0.089
#>  Pretest effect | control    1.662    0.858     3.221   0.132
#>  Pretest effect | treated    1.008    0.636     1.599   0.972
#>       Pretest main effect    1.244    0.840     1.841   0.276
#> 
#> Odds ratio:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    1.734    0.888     3.387    0.11
#>       Pretest x Treatment    0.439    0.110     1.746    0.24
#>     Treatment | pretested    1.169    0.505     2.709    0.72
#>   Treatment | unpretested    2.667    0.890     7.986    0.08
#>  Pretest effect | control    2.321    0.805     6.692    0.12
#>  Pretest effect | treated    1.018    0.377     2.745    0.97
#>       Pretest main effect    1.506    0.722     3.138    0.27
#> 
#> Pretest x Treatment and Treatment | pretested, standardized and unadjusted
#>   Risk difference:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized       -0.19   [-0.52, 0.13]
#>     Pretest x Treatment, unadjusted         -0.20   [-0.56, 0.16]
#>     Treatment | pretested, standardized      0.04   [-0.17, 0.25]
#>     Treatment | pretested, unadjusted        0.03   [-0.23, 0.29]
#>   Risk ratio:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized        0.61   [0.28, 1.32]
#>     Pretest x Treatment, unadjusted          0.60   [0.26, 1.38]
#>     Treatment | pretested, standardized      1.08   [0.72, 1.62]
#>     Treatment | pretested, unadjusted        1.07   [0.64, 1.77]
#>   Odds ratio:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized        0.44   [0.11, 1.75]
#>     Pretest x Treatment, unadjusted          0.43   [0.09, 1.95]
#>     Treatment | pretested, standardized      1.17   [0.50, 2.71]
#>     Treatment | pretested, unadjusted        1.14   [0.40, 3.26]
#>   The unadjusted contrasts compare the observed proportions of the four groups
#>   among the participants analyzed, with delta-method standard errors from the
#>   fit without the pretest.
#> 
#> Sensitization depends on the scale; report the scale with every result.
# \donttest{
# Not run in every check: 499 bootstrap refits take some seconds.
marginal_solomon(fit, R = 499, seed = 1)
#> Marginal Solomon contrasts for a binary outcome
#> Risks standardized over the pretest among pretested participants.
#> 95% percentile intervals from 499 cell-stratified bootstrap resamples (0 failed).
#> 
#> Marginal risks:
#>                    cell  risk
#>    Pretested, treatment 0.538
#>      Pretested, control 0.499
#>  Unpretested, treatment 0.533
#>    Unpretested, control 0.300
#> 
#> Risk difference:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    0.136   -0.026     0.281   0.090
#>       Pretest x Treatment   -0.194   -0.507     0.115   0.234
#>     Treatment | pretested    0.039   -0.155     0.230   0.705
#>   Treatment | unpretested    0.233    0.000     0.433   0.061
#>  Pretest effect | control    0.199   -0.021     0.428   0.089
#>  Pretest effect | treated    0.004   -0.225     0.242   0.972
#>       Pretest main effect    0.101   -0.056     0.281   0.254
#> 
#> Risk ratio:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    1.341    0.942     1.934    0.11
#>       Pretest x Treatment    0.607    0.265     1.226    0.22
#>     Treatment | pretested    1.078    0.748     1.580    0.72
#>   Treatment | unpretested    1.778    1.000     3.886    0.10
#>  Pretest effect | control    1.662    0.952     3.705    0.14
#>  Pretest effect | treated    1.008    0.646     1.642    0.97
#>       Pretest main effect    1.244    0.882     1.945    0.27
#> 
#> Odds ratio:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    1.734    0.899     3.244   0.099
#>       Pretest x Treatment    0.439    0.103     1.578   0.248
#>     Treatment | pretested    1.169    0.519     2.594   0.713
#>   Treatment | unpretested    2.667    1.000     7.848   0.084
#>  Pretest effect | control    2.321    0.918     7.382   0.117
#>  Pretest effect | treated    1.018    0.397     2.753   0.973
#>       Pretest main effect    1.506    0.800     3.234   0.267
#> 
#> Pretest x Treatment and Treatment | pretested, standardized and unadjusted
#>   Risk difference:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized       -0.19   [-0.51, 0.12]
#>     Pretest x Treatment, unadjusted         -0.20   [-0.56, 0.16]
#>     Treatment | pretested, standardized      0.04   [-0.15, 0.23]
#>     Treatment | pretested, unadjusted        0.03   [-0.23, 0.29]
#>   Risk ratio:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized        0.61   [0.26, 1.23]
#>     Pretest x Treatment, unadjusted          0.60   [0.26, 1.38]
#>     Treatment | pretested, standardized      1.08   [0.75, 1.58]
#>     Treatment | pretested, unadjusted        1.07   [0.64, 1.77]
#>   Odds ratio:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized        0.44   [0.10, 1.58]
#>     Pretest x Treatment, unadjusted          0.43   [0.09, 1.95]
#>     Treatment | pretested, standardized      1.17   [0.52, 2.59]
#>     Treatment | pretested, unadjusted        1.14   [0.40, 3.26]
#>   The unadjusted contrasts compare the observed proportions of the four groups
#>   among the participants analyzed, with delta-method standard errors from the
#>   fit without the pretest.
#> 
#> Sensitization depends on the scale; report the scale with every result.
# }

# A count outcome observed over different exposure times.
set.seed(2)
d$days <- runif(nrow(d), 5, 15)
d$visits <- rpois(nrow(d), d$days * exp(-1.5 + 0.3 * d$treat))
counts <- with(d, fit_solomon_glm(visits, treat, pretested, y_pre,
                                  family = poisson(), exposure = days))
marginal_solomon(counts)
#> Marginal Solomon contrasts for a count outcome
#> Rates standardized over the pretest among pretested participants.
#> Pearson dispersion: 1.06 (values well above 1 indicate overdispersion).
#> 95% delta-method intervals (HC3 heteroskedasticity-consistent; normal-reference tests covariance).
#> 
#> Marginal rates per unit of exposure:
#>                    cell  rate
#>    Pretested, treatment 0.290
#>      Pretested, control 0.211
#>  Unpretested, treatment 0.282
#>    Unpretested, control 0.255
#> 
#> Rate difference:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    0.053   -0.007     0.113   0.082
#>       Pretest x Treatment    0.051   -0.068     0.170   0.400
#>     Treatment | pretested    0.078   -0.002     0.159   0.055
#>   Treatment | unpretested    0.027   -0.061     0.116   0.544
#>  Pretest effect | control   -0.043   -0.120     0.033   0.268
#>  Pretest effect | treated    0.008   -0.083     0.099   0.865
#>       Pretest main effect   -0.018   -0.077     0.041   0.557
#> 
#> Rate ratio:
#>                  contrast estimate conf.low conf.high p.value
#>    ATE (avg over pretest)    1.227    0.976     1.544   0.080
#>       Pretest x Treatment    1.238    0.780     1.967   0.365
#>     Treatment | pretested    1.371    0.989     1.903   0.059
#>   Treatment | unpretested    1.107    0.799     1.535   0.540
#>  Pretest effect | control    0.830    0.595     1.158   0.272
#>  Pretest effect | treated    1.028    0.748     1.413   0.866
#>       Pretest main effect    0.934    0.744     1.173   0.556
#> 
#> Pretest x Treatment and Treatment | pretested, standardized and unadjusted
#>   Rate difference:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized        0.05   [-0.07, 0.17]
#>     Pretest x Treatment, unadjusted          0.05   [-0.07, 0.17]
#>     Treatment | pretested, standardized      0.08   [0.00, 0.16]
#>     Treatment | pretested, unadjusted        0.08   [0.00, 0.16]
#>   Rate ratio:
#>                                          estimate   95% CI
#>     Pretest x Treatment, standardized        1.24   [0.78, 1.97]
#>     Pretest x Treatment, unadjusted          1.24   [0.78, 1.95]
#>     Treatment | pretested, standardized      1.37   [0.99, 1.90]
#>     Treatment | pretested, unadjusted        1.37   [1.00, 1.88]
#>   The unadjusted contrasts compare the observed rates of the four groups among
#>   the participants analyzed, with delta-method standard errors from the fit
#>   without the pretest.
#> 
#> Sensitization depends on the scale; report the scale with every result.
```
