# Changelog

## solomonR (development version)

### Changed default: pretested participants without a pretest are kept ([\#142](https://github.com/JUhalt/solomonR/issues/142))

**This changes results when pretests are missing.** When every pretested
participant with a posttest has a pretest, no result changes.

- **What changed.**
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now keeps a pretested participant who has a posttest but no pretest,
  by the missing-indicator method (Groenwold et al., 2012): the default
  of `missing_pretest` is `"indicator"` for linear (gaussian, identity
  link), logistic, and Poisson (log link) fits, with one treatment or
  several. Version 0.8.2 and every version before it left these
  participants out. `n`, the estimates, standard errors, and tests of
  Treatment \| pretested, Pretest x Treatment, the average treatment
  effect, and the pretest effects change, and so does everything
  computed from the fit, such as
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  the reports, and the figures. Treatment \| unpretested changes too,
  though less: in a linear fit with HC3 or model-based standard errors
  its degrees of freedom change, and with `robust = "none"` its standard
  error; with `covariates` its estimate changes as well, in every
  family.
- **How to get the former results.** Give `missing_pretest = "drop"`.
- **Why.** Under the rules posted on
  [\#142](https://github.com/JUhalt/solomonR/issues/142) before it ran,
  a validation study (472 scenarios, 5,000 data sets each) made the
  indicator the default of these three families. When losing the pretest
  did not depend on the treatment condition, no contrast of a linear fit
  was off by more than 0.012 posttest standard deviations, and the 95%
  intervals held the true value in 94.1% to 96.6% of the data sets.
  Leaving the participants out biased the pretest effects by up to 0.40
  when the loss related to the pretest or the posttest. See “Pretested
  participants without a pretest” in
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and the article “Missing Pretests: Validating the Default”.
- **When not to rely on it.** When the loss depends on the treatment
  condition, the new default is badly biased, much more than `"drop"`.
  In the study’s case (a third of the pretests lost, by the pretest in
  the control condition and at random in the treated one), Treatment \|
  pretested was off by 0.12 to 0.25 standard deviations, against at most
  0.05 with `"drop"`, and its intervals held the true value in as few as
  7.7% of the data sets. The arm check (below) rejected in about a third
  of those data sets with 50 participants per group and in about 87%
  with 200, so a nonsignificant check does not rule the bias out. If the
  condition could have influenced who has a pretest, compare the default
  with `missing_pretest = "drop"` and with a fit without `y_pre`, which
  was not biased there.
- **With `pretest_center = "observed"`, use `"drop"`.** At that center
  the new default puts the pretest effects off even when pretests were
  lost completely at random, by 0.06 to 0.11 standard deviations in the
  study’s case, because the participants it keeps without a pretest stay
  at the analyzed participants’ mean. `"drop"` was right there. The same
  holds for the pretest effects at the observed center that a fit at the
  default center gives beside its own. The print and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  say so at either center when the two differ, with the amount for a
  linear fit;
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  gives the amount with the gap between the centers, and
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  says it in words.
- **A call that ran before can now stop.** Each of these runs with
  `missing_pretest = "drop"`.
  - *The fit*, when each participant kept without a pretest has a level
    of a covariate that only such participants have, such as a session
    recorded as “absent”. Those levels repeat the indicator, and the
    error on collinear terms names it. `"drop"` leaves them out with the
    participants. With such levels in two covariates, a logistic or a
    Poisson fit also stops when the outcomes leave the pretest effects
    without a finite estimate. Before, a fit with `"indicator"` usually
    reported finite ones there.
  - *[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)*
    for a logistic or a Poisson fit, when all the participants kept
    without a pretest have the same binary outcome, or a count of 0. A
    single one kept in a logistic fit is always such a case, so this is
    common when few pretests are missing. The adjusted means of the
    pretested groups are then infinite on the model’s scale, and that
    figure draws them.
    [`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
    draws such a fit, and with `marginal` also its pretest effects, on
    the outcome’s scale.
  - *[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)*
    for a pretest effect, in the same case, and under HC3 also when
    exactly one participant is kept, in any family. The pretest effect
    then has no standard error, and the message says why. The tests of
    the other contrasts, Pretest x Treatment among them, run as before.

  In the last two, a participant with a covariate level that only
  participants without a pretest have does not count, because that level
  takes up their outcome. Of two kept, one with such a level leaves the
  other as the only one; and when the others share an outcome, the
  pretest effects are reported as infinite, as when all of them do.
- **The arm check may now warn.** It kept its level in the study, so,
  when Welch’s (1947) t test finds that the conditions’ observed
  pretests differ (p \< .05), the print of a fit that keeps these
  participants and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  say that Treatment \| pretested and Pretest x Treatment may be biased,
  and that a fit without the pretest is not.
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  says the same, and what `"drop"` assumes. When the test does not
  reject, both prints say that this does not show that the loss did not
  depend on the condition. A difference in the shares without a pretest
  alone adds nothing. Welch’s test ignores clusters, and the study had
  no clustered design: when whole clusters were assigned to the
  conditions, the test rejects too often. The print of a cluster-robust
  (CR2) fit says so whenever it gives the test’s result.
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  mentions the check only when the test rejects, and says so then.
- **[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)**
  gives Treatment \| pretested, adjusted for the pretest and raw, beside
  Pretest x Treatment when pretested participants lack a pretest (the
  new element `raw_treatment_pretested`). The adjusted rows and the gap
  between the centers now come from the default fit; the selection by
  arm still comes from a fit with `"drop"`. So does the gap when
  `covariates` have levels that only these participants have, which rule
  out the default fit; the print then says so.
- **Not changed.** Every other family and link, such as
  `"negative_binomial"`, still leaves these participants out by default,
  because the study did not cover them.
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  and
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  still exclude them until amendments to their protocols
  ([\#57](https://github.com/JUhalt/solomonR/issues/57),
  [\#82](https://github.com/JUhalt/solomonR/issues/82)) decide, and
  their prints now add that
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  does not.
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  leaves them out as well, and its print and help now say so, with what
  that assumes.
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  still requires every pretest.
- **Weighting.** The weighted form that the sources advise when the
  pretest and the posttest correlate above .6 failed the study’s rules
  when the treatment effect varied with baseline, so the method stays
  unweighted.

### Model-based standard errors with a given theta ([\#205](https://github.com/JUhalt/solomonR/issues/205))

- **Bug fix that changes results.** With `robust = "none"` and
  `family = MASS::negative.binomial(theta)`,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  multiplied the standard errors by the square root of a dispersion that
  R estimates for this family, and then used the normal distribution, as
  if none had been estimated. The negative-binomial model with a given
  theta has no dispersion to estimate: its variance is mu + mu^2/theta
  (Cameron & Trivedi, 2013, p. 83). The dispersion is now 1, as the help
  page said and as it is for `family = "negative_binomial"`. In an
  example with 40 participants per group and a theta that was too small,
  the standard error of Pretest x Treatment goes from 0.325 to 0.602.
- What is computed from such a fit changes with it: its contrasts, its
  coefficients, the unadjusted Pretest x Treatment,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  with one treatment or several. A fit saved by an earlier version keeps
  its old standard errors; fit it again.
- No other result changes: not with HC3, the default, nor with CR2, nor
  with any other family.

### Participants without a treatment or pretest assignment are named ([\#213](https://github.com/JUhalt/solomonR/issues/213))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  leaves out a participant whose `treat` or `pretested` is missing, who
  is in no group of the design, and until now said nothing about it. The
  fit now gives a classed warning,
  `solomonR_missing_assignment_warning`, with their number, whether they
  lack `treat`, `pretested`, or both, and their row numbers in the data
  (the first 10, and how many more). The print,
  [`summary()`](https://rdrr.io/r/base/summary.html), and the design
  statement of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  give the numbers too, and the new element `n_missing_assignment`
  returns them. This holds with one treatment and with several. No
  estimate changes. When both variables are complete, the only
  difference is the new element, which is then zeros.
- Each of these participants is counted once, and only there, whatever
  else they lack. The warning on missing pretests no longer counts a
  pretested participant without a recorded treatment condition.
- When a pretested participant with a pretest has no recorded treatment
  condition, the note on the pretest’s center says so: “(60
  participants, 5 not analyzed, 3 of them without a posttest and 2
  without a recorded treatment condition)”. It gave them only as not
  analyzed. `pretest_n` counts them as `no_condition`, an element it has
  only when there are any, and so does `standardized` of a
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  result.
- These functions now give a warning of the same class and return
  `n_missing_assignment` too:
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md),
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md),
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  (which takes a row for each posttest and counts each participant
  once),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md),
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md),
  [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md),
  [`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md),
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md),
  [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md),
  and
  [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md).
  Their print gives the numbers, except that of
  [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md),
  whose notes give the total, as before. So does the design statement of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  which takes all of these results but those of
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  and
  [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md).
- [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
  and `fit_solomon_sem(ancova = TRUE)` are about the pretested groups,
  so they do not count a participant who is known to be unpretested and
  lacks only `treat`.
- [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  and
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  already printed the number of these participants. They give no such
  warning.
- [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  also warns when only some rows of a participant lack `treat` or
  `pretested`: it leaves those rows out, as before.
- **Bug fixes.** With a missing `pretested`,
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  and the four-group
  [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
  stopped with a message about something else; they now leave the
  participant out. With a missing `treat` in a pretested group, the
  four-group
  [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md)
  left its slope test out without saying so; it now computes it.
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  which needs complete data, stopped with an error of R’s; it now names
  what is missing.
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  gives it the participants with a group, so the method is no longer
  skipped.

### Participants kept without a pretest in the texts of marginal_solomon() ([\#214](https://github.com/JUhalt/solomonR/issues/214))

- **Bug fix.** When a fit keeps pretested participants without a pretest
  (`missing_pretest = "indicator"`), the print and the report of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  counted them among those with a pretest in the sentences on
  `pretest_center = "observed"`. They now name them apart: “every
  pretested participant with a pretest (58, 1 without an outcome) and
  the 2 kept without a pretest”, where they gave “every pretested
  participant with a pretest (60, 1 without an outcome)”. The estimates
  do not change, and neither does any text under `"drop"` or when no
  pretest is missing.

### A matrix column of covariates in check_solomon_missing() ([\#159](https://github.com/JUhalt/solomonR/issues/159))

- **Bug fix.**
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  showed a matrix column of several columns, given by its name or in a
  data frame, as one covariate. Its table “Recorded in all groups”
  pooled the columns: with `d$two <- cbind(d$age, d$z)`, it counted each
  participant twice and gave the means of age and `z` together. It now
  gives one table for each column, named as
  [`glm()`](https://rdrr.io/r/stats/glm.html) names the columns (`two1`,
  `two2`, or the columns’ own names after `two`), as it did when the
  column was given by its bare name. This holds for `covariates` and
  `covariates_by_condition` of the result. The gap and the other fits
  were right, and other covariates give what they gave.

### check_solomon_missing() says why the gap is missing ([\#160](https://github.com/JUhalt/solomonR/issues/160))

- When the model behind the gap between the centers could not be fitted
  to the data,
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  left the gap and the line on the unpretested groups’ dropouts out of
  its print without a word. It now gives one line in their place, with
  the error message of the fit: “Gap between the centers, and the offset
  for the unpretested groups’ dropouts: not computed, because the model
  behind both could not be fitted to these data: contrasts can be
  applied only to factors with 2 or more levels.” The new element
  `gap_error` returns the message. When only the default fit fails, and
  the one with `missing_pretest = "drop"` does not, both lines come from
  the latter.
- The pretest effects with the participants without a pretest kept and
  dropped (item 7c), which are missing when, for example, no participant
  of a pretested group has both scores, get the same line and the
  element `missing_pretest_effects_error`. When only the fit without
  these participants stops, for example because a covariate has one
  value among the others, the table gives `NA` for the effects with them
  dropped, and the line comes below it.
- When every one of these participants also lacks a covariate, the fits
  leave them all out, so item 7c has nothing to compare. It was missing
  from the print without a word; the print now says so, and the new
  element `missing_pretest_effects_reason` is `"covariates_missing"`.
- The help said that `missing_pretest_effects` is always given when a
  pretested participant with a posttest lacks a pretest; it now names
  these cases.
- The three elements are in the result only in these cases. Nothing else
  changes.

### Satterthwaite inference by default in `fit_solomon_sem()` ([\#117](https://github.com/JUhalt/solomonR/issues/117))

- **Breaking change.**
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  has a new argument, `inference`, and its default, `"satterthwaite"`,
  changes the standard errors, tests, and intervals of every fit. The
  estimates do not change. `inference = "wald"` gives the earlier
  results, lavaan’s large-sample z tests.
  - **The four-group model:** each group mean has its unbiased variance,
    and each contrast a t distribution with Welch-Satterthwaite degrees
    of freedom (Satterthwaite, 1946; Welch, 1947). A contrast of two
    groups is Welch’s t test. With `estimator = "ML"` and
    `equal_var = TRUE`, the tests are the t tests on the pooled
    variance.
  - **The ANCOVA mode:** the small-sample corrections of Ozenne et al.
    (2020), applied within each group. With `estimator = "ML"` and
    `equal_var = TRUE`, the test is that of the classical analysis of
    covariance.
  - In general the intervals are wider than the earlier ones, and `df`
    is finite. The protocol posted on
    [\#117](https://github.com/JUhalt/solomonR/issues/117) states this
    inference and plans the study of its error rates, which has not been
    run yet.
- `inference` comes before `data` in the arguments, so a call that gives
  `data` by position must name it.
- The result has new elements: `inference`, `inference_requested`,
  `equal_var`, and, in the ANCOVA mode, `incomplete`, the numbers of
  participants with one score only. The print names the inference, and
  has a column for the degrees of freedom.

### Participants with one score only in the SEM ANCOVA ([\#117](https://github.com/JUhalt/solomonR/issues/117))

- In the ANCOVA mode,
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  now says when full-information maximum likelihood keeps pretested
  participants who have a posttest and no pretest (message of class
  `solomonR_sem_fiml_message`). The small-sample corrections are not
  derived for them, so the inference is then lavaan’s Wald inference, as
  a second message says (`solomonR_sem_wald_fallback_message`).
- It also says when participants with a pretest and no posttest are left
  out of the default inference (`solomonR_sem_complete_cases_message`).
  They do not change the estimated treatment effect.
- A group that cannot give a variance, with fewer than two participants
  or with scores all alike, is refused with an error that names the
  group. Before, lavaan stopped with a message about its own data.

### What the output of `fit_solomon_sem()` says ([\#117](https://github.com/JUhalt/solomonR/issues/117))

- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  names the test of the contrasts, with its sources, and describes the
  ANCOVA mode as generalized least squares with a residual variance for
  each group. It called this the analysis of covariance of Huck and
  Sandler (1973), which it is only with `equal_var = TRUE`. The help
  page and the SEM article now say so too.
- [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  names the inference of the fit in its caption, and gives the degrees
  of freedom of each contrast.
- **Breaking change.**
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  no longer takes `bounds` for a fit from
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md).
  It drew the two one-sided tests of
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  which does not accept these fits, and no one-sided test of their
  contrasts has been validated.
- [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  gives the two SEM analyses with both inferences, as it does for
  maximum likelihood. The rows named `"SEM mean structure"` and
  `"SEM ANCOVA"` are now named `"SEM mean structure (Satterthwaite)"`,
  `"SEM mean structure (Wald)"`, `"SEM ANCOVA (Satterthwaite)"`, and
  `"SEM ANCOVA (Wald)"`. When the corrections cannot be computed, the
  ANCOVA keeps its Wald row, and `skipped` gives the reason.

### The Solomon estimation plot ([\#198](https://github.com/JUhalt/solomonR/issues/198))

- **[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
  is new.** It draws the participants a fit analyzed beside every
  contrast of the fit, in three blocks: treatment effects, pretest
  effects, and sensitization. Each contrast has its own interval,
  estimate, and p-value on one axis with one zero. The pretested
  participants’ posttests are moved to the pretest center, and with
  covariates every posttest to the covariates’ means, so that each
  group’s bar is both the model’s adjusted mean and the mean of its
  points: partial residuals (Fox & Weisberg, 2018) at the point where
  the Solomon model compares the groups. No group has an interval,
  because no interval of a mean tests a contrast.
- It takes the fits of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  with one treatment or several,
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  and
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md).
  `bounds` adds the equivalence test of the sensitization contrast, and
  `marginal` draws the risk or rate differences of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).
  A contrast that does not compare like with like on the scale of a link
  has a section sign (§), and a Pretest x Treatment unadjusted for the
  pretest ([\#143](https://github.com/JUhalt/solomonR/issues/143)) is
  named.
- The caption says who was analyzed, why the others were not, and which
  inference the intervals use. The alternative text gives every estimate
  of a contrast with its interval, and names the marks of the groups.
- The figure’s height depends on the design. `attr(p, "height_in")`
  gives it in inches, for a width of 7.

### Changes of default in the figures of the contrasts ([\#198](https://github.com/JUhalt/solomonR/issues/198))

No fitted model or test changes, and existing calls work as before.

- [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  draws one line for participants with a pretest and one for those
  without, across the conditions, for every design. With several
  treatments it drew one line for each condition across the pretest
  conditions. The lines have the colors of Okabe and Ito (2008), a line
  type, and a shape of their own.
- [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  draws the observed means as crosses under the adjusted means, with a
  key in the legend. They were hollow points over them, explained in the
  caption. The y axis of a logistic model says “log odds”, not “mean”.
- [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  writes the Pretest x Treatment row out as the difference between the
  two treatment effects drawn, and outlines the equivalence bounds. With
  several treatments, the panels are as high as their rows (with ggplot2
  4.0.0 or later).
- The curves of
  [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  have the colors of Okabe and Ito (2008), so they no longer follow
  `options(ggplot2.discrete.colour)`.

### Clearer figures of the contrasts ([\#198](https://github.com/JUhalt/solomonR/issues/198))

These are the rows S3 to S7, E1 to E6, U2, U3, and U5 to U7 of the
figures record.

- **The pretest effects in the forest plot.**
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  has `pretest_effects = FALSE`; with `TRUE` it draws them too. With
  several treatments, the caption says across what the fit adjusts the
  p-values of each kind: a treatment contrast across the comparisons,
  and a treatment’s pretest effect across the treatments.
- **What a link scale does not compare.** With a pretest score and the
  logit or the log link,
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  marks the contrasts that do not compare like with like and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  names them, with `bounds` or without. Before, only a warning did, and
  only with `bounds`.
- **Degrees of freedom.** With cluster-robust standard errors each row
  of
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  gives its degrees of freedom, and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  names the means with fewer than 4, where Tipton
  2015. advises that p-values not be trusted.
- **When both intervals have the same level.** With `alpha = .025` the
  thick bar of the equivalence test hid the fit’s 95% interval; it is
  now translucent.
- **The joint test in words.** With several treatments and a logistic or
  a Poisson model, the subtitle of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  gives a joint test that is not an F test as “chi-square(2) =”, not
  with the Greek letter. The encodings in which the
  [`pdf()`](https://rdrr.io/r/grDevices/pdf.html) device writes text by
  default in most languages have no chi, so a figure saved with it
  showed a dot in its place.
- A quasi-Poisson fit is on the scale of the log rate ratio, as a
  Poisson fit is; the figures and reports said “log ratio of means”.
- [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  checks `alpha` without `bounds` too.
- Captions start at the edge of the figure, wrap at its width, and have
  a true minus sign. The alternative text of
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  gives every contrast drawn with its interval, and that of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  every adjusted mean with its interval, and the sensitization contrast
  or, with several treatments, its joint test.
- The subtitle of
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  names
  [`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
  for the contrasts.

### Contrasts with exactly 4 degrees of freedom (bug fix)

- With cluster-robust (CR2) standard errors,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  warn of contrasts with fewer than 4 Satterthwaite degrees of freedom,
  where Tipton (2015) advises that p-values not be trusted. The
  comparison with 4 did not allow for rounding error. With three
  clusters of equal size in each group, a contrast of two groups can
  have exactly 4, and the warning named some of these contrasts and not
  others. It now names none of them. The degrees of freedom, the
  intervals, and the p-values are as they were.

### Changes of default in the figures of the data ([\#198](https://github.com/JUhalt/solomonR/issues/198))

Two figures now draw the participants, not the means alone. No fitted
model or test changes. With missing pretests or clusters, some means and
intervals in the figures do, as the next section says.

- [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  draws a point for each participant beside the group’s mean and
  interval, and gives the n under each group. The former figure, the
  means and intervals alone: `show_individuals = FALSE`. Weissgerber et
  al. (2015) advise showing the data points, and in two experiments of
  Zhang et al. (2023) data scientists and faculty who saw them beside
  the standard errors judged the size of an effect more accurately than
  those who saw the standard errors alone.
- [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  has `show_individuals = TRUE` by default, and draws each group in a
  panel of its own, with the scores of each participant joined. The
  former figure, the means on one pair of axes:
  `show_individuals = FALSE`.
- The conditions in
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  and
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  have the colors of Okabe and Ito (2008), the control always in blue,
  and each a shape of its own. The colors are set by condition, so those
  of
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  no longer follow `options(ggplot2.discrete.colour)`; a color scale
  added to the plot still changes them, the outline and the fill of the
  points alike. With `show_individuals = FALSE` and condition names long
  enough to stand on several lines of the legend, such a scale needs the
  same `labels`, or the shapes get a legend of their own.

### Clearer figures of the data ([\#198](https://github.com/JUhalt/solomonR/issues/198))

These are the rows U1 to U3, U5 to U7, N1 to N5, C2, C3, C5, and D1 to
D3 of the figures record.

- **One count of the participants.** The figures of the data and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  now count from one table: the participants in the data, those
  analyzed, and those not analyzed by the first reason that applies (no
  posttest; pretested without a pretest; no exposure; no covariate; no
  cluster ID). The caption also gives the number of participants whose
  treatment or pretest assignment is missing, who belong to no group.
- **A fit in every figure.**
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  and
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  take `fit`, as
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  does, from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  or
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).
  They then draw the participants the model analyzed, and those it did
  not as open points, with the reasons in the caption.
- **Clusters.** With `cluster`, or a fit made with `cluster`, the
  intervals of
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  are cluster-robust (CR2, with Satterthwaite degrees of freedom), and
  so are those of
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  for such a fit.
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  gives the number of clusters in each group, and writes “R (clusters)”
  when each cluster is in one group only.
- **Missing scores are drawn.**
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  marks each missing pretest and posttest in a band below the scores and
  counts them in the caption, apart from the pretests that are absent by
  design. Its posttest means now use every observed posttest, not only
  those of participants with a pretest; its pretest means still use the
  participants with both scores.
- **What the numbers in the design figure count.** With missing data,
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  gives both numbers, “n = 35; 24 analyzed”, and the number with a
  pretest under the pretest symbol. Before, it gave the size of the
  group beside a mean from fewer participants. A 0/1 outcome is given as
  “proportion .70 (51/73)”.
- **What the intervals are.** Each figure says that its intervals are of
  each mean, how they were made, and what they do not test: a contrast
  ([`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md);
  Payton et al., 2003) or the change
  ([`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md);
  Cumming et al., 2007).
- **No interval of no width.** A group whose standard error is 0 has no
  interval, and the caption names it with the reason: one participant,
  one cluster, scores all alike, or, with clusters, cluster means all
  equal. The data returned with the plot have the reason in a new
  column, `no_interval`. Before, scores all alike gave an interval such
  as 50 \[50, 50\].
- **Two scales, or an exposure.** When only one of the pretest and the
  posttest is scored 0/1,
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  says that the lines do not show an amount of change. For a count model
  with an exposure, the figures say that their means are of the counts,
  without the exposure. The alternative text of
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  says of a count model that the difference is an amount of change only
  if the pretest is a count too.
- **The means alone.** With `show_individuals = FALSE`, the caption of
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  gives the n of each mean and the number of participants whose pretests
  the pretest means leave out. Like the legend, it has the names of two
  conditions given with `control`.
- **Names.**
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  keeps the names of two conditions given with `control`, and names the
  outcome on its axis, on several lines when the name is long. A fit
  from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  with `control` holds the two names in a new element,
  `condition_names`. The groups in
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  have the names that
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gives them, “Pretested RP” in place of “Pretested, RP”. Long names are
  set on lines that fit, and titles write “10-group” for ten groups or
  more.
- **Alternative text.** The figures carry alternative text made from
  their numbers, with every mean and interval, which
  `fig.alt = ggplot2::get_alt_text(p)` gives to a document. The numbers
  have at least two decimals, and more where the scores are small or the
  means close together. The vignettes use it.
- **Small means.**
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  draws the means with more than two decimals when every mean is below
  1, as in 0.794, before 0.79.
- **Refusals.**
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  stops when a group has nobody in its mean, with the reason, such as no
  posttest or no cluster ID (class `solomonR_empty_group_error`);
  before, it left the group’s place empty without a word.
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  flags such a group, and says when its posttests are observed but not
  in the mean. The three figures refuse, with `id`, data in which a
  participant has several rows (`solomonR_long_data_error`), and results
  that do not hold the participants, such as fits from summary
  statistics or
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  (`solomonR_figure_fit_error`), with the reason.
- **A fit, or the data.**
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  stops when a fit is given together with `y_post`, `treat`,
  `pretested`, or `data`, as it did before for `control`; the other two
  figures do the same. Before, it drew the fit and ignored them without
  a word. An argument that is `NULL` counts as not given.
- New arguments come after the existing ones, so calls by position work
  as before: `fit`, `cluster`, `id`, and `show_individuals` in
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md);
  `fit` and `id` in
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md);
  and `cluster` and `id` in
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md).
- [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  and
  [`plot_solomon_gg()`](https://juhalt.github.io/solomonR/reference/plot_solomon_gg.md)
  (deprecated) draw the same means as
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md).
  [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  says on its axis that its intervals are 95% t intervals of each mean,
  and warns of its deprecation before it refuses a design with several
  treatments.
- **Bug fix in a report.**
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  counted, for a
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  result, participants with no posttest at any occasion among those
  analyzed in its design statement. It now leaves them out, as the model
  does. The result’s `data` has a new column, `analyzed`.

### Figures of the analyses

The permutation, tipping-point, historical-sequence, and power figures
now show what the results count and assume
([\#198](https://github.com/JUhalt/solomonR/issues/198)). No default
analysis changes. All four set their text flush left within a figure 7
inches wide, use a true minus sign, and carry an alternative text with
their numbers
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html)),
which the vignettes and the R Markdown template of a Solomon study use.

- [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  marks both plus and minus the observed statistic, because the test is
  two-sided, and fills both tails: the filled bars hold exactly the
  statistics the p-value counts, and the caption gives the count behind
  it. For an exact enumeration the subtitle gives the smallest p-value
  the design can reach. Infinite statistics, which were only named in
  the caption, are drawn as a labeled bar off the scale, and the x axis
  names the statistic and its scale. When the fit made Pretest x
  Treatment unadjusted for the pretest the primary contrast
  ([\#143](https://github.com/JUhalt/solomonR/issues/143)), the caption
  and the alternative text say so.
- The result of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  has a new element, `scale`: the scale of the estimate, such as
  `"outcome units"` or `"log odds ratio"`.
- [`plot_tipping_point()`](https://juhalt.github.io/solomonR/reference/plot_tipping_point.md)
  puts its dashed line where a confidence limit reaches 0, by linear
  interpolation between the last offset tried with the conclusion under
  MAR and the first with another. The line stood at the first offset
  tried after the change, up to one step too far from 0. The caption
  names both offsets. A second axis gives the offsets in standard
  deviations, a dotted line marks offset 0 (missing at random, MAR), and
  the caption gives the missing posttests of each group.
- [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  passed over a reversal (bug fix). When the estimate was significant at
  one offset tried and significant with the opposite sign at the next,
  no offset tried was nonsignificant, and `tipping`, the printout, and
  the report gave no change of the conclusion. Such an offset is now the
  tipping point; the printout and the report say that the sign is the
  opposite one, and
  [`plot_tipping_point()`](https://juhalt.github.io/solomonR/reference/plot_tipping_point.md)
  draws a line where each confidence limit reaches 0. Offsets as close
  as the default ones, 0.1 standard deviations apart, do not jump over
  the nonsignificant range unless the confidence interval is very
  narrow. Other results are unchanged.
- [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  names what each test estimates in the package’s terms and gives the
  statistic, the degrees of freedom, and the p-value of every test on
  the path; under an alpha allocation each box gives the level of its
  test. “Stop: effect detected” shows where each version of the sequence
  ends when a test is significant, Tests B and C stand side by side, and
  the caption gives the experiment-wise Type I error rate of the
  sequence in the package’s replication: .137 for the 1988 and 1990
  versions and .135 for the 1995 revision, against a level of .05.
- [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  labels a panel whose true effect is 0, such as that of the
  sensitization contrast under the default `sens = 0`, “Type I error
  rate (true effect 0)” instead of power. The caption names the
  estimands whose target is not reached within the sizes plotted or,
  with several curves in each panel, says what a curve without a cross
  means. The subtitle gives `sigma` and the effects in standard
  deviations. Analytic curves are drawn through every size instead of
  joining the points, and several curves differ in line type and shape
  as well as in color, with a note where some of them coincide. The help
  page gives the size to draw the figure at.
- [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  could lose a point, and with it a stretch of the curve, where the
  power is 1 but for rounding: the normal-theory power could be computed
  a hair above 1, outside the axis. It is now at most 1.
- `plot_power_solomon(method = "simulation")` marked the designs of the
  normal-theory plan on simulated curves. Its crosses now come from
  `plan_solomon(method = "simulation")` with the same `sims` and `seed`.
  In one example (`delta = 0.6`, the average treatment effect, 150
  replications) the cross moves from 20 to 21 participants per cell. The
  search takes additional simulations; `target = NULL` skips it.
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  starts at the normal-theory design and considers none smaller, so a
  simulated curve can reach the target where no design is planned; the
  caption then says so.
- [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  and
  [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  take a true effect below 1e-8 of `sigma` as 0. Only rounding leaves
  such an effect, as in `delta = 0.1 + 0.2, sens = -0.3`, for which the
  note of
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  said that the target was not reached. No planned size changes.
- [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  refuses by name what it drew as an empty panel or stopped on with an
  unrelated error: `rho` of -1 or 1, more than one `target`, `alpha`, or
  `sigma`, sizes that are all the same, and a plan given as `n`. `sims`
  is checked only for simulated curves.
- The help page of
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  gave .059 for the replicated error rate of the conservative first
  allocation. It is .058 (.05845).

### Pretest x Treatment adjusted and unadjusted for the pretest ([\#143](https://github.com/JUhalt/solomonR/issues/143))

- **Both contrasts are reported.** When treatment changes who drops out,
  the adjusted Pretest x Treatment can carry the unpretested contrast’s
  selection bias, while the unadjusted 2 x 2 analysis of the posttests
  is protected when both pretest conditions of each arm lose the same
  kinds of participants. Whenever `y_pre` is given,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now also fits the model without the pretest, with any covariates, on
  the participants it analyzed, and prints its Pretest x Treatment
  beside the adjusted one, as the reporting guidance asks of an adjusted
  analysis (Moher et al., 2010, item 18; European Medicines Agency,
  2015, sec. 7.5). The comparator goes through the fit’s own path: the
  covariates standardized for its inference, its warnings held with the
  fit’s and each given once, and the HC3 rule at leverage 1. The new
  element `sensitization_check` holds both, for four groups and for
  several treatments.

- **New: `sensitization_contrast = c("adjusted", "unadjusted")`.** It
  says which estimate fills the Pretest x Treatment row of `effects`,
  and is fixed before the data are seen. The default, `"adjusted"`, is
  the released behavior: every element that an existing call returned is
  unchanged (but for the results with a given theta that development
  versions had wrong, below), as a fixture made by the previous code
  checks on a battery of fits (four groups and several treatments, every
  family, covariance, and pretest center, both values of
  `missing_pretest`,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)).
  `"unadjusted"` is allowed on the identity and log links; on the logit
  link it is an error that points to
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).
  With it, the omnibus test of Pretest x Condition of a design with
  several treatments,
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  use the unadjusted contrast and name it.

- **The gap and what explains it.** When a posttest is missing, the
  print adds, for the linear model, the gap between the two contrasts,
  which equals -b times the completers’ pretest difference between the
  arms exactly; the split of that difference into randomization and
  selection by arm; and the bias of the adjusted test if both pretest
  conditions lost alike within each arm, I = -b(s_T - s_C), in outcome
  and SD units, beside the 0.05 SD of attrition bias that the What Works
  Clearinghouse (2022, p. 40) counts as high. Two intervals for I are
  stored, one that treats b as fixed and one that adds its variance by
  the delta method. The print gives I without either, because each
  covered it too rarely in some scenarios of the simulation study
  (below). With covariates, and with pretested participants kept by
  `missing_pretest = "indicator"`, the gap is given in its exact form,
  without the split and I. When no pretested participant without a
  posttest is in the data while posttests are missing elsewhere, or when
  every pretested participant of an arm without a posttest also lacks a
  pretest, the print says that the selection cannot be estimated, rather
  than give 0. Outside the linear model only the two estimates are
  printed, and on the logit link, as on every link but the identity and
  log links, no link-scale unadjusted contrast. On the identity and log
  links the print also gives the posttests missing by group, by
  treatment arm, and by pretest condition, in counts and shares. See the
  new section “Pretest x Treatment when posttests are missing” in
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

- **[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)**
  adds Fisher’s test of loss by treatment condition, as a description
  (Steyn, 2009, step 7); for each comparison, the selection by arm, the
  bias I of a linear model of `y_post`, and the completers’ pretest g
  with the What Works Clearinghouse (2022, Table 10, p. 54) bands as
  descriptions; each covariate among the completers by treatment
  condition within each pretest condition, with g; and the raw Pretest x
  Treatment beside the adjusted one, saying which participants each
  uses. The raw comparison is now given whenever a posttest is missing:
  the Wald test of equal shifts no longer decides what is shown.

- **[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)**
  gives Pretest x Treatment and Treatment \| pretested from the observed
  proportions (or rates), beside the standardized ones, on each scale,
  and no bias, because no linear identity or verified source supplies
  one there.

- **[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)**
  gives both contrasts at each occasion and their change, from the model
  without the pretest on the same participants, with each occasion’s
  bias I_t and both intervals, the split of the completers’ pretest
  difference, their pretest g, and the participants without any posttest
  by group, arm, and pretest condition; the selection shift is taken by
  who the fit excludes, and with intermittent loss I_t is approximate.
  When no pretested participant without any posttest is in the data
  while a posttest is missing, as in long data that hold only the
  observed posttests, no I_t is given, and the print says why.

- **[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)**
  reports the contrast that is not primary in its sentences and its
  table, and when a posttest is missing and the two disagree it says so
  and gives no verdict on sensitization from either. With
  `sensitization_contrast = "unadjusted"`, it says that the Pretest x
  Treatment it reports first comes from the model without the pretest,
  as does, with several treatments, the omnibus test of Pretest x
  Condition. With `design$assignment = "nonrandom"`, it says that the
  data cannot tell which test’s assumption holds, even when every
  unpretested participant has a posttest; that the adjusted test
  assumes, besides balanced unpretested groups, that the pretest (with
  the model’s covariates and exposure) accounts for whatever else the
  pretested groups’ completers differed in on baseline; and that the
  unadjusted test assumes that, within each arm, the completers of both
  pretest conditions are alike on baseline. Both assumptions allow for
  the covariates of the model, and for a mixed model it adds that losses
  depending only on the observed posttests are accounted for.

- **[`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)**
  gains `sensitization_contrast` and an item that names the primary
  contrast and its assumption, recommends the unadjusted contrast when
  the treatment may change who stays (the package’s own transfer of What
  Works Clearinghouse, 2022, p. 41, and ICH, 1998, sec. 5.7), and, when
  the adjusted contrast is primary, adds a sensitivity analysis for
  selection by arm in the unpretested groups.
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  stops when the plan’s primary contrast is not that of the fit, or of
  the fit whose Pretest x Treatment
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  or
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  tested; the results of both name that contrast in
  `sensitization_contrast`. A fit without `y_pre` has one Pretest x
  Treatment only, and passes.

- **Output that changes.** The print of every fit with `y_pre`, and of
  its summary, gains the line or block above;
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gain the parts above. Fits saved by earlier versions print, report,
  and plot as before, but for the corrections of the next item.

- **Corrected sentences.** Some sentences that earlier versions wrote
  were wrong or incomplete, whatever the new argument says:

  - [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
    names the covariates of the model. It names the family and link of a
    model that is not a linear, logistic, Poisson, or negative-binomial
    regression, which it called “a linear model” or “a logistic
    regression”. It names the pretested participants dropped who lacked
    both the pretest and a covariate, and it says that the two pretest
    centers coincide only when they do.
  - The report of
    [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
    counts as analyzed only the participants in the model, not those
    without any posttest. The share of posttests missing at the last
    occasion says that it leaves out those excluded for a missing
    pretest.
  - The report of a clustered randomization test calls the cluster
    summaries covariate-adjusted only when the model has a pretest or a
    covariate, and
    [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
    calls the means adjusted only when it has one of these or an
    exposure.
  - The print of a fit says whose pretests its check by condition
    compares, and calls the participants not analyzed dropouts only when
    none of them has a posttest.
  - The notes that point to
    [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
    do so only for the fits it takes.

- **Results with a given theta (an error of development versions
  only).** For a fit with `family = MASS::negative.binomial(theta)` and
  a pretest or a numeric covariate, development versions took some
  results from a model whose theta was estimated again, not from the one
  with the theta given: the standard errors of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  with the intervals and p-values that follow from them; its pretest
  effects under the other handling of a missing pretest, estimates
  included (`missing_pretest_sensitivity`); and, under HC3 with a
  participant at leverage 1, such as the only pretested participant kept
  without a pretest, the standard errors and intervals that
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  draws. The standard errors were too small or too large, depending on
  the data and the theta given. All of these now keep that theta. The
  errors came in after the 0.8.2 release, with the standardized
  covariates ([\#137](https://github.com/JUhalt/solomonR/issues/137)),
  the rule for leverage 1
  ([\#173](https://github.com/JUhalt/solomonR/issues/173)), and
  `missing_pretest`
  ([\#142](https://github.com/JUhalt/solomonR/issues/142)), so no result
  of 0.8.2 or earlier changes for this reason. The contrasts of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  the means that the figure draws, the results of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  and those of `family = "negative_binomial"`, which estimates theta,
  are as before.

- **The simulation study of these reports** is in the new article
  *Attrition by Treatment Arm: Validating the Report of Pretest x
  Treatment* and on the Validation Evidence page (50 scenarios, 5,000
  replications each; rules posted on
  [\#143](https://github.com/JUhalt/solomonR/issues/143) before the
  run). No estimate departed from its predicted value, and no test
  rejected a true null hypothesis too often where its assumption held.
  The unadjusted test was right where both pretest conditions of each
  arm lost the same kinds of participants, and the adjusted one where
  only the pretested control group lost selectively; the data cannot
  show which is the case. Both intervals for I covered it too rarely in
  some scenarios (the one that treats b as fixed in 26 of 48 tests, the
  other in 5 of 48), so by the posted rule the prints of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  give I without an interval. The help pages of these functions give the
  results. That of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  has a table of what each test assumes.

### No significance test of a baseline difference after random assignment ([\#192](https://github.com/JUhalt/solomonR/issues/192))

- **The default print of a stable function changes.** By default, the
  print of
  [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
  and its
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  text no longer give the t test of the pretest difference: no t
  statistic, degrees of freedom, or p value, with one treatment or with
  several. They give the difference, its confidence interval, and
  Hedges’s g. For the former output, use the new argument:
  `baseline_solomon(..., assignment = "nonrandom")`.
- **Why.** When the randomization was carried out properly, any baseline
  difference is due to chance, and Hopewell et al. (2025, item 25)
  advise that significance tests of baseline differences not be reported
  for a randomized trial. The analysis plan of
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  already said that the difference is “reported, not tested for
  significance”. When the treatment was not assigned at random, the test
  is a check of the pretested groups’ equivalence, and
  `assignment = "nonrandom"` keeps it.
- With several treatments, the default print and report now say that the
  confidence intervals, not the p values, are unadjusted for the number
  of comparisons, and the `table` of the report has no `statistic`,
  `df`, or `p.value` column.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  stops with an error when `design$assignment` differs from the
  `assignment` of the baseline comparison it reports. For a
  nonrandomized design, give `"nonrandom"` to both.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  now follows a `design$assignment` that has a name or is a factor, such
  as `c(assignment = "nonrandom")`. It used to accept such a value and
  ignore it, for every analysis, so the report of a nonrandomized design
  did not say that the groups were not formed by random assignment.
- No stored result changes: the object keeps `statistic`, `df`,
  `p.value`, and the columns of `comparisons` under either value, and
  gains `assignment`. An object saved by an earlier version, which has
  no `assignment`, is printed as with the default.

### Figures that showed something false (bug fixes)

These are the defects W1 to W8 of the figures record
([\#198](https://github.com/JUhalt/solomonR/issues/198)), which showed
something false whatever is decided about the figures’ design, and four
smaller fixes from the same record, at the end of the list.

- [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  (deprecated) set its labels `Pre:C`, `Pre:T`, `Un:C`, and `Un:T` in a
  fixed order over cells sorted by their codes, unpretested first, so
  “Pre” stood over the unpretested groups, and “C” over whichever
  condition sorted first. Each label now comes from its own cell, and
  the pretested groups are drawn on the left, as in
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md).
  The numbers 1 to 5 of the default x axis are no longer printed over
  the labels. `treat` and `pretested` must be coded 0/1 (or logical), as
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  requires without `control`: condition labels and other codings, such
  as 1/2, are refused. In the returned table, whose rows keep their
  order, `x` gives each cell’s new position: 1 and 2 for the pretested
  control and treatment, 4 and 5 for the unpretested ones.
- [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  took the scale from the family, not the link, so a Gaussian fit with a
  log link was drawn on the log scale under “Adjusted posttest mean”,
  beside observed means on the outcome’s scale. A fit whose link is not
  the identity is now labeled with its link scale and drawn without
  observed means; a fit with the identity link, of any family, keeps the
  outcome’s scale.
- The observed means of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  included participants the model did not analyze, such as pretested
  participants without a pretest under `missing_pretest = "drop"`, whom
  the help page said the figure left out. They now come from the
  participants the model analyzed, with several treatments too.
- [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  and
  [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  printed a p-value below .0005 as “p = 0.000”, though a permutation
  p-value is never 0 (Phipson & Smyth, 2010). They now give p-values as
  the package’s reports do: “p \< .001”, and otherwise three decimals
  without the leading zero, as in “p = .023”.
- The caption of `plot_power_solomon(method = "simulation")`, the only
  text that says what its bands are, ran past the edge of a figure 7
  inches wide. It is now broken into lines and set flush left under the
  figure.
- [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  and
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  drew a table of group means as groups of one participant:
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  under a subtitle that promised confidence intervals,
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  with false counts in its caption. Both now stop with an error of class
  `solomonR_summary_data_error`, which points to
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md).
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  also refuses a `y_post` that is not numeric or has no observed score.
- [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  drew a 0/1 outcome with t intervals, whose limits fall below 0 for a
  rare outcome. It now draws each group’s proportion with
  Wilson’s (1927) score interval, which stays within 0 and 1, under
  “Posttest proportion”.
- [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  left out a pretested group in which no participant had both scores,
  and gave the other groups new colors. Such a group now has its
  posttest mean and is named in the caption, and each group keeps its
  color.
- The help pages of
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md),
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md),
  and
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  now say that each row is counted as one participant: the functions
  cannot detect long data, with one row per occasion, without `id`
  (above).
- Three alt texts in the vignettes described what their figures do not
  draw: equivalence bounds (getting started), offsets of one standard
  deviation either way (missing data; they run from -25 to +10 points,
  about -2.4 to +1.0 standard deviations), and treatment effects where
  the figure draws means (teaching). Each now describes its figure, with
  its numbers.
- In the four-group figure of
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md),
  the lines were dodged among the pretested groups only and the points
  among all four groups, so a line did not end at its group’s point at
  posttest. The lines are now dodged as the points are, as they already
  were with several treatments.
- [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  labeled every group “posttest mean NA” when `y_post` was not numeric.
  It now refuses such a `y_post`, as
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  does.
- [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  (deprecated) stopped with an error when `y`, `treat`, or `pretested`
  had a missing value. Such a row is now left out, as in
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md).
- The printout of a
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  result read “Permutation p = \< .001”. It now reads “Permutation p \<
  .001”, as the package’s reports and
  [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  give it.

### Participants left out for a missing exposure are named ([\#206](https://github.com/JUhalt/solomonR/issues/206))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  leaves out a participant whose `exposure` is missing, as
  [`glm()`](https://rdrr.io/r/stats/glm.html) does, and until now said
  nothing about it. When such a participant has a posttest and their
  condition and pretesting are recorded, the fit now gives a classed
  warning, `solomonR_missing_exposure_warning`, with their number and
  their groups, as it does for a missing covariate
  ([\#193](https://github.com/JUhalt/solomonR/issues/193)). The print,
  [`summary()`](https://rdrr.io/r/base/summary.html), and the design
  statement of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  give the same numbers, and the new element `n_missing_exposure`
  returns them by group. This holds with one treatment and with several.
  No exposure is filled in.
- Each participant left out who has a posttest, and whose condition and
  pretesting are recorded, is counted once. One who lacks a covariate as
  well is counted with the missing exposures, and
  `missing_exposure_also` gives how many do. A pretested participant who
  also lacks the pretest is counted with the missing pretests under
  `missing_pretest = "drop"`, and with the missing exposures under
  `"indicator"`. They get a classed warning of their own,
  `solomonR_missing_pretest_exposure_warning`, which names them by their
  row numbers in the data (the first 10, and how many more);
  `missing_pretest_exposure_rows` returns all of them. When some of
  these participants lack a covariate too, the warnings, the print, and
  the report say how many, and `missing_pretest_exposure_covariate`
  returns the number.
- The counts of pretested participants dropped for a missing pretest, in
  the print of a fit and of a
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  result and in the reports, left out those who also lacked the
  exposure, although the warning on missing pretests counted them. They
  are now included and named, and so they are in what the unadjusted
  Pretest x Treatment is said to assume. One report still leaves them
  out: that of a
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  result when no one lacks only the pretest. The report of the fit names
  them.
- Under `missing_pretest = "indicator"`, the printed number of pretested
  participants with a posttest but no pretest is that of those kept.
  When others lacked a covariate
  ([\#193](https://github.com/JUhalt/solomonR/issues/193)) or the
  exposure as well, the print now adds how many were left out.
- With missing outcomes, the print of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  gave the selection shift of the pretested arms as that of the
  completers. When a participant is left out for a missing exposure, it
  now says that the shift is that of the participants analyzed.
- [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gains the section “Participants with a missing exposure”: what leaving
  them out assumes, and when that can bias the contrasts.
- When the only participant left out for a missing covariate
  ([\#193](https://github.com/JUhalt/solomonR/issues/193)) lacks the
  pretest as well, under `"indicator"`, the warning and the print now
  say “every other variable of the model but the pretest”, not “(but,
  for 1 of them, the pretest)”. The texts on a missing exposure do the
  same.
- No estimate, standard error, test, or interval changes. Except for the
  added sentence and this wording, both under `"indicator"`, a fit
  without a missing exposure prints and reports as before.

### Participants left out for a missing covariate are named ([\#193](https://github.com/JUhalt/solomonR/issues/193))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  leaves out a participant who lacks a value of a covariate, as
  [`glm()`](https://rdrr.io/r/stats/glm.html) does, and until now said
  nothing about it. When such a participant has the posttest and every
  other variable of the model, the fit now gives a classed warning,
  `solomonR_missing_covariate_warning`, with their number, the
  covariates they lack, and their groups, as it does for pretested
  participants without a pretest. The print,
  [`summary()`](https://rdrr.io/r/base/summary.html), and the design
  statement of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  give the same numbers, and the new elements `n_missing_covariate` (by
  group) and `missing_covariates` (by covariate) return them. This holds
  with one treatment and with several.
- [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gains the section “Participants with a missing covariate”: leaving
  them out assumes that whether a covariate is missing does not depend
  on the posttest, given the other variables of the model; it may depend
  on the covariate’s own value (Groenwold et al., 2012, p. 1266;
  Carpenter & Smuk, 2021, Table 2). It also says when a covariate
  correlated with the pretest can bias the contrasts of those who
  remain.
- A pretested participant who has the posttest but lacks both the
  pretest and a covariate gets a classed warning of their own,
  `solomonR_missing_pretest_covariate_warning`, which names them by
  their row numbers in the data (the first 10, and how many more), with
  the covariates they lack and their groups, under either
  `missing_pretest`; the new element `missing_pretest_covariate_rows`
  returns those row numbers. Under `missing_pretest = "drop"` the
  warning on missing pretests counts them, since the covariate alone
  would not bring them into the model, and neither `n_missing_pretest`
  nor `n_missing_covariate` does; under `"indicator"`, which would keep
  them, they are counted in `n_missing_covariate`. No one is counted
  twice.
- In a four-group design, the groups are named as in the design
  statement of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  (“pretested treatment” and so on), whatever the conditions are called;
  with several treatments, by the conditions, as the design statement
  names them.
- Without `y_pre`, `missing_pretest = "indicator"` warns of a missing
  covariate as `"drop"` does. Development versions stopped there with
  “argument to ‘which’ is not logical”; 0.8.2 has no `missing_pretest`.
- No estimate, standard error, test, or interval changes, and a fit with
  no participant left out for a missing covariate prints and reports as
  before. No method keeps these participants yet; whether one should,
  and which, is left to a separate issue.

### Clearer output from the SEM functions ([\#161](https://github.com/JUhalt/solomonR/issues/161))

- **The estimator in the prints.**
  [`print()`](https://rdrr.io/r/base/print.html) of
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  results now shows the estimator, as the print of
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  does.
- **The estimator error.** An estimator other than MLR or ML stops with
  an error that now says these are the two estimators solomonR plans to
  validate and points to the help page of the function called, instead
  of citing issue numbers.
- **A latent result without its model.**
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  of a
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  result whose `fit` was removed now stops with a message that says what
  the report needs, as it does for a
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  result. It failed inside lavaan before.
- **The fit of the equal-variance model.** With `equal_var = TRUE`, the
  four-group model of
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  differs from the saturated model only by the equality of the four
  posttest variances, so its chi-square is the likelihood ratio test of
  that constraint. The report and the print now give it as such (scaled
  under MLR), with the SRMR and without the CFI and RMSEA. With one
  observed variable, lavaan’s baseline model is the saturated model, an
  improper comparison model (Widaman & Thompson, 2003), and the CFI is 0
  whenever the chi-square exceeds its degrees of freedom and 1
  otherwise. With so few degrees of freedom, the RMSEA of a correct
  model too often indicates poor fit in small samples when the usual
  cutoff values are used (Kenny et al., 2015).
- **The SRMR of the equal-variance model.** The SRMR leaves out the four
  mean residuals, which are 0 because each group’s mean is free, as Shi
  et al. (2022) do for models with free means (a saturated mean
  structure). It is then the mean, weighted by group size, of the
  absolute difference between each group’s posttest variance and the
  common variance, relative to the group’s variance (0.305 on
  `solomon_example`). It is not bounded by 1, so it keeps its leading
  zero. It is the sample SRMR, which is biased upward, especially in
  small samples (Maydeu-Olivares et al., 2018; Shi et al., 2022), and no
  cutoff is applied: the cutoffs of Hu and Bentler (1999) and Shi et al.
  2018. come from studies of factor models. The stored `fitmeasures` are
        unchanged and still ask for lavaan’s default SRMR, which counts
        the mean residuals (0.216 for `solomon_example`). If lavaan
        cannot compute the SRMR, or, with very small groups under MLR,
        the scaled test, the report and the print say so instead of
        giving `NA`.
- [`?fit_solomon_sem`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  explains the test and the SRMR. The reference list gains seven
  sources, each with a note on what of it was read.
- **Tests.** The comparison of the SEM results with master’s now uses
  results stored from e2a0d24, after the pretest of the ANCOVA models
  was centered ([\#137](https://github.com/JUhalt/solomonR/issues/137)),
  at the default tolerance of testthat. It still runs only under lavaan
  0.7-3, the version that made them.
- No estimate, standard error, test, or interval changes.

### A newer version of R is required

- solomonR now requires R 4.5.0 or later; it required R 4.1.0. R 4.5.0
  is now the minimum for all of the maintainer’s R packages. R 4.2.0
  would already have been needed: ggplot2, which solomonR imports,
  imports S7, and S7 1.0.0 (released on CRAN on November 19, 2026)
  requires R 4.2.0, so a new installation on R 4.1 could no longer
  install the current ggplot2. No code of solomonR changes. The check of
  the oldest supported version of R now runs on R 4.5.0.

### Small-sample omnibus tests for designs with several treatments ([\#45](https://github.com/JUhalt/solomonR/issues/45))

- **A change in results.** With several treatments, a Gaussian outcome
  with the identity link, and the default `robust = "HC3"`,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now gives its omnibus tests as approximate Hotelling’s T-squared (AHT)
  tests (Pustejovsky & Tipton, 2018). The Wald statistic comes from the
  HC2 covariance matrix (MacKinnon & White, 1985), with each participant
  as a cluster, and is referred to an F distribution whose denominator
  degrees of freedom come from the design, not from the outcomes.
  Before, the HC3 Wald statistic over the number of treatments, k, was
  referred to F(k, N - p), with N - p the residual degrees of freedom.
  The `statistic`, `df2`, and `p.value` of these rows of `omnibus`
  change, and `df2` is usually no longer a whole number. The tests equal
  those of `robust = "CR2"` when `cluster` identifies the participants.
  The contrasts, their HC3 standard errors, and the Holm adjustment do
  not change.
- **Why.** In the package’s first simulation study of these designs, the
  former tests of Condition \| pretested and Condition \| unpretested
  rejected a true null hypothesis in up to 6.9% of replications at the
  .05 level with three treatments and 10 participants per group, so the
  rule for error control set before the study was not met. An amendment
  to the protocol, posted on issue
  [\#45](https://github.com/JUhalt/solomonR/issues/45) before any run of
  a new study, named this test as the replacement. The study of the new
  test has not yet run, and the analysis of designs with several
  treatments stays experimental.
- The `omnibus` table has a new last column, `method`, which names the
  test in every row: `"AHT, HC2 (Pustejovsky & Tipton, 2018)"`,
  `"Wald F, HC3"`, `"Wald chi-square, HC3"`, `"F, model-based"`,
  `"chi-square, model-based"`, or
  `"AHT, CR2 (Pustejovsky & Tipton, 2018)"`.
- Other families and links, `robust = "none"`, and `robust = "CR2"` give
  the same tests as before; CR2 fits now print them under the heading of
  the AHT tests. With HC3, the tests of other families and links have no
  small-sample correction, and the help page now says so.
- **A new warning.** `solomonR_small_df_warning`, the class of the
  warning for CR2 contrasts, is now also raised when an AHT omnibus test
  has 4 or fewer denominator degrees of freedom, under HC3 or CR2. For
  the AHT tests of HC3 fits, it is also raised when a group that a test
  compares has fewer than 5 analyzable participants with two or three
  treatments, or fewer than 4 with more (Zhang, 2013). In a pretested
  group, only the participants with a pretest are counted, so
  `missing_pretest = "indicator"`
  ([\#142](https://github.com/JUhalt/solomonR/issues/142), below) names
  the same groups as `"drop"` does on the same data. A fit with groups
  that small gave no such warning before.
- An omnibus test that is undefined because one of its contrasts depends
  on a participant at leverage 1
  ([\#173](https://github.com/JUhalt/solomonR/issues/173)) is `NA`, as
  before. The `df2` of an AHT test is then `NA` too.
- **Fits that stopped now return.** Without pretest scores or
  covariates, the covariance matrix of an omnibus test’s contrasts is
  singular when the outcome does not vary within two of the groups that
  Condition \| pretested or Condition \| unpretested compares, or, for
  the other two tests, within the pretested and the unpretested groups
  of two conditions: in a linear probability model with no events in two
  unpretested groups, for example. With pretest scores or covariates,
  the same holds for groups whose outcome is an exact linear function of
  them, with the slopes of the fit: with the pretest and no covariates,
  for example, the matrix of Condition \| pretested is singular when
  every pretested participant’s score changes by the same amount, or
  none changes. Such fits often stopped with “system is computationally
  singular” or “system is exactly singular”, and otherwise gave a
  meaningless statistic. When the outcome did not vary within any of the
  groups that a test compares, the test mostly gave a meaningless
  statistic. The AHT test of a Gaussian HC3 fit now has no statistic and
  no p-value (`NA`) in these cases, and the rest of the fit is computed
  as usual. A new classed warning, `solomonR_singular_test_warning`,
  names the test, and its `df2` is given. The help page gives the rule
  (“Designs with several treatments”). In checks of designs whose groups
  were within 10 times of each other in size and whose covariates were
  not nearly collinear, the rule found every test with such a singular
  matrix. With groups of more different sizes, or nearly collinear
  covariates, rounding error can exceed the rule’s bound, and the test
  is then reported with an arbitrary statistic instead of `NA`. In the
  checks, every such miss came with compared groups whose outcome was
  constant within each group (all of them, or in one design two of
  three), and, without nearly collinear covariates, the smallest ratios
  at which misses were found were 300 times, with the compared groups
  the larger (groups of 1,500 against groups of 5), and 7,500 times,
  with them the smaller (groups of 2 among groups of 15,000). Fits with
  `robust = "CR2"`, whose omnibus tests come from clubSandwich, still
  stop or give an arbitrary value on such data.
- The printed heading of the omnibus tests and the method of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  name the test and its sources, and the print, the report, and the
  subtitle of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  give a `df2` that is not whole to one decimal.
- Fits saved by earlier versions hold the former tests. They print and
  report as before, with the heading, the note, and the wording that
  describe those tests.
- The help page, the printed note, the methods guide, the roadmap, and
  the articles “Designs With Several Treatments”, “Validation Evidence”,
  and “Designs With Several Treatments: Validating the Joint Model” now
  say that the first study judged the former tests, and that the study
  of the new test has not yet run.
- The script of the first study still runs in smoke mode against the
  current package, without the comparison of the omnibus p-values of its
  HC3 fits, which the package no longer computes. That comparison holds
  at the commit that the study records.
- Zhang (2013) joins the reference list.

### Order of references under another collation (bug fix, [\#191](https://github.com/JUhalt/solomonR/issues/191))

- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  and
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  sorted their references in the order of the session’s collation, so
  the same analysis could list them in another order on another
  computer. Under a Czech collation, in which “ch” is a letter that
  comes after “h”, “Chan” came after “Groenwold” in the references of an
  analysis plan, and 18 of the package’s 68 references were out of
  place. The order under the C and English collations was right.
- The references are now sorted by the rule that
  `tools/check-references.R` checks for every reference list of the
  package: letter by letter, with each surname and each set of initials
  a field of its own, so that the end of a name comes before any letter
  (“Brown, J.” before “Browning, A.”); accented letters read as their
  base letters, from a fixed table; and a work with no date before the
  same authors’ dated works. The keys are compared byte by byte, so the
  order no longer depends on the collation.
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  is stable, so this changes its output, but only where the collation
  had sorted the references differently: under the C and English
  collations, the order of all 68 references is unchanged. That script
  now also checks the order that the package itself gives.

### Pretested participants without a pretest ([\#142](https://github.com/JUhalt/solomonR/issues/142))

- **New: `missing_pretest = "indicator"`.**
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gains `missing_pretest = c("indicator", "drop")`, for four groups and
  for several treatments. `"indicator"` keeps a pretested participant
  who has a posttest but no pretest by the missing-indicator method
  (Groenwold et al., 2012): their centered pretest is set to 0, a 0/1
  column, `pre_missing`, marks them, both pretest centers are computed
  from observed pretests only, and each pretest effect is standardized
  over all the pretested participants analyzed, with a pretest or
  without, which is the package’s own step. The standard errors of the
  pretest effects include the sampling variance of the indicator’s mean,
  stacked with the model’s and the center’s estimating equations
  (Stefanski & Boos, 2002). The method assumes that losing the pretest
  did not depend on the treatment condition. Each pretested group needs
  at least one participant analyzed with a pretest, as under `"drop"`;
  without one, the fit stops and names the group. See “Pretested
  participants without a pretest” in
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
- **`"drop"` gives the former results.** It leaves these participants
  out, as every version before did: a fixture made by the previous
  master checks, on a battery of fits, that `"drop"`, and any fit in
  which no pretested participant analyzed lacks a pretest, give
  identical results, apart from the omnibus tests of designs with
  several treatments and the lines that describe them, which change with
  [\#45](https://github.com/JUhalt/solomonR/issues/45) (above). The
  default is the first section of these notes.
- **Printed under either handling.** Whenever such a participant is
  present, the print of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  of its summary, and of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  gives their number, the pretest effects with them kept and dropped and
  the difference, their mean posttest beside that of the participants
  with a pretest, and an arm check.
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gives their number, what the handling assumes, and the pretest effects
  under the other handling. The fits return `missing_pretest`,
  `n_missing_pretest`, `missing_pretest_share`,
  `missing_pretest_sensitivity`, and `missing_pretest_arm_check`. The
  warning on missing pretests names the handling and now has the class
  `solomonR_missing_pretest_warning`.
- **One such participant, or separation.** With exactly one, the
  indicator fits that participant exactly: the treatment contrasts equal
  those of `"drop"` (but for a fit with `family = "negative_binomial"`,
  which estimates theta again with that participant in the model, and
  for the unadjusted Pretest x Treatment of
  [\#143](https://github.com/JUhalt/solomonR/issues/143), whose model
  has no indicator), and under HC3 the pretest effects have no standard
  error, by the rule of
  [\#173](https://github.com/JUhalt/solomonR/issues/173), with a warning
  that names the indicator. Under CR2, to which that rule does not
  apply, they keep one, which leaves out the variance of that
  participant’s posttest; the help and the print say so. When every
  participant kept has the same binary outcome, or a count of 0, the
  indicator’s coefficient has no finite estimate (Albert & Anderson,
  1984): the pretest effects are then infinite on the model’s scale,
  with no standard error, and the classed warning
  `solomonR_missing_pretest_separation_warning` says so.
- **[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md).**
  For a fit with the indicator,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  standardizes each participant with their own value of it, in two
  strata under `pretest_center = "observed"`. Its bootstrap refits a
  resample that draws no participant kept without a pretest without the
  indicator, where such a resample failed before, and sets the fitted
  risks of kept participants who share an outcome to that outcome,
  refitting the others without them; `indicator_refits` counts both.
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  draws the pretested groups at the indicator’s mean.
- **[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md).**
  Item 7 is rewritten as “Pretested participants without a pretest”: the
  counts of each pretested condition by the scores its participants have
  (7a); the mean posttest without and with a pretest, with
  Welch’s (1947) t test (7b); the pretest effects with them kept and
  dropped (7c); and the arm check (7d), the observed pretests by
  condition as Hedges’ g with Welch’s t test (Kayembe et al., 2020) and
  the shares without a pretest with Fisher’s exact test.
  `missing_pretest` gains columns, and the result gains
  `missing_pretest_effects` and `missing_pretest_arm_check`. The
  guidance, and the message of
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md),
  name both ways of handling them and the default.
- **Other fits.**
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  and
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  still exclude these participants, until amendments to the protocols of
  [\#57](https://github.com/JUhalt/solomonR/issues/57) and
  [\#82](https://github.com/JUhalt/solomonR/issues/82) decide; their
  prints now say why, and what that assumes.
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  still requires every pretest, and its help says what removing them
  before the call assumes.
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  gains `missing_pretest` and states the handling where it wrote
  “\[state how they are handled\]”.
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  no longer takes the indicator for a covariate that the pretest
  conditions share. The help pages of
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md),
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md),
  and
  [`solomon_effect_sizes()`](https://juhalt.github.io/solomonR/reference/solomon_effect_sizes.md)
  say what each does with these participants: the analyses of the
  posttests of all four groups keep them, those that need both scores
  leave them out, and the ANCOVA modes of the two SEM fits keep them by
  full-information maximum likelihood.
- **A change in behavior: a reserved name.** No covariate can be named
  `pre_missing`, in any fit, with a pretest or without, as no covariate
  can be named `pre_obs` or `condition`
  ([\#174](https://github.com/JUhalt/solomonR/issues/174)): such a
  covariate now stops with an error of class `solomonR_covariate_error`.
  Rename it.
- **The validation study is reported** in a new article, “Missing
  Pretests: Validating the Default”, with 5,000 replications of 472
  scenarios. `"indicator"` passed every rule posted on
  [\#142](https://github.com/JUhalt/solomonR/issues/142) when the loss
  of pretests did not depend on the treatment arm, so by those rules it
  is now the default for gaussian, logistic, and Poisson fits, as the
  first section of these notes says. When the loss does depend on the
  arm, which the study described without a rule, `"indicator"` was
  biased for Treatment \| pretested by 0.12 to 0.25 SD, with coverage
  down to .077, against 0 to 0.04 SD under `"drop"`, and the arm check
  found that loss in 33% of studies with 50 per group and 87% with 200.
  `"drop"` biases the pretest effects unless pretests are lost
  completely at random within each arm. The two weighted forms of the
  indicator method failed and are not adopted. The Validation Evidence
  page has the study’s main results.

### fit_solomon_mmrm(): corrected help text and a print note ([\#57](https://github.com/JUhalt/solomonR/issues/57))

- **A correction: SAS PROC MIXED.** The help page of
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  said that its Kenward-Roger computation reproduces SAS PROC MIXED.
  That holds for the unstructured covariance matrix only, as the third
  amendment of the protocol on
  [\#57](https://github.com/JUhalt/solomonR/issues/57) pointed out. When
  the unstructured model does not converge and the function falls back
  to another structure, it gives the first-order form of the adjustment,
  without the second-derivative term that the default of SAS includes
  for those structures (SAS Institute Inc., 2009). The help page now
  says so, and so does the article “Longitudinal Designs: Validating the
  Repeated-Measures Analysis”. No result changes.

- **Limits stated.** The help page has a new section, “Limits”. It says
  what the model assumes and where its standard errors are approximate,
  whatever a simulation study shows:

  - Under dropout that depends on earlier scores, standard errors from
    the expected information can be wrong at any sample size (Kenward &
    Molenberghs, 1998). In the simulations of Maruo et al. (2020) they
    were too small when each arm had its own covariance matrix. In this
    model that bears on the pretest effects, which compare groups whose
    matrices are estimated separately.
  - The treated and the control group of a pretest condition share one
    covariance matrix (Gosho & Maruo, 2018).
  - A fallback structure is chosen by AIC, which is unreliable in small
    samples (Gomez et al., 2005; Skene & Kenward, 2010), and the
    inference after a fallback has not been evaluated for this function.
  - Outcomes that are not normal have not been studied for this
    function, and Kenward-Roger tests can fail when the outcome is
    skewed (Arnau et al., 2012).

  The section “Model” now also says which pretest center is unbiased for
  each kind of loss before the first posttest, as the fourth amendment
  on [\#57](https://github.com/JUhalt/solomonR/issues/57) asked.

- **A note in the printed output.** A printed fit with a pretest and
  missing posttests now ends with a one-line note: “Pretest effects: SEs
  can be too small if dropout depends on earlier scores.” The section
  “Limits” of
  [`?fit_solomon_mmrm`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  explains it. A posttest counts as missing whether its value is `NA` or
  its row is absent. A fit with every posttest observed, and a fit
  without a pretest, print as before. The third amendment on
  [\#57](https://github.com/JUhalt/solomonR/issues/57) fixed this note
  in advance, whatever the confirmatory study shows. The article
  “Missing and Repeated Posttests” now explains the note in its example
  and says that under such dropout the model’s estimates stay valid but
  its standard errors can be wrong (Kenward & Molenberghs, 1998).

- **References.** The reference list gains the seven sources named
  above. Gomez et al. (2005) and Gosho and Maruo (2018) were read in
  their abstracts only, and Maruo et al. (2020) and Skene and Kenward

  2010. in their accepted manuscripts; the list says so.

- Tests check that the note is printed for a fit with a pretest and
  missing posttests of either kind, and for no other fit.

### Ties and degenerate labelings in perm_solomon() (bug fix, [\#134](https://github.com/JUhalt/solomonR/issues/134))

- **A change in behavior: four supported models.**
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  supports the models the package documents and validates: the Gaussian
  (identity link), binomial (logit link), and Poisson (log link) models,
  and `family = "negative_binomial"`. Any other family or link now stops
  with an error of class `solomonR_perm_family_error`, at the
  participant and the cluster level, although such fits ran before:
  quasi families, other links (such as the probit, complementary
  log-log, cauchit, square root, and identity links of the binomial and
  Poisson families, and the log link of the Gaussian family), and a
  `MASS::negative.binomial(theta)` family object. The review of
  [\#132](https://github.com/JUhalt/solomonR/issues/132) found p-values
  too small with other links. A quasi-binomial or quasi-Poisson model
  gives the coefficients and HC3 standard errors of its parent family,
  so refit it with [`binomial()`](https://rdrr.io/r/stats/family.html)
  or [`poisson()`](https://rdrr.io/r/stats/family.html); refit a
  `negative.binomial(theta)` model with `family = "negative_binomial"`.
  A negative binomial fit with a `cluster` and HC3 standard errors is
  still permuted at the cluster level.
- **A change in results: missing values.** Treatment labels are now
  permuted only among the participants in the model. A participant whose
  posttest, covariate, or treatment is missing enters no refit and was
  permuted before, which changed how many treated participants the model
  saw and could empty an arm. For data with missing values, p-values
  change, and a seed draws different permutations than before, so old
  seeds do not reproduce old p-values there. Data without missing values
  are permuted as before.
- **Ties are found by structure.** Permutations that give every arm the
  same participants as the model sees them (the same outcome,
  covariates, and exposure) are computed once, and a permutation that
  swaps the arms of a pretest condition gets the statistic of its swap,
  so their ties are exact. Each refit is taken to the exact
  maximum-likelihood estimate, with the HC3 variance computed there
  (MacKinnon & White, 1985); before, the variance used the working
  weights of [`glm()`](https://rdrr.io/r/stats/glm.html)’s next-to-last
  iteration, which made ties in models fitted by iteration depend on
  rounding (item 1). The tie window that remains is measured on each
  call from the rounding error of the statistics closest to the observed
  one, never below a relative 2^-40, in place of the fixed 1e-10 and
  1e-6. The outcome of a Gaussian fit and any matrix covariate are moved
  by one of their own values before the refits, so scores and matrix
  covariates far from zero give the same p-value (items 6 and 9). A
  classed warning, `solomonR_perm_margin_warning`, says when a count
  rests on a numerical margin. p-values change where ties were
  miscounted before (items 1, 6, and 7, and item 9 with a matrix
  covariate; with a numeric covariate, item 9 was fixed by
  [\#137](https://github.com/JUhalt/solomonR/issues/137), below): in the
  cases found, they were too small, except for item 7’s, which was too
  large.
- **Degenerate permutations are counted, not dropped.** A permutation
  that empties an arm (no events, or only events, in a cell the contrast
  uses), separates the outcome by a covariate, or leaves both arms
  constant has an infinite statistic, which now counts as at least as
  extreme as any other, for both statistics. Before, such statistics
  were dropped, or rounding decided whether they counted, and the
  p-value was too small (items 2, 3, and 4). An observed infinite
  statistic, which stopped the test or gave a large finite value before,
  now gives the share of permutations whose statistic is also infinite:
  with successes 6, 4, 4, and 0 of 10, .088 for both statistics, where
  the studentized statistic gave .006. A contrast of exactly 0 with no
  spread counts as 0. A degenerate cell that the contrast does not use
  takes the value of the limiting model. A classed warning,
  `solomonR_perm_infinite_warning`, says when half or more of the
  permutations used have an infinite statistic, since p cannot then be
  small.
- **Left out, or stopped.** A permutation under which a covariate
  collinear with the cells leaves the contrast not estimable is left
  out, also when it empties an arm, and so is a refit that fails;
  `n_left_out` counts them. With the studentized statistic, a
  permutation that gives a participant leverage 1 in a cell the contrast
  uses (an arm of one, or a covariate value no one else in it shares)
  stops the test with `solomonR_perm_leverage_error`, since its HC3
  standard error is not defined; the difference statistic is still
  available. A contrast that is not estimable under the observed labels,
  or under every permutation, stops with
  `solomonR_perm_estimable_error`. The unclassed errors “Could not
  calculate the observed permutation-test statistic.” and “No valid
  permutation statistics were obtained.” are gone. A classed warning,
  `solomonR_perm_convergence_warning`, says when a refit failed or did
  not converge.
- **No variation.** An outcome that takes one value among the
  participants in the model in a pretest condition the contrast uses now
  stops with `solomonR_perm_no_variation_error` when the contrast is 0
  or undefined under every permutation (item 5: before, rounding noise
  divided by rounding noise gave a p-value, or an unclassed error). When
  the contrast still varies, through the other condition, a covariate
  the conditions share, or the exposure, the test gives its p-value with
  a classed warning, `solomonR_perm_no_variation_warning`, that names
  the condition. The same holds for the cluster scores at the cluster
  level.
- Every error of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  above has the parent class `solomonR_perm_error`.
- **The cluster level.** The first stage is fitted to the covariates
  standardized as the fit’s inference was, so covariates far from zero
  no longer move the statistics (item 10). Arms whose cluster scores are
  constant give an infinite studentized statistic, counted, or 0 when
  the contrast is 0 too, and an observed infinite statistic gives a
  p-value; before, such allocations were dropped and an infinite
  observed statistic stopped the test. Other cluster-level results are
  unchanged.
- **The result.** `z_perm` (with `return_dist = TRUE`) now has one entry
  per permutation, in the order drawn: `NA` for a permutation left out,
  `Inf` for an infinite statistic. Before, it held the finite statistics
  only, so its positions shifted. `valid_reps` counts the permutations
  used, infinite ones included. `z_obs` can be `Inf`. New elements:
  `n_infinite` and `n_left_out` at both levels; at the participant
  level, `n_classes`, the number of classes computed; and
  `tie_tolerance` and `tie_scale`, the tie window and the unit floor
  used to count ties.
- **The print.** “Valid permutations” is now “Permutations used”, since
  infinite statistics count as used. New lines give the number of
  infinite statistics, counted as at least as extreme, and of
  permutations left out; under an infinite observed statistic, a note
  says why it is infinite and, at a bound or under separation, that the
  estimate printed is where the fit stopped. “Permutation distribution
  retained” counts the entries that are not `NA`.
- **[`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)**
  prints the p-value of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  for every supported model, also for an object without `p_perm`: it
  recomputes it from the window and unit floor the object records, over
  the entries of `z_perm` that are not `NA`, as b / M when every
  allocation was used. Before, it used the tolerance of a linear model
  for every object without a p-value (item 8), and (b + 1) / (M + 1)
  when every allocation was used. An object saved by an earlier version
  records no window and is recounted as
  [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  recounted it then, except for that b / M. Infinite statistics are
  counted, not drawn, and a caption says how many there are and whether
  the observed one is infinite.
- **[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)**
  says, when the observed statistic is infinite, why, and that only
  permutations whose statistic was also infinite counted as at least as
  extreme.
- **Speed.** The design of the refits is built once, the Gaussian model
  is refitted by one QR decomposition, and each class is computed once.
  On twelve realistic data sets, in alternating rounds on one machine,
  the test took 42 seconds of CPU time in all, against 139 before. Only
  a binary outcome with a continuous covariate, where every permutation
  is its own class, took longer than before (1.08 times as long).
- The reference set of
  [\#134](https://github.com/JUhalt/solomonR/issues/134)
  (`tools/perm-reference/` in the source repository, and the fixture
  `tests/testthat/fixtures/perm-reference.rds`) gives the exact count of
  every case, decided before the remedy was chosen;
  `tests/testthat/test-perm-reference.R` checks the package against it,
  every count exactly, and `SOLOMONR_PERM_REFERENCE=full` runs every
  case of the fixture. The help page,
  [`?perm_solomon`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  states the rules and the limits that remain.

### Empty cluster IDs (bug fix, [\#183](https://github.com/JUhalt/solomonR/issues/183))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  with `robust = "CR2"` refused a missing cluster ID (`NA`) for a
  participant included in the model, but accepted an empty one (`""`)
  and fitted, with four groups and with several treatments.
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  on such a four-group fit then stopped with an internal error that did
  not say what was wrong: “missing value where TRUE/FALSE needed” when
  whole clusters were assigned to the four groups, and “subscript out of
  bounds” when pretesting was assigned within clusters. So did
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  on a fit with a `cluster` and HC3 or model-based covariance, which
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  does not check. On a binary CR2 fit with pretesting assigned within
  clusters, `marginal_solomon(method = "cluster_summary")` gave `NA` for
  every contrast, with no error or warning. An ID of white space only,
  such as `" "`, was taken as a label like any other.
- A cluster ID that is `""` or only white space (spaces, tabs, or line
  breaks, which [`trimws()`](https://rdrr.io/r/base/trimws.html)
  removes) is now refused for a participant included in the model, where
  a missing ID is refused: in the CR2 fits of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  with four groups and with several treatments; and, for a fit that
  holds one (a fit made by an earlier version, or, in
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  one with a `cluster` and another covariance), in
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  and `marginal_solomon(method = "cluster_summary")`. The message is
  “`cluster` is empty (”“) or only white space for participants included
  in the model. Give every cluster a label.” A factor `cluster` is taken
  by its labels: a level `""` that a participant in the model has is
  refused, and an unused level is not. An empty ID of a participant
  outside the model, such as one without a posttest, is not refused.
- The error, and the error for a missing ID, now have the class
  `solomonR_cluster_error`. The message for a missing ID is unchanged.
- [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  now warns of assigned participants whose cluster ID is empty (check
  `empty_cluster`), as it warns of those without one
  (`missing_cluster`).
- A factor `cluster` with the level `NA`, which
  [`addNA()`](https://rdrr.io/r/base/factor.html) or
  `factor(x, exclude = NULL)` makes, is now taken as missing for a
  participant who has that level, in every function. The CR2 fits had
  stopped with an internal error from clubSandwich, “non-conformable
  arguments”; they now give the error for a missing ID. On a CR2 fit
  made by an earlier version,
  `marginal_solomon(method = "cluster_summary")` with pretesting within
  clusters gave `NA` for every contrast; it now gives that error too.
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  had counted the level as a cluster and did not warn; it now counts
  those participants under `missing_cluster`. An unused level `NA` is
  not refused.
- A numeric cluster ID `NaN`, which the CR2 fits refused as missing, is
  now refused by
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  too, which had taken it as the label “NaN”.
- What changes: data with an empty or white-space cluster ID for a
  participant in the model, which CR2 fits accepted, now stop; give
  every cluster a label. Fits whose cluster IDs all have a label give
  the same results as before.
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  (under `cluster`),
  [`?perm_solomon`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  [`?marginal_solomon`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and
  [`?validate_solomon`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  say so.

### Seeded results under another collation (bug fix, [\#179](https://github.com/JUhalt/solomonR/issues/179))

- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  with a clustered fit took the clusters in the order in which the
  session’s collation sorts their IDs. When there are more possible
  allocations than `reps`, it draws the allocations at random, and the
  same seed then drew them for other clusters under another collation.
  So a seeded p-value differed from one session to another by Monte
  Carlo error: for instance, between an English session and one started
  with `LC_COLLATE=C`, or inside `withr::with_collate("C", ...)`. Both
  p-values were valid, but the result could not be reproduced exactly,
  and no message said why. The print,
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and
  [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  carried the difference, and so did `z_perm` with `return_dist = TRUE`.
  This happened in both designs (clusters assigned to the four groups,
  and pretesting within clusters), for IDs that the two collations sort
  differently: names that start with capital and lower-case letters
  (`north01`, `South02`), or that contain accented letters or, in some
  collations, punctuation such as underscores. A factor cluster was
  sorted by its labels in the same way. Within one session, a seed gave
  the same result. The participant-level test, and a cluster test that
  uses every allocation, gave the same p-value in every session.
- [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  listed the levels of a character or factor covariate in the order of
  the session’s collation; a factor’s own level order was not used. With
  three or more levels, its Fisher test of loss by level simulates the
  p-value from tables drawn under a fixed seed, so that p-value, and the
  printed summary, changed with the collation too.
- The clusters, and the levels of such a covariate, are now taken in the
  C locale’s order (the order of the characters’ Unicode code points, in
  which capital letters come before lower-case ones and accented letters
  after both) in every session. A factor is still taken by its labels,
  now in that order, not by its level order. The IDs and levels
  themselves are not changed. Text as
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) returns it is
  ordered by its bytes, which gives that order for a UTF-8 file in any
  session, including one whose native encoding is not UTF-8, such as a
  session started with `LC_ALL=C`. In a session whose native encoding is
  a single-byte code page, such as Windows-1252 (R 4.1 on Windows) or
  Latin-1, text in that encoding is ordered by its bytes too, as a C
  session there ordered it before; that order can differ from the order
  of the same text in UTF-8, as it does for the euro sign and curly
  quotes in Windows-1252. There R takes such text and the same letters
  marked as UTF-8 or as Latin-1 as one value, although their bytes
  differ. A value that comes in more than one of these forms is placed
  by the form whose bytes come first, text marked as Latin-1 being taken
  by its bytes in UTF-8, and keeps the form in which it first appears in
  the data, so the order of the rows does not move it. For instance, `é`
  that comes both in Windows-1252 (e9) and in UTF-8 (c3 a9) comes before
  `Ä` (c4), and `À` that comes in both (c0 and c3 80) before `Á` (c1).
  In a session whose native encoding is not UTF-8, R takes text with the
  same bytes marked as native and as UTF-8 as two values; the one marked
  UTF-8 comes first, whatever the collation.
  [`?perm_solomon`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  (under `seed`) and
  [`?check_solomon_missing`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  say so.
- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  stopped with “Character encoding must be UTF-8, Latin-1 or bytes” on a
  binary or count fit with a pretest and a character covariate with
  accented levels, as
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) returns them
  in a UTF-8 session (the default on macOS and Linux, and on Windows
  since R 4.2). It came in after the 0.8.2 release, with the check of
  the levels that the model does not have
  ([\#171](https://github.com/JUhalt/solomonR/issues/171)). A fit now
  stores such a covariate as a factor
  ([\#170](https://github.com/JUhalt/solomonR/issues/170)), and the note
  names those levels in the order of the factor’s levels. A fit that
  stores it as character, as fits made before
  [\#170](https://github.com/JUhalt/solomonR/issues/170) did, no longer
  stops either, and its note names those levels in the C order.
- What changes: outside a session whose collation is C, a seeded cluster
  p-value with random allocations (`exact = FALSE`), for IDs that the C
  locale and the session sort differently, is now the one that a C
  session gave before. So is the simulated p-value of
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  for such levels (its `covariates` argument came after the 0.8.2
  release). A seeded p-value reported from such a session will differ
  when the analysis is rerun. Other results change in order, and in
  value only by rounding error: when every allocation is used, `z_perm`
  comes in another order, its values can differ in the last digits, and
  the p-value is the same; and the rows of a covariate’s table in
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
  and the levels in its printed summary, come in another order with two
  levels too, where the exact test’s p-value can differ by rounding
  error. In a session whose native encoding is not UTF-8, text marked as
  UTF-8 or as Latin-1 (as
  [`Encoding()`](https://rdrr.io/r/base/Encoding.html) shows;
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) marks text as
  native) was converted to that encoding to be sorted, and is now
  ordered by its bytes in UTF-8. Where that encoding lacks the accented
  letters, as in a session started with `LC_ALL=C`, IDs and levels with
  such letters were sorted as if each came before every unaccented
  letter, and now come after them, as in a UTF-8 session. In a
  single-byte code page, the order can change where such text is mixed
  with accented text in the code page, or holds characters, such as the
  euro sign, that the code page orders differently from UTF-8. So seeded
  and simulated p-values for such IDs and levels can change there too,
  under the C collation as well.
- What does not change: any result in a session whose collation is C,
  except for the text marked as UTF-8 or as Latin-1 just described; in
  every session, results for IDs and levels that both orders sort the
  same: numeric IDs, names of letters and digits in one case (`n01`,
  `N01`), and zero-padded names (`school01`); and the participant-level
  test. The package’s cluster simulation study numbers its clusters, so
  its results stand.
- Tests check, with mixed-case IDs and more allocations than `reps`, in
  both designs and with `return_dist = TRUE`, that
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  gives the same result under the session’s collation (or an English
  one, when the session sorts the IDs as C does) and under C; the same
  result as with the IDs replaced by zero-padded labels in their C
  order, and as with a factor cluster whose levels are in the order of
  the data; and the same p-value, with statistics equal to rounding
  error, when the rows are shuffled. They check that a test that uses
  every allocation gives the same `z_perm`, in the same order, under
  both collations; that seeded p-values for IDs `c1`, `c2`, … are those
  of the previous version, under both collations; and that
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  gives the same table under both collations, with the levels in the C
  order and the p-values that a C session gave before, for a character
  and a factor covariate, and with two levels. In a UTF-8 session, they
  check that accented IDs and levels marked as
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) marks them
  give, in the C order, the results of the same text marked as UTF-8, in
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  (both designs),
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
  and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  where a participant outside the model from a site that the model has
  is standardized over; and that a fit storing those sites as character,
  as fits made before
  [\#170](https://github.com/JUhalt/solomonR/issues/170) did, gives the
  same results, with the levels the model does not have named in the C
  order. They check that the IDs and levels come back with their own
  bytes and encoding marks, for text marked as UTF-8, as Latin-1, and as
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) marks it, and
  that a byte below 0x10, such as a tab, takes its place in the C order.
  In a session started with `LC_ALL=C` (skipped on CRAN), they check
  that text as [`read.csv()`](https://rdrr.io/r/utils/read.table.html)
  returns it there keeps its values and gives the results of a UTF-8
  session in all three functions, and that IDs marked as UTF-8 or as
  Latin-1 are put in the C order. In a session whose native encoding is
  Windows-1252 or Latin-1 (skipped on CRAN and where no such locale is
  available), with an ID or a level in UTF-8 in some rows and in the
  code page in others, they check that reversing the rows changes
  neither the order of the clusters and levels nor the results of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  (both designs) and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md).
  There they check that `é` and `À`, in the code page and in UTF-8 or
  Latin-1, are placed by the form whose bytes come first, whichever
  comes first in the data, and come back as they first appear; and that
  the same bytes marked as native and as UTF-8 come with the one marked
  UTF-8 first, under the collation of the code page’s locale.

### Character covariates and the collation (bug fix, [\#170](https://github.com/JUhalt/solomonR/issues/170))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  kept a character covariate as character, in `fit$data` and in the
  model frame of `fit$model`. R makes such a covariate a factor each
  time it builds a design, with its levels sorted by the collation in
  force at that moment (`Sys.getlocale("LC_COLLATE")`), but the
  coefficients took their names and order from the levels sorted when
  the fit was made. Under a collation that sorted the values in a
  different order,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  paired a design coded one way with coefficients coded the other, and
  their results were wrong, without an error or a warning. This
  happened, for instance, to a fit saved with
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html) and read in a
  session with another collation, or analyzed after
  `Sys.setlocale("LC_COLLATE", "C")`. The C collation sorts capitals
  first, so values that begin with capital and lower-case letters, such
  as `north`, `South`, and `west`, sort differently there, and so can
  values with accented letters. Factor, logical, and numeric covariates
  were not affected, nor were character values that sort the same in
  both collations.

  - In
    [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
    every method but `"cluster_summary"` was affected, under either
    center, for binary, Poisson, and negative-binomial fits, with HC3 or
    CR2 standard errors: the estimates, the delta-method standard
    errors, and the CR2 degrees of freedom were wrong. In the issue’s
    example, the pretest main effect was a risk difference of -0.0245
    instead of 0.0402. The bootstrap standard errors and limits were
    right, but they were not those of the estimates reported with them.
    When pretested participants with a pretest were outside the model,
    as when their posttest was missing, it stopped with “subscript out
    of bounds” instead.
  - In
    [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
    for four-group fits and fits with several treatments, the
    model-adjusted cell means and their standard errors were wrong (in
    the example, every cell shifted by -0.350 on the logit scale), and
    so were their CR2 degrees of freedom when the fit had no numeric
    covariate. The difference of differences, and the Pretest x
    Treatment estimate in the subtitle, were right.

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now stores each character covariate as a factor, made with
  [`factor()`](https://rdrr.io/r/base/factor.html) when the fit is made,
  so its levels are sorted by the same collation as the levels its
  coefficients are named and ordered by. `fit$data` and the model frame
  of `fit$model` hold a factor where they held character, and code of
  your own that reads `fit$data` will see the change. A level seen only
  in rows the model does not use is a level of the factor in `fit$data`
  but has no coefficient. The coefficients, the effects, and every other
  result are as before. A character matrix column of one column, which
  [`glm()`](https://rdrr.io/r/stats/glm.html) takes as one categorical
  covariate, is stored as a factor too.

- A fit saved by an earlier version still holds character. Under a
  collation that sorts the covariate’s values, among the participants
  the model used, in a different order than the session that made the
  fit,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  now stop with an error of class `solomonR_collation_error` instead of
  giving wrong results: refit it with this version, or analyze it under
  the collation of the session that made it. They check two things: that
  the levels of each character covariate in the rows the model used,
  sorted by the collation in force, are the levels stored with the fit
  (`fit$model$xlevels`), and that the columns of the design rebuilt from
  the fit are the names of its coefficients, in their order. The levels
  are needed for a fit made under contrasts such as `contr.sum` or
  `contr.helmert`, whose columns are numbered (`site1`, `site2`)
  whatever the order of the levels. The error names the covariates whose
  levels change order. Under the fit’s own collation such a fit gives
  the results of the same fit made by this version, also when a level
  occurs only in rows the model did not use.
  `marginal_solomon(method = "cluster_summary")`, which does not use the
  covariates, does not stop under any collation.

- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  also refits the model under the collation in force. Its statistic uses
  only the treatment coefficients and their variance, which do not
  depend on how a covariate is coded, so the coding of a character
  covariate did not change its results; it is unchanged.

- Tests fit under the session’s collation and analyze under another: C,
  or, where the session already sorts the test values as C does, an
  English collation. They compare the results with those of the same fit
  with the covariates given as factors, and check that fits stored as
  earlier versions stored them stop, whether made under
  `contr.treatment`, `contr.sum`, or `contr.helmert`, and that such a
  fit runs under its own collation when a level occurs only in rows the
  model did not use. Those that need another collation are skipped where
  none is available.

### Covariates named pre_obs or condition (bug fix, [\#174](https://github.com/JUhalt/solomonR/issues/174))

- The model of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  names the pretest `pre_obs` and, with several treatments, the
  condition `condition`. A covariate of either name was refused only
  when the model had that column: `pre_obs` when `y_pre` was given, and
  `condition` with several treatments. Several functions that take a fit
  decided by the column name whether it had a pretest or several
  treatments. So a covariate named `pre_obs` in a fit without a pretest
  was taken for the pretest, and one named `condition` in a four-group
  fit for the condition, without an error or a warning. The fit’s
  coefficients and effects were right. With a covariate named `pre_obs`
  and no pretest:

  - [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
    reported `pretest_adjusted = TRUE`, filled in `pretest_sensitivity`,
    and printed that the risks were standardized over the pretest, with
    a block comparing the two pretest centers. Under
    `pretest_center = "observed"` its estimates and standard errors were
    wrong: it standardized the pretested cells over every pretested
    participant with the covariates recorded, those without an outcome
    included. In the issue’s example, the average treatment effect was a
    risk difference of 0.04678 instead of 0.04730. At the default center
    the estimates and standard errors were right.
  - [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
    wrote that the model adjusted for the pretest score and, on a link
    other than the identity, added the note on the pretest effects at
    the mean pretest, with their references.
  - [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
    [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
    and `plot_solomon_effects(bounds = )` warned about the pretest as a
    covariate: for the pretest effects on any link but the identity, and
    for the Pretest x Treatment contrast on any link but the identity
    and the log.
  - When `pre_obs` was the only numeric covariate, the robust
    covariances skipped the accurate computation of
    [\#137](https://github.com/JUhalt/solomonR/issues/137). On nearly
    collinear designs the standard errors of the fit, of
    [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
    and of the CR2 delta method of
    [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
    were off, or NaN.

  With a covariate named `condition` in a four-group fit without a
  pretest, the range “by group” of the attrition line in
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  was counted over the covariate’s levels instead of the four Solomon
  groups.

- `pre_obs` and `condition` are now reserved in every fit, on top of the
  names refused before: with or without `y_pre`, and with one treatment
  or several. A covariate of either name stops with the error of class
  `solomonR_covariate_error`. Rename that column. `condition` is now
  refused in a four-group fit with a pretest as well, where it worked.
  `treat` stays free with several treatments, where it works.
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  without numeric `y_pre` fits no model, so it now checks these two
  names itself, with the same error, and also `log_exposure`, which
  every fit reserves too and which it accepted. The message names the
  covariate and says which names are reserved: in a fit, the names
  reserved in its design; in
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  without numeric `y_pre`, that
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  reserves `pre_obs`, `condition`, and `log_exposure` in every fit. For
  every reserved name, the message now begins “Rename these covariates,
  whose names are reserved:” instead of “whose names the model uses:”.

- A fit saved by an earlier version can still hold such a covariate.
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and the warnings of
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  and
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  now ask the fit whether it has a pretest (`fit$pretest_mean`), as
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  already did, and the attrition line counts the conditions only in a
  fit with several treatments. This reads correctly the fits made by
  development versions since
  [\#104](https://github.com/JUhalt/solomonR/issues/104), which added
  `fit$pretest_mean`. Two cases remain:

  - A fit saved by solomonR 0.8.2 or earlier has no `fit$pretest_mean`,
    so a covariate named `pre_obs` in it is still taken for the pretest.
    Such a fit has no attrition line, which
    [\#135](https://github.com/JUhalt/solomonR/issues/135) added, so a
    covariate named `condition` changes nothing there.
  - In a fit without a pretest whose only numeric covariate is named
    `pre_obs`, the stored covariance is not recomputed. The CR2 delta
    method of
    [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
    the CR2 degrees of freedom of
    [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
    and the studentized statistic of
    [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
    are computed when they run, but they still skip the computation of
    [\#137](https://github.com/JUhalt/solomonR/issues/137) for such a
    fit. On nearly collinear designs, its standard errors can still be
    off.

  Refit such a fit with the covariate renamed.

- The indicator of a factor’s level can still be named `pre_obs` in the
  model matrix, as for a factor `pre` with a level `_obs`. In a fit
  without a pretest,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  reported such a fit as adjusted for the pretest, though its estimates
  and standard errors were right. When the indicator was collinear with
  other terms, the error of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  called it “pre_obs (the pretest, `y_pre`)”, in a fit with a pretest or
  without, as the label went by the column’s name. Neither happens now:
  the error finds the pretest’s column by its position in the model, as
  the computation of
  [\#137](https://github.com/JUhalt/solomonR/issues/137) finds the
  columns it rescales, and gives the label to that column alone.

- Tests check the refusals in four-group and six-group fits, from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
  with and without a pretest, and `log_exposure` in
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md).
  They test the check that
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  makes itself both without `y_pre` and with a `y_pre` that is not
  numeric. For a fit made as the development version made it before this
  change, they check that
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  (the delta method under HC3 and CR2, and the bootstrap, each at both
  centers),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  the warnings, and the attrition line of
  [`print()`](https://rdrr.io/r/base/print.html),
  [`summary()`](https://rdrr.io/r/base/summary.html),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  equal those of the same fit with the covariate renamed. They also
  check the factor `pre` with a level `_obs` in
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and in the collinearity error with and without a pretest: for terms
  that [`glm()`](https://rdrr.io/r/stats/glm.html) finds collinear, and
  for terms collinear but for rounding, which only the check of
  [\#137](https://github.com/JUhalt/solomonR/issues/137) finds.

### Ordered occasions in fit_solomon_mmrm() (bug fix, [\#172](https://github.com/JUhalt/solomonR/issues/172))

- [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  fitted the model with `occasion` as given, but built the rows from
  which it estimates each contrast with occasion as an unordered factor,
  and matched those rows to the model’s coefficients by name. R codes an
  ordered factor by the second element of the contrasts option
  (`options("contrasts")`) and an unordered one by the first, so with an
  ordered `occasion` the rows and the model were coded differently.
  Under the default option, the names differed: the function stopped
  after fitting, saying that some terms were not estimable and that
  every group should be observed at every occasion, advice that did not
  apply. Under some other options, both codings named their columns the
  same way, and the estimates, standard errors, and intervals were
  wrong, without an error or a warning: for instance, with occasions
  labeled 0, 1, 2 under
  `options(contrasts = c("contr.treatment", "contr.sum"))`. A numeric
  occasion and an unordered factor were not affected.
- An ordered `occasion` is now used as an unordered factor, in its level
  order, so it gives the same results as an unordered factor with the
  same levels. The returned `model` codes it as an unordered factor, by
  default with treatment contrasts, not with polynomial contrasts.
- The rows are now coded with the contrasts of the fitted model
  (`mmrm::component(fit, "contrasts")`), so each row is matched to
  coefficients of the same coding, whatever that coding is.
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  now needs mmrm 0.3.13 or later, the first version whose `component()`
  returns the contrasts, and stops with a message saying so when an
  earlier version is installed; DESCRIPTION suggests that version. The
  tests, the example, and the articles that use mmrm check its version
  too. Estimates for a numeric occasion and for an unordered factor are
  unchanged.
- When no analyzed participant has a posttest at an occasion, for
  instance at a wave not yet collected, or when the only posttests there
  belong to participants left out of the model,
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  now stops before fitting the model, with a message that names the
  occasion and suggests removing its rows. mmrm drops such an occasion,
  so the fitted model has no coefficients for it. Before, the function
  usually stopped after fitting, saying that some terms were not
  estimable, and the terms it named were not always those of the empty
  occasion; when only one occasion had posttests, it said instead that
  the model did not converge.
- An `occasion` factor with values at an `NA` level, as made by
  [`addNA()`](https://rdrr.io/r/base/factor.html), now stops with the
  message that `id` and `occasion` must not be missing. No contrast can
  be estimated at such an occasion; before, the function stopped later
  with a less clear error. An unused `NA` level changes nothing.
- Tests check that an ordered occasion gives the same effects as an
  unordered one with Kenward-Roger and Satterthwaite degrees of freedom,
  with and without a pretest, with `pretest_center = "observed"`, with
  unused levels in another order, and under
  `options(contrasts = c("contr.treatment", "contr.sum"))` with
  occasions 0, 1, 2; that rows coded with the model’s contrasts give the
  same effects when the model itself is fitted with an ordered occasion;
  that an occasion where no analyzed participant has a posttest stops
  before the model is fitted; that a group with no posttest at an
  occasion still stops, naming the terms that are not estimable; that an
  occasion factor with values at an `NA` level stops as missing, and
  that an unused `NA` level gives the same results; that a missing
  occasion of any type stops before the model is fitted; that the
  version check compares with the minimum DESCRIPTION suggests; and that
  the function stops with a message when the check fails.

### Covariate levels the model does not have (bug fix, [\#171](https://github.com/JUhalt/solomonR/issues/171))

- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  stopped with R’s error “factor site has new levels D” when a level of
  a factor, character, or ordered covariate occurred only among
  pretested participants who had a pretest but were outside the model,
  for example because their posttest was missing. It stopped at either
  `pretest_center`, including the default `"analyzed"`, which does not
  use these participants, with the delta method and with the bootstrap,
  for binary, Poisson, and negative-binomial fits. The message named
  only the first such covariate. `method = "cluster_summary"` was not
  affected. The error came in with the `"observed"` standardization
  ([\#135](https://github.com/JUhalt/solomonR/issues/135)), after the
  0.8.2 release.
- The model has no coefficient for such a level, so these participants’
  risks cannot be predicted. They are now left out of the `"observed"`
  standardization, as a participant who lacks a covariate already was.
  Every factor, character, and ordered covariate is checked. The results
  equal those of the data without these participants, at either center,
  with the delta method and with the bootstrap.
- `standardized` gains two counts of the pretested participants with a
  pretest who are outside the model and left out of the `"observed"`
  set: `missing_covariate`, for those who lack a covariate (whatever
  their other covariates), and `unseen_level`, for the others, who have
  a covariate level that no participant in the model has.
- The print,
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and `pretest_sensitivity$note` say how many were left out and why. The
  note names the covariates they lack and every level the model does not
  have, including the levels of participants who also lack a covariate.
  It is given also when no participant is left in the set beyond those
  of the model, so that the two standardizations are of the same
  participants. On a CR2 fit it follows the note on missing clusters.
- When participants are left out, the print and the report give the
  `"observed"` set as, for example, “97 of the 100 pretested
  participants with a pretest” instead of “every pretested participant
  with a pretest”. They give it in the lines on both sets, when the two
  sets differ, and the print also gives it in its first line at
  `pretest_center = "observed"`. When no participant beyond the model is
  left in the set, the two sets are the same: the report names neither
  set, nor does the print at the default center, and only the note gives
  the number left out. Before, the print and the report did not say that
  participants who lack a covariate were left out, although the
  `"observed"` set they gave was then smaller than the number of
  pretested participants with a pretest.

### HC3 standard errors at leverage 1 (bug fix, [\#173](https://github.com/JUhalt/solomonR/issues/173))

- Under the default `robust = "HC3"`,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  failed when a participant’s leverage (hat value) was 1. This happens
  when the pretest varies within the pretested groups only through one
  participant, or when a covariate varies only through one participant,
  such as a factor level that one participant alone holds. HC3 divides
  each participant’s squared residual by (1 - h)^2, so that
  participant’s term is 0/0, and the HC3 standard error of every
  estimate that depends on the participant is undefined (MacKinnon &
  White, 1985). A Gaussian fit with a pretest stopped with R’s internal
  error “missing value where TRUE/FALSE needed”. Other families, and
  Gaussian fits without a pretest, returned `NaN` for every standard
  error, with only a warning from the sandwich package. With a numeric
  covariate, the standard errors depended on rounding, without a
  warning.
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  gave `Inf`, `NaN`, or rounding-dependent standard errors without a
  warning, and so did the delta method of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).
- These fits now report each estimate that depends on such a participant
  with `NA` for its standard error, statistic, p-value, interval, and
  Wald R-squared. They give one warning of class
  `solomonR_hc3_leverage_warning`, which names the participants by their
  row numbers in the data, states the likely cause, and suggests
  `robust = "none"`. A participant is taken to be at leverage 1 when the
  hat value is above 1 - 10^-8. An estimate in which the participant’s
  weight is at most 10^-8 times the largest weight does not depend on
  the participant; it keeps its HC3 standard error, with the
  participant’s term at its limit, 0. In the issue’s example, the
  treatment effect among unpretested participants keeps its HC3 standard
  error, 2.273. The HC3 covariance then comes from the model’s QR
  decomposition. The fit returns the row numbers as `hc3_leverage`, and
  the entries of `vcov` and of `covariate_scaling$vcov` that depend on
  the participant are `NA`.
- The same rule applies to designs with several treatments and their
  omnibus tests, to the pretest effects at both centers, to
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md),
  to the delta method of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and to the cell means of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md).
  A delta-method result of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  carries the fit’s `hc3_leverage`.
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gives the affected estimates without an interval or test and, when it
  reports such an estimate, says why.
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  leaves them out and names them in its caption, rather than as
  contrasts the model does not estimate.
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  names the cell means without an interval in its caption, and its
  subtitle says when the Pretest x Treatment estimate, or with several
  treatments the Pretest x Condition test, has no interval or result.
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  equivalence bounds in the plots, and
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  stop with an error for such a contrast.
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  is not changed; issue
  [\#134](https://github.com/JUhalt/solomonR/issues/134) covers it.
- With several treatments, a comparison without a p-value, as when its
  HC3 standard error is undefined, counts in the adjustment of the other
  comparisons of its contrast by Holm’s (1979) or the Bonferroni
  procedure, as if its p-value were the largest. The adjustment is then
  across the number of comparisons that the print and the report state.
  The same rule applies to the treatments’ pretest effects, at both
  centers.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gives an estimate that has no interval and no p-value as the estimate
  followed by “(no interval or test is available)”, rather than with an
  interval and a p-value of `NA`. This holds in the sentences that give
  the rows of a result’s `effects` table with their intervals, and for
  the pretest effects at the other center. It holds in analyses without
  a participant at leverage 1 too, such as a
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  bootstrap that gives no interval, or a CR2 fit that gives no standard
  errors at the other center.
- The refusal of HC3 for a group with a single analyzable participant
  now has the class `solomonR_hc3_singleton_error`, on the four-group
  and the several-treatment paths, with the same message, so that a
  script can catch it by its class.
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  had no such refusal and gave standard errors that depended on
  rounding; it now stops with the same error.

### Refits under the fit’s contrasts (bug fix, [\#168](https://github.com/JUhalt/solomonR/issues/168))

- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  refit the model of a
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  fit, and the refit coded a factor covariate by the contrasts option
  (`options("contrasts")`) in force when they ran, not as the fit had
  coded it. They combined the refit with the fit’s coefficients and
  covariance, so when the two codings differed, their results were
  wrong, without an error or a warning. This happened to a fit with a
  factor, logical, or character covariate made under one option and
  analyzed under another: for instance, a fit made after
  `options(contrasts = c("contr.sum", "contr.poly"))`, saved with
  [`saveRDS()`](https://rdrr.io/r/base/readRDS.html), and analyzed in a
  new session, or the reverse. An ordered factor was affected when the
  second element of the option differed. A fit analyzed under the option
  it was made under was not affected, nor was a factor with contrasts of
  its own, set with
  [`contrasts()`](https://rdrr.io/r/stats/contrasts.html), unless one of
  its levels had no participants in the model: R then drops the factor’s
  own contrasts and codes it by the option.

- In
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  for a binary, Poisson, or negative-binomial fit with a pretest or a
  numeric covariate:

  - The estimates standardized over the pretested participants in the
    model (`pretest_center = "analyzed"`, the default) were wrong, both
    in the main results and in `pretest_sensitivity`. In the issue’s
    example, the average treatment effect was a risk difference of
    0.0475 instead of 0.0414. The estimates standardized over every
    pretested participant with a pretest (`pretest_center = "observed"`)
    were right. When no pretested participant was outside the model, the
    two standardizations are of the same participants, and
    `pretest_sensitivity` repeated the main results under both labels,
    so its rows were right or wrong with them.
  - The delta-method standard errors were wrong under either center (in
    the example, 0.0764 instead of 0.0648), with one exception: for a
    CR2 fit with a pretest but no numeric, date, or time covariate,
    under `pretest_center = "observed"`, only those of the pretest
    effects were wrong (and the degrees of freedom of every contrast, as
    below).
  - With the default center, the bootstrap refitted each resample on the
    design of the refitted model, starting from the fit’s coefficients,
    which belong to the fit’s coding. Whether a refit converged then
    depended on that start, so some resamples failed that would have
    been used, or the reverse. Often more than 10% of them failed; the
    function then warned that the logistic fit had failed in that many
    resamples and reported no intervals, and the standard errors were
    wrong or missing. When fewer failed, it reported intervals without a
    warning, but its standard errors and limits were right only when the
    same resamples failed as under the fit’s coding, and even then they
    were the intervals of the right estimate, not of the reported one.
    The bootstrap standard errors and limits with
    `pretest_center = "observed"` were right.
  - With `robust = "CR2"`, the Satterthwaite degrees of freedom were
    wrong too.
  - For a Poisson or negative-binomial fit, the rate ratios of Pretest x
    Treatment, Treatment \| pretested, and Treatment \| unpretested, and
    their standard errors, were right under either center: each depends
    on the treatment coefficients alone. The other contrasts were wrong
    as above.

- In
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  for a CR2 fit with no pretest and no numeric covariate, the degrees of
  freedom of every contrast and the standard errors of the pretest
  effects were wrong; the estimates were right. Without CR2, such a fit
  was not affected.

- In
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  for a CR2 fit with one treatment or several, the Satterthwaite degrees
  of freedom of the cell means, and so their intervals, were wrong. The
  means and their standard errors were right.

- The refits now pass the fit’s contrasts (`fit$model$contrasts`) to
  [`glm()`](https://rdrr.io/r/stats/glm.html) and, for a
  negative-binomial fit, to
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html), so the
  contrasts option in force when they run no longer changes how they
  code a covariate. A fit analyzed under the option it was made under
  gives the same results as before. Tests fit under `contr.sum` and
  analyze under the default option, and the reverse, and check that the
  results equal those of a fit made and analyzed under the default.

- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  also refits the model under the option in force. Its statistic uses
  only the treatment coefficients and their variance, which do not
  depend on how a covariate is coded, so its results were right; it is
  unchanged. The refits inside
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  run under the option of the fit.

### Bootstrap refits on ill-conditioned designs ([\#154](https://github.com/JUhalt/solomonR/issues/154))

- **Refits that rounding error kept from converging are fitted again.**
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  refits each bootstrap resample by iteratively reweighted least
  squares, which stops when the deviance changes by less than 1e-8 of
  itself within 25 iterations, the rule of
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html). With nearly collinear
  covariates, the condition number of the design can reach 1e14.
  Rounding error then moves the deviance by more than the rule allows at
  every iteration. On the nested covariates of
  [\#154](https://github.com/JUhalt/solomonR/issues/154), with a binary
  outcome and `R = 199`, 199, 197, and 195 resamples failed, the
  intervals were not reported, and the warning blamed sparse cells. A
  refit that does not converge is now fitted again with the intercept,
  the pretesting indicator, the pretest, and the covariates replaced by
  the orthonormal columns of their QR decomposition (Golub, 1965). These
  span the same space, and the treatment terms are kept, so in exact
  arithmetic it is the same fit (Green, 1984). On those data no resample
  fails, and the standard errors are within 0.1% of those of an exact
  reparameterization. That agreement is for those data. The new columns
  are computed in floating point, so a refit in them is accurate to
  about the unit roundoff times the condition number of the columns they
  replace, as the model’s own fit is (Higham, 2002), and under near
  separation a resample can be counted as failed, or not, differently
  than in an exact reparameterization. The convergence rule is
  unchanged.
- **A refit whose design is not of full rank is not fitted again.** It
  still counts as failed, as when a resample lacks a level of a factor
  or makes nearly collinear covariates collinear. In the new columns, a
  direction that a resample makes collinear is carried only by rounding
  error, and a refit could converge on it.
- **A refit that did not converge is checked by the collinearity check
  of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  before it is fitted again.** Rounding error can keep a design that is
  not of full rank above the tolerance of
  [`qr()`](https://rdrr.io/r/base/qr.html), 1e-11, as when a covariate
  is computed from others. Take a time of testing that is the time of
  enrollment plus a delay, in seconds since 1970, except for two
  participants whose testing time was corrected. A resample without
  those two has the relation on every row, and its refit does not
  converge. Fitted again in the new columns, all 43 such resamples of
  199 would converge, with risk differences up to 0.088 from those of
  the same refit without the delay, and the intervals would be reported
  where an exact reparameterization of the covariates withholds them. So
  the resample of a refit that did not converge is first checked by the
  collinearity check of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  applied to its rows with the weights of the model’s fit. If a term is
  collinear with the others by that check, the resample counts as
  failed, as a design not of full rank, and is not fitted again. On
  those data, the bootstrap fails in the same resamples as the exact
  reparameterization and withholds the intervals. Before this change,
  those resamples failed too, as refits that did not converge, and the
  intervals were withheld. A refit that converged is not checked.
- **The cost is a band just inside the collinearity check of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).**
  There, rounding error can make nearly collinear covariates collinear
  on some resamples, to within the tolerance of
  [`qr()`](https://rdrr.io/r/base/qr.html) or by the check, and these
  resamples fail too. In one example, with `z2 = z1 + 1.2e-11 * e1` and
  `seed = 2024`, 87 of 199 resamples failed before. The 63 that did not
  converge now converge in the new columns, and the 24 whose design fell
  short of full rank still fail, where an exact reparameterization of
  the covariates has no failures. At `z2 = z1 + 1.1e-11 * e1`, 3 of the
  34 that did not converge are collinear by the check and fail. With
  other seeds, the check also stops a few such refits from
  `z2 = z1 + 1.15e-11 * e1` up to at least `z2 = z1 + 1.4e-11 * e1`,
  about 30% above where
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  stops, though rarely that far. A resample can also fail as a design
  not of full rank, as before, when only one of its participants departs
  from a relation that holds among the covariates of the others: the
  refit moves that participant’s fitted risk toward the outcome, and the
  participant’s weight vanishes. The new columns are formed whenever
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  fitted the model, which it does only when no term is collinear with
  the others.
- **Results are unchanged where every refit converges.** A refit that
  converges is computed as before, so on well-conditioned data the
  estimates, standard errors, intervals, p-values, and failure counts
  are identical. A test checks that such a bootstrap refits each
  resample once, on the model’s design.
- **The bootstrap warning gives the failures by reason.** When more than
  10% of the resamples fail, the warning counts those with a Solomon
  cell of only events or only non-events, a fitted risk within 1e-8 of 0
  or 1, a design not of full rank, and no convergence in 25 iterations.
  It names the causes only of the reasons that occurred: sparse cells
  for the first; for the second, complete or quasicomplete separation
  (Albert & Anderson, 1984) or near separation, extreme covariate
  values, or a refit that diverged, since each refit takes full steps,
  without the step halving of
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html) (Marschner, 2011). A
  refit whose weighted design loses rank because fitted risks within
  1e-8 of 0 or 1 make their weights vanish counts as a fitted risk near
  0 or 1, not as a design short of full rank. For the refits that did
  not converge, the warning gives the largest condition number of their
  weighted design, with which rounding error grows (Higham, 2002). It no
  longer says that the failures are usually due to sparse cells. A
  covariate nearly collinear with a treatment term can still keep refits
  from converging, because the treatment terms, whose coefficients give
  the contrasts, are kept.
- **A fit that stops at the checks for an empty group, a collinear term,
  or a single participant under HC3 no longer gives the model fit’s
  warnings.**
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  with one treatment or several, now holds back the warnings of its
  model fit until those checks have passed. Before, a negative-binomial
  fit with exactly collinear covariates warned that
  [`glm.fit()`](https://rdrr.io/r/stats/glm.html) and theta did not
  converge, and then stopped with the error that a covariate is
  collinear. The warnings about the data given, raised before the fit,
  such as those about missing pretests, still come before the error. A
  fit that goes ahead gives the same warnings, in the same order, and
  the same results. A fit that stops inside
  [`glm()`](https://rdrr.io/r/stats/glm.html) itself still gives its
  warnings before its error, as before. With several treatments, the
  noncollapsibility warning also waits for the checks.
- **`model$converged` describes the fit as given.**
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now says that, with a pretest or a numeric covariate,
  `model$converged` and `model$iter` describe the fit to the covariates
  and the pretest as given, not the standardized fit that gives the
  warnings.

### Only MLR and ML in the SEM functions ([\#133](https://github.com/JUhalt/solomonR/issues/133))

- **A change in behavior.**
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  and
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  now accept only `estimator = "MLR"`, the default, and `"ML"`, in upper
  or lower case, and store the name in upper case, as
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  prints it. Any other value, such as `"MLM"`, `"MLMV"`, `"WLS"`,
  `"GLS"`, `"ULS"`, `"DLS"`, or `"RBM"`, now stops with an error that
  names the two and says that other estimators can be fitted with lavaan
  directly. Before, the functions passed any value to lavaan. MLR and ML
  are the estimators of the posted validation protocols. The protocol
  for
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  on [\#117](https://github.com/JUhalt/solomonR/issues/117) restricts
  `estimator` to them. The amendment of October 9, 2026, on
  [\#55](https://github.com/JUhalt/solomonR/issues/55) studies the
  latent contrasts of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  under both. In the invariance check it plans to validate, the test
  does not depend on `estimator`: the scaled difference (Satorra &
  Bentler, 2001) is always computed from MLR fits, and among the tests
  compared is the unscaled difference from the same fits, which equals
  the difference that
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  gives under ML.
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  accepts the estimators of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  which runs it. The functions fit with full-information maximum
  likelihood (`missing = "fiml"`), with which lavaan refuses MLM and
  MLMV, so neither could be fitted, although
  [`?invariance_solomon`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  named both.
- **The difference test is labeled by the fitted models.**
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  decided from the estimator’s name whether its chi-square difference
  test was scaled. With `estimator = "mlr"`, lavaan computed the scaled
  test (Satorra & Bentler, 2001), and the printout and the report called
  it the unscaled one. The scaled test is now computed, and `scaled` is
  `TRUE`, when every model has a test with a scaling factor, the rule of
  [\#130](https://github.com/JUhalt/solomonR/issues/130); otherwise the
  unscaled test is computed. The printout and the report take the label
  from the fitted models too, not from the stored `scaled`, so a result
  saved before this change with `"mlr"`, which stored `scaled = FALSE`,
  is now labeled scaled. The printout uses the stored `scaled` only when
  it cannot read the fitted models: when lavaan is not installed, or
  when the result no longer holds the three of them.
- **Reports.**
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  describes MLR and ML fits only. With three indicators under GLS, WLS,
  ULS, or DLS, the method statement of an invariance report had lost its
  sentence on the software and the estimator. Under all four, the
  reports of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  and
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  said that the CFI and RMSEA came from the unscaled maximum likelihood
  chi-square. With these estimators refused, neither can happen. A fit
  saved by an earlier version with another estimator is refused, with a
  message to fit it again. The report of
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  now names the lavaan version and the estimator, and cites Yuan and
  Bentler (2000) under MLR, as the latent reports do; before, it gave an
  ML fit the same words as an MLR fit.
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  stores the name in `estimator`; for a fit saved before, the report
  reads the estimator from lavaan’s options. The report needs the lavaan
  model in `fit`, from which it reads the version and the degrees of
  freedom and checks the estimator, so a result without it now stops
  with a message; the print and
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) do not need
  it. With `equal_var = TRUE`, its method statement said that the
  four-group model is saturated, which it is not, since the constraint
  gives it 3 degrees of freedom; it now says that the posttest variances
  were constrained to be equal, and
  [`?fit_solomon_sem`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  says when the model is saturated.
- **Results are unchanged** under `"MLR"` and `"ML"`. With three and
  with four indicators, every number, table, print, and report sentence
  of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  and
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md),
  and every number, print, and result sentence of
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  equals that of the development version before this change under lavaan
  0.7-3, as a test against stored results shows.
- No validation script or article calls these functions with another
  estimator.

### Covariates given as a vector or a matrix (bug fix, [\#146](https://github.com/JUhalt/solomonR/issues/146))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  with one treatment or several, left some forms of `covariates` out of
  the model without an error or a warning, so its results were those of
  a fit without them. The help named two forms, a data frame and, with
  `data`, the names of its columns. Before this change:

  - Without `data`, a vector, a matrix, or an array was left out.
  - With `data`, a vector given by its bare name (`covariates = w`) was
    used, whether or not it was a column of `data`, but a date-time of
    class `POSIXlt` and an array given by their bare names were left
    out.
  - With `data`, a matrix, such as `cbind(age, w)`, and a vector given
    as an expression, such as `age / 10` or `d$age`, were left out.
  - A vector or a one-dimensional array with names, such as participant
    ids or the clusters that name the values of
    `tapply(age, cluster, mean)[as.character(cluster)]`, stopped instead
    with an unclear error, such as “object ‘id1’ not found”, because its
    names entered the model formula. With `data`, a vector with names
    given by its bare name was used.
  - A value of the wrong length stopped, as it still does.

- In
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
  every form is now used or stops with an error:

  - A numeric, logical, or factor vector is one covariate, with names or
    without. It is named by the variable when given by its bare name
    (`covariates = age`), as with `data` before, and `covariate`
    otherwise. A one-dimensional array without a class, such as
    `tapply(age, cluster, mean)[as.character(cluster)]` gives, is taken
    as a vector. One with a class, such as a table, stops with the
    advice to give `c(covariates)`.
  - A numeric or logical matrix is one covariate per column, named by
    its column names, with `covariate1`, `covariate2`, … by position for
    columns without one. With `data`, a matrix column given by its bare
    name, such as `d$age_z <- scale(d$age)` makes, is named as
    [`glm()`](https://rdrr.io/r/stats/glm.html) names it when it is
    given by its name: `age_z` when it has one column, and otherwise the
    name of the column followed by each column’s name, or by its
    position when it has no column names (`two1`, `two2`). The two calls
    give the same coefficients. The model data hold the matrix when it
    is given by its name, and its columns when it is given by its bare
    name, so with several columns the printed formulas differ.
    [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
    still shows a matrix column of several columns, given by its name,
    as one table that pools its columns, as before (see its help). By
    its bare name, a numeric or logical one is shown by one table per
    column, and a character one stops (see below). A character matrix
    column of one column is one categorical covariate, named by the
    column, by its bare name as by its name.
    [`cbind()`](https://rdrr.io/r/base/cbind.html) turns a factor into
    its integer codes, and with a character vector makes every column
    character, which stops, so such covariates go in a data frame, such
    as `data.frame(age, region)`.
  - A data frame or a matrix with two columns of the same name stops,
    and so does a data frame with a column without a name.
  - Any other form stops with an error that says what to give instead.
    Examples are a character vector without `data` (names of columns
    need `data`, and a categorical covariate goes in as a factor), a
    list that is not a data frame, an array of more than two dimensions,
    and a vector of another type, such as a date (it goes in as a column
    of a data frame).
  - When `covariates` alone has the wrong length, the error now says
    that it takes one value or one row per participant.

- With `data`, names in `covariates` that are not columns of `data` stop
  with an error that lists them. Before, such names stopped with “Inputs
  must have the same length”, which did not say why. A character vector
  with one value per participant, given as an expression, such as
  `ifelse(age > 40, "old", "young")`, was left out instead; it now stops
  with that error, which says that a categorical covariate goes in as a
  factor. A name given twice stops too; before,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  stopped because the two copies were collinear, and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  gave no gap.

- **Forms that gave a fit before and now stop.** With `data`, a vector
  from outside `data` given by its bare name is now used only when it is
  numeric, logical, or a factor, as without `data`. Before, it entered
  the model as it was, whatever its type, but for a `POSIXlt` date-time,
  which was left out. A character vector, which was a categorical
  covariate, is now read as names of columns, so it stops with the error
  above. A date (`Date`), a date-time (`POSIXct`), or a time difference
  (`difftime`) stops too. Give any of them as a column of a data frame,
  or of `data`: a vector column of `data` given by its bare name is used
  whatever its atomic type, as before. A one-dimensional array without a
  class, a numeric or logical matrix, and a `POSIXlt` date-time, which
  were left out, are now used too.

- **Data frames whose columns lack names of their own now stop.**
  Before:

  - with two columns of the same name,
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    used only the first, and
    [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
    showed the first twice and left the second out of its fit;
  - a data frame without names was left out of both;
  - a column named `""` stopped
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    with “attempt to use zero-length variable name”, and
    [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
    gave it an empty table and gave no gap;
  - a column named `NA` was used by
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
    but
    [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
    gave it an empty table.

- **A covariate named as a column of the model now stops
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)**
  when `y_pre` is numeric, with the error that
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gives (“Rename these covariates, whose names the model uses: y.”). The
  names are `y`, `pretested`, `pre_obs`, `log_exposure`, and `treat` or,
  with several treatments, `condition` and `treat_` followed by each
  treatment’s name. Before, a data frame with such a column stopped the
  fit behind the gap and the delta line, and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  left both out without a word. A vector now takes its bare name, so
  `covariates = y` stops too; before, it was named `covariates`. Without
  `y_pre` there is no such fit, and a covariate of any name is shown by
  its loss.

- **A logical or character matrix column of several columns now stops**
  when given by its name or in a data frame, such as
  `covariates = "lm2"` with `d$lm2 <- cbind(d$age > 40, d$z > 0)`, with
  an error that says to give its columns as columns of a data frame or,
  for a logical one, the column by its bare name, which takes one
  covariate per column. Before,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  stopped in [`glm()`](https://rdrr.io/r/stats/glm.html) with an unclear
  error (“replacement has 240 rows, data has 120”, for 120 participants
  and two columns), and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  with numeric `y_pre` left out the gap and the delta line without a
  word; it now stops with the fit’s error. Without `y_pre`, such a
  column is shown as one table, as before. Given by its bare name, a
  character one now stops too, in both functions and with or without
  `y_pre`. Before,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  left it out, and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  did not stop: it showed one table per column, named by the matrix’s
  column names (`V1`, `V2`, … by position for columns without one), and
  with numeric `y_pre` took the gap and the delta line from a fit that
  included those columns, unlike
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

- [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  converted other forms with
  [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html): a
  vector was named `covariates`, the columns of a matrix without names
  `V1`, `V2`, …, and a list or a character vector was accepted. They are
  now named, or refused, as in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

- **Results are unchanged** for every other form that the help named,
  and for a numeric, logical, or factor vector given by its bare name
  with `data`. In a comparison of 88 results made for this change, the
  values, names, classes, attributes, and printed output are identical
  to those of the development version before it: fits with one and with
  several treatments, with covariates given as data frames, tibbles,
  data frames with row names, names of columns, bare column names, and
  vectors outside `data` by their bare names, with model-based, HC3, and
  CR2 covariances, binary and count outcomes, both pretest centers, and
  missing posttests; their prints, summaries,
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html), and
  reports;
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  and
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  of them; and
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  and
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md).
  A test stores 18 such results from that version, 14 fits and 4
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  results. It compares the formulas, coefficient names, and classes
  exactly; the model data and the tables exactly but for their doubles,
  which it compares to 1e-12 of their value, as their last bits depend
  on the platform; and the effects, coefficients, gaps, and deltas to
  1e-8.

- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  work from the data stored in the fit, and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html), and
  `glance()` from its results, so a vector or a matrix gives them the
  same results as the equivalent data frame. Tests check this for each.

### Covariates far from zero (bug fix, [\#137](https://github.com/JUhalt/solomonR/issues/137))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  stopped with “system is computationally singular” when a covariate lay
  far from zero relative to its spread, as a calendar year, an
  identification number, or a score with a large offset can, or was on a
  scale far from 1, as an income in dollars can: in the issue’s example,
  a covariate with a mean of 10,000 and a standard deviation of 1. The
  influence functions of the pretest effects, added in
  [\#104](https://github.com/JUhalt/solomonR/issues/104), inverted the
  cross-products of the design, which square its condition number; they
  now come from the model’s QR decomposition. Short of that error, the
  HC3 and CR2 standard errors and Satterthwaite degrees of freedom, the
  delta method and the bootstrap of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and the intervals of the cell means of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  lost accuracy, without a warning. At a mean of 1,000 standard
  deviations the delta-method standard errors of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  for counts were off by up to 4e-3 of their value, and from 10,000
  every bootstrap resample failed.
- A pretest on a scale far from 1 did the same. With a pretest standard
  deviation of 10^-8 or 10^8, HC3 and CR2 fits stopped with the same
  error. Short of that, the CR2 standard errors were off, in three
  checks, by 3.5e-6 to 5.8e-6 of their value at a standard deviation of
  10^6 and by 1.2e-3 to 5.5e-3 at 10^7; in one check, the delta-method
  standard errors of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  whose numerical derivatives took steps unsuited to the pretest’s
  coefficient, were off by 3e-7 to 4e-7 of their value at 10^4 and by
  2e-3 to 3e-3 at 10^6.
- The inference is now computed with each numeric covariate
  standardized, centered at its mean and divided by its standard
  deviation over the participants in the model, and with the pretest,
  centered already, divided by the power of two nearest its standard
  deviation. That is a reparameterization of the same model, so adding a
  constant to a covariate or to the pretest, or changing the scale of
  either, changes no contrast, standard error, degrees of freedom, or
  p-value beyond rounding, for constants up to at least 10^6 standard
  deviations: under model-based, HC3, and CR2 covariance, with one or
  several treatments, at either pretest center, and in
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  and
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md).
  The model, the coefficients (the intercept included), and their
  covariance are still those of the covariates and the pretest as given;
  the standardized ones are in a new element, `covariate_scaling`,
  outside the stable interface. A numeric covariate is standardized
  whatever its class, such as a labeled column read from SPSS or one
  wrapped in [`I()`](https://rdrr.io/r/base/AsIs.html), and dates and
  times as the numbers they enter the model as. The warnings, `theta`,
  and `dispersion` come from the standardized fit: far from zero, the
  negative-binomial fit to the covariates as given could warn that theta
  did not converge where the same model standardized converged.
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  has a new section, “Covariates”.
- Exactly collinear covariates far from zero, such as `z + 1e6` and
  `2 * z + 3`, whose rounding error makes
  [`glm()`](https://rdrr.io/r/stats/glm.html) take them for distinct
  covariates, were fitted under model-based covariance, with meaningless
  coefficients for the two, and stopped under HC3 and CR2 with “system
  is computationally singular”. The standardized model is now checked
  for collinear terms too: each term, regressed on the terms before it,
  is taken to be collinear when its residual is within 4 times the
  rounding error that the regression carries into it, or within the
  1e-11 of [`glm()`](https://rdrr.io/r/stats/glm.html). That error is
  the term’s own plus each other term’s times the magnitude of its
  coefficient, with each value’s error taken to be `.Machine$double.eps`
  times its magnitude as given; the residual is computed from the stored
  values in twice the working precision, rather than taken from the QR
  decomposition, whose rounding the same coefficients would multiply. So
  it covers a term whose spread is small next to that of the far terms
  it is a combination of, such as a delay that is the difference of two
  dates, and a term that is the small difference of two nearly equal
  ones. An exact relation among the covariates, the pretest, the
  treatment and pretest indicators, their interaction, and factor
  indicators therefore stops with the message that names a collinear
  term, as it does near zero, however far from zero its terms lie and
  however their spreads differ, as long as its values carry no more
  rounding error than values stored from exact data or computed in a few
  operations. A term that is not exactly collinear stops only when its
  residual is within that bound or below the tolerance of
  [`glm()`](https://rdrr.io/r/stats/glm.html). Near zero the bound grows
  with the term’s coefficients. For a covariate that nearly repeats
  another, such as a covariate and its copy in single precision, it is
  about 5e-15 of the covariate’s norm, far below that tolerance, so the
  check is that of [`glm()`](https://rdrr.io/r/stats/glm.html) and such
  covariates are fitted as before, whatever other covariates lie far
  from zero. It exceeds that tolerance once the magnitudes of the
  coefficients sum to more than about 4,000, as in nested
  near-collinearity: with `z2 = z1 + 1e-6 * e1` and
  `z3 = e1 + delta * e2`, the fit goes ahead at `delta = 1e-8` and stops
  at `delta = 3e-9` and below, where
  [`glm()`](https://rdrr.io/r/stats/glm.html) still fits the model,
  because such a residual cannot be told from that of an exact relation
  between rounded values. A fit of the model as given that fails itself
  stops before the check, as before:
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) did, with
  “NA/NaN/Inf in ‘x’”, for an exact relation with a covariate 3 \* 10^10
  standard deviations from zero.
- `fit_solomon_sem(ancova = TRUE)` lost accuracy when the pretest lay
  far from zero: at 10^4 standard deviations its p-values were off by 7%
  to 100% of their value in six checks, and in another it stopped, as it
  did from 10^6 in every check, where
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  then left out its SEM ANCOVA row; the latent ANCOVA of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  lost accuracy too. Both now center the pretest, or its items, at the
  mean among the pretested participants, which changes only intercepts
  and means: the intercepts of the lavaan model of the observed ANCOVA
  are now the posttest means adjusted to that pretest.
  [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md)
  centers the pretest in its test of homogeneous slopes, which was `NA`,
  or wrong, from a pretest mean of 10^7 standard deviations.
- [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  stopped in the same way when the pretest lay far from zero, or was on
  a scale far from 1, with a standard deviation of about 1e-8 or 1e7 in
  one check. With posttests missing in a pretested group, the results of
  a seed also changed by Monte Carlo error when a constant was added to
  the pretest, even one standard deviation, and from a pretest mean of
  about 10^7 standard deviations the imputation models took the pretest
  to be constant and stopped. Its analysis of the completed data sets
  now centers the pretest and divides it by the power of two nearest its
  standard deviation, as
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  does, and its imputation models center it at its mean among each
  pretested group’s observed posttests, so the results of
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  and
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  no longer depend on where the pretest lies or on its scale. The
  imputations have the same distribution as before, but those of a given
  seed differ, so results with a seed change by Monte Carlo error.
- What changes on ordinary data. Dividing the pretest by a power of two
  is exact, so fits with a pretest and no numeric covariate agree with
  the development version before this change within about 2e-11 of their
  value, except the delta-method standard errors of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  which move by about 1e-9. With covariates of modest magnitude and
  location, results agree with it to about 1e-8 of their value, as a
  test against results stored from it shows, for every family and
  covariance, with missing posttests and clusters; the delta-method
  standard errors of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  move by about that much, because the delta method now takes the exact
  derivatives of the contrasts rather than numerical ones, whose error
  that was, and negative-binomial results by the convergence tolerance
  of theta, about 1e-9. With a covariate on a large scale, such as an
  income in dollars, or far from zero, such as a calendar year or a
  date, the previous CR2 and delta-method results were off by up to
  about 5e-5 of their value, and the delta-method standard errors by
  about 3e-3 for a covariate with a standard deviation of 10^6; the
  corrected values can change the last printed digit of an interval or a
  p-value. Fits whose covariates are on scales far from 1, which stopped
  under HC3 and CR2, now succeed. The contrasts of the SEM ANCOVA move
  by the convergence tolerance of lavaan’s optimization, about 1e-7 of
  their value, and their p-values by up to about 5e-6 of theirs.
- Other changes. With a pretest or a numeric covariate,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  fits the model twice, as given and standardized. Under CR2 with a
  pretest or a numeric covariate, `vcov` is now a plain matrix rather
  than the clubSandwich object, whose small-sample adjustments belong to
  the standardized model: it is still what
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  documents, the covariance matrix of the coefficients, but code that
  passes it to clubSandwich with `model` now stops. As said above, the
  imputations of
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  for a given seed differ from those of earlier versions, with the same
  distribution. A difference between a contrast’s estimates at the two
  pretest centers that is zero but for rounding error, such as that of a
  rate ratio, which does not depend on the center, is printed without
  the sign of that error.
- A numeric covariate whose name another column of the model shares,
  such as a covariate `wave2` beside a factor `wave`, whose second
  level’s indicator is also named `wave2`, or `flagTRUE` beside a
  logical `flag`. The standardized covariates were found by name, so the
  indicator was rescaled in place of the covariate, and the estimates
  and standard errors of the intercept and the covariates, the cells of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  and the marginal contrasts at the observed center were wrong, without
  a warning. The covariates are now found by their position in the
  model. Earlier versions also gave the second of the two columns the
  standard error of the first and left it out of the cells of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  and CR2 fits stopped with “duplicate ‘row.names’ are not allowed”;
  such fits now give the results of the same model with the covariate
  renamed.
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  also took a covariate named `pre_obs`, in a fit without a pretest, for
  the pretest; it is now a covariate like any other.
- Nearly collinear covariates, about 10^-7 of their standard deviation
  apart or closer.
  [`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
  and
  [`clubSandwich::vcovCR()`](http://jepusto.github.io/clubSandwich/reference/vcovCR.md)
  form the HC3 and CR2 covariances from the inverse of `X'WX`, whose
  condition number is the square of the design’s, so their standard
  errors lost accuracy, by 2% and 3% for a covariate near zero and its
  copy in single precision in one check, and from about 10^-8 apart near
  zero HC3 and CR2 fits stopped with “system is computationally
  singular”. With a numeric covariate they are now computed from the QR
  decomposition of the standardized model: HC3 from the participants’
  influences, and CR2 by clubSandwich in an orthonormal basis of the
  same columns, which gives the same covariance, Satterthwaite degrees
  of freedom, and Wald tests. With covariates 10^-8 standard deviations
  apart near zero, the standard errors and degrees of freedom of the
  contrasts and the coefficients and the statistics of the omnibus tests
  of several treatments agreed with those of an exact reparameterization
  to about 2e-8 of their value under every covariance, in a battery of
  708 cases, and their p-values to about 1e-6; at 10^-9, to about 2e-7
  and 3e-6; and the standard errors of the contrasts to about 1e-6 at
  10^-10 under HC3 and CR2. The studentized statistic of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  uses the HC3 variance computed the same way. Fits without a numeric
  covariate keep the computations of sandwich and clubSandwich, and
  their results.
- With such covariates the delta method of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  was wrong too. For a covariate near zero and its copy in single
  precision, its standard errors under model-based covariance were up to
  45 times too large: its numerical derivatives took steps of 1e-6 times
  each coefficient, too large for the large coefficients of nearly
  collinear covariates, and the variance of its linear approximation,
  formed from the covariance, canceled the large entries of the
  covariance. Its bootstrap, which solved the normal equations, failed
  in every resample. The delta method now takes the exact derivatives of
  the contrasts and computes their variance through the QR
  decomposition, or in the orthonormal basis under CR2, and the
  bootstrap refits by QR. For that copy, the delta method’s results
  agree with those of the exact reparameterization to about 2e-8 of
  their value under every covariance, and the bootstrap’s standard
  errors to 1e-9.
- Not changed here: [`glm()`](https://rdrr.io/r/stats/glm.html) takes
  nearly collinear covariates as given to be collinear, which stops the
  fit, when they lie so far from zero that their difference falls below
  about 1e-11 of their distance from zero, as for covariates 10^-6
  standard deviations apart at 10^6 standard deviations from zero; and
  the ties of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  with models fitted by iteration, and the first stage of its clustered
  test, which is fitted to the covariates as given, remain on
  [\#134](https://github.com/JUhalt/solomonR/issues/134).

### broom and dplyr are no longer imported ([\#84](https://github.com/JUhalt/solomonR/issues/84), fourth part)

- solomonR no longer imports broom and dplyr, which brought in 8 of the
  36 packages that it needed, directly or through other packages
  (backports, broom, dplyr, purrr, stringi, stringr, tidyr, and
  tidyselect). None of the 28 that remain needs either one. The
  coefficient tables of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and the legacy `ancova` and `t_unpretested` tables of
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  are now made with base R and tibble. tibble is now required at version
  3.2.0 or later, the version that dplyr required.
- dplyr is now suggested, for the deprecated
  [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  alone. Where dplyr is installed,
  [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  makes its cell summaries with dplyr, as before, and so loads it, and
  dplyr’s methods keep the groups of the returned table up to date when
  the table is changed. Where dplyr is not installed, base R and tibble
  make the same table.
- **Results are unchanged.** For 1,383 results of the exported functions
  and of the examples of every help page, with their prints, summaries,
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  `glance()`, reports, and plot data, the values, names, column order,
  classes, attributes, row names, and printed output are identical to
  those of the development version before this change, except as the
  next item says, and so is what the smoke run of the binary-outcome
  validation script writes. The tests pass where neither package is
  installed.
- **What depended on the package loading broom and dplyr.**
  - [`tidy()`](https://generics.r-lib.org/reference/tidy.html) and
    `glance()` of a model that a result holds, such as `fit$model` of
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    or `fit$tests$E$model` of
    [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
    need broom loaded, as they do for any model fitted outside the
    package; before, the first fit of a session had loaded broom. broom
    also has a
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) method
    for `NULL`, so `tidy(fit$model)` of a classic fit, whose `model` is
    `NULL` (its models are `fit$tests$E$model` and `fit$tests$H$model`),
    returned an empty table, and it now fails unless broom is loaded.
  - Unless broom is loaded,
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) or
    `glance()` of a result that has no such method fails with the error
    of generics, “no applicable method for ‘glance’ applied to an object
    of class …”, instead of broom’s, “No `glance()` method for objects
    of class …”. This is `glance()` of every result except those of
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
    and [`tidy()`](https://generics.r-lib.org/reference/tidy.html) of
    the results that have no table of effects, such as equivalence and
    permutation tests, checks, and reports.
  - Where dplyr is not installed, the table that
    [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
    returns prints without its `# Groups: pretested [2]` line, and base
    R and tibble do not maintain its groups:
    [`as.data.frame()`](https://rdrr.io/r/base/as.data.frame.html) keeps
    its `groups` attribute, and taking rows of it or changing its
    `pretested` column leaves the groups as they were, so a table
    changed in that way gives wrong groups if it is later used with
    dplyr. Scores that are not numbers, which
    [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
    does not accept by its documentation, give R’s own warnings and
    errors, cell by cell, instead of the single warning or error of
    dplyr that wrapped them, and the message that dplyr gives under
    `options(dplyr.summarise.inform = TRUE)` is not given.
- **The first fit of a session is faster**, because it loads 6 packages
  instead of 14. In new R sessions, the first call of
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  on `solomon_example` took a median of 0.53 s before this change and
  0.23 s after (8 sessions each, alternating, with R 4.6.1 on Windows
  and the packages’ files in the disk cache); later calls take 0.05 s or
  less either way.
- The binary-outcome validation script binds its rows without dplyr, and
  stops on tables that it could not bind as
  [`dplyr::bind_rows()`](https://dplyr.tidyverse.org/reference/bind_rows.html)
  did; a test builds its stored table without broom. Every validation
  script passes in smoke mode without either package.
- The tests need testthat 3.1.7 or later, for `with_mocked_bindings()`,
  and `DESCRIPTION` now says so; the minimum it declared, 3.0.0, was
  already too low for `expect_no_warning()`, which came in 3.1.5.

### The a priori procedure in the planning article ([\#147](https://github.com/JUhalt/solomonR/issues/147))

- “Planning a Solomon Study” gains a short section, “Planning for
  precision”, on the a priori procedure (APP) of Trafimow (2017): a
  sample size chosen for how close an estimate will be to its parameter,
  and with what probability, rather than for power. The package does not
  implement it; the proposal is
  [\#147](https://github.com/JUhalt/solomonR/issues/147), on the
  Post-1.0 milestone with
  [\#118](https://github.com/JUhalt/solomonR/issues/118). The article’s
  four sources are added to the references.

### The pretest center when posttests are missing ([\#135](https://github.com/JUhalt/solomonR/issues/135))

With a pretest covariate, the pretest effects compare the pretested
groups, at a mean pretest, with the unpretested groups. When posttests
are missing, that mean can be taken over the pretested participants
analyzed or over every observed pretest, and the pretest effects differ
by the pretest slope times the difference between the two means. The
data cannot tell which is right, and no published source decides; the
choice and its reasons are set out in the decision record posted on
[\#135](https://github.com/JUhalt/solomonR/issues/135).

- **The default is unchanged.** The pretest effects are still evaluated
  at the mean pretest of the pretested participants in the model,
  `pretest_center = "analyzed"`. It assumes that, within each treatment
  condition, the pretested and the unpretested groups lost the same
  kinds of participants. The record keeps it because, when taking the
  pretest changes neither the posttest nor who stays, random assignment
  makes every group lose alike and its test of a zero pretest effect
  keeps its level, while the other center’s rejected in 54% of data sets
  in the record’s check (500 data sets of 200 per group, a third of the
  posttests lost by baseline in all four groups); it fails only when
  taking the pretest changed who stayed. Every number that a fit, a
  report, or a print gave before is unchanged with the default, as a
  test against results stored from the development version before this
  change shows; the new lines and the behavior changes below are the
  exceptions.
- **`pretest_center = "observed"`** in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  (one or several treatments),
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md),
  and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  evaluates them at the mean of every observed pretest among the
  pretested participants, with or without a posttest; the rows of the
  participants without a posttest must be in the data. It assumes that
  the pretested groups’ losses depend at most on the observed pretest,
  and that the unpretested groups’ losses are unrelated to baseline as
  well as to the posttest. Its standard errors take the variance of that
  mean over every participant who contributes to it, in the model or
  not, by stacking its estimating equation with the model’s (Stefanski &
  Boos, 2002), under model-based, HC3, and CR2 covariance; a CR2 fit
  needs the cluster of every such participant. The treatment contrasts,
  Pretest x Treatment, and the fitted values do not depend on the
  center. On the risk and rate scales of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  the center also moves Treatment \| pretested, the average treatment
  effect, and Pretest x Treatment.
- **Both centers are returned and printed.** Fits with a pretest
  covariate return `pretest_center`, `pretest_mean_analyzed`,
  `pretest_mean_observed`, `pretest_n`, and `pretest_sensitivity`, the
  pretest effects at both centers with their difference, the attrition
  of each group, and, on the identity link, the delta line: for each
  unpretested group, the offset between its dropouts’ and its
  completers’ mean posttest that the default assumes (National Research
  Council, 2010, pp. 88–89; Mavridis et al., 2015, sec. 2). Whenever the
  two centers differ, the printed fit gives them in a block, as the
  record’s section 4 shows it for `mai2020`, and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  names the center used, its assumption, and the other center, and says
  when whether a pretest effect differs from zero depends on the center,
  or, when only its sign differs, its direction. The caption of
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  names both centers.
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  prints the contrasts that move under both standardizations, and
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md)
  both inferred pretests. These tables are outside the output contract
  of
  [`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
  for now.
- **New lines whenever a posttest is missing.** The print methods and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  of the fits,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  and
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md)
  give the share of posttests missing among the pretested and the
  unpretested participants, with the range over the groups, whether or
  not the centers differ.
- **[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)**
  gains `covariates` and the record’s attrition checks: the share
  missing by group, between the pretest conditions and between the
  conditions (What Works Clearinghouse, 2022, p. 40), with a statement
  when Fisher’s exact test of loss by pretest condition gives p \< .05;
  the pretest scores of those lost (Campbell, 1957, pp. 301–302); each
  pretested condition’s selection shift, with its standard error and a
  Wald test of equal shifts, and the raw comparison of posttest means,
  given when that test gave p \< .05 and, since
  [\#143](https://github.com/JUhalt/solomonR/issues/143), whenever a
  posttest is missing; the gap between the centers (What Works
  Clearinghouse, 2022, Equation H.2, p. 207) and the delta line; loss by
  each covariate within each pretest condition (Lee, 2005, Remark 4,
  p. 16; Groenwold et al., 2014), by Fisher’s exact test for two levels
  and a simulated p-value for more; the pretested participants with a
  posttest and no pretest
  ([\#142](https://github.com/JUhalt/solomonR/issues/142)); and what
  cannot be checked (Campbell, 1957, p. 305).
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  leaves these checks out. Its guidance now says that complete-case
  analysis is unbiased under its condition for the treatment contrasts
  only.
- **[`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)**
  gains `pretest_center`. Its population, missing-at-random, and
  multiple-imputation statements are restricted to the treatment
  contrasts, and a new item states the population, the assumption, and
  the center of the pretest effects. A plan that assumes missingness at
  random for the pretest effects chooses `"observed"`.
- **Behavior changes.** A four-group fit with an empty group, or a term
  collinear with the others, now stops with an error that names the
  groups, as fits with several treatments did; before, it returned `NA`
  estimates or failed in the linear algebra. With HC3, a four-group fit
  with a group of one participant now stops with an error that names it,
  as fits with several treatments did; before, it returned `NaN`
  standard errors, or, with a pretest covariate, failed with an unclear
  error.
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  takes a participant’s pretest from any of the participant’s rows, so a
  pretest given on one row only no longer excludes the participant with
  a warning; different pretests for one participant still stop the fit.
- **Help pages.**
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  has a new section, “The pretest effect when posttests are missing”.
  [`?fit_solomon_ml`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  says that its fit, which needs every posttest, has one center, and
  that removing the participants without a posttest gives the default’s.
  [`?fit_solomon_mi`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  and
  [`?tipping_point_solomon`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  say that their imputations embody the observed center in the pretested
  groups.
  [`?equivalence_solomon`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  says that equivalence of a pretest effect holds only under its
  center’s assumption.
  [`?fit_solomon_mmrm`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  says that later-occasion pretest effects are biased at either center
  when dropout depends on baseline beyond the earlier posttests. The
  article “Missing and Repeated Posttests” shows both centers on data of
  each one’s case.
- **Citations corrected.** The premise that random assignment makes the
  unpretested groups’ expected pretest equal to the pretested groups’ is
  now credited to Solomon (1949, p. 141), and the pooled mean as its
  best estimate to Solomon and Lessac (1968, p. 147), in
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`?marginal_solomon`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  “Getting Started”, “Solomon Methods”, the teaching article, and the
  news of [\#104](https://github.com/JUhalt/solomonR/issues/104); they
  had been credited to Solomon and Lessac (1968, pp. 146–147).
- **Not solved here.** Pretested participants without a pretest are left
  out or kept at either center as `missing_pretest` says
  ([\#142](https://github.com/JUhalt/solomonR/issues/142)), and when the
  treatment conditions lose different kinds of participants neither
  center gives both conditional pretest effects, and the adjusted
  Pretest x Treatment is biased at every center.
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  describes both cases; the unadjusted Pretest x Treatment beside the
  adjusted one came with
  [\#143](https://github.com/JUhalt/solomonR/issues/143).
- `tools/pretest-center-check.R` reruns the record’s checks with both
  centers, from one build of the package.

### Validation scripts outside a git clone (bug fix, [\#152](https://github.com/JUhalt/solomonR/issues/152))

- Ten validation scripts stopped at the end of a run, before writing
  their run-information file, when they ran outside any git repository,
  as in a copy downloaded with GitHub’s “Download ZIP” and unpacked
  outside one: the scripts of the binary, historical-test,
  cluster-marginal, cluster, count, negative-binomial, invariance,
  multiple-imputation, repeated-measures, and several-treatment studies.
  The file is `run-information.csv`, or `nb-run-information.csv` for the
  negative-binomial study. The scripts took the commit from
  `git rev-parse HEAD`. Outside a repository, git fails, and R’s
  [`system()`](https://rdrr.io/r/base/system.html) returns an empty
  character vector, `character(0)`, with a warning that the scripts’
  [`tryCatch()`](https://rdrr.io/r/base/conditions.html) did not catch,
  so there was no commit to record, not even `NA`. In such a copy,
  `tools/check-validation-scripts.R` failed these ten and the two
  scripts that depend on them, 12 of the 16. In a copy unpacked inside
  another git repository, git finds that repository, and the ten
  recorded its commit.
- Every validation script that records a commit now takes it by one
  rule: the environment variable `SOLOMONR_COMMIT` when it is set and
  not empty; otherwise the commit checked out, when git is on the PATH,
  the copy is the top level of a git repository, git agrees to read that
  repository, and its `DESCRIPTION` names solomonR; otherwise `NA`. A
  run from a clone that git refuses to read, as by default it refuses
  one owned by another user unless git’s `safe.directory` setting lists
  it, records `NA`; the scripts leave that setting as it is. The copy is
  the package that the script loads, found as
  [`pkgload::load_all()`](https://pkgload.r-lib.org/reference/load_all.html)
  finds it, and git looks for the repository from the copy alone,
  whatever `GIT_DIR` and `GIT_WORK_TREE` say. The scripts of the ML,
  power, and plan re-simulation studies, which read only
  `SOLOMONR_COMMIT`, now also record the commit of a clone. The rule
  does not detect uncommitted changes: a run from a clone with changes
  records the commit checked out, which does not contain them. Such a
  run should set `SOLOMONR_COMMIT` to the commit and a description of
  the changes, as the stored runs of the ML and power studies did.
  Without it, these three scripts recorded `NA` for such a run, and now
  record the commit checked out. The Validation Evidence page states the
  rule, says where the commit of a downloaded copy is stored and how to
  record it, and says under “Adding a study” how a new study’s script
  takes up the rule. The stored results do not change.
- The several-treatment script, rerun where the old script stopped
  outside any git repository, resumes from the checkpoints that it left,
  whose commit is empty, and records `NA` as the commit of their
  replications.
- A new test checks that the scripts share one definition of the rule
  and pass it the folder of the package that they load. It checks the
  rule with `SOLOMONR_COMMIT` set; in a clone, also from a folder below
  its root and with uncommitted changes; outside any repository; inside
  an unrelated repository; in a repository without commits; in a clone
  that git refuses to read; and with `GIT_DIR` or `GIT_WORK_TREE`
  pointing at another repository. It also checks that the messages that
  git prints are discarded, that a ZIP or tar file made by `git archive`
  stores its commit where the page says, and that every study whose
  script has the definition, including one added later, has an article,
  named after its folder, that links the rule.
- The validation-scripts workflow now also runs the plan re-simulation
  script in smoke mode from a copy made with `git archive`, outside any
  git repository, and fails unless the run records `NA` as its commit. A
  run of a script, not only the rule itself, is now tested on every pull
  request to master and every push to it
  ([\#162](https://github.com/JUhalt/solomonR/issues/162)).
- The same workflow now runs `tests/testthat/test-validation-commit.R`
  from the package source. All its tests read `vignettes/articles/`:
  they load `validation_commit()` from a script, and some also check the
  Validation Evidence page. R CMD check and the coverage workflow do not
  have that folder, so until now the whole file was skipped on every CI
  run and ran only locally
  ([\#162](https://github.com/JUhalt/solomonR/issues/162)).
- GitHub makes the “Download ZIP” file, and its other source archives of
  a branch, tag, or commit, with `git archive` (GitHub, n.d.). GitHub’s
  page does not say whether these files keep the commit. On November 7,
  2026, they did: `unzip -z` printed the commit from GitHub’s ZIP file
  of master and from its ZIP file of the tag v0.4.0, and
  `git get-tar-commit-id` printed it from its `.tar.gz` file of master.
  The Validation Evidence page now says so, citing Git’s documentation
  (Git Project, n.d.) for where `git archive` stores the commit. Both
  are added to the references
  ([\#162](https://github.com/JUhalt/solomonR/issues/162)).

### References without a date ([\#162](https://github.com/JUhalt/solomonR/issues/162))

- `tools/check-references.R` now also checks references without a date
  (“n.d.”), which it skipped before: the first two, GitHub (n.d.) and
  Git Project (n.d.), came with
  [\#162](https://github.com/JUhalt/solomonR/issues/162). It also orders
  names as APA 7 does, letter by letter, with the end of a surname or of
  a set of initials before any letter, so “Brown, J.” precedes
  “Browning, A.”; before, the check would have accepted the reverse.
  Accented letters count as their base letters, so “Éthier” sorts
  under E. No list in the package changes its verdict.

### Validation scripts that run against the current package ([\#140](https://github.com/JUhalt/solomonR/issues/140))

- The simulation scripts behind the validation articles select the rows
  they study by label, as
  [`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
  describes, so they run against the current package again. Several took
  the rows of an effects table by position, and the pretest effects
  added in [\#104](https://github.com/JUhalt/solomonR/issues/104) broke
  them: the scripts of the binary, count, negative-binomial, and
  repeated-measures studies ran to the end but caught an error in their
  replications and reported no usable one, the multiple-imputation
  script stopped, the cluster-marginal script stored values under the
  wrong labels, and the agreement check of the study with several
  treatments compared the wrong rows. A row that a script does not find
  by its label now stops the study.
- Two quantities had changed meaning with the package, and the scripts
  now compute them as the runs did. The cluster-marginal script counts
  degrees of freedom below 4 in the rows it studies, because the warning
  it counted has also covered the pretest effects since
  [\#104](https://github.com/JUhalt/solomonR/issues/104). The
  replication of the historical tests reads the one-tailed p of Test I
  from `p_one_tailed`, because `p.value` has been the two-tailed p since
  Test I was judged by it after
  [\#51](https://github.com/JUhalt/solomonR/issues/51).
- What the scripts compute is unchanged. On two replications of the
  scenarios of the smoke mode described below, the original and the
  adapted scripts give identical results with the package at the commit
  of each study’s stored results, for the binary, cluster-marginal,
  cluster, count, negative-binomial, multiple-imputation,
  repeated-measures, and several-treatment studies and the re-simulation
  of
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md).
  The original scripts of the historical tests and of the invariance
  study, at the commits of their runs, and the adapted scripts, with the
  current package, give identical results too. The runs of the ML and
  power studies used versions of the package that were not committed, so
  their scripts were checked at nearby commits. With the current
  package, pretest-adjusted results differ from those at the commits of
  the runs, with relative differences below 1e-7, because the pretest
  has been centered since
  [\#104](https://github.com/JUhalt/solomonR/issues/104), and the Test I
  rows of the power study differ, because
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  has judged Test I by the two-tailed p since the decision after
  [\#51](https://github.com/JUhalt/solomonR/issues/51). Each article
  says what was checked. The stored results, and so the articles’
  numbers, do not change.
- Every validation script has a smoke mode. With the environment
  variable `SOLOMONR_SMOKE_DIR` set, it runs `SOLOMONR_SMOKE_REPS`
  replications (default 2) of a few scenarios, writes everything under
  that folder, and stops if a replication caught an error or gave no
  usable result. `tools/check-validation-scripts.R` runs every script in
  a `-validation` folder of the articles, at any depth, that way, and
  fails if one fails, has no smoke mode, or runs longer than
  `SOLOMONR_SMOKE_TIMEOUT` seconds, or if a file of the package changes.
  A new GitHub Actions workflow runs it on pushes and pull requests to
  master; its first run, on
  [\#144](https://github.com/JUhalt/solomonR/issues/144), passed. The
  check is not part of `R CMD check`.
- The confirmatory studies of the multiple-imputation
  ([\#82](https://github.com/JUhalt/solomonR/issues/82)) and
  repeated-measures
  ([\#57](https://github.com/JUhalt/solomonR/issues/57)) functions,
  planned under [\#117](https://github.com/JUhalt/solomonR/issues/117),
  will be reported in their articles beside the first studies, with
  their own scripts. The first studies and their verdicts stay as
  reported.

### One output vocabulary ([\#110](https://github.com/JUhalt/solomonR/issues/110))

The names that results use are settled before 1.0, as
[\#83](https://github.com/JUhalt/solomonR/issues/83) settled the names
of the arguments. Code that reads results by a former label or element
name needs the new one. Former element names keep working with `$`
through v1.x, with a deprecation warning. The stable parts of a result
are the `effects` table, `conf_level`, and
[`tidy()`](https://generics.r-lib.org/reference/tidy.html), and the new
help page
[`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
states the contract. Each item below that can break existing code says
what that code needs.

- **Contrast labels that can break code.**
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  label their contrasts as every other fit does:
  `ATE (avg over pretest)` (was `ATE`), `Pretest x Treatment` (was
  `Sens`), `Treatment | pretested` (was `Pre_Eff`), and
  `Treatment | unpretested` (was `Unpre_Eff`). Their ANCOVA models of
  the pretested groups label their one contrast `Treatment | pretested`.
  Code that selects rows by a former label, such as
  `effects$contrast == "Sens"`, needs the new label.
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  no longer translate the labels. A SEM fit saved by an earlier version
  keeps its former labels, so
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  stop for it and ask for it to be fitted again. Its print method shows
  it as it was stored.
- **New rows in the SEM effects tables.** The four-group models of
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  report the three pretest effects after the four treatment contrasts,
  as pretested minus unpretested participants:
  `Pretest effect | control`, `Pretest effect | treated`, and
  `Pretest main effect`. Code that takes rows by position, or expects
  four rows, should select them by label.
  - In the observed model their estimates equal those of
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    without a pretest score; the standard errors and the tests are
    lavaan’s, with a normal reference distribution.
  - In the latent model they are differences between latent means, in
    the unit of the other contrasts. The pretest main effect is the
    effect Dukes et al. (1995, p. 426) describe, one of the four
    elements of their analyses planned under
    [\#117](https://github.com/JUhalt/solomonR/issues/117); the other
    three remain planned. A shift in an indicator’s intercept that the
    two pretested groups share biases the latent pretest effects,
    although it cancels from the Pretest x Treatment contrast.
  - The ANCOVA models use the pretested groups alone and report no
    pretest effects.

  The printed tables and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  give the new rows as they do for
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  and
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  show the four treatment contrasts, as before.
- **Renamed elements.** The table of contrasts is `effects` in every fit
  that has one:
  - [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md):
    `effects_post` is now `effects`, and `fit_post` is now `fit`, as in
    [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md).
    `conf_level` is now at the top level, as in every other fit, and
    still in `settings`.
  - [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md):
    `contrasts` is now `effects`, for four-group designs and for designs
    with several treatments.

  The former names still work with `$`, as in `fit$effects_post`, and
  give a deprecation warning that names the new element. Only the whole
  former name is recognized, and `[[` is not covered:
  `fit[["effects_post"]]` is `NULL`. A fit saved by an earlier version
  still gives its elements under the new names, as they were stored. A
  saved SEM fit has the former contrast labels as well, so
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html),
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
  and
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  stop for it and ask for it to be fitted again.
- [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  returns `conf_level` at the top level too; it remains in `settings`.
- **One order of columns, which can break code that reads columns by
  position.** Every effects table has the columns `contrast`,
  `estimate`, `std.error`, `statistic`, `df`, `p.value`, `conf.low`, and
  `conf.high`, in that order. The columns that index its rows come
  before them, and the columns of one class after them. Code that reads
  columns by name is not affected. What moved, and what is new:
  - [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
    [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
    and
    [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md):
    `df` now precedes `p.value`, in `effects` and in the `coefficients`
    tables of the first two.
  - Designs with several treatments, in
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    and
    [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md):
    `df` precedes `p.value`, and `p.adjusted` follows `conf.high`.
  - [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md):
    `statistic` precedes `df`.
  - [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md):
    `std.error` follows `estimate`, the interval follows `p.value`, and
    a new column, `statistic`, holds the test statistic. It is on the
    scale of the test, so for a ratio it is the log of the estimate
    divided by `std.error`.
  - [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
    and
    [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md):
    a new column, `df`, after `statistic`.
  - `compare_solomon_methods()$results`: `method` comes first, then the
    shared columns, with a new `statistic`, and then `adjustment`,
    `variance`, and `reference`.
  - `tipping_point_solomon()$results`: new columns `contrast` and
    `statistic`, after the offsets `delta` and `delta_sd`.
  - [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md):
    the `result` of each of Tests A-H, and `pretest_main`, have a new
    `contrast` column and `F` after the interval. The `test` column of
    `pretest_main` is now empty, and its label is in `contrast`.
  - [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md),
    which compares pretests and has no effects table, lists its test
    before its interval too: `statistic`, `df`, and `p.value` precede
    `conf.low` and `conf.high`.
- **`df` is in every effects table.** Where the test uses the normal
  distribution it is `Inf`, not `NA`, as
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  already reported for binomial and Poisson fits. That is so in the SEM
  fits, whose tables had no `df`, in
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  with `inference = "wald"`, and in
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  without CR2 covariance. Every p-value is then
  `2 * pt(-abs(statistic), df)`, and
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md),
  and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  read `Inf` as the normal reference.
- **[`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  has an `effects` table**, as every other fit does: Tests A-H and the
  pretest main effect, one row each, in the shared columns, with the
  test letter in `test` and `F` last. The contrasts have the shared
  labels: `Pretest x Treatment` (Test A), `Treatment | pretested` (Tests
  B, E, F, and G), `Treatment | unpretested` (Tests C and H),
  `ATE (avg over pretest)` (Test D), and `Pretest main effect`. The
  `tests` element is unchanged apart from the columns of each result.
- **`fit_solomon_classic()$aov` is replaced by `$anova`, which can
  change results with unequal group sizes.** `anova` is the two-by-two
  analysis of variance of the posttest with Type III sums of squares, in
  the format of `solomon_from_summary()$anova`: sources `Treatment`,
  `Pretest`, `Pretest x Treatment`, and `Error`, and columns `source`,
  `sumsq`, `df`, `meansq`, `F`, and `p.value`. Its F tests are the
  squares of the t tests of Test D, the pretest main effect, and Test A,
  and the table equals the one
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  gives for the same cells.
  - `aov` held the sequential sums of squares of
    [`stats::aov()`](https://rdrr.io/r/stats/aov.html): treatment
    ignoring pretesting, then pretesting adjusted for treatment, then
    the interaction. With unequal group sizes its treatment row was not
    Test D and its pretest row was not the pretest main effect; only its
    interaction row agreed with Test A. With equal group sizes the two
    tables have the same sums of squares.
  - `$aov` still works, with a deprecation warning that says so, and
    returns `anova`: the columns are no longer those of `broom::tidy()`
    (`term`, `df`, `sumsq`, `meansq`, `statistic`, `p.value`), and the
    last row is `Error`, not `Residuals`. `[["aov"]]` is `NULL`. A fit
    saved by an earlier version has no `anova` table, and `$aov` gives
    `NULL` for it; refit it.
  - The elements `ancova`, `t_unpretested`, and `stouffer` stay as
    legacy elements outside the stable interface; Tests E, H, and I hold
    the same analyses.
- **A renamed ANOVA source.** In the four-group table
  `solomon_from_summary()$anova`, the interaction is
  `Pretest x Treatment`, as the contrast is named; it was
  `Treatment x Pretest`. Code that selects that row by name needs the
  new name. The table for designs with several treatments already had
  `Pretest x Condition`. The conclusion that
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  gives when Test A is significant and neither simple effect is says
  “Pretest x Treatment interaction” as well. A four-group
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  result saved by an earlier version keeps the former name, and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  stops for it and asks for the result to be made again.
- The effects tables of the SEM functions are plain data frames, as
  those of the other fits are. They had lavaan’s class
  `lavaan.data.frame`, whose print method rounds to three decimals.
- **[`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns
  the effects table.** New
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) methods
  give the table of contrasts of a result as it is stored, so
  `identical(tidy(fit), fit$effects)` is `TRUE`. They cover
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  (four-group designs and designs with several treatments),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md),
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  (both designs), and
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md).
  - For
    [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
    and
    [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md),
    whose table of contrasts is named `results`,
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns
    `results`.
  - For
    [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) returns
    `effects`, the contrasts of the four-group model; the latent ANCOVA
    of the pretested groups stays in `effects_pre`.
  - solomonR re-exports
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html) from the
    generics package, so it works without broom attached, and
    `broom::tidy()` uses the same methods.
  - Results with no table of contrasts have no method:
    [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
    [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
    [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md),
    [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md),
    and
    [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md).
- **The output contract.** The new help page
  [`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
  says which parts of a result are stable through v1.x, and which are
  not.
  - Stable: the `effects` table, with its columns in the order above and
    its contrast labels; `conf_level`; and
    [`tidy()`](https://generics.r-lib.org/reference/tidy.html).
  - Not stable: fitted model objects (such as `model`, and the lavaan
    objects `fit` and `fit_pre`), `settings`, and the legacy elements of
    [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md).
  - It also lists the tables that cannot have the shared columns, such
    as analysis-of-variance tables and omnibus tests, and the results
    that are not tables:
    [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
    returns the values of one contrast under the names of the columns,
    and the `effects` element of
    [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
    is the last step of Steyn’s (2009) sequence, a list, not an effects
    table.

  The page is linked from the help page of each analysis, from the
  Lifecycle section of
  [`?solomonR`](https://juhalt.github.io/solomonR/reference/solomonR.md),
  and from the Package section of the reference index.
- [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  and
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  return `conf_level` at the top level, as every other result with a
  table of contrasts does. For
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  it is 1 - `alpha`, the level of the intervals in `results`.
- `compare_solomon_methods()$results` is a table with no rows when every
  requested method was skipped; it was `NULL`.
  [`tidy()`](https://generics.r-lib.org/reference/tidy.html) therefore
  returns a table for every comparison.
- **The `table` of
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  for a
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  fit has the shared columns.** It is the rows of the fit’s `effects`
  table for the tests on the path; it had the columns `test`,
  `estimate`, and `p.value` alone. Code that reads its columns by name
  is not affected.
  [`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
  lists the table that the report of each result holds.
- Every help page’s Value section names the elements of the result, with
  the columns of each table.
  [`?fit_solomon_classic`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  has a section on the analysis of variance. “The Classic Solomon
  Four-Group Analysis” shows `effects` and `anova`, and the GLM vignette
  points to [`tidy()`](https://generics.r-lib.org/reference/tidy.html)
  and
  [`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md).
- The SEM article, the methods guide, the GLM vignette, the coverage
  article, and the references describe the pretest effects of the SEM
  fits; the simulation script of the invariance study reads the new
  names.
- In `benchmarks.csv` of “Validation Evidence”, the estimand of the
  latent contrast in the invariance study is
  `Pretest x Treatment (latent)`; it was
  `Sens (latent Pretest x Treatment)`. Code that selects those rows by
  the former name needs the new one.
- The README lists the first contrast under its label,
  `ATE (avg over pretest)`, and the articles on missing data and on
  teaching select the rows of an effects table by label, not by
  position.

### Reports of latent models with a newer lavaan (bug fix)

- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  failed for latent-variable fits and invariance tests estimated by
  maximum likelihood without a scaled test statistic (`estimator = "ML"`
  or `"MLF"`) once lavaan 0.7-3 was installed. That version adds
  Browne’s residual test to such fits, and the report took any second
  test to be a scaled test statistic. It now looks for a scaling factor.
  Reports under the default estimator (MLR) and reports made with
  earlier versions of lavaan were correct and are unchanged.

### Credit for the unified model ([\#105](https://github.com/JUhalt/solomonR/issues/105))

- The model of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  is now credited to Newman, Benz, and Williams (1990), who proposed it
  for the Solomon design: one regression for the four groups, with the
  pretest as a covariate coded 0 for the unpretested. The methods guide
  lists it as a published Solomon proposal, no longer a solomonR
  extension, and names the package’s additions: the four contrasts as
  named estimates with confidence intervals, HC3 and CR2 standard errors
  with Satterthwaite degrees of freedom for CR2, other families and
  exposure offsets, the noncollapsibility warning and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  additional covariates, designs with several treatments, and
  randomization and equivalence tests.
- [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and the methods guide give the model’s source, the interaction
  restriction as Newman et al. printed it, and their caution against
  treating the unpretested as having a pretest score of zero. With the
  pretest now centered
  ([\#104](https://github.com/JUhalt/solomonR/issues/104)), the
  `pretested` coefficient compares the groups at the pretested
  participants’ mean pretest, where Newman et al. took their adjusted
  means (p. 101); the four Solomon contrasts do not depend on the
  centering.
- A new known-result test reproduces their worked example: the pretest
  slope, the within-groups sum of squares, and the tests of the
  treatment and the interaction (Table 3, p. 100). The printed
  interaction F of .22 is 0.21 from their data.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  and
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  cite Newman et al.
  1990. with Lin (2013) where they describe the pretest adjustment. “How
        to Cite solomonR” explains that
        [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
        cites them when a pretest is supplied.
- Williams and Newman (1982), who fitted one model to all six sets of
  observations in answer to Campbell and Stanley, are added with Newman
  et al. (1990) to the history, coverage, and citation articles and the
  references.

### Dukes et al. (1995), the latent-variable precedent ([\#106](https://github.com/JUhalt/solomonR/issues/106))

- Dukes, Ullman, and Stein (1995), a Solomon evaluation analyzed with
  latent variables, is cited as a published precedent for the SEM
  functions in the SEM article, the methods guide, the coverage article,
  and the references. The SEM article sets their three two-group models,
  which test loadings, impose equal intercepts, and do not test the
  interaction, beside the package’s four-group model and invariance
  tests, and names what the two share. Of four further elements of their
  method, the pretest main effect was added under
  [\#110](https://github.com/JUhalt/solomonR/issues/110) (see above);
  the other three (a latent maturation contrast, a latent baseline
  check, and a standardized latent contrast) are planned under
  [\#117](https://github.com/JUhalt/solomonR/issues/117).

### The worked example of Walton Braver and Braver (1988) ([\#109](https://github.com/JUhalt/solomonR/issues/109))

- New data set `waltonbraver1988`: the hypothetical data of the worked
  example of Walton Braver and Braver (1988, Table 3, p. 153). Its
  known-result test reproduces the published Tests A, D, E, H, and I,
  the pretest main effect, the 1988 path, and the power remark within
  rounding.
- A known-result test reproduces Tests E and H of the counterexample of
  Sawilowsky and Markman (1988), read in its ERIC version, and shows
  that its printed error entry, 1200.04, is a misprint.
- “The Classic Solomon Four-Group Analysis” gains a section on these
  published worked examples, and states more precisely the reading of
  Test I that reproduces the published simulation rates.
- The roadmap no longer calls the historical workflow validated. It
  states that the computations reproduce and the published Monte Carlo
  rates only in part.

### Satterthwaite inference by default in fit_solomon_ml() ([\#115](https://github.com/JUhalt/solomonR/issues/115))

- **A change in default that can alter results.**
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  now uses `inference = "satterthwaite"` unless told otherwise. The
  point estimates are unchanged, but standard errors are larger,
  intervals wider, and p-values larger than under the former default,
  `inference = "wald"`, most of all with small groups; a contrast that
  was significant before may no longer be. To reproduce results from
  solomonR 0.8.0 and earlier, supply `inference = "wald"`. The change
  follows the package’s simulation study
  ([\#10](https://github.com/JUhalt/solomonR/issues/10),
  [\#22](https://github.com/JUhalt/solomonR/issues/22)): Wald intervals
  had mean coverage of 0.893 with 6 participants per cell and 0.920 with
  10, and the Pretest x Treatment test rejected a true null hypothesis
  in 7.7% of samples with 10 per cell, while Satterthwaite inference had
  mean coverage of 0.949 to 0.950 and Type I error of 0.050 to 0.053 at
  every cell size studied.
- `inference = "wald"` remains, documented as van Engelenburg’s (1999)
  large-sample inference.
- The small-sample warning (class `solomonR_small_sample_warning`) is
  removed. It recommended what is now the default, and it never fired
  when `inference = "wald"` was chosen explicitly, which is now the only
  way to get Wald inference. Printed output still notes when Wald
  inference is used with fewer than 40 participants in the smallest
  cell, and the note now gives the threshold.
- [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  labels its two maximum-likelihood rows “Maximum likelihood
  (Satterthwaite)”, listed first, and “Maximum likelihood (Wald)”. They
  were “Maximum likelihood (small-sample)” and “Maximum likelihood”,
  which named the Wald rows; code that selects rows by these labels
  needs the new ones.
- [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  described every maximum-likelihood fit as using a large-sample normal
  reference, even when its tests used t; it now names the fit’s
  inference. The tests themselves already used the fit’s degrees of
  freedom.
- Printed output, figure captions, and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  say “Satterthwaite inference” where they said “the small-sample
  option”. For a fit with Satterthwaite inference,
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  now says which contrasts use residual degrees of freedom and which use
  Welch-Satterthwaite degrees of freedom; for a Wald fit, it says the
  Wald tests are large-sample.
- The printout of a
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  fit, figure captions, and
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  cite Satterthwaite (1946) and Welch (1947) for Satterthwaite
  inference, as they cite van Engelenburg (1999) for Wald inference.
  [`?compare_solomon_methods`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  and
  [`?plot_solomon_effects`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  now list the works that their output cites.
- In the captions of
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
  the inference has a line of its own, after the confidence level and
  the reference distribution, so that each line fits a figure 7 inches
  wide.
- The printout of a
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  fit labels its residual standard deviations as maximum-likelihood
  estimates (the square roots of SSE / n), which Wald standard errors
  use. For Satterthwaite inference it also gives the square roots of the
  unbiased residual variances (SSE / residual df), which its standard
  errors use; the fit stores them in `sigma_unbiased`. Before, the
  default printout showed only the maximum-likelihood values, which do
  not reproduce its standard errors.
- [`?fit_solomon_ml`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  the getting-started guide, the method guide, the GLM vignette, the
  README, and the validation articles describe the new default. The
  validation article and the shared benchmark tables label the methods
  “ML, Satterthwaite (default)” and “ML, Wald (van Engelenburg, 1999)”;
  the simulation’s own results file keeps the labels of the run.

### Figure text that fits the figure ([\#108](https://github.com/JUhalt/solomonR/issues/108))

- [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md),
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md),
  and
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  no longer cut off their captions, subtitles, and keys. An internal
  helper breaks figure text into lines for a figure 7 inches wide, the
  narrowest width at which the vignettes draw these figures; pkgdown
  draws them 7.29 inches wide. The line length allows for DejaVu Sans,
  the wider default font on Linux and on the package website. Captions
  are set flush left under the whole figure.
- [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  keeps the caution of Sawilowsky et al. (1994) whole and never breaks
  the path in the subtitle. Edge labels are set beside the arrows
  instead of on them, so that “not significant” no longer sits on a
  node, and each arrow runs from the bottom of one node to the top of
  the next. The arrows are fitted to the panel that the subtitle and the
  caption leave in a figure 4.5 inches high, so that they also meet the
  nodes under the six-line caption of a fitted 1990 flow. A visited
  test’s p-value is set beside its name, so that the tree fits a figure
  4.5 inches high, as on the reference page.
- [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  sets the four groups two by two in its legend, which was cut off at 7
  inches in DejaVu Sans.
- [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  sets the title and key from the left edge of the figure for the
  four-group design too, with the notation on one line and
  `X = treatment` on the next, as for designs with several treatments.
  The key to the treatment marks is broken by the same rule as the other
  figure text. The group sizes and means are given the width they need
  beside the schematic, so they are no longer cut off at the right edge,
  also when a theme such as
  [`ggplot2::theme_bw()`](https://ggplot2.tidyverse.org/reference/ggtheme.html)
  is added to the plot. With up to eight groups each is set on two
  lines, which leaves the schematic room for its column headings; with
  ten or more groups, whose rows are too short for two lines, each takes
  one line, as before.
- The plot returned by
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  now draws the rows at the positions 1, 2, and so on, from the bottom,
  on a continuous y scale labeled with the groups, instead of on a
  discrete scale of the group labels. A layer added by group label maps
  `y` to the row’s position, for example
  `y = match(label, levels(p$data$row))`; mapping `y` to the label
  itself now gives an error.
- solomonR now requires ggplot2 3.5.0 or later, for the theme of a
  single guide that keeps the space set aside for the group summaries
  hidden.
- A layout test draws each figure at the sizes used in the vignettes and
  at the pkgdown default, and checks that no title, subtitle, caption,
  or legend is wider than its place in the figure, that no edge label of
  [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  covers a node, that its arrows meet the nodes, and that the group
  summaries of
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  are drawn once, without running into each other.

### A report for every analysis ([\#111](https://github.com/JUhalt/solomonR/issues/111))

- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  now reports
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  analyses of designs with several treatments, which gave an error: the
  omnibus F tests of the two-way analysis of variance (the Pretest x
  Condition interaction, the conditions, and pretesting) and the
  Holm-adjusted Solomon contrasts of each treatment against the control.
  The contrasts are worded, and come out, as for
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  on the individual data. The article “Designs With Several Treatments”
  shows the report for Steyn’s (2005) eight-group study.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  now also reports
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md),
  Solomon’s improvement-score analysis: his inferred pretest, the
  improvements, and the interaction I, with the facts that Solomon gave
  no test for I and that Campbell and Stanley (1963/1966) judged the
  analysis unacceptable. The three-group design has its own design
  statement, and its one unpretested group is named as such; for a
  nonrandomized study the report says that the pretest mean inferred for
  Control Group II assumes an equivalence of the groups that cannot be
  checked, instead of describing a static-group comparison of
  unpretested arms the design does not have.
- [`?report_solomon`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  lists the two analysis functions it leaves out on purpose,
  [`stouffer_solomon()`](https://juhalt.github.io/solomonR/reference/stouffer_solomon.md)
  and
  [`solomon_effect_sizes()`](https://juhalt.github.io/solomonR/reference/solomon_effect_sizes.md),
  and why, as does the article “How to Cite solomonR and the Methods It
  Implements”. Other objects are refused with an error that points to
  that list.
- A new test fits every exported analysis function, checks that each
  result class it can return has a report handler or that the function
  is among the exclusions, and reports each result.

### Latent SEM reports ([\#112](https://github.com/JUhalt/solomonR/issues/112))

- The report of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  no longer claims scalar measurement invariance whatever the fit did.
  It states the constraints the model imposed, names the loadings and
  intercepts that the fitted model left free to differ across groups
  (read from the model, not from `partial_post` and `partial_pre`), says
  whether the invariance check freed the same ones, and gives the result
  of the check under each criterion: both supported the invariance the
  contrasts assume, only one did, neither did, or invariance was not
  tested.
- The report now gives the details the reporting standards for
  structural equation models ask for (Appelbaum et al., 2018): the
  lavaan version, the estimator (for MLR, the Yuan-Bentler scaled
  chi-square; Yuan & Bentler, 2000), full-information maximum likelihood
  for missing values, the group sizes, the identification constraint
  (the latent posttest mean of the unpretested control group fixed at 0,
  and how the latent scale was set), the chi-square test, CFI, RMSEA,
  and SRMR, and the latent ANCOVA when it was fitted. The fit stores its
  `estimator` in `settings`.
- For the latent ANCOVA, the report states the constraints that identify
  it and the unit of its adjusted effect. With `std_lv = TRUE`, lavaan
  fixes the latent pretest mean and variance and the residual variance
  of the latent posttest in the pretested treated group, so the effect
  is in residual standard deviations of the latent posttest, not the
  unit of the four-group contrasts printed above it.
  [`?fit_solomon_sem_latent`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  now explains the units.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  now reports
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  results: each model’s fit (its chi-square test with the p-value,
  scaled for a robust estimator, and the CFI, RMSEA, and SRMR), the
  difference tests and changes in fit at each step, the criteria and
  Chen’s (2007) cutoffs used, and the decision under each criterion, the
  minimal information Putnick and Bornstein (2016) propose.
- A loading freed in
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  as `partial_post = "POST =~ y3"` was left constrained in its
  invariance check, whose factor is named `F`, so the check tested a
  different model from the one fitted. Written as `"F =~ y3"`, the
  loading was freed in the check but left constrained in the model,
  whose factor is `POST`. Both functions now free a loading on the
  factor its indicator measures, whatever factor name it is given.
- `partial` in
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md),
  and `partial_post` and `partial_pre` in
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  now accept only intercepts and loadings of the listed indicators, the
  parameters the invariance models hold equal. Other parameters, such as
  a residual variance, were accepted but changed nothing while the model
  was called partially invariant.
- With `std_lv = FALSE`, freeing the loading of the first indicator,
  which sets the latent scale, makes lavaan keep it at 1 in the
  pretested treated group only and estimate it in the other groups. The
  report and the help pages now say so, and that the latent scale is
  then that of the first indicator in that group.
- Appelbaum et al. (2018), Putnick and Bornstein (2016), and Yuan and
  Bentler (2000) are added to the references.

### The difference statistic of `perm_solomon()` ([\#113](https://github.com/JUhalt/solomonR/issues/113))

- `perm_solomon(statistic = "difference")` now gives a classed warning,
  `solomonR_unbalanced_arms_warning`, when treated and control
  participants differ in number in a pretest condition the contrast
  uses. The difference statistic tests only the sharp null hypothesis;
  when only the average effect is zero, it can reject too often if the
  arms differ in size and variance (Romano, 1990). In a check with 8
  treated and 24 control participants per pretest condition and a
  treated standard deviation twice the control one, its Type I error at
  .05 was 0.144 (Monte Carlo standard error 0.011), against 0.064
  (0.008) for the studentized statistic
  (`tools/perm-difference-check.R`, 1,000 replications).
- The cluster-level warning, `solomonR_unbalanced_clusters_warning`, now
  also has that class, so one handler catches both.
- [`?perm_solomon`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  says the difference statistic tests only the sharp null hypothesis and
  recommends the studentized default, and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  says so for a difference test, citing Romano (1990), now in the
  references.

### The pretest effect ([\#104](https://github.com/JUhalt/solomonR/issues/104))

- The effects tables of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  (at each occasion) now report the pretest (testing) effect, the
  question Solomon (1949) added the unpretested groups to answer and
  that Campbell and Stanley (1963/1966, p. 25) list among the design’s
  estimates. Three rows follow the four treatment contrasts:
  `Pretest effect | control` and `Pretest effect | treated` (pretested
  minus unpretested participants in each treatment condition), and
  `Pretest main effect`, their average. The two differ by the Pretest x
  Treatment contrast.
- The pretest is now centered at the mean pretest of the pretested
  participants in the model (`pretest_mean` in the fit), in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  its several-treatment path, and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
  as
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  already did. The pretesting coefficient, which compared the groups at
  a pretest score of zero (-26.2 on `solomon_example`), is now the
  pretest effect among controls at that mean (3.42). With random
  assignment, the unpretested groups’ expected pretest equals that of
  the pretested groups (Solomon, 1949, p. 141), and the pretested
  groups’ combined mean is its best estimate (Solomon & Lessac, 1968,
  p. 147), so each pretest effect is the difference between the adjusted
  means that
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  draws. The treatment contrasts, their standard errors, and the fitted
  values are unchanged.
- The standard errors of the pretest effects include the sampling
  variance of the mean pretest at which they are evaluated, an estimate
  of the unpretested groups’ expected pretest, by stacking its
  estimating equation with the model’s (Stefanski & Boos, 2002): about
  b^2 s^2 / n for a pretest slope b, pretest variance s^2, and n
  pretested participants, with the covariance between the mean and the
  coefficients under HC3 and CR2 covariance. Treating the mean as fixed
  made the intervals too narrow at every sample size. The same holds for
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  (Wald and small-sample inference), the several-treatment path,
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  (with each occasion’s slope), and the delta method of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  which adds the sampling variance of the pretested and unpretested
  samples’ standardization. CR2, small-sample ML, and MMRM degrees of
  freedom combine those of the contrast and of the mean (Satterthwaite,
  1946; Welch, 1947). The coefficient tables still report the pretesting
  coefficient with the standard error that treats the mean as fixed.
- For designs with several treatments, the effects table ends with the
  pretest effect of each condition (`comparison` names the condition)
  and the main effect over the conditions (`"All conditions"`). The
  treatments’ pretest effects are adjusted across the treatments, so
  with one comparison and an adjustment the printed table now shows the
  adjusted p-values for them. The help page no longer credits the main
  effect over all conditions to Steyn (2009), who tests the pretest main
  effect for each intervention against the control, and it says that the
  simulation study of issue
  [\#45](https://github.com/JUhalt/solomonR/issues/45) covered the
  treatment contrasts, not the pretest effects.
- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  reports the pretest effects as risk or rate differences and ratios,
  and odds ratios, from the standardized cell risks or rates. Its
  cluster-level summaries keep the four treatment contrasts that their
  study validated.
- [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  accepts the pretest effects; for a design with several treatments,
  `comparison` names the condition.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  writes a sentence on the pretest effects for
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  fits, and for each occasion of the last. The print methods state where
  the pretest is centered.
- On a link other than the identity, the pretest effects compare a
  fitted mean at the mean pretest with a marginal mean, so they are not
  marginal effects, even on the log link; the help pages, the printed
  fit, and the report say so and point to
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  which estimates marginal effects by standardization (Daniel et al.,
  2021).
- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  refuses the pretest effects with an explanation: permuting treatment
  labels does not test them.
- The `"truth"` attribute of
  [`simulate_solomon()`](https://juhalt.github.io/solomonR/reference/simulate_solomon.md)
  adds the pretest effects among treated participants and on average, in
  the order of the effects table.
- [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  still compares the four treatment contrasts.
- The teaching article’s Lesson 1 and Step 3 of “Getting Started” read
  the pretest effect from the effects table, not from a coefficient.

### The scale of link-scale contrasts ([\#114](https://github.com/JUhalt/solomonR/issues/114))

- [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  records the scale of the contrast (`scale`), and its print method, the
  report, and the captions of
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  name it: outcome units for an identity link, log odds ratios for a
  logistic model, log rate ratios for a Poisson or negative-binomial
  model. The print method no longer calls link-scale bounds “raw scale”.
- A classed warning (`solomonR_link_scale_warning`) is given when
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  `perm_solomon(contrast = "Pretest x Treatment")`, or the equivalence
  bounds of
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  test, with a pretest covariate, a contrast that does not compare like
  with like: the Pretest x Treatment contrast on a noncollapsible link
  such as the logit (Daniel et al., 2021), and the pretest effects on
  any link but the identity. It points to
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).
  The Pretest x Treatment contrast on the log link, a ratio of rate
  ratios, is collapsible and does not warn.
- The report of a
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  fit names the scale of its contrasts from the link, such as log risk
  ratios for a binomial log link, where it called every log-link
  contrast a log rate ratio.

### Equivalence intervals in the forest plot ([\#107](https://github.com/JUhalt/solomonR/issues/107))

- With `bounds`,
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  now draws the 1 - 2 `alpha` interval of the equivalence test as a
  thick bar inside the thin `conf_level` interval of each Pretest x
  Treatment row, for four-group designs and designs with several
  treatments. Equivalence holds when that interval lies inside the
  bounds (Schuirmann, 1987; Lakens, 2017); the 95% interval the figure
  drew alone could cross a bound for a contrast that
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  found equivalent.
- The new `alpha` argument matches
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).
- The caption states both confidence levels, the scale of the bounds,
  and the TOST outcome, by comparison for designs with several
  treatments.

## solomonR 0.8.2

A patch release. It fixes a bug in the participant-level permutation
test of
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
that made p-values too small when permutations tie with the observed
statistic ([\#131](https://github.com/JUhalt/solomonR/issues/131)).
Rerun
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
for outcomes with tied scores (binary outcomes, counts, ratings, rounded
scores) and for very small groups. No other function changes from 0.8.1.

### Ties in the permutation test (bug fix, [\#131](https://github.com/JUhalt/solomonR/issues/131))

- At the participant level,
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  let rounding error decide whether a permutation whose statistic equals
  the observed one was counted as at least as extreme. The validity of
  the p-value is shown for the count of statistics at least as extreme
  as the observed one (Phipson & Smyth, 2010), so such ties must be
  counted; when they were missed, the p-value was too small. They are
  now counted, at the participant and the cluster level and in
  [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md),
  by one rule: statistics that differ by less than a small relative
  tolerance are equal. At the participant level the tolerance is 1e-10
  for a linear model and 1e-6 for models fitted by iteration. At the
  cluster level, where the model is not refitted for each allocation, it
  is 1e-10 for every model.

- Also in
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md):
  the refitted models may take up to 200 iterations where they took 25,
  which removes convergence warnings that some models gave.

- What remains ([\#134](https://github.com/JUhalt/solomonR/issues/134)):

  - In a model fitted by iteration, equal fits usually agree to about
    1e-7, but where the contrast’s cells include a covariate they can
    differ by more, most with a link other than the canonical one, and
    such a tie can still be missed. In the checks made, no p-value was
    affected by this with the logit or the Poisson log link.
  - This release line does not center the pretest or any covariate. A
    pretest or covariate whose mean is about a thousand times its
    standard deviation or more, such as a calendar year, can still lose
    ties. Results were right in every check with a pretest mean up to
    500 times its standard deviation.
  - An observed labeling that empties an arm, and an outcome that does
    not vary within a pretest condition, are tracked there too.

- What can change: p-values that were too small. Rerun
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  for analyses of these kinds.

  - Outcomes with tied scores (binary outcomes, counts, ratings, rounded
    scores), at any sample size. Many permutations then reproduce the
    observed statistic, and only some were counted. For a binary outcome
    with 20 participants per group, one test gave p = .017 where the
    correct value is .056.
  - Continuous scores in very small groups. With groups of 4, 4, 3, and
    3, one test gave p = .004 where the correct value is .117.

  With continuous scores and 10 or more participants per group a tie is
  rare. For a contrast within one pretest condition, about 1 analysis in
  100 with 999 permutations meets one, and its p-value rises by at most
  .001; for the average treatment effect and Pretest x Treatment, almost
  none does. The scores of `solomon_example` are whole numbers, so its
  own p-values change slightly: in one run of 4,999 permutations for
  Treatment \| unpretested, from .102 to .105.

- An observed statistic of exactly zero now gives a p-value of 1, when
  the outcome varies within the pretest conditions the contrast uses.
  Rounding could give less: with 2 of 5 successes in each arm, one test
  gave .67.

- Cluster-level tests give the same results as before, with one
  exception: an observed statistic of exactly zero now gives a p-value
  of 1 there too. Rounding could give less: with 3 treated and 3 control
  clusters, whose 20 allocations are all used, one test gave .9.

## solomonR 0.8.1

A patch release. It fixes a bug in 0.8.0 that gave wrong contrasts in
[`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
and
[`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
when the data did not begin with a pretested, treated participant
([\#119](https://github.com/JUhalt/solomonR/issues/119)): refit any such
analysis. It also includes the documentation, attribution, and
CRAN-readiness changes made since 0.8.0.

### SEM group order (bug fix)

- [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  gave wrong contrasts when the data did not begin with a pretested,
  treated participant. Their models label the four group means by
  position, and lavaan orders groups by their first appearance in the
  data, so with other row orders the labels were attached to the wrong
  groups: on `solomon_example` with an unpretested control first, the
  average treatment effect came out as -2.68 instead of 2.68. The group
  order is now fixed. Results from data that began with a pretested,
  treated participant, including every example in the documentation, are
  unchanged.
- The `std_lv` documentation of
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  now says that the latent variance is fixed at 1 in the pretested
  treatment group, so latent contrasts are in that group’s latent SD
  units.

### Sources named by Steyn (2009) ([\#96](https://github.com/JUhalt/solomonR/issues/96), first part)

- The default post hoc tests of
  [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
  are now credited to Scheffé (1953), whose method they are, as well as
  to Steyn (2005), who used them, and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  cites both. The help page states Scheffé’s criterion, its equivalence
  with the F test, and his advice to prefer Tukey’s method when only
  pairs of equally precise means are compared. It no longer says,
  without a source, that Holm’s adjustment is less conservative for
  pairwise comparisons.
- [`?steyn2005`](https://juhalt.github.io/solomonR/reference/steyn2005.md)
  cites Steyn and Mynhardt (2008), the English report of the eight-group
  study: its account of the assignment, its 2 x 2 results, and where
  they differ from the thesis.
- Lessac and Solomon (1969), the full report of the beagle experiment
  that Solomon and Lessac (1968) summarized, is added to the references,
  the coverage table, and the history article.
- The coverage article records the sources Steyn names that were not
  read: Kerlinger’s textbook (1986; Kerlinger & Lee, 2000), whose points
  about the design are all stated in primary sources the package cites,
  and Steyn’s (2001) thesis, of which no copy was found. The thesis is
  described through Stadler and Kotze (2006), now in the references.
- [`?fit_solomon_steyn`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
  notes that Steyn (2009) credits the E1 and E2 comparisons for one
  intervention to Steyn (2001).
- Both works are in the references, and Steyn and Mynhardt (2008) in the
  coverage article. Scheffé (1953) is cited with its printed pages,
  87–104; Crossref gives 87–110.

### Preparing for the CRAN checks ([\#84](https://github.com/JUhalt/solomonR/issues/84), third part)

- The links in the README to the license and the roadmap now point to
  the repository. Both files are left out of the built package, where
  the links were broken (a win-builder NOTE).
- The package description names the American Psychological Association
  in full.
- New `cran-comments.md` records the check results for the eventual CRAN
  submission. Nothing has been submitted.

## solomonR 0.8.0

This release brings together the work planned for v0.5.0 through v0.8.0,
and the stable interface
([\#83](https://github.com/JUhalt/solomonR/issues/83)) and the first
CRAN-readiness changes
([\#84](https://github.com/JUhalt/solomonR/issues/84)) planned for
v0.9.0. Versions 0.5.0, 0.6.0, and 0.7.0 were not released separately.

### Designs with several treatments ([\#45](https://github.com/JUhalt/solomonR/issues/45))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now analyzes Solomon N-group designs: k treatments and a control, each
  with and without a pretest, giving 2(k + 1) groups (Steyn, 2009). Give
  `treat` as a factor or character vector and name the control with the
  new `control` argument.
  - **One model.** It is fitted to all the groups, in place of the
    overlapping four-group analyses of published studies (Mai et al.,
    2020; McCarthy & Tucker, 2002).
  - **Omnibus tests.** Wald tests of each Solomon contrast across the
    conditions. The Pretest x Condition test asks whether pretesting
    changes the effect of any treatment.
  - **Comparisons.** The four Solomon contrasts for each treatment
    against the control, for every pair of conditions
    (`contrasts = "pairwise"`), or for planned comparisons given as
    weights, such as the main effects of a factorial design.
  - **Multiplicity.** The p-values of each contrast are adjusted across
    the comparisons by Holm’s (1979) procedure (`adjust`).
  - The result has class `solomon_ngroup`. Results for four-group
    designs are unchanged, and a two-condition factor with `control`
    gives the same fit as a 0/1 `treat`.
- New
  [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
  carries out the sequence of tests Steyn (2009) proposed for designs
  with one or several treatments: checks of equivalence, history and
  maturation, testing, the pretest-intervention interaction,
  reliability, regression to the mean, and attrition, then tests of the
  treatments’ effects. Its post hoc tests are Scheffé tests, as in Steyn
  (2005), or Holm-adjusted pairwise t tests (`posthoc`). It is a
  published proposal, kept for replication and teaching. It follows a
  pre-publication draft of the article, dated March 2, 2009, which the
  author provided (R. Steyn, personal communication, September 30,
  2026); the published article was not available for comparison.
- New data set `steyn2005`: the group statistics of Steyn’s (2005)
  eight-group study, which reproduce its published analyses of variance
  and Scheffé tests.
- References to Steyn (2009) now give the journal’s title as registered
  with Crossref: *Design Principles and Practices: An International
  Journal—Annual Review*.
- These functions now accept designs with several treatments:
  - [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md),
    [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
    [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md),
    and
    [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md),
    with `control`;
  - [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
    (also `treatments`, for a schematic without data),
    [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md),
    and
    [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md),
    with `control`, and
    [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
    and
    [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md),
    for an N-group fit;
  - [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
    with the new `comparison` argument;
  - [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
    for N-group fits and for
    [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
    results;
  - [`simulate_solomon()`](https://juhalt.github.io/solomonR/reference/simulate_solomon.md),
    with one `delta` (and `sens`) per treatment;
  - [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md),
    with `treat`, `pretested`, and `control`.
- The other analyses take one treatment and a control. Given more, they
  stop with a classed error, `solomonR_ngroup_unsupported`, that says
  how to proceed.
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  and
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  give a clear error for more than one `delta` or `sens`.
- [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  now works for clustered (CR2) fits with an `exposure` offset.
- With `data`, a bare column name is now always read as that column,
  even when the column’s values are themselves names of columns.
- New article, “Designs With Several Treatments”.
- A simulation study under the protocol posted on
  [\#45](https://github.com/JUhalt/solomonR/issues/45) (112 scenarios
  with two or three treatments, 5,000 replications each) is reported in
  the new article “Designs With Several Treatments: Validating the Joint
  Model” and on the validation-evidence page.
  - **Met:** the rules for coverage and for bias. Coverage of the 95%
    intervals was 0.939 to 0.967, and the familywise error rates of the
    Holm-adjusted comparisons were at most 0.059.
  - **Not met:** the rule for error control. With three treatments and
    10 participants per group, the omnibus tests of Condition \|
    pretested and Condition \| unpretested rejected in 0.055 to 0.069 of
    replications at the .05 level. The Pretest x Condition test rejected
    in 0.036 to 0.055 across all scenarios.
  - **Consequence:** the analysis of designs with several treatments is
    experimental, as the protocol set out, and its printed output says
    so.
  - **The published alternatives:** overlapping four-group analyses
    found at least one significant interaction in 8% to 22% of
    replications when no treatment was sensitized.

### Longitudinal Solomon designs ([\#57](https://github.com/JUhalt/solomonR/issues/57))

- New
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  analyzes a Solomon design with several posttest occasions by a mixed
  model for repeated measures, following Mallinckrodt et al. (2008):
  occasion by treatment by pretesting, the pretest adjustment of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  with a slope at each occasion, and an unstructured covariance by REML
  (Laird & Ware, 1982), estimated separately for pretested and
  unpretested participants. It reports the four Solomon contrasts at
  each occasion and the change in sensitization, with Kenward-Roger or
  Satterthwaite degrees of freedom, and falls back to other covariance
  structures by AIC if the unstructured model does not converge. It
  needs the mmrm package (Sabanes Bove et al., 2026), now a suggested
  dependency.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  reports it.
- [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  gains `occasions` and `primary_occasion`. With several posttest
  occasions, the plan’s primary analysis is
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
  its confirmatory contrasts are those at the primary occasion, and its
  missing-data section states the assumption about dropout. The
  tipping-point analysis is not offered there, because it imputes from
  the pretest alone.
- A simulation study under the protocol posted on
  [\#57](https://github.com/JUhalt/solomonR/issues/57) (12 scenarios,
  2,000 replications each) is reported in the new article “Longitudinal
  Designs: Validating the Repeated-Measures Analysis” and on the
  validation-evidence page. Under dropout that was missing at random,
  the contrasts were unbiased, with coverage of 0.937 to 0.962, while
  per-occasion complete-case analyses were biased by up to 0.09 SD. A
  covariance shared by all four groups misstated the standard errors.
  The pre-specified rule for the default degrees of freedom was not met,
  so the function stays experimental, with Kenward-Roger as the default.
- New data set `jordaan2014`: the group statistics of Jordaan’s (2014)
  randomized Solomon study with three posttest occasions, on the three
  subscales of the Coping Strategy Indicator. They reproduce the 27 F
  values of the thesis’s nine analyses of variance, one per subscale and
  occasion.
- New article, “Worked Example: Repeated Posttests”. It reproduces the
  published analyses of `jordaan2014` with
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md).
  It also shows that a change in sensitization across occasions cannot
  be judged from group statistics alone: for social support, the drop in
  the Pretest x Treatment interaction from the posttest to 6 months has
  p = .149 if the correlation between occasions is 0.2 and p = .005 if
  it is 0.8.

### Analysis plan and study template ([\#81](https://github.com/JUhalt/solomonR/issues/81))

- New
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  writes an editable Markdown analysis plan for a new Solomon study, for
  preregistration or a protocol.
  - **Structure.** It follows the sections of van ’t Veer and
    Giner-Sorolla’s (2016) template, and each part names the SPIRIT 2013
    item it answers (Chan et al., 2013).
  - **Solomon-specific content.** Hypotheses for the treatment effect
    and for sensitization, including the expected shape of the
    interaction; an equivalence test when sensitization is claimed to be
    negligible (Lakens, 2017); the pretest-posttest interval (Entwisle,
    1961); identical measurement in all groups (French et al., 2021b);
    the planned model and confirmatory contrasts; missing posttests with
    a tipping-point sensitivity analysis (White et al., 2011); and a
    table for deviations (Nosek et al., 2018).
  - **Planned sample.** Group sizes and planning values come from a
    [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
    result, which now keeps its planning values in a `settings`
    attribute.
- `report_solomon(design = list(plan = ))` states from the plan whether
  the sensitization analysis was pre-specified, and names the plan’s
  date and confirmatory contrasts.
- New R Markdown template, “Solomon four-group study”
  (`rmarkdown::draft("study.Rmd", "solomon-study", package = "solomonR")`),
  runs a planned analysis in order, from the design check to the report.
- [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  is experimental until researchers have used it.

### Sensitivity analysis for missing posttests ([\#82](https://github.com/JUhalt/solomonR/issues/82))

- New
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  multiply imputes missing posttests and combines the four Solomon
  contrasts with Rubin’s rules (Carpenter et al., 2023).
  - **Imputation.** A normal linear model, fitted separately in each
    Solomon group, on the pretest in the pretested groups. Pretests
    absent by design are never imputed.
  - **Offsets.** `delta` shifts the imputed posttests of each group by a
    fixed amount: the delta-adjusted pattern-mixture analysis of
    Carpenter et al. (2023, section 10.3), with offsets per group as in
    Little et al. (2012). Offsets that differ between the pretested and
    unpretested groups bear on the sensitization contrast.
  - **Inference.** Tests and intervals use t with the small-sample
    degrees of freedom of Barnard and Rubin (1999, as cited in van
    Buuren, 2018). The output reports each contrast’s fraction of
    missing information and the Monte Carlo error from the finite number
    of imputations (default `m = 100`).
- New
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  repeats the analysis over a range of offsets and reports where each
  contrast’s conclusion changes, as White et al. (2011) recommend.
  [`plot_tipping_point()`](https://juhalt.github.io/solomonR/reference/plot_tipping_point.md)
  draws it.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  reports both, with their references.
- A simulation study under the protocol posted on
  [\#82](https://github.com/JUhalt/solomonR/issues/82) (24 scenarios,
  2,000 replications each) is reported in the new article “Missing
  Posttests: Validating the Sensitivity Analysis” and on the
  validation-evidence page. With 60 or more participants per group,
  intervals had nominal coverage and Type I error when the offsets were
  right; with 30 per group they were conservative. The pre-specified
  rule for validation was not met (84 of 96 cells, against 90%), so both
  functions, and
  [`plot_tipping_point()`](https://juhalt.github.io/solomonR/reference/plot_tipping_point.md),
  stay experimental. The analyses that assume missing at random biased
  the sensitization contrast by 0.10 to 0.16 SD when the departure was
  confined to one pretested group.
- New article “Missing and Repeated Posttests” (Analyze menu) shows the
  sensitivity analysis for missing posttests and the repeated-measures
  analysis of [\#57](https://github.com/JUhalt/solomonR/issues/57) on
  simulated data with known effects.
- The worked example on the data of Mai et al. (2020) now includes the
  sensitivity analysis, with 2,000 imputations, because 100 left the
  tipping point for sensitization varying from seed to seed. Under
  missing at random, multiple imputation agrees with the complete-case
  model. The conclusion about the average treatment effect does not
  change when the imputed posttests of both relapse-prevention groups
  are shifted by up to one standard deviation in either direction. The
  Pretest x Treatment contrast would become significant if the missing
  posttests of the pretested relapse-prevention group were about 0.3
  standard deviations lower than the imputation model predicts.
- The help pages of
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  and
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md)
  say that with much missing information, 100 imputations can leave the
  p-values and the tipping point varying from seed to seed, and give a
  locator for their quotations of White et al. (2011).
- The APA sort in
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  and `tools/check-references.R` now compares the first author’s surname
  and initials before the other authors, so that “Little, R. J.”
  precedes “Little, R. J. A.”.

### A stable interface ([\#83](https://github.com/JUhalt/solomonR/issues/83))

The public interface is now settled. Former names keep working, with a
deprecation warning, through v1.x, when the arguments that follow a
former argument name are also named.

- **One name for each argument.**
  - [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    takes `y_post` and `y_pre` (formerly `y` and `pretest_score`), and
    [`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md)
    takes `y_post` (formerly `y`), as every other function does.
  - A fitted model is passed as `fit`:
    [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
    and
    [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
    formerly took `object`.
    [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
    takes `y_post` or `fit` (formerly `x`), and a fit passed by position
    still works.
  - [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)’s
    `combine_with_stouffer` is now `stouffer`, as in
    [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md).
- **One order for the planning functions.**
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  now takes `n`, `delta`, `sens`, `rho`, `sigma`, and `alpha` in that
  order, as
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  and
  [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  do. Formerly `rho` came before `sens`, and `alpha` came after `sims`
  and `stouffer`, so a call that passes these by position gets a warning
  that it was read in the new order.
- **A `data` argument.** Every function that takes data vectors also
  takes an optional data frame, `data`, whose columns can be named bare
  or as strings, for example
  `fit_solomon_glm(post, group, took_pretest, pre, data = mydata)`. With
  `data`, `covariates` can be a vector of column names.
- **One posttest plot.** New
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
  draws the four posttest means with t intervals in ggplot2, as the
  other plots do, and takes `conf_level`.
  [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  (base graphics) and
  [`plot_solomon_gg()`](https://juhalt.github.io/solomonR/reference/plot_solomon_gg.md)
  are deprecated.
- **Lifecycle stages.** Each function’s help page, and the reference
  index, shows a lifecycle badge (Henry & Wickham, 2026). In this
  release, the experimental functions are
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md),
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md),
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md),
  [`plot_tipping_point()`](https://juhalt.github.io/solomonR/reference/plot_tipping_point.md),
  and
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md),
  with the analysis of several treatments in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md);
  [`?solomonR`](https://juhalt.github.io/solomonR/reference/solomonR.md)
  gives the reasons.
- solomonR now imports lifecycle, which ggplot2 already imports.

### Examples for every exported function ([\#84](https://github.com/JUhalt/solomonR/issues/84), first part)

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md),
  [`p_to_z()`](https://juhalt.github.io/solomonR/reference/p_to_z.md),
  and
  [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  now have runnable examples on their help pages. Each runs in under 3
  seconds.
- The help page of
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  now documents its return value.

### Preparing for the CRAN checks ([\#84](https://github.com/JUhalt/solomonR/issues/84), second part)

- The package description gives its references in the form CRAN asks
  for: authors (year) with a link.
- References to van Engelenburg (1999) now give its ERIC record, which
  holds the full text.

### Coverage of the published methodology ([\#80](https://github.com/JUhalt/solomonR/issues/80))

- New article “Coverage of the Published Methodology” (References menu)
  maps every work on the Solomon design in the bibliography to what it
  contributes, where solomonR implements it, and its status. It also
  names the source read in a version other than the published one, Steyn
  (2009).
- `tools/check-references.R` now fails if a work on the Solomon design
  is in the bibliography without a coverage entry.
- Five more works on the design were read and added to the bibliography,
  the coverage article, and the history article:
  - Campbell (1957), the first to reject the inferred-pretest analysis
    and to recommend the 2 x 2 analysis of variance of the posttests and
    the t test for history and maturation (p. 303).
    [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
    and
    [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md)
    now credit him.
  - Entwisle (1961), on pretest effects that depend on participants’ sex
    and ability.
  - Bracht and Glass (1968), on pretest sensitization as a threat to
    external validity.
  - Solomon and Lessac (1968), on the design in developmental studies.
  - Lana’s (1969/2009) review, which found sensitization with pretests
    that involve learning but not with attitude pretests, at odds with
    Bracht and Glass (1968).
- New `lana1959` holds the posttest statistics of Lana’s (1959) attitude
  experiment, one of the first built on the Solomon design.
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  reproduces its published analysis of variance (treatment F = 5.36
  against the published 5.35), and a test checks it.
- The history article has new sections on Campbell (1957) and on the
  first experiments, and its timeline adds them.
- The bibliography notes that still said “planned” for work now done
  (MERIT, the 1990 exchange, the decision and history articles) are
  updated. Lana (1959) and McCarthy and Tucker (2002) are marked as not
  yet used.

### Teaching toolkit ([\#79](https://github.com/JUhalt/solomonR/issues/79))

- New
  [`simulate_solomon()`](https://juhalt.github.io/solomonR/reference/simulate_solomon.md)
  generates a randomized Solomon study with chosen treatment, pretest,
  and sensitization effects, and attaches the true value of every
  estimand. It uses the data-generating model of
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  (validated in [\#18](https://github.com/JUhalt/solomonR/issues/18)),
  with a pretesting main effect and a location added. With
  `solomon_example`’s settings and seed it reproduces `solomon_example`
  exactly, and a test checks this.
- New article “Teaching with solomonR” (Teach menu), with six lessons
  and exercises whose solutions can be revealed:
  - what each group contributes;
  - building in sensitization;
  - Solomon’s (1949) own analysis;
  - the error rate of the historical test sequence;
  - why a nonsignificant interaction is not evidence of absence;
  - what published studies can and cannot support.

### Solomon’s (1949) original analysis ([\#78](https://github.com/JUhalt/solomonR/issues/78))

- New
  [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md)
  reproduces the analysis Solomon (1949) proposed with the design. The
  unpretested groups get an inferred pretest mean, each group gets an
  improvement score, and the interaction is I = d1 - (d2 + d3) in the
  three-group design, or I = d1 - (d2 + d3 - d4) in the four-group
  design (pp. 141-147). It works from individual data or group means.
  Like Solomon, it reports point estimates without a test. It is labeled
  historical, with Campbell and Stanley’s (1963/1966, p. 25) verdict on
  gain-score analyses.
- The documentation shows that in the four-group design the inferred
  pretest cancels. I then equals the two-by-two posttest interaction
  contrast, less the pretest difference between the pretested groups.
- New `solomon1949` holds the group means of Solomon’s spelling
  experiment (Tables II and III, pp. 144-145). The function reproduces
  his published interactions, -2.2 and -3.1.
- The history article computes Solomon’s analysis, and its
  implementation table starts with it.

### Individual data from a published study ([\#54](https://github.com/JUhalt/solomonR/issues/54), second part)

- New `mai2020` holds the individual data of Mai et al. (2020), a
  randomized Solomon design with pretesting crossed with relapse
  prevention, goal setting, and a control condition. The authors
  published the data with the article under CC BY 4.0. The help page
  gives the license, the changes made, and the points where the article
  and the data disagree. `inst/COPYRIGHTS` and the `Copyright` field of
  `DESCRIPTION` record the copyright holders.
- The data reproduce the authors’ Table 4 ANOVAs, Table 5 history
  checks, and the first two ANCOVAs of Table 7. Tests check the Table 4
  values.
- The help page and the worked example thank the authors for making
  their data public and point readers to the published article.
- New article “Worked Example: A Published Solomon Study” carries the
  relapse-prevention comparison from checking the design to drafting the
  report. It reproduces the published tests with
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  and fits the recommended model with
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

### The site follows the research path ([\#56](https://github.com/JUhalt/solomonR/issues/56))

- The article menu now follows the path a researcher takes: Decide,
  Plan, Analyze, Report, and Synthesize. History and Validation evidence
  have their own menus, and every article sits in exactly one group. The
  function reference is grouped the same way, with the historical
  procedures in a separate group.
- The getting-started guide opens with the path and links each step’s
  article.
- New articles:
  - “Reporting a Solomon Study” shows what to report, including the
    MERIT measurement items, and how
    [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
    drafts it.
  - “Reanalysis and Synthesis” covers reanalysis from summary statistics
    and effect sizes for meta-analysis.
  - “How to Cite solomonR and the Methods It Implements” is generated
    from the package’s reference registry.
- Every article’s reference list links to the canonical bibliography.
- The historical-analysis vignette covers the 1995 flow, the alpha
  allocations, and what the replication found.

### Nonrandomized Solomon designs ([\#58](https://github.com/JUhalt/solomonR/issues/58))

- New
  [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
  compares the two pretested arms at pretest, from individual scores or
  from published summary statistics, with the mean difference, a pooled
  t test, and Hedges’s g with its noncentral-t confidence interval. The
  unpretested arms have no pretest, so their baseline cannot be checked;
  the printout says so.
- [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gains `design$assignment` (`"random"` or `"nonrandom"`). For
  nonrandomized designs, results speak of differences between groups
  rather than treatment effects, and the design statement names the
  threats that random assignment would otherwise control, following
  Edmonds and Kennedy (2017, pp. 7–8, 94). It adds that the unpretested
  arms have no baseline and, without random assignment, form a
  static-group comparison whose groups cannot be shown equivalent
  (Campbell & Stanley, 1963/1966, pp. 12, 25). Baseline comparisons are
  reported too.
- `elkarkri2025a` gains the pretest means and standard deviations of the
  two pretested classes (El Karkri et al., 2025a, Table 7, p. 10), which
  differed at pretest.
- The methods vignette has a new section on nonrandomized Solomon
  designs.

### Marginal contrasts for clustered fits ([\#64](https://github.com/JUhalt/solomonR/issues/64))

- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  now accepts logistic fits with `robust = "CR2"`; clustered count fits,
  which the study did not cover, are refused with a pointer to
  alternatives. Delta-method standard errors use the CR2 covariance
  (Bell & McCaffrey, 2002), and intervals and tests use the t
  distribution with Satterthwaite degrees of freedom for the linearized
  contrast (Pustejovsky & Tipton, 2018). Effects gain a `df` column, and
  degrees of freedom below 4 give the classed small-df warning (Tipton,
  2015). The bootstrap is refused for clustered fits, because it
  resamples participants rather than clusters.
- A simulation study under a protocol posted on
  [\#64](https://github.com/JUhalt/solomonR/issues/64) before any run
  (36 scenarios, 2,000 replications each) supports these intervals: they
  met the coverage and Type I tolerances for risk differences in 140 of
  144 scenario-contrasts and for odds ratios in 137 of 144, and were
  conservative for risk ratios with four clusters per cell or arm. A
  normal reference was too liberal (Type I error up to 0.12) and is not
  used. The new article “Clustered Designs: Validating Marginal Risk
  Contrasts” reports the study, and the Validation Evidence page
  includes it.
- For designs with pretesting assigned within clusters and strong
  clustering, the help page recommends a cluster-level analysis as an
  alternative for risk differences (Hayes & Moulton, 2017), as the
  protocol’s third decision rule requires.
- New `marginal_solomon(method = "cluster_summary")` for clustered
  binary fits. It compares the unweighted means of cluster-level
  proportions with t intervals that use separate variances and
  Satterthwaite degrees of freedom (Hayes & Moulton, 2017, pp. 211–215),
  as the pre-registered study’s comparator did. It works whether whole
  clusters were assigned to the four cells or pretesting was assigned
  within clusters. It warns below four clusters per arm (p. 128).

### Measurement invariance for latent models ([\#55](https://github.com/JUhalt/solomonR/issues/55), second part)

- New
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  tests measurement invariance of a set of indicators across the four
  Solomon groups: configural, metric, and scalar models in the sequence
  Vandenberg and Lance (2000) recommend. At each step it reports the
  chi-square difference test, scaled for robust estimators (Satorra &
  Bentler, 2001), and the change in CFI, RMSEA, and SRMR against the
  cutoffs of Chen (2007). It gives the decision under each criterion.
  The two criteria can disagree, so the function decides nothing for the
  user. A criterion whose statistic cannot be computed is reported as
  undetermined.
- [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  now runs
  [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
  on the POST indicators first. It warns (class
  `solomonR_invariance_warning`) when a criterion does not support
  scalar or partial scalar invariance, and it stores the result in
  `invariance`. It never refuses the contrasts.
  `check_invariance = FALSE` skips the check.
- The choice between refusing and warning comes from a simulation study
  whose decision rules were posted on
  [\#55](https://github.com/JUhalt/solomonR/issues/55) before any run:
  45 scenarios with 1,000 replications each, with 3, 4, or 6 indicators
  and 30, 60, or 120 per group. No criterion kept false rejections of
  invariance at or below .060. The scaled chi-square test falsely
  rejected at rates of .068 to .144, and Chen’s cutoffs at up to .400
  with 30 per group. The study also found which noninvariance matters. A
  pretest-induced intercept shift common to both pretested groups left
  the sensitization contrast unbiased, while a shift in one group biased
  it by 0.07 to 0.16 latent SD, and freeing that intercept removed the
  bias. New article “Latent Contrasts: Validating the Invariance Check”,
  and a new entry on the validation evidence page.
- New article “Structural Equation Models for Solomon Designs” covers
  observed and latent SEM, measurement invariance, partial invariance,
  and the invariance check.
- [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  gains `partial_post` and `partial_pre` for partial-invariance models
  (Byrne et al., 1989). The freed parameters must involve only a
  minority of the indicators (Vandenberg & Lance, 2000, p. 38), and at
  least two indicators must stay fully invariant.

### History, the 1995 flow, and the published error rates ([\#48](https://github.com/JUhalt/solomonR/issues/48), [\#50](https://github.com/JUhalt/solomonR/issues/50), [\#51](https://github.com/JUhalt/solomonR/issues/51))

- [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  and
  [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  gain `flow = "1995"`, the revision that removed Test D (Walton Braver
  & Braver, 1995, as cited in Sawilowsky, 1996, p. 2). The remaining
  tests follow the 1988 rule, as in Sawilowsky’s (1996) simulation of
  the revised sequence. The default, 1988, is unchanged.
- New `alpha_allocation` option for the 1995 flow: Sawilowsky’s (1996,
  Table 4) Methods 1 and 2, under Bradley’s conservative and liberal
  robustness criteria as he applied them, with the published test-wise
  levels. [`print()`](https://rdrr.io/r/base/print.html),
  [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md),
  and
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  show the levels used.
- Campbell and Stanley is now cited as the 1966 Rand McNally book, the
  edition whose page numbers the package gives, with the original 1963
  date (APA 7, republished work). The history/maturation check cites
  Campbell and Stanley (1963/1966, p. 25) and Solomon (1949,
  pp. 146–148) for its rationale, and the methods vignette’s description
  of their recommended analysis now follows their wording (p. 25).
- A simulation study under a protocol posted on
  [\#51](https://github.com/JUhalt/solomonR/issues/51) before any run
  replicated the published Type I error rates of the historical sequence
  (Sawilowsky et al., 1994; Sawilowsky, 1996), with 30 conditions and
  20,000 replications each.
  - Tests A to H agreed with the published rates for normal data.
  - Test I rejected far more often than published under both a
    one-tailed and a two-tailed criterion. A post hoc investigation
    reproduced the published rates only when the two-sided p-values of
    Tests E and H were converted to z as if one-tailed, which differs
    from Walton Braver and Braver’s definition.
  - As defined, with Test I judged two-tailed, the 1988 and 1995
    sequences falsely declare an effect 13.5% to 13.7% of the time (14%
    to 15% with a one-tailed Test I).
  - Sawilowsky’s allocations exceed their robustness limits (.056 to
    .081 with a two-tailed Test I). The help page of
    [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
    reports these results.
- **Test I is now judged by the two-tailed p of the combined z**,
  following Walton Braver and Braver’s worked example (1988, p. 153: z =
  2.05, p = .040). This follows the maintainer’s decision after
  [\#51](https://github.com/JUhalt/solomonR/issues/51) to keep to the
  literature.
  - What changes: the path and conclusion of
    [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
    when Test I is reached, and the Test I rates of
    [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md).
  - What is unchanged: the components are still the one-tailed p-values
    in the direction of the effect.
  - What is kept: the one-tailed value, as `p_one_tailed`.
    [`stouffer_solomon()`](https://juhalt.github.io/solomonR/reference/stouffer_solomon.md)
    gains `p_meta_two_tailed`.
- New articles:
  - “A History of the Solomon Design and Its Analysis”, from
    Solomon (1949) to the MERIT recommendations
    ([\#50](https://github.com/JUhalt/solomonR/issues/50));
  - “Should I Use a Solomon Design?”, which comes first in the site’s
    article menu and adapts the MERIT decision flow chart (French et
    al., 2021b) under its CC BY 4.0 license
    ([\#48](https://github.com/JUhalt/solomonR/issues/48));
  - “Historical Tests: Replicating the Published Error Rates”
    ([\#51](https://github.com/JUhalt/solomonR/issues/51)), which also
    joins the Validation Evidence page.

### Published data sets ([\#54](https://github.com/JUhalt/solomonR/issues/54), first part)

- New data sets `elkarkri2025a` and `kvalem1996` hold the published
  Solomon results of El Karkri et al. (2025a; posttest statistics of
  four intact classes) and Kvalem et al. (1996; condom use in a
  class-randomized trial), with their sources, designs, and caveats on
  the help pages. Tests reproduce the published ANOVA and chi-square
  results from them.

### Reporting ([\#52](https://github.com/JUhalt/solomonR/issues/52))

- New
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  turns a fitted Solomon analysis into APA 7 results sentences, a design
  statement, and the APA 7 references for exactly the methods and
  options the analysis used (for example, CR2 standard errors, the 1990
  decision flow, or cluster-level permutation). It supports the fits of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
  [`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md),
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  in plain text or Markdown.
- The design statement follows the MERIT recommendations (French et al.,
  2021b): group sizes, attrition by group, whether the sensitization
  analysis was pre-specified (supplied, never inferred), and the
  measurement procedure in each group.
- Every registered reference matches the canonical bibliography, which
  `tools/check-references.R` now also checks, and a test fails if an
  exported analysis function has no registered references.

### SEM fit measures ([\#55](https://github.com/JUhalt/solomonR/issues/55), first part)

- [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  no longer request global fit indices for saturated models (df = 0),
  where they are not diagnostic. This removes the lavaan warnings about
  robust CFI and RMSEA that the four-group mean-structure model
  produced; such fits report `df = 0` and missing indices, and print
  that global fit is not diagnostic.

### Planning article ([\#49](https://github.com/JUhalt/solomonR/issues/49))

- New article “Planning a Solomon Study”: how to choose sample sizes
  with
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md),
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md),
  and
  [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md),
  with planning values from the meta-analysis of Willson and
  Putnam (1982) and the caution of McCambridge et al. (2011). It shows
  why sensitization needs about four times the sample of the average
  treatment effect, how the pretest-posttest correlation and the
  allocation change the plan, and when to plan by simulation.

### Reanalysis from summary statistics and effect sizes ([\#53](https://github.com/JUhalt/solomonR/issues/53))

- New
  [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
  reanalyzes a published Solomon study from the posttest n, mean, and SD
  of the four groups: the two-way ANOVA with Type III sums of squares,
  Tests A-D, the pretest main effect, and the simple effects, with
  confidence intervals. It reproduces the F tests of El Karkri et
  al. (2025a) from their Table 8 within rounding.
- New
  [`solomon_effect_sizes()`](https://juhalt.github.io/solomonR/reference/solomon_effect_sizes.md)
  returns effect sizes for meta-analysis in `yi`/`vi` form:
  Morris’s (2008) d_ppc2 for the pretested pair, with its Eq. 25
  variance, and Hedges’s g for the unpretested pair. The Eq. 25 variance
  reproduces all 54 theoretical values in Morris’s Tables 2 and 3, and
  the help page states its underestimation when treatment inflates
  posttest variance.

### Versioned historical decision flows ([\#50](https://github.com/JUhalt/solomonR/issues/50), first part)

- [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  and
  [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  gain `flow`. `"1988"`, the default, keeps the original sequence of
  Walton Braver and Braver
  1988. and leaves existing results unchanged; `"1990"` follows the
        authors’ amendment (Braver & Walton Braver, 1990), in which
        every test through Test I is run once Tests A and D are
        nonsignificant and Test I is regarded as the most definitive.
- [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  returns a history/maturation check (`history`): the unpretested
  control posttest (O6) compared with the pretests of the pretested
  groups (O1, O3) by independent-samples t tests, as Mai et al.
  2020. report. It is printed as a historical check.
- The decision rules are now a separate internal function with a test
  for each published rule.

### Negative-binomial option for counts ([\#62](https://github.com/JUhalt/solomonR/issues/62))

- `fit_solomon_glm(family = "negative_binomial")` fits the NB2 model by
  maximum likelihood with
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) (Venables
  & Ripley, 2002), with the same Solomon model and exposure offsets as
  the Poisson fit and HC3 standard errors by default (Cameron & Trivedi,
  2013). It returns and prints the estimated theta, and gives a classed
  warning (`solomonR_theta_boundary_warning`) when theta does not
  converge because the counts show little overdispersion.
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  accepts these fits. MASS is a new import.
- The simulation study registered on
  [\#62](https://github.com/JUhalt/solomonR/issues/62) reused the
  datasets of [\#44](https://github.com/JUhalt/solomonR/issues/44). The
  NB2 fit met the coverage and Type I tolerances in 85% of overdispersed
  contrasts with 50 or 100 participants per cell, against 82% for robust
  Poisson, short of the 90% fixed in advance for recommending it; robust
  Poisson remains the recommendation. Model-based NB2 standard errors
  should not be used. The count article reports the study.

### Cluster-level randomization inference ([\#19](https://github.com/JUhalt/solomonR/issues/19))

- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  now accepts clustered fits and permutes whole clusters. It supports
  clusters assigned to the four Solomon conditions (permuted within
  pretest conditions) and treatment by cluster with pretesting within
  clusters (permuted across clusters); designs that assign treatment
  within clusters are refused. The statistic uses covariate-adjusted
  cluster-level summaries (Gail et al., 1996; Hayes & Moulton, 2017),
  and every allocation is enumerated, with an exact p-value, when there
  are at most `reps`.
- New `statistic` argument: `"studentized"` (default) or `"difference"`.
  Results report the estimate, the level permuted, whether the p-value
  is exact, and the numbers of treated and control clusters.
- A classed warning (`solomonR_unbalanced_clusters_warning`) is given
  when treated and control clusters differ in number.
- New article “Clustered Designs: Validating Cluster-Level Randomization
  Inference” reports the simulation study registered on
  [\#19](https://github.com/JUhalt/solomonR/issues/19) (96 scenarios,
  2,000 replications each), and the “Validation Evidence” tables include
  it. The permutation tests were exact under the sharp null hypothesis.
  With unequal numbers of clusters and more variable treated clusters,
  the studentized statistic’s Type I error reached 0.08 and the raw
  difference’s 0.16. CR2 tests exceeded the nominal level with four
  clusters per arm, so the permutation test is recommended for designs
  with few clusters.
- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  pointed clustered designs to
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md);
  [\#64](https://github.com/JUhalt/solomonR/issues/64), below, added
  marginal contrasts for clustered binary fits.

### Count outcomes ([\#44](https://github.com/JUhalt/solomonR/issues/44))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gains `exposure`, a log offset for counts observed over different
  times or exposures (log-link families only), and returns the Pearson
  dispersion statistic for binomial and Poisson fits.
- [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  accepts Poisson fits: the Solomon contrasts as rate differences and
  rate ratios per unit of exposure, standardized over each pretest
  condition, with delta-method intervals from the robust covariance
  (Cameron & Trivedi, 2013).
- New article “Count Outcomes: Validating Poisson Fits and
  marginal_solomon()” reports the simulation study registered on
  [\#44](https://github.com/JUhalt/solomonR/issues/44) (96 scenarios,
  2,000 replications each). Robust (HC3) inference is valid for Poisson
  and mildly overdispersed counts and somewhat anticonservative with
  strong overdispersion and 20 to 50 participants per cell; model-based
  standard errors fail under overdispersion.

### Binary outcomes ([\#43](https://github.com/JUhalt/solomonR/issues/43))

- New
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  estimates the Solomon contrasts for binary outcomes as risk
  differences, risk ratios, or odds ratios from marginal (standardized)
  risks, following Daniel et al. (2021) and Localio et al. (2007).
  Intervals come from a bootstrap that resamples within the four Solomon
  cells, or from the delta method.
- New
  [`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md)
  reproduces the historical categorical analysis of El Karkri et
  al. (2025b), with a caution that its rule compares significance, not
  effects.
- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now warns (`solomonR_noncollapsible_warning`) when a noncollapsible
  link such as the logit is combined with `y_pre`: its Pretest x
  Treatment contrast then compares a conditional with a marginal effect
  and is nonzero without sensitization.
- New article “Binary Outcomes: Validating marginal_solomon()” reports
  the simulation study registered on
  [\#43](https://github.com/JUhalt/solomonR/issues/43) (48 scenarios,
  2,000 replications each), and the “Validation Evidence” tables include
  it. Risk differences are validated across the supported range; risk
  ratios and odds ratios are conservative with 20 to 50 participants per
  cell.

### Clustered designs ([\#46](https://github.com/JUhalt/solomonR/issues/46))

- [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  gains a `cluster` argument. It reports the number of clusters and
  cluster sizes in each cell, and whether treatment and pretesting were
  assigned to whole clusters or within them. A cell made up of a single
  cluster is an error, because cluster and condition are then completely
  confounded, as when each Solomon condition is one intact class.
- `fit_solomon_glm(robust = "CR2")` refuses such designs with a classed
  error (`solomonR_confounded_clusters`) instead of reporting
  cluster-robust standard errors that cannot be estimated.
- When whole clusters are randomized, a cell with two or three clusters
  is a warning, following the rule of thumb that four clusters per arm
  is an absolute minimum (Hayes & Moulton, 2017, p. 128).
- CR2 fits give a classed warning (`solomonR_small_df_warning`) when a
  Solomon contrast has Satterthwaite degrees of freedom below 4, where
  Tipton
  2015. advises that p-values not be trusted.

### Sensitization figure for maximum-likelihood fits ([\#47](https://github.com/JUhalt/solomonR/issues/47))

- [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  now accepts
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  fits. Intervals for the adjusted cell means use the fit’s own
  inference: the normal reference under the default Wald inference, or
  Welch-Satterthwaite t under `inference = "satterthwaite"`.
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  now stores what those intervals need; its estimates, standard errors,
  and intervals are unchanged.
- The figure’s caption now puts the adjustment and the interval method
  on separate lines, so it is no longer cut off at common figure widths.

### Attribution ([\#42](https://github.com/JUhalt/solomonR/issues/42))

- Every reference is now in APA Style (7th ed.) with its DOI, verified
  against Crossref, and a new “References and the Solomon Literature”
  article is the package’s canonical reference list. It adds the Solomon
  literature the package draws on or plans to, each with a note on its
  contribution.
- Corrected the attribution of the 1988 meta-analytic procedure (Test I)
  to Walton Braver and Braver (1988), as the authors cite their own
  article. Earlier documentation and output wrote “Braver & Braver
  (1988)” and “Braver, M. W.”. Printed labels change accordingly,
  including the `test` column of
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  and the committed validation tables; no numeric result changes.
- The roadmap and README now link each planned item to its issue, with a
  new v0.7.0 milestone for longitudinal and quasi-experimental designs.

### Validation evidence

- The “Validation Evidence” article and its shared tables now include a
  re-simulation check of
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  ([\#24](https://github.com/JUhalt/solomonR/issues/24)). Fifty-six
  analytically planned designs were re-simulated with the package’s GLM
  test, with no failed fits. From 30 participants per cell, 37 of 39
  plans reached the 80% target within 0.02, and the two exceptions were
  above it. A new article, “Checking plan_solomon()”, reports every
  plan.

## solomonR 0.4.0

### Validation evidence in one format ([\#11](https://github.com/JUhalt/solomonR/issues/11))

- New article “Validation Evidence” gathers the package’s simulation
  studies in one place, with each study’s protocol, scenarios,
  replications, methods, failed fits, and results against its
  pre-registered tolerances.
- Two shared tables, rebuilt by a committed script from each study’s
  results, can be downloaded from the repository. `studies.csv` has one
  row per study and `benchmarks.csv` has one row per scenario, method,
  estimand, and performance measure, with Monte Carlo standard errors.
  Failed fits are counted separately, and measures a method cannot have
  are listed with a reason rather than omitted.

### Power curves ([\#30](https://github.com/JUhalt/solomonR/issues/30))

- New
  [`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
  draws power against the size of the smallest cell for each Solomon
  estimand, with the target power marked and the design
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  returns for that target. Curves use the validated normal-theory power
  by default; `method = "simulation"` uses the package’s GLM test
  through
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  and shows two-MCSE bands. One of `delta`, `sens`, or `rho` may vary
  across curves.

### Design, change, and historical-path figures ([\#25](https://github.com/JUhalt/solomonR/issues/25), [\#28](https://github.com/JUhalt/solomonR/issues/28), [\#29](https://github.com/JUhalt/solomonR/issues/29))

- New
  [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
  draws the four-group design in Campbell and Stanley’s (1963) notation.
  Without data it gives the teaching schematic; with data or a GLM fit
  it labels each group with its size and posttest mean and flags empty
  or sparse groups, using the rule in
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md).
- New
  [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
  shows pretest-to-posttest change for the pretested groups, with t
  intervals, beside posttest means for the unpretested groups, which are
  labeled as unpretested by design. Pretested participants with
  incidentally missing pretests are excluded from the trajectories and
  counted in the caption, never imputed.
- New
  [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
  draws the historical Tests A-I sequence as a decision tree. Given a
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  result, it highlights the path taken with each test’s p-value. Every
  version carries the caution that the conditional sequence inflates
  Type I error (Sawilowsky et al., 1994).

### Pretest sensitization figure ([\#26](https://github.com/JUhalt/solomonR/issues/26))

- New
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  draws the Pretest x Treatment interaction as model-adjusted group
  means with confidence intervals. Pretested groups are evaluated at the
  mean pretest among pretested participants and unpretested groups
  without a pretest, so the difference of differences among the plotted
  means equals the fitted sensitization contrast exactly. Observed means
  are overlaid for comparison.
- Its intervals use the fit’s own covariance matrix and reference
  distribution, the subtitle reports the fitted contrast, and optional
  bounds add the outcome of
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).
- [`plot_solomon()`](https://juhalt.github.io/solomonR/reference/plot_solomon.md)
  and
  [`plot_solomon_gg()`](https://juhalt.github.io/solomonR/reference/plot_solomon_gg.md)
  now use t intervals with n - 1 degrees of freedom for cell means
  instead of the normal quantile, which was too narrow with small cells.

### Forest plot of the Solomon contrasts ([\#27](https://github.com/JUhalt/solomonR/issues/27))

- New
  [`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
  draws the four Solomon contrasts with their confidence intervals from
  a fit by
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  or
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md).
  Estimates and intervals are taken unchanged from the fitted object,
  and the caption states the confidence level, the inference used, and
  the reference distribution.
- Contrasts a model does not estimate are named in the caption rather
  than drawn as zero, and optional equivalence bounds are shaded on the
  sensitization row, matching
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).

### Sample-size planning ([\#24](https://github.com/JUhalt/solomonR/issues/24))

- New
  [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
  finds the smallest Solomon design, at a chosen allocation across the
  four cells, whose power for each estimand reaches a target. Analytic
  planning uses the normal-theory benchmarks validated in
  [\#18](https://github.com/JUhalt/solomonR/issues/18) and returns the
  exact minimum. `method = "simulation"` plans for the package’s own GLM
  test through
  [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md),
  which matters with small cells, where HC3 standard errors are
  conservative.
- The help page shows that the sensitization contrast always has four
  times the sampling variance of the average treatment effect, so
  detecting sensitization as large as the average effect needs about
  four times as many participants.

### Power simulation rebuilt and validated ([\#18](https://github.com/JUhalt/solomonR/issues/18))

- [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  is rebuilt. It reports the rejection rate of each Solomon test with
  its Monte Carlo standard error, names the estimand, the test, and the
  true effect behind every row, and gains `alpha` and `seed` arguments.
  The global random number state is restored after use.
- The simulator draws a latent baseline that only pretested participants
  observe, so structural pretest absence is part of the design, and
  `sigma` applies to every cell.
- The experimental warning is removed. A pre-specified simulation study
  of 126 scenarios and 315,000 replications, with the protocol and its
  amendment posted on
  [\#18](https://github.com/JUhalt/solomonR/issues/18) before any
  results were examined, found exact agreement with the analytic
  benchmark for the 2x2 ANOVA interaction, nominal size for Test I under
  the complete null, exact scale invariance, and no fit failures.
- Rejection rates from the unified GLM are conservative with small
  cells, following the HC3 standard errors used by default: Type I error
  averaged 0.041 with 10 participants per cell and 0.049 with 100. The
  help page and the new article “Validating power_solomon()” report the
  findings.
- Test I rows report `NA` rather than zero power when
  `stouffer = FALSE`.

## solomonR 0.3.0

### Inference corrections

- `fit_solomon_glm(robust = "CR2")` now uses Satterthwaite degrees of
  freedom for coefficient and contrast tests (Pustejovsky & Tipton,
  2018), matching clubSandwich. The previous normal-reference CR2 tests
  over-rejected with few clusters
  ([\#14](https://github.com/JUhalt/solomonR/issues/14)). Coefficient
  and contrast tables gain a `df` column (`Inf` for normal-reference
  tests).
- `fit_solomon_glm(robust = "CR2")` no longer fails when outcomes are
  missing; the clustering variable is aligned with the rows used by the
  model ([\#14](https://github.com/JUhalt/solomonR/issues/14)).
- [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  refuses fits that include a clustering variable, because permuting
  individuals is not a valid randomization test when treatment was
  assigned to clusters
  ([\#15](https://github.com/JUhalt/solomonR/issues/15)). Cluster-level
  randomization inference is planned
  ([\#19](https://github.com/JUhalt/solomonR/issues/19)).
- [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  fixes a reference latent mean (U0; P0 in the latent ANCOVA) so the
  latent mean structure is identified. Solomon contrasts are unchanged;
  model degrees of freedom and fit indices are now correct
  ([\#16](https://github.com/JUhalt/solomonR/issues/16)).

### Confidence intervals and reference distributions ([\#8](https://github.com/JUhalt/solomonR/issues/8))

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  now defaults to `robust = "HC3"`, following Long & Ervin
  2000. and Hayes & Cai (2007).
- Tests and intervals share one reference distribution: t with residual
  degrees of freedom for Gaussian GLMs (conventional and HC3), the
  normal distribution for binomial and Poisson models, and Satterthwaite
  t for CR2.
- Effect summaries from
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
  (Tests A-H),
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  and
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
  gain `conf.low` and `conf.high` columns and a `conf_level` argument.
  ML and SEM intervals are large-sample Wald intervals.
- The Wald partial R-squared has a noncentral F confidence interval for
  conventional Gaussian fits (Steiger, 2004); none is reported under
  robust covariance.
- The Groups 3-4 Hedges’ g interval now uses the noncentral t method
  (Cumming & Finch, 2001; Kelley, 2007) instead of a normal
  approximation.
- Printed output shows each interval with its confidence level.

### Teaching data and getting-started guide ([\#17](https://github.com/JUhalt/solomonR/issues/17), [\#21](https://github.com/JUhalt/solomonR/issues/21))

- New `solomon_example` data set: a simulated Solomon four-group study
  with 30 participants per group, generated by a documented script with
  a seed and parameters fixed in advance, so users can compare estimates
  with known true effects. It is now the example in the README, help
  pages, and vignettes.
- `solomon_demo` is kept as a second example. Its documentation now
  describes the negative pretest-posttest correlation and chance pretest
  imbalance that make unadjusted, ANCOVA, and gain-score estimates
  disagree.
- New article
  [`vignette("getting-started")`](https://juhalt.github.io/solomonR/articles/getting-started.md)
  follows `solomon_example` from design checks through the historical
  workflow, the recommended analysis, an equivalence test for
  sensitization, and a method comparison to a reporting example, with an
  annotated reading list.

### Small-sample inference for maximum likelihood ([\#22](https://github.com/JUhalt/solomonR/issues/22))

- [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  gains `inference = c("wald", "satterthwaite")`. The default keeps van
  Engelenburg’s (1999) Wald inference. The small-sample option keeps the
  maximum-likelihood point estimates but uses unbiased residual
  variances within each pretest condition, t tests within a condition,
  and Welch-Satterthwaite degrees of freedom for contrasts that combine
  conditions (Satterthwaite, 1946; Welch, 1947). Coefficient and effect
  tables gain a `df` column.
- When the smallest cell has fewer than 40 participants and `inference`
  is not supplied,
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  warns with class `solomonR_small_sample_warning`, and printed output
  notes the small cells. Supplying `inference = "wald"` keeps the
  default without the warning.
- [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  reports both inference options for maximum likelihood.

### Maximum-likelihood validation ([\#10](https://github.com/JUhalt/solomonR/issues/10), [\#22](https://github.com/JUhalt/solomonR/issues/22))

- A pre-specified simulation study (Morris, White & Crowther, 2019),
  extended for [\#22](https://github.com/JUhalt/solomonR/issues/22) to
  84 scenarios with 2,000 replications each, validated estimand recovery
  by
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).
  Its default Wald intervals were too narrow in small samples (mean
  coverage 0.893 with 6 participants per cell and 0.936 with 20;
  sensitization Type I error 0.099 with 6 per cell). The small-sample
  option was calibrated at every cell size studied (mean coverage 0.949
  to 0.950; Type I error 0.050 to 0.053). The unified GLM with HC3 was
  conservative at 10 or fewer per cell and close to nominal from 20.
- The warning threshold of 40 participants per cell comes from a rule
  posted on [\#22](https://github.com/JUhalt/solomonR/issues/22) before
  the extended results were examined.
- Results, script, and scenario definitions are in the article
  “Validating fit_solomon_ml()”, and the help pages report the findings.

### Method guide ([\#9](https://github.com/JUhalt/solomonR/issues/9))

- New article
  [`vignette("solomon-methods")`](https://juhalt.github.io/solomonR/articles/solomon-methods.md)
  labels each analysis as a historical procedure, contemporary
  recommendation, published Solomon proposal, or solomonR extension, and
  states its estimand, assumptions, limitations, and sources. Historical
  claims were checked against the sources, including Campbell and
  Stanley (1963), Braver and Braver (1988), and Sawilowsky et
  al. (1994).

### Method comparison ([\#7](https://github.com/JUhalt/solomonR/issues/7))

- New
  [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
  fits the unified GLM, maximum likelihood, classic Tests A-F and H, and
  SEM to the same data and aligns their estimates of the four Solomon
  contrasts with each method’s pretest adjustment, variance assumption,
  reference distribution, and interval. Analyses that do not estimate a
  raw-scale contrast (permutation tests, Test I, latent SEM, Hedges’ g)
  are listed separately with the reason (Lin, 2013; Lundberg et al.,
  2021).

### Sensitization equivalence testing ([\#4](https://github.com/JUhalt/solomonR/issues/4))

- New
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
  performs a two one-sided tests (TOST) equivalence test for a Solomon
  contrast, by default the Pretest x Treatment sensitization contrast
  (Schuirmann, 1987; Lakens, 2017). It uses the fitted model’s reference
  distribution, reports both one-sided tests, the 1 - 2 alpha interval,
  and the test against zero, and classifies the result as equivalent,
  trivially small, different, or inconclusive. Bounds have no default
  and are documented as a prespecified smallest effect size of interest.

### Design validation and missingness ([\#5](https://github.com/JUhalt/solomonR/issues/5), [\#6](https://github.com/JUhalt/solomonR/issues/6))

- New
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
  checks input lengths, 0/1 coding, the presence of all four cells, and
  observed outcomes per cell, and returns every problem as an error,
  warning, or note instead of stopping at the first.
- New
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  separates structurally absent pretests in the unpretested groups from
  incidental pretest and posttest missingness, unexpected pretest
  scores, and unassigned participants. It reports counts by cell and
  cited guidance for each category (Solomon, 1949; Rubin, 1976; Graham
  et al., 2006; White & Thompson, 2005; Groenwold et al., 2012; Little &
  Rubin, 2019).

### Safeguards

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md),
  and
  [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md)
  require `treat` and `pretested` to be coded 0/1 (or logical) and
  inputs to have equal lengths, instead of returning empty or rescaled
  results ([\#5](https://github.com/JUhalt/solomonR/issues/5)).
- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  warns when pretested participants are missing pretest scores (they are
  excluded, not imputed) and when pretest scores are supplied for
  unpretested participants
  ([\#5](https://github.com/JUhalt/solomonR/issues/5),
  [\#6](https://github.com/JUhalt/solomonR/issues/6)).
- [`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
  now warns that it is experimental. Interim fixes: `sigma` applies to
  every cell, the Stouffer arm uses the historical one-tailed direction,
  disabled metrics are `NA`, and `delta` is documented as the effect
  among unpretested participants. A validated rebuild is planned
  ([\#18](https://github.com/JUhalt/solomonR/issues/18)).
- `perm_solomon(seed = )` restores the global random-number state on
  exit.

### Output and documentation

- Printed GLM results name the covariance estimator and reference
  distribution. The summary no longer labels conventional standard
  errors as robust, and [`print()`](https://rdrr.io/r/base/print.html)
  returns the fitted object invisibly.
- [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md)
  reports the same corrected p-value as
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md).
- [`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md)
  presents its results as descriptive diagnostics rather than gates for
  choosing an analysis, and uses complete pretested cases for the
  slope-homogeneity test.
- Help pages now cite the methodological sources for each procedure
  ([\#9](https://github.com/JUhalt/solomonR/issues/9)).
- Test I is labeled as the Braver & Braver (1988) Stouffer combination
  in output and help pages, and its result gains a `procedure` column.
- `inst/CITATION` uses
  [`bibentry()`](https://rdrr.io/r/utils/bibentry.html).
- Removed the unused internal `spr2_ci()`, which relied on an invalid
  interval transformation, and duplicated print helpers.

### Development

- Set the v0.3.0 scope around graduate students and applied researchers
  and added v0.4.0, v0.5.0, v0.6.0, and v1.0.0 milestones that mirror
  the roadmap.

- solomonR 0.3.0 and later is licensed under GNU GPL version 3 only
  (GPL-3). Version 0.2.0 and earlier retain their original MIT terms and
  notices.

- Aligned development citation metadata, license pages, and
  roadmap/issue links.

- Distinguished completed implementation, deferred work, and research
  proposals in the roadmap without changing analytical behavior.

- Formatted `LICENSE.md` as markdown so the pkgdown license page has a
  title and readable headings; the license wording is unchanged.

- Added `Language: en-US` and a spelling word list (`inst/WORDLIST`) so
  documentation spell checks report only genuine errors.

- Began development toward solomonR 0.3.0.

- Added R-universe distribution and stable-release installation
  instructions.

- Reconciled the development roadmap with functionality delivered in
  v0.2.0.

## solomonR 0.2.0

### Historical Solomon workflow

- Added the full historical Tests A-I workflow in
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md).
- Added Tests B and C for treatment simple effects.
- Added Test D as the equal-weighted treatment effect across pretest
  conditions.
- Added ANCOVA, gain-score, repeated-measures, and posttest-only
  historical analyses.
- Added historical decision-path reporting with `[PATH]` markers.
- Added directional Stouffer Test I for historical teaching and
  replication.
- Added explicit cautions regarding later Type I error critiques of
  conditional Solomon testing procedures.

### Modern observed-variable analysis

- Expanded
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  as the primary unified Solomon analysis.
- Corrected the equal-weighted average treatment effect to
  `treat + 0.5 * treat:pretested`.
- Added Solomon-specific contrasts for:
  - average treatment effect,
  - pretest-by-treatment sensitization,
  - treatment effect among pretested participants,
  - treatment effect among unpretested participants.
- Preserved all four Solomon groups when pretest scores are structurally
  absent in the unpretested groups.
- Added HC3 heteroskedasticity-robust covariance estimation.
- Added CR2 cluster-robust covariance estimation.
- Added Wald-based partial R-squared reporting for Gaussian models.

### Randomization inference

- Rebuilt
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  as a stratified treatment-label permutation test.
- Treatment labels are permuted within pretest-assignment strata.
- Added HC3-studentized permutation statistics.
- Added finite Monte Carlo p-value correction.
- Added concise printing for permutation objects.
- Added permutation-distribution plotting with
  [`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md).

### Maximum likelihood

- Added
  [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
  for full-information maximum-likelihood analysis.
- Structural absence of pretest scores in the unpretested groups is
  handled as part of the Solomon design rather than as ordinary missing
  baseline data.
- Added Solomon-specific ATE, sensitization, and simple treatment
  effects.
- Added automated validation against corresponding component
  regressions.

### Structural equation models

- Added observed-variable Solomon SEM with
  [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md).
- Added an ANCOVA-style SEM pathway for the pretested groups.
- Added latent-variable Solomon SEM with
  [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md).
- Added measurement-invariance controls for latent outcomes.
- Latent Solomon mean contrasts now require scalar measurement
  invariance.
- Added explicit model-convergence checks.
- Clarified that global fit indices are not diagnostic for the saturated
  four-group observed mean model.

### Diagnostics and effect sizes

- Added Brown-Forsythe variance checks.
- Added cell-level normality summaries.
- Added ANCOVA slope-homogeneity diagnostics.
- Added Hedges’ g for the posttest-only comparison.
- Corrected and clarified Wald-based partial R-squared reporting.

### Documentation and reliability

- Expanded automated tests for historical, GLM, permutation, ML, SEM,
  printing, and plotting workflows.
- Added known-estimand tests for Solomon contrasts.
- Rebuilt the classic and modern analysis vignettes.
- Expanded the package README with installation, method-selection, and
  interpretation guidance.
- Added APA-oriented rounding and concise public-facing output.
- Package checks pass with zero errors, warnings, or notes.
