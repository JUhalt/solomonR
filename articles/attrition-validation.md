# Attrition by Treatment Arm: Validating the Report of Pretest x Treatment

In the Solomon four-group design, `Pretest x Treatment` asks whether
taking a pretest changes the treatment’s effect. When the treatment
changes *who* drops out before the posttest, that test can be wrong.
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
and
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
therefore report it twice, adjusted for the pretest and unadjusted. (For
a logistic fit, only
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
does.) This article reports the simulation study of those reports. The
aims, data, methods, rules, and expected results were posted on [issue
\#143](https://github.com/JUhalt/solomonR/issues/143#issuecomment-7054236914)
before any run, following the ADEMP structure of Morris et al. (2019),
with two amendments, also before the run. The study has 5,000
replications in each of 50 scenarios and judges the package at commit
8c3e6e6.

## The question

**Two tests.** The *adjusted* test comes from the model with the pretest
(`y_pre`). The *unadjusted* test is the 2 x 2 comparison of the
posttests, from the same model without the pretest. Both analyze the
same participants, those with a posttest.

**Why they can differ.** The adjustment can repair selective loss in the
pretested groups, whose baseline is known. It cannot repair it in the
unpretested groups, whose baseline is not. So each test needs its own
premise (the [decision
record](https://github.com/JUhalt/solomonR/issues/143#issuecomment-7054235150)
derives both):

- **Premise U, for the adjusted test:** the unpretested groups’
  completers are balanced on baseline between treatment and control. The
  adjusted test also needs loss in the pretested groups to depend on
  nothing beyond the pretest and the arm.
- **Premise A, for the unadjusted test:** within each arm, the pretested
  and the unpretested groups lose the same *kinds* of participants. What
  drives the loss does not matter, and the arms may differ.

**The predicted bias, I.** If premise A holds, the adjusted test is off
by I = −b(s_(T) − s_(C)). Here b is the slope of the posttest on the
pretest, and s_(T) and s_(C) say how far the completers’ mean pretest
lies from that of everyone pretested, in the treated and in the control
arm. The package prints an estimate of I in outcome units and in units
of the SD of the posttest. It stores two 95% intervals for it:

- **I-fixed** treats b as known. The version studied printed this one.
- **I-delta** adds the sampling variance of b (delta method).

The study asks whether each test is right where its premise holds,
whether the adjusted test is off by I where only premise A holds, and
which interval for I, if either, the package should print.

## Summary

- **The predictions held.** None of the 526 tests of bias found an
  estimate that differs from its predicted value by more than chance
  explains, and none of the 274 tests of the level found a rejection
  rate that exceeds .05 by more than chance explains. No fit failed.
- **Which test is right depends on who drops out.**
  - *The arms lose different kinds of participants, alike in the
    pretested and the unpretested groups:* the unadjusted test is right.
    The adjusted one was off by 0.08 to 0.57 SD in the scenarios with
    continuous outcomes and one posttest. It rejected a true null
    hypothesis at rates of .054 to .985 instead of .05.
  - *Only the pretested control group loses selectively:* the adjusted
    test is right, and the unadjusted one was off by −0.29 to −0.17 SD.
  - *Every group loses the same kinds of participants:* both are right,
    and the adjusted one has more power.
- **The data cannot show which situation holds,** because nobody knows
  the baseline of the unpretested participants who left. The primary
  test has to be chosen before the data are seen.
- **Neither interval for I passed.** I-fixed covered I too rarely in 26
  of 48 tests, 9 of them by a *material* margin (I-fixed was shown to
  miss I in more than 7.5% of data sets, not only in more than 5%), with
  coverage down to .792 instead of .95. I-delta did so in 5 of 48, never
  by a material margin, with coverage down to .913. By the rule posted
  in advance,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  print I without an interval since version 0.9.0. The version studied
  printed it with I-fixed.
- **An estimate of I that looks large can be chance.** Where the loss
  did not differ between the arms, so that I was 0, its estimate still
  reached 0.05 SD, in either direction, in 59% of data sets with 50
  participants per group and in 30% with 200.
- **Neither analysis repairs `Treatment | unpretested`** when the arms
  lose different kinds of participants.

## Verdicts and decisions

The rules were fixed before the run. Each allows for simulation error: a
claim fails only when it misses by more than chance explains, by a test
at 5.58 × 10⁻⁵ (.05 divided by the 896 tests of the three rules). A
*departure* is such a miss. It is *material* when the same kind of test
also shows that it is larger than a margin set in advance
([Design](#design)).

| Rule | What it tests | Tests | Departures | Of them material |
|:---|:---|---:|---:|---:|
| B, bias | Is each estimate at its predicted value? | 526 | 0 | 0 |
| L, level | Does a test reject a true null hypothesis in at most 5% of data sets? | 274 | 0 | 0 |
| C, coverage | Does I-fixed contain I in at least 95% of data sets? | 48 | 26 | 9 |
| C, coverage | The same for I-delta | 48 | 5 | 0 |
| D7, failed fits | Do more than 1% of a method’s fits in a scenario fail? (Material: more than 5%.) | 100 | 0 | 0 |

Verdicts by rule. All departures concern the intervals of the predicted
bias I. {.table}

The rules lead to these decisions, read from the run’s own table:

| Rule | What it decides | Outcome |
|:---|:---|:---|
| D1 | A material departure from an exact prediction, or a failed check against the package, would be a defect that holds back version 1.0 | Not triggered |
| D2 | Departures that are not material are documented, with their conditions and values ([table](#the-intervals-for-i)) | **Documented limitations: 22 tests** |
| D3 | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md): a material departure of I would remove from the print the sentence that the adjusted test is off by I | Not triggered |
| D3 | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md): the same | Not triggered |
| D4 | Loss by an attribute that the pretest measures with error (M6): a material departure would take the entry out of the help | Not triggered |
| D4 | Loss by the posttest (M7): the same | Not triggered |
| D4 | Two posttest occasions (part C): the same | Not triggered |
| D5 | A material excess of rejections would end the claim that a test keeps its level there | Not triggered |
| D5 | The same for the unadjusted test where premise A holds: the analysis plan’s advice would be reconsidered | Not triggered |
| D6 | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md): which interval for I the print gives | **The print gives I without an interval** |
| D6 | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md): which interval for I the print gives | **The print gives I without an interval** |
| D7 | Failed fits above 1% | Not triggered |
| D7 | Failed fits above 5% | Not triggered |
| D8 | Part A: a failed check of the shortcut that takes the power from the data sets without effects ([Design](#design)) | Not triggered |
| D8 | Part B: the same | Not triggered |
| D8 | Part C: the same | Not triggered |

The decision rules D1 to D8. The scenarios’ parts and short names are
explained under Design. {.table}

**How D6 came out.** The order was fixed before the run: print I-fixed
if none of its coverage tests departs, otherwise I-delta if none of its
tests departs, otherwise I without an interval. One departure is enough,
material or not.

- [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md):
  I-fixed departed in 19 of 40 tests and I-delta in 3 of 40.
- [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md):
  I-fixed departed in 7 of 8 and I-delta in 2 of 8.

[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
takes its interval from
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
so the first decision holds for it too. Both intervals stay in the
results.

## Which test is right

The mechanisms were built so that the answer is known in advance. The
table gives it for each kind of loss, with what the study measured at
200 participants per group and a pretest-posttest correlation of .5. No
scenario has both premises failing; neither test is then protected.

| Who loses posttests | Premise that holds | Right test | Adjusted: bias | Adjusted: rejects | Unadjusted: bias | Unadjusted: rejects |
|:---|:---|:---|:---|:---|:---|:---|
| At random, in every group (M0) | both | both | 0.00 | .049 | 0.00 | .050 |
| By baseline, in every group (M1) | both | both | 0.00 | .049 | 0.00 | .047 |
| Control groups by baseline, treated groups at random (M2) | A only | unadjusted | 0.18 | .199 | 0.00 | .053 |
| Control and treated groups by baseline, in opposite directions (M3) | A only | unadjusted | 0.36 | .579 | 0.00 | .049 |
| As M2, but the treated groups lose 45% (M4) | A only | unadjusted | 0.18 | .174 | 0.00 | .047 |
| Control groups by an attribute that the pretest measures with reliability .5, treated groups at random (M6) | A only | unadjusted | 0.12 | .112 | 0.00 | .057 |
| Control groups by their own posttest, treated groups at random (M7) | A only | unadjusted | 0.08 | .081 | 0.00 | .053 |
| Pretested control group by baseline, the other three at random (M5) | U only | adjusted | 0.00 | .054 | −0.18 | .193 |

Which Pretest x Treatment test is right, by design, with the measured
bias in SD units and the rate at which the test rejected at .05. The
true value is 0, so a right test has no bias and a rate of about .05. In
M6 and M7, loss in the pretested groups also depends on more than the
pretest and the arm. One treatment, n = 200 per group, correlation .5.
{.table style="width:100%;"}

**The pretests and the losses cannot tell M2 from M5.** The pretested
groups lose the same participants in both, so the pretests, the loss
rates, and the estimate of I have the same distribution. Only the
posttests of the unpretested control group differ. In M2 their mean is
higher (by 0.18 SD at a correlation of .5 and 0.28 at .8) and their SD
smaller (.97 and .92 instead of 1), and a true effect that varies
between participants could explain both. The right test differs because
that group, which has no pretest, lost its low-baseline participants in
M2 and a random part of them in M5.

## Design

**Data.** Every participant has a baseline with SD 1. It is the pretest
where one was given, except in M6. Before any loss, the posttest has SD
1 in every group, so bias is in SD units, and correlates .5 or .8 with
the pretest. Two cases differ:

- *M6.* The baseline is an attribute that the pretest, also with SD 1,
  measures with reliability .5. The posttest correlates .5 with the
  pretest and .71 with the attribute.
- *Part C.* The second posttest correlates .4 or .64 with the pretest,
  0.8 times as much as the first. The tables and figures list both
  occasions under the first correlation, .5 or .8.

The binary outcome of part D says whether such a posttest exceeds a
threshold. Groups have 50 or 200 participants. The data keep a row for
everyone randomized.

**True effects.** In parts A to C they are 0 everywhere. With the same
random draws, true effects would only add a constant to each group’s
posttests, and the same participants would be lost. That moves each
estimate by its true value and leaves its standard error and degrees of
freedom as they are. So the [power](#power) for a true interaction of
0.3 SD is computed from the same data sets, with each estimate of the
interaction moved by 0.3. This is the shortcut of rule D8, and the third
agreement check [below](#checks-made-before-the-results-were-used)
tested it. For the binary outcome of part D it does not hold, so that
part was run with and without effects.

**Loss.** “By baseline” means that low scorers are lost more often (in
M3, high scorers in the treated groups). About a third of the posttests
(33%) are lost in each group, 45% in the treated groups of M4. So in
every mechanism but M4 this loss does not differ between the arms in
*how many*; if they differ, it is only in *whom*.

**Part C has a second loss.** Of the participants with a first posttest,
22% lose the second one in the treated groups, and 19% (correlation .5)
or 18% (.8) in the control groups. At the second occasion close to half
of the posttests are then missing: 48% in the treated groups, and 46% or
45% in the control groups. There the arms do differ in how many they
lose.

| Part | Function | Loss | Scenarios |
|:---|:---|:---|---:|
| A | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md), one treatment | M0 to M7, as in the table above | 30 |
| B | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md), two treatments (T1, T2) | T2a: control groups by baseline, all treated groups at random. T2b: control groups and those of T1 by baseline, those of T2 at random | 8 |
| C | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md), two posttest occasions | M2 before the first occasion; at the second, by the first posttest | 4 |
| D | [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md), a binary outcome with a risk of .3 in the control groups | M2 | 8 |

The four parts of the study. Each combines both group sizes with both
correlations, except M6, which has the correlation .5 only. Part D has
each with and without effects. {.table}

**Methods.** The two fitting functions run with the package’s defaults:
HC3 standard errors for
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
(Long & Ervin, 2000), Kenward-Roger degrees of freedom for
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
and the pretest effects at `pretest_center = "analyzed"`.
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
does not. Its default is a bootstrap, and the study uses
`method = "delta"`. The estimates do not depend on the method, and the
rules judge only their bias. So the default intervals and tests of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
were not studied. In the study’s files the analysis with the pretest is
`MA` and the one without it `MU`.

**Predictions.** The predicted value of each estimate follows from the
loss by numerical integration, without simulation. Where the predicted
value is 0, the claim is that the estimate is unbiased.

**Material margins.** A departure in bias is material above 0.02 SD
(0.0092 for risk differences). A rejection rate, or the share of
intervals that miss I, is material above .075, which is 1.5 times the
nominal .05, Bradley’s liberal criterion (1968, as cited in Sawilowsky,
1996). With 5,000 replications this means:

- a rate departs from 6.26% on (coverage of .9374 or less), and is
  material from 9% on (coverage of .9100 or less);
- the Monte Carlo standard error (MCSE), the uncertainty of a simulated
  value, is .0031 for a rate of .05.

## Checks made before the results were used

- **Origin.** The run
  ([51810219367](https://github.com/JUhalt/solomonR/actions/runs/51810219367))
  was dispatched on the repository’s main branch and loaded the package
  at the commit that Amendment 1 names. All 1,000 tasks finished. 4
  tasks were run again and gave identical results; 3 of them had first
  run on another processor model.
- **Agreement with the package.** Four checks passed everywhere: the
  exact identity between the two tests’ difference and the pretest means
  (230,000 comparisons, one for each comparison of a treatment with the
  control in each data set); the package’s numbers against the study’s
  own computation (8,090,000 comparisons of single numbers); that adding
  effects to the data moves the estimates by exactly those effects and
  changes no standard error or degrees of freedom (55,600); and that the
  package gives no I when the rows of the pretested dropouts have been
  deleted (60).
- **Predictions against data.** Before its first task, the run compared
  115 predicted quantities with data sets of a million participants per
  group. All agreed within four standard errors.
- **A second computation from the raw files.** After the run, separate
  code recomputed every measure, test, and decision from the 1,000 task
  files, with the predictions derived again. All values agreed to
  rounding, and all verdicts were the same. For 100 data sets it also
  drew the data again with the code printed in the protocol, and fitted
  them by its own formulas. The estimates of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and of the mixed model’s `Pretest x Treatment` agreed. The standard
  errors of the pretest effects at the default center and of the mixed
  model were not recomputed there.

## Results

### The two tests of Pretest x Treatment

![Dot plot of the bias of Pretest x Treatment by loss mechanism, with
200 participants per group, in two panels for the correlations .5 and
.8. The unadjusted test lies at 0 in every mechanism but M5, where it is
at −0.18 and −0.29. The adjusted test lies at 0 in M0, M1, and M5, and
is off in M2 (0.18 and 0.28), M3 (0.36 and 0.57), M4 (0.18 and 0.29), M6
(0.12, correlation .5 only), and M7 (0.08 and 0.22). Every point lies on
its predicted
value.](attrition-validation_files/figure-html/bias-figure-1.png)

In this article’s figures each test, or interval, has a shape and a
color of its own, the colors after Okabe and Ito (2008).

The points lie on the predictions. Over parts A to C, the largest
departure of a judged `Pretest x Treatment` from its predicted value was
0.010 SD, within simulation error.

![Dot plot of how often each test of Pretest x Treatment rejects a true
null hypothesis, by loss mechanism, in four panels for 50 or 200
participants per group and correlations .5 or .8. The unadjusted test
lies near .05 in every mechanism but M5, where it rejects in .076 to
.390 of data sets. The adjusted test lies near .05 in M0, M1, and M5. In
M2 it rejects in .082 to .528, and in M3 in .178 to
.985.](attrition-validation_files/figure-html/level-figure-1.png)

- **Where the premise of a test held, it kept its level.** Over all
  judged tests, contrasts, and parts, rejection rates of true null
  hypotheses ran from .040 to .057. The rule allowed up to .0624.
- **Where only premise A held, the adjusted test rejected more often the
  larger the study.** In M2 at a correlation of .5 it rejected in 8% of
  data sets with 50 per group and in 20% with 200. The bias is the same,
  and a larger sample finds it more often.
- **A stronger pretest makes it worse,** because I is the slope b times
  the selection: 53% at a correlation of .8 in the same mechanism and
  size.

### The other contrasts

| Contrast | M0 | M1 | M2 | M3 | M4 | M5 | M6 | M7 |
|:---|:---|:---|:---|:---|:---|:---|:---|:---|
| Pretest x Treatment, adjusted | 0.000 (0.000) | 0.000 (0.000) | 0.179 (0.178) | 0.358 (0.356) | 0.178 (0.178) | −0.003 (0.000) | 0.117 (0.118) | 0.080 (0.081) |
| Pretest x Treatment, unadjusted | −0.001 (0.000) | 0.001 (0.000) | 0.001 (0.000) | 0.002 (0.000) | 0.000 (0.000) | −0.181 (−0.178) | −0.001 (0.000) | −0.001 (0.000) |
| Treatment \| pretested, adjusted | 0.003 (0.000) | 0.002 (0.000) | 0.000 (0.000) | 0.003 (0.000) | 0.000 (0.000) | −0.001 (0.000) | −0.135 (−0.134)\* | −0.276 (−0.275)\* |
| Treatment \| pretested, unadjusted | 0.002 (0.000) | 0.003 (0.000) | −0.177 (−0.178) | −0.353 (−0.356) | −0.178 (−0.178) | −0.180 (−0.178) | −0.253 (−0.252)\* | −0.357 (−0.356)\* |
| Treatment \| unpretested | 0.003 (0.000) | 0.002 (0.000) | −0.178 (−0.178) | −0.355 (−0.356) | −0.179 (−0.178) | 0.001 (0.000) | −0.252 (−0.252)\* | −0.356 (−0.356)\* |
| Pretest effect \| control, default center | 0.002 (0.000) | −0.003 (0.000) | −0.090 (−0.089) | −0.179 (−0.178) | −0.081 (−0.080) | 0.092 (0.089) | −0.057 (−0.059)\* | −0.040 (−0.040)\* |
| Pretest effect \| treated, default center | 0.002 (0.000) | −0.002 (0.000) | 0.089 (0.089) | 0.179 (0.178) | 0.097 (0.098) | 0.089 (0.089) | 0.060 (0.059)\* | 0.040 (0.040)\* |
| Pretest main effect, default center | 0.002 (0.000) | −0.002 (0.000) | 0.000 (0.000) | 0.000 (0.000) | 0.008 (0.009) | 0.090 (0.089) | 0.001 (0.000)\* | 0.000 (0.000)\* |
| Pretest effect \| control, unadjusted | 0.002 (0.000) | −0.003 (0.000) | −0.001 (0.000) | −0.001 (0.000) | −0.001 (0.000) | 0.181 (0.178) | 0.002 (0.000) | 0.001 (0.000) |
| Pretest effect \| treated, unadjusted | 0.001 (0.000) | −0.002 (0.000) | 0.000 (0.000) | 0.001 (0.000) | −0.001 (0.000) | 0.000 (0.000) | 0.001 (0.000) | −0.001 (0.000) |

Bias in SD units: measured, and predicted in parentheses. One treatment,
n = 200 per group, correlation .5. An asterisk marks what the protocol
describes without a rule. {.table}

- **`Treatment | pretested`, adjusted,** was right in M0 to M5, where
  loss depended at most on the pretest and the arm. It was off in M6 and
  M7, where loss also depended on something that the pretest does not
  capture: the attribute behind the pretest, or the posttest itself. The
  adjustment then repairs only a part.
- **`Treatment | unpretested`** was off by −0.18 SD in M2 and M4 and by
  twice that in M3. It is the same number in both analyses, so neither
  corrects it. The study did not examine covariates recorded in all four
  groups. By the help of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  adjusting for them can reach selection in the unpretested groups too.
- **The pretest effects at the default center** were off in opposite
  directions in the two arms when the arms lost different participants,
  so their average, the main effect, was nearly right in M2 to M4. In M5
  all three were off.

### The intervals for I

![Dot plot of the coverage of the two 95% intervals for the predicted
bias I, by scenario, in four panels for 50 or 200 participants per group
and correlations .5 or .8. The interval that treats b as fixed covers I
in .792 to .956 of data sets with 50 per group and in .807 to .954 with
200, lowest in mechanism M3. The interval that adds the variance of b
covers I in .913 to .979 with 50 and in .942 to .959 with 200. Lines
mark .95, .9374, at and below which a coverage departs, and .91, at and
below which it is
material.](attrition-validation_files/figure-html/coverage-figure-1.png)

- **I-fixed leaves out the uncertainty of b,** whose part of the
  variance is (s_(T) − s_(C))² times that of b. So by its formula it is
  too narrow whenever the arms’ selection differs, which is when I
  matters. The shortfall can be too small to see: with 200 per group and
  a correlation of .8, the study does not show it in M2, M4, and M5
  (coverage .944 to .952).
- **I-delta was close to .95 with 200 participants per group:** coverage
  .942 to .959, and no departure. With 50 per group it was .913 to .979,
  and 5 of its 24 tests departed. It was conservative where I was 0, the
  correlation .5, and the groups small (.977 to .979 in M0 and M1).
- **By D6, one departure is enough,** so I-delta is not printed either.
  A new interval needs a protocol of its own.

The next table has every departure. Those that are not material are the
documented limitations of rule D2.

| Tier | Function | Loss | n | Correlation | Quantity | Interval | Coverage (MCSE) |
|:---|:---|:---|---:|:---|:---|:---|:---|
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M2 | 50 | .5 | I | I-fixed | .8854 (.0045) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M3 | 50 | .5 | I | I-fixed | .7918 (.0057) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M3 | 50 | .8 | I | I-fixed | .9040 (.0042) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M3 | 200 | .5 | I | I-fixed | .8070 (.0056) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M4 | 50 | .5 | I | I-fixed | .9092 (.0041) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M5 | 50 | .5 | I | I-fixed | .8898 (.0044) |
| material | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 50 | .5 | I, occasion 1 | I-fixed | .8898 (.0044) |
| material | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 50 | .5 | I, occasion 2 | I-fixed | .8176 (.0055) |
| material | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 200 | .5 | I, occasion 2 | I-fixed | .8624 (.0049) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M2 | 50 | .5 | I | I-delta | .9276 (.0037) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M2 | 50 | .8 | I | I-fixed | .9364 (.0035) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M2 | 200 | .5 | I | I-fixed | .9128 (.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M3 | 50 | .8 | I | I-delta | .9340 (.0035) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M3 | 200 | .8 | I | I-fixed | .9136 (.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M4 | 50 | .8 | I | I-fixed | .9368 (.0034) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M4 | 200 | .5 | I | I-fixed | .9150 (.0039) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M5 | 50 | .5 | I | I-delta | .9296 (.0036) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M5 | 50 | .8 | I | I-fixed | .9354 (.0035) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | M5 | 200 | .5 | I | I-fixed | .9106 (.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | T2a | 50 | .5 | I, T1 vs C | I-fixed | .9178 (.0039) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | T2a | 50 | .5 | I, T2 vs C | I-fixed | .9144 (.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | T2a | 200 | .5 | I, T1 vs C | I-fixed | .9238 (.0038) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | T2a | 200 | .5 | I, T2 vs C | I-fixed | .9286 (.0036) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | T2b | 50 | .5 | I, T2 vs C | I-fixed | .9158 (.0039) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | T2b | 200 | .5 | I, T2 vs C | I-fixed | .9228 (.0038) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 50 | .5 | I, occasion 1 | I-delta | .9336 (.0035) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 50 | .5 | I, occasion 2 | I-delta | .9128 (.0040) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 50 | .8 | I, occasion 1 | I-fixed | .9374 (.0034) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 50 | .8 | I, occasion 2 | I-fixed | .9144 (.0040) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 200 | .5 | I, occasion 1 | I-fixed | .9114 (.0040) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | M2 | 200 | .8 | I, occasion 2 | I-fixed | .9284 (.0036) |

The 31 departures of rule C: 9 material and 22 documented limitations.
Nominal coverage .95. The correlation is that of the pretest and the
first posttest. {.table}

### Two treatments

With two treatments, each compared with the control, the same holds for
each comparison. In T2a both treatments differ from the control in whom
they lose. The adjusted test rejected in .077 to .541 of data sets and
the unadjusted one in .047 to .055. In T2b only T2 does. The adjusted
test of T1 kept its level (.043 to .054), and that of T2 did not (.088
to .548). So a comparison was wrong only when its own two arms lost
different kinds of participants, whatever the third arm did.

### Two posttest occasions

[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
behaved as predicted. The adjusted test was off by 0.18 to 0.29 SD at
the first occasion and by 0.13 to 0.23 at the second, where the pretest
predicts the posttest less (a correlation of .4 or .64). It rejected in
.079 to .528 and in .064 to .276 of data sets, the unadjusted one in
.047 to .051 and in .046 to .053. The change in `Pretest x Treatment`
between the occasions was off by −0.06 to −0.04 SD when adjusted. The
model’s treatment of the loss between the occasions, which depended on
the first posttest, does not repair the loss before the first occasion.

### A binary outcome

For
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
the rules judge the `Pretest x Treatment` and the pretest effects of the
observed proportions. All were unbiased as predicted. The bias of
`Pretest x Treatment` was −0.003 to 0.000 on the risk-difference scale.
The standardized one, which uses the pretest, was off by 0.059 to 0.107,
and `Treatment | unpretested` by −0.095 to −0.058; the protocol
describes these without a rule. No I is given on this scale, because no
exact identity holds there.

### Power

| Loss         |   n | Correlation | Adjusted | Unadjusted |
|:-------------|----:|:------------|:---------|:-----------|
| M0           |  50 | .5          | .142     | .130       |
| M0           |  50 | .8          | .175     | .137       |
| M0           | 200 | .5          | .451     | .401       |
| M0           | 200 | .8          | .552     | .409       |
| M1           |  50 | .5          | .146     | .135       |
| M1           |  50 | .8          | .186     | .150       |
| M1           | 200 | .5          | .464     | .428       |
| M1           | 200 | .8          | .602     | .463       |
| T2b, T1 vs C |  50 | .5          | .153     | .147       |
| T2b, T1 vs C |  50 | .8          | .191     | .152       |
| T2b, T1 vs C | 200 | .5          | .475     | .433       |
| T2b, T1 vs C | 200 | .8          | .604     | .480       |

Power at .05 for a true interaction of 0.3 SD, where both tests are
right. {.table}

The power is computed from the data sets without effects, as
[Design](#design) explains. The unadjusted test costs power where it is
not needed. In the scenarios of the table its power was lower by .01 to
.14. Where only one premise holds, the other test’s power says nothing
about precision: its bias adds to the effect or hides it. In M5 at a
correlation of .8 and 200 per group, the unadjusted test found a true
interaction of 0.3 SD in 5% of data sets, no more than by chance,
because its bias of −0.29 SD offset the interaction.

### Described without a rule

The protocol announced these results as descriptions, whatever they are.

- **Equal loss rates say nothing about the bias.** Fisher’s test of loss
  by arm rejected at rates of .030 to .044 in M2, where the adjusted
  test is wrong, and of .032 to .045 in M0, where it is right. It
  reacted only in M4, where the loss rates differ (.354 to .930).
- **The test of equal selection shifts finds the selection, not the
  right test.** The Wald test compares the pretested arms. In M2 it
  rejected at rates of .677 to .695 with 50 per group and .997 to .999
  with 200. In M5, where the adjusted test is right, the rates were .677
  to .681 and .998 to .999. The [first table below](#tests-of-the-loss)
  has both tests for every mechanism.
- **The completers’ pretest difference** between the arms (Hedges’ g)
  averaged −0.38 in M2, −0.38 in M5, and −0.82 in M3.
- **Loss by what the pretest does not capture (M6, M7).** With 200 per
  group, the adjusted `Treatment | pretested` was off by −0.135 SD in
  M6, and by −0.276 (correlation .5) and −0.138 (.8) in M7.
  `Treatment | unpretested` was off by −0.252, −0.356, and −0.357. The
  [second table below](#loss-the-pretest-does-not-capture) sets these
  beside their predicted values. There I-fixed covered I at rates of
  .921 to .941 and I-delta at .945 to .951, over both group sizes.
- **I by chance.** With no difference between the arms (M0, M1), the
  estimate of I reached 0.05 SD, the attrition bias that the What Works
  Clearinghouse (2022, p. 40) counts as high, in 47% to 71% of data sets
  with 50 per group, depending on the scenario, and in 16% to 46% with
  200.
- **The other pretest center.** With `pretest_center = "observed"` the
  pretest effects in M2 (200 per group, correlation .5) were off by
  −0.18 SD in the control and by 0.00 in the treated arm, against −0.09
  and 0.09 at the default.
- **Patterns below the rules.** At an ordinary .05 without correction,
  chance alone flags about 5% of the tests. It was 25 of 526 for bias
  and 9 of 274 for the level. Among the mechanisms, T2a stands out for
  bias, with 12 of 80; many of these tests use the same data sets, so
  they are not independent, and the smallest p-value of rule B is .002,
  against a threshold of .000056. The level tests were flagged in 0 of
  137 with 50 per group and in 9 of 137 with 200. For rule C, whose
  tests ask only whether an interval misses I too often, it was 33 of 48
  for I-fixed and 16 of 48 for I-delta: 13 of 24 with 50 per group and 3
  of 24 with 200. So I-delta covered I somewhat too rarely with 50 per
  group in more conditions than the 5 in which it departed.

#### Tests of the loss

| Loss | Scenarios | Fisher’s test of loss by arm | Wald test, n = 50 | Wald test, n = 200 |
|:---|---:|:---|:---|:---|
| At random, in every group (M0) | 4 | .032 to .045 | .045 to .046 | .046 to .052 |
| By baseline, in every group (M1) | 4 | .035 to .043 | .044 to .050 | .049 to .050 |
| Control groups by baseline, treated groups at random (M2) | 16 | .030 to .044 | .677 to .695 | .997 to .999 |
| Control and treated groups by baseline, in opposite directions (M3) | 4 | .035 to .042 | 1.000 | 1.000 |
| As M2, but the treated groups lose 45% (M4) | 4 | .354 to .930 | .549 to .550 | .990 to .993 |
| Pretested control group by baseline, the other three at random (M5) | 4 | .031 to .046 | .677 to .681 | .998 to .999 |
| Control groups by an attribute that the pretest measures with reliability .5, treated groups at random (M6) | 2 | .038 to .044 | .423 | .944 |
| Control groups by their own posttest, treated groups at random (M7) | 4 | .034 to .045 | .228 to .487 | .704 to .979 |
| Two treatments: control groups by baseline, treated groups at random (T2a) | 4 | .046 to .051 | .716 to .718 | 1.000 |
| Two treatments: control groups and those of T1 by baseline, those of T2 at random (T2b) | 4 | .046 to .053 | .685 to .688 | 1.000 |

Rejection rates at .05 of the two tests of the loss: the lowest and
highest over the scenarios with each mechanism, or one value where all
round to it. The Wald test is of equal selection shifts. M2 includes
parts C and D. In part C, a loss is having no posttest at either
occasion. With two treatments, Fisher’s test has a simulated p-value.
{.table}

#### Loss the pretest does not capture

| Contrast | M6, correlation .5 | M7, correlation .5 | M7, correlation .8 |
|:---|:---|:---|:---|
| Treatment \| pretested, adjusted | −0.135 (−0.134) | −0.276 (−0.275) | −0.138 (−0.139) |
| Treatment \| pretested, unadjusted | −0.253 (−0.252) | −0.357 (−0.356) | −0.356 (−0.356) |
| Treatment \| unpretested | −0.252 (−0.252) | −0.356 (−0.356) | −0.357 (−0.356) |
| Pretest effect \| control, default center | −0.057 (−0.059) | −0.040 (−0.040) | −0.112 (−0.109) |
| Pretest effect \| treated, default center | 0.060 (0.059) | 0.040 (0.040) | 0.108 (0.109) |
| Pretest main effect, default center | 0.001 (0.000) | 0.000 (0.000) | −0.002 (0.000) |

Bias in SD units, measured and in parentheses predicted by integration,
for the contrasts that the protocol describes without a rule in M6 and
M7. n = 200 per group. The MCSE is 0.0010 to 0.0017. {.table}

#### The mixed model and the binary outcome

| Contrast | Occasion 1: bias | rejects | Occasion 2: bias | rejects | Binary: bias | rejects |
|:---|:---|:---|:---|:---|:---|:---|
| Pretest x Treatment, with the pretest | 0.176 | .190 | 0.141 | .122 | 0.059 | .118 |
| Treatment \| pretested, with the pretest | −0.002 | .047 | −0.002 | .050 | 0.000 | .050 |
| Treatment \| pretested, unadjusted | −0.180 | .318 | −0.142 | .197 | −0.059 | .178 |
| Treatment \| unpretested | −0.178 | .325 | −0.143 | .194 | −0.059 | .183 |
| Pretest effect \| control, default center | −0.089 | .111 | −0.072 | .090 | −0.030 | .081 |
| Pretest effect \| treated, default center | 0.087 | .115 | 0.069 | .090 | 0.029 | .083 |
| Pretest main effect, default center | −0.001 | .048 | −0.002 | .050 | 0.000 | .050 |

The mixed model at its two occasions (bias in SD units) and the binary
outcome (risk differences; with the pretest means standardized over it):
bias and rejection rate at .05 where the true value is 0. n = 200 per
group, correlation .5. The rules judge the bias of the first, second,
and fourth contrast in the mixed model, and the level of the second; the
rest is described. {.table}

`performance.csv` in the [study’s folder](#reproducing-the-study) has
every scenario, contrast, and measure.

## Failures and warnings

No fit failed, and every quantity was returned in every one of the
250,000 replications. The only warnings came in part D, from the
analysis with the pretest. The package’s note that log odds ratios are
not comparable between models with and without the pretest came with
every fit there. In 3 data sets there was another warning, whose text
was not stored.

## What was expected, and what was found

The protocol stated these expectations in advance. They were not rules.

| Expected in advance | Found |
|:---|:---|
| At a correlation of .5, I-fixed covers about .915 in M2 and M5, .81 in M3, and .92 in M4, at every n | M2, M5, M3, and M4 in this order: at 200 per group .913, .911, .807, and .915; at 50 per group less, .885, .890, .792, and .909 |
| At a correlation of .8: .944 in M2 and M5, .923 in M3, and .945 in M4 | At 200 per group .946, .944, .914, and .952; at 50, .936, .935, .904, and .937 |
| Its standard error is .88 (M2, M5), .67 (M3), and .89 (M4) times the SD of the estimate at a correlation of .5 | At 200 per group .90, .88, .67, and .89; at 50, .88, .86, .68, and .92 |
| The same at a correlation of .8: .97 (M2, M5), .90 (M3), and .98 (M4) | At 200 per group .99, .99, .89, and .99; at 50, .97, .98, .88, and .96 |
| With two treatments: about .928 (T2a) and .926 (T2b, T2 against control) at a correlation of .5, and .946 at .8 | T2a .914 to .929 at .5 and .940 to .944 at .8; T2b .916 to .923 and .942 to .944 |
| Where I is 0 (M0, M1), I-fixed covers .95 | .948 to .956 |
| At a correlation of .5, I-fixed departs in each of M2 to M5, T2a, and T2b, but by a material margin almost surely only in M3 | It departed in each. The material failures were not only in M3: M2, M4, and M5 also had them, with 50 per group |
| D6 withholds I-fixed for [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) and prints I-delta if that passes. No prediction for I-delta | I-fixed is withheld. I-delta did not pass, so no interval is printed |
| The adjusted test rejects in about 17% of data sets in scenario 11 (M2, 200 per group, correlation .5), as in the issue’s own check, and far more often at .8 and in M3 | Somewhat more: a rate of .199 in scenario 11 (MCSE .006), .528 at .8, and .579 and .985 in M3 with 200 per group |
| The unadjusted test keeps its level where premise A holds; the issue’s check gave .028 with 200 per group | Yes: .042 to .057 over parts A to C, and .053 in scenario 11 |
| The mixed model may be slightly conservative with 50 per group | No sign of it in the judged contrasts: rejection rates .046 to .054 |

The protocol’s expected results and the study’s. {.table}

The expected coverages rest on a large-sample formula. It was close for
the standard error at both sizes, and for the coverage with 200 per
group, but not with 50.

## Deviations and amendments

**Amendments,** both posted before the run:

- [Amendment
  1](https://github.com/JUhalt/solomonR/issues/143#issuecomment-8068904055)
  names the package’s commit, states how the scripts read the points
  that the protocol leaves open, and adds one comparison to the checks
  of part D. It also corrects a percentage that nothing uses.
- [Amendment
  2](https://github.com/JUhalt/solomonR/issues/143#issuecomment-8070389102)
  reports the timing gate and sets 5,000 replications.

Neither changes a rule, a threshold, a predicted value, or a scenario.

**Deviations.** One was found, and it changes no result. In the file
`decisions.csv`, the row of rule D1 has the note “agreement check failed
in part”. No check failed. The script writes that text also when its
list of failed checks is empty. The verdict (“not triggered”) and the
count (0) are right. The file is left as the run wrote it.

**Not yet done.** The protocol also says that the task files are
attached to a release of the repository. The folder has their checksums
(`manifest.csv`).

**Post hoc.** The protocol did not announce these readings:

- *All 5 departures of I-delta are at 50 participants per group.* In
  those scenarios its standard error was not too small on average: it
  differed from the SD of the estimates by −0.3% to 2.7%. So a standard
  error that is too small on average does not explain the missing
  coverage. The study does not show what does.
- *The pretests and the losses cannot tell M2 from M5.* This follows
  from how the two were built, and the rates of the Wald test above
  agree with it. The comparison was not announced.
- *The bias that offsets the interaction in M5* under [Power](#power) is
  a reading of the announced power values.
- *How close the large-sample formula was* (below the table of [expected
  results](#what-was-expected-and-what-was-found)). The protocol
  announced the formula’s values, but not this judgment of it, which
  rests on no test.

## Limits

The study covers its 50 scenarios and nothing beyond them.

- **What was not varied.** About a third of the posttests were lost (45%
  in the treated groups of M4, and 45% to 48% at the second occasion of
  part C), with one strength of selection; the pretest correlated .5 or
  .8 with the posttest (.4 or .64 with the second one of part C); groups
  were equal, with 50 or 200 participants; errors were normal, with
  equal slopes and variances; and a pretest had no effect of its own.
- **Both premises failing at once** was not simulated.
- **Loss that depends on the posttest itself** was studied in one form:
  in the control groups only, alike with and without a pretest (M7).
- **The mixed model** was studied with two occasions, one kind of loss
  before the first, and loss at the second that depended on the group
  and the first posttest only. Later loss that depends on baseline
  beyond the first posttest was not studied.
- **Binary outcomes:** the study judges the bias of the unadjusted
  `Pretest x Treatment` and the unadjusted pretest effects on the
  risk-difference scale, with one kind of loss (M2). It does not judge
  the tests or intervals there, and it did not run the bootstrap, which
  is the default of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).
- **Not covered at all:** covariates in all groups; pretested
  participants without a pretest (see [Missing
  Pretests](https://juhalt.github.io/solomonR/articles/missing-pretest-validation.md));
  clustered designs; counts and the log link; binomial and Poisson
  families on the identity link; risk and odds ratios; more than two
  occasions;
  [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md);
  a chance-corrected contrast and bounds, which the decision record
  considered; and standard errors other than HC3 in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

## What this means for users

- **Choose the primary test before you see the data.** If the treatment
  may change who stays in the study, the plan written by
  [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
  recommends the unadjusted test
  (`sensitization_contrast = "unadjusted"`), and the study gives no
  reason to change that (rule D5). The unadjusted test is right if
  pretesting does not change which kinds of participants each arm loses.
  If the pretest itself may drive people out of one arm, that premise is
  in doubt. The adjusted test then needs unpretested groups whose losses
  are balanced.
- **Report both.** With a pretest, the print of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gives both on the identity and log links, and that of
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  gives both at each occasion. On the logit link and every other link
  the print gives the adjusted one only. For a logistic fit,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  then gives both. If they disagree, say which premise your conclusion
  needs.
- **Do not let equal loss rates reassure you,** and do not pick a test
  by a significance test on the pretests. Neither can tell the
  situations apart.
- **Read I as a size, not as a finding.** It says how far off the
  adjusted test would be if premise A holds. In small studies an I above
  0.05 SD is common by chance. It is printed without an interval. The
  I-fixed interval, which the result still stores, can cover it far too
  rarely when the arms lost different kinds of participants.
- **Do not trust `Treatment | unpretested`** when the arms may have lost
  different kinds of participants. The adjusted `Treatment | pretested`
  is protected only if loss in the pretested groups depended on nothing
  beyond the pretest and the arm.
- **Keep a row for every randomized participant,** with the posttest
  missing. Without the dropouts’ pretests, the selection cannot be
  estimated.

## Reproducing the study

The scripts, results, and records are in the [study’s
folder](https://github.com/JUhalt/solomonR/tree/master/vignettes/articles/attrition-validation),
with a README that lists the files and their checksums.

- **The harness.** The study ran through the package’s [simulation
  harness](https://github.com/JUhalt/solomonR/blob/master/tools/sim/README.md)
  on GitHub’s runners, with R 4.6.1 and the package versions of
  `run-pins.csv`. The random numbers come from the base seed 1430143,
  with one stream for each scenario.
- **Time.** The run took 8.0 hours of computing on 16 jobs, on December
  25, 2026. The timing gate before it had set the number of
  replications.
- **Other studies** of the package are on the [Validation
  Evidence](https://juhalt.github.io/solomonR/articles/validation-evidence.md)
  page, which also has this study’s results in the shared format.

## References

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician, 54*(3), 217–224.
<https://doi.org/10.1080/00031305.2000.10474549>

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
studies to evaluate statistical methods. *Statistics in Medicine,
38*(11), 2074–2102. <https://doi.org/10.1002/sim.8086>

Okabe, M., & Ito, K. (2008). *Color universal design (CUD): How to make
figures and presentations that are friendly to colorblind people*.
J\*Fly. <https://jfly.uni-koeln.de/color/>

Sawilowsky, S. S. (1996, June 23). *Controlling experiment-wise Type I
error of meta-analysis in the Solomon four-group design* \[Paper
presentation\]. First International Conference on Multiple Comparisons,
Tel Aviv, Israel. <https://digitalcommons.wayne.edu/coe_tbf/29/>

What Works Clearinghouse. (2022). *What Works Clearinghouse procedures
and standards handbook, version 5.0* (WWC 2022008REV). U.S. Department
of Education, Institute of Education Sciences, National Center for
Education Evaluation and Regional Assistance.
<https://ies.ed.gov/ncee/wwc/Handbooks>
