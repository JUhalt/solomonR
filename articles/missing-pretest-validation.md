# Missing Pretests: Validating the Default

This article reports the simulation study behind the default of
`missing_pretest` in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
and
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md):
what to do with pretested participants who have a posttest but no
pretest. `"drop"` leaves them out of every model that uses the pretest.
`"indicator"` keeps them by the missing-indicator method (Groenwold et
al., 2012). The aims, data, methods, and rules were posted on [issue
\#142](https://github.com/JUhalt/solomonR/issues/142#issuecomment-7054233226)
before any run, following the ADEMP structure of Morris et al. (2019),
with three amendments, also before the run. The study has 5,000
replications in each of 472 scenarios. It judges the package at commit
85b4476, where the default is `"drop"`.

## Summary

- **`"indicator"` passed every rule, when the loss of pretests did not
  depend on the treatment arm.** In 3,216 tests of bias and as many of
  coverage, for continuous, binary, and count outcomes, none failed. By
  the rules posted in advance it is therefore the default for gaussian,
  logistic, and Poisson fits in every version after 0.8.2.
- **It is badly wrong when the loss depends on the arm.** When pretests
  were lost by their own value in the control arm and at random in the
  treated arm, `"indicator"` was biased for `Treatment | pretested` by
  0.12 to 0.25 SD, with coverage down to .077, and for the contrasts
  built on it. That is much more than `"drop"` (0.00 to 0.04 SD for the
  same contrast). A fit without the pretest was not biased. The protocol
  classed this case as described, not judged, so it enters no decision
  rule.
- **The check of the arms often misses that loss.** The Welch test
  printed for it rejected in 33% of studies with 50 participants per
  group and in 87% with 200. A nonsignificant check in a small study
  does not show that `"indicator"` is safe.
- **`"drop"` biases the pretest effects** whenever the loss is related
  to the pretest or the posttest. With a third of the pretests lost by
  their own value in both arms, the pretest main effect was off by 0.10
  to 0.36 SD, and in the arm-dependent case above by 0.09 to 0.16 SD.
- **No handling of missing pretests repairs selective loss of posttests
  in the pretested groups only.** At the default pretest center the
  pretest effects were then biased under every method, complete pretests
  included (by 0.18 to 0.32 SD).
- **Weighting is not adopted.** The two weighted forms of the indicator
  method failed where the treatment effect varied with the baseline.
- **Intervals from logistic fits cover slightly too little**, about half
  a percentage point below .95 on average, with complete pretests as
  much as with missing ones, so the handling of missing pretests is not
  the cause. The cause is the bootstrap interval: in the same scenarios
  the delta-method intervals did not fall short on average
  ([below](#indicator)).
- **The indicator method has a price.** At a pretest-posttest
  correlation of .9 with a third of the pretests lost, its estimate of
  `Treatment | pretested` varied more than that of `"drop"`, whose
  variance was 0.68 times as large on average.

## The question

A pretested participant may have a posttest and no pretest. In an
ordinary randomized trial with a missing baseline score, the
missing-indicator method gives an unbiased treatment effect whatever
drives the loss, because randomization makes the loss unrelated to
treatment (Groenwold et al., 2012; for quantitative outcomes, see also
Carpenter & Kenward, 2007, pp. 38, 42). The method sets the missing
score to a constant and adds a 0/1 indicator. Three points are open in a
Solomon design:

- The pretest effects compare groups that had a pretest with groups that
  by design have none. The sources above do not cover them.
- The protection rests on the loss not depending on the arm. Where a
  pretest can be refused or lost after the assignment is known, that is
  an assumption, and the harm when it fails needs to be known.
- For binary outcomes and counts there is less to rely on. Carpenter and
  Kenward (2007, p. 42) knew of no careful study of the method for
  discrete outcomes. They call it less attractive there, not least
  because the indicator changes the interpretation of the treatment
  effect in logistic and Poisson regression. This study judges the risks
  and rates that
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  averages from such fits, and not the fits’ own coefficients.

`fit_solomon_glm(missing_pretest = "indicator")` sets the centered
pretest to 0, marks the participants with one indicator common to all
arms, and evaluates the pretest effects at the indicator’s mean among
the pretested participants analyzed. The standard errors include the
sampling variance of that mean by stacked estimating equations
(Stefanski & Boos, 2002). The [decision
record](https://github.com/JUhalt/solomonR/issues/142#issuecomment-7054231270)
derives why its estimates should be consistent when loss does not depend
on the arm. Whether its tests and intervals hold their level was not
known before this study.

## Design

**Data.** A baseline with SD 1 is observed as the pretest in the
pretested groups. In the gaussian blocks the posttest has SD 1 in the
control groups, so bias is in SD units. Binary outcomes have a risk of
.3 and counts a mean of 3 in the control unpretested group.

| Block | Outcome | Loss of pretests | Loss of posttests | Scenarios | Use |
|:---|:---|:---|:---|---:|:---|
| G | continuous | MCAR, MAR, P1, L, PY | none, or by baseline in all groups | 360 | judged |
| T | continuous, two treatments | MCAR, P1, PY | none, or by baseline in all groups | 48 | judged |
| B | binary | MCAR, P1 | none, or by baseline in all groups | 24 | judged |
| C | count | MCAR, P1 | none, or by baseline in all groups | 24 | judged |
| R | continuous | at random, twice the rate in the treated arm | none | 4 | arm check judged |
| D | continuous | by the pretest in the control arm, at random in the treated arm | none | 8 | described |
| S | continuous | MCAR, P1 | by baseline, pretested groups only | 4 | described |

The seven blocks of scenarios. {.table}

| Block | Pretests lost: participants per group | r | Treatment and pretest effects |
|:---|:---|:---|:---|
| G | 15%: 50 or 200; 33%: 50 or 200 | .50, .70, .90 | none, constant, varying |
| T | 33%: 50 or 200 | .50, .90 | none, constant |
| B | 15%: 50; 33%: 50 or 200 | – | none, constant |
| C | 15%: 50; 33%: 50 or 200 | – | none, constant |
| R | 15%: 50 or 200; 33%: 50 or 200 | .50 | none |
| D | 33%: 50 or 200 | .50, .90 | none, varying |
| S | 33%: 200 | .50, .90 | none |

Sizes, pretest-posttest correlations r, and effects in each block.
Within a block, every combination of the levels shown here and in the
table above was run. {.table}

- **Strength of the pretest.** r is the correlation in the control
  groups. In blocks B and C the baseline has instead a coefficient of 1
  on the log-odds and of 0.3 on the log rate.
- **What drives the loss of a pretest:** nothing (MCAR); a recorded
  covariate (MAR); the pretest itself (P1); an attribute that the
  pretest measures with error and that also predicts the posttest (L);
  or the part of the posttest that the pretest does not predict (PY). In
  block R the share lost is the mean of the two arms: 10% and 20%, or
  22% and 44%.
- **Loss of posttests by baseline:** about a third are lost, low scorers
  more often.
- **Constant effects.** Continuous outcomes: a treatment effect of 0.3
  without a pretest, and pretest effects of 0.1 in the control and 0.3
  in each treated arm, so that `Pretest x Treatment` is 0.2. Binary
  outcomes, on the log-odds scale: 0.5 for treatment, 0.25 for
  pretesting, and 0.25 for their interaction. Counts, on the log scale:
  0.2, 0.1, and 0.1.
- **Varying effect (H),** in blocks G and D only: a treatment effect of
  0.3 + 0.2 times the baseline, and no pretest effect.

**Methods,** all with the package’s defaults: HC3 standard errors
(MacKinnon & White, 1985; Long & Ervin, 2000), t intervals, and
`pretest_center = "analyzed"`. The protocol’s short names are those of
the study’s files.

- **Complete pretests** (REF): the same data before any pretest was
  removed.
- **`"indicator"`** (O5) and **`"drop"`** (O1).
- **No pretest** (O2): a fit without `y_pre`.
- **Mean imputation** (O3): the participants are kept at the pretest
  center with no indicator. It was the fallback if `"indicator"` failed.
- **Weighted indicator** (O5w): `"indicator"` with the weight 1 − r̂² on
  the participants without a pretest (Carpenter & Kenward, 2007, p. 38).
  **Weighted above .6** (O5s) uses that weight only when the estimated
  correlation r̂ exceeds .6. With 30% of the baselines missing and a
  correlation below .6, the unweighted analysis has more than 95% of the
  efficiency of the weighted one (White & Thompson, 2005, as cited in
  Carpenter & Kenward, 2007, p. 38).

Binary fits are judged through
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
with its default bootstrap of 999 resamples, counts through its delta
method, each as a difference and as a ratio.

**Rules.** They were fixed before the run, and each allows for Monte
Carlo error, given here as the Monte Carlo standard error (MCSE) of a
simulated value. The tests of one method form one family, tested by
Holm’s (1979) procedure at .05 (6,716 tests for `"indicator"`).

- **R1, bias:** in no scenario does the mean difference from the
  complete-data estimate exceed 0.02 SD, by test (0.02 on the log scale
  for ratios).
- **R2, coverage:** no interval covers less than .925 *and* over .025
  less than the complete-data interval. The limit .925 is a rejection
  rate of 1.5 times the nominal .05, Bradley’s liberal criterion (1968,
  as cited in Sawilowsky, 1996). Coverage below .95 by the same strict
  test, short of such a failure, is a *documented limitation*: it is
  reported and decides nothing.
- **R4, averages:** the same comparisons averaged over many scenarios,
  with margins a quarter as wide for bias (0.005 SD) and of .005 for
  coverage.
- **R3, the arm check:** its Welch test rejects no more than 5% of the
  time where the loss is related to the baseline in the same way in
  every arm, or not at all.
- **Missing estimates:** a cell with more than 5% of estimates missing,
  by test, fails; more than 1% is a documented limitation.

`Treatment | unpretested` involves no pretest and is the same under
every method, so it is not judged.

## Checks made before the results were used

- **Origin.** The run
  ([51337140039](https://github.com/JUhalt/solomonR/actions/runs/51337140039))
  was dispatched on the repository’s main branch and loaded the package
  at the commit that the amendments name. All 4,720 tasks finished. 4
  tasks were run again and gave identical results; 3 of them had first
  run on another processor model.
- **Agreement with the package.** Seven checks compared the package with
  the study’s own code: 9,867 comparisons passed and none failed. 49
  could not be made, all in check 7 (separation in logistic fits),
  because the replications set aside for it held no data set of the kind
  it needs. A preflight of 17 checks, of the package’s defaults and the
  true values, passed as well.
- **Two independent checks.** After the run, two checks with their own
  code recomputed the measures that enter the rules from the 4,720 task
  files, and one of them also every verdict and D1 to D6 from the
  protocol. All were confirmed. The checks also found the deviations
  reported [below](#deviations-and-amendments).

## Verdicts

| Rule | “indicator” | Mean imputation | Weighted indicator | Weighted above .6 |
|:---|:---|:---|:---|:---|
| R1: bias in each scenario | passes (0 of 3,216) | passes (0 of 2,640) | **fails** (34 of 2,640) | **fails** (34 of 2,640) |
| R2: coverage in each scenario | passes (0 of 3,216); 2 documented | passes (0 of 2,640) | **fails** (2 of 2,640); 8 documented | **fails** (2 of 2,640); 8 documented |
| Missing estimates | passes (0 of 3,216) | passes (0 of 2,640) | passes (0 of 2,640) | passes (0 of 2,640) |
| R4: average bias | passes (0 of 142) | passes (0 of 118) | **fails** (4 of 118) | **fails** (4 of 118) |
| R4: average coverage | passes (0 of 142) | passes (0 of 118) | passes (0 of 118) | passes (0 of 118) |

Verdicts by rule and method, with the number of tests that failed.
“Documented” counts coverages below .95 by test that are not failures.
Blocks G, T, B, and C for “indicator”; blocks G and T for the others.
{.table}

The arm check (R3) passes: 0 of 460 tests failed. The rules then lead to
these decisions:

| Rule | Question | Outcome |
|:---|:---|:---|
| D1 | Is `"indicator"` the default for gaussian fits? | `"indicator"` becomes the default for gaussian fits |
| D2, binary | The same for logistic fits | `"indicator"` becomes the default for logistic fits |
| D2, count | The same for Poisson fits | `"indicator"` becomes the default for Poisson fits |
| D3 | If it fails, is mean imputation used instead? | Not applicable |
| D3b | If both fail, does `"drop"` stay? | Not applicable |
| D4 | Does the arm check hold its level? | The arm check passes R3 |
| D6 | Is the weighted form adopted when r̂ exceeds .6? | The unweighted default stays |

The decision rules and what each leads to, as decisions.csv has them.
{.table}

**The arm check may now warn.** In the version studied, the check is
printed as a description only. The plan posted before the run lets it
warn once it has passed R3: when Welch’s test finds that the arms’
observed pretests differ, the package may say that
`Treatment | pretested` and `Pretest x Treatment` may be biased in an
analysis that keeps the participants without a pretest, and that a fit
without the pretest is not. A check that finds nothing does not rule the
bias out, because its power is low in small studies (see [loss that
depends on the arm](#loss-that-depends-on-the-arm)).

D5 has no test: under it the help pages are to state the described
results (precision, loss that depends on the arm, and the observed
pretest center) as measured. The protocol also sends them the documented
limitations, with the coverage of complete pretests beside them, any
pattern that the rules do not catch (here, the coverage of the bootstrap
intervals in block B), and the trade-off of the weighted form. None of
these changes a default. A new default, the warning, and the help text
are changes of the package, made apart from this article; the help page
of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
states the default of the version you use.

## Loss that does not depend on the arm

### `"indicator"`

In the gaussian blocks, `"indicator"` differed on average from the
complete data by at most 0.005 SD in any scenario (tolerance 0.02;
largest MCSE 0.002), whatever drove the loss, with posttests lost or
not, and with a treatment effect that varied with the baseline. For
binary outcomes the largest difference was 0.001 in risk (tolerance
0.0092), and for counts 0.005 in rate (tolerance 0.0392).

In this article’s figures each method has a shape and a color of its
own, the colors after Okabe and Ito (2008).

![Distribution of the coverage of the judged 95 percent intervals, for
the indicator method and for complete pretests, in four panels by type
of outcome. In every panel the two distributions nearly coincide. For
continuous outcomes, designs with two treatments, and counts they center
slightly above .95. For binary outcomes they center slightly below .95.
No coverage of either method is as low as .925, the limit of rule
R2.](missing-pretest-validation_files/figure-html/coverage-plot-1.png)

| Outcome | Scale | Intervals | “indicator”: mean | Range | Complete pretests: mean | Range |
|:---|:---|---:|---:|---:|---:|---:|
| Continuous | mean difference | 2,160 | .9524 | .9410 to .9656 | .9518 | .9394 to .9622 |
| Continuous, two treatments | mean difference | 480 | .9516 | .9416 to .9626 | .9510 | .9412 to .9616 |
| Binary | difference | 144 | .9445 | .9334 to .9522 | .9441 | .9342 to .9512 |
| Binary | ratio | 144 | .9446 | .9348 to .9536 | .9442 | .9358 to .9530 |
| Count | difference | 144 | .9519 | .9440 to .9602 | .9512 | .9422 to .9588 |
| Count | ratio | 144 | .9518 | .9442 to .9600 | .9512 | .9426 to .9578 |

Coverage of the judged contrasts. The MCSE of one coverage is about
.0031. {.table style="width:100%;"}

**Two documented limitations.** They are one contrast on two scales, in
one scenario: `Treatment | pretested`, binary outcome, 50 per group, 15%
of the pretests lost by their own value, posttests lost by baseline,
constant effects.

| Scenario | Scale      | “indicator”   | Complete pretests |
|---------:|:-----------|:--------------|:------------------|
|      432 | difference | .9334 (.0035) | .9342 (.0035)     |
|      432 | ratio      | .9348 (.0035) | .9358 (.0035)     |

Coverage (MCSE) of the two documented limitations of “indicator”.
{.table}

The complete data fall just as short, so missing pretests are not the
cause. The delta-method interval of `"indicator"` covered .9444
(difference) and .9588 (ratio) in this scenario.

**A pattern that no rule catches.** The protocol asks for such patterns
to be stated. For binary outcomes, 151 of 288 coverages of `"indicator"`
were below .95 at an unadjusted .05, where about 14 are expected by
chance: 117 of 192 with 50 per group and 34 of 96 with 200. The complete
data show the same (157 of 288; this count was added after the run).

The bootstrap interval is the cause. In the same scenarios the
delta-method intervals of `"indicator"` covered .9510 on average for
differences and .9585 for ratios (.9500 and .9576 with complete
pretests), and only 6 of their 288 coverages were below .95 by the same
test (a comparison added after the run). Percentile intervals of
logistic fits from
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
therefore cover about half a percentage point too little at these sizes,
with or without missing pretests.

### `"drop"`

`"drop"` keeps the pretested participants who have a pretest, and all
unpretested participants. When the pretests that remain come from
participants with other posttests than those lost, the pretest effects
compare unlike groups. The figure shows this for a third of the pretests
lost, 200 participants per group, and no lost posttests; the ranges
below it are over more scenarios.

![Bias by what drives the loss of pretests, at correlations of .5, .7,
and .9, with a third of the pretests lost, 200 participants per group,
and no lost posttests. Upper row, the pretest main effect: the indicator
method and the complete pretests lie at zero throughout, and dropping is
biased upward under every loss except MCAR, by up to about a third of a
standard deviation. Lower row, Pretest x Treatment when the treatment
effect varies with the baseline: dropping is biased by up to about 0.07
under loss by the pretest, and the indicator method lies at
zero.](missing-pretest-validation_files/figure-html/drop-plot-1.png)

- **Pretest effects.** With a third of the pretests lost, the pretest
  main effect was off by 0.06 to 0.36 SD in the 144 scenarios of block G
  in which the loss was not completely at random (MCSE at most 0.003).
  The largest bias came with loss by the pretest at r = .9, no lost
  posttests, and a treatment effect that varied with the baseline. With
  15% lost the range was 0.03 to 0.18 SD. In block G as a whole,
  coverage of the pretest effects under `"drop"` fell to .007.
- **Treatment contrasts.** They were unbiased with a constant treatment
  effect (within 0.004 SD of the complete data in block G). When the
  effect varied with the baseline, `"drop"` gave the effect among those
  who kept a pretest. With a third of the pretests lost by their own
  value, `Pretest x Treatment`, truly 0, was off by 0.039 to 0.073 SD,
  `Treatment | pretested` by 0.040 to 0.072, and the average treatment
  effect by 0.019 to 0.037. Loss by the recorded covariate or by the
  attribute (MAR, L) did the same to a lesser degree
  (`Pretest x Treatment`: 0.020 to 0.055).

`"drop"` was not judged by the rules. These are its measured results.

### Precision

| Contrast | Lost | r | against “drop” | against no pretest | against weighted |
|:---|:---|---:|---:|---:|---:|
| Treatment \| pretested | 15% | .50 | 1.11 (1.07 to 1.16) | 1.32 (1.16 to 1.64) | 0.99 (0.98 to 1.00) |
| Treatment \| pretested | 15% | .70 | 1.04 (0.96 to 1.08) | 1.77 (1.48 to 2.18) | 0.96 (0.90 to 0.99) |
| Treatment \| pretested | 15% | .90 | 0.78 (0.62 to 0.93) | 3.40 (2.78 to 3.98) | 0.75 (0.61 to 0.90) |
| Treatment \| pretested | 33% | .50 | 1.33 (1.22 to 1.48) | 1.29 (1.11 to 1.65) | 0.99 (0.95 to 1.00) |
| Treatment \| pretested | 33% | .70 | 1.15 (0.99 to 1.26) | 1.60 (1.33 to 1.90) | 0.93 (0.84 to 0.98) |
| Treatment \| pretested | 33% | .90 | 0.68 (0.47 to 0.85) | 2.42 (1.96 to 2.91) | 0.62 (0.45 to 0.78) |
| Pretest x Treatment | 15% | .50 | 1.05 (1.02 to 1.07) | 1.14 (1.08 to 1.24) | 1.00 (0.99 to 1.00) |
| Pretest x Treatment | 15% | .70 | 1.01 (0.98 to 1.04) | 1.28 (1.18 to 1.38) | 0.99 (0.96 to 1.00) |
| Pretest x Treatment | 15% | .90 | 0.95 (0.91 to 0.99) | 1.54 (1.43 to 1.64) | 0.94 (0.91 to 0.98) |
| Pretest x Treatment | 33% | .50 | 1.15 (1.09 to 1.20) | 1.12 (1.05 to 1.25) | 0.99 (0.98 to 1.00) |
| Pretest x Treatment | 33% | .70 | 1.06 (0.97 to 1.11) | 1.23 (1.14 to 1.33) | 0.97 (0.93 to 1.00) |
| Pretest x Treatment | 33% | .90 | 0.91 (0.85 to 0.97) | 1.41 (1.31 to 1.52) | 0.89 (0.84 to 0.95) |

Relative precision of “indicator” in block G: the other method’s
empirical variance over its own, mean (range) over 60 scenarios. Above
1, “indicator” is more precise. Largest MCSE of one ratio: 0.098.
{.table}

Keeping the participants made these contrasts more precise at moderate
correlations. At r = .9 the pretest carries most of the information
about the posttest, and participants without one add mostly noise:
`"indicator"` was then less precise than `"drop"`. That advantage of
`"drop"` comes without bias only if the treatment effect is constant.
Weighting was more precise there than either (mean relative precision
1.10 against `"drop"` for `Treatment | pretested` with a third lost),
and has a cost of its own ([below](#the-weighted-forms)).

## Loss that depends on the arm

In block D the control arm lost pretests by their own value, low scorers
more often, and the treated arm lost the same share, a third, at random.
No posttests were lost. The indicator method assumes that this does not
happen. The study measured the harm when it does, and judged it by no
rule. The figure and the table show one contrast,
`Treatment | pretested`. The text below them has the others, among them
the pretest effects, for which `"drop"` is badly biased here.

![Bias and coverage of Treatment given pretested when pretest loss
depends on the arm, for the indicator method, dropping, and a fit
without the pretest. The indicator method is biased by 0.12 to 0.15 at a
correlation of .5 and by about 0.22 to 0.25 at .9, and at a correlation
of .9 its coverage falls to .65 and .62 with 50 per group and below .10
with 200 per group. Dropping is biased by about 0.04 only when the
treatment effect varies with the baseline. The fit without the pretest
is unbiased, with coverage near
.95.](missing-pretest-validation_files/figure-html/arm-plot-1.png)

| r | Effect | Per group | “indicator” | “drop” | No pretest | Weighted indicator |
|---:|:---|---:|---:|---:|---:|---:|
| .50 | none | 50 | 0.122 (.0026), .909 | 0.002 (.0031), .951 | −0.002 (.0028), .956 | 0.103 (.0026), .918 |
| .50 | none | 200 | 0.124 (.0013), .735 | 0.002 (.0015), .955 | 0.002 (.0014), .955 | 0.104 (.0013), .801 |
| .50 | varies | 50 | 0.147 (.0027), .886 | 0.041 (.0031), .946 | 0.000 (.0030), .954 | 0.123 (.0026), .905 |
| .50 | varies | 200 | 0.152 (.0014), .640 | 0.042 (.0015), .935 | 0.002 (.0015), .945 | 0.127 (.0013), .725 |
| .90 | none | 50 | 0.219 (.0019), .654 | 0.001 (.0016), .948 | 0.001 (.0028), .953 | 0.065 (.0015), .909 |
| .90 | none | 200 | 0.220 (.0010), .099 | 0.000 (.0008), .944 | 0.000 (.0014), .947 | 0.063 (.0007), .774 |
| .90 | varies | 50 | 0.249 (.0021), .622 | 0.041 (.0016), .931 | 0.003 (.0031), .946 | 0.093 (.0015), .866 |
| .90 | varies | 200 | 0.247 (.0011), .077 | 0.041 (.0008), .887 | −0.002 (.0016), .947 | 0.092 (.0008), .591 |

Treatment \| pretested when pretest loss depends on the arm: bias
(MCSE), coverage. {.table}

- **`"indicator"`** was biased by 0.122 to 0.249 SD for
  `Treatment | pretested`, by about as much for `Pretest x Treatment`
  (0.119 to 0.249), and by half as much for the average treatment effect
  (0.063 to 0.125). With no effect at all and 200 per group, its test of
  `Treatment | pretested` rejected in 27% (r = .5) and 90% (r = .9) of
  studies. The bias does not shrink with the sample, so coverage falls
  as studies grow. The simple pretest effects were off by −0.124 to
  −0.061 in the control arm and by 0.058 to 0.125 in the treated arm,
  which cancel in the pretest main effect.
- **`"drop"`** was off by at most 0.042 SD for `Treatment | pretested`,
  and only when the treatment effect varied with the baseline. Its
  pretest effects were biased here too: the pretest main effect by 0.087
  to 0.162 SD, with coverage down to .443.
- **A fit without the pretest** was not biased for any contrast: the
  largest mean error was 0.0054 SD, and none was more than 1.8 MCSEs
  from 0. Its cost in precision grows with the correlation
  ([above](#precision)).
- **Mean imputation** was biased like `"indicator"` (0.123 to 0.251 for
  `Treatment | pretested`), and the weighted form less, but still by
  0.063 to 0.127.

**A difference in rate alone does no harm.** In block R pretests were
lost at random, at twice the rate in the treated arm. No method was
biased (at most 0.005 SD).

## The check of the arms

For each treatment, the package compares the observed pretests of the
arms by Welch’s (1947) test. The rate at which pretests are missing is
compared by Fisher’s exact test, as a description.

| Scenarios | Comparisons | Welch: mean | Range | Fisher: mean | Range |
|:---|---:|---:|---:|---:|---:|
| Loss unrelated to the arm (G, T) | 456 | .050 | .041 to .061 | .035 | .019 to .050 |
| Twice the rate in one arm (R) | 4 | .050 | .049 to .052 | .638 | .205 to .996 |
| Loss depends on the arm (D), 50 per group | 4 | .327 | .318 to .340 | .030 | .027 to .031 |
| Loss depends on the arm (D), 200 per group | 4 | .873 | .867 to .883 | .037 | .035 to .040 |

Rejection rates at .05 of the two tests. Largest MCSE of one rate: .007.
{.table style="width:100%;"}

- **Level.** The Welch test held its level. The highest rate was .0612;
  rule R3 fails at .0620.
- **Power.** It found the loss of block D in 33% of studies with 50 per
  group and in 87% with 200. In the smaller studies it missed about two
  of three, while the bias of `"indicator"` was as large.
- **Fisher’s test does not find this loss,** because the two shares are
  equal. It does react to a difference in rate, which was harmless in
  block R.

## Posttests lost in the pretested groups only

In block S the pretested groups also lost posttests by baseline, and the
unpretested groups lost none. No rule judges it. All effects are 0, with
200 per group. The treatment contrasts stayed unbiased under every
method (largest mean error 0.0033 SD). The pretest effects did not:

| Method | Center | At random, r = .5 | At random, r = .9 | By the pretest, r = .5 | By the pretest, r = .9 |
|:---|:---|---:|---:|---:|---:|
| Complete pretests | analyzed (default) | 0.178 (.0011), .369 | 0.322 (.0011), .009 | 0.177 (.0011), .379 | 0.320 (.0011), .012 |
| “indicator” | analyzed (default) | 0.178 (.0011), .371 | 0.322 (.0011), .009 | 0.177 (.0011), .381 | 0.320 (.0011), .012 |
| “drop” | analyzed (default) | 0.177 (.0012), .482 | 0.323 (.0012), .031 | 0.281 (.0012), .082 | 0.508 (.0011), .000 |
| No pretest | none | 0.178 (.0011), .368 | 0.322 (.0011), .009 | 0.177 (.0011), .378 | 0.320 (.0011), .012 |
| Complete pretests | observed | 0.000 (.0011), .956 | 0.001 (.0010), .950 | −0.001 (.0011), .955 | −0.001 (.0010), .949 |
| “indicator” | observed | 0.059 (.0011), .893 | 0.108 (.0010), .687 | 0.098 (.0011), .773 | 0.178 (.0010), .322 |
| “drop” | observed | 0.000 (.0013), .957 | 0.002 (.0012), .950 | 0.177 (.0012), .459 | 0.320 (.0011), .013 |

Pretest main effect when posttests are lost by baseline in the pretested
groups only: bias (MCSE), coverage, by how pretests were lost. {.table}

- **At the default center** (`"analyzed"`, the mean pretest of the
  pretested participants in the model) every method is biased alike,
  with complete pretests as much as with missing ones, and `"drop"` is
  worse when pretests are lost by their own value. The cause is the loss
  of posttests.
- **At the observed center** (`"observed"`, the mean of every observed
  pretest, with or without a posttest) the complete data are unbiased.
  The protocol expected the same of `"indicator"` when pretests are lost
  at random, and **that expectation was wrong**: `"indicator"` was
  biased by 0.06 SD at r = .5 and 0.11 at r = .9, with coverage of .893
  and .687. `"drop"` was unbiased there. The reason was worked out after
  the run (post hoc): moving the center corrects only the participants
  who have a pretest, so the share kept without one retains the bias of
  the default center (.33 × 0.178 = 0.059).

`"observed"` is meant for this pattern of lost posttests. With missing
pretests it removes the bias only under `"drop"`, and only when the
pretests were lost at random.

## The weighted forms

Carpenter and Kenward (2007, p. 42) prefer weighting the indicator
method. Rule D6 would have adopted it for r̂ above .6 if both weighted
forms had passed every rule. Both failed R1, R2, and R4.

| r | Lost | Loss | Posttests | Per group | Weighted: bias (MCSE) | Weighted: coverage | Weighted above .6: bias | “indicator”: bias |
|---:|:---|:---|:---|:---|---:|---:|---:|---:|
| .70 | 33% | P1 | none lost | 50 | 0.027 (.0009) | .948 | 0.026 | 0.000 |
| .70 | 33% | P1 | none lost | 200 | 0.027 (.0004) | .940 | 0.027 | 0.000 |
| .90 | 15% | P1 | none lost | 50 | 0.028 (.0005) | .944 | 0.028 | 0.000 |
| .90 | 15% | P1 | none lost | 200 | 0.028 (.0002) | .911 | 0.028 | 0.000 |
| .90 | 33% | L | none lost | 50 | 0.038 (.0009) | .939 | 0.038 | 0.003 |
| .90 | 33% | L | none lost | 200 | 0.037 (.0004) | .900 | 0.037 | 0.000 |
| .90 | 33% | L | lost by baseline | 50 | 0.024 (.0009) | .953 | 0.024 | 0.002 |
| .90 | 33% | L | lost by baseline | 200 | 0.023 (.0004) | .932 | 0.023 | −0.001 |
| .90 | 33% | MAR | none lost | 50 | 0.026 (.0008) | .949 | 0.026 | 0.001 |
| .90 | 33% | MAR | none lost | 200 | 0.027 (.0004) | .921 | 0.027 | 0.001 |
| .90 | 33% | P1 | none lost | 50 | 0.051 (.0008) | .920 | 0.051 | 0.001 |
| .90 | 33% | P1 | none lost | 200 | 0.051 (.0004) | .823 | 0.051 | 0.001 |
| .90 | 33% | P1 | lost by baseline | 50 | 0.030 (.0008) | .951 | 0.030 | 0.001 |
| .90 | 33% | P1 | lost by baseline | 200 | 0.029 (.0004) | .923 | 0.029 | 0.000 |

The scenarios in which the weighted forms fail rule R1, for Treatment \|
pretested: mean difference from the complete-data estimate, and
coverage. In all of them the treatment effect varies with the baseline.
{.table style="width:100%;"}

- **R1** failed in 14 scenarios (34 tests for each form), R2 in 2 tests
  for each, and R4 in 4 for each. 8 more coverages of each form are
  documented limitations (lowest .911).
- **The failures come from a treatment effect that varies with the
  baseline** (effects H, block G). Every scenario that fails R1 or R2
  has one. Of the four averages of each form that fail R4, two are over
  the scenarios with a varying effect, and two are over all scenarios
  with loss by the pretest, a third of which have one; the others
  average at most 0.00012 SD. Down-weighting the participants without a
  pretest moves the estimate toward the effect among those who have one.
- **The trade-off.** With a constant effect the weighted form was
  unbiased (within 0.003 SD of the complete data) and more precise. In
  the 40 such scenarios of block G with a third of the pretests lost at
  r = .9, the variance of `"indicator"` for `Treatment | pretested` was
  on average 1.59 times that of the weighted form (1.28 to 2.08).

## Mean imputation

Mean imputation passed every rule in blocks G and T, with no documented
limitation. It was not needed, because `"indicator"` passed. It was less
precise under selective loss: its variance for `Treatment | pretested`
was on average 1.21 times that of `"indicator"` when pretests were lost
by their own value, and 1.00 times at random. This ratio was computed
after the run from the stored standard errors.

## Failures and special cases

- **Missing estimates.** None in the gaussian blocks. For binary
  outcomes
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  withheld at most 17 of 5,000 intervals in a judged cell under
  `"indicator"`, and at most 8 with complete pretests. For counts at
  most 58 were counted as failures, all of which the protocol would not
  have counted ([below](#deviations-and-amendments)). By the rule for
  missing estimates a cell is a documented limitation from 84 on and
  fails from 320 on.
- **Exactly one participant kept.** The indicator then fits that person
  exactly, and the pretest effects have no HC3 standard error (see
  [`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).
  It happened in 1,059 data sets, all with 50 per group, 15% of the
  pretests lost, and lost posttests. In the scenarios where it was most
  common it happened in 47 to 71 of 5,000 replications; the protocol
  expected about 60.
- **Kept participants who share an outcome.** In logistic fits the
  indicator’s coefficient is then infinite, and
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  refits by a rule written for this case. The table gives how often it
  happened where the protocol had computed a rate.

| Lost | Loss | Posttests        | Observed | Expected |
|:-----|:-----|:-----------------|---------:|---------:|
| 15%  | MCAR | none lost        |       55 |       50 |
| 15%  | MCAR | lost by baseline |      156 |      130 |
| 15%  | P1   | none lost        |      551 |      550 |
| 15%  | P1   | lost by baseline |    1,402 |    1,450 |
| 33%  | MCAR | none lost        |        0 |        0 |
| 33%  | MCAR | lost by baseline |        0 |        1 |
| 33%  | P1   | none lost        |       13 |       10 |
| 33%  | P1   | lost by baseline |       95 |      115 |

Data sets, of 5,000, whose kept participants share an outcome: binary
outcomes, 50 per group, no effects. {.table}

The numbers of warnings by class are in `failures.csv`.

## What was expected, and what was found

The protocol stated its expectations before the run. They are not rules.

| Expected | Borne out | Found |
|:---|:---|:---|
| `"indicator"` unbiased, with coverage near .95, in blocks G and T | Yes | coverage .941 to .966 |
| `"drop"` biased for the pretest effects, about +0.18 at r = .5 with a third lost by the pretest; and for `Pretest x Treatment` when the effect varies | Yes | 0.18 to 0.21 with no lost posttests and 0.10 to 0.13 with lost ones; and 0.039 to 0.073 |
| No pretest: unbiased everywhere; least precise at r = .9 | In part | unbiased in blocks G, T, R, and D, and least precise at r = .9 in block G; in blocks B and C small errors, about those of complete pretests: at most 0.004 in risk, 0.029 in rate, and 0.017 in the log of a ratio, up to 3.9 MCSEs (complete pretests: 0.005, 0.033, and 0.017); in block S its pretest effects are biased like every method’s |
| Mean imputation: unbiased where `"indicator"` is, less precise under selective loss | Yes | variance ratio 1.21 under P1 |
| Weighted indicator: biased at r = .9 when the effect varies, about +0.05 | Yes | up to 0.051 |
| Loss that depends on the arm: `"indicator"` and mean imputation biased by about +0.12 at r = .5; `"drop"` and no pretest not, with a constant effect | Yes | 0.124 and 0.124 with 200 per group |
| The arm check: high power with 200 per group, low with 50 | Yes | .873 and .327 |
| Observed center, posttests lost in the pretested groups only, pretests lost at random: close to unbiased for complete pretests, `"drop"`, and `"indicator"` | **No** for `"indicator"` | 0.059 and 0.108 |
| The same, pretests lost by their own value: biased under every handling | Yes | `"drop"` 0.177 to 0.320, `"indicator"` 0.098 to 0.178 |
| Observed center, posttests lost alike in all groups (block G): biased | In part | complete pretests −0.36 to −0.17, `"indicator"` −0.30 to −0.08; `"drop"` near 0 under P1 with a third lost (−0.002 to 0.002), where two biases cancel, and −0.182 to −0.088 with 15% lost |

Expectations stated in the protocol. Bias is in SD. {.table}

## Deviations and amendments

**Deviations.** Two independent checks compared the run with the
protocol’s text. The run’s files are published unchanged;
[`deviations.csv`](https://github.com/JUhalt/solomonR/blob/master/vignettes/articles/missing-pretest-validation/deviations.csv)
gives the protocol’s values beside them, under the numbers used here.
The first two are departures from the text. No verdict changes.

1.  **The margin of R4 for risk and rate differences.** The protocol
    gives it as 0.005 of the outcome’s SD (0.00229 in risk, 0.00981 in
    rate). The run used 0.005 as it stands, in 12 of the 284 R4 tests of
    `"indicator"`. The largest averages were 0.00005 and 0.00019, so all
    pass either way.
2.  **Exactly one kept participant, counts.** The protocol does not
    count these replications as failures. The run did for 16 judged
    cells (4 scenarios), where the delta method gives no standard error
    for some treatment contrasts: up to 58 of 5,000, where the
    protocol’s count is 0. They were also left out of the bias. With
    them the mean difference moves by at most 0.00006.
3.  **An expectation that was wrong,** not a departure: `"indicator"` at
    the observed center
    ([above](#posttests-lost-in-the-pretested-groups-only)).
4.  **A pattern that no rule catches:** the coverage of the bootstrap
    intervals ([above](#indicator)).

**Amendments,** all posted before the run:

- [Amendment
  1](https://github.com/JUhalt/solomonR/issues/142#issuecomment-7970480513)
  (December 22, 2026) named the commit, set the replications of two
  agreement checks, listed the script’s readings of open points, and
  corrected three true values for counts by at most 0.0001.
- [Amendment
  2](https://github.com/JUhalt/solomonR/issues/142#issuecomment-7991488210)
  (December 23) changed how the merge uses memory and moved the commit
  to 85b4476.
- [Amendment
  3](https://github.com/JUhalt/solomonR/issues/142#issuecomment-7993316078)
  (December 23) reported the timing gate, a short run of every scenario
  for its computing time, and set 5,000 replications (projected 5.4
  hours against a limit of 12).

**Post hoc.** Not planned in the protocol: the count of low bootstrap
coverages with complete pretests, the comparison of the bootstrap with
the delta-method coverages, the reasons given for the results at the
observed center, the variance ratio of mean imputation to `"indicator"`,
and the averages of the weighted forms without the varying effect. No
rule was added or changed after the run.

## Limits

- The study covers equal group sizes of 50 and 200, normal errors, and
  the binary and count models above. It does not cover clustered
  designs, negative-binomial fits, covariates beyond the pretest,
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
  or
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md).
- Loss of *posttests* that differs between the arms is the subject of
  [issue \#143](https://github.com/JUhalt/solomonR/issues/143).
- Loss of pretests that depends on the arm was studied in one form, with
  a third lost and no lost posttests. The size of the bias elsewhere is
  not known.
- Coverage leaves out the replications with exactly one kept
  participant, where no standard error exists: at most 1.4% of a
  scenario.
- White and Thompson (2005) was not read in full; their result is cited
  from Carpenter and Kenward (2007). The weights estimate r̂ after
  removing each arm’s mean, which is the study’s own choice.
- With binary outcomes, separation of the indicator is handled by a rule
  derived for this package. The study checks its results, not the rule
  in general.

## What this means for users

- **Ask first whether losing a pretest can have depended on the arm.**
  If pretests were taken before assignment, or assignment was unknown
  when they were lost, `"indicator"` is supported by this study. If not,
  it can be badly wrong.
- **Read the comparison that the package prints.** It gives the pretest
  effects with these participants kept and with them dropped, and the
  check of the arms. In small studies that check has little power.
- **Where arm-dependent loss is plausible,** a fit without the pretest
  avoids this bias, at a cost in precision that grows with the
  correlation. Decide on it before seeing the results, or report it
  beside the main analysis.
- **For pretest effects, do not rely on `"drop"`** unless pretests were
  lost completely at random within each arm. If participants also lost
  posttests in the pretested groups only, the pretest effects are biased
  at the default center under any handling of the pretests.
- **State the handling** and the number of participants concerned.
  [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
  gives both.

## Reproducing the study

The study runs through the package’s [simulation
harness](https://github.com/JUhalt/solomonR/blob/master/tools/sim/README.md).
A short test run, from the root of a checkout:

``` sh
Rscript tools/sim/run-local.R --study missing-pretest --purpose test --reps 2 --out <empty folder>
```

The run used R 4.6.1 on GitHub’s runners on December 23, 2026, from
12:55 to 17:51 UTC, for 233 hours of computing. The [study’s
folder](https://github.com/JUhalt/solomonR/tree/master/vignettes/articles/missing-pretest-validation)
holds the scripts, every measure with its MCSE (`performance.csv.gz`,
compressed because the table has 47 MB), every test and verdict
(`decisions.csv`), the checks, the failures, and the timing gate. The
4,720 task files are archived outside the repository; `manifest.csv`
gives their checksums.

## References

Carpenter, J. R., & Kenward, M. G. (2007). *Missing data in randomised
controlled trials: A practical guide*. Health Technology Assessment
Methodology Programme.
<https://researchonline.lshtm.ac.uk/id/eprint/4018500>

Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in
clinical research: When and when not to use the missing-indicator method
for analysis. *Canadian Medical Association Journal, 184*(11),
1265–1269. <https://doi.org/10.1503/cmaj.110977>

Holm, S. (1979). A simple sequentially rejective multiple test
procedure. *Scandinavian Journal of Statistics, 6*(2), 65–70.
<https://www.jstor.org/stable/4615733>

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician, 54*(3), 217–224.
<https://doi.org/10.1080/00031305.2000.10474549>

MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
covariance matrix estimators with improved finite sample properties.
*Journal of Econometrics, 29*(3), 305–325.
<https://doi.org/10.1016/0304-4076(85)90158-7>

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

Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation.
*The American Statistician, 56*(1), 29–38.
<https://doi.org/10.1198/000313002753631330>

Welch, B. L. (1947). The generalization of “Student’s” problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. <https://doi.org/10.1093/biomet/34.1-2.28>

White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
baseline measurements in randomized trials. *Statistics in Medicine,
24*(7), 993–1007. <https://doi.org/10.1002/sim.1981>
