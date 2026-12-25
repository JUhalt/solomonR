# Validation Evidence

This page gathers the simulation studies that check `solomonR`’s
methods. Each study followed the ADEMP structure of Morris, White and
Crowther (2019):

- its aims, data-generating mechanisms, estimands, methods, performance
  measures, and tolerances were posted to a GitHub issue before any
  results were examined;
- its script, scenario definitions, and results are committed with its
  article.

The evidence covers the scenarios each study examined. It is not a
validation of every Solomon design: non-normal continuous errors and
incidental missing data are outside every study below unless a study
says otherwise. Binary and count outcomes, and cluster-randomized
designs, are covered by their own studies.

## Studies

[TABLE]

## Shared results format

Every study contributes to two tables, which are rebuilt from the study
folders by `validation-evidence/build-benchmarks.R` and can be
downloaded from the [package
repository](https://github.com/JUhalt/solomonR/tree/master/vignettes/articles/validation-evidence):

- **`studies.csv`** has one row per study:
  - the protocol and article;
  - scenario and replication counts;
  - the methods and estimands;
  - the package commit and R version;
  - the run dates;
  - the total number of failed fits.
- **`benchmarks.csv`** has one row per scenario, method, estimand, and
  performance measure:
  - the scenario’s design settings;
  - the value and its Monte Carlo standard error (MCSE);
  - the numbers of successful and failed fits (in the study of missing
    pretests, no fit failed: `n_failed` counts withheld bootstrap
    intervals, and estimates or standard errors that do not exist,
    except where the note says that they are not counted);
  - a note.

Two conventions keep the tables honest:

- **Failed fits** are counted separately from the performance measures
  and never silently dropped.
- **A measure a method cannot have** is listed with an empty value and a
  note giving the reason, rather than omitted. For example, the
  historical Test I has no analytic power benchmark, because it combines
  one-sided p-values.

One study is in `benchmarks.csv` in part. The study of missing pretests
has 359,720 rows of its own; the table takes the bias and coverage of
the analyses that the package offers, and the rejection rates of the
check of the arms. The rest is in that study’s `performance.csv.gz`.

## Maximum-likelihood inference

[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
was checked with both of its inference options, van Engelenburg’s (1999)
large-sample Wald inference and Satterthwaite inference with
Welch-Satterthwaite degrees of freedom (Satterthwaite, 1946; Welch,
1947), and with the unified GLM for comparison. The registered
tolerances:

- coverage between 0.940 and 0.960;
- Type I error for the sensitization test between 0.040 and 0.060;
- bias within 2 MCSE.

| Method | Mean coverage | Lowest coverage | Coverage within 0.940-0.960 | Mean Type I error |
|:---|:---|:---|:---|:---|
| GLM HC3 (t) | 0.955 | 0.938 | 81% | 0.044 |
| ML, Satterthwaite (default) | 0.950 | 0.931 | 96% | 0.051 |
| ML, Wald (van Engelenburg, 1999) | 0.932 | 0.860 | 48% | 0.066 |

Across all scenarios and contrasts; results by cell size are in the full
article. {.table}

The Wald intervals are too narrow in small samples, while Satterthwaite
inference was calibrated at every cell size studied. Satterthwaite
inference has therefore been the default since [issue
\#115](https://github.com/JUhalt/solomonR/issues/115), and printed
output notes when Wald inference is chosen with fewer than 40
participants per cell. See the [full
article](https://juhalt.github.io/solomonR/articles/ml-validation.html).

## Power simulation

[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
was checked against normal-theory benchmarks. The registered tolerances:

- Type I error between 0.040 and 0.060 wherever the true effect is zero;
- power within 0.02 of the analytic benchmark, or within 2 MCSE,
  whichever is larger.

| Method | Mean Type I error | Type I error within 0.040-0.060 | Power within tolerance of the benchmark |
|:---|:---|:---|:---|
| GLM (HC3, t) | 0.046 | 90% | 79% |
| 2x2 ANOVA interaction | 0.049 | 95% | 100% |
| Test I (Walton Braver & Braver, 1988) | 0.050 | 100% | no analytic benchmark |

Across all scenarios; results by allocation are in the full article.
{.table}

The 2x2 ANOVA interaction matched its benchmark in every scenario. The
GLM tests are conservative with 20 or fewer participants per cell,
following the HC3 standard errors the package uses by default. See the
[full
article](https://juhalt.github.io/solomonR/articles/power-validation.html).

## Sample-size planning

[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
was checked by re-simulating the designs it returns with the package’s
own GLM test. The registered criterion was that, from 30 participants
per cell, re-simulated power falls within 0.02 of the target.

| Smallest cell | Plans | Within 0.02 of the target | Mean difference | Failed fits |
|:--------------|------:|--------------------------:|:----------------|------------:|
| 30 or more    |    39 |                        37 | +0.000          |           0 |
| under 30      |    17 |                        14 | -0.005          |           0 |

Below 30 participants per cell, analytic plans run slightly short,
following the HC3 conservatism found for
[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md).
For small designs, `plan_solomon(method = "simulation")` plans for the
package’s own test directly. See the [full
article](https://juhalt.github.io/solomonR/articles/plan-validation.html).

## Binary outcomes

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
was checked on the risk-difference, risk-ratio, and odds-ratio scales,
with bootstrap and delta-method intervals, against the same registered
tolerances as above plus a model standard error within 10% of the
empirical one. A scenario in which more than 5% of datasets failed is
outside a method’s supported range.

| Method | Scale | Supported contrasts meeting every tolerance |
|:---|:---|:---|
| marginal_solomon(), delta method (HC3) | risk difference | 147 of 160 |
| marginal_solomon(), delta method (HC3) | log odds ratio | 81 of 160 |
| marginal_solomon(), delta method (HC3) | log risk ratio | 58 of 160 |
| marginal_solomon() without the pretest, delta method (HC3) | risk difference | 148 of 160 |
| marginal_solomon() without the pretest, delta method (HC3) | log odds ratio | 88 of 160 |
| marginal_solomon() without the pretest, delta method (HC3) | log risk ratio | 56 of 160 |
| marginal_solomon(), cell-stratified bootstrap | risk difference | 90 of 108 |
| marginal_solomon(), cell-stratified bootstrap | log odds ratio | 62 of 108 |
| marginal_solomon(), cell-stratified bootstrap | log risk ratio | 49 of 108 |

Across supported scenarios; results by design are in the full article.
{.table}

Risk differences are validated across the supported range. Risk ratios
and odds ratios are conservative with 20 to 50 participants per cell.
With 20 per cell and a control risk of 0.1, too many datasets have a
cell without events for any method. See the [full
article](https://juhalt.github.io/solomonR/articles/binary-validation.html).

## Count outcomes

Poisson fits of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
and the rate contrasts of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
were checked with and without overdispersion, against the same
tolerances as the binary study.

| Counts | Method | Scale | Supported contrasts meeting every tolerance |
|:---|:---|:---|:---|
| Poisson | fit_solomon_glm(family = poisson()), HC3 | log rate ratio, model contrast | 148 of 192 |
| Poisson | fit_solomon_glm(family = poisson()), model-based | log rate ratio, model contrast | 104 of 192 |
| Poisson | marginal_solomon(), delta method (HC3) | log rate ratio, marginal | 156 of 192 |
| Poisson | marginal_solomon(), delta method (HC3) | rate difference | 178 of 192 |
| overdispersed | fit_solomon_glm(family = poisson()), HC3 | log rate ratio, model contrast | 129 of 192 |
| overdispersed | fit_solomon_glm(family = poisson()), model-based | log rate ratio, model contrast | 0 of 192 |
| overdispersed | marginal_solomon(), delta method (HC3) | log rate ratio, marginal | 143 of 192 |
| overdispersed | marginal_solomon(), delta method (HC3) | rate difference | 162 of 192 |

Across supported scenarios; results by design are in the full article.
{.table}

Model-based standard errors fail under overdispersion, which is why the
package’s default is the robust covariance. See the [full
article](https://juhalt.github.io/solomonR/articles/count-validation.html).

### The negative-binomial option

The NB2 fit of `fit_solomon_glm(family = "negative_binomial")` was
checked on the same datasets, against the same tolerances.

| Counts | Method | Contrasts within the coverage and Type I tolerances |
|:---|:---|:---|
| Poisson | fit_solomon_glm(family = “negative_binomial”), HC3 | 176 of 192 |
| Poisson | fit_solomon_glm(family = “negative_binomial”), model-based | 125 of 192 |
| overdispersed | fit_solomon_glm(family = “negative_binomial”), HC3 | 147 of 192 |
| overdispersed | fit_solomon_glm(family = “negative_binomial”), model-based | 97 of 192 |

Log rate-ratio contrasts across supported scenarios. {.table}

The NB2 fit with HC3 did slightly better than robust Poisson with strong
overdispersion but fell short of the threshold fixed for recommending
it, so robust Poisson remains the recommendation. Its model-based
standard errors should not be used. See the [full
article](https://juhalt.github.io/solomonR/articles/count-validation.html#the-negative-binomial-option).

## Clustered designs

The cluster-level randomization tests of
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
were checked for Type I error in cluster-randomized Solomon designs,
with equal and unequal numbers of treated and control clusters, and
compared with the CR2 tests of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
The tolerance is a Type I error from 0.040 to 0.060.

| Allocation | Method | Within 0.040 to 0.060 | Largest Type I error |
|:---|:---|:---|:---|
| equal | fit_solomon_glm(robust = “CR2”), Satterthwaite t | 102 of 120 | 0.077 |
| equal | perm_solomon(), whole clusters, difference | 68 of 120 | 0.066 |
| equal | perm_solomon(), whole clusters, studentized | 71 of 120 | 0.065 |
| unequal | fit_solomon_glm(robust = “CR2”), Satterthwaite t | 87 of 120 | 0.076 |
| unequal | perm_solomon(), whole clusters, difference | 47 of 120 | 0.158 |
| unequal | perm_solomon(), whole clusters, studentized | 99 of 120 | 0.081 |

Null contrasts across both assignment mechanisms, both outcomes, and all
variance ratios. {.table}

The permutation tests are exact under the sharp null hypothesis; with
four clusters per arm they are conservative, because few allocations
exist. With unequal numbers of clusters and more variable treated
clusters, the unstudentized difference rejects far too often, as Gail et
al. (1996) found; the studentized statistic reduces but does not remove
that excess. CR2 tests exceed the nominal level with four clusters per
arm. See the [full
article](https://juhalt.github.io/solomonR/articles/cluster-validation.html).

### Marginal risk contrasts from clustered fits

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
on logistic fits with CR2 covariance was checked in the same two
cluster-randomized designs, against the coverage and Type I tolerances.

| Scale | Method | Contrasts within the coverage and Type I tolerances |
|:---|:---|:---|
| log odds ratio | marginal_solomon() on a CR2 fit, delta method, normal reference | 36 of 144 |
| log odds ratio | marginal_solomon() on a CR2 fit, delta method, Satterthwaite t | 137 of 144 |
| log risk ratio | marginal_solomon() on a CR2 fit, delta method, normal reference | 47 of 144 |
| log risk ratio | marginal_solomon() on a CR2 fit, delta method, Satterthwaite t | 111 of 144 |
| risk difference | Cluster-level summaries, separate-variances t (Hayes & Moulton, 2017) | 119 of 144 |
| risk difference | marginal_solomon() on a CR2 fit, delta method, normal reference | 28 of 144 |
| risk difference | marginal_solomon() on a CR2 fit, delta method, Satterthwaite t | 140 of 144 |

Both designs, all allocations, both intracluster correlations. {.table}

With Satterthwaite degrees of freedom, the intervals met the tolerances
for risk differences and odds ratios in almost every scenario and were
conservative for risk ratios with four clusters per cell or arm; a
normal reference was too liberal. See the [full
article](https://juhalt.github.io/solomonR/articles/cluster-marginal-validation.html).

## Historical Tests A-I

[`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
was checked against the published Type I error rates of the historical
sequence (Sawilowsky et al., 1994; Sawilowsky, 1996). Every condition is
a complete null, so each rate is a Type I error rate.

| Method | Experiment-wise Type I error |
|:---|:---|
| fit_solomon_classic(flow = “1988”), Test I one-tailed | 0.151 |
| fit_solomon_classic(flow = “1988”), Test I two-tailed | 0.137 |
| fit_solomon_classic(flow = “1995”), Test I one-tailed | 0.142 |
| fit_solomon_classic(flow = “1995”), Test I two-tailed | 0.135 |

Normal data, 30 per group; nominal alpha .05 at each step. {.table}

Tests A to H agreed with the published rates for normal data. Test I
rejected far more often than published, which a post hoc investigation
traced to the published studies’ computation of Test I. As defined, the
sequence falsely declares an effect nearly three times as often as its
nominal level. See the [full
article](https://juhalt.github.io/solomonR/articles/classic-validation.html).

## Latent contrasts: measurement invariance

[`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
reports two published criteria for each step of the invariance sequence:

- the scaled chi-square difference test (Satorra & Bentler, 2001);
- the change in fit, judged against Chen’s (2007) cutoffs.

The study asked whether either criterion is reliable enough in
Solomon-sized groups for
[`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
to refuse latent mean contrasts when it flags noninvariance. The table
gives the largest false-rejection rate of each criterion when invariance
holds.

| Criterion | 30 per group | 60 per group | 120 per group |
|:---|:---|:---|:---|
| both criteria | 0.135 | 0.097 | 0.063 |
| change in fit (Chen, 2007) | 0.400 | 0.301 | 0.075 |
| scaled chi-square difference (alpha = .05) | 0.144 | 0.100 | 0.080 |

Largest false-rejection rate across 3, 4, and 6 indicators and both
steps; tolerance .060. {.table style="width:100%;"}

No criterion kept false rejections at or below .060, so, under the rules
posted before the run,
[`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
warns rather than refuses when a criterion flags noninvariance. The
study also found that a pretest-induced shift common to both pretested
groups leaves the sensitization contrast unbiased, while a shift in one
group biases it. See the [full
article](https://juhalt.github.io/solomonR/articles/invariance-validation.html).

## Missing posttests

[`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
multiply imputes missing posttests and shifts the imputed values of each
group by an offset, the pattern-mixture sensitivity analysis of
Carpenter et al. (2023, section 10.3). The study generated posttests
missing at random and posttests whose missing values were shifted by
known offsets, and analyzed them with the true offsets. The table gives
the coverage of 95% intervals by group size.

| Per group | Lowest coverage | Highest coverage |
|----------:|:----------------|:-----------------|
|        30 | 0.946           | 0.967            |
|        60 | 0.947           | 0.960            |
|       120 | 0.942           | 0.959            |

Coverage of 95% intervals with the true offsets, over 4 contrasts and 8
scenarios per size; tolerance .940 to .960. {.table}

With 60 or more per group, coverage and Type I error were within
tolerance in every scenario; with 30 per group, intervals were
conservative. The pre-specified rule for validation was not met (84 of
96 cells, against 90%), so the functions stay experimental. The analyses
that assume missing at random biased the sensitization contrast by 0.10
to 0.16 SD when the departure was confined to one pretested group. See
the [full
article](https://juhalt.github.io/solomonR/articles/mi-validation.html).

## Longitudinal designs

[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
estimates the Solomon contrasts at each posttest occasion with a mixed
model for repeated measures (Mallinckrodt et al., 2008). The study
generated monotone dropout that depended on the last posttest (missing
at random) and compared the model with per-occasion complete-case
analyses. The table gives, for the treatment contrasts at the last
occasion under heavy dropout, the mean bias and the lowest coverage.

| Method | Mean bias (SD) | Lowest coverage |
|:---|:---|:---|
| fit_solomon_glm() per occasion on complete cases, HC3 | -0.072 | 0.927 |
| fit_solomon_mmrm(), Kenward-Roger | -0.004 | 0.941 |

Treatment contrasts at the third occasion, heavy dropout, 30 to 120 per
group. {.table}

With Kenward-Roger degrees of freedom, the model met every tolerance in
145 of 156 cells; the pre-specified rule for choosing the default also
required every cell with 60 or more per group and was not met, so the
function stays experimental. A covariance shared by all four groups
misstated the standard errors, which is why the function estimates it
separately for pretested and unpretested participants. See the [full
article](https://juhalt.github.io/solomonR/articles/mmrm-validation.html).

## Designs with several treatments

`fit_solomon_glm(control = )` fits one model to all the groups of a
design with several treatments, tests each Solomon contrast across the
conditions, and adjusts the comparisons by Holm’s procedure. The study
checked those tests as the package then computed them, and the bias and
coverage of the contrasts, with two or three treatments and 10 to 50
participants per group. With HC3 standard errors, the omnibus tests were
then Wald F tests on the HC3 covariance matrix: the Wald statistic over
the number of treatments, referred to the F distribution with the
residual degrees of freedom. The table gives the Type I error of each of
those tests. For a linear model,
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
has since replaced them by the small-sample tests of Pustejovsky and
Tipton (2018), so the table does not describe the omnibus tests that
such a fit gives now.

| Omnibus test                 | Mean Type I error | Highest |
|:-----------------------------|:------------------|:--------|
| Condition (avg over pretest) | 0.046             | 0.054   |
| Condition \| pretested       | 0.054             | 0.069   |
| Condition \| unpretested     | 0.055             | 0.066   |
| Pretest x Condition          | 0.046             | 0.055   |

The former omnibus tests of the joint model (Wald F tests on the HC3
covariance matrix), where the null hypothesis holds. {.table}

The familywise error rates of the Holm-adjusted comparisons were 0.012
to 0.059, and coverage of the 95% intervals of each treatment against
the control was 0.939 to 0.967. The pre-specified rule for error control
was not met: with three treatments and 10 participants per group, the
former omnibus tests of Condition \| pretested and Condition \|
unpretested rejected in up to 0.069 of replications. The analysis of
designs with several treatments is therefore labeled experimental. The
small-sample tests replaced the former tests for that reason, under an
amendment to the protocol that was posted on [issue
\#45](https://github.com/JUhalt/solomonR/issues/45) before any run of a
new study. That study has not yet run. Overlapping four-group analyses
of every pair of conditions, the published practice, found at least one
significant interaction in 0.111 to 0.217 of replications when no
treatment was sensitized. See the [full
article](https://juhalt.github.io/solomonR/articles/ngroup-validation.html).

## Missing pretests

Some pretested participants have a posttest but no pretest.
`missing_pretest = "indicator"` keeps them by the missing-indicator
method (Groenwold et al., 2012), and `"drop"` leaves them out. The study
compared both with the analysis of the same data before any pretest was
removed, for continuous, binary, and count outcomes and for two
treatments. Its rules allow for Monte Carlo error: bias within 0.02 SD
of the complete data, and no coverage both below .925 and more than .025
below that of the complete data.

| Contrast | Pretests | Analysis | Largest bias (SD) | Mean coverage | Lowest coverage |
|:---|:---|:---|:---|:---|:---|
| Treatment \| pretested | Loss does not depend on the arm | Complete pretests | 0.007 | 0.952 | 0.939 |
| Treatment \| pretested | Loss does not depend on the arm | “indicator” | 0.008 | 0.953 | 0.942 |
| Treatment \| pretested | Loss does not depend on the arm | “drop” | 0.072 | 0.949 | 0.742 |
| Treatment \| pretested | Loss does not depend on the arm | No pretest | 0.011 | 0.951 | 0.940 |
| Treatment \| pretested | Loss depends on the arm | Complete pretests | 0.003 | 0.950 | 0.946 |
| Treatment \| pretested | Loss depends on the arm | “indicator” | 0.249 | 0.578 | 0.077 |
| Treatment \| pretested | Loss depends on the arm | “drop” | 0.042 | 0.937 | 0.887 |
| Treatment \| pretested | Loss depends on the arm | No pretest | 0.003 | 0.950 | 0.945 |
| Pretest main effect | Loss does not depend on the arm | Complete pretests | 0.006 | 0.952 | 0.943 |
| Pretest main effect | Loss does not depend on the arm | “indicator” | 0.006 | 0.953 | 0.944 |
| Pretest main effect | Loss does not depend on the arm | “drop” | 0.361 | 0.750 | 0.007 |
| Pretest main effect | Loss does not depend on the arm | No pretest | 0.006 | 0.952 | 0.943 |
| Pretest main effect | Loss depends on the arm | Complete pretests | 0.002 | 0.951 | 0.947 |
| Pretest main effect | Loss depends on the arm | “indicator” | 0.002 | 0.952 | 0.947 |
| Pretest main effect | Loss depends on the arm | “drop” | 0.162 | 0.766 | 0.443 |
| Pretest main effect | Loss depends on the arm | No pretest | 0.002 | 0.951 | 0.947 |

Continuous outcomes, one treatment. The scenarios in which posttests
were lost in the pretested groups only are left out. {.table}

- **Loss that does not depend on the arm.** `"indicator"` passed every
  rule, so by the protocol it is to become the default for gaussian,
  logistic, and Poisson fits. This page changes no default: it was
  `"drop"` in the version studied, a new one is a separate change, and
  the help page of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  states that of the version you use. `"drop"`, which the rules did not
  judge, biases the pretest effects unless pretests are lost completely
  at random within each arm.
- **Loss that depends on the arm.** `"indicator"` is then badly biased
  for the treatment contrasts that use the pretest. The check of the
  arms in
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  detected that loss in 33% of studies with 50 participants per group
  and 87% with 200. The protocol described this case and did not judge
  it. The check kept its level in the study, so by the protocol it may
  now warn; that is a separate change too.
- **Posttests lost by baseline in the pretested groups only** bias the
  pretest effects at the default pretest center under every analysis,
  complete pretests included.

See the [full
article](https://juhalt.github.io/solomonR/articles/missing-pretest-validation.html),
which also reports the weighted forms that failed, the documented
limitations, and where the run departed from its protocol.

## Attrition by treatment arm

When the treatment changes who drops out before the posttest,
`Pretest x Treatment` adjusted for the pretest and the same contrast
unadjusted can disagree. The package reports both: for continuous
outcomes in the print of the fit, with I, the bias that the adjusted
test has if the pretested and the unpretested groups of each arm lose
the same kinds of participants, and for a logistic fit in
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
without I. The study knew in advance which test is right in each
scenario. Its rules allow for Monte Carlo error: a bias may not differ
from its predicted value, a test may not reject a true null hypothesis
in more than 5% of data sets, and a 95% interval for I may not miss I in
more than 5%.

| Loss of posttests | Right test, by design | Adjusted: bias (SD) | Adjusted: rejection rate | Unadjusted: bias (SD) | Unadjusted: rejection rate |
|:---|:---|:---|:---|:---|:---|
| At random, in every group (M0) | both | 0.000 | 0.049 | -0.001 | 0.050 |
| By baseline, in every group (M1) | both | 0.000 | 0.049 | 0.001 | 0.047 |
| By baseline in the control groups, at random in the treated groups (M2) | unadjusted | 0.179 | 0.199 | 0.001 | 0.053 |
| By baseline in the pretested control group only, at random elsewhere (M5) | adjusted | -0.003 | 0.054 | -0.181 | 0.193 |

Pretest x Treatment in four of the study’s mechanisms, true value 0, 200
participants per group, pretest-posttest correlation .5. {.table}

- **Bias and level.** None of the 526 tests of bias and none of the 274
  tests of the level found a departure.
- **The data cannot show which test is right.** The primary test has to
  be chosen before the data are seen.
- **The intervals for I failed.** The interval that treats the pretest’s
  slope as fixed (I-fixed), which the version studied prints, covered I
  too rarely in 26 of 48 tests. The one that adds the slope’s variance
  (I-delta) did so in 5 of 48, all with 50 participants per group. By
  the protocol,
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  and
  [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
  are to print I without an interval; that is a separate change.

The next table lists every condition in which an interval covered I too
rarely. The protocol calls those that are not material documented
limitations. The scenarios of
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
have two posttest occasions. The table names their loss before the first
one; some participants also lose the second posttest, depending on the
first.

| Tier | Function | Loss of posttests | n | Correlation | Quantity | Interval | Coverage (MCSE) |
|:---|:---|:---|:---|:---|:---|:---|:---|
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random (M2) | 50 | .5 | I | I-fixed | 0.8854 (0.0045) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control and treated groups by baseline, in opposite directions (M3) | 50 | .5 | I | I-fixed | 0.7918 (0.0057) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control and treated groups by baseline, in opposite directions (M3) | 50 | .8 | I | I-fixed | 0.9040 (0.0042) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control and treated groups by baseline, in opposite directions (M3) | 200 | .5 | I | I-fixed | 0.8070 (0.0056) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random and more often (M4) | 50 | .5 | I | I-fixed | 0.9092 (0.0041) |
| material | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | pretested control group by baseline, the others at random (M5) | 50 | .5 | I | I-fixed | 0.8898 (0.0044) |
| material | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 50 | .5 | I, occasion 1 | I-fixed | 0.8898 (0.0044) |
| material | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 50 | .5 | I, occasion 2 | I-fixed | 0.8176 (0.0055) |
| material | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 200 | .5 | I, occasion 2 | I-fixed | 0.8624 (0.0049) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random (M2) | 50 | .5 | I | I-delta | 0.9276 (0.0037) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random (M2) | 50 | .8 | I | I-fixed | 0.9364 (0.0035) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random (M2) | 200 | .5 | I | I-fixed | 0.9128 (0.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control and treated groups by baseline, in opposite directions (M3) | 50 | .8 | I | I-delta | 0.9340 (0.0035) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control and treated groups by baseline, in opposite directions (M3) | 200 | .8 | I | I-fixed | 0.9136 (0.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random and more often (M4) | 50 | .8 | I | I-fixed | 0.9368 (0.0034) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, treated groups at random and more often (M4) | 200 | .5 | I | I-fixed | 0.9150 (0.0039) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | pretested control group by baseline, the others at random (M5) | 50 | .5 | I | I-delta | 0.9296 (0.0036) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | pretested control group by baseline, the others at random (M5) | 50 | .8 | I | I-fixed | 0.9354 (0.0035) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | pretested control group by baseline, the others at random (M5) | 200 | .5 | I | I-fixed | 0.9106 (0.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, both treatments at random (T2a) | 50 | .5 | I, T1 vs C | I-fixed | 0.9178 (0.0039) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, both treatments at random (T2a) | 50 | .5 | I, T2 vs C | I-fixed | 0.9144 (0.0040) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, both treatments at random (T2a) | 200 | .5 | I, T1 vs C | I-fixed | 0.9238 (0.0038) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups by baseline, both treatments at random (T2a) | 200 | .5 | I, T2 vs C | I-fixed | 0.9286 (0.0036) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups and T1 by baseline, T2 at random (T2b) | 50 | .5 | I, T2 vs C | I-fixed | 0.9158 (0.0039) |
| documented | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | control groups and T1 by baseline, T2 at random (T2b) | 200 | .5 | I, T2 vs C | I-fixed | 0.9228 (0.0038) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 50 | .5 | I, occasion 1 | I-delta | 0.9336 (0.0035) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 50 | .5 | I, occasion 2 | I-delta | 0.9128 (0.0040) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 50 | .8 | I, occasion 1 | I-fixed | 0.9374 (0.0034) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 50 | .8 | I, occasion 2 | I-fixed | 0.9144 (0.0040) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 200 | .5 | I, occasion 1 | I-fixed | 0.9114 (0.0040) |
| documented | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | control groups by baseline, treated groups at random (M2) | 200 | .8 | I, occasion 2 | I-fixed | 0.9284 (0.0036) |

Coverage of the 95% intervals for the predicted bias I, where it departs
from .95. The correlation is that of the pretest and the first posttest.
{.table}

See the [full
article](https://juhalt.github.io/solomonR/articles/attrition-validation.html),
which also has the other contrasts, the power of both tests, and what
the study did not cover.

## Rerunning a study

The studies of missing pretests and of attrition by treatment arm ran
through the [simulation
harness](https://github.com/JUhalt/solomonR/blob/master/tools/sim/README.md),
which loads the package at a commit named in advance and records it as
`package_sha` in `run-information.csv`. What follows is about the other
studies. Their scripts record a commit with their results ([issue
\#152](https://github.com/JUhalt/solomonR/issues/152)), except two: the
post hoc investigation of Test I in the study of the historical Tests
A-I (`test-i-investigation.R`) and the agreement table of the study of
missing posttests (`mi-agreement.R`). In the study of designs with
several treatments, `ngroup-summarize.R` records the commits that
`ngroup-simulation.R` passes to it. The commit is:

- the environment variable `SOLOMONR_COMMIT`, when it is set and not
  empty;
- otherwise, when git is on the PATH, the copy is the top level of a git
  repository, as a clone is, git agrees to read that repository, and its
  `DESCRIPTION` names solomonR, the commit checked out there
  (`git rev-parse HEAD`);
- otherwise `NA`.

The copy is the package that the script loads: the nearest folder, at or
above the working directory, whose `DESCRIPTION` names a package, as
[`pkgload::load_all()`](https://pkgload.r-lib.org/reference/load_all.html)
finds it. The scripts of the maximum-likelihood, power, and sample-size
planning studies search from the folder given as their first argument,
the working directory by default, so they record the commit of the copy
given there. Only the copy decides which repository is used: the
variables `GIT_DIR` and `GIT_WORK_TREE`, which can point git at another
one, are ignored.

A copy downloaded with GitHub’s “Download ZIP”, or made with
`git archive`, contains no git repository, so a run from it records
`NA`. The validation-scripts workflow checks this case on every pull
request to master and every push to it: it runs the smoke mode of the
plan re-simulation script from a copy made with `git archive` outside
any repository, and fails unless the run records `NA` ([issue
\#162](https://github.com/JUhalt/solomonR/issues/162)). A run from a
copy unpacked inside another git repository, whose commit is not that of
the copy, also records `NA`, as do a run from a clone when git is not on
the PATH and a run from a clone that git refuses to read. By default,
git refuses a repository owned by another user, for example a clone
mounted into a container that runs as another user, unless git’s
`safe.directory` setting lists the repository. The scripts do not change
that setting, which is a security check. In such a run, set
`SOLOMONR_COMMIT` to record the commit.

To record the commit that a downloaded copy came from, set
`SOLOMONR_COMMIT` to it when running the script from the root of the
copy. The unpacked files do not contain the commit, so keep the
downloaded file or note the commit. A ZIP or tar file that `git archive`
makes from a commit stores the commit (Git Project, n.d.):
`unzip -z <file>.zip` prints it as the comment of the ZIP file,
`git get-tar-commit-id < <file>.tar` prints it from a tar file, and
`gzip -dc <file>.tar.gz | git get-tar-commit-id` prints it from a
compressed one. GitHub makes the “Download ZIP” file, and its other
source archives of a branch, tag, or commit, with `git archive` (GitHub,
n.d.). GitHub’s page does not say whether these files keep the commit.
On November 7, 2026, they did: `unzip -z` printed the commit from
GitHub’s ZIP file of master and from its ZIP file of the tag v0.4.0, and
`git get-tar-commit-id` printed it from its `.tar.gz` file of master. On
Windows, these commands run in Git Bash.

In a Unix shell:

``` sh
SOLOMONR_COMMIT=<commit> Rscript vignettes/articles/binary-validation/binary-simulation.R
```

In PowerShell:

``` powershell
$env:SOLOMONR_COMMIT = "<commit>"; Rscript vignettes/articles/binary-validation/binary-simulation.R
```

Each command runs the full binary study. In PowerShell, the variable
stays set for the rest of the session, so a later run there records the
same commit until the variable is removed with
`Remove-Item Env:SOLOMONR_COMMIT`.

The rule does not detect uncommitted changes. A run from a clone with
changes records the commit checked out, which does not contain them.
Such a run should set `SOLOMONR_COMMIT` to the commit and a description
of the changes, as the stored runs of the maximum-likelihood and power
studies did; the first recorded
`4e1d820 plus #22 draft (solomon_ml.R md5 b5adb4c9c901)`.

A script that checks its own computations against the package checks
them against the package it loads. The study of designs with several
treatments computed, for its fits with HC3 standard errors, the omnibus
tests that
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
gave then, and its agreement check holds at the commit that its run
information records for it (`agreement_commit`, 459d17d). The package
has since replaced those tests by small-sample tests ([issue
\#45](https://github.com/JUhalt/solomonR/issues/45)). A full run of
`ngroup-simulation.R` with the current package therefore records
differences in the omnibus p-values of those fits (`max_diff_omnibus_p`
for M1 and M2 in `agreement.csv`), as it must. The script’s smoke mode
leaves that comparison out and makes every other one.

## Adding a study

A new study joins this page by:

1.  posting its protocol to a GitHub issue before running;
2.  committing its script, `performance.csv` (or `performance.csv.gz`,
    when the table is too large to store as it is), and
    `run-information.csv` in a folder under `vignettes/articles/` whose
    name ends in `-validation`;
3.  adding a section for it to `validation-evidence/build-benchmarks.R`;
4.  if its script records a commit, copying the `validation_commit()`
    block of an existing study’s script into it unchanged, calling it
    with the folder that the script passes to
    [`pkgload::load_all()`](https://pkgload.r-lib.org/reference/load_all.html),
    and linking [Rerunning a study](#rerunning-a-study) from the study’s
    article, named after its folder (`binary-validation.Rmd` for
    `binary-validation/`).

`tests/testthat/test-validation-commit.R` checks step 4 for every script
with the block in a folder whose name ends in `-validation`.

All works cited in solomonR are listed, with notes on how the package
uses them, on the
[References](https://juhalt.github.io/solomonR/articles/references.md)
page.

## References

Carpenter, J. R., Bartlett, J. W., Morris, T. P., Wood, A. M.,
Quartagno, M., & Kenward, M. G. (2023). *Multiple imputation and its
application* (2nd ed.). Wiley. <https://doi.org/10.1002/9781119756118>

Chen, F. F. (2007). Sensitivity of goodness of fit indexes to lack of
measurement invariance. *Structural Equation Modeling: A
Multidisciplinary Journal, 14*(3), 464–504.
<https://doi.org/10.1080/10705510701301834>

Gail, M. H., Mark, S. D., Carroll, R. J., Green, S. B., & Pee, D.
(1996). On design considerations and randomization-based inference for
community intervention trials. *Statistics in Medicine, 15*(11),
1069–1092.
<https://doi.org/10.1002/(SICI)1097-0258(19960615)15:11%3C1069::AID-SIM220%3E3.0.CO;2-Q>

GitHub. (n.d.). *Downloading source code archives*. GitHub Docs.
Retrieved November 7, 2026, from
<https://docs.github.com/en/repositories/working-with-files/using-files/downloading-source-code-archives>

Git Project. (n.d.). *git-archive*. Git documentation. Retrieved
November 7, 2026, from <https://git-scm.com/docs/git-archive>

Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in
clinical research: When and when not to use the missing-indicator method
for analysis. *Canadian Medical Association Journal, 184*(11),
1265–1269. <https://doi.org/10.1503/cmaj.110977>

Mallinckrodt, C. H., Lane, P. W., Schnell, D., Peng, Y., & Mancuso, J.
P. (2008). Recommendations for the primary analysis of continuous
endpoints in longitudinal clinical trials. *Drug Information Journal,
42*(4), 303–319. <https://doi.org/10.1177/009286150804200402>

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
studies to evaluate statistical methods. *Statistics in Medicine,
38*(11), 2074–2102. <https://doi.org/10.1002/sim.8086>

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. <https://doi.org/10.1080/07350015.2016.1247004>

Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square
test statistic for moment structure analysis. *Psychometrika, 66*(4),
507–514. <https://doi.org/10.1007/BF02296192>

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
<https://doi.org/10.2307/3002019>

Sawilowsky, S. S. (1996, June 23). *Controlling experiment-wise Type I
error of meta-analysis in the Solomon four-group design* \[Paper
presentation\]. First International Conference on Multiple Comparisons,
Tel Aviv, Israel. <https://digitalcommons.wayne.edu/coe_tbf/29/>

Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
Meta-analysis and the Solomon four-group design. *The Journal of
Experimental Education, 62*(4), 361–376.
<https://doi.org/10.1080/00220973.1994.9944140>

van Engelenburg, G. (1999). *Statistical analysis for the Solomon
four-group design* (Research Report 99-06). University of Twente. ERIC.
<https://eric.ed.gov/?id=ED435692>

Welch, B. L. (1947). The generalization of “Student’s” problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. <https://doi.org/10.1093/biomet/34.1-2.28>
