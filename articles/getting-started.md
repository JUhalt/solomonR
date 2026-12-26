# Getting Started: Analyzing a Solomon Four-Group Study

This guide is for graduate students and applied researchers who need to
analyze, interpret, and report a Solomon four-group study. It follows
one example from checking the data to writing up the results, and it
explains where each recommendation comes from. For the full origin,
assumptions, and limitations of every method, see
[`vignette("solomon-methods")`](https://juhalt.github.io/solomonR/articles/solomon-methods.md).

## The path through a Solomon study

This guide covers the analysis. The steps before and after it each have
their own article:

1.  **Decide** whether a Solomon design suits the question: [Should I
    Use a Solomon
    Design?](https://juhalt.github.io/solomonR/articles/should-i-use-a-solomon-design.html)
2.  **Plan** the sample size: [Planning a Solomon
    Study](https://juhalt.github.io/solomonR/articles/planning.html)
3.  **Analyze** the data: this guide, with the details of every method
    in
    [`vignette("solomon-methods")`](https://juhalt.github.io/solomonR/articles/solomon-methods.md).
4.  **Report** the design, the estimates, and the references: [Reporting
    a Solomon
    Study](https://juhalt.github.io/solomonR/articles/reporting.html)
5.  **Synthesize** published studies: [Reanalysis and
    Synthesis](https://juhalt.github.io/solomonR/articles/synthesis.html)

The historical analysis has its own place:

- [A History of the Solomon Design and Its
  Analysis](https://juhalt.github.io/solomonR/articles/history.html)
  tells how it developed.
- [`vignette("classic-solomon")`](https://juhalt.github.io/solomonR/articles/classic-solomon.md)
  shows how to reproduce it. It is kept for teaching and replication,
  not recommended for new studies.

``` r

library(solomonR)
```

## The design and its three questions

Solomon (1949) extended the pretest-posttest control-group design by
adding two groups that receive no pretest:

| Group | Pretest | Treatment | Posttest |
|:-----:|:-------:|:---------:|:--------:|
|   1   |   Yes   |    Yes    |   Yes    |
|   2   |   Yes   |    No     |   Yes    |
|   3   |   No    |    Yes    |   Yes    |
|   4   |   No    |    No     |   Yes    |

The four groups let a study ask three questions:

1.  **Does the treatment work?** Compare treatment with control.
2.  **Does taking the pretest change posttest scores?** Compare
    pretested with unpretested groups.
3.  **Does taking the pretest change the treatment effect?** This is
    *pretest sensitization*: the Pretest x Treatment contrast.

Sensitization should be tested rather than assumed. A systematic review
of ten Solomon four-group studies with behavioral outcomes found only
weak evidence that assessments interact with interventions, and
concluded that too few rigorous studies exist to say whether such
interactions occur (McCambridge et al., 2011).

`solomonR` answers the first and third questions with four contrasts in
mean posttest scores, always as treatment minus control:

| Contrast | Meaning |
|----|----|
| Treatment \| pretested | Treatment effect among pretested participants (Groups 1 vs. 2) |
| Treatment \| unpretested | Treatment effect among unpretested participants (Groups 3 vs. 4) |
| Pretest x Treatment | Difference between those two effects (sensitization) |
| ATE (avg over pretest) | The two effects averaged with equal weight |

It answers the second question, the pretest (testing) effect, with three
more, as pretested minus unpretested:

| Contrast | Meaning |
|----|----|
| Pretest effect \| control | Pretest effect among controls (Groups 2 vs. 4) |
| Pretest effect \| treated | Pretest effect among treated participants (Groups 1 vs. 3) |
| Pretest main effect | The two effects averaged with equal weight |

The two pretest effects differ by the Pretest x Treatment contrast, so
sensitization is also a pretest effect that depends on the treatment.
(These definitions hold for the default,
`sensitization_contrast = "adjusted"`; with `"unadjusted"`, Pretest x
Treatment comes from the model without the pretest and is not the
difference of the other rows.)

## The example data

`solomon_example` is a simulated study with 30 participants per group
and scores on a 0-100 scale. Because it was simulated, the truth is
known:

- the treatment effect is **5 points** in both pretest conditions, so
  there is **no sensitization** and the ATE is 5 points;
- taking the pretest raises posttest scores by **2 points**; and
- the pretest and posttest correlate at about 0.6.

``` r

data(solomon_example)
head(solomon_example)
#>   y_post treat pretested y_pre
#> 1     60     1         1    55
#> 2     71     1         1    42
#> 3     58     1         1    58
#> 4     54     1         1    34
#> 5     57     1         1    42
#> 6     45     1         1    38
```

Pretest scores are missing for Groups 3 and 4 by design: those
participants never took the pretest.

Every analysis function takes the same data arguments, in the same
order: the posttest `y_post`, the treatment indicator `treat` (1 =
treatment), the pretest indicator `pretested` (1 = pretested), and the
pretest `y_pre`. Pass them as vectors, or give a data frame as `data`
and name its columns. The columns need not have these names: with your
own data you might write
`fit_solomon_glm(score2, group, took_pretest, score1, data = mydata)`.

## Step 1: Check the design

Before fitting a model, confirm that all four groups are present, the
design indicators are coded 0/1, and missing values are the kind you
expect.

``` r

validate_solomon(y_post, treat, pretested, y_pre, data = solomon_example)
#> Solomon design validation: no errors found
#> 
#>  Group                   Cell  n Post missing Pre absent (design) Pre missing
#>      1   Pretested, treatment 30            0                   0           0
#>      2     Pretested, control 30            0                   0           0
#>      3 Unpretested, treatment 30            0                  30           0
#>      4   Unpretested, control 30            0                  30           0
#>  Pre unexpected
#>               0
#>               0
#>               0
#>               0
#> 
#> [NOTE] Cell sizes range from 30 to 30.
```

[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
separates pretests that are absent by design from incidental missing
values. Structurally absent pretests are never imputed: not giving the
pretest is the experimental manipulation. Incidental missing values have
their own supported responses (White & Thompson, 2005; Little & Rubin,
2019).

``` r

check_solomon_missing(y_post, treat, pretested, y_pre, data = solomon_example)
#> Solomon missingness check
#> Pattern: structural pretest absence only (expected in a Solomon design)
#> 
#>  Group                   Cell  n Post missing Pre absent (design) Pre missing
#>      1   Pretested, treatment 30            0                   0           0
#>      2     Pretested, control 30            0                   0           0
#>      3 Unpretested, treatment 30            0                  30           0
#>      4   Unpretested, control 30            0                  30           0
#>  Pre unexpected
#>               0
#>               0
#>               0
#>               0
#> 
#> Structural pretest absence (n = 60)
#>   Participants assigned to the unpretested groups were never pretested; the
#>   absence of a pretest is the experimental manipulation.
#>   Response: Do not impute. Use analyses that respect the design, such as
#>     fit_solomon_glm(), fit_solomon_ml(), fit_solomon_classic(), or SEM.
#>     Unlike planned missing-data designs, where unmeasured values exist and
#>     can be imputed, an imputed pretest here would describe a measurement that
#>     never occurred.
#>   Sources: Solomon (1949); Graham et al. (2006)
```

A schematic of the design, in the notation of Campbell and Stanley
(1963/1966), shows each group’s size and posttest mean, and flags any
group that is empty or too small to estimate its variability:

``` r

design_plot <- plot_solomon_design(y_post, treat, pretested, data = solomon_example)
design_plot
```

![Schematic of a Solomon four-group design. Each row is a group: R is
random assignment, O an observation, and X the treatment, in the order
randomized, pretest, treatment, posttest. Group 1: pretested, treatment:
R, O, X, O; n = 30; posttest mean 56.23. Group 2: pretested, control: R,
O, none, O; n = 30; posttest mean 54.50. Group 3: unpretested,
treatment: R, none, X, O; n = 30; posttest mean 54.73. Group 4:
unpretested, control: R, none, none, O; n = 30; posttest mean 51.10. The
groups have 30 participants
each.](getting-started_files/figure-html/design-plot-1.png)

## Step 2: See how the design was analyzed historically

Early treatments of the design analyzed posttest scores with a
two-by-two analysis of variance and moved on to further tests depending
on which earlier tests were significant (Campbell & Stanley, 1963/1966,
p. 25; Huck & Sandler, 1973). Walton Braver and Braver (1988) added a
meta-analytic combination, Test I.
[`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
reproduces this sequence and marks the tests the historical path reaches
with `[PATH]`.

``` r

classic <- fit_solomon_classic(y_post, treat, pretested, y_pre,
                               data = solomon_example)
classic
#> Classic Solomon analysis (historical teaching workflow)
#> -------------------------------------------------------
#> Selected pretested-group method: Test E (ancova)
#> Historical decision path (1988 flow): A -> D -> E -> H -> I
#> 
#> Historical Tests A-I
#> --------------------
#> All tests are shown below. Tests marked [PATH] were reached by
#> the historical decision sequence for these data.
#> 
#> [PATH] Test A: Pretest x Treatment interaction               F(1, 116) = 0.29, p = 0.589
#>        Test B: Treatment effect among pretested groups       F(1, 116) = 0.49, p = 0.486
#>        Test C: Treatment effect among unpretested groups     F(1, 116) = 2.14, p = 0.146
#> [PATH] Test D: Treatment main effect                         F(1, 116) = 2.34, p = 0.129
#> [PATH] Test E: ANCOVA treatment effect                       F(1, 57) = 0.59, p = 0.444
#>        Test F: Gain-score treatment effect                   F(1, 58) = 0.46, p = 0.499
#>        Test G: Repeated-measures Treatment x Time interaction F(1, 58) = 0.46, p = 0.499
#> [PATH] Test H: Posttest-only treatment effect                t(58) = 1.66, p = 0.103
#> [PATH] Test I: Walton Braver & Braver (1988) Stouffer combination Z = 1.69, p = 0.090 [E + H (ANCOVA + posttest-only)]
#> 
#> Historical interpretation
#> -------------------------
#> Historical pathway: no treatment test in the selected A-I sequence reaches the specified alpha level. 
#> 
#> Groups 3-4 effect size: Hedges g = 0.423, 95% CI [-0.086, 0.938] (noncentral t)
#> 
#> History/maturation check (historical; Mai et al., 2020)
#>   O6 - O1: control posttest vs. treated-group pretest: difference = 1.467, t(58) = 0.54, p = 0.590
#>   O6 - O3: control posttest vs. control-group pretest: difference = 1.533, t(58) = 0.61, p = 0.543
#> 
#> Caution: Test I, the Walton Braver & Braver (1988) Stouffer combination, is
#> reproduced for historical teaching and replication. Later simulation
#> work (see Sawilowsky et al., 1994) raised concerns about Type I error
#> for the conditional meta-analytic sequence; it is not the default
#> modern inferential recommendation in solomonR.
```

Here the sequence runs A -\> D -\> E -\> H -\> I: each treatment test is
nonsignificant, so the path keeps going until it reaches Test I.
Choosing the next test because the last one was not significant is
exactly the kind of conditional procedure that inflates Type I error. In
a Monte Carlo study, the sequence ending in Test I had an
experiment-wise Type I error rate nearly three times the nominal alpha
(Sawilowsky et al., 1994). The historical workflow is worth knowing, but
it should not be the primary analysis of a new study.

## Step 3: Fit the recommended analysis

Contemporary practice specifies one analysis and its target quantities
in advance (Lundberg et al., 2021). For a randomized Solomon study with
a continuous outcome,
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
estimates all the contrasts from a single model that adjusts for the
pretest in the groups that took it. It uses
heteroskedasticity-consistent (HC3) standard errors by default (Long &
Ervin, 2000; Hayes & Cai, 2007) with t tests on the residual degrees of
freedom.

``` r

fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
fit
#> Solomon GLM (unified model)
#> Formula: y ~ treat * pretested + pre_obs
#> Covariance: HC3 heteroskedasticity-consistent; t tests (df = 115)
#> 
#> Term             Est (SE)            t   df      p            95% CI
#> (Intercept)      51.100 (1.739)  29.39  115  <.001  [47.656, 54.544]
#> treat            3.633 (2.229)    1.63  115  0.106   [-0.782, 8.049]
#> pretested        3.420 (2.323)    1.47  115  0.144   [-1.182, 8.022]
#> pre_obs          0.598 (0.101)    5.91  115  <.001    [0.397, 0.798]
#> treat:pretested  -1.940 (3.168)  -0.61  115  0.541   [-8.214, 4.335]
#> 
#> Key contrasts             Est (SE)            t   df      p           95% CI  Wald R2
#> ATE (avg over pretest)    2.663 (1.584)    1.68  115  0.095  [-0.474, 5.801]    0.024
#> Pretest x Treatment       -1.940 (3.168)  -0.61  115  0.541  [-8.214, 4.335]    0.003
#> Treatment | pretested     1.693 (2.251)    0.75  115  0.453  [-2.765, 6.152]    0.005
#> Treatment | unpretested   3.633 (2.229)    1.63  115  0.106  [-0.782, 8.049]    0.023
#> Pretest effect | control  3.420 (2.383)    1.44  115  0.154  [-1.301, 8.141]    0.018
#> Pretest effect | treated  1.480 (2.396)    0.62  115  0.538  [-3.266, 6.226]    0.003
#> Pretest main effect       2.450 (1.789)    1.37  115  0.174  [-1.094, 5.994]    0.016
#> 
#> Wald R2: partial R-squared for conventional Gaussian OLS;
#> a Wald-based descriptive approximation when robust covariance is used.
#> pre_obs: the pretest, centered at the pretested participants' mean (49.600).
#> The pretest effects compare pretested and unpretested participants at that
#> score; their standard errors include the sampling variance of the mean, and
#> the coefficient of pretested treats it as fixed.
#> 
#> Pretest x Treatment unadjusted for the pretest (the 2 x 2 analysis of the
#>   posttests): -1.90, 95% CI [-8.97, 5.17]; adjusted (primary): -1.94
#>   [-8.21, 4.33].
```

Read the estimates from the table of key contrasts. The coefficient
table above it describes the model: the pretest enters as `pre_obs`,
centered at the pretested participants’ mean pretest of 49.60.

Compare the estimates with the truth. The true ATE is 5 points; this
sample estimates 2.7 points, with a 95% confidence interval from -0.5 to
5.8. The interval contains the true value, and it also contains zero, so
the test against zero is not significant (p = .095).

The true pretest effect is 2 points. The model compares the pretested
groups, at their mean pretest, with the unpretested groups, whose
expected pretest under random assignment is the same (Solomon, 1949,
p. 141); the pretested groups’ combined mean is its best estimate
(Solomon & Lessac, 1968, p. 147). Among controls it estimates 3.4
points, 95% CI \[-1.3, 8.1\], and averaged over treatment and control
2.4 points, 95% CI \[-1.1, 6.0\]. Both intervals contain the truth.

This is not a failure of the method. Estimates vary from sample to
sample, and with 30 participants per group this design has roughly 85%
power for the ATE and less for the treatment effect within each pretest
condition. About one study in seven with this design would miss the
effect. The confidence interval is the honest summary: it shows that
effects anywhere from about zero to about six points are compatible with
these data.

Planning the sample size in advance is how a study avoids this
situation.
[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
finds the smallest design that reaches a target power for each Solomon
estimand. Using the values that generated these data (a treatment effect
of 5 points, a posttest standard deviation of 10, and a pretest-posttest
correlation of 0.6), 90% power requires:

``` r

plan_solomon(power = 0.90, delta = 5, sens = 0, rho = 0.6, sigma = 10)
#>                  estimand true_effect n1 n2 n3 n4 total_n     power    basis
#> 1  ATE (avg over pretest)           5 35 35 35 35     140 0.9001254 analytic
#> 2     Pretest x Treatment           0 NA NA NA NA      NA        NA analytic
#> 3   Treatment | pretested           5 55 55 55 55     220 0.9011284 analytic
#> 4 Treatment | unpretested           5 86 86 86 86     344 0.9032300 analytic
#>   mcse target_power alpha
#> 1   NA          0.9  0.05
#> 2   NA          0.9  0.05
#> 3   NA          0.9  0.05
#> 4   NA          0.9  0.05
#>                                                          note
#> 1                                                            
#> 2 True effect is zero; no sample size gives power against it.
#> 3                                                            
#> 4
```

The sensitization row is empty because these data were generated without
sensitization, and no sample size gives power against a zero effect.
Detecting sensitization is far more demanding than detecting the average
effect, because the sensitization contrast has four times the sampling
variance of the ATE. Planning to detect sensitization of 5 points with
80% power:

``` r

plan_solomon(power = 0.80, delta = 5, sens = 5, rho = 0.6, sigma = 10,
             estimand = "sensitization")
#>              estimand true_effect  n1  n2  n3  n4 total_n     power    basis
#> 1 Pretest x Treatment           5 104 104 104 104     416 0.8019499 analytic
#>   mcse target_power alpha note
#> 1   NA          0.8  0.05
```

A Solomon study powered only for the ATE is usually underpowered for the
question the design exists to answer.
[`?plan_solomon`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
also shows how to trade pretested against unpretested participants when
pretesting is costly.

Power curves show the same planning problem across sample sizes, here
with a treatment effect of 5 points among unpretested participants and
sensitization of 5 points. Each cross marks the design
[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
returns for the target; the one for sensitization (Pretest x Treatment)
is the design planned above:

``` r

power_curves <- plot_power_solomon(
  n = seq(10, 150, by = 10), delta = 5, sens = 5, rho = 0.6, sigma = 10,
  target = 0.80
)
power_curves
```

![Power curves against the number of participants in the smallest cell,
one panel for each Solomon estimand (alpha = .05). ATE (avg over
pretest): power goes from .72 at 10 to \> .99 at 150 and reaches .80 at
12. Pretest x Treatment: power goes from .14 at 10 to .92 at 150 and
reaches .80 at 104. Treatment \| pretested: power goes from .75 at 10 to
\> .99 at 150 and reaches .80 at 12. Treatment \| unpretested: power
goes from .19 at 10 to .99 at 150 and reaches .80 at
64.](getting-started_files/figure-html/power-curves-1.png)

With `sens = 0`, the panel for sensitization would not show power: the
true effect would be 0, and the figure would label the flat line at .05
as the Type I error rate of the test.

## Step 4: Ask whether sensitization is negligible

The Pretest x Treatment estimate is -1.9 points (p = .541). A
nonsignificant result does **not** show that sensitization is absent. To
make that claim, use an equivalence test against a smallest effect size
of interest set *before* seeing the data (Lakens, 2017; Lakens et al.,
2018).

Suppose the researchers decided in advance that sensitization smaller
than half a standard deviation, 5 points on this test, would not matter:

``` r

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
```

The 90% confidence interval extends beyond the bounds, so these data can
neither show sensitization nor rule out sensitization as large as 5
points. “Inconclusive” is a legitimate and informative result; it tells
readers that a larger study would be needed to settle the question.

## See the data and the answers together

[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
draws the participants beside every contrast of the fit, each with its
own interval:

``` r

estimation_figure <- plot_solomon_estimation(fit, bounds = 5)
estimation_figure
```

![Solomon estimation plot in two panels: the participants analyzed,
around the adjusted mean of each group, and the estimates with their
intervals. Treatment \| pretested: 1.69, 95% CI −2.76 to 6.15; Treatment
\| unpretested: 3.63, 95% CI −0.78 to 8.05; ATE (avg over pretest):
2.66, 95% CI −0.47 to 5.80; Pretest effect \| treated: 1.48, 95% CI
−3.27 to 6.23; Pretest effect \| control: 3.42, 95% CI −1.30 to 8.14;
Pretest main effect: 2.45, 95% CI −1.09 to 5.99; Pretest x Treatment:
−1.94, 95% CI −8.21 to 4.33. Equivalence test of Pretest x Treatment:
inconclusive. No interval excludes
zero.](getting-started_files/figure-html/estimation-plot-1.png)

Panel A has a point for each participant. The pretested participants’
posttests are moved to the mean pretest, where the model compares the
groups, so that each bar is both the model’s adjusted mean and the mean
of its points. Panel B has the three questions in three blocks. In the
last block, Pretest x Treatment is written out as the difference between
the two treatment effects and between the two pretest effects, with the
bounds shaded and the 90% interval of the equivalence test as a thick
bar.

*What to read from it:* whether the interval of a row excludes zero, how
wide it is, and whether the thick bar lies within the bounds. *What not
to read from it:* sensitization from the two treatment effects. That one
of them excludes zero and the other does not is no evidence that they
differ (Gelman & Stern, 2006); the sensitization row tests that. The
bars of panel A have no intervals because no test of the fit is about
one group’s mean.

The figure is laid out for a width of 7 inches, and
`attr(estimation_figure, "height_in")` gives the height it needs, for
[`ggplot2::ggsave()`](https://ggplot2.tidyverse.org/reference/ggsave.html)
or `fig.height`.

[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
draws the same adjusted means as lines, which show the pattern of the
interaction at a glance: with sensitization, the lines are not parallel.
It cannot show whether that departure is more than chance, because the
intervals are of the means. Crosses are the observed means:

``` r

lines_figure <- plot_sensitization(fit)
lines_figure
```

![Line plot of the adjusted means, one line with a pretest and one
without, and the observed means as crosses. Pretested, control: 54.52,
95% CI 51.47 to 57.57; Pretested, treatment: 56.21, 95% CI 52.96 to
59.46; Unpretested, control: 51.10, 95% CI 47.66 to 54.54; Unpretested,
treatment: 54.73, 95% CI 51.97 to 57.50. Pretest x Treatment: −1.94 (95%
CI −8.21 to
4.33).](getting-started_files/figure-html/sensitization-plot-1.png)

[`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
draws panel B’s treatment contrasts alone, for a report with less room.

## Step 5: Check how the conclusions depend on the analysis

[`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
fits several analyses to the same data and lines up their estimates. In
a randomized experiment with a continuous outcome, they all target the
same contrasts; pretest adjustment changes precision rather than the
target (Lin, 2013).

``` r

compare_solomon_methods(
  y_post, treat, pretested, y_pre,
  methods = c("glm", "ml", "classic"),
  data = solomon_example
)
#> Solomon method comparison (continuous posttest; treatment minus control)
#> All rows target the same population contrasts; they differ in pretest
#> adjustment, variance assumptions, and reference distributions, which affect
#> precision rather than the target.
#> 
#> ATE (avg over pretest)
#>  Method                             Estimate 95% CI          Reference p    
#>  Unified GLM (HC3)                  2.663    [-0.474, 5.801] t(115)    0.095
#>  Maximum likelihood (Satterthwaite) 2.663    [-0.411, 5.738] t(115.0)  0.089
#>  Maximum likelihood (Wald)          2.663    [-0.314, 5.641] normal    0.080
#>  Classic Test D                     2.683    [-0.793, 6.160] t(116)    0.129
#> 
#> Pretest x Treatment
#>  Method                             Estimate 95% CI          Reference p    
#>  Unified GLM (HC3)                  -1.940   [-8.214, 4.335] t(115)    0.541
#>  Maximum likelihood (Satterthwaite) -1.940   [-8.088, 4.209] t(115.0)  0.533
#>  Maximum likelihood (Wald)          -1.940   [-7.895, 4.016] normal    0.523
#>  Classic Test A                     -1.900   [-8.853, 5.053] t(116)    0.589
#> 
#> Treatment | pretested
#>  Method                             Estimate 95% CI          Reference p    
#>  Unified GLM (HC3)                  1.693    [-2.765, 6.152] t(115)    0.453
#>  Maximum likelihood (Satterthwaite) 1.693    [-2.708, 6.095] t(57)     0.444
#>  Maximum likelihood (Wald)          1.693    [-2.506, 5.893] normal    0.429
#>  Classic Test B                     1.733    [-3.183, 6.650] t(116)    0.486
#>  Classic Test E (ANCOVA)            1.693    [-2.708, 6.095] t(57)     0.444
#>  Classic Test F (gain score)        1.667    [-3.239, 6.572] t(58)     0.499
#> 
#> Treatment | unpretested
#>  Method                             Estimate 95% CI          Reference p    
#>  Unified GLM (HC3)                  3.633    [-0.782, 8.049] t(115)    0.106
#>  Maximum likelihood (Satterthwaite) 3.633    [-0.754, 8.020] t(58)     0.103
#>  Maximum likelihood (Wald)          3.633    [-0.590, 7.857] normal    0.092
#>  Classic Test C                     3.633    [-1.283, 8.550] t(116)    0.146
#>  Classic Test H (posttest-only)     3.633    [-0.754, 8.020] t(58)     0.103
#> 
#> Methods:
#> - Unified GLM (HC3): adjustment = pretest (pretested groups); common residual
#>   variance; HC3 robust.
#> - Maximum likelihood (Satterthwaite): adjustment = pretest (pretested
#>   groups); separate residual variances by pretest condition; t with residual
#>   df, or Welch-Satterthwaite df for combined contrasts (Satterthwaite, 1946;
#>   Welch, 1947).
#> - Maximum likelihood (Wald): adjustment = pretest (pretested groups);
#>   separate residual variances by pretest condition; large-sample Wald
#>   inference (van Engelenburg, 1999).
#> - Classic Test D: adjustment = none; common residual variance; four-group
#>   model.
#> - Classic Test A: adjustment = none; common residual variance; four-group
#>   model.
#> - Classic Test B: adjustment = none; common residual variance; four-group
#>   model.
#> - Classic Test E (ANCOVA): adjustment = pretest (pretested groups only);
#>   common residual variance; pretested groups.
#> - Classic Test F (gain score): adjustment = gain score (pretested groups
#>   only); common residual variance; pretested groups.
#> - Classic Test C: adjustment = none; common residual variance; four-group
#>   model.
#> - Classic Test H (posttest-only): adjustment = none (unpretested groups
#>   only); common residual variance; unpretested groups.
#> 
#> Not compared:
#> - perm_solomon(): A randomization test of no treatment effect; it gives no
#>   interval for the contrast.
#> - Test I (Walton Braver & Braver, 1988): Combines one-tailed p-values from
#>   two tests; it does not estimate a contrast.
#> - fit_solomon_sem_latent(): Estimates contrasts on a latent-variable scale,
#>   not the observed posttest scale.
#> - Hedges' g (fit_solomon_classic()): A standardized mean difference, not a
#>   raw-scale contrast.
```

Several estimates are identical, but their intervals differ. The
maximum-likelihood analysis of van Engelenburg (1999),
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
uses t tests by default, with Welch-Satterthwaite degrees of freedom for
the contrasts that combine the pretested and unpretested groups
(Satterthwaite, 1946; Welch, 1947):

``` r

ml <- fit_solomon_ml(y_post, treat, pretested, y_pre, data = solomon_example)
ml
#> Solomon full-information maximum-likelihood model
#> -------------------------------------------------
#> Method: van Engelenburg (1999)
#> Inference: Satterthwaite (Satterthwaite, 1946; Welch, 1947; t with residual
#>   df within a pretest condition, Welch-Satterthwaite df for contrasts that
#>   combine them)
#> 
#> Centered pretest mean: 49.600
#> Residual SD, unpretested: 8.345 (ML); 8.488 (from the unbiased variance; used for SEs)
#> Residual SD, pretested:   8.298 (ML); 8.513 (from the unbiased variance; used for SEs)
#> 
#> Key Solomon estimands
#> ---------------------
#> ATE (avg over pretest)       2.663 (SE = 1.552), t(115.0) = 1.72, p = 0.089, 95% CI [-0.411, 5.738]
#> Pretest x Treatment          -1.940 (SE = 3.104), t(115.0) = -0.62, p = 0.533, 95% CI [-8.088, 4.209]
#> Treatment | pretested        1.693 (SE = 2.198), t(57) = 0.77, p = 0.444, 95% CI [-2.708, 6.095]
#> Treatment | unpretested      3.633 (SE = 2.192), t(58) = 1.66, p = 0.103, 95% CI [-0.754, 8.020]
#> Pretest effect | control     3.420 (SE = 2.345), t(144.2) = 1.46, p = 0.147, 95% CI [-1.215, 8.055]
#> Pretest effect | treated     1.480 (SE = 2.345), t(144.2) = 0.63, p = 0.529, 95% CI [-3.155, 6.115]
#> Pretest main effect          2.450 (SE = 1.758), t(163.7) = 1.39, p = 0.165, 95% CI [-1.021, 5.921]
#> 
#> Pretest effects: at the centered pretest mean, with standard errors that
#> include its sampling variance.
#> 
#> logLik = -424.53; optimizer convergence = 0
```

The large-sample Wald intervals that van Engelenburg described are
available with `inference = "wald"`. In the package’s simulation
validation, they were too narrow with fewer than 40 participants per
cell, and the printed output says so:

``` r

ml_wald <- fit_solomon_ml(y_post, treat, pretested, y_pre,
                          inference = "wald", data = solomon_example)
ml_wald
#> Solomon full-information maximum-likelihood model
#> -------------------------------------------------
#> Method: van Engelenburg (1999)
#> Inference: Wald (van Engelenburg, 1999; large-sample normal reference)
#> 
#> Centered pretest mean: 49.600
#> Residual SD, unpretested: 8.345 (ML; used for SEs)
#> Residual SD, pretested:   8.298 (ML; used for SEs)
#> 
#> Key Solomon estimands
#> ---------------------
#> ATE (avg over pretest)       2.663 (SE = 1.519), z = 1.75, p = 0.080, 95% CI [-0.314, 5.641]
#> Pretest x Treatment          -1.940 (SE = 3.039), z = -0.64, p = 0.523, 95% CI [-7.895, 4.016]
#> Treatment | pretested        1.693 (SE = 2.142), z = 0.79, p = 0.429, 95% CI [-2.506, 5.893]
#> Treatment | unpretested      3.633 (SE = 2.155), z = 1.69, p = 0.092, 95% CI [-0.590, 7.857]
#> Pretest effect | control     3.420 (SE = 2.299), z = 1.49, p = 0.137, 95% CI [-1.086, 7.926]
#> Pretest effect | treated     1.480 (SE = 2.299), z = 0.64, p = 0.520, 95% CI [-3.026, 5.986]
#> Pretest main effect          2.450 (SE = 1.726), z = 1.42, p = 0.156, 95% CI [-0.932, 5.832]
#> 
#> Pretest effects: at the centered pretest mean, with standard errors that
#> include its sampling variance.
#> 
#> logLik = -424.53; optimizer convergence = 0
#> Note: the smallest cell has 30 participants. In the package's simulation
#> validation, Wald intervals were too narrow with fewer than 40 participants
#> per cell; the default, inference = "satterthwaite", was calibrated. See
#> ?fit_solomon_ml.
```

## Step 6: Report the results

A report should state the design and group sizes, the estimand, the
analysis and how its uncertainty was computed, the estimate with its
confidence interval, and how sensitization was assessed. For these data:

> Participants were randomly assigned to the four groups of a Solomon
> four-group design (n = 30 per group). The primary analysis was a
> linear model of posttest scores with treatment, pretesting, their
> interaction, and the pretest score in the pretested groups, using HC3
> standard errors and t tests with 115 degrees of freedom. The
> equal-weighted average treatment effect was 2.7 points, 95% CI \[-0.5,
> 5.8\], p = .095. The Pretest x Treatment contrast was -1.9 points, 95%
> CI \[-8.2, 4.3\]. An equivalence test against a prespecified smallest
> effect of interest of 5 points was inconclusive.

[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
drafts such a paragraph, with the APA 7 references for exactly the
methods the analysis used. What was pre-specified must be supplied; the
helper never infers it, and the interpretation remains yours:

``` r

report_solomon(fit, design = list(prespecified = TRUE))
#> The design was a Solomon four-group design (Solomon, 1949), with 30, 30, 30,
#> and 30 participants analyzed in the pretested treatment, pretested control,
#> unpretested treatment, and unpretested control groups, respectively. The
#> analysis of pretest sensitization was pre-specified.
#> 
#> Posttest outcomes were analyzed with a linear model containing treatment,
#> pretesting, and their interaction, adjusting for the pretest score among
#> pretested participants (Lin, 2013; Newman et al., 1990), with HC3
#> heteroskedasticity-consistent standard errors (MacKinnon & White, 1985; Long
#> & Ervin, 2000).
#> 
#> The average treatment effect across pretest conditions was 2.66, 95% CI
#> [-0.47, 5.80], t(115) = 1.68, p = .095.
#> The Pretest x Treatment interaction (pretest sensitization) was -1.94, 95% CI
#> [-8.21, 4.33], t(115) = -0.61, p = .541.
#> The treatment effect among pretested participants was 1.69, 95% CI [-2.76,
#> 6.15], t(115) = 0.75, p = .453.
#> The treatment effect among unpretested participants was 3.63, 95% CI [-0.78,
#> 8.05], t(115) = 1.63, p = .106.
#> The pretest effect (pretested minus unpretested participants, at the
#> pretested participants' mean pretest score of 49.60) was 3.42 among control
#> participants, 95% CI [-1.30, 8.14], t(115) = 1.44, p = .154, and 1.48 among
#> treated participants, 95% CI [-3.27, 6.23], t(115) = 0.62, p = .538; their
#> average, the pretest main effect, was 2.45, 95% CI [-1.09, 5.99], t(115) =
#> 1.37, p = .174.
#> Unadjusted for the pretest (the 2 x 2 analysis of the posttests), the Pretest
#> x Treatment interaction was -1.90, 95% CI [-8.97, 5.17], t(116) = -0.53, p =
#> .596.
#> 
#> References
#> 
#> Lin, W. (2013). Agnostic notes on regression adjustments to experimental
#>     data: Reexamining Freedman's critique. The Annals of Applied Statistics,
#>     7(1), 295–318. https://doi.org/10.1214/12-AOAS583
#> 
#> Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
#>     standard errors in the linear regression model. The American
#>     Statistician, 54(3), 217–224.
#>     https://doi.org/10.1080/00031305.2000.10474549
#> 
#> MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
#>     covariance matrix estimators with improved finite sample properties.
#>     Journal of Econometrics, 29(3), 305–325.
#>     https://doi.org/10.1016/0304-4076(85)90158-7
#> 
#> Newman, I., Benz, C., & Williams, J. D. (1990). Alternatives in analyzing the
#>     Solomon four group design. Multiple Linear Regression Viewpoints, 17(2),
#>     91–103. https://ojs.lib.ua.edu/glmj/article/view/125
#> 
#> Solomon, R. L. (1949). An extension of control group design. Psychological
#>     Bulletin, 46(2), 137–150. https://doi.org/10.1037/h0062958
```

## A second example: when estimators disagree

In `solomon_example`, the pretested groups started out nearly identical
and the pretest predicted the posttest well, so different ways of using
the pretest agreed. The older `solomon_demo` data set shows what can
happen otherwise. Among its pretested participants, the treatment
group’s mean pretest is about 4.5 points higher by chance, and the
pretest and posttest are slightly *negatively* correlated.

``` r

data(solomon_demo)
demo_classic <- fit_solomon_classic(y_post, treat, pretested, y_pre,
                                    data = solomon_demo)
data.frame(
  analysis = c("Unadjusted (Test B)", "ANCOVA (Test E)", "Gain score (Test F)"),
  estimate = round(c(
    demo_classic$tests$B$result$estimate,
    demo_classic$tests$E$result$estimate,
    demo_classic$tests$F$result$estimate
  ), 2)
)
#>              analysis estimate
#> 1 Unadjusted (Test B)     5.52
#> 2     ANCOVA (Test E)     6.27
#> 3 Gain score (Test F)     1.05
```

All three estimate the treatment effect among pretested participants,
yet they disagree. A gain score subtracts the whole pretest difference,
which implicitly assumes a pretest-posttest slope of one; ANCOVA
estimates the slope from the data. In randomized studies ANCOVA has more
power than change scores (Van Breukelen, 2006), which is one reason the
recommended analysis adjusts for the pretest rather than analyzing
gains.

## Choosing an analysis

| Goal | Function | Why |
|----|----|----|
| Plan the study and register its analysis | [`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md), [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md) | Sample size, then an editable plan for preregistration |
| Check coding, groups, and missing data | [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md), [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md) | Catch problems before modeling |
| Primary analysis of a continuous outcome | [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md) | One prespecified model with explicit contrasts and HC3 standard errors |
| Participants nested in classrooms or sites | `fit_solomon_glm(robust = "CR2", cluster = ...)` | Cluster-robust small-sample tests (Pustejovsky & Tipton, 2018) |
| Test whether sensitization is negligible | [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md) | A nonsignificant test is not evidence of absence |
| Missing posttests | [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md), [`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md) | How far missing posttests would have to depart from missing at random to change a conclusion |
| Posttests on several occasions | [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md) | Valid when participants drop out depending on earlier scores |
| Several treatments and a control | `fit_solomon_glm(control = )` | One model for all the groups, with comparisons adjusted for their number |
| Inference that rests only on random assignment | [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md) | Randomization test of no treatment effect |
| Likelihood-based analysis | [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md) | Separate residual variances by pretest condition; Satterthwaite t tests by default |
| Outcomes measured by several items | [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md) | Latent contrasts under measurement invariance |
| Teach or reproduce the historical analysis | [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md) | Tests A-I and the historical decision path |
| See how conclusions depend on the analysis | [`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md) | Estimates and intervals side by side |

## Reading list

**Historical sources**

- Solomon (1949) introduced the design and the problem it solves.
- Campbell and Stanley (1963/1966, pp. 13, 24–25) placed it among the
  true experimental designs and described the posttest analysis of
  variance followed by ANCOVA.
- Huck and Sandler (1973) discussed appropriate analyses for the design.
- Walton Braver and Braver (1988) proposed combining the pretested and
  unpretested comparisons with Stouffer’s method (Test I).
- Sawilowsky et al. (1994) showed by simulation that the conditional
  sequence ending in Test I inflates experiment-wise Type I error.

**Contemporary methodology**

- Lundberg et al. (2021) explain why an analysis should begin by
  defining its estimand.
- Lin (2013) justifies regression adjustment in randomized experiments.
- Long and Ervin (2000) and Hayes and Cai (2007) recommend
  heteroskedasticity-consistent standard errors.
- Pustejovsky and Tipton (2018) describe small-sample inference for
  clustered data.
- Lakens (2017) and Lakens et al. (2018) introduce equivalence testing
  for psychological research.
- Van Breukelen (2006) compares ANCOVA with change scores.
- Little and Rubin (2019) and White and Thompson (2005) cover missing
  data, including missing baseline measurements in randomized trials.
- McCambridge et al. (2011) review the empirical evidence on whether
  research assessments sensitize participants.

All works cited in solomonR are listed, with notes on how the package
uses them, on the
[References](https://juhalt.github.io/solomonR/articles/references.html)
page.

## References

Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
quasi-experimental designs for research*. Rand McNally. (Original work
published 1963)

Gelman, A., & Stern, H. (2006). The difference between “significant” and
“not significant” is not itself statistically significant. *The American
Statistician, 60*(4), 328–331.
<https://doi.org/10.1198/000313006X152649>

Hayes, A. F., & Cai, L. (2007). Using heteroskedasticity-consistent
standard error estimators in OLS regression: An introduction and
software implementation. *Behavior Research Methods, 39*(4), 709–722.
<https://doi.org/10.3758/BF03192961>

Huck, S. W., & Sandler, H. M. (1973). A note on the Solomon 4-group
design: Appropriate statistical analyses. *The Journal of Experimental
Education, 42*(2), 54–55.
<https://doi.org/10.1080/00220973.1973.11011460>

Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362. <https://doi.org/10.1177/1948550617697177>

Lakens, D., Scheel, A. M., & Isager, P. M. (2018). Equivalence testing
for psychological research: A tutorial. *Advances in Methods and
Practices in Psychological Science, 1*(2), 259–269.
<https://doi.org/10.1177/2515245918770963>

Lin, W. (2013). Agnostic notes on regression adjustments to experimental
data: Reexamining Freedman’s critique. *The Annals of Applied
Statistics, 7*(1), 295–318. <https://doi.org/10.1214/12-AOAS583>

Little, R. J. A., & Rubin, D. B. (2019). *Statistical analysis with
missing data* (3rd ed.). Wiley. <https://doi.org/10.1002/9781119482260>

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician, 54*(3), 217–224.
<https://doi.org/10.1080/00031305.2000.10474549>

Lundberg, I., Johnson, R., & Stewart, B. M. (2021). What is your
estimand? Defining the target quantity connects statistical evidence to
theory. *American Sociological Review, 86*(3), 532–565.
<https://doi.org/10.1177/00031224211004187>

McCambridge, J., Butor-Bhavsar, K., Witton, J., & Elbourne, D. (2011).
Can research assessments themselves cause bias in behaviour change
trials? A systematic review of evidence from Solomon 4-group studies.
*PLoS ONE, 6*(10), Article e25223.
<https://doi.org/10.1371/journal.pone.0025223>

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. <https://doi.org/10.1080/07350015.2016.1247004>

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
<https://doi.org/10.2307/3002019>

Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
Meta-analysis and the Solomon four-group design. *The Journal of
Experimental Education, 62*(4), 361–376.
<https://doi.org/10.1080/00220973.1994.9944140>

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
<https://doi.org/10.1037/h0062958>

Solomon, R. L., & Lessac, M. S. (1968). A control group design for
experimental studies of developmental processes. *Psychological
Bulletin, 70*(3, Pt. 1), 145–150. <https://doi.org/10.1037/h0026147>

Van Breukelen, G. J. P. (2006). ANCOVA versus change from baseline had
more power in randomized studies and more bias in nonrandomized studies.
*Journal of Clinical Epidemiology, 59*(9), 920–925.
<https://doi.org/10.1016/j.jclinepi.2006.02.007>

van Engelenburg, G. (1999). *Statistical analysis for the Solomon
four-group design* (Research Report 99-06). University of Twente. ERIC.
<https://eric.ed.gov/?id=ED435692>

Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of
the Solomon four-group design: A meta-analytic approach. *Psychological
Bulletin, 104*(1), 150–154.
<https://doi.org/10.1037/0033-2909.104.1.150>

Welch, B. L. (1947). The generalization of “Student’s” problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. <https://doi.org/10.1093/biomet/34.1-2.28>

White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
baseline measurements in randomized trials. *Statistics in Medicine,
24*(7), 993–1007. <https://doi.org/10.1002/sim.1981>
