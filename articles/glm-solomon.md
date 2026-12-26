# Modern Analysis of the Solomon Four-Group Design

## A unified approach

The Solomon four-group design is often introduced through a sequence of
separate analyses.

A modern alternative is to represent the four-group design in a single
model and estimate the scientifically relevant questions as explicit
contrasts.

For a continuous posttest outcome, the core model in `solomonR` is

``` math
Y =
\beta_0 +
\beta_T T +
\beta_P P +
\beta_{TP}(T \times P) +
\beta_X X_{\mathrm{obs}} +
\varepsilon,
```

where:

- $`T`$ indicates treatment assignment;
- $`P`$ indicates whether a participant was pretested;
- $`T \times P`$ represents pretest sensitization; and
- $`X_{\mathrm{obs}}`$ incorporates the pretest information available in
  the pretested groups.

`solomonR` then estimates four predefined Solomon contrasts from this
model.

## Structural missingness of the pretest

One unusual feature of the Solomon design deserves special attention.

Participants in Groups 3 and 4 were deliberately **not pretested**.
Their absent pretest values are therefore structurally missing by
design.

Simply placing the raw pretest variable into an ordinary regression
formula can cause complete-case deletion of Groups 3 and 4, destroying
the four-group design.

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
avoids this problem internally. For the optional pretest covariate, the
model uses the pretest score among pretested participants, centered at
their mean, and a design-safe value, 0, among participants for whom the
pretest was never administered. This is the model Newman et al. (1990)
proposed for the design, which they call a pseudo-analysis of covariance
(pp. 94, 98); they entered the pretest without centering it.

The pretest indicator remains in the model, so each group keeps its own
mean, and the four Solomon contrasts do not depend on the centering. The
`pretested` coefficient does: it compares the two control groups at the
pretested participants’ mean pretest, where Newman et al. took their
adjusted means (p. 101). Without centering, it would compare them at a
score of 0, which treats the unpretested participants as if they had
scored 0, the adjustment Newman et al. cautioned against (p. 98).

## Example data

``` r

library(solomonR)

data(solomon_example)

demo_preview <- head(
  solomon_example,
  6
)

demo_preview$y_post <- round(
  demo_preview$y_post,
  2
)

demo_preview$y_pre <- round(
  demo_preview$y_pre,
  2
)

knitr::kable(
  demo_preview,
  align = "rrrr"
)
```

| y_post | treat | pretested | y_pre |
|-------:|------:|----------:|------:|
|     60 |     1 |         1 |    55 |
|     71 |     1 |         1 |    42 |
|     58 |     1 |         1 |    58 |
|     54 |     1 |         1 |    34 |
|     57 |     1 |         1 |    42 |
|     45 |     1 |         1 |    38 |

## Fit the model

The unified model with HC3 heteroskedasticity-consistent covariance, the
default, is a sound starting point for continuous outcomes.

``` r

fit <- fit_solomon_glm(
  y_post, treat, pretested, y_pre,
  robust = "HC3",
  data = solomon_example
)

fit
```

    ## Solomon GLM (unified model)
    ## Formula: y ~ treat * pretested + pre_obs
    ## Covariance: HC3 heteroskedasticity-consistent; t tests (df = 115)
    ## 
    ## Term             Est (SE)            t   df      p            95% CI
    ## (Intercept)      51.100 (1.739)  29.39  115  <.001  [47.656, 54.544]
    ## treat            3.633 (2.229)    1.63  115  0.106   [-0.782, 8.049]
    ## pretested        3.420 (2.323)    1.47  115  0.144   [-1.182, 8.022]
    ## pre_obs          0.598 (0.101)    5.91  115  <.001    [0.397, 0.798]
    ## treat:pretested  -1.940 (3.168)  -0.61  115  0.541   [-8.214, 4.335]
    ## 
    ## Key contrasts             Est (SE)            t   df      p           95% CI  Wald R2
    ## ATE (avg over pretest)    2.663 (1.584)    1.68  115  0.095  [-0.474, 5.801]    0.024
    ## Pretest x Treatment       -1.940 (3.168)  -0.61  115  0.541  [-8.214, 4.335]    0.003
    ## Treatment | pretested     1.693 (2.251)    0.75  115  0.453  [-2.765, 6.152]    0.005
    ## Treatment | unpretested   3.633 (2.229)    1.63  115  0.106  [-0.782, 8.049]    0.023
    ## Pretest effect | control  3.420 (2.383)    1.44  115  0.154  [-1.301, 8.141]    0.018
    ## Pretest effect | treated  1.480 (2.396)    0.62  115  0.538  [-3.266, 6.226]    0.003
    ## Pretest main effect       2.450 (1.789)    1.37  115  0.174  [-1.094, 5.994]    0.016
    ## 
    ## Wald R2: partial R-squared for conventional Gaussian OLS;
    ## a Wald-based descriptive approximation when robust covariance is used.
    ## pre_obs: the pretest, centered at the pretested participants' mean (49.600).
    ## The pretest effects compare pretested and unpretested participants at that
    ## score; their standard errors include the sampling variance of the mean, and
    ## the coefficient of pretested treats it as fixed.
    ## 
    ## Pretest x Treatment unadjusted for the pretest (the 2 x 2 analysis of the
    ##   posttests): -1.90, 95% CI [-8.97, 5.17]; adjusted (primary): -1.94
    ##   [-8.21, 4.33].

The output contains model coefficients followed by the four principal
Solomon contrasts and the three pretest effects: pretested minus
unpretested participants among controls, among treated participants, and
on average. The pretest enters as `pre_obs`, centered at the pretested
participants’ mean, so the pretest effects compare the groups at that
score (see “The pretest effect” in
[`?fit_solomon_glm`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).

The contrasts can also be accessed directly, in `fit$effects` or with
`tidy(fit)`, which returns the same table:

``` r

effects_display <- fit$effects[
  ,
  c(
    "contrast",
    "estimate",
    "std.error",
    "statistic",
    "p.value",
    "r2"
  )
]

effects_display$estimate <- sprintf(
  "%.2f",
  effects_display$estimate
)

effects_display$std.error <- sprintf(
  "%.2f",
  effects_display$std.error
)

effects_display$statistic <- sprintf(
  "%.2f",
  effects_display$statistic
)

effects_display$p.value <- ifelse(
  effects_display$p.value < .001,
  "< .001",
  sub(
    "^0",
    "",
    sprintf(
      "%.3f",
      effects_display$p.value
    )
  )
)

effects_display$r2 <- sub(
  "^0",
  "",
  sprintf(
    "%.3f",
    effects_display$r2
  )
)

names(effects_display) <- c(
  "Contrast",
  "Estimate",
  "SE",
  "t",
  "p",
  "Wald R2"
)

knitr::kable(
  effects_display,
  align = c(
    "l",
    "r",
    "r",
    "r",
    "r",
    "r"
  )
)
```

| Contrast                  | Estimate |   SE |     t |    p | Wald R2 |
|:--------------------------|---------:|-----:|------:|-----:|--------:|
| ATE (avg over pretest)    |     2.66 | 1.58 |  1.68 | .095 |    .024 |
| Pretest x Treatment       |    -1.94 | 3.17 | -0.61 | .541 |    .003 |
| Treatment \| pretested    |     1.69 | 2.25 |  0.75 | .453 |    .005 |
| Treatment \| unpretested  |     3.63 | 2.23 |  1.63 | .106 |    .023 |
| Pretest effect \| control |     3.42 | 2.38 |  1.44 | .154 |    .018 |
| Pretest effect \| treated |     1.48 | 2.40 |  0.62 | .538 |    .003 |
| Pretest main effect       |     2.45 | 1.79 |  1.37 | .174 |    .016 |

Most analyses in the package return their contrasts in an `effects`
table with one order of columns and one set of contrast labels, beside
the confidence level `conf_level`. The help page
[`?solomon_output`](https://juhalt.github.io/solomonR/reference/solomon_output.md)
lists them, describes the columns and the labels, and says which parts
of a result are stable.

## The four Solomon estimands

### Average treatment effect

The reported ATE is the treatment effect averaged equally over the two
pretest conditions:

``` math
ATE =
\beta_T +
\frac{1}{2}\beta_{TP}.
```

This distinction is important.

With the unpretested condition used as the reference group, $`\beta_T`$
by itself is the treatment effect among **unpretested** participants. It
is not the equal-weighted Solomon ATE.

### Pretest x Treatment

The sensitization contrast is

``` math
\beta_{TP}.
```

It asks whether the treatment effect differs according to whether the
pretest was administered.

A statistically nonsignificant interaction should not be interpreted as
proof that sensitization is absent. The equivalence test described below
addresses that stronger question.

### Treatment effect among pretested participants

The treatment effect among participants who received the pretest is

``` math
\beta_T + \beta_{TP}.
```

### Treatment effect among unpretested participants

The treatment effect among participants who did not receive the pretest
is

``` math
\beta_T.
```

Together, these contrasts describe both the treatment effect and its
possible modification by pretesting.

## Why HC3?

The `robust` argument controls covariance estimation.

``` r

fit_solomon_glm(
  y_post,
  treat,
  pretested,
  y_pre,
  robust = "none"
)

fit_solomon_glm(
  y_post,
  treat,
  pretested,
  y_pre,
  robust = "HC3"
)
```

HC3, the default, provides heteroskedasticity-consistent standard errors
(MacKinnon & White, 1985). Long and Ervin (2000) recommend HC3 when the
sample is below about 250, and Hayes and Cai (2007) recommend
heteroskedasticity-consistent standard errors as routine practice. The
Solomon design adds its own reason: adjusting for the pretest reduces
residual variance only in the pretested groups, so the unified model is
heteroskedastic whenever the pretest predicts the posttest.

For Gaussian models, tests and confidence intervals use the t
distribution with residual degrees of freedom, with or without robust
covariance; binomial and Poisson models use the normal distribution. The
`df`, `conf.low`, and `conf.high` columns of `fit$effects` record the
reference distribution and interval for each contrast, and `conf_level`
sets the confidence level.

A CR2 covariance option is also available for clustered data:

``` r

fit_solomon_glm(
  y_post,
  treat,
  pretested,
  y_pre,
  robust = "CR2",
  cluster = cluster_id
)
```

CR2 combines the bias-reduced cluster-robust covariance estimator (Bell
& McCaffrey, 2002) with Satterthwaite degrees of freedom for each
coefficient and contrast (Pustejovsky & Tipton, 2018). The degrees of
freedom are reported in the `df` column and can be small when there are
few clusters.

## Is sensitization negligible?

A nonsignificant Pretest x Treatment contrast does not show that
sensitization is absent. An equivalence test asks a different question:
can effects at least as large as the smallest effect size of interest
(SESOI) be rejected?
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
performs the two one-sided tests (TOST) procedure (Lakens, 2017).

The bounds must be set before the data are examined. Suppose that,
before collecting data, the researchers noted that prior studies with
this measure reported a posttest standard deviation of about 10 points,
and decided that sensitization smaller than half a standard deviation (5
points) would be negligible.

``` r

equivalence_solomon(fit, bounds = 5)
```

    ## Solomon equivalence test (TOST)
    ## Contrast: Pretest x Treatment, adjusted for the pretest
    ## Equivalence bounds (outcome units): [-5.000, 5.000]; alpha = 0.05
    ## Inference: HC3 heteroskedasticity-consistent; t tests (df = 115)
    ## 
    ## Estimate = -1.940 (SE = 3.168)
    ## 90% CI [-7.193, 3.313] (equivalence); 95% CI [-8.214, 4.335] (test against zero)
    ## 
    ## Lower bound test:   t(115) = 0.97, p = 0.168
    ## Upper bound test:   t(115) = -2.19, p = 0.015
    ## Equivalence (TOST): p = 0.168
    ## Test against zero:  t(115) = -0.61, p = 0.541
    ## 
    ## Conclusion: Inconclusive: the contrast is neither different from zero nor
    ##   statistically equivalent.
    ## Equivalence bounds must be justified and fixed before the data are examined;
    ## see ?equivalence_solomon.

With 30 participants per group, the 90% confidence interval still
extends beyond the bounds, so the result is inconclusive: these data can
neither detect sensitization nor rule out sensitization of that size.
Equivalence tests need adequate power of their own (Lakens, 2017), so
equivalence bounds belong in study planning.

## A binary outcome on its own scale

With a binary outcome and the logit link, the contrasts are log odds
ratios. With a pretest in the model, some of them do not compare like
with like, because the odds ratio is noncollapsible (Daniel et al.,
2021), and
[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
marks those with a section sign.
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
gives the same questions as differences between risks, and the figure
draws them when it is given the result:

``` r

passed <- transform(solomon_example, passed = as.integer(y_post > 55))
binary_fit <- suppressWarnings(
  fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = passed)
)
risks <- marginal_solomon(binary_fit, method = "delta")
binary_figure <- plot_solomon_estimation(binary_fit, marginal = risks)
binary_figure
```

![Solomon estimation plot in two panels: the observed proportion of each
group, with its risk from marginal_solomon(), and the estimates with
their intervals. Treatment \| pretested: 0.04, 95% CI −0.17 to 0.25;
Treatment \| unpretested: 0.23, 95% CI −0.02 to 0.48; ATE (avg over
pretest): 0.14, 95% CI −0.03 to 0.30; Pretest effect \| treated: 0.00,
95% CI −0.24 to 0.25; Pretest effect \| control: 0.20, 95% CI −0.04 to
0.44; Pretest main effect: 0.10, 95% CI −0.08 to 0.28; Pretest x
Treatment: −0.19, 95% CI −0.52 to 0.13. No interval excludes
zero.](glm-solomon_files/figure-html/binary-figure-1.png)

Panel A shows the observed proportion of each group with its count, and
as bars the model’s standardized risks, whose differences are panel B. A
mark beside its bar is not an error: the model standardizes the
pretested groups’ risks over the pretest. The figure cannot show how
well the logistic model fits; it shows the four proportions, which are
the whole of the data when the pretest is left aside. The result of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
is given to the figure rather than computed by it, because its bootstrap
draws random numbers.

## Wald-based partial R-squared

For Gaussian models,
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
reports a Wald-based partial $`R^2`$ for each one-degree-of-freedom
contrast.

With conventional Gaussian OLS covariance,

``` math
R^2_{\mathrm{partial}} =
\frac{t^2}{t^2 + df_{\mathrm{residual}}}.
```

When a robust covariance estimator such as HC3 is used, `solomonR`
applies the same transformation to the robust Wald statistic. In that
case the result should be interpreted as a **descriptive Wald-based
approximation**, not an exact decomposition of model variance.

For conventional Gaussian fits (`robust = "none"`), `r2_lo` and `r2_hi`
give a confidence interval from the noncentral F distribution (Steiger,
2004). No interval is reported with robust covariance, because that
pivot no longer applies.

``` r

r2_display <- fit$effects[
  ,
  c(
    "contrast",
    "r2"
  )
]

r2_display$r2 <- sub(
  "^0",
  "",
  sprintf(
    "%.3f",
    r2_display$r2
  )
)

names(r2_display) <- c(
  "Contrast",
  "Wald R2"
)

knitr::kable(
  r2_display,
  align = c("l", "r")
)
```

| Contrast                  | Wald R2 |
|:--------------------------|--------:|
| ATE (avg over pretest)    |    .024 |
| Pretest x Treatment       |    .003 |
| Treatment \| pretested    |    .005 |
| Treatment \| unpretested  |    .023 |
| Pretest effect \| control |    .018 |
| Pretest effect \| treated |    .003 |
| Pretest main effect       |    .016 |

## Diagnostics

The package provides design-relevant diagnostics through
[`check_solomon_assumptions()`](https://juhalt.github.io/solomonR/reference/check_solomon_assumptions.md).

``` r

checks <- with(
  solomon_example,
  check_solomon_assumptions(
    y_post,
    treat,
    pretested,
    y_pre
  )
)

checks
```

    ## Solomon assumption diagnostics (descriptive)
    ##   Equal variance, four posttest cells (Brown-Forsythe) p = 0.147
    ##   Equal variance, unpretested cells (Brown-Forsythe)   p = 0.297
    ##   Normality within cells (Shapiro-Wilk, smallest p)    p = 0.006
    ##   Homogeneous slopes, pretested groups (Treat x Pre)   p = 0.108
    ## 
    ## These p-values describe the data; they are not gates for choosing an
    ## analysis. Selecting a test because a preliminary assumption test was or
    ## was not significant can distort Type I error rates (Zimmerman, 2004).
    ## HC3 robust standard errors are a reasonable default for the unified GLM
    ## regardless of these results (Long & Ervin, 2000). A small slope p-value
    ## suggests the treatment effect in pretested groups depends on the pretest
    ## score, which is substantively informative.

These include variance checks, cell-level distribution summaries, and
assessment of ANCOVA slope homogeneity.

Diagnostics should inform analysis choices rather than be treated as a
mechanical series of pass/fail gates.

## Randomization-based inference

If treatment assignment was genuinely randomized within the Solomon
pretesting conditions, treatment-label permutation provides another
inferential approach.

``` r

perm <- perm_solomon(
  fit,
  contrast = "ATE (avg over pretest)",
  reps = 1000,
  seed = 42,
  return_dist = TRUE
)

perm
```

    ## Solomon randomization test
    ## --------------------------
    ## Contrast: ATE (avg over pretest)
    ## Estimate: 2.66
    ## Observed studentized statistic: z = 1.68
    ## Permutation p = .097
    ## Permutations used: 1000 of 1000
    ## Permutation distribution retained (1000 draws); use plot_perm() to visualize it.

[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
shuffles treatment labels **within pretest strata**, among the
participants in the model. This preserves the number of treated and
control participants within the pretested and unpretested portions of
the design.

The test uses an HC3-studentized statistic.

Its Monte Carlo p-value uses a finite-simulation correction:

``` math
p =
\frac{B_{\mathrm{extreme}} + 1}
     {B_{\mathrm{valid}} + 1}.
```

This prevents an estimated permutation p-value of exactly zero.
$`B_{\mathrm{valid}}`$ is the number of permutations used, and
$`B_{\mathrm{extreme}}`$ the number whose statistic is at least as
extreme as the observed one, ties included. A permutation that empties
an arm (no events, or only events, in a cell the contrast uses),
separates the outcome, or leaves both arms constant has an infinite
statistic: it is used, and it counts as at least as extreme as any
other. The help page,
[`?perm_solomon`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
gives the rules for ties and for such permutations.

The null distribution can be visualized with
[`plot_perm()`](https://juhalt.github.io/solomonR/reference/plot_perm.md).
The test is two-sided, so dashed lines mark plus and minus the observed
statistic, and the filled bars beyond them hold the
$`B_{\mathrm{extreme}}`$ statistics that the p-value counts:

``` r

perm_figure <- plot_perm(perm)
perm_figure
```

![Histogram of 1000 permuted studentized statistics for ATE (avg over
pretest), from −3.42 to 3.49. Dashed lines mark the observed value,
1.68, and the same value with the opposite sign. 9.6% of the permuted
statistics (96) are at least as extreme and are filled, so the
permutation p-value is
.097.](glm-solomon_files/figure-html/perm-plot-1.png)

Randomization inference is justified by the assignment mechanism, not
merely by a small sample size. If treatment was randomized at the
cluster level, permutation must likewise occur at the cluster level. For
fits with a `cluster` variable,
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
permutes whole clusters:

``` r

fit_cl <- fit_solomon_glm(
  y_post, treat, pretested, y_pre,
  robust = "CR2",
  cluster = cluster_id
)

perm_solomon(fit_cl, contrast = "Treatment | unpretested")
```

Two assignment mechanisms are supported: whole clusters assigned to the
four Solomon conditions, and treatment assigned to clusters with
pretesting assigned to participants within them. The statistic is built
from covariate-adjusted cluster-level summaries, each cluster counts
once, and small designs are enumerated exactly (Gail et al., 1996; Hayes
& Moulton, 2017). Designs that assign treatment to participants within
clusters are refused. The help page,
[`?perm_solomon`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
gives the details and the simulation evidence.

## A likelihood-based alternative

[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
provides a full-information maximum-likelihood analysis inspired by van
Engelenburg’s treatment of the Solomon four-group design.

``` r

ml <- with(
  solomon_example,
  fit_solomon_ml(
    y_post,
    treat,
    pretested,
    y_pre
  )
)

ml
```

    ## Solomon full-information maximum-likelihood model
    ## -------------------------------------------------
    ## Method: van Engelenburg (1999)
    ## Inference: Satterthwaite (Satterthwaite, 1946; Welch, 1947; t with residual
    ##   df within a pretest condition, Welch-Satterthwaite df for contrasts that
    ##   combine them)
    ## 
    ## Centered pretest mean: 49.600
    ## Residual SD, unpretested: 8.345 (ML); 8.488 (from the unbiased variance; used for SEs)
    ## Residual SD, pretested:   8.298 (ML); 8.513 (from the unbiased variance; used for SEs)
    ## 
    ## Key Solomon estimands
    ## ---------------------
    ## ATE (avg over pretest)       2.663 (SE = 1.552), t(115.0) = 1.72, p = 0.089, 95% CI [-0.411, 5.738]
    ## Pretest x Treatment          -1.940 (SE = 3.104), t(115.0) = -0.62, p = 0.533, 95% CI [-8.088, 4.209]
    ## Treatment | pretested        1.693 (SE = 2.198), t(57) = 0.77, p = 0.444, 95% CI [-2.708, 6.095]
    ## Treatment | unpretested      3.633 (SE = 2.192), t(58) = 1.66, p = 0.103, 95% CI [-0.754, 8.020]
    ## Pretest effect | control     3.420 (SE = 2.345), t(144.2) = 1.46, p = 0.147, 95% CI [-1.215, 8.055]
    ## Pretest effect | treated     1.480 (SE = 2.345), t(144.2) = 0.63, p = 0.529, 95% CI [-3.155, 6.115]
    ## Pretest main effect          2.450 (SE = 1.758), t(163.7) = 1.39, p = 0.165, 95% CI [-1.021, 5.921]
    ## 
    ## Pretest effects: at the centered pretest mean, with standard errors that
    ## include its sampling variance.
    ## 
    ## logLik = -424.53; optimizer convergence = 0

A useful feature of the likelihood formulation is that the structurally
absent pretests in Groups 3 and 4 are treated as part of the design
rather than as ordinary missing baseline observations.

The ML and GLM approaches target closely related Solomon effects but use
different assumptions for uncertainty estimation.

By default,
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
uses unbiased residual variances within each pretest condition, with t
tests on the residual degrees of freedom for contrasts within one
condition and on Welch-Satterthwaite degrees of freedom for contrasts
that combine them (Satterthwaite, 1946; Welch, 1947). These were
calibrated at every cell size in the package’s simulation validation.
The large-sample Wald inference that van Engelenburg described is
available with `inference = "wald"`; its intervals were too narrow with
fewer than 40 participants per cell.

## Historical analysis

For teaching or reproducing the classical Tests A-I workflow, use:

``` r

classic <- with(
  solomon_example,
  fit_solomon_classic(
    y_post,
    treat,
    pretested,
    y_pre
  )
)

classic
```

    ## Classic Solomon analysis (historical teaching workflow)
    ## -------------------------------------------------------
    ## Selected pretested-group method: Test E (ancova)
    ## Historical decision path (1988 flow): A -> D -> E -> H -> I
    ## 
    ## Historical Tests A-I
    ## --------------------
    ## All tests are shown below. Tests marked [PATH] were reached by
    ## the historical decision sequence for these data.
    ## 
    ## [PATH] Test A: Pretest x Treatment interaction               F(1, 116) = 0.29, p = 0.589
    ##        Test B: Treatment effect among pretested groups       F(1, 116) = 0.49, p = 0.486
    ##        Test C: Treatment effect among unpretested groups     F(1, 116) = 2.14, p = 0.146
    ## [PATH] Test D: Treatment main effect                         F(1, 116) = 2.34, p = 0.129
    ## [PATH] Test E: ANCOVA treatment effect                       F(1, 57) = 0.59, p = 0.444
    ##        Test F: Gain-score treatment effect                   F(1, 58) = 0.46, p = 0.499
    ##        Test G: Repeated-measures Treatment x Time interaction F(1, 58) = 0.46, p = 0.499
    ## [PATH] Test H: Posttest-only treatment effect                t(58) = 1.66, p = 0.103
    ## [PATH] Test I: Walton Braver & Braver (1988) Stouffer combination Z = 1.69, p = 0.090 [E + H (ANCOVA + posttest-only)]
    ## 
    ## Historical interpretation
    ## -------------------------
    ## Historical pathway: no treatment test in the selected A-I sequence reaches the specified alpha level. 
    ## 
    ## Groups 3-4 effect size: Hedges g = 0.423, 95% CI [-0.086, 0.938] (noncentral t)
    ## 
    ## History/maturation check (historical; Mai et al., 2020)
    ##   O6 - O1: control posttest vs. treated-group pretest: difference = 1.467, t(58) = 0.54, p = 0.590
    ##   O6 - O3: control posttest vs. control-group pretest: difference = 1.533, t(58) = 0.61, p = 0.543
    ## 
    ## Caution: Test I, the Walton Braver & Braver (1988) Stouffer combination, is
    ## reproduced for historical teaching and replication. Later simulation
    ## work (see Sawilowsky et al., 1994) raised concerns about Type I error
    ## for the conditional meta-analytic sequence; it is not the default
    ## modern inferential recommendation in solomonR.

See:

``` r

vignette("classic-solomon", package = "solomonR")
```

for a detailed explanation of the historical sequence and its
limitations.

## SEM extensions

`solomonR` also includes observed- and latent-variable SEM approaches.

An observed four-group mean model can be fit with:

``` r

fit_solomon_sem(
  y_post,
  treat,
  pretested
)
```

The unrestricted four-group observed mean model is saturated, so global
fit indices are not diagnostic for that model.

For multi-item outcomes,
[`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
provides latent Solomon contrasts. Latent mean comparisons require
scalar measurement invariance across the four Solomon groups.

These SEM tools extend the same basic estimands used throughout the
package, and their effects tables use the same labels as `fit$effects`
above:

- ATE;
- pretest sensitization;
- treatment effect among pretested participants;
- treatment effect among unpretested participants; and
- the pretest effects among controls, among treated participants, and on
  average.

## Comparing analyses

[`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
fits several analyses to the same data and lines up their estimates of
each Solomon contrast.

``` r

with(
  solomon_example,
  compare_solomon_methods(
    y_post,
    treat,
    pretested,
    y_pre,
    methods = c("glm", "ml", "classic")
  )
)
```

    ## Solomon method comparison (continuous posttest; treatment minus control)
    ## All rows target the same population contrasts; they differ in pretest
    ## adjustment, variance assumptions, and reference distributions, which affect
    ## precision rather than the target.
    ## 
    ## ATE (avg over pretest)
    ##  Method                             Estimate 95% CI          Reference p    
    ##  Unified GLM (HC3)                  2.663    [-0.474, 5.801] t(115)    0.095
    ##  Maximum likelihood (Satterthwaite) 2.663    [-0.411, 5.738] t(115.0)  0.089
    ##  Maximum likelihood (Wald)          2.663    [-0.314, 5.641] normal    0.080
    ##  Classic Test D                     2.683    [-0.793, 6.160] t(116)    0.129
    ## 
    ## Pretest x Treatment
    ##  Method                             Estimate 95% CI          Reference p    
    ##  Unified GLM (HC3)                  -1.940   [-8.214, 4.335] t(115)    0.541
    ##  Maximum likelihood (Satterthwaite) -1.940   [-8.088, 4.209] t(115.0)  0.533
    ##  Maximum likelihood (Wald)          -1.940   [-7.895, 4.016] normal    0.523
    ##  Classic Test A                     -1.900   [-8.853, 5.053] t(116)    0.589
    ## 
    ## Treatment | pretested
    ##  Method                             Estimate 95% CI          Reference p    
    ##  Unified GLM (HC3)                  1.693    [-2.765, 6.152] t(115)    0.453
    ##  Maximum likelihood (Satterthwaite) 1.693    [-2.708, 6.095] t(57)     0.444
    ##  Maximum likelihood (Wald)          1.693    [-2.506, 5.893] normal    0.429
    ##  Classic Test B                     1.733    [-3.183, 6.650] t(116)    0.486
    ##  Classic Test E (ANCOVA)            1.693    [-2.708, 6.095] t(57)     0.444
    ##  Classic Test F (gain score)        1.667    [-3.239, 6.572] t(58)     0.499
    ## 
    ## Treatment | unpretested
    ##  Method                             Estimate 95% CI          Reference p    
    ##  Unified GLM (HC3)                  3.633    [-0.782, 8.049] t(115)    0.106
    ##  Maximum likelihood (Satterthwaite) 3.633    [-0.754, 8.020] t(58)     0.103
    ##  Maximum likelihood (Wald)          3.633    [-0.590, 7.857] normal    0.092
    ##  Classic Test C                     3.633    [-1.283, 8.550] t(116)    0.146
    ##  Classic Test H (posttest-only)     3.633    [-0.754, 8.020] t(58)     0.103
    ## 
    ## Methods:
    ## - Unified GLM (HC3): adjustment = pretest (pretested groups); common residual
    ##   variance; HC3 robust.
    ## - Maximum likelihood (Satterthwaite): adjustment = pretest (pretested
    ##   groups); separate residual variances by pretest condition; t with residual
    ##   df, or Welch-Satterthwaite df for combined contrasts (Satterthwaite, 1946;
    ##   Welch, 1947).
    ## - Maximum likelihood (Wald): adjustment = pretest (pretested groups);
    ##   separate residual variances by pretest condition; large-sample Wald
    ##   inference (van Engelenburg, 1999).
    ## - Classic Test D: adjustment = none; common residual variance; four-group
    ##   model.
    ## - Classic Test A: adjustment = none; common residual variance; four-group
    ##   model.
    ## - Classic Test B: adjustment = none; common residual variance; four-group
    ##   model.
    ## - Classic Test E (ANCOVA): adjustment = pretest (pretested groups only);
    ##   common residual variance; pretested groups.
    ## - Classic Test F (gain score): adjustment = gain score (pretested groups
    ##   only); common residual variance; pretested groups.
    ## - Classic Test C: adjustment = none; common residual variance; four-group
    ##   model.
    ## - Classic Test H (posttest-only): adjustment = none (unpretested groups
    ##   only); common residual variance; unpretested groups.
    ## 
    ## Not compared:
    ## - perm_solomon(): A randomization test of no treatment effect; it gives no
    ##   interval for the contrast.
    ## - Test I (Walton Braver & Braver, 1988): Combines one-tailed p-values from
    ##   two tests; it does not estimate a contrast.
    ## - fit_solomon_sem_latent(): Estimates contrasts on a latent-variable scale,
    ##   not the observed posttest scale.
    ## - Hedges' g (fit_solomon_classic()): A standardized mean difference, not a
    ##   raw-scale contrast.

All rows target the same population contrasts. Several estimates are
identical, such as the unified GLM, maximum likelihood, and the classic
ANCOVA among pretested participants, yet their standard errors and
intervals differ because the methods make different variance assumptions
and use different reference distributions. Pretest adjustment changes
precision rather than the target (Lin, 2013).

## Choosing an analysis

For many randomized Solomon studies with continuous outcomes, a useful
workflow is:

1.  check the design with
    [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
    and
    [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
    and inspect the data;
2.  fit the unified GLM with prespecified contrasts;
3.  examine the pretest-by-treatment contrast directly;
4.  inspect diagnostics;
5.  use randomization inference when justified by the treatment
    assignment mechanism; and
6.  use ML or SEM when the scientific question or measurement structure
    warrants those approaches.

The historical decision tree remains valuable for teaching, but a modern
analysis does not need to choose its inferential procedure based on
whether an earlier significance test crossed $`p=.05`$.

## Where solomonR is heading

`ROADMAP.md` in the package repository lists the work that remains
before version 1.0.0: the CRAN pre-submission checks, the last sources
of the literature audit, and the release itself.

All works cited in solomonR are listed, with notes on how the package
uses them, on the
[References](https://juhalt.github.io/solomonR/articles/references.html)
page.

## References

Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard
errors for linear regression with multi-stage samples. *Survey
Methodology, 28*(2), 169–181.

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. <https://doi.org/10.1002/bimj.201900297>

Gail, M. H., Mark, S. D., Carroll, R. J., Green, S. B., & Pee, D.
(1996). On design considerations and randomization-based inference for
community intervention trials. *Statistics in Medicine, 15*(11),
1069–1092.
<https://doi.org/10.1002/(SICI)1097-0258(19960615)15:11%3C1069::AID-SIM220%3E3.0.CO;2-Q>

Hayes, A. F., & Cai, L. (2007). Using heteroskedasticity-consistent
standard error estimators in OLS regression: An introduction and
software implementation. *Behavior Research Methods, 39*(4), 709–722.
<https://doi.org/10.3758/BF03192961>

Hayes, R. J., & Moulton, L. H. (2017). *Cluster randomised trials* (2nd
ed.). Chapman and Hall/CRC. <https://doi.org/10.4324/9781315370286>

Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362. <https://doi.org/10.1177/1948550617697177>

Lin, W. (2013). Agnostic notes on regression adjustments to experimental
data: Reexamining Freedman’s critique. *The Annals of Applied
Statistics, 7*(1), 295–318. <https://doi.org/10.1214/12-AOAS583>

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician, 54*(3), 217–224.
<https://doi.org/10.1080/00031305.2000.10474549>

MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
covariance matrix estimators with improved finite sample properties.
*Journal of Econometrics, 29*(3), 305–325.
<https://doi.org/10.1016/0304-4076(85)90158-7>

Newman, I., Benz, C., & Williams, J. D. (1990). Alternatives in
analyzing the Solomon four group design. *Multiple Linear Regression
Viewpoints, 17*(2), 91–103.
<https://ojs.lib.ua.edu/glmj/article/view/125>

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. <https://doi.org/10.1080/07350015.2016.1247004>

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
<https://doi.org/10.2307/3002019>

Steiger, J. H. (2004). Beyond the F test: Effect size confidence
intervals and tests of close fit in the analysis of variance and
contrast analysis. *Psychological Methods, 9*(2), 164–182.
<https://doi.org/10.1037/1082-989X.9.2.164>

van Engelenburg, G. (1999). *Statistical analysis for the Solomon
four-group design* (Research Report 99-06). University of Twente. ERIC.
<https://eric.ed.gov/?id=ED435692>

Welch, B. L. (1947). The generalization of “Student’s” problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. <https://doi.org/10.1093/biomet/34.1-2.28>
