# Fit the unified GLM for a Solomon Four-Group design

**\[stable\]** Fits one generalized linear model to all four Solomon
groups and reports four Solomon contrasts: the equal-weighted average
treatment effect, the Pretest x Treatment (sensitization) contrast, and
the treatment effect within each pretesting condition. It also reports
the pretest (testing) effect among controls, among treated participants,
and averaged over the two (see "The pretest effect").

## Usage

``` r
fit_solomon_glm(
  y_post,
  treat,
  pretested,
  y_pre = NULL,
  covariates = NULL,
  robust = c("HC3", "none", "CR2"),
  cluster = NULL,
  family = stats::gaussian(),
  conf_level = 0.95,
  exposure = NULL,
  control = NULL,
  contrasts = "control",
  adjust = c("holm", "bonferroni", "none"),
  data = NULL,
  pretest_center = c("analyzed", "observed"),
  missing_pretest = c("indicator", "drop"),
  sensitization_contrast = c("adjusted", "unadjusted"),
  y = deprecated(),
  pretest_score = deprecated()
)
```

## Arguments

- y_post:

  numeric posttest vector

- treat:

  0/1 (or logical) treatment indicator (1 = treatment); or, for a design
  with several treatments, a factor or character vector of conditions,
  with the control named by `control`

- pretested:

  0/1 (or logical) pretest indicator (1 = group received pretest)

- y_pre:

  numeric pretest vector: the pretest score for pretested participants
  and `NA` for the others

- covariates:

  optional covariates, one value or row per participant:

  - a data frame, one covariate per column;

  - a numeric, logical, or factor vector, one covariate, named by the
    variable when given by its bare name (`covariates = age`), and
    `covariate` otherwise. A one-dimensional array without a class, such
    as `tapply(age, cluster, mean)[as.character(cluster)]` gives, is
    taken as a vector;

  - a numeric or logical matrix, one covariate per column, named by its
    column names, with `covariate1`, `covariate2`, ... for columns
    without one. [`cbind()`](https://rdrr.io/r/base/cbind.html) turns a
    factor into its integer codes, and with a character vector makes
    every column character, which stops, so give such covariates in a
    data frame, such as `data.frame(age, region)`, or by name with
    `data`;

  - with `data`, the names of its columns
    (`covariates = c("age", "z")`), each of which must be a column and
    be given once, or one column by its bare name. A numeric or logical
    matrix column, such as `d$age_z <- scale(d$age)` makes, given by its
    bare name or by its name, is named as
    [`stats::glm()`](https://rdrr.io/r/stats/glm.html) names it: `age_z`
    when it has one column, and otherwise the name of the column
    followed by each column's name, or by its position when it has no
    column names (`two1`, `two2`). A logical matrix column of several
    columns is taken only by its bare name; by its name, it stops (see
    below). A character matrix column of one column, given by its bare
    name or by its name, is one categorical covariate, named by the
    column; one of several columns stops (see below). A matrix from
    outside `data` is named by its column names, as above, also when
    given by its bare name.

  A data frame or a matrix stops with an error when two of its columns
  have the same name, and a data frame when a column has no name. So
  does a logical or character matrix column of several columns, such as
  `d$lm2 <- cbind(d$age > 40, d$z > 0)` makes, given by its name or in a
  data frame, as [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
  cannot fit it, and a character one also by its bare name. A value of
  the wrong length stops too, and so does a covariate with a name that
  the model reserves for its own columns: in every design, `y`,
  `pretested`, `pre_obs` (the pretest), `condition`, and `log_exposure`,
  with or without `y_pre` and `exposure`; `treat` in a four-group
  design; and, with several treatments, `treat_` followed by each
  treatment's name. The error lists the reserved names; rename the
  covariate. Any other form stops with an error, so that no covariate is
  left out unnoticed, for example: a character vector without `data`
  (give the data frame as `data`, or a categorical covariate as a
  factor); a list that is not a data frame; an array of more than two
  dimensions; and a vector of another type, such as a date (give it as a
  column of a data frame).

- robust:

  character: "HC3" (default), "none", or "CR2" (cluster-robust; requires
  `cluster`)

- cluster:

  optional clustering id (e.g., class/site), one value per participant.
  CR2 fits refuse a cluster ID that is missing (`NA`), empty (`""`), or
  only white space (spaces, tabs, or line breaks, which
  [`trimws()`](https://rdrr.io/r/base/trimws.html) removes) for a
  participant included in the model, with an error of class
  `solomonR_cluster_error`: give every cluster a label. A factor is
  taken by its labels, so a level `""` or `NA` that such a participant
  has is refused, and an unused one is not. CR2 fits also refuse designs
  in which a Solomon cell contains a single cluster, because cluster and
  condition are then confounded; see
  [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md).
  A classed warning (`solomonR_small_df_warning`) flags Solomon
  contrasts whose Satterthwaite degrees of freedom are below 4, where
  Tipton (2015) advises that p-values not be trusted. With several
  treatments, a warning of that class also flags omnibus tests with 4 or
  fewer denominator degrees of freedom (see "Designs with several
  treatments").

- family:

  model family (default gaussian()), given as a family object, a family
  function, or its name; or `"negative_binomial"` for the NB2 model for
  counts.

- conf_level:

  confidence level for intervals (default 0.95)

- exposure:

  optional positive, finite exposure (for example, observation time) for
  each participant, entered as a log offset; requires a log-link family
  such as [`poisson()`](https://rdrr.io/r/stats/family.html) or
  `"negative_binomial"`. Contrasts are then log rate ratios per unit of
  exposure. An exposure of 0 or below stops with an error. A participant
  whose exposure is missing is left out of the model, with a warning
  when they have a posttest and their condition and pretesting are
  recorded (see "Participants with a missing exposure").

- control:

  the control condition, when `treat` is a factor or character vector.
  With two conditions the design is a four-group design and the result
  is the same as with a 0/1 `treat`; with three or more it is an N-group
  design (see "Designs with several treatments").

- contrasts:

  for designs with several treatments: `"control"` (each treatment
  against the control), `"pairwise"` (every pair of conditions), or a
  named list of weight vectors named by condition, one per comparison,
  each summing to zero.

- adjust:

  for designs with several treatments: the adjustment of the p-values of
  each contrast across the comparisons, `"holm"` (Holm, 1979; the
  default), `"bonferroni"`, or `"none"`.

- data:

  optional data frame. When supplied, the other data arguments are
  looked up in it first: give them as bare column names
  (`y_post = post`) or as strings (`y_post = "post"`).

- pretest_center:

  with `y_pre`, the mean pretest at which the pretested groups are
  compared with the unpretested groups (issue \#135). `"analyzed"` (the
  default): the mean pretest of the pretested participants in the model.
  `"observed"`: the mean of every observed pretest among the pretested
  participants, with or without a posttest, condition, covariate, or
  exposure; their rows must be in the data, with `y_post` missing, or
  this gives the default. Only the pretest effects (and the coefficient
  of `pretested`, with its standard error and covariances) depend on it;
  the treatment contrasts, Pretest x Treatment, and the fitted values do
  not, on the model's scale. Ignored without `y_pre`.

- missing_pretest:

  with `y_pre`, how pretested participants who have a posttest but no
  pretest are handled (issue \#142). `"indicator"` keeps them by the
  missing-indicator method (Groenwold et al., 2012): their centered
  pretest is set to 0, a 0/1 column, `pre_missing`, marks them, and each
  pretest effect is evaluated at that column's mean among the pretested
  participants in the model. `"drop"` leaves them out of the model, as
  earlier versions did. When it is not given, or is `NULL`, it is
  `"indicator"` for linear (gaussian, identity link), logistic, and
  Poisson (log link) fits, and `"drop"` for every other family and link.
  See "Pretested participants without a pretest", which says what each
  assumes, when the default is badly biased, and why `"drop"` goes with
  `pretest_center = "observed"`. Ignored without `y_pre`.

- sensitization_contrast:

  with `y_pre`, which Pretest x Treatment contrast fills its row of
  `effects` (issue \#143): `"adjusted"` (the default), adjusted for the
  pretest, or `"unadjusted"`, from the same model without the pretest,
  with any `covariates`, on the same participants (without covariates,
  the 2 x 2 analysis of the posttests). Both are returned in
  `sensitization_check` and, on the identity and the log link, printed.
  Fix it before the data are seen; see "Pretest x Treatment when
  posttests are missing". `"unadjusted"` needs the identity or the log
  link. Ignored without `y_pre`.

- y, pretest_score:

  **\[deprecated\]** Use `y_post` and `y_pre`.

## Value

An object of class `solomon_glm`, a list with:

- `effects`: the four treatment contrasts, `ATE (avg over pretest)`,
  `Pretest x Treatment`, `Treatment | pretested`, and
  `Treatment | unpretested`, followed by the three pretest effects,
  `Pretest effect | control`, `Pretest effect | treated`, and
  `Pretest main effect`, in the columns `contrast`, `estimate`,
  `std.error`, `statistic`, `df` (`Inf` for a normal reference
  distribution), `p.value`, `conf.low`, and `conf.high`, followed by the
  Wald partial R-squared and its interval (`r2`, `r2_lo`, and `r2_hi`).

- `conf_level`: the confidence level of the intervals.

- `coefficients`: the coefficients of the model, in the same columns
  through `conf.high`, with `term` for `contrast`.

- `model`: the fitted model, a `glm` object, fitted to the covariates
  and the pretest as given. Its `converged` and `iter` are those of that
  fit, not of the standardized one (see "Covariates").

- `vcov`: the covariance matrix of the coefficients, as `robust` sets
  it. With CR2 it is the clubSandwich object, or, with a pretest or a
  numeric covariate, a matrix (see "Covariates"). Under HC3, its entries
  that depend on a participant whose leverage is 1 are `NA` (see "HC3 at
  leverage 1").

- `covariate_scaling`: with a pretest or numeric covariates, the
  parameterization in which the inference was computed (see
  "Covariates"): the `means` and `scales` of the pretest, `pre_obs` (a
  mean of 0 and the power of two it was divided by), and of the numeric
  covariates (their means and standard deviations over the participants
  in the model), and the `coefficients` and the covariance `vcov` of the
  model with them standardized; otherwise `NULL`. Outside the stable
  interface (see
  [solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md)).

- `dispersion`: the Pearson dispersion statistic for binomial, Poisson,
  and negative-binomial fits, and `NA` for the others.

- `theta`: for negative-binomial fits, its estimate, standard error, and
  \\\alpha = 1/\theta\\; otherwise `NULL`.

- `pretest_mean`: the mean pretest at which the pretest is centered, the
  center used; `NA` without `y_pre`.

- `pretest_center`: the center used, `"analyzed"` or `"observed"`.

- `pretest_mean_analyzed` and `pretest_mean_observed`: the two centers,
  the mean pretest of the pretested participants in the model and the
  mean of every observed pretest among the pretested participants; `NA`
  without `y_pre`.

- `pretest_n`: the numbers of pretested participants with a pretest in
  the model (`analyzed`) and in all (`observed`), and, of those outside
  the model, how many have no posttest (`no_posttest`) and, when there
  are any, how many have no recorded condition, with a posttest or
  without (`no_condition`); the others lack a covariate or the exposure.
  `NULL` without `y_pre`.

- `pretest_sensitivity`: the pretest effects at both centers (see "The
  pretest effect when posttests are missing"), a list with `effects`
  (the pretest rows of the effects table at each `center`, the center
  used giving the rows of `effects`); `difference` (each pretest
  effect's estimates at the `analyzed` and `observed` centers and their
  `difference`); `slope`, the pretest slope; `m1`, the share of the
  pretested participants with a pretest who are not in the model;
  `pretest_means`, the mean pretest of those `analyzed` and
  `not_analyzed`; `delta`, on the identity link only, each unpretested
  group's `condition`, `n`, share not analyzed `m0`, and the offset
  `delta` the default assumes (`NA` where `m0` is 0), and otherwise
  `NULL`; `predicted`, what the pretested dropouts' pretests predict for
  them; `attrition`, each group's `n`, `posttest_missing`, and `share`;
  `differ`, whether the two centers differ; and `note`, the reason the
  other center's standard errors are missing, if they are. The other
  center's effects are computed without a refit, by moving the
  contrasts, with the variance of its mean stacked as for the center
  used. `NULL` without `y_pre`; outside the stable interface (see
  [solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md)).

- `missing_pretest`: the handling of pretested participants without a
  pretest that the fit used, `"indicator"` or `"drop"` (see "Pretested
  participants without a pretest").

- `n_missing_pretest`: by condition, the number of pretested
  participants who have a posttest and every other variable of the model
  but no pretest, whom `"indicator"` keeps or would keep. `NULL` without
  `y_pre`.

- `missing_pretest_share`: their share, m, of the pretested participants
  analyzed with them kept; `NA` without `y_pre`.

- `missing_pretest_sensitivity`: when there is such a participant, a
  list with `effects` (each pretest effect `kept` and `dropped`, and
  their `difference`); `posttests` (for each condition, the number and
  the mean posttest of the pretested participants analyzed without a
  pretest, `n_without` and `mean_without`, and with one, `n_with` and
  `mean_with`); `separation` (-1 when every participant kept has the
  outcome 0 or a count of 0, 1 when every one has the outcome 1, and 0
  otherwise); and `one` (whether there is exactly one). When some of
  them have a level of a covariate that only such participants have,
  `separation` is about the others, and, if it is not 0 although the
  outcomes of all of them differ, `separated_by` gives the number of the
  others. Otherwise `NULL`. Outside the stable interface.

- `missing_pretest_arm_check`: when there is such a participant, the arm
  check, a row for each treatment against the control (`comparison`):
  among the pretested participants analyzed and, under `"drop"`, those
  dropped, the number, mean, and standard deviation of the observed
  pretests in the control (`n_control`, `mean_control`, and
  `sd_control`) and in the treatment (`n_treatment`, `mean_treatment`,
  and `sd_treatment`), their `difference`, Hedges' `g`, Welch's t test
  (`statistic`, `df`, and `p.value`), the number and the share without a
  pretest in each (`missing_control`, `share_control`,
  `missing_treatment`, and `share_treatment`), and Fisher's exact test
  of those shares (`fisher_p`). Otherwise `NULL`. Outside the stable
  interface.

- `n_missing_assignment`: the number of participants left out because
  `treat` alone (`treat`), `pretested` alone (`pretested`), or both
  (`both`) are missing (see "Participants with a missing treatment or
  pretest assignment"); zeros when both are complete.

- `n_missing_covariate`: by group, named as `"pretested treatment"`, the
  number of participants who have a posttest and every other variable of
  the model but lack a covariate (see "Participants with a missing
  covariate"); `missing_covariates`: the covariates they lack, each with
  the number of them who lack it (empty when they lack none). `NULL`
  without `covariates`. `missing_pretest_covariate_rows`: the row
  numbers in the data of the pretested participants who have a posttest
  and every other variable of the model but lack both the pretest and a
  covariate (empty when there are none); `NULL` without `covariates` or
  without `y_pre`.

- `n_missing_exposure`: by group, named as in `n_missing_covariate`, the
  number of participants with a posttest who are left out because the
  exposure is missing (see "Participants with a missing exposure");
  `missing_exposure_also`: of these, how many lack the pretest
  (`pretest`) or a covariate (`covariate`) as well, naming only what
  someone lacks; one participant can be in both numbers. `NULL` without
  `exposure`. `missing_pretest_exposure_rows`: the row numbers in the
  data of the pretested participants who have a posttest but lack both
  the pretest and the exposure (empty when there are none), and
  `missing_pretest_exposure_covariate`: how many of these lack a
  covariate as well; both `NULL` without `exposure` or without `y_pre`.

- `condition_names`: when `control` named the control, the names of the
  two conditions, the control first; otherwise `NULL`. The figures of
  the data, such as
  [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md),
  use them. Outside the stable interface.

- `robust`, `family`, `cluster` (the cluster of each participant), and
  `n_clusters`: the settings used. The last two are `NULL` without
  `cluster`.

- `hc3_leverage`: with `robust = "HC3"`, the row numbers in the data of
  the participants whose leverage is 1 (see "HC3 at leverage 1"), and an
  empty vector when there are none; `NULL` with the other covariances.

- `sensitization_check`: with `y_pre`, Pretest x Treatment adjusted and
  unadjusted for the pretest (see "Pretest x Treatment when posttests
  are missing"), a list with:

  - `contrast`: the primary contrast, `sensitization_contrast`;

  - `estimates`: both Pretest x Treatment rows of each comparison
    (`comparison`, `"adjusted"` or `"unadjusted"` in `analysis`), in the
    columns of `effects`, with `primary`;

  - `weights`: the weights of each comparison over the conditions;

  - `gap`: for the linear model only (otherwise `NULL`), one row for
    each comparison: `gap` (adjusted minus unadjusted); `slope` (b) and
    `slope_se`, in pretest units, under the fit's covariance;
    `pretest_difference`, the factor of -b; `indicator_part`, the term
    of `pre_missing` (`NA` without it); `randomization` and `selection`,
    the split of the pretest difference; `bias` (I); `bias_se_fixed`,
    `bias_conf_low_fixed`, and `bias_conf_high_fixed` (b treated as
    fixed); `bias_se_delta`, `bias_conf_low_delta`, and
    `bias_conf_high_delta` (the variance of b added), two intervals that
    the print does not give; `sd_posttest`, the pooled within-cell SD of
    the posttest, and `bias_sd`; and Hedges' `g` of the pretests of the
    pretested participants analyzed between the two conditions compared
    (What Works Clearinghouse, 2022, Equations E.1–E.3, p. 162), with
    `g_conf_low` and `g_conf_high`;

  - `arms`: for each condition, the pretested participants with a
    pretest (`n_all`, `mean_all`) and those analyzed (`n_analyzed`,
    `mean_analyzed`), the selection `shift`, and `shift_se`, both `NA`
    where the shift cannot be estimated (see `bias_reason`);

  - `groups`: each group's participants (`n`), those `analyzed`, and
    those without a posttest (`posttest_missing`);

  - `tests`: Fisher's test of loss by treatment condition
    (`loss_by_condition`, with `loss_by_condition_test`, `"exact"` or
    `"simulated"`) and the Wald test of equal shifts (`equal_shifts`),
    descriptions only;

  - `raw_pretest_effects`: the pretest effects of the model without the
    pretest, whose difference is the unadjusted contrast;

  - `missing`: whether a posttest is missing;

  - `unpretested_complete`: whether every unpretested participant in the
    data is in the model;

  - `covariates`: the names of the covariates; `indicator`: whether the
    fit keeps pretested participants without a pretest; and `exposure`:
    whether it has an exposure;

  - `bias_reason`: `NULL`, or why I is not given: `"link"`,
    `"covariates"`, `"indicator"`, `"no_pretested_dropouts"`, or
    `"dropouts_without_pretest"` (in an arm, every pretested participant
    without a posttest lacks a pretest; I is then `NA` for the
    comparisons that involve that arm); and `interval_reason`: `NULL`,
    or `"CR2"`;

  - `family`, `link`, `robust`, `conf_level`, and `comparator_error`
    (the message of a failed comparator, whose rows are then `NA`).

  `NULL` without `y_pre`. Outside the stable interface (see
  [solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md)).

- `call`, and `data` (the data the model was fitted to), which
  solomonR's own functions use. In a fit that keeps a pretested
  participant without a pretest, `data` holds the column `pre_missing`,
  which
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  read. A character covariate is held in `data`, and in the model frame
  of `model`, as a factor made with
  [`factor()`](https://rdrr.io/r/base/factor.html) when the fit is made,
  so its levels are sorted by the collation of that R session, as were
  the levels its coefficients are named and ordered by. A level seen
  only in rows the model did not use is a level of the factor in `data`
  but has no coefficient.
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  and
  [`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
  then code the covariate as the fit did, whatever the collation when
  they run (issue \#170).

For a design with several treatments, an object of class
`solomon_ngroup`, with the same elements and these changes:

- `effects` has a `comparison` column before `contrast` and the adjusted
  p-values `p.adjusted` after `conf.high`. It has the four treatment
  contrasts for each comparison, then the pretest effect in each
  condition and the pretest main effect.

- `omnibus`: the omnibus tests, in the columns `test`, `statistic`,
  `df1`, `df2`, `p.value`, `reference` (`"F"` or `"chisq"`), and
  `method`. `method` names the test of each row (see "Designs with
  several treatments"): `"AHT, HC2 (Pustejovsky & Tipton, 2018)"`,
  `"Wald F, HC3"`, `"Wald chi-square, HC3"`, `"F, model-based"`,
  `"chi-square, model-based"`, or
  `"AHT, CR2 (Pustejovsky & Tipton, 2018)"`. `df2` is usually not a
  whole number for an AHT test, and is `Inf` for a chi-square test.

- `conditions`, in place of `condition_names`: the control and the
  treatments, with their model terms (`condition`, `role`, and `term`).

- `weights`: the weights of each comparison over the conditions, one row
  for each comparison.

- `adjust`: the adjustment of the p-values.

- The tables of `pretest_sensitivity` have `comparison` first, as
  `effects` does, and its `effects` has `p.adjusted`; `delta` has a row
  for each unpretested group.

- The `effects` of `missing_pretest_sensitivity` have `comparison`
  first, naming the condition, and `n_missing_pretest` and its
  `posttests` are given for each condition.

The `effects` table, `conf_level`, and
[`tidy()`](https://juhalt.github.io/solomonR/reference/solomon_output.md),
which returns the table, are the stable interface of the result; see
[solomon_output](https://juhalt.github.io/solomonR/reference/solomon_output.md).

## Details

When `y_pre` is supplied, it enters the model as `pre_obs`: in the
pretested groups, the pretest score minus the mean pretest of the
pretested participants in the model (returned as `pretest_mean`), and in
the unpretested groups 0, so the structurally absent pretests do not
remove Groups 3 and 4. This is the model Newman et al. (1990) proposed
for the design, which they call a pseudo-analysis of covariance (pp. 94,
98), written with treatment and pretest indicators in place of their
group indicators (equation 7, p. 98); the two forms give the same fitted
values. Each group keeps its own mean, so the pretest slope is estimated
within the pretested groups, and the unpretested groups' means are not
adjusted (p. 98). They tested the interaction as the restriction b1 =
b3 + b2 - b4 on the group coefficients (p. 98), the difference of
differences that the Pretest x Treatment contrast estimates. With
`robust = "none"`, the fit reproduces their pretest slope (.55264, p.
98), their within-groups sum of squares, and their tests of the
treatment (F = 21.01) and the interaction (F = 0.21, printed .22) (Table
3, p. 100). Centering changes neither the fitted values nor the
treatment contrasts; it makes the pretesting coefficient the pretest
effect among controls at the pretested participants' mean pretest, as in
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
the mean at which Newman et al. took their adjusted means (p. 101).
Without centering, the coefficient would compare the two control groups
at a pretest score of 0, which treats the unpretested participants as if
they had scored 0, the adjustment Newman et al. cautioned against (p.
98). solomonR adds the named contrasts with confidence intervals, the
pretest effects, robust and cluster-robust inference, other families,
and designs with several treatments. Regression adjustment for baseline
covariates in randomized experiments, and the case for pairing it with
heteroskedasticity-robust standard errors, is discussed by Lin (2013).
Pretested participants who have a posttest but no pretest score are kept
or left out, as `missing_pretest` says, with a classed warning
(`solomonR_missing_pretest_warning`); a missing pretest is never imputed
from the treatment or the outcome. Linear, logistic, and Poisson fits
keep them by default. See "Pretested participants without a pretest".

## Inference

- `robust = "HC3"` (default): heteroskedasticity-consistent covariance
  (MacKinnon & White, 1985), recommended for routine use and
  particularly below about 250 observations (Long & Ervin, 2000; Hayes &
  Cai, 2007). Heteroskedasticity is expected in the unified Solomon
  model: when the pretest predicts the posttest, adjusting for it
  reduces residual variance only in the pretested groups.

- `robust = "none"`: conventional model-based covariance.

- `robust = "CR2"`: bias-reduced cluster-robust covariance (Bell &
  McCaffrey, 2002) with Satterthwaite degrees of freedom (Pustejovsky &
  Tipton, 2018), computed with the clubSandwich package. Use this when
  participants are nested in clusters such as classrooms or sites. In
  the package's simulation of cluster-randomized Solomon designs (issue
  \#19), CR2 tests exceeded the nominal level with four clusters per arm
  (Type I error up to 0.068 with no effect in any cluster); with few
  clusters, the cluster-level randomization test of
  [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
  is preferred.

Tests and confidence intervals use the same reference distribution. For
`"HC3"` and `"none"` it is the t distribution with residual degrees of
freedom when the dispersion is estimated, as in Gaussian models, which
is the conventional choice when t approximations are used with robust
standard errors (Imbens & Kolesár, 2016; Rajh-Weber et al., 2025).
Families with a fixed dispersion (binomial, Poisson, negative binomial)
use the normal distribution. With a noncollapsible link (such as the
logit) and `y_pre`, the link-scale contrasts compare a treatment effect
conditional on the pretest among pretested participants with a marginal
effect among unpretested participants, who have no pretest. When the
pretest predicts the outcome, the Pretest x Treatment contrast is then
nonzero even without sensitization (Daniel et al., 2021): in the
package's simulation study (issue \#43) it averaged 0.08 to 0.21 on the
log-odds scale with no sensitization present. Such fits give the classed
warning `solomonR_noncollapsible_warning`; for binary outcomes, estimate
the Solomon contrasts on a common scale with
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).
It takes the fit of a four-group design: for a design with several
treatments, subset the data to one treatment and the control and fit the
subset. Identity and log links are collapsible and are not affected.

Count outcomes: with `family = poisson()`, the default HC3 covariance
gives the robust (quasi-likelihood) inference that Cameron and Trivedi
(2013) describe. The Poisson estimator stays consistent when the counts
are not Poisson, provided the mean is correctly specified (p. 72),
whereas model-based standard errors should not be used under
overdispersion. The Pearson dispersion statistic is returned as
`dispersion` for description; values well above 1 indicate
overdispersion. Log-link rate ratios are collapsible, so the
noncollapsibility caution above does not apply. Use `exposure` for
counts observed over different times or exposures, and
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
for rate differences. No published Solomon study with a count outcome
has been identified, so applying these count-data methods to the Solomon
contrasts is a solomonR extension; its simulation validation is on issue
\#44.

`family = "negative_binomial"` fits the NB2 model, with variance \\\mu +
\alpha\mu^2\\, by maximum likelihood using
[`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) (Venables &
Ripley, 2002). Its coefficient estimates stay consistent when the counts
are not negative binomial, provided the mean is correctly specified, but
its model-based standard errors do not, so robust standard errors are
advised (Cameron & Trivedi, 2013, pp. 84–85); the default HC3 covariance
provides them. The estimated \\\theta = 1/\alpha\\ is returned as
`theta`. When the counts show little overdispersion, \\\theta\\ does not
converge and a classed warning (`solomonR_theta_boundary_warning`) is
given. Clustered (CR2) negative-binomial fits are not supported.

`family = MASS::negative.binomial(theta)` fits the NB2 model with the
\\\theta\\ given, which its variance, \\\mu + \mu^2/\theta\\, leaves
without a dispersion to estimate (Cameron & Trivedi, 2013, p. 83). With
`robust = "none"` the covariance is therefore the inverse of the Fisher
information at that \\\theta\\ (Cameron & Trivedi, 2013, Equation 3.31,
p. 82), with a dispersion of 1, and the tests use the normal
distribution (issue \#205).
[`stats::summary.glm()`](https://rdrr.io/r/stats/summary.glm.html) and
[`stats::vcov()`](https://rdrr.io/r/stats/vcov.html) estimate a
dispersion for this family; give them `dispersion = 1` to get the same
standard errors from `model`. These standard errors need the right
\\\theta\\: one that is too small makes them too large, and one that is
too large makes them too small. HC3, the default, does not.

In the package's pre-registered simulation (issue \#62), which reused
the datasets of issue \#44, the NB2 fit with HC3 met the coverage and
Type I tolerances in 85% of the overdispersed contrasts with 50 or 100
participants per cell, against 82% for robust Poisson. That fell short
of the 90% set in advance for recommending it, although its estimates
were on average 3.5% more precise with strong overdispersion. Robust
Poisson therefore remains the recommendation, and Poisson is preferred
when there is no evidence of overdispersion. Model-based NB2 standard
errors fell outside the coverage tolerance in 162 of 384 contrasts and
should not be used.

The degrees of freedom are returned in the `df` columns (`Inf` for
normal reference distributions). Imbens and Kolesár (2016) further
recommend Bell-McCaffrey degrees of freedom for
heteroskedasticity-robust intervals; that refinement is under
evaluation. For non-identity links, the contrasts are on the link scale.

In the package's simulation validation (issues \#10 and \#22), HC3
intervals for the Solomon contrasts were conservative with 10 or fewer
participants per cell (mean coverage of nominal 95% intervals was 0.961
with 6 per cell and 0.958 with 10, and the Pretest x Treatment test had
a Type I error of 0.034 with 6 per cell) and close to nominal with 20 or
more (mean coverage 0.951 to 0.954).

Confidence intervals for the Wald partial R-squared use the noncentral F
method (Steiger, 2004) and are reported only for conventional Gaussian
fits; no corresponding interval is available with robust covariance.

## HC3 at leverage 1

HC3 divides each participant's squared residual by (1 - h)^2, where h is
the participant's hat value, or leverage (MacKinnon & White, 1985). The
model fits a participant whose leverage is 1 exactly, so that term is
0/0, and the HC3 standard error of every estimate that depends on the
participant is undefined. This happens when the pretest varies within
the pretested groups only through one participant, as when every pretest
in one pretested group is the same and all but one in the other are, or
when a covariate varies only through one participant, such as a factor
level that one participant alone holds.
[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
does not check for it.

A participant is taken to be at leverage 1 when the hat value is above
1 - 10^-8. The fit then gives a classed warning,
`solomonR_hc3_leverage_warning`, that names these participants by their
row numbers in the data and suggests `robust = "none"`, and returns the
row numbers as `hc3_leverage`. For each contrast and each coefficient,
the participant's weight in the estimate is computed from the model's QR
decomposition. When that weight is at most 10^-8 times the largest
weight in the estimate, the estimate does not depend on the participant,
whose term takes its limit, 0, and the estimate keeps its HC3 standard
error. Otherwise its standard error, statistic, p-value, interval, and
Wald R-squared are `NA`, and so are the entries of `vcov` that depend on
the participant.
[`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
returns `NaN` throughout in that case, so the HC3 covariance is then
computed from the QR decomposition. For example, in the data of issue
\#173, where the pretest varies in that way, the treatment effect among
unpretested participants, which does not depend on the pretested
participants, keeps its HC3 standard error, and the other three
treatment contrasts and the three pretest effects are `NA`. With
`sensitization_contrast = "unadjusted"`, Pretest x Treatment, and with
several treatments the omnibus test of Pretest x Condition, follow the
leverages of the model they come from, the one without the pretest, and
so keep their results in those data. With several treatments, an omnibus
test is `NA` when one of its contrasts is, and so are the denominator
degrees of freedom of a small-sample (AHT) test. A comparison whose
p-value is `NA` still counts in the Holm or Bonferroni adjustment of the
other comparisons, as if its p-value were the largest, so their
adjustment is conservative. The same rule gives `NA` in the delta method
of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
in the cell means of
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md),
and in
[`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md).
Model-based standard errors (`robust = "none"`) are defined at
leverage 1. The rule is not applied to CR2 fits.

A group with a single analyzable participant also has leverage 1, and
three of the four treatment contrasts depend on that participant. Under
HC3 the fit then stops with an error of class
`solomonR_hc3_singleton_error`.
[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
reports such a group as an error.

## The pretest effect

Solomon (1949) added the unpretested groups to separate the effect of
taking the pretest from the effect of the treatment, and Campbell and
Stanley (1963/1966, p. 25) list the main effect of testing among the
quantities the design estimates. The effects table reports it after the
four treatment contrasts, as pretested minus unpretested participants:

- `Pretest effect | control`: among control participants;

- `Pretest effect | treated`: among treated participants;

- `Pretest main effect`: the equal-weighted average of the two.

The two pretest effects differ by the Pretest x Treatment contrast (with
`y_pre`, by the one adjusted for the pretest, the default; see "Pretest
x Treatment when posttests are missing"): an interaction can be read as
a treatment effect that depends on pretesting or as a pretest effect
that depends on treatment.

With `y_pre`, the pretested groups are compared with the unpretested
groups at the pretested participants' mean pretest, where the centered
pretest is zero. Unpretested participants were never measured, but with
random assignment their expected pretest equals that of the pretested
participants (Solomon, 1949, p. 141), whose combined mean is its best
estimate (Solomon & Lessac, 1968, p. 147). Each pretest effect is
therefore the pretest-adjusted mean of a pretested group minus the mean
of the unpretested group in the same treatment condition: the
differences between the adjusted means that
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
draws (except with `sensitization_contrast = "unadjusted"`, when it
draws the means of the model without the pretest). Without `y_pre`, the
pretest effects are differences between the fitted cell means. When
posttests are missing, the mean pretest can be taken over two sets of
pretested participants; see "The pretest effect when posttests are
missing".

That mean pretest is an estimate of the expected pretest, not a fixed
value, and the pretest effects shift by b for each point it shifts,
where b is the pretest slope. Their standard errors therefore include
its sampling variance, about b^2 s^2 / n for n pretested participants
whose pretests have variance s^2. The estimating equation of the mean is
stacked with those of the model (Stefanski & Boos, 2002): each pretest
effect gains b^2 times the variance of the mean and 2b times the
covariance of the mean with the contrast, estimated in the fit's
covariance type:

- with model-based covariance, the variance of the mean is s^2 / n, and
  the covariance is zero, as it is when the model is correctly
  specified;

- with HC3, the variance is in its jackknife form, and the covariance is
  estimated from the HC3-scaled influence of each participant on the
  coefficients;

- with CR2, the variance is the CR2 variance of the mean, and the
  covariance is estimated from cluster sums with the factor G / (G - 1)
  for G clusters. The degrees of freedom combine the Satterthwaite
  degrees of freedom of the contrast and of the mean by the
  Welch-Satterthwaite formula (Satterthwaite, 1946; Welch, 1947).

With HC3 and model-based covariance, the reference distribution keeps
the residual degrees of freedom of the model. The treatment contrasts do
not depend on the mean, so their standard errors are unchanged. The
coefficient table reports the pretesting coefficient with the model's
standard error, which treats the mean as fixed, and the Wald R-squared
of a pretest effect uses its full standard error and has no interval.

Treating the mean as fixed leaves its variance out at every sample size.
In a simulation check of this correction (not a pre-registered study;
1,000 to 4,000 replications in each of 10 scenarios), with a
pretest-posttest correlation of .8 the 95% intervals of the pretest main
effect that treat the mean as fixed covered 0.90 of the time, with 30
and with 100 participants per cell. With its variance included, the
intervals of the pretest effects covered 0.937 to 0.958 of the time,
within the Monte Carlo tolerance in all 82 cells: HC3, model-based, and
CR2 fits of four-group designs, including one whose pretest slope
differed between the treatment conditions, a design with two treatments,
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
with either inference,
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
and the delta method of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md).

On a link other than the identity, with `y_pre`, the pretest effects
compare the pretested participants' fitted mean at the mean pretest with
the unpretested participants' mean over their unmeasured pretests. With
a nonlinear link, a mean at the average pretest is not the average of
the means over the pretests, so these contrasts differ from the marginal
pretest effect even when the pretest has no effect. This holds for the
log link too, although its treatment rate ratios are collapsible.
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
estimates the pretest effects on a common scale, from standardized risks
or rates (Daniel et al., 2021).

## The pretest effect when posttests are missing

Each pretest effect compares a pretested group, at a mean pretest (the
center), with the unpretested group in the same treatment condition. The
center stands in for the unpretested groups' expected pretest, which
random assignment makes equal to the pretested groups' (Solomon, 1949,
p. 141). With every posttest observed it is the mean pretest of both
pretested groups (Newman et al., 1990, p. 101). When posttests are
missing there are two candidates, and `pretest_center` chooses between
them:

- `"analyzed"` (the default): the mean pretest of the pretested
  participants in the model. It assumes that, within each treatment
  condition, the pretested and the unpretested groups lost the same
  kinds of participants. Random assignment makes that the natural case,
  unless taking the pretest itself changed who dropped out.

- `"observed"`: the mean of every observed pretest among the pretested
  participants, with or without a posttest. It assumes that the
  pretested groups' losses depend at most on the observed pretest, and
  that the unpretested groups' losses are unrelated to baseline as well
  as to the posttest. In the pretested groups this is missingness at
  random given the pretest (Seaman et al., 2013, Definition 3; the
  mapping is the package's inference), the assumption under which
  [`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
  imputes; in one check on issue \#135, normal-theory full-information
  maximum likelihood with the pretest gave the same pretest effects to
  three decimals. It needs the rows of the pretested participants
  without a posttest, with `y_post` missing; without them it gives the
  default.

The two centers differ by m1 (x_in - x_out), and the pretest effects at
the two centers by b m1 (x_in - x_out), where b is the pretest slope, m1
the share of the pretested participants with a pretest who are not in
the model, and x_in and x_out the mean pretests of those in and out of
the model. The data cannot tell which center is right, because the
unpretested groups have no pretest (Campbell, 1957, p. 305), and no
published source decides between them. The default is a judgment, set
out with its reasons in the decision record posted on issue \#135:

- Under the design's null hypothesis, that taking the pretest changes
  neither the posttest nor who stays, random assignment makes all groups
  lose the same kinds of participants, whatever drives the loss, and the
  default's test of a zero pretest effect keeps its level. In the
  record's check (500 data sets of 200 participants per group, about a
  third of the posttests lost by baseline in all four groups), the test
  of the pretest main effect at the .05 level rejected in 5% of the data
  sets at the default and in 54% at the observed center.

- The default fails only when taking the pretest changed who stayed,
  which is itself an effect of pretesting; it then reports that effect
  as an effect on scores, and can be wrong by up to the whole gap, as
  when taking the pretest itself caused the selective loss. When only
  the pretested groups lose posttests, by their pretest, the observed
  center is unbiased and the default is not. When pretesting only adds
  losses at random, the default is exact and the observed center is off
  by the whole gap. When the pretested groups lose by their pretest and
  the unpretested groups lose at random at the same rate, the loss rates
  do not differ and no diagnostic warns: the printed observed center is
  then the only check.

- The default keeps the design's own pretest effect. For the main effect
  it is, when every pretested participant has a pretest (see "Pretested
  participants without a pretest") and up to a term that vanishes when
  the two pretested groups keep equal numbers, the difference between
  the posttest means of the participants analyzed, as the design defines
  the effect (Solomon & Lessac, 1968, p. 147). It does not depend on
  whether the data keep rows for participants without a posttest.

Whenever the two centers differ, the printed fit gives the pretest
effects at both, their difference, and the shares of posttests missing,
and `pretest_sensitivity` returns them, with each group's attrition in
`pretest_sensitivity$attrition`;
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
names the center, its assumption, and the other center. On the identity
link the print also gives the delta line: for each unpretested group,
the difference between its dropouts' and its completers' mean posttest
that the default assumes, which is the difference the pretested
dropouts' pretests predict for them, scaled by the ratio of the loss
rates; `"observed"` assumes 0. This is the delta parameterization of the
National Research Council (2010, pp. 88–89) and Mavridis et al. (2015,
sec. 2), and it assumes that the pretested losses are at random given
the pretest.
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
gives the attrition checks.

**Choosing.** Choose the center before the outcomes are seen, and report
the other as a sensitivity analysis (National Research Council, 2010,
Recommendation 9, p. 4, and Recommendation 15, p. 106; White et al.,
2011). Specify `"observed"` in advance when there are grounds to believe
that the unpretested groups' losses are unrelated to baseline and to the
posttest. The clear case is unpretested groups that lost no posttests,
with a row for everyone randomized to them. A burdensome pretest that
adds losses makes the default doubtful, but it does not make
`"observed"` right. Loss rates that differ between the pretest
conditions suggest that pretesting changed who dropped out, in which
case neither center is free of assumptions. When pretests are missing as
well, the pretest effects at `"observed"` also need them to be missing
completely at random, and `missing_pretest = "drop"` (see "The observed
center" under "Pretested participants without a pretest").

**Cautions.**

- Moving the center changes what the coefficient of `pretested`
  measures, and nothing else in the model. Only the pretest effects, and
  that coefficient with its standard error and covariances, depend on
  the center; the treatment contrasts, Pretest x Treatment, and the
  fitted values do not, on the model's scale. On the risk or rate scale
  of
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
  Treatment \| pretested, the average treatment effect, and Pretest x
  Treatment depend on it as well as the pretest effects.

- The gap above assumes one pretest slope for all conditions, as the
  model has.

- If the treatment conditions lost different kinds of participants,
  neither center gives both conditional pretest effects: in the record's
  case S3 (losses by baseline in the control arms and at random in the
  treated arms, alike in both pretest conditions) the default misstated
  both, although not their average when the pretested groups kept equal
  numbers, and the observed center misstated one of them and their
  average. The adjusted Pretest x Treatment, which does not depend on
  the center, can then be off as well; see "Pretest x Treatment when
  posttests are missing".
  [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
  gives the selection of each pretested condition and, whenever a
  posttest is missing, the raw comparison of posttest means in each
  condition.

- When pretested participants with a posttest lack a pretest, the
  default (`missing_pretest = "indicator"`) corrects only the
  participants with a pretest for the center, and with
  `missing_pretest = "drop"` a loss that relates to baseline biases both
  centers alike. A fit without `y_pre` is not biased by the loss of
  pretests. See "Pretested participants without a pretest", which gives
  the validation study's results for the observed center.

- When loss depends on the posttest itself, both centers understate a
  real pretest effect: in a derivation reported on issue \#135, a true
  effect of 0.3 gave 0.234 at the default and 0.174 at the observed
  center. Neither center protects a test of equivalence; see
  [`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md).

- The default's target is the pretest effect among the participants who
  would be analyzed in either pretest condition. It equals the effect in
  the randomized population only when the pretest effect does not vary
  with what drives the loss.

## Pretest x Treatment when posttests are missing

With `y_pre`, the model adjusts Treatment \| pretested for the pretest
but cannot adjust Treatment \| unpretested, which has no pretest, and
Pretest x Treatment is their difference. When the treatment changes who
drops out in relation to baseline, the adjustment corrects the pretested
contrast and nothing corrects the unpretested one, so the adjusted
Pretest x Treatment carries the unpretested contrast's selection bias.
The unadjusted 2 x 2 analysis of the posttests, the design's own test of
sensitization (Campbell, 1957, p. 303), subtracts two contrasts that are
biased alike when both pretest conditions of each arm lost the same
kinds of participants. The decision record posted on issue \#143 sets
out what follows.

**Both are reported.** Whenever `y_pre` is given, the fit also fits the
model without the pretest (with any `covariates`) on the participants it
analyzed, and the print gives its Pretest x Treatment beside the
adjusted one, as the reporting guidance asks of any adjusted analysis
(Moher et al., 2010, item 18; European Medicines Agency, 2015, sec. 7.5,
p. 11). Both use the fit's covariance (HC3 by default), and the
comparator goes through the fit's own path: the covariates standardized
for its inference, its warnings given with the fit's, and the HC3 rule
at leverage 1. When a posttest is missing, the print adds their
difference and what explains it; that trigger is the package's own.
`sensitization_check` holds every number of the print.

**The primary contrast is prespecified.** `sensitization_contrast`
chooses which estimate fills the Pretest x Treatment row of `effects`:
`"adjusted"` (the default, the released behavior) or `"unadjusted"`. It
is fixed before the data are seen and is never chosen by a test of the
data (European Medicines Agency, 2015, secs. 6.1 and 7.1; Moher et al.,
2010, item 12b). With `"unadjusted"`, Pretest x Treatment is no longer
the difference of the two treatment effects beside it in the table, or
of the pretest effects at the center, all of which stay adjusted for the
pretest. The print gives the pretest effects of the model without the
pretest, whose difference it is. Without covariates they are the raw
pretest effects: differences of posttest means on the identity link,
and, on the log link, log ratios of the means or, with an exposure, of
the rates. Those rates are the observed ones in a Poisson or
quasi-Poisson fit; a fit of another family, such as the negative
binomial, weights participants with different exposures otherwise, and
the rates it estimates need not equal the observed ones.
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md),
and
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
then use the unadjusted contrast and name it, and
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
says that it, and with several treatments the omnibus test of Pretest x
Condition, come from the model without the pretest.
[`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
recommends naming the unadjusted contrast when the treatment may change
who stays.

**The gap, for the linear model.** In the linear model (the gaussian
family on the identity link) with one pretest slope b and no covariates,
adding the pretest changes only the pretested treatment contrast, so

adjusted - unadjusted = -b (xbar_T - xbar_C),

with xbar_T and xbar_C the mean pretests of the pretested participants
analyzed in the treated and control arms. The pretest difference splits
into randomization, the difference of the means of every observed
pretest, and selection by arm, s_T - s_C, where each arm's selection
shift s_t is its analyzed participants' mean pretest minus the mean of
every observed pretest in that arm, with a standard error from its
influence function (Stefanski & Boos, 2002). If both pretest conditions
of each arm lost the same kinds of participants, the adjusted test is
off by I = -b (s_T - s_C): the size of the imbalance times the
prognostic strength of the pretest. The print gives I in outcome units
and in units of the pooled within-cell SD of the posttest, beside the
0.05 SD of attrition bias that the What Works Clearinghouse (2022, p.
40) counts as high, as a reference and not as a switch. An estimate of
that size can be chance: in the simulation study described below, when
treatment did not change who dropped out, I still reached 0.05 SD, in
either direction, in 59% of data sets with 50 participants per group and
in 30% with 200. With several treatments the identity holds for each
comparison, and I_k = -b (s_k - s_C).

**The interval for I.** The print gives I without an interval. Two 95%
intervals are stored in `sensitization_check`: one whose standard error
treats b as fixed (`_fixed`), and one that adds the variance of b by the
delta method (`_delta`). The first leaves out (s_T - s_C)^2 Var(b), so
it is too narrow when the arms' selection differs, which is when I
matters: in the simulation study described below it then covered I in as
few as 79% of data sets. The second covered I in 94% to 96% of data sets
with 200 participants per group and in 93% to 98% with 50, where 3 of 20
tests showed a coverage below 95%. By the rule posted on issue \#143
before the study ran, the print therefore gives neither. Under HC3 both
are `NA` when the standard error of b is undefined (see "HC3 at leverage
1"). Under `robust = "CR2"` both are `NA`: the shifts' standard errors
treat participants as independent, and a clustered interval has not been
validated.

**Which test is right.** With the pretest's term correctly specified,
the adjusted Pretest x Treatment is unbiased when the pretested
participants' loss depends at most on the pretest and the arm, and the
unpretested groups' completers are balanced on baseline between the
arms. The loss may depend on the model's covariates and exposure as well
if each covariate has the same slope in the pretested groups, given the
pretest, as in the unpretested groups, without it. The model has one
slope for each covariate, and a covariate related to the pretest usually
needs two; a loss that depends on such a covariate then biases the
contrast. The unadjusted contrast is unbiased when both pretest
conditions of each arm lost the same kinds of participants, whatever
drives the loss; under the design's full null that holds by
randomization. The data cannot tell which holds, because the unpretested
groups' losses cannot be checked against baseline (Campbell, 1957, p.
305), and equal loss rates do not show that the same kinds of
participants were lost (Bell et al., 2013, p. 1).

Without random assignment the groups can have differed from the start,
and each contrast needs more, with or without losses. The adjusted one
also needs the pretest and the covariates, with the same condition on
the covariates' slopes, to account for whatever else the pretested arms
differed in from the start. A pretest that is not perfectly reliable
usually leaves a part of the difference in what it measures (Campbell
and Stanley, 1963/1966, p. 49, give the caution for the analysis of
covariance of nonequivalent groups). For the unadjusted one, equal
losses are not enough: it is unbiased when the completers of both
pretest conditions of each arm are alike on baseline.

**What the simulation study found.** The study ran under a protocol
posted on issue \#143 before it. Its parts for this function had a
continuous outcome and a linear model with HC3, one treatment or two, 50
or 200 participants per group, a pretest that correlates .5 or .8 with
the posttest, and about a third of the posttests lost (45% in the
treated groups of one pattern), with 5,000 data sets for each scenario.
Both tests of Pretest x Treatment behaved as their assumptions say:

|  |  |  |
|----|----|----|
| **Who was lost** | **Adjusted** | **Unadjusted** |
| A: alike in every group | Unbiased | Unbiased |
| B: alike in both pretest conditions, not in both arms | Off by 0.08 to 0.57 SD | Unbiased |
| C: by baseline in the pretested control group only | Unbiased | Off by -0.17 to -0.29 SD |

In A, the adjusted test had more power. In B, the adjusted test was off
by I and rejected a true null hypothesis in up to 98.5% of data sets,
and the unadjusted one in 4.2% to 5.7%, whether the loss depended on the
baseline, on an attribute that the pretest measures with error, or on
the posttest itself. In C, where the other groups lost a random part of
their participants, the adjusted test rejected a true null hypothesis in
4.7% to 5.4%.

The adjusted Treatment \| pretested is not protected when loss depends
on more than the pretest and the arm: it was off by -0.14 SD when loss
depended on an attribute that the pretest measures with reliability .5,
and by -0.14 to -0.28 SD when it depended on the posttest. For this
function the study says nothing of clustered data, of other outcomes
than continuous ones, or of losses that break the assumptions of both
tests. It had a part for
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
and one, with a binary outcome, for
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md);
their help pages give those results.

**Where an interval for I covers it too rarely.** The rule posted before
the study asks this page to name each case in which a test, corrected
for the number of tests, showed that a stored 95% interval covers I in
fewer than 95% of data sets, without showing that it does so in fewer
than 92.5%. The estimated coverage can then lie somewhat below .925. Its
Monte Carlo standard error is in parentheses, r is the correlation of
pretest and posttest, and n is the number of participants per group. In
six more cases, all with the interval that treats b as fixed, a coverage
below 92.5% was shown. The article "Attrition by Treatment Arm" on the
package's website lists those.

|  |  |  |  |  |  |
|----|----|----|----|----|----|
| **Loss** | **Contrast** | **n** | **r** | **Interval** | **Coverage** |
| Control groups by baseline, treated groups at random | I | 50 | .8 | `_fixed` | .9364 (.0035) |
| The same | I | 200 | .5 | `_fixed` | .9128 (.0040) |
| The same | I | 50 | .5 | `_delta` | .9276 (.0037) |
| Control and treated groups by baseline, in opposite directions | I | 200 | .8 | `_fixed` | .9136 (.0040) |
| The same | I | 50 | .8 | `_delta` | .9340 (.0035) |
| Control groups by baseline, treated groups at random, of which 45% | I | 50 | .8 | `_fixed` | .9368 (.0034) |
| The same | I | 200 | .5 | `_fixed` | .9150 (.0039) |
| Pretested control group by baseline, the others at random | I | 50 | .8 | `_fixed` | .9354 (.0035) |
| The same | I | 200 | .5 | `_fixed` | .9106 (.0040) |
| The same | I | 50 | .5 | `_delta` | .9296 (.0036) |
| Two treatments: control groups by baseline, treated groups at random | I, T1 and control | 50 | .5 | `_fixed` | .9178 (.0039) |
| The same | I, T2 and control | 50 | .5 | `_fixed` | .9144 (.0040) |
| The same | I, T1 and control | 200 | .5 | `_fixed` | .9238 (.0038) |
| The same | I, T2 and control | 200 | .5 | `_fixed` | .9286 (.0036) |
| Two treatments: control groups and those of T1 by baseline, those of T2 at random | I, T2 and control | 50 | .5 | `_fixed` | .9158 (.0039) |
| The same | I, T2 and control | 200 | .5 | `_fixed` | .9228 (.0038) |

The adjusted test is the more precise: with equal cell sizes and
complete data, its variance is about 1 - r^2 / 2 times the unadjusted
one's, for a pretest-posttest correlation r (about 0.875 at r = .5).
Covariates recorded in all four groups and adjusted for in both pretest
conditions reach selection in the unpretested groups too; see
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
item 6.

**Losses.** When a posttest is missing, the print of a fit on the
identity or the log link also gives the posttests missing by group, by
treatment arm, and by pretest condition, in counts and shares, as trial
guidance asks (International Conference on Harmonisation of Technical
Requirements for Registration of Pharmaceuticals for Human Use \[ICH\],
1998, sec. 7.1). Equal rates do not show that the same kinds of
participants were lost (Bell et al., 2013, p. 1).

**Where the split and I are not given.**

- With covariates, the factor of b is the Pretest x Treatment
  coefficient of a regression of the centered pretest on the terms of
  the comparator, so the gap is still exact, but its split and I are
  derived for a model without covariates and are not given.

- With pretested participants kept by `missing_pretest = "indicator"`,
  the gap is, without covariates, -b \[p_T (xbar_T - c) - p_C (xbar_C -
  c)\] + gamma (m_C - m_T), with p_t and m_t the shares of the pretested
  participants analyzed in arm t with and without a pretest, c the
  center, and gamma the coefficient of `pre_missing`. With covariates,
  the factors of -b and -gamma are the Pretest x Treatment coefficients
  of regressions of the centered pretest (0 for those without one) and
  of `pre_missing` on the terms of the comparator. The print gives the
  gap in that form, without the split and I.

- When no pretested participant without a posttest is in the data while
  posttests are missing in the unpretested groups, the dropouts' rows
  may have been removed, and the selection by arm is not estimable: the
  print says so rather than give 0. The removal of only some dropouts'
  rows, such as those of one arm's pretested dropouts, cannot be
  detected: that arm's shift is then 0, and I leaves out that arm's
  selection without a sign of it. Keep a row for every randomized
  participant, with the posttest missing.

- When, in an arm, every pretested participant without a posttest also
  lacks a pretest, the data say nothing of the pretests of those lost
  there, and that arm's shift, computed from the others alone, would
  be 0. Its shift is then `NA`, and the split and I are not given for
  the comparisons that involve it; the print says why.

- Outside the linear model the weights of iteratively reweighted least
  squares differ between participants, and no exact identity holds: with
  a binomial or Poisson family on the identity link, and on the log link
  (on the log scale), the two estimates are printed without the gap. On
  the logit link the log odds ratio is noncollapsible, so the adjusted
  and unadjusted contrasts estimate different quantities (Daniel et al.,
  2021): no link-scale unadjusted contrast is printed,
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  compares the two on its scales, and
  `sensitization_contrast = "unadjusted"` is an error there. The same
  holds on every other link but the identity and log links, such as the
  probit, complementary log-log, and square-root links: the contrast
  conditional on the pretest and the marginal one differ whenever the
  pretest predicts the outcome, so the print and the report give no
  unadjusted contrast there, and `"unadjusted"` is an error.

## Pretested participants without a pretest

A pretested participant can have a posttest but no pretest score, as
when the pretest was lost or skipped. `missing_pretest` says what the
fit does with such participants:

- `"indicator"`, the default of linear, logistic, and Poisson fits,
  keeps them by the missing-indicator method (Groenwold et al., 2012;
  Carpenter & Kenward, 2007, pp. 37–38). Their centered pretest is set
  to 0, so that they sit at the center, and a 0/1 column, `pre_missing`,
  marks them. The column is common to all the conditions, and no
  covariate can take its name. Both centers are computed from observed
  pretests only. The coefficient of `pretested` then compares the
  participants with a pretest, and each pretest effect adds the column's
  mean among the pretested participants analyzed, m, times the column's
  coefficient. That standardizes the pretest effects over all the
  pretested participants analyzed, with a pretest or without, a step
  that is the package's own, by analogy with Morris et al. (2022, p.
  14), who standardize over the distribution of a complete covariate.
  The treatment contrasts and the adjusted Pretest x Treatment are the
  coefficients, as without the column. The unadjusted Pretest x
  Treatment comes from a model without the pretest and without the
  column. A fit in which no pretested participant analyzed lacks a
  pretest is the `"drop"` fit, with no such column. Each pretested group
  needs at least one participant analyzed with a pretest, as under
  `"drop"`, which leaves a group without one empty. Otherwise the fit
  stops and names the group: its pretest effect would rest on the
  column's coefficient alone, estimated in the other groups, or could
  not be estimated at all.

- `"drop"` leaves them out of the model, as every fit did before the
  default changed. It gives the results of those versions, and it is
  still the default of every other family and link.

**The default.** The rules that set it were posted on issue \#142 before
the validation study ran. The study met them for linear fits
([`gaussian()`](https://rdrr.io/r/stats/family.html) with the identity
link), for logistic fits, and for Poisson fits with the log link, the
last two on the risk and rate scales of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
so `"indicator"` is the default of those three, with one treatment or
several. No rule covers another family or link, such as
`"negative_binomial"`, a quasi-family, or a probit link, so their
default stays `"drop"`. The study used HC3 standard errors and the
pretest as the only covariate. Fits with `robust = "none"` or `"CR2"`
and fits with `covariates` have the same default, but the study does not
cover them. The decision record posted on that issue gives the method
and the reasons for each choice below.

**What the indicator assumes.** That losing the pretest did not depend
on the treatment condition: the pretested conditions lost pretests by
the same rule, whatever drove the loss. That holds by design when the
pretest is taken before anyone knows their condition (Zhao & Ding, 2024,
Condition 2). Then the treatment contrasts are consistent (Groenwold et
al., 2012), and so are the pretest effects: on the identity link, each
equals the raw comparison of posttest means plus terms that vanish as
the sample grows (identity (iii) of the decision record, a derivation,
checked numerically on fixed data in the package's tests). When the
conditions lost pretests by different rules in relation to baseline, as
when the condition is known when the pretest is taken, Treatment \|
pretested and the adjusted Pretest x Treatment may be biased under the
indicator (Zhao & Ding, 2024, Prop. S3), where dropping is right for
them if the loss depended only on the pretest and the condition
(Carpenter & Smuk, 2021, Table 2). A fit without `y_pre` is right for
every contrast, at a cost in precision. The unadjusted Pretest x
Treatment under the indicator is that of the fit without `y_pre`, on
everyone analyzed, so it needs no assumption about the lost pretests.

**What the validation study found.** It had 472 scenarios with 5,000
data sets each, 50 or 200 participants per group, and 15% or 33% of the
pretests missing; for linear fits the pretest and the posttest
correlated .5, .7, or .9. See the article "Missing Pretests: Validating
the Default". Bias is in units of the standard deviation of the posttest
in the control groups. For linear fits at the default center, when
losing the pretest did not depend on the condition, whatever else drove
the loss:

- With the indicator, no contrast was off by more than 0.012, the 95%
  intervals held the true value in 94.1% to 96.6% of the data sets, and
  the tests of a true effect of 0 rejected in 3.7% to 5.9%. This held
  with one treatment and with two, with every posttest observed and with
  a third lost by baseline alike in all groups, and when the treatment
  effect varied with baseline.
  [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
  gives the results for logistic and Poisson fits.

- With `"drop"`, the pretest effects were off by up to 0.40 when the
  loss related to the pretest or the posttest, and Treatment \|
  pretested and Pretest x Treatment by up to 0.08 when the treatment
  effect varied with baseline as well. When the loss was completely at
  random, `"drop"` was right too.

**When the loss depends on the condition, the default is badly biased,
much more than `"drop"`.** In the study's case the control condition
lost a third of its pretests by the pretest itself, the lower scores
more often, and the treated condition a third at random:

- With the indicator, Treatment \| pretested was too large by 0.12 to
  0.25 standard deviations. Its 95% intervals held the true value in 62%
  to 91% of the data sets with 50 participants per group and in 8% to
  73% with 200, and its test of a true effect of 0 rejected in 9% to 35%
  and in 27% to 90%. The adjusted Pretest x Treatment was off by as
  much, the average treatment effect by half as much, and the two
  conditional pretest effects by 0.06 to 0.13 in opposite directions, so
  that the pretest main effect was not off.

- With `"drop"`, Treatment \| pretested and Pretest x Treatment were off
  by at most 0.05, but the pretest effects by 0.06 to 0.19.

- Without `y_pre`, no contrast was off by more than 0.006.

If the condition could have influenced who has a pretest, as when
pretests were taken, or lost, after it was known, do not rest on the
default alone. Fit the model with `missing_pretest = "drop"` and without
`y_pre` as well, and compare the three. The print gives the pretest
effects of `"drop"` and the unadjusted Pretest x Treatment beside the
default's, and
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
gives Treatment \| pretested, Pretest x Treatment, and the pretest
effects of a linear fit without the pretest.

**The arm check.** The print and
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
(item 7d) compare, for each treatment against the control, the mean
observed pretest of the pretested participants analyzed, as Hedges' g
with Welch's (1947) t test, the check that Kayembe et al. (2020, sec. 5)
give, and the shares without a pretest, with Fisher's exact test. When
Welch's test gives p \< .05 (the package's rule), the print of a fit
that keeps these participants and
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
say what may be biased. Otherwise the print says that the test does not
show that the loss did not depend on the condition. The rates are a
description only: when they differ but the loss is not selective,
nothing is biased (Kayembe et al., 2020, sec. 3.3). In the validation
study Welch's test rejected in 4.0% to 6.1% of the data sets when the
loss did not depend on the condition, also when one condition lost twice
as many pretests at random as the other. **A nonsignificant check does
not rule the bias out.** In the case above it rejected in only 32% to
34% of the data sets with 50 participants per group, and in 87% to 88%
with 200. Fisher's test rejected there in 3% to 4%, because the two
conditions lost equally many.

**In a clustered design the arm check rejects too often.** Welch's test
treats the participants as independent, also in a clustered (CR2) fit,
and the validation study had no clustered design. When whole clusters
were assigned to the conditions, the difference between the observed
pretests varies more than the test takes it to, by a factor of about 1 +
(n - 1) ICC in its variance, where n is the number of observed pretests
in a cluster and ICC the intracluster correlation (What Works
Clearinghouse, 2022, Equation E.22, p. 172). The test then finds
differences where no loss was selective. In a simulation with clusters
of 20 and 30% of the pretests lost completely at random, it rejected in
12% to 13% of the data sets at an ICC of .05, 20% to 21% at .10, and 30%
to 31% at .20 (4,000 data sets for each case). When every cluster had
participants of both conditions, it rejected in 4% to 5%. The print of a
CR2 fit says that the test ignores the clusters whenever it gives the
test's result.
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
mentions the check only when the test rejects, and says so then.

**What dropping assumes.**

- For the pretest effects: within each pretested condition, those
  without a pretest would have had the same mean posttest as those with
  one. Otherwise each pretest effect is biased; the printed difference
  between kept and dropped shows by how much if the indicator's
  assumption holds.

- For Treatment \| pretested: the loss depended at most on the pretest
  and the condition (Carpenter & Smuk, 2021, Table 2), and the result
  describes the participants with a pretest. It equals the effect among
  all pretested participants only if the treatment effect does not vary
  with what drove the loss. If it does, Pretest x Treatment is biased as
  well (Morris et al., 2022, pp. 12–13).

- For the unadjusted Pretest x Treatment (see "Pretest x Treatment when
  posttests are missing"): within each pretested condition, those
  without a pretest would have had the same mean posttest as those with
  one, as for the pretest effects. When the conditions lost pretests by
  different rules in relation to baseline, it is biased, even if the
  loss depended only on the pretest and the condition.

**Precision.** How the indicator compares depends on the correlation
between the pretest and the posttest. In the study's 360 scenarios with
four groups and a linear fit, the standard deviation of its estimates of
Treatment \| pretested was 0.82 to 0.97 times that of `"drop"` at a
correlation of .5, 0.89 to 1.02 times at .7, and 1.04 to 1.45 times at
.9; for Pretest x Treatment, 0.91 to 0.99, 0.95 to 1.02, and 1.01 to
1.09 times. So at a high correlation the default is the less precise of
the two. Against a fit without `y_pre` it was always the more precise:
0.50 to 0.95 times for Treatment \| pretested and 0.78 to 0.97 times for
Pretest x Treatment.

**Weighting.** The sources advise weighting the rows without a pretest
when the pretest and the posttest correlate above about .6 (White &
Thompson, 2005; Carpenter & Kenward, 2007, pp. 41–42). The method here
is unweighted, because weights that depend on the indicator change what
the treatment contrasts estimate when the treatment effect varies with
what drove the loss, a derivation in the decision record. The study
judged the weighted form by the same rules, and it failed them. When the
treatment effect varied with baseline and the correlation was .9, its
estimates of Treatment \| pretested and Pretest x Treatment were off by
up to 0.06 standard deviations, and its intervals held the true value in
as few as 82% of the data sets. The unweighted form gives up precision
for that: at .9 the standard deviation of its estimates of Treatment \|
pretested was 1.05 to 1.50 times the weighted form's.

**The observed center.** With `pretest_center = "observed"`, only the
participants with a pretest move to the center. The study looked at that
center's own case, posttests lost by baseline in the pretested groups
only, with 200 participants per group and a third of the pretests
missing. The indicator's pretest effects were too large by 0.06 (at a
correlation of .5) and 0.11 (at .9) when the pretests were lost at
random, and by 0.10 and 0.18 when they were lost by the pretest.
`"drop"` was right when they were lost at random and off by 0.18 and
0.32 when they were not, and with every pretest observed the center was
right. At the default center, whose case this is not, the indicator's
pretest effects were off by 0.18 and 0.32, as they were with every
pretest observed.

So at the observed center the indicator needs more than pretests lost at
random. The participants it keeps without a pretest stay at the mean of
the participants analyzed, which puts each pretest effect off by b m
(c_A - c_B), where b is the pretest slope, m the share kept, and c_A and
c_B the analyzed and the observed center (a derivation, which the
numbers above bear out). **Where the observed center is the right one
and pretests were lost at random, use `missing_pretest = "drop"` with
it.** The same holds for the pretest effects at the observed center that
a fit at the default center gives beside its own. The print and
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
say so for a fit at either center, whenever the two centers differ, with
the amount for a linear fit.

**Standard errors.** The indicator's mean, m, is a sample mean, like the
center. A pretest effect's standard error therefore includes the
variance of m and its covariances with the coefficients and the center,
from their estimating equations stacked with the model's (Stefanski &
Boos, 2002), in the fit's covariance type, as for the center (see "The
pretest effect"). With model-based covariance, m has variance m (1 - m)
/ (n - 1) for the n pretested participants analyzed. Moving the center
moves only the participants with a pretest, so a pretest effect moves by
b (1 - m) for each point the center moves, where b is the pretest slope,
and the pretest effects at the two centers differ by b (1 - m) times the
difference between the centers. Clustered (CR2) fits stack the means by
cluster; the validation study does not cover them, so the level of their
tests and the coverage of their intervals with missing pretests are not
known.

**One such participant, or separation.** With exactly one such
participant, the indicator fits that participant exactly, at a leverage
of 1. The treatment contrasts then equal those of `"drop"` exactly
(except Pretest x Treatment with
`sensitization_contrast = "unadjusted"`, whose model has no indicator
and uses that participant's posttest), and each pretest effect differs
from that of `"drop"` by m times the difference, on the scale of the
link, between that participant's posttest and what the `"drop"` fit
predicts for them at the center; on the identity link that is their
residual. A fit with `family = "negative_binomial"` is the exception: it
estimates theta again with that participant in the model, so its
treatment contrasts need not equal those of `"drop"`, nor its pretest
effects differ by exactly that much. Under HC3 the rule of "HC3 at
leverage 1" then gives the pretest effects no standard error, and the
classed warning `solomonR_hc3_leverage_warning` names the indicator as
the cause; `robust = "none"` gives one. Under `robust = "CR2"` that rule
is not applied, as for every CR2 fit, and the pretest effects keep a
standard error. It leaves out the variance of that participant's
posttest, because the model fits them exactly, with a residual of 0. On
the identity link, each pretest effect moves by m for each point of that
posttest, so the part left out is m squared times its variance (a
derivation), which `robust = "none"` includes; the print says so. On the
rate scale of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
more contrasts of a Poisson fit then lose their HC3 standard errors,
treatment contrasts among them (see "Pretested participants without a
pretest" there). Having one such participant is not rare: with 50
pretested participants per condition and 2% of pretests missing, exactly
one is missing in about 27% of studies (binomial arithmetic). In a
logistic fit, and in a count fit on the log link, the indicator's
coefficient has no finite estimate when every participant it marks has
the same outcome (or a count of 0): the outcome is separated (Albert &
Anderson, 1984). The pretest effects are then reported as minus or plus
infinity on the model's scale, with no standard error, test, or
interval, and the classed warning
`solomonR_missing_pretest_separation_warning` says so; the treatment
contrasts keep theirs.
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
estimates the pretest effects from standardized risks or rates, which
are defined.

A pretest effect without a standard error has no equivalence test, so
[`equivalence_solomon()`](https://juhalt.github.io/solomonR/reference/equivalence_solomon.md)
stops for it. When the outcome is separated,
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
stops too, because the adjusted means it draws for the pretested groups
are infinite.
[`plot_solomon_estimation()`](https://juhalt.github.io/solomonR/reference/plot_solomon_estimation.md)
draws the fit, without the pretest effects unless `marginal` gives them.

**A covariate that marks the same participants.** When each of these
participants has a level of a covariate that only they have, such as a
session recorded as "absent", those levels repeat the indicator. The fit
then stops with the error on collinear terms, which names the indicator.
`"drop"` leaves the levels out with the participants. With such levels
in two covariates, they need not repeat it. A logistic or Poisson fit
then stops when the outcomes leave the pretest effects without a finite
estimate, and the error says so. When only some of them have such a
level, it takes up their outcomes, and the pretest effects rest on the
others: they have no HC3 standard error when there is one other, and are
infinite on the model's scale when the others share a binary outcome or
a count of 0, with the warning named above.
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
still estimates them then, but its bootstrap, the default for a logistic
fit, gives no intervals.

**Other links.** On a link other than the identity, a pretest effect at
the indicator's mean averages, on the link scale, the fitted values of
those with and without a pretest. It is not the pretest effect on their
mean posttest, which
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
gives, for a four-group fit of the families it takes, by standardizing
each participant with their own value of the indicator.

**What is reported.** Whenever a pretested participant analyzed lacks a
pretest, under either handling, the print gives their number, the
pretest effects with them kept and dropped and the difference, their
mean posttest beside that of the participants with a pretest, and the
arm check. It also gives the number of those who lack a covariate or the
exposure as well, whom neither handling keeps.
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
gives the pretest effects under the other handling in a sentence, and
`missing_pretest_sensitivity` returns them. A pretested participant who
also lacks the posttest, a covariate, or the exposure is in neither
model. If some of these participants never took the pretest, the pretest
effects under `"indicator"` describe assignment to pretesting. With
`pretest_center = "observed"`, the center also assumes that pretests
were missing completely at random among the pretested participants, so
when they were lost by baseline it is biased under either handling; when
they were lost at random, `"drop"` is right there and `"indicator"` is
not (see "The observed center" above).

## Participants with a missing covariate

A participant who lacks a value of a covariate is left out of the model,
as [`stats::glm()`](https://rdrr.io/r/stats/glm.html) leaves out any row
with a missing value. When such a participant has the posttest and every
other variable of the model, the fit gives a classed warning,
`solomonR_missing_covariate_warning`, with their number, the covariates
they lack, and their groups; the print and the design statement of
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
give the same numbers, and `n_missing_covariate` and
`missing_covariates` return them. Leaving them out assumes that whether
a covariate is missing does not depend on the posttest, given the other
variables of the model; it may depend on the covariate's own value
(Groenwold et al., 2012, p. 1266; Carpenter & Smuk, 2021, Table 2). The
unadjusted Pretest x Treatment comes from a model without the pretest,
so for it leaving them out also assumes that whether a covariate is
missing does not depend on the pretest. It also assumes that the model
is right in every group. The model gives a covariate one slope, but one
that is correlated with the pretest needs a smaller or larger slope in
the pretested groups, whose model has the pretest, than in the
unpretested groups. That does no harm when the covariate is missing in
the same way in every group. When it is not, the adjusted Pretest x
Treatment and the other contrasts can be biased, even if the covariate
explains all of the missingness (a simulation; issue \#193). The
unadjusted Pretest x Treatment does not have this problem, because its
model has no pretest in any group.

The warning, the print, the report, and `n_missing_covariate` name the
groups as the design statement does: in a four-group design "pretested
treatment", "pretested control", "unpretested treatment", and
"unpretested control", whatever the conditions are called; with several
treatments, by the conditions.

A pretested participant who has the posttest and every other variable of
the model but lacks both the pretest and a covariate gets a classed
warning of their own, `solomonR_missing_pretest_covariate_warning`,
which names them by their row numbers in the data (the first 10, and how
many more), with the covariates they lack and their groups;
`missing_pretest_covariate_rows` returns those row numbers. Under
`missing_pretest = "drop"` the covariate alone would not bring them into
the model, so the warning on missing pretests counts them and
`n_missing_covariate` does not; under `"indicator"`, which would keep
them if the covariate were observed, `n_missing_covariate` counts them
and `n_missing_pretest`, the number the indicator keeps, does not. No
one is counted in both. No method keeps these participants yet (issue
\#193).

## Participants with a missing exposure

A participant whose `exposure` is missing (`NA` or `NaN`) is left out of
the model, whose offset it is. solomonR fills in no exposure: a count
over an unknown observation time or population at risk gives no rate.
When such a participant has a posttest and their condition and
pretesting (`treat` and `pretested`) are recorded, the fit gives a
classed warning, `solomonR_missing_exposure_warning`, with their number
and their groups, named as for a missing covariate; the print and the
design statement of
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
give the same numbers, and `n_missing_exposure` returns them. A
participant without a posttest is out of the model whatever the
exposure, and is not counted.

Leaving them out assumes that whether the exposure is missing does not
depend on the posttest, given the exposure and the other variables of
the model; it may depend on the exposure itself. (A derivation: the
model's estimating equations then keep a mean of zero among those who
remain.) The unadjusted Pretest x Treatment comes from a model without
the pretest, so for it leaving them out also assumes that whether the
exposure is missing does not depend on the pretest. The model also takes
the rate not to change with the exposure. If the exposure is related to
the pretest, the rate of the unpretested groups, which have no pretest
in the model, does change with it. When the exposure is then missing by
its own value in some groups and not in others, the contrasts can be
biased. When it is related to the pretest, and missing by its own value,
alike in every group, the pretest effects still move, with either
`pretest_center`, but the treatment contrasts and Pretest x Treatment do
not (derivations and simulations; issue \#206).

Each participant left out who has a posttest, and whose condition and
pretesting are recorded, is counted once. One who lacks the exposure and
a covariate is counted here, not in `n_missing_covariate`. A pretested
participant who lacks the exposure and the pretest is counted, under
`missing_pretest = "drop"`, with the missing pretests and not here,
because the exposure alone would not bring them into the model; under
`"indicator"`, which would keep them without a pretest, they are counted
here. `missing_exposure_also` gives how many of those counted here lack
the pretest and how many lack a covariate as well; one participant can
be in both numbers. Under either handling, a classed warning of its own,
`solomonR_missing_pretest_exposure_warning`, names those who lack both
the pretest and the exposure by their row numbers in the data (the first
10, and how many more); `missing_pretest_exposure_rows` returns all of
those row numbers. `missing_pretest_exposure_covariate` gives how many
of them lack a covariate as well, and the warnings, the print, and the
report say so.

A participant whose condition or pretesting is missing belongs to no
group and is in none of the numbers above; see "Participants with a
missing treatment or pretest assignment".

## Participants with a missing treatment or pretest assignment

`treat` and `pretested` say which group of the design a participant is
in, so one who lacks either belongs to no group, and the model leaves
them out. The fit then gives a classed warning,
`solomonR_missing_assignment_warning`, with the number of these
participants, whether they lack `treat`, `pretested`, or both, and their
row numbers in the data (the first 10, and how many more). The print and
the design statement of
[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
give the numbers too, and `n_missing_assignment` returns them. The
researcher assigns both, so look for the assignment in the study's
records first. When it cannot be found, report the loss and its reason,
as CONSORT 2025 asks for every loss after randomization (Hopewell et
al., 2025, item 22b).

Leaving them out assumes that whether an assignment is missing does not
depend on the posttest, given the other variables of the model, as for a
missing covariate (Groenwold et al., 2012, p. 1266). The unadjusted
Pretest x Treatment comes from a model without the pretest, so for it
leaving them out also assumes that whether an assignment is missing does
not depend on the pretest.

Each of them is counted once, and only here, whatever else they lack: a
pretest, a covariate, the exposure, or the posttest. The numbers by
group, of missing posttests, pretests, covariates, and exposures, do not
have them, because they have no group. When a pretested participant has
a pretest but no recorded condition, the pretest is one of those behind
`pretest_mean_observed`, and the number of pretested participants not
analyzed, which the print and the report give with the pretest center,
says how many lack a recorded condition.

These functions give a warning of the same class and return
`n_missing_assignment` too:
[`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md),
[`tipping_point_solomon()`](https://juhalt.github.io/solomonR/reference/tipping_point_solomon.md),
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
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
Two of them,
[`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
and
[`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
with `ancova = TRUE`, are about the pretested groups, so they do not
count a participant who is known to be unpretested and lacks only
`treat`.
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
and
[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
print the number of these participants and give no such warning.
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
which needs complete data, stops and names what is missing.

## Covariates

`covariates` enter the model as main effects, beside the pretest. The
inference is computed with each numeric covariate standardized, centered
at its mean and divided by its standard deviation over the participants
in the model, and with the pretest, centered already, divided by the
power of two nearest its standard deviation over the pretested
participants in the model (issue \#137). That is a reparameterization of
the same model, so it changes no contrast, standard error, degrees of
freedom, or test, and keeps them accurate when a covariate, such as a
calendar year, lies far from zero relative to its spread, or when a
covariate or the pretest is on a scale far from 1, where the covariances
of the model as given lose accuracy or cannot be computed. `model`,
`coefficients`, and `vcov` are those of the covariates and the pretest
as given, the intercept included. With a pretest or a numeric covariate,
a CR2 `vcov` is therefore a matrix rather than the clubSandwich object,
whose small-sample adjustments belong to the standardized model; that
model's coefficients and covariance are in `covariate_scaling`. The
warnings, such as one that a negative-binomial theta did not converge,
come from the standardized model too, as do `theta` and `dispersion`,
which do not depend on the parameterization. Far from zero, a fit to a
covariate as given can warn where the same model standardized does not.
With a pretest or a numeric covariate, `model$converged` and
`model$iter` describe the fit to the data as given, which is made
silently, not the standardized fit that gave the warnings. The model
fit's warnings are given once the checks for an empty group, a collinear
term, and, under HC3, a group with a single participant have passed, so
a fit that stops at one of these checks gives the error without the
model fit's warnings. The warnings about the data given, raised before
the fit (pretested participants with a missing pretest, `y_pre` given
for unpretested participants, participants left out for a missing
covariate or a missing exposure, pretested participants who lack the
pretest and also a covariate or the exposure), still come before that
error. An error inside the fit itself still comes after the warnings the
fit gave.

Covariates collinear with the other terms stop the fit wherever they
lie. Far from zero, the rounding error of the stored values can make
[`stats::glm()`](https://rdrr.io/r/stats/glm.html) take collinear terms
for distinct ones, such as `z + 1e6` and `2 * z + 3`, or a time of
testing that is the time of enrollment plus a delay, with the times as
dates, so the standardized model is checked too. Each term is regressed
on the terms before it, the covariates after the treatment and pretest
terms, weighted as [`stats::glm()`](https://rdrr.io/r/stats/glm.html)
weighs them. It is taken to be collinear with them when its residual is
within 4 times the rounding error that the regression carries into it,
or within 1e-11 of its norm, the tolerance of
[`stats::glm()`](https://rdrr.io/r/stats/glm.html). That rounding error
is the term's own plus each other term's times the magnitude of its
coefficient, relative to the term's standard deviation, with the error
of each value taken to be `.Machine$double.eps` times its magnitude as
given (the pretest's before it is centered), and that of standardizing,
centering, and weighting it. The residual is computed from the stored
values, accumulated in twice the working precision, rather than taken
from the QR decomposition, whose own rounding the coefficients would
multiply too.

The check guarantees two things.

- An exact relation among the terms (the covariates, the pretest, the
  treatment and pretest indicators, their interaction, and the
  indicators of factors) stops the fit, however far from zero its terms
  lie, however their spreads differ, and in any order of the covariates,
  as long as its values carry no more rounding error than the check
  allows for. Values stored from exact data, or computed from one
  another in a few operations, do not exceed it. The message names a
  term of the relation.
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) fits the model as
  given first and takes a column to be collinear with the columns before
  it, in the order of the model matrix, when its residual on them falls
  below 1e-11 of its norm. That is so for the relation's last column in
  that order whenever the relation's rounding error stays below that
  tolerance, as it does near zero, and for a column whose spread falls
  below about 1e-11 of its distance from zero; in that order the
  interaction `treat:pretested` comes after the covariates. The message
  then names that column. Otherwise it names the relation's last term in
  the order of the check: the treatment and pretest terms first, then
  the covariates in their order.

- A term that is not exactly collinear stops the fit only when its
  residual is within that bound or below the tolerance of
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html). Near zero the
  bound grows with the coefficients: it is about 2.7 \* 10^-15 of the
  term's norm times 1 plus the sum of the magnitudes of its
  coefficients, each times the norm of its term over the term's own. A
  covariate that nearly repeats another, or a combination of others with
  coefficients of order 1, such as a covariate and its copy in single
  precision, or covariates 10^-9 standard deviations apart, has a bound
  of about 5 \* 10^-15, far below that tolerance, which then decides as
  it does for the model as given; such covariates are fitted as
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) fits them, whatever
  other covariates lie far from zero. The bound exceeds that tolerance
  once the sum exceeds about 4,000, as in nested near-collinearity. With
  `z2 = z1 + 1e-6 * e1` and `z3 = e1 + delta * e2`, all near zero, the
  sum is about 2 \* 10^6 and the bound about 5 \* 10^-9 of the norm of
  `z3`, so that the fit goes ahead at `delta = 1e-8` and stops at
  `delta = 3e-9` and below, where
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) still fits the
  model: a residual within the bound cannot be told from that of an
  exact relation between rounded values.

Its limits:

- A relation computed with more rounding error, such as one among values
  rounded to fewer digits, is not exact in double precision, and its
  terms are fitted as nearly collinear ones.

- Nearly collinear covariates far enough from zero that their difference
  falls below about 1e-11 of their distance from zero, such as
  covariates 10^-6 standard deviations apart at 10^6 standard deviations
  from zero, are taken to be collinear by
  [`stats::glm()`](https://rdrr.io/r/stats/glm.html) as given, which
  stops the fit too.

- The check runs once the model as given is fitted. When that fit fails
  itself, as
  [`MASS::glm.nb()`](https://rdrr.io/pkg/MASS/man/glm.nb.html) did with
  "NA/NaN/Inf in 'x'" for an exact relation with a covariate 3 \* 10^10
  standard deviations from zero, the fit stops with that error, as in
  earlier versions, before the check can name a term.

Nearly collinear covariates that are fitted keep accurate standard
errors under every covariance, as far as the design allows: the
coefficients and their covariance are accurate to about
`.Machine$double.eps` times the condition number of the standardized
design, which for two covariates near zero is about the inverse of their
difference in standard deviations. With a numeric covariate the HC3 and
CR2 covariances are therefore computed from the QR decomposition of the
standardized model, as the model-based one is: HC3 from the
participants' influences, and CR2 by clubSandwich in an orthonormal
basis of the same columns, which gives the same covariance, degrees of
freedom, and tests. Formed from the inverse of `X'WX`, as
[`sandwich::vcovHC()`](https://zeileis.codeberg.page/sandwich/reference/vcovHC.html)
and
[`clubSandwich::vcovCR()`](http://jepusto.github.io/clubSandwich/reference/vcovCR.md)
form them, whose condition number is the square of the design's, they
lost accuracy with covariates 10^-7 standard deviations apart or closer,
and earlier versions stopped with "system is computationally singular"
from about 10^-8 near zero. With covariates 10^-8 standard deviations
apart near zero, the standard errors and degrees of freedom of the
contrasts and the coefficients, the statistics of the omnibus tests of
several treatments, and the delta-method standard errors of
[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
agreed with those of the exact reparameterization, the second covariate
replaced by the difference, to about 2 \* 10^-8 of their value under
every covariance in one check, and their p-values to about 10^-6; at
10^-9, to about 2 \* 10^-7 and 3 \* 10^-6. Closer still, the standard
errors of the contrasts agreed to about 10^-6 under HC3 and CR2 at
10^-10, and to 3 \* 10^-5 in one logistic fit under model-based
covariance. The cells of
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
are at the covariates' means, which far from zero are stored with an
error that the large coefficients of nearly collinear covariates
multiply; their standard errors agreed to about 10^-7 at 10^-8 near
zero.

A numeric covariate is standardized whatever its class, such as that of
a variable with value labels read from an SPSS file, or of one wrapped
in [`I()`](https://rdrr.io/r/base/AsIs.html), and so are dates and
times, as the numbers they enter the model as; factors, logical columns,
and character columns enter as given.

## Designs with several treatments

A Solomon N-group design crosses k treatments and a control with
pretesting, giving 2(k + 1) groups: six for two treatments and eight for
three (Steyn, 2009). Give `treat` as a factor or character vector of
conditions and name the control with `control`. One model is then fitted
to all the groups, with an indicator for each treatment, and the four
Solomon contrasts are estimated for each comparison:

- each treatment against the control (`contrasts = "control"`, the
  default);

- every pair of conditions (`contrasts = "pairwise"`);

- or comparisons given as weights over the conditions, such as the main
  effects of two treatments crossed factorially:
  `contrasts = list(Lecture = c(Lecture = 0.5, Both = 0.5, Service = -0.5, None = -0.5))`.
  The weights of each comparison must sum to zero.

Omnibus tests ask whether the conditions differ on each contrast. The
Pretest x Condition test asks whether pretesting changes the effect of
any treatment. Each tests k constraints, one for each treatment against
the control. The `method` column of `omnibus` names the test, which
depends on `robust` and the family:

- `robust = "HC3"` (the default) with a Gaussian family and the identity
  link: the approximate Hotelling's T-squared (AHT) test of Pustejovsky
  and Tipton (2018), a test for small samples. It is their test for
  cluster-robust covariance with each participant as a cluster, so it
  equals the omnibus test of `robust = "CR2"` when `cluster` identifies
  the participants. The Wald statistic Q comes from the HC2 covariance
  matrix (MacKinnon & White, 1985), and Q(\\\eta\\ - k + 1) /
  (\\\eta\\k) is referred to the F distribution with k and \\\eta\\ -
  k + 1 degrees of freedom. \\\eta\\ is computed from the design (the
  group sizes, the pretest, and the covariates) under a working model of
  independent errors with equal variances. It does not depend on the
  outcomes, and `df2` is usually not a whole number. With
  `sensitization_contrast = "unadjusted"`, the Pretest x Condition test
  is that of the model without the pretest, so its \\\eta\\ does not
  involve the pretest. The contrasts keep their HC3 standard errors; the
  omnibus tests use HC2 because the AHT test is built on the estimator
  that is unbiased under the working model (Pustejovsky & Tipton, 2018).

- `robust = "HC3"` with any other family or link: the Wald statistic W
  from the HC3 covariance matrix. W / k is referred to the F
  distribution with k and N - p degrees of freedom, where N - p is the
  residual degrees of freedom, or W to the chi-square distribution with
  k degrees of freedom when the dispersion is fixed (binomial, Poisson,
  and negative-binomial fits). These tests have no small-sample
  correction, and no simulation study of them has been run for several
  treatments.

- `robust = "none"`: the same with the model-based covariance matrix.
  For a Gaussian model with the identity link this is the classical F
  test.

- `robust = "CR2"`: the AHT test with the CR2 covariance matrix of the
  clusters given, from
  [`clubSandwich::Wald_test()`](http://jepusto.github.io/clubSandwich/reference/Wald_test.md)
  with `test = "HTZ"`.

A classed warning, `solomonR_small_df_warning`, is given when an AHT
test has 4 or fewer denominator degrees of freedom. For the AHT tests of
HC3 fits it is also given when a group that a test compares has fewer
than 5 analyzable participants with two or three treatments, or fewer
than 4 with more. The approximation that gives the test its F
distribution needs more than 4 denominator degrees of freedom. For tests
of group means, without pretest scores or covariates, that is assured
for any variances of the groups when every group compared has more than
3 + 4 / (k + 1) participants (Zhang, 2013). With covariates, `df2` can
be 4 or less even then. The Pretest x Condition test and the test of the
conditions averaged over pretest compare all 2(k + 1) groups, Condition
\| pretested compares the pretested groups, and Condition \| unpretested
the unpretested groups. Both conditions depend on the group sizes and
the covariates, not on the outcomes. In a pretested group, only the
participants with a pretest are counted, so
`missing_pretest = "indicator"` names the same groups as `"drop"` does
on the same data, and the warning says so when a group it names has
participants kept without a pretest. Two or more of those participants
inform the contrasts of the groups' means: through the shared
coefficient of `pre_missing` when they lie in several groups, and
through the covariates' slopes when the model has covariates. When only
one is kept, or they all lie in one group and the model has no
covariates, they inform none, and the AHT tests are those of `"drop"` (a
derivation, checked numerically in the package's tests). Otherwise the
AHT tests can differ from those of `"drop"`, and so can the tests with 4
or fewer denominator degrees of freedom that the warning names. With
`sensitization_contrast = "unadjusted"`, Pretest x Condition is the test
of the model without the pretest, which uses the posttests of everyone
kept: they are all counted for that test, and it can differ from that of
`"drop"` even when only one is kept.

An AHT test on HC2 has no statistic and no p-value (`NA`) when the HC2
covariance matrix of the contrasts it tests is singular, that is, when
the residuals of the groups that it compares do not span its k
constraints. Without pretest scores or covariates, a group whose outcome
does not vary has residuals of 0. Condition \| pretested and Condition
\| unpretested are then singular when the outcome does not vary within
two of the groups that they compare, as in a linear probability model in
which no unpretested participant of the control and of one treatment has
an event. The other two tests are singular when it does not vary within
the pretested and the unpretested groups of two conditions. With pretest
scores or covariates, a group has residuals of 0 when its outcome is an
exact linear function of them, with the slopes of the fit. With the
pretest and no covariates, for example, Condition \| pretested is
singular when every pretested participant's score changes by the same
amount from pretest to posttest, or none changes. The unpretested groups
have no pretest scores, and neither does the model that gives the
Pretest x Condition test with `sensitization_contrast = "unadjusted"`.

Computed residuals are 0 only up to rounding error, so the matrix,
standardized by the contrasts' model-based covariance (it is singular
exactly when the HC2 matrix is), is taken as singular when either holds:

- its reciprocal condition number is below the machine epsilon, the rule
  by which base R's [`solve()`](https://rdrr.io/r/base/solve.html)
  refuses a matrix;

- its smallest eigenvalue is at most the square of 10N times the machine
  epsilon times the root mean square of the outcome, for N participants.
  That eigenvalue is a weighted mean of the participants' squared
  residuals, each divided by one minus its leverage, so this rule asks
  whether the residuals that carry some direction of the contrasts are 0
  up to rounding error. That error follows the size of the outcome, the
  other groups' included, so the bound does too.

The second rule catches a test whose groups all have an outcome that
does not vary: its matrix is then made of rounding error alone, the
first rule does not find it singular, and it would give an arbitrary
statistic. Rounding error also depends on the design, so the bound is a
margin, not a proof. In checks of designs whose groups were within 10
times of each other in size and whose covariates were not nearly
collinear, the two rules found every test whose residuals are 0 in exact
arithmetic; in those that the first rule did not find, the root of the
smallest eigenvalue was at most 6% of the root of the bound. With groups
of more different sizes, or nearly collinear covariates, rounding error
can exceed the bound, and the test is then reported with an arbitrary
statistic instead of `NA`. Every such miss in the checks came with
compared groups whose outcome was constant within each group: all of
them, or, in one design, two of three (groups of 2 at 0 among groups of
100,000). With compared groups 100 times the size of the others, the
root reached 83% of the root of the bound. Without nearly collinear
covariates, the smallest ratios of group sizes at which misses were
found were 300, with the compared groups the larger (groups of 1,500
against groups of 5), and 7,500, with them the smaller (groups of 2
among groups of 15,000). The second rule also takes as singular a test
whose groups vary by less than about 10N times the machine epsilon of
the outcome's root mean square: an outcome whose spread is that small
against its distance from zero, or groups whose spread is that small
against the others'. The test's `df2`, which depends on the design
alone, is still given, and a classed warning,
`solomonR_singular_test_warning`, names the test. With `robust = "CR2"`,
the test comes from
[`clubSandwich::Wald_test()`](http://jepusto.github.io/clubSandwich/reference/Wald_test.md),
which makes neither check: on such a matrix it stops or gives an
arbitrary value, depending on rounding error.

With `y_pre`, `sensitization_check` gives both Pretest x Treatment
contrasts of each comparison, adjusted and unadjusted for the pretest,
and, for the linear model, the gap of each comparison and the bias I_k =
-b (s_k - s_C), each treatment against the control; see "Pretest x
Treatment when posttests are missing". With
`sensitization_contrast = "unadjusted"`, the Pretest x Treatment rows of
`effects` and the omnibus test of Pretest x Condition come from the
model without the pretest.

The p-values of each contrast are adjusted across the comparisons, by
Holm's (1979) procedure by default. It controls the familywise error
rate "for any combination of true hypotheses" (p. 65). A comparison
without a p-value still counts among the comparisons (see "HC3 at
leverage 1"). The confidence intervals are not adjusted. The result has
class `solomon_ngroup`.

The effects table ends with the pretest effect in each condition (see
"The pretest effect"), with `comparison` naming the condition:
`Pretest effect | control` for the control and
`Pretest effect | treated` for each treatment, whose p-values are
adjusted across the treatments. The `Pretest main effect`, with
`comparison` `"All conditions"`, is their equal-weighted average over
the k + 1 conditions. Steyn (2009) tests the pretest main effect
separately for each intervention, in the two-way analysis of variance of
that intervention's groups and the control groups that
[`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
carries out; this row averages over all the conditions and is adjusted
for the pretest score.

Published studies with several treatments analyzed them as overlapping
four-group designs: one for each treatment against the control (McCarthy
& Tucker, 2002), or one for each pair of conditions (Mai et al., 2020).
Those analyses reuse the same groups, so their tests are dependent, and
each extra analysis adds to the chance of a false finding. The joint
model asks each question once. In Mai et al.'s (2020) six-group study,
the Pretest x Condition test of the posttests alone (without the pretest
as a covariate), with conventional covariance, gives F(2, 127) = 1.86, p
= .161.
[`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
carries out the sequence of tests Steyn (2009) proposed for these
designs.

**\[experimental\]** The analysis of designs with several treatments is
experimental. The package's first simulation study (issue \#45; 112
scenarios with two or three treatments and 10 to 50 participants per
group, 5,000 replications each) judged the analysis as it then was. The
omnibus tests of its HC3 fits were the Wald tests above, W / k on the F
distribution with k and N - p degrees of freedom, which Gaussian fits
with the identity link no longer give. In that study:

- the treatment contrasts were unbiased, and coverage of their 95%
  intervals was 0.939 to 0.967;

- the familywise error rates of the Holm-adjusted comparisons were at
  most 0.059;

- the former Pretest x Condition test and the former test of the
  conditions averaged over pretest rejected a true null hypothesis in
  0.036 to 0.055 of replications;

- with three treatments and 10 participants per group, the former
  omnibus tests of Condition \| pretested and Condition \| unpretested
  rejected in 0.055 to 0.069 of replications at the .05 level. The rule
  for error control set before the study was therefore not met.

The AHT test replaced those tests for that reason, by an amendment of
the protocol posted on issue \#45 before any run of the new study. That
study has not yet run, so the package reports no simulation results for
the AHT test in Solomon designs, and the analysis stays experimental
until it does. The contrasts, their HC3 standard errors, and the Holm
adjustment have not changed.

The first study did not cover the pretest effects, which were added
later (issue \#104), binary or count outcomes, clustered designs, or
comparisons given as weights. It is reported in the article "Designs
With Several Treatments: Validating the Joint Model".

## References

Albert, A., & Anderson, J. A. (1984). On the existence of maximum
likelihood estimates in logistic regression models. *Biometrika, 71*(1),
1–10. https://doi.org/10.1093/biomet/71.1.1

Bell, M. L., Kenward, M. G., Fairclough, D. L., & Horton, N. J. (2013).
Differential dropout and bias in randomised controlled trials: When it
matters and when it may not. *BMJ, 346*, Article e8668.
https://doi.org/10.1136/bmj.e8668

Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard
errors for linear regression with multi-stage samples. *Survey
Methodology, 28*(2), 169–181.

Cameron, A. C., & Trivedi, P. K. (2013). *Regression analysis of count
data* (2nd ed.). Cambridge University Press.
https://doi.org/10.1017/CBO9781139013567

Campbell, D. T. (1957). Factors relevant to the validity of experiments
in social settings. *Psychological Bulletin, 54*(4), 297–312.
https://doi.org/10.1037/h0040950

Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
quasi-experimental designs for research*. Rand McNally. (Original work
published 1963)

Carpenter, J. R., & Kenward, M. G. (2007). *Missing data in randomised
controlled trials: A practical guide*. Health Technology Assessment
Methodology Programme.
https://researchonline.lshtm.ac.uk/id/eprint/4018500

Carpenter, J. R., & Smuk, M. (2021). Missing data: A statistical
framework for practice. *Biometrical Journal, 63*(5), 915–947.
https://doi.org/10.1002/bimj.202000196

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. https://doi.org/10.1002/bimj.201900297

European Medicines Agency. (2015). *Guideline on adjustment for baseline
covariates in clinical trials* (EMA/CHMP/295050/2013).
https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-adjustment-baseline-covariates-clinical-trials_en.pdf

Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in
clinical research: When and when not to use the missing-indicator method
for analysis. *Canadian Medical Association Journal, 184*(11),
1265–1269. https://doi.org/10.1503/cmaj.110977

Hayes, A. F., & Cai, L. (2007). Using heteroskedasticity-consistent
standard error estimators in OLS regression: An introduction and
software implementation. *Behavior Research Methods, 39*(4), 709–722.
https://doi.org/10.3758/BF03192961

Holm, S. (1979). A simple sequentially rejective multiple test
procedure. *Scandinavian Journal of Statistics, 6*(2), 65–70.
https://www.jstor.org/stable/4615733

Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S.
N., . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
Updated guideline for reporting randomised trials. *BMJ, 389*, Article
e081124. https://doi.org/10.1136/bmj-2024-081124

Imbens, G. W., & Kolesár, M. (2016). Robust standard errors in small
samples: Some practical advice. *The Review of Economics and Statistics,
98*(4), 701–712. https://doi.org/10.1162/REST_a_00552

International Conference on Harmonisation of Technical Requirements for
Registration of Pharmaceuticals for Human Use. (1998). *ICH harmonised
tripartite guideline: Statistical principles for clinical trials E9*.
https://database.ich.org/sites/default/files/E9_Guideline.pdf

Kayembe, M. T., Jolani, S., Tan, F. E. S., & van Breukelen, G. J. P.
(2020). Imputation of missing covariate in randomized controlled trials
with a continuous outcome: Scoping review and new results.
*Pharmaceutical Statistics, 19*(6), 840–860.
https://doi.org/10.1002/pst.2041

Lin, W. (2013). Agnostic notes on regression adjustments to experimental
data: Reexamining Freedman's critique. *The Annals of Applied
Statistics, 7*(1), 295–318. https://doi.org/10.1214/12-AOAS583

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician, 54*(3), 217–224.
https://doi.org/10.1080/00031305.2000.10474549

MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
covariance matrix estimators with improved finite sample properties.
*Journal of Econometrics, 29*(3), 305–325.
https://doi.org/10.1016/0304-4076(85)90158-7

Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness
of transfer interventions using Solomon four-group designs. *Education
Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092

Mavridis, D., White, I. R., Higgins, J. P. T., Cipriani, A., & Salanti,
G. (2015). Allowing for uncertainty due to missing continuous outcome
data in pairwise and network meta-analysis. *Statistics in Medicine,
34*(5), 721–741. https://doi.org/10.1002/sim.6365

McCarthy, A. M., & Tucker, M. L. (2002). Encouraging community service
through service learning. *Journal of Management Education, 26*(6),
629–647. https://doi.org/10.1177/1052562902238322

Moher, D., Hopewell, S., Schulz, K. F., Montori, V., Gøtzsche, P. C.,
Devereaux, P. J., Elbourne, D., Egger, M., & Altman, D. G. (2010).
CONSORT 2010 explanation and elaboration: Updated guidelines for
reporting parallel group randomised trials. *BMJ, 340*, Article c869.
https://doi.org/10.1136/bmj.c869

Morris, T. P., Walker, A. S., Williamson, E. J., & White, I. R. (2022).
Planning a method for covariate adjustment in individually randomised
trials: A practical guide. *Trials, 23*, Article 328.
https://doi.org/10.1186/s13063-022-06097-z

National Research Council. (2010). *The prevention and treatment of
missing data in clinical trials*. The National Academies Press.
https://doi.org/10.17226/12955

Newman, I., Benz, C., & Williams, J. D. (1990). Alternatives in
analyzing the Solomon four group design. *Multiple Linear Regression
Viewpoints, 17*(2), 91–103. https://ojs.lib.ua.edu/glmj/article/view/125

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. https://doi.org/10.1080/07350015.2016.1247004

Rajh-Weber, H., Huber, S. E., & Arendasy, M. (2025). A practice-oriented
guide to statistical inference in linear modeling for non-normal or
heteroskedastic error distributions. *Behavior Research Methods,
57*(12), Article 338. https://doi.org/10.3758/s13428-025-02801-4

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
https://doi.org/10.2307/3002019

Seaman, S., Galati, J., Jackson, D., & Carlin, J. (2013). What is meant
by "missing at random"? *Statistical Science, 28*(2), 257–268.
https://doi.org/10.1214/13-STS415

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
https://doi.org/10.1037/h0062958

Solomon, R. L., & Lessac, M. S. (1968). A control group design for
experimental studies of developmental processes. *Psychological
Bulletin, 70*(3, Pt. 1), 145–150. https://doi.org/10.1037/h0026147

Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation.
*The American Statistician, 56*(1), 29–38.
https://doi.org/10.1198/000313002753631330

Steiger, J. H. (2004). Beyond the F test: Effect size confidence
intervals and tests of close fit in the analysis of variance and
contrast analysis. *Psychological Methods, 9*(2), 164–182.
https://doi.org/10.1037/1082-989X.9.2.164

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
https://doi.org/10.18848/1833-1874/CGP/v03i01/37588

Tipton, E. (2015). Small sample adjustments for robust variance
estimation with meta-regression. *Psychological Methods, 20*(3),
375–393. https://doi.org/10.1037/met0000011

Venables, W. N., & Ripley, B. D. (2002). *Modern applied statistics with
S* (4th ed.). Springer. https://doi.org/10.1007/978-0-387-21706-2

Welch, B. L. (1947). The generalization of "Student's" problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. https://doi.org/10.1093/biomet/34.1-2.28

What Works Clearinghouse. (2022). *What Works Clearinghouse procedures
and standards handbook, version 5.0* (WWC 2022008REV). U.S. Department
of Education, Institute of Education Sciences, National Center for
Education Evaluation and Regional Assistance.
https://ies.ed.gov/ncee/wwc/Handbooks

White, I. R., Horton, N. J., Carpenter, J., & Pocock, S. J. (2011).
Strategy for intention to treat analysis in randomised trials with
missing outcome data. *BMJ, 342*, Article d40.
https://doi.org/10.1136/bmj.d40

White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
baseline measurements in randomized trials. *Statistics in Medicine,
24*(7), 993–1007. https://doi.org/10.1002/sim.1981

Zhang, J.-T. (2013). Tests of linear hypotheses in the ANOVA under
heteroscedasticity. *International Journal of Advanced Statistics and
Probability, 1*(2), 9–24. https://doi.org/10.14419/ijasp.v1i2.908

Zhao, A., & Ding, P. (2024). To adjust or not to adjust? Estimating the
average treatment effect in randomized experiments with missing
covariates. *Journal of the American Statistical Association, 119*(545),
450–460. https://doi.org/10.1080/01621459.2022.2123814

## Examples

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

# The four treatment contrasts and the three pretest effects, as a data
# frame; tidy(fit) returns the same table.
fit$effects
#>                   contrast  estimate std.error  statistic  df    p.value
#> 1   ATE (avg over pretest)  2.663415  1.583848  1.6816102 115 0.09535823
#> 2      Pretest x Treatment -1.939837  3.167696 -0.6123810 115 0.54149471
#> 3    Treatment | pretested  1.693497  2.250717  0.7524252 115 0.45333277
#> 4  Treatment | unpretested  3.633333  2.229029  1.6300074 115 0.10583600
#> 5 Pretest effect | control  3.419918  2.383175  1.4350264 115 0.15399366
#> 6 Pretest effect | treated  1.480082  2.395866  0.6177647 115 0.53795186
#> 7      Pretest main effect  2.450000  1.789210  1.3693193 115 0.17356774
#>     conf.low conf.high          r2 r2_lo r2_hi
#> 1 -0.4738832  5.800713 0.023999535    NA    NA
#> 2 -8.2144330  4.334759 0.003250361    NA    NA
#> 3 -2.7647416  6.151735 0.004898871    NA    NA
#> 4 -0.7819436  8.048610 0.022581961    NA    NA
#> 5 -1.3006916  8.140528 0.017591946    NA    NA
#> 6 -3.2656680  6.225831 0.003307574    NA    NA
#> 7 -1.0940810  5.994081 0.016043078    NA    NA

# A six-group design: two treatments and a control (Mai et al., 2020).
fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                        control = "Control", data = mai2020)
fit6
#> Solomon GLM (unified model), N-group design
#> Conditions: RP, GS; control: Control. With and without a pretest: 6 groups.
#> Formula: y ~ (treat_RP + treat_GS) * pretested + pre_obs
#> Covariance: HC3 heteroskedasticity-consistent; t tests (df = 126)
#> 
#> Omnibus tests (small-sample AHT tests; Pustejovsky & Tipton, 2018)
#> Test                                  Statistic      p
#> Condition (avg over pretest)  F(2, 82.7) = 1.16  0.320
#> Pretest x Condition           F(2, 82.7) = 1.81  0.170
#> Condition | pretested         F(2, 51.2) = 2.32  0.108
#> Condition | unpretested       F(2, 37.9) = 0.75  0.481
#> 
#> Contrasts
#> Comparison      Contrast                        Est (SE)      t   df      p  p adj.           95% CI
#> RP vs Control   ATE (avg over pretest)    -0.035 (0.078)  -0.44  126  0.659   0.659  [-0.189, 0.120]
#> GS vs Control   ATE (avg over pretest)     0.088 (0.080)   1.10  126  0.275   0.551  [-0.071, 0.247]
#> RP vs Control   Pretest x Treatment       -0.290 (0.156)  -1.85  126  0.066   0.133  [-0.599, 0.020]
#> GS vs Control   Pretest x Treatment       -0.091 (0.161)  -0.57  126  0.571   0.571  [-0.409, 0.227]
#> RP vs Control   Treatment | pretested     -0.179 (0.107)  -1.67  126  0.097   0.193  [-0.392, 0.033]
#> GS vs Control   Treatment | pretested      0.042 (0.099)   0.43  126  0.670   0.670  [-0.154, 0.239]
#> RP vs Control   Treatment | unpretested    0.110 (0.114)   0.97  126  0.335   0.585  [-0.115, 0.336]
#> GS vs Control   Treatment | unpretested    0.134 (0.126)   1.06  126  0.293   0.585  [-0.117, 0.384]
#> Control         Pretest effect | control   0.097 (0.104)   0.93  126  0.355   0.355  [-0.109, 0.303]
#> RP              Pretest effect | treated  -0.193 (0.119)  -1.62  126  0.108   0.217  [-0.429, 0.043]
#> GS              Pretest effect | treated   0.005 (0.125)   0.04  126  0.965   0.965  [-0.241, 0.252]
#> All conditions  Pretest main effect       -0.030 (0.069)  -0.44  126  0.661   0.661  [-0.166, 0.106]
#> 
#> p adj.: adjusted by Holm's (1979) procedure within each contrast, across the 2 comparisons.
#> p adj. of the treatments' pretest effects: adjusted by Holm's (1979) procedure across the 2 treatments.
#> Confidence intervals are not adjusted.
#> Pretest effects: pretested minus unpretested participants in each condition,
#> at the pretested participants' mean pretest (3.129), with standard errors
#> that include the sampling variance of that mean.
#> 
#> Missing posttests and the pretest effects
#>   Centered at 3.13, the mean pretest of the 74 pretested participants analyzed
#>   (default).
#>   Every observed pretest: 3.16 (118 participants, 44 without a posttest).
#>                              analyzed   observed   difference
#>   Pretest effect | Control      0.097      0.111       -0.014
#>   Pretest effect | RP          -0.193     -0.179       -0.014
#>   Pretest effect | GS           0.005      0.020       -0.014
#>   Pretest main effect          -0.030     -0.016       -0.014
#>   Posttests missing: pretested 37.3%, unpretested 36.6% (29% to 46% by group).
#>   Pretested participants' mean pretest: 3.21 without a posttest, 3.13 with one.
#>   The default assumes that each unpretested group's dropouts would have scored
#>   0.04 (Control), 0.05 (RP), and 0.03 (GS) above its completers, as the
#>   pretested dropouts' pretests predict for them (0.04); "observed" assumes 0.
#>   The data cannot tell which center is right. See ?check_solomon_missing.
#> 
#> Pretest x Treatment with missing posttests (issue #143)
#>                                      estimate   95% CI (HC3, the fit's covariance)
#>   RP vs Control, adjusted (primary)     -0.29   [-0.60, 0.02]
#>   RP vs Control, unadjusted 2 x 2       -0.29   [-0.61, 0.03]
#>   GS vs Control, adjusted (primary)     -0.09   [-0.41, 0.23]
#>   GS vs Control, unadjusted 2 x 2       -0.08   [-0.40, 0.25]
#>   Posttests missing by group: pretested RP 11 of 35 (31%), pretested GS 10 of
#>   33 (30%), pretested Control 23 of 50 (46%), unpretested RP 9 of 31 (29%),
#>   unpretested GS 12 of 27 (44%), unpretested Control 13 of 35 (37%); by
#>   treatment arm: RP 20 of 66 (30%), GS 22 of 60 (37%), Control 36 of 85 (42%);
#>   by pretest condition: pretested 44 of 118 (37%), unpretested 34 of 93 (37%).
#>   RP vs Control: difference 0.00 = -b x (completers' mean pretest, RP - Control)
#>                                  = -0.45 x (-0.01).
#>   The pretest difference -0.01 is 0.02 from randomization and -0.03 from
#>   selection by arm (selection shift -0.03 in RP, -0.01 in Control).
#>   GS vs Control: difference -0.01 = -b x (completers' mean pretest, GS - Control)
#>                                   = -0.45 x 0.03.
#>   The pretest difference 0.03 is 0.10 from randomization and -0.07 from
#>   selection by arm (selection shift -0.07 in GS, -0.01 in Control).
#>   If both pretest conditions lost alike within each condition, the adjusted
#>   test is off by 0.01 for RP vs Control (0.03 outcome SD) and 0.03 for GS vs
#>   Control (0.08 outcome SD); the What Works Clearinghouse (2022, p. 40) counts
#>   0.05 SD of attrition bias as high.
#>   The unadjusted test assumes that; the adjusted test assumes the unpretested
#>   groups' completers are balanced on baseline. The data cannot tell which holds
#>   (Campbell, 1957, p. 305). See ?check_solomon_missing.
#> 
#> Experimental: the package's first simulation study (issue #45) judged the
#> omnibus tests that Gaussian fits with the identity link and robust = "HC3"
#> gave then, Wald F tests on the HC3 covariance. With three treatments and
#> 10 participants per group, those tests of Condition | pretested and
#> Condition | unpretested rejected in up to 6.9% of replications at the .05
#> level. No other test, and no family of adjusted comparisons, failed the
#> study's rule. Such fits now give small-sample AHT tests (Pustejovsky &
#> Tipton, 2018), whose simulation study has not yet run. See
#> ?fit_solomon_glm.

# Posttests are missing in mai2020, so the print gives the pretest effects
# at both centers; pretest_sensitivity returns them.
fit6$pretest_sensitivity$difference
#>       comparison                 contrast     analyzed    observed  difference
#> 1        Control Pretest effect | control  0.096756795  0.11104521 -0.01428842
#> 2             RP Pretest effect | treated -0.192930604 -0.17864219 -0.01428842
#> 3             GS Pretest effect | treated  0.005477319  0.01976574 -0.01428842
#> 4 All conditions      Pretest main effect -0.030232163 -0.01594375 -0.01428842
```
