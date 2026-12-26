# Distinguish structural and incidental missingness in a Solomon design

**\[stable\]** Classifies missing values in Solomon design data and
explains the supported response to each kind. Pretest scores are
*structurally absent* for participants assigned to the unpretested
groups: withholding the pretest is the experimental manipulation
(Solomon, 1949), so those values must never be imputed. Other missing
values are *incidental* and are handled according to the missing-data
literature (Rubin, 1976; Little & Rubin, 2019).

## Usage

``` r
check_solomon_missing(
  y_post,
  treat,
  pretested,
  y_pre = NULL,
  control = NULL,
  data = NULL,
  covariates = NULL
)
```

## Arguments

- y_post:

  Numeric posttest scores.

- treat:

  Treatment indicator coded 0/1 (or logical); or a factor or character
  vector of conditions, with the control named by `control`.

- pretested:

  Pretest indicator coded 0/1 (or logical).

- y_pre:

  Optional numeric pretest scores, missing by design for unpretested
  participants.

- control:

  The control condition when `treat` is a factor or character vector
  with more than two conditions, a Solomon N-group design; see
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
  With two conditions the result is the same as with a 0/1 `treat`.

- data:

  Optional data frame. When supplied, the other data arguments are
  looked up in it first, as bare column names (`y_post = post`) or as
  strings (`y_post = "post"`).

- covariates:

  Optional covariates recorded in all groups, such as gender, in the
  forms that
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  takes: a data frame; a numeric, logical, or factor vector; a numeric
  or logical matrix; or, with `data`, the names of its columns or one
  column by its bare name. They are named, and other forms stop with an
  error, as there. A matrix column of several columns, such as
  `d$two <- cbind(d$age, d$z)` makes, is shown by one table per column,
  named as in the fit: the column's name followed by each column's own
  name, or by its position (`two1`, `two2`). A character one given by
  its bare name stops, as in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  with `y_pre` or without it. Loss is shown by each covariate (see
  "Missing posttests and the pretest effects"). With numeric `y_pre`,
  the covariates also enter the fit behind the gap and the delta line. A
  covariate that this fit refuses for its name or its form stops with
  the error that
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  gives: one with a name that the model reserves, such as `y`, or a
  logical or character matrix column of several columns given by its
  name or in a data frame. Without numeric `y_pre` no fit is made, but a
  covariate named `pre_obs`, `condition`, or `log_exposure`, names
  reserved in every fit, stops all the same. When the fit fails on a
  covariate's values, for example on a factor with one level among the
  participants analyzed, and the one with `missing_pretest = "drop"`
  fails too when pretested participants lack a pretest, the print says
  that the gap and the delta line could not be computed, with the fit's
  error message (`gap_error` under Value).

## Value

An object of class `solomon_missing`, a list with:

- `by_cell`: the counts in each Solomon cell, in the columns `group`,
  `cell`, `pretested`, `treat`, `n`, `posttest_missing`,
  `pretest_structural`, `pretest_incidental`, and `pretest_unexpected`.

- `counts`: the totals by category.

- `pattern`: `"none"`, `"structural"`, `"incidental"`, or `"mixed"`.

- `guidance`: for each category present, its count, the interpretation,
  the supported response, and the sources (`category`, `n`,
  `interpretation`, `response`, and `sources`).

- `pretest_supplied`: whether pretest scores were supplied.

The checks of missing posttests for the pretest effects (see "Missing
posttests and the pretest effects"), the elements that need a pretest
being `NULL` without a numeric `y_pre`:

- `attrition`: `groups`, each group's `condition`, `pretested`, `n`,
  `posttest_missing`, and `share`; `overall`, the share missing;
  `by_pretest`, the shares of the pretested and the unpretested;
  `pretest_difference`, the first minus the second; `by_condition`, the
  share missing in each condition; `condition_difference`, the largest
  difference between conditions; `p.value`, Fisher's exact test of loss
  by pretest condition; `differ`, whether it is below .05;
  `condition_p.value`, Fisher's test of loss by condition, pooled over
  the pretest conditions; and `condition_test`, `"exact"` or
  `"simulated"`.

- `pretest_scores`: for each pretested condition, `n` participants with
  a pretest and their mean pretest `mean_all`; `n_with` and `mean_with`
  for those with a posttest; `n_without` and `mean_without` for those
  without; `difference` (without minus with); `shift` (with minus all);
  and `shift_se`, its standard error.

- `selection_test`: the Wald test of equal shifts, its `statistic`
  (chi-square), `df`, and `p.value`; and `selection_differ`, whether the
  p-value is below .05.

- `selection_by_arm`: for each comparison of a treatment with the
  control (item 3), the `selection` by arm and `selection_sd`, in pooled
  pretest SD units; the pretest `slope` b and its `slope_se`; the bias
  of the adjusted Pretest x Treatment of a linear model, `bias`, with
  `bias_se_fixed`, `bias_conf_low_fixed`, and `bias_conf_high_fixed`
  (the pretest slope treated as fixed) and `bias_se_delta`,
  `bias_conf_low_delta`, and `bias_conf_high_delta` (its variance
  added); `sd_posttest` and `bias_sd`, the bias in its units; and the
  completers' pretest `g`, `g_conf_low`, `g_conf_high`, and `g_band`.
  `NULL` when the fit fails. `selection_bias_reason` is `NULL`,
  `"no_pretested_dropouts"`, or `"dropouts_without_pretest"` (see
  `bias_reason` of `sensitization_check` in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md))
  when the selection and the bias are not estimable for some comparison
  (and `NA` in the table).

- `gap`: `slope`, `m1`, the mean pretest of the pretested participants
  `analyzed` and `not_analyzed`, the `gap` between the centers,
  `predicted`, what the pretested dropouts' pretests predict for them,
  and, when pretested participants without a pretest are in the model,
  `share`, the p of item 4.

- `unpretested`: for each unpretested group, `condition`, `n`,
  `posttest_missing`, `m0`, and `delta`, the offset the default assumes.

- `gap_error`: only when the model behind `gap` and `unpretested` could
  not be fitted to the data, so that both are `NULL`: the error message
  of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  with `missing_pretest = "drop"` when pretested participants lack a
  pretest, because the two then come from that fit if the default one
  fails. It happens, for example, when a covariate has one level among
  the participants analyzed, or when no participant of a pretested group
  has both scores. When a posttest is missing, the print gives it in
  place of items 4 and 5.

- `covariates`: one table for each covariate, and for each column of a
  matrix column: by pretest condition and level, `n`,
  `posttest_missing`, `share`, `analyzed_share`, `p.value`, and `test`
  (`"exact"` or `"simulated"`); or, for a numeric covariate with more
  than two values, its mean among those with (`mean_with`) and without
  (`mean_without`) a posttest. `NULL` without `covariates`. The levels
  are listed in the C locale's order (the order of the characters'
  Unicode code points, in which capital letters come before lower-case
  ones and accented letters after both), whatever the session's
  collation, and a factor's levels in that order too, not in its own
  level order. The levels are those of the data, unchanged: text as
  [`read.csv()`](https://rdrr.io/r/utils/read.table.html) returns it is
  taken by its bytes, which gives that order for a UTF-8 file in any
  session. So the p-value simulated under the fixed seed is the same in
  every session.

- `missing_pretest`: for each pretested condition (item 7), the
  participants with a posttest and no pretest (`n_without_pretest`, and
  `mean_without_pretest`, their mean posttest), those with both scores
  (`n_with_pretest` and `mean_with_pretest`), those with a pretest and
  no posttest (`n_pretest_only`), and those with neither (`n_neither`);
  the `difference` of the mean posttests (without minus with), its Welch
  `std.error`, `statistic`, `df`, and `p.value`; the `share` without a
  pretest among those with a posttest; and `observable`, that share
  times the difference with minus without.

- `missing_pretest_effects`: when a pretested participant with a
  posttest and every one of the `covariates` lacks a pretest, the
  pretest effects with such participants `kept` and `dropped`, and the
  `difference` (item 7c); otherwise `NULL`, and also `NULL` when the
  model that keeps them could not be fitted to the data, for example
  because no participant of a pretested group has both scores. When only
  the fit without them stops, for example because a covariate has one
  value among the others, `dropped` and `difference` are `NA`.

- `missing_pretest_effects_error`: only when one of these models gives
  no estimates, the error message of
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
  which the print gives in place of item 7c or, when only `dropped` is
  missing, below its table.

- `missing_pretest_effects_reason`: `"covariates_missing"`, only when
  there are pretested participants with a posttest and no pretest and
  all of them also lack a covariate, so that neither fit uses them. The
  print says so in place of item 7c.

- `missing_pretest_arm_check`: when a pretested participant with a
  posttest lacks a pretest, the arm check (item 7d), in the columns of
  `missing_pretest_arm_check` in
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md);
  otherwise `NULL`.

- `raw_pretest_effects`: the pretest effects of a fit without the
  pretest, in the columns of an effects table, when a posttest is
  missing or a pretested participant lacks a pretest; otherwise `NULL`.

- `raw_sensitization`: with `raw_pretest_effects`, the Pretest x
  Treatment of each comparison, `"adjusted"` for the pretest and `"raw"`
  (`analysis`), in the columns of an effects table. The adjusted one is
  that of the default fit, which keeps the pretested participants
  without a pretest.

- `raw_treatment_pretested`: when a pretested participant with a
  posttest lacks a pretest, Treatment \| pretested of each comparison in
  the same form; otherwise `NULL`.

- `covariates_by_condition`: for each covariate (item 6), by pretest
  condition and treatment condition among those with a posttest: `n`,
  `mean`, `sd`, and Hedges' `g` against the control with `g_conf_low`
  and `g_conf_high`; or, for a covariate with levels, `analyzed_share`
  at each `level`. `NULL` without `covariates`.

- `unverifiable`: whether any unpretested posttest is missing.

For a design with several treatments, `by_cell` has one row for each of
the 2(k + 1) groups, its `treat` column holds the condition, and
`conditions` names the control and the treatments.

## Details

Categories:

- **Structural pretest absence**: unpretested participants have no
  pretest. Unlike planned missing-data designs, in which unmeasured
  values exist and can be imputed (Graham et al., 2006), an imputed
  pretest here would describe a measurement that never occurred.

- **Incidental pretest missingness**: pretested participants without a
  pretest score.
  [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
  handles those who have a posttest as its argument `missing_pretest`
  says. `"indicator"`, the default of linear, logistic, and Poisson
  fits, keeps them by the missing-indicator method (Groenwold et al.,
  2012, pp. 1266, 1269; Carpenter & Kenward, 2007, pp. 36–38): their
  pretest is set to the mean of the observed pretests, without using
  treatment or outcome, and an indicator marks them. Because treatment
  is randomized, that does not bias the treatment effect (White &
  Thompson, 2005), whatever drives the loss, provided losing the pretest
  did not depend on the treatment condition; when it did, the bias can
  be large (item 7d below). `"drop"` leaves them out, which assumes for
  the pretest effects that, in each pretested group, those without a
  pretest would have had the same mean posttest as those with one; when
  their loss relates to baseline, the pretest effects are biased (issue
  \#142). The other analyses use complete cases and warn. If the pretest
  was never administered, report the departure and analyze participants
  as assigned.

- **Incidental posttest missingness**: missing outcomes. For the
  treatment contrasts, complete-case analysis is unbiased when
  missingness is unrelated to the outcome given the variables in the
  model (Little & Rubin, 2019); attrition that differs across the groups
  should be reported. The pretest effects also depend on the mean
  pretest at which the pretested groups are compared; see "Missing
  posttests and the pretest effects" below.

- **Unexpected pretest scores**: pretest values recorded for unpretested
  participants, which usually indicate a coding or assignment error.
  They are ignored by solomonR analyses.

- **Unassigned participants**: missing treatment or pretest assignment.

Pretest categories are `NA` when `y_pre` is not supplied.

Designs with several treatments: give `treat` as a factor or character
vector of conditions and name the control with `control`. The counts are
then given for each of the 2(k + 1) groups of a design with k treatments
(Steyn, 2009): each treatment and the control, with and without a
pretest.

Not supported: this function does not test the missingness mechanism,
perform imputation, or provide sensitivity analyses for outcome
missingness that depends on unobserved values.

## Missing posttests and the pretest effects

With a pretest covariate, the pretest effects compare the pretested
groups, at a mean pretest, with the unpretested groups, and when
posttests are missing that mean can be taken over the pretested
participants analyzed (the default of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md))
or over every observed pretest (`pretest_center = "observed"`); see "The
pretest effect when posttests are missing" in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
The data cannot tell which is right. The result gives the checks of the
decision record on issue \#135 (section 5), with the additions of the
decision record on issue \#143 (section 5), and the print method
summarizes them. No test decides what is shown: the tests below are
descriptions.

1.  **Posttests missing by group**: the overall rate, and the
    differential attrition between the pretest conditions and between
    the conditions (What Works Clearinghouse, 2022, p. 40). Equal rates
    do not show that the same kinds of participants were lost (Campbell
    & Stanley, 1963/1966, pp. 15–16). When Fisher's exact test of loss
    by pretest condition gives p \< .05, the print says that the loss
    rates differ, which suggests that taking the pretest changed
    attrition, so that neither center is assured. That rule is the
    package's: no source fixes one for the pretest conditions. Fisher's
    test of loss by treatment condition, pooled over the pretest
    conditions, is given as a description, as Steyn (2009, step 7) tests
    the rates by treatment: an exact test with two conditions, and with
    more a p-value simulated from 10,000 tables, as for the covariates
    (item 6). The low and high attrition classes of the What Works
    Clearinghouse are not given: they rest on rates, and equal rates can
    hide different selection.

2.  **Pretest scores of those lost**: for each pretested group, the mean
    pretest of the participants with and without a posttest (Campbell,
    1957, pp. 301–302; Campbell & Stanley, 1963/1966, pp. 15–16).

3.  **Selection by condition**: each pretested condition's selection
    shift, the mean pretest of those with a posttest minus that of every
    participant with a pretest, with its standard error from the shift's
    influence function (Stefanski & Boos, 2002), and a Wald chi-square
    test of equal shifts across the conditions. A condition that lost no
    posttest has a shift of exactly 0. When the test gives p \< .05 (the
    package's rule; no source fixes one), the conditions may have lost
    different kinds of participants. Neither center then gives both
    conditional pretest effects: in the decision record's case S3
    (losses by baseline in the control arms and at random in the treated
    arms, alike in both pretest conditions) the default misstated both,
    although not their average when the pretested groups kept equal
    numbers, and the observed center misstated one of them and their
    average. The adjusted Pretest x Treatment is then biased at every
    center (issue \#143; see the selection by arm below). The test does
    not depend on the units of the pretest. When every group loses by
    the same rule it rejects at about its nominal rate: in a check on
    issue \#135 (1,000 data sets for each setting; part 8 of
    `tools/pretest-center-check.R` in the package's source), in 5.7% of
    data sets with 200 participants per group and 4.4% with 50 when loss
    depended on baseline, and in 5.8% and 4.5% when it was completely at
    random.

    For each comparison of a treatment with the control, the **selection
    by arm**, the difference of the two arms' selection shifts, in
    pretest units and in units of the pooled SD of every observed
    pretest in the two arms; the **bias** it implies for the adjusted
    Pretest x Treatment of a linear model of `y_post`, I = -b (s_T -
    s_C), if both pretest conditions lost the same kinds of participants
    within each arm, in outcome units and in units of the pooled
    within-cell SD of the posttest, beside the 0.05 SD of attrition bias
    that the What Works Clearinghouse (2022, p. 40) counts as high; and
    the completers' pretest difference between the arms as Hedges' g
    (What Works Clearinghouse, 2022, Equations E.1–E.3, p. 162), with
    the bands of What Works Clearinghouse (2022, Table 10, p. 54), 0.05
    or less, above 0.05 to 0.25, and above 0.25, as descriptions: the
    second baseline table of Groenwold et al. (2014, p. 1157) for the
    pretested arms. They come from a fit on the identity link with the
    pretest and without `covariates`, under HC3, because this function
    takes no family and the bias is derived for a model without
    covariates. That fit has `missing_pretest = "drop"`, because the
    bias is derived for the participants with both scores; see "Pretest
    x Treatment when posttests are missing" in
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
    which has a table of what each test assumes. An estimate of I can
    reach 0.05 SD by chance: in the simulation study of issue \#143,
    when treatment did not change who dropped out, it did in 59% of data
    sets with 50 participants per group and in 30% with 200. The print
    gives I without an interval, because neither of the two studied
    covered it often enough in every scenario: the one that treats b as
    fixed covered I in as few as 79% of data sets, and the one that adds
    the variance of b in 93% to 98% with 50 per group and in 94% to 96%
    with 200. The result returns both. When no pretested participant
    without a posttest is in the data while posttests are missing in the
    unpretested groups, the dropouts' rows may have been removed: the
    selection by arm is then not estimable, and the print says so rather
    than give 0. So it is for a comparison with an arm in which every
    pretested participant without a posttest also lacks a pretest.

    Whenever a posttest is missing or a pretested participant with a
    posttest lacks a pretest, the **raw comparison** follows: the
    pretest effects of a fit without the pretest (the raw comparison of
    posttest means in each condition), and the raw Pretest x Treatment
    of each comparison beside the one adjusted for the pretest. Earlier
    versions gave the raw comparison only when the Wald test of equal
    shifts gave p \< .05; that test no longer decides what is shown.
    When pretested participants with a posttest lack a pretest,
    Treatment \| pretested is given in both forms too (issue \#142), and
    the adjusted rows come from the default fit, which keeps these
    participants as the raw rows do. With `missing_pretest = "drop"`
    they are left out, also of the unadjusted contrast that
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
    prints; the print says so.

4.  **The gap between the centers**: the pretest effects at the analyzed
    center minus those at the observed center, b m1 (completers' minus
    dropouts' mean pretest), with b the pretest slope and m1 the share
    of pretested participants with a pretest who are not analyzed, from
    a fit on the identity link with `covariates`. This is the adjustment
    of What Works Clearinghouse (2022, Equation H.2, p. 207). When
    pretested participants without a pretest are in the model, it is p b
    m1, with p the share of the pretested participants in the model who
    have a pretest, because only they move with the center (issue
    \#142). The pretest effects of that fit at the observed center are
    then off by the rest, (1 - p) b m1 times the same difference, even
    when pretests were missing completely at random, and the print gives
    that amount; see "The observed center" under "Pretested participants
    without a pretest" in
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

5.  **The unpretested groups**: for each, its share without a posttest,
    m0, and the offset the default assumes for its dropouts, the delta
    line of
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
    A group that lost no posttests is named: if the data hold everyone
    randomized to it, the default's pretest effect in that condition is
    right only if the pretested groups' losses, taken together, were
    unrelated to baseline, because the default's center pools the
    pretested groups.

6.  **Covariates recorded in all groups** (`covariates`): loss by
    covariate within each pretest condition, and the covariate's
    distribution among the participants with a posttest (Lee, 2005,
    Remark 4, p. 16; Groenwold et al., 2014). For a covariate with
    levels, loss by level is tested with Fisher's exact test when there
    are two levels, and with a p-value simulated from 10,000 tables with
    the same margins, under a fixed seed, when there are more, because
    the exact test of a larger table can exceed its workspace at
    ordinary sample sizes; that choice is the package's, and no source
    fixes one. The levels are taken in the C locale's order in every
    session, so the simulated p-value does not depend on the session's
    collation (see `covariates` under Value). Dukes et al.
    (1995, p. 413) compared the course grades of the students lost in
    this way. A covariate that predicts the posttest belongs in the
    model; that it weakens both centers' assumptions is the record's
    inference, not a checked result. The covariate's distribution among
    the participants with a posttest is also given in each treatment
    condition within each pretest condition, with Hedges' g of each
    treatment against the control for a covariate with more than two
    values (Groenwold et al., 2014, p. 1157; What Works Clearinghouse,
    2022, Table 10, p. 54). In the unpretested groups this is the only
    check on selection by arm.

7.  **Pretested participants without a pretest** (issue \#142), for each
    pretested condition:

    - 7a, the counts: the participants with both scores, a posttest
      only, a pretest only, and neither, the numbers analyzed that
      CONSORT asks for (Moher et al., 2010, item 16; Hopewell et al.,
      2025, item 26).
      [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
      keeps those with a posttest only under
      `missing_pretest = "indicator"`, the default of linear, logistic,
      and Poisson fits, and leaves them out under `"drop"`.

    - 7b, their posttests: the mean posttest of those without and with a
      pretest, the difference, its Welch standard error, and
      Welch's (1947) t test. The difference is what dropping them
      assumes to be 0 for the pretest effects (Carpenter & Smuk, 2021,
      secs. 3 and 3.2); otherwise the pretest effects of `"drop"` are
      off by about the share without a pretest times the difference
      (identity (ii) of the decision record posted on the issue). p \<
      .05 is the package's rule, and no source fixes a level.

    - 7c, the effect of dropping: the pretest effects with them kept by
      the missing-indicator method and dropped, and the difference, from
      fits on the identity link with `covariates`. When a fit gives no
      estimates, or when all of them also lack a covariate, so that
      neither fit uses them, the print says so.

    - 7d, the arm check, for each treatment against the control, among
      the pretested participants with a posttest: the mean observed
      pretest by condition, as Hedges' g (What Works Clearinghouse,
      2022, p. 162), with Welch's t test, the check that Kayembe et al.
      (2020, sec. 5) give for loss that depends on the condition and the
      pretest together, which would bias the kept analysis; and the
      share without a pretest by condition, with Fisher's exact test,
      which is the package's choice and a description only, because
      different rates alone do not bias it when the loss is not
      selective (Kayembe et al., 2020, sec. 3.3).

    - 7e, when Welch's test of 7d gives p \< .05 (the package's rule)
      for a comparison: the print says that Treatment \| pretested and
      Pretest x Treatment may be biased in the default fit (Zhao & Ding,
      2024, Prop. S3), that the fit with `missing_pretest = "drop"` is
      right for both if the loss depended only on the pretest and the
      condition (Carpenter & Smuk, 2021, Table 2), and that a fit
      without the pretest is right for every contrast (Zhao & Ding,
      2024, sec. 7.4). The raw rows are that fit, and they are given
      whether or not the test rejects.

    **How far the arm check can be trusted.** In the validation study of
    issue \#142 (5,000 data sets for each scenario; see the article
    "Missing Pretests: Validating the Default"), Welch's test rejected
    in 4.0% to 6.1% of the data sets when losing the pretest did not
    depend on the condition, also when one condition lost twice as many
    pretests at random as the other; Fisher's test then rejected in 20%
    to nearly 100%, with nothing biased. When the control condition lost
    a third of its pretests by the pretest itself, the lower scores more
    often, and the treated condition a third at random, Welch's test
    rejected in 32% to 34% of the data sets with 50 participants per
    group and in 87% to 88% with 200. The default's Treatment \|
    pretested was then off by 0.12 to 0.25 posttest standard deviations,
    `"drop"`'s by at most 0.05, and that of the fit without the pretest
    by less than 0.01. **So a nonsignificant check does not show that
    the default is right,** least of all in a small study. When the
    condition could have influenced who has a pretest, compare the
    default with the raw rows and with a fit with
    `missing_pretest = "drop"`, whatever the check says; see "Pretested
    participants without a pretest" in
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

    **Welch's test ignores clusters**, which this function does not
    take. In a design that assigned whole clusters to the conditions it
    rejects too often (What Works Clearinghouse, 2022, p. 172). With
    clusters of 20 and 30% of the pretests lost completely at random, it
    rejected in 12% to 31% of the data sets of a simulation at
    intracluster correlations of .05 to .20, so there p \< .05 is weak
    evidence that the conditions lost pretests differently; see "The arm
    check" in
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).

8.  **What cannot be checked**: the unpretested groups' losses cannot be
    checked against baseline (Campbell, 1957, p. 305), and neither can
    their selection by arm; only covariates recorded in all groups reach
    it (item 6). When only those groups lost posttests, the two centers
    coincide, but neither is protected; only the delta line reaches that
    case. If an unpretested group's dropouts would have scored Delta
    above its completers, the pretest effect in its condition is m0
    Delta lower, m0 being that group's share without a posttest (see
    "The pretest effect when posttests are missing" in
    [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)).

The checks on the pretest (items 2 to 5 and 7) need numeric pretest
scores and are left out otherwise.
[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
leaves out all of them. Items 4 and 5 come from a linear fit with the
default of `missing_pretest` in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
`"indicator"`, and item 3 from one with `"drop"`. When the covariates
have levels that only the pretested participants without a pretest have,
the default fit cannot be made; items 4 and 5 then come from one with
`"drop"`, and the print says so. For item 7c, which needs both, the
print then says why it was not computed.

## References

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

Dukes, R. L., Ullman, J. B., & Stein, J. A. (1995). An evaluation of
D.A.R.E. (Drug Abuse Resistance Education), using a Solomon four-group
design with latent variables. *Evaluation Review, 19*(4), 409–435.
https://doi.org/10.1177/0193841X9501900404

Graham, J. W., Taylor, B. J., Olchowski, A. E., & Cumsille, P. E.
(2006). Planned missing data designs in psychological research.
*Psychological Methods, 11*(4), 323–343.
https://doi.org/10.1037/1082-989X.11.4.323

Groenwold, R. H. H., Moons, K. G. M., & Vandenbroucke, J. P. (2014).
Randomized trials with missing outcome data: How to analyze and what to
report. *Canadian Medical Association Journal, 186*(15), 1153–1157.
https://doi.org/10.1503/cmaj.131353

Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in
clinical research: When and when not to use the missing-indicator method
for analysis. *Canadian Medical Association Journal, 184*(11),
1265–1269. https://doi.org/10.1503/cmaj.110977

Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S.
N., . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
Updated guideline for reporting randomised trials. *BMJ, 389*, Article
e081124. https://doi.org/10.1136/bmj-2024-081124

Kayembe, M. T., Jolani, S., Tan, F. E. S., & van Breukelen, G. J. P.
(2020). Imputation of missing covariate in randomized controlled trials
with a continuous outcome: Scoping review and new results.
*Pharmaceutical Statistics, 19*(6), 840–860.
https://doi.org/10.1002/pst.2041

Lee, D. S. (2005). *Training, wages, and sample selection: Estimating
sharp bounds on treatment effects* (NBER Working Paper No. 11721).
National Bureau of Economic Research. https://doi.org/10.3386/w11721

Little, R. J. A., & Rubin, D. B. (2019). *Statistical analysis with
missing data* (3rd ed.). Wiley. https://doi.org/10.1002/9781119482260

Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness
of transfer interventions using Solomon four-group designs. *Education
Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092

Moher, D., Hopewell, S., Schulz, K. F., Montori, V., Gøtzsche, P. C.,
Devereaux, P. J., Elbourne, D., Egger, M., & Altman, D. G. (2010).
CONSORT 2010 explanation and elaboration: Updated guidelines for
reporting parallel group randomised trials. *BMJ, 340*, Article c869.
https://doi.org/10.1136/bmj.c869

Rubin, D. B. (1976). Inference and missing data. *Biometrika, 63*(3),
581–592. https://doi.org/10.1093/biomet/63.3.581

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
https://doi.org/10.1037/h0062958

Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation.
*The American Statistician, 56*(1), 29–38.
https://doi.org/10.1198/000313002753631330

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
https://doi.org/10.18848/1833-1874/CGP/v03i01/37588

Welch, B. L. (1947). The generalization of "Student's" problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. https://doi.org/10.1093/biomet/34.1-2.28

What Works Clearinghouse. (2022). *What Works Clearinghouse procedures
and standards handbook, version 5.0* (WWC 2022008REV). U.S. Department
of Education, Institute of Education Sciences, National Center for
Education Evaluation and Regional Assistance.
https://ies.ed.gov/ncee/wwc/Handbooks

White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
baseline measurements in randomized trials. *Statistics in Medicine,
24*(7), 993–1007. https://doi.org/10.1002/sim.1981

## See also

[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)

## Examples

``` r
data(solomon_example)

# Structural absence only: pretests are absent by design in Groups 3 and 4.
with(solomon_example, check_solomon_missing(y_post, treat, pretested, y_pre))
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

# Mixed: add a lost pretest and a missing posttest.
d <- solomon_example
d$y_pre[which(d$pretested == 1)[1]] <- NA
d$y_post[which(d$pretested == 0)[1]] <- NA
with(d, check_solomon_missing(y_post, treat, pretested, y_pre))
#> Solomon missingness check
#> Pattern: structural pretest absence and incidental missingness
#> 
#>  Group                   Cell  n Post missing Pre absent (design) Pre missing
#>      1   Pretested, treatment 30            0                   0           1
#>      2     Pretested, control 30            0                   0           0
#>      3 Unpretested, treatment 30            1                  30           0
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
#> 
#> Incidental pretest missingness (n = 1)
#>   Participants assigned to be pretested have no pretest score. Determine
#>   whether the pretest was administered but the score was lost, or never
#>   administered, which is a departure from the assigned pretest condition.
#>   Response: fit_solomon_glm() handles those who have a posttest as
#>     `missing_pretest` says. "indicator", the default of linear, logistic, and
#>     Poisson fits, keeps them by the missing-indicator method: their pretest
#>     is set to the mean of the observed pretests (without using treatment or
#>     outcome), with an indicator that marks them. Because treatment is
#>     randomized, that does not bias the treatment effect, whatever drives the
#>     loss, provided losing the pretest did not depend on the treatment
#>     condition. "drop" leaves them out, which assumes for the pretest effects
#>     that, in each pretested group, those without a pretest would have had the
#>     same mean posttest as those with one; when their loss relates to
#>     baseline, the pretest effects are biased (issue #142). The other analyses
#>     use complete cases and warn. If the pretest was never administered,
#>     report the departure and analyze participants as assigned.
#>   Sources: White & Thompson (2005); Groenwold et al. (2012); Carpenter & Kenward (2007)
#> 
#> Incidental posttest missingness (n = 1)
#>   Posttest scores are missing, so these participants are excluded from
#>   complete-case analyses.
#>   Response: For the treatment contrasts, complete-case analysis is unbiased
#>     when missingness is unrelated to the outcome given the variables in the
#>     model. The pretest effects also depend on the mean pretest at which they
#>     are evaluated; see `pretest_center` in fit_solomon_glm() and the
#>     diagnostics below. Report missingness by cell, because attrition that
#>     differs across the four groups can undermine the randomized comparisons,
#>     and consider sensitivity analyses if missingness may depend on the
#>     unobserved outcome.
#>   Sources: Rubin (1976); Little & Rubin (2019)
#> 
#> Missing posttests and the pretest effects (see ?fit_solomon_glm)
#>   Posttests missing: 0.8% overall; pretested 0.0%, unpretested 1.7% (a
#>   difference of -1.7 points; Fisher's exact test, p = 1.000); by condition,
#>   control 0.0% and treatment 1.7% (the largest difference 1.7 points; Fisher's
#>   exact test of loss by condition, p = 1.000).
#>   Equal loss rates do not show that the same kinds of participants were lost.
#>   Selection by arm: no pretested participant without a posttest is in the data,
#>   while posttests are missing in the unpretested groups. The pretested
#>   dropouts' rows may have been removed, so the selection by arm cannot be
#>   estimated, and neither it nor the bias it implies is given. Keep a row for
#>   every randomized participant, with the posttest missing.
#>   Pretested participants without a pretest (see ?fit_solomon_glm)
#>     Pretested participants with both scores, a posttest only, a pretest only,
#>     and neither: control 30, 0, 0, and 0; treatment 29, 1, 0, and 0.
#>     fit_solomon_glm() keeps those with a posttest only under missing_pretest =
#>     "indicator", the default of linear, logistic, and Poisson fits, and leaves
#>     them out under "drop".
#>     Mean posttest without and with a pretest: treatment 60.00 (1) and 56.10
#>     (29); difference 3.90. Dropping them assumes that these means are equal in
#>     each pretested condition; otherwise the pretest effects of "drop" are off
#>     by about the share without a pretest times the difference (p < .05 is the
#>     package's rule, and no source fixes a level).
#>     Pretest effects with them kept (missing-indicator method; Groenwold et al.,
#>     2012; identity link) and dropped:
#>                                   kept   dropped   difference
#>       Pretest effect | control   3.430     3.365        0.064
#>       Pretest effect | treated   0.962     0.898        0.064
#>       Pretest main effect        2.196     2.132        0.064
#>     Arm check: treatment against control, pretests missing 3.3% and 0.0%
#>     (Fisher's exact test, p = 1.000); mean observed pretest 49.45 and 49.57
#>     (Hedges' g = -0.01; Welch t(55.1) = -0.04, p = .967). Keeping them assumes
#>     that losing the pretest did not depend on the treatment condition. A
#>     difference between the conditions' observed pretests is what would bias the
#>     kept analysis (Kayembe et al., 2020, sec. 5); a difference in the rates
#>     alone does not when the loss is not selective.
#>     The observed pretests do not differ by this test (p < .05 is the package's
#>     rule). That does not show that the loss did not depend on the condition;
#>     see ?check_solomon_missing.
#>   Raw comparison (HC3; 95% CI): the raw rows from a fit without the pretest, on
#>   every participant with a posttest; the rows adjusted for the pretest from a
#>   fit with it:
#>     Pretest effect | control                          3.40  [-1.36,  8.16]
#>     Pretest effect | treated                          0.99  [-4.19,  6.17]
#>     Pretest main effect                               2.20  [-1.32,  5.71]
#>     Treatment | pretested, adjusted for the pretest   1.67  [-2.87,  6.22]
#>     Treatment | pretested, raw                        1.73  [-3.79,  7.26]
#>     Pretest x Treatment, adjusted for the pretest    -2.47  [-8.76,  3.83]
#>     Pretest x Treatment, raw                         -2.41  [-9.44,  4.62]
#>     The fit with the pretest is the default one, which keeps the 1 pretested
#>     participant with a posttest but no pretest, as the raw rows do. With
#>     missing_pretest = "drop" they are left out, also of the unadjusted contrast
#>     that fit_solomon_glm() prints, which can then differ from the raw row here.
#>   The unpretested groups' losses cannot be checked against baseline (Campbell,
#>   1957, p. 305), and neither can their selection by arm, which only covariates
#>   recorded in all groups reach; with only those groups losing posttests, the
#>   two centers coincide, but neither is protected. Only the delta line reaches
#>   that case: if an unpretested group's dropouts would have scored Delta above
#>   its completers, the pretest effect in its condition is m0 x Delta lower, m0
#>   being that group's share without a posttest (see ?fit_solomon_glm).

# A six-group design: two treatments and a control (Mai et al., 2020),
# with loss by gender in each pretest condition.
check_solomon_missing(post_behavior, condition, pretested, pre_behavior,
                      control = "Control", data = mai2020, covariates = "gender")
#> Solomon missingness check
#> Solomon N-group design: two treatments (RP, GS) and a control (Control), six groups
#> Pattern: structural pretest absence and incidental missingness
#> 
#>  Group                 Cell  n Post missing Pre absent (design) Pre missing
#>      1        Pretested, RP 35           11                   0           0
#>      2        Pretested, GS 33           10                   0           0
#>      3   Pretested, Control 50           23                   0           0
#>      4      Unpretested, RP 31            9                  31           0
#>      5      Unpretested, GS 27           12                  27           0
#>      6 Unpretested, Control 35           13                  35           0
#>  Pre unexpected
#>               0
#>               0
#>               0
#>               0
#>               0
#>               0
#> 
#> Structural pretest absence (n = 93)
#>   Participants assigned to the unpretested groups were never pretested; the
#>   absence of a pretest is the experimental manipulation.
#>   Response: Do not impute. Use analyses that respect the design, such as
#>     fit_solomon_glm(), fit_solomon_ml(), fit_solomon_classic(), or SEM.
#>     Unlike planned missing-data designs, where unmeasured values exist and
#>     can be imputed, an imputed pretest here would describe a measurement that
#>     never occurred.
#>   Sources: Solomon (1949); Graham et al. (2006)
#> 
#> Incidental posttest missingness (n = 78)
#>   Posttest scores are missing, so these participants are excluded from
#>   complete-case analyses.
#>   Response: For the treatment contrasts, complete-case analysis is unbiased
#>     when missingness is unrelated to the outcome given the variables in the
#>     model. The pretest effects also depend on the mean pretest at which they
#>     are evaluated; see `pretest_center` in fit_solomon_glm() and the
#>     diagnostics below. Report missingness by cell, because attrition that
#>     differs across the six groups can undermine the randomized comparisons,
#>     and consider sensitivity analyses if missingness may depend on the
#>     unobserved outcome.
#>   Sources: Rubin (1976); Little & Rubin (2019)
#> 
#> Missing posttests and the pretest effects (see ?fit_solomon_glm)
#>   Posttests missing: 37.0% overall; pretested 37.3%, unpretested 36.6% (a
#>   difference of 0.7 points; Fisher's exact test, p = 1.000); by condition,
#>   Control 42.4%, RP 30.3%, and GS 36.7% (the largest difference 12.0 points;
#>   Fisher's test of loss by condition, p-value simulated from 10,000 tables, p =
#>   .317).
#>   Equal loss rates do not show that the same kinds of participants were lost.
#>   Mean pretest of the pretested participants without and with a posttest:
#>   Control 3.13 (23) and 3.12 (27); RP 3.22 (11) and 3.11 (24); GS 3.39 (10) and
#>   3.15 (23).
#>   Selection shift in each pretested condition, the mean pretest with a posttest
#>   minus every pretest's: Control -0.01 (SE 0.05), RP -0.03 (SE 0.04), and GS
#>   -0.07 (SE 0.04); Wald test of equal shifts, chi-square(2) = 1.10, p = .577.
#>   Selection by arm, the difference of the selection shifts, and the bias it
#>   implies for the adjusted Pretest x Treatment of a linear model of y_post if
#>   both pretest conditions lost alike within each arm (see ?fit_solomon_glm): RP
#>   vs Control, selection -0.03 in pretest units (-0.08 pooled pretest SD);
#>   adjusted test off by 0.01, 0.03 outcome SD; completers' pretest g = -0.02,
#>   |g| 0.05 or less; GS vs Control, selection -0.07 in pretest units (-0.19
#>   pooled pretest SD); adjusted test off by 0.03, 0.08 outcome SD; completers'
#>   pretest g = 0.09, |g| above 0.05 to 0.25. The What Works Clearinghouse (2022,
#>   p. 40) counts 0.05 SD of attrition bias as high, and grades baseline
#>   differences by |g| (2022, Table 10, p. 54): 0.05 or less, above 0.05 to 0.25,
#>   and above 0.25. These are descriptions: no test decides what is shown.
#>   Gap between the centers: b m1 (completers - dropouts) = 0.45 x 0.37 x (3.13 -
#>   3.21) = -0.014, the pretest effects at the analyzed center minus those at the
#>   observed center (identity link, with the covariates).
#>   Unpretested groups, the share without a posttest and the offset the default
#>   assumes for their dropouts: Control 37.1% and 0.04; RP 29.0% and 0.05; GS
#>   44.4% and 0.03; the pretested dropouts' pretests predict 0.04 for them.
#>   Recorded in all groups, gender: posttests missing by level, pretested 33%
#>   Female and 57% Male (Fisher's exact test, p = .048); unpretested 32% Female
#>   and 64% Male (Fisher's exact test, p = .033). Among those with a posttest:
#>   pretested 88% Female and 12% Male; unpretested 92% Female and 8% Male.
#>   Among those with a posttest, by condition: pretested: Control 89% Female and
#>   11% Male, RP 92% Female and 8% Male, GS 83% Female and 17% Male; unpretested:
#>   Control 86% Female and 14% Male, RP 91% Female and 9% Male, GS 100% Female
#>   and 0% Male.
#>   Raw comparison (HC3; 95% CI): the raw rows from a fit without the pretest, on
#>   every participant with a posttest; the rows adjusted for the pretest from a
#>   fit with it:
#>     Pretest effect | Control                                       0.09  [-0.11,  0.30]
#>     Pretest effect | RP                                           -0.20  [-0.44,  0.04]
#>     Pretest effect | GS                                            0.02  [-0.24,  0.27]
#>     Pretest main effect                                           -0.03  [-0.17,  0.11]
#>     Pretest x Treatment, RP vs Control, adjusted for the pretest  -0.29  [-0.60,  0.02]
#>     Pretest x Treatment, GS vs Control, adjusted for the pretest  -0.09  [-0.41,  0.23]
#>     Pretest x Treatment, RP vs Control, raw                       -0.29  [-0.61,  0.03]
#>     Pretest x Treatment, GS vs Control, raw                       -0.08  [-0.40,  0.25]
#>   The unpretested groups' losses cannot be checked against baseline (Campbell,
#>   1957, p. 305), and neither can their selection by arm, which only covariates
#>   recorded in all groups reach (the covariates above).
```
