# Solomon cell definitions, in the conventional group order.
#
# With `conditions` (the control first, then the treatments), the cells of
# an N-group design: the pretested groups, treatments before the control,
# then the unpretested groups in the same order. `treat` then holds the
# condition.
.solomon_cells <- function(conditions = NULL) {
  if (!is.null(conditions)) {
    order <- c(conditions[-1], conditions[1])
    return(data.frame(
      group = seq_len(2L * length(order)),
      cell = c(paste0("Pretested, ", order), paste0("Unpretested, ", order)),
      pretested = rep(c(1L, 0L), each = length(order)),
      treat = rep(order, 2L),
      stringsAsFactors = FALSE
    ))
  }
  data.frame(
    group = 1:4,
    cell = c(
      "Pretested, treatment",
      "Pretested, control",
      "Unpretested, treatment",
      "Unpretested, control"
    ),
    pretested = c(1L, 1L, 0L, 0L),
    treat = c(1L, 0L, 1L, 0L),
    stringsAsFactors = FALSE
  )
}


# A count in words below ten and in numerals from ten (APA style).
.count_word <- function(n) {
  words <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine")
  if (n >= 1 && n < 10) words[n] else format(n)
}


# The conditions of an N-group design as returned with a result: the
# control first, then the treatments. `cond` comes from
# .solomon_conditions().
.conditions_table <- function(cond) {
  data.frame(
    condition = c(cond$control, cond$treatments),
    role = c("control", rep("treatment", cond$k)),
    stringsAsFactors = FALSE
  )
}


# One line naming an N-group design, for printing.
.ngroup_design_line <- function(conditions) {
  treatments <- conditions$condition[conditions$role == "treatment"]
  control <- conditions$condition[conditions$role == "control"]
  k <- length(treatments)
  sprintf(
    "Solomon N-group design: %s treatments (%s) and a control (%s), %s groups",
    .count_word(k), paste(treatments, collapse = ", "), control,
    .count_word(2L * (k + 1L))
  )
}


# Cluster structure of a Solomon design: clusters and cluster sizes in each
# cell, the cells that contain a single cluster, and whether treatment and
# pretesting vary within clusters. Rows with missing assignment or cluster
# (.missing_cluster_ids()) are ignored.
.cluster_structure <- function(treat, pretested, cluster, cells = .solomon_cells()) {
  keep <- !is.na(treat) & !is.na(pretested) & !.missing_cluster_ids(cluster)
  treat <- treat[keep]
  pretested <- pretested[keep]
  cluster <- as.character(cluster[keep])

  per_cell <- t(vapply(seq_len(nrow(cells)), function(i) {
    ids <- cluster[treat == cells$treat[i] & pretested == cells$pretested[i]]
    sizes <- table(ids)
    c(
      clusters = length(sizes),
      cluster_size_min = if (length(sizes)) min(sizes) else NA_real_,
      cluster_size_max = if (length(sizes)) max(sizes) else NA_real_
    )
  }, numeric(3)))
  by_cell <- cbind(cells, as.data.frame(per_cell))

  varies_within <- function(x) {
    sum(tapply(x, cluster, function(v) length(unique(v)) > 1L))
  }

  list(
    by_cell = by_cell,
    single_cluster = by_cell$cell[by_cell$clusters == 1],
    treat_varies = varies_within(treat),
    pretest_varies = varies_within(pretested),
    n_clusters = length(unique(cluster))
  )
}

# Which of the Satterthwaite degrees of freedom `df` are below 4. When the
# clusters have one size, df are often whole numbers, which are computed with
# rounding error, so that some contrasts with exactly 4 came out as below it
# and others did not. They are rounded first, as .df_by_row() rounds them.
.below_4_df <- function(df) is.finite(df) & round(df, 6) < 4

# Classed warning for CR2 contrasts with Satterthwaite degrees of freedom
# below 4, where Tipton (2015, p. 389) advises that p-values not be trusted.
# .below_4_df() says which contrasts those are.
.warn_cr2_small_df <- function(contrasts, df) {
  warning(structure(
    class = c("solomonR_small_df_warning", "warning", "condition"),
    list(
      message = paste0(
        "Satterthwaite degrees of freedom are below 4 for: ",
        paste(sprintf("%s (df = %.1f)", contrasts, df), collapse = "; "),
        ". Tipton (2015) found that cluster-robust tests with so few degrees ",
        "of freedom can reject far more often than their nominal level, and ",
        "advised that their p-values not be trusted. More clusters, or clusters ",
        "of more equal size, are needed; see validate_solomon()."
      ),
      call = NULL
    )
  ))
}

# Classed warning for the small-sample (AHT) omnibus tests of a design with
# several treatments (issue #45, amendment 2), of the class that the CR2
# contrasts use. The approximation that gives an AHT test its F
# distribution needs more than 4 denominator degrees of freedom, so that
# the first two moments of that distribution exist. For tests of group
# means, that holds for any variances of the groups when every group
# compared has more than 3 + 4 / (k + 1) participants, with k + 1 the
# number of groups (Zhang, 2013, Remarks 2.3, 2.16, and 2.17): at least 5
# with two or three treatments, and at least 4 with more. With covariates,
# `df2` can be 4 or less with groups of that size. `tests` and `df2`
# name the tests with 4 or fewer denominator degrees of freedom. For the
# AHT tests on HC2, `groups` and `sizes` name the groups with fewer than
# `need` analyzable participants, and `compared` the tests that compare
# them. `uncounted` is TRUE when a group named has participants that
# missing_pretest = "indicator" keeps without a pretest, which its size
# leaves out (issue #142); `unadjusted` that Pretest x Condition comes from
# the model without the pretest, which uses them (issue #143). `clustered`
# is TRUE for a CR2 fit, whose remedy is more clusters. The warning for CR2
# contrasts keeps its own threshold, below 4, and its own source
# (.warn_cr2_small_df()).
.warn_aht_small_df <- function(tests = character(), df2 = numeric(), groups = character(),
                               sizes = integer(), need = NA_integer_,
                               compared = character(), uncounted = FALSE,
                               clustered = FALSE, unadjusted = FALSE) {
  few_df <- if (length(tests)) {
    paste0(
      "Tests with 4 or fewer denominator degrees of freedom: ",
      paste(sprintf("%s (df2 = %.1f)", tests, df2), collapse = "; "), ". "
    )
  }
  small <- if (length(groups)) {
    paste0(
      "Groups with fewer than ", need, " analyzable participants: ",
      paste(sprintf("%s (%d)", groups, as.integer(sizes)), collapse = "; "),
      ". The tests that compare them: ", paste(compared, collapse = "; "), ". ",
      if (uncounted) {
        paste0("In a pretested group, the participants kept without a pretest ",
               "(missing_pretest = \"indicator\") are not counted",
               if (unadjusted) {
                 " (except for Pretest x Condition, whose model has no pretest and uses them)"
               }, ". ")
      }
    )
  }
  warning(structure(
    class = c("solomonR_small_df_warning", "warning", "condition"),
    list(
      message = paste0(
        "The p-values of the small-sample omnibus tests (Pustejovsky & Tipton, 2018) ",
        "may not be accurate here. ", few_df, small,
        "The F distribution of these tests is an approximation that needs more than 4 ",
        "denominator degrees of freedom",
        if (length(groups)) {
          paste0(". For tests of group means, without pretest scores or covariates, that ",
                 "holds whatever the variances of the groups when every group that a test ",
                 "compares has at least ", need, " participants (Zhang, 2013). With ",
                 "covariates, df2 can be 4 or less even then. ")
        } else {
          " (Zhang, 2013). "
        },
        if (clustered) {
          "More clusters, or clusters of more equal size, are needed; see validate_solomon()."
        } else {
          "See ?fit_solomon_glm."
        }
      ),
      call = NULL
    )
  ))
}

# Classed warning for the AHT omnibus tests on HC2 `tests` that have no
# statistic because the HC2 covariance matrix of their contrasts is
# singular to working precision (.aht_singular()): the residuals of the
# groups that a test compares do not span its constraints, as when the
# outcome does not vary within enough of those groups. Their statistics
# and p-values are NA, and their `df2`, which depends on the design alone,
# is kept.
.warn_aht_singular <- function(tests) {
  one <- length(tests) == 1L
  warning(structure(
    class = c("solomonR_singular_test_warning", "warning", "condition"),
    list(
      message = paste0(
        "The small-sample omnibus test", if (one) " of " else "s of ",
        paste(tests, collapse = "; "), if (one) " has" else " have",
        " no statistic and no p-value: the HC2 covariance matrix of the contrasts ",
        if (one) "it tests" else "they test", " is singular to working precision, as when ",
        "the outcome does not vary within enough of the groups that a test compares. The ",
        "denominator degrees of freedom, which depend on the design alone, are given. See ",
        "\"Designs with several treatments\" in ?fit_solomon_glm."
      ),
      call = NULL
    )
  ))
}

# Classed error for cluster-robust inference in a design whose cells contain
# a single cluster.
.stop_confounded_clusters <- function(cells) {
  stop(structure(
    class = c("solomonR_confounded_clusters", "error", "condition"),
    list(
      message = paste0(
        "These Solomon cells each contain a single cluster: ",
        paste(cells, collapse = "; "), ". Cluster and condition are then ",
        "completely confounded: a difference between clusters cannot be ",
        "separated from the treatment, pretest, or sensitization effect, and ",
        "cluster-robust standard errors are not available. Assign more than one ",
        "cluster to every cell; see validate_solomon()."
      ),
      call = NULL
    )
  ))
}

# Which cluster IDs are empty: "" or only white space, taken as the
# characters that trimws() removes by default (space, tab, carriage return,
# and line feed), so that trimws(id) == "" (issue #183). They are matched
# by their bytes, which are the same in every encoding R marks, so text of
# any encoding, or not valid in any, is read without a warning and gives
# the same answer in every session. A factor is taken by its labels, so
# only the levels its values have count. NA is not empty.
.empty_cluster_ids <- function(cluster) {
  !is.na(cluster) & grepl("^[ \t\r\n]*$", as.character(cluster), useBytes = TRUE)
}

# Which cluster IDs are missing (NA). A factor is taken by its labels here
# too, so a level NA, which addNA() or factor(x, exclude = NULL) makes, is
# missing, although is.na() is FALSE for it. A numeric NaN is missing,
# although as.character() turns it into "NaN".
.missing_cluster_ids <- function(cluster) {
  is.na(cluster) | is.na(as.character(cluster))
}

# Stop with an error of class `solomonR_cluster_error` when a cluster ID of
# a participant included in the model is missing (NA) or empty
# (.empty_cluster_ids()). `cluster` holds the clusters of those
# participants. An empty ID is almost always a gap in data entry, as NA
# is. Before issue #183 it was taken as a label: fit_solomon_glm() fitted,
# and perm_solomon(), which looks clusters up by name, stopped with an
# internal error, as no name matches "". The message for NA is the one it
# had before; the class is new with #183. The CR2 fits of
# fit_solomon_glm() call this, with four groups and with several
# treatments, and so do perm_solomon() and marginal_solomon(method =
# "cluster_summary"), for fits made by earlier versions, which could hold
# an empty ID, and, in perm_solomon(), for fits that have a cluster without
# CR2. All of them pass the IDs as they are, and the IDs are taken by their
# labels here, as in .missing_cluster_ids(), so the places agree: a factor
# level NA is missing on every path, where it once reached clubSandwich in
# the fits and stopped with an internal error, and a numeric NaN is
# missing in perm_solomon() too, which once took it as the label "NaN".
.check_cluster_ids <- function(cluster) {
  ids <- as.character(cluster)
  message <- if (anyNA(ids) || anyNA(cluster)) {
    "`cluster` is missing for participants included in the model."
  } else if (any(.empty_cluster_ids(ids))) {
    paste0("`cluster` is empty (\"\") or only white space for participants included ",
           "in the model. Give every cluster a label.")
  }
  if (!is.null(message)) {
    stop(structure(class = c("solomonR_cluster_error", "error", "condition"),
                   list(message = message, call = NULL)))
  }
  invisible(NULL)
}


#' Distinguish structural and incidental missingness in a Solomon design
#'
#' `r lifecycle::badge("stable")`
#' Classifies missing values in Solomon design data and explains the
#' supported response to each kind. Pretest scores are *structurally absent*
#' for participants assigned to the unpretested groups: withholding the
#' pretest is the experimental manipulation (Solomon, 1949), so those values
#' must never be imputed. Other missing values are *incidental* and are handled
#' according to the missing-data literature (Rubin, 1976; Little & Rubin,
#' 2019).
#'
#' @details
#' Categories:
#' - **Structural pretest absence**: unpretested participants have no pretest.
#'   Unlike planned missing-data designs, in which unmeasured values exist and
#'   can be imputed (Graham et al., 2006), an imputed pretest here would
#'   describe a measurement that never occurred.
#' - **Incidental pretest missingness**: pretested participants without a
#'   pretest score. [fit_solomon_glm()] handles those who have a posttest
#'   as its argument `missing_pretest` says. `"indicator"`, the default of
#'   linear, logistic, and Poisson fits, keeps them by the
#'   missing-indicator method (Groenwold et al., 2012, pp. 1266, 1269;
#'   Carpenter & Kenward, 2007, pp. 36--38): their pretest is set to the
#'   mean of the observed pretests, without using treatment or outcome, and
#'   an indicator marks them. Because treatment is randomized, that does not
#'   bias the treatment effect (White & Thompson, 2005), whatever drives the
#'   loss, provided losing the pretest did not depend on the treatment
#'   condition; when it did, the bias can be large (item 7d below).
#'   `"drop"` leaves them out, which assumes for the pretest effects that,
#'   in each pretested group, those without a pretest would have had the
#'   same mean posttest as those with one; when their loss relates to
#'   baseline, the pretest effects are biased (issue #142). The other
#'   analyses use complete cases and warn. If the pretest was never
#'   administered, report the departure and analyze participants as
#'   assigned.
#' - **Incidental posttest missingness**: missing outcomes. For the treatment
#'   contrasts, complete-case analysis is unbiased when missingness is
#'   unrelated to the outcome given the variables in the model (Little &
#'   Rubin, 2019); attrition that differs across the groups should be
#'   reported. The pretest effects also depend on the mean pretest at which
#'   the pretested groups are compared; see "Missing posttests and the
#'   pretest effects" below.
#' - **Unexpected pretest scores**: pretest values recorded for unpretested
#'   participants, which usually indicate a coding or assignment error. They
#'   are ignored by solomonR analyses.
#' - **Unassigned participants**: missing treatment or pretest assignment.
#'
#' Pretest categories are `NA` when `y_pre` is not supplied.
#'
#' Designs with several treatments: give `treat` as a factor or character
#' vector of conditions and name the control with `control`. The counts are
#' then given for each of the 2(k + 1) groups of a design with k treatments
#' (Steyn, 2009): each treatment and the control, with and without a
#' pretest.
#'
#' Not supported: this function does not test the missingness mechanism,
#' perform imputation, or provide sensitivity analyses for outcome
#' missingness that depends on unobserved values.
#'
#' @section Missing posttests and the pretest effects:
#' With a pretest covariate, the pretest effects compare the pretested groups,
#' at a mean pretest, with the unpretested groups, and when posttests are
#' missing that mean can be taken over the pretested participants analyzed
#' (the default of [fit_solomon_glm()]) or over every observed pretest
#' (`pretest_center = "observed"`); see "The pretest effect when posttests
#' are missing" in [fit_solomon_glm()]. The data cannot tell which is right.
#' The result gives the checks of the decision record on issue #135
#' (section 5), with the additions of the decision record on issue #143
#' (section 5), and the print method summarizes them. No test decides what
#' is shown: the tests below are descriptions.
#' 1. **Posttests missing by group**: the overall rate, and the differential
#'    attrition between the pretest conditions and between the conditions
#'    (What Works Clearinghouse, 2022, p. 40). Equal rates do not show that
#'    the same kinds of participants were lost (Campbell & Stanley,
#'    1963/1966, pp. 15--16). When Fisher's exact test of loss by pretest
#'    condition gives p < .05, the print says that the loss rates differ,
#'    which suggests that taking the pretest changed attrition, so that
#'    neither center is assured. That rule is the package's: no source fixes
#'    one for the pretest conditions. Fisher's test of loss by treatment
#'    condition, pooled over the pretest conditions, is given as a
#'    description, as Steyn (2009, step 7) tests the rates by treatment: an
#'    exact test with two conditions, and with more a p-value simulated
#'    from 10,000 tables, as for the covariates (item 6). The low and high
#'    attrition classes of the What Works Clearinghouse are not given: they
#'    rest on rates, and equal rates can hide different selection.
#' 2. **Pretest scores of those lost**: for each pretested group, the mean
#'    pretest of the participants with and without a posttest (Campbell,
#'    1957, pp. 301--302; Campbell & Stanley, 1963/1966, pp. 15--16).
#' 3. **Selection by condition**: each pretested condition's selection
#'    shift, the mean pretest of those with a posttest minus that of every
#'    participant with a pretest, with its standard error from the shift's
#'    influence function (Stefanski & Boos, 2002), and a Wald chi-square
#'    test of equal shifts across the conditions. A condition that lost no
#'    posttest has a shift of exactly 0. When the test gives p < .05 (the
#'    package's rule; no source fixes one), the conditions may have lost
#'    different kinds of participants. Neither center then gives both
#'    conditional pretest effects: in the decision record's case S3 (losses
#'    by baseline in the control arms and at random in the treated arms,
#'    alike in both pretest conditions) the default misstated both,
#'    although not their average when the pretested
#'    groups kept equal numbers, and the observed center misstated one of
#'    them and their average. The adjusted Pretest x Treatment is then
#'    biased at every center (issue #143; see the selection by arm below).
#'    The test does not depend on the units of the pretest. When every group
#'    loses by the same rule it rejects at about its nominal rate: in a
#'    check on issue #135 (1,000 data sets for each setting; part 8 of
#'    `tools/pretest-center-check.R` in the package's source), in 5.7% of
#'    data sets with 200 participants per group and 4.4% with 50 when loss
#'    depended on baseline, and in 5.8% and 4.5% when it was completely at
#'    random.
#'
#'    For each comparison of a treatment with the control, the **selection
#'    by arm**, the difference of the two arms' selection shifts, in
#'    pretest units and in units of the pooled SD of every observed pretest
#'    in the two arms; the **bias** it implies for the adjusted Pretest x
#'    Treatment of a linear model of `y_post`, I = -b (s_T - s_C), if both
#'    pretest conditions lost the same kinds of participants within each
#'    arm, in outcome units and in units of the pooled within-cell SD of
#'    the posttest, beside the 0.05 SD of attrition
#'    bias that the What Works Clearinghouse (2022, p. 40) counts as high;
#'    and the completers' pretest difference between the arms as Hedges' g
#'    (What Works Clearinghouse, 2022, Equations E.1--E.3, p. 162), with the
#'    bands of What Works Clearinghouse (2022, Table 10, p. 54), 0.05 or
#'    less, above 0.05 to 0.25, and above 0.25, as descriptions: the
#'    second baseline table of Groenwold et al. (2014, p. 1157) for the
#'    pretested arms. They come from a fit on the identity link with the
#'    pretest and without `covariates`, under HC3, because this function
#'    takes no family and the bias is derived for a model without
#'    covariates. That fit has `missing_pretest = "drop"`, because the bias
#'    is derived for the participants with both scores; see "Pretest x
#'    Treatment when posttests are missing" in
#'    [fit_solomon_glm()], which has a table of what each test assumes. An
#'    estimate of I can reach 0.05 SD by chance: in the simulation study of
#'    issue #143, when treatment did not change who dropped out, it did in
#'    59% of data sets with 50 participants per group and in 30% with 200.
#'    The print gives I without an interval, because neither of the two
#'    studied covered it often enough in every scenario: the one that treats
#'    b as fixed covered I in as few as 79% of data sets, and the one that
#'    adds the variance of b in 93% to 98% with 50 per group and in 94% to
#'    96% with 200. The result returns both. When no pretested participant without a
#'    posttest is in the data while posttests are missing in the
#'    unpretested groups, the dropouts' rows may have been removed: the
#'    selection by arm is then not estimable, and the print says so rather
#'    than give 0. So it is for a comparison with an arm in which every
#'    pretested participant without a posttest also lacks a pretest.
#'
#'    Whenever a posttest is missing or a pretested participant with a
#'    posttest lacks a pretest, the **raw comparison** follows: the
#'    pretest effects of a fit without the pretest (the raw comparison of
#'    posttest means in each condition), and the raw Pretest x Treatment of
#'    each comparison beside the one adjusted for the pretest. Earlier
#'    versions gave the raw comparison only when the Wald test of equal
#'    shifts gave p < .05; that test no longer decides what is shown. When
#'    pretested participants with a posttest lack a pretest, Treatment |
#'    pretested is given in both forms too (issue #142), and the adjusted
#'    rows come from the default fit, which keeps these participants as the
#'    raw rows do. With `missing_pretest = "drop"` they are left out, also
#'    of the unadjusted contrast that [fit_solomon_glm()] prints; the print
#'    says so.
#' 4. **The gap between the centers**: the pretest effects at the analyzed
#'    center minus those at the observed center, b m1 (completers' minus
#'    dropouts' mean pretest), with b the pretest slope and m1 the share of
#'    pretested participants with a pretest who are not analyzed, from a fit
#'    on the identity link with `covariates`. This is the adjustment of What
#'    Works Clearinghouse (2022, Equation H.2, p. 207). When pretested
#'    participants without a pretest are in the model, it is p b m1, with p
#'    the share of the pretested participants in the model who have a
#'    pretest, because only they move with the center (issue #142). The
#'    pretest effects of that fit at the observed center are then off by the
#'    rest, (1 - p) b m1 times the same difference, even when pretests were
#'    missing completely at random, and the print gives that amount; see "The
#'    observed center" under "Pretested participants without a pretest" in
#'    [fit_solomon_glm()].
#' 5. **The unpretested groups**: for each, its share without a posttest,
#'    m0, and the offset the default assumes for its dropouts, the delta
#'    line of [fit_solomon_glm()]. A group that lost no posttests is named:
#'    if the data hold everyone randomized to it, the default's pretest
#'    effect in that condition is right only if the pretested groups'
#'    losses, taken together, were unrelated to baseline, because the
#'    default's center pools the pretested groups.
#' 6. **Covariates recorded in all groups** (`covariates`): loss by covariate
#'    within each pretest condition, and the covariate's distribution among
#'    the participants with a posttest (Lee, 2005, Remark 4, p. 16;
#'    Groenwold et al., 2014). For a covariate with levels, loss by level is
#'    tested with Fisher's exact test when there are two levels, and with a
#'    p-value simulated from 10,000 tables with the same margins, under a
#'    fixed seed, when there are more, because the exact test of a larger
#'    table can exceed its workspace at ordinary sample sizes; that choice
#'    is the package's, and no source fixes one. The levels are taken in
#'    the C locale's order in every session, so the simulated p-value does
#'    not depend on the session's collation (see `covariates` under Value).
#'    Dukes et al. (1995, p. 413)
#'    compared the course grades of the students lost in this way. A
#'    covariate that predicts the posttest belongs in the model; that it
#'    weakens both centers' assumptions is the record's inference, not a
#'    checked result. The covariate's distribution among the participants
#'    with a posttest is also given in each treatment condition within each
#'    pretest condition, with Hedges' g of each treatment against the
#'    control for a covariate with more than two values (Groenwold et al.,
#'    2014, p. 1157; What Works Clearinghouse, 2022, Table 10, p. 54). In
#'    the unpretested groups this is the only check on selection by arm.
#' 7. **Pretested participants without a pretest** (issue #142), for each
#'    pretested condition:
#'    - 7a, the counts: the participants with both scores, a posttest
#'      only, a pretest only, and neither, the numbers analyzed that CONSORT
#'      asks for (Moher et al., 2010, item 16; Hopewell et al., 2025, item
#'      26). [fit_solomon_glm()] keeps those with a posttest only under
#'      `missing_pretest = "indicator"`, the default of linear, logistic,
#'      and Poisson fits, and leaves them out under `"drop"`.
#'    - 7b, their posttests: the mean posttest of those without and with a
#'      pretest, the difference, its Welch standard error, and Welch's
#'      (1947) t test. The difference is what dropping them assumes to be 0
#'      for the pretest effects (Carpenter & Smuk, 2021, secs. 3 and 3.2);
#'      otherwise the pretest effects of `"drop"` are off by about the share
#'      without a pretest times the difference (identity (ii) of the
#'      decision record posted on the issue). p < .05 is the package's rule,
#'      and no source fixes a level.
#'    - 7c, the effect of dropping: the pretest effects with them kept by
#'      the missing-indicator method and dropped, and the difference, from
#'      fits on the identity link with `covariates`. When a fit gives no
#'      estimates, or when all of them also lack a covariate, so that
#'      neither fit uses them, the print says so.
#'    - 7d, the arm check, for each treatment against the control, among
#'      the pretested participants with a posttest: the mean observed
#'      pretest by condition, as Hedges' g (What Works Clearinghouse, 2022,
#'      p. 162), with Welch's t test, the check that Kayembe et al. (2020,
#'      sec. 5) give for loss that depends on the condition and the pretest
#'      together, which would bias the kept analysis; and the share without a
#'      pretest by condition, with Fisher's exact test, which is the
#'      package's choice and a description only, because different rates
#'      alone do not bias it when the loss is not selective (Kayembe et
#'      al., 2020, sec. 3.3).
#'    - 7e, when Welch's test of 7d gives p < .05 (the package's rule) for a
#'      comparison: the print says that Treatment | pretested and Pretest x
#'      Treatment may be biased in the default fit (Zhao & Ding, 2024, Prop.
#'      S3), that the fit with `missing_pretest = "drop"` is right for both
#'      if the loss depended only on the pretest and the condition
#'      (Carpenter & Smuk, 2021, Table 2), and that a fit without the pretest
#'      is right for every contrast (Zhao & Ding, 2024, sec. 7.4). The raw
#'      rows are that fit, and they are given whether or not the test
#'      rejects.
#'
#'    **How far the arm check can be trusted.** In the validation study of
#'    issue #142 (5,000 data sets for each scenario; see the article
#'    "Missing Pretests: Validating the Default"), Welch's test rejected in
#'    4.0% to 6.1% of the data sets when losing the pretest did not depend
#'    on the condition, also when one condition lost twice as many pretests
#'    at random as the other; Fisher's test then rejected in 20% to nearly
#'    100%, with nothing biased. When the control condition lost a third of
#'    its pretests by the pretest itself, the lower scores more often, and
#'    the treated condition a third at random, Welch's test rejected in 32%
#'    to 34% of the data sets with 50 participants per group and in 87% to
#'    88% with 200. The default's Treatment | pretested was then off by 0.12
#'    to 0.25 posttest standard deviations, `"drop"`'s by at most 0.05, and
#'    that of the fit without the pretest by less than 0.01. **So a
#'    nonsignificant check does not show that the default is right,** least
#'    of all in a small study. When the condition could have influenced who
#'    has a pretest, compare the default with the raw rows and with a fit
#'    with `missing_pretest = "drop"`, whatever the check says; see
#'    "Pretested participants without a pretest" in [fit_solomon_glm()].
#'
#'    **Welch's test ignores clusters**, which this function does not take.
#'    In a design that assigned whole clusters to the conditions it rejects
#'    too often (What Works Clearinghouse, 2022, p. 172). With clusters of 20
#'    and 30% of the pretests lost completely at random, it rejected in 12%
#'    to 31% of the data sets of a simulation at intracluster correlations of
#'    .05 to .20, so there p < .05 is weak evidence that the conditions lost
#'    pretests differently; see "The arm check" in [fit_solomon_glm()].
#' 8. **What cannot be checked**: the unpretested groups' losses cannot be
#'    checked against baseline (Campbell, 1957, p. 305), and neither can
#'    their selection by arm; only covariates recorded in all groups reach
#'    it (item 6). When only those
#'    groups lost posttests, the two centers coincide, but neither is
#'    protected; only the delta line reaches that case. If an unpretested
#'    group's dropouts would have scored Delta above its completers, the
#'    pretest effect in its condition is m0 Delta lower, m0 being that
#'    group's share without a posttest (see "The pretest effect when
#'    posttests are missing" in [fit_solomon_glm()]).
#'
#' The checks on the pretest (items 2 to 5 and 7) need numeric pretest
#' scores and are left out otherwise. [validate_solomon()] leaves out all
#' of them. Items 4 and 5 come from a linear fit with the default of
#' `missing_pretest` in [fit_solomon_glm()], `"indicator"`, and item 3 from
#' one with `"drop"`. When the covariates have levels that only the pretested
#' participants without a pretest have, the default fit cannot be made; items
#' 4 and 5 then come from one with `"drop"`, and the print says so. For item
#' 7c, which needs both, the print then says why it was not computed.
#'
#' @param y_post Numeric posttest scores.
#' @param treat Treatment indicator coded 0/1 (or logical); or a factor or
#'   character vector of conditions, with the control named by `control`.
#' @param pretested Pretest indicator coded 0/1 (or logical).
#' @param y_pre Optional numeric pretest scores, missing by design for
#'   unpretested participants.
#' @param control The control condition when `treat` is a factor or
#'   character vector with more than two conditions, a Solomon N-group
#'   design; see [fit_solomon_glm()]. With two conditions the result is the
#'   same as with a 0/1 `treat`.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @param covariates Optional covariates recorded in all groups, such as
#'   gender, in the forms that [fit_solomon_glm()] takes: a data frame; a
#'   numeric, logical, or factor vector; a numeric or logical matrix; or,
#'   with `data`, the names of its columns or one column by its bare name.
#'   They are named, and other forms stop with an error, as there. A matrix
#'   column of several columns, such as `d$two <- cbind(d$age, d$z)` makes,
#'   is shown by one table per column, named as in the fit: the column's
#'   name followed by each column's own name, or by its position (`two1`,
#'   `two2`). A character one given by its bare name stops, as in
#'   [fit_solomon_glm()], with `y_pre` or without it. Loss is shown by each
#'   covariate (see "Missing posttests and the pretest effects"). With
#'   numeric `y_pre`, the covariates also enter the fit behind the gap and
#'   the delta line. A covariate that this fit refuses for its name or its
#'   form stops with the error that [fit_solomon_glm()] gives: one with a
#'   name that the model reserves, such as `y`, or a logical or character
#'   matrix column of several columns given by its name or in a data frame.
#'   Without numeric `y_pre` no fit is made, but a covariate named
#'   `pre_obs`, `condition`, or `log_exposure`, names reserved in every
#'   fit, stops all the same. When the fit fails on a covariate's values,
#'   for example on a factor with one level among the participants
#'   analyzed, and the one with `missing_pretest = "drop"` fails too when
#'   pretested participants lack a pretest, the print says that the gap and
#'   the delta line could not be computed, with the fit's error message
#'   (`gap_error` under Value).
#' @return An object of class `solomon_missing`, a list with:
#'   - `by_cell`: the counts in each Solomon cell, in the columns `group`,
#'     `cell`, `pretested`, `treat`, `n`, `posttest_missing`,
#'     `pretest_structural`, `pretest_incidental`, and `pretest_unexpected`.
#'   - `counts`: the totals by category.
#'   - `pattern`: `"none"`, `"structural"`, `"incidental"`, or `"mixed"`.
#'   - `guidance`: for each category present, its count, the
#'     interpretation, the supported response, and the sources (`category`,
#'     `n`, `interpretation`, `response`, and `sources`).
#'   - `pretest_supplied`: whether pretest scores were supplied.
#'
#'   The checks of missing posttests for the pretest effects (see "Missing
#'   posttests and the pretest effects"), the elements that need a pretest
#'   being `NULL` without a numeric `y_pre`:
#'   - `attrition`: `groups`, each group's `condition`, `pretested`, `n`,
#'     `posttest_missing`, and `share`; `overall`, the share missing;
#'     `by_pretest`, the shares of the pretested and the unpretested;
#'     `pretest_difference`, the first minus the second; `by_condition`,
#'     the share missing in each condition; `condition_difference`, the
#'     largest difference between conditions; `p.value`, Fisher's exact test
#'     of loss by pretest condition; `differ`, whether it is below .05;
#'     `condition_p.value`, Fisher's test of loss by condition, pooled over
#'     the pretest conditions; and `condition_test`, `"exact"` or
#'     `"simulated"`.
#'   - `pretest_scores`: for each pretested condition, `n` participants with
#'     a pretest and their mean pretest `mean_all`; `n_with` and `mean_with`
#'     for those with a posttest; `n_without` and `mean_without` for those
#'     without; `difference` (without minus with); `shift` (with minus all);
#'     and `shift_se`, its standard error.
#'   - `selection_test`: the Wald test of equal shifts, its `statistic`
#'     (chi-square), `df`, and `p.value`; and `selection_differ`, whether
#'     the p-value is below .05.
#'   - `selection_by_arm`: for each comparison of a treatment with the
#'     control (item 3), the `selection` by arm and `selection_sd`, in
#'     pooled pretest SD units; the pretest `slope` b and its `slope_se`;
#'     the bias of the adjusted Pretest x Treatment of a linear model,
#'     `bias`, with `bias_se_fixed`, `bias_conf_low_fixed`, and
#'     `bias_conf_high_fixed` (the pretest slope treated as fixed) and
#'     `bias_se_delta`, `bias_conf_low_delta`, and `bias_conf_high_delta`
#'     (its variance added); `sd_posttest` and `bias_sd`, the bias in its
#'     units; and the completers' pretest `g`, `g_conf_low`, `g_conf_high`,
#'     and `g_band`. `NULL` when the fit fails. `selection_bias_reason` is
#'     `NULL`, `"no_pretested_dropouts"`, or `"dropouts_without_pretest"`
#'     (see `bias_reason` of `sensitization_check` in [fit_solomon_glm()])
#'     when the selection and the bias are not estimable for some
#'     comparison (and `NA` in the table).
#'   - `gap`: `slope`, `m1`, the mean pretest of the pretested participants
#'     `analyzed` and `not_analyzed`, the `gap` between the centers,
#'     `predicted`, what the pretested dropouts' pretests predict for them,
#'     and, when pretested participants without a pretest are in the model,
#'     `share`, the p of item 4.
#'   - `unpretested`: for each unpretested group, `condition`, `n`,
#'     `posttest_missing`, `m0`, and `delta`, the offset the default assumes.
#'   - `gap_error`: only when the model behind `gap` and `unpretested` could
#'     not be fitted to the data, so that both are `NULL`: the error message
#'     of [fit_solomon_glm()], with `missing_pretest = "drop"` when pretested
#'     participants lack a pretest, because the two then come from that fit if
#'     the default one fails. It happens, for example, when a covariate has
#'     one level among the participants analyzed, or when no participant of a
#'     pretested group has both scores. When a posttest is missing, the print
#'     gives it in place of items 4 and 5.
#'   - `covariates`: one table for each covariate, and for each column of a
#'     matrix column: by pretest condition and
#'     level, `n`, `posttest_missing`, `share`, `analyzed_share`, `p.value`,
#'     and `test` (`"exact"` or `"simulated"`); or, for a numeric covariate
#'     with more than two values, its mean
#'     among those with (`mean_with`) and without (`mean_without`) a
#'     posttest. `NULL` without `covariates`. The levels are listed in the C
#'     locale's order (the order of the characters' Unicode code points, in
#'     which capital letters come before lower-case ones and accented
#'     letters after both), whatever the session's collation, and a
#'     factor's levels in that order too, not in its own level order. The
#'     levels are those of the data, unchanged: text as `read.csv()`
#'     returns it is taken by its bytes, which gives that order for a UTF-8
#'     file in any session. So the p-value simulated under the fixed seed
#'     is the same in every session.
#'   - `missing_pretest`: for each pretested condition (item 7), the
#'     participants with a posttest and no pretest (`n_without_pretest`,
#'     and `mean_without_pretest`, their mean posttest), those with both
#'     scores (`n_with_pretest` and `mean_with_pretest`), those with a
#'     pretest and no posttest (`n_pretest_only`), and those with neither
#'     (`n_neither`); the `difference` of the mean posttests (without minus
#'     with), its Welch `std.error`, `statistic`, `df`, and `p.value`; the
#'     `share` without a pretest among those with a posttest; and
#'     `observable`, that share times the difference with minus without.
#'   - `missing_pretest_effects`: when a pretested participant with a
#'     posttest and every one of the `covariates` lacks a pretest, the pretest
#'     effects with such participants `kept` and `dropped`, and the
#'     `difference` (item 7c); otherwise `NULL`, and also `NULL` when the
#'     model that keeps them could not be fitted to the data, for example
#'     because no participant of a pretested group has both scores. When only
#'     the fit without them stops, for example because a covariate has one
#'     value among the others, `dropped` and `difference` are `NA`.
#'   - `missing_pretest_effects_error`: only when one of these models gives
#'     no estimates, the error message of [fit_solomon_glm()], which the
#'     print gives in place of item 7c or, when only `dropped` is missing,
#'     below its table.
#'   - `missing_pretest_effects_reason`: `"covariates_missing"`, only when
#'     there are pretested participants with a posttest and no pretest and
#'     all of them also lack a covariate, so that neither fit uses them. The
#'     print says so in place of item 7c.
#'   - `missing_pretest_arm_check`: when a pretested participant with a
#'     posttest lacks a pretest, the arm check (item 7d), in the columns of
#'     `missing_pretest_arm_check` in [fit_solomon_glm()]; otherwise `NULL`.
#'   - `raw_pretest_effects`: the pretest effects of a fit without the
#'     pretest, in the columns of an effects table, when a posttest is
#'     missing or a pretested participant lacks a pretest; otherwise `NULL`.
#'   - `raw_sensitization`: with `raw_pretest_effects`, the Pretest x
#'     Treatment of each comparison, `"adjusted"` for the pretest and
#'     `"raw"` (`analysis`), in the columns of an effects table. The adjusted
#'     one is that of the default fit, which keeps the pretested
#'     participants without a pretest.
#'   - `raw_treatment_pretested`: when a pretested participant with a
#'     posttest lacks a pretest, Treatment | pretested of each comparison in
#'     the same form; otherwise `NULL`.
#'   - `covariates_by_condition`: for each covariate (item 6), by pretest
#'     condition and treatment condition among those with a posttest: `n`,
#'     `mean`, `sd`, and Hedges' `g` against the control with `g_conf_low`
#'     and `g_conf_high`; or, for a covariate with levels, `analyzed_share`
#'     at each `level`. `NULL` without `covariates`.
#'   - `unverifiable`: whether any unpretested posttest is missing.
#'
#'   For a design with several treatments, `by_cell` has one row for each of
#'   the 2(k + 1) groups, its `treat` column holds the condition, and
#'   `conditions` names the control and the treatments.
#' @references
#' Campbell, D. T. (1957). Factors relevant to the validity of experiments in
#' social settings. *Psychological Bulletin, 54*(4), 297–312.
#' https://doi.org/10.1037/h0040950
#'
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Carpenter, J. R., & Kenward, M. G. (2007). *Missing data in randomised
#' controlled trials: A practical guide*. Health Technology Assessment
#' Methodology Programme. https://researchonline.lshtm.ac.uk/id/eprint/4018500
#'
#' Carpenter, J. R., & Smuk, M. (2021). Missing data: A statistical framework
#' for practice. *Biometrical Journal, 63*(5), 915–947.
#' https://doi.org/10.1002/bimj.202000196
#'
#' Dukes, R. L., Ullman, J. B., & Stein, J. A. (1995). An evaluation of D.A.R.E.
#' (Drug Abuse Resistance Education), using a Solomon four-group design with
#' latent variables. *Evaluation Review, 19*(4), 409–435.
#' https://doi.org/10.1177/0193841X9501900404
#'
#' Graham, J. W., Taylor, B. J., Olchowski, A. E., & Cumsille, P. E. (2006).
#' Planned missing data designs in psychological research. *Psychological
#' Methods, 11*(4), 323–343. https://doi.org/10.1037/1082-989X.11.4.323
#'
#' Groenwold, R. H. H., Moons, K. G. M., & Vandenbroucke, J. P. (2014).
#' Randomized trials with missing outcome data: How to analyze and what to
#' report. *Canadian Medical Association Journal, 186*(15), 1153–1157.
#' https://doi.org/10.1503/cmaj.131353
#'
#' Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
#' Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in clinical
#' research: When and when not to use the missing-indicator method for analysis.
#' *Canadian Medical Association Journal, 184*(11), 1265–1269.
#' https://doi.org/10.1503/cmaj.110977
#'
#' Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
#' Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
#' Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
#' Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S. N.,
#' . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
#' Updated guideline for reporting randomised trials. *BMJ, 389*, Article
#' e081124. https://doi.org/10.1136/bmj-2024-081124
#'
#' Kayembe, M. T., Jolani, S., Tan, F. E. S., & van Breukelen, G. J. P.
#' (2020). Imputation of missing covariate in randomized controlled trials
#' with a continuous outcome: Scoping review and new results.
#' *Pharmaceutical Statistics, 19*(6), 840–860.
#' https://doi.org/10.1002/pst.2041
#'
#' Lee, D. S. (2005). *Training, wages, and sample selection: Estimating sharp
#' bounds on treatment effects* (NBER Working Paper No. 11721). National
#' Bureau of Economic Research. https://doi.org/10.3386/w11721
#'
#' Little, R. J. A., & Rubin, D. B. (2019). *Statistical analysis with missing
#' data* (3rd ed.). Wiley. https://doi.org/10.1002/9781119482260
#'
#' Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness of
#' transfer interventions using Solomon four-group designs. *Education
#' Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092
#'
#' Moher, D., Hopewell, S., Schulz, K. F., Montori, V., Gøtzsche, P. C.,
#' Devereaux, P. J., Elbourne, D., Egger, M., & Altman, D. G. (2010). CONSORT
#' 2010 explanation and elaboration: Updated guidelines for reporting parallel
#' group randomised trials. *BMJ, 340*, Article c869.
#' https://doi.org/10.1136/bmj.c869
#'
#' Rubin, D. B. (1976). Inference and missing data. *Biometrika, 63*(3),
#' 581–592. https://doi.org/10.1093/biomet/63.3.581
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation. *The
#' American Statistician, 56*(1), 29–38.
#' https://doi.org/10.1198/000313002753631330
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#'
#' What Works Clearinghouse. (2022). *What Works Clearinghouse procedures and
#' standards handbook, version 5.0* (WWC 2022008REV). U.S. Department of
#' Education, Institute of Education Sciences, National Center for Education
#' Evaluation and Regional Assistance. https://ies.ed.gov/ncee/wwc/Handbooks
#'
#' White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
#' baseline measurements in randomized trials. *Statistics in Medicine, 24*(7),
#' 993–1007. https://doi.org/10.1002/sim.1981
#' @seealso [validate_solomon()]
#' @examples
#' data(solomon_example)
#'
#' # Structural absence only: pretests are absent by design in Groups 3 and 4.
#' with(solomon_example, check_solomon_missing(y_post, treat, pretested, y_pre))
#'
#' # Mixed: add a lost pretest and a missing posttest.
#' d <- solomon_example
#' d$y_pre[which(d$pretested == 1)[1]] <- NA
#' d$y_post[which(d$pretested == 0)[1]] <- NA
#' with(d, check_solomon_missing(y_post, treat, pretested, y_pre))
#'
#' # A six-group design: two treatments and a control (Mai et al., 2020),
#' # with loss by gender in each pretest condition.
#' check_solomon_missing(post_behavior, condition, pretested, pre_behavior,
#'                       control = "Control", data = mai2020, covariates = "gender")
#' @export
check_solomon_missing <- function(y_post, treat, pretested, y_pre = NULL,
                                  control = NULL, data = NULL, covariates = NULL) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre", "covariates"),
    environment(), parent.frame(), as_frame = "covariates"
  )
  .solomon_missing(y_post, treat, pretested, y_pre, control, covariates)
}

# The work of check_solomon_missing(), once the data arguments are
# resolved: `covariates` is NULL or a data frame (.solomon_covariates()).
# `diagnostics = FALSE` leaves out the diagnostics of missing posttests for
# the pretest effects (issue #135) and the fits behind them:
# validate_solomon() uses only the classification of the missing values.
.solomon_missing <- function(y_post, treat, pretested, y_pre = NULL, control = NULL,
                             covariates = NULL, diagnostics = TRUE) {
  treat_given <- treat
  design <- .solomon_conditions(treat, control)
  several <- design$k > 1L
  treat <- if (several) design$condition else design$treat
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(
    y_post = y_post,
    treat = treat,
    pretested = pretested,
    y_pre = y_pre,
    covariates = covariates
  )

  has_pre <- !is.null(y_pre)
  assigned <- !is.na(treat) & !is.na(pretested)
  post_na <- is.na(y_post)
  pre_na <- if (has_pre) is.na(y_pre) else rep(NA, length(y_post))

  cells <- if (several) {
    .solomon_cells(c(design$control, design$treatments))
  } else {
    .solomon_cells()
  }

  counts_by_cell <- t(vapply(seq_len(nrow(cells)), function(i) {
    in_cell <- assigned &
      pretested == cells$pretested[i] &
      treat == cells$treat[i]
    in_cell[is.na(in_cell)] <- FALSE
    unpretested_cell <- cells$pretested[i] == 0L

    c(
      n = sum(in_cell),
      posttest_missing = sum(in_cell & post_na),
      pretest_structural = if (!has_pre) NA_real_ else if (unpretested_cell) sum(in_cell & pre_na) else 0,
      pretest_incidental = if (!has_pre) NA_real_ else if (!unpretested_cell) sum(in_cell & pre_na) else 0,
      pretest_unexpected = if (!has_pre) NA_real_ else if (unpretested_cell) sum(in_cell & !pre_na) else 0
    )
  }, numeric(5)))

  by_cell <- cbind(cells, as.data.frame(counts_by_cell))
  count_cols <- c("n", "posttest_missing", "pretest_structural",
                  "pretest_incidental", "pretest_unexpected")
  by_cell[count_cols] <- lapply(by_cell[count_cols], as.integer)

  total <- function(column) {
    if (all(is.na(by_cell[[column]]))) NA_integer_ else sum(by_cell[[column]])
  }

  counts <- c(
    structural_pretest = total("pretest_structural"),
    incidental_pretest = total("pretest_incidental"),
    unexpected_pretest = total("pretest_unexpected"),
    incidental_posttest = total("posttest_missing"),
    unassigned = sum(!assigned)
  )

  structural <- isTRUE(counts[["structural_pretest"]] > 0)
  incidental <- sum(counts[c("incidental_pretest", "incidental_posttest")], na.rm = TRUE) > 0

  pattern <- if (structural && incidental) {
    "mixed"
  } else if (structural) {
    "structural"
  } else if (incidental) {
    "incidental"
  } else {
    "none"
  }

  guidance <- data.frame(
    category = c(
      "Structural pretest absence",
      "Incidental pretest missingness",
      "Incidental posttest missingness",
      "Unexpected pretest scores",
      "Unassigned participants"
    ),
    n = unname(counts[c(
      "structural_pretest", "incidental_pretest", "incidental_posttest",
      "unexpected_pretest", "unassigned"
    )]),
    interpretation = c(
      paste(
        "Participants assigned to the unpretested groups were never pretested;",
        "the absence of a pretest is the experimental manipulation."
      ),
      paste(
        "Participants assigned to be pretested have no pretest score. Determine",
        "whether the pretest was administered but the score was lost, or never",
        "administered, which is a departure from the assigned pretest condition."
      ),
      "Posttest scores are missing, so these participants are excluded from complete-case analyses.",
      "Pretest scores are recorded for participants assigned to an unpretested group.",
      "Treatment or pretest assignment is missing, so these participants cannot be placed in a Solomon cell."
    ),
    response = c(
      paste(
        "Do not impute. Use analyses that respect the design, such as",
        "fit_solomon_glm(), fit_solomon_ml(), fit_solomon_classic(), or SEM.",
        "Unlike planned missing-data designs, where unmeasured values exist and",
        "can be imputed, an imputed pretest here would describe a measurement",
        "that never occurred."
      ),
      paste(
        "fit_solomon_glm() handles those who have a posttest as `missing_pretest`",
        "says. \"indicator\", the default of linear, logistic, and Poisson fits, keeps",
        "them by the missing-indicator method: their pretest is set to the mean of the",
        "observed pretests (without using treatment or outcome), with an indicator",
        "that marks them. Because treatment is randomized, that does not bias the",
        "treatment effect, whatever drives the loss, provided losing the pretest",
        "did not depend on the treatment condition. \"drop\" leaves them out, which",
        "assumes for the pretest effects that, in each pretested group, those",
        "without a pretest would have had the same mean posttest as those with one;",
        "when their loss relates to baseline, the pretest effects are biased (issue",
        "#142). The other analyses use complete cases and warn. If the pretest was never",
        "administered, report the departure and analyze participants as assigned."
      ),
      paste(
        "For the treatment contrasts, complete-case analysis is unbiased when",
        "missingness is unrelated to the outcome given the variables in the model.",
        "The pretest effects also depend on the mean pretest at which they are",
        "evaluated; see `pretest_center` in fit_solomon_glm() and the diagnostics",
        "below. Report missingness by cell, because attrition that differs across the",
        .count_word(nrow(cells)), "groups can undermine the randomized comparisons, and",
        "consider sensitivity analyses if missingness may depend on the unobserved",
        "outcome."
      ),
      paste(
        "These values are ignored by solomonR analyses. Check assignment and",
        "data-entry records: the participant may have been pretested contrary",
        "to assignment, or the codes may be misaligned."
      ),
      paste(
        "These participants are excluded from all analyses. Recover assignment",
        "from randomization records where possible."
      )
    ),
    sources = c(
      "Solomon (1949); Graham et al. (2006)",
      "White & Thompson (2005); Groenwold et al. (2012); Carpenter & Kenward (2007)",
      "Rubin (1976); Little & Rubin (2019)",
      "",
      ""
    ),
    stringsAsFactors = FALSE
  )

  guidance <- guidance[!is.na(guidance$n) & guidance$n > 0, , drop = FALSE]
  rownames(guidance) <- NULL

  out <- list(
    by_cell = by_cell,
    counts = counts,
    pattern = pattern,
    guidance = guidance,
    pretest_supplied = has_pre
  )
  if (several) {
    out$conditions <- .conditions_table(design)
  }

  # The diagnostics of missing posttests for the pretest effects (issue
  # #135). The conditions of a design with several treatments are named;
  # those of a four-group design are "control" and "treatment", as in
  # `by_cell`, however `treat` was coded.
  if (diagnostics) {
    levels <- if (several) c(design$control, design$treatments) else c("control", "treatment")
    condition <- if (several) {
      as.character(design$condition)
    } else {
      ifelse(design$treat %in% 1L, levels[2], ifelse(design$treat %in% 0L, levels[1], NA_character_))
    }
    out <- c(out, .missing_diagnostics(y_post, treat_given, control, condition, levels,
                                       pretested, y_pre, covariates))
  }

  structure(out, class = "solomon_missing")
}


#' Validate the structure and coding of a Solomon design
#'
#' `r lifecycle::badge("stable")`
#' Checks that data can support a Solomon analysis before a model is fitted:
#' equal input lengths, the coding of the design indicators, all cells
#' present, enough observed outcomes per cell, and the distinction between
#' structurally absent and incidentally missing values (see
#' [check_solomon_missing()]). Problems are returned as a table of issues
#' rather than stopping at the first one, so every problem is reported at
#' once. Designs with several treatments are checked too (see `control`).
#'
#' @details
#' Accepted coding: `pretested` must be numeric 0/1 or logical, and so must
#' `treat` unless the control condition is named with `control`. Without
#' `control`, factors and character codes are rejected so that group
#' membership is never inferred from level order. The Solomon four-group
#' design requires all four cells (Solomon, 1949): pretested treatment,
#' pretested control, unpretested treatment, and unpretested control.
#'
#' Designs with several treatments: give `treat` as a factor or character
#' vector of conditions and name the control with `control`. A design with k
#' treatments requires all 2(k + 1) cells, each treatment and the control
#' with and without a pretest: six cells for two treatments and eight for
#' three (Steyn, 2009). Every check below is then made for each of these
#' cells. Levels of a factor `treat` that no participant has are left out of
#' the design, with a note.
#'
#' Severity:
#' - **error**: the data cannot support a Solomon analysis as supplied
#'   (unequal lengths, invalid coding, an empty cell, fewer than `min_cell_n`
#'   observed posttest scores in a cell, or no observed pretests among
#'   pretested participants when `y_pre` is supplied).
#' - **warning**: analyses can run, but some participants are excluded or
#'   values are inconsistent with the design (unassigned participants,
#'   incidental missingness, pretest scores recorded for unpretested
#'   participants).
#' - **note**: information for reporting, such as the range of cell sizes.
#'
#' `min_cell_n` is a technical minimum, not a sample-size recommendation: at
#' least two observations per cell are needed to estimate within-cell
#' variability, and HC3 standard errors can be undefined for a cell with a
#' single observation. Plan cell sizes with a power analysis.
#'
#' Clustered designs: when participants belong to classes, schools, or sites,
#' supply `cluster`. The number of clusters and the range of cluster sizes are
#' then reported for each cell, together with whether treatment and pretesting
#' were assigned to whole clusters or varied within them. An assigned
#' participant without a cluster identifier (`NA`), or with an empty one
#' (`""` or only white space), is a warning: [fit_solomon_glm()] with
#' `robust = "CR2"` and [perm_solomon()] refuse both for a participant in
#' the model.
#'
#' A cell that contains a single cluster is an error. Class and condition are
#' then completely confounded, as when each Solomon condition is one intact
#' class (El Karkri et al., 2025a): a difference between the classes cannot be
#' separated from the treatment, pretest, or sensitization effect, and no
#' between-cluster variability can be estimated. Cluster-robust inference
#' (Pustejovsky & Tipton, 2018) needs several clusters in every cell. For
#' example, Kvalem et al. (1996) randomized 124 school classes to the four
#' Solomon conditions. When whole clusters are randomized, a cell with two or
#' three clusters is a warning: Hayes and Moulton (2017, p. 128) regard four
#' clusters per arm as an absolute minimum.
#'
#' @inheritParams check_solomon_missing
#' @param min_cell_n Minimum number of observed posttest scores required in
#'   each cell (at least 2).
#' @param cluster Optional cluster identifier (for example, class, school, or
#'   site), one value per participant.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @return An object of class `solomon_validation`, a list with:
#'   - `valid`: `TRUE` when no errors were found.
#'   - `issues`: one row for each finding, in the columns `severity`,
#'     `check`, and `message`.
#'   - `cells`: the counts in each cell, as in `by_cell` of
#'     [check_solomon_missing()], with `posttest_observed`, and with the
#'     clusters and cluster sizes when `cluster` is supplied.
#'   - `missing`: the [check_solomon_missing()] result, without its
#'     diagnostics of missing posttests for the pretest effects; call
#'     [check_solomon_missing()] for those.
#'   - `settings`: `min_cell_n`, and whether pretest scores and clusters
#'     were supplied.
#'
#'   For a design with several treatments, `cells` has one row for each of
#'   the 2(k + 1) cells and `conditions` names the control and the
#'   treatments.
#' @references
#' El Karkri, M., Quesada, A., & Romero-Ariza, M. (2025a). The dual impact of
#' pretest sensitisation and the cognitive acceleration through science
#' education programme in the Solomon four-group design. *Brain Sciences,
#' 16*(1), Article 64. https://doi.org/10.3390/brainsci16010064
#'
#' Hayes, R. J., & Moulton, L. H. (2017). *Cluster randomised trials* (2nd ed.).
#' Chapman and Hall/CRC. https://doi.org/10.4324/9781315370286
#'
#' Kvalem, I. L., Sundet, J. M., Rivø, K. I., Eilertsen, D. E., & Bakketeig,
#' L. S. (1996). The effect of sex education on adolescents' use of condoms:
#' Applying the Solomon four-group design. *Health Education Quarterly,
#' 23*(1), 34–47. https://doi.org/10.1177/109019819602300103
#'
#' Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness of
#' transfer interventions using Solomon four-group designs. *Education
#' Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed effects
#' models. *Journal of Business & Economic Statistics, 36*(4), 672–683.
#' https://doi.org/10.1080/07350015.2016.1247004
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#' @seealso [check_solomon_missing()]
#' @examples
#' data(solomon_example)
#'
#' # A valid design.
#' with(solomon_example, validate_solomon(y_post, treat, pretested, y_pre))
#'
#' # An empty cell makes the design invalid.
#' no_group_3 <- solomon_example[!(solomon_example$pretested == 0 & solomon_example$treat == 1), ]
#' with(no_group_3, validate_solomon(y_post, treat, pretested, y_pre))
#'
#' # One intact class per condition confounds class with condition.
#' one_class <- with(solomon_example, 2 * pretested + treat)
#' with(solomon_example, validate_solomon(y_post, treat, pretested, y_pre,
#'                                        cluster = one_class))
#'
#' # A six-group design: two treatments and a control (Mai et al., 2020).
#' validate_solomon(post_behavior, condition, pretested, pre_behavior,
#'                  control = "Control", data = mai2020)
#' @export
validate_solomon <- function(y_post, treat, pretested, y_pre = NULL, min_cell_n = 2,
                             cluster = NULL, control = NULL,
                             data = NULL) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre", "cluster"),
    environment(), parent.frame()
  )

  if (!is.numeric(min_cell_n) || length(min_cell_n) != 1L ||
      is.na(min_cell_n) || min_cell_n < 2) {
    stop("`min_cell_n` must be a single number of at least 2.", call. = FALSE)
  }

  issues <- list()
  add_issue <- function(severity, check, message) {
    issues[[length(issues) + 1L]] <<- data.frame(
      severity = severity,
      check = check,
      message = message,
      stringsAsFactors = FALSE
    )
  }

  # The conditions of a design with several treatments (NULL otherwise).
  conditions <- NULL

  finish <- function(cells = NULL, missing = NULL) {
    table <- if (length(issues)) {
      do.call(rbind, issues)
    } else {
      data.frame(
        severity = character(),
        check = character(),
        message = character(),
        stringsAsFactors = FALSE
      )
    }
    out <- list(
      valid = !any(table$severity == "error"),
      issues = table,
      cells = cells,
      missing = missing,
      settings = list(min_cell_n = min_cell_n, pretest_supplied = !is.null(y_pre),
                      cluster_supplied = !is.null(cluster))
    )
    if (!is.null(conditions)) {
      out$conditions <- conditions
    }
    structure(out, class = "solomon_validation")
  }

  lengths_found <- c(
    y_post = length(y_post),
    treat = length(treat),
    pretested = length(pretested),
    y_pre = if (!is.null(y_pre)) length(y_pre),
    cluster = if (!is.null(cluster)) length(cluster)
  )

  if (length(unique(lengths_found)) > 1L) {
    add_issue(
      "error", "lengths",
      paste0(
        "Inputs must have the same length: ",
        paste(names(lengths_found), lengths_found, sep = " = ", collapse = ", "),
        "."
      )
    )
    return(finish())
  }

  if (!is.numeric(y_post)) {
    add_issue("error", "outcome", "`y_post` must be numeric.")
  }

  if (!is.null(y_pre) && !is.numeric(y_pre)) {
    add_issue("error", "pretest", "`y_pre` must be numeric.")
  }

  coded <- list()
  design <- tryCatch(.solomon_conditions(treat, control), error = function(e) e)
  if (inherits(design, "error")) {
    add_issue("error", "coding", conditionMessage(design))
  } else {
    coded$treat <- if (design$k > 1L) design$condition else design$treat
  }
  result <- tryCatch(.solomon_indicator(pretested, "pretested"), error = function(e) e)
  if (inherits(result, "error")) {
    add_issue("error", "coding", conditionMessage(result))
  } else {
    coded$pretested <- result
  }

  if (length(issues)) {
    return(finish())
  }

  several <- design$k > 1L
  if (several) {
    conditions <- .conditions_table(design)
    missing <- .solomon_missing(y_post, coded$treat, coded$pretested, y_pre,
                                control = design$control, diagnostics = FALSE)
  } else {
    missing <- .solomon_missing(y_post, coded$treat, coded$pretested, y_pre,
                                diagnostics = FALSE)
  }
  cells <- missing$by_cell
  cells$posttest_observed <- cells$n - cells$posttest_missing
  counts <- missing$counts

  if (is.factor(treat)) {
    unused <- setdiff(levels(treat), as.character(treat[!is.na(treat)]))
    if (length(unused)) {
      add_issue(
        "note", "unused_conditions",
        paste0(
          "No participants have these levels of `treat`, which are left out of the design: ",
          paste(unused, collapse = "; "),
          "."
        )
      )
    }
  }

  if (counts[["unassigned"]] > 0) {
    add_issue(
      "warning", "unassigned",
      sprintf(
        "%d participant(s) have missing treatment or pretest assignment and are excluded from all analyses.",
        counts[["unassigned"]]
      )
    )
  }

  empty <- cells$cell[cells$n == 0]
  if (length(empty)) {
    add_issue(
      "error", "empty_cell",
      paste0(
        "The Solomon design requires all ", .count_word(nrow(cells)),
        " cells; no participants are in: ",
        paste(empty, collapse = "; "),
        "."
      )
    )
  }

  sparse <- cells$cell[cells$n > 0 & cells$posttest_observed < min_cell_n]
  if (length(sparse)) {
    add_issue(
      "error", "sparse_cell",
      sprintf(
        "Fewer than %s observed posttest scores in: %s. At least two per cell are needed to estimate within-cell variability.",
        format(min_cell_n),
        paste(sparse, collapse = "; ")
      )
    )
  }

  if (!is.null(y_pre)) {
    pretested_cells <- cells$pretested == 1L
    n_pretested <- sum(cells$n[pretested_cells])
    n_pretest_observed <- n_pretested - sum(cells$pretest_incidental[pretested_cells])

    if (n_pretested > 0 && n_pretest_observed == 0) {
      add_issue(
        "error", "no_pretest_scores",
        "No pretest scores are observed among pretested participants, so pretest-adjusted analyses are unavailable."
      )
    }

    if (counts[["incidental_pretest"]] > 0) {
      add_issue(
        "warning", "incidental_pretest",
        sprintf(
          "%d pretested participant(s) are missing pretest scores (incidental missingness). By default a linear, logistic, or Poisson fit of fit_solomon_glm() keeps those with a posttest by the missing-indicator method (missing_pretest = \"%s\"); see check_solomon_missing() for both ways of handling them and what each assumes.",
          counts[["incidental_pretest"]],
          .missing_pretest_default()
        )
      )
    }

    if (counts[["unexpected_pretest"]] > 0) {
      add_issue(
        "warning", "unexpected_pretest",
        sprintf(
          "%d unpretested participant(s) have pretest scores recorded; check assignment and data-entry records.",
          counts[["unexpected_pretest"]]
        )
      )
    }
  } else {
    add_issue(
      "note", "no_pretest",
      "No pretest scores were supplied; pretest-adjusted analyses (ANCOVA, gain scores, maximum likelihood) require `y_pre`."
    )
  }

  if (counts[["incidental_posttest"]] > 0) {
    add_issue(
      "warning", "incidental_posttest",
      sprintf(
        "%d participant(s) are missing posttest scores and are excluded from complete-case analyses; see check_solomon_missing().",
        counts[["incidental_posttest"]]
      )
    )
  }

  if (all(cells$n > 0)) {
    add_issue(
      "note", "cell_sizes",
      sprintf("Cell sizes range from %d to %d.", min(cells$n), max(cells$n))
    )
  }

  if (!is.null(cluster)) {
    assigned <- !is.na(coded$treat) & !is.na(coded$pretested)
    # A factor level NA is missing too (.missing_cluster_ids()), as in the
    # fits and perm_solomon() (issue #183).
    n_missing_cluster <- sum(assigned & .missing_cluster_ids(cluster))
    if (n_missing_cluster > 0) {
      add_issue(
        "warning", "missing_cluster",
        sprintf(
          "%d assigned participant(s) have no cluster identifier and cannot be included in cluster-robust analyses.",
          n_missing_cluster
        )
      )
    }
    # An empty cluster identifier, which CR2 fits and perm_solomon() refuse
    # for participants in the model, as they refuse a missing one (issue
    # #183).
    n_empty_cluster <- sum(assigned & .empty_cluster_ids(cluster))
    if (n_empty_cluster > 0) {
      add_issue(
        "warning", "empty_cluster",
        sprintf(
          paste0(
            "%d assigned participant(s) have an empty cluster identifier (\"\" or only ",
            "white space). Give every cluster a label: fit_solomon_glm() with ",
            "robust = \"CR2\" and perm_solomon() refuse an empty identifier for a ",
            "participant in the model."
          ),
          n_empty_cluster
        )
      )
    }

    clusters <- .cluster_structure(
      coded$treat, coded$pretested, cluster,
      cells = if (several) .solomon_cells(conditions$condition) else .solomon_cells()
    )
    cells <- cbind(cells, clusters$by_cell[, c("clusters", "cluster_size_min", "cluster_size_max")])
    cells[c("clusters", "cluster_size_min", "cluster_size_max")] <-
      lapply(cells[c("clusters", "cluster_size_min", "cluster_size_max")], as.integer)

    if (length(clusters$single_cluster)) {
      add_issue(
        "error", "confounded_clusters",
        paste0(
          "A single cluster makes up each of these cells: ",
          paste(clusters$single_cluster, collapse = "; "),
          ". Cluster and condition are completely confounded, so a difference between clusters cannot be separated from the Solomon effects and cluster-robust inference is unavailable."
        )
      )
    }

    whole_clusters <- clusters$treat_varies == 0 && clusters$pretest_varies == 0
    few <- cells$cell[cells$clusters %in% 2:3]
    if (whole_clusters && length(few)) {
      add_issue(
        "warning", "few_clusters",
        paste0(
          "Fewer than four clusters make up these cells: ",
          paste(few, collapse = "; "),
          ". When whole clusters are randomized, Hayes and Moulton (2017, p. 128) regard four clusters per arm as an absolute minimum."
        )
      )
    }

    assignment <- function(varies, what) {
      if (varies == 0) {
        sprintf("%s is constant within every cluster (assigned to whole clusters).", what)
      } else {
        sprintf("%s varies within %d of %d clusters (assigned within clusters).",
                what, varies, clusters$n_clusters)
      }
    }
    if (clusters$n_clusters > 0) add_issue(
      "note", "clusters",
      paste(
        sprintf(
          "%d clusters; %d to %d per cell, with %d to %d participants per cluster.",
          clusters$n_clusters, min(cells$clusters), max(cells$clusters),
          min(cells$cluster_size_min, na.rm = TRUE), max(cells$cluster_size_max, na.rm = TRUE)
        ),
        assignment(clusters$treat_varies, "Treatment"),
        assignment(clusters$pretest_varies, "Pretesting")
      )
    )
  }

  finish(cells, missing)
}


.wrap_lines <- function(text, indent = 0, exdent = indent) {
  paste(strwrap(text, width = 78, indent = indent, exdent = exdent), collapse = "\n")
}

# Wraps `words` into lines shorter than 78 characters, as .wrap_lines()
# does, but keeps each element of `words` whole, spaces and all: a name
# such as "Condition | pretested" is not split across lines.
.wrap_words <- function(words, width = 78) {
  lines <- character()
  line <- ""
  for (word in words) {
    if (!nzchar(line)) {
      line <- word
    } else if (nchar(line) + 1L + nchar(word) < width) {
      line <- paste(line, word)
    } else {
      lines <- c(lines, line)
      line <- word
    }
  }
  paste(c(lines, line), collapse = "\n")
}


#' @export
print.solomon_validation <- function(x, ...) {

  cat(
    "Solomon design validation: ",
    if (isTRUE(x$valid)) "no errors found" else "errors found",
    "\n",
    if (!is.null(x$conditions)) paste0(.ngroup_design_line(x$conditions), "\n"),
    "\n",
    sep = ""
  )

  if (!is.null(x$cells)) {
    table <- x$cells[, c("group", "cell", "n", "posttest_missing",
                         "pretest_structural", "pretest_incidental",
                         "pretest_unexpected")]
    names(table) <- c("Group", "Cell", "n", "Post missing",
                      "Pre absent (design)", "Pre missing", "Pre unexpected")
    if ("clusters" %in% names(x$cells)) {
      table$Clusters <- x$cells$clusters
    }
    print(table, row.names = FALSE)
    cat("\n")
  }

  if (nrow(x$issues) == 0L) {
    cat("No issues found.\n")
  } else {
    for (severity in c("error", "warning", "note")) {
      messages <- x$issues$message[x$issues$severity == severity]
      for (message in messages) {
        cat(.wrap_lines(sprintf("[%s] %s", toupper(severity), message), exdent = 2), "\n", sep = "")
      }
    }
  }

  invisible(x)
}


#' @export
print.solomon_missing <- function(x, ...) {

  pattern_label <- switch(
    x$pattern,
    none = "no missing values",
    structural = "structural pretest absence only (expected in a Solomon design)",
    incidental = "incidental missingness only",
    mixed = "structural pretest absence and incidental missingness"
  )

  cat("Solomon missingness check\n")
  if (!is.null(x$conditions)) {
    cat(.ngroup_design_line(x$conditions), "\n", sep = "")
  }
  cat("Pattern: ", pattern_label, "\n\n", sep = "")

  table <- x$by_cell[, c("group", "cell", "n", "posttest_missing",
                         "pretest_structural", "pretest_incidental",
                         "pretest_unexpected")]
  names(table) <- c("Group", "Cell", "n", "Post missing",
                    "Pre absent (design)", "Pre missing", "Pre unexpected")
  print(table, row.names = FALSE)

  for (i in seq_len(nrow(x$guidance))) {
    g <- x$guidance[i, ]
    cat("\n", g$category, " (n = ", g$n, ")\n", sep = "")
    cat(.wrap_lines(g$interpretation, indent = 2), "\n", sep = "")
    cat(.wrap_lines(paste("Response:", g$response), indent = 2, exdent = 4), "\n", sep = "")
    if (nzchar(g$sources)) {
      cat("  Sources: ", g$sources, "\n", sep = "")
    }
  }

  # The diagnostics of missing posttests for the pretest effects (issue
  # #135); results made by earlier versions have none.
  lines <- .missing_diagnostic_lines(x)
  if (length(lines)) cat("\n", paste(lines, collapse = "\n"), "\n", sep = "")

  invisible(x)
}
