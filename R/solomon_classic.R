# The Solomon contrast that each historical test estimates, under the labels
# of every effects table (issue #110). Tests B, E, F, and G estimate the
# treatment effect among pretested participants, each in its own way, and
# Tests C and H the effect among unpretested participants, so the letter in
# `test` identifies a row.
.classic_test_contrasts <- c(
  A = "Pretest x Treatment",
  B = "Treatment | pretested",
  C = "Treatment | unpretested",
  D = "ATE (avg over pretest)",
  E = "Treatment | pretested",
  F = "Treatment | pretested",
  G = "Treatment | pretested",
  H = "Treatment | unpretested"
)

# Internal helper: test a linear contrast from an lm object. `test` is the
# letter of a historical test; the pretest main effect, which is not one of
# them, has `test = ""` and its `contrast` label, as in
# solomon_from_summary().
.classic_contrast <- function(fit, L, test, contrast = .classic_test_contrasts[[test]]) {

  b <- stats::coef(fit)
  V <- stats::vcov(fit)

  L_full <- stats::setNames(
    numeric(length(b)),
    names(b)
  )

  common <- intersect(names(L), names(b))
  L_full[common] <- L[common]

  estimate <- sum(L_full * b)

  variance <- as.numeric(
    t(L_full) %*% V %*% L_full
  )

  se <- sqrt(variance)
  statistic <- estimate / se
  df <- stats::df.residual(fit)

  p <- 2 * stats::pt(
    -abs(statistic),
    df = df
  )

  data.frame(
    test = test,
    contrast = contrast,
    estimate = estimate,
    std.error = se,
    statistic = statistic,
    df = df,
    p.value = p,
    F = statistic^2,
    row.names = NULL,
    stringsAsFactors = FALSE
  )
}


# Internal helper: directional one-tailed p-value from a t statistic
.classic_one_tailed_p <- function(statistic, df, direction) {

  if (direction == "greater") {
    stats::pt(
      statistic,
      df = df,
      lower.tail = FALSE
    )
  } else {
    stats::pt(
      statistic,
      df = df,
      lower.tail = TRUE
    )
  }
}


# Internal helper: Walton Braver & Braver Stouffer combination
.classic_stouffer_pair <- function(pre_result,
                                   unpre_result,
                                   direction,
                                   source) {

  p_pre <- .classic_one_tailed_p(
    pre_result$statistic,
    pre_result$df,
    direction
  )

  p_un <- .classic_one_tailed_p(
    unpre_result$statistic,
    unpre_result$df,
    direction
  )

  # Keep qnorm() away from exact 0 and 1.
  eps <- .Machine$double.eps

  p_one <- pmin(
    pmax(c(p_pre, p_un), eps),
    1 - eps
  )

  combined <- stouffer_solomon(p_one)

  data.frame(
    test = "I",
    procedure = "Walton Braver & Braver (1988)",
    source = source,
    z = combined$z_meta,
    p.value = combined$p_meta_two_tailed,
    p_one_tailed = combined$p_meta_one_tailed,
    p_pretested_one_tailed = p_one[1],
    p_unpretested_one_tailed = p_one[2],
    row.names = NULL
  )
}


# Historical decision pathway from the p-values of Tests A-I (`S` is the
# selected pretested-groups test, E, F, or G).
#
# 1988: Walton Braver and Braver (1988, pp. 151-153). A significant Test A
# leads to Tests B and C and ends the sequence; otherwise testing stops at
# the first significant test among D, the selected test, and H, and Test I
# is reached only when all of them are nonsignificant.
# 1990: Braver and Walton Braver (1990, p. 322). As 1988 through Test D;
# once Tests A and D are nonsignificant, every test through Test I is run
# and Test I is regarded as the most definitive.
# 1995: Walton Braver and Braver (1995, as cited in Sawilowsky, 1996, p. 2)
# removed Test D. The remaining tests follow the 1988 rule, each reached only
# if the ones before it are nonsignificant, as in Sawilowsky's (1996)
# simulation of the revised sequence.
#
# `alpha` is one level for every test, or a named vector of levels for A, B,
# C, D, S, H, and I (see .classic_alpha_levels()).
.classic_path <- function(p, alpha, flow, selected, combine_with_stouffer) {
  if (is.null(names(alpha))) {
    alpha <- stats::setNames(rep(alpha, 7L), c("A", "B", "C", "D", "S", "H", "I"))
  }
  sig <- stats::setNames(p < alpha[names(p)], names(p))

  if (sig[["A"]]) {
    conclusion <- if (sig[["B"]] && sig[["C"]]) {
      paste(
        "Historical pathway: evidence of pretest sensitization;",
        "the treatment effect is detected in both pretested and",
        "unpretested groups but differs by pretesting condition."
      )
    } else if (sig[["B"]]) {
      paste(
        "Historical pathway: evidence of pretest sensitization;",
        "the treatment effect is detected only among pretested groups."
      )
    } else if (sig[["C"]]) {
      paste(
        "Historical pathway: evidence of pretest sensitization;",
        "the treatment effect is detected only among unpretested groups."
      )
    } else {
      paste(
        "Historical pathway: the Pretest x Treatment interaction is",
        "significant, but neither simple treatment effect reaches alpha."
      )
    }
    return(list(path = c("A", "B", "C"), conclusion = conclusion))
  }

  without_d <- flow == "1995"
  first <- if (without_d) "A" else c("A", "D")
  lead <- if (without_d) {
    "Historical pathway (1995 revision, without Test D):"
  } else {
    "Historical pathway:"
  }

  if (!without_d && sig[["D"]]) {
    return(list(
      path = c("A", "D"),
      conclusion = paste(
        "Historical pathway: no evidence of pretest sensitization",
        "and the treatment main effect is significant."
      )
    ))
  }

  if (flow == "1990") {
    return(list(
      path = c("A", "D", selected, "H", "I"),
      conclusion = paste0(
        "Historical pathway (1990 amendment): Tests A and D are ",
        "nonsignificant, so every test through Test I is run and Test I ",
        "is regarded as the most definitive. ",
        if (sig[["I"]]) {
          "Test I produces a significant Stouffer combination"
        } else {
          "Test I does not reach the specified alpha level"
        },
        sprintf(
          " (Test %s p = %.3f, Test H p = %.3f, Test I p = %.3f). ",
          selected, p[["S"]], p[["H"]], p[["I"]]
        ),
        "Interpret this in light of later Type I error critiques."
      )
    ))
  }

  if (sig[["S"]]) {
    return(list(
      path = c(first, selected),
      conclusion = paste(
        lead,
        "no evidence of pretest sensitization;",
        paste0("Test ", selected),
        "detects a treatment effect in the pretested groups."
      )
    ))
  }

  if (sig[["H"]]) {
    return(list(
      path = c(first, selected, "H"),
      conclusion = paste(
        lead,
        "no evidence of pretest sensitization;",
        "Test H detects a treatment effect in the unpretested groups."
      )
    ))
  }

  if (!isTRUE(combine_with_stouffer)) {
    return(list(
      path = c(first, selected, "H"),
      conclusion = paste(
        lead,
        paste0("Tests ", paste(first, collapse = ", "), ","),
        selected,
        "and H are nonsignificant; Test I was not requested."
      )
    ))
  }

  list(
    path = c(first, selected, "H", "I"),
    conclusion = if (sig[["I"]]) {
      paste(
        lead,
        "Test I produces a significant",
        "Stouffer combination. This result is retained for",
        "historical replication and should be interpreted in",
        "light of later Type I error critiques."
      )
    } else {
      paste(
        lead,
        "no treatment test in the selected",
        "A-I sequence reaches the specified alpha level."
      )
    }
  )
}


# Test-wise significance levels for the historical sequence. With an
# allocation, the levels are those Sawilowsky (1996, Table 4) obtained by
# Monte Carlo for Tests A, E, H, and I (the 1995 sequence, nominal alpha =
# .05) under Bradley's (1968, as cited in Sawilowsky, 1996) conservative and
# liberal robustness criteria. Tests B and C, reached only after a
# significant Test A, are not part of that allocation and keep `alpha`.
.classic_alpha_levels <- function(alpha, allocation) {
  levels <- stats::setNames(rep(alpha, 7L), c("A", "B", "C", "D", "S", "H", "I"))
  published <- switch(
    allocation,
    none = NULL,
    method1_conservative = c(A = 0.02, S = 0.02, H = 0.02, I = 0.02),
    method1_liberal = c(A = 0.0275, S = 0.0275, H = 0.0275, I = 0.0275),
    method2_conservative = c(A = 0.05, S = 0.005, H = 0.005, I = 0.005),
    method2_liberal = c(A = 0.05, S = 0.02, H = 0.02, I = 0.02)
  )
  levels[names(published)] <- published
  levels
}


#' Historical Solomon Four-Group Analysis
#'
#' `r lifecycle::badge("stable")`
#' Implements the historical Test A-I framework associated with analysis of
#' the Solomon four-group design. All tests are calculated when possible,
#' while the historical decision pathway is stored separately.
#'
#' The historical sequence includes the four-group posttest factorial model,
#' simple treatment effects, ANCOVA, gain-score analysis, the equivalent
#' two-wave repeated-measures interaction, the posttest-only comparison, and
#' the optional Stouffer meta-analytic combination.
#'
#' Test I, the Walton Braver & Braver (1988) Stouffer meta-analytic combination, is
#' included for historical replication and teaching. It converts the
#' one-tailed p-values of the pretested-groups test and Test H, in the
#' direction of `stouffer_direction`, to z and combines them (p. 152). The
#' combined z is judged by its two-tailed p-value, as in their worked example
#' (p. 153: z = 2.05, p = .040); the one-tailed value is kept as
#' `p_one_tailed`. Later work (see
#' Sawilowsky et al., 1994) raised concerns about experiment-wise Type I
#' error when the procedure is used conditionally. Its presence in this function should not be interpreted
#' as a general contemporary recommendation.
#'
#' **Missing pretests** (issue #142). Tests A-D, the pretest main effect,
#' and the analysis of variance use the posttests of the four groups only,
#' so a pretested participant with a posttest but no pretest enters them.
#' Test H uses the unpretested groups only, so that participant is not in
#' it. Tests E, F, and G use the pretested participants with both scores,
#' and leave that participant out, as [fit_solomon_glm()] does with
#' `missing_pretest = "drop"`; so does Test I, which combines one of them
#' with Test H. The `history` comparisons use every observed pretest,
#' including those of pretested participants without a posttest.
#'
#' @param y_post Numeric posttest scores.
#' @param treat Treatment indicator coded 0 = control and 1 = treatment.
#'   Designs with several treatments are not supported; see
#'   [fit_solomon_glm()].
#' @param pretested Pretest indicator coded 0 = unpretested and 1 = pretested.
#' @param y_pre Numeric pretest scores. Values should be missing for
#'   participants assigned to the unpretested groups.
#' @param alpha Significance level used to reconstruct the historical decision
#'   pathway. Default is 0.05.
#' @param pretested_test Which historical pretested-group analysis should be
#'   followed in the decision pathway: \code{"ancova"}, \code{"gain"}, or
#'   \code{"repeated"}. All three are still calculated and returned.
#' @param stouffer Logical. If \code{TRUE}, include Test I, the
#'   Walton Braver & Braver (1988) Stouffer combination, in the decision pathway when earlier treatment tests are
#'   nonsignificant.
#' @param stouffer_direction Direction of the historical one-tailed treatment
#'   hypothesis used for Test I: \code{"greater"} or \code{"less"}.
#'
#' @param conf_level Confidence level for intervals. Default is 0.95.
#' @param flow Which published version of the decision sequence to follow.
#'   `"1988"` (the default) is the original sequence of Walton Braver and
#'   Braver (1988, pp. 151--153): testing stops at the first significant test
#'   among D, the selected pretested-groups test (E, F, or G), and H, and
#'   Test I is reached only when all are nonsignificant. `"1990"` is the
#'   authors' amendment (Braver & Walton Braver, 1990, p. 322): once Tests A
#'   and D are nonsignificant, every test through Test I is run and Test I is
#'   regarded as the most definitive. `"1995"` is the authors' later
#'   revision, which removed Test D (Walton Braver & Braver, 1995, as cited in
#'   Sawilowsky, 1996, p. 2); the revision itself is unpublished. The
#'   remaining tests follow the 1988 rule, each reached only if the
#'   ones before it are nonsignificant, as in Sawilowsky's (1996) simulation
#'   of the revised sequence. Only the `path` and `conclusion` differ; every
#'   test is always calculated.
#' @param alpha_allocation Test-wise significance levels for the historical
#'   sequence. `"none"` (the default) uses `alpha` for every test. The other
#'   options are the two Bonferroni-type allocations of Sawilowsky (1996,
#'   Table 4), which he calibrated by Monte Carlo so that the experiment-wise
#'   Type I error of the 1995 sequence stays within Bradley's (1968, as cited
#'   in Sawilowsky, 1996) conservative (`"_conservative"`) or liberal
#'   (`"_liberal"`) robustness limit for a nominal alpha of .05:
#'   - `"method1_conservative"` and `"method1_liberal"`: Tests A, E, H, and I
#'     each at .020 or .0275;
#'   - `"method2_conservative"` and `"method2_liberal"`: Test A at .05, as a
#'     preliminary test, and Tests E, H, and I each at .005 or .020.
#'
#'   An allocation requires `flow = "1995"`, `alpha = 0.05`, `pretested_test =
#'   "ancova"`, and `stouffer = TRUE`, the conditions for which
#'   the levels were obtained. Tests B and C, reached only after a
#'   significant Test A, are outside the allocation and keep `alpha`; that
#'   choice is solomonR's.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @param combine_with_stouffer `r lifecycle::badge("deprecated")` Use
#'   `stouffer`.
#'
#' @section Error rates and the published replication:
#' The package's replication of the published Type I error rates (issue
#' #51; normal data, 30 per group, 20,000 datasets per condition) found:
#'
#' - **Tests A to H** reached and rejected at the rates Sawilowsky et al.
#'   (1994, Table 2) and Sawilowsky (1996, Table 1) report.
#' - **Test I** rejected far more often than published. With its two-tailed
#'   criterion, the experiment-wise error rates were .137 for the 1988
#'   sequence and .135 for the 1995 sequence, against the published .137 and
#'   .125. A post hoc investigation reproduced the published Test I rates
#'   only when the two-sided p-values of Tests E and H were converted to z as
#'   if one-tailed, a reading that differs from Walton Braver and Braver's
#'   (1988, p. 152) definition.
#' - **The alpha allocations**, with Test I as defined here, gave
#'   experiment-wise error rates of .058, .079, .056, and .081 for
#'   `"method1_conservative"`, `"method1_liberal"`, `"method2_conservative"`,
#'   and `"method2_liberal"`, against Sawilowsky's .054, .072, .057, and .076.
#'   All four exceed their limits of .055 and .075.
#'
#' Until this version, Test I was judged by the one-tailed p of the combined
#' z. It now follows Walton Braver and Braver's worked example (p. 153),
#' which reports the two-tailed p.
#'
#' See the article "Historical Tests: Replicating the Published Error Rates".
#'
#' @section History and maturation:
#' The `history` component compares the unpretested control posttest (O6)
#' with the pretests of the pretested groups (O1 and O3) by independent-samples
#' t tests, as Mai et al. (2020, p. 8) report. Neither group had received the
#' treatment when these scores were measured, so a difference estimates the
#' combined effect of history and maturation between the two occasions
#' (Campbell & Stanley, 1963/1966, p. 25), provided assignment was random and
#' the measure is comparable at both occasions. Solomon (1949, pp. 146–148)
#' introduced the fourth group for this purpose, attributing its change from
#' the pretest to outside events and the passage of time, and Campbell (1957,
#' p. 303) first proposed the t test, together with the 2 x 2 analysis of
#' variance of the posttests that Tests A–D carry out. It is reported as a
#' historical check, not a test of the treatment.
#'
#' @section Confidence intervals:
#' Tests A-H are t tests (equivalently, F tests with one numerator degree of
#' freedom) with residual degrees of freedom, and each result carries the
#' matching confidence interval (`conf.low`, `conf.high`). Test I combines
#' p-values and has no interval. The Groups 3-4 standardized mean difference
#' (`g_post`) reports Hedges' g with a noncentral t interval for the
#' population standardized mean difference (Cumming & Finch, 2001; Kelley,
#' 2007).
#'
#' @section Analysis of variance:
#' The `anova` element is the two-by-two analysis of variance of the
#' posttest, Treatment by Pretest, with Type III sums of squares, in the
#' format of [solomon_from_summary()]. Each effect has one degree of freedom
#' and is a contrast of the unweighted cell means, so its F is the square of
#' a t in `effects`: `Treatment` is Test D, `Pretest x Treatment` is Test A,
#' and `Pretest` is the pretest main effect. The table equals the `anova`
#' table that [solomon_from_summary()] gives for the cell sizes, means, and
#' standard deviations of the posttest.
#'
#' Until solomonR 1.0.0 the element was `aov`, the table of [stats::aov()],
#' whose sums of squares are sequential: treatment ignoring pretesting, then
#' pretesting adjusted for treatment, then the interaction. With unequal
#' cell sizes its treatment row was not Test D and its pretest row was not
#' the pretest main effect; only its interaction row agreed with Test A.
#' `$aov` now returns `anova`, with a deprecation warning; `[["aov"]]` is
#' `NULL`. A fit saved by an earlier version has no `anova` table and should
#' be refitted.
#'
#' @return An object of class \code{solomon_classic}, a list with:
#'   \itemize{
#'     \item `tests`: Tests A-I, each with its `label` and `result`. The
#'       result of each of Tests A-H is its row of `effects`, and each holds
#'       its `model`. Test I holds the Stouffer combination, with every
#'       variant in `all`.
#'     \item `path`, `path_string`, and `conclusion`: the historical decision
#'       sequence for the observed data under the chosen `flow`.
#'     \item `effects`: Tests A-H, then the pretest main effect, one row
#'       each, in the columns `test` (the letter; empty for the pretest main
#'       effect), `contrast`, `estimate`, `std.error`, `statistic` (t), `df`,
#'       `p.value`, `conf.low`, and `conf.high`, followed by `F` (the square
#'       of t). `contrast` has the labels of [fit_solomon_glm()]:
#'       `Pretest x Treatment` (Test A), `Treatment | pretested` (Tests B, E,
#'       F, and G), `Treatment | unpretested` (Tests C and H),
#'       `ATE (avg over pretest)` (Test D), and `Pretest main effect`.
#'     \item `anova`: the two-by-two analysis of variance of the posttest
#'       with Type III sums of squares, in the columns `source` (`Treatment`,
#'       `Pretest`, `Pretest x Treatment`, and `Error`), `sumsq`, `df`,
#'       `meansq`, `F`, and `p.value`; see "Analysis of variance".
#'     \item `pretest_main`: the row of the pretest main effect.
#'     \item `history`: the history/maturation comparisons, in the columns
#'       `comparison`, `estimate`, `statistic`, `df`, `p.value`, `conf.low`,
#'       and `conf.high`.
#'     \item `conf_level`: the confidence level of the intervals.
#'     \item `settings`: the options used.
#'     \item `g_post`: Hedges' g for Groups 3 and 4, with its interval.
#'     \item `n_missing_assignment`: the number of participants left out because
#'       `treat`, `pretested`, or both are missing, named as in
#'       [fit_solomon_glm()]. The function gives the classed warning
#'       `solomonR_missing_assignment_warning` when there are any.
#'     \item `ancova`, `t_unpretested`, and `stouffer`: legacy elements, kept
#'       for existing code and not part of the stable interface. `tests`
#'       holds the same analyses as Tests E, H, and I.
#'   }
#'
#'   The `effects` table, `conf_level`, and [`tidy()`][solomon_output],
#'   which returns the table, are the stable interface of the result; see
#'   [solomon_output].
#'
#' @references
#' Braver, S. L., & Walton Braver, M. C. (1990). Meta-analysis for Solomon
#' four-group designs reconsidered: A reply to Sawilowsky and Markman.
#' *Perceptual and Motor Skills, 71*(1), 321–322.
#' https://doi.org/10.2466/pms.1990.71.1.321
#'
#' Campbell, D. T. (1957). Factors relevant to the validity of experiments in
#' social settings. *Psychological Bulletin, 54*(4), 297–312.
#' https://doi.org/10.1037/h0040950
#'
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Cumming, G., & Finch, S. (2001). A primer on the understanding, use, and
#' calculation of confidence intervals that are based on central and noncentral
#' distributions. *Educational and Psychological Measurement, 61*(4), 532–574.
#' https://doi.org/10.1177/00131640121971374
#'
#' Huck, S. W., & Sandler, H. M. (1973). A note on the Solomon 4-group design:
#' Appropriate statistical analyses. *The Journal of Experimental Education,
#' 42*(2), 54–55. https://doi.org/10.1080/00220973.1973.11011460
#'
#' Kelley, K. (2007). Confidence intervals for standardized effect sizes:
#' Theory, application, and implementation. *Journal of Statistical Software,
#' 20*(8), 1–24. https://doi.org/10.18637/jss.v020.i08
#'
#' Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness of
#' transfer interventions using Solomon four-group designs. *Education
#' Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092
#'
#' Sawilowsky, S. S. (1996, June 23). *Controlling experiment-wise Type I error
#' of meta-analysis in the Solomon four-group design* \[Paper presentation\].
#' First International Conference on Multiple Comparisons, Tel Aviv, Israel.
#' <https://digitalcommons.wayne.edu/coe_tbf/29/>
#'
#' Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
#' Meta-analysis and the Solomon four-group design. *The Journal of Experimental
#' Education, 62*(4), 361–376. https://doi.org/10.1080/00220973.1994.9944140
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Van Breukelen, G. J. P. (2006). ANCOVA versus change from baseline had more
#' power in randomized studies and more bias in nonrandomized studies. *Journal
#' of Clinical Epidemiology, 59*(9), 920–925.
#' https://doi.org/10.1016/j.jclinepi.2006.02.007
#'
#' Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of the
#' Solomon four-group design: A meta-analytic approach. *Psychological Bulletin,
#' 104*(1), 150–154. https://doi.org/10.1037/0033-2909.104.1.150
#'
#' @examples
#' classic <- with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre))
#' classic
#'
#' # The 1995 revision of the sequence, without Test D (Sawilowsky, 1996).
#' with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre, flow = "1995"))
#' @export
fit_solomon_classic <- function(
    y_post,
    treat,
    pretested,
    y_pre,
    alpha = 0.05,
    pretested_test = c("ancova", "gain", "repeated"),
    stouffer = TRUE,
    stouffer_direction = c("greater", "less"),
    conf_level = 0.95,
    flow = c("1988", "1990", "1995"),
    alpha_allocation = c("none", "method1_conservative", "method1_liberal",
                         "method2_conservative", "method2_liberal"),
    data = NULL,
    combine_with_stouffer = deprecated()
) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre"),
    environment(), parent.frame()
  )
  .stop_ngroup_unsupported(treat, "fit_solomon_classic")
  if (lifecycle::is_present(combine_with_stouffer)) {
    .renamed_arg(!missing(stouffer), "combine_with_stouffer", "stouffer",
                 "fit_solomon_classic")
    stouffer <- combine_with_stouffer
  }
  combine_with_stouffer <- stouffer

  pretested_test <- match.arg(pretested_test)
  stouffer_direction <- match.arg(stouffer_direction)
  flow <- match.arg(flow)
  alpha_allocation <- match.arg(alpha_allocation)
  .check_conf_level(conf_level)

  if (alpha_allocation != "none") {
    if (flow != "1995" || !isTRUE(all.equal(alpha, 0.05)) ||
        pretested_test != "ancova" || !isTRUE(combine_with_stouffer)) {
      stop(
        "Sawilowsky's (1996) alpha allocations were obtained for the 1995 ",
        "sequence of Tests A, E, H, and I at a nominal alpha of .05; use ",
        "flow = \"1995\", alpha = 0.05, pretested_test = \"ancova\", and ",
        "stouffer = TRUE.",
        call. = FALSE
      )
    }
  }
  alpha_levels <- .classic_alpha_levels(alpha, alpha_allocation)

  if (flow == "1990" && !isTRUE(combine_with_stouffer)) {
    stop(
      "flow = \"1990\" always completes the sequence with Test I ",
      "(Braver & Walton Braver, 1990); use stouffer = TRUE.",
      call. = FALSE
    )
  }

  if (length(y_post) != length(treat) ||
      length(y_post) != length(pretested) ||
      length(y_post) != length(y_pre)) {
    stop("y_post, treat, pretested, and y_pre must have equal lengths.")
  }

  treat <- as.integer(treat)
  pretested <- as.integer(pretested)

  if (any(!stats::na.omit(treat) %in% c(0L, 1L))) {
    stop("treat must be coded 0/1.")
  }

  if (any(!stats::na.omit(pretested) %in% c(0L, 1L))) {
    stop("pretested must be coded 0/1.")
  }

  # The participants in no group, whom every test leaves out (issue #213).
  missing_assignment <- .missing_assignment(treat, pretested)

  df <- data.frame(
    y_post = y_post,
    treat = treat,
    pretested = pretested,
    y_pre = y_pre
  )

  # ----------------------------------------------------------
  # Tests A-D: four-group posttest model
  #
  # Numeric 0/1 coding lets the historical effects be expressed
  # directly as linear contrasts.
  # ----------------------------------------------------------

  fit_ad <- stats::lm(
    y_post ~ treat * pretested,
    data = df,
    na.action = stats::na.exclude
  )

  # Test A: Pretest x Treatment interaction
  A <- .classic_contrast(
    fit_ad,
    c("treat:pretested" = 1),
    "A"
  )

  # Test B: treatment simple effect among pretested groups
  B <- .classic_contrast(
    fit_ad,
    c(
      "treat" = 1,
      "treat:pretested" = 1
    ),
    "B"
  )

  # Test C: treatment simple effect among unpretested groups
  C <- .classic_contrast(
    fit_ad,
    c("treat" = 1),
    "C"
  )

  # Test D: equal-weighted treatment main effect across
  # pretesting conditions
  D <- .classic_contrast(
    fit_ad,
    c(
      "treat" = 1,
      "treat:pretested" = 0.5
    ),
    "D"
  )

  # Auxiliary pretesting main effect, useful for teaching but
  # not one of the historical A-I treatment tests.
  pretest_main <- .classic_contrast(
    fit_ad,
    c(
      "pretested" = 1,
      "treat:pretested" = 0.5
    ),
    "",
    "Pretest main effect"
  )

  # ----------------------------------------------------------
  # Pretested groups: Tests E, F, G
  # ----------------------------------------------------------

  idx_pre <- df$pretested %in% 1L &
    stats::complete.cases(
      df$y_post,
      df$y_pre,
      df$treat
    )

  pre_df <- df[idx_pre, , drop = FALSE]

  if (length(unique(pre_df$treat)) != 2L) {
    stop(
      "Both treatment conditions must be represented among ",
      "complete pretested cases."
    )
  }

  # Center the pretest so the ANCOVA treatment coefficient is
  # evaluated at the observed mean pretest.
  pre_df$y_pre_c <- pre_df$y_pre - mean(pre_df$y_pre)

  # Test E: ANCOVA
  fit_e <- stats::lm(
    y_post ~ treat + y_pre_c,
    data = pre_df
  )

  E <- .classic_contrast(
    fit_e,
    c("treat" = 1),
    "E"
  )

  # Test F: gain scores
  pre_df$gain <- pre_df$y_post - pre_df$y_pre

  fit_f <- stats::lm(
    gain ~ treat,
    data = pre_df
  )

  F_test <- .classic_contrast(
    fit_f,
    c("treat" = 1),
    "F"
  )

  # Test G: Treatment x Time interaction in a two-wave
  # repeated-measures model.
  #
  # With exactly two occasions, the Treatment x Time interaction
  # is algebraically equivalent to the between-group comparison of
  # gain scores. We therefore return the same inferential statistic
  # while preserving its historical interpretation.
  G <- F_test
  G$test <- "G"

  # ----------------------------------------------------------
  # Test H: treatment comparison among unpretested groups
  # ----------------------------------------------------------

  idx_un <- df$pretested %in% 0L &
    stats::complete.cases(
      df$y_post,
      df$treat
    )

  un_df <- df[idx_un, , drop = FALSE]

  if (length(unique(un_df$treat)) != 2L) {
    stop(
      "Both treatment conditions must be represented among ",
      "complete unpretested cases."
    )
  }

  # The historical independent-samples t test corresponds to the
  # treatment coefficient from this equal-variance linear model.
  fit_h <- stats::lm(
    y_post ~ treat,
    data = un_df
  )

  H <- .classic_contrast(
    fit_h,
    c("treat" = 1),
    "H"
  )

  # ----------------------------------------------------------
  # Test I: Stouffer combinations
  #
  # Calculate all three historical variants. The selected
  # pretested analysis determines the version used in `path`.
  # ----------------------------------------------------------

  I_all <- list(
    E = .classic_stouffer_pair(
      E,
      H,
      stouffer_direction,
      "E + H (ANCOVA + posttest-only)"
    ),
    F = .classic_stouffer_pair(
      F_test,
      H,
      stouffer_direction,
      "F + H (gain score + posttest-only)"
    ),
    G = .classic_stouffer_pair(
      G,
      H,
      stouffer_direction,
      "G + H (repeated measures + posttest-only)"
    )
  )

  selected_letter <- switch(
    pretested_test,
    ancova = "E",
    gain = "F",
    repeated = "G"
  )

  I_selected <- I_all[[selected_letter]]

  # ----------------------------------------------------------
  # Reconstruct the historical decision pathway
  # ----------------------------------------------------------

  pathway <- .classic_path(
    p = c(
      A = A$p.value, B = B$p.value, C = C$p.value, D = D$p.value,
      S = list(E = E, F = F_test, G = G)[[selected_letter]]$p.value,
      H = H$p.value, I = I_selected$p.value
    ),
    alpha = alpha_levels,
    flow = flow,
    selected = selected_letter,
    combine_with_stouffer = combine_with_stouffer
  )
  path <- pathway$path
  conclusion <- pathway$conclusion

  # ----------------------------------------------------------
  # Confidence intervals for Tests A-H (t with residual df)
  # ----------------------------------------------------------

  # Each result has the columns of an effects table (issue #110): `test`,
  # the columns every effects table has, and then `F`.
  with_ci <- function(res) {
    ci <- .wald_ci(res$estimate, res$std.error, res$df, conf_level)
    res$conf.low <- unname(ci[, "conf.low"])
    res$conf.high <- unname(ci[, "conf.high"])
    .effects_table(res, keys = "test")
  }

  A <- with_ci(A)
  B <- with_ci(B)
  C <- with_ci(C)
  D <- with_ci(D)
  E <- with_ci(E)
  F_test <- with_ci(F_test)
  G <- with_ci(G)
  H <- with_ci(H)
  pretest_main <- with_ci(pretest_main)

  # ----------------------------------------------------------
  # Hedges g for Groups 3 and 4
  # ----------------------------------------------------------

  x1 <- un_df$y_post[un_df$treat == 1L]
  x0 <- un_df$y_post[un_df$treat == 0L]

  g_post <- hedges_g_ci(
    mean(x1),
    mean(x0),
    stats::sd(x1),
    stats::sd(x0),
    length(x1),
    length(x0),
    conf = conf_level
  )

  # ----------------------------------------------------------
  # History/maturation check (historical)
  #
  # The unpretested control posttest (O6) is compared with the pretests
  # of the pretested groups (O1, O3) by independent-samples t tests, as
  # Mai et al. (2020, p. 8) report. Neither group received the treatment
  # before these measurements, so a difference estimates the combined
  # effect of history and maturation between the two occasions.
  # ----------------------------------------------------------

  o6 <- stats::na.omit(df$y_post[df$treat == 0L & df$pretested == 0L])
  history_row <- function(pre, label) {
    pre <- stats::na.omit(pre)
    if (length(pre) < 2L || length(o6) < 2L) return(NULL)
    tt <- stats::t.test(o6, pre, var.equal = TRUE, conf.level = conf_level)
    data.frame(
      comparison = label,
      estimate = mean(o6) - mean(pre),
      statistic = unname(tt$statistic),
      df = unname(tt$parameter),
      p.value = tt$p.value,
      conf.low = tt$conf.int[1],
      conf.high = tt$conf.int[2],
      stringsAsFactors = FALSE
    )
  }
  history <- rbind(
    history_row(df$y_pre[df$treat == 1L & df$pretested == 1L],
                "O6 - O1: control posttest vs. treated-group pretest"),
    history_row(df$y_pre[df$treat == 0L & df$pretested == 1L],
                "O6 - O3: control posttest vs. control-group pretest")
  )

  # ----------------------------------------------------------
  # The effects table and the analysis of variance (issue #110)
  # ----------------------------------------------------------

  # One row for each of Tests A-H, then the pretest main effect, under the
  # contrast labels of every other fit.
  effects <- .effects_table(
    rbind(A, B, C, D, E, F_test, G, H, pretest_main),
    keys = "test"
  )

  # The two-by-two analysis of variance of the posttest, with Type III sums
  # of squares: Test D, the pretest main effect, and Test A as F tests, in
  # the format of solomon_from_summary(). (Until 1.0.0 the `aov` element
  # held the sequential sums of squares of stats::aov(), whose treatment
  # and pretest rows are not Test D and the pretest main effect when the
  # cells are unequal.)
  anova <- .two_way_anova(
    rbind(D, pretest_main, A),
    mse = stats::sigma(fit_ad)^2,
    df_error = stats::df.residual(fit_ad)
  )

  # Legacy objects retained for existing user code; not part of the stable
  # interface.
  ancova_legacy <- .tidy_coefficients(fit_e)

  t_legacy <- .tidy_t_test(
    stats::t.test(
      y_post ~ factor(treat),
      data = un_df,
      var.equal = TRUE
    )
  )

  stouffer_legacy <- NULL

  if (isTRUE(combine_with_stouffer)) {
    stouffer_legacy <- list(
      z_meta = I_selected$z,
      p_meta_two_tailed = I_selected$p.value,
      p_meta_one_tailed = I_selected$p_one_tailed
    )
  }

  tests <- list(
    A = list(
      label = "Pretest x Treatment interaction",
      result = A,
      model = fit_ad
    ),
    B = list(
      label = "Treatment effect among pretested groups",
      result = B,
      model = fit_ad
    ),
    C = list(
      label = "Treatment effect among unpretested groups",
      result = C,
      model = fit_ad
    ),
    D = list(
      label = "Treatment main effect",
      result = D,
      model = fit_ad
    ),
    E = list(
      label = "ANCOVA treatment effect",
      result = E,
      model = fit_e
    ),
    F = list(
      label = "Gain-score treatment effect",
      result = F_test,
      model = fit_f
    ),
    G = list(
      label = "Repeated-measures Treatment x Time interaction",
      result = G,
      model = fit_f,
      note = "Equivalent to Test F for exactly two measurement occasions."
    ),
    H = list(
      label = "Posttest-only treatment effect",
      result = H,
      model = fit_h
    ),
    I = list(
      label = "Walton Braver & Braver (1988) Stouffer combination",
      result = I_selected,
      all = I_all
    )
  )

  structure(
    list(
      tests = tests,
      path = path,
      path_string = paste(path, collapse = " -> "),
      conclusion = conclusion,
      effects = effects,
      anova = anova,
      pretest_main = pretest_main,
      history = history,
      # At the top level, as in every other fit (issue #110), and in
      # `settings`, where it was before.
      conf_level = conf_level,
      settings = list(
        alpha = alpha,
        pretested_test = pretested_test,
        selected_test = selected_letter,
        combine_with_stouffer = combine_with_stouffer,
        stouffer_direction = stouffer_direction,
        conf_level = conf_level,
        flow = flow,
        alpha_allocation = alpha_allocation,
        alpha_levels = alpha_levels
      ),
      g_post = g_post,
      n_missing_assignment = missing_assignment,

      # Legacy fields
      ancova = ancova_legacy,
      t_unpretested = t_legacy,
      stouffer = stouffer_legacy
    ),
    class = "solomon_classic"
  )
}

# `anova` replaced `aov` in 1.0.0 (issue #110); `$` still accepts the former
# name, with a deprecation warning, and gives the new table. A fit made by
# an earlier version holds the sequential table, which is not the new one,
# so `$anova` and `$aov` are NULL for it.
#' @export
`$.solomon_classic` <- function(x, name) {
  .renamed_element(
    x, name, c(aov = "anova"), "fit_solomon_classic",
    details = paste(
      "`anova` has Type III sums of squares, consistent with Tests A and D",
      "and the pretest main effect, in the columns `source`, `sumsq`, `df`,",
      "`meansq`, `F`, and `p.value`; `aov` had the sequential sums of squares",
      "of stats::aov()."
    ),
    stored = FALSE
  )
}
