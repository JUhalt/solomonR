# Longitudinal Solomon designs: a mixed model for repeated measures
# (issue #57).

.mmrm_fallbacks <- c(toeph = "heterogeneous Toeplitz", ar1h = "heterogeneous AR(1)",
                     csh = "heterogeneous compound symmetry")

# Whether mmrm is installed, at the version DESCRIPTION suggests or later.
# The rows of the contrasts are coded with mmrm::component(fit, "contrasts")
# (issue #172), which mmrm added in version 0.3.13 (its R/component.R).
.mmrm_available <- function(minimum = "0.3.13") {
  requireNamespace("mmrm", quietly = TRUE) &&
    package_version(getNamespaceVersion("mmrm")) >= minimum
}

# Fit the MMRM to the observed rows and estimate the Solomon contrasts at
# each occasion. `grouped` estimates the covariance separately for pretested
# and unpretested participants. Used by fit_solomon_mmrm() and by the
# validation study.
#
# `center`, when given, holds the variance of the estimated mean pretest at
# which the pretest is centered and its degrees of freedom (issue #104). The
# pretest effects at an occasion move by that occasion's pretest slope for
# each unit the mean moves, so they gain slope^2 times that variance, with
# Welch-Satterthwaite degrees of freedom; under the model the mean is
# independent of the regression estimates. For the "observed" center the
# mean is taken over every pretested participant with a pretest, some of
# whom may have no posttest and so are not in `observed` (issue #135). No
# covariance is added there either: a participant's estimating function for
# the fixed effects is the score of the observed-data likelihood, whose
# expectation given the pretest is zero when the model holds and the
# posttests are missing at random, so it is uncorrelated with the pretest.
#
# `other`, when given, holds the other center (issue #135): `shift`, its
# distance from the center used, and `center`, its variance and degrees of
# freedom. The pretest effects at that center are computed without a refit,
# with the pretested cells at pre_obs = shift; the result then has them in
# `other`. `slopes` holds the pretest slope at each occasion, named by
# occasion (NULL without a pretest).
#
# `structures` and `vcov` serve the confirmatory study of issue #57 (third
# amendment, methods M9 and M11). fit_solomon_mmrm() never passes them, and
# their defaults give the fit that ?fit_solomon_mmrm describes; a test
# compares that fit with this function as it was before they were added.
# - `structures`: NULL, or names of .mmrm_fallbacks. Only the named
#   structures are then fitted, without the unstructured model, and the
#   converged one with the smallest AIC is kept, as when the unstructured
#   model fails. They are fitted in the order of .mmrm_fallbacks, so the
#   result does not depend on the order in which they are named.
# - `vcov`: NULL, or "Empirical-Jackknife": mmrm's jackknife covariance of
#   the estimates (its "leave-one-cluster-out" method, CR3). It needs
#   `df = "satterthwaite"`: mmrm does not combine it with Kenward-Roger
#   degrees of freedom.
.mmrm_fit_contrasts <- function(observed, occasions, pre, grouped, df, conf_level,
                                center = NULL, other = NULL, structures = NULL,
                                vcov = NULL) {
  if (!is.null(structures) &&
      (!is.character(structures) || !length(structures) || anyNA(structures) ||
         anyDuplicated(structures) || !all(structures %in% names(.mmrm_fallbacks)))) {
    stop("`structures` must be NULL or name fallback structures, each once: ",
         paste(names(.mmrm_fallbacks), collapse = ", "), ".", call. = FALSE)
  }
  if (!is.null(vcov)) {
    if (!identical(vcov, "Empirical-Jackknife")) {
      stop("`vcov` must be NULL or \"Empirical-Jackknife\".", call. = FALSE)
    }
    if (df != "satterthwaite") {
      stop("`vcov = \"Empirical-Jackknife\"` needs `df = \"satterthwaite\"`.", call. = FALSE)
    }
  }
  # mmrm drops an occasion at which no analyzed participant has a posttest,
  # so the model has no coefficients for it, and the contrasts of the fitted
  # model do not cover it (issue #172). Stop before fitting, naming the
  # occasion.
  empty <- setdiff(occasions, as.character(observed$occ))
  if (length(empty)) {
    stop("A Solomon contrast cannot be estimated because no analyzed participant has a ",
         "posttest at these occasions: ", paste(empty, collapse = ", "), ". Remove their ",
         "rows, or check that every group is observed at every occasion.", call. = FALSE)
  }
  fixed <- if (pre) "y ~ occ * treat * pretested + occ:pre_obs" else "y ~ occ * treat * pretested"
  method <- if (df == "kenward-roger") "Kenward-Roger" else "Satterthwaite"
  fit_one <- function(type) {
    f <- stats::as.formula(sprintf("%s + %s(occ | %sid)", fixed, type,
                                   if (grouped) "pgrp / " else ""))
    # Kenward-Roger in its "linear" computation, which leaves out the
    # second-derivative term of the adjustment. With the unstructured matrix
    # that reproduces SAS PROC MIXED; with a fallback structure it is the
    # first-order form of the adjustment. See ?fit_solomon_mmrm.
    fit <- tryCatch(
      if (df == "kenward-roger") {
        mmrm::mmrm(f, data = observed, reml = TRUE, method = method,
                   vcov = "Kenward-Roger-Linear")
      } else if (is.null(vcov)) {
        mmrm::mmrm(f, data = observed, reml = TRUE, method = method)
      } else {
        mmrm::mmrm(f, data = observed, reml = TRUE, method = method, vcov = vcov)
      },
      error = function(e) NULL
    )
    if (!is.null(fit) && !identical(as.integer(mmrm::component(fit, "convergence")), 0L)) fit <- NULL
    fit
  }

  # The fallback structures fitted when the unstructured model is not used:
  # all of them by default, or those named in `structures`.
  fallbacks <- .mmrm_fallbacks
  if (!is.null(structures)) fallbacks <- fallbacks[names(fallbacks) %in% structures]
  structure_used <- "unstructured"
  fit <- if (is.null(structures)) fit_one("us")
  if (is.null(fit)) {
    # Mallinckrodt et al. (2008, p. 312): if the unstructured model does not
    # converge, fit the listed alternatives and keep the converged one with
    # the smallest AIC.
    fits <- lapply(names(fallbacks), fit_one)
    ok <- !vapply(fits, is.null, logical(1))
    if (!any(ok)) {
      if (!is.null(structures)) {
        stop("The model did not converge with any of these structures: ",
             paste(fallbacks, collapse = ", "), ".", call. = FALSE)
      }
      stop("The model did not converge with an unstructured covariance or any of the ",
           "fallback structures (", paste(.mmrm_fallbacks, collapse = ", "), ").", call. = FALSE)
    }
    aic <- vapply(fits[ok], stats::AIC, numeric(1))
    best <- which(ok)[which.min(aic)]
    fit <- fits[[best]]
    structure_used <- unname(fallbacks[best])
  }

  beta <- mmrm::component(fit, "beta_est")
  tt <- stats::delete.response(stats::terms(stats::as.formula(fixed)))
  # The rows are coded with the contrasts of the fitted model, so that each
  # is matched to coefficients of the same coding (issue #172).
  contrasts <- mmrm::component(fit, "contrasts")
  point <- function(t, tr, pr, pre_obs = 0) {
    nd <- data.frame(occ = factor(occasions[t], levels = occasions), treat = tr, pretested = pr,
                     pre_obs = pre_obs)
    stats::model.matrix(tt, nd, contrasts.arg = contrasts)[1, ]
  }
  weights <- function(v) {
    missing_terms <- setdiff(names(v)[abs(v) > 0], names(beta))
    if (length(missing_terms)) {
      stop("A Solomon contrast cannot be estimated because these terms are not estimable: ",
           paste(missing_terms, collapse = ", "), ". Check that every group is observed at ",
           "every occasion.", call. = FALSE)
    }
    out <- stats::setNames(numeric(length(beta)), names(beta))
    out[intersect(names(v), names(beta))] <- v[intersect(names(v), names(beta))]
    out
  }
  # `slope`: the pretest slope at the occasion of a pretest effect, which
  # adds the variance of the estimated center `terms`.
  one <- function(L, occasion, contrast, slope = 0, terms = center) {
    r <- mmrm::df_1d(fit, weights(L))
    est <- r$est
    se <- r$se
    dfc <- r$df
    stat <- r$t_stat
    p <- r$p_val
    if (!is.null(terms) && slope != 0) {
      v_center <- slope^2 * terms$variance
      dfc <- .welch_df(c(se^2, v_center), c(dfc, terms$df))
      se <- sqrt(se^2 + v_center)
      stat <- est / se
      p <- 2 * stats::pt(-abs(stat), dfc)
    }
    crit <- stats::qt(1 - (1 - conf_level) / 2, dfc)
    data.frame(occasion = occasion, contrast = contrast, estimate = est, std.error = se,
               statistic = stat, df = dfc, p.value = p,
               conf.low = est - crit * se, conf.high = est + crit * se,
               stringsAsFactors = FALSE)
  }
  sens <- list()
  rows <- list()
  other_rows <- list()
  slopes <- stats::setNames(numeric(length(occasions)), occasions)
  for (t in seq_along(occasions)) {
    pre_t <- point(t, 1, 1) - point(t, 0, 1)
    un_t <- point(t, 1, 0) - point(t, 0, 0)
    sens[[t]] <- pre_t - un_t
    # The pretest effects (issue #104): pretested minus unpretested
    # participants, with the pretest at pre_obs = 0, its center; `slope` is
    # the pretest slope at this occasion.
    control_t <- point(t, 0, 1) - point(t, 0, 0)
    treated_t <- point(t, 1, 1) - point(t, 1, 0)
    slope <- if (pre) sum(weights(point(t, 0, 1, pre_obs = 1) - point(t, 0, 1)) * beta) else 0
    slopes[t] <- slope
    rows <- c(rows, list(
      one((pre_t + un_t) / 2, occasions[t], "ATE (avg over pretest)"),
      one(sens[[t]], occasions[t], "Pretest x Treatment"),
      one(pre_t, occasions[t], "Treatment | pretested"),
      one(un_t, occasions[t], "Treatment | unpretested"),
      one(control_t, occasions[t], "Pretest effect | control", slope),
      one(treated_t, occasions[t], "Pretest effect | treated", slope),
      one((control_t + treated_t) / 2, occasions[t], "Pretest main effect", slope)
    ))
    # The same effects at the other center (issue #135): the pretested cells
    # at pre_obs = shift.
    if (!is.null(other)) {
      control_o <- point(t, 0, 1, pre_obs = other$shift) - point(t, 0, 0)
      treated_o <- point(t, 1, 1, pre_obs = other$shift) - point(t, 1, 0)
      other_rows <- c(other_rows, list(
        one(control_o, occasions[t], "Pretest effect | control", slope, other$center),
        one(treated_o, occasions[t], "Pretest effect | treated", slope, other$center),
        one((control_o + treated_o) / 2, occasions[t], "Pretest main effect", slope,
            other$center)
      ))
    }
  }
  last <- length(occasions)
  rows <- c(rows, list(one(sens[[last]] - sens[[1]],
                           sprintf("%s vs %s", occasions[last], occasions[1]),
                           "Change in Pretest x Treatment")))
  list(effects = .effects_table(do.call(rbind, rows), keys = "occasion"), model = fit,
       covariance = structure_used, slopes = if (pre) slopes,
       other = if (length(other_rows)) .effects_table(do.call(rbind, other_rows), keys = "occasion"))
}

#' Mixed model for repeated measures in a longitudinal Solomon design
#'
#' `r lifecycle::badge("experimental")`
#' Analyzes a Solomon four-group design with several posttest occasions by
#' a mixed model for repeated measures (MMRM), and estimates the four
#' Solomon contrasts and the pretest effects at each occasion, and the change
#' in pretest sensitization from the first occasion to the last. The model is
#' likelihood-based, so its treatment contrasts are valid when posttests are
#' missing at random, for example when participants drop out depending on
#' their earlier scores (Fitzmaurice et al., 2011, pp. 497, 505). The pretest
#' effects rest instead on the assumption of the pretest center when some
#' pretested participants have no posttest at any occasion (see "Missing
#' posttests and the pretest center" below). Per-occasion analyses of
#' the participants still observed, and unweighted generalized estimating
#' equations, require the stronger assumption that the posttests are missing
#' completely at random (Liang & Zeger, 1986; Fitzmaurice et al., 2011, pp.
#' 358, 498). The section "Limits" states what else the model assumes and
#' where its standard errors are approximate.
#'
#' @section Model:
#' The specification follows the example of Mallinckrodt et al. (2008, p.
#' 312), adapted to the Solomon design:
#' - **Fixed effects.** Occasion x Treatment x Pretested, all categorical.
#' - **Pretest adjustment.** The pretest enters as in [fit_solomon_glm()]:
#'   in the pretested groups, the score minus the mean pretest of the
#'   pretested participants in the model (each counted once; returned as
#'   `pretest_mean`; with `pretest_center = "observed"`, the mean of every
#'   observed pretest among the pretested participants, with or without a
#'   posttest), and 0 in the unpretested groups, with a separate slope
#'   at each occasion ("a full interaction of the covariate with time", p.
#'   312). Pretests absent by design are never imputed.
#' - **Pretest effects.** At each occasion, the pretest effects among
#'   controls, among treated participants, and their average compare
#'   pretested and unpretested participants at that mean pretest, as
#'   described in the section "The pretest effect" of [fit_solomon_glm()].
#'   Pretest effects may fade with time (Entwisle, 1961, p. 610), and these
#'   estimates show whether they do. Their standard errors include the
#'   sampling variance of the mean pretest, s^2 / n for n pretested
#'   participants, times the square of that occasion's pretest slope, and
#'   their degrees of freedom combine those of the contrast with n - 1 by the
#'   Welch-Satterthwaite formula (Satterthwaite, 1946; Welch, 1947). The
#'   pretest effects were not part of the validation study below.
#' - **Missing posttests and the pretest center.** As in
#'   [fit_solomon_glm()] (see its section "The pretest effect when posttests
#'   are missing"), the pretest effects depend on the mean pretest at which
#'   they are evaluated when some pretested participants have no posttest at
#'   any occasion; `pretest_center` chooses it, and `"observed"` needs those
#'   participants' rows, with `y_post` missing. At each occasion, the
#'   pretest effects at the two centers differ by that occasion's pretest
#'   slope times the difference between the two means. Which center is
#'   right depends on who was lost before the first posttest. When all four
#'   groups lose participants alike by their baseline, the default is
#'   unbiased, and `"observed"` is off by that difference. When only the
#'   pretested groups lose them by their pretest, and the unpretested
#'   groups' losses are unrelated to baseline, `"observed"` is unbiased, and
#'   the default is off by it (the decision record posted on issue #135,
#'   section 1). A participant with a
#'   posttest at any occasion is analyzed, so dropout after the first
#'   occasion leaves the two centers equal. Neither center protects the
#'   later occasions when dropout depends on baseline beyond the earlier
#'   posttests: the unpretested groups' model cannot see the baseline, so
#'   their later posttests are not missing at random given what it
#'   includes. In a check of this (`tools/pretest-center-check.R`, part 5:
#'   40 data sets of 1,500 participants per group, no effects, two
#'   occasions, a third of the second posttests lost with probability
#'   `plogis(-1 - 1.5 * x)` in every group, `x` the baseline), the pretest main
#'   effect was unbiased at the first occasion (0.000, Monte Carlo standard
#'   error 0.004) and biased at the second by -0.067 (0.005) at either
#'   center. When dropout depended on the first posttest instead, both
#'   occasions were unbiased (-0.005 and -0.002). When a third of the
#'   participants had no posttest at all, lost by baseline in every group,
#'   the default was unbiased and `"observed"` biased by -0.18 at both
#'   occasions; when only the pretested groups lost them by baseline, and the
#'   unpretested at random, the reverse held (+0.18 at the default). It is a
#'   check, not a simulation study.
#' - **Covariance.** Unstructured within participant, estimated by
#'   restricted maximum likelihood (Laird & Ware, 1982). With a pretest, it
#'   is estimated separately for pretested and unpretested participants: the
#'   pretest adjustment makes the residual covariance conditional on the
#'   pretest in the pretested groups only, so a single shared matrix would
#'   be misspecified. The treated and the control group of a pretest
#'   condition share one matrix; see "Limits".
#' - **Fallback.** If the unstructured model does not converge, the
#'   heterogeneous Toeplitz, heterogeneous AR(1), and heterogeneous compound
#'   symmetry structures are fitted, and the converged one with the smallest
#'   AIC is used (Mallinckrodt et al., 2008, p. 312). The output names the
#'   structure used. "Limits" says what changes after a fallback.
#' - **Inference.** t tests and intervals with Kenward-Roger degrees of
#'   freedom and adjusted covariance (Kenward & Roger, 1997, as cited in
#'   Fitzmaurice et al., 2011, p. 101), as Mallinckrodt et al. (2008, p.
#'   312) specify, or with Satterthwaite (1946) degrees of freedom. The
#'   Kenward-Roger adjustment depends on how the covariance is
#'   parameterized. It is computed in its linear form (mmrm's
#'   "Kenward-Roger-Linear"), which leaves out the term of the adjustment
#'   that holds the second derivatives of the covariance matrix with respect
#'   to its parameters (Sabanes Bove et al., 2026). With the unstructured
#'   matrix and its own elements as the parameters, that term is zero, and
#'   the computation reproduces SAS PROC MIXED. This holds for the
#'   unstructured matrix only, not after a fallback (see "Limits").
#'   Fitzmaurice et al. (2011, p. 101) note that the small-sample properties
#'   of both approximations in longitudinal models "have not been
#'   extensively studied"; the simulation study posted on issue #57 compares
#'   them in Solomon designs.
#'
#' The model is fitted with the mmrm package (Sabanes Bove et al., 2026),
#' version 0.3.13 or later, which must be installed.
#'
#' A pretested participant with no pretest score in any row is excluded,
#' with a warning, as `missing_pretest = "drop"` excludes them in
#' [fit_solomon_glm()], and the print says how many and why. For the
#' pretest effects, that assumes that in each pretested group those without
#' a pretest would have had the same mean posttests as those with one; when
#' their loss relates to baseline, the pretest effects are biased (see
#' "Pretested participants without a pretest" in [fit_solomon_glm()]).
#' Keeping them by the missing-indicator method, as
#' `missing_pretest = "indicator"` does there, waits for an amendment to
#' the protocol of issue #57.
#'
#' @section Limits:
#' These limits come from the model and from the literature on it. They do
#' not depend on the results of a simulation study.
#'
#' - **Dropout that depends on scores.** The standard errors rest on the
#'   expected information, as mmrm and SAS PROC MIXED compute it, with
#'   either choice of `df`. Kenward and Molenberghs (1998) show that when
#'   dropout depends on the scores observed before it, the mean and the
#'   covariance parameters of the normal model are no longer orthogonal (p.
#'   242): their estimates are correlated however large the sample. Such
#'   standard errors can then be wrong at any sample size, and Kenward and
#'   Molenberghs recommend the observed information instead (pp. 238--239,
#'   247). In the simulations of Maruo et al. (2020, Table 1), with 200
#'   participants per arm, three occasions, maximum likelihood, and dropout
#'   that depended on the previous score, the usual standard error of the
#'   treatment difference at the last occasion was 4% to 5% too small with
#'   20% of the last scores missing, and 13% to 17% too small with 40%,
#'   when each arm had its own unstructured matrix. When the arms rightly
#'   shared one matrix, it was within 2% of the right value. With a pretest
#'   in the model, a treatment contrast compares two groups that share a
#'   matrix, and a pretest effect compares two groups whose matrices are
#'   estimated separately. The limit therefore bears on the pretest
#'   effects: under such dropout their standard errors can be too small.
#'   The function does not offer standard errors from the observed
#'   information. The printed output of a fit with a pretest and missing
#'   posttests carries a note.
#' - **One covariance matrix for both arms.** The model assumes that the
#'   treated and the control group of a pretest condition have the same
#'   covariance matrix. With one unstructured matrix for both arms and the
#'   Kenward-Roger method, Gosho and Maruo (2018) found that intervals for
#'   the treatment effect covered too rarely when the arm with more dropout
#'   had the larger variance, and that the estimate was biased as well when
#'   the arms' correlations also differed. The covariance estimator of Mancl
#'   and DeRouen (2001, as cited in Gosho & Maruo, 2018) did better in the
#'   first case, and a matrix for each arm in the second. The function
#'   offers neither.
#' - **After a fallback.** The fallback structures are not linear in their
#'   parameters. For such structures, the default Kenward-Roger adjustment
#'   of SAS PROC MIXED includes the second-derivative term, which can shrink
#'   the standard errors and depends on the parameterization; its
#'   `FIRSTORDER` option leaves the term out (SAS Institute Inc., 2009).
#'   This function always leaves it out, so after a fallback it gives the
#'   first-order form of the adjustment, not the default of SAS. The
#'   structure is also chosen by AIC, which is unreliable in small samples.
#'   With 10 participants in two groups and five occasions, AIC chose the
#'   true structure, when that was simpler than the unstructured one, in
#'   27% to 73% of complete samples and in 20% to 66% of samples with
#'   dropouts (Skene & Kenward, 2010, Table II). In the simulations of
#'   Gomez et al. (2005), Kenward-Roger tests had Type I error rates above
#'   the nominal level whenever the structure was chosen by AIC or BIC. The
#'   inference after a fallback has not been evaluated for this function:
#'   in the simulation study below, the unstructured model converged in
#'   every replication.
#' - **Outcomes that are not normal.** The model assumes normal residuals,
#'   and the simulation study below drew normal outcomes. From simulations
#'   with 30 to 42 participants in three groups, Arnau et al. (2012)
#'   conclude that Kenward-Roger tests are compromised when the outcome is
#'   moderately skewed, as a log-normal outcome is, most of all for the
#'   effect of time, and that they hold up when it is normal or only
#'   slightly skewed.
#'
#' @section Validation:
#' A simulation study under a protocol posted on issue #57 before any run
#' (12 scenarios, 2,000 replications each; see the article "Longitudinal
#' Designs: Validating the Repeated-Measures Analysis") generated monotone
#' dropout that depended on the last posttest. With 30 to 120 participants
#' per group:
#' - **Coverage and Type I error.** With Kenward-Roger degrees of freedom,
#'   95% intervals covered from 0.937 to 0.962 of the time, and Type I
#'   error where the true value was zero ranged from 0.041 to 0.0615.
#'   Satterthwaite degrees of freedom performed alike.
#' - **Bias.** The contrasts were unbiased; the largest bias was 0.029 SD.
#' - **Normal reference distribution.** It gave coverage as low as 0.935
#'   at 30 per group.
#' - **Shared covariance.** A covariance shared by all four groups misstated
#'   the standard errors by up to 12% for the unpretested contrasts and 17%
#'   for the pretested ones.
#' - **Complete-case analyses.** Per-occasion analyses of the participants
#'   still observed were biased by up to 0.09 SD at the last occasion.
#'
#' @section Lifecycle:
#' Experimental. The study's pre-specified rule for choosing the default
#' degrees of freedom, every tolerance met in 90% of cells and in every cell
#' with 60 or more per group, was not met by either approximation (145 of
#' 156 cells each; 97 and 96 of 104), although Monte Carlo error alone makes
#' the second part unlikely to be met even by a correctly calibrated method.
#' Kenward-Roger remains the default, as Mallinckrodt et al. (2008)
#' specify.
#'
#' @param y_post Numeric posttest scores, one per participant and occasion
#'   (long format), with `NA` for missing posttests.
#' @param treat Treatment indicator coded 0/1 (or logical), the same in every
#'   row of a participant. Designs with several treatments are not supported;
#'   see [fit_solomon_glm()].
#' @param pretested Pretest indicator coded 0/1 (or logical), the same in
#'   every row of a participant.
#' @param id Participant identifier.
#' @param occasion Posttest occasion. A factor keeps its level order;
#'   otherwise the sorted unique values are used. An ordered factor is used
#'   as unordered, in its level order; the contrasts at each occasion do not
#'   depend on how `occasion` is coded. It must not be missing; a value at
#'   an `NA` level of a factor, as made by `addNA()`, counts as missing.
#' @param y_pre Optional pretest score, the same in every row of a
#'   participant and missing by design for unpretested participants.
#' @param df Degrees of freedom for tests and intervals: `"kenward-roger"`
#'   (default) or `"satterthwaite"`.
#' @param conf_level Confidence level. Default 0.95.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @param pretest_center With `y_pre`, the mean pretest at which the
#'   pretested groups are compared with the unpretested groups, as in
#'   [fit_solomon_glm()] (issue #135). `"analyzed"` (the default): the mean
#'   pretest of the pretested participants in the model, those with at least
#'   one posttest. `"observed"`: the mean of every observed pretest among the
#'   pretested participants, each counted once, with or without a posttest
#'   at any occasion; the rows of pretested participants with no posttest
#'   must be in the data, with `y_post` missing, or this gives the default.
#'   Ignored without `y_pre`.
#'
#' @return An object of class `solomon_mmrm`, a list with:
#'   - `effects`: at each occasion, the four treatment contrasts,
#'     `ATE (avg over pretest)`, `Pretest x Treatment`,
#'     `Treatment | pretested`, and `Treatment | unpretested`, and the three
#'     pretest effects, `Pretest effect | control`,
#'     `Pretest effect | treated`, and `Pretest main effect`; then
#'     `Change in Pretest x Treatment`, the change in sensitization from the
#'     first occasion to the last. The columns are `occasion`, `contrast`,
#'     `estimate`, `std.error`, `statistic` (t), `df`, `p.value`,
#'     `conf.low`, and `conf.high`. In the last row, `occasion` names the
#'     two occasions, as in `"3 vs 1"`.
#'   - `conf_level`: the confidence level of the intervals.
#'   - `model`: the fitted model, an `mmrm` object.
#'   - `covariance`: the covariance structure used.
#'   - `grouped`: whether the covariance was estimated separately for
#'     pretested and unpretested participants.
#'   - `df_method`: the degrees of freedom, `"kenward-roger"` or
#'     `"satterthwaite"`.
#'   - `pretest_mean`: the mean pretest at which the pretest is centered,
#'     the center used; `NA` without `y_pre`.
#'   - `pretest_center`, `pretest_mean_analyzed`, `pretest_mean_observed`,
#'     `pretest_n`, and `pretest_sensitivity`: as in [fit_solomon_glm()],
#'     with each participant counted once. The participants "analyzed" are
#'     those with at least one posttest; the tables of `pretest_sensitivity`
#'     are keyed by `occasion`; its `slope` holds the pretest slope of each
#'     occasion; its `attrition` counts the participants of each group
#'     without any posttest; and its `delta` is `NULL`, because no delta line
#'     is derived for repeated posttests.
#'   - `pretest_slope`: the pretest slope at each occasion, named by
#'     occasion; `NULL` without `y_pre`.
#'   - `occasions`: the posttest occasions, in order.
#'   - `observed`: the number of observed posttests in each group, one
#'     column for each occasion.
#'   - `excluded`: the number of pretested participants left out because
#'     their pretest was missing (see Details).
#'   - `pretest` (whether pretest scores were supplied) and `data` (the
#'     design indicators of each participant, and whether they were
#'     analyzed: with a posttest at some occasion), which solomonR's own
#'     functions use.
#'
#'   The `effects` table, `conf_level`, and [`tidy()`][solomon_output],
#'   which returns the table, are the stable interface of the result; see
#'   [solomon_output].
#'
#' @references
#' Arnau, J., Bono, R., Blanca, M. J., & Bendayan, R. (2012). Using the linear
#' mixed model to analyze nonnormal data distributions in longitudinal
#' designs. *Behavior Research Methods, 44*(4), 1224–1238.
#' https://doi.org/10.3758/s13428-012-0196-y
#'
#' Entwisle, D. R. (1961). Interactive effects of pretesting. *Educational and
#' Psychological Measurement, 21*(3), 607–620.
#' https://doi.org/10.1177/001316446102100307
#'
#' Fitzmaurice, G. M., Laird, N. M., & Ware, J. H. (2011). *Applied
#' longitudinal analysis* (2nd ed.). Wiley. https://doi.org/10.1002/9781119513469
#'
#' Gomez, E. V., Schaalje, G. B., & Fellingham, G. W. (2005). Performance of
#' the Kenward–Roger method when the covariance structure is selected using
#' AIC and BIC. *Communications in Statistics - Simulation and Computation,
#' 34*(2), 377–392. https://doi.org/10.1081/SAC-200055719
#'
#' Gosho, M., & Maruo, K. (2018). Effect of heteroscedasticity between
#' treatment groups on mixed-effects models for repeated measures.
#' *Pharmaceutical Statistics, 17*(5), 578–592.
#' https://doi.org/10.1002/pst.1872
#'
#' Kenward, M. G., & Molenberghs, G. (1998). Likelihood based frequentist
#' inference when data are missing at random. *Statistical Science, 13*(3),
#' 236–247. https://doi.org/10.1214/ss/1028905886
#'
#' Laird, N. M., & Ware, J. H. (1982). Random-effects models for longitudinal
#' data. *Biometrics, 38*(4), 963–974. https://doi.org/10.2307/2529876
#'
#' Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
#' generalized linear models. *Biometrika, 73*(1), 13–22.
#' https://doi.org/10.1093/biomet/73.1.13
#'
#' Mallinckrodt, C. H., Lane, P. W., Schnell, D., Peng, Y., & Mancuso, J. P.
#' (2008). Recommendations for the primary analysis of continuous endpoints
#' in longitudinal clinical trials. *Drug Information Journal, 42*(4),
#' 303–319. https://doi.org/10.1177/009286150804200402
#'
#' Maruo, K., Ishii, R., Yamaguchi, Y., Doi, M., & Gosho, M. (2020). A note
#' on the bias of standard errors when orthogonality of mean and variance
#' parameters is not satisfied in the mixed model for repeated measures
#' analysis. *Statistics in Medicine, 39*(9), 1264–1274.
#' https://doi.org/10.1002/sim.8474
#'
#' Sabanes Bove, D., Li, L., Dedic, J., Kelkhoff, D., Kunzmann, K., Lang, B.
#' M., Stock, C., Wang, Y., James, D., Sidi, J., Leibovitz, D., Sjoberg, D.
#' D., Krieger, N. I., Panagos, A., & Jones, J. (2026). *mmrm: Mixed models
#' for repeated measures* (Version 0.3.18) \[R package\].
#' https://doi.org/10.32614/CRAN.package.mmrm
#'
#' SAS Institute Inc. (2009). *SAS/STAT 9.2 user's guide* (2nd ed.).
#' https://support.sas.com/documentation/cdl/en/statug/63033/HTML/default/statug_mixed_sect015.htm
#'
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#' variance components. *Biometrics Bulletin, 2*(6), 110–114.
#' https://doi.org/10.2307/3002019
#'
#' Skene, S. S., & Kenward, M. G. (2010). The analysis of very small samples
#' of repeated measurements I: An adjusted sandwich estimator. *Statistics
#' in Medicine, 29*(27), 2825–2837. https://doi.org/10.1002/sim.4073
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#'
#' @seealso [fit_solomon_glm()] for a single posttest occasion; [jordaan2014]
#'   and the article "Worked Example: Repeated Posttests" for a published
#'   study with three posttest occasions.
#'
#' @examples
#' \donttest{
#' if (requireNamespace("mmrm", quietly = TRUE) && utils::packageVersion("mmrm") >= "0.3.13") {
#'   # Three posttest occasions for the example participants, with dropout.
#'   set.seed(57)
#'   d <- solomon_example
#'   d$id <- seq_len(nrow(d))
#'   long <- do.call(rbind, lapply(1:3, function(t) {
#'     x <- d
#'     x$occasion <- t
#'     x$y_post <- d$y_post - 2 * (t - 1) + rnorm(nrow(d), 0, 4)
#'     x
#'   }))
#'   long$y_post[long$occasion == 3 & runif(nrow(long)) < 0.3] <- NA
#'   fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
#' }
#' }
#'
#' @export
fit_solomon_mmrm <- function(y_post, treat, pretested, id, occasion, y_pre = NULL,
                             df = c("kenward-roger", "satterthwaite"), conf_level = 0.95,
                             data = NULL, pretest_center = c("analyzed", "observed")) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "id", "occasion", "y_pre"),
    environment(), parent.frame()
  )
  .stop_ngroup_unsupported(treat, "fit_solomon_mmrm")
  if (!.mmrm_available()) {
    stop("fit_solomon_mmrm() needs the mmrm package, version 0.3.13 or later: ",
         "install.packages(\"mmrm\").", call. = FALSE)
  }
  df <- match.arg(df)
  pretest_center <- match.arg(pretest_center)
  .check_conf_level(conf_level)
  treat <- .solomon_indicator(treat, "treat")
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(y_post = y_post, treat = treat, pretested = pretested, id = id,
                         occasion = occasion, y_pre = y_pre)
  if (!is.numeric(y_post)) stop("`y_post` must be numeric.", call. = FALSE)
  # A factor value at an NA level, as made by addNA(), is missing too: such an
  # occasion can never be estimated (issue #172).
  if (anyNA(id) || anyNA(occasion) || (is.factor(occasion) && anyNA(as.character(occasion)))) {
    stop("`id` and `occasion` must not be missing.", call. = FALSE)
  }
  occ <- if (is.factor(occasion)) droplevels(occasion) else
    factor(occasion, levels = sort(unique(occasion)))
  # An ordered factor is used as unordered, in its level order (issue #172).
  if (is.ordered(occ)) occ <- factor(occ, levels = levels(occ), ordered = FALSE)
  occasions <- levels(occ)
  if (length(occasions) < 2L) {
    stop("`occasion` must have at least two posttest occasions; for one, use fit_solomon_glm().",
         call. = FALSE)
  }
  if (anyDuplicated(data.frame(id, occ))) {
    stop("Each participant can have only one row per occasion.", call. = FALSE)
  }
  constant <- function(x, name) {
    varies <- tapply(x, id, function(v) length(unique(v[!is.na(v)])) > 1L)
    if (any(varies)) {
      stop("`", name, "` must be the same in every row of a participant.", call. = FALSE)
    }
  }
  constant(treat, "treat")
  constant(pretested, "pretested")

  keep <- !is.na(treat) & !is.na(pretested)
  pre <- !is.null(y_pre)
  excluded <- 0L
  if (pre) {
    if (!is.numeric(y_pre)) stop("`y_pre` must be numeric.", call. = FALSE)
    constant(y_pre, "y_pre")
    # One pretest per participant: a score given in some of a participant's
    # rows, for example the first occasion's only, is their pretest in every
    # row, so the participant is in the model and in the mean pretest (issue
    # #135). Only a participant with no pretest in any row is excluded below.
    y_pre <- stats::ave(y_pre, id, FUN = function(v) {
      if (all(is.na(v))) v else rep(v[!is.na(v)][1], length(v))
    })
    if (any(pretested == 0L & !is.na(y_pre), na.rm = TRUE)) {
      warning("Observed `y_pre` values were supplied for unpretested participants; ",
              "these values are ignored.", call. = FALSE)
    }
    y_pre[pretested %in% 0L] <- NA
    no_pre <- keep & pretested == 1L & is.na(y_pre)
    if (any(no_pre)) {
      excluded <- length(unique(id[no_pre]))
      warning(excluded, " pretested participant(s) have missing pretest scores and are ",
              "excluded. Missing pretests are not imputed; see check_solomon_missing().",
              call. = FALSE)
      keep <- keep & !(id %in% id[no_pre])
    }
  }
  d <- data.frame(y = y_post, treat = treat, pretested = pretested, occ = occ,
                  id = factor(id), stringsAsFactors = FALSE)
  if (pre) d$pre_obs <- ifelse(pretested == 1L, y_pre, 0)
  d <- d[keep, , drop = FALSE]
  d$pgrp <- factor(ifelse(d$pretested == 1L, "pretested", "unpretested"))
  observed <- d[!is.na(d$y), , drop = FALSE]

  # Center the pretest at its mean among the pretested participants in the
  # model, those with a posttest at some occasion, each counted once, as in
  # fit_solomon_glm() (issue #104); or, with `pretest_center = "observed"`,
  # at the mean of every observed pretest among the pretested participants,
  # each counted once, with or without a posttest at any occasion (issue
  # #135). The second needs the rows of the participants who have no
  # posttest.
  pretest_mean <- NA_real_
  center <- NULL
  centers <- c(analyzed = NA_real_, observed = NA_real_)
  other <- NULL
  parts <- NULL
  if (pre) {
    first <- !duplicated(observed$id) & observed$pretested == 1L
    if (any(first)) centers[["analyzed"]] <- mean(observed$pre_obs[first])
    n_pre <- sum(first)
    # Every pretested participant with a pretest, each once.
    has_pre <- pretested %in% 1L & !is.na(y_pre)
    once <- !duplicated(id[has_pre])
    x_observed <- y_pre[has_pre][once]
    ids_observed <- id[has_pre][once]
    if (length(x_observed)) centers[["observed"]] <- mean(x_observed)
    analyzed_ids <- unique(as.character(observed$id[first]))
    parts <- .pretest_center_parts(
      x_observed, rep(TRUE, length(x_observed)),
      in_model = as.character(ids_observed) %in% analyzed_ids,
      no_posttest = !ids_observed %in% id[!is.na(y_post)]
    )
    # The variance of each mean, s^2 / n, which the pretest effects carry.
    # For the analyzed center it is computed, as before #135, from the
    # pretests centered at the mean used.
    pretest_mean <- centers[[pretest_center]]
    if (is.finite(pretest_mean)) {
      observed$pre_obs <- ifelse(observed$pretested == 1L, observed$pre_obs - pretest_mean, 0)
    }
    variance_analyzed <- function() {
      if (n_pre > 1L) list(variance = stats::var(observed$pre_obs[first]) / n_pre, df = n_pre - 1)
    }
    variance_observed <- function() {
      n_obs <- length(x_observed)
      if (n_obs > 1L) list(variance = stats::var(x_observed) / n_obs, df = n_obs - 1)
    }
    center <- if (pretest_center == "analyzed") variance_analyzed() else variance_observed()
    if (parts$n[["observed"]] > parts$n[["analyzed"]] && is.finite(pretest_mean)) {
      other <- list(
        shift = centers[[.other_center(pretest_center)]] - pretest_mean,
        center = if (pretest_center == "analyzed") variance_observed() else variance_analyzed()
      )
    }
  }

  res <- .mmrm_fit_contrasts(observed, occasions, pre, grouped = pre, df = df,
                             conf_level = conf_level, center = center, other = other)
  if (res$covariance != "unstructured") {
    warning(structure(
      class = c("solomonR_mmrm_fallback_warning", "warning", "condition"),
      list(message = sprintf(paste0(
        "The unstructured covariance did not converge; the %s structure, the converged ",
        "fallback with the smallest AIC, was used (Mallinckrodt et al., 2008, p. 312)."
      ), res$covariance), call = NULL)
    ))
  }

  groups <- factor(.solomon_group_labels[.solomon_group(observed$treat, observed$pretested)],
                   levels = .solomon_group_labels)
  counts <- as.data.frame.matrix(table(groups, observed$occ))
  participants <- unique(d[, c("id", "treat", "pretested")])

  # The pretest effects at both centers (issue #135), and the participants
  # of each group with no posttest at any occasion. No delta line is
  # derived for repeated posttests.
  sensitivity <- NULL
  if (pre) {
    pretest_rows <- res$effects$contrast %in% .solomon_pretest_order
    used_rows <- res$effects[pretest_rows, c("occasion", .solomon_effect_columns), drop = FALSE]
    person <- factor(id, levels = unique(id))
    first_value <- function(v) v[!is.na(v)][1]
    any_post <- as.vector(tapply(!is.na(y_post), person, any))
    person_treat <- as.vector(tapply(treat, person, first_value))
    person_pretested <- as.vector(tapply(pretested, person, first_value))
    sensitivity <- .pretest_sensitivity(
      used_rows, res$other, pretest_center, "occasion", parts, centers, res$slopes,
      identity = FALSE,
      .pretest_attrition(ifelse(person_treat == 1L, "treatment", "control"),
                         c("control", "treatment"), person_pretested,
                         ifelse(any_post, 1, NA), rep(TRUE, nlevels(person)), 0, centers,
                         identity = FALSE)
    )
  }

  structure(
    list(
      effects = res$effects,
      model = res$model,
      covariance = res$covariance,
      grouped = pre,
      pretest = pre,
      pretest_mean = pretest_mean,
      pretest_center = pretest_center,
      pretest_mean_analyzed = centers[["analyzed"]],
      pretest_mean_observed = centers[["observed"]],
      pretest_n = parts$n,
      pretest_slope = res$slopes,
      pretest_sensitivity = sensitivity,
      df_method = df,
      conf_level = conf_level,
      occasions = occasions,
      observed = counts,
      excluded = excluded,
      # `analyzed`: with a posttest at some occasion (issue #198).
      data = data.frame(treat = participants$treat, pretested = participants$pretested,
                        analyzed = participants$id %in% observed$id)
    ),
    class = "solomon_mmrm"
  )
}

# Whether a fit of fit_solomon_mmrm() has a missing posttest: in some
# group, fewer posttests were observed at some occasion (`x$observed`) than
# the group has participants (`x$data`). A posttest counts as missing
# whether its value is NA or its row is absent, and so does every posttest
# of a participant in the data who has none.
.mmrm_posttests_missing <- function(x) {
  if (is.null(x$observed) || is.null(x$data)) return(FALSE)
  groups <- .solomon_group_labels
  members <- factor(groups[.solomon_group(x$data$treat, x$data$pretested)], levels = groups)
  n <- as.integer(table(members))
  observed <- as.matrix(x$observed)[groups, , drop = FALSE]
  any(observed < n, na.rm = TRUE)
}

# The one-line note that a printed fit with a pretest and missing
# posttests carries, whatever its results (issue #57, third amendment,
# consequence (b)). It is printed as it stands, on one line of fewer than
# 78 characters. The section "Limits" of ?fit_solomon_mmrm gives the limit
# and its sources (Kenward & Molenberghs, 1998; Maruo et al., 2020).
.mmrm_dropout_note <-
  "Pretest effects: SEs can be too small if dropout depends on earlier scores."

#' @export
print.solomon_mmrm <- function(x, digits = 3, ...) {
  cat("Solomon MMRM: mixed model for repeated measures (Mallinckrodt et al., 2008)\n")
  cat("Occasions: ", paste(x$occasions, collapse = ", "), "\n", sep = "")
  cat("Covariance: ", x$covariance,
      if (x$grouped) ", separately for pretested and unpretested participants" else "",
      " (REML)\n", sep = "")
  cat("Degrees of freedom: ",
      if (x$df_method == "kenward-roger") "Kenward-Roger" else "Satterthwaite", "\n", sep = "")
  if (is.finite(.null_na(x$pretest_mean))) {
    cat(sprintf("Pretest centered at %s: %.*f\n",
                if (identical(x$pretest_center, "observed")) {
                  "the mean of every observed pretest"
                } else {
                  "the pretested participants' mean"
                },
                digits, x$pretest_mean))
    cat("Pretest effects: standard errors include the sampling variance of that mean.\n")
  }
  if (x$excluded > 0L) {
    cat("Excluded participants: ", x$excluded, "\n", sep = "")
    cat(.excluded_pretest_lines(x$excluded), sep = "\n")
  }
  cat("\nObserved posttests by group and occasion:\n")
  print(x$observed)
  cat("\n")
  eff <- x$effects
  tab <- data.frame(
    Occasion = eff$occasion,
    Contrast = eff$contrast,
    Estimate = round(eff$estimate, digits),
    SE = round(eff$std.error, digits),
    df = round(eff$df, 1),
    t = round(eff$statistic, 2),
    p = ifelse(eff$p.value < .001, "<.001", sprintf("%.3f", eff$p.value)),
    CI = sprintf("[%s, %s]", format(round(eff$conf.low, digits), nsmall = digits),
                 format(round(eff$conf.high, digits), nsmall = digits)),
    check.names = FALSE
  )
  names(tab)[8] <- sprintf("%s%% CI", format(100 * x$conf_level))
  print(tab, row.names = FALSE, right = FALSE)
  # The two pretest centers when posttests are missing (issue #135).
  .center_output(x, digits, mmrm = TRUE)
  if (isTRUE(x$pretest) && .mmrm_posttests_missing(x)) {
    cat("\n", .mmrm_dropout_note, "\n", sep = "")
  }
  invisible(x)
}
