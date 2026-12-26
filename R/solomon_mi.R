# Multiple imputation of missing posttests, with delta-adjusted sensitivity
# analysis and a tipping-point summary (issue #82).

.solomon_group_labels <- c("pretested treatment", "pretested control",
                           "unpretested treatment", "unpretested control")

# Solomon group of each participant: 1 pretested treatment, 2 pretested
# control, 3 unpretested treatment, 4 unpretested control.
.solomon_group <- function(treat, pretested) {
  1L + (1L - treat) + 2L * (1L - pretested)
}

.mi_delta <- function(delta) {
  if (!is.numeric(delta) || !length(delta) %in% c(1L, 4L) || any(!is.finite(delta))) {
    stop("`delta` must be one number, or four numbers for Groups 1-4 (pretested ",
         "treatment, pretested control, unpretested treatment, unpretested control).",
         call. = FALSE)
  }
  stats::setNames(rep_len(as.numeric(delta), 4L), .solomon_group_labels)
}

# Participants analyzed, their groups, their row numbers in the data as
# given (`rows`), the number excluded, and how many of those are pretested
# participants without a pretest (`excluded_pretest`; issue #142) and how
# many lack the condition, the pretest indicator, or both
# (`missing_assignment`; issue #213).
.mi_prepare <- function(y_post, treat, pretested, y_pre) {
  treat <- .solomon_indicator(treat, "treat")
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(y_post = y_post, treat = treat, pretested = pretested, y_pre = y_pre)
  if (!is.numeric(y_post)) {
    stop("`y_post` must be numeric: fit_solomon_mi() imputes continuous posttests.",
         call. = FALSE)
  }
  # The participants in no group (issue #213).
  missing_assignment <- .missing_assignment(treat, pretested)
  keep <- !is.na(treat) & !is.na(pretested)
  excluded_pretest <- 0L
  if (!is.null(y_pre)) {
    if (!is.numeric(y_pre)) stop("`y_pre` must be numeric.", call. = FALSE)
    if (any(pretested == 0L & !is.na(y_pre), na.rm = TRUE)) {
      warning("Observed `y_pre` values were supplied for unpretested participants; ",
              "these values are ignored.", call. = FALSE)
    }
    y_pre[pretested %in% 0L] <- NA
    no_pre <- keep & pretested == 1L & is.na(y_pre)
    if (any(no_pre)) {
      warning(sum(no_pre), " pretested participant(s) have missing pretest scores and ",
              "are excluded. Missing pretests are not imputed; see check_solomon_missing().",
              call. = FALSE)
      excluded_pretest <- sum(no_pre)
      keep <- keep & !no_pre
    }
  }
  list(
    y_post = y_post[keep], treat = treat[keep], pretested = pretested[keep],
    y_pre = if (!is.null(y_pre)) y_pre[keep],
    group = .solomon_group(treat[keep], pretested[keep]),
    rows = which(keep),
    excluded = sum(!keep),
    excluded_pretest = excluded_pretest,
    missing_assignment = missing_assignment
  )
}

# The imputation model of each group, fitted to its observed posttests: the
# posttest on the pretest in the pretested groups, and on a constant in the
# unpretested groups (Carpenter et al., 2023, section 3.1). The pretest is
# centered at its mean among the group's observed posttests. That changes
# neither the model nor the distribution of its draws, and makes the model,
# its check of a constant pretest, and the draws of a seed the same
# wherever the pretest lies; uncentered, a pretest far from zero made them
# differ, and from about 10^7 standard deviations taken to be constant
# (issue #137).
.mi_models <- function(d) {
  lapply(1:4, function(j) {
    rows <- which(d$group == j)
    obs <- !is.na(d$y_post[rows])
    if (all(obs)) return(NULL)
    use_pre <- !is.null(d$y_pre) && j <= 2L
    X <- if (use_pre) {
      x <- d$y_pre[rows]
      cbind(1, x - mean(x[obs]))
    } else {
      matrix(1, length(rows), 1L)
    }
    p <- ncol(X)
    if (sum(obs) < p + 1L) {
      stop(sprintf(
        "Group %d (%s) has %d observed posttest(s); at least %d are needed to impute its missing posttests.",
        j, .solomon_group_labels[j], sum(obs), p + 1L
      ), call. = FALSE)
    }
    q <- qr(X[obs, , drop = FALSE])
    if (q$rank < p) {
      stop(sprintf("The pretest is constant among the observed posttests of Group %d (%s).",
                   j, .solomon_group_labels[j]), call. = FALSE)
    }
    yo <- d$y_post[rows][obs]
    beta <- qr.coef(q, yo)
    df <- sum(obs) - p
    list(
      rows_mis = rows[!obs],
      X_mis = X[!obs, , drop = FALSE],
      beta = beta,
      s2 = sum(qr.resid(q, yo)^2) / df,
      df = df,
      R = chol(chol2inv(qr.R(q)))
    )
  })
}

# One proper draw of the missing posttests of a group: the variance and the
# coefficients from their posterior, then the posttests (Carpenter et al.,
# 2023, pp. 81-83).
.mi_draw <- function(model) {
  s2 <- model$s2 * model$df / stats::rchisq(1L, model$df)
  beta <- model$beta + sqrt(s2) * drop(crossprod(model$R, stats::rnorm(length(model$beta))))
  drop(model$X_mis %*% beta) + stats::rnorm(nrow(model$X_mis), 0, sqrt(s2))
}

# The completed-data analysis of fit_solomon_glm() (linear model with the
# pretest adjustment, HC3 or model-based covariance), computed directly.
# Every completed data set has the same design matrix, so the contrast
# weights A = L (X'X)^-1 X' and the leverages are computed once: the
# estimates are A y and the HC3 variances are (A * A) w, with
# w = (e / (1 - h))^2 (MacKinnon & White, 1985). test-mi.R checks that the
# results equal fit_solomon_glm()'s. The pretest is centered at its mean
# among the pretested participants, and divided by the power of two nearest
# its standard deviation among them, as in fit_solomon_glm()
# (.covariate_scaling()). That changes none of the contrasts, and keeps X'X
# well-conditioned however far the pretest lies from zero and whatever its
# scale (issue #137); dividing by a power of two is exact.
#
# Under HC3, a participant whose leverage h is 1 (above
# .hc3_leverage_limit) is fitted exactly, as in fit_solomon_glm() (issue
# #173): the participant's term takes its limit, 0, in a contrast whose
# weight A on the participant is at most 1e-8 times its largest, and a
# contrast that weights the participant more has no HC3 standard error,
# which is NA (.hc3_depends()). `leverage` flags those participants and
# `undefined` those contrasts.
.mi_design <- function(d, robust) {
  pre <- !is.null(d$y_pre)
  pretest <- NULL
  if (pre) {
    observed <- d$y_pre[d$pretested == 1L]
    unit <- stats::sd(observed)
    unit <- if (is.finite(unit) && unit > 0) 2^round(log2(unit)) else 1
    pretest <- ifelse(d$pretested == 1L, (d$y_pre - mean(observed)) / unit, 0)
  }
  X <- cbind(1, d$treat, d$pretested, pretest, d$treat * d$pretested)
  L <- rbind(
    c(0, 1, 0, if (pre) 0, 0.5),  # ATE (avg over pretest)
    c(0, 0, 0, if (pre) 0, 1),    # Pretest x Treatment
    c(0, 1, 0, if (pre) 0, 1),    # Treatment | pretested
    c(0, 1, 0, if (pre) 0, 0)     # Treatment | unpretested
  )
  xtx_inv <- solve(crossprod(X))
  B <- xtx_inv %*% t(X)
  A <- L %*% B
  h <- rowSums((X %*% xtx_inv) * X)
  leverage <- robust == "HC3" & h > .hc3_leverage_limit
  list(
    X = X, B = B, A = A,
    h = h,
    lxl = rowSums((L %*% xtx_inv) * L),
    df = nrow(X) - ncol(X),
    robust = robust,
    leverage = leverage,
    undefined = if (any(leverage)) .hc3_depends(t(A), leverage) else rep(FALSE, nrow(L))
  )
}

.mi_analyze <- function(des, y) {
  e <- y - drop(des$X %*% (des$B %*% y))
  variance <- if (des$robust == "HC3") {
    w <- (e / (1 - des$h))^2
    w[des$leverage] <- 0
    v <- drop((des$A^2) %*% w)
    v[des$undefined] <- NA_real_
    v
  } else {
    des$lxl * sum(e^2) / des$df
  }
  list(estimate = drop(des$A %*% y), std.error = sqrt(variance))
}

# Rubin's rules (Carpenter et al., 2023, Eqs. 2.16 and 2.26) with the
# small-sample degrees of freedom of Barnard and Rubin (1999), as given by
# van Buuren (2018, Eqs. 2.30-2.32).
.rubin_pool <- function(est, se, df_com, conf_level, any_missing = TRUE) {
  m <- nrow(est)
  qbar <- colMeans(est)
  ubar <- colMeans(se^2)
  b <- if (any_missing) apply(est, 2, stats::var) else rep(0, ncol(est))
  total <- ubar + (1 + 1 / m) * b
  lambda <- (1 + 1 / m) * b / total
  riv <- (1 + 1 / m) * b / ubar
  df <- if (!any_missing) {
    df_com
  } else {
    df_old <- (m - 1) / pmax(lambda, 1e-10)^2
    df_obs <- (df_com + 1) / (df_com + 3) * df_com * (1 - lambda)
    ifelse(is.finite(df_com), df_old * df_obs / (df_old + df_obs), df_old)
  }
  se_total <- sqrt(total)
  crit <- stats::qt(1 - (1 - conf_level) / 2, df)
  statistic <- qbar / se_total
  data.frame(
    contrast = colnames(est),
    estimate = unname(qbar),
    std.error = unname(se_total),
    statistic = unname(statistic),
    df = unname(df),
    p.value = unname(2 * stats::pt(-abs(statistic), df)),
    conf.low = unname(qbar - crit * se_total),
    conf.high = unname(qbar + crit * se_total),
    fmi = if (any_missing) unname((riv + 2 / (df + 3)) / (riv + 1)) else 0,
    mc_se = unname(sqrt(b / m)),
    stringsAsFactors = FALSE
  )
}

#' Solomon analysis with multiply imputed posttests
#'
#' `r lifecycle::badge("experimental")`
#' Multiply imputes missing posttests, analyzes each completed data set with
#' [fit_solomon_glm()], and combines the four Solomon contrasts with Rubin's
#' rules. With `delta = 0` the imputations assume the posttests are missing
#' at random (MAR). A nonzero `delta` shifts the imputed posttests of each
#' group by a fixed amount, the delta-adjusted pattern-mixture sensitivity
#' analysis of Carpenter et al. (2023, section 10.3). [tipping_point_solomon()]
#' repeats it over a range of offsets.
#'
#' @section Method:
#' 1. **Imputation model.** A normal linear regression is fitted separately
#'    in each Solomon group to the participants with an observed posttest:
#'    on the pretest in the pretested groups, and on a constant in the
#'    unpretested groups, which have no pretest by design. The analysis
#'    contains the Pretest x Treatment interaction of two fully observed
#'    indicators, and imputing separately in the groups they define is the
#'    simplest approach to such interactions (Carpenter et al., 2023,
#'    section 6.3.5, p. 149). The pretest is centered at its mean among the
#'    group's observed posttests, which leaves the model unchanged and makes
#'    the imputations of a seed the same wherever the pretest lies (issue
#'    #137).
#' 2. **Proper imputation.** For each imputation the residual variance and
#'    the coefficients are drawn from their posterior distribution, and the
#'    missing posttests are then drawn from the model (Carpenter et al.,
#'    2023, pp. 81-83).
#' 3. **Offsets.** Each imputed posttest in group j is shifted by
#'    `delta[j]`: those with a missing posttest are assumed to differ from
#'    those observed by an offset in each group, as in the pattern-mixture
#'    analysis of Little et al. (2012, p. 1358), and "a clinically plausible
#'    amount" is added to the imputed outcomes (White et al., 2011, "Perform
#'    Sensitivity Analyses" section, para. 1).
#' 4. **Analysis and pooling.** Each completed data set is analyzed with the
#'    model of [fit_solomon_glm()] (computed directly, since the design is
#'    the same in every completed data set), and the contrasts are combined
#'    with Rubin's rules:
#'    the mean estimate, with variance W + (1 + 1/m)B (Carpenter et al.,
#'    2023, Eq. 2.16). Tests and intervals use t with the small-sample degrees
#'    of freedom of Barnard and Rubin (1999, as cited in van Buuren, 2018,
#'    Eqs. 2.30-2.32), taking the complete-data residual degrees of freedom
#'    as their starting point.
#'
#' With fixed offsets, multiple imputation with Rubin's variance is
#' information-anchored: the sensitivity analysis neither adds nor removes
#' information relative to the MAR analysis (Cro et al., 2019; Carpenter et
#' al., 2023, p. 278).
#'
#' **HC3 at leverage 1.** As in [fit_solomon_glm()] (see "HC3 at leverage
#' 1" there), a contrast that depends on a participant whose leverage is 1
#' has no HC3 standard error: its standard error, test, and interval are
#' `NA`, and the analysis gives the classed warning
#' `solomonR_hc3_leverage_warning`, which names the participants by their
#' row numbers in the data. Every completed data set has the same design, so
#' the same contrasts are affected in each. Under HC3, a group with a single
#' participant stops the analysis with an error of class
#' `solomonR_hc3_singleton_error`.
#'
#' **Structural and incidental missingness.** Pretests absent by design are
#' never imputed. Pretested participants with a missing pretest are excluded
#' with a warning, as `missing_pretest = "drop"` excludes them in
#' [fit_solomon_glm()], whose linear, logistic, and Poisson fits keep them
#' by default, and the print says how many and why. For the
#' pretest effects, that assumes that in each pretested group those without
#' a pretest would have had the same mean posttest as those with one; when
#' their loss relates to baseline, the pretest effects are biased (see
#' "Pretested participants without a pretest" in [fit_solomon_glm()]).
#' Keeping them by the missing-indicator method, with the indicator in the
#' imputation model as well, waits for an amendment to the protocol of
#' issue #82. [check_solomon_missing()] describes the options for them.
#'
#' **The pretest center.** Only the four treatment contrasts are pooled,
#' and they do not depend on the mean pretest at which the pretested groups
#' are compared with the unpretested groups (see "The pretest effect when
#' posttests are missing" in [fit_solomon_glm()]). The imputations embody the
#' `"observed"` center in the pretested groups: with `delta = 0`, a pretested
#' participant's posttest is imputed as missing at random given the pretest,
#' so the completed pretested groups stand for every participant with a
#' pretest. Any pretest effect computed from them corresponds to
#' `fit_solomon_glm(pretest_center = "observed")`, not to its default
#' (issue #135).
#'
#' **Number of imputations.** The default `m = 100` follows Carpenter et al.
#' (2023, p. 56), who note that p-values accurate to about .005 need at
#' least 100 imputations and advise erring "towards too many imputations
#' rather than too few". With much missing information, more are needed: in
#' the worked example on `mai2020`, where the fraction of missing information
#' is about 0.4, p-values varied by about .01 from one seed to another with
#' 100 imputations. The `mc_se` column gives the Monte Carlo standard error
#' of each estimate due to the finite number of imputations.
#'
#' @section Validation:
#' A simulation study under a protocol posted on issue #82 before any run
#' (24 scenarios, 2,000 replications each; see the article "Missing
#' Posttests: Validating the Sensitivity Analysis") found:
#' - **With 60 or more participants per group,** coverage of 95% intervals
#'   from 0.9415 to 0.9595 and Type I error within 0.040 to 0.060, under
#'   missing at random and under the pattern-mixture departures studied
#'   when the offsets were right. Bias exceeded 2 Monte Carlo standard
#'   errors in 2 of 64 contrasts, by at most 0.011 SD.
#' - **With 30 per group,** conservative intervals: coverage up to 0.967
#'   and model standard errors 3.9% above the empirical ones on average.
#' - **Missing at random:** agreement with the complete-case analysis, as
#'   theory predicts (Carpenter et al., 2023, p. 256).
#' - **Departures that differ between the pretested groups:** the
#'   analyses that assume missing at random biased the sensitization
#'   contrast by 0.10 to 0.16 SD.
#'
#' @section Lifecycle:
#' Experimental. The study's pre-specified rule for validation, every
#' tolerance met in 90% of cells and in every cell with 60 or more per group,
#' was not met: 84 of 96 cells and 62 of 64.
#'
#' @param y_post Numeric posttest scores, with `NA` for missing posttests.
#' @param treat Treatment indicator coded 0/1 (or logical). Designs with
#'   several treatments are not supported; see [fit_solomon_glm()].
#' @param pretested Pretest indicator coded 0/1 (or logical).
#' @param y_pre Optional numeric pretest scores, missing by design for
#'   unpretested participants.
#' @param delta Offsets added to the imputed posttests, on the posttest
#'   scale: one number for all four groups, or four numbers for Groups 1-4
#'   (pretested treatment, pretested control, unpretested treatment,
#'   unpretested control). The default, 0, is the MAR analysis.
#' @param m Number of imputations. Default 100.
#' @param robust Covariance for each completed-data analysis: `"HC3"`
#'   (default) or `"none"`; see [fit_solomon_glm()].
#' @param conf_level Confidence level. Default 0.95.
#' @param seed Optional random-number seed. The global random number state is
#'   restored afterwards.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#'
#' @return An object of class `solomon_mi`, a list with:
#'   - `effects`: the pooled treatment contrasts, `ATE (avg over pretest)`,
#'     `Pretest x Treatment`, `Treatment | pretested`, and
#'     `Treatment | unpretested`, in the columns `contrast`, `estimate`,
#'     `std.error`, `statistic` (t), `df` (Barnard and Rubin's), `p.value`,
#'     `conf.low`, and `conf.high`, followed by the fraction of missing
#'     information `fmi` and the Monte Carlo standard error `mc_se`.
#'   - `conf_level`: the confidence level of the intervals.
#'   - `delta`: the offset added in each of the four groups.
#'   - `m`: the number of imputations.
#'   - `missing`: the posttests missing in each group (`group`, `n`,
#'     `missing`, and `proportion`).
#'   - `excluded`: the number of participants left out, because their
#'     pretest was missing or their treatment or pretest condition was not
#'     recorded, and `excluded_pretest`, how many of them are pretested
#'     participants without a pretest.
#'   - `n_missing_assignment`: how many of them lack `treat`, `pretested`, or
#'     both, named as in [fit_solomon_glm()]. The function gives the classed
#'     warning `solomonR_missing_assignment_warning` when there are any.
#'   - `estimates` and `std_errors`: the estimates and standard errors of
#'     each imputation, one row for each imputation and one column for each
#'     contrast.
#'   - `df_com`: the complete-data degrees of freedom of each contrast.
#'   - `robust`: the covariance of each completed-data analysis.
#'   - `hc3_leverage`: with `robust = "HC3"`, the row numbers of the
#'     participants whose leverage is 1, which leave the HC3 standard errors
#'     of the contrasts that depend on them undefined (see "Method"); empty
#'     when there are none. `NULL` with `robust = "none"`.
#'   - `pretest` (whether pretest scores were supplied) and `data` (the
#'     design indicators), which solomonR's own functions use.
#'
#'   The `effects` table, `conf_level`, and [`tidy()`][solomon_output],
#'   which returns the table, are the stable interface of the result; see
#'   [solomon_output].
#'
#' @references
#' Carpenter, J. R., Bartlett, J. W., Morris, T. P., Wood, A. M., Quartagno,
#' M., & Kenward, M. G. (2023). *Multiple imputation and its application*
#' (2nd ed.). Wiley. https://doi.org/10.1002/9781119756118
#'
#' Cro, S., Carpenter, J. R., & Kenward, M. G. (2019). Information-anchored
#' sensitivity analysis: Theory and application. *Journal of the Royal
#' Statistical Society Series A: Statistics in Society, 182*(2), 623–645.
#' https://doi.org/10.1111/rssa.12423
#'
#' Little, R. J., D'Agostino, R., Cohen, M. L., Dickersin, K., Emerson, S.
#' S., Farrar, J. T., Frangakis, C., Hogan, J. W., Molenberghs, G., Murphy,
#' S. A., Neaton, J. D., Rotnitzky, A., Scharfstein, D., Shih, W. J.,
#' Siegel, J. P., & Stern, H. (2012). The prevention and treatment of
#' missing data in clinical trials. *The New England Journal of Medicine,
#' 367*(14), 1355–1360. https://doi.org/10.1056/NEJMsr1203730
#'
#' van Buuren, S. (2018). *Flexible imputation of missing data* (2nd ed.).
#' CRC Press. https://doi.org/10.1201/9780429492259
#'
#' White, I. R., Horton, N. J., Carpenter, J., & Pocock, S. J. (2011).
#' Strategy for intention to treat analysis in randomised trials with missing
#' outcome data. *BMJ, 342*, Article d40. https://doi.org/10.1136/bmj.d40
#'
#' @seealso [tipping_point_solomon()], [check_solomon_missing()]
#'
#' @examples
#' d <- solomon_example
#' set.seed(82)
#' d$y_post[sample(nrow(d), 20)] <- NA
#'
#' # Missing at random.
#' fit_solomon_mi(y_post, treat, pretested, y_pre, m = 20, seed = 1, data = d)
#'
#' # Missing posttests in the treatment groups 3 points lower than MAR predicts.
#' fit_solomon_mi(y_post, treat, pretested, y_pre, delta = c(-3, 0, -3, 0),
#'                m = 20, seed = 1, data = d)
#'
#' @export
fit_solomon_mi <- function(y_post, treat, pretested, y_pre = NULL, delta = 0, m = 100,
                           robust = c("HC3", "none"), conf_level = 0.95, seed = NULL,
                           data = NULL) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre"),
    environment(), parent.frame()
  )
  .stop_ngroup_unsupported(treat, "fit_solomon_mi")
  robust <- match.arg(robust)
  .check_conf_level(conf_level)
  delta <- .mi_delta(delta)
  m <- as.integer(m)
  if (length(m) != 1L || is.na(m) || m < 2L) {
    stop("`m` must be a whole number of at least 2.", call. = FALSE)
  }
  d <- .mi_prepare(y_post, treat, pretested, y_pre)
  if (!is.null(seed)) withr::local_seed(seed)

  models <- .mi_models(d)
  # HC3 is refused for a group with a single participant, whose hat value
  # is 1, as fit_solomon_glm() refuses it (issue #173).
  if (robust == "HC3") {
    counts <- table(factor(d$treat, levels = c(1L, 0L), labels = c("treatment", "control")),
                    factor(d$pretested, levels = c(1L, 0L)))
    if (any(counts == 1)) .stop_hc3_singleton(.group_names(counts, counts == 1))
  }
  any_missing <- any(is.na(d$y_post))
  contrasts <- c("ATE (avg over pretest)", "Pretest x Treatment",
                 "Treatment | pretested", "Treatment | unpretested")
  est <- se <- matrix(NA_real_, m, 4L, dimnames = list(NULL, contrasts))
  des <- .mi_design(d, robust)
  if (any(des$leverage)) {
    .warn_hc3_leverage(d$rows[des$leverage], pretest = !is.null(d$y_pre), covariates = FALSE)
  }
  df_com <- rep(des$df, 4L)
  for (k in seq_len(m)) {
    y_k <- d$y_post
    for (j in 1:4) {
      if (!is.null(models[[j]])) {
        y_k[models[[j]]$rows_mis] <- .mi_draw(models[[j]]) + delta[[j]]
      }
    }
    fit_k <- .mi_analyze(des, y_k)
    est[k, ] <- fit_k$estimate
    se[k, ] <- fit_k$std.error
  }

  structure(
    list(
      effects = .effects_table(.rubin_pool(est, se, df_com, conf_level, any_missing)),
      delta = delta,
      m = m,
      missing = .mi_missing_table(d),
      excluded = d$excluded,
      excluded_pretest = d$excluded_pretest,
      n_missing_assignment = d$missing_assignment,
      pretest = !is.null(d$y_pre),
      estimates = est,
      std_errors = se,
      df_com = stats::setNames(df_com, contrasts),
      robust = robust,
      hc3_leverage = if (robust == "HC3") d$rows[des$leverage],
      conf_level = conf_level,
      data = data.frame(treat = d$treat, pretested = d$pretested)
    ),
    class = "solomon_mi"
  )
}

#' @export
print.solomon_mi <- function(x, digits = 3, ...) {
  cat("Solomon analysis with multiply imputed posttests (m = ", x$m, ")\n", sep = "")
  cat("Imputation: normal linear model in each group",
      if (x$pretest) ", on the pretest in the pretested groups" else "", "\n", sep = "")
  if (all(x$delta == 0)) {
    cat("Assumption: missing at random (delta = 0)\n")
  } else {
    cat("Offsets added to imputed posttests:\n")
    cat(sprintf("  %-22s %s\n", paste0(names(x$delta), ":"), format(x$delta, digits = digits)),
        sep = "")
  }
  miss <- x$missing
  cat("Missing posttests: ",
      paste(sprintf("%d of %d (%s)", miss$missing, miss$n, miss$group), collapse = "; "),
      "\n", sep = "")
  if (x$excluded > 0L) {
    cat("Excluded participants: ", x$excluded, "\n", sep = "")
    # Fits made by earlier versions do not say how many of them are
    # pretested participants without a pretest.
    if (isTRUE(x$excluded_pretest > 0L)) {
      cat(.excluded_pretest_lines(x$excluded_pretest, of = x$excluded), sep = "\n")
    }
  }
  cat("Pooling: Rubin's rules; Barnard-Rubin degrees of freedom; ",
      if (x$robust == "HC3") "HC3 standard errors" else "model-based standard errors",
      "\n\n", sep = "")
  eff <- x$effects
  tab <- data.frame(
    Contrast = eff$contrast,
    Estimate = round(eff$estimate, digits),
    SE = round(eff$std.error, digits),
    df = round(eff$df, 1),
    t = round(eff$statistic, 2),
    # NA for a contrast whose HC3 standard error is undefined (issue #173).
    p = ifelse(is.na(eff$p.value), "NA",
               ifelse(eff$p.value < .001, "<.001", sprintf("%.3f", eff$p.value))),
    CI = sprintf("[%s, %s]", format(round(eff$conf.low, digits), nsmall = digits),
                 format(round(eff$conf.high, digits), nsmall = digits)),
    FMI = round(eff$fmi, 2),
    check.names = FALSE
  )
  names(tab)[7] <- sprintf("%s%% CI", format(100 * x$conf_level))
  print(tab, row.names = FALSE, right = FALSE)
  cat(sprintf("\nLargest Monte Carlo SE from the finite m: %s\n",
              format(max(eff$mc_se), digits = 2)))
  # Participants left out for a missing treatment or pretest assignment
  # (issue #213).
  .missing_assignment_output(x)
  invisible(x)
}


# ---- Tipping point ----------------------------------------------------------------

.tipping_groups <- list(
  all = 1:4, treatment = c(1L, 3L), control = c(2L, 4L),
  pretested = 1:2, unpretested = 3:4
)

#' Tipping-point analysis for missing posttests
#'
#' `r lifecycle::badge("experimental")`
#' Repeats [fit_solomon_mi()] over a range of offsets added to the imputed
#' posttests of chosen Solomon groups, and reports the smallest offset in
#' each direction at which the conclusion about a contrast changes. White et
#' al. (2011, "Perform Sensitivity Analyses" section, para. 1) suggest
#' reporting "how large an amount should be added to or
#' subtracted from imputed outcomes" without changing the interpretation, and
#' Little et al. (2012, p. 1358) call a finding robust if it holds over the
#' plausible offsets.
#'
#' **Which groups.** Offsets confined to some groups test different
#' departures from missing at random. Offsets in the treatment groups
#' (`groups = "treatment"`) bear on the treatment effect. Offsets that differ
#' between the pretested and unpretested groups, for example in the
#' pretested treatment group alone (`groups = 1`), bear on the sensitization
#' contrast.
#'
#' **What counts as a change.** The conclusion is one of three: the
#' confidence interval of the contrast lies above 0, lies below 0, or includes
#' 0. An estimate that is significant on the other side of 0 is therefore a
#' change, as is one that gains or loses its significance. With offsets far
#' apart, the estimate can go from one side of 0 to the other between two of
#' them, without a nonsignificant offset in between.
#'
#' **The pretest center.** The contrasts followed are the treatment
#' contrasts, which do not depend on the pretest center of
#' [fit_solomon_glm()]. As in [fit_solomon_mi()], the imputations embody the
#' `"observed"` center in the pretested groups: at offset 0 they assume that
#' the pretested participants' posttests are missing at random given the
#' pretest (issue #135).
#'
#' **Pretested participants without a pretest.** As [fit_solomon_mi()] does,
#' the analysis leaves them out, with a warning, and the print says how many;
#' the linear, logistic, and Poisson fits of [fit_solomon_glm()] keep them by
#' default. For the contrasts that use the pretested groups, leaving them
#' out assumes that losing the pretest depended at most on the pretest and
#' the condition (Carpenter & Smuk, 2021, Table 2), and the result describes
#' the pretested participants with a pretest; see "Pretested participants
#' without a pretest" in [fit_solomon_glm()].
#'
#' **Common random numbers.** Every offset uses the same imputation draws,
#' so the estimates change smoothly with the offset. The location of the
#' tipping point still carries Monte Carlo error from the imputations: in
#' the worked example on `mai2020`, the tipping point for sensitization
#' ranged from 0.1 to 0.5 standard deviations across seeds with 100
#' imputations and was 0.3 with 2,000. Before reporting a tipping point,
#' increase `m` or compare a few seeds.
#'
#' **HC3 at leverage 1.** Under HC3, a contrast that depends on a
#' participant whose leverage is 1 has no standard error and no p-value
#' (see [fit_solomon_mi()]), so following it stops with an error.
#'
#' @section Lifecycle:
#' Experimental, with [fit_solomon_mi()], whose validation study it shares.
#'
#' @inheritParams fit_solomon_mi
#' @param contrast The Solomon contrast to follow. Default is the average
#'   treatment effect.
#' @param groups The groups whose imputed posttests are shifted: `"all"`
#'   (default), `"treatment"`, `"control"`, `"pretested"`, `"unpretested"`,
#'   or group numbers (1 pretested treatment, 2 pretested control, 3
#'   unpretested treatment, 4 unpretested control).
#' @param deltas Offsets to try, on the posttest scale. The default is 21
#'   values from -1 to 1 pooled within-group standard deviations of the
#'   observed posttests. Zero is always included.
#' @param alpha Significance level that defines the conclusion. Default 0.05.
#' @param m Number of imputations for each offset. Default 100.
#' @param seed Optional random-number seed. When `NULL`, one is drawn so that
#'   every offset uses the same imputations.
#'
#' @return An object of class `solomon_tipping`, a list with:
#'   - `results`: one row for each offset, in the columns `delta` (the
#'     offset in posttest units), `delta_sd` (the offset in standard
#'     deviations), and then the pooled result in the columns of
#'     `fit_solomon_mi()$effects`: `contrast`, `estimate`, `std.error`,
#'     `statistic`, `df`, `p.value`, `conf.low`, and `conf.high`, followed
#'     by `significant` (whether `p.value` is below `alpha`).
#'   - `tipping`: the smallest negative and positive offsets at which the
#'     conclusion differs from the one under MAR (see "What counts as a
#'     change"), `NA` when it does not change within the range; and
#'     `tipping_sd`, the same in standard deviations.
#'   - `conf_level`: the confidence level of the intervals, 1 - `alpha`.
#'   - `contrast`, `groups` (the groups shifted), `alpha`, `m`, `seed`, and
#'     `robust`: the settings used.
#'   - `sd`: the pooled within-group standard deviation of the observed
#'     posttests.
#'   - `missing`: the posttests missing in each group, and `excluded` and
#'     `excluded_pretest`, the numbers of participants left out, as in
#'     [fit_solomon_mi()].
#'   - `n_missing_assignment`: the number of participants left out because
#'     `treat`, `pretested`, or both are missing, named as in
#'     [fit_solomon_glm()]. The function gives the classed warning
#'     `solomonR_missing_assignment_warning` when there are any.
#'   - `pretest` (whether pretest scores were supplied) and `data` (the
#'     design indicators), which solomonR's own functions use.
#'
#'   `results` has the columns and the labels of an effects table, and
#'   [`tidy()`][solomon_output] returns it. See [solomon_output] for the
#'   columns, the labels, and the parts of a result that are stable.
#'
#' @references
#' Carpenter, J. R., & Smuk, M. (2021). Missing data: A statistical framework
#' for practice. *Biometrical Journal, 63*(5), 915–947.
#' https://doi.org/10.1002/bimj.202000196
#'
#' Little, R. J., D'Agostino, R., Cohen, M. L., Dickersin, K., Emerson, S.
#' S., Farrar, J. T., Frangakis, C., Hogan, J. W., Molenberghs, G., Murphy,
#' S. A., Neaton, J. D., Rotnitzky, A., Scharfstein, D., Shih, W. J.,
#' Siegel, J. P., & Stern, H. (2012). The prevention and treatment of
#' missing data in clinical trials. *The New England Journal of Medicine,
#' 367*(14), 1355–1360. https://doi.org/10.1056/NEJMsr1203730
#'
#' White, I. R., Horton, N. J., Carpenter, J., & Pocock, S. J. (2011).
#' Strategy for intention to treat analysis in randomised trials with missing
#' outcome data. *BMJ, 342*, Article d40. https://doi.org/10.1136/bmj.d40
#'
#' @seealso [fit_solomon_mi()], [plot_tipping_point()]
#'
#' @examples
#' d <- solomon_example
#' set.seed(82)
#' d$y_post[sample(nrow(d), 20)] <- NA
#' tipping_point_solomon(y_post, treat, pretested, y_pre, groups = "treatment",
#'                       deltas = seq(-10, 10, by = 2.5), m = 10, seed = 1, data = d)
#'
#' @export
tipping_point_solomon <- function(y_post, treat, pretested, y_pre = NULL,
                                  contrast = "ATE (avg over pretest)", groups = "all",
                                  deltas = NULL, alpha = 0.05, m = 100,
                                  robust = c("HC3", "none"), seed = NULL, data = NULL) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre"),
    environment(), parent.frame()
  )
  .stop_ngroup_unsupported(treat, "tipping_point_solomon")
  robust <- match.arg(robust)
  valid <- c("ATE (avg over pretest)", "Pretest x Treatment",
             "Treatment | pretested", "Treatment | unpretested")
  if (length(contrast) != 1L || !contrast %in% valid) {
    stop("`contrast` must be one of: ", paste(sprintf("\"%s\"", valid), collapse = ", "), ".",
         call. = FALSE)
  }
  if (!is.numeric(alpha) || length(alpha) != 1L || alpha <= 0 || alpha >= 0.5) {
    stop("`alpha` must be a single number between 0 and 0.5.", call. = FALSE)
  }
  shifted <- if (is.character(groups)) {
    if (length(groups) != 1L || !groups %in% names(.tipping_groups)) {
      stop("`groups` must be one of ", paste(sprintf("\"%s\"", names(.tipping_groups)), collapse = ", "),
           ", or group numbers from 1 to 4.", call. = FALSE)
    }
    .tipping_groups[[groups]]
  } else {
    if (!is.numeric(groups) || !length(groups) || any(!groups %in% 1:4) || anyDuplicated(groups)) {
      stop("Group numbers in `groups` must be distinct values from 1 to 4.", call. = FALSE)
    }
    sort(as.integer(groups))
  }
  pattern <- as.numeric(1:4 %in% shifted)

  # The scale for reporting offsets: the pooled within-group SD of the
  # observed posttests.
  d <- .mi_prepare(y_post, treat, pretested, y_pre)
  obs <- !is.na(d$y_post)
  resid <- d$y_post[obs] - stats::ave(d$y_post[obs], d$group[obs])
  sd_pooled <- sqrt(sum(resid^2) / (sum(obs) - length(unique(d$group[obs]))))

  if (is.null(deltas)) deltas <- seq(-1, 1, by = 0.1) * sd_pooled
  if (!is.numeric(deltas) || !length(deltas) || any(!is.finite(deltas))) {
    stop("`deltas` must be finite numbers.", call. = FALSE)
  }
  deltas <- sort(unique(c(0, deltas)))
  if (is.null(seed)) seed <- sample.int(.Machine$integer.max, 1L)

  # Every offset has the same design. Under HC3, the warning about
  # participants whose leverage is 1 (issue #173) is given once, with their
  # row numbers in the data as given rather than among the participants
  # kept; and a contrast that depends on them has no p-value, and so no
  # conclusion to follow.
  warned <- FALSE
  rows <- lapply(deltas, function(delta) {
    fit <- withCallingHandlers(
      fit_solomon_mi(d$y_post, d$treat, d$pretested, d$y_pre, delta = delta * pattern,
                     m = m, robust = robust, conf_level = 1 - alpha, seed = seed),
      solomonR_hc3_leverage_warning = function(w) invokeRestart("muffleWarning")
    )
    leverage <- d$rows[fit$hc3_leverage]
    if (length(leverage) && !warned) {
      warned <<- TRUE
      .warn_hc3_leverage(leverage, pretest = !is.null(d$y_pre), covariates = FALSE)
    }
    row <- fit$effects[fit$effects$contrast == contrast, ]
    if (length(leverage) && is.na(row$std.error)) {
      stop(
        "The HC3 standard error of ", contrast, " is undefined: the contrast depends on ",
        "a participant whose leverage is 1 (", .hc3_rows_phrase(leverage),
        "), so it has no p-value and no conclusion to follow. Use ",
        "`robust = \"none\"`, or follow another contrast.",
        call. = FALSE
      )
    }
    row
  })
  res <- do.call(rbind, rows)
  # The columns of an effects table (issue #110), indexed by the offset.
  res <- data.frame(delta = deltas, delta_sd = deltas / sd_pooled,
                    res[, .solomon_effect_columns],
                    significant = res$p.value < alpha, row.names = NULL,
                    stringsAsFactors = FALSE)
  res <- .effects_table(res, keys = c("delta", "delta_sd"))

  tipping <- .tipping_change(res)

  structure(
    list(
      results = res,
      tipping = tipping,
      tipping_sd = tipping / sd_pooled,
      contrast = contrast,
      groups = .solomon_group_labels[shifted],
      alpha = alpha,
      # The level of the intervals in `results`, under the name every
      # result with a table of contrasts uses (issue #110).
      conf_level = 1 - alpha,
      m = m,
      seed = seed,
      sd = sd_pooled,
      robust = robust,
      pretest = !is.null(d$y_pre),
      data = data.frame(treat = d$treat, pretested = d$pretested),
      missing = .mi_missing_table(d),
      n_missing_assignment = d$missing_assignment,
      # As in fit_solomon_mi(): the participants left out, and those of them
      # who are pretested and have no pretest (issue #142).
      excluded = d$excluded,
      excluded_pretest = d$excluded_pretest
    ),
    class = "solomon_tipping"
  )
}

# The conclusion at each offset of a tipping-point analysis: 1 or -1 when the
# interval lies above or below 0, and 0 when it includes 0.
.tipping_conclusion <- function(r) ifelse(r$significant, sign(r$estimate), 0)

# The first offset tried in each direction whose conclusion is not the one at
# offset 0, NA where there is none. A significant estimate of the other sign is
# another conclusion: comparing the significance alone passes over a reversal
# between two offsets (review 1 of the analysis figures, issue #198).
.tipping_change <- function(r) {
  conclusion <- .tipping_conclusion(r)
  base <- conclusion[r$delta == 0]
  first <- function(side) {
    changed <- r$delta[sign(r$delta) == side & conclusion != base]
    if (length(changed)) changed[which.min(abs(changed))] else NA_real_
  }
  c(negative = first(-1), positive = first(1))
}

.mi_missing_table <- function(d) {
  n <- tabulate(d$group, 4L)
  n_missing <- tabulate(d$group[is.na(d$y_post)], 4L)
  data.frame(group = .solomon_group_labels, n = n, missing = n_missing,
             proportion = n_missing / n, stringsAsFactors = FALSE)
}

#' @export
print.solomon_tipping <- function(x, digits = 3, ...) {
  cat("Tipping-point analysis for missing posttests (m = ", x$m, " per offset)\n", sep = "")
  cat("Contrast: ", x$contrast, "\n", sep = "")
  cat("Offsets added to imputed posttests in: ", paste(x$groups, collapse = ", "), "\n", sep = "")
  cat(sprintf("Offset scale: pooled within-group SD of observed posttests = %s\n",
              format(x$sd, digits = digits)))
  # As print.solomon_mi() says it, with what it assumes for the treatment
  # contrasts, the only ones followed here.
  if (isTRUE(x$excluded > 0L)) {
    cat("Excluded participants: ", x$excluded, "\n", sep = "")
    if (isTRUE(x$excluded_pretest > 0L)) {
      cat(.excluded_pretest_lines(x$excluded_pretest, of = x$excluded, treatment = TRUE), sep = "\n")
    }
  }
  cat("\n")
  r <- x$results
  tab <- data.frame(
    Offset = round(r$delta, digits),
    `Offset (SD)` = round(r$delta_sd, 2),
    Estimate = round(r$estimate, digits),
    CI = sprintf("[%s, %s]", format(round(r$conf.low, digits), nsmall = digits),
                 format(round(r$conf.high, digits), nsmall = digits)),
    p = ifelse(r$p.value < .001, "<.001", sprintf("%.3f", r$p.value)),
    check.names = FALSE
  )
  names(tab)[4] <- sprintf("%s%% CI", format(100 * (1 - x$alpha)))
  print(tab, row.names = FALSE, right = FALSE)
  base <- r[r$delta == 0, ]
  cat(sprintf("\nUnder MAR (offset 0): p %s, %s at alpha = %s.\n",
              if (base$p.value < .001) "< .001" else sprintf("= %.3f", base$p.value),
              if (base$significant) "significant" else "not significant", format(x$alpha)))
  for (side in c("negative", "positive")) {
    tp <- x$tipping[[side]]
    cat(if (is.na(tp)) {
      sprintf("No change in the conclusion over the %s offsets tried.\n", side)
    } else if (base$significant && r$significant[r$delta == tp]) {
      sprintf("The conclusion reverses at an offset of %s (%s SD): significant, with the opposite sign.\n",
              format(round(tp, digits)), format(round(x$tipping_sd[[side]], 2)))
    } else {
      sprintf("The conclusion changes at an offset of %s (%s SD).\n",
              format(round(tp, digits)), format(round(x$tipping_sd[[side]], 2)))
    })
  }
  .missing_assignment_output(x)
  invisible(x)
}

#' Plot a tipping-point analysis
#'
#' `r lifecycle::badge("experimental")`
#' Plots the pooled estimate of a Solomon contrast, with its confidence
#' interval, against the offset added to the imputed posttests, from
#' [tipping_point_solomon()]. Dashed lines mark the offsets at which the
#' conclusion changes, and a dotted line marks offset 0, where the posttests
#' are assumed to be missing at random (MAR). The upper axis gives the offsets
#' in pooled within-group standard deviations of the observed posttests.
#'
#' @details
#' **Where the dashed lines stand.** `tipping$tipping` is the first offset
#' *tried* at which the conclusion differs from the one under MAR, so the
#' change itself lies between that offset and the one tried before it. The
#' conclusion changes where a confidence limit reaches 0, and the dashed line
#' stands where that limit does, by linear interpolation between those two
#' offsets. The caption names the two offsets and the interpolated value. When
#' the estimate is significant at both offsets with opposite signs, both
#' limits reach 0 between them; each has a dashed line, and the caption says
#' that the conclusion reverses.
#'
#' **Where the label "MAR" stands.** Beside the dotted line, on the side with
#' more offsets, unless a dashed line there is so near that it would run through
#' the label. With a dashed line that near on both sides there is no room for
#' the label, and only the caption says what the dotted line is.
#'
#' **Why a straight line.** Every offset uses the same imputation draws, so
#' the completed posttests of imputation *k* are \eqn{y_k + \delta v}{y_k +
#' delta v}, where *v* is 1 for an imputed posttest of a shifted group and 0
#' otherwise. Each contrast is a linear function of the posttests, so each
#' estimate, and their mean, is exactly linear in the offset \eqn{\delta}{delta}.
#' The confidence limits are not. The slope is the same in every imputation, so
#' the between-imputation variance does not depend on the offset, but the
#' within-imputation variance is a quadratic function of it, and the degrees of
#' freedom change with both. The interpolated crossing is therefore an
#' approximation, better the closer the offsets tried are to each other. In 40
#' simulated data sets it was within 0.001 standard deviations of the exact
#' crossing with offsets 0.1 standard deviations apart, the default spacing,
#' and within 0.01 with offsets 0.5 apart. In 20 more data sets each, the
#' error was at most 0.004 with offsets 1 standard deviation apart and 0.023
#' with offsets 2 apart, reversals included.
#'
#' **Monte Carlo error.** The crossing also carries the error of a finite
#' number of imputations, which is often larger (see
#' [tipping_point_solomon()], "Common random numbers").
#'
#' The alternative text of the figure (`ggplot2::get_alt_text()`) gives the
#' estimate, its interval, and its p-value under MAR, the estimates at the
#' first and last offsets, and the offsets at which the conclusion changes.
#'
#' @param tipping A result from [tipping_point_solomon()].
#' @return A ggplot object.
#' @seealso [tipping_point_solomon()]
#' @examples
#' d <- solomon_example
#' set.seed(82)
#' d$y_post[sample(nrow(d), 20)] <- NA
#' tp <- tipping_point_solomon(y_post, treat, pretested, y_pre, groups = "treatment",
#'                             deltas = seq(-10, 10, by = 2.5), m = 10, seed = 1, data = d)
#' plot_tipping_point(tp)
#' @export
plot_tipping_point <- function(tipping) {
  if (!inherits(tipping, "solomon_tipping")) {
    stop("`tipping` must come from tipping_point_solomon().", call. = FALSE)
  }
  r <- tipping$results
  crossings <- .tipping_crossings(tipping)
  mar <- .tipping_mar_label(r$delta, crossings$crossing)
  level <- format(100 * (1 - tipping$alpha))
  groups <- if (length(tipping$groups) == 4L) "all four groups" else paste(tipping$groups, collapse = ", ")
  p <- ggplot2::ggplot(r, ggplot2::aes(x = delta, y = estimate)) +
    ggplot2::geom_ribbon(ggplot2::aes(ymin = conf.low, ymax = conf.high), alpha = 0.2) +
    ggplot2::geom_hline(yintercept = 0, colour = "grey40") +
    ggplot2::geom_vline(xintercept = 0, linetype = "dotted", colour = "grey40") +
    (if (!is.na(mar$hjust)) {
      ggplot2::annotate("text", x = 0, y = Inf, label = "MAR", hjust = mar$hjust, vjust = 1.4, size = 3.3)
    }) +
    # A line through one offset would only give a message of ggplot2.
    (if (nrow(r) > 1L) ggplot2::geom_line()) +
    ggplot2::geom_point(ggplot2::aes(shape = significant)) +
    ggplot2::scale_shape_manual(values = c(`FALSE` = 1, `TRUE` = 19),
                                labels = c(`FALSE` = "No", `TRUE` = "Yes"),
                                name = sprintf("p < %s", sub("^0", "", format(tipping$alpha)))) +
    ggplot2::scale_x_continuous(
      labels = .analysis_minus_labels, expand = ggplot2::expansion(mult = mar$expand),
      sec.axis = ggplot2::sec_axis(~ . / tipping$sd, labels = .analysis_minus_labels,
                                   name = "Offset in SDs of the observed posttests")
    ) +
    ggplot2::scale_y_continuous(labels = .analysis_minus_labels) +
    ggplot2::labs(
      # The title of the axis is centered on the panel, which is narrower than
      # the figure by the y axis and the key.
      x = .wrap_figure_text(sprintf("Offset added to the imputed posttests, in posttest units (%s)", groups),
                            .figure_subtitle_size, 5.3),
      y = "Pooled estimate (posttest units)",
      title = .wrap_figure_text(paste("Tipping-point analysis:", tipping$contrast), 14.4),
      subtitle = .wrap_figure_text(
        sprintf("Pooled (Rubin) %s%% confidence intervals; m = %d imputations per offset", level, tipping$m),
        .figure_subtitle_size
      ),
      # A no-break space keeps the words around it on one line.
      caption = gsub("\u00a0", " ", fixed = TRUE,
                     .wrap_figure_text(.tipping_caption(tipping, crossings), .figure_caption_size)),
      alt = .tipping_alt(tipping, crossings, groups, level)
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    .analysis_text_theme()
  # A ribbon through one offset has no width.
  if (nrow(r) == 1L) {
    p <- p + ggplot2::geom_linerange(ggplot2::aes(ymin = conf.low, ymax = conf.high))
  }
  if (nrow(crossings)) {
    p <- p + ggplot2::geom_vline(xintercept = crossings$crossing, linetype = "dashed")
  }
  p
}

# Where the label of offset 0 stands: `hjust`, NA for no label, and `expand`,
# the space left and right of the offsets as a share of their range (ggplot2's
# default is 0.05). The label and its gaps take 0.4 of the 5 inches the offsets
# have in a figure 7 inches wide, less than a tenth of their range. So a side
# has room when no dashed line stands within a tenth of the range (m2 of review
# 2 of the analysis figures, issue #198), and of two such sides the one with
# more offsets is taken. Where the panel ends too near, as with offsets in one
# direction only, it is widened.
.tipping_mar_label <- function(delta, crossing) {
  need <- 0.1 * diff(range(delta))
  offsets <- c(right = max(delta), left = -min(delta))
  nearest <- c(right = min(crossing[crossing > 0], Inf), left = min(-crossing[crossing < 0], Inf))
  side <- names(which.max(offsets[nearest >= need]))
  expand <- c(left = 0.05, right = 0.05)
  if (!length(side)) return(list(hjust = NA_real_, expand = unname(expand)))
  if (need > 0) expand[side] <- max(0.05, (need - offsets[[side]]) / diff(range(delta)))
  list(hjust = if (side == "right") -0.2 else 1.2, expand = unname(expand))
}

# Where the conclusion of a tipping-point analysis changes, one row for each
# limit that reaches 0 on the way: `before`, the last offset tried with the
# conclusion under MAR; `after`, the first with another; `limit`, the
# confidence limit that reaches 0 between them; `crossing`, where a straight
# line between its two values does (T1 of issue #198); and `reversed`, whether
# the estimate is significant at both offsets, with opposite signs. A contrast
# is significant when its interval excludes 0, so between a significant and a
# nonsignificant offset exactly one limit passes 0: the lower one when the
# significant estimate is positive. In a reversal both do, first the one
# nearer to 0 at `before`. The change is found from `results`, so an object
# saved before a reversal counted as one is drawn right too.
.tipping_crossings <- function(tipping) {
  r <- tipping$results
  change <- .tipping_change(r)
  rows <- lapply(change[!is.na(change)], function(after) {
    outward <- r[sign(r$delta) %in% c(0, sign(after)), , drop = FALSE]
    outward <- outward[order(abs(outward$delta)), , drop = FALSE]
    i <- match(after, outward$delta)
    pair <- outward[c(i - 1L, i), ]
    reversed <- all(pair$significant)
    limits <- c("conf.low", "conf.high")
    if (pair$estimate[pair$significant][1] < 0) limits <- rev(limits)
    if (!reversed) limits <- limits[1]
    do.call(rbind, lapply(limits, function(limit) {
      value <- pair[[limit]]
      data.frame(before = pair$delta[1], after = after, limit = limit,
                 crossing = pair$delta[1] + diff(pair$delta) * value[1] / (value[1] - value[2]),
                 reversed = reversed)
    }))
  })
  if (!length(rows)) {
    return(data.frame(before = numeric(0), after = numeric(0), limit = character(0),
                      crossing = numeric(0), reversed = logical(0)))
  }
  out <- do.call(rbind, rows)
  row.names(out) <- NULL
  out
}

# Offsets in the text of the figure: three significant digits, more for
# numbers of 1,000 and above.
.tipping_offset <- function(x) {
  .analysis_minus(trimws(formatC(x, digits = 3, format = "fg", big.mark = ",")))
}

# The rows of .tipping_crossings() by direction, in their order.
.tipping_by_direction <- function(crossings) {
  split(crossings, factor(crossings$after, unique(crossings$after)))
}

.tipping_caption <- function(tipping, crossings) {
  r <- tipping$results
  sds <- function(x) sprintf("%s SD", .analysis_number(x / tipping$sd))
  change <- if (nrow(crossings)) {
    # The line is where the limit reaches 0; the offsets are those tried on
    # either side of it. The parenthesis is shorter than a line and is kept on
    # one, by no-break spaces.
    each <- vapply(.tipping_by_direction(crossings), function(x) {
      within <- sprintf("(%s; %sbetween %s and %s, the offsets tried)", paste(sds(x$crossing), collapse = " and "),
                        if (nrow(x) > 1L) "both " else "", .tipping_offset(x$before[1]), .tipping_offset(x$after[1]))
      paste(paste(.tipping_offset(x$crossing), collapse = " and "), gsub(" ", "\u00a0", within, fixed = TRUE))
    }, character(1))
    turned <- unique(crossings[crossings$reversed, c("before", "after")])
    c(
      sprintf("Dashed line%s: a confidence limit reaches 0, and the conclusion changes, at about %s, by linear interpolation.",
              if (nrow(crossings) > 1L) "s" else "", paste(each, collapse = " and ")),
      sprintf("The conclusion reverses between %s and %s: significant at both, with opposite signs.",
              .tipping_offset(turned$before), .tipping_offset(turned$after))
    )
  } else if (nrow(r) == 1L) {
    "Only offset 0 was tried: the figure does not show when the conclusion would change."
  } else {
    sprintf("The conclusion is the same at every offset tried, from %s to %s (%s to %s).",
            .tipping_offset(min(r$delta)), .tipping_offset(max(r$delta)),
            .analysis_number(min(r$delta) / tipping$sd), sds(max(r$delta)))
  }
  c(
    change,
    "Dotted line: offset 0, which assumes that posttests are missing at random (MAR).",
    "Near a boundary, the conclusion can depend on the seed at small m: raise m or compare seeds.",
    if (!is.null(tipping$missing)) {
      miss <- tipping$missing
      paste0("Missing posttests: ",
             paste(sprintf("%s %d of %d (%.0f%%)", miss$group, as.integer(miss$missing),
                           as.integer(miss$n), 100 * miss$proportion), collapse = "; "), ".")
    }
  )
}

# The alternative text. The estimates are linear in the offset, so the three
# given here, at the first offset, at 0, and at the last, give all of them.
.tipping_alt <- function(tipping, crossings, groups, level) {
  r <- tipping$results
  mar <- r[r$delta == 0, ]
  first <- r[1, ]
  last <- r[nrow(r), ]
  # Two decimals, or more when the posttests are in small units.
  number <- function(x) .analysis_number(x, max(2, 2 - floor(log10(tipping$sd))))
  under_mar <- sprintf("At offset 0, missing at random, the estimate is %s, %s%% CI [%s, %s], %s.",
                       number(mar$estimate), level, number(mar$conf.low), number(mar$conf.high),
                       .apa_p(mar$p.value, md = FALSE))
  if (nrow(r) == 1L) {
    return(paste(
      sprintf("Point plot of the pooled estimate of %s, with its %s%% confidence interval, at offset 0, the only one tried.",
              tipping$contrast, level),
      under_mar
    ))
  }
  trend <- if (abs(last$estimate - first$estimate) < 1e-8 * max(1, abs(first$estimate))) {
    "does not change"
  } else {
    paste(if (last$estimate > first$estimate) "rises" else "falls", "in a straight line")
  }
  alpha <- sub("^0", "", format(tipping$alpha))
  paste(c(
    sprintf(paste0(
      "Line plot of the pooled estimate of %s, with its %s%% confidence band, against the offset added ",
      "to the imputed posttests (%s)."
    ), tipping$contrast, level, groups),
    under_mar,
    sprintf("The estimate %s from %s at an offset of %s to %s at %s.", trend, number(first$estimate),
            .tipping_offset(first$delta), number(last$estimate), .tipping_offset(last$delta)),
    if (nrow(crossings)) {
      vapply(.tipping_by_direction(crossings), function(x) {
        at <- paste(sprintf("%s (%s SD)", .tipping_offset(x$crossing), .analysis_number(x$crossing / tipping$sd)),
                    collapse = " and ")
        if (x$reversed[1]) {
          sprintf(paste("At offsets of %s and %s it is significant at the %s level with opposite signs;",
                        "dashed lines mark where its confidence limits reach 0 between them, at about %s."),
                  .tipping_offset(x$before[1]), .tipping_offset(x$after[1]), alpha, at)
        } else {
          sprintf("It %s significant at the %s level at an offset of about %s, marked by a dashed line.",
                  if (mar$significant) "is no longer" else "becomes", alpha, at)
        }
      }, character(1))
    } else {
      sprintf("The p-value is %s at every offset tried.",
              if (mar$significant) paste("below", alpha) else paste(alpha, "or more"))
    }
  ), collapse = " ")
}
