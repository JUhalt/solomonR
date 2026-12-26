# Global fit indices. A saturated model (df = 0) fits perfectly by
# construction, so its CFI, RMSEA, and SRMR are not diagnostic; with a
# robust estimator lavaan also warns that the robust versions are NA. They
# are therefore not requested for saturated models.
.sem_fit_measures <- function(fit) {
  df <- try(unname(lavaan::fitMeasures(fit, "df")), silent = TRUE)
  if (inherits(df, "try-error")) return(c(cfi = NA, rmsea = NA, srmr = NA, df = NA))
  if (isTRUE(df == 0)) return(c(cfi = NA, rmsea = NA, srmr = NA, df = 0))
  fm <- try(lavaan::fitMeasures(fit, c("cfi", "rmsea", "srmr", "df")), silent = TRUE)
  if (inherits(fm, "try-error")) c(cfi = NA, rmsea = NA, srmr = NA, df = df) else fm
}

# The estimators that fit_solomon_sem(), fit_solomon_sem_latent(), and
# invariance_solomon() accept (issue #133): MLR and ML, the estimators of
# the validation protocols. The protocol posted on issue #117 restricts
# fit_solomon_sem() to them. The amendment of October 9, 2026, on issue #55
# studies the latent contrasts of fit_solomon_sem_latent() under both. In
# the invariance check it plans to validate, the test does not depend on
# `estimator`: the scaled difference (Satorra & Bentler, 2001) is always
# computed from MLR fits, and among the tests compared is the unscaled
# difference from the same fits, which equals the difference of ML fits.
# invariance_solomon() accepts the estimators of fit_solomon_sem_latent(),
# which runs it. Of the other lavaan estimators, MLM and MLMV cannot be
# fitted with missing = "fiml", lavaan failed to estimate the package's
# models with RBM (#117, #55), and those that can be fitted would be
# fitted, labeled, and reported without validation. As in lavaan, the name
# is matched without regard to case; it is returned in upper case and
# without names, as the fits store and print it, since report_solomon()
# compares the stored name with "MLR".
#
# The error cites no issue numbers (issue #161). It points to the help page
# of the function called, `fun`, whose argument `estimator` gives that
# function's reason, since fit_solomon_sem() and fit_solomon_sem_latent()
# have different validation protocols.
.sem_estimators <- c("MLR", "ML")

.check_sem_estimator <- function(estimator, fun) {
  one <- is.character(estimator) && length(estimator) == 1L && !is.na(estimator)
  if (!one || !toupper(estimator) %in% .sem_estimators) {
    stop(sprintf(paste0(
      "`estimator` must be \"MLR\" or \"ML\" (in upper or lower case), %s. These are the ",
      "two estimators that solomonR plans to validate; see ?%s. Other estimators can be ",
      "fitted with lavaan directly."
    ), if (one) {
      # Quoted and escaped, so that spaces and control characters show.
      paste("not", encodeString(unname(estimator), quote = "\""))
    } else {
      "given as a single, non-missing character string"
    }, fun), call. = FALSE)
  }
  unname(toupper(estimator))
}

# Whether a lavaan fit has a scaled test statistic: a test with a scaling
# factor (issue #130). A second test in the list is not enough: since lavaan
# 0.7-3 a maximum likelihood fit also carries Browne's residual test, which
# scales nothing. A saturated MLR model has a scaling factor of NA, and its
# test is still the scaled one.
.sem_scaled <- function(fit) {
  tests <- lavaan::lavInspect(fit, "test")
  any(vapply(tests, function(x) !is.null(x$scaling.factor), logical(1)))
}

# The Solomon contrasts as lavaan defined parameters (":=") of the group
# means mu_P1, mu_P0, mu_U1, and mu_U0 (issue #110). Inside the model syntax
# they have the short names below; the effects tables that the SEM functions
# return use the labels of every other fit, so nothing downstream translates
# them.
.sem_defined_names <- c(
  ATE = "ATE (avg over pretest)",
  Sens = "Pretest x Treatment",
  Pre_Eff = "Treatment | pretested",
  Unpre_Eff = "Treatment | unpretested",
  Pretest_C = "Pretest effect | control",
  Pretest_T = "Pretest effect | treated",
  Pretest_Main = "Pretest main effect"
)

# The labels that the SEM functions returned before 1.0.0 (issue #110).
# Nothing translates them, so a fit that has them, one saved by an earlier
# version, is refused where its table is read by label: by tidy(),
# report_solomon(), and plot_solomon_effects(). `fun` is the function that
# made the fit.
.sem_former_labels <- c("ATE", "Sens", "Pre_Eff", "Unpre_Eff")

.stop_former_sem_labels <- function(effects, fun) {
  if (is.data.frame(effects) && any(effects$contrast %in% .sem_former_labels)) {
    stop("This fit was made by an earlier version of solomonR, whose contrast labels (ATE, ",
         "Sens, Pre_Eff, and Unpre_Eff) are no longer read. Run ", fun, "() again.",
         call. = FALSE)
  }
  invisible(effects)
}

# The contrasts of a four-group model: the four treatment contrasts, then the
# pretest effects (issue #104), pretested minus unpretested. The models of
# the pretested groups alone define only Pre_Eff.
.sem_four_group_definitions <- '
  ATE          := ((mu_P1 - mu_P0) + (mu_U1 - mu_U0))/2
  Sens         := (mu_P1 - mu_P0) - (mu_U1 - mu_U0)
  Pre_Eff      := (mu_P1 - mu_P0)
  Unpre_Eff    := (mu_U1 - mu_U0)
  Pretest_C    := (mu_P0 - mu_U0)
  Pretest_T    := (mu_P1 - mu_U1)
  Pretest_Main := ((mu_P0 - mu_U0) + (mu_P1 - mu_U1))/2
'

# The effects table of a lavaan fit: its defined parameters, in the order of
# the model syntax, with lavaan's Wald tests and intervals. Those are z
# tests, so `df` is Inf, as in the effects tables of the other fits that use
# a normal reference distribution (issue #110). With `inference =
# "satterthwaite"`, for the models of fit_solomon_sem() only (issue #117), the
# estimates are the same, and the standard errors, the t tests, and the
# intervals come from .sem_satterthwaite(), which needs the fit's `estimator`
# and `equal_var`. The latent models keep the Wald tests.
.sem_effects <- function(fit, conf_level, inference = "wald", estimator = NULL,
                         equal_var = NULL) {
  pe <- lavaan::parameterEstimates(fit, standardized = FALSE, level = conf_level)
  pe <- pe[pe$op == ":=", , drop = FALSE]
  contrast <- unname(.sem_defined_names[pe$lhs])
  if (identical(inference, "satterthwaite")) {
    s <- .sem_satterthwaite(fit, contrast, estimator, equal_var)
    statistic <- pe$est / s$std.error
    ci <- .wald_ci(pe$est, s$std.error, s$df, conf_level)
    return(.effects_table(data.frame(
      contrast = contrast,
      estimate = pe$est,
      std.error = s$std.error,
      statistic = statistic,
      df = s$df,
      p.value = 2 * stats::pt(-abs(statistic), s$df),
      conf.low = ci[, "conf.low"],
      conf.high = ci[, "conf.high"],
      stringsAsFactors = FALSE
    )))
  }
  # A plain data frame, as the other fits return, not a lavaan.data.frame.
  .effects_table(data.frame(
    contrast = contrast,
    estimate = pe$est,
    std.error = pe$se,
    statistic = pe$z,
    df = rep(Inf, nrow(pe)),
    p.value = pe$pvalue,
    conf.low = pe$ci.lower,
    conf.high = pe$ci.upper,
    stringsAsFactors = FALSE
  ))
}

#' SEM analysis for Solomon Four-Group designs (mean-structure; optional ANCOVA)
#'
#' `r lifecycle::badge("experimental")`
#' Two modes:
#' 1) mean-structure (default): 4-group SEM estimating posttest means for P1, P0, U1, U0,
#'    and reporting the four Solomon contrasts and the three pretest effects
#'    under the labels of [fit_solomon_glm()].
#' 2) ancova = TRUE: restricts to pretested groups (P1, P0) and fits y_post ~ beta*y_pre
#'    with group means; reports the pretested simple effect
#'    (`Treatment | pretested`). This avoids structural missingness of y_pre
#'    in U1/U0.
#'
#' The "Inference" section says what each mode computes. The tests are t
#' tests with small-sample corrections by default, and lavaan's Wald z tests
#' with `inference = "wald"`.
#'
#' With the default `equal_var = FALSE`, the four-group mean-structure model
#' is saturated, so its global fit indices are not diagnostic. With
#' `equal_var = TRUE` it has 3 degrees of freedom, and it differs from the
#' saturated model only by the constraint that the four posttest variances
#' are equal. Its chi-square test is therefore the likelihood ratio test of
#' that constraint (under MLR, a scaled likelihood ratio test).
#' [report_solomon()] and the print give it as such, with the SRMR and
#' without the CFI and RMSEA. With
#' one observed variable, lavaan's baseline model, which leaves the variance
#' and the mean free in each group, is the saturated model itself, an
#' improper comparison model whose incremental fit indices have no
#' interpretation (Widaman & Thompson, 2003): the CFI, which lavaan
#' computes from the unscaled (maximum likelihood) chi-square under
#' either estimator, is 0 whenever that chi-square exceeds its degrees of
#' freedom and 1 otherwise. Widaman and
#' Thompson also show how to specify a modified null model. Here a null
#' model more restricted than this one would have to fix the common variance
#' at an arbitrary value or restrict the four means. A CFI computed from
#' the latter would depend on the differences among the group means, which
#' are the effects that the model estimates; the test of the constraint
#' does not depend on them. Kenny et al. (2015) found that, when the usual
#' cutoff values are used, the RMSEA of a correctly specified model with few
#' degrees of freedom and a small sample too often indicates poor fit. They
#' recommend not computing the RMSEA for models with few degrees of
#' freedom, especially with small samples, and estimating instead the
#' parameters that the model leaves out: here, a separate posttest variance
#' in each group, as the default `equal_var = FALSE` does.
#'
#' The SRMR is lavaan's `srmr_bentler_nomean`: the SRMR of the residual
#' variances and covariances only, which Shi et al. (2022) use for models
#' with free means (a saturated mean structure). Each group's mean is free
#' here, and with one observed variable its maximum likelihood estimate is
#' the group's observed mean, whatever the variance, so the four mean
#' residuals are 0 and are not counted. The SRMR is then
#' \eqn{\sum_g (n_g / N) |s^2_g - \hat\sigma^2| / s^2_g}{sum_g (n_g / N) |s2_g - v| / s2_g}:
#' the mean, weighted by group size, of the absolute difference between
#' each group's posttest variance (with divisor \eqn{n_g}) and the common
#' variance, relative to the group's variance. It summarizes, as an overall
#' effect size of the misfit (Maydeu-Olivares, 2017), the differences among
#' the variances that the test tests. It is not bounded by 1: the term of a
#' group whose variance is a third of the common variance is 2, so the
#' report and the print give it with its leading zero (0.305 on
#' [solomon_example]). It is
#' the sample SRMR, which is biased upward, especially in small samples
#' (Maydeu-Olivares et al., 2018; Shi et al., 2022): it is above 0 whenever
#' the groups' variances differ, as they do by chance even when the
#' population variances are equal. Shi et al. (2022) found that an
#' asymptotically unbiased estimate comes closer to the population value in
#' small samples. lavaan computes that estimate for each group separately,
#' from the group's single residual, and in two of the four groups of
#' [solomon_example] it is 0; the package does not report it. No cutoff is
#' applied to the SRMR. The cutoffs of Hu and Bentler (1999) come from
#' factor models with misspecified factor covariances or loadings, and those
#' that Shi et al. (2018) proposed, which Shi et al. (2022) describe, scale
#' with the average \eqn{R^2}{R2} of the indicators, their communality,
#' which this model, with no factor, does not have.
#'
#' `fitmeasures` still holds lavaan's default CFI, RMSEA, and SRMR. lavaan's
#' default SRMR counts the four mean residuals, so it is the SRMR above
#' divided by \eqn{\sqrt{2}}{sqrt(2)}: 0.216 against 0.305 for
#' [solomon_example]. In some fits, under either estimator and whatever the
#' chi-square, all three are `NA`; for the same data, this can differ between
#' platforms. The model is fitted by full-information maximum likelihood, so
#' lavaan also computes robust versions of the CFI, whose correction for the
#' baseline model divides by that model's 0 degrees of freedom; when that
#' computation fails, `fit_solomon_sem()` stores `NA` for the three indices.
#' The report and the print ask lavaan only for the test and the SRMR, so
#' they give both in either case. If lavaan cannot compute the SRMR, or,
#' with very small groups under MLR, the scaled test, they say so.
#'
#' The contrasts of the four-group model are unadjusted posttest mean
#' differences, whereas the ANCOVA mode adjusts for the pretest within the
#' pretested groups. The ANCOVA mode centers the pretest at its mean among
#' the pretested participants before the model is fitted, so the group
#' intercepts `mu_P1` and `mu_P0` of the lavaan model are the posttest means
#' adjusted to that pretest. The contrast does not depend on the center, and
#' the fit stays accurate when the pretest lies far from zero (issue #137).
#'
#' The pretest effects are differences between the group means, pretested
#' minus unpretested participants: among controls
#' (`Pretest effect | control`), among treated participants
#' (`Pretest effect | treated`), and their equal-weighted average
#' (`Pretest main effect`). Their estimates equal those of
#' [fit_solomon_glm()] without `y_pre`; see "The pretest effect" there. The
#' ANCOVA mode has no unpretested groups, so it does not report them.
#'
#' **Missing pretests** (issue #142). The four-group model uses the
#' posttests only, so a pretested participant with a posttest but no
#' pretest enters it. The ANCOVA mode is fitted by full-information maximum
#' likelihood, with the pretest's distribution estimated (lavaan's
#' `missing = "fiml"` and `fixed.x = FALSE`; Rosseel, 2012), so it keeps
#' that participant too. That assumes the pretest is missing at random
#' (Rubin, 1976) given the treatment condition and the posttest.
#' [fit_solomon_glm()] keeps such participants in a linear fit too, by the
#' missing-indicator method, which assumes something else; see "Pretested
#' participants without a pretest" there.
#'
#' In the ANCOVA mode the function says how many such participants the model
#' keeps, in a message of class `solomonR_sem_fiml_message`. Nothing is imputed
#' for them: maximum likelihood uses their posttests alone. The small-sample
#' corrections of the default inference are not derived for incomplete pretests,
#' so the tests are then lavaan's Wald tests, as a second message says
#' (`solomonR_sem_wald_fallback_message`). A pretested participant with a
#' pretest and no posttest does not change the estimated treatment effect. The
#' default inference is then computed from the participants with both scores, and
#' a message says how many were left out (`solomonR_sem_complete_cases_message`).
#'
#' @section Inference:
#' The estimates are lavaan's under either value of `inference`. With
#' `"wald"`, so are the tests: z tests, whose standard errors use variances with
#' the divisor \eqn{n}{n} and which rest on large samples. The default,
#' `"satterthwaite"`, corrects the standard errors for the size of the groups
#' and refers the contrasts to a t distribution.
#'
#' **The four-group model.** With one observed variable, a free mean, and a free
#' variance in each group, this is the model of robust means modeling (Fan,
#' 2006), which tests the equality of all the means by the model's chi-square.
#' Here each contrast is tested instead. Its estimate is a weighted sum of the
#' group means, \eqn{\sum_g c_g \bar{y}_g}{the sum of c_g ybar_g}.
#'
#' - With `"satterthwaite"`, its variance is \eqn{\sum_g c_g^2 s_g^2 / n_g}{the
#'   sum of c_g^2 s_g^2 / n_g}, with \eqn{s_g^2}{s_g^2} the unbiased variance of
#'   the group (divisor \eqn{n_g - 1}{n_g - 1}), and it has Welch-Satterthwaite
#'   degrees of freedom (Satterthwaite, 1946; Welch, 1947). A contrast of two
#'   groups is then Welch's t test, as in [stats::t.test()].
#' - With `"wald"`, the variances have the divisor \eqn{n_g}{n_g}, under MLR as
#'   under ML. That is the Eicker-Huber-White (HC0) variance of a regression on
#'   the groups, which is biased downward (Imbens & Kolesár, 2016).
#' - With `equal_var = TRUE`, MLR gives the same tests as without it, because its
#'   standard errors do not use the common variance. ML uses the pooled
#'   variance, and `"satterthwaite"` then gives the t tests of [stats::lm()] with
#'   \eqn{N - 4}{N - 4} degrees of freedom.
#'
#' **The ANCOVA mode.** This is generalized least squares in the two pretested
#' groups, with a common slope of the pretest and a residual variance for each
#' group. It is the classical analysis of covariance that Huck and Sandler (1973)
#' describe for these groups only with `equal_var = TRUE`, which holds the two
#' residual variances equal.
#'
#' - With `"satterthwaite"`, it has the small-sample corrections of Ozenne et al.
#'   (2020), applied within each group. Each residual variance is corrected for
#'   the means and the slope estimated from the same scores, by the leverages of
#'   the participants. Under ML the standard error is that of the corrected
#'   model, and under MLR it is a robust one, from residuals corrected in the
#'   same way. The degrees of freedom reflect how well the two residual variances
#'   are estimated; for the robust standard error they are an approximation.
#' - With `equal_var = TRUE`, `"satterthwaite"` gives the t test of the classical
#'   analysis of covariance under ML, and the same test with an HC2 standard
#'   error under MLR, both with \eqn{n - 3}{n - 3} degrees of freedom.
#' - With `"wald"`, the standard error is lavaan's: from the information matrix
#'   under ML, and the Huber-White one under MLR.
#'
#' When a group has too little information for the corrections, the function
#' stops with an error that says why (class
#' `solomonR_sem_satterthwaite_error`).
#'
#' The corrections apply to the `effects` table, and so to the print, the
#' report, and the figures. Tests computed from the lavaan object in `fit` are
#' lavaan's own. [fit_solomon_sem_latent()] reports lavaan's Wald tests.
#'
#' @section Lifecycle:
#' Experimental. No simulation study in the package has yet checked the error
#' rates of its tests at Solomon sample sizes, under either `inference`. One is
#' planned; its protocol is posted on issue #117. [fit_solomon_glm()] is the
#' validated analysis of an observed outcome. The defaults may change after
#' the study.
#'
#' @param y_post numeric posttest
#' @param treat 0/1 (or logical) treatment indicator. Designs with several
#'   treatments are not supported; see [fit_solomon_glm()].
#' @param pretested 0/1 (or logical) pretest indicator
#' @param y_pre optional pretest score (required if ancova = TRUE)
#' @param equal_var logical; if TRUE, constrain posttest variances equal across groups
#' @param ancova logical; if TRUE, fit ANCOVA in pretested groups only (P1 vs P0)
#' @param estimator The lavaan estimator, `"MLR"` (the default) or `"ML"`,
#'   in upper or lower case. Any other value stops with an error: these two
#'   are the estimators whose validation is planned for this function (the
#'   protocol posted on issue #117). Other estimators can be fitted with
#'   lavaan directly.
#' @param conf_level confidence level for intervals (default 0.95)
#' @param inference The inference for the contrasts. `"satterthwaite"`, the
#'   default, gives t tests with unbiased or corrected variances and
#'   Satterthwaite degrees of freedom; `"wald"` gives lavaan's large-sample z
#'   tests. See "Inference".
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @references
#' Fan, W. (2006). *Robust means modeling: An alternative to hypothesis testing
#' of mean equality in the between-subjects design under variance heterogeneity
#' and nonnormality* \[Doctoral dissertation, University of Maryland, College
#' Park\]. Digital Repository at the University of Maryland.
#' https://hdl.handle.net/1903/3786
#'
#' Hu, L.-t., & Bentler, P. M. (1999). Cutoff criteria for fit indexes in
#' covariance structure analysis: Conventional criteria versus new
#' alternatives. *Structural Equation Modeling: A Multidisciplinary Journal,
#' 6*(1), 1–55. https://doi.org/10.1080/10705519909540118
#'
#' Huck, S. W., & Sandler, H. M. (1973). A note on the Solomon 4-group design:
#' Appropriate statistical analyses. *The Journal of Experimental Education,
#' 42*(2), 54–55. https://doi.org/10.1080/00220973.1973.11011460
#'
#' Imbens, G. W., & Kolesár, M. (2016). Robust standard errors in small samples:
#' Some practical advice. *The Review of Economics and Statistics, 98*(4),
#' 701–712. https://doi.org/10.1162/REST_a_00552
#'
#' Kenny, D. A., Kaniskan, B., & McCoach, D. B. (2015). The performance of
#' RMSEA in models with small degrees of freedom. *Sociological Methods &
#' Research, 44*(3), 486–507. https://doi.org/10.1177/0049124114543236
#'
#' Maydeu-Olivares, A. (2017). Assessing the size of model misfit in
#' structural equation models. *Psychometrika, 82*(3), 533–558.
#' https://doi.org/10.1007/s11336-016-9552-7
#'
#' Maydeu-Olivares, A., Shi, D., & Rosseel, Y. (2018). Assessing fit in
#' structural equation models: A Monte-Carlo evaluation of RMSEA versus SRMR
#' confidence intervals and tests of close fit. *Structural Equation
#' Modeling: A Multidisciplinary Journal, 25*(3), 389–402.
#' https://doi.org/10.1080/10705511.2017.1389611
#'
#' Ozenne, B., Fisher, P. M., & Budtz-Jørgensen, E. (2020). Small sample
#' corrections for Wald tests in latent variable models. *Journal of the Royal
#' Statistical Society Series C: Applied Statistics, 69*(4), 841–861.
#' https://doi.org/10.1111/rssc.12414
#'
#' Rosseel, Y. (2012). lavaan: An R package for structural equation modeling.
#' *Journal of Statistical Software, 48*(2), 1–36.
#' https://doi.org/10.18637/jss.v048.i02
#'
#' Rubin, D. B. (1976). Inference and missing data. *Biometrika, 63*(3),
#' 581–592. https://doi.org/10.1093/biomet/63.3.581
#'
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#' variance components. *Biometrics Bulletin, 2*(6), 110–114.
#' https://doi.org/10.2307/3002019
#'
#' Shi, D., DiStefano, C., Maydeu-Olivares, A., & Lee, T. (2022). Evaluating
#' SEM model fit with small degrees of freedom. *Multivariate Behavioral
#' Research, 57*(2–3), 179–207. https://doi.org/10.1080/00273171.2020.1868965
#'
#' Shi, D., Maydeu-Olivares, A., & DiStefano, C. (2018). The relationship
#' between the standardized root mean square residual and model
#' misspecification in factor analysis models. *Multivariate Behavioral
#' Research, 53*(5), 676–694. https://doi.org/10.1080/00273171.2018.1476221
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#'
#' Widaman, K. F., & Thompson, J. S. (2003). On specifying the null model
#' for incremental fit indices in structural equation modeling.
#' *Psychological Methods, 8*(1), 16–37.
#' https://doi.org/10.1037/1082-989X.8.1.16
#' @return An object of class `solomon_sem` with:
#'   \itemize{
#'     \item `mode`: `"mean"` or `"ancova_pretested"`
#'     \item `fit`: the lavaan object
#'     \item `effects`: data.frame of the contrasts, with the columns
#'       `contrast`, `estimate`, `std.error`, `statistic` (t, or z under
#'       Wald inference), `df` (`Inf` for the normal reference distribution
#'       of Wald inference), `p.value`, `conf.low`, and `conf.high`. The
#'       four-group model gives the rows
#'       `ATE (avg over pretest)`, `Pretest x Treatment`,
#'       `Treatment | pretested`, `Treatment | unpretested`,
#'       `Pretest effect | control`, `Pretest effect | treated`, and
#'       `Pretest main effect`, the labels of [fit_solomon_glm()]; the ANCOVA
#'       mode gives `Treatment | pretested`
#'     \item `fitmeasures`: named vector (CFI, RMSEA, SRMR, df)
#'     \item `conf_level`: the confidence level of the intervals
#'     \item `estimator`: `"MLR"` or `"ML"`, which [report_solomon()]
#'       reports
#'     \item `n_missing_assignment`: the number of participants left out
#'       because `treat`, `pretested`, or both are missing, named as in
#'       [fit_solomon_glm()]; with `ancova = TRUE`, which uses the pretested
#'       groups, those known to be unpretested are not counted. The function
#'       gives the classed warning `solomonR_missing_assignment_warning` when
#'       there are any
#'     \item `inference`: the inference of the `effects` table, and
#'       `inference_requested`: the one asked for, which differs from it when
#'       the ANCOVA mode kept participants without a pretest (see "Missing
#'       pretests")
#'     \item `equal_var`: whether the posttest variances were held equal
#'     \item `incomplete`: in the ANCOVA mode, the numbers of pretested
#'       participants with a posttest and no pretest (`no_pretest`) and with a
#'       pretest and no posttest (`no_posttest`)
#'   }
#'
#'   The `effects` table, `conf_level`, and [`tidy()`][solomon_output],
#'   which returns the table, are the stable interface of the result. The
#'   lavaan object in `fit` is not; see [solomon_output].
#' @examples
#' if (requireNamespace("lavaan", quietly = TRUE)) {
#'   with(solomon_example, fit_solomon_sem(y_post, treat, pretested))
#'
#'   # lavaan's large-sample z tests instead of the default t tests.
#'   with(solomon_example, fit_solomon_sem(y_post, treat, pretested, inference = "wald"))
#'
#'   # The pretested groups, adjusted for the pretest.
#'   with(solomon_example, fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = TRUE))
#' }
#' @export
fit_solomon_sem <- function(y_post, treat, pretested, y_pre = NULL,
                            equal_var = FALSE, ancova = FALSE,
                            estimator = "MLR", conf_level = 0.95,
                            inference = c("satterthwaite", "wald"),
                            data = NULL) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre"),
    environment(), parent.frame()
  )
  .stop_ngroup_unsupported(treat, "fit_solomon_sem")
  treat <- .solomon_indicator(treat, "treat")
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(
    y_post = y_post,
    treat = treat,
    pretested = pretested,
    y_pre = y_pre
  )
  .check_conf_level(conf_level)
  estimator <- .check_sem_estimator(estimator, "fit_solomon_sem")
  inference <- match.arg(inference)
  equal_var <- isTRUE(equal_var)

  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Package 'lavaan' is required for SEM; please install.packages('lavaan').")
  }

  if (!ancova) {
    # ---- 4-group mean-structure SEM (no pretest covariate) ----
    # The participants in no group, whom lavaan leaves out (issue #213).
    missing_assignment <- .missing_assignment(treat, pretested)
    df <- data.frame(y_post = y_post, treat = treat, pretested = pretested)
    grp <- with(df, interaction(pretested, treat, drop = TRUE))
    lvl <- c("1.1","1.0","0.1","0.0")  # P1, P0, U1, U0
    df$group4 <- factor(grp, levels = lvl, labels = c("P1","P0","U1","U0"))

    .check_sem_groups(list(posttest = df$y_post), df$group4)

    var_post <- if (equal_var) 'y_post ~~ c(v, v, v, v)*y_post'
    else                    'y_post ~~ c(v_P1, v_P0, v_U1, v_U0)*y_post'

    mod <- paste0('
      # Group posttest means
      y_post ~ c(mu_P1, mu_P0, mu_U1, mu_U0)*1

      # Posttest variances
      ', var_post, '

      # Defined parameters (contrasts)
      ', .sem_four_group_definitions)

    fit <- lavaan::sem(
      mod, data = df, group = "group4",
      # Fix the group order: the labels mu_P1 ... mu_U0 are positional, and
      # lavaan otherwise orders groups by their first appearance in the data.
      group.label = c("P1", "P0", "U1", "U0"),
      meanstructure = TRUE, estimator = estimator,
      std.lv = FALSE, missing = "fiml", fixed.x = TRUE
    )

    if (!isTRUE(lavaan::lavInspect(fit, "converged"))) {
      stop(
        "The four-group Solomon SEM did not converge."
      )
    }

    eff <- .sem_effects(fit, conf_level, inference, estimator, equal_var)

    fm <- .sem_fit_measures(fit)

    structure(list(mode = "mean", fit = fit, effects = eff, fitmeasures = fm,
                   conf_level = conf_level, estimator = estimator,
                   n_missing_assignment = missing_assignment,
                   inference = inference, inference_requested = inference,
                   equal_var = equal_var),
              class = "solomon_sem")

  } else {
    # ---- ANCOVA in pretested groups only (P1 vs P0) ----
    if (is.null(y_pre)) stop("ancova = TRUE requires y_pre to be supplied.")
    # Those who may be pretested but are in neither pretested group.
    missing_assignment <- .missing_assignment_pretested(treat, pretested)
    keep <- pretested %in% 1L & !is.na(treat)
    # The pretest centered at its mean, which changes only the intercepts and
    # the pretest's means (issue #137).
    df <- data.frame(y_post = y_post[keep], y_pre = y_pre[keep] - mean(y_pre[keep], na.rm = TRUE),
                     treat = treat[keep])
    df$grp2 <- factor(df$treat, levels = c(1, 0), labels = c("P1","P0"))  # treated vs control among pretested

    .check_sem_groups(list(posttest = df$y_post, pretest = df$y_pre), df$grp2)
    # The participants with one of the two scores, and the inference that
    # their data allow (issue #117). A row without a treatment is in no group.
    in_group <- !is.na(df$grp2)
    incomplete <- .sem_incomplete(df$y_post[in_group], df$y_pre[in_group])
    n_complete <- sum(in_group & !is.na(df$y_post) & !is.na(df$y_pre))

    var_post <- if (equal_var) 'y_post ~~ c(v, v)*y_post'
    else                    'y_post ~~ c(v_P1, v_P0)*y_post'

    mod2 <- paste0('
      # Group posttest means (pretested only)
      y_post ~ c(mu_P1, mu_P0)*1

      # Posttest variances
      ', var_post, '

      # Common ANCOVA slope across P1/P0 (can relax if you wish)
      y_post ~ c(beta_pre, beta_pre)*y_pre

      # Defined parameter: treatment simple effect among pretested
      Pre_Eff := (mu_P1 - mu_P0)
    ')

    fit2 <- lavaan::sem(
      mod2, data = df, group = "grp2",
      group.label = c("P1", "P0"),
      meanstructure = TRUE, estimator = estimator,
      std.lv = FALSE, missing = "fiml", fixed.x = FALSE
    )

    if (!isTRUE(lavaan::lavInspect(fit2, "converged"))) {
      stop(
        "The pretested-group Solomon ANCOVA SEM did not converge."
      )
    }

    used <- .sem_ancova_inference(inference, incomplete, n_complete)
    eff2 <- .sem_effects(fit2, conf_level, used, estimator, equal_var)

    fm2 <- .sem_fit_measures(fit2)

    structure(list(mode = "ancova_pretested", fit = fit2, effects = eff2, fitmeasures = fm2,
                   conf_level = conf_level, estimator = estimator,
                   n_missing_assignment = missing_assignment,
                   inference = used, inference_requested = inference,
                   equal_var = equal_var, incomplete = incomplete),
              class = "solomon_sem")
  }
}
