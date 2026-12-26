# Pretest x Treatment interaction figure (issue #26).

# Estimate, standard error, reference df, and interval for linear combinations
# of a solomon_glm fit's coefficients, using the fit's own covariance matrix
# and reference distribution (Satterthwaite t for CR2). With a pretest or
# numeric covariates they are computed with the covariates standardized and
# the pretest scaled, as the fit's inference was (issue #137;
# .covariate_scaling()): the combinations become L M of the standardized
# coefficients, which give the same estimates and are accurate however far a
# covariate lies from zero, and whatever the scale of a covariate or the
# pretest. With a numeric covariate, the CR2 degrees of freedom come from the
# orthonormal basis of the standardized model, as the fit's (.cr2_basis()).
# Under HC3 with a participant at leverage 1 (`fit$hc3_leverage`), the
# covariance has NA entries, and the standard errors are computed from the
# model the inference came from, as the fit's are: NA for a combination
# that depends on such a participant (issue #173; .combination_variance()).
.glm_linear_combination <- function(fit, L) {
  model <- fit$model
  scaling <- fit$covariate_scaling
  cf <- stats::coef(model)
  L <- matrix(L, ncol = length(cf), dimnames = list(NULL, names(cf)))
  V <- fit$vcov
  if (!is.null(scaling)) {
    L <- L %*% .covariate_map(model, scaling)
    cf <- scaling$coefficients
    V <- scaling$vcov
  }

  estimate <- as.numeric(L %*% cf)
  std.error <- if (identical(fit$robust, "HC3") && length(fit$hc3_leverage)) {
    inference <- if (is.null(scaling)) model else .standardized_model(fit)
    unname(sqrt(.combination_variance(inference, "HC3", L)))
  } else {
    sqrt(rowSums((L %*% as.matrix(V)) * L))
  }

  if (identical(fit$robust, "CR2")) {
    frame <- stats::model.frame(model)
    used <- rep(TRUE, nrow(fit$data))
    if (!is.null(model$na.action)) used[model$na.action] <- FALSE
    if (!is.null(scaling) || !is.null(stats::model.offset(frame))) {
      # A model frame cannot rebuild an exposure offset, nor hold the
      # standardized covariates, so the model is refitted to the rows of the
      # fit's data that it used.
      frame <- fit$data[used, , drop = FALSE]
      if (!is.null(scaling)) frame <- .standardized_frame(frame, scaling)
    }
    # Each factor is coded as in the fit, as `L` and `V` are (issue #168).
    fit_cr <- stats::glm(stats::formula(model), data = frame, family = fit$family,
                         contrasts = model$contrasts)
    basis <- if (.numeric_covariates(scaling)) .cr2_basis(fit_cr, fit$cluster[used])
    df <- if (is.null(basis)) {
      vapply(seq_len(nrow(L)), function(i) {
        as.data.frame(
          clubSandwich::linear_contrast(fit_cr, vcov = V,
                                        contrasts = L[i, , drop = FALSE],
                                        test = "Satterthwaite")
        )$df
      }, numeric(1))
    } else {
      .cr2_df(L, fit_cr, V, basis)
    }
  } else {
    fixed <- .fixed_dispersion(stats::family(model))
    df <- rep(if (fixed) Inf else stats::df.residual(model), nrow(L))
  }

  ci <- .wald_ci(estimate, std.error, df, fit$conf_level)
  data.frame(
    estimate = estimate,
    std.error = std.error,
    df = df,
    conf.low = unname(ci[, "conf.low"]),
    conf.high = unname(ci[, "conf.high"])
  )
}

# The value of `pre_obs` at which the pretested cells are evaluated: the
# fit's center. Fits center `pre_obs` at `fit$pretest_mean` (issue #104),
# the mean pretest of the pretested participants in the model by default or
# the mean of every observed pretest with `pretest_center = "observed"`
# (issue #135), so the cells are at pre_obs = 0, where the fit's pretest
# effects are evaluated. Fits made by earlier versions are uncentered and
# have no `pretest_mean`; for them it is the mean of `pre_obs` over the
# pretested rows of the model. A fit without a pretest has a `pretest_mean`
# of NA. Its model can still have a column `pre_obs`, which is then a
# covariate like any other (.has_pretest_column()).
.cell_pretest <- function(fit, X) {
  if (!.has_pretest_column(fit, X)) return(NA_real_)
  if (is.finite(.null_na(fit$pretest_mean))) return(0)
  mean(X[X[, "pretested"] == 1, "pre_obs"])
}

# Whether the column `pre_obs` of `X`, the model matrix or the data of a
# fit, is the pretest: it is unless the fit, made since #104, has no
# pretest. A fit without a pretest can have a column of that name. No
# covariate can be named `pre_obs` since #174
# (.solomon_check_covariates()), but a fit made by an earlier version can
# have one (issue #174), and the indicator of a factor's level can be
# named so in the model matrix, as for a factor `pre` with a level `_obs`.
# A fit made before #104, by solomonR 0.8.2 or earlier, has no
# `pretest_mean`, so its column `pre_obs` is taken for the pretest even
# when it was a covariate; such a fit has to be refitted with the
# covariate renamed.
.has_pretest_column <- function(fit, X) {
  "pre_obs" %in% colnames(X) && (is.null(fit$pretest_mean) || is.finite(fit$pretest_mean))
}

# The columns of the model matrix `X` of a fit that are covariates, by
# position: all but the first column of each name in `design`, the
# intercept and the treatment and pretest terms. They come before the
# covariates, but for the interactions, whose names no covariate's column
# can have. A covariate's column can share the name of another, such as
# the indicator `wave2` of a factor `wave` and a numeric covariate `wave2`,
# so that a lookup by name set only one of them (issue #137); and a column
# `pre_obs` is a covariate in a fit without a pretest
# (.has_pretest_column()).
.covariate_columns <- function(fit, X, design) {
  if (!.has_pretest_column(fit, X)) design <- setdiff(design, "pre_obs")
  setdiff(seq_len(ncol(X)), match(design, colnames(X)))
}

# Coefficient vectors for the four model-adjusted cell means: pretested cells
# at the mean pretest among pretested participants, unpretested cells at the
# structural pre_obs = 0, and covariates at their model-matrix column means.
# The rows are applied to the fit's coefficients by position, so a fit made
# before issue #170 whose model matrix no longer codes its covariates as the
# fit did stops (.check_fit_collation()).
#
# In a fit with the missing-indicator method (issue #142), the indicator is
# not a covariate: it is at its mean among the pretested participants in
# the model in the pretested cells, and at 0 in the unpretested cells, so
# that the differences between the cells are the fit's pretest effects
# (.indicator_cells()).
.glm_cell_means_design <- function(fit) {
  X <- .check_fit_collation(fit)
  cn <- colnames(X)
  cells <- data.frame(treat = c(0L, 1L, 0L, 1L), pretested = c(1L, 1L, 0L, 0L))

  pre_mean <- .cell_pretest(fit, X)

  L <- matrix(0, nrow = 4L, ncol = length(cn), dimnames = list(NULL, cn))
  L[, "(Intercept)"] <- 1
  L[, "treat"] <- cells$treat
  L[, "pretested"] <- cells$pretested
  if ("treat:pretested" %in% cn) L[, "treat:pretested"] <- cells$treat * cells$pretested
  if (.has_pretest_column(fit, X)) L[, "pre_obs"] <- cells$pretested * pre_mean

  design_cols <- c("(Intercept)", "treat", "pretested", "treat:pretested", "pre_obs")
  for (j in setdiff(.covariate_columns(fit, X, design_cols), .indicator_position(fit))) {
    L[, j] <- mean(X[, j])
  }
  L <- .indicator_cells(fit, L, cells$pretested)

  list(L = L, cells = cells, pretest_mean = .raw_pretest_mean(fit, pre_mean))
}

# The mean pretest on the pretest's own scale. Fits center `pre_obs` at
# `fit$pretest_mean` (issue #104), so the mean of the centered values is
# zero; fits made by earlier versions are uncentered.
.raw_pretest_mean <- function(fit, pre_mean) {
  center <- .null_na(fit$pretest_mean)
  pre_mean + if (is.finite(center)) center else 0
}

# Coefficient vectors for the 2(k + 1) model-adjusted cell means of a
# solomon_ngroup fit: each condition (the control first) with and without a
# pretest. The rows are built from the indicator of each treatment and its
# interaction with pretesting, named in fit$conditions$term, so the
# difference of differences of a treatment's cell means and the control's is
# that treatment's Pretest x Treatment coefficient. Pretested cells are at
# the mean pretest among pretested participants, unpretested cells at the
# structural pre_obs = 0, and covariates at their model-matrix column means.
# As for four groups, a fit made before issue #170 whose model matrix no
# longer codes its covariates as the fit did stops (.check_fit_collation()).
.ngroup_cell_means_design <- function(fit) {
  X <- .check_fit_collation(fit)
  cn <- colnames(X)
  conditions <- fit$conditions$condition
  is_treatment <- fit$conditions$role == "treatment"
  treatments <- conditions[is_treatment]
  terms <- fit$conditions$term[is_treatment]
  interactions <- paste0(terms, ":pretested")

  if (!all(c(terms, "pretested", interactions) %in% cn)) {
    stop("The fit has no Pretest x Treatment terms.", call. = FALSE)
  }

  cells <- data.frame(
    treat = rep(conditions, 2L),
    pretested = rep(c(1L, 0L), each = length(conditions)),
    stringsAsFactors = FALSE
  )

  pre_mean <- .cell_pretest(fit, X)

  L <- matrix(0, nrow = nrow(cells), ncol = length(cn), dimnames = list(NULL, cn))
  L[, "(Intercept)"] <- 1
  L[, "pretested"] <- cells$pretested
  for (j in seq_along(terms)) {
    in_treatment <- as.numeric(cells$treat == treatments[j])
    L[, terms[j]] <- in_treatment
    L[, interactions[j]] <- in_treatment * cells$pretested
  }
  if (.has_pretest_column(fit, X)) L[, "pre_obs"] <- cells$pretested * pre_mean

  design_cols <- c("(Intercept)", terms, "pretested", interactions, "pre_obs")
  for (j in setdiff(.covariate_columns(fit, X, design_cols), .indicator_position(fit))) {
    L[, j] <- mean(X[, j])
  }
  # The indicator of a missing pretest, as for four groups (issue #142).
  L <- .indicator_cells(fit, L, cells$pretested)

  list(L = L, cells = cells, pretest_mean = .raw_pretest_mean(fit, pre_mean))
}

# Whether a fit of fit_solomon_glm(), one or several treatments, adjusts for
# the pretest or a covariate.
.fit_adjusts <- function(fit) {
  .has_pretest_column(fit, fit$data) || length(.fit_covariates(fit)) > 0L
}

# The axis title of the cell means of a fit of fit_solomon_glm(). Without a
# pretest, covariates, or an exposure in the model they are not adjusted, as
# in the figure of an unadjusted Pretest x Treatment (issue #143). The link,
# not the family, decides the scale (W3 of issue #198).
.cell_mean_label <- function(fit) {
  link <- stats::family(fit$model)$link
  identity <- identical(link, "identity")
  logit <- identical(link, "logit")
  label <- if (identity) "posttest mean" else if (logit) "log odds" else "mean"
  if (.fit_adjusts(fit) || "log_exposure" %in% names(fit$data)) label <- paste("adjusted", label)
  paste0(.capitalize(label), if (!identity && !logit) sprintf(" (%s link scale)", link))
}

# Model-adjusted cell means of a solomon_ngroup fit, with intervals, in the
# form .sensitization_cells() returns.
.ngroup_sensitization_cells <- function(fit) {
  design <- .ngroup_cell_means_design(fit)
  family <- stats::family(fit$model)
  # The link, not the family, decides the scale: a Gaussian model with a log
  # link has its means on the log scale (W3 of issue #198).
  link_scale <- !identical(family$link, "identity")
  list(
    adjusted = cbind(design$cells, .glm_linear_combination(fit, design$L)),
    pretest_mean = design$pretest_mean,
    y_label = .cell_mean_label(fit),
    link_scale = link_scale,
    inference = .solomon_vcov_label(fit),
    # The participants the model analyzed (W4 of issue #198).
    observed = data.frame(
      y = fit$data$y,
      treat = as.character(fit$data$condition),
      pretested = fit$data$pretested,
      stringsAsFactors = FALSE
    )[.glm_rows_used(fit), , drop = FALSE]
  )
}

# The omnibus Pretest x Condition test of a solomon_ngroup fit, as text.
.ngroup_omnibus_text <- function(fit, test = "Pretest x Condition") {
  row <- fit$omnibus[fit$omnibus$test == test, , drop = FALSE]
  # An AHT test whose covariance matrix is singular has no statistic
  # (.aht_test()).
  if (.omnibus_singular(row)) {
    return(sprintf("%s: no result, as the covariance matrix of the contrasts it tests is singular",
                   test))
  }
  # Under HC3, a test of a contrast that depends on a participant whose
  # leverage is 1 has no statistic (issue #173).
  if (length(fit$hc3_leverage) && is.na(row$statistic)) {
    return(sprintf("%s: no result, as a standard error it needs is undefined", test))
  }
  statistic <- formatC(row$statistic, format = "f", digits = 2)
  stat <- if (identical(row$reference, "F")) {
    sprintf("F(%s, %s) = %s", .df_fmt(row$df1), .df_fmt(row$df2), statistic)
  } else {
    # In words, as the encodings in which the pdf() device writes text by
    # default have no chi: ISO Latin 1 on Linux and macOS, WinAnsi on Windows.
    sprintf("chi-square(%s) = %s", .df_fmt(row$df1), statistic)
  }
  sprintf("%s: %s, %s", test, stat, .apa_p(row$p.value, md = FALSE))
}

# Model-adjusted cell means, with intervals, for the four Solomon groups,
# computed with the fit's own covariance matrix and reference distribution.
# Pretested groups are evaluated at the mean pretest among pretested
# participants, so the difference of differences equals the fitted
# Pretest x Treatment estimate exactly.
.sensitization_cells <- function(fit) {
  cells <- data.frame(treat = c(0L, 1L, 0L, 1L), pretested = c(1L, 1L, 0L, 0L))

  if (inherits(fit, "solomon_glm")) {
    if (!"treat:pretested" %in% names(stats::coef(fit$model))) {
      stop("The fit has no Pretest x Treatment term.", call. = FALSE)
    }
    design <- .glm_cell_means_design(fit)
    family <- stats::family(fit$model)
    # The link, not the family, decides the scale: a Gaussian model with a log
    # link has its means on the log scale (W3 of issue #198).
    link_scale <- !identical(family$link, "identity")
    return(list(
      adjusted = cbind(design$cells, .glm_linear_combination(fit, design$L)),
      pretest_mean = design$pretest_mean,
      y_label = .cell_mean_label(fit),
      link_scale = link_scale,
      inference = .solomon_vcov_label(fit),
      # The participants the model analyzed: under missing_pretest = "drop",
      # not the pretested participants it left out for want of a pretest, nor
      # those without a covariate (W4 of issue #198).
      observed = fit$data[.glm_rows_used(fit), c("y", "treat", "pretested")]
    ))
  }

  # fit_solomon_ml(): the pretest enters centered at its mean among pretested
  # participants (van Engelenburg, 1999), so cell means set the centered
  # pretest to zero.
  L <- cbind(
    a = 1,
    bT = cells$treat,
    bP = cells$pretested,
    bTP = cells$treat * cells$pretested
  )
  observed <- fit$data[, c("y_post", "treat", "pretested")]
  names(observed)[1] <- "y"
  list(
    adjusted = cbind(cells, .ml_linear_combination(fit, L)),
    pretest_mean = fit$pretest_mean,
    y_label = "Adjusted posttest mean",
    link_scale = FALSE,
    inference = .effects_for_plot(fit)$inference,
    observed = observed
  )
}

#' Pretest sensitization figure
#'
#' `r lifecycle::badge("stable")`
#' Draws the model-adjusted posttest means of the groups as two lines, one
#' with a pretest and one without, across the control and the treatments, so
#' that sensitization appears as lines that are not parallel. Use it to see
#' the pattern of the means. In a study of experts, readers identified
#' interactions more rapidly in line graphs than in bar graphs, but line graphs
#' had no overall benefit for them (Peebles & Ali, 2015). The figure does not
#' show how certain the interaction is, because no interval of a mean tests it.
#' [plot_solomon_estimation()] draws the interval of the Pretest x Treatment
#' contrast itself, and any equivalence bounds.
#'
#' The treatment effect among pretested participants is adjusted for the
#' pretest, so the sensitization contrast that [fit_solomon_glm()], by
#' default, or [fit_solomon_ml()] reports is not the difference of differences among raw cell
#' means. The figure therefore draws model-adjusted means: pretested groups
#' are evaluated at the mean pretest score among pretested participants (the
#' usual ANCOVA adjusted mean), unpretested groups without a pretest, and any
#' covariates at their sample means. With missing posttests that mean is the
#' fit's pretest center, chosen by `pretest_center` in [fit_solomon_glm()];
#' when the two centers differ, the caption names the center used and gives
#' the other (issue #135). For a fit with `missing_pretest = "indicator"`,
#' the default of linear, logistic, and Poisson fits,
#' that keeps pretested participants without a pretest (issue #142), the
#' pretested groups' means also have the indicator at its mean among the
#' pretested participants analyzed, and the unpretested groups' at 0, so
#' that the differences between the plotted means are the fit's pretest
#' effects; the caption gives the number kept. With one such participant
#' the pretested groups' means have no HC3 interval, by the rule of "HC3 at
#' leverage 1" in [fit_solomon_glm()]. When every such participant has the
#' same binary outcome, as a single one always does, or a count of 0, those
#' means are infinite on the model's scale, and the figure stops with an
#' error of class `solomonR_missing_pretest_separation_error`;
#' [plot_solomon_estimation()] draws such a fit. In both cases, those with a
#' level of a covariate that only such participants have do not count. With
#' `missing_pretest = "drop"`, the figure leaves them out, as the fit does; see
#' "Pretested participants without a pretest" in [fit_solomon_glm()] for
#' what each handling assumes. Because neither model has a
#' treatment-by-pretest-score term, the difference of differences among these
#' adjusted means equals the fitted Pretest x Treatment estimate exactly.
#' Observed cell means are shown as crosses for comparison. They are
#' the means of the participants the model analyzed, so that they leave
#' out those the fit left out, such as pretested participants without a
#' pretest under `missing_pretest = "drop"`.
#'
#' For a fit with `sensitization_contrast = "unadjusted"` (issue #143), whose
#' primary Pretest x Treatment is unadjusted for the pretest, the figure
#' draws instead the cell means of the model without the pretest, on the
#' participants the fit analyzed. Their difference of differences is that
#' contrast, and the caption says so. That model has no pretest and no
#' indicator, so what is said above of the pretest center and of
#' participants without a pretest does not apply to this figure, and
#' without covariates or an exposure its means are the observed means of the
#' participants analyzed. The crosses are also those participants' means.
#'
#' Intervals for the adjusted means use the covariance matrix and reference
#' distribution of the model whose means are drawn:
#'
#' - for [fit_solomon_glm()], t with residual degrees of freedom, Satterthwaite
#'   t for CR2, or the normal distribution for binomial and Poisson models.
#'   The means of a model whose link is not the identity, such as a binomial
#'   model with the logit link, a Poisson model, or a Gaussian model with a
#'   log link, are shown on the link scale, which the y axis names, and the
#'   observed means, on the outcome's scale, are not drawn. With a pretest
#'   score, the caption names the contrasts among the drawn means that do not
#'   compare like with like, for which [equivalence_solomon()] warns (Daniel et
#'   al., 2021);
#' - for [fit_solomon_ml()], t with the residual degrees of freedom of the
#'   cell's pretest condition under its default Satterthwaite inference (the
#'   Welch-Satterthwaite degrees of freedom of Satterthwaite, 1946, and Welch,
#'   1947, reduce to these for a single condition), or the normal
#'   distribution under van Engelenburg's (1999) large-sample Wald inference
#'   (`inference = "wald"`).
#'
#' With cluster-robust (CR2) standard errors, each mean has its own degrees
#' of freedom, and the caption names the means with fewer than 4, where
#' Tipton (2015) advises that p-values not be trusted.
#'
#' The sensitization estimate and interval in the subtitle are taken unchanged
#' from the fit. Under HC3, a mean or a test that depends on a participant
#' whose leverage is 1 has no interval or result, and the subtitle and the
#' caption say so (see "HC3 at leverage 1" in [fit_solomon_glm()]).
#'
#' @section Designs with several treatments:
#' For a fit from [fit_solomon_glm()] with several treatments and a control,
#' the figure shows the model-adjusted mean of every condition with and
#' without a pretest, adjusted as above, the control first, as for one
#' treatment. Pretest sensitization to a treatment appears as a gap between
#' the two lines that is not the gap at the control: for each treatment, the
#' difference between the two gaps equals its fitted Pretest x Treatment
#' estimate. The subtitle reports the omnibus
#' Pretest x Condition test of the fit, which asks whether pretesting changes
#' the effect of any treatment. `bounds` is not available for these fits; test
#' equivalence one comparison at a time with [equivalence_solomon()].
#'
#' @param fit A fit from [fit_solomon_glm()] or [fit_solomon_ml()]. A fit
#'   from [fit_solomon_glm()] made by an earlier version of solomonR, which
#'   stored a character covariate as character, stops with an error of class
#'   `solomonR_collation_error` when the collation in force sorts that
#'   covariate's values, among the participants the model used, in a
#'   different order than the R session that made the fit, whatever
#'   contrasts the fit was made under (issue #170). Refit it, or draw it
#'   under that collation.
#' @param bounds Optional equivalence bounds for the sensitization contrast,
#'   as one positive number or `c(lower, upper)`. When supplied, the caption
#'   reports the outcome of [equivalence_solomon()] with these bounds, which
#'   should be fixed before the data are examined. Not available for a design
#'   with several treatments.
#' @param alpha Significance level for the equivalence test when `bounds` is
#'   supplied. Default is 0.05.
#' @param show_observed Logical; if `TRUE` (default), overlay the observed
#'   cell means of the participants the model analyzed as crosses, under the
#'   adjusted means.
#'
#' @return A ggplot object, with alternative text made from the numbers
#'   ([ggplot2::get_alt_text()]).
#'
#' @references
#' Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from oranges:
#' Comparing noncollapsible effect estimators and their standard errors after
#' adjustment for different covariate sets. *Biometrical Journal, 63*(3),
#' 528–557. https://doi.org/10.1002/bimj.201900297
#'
#' Peebles, D., & Ali, N. (2015). Expert interpretation of bar and line graphs:
#' The role of graphicacy in reducing the effect of graph format. *Frontiers
#' in Psychology, 6*, Article 1673. https://doi.org/10.3389/fpsyg.2015.01673
#'
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#' variance components. *Biometrics Bulletin, 2*(6), 110–114.
#' https://doi.org/10.2307/3002019
#'
#' Tipton, E. (2015). Small sample adjustments for robust variance estimation
#' with meta-regression. *Psychological Methods, 20*(3), 375–393.
#' https://doi.org/10.1037/met0000011
#'
#' van Engelenburg, G. (1999). *Statistical analysis for the Solomon four-group
#' design* (Research Report 99-06). University of Twente. ERIC.
#' https://eric.ed.gov/?id=ED435692
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#'
#' @seealso [plot_solomon_estimation()], [plot_solomon_effects()],
#'   [equivalence_solomon()]
#'
#' @examples
#' fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
#' plot_sensitization(fit)
#' plot_sensitization(fit, bounds = 5)
#'
#' ml <- with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre))
#' plot_sensitization(ml)
#'
#' # A six-group design: two treatments and a control.
#' fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
#'                         control = "Control", data = mai2020)
#' plot_sensitization(fit6)
#'
#' @export
plot_sensitization <- function(fit, bounds = NULL, alpha = 0.05, show_observed = TRUE) {

  if (!inherits(fit, c("solomon_glm", "solomon_ml", "solomon_ngroup"))) {
    stop("`fit` must come from fit_solomon_glm() or fit_solomon_ml().", call. = FALSE)
  }
  several <- inherits(fit, "solomon_ngroup")
  if (several && !is.null(bounds)) {
    stop(
      "`bounds` is not available for a design with several treatments. Test ",
      "equivalence for one comparison at a time with ",
      "`equivalence_solomon(fit, bounds = , comparison = )`.",
      call. = FALSE
    )
  }
  .check_tost_alpha(alpha)

  # With `sensitization_contrast = "unadjusted"` the primary Pretest x
  # Treatment is the contrast unadjusted for the pretest (issue #143): the
  # plot shows the cell means of the model without the pretest, whose
  # interaction it is, and says so. That model is refitted to the
  # participants the fit analyzed, so the observed means are theirs.
  unadjusted <- .unadjusted_primary(fit)
  if (unadjusted) fit <- .unadjusted_refit(fit)

  cells <- if (several) .ngroup_sensitization_cells(fit) else .sensitization_cells(fit)
  treatments <- if (several) fit$conditions$condition else c("Control", "Treatment")
  statuses <- c("Pretested", "Unpretested")
  # `treatment` and `condition` as factors: the axis and the lines.
  labelled <- function(d) {
    d$treatment <- factor(if (several) d$treat else treatments[d$treat + 1L], levels = treatments)
    d$condition <- factor(ifelse(d$pretested == 1L, statuses[1], statuses[2]), levels = statuses)
    d
  }
  adjusted <- labelled(cells$adjusted)
  observed <- if (isTRUE(show_observed) && !cells$link_scale) {
    labelled(stats::aggregate(y ~ treat + pretested, data = cells$observed, FUN = mean))
  }

  text <- .sensitization_text(fit, cells, adjusted, unadjusted, several, bounds, alpha,
                              !is.null(observed))

  # The two lines are pretest statuses, not conditions, so they take the
  # colors that follow those of a control and a treatment in the other
  # figures, each with a shape and a line type of its own.
  take <- function(values) stats::setNames(values[3:4], statuses)
  four <- c("Control", "Treatment", statuses)
  dodge <- ggplot2::position_dodge(width = if (several) 0.3 else 0.15)
  p <- ggplot2::ggplot(
    adjusted,
    ggplot2::aes(x = treatment, y = estimate, colour = condition, group = condition)
  ) +
    ggplot2::geom_line(ggplot2::aes(linetype = condition), position = dodge)
  if (!is.null(observed)) {
    # Under the adjusted means, on which the lines and intervals are.
    p <- p + ggplot2::geom_point(
      data = observed,
      ggplot2::aes(x = treatment, y = y, colour = condition, group = condition,
                   alpha = "Observed mean of those analyzed"),
      shape = 4, size = 3.2, stroke = 1, position = dodge, inherit.aes = FALSE,
      show.legend = c(alpha = TRUE, colour = FALSE)
    )
  }
  # The two keys of the means, "Adjusted" or "Mean" before "Observed" in the
  # order of the alphabet.
  mapping <- if (is.null(observed)) {
    ggplot2::aes(shape = condition, fill = condition)
  } else if (startsWith(cells$y_label, "Adjusted")) {
    ggplot2::aes(shape = condition, fill = condition, alpha = "Adjusted mean")
  } else {
    ggplot2::aes(shape = condition, fill = condition, alpha = "Mean of the model")
  }
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = conf.low, ymax = conf.high),
                           width = 0.1, position = dodge, show.legend = FALSE) +
    ggplot2::geom_point(mapping, size = 3, position = dodge) +
    ggplot2::scale_colour_manual(values = take(.solomon_palette(four)), drop = FALSE,
                                 aesthetics = c("colour", "fill")) +
    ggplot2::scale_shape_manual(values = take(.solomon_shapes(four)), drop = FALSE) +
    ggplot2::scale_linetype_manual(values = stats::setNames(c("solid", "22"), statuses),
                                   drop = FALSE) +
    ggplot2::scale_x_discrete(
      labels = function(x) .wrap_labels(x, max(10L, 64L %/% length(treatments)))
    ) +
    ggplot2::scale_y_continuous(labels = .analysis_minus_labels)
  if (!is.null(observed)) {
    p <- p + ggplot2::scale_alpha_manual(
      values = c(1, 1), name = NULL,
      guide = ggplot2::guide_legend(
        order = 2, override.aes = list(shape = c(16, 4), linetype = 0, fill = "black")
      )
    )
  }
  first <- function() ggplot2::guide_legend(order = 1)
  p +
    ggplot2::guides(colour = first(), fill = first(), shape = first(), linetype = first()) +
    ggplot2::labs(x = NULL, y = cells$y_label, colour = NULL, fill = NULL, shape = NULL,
                  linetype = NULL, title = "Pretest sensitization",
                  subtitle = text$subtitle, caption = text$caption, alt = text$alt) +
    .figure_theme() +
    ggplot2::theme(legend.position = "bottom")
}

# The subtitle, the caption, and the alternative text of plot_sensitization(),
# for the fit whose means are drawn. `crosses` says whether the observed means
# are drawn.
.sensitization_text <- function(fit, cells, adjusted, unadjusted, several, bounds, alpha,
                                crosses) {
  level <- format(100 * fit$conf_level)
  name <- if (unadjusted) "Pretest x Treatment, unadjusted" else "Pretest x Treatment"
  subtitle <- if (several) {
    # With the unadjusted contrast, so is the omnibus test (issue #143).
    text <- .minus_numbers(.ngroup_omnibus_text(fit))
    if (unadjusted) sub("Pretest x Condition", "Pretest x Condition, unadjusted", text, fixed = TRUE) else text
  } else {
    sens <- fit$effects[fit$effects$contrast == "Pretest x Treatment", ]
    if (.hc3_no_interval(fit, sens)) {
      # Its HC3 standard error is undefined (issue #173).
      sprintf("%s: %s (no interval, as its HC3 standard error is undefined)", name,
              .num(sens$estimate))
    } else {
      sprintf("%s: %s (%s%% CI %s to %s)", name, .num(sens$estimate), level,
              .num(sens$conf.low), .num(sens$conf.high))
    }
  }

  condition <- as.character(adjusted$treatment)
  cell <- paste0(adjusted$condition, ", ", if (several) condition else tolower(condition))
  no_interval <- .hc3_no_interval(fit, adjusted)
  small <- .below_4_df(adjusted$df)
  mean_name <- .uncapitalized(sub(" \\(.*$", "", sub("posttest ", "", cells$y_label)))
  flagged <- c("Pretest x Treatment", .solomon_pretest_order)
  flagged <- flagged[.link_scale_flags(fit, flagged)]

  caption <- c(
    # The center of the pretested groups' means, and the other center when
    # the two differ (issue #135).
    paste0(.minus_numbers(.sensitization_adjustment(fit, cells$pretest_mean)), "."),
    sprintf("%s%% confidence intervals of each %s; %s.", level, mean_name,
            .cell_reference_label(adjusted$df)),
    # The inference, with its sources, goes on its own line, as in
    # plot_solomon_effects().
    sprintf("Inference: %s.", cells$inference),
    if (any(small)) {
      sprintf(paste("Below 4 df, where Tipton (2015) advises not to trust the test that an interval",
                    "inverts: %s."), paste(cell[small], collapse = "; "))
    },
    # The cells whose HC3 standard error is undefined (issue #173).
    if (any(no_interval)) {
      sub("^\n", "", .hc3_no_interval_caption(fit$hc3_leverage, cell[no_interval], "; "))
    },
    if (several) {
      sprintf(paste("Sensitization to a treatment: a gap between the lines unlike the gap at %s;",
                    "plot_solomon_estimation() draws its interval."), levels(adjusted$treatment)[1])
    } else {
      "Sensitization: lines that are not parallel; plot_solomon_estimation() draws its interval."
    },
    if (unadjusted) {
      paste("Pretest x Treatment: unadjusted for the pretest (sensitization_contrast =",
            "\"unadjusted\"); the means are not adjusted for the pretest.")
    },
    if (length(flagged)) .link_scale_text(fit, flagged),
    if (!is.null(bounds)) {
      tost <- equivalence_solomon(fit, bounds = bounds, alpha = alpha)
      sprintf("Equivalence test with bounds %s to %s (%s): %s.",
              .minus(format(tost$bounds[["lower"]])), .minus(format(tost$bounds[["upper"]])),
              .scale_label(tost$scale), tost$outcome)
    }
  )
  digits <- .text_digits(c(adjusted$estimate, adjusted$conf.low, adjusted$conf.high), 2L)
  each <- ifelse(
    is.finite(adjusted$conf.low),
    sprintf("%s: %s, %s%% CI %s to %s", cell, .num(adjusted$estimate, digits), level,
            .num(adjusted$conf.low, digits), .num(adjusted$conf.high, digits)),
    sprintf("%s: %s, no interval", cell, .num(adjusted$estimate, digits))
  )
  list(
    subtitle = .wrap_figure_text(subtitle, 12),
    caption = .wrap_figure_text(caption, .figure_caption_size),
    alt = sprintf("Line plot of the %ss, one line with a pretest and one without%s. %s. %s.",
                  sub("odds$", "odds value", mean_name),
                  if (crosses) ", and the observed means as crosses" else "",
                  paste(each, collapse = "; "), subtitle)
  )
}

# The reference distribution of the means' intervals: their df, or the range
# of them when they differ from mean to mean.
.cell_reference_label <- function(df) {
  if (!.df_by_row(df)) return(.reference_label(df))
  range <- unique(formatC(range(df[is.finite(df)]), format = "f", digits = 1))
  if (length(range) == 1L) sprintf("t reference, %s df", range) else
    sprintf("t reference, df from %s to %s", range[1], range[2])
}
