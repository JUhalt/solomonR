#' @export
summary.solomon_glm <- function(object, digits = 3, ...) {
  res <- list(
    call       = object$call,
    formula    = stats::formula(object$model),
    robust     = object$robust,
    cluster    = object$cluster,
    n_clusters = object$n_clusters,
    conf_level = object$conf_level,
    coefs      = object$coefficients,
    effects    = object$effects,
    pretest_mean = object$pretest_mean,
    family     = object$family
  )
  # Whether theta was estimated decides what the block on a missing pretest
  # says (issue #143).
  if (!is.null(object$theta)) res$theta <- object$theta
  # The two pretest centers and the attrition, for the lines printed when a
  # posttest is missing (issue #135). Fits made by earlier versions have
  # none of them.
  if (!is.null(object$pretest_center)) {
    res$pretest_center <- object$pretest_center
    res$pretest_mean_analyzed <- object$pretest_mean_analyzed
    res$pretest_mean_observed <- object$pretest_mean_observed
    res$pretest_n <- object$pretest_n
    res$pretest_sensitivity <- object$pretest_sensitivity
    res$attrition <- .fit_attrition(object)
  }
  # The pretested participants without a pretest, for the block printed when
  # there is one (issue #142). Fits made by earlier versions have none of
  # these elements.
  if (!is.null(object$missing_pretest)) {
    for (name in c("missing_pretest", "n_missing_pretest", "missing_pretest_share",
                   "missing_pretest_sensitivity", "missing_pretest_arm_check")) {
      res[name] <- list(object[[name]])
    }
  }
  # Pretest x Treatment adjusted and unadjusted for the pretest, for the
  # lines printed when the fit has a pretest (issue #143). Fits made by
  # earlier versions have none.
  if (!is.null(object$sensitization_check)) {
    res$sensitization_check <- object$sensitization_check
  }
  # The participants left out for a missing treatment or pretest assignment
  # (issue #213). Fits made by earlier versions do not count them.
  if (!is.null(object$n_missing_assignment)) {
    res$n_missing_assignment <- object$n_missing_assignment
  }
  # The participants left out for a missing covariate (issue #193), for the
  # block printed when there is one. Fits without covariates, and fits made
  # by earlier versions, have none.
  if (!is.null(object$n_missing_covariate)) {
    res$n_missing_covariate <- object$n_missing_covariate
    res$missing_covariates <- object$missing_covariates
    res$missing_pretest_covariate_rows <- object$missing_pretest_covariate_rows
  }
  # Those left out for a missing exposure (issue #206), in the same way.
  if (!is.null(object$n_missing_exposure)) {
    res$n_missing_exposure <- object$n_missing_exposure
    res$missing_exposure_also <- object$missing_exposure_also
    res$missing_pretest_exposure_rows <- object$missing_pretest_exposure_rows
    res$missing_pretest_exposure_covariate <- object$missing_pretest_exposure_covariate
  }
  class(res) <- "summary.solomon_glm"
  res
}

#' @export
print.summary.solomon_glm <- function(x, digits = 3, ...) {
  level <- if (is.null(x$conf_level)) 0.95 else x$conf_level
  cat("Summary: Solomon GLM (unified model)\n")
  cat("Formula: ", .formula_line(x$formula), "\n", sep = "")
  cat("Covariance: ", .solomon_vcov_label(x), "\n\n", sep = "")
  .solomon_glm_tables(x$coefs, x$effects, digits, level)
  if (is.finite(.null_na(x$pretest_mean))) cat("\n")
  .glm_pretest_note(x, digits)
  .center_output(x, digits)
  .sensitization_output(x, digits)
  .missing_pretest_output(x, digits)
  .missing_assignment_output(x)
  .missing_covariate_output(x)
  .missing_exposure_output(x)
  invisible(x)
}

#' @export
summary.solomon_classic <- function(object, ...) {
  class(object) <- c("summary.solomon_classic", setdiff(class(object), "summary.solomon_classic"))
  object
}

#' @export
print.summary.solomon_classic <- function(x, digits = 3, ...) {
  print.solomon_classic(x, digits = digits, ...)
}
