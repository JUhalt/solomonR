# Negative-binomial (NB2) fits for fit_solomon_glm(family = "negative_binomial")
# (issue #62), following Cameron and Trivedi (2013, sec. 3.3).

# Families whose dispersion is fixed rather than estimated, so that tests use
# the normal distribution, as summary.glm() and MASS's summary for glm.nb()
# fits do.
.fixed_dispersion <- function(family) {
  family$family %in% c("binomial", "poisson") ||
    startsWith(family$family, "Negative Binomial")
}

# The dispersion of the glm fit `fit`: 1 for the families above, and R's
# estimate for the others. summary.glm() takes 1 only for the binomial and
# Poisson families, and for a glm.nb() fit, whose class has its own method;
# the family object of MASS::negative.binomial(theta) gives it no dispersion,
# so it estimates one. An NB2 model with theta given has none to estimate:
# its variance is mu + mu^2 / theta (Cameron & Trivedi, 2013, p. 83;
# issue #205). HC3 and CR2 covariances do not depend on the dispersion.
.glm_dispersion <- function(fit) {
  if (.fixed_dispersion(stats::family(fit))) 1 else summary(fit)$dispersion
}

# The model-based covariance of the coefficients of the glm fit `fit`, with
# that dispersion. Every model-based covariance of a glm comes from this
# function or from .glm_dispersion(), not from vcov() or summary() alone.
.model_vcov <- function(fit) {
  if (.fixed_dispersion(stats::family(fit))) {
    stats::vcov(fit, dispersion = 1)
  } else {
    stats::vcov(fit)
  }
}

.is_negbin <- function(family) {
  startsWith(family$family, "Negative Binomial")
}

# Whether a fit of fit_solomon_glm() estimated theta, that is, was made with
# family = "negative_binomial". The theta of a fit made with
# MASS::negative.binomial(theta) was given, and a refit keeps it.
.theta_estimated <- function(fit) inherits(fit$model, "negbin")

# The `family` that makes fit_solomon_glm() fit the family of `fit` again.
.refit_family <- function(fit) {
  if (.theta_estimated(fit)) "negative_binomial" else fit$family
}

# NB2 maximum-likelihood fit. When the counts show little overdispersion, the
# estimate of theta grows without bound and glm.nb() warns that its iteration
# limit was reached; that is reported once, as a classed warning.
# `contrasts`, a list as glm.nb() takes it, codes the factors; it is passed
# only when given, as in .fit_model().
.fit_negbin <- function(fml, df, contrasts = NULL) {
  boundary <- FALSE
  fit <- withCallingHandlers(
    if (is.null(contrasts)) {
      MASS::glm.nb(fml, data = df, na.action = stats::na.exclude)
    } else {
      MASS::glm.nb(fml, data = df, na.action = stats::na.exclude, contrasts = contrasts)
    },
    warning = function(w) {
      if (grepl("iteration limit reached|alternation limit reached", conditionMessage(w))) {
        boundary <<- TRUE
        invokeRestart("muffleWarning")
      }
    }
  )

  if (boundary || !is.null(fit$th.warn)) {
    warning(structure(
      class = c("solomonR_theta_boundary_warning", "warning", "condition"),
      list(
        message = sprintf(paste0(
          "The negative-binomial dispersion parameter did not converge ",
          "(theta = %.3g), which happens when the counts show little ",
          "overdispersion. The coefficients are then close to those of ",
          "family = poisson(), which may be preferred."
        ), fit$theta),
        call = NULL
      )
    ))
  }

  fit
}
