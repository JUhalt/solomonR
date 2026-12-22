# Negative-binomial (NB2) fits for fit_solomon_glm(family = "negative_binomial")
# (issue #62), following Cameron and Trivedi (2013, sec. 3.3).

# Families whose dispersion is fixed rather than estimated, so that tests use
# the normal distribution, as summary.glm() and MASS's summary for glm.nb()
# fits do.
.fixed_dispersion <- function(family) {
  family$family %in% c("binomial", "poisson") ||
    startsWith(family$family, "Negative Binomial")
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
