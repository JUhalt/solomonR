# A covariate or a pretest far from zero relative to its spread, or on a
# scale far from 1 (#137). Adding a constant to a covariate, or to the
# pretest, is a reparameterization of the model: no treatment contrast,
# pretest effect, standard error, degrees of freedom, or p-value may change
# beyond rounding, and the intercept moves by the constant times the
# covariate's coefficient; so is a change of scale. The tests shift by 10^6
# standard deviations, the criterion of the issue, and compare with the
# data as given; the inference of fit_solomon_glm() is computed with the
# numeric covariates standardized and the pretest scaled, and on data whose
# covariates are near zero it must reproduce master (d446577), which was
# accurate there.

# The data sets of fixtures/covariate-location-master.R: four groups of 30
# and three conditions in groups of 25, with clusters (`site`), missing
# posttests, and the covariates `age` (mean 40), `sex` (0/1), and `z`.
location_data <- function() readRDS(test_path("fixtures", "covariate-location-master.rds"))$data

location_families <- list(
  gaussian = list(y = "y_g", family = stats::gaussian(), tolerance = 1e-8),
  logit = list(y = "y_b", family = stats::binomial(), tolerance = 1e-6),
  poisson = list(y = "y_p", family = stats::poisson(), tolerance = 1e-6),
  negbin = list(y = "y_nb", family = "negative_binomial", tolerance = 1e-6)
)

shift_by <- function(x, k) x + k * stats::sd(x, na.rm = TRUE)

# The fit with `k_covariates` standard deviations added to `age` and `z`,
# and `k_pretest` to the pretest.
location_fit <- function(d, family, robust, k_covariates = 0, k_pretest = 0, ...) {
  f <- location_families[[family]]
  four <- !"cond" %in% names(d)
  suppressWarnings(fit_solomon_glm(
    d[[f$y]], if (four) d$treat else d$cond, d$pretested, shift_by(d$pre, k_pretest),
    covariates = data.frame(age = shift_by(d$age, k_covariates), sex = d$sex,
                            z = shift_by(d$z, k_covariates)),
    robust = robust, cluster = if (robust == "CR2") d$site, family = f$family,
    control = if (!four) "Ctl", ...
  ))
}

# The constants that `k` standard deviations add to `age` and `z`.
location_shift <- function(d, k) {
  c(age = k * stats::sd(d$age, na.rm = TRUE), z = k * stats::sd(d$z))
}

# Two fits estimate the same contrasts: the effects table, the pretest
# effects at both centers, and the omnibus tests.
expect_same_effects <- function(fit, ref, tolerance, info) {
  expect_equal(fit$effects, ref$effects, tolerance = tolerance, info = info)
  if (!is.null(ref$pretest_sensitivity)) {
    expect_equal(fit$pretest_sensitivity[c("effects", "difference", "slope")],
                 ref$pretest_sensitivity[c("effects", "difference", "slope")],
                 tolerance = tolerance, info = info)
  }
  expect_equal(fit$omnibus, ref$omnibus, tolerance = tolerance, info = info)
}

# The fit of data shifted by `shift` (named by covariate) equals that of
# the data as given: the contrasts, every coefficient but the intercept, and
# their covariance; the intercept moves by the shift times the coefficients.
expect_shift_invariant <- function(fit, ref, shift = NULL, tolerance, info) {
  expect_same_effects(fit, ref, tolerance, info)
  terms <- setdiff(ref$coefficients$term, "(Intercept)")
  rows <- function(x) as.data.frame(x$coefficients)[x$coefficients$term %in% terms, ]
  expect_equal(rows(fit), rows(ref), tolerance = tolerance, info = info)
  expect_equal(as.matrix(fit$vcov)[terms, terms], as.matrix(ref$vcov)[terms, terms],
               tolerance = tolerance, info = info)
  b <- stats::setNames(fit$coefficients$estimate, fit$coefficients$term)
  b0 <- unname(ref$coefficients$estimate[ref$coefficients$term == "(Intercept)"])
  expect_equal(b[["(Intercept)"]] + sum(shift * b[names(shift)]), b0, tolerance = tolerance,
               info = info)
}


test_that("the example of #137 fits, and as with the covariate centered", {
  withr::local_seed(11)
  n <- 30; g <- rep(1:4, each = n)
  treat <- c(1, 0, 1, 0)[g]; pretested <- c(1, 1, 0, 0)[g]
  pre <- ifelse(pretested == 1, rnorm(4 * n), NA)
  y <- 0.3 * treat + ifelse(is.na(pre), 0, 0.5 * pre) + rnorm(4 * n)
  z <- 10000 + rnorm(4 * n)
  expect_no_error(fit_solomon_glm(y, treat, pretested, pre, covariates = data.frame(z = z)))
  for (robust in c("HC3", "none")) {
    fit <- fit_solomon_glm(y, treat, pretested, pre, covariates = data.frame(z = z),
                           robust = robust)
    ref <- fit_solomon_glm(y, treat, pretested, pre, covariates = data.frame(z = z - 10000),
                           robust = robust)
    expect_shift_invariant(fit, ref, c(z = 10000), 1e-8, info = robust)
  }
})

test_that("a shift of the covariates or the pretest changes no fit with one or several treatments", {
  skip_on_cran()
  d <- location_data()
  for (design in c("four", "six")) {
    for (family in names(location_families)) {
      for (robust in c("none", "HC3", "CR2")) {
        if (family == "negbin" && robust == "CR2") next
        tolerance <- location_families[[family]]$tolerance
        info <- paste(design, family, robust)
        ref <- location_fit(d[[design]], family, robust)
        expect_shift_invariant(location_fit(d[[design]], family, robust, k_covariates = 1e6),
                               ref, location_shift(d[[design]], 1e6), tolerance,
                               info = paste(info, "covariates"))
        expect_shift_invariant(location_fit(d[[design]], family, robust, k_pretest = 1e6),
                               ref, NULL, tolerance, info = paste(info, "pretest"))
      }
    }
  }
})

test_that("a shift changes no fit with the observed center (#135)", {
  skip_on_cran()
  d <- location_data()
  for (design in c("four", "six")) {
    for (robust in c("none", "HC3", "CR2")) {
      info <- paste(design, robust)
      ref <- location_fit(d[[design]], "gaussian", robust, pretest_center = "observed")
      expect_true(ref$pretest_sensitivity$differ)
      expect_shift_invariant(
        location_fit(d[[design]], "gaussian", robust, k_covariates = 1e6,
                     pretest_center = "observed"),
        ref, location_shift(d[[design]], 1e6), 1e-8, info = paste(info, "covariates")
      )
      expect_shift_invariant(
        location_fit(d[[design]], "gaussian", robust, k_pretest = 1e6,
                     pretest_center = "observed"),
        ref, NULL, 1e-8, info = paste(info, "pretest")
      )
    }
  }
})

test_that("a change of the covariates' scale changes no contrast", {
  d <- location_data()$four
  for (robust in c("HC3", "CR2")) {
    ref <- location_fit(d, "gaussian", robust)
    for (s in c(1e-8, 1e8)) {
      scaled <- d
      scaled$z <- d$z * s
      scaled$age <- d$age * s
      expect_same_effects(location_fit(scaled, "gaussian", robust), ref, 1e-8,
                          info = paste(robust, s))
    }
  }
})

test_that("a change of the pretest's scale changes no contrast", {
  skip_on_cran()
  # The pretest is divided by the power of two nearest its standard
  # deviation for the inference, so a scale of 1e-8 or 1e8, which is not a
  # power of two, leaves only rounding error. The slope scales with it.
  d <- location_data()
  same <- function(fit, ref, s, tolerance, info) {
    expect_equal(fit$effects, ref$effects, tolerance = tolerance, info = info)
    expect_equal(fit$omnibus, ref$omnibus, tolerance = tolerance, info = info)
    expect_equal(fit$pretest_sensitivity[c("effects", "difference")],
                 ref$pretest_sensitivity[c("effects", "difference")], tolerance = tolerance,
                 info = info)
    expect_equal(fit$pretest_sensitivity$slope * s, ref$pretest_sensitivity$slope,
                 tolerance = tolerance, info = info)
  }
  for (design in c("four", "six")) {
    for (family in c("gaussian", "logit")) {
      tolerance <- location_families[[family]]$tolerance
      for (robust in c("none", "HC3", "CR2")) {
        for (center in c("analyzed", "observed")) {
          info <- paste(design, family, robust, center)
          ref <- location_fit(d[[design]], family, robust, pretest_center = center)
          for (s in c(1e-8, 1e8)) {
            scaled <- d[[design]]
            scaled$pre <- d[[design]]$pre * s
            same(location_fit(scaled, family, robust, pretest_center = center), ref, s,
                 tolerance, paste(info, s))
          }
        }
      }
    }
  }

  # The delta method of marginal_solomon() and the cells of
  # plot_sensitization().
  marginal <- function(fit) suppressWarnings(marginal_solomon(fit, method = "delta"))$effects
  cells <- function(fit) {
    plot_sensitization(fit)$data[, c("estimate", "std.error", "df", "conf.low", "conf.high")]
  }
  for (robust in c("none", "HC3", "CR2")) {
    for (s in c(1e-8, 1e8)) {
      scaled <- d$four
      scaled$pre <- d$four$pre * s
      expect_equal(marginal(location_fit(scaled, "logit", robust)),
                   marginal(location_fit(d$four, "logit", robust)), tolerance = 1e-6,
                   info = paste(robust, s))
      expect_equal(cells(location_fit(scaled, "gaussian", robust)),
                   cells(location_fit(d$four, "gaussian", robust)), tolerance = 1e-8,
                   info = paste(robust, s))
    }
  }
})

test_that("covariate fits return the model and the coefficients for the covariates as given", {
  d <- location_data()$four
  for (robust in c("none", "HC3", "CR2")) {
    fit <- location_fit(d, "gaussian", robust, k_covariates = 1e3)
    expect_identical(fit$model$data$age, shift_by(d$age, 1e3))
    expect_identical(fit$model$data$z, shift_by(d$z, 1e3))
    expect_equal(fit$coefficients$estimate, unname(stats::coef(fit$model)), tolerance = 1e-8)

    # The standardized coefficients and covariance map to those as given.
    s <- fit$covariate_scaling
    expect_named(s, c("means", "scales", "coefficients", "vcov"))
    expect_named(s$means, c("pre_obs", "age", "sex", "z"))
    expect_identical(s$means[["pre_obs"]], 0)
    expect_identical(s$scales[["pre_obs"]], 8)
    M <- .covariate_map(fit$model, s)
    expect_equal(unname(drop(M %*% s$coefficients)), fit$coefficients$estimate,
                 tolerance = 1e-12)
    expect_equal(M %*% as.matrix(s$vcov) %*% t(M), as.matrix(fit$vcov), tolerance = 1e-12)
    # With a numeric covariate the CR2 covariance of the standardized model
    # is a matrix, computed in an orthonormal basis (.cr2_basis()).
    if (robust == "CR2") expect_false(inherits(s$vcov, "clubSandwich"))
  }

  # With a pretest and no numeric covariate, only the pretest is scaled, by
  # a power of two near its standard deviation of about 10, and the CR2
  # covariance is a matrix.
  fit <- suppressWarnings(fit_solomon_glm(d$y_g, d$treat, d$pretested, d$pre,
                                          covariates = data.frame(group = factor(d$sex)),
                                          robust = "CR2", cluster = d$site))
  expect_identical(fit$covariate_scaling$means, c(pre_obs = 0))
  expect_identical(fit$covariate_scaling$scales, c(pre_obs = 8))
  expect_s3_class(fit$covariate_scaling$vcov, "clubSandwich")
  expect_false(inherits(fit$vcov, "clubSandwich"))

  # With neither, the fit is as before: no standardization, and the CR2
  # covariance is the clubSandwich object.
  fit <- suppressWarnings(fit_solomon_glm(d$y_g, d$treat, d$pretested,
                                          covariates = data.frame(group = factor(d$sex)),
                                          robust = "CR2", cluster = d$site))
  expect_null(fit$covariate_scaling)
  expect_s3_class(fit$vcov, "clubSandwich")
})

test_that("without a pretest, a covariate named y_pre is standardized like any other", {
  # A covariate cannot be named pre_obs, the model's name for the pretest
  # (issue #174), so the code that told such a covariate from the pretest
  # can no longer be reached by a new fit. One named y_pre, as the pretest
  # argument is named, is standardized like any other covariate.
  d <- location_data()$four
  fit_with <- function(name) {
    covariates <- data.frame(10 * d$z + 1e6)
    names(covariates) <- name
    suppressWarnings(fit_solomon_glm(d$y_g, d$treat, d$pretested, covariates = covariates))
  }
  fit <- fit_with("y_pre")
  ref <- fit_with("x")
  expect_equal(fit$effects, ref$effects, tolerance = 1e-10)
  expect_equal(unname(fit$covariate_scaling$scales), unname(ref$covariate_scaling$scales))
  expect_equal(fit$coefficients$estimate, ref$coefficients$estimate, tolerance = 1e-10)
})

test_that("a date covariate is standardized as the days it enters the model as", {
  d <- location_data()$four
  days <- round(30 * d$z)
  fit_with <- function(when) {
    suppressWarnings(fit_solomon_glm(d$y_g, d$treat, d$pretested, d$pre,
                                     covariates = data.frame(when = when)))
  }
  fit <- fit_with(as.Date("2020-01-01") + days)
  expect_named(fit$covariate_scaling$means, c("pre_obs", "when"))
  expect_shift_invariant(fit, fit_with(days), c(when = as.numeric(as.Date("2020-01-01"))),
                         1e-8, info = "date")
})

test_that("a numeric covariate with a class is standardized as the numbers it enters as", {
  # A column wrapped in I(), and a labeled column of class haven_labelled,
  # as haven::read_sav() returns for a variable with value labels.
  d <- location_data()$four
  labeled <- function(x) {
    structure(x, labels = c(low = 0), class = c("haven_labelled", "vctrs_vctr", "double"))
  }
  shift <- 1e6 * stats::sd(d$z)
  for (robust in c("HC3", "CR2")) {
    fit_with <- function(z) {
      covariates <- data.frame(row = seq_along(z))
      covariates$z <- z
      suppressWarnings(fit_solomon_glm(d$y_g, d$treat, d$pretested, d$pre,
                                       covariates = covariates["z"], robust = robust,
                                       cluster = if (robust == "CR2") d$site))
    }
    ref <- fit_with(d$z)
    for (class in c("AsIs", "haven_labelled")) {
      z <- if (class == "AsIs") I(d$z + shift) else labeled(d$z + shift)
      fit <- fit_with(z)
      expect_s3_class(fit$model$data$z, class)
      expect_named(fit$covariate_scaling$means, c("pre_obs", "z"))
      expect_shift_invariant(fit, ref, c(z = shift), 1e-8, info = paste(robust, class))
    }
  }
})

test_that("the warnings, theta, and dispersion come from the standardized fit", {
  # Two nearly collinear covariates 10^6 standard deviations from zero: the
  # negative-binomial fit as given warns that theta did not converge, and
  # the same model standardized does not.
  d <- withr::with_seed(137, {
    n <- 40
    g <- rep(1:4, each = n)
    treat <- c(1, 0, 1, 0)[g]
    pretested <- c(1, 1, 0, 0)[g]
    pre <- ifelse(pretested == 1, round(stats::rnorm(4 * n) * 2^16) / 2^16, NA)
    z <- round(stats::rnorm(4 * n) * 2^16) / 2^16
    y <- 0.4 * treat + ifelse(is.na(pre), 0, 0.5 * pre) + 0.3 * z + stats::rnorm(4 * n)
    # Draws left unused, so that z2 and y_nb are those the test was
    # written with.
    stats::rbinom(4 * n, 1, stats::plogis(y - 0.3))
    z2 <- z + round(stats::rnorm(4 * n) * 4) * 2^-16
    data.frame(treat, pretested, pre, z, z2,
               y_nb = MASS::rnegbin(4 * n, mu = exp(0.5 + y / 3), theta = 2))
  })
  shift <- round(1e6 * stats::sd(d$z) * 2^16) / 2^16
  fit_with <- function(s) {
    fit_solomon_glm(d$y_nb, d$treat, d$pretested, d$pre, family = "negative_binomial",
                    covariates = data.frame(z = d$z + s, z2 = d$z2 + s))
  }
  expect_no_warning(ref <- fit_with(0))
  expect_no_warning(fit <- fit_with(shift))
  expect_equal(fit$theta, ref$theta, tolerance = 1e-8)
  expect_equal(fit$dispersion, ref$dispersion, tolerance = 1e-8)
  expect_shift_invariant(fit, ref, c(z = shift, z2 = shift), 1e-6, info = "negbin")
  expect_identical(stats::model.frame(fit$model)$z, d$z + shift)
})

test_that("the influence functions from the QR decomposition equal the cross-products", {
  d <- location_data()$four
  cross_products <- function(model) {
    X <- stats::model.matrix(model)
    bread <- solve(crossprod(X, model$weights * X))
    list(influence = (X * (model$weights * model$residuals)) %*% bread,
         hat = rowSums((X %*% bread) * X) * model$weights)
  }
  same <- function(got, ref, info) {
    expect_equal(unname(got$influence), unname(ref$influence), tolerance = 1e-10, info = info)
    expect_identical(colnames(got$influence), colnames(ref$influence))
    expect_equal(unname(got$hat), unname(ref$hat), tolerance = 1e-10, info = info)
  }
  d$pre_obs <- ifelse(d$pretested == 1, d$pre - mean(d$pre, na.rm = TRUE), 0)
  # Two rows with a prior weight of zero, which the decomposition leaves out.
  d$w <- replace(rep(1, nrow(d)), c(1, 70), 0)
  models <- list(
    gaussian = stats::glm(y_g ~ treat * pretested + pre_obs + age + z, data = d,
                          na.action = stats::na.exclude),
    logit = stats::glm(y_b ~ treat * pretested + pre_obs + age + z, data = d,
                       family = stats::binomial(), na.action = stats::na.exclude),
    negbin = MASS::glm.nb(y_nb ~ treat * pretested + pre_obs + age + z, data = d,
                          na.action = stats::na.exclude),
    weighted = stats::glm(y_g ~ treat * pretested + pre_obs + age + z, data = d, weights = w,
                          na.action = stats::na.exclude)
  )
  for (name in names(models)) {
    model <- models[[name]]
    got <- .glm_influence(model)
    same(got, cross_products(model), name)
    # Without the fit's decomposition, the weighted design is decomposed
    # again.
    model$qr <- NULL
    same(.glm_influence(model), got, paste(name, "decomposed again"))
  }
  zero <- models$weighted$weights == 0
  expect_equal(sum(zero), 2L)
  expect_true(all(got$influence[zero, ] == 0))
  expect_true(all(got$hat[zero] == 0))
})

test_that("the influence functions stay accurate when a covariate is far from zero", {
  # The cross-products of this design are numerically singular. The
  # influence on every coefficient but the intercept, and the hat values,
  # do not depend on where the covariate lies.
  d <- location_data()$four
  d$pre_obs <- ifelse(d$pretested == 1, d$pre - mean(d$pre, na.rm = TRUE), 0)
  d$far <- d$z + 1e7
  terms <- c("treat", "pretested", "pre_obs", "treat:pretested")
  for (y in c("y_g", "y_b")) {
    family <- if (y == "y_g") stats::gaussian() else stats::binomial()
    fit_with <- function(z) {
      stats::glm(stats::as.formula(paste(y, "~ treat * pretested + pre_obs +", z)), data = d,
                 family = family, na.action = stats::na.exclude)
    }
    far <- fit_with("far")
    near <- fit_with("z")
    X <- stats::model.matrix(far)
    expect_error(solve(crossprod(X, far$weights * X)), "singular")
    got <- .glm_influence(far)
    ref <- .glm_influence(near)
    expect_equal(got$influence[, terms], ref$influence[, terms], tolerance = 1e-6, info = y)
    expect_equal(got$influence[, "far"], ref$influence[, "z"], tolerance = 1e-6, info = y)
    expect_equal(got$hat, ref$hat, tolerance = 1e-6, info = y)
  }
})

test_that("a shift of the covariates or the pretest changes no marginal contrast", {
  skip_on_cran()
  d <- location_data()$four
  marginal <- function(fit, ...) suppressWarnings(marginal_solomon(fit, ...))
  same <- function(a, b, info) {
    expect_equal(a$effects, b$effects, tolerance = 1e-6, info = info)
    expect_equal(a$risks, b$risks, tolerance = 1e-6, info = info)
    expect_equal(a$rates, b$rates, tolerance = 1e-6, info = info)
    expect_equal(a$pretest_sensitivity$effects, b$pretest_sensitivity$effects,
                 tolerance = 1e-6, info = info)
  }
  for (robust in c("none", "HC3", "CR2")) {
    ref <- location_fit(d, "logit", robust)
    for (target in c("covariates", "pretest")) {
      fit <- if (target == "covariates") {
        location_fit(d, "logit", robust, k_covariates = 1e6)
      } else {
        location_fit(d, "logit", robust, k_pretest = 1e6)
      }
      info <- paste(robust, target)
      same(marginal(fit, method = "delta"), marginal(ref, method = "delta"), info)
      same(marginal(fit, method = "delta", pretest_center = "observed"),
           marginal(ref, method = "delta", pretest_center = "observed"), paste(info, "observed"))
    }
  }

  # The bootstrap refits every resample with the covariates standardized.
  ref <- marginal(location_fit(d, "logit", "HC3"), R = 199, seed = 1)
  boot <- marginal(location_fit(d, "logit", "HC3", k_covariates = 1e6), R = 199, seed = 1)
  expect_identical(boot$failures, ref$failures)
  expect_equal(boot$failures, 0)
  same(boot, ref, "bootstrap")

  # Counts, by the delta method.
  for (family in c("poisson", "negbin")) {
    same(marginal(location_fit(d, family, "HC3", k_covariates = 1e6)),
         marginal(location_fit(d, family, "HC3")), family)
  }
})

test_that("a shift of the covariates changes no adjusted cell mean or permutation test", {
  skip_on_cran()
  d <- location_data()
  cells <- function(fit) {
    plot_sensitization(fit)$data[, c("estimate", "std.error", "df", "conf.low", "conf.high")]
  }
  for (design in c("four", "six")) {
    for (robust in c("none", "HC3", "CR2")) {
      expect_equal(cells(location_fit(d[[design]], "gaussian", robust, k_covariates = 1e6)),
                   cells(location_fit(d[[design]], "gaussian", robust)), tolerance = 1e-8,
                   info = paste(design, robust))
    }
  }

  perm <- function(fit) perm_solomon(fit, reps = 99, seed = 1)
  ref <- perm(location_fit(d$four, "gaussian", "HC3"))
  shifted <- perm(location_fit(d$four, "gaussian", "HC3", k_covariates = 1e6))
  expect_equal(shifted$z_obs, ref$z_obs, tolerance = 1e-8)
  expect_identical(shifted$p_perm, ref$p_perm)
  expect_identical(shifted$valid_reps, ref$valid_reps)
})

test_that("fit_solomon_mi() and tipping_point_solomon() do not depend on the pretest's location", {
  # Posttests are missing in both pretested groups, whose imputation models
  # regress on the pretest. They center it, so the draws of a seed, and
  # with them the pooled results, are the same wherever the pretest lies;
  # uncentered, they differed by Monte Carlo error, and from about 10^7
  # standard deviations the models took the pretest to be constant.
  d <- location_data()$four
  pre <- d$pretested == 1
  expect_true(all(tapply(is.na(d$y_g[pre]), d$treat[pre], any)))
  mi <- function(k, robust) {
    shifted <- d
    shifted$pre <- shift_by(d$pre, k)
    fit_solomon_mi(y_g, treat, pretested, pre, m = 20, seed = 1, robust = robust,
                   data = shifted)$effects
  }
  for (robust in c("HC3", "none")) {
    ref <- mi(0, robust)
    for (k in c(1, 1e4, 1e6)) {
      expect_equal(mi(k, robust), ref, tolerance = 1e-8, info = paste(robust, k))
    }
    expect_equal(mi(1e8, robust), ref, tolerance = 1e-5, info = paste(robust, 1e8))
  }

  tipping <- function(k) {
    shifted <- d
    shifted$pre <- shift_by(d$pre, k)
    tp <- tipping_point_solomon(y_g, treat, pretested, pre, contrast = "Pretest x Treatment",
                                groups = 1, deltas = seq(-2, 2, by = 0.5), m = 20, seed = 1,
                                data = shifted)
    tp[c("results", "tipping", "tipping_sd")]
  }
  ref <- tipping(0)
  for (k in c(1e4, 1e6)) expect_equal(tipping(k), ref, tolerance = 1e-8, info = k)
})

test_that("fit_solomon_mi() does not depend on the pretest's scale", {
  # The analysis of the completed data sets inverted X'X with the pretest as
  # given, which a pretest standard deviation of 1e-8 or 1e7 made singular.
  # It now divides the centered pretest by the power of two nearest its
  # standard deviation, as fit_solomon_glm() does. Posttests are missing in
  # every group.
  d <- withr::with_seed(2026, {
    n <- 30
    g <- rep(1:4, each = n)
    treat <- c(1, 0, 1, 0)[g]
    pretested <- c(1, 1, 0, 0)[g]
    pre <- ifelse(pretested == 1, round(stats::rnorm(4 * n, sd = 1.7) * 2^16) / 2^16, NA)
    y <- 0.3 * treat + 0.25 * treat * pretested + ifelse(is.na(pre), 0, 0.6 * pre) +
      stats::rnorm(4 * n)
    y[c(2, 5, 11, 17, 23, 29, 33, 38, 41, 47, 52, 58, 66, 71, 95, 102, 117)] <- NA
    data.frame(y, treat, pretested, pre)
  })
  expect_true(all(tapply(is.na(d$y), d$treat + 2 * d$pretested, any)))
  mi <- function(s, robust) {
    fit_solomon_mi(d$y, d$treat, d$pretested, d$pre * s, m = 20, seed = 7,
                   robust = robust)$effects
  }
  for (robust in c("HC3", "none")) {
    ref <- mi(1, robust)
    for (s in c(1e-8, 1e7, 1e8)) {
      expect_equal(mi(s, robust), ref, tolerance = 1e-8, info = paste(robust, s))
    }
    # Dividing by a power of two is exact, so a pretest multiplied by one
    # gives the same draws and the same results, to the last bit.
    for (s in c(2^-20, 2^20)) expect_identical(mi(s, robust), ref, info = paste(robust, s))
  }
})

test_that("a shift of the pretest changes no fit_solomon_mmrm() result", {
  skip_on_cran()
  # fit_solomon_mmrm() was already shift-invariant before #137, which
  # changed nothing in it; the issue asks for this test as a guard.
  skip_if_not_installed("mmrm", "0.3.13")
  long <- withr::with_seed(137, {
    m <- 30
    g <- rep(1:4, each = m)
    treat <- as.integer(g %in% c(1, 3))
    pretested <- as.integer(g <= 2)
    a <- stats::rnorm(4 * m)
    person <- stats::rnorm(4 * m, sd = 0.6)
    y <- sapply(1:3, function(t) {
      0.2 * pretested + c(0.5, 0.4, 0.3)[t] * treat + 0.6 * a + person +
        stats::rnorm(4 * m, sd = c(0.6, 0.7, 0.8)[t])
    })
    long <- data.frame(id = rep(seq_len(4 * m), 3), occasion = rep(1:3, each = 4 * m),
                       y_post = as.vector(y), treat = rep(treat, 3),
                       pretested = rep(pretested, 3),
                       y_pre = rep(ifelse(pretested == 1, 50 + 10 * a, NA), 3))
    low <- which(pretested == 1)[order(a[pretested == 1])][c(1, 4, 9)]
    long$y_post[long$id %in% low] <- NA
    long$y_post[long$occasion > 1 & stats::runif(nrow(long)) < 0.15] <- NA
    long
  })
  shifted <- long
  shifted$y_pre <- shift_by(long$y_pre, 1e6)
  for (df in c("kenward-roger", "satterthwaite")) {
    for (center in c("analyzed", "observed")) {
      fit <- function(data) {
        fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, df = df,
                         data = data, pretest_center = center)
      }
      ref <- fit(long)
      expect_true(ref$pretest_sensitivity$differ)
      expect_same_effects(fit(shifted), ref, 1e-6, info = paste(df, center))
    }
  }
})

test_that("a shift of the pretest changes no SEM ANCOVA or comparison of methods", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # The ANCOVA SEM lost accuracy far from zero: at 10^4 standard
  # deviations its p-values were off by 7% to 100% of their value, or it
  # stopped, as it did from 10^6, where compare_solomon_methods() lost its
  # SEM ANCOVA row.
  d <- location_data()$four
  sem <- function(k) {
    suppressWarnings(fit_solomon_sem(d$y_g, d$treat, d$pretested, shift_by(d$pre, k),
                                     ancova = TRUE))$effects
  }
  ref <- sem(0)
  for (k in c(1e4, 1e6)) expect_equal(sem(k), ref, tolerance = 1e-6, info = k)

  complete <- d[!is.na(d$y_g), ]
  methods <- function(k) {
    suppressWarnings(compare_solomon_methods(complete$y_g, complete$treat, complete$pretested,
                                             shift_by(complete$pre, k)))$results
  }
  ref <- methods(0)
  shifted <- methods(1e6)
  expect_true(any(startsWith(shifted$method, "SEM ANCOVA")))
  expect_equal(shifted, ref, tolerance = 1e-6)

  # The latent ANCOVA, with every pretest item shifted.
  items <- withr::with_seed(2026, {
    n <- 240
    treat <- rep(c(1, 0, 1, 0), each = n / 4)
    pretested <- rep(c(1, 1, 0, 0), each = n / 4)
    pre <- stats::rnorm(n)
    post <- 0.5 * treat + 0.1 * treat * pretested + 0.35 * pre * pretested + stats::rnorm(n)
    item <- function(f, loading) loading * f + stats::rnorm(n, 0, 0.6)
    data.frame(treat, pretested,
               post1 = item(post, 0.8), post2 = item(post, 0.7), post3 = item(post, 0.9),
               pre1 = ifelse(pretested == 1, item(pre, 0.8), NA),
               pre2 = ifelse(pretested == 1, item(pre, 0.7), NA),
               pre3 = ifelse(pretested == 1, item(pre, 0.9), NA))
  })
  latent <- function(k) {
    x <- items
    for (j in c("pre1", "pre2", "pre3")) x[[j]] <- shift_by(x[[j]], k)
    suppressWarnings(fit_solomon_sem_latent(
      x, c("post1", "post2", "post3"), x$treat, x$pretested,
      pre_items = c("pre1", "pre2", "pre3"), ancova = TRUE, check_invariance = FALSE
    ))
  }
  ref <- latent(0)
  for (k in c(1e4, 1e6)) {
    fit <- latent(k)
    expect_equal(fit$effects_pre, ref$effects_pre, tolerance = 1e-6, info = k)
    expect_equal(fit$effects, ref$effects, tolerance = 1e-6, info = k)
  }
})

test_that("a contrast's difference between the centers that is only rounding error has no sign", {
  # A small real difference keeps its sign.
  d <- data.frame(contrast = c("Pretest effect | control", "Pretest effect | treated"),
                  analyzed = c(1.2, 0.5), observed = c(1.2 * (1 + 2^-52), 0.500264))
  d$difference <- d$analyzed - d$observed
  expect_true(d$difference[1] < 0)
  lines <- .center_table(d, 3)
  expect_match(lines[2], " 0[.]000$")
  expect_false(grepl("-0[.]000", lines[2]))
  expect_match(lines[3], "-0[.]000$")
})

test_that("a shift of the pretest changes no assumption check", {
  # The test of homogeneous slopes was NA from 10^7 standard deviations,
  # where lm() took the pretest to be collinear with its interaction.
  d <- location_data()
  check <- function(design, k) {
    x <- d[[design]]
    four <- design == "four"
    check_solomon_assumptions(x$y_g, if (four) x$treat else x$cond, x$pretested,
                              shift_by(x$pre, k), control = if (!four) "Ctl")
  }
  for (design in c("four", "six")) {
    ref <- check(design, 0)
    expect_true(is.finite(ref$ancova_slope_homogeneity_p))
    for (k in c(1e6, 1e8)) {
      expect_equal(check(design, k), ref, tolerance = 1e-6, info = paste(design, k))
    }
  }
})


# ---- collinear covariates ----------------------------------------------------------

# The data set of fixtures/collinear-master.R: four groups of 30, or three
# conditions, with a score `z`, two posttests missing, and 12 sites.
collinear_set <- function() readRDS(test_path("fixtures", "collinear-master.rds"))$data

# The fit to `covariates`, for four groups or three conditions.
collinear_pair_fit <- function(d, design, covariates, robust = "HC3", y = NULL, ...) {
  four <- design == "four"
  if (is.null(y)) y <- if (four) d$y4 else d$y6
  fit_solomon_glm(y, if (four) d$treat else d$cond, d$pretested, d$pre,
                  covariates = covariates, robust = robust,
                  cluster = if (robust == "CR2") d$site, control = if (!four) "Ctl", ...)
}

# `expr` without the warning that glm() did not converge, which its
# standardized fit can give on designs with a condition number near 1e14:
# the rounding error of X b then moves the deviance by about 1e-6 between
# iterations, more than glm()'s 1e-8 criterion, and the last bits of a
# platform decide whether it settles within 25 iterations. Its estimates
# are as accurate either way. The message is matched in English and in the
# session's translation of it. Every other warning is kept.
quiet_irls <- function(expr) {
  target <- "glm.fit: algorithm did not converge"
  messages <- c(target, gettext(target, domain = "R-stats"))
  withCallingHandlers(expr, warning = function(w) {
    if (conditionMessage(w) %in% messages) {
      invokeRestart("muffleWarning")
    }
  })
}

test_that("exactly collinear covariates stop the fit wherever they lie", {
  skip_on_cran()
  # z + k and 2z + 3 are collinear. From about 10^6 standard deviations
  # from zero, the rounding error of z + k makes glm() take them for
  # distinct covariates, so the fit would go on to meaningless coefficients
  # and standard errors; master fitted them under model-based covariance
  # and stopped under HC3 and CR2 with "system is computationally
  # singular". The standardized model is checked for terms collinear but
  # for the rounding error of the values given (.collinear_positions());
  # a fixed tolerance of 1e-7 missed them from about 2.5 * 10^9 standard
  # deviations, and with 2z + treat + 3 the fit then gave the treatment
  # effect a standard error a million times too large. From about 10^11,
  # glm() catches them as given, and may name z.
  d <- collinear_set()
  collinear <- "collinear with other terms of the model: z2?[.]"
  for (design in c("four", "six")) {
    for (robust in c("none", "HC3", "CR2")) {
      for (k in c(0, 1e4, 1e6, 1e8, 3e9, 1e10, 1e12)) {
        covariates <- data.frame(z = d$z + k * stats::sd(d$z), z2 = 2 * d$z + 3)
        expect_error(collinear_pair_fit(d, design, covariates, robust), collinear,
                     info = paste(design, robust, k))
      }
    }
  }
  for (robust in c("HC3", "CR2")) {
    for (k in c(3e9, 1e10)) {
      covariates <- data.frame(z = d$z + k * stats::sd(d$z), z2 = 2 * d$z + d$treat + 3)
      expect_error(collinear_pair_fit(d, "four", covariates, robust), collinear,
                   info = paste("treat", robust, k))
    }
  }
  # Every family, with the fit as given far from zero.
  covariates <- data.frame(z = d$z + 1e6 * stats::sd(d$z), z2 = 2 * d$z + 3)
  counts <- pmax(0, round(2 + d$y4))
  expect_error(collinear_pair_fit(d, "four", covariates, y = as.integer(d$y4 > 0.2),
                                  family = stats::binomial()), collinear)
  expect_error(collinear_pair_fit(d, "four", covariates, y = counts, family = stats::poisson()),
               collinear)
  expect_error(collinear_pair_fit(d, "six", covariates, y = counts, family = "negative_binomial"),
               collinear)
})

test_that("a fit that stops gives the error without the model fit's warnings (#154)", {
  # The standardized fit gave its warnings before the checks for collinear
  # terms, so a warning that glm.fit() or theta did not converge, or the
  # noncollapsible warning of the several-treatment path, came with the
  # collinearity error. They are now held back until the checks pass. On
  # master, with R 4.6.1 on Windows, the first three cases warned; the
  # four-group binomial case gave the error alone there too, and is kept
  # for platforms on which its fit warns.
  d <- collinear_set()
  covariates <- data.frame(z = d$z + 1e6 * stats::sd(d$z), z2 = 2 * d$z + 3)
  counts <- pmax(0, round(2 + d$y4))
  collinear <- "collinear with other terms of the model: z2?[.]"
  cases <- list(
    list("four", counts, "negative_binomial"), list("six", counts, "negative_binomial"),
    list("six", as.integer(d$y6 > 0.2), stats::binomial()),
    list("four", as.integer(d$y4 > 0.2), stats::binomial())
  )
  for (case in cases) {
    warned <- character()
    expect_error(withCallingHandlers(
      collinear_pair_fit(d, case[[1]], covariates, y = case[[2]], family = case[[3]]),
      warning = function(w) {
        warned <<- c(warned, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ), collinear, info = case[[1]])
    expect_identical(warned, character(), info = case[[1]])
  }

  # A fit that goes ahead gives the model fit's warnings, in order, and
  # then the noncollapsible warning: a covariate that separates the outcome.
  ss <- withr::with_seed(31, {
    ss <- data.frame(treat = rep(c(1, 0, 1, 0), each = 30),
                     pretested = rep(c(1, 1, 0, 0), each = 30))
    ss$y_pre <- ifelse(ss$pretested == 1, stats::rnorm(120), NA)
    ss$x <- stats::rnorm(120)
    ss
  })
  classes <- character()
  fit <- withCallingHandlers(
    fit_solomon_glm(as.integer(ss$x > 0), ss$treat, ss$pretested, ss$y_pre,
                    covariates = data.frame(x = ss$x), family = stats::binomial()),
    warning = function(w) {
      classes <<- c(classes, class(w)[1])
      invokeRestart("muffleWarning")
    }
  )
  expect_s3_class(fit, "solomon_glm")
  k <- length(classes)
  expect_gt(k, 1L)
  expect_identical(classes, c(rep("simpleWarning", k - 1L), "solomonR_noncollapsible_warning"))
})

# Designs whose model fit warns: a covariate that separates a binary
# outcome, so that glm.fit() warns that fitted probabilities reached 0 or 1,
# with one treatment (four groups of 15) or two (six groups of 15, with a
# pretest). `stop` empties the unpretested control (four groups) or the
# unpretested second treatment (six groups), or leaves it one participant.
separated_fit <- function(design, stop = c("none", "empty", "single"), robust = "none") {
  stop <- match.arg(stop)
  four <- design == "four"
  k <- if (four) 4L else 6L
  n <- 15L
  x <- rep(seq(-1.4, 1.4, length.out = n), k) + rep(seq(0, by = 0.05, length.out = k), each = n)
  y <- as.integer(x > 0)
  if (four) {
    treat <- rep(c(1, 0, 1, 0), each = n)
    pretested <- rep(c(1, 1, 0, 0), each = n)
    last <- which(treat == 0 & pretested == 0)
  } else {
    treat <- rep(rep(c("Ctl", "A", "B"), each = n), 2)
    pretested <- rep(c(1, 0), each = 3L * n)
    last <- which(treat == "B" & pretested == 0)
  }
  if (stop == "empty") y[last] <- NA
  if (stop == "single") y[last[-1]] <- NA
  y_pre <- if (!four) ifelse(pretested == 1, rep(seq(-1, 1, length.out = n), k), NA)
  fit_solomon_glm(y, treat, pretested, y_pre, covariates = data.frame(x = x),
                  family = stats::binomial(), robust = robust, control = if (!four) "Ctl")
}

# The warnings `expr` signals, muffled, and its value or error.
signalled <- function(expr) {
  warnings <- list()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    warnings[[length(warnings) + 1L]] <<- w
    invokeRestart("muffleWarning")
  }), error = function(e) e)
  list(value = value, warnings = warnings)
}

test_that("a fit that stops at an empty group or a single participant under HC3 gives the error alone (#154)", {
  # On master, with R 4.6.1 on Windows, each of these designs warned that
  # glm.fit() did not converge and that fitted probabilities reached 0 or 1,
  # and, with several treatments and a pretest, gave the noncollapsible
  # warning, before the error. Under options(warn = 2) master raised the
  # first of those warnings as an error; the check's error now comes.
  empty <- "groups have no analyzable participants: Unpretested"
  single <- "HC3 standard errors are undefined because these groups have a single"
  for (design in c("four", "six")) {
    stops <- list(list("empty", "none", empty), list("single", "HC3", single))
    for (case in stops) {
      info <- paste(design, case[[1]])
      out <- signalled(separated_fit(design, case[[1]], robust = case[[2]]))
      expect_s3_class(out$value, "error")
      # The refusal of HC3 for a single participant has a class (#173).
      if (case[[1]] == "single") {
        expect_s3_class(out$value, "solomonR_hc3_singleton_error")
      }
      expect_match(conditionMessage(out$value), case[[3]], info = info)
      expect_identical(out$warnings, list(), info = info)
      withr::with_options(list(warn = 2), {
        expect_error(separated_fit(design, case[[1]], robust = case[[2]]), case[[3]], info = info)
      })
    }
  }
})

test_that("a fit that goes ahead gives each warning of the model fit as the fit signalled it (#154)", {
  # The warnings, held back until the checks pass, are the conditions the
  # model fit signalled: the same class vector, message, and call, in the
  # same order. Without holding them back (.record_warnings() mocked to let
  # them pass), the fit signals them as master did. A non-integer binomial
  # outcome gives a warning with a call, from the family's initialization.
  fits <- list(
    four = function() separated_fit("four"),
    six = function() separated_fit("six"),
    call = function() {
      fit_solomon_glm(rep(c(0.2, 0.5, 0.75, 0.4, 0.9), 12), rep(c(1, 0, 1, 0), each = 15),
                      rep(c(1, 1, 0, 0), each = 15),
                      covariates = data.frame(x = rep(seq(-1, 1, length.out = 15), 4)),
                      family = stats::binomial(), robust = "none")
    }
  )
  held <- lapply(fits, function(f) signalled(f()))
  for (name in names(fits)) {
    expect_s3_class(held[[name]]$value, c("solomon_glm", "solomon_ngroup"))
    expect_gt(length(held[[name]]$warnings), 0L)
  }
  expect_false(is.null(conditionCall(held$call$warnings[[1]])))
  expect_identical(class(held$six$warnings[[length(held$six$warnings)]]),
                   c("solomonR_noncollapsible_warning", "warning", "condition"))

  # The frame that the returned model's formula keeps holds no second
  # reference to the model fit and no held warnings, which serialize()
  # would save with the fit.
  for (name in c("four", "six")) {
    frame <- environment(stats::formula(held[[name]]$value$model))
    wraps <- vapply(mget(ls(frame), envir = frame), function(x) {
      is.list(x) && !is.object(x) && length(x) > 0L &&
        any(vapply(x, function(e) inherits(e, c("glm", "condition")) ||
                     (is.list(e) && length(e) > 0L && all(vapply(e, inherits, NA, "condition"))), NA))
    }, NA)
    expect_identical(names(wraps)[wraps], character(), info = name)
  }

  # Under options(warn = 2), the first warning is raised as an error once
  # the checks pass.
  withr::with_options(list(warn = 2), {
    expect_error(separated_fit("four"), "converted from warning")
  })

  # Since issue #143 a fit with a pretest also fits the model without it;
  # that comparator's warnings are held with the model fit's, and one with
  # the class and message of a warning already held is not given again.
  # Without holding them back, the comparator is left out, so that the
  # warnings are those of the model fit as master signalled them.
  local_mocked_bindings(.record_warnings = function(expr) list(value = expr, warnings = list()),
                        .sensitization_comparator = function(...) list(error = "left out"))
  for (name in names(fits)) {
    direct <- signalled(fits[[name]]())
    expect_identical(held[[name]]$warnings, direct$warnings, info = name)
  }
})

test_that("a model fit that itself stops gives its warnings before the error (#154)", {
  # The checks hold back the model fit's warnings, but an error inside
  # glm() or glm.nb(), such as glm.fit()'s "no valid set of coefficients
  # has been found", still comes after the warnings the fit gave before it,
  # as glm() signals them.
  held <- .record_warnings({
    warning("first")
    warning("second")
    1
  })
  expect_identical(held$value, 1)
  expect_identical(vapply(held$warnings, conditionMessage, ""), c("first", "second"))

  # The warnings come before an error, which is not caught on the way: the
  # frame that failed is still on the stack when the error is handled, as
  # traceback() and recover() need. Under options(warn = 2), the first
  # warning is raised as an error, as master raised it.
  failing_step <- function() stop("inner failure")
  seen <- character()
  frames <- character()
  expect_error(withCallingHandlers(
    .record_warnings({
      warning("first")
      failing_step()
    }),
    warning = function(w) {
      seen <<- c(seen, conditionMessage(w))
      invokeRestart("muffleWarning")
    },
    error = function(e) {
      frames <<- vapply(sys.calls(), function(call) deparse(call[[1]])[1], "")
    }
  ), "inner failure")
  expect_identical(seen, "first")
  expect_true("failing_step" %in% frames)
  withr::with_options(list(warn = 2), {
    expect_error(.record_warnings({
      warning("first")
      stop("inner failure")
    }), "converted from warning")
  })

  # A warning without a muffleWarning restart, raised with signalCondition(),
  # passes on and is not held. Warnings held before an interrupt, or before
  # a caller's exiting handler for a message, are signalled before it, as
  # master signalled them.
  # (options(warn = -1) keeps testthat from reporting the warning that
  # passes; the calling handler below still sees it.)
  seen <- character()
  passed <- withr::with_options(list(warn = -1), tryCatch(
    withCallingHandlers(
      .record_warnings({
        signalCondition(simpleWarning("signalled", call = NULL))
        1
      }),
      warning = function(w) seen <<- c(seen, conditionMessage(w))
    ),
    error = function(e) e
  ))
  expect_identical(passed, list(value = 1, warnings = list()))
  expect_identical(seen, "signalled")
  interrupt <- structure(class = c("interrupt", "condition"), list(message = "", call = NULL))
  held_then <- function(exit) {
    withCallingHandlers(
      .record_warnings({
        warning("first")
        exit()
        1
      }),
      warning = function(w) {
        seen <<- c(seen, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
  }
  seen <- character()
  tryCatch(held_then(function() signalCondition(interrupt)),
           interrupt = function(i) seen <<- c(seen, "INTERRUPT"))
  expect_identical(seen, c("first", "INTERRUPT"))
  seen <- character()
  tryCatch(held_then(function() message("note")),
           message = function(m) seen <<- c(seen, "MESSAGE"))
  expect_identical(seen, c("first", "MESSAGE"))

  # Through fit_solomon_glm(), with one treatment and with several. The fit
  # that gives the warnings is the fit as given, the first, when nothing is
  # standardized, and the standardized fit, the second, with a pretest.
  d <- collinear_set()
  fit_model <- .fit_model
  calls <- 0L
  fails_at <- 1L
  local_mocked_bindings(.fit_model = function(...) {
    calls <<- calls + 1L
    if (calls < fails_at) return(fit_model(...))
    warning("NaNs produced", call. = FALSE)
    stop("no valid set of coefficients has been found", call. = FALSE)
  })
  for (design in c("four", "six")) {
    for (pretest in c(FALSE, TRUE)) {
      info <- paste(design, pretest)
      four <- design == "four"
      calls <- 0L
      fails_at <- if (pretest) 2L else 1L
      warned <- character()
      expect_error(withCallingHandlers(
        fit_solomon_glm(if (four) d$y4 else d$y6, if (four) d$treat else d$cond, d$pretested,
                        if (pretest) d$pre, control = if (!four) "Ctl"),
        warning = function(w) {
          warned <<- c(warned, conditionMessage(w))
          invokeRestart("muffleWarning")
        }
      ), "no valid set of coefficients", info = info)
      expect_identical(warned, "NaNs produced", info = info)
      expect_identical(calls, fails_at, info = info)
    }
  }
})

test_that("near zero, nearly collinear covariates are fitted as glm() fits them", {
  # Near zero the rounding error of the values given is of the order of
  # .Machine$double.eps, far below the tolerance of glm(), 1e-11, which
  # therefore decides, so that covariates that differ by 10^-8 of their
  # standard deviation, or a covariate and its copy in single precision, are
  # fitted as master fitted them; a fixed tolerance of 1e-7 stopped them.
  # Those that differ by 10^-13 stop, at the check of glm() itself.
  d <- collinear_set()
  e <- withr::with_seed(1, stats::rnorm(nrow(d)))
  single <- function(x) readBin(writeBin(x, raw(), size = 4), "double", n = length(x), size = 4)
  pair <- function(size) data.frame(z = d$z, z2 = d$z + size * e)
  collinear <- "collinear with other terms of the model: z2[.]"
  expect_no_error(collinear_pair_fit(d, "four", pair(1e-8)))
  expect_no_error(collinear_pair_fit(d, "six", pair(1e-8), "none"))
  # Under CR2 no fit may warn that NaNs were produced: clubSandwich's own
  # standard errors of the standardized coefficients, whose rounding error
  # made them NaN here, are not used.
  for (design in c("four", "six")) {
    warnings <- character()
    expect_no_error(withCallingHandlers(
      collinear_pair_fit(d, design, data.frame(z = d$z, z2 = single(d$z)), "CR2"),
      warning = function(w) {
        warnings <<- c(warnings, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    ))
    expect_false(any(grepl("NaN", warnings)), info = design)
  }
  expect_error(collinear_pair_fit(d, "four", pair(1e-13)), collinear)
  expect_error(collinear_pair_fit(d, "six", pair(1e-13), "none"), collinear)
  model <- stats::glm(y4 ~ treat * pretested + z + z2, data = cbind(d, pair(1e-8)[2]),
                      na.action = stats::na.exclude)
  expect_false(anyNA(stats::coef(model)))
  noise <- .representation_error(model, model, list(means = numeric(), scales = numeric()))
  expect_lt(max(noise), 1e-14)
  expect_identical(.collinear_terms(model, noise), character())
  expect_identical(.collinear_terms(model, noise + 1e-8), "z2")
})

test_that("each term is checked against the rounding error its regression carries into it", {
  # .representation_error() takes the error of each entry of the model
  # matrix to be eps (|x| / s + |z|), with x the value as given, s the
  # number it was divided by, and z the value standardized; the pretest's x
  # is the pretest as given, before it was centered, and factors and
  # indicators are 0 or 1.
  d <- collinear_set()
  rows <- !is.na(d$y4)
  df <- data.frame(y = d$y4, treat = d$treat, pretested = d$pretested,
                   pre_obs = ifelse(d$pretested == 1, d$pre - 3, 0),
                   z = d$z + 1e8 * stats::sd(d$z), site = factor(d$site))
  fml <- y ~ treat * pretested + pre_obs + z + site
  given <- stats::glm(fml, data = df, na.action = stats::na.exclude)
  scaling <- .covariate_scaling(df, c("z", "site"), rows)
  fit <- stats::glm(fml, data = scaling$data, na.action = stats::na.exclude)
  noise <- .representation_error(fit, given, scaling, center = 3)
  eps <- .Machine$double.eps
  X <- stats::model.matrix(given)
  Z <- stats::model.matrix(fit)
  expect_identical(dim(noise), dim(Z))
  expect_equal(noise[, "z"], eps * (abs(X[, "z"]) / scaling$scales[["z"]] + abs(Z[, "z"])))
  expect_equal(noise[, "pre_obs"], eps * (abs(X[, "pre_obs"] + 3 * X[, "pretested"]) /
                                            scaling$scales[["pre_obs"]] + abs(Z[, "pre_obs"])))
  expect_equal(noise[, "site2"], 2 * eps * X[, "site2"])

  # 10^8 standard deviations from zero, where z is stored to about 1e-8 of
  # its standard deviation: a second covariate near zero that differs from
  # a combination of z and the constant by less than that stops, and one
  # that differs by more is fitted.
  e <- withr::with_seed(3, stats::rnorm(nrow(d)))
  near <- function(size) data.frame(z = df$z, z2 = 2 * d$z + 3 + size * e)
  expect_error(collinear_pair_fit(d, "four", near(2e-9)),
               "collinear with other terms of the model: z2[.]")
  expect_no_error(collinear_pair_fit(d, "four", near(1e-5)))

  # The columns are weighed by the working weights, as glm() weighs them: in
  # a Poisson model whose few rows of large mean carry the difference of
  # two covariates, it is larger relative to the weighted spread than to
  # the unweighted one, and so above the bound that an error of 1e-8 in
  # every entry gives it in the one metric and below it in the other.
  x <- withr::with_seed(9, {
    n <- 400
    heavy <- as.numeric(seq_len(n) %in% seq(1, n, by = 25))
    z <- stats::rnorm(n)
    data.frame(y = stats::rpois(n, exp(0.3 * z + 7 * heavy)), heavy, z,
               z2 = z + 3e-7 * heavy * stats::rnorm(n))
  })
  model <- stats::glm(y ~ heavy + z + z2, family = stats::poisson(), data = x)
  unweighted <- stats::lm(y ~ heavy + z + z2, data = x)
  noise <- matrix(1e-8, nrow(x), 4L)
  expect_identical(.collinear_terms(model, noise), character())
  expect_identical(.collinear_terms(unweighted, noise), "z2")
})

test_that("an exact relation stops however its terms' spreads differ, in every order", {
  skip_on_cran()
  # A time of testing that is the time of enrollment plus a delay, with the
  # times as dates in seconds, about 1.8e9 from zero: the error of the
  # stored times, about 2e-7 seconds, reaches the delay, whose spread is
  # 1,200 times smaller than theirs, amplified by that ratio. A tolerance
  # relative to each term's own spread missed it: under HC3 the fit went on
  # to a standard error of 1351 for the average treatment effect and NaN
  # for the others. So did covariates z + k, v = z + 0.01 w + 3, and w,
  # whose relation carries the error of z to w multiplied by 100, at 10^4
  # and 10^6 standard deviations from zero: every standard error was NaN,
  # or the average treatment effect was 0.306 for 0.390. Each is now caught
  # at its last term in the order given, under every covariance. The
  # standardized fit of z, v, and w can warn that glm() did not converge
  # before the check stops it, as it warned before.
  d <- collinear_set()
  set.seed(8)
  start <- as.POSIXct("2026-03-02 09:00:00", tz = "UTC")
  offset <- 30 * 86400 * stats::runif(nrow(d)) + stats::runif(nrow(d))
  delay <- 3600 + 600 * stats::rnorm(nrow(d))
  times <- data.frame(enrol = start + offset, test = start + offset + delay, delay = delay)
  w <- withr::with_seed(5, stats::rnorm(nrow(d)))
  orders <- list(1:3, c(1, 3, 2), c(2, 1, 3), c(2, 3, 1), c(3, 1, 2), c(3, 2, 1))
  stops_at <- function(name) paste0("collinear with other terms of the model: ", name, "[.]")
  for (robust in c("none", "HC3", "CR2")) {
    for (o in orders) {
      expect_error(suppressWarnings(collinear_pair_fit(d, "four", times[o], robust)),
                   stops_at(names(times)[o[3]]),
                   info = paste(robust, paste(names(times)[o], collapse = ",")))
    }
    for (k in c(1e4, 1e6)) {
      z <- d$z + k * stats::sd(d$z)
      relations <- list(v = d$z + 0.01 * w + 3, treat = d$z + 0.01 * w + d$treat + 3,
                        "2z + treat" = 2 * d$z + d$treat + 0.01 * w + 3)
      for (name in names(relations)) {
        covariates <- data.frame(z = z, v = relations[[name]], w = w)
        expect_error(suppressWarnings(collinear_pair_fit(d, "four", covariates, robust)),
                     stops_at("w"), info = paste(robust, k, name))
        if (k == 1e6 && name == "v") {
          for (o in orders[-1]) {
            expect_error(suppressWarnings(collinear_pair_fit(d, "six", covariates[o], robust)),
                         stops_at(names(covariates)[o[3]]),
                         info = paste(robust, paste(names(covariates)[o], collapse = ",")))
          }
        }
      }
    }
  }
})

test_that("an exact relation with the pretest, an indicator, or a factor stops at any location", {
  # Relations that hold the treatment or pretest indicators, their
  # interaction, the indicators of a factor, or the pretest itself, with a
  # term whose spread is a thousandth of that of the term far from zero,
  # 10^4 to 10^8 of its standard deviations: the term with the small spread
  # receives the far term's rounding error multiplied by 1,000. Where the
  # far term's spread falls to about 1e-11 of its distance from zero,
  # glm() takes a term of the relation to be collinear in the model as
  # given, and the message names that term.
  d <- collinear_set()
  w <- withr::with_seed(5, stats::rnorm(nrow(d)))
  code <- as.integer(factor(d$site)) %% 3
  site <- factor(code)
  for (k in c(1e4, 1e6, 1e8)) {
    cases <- list(
      treatment = data.frame(cg = k + 2 * d$treat + 1e-3 * w, w = w),
      interaction = data.frame(cg = k + 3 * d$treat * d$pretested + 1e-3 * w, w = w),
      factor = data.frame(x = k + 1.5 * code + 1e-3 * w, site = site, w = w),
      "factor last" = data.frame(x = k + 1.5 * code + 1e-3 * w, w = w, site = site)
    )
    for (robust in c("none", "HC3", "CR2")) {
      for (name in names(cases)) {
        expect_error(quiet_irls(collinear_pair_fit(d, "four", cases[[name]], robust)),
                     "collinear with other terms of the model: (cg|x|w|site[12]|treat:pretested)[.]",
                     info = paste(k, robust, name))
      }
      pre <- k + d$pre
      covariates <- data.frame(cp = ifelse(d$pretested == 1, pre, 0) + 1e-3 * w, w = w)
      expect_error(suppressWarnings(fit_solomon_glm(
        d$y4, d$treat, d$pretested, pre, covariates = covariates, robust = robust,
        cluster = if (robust == "CR2") d$site
      )), "collinear with other terms of the model: (cp|w)[.]", info = paste(k, robust, "pretest"))
    }
  }
})

test_that("the message names the column glm() takes to be collinear, or the check's last term", {
  # glm() fits the model as given first, and takes a column to be
  # collinear with the columns before it, in the order of the model matrix,
  # when its residual falls below 1e-11 of its norm: the last column of an
  # exact relation near zero, where the interaction treat:pretested comes
  # after the covariates, or a covariate whose spread falls below about
  # 1e-11 of its distance from zero. The message names that column. When
  # glm() takes the terms for distinct ones, the check names the relation's
  # last term in its own order, the covariates last, in their order.
  d <- collinear_set()
  w <- withr::with_seed(5, stats::rnorm(nrow(d)))
  names_term <- function(covariates, term) {
    expect_error(quiet_irls(collinear_pair_fit(d, "four", covariates, "none")),
                 paste0("collinear with other terms of the model: ", term, "[.]"),
                 info = paste(names(covariates), collapse = ","))
  }
  interaction <- function(k) data.frame(cg = k + 3 * d$treat * d$pretested + 1e-3 * w, w = w)
  names_term(interaction(0), "treat:pretested")
  names_term(interaction(1e4), "treat:pretested")
  names_term(interaction(1e6), "w")
  names_term(data.frame(cg = 1e8 + 2 * d$treat + 1e-3 * w, w = w), "cg")
  far <- d$z + 1e6 * stats::sd(d$z)
  names_term(data.frame(z = far, z2 = 2 * d$z + 3), "z2")
  names_term(data.frame(z2 = 2 * d$z + 3, z = far), "z")
})

test_that("an exact relation whose terms nearly cancel stops, whatever the decomposition's rounding", {
  # A covariate that is twice the pretest indicator less 0.00111 times a
  # covariate with a spread of 0.0057, and 0.000174 times a treatment
  # indicator, given first. The second covariate is the difference of two
  # nearly equal terms over 0.00111, so its coefficients in the regression
  # on them are about 3e5, and the rounding of the QR decomposition,
  # multiplied by them, outweighs the rounding error of the values. Taking
  # the residual from the decomposition, with a bound on the values' error
  # alone, as 16f0d38 did, missed this relation in 126 of 300 data sets
  # like this one, and the fit stopped at the omnibus test with "system is
  # computationally singular", as on master. The residual is now computed
  # from the stored values (.collinear_positions()).
  withr::local_seed(53)
  n <- 306
  g <- rep(1:6, each = 51)
  cond <- c("A", "B", "Ctl", "A", "B", "Ctl")[g]
  pretested <- c(1, 1, 1, 0, 0, 0)[g]
  pre <- ifelse(pretested == 1, 264 + 0.03 * stats::rnorm(n), NA)
  z <- 0.0127 + 0.0057 * stats::rnorm(n)
  x <- 2 * pretested + (-0.00111 * z + 0.000174 * (cond == "B"))
  y <- 0.3 * (cond == "A") + stats::rnorm(n)
  site <- paste(g, rep(1:3, length.out = n))
  for (robust in c("none", "HC3", "CR2")) {
    expect_error(suppressWarnings(fit_solomon_glm(
      y, cond, pretested, pre, covariates = data.frame(x, z), robust = robust,
      cluster = if (robust == "CR2") site, control = "Ctl"
    )), "collinear with other terms of the model: z[.]", info = robust)
  }
})

test_that("a nearly collinear pair near zero fits beside a covariate far from zero", {
  # Covariates 10^-9 standard deviations apart near zero, which glm() and
  # master fit, with a third, unrelated covariate 10^6 or 10^9 standard
  # deviations from zero. The third's rounding error is its own and cannot
  # make the pair collinear; one tolerance for every term, set by the
  # covariate farthest from zero, stopped the pair. The fit has all eight
  # coefficients, those of glm() for the model as given, and the contrasts
  # of the model with the second covariate replaced by the pair's
  # difference, an exact reparameterization.
  withr::local_seed(3)
  n <- 160
  d <- data.frame(treat = rep(0:1, each = n / 2), pretested = rep(rep(0:1, each = n / 4), 2))
  d$pre <- ifelse(d$pretested == 1, stats::rnorm(n, 50, 10), NA)
  d$y <- 10 + 2 * d$treat + 0.5 * ifelse(is.na(d$pre), 50, d$pre) + stats::rnorm(n, 0, 5)
  z <- stats::rnorm(n)
  z2 <- z + stats::rnorm(n, 0, 1e-9)
  noise <- stats::rnorm(n)
  for (k in c(1e6, 1e9)) {
    covariates <- data.frame(z = z, z2 = z2, t = noise + k)
    fit <- fit_solomon_glm(d$y, d$treat, d$pretested, d$pre, covariates = covariates,
                           robust = "none")
    expect_identical(nrow(fit$coefficients), 8L)
    pre_obs <- ifelse(d$pretested == 1, d$pre - fit$pretest_mean, 0)
    model <- stats::glm(d$y ~ d$treat * d$pretested + pre_obs + z + z2 + covariates$t)
    expect_identical(model$rank, 8L)
    expect_equal(fit$coefficients$estimate, unname(stats::coef(model)), tolerance = 1e-6,
                 info = paste(k))
    reparameterized <- covariates
    reparameterized$z2 <- z2 - z
    ref <- fit_solomon_glm(d$y, d$treat, d$pretested, d$pre, covariates = reparameterized,
                           robust = "none")
    expect_equal(fit$effects, ref$effects, tolerance = 1e-6, info = paste(k))
  }
})

test_that("nested near-collinearity near zero is fitted as glm() and master fit it", {
  # z2 = z1 + g e1 and z3 = e1 + delta e2, all near zero, which glm() fits
  # at full rank as given, and master fitted, with the contrasts of the
  # exact reparameterization z1, r1 = (z2 - z1) / g, (z3 - r1) / delta,
  # which is well conditioned. The coefficients of z3 on the other terms
  # sum to about 2 / g. A bound on the rounding of the QR decomposition,
  # which that sum multiplies, stopped these fits with "collinear ... z3"
  # (ab2ddc1); the residual is now computed from the stored values, and its
  # bound is that of their rounding, about 5e-9 of the norm of z3 for
  # g = 1e-6. Within it, the residual cannot be told from that of an exact
  # relation between rounded values, and the fit stops, though glm() fits
  # the model. The design's condition number, about 10^14, leaves the
  # contrasts about 1e-2 of accuracy, as on master; they agree to about 2e-3.
  withr::local_seed(11)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  z1 <- stats::rnorm(n)
  e1 <- stats::rnorm(n)
  e2 <- stats::rnorm(n)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- 0.3 * treat + 0.2 * pretested + ifelse(is.na(pre), 0, 0.4 * pre) + 0.3 * z1 +
    stats::rnorm(n)
  nested <- function(g, delta) data.frame(z1 = z1, z2 = z1 + g * e1, z3 = e1 + delta * e2)
  for (case in list(c(1e-6, 1e-8), c(1e-5, 1e-9), c(1e-4, 3e-10))) {
    covariates <- nested(case[1], case[2])
    info <- paste(case, collapse = " ")
    model <- quiet_irls(stats::glm(y ~ treat * pretested + z1 + z2 + z3,
                                   data = data.frame(y, treat, pretested, covariates)))
    expect_identical(model$rank, 7L, info = info)
    fit <- quiet_irls(fit_solomon_glm(y, treat, pretested, pre, covariates = covariates,
                                      robust = "none"))
    expect_identical(nrow(fit$coefficients), 8L, info = info)
    r1 <- (covariates$z2 - covariates$z1) / case[1]
    reference <- data.frame(z1 = z1, r1 = r1, r2 = (covariates$z3 - r1) / case[2])
    ref <- fit_solomon_glm(y, treat, pretested, pre, covariates = reference, robust = "none")
    expect_equal(fit$effects, ref$effects, tolerance = 1e-2, info = info)
  }
  expect_error(fit_solomon_glm(y, treat, pretested, pre, covariates = nested(1e-6, 1e-9),
                               robust = "none"),
               "collinear with other terms of the model: z3[.]")
})

test_that("the bootstrap converges with nested near-collinearity, and names why refits fail (#154)", {
  skip_on_cran()
  # The nested covariates of the test above, with a binary outcome. The
  # standardized design has a condition number near 1e14: the rounding
  # error of each step moved the deviance by 4e-7 to 7e-4 of itself between
  # iterations 5 and 25, far more than glm.fit()'s 1e-8 rule allows, and
  # 199, 197, and 195 of 199 resamples failed to converge; the warning
  # blamed sparse cells. A refit
  # that does not converge is now fitted again in an orthonormal basis of
  # the same columns (.bootstrap_basis()), with a condition number of about
  # 17, and the bootstrap agrees with that of the exact reparameterization
  # on the same resamples: standard errors within 0.08% and interval limits
  # within 0.05 standard errors on Windows. The tolerances allow for the
  # rounding of other platforms, which the condition number amplifies.
  withr::local_seed(11)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  z1 <- stats::rnorm(n)
  e1 <- stats::rnorm(n)
  e2 <- stats::rnorm(n)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- 0.3 * treat + 0.2 * pretested + ifelse(is.na(pre), 0, 0.4 * pre) + 0.3 * z1 +
    stats::rnorm(n)
  passed <- as.integer(y > 0)
  fit_with <- function(covariates) {
    quiet_irls(suppressWarnings(
      fit_solomon_glm(passed, treat, pretested, pre, covariates = covariates,
                      family = stats::binomial()),
      classes = "solomonR_noncollapsible_warning"
    ))
  }
  for (case in list(c(1e-6, 1e-8), c(1e-5, 1e-9), c(1e-4, 3e-10))) {
    info <- paste(case, collapse = " ")
    covariates <- data.frame(z1 = z1, z2 = z1 + case[1] * e1, z3 = e1 + case[2] * e2)
    r1 <- (covariates$z2 - covariates$z1) / case[1]
    reference <- data.frame(z1 = z1, r1 = r1, r2 = (covariates$z3 - r1) / case[2])
    fit <- fit_with(covariates)
    centers <- if (case[1] == 1e-6) c("analyzed", "observed") else "analyzed"
    for (center in centers) {
      expect_no_warning(boot <- marginal_solomon(fit, R = 199, seed = 1, pretest_center = center),
                        class = "solomonR_bootstrap_warning")
      ref <- marginal_solomon(fit_with(reference), R = 199, seed = 1, pretest_center = center)
      expect_identical(boot$failures, 0L, info = info)
      expect_identical(ref$failures, 0L, info = info)
      se <- ref$effects$std.error
      expect_equal(boot$effects$std.error, se, tolerance = 1e-2, info = info)
      expect_lt(max(abs(boot$effects$conf.low - ref$effects$conf.low) / se), 0.2)
      expect_lt(max(abs(boot$effects$conf.high - ref$effects$conf.high) / se), 0.2)
    }
  }

  # A covariate nearly collinear with the treatment indicator, nested in the
  # same way. The basis keeps the treatment terms, whose coefficients give
  # the contrasts, so the refits keep a condition number near 1e15 and do
  # not converge. The warning says so and gives it; it does not name sparse
  # cells.
  fit_t <- fit_with(data.frame(z1 = treat + 1e-6 * e1, z2 = e1 + 1e-8 * e2))
  w <- NULL
  m <- withCallingHandlers(marginal_solomon(fit_t, R = 199, seed = 1),
                           solomonR_bootstrap_warning = function(c) {
                             w <<- conditionMessage(c)
                             invokeRestart("muffleWarning")
                           })
  expect_match(w, "failed in [0-9]+ of 199 bootstrap resamples")
  expect_match(w, "[0-9]+ did not converge in 25 iterations[.]")
  expect_match(w, paste0("For the refits that did not converge, the largest condition number ",
                         "of the weighted design was [0-9.]+e[+]1[45][.] Rounding error in ",
                         "each step grows with it"))
  expect_no_match(w, "sparse", fixed = TRUE)
  expect_true(all(is.na(m$effects$conf.low)))
  expect_gt(m$failures, 19L)
})

# The refits of a bootstrap, traced through a mocked .logistic_irls(): for
# the first refit of each resample (on the model's design, from the
# model's coefficients `b`), how it ended (`first`), whether it was fitted
# again in the basis (`again`), how that ended (`then`), and its design
# (`X`); with the result `m` and the message `w` of the bootstrap warning
# ("" if none).
traced_bootstrap <- function(fit, b = fit$covariate_scaling$coefficients, seed = 2024) {
  irls <- .logistic_irls
  in_basis <- logical()
  reason <- character()
  designs <- list()
  w <- ""
  m <- with_mocked_bindings(
    withCallingHandlers(marginal_solomon(fit, R = 199, seed = seed),
                        solomonR_bootstrap_warning = function(c) {
                          w <<- conditionMessage(c)
                          invokeRestart("muffleWarning")
                        }),
    .logistic_irls = function(X, y, start, ...) {
      out <- irls(X, y, start, ...)
      in_basis <<- c(in_basis, !identical(start, b))
      reason <<- c(reason, if (isTRUE(out$converged)) "ok" else out$reason)
      designs[[length(designs) + 1L]] <<- X
      out
    }
  )
  first <- which(!in_basis)
  list(m = m, w = w, first = reason[first], again = c(in_basis[-1], FALSE)[first],
       then = c(reason[-1], NA)[first], X = designs[first])
}

rank_failure_text <- function(n) {
  paste0(" ", n, " had a design not of full rank, as when a resample lacks a level of a ",
         "factor or makes nearly collinear covariates collinear")
}

test_that("a refit that does not converge is fitted again in the basis, and one not of full rank is not (#154)", {
  skip_on_cran()
  # z2 = z1 + g e1, nearly collinear, with g just above where the fit stops
  # (1.09e-11 and below on Windows). The condition number of the design,
  # about 2e11, keeps some refits on the model's design from converging
  # ("maxit"), and makes the two columns collinear to within qr()'s
  # tolerance, 1e-11, on other resamples ("rank"). A refit that did not
  # converge is fitted again in the basis (.bootstrap_basis()) and
  # converges there, unless the collinearity check of fit_solomon_glm(),
  # in the model's working weights, finds a term collinear on the rows of
  # its resample (.resample_collinear()). A refit not of full rank is not
  # fitted again, because in the basis the direction that the resample
  # makes collinear would be carried only by rounding error. Its resample
  # counts as failed, and the warning counts it as a design not of full
  # rank. At g = 1.2e-11, with seed = 2024 on Windows, 63 refits did not
  # converge and 24 were not of full rank, of 199, and the check found no
  # term collinear on the resamples of the 63 (with other seeds it finds
  # one on a few, up to at least g = 1.4e-11); the exact
  # reparameterization (z1, (z2 - z1) / g) has no failures. The counts are
  # taken from the refits, not pinned, since they depend on rounding. The
  # data have no missing outcome, so the row names of a refit's design are
  # the rows of the model it holds.
  withr::local_seed(5151)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  z1 <- stats::rnorm(n)
  e1 <- stats::rnorm(n)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- 0.3 * treat + 0.2 * pretested + ifelse(is.na(pre), 0, 0.4 * pre) + 0.3 * z1 +
    stats::rnorm(n)
  passed <- as.integer(y > 0)
  fit_with <- function(g) {
    quiet_irls(suppressWarnings(
      fit_solomon_glm(passed, treat, pretested, pre,
                      covariates = data.frame(z1 = z1, z2 = z1 + g * e1),
                      family = stats::binomial()),
      classes = "solomonR_noncollapsible_warning"
    ))
  }
  check <- function(fit, info) {
    refits <- traced_bootstrap(fit)
    model <- .standardized_model(fit)
    X <- stats::model.matrix(model)
    rank_check <- .bootstrap_rank_check(fit, model, X, rep(TRUE, nrow(X)))
    maxit <- refits$first == "maxit"
    rank <- refits$first == "rank"
    collinear <- vapply(seq_along(maxit), function(i) {
      maxit[i] && .resample_collinear(rank_check, as.integer(rownames(refits$X[[i]])))
    }, TRUE)
    # No resample has a Solomon cell with only events or only non-events,
    # and no first refit has a fitted risk near 0 or 1.
    expect_length(refits$first, 199L)
    expect_true(all(refits$first %in% c("ok", "maxit", "rank")), info = info)
    expect_gt(sum(maxit), 0L)
    expect_gt(sum(rank), 0L)
    expect_identical(refits$again, maxit & !collinear, info = info)
    expect_true(all(refits$then[refits$again] == "ok"), info = info)
    expect_identical(refits$m$failures, sum(rank) + sum(collinear), info = info)
    if (refits$m$failures > 0.1 * 199) {
      expect_match(refits$w, paste0("Of these,", rank_failure_text(refits$m$failures), ". method"),
                   fixed = TRUE, info = info)
    } else {
      expect_identical(refits$w, "")
    }
  }
  check(fit_with(1.2e-11), "1.2e-11")

  # glm() decides rank in the weights of its fit, and the columns that the
  # basis replaces, X_N, can fall short of full rank at 1e-11 without them
  # though the model was fitted. At g = 1.1e-11, X_N has rank 4 of 5 at that
  # tolerance. A basis formed at it did not exist, so the 34 refits that did
  # not converge failed along with the 103 not of full rank, on Windows. It
  # is now formed from every column. Of the 34, the check finds a term
  # collinear on the resamples of 3, on Windows, which fail; the 31 others
  # converge in the basis.
  fit <- tryCatch(fit_with(1.1e-11), error = function(e) e)
  if (inherits(fit, "error")) {
    expect_match(conditionMessage(fit), "collinear with other terms of the model")
    skip("the fit stops at g = 1.1e-11 with the rounding of this platform")
  }
  X <- stats::model.matrix(.standardized_model(fit))
  others <- !colnames(X) %in% c("treat", "treat:pretested")
  expect_lt(qr(X[, others], tol = 1e-11)$rank, sum(others))
  expect_false(is.null(.bootstrap_basis(X, fit$covariate_scaling$coefficients)))
  check(fit, "1.1e-11")
})

test_that("a resample that makes two covariates collinear fails, and is not fitted again (#154)", {
  skip_on_cran()
  # z2 equals z1 except in two participants with an outcome, in the first
  # cell, and in one pretested participant without an outcome, by 1e-6 to
  # 2e-6. A resample without the first two has z2 == z1 on the rows it is
  # fitted to, so its design is not of full rank, and its refit fails as
  # "rank". Fitted again in the basis, where that direction is carried only
  # by rounding error, every such refit converged: risk differences were up
  # to 0.03 from those of the refit without z2, the same model on those
  # rows, and under pretest_center = "observed", where the participant
  # without an outcome is standardized over, the contrasts depended on the
  # coefficient of z2, which those rows do not identify. Such a resample
  # now fails, as in the exact reparameterization (z1, (z2 - z1) / 1e-6),
  # whose second column is 0 on those rows. The two bootstraps fail in the
  # same resamples and otherwise agree. Under "observed", 31 of 199 fail on
  # Windows, so intervals are not reported, as for the reparameterization.
  withr::local_seed(4344)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  z1 <- stats::rnorm(n)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.4 * treat + 0.2 * pretested +
                                           ifelse(is.na(pre), 0, 0.5 * pre) + 0.4 * z1))
  y[c(3:5, 53:55)] <- NA
  with_outcome <- which(!is.na(y[1:50]))
  differ <- c(with_outcome[y[with_outcome] == 1][1], with_outcome[y[with_outcome] == 0][1], 3L)
  z2 <- z1
  z2[differ] <- z2[differ] + 1e-6 * c(1, 1.5, 2)
  for (center in c("analyzed", "observed")) {
    fit_with <- function(covariates) {
      suppressWarnings(
        fit_solomon_glm(y, treat, pretested, pre, covariates = covariates,
                        family = stats::binomial(), pretest_center = center),
        classes = "solomonR_noncollapsible_warning"
      )
    }
    fit <- fit_with(data.frame(z1 = z1, z2 = z2))
    refits <- traced_bootstrap(fit)
    # The resamples whose rows have z2 == z1, on the scale of the data.
    s <- fit$covariate_scaling
    equal <- vapply(refits$X, function(X) {
      raw <- function(name) X[, name] * s$scales[[name]] + s$means[[name]]
      max(abs(raw("z2") - raw("z1"))) < 1e-7
    }, TRUE)
    expect_gt(sum(equal), 0L)
    expect_true(all(refits$first[equal] == "rank"), info = center)
    expect_false(any(refits$again[equal]), info = center)
    expect_true(all(refits$first[!equal] == "ok"), info = center)
    expect_identical(refits$m$failures, sum(equal), info = center)
    ref <- suppressWarnings(
      marginal_solomon(fit_with(data.frame(z1 = z1, r = (z2 - z1) / 1e-6)), R = 199, seed = 2024),
      classes = "solomonR_bootstrap_warning"
    )
    expect_identical(ref$failures, refits$m$failures, info = center)
    expect_equal(refits$m$effects$std.error, ref$effects$std.error, tolerance = 1e-6,
                 info = center)
    expect_equal(refits$m$effects$conf.low, ref$effects$conf.low, tolerance = 1e-6,
                 info = center)
    if (center == "observed") {
      expect_gt(refits$m$failures, 0.1 * 199)
      expect_true(all(is.na(refits$m$effects$conf.low)))
      expect_match(refits$w, paste0("Of these,", rank_failure_text(sum(equal)), ". method"),
                   fixed = TRUE)
    }
  }
})

# The traced bootstrap of a fit some of whose resamples, those whose
# fitted rows satisfy `holds`, have a design that is not of full rank in
# the data, though rounding error keeps it above qr()'s tolerance,
# against that of `reference`, an exact reparameterization of the
# covariates in which two columns are equal on those rows. Such a refit
# does not converge on the model's design ("maxit"; on Windows every one,
# though rounding could take one below the tolerance, as "rank", on
# another platform), is not fitted again in the basis, and fails as a
# design not of full rank; every other first refit converges; and the
# bootstrap fails in the same resamples as the reparameterization's,
# withholds the intervals as it does, and agrees with it.
expect_collinear_resamples_fail <- function(fit, reference, holds, seed, info) {
  refits <- traced_bootstrap(fit, seed = seed)
  lacking <- vapply(refits$X, holds, TRUE)
  expect_gt(sum(lacking), 0.1 * 199)
  expect_true(all(refits$first[lacking] %in% c("maxit", "rank")), info = info)
  expect_gt(sum(refits$first[lacking] == "maxit"), 0L)
  expect_false(any(refits$again[lacking]), info = info)
  expect_true(all(refits$first[!lacking] == "ok"), info = info)
  expect_identical(refits$m$failures, sum(lacking), info = info)
  expect_match(refits$w, paste0("Of these,", rank_failure_text(sum(lacking)), ". method"),
               fixed = TRUE, info = info)
  expect_true(all(is.na(refits$m$effects$conf.low)), info = info)
  ref <- suppressWarnings(marginal_solomon(reference, R = 199, seed = seed),
                          classes = "solomonR_bootstrap_warning")
  expect_identical(ref$failures, refits$m$failures, info = info)
  expect_true(all(is.na(ref$effects$conf.low)), info = info)
  expect_equal(refits$m$effects$std.error, ref$effects$std.error, tolerance = 1e-6, info = info)
}

test_that("a refit that does not converge on rows collinear by the fit's check is not fitted again (#154)", {
  skip_on_cran()
  # The example of .representation_error(): a time of testing that is the
  # time of enrollment plus a delay of 7 days, with the times in seconds
  # since 1970 over a year and the delay spread by 2 minutes. The testing
  # times of two participants with an outcome, in the first cell, were
  # corrected, and under "observed" that of a pretested participant
  # without one, so that the relation fails only for them. A resample
  # without the first two has tested - enrolled == delay on the rows it is
  # fitted to. Rounding error, which the large coefficients of the
  # relation multiply, keeps its design above qr()'s tolerance, so its
  # refit passes the rank check at every iteration, with condition numbers
  # of 1e15 to 1e16, and does not converge. Fitted again in the basis,
  # every such refit converged, with risk differences up to 0.088 (0.18
  # under "observed") from those of the refit without the delay, and the
  # intervals were reported where the exact reparameterization
  # (enrolled, tested - enrolled, delay) withholds them. The collinearity
  # check of fit_solomon_glm() finds the delay collinear on the rows of
  # such a resample (.resample_collinear()), so the resample now fails, as
  # for the reparameterization: on Windows, 43 of 199 under "analyzed" and
  # 33 under "observed". The check finds no term collinear on the model's
  # own rows.
  withr::local_seed(6101)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  enrolled <- round(1.7e9 + stats::runif(n, 0, 365 * 86400))
  delay <- round(7 * 86400 + stats::rnorm(n, 0, 120))
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.4 * treat + 0.2 * pretested +
                                           ifelse(is.na(pre), 0, 0.5 * pre) +
                                           0.5 * (enrolled - 1.7e9) / (365 * 86400) +
                                           0.3 * (delay - 7 * 86400) / 120))
  for (center in c("analyzed", "observed")) {
    y_center <- y
    if (center == "observed") y_center[c(3:5, 53:55)] <- NA
    with_outcome <- which(!is.na(y_center[1:50]))
    corrected <- c(with_outcome[y_center[with_outcome] == 1][1],
                   with_outcome[y_center[with_outcome] == 0][1])
    if (center == "observed") corrected <- c(corrected, 3L)
    tested <- enrolled + delay
    tested[corrected] <- tested[corrected] + c(60, 96, 120)[seq_along(corrected)]
    fit_with <- function(covariates) {
      suppressWarnings(
        fit_solomon_glm(y_center, treat, pretested, pre, covariates = covariates,
                        family = stats::binomial(), pretest_center = center),
        classes = "solomonR_noncollapsible_warning"
      )
    }
    fit <- fit_with(data.frame(enrolled = enrolled, tested = tested, delay = delay))
    s <- fit$covariate_scaling
    holds <- function(X) {
      seconds <- function(name) X[, name] * s$scales[[name]] + s$means[[name]]
      max(abs(seconds("tested") - seconds("enrolled") - seconds("delay"))) < 12
    }
    reference <- fit_with(data.frame(enrolled = enrolled, gap = tested - enrolled, delay = delay))
    expect_collinear_resamples_fail(fit, reference, holds, seed = 31, info = center)
    if (center == "analyzed") {
      model <- .standardized_model(fit)
      X <- stats::model.matrix(model)
      rank_check <- .bootstrap_rank_check(fit, model, X, rep(TRUE, nrow(X)))
      without <- unlist(lapply(split(seq_len(n), interaction(treat, pretested)), function(rows) {
        rows <- setdiff(rows, corrected)
        rows[sample.int(length(rows), length(rows) + 2L, replace = TRUE)]
      }), use.names = FALSE)
      expect_true(.resample_collinear(rank_check, without))
      expect_false(.resample_collinear(rank_check, seq_len(n)))
      expect_false(.resample_collinear(rank_check, c(seq_len(n), corrected)))
    }
  }
})

test_that("a refit that does not converge on rows where a difference score repeats its terms is not fitted again (#154)", {
  skip_on_cran()
  # Two covariates, z1 near 50 and z2 = z1 + 1e-4 e, nearly collinear, and
  # their difference, z3 = z2 - z1, a difference score, entered otherwise
  # in two participants with an outcome, in the first cell. A resample
  # without them has z3 == z2 - z1 exactly in the stored values on the rows
  # it is fitted to, and its refit does not converge. Fitted again in the
  # basis, every such refit converged, with risk differences up to 0.07
  # from those of the refit without z3. They now fail, as for the exact
  # reparameterization (z1, z2 - z1, z3): on Windows, 36 of 199.
  withr::local_seed(5001)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  z1 <- stats::rnorm(n, 50, 10)
  e <- stats::rnorm(n)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- stats::rbinom(n, 1, stats::plogis(-0.2 + 0.4 * treat + 0.2 * pretested +
                                           ifelse(is.na(pre), 0, 0.5 * pre) +
                                           0.04 * (z1 - 50) + 0.3 * e))
  with_outcome <- which(!is.na(y[1:50]))
  entered <- c(with_outcome[y[with_outcome] == 1][1], with_outcome[y[with_outcome] == 0][1])
  z2 <- z1 + 1e-4 * e
  z3 <- z2 - z1
  z3[entered] <- z3[entered] + 1e-4 * c(0.5, 0.75)
  fit_with <- function(covariates) {
    suppressWarnings(
      fit_solomon_glm(y, treat, pretested, pre, covariates = covariates,
                      family = stats::binomial()),
      classes = "solomonR_noncollapsible_warning"
    )
  }
  fit <- fit_with(data.frame(z1 = z1, z2 = z2, z3 = z3))
  s <- fit$covariate_scaling
  holds <- function(X) {
    value <- function(name) X[, name] * s$scales[[name]] + s$means[[name]]
    max(abs(value("z3") - (value("z2") - value("z1")))) < 1e-5
  }
  reference <- fit_with(data.frame(z1 = z1, difference = z2 - z1, z3 = z3))
  expect_collinear_resamples_fail(fit, reference, holds, seed = 31, info = "difference score")
})

test_that("the collinearity check of a resample is the fit's check, in the model's weights (#154)", {
  # .collinear_columns() is the check of .collinear_positions() on a design
  # matrix, the weights of its rows, the rounding error of its entries,
  # the covariates' columns, and the intercept's, so that marginal_solomon()
  # can apply it to the rows of a resample. .collinear_positions() now
  # calls .collinear_columns(), and .collinear_terms() names the columns it
  # finds, so comparing the two checks only what the wrappers pass: the
  # model matrix, the weights, the covariates' columns, and the
  # intercept's position. What would show a change in the check
  # itself are the pinned results, none, the pair's second column when the
  # rounding error allowed for is large, and the last term of an exact
  # relation, which are those of .collinear_terms() before the split
  # (4ab4761). That the split changed no result on the calls of the test
  # suite was checked outside these tests, against 4ab4761's function.
  d <- collinear_set()
  e <- withr::with_seed(1, stats::rnorm(nrow(d)))
  model <- stats::glm(y4 ~ treat * pretested + z + z2,
                      data = cbind(d, z2 = d$z + 1e-8 * e), na.action = stats::na.exclude)
  noise <- .representation_error(model, model, list(means = numeric(), scales = numeric()))
  X <- stats::model.matrix(model)
  intercept <- match(0L, attr(X, "assign"))
  last <- colnames(X) %in% c("z", "z2")
  columns <- function(noise, w = model$weights, rows = seq_len(nrow(X))) {
    colnames(X)[.collinear_columns(X[rows, ], w[rows], noise[rows, ], last, intercept)]
  }
  expect_identical(columns(noise), .collinear_terms(model, noise, c("z", "z2")))
  expect_identical(columns(noise), character())
  expect_identical(columns(noise + 1e-8), .collinear_terms(model, noise + 1e-8, c("z", "z2")))
  expect_identical(columns(noise + 1e-8), "z2")
  # Rows with a weight of zero are left out, and a row given twice enters
  # twice.
  w <- model$weights
  w[1:5] <- 0
  expect_identical(columns(noise + 1e-8, w), columns(noise + 1e-8, w, rows = -(1:5)))
  expect_identical(columns(noise, rows = rep(seq_len(nrow(X)), 2)), character())

  # An exact relation among times far from zero, with each value's rounding
  # error, in the standardized model of fit_solomon_glm(): through
  # .collinear_positions(), the fit stops at the delay, the relation's last
  # term; the check on the matrix finds the same column.
  withr::local_seed(8)
  start <- 1.77e9
  offset <- 30 * 86400 * stats::runif(nrow(d))
  delay <- 3600 + 600 * stats::rnorm(nrow(d))
  times <- data.frame(enrol = start + offset, test = start + offset + delay, delay = delay)
  expect_error(collinear_pair_fit(d, "four", times, "none"),
               "collinear with other terms of the model: delay[.]")
  df <- data.frame(y = d$y4, treat = d$treat, pretested = d$pretested, times)
  rows <- !is.na(df$y)
  scaling <- .covariate_scaling(df, names(times), rows)
  fml <- y ~ treat * pretested + enrol + test + delay
  given <- quiet_irls(stats::glm(fml, data = df, na.action = stats::na.exclude))
  fit <- quiet_irls(stats::glm(fml, data = scaling$data, na.action = stats::na.exclude))
  noise <- .representation_error(fit, given, scaling)
  X <- stats::model.matrix(fit)
  found <- .collinear_columns(X, fit$weights, noise, attr(X, "assign") %in% 3:5,
                              match(0L, attr(X, "assign")))
  expect_identical(colnames(X)[found], .collinear_terms(fit, noise, names(times)))
  expect_identical(colnames(X)[found], "delay")

  # .bootstrap_rank_check() carries the fit's own check to the rows of the
  # bootstrap's design: under pretest_center = "observed", the rows of the
  # model hold its working weights and the rounding error the fit computed
  # for them, and the rows outside the model a weight of zero.
  y <- d$y4
  y[which(d$pretested == 1)[1:4]] <- NA
  fit <- suppressWarnings(fit_solomon_glm(as.integer(y > stats::median(y, na.rm = TRUE)),
                                          d$treat, d$pretested, d$pre,
                                          covariates = data.frame(z = d$z), robust = "none",
                                          family = stats::binomial(),
                                          pretest_center = "observed"),
                          classes = "solomonR_noncollapsible_warning")
  model <- .standardized_model(fit)
  set <- .marginal_rows(fit)
  expect_true(any(!set$in_model))
  X <- .standardized_columns(set$X, fit$covariate_scaling, fit$model)
  rank_check <- .bootstrap_rank_check(fit, model, X, set$in_model)
  expect_identical(rank_check$w[set$in_model], unname(model$weights))
  expect_true(all(rank_check$w[!set$in_model] == 0))
  expect_identical(dim(rank_check$noise), dim(X))
  expect_identical(c(rank_check$noise[set$in_model, ]), c(
    .representation_error(model, fit$model, fit$covariate_scaling, fit$pretest_mean)
  ))
  expect_identical(colnames(X)[rank_check$last], "z")
  expect_identical(colnames(X)[rank_check$intercept], "(Intercept)")
  expect_false(.resample_collinear(rank_check, seq_len(nrow(X))))
  expect_identical(
    colnames(X)[.collinear_columns(X[set$in_model, ], model$weights,
                                   rank_check$noise[set$in_model, ], rank_check$last,
                                   rank_check$intercept)],
    .collinear_terms(model, rank_check$noise[set$in_model, ], "z")
  )
})

test_that("a resample that lacks a level of a factor fails, and is not fitted again (#154)", {
  # The seed 5151 data of the test before the last, with z1 alone, a
  # covariate near 1e9, and a factor whose level "c" has two participants,
  # one with the event and one without, in the first cell.
  withr::local_seed(5151)
  n <- 200
  g4 <- rep(1:4, each = 50)
  treat <- c(1, 0, 1, 0)[g4]
  pretested <- c(1, 1, 0, 0)[g4]
  z1 <- stats::rnorm(n)
  e1 <- stats::rnorm(n)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  y <- 0.3 * treat + 0.2 * pretested + ifelse(is.na(pre), 0, 0.4 * pre) + 0.3 * z1 +
    stats::rnorm(n)
  passed <- as.integer(y > 0)
  withr::local_seed(5152)
  big <- 1e9 + 1e3 * stats::rnorm(n)
  f <- factor(sample(c("a", "b"), n, replace = TRUE), levels = c("a", "b", "c"))
  rare <- c(which(passed[1:50] == 1)[1], which(passed[1:50] == 0)[1])
  f[rare] <- "c"
  covariates <- data.frame(z1 = z1, big = big, f = f)
  fit_with <- function(covariates) {
    quiet_irls(suppressWarnings(
      fit_solomon_glm(passed, treat, pretested, pre, covariates = covariates,
                      family = stats::binomial()),
      classes = "solomonR_noncollapsible_warning"
    ))
  }
  fit <- fit_with(covariates)

  # Through marginal_solomon(): each resample without level "c" (a column
  # of zeros) fails as "rank" on the model's design, is not fitted again,
  # and is counted so. The other resamples converge. On Windows, 27 of 199
  # lack the level, so intervals are not reported.
  refits <- traced_bootstrap(fit)
  lacking <- vapply(refits$X, function(X) all(X[, "fc"] == 0), TRUE)
  expect_gt(sum(lacking), 0L)
  expect_true(all(refits$first[lacking] == "rank"))
  expect_false(any(refits$again[lacking]))
  expect_true(all(refits$first[!lacking] == "ok"))
  expect_identical(refits$m$failures, sum(lacking))
  if (sum(lacking) > 0.1 * 199) {
    expect_match(refits$w, paste0("Of these,", rank_failure_text(sum(lacking)), ". method"),
                 fixed = TRUE)
  }

  # Directly, on a resample drawn within the cells from the participants
  # without level "c", and on resamples without a Solomon cell, which
  # marginal_solomon() counts as separated before any refit: the design is
  # not of full rank on the standardized design, on the design as given
  # (with the covariate near 1e9 unstandardized), and with sum-to-zero
  # contrasts, under which a missing level leaves no column of zeros.
  cells <- split(seq_len(n), interaction(treat, pretested))
  without_c <- unlist(lapply(cells, function(rows) {
    rows <- setdiff(rows, rare)
    rows[sample.int(length(rows), length(rows) + 2L, replace = TRUE)]
  }), use.names = FALSE)
  without_cell <- list(which(!(treat == 1 & pretested == 1)), which(!(treat == 0 & pretested == 0)))
  designs <- list(
    standardized = list(X = stats::model.matrix(.standardized_model(fit)),
                        b = fit$covariate_scaling$coefficients),
    given = list(X = stats::model.matrix(fit$model), b = stats::coef(fit$model))
  )
  designs$sum <- withr::with_options(list(contrasts = c("contr.sum", "contr.poly")), {
    fit_sum <- fit_with(covariates)
    list(X = stats::model.matrix(.standardized_model(fit_sum)),
         b = fit_sum$covariate_scaling$coefficients)
  })
  expect_identical(names(designs$sum$b), colnames(designs$sum$X))
  expect_false(any(colSums(designs$sum$X[without_c, ] != 0) == 0))
  for (name in names(designs)) {
    design <- designs[[name]]
    for (rows in c(list(without_c), without_cell)) {
      expect_identical(.logistic_irls(design$X[rows, ], passed[rows], start = design$b)$reason,
                       "rank", info = name)
    }
  }
})

test_that("nearly collinear covariates are fitted as master fitted them", {
  skip_on_cran()
  # fixtures/collinear-master.rds holds results computed on master d446577,
  # before the collinearity check; fixtures/collinear-master.R made it and
  # defines the calls. The second measure `z_grid` differs from `z` by
  # about 6e-5 of its standard deviation and `z_fine` by about 1e-6. The
  # design of the fine pair is so nearly singular that the contrasts of
  # master and of this version each differ from those of the exact
  # reparameterization, the fit to `z` and the difference of the two
  # measures, by up to about 2e-4 of their value, which sets its tolerance.
  # Of its coefficients only the intercept is compared, at 1e-4: the HC3
  # and CR2 standard errors of the two covariates are less accurate still,
  # in both versions, and the intercept's agree to about 1e-5. Mapped from
  # the standardized covariance as M V M', the intercept's were off by up to
  # a fifth of their value (.given_vcov()).
  source(test_path("fixtures", "collinear-master.R"), local = TRUE)
  stored <- readRDS(test_path("fixtures", "collinear-master.rds"))
  now <- suppressWarnings(collinear_results(stored$data))
  expect_setequal(names(now), names(stored$results))
  tolerance <- function(name) if (grepl("z_fine", name)) 1e-3 else 1e-6
  intercept <- function(coefficients) coefficients[coefficients$term == "(Intercept)", ]
  for (name in names(now)) {
    parts <- names(stored$results[[name]])
    if (grepl("z_fine", name)) {
      parts <- setdiff(parts, "coefficients")
      expect_equal(intercept(now[[name]]$coefficients),
                   intercept(stored$results[[name]]$coefficients), tolerance = 1e-4,
                   info = paste(name, "intercept"))
    }
    for (part in parts) {
      expect_equal(now[[name]][[part]], stored$results[[name]][[part]],
                   tolerance = tolerance(name), info = paste(name, part))
    }
  }
  # Far from zero, where master stopped under HC3 and CR2: the grid pair
  # 10^6 standard deviations from zero, and the fine pair 10^4, whose
  # difference keeps about six significant digits there.
  for (design in c("four", "six")) {
    for (robust in c("none", "HC3", "CR2")) {
      for (pair in c("z_grid", "z_fine")) {
        name <- paste(design, pair, robust)
        k <- if (pair == "z_grid") 1e6 else 1e4
        fit <- suppressWarnings(collinear_fit(stored$data, design, pair, robust, k = k))
        expect_equal(fit$effects, now[[name]]$effects, tolerance = tolerance(name),
                     info = paste(name, k))
      }
    }
  }
})


test_that("the intercept as given keeps its accuracy with nearly collinear covariates", {
  skip_on_cran()
  # A covariate 5 standard deviations from zero and its copy in single
  # precision, which differ by about 3e-7 of its standard deviation, and a
  # pair that differs by 1e-5 of it. Mapped from the standardized
  # covariance as M V M', the variance of the intercept as given cancelled:
  # its HC3 and CR2 standard errors came out NaN, with a warning, or off by
  # up to 1e-4 of their value. The reference replaces the second covariate
  # by its difference from the first, which spans the same columns without
  # the intercept and leaves the intercept unchanged. Under CR2 the copy in
  # single precision was as accurate as the contrasts, about 1e-3, which
  # clubSandwich's adjustments, computed from the inverse of X'WX, limited;
  # in the orthonormal basis of the standardized model (.cr2_basis()) both
  # agree to about 1e-8, and are compared at 1e-6. Six groups in 12
  # clusters warn of small degrees of freedom; no fit may warn that NaNs
  # were produced.
  d <- collinear_set()
  single <- function(x) readBin(writeBin(x, raw(), size = 4), "double", n = length(x), size = 4)
  e <- withr::with_seed(2, stats::rnorm(nrow(d)))
  pairs <- list(single = data.frame(x = 5 + d$z, x2 = single(5 + d$z)),
                pair = data.frame(x = d$z, x2 = d$z + 1e-5 * e))
  intercept <- function(fit) fit$coefficients[fit$coefficients$term == "(Intercept)", ]
  for (design in c("four", "six")) {
    for (robust in c("none", "HC3", "CR2")) {
      for (name in names(pairs)) {
        covariates <- pairs[[name]]
        reference <- covariates
        reference$x2 <- covariates$x2 - covariates$x
        info <- paste(design, robust, name)
        tolerance <- if (robust == "CR2") 1e-6 else 1e-8
        warnings <- character()
        fit <- withCallingHandlers(collinear_pair_fit(d, design, covariates, robust),
                                   warning = function(w) {
                                     warnings <<- c(warnings, conditionMessage(w))
                                     invokeRestart("muffleWarning")
                                   })
        expect_false(any(grepl("NaN", warnings)), info = info)
        ref <- suppressWarnings(collinear_pair_fit(d, design, reference, robust))
        expect_equal(intercept(fit), intercept(ref), tolerance = tolerance, info = info)
        expect_equal(fit$vcov["(Intercept)", "(Intercept)"], ref$vcov["(Intercept)", "(Intercept)"],
                     tolerance = tolerance, info = info)
      }
    }
  }
})

test_that("the covariances from the QR decomposition are sandwich's and clubSandwich's on a well-conditioned design", {
  # With a numeric covariate the HC3 covariance is the sum of the
  # participants' influences from the QR decomposition (.hc3_vcov()), and
  # the CR2 covariance, its degrees of freedom, and the HTZ test come from
  # clubSandwich on the model refitted in an orthonormal basis of the same
  # columns (.cr2_basis()). On a well-conditioned design they give what
  # sandwich and clubSandwich give on the model itself: for unit contrasts, a
  # map of the intercept by covariate means, and a random combination.
  d <- location_data()$four
  d <- d[!is.na(d$y_g), ]
  d$y_b <- as.integer(d$y_g > stats::median(d$y_g))
  for (family in c("gaussian", "binomial", "poisson")) {
    y <- c(gaussian = "y_g", binomial = "y_b", poisson = "y_p")[[family]]
    model <- stats::glm(stats::reformulate(c("treat * pretested", "age", "sex", "z"), y),
                        family = family, data = d)
    site <- d$site
    if (!is.null(model$na.action)) site <- site[-model$na.action]
    p <- length(stats::coef(model))
    contrasts <- rbind(diag(p)[1:3, ], c(1, 0, 0, -40, -0.5, 0.1, 0),
                       withr::with_seed(1, stats::rnorm(p)))
    hc3 <- sandwich::vcovHC(model, type = "HC3")
    expect_equal(.hc3_vcov(model), hc3, tolerance = 1e-10, info = family)
    expect_equal(.combination_variance(model, "HC3", contrasts),
                 diag(contrasts %*% hc3 %*% t(contrasts)), tolerance = 1e-10, info = family)
    expect_equal(.combination_variance(model, "none", contrasts),
                 diag(contrasts %*% stats::vcov(model) %*% t(contrasts)), tolerance = 1e-10,
                 info = family)
    V <- clubSandwich::vcovCR(model, cluster = site, type = "CR2")
    basis <- .cr2_basis(model, site)
    expect_false(is.null(basis), info = family)
    expect_equal(unname(.cr2_standardized_vcov(basis, names(stats::coef(model)))),
                 .plain_matrix(V), tolerance = 1e-10, info = family)
    expect_equal(.cr2_df(contrasts, model, V, basis), .cr2_df(contrasts, model, V),
                 tolerance = 1e-10, info = family)
    expect_equal(.cr2_df(contrasts, model, V), as.data.frame(clubSandwich::linear_contrast(
      model, vcov = V, contrasts = contrasts, test = "Satterthwaite"
    ))$df, info = family)
    columns <- c("Fstat", "df_denom", "p_val")
    expect_equal(as.data.frame(.cr2_wald(contrasts[2:3, ], model, V, basis))[columns],
                 as.data.frame(clubSandwich::Wald_test(model, constraints = contrasts[2:3, ],
                                                       vcov = V, test = "HTZ"))[columns],
                 tolerance = 1e-10, info = family)
  }
})

test_that("the CR2 intercept's degrees of freedom do not cancel with nearly collinear covariates", {
  # Two covariates 10^-8 standard deviations apart at a mean of 5 or 50,
  # under CR2. The intercept as given is the combination of the standardized
  # coefficients that its row of the map gives, whose terms are large and
  # cancel; clubSandwich forms that combination of the rows of the inverse
  # of X'WX, and the intercept's degrees of freedom came out 6.18 for 18.88
  # at a mean of 5, and 4.70 for 19.05 at 50, with p-values 9.9 and 6.5
  # times too large. The reference replaces the second covariate by the
  # difference of the two, an exact reparameterization that leaves the
  # intercept unchanged; CR2 adjustments and Satterthwaite degrees of
  # freedom depend only on the columns' span. With clubSandwich's
  # adjustment matrices, computed from the inverse of X'WX, they differed
  # by about 1e-4; computed in the orthonormal basis of the standardized
  # model (.cr2_basis()), they agree to about 1e-8.
  withr::local_seed(5)
  n <- 240
  treat <- rep(c(0, 1, 1), length.out = n)
  pretested <- rep(c(0, 1), each = n / 2)
  pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
  z <- stats::rnorm(n)
  site <- rep(1:24, length.out = n)
  y <- 0.3 * treat + ifelse(is.na(pre), 0, 0.5 * pre) + 0.3 * z + stats::rnorm(n) +
    stats::rnorm(24)[site]
  e <- stats::rnorm(n)
  intercept <- function(fit) fit$coefficients[fit$coefficients$term == "(Intercept)", ]
  for (mean in c(5, 50)) {
    covariates <- data.frame(x = mean + z, x2 = mean + z + 1e-8 * e)
    reference <- covariates
    reference$x2 <- covariates$x2 - covariates$x
    fit <- suppressWarnings(fit_solomon_glm(y, treat, pretested, pre, covariates = covariates,
                                            robust = "CR2", cluster = site))
    ref <- suppressWarnings(fit_solomon_glm(y, treat, pretested, pre, covariates = reference,
                                            robust = "CR2", cluster = site))
    expect_equal(intercept(fit)$df, intercept(ref)$df, tolerance = 1e-6, info = paste(mean))
    expect_equal(intercept(fit)$std.error, intercept(ref)$std.error, tolerance = 1e-6,
                 info = paste(mean))
    # The p-values are below the tolerance, where expect_equal() compares
    # absolute differences: it accepted c99f639's, 9.9 times too large at a
    # mean of 5. They are compared relative to the reference.
    expect_lt(abs(intercept(fit)$p.value / intercept(ref)$p.value - 1), 1e-6,
              label = paste("relative error of the p-value at a mean of", mean))
  }
})

test_that("robust standard errors keep their accuracy with nearly collinear covariates", {
  skip_on_cran()
  # Covariates 10^-7 to 10^-10 standard deviations apart near zero, which
  # the check fits as glm() does. The reference replaces the second by the
  # pair's difference, scaled, an exact reparameterization that is well
  # conditioned and leaves every contrast and the coefficients but the
  # first covariate's unchanged. sandwich and clubSandwich formed the HC3
  # and CR2 covariances from the inverse of X'WX, whose condition number is
  # the square of the design's. At 10^-8 the HC3 standard error of the
  # average treatment effect came out 0.117 for 0.151 (p = 0.027 for 0.087),
  # without a warning, and at 10^-10 the contrasts' were up to 54 times too
  # large, while the coefficient table, computed through R, gave treat's
  # right; the six-group omnibus tests and the cells of plot_sensitization()
  # were off likewise. Under CR2, clubSandwich's adjustments put the
  # coefficients' standard errors and degrees of freedom off by up to 2.4%
  # at 10^-7, and fits stopped inside it at 10^-8 ("the leading minor ...
  # is not positive"). The covariances now come from the QR decomposition
  # (.hc3_vcov(), .cr2_basis()), accurate to about eps times the design's
  # condition number: 1e-8 here at 10^-8, and 1e-6 at 10^-10.
  pair <- function(seed, gap, groups = 4) {
    withr::local_seed(seed)
    n <- 50 * groups
    g <- rep(seq_len(groups), each = 50)
    treat <- if (groups == 4) c(1, 0, 1, 0)[g] else c("A", "B", "Ctl", "A", "B", "Ctl")[g]
    pretested <- if (groups == 4) c(1, 1, 0, 0)[g] else c(1, 1, 1, 0, 0, 0)[g]
    z <- stats::rnorm(n)
    e <- stats::rnorm(n)
    x2 <- z + gap * e
    pre <- ifelse(pretested == 1, stats::rnorm(n), NA)
    y <- 0.3 * (treat %in% c(1, "A")) + ifelse(is.na(pre), 0, 0.4 * pre) + 0.3 * z +
      stats::rnorm(n)
    fit_to <- function(covariates, robust) {
      suppressWarnings(fit_solomon_glm(
        y, treat, pretested, pre, covariates = covariates, robust = robust,
        cluster = if (robust == "CR2") paste0(g, "-", rep(1:6, length.out = n)),
        control = if (groups == 6) "Ctl"
      ))
    }
    list(fit = function(robust) fit_to(data.frame(x = z, x2 = x2), robust),
         ref = function(robust) fit_to(data.frame(x = z, dx = (x2 - z) / stats::sd(x2 - z)),
                                       robust))
  }
  same <- function(fit, ref, tolerance, info) {
    expect_equal(fit$effects, ref$effects, tolerance = tolerance, info = info)
    rows <- !fit$coefficients$term %in% c("x", "x2")
    expect_equal(fit$coefficients[rows, -1], ref$coefficients[!ref$coefficients$term %in% c("x", "dx"), -1],
                 tolerance = tolerance, info = info, check.attributes = FALSE)
    expect_equal(fit$omnibus, ref$omnibus, tolerance = tolerance, info = info)
    cells <- function(x) plot_sensitization(x)$data[c("estimate", "std.error", "df", "conf.low", "conf.high")]
    if (is.null(fit$omnibus)) expect_equal(cells(fit), cells(ref), tolerance = tolerance, info = info)
  }
  d <- pair(1004, 1e-8)
  for (robust in c("HC3", "CR2")) {
    fit <- d$fit(robust)
    ref <- d$ref(robust)
    same(fit, ref, 1e-6, info = paste(robust, "1e-8"))
    ate <- fit$effects$contrast == "ATE (avg over pretest)"
    expect_equal(fit$effects$p.value[ate], ref$effects$p.value[ate], tolerance = 1e-6, info = robust)
    # The contrast Treatment | unpretested is the coefficient of treat.
    expect_equal(fit$effects$std.error[fit$effects$contrast == "Treatment | unpretested"],
                 fit$coefficients$std.error[fit$coefficients$term == "treat"], tolerance = 1e-8,
                 info = robust)
  }
  d <- pair(1012, 1e-10)
  for (robust in c("HC3", "CR2")) same(d$fit(robust), d$ref(robust), 1e-5, info = paste(robust, "1e-10"))
  d <- pair(1004, 1e-8, groups = 6)
  for (robust in c("HC3", "CR2")) same(d$fit(robust), d$ref(robust), 1e-6, info = paste(robust, "six"))

  # The coefficients' CR2 standard errors and degrees of freedom, with
  # missing posttests and a pretest far from zero, at 10^-7.
  withr::local_seed(13)
  n <- 240
  treat <- rep(c(0, 1, 1), length.out = n)
  pretested <- rep(c(0, 1), each = n / 2)
  pre <- ifelse(pretested == 1, stats::rnorm(n, 20, 4), NA)
  z <- stats::rnorm(n)
  site <- rep(1:24, length.out = n)
  y <- 0.3 * treat + ifelse(is.na(pre), 0, 0.1 * (pre - 20)) + 0.3 * z + stats::rnorm(n) +
    stats::rnorm(24)[site]
  y[sample(n, 10)] <- NA
  e <- stats::rnorm(n)
  covariates <- data.frame(x = z, x2 = z + 1e-7 * e)
  reference <- covariates
  reference$x2 <- covariates$x2 - covariates$x
  fit <- suppressWarnings(fit_solomon_glm(y, treat, pretested, pre, covariates = covariates,
                                          robust = "CR2", cluster = site))
  ref <- suppressWarnings(fit_solomon_glm(y, treat, pretested, pre, covariates = reference,
                                          robust = "CR2", cluster = site))
  rows <- fit$coefficients$term != "x"
  expect_equal(fit$coefficients[rows, c("std.error", "df", "p.value")],
               ref$coefficients[rows, c("std.error", "df", "p.value")], tolerance = 1e-6)
  expect_equal(fit$effects, ref$effects, tolerance = 1e-6)
})

test_that("marginal_solomon() keeps its accuracy with nearly collinear covariates", {
  skip_on_cran()
  # The fixture's score z and its copy in single precision, about 2.5e-8 of
  # z's standard deviation apart, which the check fits. The reference
  # replaces the copy by its difference from z, an exact reparameterization
  # that leaves every marginal contrast unchanged. The standardized
  # coefficients of the pair are about 2e6, of opposite signs. The delta
  # method took numerical derivatives with steps of 1e-6 times each
  # coefficient, here about 2, and computed grad' V grad, which canceled
  # the large entries of the pair's covariance: with counts under HC3 the
  # standard errors of the rate differences were NaN and that of the
  # rate-ratio average treatment effect 9.36 for 0.119; with a binary
  # outcome under CR2 the average treatment effect's was 2.05 for 0.110;
  # under model-based covariance they were up to 34 times too large; and
  # every resample of the bootstrap failed, solving the normal equations.
  # The gradient is now exact, its variance is computed through the QR
  # decomposition or the orthonormal basis of the model, and the bootstrap
  # refits by QR.
  d <- location_data()$four
  single <- function(x) readBin(writeBin(x, raw(), size = 4), "double", n = length(x), size = 4)
  given <- data.frame(x = d$z, x2 = single(d$z))
  reference <- data.frame(x = d$z, x2 = single(d$z) - d$z)
  fit_with <- function(covariates, outcome, robust) {
    suppressWarnings(fit_solomon_glm(
      if (outcome == "count") d$y_p else d$y_b, d$treat, d$pretested, d$pre,
      covariates = covariates, robust = robust, cluster = if (robust == "CR2") d$site,
      family = if (outcome == "count") stats::poisson() else stats::binomial()
    ))
  }
  marginal <- function(fit, ...) suppressWarnings(marginal_solomon(fit, ...))
  for (case in list(c("count", "HC3"), c("count", "none"), c("binary", "HC3"),
                    c("binary", "none"), c("binary", "CR2"))) {
    info <- paste(case, collapse = " ")
    fit <- marginal(fit_with(given, case[1], case[2]), method = "delta")
    ref <- marginal(fit_with(reference, case[1], case[2]), method = "delta")
    expect_equal(fit$effects, ref$effects, tolerance = 1e-6, info = info)
    expect_equal(fit$pretest_sensitivity$effects, ref$pretest_sensitivity$effects,
                 tolerance = 1e-6, info = info)
  }
  fit <- marginal(fit_with(given, "binary", "HC3"), R = 199, seed = 1)
  ref <- marginal(fit_with(reference, "binary", "HC3"), R = 199, seed = 1)
  expect_identical(fit$failures, ref$failures)
  expect_equal(fit$effects, ref$effects, tolerance = 1e-6)
})

test_that("the delta method's gradient is that of the marginal contrasts", {
  # .marginal_gradient() against central differences of .marginal_all()
  # with small steps, on a well-conditioned fit, for every scale.
  d <- location_data()$four
  for (outcome in c("binary", "count")) {
    fit <- suppressWarnings(fit_solomon_glm(
      if (outcome == "count") d$y_p else d$y_b, d$treat, d$pretested, d$pre,
      covariates = data.frame(age = d$age, z = d$z),
      family = if (outcome == "count") stats::poisson() else stats::binomial()
    ))
    b <- fit$covariate_scaling$coefficients
    X <- stats::model.matrix(.standardized_model(fit))
    pretested <- as.integer(X[, "pretested"])
    scales <- if (outcome == "count") c("difference", "ratio") else
      c("difference", "ratio", "odds_ratio")
    numerical <- vapply(seq_along(b), function(j) {
      h <- 1e-5
      up <- b
      up[j] <- up[j] + h
      down <- b
      down[j] <- down[j] - h
      (.marginal_all(up, X, pretested, scales, outcome == "count") -
         .marginal_all(down, X, pretested, scales, outcome == "count")) / (2 * h)
    }, numeric(7 * length(scales)))
    expect_equal(.marginal_gradient(b, X, pretested, scales, outcome == "count"), numerical,
                 tolerance = 1e-7, info = outcome)
  }
})

test_that("the covariance as given comes from a factor of the model's covariance", {
  # On a well-conditioned design .given_vcov() gives M V M' for the
  # covariance V it computes through R^{-T} M': vcov(), sandwich's HC3, and
  # clubSandwich's CR2, the last in the orthonormal basis of .cr2_basis().
  # The map moves the intercept by the coefficients of age and z, as the
  # means of covariates do; a diagonal map is applied as M V M' itself.
  d <- location_data()$four
  d <- d[!is.na(d$y_g), ]
  d$y_b <- as.integer(d$y_g > stats::median(d$y_g))
  for (family in c("gaussian", "binomial")) {
    model <- stats::glm(stats::reformulate(c("treat * pretested", "age", "sex", "z"),
                                           if (family == "gaussian") "y_g" else "y_b"),
                        family = family, data = d)
    M <- diag(length(stats::coef(model)))
    dimnames(M) <- list(names(stats::coef(model)), names(stats::coef(model)))
    M["(Intercept)", c("age", "z")] <- c(-4, 0.5)
    site <- d$site
    if (!is.null(model$na.action)) site <- site[-model$na.action]
    V <- list(none = stats::vcov(model), HC3 = sandwich::vcovHC(model, type = "HC3"),
              CR2 = clubSandwich::vcovCR(model, cluster = site, type = "CR2"))
    for (robust in names(V)) {
      basis <- if (robust == "CR2") .cr2_basis(model, site)
      expect_equal(.given_vcov(model, V[[robust]], M, robust, basis),
                   M %*% matrix(V[[robust]], nrow(M)) %*% t(M), tolerance = 1e-10,
                   info = paste(family, robust))
    }
  }
})


# ---- covariate names ----------------------------------------------------------------

test_that("a covariate is standardized as itself when another column shares its name", {
  skip_on_cran()
  # A numeric covariate named `wave2` beside a factor `wave`, whose second
  # level's indicator is also named `wave2`, or named `flagTRUE` beside a
  # logical `flag`, gives the model two columns of one name. Indexed by
  # name, the map of the standardized covariates rescaled the indicator
  # instead: the intercept and the covariates' estimates and standard errors
  # were wrong, without a warning, and so were the cells of
  # plot_sensitization() and the marginal contrasts at the observed center.
  # With CR2 the fit stopped with "duplicate 'row.names' are not allowed",
  # as on master, which also gave the second column the standard error of
  # the first and left it out of the cells. The reference renames the
  # covariate, which changes nothing else. A model column named `pre_obs`
  # in a fit without a pretest, which a covariate could have until #174 and
  # the indicator of a factor's level still can, was taken for the pretest
  # by plot_sensitization(), on master too; covariates whose names must be
  # quoted in a formula, such as `(Intercept)`, are found as well.
  d <- location_data()
  numbers <- function(x) unname(as.matrix(x[vapply(x, is.numeric, logical(1))]))
  same <- function(fit, ref, info) {
    expect_equal(numbers(fit$coefficients), numbers(ref$coefficients), tolerance = 1e-10,
                 info = info)
    expect_equal(unname(as.matrix(fit$vcov)), unname(as.matrix(ref$vcov)), tolerance = 1e-10,
                 info = info)
    expect_equal(fit$effects, ref$effects, tolerance = 1e-10, info = info)
    expect_equal(fit$pretest_sensitivity$effects, ref$pretest_sensitivity$effects,
                 tolerance = 1e-10, info = info)
    cells <- function(x) numbers(plot_sensitization(x)$data)
    expect_equal(cells(fit), cells(ref), tolerance = 1e-10, info = info)
  }
  fit_with <- function(d, design, covariates, robust, family = "gaussian", ...) {
    four <- design == "four"
    y <- if (family == "poisson") d$y_p else d$y_g
    suppressWarnings(fit_solomon_glm(
      y, if (four) d$treat else d$cond, d$pretested, d$pre, covariates = covariates,
      robust = robust, cluster = if (robust == "CR2") d$site,
      family = if (family == "poisson") stats::poisson() else stats::gaussian(),
      control = if (!four) "Ctl", ...
    ))
  }
  for (design in c("four", "six")) {
    x <- d[[design]]
    wave <- factor(1 + seq_len(nrow(x)) %% 2)
    flag <- x$z > 0
    collisions <- list(
      "factor first" = list(data.frame(wave, wave2 = x$age), data.frame(wave, w2 = x$age)),
      "numeric first" = list(data.frame(wave2 = x$age, wave), data.frame(w2 = x$age, wave)),
      "logical" = list(data.frame(flag, flagTRUE = x$age), data.frame(flag, f2 = x$age))
    )
    for (name in names(collisions)) {
      for (robust in c("none", "HC3", "CR2")) {
        for (center in if (name == "factor first") c("analyzed", "observed") else "analyzed") {
          info <- paste(design, name, robust, center)
          same(fit_with(x, design, collisions[[name]][[1]], robust, pretest_center = center),
               fit_with(x, design, collisions[[name]][[2]], robust, pretest_center = center),
               info)
        }
      }
    }
  }
  # The marginal contrasts of counts, whose observed center standardizes
  # over participants outside the model.
  x <- d$four
  wave <- factor(1 + seq_len(nrow(x)) %% 2)
  for (robust in c("none", "HC3")) {
    marginal <- function(covariates) {
      fit <- fit_with(x, "four", covariates, robust, family = "poisson")
      suppressWarnings(marginal_solomon(fit, pretest_center = "observed"))$effects
    }
    expect_equal(marginal(data.frame(wave, wave2 = x$age)), marginal(data.frame(wave, w2 = x$age)),
                 tolerance = 1e-10, info = robust)
  }
  # Without a pretest, a model column named pre_obs: no covariate can be
  # named so since #174, but the indicator of the level `_obs` of a factor
  # `pre` is.
  without_pretest <- function(covariates) {
    suppressWarnings(fit_solomon_glm(x$y_g, x$treat, x$pretested, covariates = covariates,
                                     robust = "HC3"))
  }
  high <- x$z > 0
  fit <- without_pretest(data.frame(age = x$age, wave,
                                    pre = factor(ifelse(high, "_obs", "a"), c("a", "_obs"))))
  expect_true("pre_obs" %in% colnames(stats::model.matrix(fit$model)))
  same(fit, without_pretest(data.frame(age = x$age, wave, p2 = factor(ifelse(high, "b", "a")))),
       "pre_obs")
  # Names that must be quoted.
  for (name in c("(Intercept)", "my cov")) {
    covariates <- stats::setNames(data.frame(x$age, wave), c(name, "wave"))
    fit <- suppressWarnings(fit_solomon_glm(x$y_g, x$treat, x$pretested, covariates = covariates,
                                            robust = "HC3"))
    ref <- suppressWarnings(fit_solomon_glm(x$y_g, x$treat, x$pretested,
                                            covariates = data.frame(age = x$age, wave),
                                            robust = "HC3"))
    same(fit, ref, name)
  }
})


# ---- results of master on covariates near zero --------------------------------------

test_that("with covariates near zero, results equal those of master (d446577)", {
  skip_on_cran()
  # fixtures/covariate-location-master.rds holds results computed on master
  # d446577, before the covariates were standardized for the inference;
  # fixtures/covariate-location-master.R made it and defines the calls.
  source(test_path("fixtures", "covariate-location-master.R"), local = TRUE)
  stored <- readRDS(test_path("fixtures", "covariate-location-master.rds"))
  now <- suppressWarnings(covariate_location_results(stored$data))
  expect_setequal(names(now), names(stored$results))
  # Issue #143 added to check_solomon_missing() items that master did not
  # print; the result is printed without them (as_master_check()), as
  # covariate_location_results() makes it.
  four <- stored$data$four
  now[["missing"]]$text <- utils::capture.output(print(as_master_check(
    check_solomon_missing(four$y_g, four$treat, four$pretested, four$pre,
                          covariates = four[c("age", "sex", "z")]))))

  # Linear algebra agrees to rounding on every platform, and fits by
  # iteration to their convergence tolerance. The delta method of
  # marginal_solomon() took numerical derivatives on master, with steps set
  # by the coefficients; its derivatives are exact now, so its standard
  # errors move by the error of master's, about 1e-8.
  tolerance <- function(name) {
    if (grepl("negbin", name)) 1e-5
    else if (grepl("logit|poisson|marginal", name)) 1e-6
    else 1e-8
  }
  for (name in names(now)) {
    for (part in names(stored$results[[name]])) {
      ref <- stored$results[[name]][[part]]
      got <- now[[name]][[part]]
      info <- paste(name, part)
      # perm_solomon() permutes the treatment labels among the participants
      # in the model since #134 (decision D2), here 113 of the 120: six
      # posttests and one age are missing. Master's code, given those 113
      # rows alone, gives p = .33 for the Pretest x Treatment contrast under
      # the same seed and draws, as perm_solomon() now does. The estimate, the
      # observed statistic, the number of permutations, and the ATE's p (.25)
      # are unchanged.
      if (name == "perm Pretest x Treatment") ref[["p_perm"]] <- 0.33
      # Since #45 (amendment 2), the omnibus tests of an HC3 fit of a
      # Gaussian outcome with the identity link are the small-sample (AHT)
      # tests of Pustejovsky and Tipton (2018) on HC2, here those of "six
      # gaussian HC3" alone. Their statistics, denominator degrees of
      # freedom, and p-values are no longer master's and are compared with
      # clubSandwich's (aht_reference(), in helper-ngroup-aht.R); the rest of
      # the table is master's, with the new `method` column. The print and
      # the report of that fit give the tests under a new heading, with a
      # new note, and in the first sentence of the results: those lines are
      # checked and master's are put in their place, so that every other
      # line is compared as before. The stored results are kept, because
      # they guard everything else.
      if (name == "six gaussian HC3" && part == "omnibus") {
        six <- stored$data$six
        reference <- aht_reference(six$y_g, six$cond, six$pretested, six$pre,
                                   covariates = six[c("age", "sex", "z")], control = "Ctl")
        expect_identical(got$test, reference$test, info = info)
        expect_equal(got[aht_columns], reference[aht_columns], tolerance = 1e-10, info = info)
        expect_identical(got$method, rep(aht_hc2_label, nrow(got)), info = info)
        same <- setdiff(names(ref), aht_columns)
        expect_equal(got[same], ref[same], tolerance = tolerance(name), info = info)
        next
      }
      if (name == "print six gaussian HC3") {
        om <- now[["six gaussian HC3"]]$omnibus
        if (part == "text") got <- aht_text_as_master(got, ref, om, info)
        if (part == "sentences") {
          expect_identical(got[1], aht_report_sentence(om), info = info)
          got[1] <- ref[1]
        }
        if (is.null(got)) next
      }
      # Issue #143 added the unadjusted Pretest x Treatment to printed
      # output and reports; it is dropped before comparing.
      if (part == "text") got <- drop_sensitization_lines(got)
      if (part == "sentences") got <- drop_sensitization_sentences(got)
      if (part == "table") got <- drop_sensitization_rows(got)
      if (part == "text" && grepl("^marginal", name)) {
        # Since #171 the print of marginal_solomon() also says that the
        # "observed" standardization leaves out the pretested participant
        # with a pretest who lacks an age and is outside the model, and
        # gives that set as 59 of the 60 pretested participants with a
        # pretest; master did not. Those lines are checked, and master's
        # lines are put in their place (none for the note).
        wrap <- function(text) strwrap(text, width = 80, indent = 2, exdent = 2)
        swap <- function(got, now_lines, master_lines) {
          at <- match(now_lines[1], got)
          expect_false(is.na(at), info = info)
          if (is.na(at)) return(NULL)
          lines <- at + seq_along(now_lines) - 1L
          expect_identical(got[lines], now_lines, info = info)
          append(got[-lines], master_lines, after = at - 1L)
        }
        swaps <- list(list(wrap(sprintf(paste(
          "The standardization over the pretested participants with a pretest leaves out 1 who",
          "is outside the model, because their %s cannot be predicted: they lack a covariate",
          "(age)."
        ), if (grepl("poisson|negbin", name)) "rates" else "risks")), character(0)))
        if (grepl("observed$", name)) {
          # The first swap assumes a binary ("Risks") result; a count one would need "Rates".
          swaps <- c(swaps, list(
            list(paste("Risks standardized over the pretest among 59 of the 60 pretested",
                       "participants with a pretest (pretest_center = \"observed\")."),
                 paste("Risks standardized over the pretest among every pretested participant",
                       "with a pretest (pretest_center = \"observed\").")),
            list(wrap(paste("Pretested cells standardized over 59 of the 60 pretested participants",
                            "with a pretest (5 without an outcome) (pretest_center =",
                            "\"observed\").")),
                 wrap(paste("Pretested cells standardized over every pretested participant with",
                            "a pretest (59, 5 without an outcome) (pretest_center =",
                            "\"observed\")."))
            )
          ))
        } else {
          swaps <- c(swaps, list(list(
            wrap(paste("Over 59 of the 60 pretested participants with a pretest (5 without an",
                       "outcome) instead, the contrasts below move.")),
            wrap(paste("Over every pretested participant with a pretest (59, 5 without an",
                       "outcome) instead, the contrasts below move."))
          )))
        }
        for (s in swaps) if (!is.null(got)) got <- swap(got, s[[1]], s[[2]])
        if (is.null(got)) next
      }
      if (part == "text") {
        # Since #193 the print of a fit names the participant whom the
        # missing age leaves out, which master did silently, in a block of
        # its own after an empty line. The block is checked and removed, so
        # that every other line is compared as before.
        at <- match("Participants left out for a missing covariate", got)
        if (!is.na(at)) {
          end <- at
          while (end < length(got) && grepl("^  ", got[end + 1L])) end <- end + 1L
          block <- paste(trimws(got[(at + 1L):end]), collapse = " ")
          expect_match(block, paste(
            "^1 participant who had a posttest and every other variable of the model was left",
            "out because a covariate was missing \\(age\\): 1 in the"
          ), info = info)
          expect_identical(got[at - 1L], "", info = info)
          got <- got[-((at - 1L):end)]
        }
      }
      if (part == "text") got <- corrected_text_as_master(got, ref)
      if (part %in% c("text", "sentences")) {
        # A difference between a contrast's estimates at the two pretest
        # centers that is zero but for rounding error, that of a rate ratio
        # here, is printed without a sign since #137; master gave it the
        # sign of its rounding error. Only such lines of a marginal print
        # may differ, at the end of the line, the column of the
        # differences; a real small negative difference keeps its sign.
        expect_identical(length(got), length(ref), info = info)
        if (length(got) != length(ref)) next
        changed <- which(got != ref)
        expect_identical(got[changed], sub("-(0[.]0+)$", " \\1", ref[changed]), info = info)
        expect_true(!length(changed) || grepl("^marginal", name), info = info)
        next
      }
      if (is.data.frame(ref)) {
        expect_true(all(names(ref) %in% names(got)), info = info)
        got <- got[names(ref)]
      }
      expect_equal(got, ref, tolerance = tolerance(name), info = info)
    }
  }
})
