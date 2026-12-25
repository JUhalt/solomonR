# Negative-binomial (NB2) fits (issue #62).

nb_data <- function(seed = 62, n = 400) {
  withr::with_seed(seed, {
    treat <- rep(c(1, 0, 1, 0), each = n / 4)
    pretested <- rep(c(1, 1, 0, 0), each = n / 4)
    x <- stats::rnorm(n)
    days <- stats::runif(n, 0.5, 1.5)
    mu <- days * exp(0.5 + 0.4 * treat + 0.3 * x)
    visits <- stats::rnbinom(n, size = 1, mu = mu)
    data.frame(visits, treat, pretested, days,
               y_pre = ifelse(pretested == 1, x, NA_real_))
  })
}

nb_fit <- function(d, ...) {
  with(d, fit_solomon_glm(visits, treat, pretested, y_pre,
                          family = "negative_binomial", exposure = days, ...))
}

# The pretest is centered at the pretested participants' mean (#104).
nb_reference <- function(d, center = TRUE) {
  m <- if (center) mean(d$y_pre[d$pretested == 1]) else 0
  d$pre_obs <- ifelse(d$pretested == 1, d$y_pre - m, 0)
  MASS::glm.nb(visits ~ treat * pretested + pre_obs + offset(log(days)), data = d)
}


test_that("the NB2 fit reproduces MASS::glm.nb()", {
  d <- nb_data()
  fit <- nb_fit(d)
  ref <- nb_reference(d)

  expect_equal(unname(stats::coef(fit$model)), unname(stats::coef(ref)), tolerance = 1e-8)
  expect_equal(fit$theta[["theta"]], ref$theta, tolerance = 1e-8)
  expect_equal(fit$theta[["std.error"]], ref$SE.theta, tolerance = 1e-8)
  expect_equal(fit$theta[["alpha"]], 1 / ref$theta, tolerance = 1e-8)
  expect_equal(as.numeric(stats::logLik(fit$model)), as.numeric(stats::logLik(ref)),
               tolerance = 1e-8)
  expect_true(startsWith(fit$family$family, "Negative Binomial"))
  # Uncentered, it is the same model: the same likelihood and the same
  # treatment coefficients.
  raw <- nb_reference(d, center = FALSE)
  expect_equal(as.numeric(stats::logLik(fit$model)), as.numeric(stats::logLik(raw)),
               tolerance = 1e-8)
  keep <- c("treat", "pre_obs", "treat:pretested")
  expect_equal(stats::coef(fit$model)[keep], stats::coef(raw)[keep], tolerance = 1e-6)
})


test_that("HC3 is the default covariance and model-based is available", {
  d <- nb_data()
  ref <- nb_reference(d)

  hc3 <- nb_fit(d)
  mb <- nb_fit(d, robust = "none")

  expect_equal(unname(hc3$vcov), unname(sandwich::vcovHC(ref, type = "HC3")), tolerance = 1e-8)
  expect_equal(unname(mb$vcov), unname(stats::vcov(ref)), tolerance = 1e-8)
  # Tests use the normal distribution, as summary() of a glm.nb() fit does.
  expect_true(all(is.infinite(hc3$effects$df)))
})


test_that("the Solomon contrasts are linear combinations of the coefficients", {
  d <- nb_data()
  fit <- nb_fit(d)
  b <- stats::coef(fit$model)
  V <- fit$vcov

  L <- rbind(
    "ATE (avg over pretest)" = c(0, 1, 0, 0, 0.5),
    "Pretest x Treatment" = c(0, 0, 0, 0, 1),
    "Treatment | pretested" = c(0, 1, 0, 0, 1),
    "Treatment | unpretested" = c(0, 1, 0, 0, 0)
  )
  colnames(L) <- c("(Intercept)", "treat", "pretested", "pre_obs", "treat:pretested")
  L <- L[, names(b)]

  est <- drop(L %*% b)
  se <- sqrt(diag(L %*% V %*% t(L)))
  e <- fit$effects[match(rownames(L), fit$effects$contrast), ]

  expect_equal(e$estimate, unname(est), tolerance = 1e-10)
  expect_equal(e$std.error, unname(se), tolerance = 1e-10)
})


test_that("marginal rates from an NB2 fit are computed as for a Poisson fit", {
  d <- nb_data()
  fit <- with(d, fit_solomon_glm(visits, treat, pretested,
                                 family = "negative_binomial", exposure = days))
  m <- marginal_solomon(fit)
  b <- stats::coef(fit$model)

  rate <- function(t, p) exp(b[["(Intercept)"]] + b[["treat"]] * t + b[["pretested"]] * p +
                               b[["treat:pretested"]] * t * p)
  expect_equal(m$rates$rate, c(rate(1, 1), rate(0, 1), rate(1, 0), rate(0, 0)), tolerance = 1e-10)

  rr <- m$effects[m$effects$scale == "Rate ratio" & m$effects$contrast == "Treatment | unpretested", ]
  expect_equal(rr$estimate, exp(b[["treat"]]), tolerance = 1e-10)
  expect_output(print(m), "theta")
  expect_error(marginal_solomon(fit, scale = "odds_ratio"), "only to binary")
})


test_that("theta at the boundary gives a classed warning", {
  withr::local_seed(3)
  n <- 200
  treat <- rep(c(1, 0, 1, 0), each = n / 4)
  pretested <- rep(c(1, 1, 0, 0), each = n / 4)
  # Underdispersed counts: theta has no finite maximum.
  y <- stats::rbinom(n, 4, 0.5)

  expect_warning(
    fit_solomon_glm(y, treat, pretested, family = "negative_binomial"),
    class = "solomonR_theta_boundary_warning"
  )
})


test_that("clustered negative-binomial fits are refused", {
  d <- nb_data()
  expect_error(
    nb_fit(d, robust = "CR2", cluster = rep(1:40, each = 10)),
    "CR2"
  )
})


test_that("print() reports theta", {
  expect_output(print(nb_fit(nb_data())), "theta = ")
})


# A given theta, family = MASS::negative.binomial(theta) (issue #205): NB2 has
# the variance mu + mu^2 / theta and no dispersion (Cameron & Trivedi, 2013,
# p. 83), though summary.glm() estimates one for this family.

# Four groups of counts (treat 0/1) or six (arm C, A, B), with a pretest in
# the pretested groups, a covariate, clusters, and a posttest above zero.
given_theta_data <- function(arms = c("C", "A"), n = 20, seed = 2130001) {
  withr::with_seed(seed, {
    d <- expand.grid(id = seq_len(n), arm = arms, pretested = 0:1, stringsAsFactors = FALSE)
    x <- stats::rnorm(nrow(d))
    d$z <- stats::rnorm(nrow(d))
    d$treat <- as.integer(d$arm != "C")
    d$y_pre <- ifelse(d$pretested == 1L, 50 + 10 * x, NA)
    d$count <- stats::rnbinom(nrow(d), mu = exp(1 + 0.4 * x + 0.3 * d$treat), size = 1.4)
    d$cl <- rep(seq_len(nrow(d) / 5), each = 5)
    d
  })
}

# The covariance of the coefficients of an NB2 model with the log link at a
# given theta, by hand: Fisher scoring on X, whose information is
# sum(mu / (1 + mu / theta) x x') (Cameron & Trivedi, 2013, eq. 3.31).
nb2_by_hand <- function(X, y, theta) {
  b <- c(log(mean(y)), rep(0, ncol(X) - 1))
  for (i in 1:200) {
    mu <- exp(drop(X %*% b))
    info <- crossprod(X * (mu / (1 + mu / theta)), X)
    step <- solve(info, crossprod(X, (y - mu) / (1 + mu / theta)))
    b <- b + drop(step)
    if (max(abs(step)) < 1e-12) break
  }
  mu <- exp(drop(X %*% b))
  list(b = b, V = solve(crossprod(X * (mu / (1 + mu / theta)), X)))
}

test_that("a given theta leaves no dispersion to estimate in model-based inference", {
  expect_null(MASS::negative.binomial(0.3)$dispersion)
  d <- given_theta_data()
  d$pre <- ifelse(d$pretested == 1L, d$y_pre - mean(d$y_pre, na.rm = TRUE), 0)
  six <- given_theta_data(c("C", "A", "B"))
  six$pre <- ifelse(six$pretested == 1L, six$y_pre - mean(six$y_pre, na.rm = TRUE), 0)
  A <- as.numeric(six$arm == "A")
  B <- as.numeric(six$arm == "B")
  Q <- six$pretested
  for (theta in c(0.3, 1.4, 20)) {
    family <- MASS::negative.binomial(theta)
    four <- function(...) {
      fit_solomon_glm(count, treat, pretested, ..., family = family, robust = "none", data = d)
    }
    # Each fit beside its design, in the order treat, pretested, their
    # product, and the rest: without a pretest, where the covariance is
    # vcov() of the model; with one; and with a covariate, where it is
    # computed through the QR decomposition.
    cases <- list(
      list(four(), cbind(1, d$treat, d$pretested, d$treat * d$pretested)),
      list(four(y_pre), cbind(1, d$treat, d$pretested, d$treat * d$pretested, d$pre)),
      list(four(y_pre, covariates = "z"),
           cbind(1, d$treat, d$pretested, d$treat * d$pretested, d$pre, d$z))
    )
    for (k in seq_along(cases)) {
      fit <- cases[[k]][[1]]
      hand <- nb2_by_hand(cases[[k]][[2]], d$count, theta)
      where <- paste("theta", theta, "case", k)
      L <- rbind(c(0, 1, 0, 0.5), c(0, 0, 0, 1), c(0, 1, 0, 1), c(0, 1, 0, 0))
      L <- cbind(L, matrix(0, 4, length(hand$b) - 4))
      se <- sqrt(rowSums((L %*% hand$V) * L))
      e <- fit$effects[1:4, ]
      expect_identical(e$contrast, c("ATE (avg over pretest)", "Pretest x Treatment",
                                     "Treatment | pretested", "Treatment | unpretested"))
      expect_equal(e$estimate, drop(L %*% hand$b), tolerance = 1e-4, info = where)
      expect_equal(e$std.error, se, tolerance = 1e-5, info = where)
      # Normal tests and intervals from that standard error.
      expect_true(all(is.infinite(e$df)))
      expect_equal(e$p.value, 2 * stats::pnorm(-abs(e$estimate / se)), tolerance = 1e-4,
                   info = where)
      expect_equal(e$conf.high, e$estimate + stats::qnorm(0.975) * se, tolerance = 1e-4,
                   info = where)
      # The same covariance as glm()'s with that dispersion, coefficient by
      # coefficient, and not the one that vcov() gives for the family.
      model <- fit$model
      reference <- sqrt(diag(stats::vcov(model, dispersion = 1)))
      expect_equal(stats::setNames(fit$coefficients$std.error, fit$coefficients$term), reference,
                   tolerance = 1e-6, info = where)
      expect_equal(unname(reference),
                   unname(summary(model, dispersion = 1)$coefficients[, "Std. Error"]))
      estimated <- summary(model)$dispersion
      if (theta != 1.4) expect_gt(abs(sqrt(estimated) - 1), 0.02)
      expect_equal(sqrt(diag(stats::vcov(model))), sqrt(estimated) * reference, tolerance = 1e-10)
    }
    # Six groups.
    fit <- fit_solomon_glm(count, arm, pretested, y_pre, control = "C", family = family,
                           covariates = "z", robust = "none", data = six)
    hand <- nb2_by_hand(cbind(1, A, B, Q, A * Q, B * Q, six$pre, six$z), six$count, theta)
    e <- fit$effects[fit$effects$contrast == "Pretest x Treatment", ]
    expect_equal(e$estimate, unname(hand$b[5:6]), tolerance = 1e-4)
    expect_equal(e$std.error, unname(sqrt(diag(hand$V))[5:6]), tolerance = 1e-5)
    expect_true(all(is.infinite(e$df)))
    # The omnibus test: W referred to the chi-square distribution.
    W <- drop(hand$b[5:6] %*% solve(hand$V[5:6, 5:6], hand$b[5:6]))
    o <- fit$omnibus[fit$omnibus$test == "Pretest x Condition", ]
    expect_equal(o$p.value, stats::pchisq(W, 2, lower.tail = FALSE), tolerance = 1e-4)
  }
})

test_that("what is computed from a fit with a given theta uses the dispersion 1", {
  d <- given_theta_data()
  theta <- 0.3
  family <- MASS::negative.binomial(theta)
  fit <- fit_solomon_glm(count, treat, pretested, y_pre, family = family, robust = "none",
                         data = d)
  pre <- ifelse(d$pretested == 1L, d$y_pre - mean(d$y_pre, na.rm = TRUE), 0)
  hand <- nb2_by_hand(cbind(1, d$treat, d$pretested, d$treat * d$pretested, pre), d$count, theta)
  raw <- nb2_by_hand(cbind(1, d$treat, d$pretested, d$treat * d$pretested), d$count, theta)
  # The unadjusted Pretest x Treatment, from the model without the pretest.
  check <- fit$sensitization_check$estimates
  un <- check[check$analysis == "unadjusted", ]
  expect_equal(un$std.error, sqrt(raw$V[4, 4]), tolerance = 1e-5)
  expect_true(is.infinite(un$df))
  # marginal_solomon(): the log rate ratio of the unpretested and, without
  # covariates, of the pretested groups is a contrast of the model.
  m <- suppressWarnings(marginal_solomon(fit, method = "delta"))
  ratio <- m$effects[m$effects$scale == "Rate ratio", ]
  se <- function(name) ratio$std.error[ratio$contrast == name]
  expect_equal(se("Treatment | unpretested"), sqrt(hand$V[2, 2]), tolerance = 1e-4)
  expect_equal(se("Pretest x Treatment"), sqrt(hand$V[4, 4]), tolerance = 1e-4)
  # equivalence_solomon() tests with that standard error.
  eq <- suppressWarnings(equivalence_solomon(fit, bounds = c(-0.5, 0.5)))
  z <- c(hand$b[4] + 0.5, hand$b[4] - 0.5) / sqrt(hand$V[4, 4])
  expect_equal(eq$p_equivalence, max(stats::pnorm(-z[1]), stats::pnorm(z[2])), tolerance = 1e-4)
  # plot_sensitization(): the mean of the unpretested control group is the
  # intercept.
  drawn <- as.data.frame(suppressWarnings(plot_sensitization(fit))$data)
  row <- drawn[drawn$treat %in% c(0, "0", "Control") & drawn$pretested == 0, ]
  expect_identical(nrow(row), 1L)
  expect_equal(row$std.error, sqrt(hand$V[1, 1]), tolerance = 1e-4)
})

test_that("no other covariance depends on the rule for a given theta", {
  d <- given_theta_data()
  used <- function(family, robust, ...) {
    fit_solomon_glm(count, treat, pretested, y_pre, family = family, robust = robust, data = d,
                    ...)
  }
  # A family whose dispersion R estimates keeps it, and t tests.
  d$count <- d$count + 1
  for (family in list(stats::gaussian(), stats::quasipoisson(), stats::Gamma("log"),
                      stats::quasi(link = "log", variance = "mu"), stats::inverse.gaussian("log"))) {
    fit <- used(family, "none")
    expect_equal(unname(sqrt(diag(stats::vcov(fit$model)))), fit$coefficients$std.error,
                 tolerance = 1e-6, info = family$family)
    estimated <- summary(fit$model)$dispersion
    expect_gt(abs(estimated - 1), 0.01)
    expect_equal(.glm_dispersion(fit$model), estimated, info = family$family)
    expect_true(all(fit$effects$df[1:4] == stats::df.residual(fit$model)))
  }
  # Poisson, and the theta that glm.nb() estimates: the dispersion was 1.
  for (family in list(stats::poisson(), "negative_binomial")) {
    fit <- used(family, "none")
    expect_equal(unname(sqrt(diag(stats::vcov(fit$model)))), fit$coefficients$std.error,
                 tolerance = 1e-6)
    expect_equal(unname(stats::vcov(fit$model)), unname(stats::vcov(fit$model, dispersion = 1)))
    expect_true(all(is.infinite(fit$effects$df[1:4])))
  }
  # HC3 and CR2 with a given theta do not hold the dispersion.
  given <- MASS::negative.binomial(0.3)
  hc3 <- used(given, "HC3")
  expect_equal(unname(hc3$vcov), unname(sandwich::vcovHC(hc3$model, type = "HC3")),
               tolerance = 1e-6)
  X <- stats::model.matrix(hc3$model)
  mu <- stats::fitted(hc3$model)
  w <- mu / (1 + mu / 0.3)
  bread <- solve(crossprod(X * w, X))
  h <- w * rowSums((X %*% bread) * X)
  score <- X * ((d$count - mu) / (1 + mu / 0.3) / (1 - h))
  expect_equal(unname(hc3$vcov), unname(bread %*% crossprod(score) %*% bread), tolerance = 1e-6)
  skip_if_not_installed("clubSandwich")
  cr2 <- suppressWarnings(used(given, "CR2", cluster = cl))
  model <- stats::glm(stats::formula(cr2$model), family = given, data = cr2$data)
  by_club <- clubSandwich::vcovCR(model, cluster = d$cl, type = "CR2")
  expect_equal(cr2$coefficients$std.error, unname(sqrt(diag(as.matrix(by_club)))),
               tolerance = 1e-5)
})
