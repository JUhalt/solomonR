# The inference of fit_solomon_sem() (issue #117): Satterthwaite inference,
# the default, and lavaan's Wald inference. The expected values are computed
# here without the package's functions: with t.test(), lm(), the
# Welch-Satterthwaite formula written out, and the algorithms of Ozenne et
# al. (2020), written from the paper.

# A Solomon design with cells of the sizes `n` (P1, P0, U1, U0). The treated
# groups have the larger standard deviation of the errors.
sem_data <- function(n, seed, sd = c(2, 1, 2, 1)) {
  set.seed(seed)
  g <- rep(1:4, times = n)
  pre <- stats::rnorm(sum(n))
  d <- data.frame(
    g = g, treat = c(1, 0, 1, 0)[g], pretested = c(1, 1, 0, 0)[g],
    y_post = 0.5 * pre + sqrt(0.75) * sd[g] * stats::rnorm(sum(n))
  )
  d$y_pre <- ifelse(d$pretested == 1, pre, NA)
  d
}

# The contrasts as weights on the group means, in the order of the effects
# table, written out here rather than taken from the package.
weights <- rbind(
  c(0.5, -0.5, 0.5, -0.5), c(1, -1, -1, 1), c(1, -1, 0, 0), c(0, 0, 1, -1),
  c(0, 1, 0, -1), c(1, 0, -1, 0), c(0.5, 0.5, -0.5, -0.5)
)

# lavaan's optimizer gives the estimates of the ANCOVA mode, and of the models
# with equal variances, to a few parts in 10^5; these are compared at 1e-4.
sem_mean <- function(d, ...) fit_solomon_sem(y_post, treat, pretested, data = d, ...)
sem_ancova <- function(d, ...) {
  fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = TRUE, data = d, ...)
}

expect_t_table <- function(effects, estimate, se, df, tolerance = 1e-8, info = NULL) {
  half <- stats::qt(0.975, df) * se
  expect_equal(effects$estimate, estimate, tolerance = tolerance, info = info)
  expect_equal(effects$std.error, se, tolerance = tolerance, info = info)
  expect_equal(effects$df, df, tolerance = tolerance, info = info)
  expect_equal(effects$statistic, estimate / se, tolerance = tolerance, info = info)
  expect_equal(effects$p.value, 2 * stats::pt(abs(estimate / se), df, lower.tail = FALSE),
               tolerance = tolerance, info = info)
  expect_equal(effects$conf.low, estimate - half, tolerance = tolerance, info = info)
  expect_equal(effects$conf.high, estimate + half, tolerance = tolerance, info = info)
}

# Algorithms 1 and 2 of Ozenne et al. (2020) for the linear model
# y_i = z_i'b + e_i, with a residual variance in each group `g`, at the
# estimates `b`: the bias of the variances (their Equation 8), averaged
# within each group; the effective sample size from the leverages (Equation
# 10), which replaces the sample size in the expected information of the
# variances; the corrected residuals; the robust variance from the corrected
# scores (Equation 12); and the degrees of freedom of the model-based
# variance by the delta method, with a numerical gradient (Section 5.2).
ozenne_2020 <- function(y, Z, g, b, contrast, iterations = 300L) {
  groups <- sort(unique(g))
  e <- y - drop(Z %*% b)
  p <- ncol(Z)
  k <- length(groups)
  of <- match(g, groups)
  by_group <- function(x, f) vapply(seq_len(k), function(j) f(x[of == j]), 0)
  information <- function(omega, size) {
    I <- matrix(0, p + k, p + k)
    I[seq_len(p), seq_len(p)] <- crossprod(Z, Z / omega[of])
    diag(I)[p + seq_len(k)] <- size / (2 * omega^2)
    I
  }
  ml <- by_group(e^2, mean)
  omega <- ml
  size <- by_group(e, length)
  for (i in seq_len(iterations)) {
    vcov <- solve(information(omega, size))
    bias <- rowSums((Z %*% vcov[seq_len(p), seq_len(p)]) * Z)
    size <- by_group(1 - bias / omega[of], sum)
    omega <- ml + by_group(bias, mean)
  }
  vcov <- solve(information(omega, size))
  hat <- rowSums((Z %*% vcov[seq_len(p), seq_len(p)]) * Z) / omega[of]
  l <- c(contrast, rep(0, k))
  variance <- function(omega) drop(l %*% solve(information(omega, size)) %*% l)
  gradient <- vapply(seq_len(k), function(j) {
    h <- replace(numeric(k), j, omega[j] * 1e-5)
    (variance(omega + h) - variance(omega - h)) / (2 * h[j])
  }, 0)
  v <- variance(omega)
  score <- Z * (e / sqrt(1 - hat)) / omega[of]
  bread <- vcov[seq_len(p), seq_len(p)]
  list(
    model = sqrt(v),
    robust = sqrt(drop(contrast %*% bread %*% crossprod(score) %*% bread %*% contrast)),
    df = 2 * v^2 / sum(gradient^2 * diag(vcov)[p + seq_len(k)])
  )
}

test_that("Satterthwaite inference is the default, and any other name stops (#117)", {
  skip_if_not_installed("lavaan")
  expect_identical(eval(formals(fit_solomon_sem)$inference), c("satterthwaite", "wald"))
  for (sem in list(sem_mean, sem_ancova)) {
    fit <- sem(solomon_example)
    expect_identical(fit$inference, "satterthwaite")
    expect_identical(fit$inference_requested, "satterthwaite")
    expect_false(fit$equal_var)
    expect_identical(fit$effects, sem(solomon_example, inference = "satterthwaite")$effects)
    expect_true(all(is.finite(fit$effects$df)))
    expect_identical(names(fit$effects), .solomon_effect_columns)
    expect_identical(tidy(fit), fit$effects)
    wald <- sem(solomon_example, inference = "wald")
    expect_identical(wald$inference, "wald")
    expect_identical(wald$inference_requested, "wald")
    expect_true(all(wald$effects$df == Inf))
    # The inference changes no estimate.
    expect_equal(wald$effects$estimate, fit$effects$estimate, tolerance = 1e-12)
    expect_error(sem(solomon_example, inference = "kenward-roger"), "should be one of")
  }
})

test_that("a contrast of two group means is Welch's t test, under either estimator (#117)", {
  skip_if_not_installed("lavaan")
  pairs <- list("Treatment | pretested" = c(1, 2), "Treatment | unpretested" = c(3, 4),
                "Pretest effect | control" = c(2, 4), "Pretest effect | treated" = c(1, 3))
  d <- sem_data(c(10, 30, 7, 12), 2117001)
  # Participants without a posttest are in no group mean.
  missing <- d
  missing$y_post[c(2, 15, 45)] <- NA
  for (data in list(d, missing)) {
    for (est in c("MLR", "ML")) {
      fit <- suppressWarnings(sem_mean(data, estimator = est, conf_level = 0.9))
      for (contrast in names(pairs)) {
        info <- paste(est, contrast)
        e <- fit$effects[fit$effects$contrast == contrast, ]
        y <- lapply(pairs[[contrast]], function(g) data$y_post[data$g == g])
        welch <- stats::t.test(y[[1]], y[[2]], var.equal = FALSE, conf.level = 0.9)
        expect_equal(e$statistic, unname(welch$statistic), tolerance = 1e-8, info = info)
        expect_equal(e$df, unname(welch$parameter), tolerance = 1e-8, info = info)
        expect_equal(e$p.value, welch$p.value, tolerance = 1e-8, info = info)
        expect_equal(c(e$conf.low, e$conf.high), as.numeric(welch$conf.int), tolerance = 1e-8,
                     info = info)
      }
    }
  }
})

test_that("the contrasts of four group means have Welch-Satterthwaite degrees of freedom (#117)", {
  skip_if_not_installed("lavaan")
  for (d in list(sem_data(c(10, 30, 10, 30), 2117002), sem_data(c(3, 4, 5, 2), 2117003))) {
    n <- as.numeric(table(d$g))
    v <- as.numeric(tapply(d$y_post, d$g, stats::var)) / n
    parts <- weights^2 * rep(v, each = 7)
    df <- rowSums(parts)^2 / rowSums(parts^2 / rep(n - 1, each = 7))
    estimate <- drop(weights %*% tapply(d$y_post, d$g, mean))
    # MLR with equal variances has the same standard errors as without the
    # constraint, since they do not use the constrained variance.
    for (est in c("MLR", "ML")) {
      # lavaan warns about the group of two.
      fit <- suppressWarnings(sem_mean(d, estimator = est))
      expect_t_table(fit$effects, estimate, sqrt(rowSums(parts)), df, info = est)
    }
    fit <- suppressWarnings(sem_mean(d, estimator = "MLR", equal_var = TRUE))
    expect_true(fit$equal_var)
    expect_t_table(fit$effects, estimate, sqrt(rowSums(parts)), df, tolerance = 1e-4)
    expect_equal(fit$effects$std.error, sqrt(rowSums(parts)), tolerance = 1e-12)
  }
})

test_that("maximum likelihood with equal variances gives the tests of lm() (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(6, 9, 5, 8), 2117004)
  means <- stats::lm(y_post ~ 0 + factor(g), data = d)
  se <- sqrt(diag(weights %*% stats::vcov(means) %*% t(weights)))
  fit <- suppressWarnings(sem_mean(d, estimator = "ML", equal_var = TRUE))
  expect_t_table(fit$effects, drop(weights %*% stats::coef(means)), se, rep(nrow(d) - 4, 7),
                 tolerance = 1e-4)
  expect_equal(fit$effects$std.error, se, tolerance = 1e-10)
  expect_equal(fit$effects$df, rep(24, 7))

  # The ANCOVA mode: the classical analysis of covariance.
  pretested <- d[d$pretested == 1, ]
  ancova <- stats::lm(y_post ~ treat + y_pre, data = pretested)
  fit <- sem_ancova(d, estimator = "ML", equal_var = TRUE)
  expect_t_table(fit$effects, stats::coef(ancova)[["treat"]],
                 sqrt(stats::vcov(ancova)["treat", "treat"]), 12, tolerance = 1e-4)
  expect_equal(fit$effects$std.error, sqrt(stats::vcov(ancova)["treat", "treat"]), tolerance = 1e-8)
})

test_that("the ANCOVA mode has the corrections of Ozenne et al. (2020) in each group (#117)", {
  skip_if_not_installed("lavaan")
  for (d in list(sem_data(c(10, 30, 10, 30), 2117005), sem_data(c(6, 5, 3, 3), 2117006))) {
    p <- d[d$pretested == 1, ]
    Z <- cbind(p$treat, 1 - p$treat, p$y_pre - mean(p$y_pre))
    for (est in c("ML", "MLR")) {
      info <- paste(est, nrow(p))
      fit <- sem_ancova(d, estimator = est)
      pt <- lavaan::parTable(fit$fit)
      b <- pt$est[match(c("mu_P1", "mu_P0", "beta_pre"), pt$label)]
      own <- ozenne_2020(p$y_post, Z, p$treat, b, c(1, -1, 0))
      se <- if (est == "ML") own$model else own$robust
      expect_t_table(fit$effects, b[1] - b[2], se, own$df, tolerance = 1e-7, info = info)
      # Neither is lavaan's standard error, and the corrected one is larger.
      expect_gt(fit$effects$std.error / sem_ancova(d, estimator = est, inference = "wald")$effects$std.error,
                1.01)
    }
  }
})

test_that("MLR with equal variances in the ANCOVA mode gives an HC2 t test or lavaan's test (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(12, 8, 5, 5), 2117007)
  p <- d[d$pretested == 1, ]
  ancova <- stats::lm(y_post ~ treat + y_pre, data = p)
  hc2 <- sqrt(sandwich::vcovHC(ancova, type = "HC2")["treat", "treat"])
  fit <- sem_ancova(d, equal_var = TRUE)
  expect_t_table(fit$effects, stats::coef(ancova)[["treat"]], hc2, 17, tolerance = 1e-4)
  wald <- sem_ancova(d, equal_var = TRUE, inference = "wald")
  hc0 <- sqrt(sandwich::vcovHC(ancova, type = "HC0")["treat", "treat"])
  expect_equal(wald$effects$std.error, hc0, tolerance = 1e-4)
  expect_identical(wald$effects$df, Inf)
})

test_that("Wald inference is that of lavaan on the same fit, under any lavaan version (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(12, 15, 11, 14), 2117008)
  for (sem in list(sem_mean, sem_ancova)) {
    for (est in c("MLR", "ML")) {
      for (equal in c(FALSE, TRUE)) {
        fit <- suppressWarnings(sem(d, estimator = est, equal_var = equal, inference = "wald",
                                    conf_level = 0.9))
        pe <- lavaan::parameterEstimates(fit$fit, level = 0.9)
        pe <- pe[pe$op == ":=", ]
        expected <- data.frame(
          estimate = pe$est, std.error = pe$se, statistic = pe$z, df = Inf, p.value = pe$pvalue,
          conf.low = pe$ci.lower, conf.high = pe$ci.upper
        )
        expect_identical(fit$effects[-1], expected, info = paste(est, equal))
        # And lavaan's z test is the normal one.
        expect_equal(pe$pvalue, 2 * stats::pnorm(-abs(pe$est / pe$se)), tolerance = 1e-10)
      }
    }
  }
})

test_that("shifts and units of the scores change the results as they should (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(8, 11, 9, 7), 2117009)
  shifted <- d
  shifted$y_post <- 10 * (d$y_post + c(3, -1, 0.5, 2)[d$g])
  shifted$y_pre <- 100 * d$y_pre + 500
  shift <- drop(weights %*% c(3, -1, 0.5, 2))
  for (est in c("MLR", "ML")) {
    a <- sem_mean(d, estimator = est)$effects
    b <- sem_mean(shifted, estimator = est)$effects
    expect_equal(b$estimate, 10 * (a$estimate + shift), tolerance = 1e-8, info = est)
    expect_equal(b$std.error, 10 * a$std.error, tolerance = 1e-8, info = est)
    expect_equal(b$df, a$df, tolerance = 1e-8, info = est)
    a <- sem_ancova(d, estimator = est)$effects
    b <- sem_ancova(shifted, estimator = est)$effects
    expect_equal(b$estimate, 10 * (a$estimate + 4), tolerance = 1e-4, info = est)
    expect_equal(b$std.error, 10 * a$std.error, tolerance = 1e-4, info = est)
    expect_equal(b$df, a$df, tolerance = 1e-4, info = est)
  }
})

# The messages of a call, by class, and its value.
with_messages <- function(expr) {
  text <- character()
  value <- withCallingHandlers(expr, message = function(m) {
    text[[class(m)[1]]] <<- conditionMessage(m)
    invokeRestart("muffleMessage")
  })
  list(value = value, text = text)
}

fiml_text <- function(n) {
  paste0(
    if (n == 1) "1 pretested participant has" else paste(n, "pretested participants have"),
    " a posttest and no pretest. Full-information maximum likelihood keeps ",
    if (n == 1) "this participant" else "them",
    " in the ANCOVA mode, which assumes that the pretest is missing at random. See ",
    "\"Missing pretests\" in ?fit_solomon_sem.\n"
  )
}
fallback_text <- paste0(
  "The inference is therefore lavaan's Wald inference (z tests; `df` is Inf), as with ",
  "`inference = \"wald\"`: Satterthwaite inference is not derived for incomplete pretests. ",
  "For Satterthwaite inference, analyze the participants with both scores.\n"
)

test_that("a pretested participant without a pretest makes the ANCOVA mode use Wald inference (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(15, 14, 5, 5), 2117010)
  d$y_pre[c(3, 20)] <- NA
  out <- with_messages(sem_ancova(d))
  expect_identical(out$text, c(solomonR_sem_fiml_message = fiml_text(2),
                               solomonR_sem_wald_fallback_message = fallback_text))
  fit <- out$value
  expect_identical(fit$inference, "wald")
  expect_identical(fit$inference_requested, "satterthwaite")
  expect_identical(fit$incomplete, c(no_pretest = 2L, no_posttest = 0L))
  expect_identical(fit$effects$df, Inf)
  expect_identical(sum(lavaan::lavInspect(fit$fit, "nobs")), 29L)

  # With Wald inference asked for, there is no fallback to announce.
  wald <- with_messages(sem_ancova(d, inference = "wald"))
  expect_identical(wald$text, c(solomonR_sem_fiml_message = fiml_text(2)))
  expect_identical(wald$value$inference_requested, "wald")
  expect_identical(wald$value$effects, fit$effects)

  d$y_pre[3] <- 0
  expect_identical(with_messages(sem_ancova(d))$text[["solomonR_sem_fiml_message"]], fiml_text(1))

  # The four-group model uses no pretest, so it says nothing.
  expect_silent(mean <- fit_solomon_sem(y_post, treat, pretested, y_pre, data = d))
  expect_identical(mean$inference, "satterthwaite")
  expect_null(mean$incomplete)
})

test_that("participants without a posttest are left out of the Satterthwaite computation (#117)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  d <- sem_data(c(15, 14, 5, 5), 2117011)
  d$y_post[c(2, 5, 25)] <- NA
  for (est in c("MLR", "ML")) {
    out <- with_messages(sem_ancova(d, estimator = est))
    expect_identical(out$text, c(solomonR_sem_complete_cases_message = paste0(
      "3 pretested participants have a pretest and no posttest. The Satterthwaite inference is ",
      "computed from the 26 participants with both scores; the pretests of the others do not ",
      "change the estimated treatment effect.\n"
    )))
    fit <- out$value
    expect_identical(fit$inference, "satterthwaite")
    expect_identical(fit$incomplete, c(no_pretest = 0L, no_posttest = 3L))
    # The results are those of the participants with both scores.
    complete <- sem_ancova(d[!is.na(d$y_post), ], estimator = est)
    expect_equal(fit$effects, complete$effects, tolerance = 1e-4)
    expect_equal(fit$effects$df, complete$effects$df, tolerance = 1e-5)
    # Wald inference leaves nobody out, and says nothing.
    expect_silent(sem_ancova(d, estimator = est, inference = "wald"))
    # Nor does the default when every participant has both scores.
    expect_silent(sem_ancova(d[!is.na(d$y_post), ], estimator = est))
  }
  d$y_post[c(2, 5)] <- 0
  out <- with_messages(sem_ancova(d))
  expect_identical(out$text[["solomonR_sem_complete_cases_message"]], paste0(
    "1 pretested participant has a pretest and no posttest. The Satterthwaite inference is ",
    "computed from the 28 participants with both scores; the pretest of the other does not ",
    "change the estimated treatment effect.\n"
  ))
})

test_that("with both kinds of incomplete participants the fallback takes precedence (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(15, 14, 5, 5), 2117012)
  d$y_pre[3] <- NA
  d$y_post[c(2, 25)] <- NA
  # A participant with neither score, and one without a treatment, are in
  # no count.
  d[4, c("y_pre", "y_post")] <- NA
  d$y_pre[5] <- NA
  d$treat[5] <- NA
  out <- suppressWarnings(with_messages(sem_ancova(d)))
  expect_named(out$text, c("solomonR_sem_fiml_message", "solomonR_sem_wald_fallback_message"))
  expect_identical(out$value$incomplete, c(no_pretest = 1L, no_posttest = 2L))
  expect_identical(out$value$inference, "wald")
  expect_identical(out$value$effects$df, Inf)
})

test_that("a group that cannot give a variance is refused before the fit (#117)", {
  skip_if_not_installed("lavaan")
  d <- sem_data(c(8, 8, 8, 8), 2117013)
  text <- function(score, groups) paste0(
    "fit_solomon_sem() estimates the variance of the ", score, " in each group, so each group ",
    "needs at least two participants whose ", score, "s differ. This is not so in the ", groups,
    "; see validate_solomon()."
  )
  single <- d[!(d$g == 1 & seq_len(nrow(d)) > 1), ]
  constant <- d
  constant$y_post[d$g == 2] <- 4
  constant$y_post[d$g == 3] <- 5
  empty <- d[d$g != 4, ]
  flat <- d
  flat$y_pre[d$g == 1] <- 1
  for (inference in c("satterthwaite", "wald")) {
    for (est in c("MLR", "ML")) {
      for (equal in c(FALSE, TRUE)) {
        mean <- function(d) sem_mean(d, estimator = est, equal_var = equal, inference = inference)
        ancova <- function(d) sem_ancova(d, estimator = est, equal_var = equal, inference = inference)
        expect_error(mean(single), text("posttest", "pretested treated group"), fixed = TRUE)
        expect_error(ancova(single), text("posttest", "pretested treated group"), fixed = TRUE)
        expect_error(mean(constant), text("posttest",
          "pretested control and unpretested treated groups"), fixed = TRUE)
        expect_error(mean(empty), text("posttest", "unpretested control group"), fixed = TRUE)
        expect_error(ancova(flat), text("pretest", "pretested treated group"), fixed = TRUE)
      }
    }
  }
  # The four-group model does not use the pretest.
  expect_equal(sem_mean(flat)$effects, sem_mean(d)$effects)
  # A group of two gives a variance, though lavaan warns.
  two <- suppressWarnings(sem_mean(d[!(d$g == 1 & seq_len(nrow(d)) > 2), ]))
  expect_equal(two$effects$df[6],
               unname(stats::t.test(d$y_post[1:2], d$y_post[d$g == 3])$parameter))
})

test_that("the corrections stop when a group has too little information for them (#117)", {
  # The function alone, with estimates given, since lavaan does not converge
  # for most of these data.
  one <- function(y, x, group, b = c(mu_P1 = 0, mu_P0 = 0, beta_pre = 0), est = "MLR",
                  equal = FALSE, ...) {
    .sem_ancova_satterthwaite(y, x, group, b, est, equal, ...)
  }
  stops <- function(expr, text) {
    e <- expect_error(expr, text, fixed = TRUE, class = "solomonR_sem_satterthwaite_error")
    expect_match(conditionMessage(e), "`inference = \"wald\"` gives lavaan's large-sample z test",
                 fixed = TRUE)
  }
  set.seed(2117014)
  y <- stats::rnorm(9)
  x <- stats::rnorm(9)
  # A group of one has no effective sample size, and neither does a group of
  # two that alone gives the slope.
  stops(one(y, x, rep(c("P1", "P0"), c(1, 8))), "effective sample size")
  stops(one(y, c(0, 1, rep(0, 7)), rep(c("P1", "P0"), c(2, 7)), est = "ML"), "effective sample size")
  # A group that the model fits exactly.
  stops(one(c(1, 1, 1, y[4:9]), x, rep(c("P1", "P0"), c(3, 6)),
            b = c(mu_P1 = 1, mu_P0 = 0, beta_pre = 0)), "fits a group exactly")
  # The slope rests on one participant, whose leverage is 1. The robust
  # standard error is then undefined; the model-based one is not.
  spike <- c(0, 0, 0, 5, rep(1, 5))
  group <- rep(c("P1", "P0"), c(4, 5))
  stops(one(y, spike, group), "a participant's leverage is 1")
  expect_true(is.finite(one(y, spike, group, est = "ML")$std.error))
  # No slope at all.
  stops(one(y, rep(2, 9), group), "does not vary among the participants")
  stops(one(y, rep(0:1, c(4, 5)), group), "does not vary within the groups")
  # An iteration that is stopped before it converges.
  stops(one(y, x, group, max_iter = 2L), "did not converge in 2 iterations")
  expect_lt(one(y, x, group)$iterations, 100)
})

test_that("the print shows t with its degrees of freedom, and names the inference (#117)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  d <- solomon_example
  printed <- function(x) utils::capture.output(print(x))
  out <- printed(sem_mean(d))
  expect_identical(out[1:6], c(
    "Solomon SEM (multi-group mean structure)", "Estimator: MLR",
    "Inference: Satterthwaite (Satterthwaite, 1946; Welch, 1947; unbiased variance",
    "  in each group)", "Fit: saturated four-group mean structure (df = 0)",
    "Global CFI/RMSEA/SRMR are not diagnostic for this model."
  ))
  expect_match(out[8], "^Key contrasts +Est \\(SE\\) +t +df +p +95% CI$")
  e <- sem_mean(d)$effects
  expect_match(out[9], sprintf("  %.2f  %.1f  %s  ", e$statistic[1], e$df[1],
                               sprintf("%.3f", e$p.value[1])), fixed = TRUE)
  # Every row has the columns in the same places.
  expect_length(unique(nchar(out[8:15])), 1L)

  wald <- printed(sem_mean(d, inference = "wald"))
  expect_identical(wald[3], "Inference: Wald (lavaan; large-sample normal reference)")
  expect_match(wald[7], "^Key contrasts +Est \\(SE\\) +z +p +95% CI$")
  # A result saved before the argument existed has Wald inference.
  old <- sem_mean(d, inference = "wald")
  old[c("inference", "inference_requested", "equal_var")] <- NULL
  expect_identical(printed(old), wald)

  inference_line <- function(fit) {
    out <- printed(fit)
    from <- which(startsWith(out, "Inference: "))
    to <- which(startsWith(out, "Fit: "))
    paste(trimws(out[from:(to - 1L)]), collapse = " ")
  }
  expect_identical(inference_line(sem_ancova(d)), paste(
    "Inference: Satterthwaite (Ozenne et al., 2020; small-sample corrections in each group)"
  ))
  expect_identical(inference_line(sem_ancova(d, estimator = "ML", equal_var = TRUE)), paste(
    "Inference: Satterthwaite; with equal variances, the t test of the analysis of covariance"
  ))
  expect_identical(inference_line(sem_ancova(d, equal_var = TRUE)), paste(
    "Inference: Satterthwaite; with equal variances, a t test with an HC2-type standard error"
  ))
  pooled <- suppressWarnings(sem_mean(d, estimator = "ML", equal_var = TRUE))
  expect_identical(inference_line(pooled), paste(
    "Inference: Satterthwaite; with equal variances, t tests on the pooled variance"
  ))
  d$y_pre[which(d$pretested == 1)[1]] <- NA
  expect_identical(inference_line(suppressMessages(sem_ancova(d))), paste(
    "Inference: Wald (lavaan; large-sample normal reference), not the Satterthwaite inference",
    "asked for: the model keeps pretested participants without a pretest"
  ))
  expect_identical(inference_line(suppressMessages(sem_ancova(d, inference = "wald"))),
                   "Inference: Wald (lavaan; large-sample normal reference)")
})

test_that("the report names the test of each mode, with its sources (#117)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  d <- solomon_example
  has <- function(r, author) any(startsWith(r$references, author))
  sources <- c("Satterthwaite, F. E.", "Welch, B. L.", "Ozenne, B.", "Huck, S. W.", "Rubin, D. B.")
  cited <- function(r) vapply(sources, function(s) has(r, s), NA, USE.NAMES = FALSE)

  r <- report_solomon(sem_mean(d))
  expect_match(r$method, paste(
    "Standard errors used the unbiased variance of the posttest in each group, with t tests on",
    "Welch-Satterthwaite degrees of freedom (Satterthwaite, 1946; Welch, 1947)."
  ), fixed = TRUE)
  expect_false(grepl("Huber-White", r$method, fixed = TRUE))
  expect_identical(cited(r), c(TRUE, TRUE, FALSE, FALSE, FALSE))
  e <- sem_mean(d)$effects
  expect_match(paste(r$results, collapse = " "),
               sprintf("t(%.1f) = %.2f", e$df[1], e$statistic[1]), fixed = TRUE)

  wald <- sem_mean(d, inference = "wald")
  r <- report_solomon(wald)
  expect_match(r$method, "The contrasts between the group means were tested with Wald z tests.",
               fixed = TRUE)
  expect_match(r$method, "Huber-White robust standard errors", fixed = TRUE)
  expect_match(paste(r$results, collapse = " "), "z = ", fixed = TRUE)
  expect_identical(cited(r), rep(FALSE, 5))
  old <- wald
  old[c("inference", "inference_requested", "equal_var")] <- NULL
  expect_identical(report_solomon(old), r)

  gls <- paste(
    "A two-group structural equation model of the pretested groups, with the pretest as a",
    "covariate with a common slope and a separate residual variance of the posttest in each",
    "group (generalized least squares), estimated the treatment effect among pretested",
    "participants."
  )
  equal <- paste(
    "A two-group structural equation model of the pretested groups, with the pretest as a",
    "covariate and the posttest's residual variance held equal in the two groups, estimated the",
    "treatment effect among pretested participants."
  )
  classical <- "Its estimate is that of the classical analysis of covariance (Huck & Sandler, 1973)."
  for (est in c("MLR", "ML")) {
    r <- report_solomon(sem_ancova(d, estimator = est))
    expect_true(startsWith(r$method, gls), info = est)
    expect_match(r$method, sprintf(paste(
      "The treatment effect was tested with a t test. Its %sstandard error and its degrees of",
      "freedom have the small-sample corrections of Ozenne et al. (2020), applied within each",
      "group."
    ), if (est == "MLR") "robust " else ""), fixed = TRUE, info = est)
    expect_identical(cited(r), c(FALSE, FALSE, TRUE, FALSE, FALSE), info = est)

    r <- report_solomon(sem_ancova(d, estimator = est, equal_var = TRUE))
    expect_true(startsWith(r$method, paste(equal, classical)), info = est)
    expect_true(endsWith(r$method, if (est == "ML") {
      paste("The treatment effect was tested with the t test of that analysis, on the number of",
            "participants minus three degrees of freedom.")
    } else {
      paste("The treatment effect was tested with a t test. Its robust standard error has the",
            "small-sample correction of Ozenne et al. (2020), and its degrees of freedom are the",
            "number of participants minus three.")
    }), info = est)
    expect_identical(cited(r), c(FALSE, FALSE, est == "MLR", TRUE, FALSE), info = est)
  }
  r <- report_solomon(suppressWarnings(sem_mean(d, estimator = "ML", equal_var = TRUE)))
  expect_true(endsWith(r$method, paste(
    "Standard errors used the pooled unbiased variance of the posttest, with t tests on the",
    "number of participants minus four degrees of freedom."
  )))

  # Incomplete participants.
  i <- which(d$pretested == 1)
  no_post <- d
  no_post$y_post[i[c(1, 50)]] <- NA
  r <- report_solomon(suppressMessages(sem_ancova(no_post)))
  expect_match(r$method, paste(
    "The standard error and the degrees of freedom leave out 2 pretested participants with a",
    "pretest and no posttest, who do not change the estimate. The treatment effect"
  ), fixed = TRUE)
  # Wald inference leaves them in, so its report does not say so.
  r <- report_solomon(sem_ancova(no_post, inference = "wald"))
  expect_false(grepl("leave out", r$method, fixed = TRUE))
  no_pre <- d
  no_pre$y_pre[i[1]] <- NA
  kept <- paste(
    "The model kept 1 pretested participant with a posttest and no pretest, by full-information",
    "maximum likelihood, which assumes that the pretest is missing at random (Rubin, 1976)."
  )
  fell_back <- suppressMessages(sem_ancova(no_pre, equal_var = TRUE))
  r <- report_solomon(fell_back)
  expect_true(endsWith(r$method, paste(
    kept, "The treatment effect was tested with a Wald z test, because the small-sample",
    "corrections that the analysis would otherwise use are not derived for participants without",
    "a pretest."
  )))
  # The estimate then has no counterpart in the classical analysis.
  expect_false(grepl("classical", r$method, fixed = TRUE))
  expect_identical(cited(r), c(FALSE, FALSE, FALSE, FALSE, TRUE))
  r <- report_solomon(suppressMessages(sem_ancova(no_pre, inference = "wald")))
  expect_true(endsWith(r$method, paste(
    kept, "The treatment effect was tested with a Wald z test."
  )))
  # A result saved before the new elements existed is described from its model.
  old <- suppressMessages(sem_ancova(no_pre, inference = "wald"))
  old[c("inference", "inference_requested", "equal_var", "incomplete")] <- NULL
  expect_identical(report_solomon(old), r)
})

test_that("plot_solomon_effects() names the inference of a SEM fit and takes no bounds for it (#117)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  skip_if_not_installed("ggplot2")
  d <- solomon_example
  # The caption is wrapped.
  caption <- function(fit) gsub("\\s+", " ", plot_solomon_effects(fit)$labels$caption)
  ml_equal <- suppressWarnings(sem_mean(d, estimator = "ML", equal_var = TRUE))
  expected <- list(
    list(sem_mean(d), "Satterthwaite inference (Satterthwaite, 1946; Welch, 1947)"),
    list(sem_mean(d, inference = "wald"), "lavaan Wald inference"),
    list(ml_equal, "t tests on the pooled variance"),
    list(sem_ancova(d), "Satterthwaite inference (Ozenne et al., 2020)"),
    list(sem_ancova(d, estimator = "ML", equal_var = TRUE), "t test of the analysis of covariance"),
    list(sem_ancova(d, equal_var = TRUE), "t test with an HC2-type standard error")
  )
  for (x in expected) {
    expect_match(caption(x[[1]]), paste0("Inference: structural equation model; ", x[[2]], "."),
                 fixed = TRUE)
    expect_error(plot_solomon_effects(x[[1]], bounds = 5), paste0(
      "`bounds` are not available for a fit from fit_solomon_sem(): they draw the two one-sided ",
      "tests of equivalence_solomon(), which accepts fits from fit_solomon_glm() and ",
      "fit_solomon_ml()."
    ), fixed = TRUE)
  }
  old <- sem_mean(d, inference = "wald")
  old$inference <- NULL
  expect_match(caption(old), "lavaan Wald inference.", fixed = TRUE)
  # The fits that equivalence_solomon() accepts keep their bounds.
  glm <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_s3_class(plot_solomon_effects(glm, bounds = 5), "ggplot")
})

test_that("compare_solomon_methods() gives the SEM analyses with both inferences (#117)", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  d <- sem_data(c(12, 15, 11, 14), 2117015)
  compare <- function(d) {
    compare_solomon_methods(y_post, treat, pretested, y_pre, methods = "sem", data = d,
                            conf_level = 0.9)$results
  }
  r <- compare(d)
  labels <- c("SEM mean structure (Satterthwaite)", "SEM mean structure (Wald)",
              "SEM ANCOVA (Satterthwaite)", "SEM ANCOVA (Wald)")
  expect_identical(sort(unique(r$method)), sort(labels))
  # Each row is the row of the fit it names, under that inference.
  columns <- setdiff(.solomon_effect_columns, "contrast")
  for (inference in c("satterthwaite", "wald")) {
    name <- if (inference == "wald") "(Wald)" else "(Satterthwaite)"
    fits <- list("SEM mean structure" = sem_mean(d, inference = inference, conf_level = 0.9),
                 "SEM ANCOVA" = sem_ancova(d, inference = inference, conf_level = 0.9))
    for (model in names(fits)) {
      rows <- r[r$method == paste(model, name), ]
      e <- fits[[model]]$effects
      e <- e[match(rows$contrast, e$contrast), ]
      expect_equal(as.list(rows[columns]), as.list(e[columns]))
      expect_identical(all(rows$reference == "normal"), inference == "wald")
    }
  }
  variance <- function(method) unique(r$variance[r$method == method])
  expect_match(variance(labels[1]), "(Satterthwaite, 1946; Welch, 1947)", fixed = TRUE)
  expect_match(variance(labels[3]), "Ozenne et al. (2020)", fixed = TRUE)
  for (wald in labels[c(2, 4)]) expect_match(variance(wald), "lavaan's large-sample Wald inference")

  # With a pretested participant without a pretest, the ANCOVA has only its
  # Wald row, and says so once.
  d$y_pre[1] <- NA
  classes <- character()
  r <- withCallingHandlers(compare(d), message = function(m) {
    classes <<- c(classes, class(m)[1])
    invokeRestart("muffleMessage")
  })
  expect_identical(sort(unique(r$method)), sort(labels[-3]))
  expect_identical(classes, c("solomonR_sem_fiml_message", "solomonR_sem_wald_fallback_message"))

  # When the corrections are refused, the Wald row stays, and the reason for
  # the missing row is given.
  d <- sem_data(rep(8, 4), 2117016)
  local_mocked_bindings(
    .sem_ancova_satterthwaite = function(...) .stop_sem_satterthwaite("a test")
  )
  expect_error(sem_ancova(d), class = "solomonR_sem_satterthwaite_error")
  out <- compare_solomon_methods(y_post, treat, pretested, y_pre, methods = "sem", data = d)
  r <- out$results
  expect_identical(sort(unique(r$method)), sort(labels[-3]))
  wald <- sem_ancova(d, inference = "wald")$effects
  expect_equal(r$estimate[r$method == labels[4]], wald$estimate)
  expect_equal(r$p.value[r$method == labels[4]], wald$p.value)
  expect_identical(out$skipped$method, "sem_ancova")
  expect_match(out$skipped$reason, "The table has that test, `SEM ANCOVA (Wald)`.", fixed = TRUE)
})
