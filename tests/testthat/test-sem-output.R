# The output of the SEM functions (issue #161, follow-ups from the review of
# #133). None of these changes a result: they change what the prints, the
# errors, and the reports say.

# sem_estimator_data(): the data sets of the estimator tests.
source(test_path("fixtures", "sem-estimator-master.R"), local = TRUE)

printed <- function(x) utils::capture.output(print(x))

test_that("the prints of fit_solomon_sem() and fit_solomon_sem_latent() results show the estimator", {
  skip_if_not_installed("lavaan")
  # As the print of invariance_solomon() does: the name in upper case.
  for (est in c("MLR", "ML")) {
    for (ancova in c(FALSE, TRUE)) {
      info <- paste(est, ancova)
      fit <- fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = ancova,
                             estimator = tolower(est), data = solomon_example)
      out <- printed(fit)
      expect_identical(out[2], paste("Estimator:", est), info = info)
      expect_identical(sum(startsWith(out, "Estimator")), 1L, info = info)
      # A result saved before fit_solomon_sem() stored the name (#133): the
      # name is read from the lavaan model, as report_solomon() reads it.
      old <- fit
      old$estimator <- NULL
      expect_identical(printed(old), out, info = info)
      # A stored name with names of its own, as an earlier version kept it.
      named <- fit
      named$estimator <- c(est = tolower(est))
      expect_identical(printed(named), out, info = info)
      # A result without its model gives the stored name; without either,
      # the print shows no estimator and is otherwise the same.
      no_fit <- fit
      no_fit$fit <- NULL
      expect_identical(printed(no_fit), out, info = info)
      no_fit$estimator <- NULL
      expect_identical(printed(no_fit), out[-2], info = info)
    }
  }

  d <- sem_estimator_data()$four
  items <- paste0("y", 1:4)
  for (est in c("MLR", "ML")) {
    lat <- fit_solomon_sem_latent(d, items, d$treat, d$pretested, estimator = tolower(est),
                                  check_invariance = FALSE)
    out <- printed(lat)
    expect_identical(out[1:2], c("Solomon SEM (latent)", paste("Estimator:", est)), info = est)
    expect_identical(sum(startsWith(out, "Estimator")), 1L, info = est)
    expect_identical(utils::capture.output(summary(lat)), out, info = est)
    old <- lat
    old$settings$estimator <- NULL
    expect_identical(printed(old), out, info = est)
    no_fit <- lat
    no_fit$fit <- NULL
    expect_identical(printed(no_fit), out, info = est)
    no_fit$settings$estimator <- NULL
    expect_identical(printed(no_fit), out[-2], info = est)
  }

  # A latent fit that an earlier version made with another estimator, made
  # here by passing the name to lavaan unchecked, as that version did: the
  # stored name is shown; without it, lavaan's options name no estimator
  # that the package recognizes, and none is shown.
  gls <- with_mocked_bindings(
    suppressWarnings(fit_solomon_sem_latent(d, items, d$treat, d$pretested, estimator = "GLS",
                                            check_invariance = FALSE)),
    .check_sem_estimator = function(estimator, fun) estimator
  )
  expect_identical(printed(gls)[2], "Estimator: GLS")
  gls$settings$estimator <- NULL
  expect_false(any(startsWith(printed(gls), "Estimator")))
})

test_that("report_solomon() of a latent result without its model stops with a message", {
  skip_if_not_installed("lavaan")
  # As a fit_solomon_sem() result without its model has done since #133.
  # Before, the report failed inside lavaan.
  d <- sem_estimator_data()$four
  items <- paste0("y", 1:4)
  lat <- fit_solomon_sem_latent(d, items, d$treat, d$pretested, pre_items = c("p1", "p2", "p3"),
                                ancova = TRUE, check_invariance = FALSE)
  no_fit <- lat
  no_fit$fit <- NULL
  not_lavaan <- lat
  not_lavaan$fit <- lat$fitmeasures_post
  for (stripped in list(no_fit, not_lavaan)) {
    expect_error(report_solomon(stripped), paste(
      "report_solomon() needs the lavaan model that fit_solomon_sem_latent() stores in `fit`:",
      "it reads the lavaan version, the indicators and constraints, the group sizes, and the",
      "global fit from it and checks the estimator against it. This result does not hold that",
      "model; fit it again with fit_solomon_sem_latent()."
    ), fixed = TRUE)
    # The print and tidy() do not need the model.
    expect_identical(printed(stripped), printed(lat))
    expect_identical(tidy(stripped), tidy(lat))
  }
  # A result that holds the model under its name before 1.0.0, `fit_post`,
  # is still reported.
  old <- lat
  names(old)[names(old) == "fit"] <- "fit_post"
  expect_identical(report_solomon(old), report_solomon(lat))
})

test_that("with equal_var = TRUE the report gives the test of the equal-variance constraint, without the CFI and RMSEA", {
  skip_if_not_installed("lavaan")
  # An APA p-value and the estimator's description, computed independently
  # of the package's formatter.
  apa_p <- function(p) if (p < .001) "< .001" else paste("=", sub("^0", "", sprintf("%.3f", p)))
  estimator_text <- c(
    MLR = paste(
      "maximum likelihood with Huber-White robust standard errors and a scaled test statistic",
      "asymptotically equal to the Yuan-Bentler statistic (MLR; Yuan & Bentler, 2000)"
    ),
    ML = "maximum likelihood (ML)"
  )
  for (est in c("MLR", "ML")) {
    scaled <- est == "MLR"
    # lavaan warns when the model is fitted that the robust CFI is NA, as on
    # master.
    fit <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                            estimator = est, data = solomon_example))
    free <- fit_solomon_sem(y_post, treat, pretested, estimator = est, data = solomon_example)
    # The basis is checked with lavaan's standard fit measures only (robust =
    # FALSE). The model is fitted by full-information maximum likelihood,
    # and lavaan then also computes robust versions of the CFI, whose
    # correction for the baseline model divides a quantity that should be 0
    # by that model's 0 degrees of freedom. That warns when the quantity is
    # exactly 0 and stops with an error when rounding leaves it slightly
    # away from 0, which depends on the platform. The report asks for none
    # of these.
    fm <- lavaan::fitMeasures(fit$fit, c(
      "chisq", "df", "pvalue", "chisq.scaled", "df.scaled", "pvalue.scaled", "baseline.chisq",
      "baseline.df", "cfi", "logl"
    ), fm.args = list(robust = FALSE))
    stat <- fm[[if (scaled) "chisq.scaled" else "chisq"]]
    p <- fm[[if (scaled) "pvalue.scaled" else "pvalue"]]

    # The basis of the report. The model's chi-square is the likelihood
    # ratio test of the constraint against the model with free variances,
    # and under MLR its scaled chi-square is the scaled difference test
    # (Satorra & Bentler, 2001) of the two fits.
    expect_identical(fm[["df"]], 3, info = est)
    expect_equal(fm[["chisq"]], 2 * (lavaan::fitMeasures(free$fit, "logl")[[1]] - fm[["logl"]]),
                 info = est)
    lrt <- lavaan::lavTestLRT(free$fit, fit$fit,
                              method = if (scaled) "satorra.bentler.2001" else "standard")
    expect_equal(lrt[2, "Chisq diff"], stat, info = est)
    expect_equal(lrt[2, "Pr(>Chisq)"], p, info = est)
    # lavaan's baseline model is the model with free variances, with a
    # chi-square of 0 on 0 degrees of freedom, so the CFI is 0 here, where
    # the chi-square exceeds its degrees of freedom. lavaan computes that
    # chi-square, so it is 0 only up to rounding on some data (see below).
    expect_equal(as.numeric(fm[c("baseline.chisq", "baseline.df")]), c(0, 0), info = est)
    expect_gt(fm[["chisq"]], fm[["df"]])
    expect_identical(fm[["cfi"]], 0, info = est)

    r <- report_solomon(fit)
    expect_identical(r$method, sprintf(paste(
      "A four-group mean-structure structural equation model, with the posttest variances",
      "constrained to be equal across the groups, estimated the posttest means of the Solomon",
      "groups. It was fitted with lavaan (Version %s; Rosseel, 2012) by %s. The model's",
      "chi-square test compares it with the same model with a separate posttest variance in",
      "each group, so it tests the equal-variance constraint. The CFI and RMSEA are not",
      "reported: with one observed variable, the CFI's baseline model is that model with",
      "separate variances, an improper comparison model (Widaman & Thompson, 2003), and the",
      "RMSEA is not recommended with so few degrees of freedom (Kenny et al., 2015)."
    ), fit$fit@version, estimator_text[[est]]), info = est)
    expect_identical(r$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.2f, p %s.",
      if (scaled) "a scaled " else "", stat, apa_p(p)
    ), info = est)
    # The contrasts follow as before.
    expect_identical(r$results[-1], .four_group_sentences(as.data.frame(fit$effects), 0.95, 2, FALSE),
                     info = est)
    expect_false(any(grepl("CFI|RMSEA|SRMR", r$results)), info = est)
    # The references are those of the report of the model with free
    # variances, and the two sources, and no others, in APA order. A missing
    # entry is kept as NA, which sort() would otherwise drop.
    added <- gsub("*", "", unname(.solomon_reference_text[c("kenny2015", "widaman2003")]),
                  fixed = TRUE)
    expect_identical(sort(r$references, na.last = TRUE),
                     sort(c(report_solomon(free)$references, added), na.last = TRUE), info = est)
    expect_identical(r$references, .apa_sort(r$references), info = est)
    md <- report_solomon(fit, format = "markdown")
    expect_identical(md$results[1], sprintf(
      "The test of the equal-variance constraint gave %s*\u03c7*\u00b2(3) = %.2f, *p* %s.",
      if (scaled) "a scaled " else "", stat, apa_p(p)
    ), info = est)
    # digits sets the decimals of the test's statistic.
    expect_identical(report_solomon(fit, digits = 3)$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.3f, p %s.",
      if (scaled) "a scaled " else "", stat, apa_p(p)
    ), info = est)

    # The saturated model and the ANCOVA mode are reported as before. The
    # ANCOVA mode has degrees of freedom too, 1 or, with equal_var = TRUE, 2,
    # and its report is unchanged (not part of #161).
    others <- list(
      free,
      fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = TRUE, estimator = est,
                      data = solomon_example),
      fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = TRUE, equal_var = TRUE,
                      estimator = est, data = solomon_example)
    )
    expect_identical(as.numeric(lavaan::fitMeasures(others[[3]]$fit, "df")), 2, info = est)
    for (other in others) {
      ro <- report_solomon(other)
      expect_false(any(grepl("equal-variance|Widaman|Kenny", c(ro$method, ro$results))), info = est)
      expect_false(any(startsWith(ro$references, "Kenny") | startsWith(ro$references, "Widaman")),
                   info = est)
    }
  }

  # Data with equal variances in the population, where the chi-square is
  # below its degrees of freedom. The baseline chi-square is 0 only up to
  # rounding (1.3e-14 on Windows), and the CFI is 1. Asked for the CFI with
  # its defaults, lavaan 0.7-3 stops with an error on this fit under MLR on
  # Windows (see above), so its fit indices are stored and printed as NA, as
  # on master; the report still gives the test, since it asks lavaan for the
  # test's measures only.
  d <- withr::with_seed(7004, {
    g <- rep(1:4, each = 30)
    treat <- c(1, 0, 1, 0)[g]
    data.frame(treat = treat, pretested = c(1, 1, 0, 0)[g],
               y_post = stats::rnorm(120, 10 + treat, 3))
  })
  for (est in c("MLR", "ML")) {
    scaled <- est == "MLR"
    fit <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                            estimator = est, data = d))
    fm <- lavaan::fitMeasures(fit$fit, c("chisq", "df", "pvalue", "chisq.scaled",
                                         "pvalue.scaled"))
    expect_lt(fm[["chisq"]], fm[["df"]])
    r <- suppressWarnings(report_solomon(fit))
    expect_identical(r$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.2f, p %s.",
      if (scaled) "a scaled " else "", fm[[if (scaled) "chisq.scaled" else "chisq"]],
      apa_p(fm[[if (scaled) "pvalue.scaled" else "pvalue"]])
    ), info = est)
    base <- lavaan::fitMeasures(fit$fit, c("baseline.chisq", "baseline.df", "cfi"),
                                fm.args = list(robust = FALSE))
    expect_equal(as.numeric(base[c("baseline.chisq", "baseline.df")]), c(0, 0), info = est)
    expect_identical(base[["cfi"]], 1, info = est)
  }
})
