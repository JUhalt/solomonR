# The output of the SEM functions (issue #161, follow-ups from the review of
# #133). None of these changes a result: they change what the prints, the
# errors, and the reports say.

# sem_estimator_data(): the data sets of the estimator tests.
source(test_path("fixtures", "sem-estimator-master.R"), local = TRUE)

printed <- function(x) utils::capture.output(print(x))
# The print from its line on the fit of the model, below those that name the
# estimator and the inference (issue #117).
from_fit <- function(x) {
  out <- printed(x)
  out[-seq_len(which(startsWith(out, "Fit: "))[1] - 1L)]
}

test_that("the prints of fit_solomon_sem() and fit_solomon_sem_latent() results show the estimator", {
  skip_on_cran()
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
  skip_on_cran()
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

# The sentences on the SRMR that the method statement of the equal-variance
# model ends with (issue #161, decided on 2026-11-22).
srmr_method <- paste(
  "As Shi et al. (2022) do for models with free means, the SRMR",
  "counts only the residuals of the variances, since the four mean residuals are 0. It is",
  "therefore the mean, weighted by group size, of the absolute difference between each group's",
  "posttest variance and the common variance, relative to the group's variance. It is the sample",
  "SRMR, an overall effect size of the misfit (Maydeu-Olivares, 2017) that is biased upward,",
  "especially in small samples (Maydeu-Olivares et al., 2018; Shi et al., 2022). No cutoff is",
  "applied to it: the cutoffs of Hu and Bentler (1999) and Shi et al. (2018) come from studies",
  "of factor models."
)
# The references that the report of the equal-variance model adds to those
# of the model with free variances.
srmr_keys <- c("kenny2015", "widaman2003", "shi2022", "maydeuolivares2017", "maydeuolivares2018",
               "hu1999", "shi2018")
# The SRMR of the equal-variance model as the report and the print give it:
# three decimals and, since it is not bounded by 1, its leading zero (APA 7).
srmr_text <- function(x) sprintf("%.3f", x)

test_that("with equal_var = TRUE the report gives the test of the equal-variance constraint and the SRMR, without the CFI and RMSEA", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # An APA p-value, the SRMR, and the estimator's description, computed
  # independently of the package's formatter.
  apa_p <- function(p) if (p < .001) "< .001" else paste("=", sub("^0", "", sprintf("%.3f", p)))
  apa_unit <- srmr_text
  estimator_text <- c(
    MLR = paste(
      "maximum likelihood with a scaled test statistic asymptotically equal to the Yuan-Bentler",
      "statistic (MLR; Yuan & Bentler, 2000)"
    ),
    ML = "maximum likelihood (ML)"
  )
  # The test of the contrasts, which ends the method (issue #117).
  test_text <- c(
    MLR = paste(
      "Standard errors used the unbiased variance of the posttest in each group, with t tests",
      "on Welch-Satterthwaite degrees of freedom (Satterthwaite, 1946; Welch, 1947)."
    ),
    ML = paste(
      "Standard errors used the pooled unbiased variance of the posttest, with t tests on the",
      "number of participants minus four degrees of freedom."
    )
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
    # The SRMR without the mean residuals (see the next test).
    srmr <- lavaan::fitMeasures(fit$fit, "srmr_bentler_nomean")[[1]]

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
      "RMSEA is not recommended with so few degrees of freedom (Kenny et al., 2015). %s %s"
    ), fit$fit@version, estimator_text[[est]], srmr_method, test_text[[est]]), info = est)
    expect_identical(r$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.2f, p %s; the SRMR was %s.",
      if (scaled) "a scaled " else "", stat, apa_p(p), apa_unit(srmr)
    ), info = est)
    # The contrasts follow as before.
    expect_identical(r$results[-1], .four_group_sentences(as.data.frame(fit$effects), 0.95, 2, FALSE),
                     info = est)
    expect_false(any(grepl("CFI|RMSEA", r$results)), info = est)
    expect_false(any(grepl("SRMR", r$results[-1])), info = est)
    # The references are those of the report of the model with free
    # variances, and the seven sources, and no others, in APA order, but for
    # the two sources of the Welch-Satterthwaite test, which ML with equal
    # variances does not use (issue #117). A missing entry is kept as NA,
    # which sort() would otherwise drop.
    added <- gsub("*", "", unname(.solomon_reference_text[srmr_keys]), fixed = TRUE)
    shared <- report_solomon(free)$references
    if (!scaled) shared <- shared[!grepl("^(Satterthwaite|Welch),", shared)]
    expect_identical(sort(r$references, na.last = TRUE), sort(c(shared, added), na.last = TRUE),
                     info = est)
    expect_identical(r$references, .apa_sort(r$references), info = est)
    md <- report_solomon(fit, format = "markdown")
    expect_identical(md$results[1], sprintf(
      "The test of the equal-variance constraint gave %s*\u03c7*\u00b2(3) = %.2f, *p* %s; the SRMR was %s.",
      if (scaled) "a scaled " else "", stat, apa_p(p), apa_unit(srmr)
    ), info = est)
    # digits sets the decimals of the test's statistic; the SRMR keeps three.
    expect_identical(report_solomon(fit, digits = 3)$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.3f, p %s; the SRMR was %s.",
      if (scaled) "a scaled " else "", stat, apa_p(p), apa_unit(srmr)
    ), info = est)

    # The saturated model and the ANCOVA mode are reported and printed as
    # before. The ANCOVA mode has degrees of freedom too, 1 or, with
    # equal_var = TRUE, 2, and its report and print are unchanged (not part
    # of #161).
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
      expect_false(any(grepl("equal-variance|Widaman|Kenny|SRMR|Maydeu|Hu and Bentler|Shi et al",
                             c(ro$method, ro$results))), info = est)
      expect_false(any(grepl("^(Kenny|Widaman|Hu|Maydeu|Shi),", ro$references)), info = est)
      fmo <- other$fitmeasures
      expect_identical(from_fit(other)[1], if (identical(other$mode, "mean")) {
        "Fit: saturated four-group mean structure (df = 0)"
      } else {
        sprintf("Fit: CFI=%.3f, RMSEA=%.3f, SRMR=%.3f; df=%.0f", fmo[["cfi"]], fmo[["rmsea"]],
                fmo[["srmr"]], fmo[["df"]])
      }, info = est)
    }
  }

  # Data with equal variances in the population, where the chi-square is
  # below its degrees of freedom. The baseline chi-square is 0 only up to
  # rounding (1.3e-14 on Windows), and the CFI is 1. Asked for the CFI with
  # its defaults, lavaan 0.7-3 stops with an error on this fit under MLR on
  # Windows (see above), so its fit indices are stored as NA, as on master;
  # the report and the print still give the test and the SRMR, since they
  # ask lavaan for the test's measures and the SRMR only.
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
    srmr <- lavaan::fitMeasures(fit$fit, "srmr_bentler_nomean")[[1]]
    expect_lt(fm[["chisq"]], fm[["df"]])
    r <- suppressWarnings(report_solomon(fit))
    expect_identical(r$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.2f, p %s; the SRMR was %s.",
      if (scaled) "a scaled " else "", fm[[if (scaled) "chisq.scaled" else "chisq"]],
      apa_p(fm[[if (scaled) "pvalue.scaled" else "pvalue"]]), apa_unit(srmr)
    ), info = est)
    expect_identical(from_fit(fit)[1], sprintf(
      "Fit: test of the equal-variance constraint, %schi-square=%.2f, df=3, p=%.3f; SRMR=%.3f",
      if (scaled) "scaled " else "", fm[[if (scaled) "chisq.scaled" else "chisq"]],
      fm[[if (scaled) "pvalue.scaled" else "pvalue"]], srmr
    ), info = est)
    base <- lavaan::fitMeasures(fit$fit, c("baseline.chisq", "baseline.df", "cfi"),
                                fm.args = list(robust = FALSE))
    expect_equal(as.numeric(base[c("baseline.chisq", "baseline.df")]), c(0, 0), info = est)
    expect_identical(base[["cfi"]], 1, info = est)
  }
})

test_that("with equal_var = TRUE the SRMR leaves out the mean residuals, and the print gives the test and the SRMR as the report does", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # The p-value as the print and as the report give it.
  p_print <- function(p) if (p < .001) "p<.001" else sprintf("p=%.3f", p)
  apa_p <- function(p) if (p < .001) "< .001" else paste("=", sub("^0", "", sprintf("%.3f", p)))
  # Unequal group sizes, so that the weights of the groups differ, and
  # missing posttests.
  uneq <- withr::with_seed(1611001, {
    n <- c(18, 60, 30, 45)
    g <- rep(1:4, times = n)
    d <- data.frame(treat = c(1, 0, 1, 0)[g], pretested = c(1, 1, 0, 0)[g],
                    y_post = stats::rnorm(length(g), 50 + c(4, 0, 4, 0)[g], c(8, 10, 12, 9)[g]))
    d$y_post[sample(nrow(d), 10)] <- NA
    d
  })
  for (dn in c("solomon_example", "unequal")) for (est in c("MLR", "ML")) {
    info <- paste(dn, est)
    scaled <- est == "MLR"
    dat <- if (dn == "unequal") uneq else solomon_example
    fit <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                            estimator = est, data = dat))
    fm <- lavaan::fitMeasures(fit$fit, c(
      if (scaled) c("chisq.scaled", "pvalue.scaled") else c("chisq", "pvalue"),
      "srmr", "srmr_bentler_nomean", "srmr_mplus"
    ), fm.args = list(robust = FALSE))

    # The basis. Each group's mean is free, and with one observed variable
    # its maximum likelihood estimate is the group's observed mean, so the
    # four mean residuals are 0, up to the convergence of the fit.
    res <- lavaan::lavResiduals(fit$fit, type = "cor.bentler")
    expect_lt(max(abs(vapply(res, function(r) r$mean[[1]], 1))), 1e-5, label = info)
    # Without them, the SRMR is the mean, weighted by group size, of
    # |s2_g - v| / s2_g, with s2_g each group's variance (divisor n_g) and v
    # the common variance, their weighted mean.
    obs <- dat[!is.na(dat$y_post), ]
    cell <- interaction(obs$pretested, obs$treat)
    n_g <- tapply(obs$y_post, cell, length)
    s2_g <- tapply(obs$y_post, cell, function(y) mean((y - mean(y))^2))
    v <- sum(n_g * s2_g) / sum(n_g)
    expect_equal(fm[["srmr_bentler_nomean"]], sum(n_g / sum(n_g) * abs(s2_g - v) / s2_g),
                 tolerance = 1e-5, info = info)
    # lavaan's default SRMR counts the four mean residuals, so it is that SRMR
    # divided by sqrt(2). fit_solomon_sem() stores it unless lavaan stops with
    # an error when asked for the CFI, RMSEA, and SRMR, and then stores NA for
    # all three; for one data set, which of the two depends on the platform.
    expect_equal(fm[["srmr"]], fm[["srmr_bentler_nomean"]] / sqrt(2), tolerance = 1e-5, info = info)
    stored <- fit$fitmeasures
    asked <- try(suppressWarnings(lavaan::fitMeasures(fit$fit, c("cfi", "rmsea", "srmr"))),
                 silent = TRUE)
    if (inherits(asked, "try-error")) {
      expect_true(all(is.na(unlist(stored[c("cfi", "rmsea", "srmr")]))), info = info)
    } else {
      expect_equal(stored[["srmr"]], fm[["srmr"]], info = info)
    }
    # lavaan's Mplus variant standardizes each mean by the sample and by the
    # model standard deviation, so its mean residuals are not 0 and change
    # with the origin of the posttest scale; the chi-square and the SRMR
    # without the mean residuals do not.
    shifted <- dat
    shifted$y_post <- shifted$y_post + 100
    fit100 <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                               estimator = est, data = shifted))
    fm100 <- lavaan::fitMeasures(fit100$fit, names(fm), fm.args = list(robust = FALSE))
    expect_equal(fm100[c(1, 4)], fm[c(1, 4)], tolerance = 1e-5, info = info)
    expect_gt(abs(fm100[["srmr_mplus"]] - fm[["srmr_mplus"]]), 0.1)

    # The print gives the test (scaled under MLR) and the SRMR without the
    # mean residuals, with no CFI or RMSEA, and the report the same values.
    out <- printed(fit)
    expect_identical(from_fit(fit)[1:3], c(
      sprintf("Fit: test of the equal-variance constraint, %schi-square=%.2f, df=3, %s; SRMR=%.3f",
              if (scaled) "scaled " else "", fm[[1]], p_print(fm[[2]]), fm[["srmr_bentler_nomean"]]),
      "CFI and RMSEA are not shown for this model; see ?fit_solomon_sem.",
      ""
    ), info = info)
    expect_false(any(grepl("CFI=|RMSEA=", out)), info = info)
    expect_identical(suppressWarnings(report_solomon(fit))$results[1], sprintf(
      "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.2f, p %s; the SRMR was %s.",
      if (scaled) "a scaled " else "", fm[[1]], apa_p(fm[[2]]), srmr_text(fm[["srmr_bentler_nomean"]])
    ), info = info)
    # A result saved before the estimator was stored reads it from the
    # model; a result without the model cannot give the test.
    old <- fit
    old$estimator <- NULL
    expect_identical(printed(old), out, info = info)
    no_fit <- fit
    no_fit$fit <- NULL
    above <- out[seq_len(length(out) - length(from_fit(fit)))]
    expect_identical(printed(no_fit), c(above, c(
      "Fit: equal posttest variances, df=3; the test of the constraint and the SRMR",
      "need lavaan and the lavaan model in `fit`.",
      ""
    ), from_fit(fit)[-(1:3)]), info = info)
  }
})

test_that("with equal_var = TRUE, when lavaan cannot compute the SRMR the report and the print say so", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # lavaan computed this SRMR in every fit checked for #161, among them the
  # fits whose stored CFI, RMSEA, and SRMR are NA, so its failure is
  # simulated: an error, a missing value, and values that are not finite.
  failures <- list(error = function(fit) stop("no SRMR"), missing = function(fit) NA_real_,
                   not_a_number = function(fit) NaN, infinite = function(fit) Inf)
  for (est in c("MLR", "ML")) {
    scaled <- est == "MLR"
    fit <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                            estimator = est, data = solomon_example))
    fm <- lavaan::fitMeasures(fit$fit, if (scaled) c("chisq.scaled", "pvalue.scaled") else
      c("chisq", "pvalue"))
    for (failure in names(failures)) {
      info <- paste(est, failure)
      with_mocked_bindings({
        expect_identical(report_solomon(fit)$results[1], sprintf(
          "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = %.2f, p = %s; lavaan could not compute the SRMR.",
          if (scaled) "a scaled " else "", fm[[1]], sub("^0", "", sprintf("%.3f", fm[[2]]))
        ), info = info)
        expect_identical(report_solomon(fit, format = "markdown")$results[1], sprintf(
          "The test of the equal-variance constraint gave %s*\u03c7*\u00b2(3) = %.2f, *p* = %s; lavaan could not compute the SRMR.",
          if (scaled) "a scaled " else "", fm[[1]], sub("^0", "", sprintf("%.3f", fm[[2]]))
        ), info = info)
        expect_identical(from_fit(fit)[1], sprintf(
          "Fit: test of the equal-variance constraint, %schi-square=%.2f, df=3, p=%.3f; SRMR could not be computed",
          if (scaled) "scaled " else "", fm[[1]], fm[[2]]
        ), info = info)
      }, .sem_srmr_nomean = failures[[failure]])
    }
  }
})

test_that("with equal_var = TRUE, when lavaan cannot compute the test of the constraint the report and the print say so", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # The measures that lavaan returns are replaced: a test whose statistic,
  # degrees of freedom, or p-value is missing or not finite, with and
  # without the SRMR; and a test with p < .001 and an SRMR above 1, which
  # keeps its leading digit (review 4 of #161).
  srmr <- 0.30534
  untested <- list(
    chisq = c(chisq = NA, df = 3, pvalue = NA, srmr = srmr),
    chisq_only = c(chisq = NaN, df = 3, pvalue = 0.2, srmr = srmr),
    df_only = c(chisq = 4.5, df = NA, pvalue = 0.2, srmr = srmr),
    pvalue_only = c(chisq = 4.5, df = 3, pvalue = NA, srmr = srmr),
    neither = c(chisq = NA, df = 3, pvalue = NA, srmr = NA)
  )
  for (est in c("MLR", "ML")) {
    scaled <- est == "MLR"
    test <- paste0(if (scaled) "scaled " else "", "test of the equal-variance constraint")
    fit <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                            estimator = est, data = solomon_example))
    for (case in names(untested)) {
      info <- paste(est, case)
      with_mocked_bindings({
        report <- if (case == "neither") {
          sprintf("Neither the %s nor the SRMR could be computed by lavaan.", test)
        } else {
          sprintf("The %s could not be computed by lavaan; the SRMR was 0.305.", test)
        }
        expect_identical(report_solomon(fit)$results[1], report, info = info)
        expect_identical(report_solomon(fit, format = "markdown")$results[1], report, info = info)
        expect_identical(from_fit(fit)[1:2], c(
          sprintf("Fit: lavaan could not compute the %s (df=3); %s", test,
                  if (case == "neither") "SRMR could not be computed" else "SRMR=0.305"),
          "CFI and RMSEA are not shown for this model; see ?fit_solomon_sem."
        ), info = info)
      }, .sem_constraint_measures = function(fit, scaled) untested[[case]])
    }
    with_mocked_bindings({
      expect_identical(report_solomon(fit)$results[1], sprintf(
        "The test of the equal-variance constraint gave %s\u03c7\u00b2(3) = 30.00, p < .001; the SRMR was 2.641.",
        if (scaled) "a scaled " else ""
      ), info = est)
      expect_identical(from_fit(fit)[1], sprintf(
        "Fit: test of the equal-variance constraint, %schi-square=30.00, df=3, p<.001; SRMR=2.641",
        if (scaled) "scaled " else ""
      ), info = est)
    }, .sem_constraint_measures = function(fit, scaled) {
      c(chisq = 30, df = 3, pvalue = 1e-6, srmr = 2.6414)
    })
  }
})

test_that("with equal_var = TRUE and very small groups under MLR, lavaan cannot scale the test, and the report and the print say so", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  # Posttests observed in groups of 3, 4, 39, and 8 (review 4 of #161).
  tiny <- withr::with_seed(1611104, {
    n <- c(3, 5, 40, 8)
    g <- rep(1:4, times = n)
    sds <- c(1, 6, 2, 3)
    d <- data.frame(treat = c(1, 0, 1, 0)[g], pretested = c(1, 1, 0, 0)[g],
                    y_post = 20 + c(3, 0, 2, 1)[g] + sds[g] * stats::rnorm(length(g)))
    d$y_post[sample(nrow(d), 2)] <- NA
    d
  })
  obs <- tiny[!is.na(tiny$y_post), ]
  expect_identical(as.vector(table(obs$treat, obs$pretested)), c(8L, 39L, 4L, 3L))
  fit <- suppressWarnings(fit_solomon_sem(y_post, treat, pretested, equal_var = TRUE,
                                          estimator = "MLR", data = tiny))
  fm <- lavaan::fitMeasures(fit$fit, c("chisq", "chisq.scaled", "pvalue.scaled",
                                       "srmr_bentler_nomean"))
  if (is.finite(fm[["chisq.scaled"]])) {
    skip(paste("lavaan", fit$fit@version, "computes the scaled test of these groups"))
  }
  # lavaan computes the unscaled test and the SRMR, which, with one group's
  # variance far below the common variance, exceeds 1.
  expect_true(is.finite(fm[["chisq"]]))
  expect_gt(fm[["srmr_bentler_nomean"]], 1)
  expect_identical(suppressWarnings(report_solomon(fit))$results[1], sprintf(
    "The scaled test of the equal-variance constraint could not be computed by lavaan; the SRMR was %s.",
    srmr_text(fm[["srmr_bentler_nomean"]])
  ))
  expect_identical(from_fit(fit)[1], sprintf(
    "Fit: lavaan could not compute the scaled test of the equal-variance constraint (df=3); SRMR=%.3f",
    fm[["srmr_bentler_nomean"]]
  ))
  expect_false(any(grepl("NA", c(from_fit(fit)[1], suppressWarnings(report_solomon(fit))$results[1]))))
})
