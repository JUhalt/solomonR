# Participants left out of fit_solomon_glm() because a covariate is missing
# (issue #193).
#
# A participant who has the posttest and every other variable of the model
# but lacks a covariate is left out, as before; the fit now says so: a
# classed warning, `solomonR_missing_covariate_warning`, naming how many,
# the covariates, and the groups; the counts in `n_missing_covariate` and
# `missing_covariates`; a block in the print and the summary; and a sentence
# in the design statement of report_solomon(). The participants counted are
# those whom only a covariate keeps out of the model, as
# `n_missing_pretest` counts those whom only the pretest keeps out. The
# estimates do not change; the records of issue #193 compare a battery of
# calls with master (4f9df77). No random numbers are drawn.

mc_data <- function() {
  d <- solomon_example
  d$z <- seq_len(nrow(d)) / 10
  d$g <- factor(rep(c("a", "b", "c"), length.out = nrow(d)))
  d
}

mc_na <- function(x, rows) {
  x[rows] <- NA
  x
}

# The classes of the warnings that evaluating `expr` gives, and its value.
mc_capture <- function(expr) {
  classes <- character(0)
  messages <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    classes <<- c(classes, class(w)[1])
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, classes = classes, messages = messages)
}

mc_fit <- function(d, ...) {
  fit_solomon_glm(y_post, treat, pretested, y_pre, data = d, ...)
}

mc_class <- "solomonR_missing_covariate_warning"
mc_groups <- c("pretested treatment", "pretested control", "unpretested treatment",
               "unpretested control")

test_that("a missing covariate of a pretested participant gives the classed warning", {
  d <- mc_data()
  d$z <- mc_na(d$z, 5)
  expect_warning(fit <- mc_fit(d, covariates = "z"), class = mc_class)
  r <- mc_capture(mc_fit(d, covariates = "z"))
  expect_identical(r$classes, mc_class)
  expect_match(r$messages, "^1 participant\\(s\\) who have a posttest and every other variable")
  expect_match(r$messages, "because a covariate is missing (z): 1 in the pretested treatment group.",
               fixed = TRUE)
  expect_match(r$messages, "does not depend on the posttest", fixed = TRUE)
  expect_match(r$messages, "Groenwold et al., 2012", fixed = TRUE)
  expect_match(r$messages, "\"Participants with a missing covariate\" in ?fit_solomon_glm",
               fixed = TRUE)
  expect_identical(fit$n_missing_covariate, stats::setNames(c(1L, 0L, 0L, 0L), mc_groups))
  expect_identical(fit$missing_covariates, c(z = 1L))
  # A covariate that no one lacks is not listed.
  fit <- suppressWarnings(mc_fit(d, covariates = c("g", "z")))
  expect_identical(fit$missing_covariates, c(z = 1L))
})

test_that("a missing covariate of an unpretested participant gives the classed warning", {
  d <- mc_data()
  d$z <- mc_na(d$z, 61)
  r <- mc_capture(mc_fit(d, covariates = "z"))
  expect_identical(r$classes, mc_class)
  expect_match(r$messages, "(z): 1 in the unpretested treatment group.", fixed = TRUE)
  expect_identical(r$value$n_missing_covariate, stats::setNames(c(0L, 0L, 1L, 0L), mc_groups))
})

test_that("the counts are the participants the model loses to the covariate", {
  d <- mc_data()
  d$y_post <- mc_na(d$y_post, c(10, 70))
  d$z <- mc_na(d$z, c(20, 80, 10))
  d$g <- mc_na(d$g, c(80, 90))
  r <- mc_capture(mc_fit(d, covariates = c("z", "g")))
  fit <- r$value
  complete <- suppressWarnings(mc_fit(mc_data(), covariates = c("z", "g")))
  # Participant 10 lacks the posttest as well, and is not counted.
  expect_identical(sum(fit$n_missing_covariate), 3L)
  expect_identical(stats::nobs(complete$model) - stats::nobs(fit$model), 5L)
  expect_identical(stats::nobs(complete$model) - 2L - stats::nobs(fit$model),
                   sum(fit$n_missing_covariate))
  expect_identical(fit$n_missing_covariate, stats::setNames(c(1L, 0L, 2L, 0L), mc_groups))
  expect_identical(fit$missing_covariates, c(z = 2L, g = 2L))
  expect_match(r$messages, "^3 participant\\(s\\)")
  expect_match(r$messages, "(z for 2 and g for 2): 1 in the pretested treatment group and 2 in the unpretested treatment group.",
               fixed = TRUE)
})

test_that("nothing is said when no participant is lost to a covariate", {
  d <- mc_data()
  r <- mc_capture(mc_fit(d, covariates = c("z", "g")))
  expect_identical(r$classes, character(0))
  expect_identical(r$value$n_missing_covariate, stats::setNames(integer(4), mc_groups))
  expect_identical(r$value$missing_covariates, stats::setNames(integer(0), character(0)))
  expect_false(any(grepl("missing covariate", utils::capture.output(print(r$value)))))
  expect_false(any(grepl("covariate was missing", format(report_solomon(r$value)$design))))

  # A participant without the posttest is not in the model whatever the
  # covariate, so they are not counted.
  d$y_post <- mc_na(d$y_post, 10)
  d$z <- mc_na(d$z, 10)
  r <- mc_capture(mc_fit(d, covariates = "z"))
  expect_identical(r$classes, character(0))
  expect_identical(sum(r$value$n_missing_covariate), 0L)

  # Without covariates, the elements are NULL.
  fit <- mc_fit(mc_data())
  expect_null(fit$n_missing_covariate)
  expect_null(fit$missing_covariates)
  expect_true(all(c("n_missing_covariate", "missing_covariates") %in% names(fit)))
})

test_that("missing_pretest decides whom a covariate alone keeps out", {
  # Participant 5 lacks both the pretest and the covariate; participant 9
  # lacks the pretest only.
  d <- mc_data()
  d$y_pre <- mc_na(d$y_pre, c(5, 9))
  d$z <- mc_na(d$z, 5)

  # Under "drop", the pretest keeps participant 5 out with the covariate or
  # without it: the pretest's warning counts them, and this one is not given.
  r <- mc_capture(mc_fit(d, covariates = "z"))
  expect_identical(r$classes, "solomonR_missing_pretest_warning")
  expect_identical(sum(r$value$n_missing_covariate), 0L)

  # Under "indicator", which would keep participant 5 with the covariate,
  # the covariate alone keeps them out.
  # (Model-based covariance: under HC3 the one participant kept without a
  # pretest, at leverage 1, adds the warning of "HC3 at leverage 1".)
  r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = "indicator", robust = "none"))
  expect_setequal(r$classes, c("solomonR_missing_pretest_warning", mc_class))
  expect_identical(r$value$n_missing_covariate, stats::setNames(c(1L, 0L, 0L, 0L), mc_groups))
  expect_identical(sum(r$value$n_missing_pretest), 1L)
  expect_identical(stats::nobs(r$value$model), 119L)

  # A participant who lacks only the covariate is counted under either
  # handling.
  d <- mc_data()
  d$y_pre <- mc_na(d$y_pre, 9)
  d$z <- mc_na(d$z, 5)
  for (handling in c("drop", "indicator")) {
    r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = handling, robust = "none"))
    expect_setequal(r$classes, c("solomonR_missing_pretest_warning", mc_class))
    expect_identical(sum(r$value$n_missing_covariate), 1L)
  }
})

test_that("the print, the summary, and the report give the numbers", {
  d <- mc_data()
  d$z <- mc_na(d$z, c(5, 61))
  fit <- suppressWarnings(mc_fit(d, covariates = "z"))
  for (out in list(utils::capture.output(print(fit)),
                   utils::capture.output(print(summary(fit))))) {
    at <- match("Participants left out for a missing covariate", out)
    expect_false(is.na(at))
    expect_identical(out[at - 1L], "")
    block <- paste(trimws(out[at + seq_len(5L)]), collapse = " ")
    expect_match(block, "2 participants who had a posttest and every other variable of the")
    expect_match(block, "(z): 1 in the pretested treatment group and 1 in the", fixed = TRUE)
    expect_match(block, "Groenwold et al., 2012", fixed = TRUE)
  }
  rep <- report_solomon(fit)
  design <- paste(rep$design, collapse = " ")
  expect_match(design, paste(
    "In addition, 2 participants who had a posttest were not analyzed because a covariate",
    "was missing (z): 1 in the pretested treatment group and 1 in the unpretested treatment",
    "group. Leaving them out assumes"
  ), fixed = TRUE)
  expect_identical(length(rep$design), 2L)
  expect_true(any(grepl("^Groenwold, R. H. H.", rep$references)))
  # The sentence comes before the attrition sentence of design$randomized.
  rep <- report_solomon(fit, design = list(randomized = rep(30, 4)))
  expect_match(rep$design[2], "^In addition, 2 participants")
  expect_match(rep$design[3], "^Of 30, 30, 30, and 30 participants assigned")
})

test_that("the several-treatment path warns, prints, and reports the same way", {
  m <- mai2020
  m$gender[c(1, 2, 150)] <- NA
  fit_call <- function(...) {
    fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                    covariates = "gender", data = m, ...)
  }
  r <- mc_capture(fit_call())
  expect_true(mc_class %in% r$classes)
  fit <- r$value
  expect_s3_class(fit, "solomon_ngroup")
  groups <- c(paste("pretested", c("RP", "GS", "Control")),
              paste("unpretested", c("RP", "GS", "Control")))
  lost <- !is.na(m$post_behavior) & is.na(m$gender) &
    (m$pretested == 0L | !is.na(m$pre_behavior))
  expected <- vapply(seq_along(groups), function(i) {
    sum(lost & paste(ifelse(m$pretested == 1L, "pretested", "unpretested"), m$condition) ==
          groups[i])
  }, integer(1))
  expect_identical(fit$n_missing_covariate, stats::setNames(expected, groups))
  expect_identical(sum(expected), 1L)
  expect_match(r$messages[r$classes == mc_class], "(gender): 1 in the pretested Control group.",
               fixed = TRUE)
  out <- utils::capture.output(print(fit))
  expect_true("Participants left out for a missing covariate" %in% out)
  design <- paste(report_solomon(fit)$design, collapse = " ")
  expect_match(design, "In addition, 1 participant who had a posttest was not analyzed",
               fixed = TRUE)

  # A pretested participant in RP who lacks both the pretest and the
  # covariate is counted under "indicator" only.
  both <- which(m$pretested == 1L & m$condition == "RP" & !is.na(m$pre_behavior) &
                  !is.na(m$post_behavior) & !is.na(m$gender))[1]
  m$pre_behavior[both] <- NA
  m$gender[both] <- NA
  drop <- suppressWarnings(fit_call())
  ind <- suppressWarnings(fit_call(missing_pretest = "indicator", robust = "none"))
  expect_identical(drop$n_missing_covariate, stats::setNames(expected, groups))
  expect_identical(ind$n_missing_covariate,
                   stats::setNames(expected + (groups == "pretested RP"), groups))
})

test_that("the estimates are those of the fit to the participants analyzed", {
  d <- mc_data()
  d$z <- mc_na(d$z, c(5, 61))
  fit <- suppressWarnings(mc_fit(d, covariates = "z"))
  sub <- mc_fit(d[-c(5, 61), ], covariates = "z")
  expect_equal(fit$effects, sub$effects, tolerance = 1e-10)
  expect_equal(fit$coefficients, sub$coefficients, tolerance = 1e-10)
})
