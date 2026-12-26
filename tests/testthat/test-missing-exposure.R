# Participants left out of fit_solomon_glm() because the exposure is missing
# (issue #206).
#
# The model leaves out a participant without an exposure, as before; the fit
# now says so as it does for a missing covariate (issue #193;
# test-missing-covariate.R): a classed warning,
# `solomonR_missing_exposure_warning`; the counts `n_missing_exposure` (by
# group) and `missing_exposure_also` (what else those participants lack); a
# block in the print and the summary; and a sentence in the design statement
# of report_solomon(). A pretested participant who lacks both the pretest
# and the exposure gets a warning of their own,
# `solomonR_missing_pretest_exposure_warning`, and is in
# `missing_pretest_exposure_rows`; `missing_pretest_exposure_covariate` says
# how many of them lack a covariate too. Every participant left out who has a
# posttest, and whose condition and pretesting are recorded, is counted once.
# The estimates do not change; the records of issue #206 compare a battery of
# calls with master (e33adfb).
#
# The counts and exposures are drawn once, with seeds 2060002 (four groups)
# and 2060003 (six groups).

me_na <- function(x, rows) {
  x[rows] <- NA
  x
}

# solomon_example with a count, an exposure, and two covariates. Its rows 1
# to 30 are the pretested treatment group, 31 to 60 the pretested control
# group, 61 to 90 the unpretested treatment group, and 91 to 120 the
# unpretested control group.
me_data <- function() {
  d <- solomon_example
  n <- nrow(d)
  withr::with_seed(2060002, {
    d$days <- round(stats::runif(n, 5, 15), 1)
    d$visits <- stats::rpois(n, d$days * exp(-0.5 + 0.3 * d$treat + 0.02 * (d$y_post - 50)))
    d$z <- round(stats::rnorm(n), 2)
  })
  d$g <- factor(rep(c("a", "b", "c"), length.out = n))
  d
}

# mai2020 in the same columns, with the posttests it lacks filled in, so that
# a test decides what is missing.
me_six <- function() {
  m <- mai2020
  n <- nrow(m)
  withr::with_seed(2060003, {
    days <- round(stats::runif(n, 5, 15), 1)
    out <- data.frame(
      visits = stats::rpois(n, 0.4 * days), treat = m$condition, pretested = m$pretested,
      y_pre = ifelse(m$pretested == 1L, round(stats::rnorm(n, 3), 1), NA), days = days,
      z = round(stats::rnorm(n), 2)
    )
  })
  out$g <- factor(rep(c("a", "b", "c"), length.out = n))
  out
}

me_fit <- function(d, ...) {
  fit_solomon_glm(visits, treat, pretested, y_pre, exposure = days, family = stats::poisson(),
                  data = d, ...)
}

# The value of `expr`, and the classes and the messages of its warnings.
me_capture <- function(expr) {
  classes <- character(0)
  messages <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    classes <<- c(classes, class(w)[1])
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, classes = classes, messages = stats::setNames(messages, classes))
}

# Printed output, or report sentences, as one line.
me_flat <- function(x) gsub("\\s+", " ", paste(trimws(x), collapse = " "))
me_print <- function(x) me_flat(utils::capture.output(print(x)))
me_design <- function(fit, ...) me_flat(report_solomon(fit, ...)$design)
me_results <- function(fit) me_flat(report_solomon(fit)$results)

me_class <- "solomonR_missing_exposure_warning"
me_both <- "solomonR_missing_pretest_exposure_warning"
me_pre <- "solomonR_missing_pretest_warning"
me_cov <- "solomonR_missing_covariate_warning"
me_assign <- "solomonR_missing_assignment_warning"
me_pre_cov <- "solomonR_missing_pretest_covariate_warning"
me_elements <- c("n_missing_exposure", "missing_exposure_also", "missing_pretest_exposure_rows",
                 "missing_pretest_exposure_covariate")
me_groups <- c("pretested treatment", "pretested control", "unpretested treatment",
               "unpretested control")
me_counts <- function(n, groups = me_groups) stats::setNames(as.integer(n), groups)

test_that("a missing exposure gives the classed warning, pretested or not", {
  for (row in c(5, 65)) {
    group <- if (row == 5) "pretested treatment" else "unpretested treatment"
    for (value in c(NA, NaN)) {
      d <- me_data()
      d$days[row] <- value
      expect_warning(me_fit(d), class = me_class)
      r <- me_capture(me_fit(d))
      expect_identical(r$classes, me_class)
      expect_identical(r$messages[[me_class]], paste0(
        "1 participant(s) who have a posttest and every other variable of the model are left ",
        "out because the exposure is missing: 1 in the ", group, " group. Leaving them out ",
        "assumes that whether the exposure is missing does not depend on the posttest, given ",
        "the exposure and the other variables of the model. See \"Participants with a missing ",
        "exposure\" in ?fit_solomon_glm."
      ))
      expect_identical(r$value$n_missing_exposure, me_counts(me_groups == group))
      expect_length(r$value$missing_exposure_also, 0L)
      expect_identical(r$value$missing_pretest_exposure_rows, integer(0))
      expect_identical(stats::nobs(r$value$model), 119L)
    }
  }
})

test_that("nothing is said when no participant is lost to the exposure", {
  quiet <- function(fit) {
    expect_false(grepl("exposure (is|was) missing|missing exposure|the exposure", me_print(fit)))
    expect_false(grepl("exposure", me_design(fit)))
  }
  r <- me_capture(me_fit(me_data()))
  expect_identical(r$classes, character(0))
  expect_identical(r$value$n_missing_exposure, me_counts(rep(0, 4)))
  expect_length(r$value$missing_exposure_also, 0L)
  expect_identical(r$value$missing_pretest_exposure_rows, integer(0))
  expect_identical(r$value$missing_pretest_exposure_covariate, 0L)
  quiet(r$value)

  # A participant without a posttest is out whatever the exposure, with a
  # pretest or without, and with a covariate or without.
  d <- me_data()
  rows <- c(5, 6, 7, 65, 66)
  d$visits <- me_na(d$visits, rows)
  d$days <- me_na(d$days, rows)
  d$y_pre <- me_na(d$y_pre, 6)
  d$z <- me_na(d$z, c(7, 66))
  for (handling in c("drop", "indicator")) {
    r <- me_capture(me_fit(d, covariates = "z", missing_pretest = handling))
    expect_identical(r$classes, me_pre)
    expect_identical(sum(r$value$n_missing_exposure), 0L)
    expect_identical(r$value$missing_pretest_exposure_rows, integer(0))
    expect_identical(r$value$missing_pretest_exposure_covariate, 0L)
    quiet(r$value)
  }

  # Without an exposure, and without a pretest, the elements are NULL.
  fit <- fit_solomon_glm(visits, treat, pretested, y_pre, family = stats::poisson(),
                         data = me_data())
  expect_true(all(me_elements %in% names(fit)))
  expect_true(all(vapply(fit[me_elements], is.null, TRUE)))
  expect_false(any(me_elements %in% names(summary(fit))))
  d <- me_data()
  d$days <- me_na(d$days, c(5, 65))
  r <- me_capture(fit_solomon_glm(visits, treat, pretested, exposure = days,
                                  family = stats::poisson(), data = d))
  expect_identical(r$classes, me_class)
  expect_identical(r$value$n_missing_exposure, me_counts(c(1, 0, 1, 0)))
  expect_null(r$value$missing_pretest_exposure_rows)
  expect_null(r$value$missing_pretest_exposure_covariate)
})

test_that("a participant whose condition or pretesting is missing is in no group and none of these counts", {
  # As the help says. The model leaves them out with an exposure or without,
  # and the warning of issue #213 alone says so. 5 is pretested and 65 is
  # not.
  for (what in c("treat", "pretested")) {
    for (row in c(5, 65)) {
      for (exposure in c(TRUE, FALSE)) {
        d <- me_data()
        d[[what]] <- me_na(d[[what]], row)
        if (!exposure) d$days <- me_na(d$days, row)
        r <- me_capture(me_fit(d))
        expect_identical(stats::nobs(r$value$model), 119L)
        expect_identical(r$classes, me_assign)
        expect_identical(sum(r$value$n_missing_assignment), 1L)
        expect_identical(r$value$n_missing_exposure, me_counts(rep(0, 4)))
        expect_identical(r$value$missing_pretest_exposure_rows, integer(0))
        # Only the pretested participant without a condition is named
        # elsewhere: their pretest is among the observed ones.
        counted <- what == "treat" && row == 5
        expect_identical(r$value$pretest_n[["observed"]], if (counted) 60L else
          if (row == 5) 59L else 60L)
        expect_identical(r$value$pretest_n[["analyzed"]], if (row == 5) 59L else 60L)
        expect_equal(r$value$pretest_mean_observed,
                     mean(d$y_pre[d$pretested %in% 1L]), tolerance = 1e-12)
        expect_identical(grepl("(60 participants, 1 without a recorded treatment condition)",
                               me_print(r$value), fixed = TRUE), counted)
        expect_identical(grepl("60 participants, 1 of them without a recorded treatment condition",
                               me_results(r$value), fixed = TRUE), counted)
        expect_identical(grepl("not analyzed", me_print(r$value)), counted)
      }
    }
  }
})

test_that("a pretested participant without a condition or a pretest is counted as having no group", {
  for (six in c(FALSE, TRUE)) {
    d <- if (six) me_six() else me_data()
    row <- which(d$pretested == 1L)[5]
    d$y_pre <- me_na(d$y_pre, row)
    d$days <- me_na(d$days, row)
    q <- d
    q$treat[row] <- NA
    control <- if (six) "Control"
    for (handling in c("drop", "indicator")) {
      r <- me_capture(me_fit(q, missing_pretest = handling, control = control))
      expect_identical(r$classes, me_assign)
      expect_identical(r$value$n_missing_assignment, c(treat = 1L, pretested = 0L, both = 0L))
      expect_identical(sum(r$value$n_missing_exposure), 0L)
      expect_identical(r$value$missing_pretest_exposure_rows, integer(0))
      expect_identical(sum(r$value$n_missing_pretest), 0L)
      expect_identical(r$value$pretest_n[["observed"]], sum(d$pretested) - 1L)
      # The same without a value for `pretested`.
      q2 <- q
      q2$pretested[row] <- NA
      r <- me_capture(me_fit(q2, missing_pretest = handling, control = control))
      expect_identical(r$classes, me_assign)
      expect_identical(r$value$n_missing_assignment, c(treat = 0L, pretested = 0L, both = 1L))
    }
  }
})

test_that("an exposure that is 0, negative, or infinite stops the fit, as before", {
  for (value in c(0, -1, -Inf)) {
    d <- me_data()
    d$days[5] <- value
    expect_error(me_fit(d), "`exposure` must contain positive numbers", fixed = TRUE)
  }
  d$days[5] <- Inf
  expect_error(suppressWarnings(me_fit(d)))
})

# What each participant left out is counted under, worked out for one
# participant at a time from what is missing (`lacks`, a logical vector named
# posttest, pretest, covariate, and exposure). NA for one without a
# posttest, who is not counted, and for one in the model.
me_reference <- function(lacks, handling) {
  if (lacks[["posttest"]]) return(NA_character_)
  if (lacks[["pretest"]] && handling == "drop") {
    if (lacks[["exposure"]]) return("pretest and exposure")
    if (lacks[["covariate"]]) return("pretest and covariate")
    return("pretest")
  }
  if (lacks[["exposure"]]) return("exposure")
  if (lacks[["covariate"]]) return("covariate")
  NA_character_
}

test_that("every combination of missing values is counted once, in either design", {
  # Every one of the 16 combinations in a pretested group, and of the 8 in
  # an unpretested one, twice each: once in a treatment group and once in the
  # control group.
  patterns <- as.matrix(expand.grid(posttest = c(FALSE, TRUE), pretest = c(FALSE, TRUE),
                                    covariate = c(FALSE, TRUE), exposure = c(FALSE, TRUE)))
  for (six in c(FALSE, TRUE)) {
    d <- if (six) me_six() else me_data()
    arms <- if (six) c("RP", "Control") else c(1L, 0L)
    lacks <- matrix(FALSE, nrow(d), 4L, dimnames = list(NULL, colnames(patterns)))
    for (arm in arms) {
      pre <- which(d$pretested == 1L & d$treat == arm)
      lacks[pre[seq_len(16)], ] <- patterns
      un <- which(d$pretested == 0L & d$treat == arm)
      lacks[un[seq_len(8)], ] <- patterns[!patterns[, "pretest"], ]
    }
    d$visits[lacks[, "posttest"]] <- NA
    d$y_pre[lacks[, "pretest"]] <- NA
    d$z[lacks[, "covariate"]] <- NA
    d$days[lacks[, "exposure"]] <- NA
    group <- paste(ifelse(d$pretested == 1L, "pretested", "unpretested"),
                   if (six) d$treat else ifelse(d$treat == 1L, "treatment", "control"))
    groups <- if (six) {
      paste(rep(c("pretested", "unpretested"), each = 3), c("RP", "GS", "Control"))
    } else {
      me_groups
    }
    for (handling in c("drop", "indicator")) {
      kind <- apply(lacks, 1, me_reference, handling = handling)
      by_group <- function(what) {
        me_counts(vapply(groups, function(g) sum(kind %in% what & group == g), 0L), groups)
      }
      r <- me_capture(me_fit(d, covariates = c("z", "g"), control = if (six) "Control",
                             missing_pretest = handling, robust = "none"))
      fit <- r$value
      info <- paste(if (six) "six groups" else "four groups", handling)
      expect_identical(fit$n_missing_exposure, by_group("exposure"), info = info)
      expect_identical(fit$n_missing_covariate, by_group("covariate"), info = info)
      counted <- sum(fit$n_missing_exposure) + sum(fit$n_missing_covariate)
      both <- which(lacks[, "pretest"] & lacks[, "exposure"] & !lacks[, "posttest"])
      expect_identical(fit$missing_pretest_exposure_rows, both, info = info)
      all_three <- sum(lacks[both, "covariate"])
      expect_identical(all_three, 2L)
      expect_identical(fit$missing_pretest_exposure_covariate, all_three, info = info)
      if (handling == "drop") {
        expect_identical(fit$missing_pretest_covariate_rows,
                         which(kind %in% "pretest and covariate"), info = info)
        expect_identical(both, which(kind %in% "pretest and exposure"), info = info)
        expect_identical(sum(fit$n_missing_pretest), sum(kind %in% "pretest"), info = info)
        expect_identical(.n_dropped_for_pretest(fit),
                         sum(startsWith(kind, "pretest"), na.rm = TRUE), info = info)
        counted <- counted + .n_dropped_for_pretest(fit)
      } else {
        expect_identical(.n_dropped_for_pretest(fit), 0L, info = info)
      }
      # Together the counts are the participants with a posttest who are not
      # in the model.
      expect_identical(counted, sum(!is.na(d$visits)) - stats::nobs(fit$model), info = info)
      # What those counted under the exposure lack as well.
      also <- colSums(lacks[kind %in% "exposure", c("pretest", "covariate"), drop = FALSE])
      also <- also[also > 0]
      expect_identical(fit$missing_exposure_also,
                       stats::setNames(as.integer(also), names(also)), info = info)
      expect_identical(r$classes, c(me_pre, me_cov, me_pre_cov, me_class, me_both), info = info)
      # The numbers in the warnings are those of the result.
      expect_match(r$messages[[me_class]],
                   sprintf("^%d participant", sum(kind %in% "exposure")), info = info)
      expect_match(r$messages[[me_cov]],
                   sprintf("^%d participant", sum(kind %in% "covariate")), info = info)
    }
  }
})

test_that("what else those participants lack is said in the warning, the print, and the report", {
  skip_on_cran()
  # Participants 5 and 6 lack the pretest and the exposure, 7 a covariate and
  # the exposure, 8 all three, and 65 the exposure only.
  d <- me_data()
  d$y_pre <- me_na(d$y_pre, c(5, 6, 8))
  d$z <- me_na(d$z, c(7, 8))
  d$days <- me_na(d$days, c(5, 6, 7, 8, 65))
  r <- me_capture(me_fit(d, covariates = "z", missing_pretest = "indicator"))
  # 8 is in both numbers, so 3 + 2 = 5 is not the number who lack something
  # else, which is 4.
  expect_identical(r$value$missing_exposure_also, c(pretest = 3L, covariate = 2L))
  expect_identical(r$value$missing_pretest_exposure_covariate, 1L)
  expect_match(r$messages[[me_class]], paste0(
    "^5 participant\\(s\\) who have a posttest and every other variable of the model \\(but, for ",
    "3 of them, the pretest and, for 2 of them, a covariate; for 1 of these, both\\) are left out ",
    "because the exposure is missing: 4 in the pretested treatment group and 1 in the unpretested ",
    "treatment group\\."))
  expect_match(r$messages[[me_class]], paste(
    "Those who lack a covariate as well are counted here, not among the participants left out",
    "for a missing covariate."), fixed = TRUE)
  for (out in list(me_print(r$value), me_print(summary(r$value)))) {
    expect_match(out, paste(
      "Participants left out for a missing exposure 5 participants who had a posttest and every",
      "other variable of the model (but, for 3 of them, the pretest and, for 2 of them, a",
      "covariate; for 1 of these, both) were left out because the exposure was missing: 4 in",
      "the pretested treatment group and 1 in the unpretested treatment group. Leaving them out assumes"), fixed = TRUE)
  }
  expect_match(me_design(r$value), paste(
    "In addition, 5 participants who had a posttest were not analyzed because the exposure was",
    "missing (3 lacked the pretest and 2 lacked a covariate as well; 1 of these lacked both): 4",
    "in the pretested treatment group and 1 in the unpretested treatment group."), fixed = TRUE)
  # No one lacks a covariate alone, so nothing is said of a missing one.
  expect_false(me_cov %in% r$classes)

  # Under "drop" only 7 and 65 are counted here.
  r <- me_capture(me_fit(d, covariates = "z", missing_pretest = "drop"))
  expect_identical(r$value$missing_exposure_also, c(covariate = 1L))
  expect_match(r$messages[[me_class]], "^2 participant.*model \\(but, for 1 of them, a covariate\\) are")
  expect_match(me_design(r$value), paste(
    "In addition, 2 participants who had a posttest were not analyzed because the exposure was",
    "missing (1 lacked a covariate as well): 1 in the pretested treatment group and 1 in the",
    "unpretested treatment group. Leaving them out assumes that whether the exposure is missing",
    "does not depend on the posttest, given the exposure and the other variables of the model.",
    "In addition, 3 pretested participants who had a posttest but lacked both the pretest and",
    "the exposure (1 of them a covariate as well) were not analyzed."), fixed = TRUE)

  # Without 8, no one is in both numbers, and they add up.
  q <- d
  q[8, c("y_pre", "z", "days")] <- me_data()[8, c("y_pre", "z", "days")]
  r <- me_capture(me_fit(q, covariates = "z", missing_pretest = "indicator"))
  expect_identical(r$value$missing_pretest_exposure_covariate, 0L)
  text <- "(but, for 2 of them, the pretest and, for 1 of them, a covariate)"
  expect_match(r$messages[[me_class]], text, fixed = TRUE)
  expect_match(me_print(r$value), text, fixed = TRUE)
  expect_match(me_design(r$value), "(2 lacked the pretest and 1 lacked a covariate as well): 3 in",
               fixed = TRUE)
  expect_match(me_design(suppressWarnings(me_fit(q, covariates = "z", missing_pretest = "drop"))),
               "2 pretested participants who had a posttest but lacked both the pretest and the exposure were not",
               fixed = TRUE)

  # Everyone who lacks a covariate lacks the pretest, but not the reverse.
  q <- me_data()
  q$y_pre <- me_na(q$y_pre, c(5, 8))
  q$z <- me_na(q$z, 8)
  q$days <- me_na(q$days, c(5, 8, 65))
  r <- me_capture(me_fit(q, covariates = "z", missing_pretest = "indicator"))
  expect_match(r$messages[[me_class]],
               "(but, for 2 of them, the pretest and, for 1 of them, a covariate; for 1 of these, both)",
               fixed = TRUE)
  expect_match(me_design(r$value),
               "(2 lacked the pretest and 1 lacked a covariate as well; 1 of these lacked both): 2 in",
               fixed = TRUE)

  # The same participants in both numbers: 8 alone, and 8 and 9.
  for (rows in list(8, 8:9)) {
    q <- me_data()
    q$y_pre <- me_na(q$y_pre, rows)
    q$z <- me_na(q$z, rows)
    q$days <- me_na(q$days, c(rows, 65))
    n <- length(rows)
    r <- me_capture(me_fit(q, covariates = "z", missing_pretest = "indicator"))
    text <- sprintf("(but, for %d of them, both the pretest and a covariate)", n)
    expect_match(r$messages[[me_class]], text, fixed = TRUE)
    expect_match(me_print(r$value), text, fixed = TRUE)
    expect_match(me_design(r$value), sprintf(
      "because the exposure was missing (%d also lacked both the pretest and a covariate): %d in", n, n),
      fixed = TRUE)
    expect_match(me_design(suppressWarnings(me_fit(q, covariates = "z",
                                                   missing_pretest = "drop"))), sprintf(paste(
      "In addition, %d pretested participant%s who had a posttest but lacked both the pretest and",
      "the exposure (and a covariate as well) %s not analyzed."), n, if (n == 1L) "" else "s",
      if (n == 1L) "was" else "were"), fixed = TRUE)
  }

  # Without a covariate missing, neither is mentioned.
  d <- me_data()
  d$days <- me_na(d$days, 65)
  r <- me_capture(me_fit(d, covariates = "z"))
  expect_false(grepl("covariate", r$messages[[me_class]]))
  expect_match(me_design(r$value), "because the exposure was missing: 1 in", fixed = TRUE)
})

test_that("a pretested participant lacking the pretest and the exposure is named by row", {
  see <- "See \"Participants with a missing exposure\" in ?fit_solomon_glm."
  where <- c(
    drop = paste(
      "Under missing_pretest = \"drop\", observing the exposure would not bring them into the",
      "model, so the warning on missing pretests counts them, and they are not counted among",
      "the participants left out for a missing exposure."),
    indicator = paste(
      "Under missing_pretest = \"indicator\", the missing pretest alone would not keep them out,",
      "so they are counted among the participants left out for a missing exposure, not among",
      "those the indicator keeps.")
  )
  for (handling in names(where)) {
    d <- me_data()
    d$y_pre <- me_na(d$y_pre, 5)
    d$days <- me_na(d$days, 5)
    r <- me_capture(me_fit(d, missing_pretest = handling))
    expect_identical(r$classes, c(me_pre, if (handling == "indicator") me_class, me_both))
    expect_identical(r$messages[[me_both]], paste(
      "Participant 5 (row number of the data) is missing both the pretest and the exposure: 1",
      "in the pretested treatment group. This participant has a posttest but is left out of the",
      "model.", where[[handling]], see))
    # A covariate as well, for the only one and for one of two.
    d$z <- me_na(d$z, 5)
    r <- me_capture(me_fit(d, covariates = "z", missing_pretest = handling))
    expect_match(r$messages[[me_both]],
                 "the pretest and the exposure, and a covariate as well: 1 in", fixed = TRUE)
    expect_false(me_pre_cov %in% r$classes)
    d$y_pre <- me_na(d$y_pre, 40)
    d$days <- me_na(d$days, 40)
    r <- me_capture(me_fit(d, covariates = "z", missing_pretest = handling))
    expect_identical(r$messages[[me_both]], paste(
      "Participants 5, 40 (row numbers of the data) are missing both the pretest and the",
      "exposure (and 1 of them a covariate as well): 1 in the pretested treatment group and 1",
      "in the pretested control group. They have a posttest but are left out of the model.",
      where[[handling]], see))

    # The first 10 rows, and how many more; 10 are all named.
    for (n in 10:12) {
      d <- me_data()
      d$y_pre <- me_na(d$y_pre, c(1:9, 41:43)[seq_len(n)])
      d$days <- me_na(d$days, c(1:9, 41:43)[seq_len(n)])
      r <- me_capture(me_fit(d, missing_pretest = handling))
      expect_match(r$messages[[me_both]], paste0(
        "^Participants 1, 2, 3, 4, 5, 6, 7, 8, 9, 41", if (n > 10L) sprintf(", and %d more", n - 10L),
        " \\(row numbers of the data\\) are missing both the pretest and the exposure: 9 in the ",
        "pretested treatment group and ", n - 9L, " in the pretested control group\\."))
      expect_identical(r$value$missing_pretest_exposure_rows, c(1:9, 41:43)[seq_len(n)])
    }
  }
})

test_that("the print, the summary, and the report give the numbers", {
  d <- me_data()
  d$days <- me_na(d$days, c(5, 65, 66))
  fit <- suppressWarnings(me_fit(d))
  for (x in list(fit, summary(fit))) {
    out <- utils::capture.output(print(x))
    at <- match("Participants left out for a missing exposure", out)
    expect_false(is.na(at))
    expect_identical(out[at - 1L], "")
    expect_identical(me_flat(out[-seq_len(at)]), paste(
      "3 participants who had a posttest and every other variable of the model were left out",
      "because the exposure was missing: 1 in the pretested treatment group and 2 in the",
      "unpretested treatment group. Leaving them out assumes that whether the exposure is",
      "missing does not depend on the posttest, given the exposure and the other variables of",
      "the model. See \"Participants with a missing exposure\" in ?fit_solomon_glm."))
  }
  rep <- report_solomon(fit, design = list(randomized = rep(30, 4)))
  expect_match(rep$design[2], paste(
    "^In addition, 3 participants who had a posttest were not analyzed because the exposure was",
    "missing: 1 in the pretested treatment group and 2 in the unpretested treatment group\\."))
  expect_match(rep$design[3], "^Of 30, 30, 30, and 30 participants assigned")

  # One participant, and after those left out for a covariate.
  d <- me_data()
  d$days <- me_na(d$days, 65)
  d$z <- me_na(d$z, 5)
  fit <- suppressWarnings(me_fit(d, covariates = "z"))
  expect_match(me_print(fit), paste(
    "Participants left out for a missing exposure 1 participant who had a posttest and every",
    "other variable of the model was left out because the exposure was missing: 1 in the",
    "unpretested treatment group."), fixed = TRUE)
  expect_match(me_print(fit),
               "Participants left out for a missing covariate .* Participants left out for a missing exposure")
  rep <- report_solomon(fit)
  expect_match(rep$design[2], "^In addition, 1 participant who had .* because a covariate was missing")
  expect_match(rep$design[3], "^In addition, 1 participant who had a posttest was not analyzed because the exposure was missing: 1 in")
})

test_that("the texts read well when only one participant is left out for the exposure", {
  # 5 lacks the exposure, and the pretest, a covariate, or both.
  other <- list(c(pretest = "the pretest"), c(covariate = "a covariate"),
                c(pretest = "the pretest", covariate = "a covariate"))
  for (what in other) {
    d <- me_data()
    d$days <- me_na(d$days, 5)
    if ("pretest" %in% names(what)) d$y_pre <- me_na(d$y_pre, 5)
    if ("covariate" %in% names(what)) d$z <- me_na(d$z, 5)
    words <- paste(what, collapse = " and ")
    r <- me_capture(me_fit(d, covariates = "z", missing_pretest = "indicator"))
    expect_identical(names(r$value$missing_exposure_also), names(what))
    expect_match(r$messages[[me_class]], sprintf(paste(
      "^1 participant\\(s\\) who have a posttest and every other variable of the model but %s are",
      "left out because the exposure is missing: 1 in the"), words))
    for (out in list(me_print(r$value), me_print(summary(r$value)))) {
      expect_match(out, sprintf(paste(
        "1 participant who had a posttest and every other variable of the model but %s was left",
        "out because the exposure was missing: 1 in the"), words), fixed = TRUE)
    }
    expect_match(me_design(r$value), sprintf(paste(
      "In addition, 1 participant who had a posttest was not analyzed because the exposure was",
      "missing, and %s as well: 1 in the pretested treatment group. Leaving"), words), fixed = TRUE)
  }
})

test_that("those the pretest and the exposure keep out are in the counts of missing pretests", {
  # 9 lacks the pretest only, 5 and 40 the pretest and the exposure, and 41
  # the pretest and a covariate. 2 lacks the posttest.
  d <- me_data()
  d$visits <- me_na(d$visits, 2)
  d$y_pre <- me_na(d$y_pre, c(5, 9, 40, 41))
  d$days <- me_na(d$days, c(5, 40))
  d$z <- me_na(d$z, 41)
  fit <- suppressWarnings(me_fit(d, covariates = "z", sensitization_contrast = "unadjusted",
                                 missing_pretest = "drop"))
  expect_identical(.n_dropped_for_pretest(fit), 4L)
  expect_identical(.n_dropped_for_pretest(summary(fit)), 4L)
  marginal <- suppressWarnings(marginal_solomon(fit))
  expect_identical(.n_dropped_for_pretest(marginal), 4L)
  text <- "dropped (missing_pretest = \"drop\"), as were 3 more who also lacked a covariate (1) or the exposure (2)."
  for (out in list(me_print(fit), me_print(summary(fit)), me_print(marginal))) {
    expect_match(out, text, fixed = TRUE)
    expect_match(out, "that the 4 participants dropped for a missing pretest would have had",
                 fixed = TRUE)
  }
  expect_match(me_results(fit), paste(
    "(1: 1 in the treatment condition; and 1 who also lacked a covariate and 2 who also lacked",
    "the exposure)"), fixed = TRUE)

  # Without the one who lacks a covariate.
  d$z <- me_data()$z
  d$y_pre[41] <- 50
  fit <- suppressWarnings(me_fit(d, covariates = "z", missing_pretest = "drop"))
  expect_match(me_print(fit), "as were 2 more who also lacked the exposure.", fixed = TRUE)
  expect_match(me_results(fit), "; and 2 who also lacked the exposure)", fixed = TRUE)

  # Without the one who lacks the pretest only.
  d$y_pre[9] <- 50
  fit <- suppressWarnings(me_fit(d, missing_pretest = "drop"))
  expect_match(me_print(fit), paste(
    "Pretested participants without a pretest 2 pretested participants had a posttest but",
    "lacked both the pretest and the exposure and were dropped (missing_pretest = \"drop\")."),
    fixed = TRUE)
  expect_match(me_print(fit), "\"indicator\" would not keep them, because they lack the exposure.",
               fixed = TRUE)
  # No one is counted under the exposure, and the design statement names
  # the two all the same.
  expect_identical(sum(fit$n_missing_exposure), 0L)
  expect_match(me_design(fit), paste(
    "In addition, 2 pretested participants who had a posttest but lacked both the pretest and",
    "the exposure were not analyzed."), fixed = TRUE)
  d$y_pre[41] <- NA
  d$z[41] <- NA
  fit <- suppressWarnings(me_fit(d, covariates = "z", missing_pretest = "drop"))
  expect_match(me_print(fit), paste(
    "3 pretested participants had a posttest but lacked both the pretest and a covariate (1) or",
    "the exposure (2) and were dropped"), fixed = TRUE)
  expect_match(me_print(fit), "because they lack a covariate or the exposure.", fixed = TRUE)
  expect_match(me_design(fit), "1 pretested participant who had a posttest but lacked both the pretest and a covariate was",
               fixed = TRUE)
})

test_that("the counts of missing pretests say how many of those without an exposure lack a covariate", {
  skip_on_cran()
  # 9 lacks the pretest only, 5 the pretest and the exposure, 40 those and a
  # covariate, and 41 the pretest and a covariate. So 2 lack the pretest and
  # a covariate, one of whom is counted with the exposure.
  d <- me_data()
  d$y_pre <- me_na(d$y_pre, c(5, 9, 40, 41))
  d$days <- me_na(d$days, c(5, 40))
  d$z <- me_na(d$z, c(40, 41))
  outputs <- function(fit) {
    marginal <- suppressWarnings(marginal_solomon(fit))
    list(print = c(me_print(fit), me_print(summary(fit)), me_print(marginal)),
         results = c(me_results(fit), me_results(marginal)), design = me_design(fit))
  }
  fit <- suppressWarnings(me_fit(d, covariates = "z", missing_pretest = "drop"))
  expect_identical(.n_dropped_for_pretest(fit), 4L)
  out <- outputs(fit)
  for (text in out$print) {
    expect_match(text, paste(
      "as were 3 more who also lacked a covariate (1) or the exposure (2, 1 of them a covariate",
      "as well)."), fixed = TRUE)
  }
  for (text in out$results) {
    expect_match(text, paste(
      "(1: 1 in the treatment condition; and 1 who also lacked a covariate and 2 who also lacked",
      "the exposure, 1 of them a covariate as well)."), fixed = TRUE)
  }
  expect_match(out$design, paste(
    "In addition, 1 pretested participant who had a posttest and an exposure but lacked both the",
    "pretest and a covariate was not analyzed. In addition, 2 pretested participants who had a",
    "posttest but lacked both the pretest and the exposure (1 of them a covariate as well) were",
    "not analyzed."), fixed = TRUE)

  # Under "indicator", which keeps 9, the print of those kept names the others.
  fit <- suppressWarnings(me_fit(d, covariates = "z", missing_pretest = "indicator"))
  out <- outputs(fit)
  words <- c("a posttest", "a posttest", "an outcome")
  for (i in 1:3) {
    expect_match(out$print[i], sprintf("1 pretested participant had %s but no pretest", words[i]),
                 fixed = TRUE)
    expect_match(out$print[i], sprintf(paste(
      "did not depend on the treatment condition. 3 more, who had %s but lacked both the pretest",
      "and a covariate (1) or the exposure (2, 1 of them a covariate as well), were left out."),
      words[i]), fixed = TRUE)
  }
  expect_match(out$results[1], "Of the pretested participants analyzed, 1 (", fixed = TRUE)

  # One other, who lacks a covariate only besides, or the exposure only.
  for (what in c("z", "days")) {
    q <- me_data()
    q$y_pre <- me_na(q$y_pre, c(9, 41))
    q[[what]] <- me_na(q[[what]], 41)
    fit <- suppressWarnings(me_fit(q, covariates = "z", missing_pretest = "indicator"))
    expect_match(me_print(fit), sprintf(
      "1 more, who had a posttest but lacked both the pretest and %s, was left out.",
      if (what == "z") "a covariate" else "the exposure"), fixed = TRUE)
  }
  q$days <- me_data()$days
  fit <- suppressWarnings(me_fit(q, covariates = "z", missing_pretest = "indicator"))
  expect_false(grepl("more, who had a posttest but", me_print(fit)))

  # Everyone without an exposure lacks a covariate too: 40, with 9 and
  # without, and 40 and 5.
  d <- me_data()
  d$y_pre <- me_na(d$y_pre, c(9, 40))
  d$days <- me_na(d$days, 40)
  d$z <- me_na(d$z, 40)
  out <- outputs(suppressWarnings(me_fit(d, covariates = "z", missing_pretest = "drop")))
  for (text in out$print) {
    expect_match(text, "as was 1 more who also lacked the exposure (and a covariate as well).", fixed = TRUE)
  }
  for (text in out$results) {
    expect_match(text, "; and 1 who also lacked the exposure, and a covariate as well).", fixed = TRUE)
  }
  d$y_pre[9] <- 50
  expect_match(me_print(suppressWarnings(me_fit(d, covariates = "z",
                                                missing_pretest = "drop"))), paste(
    "1 pretested participant had a posttest but lacked both the pretest and the exposure (and a",
    "covariate as well) and was dropped (missing_pretest = \"drop\")."), fixed = TRUE)
  d$y_pre[5] <- NA
  d$days[5] <- NA
  fit <- suppressWarnings(me_fit(d, covariates = "z", missing_pretest = "drop"))
  expect_match(me_print(fit), paste(
    "2 pretested participants had a posttest but lacked both the pretest and the exposure (1 of",
    "them a covariate as well) and were dropped"), fixed = TRUE)
  # Without the element, the print reads as if no one lacked all three.
  fit$missing_pretest_exposure_covariate <- NULL
  expect_match(me_print(fit), "lacked both the pretest and the exposure and were dropped", fixed = TRUE)
})

test_that("the unadjusted Pretest x Treatment has its own assumption", {
  d <- me_data()
  d$days <- me_na(d$days, c(5, 65))
  sentence <- paste("For Pretest x Treatment, whose model has no pretest, it also assumes that",
                    "whether the exposure is missing does not depend on the pretest.")
  for (contrast in c("adjusted", "unadjusted")) {
    r <- me_capture(me_fit(d, sensitization_contrast = contrast))
    for (text in c(r$messages[[me_class]], me_print(r$value), me_print(summary(r$value)),
                   me_design(r$value))) {
      expect_identical(grepl(sentence, text, fixed = TRUE), contrast == "unadjusted")
    }
  }
})

test_that("the sections on missing posttests and on the pretest center count a missing exposure", {
  # 2 and 91 lack the posttest, 5 the exposure, and 65 the exposure.
  d <- me_data()
  d$visits <- me_na(d$visits, c(2, 91))
  d$days <- me_na(d$days, c(5, 65))
  fit <- suppressWarnings(me_fit(d))
  g <- fit$sensitization_check$groups
  g <- g[order(-g$pretested, g$condition != "treatment"), ]
  expect_identical(as.integer(g$n), rep(30L, 4))
  expect_identical(as.integer(g$posttest_missing), c(1L, 0L, 0L, 1L))
  expect_identical(as.integer(g$n - g$analyzed - g$posttest_missing),
                   unname(fit$n_missing_exposure))
  out <- me_print(fit)
  expect_match(out, "Posttests missing by group: pretested treated 1 of 30 (3%), pretested control 0 of 30 (0%), unpretested treated 0 of 30 (0%), unpretested control 1 of 30 (3%)",
               fixed = TRUE)
  expect_match(out, "(60 participants, 2 not analyzed, 1 of them without a posttest)", fixed = TRUE)
  # The unpretested participant without an exposure is outside the model, so
  # the unpretested groups are not complete.
  d$visits[91] <- 3
  fit <- suppressWarnings(me_fit(d))
  expect_false(fit$sensitization_check$unpretested_complete)
  expect_match(me_print(fit), "The data cannot tell which holds", fixed = TRUE)
  expect_match(me_print(fit), "Missing posttests and the pretest effects", fixed = TRUE)

  # marginal_solomon(): the participant without an exposure is in the
  # "observed" set, and the shift is that of the participants analyzed.
  marginal <- suppressWarnings(marginal_solomon(fit))
  expect_identical(marginal$standardized[c("analyzed", "observed", "no_outcome")],
                   c(analyzed = 58L, observed = 60L, no_outcome = 1L))
  shift <- mean(d$y_pre[setdiff(1:30, c(2, 5))]) - mean(d$y_pre[1:30])
  expect_match(me_print(marginal), sprintf(paste(
    "Selection shift of the pretested arms (the analyzed participants' mean pretest minus every",
    "observed pretest's): %.2f in the treated arm"), shift), fixed = TRUE)
  d$days <- me_data()$days
  marginal <- marginal_solomon(me_fit(d))
  expect_match(me_print(marginal), "(completers' mean pretest minus every observed pretest's)",
               fixed = TRUE)
  expect_false("missing_exposure" %in% names(marginal$sensitization_check))
})

test_that("the results are those of the participants analyzed", {
  skip_on_cran()
  d <- me_data()
  d$days <- me_na(d$days, c(5, 65))
  fit <- suppressWarnings(me_fit(d, covariates = "z"))
  sub <- me_fit(d[-c(5, 65), ], covariates = "z")
  expect_equal(fit$effects, sub$effects, tolerance = 1e-10)
  expect_equal(fit$coefficients, sub$coefficients, tolerance = 1e-10)
  # The functions that take a fit give no warning of their own on it.
  p <- expect_no_warning(perm_solomon(fit, reps = 49, seed = 1))
  expect_equal(p$p_perm, perm_solomon(sub, reps = 49, seed = 1)$p_perm)
  e <- expect_no_warning(equivalence_solomon(fit, bounds = c(-1, 1)))
  expect_equal(e$p.value, equivalence_solomon(sub, bounds = c(-1, 1))$p.value, tolerance = 1e-10)
  m <- expect_no_warning(marginal_solomon(fit))
  expect_equal(m$effects, marginal_solomon(sub)$effects, tolerance = 1e-10)
  f <- expect_no_warning(plot_sensitization(fit))
  drawn <- function(p) ggplot2::ggplot_build(p)$data[[1]]
  expect_equal(drawn(f), drawn(plot_sensitization(sub)), tolerance = 1e-10)
})

test_that("with several treatments, the same is said, by the conditions", {
  d <- me_six()
  pre <- which(d$pretested == 1L & d$treat == "RP")
  un <- which(d$pretested == 0L & d$treat == "GS")
  control <- which(d$pretested == 1L & d$treat == "Control")
  d$days <- me_na(d$days, c(pre[1], un[1:2], control[1]))
  d$y_pre <- me_na(d$y_pre, control[1])
  groups <- paste(rep(c("pretested", "unpretested"), each = 3), c("RP", "GS", "Control"))
  for (handling in c("drop", "indicator")) {
    r <- me_capture(me_fit(d, control = "Control", missing_pretest = handling))
    fit <- r$value
    expect_s3_class(fit, "solomon_ngroup")
    kept <- as.integer(handling == "indicator")
    expect_identical(r$classes, c(me_pre, me_class, me_both))
    expect_identical(fit$n_missing_exposure, me_counts(c(1, 0, kept, 0, 2, 0), groups))
    expect_identical(fit$missing_pretest_exposure_rows, control[1])
    expect_identical(fit$missing_pretest_exposure_covariate, 0L)
    expect_match(r$messages[[me_both]], "the exposure: 1 in the pretested Control group.",
                 fixed = TRUE)
    named <- if (handling == "drop") {
      "1 in the pretested RP group and 2 in the unpretested GS group"
    } else {
      "1 in the pretested RP group, 1 in the pretested Control group, and 2 in the unpretested GS group"
    }
    expect_match(r$messages[[me_class]], paste0("missing: ", named, "."), fixed = TRUE)
    expect_match(me_print(fit), paste0("Participants left out for a missing exposure ", 3L + kept,
                                       " participants"), fixed = TRUE)
    expect_match(me_design(fit), sprintf(
      "In addition, %d participants who had a posttest were not analyzed because the exposure was missing",
      3L + kept), fixed = TRUE)
    expect_match(me_design(fit), paste0(": ", named, "."), fixed = TRUE)
    expect_identical(grepl("In addition, 1 pretested participant who had a posttest but lacked both the pretest and the exposure was not analyzed.",
                           me_design(fit), fixed = TRUE), handling == "drop")
  }
  # The assumption of the unadjusted Pretest x Condition.
  for (contrast in c("adjusted", "unadjusted")) {
    r <- me_capture(me_fit(d, control = "Control", sensitization_contrast = contrast))
    for (text in c(r$messages[[me_class]], me_print(r$value), me_design(r$value))) {
      expect_identical(grepl("whether the exposure is missing does not depend on the pretest", text,
                             fixed = TRUE), contrast == "unadjusted")
    }
  }
})

test_that("the groups are named as in the design statement, whatever the conditions are called", {
  d <- me_data()
  d$treat <- ifelse(d$treat == 1L, "drug", "placebo")
  d$days <- me_na(d$days, c(5, 95))
  r <- me_capture(me_fit(d, control = "placebo"))
  expect_identical(r$value$n_missing_exposure, me_counts(c(1, 0, 0, 1)))
  expect_match(r$messages[[me_class]],
               "1 in the pretested treatment group and 1 in the unpretested control group.",
               fixed = TRUE)
})

test_that("a warning comes before any fit, whatever the family", {
  # Every exposure of a group is missing: the warning, and then the error.
  d <- me_data()
  d$days <- me_na(d$days, 1:30)
  expect_warning(expect_error(me_fit(d), "pretested treatment|estimate"), class = me_class)
  d <- me_data()
  d$days <- me_na(d$days, 5)
  r <- me_capture(fit_solomon_glm(visits, treat, pretested, y_pre, exposure = days,
                                  family = "negative_binomial", data = d))
  expect_identical(r$classes[1], me_class)
})
