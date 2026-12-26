# Participants left out because `treat` or `pretested` is missing (issue
# #213).
#
# Such a participant is in no group of the design, so every analysis leaves
# them out, as before; now each says so, as fit_solomon_glm() does for a
# missing covariate (issue #193) and a missing exposure (issue #206): a
# classed warning, `solomonR_missing_assignment_warning`; the counts
# `n_missing_assignment` (who lacks `treat`, `pretested`, or both); a block
# in the print; and a sentence in the design statement of report_solomon().
# Each participant is counted once, and in no other count. The records of
# issue #213 compare a battery of calls with a3840ff.
#
# The data are drawn with seeds 2130010 (four groups), 2130011 (six groups),
# and 2130012 (the other functions).

ma_na <- function(x, rows) {
  x[rows] <- NA
  x
}

# solomon_example with a count, an exposure, and a covariate. Its rows 1 to
# 30 are the pretested treatment group, 31 to 60 the pretested control group,
# 61 to 90 the unpretested treatment group, and 91 to 120 the unpretested
# control group.
ma_data <- function() {
  d <- solomon_example
  withr::with_seed(2130010, {
    d$days <- round(stats::runif(120, 5, 15), 1)
    d$visits <- stats::rpois(120, d$days * exp(-0.5 + 0.3 * d$treat + 0.02 * (d$y_post - 50)))
    d$z <- round(stats::rnorm(120), 2)
  })
  d
}

# mai2020 in the same columns, complete, so that a test decides what is
# missing.
ma_six <- function() {
  n <- nrow(mai2020)
  withr::with_seed(2130011, data.frame(
    y_post = round(stats::rnorm(n, 3), 2), treat = mai2020$condition,
    pretested = mai2020$pretested,
    y_pre = ifelse(mai2020$pretested == 1L, round(stats::rnorm(n, 3), 1), NA),
    z = round(stats::rnorm(n), 2)
  ))
}

ma_capture <- function(expr) {
  classes <- character(0)
  messages <- character(0)
  value <- withCallingHandlers(expr, warning = function(w) {
    classes <<- c(classes, class(w)[1])
    messages <<- c(messages, conditionMessage(w))
    invokeRestart("muffleWarning")
  })
  list(value = value, classes = classes, messages = stats::setNames(messages, classes))
}

ma_flat <- function(x) gsub("\\s+", " ", paste(trimws(x), collapse = " "))
ma_print <- function(x) ma_flat(utils::capture.output(print(x)))
ma_design <- function(x) ma_flat(report_solomon(x)$design)
ma_results <- function(x) ma_flat(report_solomon(x)$results)
ma_counts <- function(treat = 0, pretested = 0, both = 0) {
  c(treat = as.integer(treat), pretested = as.integer(pretested), both = as.integer(both))
}

ma_class <- "solomonR_missing_assignment_warning"
ma_pre <- "solomonR_missing_pretest_warning"
ma_heading <- "Participants left out for a missing treatment or pretest assignment"
ma_see <- "See \"Participants with a missing treatment or pretest assignment\" in ?fit_solomon_glm."
ma_assumes <- paste(
  "Leaving them out assumes that whether an assignment is missing does not depend on the",
  "posttest, given the other variables of the model."
)

test_that("a missing assignment gives the classed warning, the counts, and the texts", {
  # What is missing in which rows, the clause of the warning, and that of
  # the print and the report.
  cases <- list(
    list(treat = 5, pretested = NULL, n = ma_counts(treat = 1),
         warned = "their `treat` is missing", said = "their treatment condition was missing",
         rows = "participant 5 (row number of the data)"),
    list(treat = NULL, pretested = c(5, 65), n = ma_counts(pretested = 2),
         warned = "their `pretested` is missing", said = "their pretest assignment was missing",
         rows = "participants 5, 65 (row numbers of the data)"),
    list(treat = 7, pretested = 7, n = ma_counts(both = 1),
         warned = "their `treat` and `pretested` are missing",
         said = "their treatment condition and pretest assignment were missing",
         rows = "participant 7 (row number of the data)"),
    list(treat = c(2, 3, 65), pretested = c(3, 70), n = ma_counts(2, 1, 1),
         warned = paste("their `treat` or `pretested` is missing (2 lack only `treat`, 1 lacks",
                        "only `pretested`, and 1 lacks both)"),
         said = paste("their treatment condition or pretest assignment was missing (2 lacked",
                      "only the treatment condition, 1 lacked only the pretest assignment, and",
                      "1 lacked both)"),
         rows = "participants 2, 3, 65, 70 (row numbers of the data)"),
    # Two of the three kinds: the third is not given as a zero.
    list(treat = c(2, 65), pretested = 70, n = ma_counts(2, 1),
         warned = paste("their `treat` or `pretested` is missing (2 lack only `treat` and 1 lacks",
                        "only `pretested`)"),
         said = paste("their treatment condition or pretest assignment was missing (2 lacked",
                      "only the treatment condition and 1 lacked only the pretest assignment)"),
         rows = "participants 2, 65, 70 (row numbers of the data)")
  )
  for (six in c(FALSE, TRUE)) {
    for (case in cases) {
      d <- if (six) ma_six() else ma_data()
      d$treat <- ma_na(d$treat, case$treat)
      d$pretested <- ma_na(d$pretested, case$pretested)
      lost <- is.na(d$treat) | is.na(d$pretested)
      control <- if (six) "Control"
      fit_to <- function(data) {
        fit_solomon_glm(y_post, treat, pretested, y_pre, control = control, data = data)
      }
      r <- ma_capture(fit_to(d))
      expect_identical(r$classes, ma_class)
      expect_identical(r$messages[[ma_class]], paste0(
        sum(lost), " participant(s) are left out because ", case$warned,
        ", so they belong to no group of the design. Check ", case$rows,
        ": the design sets both for every participant. ", ma_assumes, " ", ma_see
      ))
      fit <- r$value
      expect_identical(fit$n_missing_assignment, case$n)
      expect_identical(sum(fit$n_missing_assignment), sum(lost))
      one <- sum(lost) == 1L
      said <- paste0(ma_heading, " ", sum(lost), if (one) " participant was" else " participants were",
                     " left out because ", case$said, ", so they belong to no group of the design. ",
                     "The design sets both for every participant, so check the data against the ",
                     "assignment records. ", ma_assumes, " ", ma_see)
      expect_match(ma_print(fit), said, fixed = TRUE)
      expect_match(ma_print(summary(fit)), said, fixed = TRUE)
      expect_match(ma_design(fit), paste0(
        "Of the participants in the data, ", sum(lost), if (one) " was" else " were",
        " not analyzed because ", case$said, ", so they belong to no group. ", ma_assumes
      ), fixed = TRUE)

      # Nothing in the analysis changes: it is that of the others.
      kept <- fit_to(d[!lost, ])
      expect_identical(stats::nobs(fit$model), sum(!lost))
      expect_equal(fit$effects, kept$effects, tolerance = 1e-10)
      expect_equal(fit$coefficients, kept$coefficients, tolerance = 1e-10)
      expect_identical(kept$n_missing_assignment, ma_counts())
    }
  }
})

test_that("nothing is said when treat and pretested are complete", {
  d <- ma_data()
  six <- ma_six()
  # Other losses give their own warnings only.
  lossy <- d
  lossy$y_pre[4] <- NA
  lossy$y_post[c(8, 70)] <- NA
  lossy$z[90] <- NA
  fits <- list(
    ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)),
    ma_capture(fit_solomon_glm(y_post, treat, pretested, data = d)),
    ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = z, data = lossy)),
    ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, control = "Control", data = six))
  )
  for (r in fits) {
    expect_false(ma_class %in% r$classes)
    expect_identical(r$value$n_missing_assignment, ma_counts())
    expect_false(grepl(ma_heading, ma_print(r$value), fixed = TRUE))
    expect_false(grepl(ma_heading, ma_print(summary(r$value)), fixed = TRUE))
    expect_false(grepl("Of the participants in the data", ma_design(r$value), fixed = TRUE))
    expect_false("no_condition" %in% names(r$value$pretest_n))
  }
})

test_that("each participant is counted once, whatever else they lack", {
  # Every combination of the six variables missing, in the pretested
  # treatment and the unpretested control group: 64 and 32 participants, one
  # pretest being absent by design. Copies of the data keep enough complete
  # participants in every group.
  lacks <- expand.grid(rep(list(c(FALSE, TRUE)), 6))
  names(lacks) <- c("treat", "pretested", "visits", "y_pre", "z", "days")
  d <- ma_data()
  d <- rbind(d, d, d, d)
  un <- lacks[!lacks$y_pre, ]
  at <- c(which(d$treat == 1 & d$pretested == 1)[seq_len(nrow(lacks))],
          which(d$treat == 0 & d$pretested == 0)[seq_len(nrow(un))])
  what <- rbind(lacks, un)
  for (v in names(lacks)) d[[v]][at[what[[v]]]] <- NA
  lost <- is.na(d$treat) | is.na(d$pretested)
  # By hand: of the combinations of the others, 16 (pretested) and 8.
  expect_identical(sum(lost), 3L * (16L + 8L))
  for (handling in c("drop", "indicator")) {
    fit_to <- function(data) {
      ma_capture(fit_solomon_glm(visits, treat, pretested, y_pre, covariates = z, exposure = days,
                                 family = stats::poisson(), missing_pretest = handling,
                                 data = data))
    }
    r <- fit_to(d)
    expect_identical(r$value$n_missing_assignment, ma_counts(24, 24, 24))
    # Every other count, and every other warning but the row numbers, is
    # that of the participants with a group.
    kept <- fit_to(d[!lost, ])
    expect_identical(r$classes, c(ma_class, kept$classes))
    for (e in c("n_missing_pretest", "n_missing_covariate", "missing_covariates",
                "n_missing_exposure", "missing_exposure_also")) {
      expect_identical(r$value[[e]], kept$value[[e]], info = e)
    }
    expect_identical(r$messages[[ma_pre]], kept$messages[[ma_pre]])
    rows <- which(!lost)
    for (e in c("missing_pretest_covariate_rows", "missing_pretest_exposure_rows")) {
      expect_identical(as.integer(r$value[[e]]), rows[kept$value[[e]]], info = e)
    }
    # The numbers add up to the participants not analyzed.
    no_posttest <- sum(!lost & is.na(d$visits))
    dropped <- if (handling == "drop") {
      sum(r$value$n_missing_pretest) + length(r$value$missing_pretest_covariate_rows) +
        length(r$value$missing_pretest_exposure_rows)
    } else {
      0L
    }
    expect_identical(
      as.integer(sum(r$value$n_missing_assignment) + no_posttest + dropped +
                   sum(r$value$n_missing_covariate) + sum(r$value$n_missing_exposure)),
      nrow(d) - stats::nobs(r$value$model)
    )
  }
})

test_that("the warning on missing pretests counts the participants with a group", {
  for (six in c(FALSE, TRUE)) {
    d <- if (six) ma_six() else ma_data()
    rows <- which(d$pretested == 1L)[1:4]
    d$y_pre[rows] <- NA
    d$treat[rows[1]] <- NA
    d$y_post[rows[2]] <- NA
    control <- if (six) "Control"
    for (handling in c("drop", "indicator")) {
      r <- ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, control = control,
                                      missing_pretest = handling, data = d))
      expect_identical(r$classes, c(ma_class, ma_pre))
      # Three of those with a group lack the pretest; two have a posttest,
      # and nothing else is missing for them.
      expect_match(r$messages[[ma_pre]], "^3 pretested participant\\(s\\) have missing pretest scores")
      expect_match(r$messages[[ma_pre]], if (handling == "drop") {
        "missing_pretest = \"indicator\" keeps those who have a posttest. See"
      } else {
        "scores. The 2 with a posttest are kept by the missing-indicator method"
      }, fixed = TRUE)
      expect_identical(sum(r$value$n_missing_pretest), 2L)
      expect_identical(r$value$n_missing_assignment, ma_counts(treat = 1))
    }
    # Alone, such a participant is in the new warning only.
    d$y_pre[rows[2:4]] <- 3
    r <- ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, control = control, data = d))
    expect_identical(r$classes, ma_class)
  }
})

test_that("the note on the pretest's center says who has no recorded condition", {
  for (six in c(FALSE, TRUE)) {
    base <- if (six) ma_six() else ma_data()
    pre <- which(base$pretested == 1L)
    n <- length(pre)
    control <- if (six) "Control"
    fit_to <- function(data, ...) {
      suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, control = control,
                                       data = data, ...))
    }
    said <- function(fit, printed, reported, of = n, end = ")") {
      expect_match(ma_print(fit), sprintf("(%d participants, %s%s", of, printed, end), fixed = TRUE)
      expect_match(ma_results(fit), sprintf("; %d participants, %s)", of, reported), fixed = TRUE)
    }

    # Only the condition is missing, with a posttest and without.
    d <- base
    d$treat[pre[1:2]] <- NA
    d$y_post[pre[2]] <- NA
    fit <- fit_to(d)
    expect_identical(as.integer(fit$pretest_n), c(n - 2L, n, 0L, 2L))
    expect_named(fit$pretest_n, c("analyzed", "observed", "no_posttest", "no_condition"))
    expect_equal(fit$pretest_mean_observed, mean(base$y_pre[pre]), tolerance = 1e-12)
    expect_equal(fit$pretest_mean_analyzed, mean(base$y_pre[pre[-(1:2)]]), tolerance = 1e-12)
    said(fit, "2 without a recorded treatment condition",
         "2 of them without a recorded treatment condition")

    # With missing posttests, and with another loss: each participant once.
    d$y_post[pre[3:5]] <- NA
    fit <- fit_to(d)
    expect_identical(as.integer(fit$pretest_n), c(n - 5L, n, 3L, 2L))
    said(fit, "5 not analyzed, 3 of them without a posttest and 2 without a recorded treatment condition",
         "5 of them not analyzed, 3 without a posttest and 2 without a recorded treatment condition")
    d$z[pre[6]] <- NA
    fit <- fit_to(d, covariates = "z")
    expect_identical(as.integer(fit$pretest_n), c(n - 6L, n, 3L, 2L))
    said(fit, "6 not analyzed, 3 of them without a posttest and 2 without a recorded treatment condition",
         "6 of them not analyzed, 3 without a posttest and 2 without a recorded treatment condition")

    # No posttest is missing: the condition and a covariate.
    d$y_post <- base$y_post
    fit <- fit_to(d, covariates = "z")
    expect_identical(as.integer(fit$pretest_n), c(n - 3L, n, 0L, 2L))
    said(fit, "3 not analyzed, 2 of them without a recorded treatment condition",
         "3 of them not analyzed, 2 without a recorded treatment condition")

    # With participants kept without a pretest, who are not in the center:
    # three lack the pretest, one of them the condition too. Of the others,
    # two lack the condition and one the posttest.
    d <- base
    d$treat[pre[c(1:2, 9)]] <- NA
    d$y_post[pre[3]] <- NA
    d$y_pre[pre[7:9]] <- NA
    for (center in c("analyzed", "observed")) {
      fit <- fit_to(d, pretest_center = center)
      expect_identical(sum(fit$n_missing_pretest), 2L)
      expect_identical(fit$pretest_n, c(analyzed = n - 6L, observed = n - 3L, no_posttest = 1L,
                                        no_condition = 2L))
      expect_equal(fit$pretest_mean_observed, mean(base$y_pre[pre[-(7:9)]]), tolerance = 1e-12)
      expect_equal(fit$pretest_mean_analyzed, mean(base$y_pre[pre[-c(1:3, 7:9)]]),
                   tolerance = 1e-12)
      said(fit, "3 not analyzed, 1 of them without a posttest and 2 without a recorded treatment condition",
           "3 of them not analyzed, 1 without a posttest and 2 without a recorded treatment condition",
           of = n - 3L, end = if (center == "observed") "; pretest_center = \"observed\")" else ")")
    }

    # A participant whose pretest indicator is missing is in neither number.
    d <- base
    d$pretested[pre[1]] <- NA
    fit <- fit_to(d)
    expect_identical(as.integer(fit$pretest_n), c(n - 1L, n - 1L, 0L))
    expect_named(fit$pretest_n, c("analyzed", "observed", "no_posttest"))
  }
})

test_that("the observed standardization says who has no recorded condition", {
  skip_on_cran()
  d <- ma_data()
  d$pass <- as.integer(d$y_post > 52)
  d$treat[1:2] <- NA
  d$pass[c(2, 3)] <- NA
  # The standardization is of the pretested participants, so the numbers are
  # the same when unpretested participants have no recorded condition either.
  for (unpretested in list(NULL, c(70, 71, 100))) {
    d$treat[unpretested] <- NA
    fit <- suppressWarnings(fit_solomon_glm(pass, treat, pretested, y_pre, data = d,
                                            family = stats::binomial()))
    expect_identical(fit$n_missing_assignment, ma_counts(treat = 2 + length(unpretested)))
    m <- marginal_solomon(fit)
    expect_identical(m$standardized[c("analyzed", "observed", "no_outcome", "no_condition")],
                     c(analyzed = 57L, observed = 60L, no_outcome = 1L, no_condition = 2L))
    said <- paste("every pretested participant with a pretest (60, 3 not analyzed, 1 of them",
                  "without an outcome and 2 without a recorded treatment condition)")
    expect_match(ma_print(m), said, fixed = TRUE)
    expect_match(ma_results(m), sub("a pretest (", "a pretest score (", said, fixed = TRUE),
                 fixed = TRUE)
  }
  d$treat <- ma_data()$treat
  fit <- suppressWarnings(fit_solomon_glm(pass, treat, pretested, y_pre, data = d,
                                          family = stats::binomial()))
  expect_false("no_condition" %in% names(marginal_solomon(fit)$standardized))
})

test_that("the unadjusted contrast's assumption is given when it is the primary one", {
  also <- paste("For Pretest x Treatment, whose model has no pretest, it also assumes that",
                "whether an assignment is missing does not depend on the pretest.")
  for (six in c(FALSE, TRUE)) {
    d <- if (six) ma_six() else ma_data()
    d$treat[5] <- NA
    fit_to <- function(contrast) {
      ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                                 control = if (six) "Control",
                                 sensitization_contrast = contrast))
    }
    r <- fit_to("unadjusted")
    expect_match(r$messages[[ma_class]], paste(ma_assumes, also, ma_see), fixed = TRUE)
    expect_match(ma_print(r$value), paste(ma_assumes, also, ma_see), fixed = TRUE)
    expect_match(ma_design(r$value), paste(ma_assumes, also), fixed = TRUE)
    r <- fit_to("adjusted")
    expect_false(grepl(also, r$messages[[ma_class]], fixed = TRUE))
    expect_false(grepl(also, ma_print(r$value), fixed = TRUE))
    expect_false(grepl(also, ma_design(r$value), fixed = TRUE))
  }
})

test_that("the warning names 10 participants, and how many more", {
  d <- ma_data()
  # Ten and eleven, the numbers at the limit.
  for (more in c("", ", and 1 more")) {
    d$treat[c(1:7, 91:93, if (nzchar(more)) 94)] <- NA
    r <- ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
    expect_match(r$messages[[ma_class]], paste0(
      "Check participants 1, 2, 3, 4, 5, 6, 7, 91, 92, 93", more, " (row numbers of the data):"
    ), fixed = TRUE)
  }
  d$treat[c(1:7, 91:95)] <- NA
  r <- ma_capture(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  expect_match(r$messages[[ma_class]], paste(
    "Check participants 1, 2, 3, 4, 5, 6, 7, 91, 92, 93, and 2 more (row numbers of the data):"
  ), fixed = TRUE)
  expect_identical(r$value$n_missing_assignment, ma_counts(treat = 12))
})

test_that("a fit made before the counts prints and reports as it did", {
  d <- ma_data()
  d$treat[5] <- NA
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  fit$n_missing_assignment <- NULL
  expect_false(grepl(ma_heading, ma_print(fit), fixed = TRUE))
  expect_false(grepl(ma_heading, ma_print(summary(fit)), fixed = TRUE))
  expect_false(grepl("Of the participants in the data", ma_design(fit), fixed = TRUE))
  # One in which the participants outside the model were not told apart.
  fit$pretest_n <- c(analyzed = 59L, observed = 60L, no_posttest = 0L)
  expect_match(ma_print(fit), "(60 participants, 1 not analyzed)", fixed = TRUE)
})

# ---- The other functions that take treat and pretested ------------------------------

# solomon_example with a binary outcome, a complete posttest, and four
# indicators; participants 2, 65 lack `treat`, 70 lacks `pretested`, and 3
# lacks both.
ma_other <- function() {
  d <- solomon_example
  withr::with_seed(2130012, {
    f <- stats::rnorm(120)
    for (i in 1:4) d[[paste0("i", i)]] <- f + stats::rnorm(120)
  })
  d$pass <- as.integer(d$y_post > 52)
  d$treat[c(2, 3, 65)] <- NA
  d$pretested[c(3, 70)] <- NA
  d
}

# Runs `f` on ma_other(), on its participants with a group, and on complete
# data, and checks the warning, the counts, the print, the report, and that
# `results(x)` is the same for the first two. `n` holds the counts, `model`
# is FALSE for a result that does not say what a model assumes, and `block`
# FALSE for a print that says it in its own words.
ma_check <- function(f, results, n = ma_counts(2, 1, 1), model = TRUE, block = TRUE,
                     report = TRUE) {
  d <- ma_other()
  kept <- d[!is.na(d$treat) & !is.na(d$pretested), ]
  r <- ma_capture(f(d))
  k <- ma_capture(f(kept))
  expect_identical(sum(r$classes == ma_class), 1L)
  expect_identical(setdiff(r$classes, ma_class), unique(k$classes))
  expect_match(r$messages[[ma_class]], paste0("^", sum(n), " participant\\(s\\) are left out"))
  expect_identical(grepl(ma_assumes, r$messages[[ma_class]], fixed = TRUE), model)
  expect_identical(r$value$n_missing_assignment, n)
  expect_identical(k$value$n_missing_assignment, ma_counts())
  expect_equal(results(r$value), results(k$value), tolerance = 1e-6, ignore_attr = TRUE)
  heading <- paste(ma_heading, sum(n), "participants were left out")
  expect_identical(grepl(heading, ma_print(r$value), fixed = TRUE), block)
  expect_identical(grepl(ma_assumes, ma_print(r$value), fixed = TRUE), block && model)
  expect_false(grepl(ma_heading, ma_print(k$value), fixed = TRUE))
  if (report) {
    said <- paste("Of the participants in the data,", sum(n), "were not analyzed because")
    expect_match(ma_design(r$value), said, fixed = TRUE)
    expect_identical(grepl(ma_assumes, ma_design(r$value), fixed = TRUE), model)
    expect_false(grepl("Of the participants in the data", ma_design(k$value), fixed = TRUE))
  }
  invisible(r$value)
}

test_that("the classic, 1949, categorical, and Steyn analyses say who has no group", {
  ma_check(function(d) fit_solomon_classic(y_post, treat, pretested, y_pre, data = d),
           function(x) list(x$effects, x$anova, x$history, x$conclusion))
  ma_check(function(d) fit_solomon_1949(y_post, treat, pretested, y_pre, data = d),
           function(x) list(x$groups, x$I, x$attrition))
  ma_check(function(d) fisher_solomon(pass, treat, pretested, data = d), function(x) x$tests)
  steyn <- ma_check(function(d) fit_solomon_steyn(y_post, treat, pretested, y_pre, data = d),
                    function(x) list(x$n, x$path, x$effects$tests), block = FALSE)
  expect_match(steyn$notes, "4 participant(s) with a missing condition or pretest indicator",
               fixed = TRUE, all = FALSE)
  # Group means have no participants to count.
  means <- fit_solomon_1949(post_mean = c(10, 8, 9, 7), pre_mean = c(5, 5))
  expect_false("n_missing_assignment" %in% names(means))
})

test_that("a missing pretest indicator no longer stops the classic analysis or the baseline", {
  # Both stopped with a message on something else.
  d <- solomon_example
  d$pretested[c(2, 70)] <- NA
  kept <- d[-c(2, 70), ]
  r <- ma_capture(fit_solomon_classic(y_post, treat, pretested, y_pre, data = d))
  expect_identical(r$classes, ma_class)
  expect_equal(r$value$effects, fit_solomon_classic(y_post, treat, pretested, y_pre,
                                                    data = kept)$effects)
  r <- ma_capture(baseline_solomon(y_pre, treat, pretested, data = d))
  expect_identical(r$classes, ma_class)
  expect_equal(r$value$difference, baseline_solomon(y_pre, treat, pretested, data = kept)$difference)
})

test_that("the descriptions say who has no group, without a model's assumption", {
  checks <- ma_check(
    function(d) check_solomon_assumptions(y_post, treat, pretested, y_pre, data = d),
    function(x) unclass(x)[1:4], model = FALSE, report = FALSE
  )
  # A pretested participant without a condition left the slopes untested.
  expect_true(is.finite(checks$ancova_slope_homogeneity_p))

  # The baseline comparison is of the pretested groups: participant 65, who
  # is known to be unpretested, is not lost to it.
  ma_check(function(d) baseline_solomon(y_pre, treat, pretested, data = d),
           function(x) x$groups, n = ma_counts(1, 1, 1), model = FALSE)
  expect_false("n_missing_assignment" %in%
                 names(baseline_solomon(n = c(30, 30), mean = c(50, 51), sd = c(9, 10))))
})

test_that("several treatments: the baseline, the checks, and Steyn's analysis", {
  d <- ma_six()
  pre <- which(d$pretested == 1L)
  d$treat[c(pre[1], which(d$pretested == 0L)[1])] <- NA
  d$pretested[pre[2:3]] <- NA
  kept <- d[!is.na(d$treat) & !is.na(d$pretested), ]
  runs <- list(
    list(f = function(d) baseline_solomon(y_pre, treat, pretested, control = "Control", data = d),
         n = ma_counts(1, 2), same = "comparisons"),
    list(f = function(d) check_solomon_assumptions(y_post, treat, pretested, y_pre,
                                                   control = "Control", data = d),
         n = ma_counts(2, 2), same = "brown_forsythe_cells_p"),
    list(f = function(d) fit_solomon_steyn(y_post, treat, pretested, y_pre, control = "Control",
                                           data = d),
         n = ma_counts(2, 2), same = "n")
  )
  for (run in runs) {
    r <- ma_capture(run$f(d))
    expect_identical(r$classes, ma_class)
    expect_identical(r$value$n_missing_assignment, run$n)
    k <- ma_capture(run$f(kept))
    expect_false(ma_class %in% k$classes)
    expect_equal(r$value[[run$same]], k$value[[run$same]])
  }
})

test_that("multiple imputation and the tipping point say who has no group", {
  # The same two participants lose their posttest in both sets of data.
  lose <- function(d) {
    d$y_post[rownames(d) %in% c("10", "40")] <- NA
    d
  }
  mi <- function(d) {
    d <- lose(d)
    fit_solomon_mi(y_post, treat, pretested, y_pre, data = d, m = 3, seed = 2130013)
  }
  fit <- ma_check(mi, function(x) x$effects)
  expect_identical(fit$excluded, 4L)
  # The warning is given once, not at every offset.
  ma_check(function(d) {
    d <- lose(d)
    tipping_point_solomon(y_post, treat, pretested, y_pre, deltas = c(-2, 2), m = 3,
                          seed = 2130013, data = d)
  }, function(x) x$results)
})

test_that("maximum likelihood, which needs complete data, names what is missing", {
  d <- ma_other()
  expect_error(
    fit_solomon_ml(y_post, treat, pretested, y_pre, data = d),
    paste("fit_solomon_ml() requires `treat` and `pretested` for every participant. For 4",
          "participant(s), their `treat` or `pretested` is missing (2 lack only `treat`, 1 lacks",
          "only `pretested`, and 1 lacks both). Check participants 2, 3, 65, 70 (row numbers of",
          "the data): the design sets both for every participant."),
    fixed = TRUE
  )
})

test_that("the comparison of the methods warns once and gives every method the same participants", {
  x <- ma_check(
    function(d) compare_solomon_methods(y_post, treat, pretested, y_pre,
                                        methods = c("glm", "ml", "classic"), data = d),
    function(x) x$results, report = FALSE
  )
  expect_identical(nrow(x$skipped), 0L)
})

test_that("the SEM functions say who has no group", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  sem <- function(ancova) {
    function(d) fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = ancova, data = d)
  }
  ma_check(sem(FALSE), function(x) x$effects)
  # The ANCOVA is of the pretested groups.
  ma_check(sem(TRUE), function(x) x$effects, n = ma_counts(1, 1, 1))
  items <- paste0("i", 1:4)
  latent <- ma_check(function(d) fit_solomon_sem_latent(d, items, d$treat, d$pretested),
                     function(x) x$effects)
  expect_identical(latent$invariance$n_missing_assignment, ma_counts(2, 1, 1))
  expect_match(ma_print(latent$invariance), ma_heading, fixed = TRUE)
  ma_check(function(d) invariance_solomon(d, items, d$treat, d$pretested), function(x) x$tests)

  # Of lavaan's warnings when it fits the models, only the one on the missing
  # groups is left out: another, given here before each of the three fits, is
  # passed on.
  cfa <- lavaan::cfa
  testthat::local_mocked_bindings(cfa = function(...) {
    warning("another warning of lavaan", call. = FALSE)
    do.call(cfa, list(...))
  }, .package = "lavaan")
  d <- ma_other()
  r <- ma_capture(invariance_solomon(d, items, d$treat, d$pretested))
  expect_identical(sum(r$classes == ma_class), 1L)
  expect_identical(sum(r$messages == "another warning of lavaan"), 3L)
  expect_no_match(r$messages, "contains missing values")
})

test_that("fit_solomon_mmrm() gives the rows and the participants that lack a code", {
  # Three rows of two participants lack a code that another row gives, and
  # every row of a third lacks `treat`.
  id <- rep(1:4, each = 3)
  treat <- ma_na(rep(c(1L, 0L, 1L, 0L), each = 3), c(2, 3, 7:9))
  pretested <- ma_na(rep(c(1L, 1L, 0L, 0L), each = 3), 5)
  r <- ma_capture(.mmrm_missing_assignment(treat, pretested, id,
                                           keep = !is.na(treat) & !is.na(pretested)))
  expect_identical(r$value, ma_counts(treat = 1))
  expect_identical(r$classes, c(ma_class, "simpleWarning"))
  expect_match(r$messages[["simpleWarning"]], "^3 row\\(s\\) of 2 participant\\(s\\) are left out")
})

test_that("fit_solomon_mmrm() counts each participant once", {
  skip_if_not(.mmrm_available(), "mmrm 0.3.13 is not installed")
  long_of <- function(d) {
    long <- do.call(rbind, lapply(1:2, function(o) {
      cbind(d[c("treat", "pretested", "y_pre")], id = seq_len(nrow(d)), occasion = o,
            y = d$y_post + withr::with_seed(2130014 + o, stats::rnorm(120, 0, 4))[seq_len(nrow(d))])
    }))
    long[order(long$id), ]
  }
  long <- long_of(ma_other())
  fit_to <- function(data) {
    ma_capture(fit_solomon_mmrm(y, treat, pretested, id, occasion, y_pre, data = data,
                                df = "satterthwaite"))
  }
  r <- fit_to(long)
  expect_identical(r$classes, ma_class)
  # A participant has several rows, so no row number is given.
  expect_match(r$messages[[ma_class]], "^4 participant\\(s\\) are left out because .* and 1 lacks both\\)")
  expect_match(r$messages[[ma_class]],
               "group of the design. The design sets both for every participant.", fixed = TRUE)
  expect_identical(r$value$n_missing_assignment, ma_counts(2, 1, 1))
  k <- fit_to(long[!is.na(long$treat) & !is.na(long$pretested), ])
  expect_identical(k$classes, character(0))
  expect_equal(r$value$effects, k$value$effects, tolerance = 1e-6)
  expect_match(ma_print(r$value), paste(ma_heading, "4 participants were left out"), fixed = TRUE)
  expect_match(ma_design(r$value), "Of the participants in the data, 4 were not analyzed",
               fixed = TRUE)
  # Participant 2, pretested, has a pretest and no condition.
  expect_identical(r$value$pretest_n,
                   c(analyzed = 58L, observed = 59L, no_posttest = 0L, no_condition = 1L))

  # A code missing in one row only: the row is left out, not the participant.
  partly <- long_of(solomon_example)
  partly$treat[partly$id == 20 & partly$occasion == 2] <- NA
  r <- fit_to(partly)
  expect_identical(r$classes, "simpleWarning")
  expect_match(r$messages, "^1 row\\(s\\) of 1 participant\\(s\\) are left out because `treat` or")
  expect_identical(r$value$n_missing_assignment, ma_counts())
  # Each code in a row of its own: no row has both.
  partly$treat[partly$id == 20 & partly$occasion == 2] <- 1L
  partly$treat[partly$id == 20 & partly$occasion == 1] <- NA
  partly$pretested[partly$id == 20 & partly$occasion == 2] <- NA
  r <- fit_to(partly)
  expect_identical(r$classes, ma_class)
  expect_identical(r$value$n_missing_assignment, ma_counts(both = 1))
})

test_that("fit_solomon_sem() counts a missing assignment apart from a missing score, under both inferences", {
  skip_on_cran()
  skip_if_not_installed("lavaan")
  d <- solomon_example
  pretested <- which(d$pretested == 1)
  # Three without a treatment condition, one of them without a pretest and one
  # without a posttest as well; two others lack a posttest only, and one a
  # pretest only.
  d$treat[pretested[c(1, 5, 9)]] <- NA
  d$y_pre[pretested[c(5, 12)]] <- NA
  d$y_post[pretested[c(9, 14, 20)]] <- NA
  known <- d[!is.na(d$treat), ]
  quiet <- function(e) suppressMessages(suppressWarnings(e))
  for (inference in c("satterthwaite", "wald")) {
    for (ancova in c(FALSE, TRUE)) {
      fit <- function(data) quiet(fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = ancova,
                                                  inference = inference, data = data))
      with_them <- fit(d)
      without <- fit(known)
      expect_equal(with_them$effects, without$effects, tolerance = 1e-5)
      expect_identical(with_them$n_missing_assignment, c(treat = 3L, pretested = 0L, both = 0L))
      expect_identical(with_them$inference, without$inference)
      # Only those of a group are among the participants with one score.
      if (ancova) {
        expect_equal(unname(unlist(with_them$incomplete)), c(1, 2))
        expect_identical(with_them$inference, "wald")
      }
    }
  }
})
