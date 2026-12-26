# The numbers of participants in the texts of marginal_solomon() when the
# fit keeps pretested participants without a pretest (issue #214).
#
# Both standardizations of the pretested cells are over the participants
# that `missing_pretest = "indicator"` keeps without a pretest as well as
# over those with one, so `standardized` counts them. The sentence on
# `pretest_center = "observed"` is about the participants with a pretest,
# and named the sum: "every pretested participant with a pretest (60)", of
# whom 58 had one. Every number is compared here with a count from the data.
# The data are drawn with seed 2130020.

mk_flat <- function(x) gsub("\\s+", " ", paste(trimws(x), collapse = " "))
mk_print <- function(x) mk_flat(utils::capture.output(print(x)))
mk_report <- function(x) mk_flat(report_solomon(x)$results)

# solomon_example with a yes/no outcome, a count, an exposure, and a
# covariate. Rows 1 to 60 are pretested.
mk_data <- function() {
  d <- solomon_example
  d$passed <- as.integer(d$y_post > stats::median(d$y_post))
  withr::with_seed(2130020, {
    d$days <- round(stats::runif(120, 5, 15), 1)
    d$visits <- stats::rpois(120, d$days * exp(-0.5 + 0.02 * (d$y_post - 50)))
    d$z <- round(stats::rnorm(120), 2)
  })
  d
}

# The counts by hand, from the data alone: the pretested participants with
# every variable of the model but the pretest (`analyzed`), those of them
# without a pretest (`kept`), and the pretested participants with a pretest
# who are standardized over only under "observed" (`outside`), or lack a
# covariate and are left out of it (`left`).
mk_count <- function(d, outcome, covariate = NULL, exposure = NULL) {
  pre <- d$pretested == 1L
  y <- !is.na(d[[outcome]])
  z <- if (is.null(covariate)) TRUE else !is.na(d[[covariate]])
  e <- if (is.null(exposure)) TRUE else !is.na(d[[exposure]])
  has <- !is.na(d$y_pre)
  list(kept = sum(pre & y & z & e & !has), analyzed = sum(pre & y & z & e),
       with = sum(pre & z & has), outside = sum(pre & z & has & !(y & e)),
       no_outcome = sum(pre & z & has & !y), left = sum(pre & has & !z & !(y & z & e)),
       all_with = sum(pre & has))
}

# The phrase for the "observed" standardization, from the counts by hand.
mk_said <- function(n, score = "a pretest") {
  outside <- if (n$outside == n$no_outcome) {
    sprintf("%d without an outcome", n$outside)
  } else {
    sprintf("%d not analyzed, %d of them without an outcome", n$outside, n$no_outcome)
  }
  paste0(
    if (n$left) sprintf("%d of the %d pretested participants with %s (%s)", n$with, n$all_with,
                        score, outside) else
      sprintf("every pretested participant with %s (%d, %s)", score, n$with, outside),
    sprintf(" and the %d kept without a pretest", n$kept)
  )
}

mk_marginal <- function(d, center, outcome = "passed", ...) {
  suppressWarnings(marginal_solomon(fit_solomon_glm(
    d[[outcome]], d$treat, d$pretested, d$y_pre, pretest_center = center,
    missing_pretest = "indicator", ...
  ), method = "delta"))
}

test_that("the example of issue #214 counts 58 with a pretest and names the 2 kept", {
  d <- mk_data()
  d$y_pre[c(1, 9)] <- NA
  d$passed[5] <- NA
  n <- mk_count(d, "passed")
  expect_identical(n$with, 58L)
  expect_identical(n$kept, 2L)
  said <- "every pretested participant with a pretest (58, 1 without an outcome) and the 2 kept without a pretest"
  expect_identical(mk_said(n), said)
  observed <- mk_marginal(d, "observed", family = stats::poisson())
  expect_match(mk_print(observed), paste0(
    "Rates standardized over the pretest among every pretested participant with a pretest and ",
    "the 2 kept without a pretest (pretest_center = \"observed\")."
  ), fixed = TRUE)
  expect_match(mk_print(observed), paste0("Pretested cells standardized over ", said,
                                          " (pretest_center = \"observed\")."), fixed = TRUE)
  expect_match(mk_print(observed),
               "Over the 59 pretested participants analyzed instead, the contrasts below move.",
               fixed = TRUE)
  expect_match(mk_report(observed), paste0("The pretested cells were standardized over ",
                                           mk_said(n, "a pretest score"), ", which "),
               fixed = TRUE)
  # The counts are of every participant standardized over, as before.
  expect_identical(observed$standardized[["observed"]], n$with + n$kept)
  expect_identical(observed$standardized[["analyzed"]], n$analyzed)
  # Under the default center, the other standardization is worded alike.
  analyzed <- mk_marginal(d, "analyzed", family = stats::poisson())
  expect_match(mk_print(analyzed), paste0("Over ", said, " instead,"), fixed = TRUE)
  expect_match(mk_report(analyzed),
               paste0("Standardized over ", mk_said(n, "a pretest score"), " instead,"),
               fixed = TRUE)
})

test_that("the numbers are those of the data with a covariate and an exposure missing", {
  d <- mk_data()
  # Without a pretest: six, of whom one lacks the outcome, one the
  # covariate, and one the exposure, and three are kept.
  d$y_pre[c(1, 9, 31, 32, 40, 41)] <- NA
  d$visits[c(5, 6, 32)] <- NA
  d$z[c(1, 12, 5, 45)] <- NA
  d$days[c(9, 20, 21)] <- NA
  n <- mk_count(d, "visits", "z", "days")
  expect_identical(n$kept, 3L)
  expect_identical(n$left, 3L)
  expect_identical(n$with, 51L)
  expect_identical(n$outside, 3L)
  expect_identical(n$no_outcome, 1L)
  for (center in c("observed", "analyzed")) {
    m <- mk_marginal(d, center, "visits", family = stats::poisson(), covariates = d["z"],
                     exposure = d$days)
    expect_identical(sum(m$n_missing_pretest), n$kept, info = center)
    expect_identical(m$standardized[["analyzed"]], n$analyzed, info = center)
    expect_identical(m$standardized[["observed"]], n$with + n$kept, info = center)
    expect_match(mk_print(m), mk_said(n), fixed = TRUE, info = center)
    expect_match(mk_report(m), mk_said(n, "a pretest score"), fixed = TRUE, info = center)
    expect_match(mk_print(m), sprintf("the %d pretested participants analyzed", n$analyzed),
                 fixed = TRUE, info = center)
  }
  m <- mk_marginal(d, "observed", "visits", family = stats::poisson(), covariates = d["z"],
                   exposure = d$days)
  expect_match(mk_print(m), paste0(
    "Rates standardized over the pretest among 51 of the 54 pretested participants with a ",
    "pretest and the 3 kept without a pretest (pretest_center = \"observed\")."
  ), fixed = TRUE)
})

test_that("without missing outcomes only the first line names the kept", {
  d <- mk_data()
  d$y_pre[c(1, 9)] <- NA
  m <- mk_marginal(d, "observed", family = stats::binomial())
  expect_false(m$pretest_sensitivity$differ)
  expect_match(mk_print(m), "with a pretest and the 2 kept without a pretest (pretest_center",
               fixed = TRUE)
  expect_no_match(mk_print(m), "Pretested cells standardized over", fixed = TRUE)
})

test_that("the texts stay as they were under drop and with every pretest", {
  d <- mk_data()
  d$passed[c(5, 6)] <- NA
  before <- "every pretested participant with a pretest (60, 2 without an outcome)"
  first <- paste("Risks standardized over the pretest among every pretested participant with a",
                 "pretest (pretest_center = \"observed\").")
  for (handling in c("indicator", "drop")) {
    m <- suppressWarnings(marginal_solomon(fit_solomon_glm(
      passed, treat, pretested, y_pre, data = d, family = stats::binomial(),
      pretest_center = "observed", missing_pretest = handling
    ), method = "delta"))
    expect_match(mk_print(m), paste0("standardized over ", before, " (pretest_center"),
                 fixed = TRUE, info = handling)
    expect_match(mk_print(m), first, fixed = TRUE, info = handling)
    expect_no_match(mk_print(m), "kept without a pretest", fixed = TRUE)
  }
  d$y_pre[c(1, 9)] <- NA
  m <- suppressWarnings(marginal_solomon(fit_solomon_glm(
    passed, treat, pretested, y_pre, data = d, family = stats::binomial(),
    pretest_center = "observed", missing_pretest = "drop"
  ), method = "delta"))
  expect_match(mk_print(m), "every pretested participant with a pretest (58, 2 without an outcome) (",
               fixed = TRUE)
  expect_match(mk_print(m), first, fixed = TRUE)
})

test_that("the center notes and the figures count the participants with a pretest", {
  # The fit's own texts, with one treatment and with several, already count
  # only the participants with a pretest; marginal_solomon() takes one
  # treatment.
  d <- mk_data()
  d$y_pre[c(1, 9, 40)] <- NA
  d$y_post[c(5, 6, 40)] <- NA
  n <- mk_count(d, "y_post")
  expect_identical(c(n$with, n$kept, n$outside), c(57L, 2L, 2L))
  six <- data.frame(y_post = mai2020$post_behavior, treat = mai2020$condition,
                    pretested = mai2020$pretested, y_pre = mai2020$pre_behavior)
  lost <- which(six$pretested == 1L & !is.na(six$y_pre) & !is.na(six$y_post))[c(2, 9, 30)]
  six$y_pre[lost] <- NA
  n6 <- mk_count(six, "y_post")
  for (center in c("analyzed", "observed")) {
    four <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                                             pretest_center = center))
    many <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = six,
                                             control = "Control", pretest_center = center))
    for (case in list(list(four, n), list(many, n6))) {
      fit <- case[[1]]
      k <- case[[2]]
      text <- mk_print(fit)
      expect_identical(fit$pretest_n[["analyzed"]], k$analyzed - k$kept, info = center)
      expect_identical(fit$pretest_n[["observed"]], k$with, info = center)
      expect_match(text, sprintf("(%d participants, %d without a posttest", k$with, k$outside),
                   fixed = TRUE, info = center)
      expect_match(text, sprintf(if (center == "analyzed") {
        "of the %d pretested participants analyzed with a pretest"
      } else {
        "(%d participants)"
      }, k$analyzed - k$kept), fixed = TRUE, info = center)
      caption <- mk_flat(plot_sensitization(fit)$labels$caption)
      expect_match(caption, sprintf("kept without a pretest: %d (", k$kept), fixed = TRUE,
                   info = center)
      if (center == "analyzed") {
        expect_match(caption, sprintf("the %d pretested participants analyzed with a pretest",
                                      k$analyzed - k$kept), fixed = TRUE)
      }
    }
  }
})
