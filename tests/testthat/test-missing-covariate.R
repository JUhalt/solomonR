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
# calls with master (4f9df77). Random numbers are drawn only in two tests,
# with seeds 1930100 to 1930104 (withr::local_seed()).
#
# The maintainer's decisions of 2026-12-21: a pretested participant who
# lacks both the pretest and a covariate gets a warning of their own,
# `solomonR_missing_pretest_covariate_warning`, naming them by their row
# numbers in the data, under either handling, with the row numbers in
# `missing_pretest_covariate_rows` and no one counted twice; and in the
# four-group design the groups are named as in the design statement,
# whatever the conditions are called.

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
mc_both <- "solomonR_missing_pretest_covariate_warning"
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
  # without it: the pretest's warning counts them, and this one is not
  # given; the warning on lacking both names them.
  r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = "drop"))
  expect_identical(r$classes, c("solomonR_missing_pretest_warning", mc_both))
  expect_identical(sum(r$value$n_missing_covariate), 0L)

  # Under "indicator", which would keep participant 5 with the covariate,
  # the covariate alone keeps them out.
  # (Model-based covariance: under HC3 the one participant kept without a
  # pretest, at leverage 1, adds the warning of "HC3 at leverage 1".)
  r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = "indicator", robust = "none"))
  expect_setequal(r$classes, c("solomonR_missing_pretest_warning", mc_class, mc_both))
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
  drop <- suppressWarnings(fit_call(missing_pretest = "drop"))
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

# ---- The maintainer's decisions of 2026-12-21 ----------------------------------------

# The groups listed in the design statement of report_solomon(fit), in
# their order there.
mc_design_groups <- function(fit, design = NULL) {
  text <- paste(report_solomon(fit, design = design)$design, collapse = " ")
  listed <- regmatches(text, regexec("analyzed in the (.+?) groups", text))[[1]][2]
  strsplit(sub(", and ", ", ", listed, fixed = TRUE), ", ", fixed = TRUE)[[1]]
}

# The groups named in a sentence ("1 in the pretested treatment group").
mc_named_groups <- function(text) {
  hits <- regmatches(text, gregexpr("[0-9]+ in the [^,.]+? group", text))[[1]]
  sub("^[0-9]+ in the (.+) group$", "\\1", hits)
}

test_that("without a pretest, \"indicator\" warns of a missing covariate as \"drop\" does", {
  # There is no pretest to lack, so the two handlings are the same fit, with
  # the same warning. "indicator" stopped with "argument to 'which' is not
  # logical".
  d <- mc_data()
  d$z <- mc_na(d$z, c(5, 65, 66))
  m <- mai2020
  m$z <- seq_len(nrow(m)) / 10
  m$z <- mc_na(m$z, which(!is.na(m$post_behavior))[c(5, 90)])
  fits <- list(
    function(...) fit_solomon_glm(y_post, treat, pretested, covariates = "z", data = d, ...),
    function(...) fit_solomon_glm(post_behavior, condition, pretested, covariates = "z",
                                  control = "Control", data = m, ...)
  )
  for (i in 1:2) {
    drop <- mc_capture(fits[[i]](missing_pretest = "drop"))
    ind <- mc_capture(fits[[i]](missing_pretest = "indicator"))
    expect_identical(ind$classes, mc_class)
    expect_identical(ind$messages, drop$messages)
    expect_match(ind$messages, sprintf(
      "^%d participant\\(s\\) who have a posttest and every other variable of the model are left out",
      c(3L, 2L)[i]))
    expect_identical(sum(ind$value$n_missing_covariate), c(3L, 2L)[i])
    expect_identical(ind$value$n_missing_covariate, drop$value$n_missing_covariate)
    expect_null(ind$value$missing_pretest_covariate_rows)
    expect_identical(ind$value$effects, drop$value$effects)
    expect_identical(utils::capture.output(print(ind$value)), utils::capture.output(print(drop$value)))
  }
})

test_that("a pretested participant lacking both the pretest and a covariate is named by row", {
  # Participant 5 lacks both the pretest and the covariate; participant 9
  # lacks the pretest only.
  d <- mc_data()
  d$y_pre <- mc_na(d$y_pre, c(5, 9))
  d$z <- mc_na(d$z, 5)
  for (handling in c("drop", "indicator")) {
    r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = handling, robust = "none"))
    expect_identical(r$classes, c("solomonR_missing_pretest_warning",
                                  if (handling == "indicator") mc_class, mc_both))
    msg <- r$messages[r$classes == mc_both]
    expect_match(msg, paste(
      "^Participant 5 \\(row number of the data\\) is missing both the pretest and a",
      "covariate \\(z\\): 1 in the pretested treatment group\\. This participant has a",
      "posttest but is left out of the model\\. "
    ))
    expect_match(msg, "\"Participants with a missing covariate\" in ?fit_solomon_glm",
                 fixed = TRUE)
    expect_identical(r$value$missing_pretest_covariate_rows, 5L)
    expect_identical(sum(r$value$n_missing_pretest), 1L)
    if (handling == "drop") {
      expect_match(msg, paste(
        "Under missing_pretest = \"drop\", observing the covariate would not bring them into",
        "the model, so the warning on missing pretests counts them, and they are not counted",
        "among the participants left out for a missing covariate."
      ), fixed = TRUE)
      expect_identical(sum(r$value$n_missing_covariate), 0L)
      expect_match(r$messages[1], "^2 pretested participant\\(s\\) have missing pretest")
    } else {
      expect_match(msg, paste(
        "Under missing_pretest = \"indicator\", observing the covariate would bring them into",
        "the model, so they are counted among the participants left out for a missing",
        "covariate, not among those the indicator keeps."
      ), fixed = TRUE)
      expect_identical(r$value$n_missing_covariate,
                       stats::setNames(c(1L, 0L, 0L, 0L), mc_groups))
    }
  }
})

test_that("the texts read well when the only one left out lacks the pretest as well", {
  # Participants 9 and 12 lack the pretest only, 5 the pretest and the
  # covariate, and then 6 too, or 65, who is unpretested, the covariate.
  said <- function(both, covariate = both) {
    d <- mc_data()
    d$y_pre <- mc_na(d$y_pre, c(9, 12, both))
    d$z <- mc_na(d$z, covariate)
    r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = "indicator"))
    list(warning = r$messages[r$classes == mc_class], print = gsub("\\s+", " ", paste(
      trimws(utils::capture.output(print(r$value))), collapse = " ")))
  }
  one <- said(5)
  expect_match(one$warning, paste(
    "^1 participant\\(s\\) who have a posttest and every other variable of the model but the",
    "pretest are left out because a covariate is missing \\(z\\): 1 in the"))
  expect_match(one$print, paste(
    "1 participant who had a posttest and every other variable of the model but the pretest was",
    "left out because a covariate was missing (z): 1 in the"), fixed = TRUE)
  two <- said(5:6)
  expect_match(two$warning, "of the model (but, for 2 of them, the pretest) are left out", fixed = TRUE)
  expect_match(two$print, "of the model (but, for 2 of them, the pretest) were left out", fixed = TRUE)
  two <- said(5, c(5, 65))
  expect_match(two$warning, "of the model (but, for 1 of them, the pretest) are left out", fixed = TRUE)
  expect_match(two$print, "of the model (but, for 1 of them, the pretest) were left out", fixed = TRUE)
})

test_that("no participant left out with a posttest is counted twice, or not at all", {
  # Participant 10 lacks the posttest, the pretest, and the covariate;
  # 9 and 22 lack the pretest only; 20 (pretested) and 70 (unpretested)
  # lack a covariate only; 5 lacks the pretest and z, and 40 the pretest, z,
  # and g.
  d <- mc_data()
  d$y_post <- mc_na(d$y_post, 10)
  d$y_pre <- mc_na(d$y_pre, c(5, 9, 10, 22, 40))
  d$z <- mc_na(d$z, c(5, 10, 20, 40))
  d$g <- mc_na(d$g, c(40, 70))
  with_posttest <- sum(!is.na(d$y_post))

  r <- mc_capture(mc_fit(d, covariates = c("z", "g"), robust = "none", missing_pretest = "drop"))
  fit <- r$value
  expect_identical(fit$missing_pretest_covariate_rows, c(5L, 40L))
  expect_identical(fit$n_missing_covariate, stats::setNames(c(1L, 0L, 1L, 0L), mc_groups))
  expect_identical(sum(fit$n_missing_pretest), 2L)
  # Under "drop" the three sets are apart and together make up the loss.
  expect_identical(with_posttest - stats::nobs(fit$model),
                   sum(fit$n_missing_pretest) + sum(fit$n_missing_covariate) +
                     length(fit$missing_pretest_covariate_rows))
  expect_match(r$messages[r$classes == mc_both], paste(
    "^Participants 5, 40 \\(row numbers of the data\\) are missing both the pretest and a",
    "covariate \\(z for 2 and g for 1\\): 1 in the pretested treatment group and 1 in the",
    "pretested control group\\. They have a posttest but are left out of the model\\."
  ))

  r <- mc_capture(mc_fit(d, covariates = c("z", "g"), missing_pretest = "indicator",
                         robust = "none"))
  fit <- r$value
  expect_identical(fit$missing_pretest_covariate_rows, c(5L, 40L))
  expect_identical(fit$n_missing_covariate, stats::setNames(c(2L, 1L, 1L, 0L), mc_groups))
  # The indicator keeps 9 and 22; everyone else left out with a posttest
  # is counted once, by the covariate.
  expect_identical(sum(fit$n_missing_pretest), 2L)
  expect_identical(with_posttest - stats::nobs(fit$model), sum(fit$n_missing_covariate))
  expect_identical(sum(fit$n_missing_covariate), 4L)
})

test_that("more than 10 such participants are given as the first 10 and how many more", {
  shown <- function(n, handling) {
    d <- mc_data()
    d$y_pre <- mc_na(d$y_pre, seq_len(n))
    d$z <- mc_na(d$z, seq_len(n))
    r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = handling, robust = "none"))
    expect_identical(r$value$missing_pretest_covariate_rows, seq_len(n))
    r$messages[r$classes == mc_both]
  }
  for (handling in c("drop", "indicator")) {
    expect_match(shown(10L, handling), paste0(
      "^Participants 1, 2, 3, 4, 5, 6, 7, 8, 9, 10 \\(row numbers of the data\\) are missing",
      " both the pretest and a covariate \\(z\\): 10 in the pretested treatment group\\."
    ))
    expect_match(shown(11L, handling),
                 "^Participants 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, and 1 more \\(row numbers")
    expect_match(shown(13L, handling),
                 "^Participants 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, and 3 more \\(row numbers")
  }
})

test_that("the row numbers are those of the data given, with or without an id column", {
  # Four groups: the rows of solomon_example in a random order, with an id
  # column the fit does not take. The row numbers are positions in the
  # data, so the id of each participant named is `id[rows]`.
  withr::local_seed(1930100)
  d <- mc_data()[sample(120L), ]
  d$id <- sample(1001:1120)
  pretested <- which(d$pretested == 1L)
  lack <- sort(pretested[c(3, 17)])
  d$y_pre[lack] <- NA
  d$z[lack] <- NA
  for (handling in c("drop", "indicator")) {
    with_data <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = handling,
                                   robust = "none"))
    expect_identical(with_data$value$missing_pretest_covariate_rows, lack)
    expect_match(with_data$messages[with_data$classes == mc_both],
                 sprintf("^Participants %d, %d \\(row numbers of the data\\)", lack[1], lack[2]))
    expect_true(all(is.na(d$z[d$id %in% d$id[lack]])))
    # The same vectors given without `data`, and so without an id column.
    vectors <- mc_capture(fit_solomon_glm(d$y_post, d$treat, d$pretested, d$y_pre,
                                          covariates = d["z"], missing_pretest = handling,
                                          robust = "none"))
    expect_identical(vectors$value$missing_pretest_covariate_rows, lack)
    expect_identical(vectors$messages, with_data$messages)
  }

  # Several treatments: mai2020 has an id column; its rows reversed, so
  # that its row names differ from the row numbers too.
  m <- mai2020[rev(seq_len(nrow(mai2020))), ]
  ids <- m$id[m$pretested == 1L & !is.na(m$post_behavior)][c(2, 5)]
  lack <- which(m$id %in% ids)
  m$pre_behavior[lack] <- NA
  m$gender[lack] <- NA
  r <- mc_capture(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                  control = "Control", covariates = "gender", data = m,
                                  robust = "none"))
  expect_identical(r$value$missing_pretest_covariate_rows, lack)
  expect_identical(sort(m$id[r$value$missing_pretest_covariate_rows]), sort(ids))
  expect_match(r$messages[r$classes == mc_both],
               sprintf("^Participants %d, %d \\(row numbers of the data\\)", lack[1], lack[2]))
})

test_that("the several-treatment path names them under either handling", {
  m <- mai2020
  both <- c(which(m$pretested == 1L & m$condition == "RP" & !is.na(m$post_behavior))[1],
            which(m$pretested == 1L & m$condition == "Control" & !is.na(m$post_behavior))[2])
  only <- which(m$pretested == 0L & m$condition == "GS" & !is.na(m$post_behavior))[1]
  m$pre_behavior[both] <- NA
  m$gender[c(both, only)] <- NA
  groups <- c(paste("pretested", c("RP", "GS", "Control")),
              paste("unpretested", c("RP", "GS", "Control")))
  for (handling in c("drop", "indicator")) {
    r <- mc_capture(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                    control = "Control", covariates = "gender", data = m,
                                    missing_pretest = handling, robust = "none"))
    fit <- r$value
    expect_identical(r$classes, c("solomonR_missing_pretest_warning", mc_class, mc_both))
    expect_identical(fit$missing_pretest_covariate_rows, sort(both))
    expect_match(r$messages[r$classes == mc_both], sprintf(paste0(
      "^Participants %d, %d \\(row numbers of the data\\) are missing both the pretest and a ",
      "covariate \\(gender\\): 1 in the pretested RP group and 1 in the pretested Control ",
      "group\\. They have a posttest but are left out of the model\\. Under missing_pretest ",
      "= \"%s\""), min(both), max(both), handling))
    expected <- stats::setNames(as.integer(groups == "unpretested GS"), groups)
    if (handling == "indicator") {
      expected[c("pretested RP", "pretested Control")] <- 1L
    }
    expect_identical(fit$n_missing_covariate, expected)
    expect_identical(sum(fit$n_missing_pretest), 0L)
  }
})

test_that("nothing is said of lacking both when no one lacks both", {
  # Complete data: an empty element.
  r <- mc_capture(mc_fit(mc_data(), covariates = "z"))
  expect_identical(r$classes, character(0))
  expect_identical(r$value$missing_pretest_covariate_rows, integer(0))

  # A participant who also lacks the posttest is out whatever the pretest
  # and the covariate, and is not named; nor is an unpretested participant
  # without a covariate, who has no pretest to lack.
  d <- mc_data()
  d$y_post <- mc_na(d$y_post, 5)
  d$y_pre <- mc_na(d$y_pre, 5)
  d$z <- mc_na(d$z, c(5, 61))
  for (handling in c("drop", "indicator")) {
    r <- mc_capture(mc_fit(d, covariates = "z", missing_pretest = handling, robust = "none"))
    expect_false(mc_both %in% r$classes)
    expect_identical(r$value$missing_pretest_covariate_rows, integer(0))
  }

  # Without covariates, or without a pretest, the element is NULL.
  d <- mc_data()
  d$y_pre <- mc_na(d$y_pre, 5)
  fit <- suppressWarnings(mc_fit(d))
  expect_null(fit$missing_pretest_covariate_rows)
  expect_true("missing_pretest_covariate_rows" %in% names(fit))
  d$z <- mc_na(d$z, 5)
  r <- mc_capture(fit_solomon_glm(y_post, treat, pretested, covariates = "z", data = d))
  expect_identical(r$classes, mc_class)
  expect_null(r$value$missing_pretest_covariate_rows)
  expect_true("missing_pretest_covariate_rows" %in% names(r$value))
})

test_that("the counts hold for random patterns of missing values", {
  # Missing posttests, pretests, and covariates at random, in four groups
  # and in six, under either handling. Seeds 1930101 to 1930104.
  seeds <- 1930101:1930104
  for (s in seq_along(seeds)) {
    withr::local_seed(seeds[s])
    six <- s > 2L
    if (six) {
      d <- mai2020
      d$z <- stats::rnorm(nrow(d))
      names(d)[match(c("post_behavior", "pre_behavior"), names(d))] <- c("y_post", "y_pre")
      d$treat <- d$condition
    } else {
      d <- mc_data()
    }
    n <- nrow(d)
    d$y_post[sample(n, 8)] <- NA
    d$y_pre[sample(which(d$pretested == 1L), 10)] <- NA
    d$z[sample(n, 12)] <- NA
    lacks <- which(d$pretested == 1L & is.na(d$y_pre) & is.na(d$z) & !is.na(d$y_post))
    for (handling in c("drop", "indicator")) {
      fit <- suppressWarnings(fit_solomon_glm(
        y_post, treat, pretested, y_pre, covariates = "z", data = d,
        control = if (six) "Control", missing_pretest = handling, robust = "none"
      ))
      info <- paste(seeds[s], handling)
      expect_identical(fit$missing_pretest_covariate_rows, lacks, info = info)
      lost <- sum(!is.na(d$y_post)) - stats::nobs(fit$model)
      if (handling == "drop") {
        expect_identical(lost, sum(fit$n_missing_pretest) + sum(fit$n_missing_covariate) +
                           length(lacks), info = info)
      } else {
        expect_identical(lost, sum(fit$n_missing_covariate), info = info)
      }
    }
  }
})

test_that("the groups are named as in the design statement, whatever the conditions are called", {
  # Four groups with the conditions named: "pretested treatment" and so on,
  # as in the design statement, not "pretested drug".
  d <- mc_data()
  d$arm <- ifelse(d$treat == 1L, "drug", "placebo")
  d$z <- mc_na(d$z, c(5, 61))
  d$y_pre <- mc_na(d$y_pre, 40)
  d$z <- mc_na(d$z, 40)
  r <- mc_capture(fit_solomon_glm(y_post, arm, pretested, y_pre, covariates = "z",
                                  control = "placebo", data = d, robust = "none",
                                  missing_pretest = "drop"))
  fit <- r$value
  expect_identical(names(fit$n_missing_covariate), mc_groups)
  expect_identical(mc_design_groups(fit), mc_groups)
  expect_identical(mc_design_groups(fit, list(randomized = rep(30, 4))), mc_groups)
  expect_identical(mc_named_groups(r$messages[r$classes == mc_class]),
                   c("pretested treatment", "unpretested treatment"))
  expect_identical(mc_named_groups(r$messages[r$classes == mc_both]), "pretested control")
  sentence <- grep("^In addition", report_solomon(fit)$design, value = TRUE)
  expect_identical(mc_named_groups(sentence), c("pretested treatment", "unpretested treatment"))
  block <- paste(trimws(utils::capture.output(print(fit))), collapse = " ")
  expect_match(block, "1 in the pretested treatment group and 1 in the unpretested treatment",
               fixed = TRUE)
  expect_false(grepl("drug|placebo", paste(r$messages[r$classes %in% c(mc_class, mc_both)],
                                           sentence, collapse = " ")))

  # With the conditions unnamed, the same names.
  plain <- suppressWarnings(mc_fit(d, covariates = "z", robust = "none", missing_pretest = "drop"))
  expect_identical(plain$n_missing_covariate, fit$n_missing_covariate)

  # Several treatments: by the conditions, in the order and the words of
  # the design statement.
  m <- mai2020
  m$gender[c(1, 2, 150)] <- NA
  fit6 <- suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                           control = "Control", covariates = "gender",
                                           data = m))
  expect_identical(names(fit6$n_missing_covariate), mc_design_groups(fit6))
  sentence <- grep("^In addition", report_solomon(fit6)$design, value = TRUE)
  expect_true(all(mc_named_groups(sentence) %in% mc_design_groups(fit6)))
})
