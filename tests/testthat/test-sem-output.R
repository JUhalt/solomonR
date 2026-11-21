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
