# Results of the base of the implementing pull request of issue #143
# (commit f20dc5a, master with pull requests #196, the small-sample omnibus
# tests of #45, and #200, the participants left out for a missing covariate
# of #193), before `sensitization_contrast` and the element
# `sensitization_check` were added, for the test in
# tests/testthat/test-sensitization-check.R that, with the default
# `sensitization_contrast = "adjusted"`, every element that the base
# returned is unchanged. The file was first made from c1df6f8, the head of
# the pull request of issue #142; it was made again, by the steps below,
# from 4f9df77, once #45 had changed the omnibus tests that the base
# returns, and from f20dc5a, once #193 had added three elements to every
# fit_solomon_glm() fit and warnings where a covariate is missing (nothing
# else in the results differed between the last two).
#
# sensitization-base.rds was made with the package loaded from the source
# of commit f20dc5a:
#
#   git archive f20dc5a | tar -x -C <folder>
#   pkgload::load_all("<folder>")
#   source("tests/testthat/fixtures/missing-pretest-master.R")
#   source("tests/testthat/fixtures/sensitization-base.R")
#   sensitization_base_save("tests/testthat/fixtures/sensitization-base.rds")
#
# The calls are those of fixtures/missing-pretest-master.R (four groups
# and several treatments, with pretests missing among the pretested
# participants and with every pretest observed, for every family,
# covariance, and pretest center), made under both values of
# `missing_pretest`, with marginal_solomon() for the binary and count
# fits, and fit_solomon_mmrm() with and without a pretest and at both
# centers. As in that file, the data sets are stored with the results, and
# the test sources this file, so the stored results and the ones it
# compares them with come from the same calls; `extra` holds arguments
# added to every call of fit_solomon_glm(): none on the base, and
# `sensitization_contrast = "adjusted"` in the test.
#
# Objects made by the base (`objects`) are stored with their output
# (`objects_output`): a fit saved before #143 lacks `sensitization_check`,
# and must print, summarize, report, tidy, and plot as it did.

# The data sets: those of fixtures/missing-pretest-master.R, and two
# posttest occasions for fit_solomon_mmrm(), lost more often at low
# baseline scores in the control groups only, with the second occasion lost
# more often after a low first posttest.
sensitization_base_data <- function() {
  data <- missing_pretest_data()
  set.seed(1436)
  n <- 30
  cells <- expand.grid(id = seq_len(n), pretested = c(1L, 0L), treat = c(1L, 0L))
  N <- nrow(cells)
  z <- stats::rnorm(N)
  y1 <- 0.3 * cells$treat + 0.5 * z + stats::rnorm(N, sd = 0.8)
  y2 <- 0.4 * cells$treat + 0.4 * z + 0.3 * y1 + stats::rnorm(N, sd = 0.8)
  lost1 <- stats::runif(N) < ifelse(cells$treat == 0L, stats::plogis(-1 - 1.5 * z), 0.3)
  lost2 <- lost1 | stats::runif(N) < stats::plogis(-1.5 - y1)
  wide <- data.frame(id = seq_len(N), treat = cells$treat, pretested = cells$pretested,
                     y_pre = ifelse(cells$pretested == 1L, round(z, 3), NA),
                     y1 = ifelse(lost1, NA, round(y1, 3)), y2 = ifelse(lost2, NA, round(y2, 3)))
  long <- rbind(
    data.frame(wide[c("id", "treat", "pretested", "y_pre")], occasion = 1L, y_post = wide$y1),
    data.frame(wide[c("id", "treat", "pretested", "y_pre")], occasion = 2L, y_post = wide$y2)
  )
  data$long <- long[order(long$id, long$occasion), ]
  rownames(data$long) <- NULL
  data
}

# The platform that computes the results, with mmrm.
sensitization_base_platform <- function() {
  p <- missing_pretest_platform()
  p$packages <- c(p$packages, mmrm = if (requireNamespace("mmrm", quietly = TRUE)) {
    as.character(utils::packageVersion("mmrm"))
  } else {
    NA_character_
  })
  p
}

# What is kept of a fit_solomon_mmrm() fit: every element but the model,
# and the model's estimates and their covariance.
sensitization_base_mmrm_parts <- function(fit, warnings = character()) {
  out <- unclass(fit)[setdiff(names(fit), "model")]
  out$model <- list(beta = mmrm::component(fit$model, "beta_est"),
                    vcov = mmrm::component(fit$model, "beta_vcov"))
  out$warnings <- warnings
  out
}

# The results: the parts of every fit of fixtures/missing-pretest-master.R
# under both handlings of the pretested participants without a pretest,
# marginal_solomon() of the binary and count fits, and the fits of
# fit_solomon_mmrm().
sensitization_base_results <- function(data, extra = list()) {
  results <- list()
  quiet <- function(expr) suppressWarnings(expr)
  marginal <- function(x) unclass(x)[setdiff(names(x), "sensitization_check")]
  for (handling in c("drop", "indicator")) {
    fits <- missing_pretest_fits(data, c(extra, list(missing_pretest = handling)))
    for (name in names(fits)) {
      results[[paste(handling, name)]] <- missing_pretest_parts(fits[[name]]$fit,
                                                                fits[[name]]$warnings)
    }
    for (set in c("four", "four_complete")) {
      logit <- fits[[paste(set, "HC3 analyzed binomial")]]$fit
      counts <- fits[[paste(set, "HC3 analyzed poisson")]]$fit
      for (center in c("analyzed", "observed")) {
        results[[paste(handling, set, "marginal delta", center)]] <- marginal(
          quiet(marginal_solomon(logit, method = "delta", pretest_center = center)))
      }
      results[[paste(handling, set, "marginal bootstrap")]] <- marginal(
        quiet(marginal_solomon(logit, R = 199, seed = 1436)))
      results[[paste(handling, set, "marginal counts")]] <- marginal(
        quiet(marginal_solomon(counts)))
    }
  }
  if (requireNamespace("mmrm", quietly = TRUE)) {
    long <- data$long
    mmrm_fit <- function(...) {
      classes <- character()
      fit <- withCallingHandlers(
        fit_solomon_mmrm(...),
        warning = function(w) {
          classes <<- c(classes, class(w)[1L])
          invokeRestart("muffleWarning")
        }
      )
      sensitization_base_mmrm_parts(fit, classes)
    }
    for (center in c("analyzed", "observed")) {
      results[[paste("mmrm", center)]] <- mmrm_fit(
        y_post = long$y_post, treat = long$treat, pretested = long$pretested, id = long$id,
        occasion = long$occasion, y_pre = long$y_pre, pretest_center = center)
    }
    results[["mmrm no pretest"]] <- mmrm_fit(
      y_post = long$y_post, treat = long$treat, pretested = long$pretested, id = long$id,
      occasion = long$occasion)
  }
  results
}

# Objects made by the base, which the test prints, reports, and plots with
# the current package; they lack `sensitization_check`. The model's frame
# is replaced by the global environment, as in
# fixtures/missing-pretest-master.R, to keep the file small.
sensitization_base_objects <- function(data) {
  small <- function(fit) {
    m <- fit$model
    environment(m$terms) <- globalenv()
    environment(m$formula) <- globalenv()
    attr(m$model, "terms") <- m$terms
    fit$model <- m
    fit
  }
  quiet <- function(expr) suppressWarnings(expr)
  four <- data$four
  logit <- quiet(fit_solomon_glm(passed, treat, pretested, y_pre, family = stats::binomial(),
                                 data = four))
  list(
    glm = small(quiet(fit_solomon_glm(y_post, treat, pretested, y_pre, data = four))),
    glm_indicator = small(quiet(fit_solomon_glm(y_post, treat, pretested, y_pre, data = four,
                                                missing_pretest = "indicator"))),
    logit = small(logit),
    ngroup = small(quiet(fit_solomon_glm(y_post, condition, pretested, y_pre,
                                         control = "Control", data = data$six))),
    marginal = marginal_solomon(logit, method = "delta")
  )
}

# Make the data, compute the results, and save both, with the objects made
# by the base, their output (missing_pretest_output()), and the platform.
sensitization_base_save <- function(file) {
  data <- sensitization_base_data()
  results <- sensitization_base_results(data)
  objects <- sensitization_base_objects(data)
  saveRDS(list(data = data, results = results, objects = objects,
               objects_output = lapply(objects, missing_pretest_output),
               platform = sensitization_base_platform()),
          file, version = 2, compress = "xz")
  invisible(file)
}
