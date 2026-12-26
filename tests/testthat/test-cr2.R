# Cluster-randomized Solomon data: treatment and pretesting are assigned
# to 16 clusters of 8 participants (4 clusters per Solomon cell).
make_clustered_solomon <- function(seed = 11) {

  set.seed(seed)

  cluster <- rep(1:16, each = 8)
  treat <- rep(c(1, 0, 1, 0), each = 4)[cluster]
  pretested <- rep(c(1, 1, 0, 0), each = 4)[cluster]

  y <- 0.3 * treat +
    stats::rnorm(16, 0, 0.5)[cluster] +
    stats::rnorm(length(cluster))

  data.frame(
    y = y,
    treat = treat,
    pretested = pretested,
    cluster = cluster
  )
}


test_that("CR2 coefficient tests match clubSandwich Satterthwaite tests", {

  d <- make_clustered_solomon()

  fit <- fit_solomon_glm(
    d$y, d$treat, d$pretested,
    robust = "CR2",
    cluster = d$cluster
  )

  ct <- clubSandwich::coef_test(
    fit$model,
    vcov = fit$vcov,
    test = "Satterthwaite"
  )

  i <- match(fit$coefficients$term, ct$Coef)

  expect_equal(fit$coefficients$df, ct$df_Satt[i], tolerance = 1e-8)
  expect_equal(fit$coefficients$p.value, ct$p_Satt[i], tolerance = 1e-8)
})


test_that("CR2 Solomon contrasts match clubSandwich linear contrasts", {

  d <- make_clustered_solomon()

  fit <- fit_solomon_glm(
    d$y, d$treat, d$pretested,
    robust = "CR2",
    cluster = d$cluster
  )

  # Coefficient order: (Intercept), treat, pretested, treat:pretested.
  # Equal-weighted ATE = treat + 0.5 * treat:pretested.
  L <- matrix(c(0, 1, 0, 0.5), nrow = 1)

  lc <- as.data.frame(
    clubSandwich::linear_contrast(
      fit$model,
      vcov = fit$vcov,
      contrasts = L,
      test = "Satterthwaite",
      p_values = TRUE
    )
  )

  ate <- fit$effects[fit$effects$contrast == "ATE (avg over pretest)", ]

  expect_equal(ate$estimate, lc$Est, tolerance = 1e-8)
  expect_equal(ate$std.error, lc$SE, tolerance = 1e-8)
  expect_equal(ate$df, lc$df, tolerance = 1e-8)
  expect_equal(ate$p.value, lc$p_val, tolerance = 1e-6)
  expect_equal(ate$conf.low, lc$CI_L, tolerance = 1e-6)
  expect_equal(ate$conf.high, lc$CI_U, tolerance = 1e-6)
})


test_that("CR2 aligns the cluster vector with rows dropped for missing outcomes", {

  d <- make_clustered_solomon()
  d$y[c(1, 20)] <- NA_real_

  fit <- fit_solomon_glm(
    d$y, d$treat, d$pretested,
    robust = "CR2",
    cluster = d$cluster
  )

  expect_equal(stats::nobs(fit$model), nrow(d) - 2L)
  expect_true(all(is.finite(fit$effects$p.value)))
})


test_that("CR2 output names the estimator and reference distribution", {

  d <- make_clustered_solomon()

  fit <- fit_solomon_glm(
    d$y, d$treat, d$pretested,
    robust = "CR2",
    cluster = d$cluster
  )

  expect_output(print(fit), "CR2 cluster-robust")
  expect_output(print(fit), "Satterthwaite")
  expect_output(print(summary(fit)), "Satterthwaite")
})


test_that("perm_solomon permutes whole clusters in clustered fits", {

  d <- make_clustered_solomon()

  fit <- fit_solomon_glm(
    d$y, d$treat, d$pretested,
    robust = "CR2",
    cluster = d$cluster
  )

  res <- perm_solomon(fit, reps = 10, seed = 1)

  expect_identical(res$level, "cluster")
  expect_identical(res$clusters$treated, c(4, 4))
})


test_that("exactly 4 df are not below 4, whatever their rounding error (Tipton, 2015)", {

  expect_identical(.below_4_df(c(4 - 2e-15, 4, 4 + 4e-15, 3.99, 0.5, Inf, NA)),
                   c(FALSE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE))

  # What the warning of a fit names: the contrasts below 4 df. The small-sample
  # omnibus tests have a warning of the same class and other words.
  named <- function(expr) {
    messages <- character()
    withCallingHandlers(expr, solomonR_small_df_warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
    grep("^Satterthwaite degrees of freedom are below 4 for: ", messages, value = TRUE)
  }
  exact <- function(fit) sum(is.finite(fit$effects$df) & abs(fit$effects$df - 4) < 1e-6)

  # Three clusters of four participants in each group: the means of two groups
  # differ with (3 - 1) + (3 - 1) = 4 df. Some of these come out below 4 by
  # about 1e-15.
  d <- expand.grid(i = 1:4, site = 1:3, pretested = 0:1, condition = c("Control", "A", "B"),
                   stringsAsFactors = FALSE)
  d$cluster <- paste(d$condition, d$pretested, d$site)
  d$treat <- as.integer(d$condition != "Control")
  d$y <- 50 + (seq_len(nrow(d)) * 7) %% 23 + 2 * d$site
  d$high <- as.integer(d$i <= c(1, 3, 2)[d$site])
  four <- d[d$condition != "B", ]

  expect_length(named(fit <- fit_solomon_glm(y, treat, pretested, robust = "CR2", cluster = cluster,
                                             data = four)), 0L)
  expect_equal(exact(fit), 4L)
  expect_length(named(fit <- fit_solomon_glm(y, condition, pretested, control = "Control",
                                             robust = "CR2", cluster = cluster, data = d)), 0L)
  expect_equal(exact(fit), 7L)
  expect_length(named(fit <- fit_solomon_glm(high, treat, pretested, family = binomial(),
                                             robust = "CR2", cluster = cluster, data = four)), 0L)
  expect_length(named(risks <- marginal_solomon(fit, method = "delta")), 0L)
  expect_equal(exact(risks), 12L)

  # With two clusters in the pretested groups, the contrasts below 4 are named,
  # and the one with exactly 4 is not.
  fewer <- four[!(four$site == 3 & four$pretested == 1), ]
  message <- named(fit <- fit_solomon_glm(y, treat, pretested, robust = "CR2", cluster = cluster,
                                          data = fewer))
  expect_length(message, 1L)
  expect_match(message, "Treatment | pretested (df = 2.0)", fixed = TRUE)
  expect_equal(exact(fit), 1L)
  expect_no_match(message, "Treatment | unpretested", fixed = TRUE)
})
