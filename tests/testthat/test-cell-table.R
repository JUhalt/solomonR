# The shared cell table of the figures (row U1 of issue #198) and the other
# helpers of R/solomon_plot_helpers.R: the interval of a group's mean (N4),
# the colours and the shapes of the conditions (U2), and the text (N5, U7).

# The analyzed counts that report_solomon() makes for each class of result.
# The design statement takes the table's counts (row U1), so the comparison is
# with these, which are made without the table.
reported_cells <- function(fit) {
  class <- intersect(class(fit), names(.report_handlers))[1]
  .report_handlers[[class]](fit, 2L, FALSE)$cells
}

# The table adds up: everyone in the data is analyzed or counted once under
# a reason.
expect_adds_up <- function(cells) {
  reasons <- cells[paste0("no_", names(.not_analyzed_reasons))]
  expect_identical(cells$n, cells$n_analyzed + as.integer(rowSums(reasons)))
}

# solomon_example with one row for each reason and each pair of reasons that
# tests their order. Rows 1 to 30 are the pretested treatment group.
gappy_example <- function() {
  d <- solomon_example
  d$age <- withr::with_seed(1980301, round(stats::rnorm(nrow(d), 40, 8)))
  d$y_post[1:4] <- NA
  d$y_pre[c(4, 5, 6, 7)] <- NA
  d$age[c(3, 7, 8, 9, 10)] <- NA
  # An unpretested participant without a covariate: not "pretested without
  # a pretest" (V2 Minor 4 of the record).
  d$age[c(61, 62)] <- NA
  d
}


test_that("the cell table counts each participant once, under the first reason that applies", {

  d <- gappy_example()
  fit_with <- function(handling) {
    suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                     missing_pretest = handling, data = d))
  }

  drop <- .solomon_cell_table(fit_with("drop"))
  expect_identical(drop$group, c("pretested treatment", "pretested control",
                                 "unpretested treatment", "unpretested control"))
  expect_identical(drop$n, rep(30L, 4))
  expect_identical(drop$n_pretest, c(26L, 30L, NA, NA))
  # Rows 1 to 4 have no posttest, also 3 (no covariate) and 4 (no pretest).
  expect_identical(drop$no_posttest, c(4L, 0L, 0L, 0L))
  # Rows 5, 6, and 7, also 7 (no covariate).
  expect_identical(drop$no_pretest, c(3L, 0L, 0L, 0L))
  # Rows 8, 9, and 10; and the unpretested participants 61 and 62.
  expect_identical(drop$no_covariate, c(3L, 0L, 2L, 0L))
  expect_identical(drop$no_cluster, rep(0L, 4))
  expect_identical(drop$n_analyzed, c(20L, 30L, 28L, 30L))
  expect_adds_up(drop)

  # The indicator keeps rows 5 and 6; row 7 lacks the covariate.
  kept <- .solomon_cell_table(fit_with("indicator"))
  expect_identical(kept$no_pretest, rep(0L, 4))
  expect_identical(kept$no_covariate, c(4L, 0L, 2L, 0L))
  expect_identical(kept$n_analyzed, c(22L, 30L, 28L, 30L))
  expect_identical(kept$n_pretest, c(26L, 30L, NA, NA))
  expect_adds_up(kept)

  # The means are those of the participants analyzed.
  expect_equal(kept$mean[1], mean(d$y_post[c(5, 6, 11:30)]))
  expect_equal(drop$mean[1], mean(d$y_post[11:30]))
})


test_that("each reason is counted on its own", {

  one <- function(change, ...) {
    d <- solomon_example
    d$age <- withr::with_seed(1980301, stats::rnorm(nrow(d), 40, 8))
    d$minutes <- 10
    d <- change(d)
    .solomon_cell_table(suppressWarnings(
      fit_solomon_glm(round(y_post), treat, pretested, y_pre, covariates = age, data = d, ...)
    ))
  }
  only <- function(cells, reason, counts) {
    expect_identical(cells[[paste0("no_", reason)]], counts)
    others <- setdiff(names(.not_analyzed_reasons), reason)
    expect_true(all(cells[paste0("no_", others)] == 0L))
    expect_adds_up(cells)
  }
  # Rows 1 to 30: pretested treatment; 31 to 60: pretested control; then the
  # unpretested groups.
  expect_identical(solomon_example$treat, rep(c(1L, 0L, 1L, 0L), each = 30))
  expect_identical(solomon_example$pretested, rep(c(1L, 1L, 0L, 0L), each = 30))

  only(one(function(d) { d$y_post[c(1, 31, 32, 61, 91)] <- NA; d }),
       "posttest", c(1L, 2L, 1L, 1L))
  only(one(function(d) { d$y_pre[c(1, 2, 31)] <- NA; d }, missing_pretest = "drop"),
       "pretest", c(2L, 1L, 0L, 0L))
  only(one(function(d) { d$age[c(1, 61, 62, 91)] <- NA; d }), "covariate", c(1L, 0L, 2L, 1L))
  only(one(function(d) { d$minutes[c(2, 92)] <- NA; d },
           family = stats::poisson(), exposure = minutes),
       "exposure", c(1L, 0L, 0L, 1L))

  # fit_solomon_glm(robust = "CR2") refuses a missing cluster ID of a
  # participant in the model, so that reason arises with data.
  d <- solomon_example
  d$class <- rep(rep(letters[1:5], each = 6), 4)
  d$class[c(1, 2, 31)] <- NA
  d$class[32] <- " "
  cond <- .solomon_conditions(d$treat)
  only(.solomon_cell_table(.solomon_participants(cond, d$pretested, d$y_post,
                                                 cluster = d$class)),
       "cluster", c(2L, 2L, 0L, 0L))
})


test_that("who lacks an exposure or a covariate is counted as the fit counts them (#206)", {
  d <- solomon_example
  d$age <- withr::with_seed(1980302, stats::rnorm(nrow(d), 40, 8))
  d$minutes <- 10
  # In rows 1 to 30, the pretested treatment: 1 to 3 lack both the exposure
  # and a covariate, 4 the exposure, 5 and 6 a covariate, 7 the pretest and
  # the exposure, and 8 the posttest and the exposure. Row 61: both.
  d$minutes[c(1:4, 7, 8, 61)] <- NA
  d$age[c(1:3, 5, 6, 61)] <- NA
  d$y_pre[7] <- NA
  d$y_post[8] <- NA
  for (handling in c("drop", "indicator")) {
    fit <- suppressWarnings(fit_solomon_glm(
      round(y_post), treat, pretested, y_pre, covariates = age, data = d,
      family = stats::poisson(), exposure = minutes, missing_pretest = handling
    ))
    cells <- .solomon_cell_table(fit)
    expect_identical(cells$no_posttest, c(1L, 0L, 0L, 0L))
    expect_identical(cells$no_pretest, c(if (handling == "drop") 1L else 0L, 0L, 0L, 0L))
    expect_identical(cells$no_exposure, c(if (handling == "drop") 4L else 5L, 0L, 1L, 0L))
    expect_identical(cells$no_covariate, c(2L, 0L, 0L, 0L))
    expect_identical(as.integer(fit$n_missing_exposure), cells$no_exposure)
    expect_identical(as.integer(fit$n_missing_covariate), cells$no_covariate)
    expect_adds_up(cells)
  }
})


test_that("the analyzed counts equal report_solomon()'s for each class of result", {
  skip_on_cran()

  d <- gappy_example()
  same <- function(fit, analyzed = NULL) {
    cells <- .solomon_cell_table(fit)
    expect_identical(as.integer(cells$n_analyzed), as.integer(reported_cells(fit)))
    if (!is.null(analyzed)) expect_identical(as.integer(cells$n_analyzed), analyzed)
    invisible(cells)
  }

  # fit_solomon_glm(): four groups, each handling, and several treatments.
  for (handling in c("drop", "indicator")) {
    same(suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                          missing_pretest = handling, data = d)))
    m <- mai2020
    m$pre_behavior[which(m$pretested == 1 & !is.na(m$post_behavior))[c(1, 9)]] <- NA
    cells <- same(suppressWarnings(
      fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, covariates = gender,
                      control = "Control", missing_pretest = handling, data = m)
    ))
    expect_adds_up(cells)
  }
  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                         control = "Control", data = mai2020)
  cells <- same(fit, c(24L, 23L, 27L, 22L, 15L, 22L))
  expect_identical(cells$group,
                   c("pretested RP", "pretested GS", "pretested Control",
                     "unpretested RP", "unpretested GS", "unpretested Control"))
  expect_identical(cells$n, c(35L, 33L, 50L, 31L, 27L, 35L))
  expect_identical(cells$no_posttest, cells$n - cells$n_analyzed)
  # The design statement of the printed report, from the table.
  text <- paste(utils::capture.output(print(report_solomon(fit))), collapse = " ")
  expect_match(gsub("\\s+", " ", text),
               sprintf("were %s, and %d, respectively",
                       paste(cells$n_analyzed[-6], collapse = ", "), cells$n_analyzed[6]),
               fixed = TRUE)

  # Counts and a CR2 fit.
  counts <- solomon_example
  counts$y <- round(counts$y_post)
  counts$class <- rep(rep(1:5, each = 6), 4) + 5 * rep(0:3, each = 30)
  counts$y[c(1, 40, 41)] <- NA
  same(suppressWarnings(fit_solomon_glm(y, treat, pretested, family = stats::poisson(),
                                        data = counts)), c(29L, 28L, 30L, 30L))
  clustered <- suppressWarnings(fit_solomon_glm(y, treat, pretested, robust = "CR2",
                                                cluster = class, data = counts))
  expect_identical(same(clustered)$clusters, rep(5L, 4))

  # The other analyses that give the numbers analyzed.
  same(with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre)), rep(30L, 4))
  e <- solomon_example
  e$y_post[c(1, 2, 33, 61)] <- NA
  same(suppressWarnings(fit_solomon_classic(y_post, treat, pretested, y_pre, data = e)),
       c(28L, 29L, 29L, 30L))
  same(suppressWarnings(fit_solomon_mi(y_post, treat, pretested, m = 2, seed = 1980302,
                                       data = e)), rep(30L, 4))
  same(suppressWarnings(fit_solomon_1949(y_post, treat, pretested, y_pre, data = e)))
  same(suppressWarnings(fisher_solomon(as.integer(e$y_post > 54), e$treat, e$pretested)))
  same(suppressWarnings(
    fit_solomon_steyn(post_behavior, condition, pretested, pre_behavior,
                      control = "Control", data = mai2020)
  ), c(24L, 23L, 27L, 22L, 15L, 22L))
  summary_four <- with(lana1959, solomon_from_summary(n, mean, sd, treat = treat,
                                                 pretested = pretested))
  expect_equal(same(summary_four)$mean, lana1959$mean)
  same(with(steyn2005, solomon_from_summary(n, mean, sd, treat = condition,
                                            pretested = pretested, control = "Control")),
       steyn2005$n)

  # Results that give no counts have no table.
  equivalence <- equivalence_solomon(
    fit_solomon_glm(y_post, treat, pretested, data = solomon_example), bounds = 5
  )
  expect_null(reported_cells(equivalence))
  expect_null(.solomon_cell_table(equivalence))
})


test_that("the cell table counts the participants of the latent-variable analyses", {
  skip_on_cran()

  skip_if_not_installed("lavaan")
  d <- withr::with_seed(1980303, {
    n <- 240
    treat <- rep(c(1, 0, 1, 0), each = 60)
    pretested <- rep(c(1, 1, 0, 0), each = 60)
    f <- 0.4 * treat + stats::rnorm(n)
    data.frame(treat, pretested, y1 = f + stats::rnorm(n, sd = 0.6),
               y2 = f + stats::rnorm(n, sd = 0.6), y3 = f + stats::rnorm(n, sd = 0.6))
  })
  d <- d[-c(1, 2, 70), ]
  fit <- suppressWarnings(invariance_solomon(c("y1", "y2", "y3"), d$treat, d$pretested, data = d))
  expect_identical(.solomon_cell_table(fit)$n_analyzed, reported_cells(fit))
  expect_identical(.solomon_cell_table(fit)$n_analyzed, c(58L, 59L, 60L, 60L))
})


test_that("report_solomon() counts the MMRM participants with a posttest as analyzed", {
  skip_on_cran()

  skip_if_not_installed("mmrm")
  # 20 participants per group at two occasions; three pretested treated and
  # one unpretested treated participant have no posttest at either.
  long <- withr::with_seed(1980300, {
    d <- expand.grid(occasion = 1:2, id = 1:80)
    d$treat <- rep(c(1, 0, 1, 0), each = 20)[d$id]
    d$pretested <- rep(c(1, 1, 0, 0), each = 20)[d$id]
    ability <- stats::rnorm(80)
    d$y_pre <- ifelse(d$pretested == 1, ability[d$id], NA)
    d$y <- ability[d$id] + stats::rnorm(160)
    d
  })
  long$y[long$id %in% c(1, 2, 3, 50)] <- NA
  # A participant with one of the two is analyzed.
  long$y[long$id == 21 & long$occasion == 2] <- NA
  fit <- suppressWarnings(fit_solomon_mmrm(y, treat, pretested, id, occasion, y_pre, data = long))

  cells <- .solomon_cell_table(fit)
  expect_identical(cells$n, rep(20L, 4))
  expect_identical(cells$n_analyzed, c(17L, 20L, 19L, 20L))
  expect_identical(cells$no_posttest, c(3L, 0L, 1L, 0L))
  expect_identical(.report_parts(fit, 2L, FALSE)$cells, cells$n_analyzed)
  # The design statement said 20, 20, 20, and 20 participants analyzed.
  text <- gsub("\\s+", " ", paste(utils::capture.output(print(report_solomon(fit))), collapse = " "))
  expect_match(text, "with 17, 20, 19, and 20 participants analyzed", fixed = TRUE)
  # The attrition statement still counts everyone in the data.
  expect_identical(.mmrm_attrition(fit)$n, rep(20L, 4))
})


test_that("report_solomon() takes its numbers analyzed from the cell table (row U1)", {

  table <- .solomon_cell_table
  local_mocked_bindings(.solomon_cell_table = function(...) {
    out <- table(...)
    if (!is.null(out)) out$n_analyzed <- 100L + seq_len(nrow(out))
    out
  })
  fits <- list(
    fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example),
    fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                    data = mai2020),
    with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre)),
    with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre))
  )
  for (fit in fits) {
    text <- gsub("\\s+", " ", paste(utils::capture.output(print(report_solomon(fit))), collapse = " "))
    expect_match(text, "101, 102, 103")
  }
})


test_that("a four-group fit keeps the names of its conditions without a pretest (row N5)", {

  d <- solomon_example
  d$arm <- ifelse(d$treat == 1, "Lecture", "Wait list")
  fit <- fit_solomon_glm(y_post, arm, pretested, control = "Wait list", data = d)
  expect_identical(fit$condition_names, c("Wait list", "Lecture"))
  expect_identical(.fit_participants(fit)$conditions, c("Wait list", "Lecture"))
  with_pretest <- fit_solomon_glm(y_post, arm, pretested, y_pre, control = "Wait list", data = d)
  expect_identical(.fit_participants(with_pretest)$conditions, c("Wait list", "Lecture"))
  # A fit made before `condition_names` has them in its attrition table.
  with_pretest$condition_names <- NULL
  expect_identical(.fit_participants(with_pretest)$conditions, c("Wait list", "Lecture"))
  # The names are kept as given, also when they sort the other way.
  d$arm <- ifelse(d$treat == 1, "Zumba", "A leaflet")
  fit <- fit_solomon_glm(y_post, arm, pretested, control = "A leaflet", data = d)
  expect_identical(.fit_conditions(fit), c("A leaflet", "Zumba"))
  coded <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_null(coded$condition_names)
  expect_identical(.fit_conditions(coded), c("Control", "Treatment"))
})


test_that("the adjusted means are those of plot_sensitization()", {
  skip_on_cran()

  d <- gappy_example()
  fits <- list(
    suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age, data = d)),
    with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre)),
    fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                    data = mai2020),
    fit_solomon_glm(as.integer(y_post > 54), treat, pretested, family = stats::binomial(),
                    data = solomon_example)
  )
  for (fit in fits) {
    drawn <- plot_sensitization(fit)$data
    cells <- .solomon_cell_table(fit)
    at <- match(paste(cells$treat, cells$pretested), paste(drawn$treat, drawn$pretested))
    expect_equal(cells$adjusted, drawn$estimate[at])
  }
  expect_identical(attr(.solomon_cell_table(fits[[4]]), "adjusted_scale"), "logit")
  expect_true(all(is.na(.solomon_cell_table(fits[[1]], adjusted = FALSE)$adjusted)))
})


test_that("a fit gives the pretest on the scale of the data", {

  d <- gappy_example()
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre,
                                          missing_pretest = "indicator", data = d))
  rows <- .fit_participants(fit)$rows
  expect_equal(rows$y_pre, ifelse(d$pretested == 1, d$y_pre, NA))
  # A pretest recorded for an unpretested participant is not one.
  d$y_pre[100] <- 50
  rows <- .solomon_participants(.solomon_conditions(d$treat), d$pretested, d$y_post, d$y_pre)$rows
  expect_true(is.na(rows$y_pre[100]))
})


# ---- Intervals ------------------------------------------------------------------

test_that("the clustered interval of a mean is the CR2 interval of clubSandwich", {

  d <- withr::with_seed(1980304, {
    cluster <- rep(1:7, times = c(3, 5, 8, 4, 9, 6, 5))
    data.frame(cluster, y = 20 + stats::rnorm(7, sd = 3)[cluster] + stats::rnorm(40, sd = 2))
  })
  ci <- .group_interval(d$y, 0.90, cluster = d$cluster)
  by_hand <- clubSandwich::conf_int(stats::lm(y ~ 1, data = d), vcov = "CR2",
                                    cluster = d$cluster, level = 0.90,
                                    test = "Satterthwaite")
  expect_equal(c(ci$mean, ci$se, ci$df, ci$lo, ci$hi),
               c(by_hand$beta, by_hand$SE, by_hand$df, by_hand$CI_L, by_hand$CI_U))
  expect_identical(ci$clusters, 7L)
  # Taken as independent, the participants give a narrower interval.
  expect_lt(.group_interval(d$y, 0.90)$hi - .group_interval(d$y, 0.90)$lo, ci$hi - ci$lo)

  # Clusters of one participant: the t interval.
  alone <- .group_interval(d$y, 0.95, cluster = seq_len(40))
  expect_equal(alone[c("mean", "se", "df", "lo", "hi")],
               .group_interval(d$y, 0.95)[c("mean", "se", "df", "lo", "hi")])

  # No interval with one cluster, or without variation.
  expect_true(is.na(.group_interval(d$y, 0.95, cluster = rep("a", 40))$lo))
  expect_true(is.na(.group_interval(rep(1, 6), 0.95, cluster = 1:6)$lo))
})


test_that("a mean whose standard error is 0 has no interval, for the right reason (row N4)", {

  none <- function(v, reason, ...) {
    ci <- .group_interval(v, 0.95, ...)
    expect_identical(ci$no_interval, reason)
    expect_true(is.na(ci$lo) && is.na(ci$hi))
    expect_equal(ci$mean, mean(v))
  }
  some <- function(v, ...) {
    ci <- .group_interval(v, 0.95, ...)
    expect_identical(ci$no_interval, NA_character_)
    expect_gt(ci$hi - ci$lo, 1e-3 * stats::sd(v))
  }
  two <- rep(1:2, each = 10)

  # Equal counts in the clusters: the CR2 standard error is 0 but for
  # rounding, 1.57e-17 here, and gave .50 [.50, .50].
  half <- rep(rep(1:0, each = 5), 2)
  none(half, "cluster means all equal", binary = TRUE, cluster = two)
  none(half, "cluster means all equal", cluster = two)
  none(rep(rep(c(1, 1, 1, 0, 0, 0, 0, 0, 0, 0)), 2), "cluster means all equal", binary = TRUE,
       cluster = two)
  # Equal means of clusters of different sizes, and scores far from 0.
  none(c(1, 3, 1, 2, 3, 0, 4), "cluster means all equal", cluster = c(1, 1, 2, 2, 2, 3, 3))
  none(1e6 + c(1, 3, 1, 2, 3, 0, 4) / 3, "cluster means all equal",
       cluster = c(1, 1, 2, 2, 2, 3, 3))
  # One count more is a difference between the clusters.
  some(replace(half, 6, 1), binary = TRUE, cluster = two)
  some(replace(half, 6, 1), cluster = two)
  some(1e6 + c(1, 3, 1, 2, 4, 0, 4) / 3, cluster = c(1, 1, 2, 2, 2, 3, 3))

  # No sample of equal cluster totals is given an interval of no width.
  withr::with_seed(1980350, {
    for (i in 1:40) {
      v <- sample(1:5, 20, replace = TRUE)
      ci <- .group_interval(v, 0.95, cluster = two)
      equal <- sum(v[two == 1]) == sum(v[two == 2])
      expect_identical(is.na(ci$lo), equal)
      if (!equal) expect_gt(ci$hi - ci$lo, 0.1)
    }
  })

  none(4, "one participant")
  none(1, "one participant", binary = TRUE, cluster = "a")
  none(c(2, 5, 6), "one cluster", cluster = rep("a", 3))
  none(rep(1, 6), "scores all alike", binary = TRUE, cluster = rep(1:3, 2))
  # Without clusters too: the t interval had no width.
  none(rep(3, 6), "scores all alike")
  none(rep(0.1 + 0.2, 6), "scores all alike")
  # Wilson's interval has a width for every count.
  some(c(0, 1, 0), binary = TRUE)
  for (v in list(1, rep(0, 6), rep(1, 6))) {
    ci <- .group_interval(v, 0.95, binary = TRUE)
    expect_identical(ci$no_interval, NA_character_)
    expect_gt(ci$hi - ci$lo, 0.1)
  }

  expect_null(.no_interval_text(c("a", "b"), c(NA, NA)))
  expect_identical(.no_interval_text(c("a", "b", "c"), c("one cluster", NA, "scores all alike")),
                   "No interval: a (one cluster) and c (scores all alike).")
  # Without a df in any group there is no method to name.
  expect_silent(expect_null(.interval_method(data.frame(df = c(NA_real_, NA)), FALSE, TRUE)))
  expect_identical(.estimate_text(2, NA, NA), "2.00 (no interval)")
})


test_that("the clustered interval of a proportion is that of a logistic model and stays in 0 to 1", {

  d <- withr::with_seed(1980305, {
    cluster <- rep(1:8, each = 6)
    data.frame(cluster, y = stats::rbinom(48, 1, stats::plogis(-2 + stats::rnorm(8))[cluster]))
  })
  ci <- .group_interval(d$y, 0.95, binary = TRUE, cluster = d$cluster)
  logistic <- clubSandwich::conf_int(
    stats::glm(y ~ 1, family = stats::binomial(), data = d, control = list(epsilon = 1e-14)),
    vcov = "CR2", cluster = d$cluster, test = "Satterthwaite"
  )
  expect_equal(c(ci$lo, ci$hi), stats::plogis(c(logistic$CI_L, logistic$CI_U)), tolerance = 1e-6)
  expect_equal(ci$df, logistic$df, tolerance = 1e-6)

  # One rare outcome in few clusters: the limits on the scale of the
  # proportion would leave 0 to 1.
  rare <- rep(0, 48)
  rare[1:2] <- 1
  ci <- .group_interval(rare, 0.95, binary = TRUE, cluster = d$cluster)
  expect_lt(ci$mean - stats::qt(0.975, ci$df) * ci$se, 0)
  expect_gt(ci$lo, 0)
  expect_lt(ci$hi, 1)
})


# ---- Colours, shapes, and spread ------------------------------------------------

test_that("each condition has its own colour and shape, the control first (row U2)", {

  conditions <- c("Waitlist", "A", "B", "C", "D", "E")
  colours <- .solomon_palette(conditions)
  expect_named(colours, conditions)
  expect_identical(unname(colours[1:3]), c("#0072B2", "#D55E00", "#009E73"))
  # Okabe and Ito's colours, as grDevices holds them.
  known <- unname(grDevices::palette.colors(NULL, "Okabe-Ito"))
  expect_true(all(toupper(.solomon_palette(letters[1:8])) %in% toupper(known)))
  expect_length(unique(.solomon_palette(letters[1:8])), 8L)

  shapes <- .solomon_shapes(conditions)
  expect_named(shapes, conditions)
  # Shapes with an outline and a fill, so that each can be drawn open.
  expect_true(all(shapes %in% 21:25))
  many <- as.character(1:40)
  expect_identical(anyDuplicated(paste(.solomon_palette(many), .solomon_shapes(many))), 0L)
})


test_that("the decimals of an alternative text follow its numbers (row U6)", {

  # Three significant digits of the largest number, and at least two decimals.
  expect_identical(.text_digits(c(54.5, 0.001)), 2L)
  expect_identical(.text_digits(c(0.7545, NA)), 3L)
  expect_identical(.text_digits(-0.00545), 5L)
  expect_identical(.text_digits(c(0, NA)), 2L)
  # As many as tell the highest mean from the lowest.
  expect_identical(.estimate_digits(c(50, 51), c(45, 46), c(55, 56)), 2L)
  expect_identical(.estimate_digits(c(50.121, 50.123), c(45, NA), c(55, NA)), 3L)
  expect_identical(.estimate_digits(c(0.3, 0.1 + 0.2), NA, NA), 3L)
  expect_identical(.text_differences(c(0.1 + 0.2 - 0.3, 1e-6), 0.3), c(0, 1e-6))
  minus <- intToUtf8(0x2212)
  expect_identical(.text_size(c(1.728, -0.0039, 0), .num), c("1.73", "0.00390", "0.00"))
  expect_identical(.text_size(-0.2, .prop), ".200")
  expect_false(any(grepl(minus, .text_size(-5, .num))))
})


test_that("points are spread without random numbers", {

  set.seed(1980306)
  before <- .Random.seed
  y <- c(rep(3, 20), 1:20)
  s <- .spread(y, 0.2)
  expect_identical(.Random.seed, before)
  expect_identical(.spread(y, 0.2), s)
  expect_true(all(abs(s) <= 0.2))
  # Equal scores do not share a place.
  expect_identical(anyDuplicated(round(s[1:20], 6)), 0L)
  expect_identical(.spread(numeric(0), 0.2), numeric(0))
})


# ---- Text -----------------------------------------------------------------------

test_that("figure numbers have a minus sign and no negative zero (row U7)", {

  minus <- intToUtf8(0x2212)
  expect_identical(.num(c(-0.154, -0.001, 12.345, NA)), c(paste0(minus, "0.15"), "0.00", "12.35", "NA"))
  expect_identical(.prop(c(0.6986, 1)), c(".70", "1.00"))
  expect_identical(.figure_break_labels(c(-10, 0, 5)), c(paste0(minus, "10"), "0", "5"))
})


test_that("condition labels are set on lines that fit (row N5)", {

  fits <- function(labels, width) {
    lines <- strsplit(.wrap_labels(labels, width), "\n", fixed = TRUE)
    expect_true(all(nchar(unlist(lines)) <= width))
    # No letter is lost.
    letters_of <- function(x) gsub("[^[:alnum:]]", "", x)
    expect_identical(vapply(lines, function(l) letters_of(paste(l, collapse = "")), ""),
                     letters_of(labels))
  }
  fits(c("Control", "Psychoeducation leaflet or booklet", "cognitive_behavioral_therapy",
         "Electroencephalography", "A/B-test"), 12L)
  fits(c("Control", "Psychoeducation leaflet"), 8L)
  expect_identical(.wrap_labels("RP", 12L), "RP")
  expect_identical(.wrap_labels("cognitive_behavioral", 12L), "cognitive_\nbehavioral")
  expect_identical(.wrap_labels("Role play with feedback", 12L), "Role play\nwith\nfeedback")

  # A word longer than a line is cut between syllables, not inside one.
  fits(c("Mindfulness", "Electroencephalographic biofeedback", "Pharmacotherapy", "A1234567890123",
         "Gedachtnistrainingsgruppe"), 10L)
  expect_identical(.wrap_labels(c("Mindfulness", "Exercise prescription", "Pharmacotherapy",
                                  "Psychoeducation"), 10L),
                   c("Mindful-\nness", "Exercise\nprescrip-\ntion", "Pharmaco-\ntherapy",
                     "Psycho-\neducation"))
  # A word that fits its line is not cut for the space after it.
  expect_identical(.wrap_labels("behavioral group", 10L), "behavioral\ngroup")
  # Without a vowel, the parts are about equal.
  expect_identical(.cut_word("BCDFGHJKLMNP", 10L), c("BCDFGH-", "JKLMNP"))
})


test_that("the outcome is named from the expression given (row N5)", {

  d <- data.frame(score = 1)
  expect_identical(.outcome_name(quote(score)), "score")
  expect_identical(.outcome_name("score", d), "score")
  expect_identical(.outcome_name(quote(d$score)), "score")
  expect_identical(.outcome_name(quote(d[["score"]])), "score")
  expect_null(.outcome_name(quote(d[[k]])))
  expect_null(.outcome_name(quote(log(score))))
  expect_null(.outcome_name(quote(y_post)))
  expect_null(.outcome_name("elsewhere", d))
  # A string in the call of a fit named a column.
  expect_identical(.outcome_name("elsewhere", columns = TRUE), "elsewhere")
  expect_null(.outcome_name(c(1, 2)))
})
