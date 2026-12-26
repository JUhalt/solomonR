# plot_solomon_means(): rows N1 to N5 of the figures record (issue #198), with
# the shared rows U2, U3, U5, U6, and U7 as this figure has them. The t and
# Wilson limits are also tested in test-summary-plot.R and
# test-figure-defects.R.

means_plot <- function(d = solomon_example, ...) {
  plot_solomon_means(y_post, treat, pretested, data = d, ...)
}

# solomon_example with 4 posttests, 3 pretests, and 2 values of a covariate
# missing.
means_gaps <- function() {
  d <- solomon_example
  d$age <- withr::with_seed(1980320, round(stats::rnorm(nrow(d), 40, 8)))
  d$y_post[c(1, 2, 31, 70)] <- NA
  d$y_pre[c(3, 4, 32)] <- NA
  d$age[c(5, 90)] <- NA
  d
}

# 16 classes of 8, four in each group, and a 0/1 outcome.
means_clusters <- function() {
  withr::with_seed(1980321, {
    d <- expand.grid(i = 1:8, class = 1:16)
    d$treat <- as.integer(d$class %% 2 == 0)
    d$pretested <- as.integer(d$class <= 8)
    d$score <- round(50 + stats::rnorm(16, 0, 5)[d$class] + 3 * d$treat +
                       stats::rnorm(nrow(d), 0, 6), 1)
    d$pass <- as.integer(d$score > 51)
    d
  })
}

# The layers of a figure whose geom is `geom`.
layers_of <- function(p, geom) {
  Filter(function(l) inherits(l$geom, geom), p$layers)
}
one_line <- function(text) gsub("\\s+", " ", text)


test_that("a fit gives the means of the participants it analyzed (row N1)", {
  skip_on_cran()

  d <- means_gaps()
  for (handling in c("drop", "indicator")) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                            missing_pretest = handling, data = d))
    p <- plot_solomon_means(fit = fit)
    s <- p$data
    used <- !is.na(d$y_post) & !is.na(d$age) &
      (handling == "indicator" | d$pretested == 0 | !is.na(d$y_pre))
    for (i in seq_len(nrow(s))) {
      group <- d$treat == s$treat[i] & d$pretested == s$pretested[i]
      expect_identical(s$n[i], sum(group & used))
      expect_identical(s$n_data[i], sum(group))
      expect_equal(s$mean[i], mean(d$y_post[group & used]))
      expect_equal(c(s$lo[i], s$hi[i]), as.numeric(stats::t.test(d$y_post[group & used])$conf.int))
    }
    # The counts that report_solomon() makes for a fit, without the shared
    # table; its groups put the treatment first.
    expect_identical(s$n[c(2, 1, 4, 3)],
                     as.integer(.report_handlers$solomon_glm(fit, 2L, FALSE)$cells))

    # A participant with a posttest whom the model left out is an open point.
    points <- drawn_points(p)
    expect_identical(nrow(points), sum(!is.na(d$y_post)))
    expect_identical(sum(!points$analyzed), sum(!is.na(d$y_post) & !used))
    expect_identical(points$fill, ifelse(points$analyzed, points$colour, "white"))
    expect_match(one_line(p$labels$caption), paste(
      "^Points: participants with a posttest \\(filled: analyzed; open: not analyzed\\).",
      "Diamonds: means of the filled points."
    ))
    # Filled points average to the drawn mean.
    filled <- points[points$fill != "white", ]
    expect_equal(as.numeric(tapply(filled$drawn_y, paste(filled$drawn_panel, filled$arm), mean)),
                 s$mean)

    # The caption counts who was left out, by reason.
    expect_match(one_line(p$labels$caption),
                 if (handling == "drop")
                   "Not analyzed: 4 without a posttest, 3 pretested without a pretest, and 2 without a covariate."
                 else "Not analyzed: 4 without a posttest and 2 without a covariate.", fixed = TRUE)
    expect_match(one_line(p$labels$caption), "not adjusted as in the model", fixed = TRUE)
  }

  # By position, as `fit`, and with the fit's own confidence level.
  expect_equal(plot_solomon_means(fit)$data, s)
  fit90 <- fit_solomon_glm(y_post, treat, pretested, data = solomon_example, conf_level = 0.90)
  p90 <- plot_solomon_means(fit90)
  expect_match(p90$labels$subtitle, "^90% confidence intervals of each mean")
  expect_equal(p90$data, means_plot(conf_level = 0.90)$data)
  expect_match(plot_solomon_means(fit90, conf_level = 0.95)$labels$subtitle, "^95%")
  # A fit with nothing to adjust for says nothing of adjusted means.
  expect_no_match(p90$labels$caption, "adjusted")
})


test_that("fits of the other classes are drawn or refused with their reason (row N1)", {

  six <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                         control = "Control", data = mai2020)
  p <- plot_solomon_means(six)
  expect_identical(as.character(p$data$arm), rep(c("Control", "RP", "GS"), 2))
  expect_identical(p$data$n, c(27L, 24L, 23L, 22L, 22L, 15L))
  expect_identical(p$data$n_data, c(50L, 35L, 33L, 35L, 31L, 27L))
  expect_identical(p$data$label[1], "n = 27 of 50")

  ml <- with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre))
  expect_equal(plot_solomon_means(ml)$data, means_plot()$data)

  summary_fit <- with(steyn2005, solomon_from_summary(
    n = n, mean = mean, sd = sd, treat = condition, pretested = pretested, control = "Control"
  ))
  expect_error(plot_solomon_means(summary_fit), "sizes, means, and standard deviations",
               class = "solomonR_figure_fit_error")
  classic <- with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre))
  expect_error(plot_solomon_means(fit = classic), "fit_solomon_glm()", fixed = TRUE,
               class = "solomonR_figure_fit_error")
  expect_error(plot_solomon_means(six, control = "Control"), "already names the control")
  expect_error(plot_solomon_means(six, data = mai2020), "already holds the data")
  expect_error(plot_solomon_means(six, fit = six), "Supply the fit once")
  expect_error(means_plot(fit = six), "not both")
  expect_error(plot_solomon_means(), "Give the data")
  expect_error(plot_solomon_means(solomon_example$y_post), "`treat` and `pretested` are required")

  # An object of another class by position is refused for its class, as with
  # `fit`: it was said to lack `treat` and `pretested`.
  linear <- stats::lm(y_post ~ treat, solomon_example)
  for (draw in list(plot_solomon_means, plot_solomon_change, plot_solomon_design)) {
    expect_error(draw(linear), "cannot draw an object of class \"lm\"", fixed = TRUE,
                 class = "solomonR_figure_fit_error")
  }
  # A data frame is not a result.
  expect_error(plot_solomon_means(solomon_example), "`treat` and `pretested` are required")
})


test_that("the participants are drawn by default, by a fixed spread (row N2)", {
  skip_on_cran()

  expect_true(formals(plot_solomon_means)$show_individuals)
  p <- means_plot()
  points <- drawn_points(p)
  expect_identical(nrow(points), nrow(solomon_example))
  # Each at its own score, beside the mean of its own condition: the mean is
  # on the tick, and the points are to the left of its interval.
  expect_equal(sort(points$y[points$arm == "Control" & points$condition == "Pretested"]),
               sort(solomon_example$y_post[solomon_example$treat == 0 &
                                             solomon_example$pretested == 1]))
  offset <- points$x - as.integer(points$arm)
  expect_true(all(offset > -0.45 & offset < -0.10))
  bars <- ggplot2::layer_data(p, 2L)
  expect_equal(as.numeric(bars$x), c(1, 2, 1, 2))
  expect_true(all(bars$xmin > as.numeric(bars$x) - 0.10))

  # The same figure each time, and no random number drawn.
  withr::local_seed(1980322)
  before <- .Random.seed
  expect_identical(drawn_points(means_plot()), points)
  expect_identical(.Random.seed, before)

  # The n under each group, and "n analyzed of n" with missing posttests.
  expect_identical(p$data$label, rep("n = 30", 4))
  d <- solomon_example
  d$y_post[1:3] <- NA
  expect_identical(means_plot(d)$data$label, c("n = 30", "n = 27 of 30", "n = 30", "n = 30"))
  expect_match(means_plot(d)$labels$caption, "Not in the means: 3 without a posttest.",
               fixed = TRUE)

  # The former figure: the means and intervals alone, the same numbers.
  alone <- means_plot(show_individuals = FALSE)
  expect_null(drawn_points(alone))
  expect_equal(alone$data, p$data)
  expect_identical(alone$labels$y, "Posttest mean")
  expect_identical(p$labels$y, "Posttest score")
  expect_error(means_plot(show_individuals = NA), "TRUE or FALSE")
})


test_that("the subtitle says what the intervals are, and are not (row N3)", {

  expect_identical(
    one_line(means_plot()$labels$subtitle),
    paste("95% confidence intervals of each mean; they do not test any contrast;",
          "see plot_solomon_estimation()")
  )
  expect_true(is.function(plot_solomon_estimation))
  expect_match(means_plot(conf_level = 0.9)$labels$subtitle, "^90% ")
  expect_match(one_line(means_plot()$labels$caption),
               paste0("t with n ", intToUtf8(0x2212), " 1 df in each group."), fixed = TRUE)
})


test_that("clusters give CR2 intervals, from the data and from a fit (row N4)", {
  skip_on_cran()

  d <- means_clusters()
  p <- plot_solomon_means(score, treat, pretested, data = d, cluster = class)
  s <- p$data
  for (i in seq_len(nrow(s))) {
    g <- d[d$treat == s$treat[i] & d$pretested == s$pretested[i], ]
    model <- stats::lm(score ~ 1, data = g)
    ci <- clubSandwich::conf_int(model, vcov = "CR2", cluster = g$class)
    expect_equal(c(s$mean[i], s$se[i], s$df[i], s$lo[i], s$hi[i]),
                 c(ci$beta, ci$SE, ci$df, ci$CI_L, ci$CI_U), tolerance = 1e-8)
  }
  expect_identical(s$clusters, rep(4L, 4))
  expect_identical(s$label, rep("n = 32\n4 clusters", 4))
  expect_match(one_line(p$labels$caption), "cluster-robust (CR2), t with Satterthwaite df (3.0)",
               fixed = TRUE)

  # Taking the pupils as independent gave narrower intervals (A1 F-M6).
  naive <- plot_solomon_means(score, treat, pretested, data = d)$data
  expect_gt(mean((s$hi - s$lo) / (naive$hi - naive$lo)), 1.3)
  expect_true(all(is.na(naive$clusters)))

  # A fit that knows its clusters brings them.
  fit <- fit_solomon_glm(score, treat, pretested, robust = "CR2", cluster = class, data = d)
  expect_equal(plot_solomon_means(fit)$data, s)
  expect_error(plot_solomon_means(fit, cluster = d$class), "already holds the clusters")

  # A 0/1 outcome in clusters: within 0 and 1, wider than Wilson's.
  pass <- plot_solomon_means(pass, treat, pretested, data = d, cluster = class)$data
  expect_true(all(pass$lo > 0 & pass$hi < 1))
  d$pass[1:2] <- NA
  expect_match(one_line(plot_solomon_means(pass, treat, pretested, data = d)$labels$caption),
               "Not in the proportions: 2 without a posttest.", fixed = TRUE)

  # A participant without a cluster ID is not in the means, and a group with
  # one cluster has no interval.
  d$class[1] <- NA
  d$class[d$treat == 0 & d$pretested == 0] <- 99
  one <- plot_solomon_means(score, treat, pretested, data = d, cluster = class)
  expect_identical(one$data$label[c(1, 3)], c("n = 31 of 32\n4 clusters", "n = 32\n1 cluster"))
  expect_true(is.na(one$data$lo[3]) && !is.na(one$data$mean[3]))
  expect_match(one_line(one$labels$caption), "No interval: unpretested Control (one cluster).",
               fixed = TRUE)
  expect_match(one_line(one$labels$caption), "Not in the means: 1 without a cluster ID.",
               fixed = TRUE)
})


test_that("a group without an interval is named with the true reason (row N4)", {

  # Two classes of 10 in each group. In the pretested control, 5 of 10 passed
  # in both classes: the figure drew .50 [.50, .50].
  d <- withr::with_seed(1980351, {
    d <- expand.grid(i = 1:10, class = 1:8)
    d$treat <- as.integer(d$class > 4)
    d$pretested <- as.integer(d$class %% 4 < 2)
    d$score <- sample(1:5, 80, replace = TRUE)
    d
  })
  control <- d$treat == 0 & d$pretested == 1
  d$pass <- rep(c(1, 0, 0, 1, 0, 1, 1, 0, 0, 0, 1, 1, 0, 1, 1, 1, 0, 1, 1, 0), 4)
  d$pass[control] <- rep(rep(1:0, each = 5), 2)
  d$score[control] <- rep(c(1, 1, 2, 2, 3, 3, 4, 4, 5, 5), 2)
  d$score[d$treat == 1 & d$pretested == 0] <- 3

  p <- plot_solomon_means(pass, treat, pretested, data = d, cluster = class)
  s <- p$data
  expect_identical(s$no_interval, c("cluster means all equal", NA, NA, NA))
  expect_identical(is.na(s$lo), c(TRUE, FALSE, FALSE, FALSE))
  expect_true(all((s$hi - s$lo)[-1] > 0.1))
  expect_match(one_line(p$labels$caption),
               "No interval: pretested Control (cluster means all equal).", fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), "Control .500 (no interval), n = 20", fixed = TRUE)
  fit <- suppressWarnings(fit_solomon_glm(pass, treat, pretested, family = stats::binomial(),
                                          robust = "CR2", cluster = class, data = d))
  expect_equal(plot_solomon_means(fit)$data[c("lo", "hi", "no_interval")],
               s[c("lo", "hi", "no_interval")])

  p <- plot_solomon_means(score, treat, pretested, data = d, cluster = class)
  expect_match(one_line(p$labels$caption), paste(
    "No interval: pretested Control (cluster means all equal) and unpretested Treatment",
    "(scores all alike)."), fixed = TRUE)
  # The same group without clusters has a t interval, but for equal scores.
  expect_identical(plot_solomon_means(score, treat, pretested, data = d)$data$no_interval,
                   c(NA, NA, NA, "scores all alike"))
  # No group with an interval: the figure still says why.
  d$pass <- rep(rep(1:0, each = 5), 8)
  p <- expect_silent(plot_solomon_means(pass, treat, pretested, data = d, cluster = class))
  expect_no_match(p$labels$caption, "Satterthwaite")
  expect_match(one_line(p$labels$caption), "No interval: pretested Control (cluster means all equal),",
               fixed = TRUE)
})


test_that("empty groups and long data are refused (row N4)", {

  absent <- solomon_example[!(solomon_example$treat == 1 & solomon_example$pretested == 0), ]
  expect_error(means_plot(absent), "unpretested treatment (no participants)", fixed = TRUE,
               class = "solomonR_empty_group_error")
  d <- solomon_example
  d$y_post[d$treat == 0 & d$pretested == 1] <- NA
  expect_error(means_plot(d), "pretested control (no posttest)", fixed = TRUE,
               class = "solomonR_empty_group_error")
  m <- mai2020[!(mai2020$condition == "GS" & mai2020$pretested == 0), ]
  expect_error(plot_solomon_means(post_behavior, condition, pretested, control = "Control",
                                  data = m),
               "unpretested GS", class = "solomonR_empty_group_error")

  # A group whose posttests are observed and whose cluster IDs are missing
  # was said to have no posttest.
  d <- solomon_example
  d$class <- paste(d$treat, d$pretested, rep(1:5, 24))
  first <- d$treat == 1 & d$pretested == 1
  d$class[first] <- NA
  refused <- function(d) {
    conditionMessage(expect_error(means_plot(d, cluster = class),
                                  class = "solomonR_empty_group_error"))
  }
  expect_match(refused(d), paste(
    "participants with a posttest and a cluster ID in every group.",
    "Without: pretested treatment (30 without a cluster ID)."
  ), fixed = TRUE)
  d$y_post[which(first)[1:12]] <- NA
  expect_match(refused(d), "(12 without a posttest and 18 without a cluster ID)", fixed = TRUE)
  d$y_post[first] <- NA
  expect_match(refused(d), "pretested treatment (no posttest)", fixed = TRUE)

  # Two rows for each participant.
  long <- rbind(solomon_example, solomon_example)
  long$id <- rep(seq_len(nrow(solomon_example)), 2)
  expect_error(means_plot(long, id = id), "fit_solomon_mmrm()", fixed = TRUE,
               class = "solomonR_long_data_error")
  long$row <- seq_len(nrow(long))
  expect_identical(sum(means_plot(long, id = row)$data$n), nrow(long))
})


test_that("an open point is open whatever the conditions are called (rows N1 and C2)", {
  skip_on_cran()

  # With a condition called "open", the points left out of a mean were once
  # filled, and the caption said open.
  d <- solomon_example
  d$arm <- ifelse(d$treat == 1, "open", "closed")
  d$y_pre[1:4] <- NA
  for (names in list(c("closed", "open"), c("open", "closed"))) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, arm, pretested, y_pre, control = names[1],
                                            data = d, missing_pretest = "drop"))
    points <- drawn_points(plot_solomon_means(fit))
    expect_identical(sum(points$fill == "white"), 4L)
    expect_identical(points$fill == "white", !points$analyzed)
    expect_identical(sum(drawn_points(plot_solomon_change(fit))$fill == "white"), 4L)
    # The means alone: an open point for each unpretested group, both.
    points <- drawn_points(plot_solomon_change(fit, show_individuals = FALSE))
    expect_identical(points$fill == "white", points$design == "unpretested")
    expect_identical(sum(points$fill == "white"), 2L)
  }
})


test_that("participants in no group are counted in the caption (row U1)", {
  skip_on_cran()

  d <- solomon_example
  d$treat[1:2] <- NA
  d$pretested[40] <- NA
  note <- "Not counted: 3 participants with a missing treatment or pretest assignment."
  expect_warning(fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d),
                 "^3 participant\\(s\\) are left out .* belong to no group of the design")
  figures <- list(
    means_plot(d), plot_solomon_means(fit), plot_solomon_change(fit),
    plot_solomon_change(y_post, treat, pretested, y_pre, data = d),
    plot_solomon_change(y_post, treat, pretested, y_pre, data = d, show_individuals = FALSE),
    plot_solomon_design(y_post, treat, pretested, data = d), plot_solomon_design(fit)
  )
  for (p in figures) expect_match(one_line(p$labels$caption), note, fixed = TRUE)
  expect_identical(sum(figures[[1]]$data$n_data), 117L)
  # validate_solomon() counts the same participants.
  checked <- suppressWarnings(validate_solomon(y_post, treat, pretested, y_pre, data = d))
  expect_match(paste(checked$issues$message, collapse = " "),
               "3 participant(s) have missing treatment or pretest assignment", fixed = TRUE)
  d$treat[1:2] <- 1
  expect_match(one_line(means_plot(d)$labels$caption), "Not counted: 1 participant with",
               fixed = TRUE)
  expect_no_match(means_plot()$labels$caption, "Not counted")
})


test_that("the user's names and the outcome's name are kept (row N5)", {
  skip_on_cran()

  d <- solomon_example
  d$arm <- ifelse(d$treat == 1, "Program", "Waitlist")
  p <- plot_solomon_means(y_post, arm, pretested, control = "Waitlist", data = d)
  expect_identical(levels(p$data$arm), c("Waitlist", "Program"))
  expect_identical(ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels(),
                   c("Waitlist", "Program"))
  # The numbers are those of the 0/1 coding.
  coded <- means_plot(d)
  expect_equal(p$data[names(p$data) != "arm"], coded$data[names(coded$data) != "arm"])
  expect_identical(levels(coded$data$arm), c("Control", "Treatment"))

  # The outcome is named on the axis from the call; "y_post" says nothing.
  expect_identical(p$labels$y, "Posttest score")
  d$anxiety <- d$y_post
  expect_identical(plot_solomon_means(anxiety, treat, pretested, data = d)$labels$y,
                   "Posttest score (anxiety)")
  expect_identical(plot_solomon_means(d$anxiety, d$treat, d$pretested)$labels$y,
                   "Posttest score (anxiety)")
  fit <- fit_solomon_glm(anxiety, treat, pretested, data = d)
  expect_identical(plot_solomon_means(fit)$labels$y, "Posttest score (anxiety)")
  expect_identical(plot_solomon_means(anxiety > 54, treat, pretested, data = d)$labels$y,
                   "Posttest proportion")

  # Fits keep the names however they were made: with columns as strings, and,
  # for the conditions, without a pretest.
  fit <- fit_solomon_glm("anxiety", "arm", "pretested", control = "Waitlist", data = d)
  q <- plot_solomon_means(fit)
  expect_identical(q$labels$y, "Posttest score (anxiety)")
  expect_identical(levels(q$data$arm), c("Waitlist", "Program"))
  expect_equal(q$data, p$data)
})


test_that("the figure of a count model with an exposure says that its means are of counts (row N1)", {

  d <- solomon_example
  d$minutes <- ifelse(d$treat == 1, 20, 10)
  d$count <- withr::with_seed(1980352, stats::rpois(nrow(d), 0.3 * d$minutes))
  fit <- fit_solomon_glm(count, treat, pretested, family = stats::poisson(), exposure = minutes,
                         data = d)
  note <- "The means are of the observed counts and leave out the exposure;"
  p <- plot_solomon_means(fit)
  expect_match(one_line(p$labels$caption), note, fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), note, fixed = TRUE)
  expect_match(one_line(plot_solomon_design(fit)$labels$caption), note, fixed = TRUE)
  fit <- fit_solomon_glm(count, treat, pretested, y_pre, family = stats::poisson(),
                         exposure = minutes, data = d)
  change <- plot_solomon_change(fit)
  expect_match(one_line(change$labels$caption), note, fixed = TRUE)
  expect_match(ggplot2::get_alt_text(change), note, fixed = TRUE)
  # Not for a fit without one.
  fit <- fit_solomon_glm(count, treat, pretested, family = stats::poisson(), data = d)
  p <- plot_solomon_means(fit)
  expect_no_match(paste(p$labels$caption, ggplot2::get_alt_text(p)), "exposure")
})


test_that("the numbers of the axes have minus signs (row U7)", {
  skip_on_cran()

  d <- solomon_example
  d$y_post <- d$y_post - 55
  d$y_pre <- d$y_pre - 55
  minus <- intToUtf8(0x2212)
  axis <- function(p) {
    scale <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
    text <- scale$get_labels()[!is.na(scale$get_breaks())]
    data.frame(text = text, below = scale$get_breaks()[!is.na(scale$get_breaks())] < 0)
  }
  for (p in list(means_plot(d), means_plot(d, show_individuals = FALSE),
                 plot_solomon_change(y_post, treat, pretested, y_pre, data = d),
                 plot_solomon_change(y_post, treat, pretested, y_pre, data = d,
                                     show_individuals = FALSE))) {
    numbers <- axis(p)
    expect_true(any(numbers$below))
    expect_identical(startsWith(numbers$text, minus), numbers$below)
    expect_false(any(grepl("-", numbers$text, fixed = TRUE)))
  }
})


test_that("each condition has its colour and shape (row U2)", {

  look <- function(p) {
    points <- drawn_points(p)
    points$arm <- as.character(points$arm)
    out <- unique(points[c("arm", "colour", "shape")])
    rownames(out) <- NULL
    out
  }
  six <- look(plot_solomon_means(post_behavior, condition, pretested, control = "Control",
                                 data = mai2020))
  expect_identical(six$colour[match(c("Control", "RP", "GS"), six$arm)],
                   c("#0072B2", "#D55E00", "#009E73"))
  expect_identical(anyDuplicated(six$shape), 0L)
  # The user's option for ggplot2's default scale does not change them: they
  # are set by condition, as the shapes are.
  withr::local_options(ggplot2.discrete.colour = c("#000000", "#E69F00", "#56B4E9"))
  expect_identical(look(plot_solomon_means(post_behavior, condition, pretested,
                                           control = "Control", data = mai2020)), six)
})


test_that("a colour scale added to a figure changes its points whole (row U2)", {
  skip_on_cran()

  # The scale changed the outline alone: blue points with a black edge, open
  # keys, and, in the means figure, a legend with the title "arm".
  d <- means_gaps()
  d$group <- ifelse(d$treat == 1, "Program", "Waitlist")
  # "drop" leaves participants out of the model, whose points are open.
  fit <- suppressWarnings(fit_solomon_glm(y_post, group, pretested, y_pre, control = "Waitlist",
                                          data = d, missing_pretest = "drop"))
  own <- c(Waitlist = "#000000", Program = "#FF0000")
  # The legends as the figure has them: none, or one of filled points.
  figures <- list(
    list(plot_solomon_means(fit), 0L), list(plot_solomon_change(fit), 0L),
    list(plot_solomon_change(fit, show_individuals = FALSE), 1L)
  )
  local_figure_device(7, 4.5)
  for (figure in figures) {
    for (added in list(NULL, ggplot2::scale_colour_manual(values = own))) {
      p <- suppressMessages(figure[[1]] + added)
      colours <- if (is.null(added)) .solomon_palette(names(own)) else own
      points <- drawn_points(p)
      condition <- as.character(if (is.null(points$arm)) points$condition else points$arm)
      expect_identical(points$colour, unname(colours[condition]))
      open <- points$fill == "white"
      expect_true(any(open) && !all(open))
      expect_identical(points$fill[!open], points$colour[!open])
      # The same points are open.
      expect_identical(open, drawn_points(figure[[1]])$fill == "white")
      legends <- legend_points(p)
      expect_length(legends, figure[[2]])
      for (keys in legends) {
        expect_identical(keys$colour, unname(colours))
        expect_identical(keys$fill, keys$colour)
        expect_equal(keys$shape, c(21, 24))
      }
    }
  }
  # The legend keeps its rows: three conditions in each.
  many <- withr::with_seed(1980302, {
    expand.grid(i = 1:4, arm = c("Waitlist", "Role play", "Leaflet", "Goal setting"),
                pretested = 1:0, stringsAsFactors = FALSE) |>
      transform(y = stats::rnorm(32, 50, 10), x = stats::rnorm(32, 50, 10))
  })
  many$x[many$pretested == 0] <- NA
  p <- plot_solomon_change(y, arm, pretested, x, control = "Waitlist", data = many,
                           show_individuals = FALSE)
  added <- suppressMessages(p + ggplot2::scale_colour_manual(values = c("red", "blue", "tan", "grey")))
  expect_length(legend_points(added), 1L)
  expect_equal(legend_room(added, c(7, 4.5)), legend_room(p, c(7, 4.5)))
  # Names on several lines: one legend with the labels of the figure's own, as
  # the help page says.
  many$arm[many$arm == "Role play"] <- "Role play with a trained partner"
  p <- plot_solomon_change(y, arm, pretested, x, control = "Waitlist", data = many,
                           show_individuals = FALSE)
  labels <- ggplot2::get_guide_data(p, "colour")$.label
  expect_true(any(grepl("\n", labels, fixed = TRUE)))
  added <- suppressMessages(p + ggplot2::scale_colour_manual(
    values = c("red", "blue", "tan", "grey"), labels = labels
  ))
  expect_length(legend_points(added), 1L)
})


test_that("the alternative text gives every estimate (row U6)", {
  skip_on_cran()

  figures <- list(
    means_plot(), means_plot(show_individuals = FALSE),
    plot_solomon_means(post_behavior, condition, pretested, control = "Control", data = mai2020),
    plot_solomon_means(pass, treat, pretested, data = means_clusters())
  )
  for (p in figures) {
    alt <- ggplot2::get_alt_text(p)
    s <- p$data
    # Three decimals for proportions of .1 to .9: three significant digits.
    number <- if (max(s$mean) < 1) function(x) sub("^0", "", sprintf("%.3f", x)) else
      function(x) sprintf("%.2f", x)
    for (i in seq_len(nrow(s))) {
      expect_match(alt, sprintf("%s %s [%s, %s], n = %d", s$arm[i], number(s$mean[i]),
                                number(s$lo[i]), number(s$hi[i]), s$n[i]), fixed = TRUE)
    }
  }
  # A participant without a posttest has no point.
  expect_match(ggplot2::get_alt_text(figures[[1]]), "and a point for each participant. Pretested",
               fixed = TRUE)
  expect_match(ggplot2::get_alt_text(figures[[3]]),
               "and a point for each participant with a posttest. Pretested", fixed = TRUE)
  # One sentence on the pattern, from the drawn means.
  alt <- ggplot2::get_alt_text(figures[[1]])
  s <- figures[[1]]$data
  expect_match(alt, sprintf("The Treatment mean is %.2f above the Control mean with a pretest and %.2f above it without one.",
                            s$mean[2] - s$mean[1], s$mean[4] - s$mean[3]), fixed = TRUE)
  expect_match(ggplot2::get_alt_text(figures[[3]]),
               "The highest mean is that of pretested GS (3.17), and the lowest that of pretested RP (2.93).",
               fixed = TRUE)
})


test_that("the alternative text calls means equal only when they are (row U6)", {
  skip_on_cran()

  # Scores whose groups have the means `m`: the pretested control and
  # treatment, then the unpretested ones.
  with_means <- function(m, sd = 1) {
    d <- solomon_example
    cell <- ifelse(d$pretested == 1, 1, 3) + d$treat
    d$y_post <- sd * (d$y_post - stats::ave(d$y_post, cell)) + m[cell]
    d
  }
  means_text <- function(d) ggplot2::get_alt_text(means_plot(d))
  change_text <- function(d) {
    ggplot2::get_alt_text(plot_solomon_change(y_post, treat, pretested, y_pre, data = d))
  }

  # Such means were "0.75" and "0.76", and "equal".
  alt <- means_text(with_means(c(.7546, .7584, .75, .75), 0.001))
  expect_match(alt, "Control 0.755 [0.751, 0.758], n = 30; Treatment 0.758 [0.754, 0.763], n = 30",
               fixed = TRUE)
  expect_match(alt, paste("The Treatment mean is 0.00380 above the Control mean with a pretest",
                          "and equal to it without one."), fixed = TRUE)
  # Scores in thousandths, whose means were all "0.01".
  alt <- means_text(with_means(c(.0054, .0056, .0051, .0055), 1e-4))
  expect_match(alt, "Control 0.00540 [", fixed = TRUE)
  expect_match(alt, "is 0.000200 above the Control mean with a pretest and 0.000400 above it",
               fixed = TRUE)
  # Means that two decimals do not tell apart.
  alt <- means_text(with_means(c(50.121, 50.123, 50.124, 50.121)))
  expect_match(alt, "Control 50.121 [", fixed = TRUE)
  expect_match(alt, "is 0.00200 above the Control mean with a pretest and 0.00300 below it",
               fixed = TRUE)
  # Equal means whose sums differ by rounding error.
  d <- solomon_example
  d$y_post <- ifelse(d$treat == 1, 0.1 + 0.2, 0.3) + rep(c(-0.01, 0.01), 60)
  group_means <- means_plot(d)$data$mean
  expect_true(all(group_means[c(2, 4)] != group_means[c(1, 3)]))
  expect_match(means_text(d), "is equal to the Control mean with a pretest and equal to it without",
               fixed = TRUE)
  # Proportions: 200 of 1000 and 202 of 1000 were both .20.
  many <- expand.grid(i = 1:1000, treat = 0:1, pretested = 1:0)
  many$pass <- as.integer(many$i <= ifelse(many$treat == 1 & many$pretested == 1, 202, 200))
  expect_match(ggplot2::get_alt_text(plot_solomon_means(pass, treat, pretested, data = many)),
               "is .00200 above the Control proportion with a pretest and equal to it without one.",
               fixed = TRUE)

  # Several treatments: the highest and the lowest are told apart, or equal.
  six <- expand.grid(i = 1:4, arm = c("Control", "A", "B"), pretested = 1:0,
                     stringsAsFactors = FALSE)
  six$y <- 50 + c(-1, 1, -2, 2) + ifelse(six$arm == "A" & six$pretested == 1, 0.002, 0)
  text <- function(d) {
    ggplot2::get_alt_text(plot_solomon_means(y, arm, pretested, control = "Control", data = d))
  }
  expect_match(text(six), "of pretested A (50.002), and the lowest that of pretested Control (50.000).",
               fixed = TRUE)
  six$y <- 50 + c(-1, 1, -2, 2)
  expect_match(text(six), "All the means are equal.", fixed = TRUE)

  # The change: it was "rises by 0.00".
  d <- with_means(c(50, 50, 50, 50))
  d$y_pre <- ifelse(d$pretested == 1, d$y_post - ifelse(d$treat == 1, 0.0049, 0), NA)
  expect_match(change_text(d), paste("rises by 0.00490 in the pretested treatment group and does",
                                     "not change in the pretested control group."), fixed = TRUE)
  expect_match(change_text(d), "Pretested treatment: pretest 49.995 [", fixed = TRUE)
  # The group's line of the design figure, which its text repeats.
  p <- plot_solomon_design(y_post, treat, pretested, data = with_means(rep(.0054, 4), 1e-4))
  expect_match(ggplot2::get_alt_text(p), "n = 30; posttest mean 0.00540.", fixed = TRUE)
})


test_that("the figures of posttest means have room for their text at 7 inches (row U3)", {
  skip_on_cran()

  gaps <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                           data = means_gaps()))
  many <- withr::with_seed(1980323, {
    d <- expand.grid(i = 1:12, arm = c("Waitlist control", "Psychoeducation leaflet or booklet",
                                       "cognitive_behavioral_therapy",
                                       "Electroencephalographic biofeedback", "Role play"),
                     pretested = c(1, 0), stringsAsFactors = FALSE)
    d$y <- stats::rnorm(nrow(d), 50, 10)
    d$y[c(4, 30, 77)] <- NA
    d
  })
  cases <- list(
    list(means_plot(), pkgdown_size), list(means_plot(), c(7, 4.5)),
    list(plot_solomon_means(gaps), c(7, 4.5)),
    list(plot_solomon_means(post_behavior, condition, pretested, control = "Control",
                            data = mai2020), c(7, 4.5)),
    list(plot_solomon_means(score, treat, pretested, data = means_clusters(), cluster = class),
         c(7, 4.5)),
    list(plot_solomon_means(y, arm, pretested, control = "Waitlist control", data = many), c(7, 6))
  )
  for (case in cases) {
    expect_figure_text_fits(case[[1]], case[[2]])
    expect_facet_text_apart(case[[1]], case[[2]])
  }
  # Four conditions or more: the two panels are set one above the other.
  expect_identical(ggplot2::ggplot_build(cases[[6]][[1]])$layout$layout$ROW, 1:2)
  # The n labels lie below every score and limit.
  p <- plot_solomon_means(gaps)
  text <- layers_of(p, "GeomText")
  expect_length(text, 1L)
  label_y <- ggplot2::layer_data(p, which(vapply(p$layers, identical, NA, text[[1]])))$y
  expect_true(all(label_y < min(p$data$lo, drawn_points(p)$y)))
  # The title and the subtitle start at the left edge of the figure.
  for (q in list(p, means_plot(show_individuals = FALSE))) {
    expect_identical(q$theme$plot.title.position, "plot")
    expect_identical(q$theme$plot.caption.position, "plot")
  }
})


test_that("the labels under the groups are not cut at 4.5 inches high (row U3)", {
  skip_on_cran()

  arms <- c("Wait-list control condition", "Cognitive-behavioral group therapy",
            "Psychoeducation with telephone support", "Mindfulness", "Pharmacotherapy",
            "Interpersonal psychotherapy", "Exercise prescription")
  design <- function(k, names = arms) {
    withr::with_seed(1980353, {
      d <- expand.grid(i = 1:24, arm = names[seq_len(k)], pretested = 1:0,
                       stringsAsFactors = FALSE)
      d$score <- round(stats::rnorm(nrow(d), 50, 10), 1)
      d$pass <- as.integer(d$score > 50)
      d$school <- paste(d$arm, d$pretested, (d$i - 1) %/% 4)
      d[1:3, c("score", "pass")] <- NA
      d
    })
  }
  count_lines <- function(text) lengths(strsplit(text, "\n", fixed = TRUE))
  for (k in c(3L, 4L, 7L)) {
    d <- design(k)
    figures <- list(
      plot_solomon_means(score, arm, pretested, control = arms[1], data = d),
      # Three lines: "n = 21 of 24", "11/21", and "6 clusters".
      plot_solomon_means(pass, arm, pretested, control = arms[1], data = d, cluster = school)
    )
    expect_identical(max(count_lines(figures[[2]]$data$label)), 3L)
    for (p in figures) {
      for (size in list(c(7, 4.5), pkgdown_size)) {
        room <- figure_label_room(p, size)
        expect_gt(room[["below"]], 0.02)
        expect_gt(room[["above"]], 0.05)
        if (size[2] == 4.5) panel <- room[["panel"]]
        # The numbers of the y axis, of 9.6 points, are apart.
        scale <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
        breaks <- scale$get_breaks()
        breaks <- breaks[!is.na(breaks)]
        expect_gte(length(breaks), 2L)
        expect_gt(min(diff(breaks)) / diff(scale$continuous_range) * room[["panel"]], 9.6 / 72)
      }
      # The height of the panels that the room is computed from.
      names <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()
      estimate <- .means_panel_height(count_lines(p$labels$subtitle),
                                      count_lines(p$labels$caption), max(count_lines(names)),
                                      stacked = k > 3L)
      expect_equal(estimate, panel, tolerance = 0.01)
      expect_facet_text_apart(p, c(7, 4.5))
    }
  }
  expect_gt(figure_label_room(p, c(7, 6))[["below"]], 0.02)
  # A long caption leaves less: the help page gives a height of 6 inches.
  d$y_pre <- ifelse(d$pretested == 1, d$i, NA)
  d$y_pre[c(5, 30)] <- NA
  d$age <- replace(d$i, c(6, 200), NA)
  fit <- suppressWarnings(fit_solomon_glm(pass, arm, pretested, y_pre, covariates = age,
                                          control = arms[1], family = stats::binomial(),
                                          robust = "CR2", cluster = school, data = d,
                                          missing_pretest = "drop"))
  p <- plot_solomon_means(fit)
  expect_gt(figure_label_room(p, c(7, 6))[["below"]], 0.02)
  # The labels of the change figure have that height too.
  p <- plot_solomon_change(score, arm, pretested, y_pre, control = arms[1], data = d)
  expect_gt(figure_label_room(p, c(7, 6))[["below"]], 0.02)
})


test_that("a long name of the outcome fits beside the panels (rows N5 and U3)", {
  skip_on_cran()

  d <- solomon_example
  title_room <- function(p, size) {
    local_figure_device(size[1], size[2])
    room <- figure_geometry(ggplot2::ggplotGrob(p), size[1], size[2])$panel_height
    room - text_extent(p$labels$y, 12)[1, ] * font_allowance
  }
  for (name in c("anxiety", "posttest_total_anxiety_score", "posttest_total_anxiety_score_wave2",
                 "posttest_total_score_of_the_anxiety_inventory_wave_two")) {
    d$outcome <- d$y_post
    names(d)[names(d) == "outcome"] <- name
    p <- eval(bquote(plot_solomon_means(.(as.name(name)), treat, pretested, data = d)))
    # Nothing of the name is lost.
    expect_identical(gsub("\n", "", p$labels$y), paste0("Posttest score", if (name == "anxiety") " ",
                                                        "(", name, ")"))
    for (size in list(c(7, 4.5), pkgdown_size)) {
      expect_gt(title_room(p, size), 0)
      expect_facet_text_apart(p, size)
    }
    expect_gt(figure_label_room(p, c(7, 4.5))[["below"]], 0.02)
    expect_match(ggplot2::get_alt_text(p), name, fixed = TRUE)
  }
  # Panels one above the other are beside one title.
  m <- mai2020
  m$condition <- as.character(m$condition)
  m$condition[m$condition == "Control"][c(TRUE, FALSE)] <- "No contact"
  m$self_reported_behavior_at_the_posttest <- m$post_behavior
  p <- plot_solomon_means(self_reported_behavior_at_the_posttest, condition, pretested,
                          control = "Control", data = m)
  expect_gt(title_room(p, c(7, 4.5)), 0)
  expect_facet_text_apart(p, c(7, 4.5))
})
