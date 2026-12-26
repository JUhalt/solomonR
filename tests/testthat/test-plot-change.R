# plot_solomon_change(): the figure of issue #28, with rows C1 to C5 of the
# figures record (issue #198) and the shared rows U2, U3, U5, U6, and U7 as
# this figure has them.

change_plot <- function(d = solomon_example, ...) {
  plot_solomon_change(y_post, treat, pretested, y_pre, data = d, ...)
}
mai_change <- function(d = mai2020, ...) {
  plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
                      control = "Control", data = d, ...)
}

t_summary <- function(v) {
  n <- length(v)
  crit <- stats::qt(0.975, n - 1)
  se <- stats::sd(v) / sqrt(n)
  c(mean = mean(v), lo = mean(v) - crit * se, hi = mean(v) + crit * se)
}

one_line <- function(text) gsub("\\s+", " ", text)

# The data of the layers of a figure, found by what they draw.
geoms_of <- function(p) vapply(p$layers, function(l) class(l$geom)[1], "")
crosses_of <- function(p) {
  k <- which(vapply(p$layers, function(l) identical(l$aes_params$shape, 4), NA))
  if (length(k)) p$layers[[k]]$data
}

# solomon_example with posttests, pretests, and a covariate missing. Rows 1 to
# 30 are the pretested treatment group and 31 to 60 the pretested control.
change_gaps <- function() {
  d <- solomon_example
  d$age <- withr::with_seed(1980330, round(stats::rnorm(nrow(d), 40, 8)))
  d$y_post[c(1, 2, 31, 70)] <- NA
  d$y_pre[c(2, 3, 32)] <- NA
  d$age[c(5, 90)] <- NA
  d
}


test_that("pretested groups show both time points with t intervals", {

  s <- change_plot()$data
  g1 <- solomon_example[solomon_example$treat == 1 & solomon_example$pretested == 1, ]
  pre_row <- s[s$group == "Pretested treatment" & s$time == "Pretest", ]
  post_row <- s[s$group == "Pretested treatment" & s$time == "Posttest", ]

  expect_equal(unname(unlist(pre_row[, c("mean", "lo", "hi")])), unname(t_summary(g1$y_pre)))
  expect_equal(unname(unlist(post_row[, c("mean", "lo", "hi")])), unname(t_summary(g1$y_post)))
  expect_equal(pre_row$n, nrow(g1))
})


test_that("unpretested groups appear at posttest only, labeled by design", {

  p <- change_plot()
  s <- p$data
  un <- s[s$design == "unpretested", ]

  expect_equal(nrow(un), 2L)
  expect_true(all(un$time == "Posttest"))

  g4 <- solomon_example$y_post[solomon_example$treat == 0 & solomon_example$pretested == 0]
  row <- un[un$group == "Unpretested control", ]
  expect_equal(unname(unlist(row[, c("mean", "lo", "hi")])), unname(t_summary(g4)))

  expect_match(p$labels$caption, "observed at posttest only, by design")

  # Their panels have no Pretest column (row C2).
  built <- ggplot2::ggplot_build(p)
  panels <- as.character(built$layout$layout$panel)
  columns <- lapply(built$layout$panel_params, function(q) {
    q$x$get_labels()[!is.na(q$x$get_breaks())]
  })
  expect_identical(panels, c("Pretested control", "Pretested treatment",
                             "Unpretested control", "Unpretested treatment"))
  expect_identical(columns, list(c("Pretest", "Posttest"), c("Pretest", "Posttest"),
                                 "Posttest", "Posttest"))
})


test_that("the participants' scores are drawn by default, joined within a participant (row C3)", {
  skip_on_cran()

  expect_true(formals(plot_solomon_change)$show_individuals)
  p <- change_plot()
  points <- drawn_points(p)
  expect_identical(nrow(points), sum(!is.na(solomon_example$y_pre)) +
                     sum(!is.na(solomon_example$y_post)))
  # Every line joins the two scores of one participant.
  k <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomLine") &&
                      "person" %in% names(l$data), NA))
  lines <- p$layers[[k]]$data
  expect_identical(as.integer(table(lines$person)), rep(2L, 60))
  one <- solomon_example[lines$person[1], ]
  expect_setequal(lines$score[lines$person == lines$person[1]], c(one$y_pre, one$y_post))
  # So do the lines as drawn: 60 of them, 30 in each pretested panel, each from
  # one participant's pretest to the same participant's posttest.
  drawn <- ggplot2::layer_data(p, k)
  drawn <- drawn[order(drawn$PANEL, drawn$group, drawn$x), ]
  ends <- split(drawn$y, paste(drawn$PANEL, drawn$group))
  expect_identical(unname(lengths(ends)), rep(2L, 60))
  pair <- function(pre, post) sort(paste(pre, post))
  for (panel in 1:2) {
    seen <- ends[startsWith(names(ends), paste0(panel, " "))]
    group <- solomon_example[solomon_example$pretested == 1 & solomon_example$treat == panel - 1, ]
    expect_identical(pair(vapply(seen, `[`, 0, 1L), vapply(seen, `[`, 0, 2L)),
                     pair(group$y_pre, group$y_post))
  }
  # They stand between the two means, which stay on the ticks.
  drawn <- p$data
  expect_true(all(points$x > 1.1 & points$x < 1.9))
  expect_identical(as.integer(drawn$time), as.integer(ggplot2::layer_data(
    p, max(which(geoms_of(p) == "GeomPoint")))$x))
  # No random number is drawn.
  withr::local_seed(1980331)
  before <- .Random.seed
  expect_identical(drawn_points(change_plot()), points)
  expect_identical(.Random.seed, before)

  expect_match(one_line(p$labels$caption),
               "The intervals are for each mean, not for the change.", fixed = TRUE)
  expect_error(change_plot(show_individuals = "yes"), "TRUE or FALSE")
})


test_that("the means alone are drawn on one pair of axes, as before (row C3)", {
  skip_on_cran()

  plain <- change_plot(show_individuals = FALSE)
  detailed <- change_plot()
  expect_equal(plain$data[names(plain$data)],
               detailed$data[!names(detailed$data) %in% c("panel", "x")])
  expect_identical(nrow(ggplot2::ggplot_build(plain)$layout$layout), 1L)
  expect_null(crosses_of(change_plot(change_gaps(), show_individuals = FALSE)))
  # Colour and shape mark the condition, and an open point an unpretested
  # group.
  drawn <- drawn_points(plain)
  expect_equal(drawn[order(drawn$drawn_x), "mean"],
               plain$data$mean[order(plain$data$time, plain$data$group)])
  expect_identical(drawn$colour == "#0072B2", as.character(drawn$condition) == "Control")
  expect_identical(drawn$shape == 21, as.character(drawn$condition) == "Control")
  expect_identical(drawn$fill == "white", drawn$design == "unpretested")
  caption <- one_line(plain$labels$caption)
  expect_match(caption, "not for the change")
  expect_match(caption,
               "Open points: the unpretested groups, observed at posttest only, by design.",
               fixed = TRUE)
  # The title starts at the left edge of the figure, in both forms.
  for (p in list(plain, detailed)) expect_identical(p$theme$plot.title.position, "plot")
})


test_that("the means alone say their n and whose scores they leave out (rows C2, C3, and U5)", {
  skip_on_cran()

  caption_of <- function(d = solomon_example, ...) {
    one_line(change_plot(d, show_individuals = FALSE, ...)$labels$caption)
  }
  expect_match(caption_of(), "^n = 30 in each mean. Means with 95%")
  expect_no_match(caption_of(), "leave out")

  # Ten of the pretested treatment have no posttest: the pretest mean is that
  # of the other 20.
  d <- solomon_example
  d$y_post[1:10] <- NA
  p <- change_plot(d, show_individuals = FALSE)
  expect_equal(p$data$mean[1], mean(d$y_pre[11:30]))
  expect_match(caption_of(d), paste(
    "^n of the means: pretested treatment 20 of 30; pretested control 30; unpretested treatment",
    "30; unpretested control 30. The pretest means leave out the pretests of 10 participants",
    "without a posttest."))
  # The two occasions of a group can differ in n.
  d$y_pre[12:13] <- NA
  p <- change_plot(d, show_individuals = FALSE)
  expect_identical(p$data$n[p$data$group == "Pretested treatment"], c(18L, 20L))
  expect_match(caption_of(d), "pretested treatment 18 at pretest and 20 at posttest, of 30;",
               fixed = TRUE)
  for (q in list(p, change_plot(d))) {
    expect_match(ggplot2::get_alt_text(q), "(n = 18 at pretest and 20 at posttest, of 30)",
                 fixed = TRUE)
  }
  # With the participants, the n stand under the columns.
  expect_no_match(one_line(change_plot(d)$labels$caption), "n of the means|leave out")

  # A fit leaves out the scores of those it did not analyze.
  d <- change_gaps()
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                          data = d))
  p <- plot_solomon_change(fit, show_individuals = FALSE)
  used <- .fit_participants(fit)$rows$analyzed
  some <- !is.na(d$y_post) | (d$pretested == 1 & !is.na(d$y_pre))
  expect_match(one_line(p$labels$caption), sprintf(
    "The means leave out the scores of %d participants the model did not analyze.",
    sum(some & !used)), fixed = TRUE)

  # More than eight groups: the range of the n.
  many <- withr::with_seed(1980354, {
    d <- expand.grid(i = 1:12, arm = letters[1:5], pretested = c(1, 0), stringsAsFactors = FALSE)
    d$y <- stats::rnorm(nrow(d))
    d$x <- ifelse(d$pretested == 1, d$y, NA)
    d$y[1:2] <- NA
    d
  })
  p <- plot_solomon_change(y, arm, pretested, x, control = "a", data = many,
                           show_individuals = FALSE)
  expect_match(one_line(p$labels$caption), "^n of the means: 10 to 12. The pretest means leave out")
  expect_figure_text_fits(p, c(7, 4.5))
})


test_that("missing scores are drawn and counted (row C2)", {
  skip_on_cran()

  p <- mai_change()
  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                         control = "Control", data = mai2020)
  # A cross for each participant without a posttest, below every score.
  crosses <- crosses_of(p)
  expect_identical(nrow(crosses), 78L)
  expect_true(all(crosses$time == "Posttest"))
  points <- drawn_points(p)
  band <- p$layers[[which(geoms_of(p) == "GeomRect")]]$aes_params
  expect_lt(band$ymax, min(points$score, p$data$lo))
  expect_true(all(crosses$score > band$ymin & crosses$score < band$ymax))
  # The counts of print(fit): an observed pretest, and no posttest.
  printed <- paste(utils::capture.output(print(fit)), collapse = " ")
  counted <- sum(crosses$cell %in% 1:3)
  expect_identical(counted, 44L)
  expect_match(one_line(printed), sprintf("(118 participants, %d without a posttest)", counted),
               fixed = TRUE)
  expect_match(one_line(p$labels$caption),
               "78 of 211 participants have no posttest, 44 of the 118 pretested among them.",
               fixed = TRUE)
  expect_match(one_line(p$labels$caption), paste(
    "Filled points are in the means; open points are not: pretests of participants without a",
    "posttest."), fixed = TRUE)
  points$open <- points$fill == "white"
  expect_identical(points$open, !points$used)
  # Their pretests are open and the others filled.
  pretests <- points[points$time == "Pretest", ]
  dropout <- is.na(mai2020$post_behavior)[mai2020$pretested == 1]
  expect_identical(sum(pretests$open), sum(dropout))
  expect_equal(sort(pretests$score[pretests$open]),
               sort(mai2020$pre_behavior[mai2020$pretested == 1][dropout]))
  expect_false(any(points$open[points$time == "Posttest"]))

  # Each mean is that of its filled points.
  for (i in seq_len(nrow(p$data))) {
    s <- p$data[i, ]
    filled <- points$score[points$panel == s$group & points$time == s$time & !points$open]
    expect_equal(mean(filled), s$mean)
    expect_identical(length(filled), as.integer(s$n))
  }
  # The posttest means use every posttest: those of the design figure.
  design <- .solomon_cell_table(fit)
  expect_equal(p$data$mean[p$data$time == "Posttest"], design$mean)

  # Missing pretests are crosses too; a pretest absent by design is not.
  d <- change_gaps()
  gaps <- change_plot(d)
  crosses <- crosses_of(gaps)
  expect_identical(as.integer(table(crosses$time)), c(3L, 4L))
  caption <- one_line(gaps$labels$caption)
  expect_match(caption, "4 of 120 participants have no posttest, 3 of the 60 pretested among them.",
               fixed = TRUE)
  expect_match(caption, "3 of the 60 pretested have no pretest, which is not imputed.", fixed = TRUE)
  # The pretest mean: both scores observed. The posttest mean: every posttest.
  g1 <- d[d$treat == 1 & d$pretested == 1, ]
  s <- gaps$data[gaps$data$group == "Pretested treatment", ]
  expect_equal(s$mean, c(mean(g1$y_pre[!is.na(g1$y_post)], na.rm = TRUE),
                         mean(g1$y_post, na.rm = TRUE)))
  expect_equal(s$n, c(27L, 28L))
  # The n of each mean, under its column.
  text <- p$layers[[which(geoms_of(p) == "GeomText")]]$data
  expect_setequal(text$label[text$panel == "Pretested Control"], "27 of 50")

  # With nothing missing there is no band and no word of it.
  full <- change_plot()
  expect_null(crosses_of(full))
  expect_false("GeomRect" %in% geoms_of(full))
  expect_no_match(full$labels$caption, "cross|no posttest")
})


test_that("every panel has the name, the scores, and the crosses of its group (rows C2 and C5)", {
  skip_on_cran()

  # Four groups, six, and eight, whose panels stand in two rows. The numbers of
  # missing scores differ, so that no group can be taken for another.
  arms <- list(c("Control", "Treatment"), c("Control", "A", "B"), c("Control", "A", "B", "C"))
  colours <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7")
  local_figure_device(7, 6)
  for (arm in arms) {
    d <- withr::with_seed(1980300, {
      d <- expand.grid(i = 1:20, arm = arm, pretested = 1:0, stringsAsFactors = FALSE)
      d$y <- stats::rnorm(nrow(d), 50, 10)
      d$x <- ifelse(d$pretested == 1, stats::rnorm(nrow(d), 50, 10), NA)
      d
    })
    cell <- match(paste(d$arm, d$pretested), unique(paste(d$arm, d$pretested)))
    d$y[d$i <= cell] <- NA
    d$x[d$i > 20 - cell - 2] <- NA
    if (length(arm) == 2L) d$arm <- as.integer(d$arm == "Treatment")
    p <- if (length(arm) == 2L) {
      plot_solomon_change(y, arm, pretested, x, data = d)
    } else {
      plot_solomon_change(y, arm, pretested, x, control = "Control", data = d)
    }
    if (length(arm) == 2L) d$arm <- arm[d$arm + 1L]
    points <- drawn_points(p)
    k <- which(vapply(p$layers, function(l) identical(l$aes_params$shape, 4), NA))
    crosses <- ggplot2::layer_data(p, k)
    names <- strip_names(p)
    expect_length(names, 2L * length(arm))
    for (j in seq_along(names)) {
      pretested <- startsWith(names[j], "Pretested ")
      condition <- arm[match(sub("^\\w+ ", "", tolower(names[j])), tolower(arm))]
      group <- d[d$arm == condition & d$pretested == pretested, ]
      expect_identical(nrow(group), 20L)
      seen <- points[points$drawn_panel == j, ]
      post <- seen$drawn_x > 1.5
      expect_equal(sort(seen$drawn_y[post]), sort(group$y))
      expect_equal(sort(seen$drawn_y[!post]), sort(group$x))
      absent <- crosses[as.integer(crosses$PANEL) == j, ]
      expect_identical(sum(absent$x > 1.5), sum(is.na(group$y)))
      expect_identical(sum(absent$x < 1.5), if (pretested) sum(is.na(group$x)) else 0L)
      expect_identical(unique(c(seen$colour, absent$colour)), colours[match(condition, arm)])
    }
  }
})


test_that("a fit gives the participants it analyzed (row C5)", {
  skip_on_cran()

  d <- change_gaps()
  for (handling in c("drop", "indicator")) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                            missing_pretest = handling, data = d))
    p <- plot_solomon_change(fit)
    used <- !is.na(d$y_post) & !is.na(d$age) &
      (handling == "indicator" | d$pretested == 0 | !is.na(d$y_pre))
    s <- p$data
    for (i in seq_len(nrow(s))) {
      group <- d$pretested == (s$design[i] == "pretested") &
        d$treat == (as.character(s$condition[i]) == "Treatment")
      v <- (if (s$time[i] == "Pretest") d$y_pre else d$y_post)[group & used]
      expect_equal(c(s$mean[i], s$lo[i], s$hi[i]), unname(t_summary(v[!is.na(v)])))
    }
    expect_equal(s$n[s$time == "Posttest"], .solomon_cell_table(fit)$n_analyzed)
    expect_match(one_line(p$labels$caption),
                 sprintf("The model analyzed %d of 120 participants.", sum(used)), fixed = TRUE)
    expect_match(one_line(p$labels$caption), paste(
      "Filled points are in the means; open points are not: participants the model did not",
      "analyze."), fixed = TRUE)
  }
  expect_equal(plot_solomon_change(fit = fit)$data, p$data)

  # The pretest is on its own scale, whatever the center.
  fits <- lapply(c("analyzed", "observed"), function(center) {
    plot_solomon_change(fit_solomon_glm(y_post, treat, pretested, y_pre, pretest_center = center,
                                        data = solomon_example))$data
  })
  expect_equal(fits[[1]], change_plot()$data)
  expect_equal(fits[[2]], change_plot()$data)

  # The confidence level of the fit.
  fit90 <- fit_solomon_glm(y_post, treat, pretested, y_pre, conf_level = 0.90,
                           data = solomon_example)
  expect_equal(plot_solomon_change(fit90)$data, change_plot(conf_level = 0.90)$data)
})


test_that("inputs the figure cannot draw are refused with the reason (row C5)", {

  without <- fit_solomon_glm(y_post, treat, pretested, data = solomon_example)
  expect_error(plot_solomon_change(without), "no pretest", fixed = TRUE)
  summary_fit <- with(steyn2005, solomon_from_summary(
    n = n, mean = mean, sd = sd, treat = condition, pretested = pretested, control = "Control"
  ))
  expect_error(plot_solomon_change(summary_fit), class = "solomonR_figure_fit_error")
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
  expect_error(plot_solomon_change(fit, y_pre = solomon_example$y_pre),
               "already holds the pretest")

  long <- rbind(solomon_example, solomon_example)
  long$id <- rep(seq_len(nrow(solomon_example)), 2)
  expect_error(change_plot(long, id = id), class = "solomonR_long_data_error")

  expect_error(change_plot(transform(solomon_example, treat = treat * 2)), "treat")
  expect_error(with(solomon_example, plot_solomon_change(y_post[-1], treat, pretested, y_pre)))
  expect_error(change_plot(conf_level = 2))
  expect_error(plot_solomon_change(y_post, treat, pretested, data = solomon_example),
               "`y_pre` is required")
  expect_error(change_plot(transform(solomon_example, y_pre = as.character(y_pre))),
               "`y_pre` must hold numeric")
})


test_that("the groups have the names of report_solomon() (row C5)", {
  skip_on_cran()

  expect_identical(levels(change_plot()$data$group),
                   c("Pretested treatment", "Pretested control",
                     "Unpretested treatment", "Unpretested control"))
  six <- mai_change()
  expect_identical(levels(six$data$group),
                   c("Pretested RP", "Pretested GS", "Pretested Control",
                     "Unpretested RP", "Unpretested GS", "Unpretested Control"))
  text <- one_line(paste(utils::capture.output(print(report_solomon(
    fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                    data = mai2020)
  ))), collapse = " "))
  for (g in levels(six$data$group)) {
    expect_match(text, sub("^U", "u", sub("^P", "p", g)), fixed = TRUE)
  }
})


test_that("the text of the means alone has the names of its legend (rows C3 and C5)", {

  d <- solomon_example
  d$arm <- ifelse(d$treat == 1, "Program", "Waitlist")
  d$y_post[1:3] <- NA
  d$y_pre[d$treat == 0 & d$pretested == 1] <- NA
  named <- function(...) {
    plot_solomon_change(y_post, arm, pretested, y_pre, control = "Waitlist", data = d, ...)
  }
  p <- named(show_individuals = FALSE)
  legend <- ggplot2::get_guide_data(p, "colour")$.label
  expect_identical(legend, c("Waitlist", "Program"))
  caption <- one_line(p$labels$caption)
  expect_match(caption, paste(
    "^n of the means: pretested Program 27 of 30; pretested Waitlist 30; unpretested Program 30;",
    "unpretested Waitlist 30."))
  expect_match(caption, "Pretested Waitlist (n = 30) has no participant with both scores",
               fixed = TRUE)
  alt <- ggplot2::get_alt_text(p)
  expect_match(alt, "Pretested Program: pretest ", fixed = TRUE)
  expect_match(alt, "in the pretested Program group", fixed = TRUE)
  expect_no_match(paste(caption, alt), "treatment|control")
  # The plot's data keep the names of report_solomon(), and so do the panels
  # and their caption.
  expect_identical(levels(p$data$group), levels(change_plot()$data$group))
  expect_match(one_line(named()$labels$caption), "Pretested control (n = 30) has no participant",
               fixed = TRUE)
  # An absent group, and a group without an interval.
  d <- d[!(d$arm == "Program" & d$pretested == 0), ]
  d <- d[!(d$arm == "Waitlist" & d$pretested == 0) | seq_len(nrow(d)) == nrow(d), ]
  caption <- one_line(named(show_individuals = FALSE)$labels$caption)
  expect_match(caption, "No posttest in: unpretested Program.", fixed = TRUE)
  expect_match(caption, "No interval: posttest of unpretested Waitlist (one participant).",
               fixed = TRUE)
})


test_that("each condition has its colour and shape in the panels too (row U2)", {
  skip_on_cran()

  look <- function(p) {
    drawn <- drawn_points(p)
    drawn$condition <- as.character(drawn$condition)
    unique(drawn[c("condition", "colour", "shape")])
  }
  four <- look(change_plot())
  expect_identical(nrow(four), 2L)
  expect_identical(four$shape[match(c("Control", "Treatment"), four$condition)], c(21L, 24L))
  six <- look(mai_change())
  at <- match(c("Control", "RP", "GS"), six$condition)
  expect_identical(nrow(six), 3L)
  expect_identical(six$colour[at], c("#0072B2", "#D55E00", "#009E73"))
  expect_identical(six$shape[at], c(21L, 24L, 22L))
  # The same as in the figure of the means alone.
  drawn <- drawn_points(mai_change(show_individuals = FALSE))
  expect_identical(nrow(drawn), 9L)
  k <- match(as.character(drawn$condition), six$condition)
  expect_identical(drawn$shape, six$shape[k])
  expect_identical(drawn$colour, six$colour[k])
})


test_that("the alternative text of a count model says when a change is one (row U6)", {
  skip_on_cran()

  d <- solomon_example
  d$count <- withr::with_seed(1980360, stats::rpois(nrow(d), 3 + d$treat))
  note <- paste("The posttest is a count, so this is an amount of change only if the pretest is a",
                "count of the same kind.")
  for (family in list(stats::poisson(), "negative_binomial")) {
    fit <- suppressWarnings(fit_solomon_glm(count, treat, pretested, y_pre, family = family,
                                            data = d))
    expect_match(ggplot2::get_alt_text(plot_solomon_change(fit)), note, fixed = TRUE)
  }
  expect_no_match(ggplot2::get_alt_text(change_plot()), "count")
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)
  expect_no_match(ggplot2::get_alt_text(plot_solomon_change(fit)), "count")
})


test_that("the intervals follow the scores and the clusters (row U5)", {
  skip_on_cran()

  # Two occasions scored 0/1: Wilson's interval for each.
  d <- solomon_example
  d$y_post <- as.integer(d$y_post > 54)
  d$y_pre <- as.integer(d$y_pre > 54)
  p <- change_plot(d)
  s <- p$data
  for (i in seq_len(nrow(s))) {
    g <- d[d$pretested == (s$design[i] == "pretested") & d$treat == (s$condition[i] == "Treatment"), ]
    v <- if (s$time[i] == "Pretest") g$y_pre else g$y_post
    expect_equal(c(s$lo[i], s$hi[i]),
                 as.numeric(stats::prop.test(sum(v), length(v), correct = FALSE)$conf.int))
  }
  expect_identical(p$labels$y, "Proportion")
  expect_match(p$labels$caption, "Wilson")
  # A 0/1 posttest after a pretest in scores.
  d$y_pre <- solomon_example$y_pre
  mixed <- change_plot(d)
  expect_match(one_line(mixed$labels$caption),
               "1 df (pretest); Wilson (1927) score (posttest, scored 0/1).", fixed = TRUE)
  expect_equal(mixed$data$lo[mixed$data$time == "Pretest"],
               change_plot()$data$lo[change_plot()$data$time == "Pretest"])
  # No change is stated between the two scales: "the mean falls by 49.07".
  for (q in list(mixed, change_plot(d, show_individuals = FALSE))) {
    alt <- ggplot2::get_alt_text(q)
    expect_no_match(alt, "falls|rises")
    expect_match(alt, "on different scales, as one of them is scored 0/1", fixed = TRUE)
    expect_match(one_line(q$labels$caption), "The two occasions are on different scales",
                 fixed = TRUE)
  }
  expect_match(ggplot2::get_alt_text(p), "From pretest to posttest, the mean rises by .200",
               fixed = TRUE)
  expect_no_match(one_line(p$labels$caption), "different scales")

  # A fit with clusters: CR2, at both occasions.
  d <- withr::with_seed(1980332, {
    d <- expand.grid(i = 1:8, class = 1:16)
    d$treat <- as.integer(d$class %% 2 == 0)
    d$pretested <- as.integer(d$class <= 8)
    a <- 50 + stats::rnorm(16, 0, 5)[d$class] + stats::rnorm(nrow(d), 0, 6)
    d$pre <- ifelse(d$pretested == 1, a + stats::rnorm(nrow(d), 0, 3), NA)
    d$post <- a + 3 * d$treat + stats::rnorm(nrow(d), 0, 4)
    d
  })
  fit <- fit_solomon_glm(post, treat, pretested, pre, robust = "CR2", cluster = class, data = d)
  p <- plot_solomon_change(fit)
  g <- d[d$treat == 0 & d$pretested == 1, ]
  ci <- clubSandwich::conf_int(stats::lm(pre ~ 1, data = g), vcov = "CR2", cluster = g$class)
  s <- p$data[p$data$group == "Pretested control" & p$data$time == "Pretest", ]
  expect_equal(c(s$lo, s$hi, s$df), c(ci$CI_L, ci$CI_U, ci$df), tolerance = 1e-8)
  expect_match(one_line(p$labels$caption), "cluster-robust (CR2)", fixed = TRUE)
  expect_no_match(p$labels$caption, "No interval")

  # Equal means of the classes: no interval, with the reason.
  in_group <- d$treat == 0 & d$pretested == 0
  d$post[in_group] <- rep(c(48, 49, 50, 51, 52, 53, 54, 55), 4)
  fit <- fit_solomon_glm(post, treat, pretested, pre, robust = "CR2", cluster = class, data = d)
  p <- plot_solomon_change(fit)
  expect_identical(is.na(p$data$lo), p$data$group == "Unpretested control")
  expect_match(one_line(p$labels$caption),
               "No interval: posttest of unpretested control (cluster means all equal).",
               fixed = TRUE)
})


test_that("the caption is set in lines that fit, flush left (#108)", {

  p <- change_plot()
  minus <- intToUtf8(0x2212)
  expect_equal(
    one_line(p$labels$caption),
    paste("Each line joins one participant's scores. Diamonds: means, with 95% confidence",
          "intervals of each mean. Intervals: t with n", minus, "1 df in each group. The",
          "intervals are for each mean, not for the change. Unpretested groups are observed",
          "at posttest only, by design.")
  )
  expect_equal(p$theme$plot.caption$hjust, 0)
  expect_equal(p$theme$plot.caption.position, "plot")
  for (q in list(p, change_plot(change_gaps()), mai_change())) {
    lines <- strsplit(q$labels$caption, "\n", fixed = TRUE)[[1]]
    expect_true(all(nchar(lines) <= .figure_text_chars(.figure_caption_size)))
  }
})


test_that("the confidence level can be changed", {

  p <- change_plot(conf_level = 0.90)
  expect_match(p$labels$caption, "with 90% confidence\\s+intervals of each mean")
  g1 <- solomon_example$y_pre[solomon_example$treat == 1 & solomon_example$pretested == 1]
  row <- p$data[p$data$group == "Pretested treatment" & p$data$time == "Pretest", ]
  expect_equal(row$lo, mean(g1) - stats::qt(0.95, length(g1) - 1) * stats::sd(g1) / sqrt(length(g1)))
})


test_that("each line ends at its group's points (row C1 of #198)", {
  skip_on_cran()

  # The drawn line and point positions of the figure of the means, each as
  # "group x y".
  drawn <- function(p) {
    built <- ggplot2::ggplot_build(p)
    at <- function(group, x, y) paste(group, format(round(x, 8)), format(round(y, 8)))
    line <- built$data[[which(geoms_of(p) == "GeomLine")]]
    point <- drawn_points(p)
    list(line = at(line$group, line$x, line$y),
         point = at(point$drawn_group, point$drawn_x, point$drawn_y))
  }
  means <- function(d = solomon_example) change_plot(d, show_individuals = FALSE)

  # The lines were dodged among the two pretested groups and the points among
  # all four, so at posttest the lines ended 0.025 and 0.075 beside their
  # points.
  full <- drawn(means())
  expect_true(all(full$line %in% full$point))
  # Two ends for each pretested group; an unpretested group has one point
  # and draws no line.
  expect_identical(sort(as.vector(table(sub(" .*", "", full$line)))), c(1L, 1L, 2L, 2L))

  # With the pretested control drawn at posttest only (W7), the pretested
  # treatment's line still ends at its points.
  d <- solomon_example
  d$y_pre[d$pretested == 1 & d$treat == 0] <- NA
  untraced <- drawn(means(d))
  expect_true(all(untraced$line %in% untraced$point))
  expect_length(unique(sub(" .*", "", untraced$line)), 4L)

  # In the figure with the participants, the black line joins the two means
  # of each traced group.
  p <- change_plot(d)
  mean_line <- p$layers[[max(which(geoms_of(p) == "GeomLine"))]]$data
  expect_identical(as.character(mean_line$group), rep("Pretested treatment", 2))
  expect_equal(mean_line$mean, p$data$mean[p$data$group == "Pretested treatment"])

  # With no pretest at all, no mean line is drawn, and the figures draw
  # without a message about groups of one observation.
  d$y_pre <- NA_real_
  m <- mai2020
  m$pre_behavior <- NA_real_
  local_figure_device(7, 4.5)
  for (show in c(TRUE, FALSE)) {
    for (p in list(change_plot(d, show_individuals = show),
                   mai_change(m, show_individuals = show))) {
      expect_identical(nrow(p$layers[[max(which(geoms_of(p) == "GeomLine"))]]$data), 0L)
      expect_silent(ggplot2::ggplotGrob(p))
    }
  }
})


test_that("an absent group keeps its place (row C2)", {
  skip_on_cran()

  d <- solomon_example[!(solomon_example$treat == 1 & solomon_example$pretested == 0), ]
  p <- change_plot(d)
  expect_identical(as.character(ggplot2::ggplot_build(p)$layout$layout$panel)[4],
                   "Unpretested treatment")
  text <- p$layers[[which(geoms_of(p) == "GeomText")]]$data
  expect_identical(text$label[text$panel == "Unpretested treatment"], "n = 0")
  expect_match(p$labels$caption, "No posttest in: unpretested treatment.", fixed = TRUE)
  expect_false("Unpretested treatment" %in% as.character(p$data$group))
})


test_that("the alternative text gives every estimate (row U6)", {
  skip_on_cran()

  for (p in list(change_plot(), change_plot(show_individuals = FALSE), mai_change(),
                 change_plot(change_gaps()))) {
    alt <- ggplot2::get_alt_text(p)
    s <- p$data
    for (i in seq_len(nrow(s))) {
      expect_match(alt, sprintf("%s %.2f [%.2f, %.2f]", tolower(s$time[i]), s$mean[i],
                                s$lo[i], s$hi[i]), fixed = TRUE)
      expect_match(alt, paste0(s$group[i], ": "), fixed = TRUE)
    }
  }
  expect_match(ggplot2::get_alt_text(mai_change()),
               paste("falls by 0.185 in the pretested RP group, rises by 0.0159 in the pretested GS",
                     "group, and falls by 0.00988 in the pretested Control group."), fixed = TRUE)
  expect_match(ggplot2::get_alt_text(change_plot()), "rises by 6.60 in the pretested treatment group",
               fixed = TRUE)
})


test_that("the labels of the change figure have room at 7 inches (row U3)", {
  skip_on_cran()

  many <- withr::with_seed(1980333, {
    d <- expand.grid(i = 1:12, arm = c("Waitlist control", "Psychoeducation leaflet or booklet",
                                       "cognitive_behavioral_therapy",
                                       "Electroencephalographic biofeedback", "Role play",
                                       "Goal setting"),
                     pretested = c(1, 0), stringsAsFactors = FALSE)
    d$y <- stats::rnorm(nrow(d), 50, 10)
    d$x <- ifelse(d$pretested == 1, d$y + stats::rnorm(nrow(d), 0, 5), NA)
    d$y[c(4, 30, 77)] <- NA
    d
  })
  # 150 in a group: the n labels are "149/150".
  large <- mai2020[rep(seq_len(nrow(mai2020)), 5), ]
  cases <- list(
    list(change_plot(), pkgdown_size), list(change_plot(), c(7, 4.5)),
    list(change_plot(change_gaps()), c(7, 4.5)), list(mai_change(), c(7, 4.5)),
    list(mai_change(large), c(7, 4.5)),
    list(plot_solomon_change(y, arm, pretested, x, control = "Waitlist control", data = many),
         c(7, 6))
  )
  for (case in cases) {
    expect_figure_text_fits(case[[1]], case[[2]])
    expect_facet_text_apart(case[[1]], case[[2]])
  }
  text <- cases[[5]][[1]]$layers[[which(geoms_of(cases[[5]][[1]]) == "GeomText")]]$data
  expect_true("135/250" %in% text$label)
  # The numbers of the y axis and "Missing" are apart (their digits are 0.096
  # inches high, 0.11 in a larger font), and the n labels are in their panel,
  # at the height the help page gives: with seven long names, and with the
  # lowest score on a number of the axis, the closest it can be to "Missing".
  arms <- c("Wait-list control condition", "Cognitive-behavioral group therapy",
            "Psychoeducation with telephone support", "Mindfulness", "Pharmacotherapy",
            "Interpersonal psychotherapy", "Exercise prescription")
  seven <- withr::with_seed(1980361, {
    d <- expand.grid(i = 1:12, arm = arms, pretested = c(1, 0), stringsAsFactors = FALSE)
    d$y <- round(pmin(80, pmax(20, stats::rnorm(nrow(d), 50, 10))))
    d$x <- ifelse(d$pretested == 1, d$y, NA)
    d$y[1:2] <- c(20, 80)
    d$y[c(4, 30, 77)] <- NA
    d
  })
  p <- plot_solomon_change(y, arm, pretested, x, control = arms[1], data = seven)
  scale <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  breaks <- sort(scale$get_breaks())
  expect_true(20 %in% breaks)
  room <- figure_label_room(p, c(7, 6))
  expect_gte(length(breaks), 3L)
  expect_gt(min(diff(breaks)) / diff(scale$continuous_range) * room[["panel"]], 0.11)
  expect_gt(room[["below"]], 0.02)
  # In a lower figure the labels are not cut at the edge of their panel.
  expect_identical(p$coordinates$clip, "off")
  expect_silent(p + ggplot2::coord_cartesian(ylim = c(0, 80)))
  # More than three conditions: the pretested groups above the unpretested.
  layout <- ggplot2::ggplot_build(cases[[6]][[1]])$layout$layout
  expect_identical(layout$ROW, rep(1:2, each = 6))
  expect_identical(grepl("^Pretested", layout$panel), rep(c(TRUE, FALSE), each = 6))
})
