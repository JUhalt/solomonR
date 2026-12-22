change_plot <- function(d = solomon_example, ...) {
  with(d, plot_solomon_change(y_post, treat, pretested, y_pre, ...))
}

t_summary <- function(v) {
  n <- length(v)
  crit <- stats::qt(0.975, n - 1)
  se <- stats::sd(v) / sqrt(n)
  c(mean = mean(v), lo = mean(v) - crit * se, hi = mean(v) + crit * se)
}


test_that("pretested groups show both time points with t intervals", {

  p <- change_plot()
  s <- p$data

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
})


test_that("the caption is set two sentences or one to a line, flush left (#108)", {

  p <- change_plot()
  expect_equal(
    p$labels$caption,
    paste0("95% t intervals. Pretested groups: 60 participants with both scores.\n",
           "Unpretested groups are observed at posttest only, by design.")
  )
  expect_equal(p$theme$plot.caption$hjust, 0)
  expect_equal(p$theme$plot.caption.position, "plot")

  # A long line is wrapped between words.
  d <- solomon_example
  d$y_pre[which(d$pretested == 1)[1:3]] <- NA
  lines <- strsplit(change_plot(d)$labels$caption, "\n", fixed = TRUE)[[1]]
  expect_equal(lines[3:4], c(
    "3 pretested participant(s) with a missing pretest are excluded from the trajectories, not",
    "imputed."
  ))
  expect_true(all(nchar(lines) <= .figure_text_chars(.figure_caption_size)))
})


test_that("incidental pretest missingness is excluded and reported, not imputed", {

  d <- solomon_example
  pretested_rows <- which(d$pretested == 1)
  d$y_pre[pretested_rows[1:3]] <- NA

  p <- change_plot(d)
  expect_match(p$labels$caption, "3 pretested participant\\(s\\) with a missing pretest")
  expect_match(p$labels$caption, sprintf("%d participants with both scores",
                                         length(pretested_rows) - 3L))

  complete <- d[d$pretested == 1 & !is.na(d$y_pre), ]
  total <- sum(p$data$n[p$data$design == "pretested" & p$data$time == "Pretest"])
  expect_equal(total, nrow(complete))
})


test_that("individual trajectories are optional", {

  plain <- change_plot()
  detailed <- change_plot(show_individuals = TRUE)
  expect_equal(length(detailed$layers), length(plain$layers) + 1L)

  individuals <- detailed$layers[[1]]$data
  n_pretested <- sum(solomon_example$pretested == 1)
  expect_equal(nrow(individuals), 2L * n_pretested)
  expect_equal(length(unique(individuals$id)), n_pretested)
})


test_that("the confidence level can be changed", {

  p <- change_plot(conf_level = 0.90)
  expect_match(p$labels$caption, "^90% t intervals")
  g1 <- solomon_example$y_pre[solomon_example$treat == 1 & solomon_example$pretested == 1]
  row <- p$data[p$data$group == "Pretested treatment" & p$data$time == "Pretest", ]
  expect_equal(row$lo, mean(g1) - stats::qt(0.95, length(g1) - 1) * stats::sd(g1) / sqrt(length(g1)))
})


test_that("miscoded or mismatched inputs are refused", {

  expect_error(with(solomon_example,
                    plot_solomon_change(y_post, treat * 2, pretested, y_pre)), "treat")
  expect_error(with(solomon_example,
                    plot_solomon_change(y_post[-1], treat, pretested, y_pre)))
  expect_error(change_plot(conf_level = 2))
})


test_that("each line ends at its group's points (row C1 of #198)", {

  # The drawn line and point positions, each as "colour x y": the four
  # groups have four colours.
  drawn <- function(p) {
    built <- ggplot2::ggplot_build(p)
    geoms <- vapply(p$layers, function(l) class(l$geom)[1], "")
    at <- function(layer) {
      paste(layer$colour, format(round(layer$x, 8)), format(round(layer$y, 8)))
    }
    list(line = at(built$data[[which(geoms == "GeomLine")]]),
         point = at(built$data[[which(geoms == "GeomPoint")]]))
  }

  # The lines were dodged among the two pretested groups and the points among
  # all four, so at posttest the lines ended 0.025 and 0.075 beside their
  # points.
  full <- drawn(change_plot())
  expect_true(all(full$line %in% full$point))
  # Two ends for each pretested group; an unpretested group has one point
  # and draws no line.
  expect_identical(sort(as.vector(table(sub(" .*", "", full$line)))), c(1L, 1L, 2L, 2L))

  # With the pretested control drawn at posttest only (W7), the pretested
  # treatment's line still ends at its points.
  d <- solomon_example
  d$y_pre[d$pretested == 1 & d$treat == 0] <- NA
  untraced <- drawn(change_plot(d))
  expect_true(all(untraced$line %in% untraced$point))
  expect_length(unique(sub(" .*", "", untraced$line)), 4L)

  # With no pretest at all, no line is drawn, and the figure draws without
  # a message about groups of one observation.
  d$y_pre <- NA_real_
  p <- change_plot(d)
  expect_identical(nrow(p$layers[[1]]$data), 0L)
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  expect_silent(ggplot2::ggplotGrob(p))

  # The same with several treatments.
  m <- mai2020
  m$pre_behavior <- NA_real_
  p <- plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
                           control = "Control", data = m)
  expect_identical(nrow(p$layers[[1]]$data), 0L)
  expect_silent(ggplot2::ggplotGrob(p))
})
