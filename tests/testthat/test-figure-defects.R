# Figures that showed something false: W1-W8 of the figures record (#198).
# Each test fails on the code before the fix.

# ---- W1, W2: plot_solomon() labels -------------------------------------------

# The tick labels and the drawn means of plot_solomon(), captured from its
# calls to graphics::axis() and graphics::points().
solomon_ticks <- function(...) {
  drawn <- new.env()
  drawn$numbered <- 0L
  local_mocked_bindings(
    # plot() draws its default axes through axis() too: a side-1 call
    # without labels and without xaxt = "n" draws numbers under the cells.
    axis = function(side, at = NULL, labels = TRUE, ...) {
      if (is.character(labels)) {
        drawn$at <- at
        drawn$labels <- labels
      } else if (side == 1 && !identical(list(...)$xaxt, "n")) {
        drawn$numbered <- drawn$numbered + 1L
      }
    },
    points = function(x, y, ...) {
      drawn$x <- x
      drawn$y <- y
    },
    .package = "graphics"
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  table <- suppressWarnings(plot_solomon(...))
  list(at = drawn$at, labels = drawn$labels,
       mean = drawn$y[match(drawn$at, drawn$x)], table = table,
       numbered = drawn$numbered)
}

test_that("each plot_solomon() tick label stands under its own cell's mean (W1)", {
  d <- solomon_example
  got <- solomon_ticks(d$y_post, d$treat, d$pretested)
  expect_setequal(got$labels, c("Pre:C", "Pre:T", "Un:C", "Un:T"))
  for (i in seq_along(got$labels)) {
    pre <- if (startsWith(got$labels[i], "Pre")) 1 else 0
    trt <- if (endsWith(got$labels[i], "T")) 1 else 0
    expect_equal(got$mean[i], mean(d$y_post[d$pretested == pre & d$treat == trt]),
                 label = got$labels[i])
  }
  # The pretested groups on the left, as in plot_solomon_means().
  expect_identical(got$labels[order(got$at)], c("Pre:C", "Pre:T", "Un:C", "Un:T"))
  # On solomon_example the unpretested control mean, about 51.1, is no longer
  # labeled "Pre:C".
  un_control <- mean(d$y_post[d$pretested == 0 & d$treat == 0])
  expect_equal(round(un_control, 1), 51.1)
  expect_false(isTRUE(all.equal(got$mean[got$labels == "Pre:C"], un_control)))
  # No numbered x axis is drawn under the labels, which read "Pr1:C" with
  # one.
  expect_identical(got$numbered, 0L)
})

test_that("plot_solomon() places a logical treat by its codes (W2)", {
  d <- solomon_example
  coded <- solomon_ticks(d$y_post, d$treat, d$pretested)
  logical <- solomon_ticks(d$y_post, d$treat == 1, d$pretested == 1)
  expect_identical(logical$labels, coded$labels)
  expect_identical(logical$mean, coded$mean)
})

test_that("plot_solomon() refuses a treat that is not coded 0/1 (W2)", {
  d <- solomon_example
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # A character treat whose treatment sorts first was drawn under "C".
  arm <- ifelse(d$treat == 1, "Active", "Waitlist")
  expect_error(suppressWarnings(plot_solomon(d$y_post, arm, d$pretested)),
               "`treat` must be a numeric 0/1")
  # The message asks for a recode, not a recode "before fitting": the
  # figure fits nothing.
  msg <- tryCatch(suppressWarnings(plot_solomon(d$y_post, arm, d$pretested)),
                  error = conditionMessage)
  expect_match(msg, "Recode it, for example", fixed = TRUE)
  expect_no_match(msg, "fitting", fixed = TRUE)
  # A treat coded 1/2 was drawn as if 1 were the control.
  expect_error(suppressWarnings(plot_solomon(d$y_post, d$treat + 1, d$pretested)),
               "`treat` must be coded 0/1")
  expect_error(suppressWarnings(plot_solomon(d$y_post, d$treat, d$pretested + 1)),
               "`pretested` must be coded 0/1")
})

test_that("plot_solomon() leaves out a row with a missing value (row B2)", {
  d <- solomon_example
  y <- d$y_post
  treat <- d$treat
  pretested <- d$pretested
  y[c(1, 40)] <- NA
  treat[2] <- NA
  pretested[3] <- NA
  keep <- !is.na(y) & !is.na(treat) & !is.na(pretested)
  # Each of these stopped the figure: a mean of NA, or a cell of NA.
  got <- solomon_ticks(y, treat, pretested)
  # The rows run by pretested, then treat.
  expect_equal(got$table$n, as.vector(t(table(pretested[keep], treat[keep]))))
  for (i in seq_along(got$labels)) {
    pre <- if (startsWith(got$labels[i], "Pre")) 1 else 0
    trt <- if (endsWith(got$labels[i], "T")) 1 else 0
    expect_equal(got$mean[i], mean(y[keep & pretested == pre & treat == trt]),
                 label = got$labels[i])
  }
  # Complete data give the table they gave.
  expect_identical(solomon_ticks(y[keep], treat[keep], pretested[keep])$table, got$table)
})

# ---- W3: plot_sensitization() scale for a non-identity link ------------------

test_that("plot_sensitization() names the link scale of a Gaussian log-link fit (W3)", {
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre,
                         family = stats::gaussian(link = "log"), data = solomon_example)
  p <- plot_sensitization(fit)
  expect_identical(p$labels$y, "Adjusted mean (log link scale)")
  # The observed means, on the outcome's scale, are not drawn beside means
  # on the log scale.
  expect_length(p$layers, 3L)
  expect_no_match(p$labels$caption, "Hollow points")

  # An identity link keeps the outcome's scale, whatever the family.
  identity <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
  expect_identical(plot_sensitization(identity)$labels$y, "Adjusted posttest mean")
})

test_that("plot_sensitization() names the link scale with several treatments (W3)", {
  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                         family = stats::gaussian(link = "log"), data = mai2020)
  p <- plot_sensitization(fit)
  expect_identical(p$labels$y, "Adjusted mean (log link scale)")
  expect_length(p$layers, 3L)
})

# ---- W4: observed means of the participants analyzed -------------------------

test_that("plot_sensitization()'s observed means leave out those the fit dropped (W4)", {
  d <- solomon_example
  gone <- withr::with_seed(1610800, sample(which(d$pretested == 1), 8))
  d$y_pre[gone] <- NA
  # The fit warns of the pretests it leaves out.
  fit <- suppressWarnings(
    fit_solomon_glm(y_post, treat, pretested, y_pre, missing_pretest = "drop", data = d)
  )
  p <- plot_sensitization(fit)
  observed <- p$layers[[4]]$data
  analyzed <- !is.na(d$y_post) & (d$pretested == 0 | !is.na(d$y_pre))
  for (i in seq_len(nrow(observed))) {
    rows <- analyzed & d$treat == observed$treat[i] & d$pretested == observed$pretested[i]
    expect_equal(observed$y[i], mean(d$y_post[rows]))
  }
  # The pretested means differ from those of all pretested participants.
  pre_control <- observed$y[observed$pretested == 1 & observed$treat == 0]
  expect_false(isTRUE(all.equal(pre_control, mean(d$y_post[d$pretested == 1 & d$treat == 0]))))
})

test_that("plot_sensitization()'s observed means with several treatments are of those analyzed (W4)", {
  d <- mai2020
  gone <- withr::with_seed(1610801, sample(which(d$pretested == 1 & !is.na(d$pre_behavior)), 10))
  d$pre_behavior[gone] <- NA
  fit <- suppressWarnings(
    fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                    control = "Control", missing_pretest = "drop", data = d)
  )
  observed <- plot_sensitization(fit)$layers[[4]]$data
  analyzed <- !is.na(d$post_behavior) & (d$pretested == 0 | !is.na(d$pre_behavior))
  for (i in seq_len(nrow(observed))) {
    rows <- analyzed & d$condition == observed$treat[i] & d$pretested == observed$pretested[i]
    expect_equal(observed$y[i], mean(d$post_behavior[rows]), label = observed$treat[i])
  }
})

# ---- W5: "p = 0.000" ---------------------------------------------------------

test_that("plot_perm() gives a p-value below .001 as p < .001, never 0.000 (W5)", {
  fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  perm <- perm_solomon(fit, reps = 19, seed = 1610802, return_dist = TRUE)
  # With the default 5000 permutations and none as extreme, p = 1/5001.
  perm$p_perm <- 1 / 5001
  subtitle <- plot_perm(perm)$labels$subtitle
  expect_match(subtitle, "permutation p < .001 (19 permutations)", fixed = TRUE)
  expect_no_match(subtitle, "0.000", fixed = TRUE)
  perm$p_perm <- 0.0234
  expect_match(plot_perm(perm)$labels$subtitle, "permutation p = .023 ", fixed = TRUE)
})

test_that("plot_classic_flow() gives a p-value below .001 as p < .001 (W5)", {
  d <- simulate_solomon(n = 60, delta = 2, seed = 1610803)
  fit <- with(d, fit_solomon_classic(y_post, treat, pretested, y_pre))
  expect_lt(min(vapply(fit$tests, function(t) {
    if (is.null(t$result$p.value)) NA_real_ else as.numeric(t$result$p.value[1])
  }, numeric(1)), na.rm = TRUE), 0.001)
  p <- plot_classic_flow(fit)
  i <- which(vapply(p$layers, function(l) class(l$geom)[1], character(1)) == "GeomRect")
  labels <- p$layers[[i[1]]]$data$label
  expect_true(any(grepl(", p < .001", labels, fixed = TRUE)))
  expect_false(any(grepl("0.000", labels, fixed = TRUE)))
})

# ---- W6: the plot_power_solomon() caption ------------------------------------

test_that("the plot_power_solomon() simulation caption fits a 7-inch figure (W6)", {
  p <- plot_power_solomon(n = c(10, 20), estimand = "ate", method = "simulation",
                          sims = 20, seed = 1610804)
  expect_match(p$labels$caption, "bands are 2 MCSE", fixed = TRUE)
  expect_figure_text_fits(p, c(7, 5))
  expect_figure_text_fits(plot_power_solomon(n = c(10, 20), estimand = "ate", method = "simulation",
                                             sims = 20, seed = 1610804, target = NULL),
                          c(7, 5))
})

# ---- W7: inputs drawn falsely, with no message --------------------------------

test_that("plot_solomon_means() refuses a table of group means (W7)", {
  expect_error(plot_solomon_means(mean, treat, pretested, data = lana1959),
               class = "solomonR_summary_data_error")
  expect_error(plot_solomon_means(mean, condition, pretested, control = "Control",
                                  data = steyn2005),
               "solomon_from_summary", class = "solomonR_summary_data_error")
  d <- solomon_example
  expect_error(plot_solomon_means(as.character(d$y_post), d$treat, d$pretested),
               "numeric scores")
  expect_error(plot_solomon_means(rep(NA_real_, nrow(d)), d$treat, d$pretested),
               "no observed scores")
  # The same checks with several treatments.
  expect_error(plot_solomon_means(as.character(post_behavior), condition, pretested,
                                  control = "Control", data = mai2020),
               "numeric scores")
  expect_error(plot_solomon_means(rep(NA_real_, nrow(mai2020)), condition, pretested,
                                  control = "Control", data = mai2020),
               "no observed scores")
})

test_that("plot_solomon_design() refuses a y_post that is not numeric (W7, row D3)", {
  d <- solomon_example
  # Character scores gave every group "posttest mean NA".
  expect_error(plot_solomon_design(as.character(d$y_post), d$treat, d$pretested),
               "numeric scores")
  expect_error(plot_solomon_design(factor(d$y_post), d$treat, d$pretested),
               "numeric scores")
  # Scores with none observed are still drawn, each group flagged.
  p <- plot_solomon_design(rep(NA_real_, nrow(d)), d$treat, d$pretested)
  expect_match(p$labels$caption, "^Flagged:")
  # A logical outcome is drawn as 0/1, as before.
  drawn_text <- function(p) {
    unlist(lapply(ggplot2::ggplot_build(p)$data, function(layer) layer$label))
  }
  y <- d$y_post > stats::median(d$y_post)
  coded <- drawn_text(plot_solomon_design(as.integer(y), d$treat, d$pretested))
  expect_true(any(grepl("posttest mean 0.", coded, fixed = TRUE)))
  expect_identical(drawn_text(plot_solomon_design(y, d$treat, d$pretested)), coded)
})

test_that("plot_solomon_means() draws a 0/1 outcome as proportions within [0, 1] (W7)", {
  d <- withr::with_seed(1610805, data.frame(
    treat = rep(c(0, 1), each = 50), pretested = rep(c(0, 1, 0, 1), each = 25)
  ))
  d$y <- withr::with_seed(1610806, stats::rbinom(100, 1, ifelse(d$treat == 1, 0.12, 0.04)))
  p <- plot_solomon_means(y, treat, pretested, data = d)
  cells <- p$data
  expect_true(all(cells$lo >= 0 & cells$hi <= 1))
  expect_identical(p$labels$y, "Posttest proportion")
  expect_match(p$labels$subtitle, "Wilson", fixed = TRUE)
  # Wilson's (1927) limits, computed by hand for each cell.
  z <- stats::qnorm(0.975)
  for (i in seq_len(nrow(cells))) {
    v <- d$y[d$treat == cells$treat[i] & d$pretested == cells$pretested[i]]
    n <- length(v)
    k <- sum(v)
    centre <- (k + z^2 / 2) / (n + z^2)
    half <- z * sqrt(n) / (n + z^2) * sqrt(k / n * (1 - k / n) + z^2 / (4 * n))
    expect_equal(c(cells$mean[i], cells$lo[i], cells$hi[i]),
                 c(k / n, max(0, centre - half), min(1, centre + half)))
  }
  # A logical outcome is the same outcome.
  expect_equal(plot_solomon_means(y == 1, treat, pretested, data = d)$data, cells)

  # With several treatments, each of the six groups is drawn the same way:
  # its proportion with the Wilson limits, which prop.test() gives without
  # the continuity correction.
  m <- mai2020
  m$above <- as.integer(m$post_behavior > stats::median(m$post_behavior, na.rm = TRUE))
  p <- plot_solomon_means(above, condition, pretested, control = "Control", data = m)
  cells <- p$data
  expect_identical(nrow(cells), 6L)
  expect_identical(p$labels$y, "Posttest proportion")
  expect_match(p$labels$subtitle, "Wilson", fixed = TRUE)
  for (i in seq_len(nrow(cells))) {
    v <- m$above[m$condition == cells$treat[i] & m$pretested == cells$pretested[i] &
                   !is.na(m$above)]
    expect_equal(c(cells$mean[i], cells$lo[i], cells$hi[i]),
                 c(mean(v), stats::prop.test(sum(v), length(v), correct = FALSE)$conf.int))
  }
})

test_that("plot_solomon_change() refuses a table of group means (W7)", {
  expect_error(plot_solomon_change(post_mean, treat, pretested, pre_mean, data = data.frame(
    post_mean = c(50, 55, 52, 57), pre_mean = c(48, 49, NA, NA),
    treat = c(0, 1, 0, 1), pretested = c(1, 1, 0, 0)
  )), class = "solomonR_summary_data_error")
  # With several treatments: the six group means of mai2020, with a
  # pretest mean for each pretested group.
  means <- stats::aggregate(cbind(post_behavior, pre_behavior) ~ condition + pretested,
                            data = mai2020, FUN = function(x) mean(x, na.rm = TRUE),
                            na.action = stats::na.pass)
  means$pre_behavior[means$pretested == 0] <- NA
  expect_identical(nrow(means), 6L)
  expect_false(anyNA(means$pre_behavior[means$pretested == 1]))
  expect_error(plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
                                   control = "Control", data = means),
               "solomon_from_summary", class = "solomonR_summary_data_error")
})

# The colour a built figure gives each group (or condition) it draws, by
# name, and the entries of its colour legend.
drawn_colours <- function(p, var = "group") {
  scale <- ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")
  drawn <- levels(droplevels(factor(p$data[[var]])))
  stats::setNames(scale$map(drawn), drawn)
}
colour_legend <- function(p) {
  as.character(ggplot2::ggplot_build(p)$plot$scales$get_scales("colour")$get_breaks())
}
# The colours ggplot2's default discrete scale gives `levels`, in this
# order, in a figure that draws all of them.
default_colours <- function(levels) {
  probe <- ggplot2::ggplot(data.frame(g = factor(levels, levels = levels), y = 1),
                           ggplot2::aes(x = g, y = y, colour = g)) +
    ggplot2::geom_point()
  stats::setNames(ggplot2::ggplot_build(probe)$data[[1]]$colour, levels)
}
change_groups <- c("Pretested treatment", "Pretested control",
                   "Unpretested treatment", "Unpretested control")

test_that("plot_solomon_change() keeps a pretested group with no pretests, in its colour (W7)", {
  d <- solomon_example
  colours <- drawn_colours
  full <- plot_solomon_change(y_post, treat, pretested, y_pre, data = d)
  # Each group has the colour the default scale gives it in the design's
  # order, as before the fix.
  expect_identical(colours(full), default_colours(change_groups))
  d$y_pre[d$pretested == 1 & d$treat == 0] <- NA
  p <- plot_solomon_change(y_post, treat, pretested, y_pre, data = d)
  # The pretested control's posttest is drawn, from all its posttests.
  drawn <- p$data[p$data$group == "Pretested control", ]
  expect_identical(nrow(drawn), 1L)
  expect_identical(as.character(drawn$time), "Posttest")
  expect_equal(drawn$mean, mean(d$y_post[d$pretested == 1 & d$treat == 0]))
  expect_match(p$labels$caption, "Pretested control (n = 30) has no participant",
               fixed = TRUE)
  # Every group keeps the colour it has in the full figure.
  after <- colours(p)
  expect_identical(after, colours(full)[names(after)])
  # With no pretest at all, both pretested groups are drawn at posttest, and
  # the caption names them in the plural.
  d$y_pre <- NA_real_
  p <- plot_solomon_change(y_post, treat, pretested, y_pre, data = d)
  expect_match(gsub("\\s+", " ", p$labels$caption),
               paste("Pretested treatment (n = 30), Pretested control (n = 30) have no",
                     "participant with both scores and are drawn at posttest only."),
               fixed = TRUE)
  expect_identical(colours(p), colours(full))
  # A group with no participants at all leaves the others' colours as they
  # are, and is not in the legend.
  absent <- solomon_example[!(solomon_example$pretested == 0 & solomon_example$treat == 1), ]
  p <- plot_solomon_change(y_post, treat, pretested, y_pre, data = absent)
  after <- colours(p)
  expect_length(after, 3L)
  expect_identical(after, colours(full)[names(after)])
  expect_identical(colour_legend(p), names(after))
  # The colours follow options(ggplot2.discrete.colour), as the default
  # scale and plot_sensitization() do, and stay by name.
  okabe <- c("#000000", "#E69F00", "#56B4E9", "#009E73")
  withr::local_options(ggplot2.discrete.colour = okabe)
  expect_identical(colours(plot_solomon_change(y_post, treat, pretested, y_pre,
                                               data = solomon_example)),
                   stats::setNames(okabe, change_groups))
  after <- colours(plot_solomon_change(y_post, treat, pretested, y_pre, data = absent))
  expect_identical(after, stats::setNames(okabe, change_groups)[names(after)])
})

test_that("plot_solomon_change() keeps a pretested group with no pretests with several treatments (W7)", {
  d <- mai2020
  d$pre_behavior[d$condition == "GS" & d$pretested == 1] <- NA
  p <- plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
                           control = "Control", data = d)
  # The pretested GS group, left out before, is drawn at posttest from its
  # observed posttests.
  drawn <- p$data[p$data$group == "Pretested, GS", ]
  expect_identical(nrow(drawn), 1L)
  expect_identical(as.character(drawn$time), "Posttest")
  gs <- d$post_behavior[d$condition == "GS" & d$pretested == 1 & !is.na(d$post_behavior)]
  expect_identical(length(gs), 23L)
  expect_equal(drawn$mean, mean(gs))
  expect_equal(drawn$n, 23)
  expect_identical(as.character(drawn$condition), "GS")
  expect_match(p$labels$caption, "Pretested, GS (n = 23) has no participant",
               fixed = TRUE)
  # The other pretested groups keep their trajectories.
  traced <- p$data[p$data$time == "Pretest", ]
  expect_setequal(as.character(traced$group), c("Pretested, RP", "Pretested, Control"))
  # Each condition has the colour plot_sensitization() gives it, under
  # ggplot2's default scale and under options(ggplot2.discrete.colour).
  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                         control = "Control", data = mai2020)
  expect_identical(drawn_colours(p, "condition"),
                   drawn_colours(plot_sensitization(fit), "treatment"))
  withr::local_options(ggplot2.discrete.colour = c("#000000", "#E69F00", "#56B4E9"))
  p <- plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
                           control = "Control", data = d)
  expect_identical(drawn_colours(p, "condition"),
                   c(Control = "#000000", RP = "#E69F00", GS = "#56B4E9"))
  expect_identical(drawn_colours(p, "condition"),
                   drawn_colours(plot_sensitization(fit), "treatment"))
})

# ---- W8: vignette alt texts -------------------------------------------------

# The fig.alt of the chunk `label` in a vignette of the source package. The
# vignettes are not installed with the tests, so the test runs only from the
# source tree (devtools::test()).
vignette_alt <- function(file, label) {
  path <- testthat::test_path("..", "..", "vignettes", file)
  testthat::skip_if_not(file.exists(path), "the vignettes are not beside the tests")
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  header <- grep(paste0("^```\\{r ", label, "[ ,]"), lines, value = TRUE)
  expect_length(header, 1L)
  sub('.*fig\\.alt = "([^"]*)".*', "\\1", header)
}

test_that("the vignette alt texts describe what their figures draw (W8)", {
  # plot_sensitization() draws adjusted means; with `bounds` it reports the
  # equivalence test in the caption and draws no bounds.
  alt <- vignette_alt("getting-started.Rmd", "sensitization-plot")
  expect_match(alt, "^Model-adjusted posttest means")
  expect_match(alt, "the bounds are not drawn", fixed = TRUE)
  # Its numbers are those of the figure the chunk draws: the adjusted means
  # of each line, from control to treatment, and the equivalence test of
  # the caption.
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
  p <- plot_sensitization(fit, bounds = 5)
  ends <- function(pretested) {
    cells <- p$data[p$data$pretested == pretested, ]
    formatC(cells$estimate[order(cells$treat)], format = "f", digits = 1)
  }
  expect_match(alt, sprintf("The pretested line rises from %s to %s and the unpretested line from %s to %s.",
                            ends(1)[1], ends(1)[2], ends(0)[1], ends(0)[2]), fixed = TRUE)
  test <- regmatches(p$labels$caption,
                     regexec("bounds -([0-9.]+) to ([0-9.]+) \\(outcome units\\): ([a-z]+)",
                             p$labels$caption))[[1]]
  expect_length(test, 4L)
  expect_match(alt, sprintf("bounds of \u2212%s to %s, which is %s;", test[2], test[3], test[4]),
               fixed = TRUE)
  alt <- vignette_alt(file.path("articles", "teaching.Rmd"), "lesson2-plot")
  expect_match(alt, "^Model-adjusted posttest means")
  # The estimate is the effect among the pretested minus the effect among
  # the unpretested.
  expect_match(alt, paste("\u22120.61 (95% CI \u22121.08 to \u22120.15), the treatment effect among",
                          "pretested participants minus the treatment effect among unpretested",
                          "participants."), fixed = TRUE)
})

test_that("getting-started draws the power for sensitization, with the design planned above it (W4)", {
  path <- testthat::test_path("..", "..", "vignettes", "getting-started.Rmd")
  testthat::skip_if_not(file.exists(path), "the vignettes are not beside the tests")
  lines <- readLines(path, encoding = "UTF-8", warn = FALSE)
  run <- function(label) {
    start <- grep(paste0("^```\\{r ", label, "[,}]"), lines)
    expect_length(start, 1L)
    end <- min(grep("^```$", lines)[grep("^```$", lines) > start])
    eval(parse(text = lines[(start + 1L):(end - 1L)]), new.env(parent = environment(plan_solomon)))
  }
  plan <- run("plan-sensitization")
  expect_identical(plan$estimand, "Pretest x Treatment")
  p <- run("power-curves")
  # A panel of power, not of Type I error rates.
  expect_true("Pretest x Treatment" %in% levels(p$data$estimand))
  expect_identical(p$labels$y, "Power")
  expect_gt(max(p$data$power[p$data$estimand == "Pretest x Treatment"]), 0.80)
  points <- Filter(function(l) class(l$geom)[1] == "GeomPoint", p$layers)
  crosses <- points[[length(points)]]$data
  expect_identical(crosses$n[crosses$estimand == "Pretest x Treatment"], plan$n1)
})

test_that("the analysis figures of the vignettes use the alt text made from their numbers (U6)", {
  # plot_perm(), plot_tipping_point(), plot_classic_flow(), and
  # plot_power_solomon() write their alternative text from what they draw, so
  # a chunk that draws one passes it on, and no text can be out of date.
  root <- testthat::test_path("..", "..", "vignettes")
  testthat::skip_if_not(dir.exists(file.path(root, "articles")), "the vignettes are not beside the tests")
  draws <- "plot_(perm|tipping_point|classic_flow|power_solomon)\\("
  checked <- 0L
  for (file in list.files(root, "[.]Rmd$", recursive = TRUE, full.names = TRUE)) {
    lines <- readLines(file, encoding = "UTF-8", warn = FALSE)
    fence <- grep("^```", lines)
    for (start in grep("^```\\{r", lines)) {
      body <- lines[seq_len(min(fence[fence > start]) - 1L)][-seq_len(start)]
      if (!any(grepl(draws, body)) || grepl("eval = FALSE", lines[start], fixed = TRUE)) next
      checked <- checked + 1L
      figure <- sub(paste0("^([[:alnum:]_.]+) <- ", draws, ".*"), "\\1", grep(draws, body, value = TRUE)[1])
      expect_match(lines[start], sprintf("fig.alt = ggplot2::get_alt_text(%s)", figure), fixed = TRUE,
                   info = file)
      expect_true(figure %in% body, info = file)
    }
  }
  expect_gte(checked, 7L)
})

test_that("the study template passes on the alt text of its tipping-point figure (U6)", {
  # test-analysis-plan.R renders it as it stands, without missing posttests and
  # so without this figure. A few offsets and imputations are enough here.
  skip_on_cran()
  skip_if_not_installed("rmarkdown")
  skip_if_not(rmarkdown::pandoc_available())
  dir <- withr::local_tempdir()
  path <- file.path(dir, "study.Rmd")
  rmarkdown::draft(path, template = "solomon-study", package = "solomonR", edit = FALSE)
  lines <- readLines(path, encoding = "UTF-8")
  data <- grep("^d <- solomon_example", lines)
  call <- grep("groups = plan$settings$tipping_groups, seed = 1", lines, fixed = TRUE)
  expect_true(length(data) == 1L && length(call) == 1L)
  lines[data] <- "d <- solomon_example; d$y_post[c(3, 40, 75, 100)] <- NA"
  lines[call] <- sub("seed = 1", "deltas = c(-5, 5), m = 5, seed = 1", lines[call], fixed = TRUE)
  writeLines(enc2utf8(lines), path, useBytes = TRUE)
  out <- rmarkdown::render(path, quiet = TRUE, envir = new.env())
  html <- paste(readLines(out, warn = FALSE, encoding = "UTF-8"), collapse = " ")
  expect_match(html, "alt=\"Line plot of the pooled estimate of ATE (avg over pretest)", fixed = TRUE)
})
