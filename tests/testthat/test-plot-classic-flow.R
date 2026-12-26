# The boxes of plot_classic_flow() are the data of its rectangles; its arrows
# are paths, one for each pair of tests, with the points of the path.
flow_layer <- function(p, geom) {
  i <- which(vapply(p$layers, function(l) class(l$geom)[1], character(1)) == geom)
  p$layers[[i[1]]]$data
}

flow_nodes <- function(p) flow_layer(p, "GeomRect")

flow_edges <- function(p) unique(flow_layer(p, "GeomPath")[, c("from", "to", "visited")])

flow_label <- function(p, node) {
  nodes <- flow_nodes(p)
  strsplit(nodes$label[nodes$node == node], "\n", fixed = TRUE)[[1]]
}

classic_example <- function(...) {
  with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre, ...))
}

# A fit whose path under `flow` ends at the test `last` (seeds 1980100 to
# 1980199).
classic_fit_ending <- function(last, flow, ..., delta = 3.5) {
  for (seed in 1980100:1980199) {
    d <- simulate_solomon(n = 25, delta = delta, rho = 0.7, sigma = 10, seed = seed)
    fit <- with(d, fit_solomon_classic(y_post, treat, pretested, y_pre, flow = flow, ...))
    if (identical(utils::tail(fit$path, 1L), last)) return(fit)
  }
  stop("No data set ends at Test ", last, ".")
}


test_that("the generic diagram shows the Tests A-I tree with its caution", {
  skip_on_cran()

  p <- plot_classic_flow()
  expect_s3_class(p, "ggplot")

  nodes <- flow_nodes(p)
  edges <- flow_edges(p)
  expect_setequal(nodes$node, c("A", "B", "C", "D", "S", "H", "I", "Stop"))
  expect_equal(nrow(edges), 9L)
  expect_false(any(nodes$visited))
  expect_false(any(edges$visited))
  expect_match(p$labels$caption, "Sawilowsky et al., 1994")
  expect_match(nodes$label[nodes$node == "I"], "Walton Braver & Braver \\(1988\\)")
})


test_that("the highlighted route follows the fitted path exactly", {

  fit <- classic_example()
  p <- plot_classic_flow(fit)
  nodes <- flow_nodes(p)
  edges <- flow_edges(p)

  expected_nodes <- ifelse(fit$path %in% c("E", "F", "G"), "S", fit$path)
  expect_setequal(nodes$node[nodes$visited], expected_nodes)

  visited_edges <- paste(edges$from[edges$visited], edges$to[edges$visited])
  expected_edges <- paste(utils::head(expected_nodes, -1), utils::tail(expected_nodes, -1))
  expect_setequal(visited_edges, expected_edges)

  expect_match(flow_label(p, "A")[3], .apa_p(fit$tests$A$result$p.value, md = FALSE), fixed = TRUE)
  expect_match(p$labels$subtitle, fit$path_string, fixed = TRUE)
  # The caption is wrapped to the width of the figure (#108).
  caption <- gsub("\n", " ", p$labels$caption, fixed = TRUE)
  expect_match(caption, fit$conclusion, fixed = TRUE)
  expect_match(caption, "Sawilowsky et al., 1994")
})


test_that("a significant interaction highlights Tests B and C", {

  d <- withr::with_seed(29, {
    n <- 40
    treat <- rep(c(1, 0, 1, 0), each = n)
    pretested <- rep(c(1, 1, 0, 0), each = n)
    x <- stats::rnorm(4 * n)
    y <- 1.2 * treat * pretested - 0.2 * treat + 0.5 * x + stats::rnorm(4 * n)
    data.frame(y_post = y, treat = treat, pretested = pretested,
               y_pre = ifelse(pretested == 1, x, NA))
  })
  fit <- with(d, fit_solomon_classic(y_post, treat, pretested, y_pre))
  expect_equal(fit$path, c("A", "B", "C"))

  p <- plot_classic_flow(fit)
  nodes <- flow_nodes(p)
  edges <- flow_edges(p)
  expect_setequal(nodes$node[nodes$visited], c("A", "B", "C"))
  expect_setequal(paste(edges$from[edges$visited], edges$to[edges$visited]), c("A B", "A C"))
  # Side by side, in one row under Test A (F2 of #198).
  b <- nodes[nodes$node == "B", ]
  c <- nodes[nodes$node == "C", ]
  a <- nodes[nodes$node == "A", ]
  expect_identical(b$y, c$y)
  expect_lt(b$right, c$left)
  expect_lt(b$top, a$bottom)
})


test_that("the exits of each version follow its source (F2)", {

  exits <- function(p) {
    edges <- flow_edges(p)
    edges$from[edges$to == "Stop"]
  }
  # Walton Braver and Braver (1988, Figure 1, p. 152), the 1995 revision
  # without Test D, and Braver and Walton Braver (1990, p. 322).
  expect_identical(exits(plot_classic_flow()), c("D", "S", "H"))
  expect_identical(exits(plot_classic_flow(flow = "1995")), c("S", "H"))
  expect_identical(exits(plot_classic_flow(flow = "1990")), "D")

  # The exits agree with the rule fit_solomon_classic() follows: with only
  # the test significant, the path ends there.
  letters <- c("A", "B", "C", "D", "S", "H", "I")
  for (flow in c("1988", "1990", "1995")) {
    ends <- vapply(setdiff(c("D", "S", "H"), if (flow == "1995") "D"), function(node) {
      p <- stats::setNames(ifelse(letters == node, 0.001, 0.5), letters)
      path <- .classic_path(p, 0.05, flow, "E", TRUE)$path
      identical(utils::tail(path, 1L), if (node == "S") "E" else node)
    }, logical(1))
    expect_setequal(exits(plot_classic_flow(flow = flow)), names(ends)[ends])
  }
})


test_that("a path that ends at a significant test reaches Stop, and no other does (F2)", {
  skip_on_cran()

  cases <- list(
    list(classic_fit_ending("D", "1988", delta = 8), TRUE), list(classic_fit_ending("E", "1988"), TRUE),
    list(classic_fit_ending("H", "1988"), TRUE), list(classic_fit_ending("I", "1988"), FALSE),
    list(classic_fit_ending("D", "1990", delta = 8), TRUE), list(classic_fit_ending("I", "1990"), FALSE),
    list(classic_fit_ending("G", "1995", pretested_test = "repeated"), TRUE),
    list(classic_fit_ending("H", "1995"), TRUE), list(classic_fit_ending("C", "1988"), FALSE),
    # The path ends at a nonsignificant Test H when Test I is not requested.
    list(classic_example(stouffer = FALSE), FALSE)
  )
  for (case in cases) {
    p <- plot_classic_flow(case[[1]])
    nodes <- flow_nodes(p)
    edges <- flow_edges(p)
    last <- utils::tail(case[[1]]$path, 1L)
    if (last %in% c("E", "F", "G")) last <- "S"
    expect_identical(nodes$visited[nodes$node == "Stop"], case[[2]])
    expect_identical(edges$from[edges$to == "Stop" & edges$visited], if (case[[2]]) last else character(0))
  }
})


test_that("each box names its estimand, and a visited one its statistic, df, and p (F3)", {

  # In the terms of the package's contrasts.
  p <- plot_classic_flow()
  estimands <- vapply(c("A", "B", "C", "D", "S", "H"), function(node) flow_label(p, node)[2], character(1))
  expect_identical(unname(estimands), c(
    "Pretest x Treatment", "Treatment | pretested", "Treatment | unpretested", "ATE (avg over pretest)",
    "Treatment | pretested", "Treatment | unpretested"
  ))
  expect_true(all(estimands %in% .solomon_contrast_order))
  # The generic diagram has no statistics.
  expect_true(all(lengths(strsplit(flow_nodes(p)$label, "\n", fixed = TRUE)) == 2L))

  # The statistics are those print() gives.
  fit <- classic_example(flow = "1990")
  p <- plot_classic_flow(fit)
  printed <- capture.output(print(fit))
  for (letter in c("A", "D", "E")) {
    r <- fit$tests[[letter]]$result
    line <- flow_label(p, if (letter == "E") "S" else letter)[3]
    expect_identical(line, sprintf("F(1, %.0f) = %.2f, %s", r$df, r$F, .apa_p(r$p.value, md = FALSE)))
    expect_true(any(grepl(sub(", p.*", "", line), printed, fixed = TRUE)))
  }
  h <- fit$tests$H$result
  expect_identical(flow_label(p, "H")[3], sprintf("t(%.0f) = %.2f, %s", h$df, h$statistic, .apa_p(h$p.value, md = FALSE)))
  i <- fit$tests$I$result
  expect_identical(flow_label(p, "I")[3], sprintf("z = %.2f, %s", i$z, .apa_p(i$p.value, md = FALSE)))
  # A test the path did not visit has none.
  expect_length(flow_label(p, "B"), 2L)
  # With the outcome reversed, the t of Test H has the other sign.
  expect_gt(h$statistic, 0)
  turned <- with(solomon_example, fit_solomon_classic(-y_post, treat, pretested, -y_pre, flow = "1990"))
  expect_equal(turned$tests$H$result$statistic, -h$statistic)
  expect_identical(flow_label(plot_classic_flow(turned), "H")[3],
                   sprintf("t(%.0f) = \u2212%.2f, %s", h$df, h$statistic, .apa_p(h$p.value, md = FALSE)))

  # The selected pretested-groups test is named.
  gain <- plot_classic_flow(classic_example(pretested_test = "gain"))
  expect_match(flow_label(gain, "S")[1], "^Test F: gain scores$")
  expect_match(flow_label(plot_classic_flow(), "S")[1], "^Test E / F / G$")
})


test_that("each box gives the level of its test under an alpha allocation (F1)", {

  # Sawilowsky (1996, Table 4); Tests B and C keep .05.
  expected <- list(
    method1_conservative = c(A = ".02", S = ".02", H = ".02", I = ".02"),
    method1_liberal = c(A = ".0275", S = ".0275", H = ".0275", I = ".0275"),
    method2_conservative = c(A = ".05", S = ".005", H = ".005", I = ".005"),
    method2_liberal = c(A = ".05", S = ".02", H = ".02", I = ".02")
  )
  for (allocation in names(expected)) {
    p <- plot_classic_flow(classic_example(flow = "1995", alpha_allocation = allocation))
    levels <- c(expected[[allocation]], B = ".05", C = ".05")
    for (node in names(levels)) {
      expect_match(flow_label(p, node)[1], sprintf(" (alpha = %s)", levels[[node]]), fixed = TRUE)
    }
    # The subtitle names the allocation in words.
    expect_match(p$labels$subtitle, sprintf(
      "(alpha allocation: Method %s, %s limit; Sawilowsky, 1996, Table 4)",
      substr(allocation, 7, 7), sub(".*_", "", allocation)), fixed = TRUE)
    expect_no_match(p$labels$subtitle, allocation, fixed = TRUE)
  }
  # Without an allocation the level of every test is in the subtitle.
  p <- plot_classic_flow(classic_example())
  expect_false(any(grepl("alpha", flow_nodes(p)$label, fixed = TRUE)))
  expect_match(p$labels$subtitle, "(alpha = .05)", fixed = TRUE)
})


test_that("the caption gives the experiment-wise error rate of the sequence drawn (F2)", {

  rate <- function(p) sub(".*the rate was ([.0-9]+)[.]$", "\\1", gsub("\n", " ", p$labels$caption))
  expect_identical(rate(plot_classic_flow()), ".137")
  expect_identical(rate(plot_classic_flow(classic_example())), ".137")
  expect_identical(rate(plot_classic_flow(flow = "1990")), ".137")
  expect_identical(rate(plot_classic_flow(flow = "1995")), ".135")
  allocations <- c(method1_conservative = ".058", method1_liberal = ".079",
                   method2_conservative = ".056", method2_liberal = ".081")
  for (allocation in names(allocations)) {
    p <- plot_classic_flow(classic_example(flow = "1995", alpha_allocation = allocation))
    expect_identical(rate(p), allocations[[allocation]])
  }
})


test_that("the error rates are those of the published replication (F2)", {

  file <- testthat::test_path("..", "..", "vignettes", "articles", "classic-validation", "performance.csv")
  skip_if_not(file.exists(file), "The articles are not in the built package.")
  d <- utils::read.csv(file, colClasses = c(flow = "character"))
  d <- d[d$condition == 1 & d$criterion == "two_tailed" & d$measure == "any", ]
  key <- ifelse(d$allocation == "none", d$flow, d$allocation)
  expect_setequal(key, names(.classic_replicated_error))
  expect_equal(d$rate, unname(.classic_replicated_error[key]))
  expect_true(all(d$replications == 20000))
})


test_that("the error rates are found again from the sequences themselves (F2)", {

  # Sufficient statistics of normal data without effects, 30 per group, an
  # uncorrelated pretest: the cell means, the sums of squares and products
  # within the pretested and the unpretested groups, and the difference of
  # the pretest means. The statistics are those of fit_solomon_classic().
  n <- 30
  reps <- 1e5
  p <- withr::with_seed(1980016, {
    means <- matrix(stats::rnorm(4 * reps, 0, 1 / sqrt(n)), reps)
    sxx <- stats::rchisq(reps, 2 * n - 2)
    shared <- stats::rnorm(reps)
    sxy <- shared * sqrt(sxx)
    syy <- shared^2 + stats::rchisq(reps, 2 * n - 3)
    s_un <- stats::rchisq(reps, 2 * n - 2)
    dx <- stats::rnorm(reps, 0, sqrt(2 / n))
    pre <- means[, 1] - means[, 2]
    un <- means[, 3] - means[, 4]
    mse <- (syy + s_un) / (4 * n - 4)
    t_a <- (pre - un) / sqrt(4 * mse / n)
    t_d <- (pre + un) / 2 / sqrt(mse / n)
    t_e <- (pre - sxy / sxx * dx) /
      sqrt((syy - sxy^2 / sxx) / (2 * n - 3) * (2 / n + dx^2 / sxx))
    t_h <- un / sqrt(s_un / (n - 1) / n)
    z <- (stats::qnorm(stats::pt(t_e, 2 * n - 3)) + stats::qnorm(stats::pt(t_h, 2 * n - 2))) / sqrt(2)
    cbind(A = 2 * stats::pt(-abs(t_a), 4 * n - 4), D = 2 * stats::pt(-abs(t_d), 4 * n - 4),
          S = 2 * stats::pt(-abs(t_e), 2 * n - 3), H = 2 * stats::pt(-abs(t_h), 2 * n - 2),
          I = 2 * stats::pnorm(-abs(z)))
  })
  for (key in names(.classic_replicated_error)) {
    allocated <- startsWith(key, "method")
    alpha <- .classic_alpha_levels(0.05, if (allocated) key else "none")
    tests <- if (allocated || key == "1995") c("A", "S", "H", "I") else c("A", "D", "S", "H", "I")
    # The first significant test ends the 1988 and 1995 sequences, and any
    # significant one is an error in the 1990 amendment: the same event.
    rate <- mean(rowSums(sweep(p[, tests], 2, alpha[tests], "<")) > 0)
    stored <- .classic_replicated_error[[key]]
    expect_lt(abs(rate - stored), 4 * sqrt(stored * (1 - stored) * (1 / reps + 1 / 20000)))
  }
})


test_that("the caption of a 1990 flow gives p-values as the boxes do (F3)", {

  fit <- classic_example(flow = "1990")
  said <- vapply(c("E", "H", "I"), function(letter) .apa_p(fit$tests[[letter]]$result$p.value, md = FALSE), character(1))
  expect_match(fit$conclusion, "Test E p = 0.", fixed = TRUE)
  p <- plot_classic_flow(fit)
  for (text in list(gsub("\n", " ", p$labels$caption), ggplot2::get_alt_text(p))) {
    expect_match(text, sprintf("(Test E %s, Test H %s, Test I %s)", said[1], said[2], said[3]), fixed = TRUE)
    expect_no_match(text, "p = 0", fixed = TRUE)
  }
  # Below .001, which the returned text can write as "p = 0.000".
  fit$tests$H$result$p.value <- 0.0002
  fit$conclusion <- "(Test E p = 0.500, Test H p = 0.000, Test I p = 0.600)."
  expect_match(.classic_flow_conclusion(fit), "Test H p < .001,", fixed = TRUE)
})


test_that("the alt text of the flow gives the version, the numbers, and the conclusion (U6)", {

  expect_match(ggplot2::get_alt_text(plot_classic_flow(flow = "1995")),
               "1995 version.*A significant Test E or H ends the sequence with an effect detected[.]$")
  expect_match(ggplot2::get_alt_text(plot_classic_flow(flow = "1990")), "are always run", fixed = TRUE)
  for (flow in c("1988", "1990", "1995")) {
    fit <- classic_example(flow = flow)
    alt <- ggplot2::get_alt_text(plot_classic_flow(fit))
    expect_match(alt, paste(flow, "version"), fixed = TRUE)
    expect_match(alt, .classic_flow_conclusion(fit), fixed = TRUE)
    for (letter in fit$path) {
      result <- fit$tests[[letter]]$result
      expect_match(alt, sprintf("Test %s: ", letter), fixed = TRUE)
      expect_match(alt, .apa_p(result$p.value, md = FALSE), fixed = TRUE)
    }
  }
})


test_that("only classic fits are accepted", {

  glm <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  expect_error(plot_classic_flow(glm), "fit_solomon_classic")
})
