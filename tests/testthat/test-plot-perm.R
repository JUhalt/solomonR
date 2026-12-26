# plot_perm() after issue #198: both tails filled with exactly the statistics
# the p-value counts (P2), the smallest attainable p-value of an exact
# enumeration (P3), infinite statistics drawn off the scale and the scale
# named on the axis (P4), and the text rules shared by the package's figures
# (U3, U6, U7). The seeds are 1980003 to 1980012, and 1980192.

perm_layer <- function(p, geom) {
  keep <- vapply(p$layers, function(l) class(l$geom)[1] == geom, logical(1))
  p$layers[keep]
}

perm_bars <- function(p) perm_layer(p, "GeomRect")[[1]]$data

perm_lines <- function(p) {
  layer <- perm_layer(p, "GeomVline")
  if (length(layer)) layer[[1]]$data$xintercept else numeric(0)
}

# A cluster-randomized study with 3 treated and 3 control clusters in each
# pretest condition: 20 allocations for a simple effect.
perm_cluster_fit <- function() {
  d <- withr::with_seed(1980009, {
    d <- data.frame(cl = rep(1:12, each = 6))
    d$treat <- rep(c(1, 0, 1, 0), each = 3)[d$cl]
    d$pre <- rep(c(1, 1, 0, 0), each = 3)[d$cl]
    d$x <- ifelse(d$pre == 1, stats::rnorm(72), NA)
    d$y <- stats::rnorm(12)[d$cl] + d$treat + ifelse(d$pre == 1, 0.5 * d$x, 0) + stats::rnorm(72)
    d
  })
  fit_solomon_glm(y, treat, pre, x, robust = "CR2", cluster = cl, data = d)
}

perm_binary_fit <- function(successes) {
  g <- rep(1:4, each = 10)
  y <- unlist(lapply(successes, function(k) rep(1:0, c(k, 10 - k))))
  suppressWarnings(fit_solomon_glm(y, c(1, 0, 1, 0)[g], c(1, 1, 0, 0)[g], family = stats::binomial()))
}

test_that("the filled bars of plot_perm() hold exactly the statistics the p-value counts (P2)", {
  skip_on_cran()
  fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  objects <- list(
    perm_solomon(fit, reps = 199, seed = 1980003, return_dist = TRUE),
    perm_solomon(fit, "Pretest x Treatment", reps = 199, seed = 1980004, statistic = "difference",
                 return_dist = TRUE),
    # Many tied statistics: a binary outcome, studentized and not.
    suppressWarnings(perm_solomon(perm_binary_fit(c(6, 4, 4, 0)), "Treatment | pretested", reps = 199,
                                  seed = 1980006, statistic = "difference", return_dist = TRUE)),
    suppressWarnings(perm_solomon(perm_binary_fit(c(6, 4, 5, 2)), "Treatment | unpretested", reps = 199,
                                  seed = 1980007, return_dist = TRUE)),
    perm_solomon(perm_cluster_fit(), "Treatment | unpretested", return_dist = TRUE)
  )
  for (perm in objects) {
    p <- plot_perm(perm)
    bars <- perm_bars(p)
    filled <- sum((bars$top - bars$bottom)[bars$counted])
    m <- sum((bars$top - bars$bottom))
    expect_identical(as.integer(m), length(perm$z_perm))
    p_drawn <- if (perm$exact) filled / m else (filled + 1) / (m + 1)
    expect_equal(p_drawn, perm$p_perm, tolerance = 1e-12)
    # Lines at plus and minus the observed statistic; every filled bar lies
    # beyond them, and every other bar between them.
    z0 <- abs(perm$z_obs)
    expect_equal(sort(perm_lines(p)), c(-z0, z0))
    slack <- 1e-9 * max(1, z0)
    expect_true(all(bars$left[bars$counted] >= z0 - slack | bars$right[bars$counted] <= -z0 + slack))
    expect_true(all(bars$left[!bars$counted] >= -z0 - slack & bars$right[!bars$counted] <= z0 + slack))
    expect_match(gsub("\n", " ", p$labels$caption), sprintf(
      if (perm$exact) "the %1$d of %2$d permuted .*; p = %1$d/%2$d[.]" else
        "the %1$d of %2$d permuted .*; p = \\(%1$d \\+ 1\\)/\\(%2$d \\+ 1\\)", as.integer(filled),
      as.integer(m)))
    expect_true(any(bars$counted) && any(!bars$counted))
  }
  # The bars that count are the dark ones, as the caption says.
  for (perm in objects[c(1, 4)]) {
    p <- plot_perm(perm)
    bars <- perm_bars(p)
    drawn <- ggplot2::ggplot_build(p)$data[[1]]
    expect_identical(nrow(drawn), nrow(bars))
    counted <- bars$counted[match(paste(drawn$xmin, drawn$ymin), paste(bars$left, bars$bottom))]
    light <- colSums(grDevices::col2rgb(drawn$fill) * c(0.299, 0.587, 0.114))
    expect_lt(max(light[counted]), min(light[!counted]) - 50)
    expect_match(p$labels$caption, "^Dark bars: ")
  }
  # A one-sided reading would count fewer: the negative tail is filled too.
  bars <- perm_bars(plot_perm(objects[[1]]))
  expect_true(any(bars$counted & bars$right < 0) && any(bars$counted & bars$left > 0))
})

test_that("plot_perm() splits a bar when the observed statistic is close to zero (P2)", {
  skip_on_cran()
  z <- withr::with_seed(1980010, stats::rnorm(400))
  obj <- structure(list(contrast = "Treatment | pretested", statistic = "studentized", z_obs = -0.03,
                        exact = FALSE, z_perm = z, tie_tolerance = 1e-10, tie_scale = 1),
                   class = "solomon_perm")
  bars <- perm_bars(plot_perm(obj))
  expect_identical(as.integer(sum((bars$top - bars$bottom)[bars$counted])), sum(abs(z) >= 0.03))
  middle <- bars[bars$left < 0 & bars$right > 0, ]
  expect_identical(nrow(middle), 2L)
  expect_identical(middle$top[!middle$counted], middle$bottom[middle$counted])
  expect_lt(length(unique(bars$left)), 60)
  # A statistic tied with the observed one within the window lies in the
  # filled bar, though it is a hair smaller.
  tied <- modifyList(obj, list(z_obs = 1, z_perm = c(1 - 5e-11, -1 + 5e-11, 0.5, -0.5, 2)))
  bars <- perm_bars(plot_perm(tied))
  expect_equal(sum((bars$top - bars$bottom)[bars$counted]), 3)
  expect_true(all(bars$left[bars$counted] >= 1 - 1e-9 | bars$right[bars$counted] <= -1 + 1e-9))
  expect_identical(sum(bars$counted), 3L)
  expect_equal(range(perm_lines(plot_perm(modifyList(obj, list(z_obs = 0))))), c(0, 0))
})

test_that("plot_perm() says so when no permuted statistic counts and no bar is dark (P2)", {
  skip_on_cran()
  obj <- structure(list(contrast = "Treatment | pretested", statistic = "studentized", z_obs = 9, exact = FALSE,
                        z_perm = withr::with_seed(1980010, stats::rnorm(1999)), tie_tolerance = 1e-10, tie_scale = 1),
                   class = "solomon_perm")
  p <- plot_perm(obj)
  expect_false(any(perm_bars(p)$counted))
  caption <- gsub("\n", " ", p$labels$caption)
  expect_match(caption, paste(
    "No bar is dark: none of the 1999 permuted statistics is at least as extreme as the observed one in either",
    "direction; p = (0 + 1)/(1999 + 1)."), fixed = TRUE)
  expect_no_match(caption, "Dark bars", fixed = TRUE)
  alt <- ggplot2::get_alt_text(p)
  expect_match(alt, paste("None of the permuted statistics is at least as extreme, so no bar is filled, and the",
                          "permutation p-value is less than .001."), fixed = TRUE)
  expect_no_match(alt, "is <", fixed = TRUE)
  # The same for an infinite observed statistic.
  p <- plot_perm(modifyList(obj, list(z_obs = Inf)))
  expect_match(gsub("\n", " ", p$labels$caption), paste(
    "so no line marks it. No bar is dark: none of the 1999 permuted statistics is infinite;",
    "p = (0 + 1)/(1999 + 1)."), fixed = TRUE)
  for (z_obs in c(9, Inf)) expect_figure_text_fits(plot_perm(modifyList(obj, list(z_obs = z_obs))), c(7, 4.5))
})

test_that("plot_perm() gives the smallest attainable p-value of an exact enumeration (P3)", {
  fit <- perm_cluster_fit()
  perm <- perm_solomon(fit, "Treatment | unpretested", return_dist = TRUE)
  expect_true(perm$exact)
  # 3 against 3 clusters: 20 allocations, and the most extreme one and its
  # mirror image are the smallest set.
  expect_equal(perm$min_p, 2 / 20)
  subtitle <- plot_perm(perm)$labels$subtitle
  expect_match(subtitle, "\nSmallest attainable p = .100", fixed = TRUE)
  # An object without min_p has it recounted.
  expect_identical(plot_perm(modifyList(perm, list(min_p = NULL)))$labels$subtitle, subtitle)
  expect_match(ggplot2::get_alt_text(plot_perm(perm)), "the smallest attainable p-value is .100.",
               fixed = TRUE)
  # Sampled permutations have no such value.
  sampled <- perm_solomon(with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre)),
                          reps = 19, seed = 1980011, return_dist = TRUE)
  expect_no_match(plot_perm(sampled)$labels$subtitle, "Smallest attainable", fixed = TRUE)
})

test_that("plot_perm() draws infinite statistics off the scale, with their number (P4)", {
  # An infinite observed statistic: no lines, and only the infinite
  # statistics are filled.
  perm <- suppressWarnings(perm_solomon(perm_binary_fit(c(6, 4, 4, 0)), "Treatment | unpretested",
                                        reps = 199, seed = 1980005, return_dist = TRUE))
  n_inf <- sum(is.infinite(perm$z_perm))
  expect_gt(n_inf, 0)
  p <- plot_perm(perm)
  bars <- perm_bars(p)
  label <- perm_layer(p, "GeomText")[[1]]$data
  expect_identical(label$label, sprintf("infinite (%d)", n_inf))
  expect_length(perm_lines(p), 0)
  expect_identical(as.integer(bars$top[bars$counted]), n_inf)
  expect_true(all(bars$left[bars$counted] > bars$right[!bars$counted]))
  expect_match(p$labels$subtitle, "Observed z infinite, permutation", fixed = TRUE)
  # A finite observed statistic: the infinite ones count too.
  perm <- suppressWarnings(perm_solomon(perm_binary_fit(c(3, 1, 2, 0)), "Treatment | pretested",
                                        reps = 199, seed = 1980008, return_dist = TRUE))
  n_inf <- sum(is.infinite(perm$z_perm))
  p <- plot_perm(perm)
  bars <- perm_bars(p)
  expect_identical(perm_layer(p, "GeomText")[[1]]$data$label, sprintf("infinite (%d)", n_inf))
  expect_equal((sum((bars$top - bars$bottom)[bars$counted]) + 1) / 200, perm$p_perm)
  # No tick of the axis lies beyond the finite statistics and the lines.
  breaks <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$breaks
  end <- max(bars$right[-nrow(bars)], perm_lines(p))
  expect_true(all(breaks[!is.na(breaks)] <= end))
  # Nothing but infinite statistics.
  only <- modifyList(perm, list(z_perm = rep(Inf, 5), z_obs = Inf, p_perm = 1))
  local_figure_device(7, 4.5)
  expect_no_warning(ggplot2::ggplotGrob(plot_perm(only)))
  expect_identical(perm_bars(plot_perm(only))$top, 5L)
})

test_that("contrasts in small outcome units keep their digits (P4)", {
  # In thousandths of the units, fixed decimals; in millionths, more than six
  # would be needed, and the contrasts are in scientific notation.
  for (units in c(1e3, 1e6)) {
    small <- solomon_example
    small[c("y_pre", "y_post")] <- small[c("y_pre", "y_post")] / units
    fit <- with(small, fit_solomon_glm(y_post, treat, pretested, y_pre))
    perm <- perm_solomon(fit, reps = 99, seed = 1980192, statistic = "difference", return_dist = TRUE)
    largest <- max(abs(c(perm$z_perm, perm$z_obs)))
    expect_lt(largest, 5 / units)
    p <- plot_perm(perm)
    given <- function(x) {
      gsub("-", "\u2212", if (units == 1e3) sprintf("%.*f", 2 - floor(log10(largest)), x) else sprintf("%.2e", x), fixed = TRUE)
    }
    expect_match(p$labels$subtitle, sprintf("Observed contrast = %s, ", given(perm$z_obs)), fixed = TRUE)
    alt <- ggplot2::get_alt_text(p)
    expect_match(alt, sprintf("from %s to %s.", given(min(perm$z_perm)), given(max(perm$z_perm))), fixed = TRUE)
    expect_match(alt, sprintf("mark the observed value, %s, and", given(perm$z_obs)), fixed = TRUE)
    expect_no_match(c(p$labels$subtitle, alt), "0[.]00[^0-9]")
  }
  # Two decimals at least, zero and infinity by name, and for a studentized
  # statistic two decimals always.
  expect_identical(.perm_number(c(-250, 3, Inf))(c(-250, 3, Inf)), c("\u2212250.00", "3.00", "infinite"))
  expect_identical(.perm_number(c(0, NA, Inf))(0), "0.00")
  expect_identical(.perm_number(c(3e-12, 0))(c(-3e-12, 0, Inf)), c("\u22123.00e\u221212", "0", "infinite"))
  tiny <- modifyList(perm, list(statistic = "studentized"))
  expect_match(plot_perm(tiny)$labels$subtitle, "Observed z = .?0[.]00, ")
})

test_that("the axis of plot_perm() names the statistic and its scale (P4)", {
  x_title <- function(perm) plot_perm(perm)$labels$x
  fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  perm <- perm_solomon(fit, reps = 19, seed = 1980011, return_dist = TRUE)
  expect_identical(perm$scale, "outcome units")
  expect_identical(x_title(perm), "Contrast divided by its standard error, under permutation")
  difference <- perm_solomon(fit, reps = 19, seed = 1980011, statistic = "difference", return_dist = TRUE)
  expect_identical(x_title(difference), "Contrast under permutation (outcome units)")
  logit <- suppressWarnings(perm_solomon(perm_binary_fit(c(6, 4, 5, 2)), reps = 19, seed = 1980012,
                                         statistic = "difference", return_dist = TRUE))
  expect_identical(logit$scale, "log odds ratio")
  expect_identical(x_title(logit), "Contrast under permutation (log odds ratio scale)")
  # The cluster path compares observed minus expected outcomes.
  expect_identical(perm_solomon(perm_cluster_fit())$scale, "outcome units")
  # An object saved before the scale was recorded.
  expect_identical(x_title(modifyList(difference, list(scale = NULL))),
                   "Contrast under permutation (scale of the fit)")
})

test_that("plot_perm() says when Pretest x Treatment is unadjusted for the pretest (#143)", {
  skip_on_cran()
  draw <- function(contrast, primary) {
    fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre,
                                                 sensitization_contrast = primary))
    plot_perm(perm_solomon(fit, contrast, reps = 99, seed = 1980012, return_dist = TRUE))
  }
  said <- function(p) {
    c(caption = grepl("The contrast is unadjusted for the pretest.", gsub("\n", " ", p$labels$caption), fixed = TRUE),
      alt = grepl("for Pretest x Treatment, unadjusted for the pretest, from", ggplot2::get_alt_text(p), fixed = TRUE))
  }
  unadjusted <- draw("Pretest x Treatment", "unadjusted")
  expect_true(all(said(unadjusted)))
  expect_figure_text_fits(unadjusted, c(7, 4.5))
  expect_false(any(said(draw("Pretest x Treatment", "adjusted"))))
  # Another contrast of the same fit comes from the model with the pretest.
  other <- draw("Treatment | pretested", "unadjusted")
  expect_no_match(c(other$labels$caption, ggplot2::get_alt_text(other)), "unadjusted")
})

test_that("the text of plot_perm() fits a 7-inch figure and its alt text gives the numbers (U3, U6, U7)", {
  skip_on_cran()
  fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  perm <- perm_solomon(fit, "Pretest x Treatment", reps = 199, seed = 1980004, return_dist = TRUE)
  infinite <- suppressWarnings(perm_solomon(perm_binary_fit(c(6, 4, 4, 0)), "Treatment | unpretested",
                                            reps = 199, seed = 1980005, return_dist = TRUE))
  exact <- perm_solomon(perm_cluster_fit(), "Treatment | unpretested", return_dist = TRUE)
  for (object in list(perm, infinite, exact)) {
    p <- plot_perm(object)
    for (size in list(c(7, 4.5), pkgdown_size)) expect_figure_text_fits(p, size)
    expect_identical(p$theme$plot.caption.position, "plot")
    expect_identical(p$theme$plot.title.position, "plot")
    alt <- ggplot2::get_alt_text(p)
    b <- sum(p$layers[[1]]$data[p$layers[[1]]$data$counted, "top"] -
               p$layers[[1]]$data[p$layers[[1]]$data$counted, "bottom"])
    expect_match(alt, sprintf("%d permuted studentized statistics", length(object$z_perm)), fixed = TRUE)
    expect_match(alt, sprintf("(%d) are at least as extreme", as.integer(b)), fixed = TRUE)
    expect_match(alt, sub("^p = ", "p-value is ", .apa_p(object$p_perm, md = FALSE)), fixed = TRUE)
    if (is.finite(object$z_obs)) {
      expect_match(alt, sub("-", "\u2212", sprintf("observed value, %.2f,", object$z_obs), fixed = TRUE),
                   fixed = TRUE)
    }
  }
  # A true minus sign in the subtitle, on the axis, and in the alt text.
  p <- plot_perm(perm)
  expect_lt(perm$z_obs, 0)
  expect_match(p$labels$subtitle, "Observed z = \u2212[0-9.]+, ")
  labels <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()
  expect_true(any(startsWith(labels[!is.na(labels)], "\u2212")))
  expect_no_match(c(p$labels$subtitle, labels[!is.na(labels)], ggplot2::get_alt_text(p)), "-[0-9.]")
})
