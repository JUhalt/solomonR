# plot_tipping_point() after issue #198: the line where a confidence limit
# reaches 0 (T1), the offsets in standard deviations, the MAR marker, the
# scale, and the missing shares (T2), the caution on m and the seed (T3), the
# wrapped axis title (T4), and the text rules shared by the package's figures
# (U3, U5, U6, U7).

tipping_data <- function() {
  d <- solomon_example
  gone <- withr::with_seed(82, sample(nrow(d), 20))
  d$y_post[gone] <- NA
  d
}

tipping_fit <- function(..., m = 10, seed = 1, data = tipping_data()) {
  tipping_point_solomon(y_post, treat, pretested, y_pre, ..., m = m, seed = seed, data = data)
}

tipping_lines <- function(p, linetype) {
  x <- unlist(lapply(p$layers, function(l) {
    if (class(l$geom)[1] == "GeomVline" && identical(l$aes_params$linetype, linetype)) l$data$xintercept
  }))
  if (is.null(x)) numeric(0) else unname(x)
}

test_that("the dashed line stands where a confidence limit reaches 0, between the offsets tried (T1)", {
  skip_on_cran()
  tp <- tipping_fit(groups = "treatment", deltas = seq(-10, 10, by = 2.5))
  # The first offset tried with another conclusion is 5; the lower limit
  # passes 0 between 2.5 and 5.
  expect_identical(tp$tipping[["positive"]], 5)
  expect_true(is.na(tp$tipping[["negative"]]))
  x <- tipping_lines(plot_tipping_point(tp), "dashed")
  expect_length(x, 1L)
  expect_true(x > 2.5 && x < 5)
  r <- tp$results
  low <- r$conf.low[match(c(2.5, 5), r$delta)]
  expect_equal(x, 2.5 + 2.5 * -low[1] / diff(low), tolerance = 1e-10)
  # Refitted at that offset, the p-value is alpha but for the curvature of
  # the limit: the line marks the change itself, not the next offset tried.
  at <- tipping_fit(groups = "treatment", deltas = x)$results
  expect_equal(at$p.value[at$delta == x], 0.05, tolerance = 0.01)
  # The object and its printed line still give the offset tried.
  expect_output(print(tp), "The conclusion changes at an offset of 5 (0.54 SD).", fixed = TRUE)
  caption <- gsub("\n", " ", plot_tipping_point(tp)$labels$caption)
  expect_match(caption, sprintf(paste0(
    "Dashed line: a confidence limit reaches 0, and the conclusion changes, at about %s (%s SD; ",
    "between 2.5 and 5, the offsets tried), by linear interpolation."),
    format(signif(x, 3)), sprintf("%.2f", x / tp$sd)), fixed = TRUE)
})

test_that("the crossing is the right limit in both directions and for estimates of both signs (T1)", {
  # Almost half of the posttests missing, so that offsets in one group can
  # change the conclusion in both directions.
  d <- solomon_example
  d$y_post[withr::with_seed(1980015, sample(nrow(d), 48))] <- NA
  tp <- tipping_fit(contrast = "Treatment | pretested", groups = 1, deltas = seq(-80, 80, by = 10), data = d)
  crossings <- .tipping_crossings(tp)
  expect_identical(crossings$after, unname(tp$tipping))
  expect_identical(crossings$limit, c("conf.high", "conf.low"))
  expect_true(all(crossings$crossing > pmin(crossings$before, crossings$after) &
                    crossings$crossing < pmax(crossings$before, crossings$after)))
  expect_equal(tipping_lines(plot_tipping_point(tp), "dashed"), crossings$crossing)
  expect_match(plot_tipping_point(tp)$labels$caption, "^Dashed lines: ")
  # A significant result under MAR: the limit that leaves the significant
  # side is the one followed.
  strong <- modifyList(tipping_data(), list(y_post = tipping_data()$y_post - 12 * solomon_example$treat))
  tp <- tipping_fit(groups = "treatment", deltas = seq(0, 60, by = 10), data = strong)
  expect_true(tp$results$significant[1])
  expect_lt(tp$results$estimate[1], 0)
  expect_identical(.tipping_crossings(tp)$limit, "conf.high")
  # The conclusion does not change: no dashed line.
  none <- tipping_fit(contrast = "Pretest x Treatment")
  expect_true(all(is.na(none$tipping)))
  expect_identical(nrow(.tipping_crossings(none)), 0L)
  expect_length(tipping_lines(plot_tipping_point(none), "dashed"), 0L)
  expect_match(plot_tipping_point(none)$labels$caption, "^The conclusion is the same at every offset tried, from ")
})

test_that("an estimate significant on both sides of 0 is a change of the conclusion (T1)", {
  skip_on_cran()
  # The treatment effect is significant under MAR and, with offsets two
  # standard deviations apart, significant with the opposite sign at the next
  # one: no offset tried is nonsignificant.
  d <- simulate_solomon(n = 100, delta = 3.5, rho = 0.5, sigma = 10, mean = 50, seed = 1980150)
  d$y_post[withr::with_seed(1980150, stats::runif(nrow(d))) < 0.4] <- NA
  turned <- function(...) tipping_fit(..., deltas = c(-20, 0, 20), seed = 3)
  mirrored <- d
  mirrored[c("y_pre", "y_post")] <- 100 - d[c("y_pre", "y_post")]
  cases <- list(
    list(tp = turned(groups = "treatment", data = d), side = "negative", limits = c("conf.low", "conf.high")),
    list(tp = turned(groups = "treatment", data = mirrored), side = "positive", limits = c("conf.high", "conf.low"))
  )
  for (case in cases) {
    tp <- case$tp
    r <- tp$results
    at <- if (case$side == "negative") -20 else 20
    expect_true(all(r$significant))
    expect_identical(sign(r$estimate[r$delta == at]), -sign(r$estimate[r$delta == 0]))
    expect_identical(tp$tipping[[case$side]], at)
    expect_true(is.na(tp$tipping[[setdiff(c("negative", "positive"), case$side)]]))
    # Both limits reach 0 on the way, first the one nearer to 0 under MAR.
    crossings <- .tipping_crossings(tp)
    expect_identical(crossings$limit, case$limits)
    expect_true(all(crossings$reversed) && all(diff(abs(crossings$crossing)) > 0))
    p <- plot_tipping_point(tp)
    expect_equal(tipping_lines(p, "dashed"), crossings$crossing)
    exact <- tipping_fit(groups = "treatment", deltas = crossings$crossing, seed = 3,
                         data = if (case$side == "negative") d else mirrored)$results
    for (i in 1:2) expect_lt(abs(exact[[crossings$limit[i]]][exact$delta == crossings$crossing[i]]), 0.25)
    # The figure, its alt text, the printout, and the report say so.
    caption <- gsub("\n", " ", p$labels$caption)
    signed <- sub("-", "\u2212", at)
    expect_match(caption, sprintf(
      "The conclusion reverses between 0 and %s: significant at both, with opposite signs.", signed), fixed = TRUE)
    expect_match(caption, sprintf("both between 0 and %s, the offsets tried", signed), fixed = TRUE)
    expect_no_match(caption, "The conclusion is the same", fixed = TRUE)
    alt <- ggplot2::get_alt_text(p)
    expect_match(alt, sprintf("At offsets of 0 and %s it is significant at the .05 level with opposite signs;",
                              signed), fixed = TRUE)
    expect_no_match(alt, "at every offset tried", fixed = TRUE)
    expect_output(print(tp), sprintf("The conclusion reverses at an offset of %d (%.2f SD)", at, at / tp$sd),
                  fixed = TRUE)
    said <- paste(report_solomon(tp)$results, collapse = " ")
    expect_match(said, "It was statistically significant at alpha = .05 with the opposite sign at an offset of ",
                 fixed = TRUE)
    expect_match(said, sprintf("did not change for any %s offset", setdiff(c("negative", "positive"), case$side)),
                 fixed = TRUE)
    for (size in list(c(7, 4.5), pkgdown_size)) expect_figure_text_fits(p, size)
    # An object whose `tipping` was found from the significance alone.
    old <- tp
    old$tipping[] <- NA_real_
    expect_identical(plot_tipping_point(old)$labels$caption, p$labels$caption)
  }
})

test_that("the estimates are linear in the offset, the confidence limits are not (T1)", {
  tp <- tipping_fit(groups = "treatment", deltas = seq(-30, 30, by = 5))
  r <- tp$results
  off_line <- function(y) max(abs(stats::resid(stats::lm(y ~ r$delta))))
  expect_lt(off_line(r$estimate), 1e-10)
  expect_gt(off_line(r$conf.low), 1e-2)
  # The between-imputation variance does not depend on the offset, and the
  # within-imputation variance is quadratic in it.
  d <- tipping_data()
  fits <- lapply(c(-10, 0, 5, 20), function(x) {
    fit_solomon_mi(y_post, treat, pretested, y_pre, delta = x * c(1, 0, 1, 0), m = 10, seed = 1, data = d)
  })
  between <- vapply(fits, function(f) stats::var(f$estimates[, 1]), numeric(1))
  expect_equal(between, rep(between[1], 4))
  within <- vapply(fits, function(f) mean(f$std_errors[, 1]^2), numeric(1))
  x <- c(-10, 0, 5, 20)
  expect_lt(max(abs(stats::resid(stats::lm(within ~ x + I(x^2))))), 1e-10)
  expect_gt(max(abs(stats::resid(stats::lm(within ~ x)))), 1e-4)
})

test_that("the tipping figure names its scales, the MAR offset, and the missing shares (T2, T3, U5)", {
  skip_on_cran()
  tp <- tipping_fit(groups = "treatment", deltas = seq(-10, 10, by = 2.5))
  p <- plot_tipping_point(tp)
  # A second axis in standard deviations: 1 SD on it stands at sd on the
  # first (to the thousandth of the axis ggplot2 places its breaks at).
  params <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  second <- params$x.sec
  sds <- as.numeric(sub("\u2212", "-", second$get_labels(), fixed = TRUE))
  expect_gt(length(sds), 2L)
  expect_equal(second$break_positions(), (sds * tp$sd - params$x.range[1]) / diff(params$x.range),
               tolerance = 5e-3)
  expect_identical(tipping_lines(p, "dotted"), 0)
  labels <- unlist(lapply(p$layers, function(l) l$aes_params$label))
  expect_true("MAR" %in% labels)
  expect_identical(p$labels$y, "Pooled estimate (posttest units)")
  expect_identical(p$labels$title, "Tipping-point analysis: ATE (avg over pretest)")
  expect_identical(p$labels$subtitle, "Pooled (Rubin) 95% confidence intervals; m = 10 imputations per offset")
  caption <- gsub("\n", " ", p$labels$caption)
  missing <- tp$missing
  for (i in 1:4) {
    expect_match(caption, sprintf("%s %d of %d (%.0f%%)", missing$group[i], missing$missing[i], missing$n[i],
                                  100 * missing$missing[i] / missing$n[i]), fixed = TRUE)
  }
  # The label is spelled out.
  expect_match(caption, "Dotted line: offset 0, which assumes that posttests are missing at random (MAR).", fixed = TRUE)
  expect_match(caption, paste("Near a boundary, the conclusion can depend on the seed at small m:",
                              "raise m or compare seeds."), fixed = TRUE)
})

# A tipping-point analysis with a given line of estimates and a constant
# half-width of the intervals, in place of the results of `tp`.
tipping_line <- function(tp, deltas, at0, slope, half) {
  estimate <- at0 + slope * deltas
  tp$results <- data.frame(
    delta = deltas, delta_sd = deltas / tp$sd, estimate = estimate, conf.low = estimate - half,
    conf.high = estimate + half, p.value = ifelse(abs(estimate) > half, 0.01, 0.2), significant = abs(estimate) > half
  )
  tp
}

# The label "MAR" of a figure drawn at `size`, in inches from the left of the
# panel, for a wider font too; NULL if the figure has none.
mar_label <- function(p, size) {
  local_figure_device(size[1], size[2])
  geometry <- figure_geometry(ggplot2::ggplotGrob(p), size[1], size[2])
  mar <- Filter(function(l) identical(l$aes_params$label, "MAR"), p$layers)
  range <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x.range
  at <- function(x) (x - range[1]) / diff(range) * geometry$panel_width
  out <- list(lines = at(tipping_lines(p, "dashed")), width = geometry$panel_width)
  if (length(mar)) {
    wide <- text_extent("MAR", mar[[1]]$aes_params$size * ggplot2::.pt)[1, ] * font_allowance
    out$left <- at(0) - mar[[1]]$aes_params$hjust * wide
    out$right <- out$left + wide
  }
  out
}

test_that("no dashed line runs through the label of offset 0 (T1, T2)", {
  skip_on_cran()
  tp <- tipping_fit(groups = "treatment", deltas = c(-10, 10))
  deltas <- seq(-10, 10, by = 1)
  # The lower limit reaches 0 at (half - at0) / slope: just right of 0, just
  # left of it, farther off, and just right of 0 with offsets in one direction
  # only or more of them on that side.
  cases <- list(
    list(tp = tipping_line(tp, deltas, 3.4, 0.25, 3.5), at = 0.4, side = "left"),
    list(tp = tipping_line(tp, deltas, 3.4, -0.25, 3.5), at = -0.4, side = "right"),
    list(tp = tipping_line(tp, deltas, 3.4, 0.25, 3.85), at = 1.8, side = "left"),
    list(tp = tipping_line(tp, deltas, 3.4, 0.25, 4), at = 2.4, side = "right"),
    list(tp = tipping_line(tp, 0:10, 3.4, 0.25, 3.5), at = 0.4, side = "left"),
    list(tp = tipping_line(tp, -10:0, 3.4, -0.25, 3.5), at = -0.4, side = "right"),
    list(tp = tipping_line(tp, -2:10, 3.4, 0.25, 3.5), at = 0.4, side = "left"),
    # Room on both sides: the one with more offsets, so that the panel is not
    # widened for the label.
    list(tp = tipping_line(tp, 0:10, 3.4, 0.25, 5), at = 6.4, side = "right"),
    list(tp = tipping_line(tp, -10:0, 3.4, -0.25, 5), at = -6.4, side = "left")
  )
  for (case in cases) {
    p <- plot_tipping_point(case$tp)
    expect_equal(tipping_lines(p, "dashed"), case$at)
    for (size in list(c(7, 4.5), pkgdown_size)) {
      label <- mar_label(p, size)
      expect_gt(label$left, 0)
      expect_lt(label$right, label$width)
      expect_true(all(label$lines < label$left - 0.02 | label$lines > label$right + 0.02))
    }
    hjust <- Filter(function(l) identical(l$aes_params$label, "MAR"), p$layers)[[1]]$aes_params$hjust
    expect_identical(if (hjust < 0) "right" else "left", case$side)
  }
  # Lines close to 0 on both sides leave no room; the caption names the line.
  both <- tipping_line(tp, deltas, 0, 4, 2)
  p <- plot_tipping_point(both)
  expect_equal(tipping_lines(p, "dashed"), c(-0.5, 0.5))
  expect_null(mar_label(p, c(7, 4.5))$left)
  expect_match(gsub("\n", " ", p$labels$caption), "Dotted line: offset 0, ", fixed = TRUE)
})

test_that("the text of the tipping figure fits, and its alt text gives the numbers (T4, U3, U6, U7)", {
  skip_on_cran()
  figures <- list(
    tipping_fit(groups = "treatment", deltas = seq(-10, 10, by = 2.5)),
    tipping_fit(contrast = "Pretest x Treatment", deltas = seq(-90, 90, by = 30)),
    tipping_fit(contrast = "Treatment | unpretested", groups = c(1, 2, 4), alpha = 0.01, m = 100,
                deltas = c(-8, 8)),
    tipping_fit(contrast = "Treatment | pretested", groups = 1, deltas = seq(-90, 90, by = 10)),
    # Offsets in one direction only, or almost only.
    tipping_fit(groups = "treatment", deltas = seq(-20, 0, by = 5)),
    tipping_fit(groups = "treatment", deltas = c(-20, -10, 0.5)),
    tipping_fit(groups = "treatment", deltas = seq(0, 20, by = 5))
  )
  for (tp in figures) {
    p <- plot_tipping_point(tp)
    # No parenthesis is broken over two lines.
    rows <- strsplit(p$labels$caption, "\n")[[1]]
    expect_identical(lengths(regmatches(rows, gregexpr("(", rows, fixed = TRUE))),
                     lengths(regmatches(rows, gregexpr(")", rows, fixed = TRUE))))
    expect_no_match(p$labels$caption, "\u00a0", fixed = TRUE)
    for (size in list(c(7, 4.5), pkgdown_size)) {
      expect_figure_text_fits(p, size)
      # The titles of the axes fit the figure around the panel.
      local({
        local_figure_device(size[1], size[2])
        g <- ggplot2::ggplotGrob(p)
        geometry <- figure_geometry(g, size[1], size[2])
        # The text itself is measured: the grob of an axis title reports no
        # width, because the title takes the width of the panel.
        for (name in c("xlab-b", "xlab-t")) {
          title <- drawn_text(g$grobs[[which(g$layout$name == name)]])$label
          expect_length(title, 1L)
          half <- max(text_extent(title, 12)[1, ]) * font_allowance / 2
          expect_gt(half, 1)
          centre <- geometry$panel_left + geometry$panel_width / 2
          expect_gt(centre - half, 0)
          expect_lt(centre + half, size[1])
        }
      })
      # "MAR" stands inside the panel, whichever side of the line it is on, and
      # no dashed line runs through it.
      label <- mar_label(p, size)
      expect_gt(label$left, 0)
      expect_lt(label$right, label$width)
      expect_false(any(label$lines > label$left & label$lines < label$right))
    }
    alt <- ggplot2::get_alt_text(p)
    r <- tp$results
    # The estimates lie on a line, so the first, the one under MAR, and the
    # last give them all.
    for (x in c(r$estimate[1], r$estimate[r$delta == 0], r$estimate[nrow(r)],
                r$conf.low[r$delta == 0], r$conf.high[r$delta == 0])) {
      expect_match(alt, sub("-", "\u2212", sprintf("%.2f", x), fixed = TRUE), fixed = TRUE)
    }
    expect_match(alt, .apa_p(r$p.value[r$delta == 0], md = FALSE), fixed = TRUE)
    crossings <- .tipping_crossings(tp)
    for (x in crossings$crossing) {
      expect_match(alt, sprintf("(%s SD)", sub("-", "\u2212", sprintf("%.2f", x / tp$sd), fixed = TRUE)),
                   fixed = TRUE)
    }
    if (!nrow(crossings)) expect_match(alt, "at every offset tried", fixed = TRUE)
    labels <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$x$get_labels()
    expect_no_match(c(p$labels$caption, alt, labels[!is.na(labels)]), "(^|[ (\\[])-[0-9.]")
  }
  # Offset 0 alone: an interval, and no words about offsets not tried.
  tp <- tipping_fit(deltas = 0)
  p <- plot_tipping_point(tp)
  # ggplot2 has nothing to say about a line through one point.
  local({
    local_figure_device(7, 4.5)
    expect_no_message(ggplot2::ggplotGrob(p))
  })
  shown <- Filter(function(l) class(l$geom)[1] == "GeomLinerange", p$layers)
  expect_length(shown, 1L)
  expect_match(p$labels$caption, "^Only offset 0 was tried: ")
  expect_no_match(paste(p$labels$caption, ggplot2::get_alt_text(p)), "from 0|every offset|does not change")
  expect_match(ggplot2::get_alt_text(p), sprintf("the estimate is %.2f,", tp$results$estimate), fixed = TRUE)
  expect_figure_text_fits(p, c(7, 4.5))
  # Posttests in small units keep their digits.
  small <- tipping_data()
  small[c("y_pre", "y_post")] <- small[c("y_pre", "y_post")] / 1000
  tp <- tipping_fit(data = small)
  expect_match(ggplot2::get_alt_text(plot_tipping_point(tp)),
               sprintf("the estimate is %.5f,", tp$results$estimate[tp$results$delta == 0]), fixed = TRUE)
})
