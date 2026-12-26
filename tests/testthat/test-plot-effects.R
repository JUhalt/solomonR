example_glm <- function(...) {
  with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre, ...))
}

layer_geoms <- function(p) {
  vapply(p$layers, function(l) class(l$geom)[1], character(1))
}


test_that("plotted estimates and intervals match the fitted effects exactly", {

  fit <- example_glm()
  p <- plot_solomon_effects(fit)

  expect_s3_class(p, "ggplot")

  # The four treatment contrasts are drawn; the pretest effects of the fit
  # (#104) are not.
  plotted <- p$data[order(as.character(p$data$contrast)), ]
  fitted <- fit$effects[fit$effects$contrast %in% solomonR:::.solomon_contrast_order, ]
  fitted <- fitted[order(fitted$contrast), ]
  expect_equal(as.character(plotted$contrast), fitted$contrast)
  expect_equal(plotted$estimate, fitted$estimate)
  expect_equal(plotted$conf.low, fitted$conf.low)
  expect_equal(plotted$conf.high, fitted$conf.high)

  # The ATE is drawn at the top, so the factor levels run bottom to top.
  expect_equal(
    levels(p$data$contrast),
    rev(c("ATE (avg over pretest)", "Pretest x Treatment",
          "Treatment | pretested", "Treatment | unpretested"))
  )
  expect_true(all(c("GeomVline", "GeomErrorbar", "GeomPoint") %in% layer_geoms(p)))
})


test_that("the caption states the confidence level and reference distribution", {
  skip_on_cran()

  fit <- example_glm()
  p <- plot_solomon_effects(fit)
  expect_match(p$labels$caption, "95% confidence intervals")
  expect_match(p$labels$caption, sprintf("t reference, %s df", fit$effects$df[1]))
  expect_match(p$labels$caption, "HC3", fixed = TRUE)
  expect_equal(p$labels$x, "Estimate (posttest scale)")

  p90 <- plot_solomon_effects(example_glm(conf_level = 0.90))
  expect_match(p90$labels$caption, "90% confidence intervals")

  wald <- with(solomon_example,
               fit_solomon_ml(y_post, treat, pretested, y_pre, inference = "wald"))
  expect_match(plot_solomon_effects(wald)$labels$caption, "normal reference")
  expect_match(plot_solomon_effects(wald)$labels$caption, "Wald inference")
  expect_match(plot_solomon_effects(wald)$labels$caption, "van Engelenburg, 1999", fixed = TRUE)

  small <- with(solomon_example,
                fit_solomon_ml(y_post, treat, pretested, y_pre, inference = "satterthwaite"))
  expect_match(plot_solomon_effects(small)$labels$caption, "contrast-specific df")
  # The default inference is labelled with its sources, as the Wald option is.
  expect_match(plot_solomon_effects(small)$labels$caption,
               "maximum likelihood; Satterthwaite inference (Satterthwaite, 1946; Welch, 1947)",
               fixed = TRUE)
})


test_that("each caption line fits a figure of ordinary width", {

  # A line of a 7-inch figure has 6.8 inches; at the 9.6-point caption size
  # and a conservative 0.55 em per character, that is 92 characters.
  max_chars <- floor(6.8 * 72 / (0.55 * 9.6))
  line_chars <- function(p) nchar(strsplit(p$labels$caption, "\n", fixed = TRUE)[[1]])

  ml <- with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre))
  wald <- with(solomon_example,
               fit_solomon_ml(y_post, treat, pretested, y_pre, inference = "wald"))
  fits <- list(ml, wald, example_glm(), example_glm(robust = "none"))

  for (fit in fits) {
    p <- plot_solomon_effects(fit, bounds = 5)
    expect_true(all(line_chars(p) <= max_chars), info = p$labels$caption)
  }

  # The inference has a line of its own, after the confidence level and
  # reference distribution.
  expect_identical(
    strsplit(plot_solomon_effects(ml)$labels$caption, "\n", fixed = TRUE)[[1]],
    c("95% confidence intervals; t reference, contrast-specific df.",
      "Inference: maximum likelihood; Satterthwaite inference (Satterthwaite, 1946; Welch, 1947).",
      "Read sensitization from its own row, not from the gap between two other rows.")
  )
})


test_that("equivalence bounds are drawn on the sensitization row", {

  fit <- example_glm()
  p <- plot_solomon_effects(fit, bounds = 5)

  rect <- p$layers[[which(layer_geoms(p) == "GeomRect")]]
  expect_equal(rect$data$xmin, -5)
  expect_equal(rect$data$xmax, 5)
  row <- match("Pretest x Treatment", levels(p$data$contrast))
  expect_equal(c(rect$data$ymin, rect$data$ymax), c(row - 0.4, row + 0.4))
  expect_match(p$labels$caption, "equivalence bounds for sensitization (\u22125 to 5)", fixed = TRUE)

  asymmetric <- plot_solomon_effects(fit, bounds = c(-3, 6))
  rect2 <- asymmetric$layers[[which(layer_geoms(asymmetric) == "GeomRect")]]
  expect_equal(c(rect2$data$xmin, rect2$data$xmax), c(-3, 6))

  expect_error(plot_solomon_effects(fit, bounds = -2), "single bound must be positive")
  expect_error(plot_solomon_effects(fit, bounds = c(1, 3)), "lower < 0 < upper")
})


test_that("bounded rows draw the TOST interval of equivalence_solomon() (#107)", {
  skip_on_cran()

  fit <- example_glm()
  # Lakens (2017): equivalence holds when the 1 - 2 alpha interval lies inside
  # the bounds. With bounds of 7.5 the 90% interval does, though the 95%
  # interval crosses a bound.
  p <- plot_solomon_effects(fit, bounds = 7.5)
  tost <- equivalence_solomon(fit, bounds = 7.5)
  expect_identical(tost$outcome, "equivalent")
  expect_lt(tost$conf.low_zero, -7.5)

  i <- which(layer_geoms(p) == "GeomLinerange")
  expect_length(i, 1L)
  # Drawn over the thin interval and under the point.
  expect_gt(i, which(layer_geoms(p) == "GeomErrorbar"))
  expect_lt(i, which(layer_geoms(p) == "GeomPoint"))
  inner <- ggplot2::layer_data(p, i)
  expect_equal(nrow(inner), 1L)
  expect_equal(c(inner$xmin, inner$xmax), c(tost$conf.low, tost$conf.high), tolerance = 1e-12)
  expect_equal(as.numeric(inner$y), match("Pretest x Treatment", levels(p$data$contrast)))
  sens <- fit$effects[fit$effects$contrast == "Pretest x Treatment", ]
  expect_true(inner$xmin > sens$conf.low && inner$xmax < sens$conf.high)
  expect_gt(unique(inner$linewidth), unique(ggplot2::layer_data(p, which(layer_geoms(p) == "GeomErrorbar"))$linewidth))

  # The caption gives both levels, the scale, and the TOST outcome.
  cap <- p$labels$caption
  expect_match(cap, "95% confidence intervals (thin bars)", fixed = TRUE)
  expect_match(cap, "Thick bar: 90% interval of the equivalence test (TOST, alpha = 0.05).",
               fixed = TRUE)
  expect_match(cap, "TOST outcome: equivalent.", fixed = TRUE)
  expect_match(cap, "(\u22127.5 to 7.5) in outcome units", fixed = TRUE)
  expect_match(plot_solomon_effects(fit, bounds = 5)$labels$caption, "TOST outcome: inconclusive.",
               fixed = TRUE)

  # `alpha` matches equivalence_solomon().
  p10 <- plot_solomon_effects(fit, bounds = 7.5, alpha = 0.10)
  tost10 <- equivalence_solomon(fit, bounds = 7.5, alpha = 0.10)
  inner10 <- ggplot2::layer_data(p10, which(layer_geoms(p10) == "GeomLinerange"))
  expect_equal(c(inner10$xmin, inner10$xmax), c(tost10$conf.low, tost10$conf.high),
               tolerance = 1e-12)
  expect_match(p10$labels$caption, "80% interval of the equivalence test (TOST, alpha = 0.1)",
               fixed = TRUE)
  expect_error(plot_solomon_effects(fit, bounds = 7.5, alpha = 0.5), "between 0 and 0.5")

  # Without bounds there is no inner interval, and the caption is as before.
  plain <- plot_solomon_effects(fit)
  expect_false("GeomLinerange" %in% layer_geoms(plain))
  expect_no_match(plain$labels$caption, "thin bars", fixed = TRUE)

  # Maximum likelihood uses its own reference distribution.
  ml <- with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre,
                                             inference = "satterthwaite"))
  pm <- plot_solomon_effects(ml, bounds = 7.5)
  tm <- equivalence_solomon(ml, bounds = 7.5)
  inner_ml <- ggplot2::layer_data(pm, which(layer_geoms(pm) == "GeomLinerange"))
  expect_equal(c(inner_ml$xmin, inner_ml$xmax), c(tm$conf.low, tm$conf.high), tolerance = 1e-12)
})


test_that("each comparison of a design with several treatments has its TOST interval (#107)", {

  fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                          control = "Control", data = mai2020)
  p <- plot_solomon_effects(fit6, bounds = 0.3)
  inner <- p$layers[[which(layer_geoms(p) == "GeomLinerange")]]$data
  expect_identical(as.character(inner$comparison), c("RP vs Control", "GS vs Control"))
  for (cmp in c("RP vs Control", "GS vs Control")) {
    tost <- equivalence_solomon(fit6, bounds = 0.3, comparison = cmp)
    row <- inner[inner$comparison == cmp, ]
    expect_equal(c(row$tost.low, row$tost.high), c(tost$conf.low, tost$conf.high),
                 tolerance = 1e-12)
    expect_identical(row$outcome, tost$outcome)
    expect_match(gsub("\n", " ", p$labels$caption), sprintf("%s, %s", cmp, tost$outcome), fixed = TRUE)
  }
  expect_match(p$labels$caption, "Thick bars: 90% interval of the equivalence test", fixed = TRUE)
  expect_match(p$labels$caption, "95% confidence intervals (thin bars)", fixed = TRUE)
  # Drawn in the Pretest x Treatment panel only.
  expect_true(all(as.character(inner$contrast) == "Pretest x Treatment"))
})


test_that("contrasts a model does not estimate are named, not drawn as zero", {

  fit <- example_glm()
  fit$effects$estimate[fit$effects$contrast == "Treatment | pretested"] <- NA_real_

  p <- plot_solomon_effects(fit)
  expect_equal(nrow(p$data), 3L)
  expect_false("Treatment | pretested" %in% as.character(p$data$contrast))
  expect_match(p$labels$caption, "Not estimated by this model: Treatment \\| pretested")
})


test_that("SEM contrasts are shown under the package's contrast names", {
  skip_on_cran()

  skip_if_not_installed("lavaan")

  sem <- with(solomon_demo, fit_solomon_sem(y_post, treat, pretested, inference = "wald"))
  p <- plot_solomon_effects(sem)

  expect_setequal(
    as.character(p$data$contrast),
    c("ATE (avg over pretest)", "Pretest x Treatment",
      "Treatment | pretested", "Treatment | unpretested")
  )
  expect_match(p$labels$caption, "normal reference")
  expect_match(p$labels$caption, "lavaan")

  # The fit itself uses those names (#110), so the figure takes its rows
  # unchanged; the pretest effects of the fit are not drawn.
  plotted <- p$data[order(as.character(p$data$contrast)), ]
  fitted <- sem$effects[sem$effects$contrast %in% solomonR:::.solomon_contrast_order, ]
  fitted <- fitted[order(fitted$contrast), ]
  expect_equal(as.character(plotted$contrast), fitted$contrast)
  expect_equal(plotted$estimate, fitted$estimate)
  expect_equal(plotted$conf.low, fitted$conf.low)
  expect_false(grepl("Not estimated", p$labels$caption, fixed = TRUE))

  # The model of the pretested groups estimates one contrast.
  ancova <- with(solomon_demo, fit_solomon_sem(y_post, treat, pretested, y_pre, ancova = TRUE))
  pa <- plot_solomon_effects(ancova)
  expect_identical(as.character(pa$data$contrast), "Treatment | pretested")
  expect_match(pa$labels$caption, "Not estimated by this model: ATE (avg over pretest), ",
               fixed = TRUE)
})


test_that("a latent fit is plotted from its effects table and confidence level (#110)", {
  skip_on_cran()

  skip_if_not_installed("lavaan")

  set.seed(110)
  g <- rep(1:4, each = 60)
  treat <- c(1, 0, 1, 0)[g]
  pretested <- c(1, 1, 0, 0)[g]
  f <- stats::rnorm(240, 0.4 * treat)
  items <- data.frame(y1 = f + stats::rnorm(240, 0, 0.6),
                      y2 = 0.9 * f + stats::rnorm(240, 0, 0.6),
                      y3 = 0.8 * f + stats::rnorm(240, 0, 0.6))
  fit <- fit_solomon_sem_latent(items, names(items), treat, pretested,
                                check_invariance = FALSE, conf_level = 0.9)
  p <- plot_solomon_effects(fit)

  plotted <- p$data[order(as.character(p$data$contrast)), ]
  fitted <- fit$effects[fit$effects$contrast %in% solomonR:::.solomon_contrast_order, ]
  fitted <- fitted[order(fitted$contrast), ]
  expect_equal(as.character(plotted$contrast), fitted$contrast)
  expect_equal(plotted$estimate, fitted$estimate)
  expect_equal(plotted$conf.high, fitted$conf.high)
  expect_match(p$labels$caption, "^90% confidence intervals; normal reference")
  expect_match(p$labels$caption, "latent-variable model; lavaan Wald inference", fixed = TRUE)
  expect_identical(p$labels$x, "Estimate (latent posttest scale)")
})


test_that("unsupported inputs are refused", {

  expect_error(plot_solomon_effects(list(effects = data.frame())), "must come from")
  expect_error(plot_solomon_effects(lm(y_post ~ treat, data = solomon_example)), "must come from")
})


# ---- The changes of issue #198 (rows E1 to E6 of the figures record) -----------

# The label of the row that a contrast has, from the axis as built.
row_label <- function(p, contrast) {
  scale <- ggplot2::ggplot_build(p)$layout$panel_scales_y[[1]]
  scale$get_labels()[match(contrast, scale$get_limits())]
}

test_that("the pretest effects are drawn on request (E1)", {

  fit <- example_glm()
  expect_identical(utils::tail(names(formals(plot_solomon_effects)), 1L), "pretest_effects")
  expect_equal(nrow(plot_solomon_effects(fit)$data), 4L)
  p <- plot_solomon_effects(fit, pretest_effects = TRUE)
  expect_equal(nrow(p$data), 7L)
  expect_identical(rev(levels(p$data$contrast))[5:7], solomonR:::.solomon_pretest_order)
  drawn <- fit$effects[match(p$data$contrast, fit$effects$contrast), ]
  expect_equal(p$data$conf.low, drawn$conf.low)

  several <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                             control = "Control", data = mai2020)
  p6 <- plot_solomon_effects(several, pretest_effects = TRUE)
  expect_equal(nrow(p6$data), 12L)
  panels <- ggplot2::ggplot_build(p6)$layout$layout
  expect_equal(nrow(panels), 7L)
  expect_error(plot_solomon_effects(fit, pretest_effects = NA), "pretest_effects")
})


test_that("the caption says across what each p-value is adjusted, as the fit adjusts it (E1)", {

  fit6 <- function(...) {
    fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                    data = mai2020, ...)
  }
  caption <- function(p) gsub("\n", " ", p$labels$caption)
  contrasts <- function(n) sprintf("each treatment contrast across the %d comparisons", n)
  pretest <- "each treatment's pretest effect across the 2 treatments"
  holm <- "Holm's (1979) procedure"
  cases <- list(
    list(fit = fit6(), n = 2L, by = holm),
    list(fit = fit6(contrasts = "pairwise"), n = 3L, by = holm),
    list(fit = fit6(contrasts = "pairwise", adjust = "bonferroni"), n = 3L, by = "the Bonferroni procedure"),
    list(fit = fit6(contrasts = list(Any = c(Control = -1, RP = 0.5, GS = 0.5))), n = 1L, by = holm)
  )
  for (case in cases) {
    fit <- case$fit
    named <- if (case$n > 1L) contrasts(case$n)
    drawn <- caption(plot_solomon_effects(fit, pretest_effects = TRUE))
    across <- sprintf("adjusted by %s: %s.", case$by, paste(c(named, pretest), collapse = ", "))
    expect_match(drawn, paste("The fit's p-values are", across), fixed = TRUE)
    # plot_solomon_estimation() says the same.
    expect_match(caption(plot_solomon_estimation(fit)), across, fixed = TRUE)
    # Without the pretest effects, nothing is said of them.
    alone <- caption(plot_solomon_effects(fit))
    expect_match(alone, if (is.null(named)) {
      "With one comparison, the treatment contrasts need no adjustment"
    } else {
      sprintf("The fit's p-values are adjusted by %s: %s.", case$by, named)
    }, fixed = TRUE)
    # What the sentence says of the fit.
    size <- function(contrast) switch(contrast, "Pretest effect | treated" = 2L,
                                      "Pretest effect | control" = , "Pretest main effect" = 1L, case$n)
    for (contrast in unique(fit$effects$contrast)) {
      rows <- fit$effects[fit$effects$contrast == contrast, ]
      expect_equal(rows$p.adjusted, stats::p.adjust(rows$p.value, fit$adjust, n = size(contrast)))
    }
  }
  one <- fit6(contrasts = list(Any = c(Control = -1, RP = 0.5, GS = 0.5)), adjust = "none")
  for (fit in list(fit6(adjust = "none"), one)) {
    expect_match(caption(plot_solomon_effects(fit, pretest_effects = TRUE)),
                 "The fit's p-values are not adjusted for multiple comparisons.", fixed = TRUE)
  }
})


test_that("at the heights that the help names, no row label touches the next one", {

  # Long names and cluster-robust standard errors make the highest labels.
  long <- c("No treatment at all", "Goal setting with feedback", "Weekly text reminders",
            "Group counseling", "Financial incentives")
  d <- withr::with_seed(1980730, {
    d <- expand.grid(i = 1:12, condition = long, pretested = 0:1, stringsAsFactors = FALSE)
    d$pre <- ifelse(d$pretested == 1, stats::rnorm(nrow(d), 50, 10), NA)
    d$post <- stats::rnorm(nrow(d), 50, 10) + ifelse(is.na(d$pre), 0, (d$pre - 50) / 2)
    d$site <- paste(d$condition, d$pretested, d$i %% 4)
    d
  })
  # The smallest gap at the height that the help names, and at the inch more
  # that it names with `bounds`.
  gap <- function(treatments, contrasts, height) {
    fit <- suppressWarnings(fit_solomon_glm(
      post, condition, pretested, pre, control = long[1], contrasts = contrasts, robust = "CR2",
      cluster = site, data = d[d$condition %in% long[seq_len(treatments + 1)], ]
    ))
    draw <- function(...) plot_solomon_effects(fit, pretest_effects = TRUE, ...)
    c(row_label_gap(draw(), c(7, height)), row_label_gap(draw(bounds = 5), c(7, height + 1)))
  }
  # 0.02 inches are 1.4 points, so that a small difference in how a device
  # sets the text does not make two labels touch.
  expect_true(all(gap(2, "control", 8.5) > 0.02))
  expect_true(all(gap(4, "control", 13) > 0.02))
  expect_true(all(gap(2, "pairwise", 10) > 0.02))
  expect_true(all(gap(3, "pairwise", 15) > 0.02))
  expect_true(all(gap(4, "pairwise", 22) > 0.02))
  # The measure sees labels that overlap, as they did at 8.5 inches.
  expect_true(all(gap(2, "pairwise", 8.5) < 0))
})


test_that("Pretest x Treatment is written as the difference of the rows drawn (E2)", {

  fit <- example_glm()
  e <- function(contrast) fit$effects$estimate[fit$effects$contrast == contrast]
  sums <- function(a, b) {
    sprintf("%s \u2212 %s = %s", sprintf("%.2f", a), sprintf("%.2f", b),
            sub("-", "\u2212", sprintf("%.2f", a - b)))
  }
  effects <- sums(e("Treatment | pretested"), e("Treatment | unpretested"))
  pretest <- sums(e("Pretest effect | treated"), e("Pretest effect | control"))

  label <- row_label(plot_solomon_effects(fit), "Pretest x Treatment")
  expect_match(label, effects, fixed = TRUE)
  # The difference of two rows that are not drawn is not written.
  expect_no_match(label, pretest, fixed = TRUE)
  expect_match(row_label(plot_solomon_effects(fit, pretest_effects = TRUE), "Pretest x Treatment"),
               pretest, fixed = TRUE)
  expect_match(plot_solomon_effects(fit)$labels$caption, "Read sensitization from its own row",
               fixed = TRUE)
})


test_that("with several treatments the caption explains each difference written (E2)", {

  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, control = "Control",
                         data = mai2020)
  caption <- function(...) gsub("\n", " ", plot_solomon_effects(fit, ...)$labels$caption)
  first <- "its effect among the pretested minus its effect among the unpretested"
  second <- ", and the pretest effect of its first condition minus that of its second."
  expect_match(caption(), paste0(first, "."), fixed = TRUE)
  expect_match(caption(pretest_effects = TRUE), paste0(first, second), fixed = TRUE)
  # The order the caption gives.
  e <- function(contrast, comparison) {
    sprintf("%.2f", fit$effects$estimate[fit$effects$contrast == contrast & fit$effects$comparison == comparison])
  }
  labels <- ggplot2::layer_scales(plot_solomon_effects(fit, pretest_effects = TRUE))$y$labels
  label <- gsub("\u2212", "-", grep("^RP vs Control\n", labels, value = TRUE), fixed = TRUE)
  expect_match(label, sprintf("\n%s - %s = ", e("Treatment | pretested", "RP vs Control"),
                              e("Treatment | unpretested", "RP vs Control")), fixed = TRUE)
  expect_match(label, sprintf("\n%s - %s = ", e("Pretest effect | treated", "RP"),
                              e("Pretest effect | control", "Control")), fixed = TRUE)
})


test_that("an unadjusted Pretest x Treatment is named, and no difference is written (#143)", {

  fit <- example_glm(sensitization_contrast = "unadjusted")
  p <- plot_solomon_effects(fit)
  label <- gsub("\n", " ", row_label(p, "Pretest x Treatment"))
  expect_match(label, "unadjusted for the pretest", fixed = TRUE)
  expect_no_match(label, "=", fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), "Pretest x Treatment, unadjusted for the pretest",
               fixed = TRUE)
})


test_that("a link scale with a pretest score marks what does not compare like with like (E3)", {
  skip_on_cran()

  d <- transform(solomon_example, passed = as.integer(y_post > 55))
  fit <- suppressWarnings(
    fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d)
  )
  # Without bounds too, and without a warning.
  p <- expect_no_warning(plot_solomon_effects(fit, pretest_effects = TRUE))
  marked <- vapply(levels(p$data$contrast), function(x) grepl("\u00a7", row_label(p, x)), NA)
  expect_true(marked[["Pretest x Treatment"]])
  expect_true(all(marked[solomonR:::.solomon_pretest_order]))
  expect_false(any(marked[c("Treatment | pretested", "Treatment | unpretested")]))
  expect_match(gsub("\n", " ", p$labels$caption), "marginal_solomon()", fixed = TRUE)

  none <- fit_solomon_glm(passed, treat, pretested, family = binomial(), data = d)
  expect_no_match(plot_solomon_effects(none)$labels$caption, "\u00a7", fixed = TRUE)
  expect_no_match(plot_solomon_effects(example_glm())$labels$caption, "\u00a7", fixed = TRUE)
})


test_that("each row gives its df where the df differ (E3)", {

  d <- solomon_example
  d$group <- paste(d$treat, d$pretested, stats::ave(d$treat, d$treat, d$pretested, FUN = seq_along) %% 4)
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, robust = "CR2", cluster = group, data = d)
  p <- plot_solomon_effects(fit)
  row <- fit$effects[fit$effects$contrast == "Treatment | pretested", ]
  expect_match(row_label(p, "Treatment | pretested"),
               paste0("df ", format(round(row$df, 1))), fixed = TRUE)
  expect_no_match(row_label(plot_solomon_effects(example_glm()), "Treatment | pretested"), "df",
                  fixed = TRUE)
})


test_that("a label does not break between df and its number (E3)", {

  expect_identical(.marked_label("RP vs Control", ", df 5.9 \u00a7", 34L), "RP vs Control, df 5.9 \u00a7")
  expect_identical(.marked_label("RP vs Control", "", 34L), "RP vs Control")
  # ", df" has room on the first line, and its number has not.
  expect_identical(.marked_label("Goal setting vs No treatment", ", df 16.3", 34L),
                   "Goal setting vs No treatment,\ndf 16.3")
  d <- mai2020
  d$group <- paste(d$condition, d$pretested, seq_len(nrow(d)) %% 4)
  d$condition <- c(Control = "Waiting-list control", RP = "Relapse prevention", GS = "Exercise")[d$condition]
  fit <- suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                          control = "Waiting-list control", robust = "CR2",
                                          cluster = group, data = d))
  labels <- ggplot2::layer_scales(plot_solomon_effects(fit, pretest_effects = TRUE))$y$labels
  expect_true(any(grepl("control,\ndf", labels)) && any(grepl("control, df", labels)))
  expect_true(all(grepl("df [0-9.]+", labels)))
  lines <- strsplit(labels, "\n", fixed = TRUE)
  expect_lte(max(nchar(unlist(lines))), 34L)
})


test_that("both intervals and both bounds stay visible (E4)", {

  fit <- example_glm()
  p <- plot_solomon_effects(fit, bounds = c(-4, 6), alpha = 0.025)
  edges <- p$layers[[which(layer_geoms(p) == "GeomSegment")]]
  expect_setequal(unique(edges$data$x), c(-4, 6))
  # With 1 - 2 alpha equal to the fit's level the two intervals are the same,
  # and the thick bar is translucent, so that the thin one shows through.
  thick <- ggplot2::layer_data(p, which(layer_geoms(p) == "GeomLinerange"))
  thin <- ggplot2::layer_data(p, which(layer_geoms(p) == "GeomErrorbar"))
  expect_equal(thick$xmin, thin$xmin[thin$y == thick$y], tolerance = 1e-8)
  expect_lt(thick$alpha, 1)
  usual <- ggplot2::layer_data(plot_solomon_effects(fit, bounds = 5),
                               which(layer_geoms(p) == "GeomLinerange"))
  expect_true(is.na(usual$alpha) || usual$alpha == 1)
})


test_that("a quasi-Poisson fit is on the scale of the log rate ratio (E5)", {

  d <- transform(solomon_example, visits = round(y_post / 10))
  fit <- fit_solomon_glm(visits, treat, pretested, y_pre, family = quasipoisson(), data = d)
  expect_identical(plot_solomon_effects(fit)$labels$x, "Estimate (log rate ratio scale)")
})


test_that("the alternative text gives every row and which intervals exclude zero", {

  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_demo)
  alt <- ggplot2::get_alt_text(plot_solomon_effects(fit, bounds = 5))
  expect_match(alt, "Treatment | pretested: 6.27, 95% CI 1.17 to 11.37", fixed = TRUE)
  expect_match(alt, "Equivalence test of Pretest x Treatment: inconclusive.", fixed = TRUE)
  excludes <- fit$effects$contrast[fit$effects$conf.low > 0 | fit$effects$conf.high < 0]
  excludes <- intersect(solomonR:::.solomon_contrast_order, excludes)
  expect_match(alt, paste0("Intervals that exclude zero: ", paste(excludes, collapse = ", "), "."),
               fixed = TRUE)
  # Intervals below zero exclude it too: the same data with the posttest reversed.
  reversed <- fit_solomon_glm(-y_post, treat, pretested, y_pre, data = solomon_demo)
  expect_gt(sum(reversed$effects$conf.high < 0), 0L)
  expect_match(ggplot2::get_alt_text(plot_solomon_effects(reversed)),
               paste0("Intervals that exclude zero: ", paste(excludes, collapse = ", "), "."), fixed = TRUE)
})
