# plot_solomon_estimation() (issue #198, section 4 of the figures record).

est_glm <- function(..., data = solomon_example) {
  suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, ..., data = data))
}
est_mai <- function(...) {
  suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                   control = "Control", data = mai2020, ...))
}
est_data <- function() {
  d <- solomon_example
  g <- stats::ave(d$treat, d$treat, d$pretested, FUN = seq_along)
  d$site <- paste(d$treat, d$pretested, g %% 5)
  d$age <- 20 + (g * 7) %% 11
  d$sex <- factor(ifelse(g %% 3 == 0, "f", "m"))
  d$passed <- as.integer(d$y_post > 55)
  d$visits <- round(d$y_post / 10)
  d$days <- 5 + g %% 4
  d
}
lost_pretests <- function(d = est_data(), n = 6) {
  d$y_pre[which(d$pretested == 1)[seq(3, by = 5, length.out = n)]] <- NA
  d
}
est_summary <- function(data = lana1959) {
  with(data, solomon_from_summary(n, mean, sd, treat = treat, pretested = pretested))
}
flat <- function(x) gsub("\\s+", " ", x)

# The rows of panel B as drawn, with the text on the left and the right.
panel_b <- function(p) {
  layer <- Filter(function(l) inherits(l$geom, "GeomPoint") && "contrast" %in% names(l$data),
                  p$layers)[[1]]
  scale <- p$scales$get_scales("y")
  cbind(layer$data, left = scale$labels(layer$data$at),
        right = scale$secondary.axis$labels(layer$data$at))
}
# The groups of panel A, and their points.
panel_a <- function(p) {
  layers <- Filter(function(l) "n_analyzed" %in% names(l$data), p$layers)
  scale <- p$scales$get_scales("y")
  d <- layers[[length(layers)]]$data
  cbind(d, left = scale$labels(d$at), right = scale$secondary.axis$labels(d$at))
}
panel_points <- function(p) {
  layers <- Filter(function(l) "kept" %in% names(l$data) && inherits(l$geom, "GeomPoint") &&
                     is.null(l$aes_params$shape), p$layers)
  if (length(layers)) layers[[1]]$data
}
layer_of <- function(p, geom, has) {
  Filter(function(l) inherits(l$geom, geom) && all(has %in% names(l$data)), p$layers)
}


test_that("panel B draws every row of tidy(), and no other, as it is (tests 1 and 2)", {
  skip_on_cran()

  expected <- function(fit) {
    d <- as.data.frame(tidy(fit))
    contrasts <- c(.solomon_contrast_order, .solomon_pretest_order)
    d[d[[if ("contrast" %in% names(d)) "contrast" else "term"]] %in% contrasts & is.finite(d$estimate), ]
  }
  steyn <- with(steyn2005, solomon_from_summary(n, mean, sd, treat = condition,
                                                pretested = pretested, control = "Control"))
  custom <- list(Any = c(Control = -1, RP = 0.5, GS = 0.5))
  fits <- list(four = est_glm(), ml = with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre)),
               control = est_mai(), pairwise = est_mai(contrasts = "pairwise"),
               custom = est_mai(contrasts = custom), summary = est_summary(), several = steyn)
  for (name in names(fits)) {
    fit <- fits[[name]]
    drawn <- panel_b(plot_solomon_estimation(fit))
    table <- expected(fit)
    key <- function(d) {
      contrast <- if ("contrast" %in% names(d)) d$contrast else d$term
      paste(contrast, if (is.null(d$comparison)) "" else ifelse(is.na(d$comparison), "", d$comparison))
    }
    expect_setequal(key(drawn), key(table))
    table <- table[match(key(drawn), key(table)), ]
    for (column in c("estimate", "conf.low", "conf.high", "p.value")) {
      expect_identical(drawn[[column]], table[[column]], info = paste(name, column))
    }
  }
})


test_that("the interval drawn is the interval of the table", {
  skip_on_cran()

  p <- plot_solomon_estimation(est_glm())
  i <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomErrorbar"), NA))
  bars <- ggplot2::layer_data(p, i)
  rows <- panel_b(p)
  bars <- bars[match(rows$at, bars$y), ]
  expect_equal(bars$xmin, rows$conf.low)
  expect_equal(bars$xmax, rows$conf.high)
})


test_that("each bar is the model's adjusted mean and the mean of its points (test 5)", {
  skip_on_cran()

  d <- lost_pretests()
  several <- mai2020
  several$age <- 30 + seq_len(nrow(several)) %% 13
  fits <- list(
    hc3 = est_glm(), model = est_glm(robust = "none"),
    cr2 = est_glm(robust = "CR2", cluster = site, data = est_data()),
    drop = est_glm(missing_pretest = "drop", data = d),
    indicator = est_glm(missing_pretest = "indicator", data = d),
    numeric = est_glm(covariates = "age", data = est_data()),
    factor = est_glm(covariates = "sex", data = est_data()),
    several = est_mai(),
    several_covariate = suppressWarnings(
      fit_solomon_glm(post_behavior, condition, pretested, pre_behavior, covariates = "age",
                      control = "Control", data = several)),
    ml = with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre))
  )
  for (name in names(fits)) {
    p <- plot_solomon_estimation(fits[[name]])
    cells <- panel_a(p)
    points <- panel_points(p)
    means <- tapply(points$x, points$id, mean)
    expect_equal(as.numeric(means[as.character(cells$id)]), cells$bar, tolerance = 1e-10, info = name)
    # The adjusted means of plot_sensitization().
    other <- plot_sensitization(fits[[name]])$data
    k <- match(paste(cells$condition, cells$pretested), paste(other$treatment, other$pretested))
    expect_equal(cells$bar, other$estimate[k], tolerance = 1e-10, info = name)
    expect_equal(nrow(points), sum(cells$n_analyzed), info = name)
  }
})


test_that("a point is the participant's score moved along the fitted slope to the center", {
  skip_on_cran()

  d <- solomon_example
  fit <- est_glm()
  points <- panel_points(plot_solomon_estimation(fit))
  slope <- stats::coef(fit$model)[["pre_obs"]]
  moved <- d$y_post - ifelse(d$pretested == 1, slope * (d$y_pre - mean(d$y_pre[d$pretested == 1])), 0)
  expect_equal(points$x, moved, tolerance = 1e-10)
  # An unpretested participant without covariates is where the score is.
  expect_equal(points$x[d$pretested == 0], d$y_post[d$pretested == 0], tolerance = 1e-10)
})


test_that("the counts of the groups are those the fit analyzed, with the reasons (test 6)", {
  skip_on_cran()

  d <- lost_pretests()
  d$y_post[which(d$treat == 1 & d$pretested == 0)[1:3]] <- NA
  d$age[which(d$treat == 0 & d$pretested == 0)[1:2]] <- NA
  fit <- est_glm(missing_pretest = "drop", covariates = "age", data = d)
  p <- plot_solomon_estimation(fit)
  cells <- panel_a(p)
  table <- .solomon_cell_table(fit)
  k <- match(cells$id, seq_len(nrow(table)))
  expect_identical(cells$n_analyzed, table$n_analyzed[k])
  expect_equal(sum(cells$n_analyzed), stats::nobs(fit$model))
  expect_match(cells$right[cells$treat == 1 & cells$pretested == 0], "n = 27 of 30", fixed = TRUE)
  caption <- flat(p$labels$caption)
  expect_match(caption, sprintf("Analyzed: %d of 120 (", stats::nobs(fit$model)), fixed = TRUE)
  for (reason in c("without a posttest", "without a pretest", "without a covariate")) {
    expect_match(caption, reason, fixed = TRUE)
  }
  expect_match(caption, "moved by the fitted slopes to the covariates' means", fixed = TRUE)
  expect_match(flat(plot_solomon_estimation(est_glm())$labels$caption), "Analyzed: all 120.",
               fixed = TRUE)

  # An exposure or a cluster ID that is missing (#193, #206).
  d <- est_data()
  d$days[1:2] <- NA
  exposed <- suppressWarnings(
    fit_solomon_glm(visits, treat, pretested, y_pre, exposure = days, family = poisson(), data = d))
  expect_match(flat(plot_solomon_estimation(exposed)$labels$caption),
               sprintf("Analyzed: %d of 120 (", stats::nobs(exposed$model)), fixed = TRUE)
})


test_that("participants kept without a pretest are circled and counted", {

  d <- lost_pretests()
  p <- plot_solomon_estimation(est_glm(missing_pretest = "indicator", data = d))
  circles <- Filter(function(l) identical(l$aes_params$shape, 1), p$layers)
  expect_length(circles, 1L)
  expect_equal(nrow(circles[[1]]$data), 6L)
  expect_match(flat(p$labels$caption), "Circled: 6 pretested participants kept without a pretest",
               fixed = TRUE)
  expect_match(flat(p$labels$caption), "and to the share kept without a pretest", fixed = TRUE)
  dropped <- plot_solomon_estimation(est_glm(missing_pretest = "drop", data = d))
  expect_length(Filter(function(l) identical(l$aes_params$shape, 1), dropped$layers), 0L)
  expect_no_match(dropped$labels$caption, "Circled", fixed = TRUE)
})


test_that("those kept without a pretest are circled where points are drawn, and named everywhere", {

  d <- lost_pretests()
  lost <- which(d$pretested == 1 & is.na(d$y_pre))
  kept <- function(...) {
    suppressWarnings(fit_solomon_glm(..., missing_pretest = "indicator", data = d))
  }
  several <- mai2020
  several$pre_behavior[which(several$pretested == 1 & !is.na(several$pre_behavior) &
                               !is.na(several$post_behavior))[c(5, 20, 40)]] <- NA
  several <- suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                              control = "Control", missing_pretest = "indicator",
                                              data = several))
  counts <- kept(visits, treat, pretested, y_pre, family = poisson())
  cases <- list(
    linear = list(kept(y_post, treat, pretested, y_pre), points = TRUE),
    linear_bars = list(kept(y_post, treat, pretested, y_pre), points = FALSE),
    several = list(several, points = TRUE),
    count = list(counts, points = TRUE),
    count_means = list(counts, points = FALSE),
    # A binary outcome has no points, whatever `show_individuals` says.
    binary = list(kept(passed, treat, pretested, y_pre, family = binomial()), points = TRUE)
  )
  for (name in names(cases)) {
    fit <- cases[[name]][[1]]
    n <- sum(.kept_rows(fit)[.glm_rows_used(fit)])
    expect_gte(n, 3L)
    p <- plot_solomon_estimation(fit, show_individuals = cases[[name]]$points)
    drawn <- cases[[name]]$points && name != "binary"
    expect_identical(!is.null(panel_points(p)), drawn, info = name)
    circles <- Filter(function(l) identical(l$aes_params$shape, 1), p$layers)
    expect_length(circles, as.integer(drawn))
    caption <- flat(p$labels$caption)
    if (drawn) {
      expect_equal(nrow(circles[[1]]$data), n, info = name)
      expect_match(caption, sprintf("Circled: %d pretested participants kept without a pretest (", n),
                   fixed = TRUE)
    } else {
      expect_match(caption, sprintf("Kept without a pretest: %d pretested participants (", n), fixed = TRUE)
      expect_no_match(caption, "ircled", fixed = TRUE)
    }
    expect_identical(grepl("circle", ggplot2::get_alt_text(p), fixed = TRUE), drawn, info = name)
  }
  # Points are moved to the share kept without a pretest, and bars stand at it.
  bars <- plot_solomon_estimation(cases$linear_bars[[1]], show_individuals = FALSE)
  expect_match(flat(bars$labels$caption), "and at the share kept without a pretest (", fixed = TRUE)
  # The circles are around the scores of those participants.
  circles <- Filter(function(l) identical(l$aes_params$shape, 1), plot_solomon_estimation(counts)$layers)
  expect_equal(sort(circles[[1]]$data$x), sort(d$visits[lost]))
})


test_that("each block puts the minuend first, and its identity adds up", {

  p <- plot_solomon_estimation(est_glm())
  rows <- panel_b(p)
  rows <- rows[order(-rows$at), ]
  expect_identical(rows$contrast, c("Treatment | pretested", "Treatment | unpretested",
                                    "ATE (avg over pretest)", "Pretest effect | treated",
                                    "Pretest effect | control", "Pretest main effect",
                                    "Pretest x Treatment"))
  e <- stats::setNames(rows$estimate, rows$contrast)
  expect_equal(e[["Treatment | pretested"]] - e[["Treatment | unpretested"]], e[["Pretest x Treatment"]])
  expect_equal(e[["Pretest effect | treated"]] - e[["Pretest effect | control"]], e[["Pretest x Treatment"]])
  expect_match(rows$left[7], "= 1.69 \u2212 3.63 = 1.48 \u2212 3.42", fixed = TRUE)
  # A row that is not drawn is not in the identity.
  fewer <- panel_b(plot_solomon_estimation(est_glm(), pretest_effects = FALSE))
  expect_equal(nrow(fewer), 4L)
  expect_match(fewer$left[fewer$contrast == "Pretest x Treatment"], "= 1.69 \u2212 3.63$")
})


test_that("an unadjusted Pretest x Treatment is named and has no identity (#143)", {

  fits <- list(est_glm(sensitization_contrast = "unadjusted"),
               est_mai(sensitization_contrast = "unadjusted"))
  for (fit in fits) {
    p <- plot_solomon_estimation(fit)
    rows <- panel_b(p)
    rows <- rows[rows$contrast == "Pretest x Treatment", ]
    expect_true(all(grepl("unadjusted for the pretest", flat(rows$left), fixed = TRUE)))
    expect_false(any(grepl("=", rows$left, fixed = TRUE)))
    expect_match(flat(p$labels$caption), "so it is not the difference between the two treatment effects",
                 fixed = TRUE)
    expect_match(ggplot2::get_alt_text(p), "Pretest x Treatment, unadjusted for the pretest", fixed = TRUE)
    headings <- layer_of(p, "GeomText", "text")[[1]]$data$text
    expect_false(any(grepl("difference within each pair", headings, fixed = TRUE)))
    expect_no_match(p$labels$caption, "Each identity", fixed = TRUE)
  }
  # The identity would be false.
  e <- stats::setNames(fits[[1]]$effects$estimate, fits[[1]]$effects$contrast)
  expect_gt(abs(e[["Treatment | pretested"]] - e[["Treatment | unpretested"]] -
                  e[["Pretest x Treatment"]]), 0.01)
})


test_that("the Holm sentence counts the fit's comparisons and treatments (test 3)", {
  skip_on_cran()

  caption <- function(...) flat(plot_solomon_estimation(est_mai(...))$labels$caption)
  expect_match(caption(contrasts = "pairwise"),
               "each treatment contrast across the 3 comparisons, each treatment's pretest effect across the 2",
               fixed = TRUE)
  single <- caption(contrasts = list(Any = c(Control = -1, RP = 0.5, GS = 0.5)))
  expect_no_match(single, "treatment contrast across", fixed = TRUE)
  expect_match(single, "pretest effect across the 2 treatments", fixed = TRUE)
  expect_no_match(caption(adjust = "none"), "adjusted by", fixed = TRUE)
  # Without the pretest effects, their adjustment is not named.
  bare <- function(...) {
    flat(plot_solomon_estimation(est_mai(...), pretest_effects = FALSE)$labels$caption)
  }
  expect_match(bare(contrasts = "pairwise"),
               "each treatment contrast across the 3 comparisons. The intervals are not adjusted.",
               fixed = TRUE)
  expect_no_match(bare(contrasts = list(Any = c(Control = -1, RP = 0.5, GS = 0.5))), "adjusted by",
                  fixed = TRUE)

  fit <- est_mai()
  rows <- panel_b(plot_solomon_estimation(fit))
  differs <- is.finite(rows$p.adjusted) & abs(rows$p.adjusted - rows$p.value) > 1e-12
  expect_identical(grepl("(Holm ", rows$right, fixed = TRUE), differs)
  expect_true(any(differs))
  expect_match(panel_b(plot_solomon_estimation(est_mai(adjust = "bonferroni")))$right[1], "(Bonf. ",
               fixed = TRUE)
})


test_that("a comparison has a treatment's color only when it is that treatment minus the control", {
  skip_on_cran()

  colour <- function(p) stats::setNames(panel_b(p)$colour, panel_b(p)$comparison)
  palette <- .solomon_palette(c("Control", "RP", "GS"))
  drawn <- colour(plot_solomon_estimation(est_mai(contrasts = "pairwise")))
  expect_true(all(drawn[names(drawn) == "RP vs Control"] == palette[["RP"]]))
  other <- setdiff(unique(names(drawn)), c("RP vs Control", "GS vs Control", "RP", "GS", "Control",
                                           "All conditions"))
  expect_length(other, 1L)
  expect_true(all(drawn[names(drawn) == other] == "black"))
  # A set of weights that takes the name of a comparison it is not.
  named <- list("RP vs Control" = c(Control = -1, RP = 0.5, GS = 0.5))
  drawn <- colour(plot_solomon_estimation(est_mai(contrasts = named), pretest_effects = FALSE))
  expect_true(all(drawn == "black"))
  # With one treatment, every mark of inference is black.
  expect_true(all(panel_b(plot_solomon_estimation(est_glm()))$colour == "black"))

  # A treatment minus the control under another name has the treatment's color
  # and shape, and keeps its name; the control minus a treatment does not.
  renamed <- list(Prevention = c(Control = -1, RP = 1), Reverse = c(Control = 1, GS = -1))
  p <- plot_solomon_estimation(est_mai(contrasts = renamed), pretest_effects = FALSE)
  rows <- panel_b(p)
  own <- rows$comparison == "Prevention"
  expect_true(all(rows$colour[own] == palette[["RP"]]) && all(rows$colour[!own] == "black"))
  expect_true(all(rows$shape[own] == .solomon_shapes(c("Control", "RP", "GS"))[["RP"]]))
  expect_true(all(startsWith(rows$left[own], "Prevention")) && all(startsWith(rows$left[!own], "Reverse")))
  heading <- function(p) layer_of(p, "GeomText", "text")[[1]]$data$text[1]
  expect_identical(heading(p), "Treatment effect: each comparison of the fit")
  only <- plot_solomon_estimation(est_mai(contrasts = renamed[1]), pretest_effects = FALSE)
  expect_identical(heading(only), "Treatment effect: treatment minus control")

  # Weights of +1 and -1 are not enough: here two more conditions have a
  # weight, so the comparison is not A minus the control.
  d <- withr::with_seed(1980790, {
    d <- expand.grid(i = 1:8, condition = c("Control", "A", "B", "C"), pretested = 0:1,
                     stringsAsFactors = FALSE)
    d$pre <- ifelse(d$pretested == 1, stats::rnorm(nrow(d), 50, 10), NA)
    d$post <- stats::rnorm(nrow(d), 50, 10)
    d
  })
  four <- suppressWarnings(fit_solomon_glm(
    post, condition, pretested, pre, control = "Control", data = d,
    contrasts = list(Mixed = c(Control = -1, A = 1, B = 0.5, C = -0.5), Plain = c(Control = -1, A = 1))
  ))
  rows <- panel_b(plot_solomon_estimation(four, pretest_effects = FALSE))
  mixed <- rows$comparison == "Mixed"
  expect_identical(sum(mixed), 4L)
  expect_true(all(rows$colour[mixed] == "black"))
  expect_true(all(rows$colour[!mixed] == .solomon_palette(c("Control", "A", "B", "C"))[["A"]]))
})


test_that("the thick bar and the outcome are those of equivalence_solomon() (test 4)", {

  fit <- est_glm()
  p <- plot_solomon_estimation(fit, bounds = c(-4, 6))
  thick <- layer_of(p, "GeomLinerange", "tost.low")[[1]]$data
  tost <- equivalence_solomon(fit, bounds = c(-4, 6))
  expect_equal(c(thick$tost.low, thick$tost.high), c(tost$conf.low, tost$conf.high), tolerance = 1e-12)
  row <- panel_b(p)
  expect_match(row$right[row$contrast == "Pretest x Treatment"], paste0("]: ", tost$outcome), fixed = TRUE)
  band <- layer_of(p, "GeomRect", "tost.low")[[1]]$data
  expect_equal(c(band$xmin, band$xmax), c(-4, 6))

  six <- est_mai()
  thick <- layer_of(plot_solomon_estimation(six, bounds = 0.3, alpha = 0.1), "GeomLinerange",
                    "tost.low")[[1]]$data
  for (i in 1:2) {
    tost <- equivalence_solomon(six, bounds = 0.3, alpha = 0.1,
                                comparison = c("RP vs Control", "GS vs Control")[i])
    expect_equal(c(thick$tost.low[i], thick$tost.high[i]), c(tost$conf.low, tost$conf.high),
                 tolerance = 1e-12)
  }
})


test_that("a row at leverage 1 is a hollow point, named in the caption (test 7)", {

  d <- est_data()
  d$y_pre[which(d$pretested == 1)[1]] <- NA
  fit <- est_glm(missing_pretest = "indicator", data = d)
  p <- plot_solomon_estimation(fit)
  rows <- panel_b(p)
  none <- !is.finite(rows$conf.low)
  expect_equal(sum(none), 3L)
  expect_true(all(rows$fill[none] == "white"))
  expect_false(any(rows$fill[!none] == "white"))
  expect_true(all(grepl("no interval (HC3: leverage 1)", rows$right[none], fixed = TRUE)))
  expect_match(flat(p$labels$caption), "No interval, as the HC3 standard error is undefined", fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), "Pretest main effect: 2.45, no interval", fixed = TRUE)
})


test_that("the marks are on the contrasts that .warn_link_scale() warns of (test 9)", {
  skip_on_cran()

  d <- est_data()
  fits <- list(
    logit = suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d)),
    log = suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson(), data = d)),
    no_pretest = suppressWarnings(fit_solomon_glm(passed, treat, pretested, family = binomial(), data = d)),
    identity = est_glm()
  )
  marked <- lapply(fits, function(fit) {
    rows <- panel_b(expect_no_warning(plot_solomon_estimation(fit)))
    warned <- vapply(rows$contrast, function(x) {
      tryCatch({ .warn_link_scale(fit, x); FALSE }, warning = function(w) TRUE)
    }, NA)
    expect_identical(grepl("\u00a7", rows$left, fixed = TRUE), unname(warned))
    rows$contrast[warned]
  })
  expect_setequal(marked$logit, c(.solomon_pretest_order, "Pretest x Treatment"))
  expect_setequal(marked$log, .solomon_pretest_order)
  expect_length(c(marked$no_pretest, marked$identity), 0L)
  # With bounds, the warning of equivalence_solomon().
  expect_warning(plot_solomon_estimation(fits$logit, bounds = 1), class = "solomonR_noncollapsible_warning")
})


test_that("the panel of a link scale has the observed scores and no bars", {

  d <- est_data()
  fit <- suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson(), data = d))
  p <- plot_solomon_estimation(fit)
  expect_setequal(panel_points(p)$x, d$visits)
  expect_length(layer_of(p, "GeomSegment", "bar"), 0L)
  expect_match(flat(p$labels$caption), "No bar: the model's values are on the scale of the log link.",
               fixed = TRUE)
  binary <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d))
  p <- plot_solomon_estimation(binary)
  expect_null(panel_points(p))
  cells <- panel_a(p)
  for (i in 1:4) {
    k <- d$treat == cells$treat[i] & d$pretested == cells$pretested[i]
    expect_equal(cells$mean[i], mean(d$passed[k]))
    expect_match(cells$right[i], sprintf("%d/%d", sum(d$passed[k]), sum(k)), fixed = TRUE)
  }
})


# Data whose pretested participants without a pretest (six of them, in both
# conditions) all have the outcome `value`.
alike <- function(d, outcome, value) {
  d[[outcome]][d$pretested == 1 & is.na(d$y_pre)] <- value
  d
}
pretest_rows <- c("Pretest effect | treated", "Pretest effect | control", "Pretest main effect")

# The figure of a default fit whose participants kept without a pretest share
# an outcome. The model has no adjusted means for the pretested groups, which
# plot_sensitization() draws and this figure does not. Panel B has the
# treatment contrasts, which are those of the fit that drops the
# participants (`dropped`), whose figure was the default one before (#142).
expect_drawn_without_means <- function(fit, dropped, info) {
  expect_identical(fit$missing_pretest, "indicator", info = info)
  expect_error(plot_sensitization(fit), class = "solomonR_missing_pretest_separation_error", info = info)
  p <- plot_solomon_estimation(fit)
  former <- panel_b(plot_solomon_estimation(dropped, pretest_effects = FALSE))
  rows <- panel_b(p)
  expect_identical(rows$label, former$label, info = info)
  for (column in c("estimate", "conf.low", "conf.high", "p.value")) {
    expect_equal(rows[[column]], former[[column]], tolerance = 1e-5, info = paste(info, column))
  }
  expect_length(layer_of(p, "GeomSegment", "bar"), 0L)
  caption <- flat(p$labels$caption)
  expect_match(caption, "No bar: the model's values are", fixed = TRUE, info = info)
  expect_match(caption, "Not estimated by this fit: Pretest effect |", fixed = TRUE, info = info)
  # The groups' counts have the participants kept.
  n <- stats::nobs(fit$model)
  expect_equal(n - stats::nobs(dropped$model), sum(fit$n_missing_pretest), info = info)
  expect_match(caption, sprintf("Analyzed: all %d.", n), fixed = TRUE, info = info)
  expect_match(caption, sprintf("%d pretested participants", sum(fit$n_missing_pretest)), fixed = TRUE,
               info = info)
  expect_no_error(ggplot2::ggplotGrob(p))
  p
}


test_that("a logistic fit whose participants kept without a pretest share an outcome is drawn (#142)", {

  local_figure_device(7, 7)
  for (value in 0:1) {
    d <- alike(lost_pretests(), "passed", value)
    fit <- function(...) {
      suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d, ...))
    }
    kept <- fit()
    p <- expect_drawn_without_means(kept, fit(missing_pretest = "drop"), info = paste("outcome", value))
    cells <- panel_a(p)
    for (i in 1:4) {
      k <- d$treat == cells$treat[i] & d$pretested == cells$pretested[i]
      expect_match(cells$right[i], sprintf("%d/%d", sum(d$passed[k]), sum(k)), fixed = TRUE)
    }
    # On the outcome's scale every contrast is defined, and the bars are the
    # risks of marginal_solomon().
    m <- suppressWarnings(marginal_solomon(kept, method = "delta"))
    p <- plot_solomon_estimation(kept, marginal = m)
    table <- m$effects[m$effects$scale == "Risk difference", ]
    rows <- panel_b(p)
    expect_setequal(rows$contrast, table$contrast)
    expect_true(all(pretest_rows %in% rows$contrast))
    expect_identical(rows$estimate, table$estimate[match(rows$contrast, table$contrast)])
    cells <- panel_a(p)
    expect_equal(cells$bar, m$risks$risk[match(paste(cells$treat, cells$pretested),
                                               paste(m$risks$treat, m$risks$pretested))])
    expect_true(all(is.finite(cells$bar)))
  }
})


test_that("a count fit whose participants kept without a pretest all have a count of 0 is drawn (#142)", {

  local_figure_device(7, 7)
  d <- alike(lost_pretests(), "visits", 0)
  fit <- function(...) {
    suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson(), data = d, ...))
  }
  kept <- fit()
  p <- expect_drawn_without_means(kept, fit(missing_pretest = "drop"), info = "counts")
  expect_equal(sort(panel_points(p)$x), sort(d$visits))
  m <- suppressWarnings(marginal_solomon(kept))
  p <- plot_solomon_estimation(kept, marginal = m)
  table <- m$effects[m$effects$scale == "Rate difference", ]
  rows <- panel_b(p)
  expect_setequal(rows$contrast, table$contrast)
  expect_true(all(pretest_rows %in% rows$contrast))
  expect_identical(rows$estimate, table$estimate[match(rows$contrast, table$contrast)])
  cells <- panel_a(p)
  expect_equal(cells$bar, m$rates$rate[match(paste(cells$treat, cells$pretested),
                                             paste(m$rates$treat, m$rates$pretested))])
  expect_true(all(is.finite(cells$bar)))
})


test_that("so is one with several treatments, binary or of counts (#142)", {

  local_figure_device(7, 12)
  d <- mai2020[!is.na(mai2020$post_behavior), ]
  lost <- which(d$pretested == 1 & !is.na(d$pre_behavior))[c(5, 20, 40, 60)]
  d$pre_behavior[lost] <- NA
  d$often <- as.integer(d$post_behavior > stats::median(d$post_behavior))
  d$times <- round(d$post_behavior)
  d$often[lost] <- 0L
  d$times[lost] <- 0
  for (outcome in c("often", "times")) {
    d$y <- d[[outcome]]
    family <- if (outcome == "often") stats::binomial() else stats::poisson()
    fit <- function(...) {
      suppressWarnings(fit_solomon_glm(y, condition, pretested, pre_behavior, control = "Control",
                                       family = family, data = d, ...))
    }
    kept <- fit()
    p <- expect_drawn_without_means(kept, fit(missing_pretest = "drop"), info = outcome)
    expect_match(flat(p$labels$caption), "Pretest main effect (all).", fixed = TRUE)
  }
})


test_that("a Gamma fit and a linear fit with a log link are drawn as counts are", {

  # Row "Gamma, non-identity gaussian links" of section 4.4 of the record.
  d <- est_data()
  cases <- list(
    list(stats::Gamma("log"), "log link", "log ratio of means"),
    list(stats::Gamma("inverse"), "inverse link", "inverse link"),
    list(stats::gaussian("log"), "log link", "log ratio of means")
  )
  for (case in cases) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, family = case[[1]], data = d))
    p <- plot_solomon_estimation(fit)
    expect_setequal(panel_points(p)$x, d$y_post)
    expect_length(layer_of(p, "GeomSegment", "bar"), 0L)
    caption <- flat(p$labels$caption)
    expect_match(caption, sprintf("No bar: the model's values are on the scale of the %s.", case[[2]]),
                 fixed = TRUE)
    expect_match(p$labels$x, case[[3]], fixed = TRUE)
    rows <- panel_b(p)
    expect_identical(rows$estimate, fit$effects$estimate[match(rows$contrast, fit$effects$contrast)])
    # The marks are those of .warn_link_scale(), as in the test of it above.
    flagged <- c(.solomon_pretest_order, if (case[[1]]$link == "inverse") "Pretest x Treatment")
    expect_setequal(rows$contrast[grepl("\u00a7", rows$left, fixed = TRUE)], flagged)
  }
})


test_that("on the identity link the reason for no bar is not the scale", {

  d <- est_data()
  fits <- list(
    list(suppressWarnings(fit_solomon_glm(passed, treat, pretested, family = binomial("identity"), data = d)),
         "No bar: the model's value for each group is its observed proportion."),
    list(suppressWarnings(fit_solomon_glm(visits, treat, pretested, family = poisson("identity"), data = d)),
         "No bar: the model's value for each group is the mean of its scores."),
    list(suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson("identity"), data = d)),
         "No bar: the model's values are adjusted, and the scores drawn are not.")
  )
  for (i in seq_along(fits)) {
    fit <- fits[[i]][[1]]
    p <- plot_solomon_estimation(fit)
    expect_match(flat(p$labels$caption), fits[[i]][[2]], fixed = TRUE)
    # What the sentence says of the model.
    cells <- .solomon_cell_table(fit)
    same <- isTRUE(all.equal(cells$mean, cells$adjusted, tolerance = 1e-6))
    expect_identical(same, i < 3L)
  }
})


test_that("the title and the alternative text of panel A say what it draws", {
  skip_on_cran()

  d <- est_data()
  counts <- suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson(), data = d))
  m <- marginal_solomon(counts, method = "delta")
  shown <- function(...) {
    p <- plot_solomon_estimation(...)
    lead <- sub(", and the estimates with their intervals.*$", "", ggplot2::get_alt_text(p))
    c(levels(p$layers[[1]]$data$panel)[1], sub("^Solomon estimation plot in two panels: ", "", lead),
      if (is.null(panel_points(p))) "no points" else "points")
  }
  expect_identical(shown(est_glm()),
                   c("A  Participants, as the model compares them",
                     "the participants analyzed, around the adjusted mean of each group", "points"))
  expect_identical(shown(est_glm(), show_individuals = FALSE),
                   c("A  Adjusted mean of each group", "the adjusted mean of each group", "no points"))
  # Without a pretest or covariates nothing is adjusted.
  plain <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_identical(shown(plain)[2], "the participants analyzed, around the mean of each group")
  expect_identical(shown(plain, show_individuals = FALSE),
                   c("A  Mean of each group", "the mean of each group", "no points"))
  expect_identical(shown(counts)[c(1, 3)], c("A  Observed scores of the participants analyzed", "points"))
  expect_identical(shown(counts, show_individuals = FALSE),
                   c("A  Observed mean of each group", "the observed mean of each group", "no points"))
  expect_identical(shown(counts, marginal = m)[c(1, 3)],
                   c("A  Observed counts, with the rates of marginal_solomon()", "points"))
  expect_identical(shown(counts, marginal = m, show_individuals = FALSE),
                   c("A  Rates of marginal_solomon()", "the rate of each group from marginal_solomon()",
                     "no points"))
})


test_that("`marginal` puts both panels on the outcome's scale (tests 1 and 8)", {
  skip_on_cran()

  d <- est_data()
  fit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d))
  clustered <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(),
                                                robust = "CR2", cluster = site, data = d))
  counts <- suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson(),
                                             exposure = days, data = d))
  cases <- list(
    delta = list(fit, marginal_solomon(fit, method = "delta")),
    bootstrap = list(fit, suppressWarnings(marginal_solomon(fit, method = "bootstrap", R = 99, seed = 1980620))),
    cluster_summary = list(clustered, suppressWarnings(marginal_solomon(clustered, method = "cluster_summary"))),
    count = list(counts, marginal_solomon(counts))
  )
  captions <- list()
  for (name in names(cases)) {
    m <- cases[[name]][[2]]
    p <- plot_solomon_estimation(cases[[name]][[1]], marginal = m)
    rows <- panel_b(p)
    table <- m$effects[m$effects$scale %in% c("Risk difference", "Rate difference"), ]
    table <- table[is.finite(table$estimate), ]
    expect_setequal(rows$contrast, table$contrast)
    table <- table[match(rows$contrast, table$contrast), ]
    expect_identical(rows$estimate, table$estimate, info = name)
    expect_identical(rows$conf.low, table$conf.low, info = name)
    cells <- panel_a(p)
    value <- .marginal_cells(m)
    expect_equal(cells$bar, value$value[match(paste(cells$treat, cells$pretested),
                                              paste(value$treat, value$pretested))], info = name)
    expect_false(any(grepl("\u00a7", rows$left, fixed = TRUE)), info = name)
    captions[[name]] <- flat(p$labels$caption)
    if (name == "bootstrap") {
      expect_match(levels(rows$panel)[2], "with 95% bootstrap percentile intervals", fixed = TRUE)
    }
    if (name == "count") {
      expect_equal(sort(panel_points(p)$x), sort(d$visits / d$days), tolerance = 1e-12)
      expect_match(p$labels$x, "Count per unit of exposure", fixed = TRUE)
    }
    if (name == "cluster_summary") {
      # The diamonds are the clusters' proportions, and their mean the bar.
      diamonds <- Filter(function(l) identical(l$aes_params$shape, 5), p$layers)[[1]]$data
      expect_equal(as.numeric(tapply(diamonds$x, diamonds$id, mean)[as.character(cells$id)]), cells$bar)
    }
  }
  expect_match(captions$delta, "delta-method intervals from the fit's covariance (HC3", fixed = TRUE)
  # One wording for each kind of interval (U5).
  expect_match(captions$bootstrap, "B: 95% bootstrap percentile intervals;", fixed = TRUE)
  for (name in c("delta", "cluster_summary", "count")) {
    expect_match(captions[[name]], "B: 95% confidence intervals;", fixed = TRUE)
  }
  # The fit estimates the pretest effects; the cluster summaries do not give them.
  expect_true(all(is.finite(clustered$effects$estimate)))
  expect_match(captions$cluster_summary, paste("Not in the result of marginal_solomon(): Pretest effect | treated,",
                                               "Pretest effect | control, and Pretest main effect."), fixed = TRUE)
  expect_no_match(captions$cluster_summary, "Not estimated by this fit", fixed = TRUE)
  expect_match(captions$bootstrap, "99 cell-stratified resamples", fixed = TRUE)
  expect_match(captions$bootstrap, "does not invert the percentile interval", fixed = TRUE)
  expect_match(captions$cluster_summary, "with no adjustment for the pretest or covariates", fixed = TRUE)
  # The reference distribution of its intervals.
  df <- cases$cluster_summary[[2]]$effects$df
  expect_true(any(is.finite(df)))
  expect_match(captions$cluster_summary, paste0("or covariates; ", .reference_label(df), "."), fixed = TRUE)
})


test_that("`marginal` is checked at its own pretest center", {

  # Missing posttests, so that the two centers differ.
  d <- est_data()
  d$passed[which(d$pretested == 1)[seq(2, by = 7, length.out = 7)]] <- NA
  fit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d))
  results <- lapply(c("analyzed", "observed"), function(center) {
    marginal_solomon(fit, method = "delta", pretest_center = center)
  })
  risks <- lapply(results, function(m) m$risks$risk)
  expect_false(isTRUE(all.equal(risks[[1]], risks[[2]])))
  for (i in 1:2) {
    expect_setequal(panel_a(plot_solomon_estimation(fit, marginal = results[[i]]))$bar, risks[[i]])
  }
})


test_that("cluster means are open diamonds, and the clusters are counted", {

  d <- est_data()
  p <- plot_solomon_estimation(est_glm(robust = "CR2", cluster = site, data = d))
  diamonds <- Filter(function(l) identical(l$aes_params$shape, 5), p$layers)[[1]]$data
  expect_equal(nrow(diamonds), length(unique(d$site)))
  points <- panel_points(p)
  expect_equal(sort(diamonds$x), sort(as.numeric(tapply(points$x, points$cluster, mean))))
  expect_true(all(grepl("^5 clusters, n = 30", panel_a(p)$right)))
  # Each row has its own df.
  rows <- panel_b(p)
  expect_true(all(grepl(", df [0-9.]+$", rows$right)))
  expect_false(any(grepl("df", panel_b(plot_solomon_estimation(est_glm()))$right, fixed = TRUE)))
})


test_that("a fit of summary data shows each group's mean and standard deviation", {

  p <- plot_solomon_estimation(est_summary())
  cells <- panel_a(p)
  k <- match(paste(cells$treat, cells$pretested), paste(lana1959$treat, lana1959$pretested))
  expect_equal(cells$mean, lana1959$mean[k])
  expect_equal(cells$sd, lana1959$sd[k])
  expect_equal(cells$n, lana1959$n[k])
  expect_null(panel_points(p))
  expect_match(flat(p$labels$caption), "Not estimated by this fit: Pretest effect | treated and Pretest",
               fixed = TRUE)
  expect_match(flat(p$labels$caption), "pooled-variance t tests", fixed = TRUE)
})


test_that("the figure draws no random numbers (test 10)", {
  skip_on_cran()

  d <- est_data()
  fit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d))
  boot <- suppressWarnings(marginal_solomon(fit, method = "bootstrap", R = 99, seed = 1980621))
  set.seed(1980622)
  before <- .Random.seed
  first <- plot_solomon_estimation(est_glm())
  plot_solomon_estimation(fit, marginal = boot)
  expect_identical(.Random.seed, before)
  # So two calls draw the same.
  expect_identical(panel_points(first)$yy, panel_points(plot_solomon_estimation(est_glm()))$yy)
})


test_that("fits and arguments that it cannot draw are refused by class (test 11)", {

  refused <- function(expr, class) {
    err <- expect_error(expr, class = class)
    expect_s3_class(err, "solomonR_estimation_plot_error")
    conditionMessage(err)
  }
  fake <- function(class) structure(list(), class = class)
  unsupported <- "solomonR_unsupported_fit_error"
  expect_match(refused(plot_solomon_estimation(fake("solomon_sem")), unsupported), "plot_solomon_effects()",
               fixed = TRUE)
  expect_match(refused(plot_solomon_estimation(fake("solomon_classic")), unsupported), "plot_classic_flow()",
               fixed = TRUE)
  for (class in c("solomon_mmrm", "solomon_mi", "solomon_1949", "lm")) {
    refused(plot_solomon_estimation(fake(class)), unsupported)
  }

  d <- est_data()
  fit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d))
  m <- marginal_solomon(fit, method = "delta")
  bounds <- "solomonR_bounds_error"
  refused(plot_solomon_estimation(fit, bounds = 0.1, marginal = m), bounds)
  refused(plot_solomon_estimation(est_summary(), bounds = 3), bounds)
  one <- d
  one$y_pre[which(d$pretested == 1)[1]] <- NA
  ratio <- marginal_solomon(fit, method = "delta", scale = "ratio")
  refused(plot_solomon_estimation(fit, marginal = ratio), "solomonR_marginal_scale_error")

  # Another fit's result: of the same groups without the pretest, of the same
  # model with another covariance, of another outcome family.
  mismatch <- "solomonR_marginal_mismatch_error"
  unadjusted <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, family = binomial(), data = d))
  plain <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(),
                                            robust = "none", data = d))
  refused(plot_solomon_estimation(unadjusted, marginal = m), mismatch)
  refused(plot_solomon_estimation(plain, marginal = m), mismatch)
  refused(plot_solomon_estimation(est_glm(), marginal = m), mismatch)
  refused(plot_solomon_estimation(fit, marginal = fit), mismatch)

  expect_error(plot_solomon_estimation(est_glm(), alpha = 0.6), "alpha")
  expect_error(plot_solomon_estimation(est_glm(), bounds = c(1, 2)), "lower < 0 < upper")
  expect_error(plot_solomon_estimation(est_glm(), pretest_effects = NA), "pretest_effects")
  expect_error(plot_solomon_estimation(est_glm(), show_individuals = "no"), "show_individuals")
})


test_that("the arguments are in the order of the record, and positions work (D16)", {

  expect_identical(names(formals(plot_solomon_estimation)),
                   c("fit", "bounds", "alpha", "marginal", "pretest_effects", "show_individuals"))
  fit <- est_glm()
  by_place <- plot_solomon_estimation(fit, 5, 0.1, NULL, FALSE, FALSE)
  by_name <- plot_solomon_estimation(fit, bounds = 5, alpha = 0.1, pretest_effects = FALSE,
                                     show_individuals = FALSE)
  expect_identical(by_place$labels$caption, by_name$labels$caption)
  expect_null(panel_points(by_name))
  # Without points the bars stay, and the caption says where they are.
  expect_equal(panel_a(by_name)$bar, panel_a(plot_solomon_estimation(fit))$bar)
  expect_match(flat(by_name$labels$caption), "Bars: the model's adjusted means, pretested groups at the mean",
               fixed = TRUE)
})


test_that("no label has a negative zero, and rounding is explained where it shows (test 13)", {
  skip_on_cran()

  d <- solomon_example
  # Equal effects: Pretest x Treatment is 0, up to rounding error.
  d$y_post <- ave(d$y_post, d$treat, d$pretested, FUN = function(y) y - mean(y)) + 50 + 3 * d$treat
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, data = d))
  p <- plot_solomon_estimation(fit)
  text <- c(panel_b(p)$left, panel_b(p)$right, ggplot2::get_alt_text(p))
  expect_no_match(paste(text, collapse = " "), "\u22120\\.0+([^0-9]|$)")
  expect_match(panel_b(p)$right[panel_b(p)$contrast == "Pretest x Treatment"], "^0\\.00 ")

  # The sentence on rounding, exactly when a printed identity is off.
  off <- function(fit) {
    p <- plot_solomon_estimation(fit)
    rows <- panel_b(p)
    each <- vapply(which(rows$contrast == "Pretest x Treatment"), function(i) {
      total <- as.numeric(gsub("\u2212", "-", sub(" .*", "", rows$right[i])))
      sums <- regmatches(rows$left[i], gregexpr("(\u2212?[0-9.]+) \u2212 (\u2212?[0-9.]+)", rows$left[i]))[[1]]
      any(vapply(strsplit(sums, " \u2212 ", fixed = TRUE), function(s) {
        s <- as.numeric(gsub("\u2212", "-", s))
        abs(s[1] - s[2] - total) > 1e-6
      }, NA))
    }, NA)
    list(off = any(each), says = grepl("Each identity is exact", flat(p$labels$caption), fixed = TRUE))
  }
  seen <- lapply(list(est_glm(), est_mai(), est_glm(data = solomon_demo), est_summary(),
                      est_glm(covariates = "age", data = est_data())), off)
  for (each in seen) expect_identical(each$says, each$off)
  expect_true(any(vapply(seen, `[[`, NA, "off")))
  expect_false(all(vapply(seen, `[[`, NA, "off")))
})


test_that("the caption says that the intervals are not adjusted, for each procedure", {
  skip_on_cran()

  # An interval at level 1 - .05 / m does match the Bonferroni p, so the
  # caption cannot say that none does.
  for (adjust in c("holm", "bonferroni")) {
    caption <- flat(plot_solomon_estimation(est_mai(adjust = adjust))$labels$caption)
    expect_match(caption, "across the 2 treatments. The intervals are not adjusted.", fixed = TRUE)
  }
  expect_no_match(flat(plot_solomon_estimation(est_mai(adjust = "none"))$labels$caption), "not adjusted",
                  fixed = TRUE)
})


test_that("the alternative text gives every row, the test, and the pattern (test 15)", {

  fit <- est_glm(data = solomon_demo)
  p <- plot_solomon_estimation(fit, bounds = 5)
  alt <- ggplot2::get_alt_text(p)
  rows <- panel_b(p)
  for (i in seq_len(nrow(rows))) expect_match(alt, paste0(rows$label[i], ": "), fixed = TRUE)
  expect_match(alt, "Treatment | pretested: 6.27, 95% CI 1.17 to 11.37;", fixed = TRUE)
  expect_match(alt, "Equivalence test of Pretest x Treatment: inconclusive.", fixed = TRUE)
  excludes <- rows$label[rows$conf.low > 0 | rows$conf.high < 0]
  expect_gt(length(excludes), 0L)
  expect_match(alt, paste0("Intervals that exclude zero: ", paste(excludes, collapse = ", "), "."), fixed = TRUE)

  # Intervals below zero exclude it too: the same data with the posttest reversed.
  below <- plot_solomon_estimation(est_glm(data = transform(solomon_demo, y_post = -y_post)))
  rows <- panel_b(below)
  expect_setequal(rows$label[rows$conf.high < 0], excludes)
  expect_false(any(rows$conf.low > 0))
  expect_match(ggplot2::get_alt_text(below),
               paste0("Intervals that exclude zero: ", paste(excludes, collapse = ", "), "."), fixed = TRUE)
})


test_that("the alternative text names every kind of mark in panel A", {

  d <- est_data()
  lead <- function(...) {
    alt <- ggplot2::get_alt_text(plot_solomon_estimation(...))
    sub("^Solomon estimation plot in two panels: (.*), and the estimates with their intervals\\..*$", "\\1", alt)
  }
  binary <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(),
                                             robust = "CR2", cluster = site, data = d))
  risks <- marginal_solomon(binary, method = "delta")
  clusters <- "the proportion of each cluster"
  expect_identical(lead(binary), paste("the observed proportion of each group, with", clusters))
  expect_identical(lead(binary, marginal = risks),
                   paste("the observed proportion of each group, with its risk from marginal_solomon() and",
                         clusters))
  counts <- suppressWarnings(fit_solomon_glm(visits, treat, pretested, y_pre, family = poisson(), data = d))
  rates <- marginal_solomon(counts, method = "delta")
  scores <- "the observed scores of the participants analyzed"
  expect_identical(lead(counts), scores)
  expect_identical(lead(counts, marginal = rates),
                   paste0(scores, ", with the rate of each group from marginal_solomon()"))
  kept <- est_glm(robust = "CR2", cluster = site, missing_pretest = "indicator", data = lost_pretests())
  expect_identical(lead(kept),
                   paste("the participants analyzed, around the adjusted mean of each group, with the mean",
                         "of each cluster and a circle around each participant kept without a pretest"))
})


test_that("before ggplot2 4.0.0 the panels have the same height (test 16)", {
  skip_on_cran()

  skip_if(utils::packageVersion("ggplot2") < "4.0.0")
  fit <- est_glm()
  expect_true(plot_solomon_estimation(fit)$facet$params$space_free$y)
  # facet_wrap() of 3.5 stops at an argument `space`.
  local_mocked_bindings(.facet_space = function() FALSE)
  p <- plot_solomon_estimation(fit)
  expect_false(isTRUE(p$facet$params$space_free$y))
  local_figure_device(7, 7)
  expect_no_error(ggplot2::ggplotGrob(p))
})


test_that("the figure is a ggplot with no data of its own, and says how high it is", {

  p <- plot_solomon_estimation(est_glm())
  expect_s3_class(p, "ggplot")
  expect_length(p$data, 0L)
  height <- attr(p, "height_in")
  expect_true(is.numeric(height) && length(height) == 1L && height > 5 && height < 8)
  expect_gt(attr(plot_solomon_estimation(est_mai()), "height_in"), height)
  expect_lt(attr(plot_solomon_estimation(est_glm(), pretest_effects = FALSE), "height_in"), height)
})


# The numbers on the x axes of a figure as it is drawn, 7 inches wide, read
# from an uncompressed PDF file: the panel, from the top, and the left and the
# right end of each in inches, without the spaces around it.
drawn_numbers <- function(p) {
  file <- withr::local_tempfile(fileext = ".pdf")
  grDevices::pdf(file, width = 7, height = attr(p, "height_in"), compress = FALSE, useKerning = FALSE)
  print(p)
  grDevices::dev.off()
  # A text is a line such as "/F2 1 Tf 10 0 0 10 121.41 118.52 Tm (-5) Tj".
  number <- "^.* Tf .* ([0-9.]+) ([0-9.]+) Tm \\(([^0-9A-Za-z)]*)([0-9.]+)[^0-9A-Za-z)]*\\) Tj$"
  lines <- readLines(file, warn = FALSE)
  lines <- lines[grepl(number, lines, useBytes = TRUE)]
  part <- function(i) sub(number, paste0("\\", i), lines, useBytes = TRUE)
  local_figure_device(7, 7)
  before <- vapply(part(3), nchar, 1L, type = "bytes", USE.NAMES = FALSE) - 1L
  x <- as.numeric(part(1)) / 72 + text_extent("\u00a0", 9.6)[1, ]
  width <- text_extent(paste0(ifelse(before > 0, "\u2212", ""), part(4)), 9.6)[1, ]
  y <- as.numeric(part(2))
  d <- data.frame(panel = match(y, sort(unique(y), decreasing = TRUE)), left = x, right = x + width)
  d[order(d$panel, d$left), ]
}

test_that("the numbers of the axes have minus signs and do not run into each other", {
  skip_on_cran()

  p <- plot_solomon_estimation(est_glm())
  numbers <- lapply(ggplot2::ggplot_build(p)$layout$panel_params, function(x) {
    trimws(x$x$get_labels()[!is.na(x$x$get_breaks())], whitespace = "\u00a0")
  })
  expect_identical(numbers[[2]], c("\u22125", "0", "5"))
  # All of them are drawn where there is room.
  expect_equal(as.integer(table(drawn_numbers(p)$panel)), lengths(numbers))

  # Five digits beside long text: fewer, with a space between them.
  d <- mai2020
  d$post <- d$post_behavior * 20000
  d$pre <- d$pre_behavior * 20000
  d$site <- paste(d$condition, d$pretested, seq_len(nrow(d)) %% 6)
  fit <- suppressWarnings(fit_solomon_glm(post, condition, pretested, pre, control = "Control",
                                          robust = "CR2", cluster = site, data = d))
  p <- plot_solomon_estimation(fit)
  breaks <- vapply(ggplot2::ggplot_build(p)$layout$panel_params, function(x) {
    sum(!is.na(x$x$get_breaks()))
  }, 1L)
  drawn <- drawn_numbers(p)
  shown <- as.integer(table(drawn$panel))
  expect_true(all(shown >= 2L & shown <= breaks) && any(shown < breaks))
  gaps <- unlist(lapply(split(drawn, drawn$panel), function(x) x$left[-1] - x$right[-nrow(x)]))
  expect_gt(min(gaps), 0.05)
})


test_that("at its height every row has its place, 7 inches wide (test 14)", {
  skip_on_cran()

  d <- est_data()
  names5 <- c("Waiting-list control", "Mindfulness-based stress reduction", "Pharmacotherapy",
              "Brief advice", "Exercise", "Psychoeducation")
  d5 <- expand.grid(i = 1:8, condition = names5, pretested = 0:1, stringsAsFactors = FALSE)
  d5$pre <- ifelse(d5$pretested == 1, 50 + (seq_len(nrow(d5)) * 7) %% 11, NA)
  d5$post <- 50 + 2 * match(d5$condition, names5) + (seq_len(nrow(d5)) * 5) %% 13
  k5 <- suppressWarnings(fit_solomon_glm(post, condition, pretested, pre, control = names5[1], data = d5))
  binary <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(), data = d))
  figures <- list(
    plot_solomon_estimation(est_glm(), bounds = 5), plot_solomon_estimation(est_mai()),
    plot_solomon_estimation(est_mai(contrasts = "pairwise"), pretest_effects = FALSE),
    plot_solomon_estimation(k5), plot_solomon_estimation(k5, pretest_effects = FALSE),
    plot_solomon_estimation(est_glm(robust = "CR2", cluster = site, data = d)),
    plot_solomon_estimation(binary), plot_solomon_estimation(est_summary())
  )
  for (p in figures) {
    height <- attr(p, "height_in")
    expect_latin1_text(p, c(7, height))
    local_figure_device(7, height)
    expect_figure_text_fits(p, c(7, height))
    scale <- p$scales$get_scales("y")
    rows <- panel_b(p)
    # The inches of a unit of the rows, from the height left for the panels.
    grob <- ggplot2::ggplotGrob(p)
    panels <- grob$layout[grepl("^panel", grob$layout$name), ]
    fixed <- sum(grid::convertHeight(grob$heights, "in", valueOnly = TRUE))
    built <- ggplot2::ggplot_build(p)$layout$panel_params
    span <- sum(vapply(built, function(x) diff(x$y.range), 1))
    unit <- (height - fixed) / span
    lines <- function(x) lengths(strsplit(paste0(x, " "), "\n", fixed = TRUE))
    line <- .estimation_label_size * 1.2 * 0.95 / 72
    each <- function(left, right, at) {
      at <- at * unit
      half <- pmax(lines(left), lines(right)) * line / 2
      o <- order(-at)
      gap <- (at - half)[o][-length(o)] - (at + half)[o][-1]
      expect_gt(min(gap), -0.02)
    }
    a <- panel_a(p)
    each(a$left, a$right, a$at)
    headings <- layer_of(p, "GeomText", "text")[[1]]$data
    b_at <- c(rows$at, headings$at, max(headings$at) + 1)
    each(c(rows$left, rep("x", nrow(headings) + 1)), c(rows$right, rep("x", nrow(headings) + 1)), b_at)
  }
})
