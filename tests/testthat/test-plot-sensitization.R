example_fit <- function(...) {
  with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre, ...))
}

contrast_vectors <- function(fit) {
  cn <- names(stats::coef(fit$model))
  zero <- stats::setNames(numeric(length(cn)), cn)
  ate <- zero; ate[c("treat", "treat:pretested")] <- c(1, 0.5)
  int <- zero; int["treat:pretested"] <- 1
  pre <- zero; pre[c("treat", "treat:pretested")] <- c(1, 1)
  un <- zero; un["treat"] <- 1
  rbind(
    "ATE (avg over pretest)" = ate,
    "Pretest x Treatment" = int,
    "Treatment | pretested" = pre,
    "Treatment | unpretested" = un
  )
}

adjusted_difference <- function(p) {
  d <- p$data
  cell <- function(t, c) d$estimate[d$treatment == t & d$condition == c]
  (cell("Treatment", "Pretested") - cell("Control", "Pretested")) -
    (cell("Treatment", "Unpretested") - cell("Control", "Unpretested"))
}

clustered_example <- function() {
  d <- solomon_example
  d$site <- rep(seq_len(12), length.out = nrow(d))
  d
}


test_that("the linear-combination helper reproduces the fitted contrasts exactly", {

  d <- clustered_example()
  fits <- list(
    none = example_fit(robust = "none"),
    hc3 = example_fit(robust = "HC3"),
    cr2 = with(d, fit_solomon_glm(y_post, treat, pretested, y_pre,
                                  robust = "CR2", cluster = site))
  )

  for (fit in fits) {
    L <- contrast_vectors(fit)
    combined <- .glm_linear_combination(fit, L)
    reported <- fit$effects[match(rownames(L), fit$effects$contrast), ]
    expect_equal(combined$estimate, reported$estimate, tolerance = 1e-10)
    expect_equal(combined$std.error, reported$std.error, tolerance = 1e-10)
    expect_equal(combined$df, reported$df, tolerance = 1e-8)
    expect_equal(combined$conf.low, reported$conf.low, tolerance = 1e-8)
    expect_equal(combined$conf.high, reported$conf.high, tolerance = 1e-8)
  }
})


test_that("adjusted means reproduce the fitted sensitization contrast", {
  skip_on_cran()

  d <- clustered_example()
  fits <- list(
    example_fit(robust = "none"),
    example_fit(robust = "HC3"),
    with(d, fit_solomon_glm(y_post, treat, pretested, y_pre, robust = "CR2", cluster = site))
  )

  withr::with_seed(26, {
    d$age <- stats::rnorm(nrow(d), 30, 5)
    d$site_type <- factor(sample(c("urban", "rural", "suburban"), nrow(d), replace = TRUE))
  })
  fits[[4]] <- with(d, fit_solomon_glm(y_post, treat, pretested, y_pre,
                                       covariates = data.frame(age = age)))
  fits[[5]] <- with(d, fit_solomon_glm(y_post, treat, pretested, y_pre,
                                       covariates = data.frame(site_type = site_type)))

  for (fit in fits) {
    p <- plot_sensitization(fit)
    sens <- fit$effects$estimate[fit$effects$contrast == "Pretest x Treatment"]
    expect_equal(adjusted_difference(p), sens, tolerance = 1e-10)
  }
})


test_that("pretested groups are evaluated at the mean pretest among the pretested", {

  fit <- example_fit()
  p <- plot_sensitization(fit)

  pre_mean <- mean(solomon_example$y_pre[solomon_example$pretested == 1])
  # The model's pretest is centered at that mean (#104).
  expect_equal(fit$pretest_mean, pre_mean)
  predicted <- stats::predict(
    fit$model,
    newdata = data.frame(treat = 1L, pretested = 1L, pre_obs = pre_mean - fit$pretest_mean)
  )
  plotted <- p$data$estimate[p$data$treatment == "Treatment" & p$data$condition == "Pretested"]
  expect_equal(plotted, unname(predicted), tolerance = 1e-10)

  predicted_un <- stats::predict(
    fit$model,
    newdata = data.frame(treat = 0L, pretested = 0L, pre_obs = 0)
  )
  plotted_un <- p$data$estimate[p$data$treatment == "Control" & p$data$condition == "Unpretested"]
  expect_equal(plotted_un, unname(predicted_un), tolerance = 1e-10)

  expect_match(p$labels$caption, sprintf("mean pretest \\(%s\\)", formatC(pre_mean, format = "f", digits = 2)))
})


test_that("the subtitle reports the fitted sensitization estimate and interval", {

  fit <- example_fit()
  p <- plot_sensitization(fit)
  sens <- fit$effects[fit$effects$contrast == "Pretest x Treatment", ]

  expected <- sprintf(
    "Pretest x Treatment: %s (95%% CI %s to %s)",
    formatC(sens$estimate, format = "f", digits = 2),
    formatC(sens$conf.low, format = "f", digits = 2),
    formatC(sens$conf.high, format = "f", digits = 2)
  )
  expected <- gsub("-", "\u2212", expected, fixed = TRUE)
  expect_equal(p$labels$subtitle, expected)
  expect_match(p$labels$caption, sprintf("t reference, %s df", fit$effects$df[1]))
})


test_that("equivalence bounds report the outcome of equivalence_solomon()", {

  fit <- example_fit()
  p <- plot_sensitization(fit, bounds = 5)
  tost <- equivalence_solomon(fit, bounds = 5)

  expect_match(p$labels$caption, "Equivalence test with bounds \u22125 to 5", fixed = TRUE)
  expect_match(p$labels$caption, tost$outcome, fixed = TRUE)
  expect_error(plot_sensitization(fit, bounds = c(2, 4)), "lower < 0 < upper")
})


test_that("observed cell means are overlaid for comparison", {

  fit <- example_fit()
  p <- plot_sensitization(fit)
  crosses <- cross_layers(p)
  expect_length(crosses, 1L)

  observed <- stats::aggregate(y_post ~ treat + pretested, data = solomon_example, FUN = mean)
  plotted <- crosses[[1]]$data
  plotted <- plotted[order(plotted$pretested, plotted$treat), ]
  observed <- observed[order(observed$pretested, observed$treat), ]
  expect_equal(plotted$y, observed$y_post)

  quiet <- plot_sensitization(fit, show_observed = FALSE)
  expect_length(cross_layers(quiet), 0L)
})


test_that("binomial fits are shown on the link scale with a normal reference", {

  d <- solomon_example
  d$passed <- as.integer(d$y_post > stats::median(d$y_post))
  expect_warning(
    fit <- with(d, fit_solomon_glm(passed, treat, pretested, y_pre, family = stats::binomial())),
    class = "solomonR_noncollapsible_warning"
  )
  p <- plot_sensitization(fit)

  expect_equal(p$labels$y, "Adjusted log odds")
  expect_match(p$labels$caption, "normal reference")
  sens <- fit$effects$estimate[fit$effects$contrast == "Pretest x Treatment"]
  expect_equal(adjusted_difference(p), sens, tolerance = 1e-10)
})


ml_fit <- function(inference) {
  with(solomon_example,
       fit_solomon_ml(y_post, treat, pretested, y_pre, inference = inference))
}

ml_contrast_vectors <- function() {
  rbind(
    "ATE (avg over pretest)" = c(bT = 1, bTP = 0.5),
    "Pretest x Treatment" = c(bT = 0, bTP = 1),
    "Treatment | pretested" = c(bT = 1, bTP = 1),
    "Treatment | unpretested" = c(bT = 1, bTP = 0)
  )
}


test_that("the ML linear-combination helper reproduces the fitted contrasts exactly", {

  for (inference in c("wald", "satterthwaite")) {
    fit <- ml_fit(inference)
    L <- ml_contrast_vectors()
    combined <- .ml_linear_combination(fit, L)
    reported <- fit$effects[match(rownames(L), fit$effects$contrast), ]
    expect_equal(combined$estimate, reported$estimate, tolerance = 1e-12)
    expect_equal(combined$std.error, reported$std.error, tolerance = 1e-12)
    expect_equal(combined$df, reported$df, tolerance = 1e-12)
    expect_equal(combined$conf.low, reported$conf.low, tolerance = 1e-12)
    expect_equal(combined$conf.high, reported$conf.high, tolerance = 1e-12)
  }
})


test_that("ML adjusted means reproduce the fitted sensitization contrast", {

  for (inference in c("wald", "satterthwaite")) {
    fit <- ml_fit(inference)
    p <- plot_sensitization(fit)
    sens <- fit$effects$estimate[fit$effects$contrast == "Pretest x Treatment"]
    expect_equal(adjusted_difference(p), sens, tolerance = 1e-10)

    b <- stats::setNames(fit$coefficients$estimate, fit$coefficients$term)
    cell <- function(t, c) p$data$estimate[p$data$treatment == t & p$data$condition == c]
    expect_equal(cell("Control", "Unpretested"), unname(b["a"]), tolerance = 1e-12)
    expect_equal(cell("Control", "Pretested"), unname(b["a"] + b["bP"]), tolerance = 1e-12)
    expect_match(p$labels$caption, sprintf("mean pretest \\(%s\\)",
                                           formatC(fit$pretest_mean, format = "f", digits = 2)))
  }
})


test_that("ML intervals follow the fit's inference", {

  wald <- plot_sensitization(ml_fit("wald"))
  expect_true(all(is.infinite(wald$data$df)))
  expect_match(wald$labels$caption, "maximum likelihood; Wald inference")
  expect_match(wald$labels$caption, "normal reference")

  small <- plot_sensitization(ml_fit("satterthwaite"))
  n_unpretested <- sum(solomon_example$pretested == 0)
  n_pretested <- sum(solomon_example$pretested == 1)
  unpretested <- small$data$condition == "Unpretested"
  # A cell mean uses one of the two separate regressions, so its
  # Welch-Satterthwaite df are that regression's residual df.
  expect_equal(small$data$df[unpretested], rep(n_unpretested - 2, 2), tolerance = 1e-8)
  expect_equal(small$data$df[!unpretested], rep(n_pretested - 3, 2), tolerance = 1e-8)
  # The default inference is labelled with its sources, as the Wald option is.
  expect_match(small$labels$caption,
               "Inference: maximum likelihood; Satterthwaite inference (Satterthwaite, 1946; Welch, 1947).",
               fixed = TRUE)
  expect_match(wald$labels$caption,
               "Inference: maximum likelihood; Wald inference (van Engelenburg, 1999).",
               fixed = TRUE)

  # The default is Satterthwaite inference (#115).
  default <- plot_sensitization(with(solomon_example,
                                     fit_solomon_ml(y_post, treat, pretested, y_pre)))
  expect_equal(default$data$df, small$data$df)
  expect_equal(default$data$conf.low, small$data$conf.low)
  expect_match(small$labels$caption, "t reference")
})


test_that("each caption line fits a figure of ordinary width", {

  # A line of a 7-inch figure has 6.8 inches; at the 9.6-point caption size
  # and a conservative 0.55 em per character, that is 92 characters.
  max_chars <- floor(6.8 * 72 / (0.55 * 9.6))
  line_chars <- function(p) nchar(strsplit(p$labels$caption, "\n", fixed = TRUE)[[1]])

  for (fit in list(ml_fit("satterthwaite"), ml_fit("wald"), example_fit())) {
    p <- plot_sensitization(fit, bounds = 5)
    expect_true(all(line_chars(p) <= max_chars), info = p$labels$caption)
  }

  p <- plot_sensitization(ml_fit("satterthwaite"))
  expect_identical(
    strsplit(p$labels$caption, "\n", fixed = TRUE)[[1]][2:3],
    c("95% confidence intervals of each adjusted mean; t reference, df from 57.0 to 58.0.",
      "Inference: maximum likelihood; Satterthwaite inference (Satterthwaite, 1946; Welch, 1947).")
  )
})


test_that("ML fits show observed means and equivalence bounds", {

  fit <- ml_fit("wald")
  p <- plot_sensitization(fit, bounds = 5)
  crosses <- cross_layers(p)
  expect_length(crosses, 1L)
  observed <- stats::aggregate(y_post ~ treat + pretested, data = solomon_example, FUN = mean)
  plotted <- crosses[[1]]$data
  plotted <- plotted[order(plotted$pretested, plotted$treat), ]
  observed <- observed[order(observed$pretested, observed$treat), ]
  expect_equal(plotted$y, observed$y_post)

  tost <- equivalence_solomon(fit, bounds = 5)
  expect_match(p$labels$caption, tost$outcome, fixed = TRUE)
})


test_that("unsupported and outdated fits are refused with a clear message", {

  expect_error(plot_sensitization(list()), "fit_solomon_glm\\(\\) or fit_solomon_ml\\(\\)")

  old <- ml_fit("wald")
  old$inference_parts <- NULL
  expect_error(plot_sensitization(old), "earlier version of solomonR")
})


# ---- The changes of issue #198 (rows S3 to S7 of the figures record) -----------

legend_labels <- function(p, aesthetic) {
  ggplot2::ggplot_build(p)$plot$scales$get_scales(aesthetic)$get_labels()
}

test_that("observed means are crosses under the adjusted means, with a key of their own (S3)", {

  p <- plot_sensitization(example_fit())
  geom <- vapply(p$layers, function(l) class(l$geom)[1], "")
  cross <- which(vapply(p$layers, function(l) identical(l$aes_params$shape, 4), NA))
  expect_length(cross, 1L)
  expect_lt(cross, max(which(geom == "GeomPoint")))
  expect_lt(cross, which(geom == "GeomErrorbar"))
  expect_identical(legend_labels(p, "alpha"), c("Adjusted mean", "Observed mean of those analyzed"))
  # Without the observed means there is one kind of mean and no such key.
  expect_null(plot_sensitization(example_fit(), show_observed = FALSE)$scales$get_scales("alpha"))
})


test_that("a link scale with a pretest score is explained without bounds, by contrast (S4)", {

  d <- transform(solomon_example, passed = as.integer(y_post > 55), visits = round(y_post / 10))
  caption <- function(...) {
    fit <- suppressWarnings(fit_solomon_glm(..., data = d))
    gsub("\n", " ", expect_no_warning(plot_sensitization(fit))$labels$caption)
  }
  logit <- caption(passed, treat, pretested, y_pre, family = binomial())
  expect_match(logit, "Pretest x Treatment compares a treatment effect conditional on the pretest",
               fixed = TRUE)
  expect_match(logit, "each adjusted log odds", fixed = TRUE)
  # On the log link only the pretest effects do not compare like with like.
  log_link <- caption(visits, treat, pretested, y_pre, family = poisson())
  expect_match(log_link, "a pretest effect compares a fitted mean at the mean pretest", fixed = TRUE)
  expect_no_match(log_link, "Pretest x Treatment compares", fixed = TRUE)
  expect_no_match(caption(passed, treat, pretested, family = binomial()), "compares", fixed = TRUE)
  expect_no_match(caption(y_post, treat, pretested, y_pre), "compares", fixed = TRUE)
})


test_that("the figure points to the interval of the interaction (S5)", {

  expect_match(plot_sensitization(example_fit())$labels$caption,
               "plot_solomon_estimation() draws its interval", fixed = TRUE)
})


test_that("each line has a color, a shape, and a line type of its own (S6)", {

  p <- plot_sensitization(example_fit())
  for (aesthetic in c("colour", "shape", "linetype")) {
    values <- p$scales$get_scales(aesthetic)$palette(2L)
    expect_identical(names(values), c("Pretested", "Unpretested"), info = aesthetic)
    expect_equal(anyDuplicated(unname(values)), 0L, info = aesthetic)
  }
  # Not the colors of a control and a treatment in the other figures.
  expect_false(any(p$scales$get_scales("colour")$palette(2L) %in%
                     .solomon_palette(c("Control", "Treatment"))))
})


test_that("CR2 means with fewer than 4 df are named (S7)", {

  few <- function(per_group) {
    d <- solomon_example
    d$group <- paste(d$treat, d$pretested,
                     stats::ave(d$treat, d$treat, d$pretested, FUN = seq_along) %% per_group)
    plot_sensitization(fit_solomon_glm(y_post, treat, pretested, y_pre, robust = "CR2",
                                       cluster = group, data = d))
  }
  p <- few(4)
  expect_true(all(p$data$df < 4))
  expect_match(gsub("\n", " ", p$labels$caption), paste(
    "Below 4 df, where Tipton (2015) advises not to trust the test that an interval inverts:",
    "Pretested, control; Pretested, treatment;"), fixed = TRUE)
  enough <- few(8)
  expect_true(all(enough$data$df > 4))
  expect_no_match(enough$labels$caption, "Tipton", fixed = TRUE)
})


test_that("a mean with 4 df up to rounding error is not below 4 (S7)", {

  fit <- example_fit()
  cells <- .sensitization_cells(fit)
  cells$adjusted$df <- c(4 - 2e-15, 4 + 4e-15, 4, 3.9)
  local_mocked_bindings(.sensitization_cells = function(fit) cells)
  named <- function(p) sub("^.*inverts: ([^.]*)\\..*$", "\\1", gsub("\n", " ", p$labels$caption))
  p <- plot_sensitization(fit)
  expect_identical(named(p), paste0(p$data$condition[4], ", ", tolower(p$data$treatment[4])))
  cells$adjusted$df[4] <- 4
  expect_no_match(plot_sensitization(fit)$labels$caption, "Tipton", fixed = TRUE)
})


test_that("alpha is checked without bounds (S7)", {
  expect_error(plot_sensitization(example_fit(), alpha = 2), "alpha")
  expect_error(plot_sensitization(example_fit(), alpha = NA_real_), "alpha")
})


test_that("the alternative text gives each mean and the interaction", {

  fit <- example_fit()
  p <- plot_sensitization(fit)
  alt <- ggplot2::get_alt_text(p)
  expect_match(alt, p$labels$subtitle, fixed = TRUE)
  for (i in 1:4) expect_match(alt, sprintf(": %.2f, 95%% CI", p$data$estimate[i]), fixed = TRUE)
  # The crosses are named when they are drawn.
  crosses <- "one without, and the observed means as crosses."
  expect_match(alt, crosses, fixed = TRUE)
  expect_match(ggplot2::get_alt_text(plot_sensitization(fit, show_observed = FALSE)), "one without. ",
               fixed = TRUE)
  binary <- suppressWarnings(fit_solomon_glm(as.integer(y_post > 55), treat, pretested, family = binomial(),
                                             data = solomon_example))
  expect_no_match(ggplot2::get_alt_text(plot_sensitization(binary)), "crosses", fixed = TRUE)
})


test_that("with several treatments the unadjusted test is named in the subtitle (#143)", {
  skip_on_cran()

  fit <- function(...) {
    suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                     control = "Control", data = mai2020, ...))
  }
  un <- fit(sensitization_contrast = "unadjusted")
  # It is the test of the model without the pretest.
  without <- suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested,
                                              control = "Control",
                                              data = mai2020[!is.na(mai2020$post_behavior), ]))
  expect_identical(plot_sensitization(un)$labels$subtitle,
                   sub("Condition:", "Condition, unadjusted:",
                       plot_sensitization(without)$labels$subtitle, fixed = TRUE))
  expect_match(plot_sensitization(fit())$labels$subtitle, "^Pretest x Condition: F")
  expect_match(plot_sensitization(without)$labels$subtitle, "^Pretest x Condition: F")
})


test_that("the text of the figures of the contrasts fits at 7 inches (U3, S7)", {
  skip_on_cran()

  several <- mai2020
  several$site <- paste(several$condition, several$pretested, seq_len(nrow(several)) %% 4)
  several$high <- as.integer(several$post_behavior > 3.1)
  several$count <- round(10 * several$post_behavior)
  fits <- list(
    cr2 = suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                           control = "Control", robust = "CR2", cluster = site,
                                           data = several)),
    unadjusted = example_fit(sensitization_contrast = "unadjusted"),
    logit = suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, family = binomial(),
                                             data = transform(solomon_example,
                                                              passed = as.integer(y_post > 55)))),
    ml = ml_fit("satterthwaite"),
    # Their omnibus test is a chi-square test, not an F test.
    several_logit = suppressWarnings(fit_solomon_glm(high, condition, pretested, pre_behavior,
                                                     control = "Control", family = binomial(),
                                                     data = several)),
    several_poisson = suppressWarnings(fit_solomon_glm(count, condition, pretested, pre_behavior,
                                                       control = "Control", family = poisson(),
                                                       sensitization_contrast = "unadjusted",
                                                       data = several))
  )
  for (fit in fits) {
    expect_latin1_text(plot_sensitization(fit), c(7, 4.5))
    expect_latin1_text(plot_solomon_effects(fit, pretest_effects = TRUE), c(7, 8))
    expect_figure_text_fits(plot_sensitization(fit), c(7, 4.5))
    expect_figure_text_fits(plot_solomon_effects(fit, pretest_effects = TRUE), c(7, 8))
  }
})
