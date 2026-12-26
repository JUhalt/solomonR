# The Solomon estimation plot (issue #198, section 4 of the figures record).
#
# Panel A draws the participants a fit analyzed, each at the value the model
# compares, so that the bar of a cell is both the model's adjusted mean and
# the mean of its points. Panel B draws every contrast of the fit, with its
# own interval, in three blocks on one axis of differences.

utils::globalVariables(c("yy", "x0", "xend", "yend", "kept", "sd"))

#' Solomon estimation plot
#'
#' `r lifecycle::badge("stable")`
#' Draws the participants a fit analyzed beside every contrast it estimates,
#' and so answers the three questions of the Solomon design on one figure,
#' each with the interval of its own test: Did the treatment work, with a
#' pretest and without one? Did taking the pretest change the outcome? Did
#' taking the pretest change the treatment's effect (sensitization)?
#'
#' @section What the figure shows:
#' **Panel A** has a row for each group. A point is a participant the fit
#' analyzed. The model compares the pretested groups at one pretest score,
#' the fit's pretest center, so each pretested participant's posttest is
#' moved to that center along the fitted slope; with covariates, every
#' participant's posttest is moved to the covariates' means as well. The bar
#' of a group is its adjusted mean, and after the move it is also the mean of
#' the group's points. The points are partial residuals around adjusted
#' means, a known device (Breheny & Burchett, 2017; Fox & Weisberg, 2018;
#' Lüdecke, 2018); what is particular to the Solomon design is where they are
#' moved to. On the right is the number analyzed, "n = 27 of 50" when some
#' participants were not, and the caption gives the reasons. Points with a
#' circle around them are pretested participants kept without a pretest by
#' `missing_pretest = "indicator"`. Where no points are drawn, for a binary
#' outcome or with `show_individuals = FALSE`, the caption gives their number
#' without a circle. Open diamonds are the means of the clusters.
#'
#' **Panel B** has a row for each contrast of the fit, with its estimate, its
#' interval, and its p-value unchanged from the fit's `effects` table, in
#' three blocks: treatment effects, pretest effects, and sensitization, the
#' Pretest x Treatment contrast. That contrast is the difference between the
#' two treatment effects, and also between the two pretest effects, which its
#' label writes out. Every row is on the same axis with the same zero,
#' because positions along a common scale are read most accurately (Heer &
#' Bostock, 2010).
#'
#' **No group has an interval.** The intervals of two means do not show
#' whether the means differ, and still less whether two differences do: a
#' test of sensitization has a row and an interval of its own. Judging an
#' interaction from the significance of its parts is a common error (Gelman &
#' Stern, 2006; Nieuwenhuis et al., 2011).
#'
#' The figure draws no random numbers: points are spread by the rank of
#' their scores.
#'
#' @section Which fits it draws:
#' - A fit of [fit_solomon_glm()], of four groups or of several treatments
#'   and a control. With several treatments, every comparison of the fit is
#'   drawn. A treatment minus the control has that treatment's color and
#'   shape, whatever name `contrasts` gives the comparison; any other
#'   comparison is black. The adjusted p-value is given in parentheses where
#'   it differs. The intervals are not adjusted: each is that of the
#'   unadjusted test. Intervals that match the adjusted p-values are easily
#'   obtained for the Bonferroni procedure but hard to derive for Holm's
#'   (Strassburger & Bretz, 2008).
#' - A fit of [fit_solomon_ml()].
#' - A fit of [solomon_from_summary()], which has no participants: panel A
#'   then shows each group's mean, one standard deviation either way, and n.
#'
#' With a link other than the identity, the model's values for the groups are
#' not on the outcome's scale, so panel A shows the observed scores, or the
#' observed proportions of a binary outcome, without bars, and panel B the
#' contrasts on the scale of the link. For a binary outcome or a count,
#' `marginal` puts both panels on the outcome's scale. On a link scale a
#' section sign marks the contrasts that do not compare like with like when the fit
#' has a pretest score, for which [equivalence_solomon()] warns (Daniel et
#' al., 2021).
#'
#' When the pretested participants kept without a pretest all have the same
#' binary outcome, or a count of 0 (leaving aside those with a level of a
#' covariate that only such participants have), the pretest effects are
#' infinite on the link scale (see "Pretested participants without a
#' pretest" in [fit_solomon_glm()]). The figure then draws the other
#' contrasts, and the caption names the pretest effects as not estimated;
#' `marginal` draws them too.
#'
#' For a fit with `sensitization_contrast = "unadjusted"` (issue #143), the
#' Pretest x Treatment row comes from the model without the pretest. It is
#' then not the difference between the effects drawn above it, so its label
#' names it and writes no difference.
#'
#' Other fits stop with an error of class `solomonR_unsupported_fit_error`.
#' [plot_solomon_effects()] draws the contrasts of the structural equation
#' models, and [plot_classic_flow()] the classic sequence of tests.
#'
#' @section Equivalence bounds:
#' With `bounds`, each Pretest x Treatment row has a gray band at the bounds,
#' outlined by dashed lines, and the 1 - 2 `alpha` interval of
#' [equivalence_solomon()] as a thick bar over the fit's interval; the
#' outcome of the two one-sided tests is given on the right (Lakens, 2017;
#' Schuirmann, 1987).
#'
#' @section Size:
#' The figure is laid out for a width of 7 inches. Its height depends on the
#' number of rows and on the length of the caption, and the attribute
#' `height_in` of the result gives it in inches: use it as `height` in
#' [ggplot2::ggsave()], or round it up for `fig.height` in a document. At the
#' default height of most documents the rows run into each other. With
#' several treatments, `pretest_effects = FALSE` makes the figure lower. Before
#' ggplot2 4.0.0 the two panels have the same height, so allow more. The
#' figures of this page on the package's website would have one height for
#' all, so they are not drawn there; `vignette("getting-started", package =
#' "solomonR")` shows the figure at its size.
#'
#' @section Relation to other figures:
#' Estimation plots that show the data beside a difference between
#' differences exist in the packages dabestr (Ho et al., 2025) and esci
#' (Calin-Jageman, 2026). This one is made for the Solomon design: the
#' analyzed participants, adjusted to the pretest center so that each group's
#' mean is the model's adjusted mean, beside every treatment, testing, and
#' sensitization contrast on one axis, with the intervals of the package's
#' tests.
#'
#' @param fit A fit from [fit_solomon_glm()], [fit_solomon_ml()], or
#'   [solomon_from_summary()].
#' @param bounds Optional equivalence bounds for the sensitization contrast,
#'   as one positive number or `c(lower, upper)`, on the scale of the
#'   contrast. Use the bounds of [equivalence_solomon()], fixed before the
#'   data were examined. Not available with `marginal` or for a fit from
#'   summary data, which [equivalence_solomon()] does not test (error class
#'   `solomonR_bounds_error`).
#' @param alpha Significance level of each one-sided test when `bounds` is
#'   given, as in [equivalence_solomon()]. Default is 0.05.
#' @param marginal Optional result of [marginal_solomon()] for the same fit,
#'   with a binary outcome or a count. Panel B then draws its risk
#'   differences or rate differences, and panel A its risks or rates as
#'   bars. The figure does not compute it, because the bootstrap draws random
#'   numbers. It has to come from `fit` (otherwise an error of class
#'   `solomonR_marginal_mismatch_error`), and to hold differences
#'   (`solomonR_marginal_scale_error`). The intervals of the bootstrap are
#'   percentile intervals, while its p-values use the bootstrap standard
#'   error, so an interval and its p-value can disagree about zero; the
#'   caption says so.
#' @param pretest_effects Logical; if `TRUE` (default), draw the block of
#'   pretest effects. (The default in [plot_solomon_effects()] is `FALSE`.)
#' @param show_individuals Logical; if `TRUE` (default), draw a point for
#'   each participant analyzed. A binary outcome has no points: its
#'   proportions are the whole of the data.
#'
#' @return A ggplot object, with alternative text made from the numbers
#'   ([ggplot2::get_alt_text()]) and the attribute `height_in` (see "Size").
#'   Every error of the figure's own also has the class
#'   `solomonR_estimation_plot_error`.
#'
#' @references
#' Breheny, P., & Burchett, W. (2017). Visualization of regression models
#' using visreg. *The R Journal, 9*(2), 56–71.
#' https://doi.org/10.32614/RJ-2017-046
#'
#' Calin-Jageman, R. (2026). *esci: Estimation statistics with confidence
#' intervals* (Version 1.0.10) \[R package\].
#' https://doi.org/10.32614/CRAN.package.esci
#'
#' Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from oranges:
#' Comparing noncollapsible effect estimators and their standard errors after
#' adjustment for different covariate sets. *Biometrical Journal, 63*(3),
#' 528–557. https://doi.org/10.1002/bimj.201900297
#'
#' Fox, J., & Weisberg, S. (2018). Visualizing fit and lack of fit in complex
#' regression models with predictor effect plots and partial residuals.
#' *Journal of Statistical Software, 87*(9), 1–27.
#' https://doi.org/10.18637/jss.v087.i09
#'
#' Gelman, A., & Stern, H. (2006). The difference between "significant" and
#' "not significant" is not itself statistically significant. *The American
#' Statistician, 60*(4), 328–331. https://doi.org/10.1198/000313006X152649
#'
#' Heer, J., & Bostock, M. (2010). Crowdsourcing graphical perception: Using
#' Mechanical Turk to assess visualization design. In *Proceedings of the
#' SIGCHI Conference on Human Factors in Computing Systems* (pp. 203–212).
#' Association for Computing Machinery. https://doi.org/10.1145/1753326.1753357
#'
#' Ho, J. W., Lian, K. S., Castillo, A. R., Wang, Z., Liao, J. Y., Low, F., &
#' Tumkaya, T. (2025). *dabestr: Data analysis using bootstrap-coupled
#' estimation* (Version 2025.3.15) \[R package\].
#' https://doi.org/10.32614/CRAN.package.dabestr
#'
#' Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
#' correlations, and meta-analyses. *Social Psychological and Personality
#' Science, 8*(4), 355–362. https://doi.org/10.1177/1948550617697177
#'
#' Lüdecke, D. (2018). ggeffects: Tidy data frames of marginal effects from
#' regression models. *Journal of Open Source Software, 3*(26), Article 772.
#' https://doi.org/10.21105/joss.00772
#'
#' Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011). Erroneous
#' analyses of interactions in neuroscience: A problem of significance.
#' *Nature Neuroscience, 14*(9), 1105–1107. https://doi.org/10.1038/nn.2886
#'
#' Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure
#' and the power approach for assessing the equivalence of average
#' bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics, 15*(6),
#' 657–680. https://doi.org/10.1007/BF01068419
#'
#' Strassburger, K., & Bretz, F. (2008). Compatible simultaneous lower
#' confidence bounds for the Holm procedure and other Bonferroni-based closed
#' tests. *Statistics in Medicine, 27*(24), 4914–4927.
#' https://doi.org/10.1002/sim.3338
#'
#' @seealso [plot_solomon_effects()] for the contrasts alone,
#'   [plot_sensitization()] for the adjusted means as lines, and
#'   [plot_solomon_means()] for the observed scores.
#'
#' @examplesIf !identical(Sys.getenv("IN_PKGDOWN"), "true")
#' fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_demo)
#' p <- plot_solomon_estimation(fit)
#' p
#'
#' # The height at which it is laid out, for a width of 7 inches.
#' attr(p, "height_in")
#'
#' # Illustrative bounds only; fix them before examining the data.
#' plot_solomon_estimation(fit, bounds = 5)
#'
#' # A six-group design, without the pretest effects.
#' fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
#'                         control = "Control", data = mai2020)
#' plot_solomon_estimation(fit6, pretest_effects = FALSE)
#'
#' # A binary outcome, as risk differences.
#' d <- transform(solomon_example, passed = as.integer(y_post > 55))
#' passed <- fit_solomon_glm(passed, treat, pretested, family = binomial(), data = d)
#' plot_solomon_estimation(passed, marginal = marginal_solomon(passed, method = "delta"))
#'
#' # Published group means and standard deviations.
#' published <- with(lana1959, solomon_from_summary(n, mean, sd, treat = treat,
#'                                                  pretested = pretested))
#' plot_solomon_estimation(published)
#'
#' @export
plot_solomon_estimation <- function(fit, bounds = NULL, alpha = 0.05, marginal = NULL,
                                    pretest_effects = TRUE, show_individuals = TRUE) {
  .check_tost_alpha(alpha)
  .check_flag(pretest_effects, "pretest_effects")
  .check_flag(show_individuals, "show_individuals")
  .check_estimation_fit(fit)
  .check_estimation_bounds(fit, bounds, marginal)
  .check_estimation_marginal(fit, marginal)
  if (!is.null(bounds)) bounds <- .equivalence_bounds(bounds)

  a <- .estimation_cells(fit, marginal)
  b <- .estimation_rows(fit, marginal, pretest_effects, a$conditions)
  rows <- b$rows
  tost <- .estimation_tost(fit, rows, bounds, alpha)
  text <- .estimation_text(fit, marginal, a, b, tost, alpha, show_individuals)
  place <- .estimation_layout(a$cells, rows, text)
  a$cells$at <- place$cells
  rows$at <- place$rows
  rows$identity <- NULL
  if (!is.null(tost)) tost$at <- rows$at[tost$row]

  panels <- c(text$panel_a, text$panel_b)
  in_a <- function(d) cbind(d, panel = factor(rep(panels[1], nrow(d)), levels = panels))
  in_b <- function(d) cbind(d, panel = factor(rep(panels[2], nrow(d)), levels = panels))

  several <- a$several
  colours <- .solomon_palette(a$conditions)
  shapes <- .solomon_shapes(a$conditions)
  treatment <- match(rows$condition, a$conditions)
  rows$colour <- ifelse(is.na(treatment) | !several, "black", colours[treatment])
  rows$shape <- ifelse(is.na(treatment) | !several, 21L, shapes[treatment])

  p <- ggplot2::ggplot() + .estimation_cell_layers(a, in_a, show_individuals)
  zero <- do.call(rbind, lapply(split(rows$at, rows$block, drop = TRUE), function(at) {
    data.frame(x0 = 0, ymin = min(at) - 0.6, ymax = max(at) + 0.6)
  }))
  p <- p + .forest_layers(
    in_b(rows),
    zero = ggplot2::geom_segment(
      data = in_b(zero), ggplot2::aes(x = x0, xend = x0, y = ymin, yend = ymax),
      linetype = "dashed", colour = "grey35"
    ),
    tost = if (!is.null(tost)) in_b(tost), bounds = bounds,
    same_level = .same_level(alpha, b$conf_level), half = 0.5, cap = 0.3
  ) +
    ggplot2::geom_text(
      data = in_b(place$headings), ggplot2::aes(x = -Inf, y = at, label = text),
      hjust = 0, fontface = "bold", size = 3.5
    ) +
    # The extent of each panel: every row and heading, and for proportions
    # the whole of 0 to 1.
    ggplot2::geom_blank(
      data = in_b(data.frame(x = 0, y = c(place$header, min(rows$at)))),
      ggplot2::aes(x = x, y = y)
    ) +
    ggplot2::geom_blank(
      data = in_a(data.frame(
        x = if (a$kind == "binary") c(0, 1) else mean(.estimation_values(a)),
        y = range(a$cells$at)
      )),
      ggplot2::aes(x = x, y = y)
    )

  at <- c(a$cells$at, rows$at, place$headings$at, place$header)
  none <- rep("", nrow(place$headings))
  left <- c(text$left_a, text$left_b, none, "")
  right <- c(text$right_a, text$right_b, none, text$header)
  look_up <- function(labels) {
    function(breaks) labels[match(round(breaks, 6), round(at, 6))]
  }
  keyed <- any(vapply(p$layers, function(l) "colour" %in% names(l$mapping) &&
                        identical(all.vars(l$mapping$colour), "condition"), NA))
  # facet_wrap() has `space` since ggplot2 4.0.0; before, the panels have the
  # same height (decision D6 of the figures record).
  facet <- list(facets = ~ panel, ncol = 1, scales = "free")
  if (.facet_space()) facet$space <- "free_y"

  p <- p +
    ggplot2::scale_y_continuous(
      breaks = at, labels = look_up(left),
      sec.axis = ggplot2::dup_axis(labels = look_up(right)),
      expand = ggplot2::expansion(add = 0.6)
    ) +
    # With numbers of many digits beside long text, the panels have no room
    # for all of them.
    ggplot2::scale_x_continuous(labels = .spaced_labels,
                                guide = ggplot2::guide_axis(check.overlap = TRUE)) +
    do.call(ggplot2::facet_wrap, facet) +
    ggplot2::coord_cartesian(clip = "off") +
    ggplot2::labs(x = text$x_title, y = NULL, colour = NULL, shape = NULL,
                  title = "Treatment and pretest effects in the Solomon design",
                  caption = text$caption, alt = text$alt) +
    ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      legend.position = if (keyed) "top" else "none",
      legend.justification = "left", legend.location = "plot",
      legend.margin = ggplot2::margin(), legend.box.spacing = ggplot2::unit(4, "pt"),
      panel.grid.major.y = ggplot2::element_blank(),
      panel.grid.minor = ggplot2::element_blank(),
      axis.text.y.left = ggplot2::element_text(hjust = 0, size = .estimation_label_size,
                                               colour = "grey10", lineheight = 0.95),
      axis.text.y.right = ggplot2::element_text(hjust = 0, size = .estimation_number_size,
                                                colour = "grey10", lineheight = 0.95),
      axis.title.y.right = ggplot2::element_blank(),
      axis.title.x = ggplot2::element_text(size = 10.5),
      strip.text = ggplot2::element_text(hjust = 0, face = "bold", size = 10.5),
      strip.clip = "off",
      plot.title.position = "plot", plot.caption.position = "plot",
      plot.title = ggplot2::element_text(size = 13.5, face = "bold"),
      plot.caption = ggplot2::element_text(hjust = 0, size = .estimation_caption_size,
                                           colour = "grey20"),
      panel.spacing.y = ggplot2::unit(10, "pt")
    )
  key_height <- 0
  if (keyed) {
    # As many names on a line as fit 6.8 inches, with 0.45 inches for a mark
    # and the space around it.
    names <- .wrap_labels(a$conditions, 30L)
    longest <- max(nchar(unlist(strsplit(names, "\n", fixed = TRUE))))
    per_line <- max(1, floor(6.8 / (0.45 + longest * 0.55 * 9.6 / 72)))
    key_rows <- ceiling(length(names) / per_line)
    key_height <- key_rows * max(0.24, 0.17 * .count_lines(names)) + 0.06
    key <- function(...) ggplot2::guide_legend(nrow = key_rows, byrow = TRUE, ...)
    p <- p +
      ggplot2::scale_colour_manual(values = colours, breaks = a$conditions, labels = names,
                                   drop = FALSE) +
      ggplot2::scale_shape_manual(values = shapes, breaks = a$conditions, labels = names,
                                  drop = FALSE) +
      ggplot2::guides(colour = key(override.aes = list(size = 2.6, alpha = 1)), shape = key())
  }
  attr(p, "height_in") <- .estimation_height(place, text$caption, key_height)
  p
}

# Point sizes of the row labels, of the numbers on the right, and of the
# caption.
.estimation_label_size <- 9.3
.estimation_number_size <- 8.8
.estimation_caption_size <- 8.5

# The numbers of an x axis, each between two spaces. guide_axis() leaves out
# a number that overlaps another in the font of the device, and because of the
# spaces also one that would touch it. The grid line of the number stays. The
# spaces are no-break spaces, which an SVG file keeps.
.spaced_labels <- function(breaks) {
  ifelse(is.na(breaks), NA, paste0("\u00a0", .analysis_minus_labels(breaks), "\u00a0"))
}

# Whether facet_wrap() can give each panel the height of its rows.
.facet_space <- function() utils::packageVersion("ggplot2") >= "4.0.0"


# ---- What the figure is given --------------------------------------------------

# An error of the figure: a class of its own and the common one.
.stop_estimation <- function(class, ...) {
  stop(structure(
    class = c(class, "solomonR_estimation_plot_error", "error", "condition"),
    list(message = paste0(...), call = NULL)
  ))
}

.check_estimation_fit <- function(fit) {
  if (inherits(fit, c(.participant_fits, "solomon_summary_fit", "solomon_summary_ngroup"))) {
    return(invisible(fit))
  }
  instead <- if (inherits(fit, c("solomon_sem", "solomon_sem_latent"))) {
    "plot_solomon_effects() draws the contrasts of this fit."
  } else if (inherits(fit, "solomon_classic")) {
    "plot_classic_flow() draws the classic sequence of tests."
  } else if (inherits(fit, "solomon_mmrm")) {
    paste("A fit from fit_solomon_mmrm() has several posttests for each participant and does",
          "not keep them; report_solomon() gives its contrasts.")
  } else if (inherits(fit, c("solomon_mi", "solomon_tipping"))) {
    "plot_tipping_point() draws the sensitivity of pooled results to missing posttests."
  } else if (inherits(fit, "solomon_marginal")) {
    "Give a marginal_solomon() result as `marginal`, and its fit as `fit`."
  } else {
    sprintf("It cannot draw an object of class \"%s\".", class(fit)[1])
  }
  .stop_estimation(
    "solomonR_unsupported_fit_error",
    "`fit` must come from fit_solomon_glm(), fit_solomon_ml(), or solomon_from_summary(). ",
    instead
  )
}

.check_estimation_bounds <- function(fit, bounds, marginal) {
  if (is.null(bounds)) return(invisible(NULL))
  if (!is.null(marginal)) {
    .stop_estimation(
      "solomonR_bounds_error",
      "`bounds` cannot be used with `marginal`: equivalence_solomon() tests the contrast on ",
      "the scale of the fit. Leave `marginal` out to draw the bounds on that scale."
    )
  }
  if (!inherits(fit, .participant_fits)) {
    .stop_estimation(
      "solomonR_bounds_error",
      "`bounds` needs a fit that equivalence_solomon() tests; it does not test a fit from ",
      "solomon_from_summary()."
    )
  }
  sensitization <- fit$effects[fit$effects$contrast == "Pretest x Treatment", , drop = FALSE]
  if (any(.hc3_no_interval(fit, sensitization))) {
    tryCatch(.stop_hc3_no_interval(fit, TRUE), error = function(e) {
      .stop_estimation("solomonR_bounds_error", conditionMessage(e))
    })
  }
  if (!any(is.finite(sensitization$std.error))) {
    .stop_estimation(
      "solomonR_bounds_error",
      "`bounds` apply to the Pretest x Treatment contrast, which this fit does not estimate."
    )
  }
  # The warning of equivalence_solomon() for a contrast of a link scale that
  # does not compare like with like (issue #114).
  if (.link_scale_flags(fit, "Pretest x Treatment")) .warn_link_scale(fit, "Pretest x Treatment")
  invisible(NULL)
}

# `marginal` has to come from the fit. The numbers of participants cannot
# show that it does: a fit of the same data without the pretest has the same
# groups. So its risks or rates are computed again, by the delta method,
# whose estimates are those of the bootstrap and which draws no random
# numbers, or by cluster summaries for that method. A fit of the same model
# with another covariance has the same risks, so for these two methods the
# standard errors are compared too.
.check_estimation_marginal <- function(fit, marginal) {
  if (is.null(marginal)) return(invisible(NULL))
  mismatch <- function(...) .stop_estimation("solomonR_marginal_mismatch_error", ...)
  if (!inherits(marginal, "solomon_marginal")) {
    mismatch("`marginal` must be a result of marginal_solomon().")
  }
  if (!inherits(fit, "solomon_glm") || !.marginal_takes(stats::family(fit$model), fit$robust)) {
    mismatch("`marginal` is for the fit of a four-group design with a binary outcome or a ",
             "count, the fits that marginal_solomon() takes.")
  }
  drawn <- .marginal_differences(marginal)
  if (!nrow(drawn)) {
    .stop_estimation(
      "solomonR_marginal_scale_error",
      "`marginal` holds no differences, which this figure draws. Compute it with scale = ",
      "\"difference\"."
    )
  }
  summaries <- identical(marginal$method, "cluster_summary")
  again <- tryCatch(
    suppressWarnings(if (summaries) {
      marginal_solomon(fit, method = "cluster_summary", conf_level = marginal$conf_level)
    } else {
      .marginal_solomon(fit, scale = "difference", method = "delta",
                        conf_level = marginal$conf_level,
                        pretest_center = marginal$pretest_center, other_handling = FALSE)
    }),
    error = function(e) mismatch("`marginal` could not be checked against `fit`: ",
                                 conditionMessage(e))
  )
  same <- function(x, y) isTRUE(all.equal(unname(x), unname(y), tolerance = 1e-8))
  agrees <- identical(again$pretest_adjusted, marginal$pretest_adjusted) &&
    same(.marginal_cells(again)$value, .marginal_cells(marginal)$value) &&
    (identical(marginal$method, "bootstrap") ||
       same(.marginal_differences(again)$std.error, drawn$std.error))
  if (!agrees) {
    mismatch("`marginal` does not come from `fit`: marginal_solomon() gives other values for ",
             "this fit. Give marginal_solomon(fit, ...) of the same fit.")
  }
  invisible(NULL)
}

# The rows of a marginal_solomon() result on the scale of differences.
.marginal_differences <- function(marginal) {
  e <- marginal$effects
  e[e$scale %in% c("Risk difference", "Rate difference"), , drop = FALSE]
}

# Its risks or rates, one row for each group, as `value`.
.marginal_cells <- function(marginal) {
  cells <- if (is.null(marginal$rates)) marginal$risks else marginal$rates
  cells$value <- if (is.null(marginal$rates)) cells$risk else cells$rate
  cells
}


# ---- Panel A -------------------------------------------------------------------

# The groups, in the order of the panel, and the participants. `kind` is
#   adjusted  points moved to the values at which the model compares them,
#             and bars at the model's adjusted means;
#   raw       observed scores: the model's values are on another scale. With
#             `marginal` for a count, counts per unit of exposure, and bars
#             at its rates;
#   binary    observed proportions, and with `marginal` bars at its risks;
#   summary   the groups' means and standard deviations.
#
# The move (derivation D-A of the figures record). In a linear model with an
# intercept for each group, the residuals of a group sum to 0. A score moved
# to the design values l of its group's adjusted mean l'b is y - (x - l)'b =
# l'b + (y - x'b), the adjusted mean plus the participant's residual, so the
# mean of a group's moved scores is its adjusted mean. The normal equations
# of the group intercepts give this for least squares, and those of the
# likelihood for fit_solomon_ml(), which weight the residuals of a group
# alike. They do not for another family or link.
#
# The model's adjusted means are asked for only for `adjusted`, which alone
# draws them. When every pretested participant kept without a pretest has the
# same outcome, those of a logistic or a count model do not exist
# (.indicator_cells()), and the figure is drawn without them (issue #142).
.estimation_cells <- function(fit, marginal) {
  glm <- inherits(fit, c("solomon_glm", "solomon_ngroup"))
  family <- if (glm) stats::family(fit$model) else stats::gaussian()
  kind <- if (!inherits(fit, .participant_fits)) {
    "summary"
  } else if (family$family %in% c("binomial", "quasibinomial")) {
    "binary"
  } else if (identical(family$family, "gaussian") && identical(family$link, "identity")) {
    "adjusted"
  } else {
    "raw"
  }
  cells <- .solomon_cell_table(fit, adjusted = kind == "adjusted")
  cells$id <- seq_len(nrow(cells))
  out <- list(several = inherits(fit, c("solomon_ngroup", "solomon_summary_ngroup")), kind = kind)
  if (kind == "summary") {
    out$conditions <- if (out$several) fit$conditions$condition else c("Control", "Treatment")
    cells$sd <- fit$cells$sd
    cells$bar <- cells$mean
  } else {
    people <- .fit_participants(fit)
    out$conditions <- people$conditions
    out$people <- people
    rows <- people$rows[people$rows$analyzed, , drop = FALSE]
    points <- data.frame(id = rows$cell, x = as.numeric(rows$y), kept = FALSE)
    kept <- .kept_rows(if (glm) fit else list())
    if (!is.null(kept)) points$kept <- kept[.glm_rows_used(fit)]
    cells$bar <- NA_real_
    if (kind == "adjusted") {
      cells$bar <- cells$adjusted
      residual <- if (glm) {
        as.numeric(fit$model$y - fit$model$fitted.values)
      } else {
        slope <- fit$coefficients$estimate[fit$coefficients$term == "bX"]
        x_c <- ifelse(fit$data$pretested == 1L, fit$data$x_c, 0)
        as.numeric(fit$data$y_post) - cells$adjusted[rows$cell] - slope * x_c
      }
      points$x <- cells$adjusted[rows$cell] + residual
    }
    if (!is.null(marginal)) {
      value <- .marginal_cells(marginal)
      cells$bar <- value$value[match(paste(cells$treat, cells$pretested),
                                     paste(value$treat, value$pretested))]
      if ("log_exposure" %in% names(fit$data)) {
        out$exposure <- TRUE
        points$x <- points$x / exp(fit$data$log_exposure[.glm_rows_used(fit)])
      }
    }
    if (!is.null(rows$cluster)) {
      points$cluster <- rows$cluster
      out$clusters <- stats::aggregate(x ~ cluster + id, data = points, FUN = mean)
      cells$n_clusters <- tabulate(out$clusters$id, nrow(cells))
    }
    if (kind == "binary") cells$events <- as.integer(round(cells$mean * cells$n_analyzed))
    points$condition <- factor(cells$condition[points$id], levels = out$conditions)
    out$points <- points
    out$family <- family
  }
  cells <- cells[order(-cells$pretested, match(cells$condition, out$conditions)), , drop = FALSE]
  cells$condition <- factor(cells$condition, levels = out$conditions)
  out$cells <- cells
  out
}

# The values that panel A draws.
.estimation_values <- function(a) {
  v <- c(a$points$x, a$cells$bar, a$cells$mean)
  v[is.finite(v)]
}

# Whether panel A draws a point for each participant. The scores of a binary
# outcome are 0 or 1, and its proportions show them all.
.draws_points <- function(a, individuals) {
  !is.null(a$points) && a$kind != "binary" && individuals
}

.estimation_cell_layers <- function(a, in_panel, show_individuals) {
  cells <- a$cells
  at <- function(id) cells$at[match(id, cells$id)]
  points <- a$points
  layers <- list()
  if (.draws_points(a, show_individuals)) {
    points$yy <- at(points$id)
    for (i in unique(points$id)) {
      k <- points$id == i
      points$yy[k] <- points$yy[k] + .spread(points$x[k], 0.3)
    }
    look <- .point_look(max(cells$n))
    layers <- c(layers, .point_layers(
      in_panel(points), points[0, ],
      ggplot2::aes(x = x, y = yy, colour = condition, shape = condition),
      size = look$size, alpha = look$alpha, stroke = look$stroke
    ))
    if (any(points$kept)) {
      layers <- c(layers, ggplot2::geom_point(
        data = in_panel(points[points$kept, , drop = FALSE]), ggplot2::aes(x = x, y = yy),
        shape = 1, size = 2.9, stroke = 0.6, colour = "black"
      ))
    }
  }
  # The observed proportions, or the observed means where the panel would
  # otherwise have no mark.
  if (a$kind == "binary" ||
      (a$kind == "raw" && !show_individuals && !any(is.finite(cells$bar)))) {
    layers <- c(layers, .point_layers(
      in_panel(cells), cells[0, ],
      ggplot2::aes(x = mean, y = at, colour = condition, shape = condition), size = 3
    ))
  }
  if (a$kind == "summary") {
    layers <- c(layers, ggplot2::geom_segment(
      data = in_panel(cells),
      ggplot2::aes(x = mean - sd, xend = mean + sd, y = at, yend = at),
      colour = "grey55", linewidth = 0.8
    ))
  }
  if (!is.null(a$clusters)) {
    clusters <- a$clusters
    clusters$yy <- at(clusters$id)
    layers <- c(layers, ggplot2::geom_point(
      data = in_panel(clusters), ggplot2::aes(x = x, y = yy),
      shape = 5, size = 2.6, stroke = 0.8, colour = "black"
    ))
  }
  if (any(is.finite(cells$bar))) {
    layers <- c(layers, ggplot2::geom_segment(
      data = in_panel(cells),
      ggplot2::aes(x = bar, xend = bar, y = at - 0.38, yend = at + 0.38),
      linewidth = 1.1, colour = "black"
    ))
  }
  layers
}
utils::globalVariables("bar")


# ---- Panel B -------------------------------------------------------------------

# The treatment that the comparison `comparison` sets against the control,
# such as "RP" for "RP vs Control", or NA for any other comparison. When the
# fit has weights, they decide it, +1 for the treatment and -1 for the
# control: a set of weights can carry any name.
.compared_treatment <- function(comparison, conditions, weights = NULL) {
  if (is.null(weights)) {
    return(conditions[-1][match(comparison, paste(conditions[-1], "vs", conditions[1]))])
  }
  w <- weights[comparison, conditions]
  treatment <- conditions[-1][w[-1] == 1]
  if (length(treatment) == 1L && w[[1]] == -1 && sum(w != 0) == 2L) treatment else NA_character_
}

# The rows of the effects table in the order of the panel: treatment effects,
# pretest effects, and sensitization. In each pair the minuend comes first,
# so that the difference reads from top to bottom. With several treatments
# every comparison of the fit is a row, in the fit's order. A row that the
# fit does not estimate is not drawn; `not_estimated` names it.
.estimation_rows <- function(fit, marginal, pretest_effects, conditions) {
  eff <- as.data.frame(if (is.null(marginal)) fit$effects else .marginal_differences(marginal))
  several <- "comparison" %in% names(eff)
  weights <- fit$weights
  plan <- function(block, contrast, label, comparison = NA_character_, condition = NA_character_) {
    data.frame(block = block, contrast = contrast, label = label, comparison = comparison,
               condition = condition, stringsAsFactors = FALSE)
  }
  if (!several) {
    pretest <- .solomon_pretest_order[c(2L, 1L, 3L)]
    wanted <- rbind(
      plan("treatment", c("Treatment | pretested", "Treatment | unpretested",
                          "ATE (avg over pretest)"), NA),
      if (pretest_effects) plan("pretest", pretest, NA),
      plan("sensitization", "Pretest x Treatment", NA)
    )
    wanted$label <- wanted$contrast
    found <- match(wanted$contrast, eff$contrast)
  } else {
    comparisons <- unique(eff$comparison[eff$contrast %in% .solomon_contrast_order])
    treated <- vapply(comparisons, .compared_treatment, "", conditions, weights, USE.NAMES = FALSE)
    # A comparison that `contrasts` gave a name of its own keeps it.
    short <- ifelse(!is.na(treated) & comparisons == paste(treated, "vs", conditions[1]),
                    treated, comparisons)
    wanted <- rbind(
      do.call(rbind, lapply(seq_along(comparisons), function(i) {
        plan("treatment", c("Treatment | pretested", "Treatment | unpretested",
                            "ATE (avg over pretest)"),
             paste0(short[i], c(" | pretested", " | unpretested", ": ATE (avg over pretest)")),
             comparisons[i], treated[i])
      })),
      if (pretest_effects) {
        rbind(
          plan("pretest", "Pretest effect | treated", paste("Pretest effect |", conditions[-1]),
               conditions[-1], conditions[-1]),
          plan("pretest", "Pretest effect | control", paste("Pretest effect |", conditions[1]),
               conditions[1], conditions[1]),
          plan("pretest", "Pretest main effect", "Pretest main effect (all)", "All conditions")
        )
      },
      plan("sensitization", "Pretest x Treatment", paste0(short, ": Pretest x Treatment"),
           comparisons, treated)
    )
    found <- match(paste(wanted$contrast, wanted$comparison, sep = "\r"),
                   paste(eff$contrast, eff$comparison, sep = "\r"))
  }
  value <- function(name, missing = NA_real_) {
    if (is.null(eff[[name]])) rep(missing, nrow(wanted)) else eff[[name]][found]
  }
  rows <- wanted
  rows$block <- factor(rows$block, levels = c("treatment", "pretest", "sensitization"))
  for (name in c("estimate", "std.error", "conf.low", "conf.high", "p.value", "p.adjusted")) {
    rows[[name]] <- value(name)
  }
  rows$df <- value("df", Inf)
  drawn <- is.finite(rows$estimate)
  # Which rows a mark sets apart, on the scale of a link.
  rows$flag <- if (is.null(marginal) && inherits(fit, c("solomon_glm", "solomon_ngroup"))) {
    .link_scale_flags(fit, rows$contrast)
  } else {
    FALSE
  }
  digits <- .text_digits(c(rows$estimate, rows$conf.low, rows$conf.high), 2L)

  # The identity of each sensitization row, from the rows drawn only.
  rows$identity <- vector("list", nrow(rows))
  table <- rows[drawn, , drop = FALSE]
  for (i in which(rows$block == "sensitization" & drawn)) {
    rows$identity[[i]] <- .sensitization_identity(
      rows$estimate[i],
      .identity_pairs(table, if (several) rows$comparison[i], weights), digits
    )
  }
  list(
    rows = rows[drawn, , drop = FALSE], not_estimated = rows$label[!drawn], digits = digits,
    conf_level = if (is.null(marginal)) fit$conf_level else marginal$conf_level,
    several = several, comparisons = if (several) comparisons, conditions = conditions,
    unadjusted = is.null(marginal) && .unadjusted_primary(fit)
  )
}

# The equivalence test of each sensitization row, as equivalence_solomon()
# computes it, with `row`, its place in `rows`.
.estimation_tost <- function(fit, rows, bounds, alpha) {
  if (is.null(bounds)) return(NULL)
  k <- which(rows$block == "sensitization" & is.finite(rows$std.error))
  tost <- .tost_rows(rows[k, c("contrast", "estimate", "std.error", "df")], bounds, alpha)
  tost$row <- k
  tost
}


# ---- Text ----------------------------------------------------------------------

# Every text of the figure: the labels on the left (`left_a`, `left_b`), the
# numbers on the right (`right_a`, `right_b`, and their `header`), the titles
# of the panels, the blocks, and the x axis, the caption, and the alternative
# text.
.estimation_text <- function(fit, marginal, a, b, tost, alpha, individuals) {
  rows <- b$rows
  cells <- a$cells
  num <- function(x) .num(x, b$digits)
  level <- format(100 * b$conf_level)
  bootstrap <- identical(marginal$method, "bootstrap")
  no_interval <- !(is.finite(rows$conf.low) & is.finite(rows$conf.high))
  chars <- .label_chars(2.15, .estimation_label_size)

  # Panel A.
  condition <- as.character(cells$condition)
  if (identical(a$conditions, c("Control", "Treatment")) && !a$several) condition <- tolower(condition)
  left_a <- .wrap_labels(paste0(ifelse(cells$pretested == 1L, "Pretested, ", "Unpretested, "),
                                condition), chars)
  n <- ifelse(cells$n_analyzed == cells$n, sprintf("n = %d", cells$n),
              sprintf("n = %d of %d", cells$n_analyzed, cells$n))
  right_a <- switch(
    a$kind,
    binary = paste0(sprintf("%d/%d", cells$events, cells$n_analyzed),
                    ifelse(cells$n_analyzed == cells$n, "", sprintf(" (of %d)", cells$n))),
    summary = sprintf("n = %d; mean %s (SD %s)", cells$n, .num(cells$mean), .num(cells$sd)),
    n
  )
  if (!is.null(cells$n_clusters)) {
    right_a <- sprintf("%d %s, %s", cells$n_clusters,
                       ifelse(cells$n_clusters == 1L, "cluster", "clusters"), right_a)
  }

  # Panel B. The name of the contrast in the text for a reader who cannot
  # see the figure says which Pretest x Treatment it is.
  named <- rows$label
  sensitization <- rows$block == "sensitization"
  if (b$unadjusted) {
    named[sensitization] <- paste0(named[sensitization], ", unadjusted for the pretest")
  }
  left_b <- .wrap_row_labels(named, chars)
  left_b[rows$flag] <- paste(left_b[rows$flag], .link_scale_mark)
  for (i in which(sensitization)) {
    parts <- rows$identity[[i]]$text
    if (!length(parts)) next
    parts <- paste("=", parts)
    together <- paste(parts, collapse = " ")
    left_b[i] <- paste(c(left_b[i], if (nchar(together) <= chars + 4L) together else parts),
                       collapse = "\n")
  }
  p_value <- vapply(rows$p.value, function(p) {
    if (is.na(p)) "" else paste0("  ", .apa_p(p, md = FALSE))
  }, "")
  adjusted <- is.finite(rows$p.adjusted) & is.finite(rows$p.value) &
    abs(rows$p.adjusted - rows$p.value) > 1e-12
  p_value[adjusted] <- paste0(
    p_value[adjusted],
    sprintf(" (%s %s)", if (identical(fit$adjust, "holm")) "Holm" else "Bonf.",
            sub("^p = |^p ", "", vapply(rows$p.adjusted[adjusted], .apa_p, "", md = FALSE)))
  )
  leverage <- .hc3_no_interval(if (is.null(marginal)) fit else marginal, rows)
  right_b <- ifelse(
    no_interval,
    paste0(num(rows$estimate), ifelse(leverage, "  no interval (HC3: leverage 1)", "  no interval")),
    paste0(num(rows$estimate), " [", num(rows$conf.low), ", ", num(rows$conf.high), "]", p_value,
           .df_text(rows$df))
  )
  tost_level <- format(100 * (1 - 2 * alpha))
  if (!is.null(tost)) {
    right_b[tost$row] <- sprintf(
      "%s\n%s%% TOST [%s, %s]: %s", right_b[tost$row], tost_level, num(tost$tost.low),
      num(tost$tost.high), tost$outcome
    )
  }

  scale <- .estimation_scale(fit, marginal)
  shown <- .estimation_shown(a$kind, individuals, !is.null(marginal),
                             any(.estimation_adjustments(fit, a)),
                             clusters = !is.null(a$clusters),
                             circles = .draws_points(a, individuals) && any(a$points$kept))
  caption <- .wrap_figure_text(
    c(.estimation_caption_a(fit, marginal, a, individuals),
      .estimation_caption_b(fit, marginal, a, b, tost, alpha, scale, no_interval)),
    .estimation_caption_size
  )
  titles <- c(
    treatment = if (anyNA(rows$condition[rows$block == "treatment"]) && b$several) {
      "Treatment effect: each comparison of the fit"
    } else {
      "Treatment effect: treatment minus control"
    },
    pretest = "Pretest effect: pretested minus unpretested",
    sensitization = if (b$unadjusted) "Sensitization: unadjusted for the pretest" else
      if (length(unlist(lapply(rows$identity, `[[`, "text")))) {
        "Sensitization: the difference within each pair above"
      } else {
        "Sensitization: Pretest x Treatment"
      }
  )
  list(
    left_a = left_a, right_a = right_a, left_b = left_b, right_b = right_b,
    header = sprintf("Estimate [%s%% %s], p", level, if (bootstrap) "interval" else "CI"),
    titles = titles,
    panel_a = paste0("A  ", shown[["title"]]),
    panel_b = if (bootstrap) {
      sprintf("B  Estimates, with %s%% bootstrap percentile intervals", level)
    } else {
      sprintf("B  Estimates, with the %s%% intervals their tests use", level)
    },
    x_title = sprintf(
      if (scale == "outcome units") "%s (A) and difference in %s (B), outcome units" else "%s (A) and %s (B)",
      if (a$kind == "binary") "Proportion" else if (isTRUE(a$exposure)) "Count per unit of exposure" else
        "Posttest",
      if (scale == "outcome units") (if (a$kind == "binary") "proportion" else "posttest") else scale
    ),
    caption = caption,
    alt = .forest_alt(
      sprintf("Solomon estimation plot in two panels: %s, and the estimates with their intervals.",
              shown[["text"]]),
      named, rows, level, tost, tost$row, if (bootstrap) "interval" else "CI", b$digits
    )
  )
}

# What panel A shows: the title of the panel, and the words for the
# alternative text, which name every kind of mark in the panel. Without the
# participants' points (`individuals`), only the bars or the groups' means are
# drawn. `adjusted` says whether the model has a pretest or covariates,
# `clusters` whether the means of the clusters are drawn, and `circles`
# whether participants kept without a pretest are circled.
.estimation_shown <- function(kind, individuals, marginal, adjusted, clusters = FALSE,
                              circles = FALSE) {
  say <- function(title, text, bars = NULL) {
    with <- c(bars,
              if (clusters) sprintf("the %s of each cluster", if (kind == "binary") "proportion" else "mean"),
              if (circles) "a circle around each participant kept without a pretest")
    c(title = title,
      text = paste0(text, if (length(with)) paste(", with", .series_and(with))))
  }
  mean <- if (adjusted) "adjusted mean" else "mean"
  switch(
    kind,
    summary = say("Published group means and standard deviations",
                  "the mean and standard deviation of each group"),
    binary = say(if (marginal) "Observed proportions, with the risks of marginal_solomon()" else
                   "Observed proportion in each group", "the observed proportion of each group",
                 if (marginal) "its risk from marginal_solomon()"),
    raw = if (individuals) {
      say(if (marginal) "Observed counts, with the rates of marginal_solomon()" else
            "Observed scores of the participants analyzed",
          "the observed scores of the participants analyzed",
          if (marginal) "the rate of each group from marginal_solomon()")
    } else if (marginal) {
      say("Rates of marginal_solomon()", "the rate of each group from marginal_solomon()")
    } else {
      say("Observed mean of each group", "the observed mean of each group")
    },
    adjusted = if (individuals) {
      say("Participants, as the model compares them",
          sprintf("the participants analyzed, around the %s of each group", mean))
    } else {
      say(sprintf("%s of each group", .capitalized(mean)), sprintf("the %s of each group", mean))
    }
  )
}

# What the model adjusts the groups' values for: the pretest, covariates.
.estimation_adjustments <- function(fit, a) {
  ml <- inherits(fit, "solomon_ml")
  c(pretest = ml || (!is.null(a$people) && .fit_has_pretest(fit)),
    covariates = !is.null(a$people) && !ml && length(.fit_covariates(fit)) > 0L)
}

# Row labels on lines of `chars` characters. A label that needs more than
# one is broken before the name of its contrast, if it ends with one.
.wrap_row_labels <- function(labels, chars) {
  vapply(labels, function(label) {
    if (nchar(label) <= chars) return(label)
    name <- regmatches(label, regexpr("(ATE \\(avg over pretest\\)|Pretest x Treatment.*)$", label))
    before <- if (length(name)) trimws(substr(label, 1L, nchar(label) - nchar(name))) else ""
    if (!nzchar(before)) return(.wrap_labels(label, chars))
    paste(.wrap_labels(c(before, name), chars), collapse = "\n")
  }, "", USE.NAMES = FALSE)
}

# The scale of panel B.
.estimation_scale <- function(fit, marginal) {
  if (is.null(marginal)) return(.contrast_scale(if (inherits(fit, "solomon_ml")) NULL else fit$family))
  if (is.null(marginal$rates)) "risk difference" else "rate difference"
}

# Where the model compares the pretested participants: the center in the
# words of plot_sensitization() (.sensitization_adjustment()), which give
# the other center when the two differ. Points are moved to it and bars
# stand at it: `by` is the preposition.
.estimation_center <- function(fit, by) {
  if (inherits(fit, "solomon_ml")) return(sprintf("the mean pretest (%s)", .num(fit$pretest_mean)))
  text <- .sensitization_adjustment(fit, fit$pretest_mean)
  text <- gsub("\n", " ", sub("\\.\nPretested participants kept.*$", "", text))
  paste0(
    .minus_numbers(sub("^Adjusted means: pretested groups at ", "", text)),
    if (.has_missing_indicator(fit)) {
      sprintf(" and %s the share kept without a pretest (%s)", by, .prop(.kept_share(fit)))
    }
  )
}

# A minus sign in place of the hyphen of each negative number of a text, and
# of no other hyphen.
.minus_numbers <- function(text) gsub("(?<![[:alnum:]])-(?=[0-9.])", "\u2212", text, perl = TRUE)

.estimation_caption_a <- function(fit, marginal, a, individuals) {
  adjusts <- .estimation_adjustments(fit, a)
  no_bar <- function() .no_bar_text(a$family, any(adjusts), a$kind == "binary")
  exposure <- if ("log_exposure" %in% names(fit$data)) {
    if (isTRUE(a$exposure)) " per unit of exposure" else ", which leave out the exposure"
  }
  marks <- switch(
    a$kind,
    summary = paste("Bars: the groups' means; gray lines: one standard deviation either way.",
                    "The fit holds no participants' scores."),
    adjusted = .moved_text(fit, individuals, adjusts[["pretest"]], adjusts[["covariates"]]),
    binary = paste("Colored marks: observed proportions, with the count behind each.",
                   if (is.null(marginal)) no_bar() else
                     if (identical(marginal$method, "cluster_summary")) {
                       "Bars: the unweighted means of the clusters' proportions."
                     } else {
                       "Bars: the model's standardized risks."
                     }),
    raw = paste(c(
      if (individuals) paste0("Points: the observed scores", exposure, ".") else
        if (is.null(marginal)) paste0("Colored marks: the means of the observed scores", exposure, "."),
      if (is.null(marginal)) no_bar() else "Bars: the model's standardized rates."
    ), collapse = " ")
  )
  analyzed <- if (!is.null(a$people)) {
    n <- sum(a$cells$n_analyzed)
    of <- sum(a$cells$n)
    why <- .not_analyzed_text(a$cells)
    c(
      if (n == of) sprintf("Analyzed: all %d.", n) else
        sprintf("Analyzed: %d of %d%s.", n, of, if (is.null(why)) "" else sprintf(" (%s)", why)),
      .unassigned_text(a$people)
    )
  }
  # Circled where their points are drawn, and named without a circle where
  # no point is.
  kept <- sum(a$points$kept)
  who <- sprintf("%d pretested %s", kept, if (kept == 1L) "participant" else "participants")
  c(paste(c(
    paste("A:", marks),
    "No group has an interval: no test of the fit is about one group's mean.",
    analyzed,
    if (kept) {
      sprintf(if (.draws_points(a, individuals)) {
        "Circled: %s kept without a pretest (missing-indicator method)."
      } else {
        "Kept without a pretest: %s (missing-indicator method)."
      }, who)
    },
    if (!is.null(a$clusters)) {
      sprintf("Open diamonds: the %s of the clusters.",
              if (a$kind == "binary") "proportions" else "means")
    }
  ), collapse = " "))
}

# What panel A draws for a linear model: where its points were moved to, or,
# without points, where its bars are.
.moved_text <- function(fit, individuals, pretest, covariates) {
  center <- if (pretest) .estimation_center(fit, by = if (individuals) "to" else "at")
  if (!individuals) {
    at <- c(if (covariates) "all groups at the covariates' means",
            if (pretest) paste("pretested groups at", center))
    if (!length(at)) return("Bars: the groups' means.")
    return(paste0("Bars: the model's adjusted means, ", paste(at, collapse = "; "), "."))
  }
  if (!pretest && !covariates) {
    return("Points: the participants analyzed. Each bar is the mean of its points.")
  }
  moved <- if (covariates) {
    paste0("each moved by the fitted slopes to the covariates' means",
           if (pretest) paste0(" and, if pretested, to ", center))
  } else {
    paste0("the pretested ones moved by the fitted slope to ", center)
  }
  paste0("Points: the participants analyzed, ", moved,
         ". So each bar is the model's adjusted mean and the mean of its points.")
}

# Why panel A has no bar for a model of proportions (`binary`), or of scores
# on another scale than the outcome's. On the identity link the reason is
# not the scale. A model with an intercept for each group and nothing it
# adjusts for (`adjusted`) fits the observed mean of each group, by the score
# equations of those intercepts. With a pretest or covariates, its values are
# at their means, and what is drawn is not.
.no_bar_text <- function(family, adjusted, binary) {
  if (!identical(family$link, "identity")) {
    return(sprintf("No bar: the model's values are %s.",
                   if (identical(family$link, "logit")) "log odds" else
                     sprintf("on the scale of the %s link", family$link)))
  }
  if (adjusted) {
    return(sprintf("No bar: the model's values are adjusted, and the %s drawn are not.",
                   if (binary) "proportions" else "scores"))
  }
  sprintf("No bar: the model's value for each group is %s.",
          if (binary) "its observed proportion" else "the mean of its scores")
}

.estimation_caption_b <- function(fit, marginal, a, b, tost, alpha, scale, no_interval) {
  rows <- b$rows
  level <- format(100 * b$conf_level)
  bootstrap <- identical(marginal$method, "bootstrap")
  inference <- if (!is.null(marginal)) {
    .marginal_inference_text(marginal, rows$df)
  } else if (a$kind == "summary") {
    sprintf("pooled-variance t tests (df = %s) from the groups' summaries", .df_fmt(fit$df_error))
  } else {
    .effects_for_plot(fit)$inference
  }
  first <- paste0(
    "B: ", level, "% ", if (bootstrap) "bootstrap percentile" else "confidence", " intervals",
    if (!is.null(tost)) {
      sprintf(" (thin) and the %s%% interval of the equivalence test (TOST; thick), with the bounds dashed",
              format(100 * (1 - 2 * alpha)))
    },
    "; ", .scale_label(scale), "; ", inference, "."
  )
  leverage <- if (is.null(marginal)) fit$hc3_leverage else marginal$hc3_leverage
  none <- rows$label[no_interval]
  drawn <- rows$block == "sensitization"
  exact <- all(vapply(rows$identity[drawn], function(x) is.null(x) || x$adds_up, NA))
  paste(c(
    first,
    .estimation_multiplicity(fit, b),
    if (length(none)) {
      if (length(leverage)) sub("^\n", "", .hc3_no_interval_caption(leverage, none)) else
        sprintf("No interval is available for %s.", .series_and(none))
    },
    if (length(b$not_estimated)) {
      sprintf("%s: %s.", if (is.null(marginal)) "Not estimated by this fit" else
        "Not in the result of marginal_solomon()", .series_and(b$not_estimated))
    },
    if (any(rows$flag)) .link_scale_text(fit, unique(rows$contrast[rows$flag]), paste0(.link_scale_mark, " ")),
    if (b$unadjusted) sub("^\n", "", gsub("=\n", "= ", .unadjusted_caption(fit))),
    if (identical(marginal$sensitization_check$contrast, "unadjusted")) {
      paste("The fit names the Pretest x Treatment unadjusted for the pretest as primary; the",
            "one drawn is standardized over the pretest.")
    },
    if (!exact) .rounded_identity_text,
    .own_row_text
  ), collapse = " ")
}

# The inference of a marginal_solomon() result, as its print method words it.
# The interval of the delta method and of cluster summaries is the one its
# test inverts; the percentile interval of the bootstrap is not.
.marginal_inference_text <- function(marginal, df) {
  switch(
    marginal$method,
    delta = sprintf("delta-method intervals from the fit's covariance (%s)", marginal$vcov),
    bootstrap = sprintf(paste(
      "%d cell-stratified resamples (%d failed). Each p uses the bootstrap standard error with a",
      "normal reference, so it does not invert the percentile interval"
    ), as.integer(marginal$R), as.integer(marginal$failures)),
    cluster_summary = paste0(
      "t intervals from unweighted cluster-level summaries, separate variances (Hayes & ",
      "Moulton, 2017), with no adjustment for the pretest or covariates; ", .reference_label(df)
    )
  )
}

# What the p-values in parentheses are adjusted across.
.estimation_multiplicity <- function(fit, b) {
  if (!b$several) return(NULL)
  across <- .adjusted_across(fit, length(b$comparisons),
                             pretest = any(b$rows$contrast == "Pretest effect | treated"))
  if (is.null(across)) return(NULL)
  sprintf(paste("Each p is the test of its own interval; in parentheses, where it differs, the p",
                "%s. The intervals are not adjusted."), across)
}


# ---- Layout --------------------------------------------------------------------

# The inches of a row of height 1.
.estimation_unit <- 0.245

# The place of every row, from the top down: panel A below -1000, where no
# row of panel B is; in panel B the header of the numbers has a row of its
# own, and each block a heading before it.
.estimation_layout <- function(cells, rows, text) {
  lines <- function(left, right) {
    count <- function(x) lengths(strsplit(paste0(x, " "), "\n", fixed = TRUE))
    .forest_row_height(pmax(count(left), count(right)))
  }
  below <- function(top, height) top - cumsum(height) + height / 2
  height_a <- lines(text$left_a, text$right_a)
  height_b <- lines(text$left_b, text$right_b)
  y <- -1
  at <- numeric(nrow(rows))
  headings <- NULL
  for (block in intersect(levels(rows$block), as.character(rows$block))) {
    k <- which(rows$block == block)
    headings <- rbind(headings, data.frame(at = y - 0.5, text = text$titles[[block]],
                                           stringsAsFactors = FALSE))
    at[k] <- below(y - 1, height_b[k])
    y <- y - 1 - sum(height_b[k]) - 0.35
  }
  list(cells = -1000 + below(0, height_a), rows = at, headings = headings, header = -0.5,
       units = sum(height_a) + 0.2 - min(at) + 1.4)
}

# The height of the figure, in inches, at which its rows have the height
# that .estimation_layout() gives them, 7 inches wide.
.estimation_height <- function(place, caption, key_height) {
  round(1.42 + key_height +
          1.08 * .estimation_caption_size / 72 * .count_lines(caption) +
          .estimation_unit * place$units, 1)
}
