# Forest plot of the four Solomon contrasts (issue #27).

.solomon_contrast_order <- c(
  "ATE (avg over pretest)",
  "Pretest x Treatment",
  "Treatment | pretested",
  "Treatment | unpretested"
)

# The pretest (testing) effects (issue #104): pretested minus unpretested
# participants among controls, among treated participants, and their
# equal-weighted average. They follow the four treatment contrasts in the
# effects tables.
.solomon_pretest_order <- c(
  "Pretest effect | control",
  "Pretest effect | treated",
  "Pretest main effect"
)

# The scale of a fit's contrasts, named for the reader (issue #114): outcome
# units on the identity link, otherwise the effect measure of the link, such
# as log odds ratios on the logit link.
.contrast_scale <- function(family) {
  if (is.null(family)) return("outcome units")
  link <- family$link
  if (identical(link, "identity")) return("outcome units")
  if (identical(link, "logit")) return("log odds ratio")
  if (identical(link, "log")) {
    if (identical(family$family, "binomial")) return("log risk ratio")
    if (family$family %in% c("poisson", "quasipoisson") || .is_negbin(family)) {
      return("log rate ratio")
    }
    return("log ratio of means")
  }
  paste(link, "link")
}

# The scale as a parenthetical label ("outcome units", "log odds ratio
# scale") and as a prepositional phrase ("in outcome units", "on the log odds
# ratio scale").
.scale_label <- function(scale) {
  if (identical(scale, "outcome units")) scale else paste(scale, "scale")
}

.scale_phrase <- function(scale) {
  if (identical(scale, "outcome units")) "in outcome units" else paste0("on the ", scale, " scale")
}

# Extract the effects table, confidence level, scale, and inference label
# from a supported fit. `scale` labels the axis; `bounds_scale` says where
# equivalence bounds lie, as in "in outcome units" (issue #114).
.effects_for_plot <- function(fit) {
  if (inherits(fit, c("solomon_glm", "solomon_ngroup"))) {
    scale <- .contrast_scale(fit$family)
    list(
      effects = fit$effects,
      conf_level = fit$conf_level,
      scale = if (identical(scale, "outcome units")) {
        "Estimate (posttest scale)"
      } else {
        sprintf("Estimate (%s)", .scale_label(scale))
      },
      bounds_scale = .scale_phrase(scale),
      inference = .solomon_vcov_label(fit)
    )
  } else if (inherits(fit, "solomon_ml")) {
    list(
      effects = fit$effects,
      conf_level = fit$conf_level,
      scale = "Estimate (posttest scale)",
      bounds_scale = .scale_phrase("outcome units"),
      inference = .ml_inference_label(fit)
    )
  } else if (inherits(fit, "solomon_sem")) {
    .stop_former_sem_labels(fit$effects, "fit_solomon_sem")
    list(
      effects = fit$effects,
      conf_level = fit$conf_level,
      scale = "Estimate (posttest scale)",
      bounds_scale = .scale_phrase("outcome units"),
      inference = .sem_inference_label(fit)
    )
  } else if (inherits(fit, "solomon_sem_latent")) {
    .stop_former_sem_labels(fit$effects, "fit_solomon_sem_latent")
    list(
      effects = fit$effects,
      conf_level = .latent_conf_level(fit),
      scale = "Estimate (latent posttest scale)",
      bounds_scale = "on the latent posttest scale",
      inference = "latent-variable model; lavaan Wald inference"
    )
  } else {
    stop(
      "`fit` must come from fit_solomon_glm(), fit_solomon_ml(), ",
      "fit_solomon_sem(), or fit_solomon_sem_latent().",
      call. = FALSE
    )
  }
}

# The caption line of a plot of a fit whose Pretest x Treatment comes from
# the model without the pretest (issue #143): it is not the difference of
# the two treatment effects drawn beside it. "" for any other fit.
.unadjusted_caption <- function(fit) {
  if (!.unadjusted_primary(fit)) return("")
  paste0("\nPretest x Treatment comes from the model without the pretest (sensitization_contrast =\n",
         "\"unadjusted\"), so it is not the difference between the two treatment effects drawn.")
}

# Describe the reference distribution from the df column.
.reference_label <- function(df) {
  if (is.null(df) || all(is.infinite(df))) return("normal reference")
  finite <- df[is.finite(df)]
  if (length(unique(round(finite, 6))) == 1L) {
    return(sprintf("t reference, %s df", format(round(finite[1], 1), nsmall = 0)))
  }
  "t reference, contrast-specific df"
}

#' Forest plot of the Solomon contrasts
#'
#' `r lifecycle::badge("stable")`
#' Plots the four Solomon contrasts from a fitted model: the average
#' treatment effect across pretest conditions, the Pretest x Treatment
#' sensitization contrast, and the treatment effects among pretested and
#' unpretested participants, each with its confidence interval and a
#' reference line at zero. [plot_solomon_estimation()] draws the same
#' contrasts beside the participants, with their numbers.
#'
#' Estimates and intervals are taken unchanged from the fitted object, so the
#' figure agrees with its printed output, and the caption states the
#' confidence level, the reference distribution, and the inference the model
#' used. For [fit_solomon_ml()], that is its default Satterthwaite inference
#' (Satterthwaite, 1946; Welch, 1947) or van Engelenburg's (1999)
#' large-sample Wald inference, and for [fit_solomon_sem()] it is the one
#' that its `inference` names: for the four-group model Satterthwaite
#' inference as above, for the ANCOVA mode the small-sample corrections of
#' Ozenne et al. (2020), or lavaan's Wald inference. Contrasts a model does
#' not estimate are omitted and named in the caption rather than drawn as
#' zero. When the degrees of freedom differ from contrast to contrast, as
#' with cluster-robust (CR2) standard errors, each row gives its own.
#'
#' The label of Pretest x Treatment writes it out as the treatment effect
#' with a pretest minus the one without and, with `pretest_effects = TRUE`,
#' also as the pretest effect with the treatment minus the one without. Its
#' interval, not the gap between the two effects, shows whether they differ:
#' without any sensitization, one of the two is often significant and the
#' other not, so that comparing their significance misleads (Gelman & Stern,
#' 2006). On the scale of a link, a section sign marks the contrasts that do
#' not compare like with like when the fit has a pretest score, for which
#' [equivalence_solomon()] warns (Daniel et al., 2021).
#'
#' For a fit with `sensitization_contrast = "unadjusted"` (issue #143), the
#' Pretest x Treatment row comes from the model without the pretest, so it
#' is not the difference between the two treatment effects drawn, and the
#' caption says so. Its label then writes no difference.
#'
#' @section Designs with several treatments:
#' For a fit from [fit_solomon_glm()] with several treatments and a control,
#' the figure has one panel for each of the four contrasts and one row in
#' each panel for each comparison, such as `"RP vs Control"`, in the order of
#' the fit. The intervals are the unadjusted ones the fit reports. The
#' caption names the adjustment the fit applied to its p-values, by default
#' Holm's (1979) procedure, and says that the intervals are not adjusted.
#' With `bounds`, the band and the equivalence interval are drawn on every
#' Pretest x Treatment row, and the caption gives each comparison's TOST
#' outcome, not adjusted for the other comparisons.
#'
#' With `pretest_effects = TRUE`, the pretest effects have a panel each, with
#' one row for each condition. The figure then has seven panels and needs a
#' height of about 8.5 inches for two treatments, or 9.5 with `bounds`. More
#' treatments, and names that make labels of several lines, need more: four
#' treatments with long names and cluster-robust standard errors about 10
#' inches, and 13 with the pretest effects. All pairs of conditions
#' (`contrasts = "pairwise"`) need the most: with such names and the pretest
#' effects, at least about 11 inches for two treatments, 16 for three, and
#' 23 for four, and 1 inch more with `bounds`.
#'
#' @section Equivalence bounds:
#' With `bounds`, the Pretest x Treatment row shows the two one-sided tests
#' (TOST) of [equivalence_solomon()]. Equivalence holds when the 1 - 2
#' `alpha` interval, the 90% interval when `alpha = 0.05`, lies inside the
#' bounds (Schuirmann, 1987; Lakens, 2017), so that interval is drawn as a
#' thick bar inside the thin `conf_level` interval of the fit, over a shaded
#' band whose edges, at the bounds, are dashed lines. The thin interval is
#' the one the fit reports for the test against zero; a 95% interval can
#' cross a bound when the 90% interval does not, and the contrast is still
#' statistically equivalent. The caption states both confidence levels, the
#' scale of the bounds, and the TOST outcome: equivalent, trivial, different,
#' or inconclusive (Lakens, 2017). On a fit with a pretest covariate and a
#' noncollapsible link, such as the logit, the figure gives the warning that
#' [equivalence_solomon()] gives (`solomonR_link_scale_warning`): on that
#' scale the Pretest x Treatment contrast is nonzero whenever the pretest
#' predicts the outcome, even without sensitization.
#'
#' A fit from [fit_solomon_sem()] does not take `bounds`:
#' [equivalence_solomon()] does not accept it, and no one-sided test of its
#' contrasts has been validated.
#'
#' @param fit A fit from [fit_solomon_glm()], [fit_solomon_ml()],
#'   [fit_solomon_sem()], or [fit_solomon_sem_latent()].
#' @param bounds Optional equivalence bounds for the sensitization contrast,
#'   as one positive number or `c(lower, upper)`, on the scale of the
#'   contrast, drawn as a shaded band on that row with the TOST interval
#'   (see "Equivalence bounds"). Use the same bounds as
#'   [equivalence_solomon()], fixed before the data were examined.
#' @param alpha Significance level of each one-sided test when `bounds` is
#'   supplied, as in [equivalence_solomon()]. The thick interval has
#'   confidence level 1 - 2 `alpha`. Default is 0.05.
#' @param pretest_effects Logical; if `TRUE`, also draw the pretest effects of
#'   the fit (see [fit_solomon_glm()]): among treated participants, among
#'   controls, and their average. Default is `FALSE`. (The default in
#'   [plot_solomon_estimation()] is `TRUE`.)
#'
#' @return A ggplot object, with alternative text made from the numbers
#'   ([ggplot2::get_alt_text()]).
#'
#' @references
#' Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from oranges:
#' Comparing noncollapsible effect estimators and their standard errors after
#' adjustment for different covariate sets. *Biometrical Journal, 63*(3),
#' 528–557. https://doi.org/10.1002/bimj.201900297
#'
#' Gelman, A., & Stern, H. (2006). The difference between "significant" and
#' "not significant" is not itself statistically significant. *The American
#' Statistician, 60*(4), 328–331. https://doi.org/10.1198/000313006X152649
#'
#' Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#' *Scandinavian Journal of Statistics, 6*(2), 65–70.
#' https://www.jstor.org/stable/4615733
#'
#' Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
#' correlations, and meta-analyses. *Social Psychological and Personality
#' Science, 8*(4), 355–362. https://doi.org/10.1177/1948550617697177
#'
#' Ozenne, B., Fisher, P. M., & Budtz-Jørgensen, E. (2020). Small sample
#' corrections for Wald tests in latent variable models. *Journal of the
#' Royal Statistical Society Series C: Applied Statistics, 69*(4), 841–861.
#' https://doi.org/10.1111/rssc.12414
#'
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#' variance components. *Biometrics Bulletin, 2*(6), 110–114.
#' https://doi.org/10.2307/3002019
#'
#' Schuirmann, D. J. (1987). A comparison of the two one-sided tests procedure
#' and the power approach for assessing the equivalence of average
#' bioavailability. *Journal of Pharmacokinetics and Biopharmaceutics, 15*(6),
#' 657–680. https://doi.org/10.1007/BF01068419
#'
#' van Engelenburg, G. (1999). *Statistical analysis for the Solomon four-group
#' design* (Research Report 99-06). University of Twente. ERIC.
#' https://eric.ed.gov/?id=ED435692
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#'
#' @examples
#' fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
#' plot_solomon_effects(fit)
#'
#' # Illustrative bounds only; fix them before examining the data. The thick
#' # bar is the 90% interval of the equivalence test.
#' plot_solomon_effects(fit, bounds = 7.5)
#'
#' # A six-group design: two treatments and a control.
#' fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
#'                         control = "Control", data = mai2020)
#' plot_solomon_effects(fit6)
#'
#' @export
plot_solomon_effects <- function(fit, bounds = NULL, alpha = 0.05, pretest_effects = FALSE) {

  .check_tost_alpha(alpha)
  .check_flag(pretest_effects, "pretest_effects")

  x <- .effects_for_plot(fit)
  # equivalence_solomon() refuses these fits, and the protocol on issue #117
  # validates no one-sided test of them, so none is drawn.
  if (!is.null(bounds) && inherits(fit, "solomon_sem")) {
    stop("`bounds` are not available for a fit from fit_solomon_sem(): they draw the two ",
         "one-sided tests of equivalence_solomon(), which accepts fits from ",
         "fit_solomon_glm() and fit_solomon_ml().", call. = FALSE)
  }
  several <- inherits(fit, "solomon_ngroup")
  eff <- x$effects
  if (!"df" %in% names(eff)) eff$df <- Inf
  wanted <- c(.solomon_contrast_order, if (pretest_effects) .solomon_pretest_order)
  eff <- eff[eff$contrast %in% wanted, , drop = FALSE]
  comparisons <- if (several) unique(eff$comparison[eff$contrast %in% .solomon_contrast_order])
  row_name <- function(rows) {
    if (several) paste0(rows$comparison, ": ", rows$contrast, recycle0 = TRUE) else rows$contrast
  }
  estimated <- is.finite(eff$estimate) & is.finite(eff$conf.low) & is.finite(eff$conf.high)
  # Under HC3, a contrast that depends on a participant whose leverage is 1
  # has an estimate but no interval (issue #173); it is left out and named
  # apart from the contrasts the model does not estimate.
  undefined <- .hc3_no_interval(fit, eff)
  no_interval <- row_name(eff[undefined, , drop = FALSE])
  no_interval_pt <- any(undefined & eff$contrast == "Pretest x Treatment")
  omitted <- if (several) row_name(eff[!estimated & !undefined, , drop = FALSE]) else
    setdiff(wanted, eff$contrast[estimated | undefined])
  identities <- .effects_identities(eff[is.finite(eff$estimate), , drop = FALSE], fit, several)
  eff <- eff[estimated, , drop = FALSE]
  if (nrow(eff) == 0L) {
    stop("The fit reports no Solomon contrasts with confidence intervals.", call. = FALSE)
  }

  # The rows, from the bottom of a panel to its top.
  present <- wanted[wanted %in% eff$contrast]
  if (several) {
    order <- c(comparisons, setdiff(unique(eff$comparison), comparisons))
    eff$comparison <- factor(eff$comparison, levels = rev(order[order %in% eff$comparison]))
    eff$contrast <- factor(eff$contrast, levels = present)
  } else {
    eff$contrast <- factor(eff$contrast, levels = rev(present))
    eff$at <- as.integer(eff$contrast)
  }

  tost <- NULL
  if (!is.null(bounds)) {
    bounds <- .equivalence_bounds(bounds)
    if (!"Pretest x Treatment" %in% present) {
      .stop_hc3_no_interval(fit, no_interval_pt)
      stop("`bounds` apply to the Pretest x Treatment contrast, which this fit does not estimate.",
           call. = FALSE)
    }
    # The same warning as equivalence_solomon() for a link-scale contrast
    # that does not compare like with like (issue #114).
    .warn_link_scale(fit, "Pretest x Treatment")
    # The TOST interval (1 - 2 alpha) of equivalence_solomon(), from the
    # same estimate, standard error, and reference distribution (issue
    # #107), for each comparison.
    tost <- .tost_rows(eff[eff$contrast == "Pretest x Treatment", , drop = FALSE], bounds, alpha)
  }

  flagged <- .link_scale_flags(fit, as.character(eff$contrast))
  text <- .effects_text(fit, x, eff, identities, flagged, tost, bounds, alpha, omitted,
                        no_interval, several, comparisons)
  if (several) {
    # The panels share one axis of rows, 1000 apart, so that a place names
    # one row. A label of more lines has a higher row.
    at <- numeric(nrow(eff))
    height <- .forest_row_height(vapply(text$labels, .count_lines, 1, USE.NAMES = FALSE))
    for (i in seq_along(present)) {
      k <- which(eff$contrast == present[i])
      k <- k[order(as.integer(eff$comparison[k]))]
      at[k] <- cumsum(height[k]) - height[k] / 2 - 1000 * i
    }
    eff$at <- at
    if (!is.null(tost)) tost$at <- at[eff$contrast == "Pretest x Treatment"]
  }
  mapping <- if (several) ggplot2::aes(x = estimate, y = at) else
    ggplot2::aes(x = estimate, y = contrast)
  p <- ggplot2::ggplot(eff, mapping) +
    # The other layers place the rows by number; this one names them.
    ggplot2::geom_blank() +
    (if (several) {
      ggplot2::scale_y_continuous(breaks = eff$at, labels = text$labels, minor_breaks = NULL,
                                  expand = ggplot2::expansion(add = 0.6))
    } else {
      ggplot2::scale_y_discrete(labels = stats::setNames(text$labels, eff$contrast))
    }) +
    .forest_layers(eff, zero = ggplot2::geom_vline(xintercept = 0, linetype = "dashed"),
                   tost = tost, bounds = bounds, same_level = .same_level(alpha, x$conf_level)) +
    ggplot2::scale_x_continuous(labels = .analysis_minus_labels) +
    ggplot2::labs(x = x$scale, y = NULL, title = "Solomon contrasts", caption = text$caption,
                  alt = text$alt) +
    .figure_theme()
  if (several) {
    facet <- list(facets = ~ contrast, ncol = 1, scales = "free_y",
                  labeller = ggplot2::as_labeller(text$strips))
    if (.facet_space()) facet$space <- "free_y"
    p <- p + do.call(ggplot2::facet_wrap, facet) +
      ggplot2::theme(strip.text = ggplot2::element_text(hjust = 0, face = "bold"))
  }
  p
}

# The identity of each Pretest x Treatment row of `eff`, a list named by its
# comparison, or by its contrast for one treatment. The pretest effects are a
# second difference only where the figure draws them.
.effects_identities <- function(eff, fit, several) {
  sensitization <- eff[eff$contrast == "Pretest x Treatment", , drop = FALSE]
  digits <- .text_digits(c(eff$estimate, eff$conf.low, eff$conf.high), 2L)
  out <- lapply(seq_len(nrow(sensitization)), function(i) {
    comparison <- if (several) sensitization$comparison[i]
    each <- .sensitization_identity(sensitization$estimate[i],
                                    .identity_pairs(eff, comparison, fit$weights), digits)
    each$result <- .num(sensitization$estimate[i], digits)
    each
  })
  stats::setNames(out, if (several) sensitization$comparison else sensitization$contrast)
}

# The labels of the rows, the titles of the panels (`strips`), the caption,
# and the alternative text of plot_solomon_effects().
.effects_text <- function(fit, x, eff, identities, flagged, tost, bounds, alpha, omitted,
                          no_interval, several, comparisons) {
  unadjusted <- .unadjusted_primary(fit)
  contrast <- as.character(eff$contrast)
  sensitization <- contrast == "Pretest x Treatment"
  own <- if (several) as.character(eff$comparison) else contrast
  labels <- if (several) own else
    paste0(contrast, ifelse(sensitization & unadjusted, ", unadjusted for the pretest", ""))
  mark <- paste0(.df_text(eff$df), ifelse(flagged, paste0(" ", .link_scale_mark), ""))
  labels <- mapply(.marked_label, labels, mark, MoreArgs = list(width = 34L), USE.NAMES = FALSE)
  written <- character()
  exact <- TRUE
  for (i in which(sensitization)) {
    each <- identities[[own[i]]]
    if (!length(each$text)) next
    written <- union(written, names(each$text))
    exact <- exact && each$adds_up
    sums <- paste(each$text, "=", each$result)
    labels[i] <- if (several && length(sums) == 1L && nchar(labels[i]) + nchar(sums) < 40L) {
      paste0(labels[i], ": ", sums)
    } else {
      paste(c(labels[i], sums), collapse = "\n")
    }
  }
  present <- levels(eff$contrast)
  strips <- stats::setNames(present, present)
  if (unadjusted) {
    strips[present == "Pretest x Treatment"] <- "Pretest x Treatment, unadjusted for the pretest"
  }

  level <- format(100 * x$conf_level)
  thin <- if (is.null(bounds)) "" else " (thin bars)"
  # The inference, with its sources, goes on its own line: with the
  # confidence level and reference distribution, one line is too long for a
  # figure of ordinary width.
  reference <- .reference_label(eff$df)
  lines <- if (several) {
    across <- .adjusted_across(fit, length(comparisons),
                               pretest = "Pretest effect | treated" %in% contrast)
    c(sprintf("%s%% confidence intervals%s, not adjusted for multiple comparisons.", level, thin),
      sprintf("Inference: %s; %s.", x$inference, reference),
      if (!is.null(across)) {
        sprintf("The fit's p-values are %s.", across)
      } else if (identical(fit$adjust, "none")) {
        "The fit's p-values are not adjusted for multiple comparisons."
      } else {
        "With one comparison, the treatment contrasts need no adjustment for multiple comparisons."
      })
  } else {
    c(sprintf("%s%% confidence intervals%s; %s.", level, thin, reference),
      sprintf("Inference: %s.", x$inference))
  }
  between <- if (several) "; " else ", "
  one_line <- function(text) gsub("=\n", "= ", sub("^\n", "", text), fixed = FALSE)
  caption <- c(
    lines,
    if (length(omitted)) {
      paste0("Not estimated by this model: ", paste(omitted, collapse = between), ".")
    },
    if (length(no_interval)) {
      one_line(.hc3_no_interval_caption(fit$hc3_leverage, no_interval, between))
    },
    if (unadjusted) one_line(.unadjusted_caption(fit)),
    if (any(flagged)) .link_scale_text(fit, unique(contrast[flagged]), paste0(.link_scale_mark, " ")),
    if (!is.null(tost)) {
      outcomes <- if (several) {
        paste0("TOST outcomes, not adjusted for multiple comparisons: ",
               paste(sprintf("%s, %s", own[sensitization], tost$outcome), collapse = "; "), ".")
      } else {
        paste0("TOST outcome: ", tost$outcome, ".")
      }
      c(sprintf("Shaded band%s: equivalence bounds for sensitization (%s to %s) %s.",
                if (several) "s" else "", .minus(format(bounds[["lower"]])),
                .minus(format(bounds[["upper"]])), x$bounds_scale),
        .tost_caption(tost, alpha, bar = if (several) "Thick bars" else "Thick bar"),
        outcomes)
    },
    if (several && length(written)) {
      paste0("With each comparison of Pretest x Treatment: its effect among the pretested minus its ",
             "effect among the unpretested",
             if ("pretest" %in% written) {
               ", and the pretest effect of its first condition minus that of its second"
             }, ".")
    },
    paste(c(if (!exact) .rounded_identity_text,
            if (any(sensitization) && nrow(eff) > 1L) .own_row_text), collapse = " ")
  )
  list(
    labels = labels, strips = strips,
    caption = .wrap_figure_text(caption[nzchar(caption)], .figure_caption_size),
    alt = .forest_alt("Forest plot of the Solomon contrasts of a fit, with their intervals.",
                      paste0(if (several) paste0(own, ": "), contrast,
                             ifelse(sensitization & unadjusted, ", unadjusted for the pretest", "")),
                      eff, level, tost, which(sensitization))
  )
}

# A row label on lines of `width` characters, with its `mark`: ", df 5.9",
# the mark of a link scale, both, or "". The df stay with their number, on a
# line of their own when the last line has no room for them.
.marked_label <- function(label, mark, width) {
  label <- .wrap_labels(label, width)
  last <- nchar(sub("^.*\n", "", label))
  if (startsWith(mark, ", ") && last + nchar(mark) > width) mark <- sub("^, ", ",\n", mark)
  paste0(label, mark)
}

# The rows of the effects table `eff` of a fit_solomon_glm() fit that have
# an estimate but no interval because their HC3 standard error is undefined:
# they depend on a participant whose leverage is 1 (issue #173;
# `fit$hc3_leverage`). FALSE for every row of any other fit.
.hc3_no_interval <- function(fit, eff) {
  if (!length(fit$hc3_leverage)) return(rep(FALSE, nrow(eff)))
  is.finite(eff$estimate) & is.na(eff$std.error)
}

# The caption line naming the contrasts `labels` left out of a plot because
# their HC3 standard error is undefined, given the participants `rows` at
# leverage 1; "" when there are none.
.hc3_no_interval_caption <- function(rows, labels, sep = ", ") {
  if (!length(labels)) return("")
  paste0("\nNo interval, as the HC3 standard error is undefined (leverage 1 for ",
         if (length(rows) == 1L) "participant " else "participants ",
         paste(rows, collapse = ", "), "): ", paste(labels, collapse = sep), ".")
}

# Stops when equivalence bounds are asked for a contrast without an
# interval because its HC3 standard error is undefined (`undefined`).
.stop_hc3_no_interval <- function(fit, undefined) {
  if (!isTRUE(undefined)) return(invisible(NULL))
  stop(
    "`bounds` apply to the Pretest x Treatment contrast, whose HC3 standard error is ",
    "undefined in this fit: it depends on a participant whose leverage is 1 (",
    .hc3_rows_phrase(fit$hc3_leverage), "). Refit with ",
    "`robust = \"none\"` to test it.",
    call. = FALSE
  )
}

# The two one-sided tests of the rows `eff` of an effects table (estimate,
# std.error, df), as equivalence_solomon() computes them: one row per
# effect, with the 1 - 2 alpha interval (`tost.low`, `tost.high`) and the
# outcome.
.tost_rows <- function(eff, bounds, alpha) {
  df <- if ("df" %in% names(eff)) eff$df else rep(Inf, nrow(eff))
  results <- lapply(seq_len(nrow(eff)), function(i) {
    .tost(eff$estimate[i], eff$std.error[i], df[i], bounds, alpha)
  })
  out <- eff
  out$tost.low <- vapply(results, `[[`, numeric(1), "conf.low")
  out$tost.high <- vapply(results, `[[`, numeric(1), "conf.high")
  out$outcome <- vapply(results, `[[`, character(1), "outcome")
  out
}

# The caption line that says what the thick bar is.
.tost_caption <- function(tost, alpha, bar) {
  sprintf("%s: %s%% interval of the equivalence test (TOST, alpha = %s).", bar,
          format(100 * (1 - 2 * alpha)), format(alpha))
}
