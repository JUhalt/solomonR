# The forest of a fit's contrasts, shared by plot_solomon_effects() and panel B
# of plot_solomon_estimation() (issue #198, row E6 of the figures record): the
# marks, the identity of the sensitization contrast, and the note on contrasts
# of a link scale. A figure gives the place of each row, so that the two can
# lay their rows out in their own ways.

utils::globalVariables(c("at", "tost.low", "tost.high", "shape", "fill", "xmin", "xmax", "ymin",
                         "ymax"))

# The marks of the rows `rows`, each at the height `at`: the zero line `zero`
# (a layer), the thin interval of the fit, and the point. A row without an
# interval is a hollow point. `rows` can hold `colour` and `shape`; they are
# black circles otherwise. With `tost` (.tost_rows(), with `at`) and `bounds`:
# - a grey band at the bounds, outlined by dashed lines. The band alone has a
#   contrast of 1.32 to 1 against white, below the 3 to 1 that graphical
#   objects need (WCAG 2.2, success criterion 1.4.11);
# - the 1 - 2 alpha interval of the equivalence test as a thick bar over the
#   thin interval. When both have the same confidence level, `same_level`,
#   the bar would cover the thin interval, so it is drawn see-through.
.forest_layers <- function(rows, zero, tost = NULL, bounds = NULL, same_level = FALSE,
                           half = 0.4, cap = 0.2) {
  if (is.null(rows$colour)) rows$colour <- "black"
  if (is.null(rows$shape)) rows$shape <- 21L
  interval <- is.finite(rows$conf.low) & is.finite(rows$conf.high)
  rows$fill <- ifelse(interval, rows$colour, "white")
  thin <- rows[interval, , drop = FALSE]
  band <- edges <- bar <- NULL
  if (!is.null(tost)) {
    area <- tost
    area$xmin <- bounds[["lower"]]
    area$xmax <- bounds[["upper"]]
    area$ymin <- area$at - half
    area$ymax <- area$at + half
    band <- ggplot2::geom_rect(
      data = area,
      ggplot2::aes(xmin = xmin, xmax = xmax, ymin = ymin, ymax = ymax),
      fill = "grey88", inherit.aes = FALSE, show.legend = FALSE
    )
    sides <- rbind(transform(area, x = xmin), transform(area, x = xmax))
    edges <- ggplot2::geom_segment(
      data = sides, ggplot2::aes(x = x, xend = x, y = ymin, yend = ymax),
      linetype = "22", colour = "grey25", linewidth = 0.55, inherit.aes = FALSE
    )
    bar <- ggplot2::geom_linerange(
      data = tost, ggplot2::aes(xmin = tost.low, xmax = tost.high, y = at),
      linewidth = 1.8, orientation = "y", inherit.aes = FALSE,
      alpha = if (same_level) 0.35 else 1
    )
  }
  list(
    band, edges, zero,
    if (nrow(thin)) {
      ggplot2::geom_errorbar(
        data = thin,
        ggplot2::aes(xmin = conf.low, xmax = conf.high, y = at, colour = I(colour)),
        width = cap, orientation = "y", inherit.aes = FALSE, show.legend = FALSE
      )
    },
    bar,
    ggplot2::geom_point(
      data = rows,
      ggplot2::aes(x = estimate, y = at, colour = I(colour), fill = I(fill), shape = I(shape)),
      size = 2.8, inherit.aes = FALSE, show.legend = FALSE
    )
  )
}

# Whether the interval of the equivalence test and that of the fit have the
# same confidence level.
.same_level <- function(alpha, conf_level) isTRUE(all.equal(1 - 2 * alpha, conf_level))

# Identity D1 of the figures record: Pretest x Treatment is the difference of
# the treatment effects with and without a pretest, and of the pretest effects
# with and without the treatment,
#   (T|P - T|U) = (P|T - P|C) = Pretest x Treatment.
# `estimate` is the drawn contrast, and `pairs` lists the two terms of each
# difference, the minuend first, NA where a term is not drawn. A difference
# that is not the contrast is not written: an interaction unadjusted for the
# pretest (`sensitization_contrast = "unadjusted"`, issue #143) comes from
# another model than the effects drawn beside it, and so do the pretest
# effects of a comparison of more than two conditions. Returns the
# differences as text, with the names of `pairs`, and whether the printed
# numbers add up: each identity is exact, and its rounded terms need not be.
.sensitization_identity <- function(estimate, pairs, digits = 2L) {
  holds <- vapply(pairs, function(v) {
    all(is.finite(c(v, estimate))) &&
      abs(v[1] - v[2] - estimate) <= 1e-8 * max(abs(c(v, estimate)))
  }, NA)
  pairs <- pairs[holds]
  text <- vapply(pairs, function(v) {
    v <- round(v, digits)
    sprintf("%s %s %s", .num(v[1], digits), .minus("-"),
            if (v[2] < 0) paste0("(", .num(v[2], digits), ")") else .num(v[2], digits))
  }, "")
  adds_up <- vapply(pairs, function(v) {
    abs(round(v[1], digits) - round(v[2], digits) - round(estimate, digits)) < 0.5 * 10^-digits
  }, NA)
  list(text = text, adds_up = all(adds_up))
}

# The two pairs, `treatment` and `pretest`, of a row of the effects table
# `eff`, for the comparison `comparison` of a design with several treatments.
# The pretest effects of a comparison are those of the condition weighted +1
# and of the one weighted -1; a comparison with other weights has none.
.identity_pairs <- function(eff, comparison = NULL, weights = NULL) {
  value <- function(contrast, where = NULL) {
    k <- eff$contrast == contrast
    if (!is.null(where)) k <- k & eff$comparison == where
    if (sum(k) == 1L) eff$estimate[k] else NA_real_
  }
  treatment <- c(value("Treatment | pretested", comparison),
                 value("Treatment | unpretested", comparison))
  if (is.null(comparison)) {
    return(list(treatment = treatment,
                pretest = c(value("Pretest effect | treated"), value("Pretest effect | control"))))
  }
  pretest <- c(NA_real_, NA_real_)
  if (comparison %in% rownames(weights)) {
    w <- weights[comparison, ]
    pair <- names(w)[c(which(w == 1), which(w == -1))]
    if (sum(w != 0) == 2L && length(pair) == 2L) {
      at <- function(condition) {
        k <- eff$comparison == condition & eff$contrast %in% .solomon_pretest_order[1:2]
        if (sum(k) == 1L) eff$estimate[k] else NA_real_
      }
      pretest <- c(at(pair[1]), at(pair[2]))
    }
  }
  list(treatment = treatment, pretest = pretest)
}

# The sentence for a caption when a printed identity does not add up.
.rounded_identity_text <- paste(
  "Each identity is exact; its terms are rounded, so the printed arithmetic can be off in",
  "the last digit."
)

# What keeps a reader from taking the gap between two rows for a test of it.
.own_row_text <- "Read sensitization from its own row, not from the gap between two other rows."

# Which of the contrasts `contrasts` of a fit .warn_link_scale() warns about:
# with a pretest score, the pretest effects on any link but the identity, and
# Pretest x Treatment on any link but the identity and the log. It is asked
# contrast by contrast, so that the figures and the warnings agree. An
# unadjusted Pretest x Treatment (issue #143) is never flagged, as
# fit_solomon_glm() makes it primary on the identity and the log link only.
.link_scale_flags <- function(fit, contrasts) {
  vapply(contrasts, function(contrast) {
    flagged <- FALSE
    withCallingHandlers(
      .warn_link_scale(fit, contrast),
      solomonR_link_scale_warning = function(w) {
        flagged <<- TRUE
        invokeRestart("muffleWarning")
      }
    )
    flagged
  }, NA, USE.NAMES = FALSE)
}

# The mark of the contrasts that .warn_link_scale() warns about: a section
# sign. The pdf() device writes text in an 8-bit encoding, by default ISO
# Latin 1 on Linux and macOS, which has a section sign but no dagger: a dagger
# becomes a dot there, and under R CMD check --as-cran an error.
.link_scale_mark <- "\u00a7"

# Why the flagged contrasts `contrasts` of a fit do not compare like with
# like, for a caption, in the terms of .warn_link_scale(); NULL when there are
# none. `mark` is the sign that the rows carry.
.link_scale_text <- function(fit, contrasts, mark = "") {
  if (!length(contrasts)) return(NULL)
  why <- c(
    if ("Pretest x Treatment" %in% contrasts) {
      paste("Pretest x Treatment compares a treatment effect conditional on the pretest with a",
            "marginal one (Daniel et al., 2021)")
    },
    if (any(contrasts %in% .solomon_pretest_order)) {
      paste("a pretest effect compares a fitted mean at the mean pretest with a mean over",
            "unmeasured pretests")
    }
  )
  paste0(mark, "On the ", .contrast_scale(stats::family(fit$model)), " scale, with a pretest score, ",
         paste(why, collapse = "; "), ".",
         if (!inherits(fit, "solomon_ngroup") && .marginal_takes(fit$family, fit$robust)) {
           " See marginal_solomon()."
         })
}

# What the adjusted p-values of a fit with several treatments are adjusted by
# and across, as in "adjusted by Holm's (1979) procedure: each treatment
# contrast across the 3 comparisons". The fit adjusts each of the four
# treatment contrasts across its comparisons, whose number is `comparisons`,
# and the treatments' pretest effects, one for each, across the treatments
# (.fit_solomon_ngroup()); so the two numbers differ for all pairs and for
# custom comparisons. `pretest` says whether the figure draws the treatments'
# pretest effects. NULL when no p-value of a row drawn is adjusted.
.adjusted_across <- function(fit, comparisons, pretest) {
  if (identical(fit$adjust, "none")) return(NULL)
  treatments <- length(fit$conditions$condition) - 1L
  across <- c(
    if (comparisons > 1L) sprintf("each treatment contrast across the %d comparisons", comparisons),
    if (pretest && treatments > 1L) {
      sprintf("each treatment's pretest effect across the %d treatments", treatments)
    }
  )
  if (!length(across)) return(NULL)
  sprintf("adjusted by %s: %s", .adjust_label(fit$adjust), paste(across, collapse = ", "))
}

# Whether the finite degrees of freedom `df` differ from row to row, so that
# a figure gives them by row.
.df_by_row <- function(df) length(unique(round(df[is.finite(df)], 6))) > 1L

# ", df 5.9" for each row, or "" when all rows have the same.
.df_text <- function(df) {
  if (!.df_by_row(df)) return(rep("", length(df)))
  ifelse(is.finite(df), paste0(", df ", sub("\\.0$", "", formatC(df, format = "f", digits = 1))), "")
}

# Alternative text of a forest: `lead`, every row under its name `named` with
# its interval, the outcome of each equivalence test, whose rows are
# `tested`, and one sentence of pattern (Lundgard & Satyanarayan, 2022):
# which intervals exclude zero. `word` is what an interval is called.
.forest_alt <- function(lead, named, rows, level, tost = NULL, tested = NULL, word = "CI",
                        digits = .text_digits(c(rows$estimate, rows$conf.low, rows$conf.high), 2L)) {
  num <- function(x) .num(x, digits)
  none <- !(is.finite(rows$conf.low) & is.finite(rows$conf.high))
  each <- ifelse(none, sprintf("%s: %s, no interval", named, num(rows$estimate)),
                 sprintf("%s: %s, %s%% %s %s to %s", named, num(rows$estimate), level, word,
                         num(rows$conf.low), num(rows$conf.high)))
  excludes <- named[!none & (rows$conf.low > 0 | rows$conf.high < 0)]
  paste(c(
    lead,
    paste0(paste(each, collapse = "; "), "."),
    if (!is.null(tost)) {
      sprintf("Equivalence test of %s.",
              paste(sprintf("%s: %s", named[tested], tost$outcome), collapse = "; "))
    },
    if (length(excludes)) {
      sprintf("Intervals that exclude zero: %s.", paste(excludes, collapse = ", "))
    } else {
      "No interval excludes zero."
    }
  ), collapse = " ")
}

# The height of a row for a label of `lines` lines, where a row of one line
# has the height 1. In plot_solomon_estimation() that is 0.245 inches, of
# which a line takes 0.6 (9.3 points, 0.95 * 1.2 apart).
.forest_row_height <- function(lines) pmax(1, 0.6 * lines + 0.3)
