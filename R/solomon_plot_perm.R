#' Plot permutation distribution for a Solomon contrast
#'
#' `r lifecycle::badge("stable")`
#' Draws the permutation distribution of the test statistic. The test is
#' two-sided, so dashed lines mark both plus and minus the observed
#' statistic, and the bars of both tails are filled: the filled bars hold
#' exactly the statistics the p-value counts. The subtitle reports the same
#' p-value as [perm_solomon()], to three decimals without the leading zero,
#' or as "p < .001", and says whether it came from every possible allocation
#' or from sampled permutations; when every allocation was used, it also
#' gives the smallest p-value the design can reach.
#'
#' @details
#' **The filled bars.** A statistic counts toward the p-value when it is at
#' least as extreme as the observed one in either direction, ties included,
#' by the rule of [perm_solomon()] (Phipson & Smyth, 2010), and each
#' statistic is filled by that rule. The bars are centered on zero and, when
#' the observed statistic is not close to zero, their widths are chosen so
#' that plus and minus the observed statistic are bar edges; otherwise the
#' bar at zero is split into the part that counts and the part that does
#' not. The caption gives the numbers behind the p-value: b / M when every
#' allocation was used, and (b + 1) / (m + 1) otherwise. It says so when no
#' statistic counts and no bar is dark.
#'
#' **The p-value** is the object's `p_perm`. An object without it is recounted
#' from `z_perm` by the rule of [perm_solomon()], with the tie window and the
#' unit's floor that the object records (`tie_tolerance` and `tie_scale`),
#' over the entries that are not `NA` (permutations left out). An object
#' saved by solomonR 0.8.2 or earlier records neither and is recounted as
#' `plot_perm()` recounted it then: with a window of a relative 1e-10 and,
#' for the difference statistic, the largest permuted difference as the
#' unit, with no floor.
#'
#' **The smallest attainable p-value** is the share of allocations tied with
#' the most extreme one. With few clusters it can be above .05, and then no
#' result of the study could be significant at that level.
#'
#' **Infinite statistics** (an emptied or constant arm, or separation; at the
#' cluster level, constant arms) count in the p-value but have no place on
#' the axis. They are drawn as one bar to the right of the axis, off its
#' scale, labeled with their number; the sign of an infinite statistic is
#' not recorded. The caption says how many there are, and whether the
#' observed statistic is infinite, in which case no line marks it and only
#' the infinite statistics count.
#'
#' **The scale.** The x axis names the statistic: the contrast divided by its
#' standard error, or, for `statistic = "difference"`, the contrast itself
#' and its scale, such as outcome units or log odds ratios. An object saved
#' by an earlier version of solomonR does not record the scale, and its axis
#' says "scale of the fit". A contrast is given with as many decimals as show
#' three significant digits of the largest one in the figure, and at least two;
#' above six decimals it is given as in 2.66e-05.
#'
#' **Pretest x Treatment** is adjusted for the pretest unless the fit chose
#' `sensitization_contrast = "unadjusted"` (see [fit_solomon_glm()]). The
#' caption and the alternative text then say so.
#'
#' The alternative text of the figure (`ggplot2::get_alt_text()`) gives the
#' observed statistic, the counts, and the p-value.
#'
#' @param perm An object returned by `perm_solomon(..., return_dist = TRUE)`.
#' @return A ggplot object
#' @references
#' Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
#' zero: Calculating exact p-values when permutations are randomly drawn.
#' *Statistical Applications in Genetics and Molecular Biology, 9*(1),
#' Article 39. https://doi.org/10.2202/1544-6115.1585
#' @examples
#' fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
#' perm <- perm_solomon(fit, reps = 199, seed = 1, return_dist = TRUE)
#' plot_perm(perm)
#' @export
plot_perm <- function(perm) {
  if (is.null(perm$z_perm) || is.null(perm$z_obs))
    stop("Please call perm_solomon(..., return_dist = TRUE) and pass that object here.")

  # z_perm has one entry per draw; NA marks a labeling left out (decision D16
  # of issue #134). The object's own tie window and unit floor (recorded by
  # perm_solomon() since issue #134) decide which statistics count, through
  # the function perm_solomon() uses, and, without a p-value, give it in the
  # object's form: b / M when every allocation was used, otherwise
  # (b + 1) / (m + 1). An object saved before issue #134 records neither and
  # gets the rule this function used then: a window of 1e-10, and for a
  # difference the largest permuted difference as the unit, with no floor
  # (`scale = 0`). A floor of 1 would count every difference as tied with an
  # observed one when the outcome's units make them all small.
  z <- perm$z_perm[!is.na(perm$z_perm)]
  z_obs <- perm$z_obs[1]
  exact <- isTRUE(perm$exact)
  tol <- if (is.null(perm$tie_tolerance)) 1e-10 else perm$tie_tolerance
  tie_scale <- if (is.null(perm$tie_scale)) 0 else perm$tie_scale
  unit <- .perm_unit(z, perm$statistic, tie_scale)
  counted <- .perm_at_least(z, z_obs, unit, tol)
  counted_p <- .perm_p_value(z, z_obs, perm$statistic, tol, exact = exact, scale = tie_scale)
  p_value <- if (is.null(perm$p_perm)) counted_p else perm$p_perm

  difference <- identical(perm$statistic, "difference")
  number <- if (difference) .perm_number(c(z, z_obs)) else .analysis_number
  used <- sprintf(if (exact) "all %d allocations" else "%d permutations", length(z))
  # The smallest p-value the enumeration can give (P3 of issue #198): the
  # share of the allocations tied with the most extreme one. The cluster
  # path records it.
  min_p <- if (exact) {
    if (is.null(perm$min_p) || is.na(perm$min_p)) {
      mean(.perm_at_least(z, max(abs(z)), unit, tol))
    } else {
      perm$min_p
    }
  }
  subtitle <- c(
    # A permutation p-value is never 0, so a p below .001 is given as
    # "p < .001", as the package's reports give it (W5 of issue #198).
    sprintf("Observed %s %s%s, permutation %s (%s)", if (difference) "contrast" else "z",
            if (is.finite(z_obs)) "= " else "", number(z_obs), .apa_p(p_value, md = FALSE),
            used),
    if (exact) sprintf("Smallest attainable %s", .apa_p(min_p, md = FALSE))
  )

  finite <- is.finite(z)
  bars <- .perm_bars(z[finite], counted[finite], z_obs)
  lines <- if (is.finite(z_obs)) unique(c(-abs(z_obs), abs(z_obs)))
  n_inf <- sum(!finite)
  off_scale <- if (n_inf > 0) {
    # One bar past the right end of the axis (P4), after a gap of two bars or
    # more. Every infinite statistic counts in the p-value.
    ends <- range(bars$left, bars$right, lines, 0)
    width <- max(bars$right - bars$left, diff(ends) / 25)
    if (!(width > 0)) width <- 1
    end <- ends[2]
    data.frame(left = end + 2 * width, right = end + 3.5 * width, bottom = 0, top = n_inf,
               counted = TRUE, label = sprintf("infinite (%d)", n_inf))
  }
  drawn <- rbind(bars, off_scale[names(bars)])
  inside <- range(bars$left, bars$right, lines, 0)
  breaks <- if (diff(inside) > 0) pretty(inside, 5)

  p <- ggplot2::ggplot(data.frame(z = z[finite], counted = counted[finite]), ggplot2::aes(x = z)) +
    ggplot2::geom_rect(
      data = drawn, inherit.aes = FALSE,
      ggplot2::aes(xmin = left, xmax = right, ymin = bottom, ymax = top, fill = counted),
      colour = "white", linewidth = 0.2, show.legend = FALSE
    ) +
    ggplot2::scale_fill_manual(values = c(`FALSE` = "grey78", `TRUE` = "grey30"))
  if (!is.null(lines)) {
    p <- p + ggplot2::geom_vline(xintercept = lines, linetype = "dashed")
  }
  if (n_inf > 0) {
    p <- p + ggplot2::geom_text(
      data = off_scale, inherit.aes = FALSE,
      ggplot2::aes(x = (left + right) / 2, y = top, label = label), vjust = -0.5, size = 3.3
    )
  }
  p +
    ggplot2::scale_x_continuous(
      # No tick under the bar of infinite statistics, which has no place on
      # the scale.
      breaks = breaks[breaks >= inside[1] & breaks <= inside[2]],
      labels = .analysis_minus_labels
    ) +
    ggplot2::scale_y_continuous(
      breaks = function(limits) Filter(function(b) b == round(b), pretty(limits, 5)),
      expand = ggplot2::expansion(mult = c(0.02, if (n_inf > 0) 0.12 else 0.05))
    ) +
    ggplot2::labs(
      title = .wrap_figure_text(paste(c("Permutation test", perm$contrast), collapse = ": "), 14.4),
      subtitle = .wrap_figure_text(subtitle, .figure_subtitle_size),
      caption = .wrap_figure_text(
        c(if (.perm_unadjusted(perm)) "The contrast is unadjusted for the pretest.",
          .perm_caption(perm, z_obs, counted, n_inf, exact, abs(counted_p - p_value) < 1e-8)),
        .figure_caption_size
      ),
      x = if (difference) {
        sprintf("Contrast under permutation (%s)",
                if (is.null(perm$scale)) "scale of the fit" else .scale_label(perm$scale))
      } else {
        "Contrast divided by its standard error, under permutation"
      },
      y = "Count",
      alt = .perm_alt(perm, z, z_obs, counted, p_value, exact, min_p, number)
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    .analysis_text_theme()
}

# Text of the four analysis figures (plot_perm(), plot_tipping_point(),
# plot_classic_flow(), and plot_power_solomon(); issue #198, rows U3 and U7).

# A true minus sign (U+2212) in place of the hyphen of formatted numbers. The
# pdf() device has no such character in its default encoding and sets its own
# minus sign instead, on some platforms with a warning that says so; the
# figure is right either way.
.analysis_minus <- function(text) gsub("-", "\u2212", text, fixed = TRUE)

# Numbers in the figures: fixed decimals, "0.00" for a rounded zero, and a
# true minus sign. Infinite values are named.
.analysis_number <- function(x, digits = 2) {
  out <- formatC(x, format = "f", digits = digits, big.mark = ",")
  out <- sub("^-(0(\\.0*)?)$", "\\1", out)
  .analysis_minus(sub("Inf", "infinite", out, fixed = TRUE))
}

# The function that prints the contrasts of plot_perm(), of which `values` are
# those in the figure: with decimals enough for three significant digits of the
# largest finite one, at least two. In small outcome units two would print
# every contrast as 0.00. More than six are hard to read; the contrasts are
# then in scientific notation, as the labels of the axis are.
.perm_number <- function(values) {
  largest <- max(abs(values[is.finite(values)]), 0)
  digits <- if (largest > 0) max(2, 2 - floor(log10(largest))) else 2
  if (digits <= 6) return(function(x) .analysis_number(x, digits))
  function(x) ifelse(is.finite(x) & x != 0, .analysis_minus(formatC(x, format = "e", digits = 2)), .analysis_number(x, 0))
}

# Axis labels with a true minus sign, otherwise as ggplot2 writes them.
.analysis_minus_labels <- function(breaks) {
  labels <- format(breaks, trim = TRUE, justify = "left")
  .analysis_minus(ifelse(is.na(breaks), NA, labels))
}

# Title, subtitle, and caption flush left at the edge of the figure, where
# .wrap_figure_text() has made room for them.
.analysis_text_theme <- function() {
  ggplot2::theme(
    plot.title.position = "plot",
    plot.caption.position = "plot",
    plot.caption = ggplot2::element_text(hjust = 0)
  )
}

# The bars of plot_perm(): `left`, `right`, `bottom`, and `top` of each bar,
# and whether its statistics count in the p-value. About 40 bars of equal
# width, centered on zero. When the observed statistic is at least a quarter
# of a bar from zero, the width is changed so that |z_obs| is k + 1/2 widths
# from zero for a whole number k, which makes plus and minus the observed
# statistic edges of bars. Statistics are then placed by the count itself, not
# by their size: one that ties with the observed statistic within the tie
# window lies in the bar beyond the line. When the observed statistic is
# closer to zero than that, or a bar holds statistics of both kinds for
# another reason, the bar is drawn in two parts, those that count above.
.perm_bars <- function(z, counted, z_obs) {
  empty <- data.frame(left = numeric(0), right = numeric(0), bottom = numeric(0),
                      top = numeric(0), counted = logical(0))
  if (!length(z)) return(empty)
  z0 <- if (is.finite(z_obs)) abs(z_obs) else 0
  width <- max(abs(z), z0) / 20
  if (!(width > 0)) width <- 1
  aligned <- z0 >= width / 4
  steps <- if (aligned) max(0, round(z0 / width - 0.5)) else 0
  if (aligned) width <- z0 / (steps + 0.5)
  bar <- floor(abs(z) / width + 0.5)
  if (aligned) bar <- ifelse(counted, pmax(bar, steps + 1), pmin(bar, steps))
  bar <- ifelse(z < 0, -bar, bar)
  tally <- as.data.frame(table(bar = bar, counted = factor(counted, c(FALSE, TRUE))),
                         stringsAsFactors = FALSE)
  below <- stats::setNames(tally$Freq[tally$counted == "FALSE"], tally$bar[tally$counted == "FALSE"])
  centre <- as.numeric(tally$bar) * width
  counts <- tally$counted == "TRUE"
  bottom <- ifelse(counts, below[tally$bar], 0)
  out <- data.frame(left = centre - width / 2, right = centre + width / 2, bottom = bottom,
                    top = bottom + tally$Freq, counted = counts)
  out[tally$Freq > 0, , drop = FALSE]
}

# Whether the test used Pretest x Treatment unadjusted for the pretest, which
# the fit's `sensitization_contrast` chose (issue #143). The contrast's name is
# the same as that of the adjusted one, so the figure says which it is.
.perm_unadjusted <- function(perm) identical(perm$sensitization_contrast, "unadjusted")

# The caption of plot_perm(): what the filled bars and the lines are, the
# count behind the p-value, and the infinite statistics. The formula of p is
# left out when the object's p-value is not the one its statistics give.
.perm_caption <- function(perm, z_obs, counted, n_inf, exact, agrees) {
  b <- sum(counted)
  m <- length(counted)
  formula <- if (agrees) {
    if (exact) sprintf("; p = %d/%d", b, m) else sprintf("; p = (%d + 1)/(%d + 1)", b, m)
  } else {
    ""
  }
  why <- if (identical(perm$level, "cluster")) "constant arms" else "an emptied or constant arm, or separation"
  infinite <- sprintf("%d of %d permuted statistics are infinite (%s)", n_inf, m, why)
  if (!is.finite(z_obs) && b == 0) {
    return(sprintf(paste0(
      "The observed statistic is infinite, so no line marks it. No bar is dark: none of the %d permuted ",
      "statistics is infinite%s."
    ), m, formula))
  }
  if (!is.finite(z_obs)) {
    return(c(
      if (n_inf > 0) paste0(infinite, ", drawn off the scale."),
      sprintf(paste0(
        "The observed statistic is infinite, so no line marks it, and only infinite statistics are at ",
        "least as extreme (dark bar)%s."
      ), formula)
    ))
  }
  extreme <- if (b > 0) {
    sprintf("Dark bars: the %d of %d permuted statistics at least as extreme as the observed one in either direction, ties included%s.",
            b, m, formula)
  } else {
    sprintf("No bar is dark: none of the %d permuted statistics is at least as extreme as the observed one in either direction%s.",
            m, formula)
  }
  c(
    paste(extreme, "Dashed lines: plus and minus the observed statistic."),
    if (n_inf > 0) paste0(infinite, ": counted in p, and drawn off the scale.")
  )
}

# A p-value within a sentence: "p-value is .023", "p-value is less than .001".
.p_value_phrase <- function(p) {
  sub("^p = ", "p-value is ", sub("^p < ", "p-value is less than ", .apa_p(p, md = FALSE)))
}

# The alternative text of plot_perm(): the numbers of the figure and one
# sentence on its pattern.
.perm_alt <- function(perm, z, z_obs, counted, p_value, exact, min_p, number) {
  m <- length(z)
  finite <- z[is.finite(z)]
  share <- 100 * mean(counted)
  statistic <- if (identical(perm$statistic, "difference")) {
    "contrasts"
  } else {
    "studentized statistics"
  }
  paste(c(
    sprintf(
      "Histogram of %d permuted %s%s%s.", m, statistic,
      if (is.null(perm$contrast)) {
        ""
      } else {
        sprintf(" for %s%s", perm$contrast, if (.perm_unadjusted(perm)) ", unadjusted for the pretest" else "")
      },
      if (length(finite)) {
        sprintf(", from %s to %s", number(min(finite)), number(max(finite)))
      } else {
        ", none of them finite"
      }
    ),
    if (is.finite(z_obs)) {
      sprintf("Dashed lines mark the observed value, %s, and the same value with the opposite sign.",
              number(z_obs))
    } else {
      "The observed statistic is infinite, so no line marks it."
    },
    if (any(counted)) {
      sprintf("%s%% of the permuted statistics (%d) are at least as extreme and are filled, so the permutation %s.",
              if (share < 0.1) "Fewer than 0.1" else sub("\\.0$", "", sprintf("%.1f", share)),
              sum(counted), .p_value_phrase(p_value))
    } else {
      sprintf("None of the permuted statistics is at least as extreme, so no bar is filled, and the permutation %s.",
              .p_value_phrase(p_value))
    },
    if (exact) {
      sprintf("All possible allocations were used; the smallest attainable %s.", .p_value_phrase(min_p))
    },
    if (any(!is.finite(z))) {
      sprintf("%d of the statistics are infinite and form a bar of their own, off the scale.",
              sum(!is.finite(z)))
    }
  ), collapse = " ")
}
