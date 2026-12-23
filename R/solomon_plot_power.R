# Power curves for Solomon estimands (issue #30).

#' Power curves for a Solomon design
#'
#' `r lifecycle::badge("stable")`
#' Draws power against sample size for each Solomon estimand, so the effect of
#' cell size, effect size, pretest-posttest correlation, and sensitization on
#' a planned study can be seen rather than read from a table. A horizontal
#' line marks the target power, and each curve is annotated with the design
#' [plan_solomon()] returns for that target.
#'
#' Curves use the normal-theory power calculations validated for
#' [power_solomon()] by default, and are drawn through every whole number of
#' participants (or 200 of them, for a wider range), with points at the sizes
#' in `n`. They start at the smallest planned design when it is smaller than
#' every size in `n`. With `method = "simulation"`, each point is the rejection
#' rate of the package's own GLM test from [power_solomon()], shown with a band
#' of two Monte Carlo standard errors, and the lines join the points.
#'
#' The crosses come from [plan_solomon()] with the same method as the curves,
#' and for simulated curves with the same `sims` and `seed`. No design larger
#' than the largest size in `n` is considered. With one curve in each panel,
#' the caption names the estimands whose target is not reached by then; with
#' several, it says what a curve without a cross means. A cross on a simulated
#' curve can lie a little off the straight line between two points, and stands
#' to the left of the curve when the planned design is smaller than every size
#' in `n`. The search of [plan_solomon()] starts at the design that normal
#' theory gives and considers none smaller, so a simulated curve can reach the
#' target at a size below its cross, or without any design planned within the
#' sizes plotted. The caption says so in the second case.
#'
#' Power differs sharply between estimands: the sensitization contrast has
#' four times the sampling variance of the average treatment effect, so its
#' curve rises far more slowly. The figure is faceted by estimand to keep that
#' difference visible.
#'
#' **True effects of 0.** When the true effect of an estimand is 0, as that of
#' the sensitization contrast is with the default `sens = 0`, the rate of
#' significant results is not power but the Type I error rate of the test,
#' whatever the sample size. The panel says so, and no design is planned for
#' it. To see the power for sensitization, give `sens` the smallest value that
#' would matter. Effects of less than 1e-8 of `sigma` count as 0: only rounding
#' leaves them, as in `seq(-0.3, 0.3, by = 0.1)`.
#'
#' The subtitle gives the planning values, with `delta` and `sens` also in
#' posttest standard deviations (divided by `sigma`) unless `sigma` is 1, when
#' the two are the same. Of three or more values it gives the smallest and the
#' largest, and the key gives them all. The alternative text of the figure
#' (`ggplot2::get_alt_text()`) gives the power at the smallest and the largest
#' size, and the planned size, for every curve.
#'
#' **Size of the figure.** The figure is laid out to be drawn at least 7 inches
#' wide and 4.5 inches high, as in the vignettes. Draw it 5 inches high or more
#' when it has several curves in each panel or simulated curves: the key and
#' the longer caption take height from the panels.
#'
#' @param n Sizes of the smallest cell to plot, at least two whole numbers.
#'   Other cells follow `allocation`.
#' @param delta,sens,rho Treatment effect among unpretested participants,
#'   sensitization, and pretest-posttest correlation, as in [power_solomon()].
#'   At most one of them may have more than one value; that one is shown by
#'   color, line type, and the shape of the points. Curves with the same power
#'   lie on top of each other, and the caption says so. `rho` must be strictly
#'   between -1 and 1: at either limit the pretest predicts the posttest
#'   exactly, and the power for the pretested groups is not defined.
#' @param sigma Posttest residual standard deviation in all cells.
#' @param alpha Two-sided significance level. Default is 0.05.
#' @param estimand Estimands to plot: any of `"ate"`, `"sensitization"`,
#'   `"pretested"`, and `"unpretested"`.
#' @param allocation Relative cell sizes for `n1` to `n4`, as in
#'   [plan_solomon()].
#' @param target Target power marked on the figure. Default is 0.80. Use
#'   `NULL` to omit the target line and the planned designs.
#' @param method `"analytic"` (default) or `"simulation"`, for the curves and
#'   the planned designs.
#' @param sims Replications per point when `method = "simulation"`.
#' @param seed Optional seed for `method = "simulation"`.
#'
#' @return A ggplot object.
#'
#' @seealso [power_solomon()], [plan_solomon()]
#'
#' @examples
#' plot_power_solomon(n = seq(10, 200, by = 10), delta = 0.4, sens = 0.2)
#' plot_power_solomon(n = seq(10, 200, by = 10), delta = 0.4, rho = c(0, 0.5, 0.8),
#'                    estimand = c("ate", "pretested"))
#'
#' @export
plot_power_solomon <- function(n = seq(10, 150, by = 10),
                               delta = 0.3,
                               sens = 0,
                               rho = 0.5,
                               sigma = 1,
                               alpha = 0.05,
                               estimand = c("ate", "sensitization", "pretested", "unpretested"),
                               allocation = c(1, 1, 1, 1),
                               target = 0.80,
                               method = c("analytic", "simulation"),
                               sims = 500,
                               seed = NULL) {

  method <- match.arg(method)
  estimand <- unique(match.arg(estimand, several.ok = TRUE))
  allocation <- .check_allocation(allocation)
  n <- .check_power_curve_inputs(n, delta, sens, rho, sigma, alpha, target, method, sims)
  # A value that is 0 but for rounding, as in the middle of
  # seq(-0.3, 0.3, by = 0.1), is 0, and values that differ only by rounding
  # are one.
  each_once <- function(x, unit) {
    x[abs(x) < 1e-8 * unit] <- 0
    x[!duplicated(signif(x, 12))]
  }
  delta <- each_once(delta, sigma)
  sens <- each_once(sens, sigma)
  rho <- each_once(rho, 1)

  varying <- c(delta = length(delta), sens = length(sens), rho = length(rho))
  if (sum(varying > 1L) > 1L) {
    stop("At most one of delta, sens, and rho may have more than one value.", call. = FALSE)
  }
  series <- if (any(varying > 1L)) names(varying)[varying > 1L] else NA_character_
  values <- expand.grid(delta = delta, sens = sens, rho = rho)
  for (i in seq_len(nrow(values))) {
    .check_power_inputs(values$delta[i], values$rho[i], values$sens[i], sigma, alpha,
                        if (method == "simulation") sims else 1)
  }
  if (method == "simulation" && is.null(seed)) {
    seed <- sample.int(.Machine$integer.max, 1L)
  }

  labels <- unname(.plan_estimands[estimand])
  # The key of each curve, in the order of its values.
  keys <- if (is.na(series)) {
    rep("all", nrow(values))
  } else {
    format(values[[series]], digits = .power_digits(values[[series]], 7L))
  }
  key_levels <- if (is.na(series)) "all" else keys[order(values[[series]])]

  curve_at <- function(sizes) {
    out <- do.call(rbind, lapply(seq_len(nrow(values)), function(i) {
      v <- values[i, ]
      rows <- lapply(sizes, function(k) {
        cells <- .plan_cells(k, allocation)
        if (method == "analytic") {
          a <- .solomon_power_analytic(n = cells, delta = v$delta, rho = v$rho,
                                       sens = v$sens, sigma = sigma, alpha = alpha)
          a <- a[a$estimand %in% labels, ]
          data.frame(n = k, estimand = a$estimand, power = a$power, mcse = NA_real_)
        } else {
          s <- power_solomon(n = cells, delta = v$delta, rho = v$rho, sens = v$sens,
                             sigma = sigma, sims = sims, stouffer = FALSE,
                             alpha = alpha, seed = seed)
          s <- s[s$test == "GLM (HC3, t)" & s$estimand %in% labels, ]
          data.frame(n = k, estimand = s$estimand, power = s$power, mcse = s$mcse)
        }
      })
      cbind(do.call(rbind, rows), delta = v$delta, sens = v$sens, rho = v$rho, series = keys[i])
    }))
    out$estimand <- factor(out$estimand, levels = labels)
    out
  }
  curves <- curve_at(n)

  effects <- expand.grid(estimand = labels, i = seq_len(nrow(values)), stringsAsFactors = FALSE)
  effects$zero <- mapply(function(label, i) {
    .plan_zero_effect(.plan_true_effect(label, values$delta[i], values$sens[i]), sigma)
  }, effects$estimand, effects$i)
  planned <- if (!is.null(target)) {
    do.call(rbind, lapply(seq_len(nrow(values)), function(i) {
      v <- values[i, ]
      pl <- plan_solomon(power = target, delta = v$delta, sens = v$sens, rho = v$rho,
                         sigma = sigma, alpha = alpha, estimand = estimand,
                         allocation = allocation, method = method,
                         sims = if (method == "simulation") sims else 1, seed = seed,
                         max_n = max(n))
      # The first size plotted at which the curve is at the target or above it,
      # which a simulated curve can be without a planned design.
      at <- vapply(pl$estimand, function(label) {
        d <- curves[curves$estimand == label & curves$series == keys[i], ]
        c(d$n[d$power >= target], NA_integer_)[1]
      }, integer(1), USE.NAMES = FALSE)
      data.frame(estimand = factor(pl$estimand, levels = labels),
                 n = pmin(pl$n1, pl$n2, pl$n3, pl$n4),
                 power = target,
                 delta = v$delta, sens = v$sens, rho = v$rho, series = keys[i],
                 zero = effects$zero[effects$i == i], curve_at = at)
    }))
  }
  # Analytic curves are drawn on a fine grid, so that a curve through few
  # sizes is not a chain of straight lines and a cross lies on its curve,
  # also one to the left of the smallest size in `n`. The exception is a
  # design of the smallest size considered whose power passes the target:
  # its cross stands at the target, below the curve.
  lines <- if (method == "analytic") {
    ends <- range(n, planned$n, na.rm = TRUE)
    grid <- round(seq(ends[1], ends[2], length.out = min(200, diff(ends) + 1)))
    curve_at(sort(unique(as.integer(c(n, planned$n[!is.na(planned$n)], grid)))))
  } else {
    curves
  }

  # One curve in each panel needs no key; several are told apart by line
  # type and shape as well as by color.
  several <- !is.na(series)
  # Curves with the same power hide one another, as those of the unpretested
  # effect do when `sens` or `rho` varies: it depends on neither.
  hidden <- several && any(vapply(split(curves, curves$estimand), function(d) {
    anyDuplicated(lapply(split(d$power, d$series), signif, digits = 10)) > 0L
  }, logical(1)))
  mapping <- if (several) {
    ggplot2::aes(x = n, y = power, colour = factor(series, key_levels), shape = factor(series, key_levels),
                 linetype = factor(series, key_levels), group = series)
  } else {
    ggplot2::aes(x = n, y = power, group = series)
  }
  p <- ggplot2::ggplot(curves, mapping)
  if (method == "simulation") {
    band <- ggplot2::aes(ymin = pmax(0, power - 2 * mcse), ymax = pmin(1, power + 2 * mcse))
    p <- p + if (several) {
      band$fill <- ggplot2::aes(fill = factor(series, key_levels))$fill
      ggplot2::geom_ribbon(band, alpha = 0.15, colour = NA, show.legend = FALSE)
    } else {
      ggplot2::geom_ribbon(band, alpha = 0.2, colour = NA, fill = "grey40")
    }
  }
  p <- p +
    ggplot2::geom_line(data = lines) +
    ggplot2::geom_point(size = 1.6) +
    ggplot2::facet_wrap(~ estimand, labeller = ggplot2::as_labeller(
      .power_strips(labels, effects, series, values)
    )) +
    ggplot2::scale_x_continuous(
      limits = range(n, planned$n, na.rm = TRUE),
      breaks = function(limits) Filter(function(b) b == round(b), pretty(limits, 5))
    ) +
    ggplot2::scale_y_continuous(limits = c(0, 1))
  if (several) {
    k <- length(key_levels)
    key_labels <- .analysis_minus(trimws(key_levels))
    key <- ggplot2::guide_legend(nrow = .power_key_rows(key_labels, series), byrow = TRUE)
    p <- p +
      ggplot2::guides(colour = key, shape = key, linetype = key) +
      # The Okabe-Ito colors of the other figures (row U2 of issue #198); the
      # line type and the shape tell the curves apart without them.
      ggplot2::scale_colour_manual(values = .solomon_palette(key_levels), labels = key_labels,
                                   aesthetics = c("colour", "fill")) +
      ggplot2::scale_shape_manual(values = rep_len(c(16, 17, 15, 18, 1, 2, 0, 5), k), labels = key_labels) +
      ggplot2::scale_linetype_manual(
        values = rep_len(c("solid", "longdash", "dotdash", "dashed", "twodash", "dotted"), k), labels = key_labels
      )
  }
  if (!is.null(target)) {
    p <- p + ggplot2::geom_hline(yintercept = target, linetype = "dashed")
    drawn <- planned[!is.na(planned$n), , drop = FALSE]
    if (nrow(drawn)) {
      p <- p + ggplot2::geom_point(data = drawn, shape = 4, size = 3, stroke = 1.1, show.legend = FALSE)
    }
  }

  p +
    ggplot2::labs(
      x = "Participants in the smallest cell",
      # On two lines: the panel of a figure with several curves is low.
      y = if (any(effects$zero)) "Power, or\nType I error rate" else "Power",
      colour = if (several) series, shape = if (several) series, linetype = if (several) series,
      title = "Power for Solomon estimands",
      subtitle = .fill_figure_text(.power_settings(values, sigma), .figure_subtitle_size, sep = "; "),
      caption = .power_caption(method, sims, alpha, allocation, target, planned, series, max(n), hidden),
      alt = .power_alt(curves, planned, target, series, effects, values, method, alpha)
    ) +
    ggplot2::theme_minimal(base_size = 12) +
    # The key stands close to the panels and the caption, which need the height,
    # and is centered on the figure: centered on the panels, which begin to the
    # right of the y axis, a long key would run over the right edge.
    ggplot2::theme(legend.position = "bottom", legend.location = "plot",
                   legend.margin = ggplot2::margin(),
                   legend.box.spacing = ggplot2::unit(5.5, "pt")) +
    .analysis_text_theme()
}

# The checks of plot_power_solomon() that come before those of
# power_solomon(), which take one value of each argument (row W3 of the power
# figure in issue #198).
# Returns the sizes, sorted and each once.
.check_power_curve_inputs <- function(n, delta, sens, rho, sigma, alpha, target, method, sims) {
  if (is.list(n)) {
    stop("`n` must be a vector of cell sizes, such as seq(10, 150, by = 10), not a data frame or a ",
         "list. The planning values of a plan go to `delta`, `sens`, `rho`, and `sigma`.", call. = FALSE)
  }
  if (!is.numeric(n) || any(!is.finite(n)) || any(n < 2) || any(n != round(n)) || length(unique(n)) < 2L) {
    stop("n must be at least two whole numbers of 2 or more, not all the same.", call. = FALSE)
  }
  given <- list(delta = delta, sens = sens, rho = rho)
  for (name in names(given)) {
    if (!is.numeric(given[[name]]) || !length(given[[name]]) || any(!is.finite(given[[name]]))) {
      stop(name, " must be one or more finite numbers.", call. = FALSE)
    }
  }
  if (any(abs(rho) >= 1)) {
    stop("rho must be strictly between -1 and 1. At -1 or 1 the pretest predicts the posttest exactly, ",
         "and the power for the pretested groups is not defined.", call. = FALSE)
  }
  single <- function(x) is.numeric(x) && length(x) == 1L && is.finite(x)
  if (!single(sigma) || sigma <= 0) stop("sigma must be a single positive number.", call. = FALSE)
  if (!single(alpha) || alpha <= 0 || alpha >= 1) {
    stop("alpha must be a single number between 0 and 1.", call. = FALSE)
  }
  if (!is.null(target) && (!single(target) || target <= alpha || target >= 1)) {
    stop("target must be a single number greater than alpha and less than 1, or NULL.", call. = FALSE)
  }
  if (method == "simulation" && (!single(sims) || sims < 1)) {
    stop("sims must be a single positive number of replications.", call. = FALSE)
  }
  sort(unique(as.integer(n)))
}

# The fewest significant digits, `digits` or more, at which the values of a
# parameter differ. No two of them are equal to 12 digits.
.power_digits <- function(x, digits = 6L) {
  x <- unique(x)
  while (digits < 15L && anyDuplicated(signif(x, digits))) digits <- digits + 1L
  digits
}

# A planning value as it is given, with a true minus sign and as many digits
# as tell the values `among` which it stands apart.
.power_value <- function(x, among = x) {
  digits <- .power_digits(among)
  .analysis_minus(vapply(x, function(v) format(signif(v, digits), digits = digits), character(1)))
}

# The rows of the key below the panels: as few as fit a figure 7 inches wide
# less its margins. An entry takes its label, a key 17.28 points wide, and a
# gap of 5.5 points before the label and before the next entry. The average
# width of a character that .figure_text_chars() assumes is that of prose;
# digits and the minus sign are wider, so the labels are measured with their
# widths in DejaVu Sans, the widest of the usual default fonts: 0.636 em for a
# digit, 0.838 for a minus sign, and 0.318 for a point.
.power_key_rows <- function(labels, series) {
  em <- vapply(strsplit(labels, ""), function(x) {
    sum(ifelse(x == "\u2212", 0.838, ifelse(x == ".", 0.318, 0.636)))
  }, numeric(1))
  each <- max(em) * .figure_caption_size * 72.27 / 72 + 17.28 + 11
  room <- 7 * 72.27 - 11 - 0.6 * nchar(series) * .figure_subtitle_size * 72.27 / 72
  ceiling(length(labels) / max(1, floor(room / each)))
}

# A rate without its leading zero, to two decimals; values that round to 1 are
# given as > .99. A rate below `target` that would round to it or above it, or
# the reverse, has as many decimals as it takes to tell the two apart, so that
# .797 is not ".80" beside a target of .80 that is not reached.
.power_rate <- function(x, target = NULL) {
  vapply(x, function(v) {
    digits <- 2L
    while (!is.null(target) && digits < 6L && (round(v, digits) >= target) != (v >= target)) digits <- digits + 1L
    if (digits == 2L && v >= 0.995) return("> .99")
    sub("^0", "", sprintf("%.*f", digits, v))
  }, character(1))
}

# The target as it is given: two decimals, or more when it has them.
.power_target <- function(x) {
  digits <- 2L
  while (digits < 10L && abs(round(x, digits) - x) > 1e-11) digits <- digits + 1L
  sub("^0", "", sprintf("%.*f", digits, x))
}

# The title of each panel. A panel in which every curve has a true effect of
# 0 shows Type I error rates, not power (row W1 of the power figure in issue
# #198), which is how power_solomon() describes them; when only some curves
# do, the title says which.
.power_strips <- function(labels, effects, series, values) {
  strips <- vapply(labels, function(label) {
    zero <- effects$zero[effects$estimand == label]
    if (!any(zero)) return(label)
    if (all(zero)) return(paste0(label, "\nType I error rate (true effect 0)"))
    sprintf("%s\nType I error rate at %s = %s (effect 0)", label, series,
            paste(.power_value(values[[series]][zero], values[[series]]), collapse = ", "))
  }, character(1))
  stats::setNames(strips, labels)
}

# The planning values, one piece for each. The effects are also given in
# posttest standard deviations, unless these are the units already. Of three or
# more values the smallest and the largest are given: the key has them all, and
# a list of them takes lines from the panels (review 2 of the analysis figures,
# issue #198).
.power_settings <- function(values, sigma) {
  given <- function(name) {
    x <- sort(unique(values[[name]]))
    say <- function(v) {
      if (length(v) > 2L) return(paste(.power_value(range(v), v), collapse = " to "))
      paste(.power_value(v), collapse = ", ")
    }
    text <- sprintf("%s = %s", name, say(x))
    if (name == "rho" || sigma == 1 || all(x == 0)) return(text)
    sprintf("%s (%s SD)", text, say(signif(x / sigma, 3)))
  }
  c(vapply(c("delta", "sens", "rho"), given, character(1), USE.NAMES = FALSE),
    paste("sigma =", .power_value(sigma)))
}

# The caption, broken into lines between its pieces, so that no label or
# value is split: the method, curves that coincide, the crosses, the simulated
# curves that reach the target without a planned design, the targets not
# reached, and the true effects of 0. With one curve in each panel the
# estimands without a cross are named, four at most. With several, the caption
# says what a curve without a cross means: a list of them takes up to a line
# for each estimand from panels that are low already (review 2 of the analysis
# figures, issue #198), and the crosses show which curves have none.
.power_caption <- function(method, sims, alpha, allocation, target, planned, series, max_n, hidden) {
  fill <- function(...) .fill_figure_text(c(...), .figure_caption_size)
  basis <- if (method == "analytic") {
    "Normal-theory power;"
  } else {
    sprintf("Simulated power of the GLM test (%d replications per point; bands are 2 MCSE);", as.integer(sims))
  }
  caption <- fill(
    basis, sprintf("alpha = %s;", sub("^0", "", format(alpha))),
    sprintf("allocation n1:n2:n3:n4 = %s.", paste(format(allocation / min(allocation)), collapse = ":"))
  )
  if (hidden) caption <- paste0(caption, "\nCurves with the same power lie on top of each other.")
  if (is.null(target)) return(caption)
  goal <- .power_target(target)
  found <- !is.na(planned$n)
  missed <- !found & !planned$zero
  short <- planned[missed & is.na(planned$curve_at), , drop = FALSE]
  # plan_solomon() simulates only from the normal-theory design upward, so the
  # curve can reach the target where no design is planned.
  above <- planned[missed & !is.na(planned$curve_at), , drop = FALSE]
  if (!is.na(series)) {
    why <- c(
      if (any(missed)) {
        sprintf("%s with up to %d in the smallest cell",
                if (method == "analytic") "target not reached" else "no such design", max_n)
      },
      if (any(planned$zero)) "a true effect of 0"
    )
    return(paste(c(
      caption,
      if (any(found)) {
        c(
          fill(sprintf(if (method == "analytic") {
            "Crosses: smallest designs reaching the target of %s, from plan_solomon()."
          } else {
            "Crosses: designs from plan_solomon() whose simulated power reaches the target of %s."
          }, goal)),
          if (length(why)) fill(sprintf("No cross: %s.", paste(why, collapse = ", or "))),
          if (nrow(above)) {
            fill(sprintf("Such a curve can reach %s at sizes below the normal-theory design,", goal),
                 "where the search starts.")
          }
        )
      } else {
        c(
          if (nrow(above)) {
            c(fill(sprintf("No design planned with up to %d in the smallest cell,", max_n),
                   sprintf("although a simulated curve reaches %s at a size plotted.", goal)),
              "plan_solomon() starts its search at the normal-theory design and considers none smaller.")
          } else if (any(missed)) {
            fill(sprintf("Target of %s not reached with up to %d in the smallest cell by any curve.", goal, max_n))
          },
          if (any(planned$zero)) "No design is planned for a true effect of 0."
        )
      }
    ), collapse = "\n"))
  }
  listed <- function(rows) paste0(rows$estimand, c(rep(";", nrow(rows) - 1L), "."))
  paste(c(
    caption,
    if (any(found)) {
      if (method == "analytic") {
        fill(sprintf("Crosses: smallest designs reaching the target of %s, from plan_solomon().", goal))
      } else {
        fill(sprintf("Crosses: designs from plan_solomon() whose simulated power reaches the target of %s;", goal),
             "its search starts at the normal-theory design.")
      }
    },
    if (nrow(above)) {
      c(fill(sprintf("No design planned with up to %d in the smallest cell,", max_n),
             sprintf("although the simulated power reaches %s at a size plotted:", goal),
             listed(above)),
        "plan_solomon() starts its search at the normal-theory design and considers none smaller.")
    },
    if (nrow(short)) {
      fill(sprintf("Target of %s not reached with up to %d in the smallest cell:", goal, max_n),
           listed(short))
    },
    if (any(planned$zero)) "No design is planned for a true effect of 0."
  ), collapse = "\n")
}

# The alternative text: for every curve, the power at the smallest and the
# largest size, and the size planned for the target.
.power_alt <- function(curves, planned, target, series, effects, values, method, alpha) {
  ends <- range(curves$n)
  describe <- function(label, i) {
    d <- curves[curves$estimand == label & curves$delta == values$delta[i] & curves$sens == values$sens[i] &
                  curves$rho == values$rho[i], ]
    from <- .power_rate(d$power[d$n == ends[1]], target)
    to <- .power_rate(d$power[d$n == ends[2]], target)
    who <- if (is.na(series)) "" else {
      sprintf("at %s = %s, ", series, .power_value(values[[series]][i], values[[series]]))
    }
    if (effects$zero[effects$estimand == label & effects$i == i]) {
      return(sprintf("%sthe true effect is 0 and the Type I error rate is %s at %d and %s at %d", who, from,
                     ends[1], to, ends[2]))
    }
    plan <- if (!is.null(target)) {
      planned[planned$estimand == label & planned$delta == values$delta[i] & planned$sens == values$sens[i] &
                planned$rho == values$rho[i], ]
    }
    sprintf("%spower goes from %s at %d to %s at %d%s", who, from, ends[1], to, ends[2],
            if (is.null(target)) "" else if (!is.na(plan$n)) {
              if (method == "analytic") {
                sprintf(" and reaches %s at %d", .power_target(target), plan$n)
              } else {
                sprintf(", and the design planned for %s has %d", .power_target(target), plan$n)
              }
            } else if (!is.na(plan$curve_at)) {
              sprintf(", reaching %s at %d, but no design is planned", .power_target(target), plan$curve_at)
            } else {
              sprintf(", without reaching %s", .power_target(target))
            })
  }
  panels <- vapply(levels(curves$estimand), function(label) {
    sprintf("%s: %s.", label, paste(vapply(seq_len(nrow(values)), function(i) describe(label, i), character(1)),
                                    collapse = "; "))
  }, character(1))
  paste(c(
    sprintf(paste0("%s curves against the number of participants in the smallest cell, one panel for ",
                   "each Solomon estimand (alpha = %s)."),
            if (method == "simulation") "Simulated power" else "Power", sub("^0", "", format(alpha))),
    panels
  ), collapse = " ")
}
