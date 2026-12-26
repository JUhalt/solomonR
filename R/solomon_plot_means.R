#' Plot Solomon posttest cell means
#'
#' `r lifecycle::badge("stable")`
#' Displays the posttest mean of each Solomon group with its confidence
#' interval over the participants' scores, with the pretested and unpretested
#' groups side by side. For the model-adjusted means behind the sensitization
#' contrast, see [plot_sensitization()]; for pretest-to-posttest change, see
#' [plot_solomon_change()].
#'
#' Each point is a participant, so that the reader sees the scores that a
#' mean and an interval summarize, as Weissgerber et al. (2015) recommend. In
#' two experiments of Zhang et al. (2023), data scientists and faculty shown
#' the participants' scores with the error bars judged the size of an effect
#' more accurately than those shown the error bars alone. The points are
#' spread by a fixed rule, not at random, so the same data give the same
#' figure. The mean, a diamond, stands at the tick of its condition, beside
#' the points. Under each group is its n. Colors are those of Okabe and Ito
#' (2008), the control first; the shape of the points marks the condition
#' too, so that color is never the only sign. For the means alone, as the
#' figure was drawn before solomonR 0.9.0, use `show_individuals = FALSE`.
#'
#' Data can be given as columns or as a fit from [fit_solomon_glm()] (one
#' treatment or several) or `fit_solomon_ml()`. With a fit, the means are the
#' observed means of the participants the model analyzed, the counts are those
#' of [report_solomon()], and a participant with a posttest whom the model did
#' not analyze is drawn as an open point. The caption counts, by reason, those
#' who were not analyzed, and those who belong to no group because their
#' treatment or pretest assignment is missing. The means of a count model with
#' an exposure are of the counts as observed, not of rates, and the caption
#' says so.
#'
#' @section Intervals:
#' The intervals are of each mean. They do not test any contrast: two groups
#' can differ at the .05 level while their 95% intervals overlap (Payton et
#' al., 2003). For the contrasts, see [plot_solomon_estimation()]. The caption
#' names the method:
#'
#' * t with n - 1 degrees of freedom, for scores.
#' * Wilson's (1927) score interval, for an outcome scored 0/1 (or logical).
#'   The figure then shows proportions, with the counts under each group in
#'   place of points. The limits stay within 0 and 1, as the t interval's do
#'   not.
#' * With `cluster`, or a fit made with `cluster`: the cluster-robust CR2
#'   standard error with Satterthwaite degrees of freedom (Pustejovsky &
#'   Tipton, 2018), group by group. For a 0/1 outcome its limits are set on
#'   the logit scale, so that they stay within 0 and 1. An interval that takes
#'   the participants of a cluster as independent is usually too narrow.
#'
#' Some groups have no interval, and the caption names them with the reason: a
#' group with one participant (but for a 0/1 outcome without clusters) or one
#' cluster, a group whose scores are all alike, and, with clusters, a group
#' whose cluster means are all equal. The estimated standard error of the last
#' two is 0. Their interval would have no width, though equal means of a few
#' clusters often arise by chance.
#'
#' @section Data the figure can draw:
#' Each row must be one participant's posttest score. The figure stops with an
#' error of class
#'
#' * `solomonR_summary_data_error` when every group has a single score, as in
#'   a table of group means: analyze such a table with
#'   [solomon_from_summary()];
#' * `solomonR_empty_group_error` when a group has no participant whose
#'   posttest can enter its mean, with the reason: no participants, no observed
#'   posttest, or, with `cluster`, no cluster IDs;
#' * `solomonR_long_data_error` when `id` shows that participants have more
#'   than one row (long data, with one row per occasion). Without `id`, such
#'   rows cannot be told from different participants, and each is counted as
#'   one;
#' * `solomonR_figure_fit_error` for a result that does not hold the
#'   participants' scores, such as a fit from `fit_solomon_mmrm()` or
#'   `solomon_from_summary()`.
#'
#' @section Designs with several treatments:
#' For a Solomon N-group design, with k treatments and a control each with
#' and without a pretest (Steyn, 2009), give `treat` as a factor or character
#' vector of conditions and name the control with `control`. Each panel then
#' shows the k + 1 conditions, the control first, as with the four-group
#' design. With more than three conditions the two panels are set one above
#' the other; such a figure is best drawn about 6 inches high. Long names,
#' and a long name of the outcome, are set on several lines.
#'
#' @param y_post Numeric posttest scores, or a 0/1 (or logical) outcome. A fit
#'   given here is used as `fit`.
#' @param treat Treatment indicator coded 0 = control and 1 = treatment; or,
#'   for a design with several treatments, a factor or character vector of
#'   conditions, with the control named by `control`.
#' @param pretested Pretest indicator coded 0 = not pretested and 1 = pretested.
#' @param conf_level Confidence level for the intervals. Default is 0.95, or
#'   the level of `fit`.
#' @param control The control condition, when `treat` is a factor or
#'   character vector. With two conditions the figure is the same as with a
#'   0/1 `treat`, with the conditions under their own names.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @param fit Optional fit from [fit_solomon_glm()] or [fit_solomon_ml()],
#'   used instead of the data.
#' @param cluster Optional cluster identifiers, one for each row, for
#'   cluster-robust intervals. A fit brings its own.
#' @param id Optional participant identifiers, one for each row, used only to
#'   refuse data in which a participant has several rows.
#' @param show_individuals Logical; draw a point for each participant? Default
#'   `TRUE`. `FALSE` draws the means and intervals alone.
#' @return A ggplot object. Its `data` element holds the group summaries:
#'   `n` (the participants in the mean), `mean`, `sd`, `se`, the interval
#'   limits `lo` and `hi`, `n_data` (the participants in the data),
#'   `clusters`, `df`, and `no_interval` (why a group has no interval, or
#'   `NA`). For a 0/1 outcome, `mean` is the proportion and
#'   `lo` and `hi` are the Wilson limits. With clusters, `se` is the CR2
#'   standard error. Its `treat` column is 0/1 for a four-group design and
#'   holds the condition for a design with several treatments. Its
#'   alternative text, which [ggplot2::get_alt_text()] returns, gives every
#'   mean with its interval.
#' @references
#' Okabe, M., & Ito, K. (2008). *Color universal design (CUD): How to make
#' figures and presentations that are friendly to colorblind people*. J*Fly.
#' https://jfly.uni-koeln.de/color/
#'
#' Payton, M. E., Greenstone, M. H., & Schenker, N. (2003). Overlapping
#' confidence intervals or standard error intervals: What do they mean in terms
#' of statistical significance? *Journal of Insect Science, 3*, Article 34.
#' https://doi.org/10.1093/jis/3.1.34
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed effects
#' models. *Journal of Business & Economic Statistics, 36*(4), 672–683.
#' https://doi.org/10.1080/07350015.2016.1247004
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' Weissgerber, T. L., Milic, N. M., Winham, S. J., & Garovic, V. D. (2015).
#' Beyond bar and line graphs: Time for a new data presentation paradigm.
#' *PLOS Biology, 13*(4), Article e1002128.
#' https://doi.org/10.1371/journal.pbio.1002128
#'
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#' statistical inference. *Journal of the American Statistical Association,
#' 22*(158), 209–212. https://doi.org/10.1080/01621459.1927.10502953
#'
#' Zhang, S., Heck, P. R., Meyer, M. N., Chabris, C. F., Goldstein, D. G., &
#' Hofman, J. M. (2023). An illusion of predictability in scientific results:
#' Even experts confuse inferential uncertainty and outcome variability.
#' *Proceedings of the National Academy of Sciences, 120*(33), Article
#' e2302491120. https://doi.org/10.1073/pnas.2302491120
#'
#' @seealso [plot_solomon_change()], [plot_sensitization()]
#' @examples
#' plot_solomon_means(y_post, treat, pretested, data = solomon_example)
#'
#' # From a fit: the participants the model analyzed.
#' fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
#' plot_solomon_means(fit)
#'
#' # A six-group design: two treatments and a control.
#' plot_solomon_means(post_behavior, condition, pretested,
#'                    control = "Control", data = mai2020)
#'
#' # The means and intervals alone.
#' plot_solomon_means(y_post, treat, pretested, data = solomon_example,
#'                    show_individuals = FALSE)
#' @export
plot_solomon_means <- function(y_post = NULL, treat = NULL, pretested = NULL,
                               conf_level = 0.95, control = NULL, data = NULL,
                               fit = NULL, cluster = NULL, id = NULL,
                               show_individuals = TRUE) {
  fun <- "plot_solomon_means()"
  outcome <- .outcome_name(substitute(y_post), data)
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "cluster", "id"),
    environment(), parent.frame()
  )
  fit <- .figure_fit(y_post, fit, fun, .given_args(
    c("treat", "pretested", "control", "cluster", "id", "data"), environment()
  ))
  if (!is.null(fit)) {
    people <- .fit_participants(fit)
    if (missing(conf_level) && !is.null(fit$conf_level)) conf_level <- fit$conf_level
    outcome <- .outcome_name(fit$call$y_post, columns = TRUE)
  } else {
    people <- .data_participants(fun, y_post, treat, pretested, control,
                                 cluster = cluster, id = id)
  }
  .check_conf_level(conf_level)
  .check_flag(show_individuals, "show_individuals")

  cells <- .solomon_cell_table(people, adjusted = FALSE)
  .stop_empty_groups(people, cells, fun)
  rows <- people$rows
  conditions <- people$conditions
  # A 0/1 outcome is drawn as proportions with Wilson intervals, whose limits
  # stay within 0 and 1 (W7 of issue #198).
  binary <- all(rows$y[rows$analyzed] %in% c(0, 1))
  clustered <- .has_clusters(rows)

  # The pretested groups first, and in each the control first, then the
  # treatments.
  cells <- cells[order(-cells$pretested, match(cells$condition, conditions)), ]
  agg <- do.call(rbind, lapply(as.integer(rownames(cells)), function(i) {
    r <- rows[rows$cell == i & rows$analyzed, , drop = FALSE]
    .group_interval(as.numeric(r$y), conf_level, binary, if (clustered) r$cluster)
  }))
  agg <- data.frame(
    pretested = cells$pretested, treat = cells$treat,
    agg[c("n", "mean", "sd", "se", "lo", "hi")],
    arm = factor(cells$condition, levels = conditions),
    condition = factor(ifelse(cells$pretested == 1L, "Pretested", "Unpretested"),
                       levels = c("Pretested", "Unpretested")),
    n_data = cells$n, clusters = agg$clusters, df = agg$df, no_interval = agg$no_interval,
    stringsAsFactors = FALSE
  )
  # The figure of a 0/1 outcome shows its data as counts: a proportion and
  # its n are the whole of a group's 0/1 scores, and 0/1 points would lie on
  # two lines.
  points <- if (show_individuals && !binary) .means_points(people, agg)

  # Four conditions or more leave two panels side by side too little width
  # for the names of the conditions, so the panels are set one above the
  # other.
  stacked <- length(conditions) > 3L
  drawn <- if (binary) c(0, 1) else
    range(c(points$y, agg$mean, agg$lo, agg$hi), na.rm = TRUE)
  span <- if (diff(drawn) > 0) diff(drawn) else 1
  agg$label <- .means_labels(agg, binary, clustered)
  subtitle <- .wrap_figure_text(
    c(sprintf("%s%% confidence intervals of each %s; they do not test any contrast;",
              format(100 * conf_level), if (binary) "proportion" else "mean"),
      "see plot_solomon_estimation()"),
    .figure_note_size
  )
  caption <- .wrap_figure_text(
    .means_caption(people, cells, agg, points, binary, clustered), .figure_caption_size
  )
  layout <- .means_layout(
    conditions, agg$label, subtitle, caption, stacked, outcome,
    axis = paste("Posttest",
                 if (binary) "proportion" else if (is.null(points)) "mean" else "score")
  )
  below <- span * layout$below

  p <- ggplot2::ggplot(agg, ggplot2::aes(x = arm, y = mean))
  if (!is.null(points)) {
    look <- .point_look(max(agg$n_data))
    p <- p + .point_layers(
      points[points$analyzed, , drop = FALSE], points[!points$analyzed, , drop = FALSE],
      ggplot2::aes(x = x, y = y, colour = arm, shape = arm),
      size = look$size, alpha = look$alpha, stroke = look$stroke, inherit.aes = FALSE
    )
  }
  p <- p +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.1,
                           linewidth = 0.6, na.rm = TRUE) +
    ggplot2::geom_point(shape = 18, size = 3.4) +
    ggplot2::geom_text(ggplot2::aes(y = drawn[1] - layout$gap * below, label = label),
                       vjust = 1, size = layout$size, lineheight = 0.95, colour = "grey25") +
    ggplot2::facet_wrap(~ condition, nrow = if (stacked) 2L else 1L) +
    ggplot2::scale_x_discrete(
      limits = conditions, labels = function(x) .wrap_labels(x, layout$name_chars)
    ) +
    .figure_y_scale(drawn, drawn[1] - below, binary, low = stacked) +
    ggplot2::scale_colour_manual(values = .solomon_palette(conditions), drop = FALSE) +
    ggplot2::scale_shape_manual(values = .solomon_shapes(conditions), drop = FALSE) +
    # Set for the plot, not in the scales, so that a scale added to it brings
    # no legend: the conditions are named on the axis.
    ggplot2::guides(colour = "none", shape = "none") +
    ggplot2::labs(
      x = NULL, y = layout$y_title,
      title = if (binary) "Posttest proportions" else "Posttest means",
      subtitle = subtitle, caption = caption,
      alt = .means_alt(people, agg, points, binary, conf_level, outcome)
    ) +
    .figure_theme() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank())
  p
}

# Where the text of plot_solomon_means() goes. A ggplot does not know the
# size it will be drawn at, so the text is placed for a figure 7 inches wide
# and 4.5 inches high, as low as the package's vignettes and pkgdown draw
# one; a higher figure leaves more room.
#
# - `below`: the room for the group labels under the data, as a share of the
#   data's range. The labels have a height in inches, so the share follows
#   the height of the panels, which the lines of the subtitle, the caption,
#   and the names of the conditions reduce. A share of the range alone cut the
#   last line of the labels in panels set one above the other. At most
#   .6 of a panel is set aside, so that the data keep some height; labels
#   that need more fit from about 6 inches (judgment).
# - `gap`: the space above the labels, as a share of `below`; `size`: that of
#   their text, in millimetres.
# - `name_chars`: the characters of a line of a condition's name.
# - `y_title`: the title of the y axis with the outcome's name, on lines
#   that fit beside the panels.
.means_layout <- function(conditions, labels, subtitle, caption, stacked, outcome, axis) {
  k1 <- length(conditions)
  # The width of the panels over the conditions. With many of them the names
  # are short pieces, whose widths vary more, so an eighth is kept free.
  # Each line of the y title after the first takes 0.18 inches of it.
  name_chars <- function(title) {
    extra <- 0.18 * (.count_lines(title) - 1L)
    .label_chars((if (stacked) 5.32 - extra else 2.9 - extra / 2) / k1)
  }
  panel <- function(title) {
    names <- .wrap_labels(conditions, name_chars(title))
    .means_panel_height(.count_lines(subtitle), .count_lines(caption), .count_lines(names),
                        stacked)
  }

  y_title <- axis
  if (!is.null(outcome)) {
    beside <- panel(axis)
    chars <- .label_chars(if (stacked) 2 * beside + 0.35 else beside, 12)
    name <- paste0("(", outcome, ")")
    y_title <- paste(axis, name)
    if (nchar(y_title) > chars) y_title <- paste0(axis, "\n", .wrap_labels(name, chars))
  }

  # Labels of 2.9 mm where the panels are low. Their lines are 0.95 * 1.2
  # times the size of the text apart.
  size <- if (stacked) 2.9 else 3.1
  gap <- 0.07
  label <- size * ggplot2::.pt / 72 * (1 + 0.95 * 1.2 * (.count_lines(labels) - 1L))
  needed <- gap + label + 0.03
  # The y scale is 4% longer than from the floor to the highest value.
  share <- min(0.6, 1.04 * needed / panel(y_title))
  list(below = share / (1 - share), gap = gap / needed, size = size,
       name_chars = name_chars(y_title), y_title = y_title)
}

# The height, in inches, of a panel of plot_solomon_means() drawn `height`
# inches high. The title, the margins, and the space around the text take
# 0.75 inches, or 0.952 with a second row of panels; a line of text takes
# 1.08 times its size (a line height of 0.9, in lines set 1.2 times the size
# of their text). Measured on the pdf() device, as .classic_flow_panel_height()
# is; test-plot-means.R compares it with the drawn panels.
.means_panel_height <- function(subtitle_lines, caption_lines, name_lines, stacked,
                                height = 4.5) {
  rows <- if (stacked) 2L else 1L
  text <- 1.08 / 72 * (subtitle_lines * .figure_note_size +
                         (caption_lines + name_lines + rows) * .figure_caption_size)
  max(0.1, (height - (if (stacked) 0.952 else 0.75) - text) / rows)
}

# The most lines that any of the texts `x` has.
.count_lines <- function(x) max(lengths(strsplit(x, "\n", fixed = TRUE)))

# The participants' points of plot_solomon_means(), to the left of their
# group's mean, which stays on the tick of its condition, so that a layer
# added at a condition lands on its mean as before. One row for each
# posttest.
.means_points <- function(people, agg) {
  rows <- people$rows[!is.na(people$rows$y), , drop = FALSE]
  cells <- people$cells
  arm <- factor(cells$condition[rows$cell], levels = people$conditions)
  at <- as.integer(arm)
  for (i in unique(rows$cell)) {
    k <- rows$cell == i
    at[k] <- at[k] - 0.26 + .spread(as.numeric(rows$y[k]), 0.15)
  }
  data.frame(
    x = at, y = as.numeric(rows$y), arm = arm,
    condition = factor(ifelse(cells$pretested[rows$cell] == 1L, "Pretested", "Unpretested"),
                       levels = levels(agg$condition)),
    analyzed = rows$analyzed
  )
}

# The label under each group: its size, "n = 24 of 35" when some of its
# participants were not analyzed, its clusters, and, for a 0/1 outcome, the
# count behind the proportion.
.means_labels <- function(agg, binary, clustered) {
  n <- ifelse(agg$n == agg$n_data, sprintf("n = %d", agg$n),
              sprintf("n = %d of %d", agg$n, agg$n_data))
  if (binary) n <- paste0(n, "\n", sprintf("%d/%d", as.integer(round(agg$mean * agg$n)), agg$n))
  if (clustered) {
    n <- paste0(n, "\n", agg$clusters, ifelse(agg$clusters == 1L, " cluster", " clusters"))
  }
  n
}

# The caption: what the marks are, how the intervals were made, who is
# counted, and what is not in the means.
.means_caption <- function(people, cells, agg, points, binary, clustered) {
  open <- !is.null(points) && any(!points$analyzed)
  marks <- if (binary) {
    "Diamonds: proportions. Under each group: its n, and the number scored 1 of those n."
  } else if (is.null(points)) {
    "Diamonds: means."
  } else if (open) {
    paste("Points: participants with a posttest (filled: analyzed; open: not analyzed).",
          "Diamonds: means of the filled points.")
  } else {
    "Points: participants. Diamonds: their means."
  }
  left_out <- .not_analyzed_text(cells)
  counted <- if (!is.null(left_out)) {
    # Data have no model, so the participants counted are those the means
    # can use.
    paste0(if (!is.null(people$fit)) "Not analyzed: "
           else if (binary) "Not in the proportions: " else "Not in the means: ",
           left_out, ".")
  }
  adjusted <- if (.figure_adjusts(people$fit)) {
    paste(if (binary) "The proportions" else "The means",
          "are as observed, not adjusted as in the model;",
          "plot_sensitization() draws the adjusted means.")
  }
  without <- .no_interval_text(paste(tolower(agg$condition), agg$arm), agg$no_interval)
  counted <- c(counted, .unassigned_text(people))
  c(marks, paste(c(.interval_method(agg, binary, clustered), without), collapse = " "),
    if (length(counted)) paste(counted, collapse = " "), .exposure_note(people$fit), adjusted)
}

# Whether a fit adjusts the means, for a pretest or a covariate. An exposure
# is not one; .exposure_note() is for it. Unlike .fit_adjusts(), it also takes
# NULL, for data, and a fit of fit_solomon_ml().
.figure_adjusts <- function(fit) {
  if (is.null(fit)) return(FALSE)
  if (inherits(fit, "solomon_ml")) return(TRUE)
  terms <- if (inherits(fit, "solomon_ngroup")) c("condition", fit$conditions$term)
  .fit_has_pretest(fit) || length(setdiff(names(fit$data), c(.design_names(fit), terms))) > 0L
}

# Alternative text: every mean with its interval and n, and one sentence on
# the pattern (row U6; Lundgard & Satyanarayan, 2022). The pattern compares
# the drawn means and claims no effect. It is made from the means themselves,
# not from their rounded text.
.means_alt <- function(people, agg, points, binary, conf_level, outcome) {
  number <- if (binary) .prop else .num
  digits <- .estimate_digits(agg$mean, agg$lo, agg$hi)
  value <- function(x) number(x, digits)
  between <- function(i, j) {
    .text_differences(agg$mean[i] - agg$mean[j], c(agg$mean, agg$lo, agg$hi))
  }
  each <- function(panel) {
    a <- agg[agg$condition == panel, ]
    paste0(panel, " groups: ",
           paste(sprintf("%s %s, n = %d%s", a$arm, .estimate_text(a$mean, a$lo, a$hi, value), a$n,
                         ifelse(a$n < a$n_data, paste(" of", a$n_data), "")),
                 collapse = "; "), ".")
  }
  what <- if (binary) "proportion" else "mean"
  pattern <- if (length(people$conditions) == 2L) {
    d <- between(c(2, 4), c(1, 3))
    one <- function(x) {
      if (x == 0) "equal to" else paste(.text_size(x, number), if (x > 0) "above" else "below")
    }
    sprintf("The %s %s is %s the %s %s with a pretest and %s it without one.",
            people$conditions[2], what, one(d[1]), people$conditions[1], what, one(d[2]))
  } else {
    top <- which.max(agg$mean)
    low <- which.min(agg$mean)
    name <- function(i) paste(tolower(agg$condition[i]), agg$arm[i])
    if (between(top, low) == 0) sprintf("All the %ss are equal.", what) else
      sprintf("The highest %s is that of %s (%s), and the lowest that of %s (%s).",
              what, name(top), value(agg$mean[top]), name(low), value(agg$mean[low]))
  }
  paste0(
    "Posttest ", what, "s", if (!is.null(outcome)) paste0(" of ", outcome),
    " in the ", .count_word(nrow(agg)), " groups of a Solomon design, with ",
    format(100 * conf_level), "% confidence intervals of each ", what,
    if (!is.null(points)) " and a point for each participant",
    if (!is.null(points) && nrow(points) < nrow(people$rows)) " with a posttest", ". ",
    paste(c(each("Pretested"), each("Unpretested"), pattern, .exposure_note(people$fit)),
          collapse = " ")
  )
}

# The posttest scores of a figure drawn from data: numeric, or logical read
# as 0/1, with at least one observed unless `require_observed` is FALSE
# (W7 of issue #198). plot_solomon_design() draws a group with no observed
# posttest as flagged, so it checks only the type (row D3).
.figure_posttest_scores <- function(y_post, require_observed = TRUE) {
  if (is.logical(y_post)) y_post <- as.integer(y_post)
  if (!is.numeric(y_post)) {
    stop("`y_post` must hold numeric scores, not ", class(y_post)[1], ".", call. = FALSE)
  }
  if (require_observed && !any(!is.na(y_post))) {
    stop("`y_post` has no observed scores.", call. = FALSE)
  }
  y_post
}

# Stops when every group that has scores has a single one: a table of group
# means, which a figure of participants' scores would draw as groups of one
# (W7 of issue #198).
.stop_group_summaries <- function(n, fun) {
  n <- n[!is.na(n) & n > 0]
  if (length(n) && all(n == 1)) {
    stop(structure(
      class = c("solomonR_summary_data_error", "error", "condition"),
      list(
        message = paste0(
          "Every group has a single score, as in a table of group means. `", fun,
          "` draws participants' scores, one row per participant. Analyze group ",
          "means, standard deviations, and sizes with `solomon_from_summary()`."
        ),
        call = NULL
      )
    ))
  }
  invisible(NULL)
}

# Wilson's (1927) score interval for a proportion, in the form of
# .t_interval(). Its limits stay within 0 and 1, where the Wald limits of a
# rare outcome fall below 0. Brown, Cai, and DasGupta (2001,
# https://doi.org/10.1214/ss/1009213286) recommend it, per their abstract,
# for small n.
.wilson_interval <- function(v, level = 0.95) {
  v <- v[!is.na(v)]
  n <- length(v)
  if (n == 0L) return(c(mean = NA_real_, lo = NA_real_, hi = NA_real_, n = 0))
  p <- mean(v)
  z <- stats::qnorm(1 - (1 - level) / 2)
  centre <- (p + z^2 / (2 * n)) / (1 + z^2 / n)
  half <- z / (1 + z^2 / n) * sqrt(p * (1 - p) / n + z^2 / (4 * n^2))
  c(mean = p, lo = max(0, centre - half), hi = min(1, centre + half), n = n)
}
