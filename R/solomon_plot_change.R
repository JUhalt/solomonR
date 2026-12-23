# Pretest-to-posttest trajectories for the pretested groups (issue #28).

.t_interval <- function(v, level = 0.95) {
  v <- v[!is.na(v)]
  n <- length(v)
  if (n < 2L) return(c(mean = if (n) mean(v) else NA_real_, lo = NA_real_, hi = NA_real_, n = n))
  se <- stats::sd(v) / sqrt(n)
  crit <- stats::qt(1 - (1 - level) / 2, df = n - 1)
  c(mean = mean(v), lo = mean(v) - crit * se, hi = mean(v) + crit * se, n = n)
}

#' Pretest-to-posttest change in a Solomon design
#'
#' `r lifecycle::badge("stable")`
#' Draws each group's scores at the occasions it was observed at, with their
#' means and confidence intervals. In the pretested groups a line joins the
#' pretest and the posttest of each participant and, in black, the group's two
#' means. The unpretested groups have a posttest only: their missing pretest
#' is the experimental manipulation (Solomon, 1949), not missing data, so
#' their panels have no column for it.
#'
#' Scores that are missing though they were due, which differ from a pretest
#' absent by design, are drawn as crosses in a band below the scores, as in
#' the missing-data figures of Tierney and Cook (2023), and counted in the
#' caption. Under each column is the n of its mean, of the participants in the
#' group ("27 of 50"). Reports of a trial should give the losses of each group
#' with their reasons (Hopewell et al., 2025, item 22b). No missing score is
#' imputed; see [check_solomon_missing()].
#'
#' Filled points are in the means and open points are not:
#'
#' * The posttest mean is that of every observed posttest.
#' * The pretest mean is that of the pretested participants who have a
#'   posttest too, so that the line between a group's means describes the
#'   participants whose outcome is known. The pretests of the others are open.
#' * With a `fit`, both means are those of the participants the model
#'   analyzed.
#'
#' A pretested group in which no participant has both scores has no pretest
#' mean, and the caption names it. The points are spread by a fixed rule, not
#' at random. Colors are those of Okabe and Ito (2008), the control first; the
#' shape marks the condition too, and a group keeps both whichever groups are
#' drawn.
#'
#' With `show_individuals = FALSE` the figure shows the means alone, on one
#' pair of axes, as it was drawn by default before solomonR 0.9.0: color and
#' shape mark the condition, and an open point an unpretested group. The
#' caption gives the n of the means and says whose scores they leave out. The
#' legend sets long names on several lines. A color scale added to such a
#' figure `p` needs the same `labels`, which are
#' `ggplot2::get_guide_data(p, "colour")$.label`; otherwise the shapes get a
#' legend of their own.
#'
#' Both occasions share one scale. When one of them is scored 0/1 and the
#' other is not, as for a pretest score and a posttest passed or failed, the
#' lines do not show an amount of change, and the caption says so. For such
#' data, [plot_solomon_means()] shows the posttest on its own scale. Other
#' differences of scale, such as a count of events after a questionnaire score,
#' cannot be recognized in the numbers: the lines and the alternative text then
#' show a difference that is not an amount of change. For a fit of a count
#' model, the alternative text says so.
#'
#' A change reading of this figure applies only to the pretested groups. The
#' Solomon contrasts the package reports compare posttests, adjusting for the
#' pretest where one exists; see [compare_solomon_methods()] for the estimand
#' behind each analysis.
#'
#' @section Intervals:
#' Each interval is of one mean. The intervals of the pretest and the posttest
#' of the same participants say nothing of their change, because the two scores
#' are correlated (Cumming et al., 2007, Rule 8). They use t with n - 1
#' degrees of freedom; Wilson's (1927) score interval for an occasion scored
#' 0/1; and, for a fit made with `cluster`, the cluster-robust CR2 standard
#' error with Satterthwaite degrees of freedom (Pustejovsky & Tipton, 2018).
#' The caption names the means without an interval, with the reasons that
#' [plot_solomon_means()] explains.
#'
#' @section Data the figure can draw:
#' Each row must be one participant's scores. The figure stops with an error
#' of class
#'
#' * `solomonR_summary_data_error` when every group has a single posttest, as
#'   in a table of group means: analyze such a table with
#'   [solomon_from_summary()];
#' * `solomonR_long_data_error` when `id` shows that participants have more
#'   than one row (long data, with one row per occasion). Without `id`, such
#'   rows cannot be told from different participants, and each is counted as
#'   one;
#' * `solomonR_figure_fit_error` for a result that does not hold the
#'   participants' scores, such as a fit from `fit_solomon_mmrm()` or
#'   `solomon_from_summary()`.
#'
#' The intervals of data assume independent participants. For clustered data,
#' give a fit made with `cluster`.
#'
#' @section Designs with several treatments:
#' For a Solomon N-group design, with k treatments and a control each with
#' and without a pretest (Steyn, 2009), give `treat` as a factor or character
#' vector of conditions and name the control with `control`. The figure then
#' shows all 2(k + 1) groups, the control first, under the names that
#' [report_solomon()] gives them. With more than three conditions the
#' pretested groups are set above the unpretested ones, which needs a figure
#' about 6 inches high.
#'
#' @param y_post Numeric posttest scores. A fit given here is used as `fit`.
#' @param treat Treatment indicator coded 0 = control and 1 = treatment; or,
#'   for a design with several treatments, a factor or character vector of
#'   conditions, with the control named by `control`.
#' @param pretested Pretest indicator coded 0 = unpretested and 1 = pretested.
#' @param y_pre Numeric pretest scores, missing by design for unpretested
#'   participants.
#' @param show_individuals Logical; draw the participants' scores? Default
#'   `TRUE`. `FALSE` draws the means alone, on one pair of axes.
#' @param conf_level Confidence level for the intervals. Default is 0.95, or
#'   the level of `fit`.
#' @param control The control condition, when `treat` is a factor or
#'   character vector. With two conditions the figure is the same as with a
#'   0/1 `treat`; with `show_individuals = FALSE`, its legend and its caption
#'   have the conditions' own names.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @param fit Optional fit from [fit_solomon_glm()] or [fit_solomon_ml()],
#'   made with a pretest, used instead of the data.
#' @param id Optional participant identifiers, one for each row, used only to
#'   refuse data in which a participant has several rows.
#'
#' @return A ggplot object. Its `data` element holds the means, one row for
#'   each group and occasion: `group`, `condition`, `time`, `mean`, the limits
#'   `lo` and `hi`, `n` (the scores in the mean), `design`, `n_observed` (the
#'   scores observed), `n_data` (the participants in the data), `df`, and
#'   `no_interval` (why a mean has no interval, or `NA`). Its alternative
#'   text, which [ggplot2::get_alt_text()] returns, gives every mean with its
#'   interval.
#'
#' @references
#' Cumming, G., Fidler, F., & Vaux, D. L. (2007). Error bars in experimental
#' biology. *The Journal of Cell Biology, 177*(1), 7–11.
#' https://doi.org/10.1083/jcb.200611141
#'
#' Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
#' Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
#' Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
#' Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S. N.,
#' . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
#' Updated guideline for reporting randomised trials. *BMJ, 389*, Article
#' e081124. https://doi.org/10.1136/bmj-2024-081124
#'
#' Okabe, M., & Ito, K. (2008). *Color universal design (CUD): How to make
#' figures and presentations that are friendly to colorblind people*. J*Fly.
#' https://jfly.uni-koeln.de/color/
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed effects
#' models. *Journal of Business & Economic Statistics, 36*(4), 672–683.
#' https://doi.org/10.1080/07350015.2016.1247004
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' Tierney, N., & Cook, D. (2023). Expanding tidy data principles to
#' facilitate missing data exploration, visualization and assessment of
#' imputations. *Journal of Statistical Software, 105*(7), 1–31.
#' https://doi.org/10.18637/jss.v105.i07
#'
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#' statistical inference. *Journal of the American Statistical Association,
#' 22*(158), 209–212. https://doi.org/10.1080/01621459.1927.10502953
#'
#' @seealso [plot_solomon_means()], [check_solomon_missing()]
#' @examples
#' plot_solomon_change(y_post, treat, pretested, y_pre, data = solomon_example)
#'
#' # A six-group design in which 78 participants have no posttest.
#' plot_solomon_change(post_behavior, condition, pretested, pre_behavior,
#'                     control = "Control", data = mai2020)
#'
#' # The means alone.
#' plot_solomon_change(y_post, treat, pretested, y_pre, data = solomon_example,
#'                     show_individuals = FALSE)
#'
#' @export
plot_solomon_change <- function(y_post = NULL, treat = NULL, pretested = NULL,
                                y_pre = NULL, show_individuals = TRUE,
                                conf_level = 0.95, control = NULL, data = NULL,
                                fit = NULL, id = NULL) {
  fun <- "plot_solomon_change()"
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre", "id"),
    environment(), parent.frame()
  )
  fit <- .figure_fit(y_post, fit, fun, .given_args(
    c("treat", "pretested", "y_pre", "control", "id", "data"), environment()
  ))
  if (!is.null(fit)) {
    people <- .fit_participants(fit)
    if (is.null(people$rows$y_pre)) {
      stop("The fit has no pretest, so it shows no change. Fit the model with `y_pre`, ",
           "or draw the posttests with plot_solomon_means().", call. = FALSE)
    }
    if (missing(conf_level) && !is.null(fit$conf_level)) conf_level <- fit$conf_level
  } else {
    if (!is.null(y_post) && is.null(y_pre)) {
      stop("`y_pre` is required: the figure draws each group from pretest to posttest.",
           call. = FALSE)
    }
    # A pretest that is missing throughout is often logical NA.
    if (is.logical(y_pre) && all(is.na(y_pre))) y_pre <- as.numeric(y_pre)
    if (!is.null(y_pre) && !is.numeric(y_pre)) {
      stop("`y_pre` must hold numeric scores, not ", class(y_pre)[1], ".", call. = FALSE)
    }
    people <- .data_participants(fun, y_post, treat, pretested, control, y_pre = y_pre, id = id)
  }
  .check_conf_level(conf_level)
  .check_flag(show_individuals, "show_individuals")

  scores <- .change_scores(people)
  summaries <- .change_summaries(people, scores, conf_level)
  caption <- .wrap_figure_text(
    .change_caption(people, scores, summaries, conf_level, show_individuals),
    .figure_caption_size
  )
  binary <- all(attr(summaries, "binary"))
  p <- if (show_individuals) {
    .change_panels(people, scores, summaries, binary)
  } else {
    .change_overlay(people, summaries)
  }
  p +
    ggplot2::labs(
      x = NULL,
      y = if (binary) "Proportion" else if (show_individuals) "Score" else "Mean score",
      colour = NULL, shape = NULL,
      title = "Pretest-to-posttest change", caption = caption,
      alt = .change_alt(people, summaries, conf_level, show_individuals)
    )
}

# The names of the groups in this figure: those of report_solomon()'s design
# statement, "Pretested treatment" and "Pretested RP" (row C5).
.change_group_names <- function(people) .capitalized(people$cells$group)

# The names of the groups in the text of the figure, for the names `group` of
# .change_group_names(). Those are the same but in the figure of the means
# alone when `control` names two conditions: its legend has the user's names,
# so its text has "Pretested Waitlist" for "Pretested control".
.change_shown_names <- function(people, group, show_individuals) {
  group <- as.character(group)
  if (show_individuals || !people$coded ||
      identical(people$conditions, c("Control", "Treatment"))) return(group)
  cells <- people$cells
  shown <- paste(ifelse(cells$pretested == 1L, "Pretested", "Unpretested"), cells$condition)
  shown[match(group, .change_group_names(people))]
}

# One row for each score a participant could have: a pretest for the
# pretested and a posttest for everyone. The unpretested groups have no
# pretest by design (Solomon, 1949), so they have no row for one. `used` is
# whether the score is in its group's mean: the scores of the participants
# analyzed. For data, those are the participants with a posttest, so that
# the pretest mean and the posttest mean of a group describe the same
# participants but for those who lack only the pretest, as at the default
# pretest center of fit_solomon_glm() (issue #135).
.change_scores <- function(people) {
  rows <- people$rows
  rows$person <- seq_len(nrow(rows))
  pretested <- people$cells$pretested[rows$cell] == 1L
  one <- function(d, value, time) {
    data.frame(cell = d$cell, person = d$person, time = rep(time, nrow(d)),
               score = as.numeric(d[[value]]),
               used = d$analyzed & !is.na(d[[value]]),
               cluster = if (is.null(d$cluster)) rep(NA_character_, nrow(d)) else d$cluster,
               stringsAsFactors = FALSE)
  }
  out <- rbind(one(rows[pretested, , drop = FALSE], "y_pre", "Pretest"),
               one(rows, "y", "Posttest"))
  out$time <- factor(out$time, levels = c("Pretest", "Posttest"))
  out
}

# The means of the figure, one row for each group and occasion with a score
# in the mean, and their intervals: t; Wilson's for an occasion scored 0/1;
# and cluster-robust for a fit with clusters.
.change_summaries <- function(people, scores, level) {
  cells <- people$cells
  names <- .change_group_names(people)
  times <- levels(scores$time)
  binary <- vapply(times, function(t) {
    v <- scores$score[scores$time == t & scores$used]
    length(v) > 0L && all(v %in% c(0, 1))
  }, logical(1))
  # An occasion without a score in any mean takes the other's scale.
  none <- !vapply(times, function(t) any(scores$used & scores$time == t), logical(1))
  binary[none] <- binary[rev(none)]
  clustered <- .has_clusters(people$rows)

  out <- do.call(rbind, lapply(times, function(t) {
    do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
      d <- scores[scores$cell == i & scores$time == t, , drop = FALSE]
      used <- d[d$used, , drop = FALSE]
      if (!nrow(used)) return(NULL)
      s <- .group_interval(used$score, level, binary[[t]], if (clustered) used$cluster)
      data.frame(
        group = factor(names[i], levels = names),
        condition = factor(cells$condition[i], levels = people$conditions),
        time = factor(t, levels = times), mean = s$mean, lo = s$lo, hi = s$hi, n = s$n,
        design = if (cells$pretested[i] == 1L) "pretested" else "unpretested",
        n_observed = sum(!is.na(d$score)), n_data = nrow(d), df = s$df,
        no_interval = s$no_interval, stringsAsFactors = FALSE
      )
    }))
  }))
  rownames(out) <- NULL
  attr(out, "binary") <- binary
  attr(out, "clustered") <- clustered
  out
}

# The figure with the participants: a panel for each group, with a column
# for each occasion it was observed at. A participant's scores are joined;
# the group's means, black, stand at the outer side of their scores, so that
# neither hides the other. Missing scores are crosses in a band below the
# scores (row C2).
.change_panels <- function(people, scores, summaries, binary) {
  cells <- people$cells
  conditions <- people$conditions
  k1 <- length(conditions)
  # In the order of plot_solomon_means(): the pretested groups first, and in
  # each the control first.
  order <- order(-cells$pretested, match(cells$condition, conditions))
  names <- .change_group_names(people)
  panel <- function(i) factor(names[i], levels = names[order])
  layout <- .change_layout(k1)
  stacked <- layout$stacked

  scores$panel <- panel(scores$cell)
  scores$condition <- factor(cells$condition[scores$cell], levels = conditions)
  scores$x <- ifelse(scores$time == "Pretest", 1.27, 1.73)
  seen <- !is.na(scores$score)
  for (g in unique(paste(scores$cell, scores$time))) {
    in_column <- paste(scores$cell, scores$time) == g
    k <- in_column & seen
    scores$x[k] <- scores$x[k] + .spread(scores$score[k], 0.14)
    k <- in_column & !seen
    scores$x[k] <- scores$x[k] + .spread(seq_len(sum(k)), 0.14)
  }
  observed <- scores[seen, , drop = FALSE]
  both <- observed$person %in% observed$person[duplicated(observed$person)]
  lines <- observed[both, , drop = FALSE]
  absent <- scores[!seen, , drop = FALSE]

  summaries$panel <- panel(match(summaries$group, names))
  summaries$x <- as.integer(summaries$time)

  drawn <- range(c(observed$score, summaries$lo, summaries$hi, summaries$mean), na.rm = TRUE)
  if (binary) drawn <- c(0, 1)
  span <- if (diff(drawn) > 0) diff(drawn) else 1
  # From the top: a gap, the band of missing scores if any is missing, and
  # the numbers of scores. Panels one above the other are low, so there each
  # takes a larger share; the gap keeps the "Missing" of the axis apart from
  # the lowest number (judgment; test-plot-change.R measures both at 7 by 6
  # inches).
  row <- span * if (stacked) 0.17 else 0.085
  numbers <- span * if (stacked) 0.19 else 0.085
  top <- drawn[1] - span * if (stacked && nrow(absent)) 0.12 else 0.06
  band <- c(top - row, top)
  if (nrow(absent)) {
    u <- (seq_len(nrow(absent)) * 0.7548776662) %% 1
    absent$score <- band[1] + (0.2 + 0.6 * u) * row
    top <- band[1] - 0.03 * span
  }

  # The n of each column's mean, as under the groups of
  # plot_solomon_means(): "27 of 50" participants, or "n = 30" when all are
  # in it; "27/50" where the panels are narrow.
  columns <- expand.grid(cell = seq_len(nrow(cells)), time = levels(scores$time),
                         stringsAsFactors = FALSE)
  columns <- columns[cells$pretested[columns$cell] == 1L | columns$time == "Posttest", ]
  columns$n <- mapply(function(i, t) sum(scores$cell == i & scores$time == t),
                      columns$cell, columns$time)
  columns$used <- mapply(function(i, t) sum(scores$used & scores$cell == i & scores$time == t),
                         columns$cell, columns$time)
  columns$label <- if (.change_compact(people)) sprintf("%d/%d", columns$used, columns$n) else
    ifelse(columns$used == columns$n, sprintf("n = %d", columns$n),
           sprintf("%d of %d", columns$used, columns$n))
  columns$x <- match(columns$time, levels(scores$time))
  columns$panel <- panel(columns$cell)

  # The width of a panel: two columns, or the posttest's alone.
  width <- ifelse(cells$pretested == 1L, 1L, 2L)
  edges <- data.frame(panel = panel(rep(seq_len(nrow(cells)), 2L)),
                      x = c(vapply(layout$x[width], `[`, 0, 1L), vapply(layout$x[width], `[`, 0, 2L)),
                      y = drawn[1])
  strips <- paste0(
    ifelse(cells$pretested == 1L, "Pretested", "Unpretested"), "\n",
    .wrap_labels(sub("^(un)?pretested ", "", cells$group),
                 .label_chars(if (stacked) 5.6 / k1 else 0.95 * if (k1 == 2L) 1.4 else 1))
  )
  names(strips) <- names
  look <- .point_look(max(columns$n))
  colours <- .solomon_palette(conditions)

  p <- ggplot2::ggplot(summaries, ggplot2::aes(x = x, y = mean))
  if (nrow(absent)) {
    p <- p + ggplot2::geom_rect(
      data = data.frame(panel = panel(seq_len(nrow(cells)))),
      xmin = -Inf, xmax = Inf, ymin = band[1], ymax = band[2], fill = "grey92",
      inherit.aes = FALSE
    )
  }
  p <- p +
    ggplot2::geom_blank(data = edges, ggplot2::aes(x = x, y = y), inherit.aes = FALSE) +
    ggplot2::geom_line(
      data = lines, ggplot2::aes(x = x, y = score, group = person, colour = condition),
      alpha = max(0.12, look$alpha * 0.4), linewidth = 0.3, inherit.aes = FALSE
    ) +
    .point_layers(
      observed[observed$used, , drop = FALSE], observed[!observed$used, , drop = FALSE],
      ggplot2::aes(x = x, y = score, colour = condition, shape = condition),
      size = look$size, alpha = look$alpha, stroke = look$stroke, inherit.aes = FALSE
    )
  if (nrow(absent)) {
    p <- p + ggplot2::geom_point(
      data = absent, ggplot2::aes(x = x, y = score, colour = condition),
      shape = 4, size = 1.4, stroke = 0.45, inherit.aes = FALSE
    )
  }
  traced <- summaries$panel %in% summaries$panel[summaries$time == "Pretest"]
  p +
    ggplot2::geom_line(data = summaries[traced, , drop = FALSE],
                       ggplot2::aes(group = panel), linewidth = 0.7) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi), width = 0.12,
                           linewidth = 0.6, na.rm = TRUE) +
    ggplot2::geom_point(shape = 18, size = 3.2) +
    ggplot2::geom_text(data = columns, ggplot2::aes(x = x, y = top, label = label),
                       vjust = 1, size = 2.9, colour = "grey25", inherit.aes = FALSE) +
    (if (stacked) {
      ggplot2::facet_wrap(~ panel, nrow = 2L, scales = "free_x",
                          labeller = ggplot2::as_labeller(strips))
    } else {
      ggplot2::facet_grid(~ panel, scales = "free_x", space = "free_x",
                          labeller = ggplot2::as_labeller(strips))
    }) +
    ggplot2::scale_x_continuous(
      breaks = 1:2, labels = if (k1 > 4L) c("Pre", "Post") else levels(scores$time),
      expand = ggplot2::expansion()
    ) +
    .figure_y_scale(drawn, top - numbers, binary,
                    extra = if (nrow(absent)) c(Missing = mean(band)), low = stacked) +
    # In a figure lower than the help page asks for, the n labels can reach
    # just below their panel; they are not cut there.
    ggplot2::coord_cartesian(clip = "off", default = TRUE) +
    ggplot2::scale_colour_manual(values = colours, drop = FALSE) +
    ggplot2::scale_shape_manual(values = .solomon_shapes(conditions), drop = FALSE) +
    # For the plot, so that a scale added to it brings no legend.
    ggplot2::guides(colour = "none", shape = "none") +
    .figure_theme() +
    ggplot2::theme(panel.grid.major.x = ggplot2::element_blank(),
                   panel.grid.minor = ggplot2::element_blank(),
                   strip.clip = "off")
}

# How .change_panels() sets the groups of `k1` conditions. Up to six groups
# stand in one row, on one scale. More would leave a panel too little width
# for its two columns: the pretested groups are then set above the
# unpretested ones, each condition in its own column (`stacked`). `x` holds
# the ends of the x scale in a pretested and in an unpretested panel, whose
# columns are at 1 (the pretest) and 2 (the posttest). `room` is the smallest
# distance, in inches, between two neighbouring columns of a figure 7 inches
# wide, 5.9 of them for the panels, which are 0.076 inches apart.
.change_layout <- function(k1) {
  stacked <- k1 > 3L
  x <- if (stacked) list(c(0.55, 2.45), c(1.35, 2.45)) else list(c(0.62, 2.38), c(1.26, 2.54))
  widths <- vapply(x, diff, numeric(1))
  unit <- 5.9 / (k1 * if (stacked) widths[1] else sum(widths))
  list(stacked = stacked, x = x, room = min(unit, 0.076 + unit * (widths[1] - 1)))
}

# Whether the columns are too close together for labels such as "27 of 50".
.change_compact <- function(people) {
  n <- max(tabulate(people$rows$cell, nrow(people$cells)))
  2L * nchar(n) + 4L > .label_chars(.change_layout(length(people$conditions))$room, 2.9 * ggplot2::.pt)
}

# The figure without the participants: the groups' means on one pair of
# axes, as the figure was drawn by default before solomonR 0.9.0. Colour and
# shape mark the condition, and an open point an unpretested group, which
# has no line.
.change_overlay <- function(people, summaries) {
  conditions <- people$conditions
  # Both layers of points get every group, those of the other layer without a
  # mean, so that they are dodged as the lines are.
  means_of <- function(design) {
    s <- summaries
    s$mean[s$design != design] <- NA
    s
  }
  dodge <- ggplot2::position_dodge(width = if (length(conditions) > 2L) 0.3 else 0.2)
  # The lines get every group, so that they are dodged as the points are and
  # each line ends at its group's points; a group drawn at posttest only has
  # one point and draws no line (row C1 of issue #198). With no group traced
  # there is no line to draw.
  line_data <- if (any(summaries$time == "Pretest")) summaries else summaries[0L, ]
  # The legend lists the conditions drawn; the others keep their colours and
  # shapes.
  present <- conditions[conditions %in% summaries$condition]
  # Up to three conditions stand in a row of the legend, and long names are
  # set on lines, so that it fits a figure 7 inches wide.
  columns <- min(3L, length(present))
  legend <- .wrap_labels(present, .label_chars(6 / columns - 0.5))
  keys <- function(...) ggplot2::guide_legend(ncol = columns, byrow = TRUE, ...)
  ggplot2::ggplot(
    summaries, ggplot2::aes(x = time, y = mean, colour = condition, group = group)
  ) +
    ggplot2::geom_line(data = line_data, position = dodge) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi),
                           width = if (length(conditions) > 2L) 0.04 else 0.08,
                           position = dodge, na.rm = TRUE) +
    .point_layers(means_of("pretested"), means_of("unpretested"),
                  ggplot2::aes(shape = condition), size = 2.8, position = dodge,
                  na.rm = TRUE) +
    ggplot2::scale_x_discrete(limits = levels(summaries$time)) +
    ggplot2::scale_y_continuous(labels = .figure_break_labels) +
    ggplot2::scale_colour_manual(values = .solomon_palette(conditions), limits = conditions,
                                 breaks = present, labels = legend) +
    ggplot2::scale_shape_manual(values = .solomon_shapes(conditions), limits = conditions,
                                breaks = present, labels = legend) +
    # For the plot, not in the scales, so that the legend stays as it is when a
    # colour scale is added: points alone, in the same rows. ggplot2 joins the
    # colours and the shapes when their labels are the same.
    ggplot2::guides(colour = keys(override.aes = list(linetype = 0)), shape = keys()) +
    .figure_theme() +
    ggplot2::theme(legend.position = "bottom")
}

# Whether one occasion is scored 0/1 and the other is not, so that their
# means are on different scales. Other differences of scale do not show in
# the scores.
.change_scales_differ <- function(summaries) {
  length(unique(attr(summaries, "binary"))) > 1L
}

# Whether a fit is of a count model. Its posttest is a count, whatever the
# pretest is: the scores do not say whether a pretest of whole numbers is a
# count of the same kind, so the text states the condition.
.fit_of_counts <- function(fit) {
  inherits(fit, c("solomon_glm", "solomon_ngroup")) && .is_count_family(stats::family(fit$model))
}

# The n of each group's means, "30", "20 of 30", or, where the two occasions
# differ, "18 at pretest and 20 at posttest, of 30", named by the group.
.change_group_n <- function(summaries) {
  groups <- as.character(unique(summaries$group[order(summaries$group)]))
  vapply(groups, function(g) {
    s <- summaries[summaries$group == g, , drop = FALSE]
    if (length(unique(s$n)) > 1L) {
      return(paste0(.series_and(sprintf("%d at %s", s$n, tolower(s$time))), ", of ", s$n_data[1]))
    }
    if (s$n[1] < s$n_data[1]) sprintf("%d of %d", s$n[1], s$n_data[1]) else sprintf("%d", s$n[1])
  }, "")
}

# For the figure of the means alone, which draws neither the participants nor
# the n of a column: the n of the means, which a figure with error bars has
# to state (Cumming et al., 2007, Rule 2), and whose scores the means leave
# out. With more than eight groups, whose list would fill the caption, the
# range of the n.
.change_means_text <- function(people, scores, summaries) {
  n <- .change_group_n(summaries)
  size <- if (length(unique(n)) == 1L) {
    sprintf("n = %s in each mean.", n[1])
  } else if (length(n) <= 8L) {
    shown <- .uncapitalized(.change_shown_names(people, names(n), FALSE))
    paste0("n of the means: ", paste(shown, n, collapse = "; "), ".")
  } else {
    sprintf("n of the means: %d to %d.", min(summaries$n), max(summaries$n))
  }
  out <- length(unique(scores$person[!is.na(scores$score) & !scores$used]))
  who <- sprintf("%d %s", out, if (out == 1L) "participant" else "participants")
  c(size, if (out) {
    if (is.null(people$fit)) {
      paste0("The pretest means leave out the pretests of ", who, " without a posttest.")
    } else {
      paste0("The means leave out the scores of ", who, " the model did not analyze.")
    }
  })
}

# The caption: the marks; the intervals and what they are for (row C3);
# the participants without a score; and the groups drawn at posttest only.
.change_caption <- function(people, scores, summaries, level, show_individuals) {
  fit <- people$fit
  shown <- function(group) .change_shown_names(people, group, show_individuals)
  seen <- !is.na(scores$score)
  post <- scores$time == "Posttest"
  pretested <- people$cells$pretested[scores$cell] == 1L
  open <- any(seen & !scores$used)

  marks <- if (show_individuals) {
    c(
      "Each line joins one participant's scores.",
      if (open) {
        paste0("Filled points are in the means; open points are not: ",
               if (is.null(fit)) "pretests of participants without a posttest" else
                 "participants the model did not analyze", ".")
      },
      if (any(!seen)) "A cross in the band is a missing score.",
      if (.change_compact(people)) {
        "Under each column: the n of its mean / the group's participants."
      } else if (any(!scores$used)) {
        "Under each column: the n of its mean, of the group's participants."
      }
    )
  } else {
    .change_means_text(people, scores, summaries)
  }
  by_design <- if (show_individuals) {
    "Unpretested groups are observed at posttest only, by design."
  } else {
    "Open points: the unpretested groups, observed at posttest only, by design."
  }

  binary <- attr(summaries, "binary")
  clustered <- attr(summaries, "clustered")
  method <- if (any(binary) && !all(binary) && !clustered) {
    sprintf("Intervals: t with n %s 1 df (%s); Wilson (1927) score (%s, scored 0/1).",
            .minus("-"), tolower(names(binary)[!binary]), tolower(names(binary)[binary]))
  } else {
    .interval_method(summaries, all(binary), clustered)
  }
  intervals <- paste0(
    if (show_individuals) "Diamonds: means, with " else "Means with ",
    format(100 * level), "% confidence intervals of each mean. ",
    paste(c(
      method,
      .no_interval_text(paste(tolower(summaries$time), "of",
                              .uncapitalized(shown(summaries$group))),
                        summaries$no_interval),
      "The intervals are for each mean, not for the change.",
      if (.change_scales_differ(summaries)) {
        paste("The two occasions are on different scales, so the lines do not show an amount",
              "of change.")
      },
      .exposure_note(fit)
    ), collapse = " ")
  )

  # Who has no score. The pretested participants without a posttest are
  # those that print(fit) counts with an observed pretest and no posttest.
  n_pre <- sum(pretested & post)
  no_post <- sum(!seen & post)
  no_post_pretested <- sum(!seen & post & pretested)
  no_pre <- sum(!seen & !post)
  missing <- c(
    if (no_post) {
      paste0(no_post, " of ", sum(post), " participants ", if (no_post == 1L) "has" else "have",
             " no posttest", if (no_post_pretested) {
               paste0(", ", no_post_pretested, " of the ", n_pre, " pretested among them")
             }, ".")
    },
    if (no_pre) {
      paste0(no_pre, " of the ", n_pre, " pretested ", if (no_pre == 1L) "has" else "have",
             " no pretest, which is not imputed.")
    },
    if (!is.null(fit)) {
      analyzed <- sum(people$rows$analyzed)
      paste0("The model analyzed ", if (analyzed == nrow(people$rows)) "all " else
        paste0(analyzed, " of "), nrow(people$rows), " participants.")
    },
    .unassigned_text(people)
  )

  at_posttest <- setdiff(
    as.character(summaries$group[summaries$design == "pretested"]),
    as.character(summaries$group[summaries$time == "Pretest"])
  )
  n_at <- summaries$n[match(at_posttest, summaries$group)]
  untraced <- if (length(at_posttest)) {
    one <- length(at_posttest) == 1L
    paste0(.series_and(sprintf("%s (n = %d)", shown(at_posttest), n_at)),
           if (one) " has" else " have", " no participant with both scores, so no pretest mean.")
  }
  absent <- setdiff(.change_group_names(people), as.character(summaries$group))
  c(if (length(marks)) paste(marks, collapse = " "), intervals,
    paste(c(by_design, missing), collapse = " "),
    untraced,
    if (length(absent)) {
      paste0("No posttest in: ", .series_and(.uncapitalized(shown(absent))), ".")
    })
}

# Alternative text: every mean with its interval, and one sentence on the
# direction of change in the pretested groups (row U6).
.change_alt <- function(people, summaries, level, show_individuals) {
  number <- if (all(attr(summaries, "binary"))) .prop else .num
  digits <- .estimate_digits(summaries$mean, summaries$lo, summaries$hi)
  value <- function(x) number(x, digits)
  exposure <- .exposure_note(people$fit)
  n <- .change_group_n(summaries)
  groups <- names(n)
  shown <- stats::setNames(.change_shown_names(people, groups, show_individuals), groups)
  at <- function(g, t) summaries[summaries$group == g & summaries$time == t, , drop = FALSE]
  text <- vapply(groups, function(g) {
    parts <- vapply(levels(summaries$time), function(t) {
      s <- at(g, t)
      if (!nrow(s)) return("")
      paste(tolower(t), .estimate_text(s$mean, s$lo, s$hi, value))
    }, "")
    paste0(shown[[g]], ": ", paste(parts[nzchar(parts)], collapse = ", "), " (n = ", n[[g]], ")")
  }, "")
  change <- vapply(groups, function(g) {
    if (!nrow(at(g, "Pretest"))) return(NA_real_)
    at(g, "Posttest")$mean - at(g, "Pretest")$mean
  }, numeric(1))
  change <- .text_differences(change[!is.na(change)],
                              c(summaries$mean, summaries$lo, summaries$hi))
  pattern <- if (length(change) && .change_scales_differ(summaries)) {
    paste(" The pretest and the posttest are on different scales, as one of them is scored 0/1,",
          "so the figure does not show an amount of change.")
  } else if (length(change)) {
    paste0(" From pretest to posttest, the mean ", .series_and(sprintf(
      "%s in the %s group",
      ifelse(change == 0, "does not change",
             paste(ifelse(change > 0, "rises", "falls"), "by", .text_size(change, number))),
      .uncapitalized(shown[names(change)])
    )), ".", if (.fit_of_counts(people$fit)) {
      paste(" The posttest is a count, so this is an amount of change only if the pretest is a",
            "count of the same kind.")
    })
  }
  paste0(
    "Pretest-to-posttest change in a Solomon design: means with ", format(100 * level),
    "% confidence intervals", if (show_individuals) ", and each participant's scores", ". ",
    paste(text, collapse = "; "), ". The unpretested groups have no pretest by design.",
    pattern, if (!is.null(exposure)) paste0(" ", exposure)
  )
}
