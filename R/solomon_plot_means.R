#' Plot Solomon posttest cell means
#'
#' `r lifecycle::badge("stable")`
#' Displays the posttest mean of each of the four Solomon groups with its
#' confidence interval, with the pretested and unpretested groups side by
#' side. Intervals use the t distribution with n - 1 degrees of freedom
#' within each group. For the model-adjusted means behind the sensitization
#' contrast, see [plot_sensitization()]; for pretest-to-posttest change, see
#' [plot_solomon_change()].
#'
#' For an outcome scored 0/1 (or logical), the figure shows the proportion
#' of each group with Wilson's (1927) score interval, which stays within 0
#' and 1, as the t interval of a mean does not.
#'
#' @section Data the figure can draw:
#' Each row must be one participant's posttest score. The figure stops with
#' an error of class `solomonR_summary_data_error` when every group has a
#' single score, as in a table of group means: analyze such a table with
#' [solomon_from_summary()]. It cannot tell rows that repeat a participant
#' (long data, with one row per occasion) or participants in clusters from
#' independent participants: each row is counted as one participant, and
#' the intervals assume independent participants. Give one row per
#' participant, and for clustered data draw the figures of a fit made with
#' `robust = "CR2"`, such as [plot_sensitization()] and
#' [plot_solomon_effects()].
#'
#' @section Designs with several treatments:
#' For a Solomon N-group design, with k treatments and a control each with
#' and without a pretest (Steyn, 2009), give `treat` as a factor or character
#' vector of conditions and name the control with `control`. Each panel then
#' shows the k + 1 conditions, the control first, as with the four-group
#' design.
#'
#' @param y_post Numeric posttest scores, or a 0/1 (or logical) outcome.
#' @param treat Treatment indicator coded 0 = control and 1 = treatment; or,
#'   for a design with several treatments, a factor or character vector of
#'   conditions, with the control named by `control`.
#' @param pretested Pretest indicator coded 0 = not pretested and 1 = pretested.
#' @param conf_level Confidence level for the intervals. Default is 0.95.
#' @param control The control condition, when `treat` is a factor or
#'   character vector. With two conditions the figure is the same as with a
#'   0/1 `treat`.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @return A ggplot object. Its `data` element holds the group summaries:
#'   `n`, `mean`, `sd`, `se`, and the interval limits `lo` and `hi` (for a
#'   0/1 outcome, `mean` is the proportion and `lo` and `hi` are the Wilson
#'   limits). Its
#'   `treat` column is 0/1 for a four-group design and holds the condition
#'   for a design with several treatments.
#' @references
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' Wilson, E. B. (1927). Probable inference, the law of succession, and
#' statistical inference. *Journal of the American Statistical Association,
#' 22*(158), 209–212. https://doi.org/10.1080/01621459.1927.10502953
#'
#' @seealso [plot_solomon_change()], [plot_sensitization()]
#' @examples
#' plot_solomon_means(y_post, treat, pretested, data = solomon_example)
#'
#' # A six-group design: two treatments and a control.
#' plot_solomon_means(post_behavior, condition, pretested,
#'                    control = "Control", data = mai2020)
#' @export
plot_solomon_means <- function(y_post, treat, pretested, conf_level = 0.95,
                               control = NULL, data = NULL) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested"),
    environment(), parent.frame()
  )
  .check_conf_level(conf_level)
  cond <- .solomon_conditions(treat, control)
  ngroup <- cond$k > 1L
  treat <- if (ngroup) as.character(cond$condition) else cond$treat
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(y_post = y_post, treat = treat, pretested = pretested)
  y_post <- .figure_posttest_scores(y_post)
  # A 0/1 outcome is drawn as proportions with Wilson intervals, whose limits
  # stay within 0 and 1 (W7 of issue #198).
  binary <- all(stats::na.omit(y_post) %in% c(0, 1))
  interval <- if (binary) .wilson_interval else .t_interval

  d <- data.frame(y = y_post, treat = treat, pretested = pretested,
                  stringsAsFactors = FALSE)
  d <- d[!is.na(d$treat) & !is.na(d$pretested), ]
  if (ngroup) {
    # The control first, then the treatments, as Control and Treatment are
    # ordered in the four-group figure.
    arms <- c(cond$control, cond$treatments)
    cells <- expand.grid(treat = arms, pretested = c(1L, 0L), stringsAsFactors = FALSE)
  } else {
    cells <- expand.grid(treat = c(0L, 1L), pretested = c(1L, 0L))
  }
  agg <- do.call(rbind, lapply(seq_len(nrow(cells)), function(i) {
    v <- d$y[d$treat == cells$treat[i] & d$pretested == cells$pretested[i]]
    v <- v[!is.na(v)]
    ci <- interval(v, conf_level)
    data.frame(
      pretested = cells$pretested[i], treat = cells$treat[i], n = length(v),
      mean = ci[["mean"]], sd = if (length(v) > 1L) stats::sd(v) else NA_real_,
      se = if (length(v) > 1L) stats::sd(v) / sqrt(length(v)) else NA_real_,
      lo = ci[["lo"]], hi = ci[["hi"]],
      stringsAsFactors = FALSE
    )
  }))
  .stop_group_summaries(agg$n, "plot_solomon_means()")
  if (ngroup) {
    agg$arm <- factor(agg$treat, levels = arms)
  } else {
    agg$arm <- factor(ifelse(agg$treat == 1L, "Treatment", "Control"),
                      levels = c("Control", "Treatment"))
  }
  agg$condition <- factor(ifelse(agg$pretested == 1L, "Pretested", "Unpretested"),
                          levels = c("Pretested", "Unpretested"))

  p <- ggplot2::ggplot(agg, ggplot2::aes(x = arm, y = mean)) +
    ggplot2::geom_errorbar(ggplot2::aes(ymin = lo, ymax = hi),
                           width = 0.1, na.rm = TRUE) +
    ggplot2::geom_point(size = 3, na.rm = TRUE) +
    ggplot2::facet_wrap(~ condition, nrow = 1) +
    ggplot2::labs(
      x = NULL,
      y = if (binary) "Posttest proportion" else "Posttest mean",
      title = if (binary) "Posttest proportions" else "Posttest means",
      subtitle = if (binary) {
        sprintf("%s%% confidence intervals (Wilson score)", format(100 * conf_level))
      } else {
        sprintf("%s%% confidence intervals (t, n - 1 df)", format(100 * conf_level))
      }
    ) +
    ggplot2::theme_minimal(base_size = 12)

  if (ngroup) {
    # Long condition labels are broken at spaces, so that the labels of
    # neighbouring conditions do not overlap.
    p <- p + ggplot2::scale_x_discrete(labels = .wrap_condition_labels)
  }
  p
}

# Break condition labels longer than `width` characters at their spaces.
.wrap_condition_labels <- function(labels, width = 12L) {
  vapply(labels, function(label) {
    paste(strwrap(label, width = width + 1L), collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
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
