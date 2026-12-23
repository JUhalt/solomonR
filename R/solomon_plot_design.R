# Schematic of the Solomon four-group design (issue #25) and of the Solomon
# N-group designs with several treatments (issue #45).

.solomon_design_groups <- data.frame(
  group = 1:4,
  treat = c(1L, 0L, 1L, 0L),
  pretested = c(1L, 1L, 0L, 0L),
  label = c(
    "Group 1: pretested, treatment",
    "Group 2: pretested, control",
    "Group 3: unpretested, treatment",
    "Group 4: unpretested, control"
  )
)

# Groups of a design with the conditions `conditions` (the control first,
# then the treatments), in the order of .solomon_cells(): the pretested
# treatments, the pretested control, then the unpretested groups in the same
# order. `treat` holds the condition label.
.solomon_ngroup_design_groups <- function(conditions) {
  cells <- .solomon_cells(conditions)
  data.frame(
    group = cells$group,
    treat = cells$treat,
    pretested = cells$pretested,
    label = sprintf(
      "Group %d: %s, %s", cells$group,
      ifelse(cells$pretested == 1L, "pretested", "unpretested"), cells$treat
    ),
    stringsAsFactors = FALSE
  )
}

# Title of a Solomon design with k treatments: 2(k + 1) groups, in words
# below ten and in numerals from ten, as the rest of the package writes
# counts (row U7 of issue #198).
.solomon_design_title <- function(k) {
  sprintf("Solomon %s-group design", .count_word(2L * (k + 1L)))
}

# Conditions of the teaching schematic, from `treatments` (the number of
# treatments or their labels) and an optional label for the control. Returns
# the control first, then the treatments, or NULL for the generic four-group
# schematic.
.solomon_design_conditions <- function(treatments, control) {

  if (!is.null(control) &&
      !(is.character(control) && length(control) == 1L && !is.na(control) &&
        nzchar(control))) {
    stop("In the schematic, `control` must be one label for the control condition.",
         call. = FALSE)
  }

  if (is.numeric(treatments)) {
    if (length(treatments) != 1L || !is.finite(treatments) || treatments < 1 ||
        treatments != round(treatments)) {
      stop(
        "`treatments` must be the number of treatments (a whole number, at ",
        "least 1) or a character vector of treatment labels.",
        call. = FALSE
      )
    }
    k <- as.integer(treatments)
    if (k == 1L && is.null(control)) {
      return(NULL)
    }
    labels <- if (k == 1L) "treatment" else paste("treatment", seq_len(k))
    if (is.null(control)) control <- "control"
  } else if (is.character(treatments)) {
    if (!length(treatments) || anyNA(treatments) || any(!nzchar(treatments))) {
      stop("`treatments` must contain one nonempty label per treatment.", call. = FALSE)
    }
    labels <- treatments
    if (is.null(control)) control <- "Control"
  } else {
    stop(
      "`treatments` must be the number of treatments or a character vector ",
      "of treatment labels.",
      call. = FALSE
    )
  }

  conditions <- c(control, labels)
  if (anyDuplicated(conditions)) {
    stop(
      "Each condition needs its own label; these labels repeat: ",
      paste(dQuote(unique(conditions[duplicated(conditions)]), FALSE), collapse = ", "),
      ".",
      call. = FALSE
    )
  }
  conditions
}

# The key to the treatment marks, as "X1 = RP; X2 = GS", broken only between
# entries, by the rule that sets the other text of the package's figures:
# lines that fit a figure 7 inches wide at the size of a subtitle.
.solomon_design_key <- function(marks, labels) {
  entries <- sprintf("%s = %s", marks, labels)
  n <- length(entries)
  .fill_figure_text(paste0(entries, c(rep(";", n - 1L), "")), .figure_subtitle_size)
}

# Row labels as drawn on the axis. When a label is longer than `width`
# characters, every label is set on two lines, the condition on the second,
# so that long condition labels leave room for the schematic and the group
# sizes beside it. The rows of ten groups or more have no room for two
# lines: there `marks`, the condition each label ends with as the subtitle's
# key marks it ("X1"), takes the place of its name.
.solomon_design_row_labels <- function(labels, width = 34L, marks = NULL) {
  if (all(nchar(labels) <= width)) {
    return(labels)
  }
  if (!is.null(marks) && .solomon_design_summary_lines(length(labels)) == 1L) {
    return(paste0(sub(", .*$", ", ", labels), marks))
  }
  sub(", ", ",\n", labels, fixed = TRUE)
}

#' Schematic of a Solomon design
#'
#' `r lifecycle::badge("stable")`
#' Draws the Solomon (1949) four-group design in the notation of Campbell and
#' Stanley (1963/1966, p. 6): each row is a randomized group (R), O marks an observation
#' (pretest or posttest), and X marks the treatment. Groups 1 and 2 are
#' pretested; Groups 3 and 4 are not, by design, so their missing pretest is
#' part of the experiment rather than missing data.
#'
#' Called with no data, the function draws the generic schematic used for
#' teaching. Given data or a fitted model, it labels each group with its size
#' and posttest mean, or, for an outcome scored 0/1, with the proportion and
#' its counts, as in "proportion .70 (51/73)". Groups with no participants, or
#' with fewer than two observed posttest scores, are flagged, using the same
#' rule as [validate_solomon()]. So is a group with two observed posttest
#' scores or more of which fewer than two are in its mean, because the others
#' have no cluster ID or, for a fit, were not analyzed; the caption then gives
#' both numbers.
#'
#' @section Who is counted:
#' Each group's label gives the participants in the data and, where some of
#' them are not in the mean, how many are: "n = 35; 24 analyzed". Trial
#' reports are asked for both numbers in each group (Hopewell et al., 2025;
#' Schulz et al., 2010). For data, those in the mean have a posttest ("24
#' posttests"); for a fit, they are the participants the model analyzed, the
#' counts of [report_solomon()], and the caption gives the reasons for the
#' others. When some pretested participants have no pretest score, the number
#' who have one stands under the pretest O of each pretested group ("30 of
#' 35"). For a count model with an exposure, the means are of the counts as
#' observed, and the caption says so. Participants whose treatment or pretest
#' assignment is missing belong to no group; the caption gives their number.
#'
#' With `cluster`, or a fit made with `cluster`, the label gives the number of
#' clusters too, "6 clusters, n = 60", as reports of cluster randomized trials
#' should (Campbell et al., 2012). These are the clusters of all the
#' participants in the group, while [plot_solomon_means()] counts those with a
#' participant in the mean. R (clusters) marks a design in which each
#' cluster is in one group only. The function takes this to mean that whole
#' clusters were assigned to the groups; the data cannot show it, because
#' clusters formed after the participants were assigned, such as therapy
#' groups, look the same. When a participant has a posttest but no cluster ID,
#' and so is not in the mean, the label gives the n of the mean ("mean of 27:
#' 55.48") in place of the number of posttests. In designs with eight groups or
#' more, whose rows are low, the caption says what the notes under the
#' symbols would. With ten groups or more, whose labels have one line, "4
#' clusters, 22 of 24" gives the participants in the mean, of those in the
#' group.
#'
#' Each row of the data is counted as one participant. The function cannot
#' tell rows that repeat a participant (long data, with one row per occasion)
#' from different participants without `id`; with it, such data are refused
#' with an error of class `solomonR_long_data_error`.
#'
#' @section Layout:
#' The key and the caption are broken into lines for a figure at least 7
#' inches wide. The group sizes and means are given the width they need
#' beside the schematic, so that they are not cut off at the edge of the
#' figure, also when a theme is added to the returned plot. With up to eight
#' groups, each group's size and mean are set on two lines; with ten or
#' more, whose rows are shorter, on one.
#'
#' @section Designs with several treatments:
#' A Solomon N-group design crosses k treatments and a control with
#' pretesting, giving 2(k + 1) groups: six for two treatments and eight for
#' three (Steyn, 2009). The rows run in the order solomonR uses for these
#' designs: the pretested treatment groups, the pretested control group, then
#' the unpretested groups in the same order. With two or more treatments, X1,
#' X2, and so on mark the treatments, and the subtitle gives the key. Long
#' condition names are set on two lines; with ten groups or more, the rows
#' have the marks of the key ("Group 1: pretested, X1") in their place.
#'
#' To draw such a design, give a fit from [fit_solomon_glm()] with several
#' treatments, or data with `treat` as a factor or character vector of
#' conditions and the control named by `control`. For the teaching schematic
#' without data, give `treatments`: the number of treatments
#' (`treatments = 2`) or their labels (`treatments = c("RP", "GS")`).
#'
#' @param y_post Optional numeric posttest scores, with `treat` and
#'   `pretested`. A fit from [fit_solomon_glm()] given here is used as `fit`.
#' @param treat Treatment indicator coded 0 = control and 1 = treatment, when
#'   `y_post` is given; or, for a design with several treatments, a factor or
#'   character vector of conditions, with the control named by `control`.
#' @param pretested Pretest indicator coded 0 = unpretested and 1 = pretested,
#'   when `y_post` is given.
#' @param fit Optional fit from [fit_solomon_glm()] or [fit_solomon_ml()],
#'   used instead of `y_post`, `treat`, and `pretested`. Other results do not
#'   hold the participants and are refused with an error of class
#'   `solomonR_figure_fit_error`.
#' @param control The control condition, when `treat` is a factor or
#'   character vector. With `treatments`, an optional label for the control
#'   (default `"Control"` with treatment labels, `"control"` with a number).
#' @param treatments For the teaching schematic without data: the number of
#'   treatments, or a character vector of treatment labels. `NULL` (the
#'   default) or `1` draws the four-group design.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @param x `r lifecycle::badge("deprecated")` Use `y_post` or `fit`.
#' @param cluster Optional cluster identifiers, one for each row of the data
#'   given as `y_post`, `treat`, and `pretested`. A fit brings its own.
#' @param id Optional participant identifiers, one for each row of those
#'   data, used only to refuse data in which a participant has several rows.
#'
#' @return A ggplot object. The rows are drawn at the positions 1, 2, and so
#'   on, from the bottom, on a continuous y scale labeled with the groups.
#'   In the plot's data, `row` is a factor of the group labels whose levels
#'   run from the bottom row to the top, so `as.integer(row)` is a group's
#'   position. A layer added by group label maps `y` to that position, for
#'   example `y = match(label, levels(p$data$row))` for a plot `p`. Its
#'   alternative text, which [ggplot2::get_alt_text()] returns, gives every
#'   row in words, with its numbers.
#'
#' @references
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Campbell, M. K., Piaggio, G., Elbourne, D. R., Altman, D. G., & CONSORT
#' Group. (2012). Consort 2010 statement: Extension to cluster randomised
#' trials. *BMJ, 345*, Article e5661. https://doi.org/10.1136/bmj.e5661
#'
#' Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
#' Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
#' Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
#' Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S. N.,
#' . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
#' Updated guideline for reporting randomised trials. *BMJ, 389*, Article
#' e081124. https://doi.org/10.1136/bmj-2024-081124
#'
#' Schulz, K. F., Altman, D. G., Moher, D., & CONSORT Group. (2010). CONSORT
#' 2010 statement: Updated guidelines for reporting parallel group randomised
#' trials. *BMJ, 340*, Article c332. https://doi.org/10.1136/bmj.c332
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' @examples
#' plot_solomon_design()
#' plot_solomon_design(y_post, treat, pretested, data = solomon_example)
#'
#' # From a fit: how many participants the model analyzed.
#' fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
#'                        control = "Control", data = mai2020)
#' plot_solomon_design(fit)
#'
#' # A six-group design: two treatments and a control.
#' plot_solomon_design(treatments = 2)
#' plot_solomon_design(post_behavior, condition, pretested,
#'                     control = "Control", data = mai2020)
#'
#' @export
plot_solomon_design <- function(y_post = NULL, treat = NULL, pretested = NULL,
                                fit = NULL, control = NULL, treatments = NULL,
                                data = NULL, x = deprecated(), cluster = NULL,
                                id = NULL) {
  fun <- "plot_solomon_design()"
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "cluster", "id"),
    environment(), parent.frame()
  )
  if (lifecycle::is_present(x)) {
    new <- if (inherits(x, .participant_fits)) "fit" else "y_post"
    .renamed_arg(!is.null(y_post) || !is.null(fit), "x", new, "plot_solomon_design")
    y_post <- x
  }
  # A fit passed by position, as plot_solomon_design(fit), arrives as y_post.
  fit <- .figure_fit(y_post, fit, fun, if (is.null(treatments)) .given_args(
    c("treat", "pretested", "control", "cluster", "id", "data"), environment()
  ))
  if (!is.null(fit)) y_post <- NULL

  if (!is.null(treatments) && (!is.null(fit) || !is.null(y_post))) {
    stop(
      "`treatments` draws the schematic without data; leave it unset when ",
      "`fit` or `y_post` is given.",
      call. = FALSE
    )
  }

  # The schematic without data has no rows for them to describe.
  unused <- c(if (!is.null(cluster)) "cluster", if (!is.null(id)) "id")
  if (is.null(fit) && is.null(y_post) && length(unused)) {
    stop("`", unused[1], "` describes the rows of the data: give `y_post`, `treat`, and ",
         "`pretested` with it.", call. = FALSE)
  }

  # The control first, then the treatments, for a design drawn by condition
  # label; NULL for the four-group design coded 0/1.
  conditions <- NULL
  people <- NULL

  if (!is.null(fit)) {
    people <- .fit_participants(fit)
  } else if (!is.null(y_post)) {
    # A group with no observed posttest is drawn, and flagged, so none is
    # required here; nor is a design whose groups have one score each
    # refused, as each is flagged as sparse.
    people <- .data_participants(fun, y_post, treat, pretested, control, cluster = cluster,
                                 id = id, require_observed = FALSE, refuse_means = FALSE)
  } else if (!is.null(treatments)) {
    conditions <- .solomon_design_conditions(treatments, control)
  } else if (!is.null(control)) {
    stop(
      "`control` names the control condition of `treat`, or labels the ",
      "control in a schematic drawn with `treatments`.",
      call. = FALSE
    )
  }

  if (!is.null(people) && !people$coded) conditions <- people$conditions
  if (is.null(conditions)) {
    k <- 1L
    groups <- .solomon_design_groups
  } else {
    k <- length(conditions) - 1L
    groups <- .solomon_ngroup_design_groups(conditions)
  }

  steps <- c("Randomized", "Pretest", "Treatment", "Posttest")
  cells <- expand.grid(group = groups$group, step = steps, stringsAsFactors = FALSE)
  cells <- merge(cells, groups, by = "group")
  dash <- intToUtf8(0x2014)
  if (is.null(conditions)) {
    treatment_mark <- ifelse(cells$treat == 1L, "X", dash)
  } else {
    # Matched by condition label: the control gets no treatment, and
    # treatment j is marked Xj when there are several.
    marks <- if (k == 1L) "X" else paste0("X", seq_len(k))
    treatment_mark <- ifelse(cells$treat == conditions[1], dash,
                             marks[match(cells$treat, conditions[-1])])
  }
  cells$symbol <- ifelse(
    cells$step == "Randomized", "R",
    ifelse(cells$step == "Pretest", ifelse(cells$pretested == 1L, "O", dash),
           ifelse(cells$step == "Treatment", treatment_mark, "O"))
  )
  cells$step <- factor(cells$step, levels = steps)
  cells$row <- factor(cells$label, levels = rev(groups$label))
  n_rows <- nrow(groups)

  # The notation on the first line, and the key to the treatment marks on the
  # second, broken between entries when it is long.
  subtitle <- paste0(
    "R = random assignment; O = observation; ", dash, " = not given by design\n",
    if (k > 1L) .solomon_design_key(marks, conditions[-1]) else "X = treatment"
  )
  caption <- NULL

  cells$note <- ""
  if (!is.null(people)) {
    counts <- .solomon_cell_table(people, adjusted = FALSE)
    # The table's rows are the groups of the schematic, in its order.
    summaries <- .solomon_design_summaries(people, counts, groups, n_rows)
    cells$note <- .solomon_design_notes(people, counts, cells)
    caption <- .solomon_design_caption(people, counts, summaries, cells)
  }

  # Rows are drawn at the positions 1, 2, ..., from the bottom, on a
  # continuous scale, so that the group sizes and means can be given the
  # space of a secondary axis. (Secondary axes on discrete scales need
  # ggplot2 4.0.0.)
  row_labels <- levels(cells$row)
  if (k > 1L) {
    # Long row labels are set on two lines, so that they leave room for the
    # schematic and the group sizes beside it.
    row_labels <- .solomon_design_row_labels(
      row_labels, marks = rev(c("control", marks)[match(groups$treat, conditions)])
    )
  }
  summary_axis <- ggplot2::waiver()
  if (!is.null(people)) {
    # The group sizes and means are drawn to the right of the schematic. An
    # invisible secondary axis with the same text, at the same size, makes
    # ggplot2 set aside their width, so that they are never cut off at the
    # edge of the figure. The axis is hidden by the theme of its own guide,
    # which a theme added to the returned plot, such as theme_bw(), does not
    # replace, so the text is never drawn twice.
    summary_axis <- ggplot2::dup_axis(
      name = NULL,
      labels = summaries$text[order(as.integer(summaries$row))],
      guide = ggplot2::guide_axis(theme = ggplot2::theme(
        axis.text.y.right = ggplot2::element_text(
          colour = "transparent", size = .solomon_design_summary_size * ggplot2::.pt,
          lineheight = .solomon_design_summary_lineheight, hjust = 0,
          margin = ggplot2::margin(0, 0, 0, 0)
        ),
        axis.ticks.y.right = ggplot2::element_blank(),
        axis.ticks.length.y.right = ggplot2::unit(0, "pt"),
        axis.line.y.right = ggplot2::element_blank()
      ))
    )
  }

  p <- ggplot2::ggplot(cells, ggplot2::aes(x = step, y = as.integer(row))) +
    ggplot2::geom_tile(fill = "grey95", colour = "grey70") +
    # A symbol with a note is raised to leave room for it.
    ggplot2::geom_text(ggplot2::aes(y = as.integer(row) + ifelse(note == "", 0, 0.12),
                                    label = symbol),
                       size = if (n_rows <= 8L) 6 else 5) +
    ggplot2::scale_x_discrete(position = "top") +
    ggplot2::scale_y_continuous(breaks = seq_len(n_rows), labels = row_labels,
                                sec.axis = summary_axis) +
    ggplot2::coord_cartesian(xlim = c(0.4, 4.6), ylim = c(0.4, n_rows + 0.6),
                             expand = FALSE, clip = "off") +
    ggplot2::labs(x = NULL, y = NULL, title = .solomon_design_title(k),
                  subtitle = subtitle, caption = caption,
                  alt = .solomon_design_alt(k, groups, cells,
                                            if (!is.null(people)) summaries)) +
    ggplot2::theme_minimal(base_size = 12) +
    # The title, the key, and the caption start at the left edge of the
    # figure, where they have its whole width.
    ggplot2::theme(panel.grid = ggplot2::element_blank(),
                   plot.title.position = "plot",
                   plot.caption = ggplot2::element_text(hjust = 0),
                   plot.caption.position = "plot")

  if (any(cells$note != "")) {
    p <- p + ggplot2::geom_text(
      data = cells[cells$note != "", , drop = FALSE],
      ggplot2::aes(y = as.integer(row) - 0.31, label = note),
      size = 2.8, colour = "grey25"
    )
  }

  if (!is.null(people)) {
    p <- p +
      ggplot2::geom_text(
        data = summaries,
        ggplot2::aes(x = 4.6, y = as.integer(row), label = text, colour = status),
        hjust = 0, size = .solomon_design_summary_size,
        lineheight = .solomon_design_summary_lineheight, inherit.aes = FALSE
      ) +
      ggplot2::scale_colour_manual(values = c(ok = "grey20", sparse = "darkorange3",
                                              few = "darkorange3", empty = "firebrick"),
                                   guide = "none")
  }

  p
}

# The size and the mean of each group, beside its row (rows D1 to D3 of issue
# #198): how many participants are in the data, how many of them the mean
# comes from, and the mean, or, for a 0/1 outcome, the proportion with its
# counts. With clusters, the number of clusters comes first (Campbell et
# al., 2012). `status` flags the groups that validate_solomon() flags, as
# "empty" or "sparse" (fewer than two observed posttests), and, as "few", a
# group with two observed posttests or more of which fewer than two are in
# its mean.
.solomon_design_summaries <- function(people, counts, groups, n_rows) {
  two_lines <- .solomon_design_summary_lines(n_rows) == 2L
  binary <- .design_binary(people)
  clustered <- !is.null(people$rows$cluster)
  some <- counts$n_analyzed < counts$n
  # Data have no model, so there the participants counted are those with a
  # posttest.
  used <- paste(counts$n_analyzed, if (!is.null(people$fit)) "analyzed" else
    ifelse(counts$n_analyzed == 1L, "posttest", "posttests"))

  size <- sprintf("n = %d", counts$n)
  if (clustered && !two_lines) {
    # One line has room for the clusters and "11 of 12" analyzed.
    size <- paste0(counts$clusters, ifelse(counts$clusters == 1L, " cluster, ", " clusters, "),
                   ifelse(some, sprintf("%d of %d", counts$n_analyzed, counts$n), size))
  } else if (clustered) {
    size <- paste0(counts$clusters, ifelse(counts$clusters == 1L, " cluster, ", " clusters, "),
                   size)
  } else {
    size <- ifelse(some, paste0(size, "; ", used), size)
  }
  mean <- if (binary) {
    ifelse(counts$n_analyzed == 0L, "proportion NA", sprintf(
      "proportion %s (%d/%d)", .prop(counts$mean),
      as.integer(round(counts$mean * counts$n_analyzed)), counts$n_analyzed
    ))
  } else {
    # The count of those analyzed takes the place of "posttest" where the
    # size has no room for it. In data, a participant without a cluster ID is
    # not in the mean though they can have a posttest, so the count is then
    # that of the mean, not of the posttests.
    long <- if (clustered) two_lines & !some else two_lines | !some
    counted <- clustered & two_lines & some
    of_mean <- counted & is.null(people$fit) & any(counts$no_cluster > 0L)
    paste0(ifelse(of_mean, sprintf("mean of %d: ", counts$n_analyzed),
                  paste0(ifelse(counted, paste0(used, ", "), ""),
                         ifelse(long, "posttest mean ", "mean "))),
           # Two decimals, or more for means below 1, as in small units.
           .num(counts$mean, .text_digits(counts$mean)))
  }
  status <- ifelse(counts$n_analyzed < 2L, "few", "ok")
  status[.posttests_observed(counts) < 2L] <- "sparse"
  status[counts$n == 0L] <- "empty"
  out <- data.frame(
    row = factor(groups$label, levels = rev(groups$label)),
    n = counts$n, n_observed = counts$n_analyzed, mean = counts$mean,
    status = status, stringsAsFactors = FALSE
  )
  out$text <- ifelse(
    out$status == "empty", "n = 0 (empty group)",
    paste0(size, if (two_lines) "\n" else "; ", mean,
           ifelse(out$status == "sparse", " (sparse)",
                  ifelse(out$status == "few", " (flagged)", "")))
  )
  out
}

# The observed posttests of each group. A participant without one is counted
# under that reason, whatever else is missing (.not_analyzed_reasons).
.posttests_observed <- function(counts) counts$n - counts$no_posttest

# Notes under the symbols of the schematic: "(clusters)" under R when whole
# clusters were assigned, and the number with a pretest score under the O of
# the pretested groups when some have none (rows D1 and D2). The rows of eight
# groups or more are too low for a note, and the caption says it instead.
.solomon_design_notes <- function(people, counts, cells) {
  note <- rep("", nrow(cells))
  if (nrow(counts) > 6L) return(note)
  at <- match(cells$group, seq_len(nrow(counts)))
  if (.clusters_assigned(people)) note[cells$step == "Randomized"] <- "(clusters)"
  pretested <- cells$pretested == 1L & cells$step == "Pretest"
  if (isTRUE(any(counts$n_pretest < counts$n))) {
    note[pretested] <- sprintf("%d of %d", counts$n_pretest[at], counts$n[at])[pretested]
  }
  note
}

# Whether the posttests that the figure counts are scored 0/1.
.design_binary <- function(people) {
  y <- people$rows$y[people$rows$analyzed]
  length(y) > 0L && all(y %in% c(0, 1))
}

# Whether whole clusters can have been assigned to the groups: the clusters
# are known and none has participants in more than one group. Where one has,
# whole clusters were not assigned to the groups, though the treatment alone
# may have been assigned to clusters. The converse is taken from the data, not
# shown by them: clusters formed after assignment are nested too.
.clusters_assigned <- function(people) {
  rows <- people$rows
  if (is.null(rows$cluster)) return(FALSE)
  known <- !is.na(rows$cluster)
  any(known) && all(tapply(rows$cell[known], rows$cluster[known],
                           function(g) length(unique(g)) == 1L))
}

# The caption: the flagged groups with the rule that flags them; who the
# means leave out; and what the notes in the schematic say. NULL when there
# is nothing to say.
.solomon_design_caption <- function(people, counts, summaries, cells) {
  wrap <- function(text) .wrap_figure_text(text, .figure_caption_size)
  lines <- character()
  flagged <- as.character(summaries$row[summaries$status != "ok"])
  if (length(flagged)) {
    # The flagged groups on the first line, broken only between groups, and
    # the rule on the next.
    lines <- c(
      .fill_figure_text(
        paste0(c("Flagged: ", rep("", length(flagged) - 1L)), flagged,
               c(rep(";", length(flagged) - 1L), ".")),
        .figure_caption_size
      ),
      if (any(summaries$status %in% c("empty", "sparse"))) {
        wrap(paste("At least two observed posttest scores per group are needed to",
                   "estimate within-group variability."))
      }
    )
    few <- which(summaries$status == "few")
    if (length(few)) {
      lines <- c(lines, wrap(paste0(
        "Fewer than two of the observed posttests are in the ",
        if (.design_binary(people)) "proportion" else "mean", ": ",
        .series_and(sprintf("%d of %d in Group %d", counts$n_analyzed[few],
                            .posttests_observed(counts)[few], few)), "."
      )))
    }
  }
  left_out <- .not_analyzed_text(counts)
  if (!is.null(left_out)) {
    lines <- c(lines, wrap(paste0(
      if (!is.null(people$fit)) "Not analyzed by the model: "
      else if (.design_binary(people)) "Not in the proportions: " else "Not in the means: ",
      left_out, "."
    )))
  }
  unassigned <- .unassigned_text(people)
  if (!is.null(unassigned)) lines <- c(lines, wrap(unassigned))
  some <- which(counts$n_analyzed < counts$n)
  if (!is.null(people$rows$cluster) && length(some) &&
      .solomon_design_summary_lines(nrow(counts)) == 1L) {
    lines <- c(lines, wrap(sprintf(
      "\"%d of %d\" in a row: the participants in the %s, of those in the group.",
      counts$n_analyzed[some[1]], counts$n[some[1]],
      if (.design_binary(people)) "proportion" else "mean"
    )))
  }
  exposure <- .exposure_note(people$fit)
  if (!is.null(exposure)) lines <- c(lines, wrap(exposure))
  few <- which(counts$n_pretest < counts$n)
  if (any(cells$note != "" & cells$step == "Pretest")) {
    lines <- c(lines, wrap("Under a pretest O: the participants with a pretest score."))
  } else if (length(few)) {
    lines <- c(lines, wrap(paste0("With a pretest score: ", .series_and(sprintf(
      "%d of %d in Group %d", counts$n_pretest[few], counts$n[few], few
    )), ".")))
  }
  # Without a single cluster ID, nothing is known of the clusters.
  if (any(!is.na(people$rows$cluster))) {
    lines <- c(lines, wrap(if (.clusters_assigned(people)) {
      paste0(if (any(cells$note == "(clusters)")) "R (clusters)" else "R",
             ": each cluster is in one group only, as when whole clusters are assigned.")
    } else {
      "Clusters have participants in more than one group: whole clusters were not assigned to the groups."
    }))
  }
  if (length(lines)) paste(lines, collapse = "\n")
}

# Alternative text: each row of the schematic in words, with its numbers.
.solomon_design_alt <- function(k, groups, cells, summaries = NULL) {
  dash <- intToUtf8(0x2014)
  rows <- vapply(seq_len(nrow(groups)), function(i) {
    r <- cells[cells$group == groups$group[i], ]
    symbols <- r$symbol[order(r$step)]
    row <- paste0(groups$label[i], ": ", paste(ifelse(symbols == dash, "none", symbols),
                                               collapse = ", "))
    if (is.null(summaries)) return(row)
    paste0(row, "; ", gsub("\n", "; ", summaries$text[i], fixed = TRUE))
  }, "")
  size <- .count_word(nrow(groups))
  pattern <- if (is.null(summaries)) {
    "Half of the groups are pretested; every group has a posttest."
  } else {
    n <- summaries$n
    paste0("The groups have ", if (min(n) == max(n)) paste(n[1]) else
      paste(min(n), "to", max(n)), " participants each.")
  }
  paste0(
    "Schematic of a Solomon ", size, "-group design. Each row is a group: R is random ",
    "assignment, O an observation, and ",
    if (k > 1L) paste0("X1 ", if (k > 2L) "to" else "and", " X", k, " the treatments") else
      "X the treatment",
    ", in the order randomized, pretest, treatment, posttest. ",
    paste(rows, collapse = ". "), ". ", pattern
  )
}

# Size, in millimetres, and line height of the group sizes and means beside
# the schematic.
.solomon_design_summary_size <- 3.5
.solomon_design_summary_lineheight <- 0.9

# Lines in each group summary beside the schematic. With up to eight groups,
# the size and the mean are set on two lines, "n = 30" over "posttest mean
# 56.23", so that the text is narrow and the schematic keeps room for its
# column headings. With ten or more groups, the rows of a figure of the
# usual height are too short for two lines, and each summary takes one,
# "n = 30; posttest mean 56.23".
.solomon_design_summary_lines <- function(n_rows) {
  if (n_rows <= 8L) 2L else 1L
}
