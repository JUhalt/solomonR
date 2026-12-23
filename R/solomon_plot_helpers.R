# What the figures of the data share (issue #198, the figures record):
#
# - the participants of the data or of a fit, with the reason each one left
#   out of the analysis was left out, and the cell table made from them (row
#   U1);
# - the colours and the shapes of the conditions (U2);
# - the interval of a group's mean (N4, U5);
# - text: true minus signs, condition labels, and alternative text (N5, U6,
#   U7).
#
# plot_solomon_means(), plot_solomon_change(), plot_solomon_design(), and
# plot_solomon() use them. Before, each counted its participants with code
# of its own, and the counts and means of one data set differed from figure
# to figure and from report_solomon() (finding G3 of the record).


# ---- Participants --------------------------------------------------------------

# Why a participant in the data was not analyzed. Each is counted once,
# under the first reason that applies, in this order: the outcome comes
# first because no analysis can use a participant without it, whatever else
# is missing (the order is a judgment of the record). All but the exposure
# are the record's. The exposure of a count model is the only other variable
# whose missing value keeps a participant out of the model; with it, the
# analyzed and those not analyzed always add up to the participants in the
# data. It comes before the covariate because the warnings, the print, and
# the report of a fit count a participant who lacks both with the missing
# exposures (issue #206).
.not_analyzed_reasons <- c(
  posttest = "without a posttest",
  pretest = "pretested without a pretest",
  exposure = "without an exposure",
  covariate = "without a covariate",
  cluster = "without a cluster ID"
)

# The groups of a design, one row each, in the order of the design
# statement of report_solomon() (.cell_counts()): the pretested treatments,
# the pretested control, then the unpretested groups in the same order.
# `conditions` holds the names of the conditions, the control first.
# `coded` is TRUE for a four-group design, whose `treat` is 0/1. `group` is
# the report's name for the group: "pretested treatment" in a four-group
# design, whatever its conditions are called (decided on issue #193), and
# "pretested RP" with several treatments.
.figure_cells <- function(conditions, coded) {
  cells <- if (coded) .solomon_cells() else .solomon_cells(conditions)
  condition <- if (coded) conditions[cells$treat + 1L] else cells$treat
  data.frame(
    group = paste(ifelse(cells$pretested == 1L, "pretested", "unpretested"),
                  if (coded) c("control", "treatment")[cells$treat + 1L] else cells$treat),
    condition = condition,
    treat = cells$treat,
    pretested = cells$pretested,
    stringsAsFactors = FALSE
  )
}

# The participants that a figure draws or counts: one row for each row of
# the data, with
#   cell       the row of `cells` it belongs to, NA without an assignment
#   y, y_pre   the posttest and the pretest, NA where missing; the pretest
#              of an unpretested participant is NA, whatever was recorded
#   cluster    the cluster ID, as character, or NULL
#   analyzed   whether the analysis used the participant
#   reason     why not, one of names(.not_analyzed_reasons), NA if analyzed
# and, beside the rows, the design. A row whose treatment or pretest
# assignment is missing belongs to no group and is in no count; `unassigned`
# is the number of them, for the caption. For data there is no model, so a
# participant is analyzed when the mean of the posttests can use them: they
# have a posttest and, with `cluster`, a cluster ID.
.solomon_participants <- function(cond, pretested, y, y_pre = NULL, cluster = NULL) {
  coded <- cond$k == 1L
  conditions <- if (is.null(cond$control)) c("Control", "Treatment") else
    c(cond$control, cond$treatments)
  treat <- if (coded) cond$treat else as.character(cond$condition)
  .new_participants(
    conditions, coded, treat, pretested, y, y_pre, cluster,
    no_cluster = if (!is.null(cluster)) {
      .missing_cluster_ids(cluster) | .empty_cluster_ids(cluster)
    }
  )
}

# `used` is NULL for data. `model` gives, for a fit, the rows that lack a
# pretest the model needs, an exposure, a covariate, or a cluster ID.
.new_participants <- function(conditions, coded, treat, pretested, y, y_pre, cluster,
                              used = NULL, no_pretest = NULL, no_exposure = NULL,
                              no_covariate = NULL, no_cluster = NULL, fit = NULL) {
  cells <- .figure_cells(conditions, coded)
  in_cell <- match(paste(treat, pretested), paste(cells$treat, cells$pretested))
  in_cell[is.na(treat) | is.na(pretested)] <- NA_integer_
  n <- length(y)
  none <- rep(FALSE, n)
  given <- function(x) if (is.null(x)) none else x %in% TRUE

  lacks <- list(posttest = is.na(y), pretest = given(no_pretest),
                exposure = given(no_exposure), covariate = given(no_covariate),
                cluster = given(no_cluster))
  analyzed <- if (is.null(used)) !Reduce(`|`, lacks) else used
  reason <- rep(NA_character_, n)
  for (r in rev(names(lacks))) reason[!analyzed & lacks[[r]]] <- r
  analyzed <- analyzed & !is.na(in_cell)

  rows <- data.frame(cell = in_cell, analyzed = analyzed, stringsAsFactors = FALSE)
  rows$reason <- factor(reason, levels = names(.not_analyzed_reasons))
  rows$y <- y
  if (!is.null(y_pre)) {
    y_pre[!pretested %in% 1L] <- NA
    rows$y_pre <- y_pre
  }
  if (!is.null(cluster)) {
    cluster <- as.character(cluster)
    cluster[given(no_cluster)] <- NA_character_
    rows$cluster <- cluster
  }
  structure(
    list(rows = rows[!is.na(in_cell), , drop = FALSE], cells = cells,
         conditions = conditions, coded = coded, fit = fit,
         unassigned = sum(is.na(in_cell))),
    class = "solomon_participants"
  )
}

# The participants of a fit that holds them: fit_solomon_glm(), with one
# treatment or several, and fit_solomon_ml().
.fit_participants <- function(fit) {
  d <- fit$data
  if (inherits(fit, "solomon_ml")) {
    # fit_solomon_ml() takes complete data, so every row is analyzed.
    return(.new_participants(c("Control", "Treatment"), TRUE, d$treat, d$pretested,
                             d$y_post, d$y_pre, NULL, used = rep(TRUE, nrow(d)), fit = fit))
  }

  ngroup <- inherits(fit, "solomon_ngroup")
  used <- .glm_rows_used(fit)
  y <- d$y
  if (is.factor(y)) y <- as.integer(y != levels(y)[1])
  if (is.logical(y)) y <- as.integer(y)

  # The pretest on its own scale: the fit holds it centered, 0 where the
  # indicator marks a missing one (issue #142).
  y_pre <- NULL
  no_pretest <- NULL
  if (.fit_has_pretest(fit)) {
    y_pre <- d$pre_obs + fit$pretest_mean
    kept <- .kept_rows(fit)
    if (!is.null(kept)) y_pre[kept] <- NA
    if (!identical(fit$missing_pretest, "indicator")) {
      no_pretest <- d$pretested == 1L & is.na(d$pre_obs)
    }
  }
  covariates <- setdiff(names(d), c(.design_names(fit), "condition",
                                    if (ngroup) fit$conditions$term))
  .new_participants(
    .fit_conditions(fit), !ngroup, if (ngroup) as.character(d$condition) else d$treat,
    d$pretested, y, y_pre, fit$cluster, used = used, no_pretest = no_pretest,
    no_exposure = if (!is.null(d$log_exposure)) is.na(d$log_exposure),
    no_covariate = if (length(covariates)) !stats::complete.cases(d[covariates]),
    no_cluster = if (!is.null(fit$cluster)) {
      .missing_cluster_ids(fit$cluster) | .empty_cluster_ids(fit$cluster)
    },
    fit = fit
  )
}

# Whether a fit of fit_solomon_glm() holds a pretest on a scale that can be
# drawn.
.fit_has_pretest <- function(fit) {
  "pre_obs" %in% names(fit$data) && is.finite(.null_na(fit$pretest_mean))
}

# The names of a fit's conditions, the control first. A four-group fit has
# them in `condition_names` when `control` named them. One made by an earlier
# version has them only in its attrition table, which a fit without a pretest
# does not have.
.fit_conditions <- function(fit) {
  if (inherits(fit, "solomon_ngroup")) return(fit$conditions$condition)
  if (!is.null(fit$condition_names)) return(fit$condition_names)
  a <- fit$pretest_sensitivity$attrition
  named <- unique(as.character(a$condition))
  if (length(named) == 2L && !identical(named, c("control", "treatment"))) {
    return(named)
  }
  c("Control", "Treatment")
}

# One sentence for a fit with an exposure, whose observed means are of counts
# taken over different exposures, or NULL.
.exposure_note <- function(fit) {
  if (is.null(fit) || !"log_exposure" %in% names(fit$data)) return(NULL)
  paste("The means are of the observed counts and leave out the exposure;",
        "the model compares rates per unit of exposure.")
}


# ---- The cell table (row U1) ---------------------------------------------------

# One row for each group, in the order of the design statement of
# report_solomon():
#   group, condition, treat, pretested
#   n            participants in the data
#   n_pretest    those with a pretest score (NA for the unpretested groups,
#                whose pretest is absent by design, and without a pretest)
#   n_analyzed   those analyzed; report_solomon() gives the same counts
#   clusters     clusters among the participants in the data
#   mean         observed mean posttest of those analyzed
#   adjusted     the adjusted mean plot_sensitization() draws, on the scale
#                of the link (attribute "adjusted_scale")
#   no_posttest, no_pretest, no_exposure, no_covariate, no_cluster
#                those not analyzed, by the first reason that applies
#
# `x` is a fit or what .solomon_participants() returns. The results that
# hold counts but not the participants (fits from summary statistics, of
# fit_solomon_classic(), fit_solomon_mmrm(), and the other analyses that
# report_solomon() counts) fill what they hold; the rest is NA. Any other
# object gives NULL.
.solomon_cell_table <- function(x, adjusted = TRUE) {
  people <- if (inherits(x, "solomon_participants")) {
    x
  } else if (inherits(x, .participant_fits)) {
    .fit_participants(x)
  }
  if (is.null(people)) return(.counted_cells(x))

  rows <- people$rows
  cells <- people$cells
  per_cell <- function(f, type) {
    vapply(seq_len(nrow(cells)), function(i) f(rows[rows$cell == i, , drop = FALSE]), type)
  }
  out <- cells
  out$n <- per_cell(nrow, integer(1))
  out$n_pretest <- if (is.null(rows$y_pre)) NA_integer_ else
    ifelse(cells$pretested == 1L, per_cell(function(r) sum(!is.na(r$y_pre)), integer(1)),
           NA_integer_)
  out$n_analyzed <- per_cell(function(r) sum(r$analyzed), integer(1))
  out$clusters <- if (is.null(rows$cluster)) NA_integer_ else
    per_cell(function(r) length(unique(stats::na.omit(r$cluster))), integer(1))
  out$mean <- per_cell(function(r) {
    if (any(r$analyzed)) as.numeric(mean(r$y[r$analyzed])) else NA_real_
  }, numeric(1))
  out$adjusted <- NA_real_
  if (adjusted && !is.null(people$fit)) {
    cell_means <- .adjusted_cells(people$fit)
    at <- match(paste(cells$treat, cells$pretested),
                paste(cell_means$treat, cell_means$pretested))
    out$adjusted <- cell_means$estimate[at]
    attr(out, "adjusted_scale") <- cell_means$scale[1]
  }
  for (r in names(.not_analyzed_reasons)) {
    out[[paste0("no_", r)]] <- per_cell(function(d) sum(d$reason %in% r), integer(1))
  }
  out
}

# The fits that hold their participants.
.participant_fits <- c("solomon_glm", "solomon_ngroup", "solomon_ml")

# The adjusted means that plot_sensitization() draws, one row per cell.
.adjusted_cells <- function(fit) {
  if (inherits(fit, "solomon_ml")) {
    adjusted <- .sensitization_cells(fit)$adjusted
    link <- "identity"
  } else {
    design <- if (inherits(fit, "solomon_ngroup")) {
      .ngroup_cell_means_design(fit)
    } else {
      .glm_cell_means_design(fit)
    }
    adjusted <- cbind(design$cells, .glm_linear_combination(fit, design$L))
    link <- stats::family(fit$model)$link
  }
  data.frame(treat = adjusted$treat, pretested = adjusted$pretested,
             estimate = adjusted$estimate, scale = link, stringsAsFactors = FALSE)
}

# The cell table of a result that holds counts but not its participants.
.counted_cells <- function(x) {
  known <- .counted_n(x)
  if (is.null(known)) return(NULL)
  conditions <- if (is.null(known$conditions)) c("Control", "Treatment") else known$conditions
  out <- .figure_cells(conditions, coded = is.null(known$conditions))
  if (length(known$n_analyzed) != nrow(out)) return(NULL)
  as_count <- function(v) if (is.null(v)) NA_integer_ else as.integer(v)
  out$n <- as_count(known$n)
  out$n_pretest <- NA_integer_
  out$n_analyzed <- as_count(known$n_analyzed)
  out$clusters <- NA_integer_
  out$mean <- if (is.null(known$mean)) NA_real_ else known$mean
  out$adjusted <- NA_real_
  for (r in names(.not_analyzed_reasons)) {
    out[[paste0("no_", r)]] <- as_count(known[[paste0("no_", r)]])
  }
  out
}

# What such a result holds: `n_analyzed` for each group, in the order of
# .figure_cells(), and `n`, `mean`, and `no_posttest` where it has them.
# `conditions` is given for a design with several treatments.
.counted_n <- function(x) {
  rows <- function(d) .cell_counts(d$treat, d$pretested)
  whole <- function(d, excluded) if (isTRUE(excluded == 0)) rows(d)

  if (inherits(x, "solomon_summary_fit")) {
    return(list(n = x$cells$n, n_analyzed = x$cells$n, mean = x$cells$mean))
  }
  if (inherits(x, "solomon_summary_ngroup")) {
    control <- x$conditions$role == "control"
    return(list(n = x$cells$n, n_analyzed = x$cells$n, mean = x$cells$mean,
                conditions = c(x$conditions$condition[control],
                               x$conditions$condition[!control])))
  }
  if (inherits(x, "solomon_classic")) {
    # The participants of Test A, with a posttest.
    frame <- x$tests$A$model$model
    return(list(n_analyzed = rows(frame)))
  }
  if (inherits(x, c("solomon_mi", "solomon_tipping"))) {
    # A missing posttest is imputed, so its participant is analyzed. The
    # result counts the participants left out, but not by group.
    return(list(n = whole(x$data, x$excluded), n_analyzed = rows(x$data)))
  }
  if (inherits(x, "solomon_mmrm")) {
    # A participant with a posttest at any occasion is analyzed
    # (?fit_solomon_mmrm); one with none is not. A fit made before the
    # column `analyzed` was added does not say who has none.
    used <- if (is.null(x$data$analyzed)) rep(TRUE, nrow(x$data)) else x$data$analyzed
    n <- rows(x$data)
    n_analyzed <- rows(x$data[used, , drop = FALSE])
    return(list(n = whole(x$data, x$excluded), n_analyzed = n_analyzed,
                no_posttest = n - n_analyzed))
  }
  if (inherits(x, "solomon_fisher")) {
    t <- x$tests
    return(list(n_analyzed = c(t$n_treatment[1], t$n_control[1],
                               t$n_treatment[2], t$n_control[2])))
  }
  if (inherits(x, "solomon_1949") && identical(x$design, "four-group") &&
      !anyNA(x$groups$n)) {
    return(list(n_analyzed = x$groups$n, mean = x$groups$post_mean))
  }
  if (inherits(x, "solomon_steyn")) {
    s <- x$n
    control <- s$condition[s$pretested == 1L][sum(s$pretested == 1L)]
    treatments <- setdiff(s$condition, control)
    return(list(n = s$n, n_analyzed = s$n_post, no_posttest = s$n - s$n_post,
                conditions = if (length(treatments) > 1L) c(control, treatments)))
  }
  if (inherits(x, "solomon_sem_latent") && inherits(x$fit, "lavaan")) {
    return(list(n_analyzed = .sem_group_sizes(x$fit)))
  }
  if (inherits(x, "solomon_invariance") && inherits(x$fits$configural, "lavaan")) {
    return(list(n_analyzed = .sem_group_sizes(x$fits$configural)))
  }
  NULL
}

# The participants not analyzed, in words: "78 without a posttest and 2
# without a covariate", or NULL when all were, for a caption.
.not_analyzed_text <- function(cells) {
  counts <- vapply(names(.not_analyzed_reasons),
                   function(r) sum(cells[[paste0("no_", r)]]), numeric(1))
  counts <- counts[!is.na(counts) & counts > 0]
  if (!length(counts)) return(NULL)
  .series_and(sprintf("%d %s", as.integer(counts), .not_analyzed_reasons[names(counts)]))
}

# The rows in no group, in one sentence for a caption, or NULL when there are
# none. validate_solomon() and check_solomon_missing() count them too.
.unassigned_text <- function(people) {
  n <- people$unassigned
  if (!n) return(NULL)
  sprintf("Not counted: %d %s with a missing treatment or pretest assignment.", n,
          if (n == 1L) "participant" else "participants")
}


# ---- What a figure is given ----------------------------------------------------

# The names, of the arguments `args` of a figure whose frame is `frame`, that
# were given. NULL is the default of each, so an argument that is NULL was
# not given: a wrapper can pass its own NULL defaults on. Nor was one that a
# wrapper passes on without having received it. An expression that fails,
# such as the name of a column without `data`, was given.
.given_args <- function(args, frame) {
  given <- vapply(args, function(a) {
    if (eval(call("missing", as.name(a)), frame)) return(FALSE)
    tryCatch(!is.null(get(a, envir = frame, inherits = FALSE)), error = function(e) TRUE)
  }, NA)
  args[given]
}

# The fit a figure is given, as `fit` or by position as its first argument,
# or NULL for data. `taken` names the other arguments that were given
# (.given_args()) and that a fit already holds; it is evaluated only when
# there is a fit. An object of another class given by position, such as an
# lm() fit, is refused as one given as `fit` is.
.figure_fit <- function(y_post, fit, fun, taken = character()) {
  is_result <- function(x) {
    is.object(x) && !is.data.frame(x) && (is.list(x) || (isS4(x) && !is.numeric(x)))
  }
  if (is_result(y_post)) {
    if (!is.null(fit)) stop("Supply the fit once, as `fit`.", call. = FALSE)
    fit <- y_post
  } else if (!is.null(fit) && !is.null(y_post)) {
    stop("Give `fit` or the data, not both.", call. = FALSE)
  }
  if (is.null(fit)) return(NULL)
  if (!inherits(fit, .participant_fits)) .stop_figure_fit(fit, fun)
  if (length(taken)) {
    holds <- c(control = "names the control", cluster = "holds the clusters",
               id = "holds one row for each participant",
               data = "holds the data",
               treat = "holds the groups", pretested = "holds the groups",
               y_pre = "holds the pretest")
    stop("The fit already ", holds[[taken[1]]], "; leave `", taken[1], "` unset.",
         call. = FALSE)
  }
  fit
}

# The participants of data given to a figure, checked: `treat` and
# `pretested` as fit_solomon_glm() takes them, one row per participant
# (`id`), numeric scores, and not a table of group means.
.data_participants <- function(fun, y_post, treat, pretested, control = NULL,
                               y_pre = NULL, cluster = NULL, id = NULL,
                               require_observed = TRUE, refuse_means = TRUE) {
  if (is.null(y_post)) {
    stop("Give the data (`y_post`, `treat`, and `pretested`) or a `fit`.", call. = FALSE)
  }
  if (is.null(treat) || is.null(pretested)) {
    stop("When `y_post` is given, `treat` and `pretested` are required.", call. = FALSE)
  }
  cond <- .solomon_conditions(treat, control)
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(y_post = y_post, treat = treat, pretested = pretested,
                         y_pre = y_pre, cluster = cluster, id = id)
  .stop_repeated_ids(id, fun)
  y_post <- .figure_posttest_scores(y_post, require_observed)
  people <- .solomon_participants(cond, pretested, y_post, y_pre, cluster)
  if (refuse_means) {
    scores <- people$rows$cell[!is.na(people$rows$y)]
    .stop_group_summaries(tabulate(scores, nrow(people$cells)), fun)
  }
  people
}

# Whether the clusters of the participants analyzed are known, so that their
# intervals can take them into account.
.has_clusters <- function(rows) {
  !is.null(rows$cluster) && !anyNA(rows$cluster[rows$analyzed])
}

# Stops when a group has no participant to draw (row N4): an empty place in
# the figure says nothing of why it is empty. The message gives the reason of
# each such group: no participants, no posttest, or the count of each reason,
# as for a group whose cluster IDs are missing though its posttests are not.
.stop_empty_groups <- function(people, cells, fun) {
  empty <- which(cells$n_analyzed == 0L)
  if (!length(empty)) return(invisible(NULL))
  why <- vapply(empty, function(i) {
    if (cells$n[i] == 0L) "no participants" else
      if (cells$no_posttest[i] == cells$n[i]) "no posttest" else .not_analyzed_text(cells[i, ])
  }, "")
  needs <- if (!is.null(people$fit)) "participants the model analyzed" else
    paste0("participants with a posttest", if (!is.null(people$rows$cluster)) " and a cluster ID")
  stop(structure(
    class = c("solomonR_empty_group_error", "error", "condition"),
    list(
      message = paste0(
        "`", fun, "` needs ", needs, " in every group. Without: ",
        paste(sprintf("%s (%s)", cells$group[empty], why), collapse = "; "),
        ". plot_solomon_design() draws such a design and flags these groups."
      ),
      call = NULL
    )
  ))
}

# TRUE or FALSE, or an error.
.check_flag <- function(x, name) {
  if (!is.logical(x) || length(x) != 1L || is.na(x)) {
    stop("`", name, "` must be TRUE or FALSE.", call. = FALSE)
  }
  invisible(x)
}

# Stops for a result whose participants a figure cannot draw, with the
# reason for its class.
.stop_figure_fit <- function(fit, fun) {
  takes <- paste0("`", fun, "` takes a fit from fit_solomon_glm() or fit_solomon_ml()")
  why <- if (inherits(fit, c("solomon_summary_fit", "solomon_summary_ngroup"))) {
    paste0("A fit from solomon_from_summary() holds the groups' sizes, means, and ",
           "standard deviations, not the participants' scores.")
  } else if (inherits(fit, "solomon_mmrm")) {
    paste0("A fit from fit_solomon_mmrm() has several posttests for each participant ",
           "and does not keep them. For one occasion, give that occasion's data.")
  } else {
    paste0("It cannot draw an object of class \"", class(fit)[1], "\".")
  }
  stop(structure(
    class = c("solomonR_figure_fit_error", "error", "condition"),
    list(message = paste0(takes, ", or data with one row per participant. ", why),
         call = NULL)
  ))
}

# Stops for long data, with several rows for a participant: each would be
# drawn and counted as a participant (W7, C5, and D3 of the record). Only an
# identifier shows it, so nothing is checked without `id`: rows that repeat a
# participant cannot be told from the rows of two participants with the same
# scores.
.stop_repeated_ids <- function(id, fun) {
  if (is.null(id)) return(invisible(NULL))
  if (!is.atomic(id)) stop("`id` must hold one identifier for each row.", call. = FALSE)
  if (anyNA(id)) {
    stop("`id` is missing for ", sum(is.na(id)), " row(s), so participants with ",
         "several rows cannot be ruled out.", call. = FALSE)
  }
  repeated <- unique(id[duplicated(id)])
  if (!length(repeated)) return(invisible(NULL))
  stop(structure(
    class = c("solomonR_long_data_error", "error", "condition"),
    list(
      message = paste0(
        length(repeated), " participant(s) have more than one row (`id` ",
        paste(utils::head(format(repeated, trim = TRUE), 3L), collapse = ", "),
        if (length(repeated) > 3L) ", ..." else "", "). `", fun,
        "` takes one row per participant and would count each row as a ",
        "participant. Draw one occasion at a time, and analyze repeated ",
        "posttests with fit_solomon_mmrm()."
      ),
      call = NULL
    )
  ))
}

# The name of the outcome, from the expression given as `y_post`, for the
# axis of a figure (row N5): the bare name of a variable or a column, the
# string that names a column, or the last name of `d$score` and
# `d[["score"]]`. NULL for any other expression, and for the names that say
# no more than "posttest": the arguments' own. In the call of a fit
# (`columns = TRUE`) every string named a column, or the fit would have
# stopped.
.outcome_name <- function(expr, data = NULL, columns = FALSE) {
  name <- if (is.symbol(expr)) {
    as.character(expr)
  } else if (is.character(expr) && length(expr) == 1L && (columns || expr %in% names(data))) {
    expr
  } else if (is.call(expr) && length(expr) == 3L &&
             as.character(expr[[1]])[1] %in% c("$", "[[") &&
             (is.symbol(expr[[3]]) || is.character(expr[[3]]))) {
    if (identical(as.character(expr[[1]]), "[[") && is.symbol(expr[[3]])) NULL else
      as.character(expr[[3]])
  }
  if (is.null(name) || !nzchar(name) || name %in% c("y_post", "y")) NULL else name
}


# ---- Intervals (rows N4 and U5) ------------------------------------------------

# The mean of the scores `v` of one group, with its interval: `n`, `mean`,
# `sd`, `se`, `df`, `clusters`, `lo`, and `hi`; and `no_interval`, the reason
# a group has none (.no_interval()), or NA.
# - Scores 0/1: Wilson's (1927) interval (.wilson_interval()).
# - Other scores: the t interval with n - 1 degrees of freedom.
# - With `cluster`, the cluster-robust interval of .cr2_interval().
# `v` and `cluster` have no missing values.
.group_interval <- function(v, level, binary = FALSE, cluster = NULL) {
  n <- length(v)
  sd <- if (n > 1L) stats::sd(v) else NA_real_
  out <- data.frame(
    n = n, mean = if (n) mean(v) else NA_real_, sd = sd,
    se = if (n > 1L && is.null(cluster)) sd / sqrt(n) else NA_real_, df = NA_real_,
    clusters = if (is.null(cluster)) NA_integer_ else length(unique(cluster)),
    lo = NA_real_, hi = NA_real_, no_interval = .no_interval(v, binary, cluster),
    stringsAsFactors = FALSE
  )
  if (!n || !is.na(out$no_interval)) return(out)
  if (!is.null(cluster)) {
    out[c("se", "df", "lo", "hi")] <- .cr2_interval(v, cluster, level, binary)
    return(out)
  }
  ci <- if (binary) .wilson_interval(v, level) else .t_interval(v, level)
  if (!binary) out$df <- n - 1
  out$lo <- ci[["lo"]]
  out$hi <- ci[["hi"]]
  out
}

# Why the mean of the scores `v` has no interval, or NA when it has one.
#
# A t interval needs two participants, and a cluster-robust one two clusters.
# When the estimated standard error is 0, either would have a width of 0 and
# show certainty that the scores do not give. That happens by chance: with a
# 0/1 outcome and a proportion of .5, two clusters of 10 have equal counts in
# 18% of samples (sum(dbinom(0:10, 10, .5)^2)). stats::t.test() stops for
# such scores ("data are essentially constant").
#
# The standard error of the t interval is 0 when the scores are all alike.
# The CR2 variance of a mean is the sum over the clusters of (a_j e_j)^2 /
# n^2, where e_j is the sum of the residuals of cluster j and a_j > 0 its
# adjustment. It is 0 when every e_j is 0: when the means of the clusters
# are all equal, whatever the scores within them (derivation). Rounding
# leaves a standard error near 1e-17 in place of that 0, so the means are
# compared with a tolerance: 1e-8 of the standard deviation, and no less
# than the rounding error of the scores themselves.
#
# Wilson's interval has a width above 0 for every n and count.
.no_interval <- function(v, binary = FALSE, cluster = NULL) {
  if (!length(v) || (binary && is.null(cluster))) return(NA_character_)
  if (length(v) == 1L) return("one participant")
  if (!is.null(cluster) && length(unique(cluster)) < 2L) return("one cluster")
  equal <- function(x) {
    isTRUE(max(abs(x - mean(v))) <= max(1e-8 * stats::sd(v), 1e-13 * max(abs(v))))
  }
  if (equal(v)) return("scores all alike")
  if (!is.null(cluster) && equal(tapply(v, as.character(cluster), mean))) {
    return("cluster means all equal")
  }
  NA_character_
}

# The groups `group` drawn without an interval, with the reasons `why` of
# .no_interval(), for a caption.
.no_interval_text <- function(group, why) {
  none <- !is.na(why)
  if (!any(none)) return(NULL)
  paste0("No interval: ", .some_of(sprintf("%s (%s)", group[none], why[none])), ".")
}

# The interval of one group's mean when its participants come in clusters:
# the CR2 standard error of the intercept of a model with nothing else, and
# the t distribution with Satterthwaite degrees of freedom (Pustejovsky &
# Tipton, 2018), as clubSandwich computes them and fit_solomon_glm(robust =
# "CR2") uses them. Participants of one cluster are alike, so an interval
# that takes them as independent is too narrow.
#
# For 0/1 scores the limits are set on the logit scale, so that they stay
# within 0 and 1, as Wilson's do: logit(p) plus and minus t times SE / (p (1
# - p)). That is the CR2 interval of a logistic model with an intercept
# alone. Its weights are one constant, p (1 - p), so its CR2 variance is
# that of p divided by p^2 (1 - p)^2, on the same degrees of freedom
# (derivation; checked in test-cell-table.R).
#
# Called only for a group that .no_interval() gives no reason against.
.cr2_interval <- function(v, cluster, level, binary = FALSE) {
  model <- stats::lm(v ~ 1)
  test <- as.data.frame(clubSandwich::coef_test(
    model, vcov = "CR2", cluster = as.character(cluster), test = "Satterthwaite"
  ))
  se <- test$SE
  df <- test$df_Satt
  m <- mean(v)
  crit <- stats::qt(1 - (1 - level) / 2, df)
  limits <- if (binary) {
    stats::plogis(stats::qlogis(m) + c(-1, 1) * crit * se / (m * (1 - m)))
  } else {
    m + c(-1, 1) * crit * se
  }
  list(se = se, df = df, lo = limits[1], hi = limits[2])
}

# How the intervals of the rows `s` of .group_interval() were made, for a
# caption: one sentence for t, Wilson, and CR2 intervals.
.interval_method <- function(s, binary, clustered) {
  if (clustered) {
    df <- s$df[!is.na(s$df)]
    if (!length(df)) return(NULL)
    text <- .num(range(df), 1L)
    return(paste0(
      "Intervals: cluster-robust (CR2), t with Satterthwaite df (",
      if (text[1] == text[2]) text[1] else
        sprintf("%s to %s by group", text[1], text[2]), ")."
    ))
  }
  if (binary) return("Intervals: Wilson (1927) score, for a proportion.")
  paste0("Intervals: t with n ", .minus("-"), " 1 df in each group.")
}


# ---- Colours, shapes, and places of the participants (row U2) ------------------

# The Okabe-Ito colours (Okabe & Ito, 2008), which readers with colour
# vision deficiencies can tell apart, in the record's order: the blue for
# the control, then vermillion, bluish green, and the others. They are
# written out because grDevices::palette.colors() returns them without
# names in R 4.6. `conditions` holds the conditions in order, the control
# first; the colours are named by them, so that a condition keeps its colour
# whichever groups are drawn. A ninth condition starts the colours again
# with another shape. Colour is never the only sign of a condition (WCAG 2.2,
# success criterion 1.4.1): each condition has a shape of its own too.
.solomon_palette <- function(conditions) {
  colours <- c("#0072B2", "#D55E00", "#009E73", "#CC79A7", "#E69F00", "#56B4E9",
               "#F0E442", "#000000")
  stats::setNames(rep_len(colours, length(conditions)), conditions)
}

# The shapes, named by the conditions in the same way: a circle for the
# control, then a triangle, a square, a diamond, and a triangle on its
# point. They are R's shapes with an outline and a fill, so that a
# participant who was not analyzed can be drawn open in the same shape;
# there are five of them, so a sixth condition starts them again with
# another colour, and no two of 40 conditions share both.
.solomon_shapes <- function(conditions) {
  stats::setNames(rep_len(c(21L, 24L, 22L, 23L, 25L), length(conditions)), conditions)
}

# The points of the rows `filled`, filled with their own colour, and, above
# them, those of the rows `open`, white inside. The fill is taken from the
# colour after the scales, so a colour scale added to the plot changes both,
# and an open point stays open whatever the conditions are called. `mapping`
# has the colour and the shape, or inherits them. The keys of a legend are
# those of the filled points.
.point_layers <- function(filled, open, mapping, ...) {
  own <- mapping
  own$fill <- ggplot2::aes(fill = ggplot2::after_scale(colour))$fill
  list(
    ggplot2::geom_point(data = filled, own, ...),
    if (nrow(open)) {
      ggplot2::geom_point(data = open, mapping, ..., fill = "white", show.legend = FALSE)
    }
  )
}

# Offsets that spread points of the scores `y` over plus and minus `width`,
# so that equal scores do not cover each other. The offsets come from the
# golden-ratio sequence over the ranks of the scores: neighbours in rank lie
# far apart, and no random number is drawn, so a figure is the same each
# time and .Random.seed is left alone.
.spread <- function(y, width) {
  if (!length(y)) return(numeric(0))
  r <- rank(y, ties.method = "first", na.last = "keep")
  2 * width * ((r * 0.6180339887) %% 1 - 0.5)
}

# Size and opacity of the participants' points for the largest group of `n`:
# smaller and lighter where there are many, so that a dense group shows its
# shape instead of a filled block (judgment; the record sets an opacity of
# .7).
.point_look <- function(n) {
  if (n <= 60) list(size = 1.5, alpha = 0.7, stroke = 0.35)
  else if (n <= 200) list(size = 1.2, alpha = 0.55, stroke = 0.3)
  else list(size = 0.9, alpha = 0.4, stroke = 0.25)
}


# ---- Text (rows N5, U3, U6, and U7) --------------------------------------------

# A hyphen-minus as a minus sign (row U7).
.minus <- function(x) gsub("-", "\u2212", x, fixed = TRUE)

# A number for a figure: fixed decimals, no negative zero, a minus sign.
.num <- function(x, digits = 2L) {
  ifelse(is.na(x), "NA", .minus(.apa_num(x, digits)))
}

# A proportion for a figure, without the zero before the point, as
# report_solomon() gives it.
.prop <- function(x, digits = 2L) {
  ifelse(is.na(x), "NA", .minus(.apa_unit(x, digits)))
}

# "a", "a and b", or "a, b, and 3 others" for a caption.
.some_of <- function(x, most = 4L) {
  if (length(x) > most + 1L) {
    x <- c(x[seq_len(most)], paste(length(x) - most, "others"))
  }
  .series_and(x)
}

# The first letter in upper case, "Pretested treatment", or in lower case.
.capitalized <- function(x) paste0(toupper(substr(x, 1L, 1L)), substring(x, 2L))
.uncapitalized <- function(x) paste0(tolower(substr(x, 1L, 1L)), substring(x, 2L))

# Condition labels set on lines of at most `width` characters, so that
# neighbouring labels do not overlap (A1 F-M11 of the record). Lines are
# broken at spaces and after "_", "-", "/", and "."; a word longer than a
# line is cut into parts, each ended by a hyphen (.cut_word()).
.wrap_labels <- function(labels, width) {
  width <- max(4L, as.integer(width))
  vapply(as.character(labels), function(label) {
    if (is.na(label)) return("NA")
    words <- strsplit(label, "(?<=[ _/.-])", perl = TRUE)[[1]]
    lines <- character()
    current <- ""
    for (word in words) {
      for (piece in .cut_word(word, width)) {
        if (nchar(trimws(paste0(current, piece))) <= width) {
          current <- paste0(current, piece)
        } else {
          lines <- c(lines, trimws(current))
          current <- piece
        }
      }
    }
    lines <- c(lines, trimws(current))
    paste(lines[nzchar(lines)], collapse = "\n")
  }, character(1), USE.NAMES = FALSE)
}

# A word cut into the fewest parts that fit lines of `width` characters with
# their hyphens. Each break is put between syllables where the spelling
# shows one near the even split: after a common first part ("psycho-"),
# before the last consonant of a cluster ("prescrip-tion", "Mindful-ness"),
# or else between a vowel and a consonant ("Pharmaco-therapy"). A rule of
# thumb for English, not a dictionary (judgment): elsewhere the parts are
# about equal. A space at the end of the word stays with the last part.
.cut_word <- function(word, width) {
  bare <- trimws(word)
  n <- nchar(bare)
  if (n <= width) return(word)
  letters <- strsplit(tolower(bare), "")[[1]]
  # A letter outside ASCII is most often a vowel with an accent.
  vowel <- letters %in% c("a", "e", "i", "o", "u", "y") |
    vapply(letters, utf8ToInt, integer(1)) > 127L
  after <- c(letters[-1], "")
  # Two consonants that belong together: "th", "cr", "pl".
  pair <- grepl("^([cgpstw]h|qu|ck|[bcdfgkpt]r|[bcfgkps]l)$", paste0(letters, after))
  first <- nchar(sub(paste0("^((psycho|pharmaco|electro|neuro|physio|hypno|inter|multi|",
                            "counter|tele)?).*$"), "\\1", tolower(bare)))
  # What a break after letter i costs, from 0, beside its distance from the
  # even split.
  cost <- vapply(seq_len(n - 1L), function(i) {
    # The consonants that begin the next part, up to its vowel.
    onset <- if (pair[i + 1L]) 2L else 1L
    starts <- !vowel[i + 1L] && isTRUE(vowel[i + 1L + onset])
    if (i == first) 0
    else if (pair[i]) 3
    else if (starts && !vowel[i]) 0
    else if (starts) 1
    else if (vowel[i] && vowel[i + 1L]) 2
    else 3
  }, numeric(1))
  parts <- ceiling(n / (width - 1L))
  at <- 0L
  for (j in seq_len(parts - 1L)) {
    last <- at[j]
    # The rest must fit the parts left, and this part its line.
    from <- max(last + 1L, n - ((parts - j - 1L) * (width - 1L) + width))
    to <- min(last + width - 1L, n - 1L)
    # From the last place to the first, so that the later one wins a tie.
    i <- to:from
    even <- last + (n - last) / (parts - j + 1L)
    # Parts of one or two letters are hard to read.
    short <- 2 * (i - last < 3L | n - i < 3L)
    at <- c(at, i[which.min(cost[i] + 0.2 * abs(i - even) + short)])
  }
  out <- substring(bare, at + 1L, c(at[-1], n))
  out[-parts] <- paste0(out[-parts], "-")
  out[parts] <- paste0(out[parts], substring(word, n + 1L))
  out
}

# Characters of `size` points that fit in `width` inches, by the rule of
# .figure_text_chars().
.label_chars <- function(width, size = 9.6) .figure_text_chars(size, width)

# Axis breaks within the range of what is drawn, so that the room set aside
# below the data for the group sizes and the missing scores carries no
# scores. 0 to 1 by quarters for proportions, or by halves for `low` panels,
# whose axis has no height for more numbers.
.figure_breaks <- function(range, binary = FALSE, low = FALSE) {
  if (binary) return(seq(0, 1, if (low) 0.5 else 0.25))
  if (diff(range) <= 0) return(range[1])
  b <- pretty(range, if (low) 3 else 5)
  slack <- diff(range) * 0.02
  b[b >= range[1] - slack & b <= range[2] + slack]
}

# Labels of those breaks, with one number of decimals and minus signs.
.figure_break_labels <- function(breaks) {
  .minus(format(breaks, trim = TRUE, scientific = FALSE, drop0trailing = FALSE,
                digits = 7))
}

# The y scale: breaks within the range drawn, `drawn`, and room below them
# down to `floor`. `extra` is a named position for a label of another kind,
# such as the band of missing scores.
.figure_y_scale <- function(drawn, floor, binary = FALSE, extra = NULL, low = FALSE) {
  breaks <- .figure_breaks(drawn, binary, low)
  ggplot2::scale_y_continuous(
    breaks = c(breaks, unname(extra)),
    labels = c(.figure_break_labels(breaks), names(extra)),
    limits = c(floor, if (binary) 1 else NA),
    expand = ggplot2::expansion(mult = c(0, 0.04))
  )
}

# The theme of the figures of the data. The title, the subtitle, and the
# caption start at the left edge of the figure, where they have its whole
# width (row U3).
.figure_theme <- function() {
  ggplot2::theme_minimal(base_size = 12) +
    ggplot2::theme(
      plot.title.position = "plot",
      plot.subtitle = ggplot2::element_text(size = .figure_note_size, colour = "grey25"),
      plot.caption = ggplot2::element_text(hjust = 0, size = .figure_caption_size,
                                           colour = "grey25"),
      plot.caption.position = "plot"
    )
}

# Point size of the subtitle that says what the intervals are.
.figure_note_size <- 10.5

# The decimals of the numbers `x` in alternative text: enough for three
# significant digits of the largest one, and at least two. Two alone would
# give every mean below .005 as 0.00.
.text_digits <- function(x, significant = 3L) {
  largest <- max(abs(x[is.finite(x)]), 0)
  if (largest == 0) return(2L)
  max(2L, as.integer(significant - 1L - floor(log10(largest))))
}

# The differences `d` between means, with those that are only rounding error
# set to 0, so that a text calls two means equal when they are, and only then.
# `x` holds the means and their limits.
.text_differences <- function(d, x) {
  ifelse(abs(d) <= 1e-12 * max(abs(x), na.rm = TRUE), 0, d)
}

# The decimals of the means `mean` and their limits: those of .text_digits(),
# or as many as tell the highest mean from the lowest.
.estimate_digits <- function(mean, lo, hi) {
  x <- c(mean, lo, hi)
  max(.text_digits(x), .text_digits(.text_differences(diff(range(mean)), x), 1L))
}

# The size of each difference, with decimals of its own, so that none that is
# not 0 is given as 0.00. `format` is .num() or .prop().
.text_size <- function(d, format) {
  vapply(abs(d), function(x) format(x, .text_digits(x)), "")
}

# "54.50 [50.90, 58.10]" for alternative text.
.estimate_text <- function(mean, lo, hi, format = .num) {
  ifelse(is.na(lo) | is.na(hi), paste(format(mean), "(no interval)"),
         sprintf("%s [%s, %s]", format(mean), format(lo), format(hi)))
}
