#' Baseline comparison of the pretested arms
#'
#' `r lifecycle::badge("stable")`
#' Compares the pretest scores of the treated and control pretested groups:
#' the check of baseline equivalence that a Solomon design allows. It matters
#' most when groups were not formed by random assignment. In a design with
#' several treatments, each treatment's pretested group is compared with the
#' pretested control group.
#'
#' @details
#' The comparison reports the pretest difference with a t interval (pooled
#' variance) and the standardized difference, Hedges's g, with a confidence
#' interval from the noncentral t distribution (Cumming & Finch, 2001;
#' Kelley, 2007). No equivalence threshold is applied; the estimate and its
#' interval are reported for the reader to judge.
#'
#' Designs with several treatments: give `treat` as a factor or character
#' vector of conditions and name the control with `control`, or give `n`,
#' `mean`, and `sd` as vectors named by condition together with `control`.
#' Each treatment is then compared with the control, and each comparison
#' uses only the two groups it compares: their pooled SD, t test, and
#' Hedges's g are the same as in a four-group analysis of that treatment
#' and the control. Neither the confidence intervals nor the p-values are
#' adjusted for the number of comparisons.
#'
#' **Why the test is left out after random assignment.** `assignment` says
#' how the groups were formed.
#' - With `"random"`, the default, the print and [report_solomon()] give the
#'   difference, its confidence interval, and Hedges's g, without the t test
#'   and its p-value. When the randomization was carried out properly, any
#'   difference between the groups at pretest is due to chance, so testing
#'   whether it could be due to chance is superfluous and can mislead:
#'   Hopewell et al. (2025, item 25) advise that such tests not be reported
#'   for a randomized trial. They advise judging a baseline difference by
#'   its size and by how strongly the variable predicts the outcome.
#'   Checking whether the confidence interval contains zero is the same
#'   test, so read the interval for the size of the difference.
#' - With `"nonrandom"`, they give the t test as well. A difference can then
#'   come from the way the groups were formed, and the test is a check of
#'   the pretested groups' equivalence.
#'
#' The returned object holds the test under either value. An object saved by
#' an earlier version, which did not record the assignment, is printed and
#' reported as with `"random"`; [report_solomon()] follows
#' `design$assignment` for it when that is given.
#'
#' **What the design cannot check.** The unpretested arms form the
#' posttest-only control group design, which relies on randomization rather
#' than a pretest for the equivalence of its groups (Campbell & Stanley,
#' 1963/1966, p. 25). Without random assignment they form a static-group
#' comparison, for which there are "no formal means of certifying that the
#' groups would have been equivalent" (p. 12). Selection bias in the
#' unpretested comparison, which is the comparison that isolates pretest
#' sensitization, therefore cannot be checked or adjusted for with the
#' study's own data. Edmonds and Kennedy (2017) identify selection bias as
#' the largest threat to internal validity in quasi-experimental research
#' (p. 7) and, with instrumentation, as the threat most common in
#' quasi-experimental Solomon designs (p. 94).
#'
#' @param y_pre,treat,pretested Individual data: pretest scores, treatment
#'   indicator, and pretest indicator. Only pretested participants with a
#'   pretest score are used. `treat` is a 0/1 (or logical) indicator, or a
#'   factor or character vector of conditions with the control named by
#'   `control`.
#' @param n,mean,sd Alternatively, the pretest sample size, mean, and standard
#'   deviation of the two pretested groups, treated first. With `control`,
#'   vectors named by condition, one element for each pretested group.
#' @param conf_level Confidence level. Default 0.95.
#' @param control The control condition when `treat` is a factor or
#'   character vector with more than two conditions, a Solomon N-group
#'   design; see [fit_solomon_glm()]. With two conditions the result is the
#'   same as with a 0/1 `treat`. With summary statistics, the name of the
#'   control group in `n`, `mean`, and `sd`.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_pre = pre`) or as
#'   strings (`y_pre = "pre"`).
#' @param assignment Whether the treatment was assigned at random:
#'   `"random"` (default) or `"nonrandom"`, as when existing classes are
#'   compared without randomizing them. It decides only whether the print
#'   and [report_solomon()] show the t test of the difference (see
#'   Details); the values returned are the same.
#'
#' @return An object of class `solomon_baseline`, a list with:
#'   - `groups`: the pretest statistics of the two pretested groups
#'     (`group`, `n`, `mean`, and `sd`).
#'   - `difference`, `std.error`, `statistic`, `df`, `p.value`, `conf.low`,
#'     and `conf.high`: the pretest difference, treated minus control, with
#'     its standard error, t test, and confidence interval.
#'   - `g`, `g.low`, and `g.high`: Hedges's g and its interval.
#'   - `conf_level`: the confidence level of the intervals.
#'   - `source`: `"individual data"` or `"summary statistics"`.
#'   - `assignment`: `"random"` or `"nonrandom"`, as given.
#'
#'   For a design with several treatments, a list with:
#'   - `groups`: the pretest statistics of every pretested group.
#'   - `comparisons`: one row for each treatment against the control, in
#'     the columns `comparison`, `difference`, `std.error`, `statistic`,
#'     `df`, `p.value`, `conf.low`, `conf.high`, `g`, `g.low`, and `g.high`.
#'   - `conditions`: the control and the treatments (`condition` and
#'     `role`).
#'   - `conf_level`, `source`, and `assignment`, as above.
#'
#'   With individual data, both also hold `n_missing_assignment`, the number
#'   of participants left out because `treat`, `pretested`, or both are
#'   missing, named as in [fit_solomon_glm()]; those known to be unpretested
#'   are not counted. The function gives the classed warning
#'   `solomonR_missing_assignment_warning` when there are any.
#'
#'   The comparison is of pretests, not of the Solomon contrasts, so the
#'   result has no effects table; see [solomon_output].
#'
#' @references
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Cumming, G., & Finch, S. (2001). A primer on the understanding, use, and
#' calculation of confidence intervals that are based on central and noncentral
#' distributions. *Educational and Psychological Measurement, 61*(4), 532–574.
#' https://doi.org/10.1177/00131640121971374
#'
#' Edmonds, W. A., & Kennedy, T. D. (2017). *An applied guide to research
#' designs: Quantitative, qualitative, and mixed methods* (2nd ed.). SAGE
#' Publications. https://doi.org/10.4135/9781071802779
#'
#' Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
#' Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
#' Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
#' Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S. N.,
#' . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
#' Updated guideline for reporting randomised trials. *BMJ, 389*, Article
#' e081124. https://doi.org/10.1136/bmj-2024-081124
#'
#' Kelley, K. (2007). Confidence intervals for standardized effect sizes:
#' Theory, application, and implementation. *Journal of Statistical Software,
#' 20*(8), 1–24. https://doi.org/10.18637/jss.v020.i08
#'
#' Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness of
#' transfer interventions using Solomon four-group designs. *Education
#' Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092
#'
#' @seealso [report_solomon()], whose `design = list(assignment =
#'   "nonrandom")` words the report of a nonrandomized design.
#'
#' @examples
#' # El Karkri et al. (2025a), Table 7: a quasi-experiment with one intact
#' # class per condition, so the t test is shown.
#' pre <- elkarkri2025a[elkarkri2025a$pretested == 1, ]
#' baseline_solomon(n = pre$n, mean = pre$pre_mean, sd = pre$pre_sd,
#'                  assignment = "nonrandom")
#'
#' # Mai et al. (2020): two treatments, assigned at random, each compared
#' # with the control.
#' baseline_solomon(pre_behavior, condition, pretested, control = "Control",
#'                  data = mai2020)
#'
#' @export
baseline_solomon <- function(y_pre = NULL, treat = NULL, pretested = NULL,
                             n = NULL, mean = NULL, sd = NULL, conf_level = 0.95,
                             control = NULL, data = NULL,
                             assignment = c("random", "nonrandom")) {
  .solomon_data_args(
    data, c("y_pre", "treat", "pretested"),
    environment(), parent.frame()
  )
  .check_conf_level(conf_level)
  assignment <- .check_assignment(assignment)
  individual <- !is.null(y_pre)
  design <- NULL
  missing_assignment <- NULL
  if (individual) {
    if (is.null(treat) || is.null(pretested)) {
      stop("`treat` and `pretested` are needed with `y_pre`.", call. = FALSE)
    }
    design <- .solomon_conditions(treat, control)
    pretested <- .solomon_indicator(pretested, "pretested")
    if (design$k > 1L) {
      condition <- design$condition
      .solomon_check_lengths(y_pre = y_pre, treat = condition, pretested = pretested)
      # `%in%` leaves out a participant whose pretest indicator is missing,
      # who cannot be placed in a group.
      keep <- pretested %in% 1L & !is.na(y_pre) & !is.na(condition)
      groups <- lapply(c(design$treatments, design$control),
                       function(t) y_pre[keep & condition == t])
    } else {
      treat <- design$treat
      keep <- pretested %in% 1L & !is.na(y_pre) & !is.na(treat)
      groups <- lapply(c(1, 0), function(t) y_pre[keep & treat == t])
    }
    # The participants who may be pretested but cannot be placed in a
    # pretested group (issue #213).
    missing_assignment <- .missing_assignment_pretested(
      if (design$k > 1L) condition else treat, pretested, model = FALSE
    )
    n <- lengths(groups)
    mean <- vapply(groups, base::mean, 0)
    sd <- vapply(groups, stats::sd, 0)
  } else if (!is.null(control)) {
    design <- .baseline_summary_design(n, mean, sd, control)
    lev <- c(design$treatments, design$control)
    n <- unname(n[lev])
    mean <- unname(mean[lev])
    sd <- unname(sd[lev])
  } else if (length(n) > 2L || length(mean) > 2L || length(sd) > 2L) {
    stop(
      "With more than two pretested groups, give `n`, `mean`, and `sd` as ",
      "vectors named by condition and name the control condition with ",
      "`control`.",
      call. = FALSE
    )
  }

  source <- if (individual) "individual data" else "summary statistics"

  if (!is.null(design) && design$k > 1L) {
    out <- .baseline_ngroup(design, n, mean, sd, conf_level, source, assignment)
    out$n_missing_assignment <- missing_assignment
    return(out)
  }

  ok <- function(x) is.numeric(x) && length(x) == 2L && all(is.finite(x))
  if (!ok(n) || !ok(mean) || !ok(sd) || any(n < 2) || any(sd <= 0)) {
    stop("Two pretested groups are needed, each with at least two pretest ",
         "scores and a positive SD.", call. = FALSE)
  }

  pair <- .baseline_pair(n, mean, sd, conf_level)

  out <- structure(
    list(
      groups = data.frame(group = c("Pretested, treatment", "Pretested, control"),
                          n = n, mean = mean, sd = sd, stringsAsFactors = FALSE),
      difference = pair$difference,
      std.error = pair$std.error,
      statistic = pair$statistic,
      df = pair$df,
      p.value = pair$p.value,
      conf.low = pair$conf.low,
      conf.high = pair$conf.high,
      g = pair$g,
      g.low = pair$g.low,
      g.high = pair$g.high,
      conf_level = conf_level,
      source = source,
      assignment = assignment
    ),
    class = "solomon_baseline"
  )
  # NULL, and so absent, with summary statistics.
  out$n_missing_assignment <- missing_assignment
  out
}


# `assignment` as one of its two values. The default, the vector of both,
# is the first. Unlike match.arg(), it accepts no other vector, no NULL, and
# no abbreviation, and the error names the argument, as the one of
# report_solomon() for `design$assignment` does.
.check_assignment <- function(assignment) {
  values <- c("random", "nonrandom")
  if (identical(assignment, values)) return(values[1])
  if (!is.character(assignment) || length(assignment) != 1L || !assignment %in% values) {
    stop("`assignment` must be \"random\" or \"nonrandom\".", call. = FALSE)
  }
  values[match(assignment, values)]
}


# How the groups of a baseline comparison were formed, which decides whether
# its print and report show the t test (issue #192). A comparison made by an
# earlier version does not say; it is taken as `stated`, the assignment that
# the report's `design` gives, or else as the default. A report that states
# another assignment than the comparison records is refused.
.baseline_assignment <- function(x, stated = NULL) {
  recorded <- x[["assignment"]]
  if (is.null(recorded)) {
    return(if (is.null(stated)) "random" else stated)
  }
  if (!is.null(stated) && !identical(stated, recorded)) {
    stop("`design$assignment` is \"", stated, "\", but the baseline comparison was made with ",
         "`assignment = \"", recorded, "\"`. Give baseline_solomon() and `design` the same ",
         "assignment.", call. = FALSE)
  }
  recorded
}


# The pretest comparison of two groups (treated first): the difference with
# a pooled-variance t interval and test, and Hedges's g with its
# noncentral-t interval. The test and the interval are in the order of the
# columns of an effects table (issue #110), with `difference` for
# `estimate`.
.baseline_pair <- function(n, mean, sd, conf_level) {
  df <- sum(n) - 2
  sp <- sqrt(((n[1] - 1) * sd[1]^2 + (n[2] - 1) * sd[2]^2) / df)
  difference <- mean[1] - mean[2]
  se <- sp * sqrt(1 / n[1] + 1 / n[2])
  ci <- .wald_ci(difference, se, df, conf_level)
  g <- hedges_g_ci(mean[1], mean[2], sd[1], sd[2], n[1], n[2], conf = conf_level)
  list(
    difference = difference,
    std.error = se,
    statistic = difference / se,
    df = df,
    p.value = 2 * stats::pt(-abs(difference / se), df),
    conf.low = unname(ci[, "conf.low"]),
    conf.high = unname(ci[, "conf.high"]),
    g = unname(g["g"]),
    g.low = unname(g["lower"]),
    g.high = unname(g["upper"])
  )
}


# Conditions of summary statistics named by condition, with `control`.
.baseline_summary_design <- function(n, mean, sd, control) {
  nm <- names(n)
  same_names <- !is.null(nm) && all(nzchar(nm)) && !anyDuplicated(nm) &&
    setequal(nm, names(mean)) && setequal(nm, names(sd)) &&
    length(mean) == length(nm) && length(sd) == length(nm)
  if (!same_names) {
    stop(
      "With `control`, give `n`, `mean`, and `sd` as vectors named by ",
      "condition, with the same names, one for each pretested group.",
      call. = FALSE
    )
  }
  if (length(nm) < 2L) {
    stop("Two or more pretested groups are needed.", call. = FALSE)
  }
  .solomon_conditions(factor(nm, levels = nm), control)
}


# The pretest comparisons of a design with several treatments: each
# treatment's pretested group against the pretested control group.
.baseline_ngroup <- function(design, n, mean, sd, conf_level, source, assignment) {

  lev <- c(design$treatments, design$control)
  bad <- !is.finite(n) | !is.finite(mean) | !is.finite(sd) | n < 2 | sd <= 0
  bad[is.na(bad)] <- TRUE
  if (any(bad)) {
    stop(
      "Every pretested group needs at least two pretest scores and a ",
      "positive SD. Check: ", paste(lev[bad], collapse = ", "), ".",
      call. = FALSE
    )
  }

  control <- length(lev)
  comparisons <- do.call(rbind, lapply(seq_along(design$treatments), function(j) {
    pair <- .baseline_pair(n[c(j, control)], mean[c(j, control)],
                           sd[c(j, control)], conf_level)
    data.frame(
      comparison = paste(design$treatments[j], "vs", design$control),
      as.data.frame(pair),
      stringsAsFactors = FALSE
    )
  }))
  rownames(comparisons) <- NULL

  structure(
    list(
      groups = data.frame(group = paste0("Pretested, ", lev),
                          n = n, mean = mean, sd = sd, stringsAsFactors = FALSE),
      comparisons = comparisons,
      conditions = .conditions_table(design),
      conf_level = conf_level,
      source = source,
      assignment = assignment
    ),
    class = "solomon_baseline"
  )
}


#' @export
print.solomon_baseline <- function(x, digits = 2, ...) {
  level <- format(100 * x$conf_level)
  cat("Baseline comparison of the pretested arms\n")
  cat("-----------------------------------------\n")
  g <- x$groups
  several <- !is.null(x$comparisons)
  # After random assignment the difference is described, not tested
  # (issue #192).
  tested <- identical(.baseline_assignment(x), "nonrandom")
  if (several) {
    cat(.ngroup_design_line(x$conditions), "\n\n", sep = "")
  }
  width <- if (several) max(22L, nchar(g$group)) else 22L
  for (i in seq_len(nrow(g))) {
    cat(sprintf("  %-*s n = %d, M = %.*f, SD = %.*f\n", width, g$group[i], as.integer(g$n[i]),
                digits, g$mean[i], digits, g$sd[i]))
  }
  rows <- if (several) {
    x$comparisons
  } else {
    as.data.frame(unclass(x)[c("difference", "conf.low", "conf.high", "statistic",
                               "df", "p.value", "g", "g.low", "g.high")])
  }
  for (i in seq_len(nrow(rows))) {
    r <- rows[i, ]
    if (several) {
      cat("\n", r$comparison, "\n", sep = "")
    }
    test <- if (tested) {
      sprintf(", t(%d) = %.2f, p = %s", as.integer(r$df), r$statistic,
              sub("^0", "", sprintf("%.3f", r$p.value)))
    } else {
      ""
    }
    cat(sprintf("%sDifference: %.*f, %s%% CI [%.*f, %.*f]%s\n",
                if (several) "  " else "\n",
                digits, r$difference, level, digits, r$conf.low, digits, r$conf.high, test))
    cat(sprintf("%sHedges's g: %.*f, %s%% CI [%.*f, %.*f] (noncentral t)\n",
                if (several) "  " else "",
                digits, r$g, level, digits, r$g.low, digits, r$g.high))
  }
  if (several) {
    if (tested) {
      cat("\nEach comparison uses the two groups it compares; the p-values are not\n",
          "adjusted for the number of comparisons.\n", sep = "")
    } else {
      cat("\nEach comparison uses the two groups it compares; the confidence intervals\n",
          "are not adjusted for the number of comparisons.\n", sep = "")
    }
  }
  .missing_assignment_output(x, model = FALSE)
  cat("\nThe unpretested arms have no pretest, so their baseline cannot be checked\n",
      "or adjusted for with the study's own data.\n", sep = "")
  invisible(x)
}
