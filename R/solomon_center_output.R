# The output of the two pretest centers (issue #135): the block that the
# print methods add when the two centers differ, the attrition line they add
# whenever a posttest is missing, and the sentences report_solomon() adds.
# The decision record on issue #135 sets out what is printed (its sections 4
# and 5). Fits made by versions before #135 have no `pretest_center` and
# print and report as before, and so does a fit with every posttest
# observed.

# A percentage with `digits` decimals.
.pct <- function(x, digits = 1L) paste0(formatC(100 * x, format = "f", digits = digits), "%")

# A number with `digits` decimals, as the printed tables show it.
.center_num <- function(x, digits) formatC(x, format = "f", digits = digits)

# The differences between the pretest effects at the two centers, with
# those that are zero but for rounding error set to zero: a difference that
# is zero in exact arithmetic, as for a rate ratio, which does not depend on
# the center, would otherwise print with the sign of its rounding error
# (issue #137). A small real difference keeps its sign. `d` is
# `pretest_sensitivity$difference`. When the effects are infinite, as under
# separation by the indicator of a missing pretest (issue #142), the
# difference is the finite value the fit gives it and is not compared with
# them.
.center_differences <- function(d) {
  size <- pmax(abs(d$analyzed), abs(d$observed))
  size[is.infinite(size)] <- 0
  zero <- abs(d$difference) <= 1e-12 * size
  ifelse(is.finite(d$difference) & zero, 0, d$difference)
}

# The attrition of a fit's Solomon groups: a data frame with `group`,
# `condition`, `pretested`, `n`, `posttest_missing`, and `share`, one row
# for each group. It is `pretest_sensitivity$attrition` when the fit has a
# pretest covariate, and is otherwise counted from the data the model was
# fitted to. NULL for fits made before #135 and for fits whose data do not
# hold the posttests (fit_solomon_mmrm(), which .mmrm_attrition() covers).
# The groups are those of the conditions in a fit with several treatments
# (class `solomon_ngroup`), and of `treat` otherwise: a four-group fit made
# before #174 can have a covariate named condition (issue #174).
.fit_attrition <- function(x) {
  if (is.null(x$pretest_center)) return(NULL)
  # A summary carries the table it was given.
  if (!is.null(x$attrition)) return(x$attrition)
  if (!is.null(x$pretest_sensitivity$attrition)) return(x$pretest_sensitivity$attrition)
  d <- x$data
  if (!is.data.frame(d) || !all(c("y", "pretested") %in% names(d))) return(NULL)
  condition <- as.character(if (inherits(x, "solomon_ngroup")) d$condition else d$treat)
  levels <- sort(unique(condition[!is.na(condition)]))
  .pretest_attrition(condition, levels, d$pretested, d$y, rep(TRUE, nrow(d)), 0,
                     c(analyzed = 0, observed = 0), identity = FALSE)$attrition
}

# The attrition of a fit_solomon_mmrm() fit at its last occasion, in the
# columns of .fit_attrition(): each group's participants (`x$data`) and its
# observed posttests at that occasion (`x$observed`). NULL for fits made
# before #135.
.mmrm_attrition <- function(x) {
  if (is.null(x$pretest_center) || is.null(x$observed) || is.null(x$data)) return(NULL)
  groups <- .solomon_group_labels
  members <- factor(.solomon_group_labels[.solomon_group(x$data$treat, x$data$pretested)],
                    levels = groups)
  n <- as.integer(table(members))
  observed <- as.integer(x$observed[groups, ncol(x$observed)])
  observed[is.na(observed)] <- 0L
  list2DF(list(
    group = groups,
    condition = c("treatment", "control", "treatment", "control"),
    pretested = c(1L, 1L, 0L, 0L),
    n = n,
    posttest_missing = n - observed,
    share = ifelse(n > 0L, (n - observed) / n, NA_real_)
  ))
}

# The words that say whom .mmrm_attrition() leaves out: `x$data` does not
# hold the pretested participants excluded for a missing pretest. "" when
# none was.
.mmrm_excluded_phrase <- function(x, lead = " ") {
  if (!isTRUE(x$excluded > 0L)) return("")
  paste0(lead, "among the participants not excluded for a missing pretest")
}

# The shares of missing posttests among the pretested and the unpretested
# participants, their range over the groups, and the numbers missing, from
# the attrition table `a`. NULL when `a` is NULL or empty.
.attrition_shares <- function(a) {
  if (is.null(a)) return(NULL)
  a <- a[a$n > 0L, , drop = FALSE]
  if (!nrow(a)) return(NULL)
  pre <- a$pretested == 1L
  share <- function(rows) {
    if (any(rows)) sum(a$posttest_missing[rows]) / sum(a$n[rows]) else NA_real_
  }
  list(
    pretested = share(pre),
    unpretested = share(!pre),
    range = range(a$posttest_missing / a$n),
    missing = c(pretested = sum(a$posttest_missing[pre]),
                unpretested = sum(a$posttest_missing[!pre]))
  )
}

# The attrition line, as in "Posttests missing: pretested 37.3%, unpretested
# 36.6% (29% to 46% by group).", for an attrition table `a`; `what` names
# what is missing. character(0) when no posttest is missing.
.attrition_line <- function(a, what = "Posttests missing") {
  s <- .attrition_shares(a)
  if (is.null(s) || !sum(s$missing)) return(character(0))
  sprintf("%s: pretested %s, unpretested %s (%s).", what, .pct(s$pretested),
          .pct(s$unpretested), .attrition_spread(s))
}

# The range of the share missing over the groups, as in "29% to 46% by
# group" or "20% in every group", from .attrition_shares() (`s`).
.attrition_spread <- function(s) {
  by_group <- .pct(s$range, 0L)
  if (by_group[1] == by_group[2]) {
    paste(by_group[1], "in every group")
  } else {
    paste(by_group[1], "to", by_group[2], "by group")
  }
}

# Whether only the unpretested groups lost posttests: the two centers then
# coincide, but neither is protected, because those losses cannot be checked
# against the pretest (Campbell, 1957, p. 305; the decision record on issue
# #135, section 5, item 8).
.unpretested_only <- function(a) {
  s <- .attrition_shares(a)
  !is.null(s) && s$missing[["pretested"]] == 0L && s$missing[["unpretested"]] > 0L
}

.unpretested_only_line <- paste(
  "Only the unpretested groups lost posttests, so the two pretest centers coincide;",
  "those losses cannot be checked against the pretest, and neither center is",
  "protected against them: the pretest effects assume that they were unrelated to",
  "baseline and to the posttest. See ?check_solomon_missing."
)

# The pretested participants outside the model, as in "44 without a
# posttest" or "5 not analyzed, 3 of them without a posttest", from
# `pretest_n` (`n`). `posttest` words the lack of a posttest; `of_them`
# words the phrase for the report, which follows a count of participants,
# as in "44 of them without a posttest". Those whose treatment condition was
# not recorded, whom the missing posttests do not explain, are named as
# such, each participant once (issue #213): "2 without a recorded treatment
# condition", or "6 not analyzed, 3 of them without a posttest and 2
# without a recorded treatment condition".
.center_outside_phrase <- function(n, posttest = "without a posttest", of_them = FALSE) {
  outside <- n[["observed"]] - n[["analyzed"]]
  none <- n[["no_posttest"]]
  unknown <- .n_no_condition(n)
  lead <- if (of_them) "%d of them" else "%d"
  if (unknown > 0L) {
    condition <- "without a recorded treatment condition"
    if (unknown == outside) return(sprintf(paste(lead, "%s"), outside, condition))
    first <- if (of_them) "%d %s" else "%d of them %s"
    return(paste0(sprintf(paste(lead, "not analyzed, "), outside), if (none > 0L) {
      paste(sprintf(first, none, posttest), "and", unknown, condition)
    } else {
      sprintf(first, unknown, condition)
    }))
  }
  if (none == outside) {
    sprintf(paste(lead, "%s"), outside, posttest)
  } else if (none == 0L) {
    sprintf(paste(lead, "not analyzed"), outside)
  } else if (of_them) {
    sprintf("%d of them not analyzed, %d %s", outside, none, posttest)
  } else {
    sprintf("%d not analyzed, %d of them %s", outside, none, posttest)
  }
}

# How many of the participants that `n` counts outside the model have no
# recorded treatment condition; 0 when it does not name them.
.n_no_condition <- function(n) {
  if ("no_condition" %in% names(n)) n[["no_condition"]] else 0L
}

# The label of each pretest effect in the printed table: the contrast, with
# the condition for designs with several treatments ("Pretest effect | RP")
# and the occasion for repeated posttests.
.center_labels <- function(d) {
  label <- d$contrast
  if ("comparison" %in% names(d)) {
    by_condition <- d$contrast %in% .solomon_pretest_order[1:2]
    label[by_condition] <- paste("Pretest effect |", d$comparison[by_condition])
  }
  if ("occasion" %in% names(d)) label <- sprintf("%s, occasion %s", label, d$occasion)
  label
}

# The table of the pretest effects at both centers and their difference,
# from `pretest_sensitivity$difference` (`d`), as lines indented by two
# spaces (`indent`).
.center_table <- function(d, digits, indent = "  ") {
  cols <- list(.center_labels(d), .center_num(d$analyzed, digits),
               .center_num(d$observed, digits), .center_num(.center_differences(d), digits))
  heads <- c("", "analyzed", "observed", "difference")
  widths <- mapply(function(h, v) max(nchar(h), nchar(v)), heads, cols)
  row <- function(values) {
    paste0(indent, paste(c(sprintf("%-*s", widths[1], values[1]),
                           sprintf("%*s", widths[-1], values[-1])), collapse = "   "))
  }
  c(row(heads), vapply(seq_along(cols[[1]]), function(i) row(vapply(cols, `[`, "", i)), ""))
}

# The scale of a fit's pretest effects for the block, as in "log-odds".
.center_scale <- function(family) {
  link <- if (is.null(family)) "identity" else family$link
  switch(link, logit = "log-odds", log = "log", identity = "outcome", paste(link, "link"))
}

# The sentence on the delta line (the decision record on issue #135,
# section 3, point 4): on the identity link, the offset each unpretested
# group's dropouts would need for the "observed" center to give the
# default's pretest effect, and what the pretested dropouts' pretests
# predict for them. Groups that lost no posttests are named in a sentence of
# their own. The offset is that of every participant outside the model, so,
# when one of them has a posttest (left out for a missing covariate, for
# instance), they are not called dropouts; `n` is `pretest_n`.
.center_delta_text <- function(s, digits, n) {
  d <- s$delta
  a <- s$attrition[s$attrition$pretested == 0L, , drop = FALSE]
  dropouts <- n[["no_posttest"]] == n[["observed"]] - n[["analyzed"]] &&
    isTRUE(all.equal(d$m0 * d$n, as.numeric(a$posttest_missing[match(d$condition, a$condition)])))
  lost <- is.finite(d$m0) & d$m0 > 0
  text <- character(0)
  if (any(lost)) {
    values <- d$delta[lost]
    below <- all(values <= 0) && any(values < 0)
    listed <- .series_and(sprintf("%s (%s)", .center_num(abs(values), digits), d$condition[lost]))
    predicted <- .center_num(abs(s$predicted), digits)
    text <- sprintf(if (dropouts) {
      paste(
        "The default assumes that each unpretested group's dropouts would have scored",
        "%s %s its completers, as the pretested dropouts' pretests predict for them (%s);",
        "\"observed\" assumes 0."
      )
    } else {
      paste(
        "The default assumes that each unpretested group's participants not analyzed would",
        "have scored %s %s those analyzed, as the pretests of the pretested participants not",
        "analyzed predict for them (%s); \"observed\" assumes 0."
      )
    }, listed, if (below) "below" else "above", predicted)
  }
  c(text, .no_loss_text(lost, d$condition))
}

# The sentence on the unpretested groups that lost no posttests, the one
# case that points to the "observed" center (the decision record on issue
# #135, section 3, point 2): `lost` flags, for each condition in
# `condition`, whether its unpretested group lost any. `lost_none` words
# the loss for repeated posttests. character(0) when every unpretested
# group lost some.
.no_loss_text <- function(lost, condition, lost_none = "lost no posttests",
                          lost_one = "lost a posttest") {
  if (all(lost)) return(character(0))
  if (!any(lost)) {
    return(sprintf(paste(
      "No unpretested group %s. If the data hold everyone randomized to those groups,",
      "this is the case for \"observed\": the default's assumption then holds only if",
      "the pretested groups' losses were unrelated to baseline."
    ), lost_one))
  }
  none <- condition[!lost]
  several <- length(none) > 1L
  sprintf(paste(
    "The unpretested %s %s %s: if the data hold everyone randomized",
    "to %s, the default's pretest %s there %s right only if the pretested",
    "groups' losses, taken together, were unrelated to baseline, because the",
    "default's center pools the pretested groups."
  ), .series_and(none), if (several) "groups" else "group", lost_none,
  if (several) "them" else "it", if (several) "effects" else "effect",
  if (several) "are" else "is")
}

# How a contrast at the two centers (or standardizations) disagrees, row by
# row of `a` and `o`, which hold `estimate`, `conf.low`, and `conf.high`
# for the same contrasts: the record's rule for giving no verdict on a
# pretest effect (issue #135, section 6). `null` is the value of no effect
# for each row, 0 for a difference and 1 for a ratio. One value per row:
# - "interval": the interval excludes the null value at one center only,
#   so whether the contrast differs from it depends on the center;
# - "sign_none": the direction (the sign of the estimate minus the null
#   value) differs and neither interval excludes the null value, so only
#   the direction depends on the center;
# - "sign_both": the direction differs and both intervals exclude it;
# - "sign": the direction differs and an interval is missing (a CR2 fit
#   without a cluster, or the bootstrap at the other standardization);
# - NA: no disagreement.
.disagreement_kind <- function(a, o, null = 0) {
  excludes <- function(r) r$conf.low > null | r$conf.high < null
  ea <- excludes(a)
  eo <- excludes(o)
  known <- !is.na(ea) & !is.na(eo)
  sign_differs <- (sign(a$estimate - null) != sign(o$estimate - null)) %in% TRUE
  ifelse(known & ea != eo, "interval",
         ifelse(!sign_differs, NA_character_,
                ifelse(!known, "sign", ifelse(ea, "sign_both", "sign_none"))))
}

# The kind of disagreement of each pretest effect of a fit (see
# .disagreement_kind()), named by its label. `s` is `pretest_sensitivity`.
.center_disagreement <- function(s) {
  e <- s$effects
  a <- e[e$center == "analyzed", , drop = FALSE]
  o <- e[e$center == "observed", , drop = FALSE]
  stats::setNames(.disagreement_kind(a, o), .center_labels(a))
}

# The sentences on a disagreement, one for each kind present, naming the
# contrasts `labels` of each kind (`kind`, from .disagreement_kind()).
# `between` names what differs ("centers" or "standardizations"), `level`
# is the confidence level, and `null` the value of no effect (0, or 1 for a
# ratio).
.disagreement_sentences <- function(labels, kind, level, between = "centers", null = 0) {
  one <- if (between == "centers") "center" else "standardization"
  pct <- format(100 * level)
  side <- if (null == 0) "the sign differs" else "the direction from 1 differs"
  sentence <- function(k) {
    l <- labels[kind %in% k]
    if (!length(l)) return(NULL)
    several <- length(l) > 1L
    switch(
      k,
      interval = sprintf(paste("For %s, only one %s's %s%% interval excludes %s: whether %s",
                               "from %s depends on the %s."),
                         .series_and(l), one, pct, null,
                         if (several) "they differ" else "it differs",
                         if (null == 0) "zero" else null, one),
      sign_none = sprintf(paste("For %s, %s between the %s, so the direction",
                                "depends on the %s; neither %s's %s%% interval excludes %s."),
                          .series_and(l), side, between, one, one, pct, null),
      sign_both = sprintf(paste("For %s, %s between the %s, so the direction",
                                "depends on the %s, although each %s's %s%% interval excludes %s."),
                          .series_and(l), side, between, one, one, pct, null),
      sign = sprintf("For %s, %s between the %s, so the direction depends on the %s.",
                     .series_and(l), side, between, one)
    )
  }
  unlist(lapply(c("interval", "sign_none", "sign_both", "sign"), sentence))
}

# The lines on the disagreement of a fit's pretest effects, if there is any.
.center_disagreement_text <- function(s, level) {
  kind <- .center_disagreement(s)
  .disagreement_sentences(names(kind), kind, level)
}

# The printed block of a fit whose two centers differ (the decision record
# on issue #135, section 4), as lines: the center used and the other, the
# pretest effects at both and their difference, the attrition, the
# pretested participants' mean pretest in and out of the model, the delta
# line (identity link only), and the cautions, among them, at the default
# center, how far the participants kept without a pretest put the
# "observed" column off (.observed_center_text()). character(0) when the
# centers do not differ or the fit predates #135. `mmrm` words the lack of a
# posttest for repeated posttests, where the delta line is not derived.
.pretest_block <- function(x, digits = 3, mmrm = FALSE) {
  s <- x$pretest_sensitivity
  if (is.null(x$pretest_center) || is.null(s) || !isTRUE(s$differ)) return(character(0))
  n <- x$pretest_n
  m <- max(digits - 1L, 1L)
  posttest <- if (mmrm) "without any posttest" else "without a posttest"
  outside <- .center_outside_phrase(n, posttest)
  analyzed <- .center_num(x$pretest_mean_analyzed, m)
  observed <- .center_num(x$pretest_mean_observed, m)
  centers <- if (identical(x$pretest_center, "observed")) {
    c(sprintf(paste("Centered at %s, the mean of every observed pretest (%d participants, %s;",
                    "pretest_center = \"observed\")."), observed, n[["observed"]], outside),
      sprintf("Pretested participants analyzed%s: %s (%d participants).", .analyzed_with_pretest(x),
              analyzed, n[["analyzed"]]))
  } else {
    c(sprintf("Centered at %s, the mean pretest of the %d pretested participants analyzed%s (default).",
              analyzed, n[["analyzed"]], .analyzed_with_pretest(x)),
      sprintf("Every observed pretest: %s (%d participants, %s).", observed, n[["observed"]],
              outside))
  }
  attrition <- if (mmrm) {
    c(.attrition_line(s$attrition, "Participants without any posttest"),
      .attrition_line(.mmrm_attrition(x),
                      sprintf("Posttests missing at occasion %s%s", x$occasions[length(x$occasions)],
                              .mmrm_excluded_phrase(x))))
  } else {
    .attrition_line(s$attrition)
  }
  all_lost <- n[["no_posttest"]] == n[["observed"]] - n[["analyzed"]]
  means <- if (all_lost) {
    sprintf("Pretested participants' mean pretest: %s %s, %s with one.",
            .center_num(s$pretest_means[["not_analyzed"]], m), posttest,
            .center_num(s$pretest_means[["analyzed"]], m))
  } else {
    sprintf("Pretested participants' mean pretest: %s among those not analyzed, %s among those analyzed.",
            .center_num(s$pretest_means[["not_analyzed"]], m),
            .center_num(s$pretest_means[["analyzed"]], m))
  }
  delta <- if (mmrm) {
    # The case for "observed": an unpretested group in which everyone has a
    # posttest at some occasion, and so is in the model.
    un <- s$attrition[s$attrition$pretested == 0L & s$attrition$n > 0L, , drop = FALSE]
    c("No delta line is derived for repeated posttests.",
      .no_loss_text(un$posttest_missing > 0L, un$condition,
                    "has no participant without any posttest",
                    "has a participant without any posttest"))
  } else if (!is.null(s$delta)) {
    .center_delta_text(s, m, n)
  } else {
    sprintf("The pretest effects are on the %s scale, where no delta line is given.",
            .center_scale(x$family))
  }
  level <- if (is.null(x$conf_level)) 0.95 else x$conf_level
  wrap <- function(text) strwrap(text, width = 80, indent = 2, exdent = 2)
  c(
    if (n[["no_posttest"]] > 0L) {
      "Missing posttests and the pretest effects"
    } else {
      "Pretested participants not analyzed and the pretest effects"
    },
    unlist(lapply(centers, wrap)),
    .center_table(s$difference, digits),
    unlist(lapply(c(attrition, means, delta,
                    if (!identical(x$pretest_center, "observed")) .observed_center_text(x, m),
                    .center_disagreement_text(s, level), s$note,
                    "The data cannot tell which center is right. See ?check_solomon_missing."),
                  wrap))
  )
}

# What a print method adds for the pretest centers: the block when the two
# centers differ; otherwise the attrition line whenever a posttest is
# missing, with the sentence for losses in the unpretested groups only.
# Nothing for complete data or for fits made before #135. Each part is
# preceded by an empty line.
.center_output <- function(x, digits = 3, mmrm = FALSE) {
  block <- .pretest_block(x, digits, mmrm)
  if (length(block)) {
    cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
    return(invisible(NULL))
  }
  a <- if (mmrm) .mmrm_attrition(x) else .fit_attrition(x)
  what <- if (mmrm) {
    sprintf("Posttests missing at occasion %s%s", x$occasions[length(x$occasions)],
            .mmrm_excluded_phrase(x))
  } else {
    "Posttests missing"
  }
  line <- .attrition_line(a, what)
  if (!length(line)) return(invisible(NULL))
  pretest <- is.finite(.null_na(x$pretest_mean))
  lines <- c(line, if (pretest && .unpretested_only(a)) .unpretested_only_line)
  cat("\n", paste(vapply(lines, .wrap_lines, ""), collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}

# The first line of plot_sensitization()'s caption: where the pretested
# groups' adjusted means are evaluated (`pretest_mean`, NA without a
# pretest covariate). When the two centers differ it names the center used
# and gives the other (issue #135); otherwise it is as before.
.sensitization_adjustment <- function(fit, pretest_mean) {
  if (is.na(pretest_mean)) return("Means from the fitted model")
  num <- function(v) formatC(v, format = "f", digits = 2)
  s <- fit$pretest_sensitivity
  # In a fit with the missing-indicator method (issue #142), the pretested
  # groups' means are also at the indicator's mean, which standardizes them
  # over the pretested participants analyzed, with a pretest or without.
  kept <- if (.has_missing_indicator(fit)) {
    sprintf(paste0(".\nPretested participants kept without a pretest: %d (missing-indicator method;\n",
                   "Groenwold et al., 2012)"), sum(fit$n_missing_pretest))
  } else {
    ""
  }
  if (is.null(fit$pretest_center) || is.null(s) || !isTRUE(s$differ)) {
    return(paste0(sprintf("Adjusted means: pretested groups at the mean pretest (%s)",
                          num(pretest_mean)), kept))
  }
  if (identical(fit$pretest_center, "observed")) {
    paste0(sprintf(paste0("Adjusted means: pretested groups at the mean of every observed pretest\n",
                          "(%s; pretested participants analyzed%s: %s)"),
                   num(fit$pretest_mean_observed), .analyzed_with_pretest(fit), num(fit$pretest_mean_analyzed)), kept)
  } else {
    paste0(sprintf(paste0("Adjusted means: pretested groups at the mean pretest of the %d pretested\n",
                          "participants analyzed%s (%s; every observed pretest: %s)"),
                   fit$pretest_n[["analyzed"]], .analyzed_with_pretest(fit), num(fit$pretest_mean_analyzed),
                   num(fit$pretest_mean_observed)), kept)
  }
}

# The participants each standardization of marginal_solomon() runs over, as
# in "the 74 pretested participants analyzed" or "every pretested
# participant with a pretest (118, 44 without an outcome)", from
# `standardized` (`n`). When the "observed" standardization leaves some of
# them out (issue #171), it is "97 of the 100 pretested participants with
# a pretest (7 without an outcome)". `standardized` counts the `kept`
# participants, those the indicator keeps without a pretest (issue #142;
# .marginal_kept()), in both sets, since both are standardized over them.
# The "observed" set names them apart, "and the 2 kept without a pretest",
# because the numbers before are of participants with a pretest (issue
# #214).
.marginal_set_phrase <- function(n, center, kept = 0L) {
  if (center == "analyzed") {
    return(sprintf("the %d pretested participants analyzed", n[["analyzed"]]))
  }
  outside <- .center_outside_phrase(
    c(analyzed = n[["analyzed"]], observed = n[["observed"]], no_posttest = n[["no_outcome"]],
      no_condition = .n_no_condition(n)),
    "without an outcome"
  )
  left_out <- .marginal_left_out_n(n)
  with_pretest <- n[["observed"]] - kept
  paste0(
    if (left_out > 0L) {
      sprintf("%d of the %d pretested participants with a pretest (%s)", with_pretest,
              with_pretest + left_out, outside)
    } else {
      sprintf("every pretested participant with a pretest (%d, %s)", with_pretest, outside)
    },
    .marginal_kept_phrase(kept)
  )
}

# How many of the pretested participants that a marginal_solomon() result is
# standardized over have no pretest: those the indicator keeps (issue #142),
# with either standardization; 0 under "drop".
.marginal_kept <- function(x) {
  if (identical(x$missing_pretest, "indicator")) as.integer(sum(x$n_missing_pretest)) else 0L
}

.marginal_kept_phrase <- function(kept) {
  if (kept > 0L) sprintf(" and the %d kept without a pretest", kept) else ""
}

# The number of pretested participants with a pretest whom the "observed"
# standardization of marginal_solomon() leaves out (issue #171), from
# `standardized` (`n`); 0 for results made before it was counted.
.marginal_left_out_n <- function(n) {
  sum(n[intersect(c("missing_covariate", "unseen_level"), names(n))])
}

# The rows of marginal_solomon() that move with the standardization: every
# contrast but Treatment | unpretested, whose cells are standardized over
# the unpretested participants either way.
.marginal_moved <- function(d) d[d$contrast != "Treatment | unpretested", , drop = FALSE]

# The contrasts of a marginal_solomon() result whose direction differs
# between the two standardizations, or whose interval excludes the null
# value under one only (0 for a difference, 1 for a ratio): a data frame
# with `scale`, `contrast`, `null`, and `kind` (.disagreement_kind()), one
# row for each. The bootstrap gives no interval for the other
# standardization, so only the direction is compared there.
.marginal_disagreement <- function(s) {
  e <- .marginal_moved(s$effects)
  a <- e[e$center == "analyzed", , drop = FALSE]
  o <- e[e$center == "observed", , drop = FALSE]
  o <- o[match(paste(a$scale, a$contrast), paste(o$scale, o$contrast)), , drop = FALSE]
  null <- ifelse(grepl("difference", a$scale, fixed = TRUE), 0, 1)
  kind <- .disagreement_kind(a, o, null)
  keep <- !is.na(kind)
  data.frame(scale = a$scale[keep], contrast = a$contrast[keep], null = null[keep],
             kind = kind[keep], stringsAsFactors = FALSE)
}

# The marginal sentences of .disagreement_sentences(), scale by scale.
.marginal_disagreement_text <- function(dis, level) {
  unlist(lapply(unique(dis$scale), function(sc) {
    r <- dis[dis$scale == sc, , drop = FALSE]
    .disagreement_sentences(sprintf("%s (%s)", r$contrast, tolower(sc)), r$kind, level,
                            "standardizations", r$null[1])
  }))
}

# The lines print.solomon_marginal() adds when the two standardizations
# differ (issue #135): the participants of each, the moved contrasts under
# both with their difference, and the cautions. On the risk or rate scale
# the standardization moves Treatment | pretested, the average treatment
# effect, and Pretest x Treatment as well as the pretest effects; no delta
# line is given there.
.marginal_block <- function(x, digits = 3) {
  s <- x$pretest_sensitivity
  if (is.null(x$pretest_center) || is.null(s) || !isTRUE(s$differ)) return(character(0))
  n <- x$standardized
  kept <- .marginal_kept(x)
  used <- x$pretest_center
  wrap <- function(text) strwrap(text, width = 80, indent = 2, exdent = 2)
  lines <- c(
    if (n[["no_outcome"]] > 0L) {
      "Missing outcomes and the standardization of the pretested cells"
    } else {
      "Pretested participants not analyzed and the standardization of the pretested cells"
    },
    wrap(sprintf("Pretested cells standardized over %s (%s).", .marginal_set_phrase(n, used, kept),
                 if (used == "analyzed") "default" else "pretest_center = \"observed\"")),
    wrap(sprintf("Over %s instead, the contrasts below move.",
                 .marginal_set_phrase(n, .other_center(used), kept)))
  )
  d <- .marginal_moved(s$difference)
  for (sc in unique(d$scale)) {
    lines <- c(lines, paste0("  ", sc, ":"), .center_table(d[d$scale == sc, , drop = FALSE],
                                                           digits, indent = "    "))
  }
  dis <- .marginal_disagreement(s)
  c(lines, unlist(lapply(c(
    .attrition_line(x$attrition, "Outcomes missing"),
    "No delta line is given on the risk or rate scale.",
    if (used == "analyzed") .observed_center_text(x, digits, marginal = TRUE),
    .marginal_disagreement_text(dis, x$conf_level),
    s$note,
    "The data cannot tell which standardization is right. See ?marginal_solomon."
  ), wrap)))
}

# ---- pretested participants without a pretest (issue #142) -------------------------

# The printed block on the pretested participants who have a posttest but
# no pretest (issue #142; the decision record posted there, section 5), as
# lines. It is printed under either value of `missing_pretest`, whenever
# there is such a participant: how many there are and how they are
# handled, with what that assumes; the pretest effects with them kept and
# dropped, and the difference; their mean posttest beside that of the
# participants with a pretest; and the arm check, a description under
# "drop". Under "indicator", when its test of the observed pretests gives p <
# .05, the block says what may then be biased, and otherwise that the test
# does not rule that out (.arm_check_note()); a difference in the rates alone
# adds nothing. At the "observed" center the block says what that center
# assumes (.observed_center_text()); at the default center the block on the
# two centers says it. Those who lack a covariate (issue #193) or the
# exposure (issue #206) as well, whom neither handling keeps, are named
# beside them and, under "drop", alone when there is no other.
# character(0) when there is none, and for fits made before #142. `x` is a
# fit of fit_solomon_glm(), its summary, or, with `marginal`, a result of
# marginal_solomon(), whose table is given scale by scale.
.missing_pretest_block <- function(x, digits = 3, marginal = FALSE) {
  s <- x$missing_pretest_sensitivity
  n <- x$n_missing_pretest
  if (is.null(x$missing_pretest) || is.null(n)) return(character(0))
  k <- sum(n)
  kept <- identical(x$missing_pretest, "indicator")
  both <- .n_dropped_for_pretest(x) - if (kept) 0L else k
  if (!isTRUE(k + both > 0L)) return(character(0))
  # What those whom neither handling keeps lack besides the pretest, each
  # kind with its number when there are two. One who lacks both a covariate
  # and the exposure is counted with the exposure, where it is said.
  besides <- .n_lacks_besides(x)
  lacked <- paste(vapply(names(besides), function(what) {
    note <- c(if (length(besides) > 1L) besides[[what]],
              if (what == "the exposure") .covariate_as_well(x))
    if (length(note)) sprintf("%s (%s)", what, paste(note, collapse = ", ")) else what
  }, ""), collapse = " or ")
  was <- function(count) if (count == 1L) "was" else "were"
  m <- max(digits - 1L, 1L)
  wrap <- function(text) strwrap(text, width = 80, indent = 2, exdent = 2)
  outcome <- if (marginal) "an outcome" else "a posttest"
  one <- k == 1L
  # Under `sensitization_contrast = "unadjusted"` the Pretest x Treatment
  # rows come from the model without the pretest (issue #143), which uses
  # the participants kept as it uses the others and has no indicator.
  unadjusted <- !marginal && .unadjusted_primary(x)
  counts <- paste(sprintf("%d %s", n, names(n)), collapse = ", ")
  share <- .pct(x$missing_pretest_share)
  handling <- if (kept) {
    sprintf(paste(
      "%d pretested participant%s had %s but no pretest (%s; %s of the pretested participants",
      "analyzed). %s kept by the missing-indicator method (Groenwold et al., 2012;",
      "missing_pretest = \"indicator\"): their centered pretest is 0, and %s marks them. %s This",
      "assumes that losing the pretest did not depend on the treatment condition.%s%s"
    ), k, if (one) "" else "s", outcome, counts, share, if (one) "That participant is" else "They are",
    .missing_pretest_column, if (marginal) {
      paste("The pretested cells average the predictions of the participants with and",
            "without a pretest, each at their own value of the indicator.")
    } else {
      paste("The coefficient of pretested compares the participants with a pretest; each",
            "pretest effect adds the indicator's mean times its coefficient, which standardizes",
            "it over all the pretested participants analyzed (solomonR's step).")
    }, if (unadjusted) {
      paste(" Pretest x Treatment, from the model without the pretest, uses their posttests",
            "and does not need this assumption.")
    } else {
      ""
    }, if (length(besides)) {
      sprintf(" %d more, who had %s but lacked both the pretest and %s, %s left out.",
              sum(besides), outcome, lacked, was(sum(besides)))
    } else {
      ""
    })
  } else {
    who <- if (k == 0L) {
      sprintf(paste("%d pretested participant%s had %s but lacked both the pretest and %s",
                    "and %s dropped (missing_pretest = \"drop\")."),
              both, if (both == 1L) "" else "s", outcome, lacked, was(both))
    } else {
      paste0(sprintf(paste(
        "%d pretested participant%s had %s but no pretest (%s) and %s dropped (missing_pretest =",
        "\"drop\")"
      ), k, if (one) "" else "s", outcome, counts, was(k)), if (both > 0L) {
        sprintf(", as %s %d more who also lacked %s", was(both), both, lacked)
      }, ".")
    }
    # The unadjusted contrasts of a marginal_solomon() result are always
    # printed; those of a fit are named here when they are primary.
    other <- if (marginal && !is.null(x$sensitization_check)) {
      " and the unadjusted contrasts"
    } else if (unadjusted) {
      " and the unadjusted Pretest x Treatment"
    } else {
      ""
    }
    assumes <- sprintf(paste(
      "For the pretest effects%s, dropping them assumes that, in each pretested group,",
      "they would have had the same mean %s as those with a pretest."
    ), other, if (marginal) "outcome" else "posttest")
    alternative <- if (k == 0L) {
      sprintf("missing_pretest = \"indicator\" would not keep them, because they lack %s.",
              paste(names(besides), collapse = " or "))
    } else {
      sprintf(paste(
        "Kept by the missing-indicator method (Groenwold et al., 2012; missing_pretest =",
        "\"indicator\"), %s would be %s of the pretested participants analyzed."
      ), if (both == 0L) "they" else if (one) "the one who lacked only the pretest" else
        sprintf("the %d who lacked only the pretest", k), share)
    }
    paste(who, assumes, alternative)
  }
  lines <- c("Pretested participants without a pretest", wrap(handling))
  if (k == 0L) return(lines)

  # The pretest effects kept and dropped.
  if (!is.null(s)) {
    e <- s$effects
    if (marginal) {
      for (sc in unique(e$scale)) {
        lines <- c(lines, paste0("  ", sc, ":"),
                   .handling_table(e[e$scale == sc, , drop = FALSE], digits, indent = "    "))
      }
    } else {
      link <- if (is.null(x$family)) "identity" else x$family$link
      if (!identical(link, "identity")) {
        lines <- c(lines, wrap(sprintf("Pretest effects on the %s scale:", .center_scale(x$family))))
      }
      lines <- c(lines, .handling_table(e, digits))
    }
  }
  notes <- character(0)

  # Their posttests beside those of the participants with a pretest.
  p <- s$posttests
  if (!is.null(p)) {
    p <- p[p$n_without > 0L, , drop = FALSE]
    notes <- c(notes, sprintf(
      "Mean %s without and with a pretest: %s.", if (marginal) "outcome" else "posttest",
      paste(sprintf("%s %s (%d) and %s (%d)", p$condition, .center_num(p$mean_without, m),
                    p$n_without, .center_num(p$mean_with, m), p$n_with), collapse = "; ")
    ))
  }

  # Separation: every kept participant has the same outcome, at a bound, or
  # every one the indicator's coefficient rests on.
  if (!is.null(s) && !identical(s$separation, 0L)) {
    notes <- c(notes, .missing_pretest_separation_text(x, k, s$separation, marginal, kept,
                                                       .separated_by(s, k)))
  }

  # One such participant: the indicator fits them exactly, so they leave the
  # other coefficients as they are; but a negative-binomial fit that
  # estimated theta estimates it again with them in the model, and every
  # coefficient with it.
  if (one && !marginal && (is.null(s) || identical(s$separation, 0L))) {
    identity <- is.null(x$family) || identical(x$family$link, "identity")
    theta <- !is.null(x$theta)
    notes <- c(notes, if (kept) {
      paste0(
        "With one such participant, the indicator fits that participant exactly",
        if (theta) {
          paste0(", but theta is estimated again with that participant in the model, so the ",
                 "treatment contrasts need not equal those of missing_pretest = \"drop\"",
                 if (unadjusted) {
                   paste0("; the model of Pretest x Treatment has no indicator and uses that ",
                          "participant's posttest")
                 }, ".")
        } else {
          paste0(
            ": the treatment contrasts equal those of missing_pretest = \"drop\"",
            if (unadjusted) {
              paste0(" (except Pretest x Treatment, whose model has no indicator and uses that ",
                     "participant's posttest)")
            },
            ", and each pretest effect differs from that of \"drop\" by the indicator's mean ",
            "times ",
            if (identity) {
              "the participant's residual."
            } else {
              sprintf(paste("the difference, on the %s scale, between the participant's",
                            "posttest and its prediction from the others."),
                      .center_scale(x$family))
            }
          )
        },
        if (identical(x$robust, "HC3")) {
          paste0(" Under HC3 the pretest effects then have no standard error (see \"HC3 at ",
                 "leverage 1\" in ?fit_solomon_glm); robust = \"none\" gives one.")
        } else if (identical(x$robust, "CR2")) {
          paste0(" Under CR2 the pretest effects keep a standard error, which leaves out the ",
                 "variance of that participant's posttest (see \"Pretested participants ",
                 "without a pretest\" in ?fit_solomon_glm); robust = \"none\" includes it.")
        }
      )
    } else {
      paste0(
        if (both > 0L) "With one participant who lacked only the pretest" else
          "With one such participant",
        if (theta) {
          paste0(", missing_pretest = \"indicator\" estimates theta again with that participant ",
                 "in the model, so it need not give the same treatment contrasts",
                 if (unadjusted) {
                   paste0("; the model of Pretest x Treatment has no pretest and would then use ",
                          "that participant's posttest")
                 }, ". Its pretest effects differ by the difference shown; under HC3 they ")
        } else {
          paste0(", missing_pretest = \"indicator\" gives the same treatment contrasts",
                 if (unadjusted) {
                   paste0(" (except Pretest x Treatment, whose model has no pretest and would ",
                          "then use that participant's posttest)")
                 },
                 ", and pretest effects that differ by the difference shown; under HC3 ",
                 if (unadjusted) "the pretest effects " else "they ")
        }, "would have no standard error."
      )
    })
  }

  # One kept participant under HC3 on the risk or rate scale: a contrast
  # that weights their own prediction has no standard error there, also a
  # treatment contrast that has one in the fit (issue #173).
  if (one && marginal && kept && length(x$hc3_leverage) && anyNA(x$effects$std.error)) {
    notes <- c(notes, paste(
      "With one such participant, the indicator fits that participant exactly. Under HC3, the",
      "contrasts that depend on that participant's prediction have no standard error, test, or",
      "interval (NA above; see \"HC3 at leverage 1\" in ?fit_solomon_glm); robust = \"none\" in",
      "the fit gives them."
    ))
  }

  # The arm check, and what follows from its test.
  a <- x$missing_pretest_arm_check
  if (!is.null(a)) {
    check <- vapply(seq_len(nrow(a)), function(i) {
      r <- a[i, ]
      arms <- strsplit(r$comparison, " vs ", fixed = TRUE)[[1]]
      sprintf("%s %s, %s %s%s; mean pretest %s and %s%s",
              arms[2], .pct(r$share_control), arms[1], .pct(r$share_treatment),
              if (is.finite(r$fisher_p)) {
                paste0(" (Fisher's exact test, ", .apa_p(r$fisher_p, md = FALSE), ")")
              } else {
                ""
              },
              .center_num(r$mean_control, m), .center_num(r$mean_treatment, m),
              if (is.finite(r$p.value)) {
                sprintf(" (Hedges' g = %s, Welch %s)", .center_num(r$g, 2L),
                        .apa_p(r$p.value, md = FALSE))
              } else {
                ""
              })
    }, "")
    notes <- c(notes, sprintf(
      "Among the pretested participants analyzed%s, pretests missing: %s. %s ?check_solomon_missing.",
      if (kept) "" else if (both > 0L) {
        paste(" and the", k, "who lacked only the pretest")
      } else {
        " and those dropped"
      }, paste(check, collapse = "; "), if (kept) "See" else "A description; see"
    ), if (kept) .arm_check_note(a, unadjusted, .arm_check_clustered(x, marginal)))
  }

  if (identical(x$pretest_center, "observed")) {
    notes <- c(notes, .observed_center_text(x, m, marginal))
  }

  # The bootstrap's refits (marginal_solomon()).
  refits <- x$indicator_refits
  if (marginal && !is.null(refits) && sum(refits) > 0L) {
    notes <- c(notes, sprintf(paste(
      "Bootstrap refits: %d resample%s held no participant kept without a pretest, and the",
      "indicator was left out; in %d, all those drawn had the same outcome, and their risks",
      "were set to it (see ?marginal_solomon)."
    ), refits[["none_kept"]], if (refits[["none_kept"]] == 1L) "" else "s",
    refits[["shared_outcome"]]))
  }
  c(lines, unlist(lapply(notes, wrap)))
}

# How far each pretest effect at the "observed" center is off in a fit that
# keeps the participants without a pretest, even when pretests were lost
# completely at random (issue #142): b m (c_A - c_B), with b the pretest
# slope, m the share kept, and c_A and c_B the analyzed and the observed
# center. Only the participants with a pretest move to c_B; the mean
# posttest of those kept is that of the participants analyzed, at c_A (a
# derivation, which the validation study's block S and the package's tests
# bear out). It is the same for the effects at that center that a fit at the
# default center gives beside its own. NULL when that does not arise: under
# "drop", or when the two centers are the same set of participants. NA when
# it does but no amount is derived: on a link other than the identity, and
# for the risks and rates of marginal_solomon() (`marginal`).
.observed_center_shift <- function(x, marginal = FALSE) {
  s <- x$pretest_sensitivity
  if (!identical(x$missing_pretest, "indicator") || !isTRUE(sum(x$n_missing_pretest) > 0L) ||
      !isTRUE(s$differ)) {
    return(NULL)
  }
  if (marginal || !(is.null(x$family) || identical(x$family$link, "identity"))) return(NA_real_)
  s$slope * x$missing_pretest_share * (x$pretest_mean_analyzed - x$pretest_mean_observed)
}

# That amount in words, "about 0.06 too large"; `num` formats it with
# `digits` decimals.
.observed_center_amount <- function(shift, digits, num) {
  if (round(abs(shift), digits) == 0) return(paste("off by less than", num(10^-digits)))
  sprintf("about %s too %s", num(abs(shift)), if (shift > 0) "large" else "small")
}

# What the print says of the "observed" center: the decision record's
# sentence (issue #142, section 5) and, when the participants kept without a
# pretest put the pretest effects off even if it holds
# (.observed_center_shift()), that they do, and that "drop" is then right.
# A fit at that center says it of its own effects, in the block on these
# participants. A fit at the default center says it of its "observed"
# column, beside that column and before that block, so it counts them and
# points to the block; it says nothing when the column is not off in this
# way. `digits` are the decimals of the amount.
.observed_center_text <- function(x, digits, marginal = FALSE) {
  own <- identical(x$pretest_center, "observed")
  assumes <- paste("The observed center", if (own) "assumes" else "also assumes", "pretests were",
                   "missing completely at random among the pretested participants.")
  shift <- .observed_center_shift(x, marginal)
  # Infinite pretest effects are said to be so in the sentence on separation.
  separated <- !marginal && .pretest_effects_separated(x)
  if (is.null(shift) || separated) return(if (own) assumes else character(0))
  k <- sum(x$n_missing_pretest)
  one <- !own && k == 1L
  kept <- if (own) {
    "those kept without a pretest"
  } else if (one) {
    "the participant kept without a pretest (see below)"
  } else {
    sprintf("the %d participants kept without a pretest (see below)", k)
  }
  stay <- paste(kept, if (one) "stays" else "stay", "at the analyzed participants' mean")
  where <- if (own) "of this fit" else "in the \"observed\" column"
  drop <- "missing_pretest = \"drop\" is right in that case."
  paste(assumes, if (marginal) {
    paste0("Even then the pretested cells are off ", if (own) "here" else
      "in the \"observed\" columns", ", because ", kept, " ", if (one) "is" else "are",
      " averaged over the participants analyzed only; ", drop)
  } else if (is.na(shift)) {
    paste0("Even then the pretest effects ", where, " are off, because ", stay, "; ", drop)
  } else {
    sprintf(paste("Even then each pretest effect %s is %s, because %s (the pretest slope times",
                  "their share times the analyzed minus the observed center). %s"), where,
            .observed_center_amount(shift, digits, function(v) .center_num(v, digits)), stay, drop)
  })
}

# The sentence of the block on separation by the indicator: every kept
# participant has the same outcome, at a bound of the mean, so the
# indicator's coefficient has no finite estimate (Albert & Anderson, 1984).
# On the model's scale the pretest effects with them kept are infinite; on
# the risk or rate scale of marginal_solomon() their risks are set to that
# outcome, the limit of the fit; the pointer to it is given for the fits it
# takes (.marginal_advice()). When only `n` of the `k` share the outcome
# (.fit_separation()), marginal_solomon() fits all participants together, and
# the fit has the risks of those `n` at that outcome.
.missing_pretest_separation_text <- function(x, k, direction, marginal, kept, n = k) {
  binary <- if (marginal) identical(x$outcome, "binary") else {
    x$family$family %in% c("binomial", "quasibinomial")
  }
  shared <- if (!binary) "a count of 0" else if (direction < 0) "the outcome 0" else "the outcome 1"
  who <- if (n < k) {
    .separation_who(k, n, shared)
  } else {
    paste(if (k == 1L) "That participant has" else sprintf("All %d have", k), shared)
  }
  if (marginal && n < k) {
    return(sprintf(paste(
      "%s, so the indicator's coefficient has no finite estimate (separation; Albert &",
      "Anderson, 1984). With them kept, the fitted %s of %s at that outcome, the limit of",
      "the fit."
    ), who, if (binary) "risks" else "rates",
    if (n == 1L) "that other participant are" else sprintf("those other %d are", n)))
  }
  if (marginal) {
    return(sprintf(paste(
      "%s, so the indicator's coefficient has no finite estimate (separation; Albert &",
      "Anderson, 1984). With them kept, their %s set to that outcome, the limit of the fit,",
      "and the other participants are fitted without them."
    ), who, if (binary) "risks are" else "rates are"))
  }
  sprintf(paste(
    "%s, so the indicator's coefficient has no finite estimate on the %s scale",
    "(separation; Albert & Anderson, 1984). With them kept, the pretest effects are %sinfinity",
    "on that scale, with no standard error, test, or interval%s.%s"
  ), who, .center_scale(x$family), if (direction < 0) "minus " else "",
  if (kept) "; the treatment contrasts keep theirs" else "",
  .marginal_advice(sprintf("estimates them from standardized %s, which are defined",
                           if (binary) "risks" else "rates"),
                   x$family, x$robust, inherits(x, "solomon_ngroup")))
}

# What a print method adds for the pretested participants without a
# pretest: the block, preceded by an empty line, or nothing.
.missing_pretest_output <- function(x, digits = 3, marginal = FALSE) {
  block <- .missing_pretest_block(x, digits, marginal)
  if (length(block)) cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}

# ---- Pretest x Treatment adjusted and unadjusted (issue #143) --------------------

# The printed lines on Pretest x Treatment adjusted and unadjusted for the
# pretest (issue #143; the decision record posted there, section 5), from
# `sensitization_check`. Whenever the fit has a pretest, the unadjusted 2 x
# 2 contrast is given beside the adjusted one (Moher et al., 2010, item 18;
# European Medicines Agency, 2015, sec. 7.5): in one sentence when every
# posttest is observed, and, when a posttest is missing, in a table
# followed by the losses by group, by arm, and by pretest condition, and by
# the gap and what explains it, for the linear model (the package's own
# trigger). On the logit link no link-scale unadjusted contrast is given:
# the log odds ratio is noncollapsible, and marginal_solomon() compares the
# two on its scales; nor on any other link but the identity and log links.
# The interval printed for the bias I is the one `.sensitization_interval`
# names. character(0)
# for a fit without a pretest and for fits made before #143. `x` is a fit
# of fit_solomon_glm(), one or several treatments, or its summary.
.sensitization_block <- function(x, digits = 3) {
  sc <- x$sensitization_check
  if (is.null(sc)) return(character(0))
  m <- max(digits - 1L, 1L)
  num <- function(v) .sens_num(v, m)
  # A factor of a printed product: in parentheses when negative.
  factor_num <- function(v) ifelse(is.finite(v) & num(v) != num(0) & v < 0,
                                   paste0("(", num(v), ")"), num(v))
  # An interval is kept on one line: its inner space is held as "\001"
  # while the text is wrapped.
  wrap <- function(text) {
    gsub("\001", " ", strwrap(text, width = 80, indent = 2, exdent = 2), fixed = TRUE)
  }
  head_wrap <- function(text) {
    gsub("\001", " ", strwrap(text, width = 80, indent = 0, exdent = 2), fixed = TRUE)
  }
  e <- sc$estimates
  comparisons <- unique(e$comparison)
  several <- inherits(x, "solomon_ngroup") || length(comparisons) > 1L
  pct <- format(100 * sc$conf_level)
  ci <- function(r) sprintf("[%s,\001%s]", num(r$conf.low), num(r$conf.high))
  adjusted <- e[e$analysis == "adjusted", , drop = FALSE]
  unadjusted <- e[e$analysis == "unadjusted", , drop = FALSE]
  primary <- sc$contrast

  # The logit link, and any other link but the identity and log links.
  if (identical(sc$link, "logit")) {
    return(head_wrap(paste0(sprintf(paste(
      "Pretest x Treatment unadjusted for the pretest: not given on the %s link, where",
      "the adjusted and unadjusted contrasts estimate different quantities, because the",
      "odds ratio is noncollapsible (Daniel et al., 2021)."
    ), sc$link), .marginal_advice("gives both on its scales", sc[c("family", "link")], sc$robust,
                                  several))))
  }
  if (!sc$link %in% c("identity", "log")) {
    pointer <- .noncollapsible_pointer(sc$family, several)
    return(head_wrap(sprintf(paste(
      "Pretest x Treatment unadjusted for the pretest: not given on the %s link, where",
      "the adjusted and unadjusted contrasts estimate different quantities whenever the",
      "pretest predicts the outcome (Daniel et al., 2021). %s%s."
    ), sc$link, toupper(substr(pointer, 1, 1)), substring(pointer, 2))))
  }

  # The losses by group, by arm, and by pretest condition, when a posttest
  # is missing; with one treatment the arms are "treated" and "control".
  w1 <- .sensitization_weights(sc, comparisons[1])
  arm_names <- if (several) function(l) l else
    function(l) ifelse(w1[l] > 0, "treated", "control")
  arm_order <- if (several) c(sc$arms$condition[-1], sc$arms$condition[1]) else
    names(w1)[order(-w1)]
  losses <- if (isTRUE(sc$missing)) wrap(.sensitization_losses(sc$groups, arm_names, arm_order))

  scale_note <- if (identical(sc$link, "log")) " (log scale)" else ""
  with_covariates <- length(sc$covariates) > 0L
  unadjusted_label <- .comparator_label(with_covariates)
  # What the comparator's pretest effects are: without covariates, those of
  # the observed posttest means, or rates with an exposure, unless the
  # family's fit does not give the observed rates (.observed_rates()); on
  # the log link they are log ratios.
  raw_effects <- if (with_covariates) {
    sprintf("the pretest effects of the model without the pretest, %s, adjusted for the %s",
            if (nzchar(scale_note)) {
              paste("the log ratios of the pretested to the unpretested participants'",
                    if (isTRUE(sc$exposure)) "rates" else "means")
            } else {
              "pretested minus unpretested participants"
            }, .covariate_word(sc))
  } else if (!.observed_rates(sc)) {
    paste("the pretest effects of the model without the pretest, the log ratios of the",
          "pretested to the unpretested posttest rates that it estimates, which with an exposure",
          "need not equal the observed rates")
  } else if (nzchar(scale_note)) {
    paste("the raw pretest effects, the log ratios of the pretested to the unpretested posttest",
          if (isTRUE(sc$exposure)) "rates" else "means")
  } else {
    "the raw pretest effects, pretested minus unpretested posttest means"
  }
  # A comparison that weights more than two conditions is no difference of
  # two of them.
  pairs <- vapply(comparisons, function(name) {
    !is.null(.comparison_pair(.sensitization_weights(sc, name)))
  }, NA)
  primary_note <- if (identical(primary, "unadjusted")) {
    r <- sc$raw_pretest_effects
    by_condition <- r[r$contrast != .solomon_pretest_order[3], , drop = FALSE]
    labels <- if ("comparison" %in% names(by_condition)) {
      by_condition$comparison
    } else {
      c("control", "treated")
    }
    wrap(sprintf(paste(
      "Pretest x Treatment in the table is the unadjusted contrast",
      "(sensitization_contrast = \"unadjusted\"), so it is not the difference of the",
      "pretest effects at the center. It is the %s of %s (%s%% CI): %s.%s"
    ), if (all(pairs)) "difference" else "comparison's weighted sum", raw_effects, pct,
    .series_and(sprintf("%s %s %s", labels, num(by_condition$estimate), ci(by_condition))),
    if (inherits(x, "solomon_ngroup")) {
      " The omnibus test of Pretest x Condition is the unadjusted model's as well."
    } else {
      ""
    }))
  }

  if (!isTRUE(sc$missing)) {
    first <- if (primary == "adjusted") unadjusted else adjusted
    second <- if (primary == "adjusted") adjusted else unadjusted
    first_name <- if (primary == "adjusted") {
      sprintf("Pretest x Treatment unadjusted for the pretest (%s)", .comparator_phrase(sc))
    } else {
      "Pretest x Treatment adjusted for the pretest"
    }
    second_name <- paste(if (primary == "adjusted") "adjusted" else unadjusted_label, "(primary)")
    text <- if (!several) {
      sprintf("%s%s: %s, %s%% CI %s; %s: %s %s.", first_name, scale_note, num(first$estimate),
              pct, ci(first), second_name, num(second$estimate), ci(second))
    } else {
      sprintf("%s%s, with the %s in parentheses, %s%% CIs: %s.", first_name, scale_note,
              second_name, pct, paste(sprintf(
                "%s %s %s (%s %s)", first$comparison, num(first$estimate), ci(first),
                num(second$estimate), ci(second)), collapse = "; "))
    }
    return(c(head_wrap(text), primary_note))
  }

  # A posttest is missing: the table of both contrasts.
  label_of <- function(r) {
    what <- ifelse(r$analysis == "adjusted", "Adjusted", .capitalize(unadjusted_label))
    what <- ifelse(r$primary, paste(what, "(primary)"), what)
    if (several) paste0(r$comparison, ", ", tolower(substr(what, 1, 1)), substring(what, 2)) else
      what
  }
  rows <- e[order(match(e$comparison, comparisons), e$analysis != "adjusted"), , drop = FALSE]
  labels <- label_of(rows)
  width <- max(23L, nchar(labels))
  estimates <- num(rows$estimate)
  est_width <- max(8L, nchar(estimates))
  covariance <- switch(sc$robust, HC3 = "HC3", none = "model-based", CR2 = "CR2",
                       sc$robust)
  lines <- c(
    paste0("Pretest x Treatment with missing posttests (issue #143)", scale_note),
    sprintf("  %-*s  %*s   %s%% CI (%s, the fit's covariance)", width, "", est_width,
            "estimate", pct, covariance),
    gsub("\001", " ", sprintf("  %-*s  %*s   %s", width, labels, est_width, estimates, ci(rows)),
         fixed = TRUE)
  )
  g <- sc$gap
  premise_a <- paste("both pretest conditions lost alike within each",
                     if (several) "condition" else "treatment arm")
  closing <- function(after_bias) {
    paste0("The unadjusted test assumes that", if (after_bias) "" else paste0(" ", premise_a),
           .dropped_assumption(.n_dropped_for_pretest(x)),
           "; the adjusted test assumes the unpretested groups' completers are balanced on ",
           "baseline", .which_holds(sc), " See ?check_solomon_missing.")
  }
  if (is.null(g)) {
    return(c(lines, primary_note, losses, wrap(paste(
      "The difference is not explained here: the identity that splits it holds for the",
      "linear model only (see ?fit_solomon_glm).", closing(FALSE)))))
  }

  arms <- sc$arms
  pair_text <- function(cmp_name) {
    w <- .sensitization_weights(sc, cmp_name)
    pair <- .comparison_pair(w)
    if (is.null(pair)) return("weighted by the comparison")
    if (!several) return("treated - control")
    paste(pair[1], "-", pair[2])
  }
  explain <- character(0)
  for (i in seq_len(nrow(g))) {
    r <- g[i, ]
    lead <- if (several) sprintf("  %s: difference %s ", r$comparison, num(r$gap)) else
      sprintf("  Difference %s ", num(r$gap))
    pad <- strrep(" ", nchar(lead))
    if (is.finite(r$indicator_part)) {
      # With covariates each term is a coefficient of a regression on the
      # comparator's terms (the omitted-variable identity), not a
      # difference of the arms' means or shares.
      explain <- c(explain,
                   paste0(lead, "= -b x (pretest term) ", if (with_covariates) {
                     "- gamma x (indicator term)"
                   } else if (several) {
                     sprintf("- gamma x (share without a pretest, %s)", pair_text(r$comparison))
                   } else {
                     "+ gamma x (share without a pretest, control - treated)"
                   }),
                   sprintf("%s= %s x %s + %s.", pad, num(-r$slope),
                           factor_num(r$pretest_difference), factor_num(r$indicator_part)))
      explain <- c(explain, wrap(sprintf(paste(
        "With pretested participants kept without a pretest (missing_pretest =",
        "\"indicator\"), %s, and gamma is the coefficient of pre_missing. The",
        "bias this implies is derived only when every pretested participant analyzed has",
        "a pretest%s, so it is not given."), if (with_covariates) {
          sprintf(paste("the pretest term and the indicator term are the Pretest x Treatment",
                        "coefficients of regressions of the centered pretest (0 for those",
                        "without one) and of pre_missing on the terms of the model without the",
                        "pretest, the %s included"), .covariate_word(sc))
        } else {
          paste("the pretest term weights each arm's mean pretest minus the center",
                "by its share with a pretest")
        }, if (with_covariates) " and the model has no covariates" else "")))
      next
    }
    explain <- c(explain,
                 paste0(lead, "= -b x (", if (with_covariates) "pretest term" else
                   paste("completers' mean pretest,", pair_text(r$comparison)), ")"),
                 sprintf("%s= %s x %s.", pad, num(-r$slope), factor_num(r$pretest_difference)))
    if (is.finite(r$randomization)) {
      w <- .sensitization_weights(sc, r$comparison)
      shown <- arms[w[arms$condition] != 0, , drop = FALSE]
      shown <- shown[order(-w[shown$condition]), , drop = FALSE]
      where <- if (several) shown$condition else
        ifelse(w[shown$condition] > 0, "the treated arm", "the control arm")
      explain <- c(explain, wrap(sprintf(paste(
        "The pretest difference %s is %s from randomization and %s from selection by arm",
        "(selection shift %s)."
      ), num(r$pretest_difference), num(r$randomization), num(r$selection),
      paste(sprintf("%s in %s", num(shown$shift), where), collapse = ", "))))
    }
  }
  reason <- sc$bias_reason
  bias_text <- NULL
  if (identical(reason, "covariates")) {
    if (!any(is.finite(g$indicator_part))) {
      explain <- c(explain, wrap(sprintf(paste(
        "The pretest term is the Pretest x Treatment coefficient of a regression of the",
        "centered pretest (0 for the unpretested) on the terms of the model without the",
        "pretest, the %s included. Its split into randomization and selection, and the bias",
        "this implies, are derived for the model without covariates, so they are not given."
      ), .covariate_word(sc))))
    }
  } else if (identical(reason, "no_pretested_dropouts")) {
    explain <- c(explain, wrap(paste(
      "No pretested participant without a posttest is in the data, while posttests are",
      "missing in the unpretested groups. The pretested dropouts' rows may have been",
      "removed, so the selection by arm cannot be estimated, and neither it nor the bias",
      "it implies is given. Keep a row for every randomized participant, with the",
      "posttest missing.")))
  } else if (is.null(reason) || identical(reason, "dropouts_without_pretest")) {
    if (identical(reason, "dropouts_without_pretest")) {
      blind <- arm_order[arm_order %in% arms$condition[!is.finite(arms$shift)]]
      where <- if (several) .series_and(blind) else
        .series_and(paste("the", arm_names(blind), "arm"))
      explain <- c(explain, wrap(sprintf(paste(
        "Every pretested participant without a posttest in %s lacks a pretest, so the",
        "data say nothing of their pretests: the selection by arm there cannot be",
        "estimated, and neither the split nor the bias it implies is given%s."
      ), where, if (any(is.finite(g$bias))) " for the comparisons with it" else "")))
    }
    # The interval of each row, or why it is missing; under CR2 the reason
    # is given once, after every comparison's bias. Neither is given when
    # `.sensitization_interval` is "none".
    kind <- .sensitization_interval
    clustered <- identical(sc$interval_reason, "CR2") && !identical(kind, "none")
    cr2_text <- paste("no interval: the fit is clustered (robust = \"CR2\"), and the",
                      "selection shifts' standard errors treat participants as independent")
    interval <- function(r) {
      if (identical(kind, "none")) return(NULL)
      if (clustered) return(if (several) NULL else cr2_text)
      low <- r[[paste0("bias_conf_low_", kind)]]
      high <- r[[paste0("bias_conf_high_", kind)]]
      if (!is.finite(low) || !is.finite(high)) {
        return(paste("no interval:", .bias_interval_missing(r)))
      }
      sprintf("%s%% CI for this bias, %s: %s to %s", pct,
              if (kind == "fixed") "treating b as fixed" else "with b's sampling variance",
              num(low), num(high))
    }
    shown <- which(is.finite(g$bias))
    if (length(shown)) {
      parts <- vapply(shown, function(i) {
        r <- g[i, ]
        within <- interval(r)
        if (several) {
          sprintf("%s for %s (%s outcome SD%s)", num(r$bias), r$comparison, num(r$bias_sd),
                  if (is.null(within)) "" else paste0("; ", within))
        } else {
          sprintf("%s, %s outcome SD%s", num(r$bias), num(r$bias_sd),
                  if (is.null(within)) "" else paste0(" (", within, ")"))
        }
      }, "")
      bias_text <- sprintf(paste(
        "If %s, the adjusted test is off by %s%s; the What Works Clearinghouse (2022, p. 40)",
        "counts %s SD of attrition bias as high."
      ), premise_a, .series_and(parts), if (clustered && several) paste0("; ", cr2_text) else "",
      format(.wwc_attrition_bias))
    }
  }
  c(lines, primary_note, losses, explain, wrap(bias_text), wrap(closing(!is.null(bias_text))))
}

# The weights of comparison `name` of `sensitization_check` (`sc`) over the
# conditions, named by condition.
.sensitization_weights <- function(sc, name) sc$weights[name, ]

# What a print method adds for Pretest x Treatment adjusted and unadjusted
# (issue #143), preceded by an empty line. Nothing for a fit without a
# pretest, or made before #143.
.sensitization_output <- function(x, digits = 3) {
  block <- .sensitization_block(x, digits)
  if (length(block)) cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}
