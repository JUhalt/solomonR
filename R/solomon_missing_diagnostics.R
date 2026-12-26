# The diagnostics of check_solomon_missing() for the pretest effects when
# posttests are missing (issue #135). They follow the decision record's
# section 5, items 1 to 8:
#   1. posttests missing by group, overall and differential attrition
#      between the pretest conditions and between the conditions (What Works
#      Clearinghouse, 2022, p. 40);
#   2. the pretest scores of those lost, for each pretested group (Campbell,
#      1957, pp. 301-302; Campbell & Stanley, 1963/1966, pp. 15-16);
#   3. each pretested condition's selection shift, with its standard error
#      and a Wald test of equal shifts, and, for each comparison, the
#      selection by arm, the bias I it implies for the adjusted Pretest x
#      Treatment of a linear model, and the completers' pretest g (issue
#      #143); the raw comparison of posttest means, with the raw and the
#      adjusted Pretest x Treatment, whenever a posttest is missing;
#   4. the gap between the two centers, b m1 (completers - dropouts), the
#      adjustment of What Works Clearinghouse (2022, eq. H.2, p. 207);
#   5. for each unpretested group, its share lost and the offset the default
#      assumes (the delta line);
#   6. covariates recorded in all groups: loss by covariate within each
#      pretest condition, and their distribution among the participants
#      analyzed;
#   7. pretested participants without a pretest (issue #142; the decision
#      record posted there, section 5): (a) their counts, (b) their
#      posttests beside those of the participants with a pretest, (c) the
#      pretest effects with them kept and dropped, (d) the arm check, and
#      (e) what follows when its test of the observed pretests gives p < .05;
#   8. what cannot be checked: the unpretested groups' losses against
#      baseline (Campbell, 1957, p. 305), and so their selection by arm.
# Item 1 also tests loss by condition, pooled over the pretest conditions,
# with Fisher's test, as a description (Steyn, 2009, step 7; issue #143),
# and item 6 gives the completers' covariate means by condition within
# each pretest condition, with Hedges' g between each treatment and the
# control (Groenwold et al., 2014, p. 1157).
# Items 4 and 5 come from an identity-link fit_solomon_glm() of the data,
# with the default `missing_pretest`, "indicator" (or, when the covariates
# do not allow it, with "drop"); item 7c from one with
# missing_pretest = "indicator", which returns the pretest effects under
# both handlings; the selection by arm and I of item 3 from one with the
# pretest and without the covariates, under HC3 (`sensitization_check`,
# issue #143), with missing_pretest = "drop", because the split and I are
# derived for participants who all have a pretest; the raw comparison of
# items 3 and 7 from one without the pretest; and the rows adjusted for the
# pretest beside it from the fit of item 3, or, when pretested participants
# with a posttest lack a pretest, from that fit under the default handling,
# which analyzes the participants of the raw rows.
# Each fit is wrapped so that
# check_solomon_missing() never fails because the data do not support a
# model. When the fit behind items 4 and 5, or the one behind item 7c,
# fails, the result keeps its error message and the print gives it in their
# place, and item 7c also says when its fits use none of the participants it
# is about (issue #160). A covariate that the model cannot take, one with a name that the
# model reserves or a logical or character matrix column of several
# columns, is not a matter of the data: it stops check_solomon_missing()
# with the error of fit_solomon_glm(), rather than leave out items 4 and 5
# unnoticed (issue #146). Without numeric pretests, where no fit is made,
# a covariate named pre_obs, condition, pre_missing, or log_exposure, names
# that every fit reserves, stops all the same (issues #174 and #142).
# validate_solomon(), which uses only its classification of the missing
# values, skips these diagnostics and their fits.

# A fit for the diagnostics, or NULL when the data do not support one. The
# error on a covariate (.solomon_check_covariates()) is kept and signaled
# again outside tryCatch(), whose handler of other errors would catch it in
# its handler.
.diagnostic_fit <- function(...) .diagnostic_attempt(...)$fit

# The same with the error message of a fit that failed (issue #160): a list
# of the `fit` and the `error`, one of which is NULL.
.diagnostic_attempt <- function(...) {
  fit <- tryCatch(suppressWarnings(fit_solomon_glm(...)), error = identity)
  if (inherits(fit, "solomonR_covariate_error")) stop(fit)
  if (inherits(fit, "error")) return(list(fit = NULL, error = conditionMessage(fit)))
  list(fit = fit, error = NULL)
}

# The sentence the print gives in place of `what`, which a fit that failed
# with the error message `error` would have given (issue #160).
.not_fitted_text <- function(what, error) {
  sprintf("%s: not computed, because the model behind %s could not be fitted to these data: %s",
          what[1], what[2], sub("([^.!?])$", "\\1.", trimws(error)))
}

# Item 1: the attrition of each group and the rates by pretest condition and
# by condition. `condition` is each participant's condition (NA when not
# recorded), `levels` the conditions with the control first. Fisher's exact
# test of loss by pretest condition gives the rule for the statement that the
# loss rates differ (p < .05): a test of rates only, which a choice of the
# package, not of the record, fixes (issue #135).
.missing_attrition <- function(y_post, condition, levels, pretested) {
  lost <- is.na(y_post)
  known <- !is.na(condition) & !is.na(pretested)
  groups <- .pretest_attrition(condition, levels, pretested, y_post, rep(TRUE, length(lost)), 0,
                               c(analyzed = 0, observed = 0), identity = FALSE)$attrition
  share <- function(rows) if (any(rows)) mean(lost[rows]) else NA_real_
  by_pretest <- c(pretested = share(known & pretested %in% 1L),
                  unpretested = share(known & pretested %in% 0L))
  by_condition <- list2DF(list(
    condition = levels,
    n = vapply(levels, function(l) sum(known & condition %in% l), integer(1), USE.NAMES = FALSE),
    posttest_missing = vapply(levels, function(l) sum(known & condition %in% l & lost), integer(1),
                              USE.NAMES = FALSE)
  ))
  by_condition$share <- ifelse(by_condition$n > 0L, by_condition$posttest_missing / by_condition$n,
                               NA_real_)
  tab <- table(factor(pretested[known], levels = c(1L, 0L)),
               factor(lost[known], levels = c(FALSE, TRUE)))
  p <- if (all(dim(tab) == 2L) && all(rowSums(tab) > 0) && all(colSums(tab) > 0)) {
    stats::fisher.test(tab)$p.value
  } else {
    NA_real_
  }
  # Loss by condition, pooled over the pretest conditions (issue #143): a
  # description, as Steyn's (2009) step 7 tests rates by treatment.
  by_arm <- table(factor(condition[known], levels = levels),
                  factor(lost[known], levels = c(FALSE, TRUE)))
  by_arm <- by_arm[rowSums(by_arm) > 0, , drop = FALSE]
  condition_p <- if (nrow(by_arm) >= 2L && all(colSums(by_arm) > 0)) {
    .loss_by_level_test(by_arm)
  } else {
    structure(NA_real_, test = NA_character_)
  }
  list(
    groups = groups,
    overall = share(known),
    by_pretest = by_pretest,
    pretest_difference = by_pretest[["pretested"]] - by_pretest[["unpretested"]],
    by_condition = by_condition,
    condition_difference = if (any(is.finite(by_condition$share))) {
      diff(range(by_condition$share, na.rm = TRUE))
    } else {
      NA_real_
    },
    p.value = p,
    differ = isTRUE(p < .05),
    condition_p.value = as.numeric(condition_p),
    condition_test = attr(condition_p, "test")
  )
}

# Items 2 and 3: in each pretested condition, the mean pretest of the
# participants with and without a posttest, and the selection shift: the
# mean pretest of those with a posttest minus that of every participant with
# a pretest. Its standard error comes from its influence function,
# R_i (x_i - mean_with) N / n - (x_i - mean_all) over the N participants
# with a pretest, n of them with a posttest (R_i = 1), as for any smooth
# function of means (Stefanski & Boos, 2002): the sum of its squares over
# N (N - 1). A condition that lost no posttest has a shift of exactly 0,
# with no sampling error.
#
# The shifts "differ" when a Wald test of equal shifts gives p < .05: the
# differences from the first condition's shift, with their covariance (the
# conditions hold different participants), in a chi-square statistic whose
# degrees of freedom are the rank of that covariance, so that conditions
# without error enter as the known value 0. The rule is the package's (the
# decision record on issue #135 leaves it open); its rate when every
# condition loses by the same rule is checked in
# tools/pretest-center-check.R (part 8). Being a ratio of a shift to its
# standard error, it does not depend on the units of the pretest.
.missing_pretest_scores <- function(y_post, y_pre, condition, levels, pretested) {
  lost <- is.na(y_post)
  rows <- lapply(levels, function(l) {
    member <- pretested %in% 1L & condition %in% l & !is.na(y_pre)
    with_post <- member & !lost
    without <- member & lost
    m <- function(v) if (any(v)) mean(y_pre[v]) else NA_real_
    N <- sum(member)
    n <- sum(with_post)
    se <- NA_real_
    if (n > 0L && N > 1L) {
      x <- y_pre[member]
      r <- !lost[member]
      influence <- r * (x - mean(x[r])) * N / n - (x - mean(x))
      se <- sqrt(sum(influence^2) / (N * (N - 1)))
    }
    list(condition = l, n = N, mean_all = m(member),
         n_with = n, mean_with = m(with_post),
         n_without = sum(without), mean_without = m(without), shift_se = se)
  })
  scores <- list2DF(lapply(stats::setNames(names(rows[[1]]), names(rows[[1]])), function(nm) {
    unlist(lapply(rows, `[[`, nm), use.names = FALSE)
  }))
  scores$difference <- scores$mean_without - scores$mean_with
  scores$shift <- ifelse(scores$n_with > 0L, scores$mean_with - scores$mean_all, NA_real_)
  scores <- scores[c(setdiff(names(scores), "shift_se"), "shift_se")]
  test <- .shift_test(scores$shift, scores$shift_se)
  list(scores = scores, test = test, differ = isTRUE(test[["p.value"]] < .05))
}

# The Wald test of equal selection shifts `shift` with standard errors `se`
# (independent estimates): `statistic`, `df`, and `p.value`, NA when fewer
# than two conditions have a shift or none has sampling error.
.shift_test <- function(shift, se) {
  keep <- is.finite(shift) & is.finite(se)
  none <- c(statistic = NA_real_, df = NA_real_, p.value = NA_real_)
  if (sum(keep) < 2L) return(none)
  shift <- shift[keep]
  v <- se[keep]^2
  d <- shift[-1] - shift[1]
  V <- diag(v[-1], nrow = length(d)) + v[1]
  e <- eigen(V, symmetric = TRUE)
  rank <- e$values > 1e-10 * max(e$values)
  if (!any(rank)) return(none)
  z <- crossprod(e$vectors[, rank, drop = FALSE], d)
  statistic <- sum(z^2 / e$values[rank])
  df <- sum(rank)
  c(statistic = statistic, df = df,
    p.value = stats::pchisq(statistic, df, lower.tail = FALSE))
}

# Fisher's test of loss by level, for a table of levels by posttest
# observed and missing: the exact test for two levels, and for more a
# p-value simulated from 10,000 tables with the same margins, under a fixed
# seed that leaves the user's random-number stream as it was, because the
# exact test of a larger table can exhaust its workspace at ordinary sample
# sizes. The choice is the package's; no source fixes one. A failure gives
# NA. Returns the p-value with the test used as its "test" attribute.
.loss_by_level_test <- function(tab) {
  exact <- nrow(tab) == 2L
  p <- tryCatch(
    if (exact) {
      stats::fisher.test(tab)$p.value
    } else {
      withr::with_seed(135, stats::fisher.test(tab, simulate.p.value = TRUE, B = 10000)$p.value)
    },
    error = function(e) NA_real_
  )
  structure(p, test = if (exact) "exact" else "simulated")
}

# The covariates of item 6, one variable for each table. A matrix column of
# several columns, such as cbind(age, z), is one covariate for each of its
# columns, as in the model, and is named as glm() names them, by the column
# followed by each column's name or position (.covariate_names(); issue
# #159). As one covariate, its table counted each participant once for each
# column and mixed the columns' values. A matrix of one column stays as it
# is. `covariates` is a data frame or NULL.
.covariate_variables <- function(covariates) {
  if (is.null(covariates)) return(NULL)
  columns <- lapply(names(covariates), function(name) {
    v <- covariates[[name]]
    if (!is.matrix(v) || ncol(v) == 1L) return(stats::setNames(list(v), name))
    stats::setNames(lapply(seq_len(ncol(v)), function(j) as.vector(v[, j])),
                    .covariate_names(covariates, name))
  })
  list2DF(unlist(columns, recursive = FALSE), nrow = nrow(covariates))
}

# Item 6: for each covariate, loss by covariate within each pretest
# condition, and its distribution among the participants with a posttest.
# A covariate with more than two distinct numbers is summarized by its mean
# among those with and those without a posttest; any other is taken by its
# levels, with Fisher's test of loss by level in each pretest condition
# (.loss_by_level_test()).
.missing_covariates <- function(covariates, y_post, condition, pretested) {
  if (is.null(covariates) || !ncol(covariates)) return(NULL)
  lost <- is.na(y_post)
  known <- !is.na(condition) & !is.na(pretested)
  out <- lapply(seq_along(covariates), function(j) {
    v <- covariates[[j]]
    numeric <- is.numeric(v) && length(unique(v[!is.na(v)])) > 2L
    if (numeric) {
      return(list2DF(lapply(list(
        pretested = c(1L, 0L),
        n_with = vapply(c(1L, 0L), function(p) sum(known & pretested == p & !lost & !is.na(v)), 1L),
        mean_with = vapply(c(1L, 0L), function(p) {
          r <- known & pretested == p & !lost & !is.na(v)
          if (any(r)) mean(v[r]) else NA_real_
        }, 1),
        n_without = vapply(c(1L, 0L), function(p) sum(known & pretested == p & lost & !is.na(v)), 1L),
        mean_without = vapply(c(1L, 0L), function(p) {
          r <- known & pretested == p & lost & !is.na(v)
          if (any(r)) mean(v[r]) else NA_real_
        }, 1)
      ), identity)))
    }
    v <- as.character(v)
    # The levels are listed in the C locale's order in every session
    # (.sort_c()), as the data have them, so that the tables the simulated
    # p-value draws under its fixed seed do not depend on the collation in
    # force (issue #179).
    levels <- .sort_c(v)
    rows <- expand.grid(level = levels, pretested = c(1L, 0L), stringsAsFactors = FALSE)
    rows <- rows[, c("pretested", "level")]
    rows$n <- mapply(function(p, l) sum(known & pretested == p & v %in% l), rows$pretested, rows$level)
    rows$posttest_missing <- mapply(function(p, l) sum(known & pretested == p & v %in% l & lost),
                                    rows$pretested, rows$level)
    rows$share <- ifelse(rows$n > 0L, rows$posttest_missing / rows$n, NA_real_)
    rows$analyzed_share <- mapply(function(p, l) {
      analyzed <- known & pretested == p & !lost & !is.na(v)
      if (any(analyzed)) mean(v[analyzed] == l) else NA_real_
    }, rows$pretested, rows$level)
    tests <- lapply(c(1L, 0L), function(p) {
      r <- known & pretested == p & !is.na(v)
      tab <- table(factor(v[r], levels = levels), factor(lost[r], levels = c(FALSE, TRUE)))
      tab <- tab[rowSums(tab) > 0, , drop = FALSE]
      if (nrow(tab) >= 2L && all(colSums(tab) > 0)) {
        .loss_by_level_test(tab)
      } else {
        structure(NA_real_, test = NA_character_)
      }
    })
    at <- match(rows$pretested, c(1L, 0L))
    rows$p.value <- vapply(tests, as.numeric, 1)[at]
    rows$test <- vapply(tests, attr, "", "test")[at]
    rownames(rows) <- NULL
    rows
  })
  stats::setNames(out, names(covariates))
}

# Item 6 by condition (issue #143; the decision record posted there,
# section 5): for each covariate, its distribution among the participants
# with a posttest in each treatment condition within each pretest
# condition, the second baseline table of Groenwold et al. (2014, p.
# 1157). In the unpretested groups it is the only check on selection by
# arm. A covariate with more than two distinct numbers is summarized by its
# mean and standard deviation, with Hedges' g of each treatment against the
# control (What Works Clearinghouse, 2022, eqs. E.1-E.3, p. 162); any other
# by the share at each level, in the C locale's order (.sort_c()). One
# table for each covariate; NULL without covariates.
.missing_covariates_by_condition <- function(covariates, y_post, condition, levels, pretested) {
  if (is.null(covariates) || !ncol(covariates)) return(NULL)
  kept <- !is.na(y_post) & !is.na(condition) & !is.na(pretested)
  out <- lapply(seq_along(covariates), function(j) {
    v <- covariates[[j]]
    numeric <- is.numeric(v) && length(unique(v[!is.na(v)])) > 2L
    cells <- expand.grid(condition = levels, pretested = c(1L, 0L), stringsAsFactors = FALSE)
    cells <- cells[c("pretested", "condition")]
    if (numeric) {
      v <- as.numeric(v)
      values <- function(p, l) v[kept & pretested == p & condition %in% l & !is.na(v)]
      cells$n <- mapply(function(p, l) length(values(p, l)), cells$pretested, cells$condition)
      cells$mean <- mapply(function(p, l) {
        x <- values(p, l)
        if (length(x)) mean(x) else NA_real_
      }, cells$pretested, cells$condition)
      cells$sd <- mapply(function(p, l) {
        x <- values(p, l)
        if (length(x) > 1L) stats::sd(x) else NA_real_
      }, cells$pretested, cells$condition)
      g <- t(mapply(function(p, l) {
        none <- c(lower = NA_real_, g = NA_real_, upper = NA_real_)
        if (l == levels[1]) return(none)
        a <- values(p, l)
        b <- values(p, levels[1])
        if (length(a) < 2L || length(b) < 2L || stats::sd(c(a - mean(a), b - mean(b))) == 0) {
          return(none)
        }
        hedges_g_ci(mean(a), mean(b), stats::sd(a), stats::sd(b), length(a), length(b))
      }, cells$pretested, cells$condition))
      cells$g <- unname(g[, "g"])
      cells$g_conf_low <- unname(g[, "lower"])
      cells$g_conf_high <- unname(g[, "upper"])
      rownames(cells) <- NULL
      return(cells)
    }
    v <- as.character(v)
    lv <- .sort_c(v)
    rows <- merge(cells, data.frame(level = lv, stringsAsFactors = FALSE), by = NULL)
    rows <- rows[order(-rows$pretested, match(rows$condition, levels), match(rows$level, lv)),
                 c("pretested", "condition", "level")]
    rows$analyzed_share <- mapply(function(p, l, lev) {
      r <- kept & pretested == p & condition %in% l & !is.na(v)
      if (any(r)) mean(v[r] == lev) else NA_real_
    }, rows$pretested, rows$condition, rows$level)
    rownames(rows) <- NULL
    rows
  })
  stats::setNames(out, names(covariates))
}

# Items 7a and 7b: the pretested participants of each condition by the
# scores they have, and the posttests of those without a pretest beside
# those of the participants with both scores (issue #142).
# - 7a, the counts: a posttest and no pretest (`n_without_pretest`), both
#   scores (`n_with_pretest`), a pretest and no posttest (`n_pretest_only`),
#   and neither (`n_neither`), as CONSORT asks for the numbers analyzed
#   (Moher et al., 2010, item 16; Hopewell et al., 2025, item 26).
# - 7b, among those with a posttest: the mean posttest without and with a
#   pretest, their `difference` (without minus with), its Welch standard
#   error, and Welch's (1947) t test. The difference is what dropping
#   assumes to be zero for the pretest effects; comparing those with
#   observed and missing data is what Hopewell et al. (2025, Box 8) and
#   Bell et al. (2013, p. 2) ask for. `share` is the share without a pretest
#   among the condition's pretested participants with a posttest, and
#   `observable` that share times the difference with minus without, the
#   part of what dropping adds to the condition's pretest effect that the
#   data show (identity (ii) of the decision record).
# The test needs two participants of each kind, with some spread.
.missing_pretests <- function(y_post, y_pre, condition, levels, pretested) {
  has_post <- !is.na(y_post)
  rows <- lapply(levels, function(l) {
    assigned <- pretested %in% 1L & condition %in% l
    member <- assigned & has_post
    none <- member & is.na(y_pre)
    both <- member & !is.na(y_pre)
    welch <- c(std.error = NA_real_, statistic = NA_real_, df = NA_real_, p.value = NA_real_)
    if (sum(none) > 1L && sum(both) > 1L &&
        stats::sd(y_post[none]) + stats::sd(y_post[both]) > 0) {
      test <- stats::t.test(y_post[none], y_post[both], var.equal = FALSE)
      welch <- c(std.error = unname(test$stderr), statistic = unname(test$statistic),
                 df = unname(test$parameter), p.value = test$p.value)
    }
    mean_without <- if (any(none)) mean(y_post[none]) else NA_real_
    mean_with <- if (any(both)) mean(y_post[both]) else NA_real_
    share <- if (any(member)) sum(none) / sum(member) else NA_real_
    list(condition = l, n_without_pretest = sum(none), mean_without_pretest = mean_without,
         n_with_pretest = sum(both), mean_with_pretest = mean_with,
         n_pretest_only = sum(assigned & !has_post & !is.na(y_pre)),
         n_neither = sum(assigned & !has_post & is.na(y_pre)),
         difference = mean_without - mean_with, std.error = welch[["std.error"]],
         statistic = welch[["statistic"]], df = welch[["df"]], p.value = welch[["p.value"]],
         share = share, observable = share * (mean_with - mean_without))
  })
  list2DF(lapply(stats::setNames(names(rows[[1]]), names(rows[[1]])), function(nm) {
    unlist(lapply(rows, `[[`, nm), use.names = FALSE)
  }))
}

# All the diagnostics, as elements of check_solomon_missing()'s result.
# `treat` and `control` are as the user gave them, for the internal fits;
# `condition` names each participant's condition and `levels` the
# conditions, the control first.
.missing_diagnostics <- function(y_post, treat, control, condition, levels, pretested, y_pre,
                                 covariates) {
  # Without numeric pretests no fit is made, so pre_obs and condition, the
  # names that issue #174 reserved in every fit, pre_missing, which issue
  # #142 reserved, and log_exposure, which every fit reserves with or
  # without an exposure, are checked here: a covariate of any of these
  # names stops with a pretest or without. The other names that a fit
  # reserves, y, treat, and pretested, are kept here, as before. With
  # numeric pretests, the fit checks every name it reserves.
  if (!is.numeric(y_pre)) {
    reserved <- c(.solomon_reserved_names, "log_exposure")
    .solomon_check_names(covariates, reserved, paste0(
      "fit_solomon_glm() reserves the names ", .series_and(reserved),
      " in every fit, with a pretest or without."
    ))
  }
  attrition <- .missing_attrition(y_post, condition, levels, pretested)
  # The fits below take `covariates` as given; the tables take one variable
  # each (issue #159).
  columns <- .covariate_variables(covariates)
  out <- list(
    attrition = attrition,
    pretest_scores = NULL,
    selection_test = NULL,
    selection_differ = NULL,
    gap = NULL,
    unpretested = NULL,
    covariates = .missing_covariates(columns, y_post, condition, pretested),
    covariates_by_condition = .missing_covariates_by_condition(columns, y_post, condition,
                                                               levels, pretested),
    selection_by_arm = NULL,
    selection_bias_reason = NULL,
    missing_pretest = NULL,
    missing_pretest_effects = NULL,
    missing_pretest_arm_check = NULL,
    raw_pretest_effects = NULL,
    raw_treatment_pretested = NULL,
    raw_sensitization = NULL,
    unverifiable = attrition$groups$posttest_missing[attrition$groups$pretested == 0L] > 0L
  )
  out$unverifiable <- any(out$unverifiable)
  # The checks on the pretest need numeric scores; the classification of
  # the missing values above does not.
  if (is.null(y_pre) || !is.numeric(y_pre)) return(out)

  scores <- .missing_pretest_scores(y_post, y_pre, condition, levels, pretested)
  out$pretest_scores <- scores$scores
  out$selection_test <- scores$test
  out$selection_differ <- scores$differ
  out$missing_pretest <- .missing_pretests(y_post, y_pre, condition, levels, pretested)
  any_kept <- sum(out$missing_pretest$n_without_pretest) > 0L
  lost_any <- sum(attrition$groups$posttest_missing) > 0L

  # Item 3, the selection by arm and the bias it implies (issue #143), for
  # each comparison of a treatment with the control, from a fit on the
  # identity link with the pretest, without the covariates, under HC3:
  # check_solomon_missing() takes no family, so I is that of a linear
  # model of `y_post`. The selection is also given in units of the pooled
  # SD of every observed pretest in the two arms compared, and the
  # completers' pretest difference as Hedges' g, with the bands of What
  # Works Clearinghouse (2022, Table 10, p. 54) as descriptions. No test
  # decides what is shown. The fit drops the pretested participants without
  # a pretest, whatever the default handling: with them kept the gap has
  # another form, and neither its split nor I is given (issues #142 and
  # #143).
  lin <- .diagnostic_fit(y_post, treat, pretested, y_pre, control = control,
                         missing_pretest = "drop")
  sc <- if (!is.null(lin)) lin$sensitization_check
  if (!is.null(sc) && !is.null(sc$gap)) {
    g <- sc$gap
    pooled <- vapply(g$comparison, function(name) {
      w <- sc$weights[name, ]
      pair <- levels[match(.comparison_pair(w), names(w))]
      if (length(pair) != 2L) return(NA_real_)
      a <- y_pre[pretested %in% 1L & condition %in% pair[1] & !is.na(y_pre)]
      b <- y_pre[pretested %in% 1L & condition %in% pair[2] & !is.na(y_pre)]
      if (length(a) < 2L || length(b) < 2L) return(NA_real_)
      sqrt(((length(a) - 1) * stats::var(a) + (length(b) - 1) * stats::var(b)) /
             (length(a) + length(b) - 2))
    }, numeric(1))
    columns <- c("comparison", "selection", "slope", "slope_se", "bias", "bias_se_fixed",
                 "bias_conf_low_fixed", "bias_conf_high_fixed", "bias_se_delta",
                 "bias_conf_low_delta", "bias_conf_high_delta", "sd_posttest", "bias_sd", "g",
                 "g_conf_low", "g_conf_high")
    selection <- g[columns]
    # The comparisons are named by the conditions of this result, so that a
    # two-level factor and a 0/1 treatment give the same labels.
    selection$comparison <- vapply(g$comparison, function(name) {
      w <- sc$weights[name, ]
      pair <- levels[match(.comparison_pair(w), names(w))]
      if (length(pair) == 2L) paste(pair[1], "vs", pair[2]) else name
    }, "", USE.NAMES = FALSE)
    selection$selection_sd <- g$selection / unname(pooled)
    selection$g_band <- ifelse(!is.finite(g$g), NA_character_,
                               ifelse(abs(g$g) <= 0.05, "0.05 or less",
                                      ifelse(abs(g$g) <= 0.25, "above 0.05 to 0.25",
                                             "above 0.25")))
    selection <- selection[c("comparison", "selection", "selection_sd",
                             setdiff(columns, c("comparison", "selection")), "g_band")]
    rownames(selection) <- NULL
    out$selection_by_arm <- selection
    out$selection_bias_reason <- sc$bias_reason
  }

  # Item 7d, the arm check, among the pretested participants with a
  # posttest. Its test of the observed pretests passed rule R3 of the
  # validation study of issue #142, so what follows from it, item 7e, is
  # printed (.missing_pretest_lines()).
  if (any_kept) {
    analyzed <- pretested %in% 1L & !is.na(condition) & !is.na(y_post)
    out$missing_pretest_arm_check <- .missing_pretest_arm_check(
      y_pre[analyzed], condition[analyzed], levels
    )
  }

  # Items 4 and 5, on the identity link, with the covariates, under the
  # default handling of the pretested participants without a pretest. Under
  # "indicator" the gap between the centers has the share of the pretested
  # participants in the model who have a pretest as a factor (`share`).
  # When each of those participants has a level of a covariate that only
  # they have, the levels repeat the indicator and that fit cannot be made.
  # Neither item needs them, so both then come from the fit without them,
  # which `gap` records in its attribute `missing_pretest` and the print says.
  # When that fit fails as well, or there are no such participants, the
  # element `gap_error` says why (issue #160).
  attempt <- .diagnostic_attempt(y_post, treat, pretested, y_pre, covariates = covariates,
                                 robust = "none", control = control)
  without_them <- is.null(attempt$fit) && any_kept
  if (without_them) {
    attempt <- .diagnostic_attempt(y_post, treat, pretested, y_pre, covariates = covariates,
                                   robust = "none", control = control, missing_pretest = "drop")
  }
  fit <- attempt$fit
  out$gap_error <- attempt$error
  s <- if (!is.null(fit)) fit$pretest_sensitivity
  if (!is.null(s)) {
    out$gap <- c(slope = s$slope, m1 = s$m1, analyzed = s$pretest_means[["analyzed"]],
                 not_analyzed = s$pretest_means[["not_analyzed"]],
                 gap = s$difference$difference[1], predicted = s$predicted)
    if (.has_missing_indicator(fit)) out$gap[["share"]] <- 1 - fit$missing_pretest_share
    if (without_them) attr(out$gap, "missing_pretest") <- "drop"
    unpretested <- attrition$groups[attrition$groups$pretested == 0L,
                                    c("condition", "n", "posttest_missing"), drop = FALSE]
    # The fit's conditions come in the same order, the control first, but a
    # four-group fit names them by `control` when it was given, so they are
    # matched by position.
    position <- if (nrow(s$delta) == nrow(unpretested)) seq_len(nrow(unpretested)) else
      match(unpretested$condition, s$delta$condition)
    unpretested$m0 <- s$delta$m0[position]
    unpretested$delta <- s$delta$delta[position]
    rownames(unpretested) <- NULL
    out$unpretested <- unpretested
  }

  # Item 7c: the pretest effects with the pretested participants without a
  # pretest kept (the missing-indicator method) and dropped, and their
  # difference, from a fit on the identity link with the covariates. When it
  # fails, as when no participant of a pretested group has both scores, the
  # element `missing_pretest_effects_error` says why (issue #160). It does so
  # too when only the fit without them stops, as when a covariate has one
  # value among the others: the dropped effects are then NA. When all
  # of them also lack a covariate, the fit keeps none of them, so there is
  # nothing to compare, and `missing_pretest_effects_reason` says that.
  if (any_kept) {
    handled <- function(handling) {
      .diagnostic_attempt(y_post, treat, pretested, y_pre, covariates = covariates,
                          robust = "none", control = control, missing_pretest = handling)
    }
    attempt <- handled("indicator")
    error <- attempt$error
    if (!is.null(attempt$fit)) {
      # Assigned only when there is one: assigning NULL would remove the
      # element, and `$` would then return one whose name begins the same.
      effects <- attempt$fit$missing_pretest_sensitivity$effects
      if (is.null(effects)) {
        out$missing_pretest_effects_reason <- "covariates_missing"
      } else {
        # Where fit_solomon_glm(missing_pretest = "drop") stops, there are no
        # effects with them dropped, although the comparison of the first fit
        # can have numbers, from a model without the term that stops it.
        error <- handled("drop")$error
        if (!is.null(error)) effects[c("dropped", "difference")] <- NA_real_
        out$missing_pretest_effects <- effects
      }
    }
    out$missing_pretest_effects_error <- error
  }

  # Items 3 and 7: the raw comparison of posttest means in each condition,
  # from a fit without the pretest, whenever a posttest is missing or
  # pretested participants lack a pretest. No test decides it: the gate of
  # issue #135, the Wald test of equal shifts, was removed by issue #143.
  # The raw Pretest x Treatment of each comparison is given beside the one
  # adjusted for the pretest (from the fit of item 3). When pretested
  # participants with a posttest lack a pretest, the adjusted row comes from
  # the default handling, which keeps them, as the raw row does, and
  # Treatment | pretested is given in the same way, because the arm check
  # bears on both (item 7e of the decision record on issue #142).
  if (lost_any || any_kept) {
    raw <- .diagnostic_fit(y_post, treat, pretested, control = control)
    adjusted_fit <- if (any_kept) {
      .diagnostic_fit(y_post, treat, pretested, y_pre, control = control)
    } else {
      lin
    }
    sc <- if (!is.null(adjusted_fit)) adjusted_fit$sensitization_check
    if (!is.null(raw)) {
      e <- raw$effects
      keys <- intersect("comparison", names(e))
      out$raw_pretest_effects <- e[e$contrast %in% .solomon_pretest_order,
                                   c(keys, .solomon_effect_columns), drop = FALSE]
      rownames(out$raw_pretest_effects) <- NULL
      raw_rows <- e[e$contrast == "Pretest x Treatment", c(keys, .solomon_effect_columns),
                    drop = FALSE]
      raw_rows <- data.frame(analysis = rep("raw", nrow(raw_rows)), raw_rows,
                             stringsAsFactors = FALSE)
      if (!is.null(sc)) {
        adjusted <- sc$estimates[sc$estimates$analysis == "adjusted",
                                 c("comparison", .solomon_effect_columns), drop = FALSE]
        if (!length(keys)) adjusted$comparison <- NULL
        adjusted <- data.frame(analysis = rep("adjusted", nrow(adjusted)), adjusted,
                               stringsAsFactors = FALSE)
        raw_rows <- rbind(adjusted[names(raw_rows)], raw_rows)
      }
      out$raw_sensitization <- .effects_table(raw_rows, keys = c(keys, "analysis"))
      if (any_kept) {
        treatment_rows <- function(fit, analysis) {
          if (is.null(fit)) return(NULL)
          r <- fit$effects[fit$effects$contrast == "Treatment | pretested",
                           c(keys, .solomon_effect_columns), drop = FALSE]
          data.frame(analysis = rep(analysis, nrow(r)), r, stringsAsFactors = FALSE)
        }
        out$raw_treatment_pretested <- .effects_table(
          rbind(treatment_rows(adjusted_fit, "adjusted"), treatment_rows(raw, "raw")),
          keys = c(keys, "analysis")
        )
      }
    }
  }
  out
}

# The lines of item 7, "Pretested participants without a pretest" (issue
# #142), for .missing_diagnostic_lines(): the heading, indented by two
# spaces, and under it, indented by four, the counts (7a), the posttests
# (7b), the pretest effects kept and dropped (7c), the arm check (7d), and,
# when its test of the observed pretests flags a comparison
# (.arm_check_flagged()), what may be biased and what is not (7e). Nothing
# when no pretested participant with a posttest lacks a pretest.
.missing_pretest_lines <- function(x, digits = 2) {
  mp <- x$missing_pretest
  if (is.null(mp) || !sum(mp$n_without_pretest)) return(character(0))
  num <- function(v) formatC(v, format = "f", digits = digits)
  wrap <- function(text) strwrap(text, width = 80, indent = 4, exdent = 4)
  lines <- "  Pretested participants without a pretest (see ?fit_solomon_glm)"
  # 7a.
  lines <- c(lines, wrap(sprintf(paste(
    "Pretested participants with both scores, a posttest only, a pretest only, and neither:",
    "%s. fit_solomon_glm() keeps those with a posttest only under missing_pretest =",
    "\"indicator\", the default of linear, logistic, and Poisson fits, and leaves them out",
    "under \"drop\"."
  ), paste(sprintf("%s %d, %d, %d, and %d", mp$condition, mp$n_with_pretest, mp$n_without_pretest,
                   mp$n_pretest_only, mp$n_neither), collapse = "; "))))
  # 7b.
  shown <- mp[mp$n_without_pretest > 0L, , drop = FALSE]
  test <- ifelse(
    is.finite(shown$p.value),
    sprintf("; difference %s, SE %s, Welch t(%s) = %s, %s", num(shown$difference),
            num(shown$std.error), formatC(shown$df, format = "f", digits = 1),
            formatC(shown$statistic, format = "f", digits = 2),
            vapply(shown$p.value, .apa_p, "", md = FALSE)),
    sprintf("; difference %s", num(shown$difference))
  )
  lines <- c(lines, wrap(sprintf(paste(
    "Mean posttest without and with a pretest: %s. Dropping them assumes that these means",
    "are equal in each pretested condition; otherwise the pretest effects of \"drop\" are off",
    "by about the share without a pretest times the difference (p < .05 is the package's",
    "rule, and no source fixes a level)."
  ), paste(sprintf("%s %s (%d) and %s (%d)%s", shown$condition, num(shown$mean_without_pretest),
                   shown$n_without_pretest, num(shown$mean_with_pretest), shown$n_with_pretest,
                   test), collapse = "; "))))
  # 7c.
  e <- x$missing_pretest_effects
  if (!is.null(e)) {
    lines <- c(lines, wrap(paste0(
      "Pretest effects with them kept (missing-indicator method; Groenwold et al., 2012; ",
      "identity link", if (is.null(x$covariates)) "" else ", with the covariates",
      ") and dropped:"
    )), .handling_table(e, digits + 1L, indent = "      "))
    # The error beside a table is that of the model without them.
    if (!is.null(x$missing_pretest_effects_error)) {
      lines <- c(lines, wrap(.not_fitted_text(
        c("Pretest effects with them dropped", "them"), x$missing_pretest_effects_error
      )))
    }
  } else if (!is.null(x$missing_pretest_effects_error)) {
    lines <- c(lines, wrap(.not_fitted_text(
      c("Pretest effects with them kept and dropped", "them"), x$missing_pretest_effects_error
    )))
  } else if (identical(x$missing_pretest_effects_reason, "covariates_missing")) {
    lines <- c(lines, wrap(paste(
      "Pretest effects with them kept and dropped: not computed, because every one of them",
      "also lacks a covariate, so a fit with the covariates leaves them out under either",
      "handling."
    )))
  }
  # 7d.
  a <- x$missing_pretest_arm_check
  if (!is.null(a)) {
    arm <- function(r) {
      names <- strsplit(r$comparison, " vs ", fixed = TRUE)[[1]]
      sprintf(paste0(
        "%s against %s, pretests missing %s and %s%s; mean observed pretest %s and %s%s"),
        names[1], names[2], .pct(r$share_treatment), .pct(r$share_control),
        if (is.finite(r$fisher_p)) {
          paste0(" (Fisher's exact test, ", .apa_p(r$fisher_p, md = FALSE), ")")
        } else {
          ""
        },
        num(r$mean_treatment), num(r$mean_control),
        if (is.finite(r$p.value)) {
          sprintf(" (Hedges' g = %s; Welch t(%s) = %s, %s)", num(r$g),
                  formatC(r$df, format = "f", digits = 1),
                  formatC(r$statistic, format = "f", digits = 2), .apa_p(r$p.value, md = FALSE))
        } else {
          ""
        })
    }
    lines <- c(lines, wrap(sprintf(paste(
      "Arm check: %s. Keeping them assumes that losing the pretest did not depend on the",
      "treatment condition. A difference between the conditions' observed pretests is what",
      "would bias the kept analysis (Kayembe et al., 2020, sec. 5); a difference in the rates",
      "alone does not when the loss is not selective."
    ), paste(vapply(seq_len(nrow(a)), function(i) arm(a[i, ]), ""), collapse = "; "))))
    # 7e.
    flagged <- .arm_check_flagged(a)
    if (length(flagged)) {
      lines <- c(lines, wrap(sprintf(paste(
        "The conditions' observed pretests differ (%sp < .05, the package's rule), so the",
        "conditions may have lost pretests differently in relation to baseline. Treatment |",
        "pretested and Pretest x Treatment may then be biased in the default fit, which keeps",
        "these participants (Zhao & Ding, 2024, Prop. S3). The fit with missing_pretest =",
        "\"drop\" is right for both if the loss depended only on the pretest and the condition",
        "(Carpenter & Smuk, 2021, Table 2). A fit without the pretest is not biased by the loss",
        "of pretests in any contrast (Zhao & Ding, 2024, sec. 7.4): it gives the raw rows below."
      ), if (nrow(a) > 1L) paste0(paste(flagged, collapse = "; "), "; ") else "")))
    } else if (any(is.finite(a$p.value))) {
      scope <- .arm_check_scope(a)
      lines <- c(lines, wrap(sprintf(paste(
        "The observed pretests do not differ by this test%s (p < .05 is the package's rule)%s.",
        "That does not show that the loss did not depend on the condition; see",
        "?check_solomon_missing."
      ), scope[["tested"]], scope[["untested"]])))
    }
  }
  lines
}

# The table of the pretest effects with the pretested participants without
# a pretest kept and dropped, and their difference, from the `effects` of
# `missing_pretest_sensitivity` (`e`), as lines indented by `indent`. An
# infinite effect is printed as "-Inf" or "Inf", and one that is not
# available as "NA".
.handling_table <- function(e, digits, indent = "  ") {
  value <- function(v) ifelse(is.na(v), "NA", ifelse(is.finite(v), .center_num(v, digits),
                                                     ifelse(v < 0, "-Inf", "Inf")))
  cols <- list(.center_labels(e), value(e$kept), value(e$dropped), value(e$difference))
  heads <- c("", "kept", "dropped", "difference")
  widths <- mapply(function(h, v) max(nchar(h), nchar(v)), heads, cols)
  row <- function(values) {
    paste0(indent, paste(c(sprintf("%-*s", widths[1], values[1]),
                           sprintf("%*s", widths[-1], values[-1])), collapse = "   "))
  }
  c(row(heads), vapply(seq_along(cols[[1]]), function(i) row(vapply(cols, `[`, "", i)), ""))
}

# The lines print.solomon_missing() adds for the diagnostics, indented by
# two spaces. Nothing when no posttest is missing and no pretested
# participant lacks a pretest.
.missing_diagnostic_lines <- function(x, digits = 2) {
  a <- x$attrition
  if (is.null(a)) return(character(0))
  lost <- sum(a$groups$posttest_missing)
  no_pretest <- if (is.null(x$missing_pretest)) 0L else sum(x$missing_pretest$n_without_pretest)
  if (!lost && !no_pretest) return(character(0))
  num <- function(v) formatC(v, format = "f", digits = digits)
  # A factor of a printed product or difference: in parentheses when
  # negative, as in "0.43 - (-0.61)".
  factor_num <- function(v) ifelse(v < 0, paste0("(", num(v), ")"), num(v))
  wrap <- function(text, indent = 2, exdent = indent) {
    strwrap(text, width = 80, indent = indent, exdent = exdent)
  }
  lines <- "Missing posttests and the pretest effects (see ?fit_solomon_glm)"
  if (lost) {
    by_condition <- a$by_condition
    # Loss by condition, pooled over the pretest conditions, is tested as
    # a description (issue #143); results made before it have no test.
    condition_p <- .null_na(a$condition_p.value)
    condition_test <- if (!is.finite(condition_p)) {
      ""
    } else if (identical(a$condition_test, "simulated")) {
      paste0("; Fisher's test of loss by condition, p-value simulated from 10,000 tables, ",
             .apa_p(condition_p, md = FALSE))
    } else {
      paste0("; Fisher's exact test of loss by condition, ", .apa_p(condition_p, md = FALSE))
    }
    lines <- c(lines, wrap(sprintf(paste(
      "Posttests missing: %s overall; pretested %s, unpretested %s (a difference of %s",
      "points%s); by condition, %s (the largest difference %s points%s)."
    ), .pct(a$overall), .pct(a$by_pretest[["pretested"]]), .pct(a$by_pretest[["unpretested"]]),
    formatC(100 * a$pretest_difference, format = "f", digits = 1),
    if (is.finite(a$p.value)) paste0("; Fisher's exact test, ", .apa_p(a$p.value, md = FALSE)) else "",
    .series_and(sprintf("%s %s", by_condition$condition, .pct(by_condition$share))),
    formatC(100 * a$condition_difference, format = "f", digits = 1), condition_test)))
    lines <- c(lines, wrap(if (a$differ) {
      paste("Loss rates differ between the pretest conditions, which suggests that taking the",
            "pretest changed attrition. Neither center is assured; see the delta line.")
    } else {
      "Equal loss rates do not show that the same kinds of participants were lost."
    }))
  }
  sc <- x$pretest_scores
  if (!is.null(sc) && sum(a$groups$posttest_missing[a$groups$pretested == 1L]) > 0L) {
    shown <- sc[sc$n_without > 0L, , drop = FALSE]
    if (nrow(shown)) {
      lines <- c(lines, wrap(sprintf(
        "Mean pretest of the pretested participants without and with a posttest: %s.",
        paste(sprintf("%s %s (%d) and %s (%d)", shown$condition, num(shown$mean_without),
                      shown$n_without, num(shown$mean_with), shown$n_with), collapse = "; ")
      )))
    }
    test <- x$selection_test
    test_text <- if (!is.null(test) && is.finite(test[["p.value"]])) {
      sprintf("; Wald test of equal shifts, chi-square(%d) = %s, %s", as.integer(test[["df"]]),
              formatC(test[["statistic"]], format = "f", digits = 2),
              .apa_p(test[["p.value"]], md = FALSE))
    } else {
      ""
    }
    se_text <- ifelse(is.finite(sc$shift_se), paste0(" (SE ", num(sc$shift_se), ")"), "")
    lines <- c(lines, wrap(sprintf(paste(
      "Selection shift in each pretested condition, the mean pretest with a posttest minus",
      "every pretest's: %s%s."
    ), .series_and(sprintf("%s %s%s", sc$condition, num(sc$shift), se_text)), test_text)))
    if (isTRUE(x$selection_differ)) {
      lines <- c(lines, wrap(paste(
        "The shifts differ between the pretested conditions (p < .05, the package's rule; a",
        "description, which decides nothing that is shown). If the conditions lost different",
        "kinds of participants, neither center gives both conditional pretest effects."
      )))
    }
  }
  # The selection by arm (issue #143), whenever a posttest is missing; it
  # says so when the pretested dropouts' rows are absent.
  if (lost) lines <- c(lines, .selection_by_arm_lines(x, digits))
  # In place of the two lines below when their fit failed (issue #160).
  if (lost && !is.null(x$gap_error)) {
    lines <- c(lines, wrap(.not_fitted_text(
      c("Gap between the centers, and the offset for the unpretested groups' dropouts", "both"),
      x$gap_error
    )))
  }
  g <- x$gap
  if (!is.null(g) && lost && is.finite(g[["not_analyzed"]])) {
    # With the missing-indicator method (issue #142), only the participants
    # with a pretest move with the center, so the gap has their share, p, as
    # a factor.
    kept_share <- "share" %in% names(g)
    lines <- c(lines, wrap(sprintf(paste(
      "Gap between the centers: b %sm1 (completers - dropouts) = %s x %s%s x (%s - %s) = %s, the",
      "pretest effects at the analyzed center minus those at the observed center (identity",
      "link%s%s)."
    ), if (kept_share) "p " else "", num(g[["slope"]]),
    if (kept_share) paste0(num(g[["share"]]), " x ") else "", num(g[["m1"]]),
    num(g[["analyzed"]]), factor_num(g[["not_analyzed"]]),
    formatC(g[["gap"]], format = "f", digits = digits + 1L),
    if (is.null(x$covariates)) "" else ", with the covariates",
    if (kept_share) "; p is the share of the pretested participants in the model who have a pretest" else "")))
    # Those kept without a pretest put the pretest effects at the observed
    # center off by the rest of b m1 (completers - dropouts), even when
    # pretests were lost completely at random (.observed_center_shift()).
    if (kept_share) {
      rest <- g[["slope"]] * (1 - g[["share"]]) * g[["m1"]] * (g[["analyzed"]] - g[["not_analyzed"]])
      lines <- c(lines, wrap(sprintf(paste(
        "The participants kept without a pretest do not move with the center. The pretest effects",
        "at the observed center of the default fit are therefore %s even when pretests were missing",
        "completely at random, b (1 - p) m1 (completers - dropouts); missing_pretest = \"drop\" is",
        "right in that case."
      ), .observed_center_amount(rest, digits, num))))
    }
    if (identical(attr(g, "missing_pretest"), "drop")) {
      lines <- c(lines, wrap(paste(
        "The gap, and what is said of the unpretested groups, come from a fit with",
        "missing_pretest = \"drop\": these covariates have levels that only the participants",
        "without a pretest have, so the default fit, which keeps them, cannot be made."
      )))
    }
  }
  u <- x$unpretested
  if (!is.null(u) && lost && !is.null(g) && is.finite(g[["not_analyzed"]])) {
    lost_some <- is.finite(u$m0) & u$m0 > 0
    if (any(lost_some)) {
      lines <- c(lines, wrap(sprintf(paste(
        "Unpretested groups, the share without a posttest and the offset the default assumes",
        "for their dropouts: %s; the pretested dropouts' pretests predict %s for them."
      ), paste(sprintf("%s %s and %s", u$condition[lost_some], .pct(u$m0[lost_some]),
                       num(u$delta[lost_some])), collapse = "; "),
      num(g[["predicted"]]))))
    }
    if (any(!lost_some)) {
      several <- sum(!lost_some) > 1L
      lines <- c(lines, wrap(sprintf(paste(
        "The unpretested %s %s lost no posttests: if the data hold everyone randomized to %s,",
        "the default's pretest %s there %s right only if the pretested groups' losses,",
        "taken together, were unrelated to baseline, because the default's center pools",
        "the pretested groups."
      ), .series_and(u$condition[!lost_some]), if (several) "groups" else "group",
      if (several) "them" else "it", if (several) "effects" else "effect",
      if (several) "are" else "is")))
    }
  }
  # By position, because the columns of a matrix can take the name of
  # another covariate, as they can in the model (issue #159).
  for (j in seq_along(x$covariates)) {
    name <- names(x$covariates)[j]
    cv <- x$covariates[[j]]
    if ("level" %in% names(cv)) {
      condition_text <- vapply(c(1L, 0L), function(p) {
        r <- cv[cv$pretested == p, , drop = FALSE]
        test <- if (!"test" %in% names(r) || is.na(r$p.value[1])) {
          ""
        } else if (identical(r$test[1], "simulated")) {
          paste0(" (Fisher's test, p-value simulated from 10,000 tables, ",
                 .apa_p(r$p.value[1], md = FALSE), ")")
        } else {
          paste0(" (Fisher's exact test, ", .apa_p(r$p.value[1], md = FALSE), ")")
        }
        sprintf("%s %s%s", if (p == 1L) "pretested" else "unpretested",
                .series_and(sprintf("%s %s", .pct(r$share, 0L), r$level)), test)
      }, "")
      analyzed_text <- vapply(c(1L, 0L), function(p) {
        r <- cv[cv$pretested == p, , drop = FALSE]
        sprintf("%s %s", if (p == 1L) "pretested" else "unpretested",
                .series_and(sprintf("%s %s", .pct(r$analyzed_share, 0L), r$level)))
      }, "")
      lines <- c(lines, wrap(sprintf(
        "Recorded in all groups, %s: posttests missing by level, %s. Among those with a posttest: %s.",
        name, paste(condition_text, collapse = "; "), paste(analyzed_text, collapse = "; ")
      )))
    } else {
      lines <- c(lines, wrap(sprintf(
        "Recorded in all groups, %s: mean without and with a posttest, pretested %s and %s; unpretested %s and %s.",
        name, num(cv$mean_without[1]), num(cv$mean_with[1]), num(cv$mean_without[2]),
        num(cv$mean_with[2])
      )))
    }
    if (length(x$covariates_by_condition)) {
      lines <- c(lines, .covariate_by_condition_lines(x$covariates_by_condition[[j]], digits))
    }
  }
  lines <- c(lines, .missing_pretest_lines(x, digits))
  raw <- x$raw_pretest_effects
  if (!is.null(raw)) {
    labels <- .center_labels(raw)
    # The raw Pretest x Treatment of each comparison, beside the one adjusted
    # for the pretest (issue #143); results made before it have neither.
    # Before it, in the same way, Treatment | pretested, when pretested
    # participants with a posttest lack a pretest (issue #142).
    rs <- x$raw_sensitization
    add_rows <- function(r, contrast) {
      if (is.null(r) || !nrow(r)) return()
      what <- ifelse(r$analysis == "raw", "raw", "adjusted for the pretest")
      labels <<- c(labels, if ("comparison" %in% names(r)) {
        sprintf("%s, %s, %s", contrast, r$comparison, what)
      } else {
        sprintf("%s, %s", contrast, what)
      })
      raw <<- rbind(raw[c("estimate", "conf.low", "conf.high")],
                    r[c("estimate", "conf.low", "conf.high")])
    }
    add_rows(x$raw_treatment_pretested, "Treatment | pretested")
    add_rows(rs, "Pretest x Treatment")
    column <- function(v) formatC(num(v), width = max(nchar(num(c(raw$estimate, raw$conf.low,
                                                                    raw$conf.high)))))
    # Since issue #143 the block also holds a row adjusted for the pretest,
    # from a fit with it, so the heading says where each row comes from, and,
    # when the two fits analyze different participants, which.
    heading <- if (is.null(rs)) {
      "  Raw comparison (a fit without the pretest, HC3; 95% CI):"
    } else {
      strwrap(paste(
        "Raw comparison (HC3; 95% CI): the raw rows from a fit without the pretest, on",
        "every participant with a posttest; the rows adjusted for the pretest from a fit",
        "with it:"), width = 80, indent = 2, exdent = 2)
    }
    left_out <- if (!is.null(rs) && !is.null(x$missing_pretest)) {
      sum(x$missing_pretest$n_without_pretest)
    } else {
      0L
    }
    note <- if (left_out > 0L) {
      strwrap(sprintf(paste(
        "The fit with the pretest is the default one, which keeps the %d pretested",
        "participant%s with a posttest but no pretest, as the raw rows do. With missing_pretest",
        "= \"drop\" they are left out, also of the unadjusted contrast that fit_solomon_glm()",
        "prints, which can then differ from the raw row here."
      ), left_out, if (left_out == 1L) "" else "s"), width = 80, indent = 4, exdent = 4)
    }
    lines <- c(lines, heading,
               paste0("    ", formatC(labels, width = -max(nchar(labels))), "  ",
                      column(raw$estimate), "  [", column(raw$conf.low), ", ",
                      column(raw$conf.high), "]"),
               note)
  }
  if (x$unverifiable) {
    # Results made since issue #143 (which hold `raw_sensitization`) say
    # that the selection by arm cannot be checked either.
    selection_text <- if ("raw_sensitization" %in% names(x)) {
      paste0(", and neither can their selection by arm, which only covariates recorded in ",
             "all groups reach", if (is.null(x$covariates)) "" else " (the covariates above)")
    } else {
      ""
    }
    lines <- c(lines, wrap(paste0(
      "The unpretested groups' losses cannot be checked against baseline (Campbell, 1957, ",
      "p. 305)", selection_text,
      if (sum(a$groups$posttest_missing[a$groups$pretested == 1L]) == 0L) {
        paste("; with only those groups losing posttests, the two centers coincide, but neither",
              "is protected. Only the delta line reaches that case: if an unpretested group's",
              "dropouts would have scored Delta above its completers, the pretest effect in its",
              "condition is m0 x Delta lower, m0 being that group's share without a posttest",
              "(see ?fit_solomon_glm).")
      } else {
        "."
      }
    )))
  }
  lines
}

# The lines of item 3 on the selection by arm (issue #143; the decision
# record posted there, section 5), for .missing_diagnostic_lines(),
# indented by two spaces: for each comparison, the selection by arm in
# pretest units and in pooled pretest SD units; the bias I of the adjusted
# Pretest x Treatment of a linear model of `y_post` that it implies when
# both pretest conditions of each arm lost alike, in outcome and SD units,
# with the interval, if any, that `.sensitization_interval` names, beside the What
# Works Clearinghouse's (2022, p. 40) 0.05 SD; and the completers'
# pretest g, with the bands of What Works Clearinghouse (2022, Table 10, p.
# 54) as descriptions. Nothing for results made before #143.
.selection_by_arm_lines <- function(x, digits = 2) {
  s <- x$selection_by_arm
  if (is.null(s) || !nrow(s)) return(character(0))
  num <- function(v) .sens_num(v, digits)
  wrap <- function(text) strwrap(text, width = 80, indent = 2, exdent = 2)
  reason <- x$selection_bias_reason
  if (identical(reason, "no_pretested_dropouts")) {
    return(wrap(paste(
      "Selection by arm: no pretested participant without a posttest is in the data, while",
      "posttests are missing in the unpretested groups. The pretested dropouts' rows may",
      "have been removed, so the selection by arm cannot be estimated, and neither it nor",
      "the bias it implies is given. Keep a row for every randomized participant, with the",
      "posttest missing.")))
  }
  kind <- .sensitization_interval
  interval <- function(r) {
    if (identical(kind, "none")) return("")
    low <- r[[paste0("bias_conf_low_", kind)]]
    high <- r[[paste0("bias_conf_high_", kind)]]
    if (!is.finite(low) || !is.finite(high)) {
      # Results made before the column was added had no other cause.
      why <- if (is.null(r$slope_se)) "the standard error of b is undefined" else
        .bias_interval_missing(r)
      return(paste0("; no interval, as ", why))
    }
    sprintf("; 95%% CI %s, %s to %s", if (kind == "fixed") "treating b as fixed" else
      "with b's sampling variance", num(low), num(high))
  }
  parts <- vapply(seq_len(nrow(s)), function(i) {
    r <- s[i, ]
    band <- if (is.na(r$g_band)) "" else sprintf(", |g| %s", r$g_band)
    g_text <- sprintf("completers' pretest g = %s%s", num(r$g), band)
    if (!is.finite(r$selection)) {
      return(sprintf(paste0(
        "%s, selection not estimable, because in an arm compared every pretested ",
        "participant without a posttest lacks a pretest, so no bias is given; %s"),
        r$comparison, g_text))
    }
    sprintf(paste0(
      "%s, selection %s in pretest units (%s pooled pretest SD); adjusted test off by %s, %s ",
      "outcome SD%s; %s"),
      r$comparison, num(r$selection), num(r$selection_sd), num(r$bias), num(r$bias_sd),
      interval(r), g_text)
  }, "")
  # The split and I are those of a fit that drops the pretested participants
  # without a pretest, which is said when there are any (issue #142).
  dropped <- isTRUE(sum(x$missing_pretest$n_without_pretest) > 0L)
  wrap(sprintf(paste(
    "Selection by arm, the difference of the selection shifts, and the bias it implies for",
    "the adjusted Pretest x Treatment of a linear model of y_post%s if both pretest conditions",
    "lost alike within each arm (see ?fit_solomon_glm): %s. The What Works Clearinghouse",
    "(2022, p. 40) counts %s SD of attrition bias as high, and grades baseline differences",
    "by |g| (2022, Table 10, p. 54): 0.05 or less, above 0.05 to 0.25, and above 0.25.",
    "These are descriptions: no test decides what is shown."
  ), if (dropped) " with missing_pretest = \"drop\"" else "",
  paste(parts, collapse = "; "), format(.wwc_attrition_bias)))
}

# The lines of item 6 by condition (issue #143) for one covariate (`cv`,
# an element of `covariates_by_condition`), indented by two spaces: its
# mean, and Hedges' g against the control, or its shares by level, among
# the participants with a posttest in each condition within each pretest
# condition. Nothing for results made before #143.
.covariate_by_condition_lines <- function(cv, digits = 2) {
  if (is.null(cv) || !nrow(cv)) return(character(0))
  num <- function(v) .sens_num(v, digits)
  wrap <- function(text) strwrap(text, width = 80, indent = 2, exdent = 2)
  by_pretest <- vapply(c(1L, 0L), function(p) {
    r <- cv[cv$pretested == p, , drop = FALSE]
    cells <- if ("level" %in% names(r)) {
      vapply(unique(r$condition), function(l) {
        rl <- r[r$condition == l, , drop = FALSE]
        sprintf("%s %s", l, .series_and(sprintf("%s %s", .pct(rl$analyzed_share, 0L), rl$level)))
      }, "")
    } else {
      sprintf("%s %s%s", r$condition, num(r$mean),
              ifelse(is.finite(r$g), sprintf(" (g = %s)", num(r$g)), ""))
    }
    sprintf("%s: %s", if (p == 1L) "pretested" else "unpretested", paste(cells, collapse = ", "))
  }, "")
  wrap(sprintf("Among those with a posttest, by condition: %s.", paste(by_pretest, collapse = "; ")))
}
