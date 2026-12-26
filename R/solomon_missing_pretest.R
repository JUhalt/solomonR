# Pretested participants with a posttest and no pretest (issue #142).
#
# fit_solomon_glm() handles them in one of two ways, which `missing_pretest`
# chooses.
# - "drop": they are left out of the model, as in every version before the
#   default changed. The pretest effects then compare the pretested
#   participants who have a pretest with all the unpretested participants.
# - "indicator", the default of the fits that the validation study judged
#   (.missing_pretest_default()): they are kept by the missing-indicator
#   method (Groenwold et
#   al., 2012; Carpenter & Kenward, 2007, pp. 37-38). Their centered pretest
#   is set to 0, and a 0/1 column, .missing_pretest_column, marks them. The
#   indicator is common to all the conditions. Both pretest centers are
#   computed from observed pretests only. Each pretest effect is the
#   `pretested` contrast plus the indicator's mean among the pretested
#   participants in the model times the indicator's coefficient, which
#   standardizes it over those participants. That step is the package's
#   own, by analogy with Morris et al. (2022, p. 14).
# The decision record posted on issue #142 sets the method out (its sections
# 3 to 5), with the identities this file's comments name (i) and (iii).
#
# Notation, as in the record: b is the pretest slope, g the indicator's
# coefficient, m the share of the pretested participants in the model who
# have no pretest (the indicator's mean), and p = 1 - m.

# The default of `missing_pretest` in fit_solomon_glm(), by the rules posted
# on issue #142 before the validation study ran. "indicator" passed for the
# gaussian family (D1) and for logistic and Poisson fits (D2, each family on
# its own), so it is the default there, whatever the covariance and the
# number of treatments. No rule changed the default of any other family or
# link, which the study did not judge, so there it stays "drop"; `negbin`
# flags a negative-binomial fit, for which the Poisson family stands in.
# Without a family it is the default of a linear model, which the functions
# that fit or plan one use.
.missing_pretest_default <- function(family = stats::gaussian(), negbin = FALSE) {
  judged <- c(gaussian = "identity", binomial = "logit", poisson = "log")
  if (!negbin && identical(unname(judged[family$family]), family$link)) "indicator" else "drop"
}

# Whether a fit holds the indicator: it was fitted with missing_pretest =
# "indicator" and at least one pretested participant in the model has no
# pretest. With none, the fit is the "drop" fit, with no indicator term. A
# fit made by an earlier version can have a covariate named as the
# indicator's column; it has no `missing_pretest`, and is not taken for one.
.has_missing_indicator <- function(fit) {
  identical(fit$missing_pretest, "indicator") &&
    isTRUE(sum(fit$n_missing_pretest) > 0L) &&
    .missing_pretest_column %in% names(fit$data)
}

# The rows of a fit's data that the indicator marks: the pretested
# participants in the model who have no pretest. NULL for a fit without the
# indicator.
.kept_rows <- function(fit) {
  if (!.has_missing_indicator(fit)) return(NULL)
  fit$data[[.missing_pretest_column]] %in% 1L
}

# The share of the pretested participants in the model whom the indicator
# marks, for a fit with the indicator.
.kept_share <- function(fit) fit$missing_pretest_share

# " with a pretest" for a fit, or its summary, that keeps pretested
# participants without a pretest by the indicator, where "the pretested
# participants analyzed" would also take in those without one; "" for every
# other fit, and for fits made before #142, so that their output is as before.
.analyzed_with_pretest <- function(x) {
  kept <- identical(x$missing_pretest, "indicator") && isTRUE(sum(x$n_missing_pretest) > 0L)
  if (kept) " with a pretest" else ""
}

# The names of the columns of a fit's data that are not covariates: the
# outcome, the treatment and pretest terms, the pretest, the exposure, and,
# in a fit with the indicator, the indicator.
.design_names <- function(fit) {
  c("y", "treat", "pretested", "pre_obs", "log_exposure",
    if (.has_missing_indicator(fit)) .missing_pretest_column)
}

# The pretested participants whom "indicator" keeps: those without a pretest
# who have every other variable of the model, so that only the pretest keeps
# them out of the "drop" fit. `df` holds the model's variables, with
# `pre_obs` still missing for them; one logical value per row. All FALSE
# without a pretest.
.missing_pretest_rows <- function(df) {
  if (!"pre_obs" %in% names(df)) return(rep(FALSE, nrow(df)))
  others <- df[setdiff(names(df), "pre_obs")]
  stats::complete.cases(others) & df$pretested %in% 1L & is.na(df$pre_obs)
}

# The model data `df` with the indicator's column after the pretest: 1 for
# the participants `kept` flags and 0 for everyone else.
.add_missing_indicator <- function(df, kept) {
  column <- .missing_pretest_column
  df[[column]] <- as.integer(kept)
  at <- match("pre_obs", names(df))
  df[c(names(df)[seq_len(at)], column, setdiff(names(df)[-seq_len(at)], column))]
}

# The number of pretested participants without a pretest whom "indicator"
# keeps, for the warning, which comes before the model's data are put
# together: those with every other variable of the model, as
# .missing_pretest_rows() takes them. `others` lists those variables (the
# posttest, the treatment or condition, the covariates, and the exposure);
# NULL elements are left out.
.n_missing_pretest_kept <- function(pretested, y_pre, others) {
  others <- Filter(Negate(is.null), others)
  complete <- do.call(stats::complete.cases, unname(others))
  sum(complete & pretested %in% 1L & is.na(y_pre))
}

# The classed warning on pretested participants without a pretest, which
# names the handling. `n` counts them, `with_posttest` those of them who
# have a posttest, and `kept` those whom "indicator" keeps: those who also
# have every covariate and the exposure (.n_missing_pretest_kept()).
# `unadjusted` says that Pretest x Treatment comes from the model without
# the pretest (issue #143).
.warn_missing_pretest <- function(n, with_posttest, kept, handling, unadjusted = FALSE) {
  text <- if (handling == "drop") {
    paste0(
      n, " pretested participant(s) have missing pretest scores and are excluded ",
      "from the model (missing_pretest = \"drop\"). Incidental missingness is not ",
      "imputed. Excluding them assumes that, in each pretested group, those without ",
      "a pretest would have had the same mean posttest as those with one; ",
      "missing_pretest = \"indicator\" keeps those who have a posttest",
      if (kept < with_posttest) " and every other variable of the model", ". See ",
      "\"Pretested participants without a pretest\" in ?fit_solomon_glm."
    )
  } else if (kept > 0L) {
    who <- if (kept == n) {
      "They"
    } else if (kept == with_posttest) {
      paste("The", kept, "with a posttest")
    } else {
      paste("The", kept, "with a posttest and every other variable of the model")
    }
    paste0(
      n, " pretested participant(s) have missing pretest scores. ", who,
      " are kept by the missing-indicator method (missing_pretest = \"indicator\"; ",
      "Groenwold et al., 2012): their centered pretest is set to 0, and the column ",
      .missing_pretest_column, " marks them. This assumes that losing the pretest did ",
      "not depend on the treatment condition",
      if (unadjusted) {
        paste0("; Pretest x Treatment, from the model without the pretest, does not need this ",
               "assumption")
      }, ". See \"Pretested participants without a pretest\" in ?fit_solomon_glm."
    )
  } else {
    paste0(
      n, " pretested participant(s) have missing pretest scores. None of them has ",
      if (with_posttest > 0L) "both a posttest and every other variable of the model" else
        "a posttest",
      ", so none is in the model, and missing_pretest = \"indicator\" has no one to keep."
    )
  }
  warning(structure(
    class = c("solomonR_missing_pretest_warning", "warning", "condition"),
    list(message = text, call = NULL)
  ))
}

# The lines that the print methods of fit_solomon_mmrm() and
# fit_solomon_mi() add under "Excluded participants" (issue #142): why the
# `n` pretested participants without a pretest were excluded, and what
# that assumes. Those fits drop such participants; the handling of
# fit_solomon_glm(missing_pretest = "indicator") waits for an amendment to
# the protocol of each (issues #57 and #82). `of` is the number excluded
# in all, when some were excluded for another reason. `unadjusted` says
# that the result gives the unadjusted Pretest x Treatment too, as
# fit_solomon_mmrm() does (issue #143): its model leaves them out as well.
# `treatment` gives instead what that assumes for the treatment contrasts
# (Carpenter & Smuk, 2021, Table 2), the only ones that
# tipping_point_solomon() follows.
.excluded_pretest_lines <- function(n, of = n, unadjusted = FALSE, treatment = FALSE) {
  who <- if (of > n) {
    sprintf("%d of them %s pretested with no pretest score.", n, if (n == 1L) "is" else "are")
  } else if (n == 1L) {
    "A pretested participant with no pretest score."
  } else {
    "Pretested participants with no pretest score."
  }
  strwrap(paste0(
    who, if (treatment) {
      paste(" For the contrasts that use the pretested groups, excluding them assumes that losing",
            "the pretest depended at most on the pretest and the condition")
    } else {
      paste0(
        " Excluding them assumes, for the pretest effects",
        if (unadjusted) " and the unadjusted Pretest x Treatment", ", that in each pretested group ",
        "they would have had the same mean posttest as those with a pretest; when their loss ",
        "relates to baseline, the pretest effects are biased",
        if (unadjusted) {
          paste(", and so is the unadjusted Pretest x Treatment when it does so differently in the",
                "two arms")
        }
      )
    }, ". fit_solomon_glm() keeps such participants by default. See \"Pretested participants ",
    "without a pretest\" in ?fit_solomon_glm."
  ), width = 78, indent = 2, exdent = 2)
}

# Whether the indicator separates the outcome: every participant it marks
# has the same outcome, at a bound of the family's mean. The indicator's
# coefficient then has no finite maximum-likelihood estimate (Albert &
# Anderson, 1984): it runs to minus infinity when all their outcomes are 0
# (a binary outcome, or a count under the log link), and to plus infinity
# when all are 1 (a binary outcome). Returns -1, 1, or 0 for no separation.
# `y` holds the outcomes of the marked participants as glm() fits them.
.indicator_separation <- function(family, y) {
  if (!length(y) || anyNA(y)) return(0L)
  name <- family$family
  binary <- name %in% c("binomial", "quasibinomial")
  count <- (name %in% c("poisson", "quasipoisson") || .is_negbin(family)) &&
    identical(family$link, "log")
  if ((binary || count) && all(y == 0)) return(-1L)
  if (binary && !identical(family$link, "log") && all(y == 1)) return(1L)
  0L
}

# Which of the participants the indicator marks (`kept`, over the rows of the
# model `fit`) its coefficient rests on: those whose other terms the rest of
# the model's participants inform. A kept participant with a level of a
# covariate that only kept participants have is not among them: that level's
# coefficient takes up their outcome. In algebra, a kept participant is among
# them when their row of the model matrix without the indicator is a
# combination of the rows of the participants who are not kept. No one when
# each kept participant has a level of their own.
.indicator_rests_on <- function(fit, kept) {
  X <- stats::model.matrix(fit)[, -.indicator_column(fit), drop = FALSE]
  X <- sweep(X, 2, pmax(sqrt(colSums(X^2)), .Machine$double.xmin), "/")
  others <- qr(X[!kept, , drop = FALSE])
  if (others$rank == ncol(X)) return(kept)
  R <- qr.R(others)[seq_len(others$rank), order(others$pivot), drop = FALSE]
  basis <- qr.Q(qr(t(R)))
  rows <- t(X[kept, , drop = FALSE])
  beyond <- sqrt(colSums((rows - basis %*% crossprod(basis, rows))^2))
  informed <- beyond <= 1e-7 * sqrt(colSums(rows^2))
  out <- kept
  out[kept] <- informed
  out
}

# Whether the indicator's coefficient in the model `fit` has a finite
# estimate when each kept participant has a covariate level that only kept
# participants have. With such levels in one covariate, they repeat the
# indicator, and .stop_inestimable() stops. Spread over two covariates they
# need not, and then the coefficient rests on how the kept participants'
# outcomes differ between the levels. A participant whose fitted mean is at a
# bound that the link sends to infinity says nothing about where a finite
# estimate lies, so the coefficient has one only when the others alone still
# identify it.
.indicator_is_finite <- function(fit) {
  family <- stats::family(fit)
  mu <- fit$fitted.values
  at_bound <- mu < 1e-4
  if (!.is_count_family(family) && !identical(family$link, "log")) at_bound <- at_bound | mu > 1 - 1e-4
  if (!any(at_bound)) return(TRUE)
  X <- stats::model.matrix(fit)[!at_bound, , drop = FALSE]
  if (!nrow(X)) return(FALSE)
  X <- sweep(X, 2, pmax(sqrt(colSums(X^2)), .Machine$double.xmin), "/")
  qr(X)$rank > qr(X[, -.indicator_column(fit), drop = FALSE])$rank
}

# The separation of the outcome by the indicator in the model `fit`, whose
# rows `kept` flags the participants the indicator marks:
# - `direction`, as from .indicator_separation(). The outcome is separated
#   when all of them share an outcome at a bound, and also when only those do
#   whom the coefficient rests on (.indicator_rests_on()), while the others
#   have a covariate level that only kept participants have. Then the fit
#   must also have them at that bound: with two covariates that have such
#   levels, the others' outcomes can keep the coefficient finite.
# - `rows`, who shares the outcome, over the model's rows (`kept` when there
#   is no separation).
# - `finite`, FALSE when each kept participant has a level of their own and
#   the coefficient has no finite estimate (.indicator_is_finite()). The data
#   then need not say in which direction it runs, so there is no `direction`,
#   and a fit that keeps these participants stops (.stop_infinite_indicator()).
.fit_separation <- function(fit, kept) {
  family <- stats::family(fit)
  direction <- .indicator_separation(family, fit$y[kept])
  none <- list(direction = direction, rows = kept, finite = TRUE)
  binary <- family$family %in% c("binomial", "quasibinomial")
  count <- .is_count_family(family) && identical(family$link, "log")
  if (sum(kept) < 2L || !(binary || count)) return(none)
  rows <- .indicator_rests_on(fit, kept)
  if (!any(rows)) {
    return(list(direction = 0L, rows = kept, finite = direction == 0L && .indicator_is_finite(fit)))
  }
  if (direction != 0L || identical(rows, kept)) return(none)
  direction <- .indicator_separation(family, fit$y[rows])
  if (direction == 0L || any(abs(fit$fitted.values[rows] - fit$y[rows]) > 1e-3)) return(none)
  list(direction = direction, rows = rows, finite = TRUE)
}

# The error of a fit whose indicator has no finite estimate because each of
# the `k` participants it marks has a level of their own (`finite` of
# .fit_separation()).
.stop_infinite_indicator <- function(k, family) {
  stop(
    "The model cannot be estimated with these participants kept: each of the ", k,
    " pretested participants kept without a pretest (`missing_pretest = \"indicator\"`) has a ",
    "covariate level that only such participants have, and their outcomes leave the coefficient of ",
    .missing_pretest_column, ", which marks them, without a finite estimate on the ",
    .separation_scale(family), " scale (separation; Albert & Anderson, 1984). Merge these levels ",
    "with others, or use `missing_pretest = \"drop\"`, which leaves the participants out, and the ",
    "levels with them.",
    call. = FALSE
  )
}

# Who shares the outcome `shared` (as "the outcome 0") that separates it, for
# the texts: of the `k` participants without a pretest, all, or the `n` who
# have no covariate level that only such participants have
# (.fit_separation()). `whom` follows their number, and `past` puts the
# clause in the past tense.
.separation_who <- function(k, n, shared, whom = "", past = FALSE) {
  has <- if (past) "had" else "has"
  have <- if (past) "had" else "have"
  sprintf(
    "Of the %d%s, %d %s a covariate level that only such participants %s, and the other %s %s",
    k, whom, k - n, if (k - n == 1L) has else have, have,
    if (n == 1L) has else paste(n, "all", have), shared
  )
}

# How many of the participants without a pretest share the outcome, from the
# `missing_pretest_sensitivity` (`s`) of a fit or a marginal result with `k`
# of them: all, or `separated_by` when that is given.
.separated_by <- function(s, k) if (is.null(s$separated_by)) k else s$separated_by

# The subject of an error on a pretest effect that separation leaves
# infinite, before "has the same outcome".
.separated_every <- function(fit) {
  paste0("every pretested participant kept without a pretest",
         if (!is.null(fit$missing_pretest_sensitivity$separated_by)) {
           ", other than those with a covariate level that only such participants have,"
         })
}

# The classed warning of a fit whose indicator separates the outcome
# (.fit_separation()): the estimates that weight the indicator's
# coefficient, the pretest effects, are infinite on the model's scale and
# have no standard error. `k` participants are kept, and `n` of them share
# the outcome.
.warn_indicator_separation <- function(k, direction, family, robust, several = FALSE, n = k) {
  outcome <- if (family$family %in% c("binomial", "quasibinomial")) {
    if (direction < 0) "the outcome 0" else "the outcome 1"
  } else {
    "a count of 0"
  }
  warning(structure(
    class = c("solomonR_missing_pretest_separation_warning", "warning", "condition"),
    list(message = paste0(
      if (n < k) {
        .separation_who(k, n, outcome, " pretested participants kept without a pretest")
      } else if (k == 1L) {
        paste0("The pretested participant kept without a pretest has ", outcome)
      } else {
        paste0("All ", k, " pretested participants kept without a pretest have ", outcome)
      },
      ", so the coefficient of ", .missing_pretest_column, " has no finite estimate on ",
      "the ", .separation_scale(family), " scale (separation; Albert & Anderson, 1984). ",
      "The pretest effects with them kept are ", if (direction < 0) "minus " else "",
      "infinity on that scale and have no standard error, test, or interval; the ",
      "treatment contrasts keep theirs.",
      .marginal_advice(paste0("estimates the pretest effects from standardized ",
                              if (.is_count_family(family)) "rates" else "risks",
                              ", which are defined"), family, robust, several)
    ), call = NULL)
  ))
}

.is_count_family <- function(family) {
  family$family %in% c("poisson", "quasipoisson") || .is_negbin(family)
}

# The scale of a model's coefficients, as in "log-odds", for the messages
# on separation.
.separation_scale <- function(family) {
  switch(family$link, logit = "log-odds", log = "log", paste(family$link, "link"))
}

# The coefficient table and the covariance of a fit whose indicator
# separates the outcome (`coefficients`, from .coefficient_table()): the
# indicator's coefficient is plus or minus infinity (`direction`), the limit
# of the maximum-likelihood fit, with no standard error, test, or interval,
# and its entries of the covariance are NA. The model itself, and the
# standardized coefficients and covariance the inference came from, keep
# the values at which the fit stopped, which the functions that take the
# fit compute from.
.separated_coefficients <- function(coefficients, direction) {
  row <- match(.missing_pretest_column, coefficients$table$term)
  coefficients$table$estimate[row] <- direction * Inf
  for (column in c("std.error", "statistic", "p.value", "conf.low", "conf.high")) {
    coefficients$table[[column]][row] <- NA_real_
  }
  at <- match(.missing_pretest_column, rownames(coefficients$vcov))
  coefficients$vcov[at, ] <- NA_real_
  coefficients$vcov[, at] <- NA_real_
  coefficients
}

# `pretest_sensitivity` of a fit whose indicator separates the outcome: the
# pretest effects are infinite at both centers, and their difference, which
# is that of two infinities, is set to its value in the fitted model, the
# slope times the share with a pretest (`slope_gap`) times the difference
# between the centers.
.separated_sensitivity <- function(sensitivity, slope_gap, centers) {
  sensitivity$difference$difference <- rep(
    slope_gap * (centers[["analyzed"]] - centers[["observed"]]),
    nrow(sensitivity$difference)
  )
  sensitivity
}

# The variance of a sum of sample means, and its covariance with the
# coefficients of a GLM fit, when the samples can share participants.
#
# .center_terms() gives them for samples that share no participant. With the
# indicator, a pretest effect depends, to first order, on two means over
# overlapping samples: the mean pretest, over the pretested participants
# with a pretest, and the indicator's mean, over all the pretested
# participants in the model. Their estimating equations are stacked with
# the model's (Stefanski & Boos, 2002), as .center_terms() stacks one
# mean's, in the covariance type of the fit.
#
# `samples` is a list, one element for each mean, each with `a` (one value
# per participant, already multiplied by the mean's weight in the contrast)
# and `member` (which participants the sample holds). `used` flags the
# participants the model used, in the model's row order, and `cluster`
# gives the cluster of each participant for CR2. Returns `v`, the variance
# of the sum of the means; `cross`, its covariance with the coefficients;
# and, for CR2, `df`, the Satterthwaite degrees of freedom of `v`.
# - "none" (model-based): each participant contributes the sum, over the
#   samples that hold them, of their deviation from the sample's mean
#   divided by sqrt(n (n - 1)), and `v` is the sum of the squares. For one
#   sample that is s^2 / n. No covariance with the coefficients.
# - "HC3": the jackknife form, with the deviations divided by n - 1, and
#   the covariance from the HC3-scaled influences.
# - "CR2": the CR2 variance (Bell & McCaffrey, 2002) of the sum of the
#   means of a regression of the stacked values on their sample, clustered
#   by the participants' clusters, with Satterthwaite degrees of freedom
#   (Pustejovsky & Tipton, 2018); the covariance from cluster sums with the
#   factor G / (G - 1).
# A sample whose values are all equal adds nothing and is left out.
.stacked_mean_terms <- function(model, robust, samples, cluster = NULL, used = NULL) {
  n_all <- length(samples[[1L]]$a)
  if (is.null(used)) used <- rep(TRUE, n_all)
  estimated <- !is.na(stats::coef(model))
  cross <- stats::setNames(numeric(sum(estimated)), names(stats::coef(model))[estimated])
  parts <- lapply(samples, function(s) {
    member <- s$member %in% TRUE
    dev <- numeric(n_all)
    if (any(member)) dev[member] <- s$a[member] - mean(s$a[member])
    varies <- any(member) &&
      max(abs(dev)) > 1e-12 * max(1, abs(s$a[member]))
    list(a = s$a, member = member, dev = dev, n = sum(member), varies = varies)
  })
  parts <- parts[vapply(parts, `[[`, logical(1), "varies")]
  if (!length(parts)) return(list(v = 0, cross = cross, df = Inf))

  if (robust == "CR2") {
    long <- do.call(rbind, lapply(seq_along(parts), function(j) {
      p <- parts[[j]]
      data.frame(a = p$a[p$member], set = j, row = which(p$member))
    }))
    long$set <- factor(long$set)
    m <- if (nlevels(long$set) == 1L) {
      stats::lm(a ~ 1, data = long)
    } else {
      stats::lm(a ~ 0 + set, data = long)
    }
    Vm <- clubSandwich::vcovCR(m, cluster = cluster[long$row], type = "CR2")
    lc <- as.data.frame(clubSandwich::linear_contrast(
      m, vcov = Vm, contrasts = matrix(1, nrow = 1, ncol = length(stats::coef(m))),
      test = "Satterthwaite"
    ))
    infl <- matrix(0, n_all, sum(estimated))
    infl[used, ] <- .glm_influence(model)$influence
    u <- Reduce(`+`, lapply(parts, function(p) p$dev / p$n))
    stacked <- used | Reduce(`|`, lapply(parts, `[[`, "member"))
    by_cluster <- cluster[stacked]
    G <- length(unique(by_cluster))
    cross[] <- G / (G - 1) * colSums(
      rowsum(infl[stacked, , drop = FALSE], by_cluster) * rowsum(u[stacked], by_cluster)[, 1]
    )
    return(list(v = lc$SE^2, cross = cross, df = lc$df))
  }

  u <- Reduce(`+`, lapply(parts, function(p) {
    p$dev / if (robust == "HC3") max(p$n - 1, 1) else sqrt(p$n * max(p$n - 1, 1))
  }))
  # A participant at leverage 1 adds its limit, 0, to the covariance, as in
  # .center_terms() (issue #173).
  if (robust == "HC3") cross[] <- colSums(.hc3_influence(model)$G * u[used])
  list(v = sum(u^2), cross = cross, df = NA_real_)
}

# What a fit with the indicator needs for its pretest effects, from the
# model `model` its covariance comes from (the complete-case refit for CR2),
# whose data `df` hold the centered `pre_obs`, 0 for the participants the
# indicator marks (`kept`), in the units the model's coefficients use.
# `in_model` flags the rows the model used, `cluster` gives the cluster of
# every row and `cluster_fit` those of the model's rows (CR2 only), `x` is
# the pretest as given, `centers` the two centers, and `scale` the number
# the pretest was divided by.
#
# A pretest effect is L'beta + m g, with beta the model's coefficients.
# - Moving the center by D moves only the participants with a pretest, so
#   it moves the effect by b p D, not b D: `pre_obs` at the new center is
#   `pre_obs` less D (`pretested` less the indicator), a combination of the
#   model's own columns, so the fit is the same, the coefficient of
#   `pretested` gains b D, and g loses b D.
# - m is a sample mean, as the center is, and the effect moves by g for
#   each unit m moves.
# So at the center used the effect gains the variance of b p (mean pretest)
# + g m and twice its covariance with the contrast (.stacked_mean_terms()).
# At the other center, which lies `shift` away in the model's units, the
# effect is the contrast L + m e_g + p shift e_b, and it moves by
# g - b shift for each unit m moves.
#
# Returns `m` and `p`; `shift`; `parts` and `differ`, as
# .center_terms_both() returns them; `center`, the terms at the center
# used; `other`, those at the other center (NULL when the centers are the
# same number, or when `note` says why they are missing, as
# .center_terms_both() does); and `note`.
.indicator_terms <- function(df, x, kept, in_model, model, robust, cluster, cluster_fit,
                             pretest_center, centers, scale) {
  cf <- stats::coef(model)
  b <- cf[["pre_obs"]]
  g <- cf[[.missing_pretest_column]]
  pretested <- df$pretested %in% 1L
  in_m <- in_model & pretested
  m <- sum(kept & in_model) / sum(in_m)
  p <- 1 - m
  in_observed <- .in_pretest_center(df, kept)
  in_analyzed <- in_observed & in_model
  parts <- .pretest_center_parts(x, in_observed, in_model, is.na(df$y), .no_condition(df))
  differ <- parts$n[["observed"]] > parts$n[["analyzed"]]
  other_center <- .other_center(pretest_center)
  shift <- (centers[[other_center]] - centers[[pretest_center]]) / scale
  terms <- function(center, g_at) {
    .stacked_mean_terms(
      model, robust,
      samples = list(
        list(a = b * p * df$pre_obs, member = if (center == "analyzed") in_analyzed else in_observed),
        list(a = g_at * df[[.missing_pretest_column]], member = in_m)
      ),
      cluster = if (robust == "CR2") cluster,
      used = in_model
    )
  }
  note <- NULL
  other <- NULL
  outside <- in_observed & !in_model
  if (pretest_center == "analyzed") {
    center <- terms("analyzed", g)
    if (differ) {
      if (robust == "CR2") {
        note <- .check_center_clusters(cluster, outside, stop = FALSE)
        if (!is.null(note)) note <- paste(note, "The standard errors at that center are not given.")
      }
      if (is.null(note)) other <- terms("observed", g - b * shift)
    }
  } else {
    if (robust == "CR2") .check_center_clusters(cluster, outside)
    center <- terms("observed", g)
    if (differ) other <- terms("analyzed", g - b * shift)
  }
  list(m = m, p = p, shift = shift, parts = parts, differ = differ, center = center,
       other = other, note = note)
}

# The variance of a contrast `L` of a fit with the indicator, with what the
# estimated center and the indicator's estimated mean add to a pretest
# effect (`terms`, from .indicator_terms(), which are for a weight of 1 on
# `pretested`, the weight of every pretest effect). `L` already holds the
# indicator's mean on the indicator's coefficient. A contrast without
# weight on `pretested` gains nothing. Returns what .center_adjusted()
# returns: `variance`, the part `added`, and `df`.
.indicator_adjusted <- function(L, V, terms, robust, df_contrast) {
  variance <- as.numeric(t(L) %*% V %*% L)
  w <- if ("pretested" %in% names(L)) L[["pretested"]] else 0
  if (is.null(terms) || !is.finite(w) || w == 0) {
    return(list(variance = variance, added = 0, df = df_contrast))
  }
  weights <- if (length(terms$cross) == length(L)) L else L[names(terms$cross)]
  v_contrast <- variance + 2 * w * sum(weights * terms$cross)
  v_means <- w^2 * terms$v
  df <- if (robust == "CR2") {
    .welch_df(c(v_contrast, v_means), c(df_contrast, terms$df))
  } else {
    df_contrast
  }
  list(variance = v_contrast + v_means, added = v_contrast + v_means - variance, df = df)
}

# The estimates of the pretest effects under the handling a fit did not
# use, for `missing_pretest_sensitivity`: a fit of the same model to the
# same data with the other handling, from which only the coefficients are
# taken.
# - `to = "indicator"` (the fit dropped the participants `kept`): they are
#   added at a centered pretest of 0 with the indicator, and each pretest
#   effect is its contrast plus the indicator's mean times its coefficient;
#   plus or minus infinity when the indicator separates the outcome
#   (.fit_separation()).
# - `to = "drop"` (the fit kept them): they are left out, with the
#   indicator.
# `fml` is the formula of the other handling's model, `data` the data the
# inference came from, and `Ls` the contrasts of the pretest effects over
# the fit's coefficients. The centers are those of the fit: both handlings
# take them from observed pretests only. Returns `estimates`, one per
# contrast, NA where the other fit cannot be made or leaves a coefficient
# inestimable; `direction`, the separation of the indicator in a fit that
# kept them (0 otherwise); and `n`, the number who share the outcome then.
.other_handling_estimates <- function(fml, data, family, negbin, kept, to, Ls) {
  column <- .missing_pretest_column
  none <- list(estimates = rep(NA_real_, length(Ls)), direction = 0L, n = sum(kept))
  if (to == "indicator") {
    data$pre_obs[kept] <- 0
    data[[column]] <- as.integer(kept)
  } else {
    data$pre_obs[kept] <- NA
    data[[column]] <- NULL
  }
  fit <- tryCatch(.fit_model(fml, data, family, negbin, quiet = TRUE), error = function(e) NULL)
  if (is.null(fit)) return(none)
  cf <- stats::coef(fit)
  used <- rep(TRUE, nrow(data))
  if (!is.null(fit$na.action)) used[fit$na.action] <- FALSE
  m <- 0
  direction <- 0L
  n <- sum(kept)
  if (to == "indicator") {
    if (!column %in% names(cf) || is.na(cf[[column]])) return(none)
    m <- sum(kept & used) / sum(used & data$pretested %in% 1L)
    separation <- .fit_separation(fit, kept[used])
    if (!separation$finite) return(none)
    direction <- separation$direction
    n <- sum(separation$rows)
  }
  estimates <- vapply(Ls, function(L) {
    terms <- names(L)[L != 0]
    if (!all(terms %in% names(cf)) || anyNA(cf[terms])) return(NA_real_)
    if (direction != 0L) return(direction * Inf)
    estimate <- sum(L[terms] * cf[terms])
    if (to == "indicator") estimate <- estimate + L[["pretested"]] * m * cf[[column]]
    estimate
  }, numeric(1), USE.NAMES = FALSE)
  list(estimates = estimates, direction = direction, n = n)
}

# The position of the indicator's column among the coefficients of `model`,
# the model of a fit with the indicator. It is found from the indicator's
# term, as .pretest_column() finds the pretest's, not from the column's
# name, which the indicator of a factor's level can share.
.indicator_column <- function(model) {
  term <- match(.missing_pretest_column, attr(stats::terms(model), "term.labels"))
  match(term, attr(stats::model.matrix(model), "assign"))
}

# The position of the indicator's column in the model matrix of a fit, or
# an empty vector for a fit without the indicator.
.indicator_position <- function(fit) {
  if (!.has_missing_indicator(fit)) return(integer())
  .indicator_column(fit$model)
}

# The rows `L` of the cell means of plot_sensitization() for a fit with the
# indicator: the indicator is at its mean among the pretested participants
# in the model in the pretested cells (`pretested` flags them), and at 0 in
# the unpretested cells, so that the differences between the adjusted means
# are the fit's pretest effects. When the indicator separates the outcome,
# the pretested cells' means are infinite on the model's scale, and the
# figure cannot draw them: an error of class
# `solomonR_missing_pretest_separation_error`. `L` itself for a fit without
# the indicator.
.indicator_cells <- function(fit, L, pretested) {
  if (!.has_missing_indicator(fit)) return(L)
  if (!identical(fit$missing_pretest_sensitivity$separation, 0L)) {
    stop(structure(
      class = c("solomonR_missing_pretest_separation_error", "error", "condition"),
      list(message = paste0(
        "plot_sensitization() cannot draw the pretested groups' adjusted means: ",
        .separated_every(fit), " has the same outcome, so the ",
        "coefficient of ", .missing_pretest_column, " has no finite estimate, and those ",
        "means are infinite on the ", .separation_scale(fit$family), " scale. ",
        "marginal_solomon() estimates the contrasts from standardized risks or rates, ",
        "which are defined; a fit with missing_pretest = \"drop\" can be drawn."
      ), call = NULL)
    ))
  }
  L[, .indicator_column(fit$model)] <- pretested * fit$missing_pretest_share
  L
}

# A fit of the same model to the same data with the other handling of the
# pretested participants without a pretest, rebuilt from a four-group
# fit's data: the pretest as given is the centered pretest plus the center
# (missing for the participants concerned), and the covariates and the
# exposure are those the fit stored. Model-based covariance, because only
# its estimates are used. NULL when that fit cannot be made.
.other_handling_fit <- function(fit) {
  d <- fit$data
  kept <- if (.has_missing_indicator(fit)) .kept_rows(fit) else rep(FALSE, nrow(d))
  y_pre <- ifelse(d$pretested %in% 1L & !kept, d$pre_obs + fit$pretest_mean, NA_real_)
  covariates <- d[setdiff(names(d), .design_names(fit))]
  tryCatch(suppressWarnings(fit_solomon_glm(
    d$y, d$treat, d$pretested, y_pre,
    covariates = if (ncol(covariates)) covariates,
    robust = "none",
    family = .refit_family(fit),
    conf_level = fit$conf_level,
    exposure = if ("log_exposure" %in% names(d)) exp(d$log_exposure),
    pretest_center = fit$pretest_center,
    missing_pretest = setdiff(c("drop", "indicator"), fit$missing_pretest)
  )), error = function(e) NULL)
}

# What marginal_solomon() returns on the pretested participants without a
# pretest (issue #142): the fit's `missing_pretest`, `n_missing_pretest`,
# `missing_pretest_share`, and `missing_pretest_arm_check`, and
# `missing_pretest_sensitivity`, the pretest effects on each scale with
# them kept and dropped. The other handling's come from a fit of that
# handling (.other_handling_fit()), standardized as this result was;
# `other_handling = FALSE` leaves them out. NULL for a fit made before
# #142.
.marginal_missing_pretest <- function(fit, effects, scale, pretest_center, other_handling) {
  if (is.null(fit$missing_pretest)) return(NULL)
  out <- list(
    missing_pretest = fit$missing_pretest,
    n_missing_pretest = fit$n_missing_pretest,
    missing_pretest_share = fit$missing_pretest_share,
    missing_pretest_sensitivity = NULL,
    missing_pretest_arm_check = fit$missing_pretest_arm_check
  )
  # Those who lack a covariate as well (issue #193), whom "drop" leaves out
  # for the missing pretest too, so that the print can count them.
  if (length(fit$missing_pretest_covariate_rows)) {
    out$missing_pretest_covariate_rows <- fit$missing_pretest_covariate_rows
  }
  # And those who lack the exposure as well (issue #206), with how many of
  # them lack a covariate too.
  if (length(fit$missing_pretest_exposure_rows)) {
    out$missing_pretest_exposure_rows <- fit$missing_pretest_exposure_rows
    out$missing_pretest_exposure_covariate <- fit$missing_pretest_exposure_covariate
  }
  if (!isTRUE(sum(fit$n_missing_pretest) > 0L) || !other_handling) return(out)
  used <- effects[effects$contrast %in% .solomon_pretest_order, c("scale", "contrast", "estimate")]
  other <- rep(NA_real_, nrow(used))
  other_fit <- .other_handling_fit(fit)
  if (!is.null(other_fit)) {
    result <- tryCatch(suppressWarnings(.marginal_solomon(
      other_fit, scale = scale, method = "delta", pretest_center = pretest_center,
      other_handling = FALSE
    )), error = function(e) NULL)
    if (!is.null(result)) {
      at <- match(paste(used$scale, used$contrast),
                  paste(result$effects$scale, result$effects$contrast))
      other <- result$effects$estimate[at]
    }
  }
  kept_fit <- identical(fit$missing_pretest, "indicator")
  sensitivity <- data.frame(
    scale = used$scale, contrast = used$contrast,
    kept = if (kept_fit) used$estimate else other,
    dropped = if (kept_fit) other else used$estimate,
    stringsAsFactors = FALSE
  )
  sensitivity$difference <- sensitivity$kept - sensitivity$dropped
  out$missing_pretest_sensitivity <- list(
    effects = sensitivity,
    posttests = fit$missing_pretest_sensitivity$posttests,
    separation = fit$missing_pretest_sensitivity$separation,
    one = fit$missing_pretest_sensitivity$one
  )
  out$missing_pretest_sensitivity$separated_by <- fit$missing_pretest_sensitivity$separated_by
  out
}

# Hedges' g of two samples with means `m1` and `m0`, standard deviations
# `s1` and `s0`, and sizes `n1` and `n0`: the difference of the means over
# the pooled standard deviation, times the small-sample correction
# 1 - 3 / (4 (n1 + n0 - 2) - 1) (What Works Clearinghouse, 2022, eqs. E.1 to
# E.4, pp. 162-163).
.hedges_g <- function(m1, m0, s1, s0, n1, n0) {
  pooled <- sqrt(((n1 - 1) * s1^2 + (n0 - 1) * s0^2) / (n1 + n0 - 2))
  (1 - 3 / (4 * (n1 + n0 - 2) - 1)) * (m1 - m0) / pooled
}

# The arm check (the decision record on issue #142, section 5, item 7d),
# for each treatment condition against the control, among the pretested
# participants analyzed: those in a "indicator" fit, with a pretest or
# without. `x` is their pretest (NA without one) and `condition` their
# condition; `levels` names the conditions, the control first.
# - The detector: the mean observed pretest by arm, their difference
#   (treatment minus control) as Hedges' g (.hedges_g()), and Welch's
#   (1947) t test. Regressing the covariate on the arm among complete cases
#   is the check Kayembe et al. (2020, sec. 5) give for loss that depends
#   on the arm and the covariate together.
# - A description, not a detector: the number and share without a pretest
#   by arm, with Fisher's exact test, which is the package's own choice.
#   Different rates alone do not bias the indicator method when the loss is
#   not selective (Kayembe et al., 2020, sec. 3.3).
# One row for each treatment. A test that cannot be computed is NA: Welch's
# needs two pretests in each arm, with some spread, and Fisher's needs both
# arms and both kinds of participant.
.missing_pretest_arm_check <- function(x, condition, levels) {
  control <- levels[1L]
  rows <- lapply(levels[-1L], function(treatment) {
    in_c <- condition %in% control
    in_t <- condition %in% treatment
    x_c <- x[in_c & !is.na(x)]
    x_t <- x[in_t & !is.na(x)]
    n <- c(length(x_c), length(x_t))
    means <- c(if (n[1]) mean(x_c) else NA_real_, if (n[2]) mean(x_t) else NA_real_)
    sds <- c(if (n[1] > 1L) stats::sd(x_c) else NA_real_,
             if (n[2] > 1L) stats::sd(x_t) else NA_real_)
    welch <- c(statistic = NA_real_, df = NA_real_, p.value = NA_real_)
    g <- NA_real_
    if (all(n > 1L) && all(is.finite(sds)) && sum(sds) > 0) {
      test <- stats::t.test(x_t, x_c, var.equal = FALSE)
      welch <- c(statistic = unname(test$statistic), df = unname(test$parameter),
                 p.value = test$p.value)
      g <- .hedges_g(means[2], means[1], sds[2], sds[1], n[2], n[1])
    }
    without <- c(sum(in_c & is.na(x)), sum(in_t & is.na(x)))
    total <- c(sum(in_c), sum(in_t))
    tab <- rbind(c(without[1], n[1]), c(without[2], n[2]))
    fisher <- if (all(rowSums(tab) > 0) && all(colSums(tab) > 0)) {
      stats::fisher.test(tab)$p.value
    } else {
      NA_real_
    }
    data.frame(
      comparison = paste(treatment, "vs", control),
      n_control = n[1], mean_control = means[1], sd_control = sds[1],
      n_treatment = n[2], mean_treatment = means[2], sd_treatment = sds[2],
      difference = means[2] - means[1], g = g,
      statistic = welch[["statistic"]], df = welch[["df"]], p.value = welch[["p.value"]],
      missing_control = without[1], share_control = if (total[1]) without[1] / total[1] else NA_real_,
      missing_treatment = without[2],
      share_treatment = if (total[2]) without[2] / total[2] else NA_real_,
      fisher_p = fisher,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The comparisons of an arm check (`a`, from .missing_pretest_arm_check())
# whose conditions' observed pretests differ: Welch's test gives p < .05,
# the package's rule (item 7d of the decision record on issue #142). The
# test passed rule R3 of the validation study, so it may warn (rule D4).
# The test of the rates alone flags nothing.
.arm_check_flagged <- function(a) {
  if (is.null(a)) return(character(0))
  a$comparison[is.finite(a$p.value) & a$p.value < .05]
}

# What the print of a fit that keeps the participants without a pretest adds
# when the arm check flags a comparison, in the words of the decision record
# (section 5); NULL when it flags none. With several comparisons it names
# those flagged. `unadjusted` says that Pretest x Treatment comes from the
# model without the pretest (issue #143), which the loss of pretests does
# not bias.
.arm_check_warning <- function(a, unadjusted = FALSE) {
  flagged <- .arm_check_flagged(a)
  if (!length(flagged)) return(NULL)
  paste0(
    "The arms' observed pretests differ",
    if (nrow(a) > 1L) sprintf(" (%s)", paste(flagged, collapse = "; ")),
    ", so the arms may have lost pretests differently in relation to baseline. ",
    if (unadjusted) {
      paste("Then Treatment | pretested and the adjusted Pretest x Treatment may be biased in",
            "this fit, and the unadjusted Pretest x Treatment and a fit without the pretest",
            "are not.")
    } else {
      paste("Then Treatment | pretested and Pretest x Treatment may be biased in this fit, and",
            "a fit without the pretest is not.")
    }
  )
}

# What the print of a fit that keeps the participants without a pretest
# adds to the arm check: the warning when it flags a comparison, and
# otherwise, when Welch's test could be computed, that it does not rule out
# the loss it looks for, as check_solomon_missing() says. In the validation
# study it missed that loss in about two thirds of the data sets with 50
# participants per group (block D). `clustered` adds, for a CR2 fit, that
# the test ignores the clusters.
.arm_check_note <- function(a, unadjusted = FALSE, clustered = FALSE) {
  if (!any(is.finite(a$p.value))) return(NULL)
  flagged <- .arm_check_warning(a, unadjusted)
  note <- if (is.null(flagged)) {
    scope <- .arm_check_scope(a)
    sprintf(paste("The observed pretests do not differ by Welch's test%s (p < .05 is the package's",
                  "rule)%s. That does not show that the loss did not depend on the condition,",
                  "least of all in a small study."), scope[["tested"]], scope[["untested"]])
  } else {
    flagged
  }
  if (!clustered) return(note)
  paste0(note, " Welch's test ignores the clusters: when whole clusters were assigned to the ",
         "conditions, it rejects too often",
         if (!is.null(flagged)) ", so this can be a false alarm", " (see ?fit_solomon_glm).")
}

# Which comparisons of an arm check (`a`) Welch's test covers, as words for
# the sentence that none of them differs: both "" when it could be computed
# for all of them; otherwise `tested` names those it covers and `untested`
# those without a test, as when a condition has a single observed pretest.
.arm_check_scope <- function(a) {
  tested <- is.finite(a$p.value)
  if (all(tested)) return(c(tested = "", untested = ""))
  c(tested = paste(" for", .series_and(a$comparison[tested])),
    untested = paste("; the test could not be computed for", .series_and(a$comparison[!tested])))
}

# Whether the inference of a fit, its summary, or a result of
# marginal_solomon() (`marginal`) uses clusters (CR2). Welch's test of the
# arm check treats the participants as independent. When whole clusters were
# assigned to the conditions, it therefore rejects too often even when no
# loss was selective (What Works Clearinghouse, 2022, p. 172; Hayes &
# Moulton, 2017, p. 201), and the validation study had no clustered design,
# so the output says so.
.arm_check_clustered <- function(x, marginal = FALSE) {
  if (marginal) isTRUE(grepl("^CR2", x$vcov)) else identical(x$robust, "CR2")
}

# The posttests of the pretested participants analyzed, by condition: the
# number and the mean posttest of those without a pretest and of those with
# one. `y` is the posttest as the model fits it, `has_pretest` whether the
# participant has a pretest, and `condition` the condition of each; `levels`
# names the conditions, the control first.
.missing_pretest_posttests <- function(y, has_pretest, condition, levels) {
  rows <- lapply(levels, function(l) {
    member <- condition %in% l
    without <- member & !has_pretest
    with <- member & has_pretest
    data.frame(
      condition = l,
      n_without = sum(without), mean_without = if (any(without)) mean(y[without]) else NA_real_,
      n_with = sum(with), mean_with = if (any(with)) mean(y[with]) else NA_real_,
      stringsAsFactors = FALSE
    )
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# What a fit returns on the pretested participants without a pretest: the
# elements `missing_pretest` (the handling), `n_missing_pretest` (how many
# the model keeps, or would keep, by condition), `missing_pretest_share`
# (their share of the pretested participants analyzed with them kept),
# `missing_pretest_sensitivity`, and `missing_pretest_arm_check`. The last
# two are NULL when there is no such participant, and all but the first are
# NULL or NA without a pretest (`kept` NULL).
#
# `handling` is the value of `missing_pretest`. `kept` flags the
# participants concerned (.missing_pretest_rows()) and `analyzed` the
# pretested participants in the model with them kept. `condition` names
# each participant's condition and `levels` the conditions, the control
# first. `y` is the posttest and `x` the pretest as given. `labels` holds
# the columns that index the pretest effects (`contrast`, after
# `comparison` for several treatments), `kept_estimates` and
# `dropped_estimates` their estimates under each handling, `direction` the
# separation of the indicator, and `separated_by` the number who share the
# outcome then (.fit_separation()), returned only when that is not all.
.missing_pretest_elements <- function(handling, kept = NULL, analyzed = NULL, condition = NULL,
                                      levels = NULL, y = NULL, x = NULL, labels = NULL,
                                      kept_estimates = NULL, dropped_estimates = NULL,
                                      direction = 0L, separated_by = sum(kept)) {
  if (is.null(kept)) {
    return(list(missing_pretest = handling, n_missing_pretest = NULL,
                missing_pretest_share = NA_real_, missing_pretest_sensitivity = NULL,
                missing_pretest_arm_check = NULL))
  }
  n <- vapply(levels, function(l) sum(kept & condition %in% l), integer(1))
  out <- list(missing_pretest = handling, n_missing_pretest = n,
              missing_pretest_share = if (any(analyzed)) sum(kept) / sum(analyzed) else NA_real_,
              missing_pretest_sensitivity = NULL, missing_pretest_arm_check = NULL)
  if (!any(kept)) return(out)
  effects <- labels
  effects$kept <- kept_estimates
  effects$dropped <- dropped_estimates
  effects$difference <- kept_estimates - dropped_estimates
  rownames(effects) <- NULL
  out$missing_pretest_sensitivity <- list(
    effects = effects,
    posttests = .missing_pretest_posttests(.perm_outcome(y)[analyzed], !kept[analyzed],
                                           condition[analyzed], levels),
    separation = direction,
    one = sum(kept) == 1L
  )
  if (direction != 0L && separated_by < sum(kept)) {
    out$missing_pretest_sensitivity$separated_by <- separated_by
  }
  out$missing_pretest_arm_check <- .missing_pretest_arm_check(
    ifelse(kept, NA_real_, x)[analyzed], condition[analyzed], levels
  )
  out
}
