#' solomonR: Analyze Solomon Four-Group Designs
#'
#' Provides tools for analyzing, teaching, and studying the Solomon
#' four-group experimental design. The package includes the historical
#' Tests A-I workflow, unified generalized linear models with robust
#' covariance estimation, stratified randomization inference,
#' Solomon-specific full-information maximum likelihood, and observed-
#' and latent-variable structural equation models.
#'
#' The package distinguishes historically important procedures from
#' contemporary recommendations and emphasizes explicit Solomon-specific
#' estimands, structural pretest missingness, reproducible diagnostics,
#' and modern inference.
#'
#' Key historical references include Huck & Sandler (1973),
#' Walton Braver & Braver (1988), the Sawilowsky and Markman methodological
#' exchanges, and van Engelenburg (1999).
#'
#' @section Lifecycle:
#' Each exported function's help page, and the reference index of the
#' package website, shows the function's lifecycle stage, in the stages of
#' the lifecycle package (Henry & Wickham, 2026):
#' - **Stable.** The interface is settled. Any change goes through
#'   deprecation: the old name keeps working, with a warning, through v1.x,
#'   when the arguments that follow a former argument name are also named.
#' - **Experimental.** The function is tested, but its interface or defaults
#'   may change. [fit_solomon_sem()] has no simulation study yet at Solomon
#'   sample sizes. The issue #55 study found no measurement-invariance
#'   criterion that holds its false-rejection rate in Solomon-sized groups,
#'   which affects [fit_solomon_sem_latent()] and [invariance_solomon()].
#'   The analysis of designs with several treatments in [fit_solomon_glm()] is
#'   experimental. The rule for error control set before its first
#'   simulation study (issue #45) was not met for two of the omnibus tests
#'   that the analysis then computed, with three treatments and 10
#'   participants per group. A small-sample test has replaced them, and its
#'   simulation study has not yet run. The pre-specified rules of their
#'   simulation studies were not met for [fit_solomon_mmrm()]
#'   (issue #57) and for [fit_solomon_mi()], [tipping_point_solomon()], and
#'   [plot_tipping_point()] (issue #82). [analysis_plan_solomon()] stays
#'   experimental until researchers have used it (issue #81).
#' - **Deprecated.** A former name that still works, with a warning. Its
#'   help page names the replacement.
#'
#' solomonR 0.8.0 settled the interface (issue #83). The outcome arguments
#' are `y_post` and `y_pre` everywhere, a fitted model is passed as `fit`,
#' and the planning functions share one argument order: `n` (or `power`),
#' `delta`, `sens`, `rho`, `sigma`, `alpha`. Each function that takes data
#' vectors also takes an optional `data` data frame.
#'
#' solomonR 1.0.0 settled the output (issue #110). The fits and analyses
#' listed in [solomon_output] return the Solomon contrasts in a table named
#' `effects` (`results` in [compare_solomon_methods()] and
#' [tipping_point_solomon()], whose rows come from several fits), with one
#' order of columns and one set of contrast labels, beside the confidence
#' level `conf_level`, and [`tidy()`][solomon_output] returns that table.
#' [solomon_output] also names the results that have no such table, and
#' states which parts of a result are stable and which are not.
#'
#' @references
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Henry, L., & Wickham, H. (2026). *lifecycle: Manage the life cycle of
#' your package functions* (Version 1.0.5) \[R package\].
#' https://doi.org/10.32614/CRAN.package.lifecycle
#'
#' Huck, S. W., & Sandler, H. M. (1973). A note on the Solomon 4-group design:
#' Appropriate statistical analyses. *The Journal of Experimental Education,
#' 42*(2), 54–55. https://doi.org/10.1080/00220973.1973.11011460
#'
#' Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
#' Meta-analysis and the Solomon four-group design. *The Journal of Experimental
#' Education, 62*(4), 361–376. https://doi.org/10.1080/00220973.1994.9944140
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' van Engelenburg, G. (1999). *Statistical analysis for the Solomon four-group
#' design* (Research Report 99-06). University of Twente. ERIC.
#' https://eric.ed.gov/?id=ED435692
#'
#' Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of the
#' Solomon four-group design: A meta-analytic approach. *Psychological Bulletin,
#' 104*(1), 150–154. https://doi.org/10.1037/0033-2909.104.1.150
#'
#' @keywords Solomon four-group ANCOVA permutation maximum-likelihood SEM
#' @name solomonR
NULL

# ---- helpers ----

# The mean pretest among the pretested participants a model uses: the
# complete cases of `df`, which holds the model's variables, including the
# uncentered `pre_obs`. fit_solomon_glm(), its several-treatment path, and
# fit_solomon_mmrm() center the pretest at this mean, as fit_solomon_ml()
# does (van Engelenburg, 1999), so that the pretesting coefficient compares
# pretested and unpretested participants at the pretested participants'
# mean pretest (issue #104). Centering changes neither the fitted values nor
# the treatment contrasts. Without any analyzable pretested participant
# there is nothing to center, and the model's own checks report the problem.
.pretest_center <- function(df) {
  used <- stats::complete.cases(df) & df$pretested %in% 1
  if (!any(used)) return(0)
  mean(df$pre_obs[used])
}

# The participants whose pretests define the other center,
# `pretest_center = "observed"` (issue #135): every pretested participant
# with an observed pretest, whether or not the posttest, the condition, a
# covariate, or the exposure was observed. `df` holds the model's variables,
# with `pre_obs` the pretest (centered or not) in the pretested rows; one
# logical value per row. The participants of .pretest_center() are among
# them, so the two centers are the same number when no pretested
# participant with a pretest is outside the model. `kept` flags the
# pretested participants whom `missing_pretest = "indicator"` keeps without
# a pretest (issue #142): the 0 in their `pre_obs` is not a pretest, so
# they are left out. NULL when no participant is kept that way.
.in_pretest_center <- function(df, kept = NULL) {
  observed <- df$pretested %in% 1 & !is.na(df$pre_obs)
  if (is.null(kept)) observed else observed & !kept
}

# Both centers, from `df` with the uncentered `pre_obs`: `analyzed`, the
# default, by .pretest_center() itself, and `observed`, the mean over
# .in_pretest_center(), with the same fallback to 0 when there is no such
# participant (the model's own checks then report the problem).
.pretest_centers <- function(df) {
  observed <- .in_pretest_center(df)
  c(analyzed = .pretest_center(df),
    observed = if (any(observed)) mean(df$pre_obs[observed]) else 0)
}

# The participants behind the two centers (issue #135). `x` is the
# uncentered pretest; `in_center` flags the pretested participants with a
# pretest (the "observed" set), `in_model` those in the model,
# `no_posttest` those without a posttest, and `no_condition` those whose
# condition was not recorded. Returns the mean pretest of those of them
# outside the model (`mean_outside`; NA when there are none) and `n`: how
# many are in the model (`analyzed`), how many there are in all
# (`observed`), and, of those outside the model, how many have a condition
# but no posttest (`no_posttest`) and, when there are any, how many have no
# condition (`no_condition`; issue #213). One who lacks both is in the
# second number only. The rest lack a covariate or the exposure.
.pretest_center_parts <- function(x, in_center, in_model, no_posttest, no_condition) {
  inside <- in_center & in_model
  outside <- in_center & !in_model
  unknown <- sum(outside & no_condition)
  list(
    mean_outside = if (any(outside)) mean(x[outside]) else NA_real_,
    n = c(analyzed = sum(inside), observed = sum(in_center),
          no_posttest = sum(outside & no_posttest & !no_condition),
          if (unknown > 0L) c(no_condition = unknown))
  )
}

# The rows of the model data `df` whose condition was not recorded: `treat`
# in a four-group design, and `condition` with several treatments.
.no_condition <- function(df) {
  is.na(if ("condition" %in% names(df)) df$condition else df$treat)
}

# The other center of a fit (issue #135): "observed" for the default, and
# "analyzed" for pretest_center = "observed".
.other_center <- function(center) {
  if (identical(center, "observed")) "analyzed" else "observed"
}

# The attrition of each Solomon group and, on the identity link, the
# offsets at which the default center is right (issue #135), for
# `pretest_sensitivity`. `condition` names each participant's condition (NA
# when it was not recorded), `levels` the conditions in order (the control
# first), `pretested` and `y` the indicator and the posttest, and `in_model`
# the rows the model used. `slope` is the pretest slope and `centers` the
# two centers.
#
# - `attrition`: for each group, the number of participants, the number
#   without a posttest, and their share.
# - `delta`: for each unpretested group, its number of participants, its
#   share outside the model (m0), and the difference between its dropouts'
#   and its completers' mean posttest at which the pretest effect at the
#   "observed" center equals the default's, b (c_B - c_A) / m0 (National
#   Research Council, 2010, pp. 88-89; Mavridis et al., 2015, sec. 2): NA
#   where m0 is zero. The delta parameterization is on the scale of the
#   posttest, so `delta` is NULL off the identity link.
.pretest_attrition <- function(condition, levels, pretested, y, in_model, slope, centers,
                               identity) {
  group_condition <- rep(levels, 2L)
  group_pretested <- rep(c(1L, 0L), each = length(levels))
  lost <- is.na(y)
  counts <- vapply(seq_along(group_condition), function(i) {
    member <- pretested %in% group_pretested[i] & condition %in% group_condition[i]
    c(sum(member), sum(member & lost))
  }, numeric(2))
  n <- as.integer(counts[1, ])
  missing <- as.integer(counts[2, ])
  attrition <- list2DF(list(
    group = paste0(ifelse(group_pretested == 1L, "Pretested", "Unpretested"), ", ",
                   group_condition),
    condition = group_condition, pretested = group_pretested,
    n = n, posttest_missing = missing, share = ifelse(n > 0L, missing / n, NA_real_)
  ))
  delta <- NULL
  if (identity) {
    outside <- vapply(levels, function(level) {
      member <- pretested %in% 0L & condition %in% level
      c(sum(member), sum(member & !in_model))
    }, numeric(2))
    n0 <- as.integer(outside[1, ])
    m0 <- ifelse(n0 > 0L, unname(outside[2, ]) / n0, NA_real_)
    gap <- slope * (centers[["observed"]] - centers[["analyzed"]])
    delta <- list2DF(list(
      condition = levels, n = n0, m0 = m0,
      delta = ifelse(is.finite(m0) & m0 > 0, gap / m0, NA_real_)
    ))
  }
  list(attrition = attrition, delta = delta)
}

# `pretest_sensitivity` of a fit with a pretest covariate (issue #135): the
# pretest effects at both centers and their difference, with what the
# printed block and check_solomon_missing() report. `rows` holds the pretest
# rows of the effects table at the center used (`center`) and at the other
# center (`other`; NULL when the two centers are the same number, in which
# case the rows are copied). `keys` names the columns that index the rows
# before `contrast` (`comparison` for several treatments, `occasion` for
# repeated posttests). `parts` comes from .pretest_center_parts(), `centers`
# from .pretest_centers(), and `attrition` from .pretest_attrition();
# `slope` is the pretest slope (one per occasion for repeated posttests,
# named by occasion), `identity` whether the link is the identity, and
# `note` the reason the other center's standard errors are missing, if they
# are.
.pretest_sensitivity <- function(used, other, center, keys, parts, centers, slope, identity,
                                 attrition, note = NULL) {
  differ <- parts$n[["observed"]] > parts$n[["analyzed"]]
  if (!differ || is.null(other)) other <- used
  analyzed <- if (center == "analyzed") used else other
  observed <- if (center == "analyzed") other else used
  columns <- names(used)
  both <- lapply(stats::setNames(columns, columns), function(column) {
    c(analyzed[[column]], observed[[column]])
  })
  both$center <- rep(c("analyzed", "observed"), each = nrow(used))
  effects <- .effects_table(list2DF(both), keys = c(keys, "center"))
  difference <- list2DF(c(
    lapply(stats::setNames(c(keys, "contrast"), c(keys, "contrast")), function(column) {
      analyzed[[column]]
    }),
    list(analyzed = analyzed$estimate, observed = observed$estimate,
         difference = analyzed$estimate - observed$estimate)
  ))
  m1 <- if (parts$n[["observed"]] > 0L) {
    (parts$n[["observed"]] - parts$n[["analyzed"]]) / parts$n[["observed"]]
  } else {
    NA_real_
  }
  list(
    effects = effects,
    difference = difference,
    slope = slope,
    m1 = m1,
    pretest_means = c(analyzed = centers[["analyzed"]], not_analyzed = parts$mean_outside),
    delta = attrition$delta,
    predicted = if (identity && length(slope) == 1L) {
      slope * (parts$mean_outside - centers[["analyzed"]])
    } else {
      NA_real_
    },
    attrition = attrition$attrition,
    differ = differ,
    note = note
  )
}

# Each analyzed participant's influence on the coefficients of a GLM fit,
# (X'WX)^{-1} x_i w_i e_i, with w_i the working weight and e_i the working
# residual, so that the sum of the cross-products is the HC0 covariance; and
# the hat values h_i, by which HC3 divides each influence by 1 - h_i
# (MacKinnon & White, 1985). One row per row the model used.
#
# Both come from the QR decomposition W^(1/2) X = QR that the fit computed:
# the influence is R^{-1} q_i w_i^(1/2) e_i and the hat value is ||q_i||^2,
# with q_i the ith row of Q. Forming X'WX instead squares the condition
# number of the design, so that a covariate far from zero relative to its
# spread made it numerically singular (issue #137). The decomposition holds
# the rows whose working weight is positive: a row of weight zero, which
# glm.fit() leaves out, has no influence and a hat value of zero. Should the
# fit hold no decomposition of exactly those rows, the weighted design is
# decomposed again, with the fit's tolerance.
#
# With `map`, a matrix whose columns are the coefficients, the influence is
# that on the combinations map %*% b, one column for each row of `map`:
# q_i' R^{-T} map' w_i^(1/2) e_i, with R^{-T} map' from backsolve(). That
# keeps a combination accurate whose terms are large and cancel, such as the
# intercept of covariates as given computed from their standardized
# coefficients (.given_vcov()), where the influences on the terms, combined
# afterwards, would carry their rounding error into it.
#
# The columns of the decomposition are the coefficients q$pivot, taken by
# position: two coefficients can share a name (.scaled_columns()).
#
# When a row's hat value is 1 (above .hc3_leverage_limit), the result also
# holds `weight`: each participant's weight in each coefficient, or in each
# combination of `map`, q_i' R^{-T} map', the influence before it is
# multiplied by w_i^(1/2) e_i (issue #173; .hc3_influence()). It is NULL
# otherwise.
.glm_influence <- function(model, map = NULL) {
  cf <- stats::coef(model)
  w <- model$weights
  e <- model$residuals
  good <- w > 0
  q <- model$qr
  if (is.null(q) || nrow(q$qr) != sum(good)) {
    X <- stats::model.matrix(model)[good, , drop = FALSE]
    q <- qr(sqrt(w[good]) * X, tol = if (is.null(q$tol)) 1e-11 else q$tol)
  }
  rank <- seq_len(q$rank)
  Q <- qr.Q(q)[, rank, drop = FALSE]
  hat <- numeric(length(w))
  hat[good] <- rowSums(Q^2)
  pivot <- q$pivot[rank]
  leverage <- any(hat > .hc3_leverage_limit)
  if (!is.null(map)) {
    B <- backsolve(qr.R(q)[rank, rank, drop = FALSE], t(map[, pivot, drop = FALSE]),
                   transpose = TRUE)
    influence <- matrix(0, length(w), nrow(map), dimnames = list(NULL, rownames(map)))
    influence[good, ] <- (Q * (sqrt(w[good]) * e[good])) %*% B
    weight <- NULL
    if (leverage) {
      weight <- influence
      weight[good, ] <- Q %*% B
    }
    return(list(influence = influence, hat = hat, weight = weight))
  }
  influence <- matrix(0, length(w), length(cf), dimnames = list(NULL, names(cf)))
  influence[good, pivot] <- t(backsolve(qr.R(q)[rank, rank, drop = FALSE],
                                        t(Q * (sqrt(w[good]) * e[good]))))
  weight <- NULL
  if (leverage) {
    weight <- influence
    weight[good, pivot] <- t(backsolve(qr.R(q)[rank, rank, drop = FALSE], t(Q)))
    weight <- weight[, !is.na(cf), drop = FALSE]
  }
  list(influence = influence[, !is.na(cf), drop = FALSE], hat = hat, weight = weight)
}

# The variance that estimated sample means add to a contrast evaluated at
# them (issue #104). A pretest effect compares the pretested participants at
# their mean pretest with the unpretested participants, whose expected
# pretest that mean estimates. The mean is itself an estimate: treating it
# as a fixed number leaves out b^2 Var(mean), with b the pretest slope.
#
# Here a contrast depends, to first order, on the sum over the samples in
# `set` of each sample's mean of `a`. `a` and `set` run over participants;
# `set` is NA for those in no sample. Stacking the estimating equations of
# the means with the model's (Stefanski & Boos, 2002) gives the variance of
# that sum, `v`, and its covariance with the coefficients, `cross` (a vector
# over the coefficients), in the covariance type of the fit:
# - "none" (model-based): s^2 / n in each sample, and no covariance with the
#   coefficients, which is zero when the model is correctly specified;
# - "HC3": the jackknife form, sum (a_i - mean)^2 / (n - 1)^2 in each
#   sample, and the covariance from the HC3-scaled influences (which equal
#   the jackknife changes in the coefficients of a linear model);
# - "CR2": the CR2 covariance of the sample means (Bell & McCaffrey, 2002)
#   with Satterthwaite degrees of freedom (Pustejovsky & Tipton, 2018), and
#   the covariance from cluster sums with the small-sample factor G / (G - 1).
# `df` is the degrees of freedom of `v`: n - 1 for one sample, combined by
# the Welch-Satterthwaite formula over several, or Satterthwaite's for CR2.
#
# A sample may hold participants who are not in the model: the mean pretest
# of `pretest_center = "observed"` is taken over every pretested participant
# with a pretest, with or without a posttest (issue #135). `used` then flags,
# among the participants `a` and `set` run over, those the model used, in
# the model's row order; by default all of them, which is the computation
# for the default center. Each sum runs over the participants who
# contribute to it:
# - `v` over every member of a sample, in the model or not, with n their
#   number;
# - `cross` over the members who are in the model, because a participant
#   outside the model has no influence on the coefficients (and leaving one
#   out changes the mean and not the coefficients). With CR2, a cluster's
#   sum of the deviations takes every member of the sample in the cluster,
#   and G counts the clusters with a participant in the model or in a
#   sample.
# `cluster` runs over the same participants as `a`.
.center_terms <- function(model, robust, a, set, cluster = NULL, used = NULL) {
  if (is.null(used)) used <- rep(TRUE, length(a))
  in_set <- !is.na(set)
  set <- factor(set)
  n_s <- as.numeric(table(set)[as.character(set)])
  dev <- numeric(length(a))
  dev[in_set] <- a[in_set] - stats::ave(a[in_set], set[in_set])
  n_coef <- sum(!is.na(stats::coef(model)))
  cross <- stats::setNames(numeric(n_coef), names(stats::coef(model))[!is.na(stats::coef(model))])
  # Means of constants, such as standardized risks without covariates, add
  # nothing.
  if (!any(in_set) || max(abs(dev)) <= 1e-12 * max(1, abs(a[in_set]))) {
    return(list(v = 0, cross = cross, df = Inf))
  }

  # Welch-Satterthwaite degrees of freedom over the samples.
  sample_df <- function(v_by_set) {
    n <- as.numeric(table(set))
    keep <- v_by_set > 0
    if (!any(keep)) return(Inf)
    sum(v_by_set[keep])^2 / sum(v_by_set[keep]^2 / (n[keep] - 1))
  }

  if (robust == "CR2") {
    # A sample whose values are all equal adds no variance, and would
    # distort the Satterthwaite degrees of freedom, which depend on the
    # design and not on the residuals.
    varies <- tapply(abs(dev[in_set]), set[in_set], max) > 1e-12 * max(1, abs(a[in_set]))
    in_set <- in_set & set %in% names(varies)[varies]
    rows <- data.frame(a = a[in_set], set = droplevels(set[in_set]))
    one <- nlevels(rows$set) == 1L
    m <- if (one) stats::lm(a ~ 1, data = rows) else stats::lm(a ~ 0 + set, data = rows)
    Vm <- clubSandwich::vcovCR(m, cluster = cluster[in_set], type = "CR2")
    lc <- as.data.frame(clubSandwich::linear_contrast(
      m, vcov = Vm, contrasts = matrix(1, nrow = 1, ncol = length(stats::coef(m))),
      test = "Satterthwaite"
    ))
    # Each participant's influence on the coefficients: zero outside the
    # model.
    infl <- matrix(0, length(a), n_coef)
    infl[used, ] <- .glm_influence(model)$influence
    u <- numeric(length(a))
    u[in_set] <- dev[in_set] / n_s[in_set]
    # The participants of the stacked equations: in the model or in a sample.
    stacked <- used | in_set
    by_cluster <- cluster[stacked]
    G <- length(unique(by_cluster))
    cross[] <- G / (G - 1) * colSums(
      rowsum(infl[stacked, , drop = FALSE], by_cluster) * rowsum(u[stacked], by_cluster)[, 1]
    )
    return(list(v = lc$SE^2, cross = cross, df = lc$df))
  }

  if (robust == "HC3") {
    u <- numeric(length(a))
    u[in_set] <- dev[in_set] / pmax(n_s[in_set] - 1, 1)
    # A participant at leverage 1 adds its limit, 0, to the covariance; a
    # contrast that depends on that participant has no HC3 standard error,
    # which the caller reports as NA (issue #173; .hc3_influence()).
    cross[] <- colSums(.hc3_influence(model)$G * u[used])
  } else {
    u <- numeric(length(a))
    u[in_set] <- dev[in_set] / sqrt(n_s[in_set] * pmax(n_s[in_set] - 1, 1))
  }
  v_by_set <- as.numeric(tapply(u[in_set]^2, set[in_set], sum))
  list(v = sum(v_by_set), cross = cross, df = sample_df(v_by_set))
}

# The clusters a clustered (CR2) fit needs for the "observed" center (issue
# #135): those of every pretested participant whose pretest enters it,
# including those who are not in the model (`outside` flags them), because
# the cluster-robust variance of the mean pretest, and its covariance with
# the coefficients, are built from cluster sums. A participant is outside
# the model for want of a posttest, a recorded condition, a covariate, or
# the exposure. With `pretest_center = "observed"` a missing cluster stops
# the fit; with the default it only leaves the other center's standard
# errors missing (`stop = FALSE` returns the message instead).
.check_center_clusters <- function(cluster, outside, stop = TRUE) {
  missing <- sum(is.na(cluster[outside]))
  if (!missing) return(NULL)
  message <- paste0(
    "`cluster` is missing for ", missing, " pretested participant(s) who have a ",
    "pretest and are not in the model (no posttest, condition, covariate, or exposure). ",
    "With pretest_center = \"observed\" their pretests enter the analysis, whose ",
    "cluster-robust variance needs their clusters."
  )
  if (stop) stop(message, call. = FALSE)
  message
}

# The terms of the center used and of the other center (issue #135), for
# the four-group and the several-treatment paths of fit_solomon_glm(). `df`
# holds the model's variables with the centered `pre_obs`, `x` is the
# uncentered pretest, `in_model` flags the rows the model used, `model` is
# the fit the covariance comes from (the complete-case refit for CR2),
# `cluster` the cluster of every row, and `cluster_fit` those of the rows
# in the model (CR2 only). The analyzed center's terms are computed as
# before #135: over the model's rows, with their clusters. The other
# center's are computed only when the two centers differ; with the default
# and CR2, a missing cluster of a participant outside the model leaves them
# out, with `note` saying so, while with pretest_center = "observed" it
# stops the fit. Returns `center`, `other`, `note`, `parts`
# (.pretest_center_parts()), and `differ`.
.center_terms_both <- function(df, x, in_model, model, robust, cluster, cluster_fit,
                               pretest_center) {
  in_observed <- .in_pretest_center(df)
  parts <- .pretest_center_parts(x, in_observed, in_model, is.na(df$y), .no_condition(df))
  differ <- parts$n[["observed"]] > parts$n[["analyzed"]]
  terms_analyzed <- function() {
    .center_terms(
      model, robust,
      a = df$pre_obs[in_model],
      set = ifelse(df$pretested[in_model] == 1L, "pretested", NA_character_),
      cluster = if (robust == "CR2") cluster_fit
    )
  }
  terms_observed <- function() {
    .center_terms(
      model, robust,
      a = df$pre_obs,
      set = ifelse(in_observed, "pretested", NA_character_),
      cluster = if (robust == "CR2") cluster,
      used = in_model
    )
  }
  center <- NULL
  other <- NULL
  note <- NULL
  if (pretest_center == "analyzed") {
    center <- terms_analyzed()
    if (differ) {
      if (robust == "CR2") {
        note <- .check_center_clusters(cluster, in_observed & !in_model, stop = FALSE)
        if (!is.null(note)) {
          note <- paste(note, "The standard errors at that center are not given.")
        }
      }
      if (is.null(note)) other <- terms_observed()
    }
  } else {
    if (robust == "CR2") .check_center_clusters(cluster, in_observed & !in_model)
    center <- terms_observed()
    if (differ) other <- terms_analyzed()
  }
  list(center = center, other = other, note = note, parts = parts, differ = differ)
}

# The pretest effects at the other center (issue #135), without a refit:
# moving the center by `shift` moves a pretest effect by its weight on the
# pretesting coefficient times the pretest slope times `shift`, so in the
# fitted model it is the contrast L + shift L["pretested"] e_pre_obs.
# `Ls` holds the contrasts of the pretest effects, `contrast` their labels,
# `comparison` (for several treatments) their comparisons, and `estimate` a
# function that estimates a contrast with the other center's terms, as in
# the effects table. With `no_se`, the other center has no standard errors
# (a CR2 fit without a cluster; see .center_terms_both()).
.other_center_rows <- function(Ls, contrast, shift, estimate, comparison = NULL, no_se = FALSE) {
  rows <- do.call(rbind, Map(function(L, label) {
    L[["pre_obs"]] <- L[["pre_obs"]] + shift * L[["pretested"]]
    est <- estimate(L)
    data.frame(contrast = label, estimate = est[["estimate"]],
               std.error = est[["std.error"]], statistic = est[["statistic"]],
               df = est[["df"]], p.value = est[["p.value"]],
               conf.low = est[["conf.low"]], conf.high = est[["conf.high"]],
               stringsAsFactors = FALSE)
  }, unname(Ls), contrast))
  if (!is.null(comparison)) rows <- cbind(comparison = comparison, rows, stringsAsFactors = FALSE)
  if (no_se) rows[setdiff(.solomon_effect_columns, c("contrast", "estimate"))] <- NA_real_
  rownames(rows) <- NULL
  rows
}

# Welch-Satterthwaite degrees of freedom of a sum of independent variance
# components `v` with degrees of freedom `df` (Satterthwaite, 1946; Welch,
# 1947).
.welch_df <- function(v, df) {
  v <- pmax(v, 0)
  keep <- v > 0
  if (!any(keep)) return(min(df))
  sum(v[keep])^2 / sum(v[keep]^2 / df[keep])
}

# The variance a GLM fit's contrast `L` (a vector over the coefficients)
# adds when it is evaluated at the estimated mean pretest: the contrast
# moves by L["pretested"] * b_x for each unit the mean moves, so it gains
# (L["pretested"] b_x)^2 v + 2 L["pretested"] b_x L'cross, from
# .center_terms() (`center`). Returns the variance of L'b, `variance`, the
# added part, `added`, and, with `df_contrast`, the degrees of freedom: those
# of the contrast for HC3 and model-based fits, whose reference
# distribution has the residual degrees of freedom of the model, and for CR2
# their Welch-Satterthwaite combination with those of the mean.
.center_adjusted <- function(L, cf, V, center, robust, df_contrast) {
  variance <- as.numeric(t(L) %*% V %*% L)
  k <- if (is.null(center) || !"pretested" %in% names(L)) 0 else L[["pretested"]] * cf[["pre_obs"]]
  if (!is.finite(k) || k == 0) return(list(variance = variance, added = 0, df = df_contrast))
  # `cross` runs over the coefficients in their order, as `L` does; by
  # position, since two coefficients can share a name (.scaled_columns()).
  weights <- if (length(center$cross) == length(L)) L else L[names(center$cross)]
  v_contrast <- variance + 2 * k * sum(weights * center$cross)
  v_center <- k^2 * center$v
  df <- if (robust == "CR2") {
    .welch_df(c(v_contrast, v_center), c(df_contrast, center$df))
  } else {
    df_contrast
  }
  list(variance = v_contrast + v_center, added = v_contrast + v_center - variance, df = df)
}

# NA for an element that objects made by earlier versions lack.
.null_na <- function(x) if (is.null(x)) NA_real_ else x

#' Convert p-value to Z (one-tailed) for Stouffer's method
#'
#' `r lifecycle::badge("stable")`
#'
#' @param p numeric vector of p-values assumed one-tailed and aligned in the same direction
#' @return A numeric vector of z scores, one for each p-value: the standard
#'   normal quantile of `1 - p`.
#' @references
#' Stouffer, S. A., Suchman, E. A., DeVinney, L. C., Star, S. A., & Williams, R.
#' M., Jr. (1949). *The American soldier: Adjustment during army life* (Vol. 1).
#' Princeton University Press.
#' @examples
#' p_to_z(c(0.05, 0.025, 0.5))
#' @export
p_to_z <- function(p) {
  stats::qnorm(1 - p)
}

#' Stouffer's Z combiner (Walton Braver & Braver, 1988, Test I)
#'
#' `r lifecycle::badge("stable")`
#' Combine one-tailed p-values that test the *same directional* hypothesis into
#' a single Z. This is provided to reproduce the Walton Braver & Braver (1988)
#' meta-analytic option (Test I) for the Solomon four-group design. Use cautiously and document assumptions about homogeneity; see
#' the 1988–1990 exchanges for caveats.
#'
#' Walton Braver and Braver (1988, p. 152) convert the one-tailed p-value of
#' each test to z and refer the combined z to a normal table. Their worked
#' example reports z = 2.05 with p = .040 (p. 153), the two-tailed value, so
#' [fit_solomon_classic()] judges Test I by `p_meta_two_tailed`. The one-tailed
#' value is also returned.
#' @param p numeric vector of one-tailed p-values (same direction)
#' @return A list with:
#'   - `z_meta`: the combined z, the sum of the z scores divided by the
#'     square root of their number.
#'   - `p_meta_two_tailed`: its two-tailed p-value.
#'   - `p_meta_one_tailed`: its one-tailed p-value, in the direction of the
#'     p-values supplied.
#' @references
#' Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
#' Meta-analysis and the Solomon four-group design. *The Journal of Experimental
#' Education, 62*(4), 361–376. https://doi.org/10.1080/00220973.1994.9944140
#'
#' Stouffer, S. A., Suchman, E. A., DeVinney, L. C., Star, S. A., & Williams, R.
#' M., Jr. (1949). *The American soldier: Adjustment during army life* (Vol. 1).
#' Princeton University Press.
#'
#' Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of the
#' Solomon four-group design: A meta-analytic approach. *Psychological Bulletin,
#' 104*(1), 150–154. https://doi.org/10.1037/0033-2909.104.1.150
#' @examples
#' stouffer_solomon(c(0.10, 0.11))
#'
#' # Walton Braver and Braver's (1988, p. 153) example: the ANCOVA (p = .0993)
#' # and the t test (p = .2127), halved to one-tailed p-values in the
#' # direction of the effect, give z = 2.05 and p = .040.
#' stouffer_solomon(c(0.0993, 0.2127) / 2)
#' @export
stouffer_solomon <- function(p) {
  stopifnot(all(is.finite(p)), all(p > 0 & p < 1))
  z <- p_to_z(p)
  z_meta <- sum(z) / sqrt(length(z))
  list(z_meta = z_meta, p_meta_two_tailed = 2 * stats::pnorm(-abs(z_meta)),
       p_meta_one_tailed = 1 - stats::pnorm(z_meta))
}

#' Fit the unified GLM for a Solomon Four-Group design
#'
#' `r lifecycle::badge("stable")`
#' Fits one generalized linear model to all four Solomon groups and reports
#' four Solomon contrasts: the equal-weighted average treatment effect, the
#' Pretest x Treatment (sensitization) contrast, and the treatment effect
#' within each pretesting condition. It also reports the pretest (testing)
#' effect among controls, among treated participants, and averaged over the
#' two (see "The pretest effect").
#'
#' When `y_pre` is supplied, it enters the model as `pre_obs`: in the
#' pretested groups, the pretest score minus the mean pretest of the
#' pretested participants in the model (returned as `pretest_mean`), and in
#' the unpretested groups 0, so the structurally absent pretests do not
#' remove Groups 3 and 4.
#' This is the model Newman et al. (1990) proposed for the design, which they
#' call a pseudo-analysis of covariance (pp. 94, 98), written with treatment
#' and pretest indicators in place of their group indicators (equation 7,
#' p. 98); the two forms give the same fitted values. Each group keeps its
#' own mean, so the pretest slope is estimated within the pretested groups,
#' and the unpretested groups' means are not adjusted (p. 98). They tested
#' the interaction as the restriction b1 = b3 + b2 - b4 on the group
#' coefficients (p. 98), the difference of differences that the Pretest x
#' Treatment contrast estimates. With `robust = "none"`, the fit reproduces
#' their pretest slope (.55264, p. 98), their within-groups sum of squares,
#' and their tests of the treatment (F = 21.01) and the interaction
#' (F = 0.21, printed .22) (Table 3, p. 100). Centering changes neither the
#' fitted values nor the treatment contrasts; it makes the pretesting
#' coefficient the pretest effect among controls at the pretested
#' participants' mean pretest, as in [fit_solomon_ml()], the mean at which
#' Newman et al. took their adjusted means (p. 101). Without centering, the
#' coefficient would compare the two control groups at a pretest score of 0,
#' which treats the unpretested participants as if they had scored 0, the
#' adjustment Newman et al. cautioned against (p. 98).
#' solomonR adds the named contrasts with confidence intervals, the pretest
#' effects, robust and cluster-robust inference, other families, and designs
#' with several treatments. Regression adjustment for baseline covariates in
#' randomized experiments, and the case for pairing it with
#' heteroskedasticity-robust standard errors, is discussed by Lin (2013).
#' Pretested participants who have a posttest but no pretest score are kept
#' or left out, as `missing_pretest` says, with a classed warning
#' (`solomonR_missing_pretest_warning`); a missing pretest is never imputed
#' from the treatment or the outcome. Linear, logistic, and Poisson fits
#' keep them by default. See "Pretested participants without a pretest".
#'
#' @section Inference:
#' - `robust = "HC3"` (default): heteroskedasticity-consistent covariance
#'   (MacKinnon & White, 1985), recommended for routine use and particularly
#'   below about 250 observations (Long & Ervin, 2000; Hayes & Cai, 2007).
#'   Heteroskedasticity is expected in the unified Solomon model: when the
#'   pretest predicts the posttest, adjusting for it reduces residual variance
#'   only in the pretested groups.
#' - `robust = "none"`: conventional model-based covariance.
#' - `robust = "CR2"`: bias-reduced cluster-robust covariance (Bell &
#'   McCaffrey, 2002) with Satterthwaite degrees of freedom (Pustejovsky &
#'   Tipton, 2018), computed with the clubSandwich package. Use this when
#'   participants are nested in clusters such as classrooms or sites. In the
#'   package's simulation of cluster-randomized Solomon designs (issue #19),
#'   CR2 tests exceeded the nominal level with four clusters per arm (Type I
#'   error up to 0.068 with no effect in any cluster); with few clusters, the
#'   cluster-level randomization test of [perm_solomon()] is preferred.
#'
#' Tests and confidence intervals use the same reference distribution. For
#' `"HC3"` and `"none"` it is the t distribution with residual degrees of
#' freedom when the dispersion is estimated, as in Gaussian models, which is
#' the conventional choice when t approximations are used with robust
#' standard errors (Imbens & Kolesár, 2016; Rajh-Weber et al., 2025). Families
#' with a fixed dispersion (binomial, Poisson, negative binomial) use the
#' normal distribution.
#' With a noncollapsible link (such as the logit) and `y_pre`, the
#' link-scale contrasts compare a treatment effect conditional on the pretest
#' among pretested participants with a marginal effect among unpretested
#' participants, who have no pretest. When the pretest predicts the outcome,
#' the Pretest x Treatment contrast is then nonzero even without
#' sensitization (Daniel et al., 2021): in the package's simulation study
#' (issue #43) it averaged 0.08 to 0.21 on the log-odds scale with no
#' sensitization present. Such fits give the classed warning
#' `solomonR_noncollapsible_warning`; for binary outcomes, estimate the
#' Solomon contrasts on a common scale with [marginal_solomon()]. It takes
#' the fit of a four-group design: for a design with several treatments,
#' subset the data to one treatment and the control and fit the subset.
#' Identity and log links are collapsible and are not affected.
#'
#' Count outcomes: with `family = poisson()`, the default HC3 covariance gives
#' the robust (quasi-likelihood) inference that Cameron and Trivedi (2013)
#' describe. The Poisson estimator stays consistent when the counts are not
#' Poisson, provided the mean is correctly specified (p. 72), whereas
#' model-based standard errors should not be used under overdispersion. The
#' Pearson dispersion statistic is returned as `dispersion` for description;
#' values well above 1 indicate overdispersion. Log-link rate ratios are
#' collapsible, so the noncollapsibility caution above does not apply.
#' Use `exposure` for counts observed over different times or exposures, and
#' [marginal_solomon()] for rate differences. No published Solomon study with
#' a count outcome has been identified, so applying these count-data methods
#' to the Solomon contrasts is a solomonR extension; its simulation validation
#' is on issue #44.
#'
#' `family = "negative_binomial"` fits the NB2 model, with variance
#' \eqn{\mu + \alpha\mu^2}, by maximum likelihood using `MASS::glm.nb()`
#' (Venables & Ripley, 2002). Its coefficient estimates stay consistent when the
#' counts are not negative binomial, provided the mean is correctly specified,
#' but its model-based standard errors do not, so robust standard errors are
#' advised (Cameron & Trivedi, 2013, pp. 84--85); the default HC3 covariance
#' provides them. The estimated \eqn{\theta = 1/\alpha} is returned as
#' `theta`. When the counts show little overdispersion, \eqn{\theta} does not
#' converge and a classed warning (`solomonR_theta_boundary_warning`) is
#' given. Clustered (CR2) negative-binomial fits are not supported.
#'
#' `family = MASS::negative.binomial(theta)` fits the NB2 model with the
#' \eqn{\theta} given, which its variance, \eqn{\mu + \mu^2/\theta}, leaves
#' without a dispersion to estimate (Cameron & Trivedi, 2013, p. 83). With
#' `robust = "none"` the covariance is therefore the inverse of the Fisher
#' information at that \eqn{\theta} (Cameron & Trivedi, 2013, Equation 3.31,
#' p. 82), with a dispersion of 1, and the tests use the normal distribution
#' (issue #205). [stats::summary.glm()] and [stats::vcov()] estimate a
#' dispersion for this family; give them `dispersion = 1` to get the same
#' standard errors from `model`. These standard errors need the right
#' \eqn{\theta}: one that is too small makes them too large, and one that is
#' too large makes them too small. HC3, the default, does not.
#'
#' In the package's pre-registered simulation (issue #62), which reused the
#' datasets of issue #44, the NB2 fit with HC3 met the coverage and Type I
#' tolerances in 85% of the overdispersed contrasts with 50 or 100
#' participants per cell, against 82% for robust Poisson. That fell short of
#' the 90% set in advance for recommending it, although its estimates were
#' on average 3.5% more precise with strong overdispersion. Robust Poisson
#' therefore remains the recommendation, and Poisson is preferred when there
#' is no evidence of overdispersion. Model-based NB2 standard errors fell
#' outside the coverage tolerance in 162 of 384 contrasts and should not be
#' used.
#'
#' The degrees of freedom are returned in the `df` columns (`Inf` for normal
#' reference distributions). Imbens and Kolesár (2016) further recommend
#' Bell-McCaffrey degrees of freedom for heteroskedasticity-robust intervals;
#' that refinement is under evaluation. For non-identity links, the contrasts
#' are on the link scale.
#'
#' In the package's simulation validation (issues #10 and #22), HC3 intervals
#' for the Solomon contrasts were conservative with 10 or fewer participants
#' per cell (mean coverage of nominal 95% intervals was 0.961 with 6 per cell
#' and 0.958 with 10, and the Pretest x Treatment test had a Type I error of
#' 0.034 with 6 per cell) and close to nominal with 20 or more (mean coverage
#' 0.951 to 0.954).
#'
#' Confidence intervals for the Wald partial R-squared use the noncentral F
#' method (Steiger, 2004) and are reported only for conventional Gaussian
#' fits; no corresponding interval is available with robust covariance.
#'
#' @section HC3 at leverage 1:
#' HC3 divides each participant's squared residual by (1 - h)^2, where h is
#' the participant's hat value, or leverage (MacKinnon & White, 1985). The
#' model fits a participant whose leverage is 1 exactly, so that term is
#' 0/0, and the HC3 standard error of every estimate that depends on the
#' participant is undefined. This happens when the pretest varies within
#' the pretested groups only through one participant, as when every pretest
#' in one pretested group is the same and all but one in the other are, or
#' when a covariate varies only through one participant, such as a factor
#' level that one participant alone holds. [validate_solomon()] does not
#' check for it.
#'
#' A participant is taken to be at leverage 1 when the hat value is above
#' 1 - 10^-8. The fit then gives a classed warning,
#' `solomonR_hc3_leverage_warning`, that names these participants by their
#' row numbers in the data and suggests `robust = "none"`, and returns the
#' row numbers as `hc3_leverage`. For each contrast and each coefficient,
#' the participant's weight in the estimate is computed from the model's
#' QR decomposition. When that weight is at most 10^-8 times the largest
#' weight in the estimate, the estimate does not depend on the participant,
#' whose term takes its limit, 0, and the estimate keeps its HC3 standard
#' error. Otherwise its standard error, statistic, p-value, interval, and
#' Wald R-squared are `NA`, and so are the entries of `vcov` that depend on
#' the participant. [sandwich::vcovHC()] returns `NaN` throughout in that
#' case, so the HC3 covariance is then computed from the QR decomposition.
#' For example, in the data of issue #173, where the pretest varies in that
#' way, the treatment effect among unpretested participants, which does not
#' depend on the pretested participants, keeps its HC3 standard error, and
#' the other three treatment contrasts and the three pretest effects are
#' `NA`. With `sensitization_contrast = "unadjusted"`, Pretest x Treatment,
#' and with several treatments the omnibus test of Pretest x Condition,
#' follow the leverages of the model they come from, the one without the
#' pretest, and so keep their results in those data. With several treatments, an omnibus test is `NA` when one of its
#' contrasts is, and so are the denominator degrees of freedom of a
#' small-sample (AHT) test. A comparison whose p-value is `NA` still counts
#' in the Holm or Bonferroni adjustment of the other comparisons, as if its
#' p-value were the largest, so their adjustment is conservative. The same
#' rule gives `NA` in the delta method of
#' [marginal_solomon()], in the cell means of [plot_sensitization()], and
#' in [fit_solomon_mi()]. Model-based standard errors (`robust = "none"`)
#' are defined at leverage 1. The rule is not applied to CR2 fits.
#'
#' A group with a single analyzable participant also has leverage 1, and
#' three of the four treatment contrasts depend on that participant. Under
#' HC3 the fit then stops with an error of class
#' `solomonR_hc3_singleton_error`. [validate_solomon()] reports such a group
#' as an error.
#'
#' @section The pretest effect:
#' Solomon (1949) added the unpretested groups to separate the effect of
#' taking the pretest from the effect of the treatment, and Campbell and
#' Stanley (1963/1966, p. 25) list the main effect of testing among the
#' quantities the design estimates. The effects table reports it after the
#' four treatment contrasts, as pretested minus unpretested participants:
#' - `Pretest effect | control`: among control participants;
#' - `Pretest effect | treated`: among treated participants;
#' - `Pretest main effect`: the equal-weighted average of the two.
#'
#' The two pretest effects differ by the Pretest x Treatment contrast (with
#' `y_pre`, by the one adjusted for the pretest, the default; see "Pretest x
#' Treatment when posttests are missing"): an interaction can be read as a treatment effect that depends on pretesting
#' or as a pretest effect that depends on treatment.
#'
#' With `y_pre`, the pretested groups are compared with the unpretested
#' groups at the pretested participants' mean pretest, where the centered
#' pretest is zero. Unpretested participants were never measured, but with
#' random assignment their expected pretest equals that of the pretested
#' participants (Solomon, 1949, p. 141), whose combined mean is its best
#' estimate (Solomon & Lessac, 1968, p. 147). Each pretest effect is therefore
#' the pretest-adjusted mean of a pretested group minus the mean of the
#' unpretested group in the same treatment condition: the differences between
#' the adjusted means that [plot_sensitization()] draws (except with
#' `sensitization_contrast = "unadjusted"`, when it draws the means of the
#' model without the pretest). Without `y_pre`, the
#' pretest effects are differences between the fitted cell means. When
#' posttests are missing, the mean pretest can be taken over two sets of
#' pretested participants; see "The pretest effect when posttests are
#' missing".
#'
#' That mean pretest is an estimate of the expected pretest, not a fixed
#' value, and the pretest effects shift by b for each point it shifts, where
#' b is the pretest slope. Their standard errors therefore include its sampling
#' variance, about b^2 s^2 / n for n pretested participants whose pretests
#' have variance s^2. The estimating equation of the mean is stacked with
#' those of the model (Stefanski & Boos, 2002): each pretest effect gains b^2
#' times the variance of the mean and 2b times the covariance of the mean
#' with the contrast, estimated in the fit's covariance type:
#' - with model-based covariance, the variance of the mean is s^2 / n, and
#'   the covariance is zero, as it is when the model is correctly specified;
#' - with HC3, the variance is in its jackknife form, and the covariance is
#'   estimated from the HC3-scaled influence of each participant on the
#'   coefficients;
#' - with CR2, the variance is the CR2 variance of the mean, and the
#'   covariance is estimated from cluster sums with the factor G / (G - 1)
#'   for G clusters. The degrees of freedom combine the Satterthwaite degrees
#'   of freedom of the contrast and of the mean by the Welch-Satterthwaite
#'   formula (Satterthwaite, 1946; Welch, 1947).
#'
#' With HC3 and model-based covariance, the reference distribution keeps the
#' residual degrees of freedom of the model. The treatment contrasts do not
#' depend on the mean, so their standard errors are unchanged. The coefficient
#' table reports the pretesting coefficient with the model's standard error,
#' which treats the mean as fixed, and the Wald R-squared of a pretest effect
#' uses its full standard error and has no interval.
#'
#' Treating the mean as fixed leaves its variance out at every sample size.
#' In a simulation check of this correction (not a pre-registered study;
#' 1,000 to 4,000 replications in each of 10 scenarios), with a
#' pretest-posttest correlation of .8 the 95% intervals of the pretest main
#' effect that treat the mean as fixed covered 0.90 of the time, with 30 and
#' with 100 participants per cell. With its variance included, the intervals
#' of the pretest effects covered 0.937 to 0.958 of the time, within the
#' Monte Carlo tolerance in all 82 cells: HC3, model-based, and CR2 fits of
#' four-group designs, including one whose pretest slope differed between
#' the treatment conditions, a design with two treatments, [fit_solomon_ml()]
#' with either inference, [fit_solomon_mmrm()], and the delta method of
#' [marginal_solomon()].
#'
#' On a link other than the identity, with `y_pre`, the pretest effects
#' compare the pretested participants' fitted mean at the mean pretest with
#' the unpretested participants' mean over their unmeasured pretests. With a
#' nonlinear link, a mean at the average pretest is not the average of the
#' means over the pretests, so these contrasts differ from the marginal pretest
#' effect even when the pretest has no effect. This holds for the log link
#' too, although its treatment rate ratios are collapsible.
#' [marginal_solomon()] estimates the pretest effects on a common scale, from
#' standardized risks or rates (Daniel et al., 2021).
#'
#' @section The pretest effect when posttests are missing:
#' Each pretest effect compares a pretested group, at a mean pretest (the
#' center), with the unpretested group in the same treatment condition. The
#' center stands in for the unpretested groups' expected pretest, which
#' random assignment makes equal to the pretested groups' (Solomon, 1949, p.
#' 141). With every posttest observed it is the mean pretest of both
#' pretested groups (Newman et al., 1990, p. 101). When posttests are
#' missing there are two candidates, and `pretest_center` chooses between
#' them:
#' - `"analyzed"` (the default): the mean pretest of the pretested
#'   participants in the model. It assumes that, within each treatment
#'   condition, the pretested and the unpretested groups lost the same kinds
#'   of participants. Random assignment makes that the natural case, unless
#'   taking the pretest itself changed who dropped out.
#' - `"observed"`: the mean of every observed pretest among the pretested
#'   participants, with or without a posttest. It assumes that the pretested
#'   groups' losses depend at most on the observed pretest, and that the
#'   unpretested groups' losses are unrelated to baseline as well as to the
#'   posttest. In the pretested groups this is missingness at random given
#'   the pretest (Seaman et al., 2013, Definition 3; the mapping is the
#'   package's inference), the assumption under which [fit_solomon_mi()]
#'   imputes; in one check on issue #135, normal-theory full-information
#'   maximum likelihood with the pretest gave the same pretest effects to
#'   three decimals. It needs the rows of the pretested participants without
#'   a posttest, with `y_post` missing; without them it gives the default.
#'
#' The two centers differ by m1 (x_in - x_out), and the pretest effects at
#' the two centers by b m1 (x_in - x_out), where b is the pretest slope, m1
#' the share of the pretested participants with a pretest who are not in
#' the model, and x_in and x_out the mean pretests of those in and out of
#' the model. The data cannot tell which center is right, because the
#' unpretested groups have no pretest (Campbell, 1957, p. 305), and no
#' published source decides between them. The default is a judgment, set out
#' with its reasons in the decision record posted on issue #135:
#' - Under the design's null hypothesis, that taking the pretest changes
#'   neither the posttest nor who stays, random assignment makes all groups
#'   lose the same kinds of participants, whatever drives the loss, and the
#'   default's test of a zero pretest effect keeps its level. In the record's
#'   check (500 data sets of 200 participants per group, about a third of
#'   the posttests lost by baseline in all four groups), the test of the
#'   pretest main effect at the .05 level rejected in 5% of the data sets at
#'   the default and in 54% at the observed center.
#' - The default fails only when taking the pretest changed who stayed,
#'   which is itself an effect of pretesting; it then reports that effect as
#'   an effect on scores, and can be wrong by up to the whole gap, as when
#'   taking the pretest itself caused the selective loss. When only the
#'   pretested groups lose posttests, by their pretest, the observed center
#'   is unbiased and the default is not. When pretesting only adds losses at
#'   random, the default is exact and the observed center is off by the
#'   whole gap. When the pretested groups lose by their pretest and the
#'   unpretested groups lose at random at the same rate, the loss rates do
#'   not differ and no diagnostic warns: the printed observed center is
#'   then the only check.
#' - The default keeps the design's own pretest effect. For the main effect
#'   it is, when every pretested participant has a pretest (see "Pretested
#'   participants without a pretest") and up to a term that vanishes when
#'   the two pretested groups keep equal
#'   numbers, the difference between the posttest means of the participants
#'   analyzed, as the design defines the effect (Solomon & Lessac, 1968, p.
#'   147). It does not depend on whether the data keep rows for participants
#'   without a posttest.
#'
#' Whenever the two centers differ, the printed fit gives the pretest
#' effects at both, their difference, and the shares of posttests missing,
#' and `pretest_sensitivity` returns them, with each group's attrition in
#' `pretest_sensitivity$attrition`; [report_solomon()] names the center,
#' its assumption, and the other center. On the identity link the print also
#' gives the delta line: for each unpretested group, the difference between
#' its dropouts' and its completers' mean posttest that the default assumes,
#' which is the difference the pretested dropouts' pretests predict for
#' them, scaled by the ratio of the loss rates; `"observed"` assumes 0. This
#' is the delta parameterization of the National Research Council (2010, pp.
#' 88--89) and Mavridis et al. (2015, sec. 2), and it assumes that the
#' pretested losses are at random given the pretest. [check_solomon_missing()]
#' gives the attrition checks.
#'
#' **Choosing.** Choose the center before the outcomes are seen, and report
#' the other as a sensitivity analysis (National Research Council, 2010,
#' Recommendation 9, p. 4, and Recommendation 15, p. 106; White et al.,
#' 2011). Specify `"observed"` in advance when there are grounds to believe
#' that the unpretested groups' losses are unrelated to baseline and to the
#' posttest. The clear case is
#' unpretested groups that lost no posttests, with a row for everyone
#' randomized to them. A burdensome pretest that adds losses makes the
#' default doubtful, but it does not make `"observed"` right. Loss rates
#' that differ between the pretest conditions suggest that pretesting
#' changed who dropped out, in which case neither center is free of
#' assumptions. When pretests are missing as well, the pretest effects at
#' `"observed"` also need them to be missing completely at random, and
#' `missing_pretest = "drop"` (see "The observed center" under "Pretested
#' participants without a pretest").
#'
#' **Cautions.**
#' - Moving the center changes what the coefficient of `pretested`
#'   measures, and nothing else in the model. Only the pretest effects, and
#'   that coefficient with its standard error and covariances, depend on the
#'   center; the treatment contrasts, Pretest x Treatment, and the fitted
#'   values do not, on the model's scale. On the risk or rate
#'   scale of [marginal_solomon()], Treatment | pretested, the average
#'   treatment effect, and Pretest x Treatment depend on it as well as the
#'   pretest effects.
#' - The gap above assumes one pretest slope for all conditions, as the
#'   model has.
#' - If the treatment conditions lost different kinds of participants,
#'   neither center gives both conditional pretest effects: in the record's
#'   case S3 (losses by baseline in the control arms and at random in the
#'   treated arms, alike in both pretest conditions) the default misstated
#'   both, although not their average when
#'   the pretested groups kept equal numbers, and the observed center
#'   misstated one of them and their average. The adjusted Pretest x
#'   Treatment, which does not depend on the center, can then be off as
#'   well; see "Pretest x Treatment when posttests are missing".
#'   [check_solomon_missing()] gives the selection of each pretested
#'   condition and, whenever a posttest is missing, the raw comparison of
#'   posttest means in each condition.
#' - When pretested participants with a posttest lack a pretest, the
#'   default (`missing_pretest = "indicator"`) corrects only the
#'   participants with a pretest for the center, and with
#'   `missing_pretest = "drop"` a loss that relates to baseline biases both
#'   centers alike. A fit without `y_pre` is not biased by the loss of
#'   pretests. See "Pretested participants without a pretest", which gives
#'   the validation study's results for the observed center.
#' - When loss depends on the posttest itself, both centers understate a
#'   real pretest effect: in a derivation reported on issue #135, a true
#'   effect of 0.3 gave 0.234 at the default and 0.174 at the observed
#'   center. Neither center protects a test of equivalence; see
#'   [equivalence_solomon()].
#' - The default's target is the pretest effect among the participants who
#'   would be analyzed in either pretest condition. It equals the effect in
#'   the randomized population only when the pretest effect does not vary
#'   with what drives the loss.
#'
#' @section Pretest x Treatment when posttests are missing:
#' With `y_pre`, the model adjusts Treatment | pretested for the pretest but
#' cannot adjust Treatment | unpretested, which has no pretest, and Pretest
#' x Treatment is their difference. When the treatment changes who drops
#' out in relation to baseline, the adjustment corrects the pretested
#' contrast and nothing corrects the unpretested one, so the adjusted
#' Pretest x Treatment carries the unpretested contrast's selection bias.
#' The unadjusted 2 x 2 analysis of the posttests, the design's own test of
#' sensitization (Campbell, 1957, p. 303), subtracts two contrasts that are
#' biased alike when both pretest conditions of each arm lost the same kinds
#' of participants. The decision record posted on issue #143 sets out what
#' follows.
#'
#' **Both are reported.** Whenever `y_pre` is given, the fit also fits the
#' model without the pretest (with any `covariates`) on the participants it
#' analyzed, and the print gives its Pretest x Treatment beside the adjusted
#' one, as the reporting guidance asks of any adjusted analysis (Moher et
#' al., 2010, item 18; European Medicines Agency, 2015, sec. 7.5, p. 11).
#' Both use the fit's covariance (HC3 by default), and the comparator goes
#' through the fit's own path: the covariates standardized for its
#' inference, its warnings given with the fit's, and the HC3 rule at
#' leverage 1. When a posttest is missing, the print adds their difference
#' and what explains it; that trigger is the package's own. `sensitization_check`
#' holds every number of the print.
#'
#' **The primary contrast is prespecified.** `sensitization_contrast`
#' chooses which estimate fills the Pretest x Treatment row of `effects`:
#' `"adjusted"` (the default, the released behavior) or `"unadjusted"`. It
#' is fixed before the data are seen and is never chosen by a test of the
#' data (European Medicines Agency, 2015, secs. 6.1 and 7.1; Moher et al.,
#' 2010, item 12b). With `"unadjusted"`, Pretest x Treatment is no longer
#' the difference of the two treatment effects beside it in the table, or of
#' the pretest effects at the center, all of which stay adjusted for the
#' pretest. The print gives the pretest effects of the model without the
#' pretest, whose difference it is. Without covariates they are the raw
#' pretest effects: differences of posttest means on the identity link, and,
#' on the log link, log ratios of the means or, with an exposure, of the
#' rates. Those rates are the observed ones in a Poisson or quasi-Poisson
#' fit; a fit of another family, such as the negative binomial, weights
#' participants with different exposures otherwise, and the rates it
#' estimates need not equal the observed ones. [perm_solomon()],
#' [equivalence_solomon()], and [plot_sensitization()] then use the
#' unadjusted contrast and name it, and [report_solomon()] says that it,
#' and with several treatments the omnibus test of Pretest x Condition,
#' come from the model without the pretest. [analysis_plan_solomon()]
#' recommends naming the unadjusted contrast when the treatment may change
#' who stays.
#'
#' **The gap, for the linear model.** In the linear model (the gaussian
#' family on the identity link) with one pretest slope b and no covariates,
#' adding the pretest changes only the pretested treatment contrast, so
#'
#' adjusted - unadjusted = -b (xbar_T - xbar_C),
#'
#' with xbar_T and xbar_C the mean pretests of the pretested participants
#' analyzed in the treated and control arms. The pretest difference splits
#' into randomization, the difference of the means of every observed
#' pretest, and selection by arm, s_T - s_C, where each arm's selection
#' shift s_t is its analyzed participants' mean pretest minus the mean of
#' every observed pretest in that arm, with a standard error from its
#' influence function (Stefanski & Boos, 2002). If both pretest conditions
#' of each arm lost the same kinds of participants, the adjusted test is
#' off by I = -b (s_T - s_C): the size of the imbalance times the
#' prognostic strength of the pretest. The print gives I in outcome units
#' and in units of the pooled within-cell SD of the posttest, beside the
#' 0.05 SD of attrition bias that the What Works Clearinghouse (2022, p.
#' 40) counts as high, as a reference and not as a switch. An estimate of
#' that size can be chance: in the simulation study described below, when
#' treatment did not change who dropped out, I still reached 0.05 SD, in
#' either direction, in 59% of data sets with 50 participants per group and
#' in 30% with 200. With several treatments the identity holds for each
#' comparison, and I_k = -b (s_k - s_C).
#'
#' **The interval for I.** The print gives I without an interval. Two 95%
#' intervals are stored in `sensitization_check`: one whose standard error
#' treats b as fixed (`_fixed`), and one that adds the variance of b by the
#' delta method (`_delta`). The first leaves out (s_T - s_C)^2 Var(b), so it
#' is too narrow when the arms' selection differs, which is when I matters:
#' in the simulation study described below it then covered I in as few as
#' 79% of data sets. The second covered I in 94% to 96% of data sets with
#' 200 participants per group and in 93% to 98% with 50, where 3 of 20
#' tests showed a coverage below 95%. By the rule posted on issue
#' #143 before the study ran, the print therefore gives neither. Under HC3
#' both are `NA` when the standard error of b is undefined (see "HC3 at
#' leverage 1"). Under `robust = "CR2"` both are `NA`: the shifts' standard
#' errors treat participants as independent, and a clustered interval has
#' not been validated.
#'
#' **Which test is right.** With the pretest's term correctly specified, the
#' adjusted Pretest x Treatment is unbiased when the pretested participants'
#' loss depends at most on the pretest and the arm, and the unpretested
#' groups' completers are balanced on baseline between the arms. The loss
#' may depend on the model's covariates and exposure as well if each
#' covariate has the same slope in the pretested groups, given the pretest,
#' as in the unpretested groups, without it. The model has one slope for
#' each covariate, and a covariate related to the pretest usually needs two;
#' a loss that depends on such a covariate then biases the contrast. The
#' unadjusted contrast is unbiased when both pretest conditions of each arm
#' lost the same kinds of participants, whatever drives the loss; under the
#' design's full null that holds by randomization. The data cannot tell
#' which holds, because the unpretested groups' losses cannot be checked
#' against baseline (Campbell, 1957, p. 305), and equal loss rates do not
#' show that the same kinds of participants were lost (Bell et al., 2013, p.
#' 1).
#'
#' Without random assignment the groups can have differed from the start,
#' and each contrast needs more, with or without losses. The adjusted one
#' also needs the pretest and the covariates, with the same condition on the
#' covariates' slopes, to account for whatever else the pretested arms
#' differed in from the start. A pretest that is not perfectly reliable
#' usually leaves a part of the difference in what it measures (Campbell and
#' Stanley, 1963/1966, p. 49, give the caution for the analysis of
#' covariance of nonequivalent groups). For the unadjusted one, equal losses
#' are not enough: it is unbiased when the completers of both pretest
#' conditions of each arm are alike on baseline.
#'
#' **What the simulation study found.** The study ran under a protocol
#' posted on issue #143 before it. Its parts for this function had a
#' continuous outcome and a linear model with HC3, one treatment or
#' two, 50 or 200 participants per group, a pretest that correlates .5 or .8
#' with the posttest, and about a third of the posttests lost (45% in the
#' treated groups of one pattern), with 5,000 data sets for each scenario.
#' Both tests of Pretest x Treatment behaved as their assumptions say:
#'
#' | **Who was lost** | **Adjusted** | **Unadjusted** |
#' |---|---|---|
#' | A: alike in every group | Unbiased | Unbiased |
#' | B: alike in both pretest conditions, not in both arms | Off by 0.08 to 0.57 SD | Unbiased |
#' | C: by baseline in the pretested control group only | Unbiased | Off by -0.17 to -0.29 SD |
#'
#' In A, the adjusted test had more power. In B, the adjusted test was off by
#' I and rejected a true null hypothesis in up to 98.5% of data sets, and the
#' unadjusted one in 4.2% to 5.7%, whether the loss depended on the baseline,
#' on an attribute that the pretest measures with error, or on the posttest
#' itself. In C, where the other groups lost a random part of their
#' participants, the adjusted test rejected a true null hypothesis in 4.7% to
#' 5.4%.
#'
#' The adjusted Treatment | pretested is not protected when loss depends on
#' more than the pretest and the arm: it was off by -0.14 SD when loss
#' depended on an attribute that the pretest measures with reliability .5,
#' and by -0.14 to -0.28 SD when it depended on the posttest. For this
#' function the study says nothing of clustered data, of other outcomes than
#' continuous ones, or of losses that break the assumptions of both tests. It
#' had a part for [fit_solomon_mmrm()] and one, with a binary outcome, for
#' [marginal_solomon()]; their help pages give those results.
#'
#' **Where an interval for I covers it too rarely.** The rule posted before
#' the study asks this page to name each case in which a test, corrected for
#' the number of tests, showed that a stored 95% interval covers I in fewer
#' than 95% of data sets, without showing that it does so in fewer than
#' 92.5%. The estimated coverage can then lie somewhat below .925. Its Monte
#' Carlo standard error is in parentheses, r is the correlation of
#' pretest and posttest, and n is the number of participants per group. In
#' six more cases, all with the interval that treats b as fixed, a coverage
#' below 92.5% was shown. The article "Attrition by Treatment Arm" on the
#' package's website lists those.
#'
#' | **Loss** | **Contrast** | **n** | **r** | **Interval** | **Coverage** |
#' |---|---|---|---|---|---|
#' | Control groups by baseline, treated groups at random | I | 50 | .8 | `_fixed` | .9364 (.0035) |
#' | The same | I | 200 | .5 | `_fixed` | .9128 (.0040) |
#' | The same | I | 50 | .5 | `_delta` | .9276 (.0037) |
#' | Control and treated groups by baseline, in opposite directions | I | 200 | .8 | `_fixed` | .9136 (.0040) |
#' | The same | I | 50 | .8 | `_delta` | .9340 (.0035) |
#' | Control groups by baseline, treated groups at random, of which 45% | I | 50 | .8 | `_fixed` | .9368 (.0034) |
#' | The same | I | 200 | .5 | `_fixed` | .9150 (.0039) |
#' | Pretested control group by baseline, the others at random | I | 50 | .8 | `_fixed` | .9354 (.0035) |
#' | The same | I | 200 | .5 | `_fixed` | .9106 (.0040) |
#' | The same | I | 50 | .5 | `_delta` | .9296 (.0036) |
#' | Two treatments: control groups by baseline, treated groups at random | I, T1 and control | 50 | .5 | `_fixed` | .9178 (.0039) |
#' | The same | I, T2 and control | 50 | .5 | `_fixed` | .9144 (.0040) |
#' | The same | I, T1 and control | 200 | .5 | `_fixed` | .9238 (.0038) |
#' | The same | I, T2 and control | 200 | .5 | `_fixed` | .9286 (.0036) |
#' | Two treatments: control groups and those of T1 by baseline, those of T2 at random | I, T2 and control | 50 | .5 | `_fixed` | .9158 (.0039) |
#' | The same | I, T2 and control | 200 | .5 | `_fixed` | .9228 (.0038) |
#'
#' The adjusted test is
#' the more precise: with equal cell sizes and complete data, its variance
#' is about 1 - r^2 / 2 times the unadjusted one's, for a pretest-posttest
#' correlation r (about 0.875 at r = .5). Covariates recorded in all four
#' groups and adjusted for in both pretest conditions reach selection in
#' the unpretested groups too; see [check_solomon_missing()], item 6.
#'
#' **Losses.** When a posttest is missing, the print of a fit on the identity
#' or the log link also gives the posttests missing by group, by treatment arm, and by pretest condition,
#' in counts and shares, as trial guidance asks (International Conference
#' on Harmonisation of Technical Requirements for Registration of
#' Pharmaceuticals for Human Use \[ICH\], 1998, sec. 7.1). Equal rates do
#' not show that the same kinds of participants were lost (Bell et al.,
#' 2013, p. 1).
#'
#' **Where the split and I are not given.**
#'
#' - With covariates, the factor of b is the Pretest x Treatment
#'   coefficient of a regression of the centered pretest on the terms of
#'   the comparator, so the gap is still exact, but its split and I are
#'   derived for a model without covariates and are not given.
#' - With pretested participants kept by `missing_pretest = "indicator"`,
#'   the gap is, without covariates, -b \[p_T (xbar_T - c) - p_C (xbar_C -
#'   c)\] + gamma (m_C - m_T), with p_t and m_t the shares of the pretested
#'   participants analyzed in arm t with and without a pretest, c the
#'   center, and gamma the coefficient of `pre_missing`. With covariates,
#'   the factors of -b and -gamma are the Pretest x Treatment coefficients
#'   of regressions of the centered pretest (0 for those without one) and
#'   of `pre_missing` on the terms of the comparator. The print gives the
#'   gap in that form, without the split and I.
#' - When no pretested participant without a posttest is in the data while
#'   posttests are missing in the unpretested groups, the dropouts' rows may
#'   have been removed, and the selection by arm is not estimable: the print
#'   says so rather than give 0. The removal of only some dropouts' rows,
#'   such as those of one arm's pretested dropouts, cannot be detected: that
#'   arm's shift is then 0, and I leaves out that arm's selection without a
#'   sign of it. Keep a row for every randomized participant, with the
#'   posttest missing.
#' - When, in an arm, every pretested participant without a posttest also
#'   lacks a pretest, the data say nothing of the pretests of those lost
#'   there, and that arm's shift, computed from the others alone, would be
#'   0. Its shift is then `NA`, and the split and I are not given for the
#'   comparisons that involve it; the print says why.
#' - Outside the linear model the weights of iteratively reweighted least
#'   squares differ between participants, and no exact identity holds: with
#'   a binomial or Poisson family on the identity link, and on the log link
#'   (on the log scale), the two estimates are printed without the gap. On
#'   the logit link the log odds ratio is noncollapsible, so the adjusted
#'   and unadjusted contrasts estimate different quantities (Daniel et al.,
#'   2021): no link-scale unadjusted contrast is printed,
#'   [marginal_solomon()] compares the two on its scales, and
#'   `sensitization_contrast = "unadjusted"` is an error there. The same
#'   holds on every other link but the identity and log links, such as the
#'   probit, complementary log-log, and square-root links: the contrast
#'   conditional on the pretest and the marginal one differ whenever the
#'   pretest predicts the outcome, so the print and the report give no
#'   unadjusted contrast there, and `"unadjusted"` is an error.
#'
#' @section Pretested participants without a pretest:
#' A pretested participant can have a posttest but no pretest score, as
#' when the pretest was lost or skipped. `missing_pretest` says what the
#' fit does with such participants:
#'
#' - `"indicator"`, the default of linear, logistic, and Poisson fits, keeps
#'   them by the missing-indicator method (Groenwold et
#'   al., 2012; Carpenter & Kenward, 2007, pp. 37--38). Their centered
#'   pretest is set to 0, so that they sit at the center, and a 0/1 column,
#'   `pre_missing`, marks them. The column is common to all the conditions,
#'   and no covariate can take its name. Both centers are computed from
#'   observed pretests only. The coefficient of `pretested` then compares
#'   the participants with a pretest, and each pretest effect adds the
#'   column's mean among the pretested participants analyzed, m, times the
#'   column's coefficient. That standardizes the pretest effects over all
#'   the pretested participants analyzed, with a pretest or without, a step
#'   that is the package's own, by analogy with Morris et al. (2022, p. 14),
#'   who standardize over the distribution of a complete covariate. The
#'   treatment contrasts and the adjusted Pretest x Treatment are the
#'   coefficients, as without the column. The unadjusted Pretest x Treatment
#'   comes from a model without the pretest and without the column. A fit in which no pretested participant analyzed
#'   lacks a pretest is the `"drop"` fit, with no such column. Each
#'   pretested group needs at least one participant analyzed with a
#'   pretest, as under `"drop"`, which leaves a group without one empty.
#'   Otherwise the fit stops and names the group: its pretest effect would
#'   rest on the column's coefficient alone, estimated in the other groups,
#'   or could not be estimated at all.
#' - `"drop"` leaves them out of the model, as every fit did before the
#'   default changed. It gives the results of those versions, and it is
#'   still the default of every other family and link.
#'
#' **The default.** The rules that set it were posted on issue #142 before
#' the validation study ran. The study met them for linear fits
#' (`gaussian()` with the identity link), for logistic fits, and for Poisson
#' fits with the log link, the last two on the risk and rate scales of
#' [marginal_solomon()], so `"indicator"` is the default of those three, with
#' one treatment or several. No rule covers another family or link, such as
#' `"negative_binomial"`, a quasi-family, or a probit link, so their default
#' stays `"drop"`. The study used HC3 standard errors and the pretest as the
#' only covariate. Fits with `robust = "none"` or `"CR2"` and fits with
#' `covariates` have the same default, but the study does not cover them.
#' The decision record posted on that issue gives the method and the
#' reasons for each choice below.
#'
#' **What the indicator assumes.** That losing the pretest did not depend
#' on the treatment condition: the pretested conditions lost pretests by
#' the same rule, whatever drove the loss. That holds by design when the
#' pretest is taken before anyone knows their condition (Zhao & Ding, 2024,
#' Condition 2). Then the treatment contrasts are consistent (Groenwold et
#' al., 2012), and so are the pretest effects: on the identity link, each
#' equals the raw comparison of posttest means plus terms that vanish as
#' the sample grows (identity (iii) of the decision record, a derivation,
#' checked numerically on fixed data in the package's tests). When the
#' conditions lost pretests by different rules in
#' relation to baseline, as when the condition is known when the pretest
#' is taken, Treatment | pretested and the adjusted Pretest x Treatment may
#' be biased under the indicator (Zhao & Ding, 2024, Prop. S3), where
#' dropping is right for them if the loss depended only on the pretest and
#' the condition (Carpenter & Smuk, 2021, Table 2). A fit without `y_pre` is
#' right for every contrast, at a cost in precision. The unadjusted Pretest x
#' Treatment under the indicator is that of the fit without `y_pre`, on
#' everyone analyzed, so it needs no assumption about the lost pretests.
#'
#' **What the validation study found.** It had 472 scenarios with 5,000 data
#' sets each, 50 or 200 participants per group, and 15% or 33% of the
#' pretests missing; for linear fits the pretest and the posttest
#' correlated .5, .7, or .9. See the article "Missing Pretests: Validating
#' the Default". Bias is in units of the standard deviation of the posttest
#' in the control groups. For linear fits at the default center, when losing
#' the pretest did not depend on the condition, whatever else drove the
#' loss:
#'
#' - With the indicator, no contrast was off by more than 0.012, the 95%
#'   intervals held the true value in 94.1% to 96.6% of the data sets, and
#'   the tests of a true effect of 0 rejected in 3.7% to 5.9%. This held
#'   with one treatment and with two, with every posttest observed and with
#'   a third lost by baseline alike in all groups, and when the treatment
#'   effect varied with baseline. [marginal_solomon()] gives the results for
#'   logistic and Poisson fits.
#' - With `"drop"`, the pretest effects were off by up to 0.40 when the loss
#'   related to the pretest or the posttest, and Treatment | pretested and
#'   Pretest x Treatment by up to 0.08 when the treatment effect varied with
#'   baseline as well. When the loss was completely at random, `"drop"` was
#'   right too.
#'
#' **When the loss depends on the condition, the default is badly biased,
#' much more than `"drop"`.** In the study's case the control condition lost
#' a third of its pretests by the pretest itself, the lower scores more
#' often, and the treated condition a third at random:
#'
#' - With the indicator, Treatment | pretested was too large by 0.12 to 0.25
#'   standard deviations. Its 95% intervals held the true value in 62% to
#'   91% of the data sets with 50 participants per group and in 8% to 73%
#'   with 200, and its test of a true effect of 0 rejected in 9% to 35% and
#'   in 27% to 90%. The adjusted Pretest x Treatment was off by as much, the
#'   average treatment effect by half as much, and the two conditional
#'   pretest effects by 0.06 to 0.13 in opposite directions, so that the
#'   pretest main effect was not off.
#' - With `"drop"`, Treatment | pretested and Pretest x Treatment were off by
#'   at most 0.05, but the pretest effects by 0.06 to 0.19.
#' - Without `y_pre`, no contrast was off by more than 0.006.
#'
#' If the condition could have influenced who has a pretest, as when
#' pretests were taken, or lost, after it was known, do not rest on the
#' default alone. Fit the model with `missing_pretest = "drop"` and without
#' `y_pre` as well, and compare the three. The print gives the pretest
#' effects of `"drop"` and the unadjusted Pretest x Treatment beside the
#' default's, and [check_solomon_missing()] gives Treatment | pretested,
#' Pretest x Treatment, and the pretest effects of a linear fit without the
#' pretest.
#'
#' **The arm check.** The print and [check_solomon_missing()] (item 7d)
#' compare, for each treatment against the control, the mean observed
#' pretest of the pretested participants analyzed, as Hedges' g with
#' Welch's (1947) t test, the check that Kayembe et al. (2020, sec. 5)
#' give, and the shares without a pretest, with Fisher's exact test. When
#' Welch's test gives p < .05 (the package's rule), the print of a fit that
#' keeps these participants and [report_solomon()] say what may be biased.
#' Otherwise the print says that the test does not show that the loss did not
#' depend on the condition.
#' The rates are a description only: when they differ but the loss is not
#' selective, nothing is biased (Kayembe et al., 2020, sec. 3.3). In the
#' validation study Welch's test rejected in 4.0% to 6.1% of the data sets
#' when the loss did not depend on the condition, also when one condition
#' lost twice as many pretests at random as the other. **A nonsignificant
#' check does not rule the bias out.** In the case above it rejected in only
#' 32% to 34% of the data sets with 50 participants per group, and in 87% to
#' 88% with 200. Fisher's test rejected there in 3% to 4%, because the two
#' conditions lost equally many.
#'
#' **In a clustered design the arm check rejects too often.** Welch's test
#' treats the participants as independent, also in a clustered (CR2) fit,
#' and the validation study had no clustered design. When whole clusters
#' were assigned to the conditions, the difference between the observed
#' pretests varies more than the test takes it to, by a factor of about 1 +
#' (n - 1) ICC in its variance, where n is the number of observed pretests in
#' a cluster and ICC the intracluster correlation (What Works Clearinghouse,
#' 2022, Equation E.22, p. 172). The test then finds differences where no
#' loss was selective. In a simulation with clusters of 20 and 30% of the
#' pretests lost completely at random, it rejected in 12% to 13% of the data
#' sets at an ICC of .05, 20% to 21% at .10, and 30% to 31% at .20 (4,000
#' data sets for each case). When every cluster had participants of both
#' conditions, it rejected in 4% to 5%. The print of a CR2 fit says that the
#' test ignores the clusters whenever it gives the test's result.
#' [report_solomon()] mentions the check only when the test rejects, and says
#' so then.
#'
#' **What dropping assumes.**
#'
#' - For the pretest effects: within each pretested condition, those
#'   without a pretest would have had the same mean posttest as those with
#'   one. Otherwise each pretest effect is biased; the printed difference
#'   between kept and dropped shows by how much if the indicator's
#'   assumption holds.
#' - For Treatment | pretested: the loss depended at most on the pretest
#'   and the condition (Carpenter & Smuk, 2021, Table 2), and the result
#'   describes the participants with a pretest. It equals the effect among
#'   all pretested participants only if the treatment effect does not vary
#'   with what drove the loss. If it does, Pretest x Treatment is biased as
#'   well (Morris et al., 2022, pp. 12--13).
#' - For the unadjusted Pretest x Treatment (see "Pretest x Treatment when
#'   posttests are missing"): within each pretested condition, those without
#'   a pretest would have had the same mean posttest as those with one, as
#'   for the pretest effects. When the conditions lost pretests by different
#'   rules in relation to baseline, it is biased, even if the loss depended
#'   only on the pretest and the condition.
#'
#' **Precision.** How the indicator compares depends on the correlation
#' between the pretest and the posttest. In the study's 360 scenarios with
#' four groups and a linear fit, the standard deviation of its
#' estimates of Treatment | pretested was 0.82 to 0.97 times that of `"drop"`
#' at a correlation of .5, 0.89 to 1.02 times at .7, and 1.04 to 1.45 times
#' at .9; for Pretest x Treatment, 0.91 to 0.99, 0.95 to 1.02, and 1.01 to
#' 1.09 times. So at a high correlation the default is the less precise of
#' the two. Against a fit without `y_pre` it was always the more precise:
#' 0.50 to 0.95 times for Treatment | pretested and 0.78 to 0.97 times for
#' Pretest x Treatment.
#'
#' **Weighting.** The sources advise weighting the rows without a pretest
#' when the pretest and the posttest correlate above about .6 (White &
#' Thompson, 2005; Carpenter & Kenward, 2007, pp. 41--42). The method here
#' is unweighted, because weights that depend on the indicator change what
#' the treatment contrasts estimate when the treatment effect varies with
#' what drove the loss, a derivation in the decision record. The study
#' judged the weighted form by the same rules, and it failed them. When the
#' treatment effect varied with baseline and the correlation was .9, its
#' estimates of Treatment | pretested and Pretest x Treatment were off by up
#' to 0.06 standard deviations, and its intervals held the true value in as
#' few as 82% of the data sets. The unweighted form gives up precision for
#' that: at .9 the standard deviation of its estimates of Treatment |
#' pretested was 1.05 to 1.50 times the weighted form's.
#'
#' **The observed center.** With `pretest_center = "observed"`, only the
#' participants with a pretest move to the center. The study looked at that
#' center's own case, posttests lost by baseline in the pretested groups
#' only, with 200 participants per group and a third of the pretests
#' missing. The indicator's pretest effects were too large by 0.06 (at a
#' correlation of .5) and 0.11 (at .9) when the pretests were lost at random,
#' and by 0.10 and 0.18 when they were lost by the pretest. `"drop"` was
#' right when they were lost at random and off by 0.18 and 0.32 when they
#' were not, and with every pretest observed the center was right. At the
#' default center, whose case this is not, the indicator's pretest effects
#' were off by 0.18 and 0.32, as they were with every pretest observed.
#'
#' So at the observed center the indicator needs more than pretests lost at
#' random. The participants it keeps without a pretest stay at the mean of
#' the participants analyzed, which puts each pretest effect off by b m
#' (c_A - c_B), where b is the pretest slope, m the share kept, and c_A and
#' c_B the analyzed and the observed center (a derivation, which the numbers
#' above bear out). **Where the observed center is the right one and pretests
#' were lost at random, use `missing_pretest = "drop"` with it.** The same
#' holds for the pretest effects at the observed center that a fit at the
#' default center gives beside its own. The print and [report_solomon()] say
#' so for a fit at either center, whenever the two centers differ, with the
#' amount for a linear fit.
#'
#' **Standard errors.** The indicator's mean, m, is a sample mean, like the
#' center. A pretest effect's standard error therefore includes the
#' variance of m and its covariances with the coefficients and the center,
#' from their estimating equations stacked with the model's (Stefanski &
#' Boos, 2002), in the fit's covariance type, as for the center (see "The
#' pretest effect"). With model-based covariance, m has variance m (1 -
#' m) / (n - 1) for the n pretested participants analyzed. Moving the
#' center moves only the participants with a pretest, so a pretest effect
#' moves by b (1 - m) for each point the center moves, where b is the
#' pretest slope, and the pretest effects at the two centers differ by b
#' (1 - m) times the difference between the centers. Clustered (CR2) fits
#' stack the means by cluster; the validation study does not cover them, so
#' the level of their tests and the coverage of their intervals with
#' missing pretests are not known.
#'
#' **One such participant, or separation.** With exactly one such
#' participant, the indicator fits that participant exactly, at a leverage
#' of 1. The treatment contrasts then equal those of `"drop"` exactly
#' (except Pretest x Treatment with `sensitization_contrast =
#' "unadjusted"`, whose model has no indicator and uses that participant's
#' posttest), and each pretest effect differs from that of `"drop"` by m times the
#' difference, on the scale of the link, between that participant's
#' posttest and what the `"drop"` fit predicts for them at the center; on
#' the identity link that is their residual. A fit with `family =
#' "negative_binomial"` is the exception: it estimates theta again with that
#' participant in the model, so its treatment contrasts need not equal those
#' of `"drop"`, nor its pretest effects differ by exactly that much. Under HC3 the rule of "HC3
#' at leverage 1" then gives the pretest effects no standard error, and the
#' classed warning `solomonR_hc3_leverage_warning` names the indicator as
#' the cause; `robust = "none"` gives one. Under `robust = "CR2"` that rule
#' is not applied, as for every CR2 fit, and the pretest effects keep a
#' standard error. It leaves out the variance of that participant's
#' posttest, because the model fits them exactly, with a residual of 0. On
#' the identity link, each pretest effect moves by m for each point of that
#' posttest, so the part left out is m squared times its variance (a
#' derivation), which `robust = "none"` includes; the print says so. On the
#' rate scale of [marginal_solomon()], more contrasts of a Poisson fit then
#' lose their HC3 standard errors, treatment contrasts among them (see
#' "Pretested participants without a pretest" there). Having
#' one such participant is not rare: with 50
#' pretested participants per condition and 2% of pretests missing,
#' exactly one is missing in about 27% of studies (binomial arithmetic).
#' In a logistic fit, and in a count fit on the log link, the indicator's
#' coefficient has no finite estimate when every participant it marks has
#' the same outcome (or a count of 0): the outcome is separated (Albert &
#' Anderson, 1984). The pretest effects are then reported as minus or plus
#' infinity on the model's scale, with no standard error, test, or
#' interval, and the classed warning
#' `solomonR_missing_pretest_separation_warning` says so; the treatment
#' contrasts keep theirs. [marginal_solomon()] estimates the pretest effects
#' from standardized risks or rates, which are defined.
#'
#' A pretest effect without a standard error has no equivalence test, so
#' [equivalence_solomon()] stops for it. When the outcome is separated,
#' [plot_sensitization()] stops too, because the adjusted means it draws for
#' the pretested groups are infinite. [plot_solomon_estimation()] draws the
#' fit, without the pretest effects unless `marginal` gives them.
#'
#' **A covariate that marks the same participants.** When each of these
#' participants has a level of a covariate that only they have, such as a
#' session recorded as "absent", those levels repeat the indicator. The fit
#' then stops with the error on collinear terms, which names the indicator.
#' `"drop"` leaves the levels out with the participants. With such levels in
#' two covariates, they need not repeat it. A logistic or Poisson fit then
#' stops when the outcomes leave the pretest effects without a finite
#' estimate, and the error says so. When only some of
#' them have such a level, it takes up their outcomes, and the pretest
#' effects rest on the others: they have no HC3 standard error when there is
#' one other, and are infinite on the model's scale when the others share a
#' binary outcome or a count of 0, with the warning named above.
#' [marginal_solomon()] still estimates them then, but its bootstrap, the
#' default for a logistic fit, gives no intervals.
#'
#' **Other links.** On a link other than the identity, a pretest effect
#' at the indicator's mean averages, on the link scale, the fitted values of
#' those with and without a pretest. It is not the pretest effect on their
#' mean posttest, which [marginal_solomon()] gives, for a four-group fit of
#' the families it takes, by standardizing each participant with their own
#' value of the indicator.
#'
#' **What is reported.** Whenever a pretested participant analyzed lacks a
#' pretest, under either handling, the print gives their number, the
#' pretest effects with them kept and dropped and the difference, their
#' mean posttest beside that of the participants with a pretest, and the
#' arm check. It also gives the number of those who lack a covariate or the
#' exposure as well, whom neither handling keeps. [report_solomon()] gives
#' the pretest effects under the other handling in a sentence, and
#' `missing_pretest_sensitivity` returns them. A
#' pretested participant who also lacks the posttest, a covariate, or the
#' exposure is in neither model. If some of these participants never took
#' the pretest, the pretest effects under `"indicator"` describe assignment
#' to pretesting. With `pretest_center = "observed"`, the center also
#' assumes that pretests were missing completely at random among the
#' pretested participants, so when they were lost by baseline it is biased
#' under either handling; when they were lost at random, `"drop"` is right
#' there and `"indicator"` is not (see "The observed center" above).
#'
#' @section Participants with a missing covariate:
#' A participant who lacks a value of a covariate is left out of the model,
#' as [stats::glm()] leaves out any row with a missing value. When such a
#' participant has the posttest and every other variable of the model, the
#' fit gives a classed warning, `solomonR_missing_covariate_warning`, with
#' their number, the covariates they lack, and their groups; the print and
#' the design statement of [report_solomon()] give the same numbers, and
#' `n_missing_covariate` and `missing_covariates` return them. Leaving them
#' out assumes that whether a covariate is missing does not depend on the
#' posttest, given the other variables of the model; it may depend on the
#' covariate's own value (Groenwold et al., 2012, p. 1266; Carpenter &
#' Smuk, 2021, Table 2). The unadjusted Pretest x Treatment comes from a
#' model without the pretest, so for it leaving them out also assumes that
#' whether a covariate is missing does not depend on the pretest. It also
#' assumes that the model is right in every group. The model gives a covariate one slope, but one that is correlated
#' with the pretest needs a smaller or larger slope in the pretested groups,
#' whose model has the pretest, than in the unpretested groups. That does no
#' harm when the covariate is missing in the same way in every group. When it
#' is not, the adjusted Pretest x Treatment and the other contrasts can be
#' biased, even if the covariate explains all of the missingness (a
#' simulation; issue #193). The unadjusted Pretest x Treatment does not have
#' this problem, because its model has no pretest in any group.
#'
#' The warning, the print, the report, and `n_missing_covariate` name the
#' groups as the design statement does: in a four-group design "pretested treatment", "pretested control",
#' "unpretested treatment", and "unpretested control", whatever the
#' conditions are called; with several treatments, by the conditions.
#'
#' A pretested participant who has the posttest and every other variable
#' of the model but lacks both the pretest and a covariate gets a classed
#' warning of their own, `solomonR_missing_pretest_covariate_warning`,
#' which names them by their row numbers in the data (the first 10, and
#' how many more), with the covariates they lack and their groups;
#' `missing_pretest_covariate_rows` returns those row numbers. Under
#' `missing_pretest = "drop"` the covariate alone would not bring them
#' into the model, so the warning on missing pretests counts them and
#' `n_missing_covariate` does not; under `"indicator"`, which would keep
#' them if the covariate were observed, `n_missing_covariate` counts them
#' and `n_missing_pretest`, the number the indicator keeps, does not. No
#' one is counted in both. No method keeps these participants yet (issue
#' #193).
#'
#' @section Participants with a missing exposure:
#' A participant whose `exposure` is missing (`NA` or `NaN`) is left out of
#' the model, whose offset it is. solomonR fills in no exposure: a count
#' over an unknown observation time or population at risk gives no rate.
#' When such a participant has a posttest and their condition and pretesting
#' (`treat` and `pretested`) are recorded, the fit gives a classed warning,
#' `solomonR_missing_exposure_warning`, with their number and their groups,
#' named as for a missing covariate; the print and the design statement of
#' [report_solomon()] give the same numbers, and `n_missing_exposure`
#' returns them. A participant without a posttest is out of the model
#' whatever the exposure, and is not counted.
#'
#' Leaving them out assumes that whether the exposure is missing does not
#' depend on the posttest, given the exposure and the other variables of the
#' model; it may depend on the exposure itself. (A derivation: the model's
#' estimating equations then keep a mean of zero among those who remain.)
#' The unadjusted Pretest x Treatment comes from a model without the
#' pretest, so for it leaving them out also assumes that whether the
#' exposure is missing does not depend on the pretest. The model also takes
#' the rate not to change with the exposure. If the exposure is related to
#' the pretest, the rate of the unpretested groups, which have no pretest in
#' the model, does change with it. When the exposure is then missing by its
#' own value in some groups and not in others, the contrasts can be biased.
#' When it is related to the pretest, and missing by its own value, alike in
#' every group, the pretest effects still move, with either
#' `pretest_center`, but the treatment contrasts and Pretest x Treatment do
#' not (derivations and simulations; issue #206).
#'
#' Each participant left out who has a posttest, and whose condition and
#' pretesting are recorded, is counted once. One who lacks the exposure
#' and a covariate is counted here, not in `n_missing_covariate`. A
#' pretested participant who lacks the exposure and
#' the pretest is counted, under `missing_pretest = "drop"`, with the
#' missing pretests and not here, because the exposure alone would not bring
#' them into the model; under `"indicator"`, which would keep them without a
#' pretest, they are counted here. `missing_exposure_also` gives how many of
#' those counted here lack the pretest and how many lack a covariate as
#' well; one participant can be in both numbers. Under either handling, a
#' classed warning of its own, `solomonR_missing_pretest_exposure_warning`,
#' names those who lack both the pretest and the exposure by their row
#' numbers in the data (the first 10, and how many more);
#' `missing_pretest_exposure_rows` returns all of those row numbers.
#' `missing_pretest_exposure_covariate` gives how many of them lack a
#' covariate as well, and the warnings, the print, and the report say so.
#'
#' A participant whose condition or pretesting is missing belongs to no
#' group and is in none of the numbers above; see "Participants with a
#' missing treatment or pretest assignment".
#'
#' @section Participants with a missing treatment or pretest assignment:
#' `treat` and `pretested` say which group of the design a participant is in,
#' so one who lacks either belongs to no group, and the model leaves them out.
#' The fit then gives a classed warning,
#' `solomonR_missing_assignment_warning`, with the number of these
#' participants, whether they lack `treat`, `pretested`, or both, and their
#' row numbers in the data (the first 10, and how many more). The print and
#' the design statement of [report_solomon()] give the numbers too, and
#' `n_missing_assignment` returns them. The researcher assigns both, so look
#' for the assignment in the study's records first. When it cannot be found,
#' report the loss and its reason, as CONSORT 2025 asks for every loss after
#' randomization (Hopewell et al., 2025, item 22b).
#'
#' Leaving them out assumes that whether an assignment is missing does not
#' depend on the posttest, given the other variables of the model, as for a
#' missing covariate (Groenwold et al., 2012, p. 1266). The unadjusted
#' Pretest x Treatment comes from a model without the pretest, so for it
#' leaving them out also assumes that whether an assignment is missing does
#' not depend on the pretest.
#'
#' Each of them is counted once, and only here, whatever else they lack: a
#' pretest, a covariate, the exposure, or the posttest. The numbers by group,
#' of missing posttests, pretests, covariates, and exposures, do not have
#' them, because they have no group. When a pretested participant has a
#' pretest but no recorded condition, the pretest is one of those behind
#' `pretest_mean_observed`, and the number of pretested participants not
#' analyzed, which the print and the report give with the pretest center,
#' says how many lack a recorded condition.
#'
#' These functions give a warning of the same class and return
#' `n_missing_assignment` too: [fit_solomon_mi()], [tipping_point_solomon()],
#' [fit_solomon_mmrm()], [fit_solomon_sem()], [fit_solomon_sem_latent()],
#' [invariance_solomon()], [fit_solomon_classic()], [fit_solomon_1949()],
#' [fit_solomon_steyn()], [fisher_solomon()], [compare_solomon_methods()],
#' [baseline_solomon()], and [check_solomon_assumptions()]. Two of them,
#' [baseline_solomon()] and [fit_solomon_sem()] with `ancova = TRUE`, are
#' about the pretested groups, so they do not count a participant who is known
#' to be unpretested and lacks only `treat`. [check_solomon_missing()] and
#' [validate_solomon()] print the number of these participants and give no
#' such warning. [fit_solomon_ml()], which needs complete data, stops and
#' names what is missing.
#'
#' @section Covariates:
#' `covariates` enter the model as main effects, beside the pretest. The
#' inference is computed with each numeric covariate standardized, centered
#' at its mean and divided by its standard deviation over the participants
#' in the model, and with the pretest, centered already, divided by the
#' power of two nearest its standard deviation over the pretested
#' participants in the model (issue #137). That is a reparameterization of
#' the same model, so it changes no contrast, standard error, degrees of
#' freedom, or test, and keeps them accurate when a covariate, such as a
#' calendar year, lies far from zero relative to its spread, or when a
#' covariate or the pretest is on a scale far from 1, where the covariances
#' of the model as given lose accuracy or cannot be computed. `model`,
#' `coefficients`, and `vcov` are those of the covariates and the pretest as
#' given, the intercept included. With a pretest or a numeric covariate, a
#' CR2 `vcov` is therefore a matrix rather than the clubSandwich object,
#' whose small-sample adjustments belong to the standardized model; that
#' model's coefficients and covariance are in `covariate_scaling`. The
#' warnings, such as one that a negative-binomial theta did not converge,
#' come from the standardized model too, as do `theta` and `dispersion`,
#' which do not depend on the parameterization. Far from zero, a fit to a
#' covariate as given can warn where the same model standardized does not.
#' With a pretest or a numeric covariate, `model$converged` and
#' `model$iter` describe the fit to the data as given, which is made
#' silently, not the standardized fit that gave the warnings. The model
#' fit's warnings are given once the checks for an empty group, a collinear
#' term, and, under HC3, a group with a single participant have passed, so
#' a fit that stops at one of these checks gives the error without the
#' model fit's warnings. The warnings about the data given, raised before
#' the fit (pretested participants with a missing pretest, `y_pre` given
#' for unpretested participants, participants left out for a missing
#' covariate or a missing exposure, pretested participants who lack the
#' pretest and also a covariate or the exposure), still come before that
#' error. An error
#' inside the fit itself still comes after the warnings the fit gave.
#'
#' Covariates collinear with the other terms stop the fit wherever they
#' lie. Far from zero, the rounding error of the stored values can make
#' [stats::glm()] take collinear terms for distinct ones, such as `z + 1e6`
#' and `2 * z + 3`, or a time of testing that is the time of enrollment plus
#' a delay, with the times as dates, so the standardized model is checked
#' too. Each term is regressed on the terms before it, the covariates after
#' the treatment and pretest terms, weighted as [stats::glm()] weighs them.
#' It is taken to be collinear with them when its residual is within 4
#' times the rounding error that the regression carries into it, or within
#' 1e-11 of its norm, the tolerance of [stats::glm()]. That rounding error
#' is the term's own plus each other term's times the magnitude of its
#' coefficient, relative to the term's standard deviation, with the error
#' of each value taken to be `.Machine$double.eps` times its magnitude as
#' given (the pretest's before it is centered), and that of standardizing,
#' centering, and weighting it. The residual is computed from the stored
#' values, accumulated in twice the working precision, rather than taken
#' from the QR decomposition, whose own rounding the coefficients would
#' multiply too.
#'
#' The check guarantees two things.
#'
#' - An exact relation among the terms (the covariates, the pretest, the
#'   treatment and pretest indicators, their interaction, and the
#'   indicators of factors) stops the fit, however far from zero its terms
#'   lie, however their spreads differ, and in any order of the covariates,
#'   as long as its values carry no more rounding error than the check
#'   allows for. Values stored from exact data, or computed from one another
#'   in a few operations, do not exceed it. The message names a term of the
#'   relation. [stats::glm()] fits the model as given first and takes a
#'   column to be collinear with the columns before it, in the order of the
#'   model matrix, when its residual on them falls below 1e-11 of its norm.
#'   That is so for the relation's last column in that order whenever the
#'   relation's rounding error stays below that tolerance, as it does near
#'   zero, and for a column whose spread falls below about 1e-11 of its
#'   distance from zero; in that order the interaction `treat:pretested`
#'   comes after the covariates. The message then names that column.
#'   Otherwise it names the relation's last term in the order of the check:
#'   the treatment and pretest terms first, then the covariates in their
#'   order.
#' - A term that is not exactly collinear stops the fit only when its
#'   residual is within that bound or below the tolerance of
#'   [stats::glm()]. Near zero the bound grows with the coefficients: it is
#'   about 2.7 * 10^-15 of the term's norm times 1 plus the sum of the
#'   magnitudes of its coefficients, each times the norm of its term over
#'   the term's own. A covariate that nearly repeats another, or a
#'   combination of others with coefficients of order 1, such as a
#'   covariate and its copy in single precision, or covariates 10^-9
#'   standard deviations apart, has a bound of about 5 * 10^-15, far below
#'   that tolerance, which then decides as it does for the model as given;
#'   such covariates are fitted as [stats::glm()] fits them, whatever other
#'   covariates lie far from zero. The bound exceeds that tolerance once the
#'   sum exceeds about 4,000, as in nested near-collinearity. With
#'   `z2 = z1 + 1e-6 * e1` and `z3 = e1 + delta * e2`, all near zero, the
#'   sum is about 2 * 10^6 and the bound about 5 * 10^-9 of the norm of
#'   `z3`, so that the fit goes ahead at `delta = 1e-8` and stops at
#'   `delta = 3e-9` and below, where [stats::glm()] still fits the model: a
#'   residual within the bound cannot be told from that of an exact
#'   relation between rounded values.
#'
#' Its limits:
#'
#' - A relation computed with more rounding error, such as one among values
#'   rounded to fewer digits, is not exact in double precision, and its
#'   terms are fitted as nearly collinear ones.
#' - Nearly collinear covariates far enough from zero that their difference
#'   falls below about 1e-11 of their distance from zero, such as
#'   covariates 10^-6 standard deviations apart at 10^6 standard deviations
#'   from zero, are taken to be collinear by [stats::glm()] as given, which
#'   stops the fit too.
#' - The check runs once the model as given is fitted. When that fit fails
#'   itself, as [MASS::glm.nb()] did with "NA/NaN/Inf in 'x'" for an exact
#'   relation with a covariate 3 * 10^10 standard deviations from zero, the
#'   fit stops with that error, as in earlier versions, before the check
#'   can name a term.
#'
#' Nearly collinear covariates that are fitted keep accurate standard
#' errors under every covariance, as far as the design allows: the
#' coefficients and their covariance are accurate to about
#' `.Machine$double.eps` times the condition number of the standardized
#' design, which for two covariates near zero is about the inverse of their
#' difference in standard deviations. With a numeric covariate the HC3 and
#' CR2 covariances are therefore computed from the QR decomposition of the
#' standardized model, as the model-based one is: HC3 from the
#' participants' influences, and CR2 by clubSandwich in an orthonormal
#' basis of the same columns, which gives the same covariance, degrees of
#' freedom, and tests. Formed from the inverse of `X'WX`, as
#' [sandwich::vcovHC()] and [clubSandwich::vcovCR()] form them, whose
#' condition number is the square of the design's, they lost accuracy with
#' covariates 10^-7 standard deviations apart or closer, and earlier
#' versions stopped with "system is computationally singular" from about
#' 10^-8 near zero. With covariates 10^-8 standard deviations apart near
#' zero, the standard errors and degrees of freedom of the contrasts and
#' the coefficients, the statistics of the omnibus tests of several
#' treatments, and the delta-method standard errors of
#' [marginal_solomon()] agreed with those of the exact reparameterization,
#' the second covariate replaced by the difference, to about 2 * 10^-8 of
#' their value under every covariance in one check, and their p-values to
#' about 10^-6; at 10^-9, to about 2 * 10^-7 and 3 * 10^-6. Closer still,
#' the standard errors of the contrasts agreed to about 10^-6 under HC3 and
#' CR2 at 10^-10, and to 3 * 10^-5 in one logistic fit under model-based
#' covariance. The cells of [plot_sensitization()] are at the covariates'
#' means, which far from zero are stored with an error that the large
#' coefficients of nearly collinear covariates multiply; their standard
#' errors agreed to about 10^-7 at 10^-8 near zero.
#'
#' A numeric covariate is standardized whatever its class, such as that of a
#' variable with value labels read from an SPSS file, or of one wrapped in
#' `I()`, and so are dates and times, as the numbers they enter the model
#' as; factors, logical columns, and character columns enter as given.
#'
#' @section Designs with several treatments:
#' A Solomon N-group design crosses k treatments and a control with
#' pretesting, giving 2(k + 1) groups: six for two treatments and eight for
#' three (Steyn, 2009). Give `treat` as a factor or character vector of
#' conditions and name the control with `control`. One model is then fitted
#' to all the groups, with an indicator for each treatment, and the four
#' Solomon contrasts are estimated for each comparison:
#' - each treatment against the control (`contrasts = "control"`, the
#'   default);
#' - every pair of conditions (`contrasts = "pairwise"`);
#' - or comparisons given as weights over the conditions, such as the main
#'   effects of two treatments crossed factorially:
#'   `contrasts = list(Lecture = c(Lecture = 0.5, Both = 0.5, Service = -0.5,
#'   None = -0.5))`. The weights of each comparison must sum to zero.
#'
#' Omnibus tests ask whether the conditions differ on each contrast. The
#' Pretest x Condition test asks whether pretesting changes the effect of any
#' treatment. Each tests k constraints, one for each treatment against the
#' control. The `method` column of `omnibus` names the test, which depends on
#' `robust` and the family:
#'
#' - `robust = "HC3"` (the default) with a Gaussian family and the identity
#'   link: the approximate Hotelling's T-squared (AHT) test of Pustejovsky
#'   and Tipton (2018), a test for small samples. It is their test for
#'   cluster-robust covariance with each participant as a cluster, so it
#'   equals the omnibus test of `robust = "CR2"` when `cluster` identifies
#'   the participants. The Wald statistic Q comes from the HC2 covariance
#'   matrix (MacKinnon & White, 1985), and Q(\eqn{\eta} - k + 1) /
#'   (\eqn{\eta}k) is referred to the F distribution with k and
#'   \eqn{\eta} - k + 1 degrees of freedom. \eqn{\eta} is computed from the
#'   design (the group sizes, the pretest, and the covariates) under a
#'   working model of independent errors with equal variances. It does not
#'   depend on the outcomes, and `df2` is usually not a whole number. With
#'   `sensitization_contrast = "unadjusted"`, the Pretest x Condition test
#'   is that of the model without the pretest, so its \eqn{\eta} does not
#'   involve the pretest. The contrasts keep their HC3 standard errors; the omnibus tests use HC2
#'   because the AHT test is built on the estimator that is unbiased under
#'   the working model (Pustejovsky & Tipton, 2018).
#' - `robust = "HC3"` with any other family or link: the Wald statistic W
#'   from the HC3 covariance matrix. W / k is referred to the F distribution
#'   with k and N - p degrees of freedom, where N - p is the residual
#'   degrees of freedom, or W to the chi-square distribution with k degrees
#'   of freedom when the dispersion is fixed (binomial, Poisson, and
#'   negative-binomial fits). These tests have no small-sample correction,
#'   and no simulation study of them has been run for several treatments.
#' - `robust = "none"`: the same with the model-based covariance matrix. For
#'   a Gaussian model with the identity link this is the classical F test.
#' - `robust = "CR2"`: the AHT test with the CR2 covariance matrix of the
#'   clusters given, from [clubSandwich::Wald_test()] with `test = "HTZ"`.
#'
#' A classed warning, `solomonR_small_df_warning`, is given when an AHT test
#' has 4 or fewer denominator degrees of freedom. For the AHT tests of HC3
#' fits it is also given when a group that a test compares has fewer than 5
#' analyzable participants with two or three treatments, or fewer than 4
#' with more. The approximation that gives the test its F distribution needs
#' more than 4 denominator degrees of freedom. For tests of group means,
#' without pretest scores or covariates, that is assured for any variances
#' of the groups when every group compared has more than 3 + 4 / (k + 1)
#' participants (Zhang, 2013). With covariates, `df2` can be 4 or less even
#' then. The Pretest x Condition test and the test of the conditions
#' averaged over pretest compare all 2(k + 1) groups, Condition | pretested
#' compares the pretested groups, and Condition | unpretested the
#' unpretested groups. Both conditions depend on the group sizes and the
#' covariates, not on the outcomes. In a pretested group, only the
#' participants with a pretest are counted, so
#' `missing_pretest = "indicator"` names the same groups as `"drop"` does
#' on the same data, and the warning says so when a group it names has
#' participants kept without a pretest. Two or more of those participants
#' inform the contrasts of the groups' means: through the shared
#' coefficient of `pre_missing` when they lie in several groups, and
#' through the covariates' slopes when the model has covariates. When only
#' one is kept, or they all lie in one group and the model has no
#' covariates, they inform none, and the AHT tests are those of `"drop"` (a
#' derivation, checked numerically in the package's tests). Otherwise the
#' AHT tests can differ from those of `"drop"`, and so can the tests with 4
#' or fewer denominator degrees of freedom that the warning names. With
#' `sensitization_contrast = "unadjusted"`, Pretest x Condition is the test
#' of the model without the pretest, which uses the posttests of everyone
#' kept: they are all counted for that test, and it can differ from that of
#' `"drop"` even when only one is kept.
#'
#' An AHT test on HC2 has no statistic and no p-value (`NA`) when the HC2
#' covariance matrix of the contrasts it tests is singular, that is, when
#' the residuals of the groups that it compares do not span its k
#' constraints. Without pretest scores or covariates, a group whose outcome
#' does not vary has residuals of 0. Condition | pretested and Condition |
#' unpretested are then singular when the outcome does not vary within two
#' of the groups that they compare, as in a linear probability model in
#' which no unpretested participant of the control and of one treatment
#' has an event. The other two tests are singular when it does not vary
#' within the pretested and the unpretested groups of two conditions.
#' With pretest scores or covariates, a group has residuals of 0 when its
#' outcome is an exact linear function of them, with the slopes of the
#' fit. With the pretest and no covariates, for example, Condition |
#' pretested is singular when every pretested participant's score changes
#' by the same amount from pretest to posttest, or none changes. The
#' unpretested groups have no pretest scores, and neither does the model
#' that gives the Pretest x Condition test with `sensitization_contrast =
#' "unadjusted"`.
#'
#' Computed residuals are 0 only up to rounding error, so the matrix,
#' standardized by the contrasts' model-based covariance (it is singular
#' exactly when the HC2 matrix is), is taken as singular when either
#' holds:
#'
#' - its reciprocal condition number is below the machine epsilon, the rule
#'   by which base R's `solve()` refuses a matrix;
#' - its smallest eigenvalue is at most the square of 10N times the machine
#'   epsilon times the root mean square of the outcome, for N
#'   participants. That eigenvalue is a weighted mean of the participants'
#'   squared residuals, each divided by one minus its leverage, so this
#'   rule asks whether the residuals that carry some direction of the
#'   contrasts are 0 up to rounding error. That error follows the size of
#'   the outcome, the other groups' included, so the bound does too.
#'
#' The second rule catches a test whose groups all have an outcome that
#' does not vary: its matrix is then made of rounding error alone, the
#' first rule does not find it singular, and it would give an arbitrary
#' statistic. Rounding error also depends on the design, so the bound is a
#' margin, not a proof. In checks of designs whose groups were within 10
#' times of each other in size and whose covariates were not nearly
#' collinear, the two rules found every test whose residuals are 0 in
#' exact arithmetic; in those that the first rule did not find, the root
#' of the smallest eigenvalue was at most 6% of the root of the bound.
#' With groups of more different sizes, or nearly collinear covariates,
#' rounding error can exceed the bound, and the test is then reported with
#' an arbitrary statistic instead of `NA`. Every such miss in the checks
#' came with compared groups whose outcome was constant within each
#' group: all of them, or, in one design, two of three (groups of 2 at 0
#' among groups of 100,000). With compared groups 100 times the size of
#' the others, the root reached 83% of the root of the bound. Without
#' nearly collinear covariates, the smallest ratios of group sizes at
#' which misses were found were 300,
#' with the compared groups the larger (groups of 1,500 against groups of
#' 5), and 7,500, with them the smaller (groups of 2 among groups of
#' 15,000).
#' The second rule also takes as singular a test whose groups
#' vary by less than about 10N times the machine epsilon of the outcome's
#' root mean square: an outcome whose spread is that small against its
#' distance from zero, or groups whose spread is that small against the
#' others'. The test's `df2`, which depends on the design alone,
#' is still given, and a classed warning, `solomonR_singular_test_warning`,
#' names the test. With `robust = "CR2"`, the test comes from
#' [clubSandwich::Wald_test()], which makes neither check: on such a matrix
#' it stops or gives an arbitrary value, depending on rounding error.
#'
#' With `y_pre`, `sensitization_check` gives both Pretest x Treatment
#' contrasts of each comparison, adjusted and unadjusted for the pretest,
#' and, for the linear model, the gap of each comparison and the bias I_k =
#' -b (s_k - s_C), each treatment against the control; see "Pretest x
#' Treatment when posttests are missing". With `sensitization_contrast =
#' "unadjusted"`, the Pretest x Treatment rows of `effects` and the omnibus
#' test of Pretest x Condition come from the model without the pretest.
#'
#' The p-values of each contrast are adjusted across the comparisons, by
#' Holm's (1979) procedure by default. It controls the familywise error rate
#' "for any combination of true hypotheses" (p. 65). A comparison without a
#' p-value still counts among the comparisons (see "HC3 at leverage 1").
#' The confidence intervals are not adjusted. The result has class
#' `solomon_ngroup`.
#'
#' The effects table ends with the pretest effect in each condition (see
#' "The pretest effect"), with `comparison` naming the condition:
#' `Pretest effect | control` for the control and `Pretest effect | treated`
#' for each treatment, whose p-values are adjusted across the treatments.
#' The `Pretest main effect`, with `comparison` `"All conditions"`, is their
#' equal-weighted average over the k + 1 conditions. Steyn (2009) tests the
#' pretest main effect separately for each intervention, in the two-way
#' analysis of variance of that intervention's groups and the control groups
#' that [fit_solomon_steyn()] carries out; this row averages over all the
#' conditions and is adjusted for the pretest score.
#'
#' Published studies with several treatments analyzed them as overlapping
#' four-group designs: one for each treatment against the control (McCarthy &
#' Tucker, 2002), or one for each pair of conditions (Mai et al., 2020). Those
#' analyses reuse the same groups, so their tests are dependent, and each
#' extra analysis adds to the chance of a false finding. The joint model asks
#' each question once. In Mai et al.'s (2020) six-group study, the Pretest x
#' Condition test of the posttests alone (without the pretest as a
#' covariate), with conventional covariance, gives F(2, 127) = 1.86,
#' p = .161. [fit_solomon_steyn()] carries out the sequence of tests Steyn
#' (2009) proposed for these designs.
#'
#' `r lifecycle::badge("experimental")` The analysis of designs with several
#' treatments is experimental. The package's first simulation study (issue
#' #45; 112 scenarios with two or three treatments and 10 to 50 participants
#' per group, 5,000 replications each) judged the analysis as it then was.
#' The omnibus tests of its HC3 fits were the Wald tests above, W / k on the
#' F distribution with k and N - p degrees of freedom, which Gaussian fits
#' with the identity link no longer give. In that study:
#'
#' - the treatment contrasts were unbiased, and coverage of their 95%
#'   intervals was 0.939 to 0.967;
#' - the familywise error rates of the Holm-adjusted comparisons were at most
#'   0.059;
#' - the former Pretest x Condition test and the former test of the
#'   conditions averaged over pretest rejected a true null hypothesis in
#'   0.036 to 0.055 of replications;
#' - with three treatments and 10 participants per group, the former omnibus
#'   tests of Condition | pretested and Condition | unpretested rejected in
#'   0.055 to 0.069 of replications at the .05 level. The rule for error
#'   control set before the study was therefore not met.
#'
#' The AHT test replaced those tests for that reason, by an amendment of
#' the protocol posted on issue #45 before any run of the new study. That
#' study has not yet run, so the package reports no simulation results for
#' the AHT test in Solomon designs, and the analysis stays experimental
#' until it does. The contrasts, their HC3 standard errors, and the Holm
#' adjustment have not changed.
#'
#' The first study did not cover the pretest effects, which were added later
#' (issue #104), binary or count outcomes, clustered designs, or comparisons
#' given as weights. It is reported in the article "Designs With Several
#' Treatments: Validating the Joint Model".
#'
#' @param y_post numeric posttest vector
#' @param treat 0/1 (or logical) treatment indicator (1 = treatment); or, for
#'   a design with several treatments, a factor or character vector of
#'   conditions, with the control named by `control`
#' @param pretested 0/1 (or logical) pretest indicator (1 = group received pretest)
#' @param y_pre numeric pretest vector: the pretest score for pretested
#'   participants and `NA` for the others
#' @param covariates optional covariates, one value or row per participant:
#'   - a data frame, one covariate per column;
#'   - a numeric, logical, or factor vector, one covariate, named by the
#'     variable when given by its bare name (`covariates = age`), and
#'     `covariate` otherwise. A one-dimensional array without a class, such
#'     as `tapply(age, cluster, mean)[as.character(cluster)]` gives, is taken
#'     as a vector;
#'   - a numeric or logical matrix, one covariate per column, named by its
#'     column names, with `covariate1`, `covariate2`, ... for columns
#'     without one. `cbind()` turns a factor into its integer codes, and
#'     with a character vector makes every column character, which stops,
#'     so give such covariates in a data frame, such as
#'     `data.frame(age, region)`, or by name with `data`;
#'   - with `data`, the names of its columns (`covariates = c("age", "z")`),
#'     each of which must be a column and be given once, or one column by
#'     its bare name. A numeric or logical matrix column, such as
#'     `d$age_z <- scale(d$age)` makes, given by its bare name or by its
#'     name, is named as [stats::glm()] names it: `age_z` when it has one
#'     column, and otherwise the name of the column followed by each
#'     column's name, or by its position when it has no column names
#'     (`two1`, `two2`). A logical matrix column of several columns is
#'     taken only by its bare name; by its name, it stops (see below). A
#'     character matrix column of one column, given by its bare name or by
#'     its name, is one categorical covariate, named by the column; one of
#'     several columns stops (see below). A matrix from outside `data` is
#'     named by its column names, as above, also when given by its bare
#'     name.
#'
#'   A data frame or a matrix stops with an error when two of its columns
#'   have the same name, and a data frame when a column has no name. So
#'   does a logical or character matrix column of several columns, such as
#'   `d$lm2 <- cbind(d$age > 40, d$z > 0)` makes, given by its name or in a
#'   data frame, as [stats::glm()] cannot fit it, and a character one also
#'   by its bare name. A value of the wrong length stops too, and so does
#'   a covariate with a name that the model reserves for its own columns:
#'   in every design, `y`, `pretested`, `pre_obs` (the pretest),
#'   `condition`, and `log_exposure`, with or without `y_pre` and
#'   `exposure`; `treat` in a four-group design; and, with several
#'   treatments, `treat_` followed by each treatment's name. The error
#'   lists the reserved names; rename the covariate. Any other form stops
#'   with an error, so that no covariate is left out unnoticed, for
#'   example: a character vector without `data` (give the data frame as
#'   `data`, or a categorical covariate as a factor); a list that is not a
#'   data frame; an array of more than two dimensions; and a vector of
#'   another type, such as a date (give it as a column of a data frame).
#' @param robust character: "HC3" (default), "none", or "CR2" (cluster-robust; requires `cluster`)
#' @param cluster optional clustering id (e.g., class/site), one value per
#'   participant. CR2 fits refuse a cluster ID that is missing (`NA`), empty
#'   (`""`), or only white space (spaces, tabs, or line breaks, which
#'   [trimws()] removes) for a participant included in the model, with an
#'   error of class `solomonR_cluster_error`: give every cluster a label. A
#'   factor is taken by its labels, so a level `""` or `NA` that such a
#'   participant has is refused, and an unused one is not. CR2 fits also
#'   refuse designs in which a Solomon cell contains a single cluster,
#'   because cluster and condition are then confounded; see
#'   [validate_solomon()]. A classed warning (`solomonR_small_df_warning`)
#'   flags Solomon contrasts whose Satterthwaite degrees of freedom are below
#'   4, where Tipton (2015) advises that p-values not be trusted. With
#'   several treatments, a warning of that class also flags omnibus tests
#'   with 4 or fewer denominator degrees of freedom (see "Designs with
#'   several treatments").
#' @param family model family (default gaussian()), given as a family object,
#'   a family function, or its name; or `"negative_binomial"` for the NB2
#'   model for counts.
#' @param conf_level confidence level for intervals (default 0.95)
#' @param exposure optional positive, finite exposure (for example,
#'   observation time) for each participant, entered as a log offset; requires
#'   a log-link family such as `poisson()` or `"negative_binomial"`. Contrasts
#'   are then log rate ratios per unit of exposure. An exposure of 0 or below
#'   stops with an error. A participant whose exposure is missing is left out
#'   of the model, with a warning when they have a posttest and their
#'   condition and pretesting are recorded (see "Participants with a missing
#'   exposure").
#' @param control the control condition, when `treat` is a factor or
#'   character vector. With two conditions the design is a four-group design
#'   and the result is the same as with a 0/1 `treat`; with three or more it
#'   is an N-group design (see "Designs with several treatments").
#' @param contrasts for designs with several treatments: `"control"` (each
#'   treatment against the control), `"pairwise"` (every pair of
#'   conditions), or a named list of weight vectors named by condition, one
#'   per comparison, each summing to zero.
#' @param adjust for designs with several treatments: the adjustment of the
#'   p-values of each contrast across the comparisons, `"holm"` (Holm, 1979;
#'   the default), `"bonferroni"`, or `"none"`.
#' @param data optional data frame. When supplied, the other data arguments
#'   are looked up in it first: give them as bare column names
#'   (`y_post = post`) or as strings (`y_post = "post"`).
#' @param pretest_center with `y_pre`, the mean pretest at which the
#'   pretested groups are compared with the unpretested groups (issue #135).
#'   `"analyzed"` (the default): the mean pretest of the pretested
#'   participants in the model. `"observed"`: the mean of every observed
#'   pretest among the pretested participants, with or without a posttest,
#'   condition, covariate, or exposure; their rows must be in the data, with
#'   `y_post` missing, or this gives the default. Only the pretest effects
#'   (and the coefficient of `pretested`, with its standard error and
#'   covariances) depend on it; the treatment contrasts, Pretest x
#'   Treatment, and the fitted values do not, on the model's scale. Ignored
#'   without `y_pre`.
#' @param missing_pretest with `y_pre`, how pretested participants who have
#'   a posttest but no pretest are handled (issue #142). `"indicator"` keeps
#'   them by the missing-indicator method (Groenwold et
#'   al., 2012): their centered pretest is set to 0, a 0/1 column,
#'   `pre_missing`, marks them, and each pretest effect is evaluated at that
#'   column's mean among the pretested participants in the model. `"drop"`
#'   leaves them out of the model, as earlier versions did. When it is not
#'   given, or is `NULL`, it is `"indicator"` for linear (gaussian,
#'   identity link), logistic, and Poisson (log link) fits, and `"drop"` for
#'   every other family and link. See
#'   "Pretested participants without a pretest", which says what each
#'   assumes, when the default is badly biased, and why `"drop"` goes with
#'   `pretest_center = "observed"`. Ignored without `y_pre`.
#' @param sensitization_contrast with `y_pre`, which Pretest x Treatment
#'   contrast fills its row of `effects` (issue #143): `"adjusted"` (the
#'   default), adjusted for the pretest, or `"unadjusted"`, from the same
#'   model without the pretest, with any `covariates`, on the same
#'   participants (without covariates, the 2 x 2 analysis of the posttests).
#'   Both are returned in `sensitization_check` and, on the identity and the
#'   log link, printed. Fix it before the data are seen; see "Pretest x
#'   Treatment when posttests are missing". `"unadjusted"` needs the identity
#'   or the log link. Ignored without `y_pre`.
#' @param y,pretest_score `r lifecycle::badge("deprecated")` Use `y_post`
#'   and `y_pre`.
#' @return An object of class `solomon_glm`, a list with:
#'   - `effects`: the four treatment contrasts, `ATE (avg over pretest)`,
#'     `Pretest x Treatment`, `Treatment | pretested`, and
#'     `Treatment | unpretested`, followed by the three pretest effects,
#'     `Pretest effect | control`, `Pretest effect | treated`, and
#'     `Pretest main effect`, in the columns `contrast`, `estimate`,
#'     `std.error`, `statistic`, `df` (`Inf` for a normal reference
#'     distribution), `p.value`, `conf.low`, and `conf.high`, followed by
#'     the Wald partial R-squared and its interval (`r2`, `r2_lo`, and
#'     `r2_hi`).
#'   - `conf_level`: the confidence level of the intervals.
#'   - `coefficients`: the coefficients of the model, in the same columns
#'     through `conf.high`, with `term` for `contrast`.
#'   - `model`: the fitted model, a `glm` object, fitted to the covariates
#'     and the pretest as given. Its `converged` and `iter` are those of
#'     that fit, not of the standardized one (see "Covariates").
#'   - `vcov`: the covariance matrix of the coefficients, as `robust` sets
#'     it. With CR2 it is the clubSandwich object, or, with a pretest or a
#'     numeric covariate, a matrix (see "Covariates"). Under HC3, its entries
#'     that depend on a participant whose leverage is 1 are `NA` (see "HC3
#'     at leverage 1").
#'   - `covariate_scaling`: with a pretest or numeric covariates, the
#'     parameterization in which the inference was computed (see
#'     "Covariates"): the `means` and `scales` of the pretest, `pre_obs`
#'     (a mean of 0 and the power of two it was divided by), and of the
#'     numeric covariates (their means and standard deviations over the
#'     participants in the model), and the `coefficients` and the covariance
#'     `vcov` of the model with them standardized; otherwise `NULL`. Outside
#'     the stable interface (see [solomon_output]).
#'   - `dispersion`: the Pearson dispersion statistic for binomial, Poisson,
#'     and negative-binomial fits, and `NA` for the others.
#'   - `theta`: for negative-binomial fits, its estimate, standard error,
#'     and \eqn{\alpha = 1/\theta}; otherwise `NULL`.
#'   - `pretest_mean`: the mean pretest at which the pretest is centered, the
#'     center used; `NA` without `y_pre`.
#'   - `pretest_center`: the center used, `"analyzed"` or `"observed"`.
#'   - `pretest_mean_analyzed` and `pretest_mean_observed`: the two centers,
#'     the mean pretest of the pretested participants in the model and the
#'     mean of every observed pretest among the pretested participants; `NA`
#'     without `y_pre`.
#'   - `pretest_n`: the numbers of pretested participants with a pretest in
#'     the model (`analyzed`) and in all (`observed`), and, of those outside
#'     the model, how many have no posttest (`no_posttest`) and, when there
#'     are any, how many have no recorded condition, with a posttest or
#'     without (`no_condition`); the others lack a covariate or the exposure.
#'     `NULL` without `y_pre`.
#'   - `pretest_sensitivity`: the pretest effects at both centers (see "The
#'     pretest effect when posttests are missing"), a list with `effects`
#'     (the pretest rows of the effects table at each `center`, the center
#'     used giving the rows of `effects`); `difference` (each pretest
#'     effect's estimates at the `analyzed` and `observed` centers and their
#'     `difference`); `slope`, the pretest slope; `m1`, the share of the
#'     pretested participants with a pretest who are not in the model;
#'     `pretest_means`, the mean pretest of those `analyzed` and
#'     `not_analyzed`; `delta`, on the identity link only, each unpretested
#'     group's `condition`, `n`, share not analyzed `m0`, and the offset
#'     `delta` the default assumes (`NA` where `m0` is 0), and otherwise
#'     `NULL`; `predicted`, what the pretested dropouts' pretests predict for
#'     them; `attrition`, each group's `n`, `posttest_missing`, and `share`;
#'     `differ`, whether the two centers differ; and `note`, the reason the
#'     other center's standard errors are missing, if they are. The other
#'     center's effects are computed without a refit, by moving the
#'     contrasts, with the variance of its mean stacked as for the center
#'     used. `NULL` without `y_pre`; outside the stable interface (see
#'     [solomon_output]).
#'   - `missing_pretest`: the handling of pretested participants without a
#'     pretest that the fit used, `"indicator"` or `"drop"` (see "Pretested
#'     participants without a pretest").
#'   - `n_missing_pretest`: by condition, the number of pretested
#'     participants who have a posttest and every other variable of the
#'     model but no pretest, whom `"indicator"` keeps or would keep. `NULL`
#'     without `y_pre`.
#'   - `missing_pretest_share`: their share, m, of the pretested
#'     participants analyzed with them kept; `NA` without `y_pre`.
#'   - `missing_pretest_sensitivity`: when there is such a participant, a
#'     list with `effects` (each pretest effect `kept` and `dropped`, and
#'     their `difference`); `posttests` (for each condition, the number and
#'     the mean posttest of the pretested participants analyzed without a
#'     pretest, `n_without` and `mean_without`, and with one, `n_with` and
#'     `mean_with`); `separation` (-1 when every participant kept has the
#'     outcome 0 or a count of 0, 1 when every one has the outcome 1, and 0
#'     otherwise); and `one` (whether there is exactly one). When some of
#'     them have a level of a covariate that only such participants have,
#'     `separation` is about the others, and, if it is not 0 although the
#'     outcomes of all of them differ, `separated_by` gives the number of
#'     the others. Otherwise `NULL`. Outside the stable interface.
#'   - `missing_pretest_arm_check`: when there is such a participant, the
#'     arm check, a row for each treatment against the control
#'     (`comparison`): among the pretested participants analyzed and, under
#'     `"drop"`, those dropped, the
#'     number, mean, and standard deviation of the observed pretests in the
#'     control (`n_control`, `mean_control`, and `sd_control`) and in the
#'     treatment (`n_treatment`, `mean_treatment`, and `sd_treatment`),
#'     their `difference`, Hedges' `g`, Welch's t test (`statistic`, `df`,
#'     and `p.value`), the number and the share without a pretest in each
#'     (`missing_control`, `share_control`, `missing_treatment`, and
#'     `share_treatment`), and Fisher's exact test of those shares
#'     (`fisher_p`). Otherwise `NULL`. Outside the stable interface.
#'   - `n_missing_assignment`: the number of participants left out because
#'     `treat` alone (`treat`), `pretested` alone (`pretested`), or both
#'     (`both`) are missing (see "Participants with a missing treatment or
#'     pretest assignment"); zeros when both are complete.
#'   - `n_missing_covariate`: by group, named as `"pretested treatment"`,
#'     the number of participants who have a posttest and every other
#'     variable of the model but lack a covariate (see "Participants with a
#'     missing covariate"); `missing_covariates`: the covariates they lack,
#'     each with the number of them who lack it (empty when they lack none).
#'     `NULL` without `covariates`. `missing_pretest_covariate_rows`: the
#'     row numbers in the data of the pretested participants who have a
#'     posttest and every other variable of the model but lack both the
#'     pretest and a covariate (empty when there are none); `NULL` without
#'     `covariates` or without `y_pre`.
#'   - `n_missing_exposure`: by group, named as in `n_missing_covariate`,
#'     the number of participants with a posttest who are left out because
#'     the exposure is missing (see "Participants with a missing exposure");
#'     `missing_exposure_also`: of these, how many lack the pretest
#'     (`pretest`) or a covariate (`covariate`) as well, naming only what
#'     someone lacks; one participant can be in both numbers. `NULL` without
#'     `exposure`.
#'     `missing_pretest_exposure_rows`: the row numbers in the data of the
#'     pretested participants who have a posttest but lack both the pretest
#'     and the exposure (empty when there are none), and
#'     `missing_pretest_exposure_covariate`: how many of these lack a
#'     covariate as well; both `NULL` without `exposure` or without `y_pre`.
#'   - `condition_names`: when `control` named the control, the names of the
#'     two conditions, the control first; otherwise `NULL`. The figures of
#'     the data, such as [plot_solomon_means()], use them. Outside the
#'     stable interface.
#'   - `robust`, `family`, `cluster` (the cluster of each participant), and
#'     `n_clusters`: the settings used. The last two are `NULL` without
#'     `cluster`.
#'   - `hc3_leverage`: with `robust = "HC3"`, the row numbers in the data of
#'     the participants whose leverage is 1 (see "HC3 at leverage 1"), and
#'     an empty vector when there are none; `NULL` with the other
#'     covariances.
#'   - `sensitization_check`: with `y_pre`, Pretest x Treatment adjusted and
#'     unadjusted for the pretest (see "Pretest x Treatment when posttests
#'     are missing"), a list with:
#'     - `contrast`: the primary contrast, `sensitization_contrast`;
#'     - `estimates`: both Pretest x Treatment rows of each comparison
#'       (`comparison`, `"adjusted"` or `"unadjusted"` in `analysis`), in the
#'       columns of `effects`, with `primary`;
#'     - `weights`: the weights of each comparison over the conditions;
#'     - `gap`: for the linear model only (otherwise `NULL`), one row for
#'       each comparison: `gap` (adjusted minus unadjusted); `slope` (b) and
#'       `slope_se`, in pretest units, under the fit's covariance;
#'       `pretest_difference`, the factor of -b; `indicator_part`, the term
#'       of `pre_missing` (`NA` without it); `randomization` and
#'       `selection`, the split of the pretest difference; `bias` (I);
#'       `bias_se_fixed`, `bias_conf_low_fixed`, and `bias_conf_high_fixed`
#'       (b treated as fixed); `bias_se_delta`, `bias_conf_low_delta`, and
#'       `bias_conf_high_delta` (the variance of b added), two intervals
#'       that the print does not give; `sd_posttest`, the
#'       pooled within-cell SD of the posttest, and `bias_sd`; and Hedges'
#'       `g` of the pretests of the pretested participants analyzed between
#'       the two conditions compared (What Works Clearinghouse, 2022,
#'       Equations E.1--E.3, p. 162), with `g_conf_low` and `g_conf_high`;
#'     - `arms`: for each condition, the pretested participants with a
#'       pretest (`n_all`, `mean_all`) and those analyzed (`n_analyzed`,
#'       `mean_analyzed`), the selection `shift`, and `shift_se`, both `NA`
#'       where the shift cannot be estimated (see `bias_reason`);
#'     - `groups`: each group's participants (`n`), those `analyzed`, and
#'       those without a posttest (`posttest_missing`);
#'     - `tests`: Fisher's test of loss by treatment condition
#'       (`loss_by_condition`, with `loss_by_condition_test`, `"exact"` or
#'       `"simulated"`) and the Wald test of equal shifts (`equal_shifts`),
#'       descriptions only;
#'     - `raw_pretest_effects`: the pretest effects of the model without the
#'       pretest, whose difference is the unadjusted contrast;
#'     - `missing`: whether a posttest is missing;
#'     - `unpretested_complete`: whether every unpretested participant in
#'       the data is in the model;
#'     - `covariates`: the names of the covariates; `indicator`: whether the
#'       fit keeps pretested participants without a pretest; and `exposure`:
#'       whether it has an exposure;
#'     - `bias_reason`: `NULL`, or why I is not given: `"link"`,
#'       `"covariates"`, `"indicator"`, `"no_pretested_dropouts"`, or
#'       `"dropouts_without_pretest"` (in an arm, every pretested
#'       participant without a posttest lacks a pretest; I is then `NA` for
#'       the comparisons that involve that arm); and `interval_reason`:
#'       `NULL`, or `"CR2"`;
#'     - `family`, `link`, `robust`, `conf_level`, and `comparator_error`
#'       (the message of a failed comparator, whose rows are then `NA`).
#'
#'     `NULL` without `y_pre`. Outside the stable interface (see
#'     [solomon_output]).
#'   - `call`, and `data` (the data the model was fitted to), which
#'     solomonR's own functions use. In a fit that keeps a pretested
#'     participant without a pretest, `data` holds the column `pre_missing`,
#'     which [marginal_solomon()] and [plot_sensitization()] read. A
#'     character covariate is held in
#'     `data`, and in the model frame of `model`, as a factor made with
#'     [factor()] when the fit is made, so its levels are sorted by the
#'     collation of that R session, as were the levels its coefficients are
#'     named and ordered by. A level seen only in rows the model did not use
#'     is a level of the factor in `data` but has no coefficient.
#'     [marginal_solomon()] and [plot_sensitization()] then code the
#'     covariate as the fit did, whatever the collation when they run
#'     (issue #170).
#'
#'   For a design with several treatments, an object of class
#'   `solomon_ngroup`, with the same elements and these changes:
#'   - `effects` has a `comparison` column before `contrast` and the
#'     adjusted p-values `p.adjusted` after `conf.high`. It has the four
#'     treatment contrasts for each comparison, then the pretest effect in
#'     each condition and the pretest main effect.
#'   - `omnibus`: the omnibus tests, in the columns `test`, `statistic`,
#'     `df1`, `df2`, `p.value`, `reference` (`"F"` or `"chisq"`), and
#'     `method`. `method` names the test of each row (see "Designs with
#'     several treatments"): `"AHT, HC2 (Pustejovsky & Tipton, 2018)"`,
#'     `"Wald F, HC3"`, `"Wald chi-square, HC3"`, `"F, model-based"`,
#'     `"chi-square, model-based"`, or
#'     `"AHT, CR2 (Pustejovsky & Tipton, 2018)"`. `df2` is usually not a
#'     whole number for an AHT test, and is `Inf` for a chi-square test.
#'   - `conditions`, in place of `condition_names`: the control and the
#'     treatments, with their model terms (`condition`, `role`, and `term`).
#'   - `weights`: the weights of each comparison over the conditions, one
#'     row for each comparison.
#'   - `adjust`: the adjustment of the p-values.
#'   - The tables of `pretest_sensitivity` have `comparison` first, as
#'     `effects` does, and its `effects` has `p.adjusted`; `delta` has a row
#'     for each unpretested group.
#'   - The `effects` of `missing_pretest_sensitivity` have `comparison`
#'     first, naming the condition, and `n_missing_pretest` and its
#'     `posttests` are given for each condition.
#'
#'   The `effects` table, `conf_level`, and [`tidy()`][solomon_output],
#'   which returns the table, are the stable interface of the result; see
#'   [solomon_output].
#' @references
#' Albert, A., & Anderson, J. A. (1984). On the existence of maximum
#' likelihood estimates in logistic regression models. *Biometrika, 71*(1),
#' 1–10. https://doi.org/10.1093/biomet/71.1.1
#'
#' Bell, M. L., Kenward, M. G., Fairclough, D. L., & Horton, N. J. (2013).
#' Differential dropout and bias in randomised controlled trials: When it
#' matters and when it may not. *BMJ, 346*, Article e8668.
#' https://doi.org/10.1136/bmj.e8668
#'
#' Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors for
#' linear regression with multi-stage samples. *Survey Methodology, 28*(2),
#' 169–181.
#'
#' Cameron, A. C., & Trivedi, P. K. (2013). *Regression analysis of count data*
#' (2nd ed.). Cambridge University Press.
#' https://doi.org/10.1017/CBO9781139013567
#'
#' Campbell, D. T. (1957). Factors relevant to the validity of experiments in
#' social settings. *Psychological Bulletin, 54*(4), 297–312.
#' https://doi.org/10.1037/h0040950
#'
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Carpenter, J. R., & Kenward, M. G. (2007). *Missing data in randomised
#' controlled trials: A practical guide*. Health Technology Assessment
#' Methodology Programme. https://researchonline.lshtm.ac.uk/id/eprint/4018500
#'
#' Carpenter, J. R., & Smuk, M. (2021). Missing data: A statistical framework
#' for practice. *Biometrical Journal, 63*(5), 915–947.
#' https://doi.org/10.1002/bimj.202000196
#'
#' Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from oranges:
#' Comparing noncollapsible effect estimators and their standard errors after
#' adjustment for different covariate sets. *Biometrical Journal, 63*(3),
#' 528–557. https://doi.org/10.1002/bimj.201900297
#'
#' European Medicines Agency. (2015). *Guideline on adjustment for baseline
#' covariates in clinical trials* (EMA/CHMP/295050/2013).
#' https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-adjustment-baseline-covariates-clinical-trials_en.pdf
#'
#' Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
#' Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in clinical
#' research: When and when not to use the missing-indicator method for
#' analysis. *Canadian Medical Association Journal, 184*(11), 1265–1269.
#' https://doi.org/10.1503/cmaj.110977
#'
#' Hayes, A. F., & Cai, L. (2007). Using heteroskedasticity-consistent standard
#' error estimators in OLS regression: An introduction and software
#' implementation. *Behavior Research Methods, 39*(4), 709–722.
#' https://doi.org/10.3758/BF03192961
#'
#' Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#' *Scandinavian Journal of Statistics, 6*(2), 65–70.
#' https://www.jstor.org/stable/4615733
#'
#' Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
#' Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
#' Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
#' Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S. N.,
#' . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
#' Updated guideline for reporting randomised trials. *BMJ, 389*, Article
#' e081124. https://doi.org/10.1136/bmj-2024-081124
#'
#' Imbens, G. W., & Kolesár, M. (2016). Robust standard errors in small samples:
#' Some practical advice. *The Review of Economics and Statistics, 98*(4),
#' 701–712. https://doi.org/10.1162/REST_a_00552
#'
#' International Conference on Harmonisation of Technical Requirements for
#' Registration of Pharmaceuticals for Human Use. (1998). *ICH harmonised
#' tripartite guideline: Statistical principles for clinical trials E9*.
#' https://database.ich.org/sites/default/files/E9_Guideline.pdf
#'
#' Kayembe, M. T., Jolani, S., Tan, F. E. S., & van Breukelen, G. J. P.
#' (2020). Imputation of missing covariate in randomized controlled trials
#' with a continuous outcome: Scoping review and new results.
#' *Pharmaceutical Statistics, 19*(6), 840–860.
#' https://doi.org/10.1002/pst.2041
#'
#' Lin, W. (2013). Agnostic notes on regression adjustments to experimental
#' data: Reexamining Freedman's critique. *The Annals of Applied Statistics,
#' 7*(1), 295–318. https://doi.org/10.1214/12-AOAS583
#'
#' Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
#' standard errors in the linear regression model. *The American Statistician,
#' 54*(3), 217–224. https://doi.org/10.1080/00031305.2000.10474549
#'
#' MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
#' covariance matrix estimators with improved finite sample properties. *Journal
#' of Econometrics, 29*(3), 305–325.
#' https://doi.org/10.1016/0304-4076(85)90158-7
#'
#' Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness of
#' transfer interventions using Solomon four-group designs. *Education
#' Sciences, 10*(4), Article 92. https://doi.org/10.3390/educsci10040092
#'
#' Mavridis, D., White, I. R., Higgins, J. P. T., Cipriani, A., & Salanti, G.
#' (2015). Allowing for uncertainty due to missing continuous outcome data in
#' pairwise and network meta-analysis. *Statistics in Medicine, 34*(5),
#' 721–741. https://doi.org/10.1002/sim.6365
#'
#' McCarthy, A. M., & Tucker, M. L. (2002). Encouraging community service
#' through service learning. *Journal of Management Education, 26*(6), 629–647.
#' https://doi.org/10.1177/1052562902238322
#'
#' Moher, D., Hopewell, S., Schulz, K. F., Montori, V., Gøtzsche, P. C.,
#' Devereaux, P. J., Elbourne, D., Egger, M., & Altman, D. G. (2010). CONSORT
#' 2010 explanation and elaboration: Updated guidelines for reporting parallel
#' group randomised trials. *BMJ, 340*, Article c869.
#' https://doi.org/10.1136/bmj.c869
#'
#' Morris, T. P., Walker, A. S., Williamson, E. J., & White, I. R. (2022).
#' Planning a method for covariate adjustment in individually randomised
#' trials: A practical guide. *Trials, 23*, Article 328.
#' https://doi.org/10.1186/s13063-022-06097-z
#'
#' National Research Council. (2010). *The prevention and treatment of missing
#' data in clinical trials*. The National Academies Press.
#' https://doi.org/10.17226/12955
#'
#' Newman, I., Benz, C., & Williams, J. D. (1990). Alternatives in analyzing the
#' Solomon four group design. *Multiple Linear Regression Viewpoints, 17*(2),
#' 91–103. https://ojs.lib.ua.edu/glmj/article/view/125
#'
#' Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
#' cluster-robust variance estimation and hypothesis testing in fixed effects
#' models. *Journal of Business & Economic Statistics, 36*(4), 672–683.
#' https://doi.org/10.1080/07350015.2016.1247004
#'
#' Rajh-Weber, H., Huber, S. E., & Arendasy, M. (2025). A practice-oriented
#' guide to statistical inference in linear modeling for non-normal or
#' heteroskedastic error distributions. *Behavior Research Methods, 57*(12),
#' Article 338. https://doi.org/10.3758/s13428-025-02801-4
#'
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#' variance components. *Biometrics Bulletin, 2*(6), 110–114.
#' https://doi.org/10.2307/3002019
#'
#' Seaman, S., Galati, J., Jackson, D., & Carlin, J. (2013). What is meant by
#' "missing at random"? *Statistical Science, 28*(2), 257–268.
#' https://doi.org/10.1214/13-STS415
#'
#' Solomon, R. L. (1949). An extension of control group design. *Psychological
#' Bulletin, 46*(2), 137–150. https://doi.org/10.1037/h0062958
#'
#' Solomon, R. L., & Lessac, M. S. (1968). A control group design for
#' experimental studies of developmental processes. *Psychological Bulletin,
#' 70*(3, Pt. 1), 145–150. https://doi.org/10.1037/h0026147
#'
#' Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation. *The
#' American Statistician, 56*(1), 29–38.
#' https://doi.org/10.1198/000313002753631330
#'
#' Steiger, J. H. (2004). Beyond the F test: Effect size confidence intervals
#' and tests of close fit in the analysis of variance and contrast analysis.
#' *Psychological Methods, 9*(2), 164–182.
#' https://doi.org/10.1037/1082-989X.9.2.164
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' Tipton, E. (2015). Small sample adjustments for robust variance estimation
#' with meta-regression. *Psychological Methods, 20*(3), 375–393.
#' https://doi.org/10.1037/met0000011
#'
#' Venables, W. N., & Ripley, B. D. (2002). *Modern applied statistics with S*
#' (4th ed.). Springer. https://doi.org/10.1007/978-0-387-21706-2
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#'
#' What Works Clearinghouse. (2022). *What Works Clearinghouse procedures and
#' standards handbook, version 5.0* (WWC 2022008REV). U.S. Department of
#' Education, Institute of Education Sciences, National Center for Education
#' Evaluation and Regional Assistance. https://ies.ed.gov/ncee/wwc/Handbooks
#'
#' White, I. R., Horton, N. J., Carpenter, J., & Pocock, S. J. (2011). Strategy
#' for intention to treat analysis in randomised trials with missing outcome
#' data. *BMJ, 342*, Article d40. https://doi.org/10.1136/bmj.d40
#'
#' White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
#' baseline measurements in randomized trials. *Statistics in Medicine, 24*(7),
#' 993–1007. https://doi.org/10.1002/sim.1981
#'
#' Zhang, J.-T. (2013). Tests of linear hypotheses in the ANOVA under
#' heteroscedasticity. *International Journal of Advanced Statistics and
#' Probability, 1*(2), 9–24. https://doi.org/10.14419/ijasp.v1i2.908
#'
#' Zhao, A., & Ding, P. (2024). To adjust or not to adjust? Estimating the
#' average treatment effect in randomized experiments with missing
#' covariates. *Journal of the American Statistical Association, 119*(545),
#' 450–460. https://doi.org/10.1080/01621459.2022.2123814
#' @examples
#' fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
#' fit
#'
#' # The four treatment contrasts and the three pretest effects, as a data
#' # frame; tidy(fit) returns the same table.
#' fit$effects
#'
#' # A six-group design: two treatments and a control (Mai et al., 2020).
#' fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
#'                         control = "Control", data = mai2020)
#' fit6
#'
#' # Posttests are missing in mai2020, so the print gives the pretest effects
#' # at both centers; pretest_sensitivity returns them.
#' fit6$pretest_sensitivity$difference
#' @export
fit_solomon_glm <- function(y_post, treat, pretested, y_pre = NULL,
                            covariates = NULL, robust = c("HC3", "none", "CR2"),
                            cluster = NULL, family = stats::gaussian(),
                            conf_level = 0.95, exposure = NULL,
                            control = NULL, contrasts = "control",
                            adjust = c("holm", "bonferroni", "none"),
                            data = NULL,
                            pretest_center = c("analyzed", "observed"),
                            missing_pretest = c("indicator", "drop"),
                            sensitization_contrast = c("adjusted", "unadjusted"),
                            y = deprecated(),
                            pretest_score = deprecated()) {
  .solomon_data_args(
    data,
    c("y_post", "treat", "pretested", "y_pre", "covariates", "cluster",
      "exposure", "y", "pretest_score"),
    environment(), parent.frame(), as_frame = "covariates"
  )
  if (lifecycle::is_present(y)) {
    .renamed_arg(!missing(y_post), "y", "y_post", "fit_solomon_glm")
    y_post <- y
  }
  if (lifecycle::is_present(pretest_score)) {
    .renamed_arg(!is.null(y_pre), "pretest_score", "y_pre", "fit_solomon_glm")
    y_pre <- pretest_score
  }
  robust <- match.arg(robust)
  pretest_center <- match.arg(pretest_center)
  # When `missing_pretest` is not given, or is NULL, the family decides it,
  # below (issue #142).
  by_family <- missing(missing_pretest) || is.null(missing_pretest)
  if (!by_family) missing_pretest <- match.arg(missing_pretest)
  sensitization_contrast <- match.arg(sensitization_contrast)
  .check_conf_level(conf_level)
  negbin <- identical(family, "negative_binomial")
  if (negbin) {
    if (robust == "CR2") {
      stop("Clustered (CR2) negative-binomial fits are not supported.", call. = FALSE)
    }
    # NB2 uses the log link; the Poisson family stands in for the link checks
    # below and is replaced by the fitted family afterwards.
    family <- stats::poisson()
  }
  if (is.character(family)) family <- get(family, mode = "function", envir = parent.frame())
  if (is.function(family)) family <- family()
  # Rules D1 and D2 of issue #142 changed the default for the families the
  # validation study judged, and for no other.
  if (by_family) missing_pretest <- .missing_pretest_default(family, negbin)
  adjust <- match.arg(adjust)
  # The unadjusted Pretest x Treatment can be the primary contrast on the
  # identity and log links only (issue #143).
  .check_sensitization_contrast(sensitization_contrast, family$link, y_pre)

  conditions <- .solomon_conditions(treat, control)
  if (conditions$k > 1L) {
    return(.fit_solomon_ngroup(
      y_post, conditions, pretested, y_pre, covariates, robust, cluster,
      family, negbin, conf_level, exposure, contrasts, adjust, match.call(),
      pretest_center = pretest_center, missing_pretest = missing_pretest,
      sensitization_contrast = sensitization_contrast
    ))
  }
  if (!(is.character(contrasts) && length(contrasts) == 1L &&
        contrasts %in% c("control", "pairwise"))) {
    stop(
      "`contrasts` applies to designs with more than one treatment; this ",
      "design has one treatment and a control.",
      call. = FALSE
    )
  }

  # Whether the Pretest x Treatment row comes from the model without the
  # pretest, which the warnings then say (issue #143).
  unadjusted <- !is.null(y_pre) && sensitization_contrast == "unadjusted"

  treat <- conditions$treat
  pretested <- .solomon_indicator(pretested, "pretested")

  .solomon_check_lengths(
    y_post = y_post,
    treat = treat,
    pretested = pretested,
    y_pre = y_pre,
    covariates = covariates,
    cluster = cluster,
    exposure = exposure
  )

  # A participant whose condition or pretest indicator is missing is in no
  # group (issue #213): the model leaves them out, and this warning counts
  # them, so the ones below do not.
  missing_assignment <- .missing_assignment(treat, pretested, unadjusted)

  df <- data.frame(
    y = y_post,
    treat = treat,
    pretested = pretested
  )

  if (!is.null(y_pre)) {

    no_pretest <- !is.na(treat) & pretested %in% 1L & is.na(y_pre)
    n_incidental <- sum(no_pretest)

    # The warning names the handling (issue #142).
    if (n_incidental > 0L) {
      .warn_missing_pretest(
        n_incidental, sum(no_pretest & !is.na(y_post)),
        .n_missing_pretest_kept(pretested, y_pre, list(y_post, treat, covariates, exposure)),
        missing_pretest, unadjusted
      )
    }

    if (any(pretested == 0L & !is.na(y_pre), na.rm = TRUE)) {
      warning(
        "Observed `y_pre` values were supplied for unpretested ",
        "participants; these values are ignored.",
        call. = FALSE
      )
    }

    # Safe pretest covariate: equals y_pre in pretested rows, 0 otherwise
    df$pre_obs <- ifelse(df$pretested == 1, y_pre, 0)
  }

  if (!is.null(covariates)) {
    .solomon_check_covariates(covariates, names(df))
    df <- cbind(df, covariates)
    # A character covariate is stored as a factor, with the levels of this
    # session's collation, which the coefficients are named and ordered by
    # (issue #170; .character_covariates_as_factors()).
    df <- .character_covariates_as_factors(df, names(covariates))
  }

  # One model: treatment + pretest indicator + their interaction + (optional) pre_obs
  rhs <- c("treat*pretested",
           if (!is.null(y_pre)) "pre_obs" else NULL,
           if (!is.null(covariates)) .formula_names(names(covariates)) else NULL)
  if (!is.null(exposure)) {
    if (!is.numeric(exposure) || any(exposure <= 0, na.rm = TRUE)) {
      stop("`exposure` must contain positive numbers.", call. = FALSE)
    }
    if (!identical(family$link, "log")) {
      stop("`exposure` requires a log-link family, such as poisson().", call. = FALSE)
    }
    df$log_exposure <- log(exposure)
    rhs <- c(rhs, "offset(log_exposure)")
  }

  # Participants whom only a missing covariate keeps out of the model
  # (issue #193): counted, and named in a classed warning before any fit,
  # as those without a pretest are above. The groups are named as in the
  # design statement of report_solomon(), whatever the conditions are
  # called. Pretested participants who lack both the pretest and a
  # covariate get a warning of their own, which gives their row numbers.
  arm_names <- c("treatment", "control")
  arm <- ifelse(df$treat == 1L, arm_names[1], arm_names[2])
  missing_covariate <- .missing_covariate_counts(
    .missing_covariate_rows(df, covariates, missing_pretest), covariates,
    arm, arm_names, df$pretested
  )
  lacks_both <- .missing_pretest_covariate_rows(df, covariates)
  if (.has_missing_covariate(list(n_missing_covariate = missing_covariate$by_group))) {
    .warn_missing_covariate(missing_covariate, unadjusted,
                            .n_lacks_both(if (!is.null(lacks_both)) which(lacks_both),
                                          missing_pretest))
  }
  if (any(lacks_both)) {
    .warn_missing_pretest_covariate(
      which(lacks_both),
      .missing_covariate_counts(lacks_both, covariates, arm, arm_names, df$pretested),
      missing_pretest
    )
  }
  # Participants left out because the exposure is missing (issue #206):
  # counted and named in the same way.
  missing_exposure <- .missing_exposure(df, covariates, missing_pretest, arm, arm_names,
                                        unadjusted)

  # Pretested participants with a posttest and no pretest (issue #142):
  # `kept` flags those whom only the pretest keeps out of the model. With
  # missing_pretest = "indicator" they are kept: the model gains the
  # indicator that marks them, after the pretest. With no such participant
  # the model is that of "drop". `fml_other` is the model of the handling
  # not in use, for `missing_pretest_sensitivity`.
  kept <- .missing_pretest_rows(df)
  indicator <- missing_pretest == "indicator" && any(kept)
  fml_other <- NULL
  if (any(kept)) {
    rhs_indicator <- append(rhs, .missing_pretest_column, after = match("pre_obs", rhs))
    fml_other <- stats::as.formula(
      paste("y ~", paste(if (indicator) rhs else rhs_indicator, collapse = " + "))
    )
    if (indicator) rhs <- rhs_indicator
  }
  fml <- stats::as.formula(paste("y ~", paste(rhs, collapse = " + ")))

  # Center the pretest at its mean among the pretested participants in the
  # model, so that the pretesting coefficient compares pretested and
  # unpretested participants at that score (issue #104); or, with
  # `pretest_center = "observed"`, at the mean of every observed pretest
  # among the pretested participants, in the model or not (issue #135).
  # Either center is taken from observed pretests only: the participants
  # kept without one still have a missing `pre_obs` here (issue #142).
  pretest_mean <- NA_real_
  centers <- c(analyzed = NA_real_, observed = NA_real_)
  if (!is.null(y_pre)) {
    centers <- .pretest_centers(df)
    pretest_mean <- centers[[pretest_center]]
    df$pre_obs <- ifelse(df$pretested == 1, df$pre_obs - pretest_mean, 0)
  }

  # The missing-indicator method (Groenwold et al., 2012): the participants
  # kept without a pretest get a centered pretest of 0 and the indicator.
  if (indicator) {
    df$pre_obs[kept] <- 0
    df <- .add_missing_indicator(df, kept)
  }

  # The model as given, which the result returns as `model`. With a pretest
  # or a numeric covariate the inference comes from the model refitted with
  # the covariates standardized and the pretest scaled, which is accurate
  # however far a covariate lies from zero, and whatever the scale of a
  # covariate or the pretest (issue #137; .covariate_scaling()). That fit
  # gives the warnings, and this one is fitted silently: far from zero, a
  # covariate can make the fit as given warn, for instance that theta did
  # not converge, where the same model standardized does not. The warnings
  # of the fit that gives them are held back until the checks below have
  # passed, so that a fit that stops at one of them gives the error without
  # them (issue #154); the warnings about the data given, above, come
  # before any fit.
  standardize <- .standardizes(df, names(covariates))
  held <- .record_warnings(.fit_model(fml, df, family, negbin, quiet = standardize))
  fit <- held$value
  in_model <- rep(TRUE, nrow(df))
  if (!is.null(fit$na.action)) in_model[fit$na.action] <- FALSE
  fit_given <- fit
  scaling <- .covariate_scaling(df, names(covariates), in_model, if (indicator) kept)
  if (standardize) {
    held <- .record_warnings(.fit_model(fml, scaling$data, family, negbin))
    fit <- held$value
  }
  if (negbin) family <- stats::family(fit)

  # An empty group, or a term collinear with the others, leaves a
  # coefficient inestimable, in the model as given or standardized: stop as
  # the several-treatment path does. The groups are named by the conditions
  # when `control` named them. With `pretest_center = "observed"` the center
  # exists even when a pretested group has no posttest, so the model's own
  # check is needed. The standardized model is checked as well, for terms
  # collinear but for the rounding error of the values given, which glm()
  # can take for distinct ones far from zero (.collinear_positions()).
  arms <- if (is.null(conditions$control)) {
    c("treatment", "control")
  } else {
    c(conditions$treatments, conditions$control)
  }
  group_counts <- table(
    factor(df$treat[in_model], levels = c(1L, 0L), labels = arms),
    factor(df$pretested[in_model], levels = c(1L, 0L))
  )
  # Under the indicator, a pretested group whose participants in the model
  # all lack a pretest stops first, naming the groups that "drop" would
  # leave empty, rather than the term that the indicator makes collinear
  # (.stop_no_pretest(), issue #142).
  if (indicator) {
    .stop_no_pretest(group_counts, table(
      factor(df$treat[in_model & !kept], levels = c(1L, 0L), labels = arms),
      factor(df$pretested[in_model & !kept], levels = c(1L, 0L))
    ))
  }
  .stop_inestimable(fit_given, .group_names(group_counts, group_counts == 0))
  .stop_inestimable(fit, .group_names(group_counts, group_counts == 0),
                    noise = .representation_error(fit, fit_given, scaling, pretest_mean),
                    covariates = .formula_names(names(covariates)))

  # A group with one participant is fitted exactly: its hat value is 1, and
  # HC3 divides the squared residual by (1 - h)^2, so its standard errors
  # are undefined. Stop as the several-treatment path does, with an error
  # of class `solomonR_hc3_singleton_error` (issue #173).
  if (robust == "HC3" && any(group_counts == 1)) {
    .stop_hc3_singleton(.group_names(group_counts, group_counts == 1))
  }

  # With a pretest, the unadjusted comparator (issue #143): the model
  # without the pretest and the indicator of a missing pretest, on the
  # participants this fit analyzed, through the same path. Its warnings are
  # held with the fit's, and each is given once (.merge_warnings()).
  cmp <- NULL
  if (!is.null(y_pre)) {
    cmp <- .sensitization_comparator(
      stats::as.formula(paste("y ~", paste(setdiff(rhs, c("pre_obs", .missing_pretest_column)),
                                           collapse = " + "))),
      scaling$data, in_model, family, negbin, robust, cluster, .numeric_covariates(scaling)
    )
    .stop_comparator_failed(cmp, sensitization_contrast)
  }

  # `held` refers to the model fit a second time; it is removed once its
  # warnings are given, so that serialize() does not save that fit twice
  # with the frame that the returned model's formula keeps.
  .signal_warnings(.merge_warnings(held$warnings, cmp$warnings))
  rm(held)
  if (!is.null(y_pre) && !stats::family(fit)$link %in% c("identity", "log")) {
    .warn_noncollapsible(stats::family(fit)$link)
  }

  # When every participant the indicator marks has the same outcome, at a
  # bound of the family's mean, the indicator's coefficient has no finite
  # estimate (issue #142; .fit_separation()): the pretest effects, which
  # weight it, are then infinite on the model's scale, with no standard
  # error under any covariance. The same holds when only those share it who
  # have no covariate level that only kept participants have; `separated_by`
  # is the number who share it.
  separation <- 0L
  separated_by <- sum(kept)
  if (indicator) {
    by_indicator <- .fit_separation(fit, kept[in_model])
    if (!by_indicator$finite) .stop_infinite_indicator(sum(kept[in_model]), stats::family(fit))
    separation <- by_indicator$direction
    separated_by <- sum(by_indicator$rows)
    if (separation != 0L) {
      .warn_indicator_separation(sum(kept), separation, stats::family(fit), robust,
                                 n = separated_by)
    }
  }

  # Robust VCOV. With a numeric covariate, the HC3 and CR2 covariances
  # are computed from the standardized model's QR decomposition, which
  # stays accurate when covariates are nearly collinear (.hc3_vcov(),
  # .cr2_basis()); without one, by sandwich and clubSandwich, as before.
  # Under HC3, a participant whose leverage is 1 leaves the HC3 standard
  # error of each estimate that depends on that participant undefined; the
  # covariance then comes from the QR decomposition, those estimates are
  # reported with NA, and a classed warning names the participants (issue
  # #173; .hc3_influence()). `hc3` describes them, and is NULL otherwise.
  fit_cr <- fit
  n_clusters <- NULL
  cr2_basis <- NULL
  hc3 <- NULL
  numeric_covariates <- .numeric_covariates(scaling)
  if (robust == "HC3") {
    hc3 <- .hc3_leverage(fit, in_model)
    vcovM <- if (numeric_covariates || !is.null(hc3)) {
      .hc3_vcov(fit)
    } else {
      sandwich::vcovHC(fit, type = "HC3")
    }
    # A single participant kept without a pretest is fitted exactly by the
    # indicator, at leverage 1; the warning names that cause (issue #142).
    # With several kept, the indicator alone fits none of them exactly, so a
    # kept participant at leverage 1 has another cause, such as a factor
    # level held alone, which is named (with exactly two kept, that cause
    # also leaves the indicator to fit the other one exactly); the pretest
    # is not a cause when every such participant lacks one. Under
    # separation the warning above has said so already.
    if (!is.null(hc3) && !(separation != 0L && all(kept[hc3$rows]))) {
      .warn_hc3_leverage(hc3$rows, pretest = !is.null(y_pre) && !all(kept[hc3$rows]),
                         covariates = !is.null(covariates),
                         indicator = indicator && sum(kept) == 1L && any(kept[hc3$rows]),
                         unadjusted = if (unadjusted && is.null(cmp$hc3)) "Pretest x Treatment")
    }
  } else if (robust == "CR2") {
    if (is.null(cluster)) stop("CR2 requested but 'cluster' is NULL.", call. = FALSE)

    # Align the clustering variable with the rows retained by the model.
    used <- rep(TRUE, nrow(df))
    if (!is.null(fit$na.action)) {
      used[fit$na.action] <- FALSE
    }
    cluster_fit <- cluster[used]
    # A missing or empty cluster ID of a participant in the model stops,
    # with an error of class `solomonR_cluster_error` (issue #183).
    .check_cluster_ids(cluster_fit)
    # The clusters the CR2 covariance is computed from; `cluster` keeps one
    # value per input row.
    n_clusters <- length(unique(cluster_fit))
    single <- .cluster_structure(df$treat[used], df$pretested[used], cluster_fit)$single_cluster
    if (length(single)) {
      .stop_confounded_clusters(single)
    }

    # clubSandwich cannot use the NA-padded residuals of an na.exclude fit,
    # so CR2 quantities come from a complete-case refit of the same rows
    # (identical coefficients), with the covariates standardized as `fit`.
    fit_cr <- stats::glm(fml, data = scaling$data[used, , drop = FALSE], family = family)
    if (numeric_covariates) cr2_basis <- .cr2_basis(fit_cr, cluster_fit)
    vcovM <- if (is.null(cr2_basis)) {
      clubSandwich::vcovCR(fit_cr, cluster = cluster_fit, type = "CR2")
    } else {
      .cr2_standardized_vcov(cr2_basis, names(stats::coef(fit_cr)))
    }
  } else {
    vcovM <- .model_vcov(fit)
  }

  # The sampling variance of the mean pretest at which the pretest effects
  # are evaluated, and its covariance with the coefficients (issue #104).
  # For the "observed" center the variance is taken over every pretested
  # participant with a pretest, and the covariance over those of them in the
  # model (issue #135). The other center's terms are computed too when the
  # two centers differ, for `pretest_sensitivity`. They are in the units of
  # the scaled pretest of `fit` (`scaling$data`), as are its coefficients.
  center <- NULL
  center_other <- NULL
  center_note <- NULL
  parts <- NULL
  differ <- FALSE
  # With the indicator (issue #142), a pretest effect also depends on the
  # indicator's mean, and the center moves only the participants with a
  # pretest; .indicator_terms() gives the terms of both means.
  kept_terms <- NULL
  if (!is.null(y_pre)) {
    rows <- rep(TRUE, nrow(df))
    if (!is.null(fit$na.action)) rows[fit$na.action] <- FALSE
    both <- if (indicator) {
      kept_terms <- .indicator_terms(scaling$data, y_pre, kept, rows,
                                     if (robust == "CR2") fit_cr else fit, robust, cluster,
                                     if (robust == "CR2") cluster_fit, pretest_center, centers,
                                     .pretest_scale(scaling))
    } else {
      .center_terms_both(scaling$data, y_pre, rows, if (robust == "CR2") fit_cr else fit,
                         robust, cluster, if (robust == "CR2") cluster_fit, pretest_center)
    }
    center <- both$center
    center_other <- both$other
    center_note <- both$note
    parts <- both$parts
    differ <- both$differ
  }

  # --- reference distribution ---
  # CR2 tests use Satterthwaite degrees of freedom. Otherwise, as in
  # summary.glm(), tests use t with residual df when the dispersion is
  # estimated (e.g., Gaussian models) and the normal distribution when it is
  # fixed (binomial, Poisson).
  dispersion_fixed <- .fixed_dispersion(stats::family(fit))
  df_model <- if (dispersion_fixed) Inf else stats::df.residual(fit)

  # --- tidy coefficients with chosen vcov, for the covariates as given ---
  coefficients <- .coefficient_table(fit, fit_cr, vcovM, scaling, robust, df_model, conf_level,
                                     cr2_basis, hc3)
  if (separation != 0L) coefficients <- .separated_coefficients(coefficients, separation)

  # --- linear contrasts (one row each) ---
  cf <- stats::coef(fit)
  cn <- names(cf)
  Z <- function() { v <- numeric(length(cn)); names(v) <- cn; v }

  # The pretest effects also carry the variance of the mean pretest at which
  # they are evaluated (.center_adjusted()); `added` is that part, which the
  # Wald R-squared uses too. `terms` is that mean's .center_terms(): the
  # center used, or the other center for `pretest_sensitivity`. A contrast
  # that depends on a participant at leverage 1 has no HC3 standard error:
  # its variance is NA, and so are its test, interval, and Wald R-squared
  # (issue #173).
  # With the indicator (issue #142), the contrast of a pretest effect holds
  # the indicator's mean on the indicator's coefficient, and its variance
  # gains the terms of both means (.indicator_adjusted()). Under separation
  # it is plus or minus infinity, with no standard error.
  lin_contrast <- function(L, terms = center) {
    Lm <- matrix(L, nrow = 1)
    est <- as.numeric(Lm %*% cf)
    dfc <- if (robust == "CR2") .cr2_df(Lm, fit_cr, vcovM, cr2_basis) else df_model
    adj <- if (indicator) {
      .indicator_adjusted(L, vcovM, terms, robust, dfc)
    } else {
      .center_adjusted(L, cf, vcovM, terms, robust, dfc)
    }
    if (.hc3_undefined(hc3, L)) adj[c("variance", "added")] <- list(NA_real_, NA_real_)
    if (separation != 0L && L[[.missing_pretest_column]] != 0) {
      est <- sign(L[[.missing_pretest_column]]) * separation * Inf
      adj[c("variance", "added")] <- list(NA_real_, NA_real_)
    }
    se  <- sqrt(adj$variance)
    dfc <- adj$df
    z   <- est / se
    p   <- 2 * stats::pt(-abs(z), df = dfc)
    ci  <- .wald_ci(est, se, dfc, conf_level)
    c(estimate = est, std.error = se, statistic = z, p.value = p, df = dfc,
      conf.low = unname(ci[, "conf.low"]), conf.high = unname(ci[, "conf.high"]),
      added = adj$added)
  }

  # Equal-weighted average treatment effect across pretest conditions:
  # beta_treat + 0.5 * beta_treat:pretested
  L_ate <- Z()
  L_ate["treat"] <- 1
  if ("treat:pretested" %in% cn) {
    L_ate["treat:pretested"] <- 0.5
  }

  # Pretest x Treatment interaction:
  # difference between the treatment effect in pretested versus
  # unpretested participants
  L_int <- Z()
  if ("treat:pretested" %in% cn) {
    L_int["treat:pretested"] <- 1
  }

  # Treatment effect among pretested participants:
  # beta_treat + beta_treat:pretested
  L_pre <- Z()
  L_pre["treat"] <- 1
  if ("treat:pretested" %in% cn) {
    L_pre["treat:pretested"] <- 1
  }

  # Treatment effect among unpretested participants:
  # beta_treat
  L_un <- Z()
  L_un["treat"] <- 1

  # The pretest (testing) effects, pretested minus unpretested participants
  # with the centered pretest at zero, that is, at the pretested
  # participants' mean pretest (issue #104):
  # among controls, beta_pretested; among treated participants,
  # beta_pretested + beta_treat:pretested; and their equal-weighted average.
  L_pc <- Z()
  L_pc["pretested"] <- 1
  L_pt <- L_pc
  L_pm <- L_pc
  if ("treat:pretested" %in% cn) {
    L_pt["treat:pretested"] <- 1
    L_pm["treat:pretested"] <- 0.5
  }

  Ls <- stats::setNames(
    list(L_ate, L_int, L_pre, L_un, L_pc, L_pt, L_pm),
    c(.solomon_contrast_order, .solomon_pretest_order)
  )

  # With the indicator (issue #142), each pretest effect is evaluated at the
  # indicator's mean among the pretested participants in the model, which
  # standardizes it over them: its contrast gains that mean times the
  # indicator's coefficient. `L_design` keeps the contrasts over the
  # treatment and pretest terms, which the other handling's model shares.
  L_design <- Ls[.solomon_pretest_order]
  if (indicator) {
    Ls[.solomon_pretest_order] <- lapply(L_design, function(L) {
      L[[.missing_pretest_column]] <- L[["pretested"]] * kept_terms$m
      L
    })
  }

  # Wald-based partial R^2 for each contrast (intervals only for
  # conventional covariance)
  conventional <- robust == "none"
  effects <- do.call(rbind, lapply(names(Ls), function(label) {
    est <- lin_contrast(Ls[[label]])
    r2 <- contrast_r2_ci(fit, Ls[[label]], vcovM, conf_level, conventional,
                         added_variance = est[["added"]])
    data.frame(
      contrast = label,
      estimate = unname(est["estimate"]),
      std.error = unname(est["std.error"]),
      statistic = unname(est["statistic"]),
      df = unname(est["df"]),
      p.value = unname(est["p.value"]),
      conf.low = unname(est["conf.low"]),
      conf.high = unname(est["conf.high"]),
      r2 = r2$r2,
      r2_lo = r2$r2_lo,
      r2_hi = r2$r2_hi,
      stringsAsFactors = FALSE
    )
  }))
  effects <- .effects_table(effects)

  # The adjusted and unadjusted Pretest x Treatment (issue #143). With
  # `sensitization_contrast = "unadjusted"`, the comparator's fills the row
  # of `effects`, with its Wald R-squared.
  adjusted_rows <- NULL
  unadjusted_rows <- NULL
  L_cmp <- NULL
  if (!is.null(y_pre)) {
    L_cmp <- list(L_int[.comparator_terms(cn)])
    at_int <- match("Pretest x Treatment", effects$contrast)
    adjusted_rows <- effects[at_int, .solomon_effect_columns, drop = FALSE]
    unadjusted_rows <- .comparator_rows(cmp, L_cmp, "Pretest x Treatment", robust, conf_level)
    if (sensitization_contrast == "unadjusted") {
      effects[at_int, ] <- .unadjusted_effect_row(effects[at_int, ], cmp, L_cmp[[1]], robust,
                                                  conf_level)
    }
  }

  if (robust == "CR2") {
    small_df <- .below_4_df(effects$df)
    if (any(small_df)) {
      .warn_cr2_small_df(effects$contrast[small_df], effects$df[small_df])
    }
  }

  # The pretest effects at both centers (issue #135). The other center's are
  # computed without a refit (.other_center_rows()), with the stacked
  # variance of the other mean. This is exact, because the fitted values,
  # the HC3, CR2, and model-based covariances, and the Satterthwaite degrees
  # of freedom of a linear function of the estimates do not depend on where
  # the pretest is centered. When the two centers are the same number, the
  # rows are copied. The shift between the centers is in the units of the
  # scaled pretest, and the slope in those of the pretest as given.
  sensitivity <- NULL
  if (!is.null(y_pre)) {
    used_rows <- effects[effects$contrast %in% .solomon_pretest_order,
                         .solomon_effect_columns, drop = FALSE]
    other_rows <- NULL
    # With the indicator (issue #142), moving the center moves only the
    # participants with a pretest, so a pretest effect moves by the slope
    # times their share, `gap`, for each unit the center moves.
    gap <- if (indicator) kept_terms$p else 1
    if (differ) {
      shift <- (centers[[.other_center(pretest_center)]] - pretest_mean) / .pretest_scale(scaling)
      if (indicator) shift <- shift * gap
      other_rows <- .other_center_rows(
        Ls[.solomon_pretest_order], .solomon_pretest_order, shift,
        function(L) lin_contrast(L, center_other), no_se = !is.null(center_note)
      )
    }
    identity <- identical(stats::family(fit)$link, "identity")
    slope <- cf[["pre_obs"]] / .pretest_scale(scaling)
    sensitivity <- .pretest_sensitivity(
      used_rows, other_rows, pretest_center, character(), parts, centers, slope, identity,
      .pretest_attrition(ifelse(df$treat == 1L, arms[1], arms[2]), rev(arms), df$pretested,
                         df$y, rows, if (indicator) slope * gap else slope, centers, identity),
      note = center_note
    )
    if (separation != 0L) sensitivity <- .separated_sensitivity(sensitivity, slope * gap, centers)
  }

  # The pretested participants without a pretest (issue #142): how many
  # there are, the pretest effects with them kept and dropped, and the arm
  # check. The other handling's estimates come from a fit of its model, of
  # which only the coefficients are used.
  missing <- .missing_pretest_elements(missing_pretest)
  if (!is.null(y_pre)) {
    used_estimates <- effects$estimate[match(.solomon_pretest_order, effects$contrast)]
    other_estimates <- NULL
    direction <- separation
    if (any(kept)) {
      other <- .other_handling_estimates(fml_other, scaling$data, family, negbin, kept,
                                         if (indicator) "drop" else "indicator", L_design)
      other_estimates <- other$estimates
      if (!indicator) {
        direction <- other$direction
        separated_by <- other$n
      }
    }
    missing <- .missing_pretest_elements(
      missing_pretest, kept, (in_model & df$pretested %in% 1L) | kept,
      ifelse(df$treat == 1L, arms[1], arms[2]), rev(arms), df$y, y_pre,
      data.frame(contrast = .solomon_pretest_order, stringsAsFactors = FALSE),
      kept_estimates = if (indicator) used_estimates else other_estimates,
      dropped_estimates = if (indicator) other_estimates else used_estimates,
      direction = direction, separated_by = separated_by
    )
  }

  # Pretest x Treatment adjusted and unadjusted for the pretest, and, for
  # the linear model, their gap, its split, and the bias I it implies
  # (issue #143; .sensitization_check()). The comparator's pretest effects
  # are the raw comparison whose difference is the unadjusted contrast.
  sensitization_check <- NULL
  if (!is.null(y_pre)) {
    weights <- matrix(c(-1, 1), nrow = 1,
                      dimnames = list(paste(arms[1], "vs", arms[2]), rev(arms)))
    sensitization_check <- .sensitization_check(
      sensitization_contrast, adjusted_rows, unadjusted_rows, weights, rev(arms),
      ifelse(df$treat == 1L, arms[1], arms[2]), df, in_model, kept, indicator, y_pre, fit,
      vcovM, hc3, scaling, cmp, L_cmp, pretest_mean, robust, conf_level, names(covariates),
      .comparator_rows(cmp, lapply(L_design, function(L) L[.comparator_terms(cn)]),
                       .solomon_pretest_order, robust, conf_level)
    )
  }
  # The comparator holds a model fit and its warnings, which the frame that
  # the returned model's formula keeps would otherwise save with the fit.
  rm(cmp)

  # The dispersion and theta do not depend on the parameterization; they
  # come from the fit the inference came from.
  dispersion <- if (.fixed_dispersion(stats::family(fit))) {
    sum(stats::residuals(fit, type = "pearson")^2, na.rm = TRUE) / stats::df.residual(fit)
  } else {
    NA_real_
  }

  out <- list(
    model = fit_given,
    coefficients = coefficients$table,
    effects = effects,
    dispersion = dispersion,
    theta = if (negbin) c(theta = fit$theta, std.error = fit$SE.theta, alpha = 1 / fit$theta),
    vcov = coefficients$vcov,
    covariate_scaling = .covariate_scaling_element(scaling, fit, .hc3_mark(vcovM, hc3)),
    data = df,
    pretest_mean = pretest_mean,
    pretest_center = pretest_center,
    pretest_mean_analyzed = centers[["analyzed"]],
    pretest_mean_observed = centers[["observed"]],
    pretest_n = parts$n,
    pretest_sensitivity = sensitivity,
    missing_pretest = missing$missing_pretest,
    n_missing_pretest = missing$n_missing_pretest,
    missing_pretest_share = missing$missing_pretest_share,
    missing_pretest_sensitivity = missing$missing_pretest_sensitivity,
    missing_pretest_arm_check = missing$missing_pretest_arm_check,
    n_missing_assignment = missing_assignment,
    n_missing_covariate = missing_covariate$by_group,
    missing_covariates = missing_covariate$by_covariate,
    missing_pretest_covariate_rows = if (!is.null(lacks_both)) which(lacks_both),
    n_missing_exposure = missing_exposure$n_missing_exposure,
    missing_exposure_also = missing_exposure$missing_exposure_also,
    missing_pretest_exposure_rows = missing_exposure$missing_pretest_exposure_rows,
    missing_pretest_exposure_covariate = missing_exposure$missing_pretest_exposure_covariate,
    # `treat` in `data` is 0/1; the figures of the data read the names
    # (issue #198).
    condition_names = if (!is.null(conditions$control)) {
      c(conditions$control, conditions$treatments)
    },
    robust = robust,
    hc3_leverage = if (robust == "HC3") if (is.null(hc3)) integer() else hc3$rows,
    family = family,
    cluster = cluster,
    n_clusters = n_clusters,
    conf_level = conf_level,
    call = match.call()
  )
  if (!is.null(sensitization_check)) out$sensitization_check <- sensitization_check

  class(out) <- "solomon_glm"

  out
}

#' Permutation test for a Solomon contrast
#'
#' `r lifecycle::badge("stable")`
#' Performs a randomization-based test by permuting treatment assignment
#' within pretest strata. This preserves the Solomon four-group design while
#' generating the null distribution for a selected treatment contrast.
#' Participants are permuted in unclustered designs and whole clusters in
#' clustered ones.
#'
#' @details
#' **Supported models.** `perm_solomon()` supports the four models the package
#' documents and validates: the Gaussian (identity link), binomial (logit
#' link), and Poisson (log link) models, and `family = "negative_binomial"`
#' (`MASS::glm.nb()`; Venables & Ripley, 2002). Any other family or link stops
#' with an error of class `solomonR_perm_family_error`, at the participant and
#' the cluster level; the review of issue #132 found p-values too small with
#' other links (issue #134). A quasi-binomial or quasi-Poisson model gives the
#' coefficients and HC3 standard errors of its parent family, so refit it with
#' `binomial()` or `poisson()`; refit a `MASS::negative.binomial(theta)` model
#' with `family = "negative_binomial"`. Every error of `perm_solomon()` named
#' below also has the class `solomonR_perm_error`.
#'
#' **Unclustered designs.** Treatment labels of participants are permuted
#' within pretest strata, among the participants in the model, and the model
#' is refitted for each permutation. A participant outside the model (a
#' missing posttest, covariate, or treatment) enters no refit and is not
#' permuted, so each pretest condition of the model keeps its numbers of
#' treated and control participants, as randomized. The default statistic is
#' the HC3-studentized contrast (MacKinnon & White, 1985). The permutation
#' p-value is a valid test of the sharp null hypothesis that treatment has no
#' effect for any participant; the `+1` correction keeps the Monte Carlo
#' p-value from being zero (Phipson & Smyth, 2010). That result is for the
#' count of permuted statistics at least as extreme as the observed one, so a
#' permutation whose statistic equals the observed one is counted.
#' Studentizing the statistic makes permutation tests asymptotically robust
#' when only an average effect is hypothesized to be zero (DiCiccio & Romano,
#' 2017; Wu & Ding, 2021); for the Pretest x Treatment contrast that
#' robustness should be regarded as approximate.
#'
#' **Ties.** A permutation ties with the observed one when it repeats the
#' observed assignment or swaps arms of equal size, and often when scores are
#' tied, as with binary outcomes, counts, and ratings. Ties are found by
#' structure first. Permutations that give each arm the same participants as
#' the model sees them (the same outcome, covariates, and exposure) form one
#' class, whose statistic is computed once; a permutation that swaps the arms
#' of a pretest condition gets the statistic of its swap with the sign
#' reversed, and a class that is its own swap gets exactly 0. Each refit is
#' taken to the exact maximum-likelihood estimate by Newton's method, with the
#' HC3 variance computed from the weights at that estimate, as the sandwich
#' package computes it for a generalized linear model (Zeileis, 2006). The
#' outcome of a Gaussian fit and any matrix covariate are moved by one of
#' their own values before the refits, a subtraction that is exact for values
#' within a factor of two of it (Higham, 2002, Theorem 2.5); numeric
#' covariates and the pretest are standardized as for the fit's inference. So
#' scores and covariates far from zero give the same p-value.
#'
#' Statistics that structure does not tie, but that are equal in exact
#' arithmetic, are counted as ties within a window measured on each call: 100
#' times the largest rounding error of the observed statistic and of the
#' distinct permuted statistics within a relative 1e-6 of it, each measured as
#' the change when its model is refitted with the rows in reverse order. The
#' window is relative to the larger of the observed statistic and a unit, and
#' is never below 2^-40. The unit is 1 for the studentized statistic; for the
#' difference statistic it is the largest permuted difference, but at least
#' the outcome's standard deviation for a Gaussian fit and 1 for the logit and
#' log links. The result records the window as `tie_tolerance` and the unit's
#' floor as `tie_scale`. A classed warning (`solomonR_perm_margin_warning`)
#' says when the count rests on a numerical margin: a distinct permuted
#' statistic below the window but within 100 windows of it, a window wider
#' than a relative 1e-7, or a permutation classified close to one of the
#' thresholds given under "Limits".
#'
#' **Degenerate permutations.** Each permutation, the observed labels
#' included, is classified in this order:
#'
#' - With the studentized statistic, a participant at leverage 1 whose HC3
#'   term enters the contrast's variance (an arm of one participant, or a
#'   covariate value that no one else in the cell shares) leaves the HC3
#'   standard error undefined, so the test stops with
#'   `solomonR_perm_leverage_error`, which names the permutation; use
#'   `statistic = "difference"`. An arm of one has one participant under every
#'   permutation, so the test then stops at the observed labels.
#' - A permutation under which a covariate collinear with the cells leaves the
#'   contrast not estimable is left out, even when it empties an arm, and so
#'   is one whose model cannot be refitted; `n_left_out` counts both. A
#'   collinear permutation under which the contrast stays estimable is kept,
#'   with the aliased coefficient set to 0. When the observed contrast is not
#'   estimable, or every permutation is left out, the test stops with
#'   `solomonR_perm_estimable_error`.
#' - An emptied arm (no events, or only events, in a cell the contrast uses,
#'   so that the estimate does not exist; Albert & Anderson, 1984),
#'   separation by a covariate, and constant arms (an HC3 variance of 0 with a
#'   contrast that is not 0) give an infinite statistic, counted as at least as
#'   extreme as any other, for both statistics. So do two emptied arms whose
#'   infinite parts have opposite signs. An infinite observed statistic gives
#'   the share of permutations whose statistic is also infinite.
#' - A contrast of exactly 0 with no spread counts as 0.
#' - A degenerate cell that the contrast does not use takes the value of the
#'   limiting model (Geyer, 2009).
#'
#' A classed warning (`solomonR_perm_infinite_warning`) says when half or
#' more of the permutations used have an infinite statistic, since p cannot
#' then fall below (k + 1) / (m + 1), and another
#' (`solomonR_perm_convergence_warning`) when a refit failed or did not
#' converge.
#'
#' **No variation.** When the outcome, and any exposure, takes one value
#' among the participants in the model in a pretest condition that the
#' contrast uses, the test stops with `solomonR_perm_no_variation_error` if
#' the contrast is 0 or undefined under every permutation: when the contrast
#' is on that condition alone, or the outcome is at its bound (no events, or
#' only events). Otherwise the contrast still varies, through the other
#' condition, a covariate the conditions share, or the exposure, and the test
#' gives its p-value with a classed warning
#' (`solomonR_perm_no_variation_warning`) that names the condition.
#'
#' **The difference statistic.** `statistic = "difference"` tests only the
#' sharp null hypothesis. A permutation test of a difference in means is
#' exact when the two arms' outcomes have the same distribution, but when
#' only the average effect is zero it keeps its level, even asymptotically,
#' only if the arms are equal in size or in variance (Romano, 1990). In a
#' check for issue #113 (1,000 replications of 199 permutations; the average
#' treatment effect; 8 treated and 24 control participants in each pretest
#' condition; a treated standard deviation twice the control one; no
#' effect), the Type I error at .05 was 0.144 (Monte Carlo standard error
#' 0.011) for the difference statistic and 0.064 (0.008) for the studentized
#' statistic. A classed warning (`solomonR_unbalanced_arms_warning`) is
#' therefore given when the difference statistic is chosen and treated and
#' control participants differ in number in a pretest condition that the
#' contrast uses. The studentized default is recommended.
#'
#' **Clustered designs.** Randomization inference must permute the unit that
#' was randomized, so for fits with a `cluster` variable the treatment labels
#' of whole clusters are permuted. Two assignment mechanisms are supported:
#' - whole clusters assigned to the four Solomon conditions, as in Kvalem et
#'   al. (1996), where treatment labels are permuted among clusters within
#'   each pretest condition; and
#' - treatment assigned to clusters and pretesting to participants within
#'   clusters, where treatment labels are permuted among all clusters and
#'   every cluster must contain pretested and unpretested participants.
#'
#' Designs that assign treatment to participants within clusters are refused,
#' and stratified or restricted randomization of clusters is not supported.
#' A cluster ID that is missing (`NA`), empty (`""`), or only white space
#' for a participant in the model is refused with an error of class
#' `solomonR_cluster_error`. The CR2 fits of [fit_solomon_glm()] refuse such
#' an ID too, but a fit with a `cluster` and another covariance can hold
#' one, as can a fit made by an earlier version of solomonR.
#'
#' The statistic is built from cluster-level summaries (Gail et al., 1996;
#' Hayes & Moulton, 2017, ch. 10). A Stage 1 model with every term of the fit
#' except treatment (the pretest indicator, the pretest score, covariates and
#' any exposure offset) gives each cluster a covariate-adjusted difference
#' residual: observed minus expected, divided by the number of participants
#' or, for counts, by the total exposure (Hayes & Moulton, 2017, pp.
#' 221--224, following Bennett et al., 2002). Because Stage 1 ignores
#' treatment, the test remains exact under the sharp null hypothesis. When
#' pretesting is assigned within clusters, each cluster has a pretested and
#' an unpretested residual, and each contrast compares treated and control
#' clusters on one combination of the two.
#'
#' The contrast is estimated from unweighted means of the cluster residuals,
#' so each cluster counts once (Hayes & Moulton, 2017, pp. 202--205). It
#' therefore estimates the average effect across clusters, which can differ
#' from the participant-weighted contrast of [fit_solomon_glm()] when cluster
#' sizes vary and effects depend on cluster size. The studentized statistic
#' divides the contrast by its separate-variances standard error (Hayes &
#' Moulton, 2017, p. 212), which is the studentization Wu and Ding (2021)
#' use for weak null hypotheses, applied here with clusters as the units.
#' Gail et al. (1996, p. 1079) showed that the unstudentized difference can
#' exceed the nominal level under the weak null hypothesis when the arms have
#' unequal numbers of clusters and unequal variances.
#'
#' Stage 1 is fitted to the covariates and pretest standardized as for the
#' fit's inference, so covariates far from zero give the same p-value.
#' Statistics that differ by less than a relative 1e-10 are counted as ties,
#' relative to the larger of the observed statistic and, for the difference
#' statistic, the largest permuted difference (1 for the studentized one); the
#' result records `tie_tolerance = 1e-10` and `tie_scale = 0`. Arms whose
#' variance is at most 1e-10 times the variance the contrast would have if
#' each arm's scores varied as their stratum's do are constant: the
#' studentized statistic is then infinite, counted as at least as extreme, or
#' 0 when the contrast is within 1e-8 of 0 on that scale, and an infinite
#' observed statistic gives the share of allocations whose statistic is also
#' infinite. When the cluster scores do not vary in any stratum the contrast
#' uses, the test stops with `solomonR_perm_no_variation_error`; when they do
#' not vary in one of two, it gives the p-value with
#' `solomonR_perm_no_variation_warning`. A negative binomial fit with HC3
#' standard errors is permuted at the cluster level too, with Stage 1 at the
#' fit's theta; the simulation below does not cover it.
#'
#' When the number of possible allocations is at most `reps`, all of them are
#' enumerated and the p-value is exact; the smallest attainable p-value is
#' then reported. Hayes and Moulton (2017, p. 239) note that at least four
#' clusters per arm are needed for a two-sided p below .05.
#'
#' **Simulation evidence.** In the package's pre-registered simulation study
#' (issue #19; 96 scenarios, 2,000 replications each):
#' - Under the sharp null hypothesis, both statistics had Type I errors of at
#'   most 0.063, consistent with the exactness of randomization tests. With
#'   four clusters per arm, few allocations exist and the test is
#'   conservative: the attainable level at .05 is 2/70, about 0.03.
#' - When treatment made treated clusters four times as variable as control
#'   clusters, so that only the average effect was zero, the studentized
#'   statistic's Type I error reached 0.065 with equal numbers of treated and
#'   control clusters, 0.0685 with 15 treated and 47 control clusters per
#'   pretest condition, and 0.0805 with 4 and 8. The difference statistic
#'   reached 0.158 with 15 and 47, as Gail et al. (1996) found for unbalanced
#'   designs. A classed warning (`solomonR_unbalanced_clusters_warning`) is
#'   therefore given, for either statistic, whenever treated and control
#'   clusters differ in number. It also has the class
#'   `solomonR_unbalanced_arms_warning` of the participant-level warning, so
#'   one handler can catch both.
#' - The CR2 tests of [fit_solomon_glm()] reached 0.068 with four clusters per
#'   arm even under the sharp null, where this test is exact, so the
#'   permutation test is preferred for designs with few clusters.
#'
#' **Limits.** The counts are checked exactly against a reference set of
#' p-values fixed before these rules were chosen (issue #134). What remains:
#'
#' - The classification rests on thresholds, not certificates: leverage 1 at
#'   a hat value above 1 - 1e-8; a contrast not estimable when its component
#'   in the null space of the design exceeds 1e-7 (the tolerance of the
#'   pivoted QR decomposition); a zero HC3 variance at 1e-20 of the
#'   model-based variance of the contrast (times the outcome's variance for a
#'   Gaussian fit), and a zero contrast at 1e-10 of its square root; and
#'   separation when the linear predictor of a row still moves by more than
#'   1e-3 per Newton step toward its bound. Only emptied arms are decided
#'   exactly, from counts. The margin warning marks a decision near its
#'   threshold, on the side the decision went to: a null-space component in
#'   (1e-7, 1e-4], a leverage in (1 - 1e-5, 1 - 1e-8], a contrast in (1e-10,
#'   1e-7] of its scale when the variance is 0, a variance in (1e-20, 1e-14]
#'   of its scale, a Newton step in (1e-6, 1e-3], and a row set aside while
#'   moving by less than 0.1 per step. It makes such a decision visible; it
#'   does not make it right.
#' - The tie window is a margin rule: the rounding error it rests on is an
#'   estimate, not a bound. An ill-conditioned design widens it, and the
#'   margin warning then says so. Two classes that are equal only in mirrored
#'   data (factor levels exchanged and a binary outcome recoded) are tied only
#'   within the window.
#' - With the studentized statistic, leverage 1 that a covariate creates can
#'   arise under some permutations and not others, so whether the test stops
#'   can depend on the seed.
#' - The negative binomial's theta is fixed at the fit's estimate in every
#'   refit (for Pretest x Treatment with `sensitization_contrast =
#'   "unadjusted"`, at that of the model without the pretest). When the fit warned that theta did not converge
#'   (`solomonR_theta_boundary_warning`), the test proceeds at that
#'   estimate; no reference p-value covers that case, at either level.
#' - The reference set has gaps, listed on issue #134. It does not include
#'   missing treatment values; three of the issue's own data sets (the
#'   package's tests check two of them); a Poisson first stage far from
#'   zero in the clustered test; a search for mirrored data; observed
#'   statistics chosen to be exactly 0 or in the most extreme class (such
#'   statistics occur in it, but were not targeted); or a negative binomial
#'   near-tie whose gap exceeds the rounding error of solomonR 0.8.2's
#'   statistic. Three of its own steps rest on tolerances rather than
#'   proofs: ordering the classes whose statistics it computed in doubles,
#'   placing exact zeros below the observed statistic, and taking a Poisson
#'   or negative binomial fit as exact only when its residuals are below
#'   1e-6.
#' - solomonR 0.8.2 and earlier permuted the labels of participants outside
#'   the model, so for data with missing values the p-values, and the
#'   permutations a seed draws, differ from those releases.
#'
#' @param fit An object returned by \code{fit_solomon_glm()}. Designs with
#'   several treatments are not supported; see [fit_solomon_glm()].
#' @param contrast Character string identifying the contrast to test. One of
#'   \code{"ATE (avg over pretest)"}, \code{"Pretest x Treatment"},
#'   \code{"Treatment | pretested"}, or
#'   \code{"Treatment | unpretested"}. The pretest effects of the fit are not
#'   tested: permuting treatment labels says nothing about them, and with a
#'   pretest covariate the pretest labels cannot be permuted. For a binary
#'   fit with a pretest covariate on a noncollapsible link such as the logit,
#'   \code{"Pretest x Treatment"} gives a classed warning
#'   (`solomonR_link_scale_warning`): on that scale the contrast is nonzero
#'   whenever the pretest predicts the outcome, even without sensitization
#'   (Daniel et al., 2021), so a rejection need not reflect sensitization;
#'   see [marginal_solomon()]. For a fit with `sensitization_contrast =
#'   "unadjusted"` (issue #143), \code{"Pretest x Treatment"} is that
#'   primary contrast: the model without the pretest is permuted, on the
#'   participants the fit analyzed, and the print says so.
#' @param reps Number of permutations. Default is 5000. In clustered designs
#'   with at most `reps` possible allocations, every allocation is used.
#' @param seed Optional random-number seed for reproducibility. The global
#'   random-number state is restored when the function exits. In clustered
#'   designs, the clusters are taken in the C locale's order of their IDs
#'   (the order of the characters' Unicode code points, in which capital
#'   letters come before lower-case ones and accented letters after
#'   both), whatever the session's collation; a factor `cluster` is taken
#'   by its labels in that order, not by its level order. The IDs are not
#'   changed: text as `read.csv()` returns it is taken by its bytes, which
#'   gives that order for a UTF-8 file in any session. So a seed gives the
#'   same allocations in every session.
#' @param return_dist Logical. If \code{TRUE}, return the permutation
#'   distribution in addition to the observed statistic and p-value.
#' @param statistic `"studentized"` (the default, and recommended) divides
#'   the contrast by its standard error; `"difference"` uses the contrast
#'   itself, which tests only the sharp null hypothesis (see "The difference
#'   statistic").
#' @param object `r lifecycle::badge("deprecated")` Use `fit`.
#'
#' @return An object of class `solomon_perm`, a list with:
#'   - `contrast`: the label of the contrast tested.
#'   - `statistic`: the statistic permuted, `"studentized"` or
#'     `"difference"`.
#'   - `level`: the level permuted, `"participant"` or `"cluster"`.
#'   - `scale`: the scale of the estimate, such as `"outcome units"` or
#'     `"log odds ratio"`. Clustered fits compare cluster-level residuals,
#'     which are in outcome units for every model.
#'   - `estimate`: the estimated contrast.
#'   - `z_obs`: the observed statistic (the contrast itself when
#'     `statistic = "difference"`); `Inf` when the observed labels give an
#'     infinite statistic (see "Degenerate permutations").
#'   - `p_perm`: the permutation p-value.
#'   - `reps` and `valid_reps`: the number of permutations, and the number
#'     used, which counts infinite statistics and not the permutations left
#'     out.
#'   - `exact`: whether every possible allocation was used.
#'   - `n_infinite` and `n_left_out`: the number of permutations used whose
#'     statistic is infinite, and the number left out.
#'   - `n_classes`: the number of classes of permutations whose statistic
#'     was computed, for unclustered fits.
#'   - `tie_tolerance` and `tie_scale`: the tie window and the unit's floor
#'     with which ties were counted (see "Ties"); [plot_perm()] uses them.
#'   - `design`, `n_allocations` (the number of possible allocations),
#'     `min_p` (the smallest attainable p-value when exact), and `clusters`
#'     (the numbers of treated and control clusters in each stratum), for
#'     clustered fits.
#'   - `z_perm`: with `return_dist = TRUE`, the permuted statistics, one per
#'     permutation in the order drawn (one per allocation when every
#'     allocation was used): `NA` for a permutation left out, `Inf` for an
#'     infinite statistic.
#'   - `sensitization_contrast`: for Pretest x Treatment of a fit with a
#'     pretest, which contrast was tested, `"adjusted"` or `"unadjusted"`
#'     (issue #143); absent otherwise.
#'
#'   The result tests one contrast and gives no interval, so it has no
#'   effects table; see [solomon_output].
#'
#' @references
#' Albert, A., & Anderson, J. A. (1984). On the existence of maximum
#' likelihood estimates in logistic regression models. *Biometrika, 71*(1),
#' 1–10. https://doi.org/10.1093/biomet/71.1.1
#'
#' Bennett, S., Parpia, T., Hayes, R., & Cousens, S. (2002). Methods for the
#' analysis of incidence rates in cluster randomized trials. *International
#' Journal of Epidemiology, 31*(4), 839–846.
#' https://doi.org/10.1093/ije/31.4.839
#'
#' Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from oranges:
#' Comparing noncollapsible effect estimators and their standard errors after
#' adjustment for different covariate sets. *Biometrical Journal, 63*(3),
#' 528–557. https://doi.org/10.1002/bimj.201900297
#'
#' DiCiccio, C. J., & Romano, J. P. (2017). Robust permutation tests for
#' correlation and regression coefficients. *Journal of the American Statistical
#' Association, 112*(519), 1211–1220.
#' https://doi.org/10.1080/01621459.2016.1202117
#'
#' Gail, M. H., Mark, S. D., Carroll, R. J., Green, S. B., & Pee, D. (1996).
#' On design considerations and randomization-based inference for community
#' intervention trials. *Statistics in Medicine, 15*(11), 1069–1092.
#' https://doi.org/10.1002/(SICI)1097-0258(19960615)15:11%3C1069::AID-SIM220%3E3.0.CO;2-Q
#'
#' Geyer, C. J. (2009). Likelihood inference in exponential families and
#' directions of recession. *Electronic Journal of Statistics, 3*, 259–289.
#' https://doi.org/10.1214/08-EJS349
#'
#' Hayes, R. J., & Moulton, L. H. (2017). *Cluster randomised trials* (2nd
#' ed.). Chapman and Hall/CRC. https://doi.org/10.4324/9781315370286
#'
#' Higham, N. J. (2002). *Accuracy and stability of numerical algorithms* (2nd
#' ed.). Society for Industrial and Applied Mathematics.
#' https://doi.org/10.1137/1.9780898718027
#'
#' Kvalem, I. L., Sundet, J. M., Rivø, K. I., Eilertsen, D. E., & Bakketeig,
#' L. S. (1996). The effect of sex education on adolescents' use of condoms:
#' Applying the Solomon four-group design. *Health Education Quarterly,
#' 23*(1), 34–47. https://doi.org/10.1177/109019819602300103
#'
#' MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
#' covariance matrix estimators with improved finite sample properties.
#' *Journal of Econometrics, 29*(3), 305–325.
#' https://doi.org/10.1016/0304-4076(85)90158-7
#'
#' Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
#' zero: Calculating exact p-values when permutations are randomly drawn.
#' *Statistical Applications in Genetics and Molecular Biology, 9*(1),
#' Article 39. https://doi.org/10.2202/1544-6115.1585
#'
#' Romano, J. P. (1990). On the behavior of randomization tests without a
#' group invariance assumption. *Journal of the American Statistical
#' Association, 85*(411), 686–692.
#' https://doi.org/10.1080/01621459.1990.10474928
#'
#' Venables, W. N., & Ripley, B. D. (2002). *Modern applied statistics with S*
#' (4th ed.). Springer. https://doi.org/10.1007/978-0-387-21706-2
#'
#' Wu, J., & Ding, P. (2021). Randomization tests for weak null hypotheses in
#' randomized experiments. *Journal of the American Statistical Association,
#' 116*(536), 1898–1913. https://doi.org/10.1080/01621459.2020.1750415
#'
#' Zeileis, A. (2006). Object-oriented computation of sandwich estimators.
#' *Journal of Statistical Software, 16*(9), 1–16.
#' https://doi.org/10.18637/jss.v016.i09
#'
#' @examples
#' fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
#' # Few permutations keep the example fast; use the default for analyses.
#' perm_solomon(fit, reps = 199, seed = 1)
#' @export
perm_solomon <- function(
    fit,
    contrast = "ATE (avg over pretest)",
    reps = 5000L,
    seed = NULL,
    return_dist = FALSE,
    statistic = c("studentized", "difference"),
    object = deprecated()
) {
  if (lifecycle::is_present(object)) {
    .renamed_arg(!missing(fit), "object", "fit", "perm_solomon")
    fit <- object
  }

  .stop_ngroup_fit(fit, "perm_solomon")

  if (!inherits(fit, "solomon_glm")) {
    stop("`fit` must be from fit_solomon_glm().", call. = FALSE)
  }

  statistic <- match.arg(statistic)

  # Supported models (issue #134, decision D1), before the participant and
  # cluster paths split.
  .perm_check_family(fit)

  valid_contrasts <- c(
    "ATE (avg over pretest)",
    "Pretest x Treatment",
    "Treatment | pretested",
    "Treatment | unpretested"
  )

  if (length(contrast) == 1L && contrast %in% .solomon_pretest_order) {
    stop(
      "perm_solomon() permutes treatment labels within pretest conditions, so it ",
      "tests the treatment contrasts, not the pretest effects, which compare the ",
      "pretest conditions. With a pretest covariate, pretest labels cannot be ",
      "permuted, because unpretested participants have no pretest score. The fit's ",
      "own tests of the pretest effects are in `fit$effects`.",
      call. = FALSE
    )
  }

  if (!contrast %in% valid_contrasts) {
    stop(
      "Unknown contrast. Choose one of: ",
      paste(valid_contrasts, collapse = ", ")
    )
  }

  # With `sensitization_contrast = "unadjusted"`, the primary Pretest x
  # Treatment is the unadjusted 2 x 2 contrast (issue #143): it is tested
  # by permuting the model without the pretest, on the same participants,
  # and the result says so.
  if (identical(contrast, "Pretest x Treatment") &&
      identical(fit$sensitization_check$contrast, "unadjusted")) {
    out <- perm_solomon(.unadjusted_refit(fit), contrast = contrast, reps = reps, seed = seed,
                        return_dist = return_dist, statistic = statistic)
    out$sensitization_contrast <- "unadjusted"
    return(out)
  }
  # Otherwise the result of a fit with a pretest names the adjusted one, as
  # that of equivalence_solomon() does, so that report_solomon() can compare
  # it with a plan's.
  sensitization_contrast <- if (identical(contrast, "Pretest x Treatment")) {
    fit$sensitization_check$contrast
  }

  # The Pretest x Treatment contrast on a noncollapsible link (issue #114).
  .warn_link_scale(fit, contrast)

  reps <- as.integer(reps)

  if (length(reps) != 1L || is.na(reps) || reps < 1L) {
    stop("reps must be a positive integer.")
  }

  if (!is.null(seed)) {
    withr::local_seed(seed)
  }

  if (!is.null(fit$cluster)) {
    out <- .perm_solomon_cluster(fit, contrast, reps, return_dist, statistic)
    out$sensitization_contrast <- sensitization_contrast
    return(out)
  }

  # The model is refitted with the numeric covariates standardized and the
  # pretest scaled as the fit's inference was (issue #137;
  # .covariate_scaling()), and with the outcome of an identity-link fit and
  # any matrix covariate moved by one of their own values (issue #134,
  # items 6 and 9). The statistic is the same in exact arithmetic.
  df <- fit$data
  if (!is.null(fit$covariate_scaling)) df <- .standardized_frame(df, fit$covariate_scaling)
  form <- stats::formula(fit$model)
  fam <- stats::family(fit$model)
  theta <- if (.is_negbin(fam)) fit$model$theta else NULL
  used <- rep(TRUE, nrow(df))
  if (!is.null(fit$model$na.action)) used[fit$model$na.action] <- FALSE
  df <- .perm_center_frame(df, used, fam)

  # The design of the refits is built once from the rows in the model
  # (decision D2 of issue #134): a labeling changes only the treatment
  # columns. The outcome is taken as glm() fits it (.perm_outcome()).
  mf_used <- stats::model.frame(form, data = df[used, , drop = FALSE], na.action = stats::na.pass)
  X0 <- stats::model.matrix(form, mf_used)
  y0 <- .perm_outcome(stats::model.response(mf_used))
  off0 <- stats::model.offset(mf_used)

  # No variation in a pretest condition the contrast uses, among the
  # participants in the model (issue #134, decision D5): an error when the
  # contrast is 0 or undefined under every labeling, and a warning when it
  # still varies, through the other condition, a covariate the conditions
  # share, or the exposure. The outcome is taken as glm() fits it, so that a
  # binary factor meets the bounds.
  # The indicator of a missing pretest (issue #142) is 0 for every
  # unpretested participant, as the pretest is, so the conditions do not
  # share it.
  labels <- attr(stats::terms(form), "term.labels")
  shared <- setdiff(labels, c("treat", "pretested", "pre_obs", "treat:pretested",
                              if (.has_missing_indicator(fit)) .missing_pretest_column))
  .perm_check_variation(
    y0, df$pretested[used], contrast, fam,
    shared = X0[, attr(X0, "assign") %in% match(shared, labels), drop = FALSE],
    offset = off0
  )

  estimate <- as.numeric(
    .perm_contrast_vector(names(stats::coef(fit$model)), contrast) %*%
      ifelse(is.na(stats::coef(fit$model)), 0, stats::coef(fit$model))
  )

  # One routine refits the model for the observed and for the permuted
  # labels (#132), takes it to the exact estimate, and classifies the
  # degenerate labelings (issue #134; .perm_statistic()).
  if (is.null(off0)) off0 <- rep(0, nrow(X0))
  # Prior weights are 1: fit_solomon_glm() takes no weights. (The Gaussian
  # refit of .perm_statistic() is unweighted least squares, so a fit with
  # prior weights would need them there too.)
  pw0 <- rep(1, nrow(X0))
  L0 <- .perm_contrast_vector(colnames(X0), contrast)
  treat_used <- df$treat[used]
  pretested_used <- df$pretested[used]
  has_int <- "treat:pretested" %in% colnames(X0)
  # `reverse` refits with the rows in reverse order, which measures the
  # rounding error of a statistic (.perm_tie_window()).
  statistic_of <- function(tr, reverse = FALSE) {
    X <- X0
    X[, "treat"] <- tr
    if (has_int) X[, "treat:pretested"] <- tr * pretested_used
    o <- if (reverse) rev(seq_len(nrow(X))) else seq_len(nrow(X))
    .perm_statistic(X[o, , drop = FALSE], y0[o], off0[o], pw0[o], fam, theta, L0, statistic)
  }
  # Classes of labelings (issue #134; .perm_class_of()). The labelings that
  # give each arm the same rows, as the model sees them, are one class: it is
  # computed once, from a representative built from the class alone, and
  # swapped classes share it with the sign kept, so that labelings tied by
  # structure get the same double. The cache holds one entry per class met,
  # at most reps + 1: its statistic (in the canonical orientation), its code,
  # and its flags; the key itself holds the class (.perm_key_canon()).
  cc <- .perm_class_setup(X0, y0, off0, pretested_used, contrast, separable = !length(shared))
  cache <- new.env(hash = TRUE, parent = emptyenv())
  class_stat <- function(tr) {
    cls <- .perm_class_of(cc, tr)
    hit <- get0(cls$key, envir = cache, inherits = FALSE)
    if (is.null(hit)) {
      s <- statistic_of(.perm_rep_labeling(cc, cls$canon, treat_used))
      # the swap maps the class to itself, so a finite contrast is exactly 0
      if (cls$self && is.finite(s$z)) s$z <- 0
      hit <- list(z = s$z, code = s$code, nonconv = isTRUE(s$nonconv), amb = isTRUE(s$amb),
                  self = cls$self)
      assign(cls$key, hit, envir = cache)
    }
    list(z = if (is.finite(hit$z)) cls$sign * hit$z else hit$z, code = hit$code,
         nonconv = hit$nonconv, amb = hit$amb, key = cls$key)
  }
  # The measured error of a class: the change in its statistic when its model
  # is refitted with the rows in reverse order (issue #134, item 7). A class
  # that is its own swap is exactly 0 and needs none.
  errs <- new.env(hash = TRUE, parent = emptyenv())
  err_of_key <- function(key) {
    e <- get0(key, envir = errs, inherits = FALSE)
    if (!is.null(e)) return(e)
    hit <- get(key, envir = cache, inherits = FALSE)
    e <- 0
    if (is.finite(hit$z) && !hit$self) {
      z2 <- statistic_of(.perm_rep_labeling(cc, .perm_key_canon(cc, key), treat_used), reverse = TRUE)$z
      if (is.finite(z2)) e <- abs(abs(hit$z) - abs(z2))
    }
    assign(key, e, envir = errs)
    e
  }

  observed <- class_stat(treat_used)
  if (identical(observed$code, "H1")) {
    .perm_stop(
      "solomonR_perm_leverage_error",
      "A participant has leverage 1 in a cell the contrast \"", contrast, "\" uses (an arm of one ",
      "participant, or a covariate value no one else shares), so the HC3 standard error of the ",
      "observed contrast is not defined. Use statistic = \"difference\"."
    )
  }
  if (observed$code %in% c("ALIAS", "FAIL")) {
    .perm_stop(
      "solomonR_perm_estimable_error",
      "Could not calculate the observed permutation-test statistic: ",
      if (identical(observed$code, "ALIAS")) {
        paste0("the contrast \"", contrast, "\" is not estimable from the fitted model.")
      } else {
        "the model could not be refitted."
      }
    )
  }
  z_obs <- observed$z

  # The difference statistic tests only the sharp null hypothesis; with
  # arms of unequal size in a pretest condition the contrast uses, it can
  # reject too often when only the average effect is zero (Romano, 1990;
  # issue #113). The counts are of the participants in the model.
  if (statistic == "difference") {
    strata <- c(pretested = 1L, unpretested = 0L)[.perm_contrast_weights(contrast) != 0]
    arm_count <- function(arm) {
      vapply(strata, function(p) sum(df$treat[used] == arm & df$pretested[used] == p), numeric(1))
    }
    n_treated <- arm_count(1L)
    n_control <- arm_count(0L)
    if (any(n_treated != n_control)) .warn_unbalanced_arms(n_treated, n_control)
  }

  # ------------------------------------------------------------
  # Permutation distribution
  #
  # Treatment labels are shuffled WITHIN pretest strata, among the
  # participants in the model (decision D2 of issue #134). This keeps the
  # number treated in each condition of the model, as randomized.
  # ------------------------------------------------------------

  z_perm <- rep(NA_real_, reps)
  codes <- character(reps)
  keys <- character(reps)
  nonconv <- 0L
  n_amb <- 0L

  for (i in seq_len(reps)) {
    s <- class_stat(.perm_treat(treat_used, pretested_used))
    if (identical(s$code, "H1")) {
      .perm_stop(
        "solomonR_perm_leverage_error",
        "Permutation ", i, " gives a participant leverage 1 in a cell the contrast \"", contrast,
        "\" uses (an arm of one participant, or a covariate value no one else in it shares), so ",
        "its HC3 standard error is not defined and the studentized test cannot count it. Use ",
        "statistic = \"difference\"."
      )
    }
    z_perm[i] <- s$z
    codes[i] <- s$code
    keys[i] <- s$key
    nonconv <- nonconv + isTRUE(s$nonconv)
    n_amb <- n_amb + isTRUE(s$amb)
  }

  # A labeling under which a covariate collinear with the cells leaves the
  # contrast not estimable, or whose model cannot be refitted, is left out
  # (decision D16). Infinite statistics (emptied or constant arms,
  # separation) are kept and counted.
  keep <- !codes %in% c("ALIAS", "FAIL")
  if (!any(keep)) {
    .perm_stop(
      "solomonR_perm_estimable_error",
      "No permutation gave a statistic: under each of the ", reps, " permutations the contrast \"",
      contrast, "\" is not estimable from the refitted model, or the model could not be refitted."
    )
  }
  # A refit that failed (left out) or did not converge, the observed one
  # included (issue #134).
  n_fail <- sum(codes == "FAIL")
  if (n_fail > 0L || nonconv > 0L || isTRUE(observed$nonconv)) {
    warning(structure(
      class = c("solomonR_perm_convergence_warning", "warning", "condition"),
      list(message = paste0(
        if (isTRUE(observed$nonconv)) "The refit of the observed labels did not converge. " else "",
        if (nonconv > 0L) sprintf("In %d of %d permutations the refitted model did not converge. ", nonconv, reps) else "",
        if (n_fail > 0L) sprintf("%d of %d permutations could not be refitted and were left out. ", n_fail, reps) else "",
        "The p-value rests on these fits; see ?perm_solomon, \"Limits\"."), call = NULL)
    ))
  }
  z_perm_valid <- z_perm[keep]
  keys_valid <- keys[keep]

  # The tie window (issue #134, items 1 and 7; .perm_tie_window()): the
  # floor 2^-40, or 100 times the measured rounding error of the observed
  # statistic and of the distinct classes closest to it, relative to the
  # larger of |z_obs| and the unit. A difference counts as zero against the
  # outcome's standard deviation for an identity link (.perm_unit()).
  tie_scale <- if (identical(fam$link, "identity")) stats::sd(df$y[used]) else 1
  unit <- .perm_unit(z_perm_valid, statistic, tie_scale)
  e_obs <- if (is.finite(z_obs)) err_of_key(observed$key) else 0
  tw <- .perm_tie_window(z_perm_valid, keys_valid, z_obs, unit, e_obs, err_of_key)
  tie_tol <- tw$tol

  # The margin check (issue #134, decision M8): a warning when a distinct
  # statistic lies just below the window, when the window is wide, or when a
  # labeling used (the observed one included) was classified close to a
  # threshold.
  n_amb <- n_amb + isTRUE(observed$amb)
  if (tw$near > 0L || tw$wide || n_amb > 0L) {
    warning(structure(
      class = c("solomonR_perm_margin_warning", "warning", "condition"),
      list(message = paste0(
        "The count rests on a numerical margin: ",
        if (tw$near > 0L) sprintf(paste0("%d distinct permuted statistic(s) lie within 100 tie windows ",
                                         "below the observed one without tying; "), tw$near) else "",
        if (tw$wide) "the tie window is wider than a relative 1e-7; " else "",
        if (n_amb > 0L) sprintf(paste0("%d labeling(s) were classified (leverage 1, estimability, a zero ",
                                       "variance, or separation) close to a threshold; "), n_amb) else "",
        "see ?perm_solomon, \"Limits\"."), call = NULL)
    ))
  }

  # Two-sided randomization p-value with the +1 finite-simulation
  # correction (Phipson & Smyth, 2010). Ties with the observed statistic
  # are counted (see .perm_at_least() and .perm_tie_window()).
  p_perm <- (
    sum(.perm_at_least(z_perm_valid, z_obs, unit, tie_tol)) + 1
  ) / (
    length(z_perm_valid) + 1
  )

  # Half or more of the labelings used infinite: p cannot fall below
  # (k + 1) / (m + 1), so the test has little information (issue #134).
  n_inf <- sum(is.infinite(z_perm_valid))
  if (n_inf >= length(z_perm_valid) / 2) {
    warning(structure(
      class = c("solomonR_perm_infinite_warning", "warning", "condition"),
      list(message = sprintf(paste0(
        "%d of %d permutations have an infinite statistic (an emptied or constant arm, or ",
        "separation), counted as at least as extreme, so p cannot be below %.3f."),
        n_inf, length(z_perm_valid), (n_inf + 1) / (length(z_perm_valid) + 1)), call = NULL)
    ))
  }

  out <- list(
    contrast = contrast,
    statistic = statistic,
    level = "participant",
    scale = .contrast_scale(fam),
    estimate = estimate,
    z_obs = z_obs,
    p_perm = p_perm,
    reps = reps,
    valid_reps = length(z_perm_valid),
    exact = FALSE,
    n_infinite = n_inf,
    n_left_out = sum(!keep),
    n_classes = length(ls(cache, all.names = TRUE)),
    tie_tolerance = tie_tol,
    tie_scale = tie_scale
  )

  if (isTRUE(return_dist)) {
    # One entry per draw, in draw order (issue #134): NA for a labeling left
    # out (decision D16), Inf kept. plot_perm() and print() use the entries
    # that are not NA.
    out$z_perm <- z_perm
  }
  out$sensitization_contrast <- sensitization_contrast

  class(out) <- "solomon_perm"

  out
}
