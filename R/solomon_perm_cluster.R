# Cluster-level randomization inference for perm_solomon() (issue #19).
#
# Whole clusters are the randomized units, so the test is built from
# cluster-level summaries (Gail et al., 1996; Hayes & Moulton, 2017, ch. 10):
# covariate-adjusted difference residuals from a Stage 1 model without the
# treatment terms (Hayes & Moulton, 2017, pp. 221-224), unweighted means of
# those residuals by arm, and either the raw difference or the difference
# divided by its separate-variances standard error (Hayes & Moulton, 2017,
# p. 212; Wu & Ding, 2021).

# Contrast weights on the two pretest conditions (pretested, unpretested).
.perm_contrast_weights <- function(contrast) {
  switch(
    contrast,
    "ATE (avg over pretest)" = c(pretested = 0.5, unpretested = 0.5),
    "Pretest x Treatment" = c(pretested = 1, unpretested = -1),
    "Treatment | pretested" = c(pretested = 1, unpretested = 0),
    "Treatment | unpretested" = c(pretested = 0, unpretested = 1)
  )
}

# Stage 1 difference residuals, summed and divided by participants (or by
# exposure for counts) within each group defined by `group`, a factor or a
# list of factors.
.stage1_scores <- function(object, d, group) {
  fml <- stats::update(
    stats::formula(object$model),
    . ~ . - treat - treat:pretested
  )
  stage1 <- stats::glm(fml, data = d, family = stats::family(object$model))
  e <- d$y - stats::fitted(stage1)
  size <- if (is.null(d$log_exposure)) rep(1, nrow(d)) else exp(d$log_exposure)
  tapply(e, group, sum) / tapply(size, group, sum)
}

# Treated/control statistics for many allocations at once. `s` holds one
# score per cluster in a stratum and `alloc` is a clusters x allocations
# 0/1 matrix of treated clusters.
.arm_differences <- function(s, alloc) {
  # Centring leaves differences and variances unchanged and keeps the
  # one-pass variance formula accurate.
  s <- s - mean(s)
  n_t <- sum(alloc[, 1])
  n_c <- length(s) - n_t
  sum_t <- drop(crossprod(alloc, s))
  sum2_t <- drop(crossprod(alloc, s^2))
  mean_t <- sum_t / n_t
  mean_c <- (sum(s) - sum_t) / n_c
  var_t <- (sum2_t - n_t * mean_t^2) / (n_t - 1)
  var_c <- (sum(s^2) - sum2_t - n_c * mean_c^2) / (n_c - 1)
  list(
    difference = mean_t - mean_c,
    variance = var_t / n_t + var_c / n_c
  )
}

# Which permuted statistics are at least as extreme as the observed one, at
# either level of permutation. Some permutations give the observed statistic
# in exact arithmetic: one that repeats the observed allocation or swaps
# equal arms, and, when scores are tied, many others. The validity of the
# p-value is shown for the count of statistics at least as extreme as the
# observed one (Phipson & Smyth, 2010), so these must be counted, and the
# tolerance keeps rounding error from deciding whether they are (issue #131).
# It is relative to the observed statistic, or to `unit` when the observed
# statistic is smaller than that, so that an observed statistic of zero is
# tied with every other zero. `unit` is the size at which a statistic counts
# as zero: 1 for a studentized statistic, and for a difference the largest
# finite permuted difference, with a floor on the participant path (see
# .perm_unit()). `tol` is 1e-10 on the cluster path, and the window of
# .perm_tie_window() on the participant path.
.perm_at_least <- function(z, z0, unit = 1, tol = 1e-10) {
  # An infinite observed statistic (an emptied or constant arm) is equalled
  # only by other infinite statistics (issue #134).
  if (is.infinite(z0)) return(is.infinite(z))
  abs(z) >= abs(z0) - tol * max(abs(z0), unit)
}

# The size at which a statistic counts as zero: 1 for a studentized
# statistic, and for a difference the largest finite permuted difference,
# but not less than `scale`, the size of the data (the outcome's standard
# deviation for an identity link, 1 on the logit and log scales). Without
# that floor, when every finite difference is an exact zero computed as
# rounding noise, the unit is noise too (issue #134). A floor that is not
# the data's own makes the count depend on the outcome's units, so the
# cluster path, which keeps master's rule, passes `scale = 0`: the largest
# finite difference.
.perm_unit <- function(z_perm, statistic, scale = 1) {
  if (!identical(statistic, "difference")) return(1)
  max(abs(z_perm[is.finite(z_perm)]), scale)
}

# The floor of the participant path's tie window (issue #134), the same for
# every model: a relative 2^-40. Every refit of perm_solomon() is taken to
# the exact estimate (.perm_newton()), and labelings tied by structure get
# the same double (.perm_class_of()), so the window is needed only for
# distinct classes that are equal in exact arithmetic. It is set on each call
# from their measured rounding error, never below this floor
# (.perm_tie_window()), and recorded in the result as `tie_tolerance`.
# `family` is not used; it is kept so that callers written for the fixed
# tolerance of each family still work.
.perm_tie_tolerance <- function(family = NULL) {
  2^-40
}

# The p-value from permuted statistics `z` and the observed `z0`: b / M when
# `z` holds every allocation (the observed one among them), otherwise
# (b + 1) / (m + 1) (Phipson & Smyth, 2010). `tol` and `scale` are the tie
# window and the unit floor the result records (`tie_tolerance`,
# `tie_scale`), so plot_perm() recomputes the p-value of perm_solomon()
# (issue #134). The participant path computes the same expression in
# perm_solomon()'s own frame, which holds `z_perm`: the reference harness
# (tools/perm-reference/) reads it there when .perm_at_least() is called.
.perm_p_value <- function(z, z0, statistic, tol, exact = FALSE, scale = 1) {
  b <- sum(.perm_at_least(z, z0, .perm_unit(z, statistic, scale), tol))
  if (isTRUE(exact)) b / length(z) else (b + 1) / (length(z) + 1)
}

# One permutation of the treatment labels within pretest conditions.
.perm_treat <- function(treat, pretested) {
  stats::ave(treat, pretested, FUN = function(x) sample(x, length(x), replace = FALSE))
}

# Allocation matrices for each stratum: every allocation when there are at
# most `reps` in total (across strata), otherwise `reps` random ones.
.cluster_allocations <- function(treated, reps) {
  n_alloc <- prod(vapply(treated, function(t) choose(length(t), sum(t)), numeric(1)))
  exact <- n_alloc <= reps

  if (exact) {
    combos <- lapply(treated, function(t) {
      idx <- utils::combn(length(t), sum(t))
      m <- matrix(0, length(t), ncol(idx))
      m[cbind(as.vector(idx), rep(seq_len(ncol(idx)), each = nrow(idx)))] <- 1
      m
    })
    grid <- expand.grid(lapply(combos, function(m) seq_len(ncol(m))))
    alloc <- Map(function(m, j) m[, j, drop = FALSE], combos, grid)
  } else {
    # Ordering independent uniforms within each column gives one uniformly
    # random permutation per column.
    alloc <- lapply(treated, function(t) {
      n <- length(t)
      u <- matrix(stats::runif(n * reps), n)
      o <- order(col(u), u) - rep((seq_len(reps) - 1) * n, each = n)
      matrix(t[o], n)
    })
  }

  list(alloc = alloc, exact = exact, n_allocations = n_alloc)
}

# Classed warning for unequal numbers of treated and control clusters, where
# a cluster permutation test can exceed its nominal level under the weak null
# hypothesis (Gail et al., 1996, p. 1079). The rates quoted are the largest
# Type I errors in the package's simulation study (issue #19), all with
# treated clusters four times as variable as control clusters. It shares the
# class solomonR_unbalanced_arms_warning with the participant-level warning
# (.warn_unbalanced_arms(), issue #113).
.warn_unbalanced_clusters <- function(statistic, strata, n_treated, n_control) {
  counts <- sprintf("%d treated and %d control", n_treated, n_control)
  if (!identical(names(strata), "all")) counts <- paste0(names(strata), ": ", counts)
  evidence <- if (statistic == "difference") {
    paste0(
      "the difference statistic reached a Type I error of 0.16 with 15 treated ",
      "and 47 control clusters; statistic = \"studentized\" is more robust"
    )
  } else {
    paste0(
      "the studentized statistic reached a Type I error of 0.08 with 4 treated ",
      "and 8 control clusters and 0.07 with 15 and 47"
    )
  }
  warning(structure(
    class = c("solomonR_unbalanced_clusters_warning", "solomonR_unbalanced_arms_warning",
              "warning", "condition"),
    list(
      message = paste0(
        "Treated and control clusters differ in number (",
        paste(counts, collapse = "; "), "). The test is exact for the sharp ",
        "null hypothesis of no effect in any cluster, but when only the average ",
        "effect is zero it can reject too often if the arm with fewer clusters ",
        "is more variable (Gail et al., 1996). In the package's simulation ",
        "(issue #19), ", evidence, "."
      ),
      call = NULL
    )
  ))
}

# Classed warning for the participant-level test with the difference
# statistic when treated and control participants differ in number within a
# pretest condition the contrast uses (issue #113). A permutation test of a
# difference in means is exact for the sharp null hypothesis, but for the
# hypothesis that only the average effect is zero it keeps its level, even
# asymptotically, only when the arms are equal in size or in variance
# (Romano, 1990). The rates quoted are those of the check described in
# ?perm_solomon. `n_treated` and `n_control` are named by pretest condition.
.warn_unbalanced_arms <- function(n_treated, n_control) {
  counts <- sprintf("%s: %d treated and %d control", names(n_treated), as.integer(n_treated),
                    as.integer(n_control))
  warning(structure(
    class = c("solomonR_unbalanced_arms_warning", "warning", "condition"),
    list(
      message = paste0(
        "Treated and control participants differ in number (", paste(counts, collapse = "; "),
        "). With statistic = \"difference\", the test is exact only for the sharp null ",
        "hypothesis of no effect for any participant; when only the average effect is zero, ",
        "it can reject too often if the arms also differ in variance (Romano, 1990). In the ",
        "check described in ?perm_solomon, with 8 treated and 24 control participants per ",
        "pretest condition and a treated standard deviation twice the control one, its ",
        "Type I error was 0.14, against 0.06 for the default statistic = \"studentized\", ",
        "which is recommended."
      ),
      call = NULL
    )
  ))
}

.perm_solomon_cluster <- function(object, contrast, reps, return_dist, statistic) {
  fit <- object$model
  used <- rep(TRUE, nrow(object$data))
  if (!is.null(fit$na.action)) used[fit$na.action] <- FALSE
  d <- object$data[used, , drop = FALSE]
  # A missing or empty cluster ID stops, with an error of class
  # `solomonR_cluster_error` (issue #183). A CR2 fit made by this version
  # has neither, but a fit made by an earlier version could hold an empty
  # ID, and a fit with another covariance is not checked for either. The
  # clusters are looked up by name below, and no name matches "". The IDs
  # are checked as they are stored, as in the fits, so a numeric NaN is
  # missing here too.
  .check_cluster_ids(object$cluster[used])
  # Stage 1 is fitted to the covariates and pretest standardized as the fit's
  # inference was (#151), so that covariates far from zero do not change p
  # (issue #134, item 10). The outcome is not standardized.
  if (!is.null(object$covariate_scaling)) d <- .standardized_frame(d, object$covariate_scaling)
  cluster <- as.character(object$cluster[used])
  # The clusters are held in the C locale's order in every session
  # (.sort_c()), and the IDs themselves are not changed. tapply() would
  # otherwise sort them by the collation in force, and the same seed would
  # then draw different allocations under different collations (issue
  # #179). The order is that of the IDs as character strings, for a factor
  # cluster too.
  cluster <- factor(cluster, levels = .sort_c(cluster))

  structure_info <- .cluster_structure(d$treat, d$pretested, cluster)

  if (structure_info$treat_varies > 0) {
    stop(
      "Treatment varies within ", structure_info$treat_varies, " cluster(s). ",
      "perm_solomon() permutes whole clusters, which is a valid randomization ",
      "test only when entire clusters were assigned to treatment. Designs that ",
      "assign treatment to participants within clusters are not supported.",
      call. = FALSE
    )
  }

  weights <- .perm_contrast_weights(contrast)
  cluster_treat <- tapply(d$treat, cluster, `[`, 1)

  if (structure_info$pretest_varies == 0) {
    # Design A: whole clusters assigned to the four Solomon conditions.
    design <- "clusters assigned to the four Solomon conditions"
    score <- .stage1_scores(object, d, cluster)
    cluster_pre <- tapply(d$pretested, cluster, `[`, 1)[names(score)]
    strata <- list(
      pretested = list(s = score[cluster_pre == 1], t = cluster_treat[names(score)][cluster_pre == 1]),
      unpretested = list(s = score[cluster_pre == 0], t = cluster_treat[names(score)][cluster_pre == 0])
    )
    strata <- strata[weights != 0]
    weights <- weights[weights != 0]
  } else {
    # Design B: treatment by cluster, pretesting within clusters. Each
    # contrast is a comparison of treated and control clusters on one score.
    design <- "treatment assigned to clusters, pretesting within clusters"
    has_both <- tapply(d$pretested, cluster, function(p) length(unique(p)) == 2L)
    if (!all(has_both)) {
      stop(
        sum(!has_both), " cluster(s) contain only pretested or only unpretested ",
        "participants. When pretesting is assigned within clusters, every cluster ",
        "must contain both.",
        call. = FALSE
      )
    }
    by_group <- .stage1_scores(object, d, list(cluster, d$pretested))
    ids <- names(cluster_treat)
    s <- drop(by_group[ids, c("1", "0"), drop = FALSE] %*% weights)
    names(s) <- ids
    strata <- list(all = list(s = s, t = cluster_treat[ids]))
    weights <- c(all = 1)
  }

  n_treated <- vapply(strata, function(h) sum(h$t), numeric(1))
  n_control <- vapply(strata, function(h) sum(1 - h$t), numeric(1))
  min_arm <- if (statistic == "studentized") 2 else 1

  if (any(c(n_treated, n_control) < min_arm)) {
    where <- if (identical(names(strata), "all")) "" else " in each pretest condition this contrast uses"
    stop(
      "The ", statistic, " statistic needs at least ", min_arm, " treated and ",
      min_arm, " control cluster(s)", where, ". See validate_solomon().",
      call. = FALSE
    )
  }

  if (any(n_treated != n_control)) {
    .warn_unbalanced_clusters(statistic, strata, n_treated, n_control)
  }

  # No variation among the cluster scores of the strata the contrast uses
  # (issue #134, acceptance criterion and decision D5): every allocation
  # gives the same statistic. One varying stratum is enough for a p-value.
  spread <- vapply(strata, function(h) max(abs(h$s - stats::median(h$s))), numeric(1))
  scale_s <- max(stats::sd(d$y), abs(unlist(lapply(strata, `[[`, "s"))), .Machine$double.xmin)
  if (all(spread <= 1e-9 * scale_s)) {
    .perm_stop(
      "solomonR_perm_no_variation_error",
      "The cluster scores do not vary in the strata the contrast \"", contrast, "\" uses, so ",
      "every allocation gives the same statistic and the test has no information."
    )
  }
  if (any(spread <= 1e-9 * scale_s)) {
    # one stratum varies: a p-value (decision D5's proposal), with a warning
    warning(structure(
      class = c("solomonR_perm_no_variation_warning", "warning", "condition"),
      list(message = paste0(
        "The cluster scores do not vary in the ", paste(names(strata)[spread <= 1e-9 * scale_s], collapse = " and "),
        " stratum; the contrast \"", contrast, "\" varies only through the other stratum."), call = NULL)
    ))
  }

  # The variance the contrast would have if each arm's scores varied as their
  # stratum's do, against which an allocation's variance is judged zero
  # (issue #134): constant arms give an infinite studentized statistic,
  # counted, or 0 when the contrast is 0 too (decision D11).
  v_scale <- sum(vapply(seq_along(strata), function(k) {
    h <- strata[[k]]
    weights[[k]]^2 * stats::var(h$s) * (1 / sum(h$t) + 1 / sum(1 - h$t))
  }, numeric(1)))

  stat_for <- function(alloc) {
    parts <- Map(function(h, a) .arm_differences(h$s, a), strata, alloc)
    est <- Reduce(`+`, Map(function(p, w) w * p$difference, parts, weights))
    if (statistic == "difference") return(list(estimate = est, stat = est))
    v <- Reduce(`+`, Map(function(p, w) w^2 * p$variance, parts, weights))
    zero <- !(v > 1e-10 * v_scale)
    stat <- est / sqrt(ifelse(zero, 1, v))
    stat[zero] <- ifelse(abs(est[zero]) <= 1e-8 * sqrt(v_scale), 0, Inf)
    list(estimate = est, stat = stat)
  }

  # An infinite observed statistic is allowed: it is equalled only by the
  # allocations whose statistic is infinite too (.perm_at_least()). A
  # statistic is missing only if the scores are not finite.
  observed <- stat_for(lapply(strata, function(h) matrix(h$t, ncol = 1)))

  if (is.na(observed$stat)) {
    .perm_stop(
      "solomonR_perm_estimable_error",
      "Could not calculate the observed permutation-test statistic: the Stage 1 cluster scores are ",
      "not finite."
    )
  }

  allocations <- .cluster_allocations(lapply(strata, `[[`, "t"), reps)
  # One entry per allocation, in order; NA would mark one left out.
  z_all <- stat_for(allocations$alloc)$stat
  valid <- !is.na(z_all)

  if (!any(valid)) {
    .perm_stop(
      "solomonR_perm_estimable_error",
      "No allocation gave a statistic: the Stage 1 cluster scores are not finite."
    )
  }

  z_perm <- z_all[valid]
  # A difference counts as zero against the largest permuted difference, with
  # no floor (`scale = 0`, recorded as `tie_scale`), so that the count does
  # not depend on the scores' units; the tie window is 1e-10, recorded as
  # `tie_tolerance`, so that plot_perm() recomputes the same p-value.
  unit <- .perm_unit(z_perm, statistic, scale = 0)

  if (allocations$exact) {
    # The observed allocation is one of the enumerated allocations.
    p_perm <- .perm_p_value(z_perm, observed$stat, statistic, 1e-10, exact = TRUE, scale = 0)
    min_p <- mean(.perm_at_least(z_perm, max(abs(z_perm)), unit))
  } else {
    p_perm <- .perm_p_value(z_perm, observed$stat, statistic, 1e-10, scale = 0)
    min_p <- NA_real_
  }

  clusters <- data.frame(
    stratum = names(strata),
    treated = unname(n_treated),
    control = unname(n_control),
    row.names = NULL
  )

  out <- list(
    contrast = contrast,
    statistic = statistic,
    level = "cluster",
    design = design,
    # The Stage 1 scores are observed minus expected outcomes (per unit of
    # exposure for rates), so the contrast is in outcome units for every link.
    scale = "outcome units",
    estimate = observed$estimate,
    z_obs = observed$stat,
    p_perm = p_perm,
    reps = if (allocations$exact) length(valid) else reps,
    valid_reps = length(z_perm),
    exact = allocations$exact,
    n_allocations = allocations$n_allocations,
    min_p = min_p,
    clusters = clusters,
    n_infinite = sum(is.infinite(z_perm)),
    n_left_out = sum(!valid),
    tie_tolerance = 1e-10,
    tie_scale = 0
  )

  # Without a pretest or covariates the cluster summaries are not adjusted;
  # report_solomon() then describes them so.
  if (!.fit_adjusts(object)) out$covariate_adjusted <- FALSE

  if (isTRUE(return_dist)) out$z_perm <- z_all

  class(out) <- "solomon_perm"
  out
}
