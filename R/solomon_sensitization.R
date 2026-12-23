# Pretest x Treatment adjusted and unadjusted for the pretest (issue #143;
# the decision record posted there, sections 4 and 5).
#
# fit_solomon_glm() adjusts Treatment | pretested for the pretest but cannot
# adjust Treatment | unpretested, which has no pretest. When treatment
# changes who drops out, the adjusted Pretest x Treatment then carries the
# unpretested contrast's selection bias, while the unadjusted 2 x 2 analysis
# of the posttests subtracts two contrasts biased alike when both pretest
# conditions of an arm lose the same kinds of participants ("premise A").
# The reporting guidance asks for both estimates whenever an adjusted
# analysis is made (Moher et al., 2010, item 18; European Medicines Agency,
# 2015, sec. 7.5). So, whenever `y_pre` is given, the fit also makes the
# unadjusted comparator, the 2 x 2 model with any covariates and without
# the pretest, on the participants the adjusted fit analyzed, and returns
# both in the element `sensitization_check`. The comparator goes through
# the path of the main fit: the covariates standardized as for its
# inference (.covariate_scaling(); issue #137), its warnings held with the
# main fit's (issue #154), and the HC3 leverage rule (issue #173).
#
# In the linear model (the gaussian family on the identity link), adding
# the pretest changes only the pretested treatment contrast, and the gap
# between the two is exact (the record, section 1):
#   adjusted - unadjusted = -b (xbar_T - xbar_C),
# with b the pretest slope and xbar_t the mean pretest of the pretested
# participants analyzed in arm t. The difference splits into randomization,
# the difference of the means of every observed pretest, and selection by
# arm, s_T - s_C, each arm's selection shift being its analyzed
# participants' mean pretest minus the mean of every observed pretest
# there. If both pretest conditions of each arm lost the same kinds of
# participants, the adjusted test is off by I = -b (s_T - s_C). With
# covariates the factor of b is the Pretest x Treatment coefficient of a
# regression of the centered pretest on the comparator's terms (the
# omitted-variable identity), and with pretested participants kept without
# a pretest by the missing-indicator method (issue #142) the gap is
#   -b [p_T (xbar_T - c) - p_C (xbar_C - c)] + gamma (m_C - m_T),
# with p_t and m_t the shares of the pretested participants analyzed in arm
# t with and without a pretest, c the center, and gamma the indicator's
# coefficient. The split and I are derived for neither case, so they are
# not given there. Outside the linear model the weights of iteratively
# reweighted least squares differ between participants, and no exact
# identity holds: the two estimates are returned without the gap.

# The interval for the bias I that the print methods give: "fixed", which
# treats the pretest slope b as fixed (the adopted method); "delta", which
# adds b's variance by the delta method; or "none", I without an interval.
# The protocol posted on issue #143 decides, by its rule D6, which one is
# printed once its simulation study has run, once for fit_solomon_glm(),
# with one treatment and several (parts A and B), and once for
# fit_solomon_mmrm() (part C); until then the adopted one is. Each decision
# changes one line: `.sensitization_interval` for fit_solomon_glm() and
# check_solomon_missing(), whose I comes from a fit_solomon_glm() fit, and
# `.sensitization_interval_mmrm` for fit_solomon_mmrm().
# `sensitization_check` stores both intervals whatever these say.
.sensitization_interval <- "fixed"
.sensitization_interval_mmrm <- "fixed"

# A number printed with `digits` decimals in the blocks of issue #143, "NA"
# when it is not finite, and without the sign of a value that rounds to 0,
# which would print as "-0.00".
.sens_num <- function(v, digits) {
  out <- ifelse(is.finite(v), formatC(v, format = "f", digits = digits), "NA")
  sub("^-(0(\\.0*)?)$", "\\1", out)
}

# Whether the Pretest x Treatment rows of a fit, or of its summary, hold the
# unadjusted contrast (`sensitization_contrast = "unadjusted"`).
.unadjusted_primary <- function(x) identical(x$sensitization_check$contrast, "unadjusted")

# What the model without the pretest gives, in the words that explain
# "unadjusted for the pretest", from `sensitization_check` (`sc`). Without
# covariates it is the 2 x 2 analysis of the posttests, or, with several
# treatments, their analysis by condition and pretest; it is that of the
# participants analyzed when a participant with a posttest was left out, as
# one dropped for a missing pretest is. With covariates it is not an
# analysis of the posttests alone. fit_solomon_mmrm(), whose element has no
# `link`, fits a mixed model.
.comparator_phrase <- function(sc) {
  if (is.null(sc$link)) {
    return("the same mixed model without the pretest, with one covariance for all four groups")
  }
  if (length(sc$covariates)) return(paste("adjusted for the", .covariate_word(sc)))
  g <- sc$groups
  left_out <- sum(g$n) - sum(g$analyzed) > sum(g$posttest_missing)
  paste0(if (nrow(sc$arms) > 2L) {
    "the analysis of the posttests by condition and pretest"
  } else {
    "the 2 x 2 analysis of the posttests"
  }, if (left_out) ", among the participants analyzed" else "")
}

.covariate_word <- function(sc) if (length(sc$covariates) == 1L) "covariate" else "covariates"

# The comparator's name in the labels of tables, captions, and results: the
# 2 x 2 contrast, unless the model has covariates.
.comparator_label <- function(covariates) {
  if (covariates) "unadjusted for the pretest" else "unadjusted 2 x 2"
}

# The end of a statement of what the adjusted and the unadjusted test
# assume, from `sensitization_check` (`sc`). The unpretested groups' losses
# cannot be checked against a pretest, so the data cannot tell which
# assumption holds. When no unpretested participant was lost, random
# assignment balances the unpretested groups, if the data hold everyone
# randomized, as .no_loss_text() says of the pretest effects; what the
# adjusted test assumes of the pretested groups' losses remains (see "Which
# test is right" in ?fit_solomon_glm). Those losses may depend on whatever
# the model accounts for: its covariates, its exposure, and in the mixed
# model of fit_solomon_mmrm(), whose element has no `link` or `family`, the
# posttests observed. `lead` joins the first form to the statement; `tests` names the
# two, `also` begins the clause on the first, and `lost` is what a
# participant lacks, for marginal_solomon(), whose unadjusted contrasts,
# those of the observed proportions or rates, adjust for no covariate
# (`unadjusted_given = FALSE`). That the losses depend at most on these is
# assumed, not enough: the model has one slope for each covariate, and a
# covariate related to the pretest has another slope given the pretest than
# without it, so the adjustment for a loss that depends on such a covariate
# is off (the same help section). For a design that report_solomon() is told
# was not randomized (`assignment`), complete unpretested groups say
# nothing of their balance: a comparison of groups without a pretest is
# open to selection bias, and without random assignment it remains suspect
# (Campbell, 1957, p. 305).
.which_holds <- function(sc, lead = ". The", tests = c("adjusted test", "unadjusted test"),
                         also = "it also assumes", lost = "a posttest",
                         unadjusted_given = TRUE) {
  if (!isTRUE(sc$unpretested_complete) || identical(sc$assignment, "nonrandom")) {
    return(paste(lead, "data cannot tell which holds (Campbell, 1957, p. 305)."))
  }
  given <- c(if (length(sc$covariates)) paste("the", .covariate_word(sc)),
             if (is.null(sc$family)) "the observed posttests")
  sprintf(paste(
    ". No unpretested participant in the data lacks %s: if the data hold everyone",
    "randomized to those groups, random assignment gives the %s that balance; %s that the",
    "pretested groups' losses depended at most on %s, and the",
    "assumption of the %s holds only if those losses were unrelated to baseline%s."
  ), lost, tests[1], also, .series_and(
    c("the pretest", given, if (isTRUE(sc$exposure)) "the exposure", "the arm")), tests[2],
  if (unadjusted_given && length(given)) paste0(", given ", .series_and(given)) else "")
}

# How many pretested participants with a posttest a fit, its summary, or a
# marginal_solomon() result leaves out for a missing pretest: under
# missing_pretest = "drop", those who lack only the pretest and those who
# lack a covariate (issue #193) or the exposure (issue #206) as well, whom
# the warning on missing pretests counts too; for fit_solomon_mmrm(), which
# always leaves them out, those with a posttest at some occasion. They are
# out of the unadjusted Pretest x Treatment as well, which has no pretest
# to account for their absence.
.n_dropped_for_pretest <- function(x) {
  if (inherits(x, "solomon_mmrm")) {
    g <- x$sensitization_check$groups
    g <- g[g$pretested == 1L, , drop = FALSE]
    return(sum(g$n - g$analyzed - g$posttest_missing))
  }
  if (!identical(x$missing_pretest, "drop")) return(0L)
  sum(x$n_missing_pretest) + sum(.n_lacks_besides(x))
}

# Of those participants, how many lack a covariate (issue #193) or the
# exposure (issue #206) besides the pretest, each counted once: one who
# lacks both of these is counted with the exposure
# (.missing_pretest_exposure_rows()), and .n_lacks_all_three() says how many
# do. Named by what they lack, without the zeros.
.n_lacks_besides <- function(x) {
  n <- c("a covariate" = length(x$missing_pretest_covariate_rows),
         "the exposure" = length(x$missing_pretest_exposure_rows))
  n[n > 0L]
}

# What the unadjusted contrast assumes of those `n` participants, as a
# clause that follows its other assumption; "" when there is none.
# `outcome` words the posttest.
.dropped_assumption <- function(n, outcome = "posttest") {
  if (n == 0L) return("")
  one <- n == 1L
  sprintf(paste0(", and that the %s dropped for a missing pretest would have had the same mean ",
                 "%s as the others of %s pretested group"),
          if (one) "participant" else paste(n, "participants"), outcome,
          if (one) "that" else "their")
}

# Whether the rates of the model without the pretest are the observed ones
# (events over exposure), from `sensitization_check` (`sc`): with an
# exposure, the score equations of a Poisson or quasi-Poisson fit without
# covariates give each group's observed rate, and those of the other
# families weight participants with different exposures otherwise. TRUE
# without an exposure, where each group's mean is the observed one.
.observed_rates <- function(sc) {
  !isTRUE(sc$exposure) || sc$family %in% c("poisson", "quasipoisson")
}

# The words of the reason why an interval for I is not given, for a row
# `r` of a `gap` table whose interval is missing: the standard error of b
# is undefined (under HC3, at leverage 1; issue #173), or a selection shift
# has none, because an arm has a single observed pretest.
.bias_interval_missing <- function(r) {
  if (!is.finite(r$slope_se)) {
    "the standard error of b is undefined"
  } else {
    "a selection shift has no standard error, because an arm has a single observed pretest"
  }
}

# The reference size of attrition bias printed beside I: the What Works
# Clearinghouse (2022, p. 40) counts 0.05 SD or more as high attrition.
.wwc_attrition_bias <- 0.05

# The unadjusted comparator of a fit_solomon_glm() fit: the model `fml`
# (the fit's model without the pretest and the indicator of a missing
# pretest) fitted to `data`, the fit's data with its covariates
# standardized (`scaling$data`), restricted to the rows the fit analyzed
# (`in_model`). Its covariance follows the main fit's rules, so that it is
# that of fit_solomon_glm() without `y_pre` on the same participants: HC3
# from sandwich, or from the QR decomposition with a numeric covariate or a
# participant at leverage 1 (.hc3_vcov(), .hc3_leverage()); CR2 from a
# complete-case refit, in an orthonormal basis with a numeric covariate
# (.cr2_basis()); or model-based. Returns the fit, the refit for CR2
# (`fit_cr`), the covariance `V`, `hc3`, `cr2_basis`, the reference degrees
# of freedom `df_model`, and the warnings the fit gave, held; or, when the
# fit fails, `error`, the message.
.sensitization_comparator <- function(fml, data, in_model, family, negbin, robust, cluster,
                                      numeric_covariates) {
  data$y[!in_model] <- NA
  held <- tryCatch(.record_warnings(.fit_model(fml, data, family, negbin)),
                   error = function(e) e)
  if (inherits(held, "error")) return(list(error = conditionMessage(held)))
  fit <- held$value
  used <- rep(TRUE, nrow(data))
  if (!is.null(fit$na.action)) used[fit$na.action] <- FALSE
  fit_cr <- fit
  cr2_basis <- NULL
  hc3 <- NULL
  V <- tryCatch({
    if (robust == "HC3") {
      hc3 <- .hc3_leverage(fit, used)
      if (numeric_covariates || !is.null(hc3)) .hc3_vcov(fit) else
        sandwich::vcovHC(fit, type = "HC3")
    } else if (robust == "CR2") {
      cluster_fit <- cluster[used]
      fit_cr <- stats::glm(fml, data = data[used, , drop = FALSE], family = family)
      if (numeric_covariates) cr2_basis <- .cr2_basis(fit_cr, cluster_fit)
      if (is.null(cr2_basis)) {
        clubSandwich::vcovCR(fit_cr, cluster = cluster_fit, type = "CR2")
      } else {
        .cr2_standardized_vcov(cr2_basis, names(stats::coef(fit_cr)))
      }
    } else {
      stats::vcov(fit)
    }
  }, error = function(e) e)
  if (inherits(V, "error")) return(list(error = conditionMessage(V), warnings = held$warnings))
  list(fit = fit, fit_cr = fit_cr, V = V, hc3 = hc3, cr2_basis = cr2_basis,
       df_model = if (.fixed_dispersion(stats::family(fit))) Inf else stats::df.residual(fit),
       warnings = held$warnings)
}

# The warnings of the main fit (`first`) and of its comparator (`second`),
# each signalled once: a warning of the comparator with the class and the
# message of one already held is left out.
.merge_warnings <- function(first, second) {
  key <- function(w) paste(paste(class(w), collapse = "/"), conditionMessage(w))
  seen <- vapply(first, key, "")
  for (w in second) {
    k <- key(w)
    if (!k %in% seen) {
      first[[length(first) + 1L]] <- w
      seen <- c(seen, k)
    }
  }
  first
}

# One contrast `L` (a vector over the comparator's coefficients) of the
# comparator `cmp` (.sensitization_comparator()), computed as
# fit_solomon_glm() computes a contrast of a fit without a pretest: its
# estimate, standard error, statistic, p-value, degrees of freedom,
# interval, and the variance added (0). A contrast that depends on a
# participant at leverage 1 has no HC3 standard error (issue #173).
.comparator_contrast <- function(cmp, L, robust, conf_level) {
  cf <- stats::coef(cmp$fit)
  Lm <- matrix(L, nrow = 1)
  est <- as.numeric(Lm %*% cf)
  dfc <- if (robust == "CR2") .cr2_df(Lm, cmp$fit_cr, cmp$V, cmp$cr2_basis) else cmp$df_model
  adj <- .center_adjusted(L, cf, cmp$V, NULL, robust, dfc)
  if (.hc3_undefined(cmp$hc3, L)) adj[c("variance", "added")] <- list(NA_real_, NA_real_)
  se <- sqrt(adj$variance)
  dfc <- adj$df
  z <- est / se
  p <- 2 * stats::pt(-abs(z), df = dfc)
  ci <- .wald_ci(est, se, dfc, conf_level)
  c(estimate = est, std.error = se, statistic = z, p.value = p, df = dfc,
    conf.low = unname(ci[, "conf.low"]), conf.high = unname(ci[, "conf.high"]),
    added = adj$added)
}

# The rows of an effects table for the contrasts `Ls` (a list of vectors
# over the comparator's coefficients) of the comparator `cmp`, labeled
# `contrast`, with `keys` (a named list of columns that index the rows,
# such as `comparison`) before them. A failed comparator gives NA.
.comparator_rows <- function(cmp, Ls, contrast, robust, conf_level, keys = list()) {
  rows <- lapply(Ls, function(L) {
    if (!is.null(cmp$error)) {
      return(c(estimate = NA_real_, std.error = NA_real_, statistic = NA_real_,
               p.value = NA_real_, df = NA_real_, conf.low = NA_real_, conf.high = NA_real_))
    }
    .comparator_contrast(cmp, L, robust, conf_level)
  })
  value <- function(name) vapply(rows, function(r) unname(r[[name]]), numeric(1))
  out <- data.frame(contrast = contrast, estimate = value("estimate"),
                    std.error = value("std.error"), statistic = value("statistic"),
                    df = value("df"), p.value = value("p.value"), conf.low = value("conf.low"),
                    conf.high = value("conf.high"), stringsAsFactors = FALSE)
  for (name in names(keys)) out[[name]] <- keys[[name]]
  .effects_table(out, keys = names(keys))
}

# The positions of the comparator's coefficients among those of the main
# fit (`cn`): every term but the pretest and the indicator of a missing
# pretest, in the same order.
.comparator_terms <- function(cn) !cn %in% c("pre_obs", .missing_pretest_column)

# The selection shift of each pretested arm (issue #143): the mean pretest
# of the pretested participants the fit analyzed (`analyzed`, with a
# pretest) minus the mean of every observed pretest in that arm, with the
# standard error of its influence function,
#   R_i (x_i - mean_analyzed) N / n - (x_i - mean_all),
# over the N participants with a pretest, n of them analyzed (Stefanski &
# Boos, 2002), as .missing_pretest_scores() computes it for
# check_solomon_missing(). An arm that lost no one has a shift of exactly
# 0, with no sampling error. One row for each condition in `levels`.
.selection_shifts <- function(y_pre, pretested, condition, levels, analyzed) {
  rows <- lapply(levels, function(l) {
    member <- pretested %in% 1L & condition %in% l & !is.na(y_pre)
    r <- analyzed[member]
    x <- y_pre[member]
    N <- length(x)
    n <- sum(r)
    se <- NA_real_
    if (n > 0L && N > 1L) {
      influence <- r * (x - mean(x[r])) * N / n - (x - mean(x))
      se <- sqrt(sum(influence^2) / (N * (N - 1)))
    }
    data.frame(condition = l, n_all = N, mean_all = if (N) mean(x) else NA_real_,
               n_analyzed = n, mean_analyzed = if (n) mean(x[r]) else NA_real_,
               stringsAsFactors = FALSE, shift_se = se)
  })
  out <- do.call(rbind, rows)
  out$shift <- out$mean_analyzed - out$mean_all
  out <- out[c("condition", "n_all", "mean_all", "n_analyzed", "mean_analyzed", "shift",
               "shift_se")]
  rownames(out) <- NULL
  out
}

# The pretested arms whose selection shift cannot be estimated, so that no
# shift, split, or I is given for them rather than a misleading 0 (the
# decision record on issue #143, section 5). `dropout` marks the pretested
# participants without a posttest (in fit_solomon_mmrm(), without any),
# `has_pretest` those with a pretest, and `missing` whether a posttest is
# missing anywhere. Two cases:
# - "no_pretested_dropouts": posttests are missing, but no pretested
#   participant without a posttest is in the data, as when the dropouts'
#   rows were removed; no arm's shift can then be estimated;
# - "dropouts_without_pretest": in an arm, pretested participants lost their
#   posttest, but none of them has a pretest, so the data say nothing of
#   their pretests, and the arm's shift, computed from the others alone,
#   would be 0.
# An arm that lost no pretested participant while another did keeps its
# shift of 0. Returns `unknown`, one logical for each condition in
# `levels`, and `reason`, NULL when every shift can be estimated.
.shift_unknown <- function(dropout, has_pretest, condition, levels, missing) {
  if (missing && !any(dropout)) {
    return(list(unknown = rep(TRUE, length(levels)), reason = "no_pretested_dropouts"))
  }
  unknown <- vapply(levels, function(l) {
    lost <- dropout & condition %in% l
    any(lost) && !any(lost & has_pretest)
  }, logical(1), USE.NAMES = FALSE)
  list(unknown = unknown, reason = if (any(unknown)) "dropouts_without_pretest")
}

# The losses by group, by treatment condition, and by pretest condition, in
# counts and shares, as the decision record on issue #143 asks of the print
# (section 5, "What is reported"; ICH, 1998, sec. 7.1): "<what> by group:
# pretested treated 12 of 50 (24%), ...; by treatment arm: ...; by pretest
# condition: ...". `groups` is the element's table (`condition`,
# `pretested`, `n`, `posttest_missing`), `name` gives each condition's
# printed name, and `conditions` the conditions in the order printed.
# character(0) when nothing is missing.
.sensitization_losses <- function(groups, name, conditions, what = "Posttests missing") {
  if (is.null(groups) || is.null(groups$posttest_missing) || !sum(groups$posttest_missing)) {
    return(character(0))
  }
  count <- function(missing, n) {
    ifelse(n > 0L, sprintf("%d of %d (%s)", missing, n, .pct(missing / n, 0L)),
           sprintf("%d of 0", missing))
  }
  g <- groups[order(-groups$pretested, match(groups$condition, conditions)), , drop = FALSE]
  g <- g[g$n > 0L, , drop = FALSE]
  pretest_name <- ifelse(g$pretested == 1L, "pretested", "unpretested")
  by_group <- sprintf("%s %s %s", pretest_name, name(g$condition),
                      count(g$posttest_missing, g$n))
  sums <- function(by, levels) {
    vapply(levels, function(l) {
      r <- by == l
      count(sum(g$posttest_missing[r]), sum(g$n[r]))
    }, "", USE.NAMES = FALSE)
  }
  arms <- conditions[conditions %in% g$condition]
  by_arm <- sprintf("%s %s", name(arms), sums(g$condition, arms))
  by_pretest <- sprintf("%s %s", c("pretested", "unpretested"), sums(g$pretested, c(1L, 0L)))
  sprintf("%s by group: %s; by treatment arm: %s; by pretest condition: %s.", what,
          paste(by_group, collapse = ", "), paste(by_arm, collapse = ", "),
          paste(by_pretest, collapse = ", "))
}

# A weighted sum over the conditions that leaves out the conditions with
# weight 0, whose values may be missing.
.weighted_sum <- function(w, v) {
  keep <- w != 0
  sum(w[keep] * v[keep])
}

# The two conditions a comparison compares, when its weights are +1 on one
# condition and -1 on another, as c(plus, minus); NULL otherwise.
.comparison_pair <- function(w) {
  if (sum(w != 0) == 2L && sum(w == 1) == 1L && sum(w == -1) == 1L) {
    c(names(w)[w == 1], names(w)[w == -1])
  } else {
    NULL
  }
}

# The pooled within-cell standard deviation of the posttest among the
# participants analyzed, over the cells of condition and pretest.
.pooled_cell_sd <- function(y, condition, pretested) {
  cell <- paste(condition, pretested)
  ss <- sum(stats::ave(y, cell, FUN = function(v) (v - mean(v))^2))
  df <- length(y) - length(unique(cell))
  if (df > 0) sqrt(ss / df) else NA_real_
}

# The element `sensitization_check` of a fit of fit_solomon_glm(), one or
# several treatments (issue #143). Arguments:
# - `contrast`: the primary contrast, "adjusted" or "unadjusted"
#   (`sensitization_contrast`);
# - `adjusted`, `unadjusted`: the Pretest x Treatment rows of each
#   comparison, effects-table columns;
# - `weights`: the weights of the comparisons over the conditions, one row
#   for each comparison, the control first; `levels` the conditions, the
#   control first; `condition` each participant's condition;
# - `df`: the fit's data; `in_model` its rows in the model; `kept` the
#   pretested participants kept without a pretest by the indicator, and
#   `indicator` whether the model has the indicator;
# - `y_pre`: the pretest as given; `fit`, `vcovM`, `hc3`, and `scaling` the
#   fit the inference came from, its covariance, its participants at
#   leverage 1, and its scaling (.covariate_scaling()); `cmp` the
#   comparator (.sensitization_comparator()) and `L_cmp` the comparator's
#   Pretest x Treatment contrast of each comparison;
# - `pretest_mean`: the center; `robust`, `conf_level`, and `covariates`
#   (the covariates' names) as in the fit; `raw_pretest`: the comparator's
#   pretest effects.
# Returns a list:
# - `contrast`: the primary contrast;
# - `estimates`: both Pretest x Treatment rows of each comparison, with
#   `analysis` ("adjusted" or "unadjusted") and `primary`;
# - `weights`: the weights of the comparisons over the conditions;
# - `gap`: for the linear model only (NULL otherwise), one row for each
#   comparison: `gap` (adjusted minus unadjusted), `slope` and `slope_se`
#   (b and its standard error under the fit's covariance, in pretest
#   units), `pretest_difference` (the factor of -b), `indicator_part` (the
#   term of the indicator of a missing pretest; NA without it),
#   `randomization` and `selection` (the split of the pretest difference),
#   `bias` (I), `bias_se_fixed`, `bias_conf_low_fixed`,
#   `bias_conf_high_fixed` (I-fixed: b treated as fixed), `bias_se_delta`,
#   `bias_conf_low_delta`, `bias_conf_high_delta` (I-delta: b's variance
#   added), `sd_posttest` (the pooled within-cell SD of the posttest),
#   `bias_sd` (I in its units), and `g`, `g_conf_low`, `g_conf_high`
#   (Hedges' g of the pretests of the pretested participants analyzed,
#   between the two conditions compared);
# - `arms`: the selection shift of each pretested arm (.selection_shifts()),
#   NA where it cannot be estimated (.shift_unknown());
# - `groups`: each group's participants, those analyzed, and those without
#   a posttest (`posttest_missing`);
# - `tests`: Fisher's test of loss by treatment condition
#   (`loss_by_condition`, .loss_by_level_test()) and the Wald test of equal
#   shifts (`equal_shifts`, .shift_test()), descriptive;
# - `raw_pretest_effects`: the comparator's pretest effects, whose
#   difference is the unadjusted Pretest x Treatment;
# - `missing`: whether a posttest is missing;
# - `bias_reason`: NULL, or why I is not given: "link" (not the linear
#   model), "covariates", "indicator", "no_pretested_dropouts" (no
#   pretested participant without a posttest is in the data, while
#   posttests are missing elsewhere), or "dropouts_without_pretest" (in an
#   arm, every pretested participant without a posttest lacks a pretest;
#   I is then not given for the comparisons that weight that arm);
# - `interval_reason`: NULL, or "CR2" when the intervals for I are not
#   given because the fit is clustered;
# - `unpretested_complete`: whether every unpretested participant is in the
#   model (.which_holds());
# - `covariates` (the names of the model's covariates), `indicator` (whether
#   the fit has the indicator of a missing pretest), and `exposure` (whether
#   it has an exposure), which say what the comparator adjusts for and
#   leaves out;
# - `family`, `link`, `robust`, `conf_level`, and `comparator_error` (the
#   message of a failed comparator, or NULL).
.sensitization_check <- function(contrast, adjusted, unadjusted, weights, levels, condition, df,
                                 in_model, kept, indicator, y_pre, fit, vcovM, hc3, scaling, cmp,
                                 L_cmp, pretest_mean, robust, conf_level, covariates,
                                 raw_pretest) {
  comparisons <- rownames(weights)
  known <- !is.na(condition) & !is.na(df$pretested)
  lost <- known & is.na(df$y)
  pretested <- df$pretested %in% 1L
  analyzed <- in_model & pretested & !kept
  both <- rbind(
    data.frame(comparison = comparisons, analysis = "adjusted", adjusted,
               stringsAsFactors = FALSE),
    data.frame(comparison = comparisons, analysis = "unadjusted", unadjusted,
               stringsAsFactors = FALSE)
  )
  both$primary <- both$analysis == contrast
  estimates <- .effects_table(both, keys = c("comparison", "analysis"))

  missing <- any(lost)
  arms <- .selection_shifts(y_pre, df$pretested, condition, levels, analyzed)
  # An arm whose shift cannot be estimated gets NA, not a misleading 0.
  unknown <- .shift_unknown(lost & pretested, !is.na(y_pre), condition, levels, missing)
  arms$shift[unknown$unknown] <- NA_real_
  arms$shift_se[unknown$unknown] <- NA_real_
  groups <- expand.grid(pretested = c(1L, 0L), condition = levels, stringsAsFactors = FALSE)
  groups <- groups[c("condition", "pretested")]
  count <- function(rows) {
    mapply(function(l, p) sum(rows & condition %in% l & df$pretested %in% p),
           groups$condition, groups$pretested, USE.NAMES = FALSE)
  }
  groups$n <- count(known)
  groups$analyzed <- count(in_model)
  groups$posttest_missing <- count(lost)
  rownames(groups) <- NULL
  loss_table <- table(factor(condition[known], levels = levels),
                      factor(lost[known], levels = c(FALSE, TRUE)))
  loss <- if (any(lost) && sum(rowSums(loss_table) > 0) >= 2L) {
    .loss_by_level_test(loss_table[rowSums(loss_table) > 0, , drop = FALSE])
  } else {
    structure(NA_real_, test = NA_character_)
  }
  tests <- list(
    loss_by_condition = c(p.value = as.numeric(loss)),
    loss_by_condition_test = attr(loss, "test"),
    equal_shifts = .shift_test(arms$shift, arms$shift_se)
  )

  family <- stats::family(fit)
  linear <- identical(family$family, "gaussian") && identical(family$link, "identity")
  reason <- NULL
  interval_reason <- if (robust == "CR2") "CR2"
  gap <- NULL
  if (!linear) {
    reason <- "link"
  } else {
    cf <- stats::coef(fit)
    at_b <- which(names(cf) == "pre_obs")
    scale <- .pretest_scale(scaling)
    slope <- cf[[at_b]] / scale
    L_b <- numeric(length(cf))
    L_b[at_b] <- 1
    v_b <- as.numeric(as.matrix(vcovM)[at_b, at_b])
    if (.hc3_undefined(hc3, L_b)) v_b <- NA_real_
    slope_se <- sqrt(v_b) / scale
    gap_value <- adjusted$estimate - unadjusted$estimate
    mean_by <- function(rows) {
      vapply(levels, function(l) {
        r <- rows & condition %in% l
        if (any(r)) mean(y_pre[r]) else NA_real_
      }, numeric(1))
    }
    xbar <- mean_by(analyzed)
    with_covariates <- length(covariates) > 0L
    indicator_part <- rep(NA_real_, length(comparisons))
    if (!with_covariates) {
      if (indicator) {
        share <- vapply(levels, function(l) {
          r <- in_model & pretested & condition %in% l
          sum(r & !kept) / sum(r)
        }, numeric(1))
        difference <- apply(weights, 1, .weighted_sum, v = share * (xbar - pretest_mean))
        gamma <- cf[[.missing_pretest_column]]
        indicator_part <- -gamma * apply(weights, 1, .weighted_sum, v = 1 - share)
      } else {
        difference <- apply(weights, 1, .weighted_sum, v = xbar)
      }
    } else {
      # The omitted-variable identity: the Pretest x Treatment coefficient
      # of a regression of each omitted column on the comparator's terms,
      # over the participants analyzed.
      X <- stats::model.matrix(cmp$fit)
      rows <- !is.na(stats::residuals(cmp$fit))
      Q <- qr(X)
      omitted <- function(v) {
        b <- qr.coef(Q, v[rows])
        vapply(L_cmp, function(L) .weighted_sum(L, b), numeric(1))
      }
      difference <- omitted(scaling$data$pre_obs) * scale
      if (indicator) {
        indicator_part <- -cf[[.missing_pretest_column]] * omitted(df[[.missing_pretest_column]])
      }
    }
    randomization <- apply(weights, 1, .weighted_sum, v = arms$mean_all)
    selection <- apply(weights, 1, .weighted_sum, v = arms$shift)
    se_selection <- sqrt(apply(weights^2, 1, .weighted_sum, v = arms$shift_se^2))
    # The comparisons with no split and no I: every one with covariates,
    # with the indicator, or without the pretested dropouts' rows; and
    # those that weight an arm whose dropouts all lack a pretest.
    blocked <- apply(weights, 1, function(w) any(unknown$unknown[w != 0]))
    if (with_covariates) {
      reason <- "covariates"
    } else if (indicator) {
      reason <- "indicator"
    } else if (any(blocked)) {
      reason <- unknown$reason
    }
    if (!is.null(reason) && reason != "dropouts_without_pretest") blocked[] <- TRUE
    randomization[blocked] <- NA_real_
    selection[blocked] <- NA_real_
    bias <- -slope * selection
    se_fixed <- abs(slope) * se_selection
    se_delta <- sqrt(se_fixed^2 + selection^2 * slope_se^2)
    if (!is.finite(slope_se) || !is.null(interval_reason)) {
      se_fixed[] <- NA_real_
      se_delta[] <- NA_real_
    }
    se_fixed[blocked] <- NA_real_
    se_delta[blocked] <- NA_real_
    z <- stats::qnorm(1 - (1 - conf_level) / 2)
    sd_posttest <- .pooled_cell_sd(df$y[in_model], condition[in_model], df$pretested[in_model])
    g <- lapply(comparisons, function(cmp_name) {
      pair <- .comparison_pair(weights[cmp_name, ])
      none <- c(lower = NA_real_, g = NA_real_, upper = NA_real_)
      if (is.null(pair)) return(none)
      a <- y_pre[analyzed & condition %in% pair[1]]
      b <- y_pre[analyzed & condition %in% pair[2]]
      if (length(a) < 2L || length(b) < 2L) return(none)
      out <- tryCatch(hedges_g_ci(mean(a), mean(b), stats::sd(a), stats::sd(b), length(a),
                                  length(b), conf = conf_level),
                      error = function(e) none)
      if (!all(is.finite(out[c("g")]))) none else out
    })
    gap <- data.frame(
      comparison = comparisons,
      gap = gap_value,
      slope = slope,
      slope_se = slope_se,
      pretest_difference = unname(difference),
      indicator_part = unname(indicator_part),
      randomization = unname(randomization),
      selection = unname(selection),
      bias = unname(bias),
      bias_se_fixed = unname(se_fixed),
      bias_conf_low_fixed = unname(bias - z * se_fixed),
      bias_conf_high_fixed = unname(bias + z * se_fixed),
      bias_se_delta = unname(se_delta),
      bias_conf_low_delta = unname(bias - z * se_delta),
      bias_conf_high_delta = unname(bias + z * se_delta),
      sd_posttest = sd_posttest,
      bias_sd = unname(bias / sd_posttest),
      g = vapply(g, function(v) unname(v[["g"]]), numeric(1)),
      g_conf_low = vapply(g, function(v) unname(v[["lower"]]), numeric(1)),
      g_conf_high = vapply(g, function(v) unname(v[["upper"]]), numeric(1)),
      stringsAsFactors = FALSE
    )
    rownames(gap) <- NULL
  }
  list(
    contrast = contrast,
    estimates = estimates,
    weights = weights,
    gap = gap,
    arms = arms,
    groups = groups,
    tests = tests,
    raw_pretest_effects = raw_pretest,
    missing = missing,
    bias_reason = reason,
    interval_reason = interval_reason,
    unpretested_complete = with(groups[groups$pretested == 0L, ], all(analyzed == n)),
    covariates = .covariate_names(df, covariates),
    indicator = indicator,
    exposure = "log_exposure" %in% names(df),
    family = family$family,
    link = family$link,
    robust = robust,
    conf_level = conf_level,
    comparator_error = cmp$error
  )
}

# Stop when `sensitization_contrast = "unadjusted"` is asked of a fit whose
# link compares unlike quantities: on the logit link the log odds ratio is
# noncollapsible, so the adjusted and unadjusted contrasts estimate
# different things (Daniel et al., 2021), and the comparison belongs on the
# scales of marginal_solomon() (European Medicines Agency, 2015, sec. 7.5).
# The unadjusted contrast can be primary on the identity and log links.
.check_sensitization_contrast <- function(contrast, link, y_pre) {
  if (contrast != "unadjusted" || is.null(y_pre) || link %in% c("identity", "log")) {
    return(invisible(NULL))
  }
  stop(structure(
    class = c("solomonR_sensitization_contrast_error", "error", "condition"),
    list(message = paste0(
      "`sensitization_contrast = \"unadjusted\"` needs the identity or the log link. On the ",
      link, " link the adjusted and unadjusted Pretest x Treatment contrasts estimate different ",
      "quantities", if (link == "logit") {
        paste0(
          ", because the odds ratio is noncollapsible; compare them on the risk scales of ",
          "marginal_solomon(), which takes the fit of a four-group design with ",
          "family = binomial()."
        )
      } else {
        "."
      }
    ), call = NULL)
  ))
}

# Where both Pretest x Treatment contrasts can be compared, for a fit of
# family `family` on a link other than the identity, log, and logit links,
# on which the two estimate different quantities: on the identity and log
# links of the same family, and, for a binary outcome, on the risk scales
# of marginal_solomon(), which takes fits of binomial() on the logit link,
# with one treatment and a control (`several`: the fit has more).
.noncollapsible_pointer <- function(family, several = FALSE) {
  if (family %in% c("binomial", "quasibinomial")) {
    paste0("the identity and log links give both, and marginal_solomon(), on a ",
           if (family == "binomial") "fit" else "binomial() fit", " with the logit link",
           if (several) " to one treatment and the control",
           ", compares them on the risk scales")
  } else {
    "the identity and log links give both"
  }
}

# Stop when the comparator failed and `sensitization_contrast =
# "unadjusted"` asks for its Pretest x Treatment as the primary contrast.
# Otherwise a failed comparator leaves its rows NA, with its message in
# `sensitization_check$comparator_error`.
.stop_comparator_failed <- function(cmp, contrast) {
  if (is.null(cmp$error) || contrast != "unadjusted") return(invisible(NULL))
  stop("The fit without the pretest, whose Pretest x Treatment is the primary contrast ",
       "under `sensitization_contrast = \"unadjusted\"`, failed: ", cmp$error, call. = FALSE)
}

# The row `row` of an effects table with the comparator's contrast `L` in
# its columns: the estimate and its inference, and the Wald R-squared,
# computed from the comparator as for a fit without a pretest.
.unadjusted_effect_row <- function(row, cmp, L, robust, conf_level) {
  u <- .comparator_contrast(cmp, L, robust, conf_level)
  r2 <- contrast_r2_ci(cmp$fit, L, cmp$V, conf_level, robust == "none",
                       added_variance = u[["added"]])
  for (name in .solomon_effect_columns[-1]) row[[name]] <- unname(u[[name]])
  row$r2 <- r2$r2
  row$r2_lo <- r2$r2_lo
  row$r2_hi <- r2$r2_hi
  row
}

# The comparator's omnibus test of Pretest x Condition under
# `sensitization_contrast = "unadjusted"` is computed by .omnibus_row(), as
# the fit's own omnibus tests are.

# ---- Reports (issue #143) --------------------------------------------------------

# The rows of a report's table for Pretest x Treatment adjusted and
# unadjusted for the pretest: `table`, the effects table, with each row of
# `other` (rows in the columns of `sensitization_check$estimates`: `keys`,
# `analysis`, `contrast`, and the effects columns) after the row of
# `table` with the same keys and contrast, labeled "<contrast>,
# <analysis>", as in "Pretest x Treatment, unadjusted". Other columns of
# `table` are NA in the added rows.
.report_add_rows <- function(table, other, keys = character()) {
  if (is.null(other) || !nrow(other)) return(table)
  rows <- lapply(seq_len(nrow(table)), function(i) {
    r <- table[i, , drop = FALSE]
    hit <- other$contrast == r$contrast
    for (k in keys) hit <- hit & other[[k]] == r[[k]]
    if (!any(hit)) return(r)
    o <- other[which(hit)[1], , drop = FALSE]
    added <- r
    added[setdiff(names(added), keys)] <- NA
    added$contrast <- paste0(o$contrast, ", ", o$analysis)
    for (name in intersect(.solomon_effect_columns[-1], names(added))) added[[name]] <- o[[name]]
    rbind(r, added)
  })
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The report's table of a fit of fit_solomon_glm() or fit_solomon_mmrm()
# with `sensitization_check` (`sc`): the other Pretest x Treatment (the
# unadjusted one when the adjusted one is primary, and the reverse) after
# each Pretest x Treatment row (issue #143). A fit on the logit link gets
# no unadjusted row, as its print gives none. `table` unchanged without
# `sc`.
.report_sensitization_table <- function(table, sc, keys = character()) {
  if (is.null(sc) || (!is.null(sc$link) && !sc$link %in% c("identity", "log"))) return(table)
  .report_add_rows(table, sc$estimates[!sc$estimates$primary, , drop = FALSE], keys)
}

# The report's sentences on Pretest x Treatment adjusted and unadjusted for
# the pretest (issue #143): the contrast that is not primary, which the
# reporting guidance asks for beside the adjusted one (Moher et al., 2010,
# item 18); and, when a posttest is missing and the two disagree as
# .disagreement_kind() defines it (an interval that excludes 0 for one
# only, or estimates of opposite sign), the disagreement and that no
# verdict on sensitization follows from either test alone, as the report
# says for the two pretest centers (issue #135). On the logit link, where
# the two estimate different quantities, the sentence says so. `phrase`
# gives, for a row of the estimates, the phrase that places it ("for A
# relative to Control", "at occasion 2"), or NULL; `dropped` is the number
# left out for a missing pretest (.n_dropped_for_pretest()). character(0)
# without `sc`.
#
# Without random assignment (`sc$assignment`, which report_solomon() sets
# from `design$assignment`), equal losses do not make the two pretest
# conditions of an arm alike, because they can have differed from the
# start. With m_tp the mean baseline of the completers of arm t and pretest
# condition p, and an outcome that rises by g per unit of baseline, the
# unadjusted contrast is off by
#   g [(m_T1 - m_T0) - (m_C1 - m_C0)],
# which is 0 when the completers of both conditions of each arm are alike
# on baseline. Random assignment reduces that to equal losses. The adjusted
# contrast then needs more than balanced unpretested groups, too: the
# pretest and the covariates must account for whatever else the completers
# of the pretested groups differ in. If these start d apart on a trait on
# which the outcome rises by g per unit, and the pretest measures it with
# reliability r, the trait's mean given the pretest differs by (1 - r) d
# between the arms, and the adjusted contrast is off by g (1 - r) d.
.report_sensitization_sentences <- function(sc, level, digits, md, phrase = function(r) NULL,
                                            adjust = "none", dropped = 0L) {
  if (is.null(sc)) return(character(0))
  if (!is.null(sc$link) && !sc$link %in% c("identity", "log")) {
    if (identical(sc$link, "logit")) {
      return(paste0(
        "The Pretest x Treatment interaction unadjusted for the pretest is not reported on the ",
        sc$link, " link, where the adjusted and unadjusted log odds ratios estimate different ",
        "quantities (Daniel et al., 2021)", if (identical(sc$family, "binomial")) {
          paste0("; marginal_solomon() compares them on the risk scales",
                 if (nrow(sc$arms) > 2L) ", for one treatment and the control at a time" else "")
        } else {
          ""
        }, "."
      ))
    }
    return(paste0(
      "The Pretest x Treatment interaction unadjusted for the pretest is not reported on the ",
      sc$link, " link, where the contrasts adjusted and unadjusted for the pretest estimate ",
      "different quantities whenever the pretest predicts the outcome (Daniel et al., 2021); ",
      .noncollapsible_pointer(sc$family, nrow(sc$arms) > 2L), "."
    ))
  }
  e <- sc$estimates
  other <- e[!e$primary, , drop = FALSE]
  unadjusted_primary <- identical(sc$contrast, "unadjusted")
  lead <- if (unadjusted_primary) {
    "Adjusted for the pretest"
  } else {
    sprintf("Unadjusted for the pretest (%s)", .comparator_phrase(sc))
  }
  clauses <- vapply(seq_len(nrow(other)), function(i) {
    .effect_clause(other[i, ], level, digits, md, where = phrase(other[i, ]))
  }, "")
  scale <- if (identical(sc$link, "log")) " on the log scale" else ""
  # The clauses hold commas, so several are joined by semicolons.
  n <- length(clauses)
  listed <- if (n == 1L) clauses else
    paste0(paste(clauses[-n], collapse = "; "), "; and ", clauses[n])
  text <- sprintf("%s, the Pretest x Treatment interaction%s was %s.", lead, scale, listed)
  # The estimates of `sensitization_check` have no adjusted p-values, so,
  # when the report's method adjusts those of each contrast (`adjust`),
  # these are said not to be.
  if (n > 1L && !identical(adjust, "none")) {
    text <- paste(text, "These p-values are not adjusted for multiple comparisons.")
  }
  # With the unadjusted contrast primary, the reader is told that the
  # Pretest x Treatment reported above is neither the difference of the two
  # treatment effects nor that of the pretest effects, which come from the
  # model with the pretest.
  if (unadjusted_primary) {
    text <- paste(if (n > 1L) {
      paste("The Pretest x Treatment interactions reported above are the unadjusted contrasts,",
            "so they are not the differences between the treatment effects with and without a",
            "pretest or between the pretest effects, which come from the model adjusted for the",
            "pretest.")
    } else {
      paste("The Pretest x Treatment interaction reported above is the unadjusted contrast, so",
            "it is not the difference between the treatment effects with and without a pretest",
            "or between the pretest effects, which come from the model adjusted for the pretest.")
    }, text)
  }
  if (isTRUE(sc$missing)) {
    adjusted <- e[e$analysis == "adjusted", , drop = FALSE]
    unadjusted <- e[e$analysis == "unadjusted", , drop = FALSE]
    kind <- .disagreement_kind(adjusted, unadjusted)
    if (any(!is.na(kind))) {
      names <- vapply(seq_len(nrow(adjusted)), function(i) {
        where <- phrase(adjusted[i, ])
        paste0("the Pretest x Treatment interaction", if (!is.null(where)) paste0(" ", where) else "")
      }, "")
      nonrandom <- identical(sc$assignment, "nonrandom")
      # Both models hold the covariates, so without random assignment a
      # difference in these is no departure for either test. For the
      # adjusted test this needs a covariate with the same slope with and
      # without the pretest (see .which_holds()).
      given <- if (length(sc$covariates)) paste(", given the", .covariate_word(sc)) else ""
      alike <- if (nonrandom) {
        paste0("that, within each arm, the completers of both pretest conditions are alike on ",
               "baseline", given)
      } else {
        "that both pretest conditions lost the same kinds of participants within each arm"
      }
      # What the model adjusts the pretested groups for.
      adjusts <- c("the pretest", if (length(sc$covariates)) paste("the", .covariate_word(sc)),
                   if (isTRUE(sc$exposure)) "the exposure")
      balanced <- paste0("on baseline", if (nonrandom) {
        sprintf(paste0("%s and that %s %s for whatever else the pretested groups' completers ",
                       "differed in on baseline"), if (nzchar(given)) paste0(given, ",") else "",
                .series_and(adjusts), if (length(adjusts) > 1L) "account" else "accounts")
      })
      # The mixed model, whose element has no `family`, also accounts for
      # losses that depend on the observed posttests alone. It does not
      # adjust for a difference between the groups that these posttests show,
      # so they are not among what `given` and `adjusts` name.
      mixed <- if (nonrandom && is.null(sc$family)) {
        paste("In both tests, the mixed model accounts for differences between the completers",
              "that come from losses depending only on the observed posttests, so neither",
              "assumption is about these.")
      }
      text <- c(text, .disagreement_report(names, kind, level, what = "adjustment for the pretest",
                                           both = "with and without it"),
                paste("No verdict on pretest sensitization follows from either test alone: the",
                      "adjusted test assumes that the unpretested groups' completers are balanced",
                      paste0(balanced, ", and the unadjusted test"),
                      paste0(alike, .dropped_assumption(dropped),
                             .which_holds(sc, lead = if (dropped > 0L) "; the" else
                               ", and the"))), mixed)
    }
  }
  text
}

# The method sentence of a report whose primary Pretest x Treatment is the
# unadjusted contrast (`sensitization_contrast = "unadjusted"`; issue
# #143), since the method paragraph otherwise describes only the model
# adjusted for the pretest. `omnibus`: whether the result has an omnibus
# test of Pretest x Condition (several treatments), which then comes from
# the same model. character(0) otherwise.
.report_sensitization_method <- function(sc, omnibus = FALSE) {
  if (is.null(sc) || !identical(sc$contrast, "unadjusted")) return(character(0))
  plural <- length(unique(sc$estimates$comparison)) > 1L
  phrase <- .comparator_phrase(sc)
  paste0(
    "The Pretest x Treatment interaction", if (plural) "s", " named as primary",
    if (omnibus) ", and the omnibus test of the Pretest x Condition interaction,",
    " came from the same model without the pretest score",
    if (isTRUE(sc$indicator)) " and without the indicator of a missing pretest",
    ", fitted to the same participants (", if (length(sc$covariates)) {
      paste(phrase, "but not for the pretest")
    } else {
      sub("^the ", "the unadjusted ", phrase)
    }, "); the interaction", if (plural) "s",
    " adjusted for the pretest ", if (plural) "are" else "is", " reported beside ",
    if (plural) "them" else "it", " (Moher et al., 2010, item 18)."
  )
}

# The references that the sentences above cite: Moher et al. (2010) in the
# method sentence, which a report with the unadjusted contrast primary has,
# and Campbell (1957) where the two contrasts disagree (`text`, from
# .report_sensitization_sentences()).
.report_sensitization_refs <- function(sc, text) {
  if (is.null(sc)) return(character(0))
  if (!is.null(sc$link) && !sc$link %in% c("identity", "log")) return("daniel2021")
  c(if (identical(sc$contrast, "unadjusted")) "moher2010",
    if (any(grepl("Campbell, 1957", text, fixed = TRUE))) "campbell1957")
}

# The report's sentences of a marginal_solomon() result on the unadjusted 2
# x 2 contrasts (issue #143), on each scale: Pretest x Treatment and
# Treatment | pretested from the observed proportions (or rates), beside
# the standardized ones the report gives.
.report_marginal_sensitization <- function(x, digits, md) {
  sc <- x$sensitization_check
  if (is.null(sc)) return(character(0))
  e <- sc$estimates[sc$estimates$analysis == "unadjusted", , drop = FALSE]
  e$statistic <- NA_real_
  c(unlist(lapply(unique(e$scale), function(s) {
    r <- e[e$scale == s, , drop = FALSE]
    clauses <- vapply(seq_len(nrow(r)), function(i) {
      paste0(.contrast_phrase(r$contrast[i]), " was ", .effect_clause(r[i, ], x$conf_level,
                                                                       digits, md))
    }, "")
    sprintf("From the observed %s, unadjusted for the pretest%s, on the %s scale: %s.",
            if (identical(x$outcome, "count")) "rates" else "proportions",
            if (length(sc$covariates)) paste(" and the", .covariate_word(sc)) else "", tolower(s),
            .series_and(clauses))
  })), if (identical(sc$contrast, "unadjusted")) {
    # The table and the sentences before give the standardized contrast.
    paste("The analysis named the Pretest x Treatment interaction unadjusted for the pretest as",
          "primary; the interaction reported before these is standardized over the pretest.")
  })
}

# The fit without the pretest of a fit of fit_solomon_glm(), one or several
# treatments, on the participants it analyzed: the model whose Pretest x
# Treatment is the unadjusted 2 x 2 contrast, with the fit's covariates,
# family, covariance, clusters, and exposure (issue #143). perm_solomon()
# and plot_sensitization() use it when `sensitization_contrast =
# "unadjusted"` made that contrast primary. The covariates are those of
# .fit_covariates().
.unadjusted_refit <- function(fit) {
  d <- fit$data
  used <- .glm_rows_used(fit)
  y <- d$y
  y[!used] <- NA
  ngroup <- inherits(fit, "solomon_ngroup")
  covariates <- .fit_covariates(fit)
  treat <- if (ngroup) d$condition else d$treat
  control <- if (ngroup) fit$conditions$condition[fit$conditions$role == "control"]
  suppressWarnings(fit_solomon_glm(
    y, treat, d$pretested, covariates = if (length(covariates)) d[covariates],
    robust = fit$robust, cluster = fit$cluster, family = .refit_family(fit),
    exposure = if ("log_exposure" %in% names(d)) exp(d$log_exposure),
    conf_level = fit$conf_level, control = control,
    contrasts = if (ngroup) .refit_contrasts(fit) else "control",
    adjust = if (ngroup) fit$adjust else "holm"
  ))
}

# The `contrasts` of a fit with several treatments, as fit_solomon_glm()
# takes them: "control" or "pairwise" when the weights are those, and
# otherwise the weights as a named list.
.refit_contrasts <- function(fit) {
  w <- fit$weights
  conditions <- fit$conditions$condition
  control <- conditions[fit$conditions$role == "control"]
  treatments <- conditions[fit$conditions$role == "treatment"]
  for (type in c("control", "pairwise")) {
    ref <- .ngroup_weights(type, control, treatments)
    if (identical(dim(ref), dim(w)) && identical(rownames(ref), rownames(w)) &&
        isTRUE(all.equal(unname(ref), unname(w[, colnames(ref), drop = FALSE])))) {
      return(type)
    }
  }
  stats::setNames(lapply(rownames(w), function(r) w[r, ]), rownames(w))
}
