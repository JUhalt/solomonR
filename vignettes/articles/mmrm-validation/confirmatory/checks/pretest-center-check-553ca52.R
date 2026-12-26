# Monte Carlo check of the pretest effects when posttests are missing given
# the pretest (issue #135). Run from the package root:
#
#   Rscript tools/pretest-center-check.R <out.csv> [reps_scale] [workers] [designs]
#
# A check, not a pre-registered study. The formal evidence on missing
# posttests comes from the confirmatory run for fit_solomon_mi() (issue #82),
# whose rules compare multiple imputation with the complete-case analysis.
# The scenarios, the seeds, the methods judged, and the rules for a pass were
# written in this header before any result was looked at, and the summary
# reports every cell, including the failures. It is a companion of
# tools/pretest-effect-se-check.R (issue #104), which checked the standard
# errors with complete data.
#
# QUESTION
# Since #135 the pretest effects are evaluated at the mean of every observed
# pretest among the pretested participants, in the model or not, and their
# standard errors take the variance of that mean over the participants who
# contribute to it (Stefanski & Boos, 2002). Are the three pretest effects
# unbiased, and do their 95% intervals cover, when pretested participants
# lose their posttest more often at low pretest scores?
#
# DATA
# True values in every scenario: treatment effect among the unpretested 0.5,
# Pretest effect | control 0.3, Pretest x Treatment 0.3, hence
# Pretest effect | treated 0.6 and Pretest main effect 0.45. The pretest A
# is standard normal and is observed in the pretested groups only.
#
# Missing posttests, three levels:
#   none       every posttest observed;
#   about 20%  a pretested participant's posttest is missing with probability
#              plogis(-1.916 - 1.5 A), and an unpretested participant's with
#              probability 0.20, whatever A (they have no pretest);
#   about 35%  plogis(-0.871 - 1.5 A), and 0.35.
# The intercepts make the expected share 0.20 and 0.35 for a standard normal
# A (numerical integration). The posttests are missing at random given the
# pretest in the pretested groups and completely at random in the
# unpretested groups, so the regression on the participants with a posttest
# is valid; the mean pretest of the pretested participants with a posttest
# lies about 0.23 and 0.38 SD above the mean of every pretest.
#
# A. Four groups, participants randomized. n = 20, 60, 200 per group;
#    pretest-posttest correlation rho = .5, .8; three levels of missing:
#    18 scenarios, 4,000 replications each.
#      y = 0.5 T + 0.3 P + 0.3 T P + rho A + sqrt(1 - rho^2) e,  e ~ N(0, 1).
# B. Four groups, clusters randomized to the cells. 10 clusters of 6 (60 per
#    group) and 20 clusters of 10 (200 per group) in each cell; rho = .5, .8;
#    three levels of missing: 12 scenarios, 2,000 replications each.
#      A = u + a, u ~ N(0, 0.35^2) per cluster, a ~ N(0, 0.94^2);
#      y = 0.5 T + 0.3 P + 0.3 T P + rho A + w + e, w ~ N(0, 0.3^2) per
#      cluster, e ~ N(0, 1 - rho^2 - 0.09).
#    Not run with 20 per group: that is five or fewer clusters in a cell,
#    where the package already documents CR2 tests as exceeding their level
#    (issue #19).
# C. Three posttest occasions (a reduced set, for run time: one fit takes
#    about 4.5 seconds). n = 60 per group; rho = .5, .8; three levels of
#    missing: 6 scenarios, 800 replications each. A participant whose
#    posttest is "missing" has no posttest at any occasion; the others have
#    all three.
#      y_t = 0.5 T + 0.3 P + 0.3 T P + rho A + p + e_t, p ~ N(0, 0.4^2) per
#      participant, e_t ~ N(0, 1 - rho^2 - 0.16).
#
# METHODS
# Judged (the functions as they are meant to be used):
#   A: fit_solomon_glm() with robust = "HC3" and with robust = "none"
#      (model-based), on all rows; and, in the scenarios without missing
#      posttests, fit_solomon_ml() with its default (Satterthwaite)
#      inference. fit_solomon_ml() stops when a posttest is missing.
#   B: fit_solomon_glm(robust = "CR2") with the clusters.
#   C: fit_solomon_mmrm() with its default (Kenward-Roger) degrees of
#      freedom, at each of the three occasions.
# Reference rows, reported and not judged:
#   - "(rows without a posttest removed)": the same function after the
#     participants without a posttest are deleted, so that the center is the
#     mean pretest of the participants in the model, as before #135. HC3 in
#     A, and fit_solomon_ml() (Satterthwaite), which can be used with missing
#     posttests in no other way. Expected to be biased by rho times the
#     shift of the center when posttests are missing.
#   - fit_solomon_ml(inference = "wald") without missing posttests: its help
#     page already documents intervals that are too narrow with fewer than
#     40 participants per group.
#
# SEEDS
# Replication r of scenario s (numbered in the order above: A by n, then
# rho, then missing; then B; then C) uses set.seed(13500000 + 100000 * s + r).
#
# WHAT IS REPORTED, FOR EVERY CELL (scenario x method x contrast)
# The number of replications, the number in which the fit failed or gave a
# non-finite standard error (left out of the summaries), the bias with its
# Monte Carlo standard error (empirical SD / sqrt(R)), the empirical SD, the
# mean standard error and their ratio, and the coverage of the 95% interval
# with its Monte Carlo standard error under nominal coverage,
# sqrt(.95 * .05 / R).
#
# PASS RULES
# Let K be the number of judged cells and z = qnorm(1 - .05 / (2 K)), the
# Bonferroni-adjusted two-sided critical value at a familywise level of .05.
#   Bias passes when     |bias| <= z * (its Monte Carlo standard error).
#   Coverage passes when coverage >= .95 - z * sqrt(.95 * .05 / R),
#   that is, when it is not significantly below .95 at the same level.
# Intervals that cover more often than 95% pass; the table shows them. The
# check passes when every judged cell passes both rules; otherwise the
# failing cells are listed. Reference rows get the same two columns for
# comparison and do not count.
#
# RESULT (added after the run; the header above is as it was before it)
# October 9, 2026, R 4.6.1, eight workers, about 1 hour 45 minutes on a busy
# machine; every cell is in tools/pretest-center-check.csv. K = 216 judged
# cells, z = 3.682. No fit failed.
#   Bias: within tolerance in 216 of 216 cells; at most 0.0202 in absolute
#   value. That cell (B, 10 clusters of 6, rho = .5, 35% missing, Pretest
#   effect | treated) is the nearest to its tolerance, at 3.5 Monte Carlo
#   standard errors; the Pretest main effect of the same scenario is at 3.4,
#   and one cell of C (rho = .5, none missing, occasion 1, main effect) at
#   3.3. Each is below z, and in both scenarios the point estimates are
#   least-squares estimates (with every posttest observed the mixed model
#   gives the per-occasion least-squares estimates), which are unbiased
#   here.
#   Coverage nearest its floor: 2.7 Monte Carlo standard errors below .95
#   (B, 10 clusters of 6, rho = .5, none missing, main effect, 0.9370) and
#   2.6 (C, rho = .5, 20% missing, occasion 3, control, 0.9300).
#   Coverage: not significantly below .95 in 216 of 216 cells; 0.9300 to
#   0.9637 over all. HC3 0.9435 to 0.9613; model-based 0.9445 to 0.9590;
#   fit_solomon_ml() (Satterthwaite, no missing posttests) 0.9440 to 0.9520;
#   CR2 0.9370 to 0.9575; fit_solomon_mmrm() 0.9300 to 0.9637 (800
#   replications: Monte Carlo standard error 0.0077; floor 0.9216).
#   Reference, rows without a posttest removed (72 cells): bias 0.1086 to
#   0.3057, which is rho times the shift of the center (0.5 or 0.8 times
#   0.23 or 0.38), outside the tolerance in every cell; coverage from 0.9475
#   down to 0.0622 (200 per group, rho = .8, 35% missing, main effect).
#   Reference, fit_solomon_ml(inference = "wald"), no missing posttests:
#   coverage 0.9375 to 0.9495.
# The 4.5 seconds for a fit in C came from five fits in a new session and
# included its start-up. In the run a fit took about 1.5 seconds, so C could
# have had more replications; their number was left as fixed.
#
# ADDENDUM
# Written on October 9, 2026, after the result above and after two reviews
# of it, and before any scenario of the addendum was run with this script.
# The reviews found that the check above left three questions open. Designs
# D, E, and F take them up. Everything above is as it was; the scenarios of
# A, B, and C, their seeds, and their results are unchanged, and the package
# code they use gives the same numbers as when they were run.
#
# What was known when this was written, so that the rules below were not
# fixed blind in every respect:
#   - D. Runs by a reviewer and by the author of this addendum (1,000 to
#     2,500 replications, other seeds, other scales) had shown that when all
#     four groups lose posttests by the same process the reported pretest
#     effects are biased by minus the slope times the shift, and those at the
#     mean pretest of the participants in the model are not. D is therefore
#     a reference, not a test.
#   - E. The same runs had shown the standardization of marginal_solomon()
#     as it then was, over the participants in the model, to be biased by
#     about 0.09 on the risk-difference scale, and an average of the same
#     fitted risks over every pretested participant, computed by hand, to be
#     unbiased. marginal_solomon() was then changed to that average. Its new
#     code, with its standard errors and its bootstrap, had been run on
#     single data sets only.
#   - F. A reviewer's run of a design like F2 (2,000 replications, other
#     seeds, another scale) had given coverage of 0.934 to 0.941 for the
#     pretest effects of fit_solomon_mmrm() at the second and third
#     occasions, and 0.936 to 0.962 for its treatment contrasts. F is run
#     with that expectation and is reported as it comes out.
#
# DATA OF THE ADDENDUM
# D. Design A, except that the posttest of every participant, pretested or
#    not, is missing with probability plogis(intercept - 1.5 A), although A
#    is observed in the pretested groups only. n = 60, 200 per group;
#    rho = .5, .8; about 20% and about 35% missing: 8 scenarios, 2,000
#    replications each. True values as in A.
# E. A binary outcome, for marginal_solomon(). Four groups, participants
#    randomized; P(y = 1) = plogis(-0.3 + 0.6 T + 1.2 A) in every group, so
#    pretesting has no effect: the marginal risk is 0.5581 under treatment
#    and 0.4419 under control in the pretested and the unpretested groups
#    alike (numerical integration), the three pretest effects are 0 on the
#    risk-difference scale, and Treatment | pretested is 0.1161. Outcomes
#    are missing as the posttests of A are: none, about 20%, or about 35%,
#    given A among the pretested and completely at random among the
#    unpretested.
#      E1. n = 100, 300 per group; three levels of missing: 6 scenarios,
#          2,000 replications each.
#      E2. n = 100 per group; three levels of missing: 3 scenarios, 1,000
#          replications each, for the bootstrap (499 resamples).
#    Not run with fewer per group: with a binary outcome a Solomon cell is
#    then often all events or all non-events.
# F. Design C (three posttest occasions, n = 60 per group) with dropout
#    after the first occasion that depends on the first posttest, the case
#    a mixed model for repeated measures is chosen for. rho = .5.
#      F1. Every participant has the first posttest. The second and the
#          third are both missing with probability
#          plogis(-0.8 - 1.2 (y_1 - 0.475)), in all four groups; 0.475 is
#          the mean of y_1 over the groups, and the expected share is 0.35
#          (0.23, 0.39, 0.34, and 0.46 in the four groups).
#      F2. As F1, after about 20% of the participants have lost every
#          posttest as in C (given A among the pretested, completely at
#          random among the unpretested).
#    2 scenarios, 4,000 replications each, so that the Monte Carlo standard
#    error of a coverage is 0.0034 and a coverage of 0.935 lies more than
#    four of them below 0.95. True values as in C at every occasion, because
#    the posttests are missing at random given the earlier scores; the
#    treatment contrasts are 0.65 (average), 0.3 (Pretest x Treatment), 0.8
#    (pretested), and 0.5 (unpretested).
#
# METHODS OF THE ADDENDUM
# Judged:
#   E1: marginal_solomon(method = "delta") on fits with robust = "HC3" and
#       with robust = "none", the three pretest effects on the
#       risk-difference scale.
#   E2: marginal_solomon() with its default, the bootstrap (R = 499), the
#       same three effects; coverage is that of its percentile intervals.
#   F:  fit_solomon_mmrm() with its default (Kenward-Roger) degrees of
#       freedom, the three pretest effects at each of the three occasions.
# Reference rows, reported and not judged:
#   D:  fit_solomon_glm(robust = "HC3") on all rows, whose pretest effects
#       are evaluated at the mean of every observed pretest (expected to be
#       biased by minus rho times the shift of the mean pretest of the
#       participants with a posttest), and the same after the rows without a
#       posttest are removed, which evaluates them at the mean pretest of
#       the participants in the model (expected to be unbiased here).
#   E1: "(rows without an outcome removed)", HC3 and the delta method, the
#       standardization over the participants in the model, as before the
#       change; and Treatment | pretested on the risk-difference scale for
#       the judged HC3 method and for this one.
#   F:  the four treatment contrasts at each occasion.
#
# SEEDS OF THE ADDENDUM
# The scenarios are numbered on from the 36 above, in the order D (by n,
# then rho, then missing), E1 (by n, then missing), E2 (by missing), F1, F2:
# s = 37 to 55, with set.seed(13500000 + 100000 * s + r) as above. In E2
# the bootstrap continues the random-number stream of its replication.
#
# PASS RULES OF THE ADDENDUM
# The two rules above, with K the number of judged cells of the addendum
# (63) in place of the 216 of the first run, so that the results of the
# first run stand as reported: z = qnorm(1 - .05 / (2 * 63)) = 3.355. The
# addendum passes when each of its judged cells passes both rules; otherwise
# the failing cells are listed. The column `family` of the results marks
# each row as "first run" or "addendum".
#
# A fourth argument names the designs to run, for example "D,E,F"; the
# default is all of them. The seeds of a scenario do not depend on it.
#
# FOLLOW-UP TO E2 (design G; added after the result of the addendum was
# seen, so it is reported and not judged)
# In E2 with about 35% missing, the bootstrap intervals of Pretest effect |
# control covered 0.927 of the time in 1,000 replications, one thousandth
# above the floor of the rule, and those of Pretest effect | treated 0.969.
# To see whether that is Monte Carlo error, the same scenario is run again
# with other seeds and more replications: n = 100 per group, about 35%
# missing, marginal_solomon() with 499 bootstrap resamples, 3,000
# replications, scenario s = 56.
#
# RESULT OF THE ADDENDUM (added after its run; the addendum above is as it
# was before it, and the follow-up was added after it)
# October 9, 2026, R 4.6.1, eight workers, about 40 minutes; every cell is
# in tools/pretest-center-check.csv, whose rows for A, B, and C are those
# of the first run. The fits of A, B, and C were repeated for 51 data sets
# with the code of the first run and with the code of the addendum, and
# gave identical tables. K = 63 judged cells, z = 3.355. No fit failed.
#   The addendum does not pass: 57 of 63 judged cells pass both rules.
#   Bias: within tolerance in 63 of 63 cells; at most 0.0062 in absolute
#   value and 1.8 Monte Carlo standard errors.
#   Coverage: not significantly below .95 in 57 of 63 cells. The six that
#   fail are all pretest effects of fit_solomon_mmrm() at the second or the
#   third occasion in design F (floor 0.9384):
#     F1 (dropout only): occasion 2, treated, 0.9347; occasion 2, main
#       effect, 0.9353; occasion 3, main effect, 0.9375.
#     F2 (with participants without any posttest): occasion 2, control,
#       0.9360; occasion 3, control, 0.9370; occasion 3, main effect,
#       0.9367.
#   D (reference, 48 cells). The reported pretest effects, at the mean of
#   every observed pretest, are biased by -0.106 to -0.302, which is minus
#   rho times the shift of the mean pretest (0.23 and 0.38), with coverage
#   from 0.921 down to 0.048. Those of the fit to the participants with a
#   posttest, at the mean pretest of the participants in the model, are
#   not: bias -0.003 to 0.009 (at most 2.5 Monte Carlo standard errors),
#   coverage 0.9440 to 0.9600.
#   E (45 judged cells, all pass). Delta method with HC3: |bias| at most
#   0.0028, coverage 0.9455 to 0.9600; with model-based covariance:
#   coverage 0.9395 to 0.9595. Bootstrap (1,000 replications; Monte Carlo
#   standard error 0.0069, floor 0.9269): |bias| at most 0.0044, coverage
#   0.9270 to 0.9690. The lowest, Pretest effect | control with 35%
#   missing, is 3.34 Monte Carlo standard errors below .95, against
#   z = 3.355: 927 intervals of 1,000 covered, and 926 would have failed.
#   The follow-up (G, 3,000 further replications of that scenario, not
#   judged) gave coverage of 0.9433, 0.9410, and 0.9397 for the three
#   pretest effects (Monte Carlo standard error 0.0040) and a ratio of the
#   mean bootstrap standard error to the empirical one of 0.98 to 0.99, so
#   the 0.927 and the 0.969 of E2 were Monte Carlo error around a coverage
#   of about 0.94.
#   E, reference. With the rows without an outcome removed, as before the
#   change: bias 0.050 to 0.054 with 20% missing and 0.087 to 0.088 with
#   35%, coverage 0.896 down to 0.296. Treatment | pretested: bias -0.0020
#   to 0.0013 (at most 1.3 Monte Carlo standard errors) and coverage 0.9445
#   to 0.9550 as now standardized; bias 0.0012 to 0.0042 (up to 4.6 Monte
#   Carlo standard errors) with the rows removed.
#   F (18 judged cells; 12 pass). Bias within tolerance in all (at most
#   0.0062). Coverage of the pretest effects: 0.9487 to 0.9520 at the first
#   occasion and 0.9347 to 0.9540 at the second and the third, where the
#   mean standard error is 0.945 to 1.009 times the empirical one. F1 has
#   no participant outside the model, so its three failures do not involve
#   the center of #135: the shortfall is in the standard error that the
#   mixed model gives a contrast between the pretested and the unpretested
#   groups, whose covariance matrices are estimated separately, when later
#   posttests are missing given earlier ones. Reference, the treatment
#   contrasts of the same fits (24 cells): coverage 0.9395 to 0.9573, mean
#   standard error 0.968 to 1.021 times the empirical one.

args <- commandArgs(trailingOnly = TRUE)
out_file <- args[1]
scale_reps <- if (length(args) > 1) as.numeric(args[2]) else 1
n_workers <- if (length(args) > 2) as.integer(args[3]) else 6L
designs <- if (length(args) > 3) strsplit(args[4], ",", fixed = TRUE)[[1]] else c("A", "B", "C", "D", "E", "F", "G")
pkg <- normalizePath(".")

library(parallel)
cl <- makeCluster(n_workers)
clusterExport(cl, "pkg")
invisible(clusterEvalQ(cl, {
  suppressMessages(pkgload::load_all(pkg, quiet = TRUE))
  NULL
}))

pretest <- c("Pretest effect | control", "Pretest effect | treated", "Pretest main effect")
truth <- c(0.3, 0.6, 0.45)
removed_label <- "(rows without a posttest removed)"
# The addendum: the treatment contrasts and their true values, and the
# marginal risk difference of the treatment in design E.
treatment <- c("ATE (avg over pretest)", "Pretest x Treatment", "Treatment | pretested",
               "Treatment | unpretested")
truth_treatment <- c(0.65, 0.3, 0.8, 0.5)
outcome_removed_label <- "(rows without an outcome removed)"
truth_risk_difference <- stats::integrate(function(a) {
  (stats::plogis(-0.3 + 0.6 + 1.2 * a) - stats::plogis(-0.3 + 1.2 * a)) * stats::dnorm(a)
}, -Inf, Inf)$value

# ---- data ---------------------------------------------------------------------

# Whether each posttest is missing: given the pretest A in the pretested
# groups, completely at random in the unpretested groups.
missing_posttest <- function(A, pretested, missing) {
  if (missing == "none") return(rep(FALSE, length(A)))
  intercept <- c("20%" = -1.916, "35%" = -0.871)[[missing]]
  rate <- c("20%" = 0.20, "35%" = 0.35)[[missing]]
  stats::runif(length(A)) < ifelse(pretested == 1, stats::plogis(intercept - 1.5 * A), rate)
}

# `all_groups` (design D): every group loses posttests given A, as the
# pretested groups do.
data_four <- function(n, rho, missing, all_groups = FALSE) {
  treat <- rep(c(1, 0, 1, 0), each = n)
  pretested <- rep(c(1, 1, 0, 0), each = n)
  A <- stats::rnorm(4 * n)
  y <- 0.5 * treat + 0.3 * pretested + 0.3 * treat * pretested + rho * A +
    sqrt(1 - rho^2) * stats::rnorm(4 * n)
  y[missing_posttest(A, if (all_groups) rep(1, 4 * n) else pretested, missing)] <- NA
  data.frame(y_post = y, treat = treat, pretested = pretested,
             y_pre = ifelse(pretested == 1, A, NA))
}

# Design E: a binary outcome with the same risk model in every group.
data_binary <- function(n, missing) {
  treat <- rep(c(1, 0, 1, 0), each = n)
  pretested <- rep(c(1, 1, 0, 0), each = n)
  A <- stats::rnorm(4 * n)
  y <- stats::rbinom(4 * n, 1, stats::plogis(-0.3 + 0.6 * treat + 1.2 * A))
  y[missing_posttest(A, pretested, missing)] <- NA
  data.frame(y_post = y, treat = treat, pretested = pretested,
             y_pre = ifelse(pretested == 1, A, NA))
}

data_clustered <- function(k, m, rho, missing) {
  cell <- rep(1:4, each = k * m)
  treat <- c(1, 0, 1, 0)[cell]
  pretested <- c(1, 1, 0, 0)[cell]
  site <- rep(seq_len(4 * k), each = m)
  u <- stats::rnorm(4 * k, sd = 0.35)
  w <- stats::rnorm(4 * k, sd = 0.3)
  A <- u[site] + stats::rnorm(4 * k * m, sd = 0.94)
  y <- 0.5 * treat + 0.3 * pretested + 0.3 * treat * pretested + rho * A + w[site] +
    stats::rnorm(4 * k * m, sd = sqrt(1 - rho^2 - 0.09))
  y[missing_posttest(A, pretested, missing)] <- NA
  data.frame(y_post = y, treat = treat, pretested = pretested,
             y_pre = ifelse(pretested == 1, A, NA), site = site)
}

data_long <- function(n, rho, missing) {
  N <- 4 * n
  treat <- rep(c(1, 0, 1, 0), each = n)
  pretested <- rep(c(1, 1, 0, 0), each = n)
  A <- stats::rnorm(N)
  person <- stats::rnorm(N, sd = 0.4)
  gone <- missing_posttest(A, pretested, missing)
  do.call(rbind, lapply(1:3, function(t) {
    y <- 0.5 * treat + 0.3 * pretested + 0.3 * treat * pretested + rho * A + person +
      stats::rnorm(N, sd = sqrt(1 - rho^2 - 0.16))
    y[gone] <- NA
    data.frame(id = seq_len(N), occasion = t, treat = treat, pretested = pretested,
               y_pre = ifelse(pretested == 1, A, NA), y_post = y)
  }))
}

# Design F: the data of design C with dropout after the first occasion that
# depends on the first posttest, in all four groups.
data_long_dropout <- function(n, rho, missing) {
  N <- 4 * n
  treat <- rep(c(1, 0, 1, 0), each = n)
  pretested <- rep(c(1, 1, 0, 0), each = n)
  A <- stats::rnorm(N)
  person <- stats::rnorm(N, sd = 0.4)
  gone <- missing_posttest(A, pretested, missing)
  y <- sapply(1:3, function(t) {
    0.5 * treat + 0.3 * pretested + 0.3 * treat * pretested + rho * A + person +
      stats::rnorm(N, sd = sqrt(1 - rho^2 - 0.16))
  })
  dropped <- stats::runif(N) < stats::plogis(-0.8 - 1.2 * (y[, 1] - 0.475))
  y[dropped, 2:3] <- NA
  y[gone, ] <- NA
  data.frame(id = rep(seq_len(N), 3), occasion = rep(1:3, each = N), treat = rep(treat, 3),
             pretested = rep(pretested, 3), y_pre = rep(ifelse(pretested == 1, A, NA), 3),
             y_post = as.vector(y))
}

# ---- one replication ------------------------------------------------------------

# The pretest-effect rows of a fit as one data frame; NA rows when the fit
# fails, so that the failure is counted. In the addendum, `contrasts` and
# `truths` name other rows of the effects table and their true values.
rows_of <- function(method, judged, labels, fit, contrasts = pretest, truths = truth) {
  e <- tryCatch(fit(), error = function(e) NULL)
  if (is.null(e)) {
    return(data.frame(method = method, judged = judged, contrast = labels, estimate = NA_real_,
                      se = NA_real_, lo = NA_real_, hi = NA_real_, truth = rep_len(truths, length(labels))))
  }
  e <- e[e$contrast %in% contrasts, ]
  data.frame(method = method, judged = judged, contrast = labels, estimate = e$estimate,
             se = e$std.error, lo = e$conf.low, hi = e$conf.high,
             truth = rep_len(truths, length(labels)))
}

# The share of the pretested participants' posttests that are missing, and
# the mean pretest of those with a posttest minus the mean of every pretest.
describe <- function(d) {
  pre <- d$pretested == 1
  c(share = mean(is.na(d$y_post[pre])),
    shift = mean(d$y_pre[pre & !is.na(d$y_post)]) - mean(d$y_pre[pre]))
}

with_description <- function(rows, d) {
  described <- describe(d)
  rows$share <- described[["share"]]
  rows$shift <- described[["shift"]]
  rows
}

rep_four <- function(n, rho, missing, seed) {
  set.seed(seed)
  d <- data_four(n, rho, missing)
  glm_rows <- function(robust, data, label) {
    rows_of(label, !grepl(removed_label, label, fixed = TRUE), pretest, function() {
      fit_solomon_glm(y_post, treat, pretested, y_pre, robust = robust, data = data)$effects
    })
  }
  ml_rows <- function(inference, data, label, judged) {
    rows_of(label, judged, pretest, function() {
      fit_solomon_ml(y_post, treat, pretested, y_pre, inference = inference, data = data)$effects
    })
  }
  out <- rbind(glm_rows("HC3", d, "glm HC3"), glm_rows("none", d, "glm model-based"))
  if (missing == "none") {
    out <- rbind(out, ml_rows("satterthwaite", d, "ml Satterthwaite", TRUE),
                 ml_rows("wald", d, "ml Wald", FALSE))
  } else {
    kept <- d[!is.na(d$y_post), ]
    out <- rbind(out, glm_rows("HC3", kept, paste("glm HC3", removed_label)),
                 ml_rows("satterthwaite", kept, paste("ml Satterthwaite", removed_label), FALSE))
  }
  with_description(out, d)
}

rep_clustered <- function(k, m, rho, missing, seed) {
  set.seed(seed)
  d <- data_clustered(k, m, rho, missing)
  out <- rows_of("glm CR2", TRUE, pretest, function() {
    suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, robust = "CR2",
                                     cluster = site, data = d))$effects
  })
  with_description(out, d)
}

rep_long <- function(n, rho, missing, seed) {
  set.seed(seed)
  d <- data_long(n, rho, missing)
  labels <- paste0("occasion ", rep(1:3, each = 3), ": ", pretest)
  out <- rows_of("mmrm Kenward-Roger", TRUE, labels, function() {
    suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                                      data = d))$effects
  })
  with_description(out, d[d$occasion == 1, ])
}

# ---- one replication of the addendum ------------------------------------------------

# D: all four groups lose posttests given the pretest. Both rows are
# references: the reported pretest effects, and those of the fit to the
# participants with a posttest, which are evaluated at their mean pretest.
rep_four_all <- function(n, rho, missing, seed) {
  set.seed(seed)
  d <- data_four(n, rho, missing, all_groups = TRUE)
  glm_rows <- function(data, label) {
    rows_of(label, FALSE, pretest, function() {
      fit_solomon_glm(y_post, treat, pretested, y_pre, robust = "HC3", data = data)$effects
    })
  }
  out <- rbind(glm_rows(d, "glm HC3"),
               glm_rows(d[!is.na(d$y_post), ], paste("glm HC3", removed_label)))
  with_description(out, d)
}

# E: the risk differences of marginal_solomon() for a binary outcome.
# `judged` is FALSE in the follow-up to the bootstrap scenarios (design G).
rep_binary <- function(n, missing, bootstrap, seed, judged = TRUE) {
  set.seed(seed)
  d <- data_binary(n, missing)
  risk_differences <- function(robust, data, ...) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, robust = robust,
                                            family = stats::binomial(), data = data))
    suppressWarnings(marginal_solomon(fit, scale = "difference", ...))$effects
  }
  if (bootstrap) {
    out <- rows_of("marginal bootstrap", judged, pretest, function() {
      risk_differences("HC3", d, R = 499)
    }, truths = c(0, 0, 0))
    return(with_description(out, d))
  }
  # The fit is kept, so that the pretest effects and the treatment contrast
  # of a method come from one call.
  both <- function(label, judged, robust, data) {
    e <- tryCatch(risk_differences(robust, data, method = "delta"), error = function(e) NULL)
    fit <- function() if (is.null(e)) stop("the fit failed") else e
    rbind(
      rows_of(label, judged, pretest, fit, truths = c(0, 0, 0)),
      rows_of(label, FALSE, "Treatment | pretested", fit, contrasts = "Treatment | pretested",
              truths = truth_risk_difference)
    )
  }
  out <- rbind(
    both("marginal delta HC3", TRUE, "HC3", d),
    rows_of("marginal delta model-based", TRUE, pretest, function() {
      risk_differences("none", d, method = "delta")
    }, truths = c(0, 0, 0))
  )
  if (missing != "none") {
    out <- rbind(out, both(paste("marginal delta HC3", outcome_removed_label), FALSE, "HC3",
                           d[!is.na(d$y_post), ]))
  }
  with_description(out, d)
}

# F: fit_solomon_mmrm() with dropout after the first occasion. The pretest
# effects are judged; the treatment contrasts are references.
rep_long_dropout <- function(n, rho, missing, seed) {
  set.seed(seed)
  d <- data_long_dropout(n, rho, missing)
  e <- tryCatch(suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                                                  data = d))$effects, error = function(e) NULL)
  fit <- function() if (is.null(e)) stop("the fit failed") else e
  out <- rbind(
    rows_of("mmrm Kenward-Roger", TRUE, paste0("occasion ", rep(1:3, each = 3), ": ", pretest), fit),
    rows_of("mmrm Kenward-Roger", FALSE, paste0("occasion ", rep(1:3, each = 4), ": ", treatment),
            fit, contrasts = treatment, truths = truth_treatment)
  )
  with_description(out, d[d$occasion == 1, ])
}

clusterExport(cl, c("pretest", "truth", "removed_label", "missing_posttest", "data_four",
                    "data_clustered", "data_long", "rows_of", "describe", "with_description",
                    "rep_four",
                    "rep_clustered", "rep_long",
                    "treatment", "truth_treatment", "outcome_removed_label",
                    "truth_risk_difference", "data_binary", "data_long_dropout", "rep_four_all",
                    "rep_binary", "rep_long_dropout"))

# ---- scenarios ------------------------------------------------------------------

levels_missing <- c("none", "20%", "35%")
scenarios <- list()
for (n in c(20, 60, 200)) for (rho in c(0.5, 0.8)) for (missing in levels_missing) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("A four-group n=%d rho=%.1f missing=%s", n, rho, missing),
    design = "A", n = n, rho = rho, missing = missing, reps = 4000,
    f = eval(bquote(function(seed) rep_four(.(n), .(rho), .(missing), seed)))
  )
}
for (size in list(c(10, 6), c(20, 10))) for (rho in c(0.5, 0.8)) for (missing in levels_missing) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("B clustered %d clusters of %d per cell rho=%.1f missing=%s",
                    size[1], size[2], rho, missing),
    design = "B", n = size[1] * size[2], rho = rho, missing = missing, reps = 2000,
    f = eval(bquote(function(seed) rep_clustered(.(size[1]), .(size[2]), .(rho), .(missing), seed)))
  )
}
for (rho in c(0.5, 0.8)) for (missing in levels_missing) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("C three occasions n=60 rho=%.1f missing=%s", rho, missing),
    design = "C", n = 60, rho = rho, missing = missing, reps = 800,
    f = eval(bquote(function(seed) rep_long(60, .(rho), .(missing), seed)))
  )
}
# The addendum: scenarios 37 to 55.
for (n in c(60, 200)) for (rho in c(0.5, 0.8)) for (missing in c("20%", "35%")) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("D four-group all groups lose posttests n=%d rho=%.1f missing=%s", n, rho, missing),
    design = "D", n = n, rho = rho, missing = missing, reps = 2000,
    f = eval(bquote(function(seed) rep_four_all(.(n), .(rho), .(missing), seed)))
  )
}
for (n in c(100, 300)) for (missing in levels_missing) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("E binary outcome n=%d missing=%s", n, missing),
    design = "E", n = n, rho = NA, missing = missing, reps = 2000,
    f = eval(bquote(function(seed) rep_binary(.(n), .(missing), FALSE, seed)))
  )
}
for (missing in levels_missing) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("E binary outcome bootstrap n=100 missing=%s", missing),
    design = "E", n = 100, rho = NA, missing = missing, reps = 1000,
    f = eval(bquote(function(seed) rep_binary(100, .(missing), TRUE, seed)))
  )
}
for (missing in c("none", "20%")) {
  scenarios[[length(scenarios) + 1]] <- list(
    label = sprintf("F three occasions dropout after the first n=60 rho=0.5 missing=%s", missing),
    design = "F", n = 60, rho = 0.5, missing = missing, reps = 4000,
    f = eval(bquote(function(seed) rep_long_dropout(60, 0.5, .(missing), seed)))
  )
}
stopifnot(length(scenarios) == 55L)
# The follow-up to E2: scenario 56, not judged.
scenarios[[56]] <- list(
  label = "G follow-up to E binary outcome bootstrap n=100 missing=35%",
  design = "G", n = 100, rho = NA, missing = "35%", reps = 3000,
  f = function(seed) rep_binary(100, "35%", TRUE, seed, judged = FALSE)
)

run <- function(s) {
  sc <- scenarios[[s]]
  reps <- ceiling(sc$reps * scale_reps)
  t0 <- Sys.time()
  res <- parLapply(cl, 13500000 + 100000 * s + seq_len(reps), function(seed, g) {
    tryCatch(g(seed), error = function(e) NULL)
  }, g = sc$f)
  lost <- sum(vapply(res, is.null, logical(1)))
  res <- do.call(rbind, res)
  res$scenario <- sc$label
  res$design <- sc$design
  res$n <- sc$n
  res$rho <- sc$rho
  res$missing <- sc$missing
  message(sprintf("%2d %s: %d reps, %d lost, %.1f min", s, sc$label, reps, lost,
                  as.numeric(difftime(Sys.time(), t0, units = "mins"))))
  res
}

selected <- which(vapply(scenarios, `[[`, "", "design") %in% designs)
all <- do.call(rbind, lapply(selected, run))
stopCluster(cl)

# ---- summary --------------------------------------------------------------------

cells <- split(all, list(all$scenario, all$method, all$contrast), drop = TRUE)
summ <- do.call(rbind, lapply(cells, function(x) {
  ok <- is.finite(x$estimate) & is.finite(x$se) & is.finite(x$lo) & is.finite(x$hi)
  v <- x[ok, ]
  R <- nrow(v)
  data.frame(
    scenario = x$scenario[1], design = x$design[1], n = x$n[1], rho = x$rho[1],
    missing = x$missing[1], method = x$method[1], judged = x$judged[1],
    contrast = x$contrast[1], reps = nrow(x), failed = sum(!ok),
    share_missing = mean(x$share), center_shift = mean(x$shift), truth = x$truth[1],
    bias = mean(v$estimate) - x$truth[1], mcse_bias = stats::sd(v$estimate) / sqrt(R),
    emp_sd = stats::sd(v$estimate), mean_se = mean(v$se),
    se_ratio = mean(v$se) / stats::sd(v$estimate),
    coverage = mean(v$lo <= v$truth & v$truth <= v$hi),
    mcse_coverage = sqrt(0.95 * 0.05 / R),
    stringsAsFactors = FALSE
  )
}))
order_scenario <- match(summ$scenario, vapply(scenarios, `[[`, "", "label"))
summ <- summ[order(order_scenario, !summ$judged, summ$method, summ$contrast), ]
rownames(summ) <- NULL

# The first run (designs A, B, C) and the addendum (D, E, F) are judged as
# two families, each with the number of its judged cells: 216 and 63.
judged_cells <- c("first run" = 216, "addendum" = 63)
family_designs <- list("first run" = c("A", "B", "C"), "addendum" = c("D", "E", "F", "G"))
summ$family <- ifelse(summ$design %in% family_designs[["first run"]], "first run", "addendum")
z_family <- stats::qnorm(1 - 0.05 / (2 * judged_cells))
for (family in names(judged_cells)) {
  if (scale_reps >= 1 && all(family_designs[[family]] %in% designs)) {
    stopifnot(sum(summ$judged[summ$family == family]) == judged_cells[[family]])
  }
}
z_row <- unname(z_family[summ$family])
summ$bias_tolerance <- z_row * summ$mcse_bias
summ$coverage_floor <- 0.95 - z_row * summ$mcse_coverage
summ$bias_pass <- abs(summ$bias) <= summ$bias_tolerance
summ$coverage_pass <- summ$coverage >= summ$coverage_floor
# `family` is the last column, after those of the first run.
summ <- summ[, c(setdiff(names(summ), "family"), "family")]
write.csv(summ, out_file, row.names = FALSE)

if (scale_reps < 1) {
  # A run to time the script or to try it: its replications are the first
  # ones of the full run, so nothing is printed.
  cat(sprintf("Reduced run (scale %s): %d cells written to %s; no summary printed.\n",
              format(scale_reps), nrow(summ), out_file))
} else {
  options(width = 250)
  print(summ[, c("scenario", "method", "judged", "contrast", "reps", "failed", "bias",
                 "mcse_bias", "se_ratio", "coverage", "bias_pass", "coverage_pass")],
        digits = 3)
  for (family in intersect(names(judged_cells), summ$family)) {
    j <- summ[summ$judged & summ$family == family, ]
    K <- nrow(j)
    if (K == 0L) next
    cat(sprintf(paste0(
      "\nJudged cells of the %s: K = %d of %d, z = %.3f. Bias within tolerance in %d of %d; ",
      "coverage not significantly below .95 in %d of %d; both in %d of %d.\n",
      "Judged cells: |bias| at most %.4f; coverage %.4f to %.4f; replications failed: %d.\n"
    ), family, K, judged_cells[[family]], z_family[[family]], sum(j$bias_pass), K,
    sum(j$coverage_pass), K, sum(j$bias_pass & j$coverage_pass), K,
    max(abs(j$bias)), min(j$coverage), max(j$coverage), sum(j$failed)))
    bad <- j[!(j$bias_pass & j$coverage_pass), ]
    if (nrow(bad)) {
      cat("\nJudged cells that fail a rule:\n")
      print(bad[, c("scenario", "method", "contrast", "bias", "bias_tolerance", "coverage",
                    "coverage_floor", "bias_pass", "coverage_pass")], digits = 4)
    } else {
      cat("\nEvery judged cell passes both rules.\n")
    }
  }
}
