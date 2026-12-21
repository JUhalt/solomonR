# Unit tests of the issue #142 simulation script
# (missing-pretest-simulation.R) against the posted protocol: its constants,
# seeds, and tolerances; its scenario table, against the protocol's table
# built again row by row; its data generation against the protocol's own
# code; the intercepts of the protocol; the arguments of every package call
# that the methods table names; the study's own O3, O5w, and O5 (r-hat, the
# weights, the estimates, and the standard errors with the center's and the
# indicator mean's variance) against refits on fixed data; the comparisons
# of the agreement checks where they are made (agreement_rows(), check 6,
# check 7's refits and estimates, check 5's call) and the routing of the
# checks' own warnings; and how the plan's task size, which sets the
# replications that carry agreement check 7, is read. Run from the package
# root:
#
#   Rscript vignettes/articles/missing-pretest-validation/missing-pretest-simulation-tests.R
#
# These tests guard against later edits that no run would show: a changed
# tolerance, seed, or level of a factor, a loss mechanism driven by the
# wrong variable, a method called with the wrong pretest, or a change of
# O3's or O5w's own code that O5's agreement check does not reach pass
# every agreement check (the gaussian true values are checked by the
# preflight, which derives them from the generator's means, and the
# tolerances as the checks use them by the summary). The package is not
# loaded: the package's functions are replaced here by stand-ins that
# return their arguments, so no method of the package is fitted. The
# generator test draws random numbers from seed 20261128 (L'Ecuyer-CMRG),
# outside every seed the protocol reserves, only to compare the script's
# make_data() with the protocol's code on the same stream, one data set per
# scenario; nothing is estimated and no measure is computed. The tests of
# the study's own fits and of the agreement checks use fixed numbers, not
# draws. The test of the task size writes one small file in R's temporary
# folder.
#
# Source (APA 7):
# Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation. The
#   American Statistician, 56(1), 29-38.
#   https://doi.org/10.1198/000313002753631330
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it. It stops with status 1 if any test
# fails.

# The study script's definitions, without its final sim_main() call.
local({
  exprs <- parse(file.path("vignettes", "articles", "missing-pretest-validation", "missing-pretest-simulation.R"))
  for (e in exprs) {
    if (is.call(e) && identical(e[[1]], as.name("sim_main"))) next
    eval(e, globalenv())
  }
})
test_failures <- character()
n_tests <- 0L
expect <- function(name, ok) {
  n_tests <<- n_tests + 1L
  if (!isTRUE(ok)) test_failures <<- c(test_failures, name)
  invisible(ok)
}

# ---- Constants, seeds, and tolerances (protocol, part 1 and part 2) -----------------------------

expect("seeds: study 1421001, gate 1421011, code testing 1421021 (\"Seeds\")",
       identical(study$seeds, c(study = 1421001L, gate = 1421011L, test = 1421021L)))
expect("tasks of 500 replications (\"Tasks\")", identical(study_task_size, 500L) && identical(study$task_size, 500L))
expect("R from 3,000, 4,000, or 5,000 (\"Replications\")", identical(study$reps_allowed, c(3000L, 4000L, 5000L)))
g <- study$gate
expect("the gate: 100 replications in tasks of 25, the ladder 5,000/4,000/3,000, divisor 64, 12 hours, allowance 1.3, 5 minutes",
       identical(g$reps, 100L) && identical(g$task_size, 25L) && identical(g$ladder, c(5000L, 4000L, 3000L)) &&
         identical(g$divisor, 64) && identical(g$cap_hours, 12) && identical(g$allowance, 1.3) &&
         identical(g$warmup_minutes, 5) && is.null(g$fallback) && is.null(g$project))
expect("the gate's groups are block and n",
       identical(g$group(scenarios[c(1, 181, 361), ]), c("block G n 50", "block G n 200", "block T n 50")))
expect("agreement check 1: estimates 1e-8, SEs 1e-6 (relative); blocks B and C 1e-6",
       identical(tol_est, 1e-8) && identical(tol_se, 1e-6) && identical(tol_glm, 1e-6))
expect("agreement checks 2 (1e-8), 3 gaussian, 4, and 5 (1e-10), and 6 (1e-8)",
       identical(tol_identity, 1e-8) && identical(tol_same, 1e-10) && identical(tol_center, 1e-8))
expect("agreement checks 1, 2, and 6 on the first 20; check 5 on the first 3; check 7 the first 20 of each set, limit 50",
       identical(check1_reps, 20L) && identical(check5_reps, 3L) && identical(check7_reps, 20L) &&
         identical(check7_limit, 50L))
expect("the bootstrap's 999 resamples", identical(boot_R, 999L))
expect("the loss intercepts -2.3707 (share .15) and -0.9954 (share .33)",
       identical(loss_intercept, c("0.15" = -2.3707, "0.33" = -0.9954)))
expect("the binary intercept -1.0184; the count intercept 1.0536 and slope 0.3",
       identical(binary_intercept, -1.0184) && identical(count_intercept, 1.0536) && identical(count_slope, 0.3))
expect("O5s switches to O5w where r-hat exceeds .6", identical(weight_switch, 0.6))
expect("the rules: R2's .925 and 0.025, R4's 0.005, the missing-estimate shares .01 and .05",
       identical(material_coverage, 0.925) && identical(material_margin, 0.025) && identical(r4_margin, 0.005) &&
         identical(missing_documented, 0.01) && identical(missing_failure, 0.05) && identical(nominal_coverage, 0.95))
expect("the families: C = 6,716 (O5), 5,516 (O3), 11,032 (O5w and O5s); C3 = 460",
       identical(family_C, c(O5 = 6716, O3 = 5516, O5w_O5s = 11032)) && identical(family_C3, 460))
expect("R1's tolerances: 0.02 (gaussian and ratios), 0.0092 (risk difference), 0.0392 (rate difference)",
       identical(tolerance_of("gaussian", "model"), 0.02) && identical(tolerance_of("binary", "difference"), 0.0092) &&
         identical(tolerance_of("count", "difference"), 0.0392) && identical(tolerance_of("binary", "ratio"), 0.02) &&
         identical(tolerance_of("count", "ratio"), 0.02))
expect("the gaussian true values (\"True values, gaussian blocks\")",
       identical(true_gaussian, list(null = rep(0, 7), nonnull = c(0.4, 0.2, 0.5, 0.3, 0.1, 0.3, 0.2),
                                     H_none = c(0.3, 0, 0.3, 0.3, 0, 0, 0),
                                     H_S1 = c(0.3712, 0, 0.3712, 0.3712, 0, 0, 0))) &&
         identical(unname(true_T_nonnull), c(0.4, 0.2, 0.5, 0.3, 0.1, 0.3, 0.2333)))
expect("the count rate-difference table as amendment 1 corrects it (0.4957, 1.1599, 0.7314)",
       identical(true_BC$count$difference, list(none = c(0.9121, 0.4957, 1.1599, 0.6642, 0.3155, 0.8113, 0.5634),
                                                S1 = c(1.0044, 0.5459, 1.2774, 0.7314, 0.3475, 0.8934, 0.6204))))

# ---- The scenario table ---------------------------------------------------------------------------

first <- vapply(c("G", "T", "B", "C", "R", "D", "S"), function(b) min(scenarios$scenario[scenarios$block == b]), 0)
expect("472 scenarios, blocks G T B C R D S in this order, starting at 1, 361, 409, 433, 457, 461, 469",
       nrow(scenarios) == 472L && identical(unname(first), c(1, 361, 409, 433, 457, 461, 469)) &&
         !is.unsorted(match(scenarios$block, c("G", "T", "B", "C", "R", "D", "S"))))
key <- do.call(paste, scenarios[, c("block", "k", "n", "r", "share", "mech", "post", "effects")])
expect("no scenario twice", !anyDuplicated(key))

# The table built again from the protocol's table ("The scenarios"), one
# row at a time, each block's factors in the order the table lists them,
# the first varying slowest (the reading the script states), and in blocks
# B and C the cells at share .33 (n 50, then 200) before n 50 at share .15.
protocol_table <- local({
  rows <- list()
  add <- function(block, outcome, k, n, r, share, mech, post, effects) {
    rows[[length(rows) + 1L]] <<- data.frame(block = block, outcome = outcome, k = as.integer(k), n = as.integer(n),
                                             r = as.numeric(r), share = share, mech = mech, post = post,
                                             effects = effects, stringsAsFactors = FALSE)
  }
  for (n in c(50, 200)) for (r in c(0.5, 0.7, 0.9)) for (share in c(0.15, 0.33))
    for (mech in c("MCAR", "MAR", "P1", "L", "PY")) for (post in c("none", "S1"))
      for (effects in c("null", "nonnull", "H")) add("G", "gaussian", 2, n, r, share, mech, post, effects)
  for (n in c(50, 200)) for (r in c(0.5, 0.9)) for (mech in c("MCAR", "P1", "PY")) for (post in c("none", "S1"))
    for (effects in c("null", "nonnull")) add("T", "gaussian", 3, n, r, 0.33, mech, post, effects)
  for (block in c("B", "C")) for (cell in list(c(50, 0.33), c(200, 0.33), c(50, 0.15)))
    for (mech in c("MCAR", "P1")) for (post in c("none", "S1")) for (effects in c("null", "nonnull"))
      add(block, if (block == "B") "binary" else "count", 2, cell[1], NA, cell[2], mech, post, effects)
  for (n in c(50, 200)) for (share in c(0.15, 0.33)) add("R", "gaussian", 2, n, 0.5, share, "R", "none", "null")
  for (n in c(50, 200)) for (r in c(0.5, 0.9)) for (effects in c("null", "H"))
    add("D", "gaussian", 2, n, r, 0.33, "P1T", "none", effects)
  for (r in c(0.5, 0.9)) for (mech in c("MCAR", "P1")) add("S", "gaussian", 2, 200, r, 0.33, mech, "S2", "null")
  do.call(rbind, rows)
})
cols <- c("block", "outcome", "k", "n", "r", "share", "mech", "post", "effects")
expect("the scenario table equals the protocol's, built again row by row: every level of every factor, and the order",
       nrow(protocol_table) == 472L && identical(scenarios$scenario, seq_len(472L)) &&
         all(vapply(cols, function(v) identical(scenarios[[v]], protocol_table[[v]]), TRUE)))
expect("the smoke scenarios cover each block", identical(sort(unique(scenarios$block[smoke_scenarios])),
                                                         sort(c("G", "T", "B", "C", "R", "D", "S"))))

# ---- Data generation against the protocol's code ------------------------------------------------------

# The protocol's code ("Generation of one data set"), as posted, for one
# scenario; blocks B and C draw the outcome as "Binary and count outcomes"
# says, in the place of the gaussian posttest (the reading the script
# states in make_data()).
protocol_data <- function(k, n, r, share, mech, post, effects, outcome) {
  cells <- expand.grid(pretested = c(1L, 0L), cond = 0:(k - 1))
  g <- rep(seq_len(nrow(cells)), each = n)
  pretested <- cells$pretested[g]; cond <- cells$cond[g]; treat <- as.integer(cond > 0)
  N <- length(g)
  x   <- rnorm(N)                                   # baseline
  eps <- rnorm(N)                                   # posttest residual
  w   <- 0.5 * x + sqrt(0.75) * rnorm(N)            # covariate recorded in all groups (used by MAR only)
  if (mech == "L") {                                # attribute measured with reliability .5
    A   <- rnorm(N)
    x   <- sqrt(0.5) * A + sqrt(0.5) * rnorm(N)
    U   <- (A - sqrt(0.5) * x) / sqrt(0.5)          # the part of A that x misses
    eps <- U / sqrt(3) + sqrt(2 / 3) * rnorm(N)
  }
  if (outcome == "gaussian") {
    mu <- switch(effects,
      null    = 0,
      nonnull = 0.3 * treat + 0.1 * pretested + 0.2 * treat * pretested,
      H       = treat * (0.3 + 0.2 * x))
    y <- mu + r * x + sqrt(1 - r^2) * eps
  } else if (outcome == "binary") {
    # logit P(Y = 1) = -1.0184 + X + effects; nonnull: 0.5, 0.25, 0.25.
    eff <- if (effects == "nonnull") 0.5 * treat + 0.25 * pretested + 0.25 * treat * pretested else 0
    y <- rbinom(N, 1L, plogis(-1.0184 + x + eff))
  } else {
    # log E(Y) = 1.0536 + 0.3X + effects; nonnull: 0.2, 0.1, 0.1.
    eff <- if (effects == "nonnull") 0.2 * treat + 0.1 * pretested + 0.1 * treat * pretested else 0
    y <- rpois(N, exp(1.0536 + 0.3 * x + eff))
  }

  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  drive <- switch(mech, MCAR = 0, MAR = w, P1 = x, L = A, PY = eps, R = 0, P1T = x)
  p_pre <- if (mech %in% c("MCAR", "R")) rep(share, N) else plogis(a - 1.5 * drive)
  if (mech == "R")   p_pre <- ifelse(treat == 1, 4 / 3 * share, 2 / 3 * share)
  if (mech == "P1T") p_pre <- ifelse(treat == 1, share, p_pre)
  lost_pre <- pretested == 1 & runif(N) < p_pre
  p_post <- switch(post, none = rep(0, N), S1 = plogis(-1 - 1.5 * x),
                   S2 = ifelse(pretested == 1, plogis(-1 - 1.5 * x), 0))
  lost_post <- runif(N) < p_post

  y_post     <- ifelse(lost_post, NA, y)            # rows without a posttest are kept
  y_pre_full <- ifelse(pretested == 1, x, NA)       # REF
  y_pre      <- ifelse(pretested == 1 & !lost_pre, x, NA)
  list(y_post = y_post, cond = cond, treat = treat, pretested = pretested, y_pre_full = y_pre_full, y_pre = y_pre)
}

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(20261128L)
same <- vapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, , drop = FALSE]
  state <- .Random.seed
  d <- make_data(s)
  after <- .Random.seed
  assign(".Random.seed", state, envir = globalenv())
  p <- protocol_data(s$k, s$n, s$r, s$share, s$mech, s$post, s$effects, s$outcome)
  ok <- identical(after, .Random.seed) && identical(d$y_post, p$y_post) && identical(d$cond, p$cond) &&
    identical(d$pretested, p$pretested) && identical(d$y_pre_full, p$y_pre_full) && identical(d$y_pre, p$y_pre) &&
    if (s$k > 2L) identical(d$treat, factor(p$cond, levels = 0:(s$k - 1L))) else identical(d$treat, p$treat)
  ok
}, TRUE)
expect(paste0("make_data() draws what the protocol's code draws, in every scenario (",
              if (all(same)) "all 472" else paste("not in", paste(which(!same), collapse = " ")), ")"), all(same))

# ---- The intercepts, by integration (no random number) ---------------------------------------------

# Far in the tails the normal density is 0 in floating point, where a rate
# can overflow; the product is 0 there.
e_norm <- function(f) {
  stats::integrate(function(v) { dn <- stats::dnorm(v); out <- f(v) * dn; out[dn == 0] <- 0; out },
                   -Inf, Inf, rel.tol = 1e-12)$value
}
expect("E[logistic(a - 1.5V)] is .15 at a = -2.3707 and .33 at a = -0.9954, within 1e-4",
       abs(e_norm(function(v) stats::plogis(-2.3707 - 1.5 * v)) - 0.15) <= 1e-4 &&
         abs(e_norm(function(v) stats::plogis(-0.9954 - 1.5 * v)) - 0.33) <= 1e-4)
expect("the control unpretested group's risk is .3 and its mean count 3, within 1e-4",
       abs(e_norm(function(v) stats::plogis(-1.0184 + v)) - 0.3) <= 1e-4 &&
         abs(e_norm(function(v) exp(1.0536 + 0.3 * v)) - 3) <= 1e-4)
expect("S1 loses 32.9% of the posttests", abs(e_norm(function(v) stats::plogis(-1 - 1.5 * v)) - 0.329) <= 5e-4)
expect("the participants analyzed under S1 have a mean baseline of 0.3559",
       abs(integrate_mean(function(x) x, "S1") - 0.3559) <= 1e-4)
# Stricter than the preflight's 1e-4 (the protocol's): each entry of the
# binary and count tables is the generator's true value rounded to 4
# decimals, which the three posted count entries were not (amendment 1).
expect("every entry of the binary and count tables is the generator's true value rounded to 4 decimals",
       all(vapply(c("binary", "count"), function(o) all(vapply(c("none", "S1"), function(post) {
         got <- computed_truth_BC(o, post)
         all(vapply(c("difference", "ratio"), function(sc) {
           identical(round(unname(got[[sc]]), 4), true_BC[[o]][[sc]][[post]])
         }, logical(1)))
       }, logical(1))), logical(1))))

# ---- The package's calls, as the methods table names them ----------------------------------------

fit_solomon_glm <- function(...) list(args = list(...))
marginal_solomon <- function(...) list(args = list(...))
d2 <- make_data(scenarios[1, , drop = FALSE])
d3 <- make_data(scenarios[361, , drop = FALSE])
args_of <- function(s, d, m) pkg_fit(d, s, m)$value$args
check_call <- function(s, d, m, pre, mp) {
  a <- args_of(s, d, m)
  want <- c("y_post", "treat", "pretested", if (!is.null(pre)) "y_pre", if (!is.null(mp)) "missing_pretest",
            if (s$k > 2L) "control", if (s$outcome != "gaussian") "family")
  identical(sort(names(a)), sort(want)) && identical(a$y_post, d$y_post) && identical(a$treat, d$treat) &&
    identical(a$pretested, d$pretested) && (is.null(pre) || identical(a$y_pre, d[[pre]])) &&
    identical(a$missing_pretest, mp) && (s$k == 2L || identical(a$control, "0")) &&
    (s$outcome == "gaussian" || identical(a$family$family, if (s$outcome == "binary") "binomial" else "poisson"))
}
for (i in c(1L, 361L, 409L, 433L)) {
  s <- scenarios[i, , drop = FALSE]
  d <- make_data(s)
  expect(paste0("block ", s$block, ": REF is fitted with y_pre_full and no missing_pretest"),
         check_call(s, d, "REF", "y_pre_full", NULL))
  expect(paste0("block ", s$block, ": O1 with y_pre and missing_pretest = \"drop\""), check_call(s, d, "O1", "y_pre", "drop"))
  expect(paste0("block ", s$block, ": O5 with y_pre and missing_pretest = \"indicator\""),
         check_call(s, d, "O5", "y_pre", "indicator"))
  expect(paste0("block ", s$block, ": O2 without a pretest"), check_call(s, d, "O2", NULL, NULL))
  expect(paste0("block ", s$block, ": check 4 refits REF with missing_pretest = \"indicator\""),
         check_call(s, d, "REFi", "y_pre_full", "indicator"))
}
fake <- list(model = "a fit")
mb <- pkg_marginal(fake, delta = FALSE)$value$args
md <- pkg_marginal(fake, delta = TRUE)$value$args
expect("marginal_solomon(): the two scales, the default method (the bootstrap with its default R) for the bootstrap rows",
       identical(names(mb), c("", "scale")) && identical(mb$scale, c("difference", "ratio")))
expect("marginal_solomon(): the delta method on the two scales",
       identical(sort(names(md)), sort(c("", "scale", "method"))) && identical(md$method, "delta") &&
         identical(md$scale, c("difference", "ratio")))
rm(fit_solomon_glm, marginal_solomon)
expect("check 4 gives a row that was not compared where REF itself failed, so that each replication of task 1 has one",
       local({
         x <- check4(d2, scenarios[1, , drop = FALSE], simpleError("REF failed"))
         nrow(x) == 1L && x$check == "4. no missing pretest" && is.na(x$passed) && identical(x$tolerance, 1e-10)
       }))

# ---- O3, O5w, and O5 by this script's own code, against refits ---------------------------------------

# The study's own fits (protocol, "O3 and O5w") against a computation that
# shares none of their code: r-hat from the arms' centered scores; the
# estimates from lm.wfit() with the protocol's weights (1 - r-hat^2 for the
# kept participants in O5w) and the contrasts written out from the
# coefficients; and each standard error as the root of the sum of squares
# of each analyzed participant's influence: the change in the contrast when
# the model is refitted without the participant (center and indicator mean
# held), plus the contrast's derivative with respect to the center
# (central differences of refits) times the change in the center, plus its
# derivative with respect to the indicator's mean times the change in that
# mean. For a weighted least-squares fit the first part is its HC3 term
# exactly, so the sum is the stacked HC3 (jackknife) variance the protocol
# describes ("Their standard errors"; Stefanski & Boos, 2002). The data are
# fixed numbers built from sin() and cos(), not draws of the study's
# mechanisms, with posttests lost and more kept participants in the
# control arm than in the others, so that O3's treatment contrasts depend
# on the center. No random number is drawn.
fixed_fit_data <- function(k, n) {
  cells <- expand.grid(pretested = c(1L, 0L), cond = 0:(k - 1))
  g <- rep(seq_len(nrow(cells)), each = n)
  pretested <- cells$pretested[g]
  cond <- cells$cond[g]
  i <- seq_along(g)
  x <- 1.3 * sin(1.7 * i) + 0.4 * cos(0.31 * i)
  y <- 0.6 * x + 0.9 * (cond > 0) + 0.3 * cond + 0.2 * pretested + 0.8 * cos(2.3 * i + 0.5)
  lost_post <- i %% 7L == 3L
  lost_pre <- pretested == 1 & ((cond == 0 & i %% 5L == 1L) | (cond > 0 & i %% 11L == 2L))
  data.frame(y_post = ifelse(lost_post, NA, y), treat = if (k > 2L) factor(cond, levels = 0:(k - 1)) else as.integer(cond > 0),
             cond = cond, pretested = pretested, y_pre_full = ifelse(pretested == 1, x, NA),
             y_pre = ifelse(pretested == 1 & !lost_pre, x, NA))
}
indep_r_hat <- function(d, centered = TRUE) {
  use <- d$pretested == 1 & !is.na(d$y_pre) & !is.na(d$y_post)
  x <- d$y_pre[use]
  y <- d$y_post[use]
  if (centered) {
    for (a in unique(d$cond[use])) {
      j <- d$cond[use] == a
      x[j] <- x[j] - mean(x[j])
      y[j] <- y[j] - mean(y[j])
    }
  } else {
    x <- x - mean(x)
    y <- y - mean(y)
  }
  sum(x * y) / sqrt(sum(x^2) * sum(y^2))
}
# The contrasts, in the order of contrast_keys(k), from a fit at center
# `cen` with the indicator's mean `mbar`, without participant `drop`.
indep_contrasts <- function(d, k, type, w_kept, cen, mbar, drop = 0L) {
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  hx <- pre & !is.na(d$y_pre)
  kept <- an & pre & !hx
  rows <- setdiff(which(an), drop)
  f <- data.frame(y = d$y_post, cond = factor(d$cond, levels = 0:(k - 1)), pretested = as.numeric(pre),
                  z = ifelse(hx, d$y_pre - cen, 0), m = as.numeric(kept))
  form <- if (type == "O3") y ~ cond * pretested + z else y ~ cond * pretested + z + m
  X <- stats::model.matrix(form, f[rows, , drop = FALSE])
  b <- stats::lm.wfit(X, f$y[rows], ifelse(kept, w_kept, 1)[rows])$coefficients
  tj <- b[paste0("cond", seq_len(k - 1L))]
  tp <- b[paste0("cond", seq_len(k - 1L), ":pretested")]
  gm <- if (type == "O3") 0 else mbar * b[["m"]]
  treat <- c(tj + 0.5 * tp, tp, tj + tp, tj)       # ATE, Pretest x Treatment, | pretested, | unpretested
  pretest <- c(b[["pretested"]], b[["pretested"]] + tp, b[["pretested"]] + sum(tp) / k) + gm
  unname(c(treat, pretest))
}
indep_fit <- function(d, k, type, w_kept) {
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  hx <- pre & !is.na(d$y_pre)
  kept <- an & pre & !hx
  c0 <- mean(d$y_pre[an & hx])
  m0 <- sum(kept) / sum(an & pre)
  at <- function(cen = c0, mbar = m0, drop = 0L) indep_contrasts(d, k, type, w_kept, cen, mbar, drop)
  est <- at()
  h <- 1e-5
  Dc <- (at(cen = c0 + h) - at(cen = c0 - h)) / (2 * h)
  Dm <- (at(mbar = m0 + h) - at(mbar = m0 - h)) / (2 * h)
  infl <- sapply(which(an), function(i) {
    in_c <- an & hx
    in_m <- an & pre
    dc <- if (in_c[i]) c0 - mean(d$y_pre[setdiff(which(in_c), i)]) else 0
    dm <- if (in_m[i]) m0 - sum(kept[-i]) / sum(in_m[-i]) else 0
    (est - at(drop = i)) + Dc * dc + Dm * dm
  })
  hc3_only <- sapply(which(an), function(i) est - at(drop = i))
  list(estimate = est, std_error = sqrt(rowSums(infl^2)), se_without_center = sqrt(rowSums(hc3_only^2)))
}
for (k in 2:3) {
  d <- fixed_fit_data(k, 30L)
  s <- list(k = k)
  rh <- indep_r_hat(d)
  expect(paste0("k = ", k, ": r-hat removes each pretested arm's means (and the data tell the two apart)"),
         abs(r_hat_of(d) - rh) <= 1e-12 && abs(rh - indep_r_hat(d, centered = FALSE)) > 0.01)
  for (type in c("O3", "O5w", "O5")) {
    w_kept <- if (type == "O5w") 1 - rh^2 else 1
    o <- own_fit(d, s, type, r_hat = rh)
    ref <- indep_fit(d, k, type, w_kept)
    expect(paste0("k = ", k, ", ", type, ": the estimates of every contrast equal the weighted refit's"),
           !isTRUE(o$failed) && max(abs(o$estimate - ref$estimate)) <= 1e-10)
    expect(paste0("k = ", k, ", ", type, ": the standard errors of every contrast equal the refits' stacked ",
                  "influences (relative 1e-6)"),
           !isTRUE(o$failed) && !anyNA(o$std_error) && max(abs(o$std_error / ref$std_error - 1)) <= 1e-6)
    if (type == "O3") {
      # Treatment | unpretested does not depend on the center (its cells
      # have z = 0 in a model saturated in the cells); the other treatment
      # contrasts do, here by 0.1% to 0.5% of their standard errors.
      is_treat <- contrast_keys(k)$contrast %in% contrasts_treat[1:3]
      expect(paste0("k = ", k, ", O3: the data make the center's variance matter for the treatment contrasts"),
             min(abs(ref$std_error[is_treat] / ref$se_without_center[is_treat] - 1)) > 1e-4)
    }
  }
}

# ---- The comparisons of the agreement checks, where they are made ------------------------------------

# agreement_rows(): absolute differences for estimates, relative for
# standard errors, within the tolerance and not beyond it; two missing
# values or two infinities of the same sign agree; one missing value fails.
ar <- function(package, direct, tolerance, relative = FALSE) {
  agreement_rows("3. Treatment | unpretested", "O1", if (relative) "std_error" else "estimate", package, direct,
                 tolerance, relative = relative)$passed
}
expect("agreement_rows(): a difference within the tolerance passes, one of twice the tolerance fails",
       identical(ar(c(0.5 + 5e-11, 0.5 + 2e-10), c(0.5, 0.5), 1e-10), c(TRUE, FALSE)) &&
         identical(ar(c(0.2 * (1 + 5e-7), 0.2 * (1 + 2e-6)), c(0.2, 0.2), 1e-6, relative = TRUE), c(TRUE, FALSE)))
expect("agreement_rows(): two NAs and two equal infinities agree; one NA, or infinities of opposite sign, fail",
       identical(ar(c(NA, Inf, NA, -Inf), c(NA, Inf, 0.5, Inf), 1e-10), c(TRUE, TRUE, FALSE, FALSE)))

# check6(): O5's pretest effects at center B against center A plus
# b (1 - m) (c_B - c_A), within 1e-8, on a stand-in fit (no package).
fake_fit6 <- function(shift) {
  at_A <- c(0.10, 0.25, 0.175)
  list(pretest_sensitivity = list(slope = 0.5, effects = data.frame(
         center = rep(c("analyzed", "observed"), each = 3), contrast = rep(contrasts_pretest, 2),
         estimate = c(at_A, at_A + 0.5 * (1 - 0.2) * (0.31 - 0.07) + shift), stringsAsFactors = FALSE)),
       missing_pretest_share = 0.2, pretest_mean_observed = 0.31, pretest_mean_analyzed = 0.07)
}
c6 <- function(shift) check6(list(k = 2L), fake_fit6(shift))
expect("check6(): a center-B difference of 5e-9 passes and one of 1e-7 fails (tolerance 1e-8); a non-finite one is not compared",
       all(c6(5e-9)$passed) && !any(c6(1e-7)$passed) && all(is.na(c6(Inf)$passed)) &&
         identical(unique(c6(0)$tolerance), 1e-8))

# check7_refits(): O5's failed resamples must exceed REF's by fewer than 50
# (protocol, check 7); a bootstrap that failed fails the check.
c7r <- function(o5, ref) check7_refits("excess failed resamples (drop half)", list(failures = ref), list(failures = o5))
expect("check7_refits(): 49 more failed resamples pass; 50 and 60 more fail; fewer than REF's pass; the limit is 50",
       isTRUE(c7r(149, 100)$passed) && identical(c7r(150, 100)$passed, FALSE) && identical(c7r(160, 100)$passed, FALSE) &&
         isTRUE(c7r(100, 160)$passed) && identical(as.numeric(c7r(100, 100)$tolerance), 50) &&
         identical(check7_refits("x", simpleError("boot"), list(failures = 1))$passed, FALSE))

# check7_estimates() on fixed data whose two kept participants share the
# outcome 1 (built from sin() and cos(); no random number), against the
# protocol's text computed here by another route (glm.fit() on a design
# written out, the risks predicted by hand): the kept participants' risks
# set to their outcome, and the model without the indicator fitted to the
# other analyzed participants. The package's result is a stand-in that
# holds those values, so a change of check7_estimates() that moves its own
# computation fails here before any run reaches check 7.
fixed_binary_data <- function() {
  cells <- expand.grid(pretested = c(1L, 0L), cond = 0:1)
  g <- rep(seq_len(nrow(cells)), each = 30L)
  pretested <- cells$pretested[g]
  treat <- cells$cond[g]
  i <- seq_along(g)
  x <- 1.2 * sin(1.7 * i) + 0.3 * cos(0.37 * i)
  y <- as.integer(0.9 * x + 1.1 * cos(2.3 * i + 0.4) + 0.5 * treat + 0.3 * pretested > 0.3)
  lost_post <- i %% 9L == 4L
  y_post <- ifelse(lost_post, NA, y)
  # The first analyzed pretested participant with outcome 1 in each arm
  # loses the pretest: two kept participants who share the outcome 1.
  first1 <- function(a) which(pretested == 1L & treat == a & !lost_post & y == 1L)[1L]
  lost_pre <- i %in% c(first1(0L), first1(1L))
  data.frame(y_post = y_post, treat = treat, cond = treat, pretested = pretested,
             y_pre_full = ifelse(pretested == 1L, x, NA), y_pre = ifelse(pretested == 1L & !lost_pre, x, NA))
}
db <- fixed_binary_data()
indep_check7 <- function(d, set_kept = TRUE) {
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1L
  hx <- pre & !is.na(d$y_pre)
  kept <- an & pre & !hx
  z <- ifelse(hx, d$y_pre - mean(d$y_pre[an & hx]), 0)
  design <- function(t) cbind(1, t, d$pretested, t * d$pretested, z)
  rows <- which(an & !kept)
  b <- stats::glm.fit(design(d$treat)[rows, ], d$y_post[rows], family = stats::binomial())$coefficients
  risk <- function(t) {
    p <- stats::plogis(drop(design(rep(t, nrow(d))) %*% b))
    if (set_kept) p[kept] <- d$y_post[kept]
    p
  }
  r1 <- risk(1)
  r0 <- risk(0)
  r <- c(t1p1 = mean(r1[an & pre]), t0p1 = mean(r0[an & pre]), t1p0 = mean(r1[an & !pre]), t0p0 = mean(r0[an & !pre]))
  seven <- function(g) {
    c(g((r[["t1p1"]] + r[["t1p0"]]) / 2) - g((r[["t0p1"]] + r[["t0p0"]]) / 2),
      g(r[["t1p1"]]) - g(r[["t0p1"]]) - g(r[["t1p0"]]) + g(r[["t0p0"]]),
      g(r[["t1p1"]]) - g(r[["t0p1"]]), g(r[["t1p0"]]) - g(r[["t0p0"]]),
      g(r[["t0p1"]]) - g(r[["t0p0"]]), g(r[["t1p1"]]) - g(r[["t1p0"]]),
      g((r[["t1p1"]] + r[["t0p1"]]) / 2) - g((r[["t1p0"]] + r[["t0p0"]]) / 2))
  }
  list(risks = r, difference = seven(identity), log_ratio = seven(log), kept = sum(kept),
       outcomes = sort(unique(d$y_post[kept])))
}
ref7 <- indep_check7(db)
res5_standin <- list(risks = data.frame(risk = unname(ref7$risks)),
                     effects = data.frame(scale = rep(c("Risk difference", "Risk ratio"), each = 7),
                                          contrast = rep(contrasts_all, 2),
                                          estimate = c(ref7$difference, exp(ref7$log_ratio)), stringsAsFactors = FALSE))
e7 <- check7_estimates(db, list(k = 2L, outcome = "binary"), res5_standin)
expect("check7_estimates(): the fixed data hold two kept participants who share the outcome 1, and the reading matters",
       ref7$kept == 2L && identical(ref7$outcomes, 1L) &&
         max(abs(indep_check7(db, set_kept = FALSE)$risks - ref7$risks)) > 1e-3)
expect("check7_estimates(): the four risks and the seven contrasts on both scales equal the protocol's computation",
       nrow(e7) == 18L && all(e7$passed) && max(e7$abs_diff) <= 1e-9 && identical(unique(e7$tolerance), 1e-6) &&
         identical(as.integer(table(e7$scale)), c(4L, 7L, 7L)))

# check5()'s call of check_solomon_missing() (protocol, check 5): the data's
# posttests, arms, pretest conditions, and pretests with the lost ones
# missing, with control "0" for several treatments; on a stand-in that
# returns this script's own values as item 7d, every quantity is compared
# and passes, and without item 7d none is compared.
seen <- NULL
item7d <- NULL
check_solomon_missing <- function(...) {
  seen <<- list(...)
  list(missing_pretest_arm_check = item7d)
}
for (k in 2:3) {
  d <- fixed_fit_data(k, 30L)
  s <- list(k = k)
  ac <- arm_check(d, s)
  item7d <- data.frame(comparison = arm_comparisons(k), statistic = vapply(ac, `[[`, 0, "t"),
                       g = vapply(ac, `[[`, 0, "g"), p.value = vapply(ac, `[[`, 0, "p"),
                       fisher_p = vapply(ac, `[[`, 0, "fisher_p"), stringsAsFactors = FALSE)
  x <- check5(d, s, ac)
  expect(paste0("k = ", k, ": check 5 gives check_solomon_missing() the pretests with the lost ones missing"),
         identical(seen[[1]], d$y_post) && identical(seen[[2]], d$treat) && identical(seen[[3]], d$pretested) &&
           identical(seen[[4]], d$y_pre) && identical(seen$control, if (k > 2L) "0" else NULL) &&
           nrow(x) == 4L * (k - 1L) && all(x$passed))
  item7d <- NULL
  expect(paste0("k = ", k, ": without item 7d, check 5's rows are not compared"), all(is.na(check5(d, s, ac)$passed)))
}
rm(check_solomon_missing)

# routed(): a warning of an agreement check's own call reaches the harness
# under the class "missing_pretest_agreement_warning", named by check and
# by its own class, and not as the replication's; counted() muffles none
# inside it, and its classes are restored after.
caught <- list()
counted_classes$known <- "solomonR_hc3_leverage_warning"
value <- withCallingHandlers(
  routed("4", {
    counted(warning(structure(class = c("solomonR_hc3_leverage_warning", "warning", "condition"),
                              list(message = "leverage", call = NULL))))
    warning("plain")
    7
  }),
  warning = function(w) {
    caught[[length(caught) + 1L]] <<- w
    invokeRestart("muffleWarning")
  })
expect("routed(): the checks' warnings, a counted class among them, reach the harness as agreement warnings only",
       identical(value, 7) && length(caught) == 2L &&
         all(vapply(caught, function(w) class(w)[[1L]], "") == agreement_warning_class) &&
         identical(vapply(caught, conditionMessage, ""),
                   c("agreement check 4: solomonR_hc3_leverage_warning: leverage", "agreement check 4: simpleWarning: plain")) &&
         identical(counted_classes$known, "solomonR_hc3_leverage_warning"))

# ---- The task size that carries agreement check 7 ----------------------------------------------------

with_env <- function(vars, code) {
  old <- Sys.getenv(names(vars), unset = NA)
  do.call(Sys.setenv, as.list(vars))
  on.exit(for (n in names(old)) if (is.na(old[[n]])) Sys.unsetenv(n) else do.call(Sys.setenv, as.list(old[n])))
  force(code)
}
plan <- file.path(tempdir(), "plan-142-test")
dir.create(plan, showWarnings = FALSE)
sim_write_kv(c(task_size = "25"), file.path(plan, "plan-info.csv"))
Sys.unsetenv("SOLOMONR_SMOKE_DIR")
expect("the plan's task size: 25 from the plan that SOLOMONR_SIM_PLAN names (the timing gate's)",
       identical(with_env(c(SOLOMONR_SIM_PLAN = plan), make_plan_task_size()()), 25L))
expect("the plan's task size: the study run's 500 where no plan is named",
       identical(with_env(c(SOLOMONR_SIM_PLAN = ""), make_plan_task_size()()), 500L))
stops <- function(code) inherits(tryCatch({ force(code); NULL }, error = function(e) e), "error")
expect("the plan's task size: a stop where SOLOMONR_SIM_PLAN names a folder without plan-info.csv",
       stops(with_env(c(SOLOMONR_SIM_PLAN = file.path(tempdir(), "no-such-plan")), make_plan_task_size()())))
expect("the plan's task size: a stop in smoke mode where the smoke plan is missing",
       stops(with_env(c(SOLOMONR_SMOKE_DIR = file.path(tempdir(), "no-such-smoke"), SOLOMONR_SIM_PLAN = plan),
                      make_plan_task_size()())))
smoke <- file.path(tempdir(), "smoke-142-test")
dir.create(file.path(smoke, "sim-missing-pretest", "plan"), recursive = TRUE, showWarnings = FALSE)
sim_write_kv(c(task_size = "500"), file.path(smoke, "sim-missing-pretest", "plan", "plan-info.csv"))
expect("the plan's task size: in smoke mode, from the plan under SOLOMONR_SMOKE_DIR",
       identical(with_env(c(SOLOMONR_SMOKE_DIR = smoke, SOLOMONR_SIM_PLAN = plan), make_plan_task_size()()), 500L))
unlink(c(plan, smoke), recursive = TRUE)

# ---- Result ----------------------------------------------------------------------------------------

if (length(test_failures)) {
  cat("FAILED ", length(test_failures), " of ", n_tests, " tests:\n", paste0("  ", test_failures, "\n"), sep = "")
  quit(save = "no", status = 1L)
}
cat("All", n_tests, "tests of missing-pretest-simulation.R passed.\n")
