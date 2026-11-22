# Unit tests of the issue #142 simulation script
# (missing-pretest-simulation.R) against the posted protocol: its constants,
# seeds, and tolerances; its scenario table; its data generation against
# the protocol's own code; the intercepts of the protocol; the arguments of
# every package call that the methods table names; and the task size that
# carries agreement checks 3, 4, and 7. Run from the package root:
#
#   Rscript vignettes/articles/missing-pretest-validation/missing-pretest-simulation-tests.R
#
# These tests guard against later edits that no run would show: a changed
# tolerance or seed, a loss mechanism driven by the wrong variable, or a
# method called with the wrong pretest pass every agreement check (the
# gaussian true values are checked by the preflight, which derives them
# from the generator's means). The package is not loaded: the package's
# functions are replaced here by stand-ins that return their arguments, so
# no method is fitted. The generator test draws random numbers from seed
# 20261128 (L'Ecuyer-CMRG), outside every seed the protocol reserves, only
# to compare the script's make_data() with the protocol's code on the same
# stream, one data set per scenario; nothing is estimated and no measure is
# computed. The test of the task size writes one small file in R's
# temporary folder.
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

# ---- The scenario table ---------------------------------------------------------------------------

first <- vapply(c("G", "T", "B", "C", "R", "D", "S"), function(b) min(scenarios$scenario[scenarios$block == b]), 0)
expect("472 scenarios, blocks G T B C R D S in this order, starting at 1, 361, 409, 433, 457, 461, 469",
       nrow(scenarios) == 472L && identical(unname(first), c(1, 361, 409, 433, 457, 461, 469)) &&
         !is.unsorted(match(scenarios$block, c("G", "T", "B", "C", "R", "D", "S"))))
key <- do.call(paste, scenarios[, c("block", "k", "n", "r", "share", "mech", "post", "effects")])
expect("no scenario twice", !anyDuplicated(key))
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

# ---- The task size that carries agreement checks 3, 4, and 7 -----------------------------------------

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
expect("the plan's task size: the study run's 500 without a plan",
       identical(with_env(c(SOLOMONR_SIM_PLAN = file.path(tempdir(), "no-such-plan")), make_plan_task_size()()), 500L))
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
