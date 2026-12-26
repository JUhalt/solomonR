# The confirmatory simulation study of fit_solomon_mmrm() (issue #57).
#
# Protocol (ADEMP; Morris et al., 2019), posted on issue #57 before any run:
# the third amendment (October 9, 2026), as changed by the fourth (October
# 31, 2026: the pretest center and the loss cases) and by the amendment that
# moves the gate and the run to GitHub-hosted runners, which is posted
# before the gate ("the platform amendment" below). Where this script and
# the posted texts differ, the posted texts win. The readings that the
# scripts had to make are marked "[Reading]" where they are made and listed
# in the study's pull request. The first study of this function
# (../mmrm-simulation.R) is not touched, and none of its results is used.
#
# Run it through the simulation harness (tools/sim; issue #117), from the
# root of a checkout of the pinned commit, for example a code-testing run:
#
#   Rscript tools/sim/run-local.R --study mmrm --purpose test --reps 2 --out <empty folder>
#
# or on GitHub Actions with the workflow simulation-run (study "mmrm"); see
# tools/sim/README.md. The harness writes the plan (one task per scenario
# and block of 500 replications, with its L'Ecuyer-CMRG substream), runs the
# protocol's stops before any task (study$preflight), runs the tasks, checks
# and merges them, and only then calls the summary in
# mmrm-confirmatory-summarize.R. A code-testing run or the timing gate
# writes agreement.csv and run-information.csv only, and reports no
# performance measure, no decision, no count of failed or fallback fits, and
# no optimizer.
#
# Smoke mode (issue #140): with SOLOMONR_SMOKE_DIR set, the contract plans,
# runs, and summarizes the scenarios in `smoke_scenarios` in that folder, in
# this process, with SOLOMONR_SMOKE_REPS replications (default 2), the
# code-testing base seed, the preflight, every method, and every agreement
# check; it stops if an agreement check fails.
# tools/check-validation-scripts.R runs it. Only there may mmrm be another
# version than the protocol's 0.3.18.
#
# ADEMP in brief (the protocol has the details):
# - Aims: whether the 95% intervals of fit_solomon_mmrm() hold their error
#   rate and its estimates are unbiased with 10 to 120 participants per
#   group, and where the limits that the literature gives begin.
# - Data: three posttests, 28 scenarios: the main grid (1 to 20) of five
#   group sizes by four kinds of missing posttests; strong selection (S1, 21
#   to 23); unequal spread in the two arms (S2, 24 to 26); and a covariance
#   outside the fallback family (S3, 27 and 28).
# - Estimands: the 22 rows of fit$effects.
# - Methods. Judged: M1, the function at its defaults; M2, with df =
#   "satterthwaite"; M7 and M8, the same two without the pretest. Described:
#   M3, M4, M6, M9, M10, and M11 (see "Methods" below).
# - Performance: the miss rate of the 95% interval, bias, empirical and
#   model standard errors, with Monte Carlo standard errors; rules 1 and 3
#   at .05/2,838, a test-based rule for fit failures, and what each failure
#   leads to (mmrm-confirmatory-summarize.R).
#
# References (APA 7):
# Kenward, M. G., & Molenberghs, G. (1998). Likelihood based frequentist
#   inference when data are missing at random. Statistical Science, 13(3),
#   236-247. https://doi.org/10.1214/ss/1028905886
# L'Ecuyer, P., Simard, R., Chen, E. J., & Kelton, W. D. (2002). An
#   object-oriented random-number package with many long streams and
#   substreams. Operations Research, 50(6), 1073-1075.
#   https://doi.org/10.1287/opre.50.6.1073.358
# Mallinckrodt, C. H., Lane, P. W., Schnell, D., Peng, Y., & Mancuso, J. P.
#   (2008). Recommendations for the primary analysis of continuous endpoints
#   in longitudinal clinical trials. Drug Information Journal, 42(4),
#   303-319. https://doi.org/10.1177/009286150804200402
# Maruo, K., Ishii, R., Yamaguchi, Y., Doi, M., & Gosho, M. (2020). A note
#   on the bias of standard errors when orthogonality of mean and variance
#   parameters is not satisfied in the mixed model for repeated measures
#   analysis. Statistics in Medicine, 39(9), 1264-1274.
#   https://doi.org/10.1002/sim.8474
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086

source(file.path("tools", "sim", "contract.R"))

cf_dir <- file.path("vignettes", "articles", "mmrm-validation", "confirmatory")
source(file.path(cf_dir, "mmrm-confirmatory-m6.R"))

# ---- Constants of the protocol -------------------------------------------------------

mmrm_version <- "0.3.18"       # "The script stops if mmrm is not 0.3.18"
sds <- c(1, 1, 1.2, 1.4)       # baseline, then three posttests (control arms)
delta <- c(0.50, 0.40, 0.30)   # treatment effect among unpretested participants
sens <- c(0.30, 0.15, 0.05)    # Pretest x Treatment
pre <- c(0.25, 0.20, 0.12)     # pretest effect among controls
first_missing <- c(control = 0.05, treatment = 0.10)
rate <- list(moderate = c(control = 0.08, treatment = 0.12),
             heavy = c(control = 0.20, treatment = 0.30))
# The correlations of the baseline and the three posttests: the main
# design's, .6 to the power of the lag, and level S3's.
correlations <- list(
  main = outer(0:3, 0:3, function(i, j) 0.6^abs(i - j)),
  S3 = matrix(c(1, .5, .4, .4,
                .5, 1, .4, .5,
                .4, .4, 1, .8,
                .4, .5, .8, 1), 4L, byrow = TRUE))
study_task_size <- 500L
described_reps <- 2000L        # S2, S3, and M9 run replications 1 to 2,000
check4_reps <- 3L              # agreement check 4: the first 3 replications
z_95 <- stats::qnorm(0.975)

contrasts_treat <- c("ATE (avg over pretest)", "Pretest x Treatment", "Treatment | pretested",
                     "Treatment | unpretested")
contrasts_pretest <- c("Pretest effect | control", "Pretest effect | treated", "Pretest main effect")
contrasts_all <- c(contrasts_treat, contrasts_pretest)
contrast_change <- "Change in Pretest x Treatment"
occasions <- c("1", "2", "3")

# ---- Scenarios -----------------------------------------------------------------------

# The scenario table in the order that the platform amendment fixes, which
# fixes the scenarios' streams: the main grid with the group size as the
# slower factor, then S1, S2, and S3. `missing` names the missing posttests:
# "none"; "mcar", the heavy rates with odds 1; "mar_moderate" and
# "mar_heavy", odds 2 (odds 4 in S1). `last_share` is the expected share of
# a treated group observed at the last occasion, as posted under "Size" (by
# numerical integration), and `expected_last` that share times n, the
# protocol's m-bar; both are given for the main grid and S1, for which it is
# posted.
build_scenarios <- function() {
  one <- function(level, n, missing, rates, odds, h, corr, last_share) {
    data.frame(level = level, n = n, missing = missing, rates = rates, odds = odds, h = h, corr = corr,
               last_share = last_share, stringsAsFactors = FALSE)
  }
  main <- function(n) {
    one("main grid", n, c("none", "mcar", "mar_moderate", "mar_heavy"), c("none", "heavy", "moderate", "heavy"),
        c(1, 1, 2, 2), 1, "main", c(1, .441, .700, .451))
  }
  sc <- rbind(
    do.call(rbind, lapply(c(10L, 20L, 30L, 60L, 120L), main)),
    one("S1", c(20L, 60L, 120L), "mar_heavy", "heavy", 4, 1, "main", .468),
    one("S2", c(20L, 60L, 120L), "mar_heavy", "heavy", 2, 2, "main", NA_real_),
    one("S3", c(10L, 20L), "mar_heavy", "heavy", 2, 1, "S3", NA_real_))
  data.frame(scenario = seq_len(nrow(sc)), sc, expected_last = sc$n * sc$last_share, stringsAsFactors = FALSE)
}
scenarios <- build_scenarios()
if (!identical(as.integer(table(factor(scenarios$level, c("main grid", "S1", "S2", "S3")))), c(20L, 3L, 3L, 2L))) {
  stop("The scenario table does not have the protocol's 28 scenarios.", call. = FALSE)
}

# Which methods run in a scenario ("Methods", "Judged" and "Described").
# - M1: the function at its defaults. M2: df = "satterthwaite".
# - M7, M8: M1 and M2 without the pretest. Main grid only.
# - M4: fit_solomon_glm() at each occasion on the participants observed
#   there. The MAR scenarios of the main grid with 30, 60, and 120 per group.
# - M6: M1's estimates with standard errors from the observed information
#   (mmrm-confirmatory-m6.R). Main grid and S1.
# - M9: the fallback forced, with the function's inference (first-order
#   Kenward-Roger). M9J: a refit with M9's structure, the
#   "Empirical-Jackknife" covariance, and Satterthwaite degrees of freedom
#   (call_jackknife()).
#   The main grid's scenarios with 10 and 20 per group and MCAR or MAR with
#   heavy rates, and S3.
# - M10: M1's model with an unstructured matrix for each of the four groups,
#   with Kenward-Roger. M10O: with M6's standard errors. S2.
# - M11: M1's model with "Empirical-Jackknife" and Satterthwaite. S2.
# M3 (M2's standard errors with a normal reference) and M6 with a normal
# reference are computed in the summary from the stored values.
methods_of <- function(s) {
  main <- s$level == "main grid"
  c("M1", "M2", if (main) c("M7", "M8"),
    if (main && s$n >= 30L && startsWith(s$missing, "mar")) "M4",
    if (main || s$level == "S1") "M6",
    if (runs_M9(s)) c("M9", "M9J"),
    if (s$level == "S2") c("M10", "M10O", "M11"))
}
runs_M9 <- function(s) {
  s$level == "S3" || (s$level == "main grid" && s$n <= 20L && s$missing %in% c("mcar", "mar_heavy"))
}
# The replication above which a scenario runs nothing: 2,000 in S2 and S3.
# M9 does not run above it either (platform amendment, "The replications of
# S2, S3, and M9").
scenario_limit <- function(s) if (s$level %in% c("S2", "S3")) described_reps else Inf

# [Reading] The smoke scenarios: small ones that together run every method
# and make every agreement check. 1: complete data, for check 3; 4 and 8: M9;
# 11: M4; 24: M10 and M11; 27: S3's covariance.
smoke_scenarios <- c(1L, 4L, 8L, 11L, 24L, 27L)

# ---- Data ----------------------------------------------------------------------------

# The intercept `a` of an arm: the value at which the dropout probability,
# averaged over a standard normal score, equals the arm's rate (protocol,
# "The intercept"), by numerical integration.
intercept_for <- function(p, odds) {
  average <- function(a) {
    stats::integrate(function(z) stats::plogis(a + log(odds) * z) * stats::dnorm(z), -Inf, Inf, rel.tol = 1e-10)$value
  }
  stats::uniroot(function(a) average(a) - p, c(-12, 12), tol = 1e-12)$root
}
intercepts <- local({
  cache <- new.env(parent = emptyenv())
  function(rates, odds) {
    key <- paste(rates, odds)
    if (is.null(cache[[key]])) cache[[key]] <- vapply(rate[[rates]], intercept_for, 0, odds = odds)
    cache[[key]]
  }
})

# One data set, in the protocol's code and its order of draws: mvrnorm() for
# every participant, one uniform draw each for loss before the first
# posttest, then one each for dropout after the first and after the second.
# `deviation` holds the posttests without the group means.
scenario_data <- function(s) {
  n <- s$n
  h <- s$h
  corr <- correlations[[s$corr]]
  g <- rep(1:4, each = n)
  treat <- c(1, 0, 1, 0)[g]
  pretested <- c(1, 1, 0, 0)[g]
  arm <- ifelse(treat == 1, "treatment", "control")
  z <- MASS::mvrnorm(4 * n, rep(0, 4), diag(sds) %*% corr %*% diag(sds))
  b <- corr[2:4, 1] * sds[2:4]
  z[, 2:4] <- outer(z[, 1], b) + (z[, 2:4] - outer(z[, 1], b)) * ifelse(treat == 1, h, 1)
  sd_arm <- function(t) sqrt(b[t]^2 + ifelse(treat == 1, h, 1)^2 * (sds[t + 1]^2 - b[t]^2))
  mu <- sapply(1:3, function(t) pre[t] * pretested + delta[t] * treat + sens[t] * treat * pretested)
  y <- mu + z[, 2:4]
  last <- rep(3L, 4 * n)
  if (s$missing != "none") {
    a <- intercepts(s$rates, s$odds)
    last[stats::runif(4 * n) < first_missing[arm]] <- 0L
    for (t in 1:2) {
      zt <- (y[, t] - mu[, t]) / sd_arm(t)
      p <- stats::plogis(a[arm] + log(s$odds) * zt)
      last[last == 3L & stats::runif(4 * n) < p] <- t
    }
  }
  list(group = g, treat = treat, pretested = pretested, y_pre = ifelse(pretested == 1, z[, 1], NA), y = y,
       deviation = z[, 2:4], last = last)
}

# The data as M1 gets them: a row for each participant and occasion, with
# the pretest in every row of a pretested participant, and NA where a
# posttest is missing (fourth amendment, change 1). `shifted = FALSE` leaves
# the group means out (agreement check 2).
to_long <- function(d, shifted = TRUE) {
  y <- if (shifted) d$y else d$deviation
  y[outer(d$last, 1:3, `<`)] <- NA
  data.frame(id = rep(seq_along(d$treat), 3L), occasion = rep(1:3, each = length(d$treat)), treat = rep(d$treat, 3L),
             pretested = rep(d$pretested, 3L), y_pre = rep(d$y_pre, 3L), y_post = as.vector(y))
}

# The estimated mean pretest at which M1 centers (fourth amendment, change
# 1: the pretested participants with a posttest at any occasion, each once),
# its variance, and its degrees of freedom.
center_of <- function(d) {
  x <- d$y_pre[d$pretested == 1 & d$last >= 1L]
  list(mean = mean(x), variance = stats::var(x) / length(x), df = length(x) - 1)
}

# The data that M9, M10, and M11 give .mmrm_fit_contrasts(), prepared as
# fit_solomon_mmrm() prepares M1's: the observed posttests, the pretest
# centered at M1's mean (0 for the unpretested), and `pgrp`, the groups of
# participants with a covariance matrix of their own: the two pretest
# conditions, or, for M10, the four groups. A stop before any task checks
# that this preparation reproduces M1's effects (preflight_mmrm()).
prepare_observed <- function(d, four = FALSE) {
  long <- to_long(d)
  center <- center_of(d)
  condition <- ifelse(long$pretested == 1, "pretested", "unpretested")
  o <- data.frame(y = long$y_post, treat = as.integer(long$treat), pretested = as.integer(long$pretested),
                  occ = factor(long$occasion, levels = 1:3), id = factor(long$id),
                  pre_obs = ifelse(long$pretested == 1, long$y_pre - center$mean, 0),
                  pgrp = factor(if (four) paste(condition, ifelse(long$treat == 1, "treatment", "control")) else condition))
  o[!is.na(o$y), , drop = FALSE]
}

# ---- The rows a replication stores -----------------------------------------------------

# The 22 estimands, in the order in which a method's rows hold them.
estimands <- rbind(expand.grid(contrast = contrasts_all, occasion = occasions, stringsAsFactors = FALSE)[2:1],
                   data.frame(occasion = "3 vs 1", contrast = contrast_change, stringsAsFactors = FALSE))
estimand_key <- paste(estimands$occasion, estimands$contrast, sep = "\r")
is_pretest <- estimands$contrast %in% contrasts_pretest
# M4 has no Change in Pretest x Treatment: it is one fit for each occasion.
estimands_of <- function(method) if (method == "M4") 1:21 else 1:22

# The true value of each estimand (protocol, "Estimands").
true_values <- c(rbind(delta + sens / 2, sens, delta + sens, delta, pre, pre + sens, pre + sens / 2), sens[3L] - sens[1L])

# The groups, as fit$observed names them, in the order of `group`.
group_names <- c("treatment + pretest", "control + pretest", "treatment", "control")

# The structures and optimizers, stored as whole numbers. 0: no structure
# converged, or the call stopped.
structure_codes <- c(unstructured = 1L, `heterogeneous Toeplitz` = 2L, `heterogeneous AR(1)` = 3L,
                     `heterogeneous compound symmetry` = 4L)
optimizer_names <- c("L-BFGS-B", "BFGS", "CG", "nlminb", "another")

# The warning classes that are muffled and counted for each method's calls.
# A warning of any other class is not muffled here: the harness's contract
# then records its class and message (tools/sim/contract.R).
warning_classes <- function(method) {
  if (method == "M4") return(c("simpleWarning", "solomonR_hc3_leverage_warning"))
  c("simpleWarning", if (method %in% c("M1", "M2", "M7", "M8")) "solomonR_mmrm_fallback_warning")
}

# The methods of a scenario that call a fitting function of their own. (M2
# and M8 do so only where M1 or M7 failed or fell back.)
fitted_methods <- function(s) setdiff(methods_of(s), c("M6", "M10O"))

# The rows of a scenario: `type` "effect", an estimate with its standard
# error and degrees of freedom; and `type` "data", one number in `estimate`:
# - "structure": the covariance structure of each method's fit
#   (`structure_codes`). The method "M1 comparator" is the extra fit that
#   fit_solomon_mmrm() makes for its `sensitization_check` (issue #143): the
#   model without the pretest. It is no method of the protocol. Its
#   structure, and whether it failed, are kept apart from M1's;
# - "optimizer": the optimizer that mmrm used (`optimizer_names`), recorded
#   in the study run only (platform amendment, "The optimizer");
# - "warnings": the warnings of a method's calls, by class;
# - "observed": the posttests observed in each group at each occasion;
# - "generator": 1 if a fit moved the state of the random-number generator
#   (platform amendment, "The scenario table, the streams, and the seeds").
layout_of <- function(s) {
  effect <- function(m) {
    i <- estimands_of(m)
    data.frame(method = m, type = "effect", occasion = estimands$occasion[i], contrast = estimands$contrast[i],
               stringsAsFactors = FALSE)
  }
  data_rows <- function(method, type, occasion = "", contrast = "") {
    data.frame(method = method, type = type, occasion = occasion, contrast = contrast, stringsAsFactors = FALSE)
  }
  fitted <- fitted_methods(s)
  mixed <- setdiff(fitted, "M4")
  out <- do.call(rbind, c(
    lapply(methods_of(s), effect),
    list(data_rows(append(mixed, "M1 comparator", 1L), "structure"), data_rows(mixed, "optimizer")),
    lapply(fitted, function(m) data_rows(m, "warnings", contrast = warning_classes(m))),
    list(data_rows("data", "observed", rep(occasions, each = 4L), rep(group_names, 3L)), data_rows("data", "generator"))))
  rownames(out) <- NULL
  out
}
layouts <- lapply(seq_len(nrow(scenarios)), function(i) layout_of(scenarios[i, , drop = FALSE]))
# The row numbers of each method's effects, and of each kind of data row.
layout_rows <- lapply(layouts, function(l) {
  split(seq_len(nrow(l)), factor(paste(l$type, l$method), unique(paste(l$type, l$method))))
})

# The status of a row, stored as a whole number.
# 1 "ok"; 2 "undefined", an estimate, standard error, or degrees of freedom
# that is not finite, or a standard error that is not positive; 3 "error", a
# call that stopped; 4 "not_converged", a call that stopped because no
# structure converged; these three are failed fits (platform amendment, "A
# failed fit of a method"). 5 "not_run", above replication 2,000 in S2, S3,
# and M9's rows. 6 "not_unstructured", observed-information standard errors
# (M6, M10O) of a fit that did not use the unstructured matrix, for which
# the protocol defines none. 7 "missing", a data row without a value, such
# as the optimizer of a fit that was not made. 8 "not_recorded", the
# optimizer in any run but the study run.
status_codes <- c(ok = 1L, undefined = 2L, error = 3L, not_converged = 4L, not_run = 5L, not_unstructured = 6L,
                  missing = 7L, not_recorded = 8L)
failed_codes <- status_codes[c("undefined", "error", "not_converged")]

# ---- The run's purpose -------------------------------------------------------------------

# The purpose of the run that this process belongs to: "smoke" in the smoke
# mode of tools/check-validation-scripts.R; "test", "gate", or "study" as
# the plan says (plan-info.csv in SOLOMONR_SIM_PLAN); "unknown" where
# neither is set, as in the unit tests. The smoke mode is known by
# SOLOMONR_SMOKE_DIR without SOLOMONR_SIM_STAGE: a stage of the harness is
# never taken for it. A plan that cannot be read, or that names no purpose,
# stops the process.
run_purpose <- function() {
  plan <- Sys.getenv("SOLOMONR_SIM_PLAN")
  if (nzchar(Sys.getenv("SOLOMONR_SMOKE_DIR")) && !nzchar(Sys.getenv("SOLOMONR_SIM_STAGE"))) return("smoke")
  if (!nzchar(plan)) return("unknown")
  purpose <- sim_read_kv(file.path(plan, "plan-info.csv"))["purpose"]
  if (!unname(purpose) %in% c("test", "gate", "study")) stop("The plan's purpose cannot be read.", call. = FALSE)
  unname(purpose)
}
this_run <- local({
  value <- NULL
  function() {
    if (is.null(value)) value <<- run_purpose()
    value
  }
})

# The version of mmrm must be the protocol's. The stop fails closed: it
# applies unless the run is known to be the smoke mode, which installs the
# current packages and records the version instead (platform amendment, "The
# stops before any task" and "Code-testing runs").
mmrm_version_ok <- function(version, purpose) {
  identical(as.character(version), mmrm_version) || identical(purpose, "smoke")
}

# Loads mmrm's namespace, and returns the warnings of loading it. The
# package TMB, which mmrm uses, warns when it is loaded if it was built with
# another version of Matrix. That warning would come in the first
# replication of each R process and be stored there as a warning of M1, so
# that a task would differ from the same task run again in another process
# (the merge's replay). So mmrm is loaded before the first fit. The version
# is checked here too, in every process that runs a task.
load_mmrm <- function() {
  said <- character()
  if (!isNamespaceLoaded("mmrm")) {
    withCallingHandlers(loadNamespace("mmrm"), warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  }
  version <- getNamespaceVersion("mmrm")
  if (!mmrm_version_ok(version, this_run())) {
    stop("The protocol needs mmrm ", mmrm_version, "; this process has ", version, ".", call. = FALSE)
  }
  said
}

# ---- Calls of the package --------------------------------------------------------------

# Evaluates `expr` with its warnings of the known classes muffled and
# counted (protocol, "Failures and warnings"); an error is returned as the
# condition, so that a call that stops is a failed fit, not a fault of the
# task.
counted_classes <- new.env(parent = emptyenv())
counted_classes$known <- character()
counted <- function(expr) {
  classes <- character()
  value <- tryCatch(withCallingHandlers(expr, warning = function(w) {
    cl <- class(w)[[1L]]
    if (cl %in% counted_classes$known) {
      classes <<- c(classes, cl)
      invokeRestart("muffleWarning")
    }
  }), error = function(e) e)
  list(value = value, warnings = classes)
}
failed <- function(x) inherits(x, "error")
failure_status <- function(e) {
  if (grepl("did not converge", conditionMessage(e), fixed = TRUE)) "not_converged" else "error"
}

package_internal <- function(name) get(name, envir = asNamespace("solomonR"), inherits = FALSE)

# The judged calls, as the protocol writes them, and M4's.
call_M1 <- function(long) fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
call_M2 <- function(long) {
  fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, df = "satterthwaite", data = long)
}
call_M7 <- function(long) fit_solomon_mmrm(y_post, treat, pretested, id, occasion, data = long)
call_M8 <- function(long) {
  fit_solomon_mmrm(y_post, treat, pretested, id, occasion, df = "satterthwaite", data = long)
}
call_M4 <- function(one) fit_solomon_glm(y_post, treat, pretested, y_pre, data = one)
# M9 and M10 call the function's internal fit. (M9 needs its argument
# `structures`; for M9J and M11, which need `vcov`, see call_jackknife().)
call_internal <- function(d, df = "kenward-roger", four = FALSE, ...) {
  package_internal(".mmrm_fit_contrasts")(prepare_observed(d, four), occasions, pre = TRUE, grouped = TRUE, df = df,
                                          conf_level = 0.95, center = center_of(d)[c("variance", "df")], ...)
}

# ---- Values --------------------------------------------------------------------------------

# A method's values: the status, estimate, standard error, and degrees of
# freedom of its estimands, in their order.
method_values <- function(estimate, std_error, df) {
  ok <- is.finite(estimate) & is.finite(std_error) & std_error > 0 & is.finite(df)
  list(status = unname(ifelse(ok, status_codes[["ok"]], status_codes[["undefined"]])), estimate = estimate,
       std_error = std_error, df = df)
}
no_values <- function(k, status) {
  list(status = rep(status_codes[[status]], k), estimate = rep(NA_real_, k), std_error = rep(NA_real_, k),
       df = rep(NA_real_, k))
}
# The values of an effects table of the package. A contrast of the protocol
# that the table lacks is a fault, not a failed fit.
table_values <- function(e, keys = estimand_key) {
  occasion <- if ("occasion" %in% names(e)) as.character(e$occasion) else ""
  i <- match(keys, paste(occasion, e$contrast, sep = "\r"))
  if (anyNA(i)) stop("The effects table lacks a contrast of the protocol.", call. = FALSE)
  method_values(e$estimate[i], e$std.error[i], e$df[i])
}

# The weights of the 22 contrasts over the fixed effects named `beta`, with
# the pretest at its center, 0: rows in the order of `estimands`. The
# fixed effects are those of y ~ occ * treat * pretested (+ occ:pre_obs) in
# R's default treatment coding.
contrast_weights <- local({
  cache <- new.env(parent = emptyenv())
  build <- function(beta) {
    cell <- function(t, treated, pretested) {
      w <- stats::setNames(numeric(length(beta)), beta)
      put <- function(term, value) {
        if (t > 1L) w[[paste0("occ", t, if (nzchar(term)) paste0(":", term))]] <<- value
        w[[if (nzchar(term)) term else "(Intercept)"]] <<- value
      }
      put("", 1)
      put("treat", treated)
      put("pretested", pretested)
      put("treat:pretested", treated * pretested)
      w
    }
    if (!all(c("(Intercept)", "occ2", "occ3", "occ2:treat:pretested", "occ3:treat:pretested") %in% beta)) {
      stop("The fixed effects are not in R's default treatment coding.", call. = FALSE)
    }
    rows <- lapply(1:3, function(t) {
      tp <- cell(t, 1, 1)
      cp <- cell(t, 0, 1)
      tu <- cell(t, 1, 0)
      cu <- cell(t, 0, 0)
      rbind(((tp - cp) + (tu - cu)) / 2, (tp - cp) - (tu - cu), tp - cp, tu - cu, cp - cu, tp - tu,
            ((cp - cu) + (tp - tu)) / 2)
    })
    out <- do.call(rbind, rows)
    rbind(out, out[16L, ] - out[2L, ])
  }
  function(beta) {
    key <- paste(beta, collapse = "\r")
    if (is.null(cache[[key]])) cache[[key]] <- build(beta)
    cache[[key]]
  }
})

# The variance of each contrast under a covariance matrix of the fixed
# effects.
contrast_variance <- function(L, V) rowSums((L %*% V) * L)

# The standard errors and degrees of freedom of the contrasts with the
# variance of the mean pretest added to the nine pretest effects, as the
# package adds it (issue #104): the squared pretest slope of the occasion
# times that variance, with Welch-Satterthwaite degrees of freedom. `df`
# holds the degrees of freedom without it (NULL to leave them out).
add_center <- function(variance, df, slopes, center) {
  extra <- numeric(length(variance))
  extra[is_pretest] <- unname(slopes[estimands$occasion[is_pretest]])^2 * center$variance
  if (!is.null(df)) {
    i <- which(extra > 0)
    df[i] <- (variance[i] + extra[i])^2 / (variance[i]^2 / df[i] + extra[i]^2 / center$df)
  }
  list(std_error = sqrt(variance + extra), df = df)
}

# M2 from M1's stored fit, or M8 from M7's (protocol, "Judged"): the same
# estimates; standard errors from the stored unadjusted covariance; degrees
# of freedom from mmrm::df_1d() on the stored object; and for M2's pretest
# effects the variance of the mean pretest. The degrees of freedom of the
# other contrasts are those in the first fit's table, where the package took
# them from mmrm::df_1d() on the same object with the same weights, so they
# are not computed a second time.
one_df <- function(model, weights) mmrm::df_1d(model, weights)$df
values_unadjusted <- function(fit, first, center) {
  model <- fit$model
  L <- contrast_weights(names(model$beta_est))
  variance <- contrast_variance(L, model$beta_vcov)
  if (!isTRUE(fit$pretest)) return(method_values(first$estimate, sqrt(variance), first$df))
  df <- first$df
  df[is_pretest] <- vapply(which(is_pretest), function(i) one_df(model, L[i, ]), 0)
  a <- add_center(variance, df, fit$pretest_slope, center)
  method_values(first$estimate, a$std_error, a$df)
}

# M9J and M11: M1's model with mmrm's "Empirical-Jackknife" covariance and
# Satterthwaite degrees of freedom, with one of the fallback structures
# (`structures`) or, as M1, with the unstructured matrix and all of them to
# fall back on.
#
# [Reading] The protocol gives .mmrm_fit_contrasts() the argument `vcov` for
# this. It makes the same fit as this function, and gets the degrees of
# freedom of each contrast from mmrm::df_1d(), which multiplies a matrix of
# one row for each posttest by one with a block for each participant, most
# of it zeros. With 120 participants per group that takes seconds for each
# of the 22 contrasts, so that a task of 500 replications of S2 would run
# far beyond the 6 hours that a job may take. jackknife_df() makes the same
# product without the zeros. A stop before any task compares the two
# (platform amendment, "The stops before any task").
jackknife_model <- function(observed, structure) {
  f <- stats::as.formula(sprintf("y ~ occ * treat * pretested + occ:pre_obs + %s(occ | pgrp / id)", structure))
  model <- tryCatch(mmrm::mmrm(f, data = observed, reml = TRUE, method = "Satterthwaite", vcov = "Empirical-Jackknife"),
                    error = function(e) NULL)
  if (is.null(model) || !identical(as.integer(mmrm::component(model, "convergence")), 0L)) NULL else model
}
# The degrees of freedom of the contrasts in the rows of `L` (mmrm 0.3.18,
# h_df_1d_sat_empirical()): tr(M)^2 / sum(M^2) with M = W'W, where W has a
# row for each row of G, mmrm's stored matrix, and a column for each
# participant: G's block of that participant times the contrast.
jackknife_df <- function(G, L) {
  k <- nrow(G)
  p <- ncol(L)
  subjects <- ncol(G) / p
  if (!is.matrix(G) || subjects != round(subjects)) stop("mmrm's matrix for the jackknife is not there.", call. = FALSE)
  blocks <- aperm(array(G, c(k, p, subjects)), c(1L, 3L, 2L))
  dim(blocks) <- c(k * subjects, p)
  vapply(seq_len(nrow(L)), function(i) {
    M <- crossprod(matrix(blocks %*% L[i, ], k))
    sum(diag(M))^2 / sum(M^2)
  }, 0)
}
call_jackknife <- function(d, structures = NULL) {
  observed <- prepare_observed(d)
  fallbacks <- package_internal(".mmrm_fallbacks")
  used <- "unstructured"
  model <- if (is.null(structures)) jackknife_model(observed, "us")
  if (is.null(model)) {
    if (is.null(structures)) structures <- names(fallbacks)
    models <- lapply(stats::setNames(nm = structures), function(x) jackknife_model(observed, x))
    models <- models[!vapply(models, is.null, TRUE)]
    if (!length(models)) stop("The model did not converge with any of its structures.", call. = FALSE)
    best <- which.min(vapply(models, stats::AIC, 0))
    model <- models[[best]]
    used <- fallbacks[[names(models)[[best]]]]
  }
  beta <- model$beta_est
  L <- contrast_weights(names(beta))
  slopes <- stats::setNames(beta[paste0("occ", occasions, ":pre_obs")], occasions)
  a <- add_center(contrast_variance(L, model$beta_vcov_adj), jackknife_df(model$empirical_g_mat, L), slopes, center_of(d))
  list(effects = data.frame(estimands, estimate = drop(L %*% beta), std.error = a$std_error, df = a$df), model = model,
       covariance = used)
}

# M6 from M1's fit, and M10O from M10's: the estimates and degrees of
# freedom of that fit, with standard errors from the observed information.
# A variance that is negative, or a matrix without an inverse on the way to
# it (m6_covariance()), gives no standard error, and the row is undefined.
values_observed <- function(model, first, slopes, center) {
  V <- m6_covariance(m6_design(model))$observed
  variance <- contrast_variance(contrast_weights(names(model$beta_est)), V)
  variance[!is.finite(variance) | variance <= 0] <- NA_real_
  method_values(first$estimate, add_center(variance, NULL, slopes, center)$std_error, first$df)
}

# ---- Agreement checks -----------------------------------------------------------------------

check_names <- c(c1 = "1. M2 and M8 = the function called", c2 = "2. equivariance", c3 = "3. complete data",
                 c4 = "4. M6 = a numerical Hessian")

# The replications on which checks 1 and 2 are made: the first 20, or the
# first 100 at 10 and 20 per group.
check_reps <- function(s) if (s$n <= 20L) 100L else 20L
check3_reps <- 20L

# The comparisons of a scenario, in blocks: `check`; `needs`, the method
# whose fit the block compares, and `unstructured`, whether it needs that
# fit to have used the unstructured matrix; `first`, the replications on
# which it is made; and one row for each comparison, with its `quantity`,
# its tolerance, and whether that is relative to the second value. A
# replication stores the row's number, whether the comparison was made, and
# its two values; the summary computes the difference and the verdict.
#
# [Reading] Check 1 is made where M2 (M8) was computed from the stored fit.
# Where M1 (M7) failed or fell back, M2 (M8) is itself the function called
# with df = "satterthwaite", and there is nothing to compare; the number of
# calls in which one option failed or chose another structure is reported
# (failures.csv).
# [Reading] Check 3: "those of lm()" are the regressions within each pretest
# condition, lm(y ~ treat + y_pre) among the pretested and lm(y ~ treat)
# among the unpretested, whose residual degrees of freedom are the posted 2n
# - 3 and 2n - 2, because the model has a covariance matrix for each
# condition.
# The 1e-3 of check 2, and that of check 3's degrees of freedom, are the
# platform amendment's. They replace 1e-6 and 1e-5 in check 2 and an absolute
# 0.01 in check 3. Those were finer than the precision at which mmrm's
# optimizer stops by its default rule.
# [Reading] Check 4: the tolerance on the usual part is absolute, on the
# largest difference between two elements; "on the diagonal" are the 15
# variances of the fixed effects.
agreement_layout <- function(s) {
  main <- s$level == "main grid"
  block <- function(check, needs, method, first, occasion, contrast, quantity, tolerance, relative, unstructured = FALSE) {
    data.frame(check = check_names[[check]], needs = needs, unstructured = unstructured, first = first, method = method,
               occasion = occasion, contrast = contrast, quantity = quantity, tolerance = tolerance, relative = relative,
               stringsAsFactors = FALSE)
  }
  three <- function(i) list(occasion = rep(estimands$occasion[i], 3L), contrast = rep(estimands$contrast[i], 3L),
                            quantity = rep(c("estimate", "std_error", "df"), each = length(i)))
  all22 <- three(1:22)
  treat <- which(!is_pretest)
  option <- function(needs, method) {
    block("c1", needs, method, check_reps(s), c("", all22$occasion, estimands$occasion[treat]),
          c("", all22$contrast, estimands$contrast[treat]),
          c("structure", all22$quantity, rep(paste0("df = ", needs, "'s"), length(treat))),
          c(0, rep(1e-6, 66L + length(treat))), TRUE, unstructured = TRUE)
  }
  equivariance <- function(needs) {
    block("c2", needs, needs, check_reps(s), all22$occasion, all22$contrast, all22$quantity,
          rep(1e-3, 66L), rep(c(FALSE, TRUE, TRUE), each = 22L))
  }
  simple <- which(estimands$contrast %in% c("Treatment | pretested", "Treatment | unpretested"))
  hessian <- function(needs, method) {
    block("c4", needs, method, check4_reps, "", c(paste("coefficient", 1:15), "every element"),
          rep(c("variance", "usual covariance"), c(15L, 1L)), rep(c(1e-4, 1e-8), c(15L, 1L)),
          rep(c(TRUE, FALSE), c(15L, 1L)), unstructured = TRUE)
  }
  complete <- s$missing == "none"
  out <- rbind(
    option("M1", "M2"), if (main) option("M7", "M8"),
    equivariance("M1"), if (main) equivariance("M7"),
    if (complete) rbind(
      block("c3", "M1", "M1", check3_reps, estimands$occasion[1:21], estimands$contrast[1:21], "estimate", 1e-5, FALSE),
      block("c3", "M1", "M1", check3_reps, estimands$occasion[simple], estimands$contrast[simple], "std_error", 1e-3, TRUE),
      block("c3", "M1", "M1", check3_reps, estimands$occasion[simple], estimands$contrast[simple], "df", 1e-3, TRUE),
      block("c3", "M7", "M7", check3_reps, estimands$occasion, estimands$contrast, "df", 1e-3, TRUE)),
    if (main || s$level == "S1") hessian("M1", "M6"),
    if (s$level == "S2") hessian("M10", "M10O"))
  rownames(out) <- NULL
  out
}
agreement_layouts <- lapply(seq_len(nrow(scenarios)), function(i) agreement_layout(scenarios[i, , drop = FALSE]))
# The rows of each block, by check and by the method whose fit it needs.
agreement_blocks <- lapply(agreement_layouts, function(l) {
  key <- paste(l$check, l$needs)
  split(seq_len(nrow(l)), factor(key, unique(key)))
})

pair <- function(package, direct) list(package = as.numeric(package), direct = as.numeric(direct))
three_values <- function(v) c(v$estimate, v$std_error, v$df)
empty_values <- no_values(22L, "error")
values_of <- function(x) if (failed(x)) empty_values else table_values(x$effects)
structure_of <- function(x) if (failed(x)) 0L else unname(structure_codes[x$covariance])

# Check 1: the function called with df = "satterthwaite" (`package`) against
# M2 or M8 computed from the first fit (`direct`), and the degrees of freedom
# of the 13 treatment contrasts against the first fit's.
check_option <- function(again, derived, first) {
  v <- values_of(again)
  pair(c(structure_of(again), three_values(v), v$df[!is_pretest]),
       c(structure_codes[["unstructured"]], three_values(derived), first$df[!is_pretest]))
}
# Check 2: M1 or M7 on the data with the group means left out. The estimates
# must fall by the true values (`package` holds the change), and the
# standard errors and degrees of freedom stay the same.
check_equivariance <- function(again, first) {
  v <- values_of(again)
  pair(c(first$estimate - v$estimate, v$std_error, v$df), c(true_values, first$std_error, first$df))
}
# Check 3, complete data: M1 against the analyses of one occasion at a time.
check_complete <- function(d, s, first) {
  glm_rows <- lapply(1:3, function(t) {
    one <- data.frame(y_post = d$y[, t], treat = d$treat, pretested = d$pretested, y_pre = d$y_pre)
    v <- table_values(call_M4(one)$effects, paste("", contrasts_all, sep = "\r"))
    se <- function(formula, pretested) {
      b <- summary(stats::lm(formula, one[one$pretested == pretested, ]))$coefficients
      b["treat", "Std. Error"]
    }
    list(estimate = v$estimate, se = c(se(y_post ~ treat + y_pre, 1), se(y_post ~ treat, 0)))
  })
  simple <- which(estimands$contrast %in% c("Treatment | pretested", "Treatment | unpretested"))
  pair(c(first$estimate[1:21], first$std_error[simple], first$df[simple]),
       c(unlist(lapply(glm_rows, `[[`, "estimate")), unlist(lapply(glm_rows, `[[`, "se")),
         rep(c(2 * s$n - 3, 2 * s$n - 2), 3L)))
}
# Check 4: the variances of the 15 fixed effects from the analytic
# information against those from the numerical Hessian, and the usual
# covariance against mmrm's unadjusted one.
check_hessian <- function(model) {
  design <- m6_design(model)
  V <- m6_covariance(design)
  pair(c(diag(V$observed), max(abs(V$usual - model$beta_vcov))), c(diag(m6_covariance_numeric(design)), 0))
}

# The warnings of the agreement checks' own calls are not a method's. Inside
# routed(), counted() muffles none of them, and each warning is signalled
# again as a warning of the class "mmrm_agreement_warning", whose message
# names the check and the warning's own class. The harness then records it
# under that class (tools/sim/contract.R), and the summary reports it in
# failures.csv apart from the warnings of the methods.
agreement_warning_class <- "mmrm_agreement_warning"
routed <- function(check, expr) {
  known <- counted_classes$known
  counted_classes$known <- character()
  on.exit(counted_classes$known <- known)
  withCallingHandlers(expr, warning = function(w) {
    if (inherits(w, agreement_warning_class)) return()
    warning(structure(class = c(agreement_warning_class, "warning", "condition"),
                      list(message = paste0("agreement check ", check, ": ", class(w)[[1L]], ": ", conditionMessage(w)),
                           call = NULL)))
    invokeRestart("muffleWarning")
  })
}

# ---- One replication -------------------------------------------------------------------------

not_run_rows <- function(k) {
  data.frame(row = seq_len(k), status = rep(status_codes[["not_run"]], k), estimate = rep(NA_real_, k),
             std_error = rep(NA_real_, k), df = rep(NA_real_, k))
}

replicate_mmrm <- function(s, rep) {
  lay <- layouts[[s$scenario]]
  rows <- layout_rows[[s$scenario]]
  # Above replication 2,000 of S2 and S3 nothing is drawn or fitted.
  res <- not_run_rows(nrow(lay))
  if (rep > scenario_limit(s)) return(list(results = res, agreement = NULL))
  load_mmrm()
  d <- scenario_data(s)
  stream <- get(".Random.seed", envir = globalenv())
  long <- to_long(d)
  center <- center_of(d)

  put <- function(method, v) {
    i <- rows[[paste("effect", method)]]
    res$status[i] <<- v$status
    res$estimate[i] <<- v$estimate
    res$std_error[i] <<- v$std_error
    res$df[i] <<- v$df
  }
  put_data <- function(type, method, value, status = ifelse(is.na(value), "missing", "ok")) {
    i <- rows[[paste(type, method)]]
    res$status[i] <<- status_codes[status]
    res$estimate[i] <<- as.numeric(value)
  }
  # One call of a method, with what is stored about its fit. `value` is NULL
  # where the method makes no fit of its own.
  records <- identical(this_run(), "study")
  fit_method <- function(method, expr) {
    counted_classes$known <- warning_classes(method)
    counted(expr)
  }
  store_fit <- function(method, x, model = NULL, warnings = NULL) {
    if (!is.null(x)) put_data("structure", method, structure_of(x))
    chosen <- if (is.null(model)) NA_integer_ else match(model$optimizer, optimizer_names, nomatch = length(optimizer_names))
    if (records) put_data("optimizer", method, chosen) else put_data("optimizer", method, NA, "not_recorded")
    known <- warning_classes(method)
    put_data("warnings", method, vapply(known, function(cl) sum(warnings == cl), 0))
  }
  model_of <- function(x) if (failed(x)) NULL else x$model
  failure_values <- function(x, k = 22L) no_values(k, failure_status(x))

  # M1 and M2, and M7 and M8.
  option_pair <- function(first, second, call_first, call_second) {
    f <- fit_method(first, call_first(long))
    x <- f$value
    v1 <- if (failed(x)) failure_values(x) else table_values(x$effects)
    put(first, v1)
    store_fit(first, x, model_of(x), f$warnings)
    if (!failed(x) && x$covariance == "unstructured") {
      v2 <- values_unadjusted(x, v1, center)
      store_fit(second, x)
    } else {
      g <- fit_method(second, call_second(long))
      v2 <- if (failed(g$value)) failure_values(g$value) else table_values(g$value$effects)
      store_fit(second, g$value, model_of(g$value), g$warnings)
    }
    put(second, v2)
    list(fit = x, first = v1, second = v2, unstructured = !failed(x) && x$covariance == "unstructured")
  }
  main <- option_pair("M1", "M2", call_M1, call_M2)
  # The extra fit of fit_solomon_mmrm() (issue #143), kept apart from M1's.
  check <- if (failed(main$fit)) NULL else main$fit$sensitization_check
  put_data("structure", "M1 comparator",
           if (is.null(check)) NA else if (!is.null(check$comparator_error)) 0L else structure_codes[check$comparator_covariance])
  no_pretest <- if (!is.null(rows[["effect M7"]])) option_pair("M7", "M8", call_M7, call_M8)

  # M4: one fit for each occasion, on the participants observed there.
  if (!is.null(rows[["effect M4"]])) {
    said <- character()
    v <- lapply(1:3, function(t) {
      seen <- d$last >= t
      one <- data.frame(y_post = d$y[seen, t], treat = d$treat[seen], pretested = d$pretested[seen], y_pre = d$y_pre[seen])
      f <- fit_method("M4", call_M4(one))
      said <<- c(said, f$warnings)
      if (failed(f$value)) no_values(7L, "error") else table_values(f$value$effects, paste("", contrasts_all, sep = "\r"))
    })
    put("M4", lapply(stats::setNames(nm = names(v[[1L]])), function(name) unlist(lapply(v, `[[`, name))))
    known <- warning_classes("M4")
    put_data("warnings", "M4", vapply(known, function(cl) sum(said == cl), 0))
  }

  # M6: only for an M1 that used the unstructured matrix.
  if (!is.null(rows[["effect M6"]])) {
    put("M6", if (main$unstructured) values_observed(main$fit$model, main$first, main$fit$pretest_slope, center) else
      no_values(22L, "not_unstructured"))
  }

  # M9: the three fallback structures only, the converged one with the
  # smallest AIC; then a refit with that structure for the jackknife.
  if (!is.null(rows[["effect M9"]]) && rep <= described_reps) {
    f <- fit_method("M9", call_internal(d, structures = names(package_internal(".mmrm_fallbacks"))))
    x <- f$value
    put("M9", if (failed(x)) failure_values(x) else table_values(x$effects))
    store_fit("M9", x, model_of(x), f$warnings)
    if (failed(x)) {
      put("M9J", failure_values(x))
      store_fit("M9J", x)
    } else {
      fallbacks <- package_internal(".mmrm_fallbacks")
      chosen <- names(fallbacks)[match(x$covariance, fallbacks)]
      f <- fit_method("M9J", call_jackknife(d, structures = chosen))
      put("M9J", if (failed(f$value)) failure_values(f$value) else table_values(f$value$effects))
      store_fit("M9J", f$value, model_of(f$value), f$warnings)
    }
  }

  # M10 and M11.
  # [Reading] M10 is defined by its four unstructured matrices, so a call
  # whose unstructured model did not converge is a failed fit of M10
  # ("not_converged"), also where the internal function then returns a
  # fallback structure. M11 is M1's model, so its fallback counts as M11's,
  # as M1's counts as M1's.
  ten <- NULL
  if (!is.null(rows[["effect M10"]])) {
    f <- fit_method("M10", call_internal(d, four = TRUE))
    ten <- f$value
    store_fit("M10", ten, model_of(ten), f$warnings)
    usable <- !failed(ten) && ten$covariance == "unstructured"
    first <- if (failed(ten)) failure_values(ten) else if (!usable) no_values(22L, "not_converged") else table_values(ten$effects)
    put("M10", first)
    put("M10O", if (usable) values_observed(ten$model, first, ten$slopes, center) else no_values(22L, "not_unstructured"))
    if (!usable) ten <- NULL
    f <- fit_method("M11", call_jackknife(d))
    put("M11", if (failed(f$value)) failure_values(f$value) else table_values(f$value$effects))
    store_fit("M11", f$value, model_of(f$value), f$warnings)
  }

  put_data("observed", "data", vapply(1:3, function(t) tabulate(d$group[d$last >= t], 4L), integer(4L)))
  put_data("generator", "data", as.numeric(!identical(stream, get(".Random.seed", envir = globalenv()))))
  if (anyNA(res$status)) stop("A status is not one of the codes.", call. = FALSE)

  # The agreement checks, on their replications.
  lay_a <- agreement_layouts[[s$scenario]]
  agreement <- NULL
  if (rep <= max(lay_a$first)) agreement <- sim_time_agreement({
    blocks <- agreement_blocks[[s$scenario]]
    bare <- if (rep <= check_reps(s)) to_long(d, shifted = FALSE)
    made <- lapply(names(blocks), function(b) {
      i <- blocks[[b]]
      l <- lay_a[i[[1L]], ]
      if (rep > l$first) return(NULL)
      x <- switch(l$needs, M1 = main, M7 = no_pretest,
                  M10 = list(fit = ten, unstructured = !is.null(ten)))
      p <- NULL
      usable <- if (l$unstructured) x$unstructured else !failed(x$fit)
      if (usable) {
        number <- names(check_names)[match(l$check, check_names)]
        p <- routed(sub("c", "", number), switch(number,
          c1 = check_option(counted((if (l$needs == "M1") call_M2 else call_M8)(long))$value, x$second, x$first),
          c2 = check_equivariance(counted((if (l$needs == "M1") call_M1 else call_M7)(bare))$value, x$first),
          c3 = if (l$needs == "M1") check_complete(d, s, x$first) else pair(x$first$df, rep(4 * s$n - 4, 22L)),
          c4 = check_hessian(x$fit$model)))
        if (length(p$package) != length(i) || length(p$direct) != length(i)) {
          stop("An agreement check did not fill its rows.", call. = FALSE)
        }
      }
      data.frame(item = i, made = usable, package = if (usable) p$package else NA_real_,
                 direct = if (usable) p$direct else NA_real_)
    })
    out <- do.call(rbind, made)
    rownames(out) <- NULL
    out
  })
  # The state after the draws is restored, so that a method or a check that
  # drew a random number could not change a later replication's data.
  assign(".Random.seed", stream, envir = globalenv())
  list(results = res, agreement = agreement)
}

# ---- The stops before any task (platform amendment, "The stops before any task") -----------------

# The columns of the effects table that the protocol names.
effect_columns <- c("occasion", "contrast", "estimate", "std.error", "statistic", "df", "p.value", "conf.low", "conf.high")
preflight_seed <- 5711910L
# The fixed data set: 20 per group, MAR with the heavy rates, odds 2, h = 1.
preflight_scenario <- list(n = 20L, missing = "mar_heavy", rates = "heavy", odds = 2, h = 1, corr = "main")

preflight_mmrm <- function() {
  # The kind and state of the random-number generator are restored at the
  # end: in smoke mode the preflight runs in the process of the tasks.
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  })
  rows <- list()
  add <- function(check, passed, detail) {
    rows[[length(rows) + 1L]] <<- data.frame(check = check, passed = isTRUE(passed), detail = detail,
                                             stringsAsFactors = FALSE)
  }
  purpose <- this_run()
  version <- as.character(utils::packageVersion("mmrm"))
  add(paste("mmrm is", mmrm_version), mmrm_version_ok(version, purpose),
      paste0("mmrm ", version, if (!identical(version, mmrm_version)) paste0(" (purpose ", purpose, ")")))
  arguments <- names(formals(package_internal(".mmrm_fit_contrasts")))
  add(".mmrm_fit_contrasts() has the arguments structures and vcov", all(c("structures", "vcov") %in% arguments),
      paste(arguments, collapse = " "))
  # Without these two nothing else can be checked.
  if (!all(vapply(rows, `[[`, TRUE, "passed"))) return(do.call(rbind, rows))
  said <- load_mmrm()
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(preflight_seed)
  d <- scenario_data(preflight_scenario)
  long <- to_long(d)
  fit <- suppressWarnings(call_M1(long))
  bare <- suppressWarnings(call_M7(long))
  usable <- fit$covariance == "unstructured" && bare$covariance == "unstructured"
  add("the fixed data set is fitted with the unstructured matrix, with and without the pretest", usable,
      paste0(sum(!is.na(long$y_post)), " posttests observed",
             if (length(said)) paste("; loading mmrm warned:", paste(gsub("[[:space:]]+", " ", said), collapse = "; "))))
  for (x in list(list("with y_pre", fit), list("without y_pre", bare))) {
    e <- x[[2L]]$effects
    key <- paste(e$occasion, e$contrast, sep = "\r")
    add(paste("the effects table has the 22 rows and the columns of the protocol,", x[[1L]]),
        nrow(e) == 22L && setequal(key, estimand_key) && all(effect_columns %in% names(e)),
        paste0(nrow(e), " rows: ", paste(names(e), collapse = " ")))
    m <- x[[2L]]$model
    p <- length(m$beta_est)
    square <- function(v) is.matrix(v) && identical(dim(v), c(p, p)) && all(is.finite(v))
    add(paste("the stored mmrm object has its unadjusted and its adjusted covariance matrix,", x[[1L]]),
        square(m$beta_vcov) && square(m$beta_vcov_adj), paste(p, "fixed effects"))
  }
  add("M1's defaults: Kenward-Roger, and the pretest centered at the mean of the analyzed participants",
      identical(fit$df_method, "kenward-roger") && identical(fit$pretest_center, "analyzed"),
      paste0("df ", fit$df_method, ", pretest_center ", fit$pretest_center))
  largest <- function(a, b) max(abs(a - b))
  first <- table_values(fit$effects)
  own <- table_values(call_internal(d)$effects)
  off <- largest(three_values(own), three_values(first))
  add("the script's preparation of the data reproduces M1's effects within 1e-10", off <= 1e-10,
      sprintf("largest difference %.2g in the estimates, standard errors, and degrees of freedom", off))
  weights <- vapply(list(fit, bare), function(x) {
    largest(drop(contrast_weights(names(x$model$beta_est)) %*% x$model$beta_est), table_values(x$effects)$estimate)
  }, 0)
  add("the script's weights of the 22 contrasts reproduce the estimates of M1 and M7 within 1e-10", max(weights) <= 1e-10,
      sprintf("largest difference %.2g", max(weights)))
  jackknife <- vapply(list(NULL, "toeph"), function(x) {
    package <- call_internal(d, df = "satterthwaite", structures = x, vcov = "Empirical-Jackknife")
    study <- call_jackknife(d, structures = x)
    if (!identical(package$covariance, study$covariance)) return(Inf)
    largest(three_values(table_values(study$effects)), three_values(table_values(package$effects)))
  }, 0)
  add("the script's jackknife inference is that of .mmrm_fit_contrasts() within 1e-10, unstructured and Toeplitz",
      max(jackknife) <= 1e-10,
      sprintf("largest difference %.2g in the estimates, standard errors, and degrees of freedom", max(jackknife)))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ---- The timing gate and the costs --------------------------------------------------------------

# 400 replications of every scenario in tasks of 50 from base seed 5711800;
# times averaged by scenario over the tasks that start at least 5 minutes
# after the first task of their job; R is the largest of 8,000, 6,000,
# 5,000, 4,000, and 3,000 whose projection in runner worker-hours, times
# 1.3 and divided by 1,024 (4 workers in each of 256 jobs), is at most 4
# hours. There is no fallback for the harness: the posted one leaves out
# methods within a scenario, which it cannot plan, so if 3,000 does not fit,
# the decision is "stop", and an amendment proposes how to continue
# (platform amendment, "The timing gate on the runners").
gate_constants <- list(reps = 400L, task_size = 50L, ladder = c(8000L, 6000L, 5000L, 4000L, 3000L), divisor = 1024,
                       cap_hours = 4, allowance = 1.3, warmup_minutes = 5)

# The relative cost of a replication: the processor time that its methods
# took in code testing with 10, 60, and 120 per group, relative to M7 at 10
# (about 0.3 seconds on the laptop): `fixed` + `per` n + `cube` (n / 100)^3.
# It only balances the jobs and, with the gate's seconds per unit of cost,
# sizes them, and gives M9's share of a replication's time (below); it
# changes no result.
# - M1 holds its extra fit without the pretest (issue #143), and M2 and M8
#   what they add to the first fit when they are computed from it.
# - M9 and M9J are fitted with 10 and 20 per group only.
# - M11's degrees of freedom need a product whose size grows with the cube
#   of the group size (jackknife_df()).
# - The harness prices a task by its scenario and its number of
#   replications, so the tasks of S2 and S3 above replication 2,000, which
#   only write "not run" rows, are priced as if they ran.
method_costs <- data.frame(
  method = c("M1", "M2", "M7", "M8", "M4", "M6", "M9", "M9J", "M10", "M10O", "M11"),
  fixed = c(5.3, 0.5, 0.9, 0.0, 1.0, 0.1, 0.9, 0.0, 5.3, 0.1, 0.4),
  per = c(.003, .000, .008, .000, .000, .000, .043, .033, .005, .000, .000),
  cube = c(0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 13), stringsAsFactors = FALSE)
cost_of_methods <- function(methods, n) {
  i <- match(methods, method_costs$method)
  sum(method_costs$fixed[i] + method_costs$per[i] * n + method_costs$cube[i] * (n / 100)^3)
}
cost_mmrm <- function(s, reps) reps * cost_of_methods(methods_of(s), s$n)
# The agreement checks of a scenario, priced with task 1: checks 1 and 2
# repeat M1's and M7's calls (check 1 with df = "satterthwaite", which costs
# no more) on their first 20 or 100 replications; check 3 makes 3 calls of
# fit_solomon_glm() and 6 of lm() on the first 20; and check 4 a numerical
# Hessian on the first 3, with 4 (p + q)^2 evaluations of the likelihood for
# p = 15 fixed effects and q covariance elements, 12 or 24.
hessian_cost <- c(M1 = 10, M10 = 40)
agreement_cost_mmrm <- function(s) {
  main <- s$level == "main grid"
  calls <- 2 * cost_of_methods(c("M1", if (main) "M7"), s$n)
  check_reps(s) * calls + (if (s$missing == "none") check3_reps * cost_of_methods("M4", s$n) else 0) +
    (if (main || s$level == "S1") check4_reps * hessian_cost[["M1"]] else 0) +
    if (s$level == "S2") check4_reps * hessian_cost[["M10"]] else 0
}

# The replications of each scenario that a run of R replications pays for,
# in units of a full replication (platform amendment: "The projection prices
# S2, S3, and M9 at 2,000 replications"): at most 2,000 in S2 and S3, and in
# M9's main-grid scenarios R without M9 and 2,000 with it.
# [Reading] The gate's tasks time a replication as a whole, so M9's share of
# it is taken from the relative costs above.
paid_replications <- function(scenarios, R) {
  vapply(seq_len(nrow(scenarios)), function(i) {
    s <- scenarios[i, , drop = FALSE]
    if (is.finite(scenario_limit(s))) return(min(R, scenario_limit(s)))
    if (!runs_M9(s)) return(R)
    share <- cost_of_methods(c("M9", "M9J"), s$n) / cost_of_methods(methods_of(s), s$n)
    R * (1 - share) + min(R, described_reps) * share
  }, 0)
}

# The gate's projection in the three readings of the platform amendment: the
# one that decides R; the same in runner worker-hours; and the posted
# rule's, divided by 10 workers and set against 12 hours. The times by
# scenario and the price of a unit of cost are those of sim_gate_default().
project_mmrm <- function(times, scenarios, info) {
  base <- sim_gate_default(study, times, scenarios, info)
  per <- base$`gate-times`
  seconds <- per$seconds_per_rep[match(as.character(scenarios$scenario), per$group)]
  agreement <- sum(times$agreement_seconds)
  g <- study$gate
  readings <- data.frame(set = c("decides R", "runner worker-hours", "posted rule: 10 workers, 12 hours"),
                         divisor = c(g$divisor, 1, 10), cap = c(g$cap_hours, NA, 12), stringsAsFactors = FALSE)
  proj <- do.call(rbind, lapply(seq_len(nrow(readings)), function(j) {
    x <- readings[j, ]
    worker <- vapply(g$ladder, function(R) sum(paid_replications(scenarios, R) * seconds), 0)
    hours <- worker / x$divisor / 3600
    agree <- agreement / x$divisor / 3600
    data.frame(purpose = info[["purpose"]], set = x$set, scenarios = nrow(scenarios), R = g$ladder,
               replication_hours = hours, agreement_hours = agree, projection_hours = hours + agree,
               with_allowance = (hours + agree) * g$allowance, cap_hours = x$cap,
               within_cap = (hours + agree) * g$allowance <= x$cap, chosen = FALSE, stringsAsFactors = FALSE)
  }))
  fits <- proj$set == readings$set[[1L]] & proj$within_cap %in% TRUE
  if (any(fits)) proj$chosen[fits & proj$R == max(proj$R[fits])] <- TRUE
  summary <- base$`gate-summary`
  set <- function(item, value) summary$value[summary$item == item] <<- as.character(value)
  set("decision", if (any(fits)) "R chosen" else "stop")
  set("chosen_R", if (any(fits)) proj$R[proj$chosen] else NA)
  set("chosen_set", if (any(fits)) "all" else NA)
  list(`gate-times` = per, `gate-projection` = proj, `gate-summary` = summary)
}

# ---- The study --------------------------------------------------------------------------------

source(file.path(cf_dir, "mmrm-confirmatory-summarize.R"))

study <- list(
  key = "mmrm", issue = 57L, protocol = TRUE,
  seeds = c(study = 570117L, gate = 5711800L, test = 5711900L),
  scenarios = scenarios,
  task_size = study_task_size,
  reps_allowed = c(3000L, 4000L, 5000L, 6000L, 8000L),
  gate = c(gate_constants, list(project = project_mmrm)),
  rows_per_rep = function(s) nrow(layouts[[s$scenario]]),
  cost = cost_mmrm,
  agreement_cost = agreement_cost_mmrm,
  replicate = replicate_mmrm,
  preflight = preflight_mmrm,
  summarize = summarize_mmrm,
  smoke_scenarios = smoke_scenarios,
  # Both are sourced above; their SHA-256 is part of the plan and of every
  # task's envelope.
  files = file.path(cf_dir, c("mmrm-confirmatory-m6.R", "mmrm-confirmatory-summarize.R")))

sim_main(study)
