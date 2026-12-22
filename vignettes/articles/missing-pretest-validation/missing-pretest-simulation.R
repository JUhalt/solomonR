# Simulation study for issue #142: pretested participants without a pretest.
#
# Protocol (ADEMP; Morris et al., 2019), posted on issue #142 before any run,
# in two comments: "Simulation protocol: pretested participants without a
# pretest (ADEMP)" and "Simulation protocol for #142 (part 2 of 2)". The
# decision record, also on issue #142, sets out the method (its sections 3
# to 6). Where this script and the protocol differ, the protocol wins; the
# readings this script had to make are marked "[Reading]" and listed in the
# study's pull request.
#
# Run it through the simulation harness (tools/sim; issue #117), from the
# root of a checkout of the pinned commit, for example a code-testing run:
#
#   Rscript tools/sim/run-local.R --study missing-pretest --purpose test --reps 2 --out <empty folder>
#
# or on GitHub Actions with the workflow simulation-run (study
# "missing-pretest"); see tools/sim/README.md. The harness writes the plan
# (one task per scenario and block of 500 replications, with its
# L'Ecuyer-CMRG substream), runs the protocol's stops before any task
# (study$preflight), runs the tasks, checks and merges them, and only then
# calls the summary in missing-pretest-summarize.R. A code-testing run or the
# timing gate writes agreement.csv and run-information.csv only, and reports
# no performance measure, no decision, and no count of failures (protocol,
# "Order of work", step 3, and "The timing gate").
#
# Smoke mode (issue #140): with SOLOMONR_SMOKE_DIR set, the contract plans,
# runs, and summarizes the scenarios in `smoke_scenarios` in that folder, in
# this process, with SOLOMONR_SMOKE_REPS replications (default 2), the
# code-testing base seed, the preflight, and every agreement check; it stops
# if an agreement check fails. tools/check-validation-scripts.R runs it.
#
# ADEMP in brief (the protocol has the details):
# - Aims: does the missing-indicator method (O5) give unbiased estimates and
#   valid intervals for every contrast when pretests are lost in ways that
#   do not depend on the arm (A1, A2, A7), on the risk and rate scales (A6);
#   the precision against O1, O2 and O5w (A3); arm-dependent loss (A4); the
#   arm check (A5); center B (A8).
# - Data: 472 scenarios in blocks G, T, B, C, R, D, and S.
# - Estimands: the contrasts of fit$effects, with the true values of the
#   protocol's tables (blocks B and C by numerical integration).
# - Methods: REF, O1, O5, O2 (the package), O3 and O5w (this script's own
#   code), and O5s (taken from the stored results).
# - Performance: bias, paired bias, empirical and model SEs, coverage, the
#   rejection rate, with MCSEs; rules R1 to R4 with Holm's (1979) procedure.
#
# References (APA 7):
# Carpenter, J. R., & Kenward, M. G. (2007). Missing data in randomised
#   controlled trials: A practical guide. Health Technology Assessment
#   Methodology Programme. https://researchonline.lshtm.ac.uk/id/eprint/4018500
# Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
#   Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in
#   clinical research: When and when not to use the missing-indicator method
#   for analysis. Canadian Medical Association Journal, 184(11), 1265-1269.
#   https://doi.org/10.1503/cmaj.110977
# L'Ecuyer, P., Simard, R., Chen, E. J., & Kelton, W. D. (2002). An
#   object-oriented random-number package with many long streams and
#   substreams. Operations Research, 50(6), 1073-1075.
#   https://doi.org/10.1287/opre.50.6.1073.358
# MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
#   covariance matrix estimators with improved finite sample properties.
#   Journal of Econometrics, 29(3), 305-325.
#   https://doi.org/10.1016/0304-4076(85)90158-7
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086
# Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation. The
#   American Statistician, 56(1), 29-38.
#   https://doi.org/10.1198/000313002753631330
# Sullivan, T. R., White, I. R., Salter, A. B., Ryan, P., & Lee, K. J.
#   (2018). Should multiple imputation be the method of choice for handling
#   missing data in randomized trials? Statistical Methods in Medical
#   Research, 27(9), 2610-2626. https://doi.org/10.1177/0962280216683570
# Welch, B. L. (1947). The generalization of "Student's" problem when several
#   different population variances are involved. Biometrika, 34(1-2), 28-35.
#   https://doi.org/10.1093/biomet/34.1-2.28
# What Works Clearinghouse. (2022). What Works Clearinghouse procedures and
#   standards handbook, version 5.0 (WWC 2022008REV). U.S. Department of
#   Education, Institute of Education Sciences.
#   https://ies.ed.gov/ncee/wwc/Handbooks

source(file.path("tools", "sim", "contract.R"))

mp_dir <- file.path("vignettes", "articles", "missing-pretest-validation")

# ---- Constants of the protocol -------------------------------------------------------

contrasts_all <- c("ATE (avg over pretest)", "Pretest x Treatment", "Treatment | pretested",
                   "Treatment | unpretested", "Pretest effect | control", "Pretest effect | treated",
                   "Pretest main effect")
contrasts_treat <- contrasts_all[1:4]
contrasts_pretest <- contrasts_all[5:7]
# The loss intercepts: E[logistic(a - 1.5 V)] = share for a standard normal V
# (protocol, "What the parameters mean").
loss_intercept <- c("0.15" = -2.3707, "0.33" = -0.9954)
# Binary and count outcomes (protocol, "Binary and count outcomes").
binary_intercept <- -1.0184
count_intercept <- 1.0536
count_slope <- 0.3
boot_R <- 999L                 # marginal_solomon()'s default resamples
check1_reps <- 20L             # agreement checks 1, 2, and 6: the first 20
check5_reps <- 3L              # agreement check 5: the first 3
check7_reps <- 20L             # agreement check 7: the first 20 of each set
check7_limit <- 50L            # agreement check 7: fewer than 50 more failures
tol_est <- 1e-8                # agreement check 1 (identity link): estimates
tol_se <- 1e-6                 # agreement check 1 (identity link): SEs, relative
tol_glm <- 1e-6                # agreement checks 1, 3, and 7 in blocks B and C
tol_identity <- 1e-8           # agreement check 2
tol_same <- 1e-10              # agreement checks 3 (gaussian), 4, and 5
tol_center <- 1e-8             # agreement check 6
weight_switch <- 0.6           # O5s: O5w where r-hat exceeds .6
hc3_leverage_limit <- 1 - 1e-8 # the package's .hc3_leverage_limit
hc3_weight_tolerance <- 1e-8   # the package's .hc3_weight_tolerance

# The task size of the study run (protocol, "Tasks"). Task 1 of a scenario
# carries the agreement checks. Checks 3 and 4, for which the protocol names
# no number of replications, are made on the first 20 replications, as
# checks 1, 2, and 6 are: the maintainer's decision of November 22, 2026
# (option (b) of the study's question on checks 3 and 4), which the
# amendment before the timing gate states. The gate and the run then make
# checks 1 to 6 on the same replications, so the gate's projection, which
# adds the agreement checks' time once (protocol, "The timing gate"),
# leaves none of them out. Check 7 is made on "the replications of task 1"
# (protocol, "Agreement checks"): 1 to 500 in the study run, 1 to 25 in the
# timing gate (tasks of 25), and 1 to the task size in a code-testing run
# (see plan_task_size()). The summary keeps the same replications.
study_task_size <- 500L

# The task size of the plan that the harness is running, read once per
# process from its plan-info.csv: the folder SOLOMONR_SIM_PLAN names in the
# run stage (tools/sim/run-local.R and the workflow set it, and the PSOCK
# workers inherit it), or, in smoke mode, the plan the contract writes under
# SOLOMONR_SMOKE_DIR before it runs the tasks (tools/sim/contract.R,
# sim_smoke()). Where neither names a plan, as when
# replicate_missing_pretest() is called on its own, the study run's task
# size. Where one names a plan whose plan-info.csv cannot be read, it
# stops, rather than make check 7 on the wrong replications. Which
# replications carry check 7 is all it changes; no result depends on it.
make_plan_task_size <- function() {
  size <- NA_integer_
  function() {
    if (is.na(size)) {
      smoke <- Sys.getenv("SOLOMONR_SMOKE_DIR")
      dir <- if (nzchar(smoke) && !sim_is_worker()) file.path(smoke, "sim-missing-pretest", "plan")
             else Sys.getenv("SOLOMONR_SIM_PLAN")
      found <- if (!nzchar(dir)) study_task_size else {
        info <- file.path(dir, "plan-info.csv")
        if (!file.exists(info)) {
          stop("The plan's task size cannot be read: ", info, " does not exist.", call. = FALSE)
        }
        sim_whole(sim_read_kv(info)[["task_size"]], 1L)
      }
      if (is.na(found)) stop("The plan's task size is not a whole number.", call. = FALSE)
      size <<- found
    }
    size
  }
}
plan_task_size <- make_plan_task_size()

# ---- Scenarios -----------------------------------------------------------------------

# One block of the scenario table: every combination of the factors, in the
# order the protocol lists them, the first listed varying slowest.
# [Reading] The protocol gives the order of the blocks ("in this order") but
# not of the rows within a block; this order only fixes which stream each
# scenario takes.
block_grid <- function(block, outcome, k, n, r, share, mech, post, effects) {
  f <- list(effects = effects, post = post, mech = mech, share = share, r = r, n = n)
  g <- expand.grid(f, KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  data.frame(block = block, outcome = outcome, k = as.integer(k), n = as.integer(g$n),
             r = as.numeric(g$r), share = as.numeric(g$share), mech = g$mech, post = g$post,
             effects = g$effects, stringsAsFactors = FALSE)
}

build_scenarios <- function() {
  nn <- c(50, 200)
  sc <- rbind(
    block_grid("G", "gaussian", 2, nn, c(0.5, 0.7, 0.9), c(0.15, 0.33), c("MCAR", "MAR", "P1", "L", "PY"),
               c("none", "S1"), c("null", "nonnull", "H")),
    block_grid("T", "gaussian", 3, nn, c(0.5, 0.9), 0.33, c("MCAR", "P1", "PY"), c("none", "S1"),
               c("null", "nonnull")),
    # [Reading] Blocks B and C: the 16 cells at share .33 (n 50, then 200),
    # then the 8 at share .15 and n 50, as the protocol's table words them.
    block_grid("B", "binary", 2, nn, NA, 0.33, c("MCAR", "P1"), c("none", "S1"), c("null", "nonnull")),
    block_grid("B", "binary", 2, 50, NA, 0.15, c("MCAR", "P1"), c("none", "S1"), c("null", "nonnull")),
    block_grid("C", "count", 2, nn, NA, 0.33, c("MCAR", "P1"), c("none", "S1"), c("null", "nonnull")),
    block_grid("C", "count", 2, 50, NA, 0.15, c("MCAR", "P1"), c("none", "S1"), c("null", "nonnull")),
    block_grid("R", "gaussian", 2, nn, 0.5, c(0.15, 0.33), "R", "none", "null"),
    block_grid("D", "gaussian", 2, nn, c(0.5, 0.9), 0.33, "P1T", "none", c("null", "H")),
    block_grid("S", "gaussian", 2, 200, c(0.5, 0.9), 0.33, c("MCAR", "P1"), "S2", "null"))
  rownames(sc) <- NULL
  data.frame(scenario = seq_len(nrow(sc)), sc, stringsAsFactors = FALSE)
}
scenarios <- build_scenarios()
block_counts <- c(G = 360L, T = 48L, B = 24L, C = 24L, R = 4L, D = 8L, S = 4L)
if (nrow(scenarios) != 472L ||
    !identical(as.integer(table(factor(scenarios$block, names(block_counts)))), unname(block_counts))) {
  stop("The scenario table does not have the protocol's 472 scenarios in its seven blocks.", call. = FALSE)
}

# [Reading] The smoke scenarios: one of each block, at n = 50 where the
# block has it, covering every mechanism's family and both kinds of
# posttest loss.
pick <- function(...) {
  a <- list(...)
  keep <- Reduce(`&`, Map(function(v, x) {
    col <- scenarios[[v]]
    if (is.na(x)) is.na(col) else !is.na(col) & col == x
  }, names(a), a))
  if (sum(keep) != 1L) stop("No unique smoke scenario.", call. = FALSE)
  scenarios$scenario[keep]
}
smoke_scenarios <- c(
  pick(block = "G", n = 50, r = 0.7, share = 0.15, mech = "P1", post = "S1", effects = "H"),
  pick(block = "T", n = 50, r = 0.9, mech = "PY", post = "S1", effects = "nonnull"),
  pick(block = "B", n = 50, share = 0.15, mech = "P1", post = "S1", effects = "null"),
  pick(block = "C", n = 50, share = 0.15, mech = "P1", post = "S1", effects = "nonnull"),
  pick(block = "R", n = 50, share = 0.33),
  pick(block = "D", n = 50, r = 0.9, effects = "H"),
  pick(block = "S", r = 0.5, mech = "P1"))

# ---- Data ----------------------------------------------------------------------------

# The gaussian posttest's mean apart from r X (protocol, "Generation of one
# data set"): the effects of `effects` for the arm `treat` (0 control, 1
# treated) and the pretest condition `pretested`, at the baseline `x`. The
# generator and the derivation of the true values (computed_truth_gaussian())
# both use it.
gaussian_mean <- function(effects, treat, pretested, x) {
  switch(effects,
    null = 0,
    nonnull = 0.3 * treat + 0.1 * pretested + 0.2 * treat * pretested,
    H = treat * (0.3 + 0.2 * x))
}

# One data set of scenario `s`, drawn in the protocol's order ("Generation
# of one data set"). [Reading] Blocks B and C draw X, the posttest
# residual, and W as the gaussian blocks do, and then the outcome in place
# of the gaussian posttest, before the pretest and posttest losses
# ("X, W, the pretest loss and the posttest loss are as above").
make_data <- function(s) {
  k <- s$k
  n <- s$n
  share <- s$share
  mech <- s$mech
  cells <- expand.grid(pretested = c(1L, 0L), cond = 0:(k - 1))
  g <- rep(seq_len(nrow(cells)), each = n)
  pretested <- cells$pretested[g]
  cond <- cells$cond[g]
  treat <- as.integer(cond > 0)
  N <- length(g)
  x <- stats::rnorm(N)
  eps <- stats::rnorm(N)
  w <- 0.5 * x + sqrt(0.75) * stats::rnorm(N)
  A <- NULL
  if (mech == "L") {
    A <- stats::rnorm(N)
    x <- sqrt(0.5) * A + sqrt(0.5) * stats::rnorm(N)
    U <- (A - sqrt(0.5) * x) / sqrt(0.5)
    eps <- U / sqrt(3) + sqrt(2 / 3) * stats::rnorm(N)
  }
  y <- switch(s$outcome,
    gaussian = {
      mu <- gaussian_mean(s$effects, treat, pretested, x)
      mu + s$r * x + sqrt(1 - s$r^2) * eps
    },
    binary = {
      eff <- if (s$effects == "nonnull") 0.5 * treat + 0.25 * pretested + 0.25 * treat * pretested else 0
      stats::rbinom(N, 1L, stats::plogis(binary_intercept + x + eff))
    },
    count = {
      eff <- if (s$effects == "nonnull") 0.2 * treat + 0.1 * pretested + 0.1 * treat * pretested else 0
      stats::rpois(N, exp(count_intercept + count_slope * x + eff))
    })
  a <- loss_intercept[[as.character(share)]]
  drive <- switch(mech, MCAR = 0, MAR = w, P1 = x, L = A, PY = eps, R = 0, P1T = x)
  p_pre <- if (mech %in% c("MCAR", "R")) rep(share, N) else stats::plogis(a - 1.5 * drive)
  if (mech == "R") p_pre <- ifelse(treat == 1, 4 / 3 * share, 2 / 3 * share)
  if (mech == "P1T") p_pre <- ifelse(treat == 1, share, p_pre)
  lost_pre <- pretested == 1 & stats::runif(N) < p_pre
  p_post <- switch(s$post, none = rep(0, N), S1 = stats::plogis(-1 - 1.5 * x),
                   S2 = ifelse(pretested == 1, stats::plogis(-1 - 1.5 * x), 0))
  lost_post <- stats::runif(N) < p_post
  data.frame(
    y_post = ifelse(lost_post, NA, y),
    treat = if (k > 2L) factor(cond, levels = 0:(k - 1)) else treat,
    cond = cond, pretested = pretested,
    y_pre_full = ifelse(pretested == 1, x, NA),
    y_pre = ifelse(pretested == 1 & !lost_pre, x, NA))
}

# ---- The rows a replication stores -----------------------------------------------------

# The keys of the contrasts: a comparison (empty in the four-group design)
# and a contrast, as fit$effects labels them. With k = 3 the treatment
# contrasts are those of "1 vs 0" and "2 vs 0", and the pretest effects
# those of conditions "0", "1", "2", and "All conditions".
contrast_keys <- function(k) {
  if (k == 2L) {
    return(data.frame(comparison = "", contrast = contrasts_all, stringsAsFactors = FALSE))
  }
  comp <- paste(seq_len(k - 1L), "vs 0")
  treat <- expand.grid(comparison = comp, contrast = contrasts_treat, stringsAsFactors = FALSE)
  treat <- treat[order(match(treat$contrast, contrasts_treat), treat$comparison), c("comparison", "contrast")]
  pretest <- data.frame(comparison = c("0", as.character(seq_len(k - 1L)), "All conditions"),
                        contrast = c(contrasts_pretest[1], rep(contrasts_pretest[2], k - 1L), contrasts_pretest[3]),
                        stringsAsFactors = FALSE)
  out <- rbind(treat, pretest)
  rownames(out) <- NULL
  out
}

# The method rows of a scenario (protocol, "Stored per replication"):
# method, inference ("fit" for fit$effects and the study's own fits,
# "delta" and "bootstrap" for marginal_solomon()), scale ("model",
# "difference", or "ratio"), center ("A", the default "analyzed"; "B",
# "observed", the pretest effects only), comparison, and contrast. Each row
# stores a status, the estimate, and the standard error.
# [Reading] To keep the merged results of a study run within the memory of
# one runner (about 2 x 10^8 rows at R = 5,000), the rows hold what the
# protocol's list needs and no copy of it:
# - the degrees of freedom are stored once per fit (rows "df"), and the
#   Wald intervals are computed again in the summary as the package
#   computes them (estimate +/- the t or normal quantile times the standard
#   error); the bootstrap's percentile limits are stored in rows of their
#   own ("bootstrap_low" and "bootstrap_high");
# - center B is stored only where posttests are lost (with none lost the
#   two centers are the same number);
# - O5s is taken in the summary from the stored O5 and O5w rows and r-hat,
#   as the protocol's methods table says ("taken from the stored results").
method_layout <- function(s) {
  keys <- contrast_keys(s$k)
  pre <- keys[keys$contrast %in% contrasts_pretest, , drop = FALSE]
  with_B <- s$post != "none"
  part <- function(method, inference, scale, center, k) {
    data.frame(method = method, inference = inference, scale = scale, center = center,
               comparison = k$comparison, contrast = k$contrast, stringsAsFactors = FALSE)
  }
  rows <- list()
  add <- function(x) rows[[length(rows) + 1L]] <<- x
  if (s$outcome == "gaussian") {
    for (m in c("REF", "O1", "O5", "O2", "O3", "O5w")) add(part(m, "fit", "model", "A", keys))
    if (with_B) for (m in c("REF", "O1", "O5")) add(part(m, "fit", "model", "B", pre))
  } else {
    for (m in c("REF", "O1", "O5", "O2")) {
      add(part(m, "fit", "model", "A", keys))
      if (m != "O2" && with_B) add(part(m, "fit", "model", "B", pre))
      for (sc in c("difference", "ratio")) {
        add(part(m, "delta", sc, "A", keys))
        if (m != "O2" && with_B) add(part(m, "delta", sc, "B", pre))
      }
      if (s$outcome == "binary" && m %in% c("REF", "O5")) {
        for (inf in c("bootstrap", "bootstrap_low", "bootstrap_high")) {
          for (sc in c("difference", "ratio")) add(part(m, inf, sc, "A", keys))
        }
      }
    }
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# The warning classes counted in the replication's rows, by outcome
# (protocol, "Failures and warnings": warnings are muffled, then counted by
# class). A warning of any other class is not muffled here: the harness's
# contract then records its class and message (tools/sim/contract.R).
warning_classes <- function(s) {
  common <- c("solomonR_missing_pretest_warning", "solomonR_hc3_leverage_warning", "simpleWarning")
  switch(s$outcome, gaussian = common,
         binary = c(common, "solomonR_missing_pretest_separation_warning", "solomonR_noncollapsible_warning",
                    "solomonR_bootstrap_warning", "solomonR_sparse_cell_warning", "solomonR_link_scale_warning"),
         count = c(common, "solomonR_missing_pretest_separation_warning", "solomonR_sparse_cell_warning",
                   "solomonR_link_scale_warning"))
}

# The replication's own quantities, stored as rows with method "data": the
# name in `contrast` and, where it has one, the arm, comparison, method, or
# class in `comparison`.
arm_labels <- function(k) if (k == 2L) c("control", "treatment") else as.character(0:(k - 1L))
arm_comparisons <- function(k) if (k == 2L) "treatment vs control" else paste(seq_len(k - 1L), "vs 0")
data_layout <- function(s) {
  arms <- arm_labels(s$k)
  comps <- arm_comparisons(s$k)
  one <- function(contrast, comparison = "") data.frame(contrast = contrast, comparison = comparison,
                                                        stringsAsFactors = FALSE)
  rows <- list(
    one("kept", arms), one("arm_mean", arms),
    one(c("m_bar", "center_A", "center_B", "slope_O5", "gamma_O5", "r_hat")),
    one("arm_t", comps), one("arm_p", comps), one("arm_g", comps), one("arm_fisher_p", comps))
  if (s$outcome == "gaussian") rows <- c(rows, list(one("df", c("REF", "O1", "O5", "O2", "O3", "O5w"))))
  if (s$outcome == "binary") {
    rows <- c(rows, list(one(c("kept_outcome_1", "kept_outcome_0")), one("boot_failures", c("REF", "O5")),
                         one(c("refits_none_kept", "refits_shared_outcome"), "O5")))
  }
  if (s$outcome == "count") rows <- c(rows, list(one("kept_count_0")))
  rows <- c(rows, list(one("warnings", warning_classes(s))))
  out <- do.call(rbind, rows)
  data.frame(method = "data", inference = "", scale = "", center = "", comparison = out$comparison,
             contrast = out$contrast, stringsAsFactors = FALSE)
}
layouts <- lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, , drop = FALSE]
  rbind(method_layout(s), data_layout(s))
})
layout_of <- function(s) layouts[[s$scenario]]
row_key <- function(x) paste(x$method, x$inference, x$scale, x$center, x$comparison, x$contrast, sep = "\r")
layout_keys <- lapply(layouts, row_key)

# The status of a row, stored as a whole number: 1 "ok"; 2 "one", a pretest
# effect of O5 or O5w whose standard error the HC3 rule of #173 makes NA
# when exactly one kept participant is fitted at leverage 1 (its own
# status, not a failure); 3 "separation", a model-scale pretest effect of
# O5 that is infinite because the kept participants share an outcome
# (described); 4 "withheld", a bootstrap interval that marginal_solomon()
# withholds; 5 "undefined", any other value without a finite estimate or
# standard error; 6 "error", a fit or call that stopped; 7 "missing", a
# replication's own quantity that is NA.
status_codes <- c(ok = 1L, one = 2L, separation = 3L, withheld = 4L, undefined = 5L, error = 6L, missing = 7L)

# ---- Calls of the package --------------------------------------------------------------

# Evaluates `expr` with its warnings muffled and counted by class (protocol,
# "Failures and warnings"); an error is returned as the condition, so that a
# fit that stops is a failed method, not a fault of the task.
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

# The methods of the protocol's table, with every other argument at its
# default. In block T, `treat` is a factor with the control named by
# `control`; in blocks B and C, the fits have family binomial() or poisson().
pkg_fit <- function(d, s, method, missing_pretest = NULL, y_pre = NULL) {
  args <- list(y_post = d$y_post, treat = d$treat, pretested = d$pretested)
  pre <- switch(method, REF = d$y_pre_full, O1 = d$y_pre, O5 = d$y_pre, O2 = NULL, REFi = d$y_pre_full)
  if (!is.null(pre)) args$y_pre <- pre
  mp <- switch(method, O1 = "drop", O5 = "indicator", REFi = "indicator", NULL)
  if (!is.null(mp)) args$missing_pretest <- mp
  if (s$k > 2L) args$control <- "0"
  if (s$outcome == "binary") args$family <- stats::binomial()
  if (s$outcome == "count") args$family <- stats::poisson()
  counted(do.call(fit_solomon_glm, args))
}
# marginal_solomon() on the two scales the protocol asks for: the default
# method (the bootstrap with 999 resamples for binary fits, the delta method
# for counts), or the delta method. The bootstrap draws from the task's own
# stream.
pkg_marginal <- function(fit, delta) {
  if (failed(fit)) return(list(value = fit, warnings = character()))
  if (delta) counted(marginal_solomon(fit, scale = c("difference", "ratio"), method = "delta"))
  else counted(marginal_solomon(fit, scale = c("difference", "ratio")))
}

# ---- Values and statuses ---------------------------------------------------------------

# A frame of values for some keys of the layout.
value_frame <- function(keys, estimate, std_error, df, conf_low, conf_high, status) {
  data.frame(key = keys, status = status, estimate = as.numeric(estimate), std_error = as.numeric(std_error),
             df = as.numeric(df), conf_low = as.numeric(conf_low), conf_high = as.numeric(conf_high),
             stringsAsFactors = FALSE)
}

# The status of each value (protocol, "Failures and warnings"): "ok"; "one"
# for a pretest effect of O5, O5w, or O5s whose standard error the HC3 rule
# of #173 makes NA when exactly one kept participant is fitted at leverage
# 1 (its own status, not a failure); "separation" for a model-scale pretest
# effect of O5 that is infinite because the kept participants share an
# outcome (described); "withheld" for a bootstrap interval that
# marginal_solomon() withholds; "undefined" for any other value without a
# finite estimate or standard error.
status_of <- function(estimate, std_error, conf_low, one = FALSE, separation = FALSE, bootstrap = FALSE) {
  ok <- is.finite(estimate) & is.finite(std_error) & std_error > 0
  st <- ifelse(ok, "ok", "undefined")
  if (bootstrap) st[ok & !(is.finite(conf_low))] <- "withheld"
  st[!ok & is.finite(estimate) & one] <- "one"
  st[!ok & !is.finite(estimate) & !is.na(estimate) & separation] <- "separation"
  st
}

# The rows of a package fit's effects table (center A) and of its
# pretest_sensitivity at center B.
fit_values <- function(fit, method, s, one_kept = FALSE, separation = FALSE, with_B = s$post != "none") {
  keys <- contrast_keys(s$k)
  kA <- row_key(data.frame(method = method, inference = "fit", scale = "model", center = "A", keys))
  pre <- keys[keys$contrast %in% contrasts_pretest, , drop = FALSE]
  kB <- row_key(data.frame(method = method, inference = "fit", scale = "model", center = "B", pre))
  with_B <- with_B && method != "O2"
  if (failed(fit)) {
    keysAll <- c(kA, if (with_B) kB)
    return(value_frame(keysAll, NA, NA, NA, NA, NA, "error"))
  }
  e <- fit$effects
  comp <- if ("comparison" %in% names(e)) e$comparison else rep("", nrow(e))
  i <- match(paste(keys$comparison, keys$contrast), paste(comp, e$contrast))
  if (anyNA(i)) stop("fit$effects lacks a contrast of the protocol.", call. = FALSE)
  is_pre <- keys$contrast %in% contrasts_pretest
  st <- status_of(e$estimate[i], e$std.error[i], e$conf.low[i], one = one_kept & is_pre & method == "O5",
                  separation = separation & is_pre & method == "O5")
  out <- value_frame(kA, e$estimate[i], e$std.error[i], e$df[i], e$conf.low[i], e$conf.high[i], st)
  if (with_B) {
    p <- fit$pretest_sensitivity$effects
    p <- p[p$center == "observed", , drop = FALSE]
    pc <- if ("comparison" %in% names(p)) p$comparison else rep("", nrow(p))
    j <- match(paste(pre$comparison, pre$contrast), paste(pc, p$contrast))
    if (anyNA(j)) stop("pretest_sensitivity lacks a pretest effect of the protocol.", call. = FALSE)
    stB <- status_of(p$estimate[j], p$std.error[j], p$conf.low[j], one = one_kept & method == "O5",
                     separation = separation & method == "O5")
    out <- rbind(out, value_frame(kB, p$estimate[j], p$std.error[j], p$df[j], p$conf.low[j], p$conf.high[j], stB))
  }
  out
}

# The rows of a marginal_solomon() result: its effects (center A) and, for
# the delta method, the pretest effects of its other set (center B). The
# estimates and intervals of the ratio scale are kept on the log scale, the
# analysis scale, on which the standard error is given.
scale_name <- c("Risk difference" = "difference", "Risk ratio" = "ratio",
                "Rate difference" = "difference", "Rate ratio" = "ratio")
marginal_values <- function(res, method, inference, s, one_kept = FALSE) {
  keys <- contrast_keys(s$k)
  pre <- keys[keys$contrast %in% contrasts_pretest, , drop = FALSE]
  grid <- function(center, k) {
    do.call(rbind, lapply(c("difference", "ratio"), function(sc) {
      data.frame(method = method, inference = inference, scale = sc, center = center, k,
                 stringsAsFactors = FALSE)
    }))
  }
  gA <- grid("A", keys)
  gB <- if (inference == "delta" && method != "O2" && s$post != "none") grid("B", pre) else NULL
  if (failed(res)) {
    return(value_frame(c(row_key(gA), if (!is.null(gB)) row_key(gB)), NA, NA, NA, NA, NA, "error"))
  }
  pick <- function(e, g) {
    sc <- unname(scale_name[e$scale])
    i <- match(paste(g$scale, g$contrast), paste(sc, e$contrast))
    if (anyNA(i)) stop("marginal_solomon() lacks a contrast of the protocol.", call. = FALSE)
    ratio <- g$scale == "ratio"
    tr <- function(v) { v[ratio] <- log(v[ratio]); v }
    est <- tr(e$estimate[i])
    lo <- tr(e$conf.low[i])
    hi <- tr(e$conf.high[i])
    is_pre <- g$contrast %in% contrasts_pretest
    st <- status_of(est, e$std.error[i], lo, one = one_kept & is_pre & method == "O5",
                    bootstrap = inference == "bootstrap")
    value_frame(row_key(g), est, e$std.error[i], e$df[i], lo, hi, st)
  }
  out <- pick(res$effects, gA)
  if (!is.null(gB)) {
    p <- res$pretest_sensitivity$effects
    p <- p[p$center == "observed", , drop = FALSE]
    out <- rbind(out, pick(p, gB))
  }
  out
}

# ---- The study's own fits: O3, O5, and O5w ------------------------------------------------

# The contrasts over the coefficients of the model y ~ treat * pretested +
# pre_obs (+ pre_missing), with k - 1 treatment terms "treat_j" and their
# interactions "treat_j:pretested"; the pretest main effect weights the k
# conditions equally. Rows in the order of contrast_keys(k).
contrast_matrix <- function(k, cn) {
  keys <- contrast_keys(k)
  L <- matrix(0, nrow(keys), length(cn), dimnames = list(NULL, cn))
  tj <- paste0("treat_", seq_len(k - 1L))
  tp <- paste0(tj, ":pretested")
  for (i in seq_len(nrow(keys))) {
    ct <- keys$contrast[i]
    j <- if (k == 2L) 1L else suppressWarnings(as.integer(sub(" vs 0$", "", keys$comparison[i])))
    if (ct %in% contrasts_treat) {
      L[i, tj[j]] <- 1
      if (ct == contrasts_all[1]) L[i, tp[j]] <- 0.5
      if (ct == contrasts_all[2]) { L[i, tj[j]] <- 0; L[i, tp[j]] <- 1 }
      if (ct == contrasts_all[3]) L[i, tp[j]] <- 1
    } else {
      L[i, "pretested"] <- 1
      if (ct == contrasts_all[6]) {
        jj <- if (k == 2L) 1L else as.integer(keys$comparison[i])
        L[i, tp[jj]] <- 1
      }
      if (ct == contrasts_all[7]) L[i, tp] <- 1 / k
    }
  }
  L
}

# Weighted least squares with HC3 (MacKinnon & White, 1985) through the QR
# decomposition of W^(1/2) X: the coefficients, each participant's
# influence on them divided by 1 - h_i, with the participants at leverage 1
# contributing their limit, 0, as the package does (issue #173), and the
# participants' weights in the coefficients (before the factor
# w_i^(1/2) e_i) for the rule that a standard error that weights a
# participant at leverage 1 is NA. `e_given`, for a glm() fit, gives its
# working residuals, with `w` its working weights (the package's
# .glm_influence() takes both from the fit); the coefficients are then not
# used. NULL when X is not of full rank.
wls_hc3 <- function(X, y, w, e_given = NULL) {
  sw <- sqrt(w)
  q <- qr(sw * X)
  p <- ncol(X)
  if (q$rank < p) return(NULL)
  if (!identical(q$pivot, seq_len(p))) {
    stop("The QR decomposition of a full-rank design pivoted.", call. = FALSE)
  }
  Q <- qr.Q(q)
  Rinv <- backsolve(qr.R(q), diag(p))
  beta <- drop(Rinv %*% crossprod(Q, sw * y))
  names(beta) <- colnames(X)
  e <- if (is.null(e_given)) drop(y - X %*% beta) else as.numeric(e_given)
  h <- rowSums(Q^2)
  weight <- Q %*% t(Rinv)                     # n x p: R^{-1} q_i, per participant
  infl <- weight * (sw * e)                   # (X'WX)^{-1} x_i w_i e_i
  lev <- h > hc3_leverage_limit
  G <- infl / (1 - h)
  G[lev, ] <- 0
  colnames(G) <- colnames(X)
  list(beta = beta, e = e, h = h, weight = weight, G = G, V = crossprod(G), lev = lev,
       XtWX_inv = Rinv %*% t(Rinv), df = nrow(X) - p, X = X, w = w)
}

# Whether the HC3 standard error of the combination `L` weights a
# participant at leverage 1 (the package's .hc3_undefined()).
hc3_undefined <- function(fit, L) {
  if (!any(fit$lev)) return(FALSE)
  pw <- abs(drop(fit$weight %*% L))
  any(pw[fit$lev] > hc3_weight_tolerance * max(pw))
}

# The variance of a sum of sample means and its covariance with the
# coefficients, stacked with the model's estimating equations in their HC3
# (jackknife) form (Stefanski & Boos, 2002), as the package's
# .stacked_mean_terms() computes it. Each sample has `a` (one value per
# participant of the frame) and `member`; `in_model` flags the frame's rows
# that are the model's rows, in order. A sample whose values do not vary
# adds nothing.
stacked_terms <- function(G, samples, in_model) {
  n_all <- length(in_model)
  u <- numeric(n_all)
  for (smp in samples) {
    mem <- smp$member %in% TRUE
    if (!any(mem)) next
    dev <- numeric(n_all)
    dev[mem] <- smp$a[mem] - mean(smp$a[mem])
    if (max(abs(dev)) <= 1e-12 * max(1, abs(smp$a[mem]))) next
    u <- u + dev / max(sum(mem) - 1, 1)
  }
  list(v = sum(u^2), cross = colSums(G * u[in_model]))
}

# r-hat of O5w (protocol, "O3 and O5w"): the correlation of pretest and
# posttest among the analyzed pretested participants with both scores,
# after each pretested arm's means are removed (Carpenter & Kenward, 2007,
# p. 38, estimate it "from the observed (Xi,Yi) pairs"; removing the arms'
# means is the protocol's own choice).
r_hat_of <- function(d) {
  use <- d$pretested == 1 & !is.na(d$y_pre) & !is.na(d$y_post)
  if (sum(use) < 3L) return(NA_real_)
  arm <- d$cond[use]
  x <- d$y_pre[use] - stats::ave(d$y_pre[use], arm)
  y <- d$y_post[use] - stats::ave(d$y_post[use], arm)
  if (stats::sd(x) == 0 || stats::sd(y) == 0) return(NA_real_)
  stats::cor(x, y)
}

# O3, O5, or O5w on the identity link, with HC3 standard errors and the
# variance of the center and of the indicator's mean (protocol, "Their
# standard errors"). The center is the mean observed pretest of the analyzed
# pretested participants (center A). Each contrast's derivative with
# respect to the center comes from differentiating the normal equations:
# with D the change of the design for a unit change of the center (-1 in
# the pretest column of the rows with a pretest),
# d beta / d c = (X'WX)^{-1} (D'W e - X'W D beta). For O5 and O5w that is
# b (1 - m) on each pretest effect and 0 on the treatment contrasts, the
# package's rule; for O3 it is computed for every contrast. A pretest
# effect of O5 or O5w also depends on the indicator's mean m, by gamma per
# unit. With `center_B`, O5 also gives its pretest effects at center B, as
# the package does (the decision record, section 5).
own_fit <- function(d, s, type, r_hat = NA_real_, center_B = FALSE) {
  k <- s$k
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  has_x <- pre & !is.na(d$y_pre)
  kept <- an & pre & !has_x
  c_A <- mean(d$y_pre[an & has_x])
  z <- ifelse(has_x, d$y_pre - c_A, 0)
  indicator <- type != "O3" && any(kept)
  cond <- d$cond
  X <- cbind("(Intercept)" = 1, sapply(seq_len(k - 1L), function(j) as.numeric(cond == j)),
             pretested = pre, pre_obs = z)
  colnames(X)[1 + seq_len(k - 1L)] <- paste0("treat_", seq_len(k - 1L))
  if (indicator) X <- cbind(X, pre_missing = as.numeric(kept))
  inter <- sapply(seq_len(k - 1L), function(j) as.numeric(cond == j) * pre)
  X <- cbind(X, matrix(inter, ncol = k - 1L, dimnames = list(NULL, paste0("treat_", seq_len(k - 1L), ":pretested"))))
  w <- rep(1, nrow(X))
  keys <- contrast_keys(k)
  if (type == "O5w" && indicator) {
    if (!is.finite(r_hat)) return(list(failed = TRUE, keys = keys))
    w[kept] <- 1 - r_hat^2
  }
  Xa <- X[an, , drop = FALSE]
  fit <- wls_hc3(Xa, d$y_post[an], w[an])
  if (is.null(fit)) return(list(failed = TRUE, keys = keys))
  L <- contrast_matrix(k, colnames(X))
  m_bar <- sum(kept) / sum(an & pre)
  is_pre <- keys$contrast %in% contrasts_pretest
  if (indicator) L[is_pre, "pre_missing"] <- m_bar * L[is_pre, "pretested"]
  b <- fit$beta[["pre_obs"]]
  g <- if (indicator) fit$beta[["pre_missing"]] else 0
  # d beta / d c.
  dmask <- has_x[an]
  wa <- w[an]
  dbeta <- drop(fit$XtWX_inv %*% (-(sum(dmask * wa * fit$e)) * (colnames(X) == "pre_obs") +
                                    fit$beta[["pre_obs"]] * colSums(Xa * (wa * dmask))))
  est <- drop(L %*% fit$beta)
  se <- numeric(nrow(L))
  members_c <- (an & has_x)[an]
  members_m <- (an & pre)[an]
  for (i in seq_len(nrow(L))) {
    v <- drop(t(L[i, ]) %*% fit$V %*% L[i, ])
    adjust <- type == "O3" || is_pre[i]
    if (adjust) {
      Dc <- sum(L[i, ] * dbeta)
      Dm <- if (indicator) g * L[i, "pretested"] else 0
      terms <- stacked_terms(fit$G, list(list(a = Dc * z[an], member = members_c),
                                         list(a = Dm * as.numeric(kept[an]), member = members_m)),
                             rep(TRUE, sum(an)))
      v <- v + 2 * sum(L[i, ] * terms$cross) + terms$v
    }
    se[i] <- if (hc3_undefined(fit, L[i, ])) NA_real_ else sqrt(v)
  }
  out <- list(failed = FALSE, keys = keys, estimate = est, std_error = se, df = rep(fit$df, length(est)),
              slope = b, gamma = if (indicator) g else NA_real_, m_bar = m_bar, center = c_A, n_kept = sum(kept),
              n_kept_arm = vapply(0:(k - 1L), function(j) sum(kept & cond == j), 0L),
              p_bar = 1 - m_bar, mean_pre = vapply(0:(k - 1L), function(j) mean(d$y_pre[an & has_x & cond == j]), 0))
  if (center_B) {
    # Center B (the "observed" center): every pretested participant with a
    # pretest, with a posttest or without.
    c_B <- mean(d$y_pre[has_x])
    shift <- c_B - c_A
    kz <- if (indicator) 1 - m_bar else 1
    estB <- seB <- numeric(sum(is_pre))
    rows_pre <- which(is_pre)
    frame_in <- an | has_x
    in_model <- an[frame_in]
    zf <- ifelse(has_x, d$y_pre - c_A, 0)[frame_in]
    Gf <- fit$G
    for (j in seq_along(rows_pre)) {
      i <- rows_pre[j]
      LB <- L[i, ]
      LB["pre_obs"] <- LB["pre_obs"] + shift * kz * L[i, "pretested"]
      estB[j] <- sum(LB * fit$beta)
      Dc <- b * kz * L[i, "pretested"]
      Dm <- if (indicator) (g - b * shift) * L[i, "pretested"] else 0
      terms <- stacked_terms(Gf, list(list(a = Dc * zf, member = has_x[frame_in]),
                                      list(a = Dm * as.numeric(kept[frame_in]), member = (an & pre)[frame_in])),
                             in_model)
      v <- drop(t(LB) %*% fit$V %*% LB) + 2 * sum(LB * terms$cross) + terms$v
      seB[j] <- if (hc3_undefined(fit, LB)) NA_real_ else sqrt(v)
    }
    out$estimate_B <- estB
    out$std_error_B <- seB
    out$center_B <- c_B
  }
  out
}

own_values <- function(o, method, s) {
  kA <- row_key(data.frame(method = method, inference = "fit", scale = "model", center = "A", o$keys))
  if (isTRUE(o$failed)) return(value_frame(kA, NA, NA, NA, NA, NA, "error"))
  q <- stats::qt(0.975, o$df)
  is_pre <- o$keys$contrast %in% contrasts_pretest
  lo <- o$estimate - q * o$std_error
  st <- status_of(o$estimate, o$std_error, lo, one = is_pre & o$n_kept == 1L)
  value_frame(kA, o$estimate, o$std_error, o$df, lo, o$estimate + q * o$std_error, st)
}

# ---- The study's own standardization for blocks B and C (agreement check 1) ---------------

# marginal_solomon()'s estimates and delta-method standard errors of the O5
# fit, computed again from a glm() fit of this script, at the analyzed set
# (center A) and at the observed set (center B), as the decision record
# (section 5) and the package's help set them out: each participant's risk
# (or rate) predicted under treatment and under control and averaged within
# the pretest condition; a kept participant's own indicator; the kept
# participants' risks set to their shared outcome when they all share one;
# at the observed set with kept participants, the pretested cells in two
# strata, the kept participants with total weight m and those with a
# pretest with 1 - m. The standard errors: the gradient times the HC3
# covariance, plus, for the pretest effects, the variance of the
# standardization stacked with the model.
own_marginal <- function(d, s) {
  count <- s$outcome == "count"
  linkinv <- if (count) exp else stats::plogis
  dlink <- if (count) exp else stats::dlogis
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  has_x <- pre & !is.na(d$y_pre)
  kept <- an & pre & !has_x
  c_A <- mean(d$y_pre[an & has_x])
  z <- ifelse(has_x, d$y_pre - c_A, 0)
  indicator <- any(kept)
  frame <- data.frame(y = d$y_post, treat = d$treat, pretested = d$pretested, pre_obs = z)
  fml <- y ~ treat * pretested + pre_obs
  if (indicator) {
    frame$pre_missing <- as.integer(kept)
    fml <- y ~ treat * pretested + pre_obs + pre_missing
  }
  fam <- if (count) stats::poisson() else stats::binomial()
  gl <- suppressWarnings(stats::glm(fml, family = fam, data = frame[an, , drop = FALSE]))
  b <- stats::coef(gl)
  if (anyNA(b)) return(NULL)
  X <- stats::model.matrix(gl)
  hc <- wls_hc3(X, gl$residuals, gl$weights, e_given = gl$residuals)
  if (is.null(hc)) return(NULL)
  y <- d$y_post[an]
  outcome <- NULL
  if (indicator) {
    yk <- y[kept[an]]
    if (all(yk == 0)) outcome <- 0
    if (!count && all(yk == 1)) outcome <- 1
  }
  bt <- b[["treat"]]
  btp <- b[["treat:pretested"]]
  design <- function(rows_frame) {
    f <- frame[rows_frame, , drop = FALSE]
    f$y <- 0
    if (indicator) f$pre_missing <- as.integer(kept[rows_frame])
    stats::model.matrix(stats::delete.response(stats::terms(gl)), f)
  }
  separated_cell <- {
    cells <- split(y, list(d$treat[an], d$pretested[an]))
    if (count) any(vapply(cells, function(v) all(v == 0), TRUE)) else any(vapply(cells, function(v) all(v == 0) || all(v == 1), TRUE))
  }
  at_set <- function(set_rows, strata) {
    Xs <- design(set_rows)
    in_model <- an[set_rows]
    ps <- pre[set_rows]
    ks <- kept[set_rows]
    base <- drop(Xs %*% b) - Xs[, "treat"] * bt - Xs[, "treat:pretested"] * btp
    weights <- NULL
    if (strata) {
      m <- sum(ks) / sum(ps & in_model)
      wp <- ps & !ks
      weights <- numeric(length(ks))
      weights[wp] <- (1 - m) / sum(wp)
      weights[ks] <- m / sum(ks)
    }
    fixed <- if (!is.null(outcome)) ifelse(ks, outcome, NA) else rep(NA, length(ks))
    cell <- function(t, p) {
      rows <- if (p == 1) ps else !ps
      Xc <- Xs[rows, , drop = FALSE]
      Xc[, "treat"] <- t
      Xc[, "treat:pretested"] <- t * p
      eta <- base[rows] + t * bt + t * p * btp
      risk <- linkinv(eta)
      slope <- dlink(eta)
      if (p == 1) {
        set <- !is.na(fixed[rows])
        risk[set] <- fixed[rows][set]
        slope[set] <- 0
      }
      if (p == 1 && !is.null(weights)) {
        wt <- weights[rows]
        return(list(risk = sum(wt * risk), slope = colSums(wt * slope * Xc), each = risk))
      }
      list(risk = mean(risk), slope = colMeans(slope * Xc), each = risk)
    }
    cl <- list(t1p1 = cell(1, 1), t0p1 = cell(0, 1), t1p0 = cell(1, 0), t0p0 = cell(0, 0))
    r <- vapply(cl, `[[`, 0, "risk")
    D <- do.call(rbind, lapply(cl, `[[`, "slope"))
    f <- matrix(0, length(ps), 4, dimnames = list(NULL, names(cl)))
    f[ps, "t1p1"] <- cl$t1p1$each
    f[ps, "t0p1"] <- cl$t0p1$each
    f[!ps, "t1p0"] <- cl$t1p0$each
    f[!ps, "t0p0"] <- cl$t0p0$each
    degenerate <- if (count) any(r < 1e-8) else any(r < 1e-8 | r > 1 - 1e-8)
    out <- list()
    for (sc in c("difference", "ratio")) {
      gfun <- switch(sc, difference = identity, ratio = log)
      gd <- function(x) if (sc == "difference") 1 else 1 / x
      undefined <- sc == "ratio" && (degenerate || separated_cell)
      tr <- (r[["t1p1"]] + r[["t1p0"]]) / 2
      co <- (r[["t0p1"]] + r[["t0p0"]]) / 2
      te <- (r[["t1p1"]] + r[["t0p1"]]) / 2
      un <- (r[["t1p0"]] + r[["t0p0"]]) / 2
      est <- c(gfun(tr) - gfun(co),
               (gfun(r[["t1p1"]]) - gfun(r[["t0p1"]])) - (gfun(r[["t1p0"]]) - gfun(r[["t0p0"]])),
               gfun(r[["t1p1"]]) - gfun(r[["t0p1"]]), gfun(r[["t1p0"]]) - gfun(r[["t0p0"]]),
               gfun(r[["t0p1"]]) - gfun(r[["t0p0"]]), gfun(r[["t1p1"]]) - gfun(r[["t1p0"]]), gfun(te) - gfun(un))
      J <- rbind(c(gd(tr), -gd(co), gd(tr), -gd(co)) / 2,
                 c(gd(r[["t1p1"]]), -gd(r[["t0p1"]]), -gd(r[["t1p0"]]), gd(r[["t0p0"]])),
                 c(gd(r[["t1p1"]]), -gd(r[["t0p1"]]), 0, 0),
                 c(0, 0, gd(r[["t1p0"]]), -gd(r[["t0p0"]])),
                 c(0, gd(r[["t0p1"]]), 0, -gd(r[["t0p0"]])),
                 c(gd(r[["t1p1"]]), 0, -gd(r[["t1p0"]]), 0),
                 c(gd(te), gd(te), -gd(un), -gd(un)) / 2)
      grad <- J %*% D
      se <- vapply(seq_len(7), function(i) {
        if (undefined || hc3_undefined(hc, grad[i, ])) return(NA_real_)
        drop(t(grad[i, ]) %*% hc$V %*% grad[i, ])
      }, 0)
      for (i in 5:7) {
        if (is.na(se[i])) next
        a <- drop(f %*% J[i, ])
        terms <- if (is.null(weights)) {
          stacked_one <- function(member) list(a = a, member = member)
          # Two samples, the pretested and the unpretested participants
          # standardized over (the package's .center_terms()).
          stacked_terms(hc$G, list(stacked_one(ps), stacked_one(!ps)), in_model)
        } else {
          m <- sum(ks) / sum(ps & in_model)
          wp <- ps & !ks
          between <- mean(a[ks]) - mean(a[wp])
          stacked_terms(hc$G, list(list(a = between * ks, member = ps & in_model),
                                   list(a = m * a, member = ks), list(a = (1 - m) * a, member = wp),
                                   list(a = a, member = !ps)), in_model)
        }
        se[i] <- se[i] + 2 * sum(grad[i, ] * terms$cross) + terms$v
      }
      if (undefined) est[] <- NA_real_
      out[[sc]] <- list(estimate = est, std_error = sqrt(se))
    }
    out$risks <- r
    out
  }
  rows_A <- an
  rows_B <- an | has_x
  list(A = at_set(rows_A, FALSE), B = at_set(rows_B, indicator && any(!an[rows_B])),
       separated_kept = !is.null(outcome), fit = gl, center = c_A)
}

# ---- The arm check (item 7d), computed directly -----------------------------------------

# For each treatment against the control, among the analyzed pretested
# participants: Welch's (1947) t test of the mean observed pretest, two-sided,
# Hedges' g (What Works Clearinghouse, 2022, eqs. E.1-E.3, p. 162), and
# Fisher's exact test of the share without a pretest (the two-sided p-value
# as stats::fisher.test() computes it for a 2 x 2 table, written out here).
fisher_2x2 <- function(tab) {
  m <- sum(tab[, 1L])
  n <- sum(tab[, 2L])
  k <- sum(tab[1L, ])
  x <- tab[1L, 1L]
  lo <- max(0L, k - n)
  hi <- min(k, m)
  support <- lo:hi
  logdc <- stats::dhyper(support, m, n, k, log = TRUE)
  dd <- exp(logdc - max(logdc))
  dd <- dd / sum(dd)
  sum(dd[dd <= dd[x - lo + 1L] * (1 + 10^(-7))])
}
arm_check <- function(d, s) {
  an <- d$pretested == 1 & !is.na(d$y_post)
  out <- lapply(seq_len(s$k - 1L), function(j) {
    xc <- d$y_pre[an & d$cond == 0]
    xt <- d$y_pre[an & d$cond == j]
    oc <- xc[!is.na(xc)]
    ot <- xt[!is.na(xt)]
    nc <- length(oc)
    nt <- length(ot)
    res <- c(difference = NA, g = NA, t = NA, df = NA, p = NA, fisher_p = NA)
    if (nc && nt) res[["difference"]] <- mean(ot) - mean(oc)
    if (nc > 1L && nt > 1L) {
      vc <- stats::var(oc)
      vt <- stats::var(ot)
      if (vc + vt > 0) {
        se2 <- vt / nt + vc / nc
        tt <- (mean(ot) - mean(oc)) / sqrt(se2)
        df <- se2^2 / ((vt / nt)^2 / (nt - 1) + (vc / nc)^2 / (nc - 1))
        pooled <- sqrt(((nt - 1) * vt + (nc - 1) * vc) / (nt + nc - 2))
        res[c("g", "t", "df", "p")] <- c((1 - 3 / (4 * (nt + nc - 2) - 1)) * (mean(ot) - mean(oc)) / pooled,
                                         tt, df, 2 * stats::pt(-abs(tt), df))
      }
    }
    tab <- rbind(c(sum(is.na(xc)), nc), c(sum(is.na(xt)), nt))
    if (all(rowSums(tab) > 0) && all(colSums(tab) > 0)) res[["fisher_p"]] <- fisher_2x2(tab)
    res
  })
  out
}

# ---- Agreement checks -----------------------------------------------------------------------

# The warnings of the agreement checks' own calls (check 4's refit, check
# 5's check_solomon_missing(), and the glm() fits of checks 1 and 7) are
# not the replication's: no method of the protocol raised them. Inside
# routed(), counted() muffles none of them, and each warning is signalled
# again as a warning of the class "missing_pretest_agreement_warning",
# whose message names the check and the warning's own class. The harness
# then records it under that class (tools/sim/contract.R), and the summary
# reports it in failures.csv apart from the warnings of the methods.
agreement_warning_class <- "missing_pretest_agreement_warning"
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

agreement_rows <- function(check, method, quantity, package, direct, tolerance, relative = FALSE,
                           scale = "", center = "", comparison = "", contrast = "", passed = NULL) {
  package <- as.numeric(package)
  direct <- as.numeric(direct)
  diff <- abs(package - direct)
  if (relative) diff <- diff / abs(direct)
  if (is.null(passed)) {
    both_na <- is.na(package) & is.na(direct)
    passed <- both_na | (!is.na(diff) & diff <= tolerance)
    passed[is.na(package) != is.na(direct)] <- FALSE
    # Two infinities of the same sign agree.
    same_inf <- is.infinite(package) & is.infinite(direct) & package == direct
    passed[same_inf] <- TRUE
    diff[same_inf | both_na] <- NA_real_
  }
  data.frame(check = check, method = method, scale = scale, center = center, comparison = comparison,
             contrast = contrast, quantity = quantity, package = package, direct = direct, abs_diff = diff,
             tolerance = tolerance, relative = relative, passed = as.logical(passed), stringsAsFactors = FALSE)
}

# Values of a value frame by key.
by_key <- function(v, keys, column) v[[column]][match(keys, v$key)]

# Agreement check 1 (identity link): O5, the package against this script's
# own code, every contrast at both centers.
check1_gaussian <- function(s, fit5, own5) {
  if (failed(fit5) || isTRUE(own5$failed)) return(NULL)
  pv <- fit_values(fit5, "O5", s, with_B = TRUE)
  kA <- row_key(data.frame(method = "O5", inference = "fit", scale = "model", center = "A", own5$keys))
  pre <- own5$keys$contrast %in% contrasts_pretest
  kB <- row_key(data.frame(method = "O5", inference = "fit", scale = "model", center = "B", own5$keys[pre, ]))
  k <- own5$keys
  rbind(
    agreement_rows("1. O5 package = direct", "O5", "estimate", by_key(pv, kA, "estimate"), own5$estimate, tol_est,
                   scale = "model", center = "A", comparison = k$comparison, contrast = k$contrast),
    agreement_rows("1. O5 package = direct", "O5", "std_error", by_key(pv, kA, "std_error"), own5$std_error, tol_se,
                   relative = TRUE, scale = "model", center = "A", comparison = k$comparison, contrast = k$contrast),
    agreement_rows("1. O5 package = direct", "O5", "estimate", by_key(pv, kB, "estimate"), own5$estimate_B, tol_est,
                   scale = "model", center = "B", comparison = k$comparison[pre], contrast = k$contrast[pre]),
    agreement_rows("1. O5 package = direct", "O5", "std_error", by_key(pv, kB, "std_error"), own5$std_error_B, tol_se,
                   relative = TRUE, scale = "model", center = "B", comparison = k$comparison[pre], contrast = k$contrast[pre]))
}

# Agreement check 1 (blocks B and C): marginal_solomon()'s standardized
# estimates and delta-method standard errors of O5, at both sets.
check1_marginal <- function(s, res5, own) {
  if (failed(res5) || is.null(own)) return(NULL)
  keys <- contrast_keys(2L)
  out <- list()
  for (center in c("A", "B")) {
    e <- if (center == "A") res5$effects else {
      p <- res5$pretest_sensitivity$effects
      p[p$center == "observed", , drop = FALSE]
    }
    for (sc in c("difference", "ratio")) {
      sub <- e[unname(scale_name[e$scale]) == sc, , drop = FALSE]
      i <- match(keys$contrast, sub$contrast)
      want <- if (center == "A") seq_len(7) else 5:7
      i <- i[want]
      est <- sub$estimate[i]
      if (sc == "ratio") est <- log(est)
      mine <- own[[center]][[sc]]
      out[[length(out) + 1L]] <- rbind(
        agreement_rows("1. O5 package = direct", "O5", "estimate", est, mine$estimate[want], tol_glm,
                       scale = sc, center = center, contrast = keys$contrast[want]),
        agreement_rows("1. O5 package = direct", "O5", "std_error", sub$std.error[i], mine$std_error[want], tol_glm,
                       relative = TRUE, scale = sc, center = center, contrast = keys$contrast[want]))
    }
  }
  do.call(rbind, out)
}

# Agreement check 2: identities (i), (ii), and (iii) of the decision record
# (section 3), at center A on the identity link, for each condition t:
#   (i)   O3: PE_t = raw_t - b p_t (xbar_t - c)
#   (ii)  O1: PE_t = raw_t + m_t (ybar_with,t - ybar_without,t) - b (xbar_t - c)
#   (iii) O5: PE_t = raw_t - b p_t (xbar_t - c) + (m - m_t) gamma
# raw_t is the analyzed participants' raw pretest effect in condition t,
# p_t the share of its analyzed pretested participants with a pretest,
# m_t = 1 - p_t, xbar_t their mean pretest, c the pooled mean of the
# analyzed participants' observed pretests, m the pooled share without a
# pretest, and b and gamma the estimates of the fit named.
check2 <- function(d, s, fit1, fit5, own3) {
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  has_x <- pre & !is.na(d$y_pre)
  keys <- contrast_keys(s$k)
  c0 <- mean(d$y_pre[an & has_x])
  m_all <- sum(an & pre & !has_x) / sum(an & pre)
  out <- list()
  for (j in 0:(s$k - 1L)) {
    in_t <- d$cond == j
    p_rows <- an & pre & in_t
    raw <- mean(d$y_post[p_rows]) - mean(d$y_post[an & !pre & in_t])
    p_t <- mean(has_x[p_rows])
    m_t <- 1 - p_t
    xbar <- mean(d$y_pre[p_rows & has_x])
    with <- mean(d$y_post[p_rows & has_x])
    without <- if (any(p_rows & !has_x)) mean(d$y_post[p_rows & !has_x]) else 0
    key <- if (j == 0L) which(keys$contrast == contrasts_pretest[1]) else
      which(keys$contrast == contrasts_pretest[2] & (s$k == 2L | keys$comparison == as.character(j)))
    lab <- keys[key, ]
    pe_of <- function(fit) fit$effects$estimate[match(paste(lab$comparison, lab$contrast),
      paste(if ("comparison" %in% names(fit$effects)) fit$effects$comparison else "", fit$effects$contrast))]
    if (!failed(fit1)) {
      b1 <- fit1$pretest_sensitivity$slope
      out[[length(out) + 1L]] <- agreement_rows("2. identities", "O1", "identity (ii)", pe_of(fit1),
        raw + m_t * (with - without) - b1 * (xbar - c0), tol_identity, scale = "model", center = "A",
        comparison = lab$comparison, contrast = lab$contrast)
    }
    if (!failed(fit5)) {
      b5 <- fit5$pretest_sensitivity$slope
      g5 <- if ("pre_missing" %in% fit5$coefficients$term) fit5$coefficients$estimate[fit5$coefficients$term == "pre_missing"] else 0
      out[[length(out) + 1L]] <- agreement_rows("2. identities", "O5", "identity (iii)", pe_of(fit5),
        raw - b5 * p_t * (xbar - c0) + (m_all - m_t) * g5, tol_identity, scale = "model", center = "A",
        comparison = lab$comparison, contrast = lab$contrast)
    }
    if (!isTRUE(own3$failed)) {
      out[[length(out) + 1L]] <- agreement_rows("2. identities", "O3", "identity (i)", own3$estimate[key],
        raw - own3$slope * p_t * (xbar - c0), tol_identity, scale = "model", center = "A",
        comparison = lab$comparison, contrast = lab$contrast)
    }
  }
  do.call(rbind, out)
}

# Agreement check 3: Treatment | unpretested is the same in REF, O1, O2, and
# O5; in blocks B and C on the model scale (estimate and HC3 SE) and on
# each scale of the delta method.
check3 <- function(s, vals) {
  keys <- contrast_keys(s$k)
  un <- keys[keys$contrast == contrasts_all[4], , drop = FALSE]
  sets <- if (s$outcome == "gaussian") list(c("fit", "model")) else
    list(c("fit", "model"), c("delta", "difference"), c("delta", "ratio"))
  tol <- if (s$outcome == "gaussian") tol_same else tol_glm
  out <- list()
  for (st in sets) {
    kk <- function(m) row_key(data.frame(method = m, inference = st[1], scale = st[2], center = "A", un))
    ref_ok <- by_key(vals, kk("REF"), "status") != "error"
    for (m in c("O1", "O2", "O5")) {
      ok <- ref_ok & by_key(vals, kk(m), "status") != "error"
      if (!any(ok)) next
      for (q in c("estimate", "std_error")) {
        out[[length(out) + 1L]] <- agreement_rows("3. Treatment | unpretested", m, q, by_key(vals, kk(m), q)[ok],
          by_key(vals, kk("REF"), q)[ok], tol, relative = q == "std_error", scale = st[2], center = "A",
          comparison = un$comparison[ok], contrast = un$contrast[ok])
      }
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Agreement check 4: REF refitted with missing_pretest = "indicator" gives
# the same estimates and standard errors in fit$effects.
# Every replication of the first 20 gives check 4 at least one row, so that
# the summary can see that the check was made on each of them: where REF
# itself failed, a row that was not compared.
check4 <- function(d, s, fitR) {
  if (failed(fitR)) {
    return(agreement_rows("4. no missing pretest", "REF", "estimate", NA, NA, tol_same, scale = "model",
                          center = "A", passed = NA))
  }
  w <- pkg_fit(d, s, "REFi")
  if (failed(w$value)) {
    return(agreement_rows("4. no missing pretest", "REF", "refit", NA, 0, tol_same, passed = FALSE))
  }
  a <- fitR$effects
  b <- w$value$effects
  keys <- paste(if ("comparison" %in% names(a)) a$comparison else "", a$contrast)
  rbind(
    agreement_rows("4. no missing pretest", "REF", "estimate", b$estimate, a$estimate, tol_same, scale = "model",
                   center = "A", comparison = if ("comparison" %in% names(a)) a$comparison else "", contrast = a$contrast),
    agreement_rows("4. no missing pretest", "REF", "std_error", b$std.error, a$std.error, tol_same, relative = TRUE,
                   scale = "model", center = "A", comparison = if ("comparison" %in% names(a)) a$comparison else "", contrast = a$contrast))
}

# Agreement check 5: the arm check computed directly against item 7d of
# check_solomon_missing().
check5 <- function(d, s, own) {
  cm <- counted(check_solomon_missing(d$y_post, d$treat, d$pretested, d$y_pre,
                                      control = if (s$k > 2L) "0" else NULL))
  comps <- arm_comparisons(s$k)
  if (failed(cm$value)) {
    return(agreement_rows("5. arm check", "O5", "check_solomon_missing", NA, 0, tol_same, passed = FALSE))
  }
  a <- cm$value$missing_pretest_arm_check
  out <- list()
  for (j in seq_along(comps)) {
    mine <- own[[j]]
    if (is.null(a)) {
      out[[j]] <- agreement_rows("5. arm check", "O5", c("t", "g", "p", "fisher_p"), NA, mine[c("t", "g", "p", "fisher_p")],
                                 tol_same, comparison = comps[j], passed = NA)
      next
    }
    row <- if (s$k == 2L) 1L else match(comps[j], a$comparison)
    out[[j]] <- agreement_rows("5. arm check", "O5", c("t", "g", "p", "fisher_p"),
                               c(a$statistic[row], a$g[row], a$p.value[row], a$fisher_p[row]),
                               mine[c("t", "g", "p", "fisher_p")], tol_same, comparison = comps[j])
  }
  do.call(rbind, out)
}

# Agreement check 6: with posttests lost, O5's pretest effects at center B
# equal those at center A plus b (1 - m) (c_B - c_A), on the model scale.
check6 <- function(s, fit5) {
  if (failed(fit5)) return(NULL)
  keys <- contrast_keys(s$k)
  pre <- keys[keys$contrast %in% contrasts_pretest, , drop = FALSE]
  p <- fit5$pretest_sensitivity$effects
  pc <- if ("comparison" %in% names(p)) p$comparison else rep("", nrow(p))
  at <- function(center) p$estimate[p$center == center][match(paste(pre$comparison, pre$contrast),
                                                               paste(pc, p$contrast)[p$center == center])]
  share <- fit5$missing_pretest_share
  if (is.na(share)) share <- 0
  want <- at("analyzed") + fit5$pretest_sensitivity$slope * (1 - share) *
    (fit5$pretest_mean_observed - fit5$pretest_mean_analyzed)
  got <- at("observed")
  fin <- is.finite(got) & is.finite(want)
  agreement_rows("6. center B", "O5", "estimate", got, want, tol_center, scale = "model", center = "B",
                 comparison = pre$comparison, contrast = pre$contrast, passed = ifelse(fin, abs(got - want) <= tol_center, NA))
}

# Agreement check 7, its first part (block B): on a data set whose kept
# participants all share an outcome, marginal_solomon()'s standardized risks
# and contrasts for O5 equal this script's computation: the kept
# participants' risks set to their outcome, and the model without the
# indicator fitted to the other participants. Its second part compares
# O5's failed resamples with REF's (check7_refits()).
check7_estimates <- function(d, s, res5) {
  if (failed(res5)) return(NULL)
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  has_x <- pre & !is.na(d$y_pre)
  kept <- an & pre & !has_x
  c_A <- mean(d$y_pre[an & has_x])
  outcome <- d$y_post[kept][1L]
  others <- an & !kept
  frame <- data.frame(y = d$y_post, treat = d$treat, pretested = d$pretested, pre_obs = ifelse(has_x, d$y_pre - c_A, 0))
  gl <- suppressWarnings(stats::glm(y ~ treat * pretested + pre_obs, family = stats::binomial(),
                                    data = frame[others, , drop = FALSE]))
  nd <- frame[an, , drop = FALSE]
  risk_at <- function(t) {
    f <- nd
    f$treat <- t
    r <- stats::predict(gl, newdata = f, type = "response")
    r[kept[an]] <- outcome
    r
  }
  p_an <- pre[an]
  r1 <- risk_at(1L)
  r0 <- risk_at(0L)
  r <- c(t1p1 = mean(r1[p_an]), t0p1 = mean(r0[p_an]), t1p0 = mean(r1[!p_an]), t0p0 = mean(r0[!p_an]))
  est <- function(gfun) {
    tr <- (r[["t1p1"]] + r[["t1p0"]]) / 2; co <- (r[["t0p1"]] + r[["t0p0"]]) / 2
    te <- (r[["t1p1"]] + r[["t0p1"]]) / 2; un <- (r[["t1p0"]] + r[["t0p0"]]) / 2
    c(gfun(tr) - gfun(co), (gfun(r[["t1p1"]]) - gfun(r[["t0p1"]])) - (gfun(r[["t1p0"]]) - gfun(r[["t0p0"]])),
      gfun(r[["t1p1"]]) - gfun(r[["t0p1"]]), gfun(r[["t1p0"]]) - gfun(r[["t0p0"]]),
      gfun(r[["t0p1"]]) - gfun(r[["t0p0"]]), gfun(r[["t1p1"]]) - gfun(r[["t1p0"]]), gfun(te) - gfun(un))
  }
  e <- res5$effects
  # The ratio scale is undefined, as in own_marginal() and the package, when
  # a risk is within 1e-8 of 0 or 1 or a Solomon cell of the analyzed
  # participants has only events or only non-events.
  cells <- split(d$y_post[an], list(d$treat[an], d$pretested[an]))
  separated_cell <- any(vapply(cells, function(v) all(v == 0) || all(v == 1), TRUE))
  out <- list(agreement_rows("7. separation, estimates", "O5", "risk", res5$risks$risk, r, tol_glm,
                             contrast = c("t1p1", "t0p1", "t1p0", "t0p0")))
  for (sc in c("difference", "ratio")) {
    sub <- e[unname(scale_name[e$scale]) == sc, , drop = FALSE]
    pk <- sub$estimate[match(contrasts_all, sub$contrast)]
    mine <- if (sc == "difference") est(identity) else est(log)
    if (sc == "ratio") pk <- log(pk)
    if (sc == "ratio" && (any(r < 1e-8 | r > 1 - 1e-8) || separated_cell)) mine[] <- NA_real_
    out[[length(out) + 1L]] <- agreement_rows("7. separation, estimates", "O5", "estimate", pk, mine, tol_glm,
                                              scale = sc, contrast = contrasts_all)
  }
  do.call(rbind, out)
}
check7_refits <- function(set, boot_ref, boot_o5) {
  ok <- !failed(boot_ref) && !failed(boot_o5)
  excess <- if (ok) boot_o5$failures - boot_ref$failures else NA_real_
  agreement_rows("7. separation, refits", "O5", set, if (ok) boot_o5$failures else NA,
                 if (ok) boot_ref$failures else NA, check7_limit,
                 passed = if (ok) excess < check7_limit else FALSE)
}

# ---- One replication -------------------------------------------------------------------------

replicate_missing_pretest <- function(s, rep) {
  d <- make_data(s)
  stream <- get(".Random.seed", envir = globalenv())
  lay_keys <- layout_keys[[s$scenario]]
  counted_classes$known <- warning_classes(s)
  vals <- list()
  data_vals <- list()
  warned <- character()
  set_data <- function(contrast, value, comparison = "") {
    data_vals[[length(data_vals) + 1L]] <<- data.frame(
      key = row_key(data.frame(method = "data", inference = "", scale = "", center = "", comparison = comparison,
                               contrast = contrast)), estimate = as.numeric(value), stringsAsFactors = FALSE)
  }
  gaussian <- s$outcome == "gaussian"
  an <- !is.na(d$y_post)
  pre <- d$pretested == 1
  has_x <- pre & !is.na(d$y_pre)
  kept <- an & pre & !has_x
  n_kept <- sum(kept)
  one_kept <- n_kept == 1L
  separation <- FALSE
  if (s$outcome == "binary" && n_kept > 0L) separation <- length(unique(d$y_post[kept])) == 1L
  if (s$outcome == "count" && n_kept > 0L) separation <- all(d$y_post[kept] == 0)

  # The package's methods.
  fits <- list()
  for (m in c("REF", "O1", "O5", "O2")) {
    f <- pkg_fit(d, s, m)
    fits[[m]] <- f$value
    warned <- c(warned, f$warnings)
    vals[[m]] <- fit_values(f$value, m, s, one_kept = one_kept, separation = separation)
    if (gaussian) set_data("df", if (failed(f$value)) NA else stats::df.residual(f$value$model), m)
  }
  r_hat <- r_hat_of(d)
  own <- list()
  margs <- list()
  boots <- list()
  if (gaussian) {
    # (O5 by this script's own code, for agreement check 1 only, is fitted
    # inside the agreement checks' clock below.)
    own$O3 <- own_fit(d, s, "O3")
    own$O5w <- own_fit(d, s, "O5w", r_hat = r_hat)
    vals$O3 <- own_values(own$O3, "O3", s)
    vals$O5w <- own_values(own$O5w, "O5w", s)
    set_data("df", if (isTRUE(own$O3$failed)) NA else own$O3$df[1L], "O3")
    set_data("df", if (isTRUE(own$O5w$failed)) NA else own$O5w$df[1L], "O5w")
  } else {
    for (m in c("REF", "O1", "O5", "O2")) {
      md <- pkg_marginal(fits[[m]], delta = TRUE)
      margs[[m]] <- md$value
      warned <- c(warned, md$warnings)
      vals[[paste(m, "delta")]] <- marginal_values(md$value, m, "delta", s, one_kept = one_kept)
    }
  }
  # No fit or delta method draws a random number: only the bootstrap below
  # draws, from the task's stream.
  if (!identical(stream, get(".Random.seed", envir = globalenv()))) {
    stop("A fit moved the task's random-number stream.", call. = FALSE)
  }
  if (!gaussian) {
    if (s$outcome == "binary") {
      for (m in c("REF", "O5")) {
        mb <- pkg_marginal(fits[[m]], delta = FALSE)
        boots[[m]] <- mb$value
        warned <- c(warned, mb$warnings)
        bv <- marginal_values(mb$value, m, "bootstrap", s, one_kept = one_kept)
        vals[[paste(m, "bootstrap")]] <- bv
        # The percentile limits, in rows of their own.
        low <- bv
        low$key <- sub("\rbootstrap\r", "\rbootstrap_low\r", low$key, fixed = TRUE)
        low$estimate <- bv$conf_low
        low$std_error <- NA_real_
        high <- low
        high$key <- sub("\rbootstrap_low\r", "\rbootstrap_high\r", high$key, fixed = TRUE)
        high$estimate <- bv$conf_high
        vals[[paste(m, "low")]] <- low
        vals[[paste(m, "high")]] <- high
        set_data("boot_failures", if (failed(mb$value)) NA else mb$value$failures, m)
      }
      ir <- if (!failed(boots$O5) && !is.null(boots$O5$indicator_refits)) boots$O5$indicator_refits else c(NA, NA)
      set_data("refits_none_kept", ir[[1L]], "O5")
      set_data("refits_shared_outcome", ir[[2L]], "O5")
      set_data("kept_outcome_1", sum(d$y_post[kept] == 1))
      set_data("kept_outcome_0", sum(d$y_post[kept] == 0))
    } else {
      set_data("kept_count_0", sum(d$y_post[kept] == 0))
    }
  }
  stream <- get(".Random.seed", envir = globalenv())

  # The replication's own quantities.
  f5 <- fits$O5
  arms <- arm_labels(s$k)
  for (j in seq_along(arms)) {
    in_j <- d$cond == (j - 1L)
    set_data("kept", sum(kept & in_j), arms[j])
    set_data("arm_mean", if (any(an & has_x & in_j)) mean(d$y_pre[an & has_x & in_j]) else NA, arms[j])
  }
  set_data("m_bar", sum(kept) / sum(an & pre))
  set_data("center_A", mean(d$y_pre[an & has_x]))
  set_data("center_B", mean(d$y_pre[has_x]))
  set_data("slope_O5", if (failed(f5)) NA else f5$pretest_sensitivity$slope)
  set_data("gamma_O5", if (failed(f5) || !"pre_missing" %in% f5$coefficients$term) NA else
    f5$coefficients$estimate[f5$coefficients$term == "pre_missing"])
  set_data("r_hat", r_hat)
  ac <- arm_check(d, s)
  comps <- arm_comparisons(s$k)
  for (j in seq_along(comps)) {
    set_data("arm_t", ac[[j]][["t"]], comps[j])
    set_data("arm_p", ac[[j]][["p"]], comps[j])
    set_data("arm_g", ac[[j]][["g"]], comps[j])
    set_data("arm_fisher_p", ac[[j]][["fisher_p"]], comps[j])
  }
  known <- warning_classes(s)
  for (cl in known) set_data("warnings", sum(warned == cl), cl)

  # The stored rows: the layout's row number, the status, the estimate, and
  # the standard error.
  v <- do.call(rbind, unname(vals))
  dv <- do.call(rbind, data_vals)
  i <- match(v$key, lay_keys)
  j <- match(dv$key, lay_keys)
  if (anyNA(i) || anyNA(j) || anyDuplicated(c(i, j)) || length(c(i, j)) != length(lay_keys)) {
    stop("The stored values do not fill the layout's rows exactly once.", call. = FALSE)
  }
  n_rows <- length(lay_keys)
  status <- integer(n_rows)
  estimate <- numeric(n_rows)
  std_error <- rep(NA_real_, n_rows)
  status[i] <- unname(status_codes[v$status])
  estimate[i] <- v$estimate
  std_error[i] <- v$std_error
  status[j] <- ifelse(is.na(dv$estimate), status_codes[["missing"]], status_codes[["ok"]])
  estimate[j] <- dv$estimate
  if (anyNA(status)) stop("A status is not one of the codes.", call. = FALSE)
  res <- data.frame(row = seq_len(n_rows), status = status, estimate = estimate, std_error = std_error)

  # Agreement checks (protocol, "Agreement checks" and "Tasks"): checks 1
  # to 4 and 6 on the first 20 replications (checks 3 and 4 by the
  # maintainer's decision; see study_task_size), check 5 on the first 3,
  # and check 7 on the replications of the plan's task 1 (see
  # plan_task_size()). Everything that only these checks need, this
  # script's own O5 fit and standardization for check 1 included, runs
  # inside sim_time_agreement(), so that the timing gate adds its time once
  # instead of multiplying it by R (tools/sim/README.md, "Adding a study",
  # item 2), and inside routed(), so that the warnings of the checks' own
  # calls are not recorded as the replication's. The summary fails a check
  # made on other replications, and check 4 made on fewer than all of the
  # first 20.
  agreement <- NULL
  in_task1 <- rep <= plan_task_size()
  if (in_task1 || rep <= check1_reps) {
    agreement <- sim_time_agreement({
      parts <- list()
      if (rep <= check1_reps) {
        parts$c1 <- routed("1", if (gaussian) check1_gaussian(s, f5, own_fit(d, s, "O5", center_B = TRUE)) else
          check1_marginal(s, margs$O5, own_marginal(d, s)))
        if (gaussian) parts$c2 <- routed("2", check2(d, s, fits$O1, f5, own$O3))
        if (s$post != "none") parts$c6 <- routed("6", check6(s, f5))
        parts$c3 <- routed("3", check3(s, v))
        parts$c4 <- routed("4", check4(d, s, fits$REF))
      }
      if (rep <= check5_reps) parts$c5 <- routed("5", check5(d, s, ac))
      if (s$outcome == "binary" && in_task1) {
        if (separation) {
          parts$c7e <- routed("7", check7_estimates(d, s, boots$O5))
          parts$c7s <- check7_refits("excess failed resamples (separation half)", boots$REF, boots$O5)
        }
        if (n_kept %in% 1:2) parts$c7d <- check7_refits("excess failed resamples (drop half)", boots$REF, boots$O5)
      }
      out <- if (length(parts)) do.call(rbind, unname(parts)) else NULL
      if (!is.null(out)) rownames(out) <- NULL
      out
    })
    if (!identical(stream, get(".Random.seed", envir = globalenv()))) {
      stop("An agreement check moved the task's random-number stream.", call. = FALSE)
    }
  }
  list(results = res, agreement = agreement)
}

# ---- True values ----------------------------------------------------------------------------

# The protocol's tables ("Estimands and true values"), in the order of
# contrasts_all; the summary takes the truth of each scenario from them.
# Amendment 1 corrects three entries of the count rate-difference table to
# the values of the stated intercept 1.0536, which the generator uses:
# Pretest x Treatment and Treatment | pretested with no posttest lost,
# 0.4957 and 1.1599 (posted 0.4958 and 1.1600), and Treatment | unpretested
# under S1, 0.7314 (posted 0.7315). The posted values are those of the
# exact intercept ln 3 - 0.045 = 1.053612.
true_gaussian <- list(
  null = rep(0, 7),
  nonnull = c(0.4, 0.2, 0.5, 0.3, 0.1, 0.3, 0.2),
  H_none = c(0.3, 0, 0.3, 0.3, 0, 0, 0),
  H_S1 = c(0.3712, 0, 0.3712, 0.3712, 0, 0, 0))
# Block T, nonnull (protocol, the list below the table), in the order of
# contrasts_all: each treatment against the control, and the pretest
# effects of the control, of each treatment, and their mean over the three
# conditions.
true_T_nonnull <- c(ate = 0.4, pxt = 0.2, tpre = 0.5, tun = 0.3, pc = 0.1, pt = 0.3, pm = 0.2333)
true_BC <- list(
  binary = list(
    difference = list(none = c(0.1224, 0.0561, 0.1504, 0.0943, 0.0458, 0.1019, 0.0738),
                      S1 = c(0.1317, 0.0559, 0.1597, 0.1038, 0.0510, 0.1069, 0.0789)),
    ratio = list(none = c(0.3213, 0.0877, 0.3611, 0.2734, 0.1421, 0.2298, 0.1929),
                 S1 = c(0.2937, 0.0749, 0.3280, 0.2531, 0.1323, 0.2072, 0.1751))),
  count = list(
    difference = list(none = c(0.9121, 0.4957, 1.1599, 0.6642, 0.3155, 0.8113, 0.5634),
                      S1 = c(1.0044, 0.5459, 1.2774, 0.7314, 0.3475, 0.8934, 0.6204)),
    ratio = list(none = c(0.2537, 0.1000, 0.3000, 0.2000, 0.1000, 0.2000, 0.1562),
                 S1 = c(0.2537, 0.1000, 0.3000, 0.2000, 0.1000, 0.2000, 0.1562))))

# The true values by numerical integration over the baseline
# (stats::integrate(), relative tolerance 1e-12), weighted under S1 by the
# probability of an observed posttest (protocol, "True values").
integrate_mean <- function(f, post) {
  wt <- if (post == "S1") function(x) 1 - stats::plogis(-1 - 1.5 * x) else function(x) rep(1, length(x))
  # Far in the tails the normal density is 0 in floating point, where a
  # rate can overflow; the product is 0 there.
  integrand <- function(x) {
    dn <- stats::dnorm(x)
    v <- f(x) * wt(x) * dn
    v[dn == 0] <- 0
    v
  }
  num <- stats::integrate(integrand, -Inf, Inf, rel.tol = 1e-12)$value
  den <- stats::integrate(function(x) wt(x) * stats::dnorm(x), -Inf, Inf, rel.tol = 1e-12)$value
  num / den
}
# The seven contrasts, in the order of contrasts_all, from the four group
# means r (t1p1, t0p1, t1p0, t0p0) on the scale g: the ATE and the pretest
# main effect compare averaged means, as marginal_solomon() defines them.
contrasts_of_means <- function(r, g) {
  tr <- (r[["t1p1"]] + r[["t1p0"]]) / 2; co <- (r[["t0p1"]] + r[["t0p0"]]) / 2
  te <- (r[["t1p1"]] + r[["t0p1"]]) / 2; un <- (r[["t1p0"]] + r[["t0p0"]]) / 2
  c(g(tr) - g(co), (g(r[["t1p1"]]) - g(r[["t0p1"]])) - (g(r[["t1p0"]]) - g(r[["t0p0"]])),
    g(r[["t1p1"]]) - g(r[["t0p1"]]), g(r[["t1p0"]]) - g(r[["t0p0"]]),
    g(r[["t0p1"]]) - g(r[["t0p0"]]), g(r[["t1p1"]]) - g(r[["t1p0"]]), g(te) - g(un))
}
computed_truth_BC <- function(outcome, post) {
  eff <- if (outcome == "binary") c(t = 0.5, p = 0.25, tp = 0.25) else c(t = 0.2, p = 0.1, tp = 0.1)
  risk <- function(t, p) integrate_mean(function(x) {
    eta <- eff[["t"]] * t + eff[["p"]] * p + eff[["tp"]] * t * p
    if (outcome == "binary") stats::plogis(binary_intercept + x + eta) else exp(count_intercept + count_slope * x + eta)
  }, post)
  r <- c(t1p1 = risk(1, 1), t0p1 = risk(0, 1), t1p0 = risk(1, 0), t0p0 = risk(0, 0))
  lapply(c(difference = "difference", ratio = "ratio"), function(sc) {
    contrasts_of_means(r, if (sc == "difference") identity else log)
  })
}
# The gaussian true values, derived from the generator's means
# (gaussian_mean()) by the same integration: each group's mean posttest
# among the participants analyzed, and the contrasts between them. The
# term r X has the same mean in every group with no posttest lost and under
# S1, so it cancels and is left out. With k = 3 each treatment has the
# treated arm's effects (block T), so its contrasts with the control are
# those of k = 2, and the pretest main effect weights the control and the
# two treatments equally.
computed_truth_gaussian <- function(effects, post, k = 2L) {
  m <- function(t, p) integrate_mean(function(x) gaussian_mean(effects, t, p, x) + 0 * x, post)
  r <- c(t1p1 = m(1, 1), t0p1 = m(0, 1), t1p0 = m(1, 0), t0p0 = m(0, 0))
  out <- contrasts_of_means(r, identity)
  if (k > 2L) out[7] <- (out[5] + (k - 1) * out[6]) / k
  out
}

# ---- The protocol's stops before any task (protocol, "Preflight") ------------------------------

# A fixed data set without random numbers, 12 per group, with three pretests
# missing in each pretested group, for the checks of the package's
# arguments and defaults.
fixed_data <- function() {
  g <- rep(1:4, each = 12L)
  i <- seq_along(g)
  pretested <- c(1L, 0L, 1L, 0L)[g]
  treat <- c(0L, 0L, 1L, 1L)[g]
  x <- sin(1.7 * i)
  y <- 0.6 * x + cos(2.3 * i) + 0.3 * treat
  data.frame(y_post = y, treat = treat, pretested = pretested,
             y_pre = ifelse(pretested == 1 & i %% 4 != 0, x, NA), yb = as.integer(y > 0.1),
             yc = as.integer(floor(2 + 1.5 * (y - min(y)))))
}

preflight_missing_pretest <- function() {
  # The kind and state of the random-number generator are restored at the
  # end: the bootstrap call below draws from the current state (no seed is
  # set), and in smoke mode the preflight runs in the process of the tasks.
  kind <- RNGkind()
  had_seed <- exists(".Random.seed", envir = globalenv(), inherits = FALSE)
  old_seed <- if (had_seed) get(".Random.seed", envir = globalenv())
  on.exit({
    do.call(RNGkind, as.list(kind))
    if (had_seed) assign(".Random.seed", old_seed, envir = globalenv())
    else if (exists(".Random.seed", envir = globalenv(), inherits = FALSE)) rm(".Random.seed", envir = globalenv())
  })
  d <- fixed_data()
  fm <- formals(fit_solomon_glm)
  values <- if (!is.null(fm$missing_pretest)) eval(fm$missing_pretest) else character()
  rows <- list()
  add <- function(check, passed, detail) {
    rows[[length(rows) + 1L]] <<- data.frame(check = check, passed = isTRUE(passed), detail = detail,
                                             stringsAsFactors = FALSE)
  }
  add("fit_solomon_glm() has missing_pretest with the values \"drop\" and \"indicator\"",
      all(c("drop", "indicator") %in% values), paste0("values: ", paste(values, collapse = ", ")))
  f <- suppressWarnings(fit_solomon_glm(d$y_post, d$treat, d$pretested, d$y_pre, missing_pretest = "indicator"))
  add("fit_solomon_glm()'s defaults are HC3 and pretest_center = \"analyzed\"",
      identical(f$robust, "HC3") && identical(f$pretest_center, "analyzed"),
      paste0("robust ", f$robust, ", pretest_center ", f$pretest_center, " (a fit without either argument)"))
  add("missing_pretest = \"indicator\" keeps the participants without a pretest",
      identical(f$missing_pretest, "indicator") && "pre_missing" %in% f$coefficients$term,
      paste0("kept ", sum(f$n_missing_pretest)))
  fb <- suppressWarnings(fit_solomon_glm(d$yb, d$treat, d$pretested, d$y_pre, family = stats::binomial(),
                                         missing_pretest = "indicator"))
  mb <- suppressWarnings(marginal_solomon(fb))
  add("marginal_solomon()'s default for binary fits is the bootstrap with 999 resamples",
      identical(mb$method, "bootstrap") && identical(as.integer(mb$R), boot_R),
      paste0("method ", mb$method, ", R ", mb$R))
  fc <- suppressWarnings(fit_solomon_glm(d$yc, d$treat, d$pretested, d$y_pre, family = stats::poisson(),
                                         missing_pretest = "indicator"))
  mc <- suppressWarnings(marginal_solomon(fc))
  add("marginal_solomon()'s default for counts is the delta method", identical(mc$method, "delta"),
      paste0("method ", mc$method))
  cm <- suppressWarnings(check_solomon_missing(d$y_post, d$treat, d$pretested, d$y_pre))
  a <- cm$missing_pretest_arm_check
  add("check_solomon_missing() reports item 7d (the arm check)",
      is.data.frame(a) && all(c("statistic", "p.value", "g", "fisher_p") %in% names(a)),
      if (is.data.frame(a)) paste(names(a), collapse = " ") else "no missing_pretest_arm_check")
  # The true values of blocks B and C, computed again.
  for (outcome in c("binary", "count")) {
    for (post in c("none", "S1")) {
      got <- computed_truth_BC(outcome, post)
      for (sc in c("difference", "ratio")) {
        tab <- true_BC[[outcome]][[sc]][[post]]
        dev <- max(abs(got[[sc]] - tab))
        add(paste0("true values, ", outcome, ", ", sc, ", posttest loss ", post, ", within 1e-4 of the table"),
            dev <= 1e-4, paste0("largest difference ", format(dev, digits = 3)))
      }
    }
  }
  # The gaussian values that depend on the integral: the mean baseline of
  # the participants analyzed under S1 (0.3559), and the H value 0.3712.
  mb1 <- integrate_mean(function(x) x, "S1")
  add("true values, gaussian H with S1 (0.3 + 0.2 x 0.3559 = 0.3712), within 1e-4 of the table",
      abs(0.3 + 0.2 * mb1 - true_gaussian$H_S1[1]) <= 1e-4 && abs(mb1 - 0.3559) <= 1e-4,
      paste0("mean baseline analyzed ", format(mb1, digits = 6), "; ATE ", format(0.3 + 0.2 * mb1, digits = 6)))
  # Every gaussian table, derived from the generator's means
  # (computed_truth_gaussian()); the null and nonnull values are the same
  # with and without posttest loss (S1), as the table says.
  dev_g <- c()
  for (eff in c("null", "nonnull", "H")) {
    for (post in c("none", "S1")) {
      tab <- switch(eff, null = true_gaussian$null, nonnull = true_gaussian$nonnull,
                    H = if (post == "S1") true_gaussian$H_S1 else true_gaussian$H_none)
      dev_g[paste(eff, post)] <- max(abs(computed_truth_gaussian(eff, post) - tab))
    }
  }
  add("true values, gaussian blocks (null, nonnull, and H; none and S1), derived from the generator's means, within 1e-4 of the table",
      all(dev_g <= 1e-4), paste0("largest difference ", paste(names(dev_g), format(dev_g, digits = 3), collapse = "; ")))
  dev_t <- vapply(c("none", "S1"), function(post) {
    max(abs(computed_truth_gaussian("nonnull", post, k = 3L) - unname(true_T_nonnull)))
  }, 0)
  add("true values, block T, nonnull (none and S1), derived from the generator's means, within 1e-4 of the list",
      all(dev_t <= 1e-4), paste0("largest difference ", paste(names(dev_t), format(dev_t, digits = 3), collapse = "; ")))
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ---- The timing gate (protocol, "The timing gate") ---------------------------------------------

# 100 replications of every scenario in tasks of 25 from base seed 1421011,
# times averaged by block and n over the tasks that start at least 5 minutes
# after the first task of their job, the projection over the 472 scenarios
# with the agreement checks' time added once and divided by 64 (16 jobs of 4
# workers), and R the largest of 5,000, 4,000, and 3,000 whose projection
# times 1.3 is at most 12 hours. There is no fallback: if even 3,000 does
# not fit, the decision is "stop", and an amendment proposes a smaller
# design. The gate's task 1 of each scenario carries the agreement checks,
# and the projection adds their time once, as the protocol says. Checks 1
# to 6 are made on the first 20 replications in the gate and in the run
# (see study_task_size), so their time is the run's. Check 7's first part
# (one glm() fit) on the run's qualifying replications 26 to 500 of block B
# is not in the gate: seconds in all.
gate_constants <- list(
  reps = 100L, task_size = 25L, ladder = c(5000L, 4000L, 3000L), divisor = 64, cap_hours = 12,
  allowance = 1.3, warmup_minutes = 5, group = function(sc) paste("block", sc$block, "n", sc$n))

# ---- The study --------------------------------------------------------------------------------

# [Reading] The relative cost of a task, which only balances the jobs and
# sizes them from the gate's seconds per unit of cost (it changes no
# result): replications times the seconds per replication, by block and n,
# that a code-testing run on the laptop measured (November 21, 2026; 8
# workers, with other work on the machine, so the units are relative). The
# protocol's compute table ("Compute") timed O1's call as a stand-in for
# O5 and did not time this script's own fits or marginal_solomon()'s delta
# method for all four methods; the gate measures the runners.
seconds_per_rep <- function(s) {
  big <- s$n == 200L
  switch(s$block, G = , R = , D = if (big) 0.74 else 0.61, S = 0.81, T = if (big) 1.02 else 0.87,
         B = if (big) 23.4 else 12.1, C = if (big) 1.47 else 1.12)
}
cost_missing_pretest <- function(s, reps) reps * seconds_per_rep(s)

# [Reading] The cost, in the units of cost_missing_pretest(), of the
# agreement checks that task 1 of a scenario carries: the refit of check 4
# and the comparisons of check 3, check 1 (this script's own fits), and
# checks 2 and 6 on the first 20 replications, and check 5
# (check_solomon_missing()) on the first 3. From the same code-testing run,
# the checks took about 0.35 to 0.75 seconds per replication that carried
# checks 1 to 6 (0.25 to 0.4 of it for checks 3 and 4 alone, by the block's
# size). Check 7 (a glm() fit on block B's qualifying replications of task
# 1) is not priced: seconds in all. The gate and the run make the same
# checks 1 to 6, so the price is that of both. It changes only how the jobs
# are balanced and the gate's agreement_seconds_per_cost, which is
# reported, not the seconds per unit of cost that size a run's jobs (the
# contract takes them from replication time alone), and no result.
agreement_cost_missing_pretest <- function(s) {
  per34 <- switch(s$block, B = 0.4, C = 0.35, T = 0.35, 0.25)
  per1 <- switch(s$block, B = 0.6, C = 0.3, T = 0.3, 0.2)
  check1_reps * (per34 + per1) + check5_reps * 0.5
}

source(file.path(mp_dir, "missing-pretest-summarize.R"))

study <- list(
  key = "missing-pretest", issue = 142L, protocol = TRUE,
  seeds = c(study = 1421001L, gate = 1421011L, test = 1421021L),
  scenarios = scenarios,
  task_size = study_task_size,
  reps_allowed = c(3000L, 4000L, 5000L),
  gate = gate_constants,
  rows_per_rep = function(s) nrow(layout_of(s)),
  cost = cost_missing_pretest,
  agreement_cost = agreement_cost_missing_pretest,
  replicate = replicate_missing_pretest,
  preflight = preflight_missing_pretest,
  summarize = summarize_missing_pretest,
  smoke_scenarios = smoke_scenarios,
  # missing-pretest-summarize.R is sourced above; its SHA-256 is part of the
  # plan and of every task's envelope.
  files = file.path(mp_dir, "missing-pretest-summarize.R"))

sim_main(study)
