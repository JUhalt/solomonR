# Simulation study for issue #143: Pretest x Treatment when treatment
# changes who drops out.
#
# Protocol (ADEMP; Morris et al., 2019), posted on issue #143 before any run:
# "Simulation protocol: Pretest x Treatment when treatment changes who drops
# out (ADEMP)". The decision record, also on issue #143, sets out the method
# (its sections 3 to 5). Where this script and the protocol differ, the
# protocol wins; the readings that the scripts had to make are listed in the
# study's pull request, and most are marked "[Reading]" where they are made.
#
# Run it through the simulation harness (tools/sim; issue #117), from the
# root of a checkout of the pinned commit, for example a code-testing run:
#
#   Rscript tools/sim/run-local.R --study attrition --purpose test --reps 2 --out <empty folder>
#
# or on GitHub Actions with the workflow simulation-run (study "attrition");
# see tools/sim/README.md. The harness writes the plan (one task per scenario
# and block of 250 replications, with its L'Ecuyer-CMRG substream), runs the
# preflight check of the targets before any task (study$preflight), runs the
# tasks, checks and merges them, and only then calls the summary in
# attrition-summarize.R. A code-testing run or the timing gate writes
# agreement.csv and run-information.csv only, and reports no performance
# measure, no decision, and no count of failures (protocol, "Timing gate",
# and "Order" under "Platform").
#
# Smoke mode (issue #140): with SOLOMONR_SMOKE_DIR set, the contract plans,
# runs, and summarizes the scenarios in `smoke_scenarios` in that folder, in
# this process, with SOLOMONR_SMOKE_REPS replications (default 2), the
# code-testing base seed, the preflight, and every agreement check; it stops
# if an agreement check fails. tools/check-validation-scripts.R runs it.
#
# ADEMP in brief (the protocol has the details):
# - Aims: whether the biases that the decision record derives for the
#   adjusted and the unadjusted Pretest x Treatment, and for the other
#   contrasts, are those the package's estimates have when treatment changes
#   who drops out; the tests' level where the estimate is unbiased; and the
#   coverage of two intervals for the bias I = -b (s_T - s_C), which decides
#   what the print gives (rule D6).
# - Data: 50 scenarios in parts A (one treatment, 1 to 30), B (two
#   treatments, 31 to 38), C (two posttest occasions, 39 to 42), and D (a
#   binary outcome, 43 to 50), under the loss mechanisms M0 to M7, T2a, and
#   T2b.
# - Estimands: the contrasts of fit$effects and the population value of I.
#   Each judged estimator has a target, its true value plus the bias that
#   the decision record predicts, computed here by numerical integration.
# - Methods: MA, the fit adjusted for the pretest, and MU, the fit without
#   it, of fit_solomon_glm(), fit_solomon_mmrm(), or fit_solomon_glm() with
#   marginal_solomon(); I and its two intervals (I-fixed and I-delta) by this
#   script's own code.
# - Performance: departure from the target, bias, level, coverage of I,
#   empirical and model standard errors, and power, with Monte Carlo
#   standard errors; rules D1 to D8 (attrition-summarize.R).
#
# References (APA 7):
# L'Ecuyer, P., Simard, R., Chen, E. J., & Kelton, W. D. (2002). An
#   object-oriented random-number package with many long streams and
#   substreams. Operations Research, 50(6), 1073-1075.
#   https://doi.org/10.1287/opre.50.6.1073.358
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086
# Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation. The
#   American Statistician, 56(1), 29-38.
#   https://doi.org/10.1198/000313002753631330
# What Works Clearinghouse. (2022). What Works Clearinghouse procedures and
#   standards handbook, version 5.0 (WWC 2022008REV). U.S. Department of
#   Education, Institute of Education Sciences, National Center for
#   Education Evaluation and Regional Assistance.
#   https://ies.ed.gov/ncee/wwc/Handbooks

source(file.path("tools", "sim", "contract.R"))

at_dir <- file.path("vignettes", "articles", "attrition-validation")

# ---- Constants of the protocol -------------------------------------------------------

contrasts_all <- c("ATE (avg over pretest)", "Pretest x Treatment", "Treatment | pretested",
                   "Treatment | unpretested", "Pretest effect | control", "Pretest effect | treated",
                   "Pretest main effect")
contrasts_treat <- contrasts_all[1:4]
contrasts_pretest <- contrasts_all[5:7]
contrast_pxt <- contrasts_all[2]
contrast_change <- "Change in Pretest x Treatment"
bias_label <- "Bias I"
intervals_I <- c("I-fixed", "I-delta")

# Loss "at random, at the same rate": E[logistic(-1 - 1.5 Z)] for a standard
# normal Z, by integration (protocol, "Parameter values").
q0 <- 0.329261
# The effects (delta, s, pi) of E0 and E1 (protocol, "Parameter values").
effects_list <- list(E0 = c(delta = 0, sens = 0, pre = 0), E1 = c(delta = 0.3, sens = 0.3, pre = 0))
# Part C (protocol, "Part C: two posttest occasions"): the second occasion's
# slope is 0.8 rho, and phi the share of the first residual in the second.
rho2_factor <- 0.8
phi <- 0.5
# Part D (protocol, "Part D: a binary outcome"): the threshold.
binary_threshold <- stats::qnorm(0.7)
# The two-sided 95% normal quantile of both intervals for I (protocol,
# "Two intervals for I", 1.959964).
z_95 <- stats::qnorm(0.975)
check3_reps <- 20L             # agreement check 3: the first 20 replications
check4_rep <- 1L               # agreement check 4: the first replication
study_task_size <- 250L        # the task size of the study run

# ---- Scenarios -----------------------------------------------------------------------

# The scenario table (protocol, "Scenarios"), in the posted order, which
# fixes the scenarios' streams.
build_scenarios <- function() {
  cells <- data.frame(n = c(50L, 50L, 200L, 200L), rho = c(0.5, 0.8, 0.5, 0.8))
  part <- function(part, mech, cells, effects = "E0", k = 1L) {
    data.frame(part = part, mech = mech, n = cells$n, rho = cells$rho, effects = effects, k = k,
               stringsAsFactors = FALSE)
  }
  sc <- rbind(
    do.call(rbind, lapply(c("M0", "M1", "M2", "M3", "M4", "M5"), function(m) part("A", m, cells))),
    part("A", "M6", cells[cells$rho == 0.5, ]),
    part("A", "M7", cells),
    part("B", "T2a", cells, k = 2L),
    part("B", "T2b", cells, k = 2L),
    part("C", "M2", cells),
    part("D", "M2", cells[rep(1:4, each = 2L), ], effects = rep(c("E0", "E1"), 4L)))
  rownames(sc) <- NULL
  data.frame(scenario = seq_len(nrow(sc)), sc, stringsAsFactors = FALSE)
}
scenarios <- build_scenarios()
part_counts <- c(A = 30L, B = 8L, C = 4L, D = 8L)
if (nrow(scenarios) != 50L ||
    !identical(as.integer(table(factor(scenarios$part, names(part_counts)))), unname(part_counts))) {
  stop("The scenario table does not have the protocol's 50 scenarios in its four parts.", call. = FALSE)
}

# [Reading] The smoke scenarios: at n = 50, one of each part, and in part A
# the mechanisms whose data or targets are made in a way of their own: M3
# (selection in both arms), M5 (selection in the pretested arm alone), M6
# (loss by the latent attribute), and M7 (loss by the posttest).
pick <- function(...) {
  a <- list(...)
  keep <- Reduce(`&`, Map(function(v, x) scenarios[[v]] == x, names(a), a))
  if (sum(keep) != 1L) stop("No unique smoke scenario.", call. = FALSE)
  scenarios$scenario[keep]
}
smoke_scenarios <- c(
  pick(part = "A", mech = "M3", n = 50L, rho = 0.5), pick(part = "A", mech = "M5", n = 50L, rho = 0.8),
  pick(part = "A", mech = "M6", n = 50L), pick(part = "A", mech = "M7", n = 50L, rho = 0.8),
  pick(part = "B", mech = "T2b", n = 50L, rho = 0.5), pick(part = "C", n = 50L, rho = 0.8),
  pick(part = "D", n = 50L, rho = 0.5, effects = "E1"))

# ---- Data ----------------------------------------------------------------------------

lg <- function(x) 1 / (1 + exp(-x))

# The posttest mean of each participant's group, apart from the baseline
# (protocol, "The design"): delta T + s T P + pi P.
group_mean <- function(eff, treated, pretested) {
  eff[["delta"]] * treated + eff[["sens"]] * treated * pretested + eff[["pre"]] * pretested
}

# One data set, one row per participant, drawn in the protocol's order: A,
# u, e, and l for everyone, then, in part C, e2 and l2. `n`: participants
# per group; `rho`: the pretest-posttest correlation; `mech`: the loss
# mechanism; `k`: the number of treatments; `eff`: (delta, sens, pre);
# `part`: "A", "B", "C", or "D". The rows are in the order of the
# protocol's expand.grid() call: the participant varies fastest, then the
# condition (treatments first), then the pretest condition (pretested
# first). `y_post` is the first posttest with NA where it is lost, `y2_post`
# (part C) the second, and `yb` (part D) the binary outcome.
make_data <- function(n, rho, mech, k = 1L, eff = effects_list$E0, part = "A") {
  conds <- if (k == 1L) c("T", "C") else c("T1", "T2", "C")
  cond <- rep(rep(conds, each = n), 2L)
  P <- rep(c(1L, 0L), each = n * length(conds))
  N <- length(cond)
  tr <- cond != "C"
  A <- stats::rnorm(N)
  u <- stats::rnorm(N)
  e <- stats::rnorm(N)
  l <- stats::runif(N)
  if (mech == "M6") {
    x <- sqrt(0.5) * A + sqrt(0.5) * u
    y0 <- (rho / sqrt(0.5)) * A + sqrt(1 - 2 * rho^2) * e
  } else {
    x <- A
    y0 <- rho * A + sqrt(1 - rho^2) * e
  }
  mu <- group_mean(eff, tr, P)
  p_loss <- switch(mech,
    M0 = rep(q0, N),
    M1 = lg(-1 - 1.5 * A),
    M2 = ifelse(tr, q0, lg(-1 - 1.5 * A)),
    M3 = ifelse(tr, lg(-1 + 1.5 * A), lg(-1 - 1.5 * A)),
    M4 = ifelse(tr, 0.45, lg(-1 - 1.5 * A)),
    M5 = ifelse(!tr & P == 1L, lg(-1 - 1.5 * A), q0),
    M6 = ifelse(tr, q0, lg(-1 - 1.5 * A)),
    M7 = ifelse(tr, q0, lg(-1 - 1.5 * (mu + y0))),
    T2a = ifelse(tr, q0, lg(-1 - 1.5 * A)),
    T2b = ifelse(cond == "T2", q0, lg(-1 - 1.5 * A)))
  lost <- l < p_loss
  d <- data.frame(id = seq_len(N), cond = cond, pretested = P,
                  treat = if (k == 1L) as.integer(tr) else cond,
                  y_pre = ifelse(P == 1L, x, NA), y_post = ifelse(lost, NA, mu + y0),
                  stringsAsFactors = FALSE)
  if (part == "C") {
    rho2 <- rho2_factor * rho
    e2 <- stats::rnorm(N)
    l2 <- stats::runif(N)
    y02 <- rho2 * A + sqrt(1 - rho2^2) * (phi * e + sqrt(1 - phi^2) * e2)
    lost2 <- lost | l2 < lg(-1.5 - y0)
    d$y2_post <- ifelse(lost2, NA, mu + y02)
  }
  if (part == "D") d$yb <- ifelse(lost, NA, as.integer(mu + y0 > binary_threshold))
  d
}
scenario_data <- function(s) {
  make_data(s$n, s$rho, s$mech, k = s$k, eff = effects_list[[s$effects]], part = s$part)
}

# Part C's data with one row for each participant and occasion, those
# without a posttest included (protocol, "The data keep a row for every
# randomized participant").
to_long <- function(d) {
  one <- function(occasion, y) {
    data.frame(id = d$id, occasion = occasion, treat = d$treat, pretested = d$pretested, y_pre = d$y_pre,
               y_post = y)
  }
  rbind(one(1L, d$y_post), one(2L, d$y2_post))
}

# ---- The rows a replication stores -----------------------------------------------------

# The arms (conditions), the control first, as the package labels them, with
# the value of `cond` each has in the data; the comparisons, each treatment
# against the control; and the posttest occasions.
arm_labels <- function(s) if (s$k == 1L) c("control", "treatment") else c("C", "T1", "T2")
arm_conds <- function(s) if (s$k == 1L) c("C", "T") else c("C", "T1", "T2")
comparison_labels <- function(s) if (s$k == 1L) "" else c("T1 vs C", "T2 vs C")
occasion_labels <- function(s) if (s$part == "C") c("1", "2") else ""

# The keys of the contrasts that a fit's effects table holds: the occasion
# (part C), the comparison or, for a pretest effect, the condition (part B),
# and the contrast.
effect_keys <- function(s) {
  if (s$part == "B") {
    treat <- expand.grid(comparison = comparison_labels(s), contrast = contrasts_treat, stringsAsFactors = FALSE)
    keys <- rbind(treat[c("comparison", "contrast")],
                  data.frame(comparison = c("C", "T1", "T2", "All conditions"),
                             contrast = contrasts_pretest[c(1L, 2L, 2L, 3L)], stringsAsFactors = FALSE))
    return(data.frame(occasion = "", keys, stringsAsFactors = FALSE))
  }
  if (s$part == "C") {
    keys <- expand.grid(contrast = contrasts_all, occasion = occasion_labels(s), stringsAsFactors = FALSE)
    return(data.frame(occasion = c(keys$occasion, "2 vs 1"), comparison = "",
                      contrast = c(keys$contrast, contrast_change), stringsAsFactors = FALSE))
  }
  data.frame(occasion = "", comparison = "", contrast = contrasts_all, stringsAsFactors = FALSE)
}

# The effect rows of a method: `center` is, for a pretest effect, "analyzed"
# (MA's default center) or "observed" (MA's other center, reported and not
# judged), or "raw" (MU, which has no pretest to center); and empty for a
# treatment contrast.
effect_layout <- function(s) {
  keys <- effect_keys(s)
  pre <- keys$contrast %in% contrasts_pretest
  part <- function(method, center, k) {
    data.frame(method = method, type = "effect", interval = "", center = center, k, stringsAsFactors = FALSE)
  }
  rbind(part("MA", ifelse(pre, "analyzed", ""), keys), part("MA", "observed", keys[pre, , drop = FALSE]),
        part("MU", ifelse(pre, "raw", ""), keys))
}

# The rows of I-hat (parts A to C): the same estimate with each of its two
# standard errors and intervals, by occasion and comparison.
bias_layout <- function(s) {
  if (s$part == "D") return(NULL)
  g <- expand.grid(interval = intervals_I, comparison = comparison_labels(s), occasion = occasion_labels(s),
                   stringsAsFactors = FALSE)
  data.frame(method = "MA", type = "bias", interval = g$interval, center = "", occasion = g$occasion,
             comparison = g$comparison, contrast = bias_label, stringsAsFactors = FALSE)
}

# The warning classes counted in the replication's rows, by method
# (protocol, "Failures and warnings": warnings are muffled, then counted by
# class). A warning of any other class is not muffled here: the harness's
# contract then records its class and message (tools/sim/contract.R).
warning_classes <- function(s) {
  common <- c("simpleWarning", "solomonR_hc3_leverage_warning")
  switch(s$part, A = common, B = c(common, "solomonR_small_df_warning", "solomonR_singular_test_warning"),
         C = c("simpleWarning", "solomonR_mmrm_fallback_warning"),
         D = c(common, "solomonR_noncollapsible_warning", "solomonR_link_scale_warning",
               "solomonR_sparse_cell_warning"))
}

# The replication's own quantities (protocol, "Stored per replication"),
# with the name in `contrast` and, where it has one, the arm, comparison,
# group, or warning class in `comparison`: the slope b with sqrt(V_b) as its
# standard error; the mean pretest of each pretested arm's completers and of
# all its participants; each shift with its standard error; I-hat in SD
# units; the completers' pretest g; the p-values of Fisher's test of loss by
# arm and of the Wald test of equal shifts; and the completers of each
# group. With two treatments the package simulates the p-value of the first
# test (10,000 tables, a seed of its own, and the session's random-number
# state restored).
group_labels <- function(s) {
  as.vector(outer(c("pretested", "unpretested"), arm_labels(s), function(p, a) paste(a, p)))
}
data_layout <- function(s) {
  one <- function(contrast, comparison = "", occasion = "", method = "data") {
    data.frame(method = method, type = "data", interval = "", center = "", occasion = occasion,
               comparison = comparison, contrast = contrast, stringsAsFactors = FALSE)
  }
  arms <- arm_labels(s)
  by_occasion <- if (s$part != "D") {
    expand.grid(comparison = comparison_labels(s), occasion = occasion_labels(s), stringsAsFactors = FALSE)
  }
  rows <- list(one("slope", occasion = occasion_labels(s)), one("mean_analyzed", arms), one("mean_all", arms),
               one("shift", arms), if (!is.null(by_occasion)) one("bias_sd", by_occasion$comparison, by_occasion$occasion),
               one("g", comparison_labels(s)), one("loss_test_p"), one("equal_shifts_p"),
               one("analyzed", group_labels(s)),
               one("warnings", warning_classes(s), method = "MA"), one("warnings", warning_classes(s), method = "MU"))
  do.call(rbind, rows)
}

layouts <- lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, , drop = FALSE]
  out <- rbind(effect_layout(s), bias_layout(s), data_layout(s))
  rownames(out) <- NULL
  out
})
row_key <- function(x) {
  paste(x$method, x$type, x$interval, x$center, x$occasion, x$comparison, x$contrast, sep = "\r")
}
layout_keys <- lapply(layouts, row_key)

# The status of a row, stored as a whole number: 1 "ok"; 2 "undefined", an
# estimate, standard error, or degrees of freedom (where the quantity has
# them) that is not finite, or a standard error that is not positive; 3
# "error", a fit or call that stopped; 4 "not_converged", a mixed model with
# no converged covariance structure; 5 "missing", a replication's own
# quantity that is NA. Codes 2 to 4 are failed fits (protocol, "Failures and
# warnings").
status_codes <- c(ok = 1L, undefined = 2L, error = 3L, not_converged = 4L, missing = 5L)

# ---- Calls of the package --------------------------------------------------------------

# Evaluates `expr` with its warnings of the known classes muffled and
# counted (protocol, "Failures and warnings"); an error is returned as the
# condition, so that a fit that stops is a failed method, not a fault of the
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

# The methods (protocol, "The methods", "Part C", and "Part D"), called as
# the protocol writes them, every other argument at its default. `d` is the
# data of scenario_data(). In part D the result holds the fit and
# marginal_solomon()'s result; a failure of either is the method's.
pkg_fits <- list(
  A = list(
    MA = function(d) fit_solomon_glm(y_post, treat, pretested, y_pre, data = d),
    MU = function(d) fit_solomon_glm(y_post, treat, pretested, data = d)),
  B = list(
    MA = function(d) fit_solomon_glm(y_post, treat, pretested, y_pre, control = "C", data = d),
    MU = function(d) fit_solomon_glm(y_post, treat, pretested, control = "C", data = d)),
  C = list(
    MA = function(d) {
      long <- to_long(d)
      fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
    },
    MU = function(d) {
      long <- to_long(d)
      fit_solomon_mmrm(y_post, treat, pretested, id, occasion, data = long)
    }),
  D = list(
    MA = function(d) {
      fit <- fit_solomon_glm(yb, treat, pretested, y_pre, family = binomial(), data = d)
      list(fit = fit, marginal = marginal_solomon(fit, scale = "difference", method = "delta"))
    },
    MU = function(d) {
      fit <- fit_solomon_glm(yb, treat, pretested, family = binomial(), data = d)
      list(fit = fit, marginal = marginal_solomon(fit, scale = "difference", method = "delta"))
    }))
fit_method <- function(d, s, method) counted(pkg_fits[[s$part]][[method]](d))

# Loads mmrm's namespace, and returns the warnings of loading it. The
# package TMB, which mmrm uses, warns when it is loaded if it was built with
# another version of Matrix. That warning would come in the first
# replication of part C in each R process and be stored there as a warning
# of MA, so that a task would differ from the same task run again in
# another process (the merge's replay). So part C loads mmrm before its
# first fit, and the preflight, which reports what loading it said, loads it
# before anything else.
load_mmrm <- function() {
  said <- character()
  if (!isNamespaceLoaded("mmrm")) {
    withCallingHandlers(loadNamespace("mmrm"), warning = function(w) {
      said <<- c(said, conditionMessage(w))
      invokeRestart("muffleWarning")
    })
  }
  said
}
# The object whose tables hold a method's contrasts, and the fit itself.
result_of <- function(x, s) if (s$part == "D") x$marginal else x
model_of <- function(x, s) if (s$part == "D") x$fit else x

# ---- Values and statuses ---------------------------------------------------------------

value_columns <- c("estimate", "std_error", "df", "p_value", "conf_low", "conf_high")
value_frame <- function(keys, status, estimate = NA, std_error = NA, df = NA, p_value = NA, conf_low = NA,
                        conf_high = NA) {
  data.frame(key = keys, status = status, estimate = as.numeric(estimate), std_error = as.numeric(std_error),
             df = as.numeric(df), p_value = as.numeric(p_value), conf_low = as.numeric(conf_low),
             conf_high = as.numeric(conf_high), stringsAsFactors = FALSE)
}

# The status of a value (protocol, "Failures and warnings"). `has_df` says
# whether the quantity has degrees of freedom: the contrasts of the gaussian
# fits and of the mixed model do; those of marginal_solomon(), referred to
# the normal distribution (df = Inf), and I-hat do not.
status_of <- function(estimate, std_error, df, has_df) {
  ok <- is.finite(estimate) & is.finite(std_error) & std_error > 0
  if (has_df) ok <- ok & is.finite(df)
  ifelse(ok %in% TRUE, "ok", "undefined")
}

# The effect rows of a method's result: fit$effects (or
# marginal_solomon()$effects) and, for MA, the pretest effects at the
# observed center.
effect_values <- function(x, method, s) {
  lay <- effect_rows[[s$scenario]]
  lay <- lay[lay$method == method, , drop = FALSE]
  if (failed(x)) return(value_frame(lay$key, failure_status(x)))
  r <- result_of(x, s)
  table_values <- function(e, want) {
    col <- function(name) if (name %in% names(e)) as.character(e[[name]]) else rep("", nrow(e))
    i <- match(paste(want$occasion, want$comparison, want$contrast, sep = "\r"),
               paste(col("occasion"), col("comparison"), e$contrast, sep = "\r"))
    if (anyNA(i)) stop("The result lacks a contrast of the protocol.", call. = FALSE)
    value_frame(want$key, status_of(e$estimate[i], e$std.error[i], e$df[i], has_df = s$part != "D"),
                e$estimate[i], e$std.error[i], e$df[i], e$p.value[i], e$conf.low[i], e$conf.high[i])
  }
  observed <- lay$center == "observed"
  out <- table_values(r$effects, lay[!observed, , drop = FALSE])
  if (any(observed)) {
    p <- r$pretest_sensitivity$effects
    out <- rbind(out, table_values(p[p$center == "observed", , drop = FALSE], lay[observed, , drop = FALSE]))
  }
  out
}

# ---- The study's own decomposition -------------------------------------------------------

# The decomposition of the gap, the shifts, and I (protocol, "The
# decomposition and I", "Two intervals for I", and "Part C"), computed from
# MA, MU, and the data, without the new element `sensitization_check`:
# - `arms`: for each pretested arm, the mean pretest of all its participants
#   and of its completers, the shift, their difference, and the shift's
#   standard error from its influence function (Stefanski & Boos, 2002),
#   R_i (x_i - mean of the completers) N / n - (x_i - mean of all), the
#   formula of the package's .missing_pretest_scores(). A completer has a
#   posttest; in part C, at least one;
# - `slopes`: for each occasion, MA's pretest slope b and its variance V_b
#   under MA's covariance (HC3 in parts A, B, and D; the mixed model's in
#   part C), and the pooled within-group SD of the posttests observed there;
# - `cmp`: for each comparison, the completers' pretest difference, its
#   randomization part (the difference of the means of every pretest), its
#   selection part s_k - s_C with its standard error, and Hedges' g (What
#   Works Clearinghouse, 2022) of the completers' pretests;
# - `bias` (parts A to C): for each occasion and comparison, the gap, I-hat =
#   -b (s_k - s_C), the standard errors and intervals of I-fixed (b
#   treated as fixed) and I-delta (b's variance added), and I-hat in
#   posttest SDs.
own_decomposition <- function(d, s, MA, MU) {
  arms <- arm_labels(s)
  conds <- arm_conds(s)
  comps <- comparison_labels(s)
  posttests <- switch(s$part, C = list(d$y_post, d$y2_post), D = list(d$yb), list(d$y_post))
  completer <- Reduce(`|`, lapply(posttests, function(y) !is.na(y)))
  arm_rows <- lapply(seq_along(arms), function(j) {
    i <- d$pretested == 1L & d$cond == conds[j]
    x <- d$y_pre[i]
    r <- completer[i]
    n <- length(x)
    m <- sum(r)
    mean_all <- mean(x)
    mean_with <- if (m) mean(x[r]) else NA_real_
    influence <- r * (x - mean_with) * n / m - (x - mean_all)
    list(mean_all = mean_all, mean_analyzed = mean_with, shift = mean_with - mean_all,
         shift_se = if (m && n > 1L) sqrt(sum(influence^2) / (n * (n - 1))) else NA_real_, n = m,
         sd = if (m > 1L) stats::sd(x[r]) else NA_real_)
  })
  arm <- function(name) vapply(arm_rows, `[[`, 0, name)
  out <- list(arms = data.frame(arm = arms, mean_all = arm("mean_all"), mean_analyzed = arm("mean_analyzed"),
                                shift = arm("shift"), shift_se = arm("shift_se"), stringsAsFactors = FALSE))
  # The slopes.
  occasions <- occasion_labels(s)
  b <- v_b <- rep(NA_real_, length(occasions))
  if (!failed(MA)) {
    if (s$part == "C") {
      beta <- mmrm::component(MA$model, "beta_est")
      v <- stats::vcov(MA$model)
      at <- match(paste0("occ", occasions, ":pre_obs"), names(beta))
      b <- unname(beta[at])
      v_b <- unname(diag(v)[at])
    } else {
      cf <- model_of(MA, s)$coefficients
      at <- match("pre_obs", cf$term)
      b <- cf$estimate[at]
      v_b <- cf$std.error[at]^2
    }
  }
  cell <- paste(d$cond, d$pretested)
  sd_posttest <- vapply(posttests, function(y) {
    i <- !is.na(y)
    parts <- split(y[i], cell[i])
    sqrt(sum(vapply(parts, function(v) sum((v - mean(v))^2), 0)) / (sum(i) - length(parts)))
  }, 0)
  out$slopes <- data.frame(occasion = occasions, slope = b, variance = v_b, sd_posttest = sd_posttest,
                           stringsAsFactors = FALSE)
  # The comparisons with the control, the first arm.
  k <- seq_along(comps) + 1L
  a <- out$arms
  sd <- arm("sd")
  n <- arm("n")
  pooled_df <- n[k] + n[1L] - 2
  pooled <- sqrt(((n[k] - 1) * sd[k]^2 + (n[1L] - 1) * sd[1L]^2) / pooled_df)
  out$cmp <- data.frame(
    comparison = comps, difference = a$mean_analyzed[k] - a$mean_analyzed[1L],
    randomization = a$mean_all[k] - a$mean_all[1L], selection = a$shift[k] - a$shift[1L],
    selection_se = sqrt(a$shift_se[k]^2 + a$shift_se[1L]^2),
    g = (1 - 3 / (4 * pooled_df - 1)) * (a$mean_analyzed[k] - a$mean_analyzed[1L]) / pooled, stringsAsFactors = FALSE)
  if (s$part == "D") return(out)
  pxt <- function(x, occasion, comparison) {
    if (failed(x)) return(NA_real_)
    e <- x$effects
    i <- e$contrast == contrast_pxt
    if (nzchar(occasion)) i <- i & as.character(e$occasion) == occasion
    if (nzchar(comparison)) i <- i & e$comparison == comparison
    e$estimate[i]
  }
  out$bias <- do.call(rbind, lapply(seq_along(occasions), function(t) {
    do.call(rbind, lapply(seq_along(comps), function(j) {
      sel <- out$cmp$selection[j]
      I <- -b[t] * sel
      se_fixed <- sqrt(b[t]^2 * out$cmp$selection_se[j]^2)
      se_delta <- sqrt(b[t]^2 * out$cmp$selection_se[j]^2 + sel^2 * v_b[t])
      if (!is.finite(v_b[t])) se_fixed <- se_delta <- NA_real_
      data.frame(occasion = occasions[t], comparison = comps[j],
                 gap = pxt(MA, occasions[t], comps[j]) - pxt(MU, occasions[t], comps[j]), bias = I,
                 se_fixed = se_fixed, low_fixed = I - z_95 * se_fixed, high_fixed = I + z_95 * se_fixed,
                 se_delta = se_delta, low_delta = I - z_95 * se_delta, high_delta = I + z_95 * se_delta,
                 bias_sd = I / sd_posttest[t], stringsAsFactors = FALSE)
    }))
  }))
  out
}

# The rows of I-hat. A failed MA has no slope, so its status is MA's
# (protocol, "Failures and warnings": "I-hat counts with MA").
bias_values <- function(own, MA, s) {
  lay <- layouts[[s$scenario]]
  lay <- lay[lay$type == "bias", , drop = FALSE]
  keys <- row_key(lay)
  if (failed(MA)) return(value_frame(keys, failure_status(MA)))
  b <- own$bias[match(paste(lay$occasion, lay$comparison), paste(own$bias$occasion, own$bias$comparison)), ]
  fixed <- lay$interval == "I-fixed"
  se <- ifelse(fixed, b$se_fixed, b$se_delta)
  value_frame(keys, status_of(b$bias, se, NA, has_df = FALSE), b$bias, se,
              conf_low = ifelse(fixed, b$low_fixed, b$low_delta), conf_high = ifelse(fixed, b$high_fixed, b$high_delta))
}

# ---- Agreement checks -----------------------------------------------------------------------

# The checks (protocol, "Agreement checks"), named as agreement.csv names
# them.
check_names <- c(c1 = "1. identity", c2 = "2. package = study", c3 = "3. equivariance", c4 = "4. no dropouts' rows")

# The comparisons that a replication of scenario `s` makes, one row each,
# in a fixed order: `check`; `made`, on which replications ("every", "first
# 20", or "first"); `needs`, the methods whose fits it compares, so that a
# comparison is skipped only where one of them failed; and its quantity. A
# replication stores the row's number, whether the comparison was made, and
# the two values; the summary computes the difference and the verdict with
# the protocol's tolerance.
#
# [Reading] Check 2 in part D. The new element (marginal_solomon()'s) holds
# the rows "standardized" and "unadjusted" and the shifts, and no gap, b, I,
# or g. The standardized Pretest x Treatment is compared with MA's contrast,
# and the shifts and their standard errors with the study's own. The
# protocol asks two things of the unadjusted Pretest x Treatment, each
# within 1e-10: that it agree with MU, and that it equal the observed
# proportions. MU's estimate comes from a logit fit, which reaches the
# proportions only up to the convergence rule of stats::glm() (a relative
# change in deviance below 1e-8), so it can be as far as about 2e-8 from
# them; the package takes its estimate from the proportions themselves. So
# the estimate is compared with the proportions, the standard error with
# MU's, and the p-value and the limits with those that this estimate and
# MU's standard error give. These are values of the element's row.
# MU's own stored estimate, p-value, and limits of the unadjusted
# Pretest x Treatment, of which rule B judges the estimate, are compared
# with the same numbers (`mu_own_quantities`), within 1e-6: the
# maintainer's decision of December 24, 2026 (Amendment 1 of the protocol).
# The protocol has that tolerance for part C, whose model is fitted by
# iteration, as the logit fit is. In parts A to C, check 2 compares MU's
# values with the element. Treatment | pretested, for which the protocol
# names the proportions only, is compared in its estimate. The raw pretest
# effects of MU, which rule B judges too, are named by check 2 in no part,
# and have no second computation.
# [Reading] Check 3: "every estimate" is every contrast that the study
# stores for MA and MU, the pretest effects at the observed center included,
# and I-hat and the shifts are those of the new element.
# [Reading] Check 4: "the first replication of every part A scenario in
# which a pretested group lost a posttest" is replication 1. No mechanism
# keeps more than .6707 of a pretested group, so the chance of no such loss
# is at most .6707^100, below 1e-17, and the summary fails the check if it
# was not made.
rows_of_effects <- c("estimate", "std_error", "p_value", "conf_low", "conf_high")
# The comparisons of MU's own values in part D, by the stored value: their
# names in agreement.csv say what is compared with what.
mu_own_quantities <- c(estimate = "MU's own estimate = observed proportions",
                       p_value = "MU's own p_value = proportions and MU's std_error",
                       conf_low = "MU's own conf_low = proportions and MU's std_error",
                       conf_high = "MU's own conf_high = proportions and MU's std_error")
agreement_layout <- function(s) {
  one <- function(check, made, needs, quantity, method = "", center = "", occasion = "", comparison = "",
                  contrast = "") {
    data.frame(check = check_names[[check]], made = made, needs = needs, method = method, center = center,
               occasion = occasion, comparison = comparison, contrast = contrast, quantity = quantity,
               stringsAsFactors = FALSE)
  }
  comps <- comparison_labels(s)
  out <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x
  # The new element belongs to MA's result, so its unadjusted rows need MA
  # as well as MU (in part D, for the standard error and what follows from
  # it). MU's own values in part D need MU alone.
  pxt_rows <- function(method, occasion, comparison, contrast) {
    add(one("c2", "every", if (method == "MA") "MA" else "MA MU", rows_of_effects, method, occasion = occasion,
            comparison = comparison, contrast = contrast))
  }
  shift_rows <- function() {
    one("c2", "every", "MA", rep(c("shift", "shift SE"), each = length(arm_labels(s))), comparison = rep(arm_labels(s), 2L))
  }
  if (s$part == "D") {
    pxt_rows("MA", "", "", contrast_pxt)
    add(one("c2", "every", "MA", "observed proportions", "MU", contrast = c(contrast_pxt, contrasts_all[3L])))
    add(one("c2", "every", "MA MU", setdiff(rows_of_effects, "estimate"), "MU", contrast = contrast_pxt))
    add(shift_rows())
    # Last, so that the other comparisons keep their numbers.
    add(one("c2", "every", "MU", unname(mu_own_quantities), "MU", contrast = contrast_pxt))
  } else {
    for (t in occasion_labels(s)) for (j in comps) {
      if (s$part != "C") add(one("c1", "every", "MA MU", "gap = -b (difference)", comparison = j))
      pxt_rows("MA", t, j, contrast_pxt)
      pxt_rows("MU", t, j, contrast_pxt)
      add(one("c2", "every", "MA MU", "gap", occasion = t, comparison = j))
      add(one("c2", "every", "MA", c("slope", "randomization", "selection", "I", "I SE fixed", "I low fixed",
                                     "I high fixed", "I SE delta", "I low delta", "I high delta", "I in SDs", "g"),
              occasion = t, comparison = j))
    }
    if (s$part == "C") for (m in c("MA", "MU")) pxt_rows(m, "2 vs 1", "", contrast_change)
    add(shift_rows())
    e <- effect_layout(s)
    for (q in c("estimate", "std_error", "df")) {
      add(one("c3", "first 20", e$method, q, e$method, e$center, e$occasion, e$comparison, e$contrast))
    }
    for (t in occasion_labels(s)) add(one("c3", "first 20", "MA", "I", occasion = t, comparison = comps))
    add(one("c3", "first 20", "MA", "shift", comparison = arm_labels(s)))
  }
  if (s$part == "A") add(one("c4", "first", "MA", c("values of I given", "the reason is given")))
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}
agreement_layouts <- lapply(seq_len(nrow(scenarios)), function(i) agreement_layout(scenarios[i, , drop = FALSE]))
agreement_key <- function(x) {
  paste(x$check, x$method, x$center, x$occasion, x$comparison, x$contrast, x$quantity, sep = "\r")
}
agreement_keys <- lapply(agreement_layouts, agreement_key)
effect_rows <- lapply(seq_len(nrow(scenarios)), function(i) {
  e <- effect_layout(scenarios[i, , drop = FALSE])
  e$key <- row_key(e)
  e
})

# The values of one check: `package` and `direct` for each key.
pair_frame <- function(check, quantity, package, direct, method = "", center = "", occasion = "", comparison = "",
                       contrast = "") {
  data.frame(check = check_names[[check]], method = method, center = center, occasion = occasion,
             comparison = comparison, contrast = contrast, quantity = quantity, package = as.numeric(package),
             direct = as.numeric(direct), stringsAsFactors = FALSE)
}

# Agreement checks 1 and 2 (every replication). A comparison whose method
# failed is left out here and stored as not made.
checks_every <- function(d, s, MA, MU, vals, own) {
  out <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x
  ok <- c(MA = !failed(MA), MU = !failed(MU))
  v <- do.call(rbind, vals[c("MA", "MU")])
  at <- function(method, occasion, comparison, contrast) {
    v[match(row_key(data.frame(method = method, type = "effect", interval = "", center = "", occasion = occasion,
                               comparison = comparison, contrast = contrast)), v$key), rows_of_effects]
  }
  element_columns <- c(estimate = "estimate", std_error = "std.error", p_value = "p.value", conf_low = "conf.low",
                       conf_high = "conf.high")
  if (s$part == "D") {
    # The contrasts of the observed proportions, and what they and MU's
    # standard error give (the delta method's reference is the normal
    # distribution). MU's own values are compared with them whether or not
    # MA gave a result.
    p <- function(t, r) mean(d$yb[d$treat == t & d$pretested == r], na.rm = TRUE)
    pretested <- p(1L, 1L) - p(0L, 1L)
    pxt <- pretested - (p(1L, 0L) - p(0L, 0L))
    if (ok[["MU"]]) {
      mu <- at("MU", "", "", contrast_pxt)
      se <- mu$std_error
      given <- c(estimate = pxt, std_error = se, p_value = 2 * stats::pnorm(-abs(pxt / se)), conf_low = pxt - z_95 * se,
                 conf_high = pxt + z_95 * se)
      stored <- names(mu_own_quantities)
      add(pair_frame("c2", unname(mu_own_quantities), unlist(mu[stored]), given[stored], "MU", contrast = contrast_pxt))
    }
  }
  if (!ok[["MA"]]) return(do.call(rbind, out))
  sc <- result_of(MA, s)$sensitization_check
  shifts <- function() {
    a <- match(own$arms$arm, sc$arms$condition)
    if (anyNA(a)) stop("The new element lacks an arm.", call. = FALSE)
    pair_frame("c2", rep(c("shift", "shift SE"), each = length(a)), c(sc$arms$shift[a], sc$arms$shift_se[a]),
               c(own$arms$shift, own$arms$shift_se), comparison = rep(own$arms$arm, 2L))
  }
  if (s$part == "D") {
    e <- sc$estimates
    row <- function(analysis, contrast) e[e$analysis == analysis & e$contrast == contrast, , drop = FALSE]
    add(pair_frame("c2", rows_of_effects, unlist(row("standardized", contrast_pxt)[element_columns]),
                   unlist(at("MA", "", "", contrast_pxt)), "MA", contrast = contrast_pxt))
    add(pair_frame("c2", "observed proportions",
                   c(row("unadjusted", contrast_pxt)$estimate, row("unadjusted", contrasts_all[3L])$estimate),
                   c(pxt, pretested), "MU", contrast = c(contrast_pxt, contrasts_all[3L])))
    if (ok[["MU"]]) {
      others <- setdiff(rows_of_effects, "estimate")
      add(pair_frame("c2", others, unlist(row("unadjusted", contrast_pxt)[element_columns[others]]), given[others], "MU",
                     contrast = contrast_pxt))
    }
    add(shifts())
    return(do.call(rbind, out))
  }
  e <- sc$estimates
  # The labels of the element: the comparison "treatment vs control" or
  # none in the four-group design, and the occasion in part C.
  one_treatment <- s$k == 1L
  e_occasion <- if ("occasion" %in% names(e)) as.character(e$occasion) else rep("", nrow(e))
  e_comparison <- if (one_treatment) rep("", nrow(e)) else e$comparison
  g_occasion <- if ("occasion" %in% names(sc$gap)) as.character(sc$gap$occasion) else rep("", nrow(sc$gap))
  g_comparison <- if (one_treatment) rep("", nrow(sc$gap)) else sc$gap$comparison
  estimate_rows <- function(occasion, comparison, contrast) {
    for (m in c("MA", "MU")) {
      if (!ok[[m]]) next
      row <- e[e$analysis == c(MA = "adjusted", MU = "unadjusted")[[m]] & e_occasion == occasion &
                 e_comparison == comparison & e$contrast == contrast, , drop = FALSE]
      if (nrow(row) != 1L) stop("The new element lacks a row of ", contrast, ".", call. = FALSE)
      add(pair_frame("c2", rows_of_effects, unlist(row[element_columns]), unlist(at(m, occasion, comparison, contrast)),
                     m, occasion = occasion, comparison = comparison, contrast = contrast))
    }
  }
  for (i in seq_len(nrow(own$bias))) {
    o <- own$bias[i, ]
    j <- match(o$comparison, own$cmp$comparison)
    b <- own$slopes$slope[match(o$occasion, own$slopes$occasion)]
    if (s$part != "C" && all(ok)) {
      add(pair_frame("c1", "gap = -b (difference)", o$gap, -b * own$cmp$difference[j], comparison = o$comparison))
    }
    estimate_rows(o$occasion, o$comparison, contrast_pxt)
    g <- sc$gap[g_occasion == o$occasion & g_comparison == o$comparison, , drop = FALSE]
    if (nrow(g) != 1L) stop("The new element lacks a row of the gap.", call. = FALSE)
    if (all(ok)) add(pair_frame("c2", "gap", g$gap, o$gap, occasion = o$occasion, comparison = o$comparison))
    add(pair_frame("c2", c("slope", "randomization", "selection", "I", "I SE fixed", "I low fixed", "I high fixed",
                           "I SE delta", "I low delta", "I high delta", "I in SDs", "g"),
                   c(g$slope, g$randomization, g$selection, g$bias, g$bias_se_fixed, g$bias_conf_low_fixed,
                     g$bias_conf_high_fixed, g$bias_se_delta, g$bias_conf_low_delta, g$bias_conf_high_delta,
                     g$bias_sd, g$g),
                   c(b, own$cmp$randomization[j], own$cmp$selection[j], o$bias, o$se_fixed, o$low_fixed, o$high_fixed,
                     o$se_delta, o$low_delta, o$high_delta, o$bias_sd, own$cmp$g[j]),
                   occasion = o$occasion, comparison = o$comparison))
  }
  if (s$part == "C") estimate_rows("2 vs 1", "", contrast_change)
  add(shifts())
  do.call(rbind, out)
}

# Agreement check 3 (the first 20 replications of parts A to C): MA and MU
# refitted to the posttests with E1's group shifts added. Every estimate must
# move by its true value under E1 (`package` holds the move), every
# standard error and the degrees of freedom stay the same, and the new
# element's I-hat and shifts not change. A refit that fails where the first
# fit did not is a comparison with a missing value, which fails.
check_equivariance <- function(d, s, MA, MU, vals) {
  shift <- group_mean(effects_list$E1, d$cond != "C", d$pretested)
  d1 <- d
  d1$y_post <- d$y_post + shift
  if (s$part == "C") d1$y2_post <- d$y2_post + shift
  out <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x
  first <- list(MA = MA, MU = MU)
  lay <- effect_rows[[s$scenario]]
  for (m in c("MA", "MU")) {
    if (failed(first[[m]])) next
    again <- fit_method(d1, s, m)$value
    l <- lay[lay$method == m, , drop = FALSE]
    v0 <- vals[[m]][match(l$key, vals[[m]]$key), ]
    v1 <- effect_values(again, m, s)
    v1 <- v1[match(l$key, v1$key), ]
    keyed <- function(quantity, package, direct) {
      add(pair_frame("c3", quantity, package, direct, m, l$center, l$occasion, l$comparison, l$contrast))
    }
    keyed("estimate", v1$estimate - v0$estimate, true_values(s, "E1", l))
    keyed("std_error", v1$std_error, v0$std_error)
    keyed("df", v1$df, v0$df)
    if (m == "MA") {
      e0 <- MA$sensitization_check
      e1 <- if (failed(again)) NULL else again$sensitization_check
      value <- function(e, table, column) {
        if (is.null(e)) rep(NA_real_, nrow(e0[[table]])) else e[[table]][[column]]
      }
      g <- e0$gap
      add(pair_frame("c3", "I", value(e1, "gap", "bias"), g$bias,
                     occasion = if (s$part == "C") as.character(g$occasion) else "",
                     comparison = if (s$k == 1L) "" else g$comparison))
      add(pair_frame("c3", "shift", value(e1, "arms", "shift"), e0$arms$shift, comparison = e0$arms$condition))
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Agreement check 4 (replication 1 of part A): with the pretested dropouts'
# rows deleted, the new element must give no I and must say why (decision
# record, section 5): no finite value of I, its standard errors, its limits,
# or I in SD units, and the reason "no_pretested_dropouts".
check_no_dropouts <- function(d, s, MA) {
  if (failed(MA)) return(NULL)
  gone <- d$pretested == 1L & is.na(d$y_post)
  if (!any(gone)) return(NULL)
  again <- fit_method(d[!gone, , drop = FALSE], s, "MA")$value
  sc <- if (failed(again)) NULL else again$sensitization_check
  given <- if (is.null(sc) || is.null(sc$gap)) NA else {
    sum(is.finite(unlist(sc$gap[c("bias", "bias_se_fixed", "bias_conf_low_fixed", "bias_conf_high_fixed",
                                  "bias_se_delta", "bias_conf_low_delta", "bias_conf_high_delta", "bias_sd")])))
  }
  pair_frame("c4", c("values of I given", "the reason is given"),
             c(given, as.numeric(identical(sc$bias_reason, "no_pretested_dropouts"))), c(0, 1))
}

# The warnings of the agreement checks' own calls (the refits of checks 3
# and 4) are not the replication's: no method of the protocol raised them.
# Inside routed(), counted() muffles none of them, and each warning is
# signalled again as a warning of the class
# "attrition_agreement_warning", whose message names the check and the
# warning's own class. The harness then records it under that class
# (tools/sim/contract.R), and the summary reports it in failures.csv apart
# from the warnings of the methods.
agreement_warning_class <- "attrition_agreement_warning"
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

# The completers' pretest g of each comparison, from the table `gap` of the
# new element (`sc`; NULL where MA failed) in parts A to C. The table has a
# row for each comparison (part B) or for each occasion (part C), where g is
# the same at both, so the first is taken; check 2 compares g in every row.
element_g <- function(sc, s) {
  comps <- comparison_labels(s)
  if (is.null(sc)) return(rep(NA_real_, length(comps)))
  sc$gap$g[if (s$k == 1L) 1L else match(comps, sc$gap$comparison)]
}

replicate_attrition <- function(s, rep) {
  if (s$part == "C") load_mmrm()
  d <- scenario_data(s)
  stream <- get(".Random.seed", envir = globalenv())
  unmoved <- function(what) {
    if (!identical(stream, get(".Random.seed", envir = globalenv()))) {
      stop(what, " moved the task's random-number stream.", call. = FALSE)
    }
  }
  counted_classes$known <- warning_classes(s)
  fits <- lapply(c(MA = "MA", MU = "MU"), function(m) fit_method(d, s, m))
  MA <- fits$MA$value
  MU <- fits$MU$value
  vals <- list(MA = effect_values(MA, "MA", s), MU = effect_values(MU, "MU", s))
  own <- own_decomposition(d, s, MA, MU)
  if (s$part != "D") vals$bias <- bias_values(own, MA, s)
  unmoved("A fit")

  # The replication's own quantities (data_layout()).
  data_vals <- list()
  set_data <- function(contrast, value, comparison = "", occasion = "", std_error = NA_real_, method = "data") {
    data_vals[[length(data_vals) + 1L]] <<- value_frame(
      row_key(data.frame(method = method, type = "data", interval = "", center = "", occasion = occasion,
                         comparison = comparison, contrast = contrast)),
      ifelse(is.na(value), "missing", "ok"), value, std_error)
  }
  set_data("slope", own$slopes$slope, occasion = own$slopes$occasion, std_error = sqrt(own$slopes$variance))
  set_data("mean_analyzed", own$arms$mean_analyzed, own$arms$arm)
  set_data("mean_all", own$arms$mean_all, own$arms$arm)
  set_data("shift", own$arms$shift, own$arms$arm, std_error = own$arms$shift_se)
  if (s$part != "D") set_data("bias_sd", own$bias$bias_sd, own$bias$comparison, own$bias$occasion)
  # The descriptive quantities, both tests and the completers' g, come from
  # the new element (protocol, "Descriptive quantities").
  # [Reading] In part D the new element has no g, so g is the study's own.
  element <- if (failed(MA)) NULL else result_of(MA, s)$sensitization_check
  set_data("g", if (s$part == "D") own$cmp$g else element_g(element, s), own$cmp$comparison)
  tests <- element$tests
  set_data("loss_test_p", if (is.null(tests)) NA else tests$loss_by_condition[["p.value"]])
  set_data("equal_shifts_p", if (is.null(tests)) NA else tests$equal_shifts[["p.value"]])
  y <- if (s$part == "D") d$yb else d$y_post
  group <- paste(arm_labels(s)[match(d$cond, arm_conds(s))], ifelse(d$pretested == 1L, "pretested", "unpretested"))
  set_data("analyzed", as.vector(table(factor(group[!is.na(y)], levels = group_labels(s)))), group_labels(s))
  known <- warning_classes(s)
  for (m in c("MA", "MU")) {
    set_data("warnings", vapply(known, function(cl) sum(fits[[m]]$warnings == cl), 0), known, method = m)
  }

  # The stored rows: the layout's row number, the status, and the values.
  keys <- layout_keys[[s$scenario]]
  v <- do.call(rbind, c(unname(vals), data_vals))
  i <- match(keys, v$key)
  if (anyNA(i) || nrow(v) != length(keys)) {
    stop("The stored values do not fill the layout's rows exactly once.", call. = FALSE)
  }
  v <- v[i, , drop = FALSE]
  res <- data.frame(row = seq_along(keys), status = unname(status_codes[v$status]), v[value_columns])
  rownames(res) <- NULL
  if (anyNA(res$status)) stop("A status is not one of the codes.", call. = FALSE)

  # Agreement checks. Checks 1 and 2 are made in every replication. They
  # compare values that the replication has already computed.
  # [Reading] So their time is a replication's time, which the gate's
  # projection multiplies by R; inside sim_time_agreement() it would be added
  # once, for the gate's 100 replications only. Checks 3 and 4, on the first
  # 20 replications and the first, are made on the same replications in the
  # gate and in the run, so their time is added once (protocol, "Timing
  # gate").
  lay <- agreement_layouts[[s$scenario]]
  every <- lay$made == "every"
  pairs <- list(checks_every(d, s, MA, MU, vals, own))
  made <- every
  if (rep <= check3_reps && s$part != "D") {
    made <- made | lay$made == "first 20"
    first <- s$part == "A" && rep == check4_rep
    if (first) made <- made | lay$made == "first"
    pairs <- c(pairs, sim_time_agreement(list(
      routed("3", check_equivariance(d, s, MA, MU, vals)),
      if (first) routed("4", check_no_dropouts(d, s, MA)))))
    unmoved("An agreement check")
  }
  items <- which(made)
  p <- do.call(rbind, pairs)
  j <- if (is.null(p)) rep(NA_integer_, length(items)) else {
    pk <- agreement_key(p)
    if (anyDuplicated(pk) || !all(pk %in% agreement_keys[[s$scenario]][items])) {
      stop("An agreement check gave a comparison that is not in the layout.", call. = FALSE)
    }
    match(agreement_keys[[s$scenario]][items], pk)
  }
  agreement <- data.frame(item = items, made = !is.na(j), package = if (is.null(p)) NA_real_ else p$package[j],
                          direct = if (is.null(p)) NA_real_ else p$direct[j])
  list(results = res, agreement = agreement)
}

# ---- True values and targets --------------------------------------------------------------

# The true value of each row of `lay` (columns comparison and contrast)
# under the effects "E0" or "E1" (protocol, "The contrasts"): differences
# between population group means, or, in part D, between the groups' risks.
true_values <- function(s, effects, lay) {
  eff <- effects_list[[effects]]
  treated <- c(1, 0, 1, 0)
  pretested <- c(1, 1, 0, 0)
  m <- group_mean(eff, treated, pretested)
  if (s$part == "D") m <- 1 - stats::pnorm(binary_threshold - m)
  tp <- m[1L]
  cp <- m[2L]
  tu <- m[3L]
  cu <- m[4L]
  control <- cp - cu
  one <- tp - tu
  value <- c(((tp - cp) + (tu - cu)) / 2, (tp - cp) - (tu - cu), tp - cp, tu - cu, control, one,
             # The conditions are weighted equally in the main effect: the
             # control and the k treatments, which have the same effects.
             (control + s$k * one) / (s$k + 1), 0)
  unname(value[match(lay$contrast, c(contrasts_all, contrast_change))])
}

# Moments by integration over the standard normal baseline (protocol, "The
# target of each estimator"), stats::integrate() with relative tolerance
# 1e-12: the completers' share r, mean s, and variance v of the baseline
# under loss by baseline, logistic(-1 - 1.5 A).
integral <- function(f) stats::integrate(function(z) f(z) * stats::dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
retention_by_baseline <- function(z) 1 - lg(-1 - 1.5 * z)
baseline_moments <- local({
  cache <- NULL
  function() {
    if (is.null(cache)) {
      r <- integral(retention_by_baseline)
      s <- integral(function(z) z * retention_by_baseline(z)) / r
      v <- integral(function(z) z^2 * retention_by_baseline(z)) / r - s^2
      cache <<- c(r = r, s = s, v = v)
    }
    cache
  }
})

# A group's completers under E0, by how the group loses posttests: the
# retention r, the mean pretest x and posttest m, the pretest's variance vx,
# and its covariance with the posttest cxy (popvalues143.R in
# disclosed-runs/).
completer_moments <- function(rule, rho) {
  b <- baseline_moments()
  r <- b[["r"]]
  s <- b[["s"]]
  v <- b[["v"]]
  switch(rule,
    random = c(r = 1 - q0, x = 0, m = 0, vx = 1, cxy = rho),
    random45 = c(r = 1 - 0.45, x = 0, m = 0, vx = 1, cxy = rho),
    low = c(r = r, x = s, m = rho * s, vx = v, cxy = rho * v),
    high = c(r = r, x = -s, m = -rho * s, vx = v, cxy = rho * v),
    # Loss by the latent attribute A, with X = sqrt(.5) A + sqrt(.5) u.
    latent = c(r = r, x = sqrt(0.5) * s, m = rho / sqrt(0.5) * s, vx = 0.5 * v + 0.5, cxy = rho * v),
    # Loss by the posttest, itself standard normal in the control groups.
    posttest = c(r = r, x = rho * s, m = s, vx = rho^2 * v + 1 - rho^2, cxy = rho * v))
}
# The loss of each arm, the control first: in the pretested and in the
# unpretested groups (protocol, "Loss mechanisms").
loss_rules <- function(mech) {
  both <- function(...) list(pretested = c(...), unpretested = c(...))
  switch(mech, M0 = both("random", "random"), M1 = both("low", "low"), M2 = both("low", "random"),
         M3 = both("low", "high"), M4 = both("low", "random45"),
         M5 = list(pretested = c("low", "random"), unpretested = c("random", "random")),
         M6 = both("latent", "random"), M7 = both("posttest", "random"),
         T2a = both("low", "random", "random"), T2b = both("low", "low", "random"))
}
# The completers' pooled within-group slope of the posttest on the pretest,
# to which MA's slope converges, from the pretested arms' moments `P`.
pooled_slope <- function(P) sum(P["r", ] * P["cxy", ]) / sum(P["r", ] * P["vx", ])

# The large-sample limit of Treatment | unpretested at occasion 2 of the
# mixed model with y_pre, minus the difference of the arms' completers'
# means (protocol, "The target of each estimator", part C; partC143.R in
# disclosed-runs/): the two unpretested arms share a covariance, and the
# slope of the second posttest on the first differs between them, because
# their occasion-1 completers were selected differently. The two-dimensional
# integral over (A, e) is a sum over a grid of step 0.05 from -8 to 8, which
# is exact to rounding for these smooth integrands. `retention2` gives each
# arm's share of occasion-1 completers who keep the second posttest.
occasion2_limits <- function(rho, step = 0.05) {
  rho2 <- rho2_factor * rho
  g <- seq(-8, 8, by = step)
  w <- stats::dnorm(g) * step
  A <- rep(g, times = length(g))
  E <- rep(g, each = length(g))
  W <- rep(w, times = length(g)) * rep(w, each = length(g))
  y1 <- rho * A + sqrt(1 - rho^2) * E
  mean2 <- rho2 * A + sqrt(1 - rho2^2) * phi * E
  keep2 <- 1 - lg(-1.5 - y1)
  arm <- function(retention) {
    w1 <- W * retention
    w2 <- w1 * keep2
    n1 <- sum(w1)
    n2 <- sum(w2)
    a1 <- sum(w2 * y1) / n2
    a2 <- sum(w2 * mean2) / n2
    list(m1 = sum(w1 * y1) / n1, target = sum(w1 * mean2) / n1, a1 = a1, a2 = a2, n2 = n2, retention2 = n2 / n1,
         v = sum(w2 * (y1 - a1)^2) / n2, c = sum(w2 * (y1 - a1) * (mean2 - a2)) / n2)
  }
  arms <- list(control = arm(retention_by_baseline(A)), treatment = arm(rep(1 - q0, length(A))))
  b <- sum(vapply(arms, function(a) a$n2 * a$c, 0)) / sum(vapply(arms, function(a) a$n2 * a$v, 0))
  off <- vapply(arms, function(a) a$a2 + b * (a$m1 - a$a1) - a$target, 0)
  list(term = off[["treatment"]] - off[["control"]], retention2 = vapply(arms, `[[`, 0, "retention2"))
}

# The risk of an arm's completers under E0 in part D: the control arm's is
# above .3 because its completers score high (protocol, part D).
binary_control_risk <- function(rho) {
  integral(function(z) (1 - stats::pnorm((binary_threshold - rho * z) / sqrt(1 - rho^2))) * retention_by_baseline(z)) /
    baseline_moments()[["r"]]
}

# The population values that every target follows from, by data-generating
# family (a mechanism, the part, and rho), computed once.
population <- local({
  cache <- new.env(parent = emptyenv())
  function(part, mech, rho) {
    key <- paste(part, mech, rho)
    if (is.null(cache[[key]])) {
      rules <- loss_rules(mech)
      P <- vapply(rules$pretested, completer_moments, numeric(5), rho = rho)
      U <- vapply(rules$unpretested, completer_moments, numeric(5), rho = rho)
      out <- list(P = P, U = U, slope = pooled_slope(P))
      if (part == "C") out$occasion2 <- occasion2_limits(rho)
      if (part == "D") out$control_risk <- binary_control_risk(rho)
      cache[[key]] <- out
    }
    cache[[key]]
  }
})

# The target of each row of a scenario's layout (protocol, "The target of
# each estimator"): the true value plus the predicted bias. NA where the
# protocol gives none: the replication's own quantities; in part C, the
# ATE, the pretest effects, and the unadjusted Treatment | pretested and |
# unpretested; and in part D, the standardized contrasts. Which rows are
# judged is the summary's to say (judged_rows()).
target_values <- function(s) {
  lay <- layouts[[s$scenario]]
  pop <- population(s$part, s$mech, s$rho)
  out <- rep(NA_real_, nrow(lay))
  P <- pop$P
  U <- pop$U
  arms <- arm_labels(s)
  k <- if (s$k == 1L) rep(2L, nrow(lay)) else match(sub(" vs C$", "", lay$comparison), arms)
  is_bias <- lay$type == "bias"
  effect <- lay$type == "effect"
  at <- function(method, contrast, center = "") {
    effect & lay$method == method & lay$contrast == contrast & lay$center == center
  }
  if (s$part == "D") {
    # MU's contrasts are differences of the completers' proportions.
    m <- 1 - stats::pnorm(binary_threshold - group_mean(effects_list[[s$effects]], c(1, 1), c(1, 0)))
    tp <- m[1L]
    tu <- m[2L]
    pc <- pop$control_risk
    mu <- effect & lay$method == "MU"
    value <- c(((tp - pc) + (tu - pc)) / 2, tp - tu, tp - pc, tu - pc, 0, tp - tu, (tp - tu) / 2)
    out[mu] <- value[match(lay$contrast[mu], contrasts_all)]
    return(out)
  }
  # One occasion, or part C's first: the differences between the arms'
  # completers, with the slope `b`.
  fill <- function(b, m_scale, occasion, all_rows) {
    here <- lay$occasion == occasion
    mP <- P["m", ] * m_scale
    mU <- U["m", ] * m_scale
    x <- P["x", ]
    put <- function(rows, value) out[rows & here] <<- value[rows & here]
    d_un <- mU[k] - mU[1L]
    d_raw <- mP[k] - mP[1L]
    d_adj <- d_raw - b * (x[k] - x[1L])
    put(at("MA", contrast_pxt), d_adj - d_un)
    put(at("MU", contrast_pxt), d_raw - d_un)
    put(at("MA", "Treatment | pretested"), d_adj)
    put(at("MA", "Treatment | unpretested"), d_un)
    put(is_bias, -b * (x[k] - x[1L]))
    if (!all_rows) return(invisible())
    put(at("MU", "Treatment | pretested"), d_raw)
    put(at("MU", "Treatment | unpretested"), d_un)
    put(at("MA", contrasts_all[1L]), (d_adj + d_un) / 2)
    put(at("MU", contrasts_all[1L]), (d_raw + d_un) / 2)
    # The pretest effects: at the default center c*, the mean pretest of the
    # completers of every pretested arm; at the observed center, 0, the
    # population mean; and raw.
    c_star <- sum(P["r", ] * x) / sum(P["r", ])
    effects <- list(analyzed = mP - b * (x - c_star) - mU, observed = mP - b * x - mU, raw = mP - mU)
    arm <- if (s$k == 1L) ifelse(lay$contrast == contrasts_pretest[1L], 1L, 2L) else match(lay$comparison, arms)
    for (center in names(effects)) {
      m <- if (center == "raw") "MU" else "MA"
      e <- effects[[center]]
      for (con in contrasts_pretest[1:2]) put(at(m, con, center), e[arm])
      put(at(m, contrasts_pretest[3L], center), rep(mean(e), nrow(lay)))
    }
  }
  if (s$part != "C") {
    fill(pop$slope, 1, "", TRUE)
    return(unname(out))
  }
  # Part C: occasion t has its own slope, rho and 0.8 rho, with the shifts of
  # the loss before occasion 1; at occasion 2, Treatment | unpretested of MA
  # is off by the term of the shared covariance, and the adjusted Pretest x
  # Treatment by minus that.
  fill(s$rho, 1, "1", FALSE)
  fill(rho2_factor * s$rho, rho2_factor, "2", FALSE)
  second <- lay$occasion == "2"
  term <- pop$occasion2$term
  i <- at("MA", "Treatment | unpretested") & second
  out[i] <- out[i] + term
  i <- at("MA", contrast_pxt) & second
  out[i] <- out[i] - term
  adjusted <- out[at("MA", contrast_pxt)]
  out[at("MA", contrast_change)] <- adjusted[2L] - adjusted[1L]
  out[at("MU", contrast_change)] <- 0
  unname(out)
}

# ---- The preflight check of the targets (protocol, "Preflight check of the targets") -----------

# The 15 data-generating families, in the protocol's order, with their seeds.
preflight_families <- data.frame(
  part = c(rep("A", 8L), "B", "B", "C", "A", "D", "D", "C"),
  mech = c("M0", "M1", "M2", "M3", "M4", "M5", "M6", "M7", "T2a", "T2b", "M2", "M7", "M2", "M2", "M2"),
  rho = c(rep(0.5, 11L), 0.8, 0.5, 0.8, 0.8), seed = 1433001L:1433015L, stringsAsFactors = FALSE)
preflight_n <- 1e6
preflight_limit <- 4           # standard errors

# One family's checks: a data set of `n` participants per group against the
# integrated values. The standard errors are those of the data set: of a
# proportion with the integrated value, of a mean, and, for the slope, which
# is a regression on completers whose residuals depend on the pretest, the
# heteroskedasticity-robust one.
# [Reading] The protocol names no estimator for the standard errors, and no
# generator for set.seed(): R's default kinds are used, whatever kinds the
# session has.
# [Reading] Part D's families are drawn under E0.
preflight_family <- function(f, n = preflight_n) {
  RNGkind("Mersenne-Twister", "Inversion", "Rejection")
  set.seed(f$seed)
  k <- if (f$part == "B") 2L else 1L
  d <- make_data(n, f$rho, f$mech, k = k, part = f$part)
  pop <- population(f$part, f$mech, f$rho)
  s <- list(k = k, part = f$part)
  arms <- arm_labels(s)
  conds <- arm_conds(s)
  label <- paste0("part ", f$part, ", ", f$mech, ", rho ", format(f$rho, nsmall = 1))
  rows <- list()
  add <- function(what, value, target, se) {
    z <- (value - target) / se
    rows[[length(rows) + 1L]] <<- data.frame(
      check = paste0("target: ", label, ": ", what), passed = isTRUE(abs(z) <= preflight_limit),
      detail = sprintf("integrated %.6f; %.0f per group %.6f; %.2f standard errors", target, n, value, z),
      stringsAsFactors = FALSE)
  }
  binary <- function(what, x, p) add(what, mean(x), p, sqrt(p * (1 - p) / length(x)))
  kept <- !is.na(if (f$part == "D") d$yb else d$y_post)
  for (p in c(1L, 0L)) for (j in seq_along(arms)) {
    i <- d$pretested == p & d$cond == conds[j]
    group <- paste(arms[j], if (p == 1L) "pretested" else "unpretested")
    M <- if (p == 1L) pop$P else pop$U
    binary(paste("retention,", group), kept[i], M["r", j])
    if (p == 1L) {
      x <- d$y_pre[i & kept]
      add(paste("completers' mean pretest,", group), mean(x), M["x", j], stats::sd(x) / sqrt(length(x)))
    }
    if (f$part == "C") binary(paste("retention at occasion 2,", group), !is.na(d$y2_post[i & kept]), pop$occasion2$retention2[[j]])
    if (f$part == "D") binary(paste("completers' risk,", group), d$yb[i & kept], if (j == 1L) pop$control_risk else 0.3)
  }
  if (f$mech %in% c("M6", "M7")) {
    i <- d$pretested == 1L & kept
    g <- d$cond[i]
    center <- function(v) v - stats::ave(v, g)
    x <- center(d$y_pre[i])
    y <- center(d$y_post[i])
    b <- sum(x * y) / sum(x^2)
    add("completers' pooled slope", b, pop$slope, sqrt(sum(x^2 * (y - b * x)^2)) / sum(x^2))
  }
  do.call(rbind, rows)
}

# The protocol's posted targets, with the scenarios they are for (tables
# "Predicted biases at rho = .5" and the paragraphs "Two treatments" and
# "Part C"), against the integrated ones that the summary uses: the largest
# difference must be within half a unit of the posted digit.
posted_targets <- list(
  `Pretest x Treatment, adjusted` = list("MA", contrast_pxt, "", c(M0 = 0, M1 = 0, M2 = .178, M3 = .356, M4 = .178, M5 = 0, M6 = .118, M7 = .081)),
  `Pretest x Treatment, unadjusted` = list("MU", contrast_pxt, "", c(M0 = 0, M1 = 0, M2 = 0, M3 = 0, M4 = 0, M5 = -.178, M6 = 0, M7 = 0)),
  `Treatment | pretested, adjusted` = list("MA", contrasts_all[3L], "", c(M0 = 0, M1 = 0, M2 = 0, M3 = 0, M4 = 0, M5 = 0, M6 = -.134)),
  `Treatment | pretested, unadjusted` = list("MU", contrasts_all[3L], "", c(M0 = 0, M1 = 0, M2 = -.178, M3 = -.356, M4 = -.178, M5 = -.178)),
  `Treatment | unpretested` = list("MA", contrasts_all[4L], "", c(M0 = 0, M1 = 0, M2 = -.178, M3 = -.356, M4 = -.178, M5 = 0, M6 = -.252)),
  `Pretest effect | control, default center` = list("MA", contrasts_all[5L], "analyzed", c(M0 = 0, M1 = 0, M2 = -.089, M3 = -.178, M4 = -.080, M5 = .089)),
  `Pretest effect | treated, default center` = list("MA", contrasts_all[6L], "analyzed", c(M0 = 0, M1 = 0, M2 = .089, M3 = .178, M4 = .098, M5 = .089)),
  `Pretest main effect, default center` = list("MA", contrasts_all[7L], "analyzed", c(M0 = 0, M1 = 0, M2 = 0, M3 = 0, M4 = .009, M5 = .089)),
  `Pretest effect | control, raw` = list("MU", contrasts_all[5L], "raw", c(M0 = 0, M1 = 0, M2 = 0, M3 = 0, M4 = 0, M5 = .178, M6 = 0, M7 = 0)),
  `Pretest effect | treated, raw` = list("MU", contrasts_all[6L], "raw", c(M0 = 0, M1 = 0, M2 = 0, M3 = 0, M4 = 0, M5 = 0, M6 = 0, M7 = 0)),
  `Population I` = list("MA", bias_label, "", c(M0 = 0, M1 = 0, M2 = .178, M3 = .356, M4 = .178, M5 = .178, M6 = .118, M7 = .081)))
target_at <- function(part, mech, rho, method, contrast, center = "", comparison = "", occasion = "", effects = "E0") {
  sc <- scenarios[scenarios$part == part & scenarios$mech == mech & scenarios$rho == rho & scenarios$effects == effects, ][1L, ]
  lay <- layouts[[sc$scenario]]
  i <- which(lay$method == method & lay$contrast == contrast & lay$center == center & lay$comparison == comparison &
               lay$occasion == occasion & lay$interval %in% c("", "I-fixed"))
  if (length(i) != 1L) stop("No single row for a posted target.", call. = FALSE)
  target_values(sc)[i]
}
posted_target_checks <- function() {
  rows <- list()
  add <- function(what, got, posted, digits) {
    off <- max(abs(got - posted))
    rows[[length(rows) + 1L]] <<- data.frame(
      check = paste0("posted value: ", what), passed = off <= 0.5 * 10^-digits + 1e-9,
      detail = sprintf("largest difference %.2g; posted to %d decimals", off, digits), stringsAsFactors = FALSE)
  }
  b <- baseline_moments()
  add("s, r, and the completers' baseline variance", c(b[["s"]], b[["r"]], b[["v"]]), c(0.355935, 0.670739, 0.761973), 6L)
  for (q in names(posted_targets)) {
    p <- posted_targets[[q]]
    add(paste0("the table at rho = .5, ", q), vapply(names(p[[4L]]), function(m) target_at("A", m, 0.5, p[[1L]], p[[2L]], p[[3L]]), 0),
        p[[4L]], 3L)
  }
  add("I and the adjusted Pretest x Treatment in M7 at rho = .8",
      c(target_at("A", "M7", 0.8, "MA", bias_label), target_at("A", "M7", 0.8, "MA", contrast_pxt)), c(0.217, 0.217), 3L)
  add("the slope in M6 and in M7 at rho = .5 and .8",
      c(population("A", "M6", 0.5)$slope, population("A", "M7", 0.5)$slope, population("A", "M7", 0.8)$slope),
      c(0.4684, 0.4540, 0.7629), 4L)
  two <- function(mech, method, contrast, center = "", comparisons = c("T1 vs C", "T2 vs C")) {
    vapply(comparisons, function(j) target_at("B", mech, 0.5, method, contrast, center, j), 0)
  }
  conditions <- list(contrasts_all[5L], contrasts_all[6L], contrasts_all[6L], contrasts_all[7L])
  effects_of <- function(mech, method, center) {
    mapply(function(con, j) target_at("B", mech, 0.5, method, con, center, j), conditions,
           c("C", "T1", "T2", "All conditions"))
  }
  for (mech in c("T2a", "T2b")) {
    I <- if (mech == "T2a") c(.178, .178) else c(0, .178)
    add(paste0("two treatments at rho = .5, ", mech),
        c(two(mech, "MA", bias_label), two(mech, "MA", contrast_pxt), two(mech, "MA", contrasts_all[4L]),
          two(mech, "MU", contrasts_all[3L]), two(mech, "MU", contrast_pxt), two(mech, "MA", contrasts_all[3L]),
          effects_of(mech, "MA", "analyzed"), effects_of(mech, "MU", "raw")),
        c(I, I, -I, -I, 0, 0, 0, 0, if (mech == "T2a") c(-.119, .059, .059, 0) else c(-.059, -.059, .119, 0), 0, 0, 0, 0), 3L)
  }
  at_c <- function(rho, method, contrast, occasion) target_at("C", "M2", rho, method, contrast, occasion = occasion)
  add("part C at rho = .5",
      c(at_c(.5, "MA", bias_label, "1"), at_c(.5, "MA", bias_label, "2"), at_c(.5, "MA", contrast_pxt, "1"),
        at_c(.5, "MA", contrast_pxt, "2"), at_c(.5, "MA", contrasts_all[4L], "1"), at_c(.5, "MA", contrasts_all[4L], "2"),
        at_c(.5, "MA", contrast_change, "2 vs 1"), at_c(.5, "MU", contrast_pxt, "1"), at_c(.5, "MU", contrast_pxt, "2"),
        at_c(.5, "MU", contrast_change, "2 vs 1"), at_c(.5, "MA", contrasts_all[3L], "1"), at_c(.5, "MA", contrasts_all[3L], "2")),
      c(.178, .142, .178, .140, -.178, -.140, -.038, 0, 0, 0, 0, 0), 3L)
  add("part C at rho = .8, occasion 2",
      c(at_c(.8, "MA", contrast_pxt, "2"), at_c(.8, "MA", contrasts_all[4L], "2"), at_c(.8, "MA", contrast_change, "2 vs 1")),
      c(.226, -.226, -.059), 3L)
  add("part C's terms of the shared covariance",
      c(population("C", "M2", .5)$occasion2$term, population("C", "M2", .8)$occasion2$term), c(0.0023, 0.0018), 4L)
  add("part D's control completers' risk", c(population("D", "M2", .5)$control_risk, population("D", "M2", .8)$control_risk),
      c(0.3598, 0.3937), 4L)
  d1 <- scenarios[scenarios$part == "D" & scenarios$effects == "E1", ][1L, ]
  add("part D's true values under E1",
      true_values(d1, "E1", data.frame(contrast = contrasts_all[2:6])), c(0.1189, 0.2301, 0.1112, 0, 0.1189), 4L)
  do.call(rbind, rows)
}

# A fixed data set without random numbers, 12 participants per group, with
# posttests lost in every group and two occasions, for the checks of the
# package's defaults and of the new element.
fixed_data <- function() {
  g <- rep(1:4, each = 12L)
  i <- seq_along(g)
  treat <- c(1L, 0L, 1L, 0L)[g]
  pretested <- c(1L, 1L, 0L, 0L)[g]
  x <- sin(1.7 * i)
  y <- 0.6 * x + cos(2.3 * i)
  data.frame(id = i, cond = ifelse(treat == 1L, "T", "C"), treat = treat, pretested = pretested,
             y_pre = ifelse(pretested == 1L, x, NA), y_post = ifelse(i %% 5L == 0L, NA, y),
             y2_post = ifelse(i %% 5L == 0L | i %% 7L == 0L, NA, 0.5 * y + sin(0.9 * i)))
}

preflight_attrition <- function() {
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
  said <- load_mmrm()
  add("mmrm's namespace is loaded", isNamespaceLoaded("mmrm"),
      if (length(said)) paste("loading it warned:", paste(gsub("[[:space:]]+", " ", said), collapse = "; ")) else "no warning on loading it")
  # Protocol, "Pinned version": "If the new element does not hold both
  # intervals for I, the gate does not start."
  d <- fixed_data()
  both <- c("bias", "bias_se_fixed", "bias_conf_low_fixed", "bias_conf_high_fixed", "bias_se_delta",
            "bias_conf_low_delta", "bias_conf_high_delta")
  holds <- function(gap) is.data.frame(gap) && all(both %in% names(gap)) && all(is.finite(unlist(gap[both])))
  f <- suppressWarnings(pkg_fits$A$MA(d))
  add("fit_solomon_glm()'s new element holds I with both intervals", holds(f$sensitization_check$gap),
      paste(intersect(both, names(f$sensitization_check$gap)), collapse = " "))
  m <- suppressWarnings(pkg_fits$C$MA(d))
  add("fit_solomon_mmrm()'s new element holds I with both intervals at each occasion",
      holds(m$sensitization_check$gap) && nrow(m$sensitization_check$gap) == 2L,
      paste(intersect(both, names(m$sensitization_check$gap)), collapse = " "))
  add("MA's defaults: HC3, pretest_center = \"analyzed\", and the adjusted contrast as primary; Kenward-Roger in part C",
      identical(f$robust, "HC3") && identical(f$pretest_center, "analyzed") &&
        identical(f$sensitization_check$contrast, "adjusted") && identical(m$df_method, "kenward-roger") &&
        identical(m$pretest_center, "analyzed"),
      paste0("robust ", f$robust, ", pretest_center ", f$pretest_center, ", contrast ", f$sensitization_check$contrast,
             ", df ", m$df_method))
  rows <- c(rows, list(posted_target_checks()))
  for (i in seq_len(nrow(preflight_families))) {
    rows[[length(rows) + 1L]] <- preflight_family(preflight_families[i, , drop = FALSE])
    invisible(gc(verbose = FALSE))
  }
  out <- do.call(rbind, rows)
  rownames(out) <- NULL
  out
}

# ---- The timing gate (protocol, "Timing gate") ---------------------------------------------

# 100 replications of every scenario in tasks of 25 from base seed 1431000;
# times averaged by scenario over the tasks that start at least 5 minutes
# after the first task of their job; the projection sums R times that time
# over the scenarios, adds the agreement checks' time once, and divides by
# 1,024 (the workers of 256 jobs); R is the largest of 5,000, 4,000, 3,000,
# and 2,000 whose projection times 1.3 is at most 4 hours. There is no
# fallback: if even 2,000 does not fit, the decision is "stop", and an
# amendment proposes a smaller design.
gate_constants <- list(reps = 100L, task_size = 25L, ladder = c(5000L, 4000L, 3000L, 2000L), divisor = 1024,
                       cap_hours = 4, allowance = 1.3, warmup_minutes = 5)

# The relative cost of a replication (protocol, "The study's definition"):
# 1 for part A, 1.25 for part B, 20 for part C with its third mixed model,
# and 3 for part D. It only balances the jobs and, with the gate's seconds
# per unit of cost, sizes them; it changes no result.
relative_cost <- c(A = 1, B = 1.25, C = 20, D = 3)
cost_attrition <- function(s, reps) reps * relative_cost[[s$part]]
# The equivariance refits of task 1: MA and MU again on the first 20
# replications of parts A to C, a replication's cost each; and, in part A,
# check 4's refit of MA.
agreement_cost_attrition <- function(s) {
  if (s$part == "D") return(0)
  check3_reps * relative_cost[[s$part]] + if (s$part == "A") 0.5 else 0
}

# ---- The study --------------------------------------------------------------------------------

source(file.path(at_dir, "attrition-summarize.R"))

study <- list(
  key = "attrition", issue = 143L, protocol = TRUE,
  seeds = c(study = 1430143L, gate = 1431000L, test = 1432000L),
  scenarios = scenarios,
  task_size = study_task_size,
  reps_allowed = c(2000L, 3000L, 4000L, 5000L),
  gate = gate_constants,
  rows_per_rep = function(s) nrow(layouts[[s$scenario]]),
  cost = cost_attrition,
  agreement_cost = agreement_cost_attrition,
  replicate = replicate_attrition,
  preflight = preflight_attrition,
  summarize = summarize_attrition,
  smoke_scenarios = smoke_scenarios,
  # attrition-summarize.R is sourced above; its SHA-256 is part of the plan
  # and of every task's envelope.
  files = file.path(at_dir, "attrition-summarize.R"))

sim_main(study)
