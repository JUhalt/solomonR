# Builds the shared benchmark tables described on issue #11 from the committed
# results of each validation study. Run from vignettes/articles/:
#
#   Rscript validation-evidence/build-benchmarks.R
#
# Writes validation-evidence/studies.csv (one row per study) and
# validation-evidence/benchmarks.csv (one row per scenario x method x estimand
# x performance measure). Both are regenerated from the study folders; do not
# edit them by hand.

read_study <- function(folder, file) {
  utils::read.csv(file.path(folder, file), stringsAsFactors = FALSE)
}

long_measures <- function(d, study, design, method, estimand, null_effect, measures, n_successful, n_failed, notes = NULL) {
  do.call(rbind, lapply(names(measures), function(m) {
    value_col <- measures[[m]][["value"]]
    mcse_col <- measures[[m]][["mcse"]]
    note <- if (!is.null(notes) && !is.null(notes[[m]])) notes[[m]](d) else rep("", nrow(d))
    data.frame(
      study = study,
      scenario = d$scenario,
      design = design,
      method = method,
      estimand = estimand,
      null_effect = null_effect,
      measure = m,
      value = d[[value_col]],
      mcse = if (is.na(mcse_col)) NA_real_ else d[[mcse_col]],
      n_successful = n_successful,
      n_failed = n_failed,
      note = note,
      stringsAsFactors = FALSE
    )
  }))
}

# ---- fit_solomon_ml() inference (#10, amended for #22) ------------------------

ml <- read_study("ml-validation", "performance.csv")
ml_run <- read_study("ml-validation", "run-information.csv")

# The run labeled the methods while Wald inference was the default; use the
# labels that hold since Satterthwaite inference became the default (#115),
# as the ml-validation article does.
ml_method_labels <- c(
  "ML, Satterthwaite (small-sample option)" = "ML, Satterthwaite (default)",
  "ML, Wald (default)" = "ML, Wald (van Engelenburg, 1999)",
  "GLM HC3 (t)" = "GLM HC3 (t)"
)
stopifnot(all(ml$method %in% names(ml_method_labels)))
ml$method <- unname(ml_method_labels[ml$method])

ml_long <- long_measures(
  ml,
  study = "ml-inference",
  design = sprintf("n_cell=%d; sensitization=%s; rho=%s; sd_ratio=%s",
                   ml$n_cell, ml$sensitization, ml$rho, ml$sd_ratio),
  method = ml$method,
  estimand = ml$contrast,
  null_effect = ml$truth == 0,
  measures = list(
    bias = c(value = "bias", mcse = "mcse_bias"),
    empirical_se = c(value = "empirical_se", mcse = "mcse_empirical_se"),
    model_se = c(value = "model_se", mcse = NA),
    relative_se_error_percent = c(value = "relative_se_error", mcse = "mcse_relative_se_error"),
    coverage = c(value = "coverage", mcse = "mcse_coverage"),
    rejection_rate = c(value = "rejection", mcse = "mcse_rejection")
  ),
  n_successful = ml$n_successful,
  n_failed = ml$n_failed,
  notes = list(
    model_se = function(d) rep("root mean squared model SE; MCSE not computed", nrow(d)),
    rejection_rate = function(d) ifelse(d$truth == 0, "true effect zero: Type I error", "")
  )
)

# ---- power_solomon() (#18) ------------------------------------------------------

pw <- read_study("power-validation", "performance.csv")
pw_run <- read_study("power-validation", "run-information.csv")

no_benchmark <- function(d) {
  ifelse(is.na(d$analytic_power),
         "no analytic benchmark: Test I combines one-sided p-values", "normal-theory benchmark")
}

pw_long <- long_measures(
  pw,
  study = "power-simulation",
  design = sprintf("allocation=%s; delta=%s; sens=%s; rho=%s",
                   pw$allocation, pw$delta, pw$sens, pw$rho),
  method = pw$test,
  estimand = pw$estimand,
  null_effect = ifelse(is.na(pw$true_effect), pw$delta == 0 & pw$sens == 0, pw$true_effect == 0),
  measures = list(
    rejection_rate = c(value = "power", mcse = "mcse"),
    analytic_power = c(value = "analytic_power", mcse = NA),
    difference_from_benchmark = c(value = "difference", mcse = "mcse")
  ),
  n_successful = pw$sims,
  n_failed = pw$failures,
  notes = list(
    rejection_rate = function(d) ifelse(!is.na(d$true_effect) & d$true_effect == 0,
                                        "true effect zero: Type I error", ""),
    analytic_power = no_benchmark,
    difference_from_benchmark = no_benchmark
  )
)

# ---- plan_solomon() re-simulation (#24) -------------------------------------------

pl <- read_study("plan-validation", "performance.csv")
pl_run <- read_study("plan-validation", "run-information.csv")

pl_long <- long_measures(
  pl,
  study = "plan-resimulation",
  design = sprintf("allocation=%s; delta=%s; sens=%s; rho=%s; cells=%d/%d/%d/%d",
                   pl$allocation, pl$delta, pl$sens, pl$rho, pl$n1, pl$n2, pl$n3, pl$n4),
  method = "plan_solomon() analytic plan, re-simulated with GLM (HC3, t)",
  estimand = pl$estimand,
  null_effect = rep(FALSE, nrow(pl)),
  measures = list(
    simulated_power = c(value = "simulated_power", mcse = "mcse"),
    analytic_power = c(value = "analytic_power", mcse = NA),
    difference_from_target = c(value = "difference", mcse = "mcse")
  ),
  n_successful = pl_run$sims - pl$failures,
  n_failed = pl$failures,
  notes = list(
    analytic_power = function(d) rep("normal-theory power of the returned design", nrow(d)),
    difference_from_target = function(d) sprintf("target power %s", d$target_power)
  )
)

# ---- Binary outcomes: marginal_solomon() and fisher_solomon() (#43) ----------------

bi <- read_study("binary-validation", "performance.csv")
bi_info <- read_study("binary-validation", "run-information.csv")
bi_run <- stats::setNames(as.list(bi_info$value), bi_info$item)

bi_scale <- c(difference = "risk difference", ratio = "log risk ratio", odds_ratio = "log odds ratio")
bi_method <- c(
  bootstrap = "marginal_solomon(), cell-stratified bootstrap",
  delta = "marginal_solomon(), delta method (HC3)",
  unadjusted = "marginal_solomon() without the pretest, delta method (HC3)"
)
bi_m <- bi[bi$method %in% names(bi_method), ]
bi_m$failed <- ifelse(bi_m$method == "bootstrap", bi_m$fit_failures + bi_m$interval_failures,
                      ifelse(bi_m$method == "delta", bi_m$fit_failures, bi_m$unadjusted_failures))
bi_design <- function(d) {
  sprintf("n per cell=%d; control risk=%s; pretest log-odds=%s; pattern=%s",
          d$n, d$control_risk, d$bX, d$pattern)
}
bi_long <- long_measures(
  bi_m,
  study = "binary-outcomes",
  design = bi_design(bi_m),
  method = unname(bi_method[bi_m$method]),
  estimand = sprintf("%s (%s)", bi_m$contrast, bi_scale[bi_m$scale]),
  null_effect = abs(bi_m$true_value) < 1e-8,
  measures = list(
    bias = c(value = "bias", mcse = "bias_mcse"),
    empirical_se = c(value = "empse", mcse = "empse_mcse"),
    relative_se_error_pct = c(value = "relerr", mcse = "relerr_mcse"),
    coverage = c(value = "coverage", mcse = "coverage_mcse"),
    rejection_rate = c(value = "rejection", mcse = "rejection_mcse")
  ),
  n_successful = bi_m$n_used,
  n_failed = bi_m$failed
)
bi_c <- bi[bi$method == "conditional_logit" & bi$contrast == "Pretest x Treatment", ]
bi_c_long <- long_measures(
  bi_c,
  study = "binary-outcomes",
  design = bi_design(bi_c),
  method = "fit_solomon_glm(family = binomial()), HC3, normal reference",
  estimand = "Pretest x Treatment (conditional log odds ratio vs marginal)",
  null_effect = bi_c$pattern != "sensitization",
  measures = list(
    mean_estimate = c(value = "mean_estimate", mcse = NA),
    rejection_rate = c(value = "rejection", mcse = "rejection_mcse")
  ),
  n_successful = bi_c$n_used,
  n_failed = bi_c$fit_failures,
  notes = list(mean_estimate = function(d) rep("no single true value: mixes conditional and marginal effects", nrow(d)))
)
bi_h <- bi[bi$method == "historical_fisher_rule", ]
bi_h_long <- long_measures(
  bi_h,
  study = "binary-outcomes",
  design = bi_design(bi_h),
  method = "fisher_solomon() historical rule (El Karkri et al., 2025b)",
  estimand = "Pretest x Treatment (declared by significance in pretested groups only)",
  null_effect = bi_h$pattern != "sensitization",
  measures = list(rate_declared = c(value = "rejection", mcse = "rejection_mcse")),
  n_successful = bi_h$n_used,
  n_failed = rep(0, nrow(bi_h))
)

# ---- Count outcomes: fit_solomon_glm(poisson) and marginal_solomon() (#44) -------

co <- read_study("count-validation", "performance.csv")
co_info <- read_study("count-validation", "run-information.csv")
co_run <- stats::setNames(as.list(co_info$value), co_info$item)
co_method <- c(
  hc3 = "fit_solomon_glm(family = poisson()), HC3",
  model_based = "fit_solomon_glm(family = poisson()), model-based",
  marginal_delta = "marginal_solomon(), delta method (HC3)"
)
co_scale <- c(log_rate_ratio_link = "log rate ratio, model contrast",
              rate_difference = "rate difference",
              log_rate_ratio = "log rate ratio, marginal")
co_long <- long_measures(
  co,
  study = "count-outcomes",
  design = sprintf("n per cell=%d; control rate=%s; overdispersion=%s; pretest log-rate=%s; pattern=%s",
                   co$n, co$control_rate, co$alpha, co$bX, co$pattern),
  method = unname(co_method[co$method]),
  estimand = sprintf("%s (%s)", co$contrast, co_scale[co$scale]),
  null_effect = abs(co$true_value) < 1e-8,
  measures = list(
    bias = c(value = "bias", mcse = "bias_mcse"),
    empirical_se = c(value = "empse", mcse = "empse_mcse"),
    relative_se_error_pct = c(value = "relerr", mcse = "relerr_mcse"),
    coverage = c(value = "coverage", mcse = "coverage_mcse"),
    rejection_rate = c(value = "rejection", mcse = "rejection_mcse")
  ),
  n_successful = co$n_used,
  n_failed = co$fit_failures
)

# ---- Clustered designs: cluster-level randomization inference (#19) ---------------

cl <- read_study("cluster-validation", "performance.csv")
cl_info <- read_study("cluster-validation", "run-information.csv")
cl_run <- stats::setNames(as.list(cl_info$value), cl_info$item)
cl_method <- c(
  perm_studentized = "perm_solomon(), whole clusters, studentized",
  perm_difference = "perm_solomon(), whole clusters, difference",
  cr2 = "fit_solomon_glm(robust = \"CR2\"), Satterthwaite t"
)
cl_design_label <- c(A = "clusters assigned to the four conditions",
                     B = "treatment by cluster, pretesting within clusters")
cl_long <- long_measures(
  cl,
  study = "clustered-designs",
  design = sprintf("design=%s; allocation=%s; treated/control variance ratio=%s; pattern=%s; outcome=%s",
                   cl_design_label[cl$design], cl$allocation, cl$psi, cl$pattern, cl$outcome),
  method = unname(cl_method[cl$method]),
  estimand = cl$contrast,
  null_effect = cl$null_contrast,
  measures = list(rejection_rate = c(value = "rejection", mcse = "rejection_mcse")),
  n_successful = cl$n_used,
  n_failed = cl$failures,
  notes = list(rejection_rate = function(d) ifelse(
    !is.na(d$exact) & d$exact,
    sprintf("every allocation enumerated; smallest attainable p = %.4f", d$min_p),
    ""
  ))
)

# ---- Negative-binomial option for counts (#62) -------------------------------------
# The Poisson rows of this study reproduce the count study exactly, so only
# the negative-binomial rows are added.

nb_all <- read_study("count-validation", "nb-performance.csv")
nb_info <- read_study("count-validation", "nb-run-information.csv")
nb_run <- stats::setNames(as.list(nb_info$value), nb_info$item)
nb <- nb_all[nb_all$model == "negative_binomial", ]
nb_method <- c(
  hc3 = "fit_solomon_glm(family = \"negative_binomial\"), HC3",
  model_based = "fit_solomon_glm(family = \"negative_binomial\"), model-based",
  marginal_delta = "marginal_solomon() on the NB2 fit, delta method (HC3)"
)
nb_long <- long_measures(
  nb,
  study = "negative-binomial",
  design = sprintf("n per cell=%d; control rate=%s; overdispersion=%s; pretest log-rate=%s; pattern=%s",
                   nb$n, nb$control_rate, nb$alpha, nb$bX, nb$pattern),
  method = unname(nb_method[nb$method]),
  estimand = sprintf("%s (%s)", nb$contrast, co_scale[nb$scale]),
  null_effect = abs(nb$true_value) < 1e-8,
  measures = list(
    bias = c(value = "bias", mcse = "bias_mcse"),
    empirical_se = c(value = "empse", mcse = "empse_mcse"),
    relative_se_error_pct = c(value = "relerr", mcse = "relerr_mcse"),
    coverage = c(value = "coverage", mcse = "coverage_mcse"),
    rejection_rate = c(value = "rejection", mcse = "rejection_mcse")
  ),
  n_successful = nb$n_used,
  n_failed = nb$fit_failures
)

# ---- Marginal contrasts from clustered fits (#64) ---------------------------------

cm <- read_study("cluster-marginal-validation", "performance.csv")
cm_info <- read_study("cluster-marginal-validation", "run-information.csv")
cm_run <- stats::setNames(as.list(cm_info$value), cm_info$item)
cm_method <- c(
  normal = "marginal_solomon() on a CR2 fit, delta method, normal reference",
  satterthwaite = "marginal_solomon() on a CR2 fit, delta method, Satterthwaite t",
  cluster_summary = "Cluster-level summaries, separate-variances t (Hayes & Moulton, 2017)"
)
cm_scale <- c(difference = "risk difference", ratio = "log risk ratio", odds_ratio = "log odds ratio")
cm_long <- long_measures(
  cm,
  study = "cluster-marginal",
  design = sprintf("design=%s; allocation=%s; ICC=%s; pattern=%s",
                   cl_design_label[cm$design], cm$allocation, cm$icc, cm$pattern),
  method = unname(cm_method[cm$method]),
  estimand = sprintf("%s (%s)", cm$contrast, cm_scale[cm$scale]),
  null_effect = abs(cm$true_value) < 1e-8,
  measures = list(
    bias = c(value = "bias", mcse = "bias_mcse"),
    empirical_se = c(value = "empse", mcse = NA),
    relative_se_error_pct = c(value = "relerr", mcse = "relerr_mcse"),
    coverage = c(value = "coverage", mcse = "coverage_mcse"),
    rejection_rate = c(value = "rejection", mcse = "rejection_mcse")
  ),
  n_successful = cm$n_used,
  n_failed = cm$fit_failures
)

benchmarks <- rbind(ml_long, pw_long, pl_long, bi_long, bi_c_long, bi_h_long, co_long, cl_long, nb_long,
                    cm_long)
numeric_cols <- vapply(benchmarks, is.numeric, logical(1))
benchmarks[numeric_cols] <- lapply(benchmarks[numeric_cols], function(v) signif(v, 6))

# ---- One row per study -------------------------------------------------------------

site <- "https://juhalt.github.io/solomonR/articles"
issue <- function(n) sprintf("https://github.com/JUhalt/solomonR/issues/%d", n)

studies <- data.frame(
  study = c("ml-inference", "power-simulation", "plan-resimulation", "binary-outcomes",
            "count-outcomes", "clustered-designs", "negative-binomial", "cluster-marginal"),
  title = c("Inference for fit_solomon_ml()", "Rejection rates from power_solomon()",
            "Designs from plan_solomon()", "Binary outcomes: marginal_solomon()",
            "Count outcomes: Poisson fits and marginal_solomon()",
            "Clustered designs: cluster-level randomization inference",
            "Count outcomes: the negative-binomial option",
            "Clustered designs: marginal risk contrasts"),
  issues = c("#10; #22", "#18", "#24", "#43", "#44", "#19", "#62", "#64"),
  protocol = c(issue(10), issue(18), issue(24), issue(43), issue(44), issue(19), issue(62), issue(64)),
  article = c(file.path(site, "ml-validation.html"), file.path(site, "power-validation.html"),
              file.path(site, "plan-validation.html"), file.path(site, "binary-validation.html"),
              file.path(site, "count-validation.html"), file.path(site, "cluster-validation.html"),
              file.path(site, "count-validation.html#the-negative-binomial-option"),
              file.path(site, "cluster-marginal-validation.html")),
  scenarios = c(length(unique(ml$scenario)), length(unique(pw$scenario)), nrow(pl),
                length(unique(bi$scenario)), length(unique(co$scenario)), length(unique(cl$scenario)),
                length(unique(nb$scenario)), length(unique(cm$scenario))),
  replications = c(
    format(ml_run$nsim),
    sprintf("%d under the complete null; %d elsewhere", pw_run$sims_null, pw_run$sims_alternative),
    sprintf("%d per planned design", pl_run$sims),
    sprintf("%s per scenario; %s bootstrap resamples", bi_run$replications, bi_run$bootstrap_R),
    sprintf("%s per scenario", co_run$replications),
    sprintf("%s per scenario; 999 permutations per test, or every allocation when there are at most 999",
            cl_run$replications),
    sprintf("%s per scenario (the datasets of the count study)", nb_run$replications),
    sprintf("%s per scenario", cm_run$replications)
  ),
  methods = c(paste(unique(ml$method), collapse = "; "), paste(unique(pw$test), collapse = "; "),
              "plan_solomon() analytic plans; GLM (HC3, t)",
              paste(c(unname(bi_method), "fit_solomon_glm(family = binomial())", "fisher_solomon()"), collapse = "; "),
              paste(unname(co_method), collapse = "; "),
              paste(unname(cl_method), collapse = "; "),
              paste(unname(nb_method), collapse = "; "),
              paste(unname(cm_method), collapse = "; ")),
  estimands = c(paste(unique(ml$contrast), collapse = "; "), paste(unique(pw$estimand), collapse = "; "),
                paste(unique(pl$estimand), collapse = "; "),
                "Solomon contrasts as risk differences, risk ratios, and odds ratios",
                "Solomon contrasts as rate differences and rate ratios",
                "Type I error and power for the Solomon contrasts in cluster-randomized designs",
                "Solomon contrasts as rate differences and rate ratios",
                "Marginal Solomon contrasts as risk differences, risk ratios, and odds ratios in cluster-randomized designs"),
  package_commit = c(ml_run$git_commit, pw_run$git_commit, pl_run$git_commit, substr(bi_run$commit, 1, 7),
                     substr(co_run$commit, 1, 7), substr(cl_run$commit, 1, 7), substr(nb_run$commit, 1, 7),
                     substr(cm_run$commit, 1, 7)),
  r_version = c(ml_run$r_version, pw_run$r_version, pl_run$r_version, sub("R version ([0-9.]+).*", "\\1", bi_run$R_version),
                sub("R version ([0-9.]+).*", "\\1", co_run$R_version),
                sub("R version ([0-9.]+).*", "\\1", cl_run$R_version),
                sub("R version ([0-9.]+).*", "\\1", nb_run$R_version),
                sub("R version ([0-9.]+).*", "\\1", cm_run$R_version)),
  started = c(ml_run$started, pw_run$started, pl_run$started, sub(" UTC", "", bi_run$started),
              sub(" UTC", "", co_run$started), sub(" UTC", "", cl_run$started),
              sub(" UTC", "", nb_run$started), sub(" UTC", "", cm_run$started)),
  finished = c(ml_run$finished, pw_run$finished, pl_run$finished, sub(" UTC", "", bi_run$finished),
               sub(" UTC", "", co_run$finished), sub(" UTC", "", cl_run$finished),
               sub(" UTC", "", nb_run$finished), sub(" UTC", "", cm_run$finished)),
  failed_fits = c(sum(ml$n_failed[ml$contrast == ml$contrast[1]]),
                  sum(pw$failures[pw$test == pw$test[1] & pw$estimand == pw$estimand[1]]),
                  sum(pl$failures),
                  sum(unique(bi[, c("scenario", "fit_failures")])$fit_failures),
                  sum(unique(co[, c("scenario", "fit_failures")])$fit_failures),
                  sum(unique(cl[, c("scenario", "rep_errors")])$rep_errors),
                  sum(unique(nb[, c("scenario", "fit_failures")])$fit_failures),
                  sum(unique(cm[, c("scenario", "fit_failures")])$fit_failures)),
  stringsAsFactors = FALSE
)

# ---- Historical Tests A-I: replication of published error rates (#51) --------------
# Every condition is a complete null, so each rate is a Type I error rate.

hc <- read_study("classic-validation", "performance.csv")
hc_info <- read_study("classic-validation", "run-information.csv")
hc_run <- stats::setNames(as.list(hc_info$value), hc_info$item)
hc_measure <- c(A = "Test A reached and rejects", D = "Test D reached and rejects",
                E = "Test E reached and rejects", H = "Test H reached and rejects",
                I = "Test I reached and rejects", any = "any rejection (experiment-wise)",
                decisive = "Test A, D, or I rejects (1990 amendment)")
hc_long <- data.frame(
  study = "historical-tests",
  scenario = hc$condition,
  design = sprintf("distribution=%s; n per group=%d; pretest-posttest r=%s", hc$dist, hc$n, hc$r),
  method = sprintf("fit_solomon_classic(flow = \"%s\"%s), Test I %s", hc$flow,
                   ifelse(hc$allocation == "none", "", sprintf(", alpha_allocation = \"%s\"", hc$allocation)),
                   sub("_", "-", hc$criterion)),
  estimand = unname(hc_measure[hc$measure]),
  null_effect = TRUE,
  measure = "rejection_rate",
  value = signif(hc$rate, 6),
  mcse = signif(hc$mcse, 6),
  n_successful = hc$replications - hc$failures,
  n_failed = hc$failures,
  note = "",
  stringsAsFactors = FALSE
)
benchmarks <- rbind(benchmarks, hc_long)
studies <- rbind(studies, data.frame(
  study = "historical-tests",
  title = "Historical Tests A-I: replication of published error rates",
  issues = "#50; #51",
  protocol = issue(51),
  article = file.path(site, "classic-validation.html"),
  scenarios = length(unique(hc$condition)),
  replications = sprintf("%s per condition", hc_run$replications),
  methods = "fit_solomon_classic(), 1988, 1990, and 1995 flows and Sawilowsky's (1996) alpha allocations; Test I one-tailed and two-tailed",
  estimands = "Conditional and experiment-wise Type I error rates of the historical sequence",
  package_commit = substr(hc_run$commit, 1, 7),
  r_version = sub("R version ([0-9.]+).*", "\\1", hc_run$R_version),
  started = sub(" UTC", "", hc_run$started),
  finished = sub(" UTC", "", hc_run$finished),
  failed_fits = sum(unique(hc[, c("condition", "failures")])$failures),
  stringsAsFactors = FALSE
))

# ---- Measurement invariance criteria for latent contrasts (#55) --------------------
# Rejection rates of each criterion at each step, and the bias and coverage of the
# latent sensitization contrast under the scalar and partial models.

iv <- read_study("invariance-validation", "performance.csv")
iv_info <- read_study("invariance-validation", "run-information.csv")
iv_run <- stats::setNames(as.list(iv_info$value), iv_info$item)
iv_pattern <- c("no noninvariance", "intercept +0.3 in the pretested groups",
                "intercept +0.6 in the pretested groups", "intercept +0.6 in U0 only",
                "loading -0.3 in the pretested groups")
iv_method <- c(chisq = "invariance_solomon(), scaled chi-square difference (alpha = .05)",
               chen = "invariance_solomon(), change in fit (Chen, 2007)",
               both = "invariance_solomon(), both criteria",
               scalar_model = "fit_solomon_sem_latent(), scalar model",
               partial_model = "fit_solomon_sem_latent(), last intercept freed")
iv_estimand <- c(reject_metric = "Rejection of metric invariance",
                 reject_scalar = "Rejection of scalar invariance",
                 sens_bias = "Pretest x Treatment (latent)",
                 sens_coverage = "Pretest x Treatment (latent)")
iv_measure <- c(reject_metric = "rejection_rate", reject_scalar = "rejection_rate",
                sens_bias = "bias", sens_coverage = "coverage")
# A rejection is correct only for the step the pattern makes noninvariant.
iv_null <- ifelse(iv$measure == "reject_metric", iv$pattern != 5,
                  ifelse(iv$measure == "reject_scalar", iv$pattern %in% c(1, 5), FALSE))
iv_long <- data.frame(
  study = "invariance-criteria",
  scenario = iv$scenario,
  design = sprintf("indicators=%d; n per group=%d; pattern=%s", iv$k, iv$n, iv_pattern[iv$pattern]),
  method = unname(iv_method[iv$criterion]),
  estimand = unname(iv_estimand[iv$measure]),
  null_effect = iv_null | iv$measure %in% c("sens_bias", "sens_coverage"),
  measure = unname(iv_measure[iv$measure]),
  value = signif(iv$value, 6),
  mcse = signif(iv$mcse, 6),
  n_successful = iv$replications - iv$failures,
  n_failed = iv$failures,
  note = "",
  stringsAsFactors = FALSE
)
benchmarks <- rbind(benchmarks, iv_long)
studies <- rbind(studies, data.frame(
  study = "invariance-criteria",
  title = "Latent contrasts: measurement-invariance criteria",
  issues = "#55",
  protocol = issue(55),
  article = file.path(site, "invariance-validation.html"),
  scenarios = length(unique(iv$scenario)),
  replications = sprintf("%s per scenario", iv_run$replications),
  methods = paste(unname(iv_method), collapse = "; "),
  estimands = "False rejection and detection of metric and scalar noninvariance; bias and coverage of the latent sensitization contrast",
  package_commit = substr(iv_run$commit, 1, 7),
  r_version = sub("R version ([0-9.]+).*", "\\1", iv_run$R_version),
  started = sub(" UTC", "", iv_run$started),
  finished = sub(" UTC", "", iv_run$finished),
  failed_fits = sum(unique(iv[, c("scenario", "failures")])$failures),
  stringsAsFactors = FALSE
))

# ---- Missing posttests: multiple imputation and offsets (#82) --------------------
# Bias, coverage, and rejection of the four Solomon contrasts for the
# complete-case analysis, MI under missing at random, and MI with the true
# offsets.

mi <- read_study("mi-validation", "performance.csv")
mi_info <- read_study("mi-validation", "run-information.csv")
mi_run <- stats::setNames(as.list(mi_info$value), mi_info$item)
mi_offsets <- c(A = "none (missing at random)", B = "-0.5 SD in all groups",
                C = "-0.5 SD in the treatment groups", D = "-0.5 SD in the pretested treatment group")
mi_method <- c(complete_case = "fit_solomon_glm() on complete cases, HC3",
               mi_mar = "fit_solomon_mi(delta = 0), m = 100",
               mi_true = "fit_solomon_mi(delta = true offsets), m = 100")
mi_design <- sprintf("n per group=%d; missing=%s; offsets=%s", mi$n, mi$missing,
                     mi_offsets[mi$offsets])
mi_long <- long_measures(
  mi, "missing-posttests", mi_design, unname(mi_method[mi$method]), mi$contrast,
  abs(mi$true_value) < 1e-8,
  list(bias = c(value = "bias", mcse = "bias_mcse"),
       coverage = c(value = "coverage", mcse = "coverage_mcse"),
       rejection_rate = c(value = "rejection", mcse = "rejection_mcse"),
       relative_se_error = c(value = "relerr", mcse = "relerr_mcse")),
  mi$replications - mi$failures, mi$failures
)
benchmarks <- rbind(benchmarks, mi_long)
studies <- rbind(studies, data.frame(
  study = "missing-posttests",
  title = "Missing posttests: multiple imputation with offsets",
  issues = "#82",
  protocol = issue(82),
  article = file.path(site, "mi-validation.html"),
  scenarios = length(unique(mi$scenario)),
  replications = sprintf("%s per scenario", mi_run$replications),
  methods = paste(unname(mi_method), collapse = "; "),
  estimands = "Solomon contrasts on the means of all randomized participants, with missing posttests shifted by known offsets",
  package_commit = substr(mi_run$commit, 1, 7),
  r_version = sub("R version ([0-9.]+).*", "\\1", mi_run$R_version),
  started = sub(" UTC", "", mi_run$started),
  finished = sub(" UTC", "", mi_run$finished),
  failed_fits = sum(unique(mi[, c("scenario", "method", "contrast", "failures")])$failures),
  stringsAsFactors = FALSE
))

# ---- Longitudinal designs: fit_solomon_mmrm() (#57) --------------------------------
# Bias, coverage, and rejection of the Solomon contrasts at three occasions and
# of the change in sensitization, under monotone dropout missing at random.

mm <- read_study("mmrm-validation", "performance.csv")
mm_info <- read_study("mmrm-validation", "run-information.csv")
mm_run <- stats::setNames(as.list(mm_info$value), mm_info$item)
mm_method <- c(mmrm_kr = "fit_solomon_mmrm(), Kenward-Roger",
               mmrm_satterthwaite = "fit_solomon_mmrm(), Satterthwaite",
               mmrm_normal = "fit_solomon_mmrm() estimates, normal reference",
               complete_case = "fit_solomon_glm() per occasion on complete cases, HC3",
               mmrm_shared_kr = "MMRM with one shared covariance, Kenward-Roger")
mm_design <- sprintf("n per group=%d; dropout=%s; sensitization=%s", mm$n, mm$dropout,
                     mm$sensitization)
mm_long <- long_measures(
  mm, "longitudinal-mmrm", mm_design, unname(mm_method[mm$method]), mm$estimand,
  abs(mm$true_value) < 1e-8,
  list(bias = c(value = "bias", mcse = "bias_mcse"),
       coverage = c(value = "coverage", mcse = "coverage_mcse"),
       rejection_rate = c(value = "rejection", mcse = "rejection_mcse"),
       relative_se_error = c(value = "relerr", mcse = "relerr_mcse")),
  mm$replications - mm$failures, mm$failures
)
benchmarks <- rbind(benchmarks, mm_long)
studies <- rbind(studies, data.frame(
  study = "longitudinal-mmrm",
  title = "Longitudinal designs: mixed model for repeated measures",
  issues = "#57",
  protocol = issue(57),
  article = file.path(site, "mmrm-validation.html"),
  scenarios = length(unique(mm$scenario)),
  replications = sprintf("%s per scenario", mm_run$replications),
  methods = paste(unname(mm_method), collapse = "; "),
  estimands = "Solomon contrasts at each of three occasions and the change in sensitization, under monotone dropout missing at random",
  package_commit = substr(mm_run$commit, 1, 7),
  r_version = sub("R version ([0-9.]+).*", "\\1", mm_run$R_version),
  started = sub(" UTC", "", mm_run$started),
  finished = sub(" UTC", "", mm_run$finished),
  failed_fits = sum(unique(mm[, c("scenario", "method", "estimand", "failures")])$failures),
  stringsAsFactors = FALSE
))

# ---- Designs with several treatments: fit_solomon_glm(control = ) (#45) ------------
# Type I error of the omnibus tests, familywise error of the Holm-adjusted
# comparisons, bias, and coverage with two or three treatments, beside the
# overlapping four-group analyses and the tests of Steyn's (2009) sequence.

ng <- read_study("ngroup-validation", "performance.csv")
ng_info <- read_study("ngroup-validation", "run-information.csv")
ng_run <- stats::setNames(as.list(ng_info$value), ng_info$item)
ng_method <- c(M1 = "fit_solomon_glm(control = ), pretest-adjusted, HC3",
               M2 = "fit_solomon_glm(control = ), posttests only, HC3",
               M3 = "fit_solomon_glm(control = ), posttests only, conventional",
               M4 = "Overlapping four-group ANOVAs, unadjusted",
               M5 = "Tests of Steyn's (2009) sequence, Scheffe post hoc tests",
               M5h = "Tests of Steyn's (2009) sequence, Holm-adjusted pairwise t tests")
ng_estimand <- ifelse(is.na(ng$contrast), "Sequence outcome", ng$contrast)
ng_has_comparison <- !is.na(ng$comparison) & nzchar(ng$comparison)
ng_estimand[ng_has_comparison] <- paste0(ng_estimand[ng_has_comparison], ": ",
                                         ng$comparison[ng_has_comparison])
ng_long <- data.frame(
  study = "several-treatments",
  scenario = ng$scenario,
  design = sprintf("treatments=%d; n per group=%s; rho=%s; spread=%s; effects=%s",
                   ng$k, ng$n, ng$rho, ng$spread, ng$effects),
  method = unname(ng_method[ng$method]),
  estimand = ng_estimand,
  null_effect = abs(ng$true_value) < 1e-12,
  measure = ng$measure,
  value = ng$estimate,
  mcse = ng$mcse,
  n_successful = ng$reps,
  n_failed = 0L,
  note = ifelse(is.na(ng$true_value),
                "An outcome of Steyn's sequence, as the protocol defined it; no single null hypothesis", ""),
  stringsAsFactors = FALSE
)
benchmarks <- rbind(benchmarks, ng_long)
studies <- rbind(studies, data.frame(
  study = "several-treatments",
  title = "Designs with several treatments: the joint model",
  issues = "#45",
  protocol = issue(45),
  article = file.path(site, "ngroup-validation.html"),
  scenarios = length(unique(ng$scenario)),
  replications = sprintf("%s per scenario", ng_run$replications_per_scenario),
  methods = paste(unname(ng_method), collapse = "; "),
  estimands = "Solomon contrasts of each treatment against the control and of every pair of conditions, omnibus tests, and Holm families, with two or three treatments",
  package_commit = sprintf("%s (replications); %s (agreement check)",
                           substr(ng_run$simulation_commit, 1, 7),
                           substr(ng_run$agreement_commit, 1, 7)),
  r_version = sub("R version ([0-9.]+).*", "\\1", ng_run$R_version),
  started = sub(" UTC", "", ng_run$started),
  finished = sub(" UTC", "", ng_run$finished),
  failed_fits = 0L,
  stringsAsFactors = FALSE
))

# ---- Pretested participants without a pretest: missing_pretest (#142) --------------
# The study's own table has 359,720 rows. Here are the bias and the coverage
# (the measures that its rules judge) of the contrasts that involve a
# pretest, for what a user of the package can choose, "indicator", "drop",
# or no pretest, and for the complete pretests that they are compared with,
# at the center that the rules use (and at the observed center in block S,
# where the two centers are compared), and the rejection rates of the check
# of the arms. The weighted forms and mean imputation, which the package
# does not offer, and every other measure are in the study's
# performance.csv.gz only. A binary outcome has the bootstrap interval where
# the study computed one (the rules' choice) and the delta method elsewhere.

mp <- utils::read.csv(gzfile(file.path("missing-pretest-validation", "performance.csv.gz")), stringsAsFactors = FALSE)
mp_failures <- read_study("missing-pretest-validation", "failures.csv")
mp_scenarios <- read_study("missing-pretest-validation", "scenarios.csv")
mp_info <- read_study("missing-pretest-validation", "run-information.csv")
mp_run <- stats::setNames(as.list(mp_info$value), mp_info$item)
mp_method <- c(REF = "fit_solomon_glm() with every pretest, before any was removed",
               O5 = "fit_solomon_glm(missing_pretest = \"indicator\")",
               O1 = "fit_solomon_glm(missing_pretest = \"drop\")",
               O2 = "fit_solomon_glm() without the pretest")
mp_arm <- mp[mp$method == "arm check" & mp$contrast == "Welch t test", ]
mp <- mp[mp$method %in% names(mp_method) & mp$measure %in% c("bias", "coverage") &
           mp$contrast != "Treatment | unpretested" & (mp$center == "A" | mp$block == "S"), ]
mp_inference <- ifelse(mp$block == "B", ifelse(mp$method %in% c("REF", "O5"), "bootstrap", "delta"),
                       ifelse(mp$block == "C", "delta", "fit"))
mp <- mp[mp$inference == mp_inference, ]
mp_at <- function(d) mp_scenarios[match(d$scenario, mp_scenarios$scenario), ]
mp_loss <- c(MCAR = "at random", MAR = "by a recorded covariate", P1 = "by the pretest",
             L = "by an attribute the pretest measures", PY = "by the posttest's residual",
             R = "at random, twice the rate in the treated arm",
             P1T = "by the pretest in the control arm, at random in the treated arm")
mp_posttests <- c(none = "none", S1 = "by baseline", S2 = "by baseline, pretested groups only")
mp_design <- function(s) {
  sprintf("outcome=%s; treatments=%d; n per group=%d; %spretests lost=%s %s; posttests lost=%s; effects=%s",
          s$outcome, s$k - 1L, s$n, ifelse(is.na(s$r), "", sprintf("r=%s; ", s$r)), s$share, mp_loss[s$mech], mp_posttests[s$post],
          c(null = "none", nonnull = "constant", H = "treatment effect varies with the baseline")[s$effects])
}
mp_scale <- c(B.difference = "risk difference", B.ratio = "log risk ratio",
              C.difference = "rate difference", C.ratio = "log rate ratio")
mp_unit <- unname(mp_scale[paste(mp$block, mp$scale, sep = ".")])
mp_estimand <- paste0(mp$contrast, ifelse(nzchar(mp$comparison), paste0(": ", mp$comparison), ""),
                      ifelse(is.na(mp_unit), "", paste0(" (", mp_unit, ")")))
mp_key <- function(d) paste(d$scenario, d$method, d$inference, d$scale, d$center, d$comparison, d$contrast, sep = "\r")
mp_failed <- mp_failures[match(mp_key(mp), mp_key(mp_failures)), ]
mp_effects <- mp_at(mp)$effects
mp_outside <- mp$block == "C" & mp$method == "O5" & mp_failed$failed > 0
# Every method is measured on the replications that the complete data have
# too. In scenario 427 the interval of the complete data was withheld in one
# replication where that of "indicator" was not. Every other replication is
# counted: successful, failed, or without a standard error (exactly one
# participant kept), which leaves it out of the coverage only.
mp_unpaired <- as.integer(mp_run$reps) - mp$n_success - mp_failed$failed - ifelse(mp$measure == "coverage", mp_failed$one, 0L)
stopifnot(!anyNA(mp_failed$failed), !anyNA(mp_design(mp_scenarios)), !grepl("error", mp_failures$statuses), sum(mp_outside) == 32L,
          all(mp_unpaired == ifelse(mp$scenario == 427 & mp$method == "O5", 1L, 0L)), !any(mp_unpaired > 0 & mp_failed$one > 0))
mp_long <- data.frame(
  study = "missing-pretests",
  scenario = mp$scenario,
  design = mp_design(mp_at(mp)),
  method = paste0(mp_method[mp$method],
                  ifelse(mp$inference == "bootstrap", ", marginal_solomon(), cell-stratified bootstrap",
                         ifelse(mp$inference == "delta", ", marginal_solomon(), delta method (HC3)", "")),
                  ifelse(mp$center == "B", ", pretest_center = \"observed\"", "")),
  estimand = mp_estimand,
  null_effect = mp_effects == "null" |
    (mp_effects == "H" & mp$contrast %in% c("Pretest x Treatment", "Pretest effect | control", "Pretest effect | treated", "Pretest main effect")),
  measure = mp$measure,
  value = mp$estimate,
  mcse = mp$mcse,
  n_successful = mp$n_success,
  n_failed = mp_failed$failed,
  note = ifelse(mp_outside, "failures: exactly one participant kept, which the protocol does not count as a failure (deviations.csv)",
                ifelse(mp_failed$one > 0, sprintf("replications with exactly one participant kept, where no HC3 standard error exists, not counted as failures: %d", mp_failed$one),
                       ifelse(mp_unpaired > 0, sprintf("replications left out because the interval of the complete pretests was withheld, not counted as failures: %d", mp_unpaired), ""))),
  stringsAsFactors = FALSE
)
mp_s <- mp_at(mp_arm)
mp_arm_long <- data.frame(
  study = "missing-pretests",
  scenario = mp_arm$scenario,
  design = mp_design(mp_s),
  method = "check_solomon_missing(), check of the arms (Welch's t test)",
  estimand = paste("Mean observed pretest:", mp_arm$comparison),
  null_effect = mp_s$mech != "P1T",
  measure = "rejection_rate",
  value = mp_arm$estimate,
  mcse = mp_arm$mcse,
  n_successful = mp_arm$n_success,
  n_failed = as.integer(mp_run$reps) - mp_arm$n_success,
  note = ifelse(mp_s$mech == "P1T", "the loss of pretests depends on the arm: power", ""),
  stringsAsFactors = FALSE
)
mp_long <- rbind(mp_long, mp_arm_long)
mp_long[c("value", "mcse")] <- lapply(mp_long[c("value", "mcse")], signif, digits = 6)
rownames(mp_long) <- NULL
benchmarks <- rbind(benchmarks, mp_long)
mp_time <- function(x) sub("T", " ", substr(x, 1, 19))
studies <- rbind(studies, data.frame(
  study = "missing-pretests",
  title = "Missing pretests: keeping or dropping the participants",
  issues = "#142",
  protocol = issue(142),
  article = file.path(site, "missing-pretest-validation.html"),
  scenarios = nrow(mp_scenarios),
  replications = sprintf("%s per scenario; %s bootstrap resamples", mp_run$reps, mp_run$bootstrap_resamples),
  methods = paste(c(unname(mp_method), "Mean imputation at the pretest center, and two weighted forms of \"indicator\" (in the article only)",
                    "check_solomon_missing(), check of the arms"), collapse = "; "),
  estimands = "Solomon contrasts for continuous, binary, and count outcomes and for two treatments, when pretested participants lack a pretest",
  package_commit = substr(mp_run$package_sha, 1, 7),
  r_version = mp_run$r_version,
  started = mp_time(mp_run$started_utc),
  finished = mp_time(mp_run$finished_utc),
  failed_fits = 0L,
  stringsAsFactors = FALSE
))

# ---- Pretest x Treatment when treatment changes who drops out (#143) ---------------
# Every row that the study has for a scenario is here, except the shares of
# failed fits, which are all 0. In the study's files "MA" is the analysis
# with the pretest and "MU" the one without it. A departure is the estimate
# minus the value predicted for it; the note gives that value and says
# whether a rule judges the row. null_effect says whether the quantity is 0
# (the true effect, or the predicted bias I), and for the two tests of who
# was lost whether their null hypothesis is true.

at <- read_study("attrition-validation", "performance.csv")
at_scenarios <- read_study("attrition-validation", "scenarios.csv")
at_failures <- read_study("attrition-validation", "failures.csv")
at_info <- read_study("attrition-validation", "run-information.csv")
at_run <- stats::setNames(as.list(at_info$value), at_info$item)
stopifnot(all(at$estimate[at$measure == "failure_share"] == 0),
          sum(at_failures$count[at_failures$kind %in% c("failed fits (rule D7)", "values not returned")]) == 0)
at <- at[!is.na(at$scenario) & at$measure != "failure_share", ]
for (v in c("method", "center", "occasion", "comparison", "contrast", "interval", "mcse_note")) at[[v]][is.na(at[[v]])] <- ""
at_loss <- c(M0 = "at random in every group", M1 = "by baseline in every group",
             M2 = "control groups by baseline, treated groups at random",
             M3 = "control and treated groups by baseline, in opposite directions",
             M4 = "control groups by baseline, treated groups at random and more often",
             M5 = "pretested control group by baseline, the others at random",
             M6 = "control groups by an attribute the pretest measures, treated groups at random",
             M7 = "control groups by their own posttest, treated groups at random",
             T2a = "control groups by baseline, both treatments at random",
             T2b = "control groups and T1 by baseline, T2 at random")
at_kind <- c(A = "outcome=gaussian; treatments=1", B = "outcome=gaussian; treatments=2",
             C = "outcome=gaussian; treatments=1; occasions=2", D = "outcome=binary; treatments=1")
at_design <- sprintf("%s; n per group=%d; r=%s; posttests lost=%s (%s); effects=%s", at_kind[at$part], at$n, at$rho,
                     at_loss[at$mech], at$mech, c(E0 = "none", E1 = "constant")[at$effects])
at_function <- c(A = "fit_solomon_glm()", B = "fit_solomon_glm(control = )", C = "fit_solomon_mmrm()",
                 D = "marginal_solomon(method = \"delta\")")
at_tests <- c(rejection_rate_loss_by_arm = "Fisher's exact test of loss by arm, pretested groups",
              rejection_rate_equal_shifts = "Wald test of equal selection shifts, pretested groups",
              mean_g = "Completers' pretest means compared (Hedges' g)", sd_g = "Completers' pretest means compared (Hedges' g)")
at_method <- ifelse(at$measure %in% names(at_tests), at_tests[at$measure],
                    paste0(at_function[at$part], ifelse(at$method == "MU", " without the pretest", " with the pretest"),
                           ifelse(at$center == "observed", ", pretest_center = \"observed\"", ""),
                           ifelse(nzchar(at$interval), paste0(", ", at$interval, " interval"), "")))
at_share <- at$measure == "share_I_at_least_0.05_SD"
at_is_I <- at$contrast == "Bias I" | at_share
at_estimand <- ifelse(at_is_I, "Predicted bias I of the adjusted Pretest x Treatment",
                      ifelse(at$measure %in% names(at_tests), "Who was lost, treatment against control", at$contrast))
at_estimand <- paste0(at_estimand, ifelse(nzchar(at$comparison), paste0(": ", at$comparison), ""),
                      ifelse(nzchar(at$occasion), paste0(", occasion ", at$occasion), ""),
                      ifelse(at$part == "D" & !at$measure %in% names(at_tests), " (risk difference)", ""))
at_same <- at$mech %in% c("M0", "M1") | (at$mech == "T2b" & at$comparison == "T1 vs C")
at_null <- ifelse(at_is_I | at$measure %in% c("rejection_rate_equal_shifts", "mean_g", "sd_g"), at_same,
                  ifelse(at$measure == "rejection_rate_loss_by_arm", at$mech != "M4",
                         ifelse(at$measure == "power_E1", FALSE, at$truth == 0)))
# The predicted value of I is 0 exactly where the arms' loss is alike.
at_I <- at[at$contrast == "Bias I" & at$measure == "departure", ]
stopifnot(!anyNA(at_null), !anyNA(at_method), !grepl("NA", at_design), all(at_estimand != ""),
          identical(at_I$target == 0, at_I$mech %in% c("M0", "M1") | (at_I$mech == "T2b" & at_I$comparison == "T1 vs C")))
at_notes <- cbind(ifelse(at$measure == "departure", sprintf("predicted value %s", signif(at$target, 6)), ""),
                  ifelse(grepl("^judged", at$role), sub(" by rule ", " by the protocol's rule ", at$role), ""), at$mcse_note)
at_long <- data.frame(
  study = "attrition",
  scenario = at$scenario,
  design = at_design,
  method = at_method,
  estimand = at_estimand,
  null_effect = at_null,
  measure = at$measure,
  value = at$estimate,
  mcse = at$mcse,
  n_successful = at$n_success,
  n_failed = as.integer(at_run$reps) - at$n_success,
  note = apply(at_notes, 1, function(x) paste(x[nzchar(x)], collapse = "; ")),
  stringsAsFactors = FALSE
)
stopifnot(all(at_long$n_failed == 0L), !anyDuplicated(at_long[c("scenario", "method", "estimand", "measure")]))
at_long[c("value", "mcse")] <- lapply(at_long[c("value", "mcse")], signif, digits = 6)
rownames(at_long) <- NULL
benchmarks <- rbind(benchmarks, at_long)
at_time <- function(x) sub("T", " ", substr(x, 1, 19))
studies <- rbind(studies, data.frame(
  study = "attrition",
  title = "Attrition by treatment arm: the report of Pretest x Treatment",
  issues = "#143",
  protocol = "https://github.com/JUhalt/solomonR/issues/143#issuecomment-7054236914",
  article = file.path(site, "attrition-validation.html"),
  scenarios = nrow(at_scenarios),
  replications = sprintf("%s per scenario", at_run$reps),
  methods = paste("fit_solomon_glm(), HC3, one and two treatments", "fit_solomon_mmrm(), Kenward-Roger",
                  "marginal_solomon(), delta method", "each with and without the pretest",
                  "Two 95% intervals for the predicted bias I of the adjusted Pretest x Treatment", sep = "; "),
  estimands = "Solomon contrasts for continuous, repeated, and binary outcomes, and the predicted bias I, when the treatment changes who drops out",
  package_commit = substr(at_run$package_sha, 1, 7),
  r_version = at_run$r_version,
  started = at_time(at_run$started_utc),
  finished = at_time(at_run$finished_utc),
  failed_fits = 0L,
  stringsAsFactors = FALSE
))

dir.create("validation-evidence", showWarnings = FALSE)
utils::write.csv(studies, file.path("validation-evidence", "studies.csv"), row.names = FALSE)
utils::write.csv(benchmarks, file.path("validation-evidence", "benchmarks.csv"), row.names = FALSE)

cat("studies:", nrow(studies), " benchmark rows:", nrow(benchmarks), "\n")
