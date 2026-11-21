# Summaries for the issue #142 simulation (pretested participants without a
# pretest): the agreement checks, and, in the study run only, the
# performance measures with their Monte Carlo standard errors (MCSEs), the
# pass and decision rules, the failures and warnings, the scenario table,
# and the study's part of run-information.csv.
#
# Sourced by missing-pretest-simulation.R, whose constants, scenario table,
# and layouts it uses; it defines functions only. It is base R, because the
# harness does not load the package in its summary stage
# (tools/sim/contract.R).
#
# What may be reported depends on the run's purpose (protocol, "Order of
# work", step 3, "The timing gate", and "Disclosed runs"). In code-testing
# runs (purpose "test", which includes the smoke mode of
# tools/check-validation-scripts.R) and in the timing gate,
# summarize_missing_pretest() reports the agreement checks and the run
# information only: no performance measure, no decision, and no count of
# failures. It first checks that every status is one that replicate()
# writes, that every replication fills its layout, and that the preflight's
# stops are present and passed, which counts nothing. Outside the study run,
# agreement.csv is aggregated over the scenarios and contrasts, without the
# number of comparisons (a comparison is skipped where a fit failed, so a
# count could stand in for a count of failures) and without the differences
# of agreement check 7's second part (counts of failed resamples).
#
# Sources (APA 7):
# Berger, R. L. (1982). Multiparameter hypothesis testing and acceptance
#   sampling. Technometrics, 24(4), 295-300.
#   https://doi.org/10.1080/00401706.1982.10487790
# Bradley, J. V. (1978). Robustness? British Journal of Mathematical and
#   Statistical Psychology, 31(2), 144-152.
#   https://doi.org/10.1111/j.2044-8317.1978.tb00581.x
# Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#   Scandinavian Journal of Statistics, 6(2), 65-70.
#   https://www.jstor.org/stable/4615733
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086
# Siepe, B. S., Bartos, F., Morris, T. P., Boulesteix, A.-L., Heck, D. W., &
#   Pawel, S. (2024). Simulation studies for methodological research in
#   psychology: A standardized template for planning, preregistration, and
#   reporting. Psychological Methods. Advance online publication.
#   https://doi.org/10.1037/met0000695

# ---- Constants of the rules -----------------------------------------------------------

alpha_test <- 0.05             # the arm check, and every family-wise level
material_coverage <- 0.925     # R2's material tier (Bradley, 1978)
material_margin <- 0.025       # R2's material tier: below REF's by more than this
nominal_coverage <- 0.95
r4_margin <- 0.005             # R4's margin
missing_documented <- 0.01     # the missing-estimate tiers
missing_failure <- 0.05
# The tolerances of R1 (protocol, "Tolerances"): 0.02 outcome SD for
# gaussian contrasts; 0.02 times the control unpretested group's outcome SD
# for risk and rate differences (0.0092 binary, 0.0392 count); 0.02 on the
# log scale for ratios.
tolerance_of <- function(outcome, scale) {
  if (scale == "ratio") return(0.02)
  switch(outcome, gaussian = 0.02, binary = 0.0092, count = 0.0392)
}
# The family sizes the protocol states ("Multiplicity").
family_C <- c(O5 = 6716, O3 = 5516, O5w_O5s = 11032)
family_C3 <- 460

# ---- Inputs ---------------------------------------------------------------------------

# Stops, naming the scenario and the replication, if a status is not one of
# the codes replicate() writes or a replication does not fill its layout. It
# counts nothing.
check_results <- function(results, sc) {
  bad <- which(!results$status %in% status_codes)
  if (length(bad)) {
    i <- bad[[1L]]
    stop("Status ", results$status[i], " in scenario ", results$scenario[i], ", replication ", results$rep[i],
         " is not one of the codes of replicate().", call. = FALSE)
  }
  r <- rle(results$scenario)
  if (anyDuplicated(r$values) || is.unsorted(r$values)) {
    stop("The results are not in the order of scenario and replication.", call. = FALSE)
  }
  n_rows <- vapply(r$values, function(s) length(layout_keys[[s]]), 0L)
  if (any(r$lengths %% n_rows != 0L)) stop("A scenario's results do not fill whole replications.", call. = FALSE)
  invisible(TRUE)
}

# The preflight's stops (plan/preflight.csv, read as text). Every summary
# needs them, and each must have passed.
check_preflight <- function(preflight) {
  if (is.null(preflight) || !all(c("check", "passed", "detail") %in% names(preflight)) || !nrow(preflight)) {
    stop("The preflight's stops (plan/preflight.csv) are missing.", call. = FALSE)
  }
  if (!all(as.logical(preflight$passed))) stop("A preflight stop did not pass.", call. = FALSE)
  preflight
}

# ---- Agreement summary ----------------------------------------------------------------

# The agreement rows on the replications the protocol names: the first 20
# for checks 1, 2, and 6; the first 3 for check 5; task 1 (the plan's task
# size) for checks 3 and 4; and, for check 7, in task 1 of each block B
# scenario, the first 20 replications of each set: those whose kept
# participants share an outcome (the first part, and the second part's
# separation half), and those with one or two kept participants (the drop
# half).
agreement_select <- function(agreement, task1) {
  if (is.null(agreement) || !nrow(agreement)) return(agreement)
  a <- agreement
  n <- substr(a$check, 1L, 1L)
  keep <- (n %in% c("1", "2", "6") & a$rep <= check1_reps) | (n %in% c("3", "4") & a$rep <= task1) |
    (n == "5" & a$rep <= check5_reps)
  sep_set <- n == "7" & (a$check == "7. separation, estimates" | grepl("separation half", a$quantity, fixed = TRUE))
  drop_set <- n == "7" & grepl("drop half", a$quantity, fixed = TRUE)
  first_reps <- function(set) {
    in_task <- set & a$rep <= task1
    out <- rep(FALSE, nrow(a))
    for (s in unique(a$scenario[in_task])) {
      reps <- sort(unique(a$rep[in_task & a$scenario == s]))
      out <- out | (in_task & a$scenario == s & a$rep %in% utils::head(reps, check7_reps))
    }
    out
  }
  keep <- keep | first_reps(sep_set) | first_reps(drop_set)
  a[keep, , drop = FALSE]
}

# agreement.csv. The preflight's stops come first. In the study run, one
# row per scenario, check, method, quantity, scale, and center, with the
# number of comparisons, whether all passed, and the largest difference
# (absolute, or relative for standard errors); outside it, one row per
# check, method, quantity, scale, and center over all scenarios and
# contrasts, with the scenarios in which a comparison failed and no count.
# "Not compared" marks a group in which every comparison was skipped.
agreement_summary <- function(agreement, sc, preflight, study_run) {
  pre <- data.frame(check = paste("preflight:", preflight$check), scenario = NA_integer_, method = "",
                    quantity = "", scale = "", center = "", max_diff = NA_real_, tolerance = NA_real_,
                    passed = as.logical(preflight$passed), comparisons = NA_integer_, detail = preflight$detail,
                    stringsAsFactors = FALSE)
  if (is.null(agreement) || !nrow(agreement)) {
    out <- pre
  } else {
    a <- agreement
    hide <- startsWith(a$check, "7. separation, refits")
    by <- if (study_run) list(a$scenario, a$check, a$method, a$quantity, a$scale, a$center) else
      list(a$check, a$method, a$quantity, a$scale, a$center)
    g <- interaction(by, drop = TRUE, lex.order = TRUE, sep = "\r")
    first <- !duplicated(g)
    idx <- split(seq_len(nrow(a)), g)
    rows <- lapply(idx, function(i) {
      p <- a$passed[i]
      compared <- !is.na(p)
      d <- a$abs_diff[i]
      data.frame(
        check = a$check[i[1]], scenario = if (study_run) a$scenario[i[1]] else NA_integer_,
        method = a$method[i[1]], quantity = a$quantity[i[1]], scale = a$scale[i[1]], center = a$center[i[1]],
        max_diff = if (hide[i[1]] && !study_run) NA_real_ else if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE),
        tolerance = a$tolerance[i[1]],
        passed = if (!any(compared)) NA else all(p[compared]),
        comparisons = if (study_run) sum(compared) else NA_integer_,
        detail = paste(c(if (!any(compared)) "not compared",
                         if (!study_run && any(p %in% FALSE)) paste("failed in scenarios",
                           paste(sort(unique(a$scenario[i][p %in% FALSE])), collapse = " ")),
                         if (hide[i[1]] && !study_run) "differences (counts of failed resamples) shown in the study run only",
                         if (any(a$relative[i])) "difference relative"), collapse = "; "),
        stringsAsFactors = FALSE)
    })
    out <- rbind(pre, do.call(rbind, rows))
  }
  rownames(out) <- NULL
  if (!study_run) out$comparisons <- NULL
  out
}

# ---- Run information ------------------------------------------------------------------

# The study's part of run-information.csv: what the protocol lists that the
# harness does not record itself ("Pinned version"): the versions of
# sandwich, clubSandwich, and withr, from the Version field only; and the
# constants of the rules and checks.
version_of <- function(pkg) {
  v <- suppressWarnings(utils::packageDescription(pkg, fields = "Version"))
  if (is.null(v) || length(v) != 1L || is.na(v)) "not installed" else as.character(v)
}
run_information <- function() {
  data.frame(item = c(
    "sandwich_version", "clubSandwich_version", "withr_version", "bootstrap_resamples", "family_C_O5",
    "family_C_O3", "family_C_O5w_O5s", "family_C3_arm_check", "material_coverage", "material_margin",
    "r4_margin", "missing_documented", "missing_failure", "weight_switch", "check7_limit",
    "study_task_size", "summarize_sha256"),
    value = c(version_of("sandwich"), version_of("clubSandwich"), version_of("withr"), boot_R,
              family_C[["O5"]], family_C[["O3"]], family_C[["O5w_O5s"]], family_C3, material_coverage,
              material_margin, r4_margin, missing_documented, missing_failure, weight_switch, check7_limit,
              study_task_size, sim_sha256_text(file.path(mp_dir, "missing-pretest-summarize.R"))),
    stringsAsFactors = FALSE)
}

# ---- Per-scenario values (study run) ------------------------------------------------------

# The true value of a contrast (protocol, "Estimands and true values"); NA
# for the model scale of blocks B and C, which is described.
truth_of <- function(s, scale, comparison, contrast) {
  i <- match(contrast, contrasts_all)
  if (s$outcome != "gaussian") {
    if (scale == "model") return(NA_real_)
    if (s$effects == "null") return(0)
    return(true_BC[[s$outcome]][[scale]][[if (s$post == "S1") "S1" else "none"]][i])
  }
  if (s$effects == "null") return(0)
  if (s$effects == "H") return(true_gaussian[[if (s$post == "S1") "H_S1" else "H_none"]][i])
  if (s$k == 3L && contrast == contrasts_all[7]) return(true_T_nonnull[["pm"]])
  true_gaussian$nonnull[i]
}

# One scenario's rows as matrices, one row per layout row and one column
# per replication, with O5s added (O5w where r-hat exceeds .6, O5
# elsewhere) and the Wald intervals computed as the package computes them.
scenario_values <- function(results, from, to, s) {
  lay <- layouts[[s$scenario]]
  k <- nrow(lay)
  i <- seq.int(from, to)
  reps <- length(i) %/% k
  if (!identical(results$row[i], rep(seq_len(k), reps))) stop("A scenario's rows are not in the layout's order.", call. = FALSE)
  m <- function(col) matrix(results[[col]][i], k)
  st <- m("status")
  est <- m("estimate")
  se <- m("std_error")
  data_row <- function(contrast, comparison = "") {
    j <- which(lay$method == "data" & lay$contrast == contrast & lay$comparison == comparison)
    if (length(j) != 1L) stop("No data row ", contrast, " ", comparison, ".", call. = FALSE)
    est[j, ]
  }
  r_hat <- data_row("r_hat")
  if (s$outcome == "gaussian") {
    switch_w <- is.finite(r_hat) & r_hat > weight_switch
    a5 <- which(lay$method == "O5" & lay$inference == "fit" & lay$center == "A")
    aw <- which(lay$method == "O5w" & lay$inference == "fit" & lay$center == "A")
    pick <- function(x) { y <- x[a5, , drop = FALSE]; y[, switch_w] <- x[aw, switch_w, drop = FALSE]; y }
    lay <- rbind(lay, transform(lay[a5, ], method = "O5s"))
    st <- rbind(st, pick(st))
    est <- rbind(est, pick(est))
    se <- rbind(se, pick(se))
  }
  # Degrees of freedom: the fit's residual df on the identity link (O5s
  # takes those of the form it took), and the normal distribution
  # otherwise.
  df <- matrix(Inf, nrow(lay), reps)
  if (s$outcome == "gaussian") {
    for (mth in c("REF", "O1", "O5", "O2", "O3", "O5w")) df[lay$method == mth, ] <- rep(data_row("df", mth), each = sum(lay$method == mth))
    d5 <- data_row("df", "O5")
    dw <- data_row("df", "O5w")
    df[lay$method == "O5s", ] <- rep(ifelse(switch_w, dw, d5), each = sum(lay$method == "O5s"))
  }
  q <- ifelse(is.finite(df), stats::qt(0.975, pmax(df, 1e-8)), stats::qnorm(0.975))
  lo <- est - q * se
  hi <- est + q * se
  boot <- which(lay$inference == "bootstrap")
  if (length(boot)) {
    key <- function(x) paste(x$method, x$scale, x$comparison, x$contrast)
    low <- which(lay$inference == "bootstrap_low")
    high <- which(lay$inference == "bootstrap_high")
    lo[boot, ] <- est[low[match(key(lay[boot, ]), key(lay[low, ]))], ]
    hi[boot, ] <- est[high[match(key(lay[boot, ]), key(lay[high, ]))], ]
  }
  list(lay = lay, status = st, estimate = est, std_error = se, lo = lo, hi = hi, reps = reps, data_row = data_row)
}

# Jackknife MCSE (Efron & Stein, 1981, as #116 uses it) of a statistic
# from its leave-one-out values.
jackknife_se <- function(loo) {
  n <- length(loo)
  if (n < 2L || anyNA(loo)) return(NA_real_)
  sqrt((n - 1) / n * sum((loo - mean(loo))^2))
}

perf_row <- function(s, key, measure, estimate, mcse, n, note = "") {
  data.frame(scenario = s$scenario, block = s$block, method = key$method, inference = key$inference,
             scale = key$scale, center = key$center, comparison = key$comparison, contrast = key$contrast,
             measure = measure, estimate = as.numeric(estimate), mcse = as.numeric(mcse),
             mcse_note = if (is.finite(mcse) && mcse > 0) note else paste(c(note, "MCSE not above 0 or not defined"), collapse = if (nzchar(note)) "; " else ""),
             n_success = as.integer(n), stringsAsFactors = FALSE)
}

# The measures of one method row against its truth and REF's row
# (protocol, "Performance measures"; Morris et al., 2019, Table 6).
row_measures <- function(s, key, v, j, jr, theta, judged_one) {
  st <- v$status[j, ]
  ok_m <- st %in% c(status_codes[["ok"]], status_codes[["one"]])
  ok_r <- if (length(jr)) v$status[jr, ] %in% status_codes[["ok"]] else rep(TRUE, length(st))
  ub <- ok_m & ok_r & is.finite(v$estimate[j, ])
  us <- ub & st == status_codes[["ok"]]
  est <- v$estimate[j, ]
  out <- list()
  n <- sum(ub)
  if (n >= 2L) {
    e <- est[ub]
    if (is.finite(theta)) out$bias <- perf_row(s, key, "bias", mean(e - theta), stats::sd(e) / sqrt(n), n)
    if (length(jr) && key$method != "REF") {
      dd <- e - v$estimate[jr, ub]
      out$paired <- perf_row(s, key, "paired_bias", mean(dd), stats::sd(dd) / sqrt(n), n)
    }
    out$empse <- perf_row(s, key, "empirical_se", stats::sd(e), stats::sd(e) / sqrt(2 * (n - 1)), n)
  }
  ns <- sum(us)
  if (ns >= 2L) {
    e <- est[us]
    se <- v$std_error[j, us]
    ms <- sqrt(mean(se^2))
    loo_ms <- sqrt((sum(se^2) - se^2) / (ns - 1))
    sx <- sum(e); sxx <- sum(e^2)
    loo_sd <- sqrt(pmax(((sxx - e^2) - (sx - e)^2 / (ns - 1)) / (ns - 2), 0))
    out$modse <- perf_row(s, key, "model_se", ms, jackknife_se(loo_ms), ns, "jackknife MCSE")
    if (ns >= 3L) {
      out$relerr <- perf_row(s, key, "model_se_relative_error", 100 * (ms / stats::sd(e) - 1),
                             jackknife_se(100 * (loo_ms / loo_sd - 1)), ns, "jackknife MCSE")
    }
    if (is.finite(theta)) {
      cov <- v$lo[j, us] <= theta & theta <= v$hi[j, us]
      cc <- mean(cov)
      out$cov <- perf_row(s, key, "coverage", cc, sqrt(cc * (1 - cc) / ns), ns)
      if (length(jr) && key$method != "REF") {
        cr <- v$lo[jr, us] <= theta & theta <= v$hi[jr, us]
        dd <- cov - cr
        out$pcd <- perf_row(s, key, "paired_coverage_difference", mean(dd), stats::sd(dd) / sqrt(ns), ns)
      }
      if (theta == 0) {
        rr <- 1 - cc
        out$rej <- perf_row(s, key, "rejection_rate", rr, sqrt(rr * (1 - rr) / ns), ns)
        below <- mean(v$hi[j, us] < 0)
        above <- mean(v$lo[j, us] > 0)
        out$below <- perf_row(s, key, "rejection_below", below, sqrt(below * (1 - below) / ns), ns)
        out$above <- perf_row(s, key, "rejection_above", above, sqrt(above * (1 - above) / ns), ns)
      } else {
        pw <- mean(v$lo[j, us] > 0 | v$hi[j, us] < 0)
        out$power <- perf_row(s, key, "power", pw, sqrt(pw * (1 - pw) / ns), ns, "described")
      }
    }
  }
  # Replications with exactly one kept participant whose standard error the
  # HC3 rule of #173 makes NA, left out of the measures that need a standard
  # error and reported beside them.
  if (judged_one) out$one <- perf_row(s, key, "replications_exactly_one_kept", sum(st == status_codes[["one"]]),
                                      NA, length(st), "a count")
  out$failed <- perf_row(s, key, "failure_share", mean(!ok_m), NA, length(st), "share of replications in which the method failed")
  do.call(rbind, unname(out))
}

# Relative precision (protocol, aim A3): the ratio of the comparator's
# empirical variance to the method's, over the replications in which both
# succeeded, with the MCSE of Morris et al. (2019, Table 6),
# 2 ratio sqrt((1 - rho^2) / (n - 1)).
precision_rows <- function(s, v) {
  lay <- v$lay
  comps <- if (s$outcome == "gaussian") c("O1", "O2", "O5w") else c("O1", "O2")
  methods <- setdiff(unique(lay$method), c("data"))
  out <- list()
  base <- lay$method %in% methods & !grepl("^bootstrap_", lay$inference)
  for (j in which(base)) {
    for (cm in setdiff(comps, lay$method[j])) {
      jc <- which(lay$method == cm & lay$inference == lay$inference[j] & lay$scale == lay$scale[j] &
                    lay$center == lay$center[j] & lay$comparison == lay$comparison[j] & lay$contrast == lay$contrast[j])
      if (length(jc) != 1L) next
      u <- v$status[j, ] %in% status_codes[c("ok", "one")] & v$status[jc, ] %in% status_codes[c("ok", "one")]
      n <- sum(u)
      if (n < 3L) next
      a <- v$estimate[j, u]
      b <- v$estimate[jc, u]
      ratio <- stats::var(b) / stats::var(a)
      rho <- suppressWarnings(stats::cor(a, b))
      out[[length(out) + 1L]] <- perf_row(s, lay[j, ], paste0("relative_precision_vs_", cm), ratio,
                                          2 * ratio * sqrt(max(1 - rho^2, 0) / (n - 1)), n, "described")
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Is a row judged by a decision rule (protocol, "Which contrasts are
# judged")? Center A only; the six contrasts of the four-group design (not
# Treatment | unpretested), the ten of block T, and, in blocks B and C, the
# six on each scale of the method that is judged (the bootstrap for binary
# fits, the delta method for counts). O5 in every block but R, D, and S;
# O3, O5w, and O5s in blocks G and T.
judged <- function(s, lay) {
  base <- lay$center == "A" & lay$contrast != contrasts_all[4]
  if (s$outcome == "gaussian") {
    base & s$block %in% c("G", "T") & lay$method %in% c("O5", "O3", "O5w", "O5s") & lay$inference == "fit"
  } else {
    inf <- if (s$outcome == "binary") "bootstrap" else "delta"
    base & lay$method == "O5" & lay$inference == inf & lay$scale %in% c("difference", "ratio")
  }
}

# ---- Decision rules (study run) ------------------------------------------------------------

family_of <- function(method) ifelse(method == "O5", "O5", ifelse(method == "O3", "O3", "O5w_O5s"))

# Holm's (1979) step-down procedure at family-wise level .05 over `p` with
# C tests: TRUE where a test rejects.
holm <- function(p, C) {
  o <- order(p)
  ps <- p[o]
  rej <- rep(FALSE, length(p))
  for (i in seq_along(ps)) {
    if (is.na(ps[i]) || ps[i] >= alpha_test / (C - i + 1)) break
    rej[o[i]] <- TRUE
  }
  rej
}

# The cell tests of R1, R2, and the missing-estimate tiers, one row per
# judged scenario, method, and contrast, from the performance rows and the
# failure counts.
cell_tests <- function(perf, fails, sc) {
  j <- perf[perf$judged, , drop = FALSE]
  key <- paste(j$scenario, j$method, j$inference, j$scale, j$comparison, j$contrast, sep = "\r")
  cells <- unique(j[, c("scenario", "block", "method", "inference", "scale", "comparison", "contrast")])
  ck <- paste(cells$scenario, cells$method, cells$inference, cells$scale, cells$comparison, cells$contrast, sep = "\r")
  val <- function(measure, col = "estimate") j[[col]][match(paste(ck, measure), paste(key, j$measure))]
  n_val <- function(measure) j$n_success[match(paste(ck, measure), paste(key, j$measure))]
  outcome <- sc$outcome[match(cells$scenario, sc$scenario)]
  tol <- mapply(tolerance_of, outcome, cells$scale)
  C <- family_C[family_of(cells$method)]
  # R1: (|dbar| - tolerance) / MCSE > z*, one-sided.
  dbar <- val("paired_bias")
  dse <- val("paired_bias", "mcse")
  p1 <- stats::pnorm((abs(dbar) - tol) / dse, lower.tail = FALSE)
  # R2, material: coverage below .925 by an exact binomial test, and more
  # than 0.025 below REF's by a z test; the cell's p-value is the larger
  # (intersection-union; Berger, 1982).
  cov <- val("coverage")
  n_cov <- n_val("coverage")
  x_cov <- round(cov * n_cov)
  pb <- stats::pbinom(x_cov, n_cov, material_coverage)
  pcd <- val("paired_coverage_difference")
  pcd_se <- val("paired_coverage_difference", "mcse")
  pz <- stats::pnorm((pcd + material_margin) / pcd_se)
  p2 <- pmax(pb, pz)
  # R2, documented: coverage below .95 by an exact binomial test at .05/C.
  p_doc <- stats::pbinom(x_cov, n_cov, nominal_coverage)
  # Missing estimates: the share of replications in which the method
  # failed (exactly one kept participant is not a failure).
  fk <- paste(fails$scenario, fails$method, fails$inference, fails$scale, fails$center, fails$comparison,
              fails$contrast, sep = "\r")
  ck_A <- paste(cells$scenario, cells$method, cells$inference, cells$scale, "A", cells$comparison, cells$contrast,
                sep = "\r")
  nf <- fails$failed[match(ck_A, fk)]
  nr <- fails$replications[match(ck_A, fk)]
  p_m1 <- stats::pbinom(nf - 1, nr, missing_documented, lower.tail = FALSE)
  p_m5 <- stats::pbinom(nf - 1, nr, missing_failure, lower.tail = FALSE)
  data.frame(cells, family = family_of(cells$method), C = C, tolerance = tol, paired_bias = dbar,
             paired_bias_mcse = dse, p_R1 = p1, coverage = cov, n_coverage = n_cov, p_R2_binomial = pb,
             paired_coverage_difference = pcd, paired_coverage_mcse = pcd_se, p_R2_z = pz, p_R2 = p2,
             p_R2_documented = p_doc, failed = nf, replications = nr, p_missing_documented = p_m1,
             p_missing_failure = p_m5, stringsAsFactors = FALSE)
}

# R4's sets (protocol, "R4 (aggregate)"): block G over all cells and each
# level of each factor; block T over all cells; blocks B and C over all
# cells of each family; for each contrast (and scale).
r4_tests <- function(perf, sc) {
  j <- perf[perf$judged & perf$measure %in% c("paired_bias", "paired_coverage_difference"), , drop = FALSE]
  s <- sc[match(j$scenario, sc$scenario), ]
  sets <- list()
  add <- function(label, keep) sets[[length(sets) + 1L]] <<- list(label = label, keep = keep)
  add("all cells", rep(TRUE, nrow(j)))
  for (f in c("n", "r", "share", "mech", "post", "effects")) {
    for (lv in sort(unique(s[[f]][s$block == "G"]))) add(paste0(f, " = ", lv), s$block == "G" & s[[f]] == lv)
  }
  out <- list()
  for (st in sets) {
    x <- j[st$keep, , drop = FALSE]
    if (st$label != "all cells") x <- x[x$block == "G", , drop = FALSE]
    if (!nrow(x)) next
    grp <- split(seq_len(nrow(x)), list(x$block, x$method, x$inference, x$scale, x$comparison, x$contrast, x$measure),
                 drop = TRUE, sep = "\r")
    for (g in grp) {
      y <- x[g, , drop = FALSE]
      K <- nrow(y)
      mean_d <- mean(y$estimate)
      mcse <- sqrt(sum(y$mcse^2)) / K
      bias <- y$measure[1] == "paired_bias"
      z <- if (bias) (abs(mean_d) - r4_margin) / mcse else (-mean_d - r4_margin) / mcse
      out[[length(out) + 1L]] <- data.frame(
        rule = if (bias) "R4 bias" else "R4 coverage", block = y$block[1], set = st$label, method = y$method[1],
        inference = y$inference[1], scale = y$scale[1], comparison = y$comparison[1], contrast = y$contrast[1],
        cells = K, statistic = mean_d, mcse = mcse, p_value = stats::pnorm(z, lower.tail = FALSE),
        family = family_of(y$method[1]), stringsAsFactors = FALSE)
    }
  }
  do.call(rbind, out)
}

decisions_table <- function(perf, fails, arm, sc) {
  ct <- cell_tests(perf, fails, sc)
  r4 <- r4_tests(perf, sc)
  # One family per judged method (O5w and O5s together), Holm within it; a
  # cell that fails the missing-estimate tier fails R1 and R2 there.
  tests <- rbind(
    data.frame(rule = "R1", family = ct$family, idx = seq_len(nrow(ct)), p = ct$p_R1, stringsAsFactors = FALSE),
    data.frame(rule = "R2", family = ct$family, idx = seq_len(nrow(ct)), p = ct$p_R2, stringsAsFactors = FALSE),
    data.frame(rule = "R4", family = r4$family, idx = seq_len(nrow(r4)), p = r4$p_value, stringsAsFactors = FALSE))
  # The number of tests in each family must be the protocol's C.
  got <- table(tests$family)
  if (!identical(as.numeric(got[names(family_C)]), as.numeric(family_C))) {
    stop("The families hold ", paste(names(got), got, collapse = ", "), " tests, not the protocol's C (",
         paste(names(family_C), family_C, collapse = ", "), ").", call. = FALSE)
  }
  tests$rejected <- FALSE
  for (fam in unique(tests$family)) {
    k <- tests$family == fam
    tests$rejected[k] <- holm(tests$p[k], family_C[[fam]])
  }
  forced <- ct$p_missing_failure < alpha_test / ct$C
  forced[is.na(forced)] <- FALSE
  doc_missing <- ct$p_missing_documented < alpha_test / ct$C & !forced
  r1_fail <- tests$rejected[tests$rule == "R1"] | forced
  r2_fail <- tests$rejected[tests$rule == "R2"] | forced
  r2_doc <- !r2_fail & ct$p_R2_documented < alpha_test / ct$C
  cell_rows <- function(rule, verdict, p, threshold, stat, mcse) {
    data.frame(rule = rule, family = ct$family, scenario = ct$scenario, block = ct$block, method = ct$method,
               inference = ct$inference, scale = ct$scale, comparison = ct$comparison, contrast = ct$contrast,
               set = "", cells = 1L, statistic = stat, mcse = mcse, p_value = p, threshold = threshold,
               verdict = verdict, stringsAsFactors = FALSE)
  }
  dec <- rbind(
    cell_rows("R1 paired bias", ifelse(r1_fail, "fail", "pass"), ct$p_R1, ct$tolerance, ct$paired_bias, ct$paired_bias_mcse),
    cell_rows("R2 coverage", ifelse(r2_fail, "material failure", ifelse(r2_doc, "documented limitation", "pass")),
              ct$p_R2, material_coverage, ct$coverage, sqrt(ct$coverage * (1 - ct$coverage) / ct$n_coverage)),
    cell_rows("Missing estimates", ifelse(forced, "failure of the cell", ifelse(doc_missing, "documented limitation", "pass")),
              ct$p_missing_failure, missing_failure, ct$failed / ct$replications, NA_real_))
  r4_rej <- tests$rejected[tests$rule == "R4"]
  dec <- rbind(dec, data.frame(rule = r4$rule, family = r4$family, scenario = NA_integer_, block = r4$block,
                               method = r4$method, inference = r4$inference, scale = r4$scale,
                               comparison = r4$comparison, contrast = r4$contrast, set = r4$set, cells = r4$cells,
                               statistic = r4$statistic, mcse = r4$mcse, p_value = r4$p_value, threshold = r4_margin,
                               verdict = ifelse(r4_rej, "fail", "pass"), stringsAsFactors = FALSE))
  # R3: the arm check's rejection rate is not above .05, one-sided exact
  # binomial tests, Holm over C3 = 460.
  if (!is.null(arm) && nrow(arm)) {
    r3 <- arm[arm$judged, , drop = FALSE]
    p3 <- stats::pbinom(r3$rejections - 1, r3$tests, alpha_test, lower.tail = FALSE)
    rej3 <- holm(p3, family_C3)
    dec <- rbind(dec, data.frame(rule = "R3 arm check", family = "arm check", scenario = r3$scenario, block = r3$block,
                                 method = "arm check", inference = "", scale = "", comparison = r3$comparison,
                                 contrast = "Welch t test", set = "", cells = 1L, statistic = r3$rejections / r3$tests,
                                 mcse = NA_real_, p_value = p3, threshold = alpha_test,
                                 verdict = ifelse(rej3, "fail", "pass"), stringsAsFactors = FALSE))
  }
  # The decision rules (protocol, "Decision rules").
  fails_in <- function(method, blocks) {
    any(dec$verdict %in% c("fail", "material failure", "failure of the cell") & dec$method %in% method &
          dec$block %in% blocks & dec$rule != "R3 arm check")
  }
  o5_gt <- !fails_in("O5", c("G", "T"))
  o3_gt <- !fails_in("O3", c("G", "T"))
  weighted <- !fails_in(c("O5w", "O5s"), c("G", "T"))
  r3_pass <- !any(dec$rule == "R3 arm check" & dec$verdict == "fail")
  rules <- data.frame(
    rule = c("D1", "D2 binary", "D2 count", "D3", "D3b", "D4", "D6"),
    family = "", scenario = NA_integer_, block = c("G T", "B", "C", "G T", "G T", "G R T", "G T"),
    method = c("O5", "O5", "O5", "O3", "O5 O3", "arm check", "O5w O5s"), inference = "", scale = "",
    comparison = "", contrast = "", set = "", cells = NA_integer_, statistic = NA_real_, mcse = NA_real_,
    p_value = NA_real_, threshold = alpha_test,
    verdict = c(if (o5_gt) "O5 becomes the default for gaussian fits" else "not met",
                if (!fails_in("O5", "B")) "O5 becomes the default for logistic fits" else "\"drop\" stays the default for logistic fits",
                if (!fails_in("O5", "C")) "O5 becomes the default for Poisson fits" else "\"drop\" stays the default for Poisson fits",
                if (!o5_gt && o3_gt) "O3 is adopted for gaussian fits" else "not applicable",
                if (!o5_gt && !o3_gt) "\"drop\" stays the default for gaussian fits" else "not applicable",
                if (r3_pass) "the arm check passes R3" else "the arm check is replaced before it may warn",
                if (o5_gt && weighted) "O5s ships: the weighted form where r-hat exceeds .6" else
                  if (o5_gt) "the unweighted default stays" else "not applicable (O5 not adopted under D1)"),
    stringsAsFactors = FALSE)
  rbind(dec, rules)
}

# ---- Failures and warnings (study run) ---------------------------------------------------

# failures.csv: by scenario, method, inference, scale, center, comparison,
# and contrast, the replications and the number with each status; by
# scenario, the replications with exactly one kept participant and those
# whose kept participants share an outcome (block B) or all have a count of
# 0 (block C); and the warnings counted by class, with any other warning
# that the harness recorded.
failures_table <- function(fail_rows, extra, failures) {
  out <- rbind(fail_rows, extra)
  if (!is.null(failures) && nrow(failures)) {
    w <- stats::aggregate(count ~ scenario + class, data = failures, FUN = sum)
    out <- rbind(out, data.frame(scenario = w$scenario, method = "", inference = "", scale = "", center = "",
                                 comparison = w$class, contrast = "warnings recorded by the harness",
                                 replications = NA_integer_, failed = as.integer(w$count), one = NA_integer_,
                                 statuses = "", stringsAsFactors = FALSE))
  }
  rownames(out) <- NULL
  out
}

# ---- The summary ------------------------------------------------------------------------------

summarize_missing_pretest <- function(results, agreement, failures, scenarios, info, preflight = NULL) {
  purpose <- info[["purpose"]]
  study_run <- identical(purpose, "study")
  sc <- scenarios
  check_preflight(preflight)
  if (!is.null(results)) check_results(results, sc)
  task1 <- sim_whole(info[["task_size"]], 1L)
  if (is.na(task1)) stop("The plan's task size is not a whole number.", call. = FALSE)
  ag <- agreement_select(agreement, task1)
  out <- list(agreement = agreement_summary(ag, sc, preflight, study_run),
              `run-information` = run_information())
  # Outside the study run, nothing else is computed: no performance measure,
  # no decision, and no count of failures (protocol, "Order of work", step
  # 3; "The timing gate").
  if (!study_run) {
    bad <- out$agreement[out$agreement$passed %in% FALSE, , drop = FALSE]
    if (nrow(bad) && identical(purpose, "test")) {
      stop("Agreement check failed: ", paste(unique(paste0(bad$check, " (", bad$method, ", ", bad$quantity, ", ",
                                                           bad$scale, ", center ", bad$center, "): ", bad$detail)),
                                             collapse = "; "), ".", call. = FALSE)
    }
    return(out)
  }
  r <- rle(results$scenario)
  ends <- cumsum(r$lengths)
  perf <- list()
  fail_rows <- list()
  extra <- list()
  arm <- list()
  for (j in seq_along(r$values)) {
    s <- sc[match(r$values[j], sc$scenario), , drop = FALSE]
    v <- scenario_values(results, ends[j] - r$lengths[j] + 1L, ends[j], s)
    lay <- v$lay
    jd <- judged(s, lay)
    rows <- which(lay$method != "data" & !grepl("^bootstrap_", lay$inference))
    for (i in rows) {
      key <- lay[i, ]
      jr <- which(lay$method == "REF" & lay$inference == key$inference & lay$scale == key$scale &
                    lay$center == key$center & lay$comparison == key$comparison & lay$contrast == key$contrast)
      theta <- truth_of(s, key$scale, key$comparison, key$contrast)
      pr <- row_measures(s, key, v, i, jr, theta, judged_one = key$method %in% c("O5", "O5w", "O5s"))
      if (!is.null(pr)) {
        pr$judged <- jd[i]
        perf[[length(perf) + 1L]] <- pr
      }
      st <- v$status[i, ]
      tab <- table(factor(st, levels = status_codes, labels = names(status_codes)))
      fail_rows[[length(fail_rows) + 1L]] <- data.frame(
        scenario = s$scenario, method = key$method, inference = key$inference, scale = key$scale,
        center = key$center, comparison = key$comparison, contrast = key$contrast, replications = length(st),
        failed = sum(!st %in% status_codes[c("ok", "one")]), one = sum(st == status_codes[["one"]]),
        statuses = paste0(names(tab)[tab > 0], ":", tab[tab > 0], collapse = ";"), stringsAsFactors = FALSE)
    }
    pp <- precision_rows(s, v)
    if (!is.null(pp)) { pp$judged <- FALSE; perf[[length(perf) + 1L]] <- pp }
    kept_total <- Reduce(`+`, lapply(arm_labels(s$k), function(a) v$data_row("kept", a)))
    shared <- if (s$outcome == "binary") (v$data_row("kept_outcome_1") == kept_total | v$data_row("kept_outcome_0") == kept_total) & kept_total > 0
      else if (s$outcome == "count") v$data_row("kept_count_0") == kept_total & kept_total > 0 else rep(FALSE, v$reps)
    wl <- lay$method == "data" & lay$contrast == "warnings"
    extra[[length(extra) + 1L]] <- data.frame(
      scenario = s$scenario, method = "", inference = "", scale = "", center = "",
      comparison = c("", "", lay$comparison[wl]),
      contrast = c("replications with exactly one kept participant",
                   if (s$outcome == "count") "replications whose kept participants all have a count of 0" else
                     "replications whose kept participants share an outcome",
                   rep("warnings counted by class", sum(wl))),
      replications = v$reps, failed = c(sum(kept_total == 1), sum(shared), rowSums(v$estimate[wl, , drop = FALSE])),
      one = NA_integer_, statuses = "", stringsAsFactors = FALSE)
    for (cmp in arm_comparisons(s$k)) {
      p <- v$data_row("arm_p", cmp)
      fp <- v$data_row("arm_fisher_p", cmp)
      ok <- is.finite(p)
      okf <- is.finite(fp)
      arm[[length(arm) + 1L]] <- data.frame(scenario = s$scenario, block = s$block, comparison = cmp,
                                            tests = sum(ok), rejections = sum(p[ok] < alpha_test),
                                            fisher_tests = sum(okf), fisher_rejections = sum(fp[okf] < alpha_test),
                                            judged = s$block %in% c("G", "R", "T"), stringsAsFactors = FALSE)
    }
  }
  perf <- do.call(rbind, perf)
  arm <- do.call(rbind, arm)
  fails <- do.call(rbind, fail_rows)
  # The arm check's rejection rates (aim A5) as performance rows.
  arm_perf <- do.call(rbind, lapply(seq_len(nrow(arm)), function(i) {
    a <- arm[i, ]
    s <- sc[match(a$scenario, sc$scenario), ]
    key <- data.frame(method = "arm check", inference = "", scale = "", center = "", comparison = a$comparison,
                      contrast = "Welch t test", stringsAsFactors = FALSE)
    rr <- a$rejections / a$tests
    fr <- a$fisher_rejections / a$fisher_tests
    x <- rbind(perf_row(s, key, "rejection_rate", rr, sqrt(rr * (1 - rr) / a$tests), a$tests,
                        if (s$block %in% c("G", "R", "T")) "" else "described (power under P1T)"),
               perf_row(s, transform(key, contrast = "Fisher exact test"), "rejection_rate", fr,
                        sqrt(fr * (1 - fr) / a$fisher_tests), a$fisher_tests, "described"))
    x$judged <- FALSE
    x
  }))
  perf <- rbind(perf, arm_perf)
  out$performance <- perf[, setdiff(names(perf), "judged")]
  out$decisions <- decisions_table(perf, fails, arm, sc)
  out$failures <- failures_table(fails, do.call(rbind, extra), failures)
  out$scenarios <- sc
  out
}
