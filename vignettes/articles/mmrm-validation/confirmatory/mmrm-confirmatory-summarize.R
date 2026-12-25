# Summaries for the confirmatory study of fit_solomon_mmrm() (issue #57):
# the agreement checks, and, in the study run only, the performance measures
# with their Monte Carlo standard errors (MCSEs), every test of rules 1 and
# 3 and of the fit-failure rule with what it leads to, consequences (a) to
# (c), the attribution check, the hint, the patterns, the failures and
# warnings, the scenario table, and the study's part of run-information.csv.
#
# Sourced by mmrm-confirmatory-simulation.R, whose constants, scenario
# table, layouts, and true values it uses; it defines functions only. It is
# base R, because the harness does not load the package in its summary stage
# (tools/sim/contract.R).
#
# What may be reported depends on the run's purpose. In code-testing runs
# (purpose "test", which includes the smoke mode of
# tools/check-validation-scripts.R) and in the timing gate, summarize_mmrm()
# reports the agreement checks and the run information only: no performance
# measure, no rule, no count of failed fits or of fits that fell back, and
# no optimizer (platform amendment, "Code-testing runs"). There
# agreement.csv is aggregated over the scenarios of a level, without the
# number of comparisons: checks 1 and 4 are made only where a fit used the
# unstructured matrix, so a count could stand in for a count of fallbacks.
#
# A replication stores each comparison's two values, and whether it was
# made; no verdict. The verdicts are computed here alone, with the
# protocol's tolerances (agreement_layout() of the simulation script). A
# check fails when a difference exceeds its tolerance; when a value is
# missing where the fit gave one; when it was not made on exactly the
# replications that the protocol names; and when it was left out although
# the fit it needs was there. A code-testing run and the timing gate stop at
# a failed check. In the study run a failure of check 1 or 3 is a defect, a
# failure of check 2 ends the shortcut of one set of effects, and a failure
# of check 4 concerns M6 only (protocol, "Agreement checks").
#
# Sources (APA 7):
# Bradley, J. V. (1978). Robustness? British Journal of Mathematical and
#   Statistical Psychology, 31(2), 144-152.
#   https://doi.org/10.1111/j.2044-8317.1978.tb00581.x
# Efron, B., & Stein, C. (1981). The jackknife estimate of variance. The
#   Annals of Statistics, 9(3), 586-596.
#   https://doi.org/10.1214/aos/1176345462
# Kenward, M. G., & Molenberghs, G. (1998). Likelihood based frequentist
#   inference when data are missing at random. Statistical Science, 13(3),
#   236-247. https://doi.org/10.1214/ss/1028905886
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086

# ---- Constants of the rules (protocol, "Decision rules") ---------------------------------

alpha_test <- 0.05
# Rule 1 for M1, M2, M7, and M8, and rule 3 for M1 and M7: C = 2,838 checks,
# each at .05/C.
family_counts <- c(`1 M1` = 506L, `1 M2` = 506L, `1 M7` = 440L, `1 M8` = 440L, `3 M1` = 506L, `3 M7` = 440L)
family_C <- 2838L
alpha_family <- alpha_test / family_C
nominal_rate <- 0.05
material_rate <- 0.075         # 1.5 times nominal, attributed to Bradley (1978), which the protocol's author has not read
failed_documented <- 0.01      # the fit-failure rule's two tiers
failed_material <- 0.05
exact_share <- 0.99            # an exact cell counts if this share of the replications used the unstructured matrix
m_star_values <- c(5, 10, 15, 30)
attribution_mcse <- 2          # consequence (b) and the attribution check
contradicted_mcse <- 4.3
judged_methods <- c("M1", "M2", "M7", "M8")

judged_methods_of <- function(s) {
  if (s$level %in% c("S2", "S3")) character() else intersect(judged_methods, methods_of(s))
}

# ---- Inputs ---------------------------------------------------------------------------------

# Stops, naming the scenario and the replication, if a status is not one of
# the codes replicate() writes, or if a replication does not fill its
# layout in order. It counts nothing. It returns, for each scenario of the
# run, its number of replications and its first and last row.
check_results <- function(results) {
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
  last <- cumsum(as.numeric(r$lengths))
  first <- last - r$lengths + 1
  reps <- integer(length(r$values))
  for (j in seq_along(r$values)) {
    k <- nrow(layouts[[r$values[[j]]]])
    i <- seq.int(first[[j]], last[[j]])
    reps[[j]] <- length(i) %/% k
    if (length(i) %% k != 0L || !identical(results$row[i], rep(seq_len(k), reps[[j]])) ||
        !identical(as.integer(results$rep[i]), rep(seq_len(reps[[j]]), each = k))) {
      stop("The results of scenario ", r$values[[j]], " do not fill its layout, replication by replication.",
           call. = FALSE)
    }
  }
  data.frame(scenario = r$values, reps = reps, first = first, last = last)
}

# The stops before any task (plan/preflight.csv, read as text), each passed.
preflight_checks <- 11L
check_preflight <- function(preflight) {
  if (is.null(preflight) || !all(c("check", "passed", "detail") %in% names(preflight)) || !nrow(preflight)) {
    stop("The preflight's checks (plan/preflight.csv) are missing.", call. = FALSE)
  }
  if (nrow(preflight) != preflight_checks || anyDuplicated(preflight$check)) {
    stop("The preflight has ", nrow(preflight), " checks, not ", preflight_checks, ", or repeats one.", call. = FALSE)
  }
  if (!all(as.logical(preflight$passed) %in% TRUE)) stop("A preflight check did not pass.", call. = FALSE)
  preflight
}

# One scenario's rows as matrices, one row per layout row and one column per
# replication, with the number of replications that were run: all of them,
# or 2,000 in S2 and S3 (the others hold the status "not_run").
scenario_values <- function(results, from, to, s) {
  lay <- layouts[[s$scenario]]
  i <- seq.int(from, to)
  m <- function(col) matrix(results[[col]][i], nrow(lay))
  out <- lapply(c(status = "status", estimate = "estimate", std_error = "std_error", df = "df"), m)
  reps <- length(i) %/% nrow(lay)
  c(list(lay = lay, rows = layout_rows[[s$scenario]], reps = reps, run = min(reps, scenario_limit(s))), out)
}

# What a method did in each replication: `run`, whether it was to run;
# `failed`, whether its fit failed (platform amendment, "A failed fit of a
# method": the call stopped, or any of its contrasts has an estimate,
# standard error, or degrees of freedom that is not finite, or a standard
# error that is not positive); `ok`, whether every contrast has its values;
# and `structure`, the covariance structure used (0 for none).
method_state <- function(v, method) {
  st <- v$status[v$rows[[paste("effect", method)]], , drop = FALSE]
  at <- v$rows[[paste("structure", method)]]
  list(run = st[1L, ] != status_codes[["not_run"]], failed = colSums(matrix(st %in% failed_codes, nrow(st))) > 0,
       ok = colSums(st != status_codes[["ok"]]) == 0, structure = if (is.null(at)) NULL else v$estimate[at, ])
}

# ---- Agreement checks ------------------------------------------------------------------------

# The verdict of each comparison of one scenario's agreement layout, over
# its replications: `a` holds the scenario's agreement rows (or NULL), and
# `v` its values (scenario_values()), which say where a fit was there to
# compare.
agreement_items <- function(a, s, v) {
  lay <- agreement_layouts[[s$scenario]]
  k <- nrow(lay)
  need <- pmin(lay$first, v$run)
  if (is.null(a)) a <- data.frame(rep = integer(), item = integer(), made = logical(), package = numeric(), direct = numeric())
  if (anyNA(a$item) || any(a$item < 1L | a$item > k) || anyNA(a$rep) || any(a$rep < 1L | a$rep > v$reps) || anyNA(a$made)) {
    stop("Scenario ", s$scenario, " has agreement rows that its layout does not have.", call. = FALSE)
  }
  misplaced <- tabulate(a$item, k) != need | tabulate(a$item[a$rep > need[a$item]], k) > 0L |
    tabulate(a$item[duplicated(a$rep * (k + 1) + a$item)], k) > 0L
  # Whether the fit that a comparison needs was there: a call that did not
  # stop, and, for checks 1 and 4, one that used the unstructured matrix.
  states <- lapply(stats::setNames(nm = unique(lay$needs)), method_state, v = v)
  there <- function(i) {
    out <- logical(length(i))
    for (m in names(states)) {
      j <- which(lay$needs[a$item[i]] == m)
      st <- states[[m]]$structure[a$rep[i][j]]
      out[j] <- ifelse(lay$unstructured[a$item[i][j]], st == structure_codes[["unstructured"]], st > 0)
    }
    out %in% TRUE
  }
  wrong <- tabulate(a$item[a$made != there(seq_len(nrow(a)))], k) > 0L
  made <- which(a$made)
  d <- abs(a$package[made] - a$direct[made])
  limit <- lay$tolerance[a$item[made]] * ifelse(lay$relative[a$item[made]], abs(a$direct[made]), 1)
  # The largest difference is reported on the scale of the tolerance.
  scaled <- ifelse(lay$relative[a$item[made]], ifelse(d == 0, 0, d / abs(a$direct[made])), d)
  # Two missing values agree where the fit's own values are undefined.
  undefined <- logical(length(made))
  for (m in names(states)) {
    j <- which(lay$needs[a$item[made]] == m)
    undefined[j] <- !states[[m]]$ok[a$rep[made][j]]
  }
  ok <- (d <= limit) %in% TRUE | (is.na(a$package[made]) & is.na(a$direct[made]) & undefined)
  finite <- is.finite(scaled)
  largest <- rep(NA_real_, k)
  if (any(finite)) largest[] <- as.numeric(tapply(scaled[finite], factor(a$item[made][finite], seq_len(k)), max))
  data.frame(scenario = s$scenario, level = s$level, lay[c("check", "method", "quantity", "tolerance", "relative")],
             comparisons = tabulate(a$item[made], k), max_diff = largest, beyond = tabulate(a$item[made][!ok], k) > 0L,
             wrong = wrong, misplaced = misplaced, stringsAsFactors = FALSE)
}

# agreement.csv: the preflight's checks first; then, in the study run, one
# row per scenario, check, method, and quantity, with the number of
# comparisons, and outside it one row per level, check, method, and
# quantity, without that number. Each row gives the tolerance, whether it
# is relative, the largest difference on its scale, and the verdict;
# `detail` says why a check failed. A row whose comparisons could never be
# made, because no fit it needs was there, has no verdict (NA) in the study
# run. Outside it the row fails, since these runs exist to make every check.
agreement_summary <- function(items, preflight, study_run) {
  pre <- data.frame(check = paste("preflight:", preflight$check), level = "", scenario = NA_integer_, method = "",
                    quantity = "", tolerance = NA_real_, relative = NA, comparisons = NA_integer_, max_diff = NA_real_,
                    passed = as.logical(preflight$passed), detail = preflight$detail, stringsAsFactors = FALSE)
  by <- paste(if (study_run) items$scenario else items$level, items$check, items$method, items$quantity, sep = "\r")
  group <- match(by, unique(by))
  x <- items[!duplicated(by), , drop = FALSE]
  if (!identical(x$tolerance[group], items$tolerance)) stop("One row of agreement.csv would pool two tolerances.", call. = FALSE)
  any_of <- function(flag) as.logical(tapply(flag, group, any))
  count <- as.integer(tapply(items$comparisons, group, sum))
  reasons <- cbind(ifelse(any_of(items$beyond), "a difference exceeds the tolerance, or a value is missing", ""),
                   ifelse(any_of(items$wrong), "left out although its fit was there, or made without it", ""),
                   ifelse(any_of(items$misplaced), "not made on exactly the replications that the protocol names", ""),
                   if (!study_run) ifelse(count == 0L, "no comparison was made in this level", ""))
  detail <- apply(reasons, 1L, function(w) paste(w[nzchar(w)], collapse = "; "))
  largest <- tapply(ifelse(is.finite(items$max_diff), items$max_diff, -Inf), group, max)
  out <- rbind(pre, data.frame(
    check = x$check, level = x$level, scenario = if (study_run) x$scenario else NA_integer_, method = x$method,
    quantity = x$quantity, tolerance = x$tolerance, relative = x$relative, comparisons = count,
    max_diff = ifelse(is.finite(largest), as.numeric(largest), NA_real_),
    passed = ifelse(nzchar(detail), FALSE, ifelse(count == 0L, NA, TRUE)), detail = detail, stringsAsFactors = FALSE))
  rownames(out) <- NULL
  if (!study_run) out$comparisons <- NULL
  out
}

# ---- Run information ----------------------------------------------------------------------------

version_of <- function(pkg) {
  v <- suppressWarnings(utils::packageDescription(pkg, fields = "Version"))
  if (is.null(v) || length(v) != 1L || is.na(v)) "not installed" else as.character(v)
}
# The smallest number of misses, or failures, among n at which the one-sided
# exact binomial test of a rate <= `rate` has p < .05/C.
smallest_count <- function(n, rate) stats::qbinom(alpha_family, n, rate, lower.tail = FALSE) + 1
run_information <- function(verdict, reps, optimizers = NULL) {
  packages <- c("mmrm", "TMB", "Matrix", "MASS", "nlme", "sandwich", "clubSandwich")
  constants <- c(
    family_checks = family_C, level_of_each_check = format(alpha_family, digits = 15), material_rate = material_rate,
    failed_share_documented = failed_documented, failed_share_material = failed_material,
    misses_that_fail_at_this_R = smallest_count(reps, nominal_rate),
    misses_material_at_this_R = smallest_count(reps, material_rate),
    failed_fits_documented_at_this_R = smallest_count(reps, failed_documented),
    failed_fits_material_at_this_R = smallest_count(reps, failed_material), replications_of_S2_S3_and_M9 = described_reps)
  sourced <- c(m6_sha256 = "mmrm-confirmatory-m6.R", summarize_sha256 = "mmrm-confirmatory-summarize.R")
  data.frame(item = c(paste0(packages, "_version"), names(constants), "agreement_checks", names(sourced),
                      if (!is.null(optimizers)) "optimizers_used"),
             value = c(vapply(packages, version_of, ""), as.character(constants), verdict,
                       vapply(file.path(cf_dir, sourced), sim_sha256_text, ""), optimizers), stringsAsFactors = FALSE)
}

# ---- Performance measures (protocol, "Performance measures") ----------------------------------------

# Row-wise counts, means, and standard deviations of the matrix `x` over
# the entries that `m` flags, the deviations taken from the mean.
row_stats <- function(x, m) {
  x0 <- x
  x0[!m] <- 0
  n <- rowSums(m)
  mean <- rowSums(x0) / n
  dev <- x - mean
  dev[!m] <- 0
  list(n = n, mean = mean, sd = sqrt(rowSums(dev^2) / (n - 1)))
}

# The jackknife MCSE (Efron & Stein, 1981), row by row, from the
# leave-one-out values `loo` of a statistic over the entries `m` flags.
row_jackknife <- function(loo, m) {
  s <- row_stats(loo, m)
  out <- sqrt((s$n - 1) / s$n * s$sd^2 * (s$n - 1))
  out[s$n < 3 | !is.finite(out)] <- NA_real_
  out
}
rate_mcse <- function(p, n) sqrt(p * (1 - p) / n)

scenario_label <- c("scenario", "level", "n", "missing", "odds", "h", "corr", "expected_last")
# One measure of the estimands `i`, and the data frame of all of a
# scenario's measures. `note` says how the MCSE was computed, where it is
# not a formula.
measure_rows <- function(method, i, measure, estimate, mcse, n, role = "described", note = "") {
  k <- length(i)
  list(method = rep(method, k), i = i, measure = rep(measure, k), estimate = as.numeric(estimate), mcse = as.numeric(mcse),
       note = rep(note, k), n = as.integer(n), role = rep(role, k))
}
performance_table <- function(s, rows) {
  all <- function(name) unlist(lapply(rows, `[[`, name))
  i <- all("i")
  mcse <- all("mcse")
  note <- all("note")
  bad <- !(is.finite(mcse) & mcse > 0)
  note[bad] <- paste0(note[bad], ifelse(nzchar(note[bad]), "; ", ""), "the MCSE is 0 or not defined")
  data.frame(s[rep(1L, length(i)), scenario_label], method = all("method"), occasion = estimands$occasion[i],
             contrast = estimands$contrast[i], measure = all("measure"), estimate = all("estimate"), mcse = mcse,
             mcse_note = note, n_success = all("n"), truth = true_values[i], role = all("role"), stringsAsFactors = FALSE,
             row.names = NULL)
}

# The references that a method's intervals take (protocol, "Described"):
# M3 is M2 with a normal reference, and M6 is given with M1's degrees of
# freedom and with a normal reference.
references_of <- function(method) {
  switch(method, M2 = c(M2 = "df", M3 = "normal"), M6 = c(`M6, M1's df` = "df", `M6, normal reference` = "normal"),
         stats::setNames("df", method))
}

# Whether each interval misses the true value: 1 if it lies above it, -1 if
# below, 0 if it covers it, and NA where the method has no value. A 95%
# interval misses exactly when |estimate - truth| / SE exceeds the .975
# quantile of its reference.
misses <- function(estimate, std_error, df, truth) {
  z <- (estimate - truth) / std_error
  crit <- if (is.null(df)) z_95 else stats::qt(0.975, df)
  ifelse(abs(z) > crit, sign(z), 0)
}

# Every measure of one scenario, and what the rules need. Each measure of a
# contrast is computed over the replications in which its method's fit did
# not fail (platform amendment, "A failed fit of a method"); their number is
# `n_success`.
# [Reading] M4 makes one fit for each occasion, so there the fit is that of
# the contrast's occasion.
scenario_measures <- function(s, v) {
  judged <- judged_methods_of(s)
  out <- list()
  tests <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x
  kept <- list()
  for (m in methods_of(s)) {
    at <- v$rows[[paste("effect", m)]]
    i <- estimands_of(m)
    get <- function(what) v[[what]][at, , drop = FALSE]
    st <- get("status")
    ok <- st == status_codes[["ok"]]
    use <- if (m == "M4") ok[rep(c(1L, 8L, 15L), each = 7L), ] & apply_blocks(ok) else
      matrix(colSums(!ok) == 0, length(at), ncol(ok), byrow = TRUE)
    estimate <- get("estimate")
    std_error <- get("std_error")
    df <- get("df")
    truth <- true_values[i]
    role <- function(rule, methods = judged) if (m %in% methods) paste("judged by rule", rule) else "described"
    # Bias, and bias over the empirical standard error.
    b <- row_stats(estimate, use)
    bias <- b$mean - truth
    bias_mcse <- b$sd / sqrt(b$n)
    dev <- estimate - b$mean
    dev[!use] <- 0
    ss <- rowSums(dev^2)
    # The leave-one-out SD: without value i, the sum of squares about the
    # mean is ss - dev_i^2 n / (n - 1).
    loo_sd <- sqrt(pmax(ss - dev^2 * b$n / (b$n - 1), 0) / (b$n - 2))
    # M6 and M10O have the estimates of M1 and M10. M2's and M8's are those of
    # M1 and M7 but for the calls in which the first option failed or fell
    # back; their bias is described, not judged.
    if (!m %in% c("M6", "M10O")) {
      add(measure_rows(m, i, "bias", bias, bias_mcse, b$n, role("3", intersect(judged, c("M1", "M7")))))
      add(measure_rows(m, i, "bias_over_empirical_se", bias / b$sd,
                           row_jackknife((bias - dev / (b$n - 1)) / loo_sd, use), b$n, note = "jackknife MCSE"))
      add(measure_rows(m, i, "empirical_se", b$sd, b$sd / sqrt(2 * pmax(b$n - 1, 0)), b$n))
    }
    # The model standard error: the root of the mean squared standard error.
    se2 <- std_error^2
    se2[!use] <- 0
    total <- rowSums(se2)
    model <- sqrt(total / b$n)
    loo_model <- sqrt((total - se2) / (b$n - 1))
    add(measure_rows(m, i, "model_se", model, row_jackknife(loo_model, use), b$n, note = "jackknife MCSE"))
    add(measure_rows(m, i, "model_se_relative_error", 100 * (model / b$sd - 1),
                         row_jackknife(100 * (loo_model / loo_sd - 1), use), b$n, note = "jackknife MCSE, percent"))
    d <- row_stats(df, use)
    add(measure_rows(m, i, "mean_df", d$mean, d$sd / sqrt(d$n), d$n))
    # The miss rate, with the rate in each direction.
    state <- if (m %in% judged_methods) method_state(v, m)
    references <- references_of(m)
    for (label in names(references)) {
      miss <- misses(estimate, std_error, if (references[[label]] == "df") df, truth)
      flag <- (miss != 0) & use
      count <- rowSums(flag, na.rm = TRUE)
      own <- label %in% judged
      p <- count / b$n
      add(measure_rows(label, i, "miss_rate", p, rate_mcse(p, b$n), b$n, if (own) role("1") else "described"))
      for (side in c(miss_rate_interval_above = 1, miss_rate_interval_below = -1)) {
        p <- rowSums((miss == side) & use, na.rm = TRUE) / b$n
        add(measure_rows(label, i, if (side > 0) "miss_rate_interval_above" else "miss_rate_interval_below", p,
                             rate_mcse(p, b$n), b$n))
      }
      if (label %in% judged_methods) {
        # The fits in which the function itself fell back stay in the rate;
        # their own rate is reported too, and that of the others.
        for (subset in c("fits that fell back", "fits with the unstructured matrix")) {
          fell <- state$structure > structure_codes[["unstructured"]]
          keep <- use & matrix(if (subset == "fits that fell back") fell else !fell, length(at), ncol(ok), byrow = TRUE)
          n <- rowSums(keep)
          x <- rowSums(flag & keep, na.rm = TRUE)
          if (subset == "fits with the unstructured matrix") unstructured <- list(n = n, count = x)
          if (any(fell & state$ok)) {
            p <- x / n
            add(measure_rows(label, i, paste("miss_rate of the", subset), p, rate_mcse(p, n), n))
          }
        }
      }
      kept[[label]] <- list(miss = miss, use = use)
      if (own) {
        tests[[length(tests) + 1L]] <- data.frame(rule = "1", scenario = s$scenario, method = m, row = i, n = b$n, count = count,
                                                  n_unstructured = unstructured$n, count_unstructured = unstructured$count,
                                                  bias = NA_real_, mcse = NA_real_, stringsAsFactors = FALSE)
      }
    }
    if (m %in% intersect(judged, c("M1", "M7"))) {
      tests[[length(tests) + 1L]] <- data.frame(rule = "3", scenario = s$scenario, method = m, row = i, n = b$n, count = NA_real_,
                                                n_unstructured = NA_real_, count_unstructured = NA_real_, bias = bias,
                                                mcse = bias_mcse, stringsAsFactors = FALSE)
    }
    if (m %in% judged) {
      tests[[length(tests) + 1L]] <- data.frame(rule = "fit failures", scenario = s$scenario, method = m, row = NA_integer_,
                                                n = sum(state$run), count = sum(state$failed), n_unstructured = NA_real_,
                                                count_unstructured = NA_real_, bias = NA_real_, mcse = NA_real_,
                                                stringsAsFactors = FALSE)
    }
  }
  list(performance = performance_table(s, out), tests = do.call(rbind, tests), paired = paired_difference(s, kept),
       failures = scenario_failures(s, v))
}
# For M4: whether every contrast of the occasion has its values.
apply_blocks <- function(ok) {
  whole <- do.call(rbind, lapply(1:3, function(t) colSums(!ok[(t - 1L) * 7L + 1:7, , drop = FALSE]) == 0))
  whole[rep(1:3, each = 7L), , drop = FALSE]
}

# The paired difference in missed intervals, M1 minus M6 with M1's degrees
# of freedom (protocol, consequence (b) and "M6 and the attribution
# check"), over the replications in which both have an interval: for each
# contrast its mean and MCSE; and, in S1 at 120 per group, the mean over the
# six pretest effects of the second and third occasions, with the MCSE from
# each replication's own mean.
paired_difference <- function(s, kept) {
  if (is.null(kept[["M6, M1's df"]])) return(NULL)
  one <- kept$M1
  six <- kept[["M6, M1's df"]]
  use <- one$use & six$use
  d <- abs(one$miss) - abs(six$miss)
  r <- row_stats(d, use)
  out <- data.frame(scenario = s$scenario, row = 1:22, n = r$n, difference = r$mean, mcse = r$sd / sqrt(r$n))
  if (s$level == "S1" && s$n == 120L) {
    i <- which(is_pretest & estimands$occasion %in% c("2", "3"))
    both <- colSums(use[i, , drop = FALSE]) == length(i)
    x <- colMeans(d[i, both, drop = FALSE])
    out <- rbind(out, data.frame(scenario = s$scenario, row = NA_integer_, n = length(x), difference = mean(x),
                                 mcse = stats::sd(x) / sqrt(length(x))))
  }
  out
}

# ---- Failures and warnings (protocol, "Failures and warnings") ---------------------------------------

# failures.csv, one scenario: for each method, the replications in which it
# was to run, its failed fits by kind, the fits that fell back by
# structure, the fits by optimizer, and its warnings by class; the calls in
# which M1 and M2 (M7 and M8) differ in failing or in their structure; the
# structures and failures of the extra fit of fit_solomon_mmrm() (issue
# #143), which are not M1's; and the replications in which a fit moved the
# random-number generator.
scenario_failures <- function(s, v) {
  out <- list()
  add <- function(method, kind, what, count, of) {
    out[[length(out) + 1L]] <<- list(method = method, kind = kind, what = what, count = as.integer(count), of = as.integer(of))
  }
  fitted <- fitted_methods(s)
  for (m in methods_of(s)) {
    st <- v$status[v$rows[[paste("effect", m)]], , drop = FALSE]
    x <- method_state(v, m)
    of <- sum(x$run)
    if (m == "M4") {
      for (t in 1:3) {
        part <- st[(t - 1L) * 7L + 1:7, , drop = FALSE]
        add(m, "failed fits", paste("occasion", t), sum(colSums(matrix(part %in% failed_codes, 7L)) > 0), of)
      }
    } else {
      add(m, "failed fits", "all", sum(x$failed), of)
    }
    kinds <- c(error = "the call stopped", not_converged = "no structure converged", undefined = "a value is not defined")
    if (m == "M10") kinds[["not_converged"]] <- "the four unstructured matrices did not converge"
    # A replication counts once, under the first of its kinds in this order.
    left <- x$run
    for (k in names(kinds)) {
      hit <- left & colSums(st == status_codes[[k]]) > 0
      left <- left & !hit
      add(m, "failed fits by kind", kinds[[k]], sum(hit), of)
    }
    if (m %in% c("M6", "M10O")) {
      add(m, "not computed", "the fit did not use the unstructured matrix",
          sum(st[1L, ] == status_codes[["not_unstructured"]]), of)
    }
  }
  structures <- function(m, label = m) {
    x <- v$estimate[v$rows[[paste("structure", m)]], ]
    has <- v$status[v$rows[[paste("structure", m)]], ] == status_codes[["ok"]]
    for (k in names(structure_codes)) add(label, "fits by structure", k, sum(x == structure_codes[[k]] & has, na.rm = TRUE), sum(has))
    if (label != m) add(label, "failed fits", "no structure converged, or the fit stopped", sum(x == 0 & has, na.rm = TRUE), sum(has))
  }
  for (m in setdiff(fitted, "M4")) structures(m)
  structures("M1 comparator", "M1's extra fit without the pretest (issue #143)")
  for (p in list(c("M1", "M2"), c("M7", "M8"))) {
    if (!all(p %in% fitted)) next
    a <- method_state(v, p[[1L]])
    b <- method_state(v, p[[2L]])
    add(paste(p, collapse = " and "), "calls that differ", "one option failed, or chose another structure",
        sum(a$run & (a$failed != b$failed | a$structure != b$structure), na.rm = TRUE), sum(a$run))
  }
  for (m in setdiff(fitted, "M4")) {
    at <- v$rows[[paste("optimizer", m)]]
    has <- v$status[at, ] == status_codes[["ok"]]
    for (k in seq_along(optimizer_names)) {
      n <- sum(v$estimate[at, ] == k & has, na.rm = TRUE)
      if (n) add(m, "fits by optimizer", optimizer_names[[k]], n, sum(has))
    }
  }
  for (m in fitted) {
    at <- v$rows[[paste("warnings", m)]]
    w <- v$estimate[at, , drop = FALSE]
    w[v$status[at, ] != status_codes[["ok"]]] <- 0
    of <- sum(method_state(v, m)$run)
    for (j in seq_along(at)) add(m, "warnings", v$lay$contrast[at[[j]]], sum(w[j, ]), of)
  }
  moved <- v$rows[["generator data"]]
  add("every fit", "replications in which a fit moved the random-number generator", "",
      sum(v$estimate[moved, ] == 1, na.rm = TRUE), v$run)
  all <- function(name) unlist(lapply(out, `[[`, name))
  data.frame(scenario = s$scenario, level = s$level, method = all("method"), kind = all("kind"), what = all("what"),
             count = all("count"), replications = all("of"), stringsAsFactors = FALSE)
}

# The warnings that the harness recorded: those of a class that the script
# does not count, and, apart from them, those of the agreement checks' own
# calls, which routed() signals again under one class.
harness_warnings <- function(failures, sc) {
  if (is.null(failures) || !nrow(failures)) return(NULL)
  own <- failures$class == agreement_warning_class
  label <- failures$class
  label[own] <- sub("^agreement check ([^:]*): ([^:]*):.*$", "\\2 (check \\1)", failures$message[own])
  kind <- ifelse(own, "warnings of the agreement checks' own calls, not of a method", "warnings of another class, recorded by the harness")
  w <- stats::aggregate(list(count = failures$count), by = list(scenario = failures$scenario, what = label, kind = kind), FUN = sum)
  data.frame(scenario = w$scenario, level = sc$level[match(w$scenario, sc$scenario)], method = "", kind = w$kind, what = w$what,
             count = as.integer(w$count), replications = NA_integer_, stringsAsFactors = FALSE)
}

# The optimizers that mmrm used in the run, for run-information.csv.
optimizers_used <- function(failures) {
  used <- unique(failures$what[failures$kind == "fits by optimizer"])
  if (length(used)) paste(optimizer_names[optimizer_names %in% used], collapse = " ") else "none recorded"
}

# ---- The rules (protocol, "Decision rules") -------------------------------------------------------------

# The one-sided exact binomial p-value of `count` or more among `n` where
# the rate is `rate`.
binomial_p <- function(count, n, rate) stats::pbinom(count - 1, n, rate, lower.tail = FALSE)

# The exact cells of rule 1 (protocol, "Exact cells"): for M1 and M2 the two
# simple treatment effects at the first occasion, and at every occasion with
# no missing posttests; for M7 and M8 the seven contrasts of the first
# occasion, and all 22 with no missing posttests.
exact_cell <- function(method, row, missing) {
  first <- estimands$occasion[row] == "1"
  simple <- estimands$contrast[row] %in% c("Treatment | pretested", "Treatment | unpretested")
  ifelse(method %in% c("M1", "M2"), simple & (first | missing == "none"), first | missing == "none")
}

# The verdict of every check of rules 1 and 3 and of every fit-failure
# test, with its scenario's factors.
# - Rule 1 fails if a one-sided exact binomial test of rate <= .05 has p <
#   .05/C, and is material if that of rate <= .075 has too. In an exact
#   cell the rate is that of the fits that used the unstructured matrix; the
#   cell counts only if at least 99% of the replications did, and a failure
#   there is a defect.
# - Rule 3 fails if a two-sided z test of bias/MCSE has p < .05/C, a defect
#   with no missing posttests or MCAR.
# - A share of failed fits is a documented limitation if a one-sided exact
#   binomial test of share <= .01 has p < .05/C, and a material failure if
#   that of share <= .05 has too (platform amendment).
# - A rate without a successful fit, and a bias whose test cannot be
#   computed (no successful fit, one, or an MCSE of 0), count as failed: a
#   defect where any failure is one, a documented limitation otherwise, and
#   never material (platform amendment, "Rates that cannot be computed").
# [Reading] In an exact cell a rate is not computed when no fit of the
# scenario succeeded. The cell then has no unstructured fit either, but the
# amendment names the exact cells among those where such a failure is a
# defect, so it is one there whatever the share.
# [Reading] An exact cell's rate over the unstructured fits is a second
# reading of the same check, not a further check, so C does not change; the
# class of the check is the graver of the two.
test_table <- function(tests, sc) {
  s <- sc[match(tests$scenario, sc$scenario), ]
  x <- data.frame(rule = tests$rule, s[scenario_label], method = tests$method,
                  occasion = ifelse(is.na(tests$row), "", estimands$occasion[tests$row]),
                  contrast = ifelse(is.na(tests$row), "", estimands$contrast[tests$row]), row = tests$row,
                  replications = tests$n, stringsAsFactors = FALSE, row.names = NULL)
  one <- x$rule == "1"
  three <- x$rule == "3"
  fits <- x$rule == "fit failures"
  computed <- ifelse(three, tests$n >= 2 & is.finite(tests$mcse) & tests$mcse > 0, tests$n > 0) %in% TRUE
  x$statistic <- ifelse(three, tests$bias, tests$count / tests$n)
  x$statistic[!computed & !three] <- NA_real_
  x$mcse <- tests$mcse
  x$mcse[!three] <- rate_mcse(x$statistic[!three], tests$n[!three])
  x$p_value <- ifelse(three, 2 * stats::pnorm(abs(tests$bias / tests$mcse), lower.tail = FALSE),
                      binomial_p(tests$count, tests$n, ifelse(fits, failed_documented, nominal_rate)))
  x$p_material <- ifelse(three, NA_real_, binomial_p(tests$count, tests$n, ifelse(fits, failed_material, material_rate)))
  x$p_value[!computed] <- x$p_material[!computed] <- NA_real_
  x$exact_cell <- one & exact_cell(x$method, tests$row, x$missing) %in% TRUE
  x$unstructured_share <- ifelse(x$exact_cell, tests$n_unstructured / tests$total, NA_real_)
  x$exact_statistic <- ifelse(x$exact_cell & tests$n_unstructured > 0, tests$count_unstructured / tests$n_unstructured, NA_real_)
  counts <- x$exact_cell & (x$unstructured_share >= exact_share) %in% TRUE
  x$p_exact <- ifelse(counts, binomial_p(tests$count_unstructured, tests$n_unstructured, nominal_rate), NA_real_)
  below <- function(p) (p < alpha_family) %in% TRUE
  x$fails <- !computed | below(x$p_value) | below(x$p_exact)
  x$material <- below(x$p_value) & below(x$p_material)
  x$defect <- (three & x$fails & x$missing %in% c("none", "mcar")) | below(x$p_exact) | (x$exact_cell & !computed)
  x$verdict <- ifelse(!x$fails, "pass", ifelse(x$defect, "defect", ifelse(x$material, "material failure", "documented limitation")))
  x$verdict[!computed] <- paste0(x$verdict[!computed], ": cannot be computed")
  # A material rate in an exact cell is both.
  both <- x$defect & x$material
  x$verdict[both] <- "defect and material failure"
  x
}

check_labels <- function(x) {
  paste0("scenario ", x$scenario, " (", x$n, " per group, ", x$missing, "): ", x$method,
         ifelse(nzchar(x$contrast), paste0(" occasion ", x$occasion, " ", x$contrast), " fit failures"))
}
name_checks <- function(x) if (nrow(x)) paste(check_labels(x), collapse = "; ") else ""

# The rows of decisions.csv that are no single check. Each gives its
# `threshold`, what its verdict is judged against, because the harness
# refuses the results of a run in which a decision has no MCSE, threshold,
# or p-value (tools/sim/check-results.R): the level of the tests that the
# row counts, .05/C unless the call says otherwise; for the paired
# difference between M1 and M6, the number of its MCSEs that it must
# exceed; and for an agreement check, the number of failed rows allowed, 0.
# The row of the defects gives .05/C, though it also counts failed rows of
# agreement checks 1 and 3.
decision_row <- function(rule, applies_to, verdict, statistic = NA_real_, mcse = NA_real_, p_value = NA_real_, detail = "",
                         threshold = alpha_family) {
  data.frame(rule = rule, applies_to = applies_to, statistic = statistic, mcse = mcse, p_value = p_value, threshold = threshold,
             verdict = verdict, detail = detail, stringsAsFactors = FALSE)
}

# Consequence (a), a small cell: m* of a method, the smallest of 5, 10, 15,
# and 30 such that the method has no material failure in a main-grid
# scenario whose expected number of posttests observed at the last occasion
# in a treated group is m* or more. A material fit failure counts too.
consequence_a <- function(x) {
  main <- x[x$level == "main grid", , drop = FALSE]
  do.call(rbind, lapply(judged_methods, function(m) {
    bad <- main[main$method == m & main$material, , drop = FALSE]
    clear <- vapply(m_star_values, function(k) !any(bad$expected_last >= k), TRUE)
    call <- paste(if (m %in% c("M1", "M2")) "with y_pre," else "without y_pre,",
                  if (m %in% c("M1", "M7")) "df = \"kenward-roger\"" else "df = \"satterthwaite\"")
    if (!nrow(bad)) {
      return(decision_row("(a)", paste0(m, ", ", call),
                          "no material failure in the main grid: no warning; groups with fewer than 4 observed posttests at an occasion were not studied"))
    }
    if (!any(clear)) {
      return(decision_row("(a)", paste0(m, ", ", call), "a material failure remains at 30 or more observed: no small-cell warning; it is documented",
                          detail = name_checks(bad)))
    }
    k <- min(m_star_values[clear])
    decision_row("(a)", paste0(m, ", ", call),
                 paste0("m* = ", k, ": a classed warning when a group has fewer than ", k, " observed posttests at an occasion"),
                 statistic = k, detail = name_checks(bad))
  }))
}

# Consequence (b): each rule 1 failure of M1 in a MAR scenario with 60 or
# more per group, attributed to the limit of Kenward and Molenberghs (1998)
# only if M1 misses more often than M6 with M1's degrees of freedom by more
# than 2 MCSE of the paired difference. "Any other failure under MAR is
# reported with its cause not established": a row for each, whose `detail`
# says why the comparison with M6 does not bear on it.
# [Reading] "Any other failure under MAR" is every check that a judged method
# fails in a scenario with MAR, S1 included: of rule 1, of rule 3, and of
# the fit-failure rule.
consequence_b <- function(x, paired) {
  mar <- startsWith(x$missing, "mar") & x$fails
  compared <- x$rule == "1" & x$method == "M1" & x$n >= 60
  i <- which(mar & compared)
  first <- if (!length(i)) {
    decision_row("(b)", "failures of M1 with MAR and 60 or more per group", "none")
  } else {
    do.call(rbind, lapply(i, function(k) {
      p <- paired[paired$scenario == x$scenario[k] & paired$row %in% x$row[k], ]
      yes <- (p$difference > attribution_mcse * p$mcse) %in% TRUE
      decision_row("(b)", check_labels(x[k, ]),
                   if (yes) "attributed to the limit of Kenward and Molenberghs (1998)" else "cause not established",
                   p$difference, p$mcse, detail = "M1's miss rate minus that of M6 with M1's degrees of freedom",
                   threshold = attribution_mcse)
    }))
  }
  y <- x[which(mar & !compared), , drop = FALSE]
  if (!nrow(y)) return(rbind(first, decision_row("(b)", "any other failure with MAR", "none")))
  why <- ifelse(y$rule == "3", "a bias, on which the comparison with M6, of miss rates, does not bear",
         ifelse(y$rule == "fit failures", "failed fits, on which the comparison with M6, of miss rates, does not bear",
         ifelse(y$method == "M1", "a miss rate with fewer than 60 per group, for which the protocol attributes none",
         ifelse(y$method == "M2", "a miss rate of M2; the protocol compares M1 with M6",
                "a miss rate without the pretest, for which M6 is not computed"))))
  rbind(first, decision_row("(b)", paste0(check_labels(y), ifelse(y$rule == "3", ", bias", "")), "cause not established", detail = why))
}

attribution_check <- function(paired) {
  p <- paired[is.na(paired$row), ]
  if (nrow(p) != 1L) stop("The attribution check has no single statistic.", call. = FALSE)
  verdict <- if (!is.finite(p$mcse) || !is.finite(p$difference)) "cannot be computed"
    else if (p$difference > attribution_mcse * p$mcse) "as predicted: positive by more than 2 MCSE"
    else if (p$difference < -contradicted_mcse * p$mcse) "contradicted: a defect of the study's M6, which is investigated"
    else "not detected: the help page states the limit from the literature and says that this study did not detect it at these sizes"
  decision_row("attribution check", "S1, 120 per group, the six pretest effects at the second and third occasions", verdict,
               p$difference, p$mcse, detail = paste(p$n, "replications"), threshold = attribution_mcse)
}

# Consequence (c): where M2 or M8 has a material failure and M1 or M7 none.
consequence_c <- function(x) {
  do.call(rbind, lapply(list(c("M2", "M1"), c("M8", "M7")), function(m) {
    key <- function(y) paste(y$rule, y$scenario, y$row)
    bad <- x[x$method == m[[1L]] & x$material, , drop = FALSE]
    bad <- bad[!key(bad) %in% key(x[x$method == m[[2L]] & x$material, , drop = FALSE]), , drop = FALSE]
    decision_row("(c)", paste(m[[1L]], "against", m[[2L]]),
                 if (nrow(bad)) "the help page of df says so and gives the rates" else "not triggered", nrow(bad), detail = name_checks(bad))
  }))
}

# The hint of the first study (protocol, "The hint of section 1"): one
# directional test at an unadjusted .05 that the bias of Treatment |
# pretested at the last occasion, averaged over the MAR scenarios with heavy
# rates at 30 and 60 per group, is negative.
the_hint <- function(x) {
  y <- x[x$rule == "3" & x$method == "M1" & x$level == "main grid" & x$missing == "mar_heavy" & x$n %in% c(30L, 60L) &
           x$occasion == "3" & x$contrast == "Treatment | pretested", , drop = FALSE]
  if (nrow(y) != 2L) stop("The hint's two scenarios were not found.", call. = FALSE)
  value <- mean(y$statistic)
  mcse <- sqrt(sum(y$mcse^2)) / 2
  p <- stats::pnorm(value / mcse)
  decision_row("the hint", "M1, MAR heavy at 30 and 60 per group, Treatment | pretested at the last occasion",
               if (!is.finite(p)) "cannot be computed" else if (p < alpha_test) "described: negative at an unadjusted one-sided .05" else
                 "described: not negative at an unadjusted one-sided .05", value, mcse, p, "mean bias; it triggers nothing",
               threshold = alpha_test)
}

# For each rule and method, the number of checks flagged at an unadjusted
# .05, against the 5% expected by chance: over all of them, and by size,
# missingness, contrast, and occasion, one factor at a time. The binomial
# tests are discrete, so they flag fewer than 5% by chance.
pattern_rows <- function(x) {
  out <- list()
  for (rule in c("1", "3")) for (m in judged_methods) {
    y <- x[x$rule == rule & x$method == m & !is.na(x$p_value), , drop = FALSE]
    if (!nrow(y)) next
    sets <- list(rep("all checks", nrow(y)), paste(y$n, "per group"), paste("missing:", y$missing, y$level), y$contrast,
                 paste("occasion", y$occasion))
    for (set in sets) for (level in unique(set)) {
      p <- y$p_value[set == level]
      out[[length(out) + 1L]] <- decision_row(
        paste("patterns: rule", rule), paste0(m, ", ", level),
        sprintf("described: %d of %d checks with p < .05 (unadjusted), %s expected by chance", sum(p < alpha_test), length(p),
                format(alpha_test * length(p), digits = 4)), mean(p < alpha_test), threshold = alpha_test)
    }
  }
  do.call(rbind, out)
}

# The failed rows of agreement.csv in the agreement checks `k`, and a name
# for each.
failed_agreement <- function(agreement, k) {
  agreement[agreement$check %in% check_names[k] & agreement$passed %in% FALSE, , drop = FALSE]
}
agreement_labels <- function(y) {
  if (nrow(y)) paste0("scenario ", y$scenario, ": ", y$method, " ", y$quantity, " (", y$detail, ")") else character()
}

# What the agreement checks lead to (protocol, "What a failure leads to").
agreement_rows <- function(agreement) {
  leads <- c(c1 = "defect, of the package or of the study code: the amendment that follows says which",
             c2 = "the shortcut is abandoned: an amendment adds scenarios with every effect at zero",
             c3 = "defect, of the package or of the study code: the amendment that follows says which",
             c4 = "defect of the study's M6, which an amendment corrects or withdraws; it does not hold up the function or the tag")
  do.call(rbind, lapply(names(check_names), function(k) {
    bad <- failed_agreement(agreement, k)
    decision_row("agreement check", check_names[[k]], if (nrow(bad)) leads[[k]] else "passed", nrow(bad),
                 detail = paste(agreement_labels(bad), collapse = "; "), threshold = 0)
  }))
}

# decisions.csv: every check of rules 1 and 3 and of the fit-failure rule,
# with its p-values and verdict; then the overall outcome by class, the
# agreement checks, consequences (a) to (c), the attribution check, the
# hint, and the patterns.
decisions_table <- function(x, paired, agreement) {
  got <- table(factor(paste(x$rule, x$method), names(family_counts)))
  if (!identical(as.integer(got), unname(family_counts)) || sum(got) != family_C || sum(x$rule == "fit failures") != 86L ||
      sum(x$exact_cell) != 562L) {
    stop("The rules judge ", sum(got), " quantities in ", sum(x$exact_cell), " exact cells, not the protocol's ", family_C,
         " in 562.", call. = FALSE)
  }
  # `also` names what else belongs to the class. The posted class "Defect"
  # holds a failed agreement check 1 or 3 too, so the row of the defects
  # counts the failed rows of those checks with the failed checks of the
  # rules. A failed check 2 or 4 is not in that class: its own row says what
  # it leads to.
  outcome <- function(name, y, yes, also = character()) {
    n <- nrow(y) + length(also)
    decision_row("outcome", name, if (n) yes else "none", n, detail = paste(c(if (nrow(y)) name_checks(y), also), collapse = "; "))
  }
  bad <- failed_agreement(agreement, c("c1", "c3"))
  rest <- rbind(
    outcome("defects", x[x$defect, ], "v1.0 is not tagged until the cause is found and fixed",
            also = sprintf("agreement check %s, %s", substr(bad$check, 1L, 1L), agreement_labels(bad))),
    outcome("material failures", x[x$material, ], "documented, with whichever of (a) and (c) applies"),
    outcome("documented limitations", x[x$fails & !x$defect & !x$material, ], "documented with the conditions and the rates"),
    agreement_rows(agreement), consequence_a(x), consequence_b(x, paired), attribution_check(paired), consequence_c(x), the_hint(x),
    pattern_rows(x))
  x$applies_to <- c(`1` = "miss rate of the 95% interval", `3` = "bias", `fit failures` = "share of failed fits")[x$rule]
  x$detail <- ""
  x$threshold <- alpha_family
  cols <- c("rule", "applies_to", scenario_label, "method", "occasion", "contrast", "replications", "statistic", "mcse", "p_value",
            "p_material", "exact_cell", "unstructured_share", "exact_statistic", "p_exact", "threshold", "verdict", "detail")
  for (col in setdiff(cols, names(rest))) rest[[col]] <- if (is.character(x[[col]])) "" else NA
  out <- rbind(x[cols], rest[cols])
  rownames(out) <- NULL
  out
}

# ---- The summary ----------------------------------------------------------------------------------------------

# One scenario's part of the summary: the verdicts of its agreement
# comparisons, from its agreement rows `a` (or NULL), and, in the study run
# only, its measures, tests, paired differences, and failures.
summarize_scenario <- function(s, v, a, study_run) {
  c(list(items = agreement_items(a, s, v)), if (study_run) scenario_measures(s, v))
}

# The files of the summary from the scenarios' parts.
combine_scenarios <- function(parts, sc, reps, info, failures, preflight) {
  study_run <- identical(info[["purpose"]], "study")
  bind <- function(name) {
    out <- do.call(rbind, lapply(parts, `[[`, name))
    rownames(out) <- NULL
    out
  }
  agreement <- agreement_summary(bind("items"), preflight, study_run)
  bad <- agreement[agreement$passed %in% FALSE, , drop = FALSE]
  verdict <- if (nrow(bad)) "failed: see agreement.csv" else "passed"
  if (nrow(bad) && !study_run) {
    stop("Agreement check failed: ",
         paste(unique(paste0(bad$check, " (", bad$level, ", ", bad$method, ", ", bad$quantity, "): ", bad$detail)), collapse = "; "),
         ". A failed agreement check is found and settled before the run; this ", info[["purpose"]], " run is not used.",
         call. = FALSE)
  }
  # Outside the study run nothing else is computed.
  if (!study_run) return(list(agreement = agreement, `run-information` = run_information(verdict, reps)))
  tests <- bind("tests")
  tests$total <- reps
  failed <- rbind(bind("failures"), harness_warnings(failures, sc))
  list(agreement = agreement, `run-information` = run_information(verdict, reps, optimizers_used(failed)),
       performance = bind("performance"), decisions = decisions_table(test_table(tests, sc), bind("paired"), agreement),
       failures = failed, scenarios = sc)
}

summarize_mmrm <- function(results, agreement, failures, scenarios, info, preflight = NULL) {
  study_run <- identical(info[["purpose"]], "study")
  sc <- scenarios
  check_preflight(preflight)
  if (is.null(results)) stop("The run has no results.", call. = FALSE)
  if (is.null(agreement) || !nrow(agreement)) {
    stop("Agreement check failed: the run has no agreement rows, so no comparison can be judged.", call. = FALSE)
  }
  runs <- check_results(results)
  if (!identical(runs$scenario, sc$scenario)) stop("The results lack a scenario of the plan.", call. = FALSE)
  if (study_run && nrow(sc) != length(layouts)) stop("A study run has all 28 scenarios.", call. = FALSE)
  if (length(unique(runs$reps)) != 1L) stop("The scenarios differ in their replications.", call. = FALSE)
  where <- split(seq_len(nrow(agreement)), factor(agreement$scenario, sc$scenario))
  parts <- lapply(seq_len(nrow(sc)), function(j) {
    s <- sc[j, , drop = FALSE]
    i <- where[[j]]
    summarize_scenario(s, scenario_values(results, runs$first[j], runs$last[j], s),
                       if (length(i)) agreement[i, , drop = FALSE], study_run)
  })
  combine_scenarios(parts, sc, runs$reps[[1L]], info, failures, preflight)
}
