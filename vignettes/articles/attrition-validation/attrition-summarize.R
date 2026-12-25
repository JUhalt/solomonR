# Summaries for the issue #143 simulation (Pretest x Treatment when
# treatment changes who drops out): the agreement checks, and, in the study
# run only, the performance measures with their Monte Carlo standard errors
# (MCSEs), every test and decision rule (D1 to D8), the patterns, the
# failures and warnings, the scenario table, and the study's part of
# run-information.csv.
#
# Sourced by attrition-simulation.R, whose constants, scenario table,
# layouts, and targets it uses; it defines functions only. It is base R,
# because the harness does not load the package in its summary stage
# (tools/sim/contract.R).
#
# What may be reported depends on the run's purpose (protocol, "Timing
# gate"; "Order" under "Platform"; and "Disclosed runs"). In code-testing
# runs (purpose "test", which includes the smoke mode of
# tools/check-validation-scripts.R) and in the timing gate,
# summarize_attrition() reports the agreement checks and the run
# information only: no performance measure, no decision, and no count of
# failures. There agreement.csv is aggregated over the scenarios of a part,
# without the number of comparisons (a comparison is skipped where a fit
# failed, so a count could stand in for a count of failures).
#
# A replication stores each comparison's two values, and whether the
# comparison was made; no verdict. The verdicts are computed here alone,
# with the protocol's tolerances, written here as numbers. A check fails
# when a difference exceeds its tolerance; when one of its two values is
# missing, or both are where every fit gave its values; when it was not
# made on exactly the replications that the protocol names; when it was
# skipped although no fit that it needs had failed; and when a scenario
# made no finite comparison at all. A code-testing run and the timing gate
# stop at any failed check, and every summary stops if the run has no
# agreement row at all. In the study run, a failed check 1, 2, or 4 is a
# defect (rule D1) that voids every verdict of decisions.csv but those of
# D1 and D8, and a failed check 3 withholds every measure of its part (rule
# D8).
#
# Sources (APA 7):
# Bradley, J. V. (1978). Robustness? British Journal of Mathematical and
#   Statistical Psychology, 31(2), 144-152.
#   https://doi.org/10.1111/j.2044-8317.1978.tb00581.x
# Efron, B., & Stein, C. (1981). The jackknife estimate of variance. The
#   Annals of Statistics, 9(3), 586-596.
#   https://doi.org/10.1214/aos/1176345462
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086
# What Works Clearinghouse. (2022). What Works Clearinghouse procedures and
#   standards handbook, version 5.0 (WWC 2022008REV). U.S. Department of
#   Education, Institute of Education Sciences, National Center for
#   Education Evaluation and Regional Assistance.
#   https://ies.ed.gov/ncee/wwc/Handbooks

# ---- Constants of the rules (protocol, "Decision rules") ---------------------------------

alpha_test <- 0.05
# One family of C tests, each at .05/C: the tests of rules B, L, and C.
family_counts <- c(B = 526L, L = 274L, C = 96L)
family_C <- 896L
alpha_family <- alpha_test / family_C
# Rule B's material margin: 0.02 SD for gaussian contrasts and I-hat, and
# 0.02 times the SD of a binary outcome of prevalence .3 for risk
# differences.
# [Reading] The protocol writes "0.02 x sqrt(.3 x .7) = 0.0092"; the product
# (0.009165) is used, not its rounded value.
material_departure <- c(gaussian = 0.02, risk = 0.02 * sqrt(0.3 * 0.7))
nominal_rate <- 0.05           # rules L and C
material_rate <- 0.075         # rules L and C, material (Bradley, 1978)
failed_documented <- 0.01      # rule D7's tiers
failed_material <- 0.05
reference_bias_sd <- 0.05      # the descriptive share of |I-hat| (What Works Clearinghouse, 2022)
# A target counts as 0 for rule L below this value. The targets that the
# protocol states as 0 are computed with q0, a rate rounded to six decimals,
# so some differ from 0, by at most 1.7e-9; the smallest other judged target
# is 0.0088.
zero_target <- 1e-5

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
    k <- length(layout_keys[[r$values[[j]]]])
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

# The preflight's stops (plan/preflight.csv, read as text). Every summary
# needs them all, each passed: the 115 checks of the targets against data
# (protocol, "Preflight check of the targets"), and the others of
# preflight_attrition(), the 21 sets of posted numbers against the
# integrated values and the 4 checks of the packages.
preflight_target_checks <- 115L
preflight_posted_checks <- 21L
preflight_package_checks <- 4L
check_preflight <- function(preflight) {
  if (is.null(preflight) || !all(c("check", "passed", "detail") %in% names(preflight)) || !nrow(preflight)) {
    stop("The preflight's checks (plan/preflight.csv) are missing.", call. = FALSE)
  }
  n <- sum(startsWith(preflight$check, "target: "))
  if (n != preflight_target_checks || anyDuplicated(preflight$check)) {
    stop("The preflight has ", n, " checks of the targets, not the protocol's ", preflight_target_checks,
         ", or repeats one.", call. = FALSE)
  }
  posted <- sum(startsWith(preflight$check, "posted value: "))
  packages <- nrow(preflight) - n - posted
  if (posted != preflight_posted_checks || packages != preflight_package_checks) {
    stop("The preflight has ", posted, " checks of the posted values and ", packages, " of the packages, not ",
         preflight_posted_checks, " and ", preflight_package_checks, ".", call. = FALSE)
  }
  if (!all(as.logical(preflight$passed) %in% TRUE)) stop("A preflight check did not pass.", call. = FALSE)
  preflight
}

# One scenario's rows as matrices, one row per layout row and one column per
# replication.
scenario_values <- function(results, from, to, s) {
  lay <- layouts[[s$scenario]]
  i <- seq.int(from, to)
  m <- function(col) matrix(results[[col]][i], nrow(lay))
  out <- lapply(c(status = "status", estimate = "estimate", std_error = "std_error", df = "df", p_value = "p_value",
                  conf_low = "conf_low", conf_high = "conf_high"), m)
  c(list(lay = lay, reps = length(i) %/% nrow(lay)), out)
}

# ---- Agreement checks ------------------------------------------------------------------------

# The tolerance of each comparison as the protocol states it ("Agreement
# checks"; for MU's own values in part D, Amendment 1), absolute: check 1,
# 1e-8; check 2, 1e-10 for the rows of the contrasts and the observed
# proportions and 1e-8 for the other quantities, and 1e-6 for MU's own
# values in part D and for everything in part C; check 3, 1e-10 for the glm
# and 1e-6 for the mixed model; check 4, exact.
# [Reading] The protocol's "within 1e-10" is absolute for the standard
# errors too, and check 3's "I-hat and the shifts must not change" has
# check 3's own tolerance.
protocol_tolerance <- function(lay, part) {
  n <- match(lay$check, check_names)
  rows <- lay$quantity %in% c(rows_of_effects, "observed proportions")
  iterated <- part == "C" | lay$quantity %in% mu_own_quantities
  ifelse(n == 1L, 1e-8,
         ifelse(n == 2L, ifelse(iterated, 1e-6, ifelse(rows, 1e-10, 1e-8)),
                ifelse(n == 3L, if (part == "C") 1e-6 else 1e-10, 0)))
}

# The replications on which each comparison must have been made: every one,
# the first 20, or the first (protocol, "Agreement checks"), among a run's
# `reps`.
required_reps <- function(made, reps) {
  unname(c(every = reps, `first 20` = min(20L, reps), first = min(1L, reps))[made])
}

# The verdict of each comparison of one scenario's agreement layout, over
# its replications: `a` holds the scenario's agreement rows (or NULL), and
# `v` its values (scenario_values()), which say where a fit failed.
agreement_items <- function(a, s, v) {
  lay <- agreement_layouts[[s$scenario]]
  k <- nrow(lay)
  tol <- protocol_tolerance(lay, s$part)
  need <- required_reps(lay$made, v$reps)
  if (is.null(a)) a <- data.frame(rep = integer(), item = integer(), made = logical(), package = numeric(), direct = numeric())
  if (anyNA(a$item) || any(a$item < 1L | a$item > k) || anyNA(a$rep) || any(a$rep < 1L | a$rep > v$reps) || anyNA(a$made)) {
    stop("Scenario ", s$scenario, " has agreement rows that its layout does not have.", call. = FALSE)
  }
  # Made on exactly the replications that the protocol names.
  misplaced <- tabulate(a$item, k) != need | tabulate(a$item[a$rep > need[a$item]], k) > 0L |
    tabulate(a$item[duplicated(a$rep * (k + 1) + a$item)], k) > 0L
  # Where a method's fit stopped (every row of the method then has the same
  # status), and where one of its values is not defined. MA's rows include
  # I-hat, and the data rows are taken with it.
  stopped <- undefined <- list()
  for (m in c("MA", "MU")) {
    rows <- v$lay$method == m & v$lay$type != "data"
    st <- v$status[rows, , drop = FALSE]
    stopped[[m]] <- st[1L, ] %in% status_codes[c("error", "not_converged")]
    own <- if (m == "MA") v$lay$method == "data" else rep(FALSE, nrow(v$lay))
    undefined[[m]] <- colSums(st != status_codes[["ok"]]) > 0 |
      colSums(v$status[own, , drop = FALSE] != status_codes[["ok"]]) > 0
  }
  in_rep <- function(flags, i) {
    needs <- lay$needs[a$item[i]]
    (grepl("MA", needs, fixed = TRUE) & flags$MA[a$rep[i]]) | (grepl("MU", needs, fixed = TRUE) & flags$MU[a$rep[i]])
  }
  # A comparison that was not made is excused only where a fit that it needs
  # had stopped, or, for check 4, where no pretested participant was lost.
  not_made <- which(!a$made)
  excused <- in_rep(stopped, not_made)
  c4 <- lay$check[a$item[not_made]] == check_names[["c4"]]
  if (any(c4)) {
    kept <- colSums(v$estimate[v$lay$contrast == "analyzed" & grepl(" pretested$", v$lay$comparison), , drop = FALSE])
    excused <- excused | (c4 & kept[a$rep[not_made]] == s$n * length(arm_labels(s)))
  }
  skipped <- tabulate(a$item[not_made[!excused]], k) > 0L
  # The comparisons that were made.
  made <- which(a$made)
  d <- abs(a$package[made] - a$direct[made])
  same <- (is.infinite(a$package[made]) & a$package[made] == a$direct[made]) %in% TRUE
  both_missing <- is.na(a$package[made]) & is.na(a$direct[made])
  ok <- (d <= tol[a$item[made]]) %in% TRUE | same | (both_missing & in_rep(undefined, made))
  finite <- is.finite(d)
  largest <- rep(NA_real_, k)
  if (any(finite)) {
    x <- tapply(d[finite], factor(a$item[made][finite], seq_len(k)), max)
    largest[] <- as.numeric(x)
  }
  # Nothing to compare: in every replication that the protocol names, a fit
  # that the comparison needs had stopped (or, for check 4, none was lost).
  nothing <- tabulate(a$item[not_made[excused]], k) == need & !misplaced
  data.frame(scenario = s$scenario, part = s$part, lay[c("check", "method", "quantity")], tolerance = tol,
             comparisons = tabulate(a$item[made], k), max_diff = largest,
             beyond = tabulate(a$item[made][!ok], k) > 0L, skipped = skipped, misplaced = misplaced,
             never = tabulate(a$item[made][finite], k) == 0L & !nothing, nothing = nothing, stringsAsFactors = FALSE)
}

# agreement.csv: the preflight's checks first; then, in the study run, one
# row per scenario, check, method, and quantity, with the number of
# comparisons, and outside it one row per part, check, method, and quantity,
# without that number. Each row gives the tolerance, the largest difference
# (absolute), and the verdict; `detail` says why a check failed, and, for
# a row over several scenarios, in which. Where a fit that a comparison
# needs had stopped in every replication, a code-testing run and the gate
# fail the check, since they exist to make it; in the study run the row has
# no verdict (NA), and the rules for quantities that cannot be computed
# apply to the scenario (verdict_of()).
agreement_summary <- function(items, preflight, study_run) {
  pre <- data.frame(check = paste("preflight:", preflight$check), part = "", scenario = NA_integer_, method = "",
                    quantity = "", tolerance = NA_real_, comparisons = NA_integer_, max_diff = NA_real_,
                    passed = as.logical(preflight$passed), detail = preflight$detail, stringsAsFactors = FALSE)
  out <- pre
  if (!is.null(items) && nrow(items)) {
    by <- paste(if (study_run) items$scenario else items$part, items$check, items$method, items$quantity, sep = "\r")
    group <- match(by, unique(by))
    x <- items[!duplicated(by), , drop = FALSE]
    if (!identical(x$tolerance[group], items$tolerance)) stop("One row of agreement.csv would pool two tolerances.", call. = FALSE)
    reasons <- c(beyond = "a difference exceeds the tolerance, or a value is missing",
                 skipped = "a comparison was not made although no fit that it needs had failed",
                 misplaced = "not made on exactly the replications that the protocol names",
                 never = "a comparison was never made with finite values",
                 nothing = "not compared: a fit that it needs had stopped in every replication")
    why <- vapply(names(reasons), function(r) {
      text <- rep("", nrow(x))
      for (g in unique(group[items[[r]]])) {
        text[[g]] <- paste0(reasons[[r]], if (!study_run) {
          paste0(" (scenarios ", paste(unique(items$scenario[group == g & items[[r]]]), collapse = " "), ")")
        })
      }
      text
    }, character(nrow(x)))
    why <- matrix(why, nrow(x), dimnames = list(NULL, names(reasons)))
    counts <- if (study_run) setdiff(names(reasons), "nothing") else names(reasons)
    failed <- rowSums(why[, counts, drop = FALSE] != "") > 0L
    largest <- tapply(ifelse(is.finite(items$max_diff), items$max_diff, -Inf), group, max)
    out <- rbind(pre, data.frame(
      check = x$check, part = x$part, scenario = if (study_run) x$scenario else NA_integer_, method = x$method,
      quantity = x$quantity, tolerance = x$tolerance,
      comparisons = if (study_run) as.integer(tapply(items$comparisons, group, sum)) else NA_integer_,
      max_diff = ifelse(is.finite(largest), as.numeric(largest), NA_real_),
      passed = ifelse(failed, FALSE, ifelse(nzchar(why[, "nothing"]), NA, TRUE)),
      detail = apply(why, 1L, function(w) paste(w[nzchar(w)], collapse = "; ")), stringsAsFactors = FALSE))
  }
  rownames(out) <- NULL
  if (!study_run) out$comparisons <- NULL
  out
}

# ---- Run information ----------------------------------------------------------------------------

# The study's part of run-information.csv: the versions of the packages
# behind the fits, from the Version field only, and the constants of the
# rules with what D7 needs at this run's R. The harness adds the rest.
version_of <- function(pkg) {
  v <- suppressWarnings(utils::packageDescription(pkg, fields = "Version"))
  if (is.null(v) || length(v) != 1L || is.na(v)) "not installed" else as.character(v)
}
# The smallest number of failures, or rejections, among n at which the
# one-sided exact binomial test of a rate <= `rate` has p < .05/C.
smallest_count <- function(n, rate) stats::qbinom(alpha_family, n, rate, lower.tail = FALSE) + 1
run_information <- function(verdict, reps) {
  packages <- c("mmrm", "TMB", "Matrix", "nlme", "sandwich", "clubSandwich", "withr")
  constants <- c(
    family_tests = family_C, family_tests_B = family_counts[["B"]], family_tests_L = family_counts[["L"]],
    family_tests_C = family_counts[["C"]], level_of_each_test = format(alpha_family, digits = 15),
    material_departure_gaussian = material_departure[["gaussian"]],
    material_departure_risk = format(material_departure[["risk"]], digits = 15), material_rate = material_rate,
    failed_share_documented = failed_documented, failed_share_material = failed_material,
    failed_fits_documented_at_this_R = smallest_count(reps, failed_documented),
    failed_fits_material_at_this_R = smallest_count(reps, failed_material), reference_bias_sd = reference_bias_sd)
  data.frame(item = c(paste0(packages, "_version"), names(constants), "agreement_checks", "summarize_sha256"),
             value = c(vapply(packages, version_of, ""), as.character(constants), verdict,
                       sim_sha256_text(file.path(at_dir, "attrition-summarize.R"))), stringsAsFactors = FALSE)
}

# ---- What is judged (protocol, "Decision rules", the table of the three rules) ---------------------

# For each row of a scenario's layout: its target and true value, and
# whether rules B, L, and C judge it. Rule B judges I-hat once (at the row
# of I-fixed), and rule C each of its two intervals.
judged_rows <- function(s) {
  lay <- layouts[[s$scenario]]
  target <- target_values(s)
  truth <- ifelse(lay$type == "effect", true_values(s, s$effects, lay), NA_real_)
  described <- s$mech %in% c("M6", "M7")
  effect <- lay$type == "effect"
  MA <- effect & lay$method == "MA"
  MU <- effect & lay$method == "MU"
  is <- function(...) lay$contrast %in% c(...)
  pretested <- is("Treatment | pretested")
  unpretested <- is("Treatment | unpretested")
  default <- MA & lay$center == "analyzed"
  raw <- MU & is(contrasts_pretest)
  raw_simple <- MU & is(contrasts_pretest[1:2])
  bias <- lay$type == "bias"
  bias_once <- bias & lay$interval == "I-fixed"
  pxt <- effect & is(contrast_pxt)
  B <- switch(s$part,
    A = if (described) pxt | bias_once | raw_simple else
      pxt | (effect & pretested) | (MA & unpretested) | default | raw_simple | bias_once,
    B = pxt | (effect & pretested) | (MA & unpretested) | default | raw | bias_once,
    C = pxt | (effect & is(contrast_change)) | (MA & (pretested | unpretested)) | bias_once,
    D = (MU & pxt) | raw_simple)
  L <- B & effect & s$part != "D" & abs(target) < zero_target & truth == 0
  C <- bias & !described
  data.frame(target = target, truth = truth, B = B, L = L %in% TRUE, C = C)
}

# The rows whose failure makes a replication a failed fit of method `m`
# (protocol, "Failures and warnings"): its judged quantities; I-hat, with
# both intervals, counts with MA.
# [Reading] In part D no quantity of MA is judged, but the protocol counts
# two methods in each of the 50 scenarios, so there each of MA's seven
# standardized contrasts counts. The pretest effects at the observed center
# do not, as in the other parts.
failure_rows <- function(s, m, judged) {
  lay <- layouts[[s$scenario]]
  if (s$part == "D" && m == "MA") return(lay$method == "MA" & lay$type == "effect" & lay$center != "observed")
  (judged$B & lay$method == m) | (judged$C & lay$method == m)
}

# The judged rows of every scenario, and the check that they are the
# protocol's 526, 274, and 96 tests.
judged_all <- function() {
  out <- lapply(seq_len(nrow(scenarios)), function(i) judged_rows(scenarios[i, , drop = FALSE]))
  got <- c(B = sum(vapply(out, function(j) sum(j$B), 0L)), L = sum(vapply(out, function(j) sum(j$L), 0L)),
           C = sum(vapply(out, function(j) sum(j$C), 0L)))
  if (!identical(got, family_counts) || sum(got) != family_C) {
    stop("The rules judge ", paste(names(got), got, collapse = ", "), " quantities, not the protocol's ",
         paste(names(family_counts), family_counts, collapse = ", "), ".", call. = FALSE)
  }
  out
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

row_label <- c("method", "center", "occasion", "comparison", "contrast", "interval")

# performance rows: one per value, with the scenario's factors, the target
# and the true value, and whether a rule judges it.
performance_rows <- function(s, label, measure, estimate, mcse, n, role = "described", target = NA, truth = NA,
                             note = "") {
  if (!nrow(label)) return(NULL)
  mcse <- as.numeric(mcse)
  bad <- !(is.finite(mcse) & mcse > 0)
  note <- rep_len(note, nrow(label))
  note[bad] <- ifelse(nzchar(note[bad]), paste0(note[bad], "; the MCSE is 0 or not defined"), "the MCSE is 0 or not defined")
  data.frame(scenario = s$scenario, part = s$part, mech = s$mech, n = s$n, rho = s$rho, effects = s$effects,
             label[row_label], measure = measure, estimate = as.numeric(estimate), mcse = mcse, mcse_note = note,
             n_success = as.integer(n), target = as.numeric(target), truth = as.numeric(truth), role = role,
             stringsAsFactors = FALSE)
}

rate_mcse <- function(p, n) sqrt(p * (1 - p) / n)

# Every measure of one scenario, and what the tests need. Each measure uses
# the replications in which its own method returned the quantity (status
# "ok"); their number is `n_success`.
# [Reading] The protocol's "a replication enters a comparison only if every
# method compared there returned the quantity" then has no further case: no
# performance measure compares two methods.
scenario_measures <- function(s, v, judged) {
  lay <- v$lay
  effect <- lay$type == "effect"
  bias <- lay$type == "bias"
  once <- bias & lay$interval == "I-fixed"
  use <- v$status == status_codes[["ok"]]
  out <- list()
  add <- function(x) out[[length(out) + 1L]] <<- x
  role <- function(rule) ifelse(judged[[rule]], paste("judged by rule", rule), "described")
  emit <- function(rows, measure, value, mcse, n, role = "described", note = "", interval = TRUE) {
    i <- which(rows)
    label <- lay[i, row_label, drop = FALSE]
    if (!interval) label$interval <- ""
    pick <- function(x) if (length(x) == nrow(lay)) x[i] else x
    add(performance_rows(s, label, measure, pick(value), pick(mcse), pick(n), pick(role), judged$target[i], judged$truth[i],
                         note))
  }
  # Departure and bias.
  b <- row_stats(v$estimate, use)
  mean_mcse <- b$sd / sqrt(b$n)
  has_target <- !is.na(judged$target)
  emit((effect | once) & has_target, "departure", b$mean - judged$target, mean_mcse, b$n, role("B"), interval = FALSE)
  emit(effect, "bias", b$mean - judged$truth, mean_mcse, b$n)
  # Rejection where the true value is 0, and coverage.
  zero <- effect & judged$truth == 0
  rejected <- (v$p_value < alpha_test) & use
  n_rejected <- rowSums(rejected, na.rm = TRUE)
  rate <- n_rejected / b$n
  emit(zero, "rejection_rate", rate, rate_mcse(rate, b$n), b$n, role("L"))
  population <- ifelse(bias, judged$target, judged$truth)
  covered <- (v$conf_low <= population & population <= v$conf_high) & use
  n_missed <- b$n - rowSums(covered, na.rm = TRUE)
  coverage <- 1 - n_missed / b$n
  emit(effect | bias, "coverage", coverage, rate_mcse(coverage, b$n), b$n, role("C"))
  # Empirical and model standard errors, and the relative error.
  emit(effect | once, "empirical_se", b$sd, b$sd / sqrt(2 * pmax(b$n - 1, 0)), b$n, interval = FALSE)
  se2 <- v$std_error^2
  se2[!use] <- 0
  total <- rowSums(se2)
  model <- sqrt(total / b$n)
  loo_model <- sqrt((total - se2) / (b$n - 1))
  emit(effect | bias, "model_se", model, row_jackknife(loo_model, use), b$n, note = "jackknife MCSE")
  dev <- v$estimate - b$mean
  dev[!use] <- 0
  ss <- rowSums(dev^2)
  # The leave-one-out SD: without value i, the sum of squares about the
  # mean is ss - dev_i^2 n / (n - 1).
  loo_sd <- sqrt(pmax(ss - dev^2 * b$n / (b$n - 1), 0) / (b$n - 2))
  emit(effect | bias, "model_se_relative_error", 100 * (model / b$sd - 1),
       row_jackknife(100 * (loo_model / loo_sd - 1), use), b$n, note = "jackknife MCSE, percent")
  # Power in E1 for both Pretest x Treatment contrasts: parts A to C from
  # E0's estimates moved by E1's true value, with the same standard errors
  # and degrees of freedom (protocol, "Why E1 is not run in parts A to C");
  # part D from its E1 scenarios.
  pxt <- effect & lay$contrast == contrast_pxt
  if (s$part != "D") {
    move <- true_values(s, "E1", lay)
    p1 <- 2 * stats::pt(-abs((v$estimate + move) / v$std_error), v$df)
    pw <- rowSums((p1 < alpha_test) & use, na.rm = TRUE) / b$n
    emit(pxt, "power_E1", pw, rate_mcse(pw, b$n), b$n, note = "from E0, moved by the true value under E1")
  } else if (s$effects == "E1") {
    emit(pxt, "power_E1", rate, rate_mcse(rate, b$n), b$n)
  }
  # Descriptive quantities.
  described <- function(contrast, measure, f, note = "") {
    i <- which(lay$type == "data" & lay$contrast == contrast)
    x <- v$estimate[i, , drop = FALSE]
    ok <- is.finite(x)
    r <- f(x, ok)
    label <- lay[i, row_label, drop = FALSE]
    label$method <- "MA"
    add(performance_rows(s, label, measure, r$value, r$mcse, rowSums(ok), note = note))
  }
  share <- function(flag) function(x, ok) {
    p <- rowSums(flag(x) & ok, na.rm = TRUE) / rowSums(ok)
    list(value = p, mcse = rate_mcse(p, rowSums(ok)))
  }
  if (s$mech %in% c("M0", "M1")) {
    described("bias_sd", "share_I_at_least_0.05_SD", share(function(x) abs(x) >= reference_bias_sd))
  }
  below <- share(function(x) x < alpha_test)
  # [Reading] With two treatments, the element's test of loss by arm is
  # Fisher's test of a table of three conditions, whose p-value the package
  # simulates (decision record, section 5).
  described("loss_test_p", "rejection_rate_loss_by_arm", below,
            if (s$k > 1L) "the package's p-value is simulated from 10,000 tables, with a seed of its own" else "")
  described("equal_shifts_p", "rejection_rate_equal_shifts", below)
  described("g", "mean_g", function(x, ok) { r <- row_stats(x, ok); list(value = r$mean, mcse = r$sd / sqrt(r$n)) })
  described("g", "sd_g", function(x, ok) { r <- row_stats(x, ok); list(value = r$sd, mcse = r$sd / sqrt(2 * pmax(r$n - 1, 0))) })
  # The failed fits of each method.
  methods <- c("MA", "MU")
  failed <- lapply(methods, function(m) {
    rows <- failure_rows(s, m, judged)
    colSums(v$status[rows, , drop = FALSE] != status_codes[["ok"]]) > 0
  })
  n_failed <- vapply(failed, sum, 0L)
  label <- data.frame(method = methods, center = "", occasion = "", comparison = "", contrast = "any judged quantity",
                      interval = "", stringsAsFactors = FALSE)
  share_failed <- n_failed / v$reps
  add(performance_rows(s, label, "failure_share", share_failed, rate_mcse(share_failed, v$reps), v$reps,
                       "judged by rule D7"))
  test_rows <- function(rule) {
    i <- which(judged[[rule]])
    data.frame(rule = rep(rule, length(i)), scenario = rep(s$scenario, length(i)), lay[i, row_label], stringsAsFactors = FALSE)
  }
  iB <- which(judged$B)
  B <- test_rows("B")
  B$interval <- rep("", nrow(B))
  tests <- list(
    B = cbind(B, n = b$n[iB], statistic = (b$mean - judged$target)[iB], target = judged$target[iB], mcse = mean_mcse[iB]),
    L = cbind(test_rows("L"), n = b$n[judged$L], count = n_rejected[judged$L]),
    C = cbind(test_rows("C"), n = b$n[judged$C], count = n_missed[judged$C]),
    D7 = data.frame(rule = "D7", scenario = s$scenario, label, n = v$reps, count = n_failed, stringsAsFactors = FALSE))
  list(performance = do.call(rbind, out), tests = tests, failures = scenario_failures(s, v, judged, failed))
}

# failures.csv, one scenario: for each stored quantity of the methods, the
# replications and the number with each status; for each method, the
# replications that count as failed fits (rule D7); and the warnings of the
# methods' calls by class.
scenario_failures <- function(s, v, judged, failed) {
  lay <- v$lay
  i <- which(lay$type != "data")
  count <- function(code) as.integer(rowSums(v$status[i, , drop = FALSE] == status_codes[[code]]))
  one <- function(label, kind, count, undefined = NA, error = NA, not_converged = NA) {
    data.frame(scenario = s$scenario, part = s$part, kind = kind, label[row_label], replications = v$reps, count = count,
               undefined = undefined, error = error, not_converged = not_converged, stringsAsFactors = FALSE)
  }
  bad <- as.integer(rowSums(v$status[i, , drop = FALSE] != status_codes[["ok"]]))
  w <- which(lay$type == "data" & lay$contrast == "warnings")
  methods <- data.frame(method = c("MA", "MU"), center = "", occasion = "", comparison = "", contrast = "any judged quantity",
                        interval = "", stringsAsFactors = FALSE)
  warned <- lay[w, , drop = FALSE]
  warned$contrast <- warned$comparison
  warned$comparison <- ""
  out <- rbind(one(methods, "failed fits (rule D7)", vapply(failed, sum, 0L)),
               one(lay[i, ], "values not returned", bad, count("undefined"), count("error"), count("not_converged")),
               one(warned, "warnings of the method's calls, by class", as.integer(rowSums(v$estimate[w, , drop = FALSE]))))
  rownames(out) <- NULL
  out
}

# The warnings that the harness recorded: those of a class that the script
# does not count, and, apart from them, those of the agreement checks' own
# calls, which routed() signals again under one class with the check and the
# warning's own class in the message.
harness_warnings <- function(failures, sc) {
  if (is.null(failures) || !nrow(failures)) return(NULL)
  own <- failures$class == agreement_warning_class
  label <- failures$class
  label[own] <- sub("^agreement check ([^:]*): ([^:]*):.*$", "\\2 (check \\1)", failures$message[own])
  kind <- ifelse(own, "warnings of the agreement checks' own calls, not of a method", "warnings of another class, recorded by the harness")
  w <- stats::aggregate(list(count = failures$count), by = list(scenario = failures$scenario, contrast = label, kind = kind), FUN = sum)
  data.frame(scenario = w$scenario, part = sc$part[match(w$scenario, sc$scenario)], kind = w$kind, method = "", center = "",
             occasion = "", comparison = "", contrast = w$contrast, interval = "", replications = NA_integer_,
             count = as.integer(w$count), undefined = NA_integer_, error = NA_integer_, not_converged = NA_integer_,
             stringsAsFactors = FALSE)
}

# The share of data sets with |I-hat| >= 0.05 SD under M0 and M1 by n, over
# both mechanisms and both values of rho (protocol, "Performance measures",
# descriptive): the mean of the scenarios' shares.
share_by_n <- function(perf) {
  x <- perf[perf$measure == "share_I_at_least_0.05_SD", , drop = FALSE]
  if (!nrow(x)) return(NULL)
  do.call(rbind, lapply(sort(unique(x$n)), function(n) {
    y <- x[x$n == n, , drop = FALSE]
    s <- data.frame(scenario = NA_integer_, part = "A", mech = paste(sort(unique(y$mech)), collapse = " "), n = n,
                    rho = NA_real_, effects = "E0", stringsAsFactors = FALSE)
    performance_rows(s, y[1L, row_label, drop = FALSE], "share_I_at_least_0.05_SD", mean(y$estimate),
                     sqrt(sum(y$mcse^2)) / nrow(y), sum(y$n_success),
                     note = paste("the mean of", nrow(y), "scenarios' shares"))
  }))
}

# ---- The tests (protocol, "The three rules" and "Further points about the rules") ---------------------

# The one-sided exact binomial p-value of `count` or more among `n` where
# the rate is `rate`.
binomial_p <- function(count, n, rate) stats::pbinom(count - 1, n, rate, lower.tail = FALSE)

# The verdicts of the tests. A quantity that no replication returned cannot
# be computed: its test counts as a material failure (protocol, "Quantities
# that cannot be computed").
# [Reading] So does, for rule B, one that a single replication returned: its
# departure has no MCSE. The exact binomial tests of rules L, C, and D7 need
# no MCSE, so they are made with one replication as with more.
verdict_of <- function(departs, material, computed) {
  ifelse(!computed, "material failure: cannot be computed",
         ifelse(material, "material failure", ifelse(departs, "departs", "pass")))
}

# Rule B: a two-sided z test of the departure over its MCSE, and a one-sided
# one of its excess over the margin. With an MCSE of 0 (every estimate the
# same), a departure of 0 passes and any other fails.
test_B <- function(x, sc) {
  margin <- unname(material_departure[ifelse(sc$part[match(x$scenario, sc$scenario)] == "D", "risk", "gaussian")])
  ratio <- function(a) ifelse(x$mcse > 0, a / x$mcse, ifelse(a > 0, Inf, -Inf))
  size <- abs(x$statistic)
  x$p_value <- 2 * stats::pnorm(ifelse(x$mcse > 0, size / x$mcse, ifelse(size > 0, Inf, 0)), lower.tail = FALSE)
  x$p_material <- stats::pnorm(ratio(size - margin), lower.tail = FALSE)
  x$margin <- margin
  computed <- x$n >= 2 & is.finite(x$statistic) & is.finite(x$mcse)
  finish_test(x, computed)
}
# Rules L and C: exact binomial tests of the rate of rejection, or of the
# intervals that miss the population I, against .05 and .075. Neither has a
# test in part D, so there is none where rule D8 withholds parts A to C.
test_rate <- function(x, lower = nominal_rate, upper = material_rate) {
  if (is.null(x) || !nrow(x)) return(NULL)
  computed <- x$n > 0
  x$statistic <- ifelse(computed, x$count / x$n, NA_real_)
  x$target <- lower
  x$mcse <- rate_mcse(x$statistic, x$n)
  x$p_value <- binomial_p(x$count, x$n, lower)
  x$p_material <- binomial_p(x$count, x$n, upper)
  x$margin <- upper
  finish_test(x, computed)
}
finish_test <- function(x, computed) {
  x$p_value[!computed] <- NA_real_
  x$p_material[!computed] <- NA_real_
  x$material <- !computed | x$p_material < alpha_family
  # A material test's p-value is never below the documented tier's; a
  # material failure is one that also departs.
  x$departs <- !computed | x$p_value < alpha_family
  x$material <- x$material & x$departs
  x$verdict <- verdict_of(x$departs, x$material, computed)
  x$count <- NULL
  x
}

# The rules' tests with their scenario's factors and what each leads to
# (protocol, "What each outcome leads to").
test_table <- function(tests, sc) {
  bind <- function(rule) do.call(rbind, lapply(tests, `[[`, rule))
  out <- rbind(test_B(bind("B"), sc), test_rate(bind("L")), test_rate(bind("C")),
               test_rate(bind("D7"), failed_documented, failed_material))
  s <- sc[match(out$scenario, sc$scenario), ]
  out <- data.frame(out["rule"], s[c("part", "mech", "n", "rho", "effects")], out[setdiff(names(out), c("rule", "n"))],
                    replications = out$n, stringsAsFactors = FALSE)
  about_I <- about_bias(out)
  exact <- out$mech %in% setdiff(unique(sc$mech[sc$part == "A"]), c("M6", "M7")) & out$part == "A" | out$part %in% c("B", "D")
  minor <- out$departs & !out$material
  to <- function(rule, when) ifelse(when, rule, "")
  leads <- cbind(to("D1", out$rule == "B" & out$material & exact), to("D2", out$rule != "D7" & minor),
                 to("D3", out$rule == "B" & out$material & about_I), to("D4", out$rule == "B" & out$material & !exact),
                 to("D5", out$rule == "L" & out$material), to("D6", out$rule == "C" & out$departs),
                 to("D7", out$rule == "D7" & out$departs))
  out$leads_to <- apply(leads, 1L, function(r) paste(r[nzchar(r)], collapse = " "))
  out$verdict[out$rule == "D7" & out$departs & !out$material] <- "documented limitation"
  rownames(out) <- NULL
  out
}

# [Reading] The claims about I (rules D1 and D3): the adjusted Pretest x
# Treatment, its change between the occasions, and I-hat.
about_bias <- function(x) {
  x$contrast == bias_label | (x$method == "MA" & x$contrast %in% c(contrast_pxt, contrast_change))
}

# ---- The decision rules D1 to D8 (protocol, "What each outcome leads to") -------------------------------

# Rule D6, for one function: I-fixed if none of its coverage tests
# departs; otherwise I-delta, if none of its own departs; otherwise I
# without an interval.
decide_interval <- function(x) {
  departs <- function(interval) sum(x$departs[x$interval == interval])
  if (!departs("I-fixed")) "the print gives I-fixed"
  else if (!departs("I-delta")) "the print gives I-delta"
  else "the print gives I without an interval"
}

names_of <- function(x) {
  if (!nrow(x)) return("")
  keep <- function(col) { v <- as.character(x[[col]]); ifelse(nzchar(v), paste0(" ", v), "") }
  what <- unique(paste0("scenario ", x$scenario, ": ", x$method, keep("comparison"), ifelse(nzchar(x$occasion), " occasion", ""),
                        keep("occasion"), " ", x$contrast, keep("interval")))
  paste(what, collapse = "; ")
}

# The rows of D1 to D8. `checks` gives the failed agreement checks by part
# (columns check, part); `withheld` the parts that rule D8 withholds, whose
# tests `x` does not have. A rule that one of them could still trigger, and
# that the other parts do not, is not decided. Rule D6 is not decided for a
# function whenever a part that it covers is withheld; its row then names the
# departures of the other parts.
decision_rules <- function(x, checks, withheld) {
  row <- function(rule, applies, verdict, triggered, detail = "") {
    data.frame(rule = rule, applies_to = applies, statistic = triggered, threshold = alpha_family, verdict = verdict,
               detail = detail, stringsAsFactors = FALSE)
  }
  open <- function(parts) any(parts %in% withheld)
  decide <- function(rule, applies, parts, y, yes, no = "not triggered", extra = 0L, extra_detail = "") {
    n <- nrow(y) + extra
    row(rule, applies, if (n) yes else if (open(parts)) "not decided: rule D8 withholds a part it covers" else no, n,
        paste(c(names_of(y), extra_detail)[nzchar(c(names_of(y), extra_detail))], collapse = "; "))
  }
  leads <- function(rule) grepl(rule, x$leads_to, fixed = TRUE)
  glm_parts <- x$part %in% c("A", "B")
  defects <- checks[checks$check %in% check_names[c("c1", "c2", "c4")], , drop = FALSE]
  B <- x$rule == "B" & x$material
  bias <- about_bias(x)
  listed <- x$mech %in% c("M2", "M3", "M4", "M6", "M7", "T2a", "T2b")
  entries <- list(M6 = x$part == "A" & x$mech == "M6", M7 = x$part == "A" & x$mech == "M7", `part C` = x$part == "C")
  premise_A <- x$mech != "M5"
  C_glm <- x[x$rule == "C" & glm_parts, , drop = FALSE]
  C_mmrm <- x[x$rule == "C" & x$part == "C", , drop = FALSE]
  D7 <- x[x$rule == "D7", , drop = FALSE]
  D6 <- function(applies, parts, y) {
    row("D6", applies, if (open(parts)) "not decided: rule D8 withholds a part it covers" else decide_interval(y),
        sum(y$departs), names_of(y[y$departs, , drop = FALSE]))
  }
  drop_sentence <- "the print drops the sentence that the adjusted test is off by I under premise A"
  rbind(
    decide("D1", "M0 to M5, part B, part D, and agreement checks 1, 2, and 4", c("A", "B", "D"), x[leads("D1"), , drop = FALSE],
           "defect: v1.0 is not tagged until the cause is found and fixed", extra = nrow(defects),
           extra_detail = paste(unique(paste0("agreement check ", defects$check, " failed in part ", defects$part)), collapse = "; ")),
    decide("D2", "rules B, L, and C, all parts", c("A", "B", "C", "D"), x[leads("D2"), , drop = FALSE], "documented limitations"),
    # [Reading] D1's last sentence ("D3 applies meanwhile when the claim is
    # about I") extends D3 to such a claim in M0, M1, and M5.
    decide("D3", "fit_solomon_glm(), parts A and B", c("A", "B"), x[B & bias & glm_parts, , drop = FALSE],
           if (any(B & bias & glm_parts & listed)) drop_sentence else paste(drop_sentence, "(through D1)")),
    decide("D3", "fit_solomon_mmrm(), part C", "C", x[B & bias & x$part == "C", , drop = FALSE], drop_sentence),
    do.call(rbind, lapply(names(entries), function(e) {
      decide("D4", e, if (e == "part C") "C" else "A", x[B & entries[[e]], , drop = FALSE],
             "the entry leaves the help's assumption table, and the help gives the measured bias")
    })),
    decide("D5", "rule L, all parts", c("A", "B", "C"), x[leads("D5"), , drop = FALSE],
           "the help drops the claim that the test keeps its level there"),
    # [Reading] This sentence of D5 names the unadjusted Pretest x Treatment
    # alone. The unadjusted change between the occasions is a contrast of its
    # own in the protocol, so its failure leads to the row above only.
    decide("D5", "the unadjusted Pretest x Treatment under premise A", c("A", "B", "C"),
           x[leads("D5") & x$method == "MU" & x$contrast == contrast_pxt & premise_A, , drop = FALSE],
           "an amendment reconsiders the plan template's recommendation"),
    D6("fit_solomon_glm(), parts A and B", c("A", "B"), C_glm),
    D6("fit_solomon_mmrm(), part C", "C", C_mmrm),
    decide("D7", "share of failed fits above .01, not above .05", c("A", "B", "C", "D"),
           D7[D7$departs & !D7$material, , drop = FALSE], "documented limitations"),
    decide("D7", "share of failed fits above .05", c("A", "B", "C", "D"), D7[D7$material, , drop = FALSE],
           "material: the method's claims in the scenario leave the help's table"),
    do.call(rbind, lapply(c("A", "B", "C"), function(p) {
      row("D8", paste("part", p), if (p %in% withheld)
        "agreement check 3 failed: the E1 shortcut is abandoned, and no measure of the part is computed" else "not triggered",
        as.integer(p %in% withheld))
    })))
}

# ---- Patterns (protocol, "Described, not judged") -----------------------------------------------------------

# For each rule, the number of tests flagged at an unadjusted .05, against
# the 5% expected by chance: over all its tests, and by part, mechanism, n,
# rho, and contrast, one factor at a time. Rule C is given for each interval,
# and rule D7 for each tier. The binomial tests are discrete, and those
# whose rate lies below the null's flag fewer than 5%.
pattern_rows <- function(x) {
  tests <- list(`rule B` = x$rule == "B", `rule L` = x$rule == "L", `rule C, I-fixed` = x$rule == "C" & x$interval == "I-fixed",
                `rule C, I-delta` = x$rule == "C" & x$interval == "I-delta", `rule D7, share above .01` = x$rule == "D7",
                `rule D7, share above .05` = x$rule == "D7")
  out <- list()
  for (name in names(tests)) {
    y <- x[tests[[name]], , drop = FALSE]
    p <- if (name == "rule D7, share above .05") y$p_material else y$p_value
    y <- y[!is.na(p), , drop = FALSE]
    p <- p[!is.na(p)]
    if (!length(p)) next
    sets <- list(part = paste("part", y$part), mechanism = paste0(y$mech, " (part ", y$part, ")"), n = paste("n =", y$n),
                 rho = paste("rho =", y$rho),
                 contrast = paste0(y$method, ", ", y$contrast, ifelse(nzchar(y$center), paste0(", ", y$center), "")))
    one <- function(set, i) {
      flagged <- sum(p[i] < alpha_test)
      out[[length(out) + 1L]] <<- data.frame(
        rule = paste("patterns:", name), applies_to = set, statistic = flagged / length(i), replications = NA_integer_,
        threshold = alpha_test, verdict = paste0("described: ", flagged, " of ", length(i), " tests with p < .05 (unadjusted), ",
                                                 format(alpha_test * length(i), digits = 4), " expected by chance"),
        detail = "", stringsAsFactors = FALSE)
    }
    one("all tests", seq_along(p))
    for (f in names(sets)) for (level in unique(sets[[f]])) one(level, which(sets[[f]] == level))
  }
  do.call(rbind, out)
}

# decisions.csv: every test, with its p-values and verdict; the rules D1 to
# D8; and the patterns. `failed` says that agreement check 1, 2, or 4
# failed: the run is then a defect's run, and every verdict but D1's and
# D8's is void.
decisions_table <- function(tests, checks, withheld, sc) {
  x <- test_table(tests, sc)
  d <- decision_rules(x, checks, withheld)
  p <- pattern_rows(x)
  cols <- c("rule", "applies_to", "scenario", "part", "mech", "n", "rho", "effects", row_label, "replications", "statistic",
            "target", "mcse", "margin", "p_value", "p_material", "threshold", "verdict", "leads_to", "detail")
  x$applies_to <- c(B = "departure from the target", L = "rejection rate", C = "rate of intervals that miss I",
                    D7 = "share of failed fits")[x$rule]
  x$threshold <- alpha_family
  x$detail <- ""
  text <- c("applies_to", "part", "mech", "effects", row_label, "verdict", "leads_to", "detail", "rule")
  fill <- function(y) {
    for (col in setdiff(cols, names(y))) y[[col]] <- if (col %in% text) "" else NA_real_
    y[cols]
  }
  out <- rbind(fill(x), fill(d), if (!is.null(p)) fill(p))
  if (any(checks$check %in% check_names[c("c1", "c2", "c4")])) {
    void <- !out$rule %in% c("D1", "D8")
    out$verdict[void] <- paste("void (agreement check 1, 2, or 4 failed: a defect, rule D1):", out$verdict[void])
  }
  rownames(out) <- NULL
  out
}

# ---- The summary ----------------------------------------------------------------------------------------------

summarize_attrition <- function(results, agreement, failures, scenarios, info, preflight = NULL) {
  purpose <- info[["purpose"]]
  study_run <- identical(purpose, "study")
  sc <- scenarios
  check_preflight(preflight)
  if (is.null(results)) stop("The run has no results.", call. = FALSE)
  # Every replication stores its agreement rows, also for comparisons that
  # were not made.
  if (is.null(agreement) || !nrow(agreement)) {
    stop("Agreement check failed: the run has no agreement rows, so no comparison can be judged.", call. = FALSE)
  }
  runs <- check_results(results)
  if (!identical(runs$scenario, sc$scenario)) stop("The results lack a scenario of the plan.", call. = FALSE)
  one <- function(j) sc[j, , drop = FALSE]
  # The agreement rows of each scenario, which the harness binds in the
  # order of scenario.
  where <- split(seq_len(nrow(agreement)), factor(agreement$scenario, sc$scenario))
  items <- do.call(rbind, lapply(seq_len(nrow(sc)), function(j) {
    v <- scenario_values(results, runs$first[j], runs$last[j], one(j))
    i <- where[[j]]
    agreement_items(if (length(i)) agreement[i, , drop = FALSE], one(j), v)
  }))
  agreement_out <- agreement_summary(items, preflight, study_run)
  bad <- agreement_out[agreement_out$passed %in% FALSE, , drop = FALSE]
  reps <- runs$reps[[1L]]
  out <- list(agreement = agreement_out,
              `run-information` = run_information(if (nrow(bad)) "failed: see agreement.csv" else "passed", reps))
  if (nrow(bad) && !study_run) {
    stop("Agreement check failed: ",
         paste(unique(paste0(bad$check, " (part ", bad$part, ", ", bad$method, ", ", bad$quantity, "): ", bad$detail)), collapse = "; "),
         ". A failed agreement check is found and settled before the run; this ", purpose, " run is not used.", call. = FALSE)
  }
  # Outside the study run nothing else is computed.
  if (!study_run) return(out)
  if (nrow(sc) != length(layouts)) stop("A study run has all 50 scenarios.", call. = FALSE)
  if (length(unique(runs$reps)) != 1L) stop("The scenarios differ in their replications.", call. = FALSE)
  judged <- judged_all()
  # Rule D8: no measure of a part whose check 3 failed is computed.
  withheld <- sort(unique(bad$part[bad$check == check_names[["c3"]]]))
  used <- which(!sc$part %in% withheld)
  m <- lapply(used, function(j) {
    scenario_measures(one(j), scenario_values(results, runs$first[j], runs$last[j], one(j)), judged[[sc$scenario[j]]])
  })
  perf <- do.call(rbind, lapply(m, `[[`, "performance"))
  perf <- rbind(perf, share_by_n(perf))
  rownames(perf) <- NULL
  out$performance <- perf
  out$decisions <- decisions_table(lapply(m, `[[`, "tests"), unique(bad[c("check", "part")]), withheld, sc)
  warned <- if (is.null(failures)) NULL else failures[!failures$scenario %in% sc$scenario[sc$part %in% withheld], , drop = FALSE]
  out$failures <- rbind(do.call(rbind, lapply(m, `[[`, "failures")), harness_warnings(warned, sc))
  out$scenarios <- sc
  out
}
