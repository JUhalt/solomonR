# Unit tests of the summary of the confirmatory study of fit_solomon_mmrm()
# (issue #57; mmrm-confirmatory-summarize.R), on made-up inputs with known
# answers. Run from the package root:
#
#   Rscript vignettes/articles/mmrm-validation/confirmatory/mmrm-confirmatory-summarize-tests.R
#
# No input comes from the study's data-generating mechanisms: the results,
# agreement rows, and preflight rows are made up, by hand or by the pattern
# of tools/sim/merge-test/mmrm.R with numbers computed from their index, so
# every expected value is known before the code runs. Nothing is drawn at
# random, no model is fitted, and the package is not loaded. The thresholds
# and counts come from the protocol (third amendment, "Decision rules" and
# "Number of replications") and from the platform amendment, item 11. The
# tests of whole summaries plant one failure at a time in a made-up study
# run in which every check passes, and look for the verdict that the
# protocol gives it, and for no other.
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it. It writes only in R's temporary
# folder, the files that the harness's check of a run's results reads
# (tools/sim/check-results.R). It stops with status 1 if any test fails.

# The study script's definitions, without its final sim_main() call, and
# the made-up rows of a study run.
at_file <- function(name) file.path("vignettes", "articles", "mmrm-validation", "confirmatory", name)
local({
  for (e in parse(at_file("mmrm-confirmatory-simulation.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("sim_main"))) next
    eval(e, globalenv())
  }
})
source(file.path("tools", "sim", "merge-test", "mmrm.R"))
test_failures <- character()
n_tests <- 0L
expect <- function(name, ok) {
  n_tests <<- n_tests + 1L
  ok <- tryCatch(isTRUE(ok), error = function(e) { message(name, ": ", conditionMessage(e)); FALSE })
  if (!ok) test_failures <<- c(test_failures, name)
  invisible(ok)
}
near <- function(a, b, tol = 1e-12) length(a) == length(b) && isTRUE(all(abs(a - b) <= tol))
fails_with <- function(expr, pattern) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  inherits(e, "error") && grepl(pattern, conditionMessage(e), fixed = TRUE)
}

# ---- Constants and thresholds (protocol, "Decision rules"; platform amendment, item 11) ----------

R_values <- c(8000, 6000, 5000, 4000, 3000)
expect("one family of 2,838 checks: rule 1 for M1 and M2 (506 each) and M7 and M8 (440 each), rule 3 for M1 and M7",
       identical(family_C, 2838L) && sum(family_counts) == family_C && sum(family_counts[1:4]) == 1892L && sum(family_counts[5:6]) == 946L &&
         near(alpha_family, .05 / 2838))
expect("the nominal and the material rate, and the fit-failure rule's shares",
       identical(c(nominal_rate, material_rate, failed_documented, failed_material), c(.05, .075, .01, .05)))
expect("a rate fails from .0605, .0622, .0634, .0650, .0677 at R = 8,000, 6,000, 5,000, 4,000, 3,000",
       near(smallest_count(R_values, nominal_rate) / R_values, c(.0605, .0622, .0634, .0650, .0677), 5.1e-5))
expect("a rate is material from .0876, .0897, .0910, .0930, .0960",
       near(smallest_count(R_values, material_rate) / R_values, c(.0876, .0897, .0910, .0930, .0960), 5.1e-5))
expect("at R = 8,000, 120 failed fits are documented and 484 material",
       identical(smallest_count(8000, c(failed_documented, failed_material)), c(120, 484)))
expect("binomial_p() is the exact one-sided p-value", near(binomial_p(3, 10, .1), 1 - sum(dbinom(0:2, 10, .1))) && binomial_p(0, 10, .1) == 1)

# ---- Row statistics ----------------------------------------------------------------------------------

x <- rbind(sin(1:9), cos(1:9) + 2)
m <- rbind(rep(c(TRUE, FALSE, TRUE), 3), rep(TRUE, 9))
rs <- row_stats(x, m)
brute <- function(v) { n <- length(v); sqrt((n - 1) / n * sum((v - mean(v))^2)) }
expect("row_stats(): counts, means, and SDs of the flagged entries",
       near(rs$n, c(6, 9)) && near(rs$mean, c(mean(x[1, m[1, ]]), mean(x[2, ]))) && near(rs$sd, c(sd(x[1, m[1, ]]), sd(x[2, ]))))
expect("row_jackknife() is the jackknife SE of the flagged values", near(row_jackknife(x, m), c(brute(x[1, m[1, ]]), brute(x[2, ]))))
expect("misses(): an interval above the true value, below it, and around it, with t and normal references",
       identical(misses(c(3, -3, 2.1, 2.1), rep(1, 4), c(10, 10, 10, 1000), 0), c(1, -1, 0, 1)) &&
         identical(misses(c(2.1, 1.9), c(1, 1), NULL, 0), c(1, 0)))

# ---- A made-up study run ------------------------------------------------------------------------------

R <- 60L
# Numbers strictly between 0 and 1 from the index: equal steps by the golden
# ratio, which fill the interval evenly.
fill_for <- function(s, reps) {
  k <- nrow(layouts[[s$scenario]])
  function(column, rows = k) {
    i <- rep(reps, each = rows) + rep(seq_len(rows), length(reps)) * 0.377 + column * 0.219 + s$scenario * 0.113
    y <- (i * 0.6180339887498949) %% 1
    0.001 + 0.998 * y
  }
}
made <- lapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, ]
  f <- fill_for(s, seq_len(R))
  r <- merge_test_pattern$results(s, seq_len(R), f)
  # The estimates of the pattern lie within 0.1 of the true value and the
  # standard errors above 0.05, so some intervals miss. Divided by 2, none
  # does, and every check passes.
  l <- layouts[[i]]
  effect <- rep(l$type == "effect", R)
  truth <- rep(true_values[match(paste(l$occasion, l$contrast, sep = "\r"), estimand_key)], R)
  r$estimate[effect] <- (truth + (r$estimate - truth) / 2)[effect]
  a <- merge_test_pattern$agreement(s, seq_len(R), f)
  w <- merge_test_pattern$failures(s, seq_len(R), f)
  list(results = data.frame(scenario = i, rep = rep(seq_len(R), each = nrow(l)), r), agreement = data.frame(scenario = i, a),
       failures = data.frame(scenario = i, w))
})
bind <- function(part) { y <- do.call(rbind, lapply(made, `[[`, part)); rownames(y) <- NULL; y }
base_results <- bind("results")
base_agreement <- bind("agreement")
base_failures <- bind("failures")
pre <- merge_test_pattern$preflight()
info_of <- function(purpose) c(purpose = purpose, reps = as.character(R), task_size = "500")
run <- function(results = base_results, agreement = base_agreement, purpose = "study", preflight = pre, sc = scenarios) {
  summarize_mmrm(results, agreement, base_failures, sc, info_of(purpose), preflight)
}
# The rows of the results in scenario `i` that a label picks.
rows_at <- function(i, method, contrast = NULL, occasion = NULL, type = "effect", reps = seq_len(R)) {
  l <- layouts[[i]]
  keep <- l$method %in% method & l$type == type
  if (!is.null(contrast)) keep <- keep & l$contrast %in% contrast
  if (!is.null(occasion)) keep <- keep & l$occasion %in% occasion
  which(base_results$scenario == i & base_results$row %in% which(keep) & base_results$rep %in% reps)
}

base <- run()
dec <- base$decisions
checks <- dec[!is.na(dec$scenario), ]
one_row <- function(d, rule, applies = "") d[is.na(d$scenario) & d$rule == rule & grepl(applies, d$applies_to, fixed = TRUE), ]
verdict_of <- function(d, rule, applies = "") one_row(d, rule, applies)$verdict
expect("the study run's files", identical(names(base), c("agreement", "run-information", "performance", "decisions", "failures", "scenarios")))
expect("every check of the made-up run passes: 1,892 of rule 1, 946 of rule 3, and 86 fit-failure tests",
       identical(as.integer(table(checks$rule)[c("1", "3", "fit failures")]), c(1892L, 946L, 86L)) && all(checks$verdict == "pass"))
expect("562 exact cells: 66 for M1 and M2 each, 215 for M7 and M8 each",
       identical(as.integer(table(checks$method[checks$exact_cell %in% TRUE])[c("M1", "M2", "M7", "M8")]), c(66L, 66L, 215L, 215L)))
expect("no outcome, no m*, no attribution, no difference between the options, and the agreement checks pass",
       all(verdict_of(dec, "outcome") == "none") && all(grepl("^no material failure in the main grid: no warning", verdict_of(dec, "(a)"))) &&
         identical(verdict_of(dec, "(b)"), c("none", "none")) && all(verdict_of(dec, "(c)") == "not triggered") &&
         all(verdict_of(dec, "agreement check") == "passed") && nrow(one_row(dec, "agreement check")) == 4L)
expect("the attribution check and the hint are there, once each",
       nrow(one_row(dec, "attribution check")) == 1L && nrow(one_row(dec, "the hint")) == 1L)
# The harness's own check of a study run's results, on the files written as
# its contract writes them (sim_summarize()), and what that check says.
harness_check <- function(files) {
  dir <- tempfile("results-")
  on.exit(unlink(dir, recursive = TRUE))
  sim_write_kv(c(purpose = "study", protocol = "TRUE", design = "run"), file.path(dir, "plan", "plan-info.csv"))
  for (name in names(files)) sim_write_csv(files[[name]], file.path(dir, "results", paste0(name, ".csv")))
  said <- suppressWarnings(system2(file.path(R.home("bin"), "Rscript"),
                                   c("--vanilla", "tools/sim/check-results.R", shQuote(file.path(dir, "results")), "study", "TRUE",
                                     shQuote(file.path(dir, "plan"))), stdout = TRUE, stderr = TRUE))
  list(passed = is.null(attr(said, "status")), said = paste(said, collapse = " "))
}
expect("every performance row has an MCSE above 0 or a note, and every decision an MCSE, threshold, or p-value",
       all((is.finite(base$performance$mcse) & base$performance$mcse > 0) | nzchar(base$performance$mcse_note)) &&
         all(is.finite(dec$mcse) | is.finite(dec$threshold) | is.finite(dec$p_value)))
expect("the harness accepts the study run's results (tools/sim/check-results.R), and refuses a decision without its basis",
       { bare <- base; bare$decisions$threshold[is.na(bare$decisions$scenario)] <- NA
         harness_check(base)$passed && !harness_check(bare)$passed &&
           grepl("rows of decisions.csv give no MCSE, threshold, or p-value", harness_check(bare)$said, fixed = TRUE) })
expect("what the other rows of decisions.csv are judged against: .05/C; an unadjusted .05; 2 MCSE; and no failed agreement row",
       { of <- function(rule) unique(one_row(dec, rule)$threshold)
         all(vapply(c("outcome", "(a)", "(b)", "(c)"), function(r) identical(of(r), alpha_family), TRUE)) && identical(of("the hint"), .05) &&
           identical(of("patterns: rule 1"), .05) && identical(of("patterns: rule 3"), .05) && identical(of("attribution check"), 2) &&
           identical(of("agreement check"), 0) })
expect("the measures of the protocol",
       setequal(unique(base$performance$measure),
                c("miss_rate", "miss_rate_interval_above", "miss_rate_interval_below", "bias", "bias_over_empirical_se", "empirical_se",
                  "model_se", "model_se_relative_error", "mean_df")))
expect("every method is reported, M3 and both readings of M6 among them",
       setequal(unique(base$performance$method[base$performance$measure == "miss_rate"]),
                c("M1", "M2", "M3", "M4", "M6, M1's df", "M6, normal reference", "M7", "M8", "M9", "M9J", "M10", "M10O", "M11")))
expect("bias is judged for M1 and M7 and described for M2 and M8; M6 and M10O have no estimates of their own",
       { b <- base$performance[base$performance$measure == "bias", ]
         setequal(b$method, setdiff(unlist(lapply(1:28, function(i) methods_of(scenarios[i, ]))), c("M6", "M10O"))) &&
           all(b$role[b$method %in% c("M2", "M8")] == "described") && all(b$role[b$method == "M7"] == "judged by rule 3") })
expect("the performance table names what the rules judge: 1,892 miss rates and 946 biases",
       sum(base$performance$role == "judged by rule 1") == 1892L && sum(base$performance$role == "judged by rule 3") == 946L)
expect("no agreement row fails, and the study run gives the number of comparisons",
       all(base$agreement$passed) && all(base$agreement$comparisons[!grepl("^preflight", base$agreement$check)] > 0L))
expect("the warnings that the harness recorded are reported by class, those of the agreement checks apart",
       { f <- base$failures; identical(sort(unique(f$what[f$method == ""])), c("made_up_warning", "made_up_warning (check 1)")) &&
           sum(f$count[f$method == ""]) == nrow(base_failures) })
expect("the study run's run information names the optimizers and the SHA-256 of both sourced files",
       { r <- base$`run-information`; r$value[r$item == "optimizers_used"] == "L-BFGS-B BFGS CG nlminb" &&
           all(nchar(r$value[r$item %in% c("m6_sha256", "summarize_sha256")]) == 64L) && r$value[r$item == "agreement_checks"] == "passed" })

# ---- Outside the study run ------------------------------------------------------------------------------

quiet <- run(purpose = "gate")
expect("a code-testing run or the gate returns the agreement checks and the run information only",
       identical(names(quiet), c("agreement", "run-information")) && identical(names(run(purpose = "test")), c("agreement", "run-information")))
expect("their agreement.csv has no count and no scenario", !"comparisons" %in% names(quiet$agreement) && all(is.na(quiet$agreement$scenario)))
expect("their run information names no optimizer", !any(grepl("optimizer", quiet$`run-information`$item)))
expect("their agreement rows are those of the four levels",
       setequal(unique(quiet$agreement$level), c("", "main grid", "S1", "S2", "S3")))

# ---- One scenario's measures, against brute force, with failed fits ---------------------------------------

i <- 8L
s <- scenarios[i, ]
r8 <- base_results[base_results$scenario == i, ]
lay <- layouts[[i]]
target <- which(lay$method == "M1" & lay$contrast == "Treatment | pretested" & lay$occasion == "3")
other <- which(lay$method == "M1" & lay$contrast == "Pretest main effect" & lay$occasion == "1")
gone <- c(3L, 17L)
# The failed fits of M1: in replication 3 the call stopped; in 17 one other
# contrast has no value.
m1 <- which(lay$method == "M1" & lay$type == "effect")
r8$status[r8$rep == 3L & r8$row %in% m1] <- status_codes[["error"]]
r8$status[r8$rep == 17L & r8$row == other] <- status_codes[["undefined"]]
r8$estimate[r8$rep == 3L & r8$row %in% m1] <- NA
# Intervals that miss on each side, and fits that fell back.
r8$estimate[r8$row == target & r8$rep %in% c(5L, 9L, 12L)] <- 9
r8$estimate[r8$row == target & r8$rep %in% c(6L, 30L)] <- -9
structure_row <- which(lay$method == "M1" & lay$type == "structure")
r8$estimate[r8$row == structure_row & r8$rep %in% c(9L, 10L, 11L)] <- 3
r8$estimate[r8$row == structure_row & r8$rep == 3L] <- 0
v <- scenario_values(r8, 1L, nrow(r8), s)
one <- scenario_measures(s, v)
y <- r8[r8$row == target & !r8$rep %in% gone, ]
n <- nrow(y)
truth <- delta[3] + sens[3]
value <- function(measure, col = "estimate", method = "M1") {
  p <- one$performance
  p[[col]][p$measure == measure & p$method == method & p$contrast == "Treatment | pretested" & p$occasion == "3"]
}
expect("bias over the replications whose fit did not fail, with its MCSE",
       n == R - 2L && near(value("bias"), mean(y$estimate) - truth) && near(value("bias", "mcse"), sd(y$estimate) / sqrt(n)) &&
         value("bias", "n_success") == n && near(value("bias", "truth"), .35))
half <- qt(.975, y$df) * y$std_error
missed <- y$estimate - half > truth | y$estimate + half < truth
expect("miss rate, with its rate in each direction",
       sum(missed) == 5L && near(value("miss_rate"), 5 / n) && near(value("miss_rate", "mcse"), sqrt(5 / n * (1 - 5 / n) / n)) &&
         near(value("miss_rate_interval_above"), 3 / n) && near(value("miss_rate_interval_below"), 2 / n))
expect("the miss rate of the fits that fell back, and of the others",
       near(value("miss_rate of the fits that fell back"), 1 / 3) && near(value("miss_rate of the fits with the unstructured matrix"), 4 / (n - 3)))
expect("empirical SE", near(value("empirical_se"), sd(y$estimate)) && near(value("empirical_se", "mcse"), sd(y$estimate) / sqrt(2 * (n - 1))))
ms <- sqrt(mean(y$std_error^2))
loo <- vapply(seq_len(n), function(j) sqrt(mean(y$std_error[-j]^2)), 0)
loo_rel <- vapply(seq_len(n), function(j) 100 * (sqrt(mean(y$std_error[-j]^2)) / sd(y$estimate[-j]) - 1), 0)
loo_bias <- vapply(seq_len(n), function(j) (mean(y$estimate[-j]) - truth) / sd(y$estimate[-j]), 0)
expect("model SE and its jackknife MCSE", near(value("model_se"), ms) && near(value("model_se", "mcse"), brute(loo)))
expect("the relative error of the model SE and its jackknife MCSE",
       near(value("model_se_relative_error"), 100 * (ms / sd(y$estimate) - 1), 1e-9) && near(value("model_se_relative_error", "mcse"), brute(loo_rel), 1e-8))
expect("bias over the empirical SE and its jackknife MCSE",
       near(value("bias_over_empirical_se"), (mean(y$estimate) - truth) / sd(y$estimate), 1e-10) &&
         near(value("bias_over_empirical_se", "mcse"), brute(loo_bias), 1e-9))
expect("mean degrees of freedom", near(value("mean_df"), 50) && value("mean_df", "mcse_note") == "the MCSE is 0 or not defined")
m2 <- r8[r8$row == which(lay$method == "M2" & lay$contrast == "Treatment | pretested" & lay$occasion == "3"), ]
expect("M3 is M2 with a normal reference",
       near(value("miss_rate", method = "M3"), mean(abs(m2$estimate - truth) > qnorm(.975) * m2$std_error)))
six <- r8[r8$row == which(lay$method == "M6" & lay$contrast == "Treatment | pretested" & lay$occasion == "3"), ]
expect("M6 has the stored degrees of freedom of M1, and a normal reference",
       near(value("miss_rate", method = "M6, M1's df"), mean(abs(six$estimate - truth) > qt(.975, six$df) * six$std_error)) &&
         near(value("miss_rate", method = "M6, normal reference"), mean(abs(six$estimate - truth) > qnorm(.975) * six$std_error)))
expect("the tests of the scenario: 22 of rule 1 for four methods, 22 of rule 3 for two, 4 of fit failures",
       identical(as.integer(table(one$tests$rule)[c("1", "3", "fit failures")]), c(88L, 44L, 4L)) &&
         one$tests$count[one$tests$rule == "fit failures" & one$tests$method == "M1"] == 2L)
p6 <- one$paired[which(estimands$contrast == "Treatment | pretested" & estimands$occasion == "3"), ]
d6 <- (abs(r8$estimate[r8$row == target] - truth) > qt(.975, 50) * r8$std_error[r8$row == target]) -
  (abs(six$estimate - truth) > qt(.975, six$df) * six$std_error)
expect("the paired difference between M1 and M6 with M1's degrees of freedom",
       near(p6$difference, mean(d6[-gone])) && near(p6$mcse, sd(d6[-gone]) / sqrt(n)) && p6$n == n)
f8 <- one$failures
count_of <- function(method, kind, what) f8$count[f8$method == method & f8$kind == kind & f8$what == what]
expect("failures.csv: M1's failed fits by kind, its structures, and the calls that differ",
       count_of("M1", "failed fits", "all") == 2L && count_of("M1", "failed fits by kind", "the call stopped") == 1L &&
         count_of("M1", "failed fits by kind", "a value is not defined") == 1L &&
         count_of("M1", "fits by structure", "heterogeneous AR(1)") == 3L && count_of("M1", "fits by structure", "unstructured") == R - 4L &&
         count_of("M1 and M2", "calls that differ", "one option failed, or chose another structure") == 5L)
expect("failures.csv: the warnings of M1's own calls, and the optimizers",
       count_of("M1", "warnings", "simpleWarning") == sum(r8$estimate[r8$row == which(lay$method == "M1" & lay$contrast == "simpleWarning")]) &&
         sum(f8$count[f8$method == "M7" & f8$kind == "fits by optimizer"]) == R)
comparator_row <- which(lay$method == "M1 comparator")
r8c <- r8
r8c$estimate[r8c$row == comparator_row & r8c$rep %in% 1:7] <- 0
f8c <- scenario_failures(s, scenario_values(r8c, 1L, nrow(r8c), s))
expect("the extra fit of the sensitization check (#143) is counted apart from M1 and fails no fit of M1",
       f8c$count[grepl("#143", f8c$method, fixed = TRUE) & f8c$kind == "failed fits"] == 7L &&
         identical(f8c[f8c$method == "M1", ], f8[f8$method == "M1", ]))
four <- scenario_measures(scenarios[11, ], local({
  r11 <- base_results[base_results$scenario == 11, ]
  l <- layouts[[11]]
  r11$status[r11$rep <= 10 & r11$row %in% which(l$method == "M4" & l$occasion == "3")] <- status_codes[["error"]]
  scenario_values(r11, 1L, nrow(r11), scenarios[11, ])
}))$performance
expect("S2 and S3 above replication 2,000: the counts, and the numbers that they are of, are those of the first 2,000",
       all(vapply(c(24L, 27L), function(j) {
         s2 <- scenarios[j, ]
         r2 <- merge_test_pattern$results(s2, seq_len(2003L), fill_for(s2, seq_len(2003L)))
         v2 <- scenario_values(r2, 1L, nrow(r2), s2)
         f2 <- scenario_failures(s2, v2)
         of <- f2$replications[f2$kind %in% c("failed fits", "warnings", "replications in which a fit moved the random-number generator")]
         v2$reps == 2003L && v2$run == 2000L && all(of == 2000L) && any(grepl("generator", f2$kind)) &&
           all(scenario_measures(s2, v2)$performance$n_success == 2000L)
       }, TRUE)))
expect("M4 is one fit for each occasion: a failed third occasion leaves the first two alone",
       identical(unique(four$n_success[four$method == "M4" & four$occasion == "3"]), R - 10L) &&
         identical(unique(four$n_success[four$method == "M4" & four$occasion %in% c("1", "2")]), R))

# ---- Verdicts -------------------------------------------------------------------------------------------------

tests_of <- function(...) {
  x <- data.frame(..., stringsAsFactors = FALSE)
  for (col in setdiff(c("count", "n_unstructured", "count_unstructured", "bias", "mcse"), names(x))) x[[col]] <- NA_real_
  x$total <- 8000
  x
}
cell <- function(occasion, contrast) which(estimands$occasion == occasion & estimands$contrast == contrast)
rate_rows <- function(count, scenario = 12L, method = "M1", row = cell("3", "Pretest main effect"), n = 8000, n_unstructured = n,
                      count_unstructured = count) {
  test_table(tests_of(rule = "1", scenario = scenario, method = method, row = row, n = n, count = count, n_unstructured = n_unstructured,
                      count_unstructured = count_unstructured), scenarios)$verdict
}
expect("rule 1 at R = 8,000: 483 misses pass, 484 fail, 700 are not material, 701 are",
       identical(rate_rows(c(483, 484, 700, 701)), c("pass", "documented limitation", "documented limitation", "material failure")))
expect("rule 1 in an exact cell: a failure is a defect, and a material one is both",
       identical(rate_rows(c(483, 484, 701), row = cell("1", "Treatment | pretested")), c("pass", "defect", "defect and material failure")))
expect("an exact cell counts only if 99% of the replications used the unstructured matrix",
       identical(rate_rows(c(484, 484), row = cell("1", "Treatment | pretested"), n_unstructured = c(7920, 7919), count_unstructured = c(484, 484)),
                 c("defect", "documented limitation")))
expect("an exact cell is judged over the unstructured fits: 484 misses, 100 of them in 80 fits that fell back, are no defect",
       identical(rate_rows(484, row = cell("1", "Treatment | pretested"), n_unstructured = 7920, count_unstructured = 420), "documented limitation"))
expect("an exact cell that fails over its unstructured fits alone is a defect: 483 misses, all of them among 7,920 such fits",
       identical(rate_rows(483, row = cell("1", "Treatment | pretested"), n_unstructured = 7920, count_unstructured = 483), "defect"))
expect("a rate that cannot be computed: a defect in an exact cell, a documented limitation elsewhere, never material",
       identical(rate_rows(c(0, 0), row = c(cell("1", "Treatment | pretested"), cell("3", "Pretest main effect")), n = 0),
                 c("defect: cannot be computed", "documented limitation: cannot be computed")))
expect("exact cells: which contrast, method, occasion, and missingness",
       identical(exact_cell(c("M1", "M1", "M2", "M2", "M7", "M8", "M7", "M7"),
                            c(cell("1", "Treatment | unpretested"), cell("1", "Pretest x Treatment"), cell("2", "Treatment | pretested"),
                              cell("2", "Treatment | pretested"), cell("1", "Pretest main effect"), cell("2", "Pretest main effect"), 22L, 22L),
                            c("mcar", "none", "none", "mar_heavy", "mar_heavy", "mcar", "none", "mcar")),
                 c(TRUE, FALSE, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE)))
z <- qnorm(alpha_family / 2, lower.tail = FALSE)
bias_rows <- function(bias, mcse, scenario, n = 8000) {
  test_table(tests_of(rule = "3", scenario = scenario, method = "M1", row = 1L, n = n, bias = bias, mcse = mcse), scenarios)$verdict
}
expect("rule 3: two-sided at .05/C; a defect with no missing posttests or MCAR, a documented limitation with MAR, moderate or heavy",
       identical(bias_rows(c(z - .01, z + .01, -z - .01, z + .01, z + .01), 1, 1L + c(0L, 0L, 1L, 2L, 3L)),
                 c("pass", "defect", "defect", "documented limitation", "documented limitation")))
expect("a bias that cannot be computed counts as failed: one success, or an MCSE of 0",
       identical(bias_rows(c(0, 0), c(NA, 0), c(4L, 2L), n = c(1, 8000)), c("documented limitation: cannot be computed", "defect: cannot be computed")))
fit_rows <- test_table(tests_of(rule = "fit failures", scenario = 4L, method = "M1", row = NA_integer_, n = 8000, count = c(119, 120, 483, 484)),
                       scenarios)
expect("fit failures at R = 8,000: 119 pass, 120 and 483 are documented, 484 are material",
       identical(fit_rows$verdict, c("pass", "documented limitation", "documented limitation", "material failure")))

# Consequence (a), on the verdicts of made-up material failures.
table_with <- function(bad) {
  x <- test_table(tests_of(rule = "1", scenario = bad$scenario, method = bad$method, row = 21L, n = 8000, count = bad$count, n_unstructured = 8000,
                           count_unstructured = bad$count), scenarios)
  x
}
m_star <- function(sc_bad, method = "M1") {
  a <- consequence_a(table_with(data.frame(scenario = sc_bad, method = method, count = 900)))
  a$statistic[startsWith(a$applies_to, paste0(method, ","))]
}
# The posted table rounds the numbers; the shares have three decimals.
expect("the expected number observed at the last occasion in a treated group, as posted",
       near(scenarios$expected_last[1:23],
            c(10, 4.4, 7.0, 4.5, 20, 8.8, 14.0, 9.0, 30, 13.2, 21.0, 13.5, 60, 26.5, 42.0, 27.0, 120, 52.9, 84.0, 54.1, 9.4, 28.1, 56.2), .061))
expect("m*: 5 where only 4.4 and 4.5 fail; 10 for a failure at 9.0; 15 at 10; 30 at 15 to 27; none from 30",
       m_star(c(2L, 4L)) == 5 && m_star(8L) == 10 && m_star(c(2L, 1L)) == 15 && m_star(16L) == 30 && m_star(5L) == 30 && is.na(m_star(9L)) && is.na(m_star(c(2L, 13L))))
expect("m*: a failure in S1 does not count, nor one of another method",
       is.na(m_star(21L)) && { a <- consequence_a(table_with(data.frame(scenario = 2L, method = "M7", count = 900)))
         grepl("^no material failure", a$verdict[startsWith(a$applies_to, "M1,")]) && a$statistic[startsWith(a$applies_to, "M7,")] == 5 })
expect("consequence (c): M2 material where M1 is not",
       { x <- table_with(data.frame(scenario = c(4L, 8L, 8L), method = c("M2", "M2", "M1"), count = 900)); y <- consequence_c(x)
         y$statistic[1] == 1 && grepl("scenario 4 (10 per group, mar_heavy): M2", y$detail[1], fixed = TRUE) && y$verdict[2] == "not triggered" })

# Consequence (b) and the attribution check.
x <- table_with(data.frame(scenario = c(16L, 12L, 14L, 20L), method = "M1", count = 600))
paired <- data.frame(scenario = c(16L, 20L, 23L), row = c(21L, 21L, NA), n = 8000, difference = c(.0051, .0049, .01), mcse = c(.0025, .0025, .001))
b <- consequence_b(x, paired)
expect("consequence (b): MAR scenarios with 60 or more per group only; attributed above 2 MCSE of the paired difference",
       identical(b$verdict[is.finite(b$mcse)], c("attributed to the limit of Kenward and Molenberghs (1998)", "cause not established")) &&
         all(startsWith(b$applies_to[is.finite(b$mcse)], c("scenario 16 (60 ", "scenario 20 (120 "))))
expect("consequence (b): M1's failure with MAR and 30 per group is reported with its cause not established, and the one with MCAR is not",
       nrow(b) == 3L && identical(b$applies_to[3], "scenario 12 (30 per group, mar_heavy): M1 occasion 3 Pretest main effect") &&
         b$verdict[3] == "cause not established" && grepl("fewer than 60 per group", b$detail[3], fixed = TRUE) && is.na(b$statistic[3]))
# Failures of every other kind: M1 at 20 per group in S1; M2, M7, and M8 at
# 120; the bias of M1 at 60; and failed fits of M1 at 10. The last four rows
# are failures with MCAR or no missing posttests, or no failures.
x <- test_table(tests_of(rule = c("1", "1", "1", "1", "3", "fit failures", "1", "3", "fit failures", "1"),
                         scenario = c(21L, 20L, 19L, 20L, 16L, 4L, 18L, 17L, 2L, 20L), method = c("M1", "M2", "M7", "M8", "M1", "M1", "M7", "M7", "M1", "M2"),
                         row = c(21L, 21L, 21L, 17L, 21L, NA, 21L, 21L, NA, 20L), n = 8000, count = c(600, 600, 600, 600, NA, 200, 600, NA, 200, 400),
                         n_unstructured = 8000, count_unstructured = c(600, 600, 600, 600, NA, NA, 600, NA, NA, 400), bias = c(NA, NA, NA, NA, 1, NA, NA, 1, NA, NA),
                         mcse = c(NA, NA, NA, NA, .1, NA, NA, .1, NA, NA)), scenarios)
o <- consequence_b(x, paired)
expect("consequence (b): every other failure under MAR has its cause not established, M7's and M8's among them, with the reason",
       sum(x$fails) == 9L && nrow(o) == 7L && o$applies_to[1] == "failures of M1 with MAR and 60 or more per group" && o$verdict[1] == "none" &&
         all(o$verdict[-1] == "cause not established") &&
         identical(sub("^scenario ([0-9]+) .*: (M[0-9]) .*$", "\\1 \\2", o$applies_to[-1]), c("21 M1", "20 M2", "19 M7", "20 M8", "16 M1", "4 M1")) &&
         endsWith(o$applies_to[6], ", bias") && endsWith(o$applies_to[7], " fit failures") &&
         identical(grepl("M6 is not computed", o$detail[-1], fixed = TRUE), c(FALSE, FALSE, TRUE, TRUE, FALSE, FALSE)))
attribution <- function(difference, mcse = .001) attribution_check(data.frame(scenario = 23L, row = NA, n = 8000, difference = difference, mcse = mcse))$verdict
expect("the attribution check: above 2 MCSE as predicted, below -4.3 MCSE contradicted, otherwise not detected",
       startsWith(attribution(.0021), "as predicted") && startsWith(attribution(.0019), "not detected") && startsWith(attribution(-.0042), "not detected") &&
         startsWith(attribution(-.0044), "contradicted") && attribution(.01, NA) == "cannot be computed")
r23 <- base_results[base_results$scenario == 23, ]
l23 <- layouts[[23]]
later <- which(is_pretest & estimands$occasion != "1")
expect("the attribution statistic: the six pretest effects of occasions 2 and 3", length(later) == 6L)
hit <- r23$row %in% which(l23$method == "M1" & l23$type == "effect")[later] & r23$rep %% 3L == 0L
r23$estimate[hit] <- 9
q23 <- scenario_measures(scenarios[23, ], scenario_values(r23, 1L, nrow(r23), scenarios[23, ]))$paired
q23 <- q23[is.na(q23$row), ]
expect("its mean and its MCSE come from the replications' own means",
       near(q23$difference, 1 / 3) && near(q23$mcse, sd(rep(c(0, 0, 1), 20)) / sqrt(R)) && q23$n == R)
hint <- function(b1, b2) {
  the_hint(test_table(tests_of(rule = "3", scenario = c(12L, 16L), method = "M1", row = cell("3", "Treatment | pretested"), n = 8000, bias = c(b1, b2),
                               mcse = c(.003, .004)), scenarios))
}
expect("the hint: one test that the mean bias is negative, at one-sided .05",
       near(hint(-.01, 0)$statistic, -.005) && near(hint(-.01, 0)$mcse, .0025) && near(hint(-.01, 0)$p_value, pnorm(-2)) &&
         grepl("^described: negative", hint(-.01, 0)$verdict) && grepl("^described: not negative", hint(.01, .01)$verdict))
pat <- pattern_rows(test_table(tests_of(rule = "1", scenario = c(4L, 4L, 8L, 9L), method = "M1", row = c(1L, 2L, 1L, 1L), n = 8000, count = c(450, 390, 450, 390),
                                        n_unstructured = 8000, count_unstructured = 400), scenarios))
expect("patterns: the checks with an unadjusted p below .05, over all and by one factor at a time",
       pat$statistic[pat$applies_to == "M1, all checks"] == .5 && pat$statistic[pat$applies_to == "M1, 20 per group"] == 1 &&
         pat$statistic[pat$applies_to == "M1, 30 per group"] == 0 && grepl("2 of 4 checks", pat$verdict[pat$applies_to == "M1, all checks"]))

# ---- Whole summaries with one thing planted ----------------------------------------------------------------------

# To plant something, only its scenarios are computed again; the parts of
# the others are the made-up run's, and combine_scenarios() decides from
# all 28, as in summarize_mmrm().
part_of <- function(i, results, agreement) {
  x <- results[results$scenario == i, ]
  a <- agreement[agreement$scenario == i, ]
  summarize_scenario(scenarios[i, ], scenario_values(x, 1L, nrow(x), scenarios[i, ]), if (nrow(a)) a, TRUE)
}
base_parts <- lapply(scenarios$scenario, part_of, base_results, base_agreement)
rerun <- function(at, results = base_results, agreement = base_agreement, purpose = "study") {
  parts <- base_parts
  parts[at] <- lapply(at, part_of, results, agreement)
  combine_scenarios(parts, scenarios, R, info_of(purpose), base_failures, pre)
}
expect("combining the scenarios' parts gives the summary's own files", identical(rerun(5L), base))
planted <- function(rows, by) { x <- base_results; x$estimate[rows] <- x$estimate[rows] + by; x }
changed <- function(d) { y <- d[!is.na(d$scenario) & d$verdict != "pass", ]; paste(y$rule, y$scenario, y$method, y$occasion, y$contrast) }
expect("a miss rate of 1 for M1's main effect at the last occasion of scenario 8: rules 1 and 3 there, m* = 10, and nothing else",
       { d <- rerun(8L, planted(rows_at(8, "M1", "Pretest main effect", "3"), 9))$decisions
         setequal(changed(d), paste(c(1, 3), "8 M1 3 Pretest main effect")) && one_row(d, "(a)", "M1, with")$statistic == 10 &&
           one_row(d, "outcome", "material")$statistic == 1 && one_row(d, "outcome", "defects")$statistic == 0 &&
           one_row(d, "outcome", "documented")$statistic == 1 && all(verdict_of(d, "(c)") == "not triggered") &&
           identical(verdict_of(d, "(b)"), c("none", rep("cause not established", 2))) })
expect("the same for M2 only: consequence (c)",
       { d <- rerun(8L, planted(rows_at(8, "M2", "Pretest main effect", "3"), 9))$decisions
         setequal(changed(d), "1 8 M2 3 Pretest main effect") && one_row(d, "(c)", "M2")$statistic == 1 && one_row(d, "(a)", "M2, with")$statistic == 10 })
expect("a biased estimate with MCAR is a defect",
       { d <- rerun(6L, planted(rows_at(6, "M7", "Pretest x Treatment", "2"), 9))$decisions; one_row(d, "outcome", "defects")$statistic == 1 })
expect("in S2, S3, and for described methods nothing is judged",
       { rows <- c(rows_at(25, "M1"), rows_at(28, "M1"), rows_at(12, "M4"), rows_at(8, c("M6", "M9", "M9J")), rows_at(26, c("M10", "M11")))
         length(changed(rerun(c(8L, 12L, 25L, 26L, 28L), planted(rows, 9))$decisions)) == 0L })
# The made-up run's agreement rows with one comparison of scenario 5 moved in
# each of the agreement checks named.
broken_rows <- function(checks) {
  a <- base_agreement
  l <- agreement_layouts[[5]]
  for (check in checks) {
    quantity <- c(c1 = "estimate", c2 = "std_error", c3 = "df", c4 = "variance")[[check]]
    k <- which(a$scenario == 5 & a$item == which(l$check == check_names[[check]] & l$quantity == quantity)[1] & a$rep == 2)
    stopifnot(length(k) == 1L)
    a$package[k] <- a$package[k] + 1
  }
  a
}
broken <- function(purpose, checks = "c3") rerun(5L, agreement = broken_rows(checks), purpose = purpose)
expect("a failed agreement check: a defect in the study run, a stop outside it",
       { d <- broken("study")$decisions; grepl("^defect", verdict_of(d, "agreement check", "3. complete data")) &&
           verdict_of(d, "agreement check", "1. M2") == "passed" } && fails_with(broken("gate"), "Agreement check failed: 3. complete data (main grid, M1, df)"))
expect("failed agreement checks 1 and 3 are counted and named in the row of the defects; checks 2 and 4 are not",
       { d <- broken("study", c("c1", "c3"))$decisions; y <- one_row(d, "outcome", "defects")
         o <- broken("study", c("c2", "c4"))$decisions; z <- one_row(o, "outcome", "defects")
         why <- "(a difference exceeds the tolerance, or a value is missing)"
         y$statistic == 2 && startsWith(y$verdict, "v1.0 is not tagged") &&
           identical(y$detail, paste0("agreement check 1, scenario 5: M2 estimate ", why, "; agreement check 3, scenario 5: M1 df ", why)) &&
           z$statistic == 0 && z$verdict == "none" && z$detail == "" && identical(one_row(o, "agreement check")$statistic, c(0, 1, 0, 1)) })
expect("two failed comparisons of one agreement check count as two defects",
       { l <- agreement_layouts[[5]]
         a <- broken_rows("c3")
         k <- which(a$scenario == 5 & a$item == which(l$check == check_names[["c3"]] & l$quantity == "estimate")[1] & a$rep == 2)
         a$package[k] <- a$package[k] + 1
         y <- one_row(rerun(5L, agreement = a, purpose = "study")$decisions, "outcome", "defects")
         length(k) == 1L && y$statistic == 2 && grepl("scenario 5: M1 df ", y$detail, fixed = TRUE) &&
           grepl("scenario 5: M1 estimate ", y$detail, fixed = TRUE) })
expect("a miss rate of 1 in an exact cell is counted with the defects, beside a failed agreement check, and with the material failures",
       { d <- rerun(c(5L, 8L), planted(rows_at(8, "M1", "Treatment | pretested", "1"), 9), broken_rows("c3"))$decisions
         of <- function(name) one_row(d, "outcome", name)
         here <- "scenario 8 (20 per group, mar_heavy): M1 occasion 1 Treatment | pretested"
         of("defects")$statistic == 2 && startsWith(of("defects")$detail, paste0(here, "; agreement check 3, scenario 5: M1 df")) &&
           of("material")$statistic == 1 && of("material")$detail == here && of("documented")$statistic == 1 })

# One comparison of scenario 4 with other values, in replication 2, where
# M1's fit has all its values or, `defined = FALSE`, one that is undefined.
agrees <- function(check, quantity, package, direct, defined = TRUE) {
  l <- agreement_layouts[[4]]
  a <- base_agreement[base_agreement$scenario == 4, ]
  k <- which(a$rep == 2 & a$item == which(l$check == check_names[[check]] & l$needs == "M1" & l$quantity == quantity)[1])
  a$package[k] <- package
  a$direct[k] <- direct
  x <- base_results[base_results$scenario == 4, ]
  if (!defined) x$status[x$rep == 2 & x$row == layout_rows[[4]][["effect M1"]][5]] <- status_codes[["undefined"]]
  y <- agreement_items(a, scenarios[4, ], scenario_values(x, 1L, nrow(x), scenarios[4, ]))
  stopifnot(length(k) == 1L, sum(y$beyond) <= 1L, !any(y$wrong), !any(y$misplaced))
  !any(y$beyond)
}
expect("a comparison with a missing value fails its check, whichever side lacks it",
       !agrees("c1", "std_error", NA, .5) && !agrees("c1", "std_error", .5, NA) && !agrees("c1", "std_error", NA, NA) && agrees("c1", "std_error", .5, .5))
expect("two missing values agree only where the fit's own values are undefined",
       agrees("c1", "std_error", NA, NA, defined = FALSE) && !agrees("c1", "std_error", NA, .5, defined = FALSE))
expect("a relative tolerance is a share of the second value: check 1's standard errors, 1e-6",
       agrees("c1", "std_error", 100 + 5e-5, 100) && !agrees("c1", "std_error", 100 + 2e-4, 100) &&
         agrees("c1", "std_error", .01 + 5e-9, .01) && !agrees("c1", "std_error", .01 + 5e-8, .01))
expect("an absolute one is not: check 2's estimates",
       { l <- agreement_layouts[[4]]; tol <- unique(l$tolerance[l$check == check_names[["c2"]] & l$quantity == "estimate"])
         length(tol) == 1L && !agrees("c2", "estimate", 100 + 50 * tol, 100) && agrees("c2", "estimate", .01 + tol / 2, .01) &&
           !agrees("c2", "estimate", .01 + 2 * tol, .01) })

# Failed and fallback fits: the results and, as replicate() stores them, the
# comparisons that then were not made.
without <- function(i, method, reps, code, st = "error") {
  x <- base_results
  l <- layouts[[i]]
  x$estimate[rows_at(i, method, type = "structure", reps = reps)] <- code
  if (code == 0) {
    j <- rows_at(i, method, reps = reps)
    x$status[j] <- status_codes[[st]]
    for (col in c("estimate", "std_error", "df")) x[[col]][j] <- NA
  }
  a <- base_agreement
  al <- agreement_layouts[[i]]
  k <- which(a$scenario == i & a$rep %in% reps & (al$needs == method & (code == 0 | al$unstructured))[a$item])
  a$made[k] <- FALSE
  a$package[k] <- a$direct[k] <- NA
  list(results = x, agreement = a)
}
expect("30 of 60 failed fits of M1 in scenario 4: a material fit failure, m* = 5, and no failed agreement check",
       { w <- without(4L, "M1", 2:31, 0); out <- rerun(4L, w$results, w$agreement); d <- out$decisions
         setequal(changed(d), "fit failures 4 M1  ") && one_row(d, "(a)", "M1, with")$statistic == 5 && all(out$agreement$passed) })
expect("fits that fell back are no failed fits, and their comparisons of checks 1 and 4 are not made",
       { w <- without(4L, "M1", 2:31, 2); out <- rerun(4L, w$results, w$agreement)
         length(changed(out$decisions)) == 0L && all(out$agreement$passed) })
expect("a comparison left out although its fit was there fails its check",
       { a <- base_agreement; k <- which(a$scenario == 4 & a$rep == 2 & a$item == 1); a$made[k] <- FALSE; a$package[k] <- a$direct[k] <- NA
         g <- rerun(4L, agreement = a)$agreement; sum(!g$passed) == 1L && grepl("left out although", g$detail[!g$passed]) })
expect("a comparison that is missing, or made on another replication, fails its check",
       { a <- base_agreement[!(base_agreement$scenario == 13 & base_agreement$rep == 20 & base_agreement$item == 3), ]
         g <- rerun(13L, agreement = a)$agreement; b <- base_agreement; b$rep[b$scenario == 13 & b$rep == 20 & b$item == 3] <- 21L
         h <- rerun(13L, agreement = b[order(b$scenario, b$rep, b$item), ])$agreement
         sum(!g$passed) == 1L && sum(!h$passed) == 1L && grepl("not made on exactly the replications", h$detail[!h$passed]) })
expect("a scenario in which no fit was there leaves its rows without a verdict in the study run, and they are no defects",
       { w <- without(27L, "M1", seq_len(R), 0); out <- rerun(27L, w$results, w$agreement); g <- out$agreement
         anyNA(g$passed) && !any(g$passed %in% FALSE) && all(g$scenario[is.na(g$passed)] == 27) &&
           one_row(out$decisions, "outcome", "defects")$statistic == 0 && all(verdict_of(out$decisions, "agreement check") == "passed") })
expect("outside the study run, a level without a comparison stops the summary, with a message that gives no reason",
       { w <- without(28L, "M1", seq_len(R), 0); v <- without(27L, "M1", seq_len(R), 0)
         res <- w$results; res[res$scenario == 27, ] <- v$results[v$results$scenario == 27, ]
         a <- w$agreement; a[a$scenario == 27, ] <- v$agreement[v$agreement$scenario == 27, ]
         fails_with(rerun(27:28, res, a, "test"), "no comparison was made in this level") })

# ---- Inputs that stop the summary ------------------------------------------------------------------------------------

expect("a study run without the preflight's checks, with one missing, or with one that failed",
       fails_with(run(preflight = NULL), "are missing") && fails_with(run(preflight = pre[-1, ]), "has 10 checks, not 11") &&
         fails_with(run(preflight = transform(pre, passed = c(rep(TRUE, 10), FALSE))), "did not pass"))
expect("a run without agreement rows", fails_with(run(agreement = base_agreement[0, ]), "no agreement rows"))
expect("a status that is no code", fails_with(run({ x <- base_results; x$status[5] <- 9L; x }), "is not one of the codes"))
expect("a scenario whose rows do not fill its layout", fails_with(run(base_results[-7, ]), "do not fill its layout"))
expect("scenarios with different numbers of replications",
       fails_with(run(base_results[!(base_results$scenario == 28 & base_results$rep == R), ]), "differ in their replications"))

cat(sprintf("%d tests, %d failed\n", n_tests, length(test_failures)))
if (length(test_failures)) {
  cat(paste0("  FAILED: ", test_failures), sep = "\n")
  quit(save = "no", status = 1L)
}
