# Unit tests of the summary of the issue #143 simulation
# (attrition-summarize.R), on synthetic inputs with known answers. Run from
# the package root:
#
#   Rscript vignettes/articles/attrition-validation/attrition-summarize-tests.R
#
# No input comes from the study's data-generating mechanisms: the results,
# agreement rows, and preflight rows are made up, by hand or by the pattern
# of tools/sim/merge-test/attrition.R with numbers computed from their
# index, so every expected value is known before the code runs. Nothing is
# drawn at random, and the package is not loaded. The thresholds and counts
# come from the protocol ("Replications", "Decision rules"). The tests of
# whole summaries plant one departure, failure, or failed agreement check
# at a time in a made-up study run in which every claim holds, and look for
# the verdict that the protocol gives it, and for no other.
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it, and it writes no file. It stops with
# status 1 if any test fails.

# The study script's definitions, without its final sim_main() call, and
# the made-up rows of a study run.
local({
  for (e in parse(file.path("vignettes", "articles", "attrition-validation", "attrition-simulation.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("sim_main"))) next
    eval(e, globalenv())
  }
})
source(file.path("tools", "sim", "merge-test", "attrition.R"))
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

# ---- Constants and thresholds (protocol, "Decision rules") -----------------------------------------------

expect("one family of 896 tests: 526 of rule B, 274 of rule L, 96 of rule C, each at .05/896",
       identical(family_C, 896L) && identical(family_counts, c(B = 526L, L = 274L, C = 96L)) && sum(family_counts) == family_C &&
         near(alpha_family, 5.58e-5, 5e-8))
expect("the material tiers: 0.02 SD, 0.02 sqrt(.21) for risk differences, .075 for rates",
       near(material_departure, c(0.02, 0.0092), 5e-5) && identical(unname(material_departure[1]), 0.02) &&
         identical(c(nominal_rate, material_rate), c(0.05, 0.075)))
expect("rule D7: 80, 67, 54, 40 failed replications are documented and 313, 256, 199, 141 material at R = 5,000 to 2,000",
       identical(smallest_count(c(5000, 4000, 3000, 2000), failed_documented), c(80, 67, 54, 40)) &&
         identical(smallest_count(c(5000, 4000, 3000, 2000), failed_material), c(313, 256, 199, 141)))
expect("a rate fails from .0626, .0640, .0663, .0705, and is material from .0900, .0917, .0947, .0990",
       near(smallest_count(c(5000, 4000, 3000, 2000), nominal_rate) / c(5000, 4000, 3000, 2000), c(.0626, .0640, .0663, .0705), 5.1e-5) &&
         near(smallest_count(c(5000, 4000, 3000, 2000), material_rate) / c(5000, 4000, 3000, 2000), c(.0900, .0917, .0947, .0990), 5.1e-5))
expect("binomial_p() is the exact one-sided p-value", near(binomial_p(3, 10, .1), 1 - sum(dbinom(0:2, 10, .1))) && binomial_p(0, 10, .1) == 1)

# ---- What is judged (protocol, the table of the three rules) ------------------------------------------------

judged <- judged_all()
count <- function(rule, keep) vapply(which(keep), function(i) sum(judged[[i]][[rule]]), 0L)
at <- function(part, mech = NULL) scenarios$part == part & (if (is.null(mech)) TRUE else scenarios$mech %in% mech)
expect("rule B: 11 in M0 to M5, 5 in M6 and M7 (294); 20 per scenario of part B (160); 12 in part C (48); 3 in part D (24)",
       all(count("B", at("A", paste0("M", 0:5))) == 11L) && all(count("B", at("A", c("M6", "M7"))) == 5L) && sum(count("B", at("A"))) == 294L &&
         all(count("B", at("B")) == 20L) && all(count("B", at("C")) == 12L) && all(count("B", at("D")) == 3L))
expect("rule L: 10 in M0 and M1, 5 in M2 and M3, 4 in M4 and M5, 3 in M6 and M7 (170); 9 and 12 in part B (84); 5 in part C; none in part D",
       all(count("L", at("A", c("M0", "M1"))) == 10L) && all(count("L", at("A", c("M2", "M3"))) == 5L) &&
         all(count("L", at("A", c("M4", "M5"))) == 4L) && all(count("L", at("A", c("M6", "M7"))) == 3L) && sum(count("L", at("A"))) == 170L &&
         all(count("L", at("B", "T2a")) == 9L) && all(count("L", at("B", "T2b")) == 12L) && all(count("L", at("C")) == 5L) &&
         all(count("L", at("D")) == 0L))
expect("rule C: both intervals in M0 to M5 (48), part B (32), and part C (16), none in M6, M7, and part D",
       all(count("C", at("A", paste0("M", 0:5))) == 2L) && all(count("C", at("A", c("M6", "M7"))) == 0L) && all(count("C", at("B")) == 4L) &&
         all(count("C", at("C")) == 4L) && all(count("C", at("D")) == 0L))
labels_of <- function(i, rule) {
  l <- layouts[[i]][judged[[i]][[rule]], ]
  paste(l$method, l$contrast, l$center, l$comparison, l$occasion)
}
expect("part C: the adjusted simple effects, both Pretest x Treatment contrasts and their changes, and I at each occasion",
       setequal(labels_of(39, "B"), c(outer(c("MA Pretest x Treatment  ", "MU Pretest x Treatment  ", "MA Treatment | pretested  ",
                                              "MA Treatment | unpretested  ", "MA Bias I  "), 1:2, paste),
                                      "MA Change in Pretest x Treatment   2 vs 1", "MU Change in Pretest x Treatment   2 vs 1")) &&
         setequal(labels_of(39, "L"), c("MU Pretest x Treatment   1", "MU Pretest x Treatment   2", "MA Treatment | pretested   1",
                                        "MA Treatment | pretested   2", "MU Change in Pretest x Treatment   2 vs 1")))
expect("part D: the unadjusted Pretest x Treatment and both raw pretest effects",
       setequal(labels_of(43, "B"), c("MU Pretest x Treatment   ", "MU Pretest effect | control raw  ", "MU Pretest effect | treated raw  ")))
expect("M4's pretest main effect (target 0.009) is judged for bias and not for level",
       "MA Pretest main effect analyzed  " %in% labels_of(17, "B") && !"MA Pretest main effect analyzed  " %in% labels_of(17, "L") &&
         "MA Pretest main effect analyzed  " %in% labels_of(9, "L"))
expect("the level's tests have a target and a true value of 0", all(vapply(judged, function(j) all(abs(j$target[j$L]) < 1e-6 & j$truth[j$L] == 0), TRUE)))
smallest_nonzero <- local({ x <- abs(unlist(lapply(judged, function(j) j$target[j$B]))); min(x[x >= zero_target]) })
expect("no judged target lies between the zero limit and 0.008, so the limit decides nothing", smallest_nonzero > 0.008)

# ---- Row statistics ----------------------------------------------------------------------------------------------

x <- rbind(sin(1:9), cos(1:9) + 2)
m <- rbind(rep(c(TRUE, FALSE, TRUE), 3), rep(TRUE, 9))
rs <- row_stats(x, m)
brute <- function(v) { n <- length(v); sqrt((n - 1) / n * sum((v - mean(v))^2)) }
expect("row_stats(): counts, means, and SDs of the flagged entries",
       near(rs$n, c(6, 9)) && near(rs$mean, c(mean(x[1, m[1, ]]), mean(x[2, ]))) && near(rs$sd, c(sd(x[1, m[1, ]]), sd(x[2, ]))))
expect("row_jackknife() is the jackknife SE of the flagged values", near(row_jackknife(x, m), c(brute(x[1, m[1, ]]), brute(x[2, ]))))

# ---- A made-up study run -----------------------------------------------------------------------------------------------

R <- 60L
# Numbers strictly between 0 and 1 from the index: a sequence of equal
# steps by the golden ratio, which fills the interval evenly.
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
  a <- merge_test_pattern$agreement(s, seq_len(R), f)
  w <- merge_test_pattern$failures(s, seq_len(R), f)
  list(results = data.frame(scenario = i, rep = rep(seq_len(R), each = nrow(layouts[[i]])), r),
       agreement = data.frame(scenario = i, a), failures = data.frame(scenario = i, w))
})
bind <- function(part, x = made) { y <- do.call(rbind, lapply(x, `[[`, part)); rownames(y) <- NULL; y }
base_results <- bind("results")
base_agreement <- bind("agreement")
base_failures <- bind("failures")
pre <- merge_test_pattern$preflight()
info_of <- function(purpose) c(purpose = purpose, reps = as.character(R), task_size = "250")
run <- function(results = base_results, agreement = base_agreement, purpose = "study", preflight = pre) {
  summarize_attrition(results, agreement, base_failures, scenarios, info_of(purpose), preflight)
}
# The rows of the results in scenario `i` that a label picks.
rows_at <- function(i, method = NULL, contrast = NULL, center = NULL, occasion = NULL, comparison = NULL, interval = NULL, type = NULL,
                    reps = seq_len(R)) {
  l <- layouts[[i]]
  want <- list(method = method, contrast = contrast, center = center, occasion = occasion, comparison = comparison, interval = interval,
               type = type)
  keep <- rep(TRUE, nrow(l))
  for (v in names(want)) if (!is.null(want[[v]])) keep <- keep & l[[v]] %in% want[[v]]
  which(base_results$scenario == i & base_results$row %in% which(keep) & base_results$rep %in% reps)
}
moved <- function(rows, by) {
  x <- base_results
  for (col in c("estimate", "conf_low", "conf_high")) x[[col]][rows] <- x[[col]][rows] + by
  x
}
rule_row <- function(d, rule, applies) d$verdict[d$rule == rule & grepl(applies, d$applies_to, fixed = TRUE)]
triggered <- function(d) {
  x <- d[grepl("^D[1-8]$", d$rule) & !is.na(d$applies_to) & is.na(d$scenario), ]
  paste(x$rule, x$applies_to)[!x$verdict %in% c("not triggered", "the print gives I-fixed")]
}

base <- run()
dec <- base$decisions
expect("the study run's files", identical(names(base), c("agreement", "run-information", "performance", "decisions", "failures", "scenarios")))
expect("every claim of the made-up run holds: all 896 tests pass, no rule is triggered, and the print gives I-fixed twice",
       identical(as.integer(table(dec$rule[!is.na(dec$scenario)])[c("B", "L", "C", "D7")]), c(526L, 274L, 96L, 100L)) &&
         all(dec$verdict[!is.na(dec$scenario)] == "pass") && length(triggered(dec)) == 0L &&
         all(rule_row(dec, "D6", "") == "the print gives I-fixed"))
expect("the rows of D1 to D8: 1, 1, 2, 3, 2, 2, 2, and 3",
       identical(as.integer(table(factor(dec$rule[is.na(dec$scenario) & !grepl("^patterns", dec$rule)], paste0("D", 1:8)))),
                 c(1L, 1L, 2L, 3L, 2L, 2L, 2L, 3L)))
expect("every performance row has an MCSE above 0 or a note, and every decision a number (tools/sim/check-results.R)",
       all((is.finite(base$performance$mcse) & base$performance$mcse > 0) | nzchar(base$performance$mcse_note)) &&
         all(is.finite(dec$mcse) | is.finite(dec$threshold) | is.finite(dec$p_value)))
expect("the performance table has every measure of the protocol",
       setequal(unique(base$performance$measure),
                c("departure", "bias", "rejection_rate", "coverage", "empirical_se", "model_se", "model_se_relative_error", "power_E1",
                  "share_I_at_least_0.05_SD", "rejection_rate_loss_by_arm", "rejection_rate_equal_shifts", "mean_g", "sd_g", "failure_share")))
expect("the performance table names what each rule judges: 526, 274, 96, and 100 rows",
       identical(as.integer(table(base$performance$role)[c("judged by rule B", "judged by rule L", "judged by rule C", "judged by rule D7")]),
                 c(526L, 274L, 96L, 100L)))
expect("with two treatments, the loss test's rate says that the package simulates its p-value",
       { p <- base$performance[base$performance$measure == "rejection_rate_loss_by_arm", ]
         nrow(p) >= 50L && identical(grepl("simulated from 10,000 tables", p$mcse_note, fixed = TRUE), p$part == "B") })
expect("the pretest effects at the observed center are reported and not judged",
       { p <- base$performance[base$performance$center == "observed", ]; nrow(p) > 0L && all(p$role == "described") })
expect("no agreement row fails, and the study run gives the number of comparisons",
       all(base$agreement$passed) && all(base$agreement$comparisons[!grepl("^preflight", base$agreement$check)] > 0L))
expect("the share of |I| of at least 0.05 SD by n is the mean of its four scenarios",
       { p <- base$performance[base$performance$measure == "share_I_at_least_0.05_SD", ]
         sum(is.na(p$scenario)) == 2L && sum(!is.na(p$scenario)) == 8L &&
           near(p$estimate[is.na(p$scenario) & p$n == 50], mean(p$estimate[!is.na(p$scenario) & p$n == 50])) &&
           near(p$mcse[is.na(p$scenario) & p$n == 50], sqrt(sum(p$mcse[!is.na(p$scenario) & p$n == 50]^2)) / 4) })

# ---- One scenario's measures, against brute force, with failed fits ------------------------------------------------------------

s <- scenarios[11, ]
r11 <- base_results[base_results$scenario == 11, ]
lay <- layouts[[11]]
gone <- c(3L, 17L)
r11$status[r11$row == 2 & r11$rep %in% gone] <- status_codes[["error"]]
r11$estimate[r11$row == 2 & r11$rep %in% gone] <- NA
# Intervals that miss on each side: below the value and above it.
sides <- which(r11$row == 2 | r11$row %in% which(lay$interval == "I-delta"))
ends_below <- sides[r11$rep[sides] %in% c(5L, 9L, 12L)]
starts_above <- sides[r11$rep[sides] %in% c(6L, 30L)]
r11$conf_low[ends_below] <- -9
r11$conf_high[ends_below] <- -8
r11$conf_low[starts_above] <- 8
r11$conf_high[starts_above] <- 9
v <- scenario_values(r11, 1L, nrow(r11), s)
one <- scenario_measures(s, v, judged[[11]])
y <- r11[r11$row == 2 & !r11$rep %in% gone, ]
target <- judged[[11]]$target[2]
value <- function(measure, col = "estimate", method = "MA", contrast = contrast_pxt, p = one$performance, interval = "") {
  p[[col]][p$measure == measure & p$method == method & p$contrast == contrast & p$interval == interval & p$center == ""]
}
n <- nrow(y)
expect("row 2 of part A's layout is MA's Pretest x Treatment", identical(lay$method[2], "MA") && identical(lay$contrast[2], contrast_pxt))
expect("departure: the mean less the target, over the replications that gave the value, with its MCSE",
       near(value("departure"), mean(y$estimate) - target) && near(value("departure", "mcse"), sd(y$estimate) / sqrt(n)) &&
         value("departure", "n_success") == n && n == R - 2L && near(value("departure", "target"), 0.178, 5e-4))
expect("bias: the mean less the true value", near(value("bias"), mean(y$estimate)) && value("bias", "truth") == 0)
rate <- mean(y$p_value < .05)
expect("rejection rate and its MCSE", near(value("rejection_rate"), rate) && near(value("rejection_rate", "mcse"), sqrt(rate * (1 - rate) / n)))
expect("coverage of the true value, with misses on each side",
       near(value("coverage"), mean(y$conf_low <= 0 & 0 <= y$conf_high)) && mean(y$conf_high < 0) >= 3 / n && mean(y$conf_low > 0) >= 2 / n)
expect("empirical SE", near(value("empirical_se"), sd(y$estimate)) && near(value("empirical_se", "mcse"), sd(y$estimate) / sqrt(2 * (n - 1))))
ms <- sqrt(mean(y$std_error^2))
loo <- vapply(seq_len(n), function(i) sqrt(mean(y$std_error[-i]^2)), 0)
loo_rel <- vapply(seq_len(n), function(i) 100 * (sqrt(mean(y$std_error[-i]^2)) / sd(y$estimate[-i]) - 1), 0)
expect("model SE and its jackknife MCSE", near(value("model_se"), ms) && near(value("model_se", "mcse"), brute(loo)))
expect("the relative error of the model SE and its jackknife MCSE",
       near(value("model_se_relative_error"), 100 * (ms / sd(y$estimate) - 1), 1e-9) && near(value("model_se_relative_error", "mcse"), brute(loo_rel), 1e-8))
pw <- mean(2 * pt(-abs((y$estimate + 0.3) / y$std_error), y$df) < .05)
expect("power in E1 from E0's estimates moved by 0.3", near(value("power_E1"), pw) && nrow(one$performance[one$performance$measure == "power_E1", ]) == 2L)
bi <- r11[r11$row == which(lay$interval == "I-delta"), ]
expect("coverage of the population I by each interval",
       near(value("coverage", contrast = bias_label, interval = "I-delta"), mean(bi$conf_low <= target & target <= bi$conf_high)))
expect("the failure share counts MA's replications with a failed judged quantity",
       near(value("failure_share", contrast = "any judged quantity"), 2 / R) && near(value("failure_share", method = "MU", contrast = "any judged quantity"), 0))
f11 <- one$failures
expect("failures: by quantity and status, by method, and the warnings by class",
       f11$error[f11$kind == "values not returned" & f11$method == "MA" & f11$contrast == contrast_pxt] == 2L &&
         f11$count[f11$kind == "failed fits (rule D7)" & f11$method == "MA"] == 2L &&
         f11$count[f11$kind == "failed fits (rule D7)" & f11$method == "MU"] == 0L &&
         f11$count[f11$kind == "warnings of the method's calls, by class" & f11$method == "MU" & f11$contrast == "simpleWarning"] ==
           sum(r11$estimate[r11$row == which(lay$method == "MU" & lay$contrast == "warnings" & lay$comparison == "simpleWarning")]))
# The descriptive quantities, on numbers planted in scenario 1: I in SD
# units on both sides of 0, two p-values that reject in different
# replications, and g.
r1 <- base_results[base_results$scenario == 1, ]
row_of <- function(contrast) which(layouts[[1]]$type == "data" & layouts[[1]]$contrast == contrast)
planted <- list(bias_sd = rep(c(-0.2, -0.05, 0.01, 0.06), length.out = R), loss_test_p = rep(c(0.01, 0.5, 0.6), length.out = R),
                equal_shifts_p = rep(c(0.7, 0.04, 0.03, 0.02), length.out = R), g = 0.1 * sin(seq_len(R)))
for (q in names(planted)) r1$estimate[r1$row == row_of(q)] <- planted[[q]]
d1 <- scenario_measures(scenarios[1, ], scenario_values(r1, 1L, nrow(r1), scenarios[1, ]), judged[[1]])$performance
described_as <- function(measure, value, mcse) {
  x <- d1[d1$measure == measure, ]
  nrow(x) == 1L && near(x$estimate, value) && near(x$mcse, mcse) && x$n_success == R && x$role == "described"
}
expect("the descriptive quantities: |I| of at least 0.05 SD, both tests' rejection rates, and the mean and SD of g",
       described_as("share_I_at_least_0.05_SD", 3 / 4, sqrt(3 / 16 / R)) &&
         described_as("rejection_rate_loss_by_arm", 1 / 3, sqrt(2 / 9 / R)) &&
         described_as("rejection_rate_equal_shifts", 3 / 4, sqrt(3 / 16 / R)) &&
         described_as("mean_g", mean(planted$g), sd(planted$g) / sqrt(R)) &&
         described_as("sd_g", sd(planted$g), sd(planted$g) / sqrt(2 * (R - 1))))
expect("one test per judged quantity: 11, 5, 2, and 2 in scenario 11",
       identical(vapply(one$tests, nrow, 0L), c(B = 11L, L = 5L, C = 2L, D7 = 2L)))
expect("power in part D comes from its E1 scenarios",
       { p <- base$performance; setequal(p$scenario[p$measure == "power_E1" & p$part == "D"], c(44L, 46L, 48L, 50L)) &&
           near(p$estimate[p$measure == "power_E1" & p$scenario == 44 & p$method == "MU"],
                mean(base_results$p_value[rows_at(44, "MU", contrast_pxt)] < .05)) })
expect("the coverage of I in M6 and M7 is described, not judged",
       { p <- base$performance; all(p$role[p$measure == "coverage" & p$contrast == bias_label & p$mech %in% c("M6", "M7")] == "described") })

# ---- The tests' p-values and verdicts --------------------------------------------------------------------------------------------

tb <- data.frame(scenario = c(1, 1, 1, 1, 43, 1, 1, 1), n = c(5000, 5000, 5000, 5000, 5000, 5000, 0, 5000),
                 statistic = c(0.0060, 0.018, 0.045, -0.045, 0.012, 0, NA, 0.001), mcse = c(0.0049, 0.0040, 0.0049, 0.0049, 0.0005, 0, NA, 0))
tt <- test_B(tb, scenarios)
expect("rule B: the two-sided and the material p-value, in SD units and for a risk difference",
       near(tt$p_value[1:2], 2 * pnorm(-c(0.0060 / 0.0049, 4.5))) && near(tt$p_material[c(3, 4)], rep(pnorm(-(0.045 - 0.02) / 0.0049), 2)) &&
         near(tt$p_material[5], pnorm(-(0.012 - 0.02 * sqrt(.21)) / 0.0005)))
expect("rule B: pass, departs, material on both sides, material in part D; exactly on target with no spread; not computed; off with no spread",
       identical(tt$verdict, c("pass", "departs", "material failure", "material failure", "material failure", "pass",
                               "material failure: cannot be computed", "departs")))
tb1 <- test_B(data.frame(scenario = 1, n = 1, statistic = 0.5, mcse = NA_real_), scenarios)
tr1 <- test_rate(data.frame(n = c(1, 1), count = c(0, 1)))
expect("one replication: rule B cannot be computed, which is material; the exact tests of rules L and C are made, and one count cannot reject",
       identical(tb1$verdict, "material failure: cannot be computed") && identical(tr1$verdict, c("pass", "pass")) &&
         near(tr1$p_value, c(1, .05)) && near(tr1$p_material, c(1, .075)))
tr <- test_rate(data.frame(n = c(5000, 5000, 5000, 5000, 0), count = c(312, 313, 449, 450, 0)))
expect("rules L and C: 312 of 5,000 pass, 313 depart, 450 are material; none computed is material",
       identical(tr$verdict, c("pass", "departs", "departs", "material failure", "material failure: cannot be computed")))
td <- test_rate(data.frame(n = 5000, count = c(79, 80, 312, 313)), failed_documented, failed_material)
expect("rule D7: 79, 80, 312, and 313 failed replications", identical(td$verdict, c("pass", "departs", "departs", "material failure")))

# ---- Planted departures: each leads to the protocol's rules and to no other --------------------------------------------------------

# To plant something in one scenario, only that scenario is computed again:
# its tests take the place of the made-up run's, and decisions_table()
# decides from all 50, as in summarize_attrition().
span <- lapply(scenarios$scenario, function(i) range(which(base_results$scenario == i)))
measures_of <- function(results, i) {
  scenario_measures(scenarios[i, ], scenario_values(results, span[[i]][1], span[[i]][2], scenarios[i, ]), judged[[i]])
}
base_tests <- lapply(scenarios$scenario, function(i) measures_of(base_results, i)$tests)
no_checks <- data.frame(check = character(), part = character(), stringsAsFactors = FALSE)
verdicts <- function(i, results) {
  tests <- base_tests
  tests[[i]] <- measures_of(results, i)$tests
  decisions_table(tests, no_checks, character(), scenarios)
}
expect("deciding from the scenarios' tests gives the summary's own decisions",
       identical(decisions_table(base_tests, no_checks, character(), scenarios), dec))
d <- verdicts(9L, moved(rows_at(9, "MA", contrast_pxt), 0.5))
expect("a material departure of the adjusted contrast in M2: D1 and D3 for the glm",
       identical(triggered(d), c("D1 M0 to M5, part B, part D, and agreement checks 1, 2, and 4", "D3 fit_solomon_glm(), parts A and B")) &&
         identical(d$leads_to[d$rule == "B" & d$scenario %in% 9 & d$verdict == "material failure"], "D1 D3") &&
         identical(rule_row(d, "D3", "glm"), "the print drops the sentence that the adjusted test is off by I under premise A"))
d <- verdicts(1L, moved(rows_at(1, type = "bias"), 0.5))
expect("a material departure of I-hat in M0 reaches D3 through D1, and its intervals miss I, so no interval is printed",
       identical(rule_row(d, "D3", "glm"), "the print drops the sentence that the adjusted test is off by I under premise A (through D1)") &&
         identical(rule_row(d, "D6", "glm"), "the print gives I without an interval") && identical(rule_row(d, "D6", "mmrm"), "the print gives I-fixed"))
d <- verdicts(25L, moved(rows_at(25, "MA", contrast_pxt), 0.5))
expect("a material departure in M6 goes to D3 and D4, not to D1",
       identical(triggered(d), c("D3 fit_solomon_glm(), parts A and B", "D4 M6")) && identical(d$leads_to[d$verdict == "material failure"], "D3 D4"))
d <- verdicts(28L, moved(rows_at(28, "MU", contrasts_all[5]), 0.5))
expect("a material departure of a raw pretest effect in M7 goes to D4 alone", identical(triggered(d), "D4 M7"))
d <- verdicts(40L, moved(rows_at(40, "MA", contrast_change), -0.5))
expect("a material departure of the adjusted change in part C: D3 for the mixed model and D4",
       identical(triggered(d), c("D3 fit_solomon_mmrm(), part C", "D4 part C")))
d <- verdicts(47L, moved(rows_at(47, "MU", contrasts_all[6]), 0.5))
expect("a material departure in part D: D1 alone", identical(triggered(d), "D1 M0 to M5, part B, part D, and agreement checks 1, 2, and 4"))
sd_row <- function(i, ...) sd(base_results$estimate[rows_at(i, ...)]) / sqrt(R)
d <- verdicts(13L, moved(rows_at(13, "MU", contrasts_all[3]), 4.5 * sd_row(13, "MU", contrasts_all[3])))
expect("a departure that is not material: D2 alone, with its scenario and contrast named",
       identical(triggered(d), "D2 rules B, L, and C, all parts") && sum(d$verdict == "departs") == 1L &&
         grepl("scenario 13: MU Treatment | pretested", d$detail[d$rule == "D2"], fixed = TRUE))
rejecting <- function(rows) { x <- base_results; x$p_value[rows] <- 0.01; x }
d <- verdicts(10L, rejecting(rows_at(10, "MU", contrast_pxt)))
expect("a material level failure of the unadjusted contrast under premise A: both rows of D5",
       identical(triggered(d), c("D5 rule L, all parts", "D5 the unadjusted Pretest x Treatment under premise A")))
d <- verdicts(39L, rejecting(rows_at(39, "MU", contrast_change)))
expect("a material level failure of the unadjusted change in part C: the first row of D5 alone",
       identical(triggered(d), "D5 rule L, all parts"))
d <- verdicts(22L, rejecting(rows_at(22, "MA", contrast_pxt)))
expect("a material level failure of the adjusted contrast in M5: the first row of D5 alone", identical(triggered(d), "D5 rule L, all parts"))
d <- verdicts(43L, rejecting(rows_at(43, "MU", contrast_pxt)))
expect("part D's rejection rates are not judged", length(triggered(d)) == 0L)
missing_I <- function(rows, column = "conf_low", value = 9) { x <- base_results; x[[column]][rows] <- value; x }
d <- verdicts(33L, missing_I(rows_at(33, type = "bias", comparison = "T2 vs C", interval = "I-fixed")))
expect("I-fixed departs in part B: the glm prints I-delta, the mixed model still I-fixed",
       identical(rule_row(d, "D6", "glm"), "the print gives I-delta") && identical(rule_row(d, "D6", "mmrm"), "the print gives I-fixed"))
d <- verdicts(33L, missing_I(rows_at(33, type = "bias", comparison = "T2 vs C", interval = "I-fixed"), "conf_high", -9))
expect("an interval that ends below I misses it too", identical(rule_row(d, "D6", "glm"), "the print gives I-delta"))
d <- verdicts(33L, missing_I(rows_at(33, type = "bias", comparison = "T2 vs C", interval = "I-delta")))
expect("I-delta alone departs: the print keeps I-fixed, the adopted method", identical(rule_row(d, "D6", "glm"), "the print gives I-fixed"))
d <- verdicts(41L, missing_I(rows_at(41, type = "bias", occasion = "2")))
expect("both depart in part C: the mixed model prints no interval, the glm I-fixed",
       identical(rule_row(d, "D6", "mmrm"), "the print gives I without an interval") && identical(rule_row(d, "D6", "glm"), "the print gives I-fixed"))
d <- verdicts(29L, missing_I(rows_at(29, type = "bias")))
expect("coverage in M7 is described and decides nothing", length(triggered(d)) == 0L)

# Failed fits: the results and, as replicate() stores them, the comparisons
# that then were not made.
stopping <- function(i, method, reps, status = "error") {
  x <- base_results
  j <- rows_at(i, method, reps = reps, type = c("effect", "bias"))
  x$status[j] <- status_codes[[status]]
  for (col in value_columns) x[[col]][j] <- NA
  a <- base_agreement
  k <- which(a$scenario == i & a$rep %in% reps & grepl(method, agreement_layouts[[i]]$needs, fixed = TRUE)[a$item])
  a$made[k] <- FALSE
  a$package[k] <- a$direct[k] <- NA
  list(results = x, agreement = a)
}
st <- stopping(3, "MU", 21:30)
b3 <- run(st$results, st$agreement)
expect("10 of 60 failed fits: a documented limitation (D7), no failed agreement check, and 50 replications in the measures",
       identical(triggered(b3$decisions), "D7 share of failed fits above .01, not above .05") && all(b3$agreement$passed) &&
         b3$decisions$verdict[b3$decisions$rule == "D7" & b3$decisions$scenario %in% 3 & b3$decisions$method == "MU"] == "documented limitation" &&
         all(b3$performance$n_success[b3$performance$scenario %in% 3 & b3$performance$method == "MU" & b3$performance$measure == "bias"] == 50L))
st <- stopping(45, "MA", 1:40, "error")
d <- verdicts(45L, st$results)
expect("40 of 60 failed fits of part D's standardized contrasts, which no other rule judges: material (D7)",
       identical(triggered(d), "D7 share of failed fits above .05"))
st <- stopping(42, "MA", seq_len(R), "not_converged")
b42 <- run(st$results, st$agreement)
d <- b42$decisions
expect("a mixed model that never converges: material failures of every rule that covers its quantities, and the comparisons without a verdict",
       all(d$verdict[d$scenario %in% 42 & d$rule %in% c("B", "L", "C") & d$method == "MA"] == "material failure: cannot be computed") &&
         setequal(triggered(d), c("D3 fit_solomon_mmrm(), part C", "D4 part C", "D5 rule L, all parts", "D6 fit_solomon_mmrm(), part C",
                                  "D7 share of failed fits above .05")) &&
         anyNA(b42$agreement$passed) && !any(b42$agreement$passed %in% FALSE) && !any(grepl("^void", d$verdict)))
expect("outside the study run, comparisons that could never be made stop the summary",
       fails_with(run(st$results, st$agreement, purpose = "gate"), "a fit that it needs had stopped in every replication"))
counted_rows <- function(i, m) { l <- layouts[[i]][failure_rows(scenarios[i, ], m, judged[[i]]), ]; paste(l$contrast, l$center) }
expect("rule D7 in part D counts MA's seven standardized contrasts, not the pretest effects at the observed center, and MU's judged three",
       setequal(counted_rows(43, "MA"), c(paste(contrasts_treat, ""), paste(contrasts_pretest, "analyzed"))) && length(counted_rows(43, "MA")) == 7L &&
         setequal(counted_rows(43, "MU"), c(paste(contrast_pxt, ""), paste(contrasts_pretest[1:2], "raw"))))
undefined <- base_results
undefined$status[rows_at(45, "MA", center = "observed", reps = 1:30)] <- status_codes[["undefined"]]
expect("in part D too, an undefined effect at the observed center is not a failed fit, and one at the default center is",
       length(triggered(verdicts(45L, undefined))) == 0L &&
         { undefined$status[rows_at(45, "MA", contrasts_all[5], center = "analyzed", reps = 1:30)] <- status_codes[["undefined"]]
           identical(triggered(verdicts(45L, undefined)), "D7 share of failed fits above .05") })
undefined <- base_results
undefined$status[rows_at(2, "MA", contrasts_all[7], center = "analyzed", reps = 1:30)] <- status_codes[["undefined"]]
expect("a replication is a failed fit when any judged quantity is undefined",
       identical(triggered(verdicts(2L, undefined)), "D7 share of failed fits above .05"))
undefined <- base_results
undefined$status[rows_at(2, "MA", contrasts_all[7], center = "observed", reps = 1:30)] <- status_codes[["undefined"]]
expect("an undefined quantity that is not judged is not a failed fit", length(triggered(verdicts(2L, undefined))) == 0L)

# ---- Agreement checks ----------------------------------------------------------------------------------------------------------------------

tol_of <- function(i) protocol_tolerance(agreement_layouts[[i]], scenarios$part[i])
expect("tolerances of parts A and B: 1e-8, then 1e-10 for the contrasts' rows and 1e-8 for the rest, 1e-10, and 0",
       all(vapply(c(1L, 31L), function(i) {
         l <- agreement_layouts[[i]]
         rows <- l$quantity %in% c("estimate", "std_error", "p_value", "conf_low", "conf_high")
         c2 <- l$check == "2. package = study"
         all(tol_of(i)[l$check == "1. identity"] == 1e-8) && all(tol_of(i)[c2 & rows] == 1e-10) && all(tol_of(i)[c2 & !rows] == 1e-8) &&
           all(tol_of(i)[l$check == "3. equivariance"] == 1e-10) && all(tol_of(i)[l$check == "4. no dropouts' rows"] == 0)
       }, TRUE)))
# MU's own values in part D (Amendment 1), by the names of agreement.csv.
own_D <- c("MU's own estimate = observed proportions", "MU's own p_value = proportions and MU's std_error",
           "MU's own conf_low = proportions and MU's std_error", "MU's own conf_high = proportions and MU's std_error")
expect("tolerances of part C, 1e-6 throughout, and of part D, 1e-10 for the contrasts' rows, 1e-8 for the shifts, and 1e-6 for MU's own values",
       all(tol_of(39) == 1e-6) &&
         all(vapply(43:50, function(i) {
           q <- agreement_layouts[[i]]$quantity
           identical(tol_of(i), ifelse(q %in% c("shift", "shift SE"), 1e-8, ifelse(q %in% own_D, 1e-6, 1e-10))) &&
             identical(as.integer(table(factor(tol_of(i), c(1e-10, 1e-8, 1e-6)))), c(11L, 4L, 4L))
         }, TRUE)))
item_of <- function(i, check, quantity = NULL, method = NULL) {
  l <- agreement_layouts[[i]]
  which(l$check == check_names[[check]] & (if (is.null(quantity)) TRUE else l$quantity == quantity) & (if (is.null(method)) TRUE else l$method == method))[1L]
}
tampered <- function(i, item, edit) {
  a <- base_agreement
  k <- which(a$scenario == i & a$item == item)
  a <- edit(a, k)
  attr(a, "scenario") <- as.integer(i)
  a
}
off_by <- function(by, rep = 7L) function(a, k) { a$package[k[rep]] <- a$package[k[rep]] + by; a }
# The failed checks of the scenario in which something is planted (its
# number is `attr(a, "scenario")`), as the study run's agreement.csv gives
# them.
failed_checks <- function(a, r = base_results) {
  i <- attr(a, "scenario")
  s <- scenarios[i, ]
  x <- agreement_summary(agreement_items(a[a$scenario == i, ], s, scenario_values(r, span[[i]][1], span[[i]][2], s)), pre, TRUE)
  x <- x[!x$passed %in% TRUE, ]
  if (!nrow(x)) return(character())
  paste0(substr(x$check, 1, 1), "/", x$scenario, "/", x$quantity)
}
expect("a difference just beyond the tolerance fails, one just within it passes: checks 1 to 3, by part",
       all(vapply(list(list(5L, "c1", NULL, 1e-8), list(5L, "c2", "conf_low", 1e-10), list(32L, "c2", "I SE delta", 1e-8), list(41L, "c2", "slope", 1e-6),
                       list(43L, "c2", "observed proportions", 1e-10), list(44L, "c2", "shift SE", 1e-8), list(6L, "c3", "df", 1e-10), list(42L, "c3", "std_error", 1e-6)), function(z) {
         i <- z[[1]]
         item <- item_of(i, z[[2]], z[[3]])
         length(failed_checks(tampered(i, item, off_by(1.2 * z[[4]])))) == 1L && length(failed_checks(tampered(i, item, off_by(0.8 * z[[4]])))) == 0L
       }, TRUE)))
expect("part D: a difference in any field of the unadjusted row fails, by its own name",
       all(vapply(c("std_error", "p_value", "conf_low", "conf_high"), function(q) {
         item <- item_of(44L, "c2", q, "MU")
         identical(failed_checks(tampered(44L, item, off_by(1.2e-10))), paste0("2/44/", q)) &&
           length(failed_checks(tampered(44L, item, off_by(0.8e-10)))) == 0L
       }, TRUE)))
expect("part D: each of MU's own values fails above 1e-6 on either side, by its own name, and passes at 1e-7 and just below 1e-6",
       all(vapply(own_D, function(q) {
         item <- item_of(44L, "c2", q, "MU")
         all(vapply(c(0.01, 1.1e-6, -1.1e-6), function(by) identical(failed_checks(tampered(44L, item, off_by(by))), paste0("2/44/", q)), TRUE)) &&
           all(vapply(c(1e-7, -1e-7, 0.9e-6), function(by) length(failed_checks(tampered(44L, item, off_by(by)))) == 0L, TRUE))
       }, TRUE)))
own_gone <- function(method) {
  st <- stopping(46L, method, seq_len(R))
  a <- st$agreement
  attr(a, "scenario") <- 46L
  list(a = a, results = st$results)
}
expect("part D: MU's own values are compared where MA stopped, and must be; where MU stopped they have no verdict",
       { x <- own_gone("MA")
         y <- own_gone("MU")
         k <- which(x$a$scenario == 46 & x$a$item == item_of(46L, "c2", own_D[1]))[5]
         z <- x$a
         z$made[k] <- FALSE
         z$package[k] <- z$direct[k] <- NA
         !any(sub("^2/46/", "", failed_checks(x$a, x$results)) %in% own_D) && all(paste0("2/46/", own_D) %in% failed_checks(y$a, y$results)) &&
           paste0("2/46/", own_D[1]) %in% failed_checks(z, x$results) })
expect("a missing value of the package fails", identical(failed_checks(tampered(8L, item_of(8L, "c2", "I"), function(a, k) { a$package[k[2]] <- NA; a })), "2/8/I"))
both_missing <- tampered(8L, item_of(8L, "c2", "I"), function(a, k) { a$package[k[2]] <- a$direct[k[2]] <- NA; a })
flagged <- base_results
flagged$status[rows_at(8, "MA", type = "bias", reps = 2L)] <- status_codes[["undefined"]]
expect("two missing values agree only where a value of the fit is undefined",
       identical(failed_checks(both_missing), "2/8/I") && length(failed_checks(both_missing, flagged)) == 0L)
expect("a comparison dropped, repeated, moved to another replication, or skipped without a failed fit is a failed check",
       identical(failed_checks(tampered(4L, item_of(4L, "c1"), function(a, k) a[-k[9], ])), "1/4/gap = -b (difference)") &&
         identical(failed_checks(tampered(4L, item_of(4L, "c4", "values of I given"), function(a, k) { a$rep[k] <- 2L; a })), "4/4/values of I given") &&
         identical(failed_checks(tampered(4L, item_of(4L, "c3", "shift"), function(a, k) { a$rep[k[20]] <- 21L; a })), "3/4/shift") &&
         identical(failed_checks(tampered(4L, item_of(4L, "c2", "g"), function(a, k) { a$rep[k[3]] <- 4L; a })), "2/4/g") &&
         identical(failed_checks(tampered(4L, item_of(4L, "c2", "g"), function(a, k) { a$made[k[3]] <- FALSE; a })), "2/4/g"))
expect("a check left out of a scenario altogether is a failed check",
       { a <- base_agreement[!(base_agreement$scenario == 36 & base_agreement$item %in% which(agreement_layouts[[36]]$check == check_names[["c3"]])), ]
         attr(a, "scenario") <- 36L
         x <- failed_checks(a)
         length(x) >= 6L && all(startsWith(x, "3/36/")) })
expect("check 4 is exact", identical(failed_checks(tampered(4L, item_of(4L, "c4", "the reason is given"), function(a, k) { a$package[k] <- 0; a })), "4/4/the reason is given"))
expect("a row that the layout does not have stops the summary",
       fails_with(run(agreement = tampered(4L, 1L, function(a, k) { a$item[k[1]] <- 999L; a })), "agreement rows that its layout does not have"))

bad2 <- tampered(34L, item_of(34L, "c2", "g"), off_by(1))
d <- run(agreement = bad2)$decisions
expect("a failed check 2 in the study run: D1, with every other verdict void",
       identical(d$verdict[d$rule == "D1"], "defect: v1.0 is not tagged until the cause is found and fixed") &&
         grepl("agreement check 2. package = study failed in part B", d$detail[d$rule == "D1"], fixed = TRUE) &&
         all(startsWith(d$verdict[!d$rule %in% c("D1", "D8")], "void")))
badD <- tampered(45L, item_of(45L, "c2", own_D[1]), off_by(0.01))
b <- run(agreement = badD)
expect("0.01 in one replication of MU's own estimate in part D, in the study run: check 2 fails there alone, D1, every other verdict void",
       identical(b$agreement[b$agreement$passed %in% FALSE, "quantity"], own_D[1]) && identical(b$agreement[b$agreement$passed %in% FALSE, "scenario"], 45L) &&
         identical(b$decisions$verdict[b$decisions$rule == "D1"], "defect: v1.0 is not tagged until the cause is found and fixed") &&
         grepl("agreement check 2. package = study failed in part D", b$decisions$detail[b$decisions$rule == "D1"], fixed = TRUE) &&
         all(startsWith(b$decisions$verdict[!b$decisions$rule %in% c("D1", "D8")], "void")))
bad3 <- tampered(6L, item_of(6L, "c3", "estimate"), off_by(1))
b <- run(agreement = bad3)
d <- b$decisions
expect("a failed check 3 in part A: no measure, test, or count of failures of the part, and D8",
       !any(b$performance$part == "A") && !any(d$part == "A") && !any(b$failures$part == "A") &&
         grepl("the E1 shortcut is abandoned", rule_row(d, "D8", "part A"), fixed = TRUE) && identical(rule_row(d, "D8", "part B"), "not triggered") &&
         identical(rule_row(d, "D6", "glm"), "not decided: rule D8 withholds a part it covers") && identical(rule_row(d, "D6", "mmrm"), "the print gives I-fixed") &&
         identical(rule_row(d, "D4", "M6"), "not decided: rule D8 withholds a part it covers") && identical(rule_row(d, "D4", "part C"), "not triggered") &&
         any(b$performance$part == "B") && !any(grepl("^void", d$verdict)))
bad3_all <- base_agreement
for (i in c(6L, 34L, 42L)) {
  k <- which(bad3_all$scenario == i & bad3_all$item == item_of(i, "c3", "estimate"))[7L]
  bad3_all$package[k] <- bad3_all$package[k] + 1
}
b <- run(agreement = bad3_all)
d <- b$decisions
tests <- d[d$rule %in% c("B", "L", "C", "D7") & !is.na(d$scenario), ]
rules <- d[grepl("^D[1-7]$", d$rule) & is.na(d$scenario), ]
expect("a failed check 3 in each of parts A, B, and C: part D's measures, 24 tests of rule B, and 16 of D7 remain, and D1 to D7 are not decided",
       identical(names(b), names(base)) && identical(unique(b$performance$part), "D") && all(tests$part == "D") &&
         identical(c(table(tests$rule)), c(B = 24L, D7 = 16L)) && !any(b$failures$part %in% c("A", "B", "C")) &&
         sum(d$rule == "D8") == 3L && all(grepl("the E1 shortcut is abandoned", d$verdict[d$rule == "D8"], fixed = TRUE)) &&
         setequal(rules$rule, paste0("D", 1:7)) && all(rules$verdict == "not decided: rule D8 withholds a part it covers"))

# ---- What a code-testing run and the gate may show --------------------------------------------------------------------------------------------

for (purpose in c("test", "gate")) {
  x <- run(purpose = purpose)
  expect(paste0("a ", purpose, " run's summary has the agreement checks and the run information, and no count of comparisons"),
         identical(names(x), c("agreement", "run-information")) && !"comparisons" %in% names(x$agreement) && all(x$agreement$passed) &&
           all(is.na(x$agreement$scenario)))
  expect(paste0("a ", purpose, " run stops at a failed check of any number, and names the scenario"),
         fails_with(run(agreement = bad2, purpose = purpose), "(scenarios 34)") && fails_with(run(agreement = bad3, purpose = purpose), "3. equivariance"))
  expect(paste0("a ", purpose, " run stops at 0.01 in MU's own estimate in part D, and says what was compared"),
         fails_with(run(agreement = badD, purpose = purpose), "(part D, MU, MU's own estimate = observed proportions)") &&
           fails_with(run(agreement = badD, purpose = purpose), "(scenarios 45)"))
}
expect("no agreement rows at all stop every summary, and the message says so",
       all(vapply(c("test", "gate", "study"), function(p) {
         fails_with(run(agreement = NULL, purpose = p), "the run has no agreement rows") &&
           fails_with(run(agreement = base_agreement[0, ], purpose = p), "the run has no agreement rows")
       }, TRUE)))
kind <- function(text) which(startsWith(pre$check, text))
expect("the summary needs the preflight, with its 115 checks of the targets, 21 of the posted values, and 4 of the packages, all passed",
       nrow(pre) == 140L && fails_with(check_preflight(NULL), "are missing") &&
         fails_with(check_preflight(pre[-kind("target: ")[5], ]), "114 checks of the targets") &&
         fails_with(check_preflight(pre[-kind("posted value: ")[5], ]), "20 checks of the posted values and 4 of the packages") &&
         fails_with(check_preflight(pre[-kind("made up")[2], ]), "21 checks of the posted values and 3 of the packages") &&
         all(vapply(c(1L, 9L, 140L), function(i) fails_with(check_preflight(transform(pre, passed = seq_len(nrow(pre)) != i)), "did not pass"), TRUE)) &&
         fails_with(run(preflight = pre[-1, ]), "3 of the packages") && identical(check_preflight(pre), pre))
expect("the summary stops at results that do not fill the layouts, or with an unknown status",
       fails_with(run(base_results[-7, ]), "do not fill its layout") && fails_with(run(transform(base_results, status = 9L)), "not one of the codes") &&
         fails_with(run(base_results[base_results$scenario != 50, ]), "lack a scenario"))

# ---- Failures, patterns, and the run information -------------------------------------------------------------------------------------------------

w <- base$failures[is.na(base$failures$replications), ]
expect("the harness's warnings: those of the checks' own calls apart, with the check and their class",
       setequal(unique(w$contrast), c("made_up_warning", "made_up_warning (check 3)")) && all(w$count == R / 2) &&
         all(startsWith(w$kind[w$contrast == "made_up_warning (check 3)"], "warnings of the agreement checks' own calls")))
flat <- test_table(base_tests, scenarios)
flat$p_value <- 0.5
flat$p_material <- 0.5
flat$p_value[flat$rule == "L" & flat$part == "B" & flat$n == 50][1:7] <- 0.01
pat <- pattern_rows(flat)
line <- function(rule, set) pat$verdict[pat$rule == paste("patterns:", rule) & pat$applies_to == set]
expect("patterns: the tests with p < .05 against 5%, over all tests and by part, mechanism, n, rho, and contrast",
       identical(line("rule L", "all tests"), "described: 7 of 274 tests with p < .05 (unadjusted), 13.7 expected by chance") &&
         identical(line("rule L", "part B"), "described: 7 of 84 tests with p < .05 (unadjusted), 4.2 expected by chance") &&
         startsWith(line("rule L", "n = 50"), "described: 7 of 137") && startsWith(line("rule L", "n = 200"), "described: 0 of 137") &&
         startsWith(line("rule B", "M2 (part C)"), "described: 0 of 48") && startsWith(line("rule B", "rho = 0.5"), "described: 0 of 268") &&
         startsWith(line("rule C, I-fixed", "all tests"), "described: 0 of 48") && startsWith(line("rule C, I-delta", "part B"), "described: 0 of 16") &&
         startsWith(line("rule D7, share above .05", "all tests"), "described: 0 of 100") &&
         startsWith(line("rule B", "MU, Pretest x Treatment"), "described: 0 of"))
ri <- base$`run-information`
expect("the run information: the packages' versions, the rules' constants, and the checks' outcome",
       !anyDuplicated(ri$item) && identical(ri$value[ri$item == "family_tests"], "896") && identical(ri$value[ri$item == "agreement_checks"], "passed") &&
         all(c("mmrm_version", "sandwich_version", "summarize_sha256") %in% ri$item) && all(nzchar(ri$value)))

cat(sprintf("%d tests, %d failed\n", n_tests, length(test_failures)))
if (length(test_failures)) {
  cat(paste0("  FAILED: ", test_failures), sep = "\n")
  quit(save = "no", status = 1L)
}
