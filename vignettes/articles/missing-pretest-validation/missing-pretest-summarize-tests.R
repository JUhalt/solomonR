# Unit tests of the summary of the issue #142 simulation
# (missing-pretest-summarize.R), on synthetic inputs with known answers. Run
# from the package root:
#
#   Rscript vignettes/articles/missing-pretest-validation/missing-pretest-summarize-tests.R
#
# No input comes from the study's data-generating mechanisms: the results,
# agreement rows, and preflight rows below are constructed by hand (fixed
# numbers, or sin() and cos() of an index), so every expected value is known
# before the code runs. Nothing is drawn at random and the package is not
# loaded. The thresholds come from the protocol ("Missing estimates": 84
# and 320 failures at R = 5,000 for C = 6,716; 85 and 322 for C = 11,032).
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it, and it writes no file. It stops
# with status 1 if any test fails.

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
near <- function(a, b, tol = 1e-12) isTRUE(all(abs(a - b) <= tol))
fails_with <- function(expr, pattern) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  inherits(e, "error") && grepl(pattern, conditionMessage(e), fixed = TRUE)
}

# ---- Helpers ------------------------------------------------------------------------------

p <- c(0.001, 0.01, 0.02, 0.03, 0.2)
expect("holm() rejects as p.adjust(method = \"holm\") does", identical(holm(p, length(p)), p.adjust(p, "holm") < 0.05))
expect("holm() with a larger C rejects less", sum(holm(p, 50)) < sum(holm(p, length(p))))

x <- rbind(sin(1:9), cos(1:9) + 2)
m <- rbind(rep(c(TRUE, FALSE, TRUE), 3), rep(TRUE, 9))
rs <- row_stats(x, m)
expect("row_stats(): counts, means, and SDs of the flagged entries",
       near(rs$n, c(6, 9)) && near(rs$mean, c(mean(x[1, m[1, ]]), mean(x[2, ]))) &&
         near(rs$sd, c(stats::sd(x[1, m[1, ]]), stats::sd(x[2, ]))))
loo <- x
jk <- row_jackknife(loo, m)
brute <- function(v) { n <- length(v); sqrt((n - 1) / n * sum((v - mean(v))^2)) }
expect("row_jackknife() is the jackknife SE of the flagged values",
       near(jk, c(brute(x[1, m[1, ]]), brute(x[2, ]))))

# ---- True values ------------------------------------------------------------------------------

sc1 <- function(...) {
  a <- list(...)
  keep <- Reduce(`&`, Map(function(v, x) !is.na(scenarios[[v]]) & scenarios[[v]] == x, names(a), a))
  scenarios[which(keep)[1], , drop = FALSE]
}
expect("truth: block G, H with S1, ATE 0.3712",
       near(truth_of(sc1(block = "G", effects = "H", post = "S1"), "model", "", contrasts_all[1]), 0.3712))
expect("truth: block G, H without posttest loss, Treatment | pretested 0.3",
       near(truth_of(sc1(block = "G", effects = "H", post = "none"), "model", "", contrasts_all[3]), 0.3))
expect("truth: block T, nonnull, the pretest main effect 0.2333",
       near(truth_of(sc1(block = "T", effects = "nonnull"), "model", "All conditions", contrasts_all[7]), 0.2333))
expect("truth: block T, nonnull, Pretest effect | treated 0.3",
       near(truth_of(sc1(block = "T", effects = "nonnull"), "model", "2", contrasts_all[6]), 0.3))
expect("truth: block B, nonnull, S1, log risk ratio of Pretest x Treatment 0.0749",
       near(truth_of(sc1(block = "B", effects = "nonnull", post = "S1"), "ratio", "", contrasts_all[2]), 0.0749))
expect("truth: block C, nonnull, rate difference of the ATE 0.9121",
       near(truth_of(sc1(block = "C", effects = "nonnull", post = "none"), "difference", "", contrasts_all[1]), 0.9121))
expect("truth: the model scale of blocks B and C has none",
       is.na(truth_of(sc1(block = "B", effects = "nonnull"), "model", "", contrasts_all[1])))
expect("truth: null is 0 everywhere", near(truth_of(sc1(block = "S"), "model", "", contrasts_all[5]), 0))

# ---- One scenario's measures, against a brute-force computation -------------------------------------

s <- sc1(block = "G", n = 50, r = 0.5, share = 0.15, mech = "MCAR", post = "none", effects = "nonnull")
lay <- layouts[[s$scenario]]
R <- 6L
k <- nrow(lay)
idx <- outer(seq_len(k), seq_len(R), function(i, r) i + 10 * r)
est <- 0.3 + 0.1 * sin(idx)
se <- 0.08 + 0.01 * cos(idx)
st <- matrix(status_codes[["ok"]], k, R)
dfrow <- lay$method == "data" & lay$contrast == "df"
est[dfrow, ] <- 194
se[lay$method == "data", ] <- NA
est[lay$method == "data" & lay$contrast == "r_hat", ] <- c(0.5, 0.7, 0.5, 0.7, 0.5, 0.7)
o5 <- which(lay$method == "O5" & lay$contrast == contrasts_all[3])
ref <- which(lay$method == "REF" & lay$contrast == contrasts_all[3])
st[o5, 2] <- status_codes[["error"]]
res <- data.frame(scenario = s$scenario, rep = rep(seq_len(R), each = k), row = rep(seq_len(k), R),
                  status = as.integer(st), estimate = as.numeric(est), std_error = as.numeric(se))
v <- scenario_values(res, 1L, nrow(res), s)
expect("scenario_values(): O5s rows are added", sum(v$lay$method == "O5s") == 7L)
w5 <- which(v$lay$method == "O5s" & v$lay$contrast == contrasts_all[1])
w0 <- which(v$lay$method == "O5" & v$lay$contrast == contrasts_all[1])
ww <- which(v$lay$method == "O5w" & v$lay$contrast == contrasts_all[1])
expect("O5s takes O5w where r-hat exceeds .6 and O5 elsewhere",
       identical(v$estimate[w5, ], ifelse(rep(c(FALSE, TRUE), 3), v$estimate[ww, ], v$estimate[w0, ])))
q <- stats::qt(0.975, 194)
expect("the Wald limits are estimate +/- t(.975, df) SE", near(v$lo[o5, ], est[o5, ] - q * se[o5, ]))
mm <- scenario_measures(s, v)
pf <- mm$perf
get <- function(method, contrast, measure) {
  pf$estimate[pf$method == method & pf$contrast == contrast & pf$measure == measure & pf$center == "A"]
}
use <- setdiff(seq_len(R), 2L)
theta <- 0.5
expect("bias over the replications in which neither O5 nor REF failed",
       near(get("O5", contrasts_all[3], "bias"), mean(est[o5, use]) - theta))
expect("paired bias against REF", near(get("O5", contrasts_all[3], "paired_bias"), mean(est[o5, use] - est[ref, use])))
cov5 <- abs(est[o5, use] - theta) <= q * se[o5, use]
covR <- abs(est[ref, use] - theta) <= q * se[ref, use]
expect("coverage", near(get("O5", contrasts_all[3], "coverage"), mean(cov5)))
expect("paired coverage difference", near(get("O5", contrasts_all[3], "paired_coverage_difference"), mean(cov5 - covR)))
ms <- sqrt(mean(se[o5, use]^2))
expect("model SE", near(get("O5", contrasts_all[3], "model_se"), ms))
loo_ms <- vapply(seq_along(use), function(i) sqrt(mean(se[o5, use[-i]]^2)), 0)
expect("model SE's jackknife MCSE",
       near(pf$mcse[pf$method == "O5" & pf$contrast == contrasts_all[3] & pf$measure == "model_se"], brute(loo_ms)))
rel <- vapply(seq_along(use), function(i) 100 * (sqrt(mean(se[o5, use[-i]]^2)) / stats::sd(est[o5, use[-i]]) - 1), 0)
expect("relative error of the model SE, and its jackknife MCSE",
       near(get("O5", contrasts_all[3], "model_se_relative_error"), 100 * (ms / stats::sd(est[o5, use]) - 1)) &&
         near(pf$mcse[pf$method == "O5" & pf$contrast == contrasts_all[3] & pf$measure == "model_se_relative_error"],
              brute(rel), 1e-9))
expect("failure share counts the failed replication", near(get("O5", contrasts_all[3], "failure_share"), 1 / R))
j1 <- which(v$lay$method == "O1" & v$lay$contrast == contrasts_all[3])
ratio <- stats::var(est[j1, use]) / stats::var(est[o5, use])
expect("relative precision against O1", near(get("O5", contrasts_all[3], "relative_precision_vs_O1"), ratio))
expect("every performance row has an MCSE above 0 or a note",
       all((is.finite(pf$mcse) & pf$mcse > 0) | nzchar(pf$mcse_note)))

# ---- Thresholds of the missing-estimate tiers ----------------------------------------------------

tier <- function(f, R, p0, C) stats::pbinom(f - 1, R, p0, lower.tail = FALSE) < 0.05 / C
expect("O5: documented at 84 of 5,000 and not at 83", tier(84, 5000, 0.01, 6716) && !tier(83, 5000, 0.01, 6716))
expect("O5: failure at 320 of 5,000 and not at 319", tier(320, 5000, 0.05, 6716) && !tier(319, 5000, 0.05, 6716))
expect("O5w and O5s: 85 and 322", tier(85, 5000, 0.01, 11032) && !tier(84, 5000, 0.01, 11032) &&
         tier(322, 5000, 0.05, 11032) && !tier(321, 5000, 0.05, 11032))

# ---- Agreement rows ---------------------------------------------------------------------------------

# The protocol's tolerances ("Agreement checks"), written out again here:
# check 1, 1e-8 for estimates and 1e-6 (relative) for standard errors on
# the identity link, 1e-6 for both in blocks B and C; check 2, 1e-8; check
# 3, 1e-10 gaussian and 1e-6 in blocks B and C; checks 4 and 5, 1e-10;
# check 6, 1e-8; check 7, 1e-6 and the limit of 50.
proto_tol <- function(check, outcome, quantity) {
  n <- substr(check, 1L, 1L)
  if (n == "1") return(if (outcome == "gaussian" && quantity != "std_error") 1e-8 else 1e-6)
  if (n == "3") return(if (outcome == "gaussian") 1e-10 else 1e-6)
  if (n %in% c("4", "5")) return(1e-10)
  if (n %in% c("2", "6")) return(1e-8)
  if (check == "7. separation, refits") 50 else 1e-6
}
arow <- function(scenario, rep, check, quantity, passed, diff = 0) {
  data.frame(scenario = scenario, rep = rep, check = check, method = "O5", scale = "", center = "", comparison = "",
             contrast = "", quantity = quantity, package = 0.5, direct = 0.5, abs_diff = diff,
             tolerance = proto_tol(check, scenarios$outcome[scenario[1]], quantity),
             relative = quantity == "std_error", passed = passed, stringsAsFactors = FALSE)
}
sep_q <- "excess failed resamples (separation half)"
drop_q <- "excess failed resamples (drop half)"
ag <- rbind(arow(431L, 1:30, "7. separation, refits", sep_q, TRUE),
            arow(431L, c(2L, 40L, 300L), "7. separation, refits", drop_q, TRUE),
            arow(1L, 1:25, "1. O5 package = direct", "estimate", TRUE),
            arow(1L, 1:4, "5. arm check", "t", TRUE))
sel <- agreement_select(ag, 500L)
expect("check 7: the first 20 replications of each set in task 1",
       sum(sel$quantity == sep_q) == 20L && identical(sort(sel$rep[sel$quantity == drop_q]), c(2L, 40L, 300L)))
expect("checks 1 and 5: the first 20 and the first 3", sum(sel$check == "1. O5 package = direct") == 20L &&
         sum(sel$check == "5. arm check") == 3L)
pre <- data.frame(check = "a stop", passed = "TRUE", detail = "", stringsAsFactors = FALSE)
at <- agreement_summary(sel, scenarios, pre, study_run = FALSE)
expect("outside the study run: no count of comparisons, and check 7's differences hidden",
       !"comparisons" %in% names(at) && all(is.na(at$max_diff[startsWith(at$check, "7. separation, refits")])))
as <- agreement_summary(sel, scenarios, pre, study_run = TRUE)
expect("in the study run: rows by scenario with the number of comparisons",
       "comparisons" %in% names(as) && any(as$comparisons %in% 20L))
bad <- sel
bad$passed[1] <- FALSE
info_test <- c(purpose = "test", task_size = "500")
expect("a code-testing summary stops on a failed agreement check",
       fails_with(summarize_missing_pretest(NULL, bad, NULL, scenarios, info_test, preflight = pre), "Agreement check failed"))
expect("a summary stops without the preflight", fails_with(summarize_missing_pretest(NULL, sel, NULL, scenarios, info_test),
                                                           "preflight"))
ok_test <- summarize_missing_pretest(NULL, sel, NULL, scenarios, info_test, preflight = pre)
expect("a code-testing summary holds agreement and run-information only",
       identical(sort(names(ok_test)), c("agreement", "run-information")))
expect("a timing gate's summary stops on a failed agreement check",
       fails_with(summarize_missing_pretest(NULL, bad, NULL, scenarios, c(purpose = "gate", task_size = "25"),
                                            preflight = pre), "Agreement check failed"))
ri <- run_information(agreement_failed = TRUE)
expect("run-information.csv says whether the agreement checks passed",
       identical(ok_test$`run-information`$value[ok_test$`run-information`$item == "agreement_checks"], "passed") &&
         grepl("void", ri$value[ri$item == "agreement_checks"], fixed = TRUE))
expect("run-information.csv gives the replications of task 1 that carried checks 3, 4, and 7 (the plan's task size)",
       identical(ok_test$`run-information`$value[ok_test$`run-information`$item == "agreement_task1_replications"], "500") &&
         identical(run_information(task1 = 25L)$value[ri$item == "agreement_task1_replications"], "25"))

# Where the checks were made: rows beyond the replications the protocol
# names for a check are faults, not dropped without a word.
pl <- agreement_placement(ag, 500L, scenarios, study_run = FALSE)
expect("checks 1 and 5 beyond the first 20 and the first 3 are faults of placement; check 7 within task 1 is not",
       identical(sort(pl$check), c("1. O5 package = direct", "5. arm check")) && all(pl$passed %in% FALSE) &&
         all(grepl("scenarios 1$", pl$detail)))
expect("a code-testing summary stops on a check made beyond its replications",
       fails_with(summarize_missing_pretest(NULL, ag, NULL, scenarios, info_test, preflight = pre),
                  "made on replications outside the first 20"))
# Checks 3 and 4 on the first 20 replications, as checks 1, 2, and 6 (the
# maintainer's decision of November 22, 2026), whatever the plan's task
# size; check 7 within the plan's task 1.
c3_late <- transform(arow(1L, 1:22, "3. Treatment | unpretested", "estimate", TRUE), method = "O1", scale = "model",
                     center = "A")
c3_first <- c3_late[c3_late$rep <= 12L, ]
expect("checks 3 and 4 made beyond the first 20 stop a code-testing run; on the first 20 they pass in tasks of 10",
       fails_with(summarize_missing_pretest(NULL, c3_late, NULL, scenarios, c(purpose = "test", task_size = "10"),
                                            preflight = pre), "made on replications outside the first 20") &&
         is.null(agreement_placement(c3_first, 10L, scenarios, study_run = FALSE)))
c7_late <- arow(431L, c(3L, 12L), "7. separation, refits", sep_q, TRUE)
expect("check 7 made beyond the plan's task 1 (tasks of 10) stops a code-testing run",
       fails_with(summarize_missing_pretest(NULL, c7_late, NULL, scenarios, c(purpose = "test", task_size = "10"),
                                            preflight = pre), "outside task 1 (replications 1 to 10)"))

# The tolerances, against the protocol's.
loose <- transform(arow(1L, 1L, "3. Treatment | unpretested", "estimate", TRUE, 2e-14), tolerance = 1e-6,
                   method = "O1", scale = "model", center = "A")
absolute_se <- transform(arow(1L, 1L, "1. O5 package = direct", "std_error", TRUE), relative = FALSE, method = "O5",
                         scale = "model", center = "A")
lt <- agreement_summary(rbind(loose, absolute_se), scenarios, pre, study_run = FALSE)
lt <- lt[!startsWith(lt$check, "preflight"), ]
expect("a check made with a tolerance other than the protocol's, or with an absolute one for a standard error, fails",
       nrow(lt) == 2L && all(lt$passed %in% FALSE) && all(grepl("not the protocol's", lt$detail, fixed = TRUE)))
expect("a code-testing summary stops on check 3's gaussian tolerance loosened to 1e-6",
       fails_with(summarize_missing_pretest(NULL, loose, NULL, scenarios, info_test, preflight = pre),
                  "the tolerance is not the protocol's (1e-10, absolute)"))
expect("protocol_tolerance(): the protocol's numbers for every check",
       identical(protocol_tolerance(agreement_check_names[c("c1", "c1", "c1", "c2", "c3", "c3", "c4", "c5", "c6", "c7e", "c7r")],
                                    c("gaussian", "gaussian", "binary", "gaussian", "gaussian", "count", "binary",
                                      "gaussian", "count", "binary", "binary"),
                                    c("estimate", "std_error", "estimate", "identity (i)", "estimate", "std_error",
                                      "estimate", "t", "estimate", "risk", sep_q)),
                 c(1e-8, 1e-6, 1e-6, 1e-8, 1e-10, 1e-6, 1e-10, 1e-10, 1e-8, 1e-6, 50)) &&
         is.na(protocol_tolerance("8. a check the protocol does not have", "gaussian", "estimate")))

# Rows of different outcomes and tolerances are not pooled (scenario 1 is
# gaussian, 431 binary).
mixed <- rbind(transform(arow(1L, 1L, "3. Treatment | unpretested", "estimate", TRUE, 2e-14), tolerance = 1e-10,
                         method = "O1", scale = "model", center = "A"),
               transform(arow(431L, 1L, "3. Treatment | unpretested", "estimate", TRUE, 1.3e-9), tolerance = 1e-6,
                         method = "O1", scale = "model", center = "A"))
am <- agreement_summary(mixed, scenarios, pre, study_run = FALSE)
am <- am[startsWith(am$check, "3."), ]
expect("agreement.csv keeps outcomes and tolerances apart",
       nrow(am) == 2L && identical(sort(am$outcome), c("binary", "gaussian")) && all(am$max_diff <= am$tolerance))

# Every scenario of the run must produce each group its checks make when
# its fits succeed (agreement_expected()).
full_agreement <- function(sid, rep = 1L) {
  e <- agreement_expected(scenarios[sid, , drop = FALSE])
  tol <- vapply(seq_len(nrow(e)), function(i) proto_tol(e$check[i], scenarios$outcome[sid], e$quantity[i]), 0)
  data.frame(scenario = sid, rep = rep, check = e$check, method = e$method, scale = e$scale, center = e$center,
             comparison = "", contrast = "", quantity = e$quantity, package = 0.5, direct = 0.5, abs_diff = 0,
             tolerance = tol, relative = e$quantity == "std_error", passed = TRUE, stringsAsFactors = FALSE)
}
one_rep <- function(sid, rep = 1L) {
  k1 <- length(layout_keys[[sid]])
  data.frame(scenario = sid, rep = rep, row = seq_len(k1), status = 1L, estimate = 0, std_error = 0)
}
res2 <- rbind(one_rep(1L), one_rep(431L))
full <- rbind(full_agreement(1L), full_agreement(431L))
expect("checks 1 to 6 expected: 19 groups (gaussian, no posttest lost), 33 (binary, S1)",
       nrow(agreement_expected(scenarios[1, , drop = FALSE])) == 19L &&
         nrow(agreement_expected(scenarios[431, , drop = FALSE])) == 33L)
ok_full <- summarize_missing_pretest(res2, full, NULL, scenarios, info_test, preflight = pre)
expect("a run whose scenarios made every expected comparison passes; check 7's empty sets are reported, not failed",
       all(ok_full$agreement$passed[!startsWith(ok_full$agreement$check, "7.")] %in% TRUE) &&
         sum(startsWith(ok_full$agreement$check, "7.") & is.na(ok_full$agreement$passed)) == 3L)
no_o5 <- full[!(full$scenario == 1L & full$check == "1. O5 package = direct"), ]
expect("a scenario in which check 1 was never made stops a code-testing run",
       fails_with(summarize_missing_pretest(res2, no_o5, NULL, scenarios, info_test, preflight = pre),
                  "expected in every scenario"))
ms <- agreement_summary(no_o5, scenarios, pre, study_run = TRUE, run_scenarios = c(1L, 431L))
expect("in the study run, the scenario's missing group is a failed row with 0 comparisons",
       any(ms$check == "1. O5 package = direct" & ms$scenario %in% 1L & ms$passed %in% FALSE & ms$comparisons %in% 0L))

# Check 4 on every one of the first 20 replications: a run of 3
# replications of scenario 1 in tasks of 2 must have check 4 on
# replications 1, 2, and 3, beyond its task 1.
res3 <- rbind(one_rep(1L, 1L), one_rep(1L, 2L), one_rep(1L, 3L))
info_t2 <- c(purpose = "test", task_size = "2")
f1 <- full_agreement(1L, 1L)
c4_rep2 <- transform(f1[f1$check == "4. no missing pretest", ], rep = 2L)
c4_rep3 <- transform(c4_rep2, rep = 3L)
ok_t2 <- summarize_missing_pretest(res3, rbind(f1, c4_rep2, c4_rep3), NULL, scenarios, info_t2, preflight = pre)
expect("check 4 on every one of the first 20 replications (here all 3, in two tasks) passes",
       all(ok_t2$agreement$passed[!startsWith(ok_t2$agreement$check, "7.")] %in% TRUE))
expect("check 4 missing from one of the first 20 replications stops a code-testing run, also beyond task 1",
       fails_with(summarize_missing_pretest(res3, rbind(f1, c4_rep2), NULL, scenarios, info_t2, preflight = pre),
                  "not made on every one of the first 20 replications"))
ps <- agreement_placement(f1, 2L, scenarios, study_run = TRUE, run_scenarios = 1L, run_reps = 3L)
expect("in the study run, a fault of placement is a failed row of its scenario",
       nrow(ps) == 1L && ps$scenario == 1L && ps$check == "4. no missing pretest" && ps$passed %in% FALSE &&
         ps$comparisons %in% 0L)

# Each row's verdict computed again from its two values and the protocol's
# tolerance (agreement_verdicts()): a comparison that the script passed
# though it is outside the protocol's tolerance fails, as when a check is
# loosened where it is made and the protocol's tolerance stays in the row.
vrow <- function(scenario, check, quantity, package, direct, passed, tolerance = proto_tol(check, scenarios$outcome[scenario], quantity)) {
  data.frame(scenario = scenario, rep = 1L, check = check, method = "O5", scale = "model", center = "A", comparison = "",
             contrast = "", quantity = quantity, package = package, direct = direct,
             abs_diff = abs(package - direct) / if (quantity == "std_error") abs(direct) else 1, tolerance = tolerance,
             relative = quantity == "std_error", passed = passed, stringsAsFactors = FALSE)
}
c3 <- "3. Treatment | unpretested"
c7r <- "7. separation, refits"
vr <- rbind(vrow(1L, c3, "estimate", 0.5 + 5e-10, 0.5, TRUE),                 # 5e-10 beyond 1e-10, passed by the script
            vrow(1L, c3, "estimate", 0.5 + 5e-11, 0.5, TRUE),                 # within
            vrow(1L, "1. O5 package = direct", "std_error", 0.2 * (1 + 5e-7), 0.2, TRUE),  # relative 5e-7, within 1e-6
            vrow(1L, "1. O5 package = direct", "std_error", 0.2 * (1 + 2e-6), 0.2, TRUE),  # relative 2e-6, beyond
            vrow(1L, "6. center B", "estimate", 0.3 + 1e-7, 0.3, TRUE),       # check 6 loosened to 1e-6 where made
            vrow(1L, "6. center B", "estimate", 0.3, 0.3, NA),                # not compared though both are finite
            vrow(1L, "6. center B", "estimate", Inf, 0.3, NA),                # not compared: an estimate not finite
            vrow(1L, "1. O5 package = direct", "std_error", NA, NA, TRUE),    # both NA (the HC3 rule): agree
            vrow(431L, c7r, sep_q, 160, 100, TRUE),                           # O5 60 more failed resamples than REF
            vrow(431L, c7r, sep_q, 149, 100, TRUE),                           # 49 more: passes
            vrow(431L, c7r, drop_q, 150, 100, TRUE),                          # 50 more: fails
            vrow(431L, c7r, drop_q, 100, 160, TRUE),                          # REF 60 more than O5: passes (one-sided)
            vrow(431L, c7r, drop_q, NA, NA, FALSE))                           # a bootstrap failed: fails
vv <- agreement_verdicts(vr, scenarios)
expect("agreement_verdicts(): each row's verdict from its values and the protocol's tolerance and form",
       identical(vv$passed, c(FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, NA, TRUE, FALSE, TRUE, FALSE, TRUE, FALSE)) &&
         identical(vv$beyond, c(TRUE, FALSE, FALSE, TRUE, TRUE, FALSE, FALSE, FALSE, TRUE, FALSE, TRUE, FALSE, FALSE)) &&
         identical(vv$skipped, c(FALSE, FALSE, FALSE, FALSE, FALSE, TRUE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE, FALSE)))
expect("a code-testing summary stops on check 6 passed by the script at a difference of 1e-7 (tolerance 1e-8)",
       fails_with(summarize_missing_pretest(NULL, vr[5, ], NULL, scenarios, info_test, preflight = pre),
                  "the script passed a comparison that fails with the protocol's tolerance"))
expect("a code-testing summary stops on check 7's refits passed by the script with 60 more failed resamples",
       fails_with(summarize_missing_pretest(NULL, vr[9, ], NULL, scenarios, info_test, preflight = pre),
                  "the script passed a comparison that fails with the protocol's tolerance"))
expect("a code-testing summary stops on a comparison the script did not make though both values are finite",
       fails_with(summarize_missing_pretest(NULL, vr[6, ], NULL, scenarios, info_test, preflight = pre),
                  "a comparison was not made although both values are finite"))
# The largest difference of a group against the protocol's tolerance, in
# agreement_summary() itself; check 7's refits, one-sided, are left to the
# row verdicts (REF may fail more resamples than O5 by any number).
over <- agreement_summary(rbind(vr[1, ], vr[12, ]), scenarios, pre, study_run = TRUE)
expect("a group whose largest difference exceeds the protocol's tolerance fails; check 7's refits by REF's excess do not",
       any(over$check == c3 & over$passed %in% FALSE & grepl("largest difference exceeds", over$detail, fixed = TRUE)) &&
         any(over$check == c7r & over$passed %in% TRUE & over$max_diff %in% 60))

# Check 5 where participants were kept (agreement_check5_kept()): in each
# of the first 3 replications in which a participant was kept, the package
# reports item 7d, so check 5 must be compared there.
lay1 <- layouts[[1L]]
kept1 <- which(lay1$method == "data" & lay1$contrast == "kept")
res_k <- res3
res_k$estimate[nrow(lay1) + kept1[1]] <- 1    # replication 2: one participant kept in the control arm
c5 <- f1[f1$check == "5. arm check", ]
c5_na <- transform(c5, package = NA_real_, abs_diff = NA_real_, passed = NA)
ag_k <- function(c5_rep2) rbind(f1, c4_rep2, c4_rep3, transform(c5, rep = 2L, package = c5_rep2$package,
                                                                  abs_diff = c5_rep2$abs_diff, passed = c5_rep2$passed),
                                transform(c5_na, rep = 3L))
expect("check 5 compared where a participant was kept, and not compared where none was, passes",
       is.data.frame(summarize_missing_pretest(res_k, ag_k(c5), NULL, scenarios, info_t2, preflight = pre)$agreement))
expect("check 5 not compared in a replication in which a participant was kept stops a code-testing run",
       fails_with(summarize_missing_pretest(res_k, ag_k(c5_na), NULL, scenarios, info_t2, preflight = pre),
                  "not compared in a replication of the first 3 in which participants were kept"))
expect("check 5 missing from a replication in which a participant was kept stops a code-testing run",
       fails_with(summarize_missing_pretest(res_k, rbind(f1, c4_rep2, c4_rep3), NULL, scenarios, info_t2, preflight = pre),
                  "not compared in a replication of the first 3 in which participants were kept"))
k5 <- agreement_check5_kept(ag_k(c5_na), res_k, check_results(res_k, scenarios), scenarios, study_run = TRUE)
expect("in the study run, check 5 not compared where a participant was kept is a failed row of its scenario",
       nrow(k5) == 1L && k5$scenario == 1L && k5$passed %in% FALSE && k5$comparisons %in% 0L &&
         is.null(agreement_check5_kept(ag_k(c5_na), res3, check_results(res3, scenarios), scenarios, study_run = TRUE)))

# check_results() reads the rows in blocks: whatever their length, it must
# give what rle() gives on the whole column, and stop as on whole columns.
# Scenarios 1 to 3 with 3, 1, and 2 replications.
rows_of <- vapply(layout_keys[1:3], length, 0L)
res_c <- do.call(rbind, lapply(1:3, function(s) {
  data.frame(scenario = s, rep = rep(seq_len(c(3L, 1L, 2L)[[s]]), each = rows_of[[s]]), row = seq_len(rows_of[[s]]),
             status = status_codes[["ok"]])
}))
whole <- rle(res_c$scenario)
whole$reps <- c(3L, 1L, 2L)
blocks <- c(1, 7, rows_of[[1L]], 3 * rows_of[[1L]], 3 * rows_of[[1L]] + 1, nrow(res_c) - 1, nrow(res_c), 1e5)
expect("check_results(): rle() of the scenarios and their replications, whatever the length of its blocks",
       all(vapply(blocks, function(b) identical(check_results(res_c, scenarios, b), whole), TRUE)))
bad_at <- function(i, column, value) { x <- res_c; x[[column]][i] <- value; x }
at <- 3L * rows_of[[1L]] + 2L    # scenario 2, replication 1
expect("check_results() names the first row with an unknown status, in any block",
       all(vapply(blocks, function(b) fails_with(check_results(bad_at(c(at, nrow(res_c)), "status", 99L), scenarios, b),
                                                 "Status 99 in scenario 2, replication 1 is not one"), TRUE)) &&
         fails_with(check_results(bad_at(at, "status", NA), scenarios, 7), "Status NA in scenario 2, replication 1"))
expect("check_results() stops on scenarios out of order and on one in two places",
       all(vapply(blocks, function(b) {
         fails_with(check_results(res_c[c(which(res_c$scenario == 2L), which(res_c$scenario != 2L)), ], scenarios, b),
                    "not in the order of scenario") &&
           fails_with(check_results(rbind(res_c, res_c[seq_len(rows_of[[1L]]), ]), scenarios, b), "not in the order of scenario")
       }, TRUE)))
expect("check_results() stops on a replication that does not fill its layout",
       all(vapply(blocks, function(b) fails_with(check_results(res_c[-5L, ], scenarios, b), "do not fill whole replications"),
                  TRUE)))

# failures.csv: the warnings of the agreement checks' own calls apart from
# those of the methods.
fw <- data.frame(scenario = 1L, rep = c(1L, 2L, 2L), type = "warning",
                 class = c("some_other_warning", agreement_warning_class, agreement_warning_class),
                 message = c("from a method", "agreement check 4: simpleWarning: from the refit",
                             "agreement check 4: simpleWarning: again"), count = c(1L, 2L, 1L), stringsAsFactors = FALSE)
ft <- failures_table(NULL, NULL, fw)
expect("failures.csv: the agreement checks' warnings by check and class, apart from the methods'",
       nrow(ft) == 2L && identical(ft$failed[ft$comparison == "agreement check 4: simpleWarning"], 3L) &&
         identical(ft$contrast[ft$comparison == "agreement check 4: simpleWarning"],
                   "warnings of the agreement checks' own calls, not of the methods") &&
         identical(ft$contrast[ft$comparison == "some_other_warning"], "warnings recorded by the harness"))

# The judged rows of the 472 layouts (protocol, "Which contrasts are
# judged" and "Multiplicity"): R1 holds 3,216 tests for O5 (360 x 6 in
# block G, 48 x 10 in block T, 48 x 12 in blocks B and C) and 2,640 for O3,
# O5w, and O5s (blocks G and T). O5s's rows are O5's at center A, as
# scenario_values() adds them.
judged_count <- vapply(c("O5", "O3", "O5w", "O5s"), function(m) {
  sum(vapply(seq_len(nrow(scenarios)), function(i) {
    s <- scenarios[i, , drop = FALSE]
    lay <- layouts[[i]]
    if (s$outcome == "gaussian") lay <- rbind(lay, transform(lay[lay$method == "O5" & lay$center == "A", ], method = "O5s"))
    sum(judged(s, lay) & lay$method == m)
  }, 0))
}, 0)
expect("judged(): the protocol's R1 counts, 3,216 (O5) and 2,640 (O3, O5w, O5s)",
       identical(unname(judged_count), c(3216, 2640, 2640, 2640)))

# ---- Block T's true values, patterns, and expected counts ------------------------------------------

tT <- sc1(block = "T", effects = "nonnull")
keysT <- contrast_keys(3L)
gotT <- vapply(seq_len(nrow(keysT)), function(i) truth_of(tT, "model", keysT$comparison[i], keysT$contrast[i]), 0)
wantT <- c(0.4, 0.4, 0.2, 0.2, 0.5, 0.5, 0.3, 0.3, 0.1, 0.3, 0.3, 0.2333)
expect("truth: block T, nonnull, every contrast of both treatments", near(gotT, wantT))

pt <- data.frame(test = "R2 documented tier", compared = TRUE, scenario = c(1L, 2L, 181L, 182L), block = "G",
                 method = "O5", inference = "fit", scale = "model", comparison = "", contrast = contrasts_all[3],
                 p = c(0.01, 0.5, 0.04, 0.9), stringsAsFactors = FALSE)
pr <- pattern_rows(pt, scenarios)
pall <- pr[pr$set == "all cells", ]
p50 <- pr[pr$set == "n = 50", ]
expect("patterns: the share of tests with p < .05, overall and by factor level, against .05",
       nrow(pall) == 1L && near(pall$statistic, 0.5) && pall$cells == 4L && near(pall$threshold, 0.05) &&
         nrow(p50) == 1L && near(p50$statistic, 0.5) && p50$cells == 2L)
pr1 <- pattern_rows(transform(pt, test = "R1 paired bias", compared = FALSE), scenarios)
expect("patterns: R1's counts are not compared with 5%, and every row gives its level (as check-results.R requires)",
       all(grepl("not compared with 5%", pr1$verdict, fixed = TRUE)) && all(near(c(pr$threshold, pr1$threshold), 0.05)))

expect("expected exactly-one-kept count: G, n 50, share .15, P1, S1 is .012 R",
       near(expected_one_kept(sc1(block = "G", n = 50, share = 0.15, mech = "P1", post = "S1"), 5000)$expected, 60))
expect("expected exactly-one-kept count: none given at share .33",
       is.na(expected_one_kept(sc1(block = "G", n = 50, share = 0.33), 5000)$expected))
expect("expected shared outcome: block B, n 50, null, .29 R (share .15, P1, S1) and 3e-5 R (share .33, MCAR, none)",
       near(expected_shared(sc1(block = "B", n = 50, share = 0.15, mech = "P1", post = "S1", effects = "null"), 100)$expected,
            29) &&
         near(expected_shared(sc1(block = "B", n = 50, share = 0.33, mech = "MCAR", post = "none", effects = "null"),
                              1e5)$expected, 3, 1e-9))

# ---- Result -----------------------------------------------------------------------------------------

if (length(test_failures)) {
  cat("FAILED ", length(test_failures), " of ", n_tests, " tests:\n", paste0("  ", test_failures, "\n"), sep = "")
  quit(save = "no", status = 1L)
}
cat("All", n_tests, "tests of missing-pretest-summarize.R passed.\n")
