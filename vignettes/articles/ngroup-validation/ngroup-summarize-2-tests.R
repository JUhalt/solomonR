# Unit tests of the summary of the second issue #45 simulation
# (ngroup-summarize-2.R), on synthetic inputs with known answers. Run from
# the package root:
#
#   Rscript vignettes/articles/ngroup-validation/ngroup-summarize-2-tests.R
#
# No input comes from the study's data-generating mechanism: the results,
# agreement rows, and preflight rows are made up, by hand or by the pattern
# of tools/sim/merge-test/ngroup.R with numbers computed from their index, so
# every expected value is known before the code runs. Nothing is drawn at
# random, and the package is not loaded. The thresholds, counts, and
# operating characteristics are those that amendment 2 on issue #45 posts
# ("Replications", "Decision rules"). The tests of whole summaries plant a
# failure, or a few that belong together, in a made-up study run in which no
# rule fails, and look for the verdict that amendment 2 gives it, and for no
# other. The tables of the verdicts are also compared whole, with counts
# planted on both sides of the limits at R = 5,000, and every measure of
# seven scenarios is computed a second time, from its definition.
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it, and it writes no file. It stops with
# status 1 if any test fails.

# The study script's definitions, without its final sim_main() call, and the
# made-up rows of a study run.
local({
  for (e in parse(file.path("vignettes", "articles", "ngroup-validation", "ngroup-simulation-2.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("sim_main"))) next
    eval(e, globalenv())
  }
})
source(file.path("tools", "sim", "merge-test", "ngroup.R"))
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
R5 <- 5000

# ---- Every number of amendment 2's rules -------------------------------------------------------------

expect("C is 8,284 and the level of each check .05/C = 6.0 x 10^-6",
       identical(family_C, 8284L) && identical(sum(family_counts), family_C) && near(alpha_family, 6.0e-6, 5e-8))
expect("rule 1 fails at 321 or more rejections in 5,000 (.0642)",
       smallest_above(R5, 0.05, alpha_family) == 321 && p_above(321, R5, 0.05) < alpha_family && p_above(320, R5, 0.05) >= alpha_family &&
         near(321 / R5, 0.0642))
expect("a rate is material at 460 or more rejections (.0920)",
       smallest_above(R5, 0.075, alpha_family) == 460 && p_above(460, R5, 0.075) < alpha_family && p_above(459, R5, 0.075) >= alpha_family &&
         near(460 / R5, 0.0920))
expect("rule 2 fails at 4,679 or fewer coverages (.9358)",
       largest_below(R5, 0.95, alpha_family) == 4679 && p_below(4679, R5, 0.95) < alpha_family && p_below(4680, R5, 0.95) >= alpha_family &&
         near(4679 / R5, 0.9358))
expect("an interval fails materially at 4,540 or fewer (.9080)",
       largest_below(R5, 0.925, alpha_family) == 4540 && p_below(4540, R5, 0.925) < alpha_family && p_below(4541, R5, 0.925) >= alpha_family &&
         near(4540 / R5, 0.9080))
expect("rule 3 fails at |z| > 4.5251, posted as 4.53", near(z_limit(alpha_family), 4.5251, 5e-5) && round(z_limit(alpha_family), 2) == 4.53)
expect("marked conservatism: 79 or fewer rejections, or 4,921 or more coverages",
       largest_below(R5, 0.025, alpha_family) == 79 && smallest_above(R5, 0.975, alpha_family) == 4921)
expect("levels A to C are flagged at 314 or more rejections (.0628), or 4,686 or fewer coverages (.9372)",
       identical(supplementary_C, 1224L) && smallest_above(R5, 0.05, alpha_supplementary) == 314 &&
         largest_below(R5, 0.95, alpha_supplementary) == 4686 && near(c(314, 4686) / R5, c(0.0628, 0.9372)))
expect("the first protocol's threshold is 316 rejections, and 304 is that of 128 rates",
       smallest_above(R5, 0.05, first_protocol_level) == 316 && smallest_above(R5, 0.05, 0.05 / 128) == 304)
expect("the limits: .05 and .95, Bradley's .075 and its counterpart .925, and .025 and .975",
       identical(rates_error, c(nominal = 0.05, material = 0.075, conservative = 0.025)) &&
         identical(rates_coverage, c(nominal = 0.95, material = 0.925, conservative = 0.975)))
fail_1 <- function(rate) p_above(321, R5, rate)
expect("the posted table: a rate fails rule 1 with probability 5e-6, .0003, .003, .02, .11, .60",
       near(signif(fail_1(0.05), 1), 5e-6, 1e-12) && near(round(fail_1(0.053), 4), 0.0003) && near(round(fail_1(0.055), 3), 0.003) &&
         near(round(fail_1(c(0.0575, 0.06, 0.065)), 2), c(0.02, 0.11, 0.60)))
one_of <- function(rate, m) 1 - (1 - fail_1(rate))^m
expect("the posted table: at least one of 16 to 24 rates fails, .0001, .005 to .008, .045 to .067, .32 to .44, .85 to .94, 1.00",
       near(round(one_of(0.05, 24), 4), 1e-4) && near(round(one_of(0.053, c(16, 24)), 3), c(0.005, 0.008)) &&
         near(round(one_of(0.055, c(16, 24)), 3), c(0.045, 0.067)) && near(round(one_of(0.0575, c(16, 24)), 2), c(0.32, 0.44)) &&
         near(round(one_of(0.06, c(16, 24)), 2), c(0.85, 0.94)) && near(round(one_of(0.065, 24), 2), 1))
expect("material with probability .97, .32, and .001 at .10, .09, and .08, and below 6.0 x 10^-6 at .075",
       near(round(p_above(460, R5, c(0.10, 0.09)), 2), c(0.97, 0.32)) && near(round(p_above(460, R5, 0.08), 3), 0.001) &&
         p_above(460, R5, 0.075) < 6.0e-6)
expect("coverage of .940 and .935 fails with probability .11 and .60", near(round(p_below(4679, R5, c(0.94, 0.935)), 2), c(0.11, 0.60)))
expect("for one rate, the probability of failing falls from .046 to .024, and from .18 to .11",
       near(round(p_above(316, R5, 0.0575), 3), 0.046) && near(round(fail_1(0.0575), 3), 0.024) && near(round(p_above(316, R5, 0.06), 2), 0.18))
expect("a calibrated analysis fails any of the C checks with probability at most .046",
       round(2492 * p_above(321, R5, 0.05) + 2896 * p_below(4679, R5, 0.95) + 2896 * alpha_family, 3) <= 0.046)

# ---- What the rules check, recounted from the scenario table -----------------------------------------------

index <- judged_rates()
main <- scenarios[scenarios$level == "main", ]
family <- index[index$role == "family", ]
bm <- index[index$role == "BM verdict", ]
expect("rule 1 checks 2,492 rates: 448 of AHT-I, 448 of AHT-G, 1,428 Holm families, and 168 of the pretest effects",
       sum(family$rule == 1L) == 2492L && sum(family$test == "AHT-I") == 448L && sum(family$test == "AHT-G") == 448L &&
         sum(family$measure %in% c("fwer_holm_control", "fwer_holm_pairwise")) == 1428L && sum(family$measure == "fwer_holm_pretest") == 168L)
pretest <- family$contrast %in% contrasts_pretest
expect("rule 2 checks 1,904 treatment contrasts and 992 pretest effects, and rule 3 the same 2,896",
       sum(family$rule == 2L & !pretest) == 1904L && sum(family$rule == 2L & pretest) == 992L &&
         identical(sort(do.call(paste, family[family$rule == 2L, c("scenario", "method", "contrast", "comparison")])),
                   sort(do.call(paste, family[family$rule == 3L, c("scenario", "method", "contrast", "comparison")]))))
expect("the BM contrasts have 1,596 families and 2,896 intervals", sum(bm$rule == 1L) == 1596L && sum(bm$rule == 2L) == 2896L && !any(bm$rule == 3L))
expect("no rate is listed twice", !anyDuplicated(key_of(index)))
# The same numbers by arithmetic: 28 cells of size, correlation, and spread
# (16 with two treatments and 12 with three).
cells <- c(16, 12)
expect("the recount by arithmetic",
       near(sum(cells) * c(16, 16, 51, 6), c(448, 448, 1428, 168)) && sum(4 * cells * 7 * 2:3) == 1904 && sum(4 * cells * 2 * (2:3 + 2)) == 992)
per <- function(effects, what) unique(as.integer(table(factor(family$scenario[what], main$scenario[main$effects == effects]))))
omni <- family$measure == "type1_omnibus" & family$test == "AHT-I"
holm <- family$measure %in% c("fwer_holm_control", "fwer_holm_pairwise")
expect("omnibus rates in a scenario: 7 in S0 and S1, 2 in S2 (the interaction alone), and none in S3",
       identical(vapply(names(effects_list), per, 0L, what = omni), c(S0 = 7L, S1 = 7L, S2 = 2L, S3 = 0L)) &&
         all(family$contrast[omni & family$scenario %in% main$scenario[main$effects == "S2"]] == "Pretest x Condition"))
expect("Holm families in a scenario: 14 in S0, S1, and S3, and 9 in S2",
       identical(vapply(names(effects_list), per, 0L, what = holm), c(S0 = 14L, S1 = 14L, S2 = 9L, S3 = 14L)))
expect("the pretest effects' family counts in S0, S2, and S3",
       identical(vapply(names(effects_list), per, 0L, what = family$measure == "fwer_holm_pretest"), c(S0 = 2L, S1 = 0L, S2 = 2L, S3 = 2L)))
expect("what uses only the unpretested groups is counted in M1 alone",
       !any(index$method == "M2" & index$contrast %in% c("Treatment | unpretested", "Condition | unpretested")) &&
         any(index$method == "M1" & index$contrast == "Treatment | unpretested") && any(index$method == "M1" & index$contrast == "Condition | unpretested"))
expect("only the comparisons with the control are judged for coverage and bias", !any(grepl("T[0-9] vs T[0-9]", index$comparison)))
expect("only the main grid is judged", all(index$scenario <= 112L))
extra <- supplementary_rates("AHT-I")
ours <- extra[extra$shipped, ]
expect("the shipped analysis has 1,224 rates in levels A to C: 168, 336, 48, 448, and 224",
       identical(c(sum(ours$measure == "type1_omnibus"), sum(ours$measure %in% c("fwer_holm_control", "fwer_holm_pairwise")),
                   sum(ours$measure == "fwer_holm_pretest"), sum(ours$rule == 2L & !ours$contrast %in% contrasts_pretest),
                   sum(ours$rule == 2L & ours$contrast %in% contrasts_pretest)), c(168L, 336L, 48L, 448L, 224L)))
expect("the same number if AHT-G ships, and the other tests and the BM contrasts are listed beside it",
       sum(supplementary_rates("AHT-G")$shipped) == 1224L && all(c("current", "AHT-G", "WJ", "BM") %in% extra$test[!extra$shipped]) &&
         !any(extra$test == "WJ" & extra$method == "M1") && !any(extra$rule == 3L))
expect("the mark of the shipped analysis follows the test that ships", all(vapply(c("AHT-I", "AHT-G"), function(ships) {
  y <- supplementary_rates(ships)
  identical(y$shipped, y$test == ships | y$test == "HC3") && sum(y$test == ships) == 168L
}, TRUE)))
kept <- scenarios
scenarios$effects[1] <- "S3"
expect("the summary stops if the recount is not 8,284", fails_with(judged_rates(scenarios[-112, ]), "not amendment 2's 8,284"))
scenarios <- kept
expect("and if a part of it is not that of amendment 2, with the same total", {
  stops <- function(name, value) {
    kept <- get(name)
    on.exit(assign(name, kept, globalenv()))
    assign(name, value, globalenv())
    fails_with(judged_rates(), "not amendment 2's 8,284")
  }
  stops("family_counts", c(2491L, 2897L, 2896L)) && stops("bm_counts", c(1595L, 2897L)) && nrow(judged_rates()) == 8284L + 4492L
})
expect("and if the supplementary recount is not 1,224", fails_with(supplementary_rates("AHT-I", scenarios[-136, ]), "not amendment 2's 1,224"))

# ---- The verdict of one rate ------------------------------------------------------------------------------------

rate <- function(rule, count, measure = c("type1_omnibus", "coverage", "bias")[rule], estimate = count / R5, mcse = 0.003, test = "AHT-I", level = alpha_family) {
  one <- data.frame(scenario = 1L, rule = as.integer(rule), method = "M1", test = test, measure = measure, contrast = "x", comparison = "",
                    stringsAsFactors = FALSE)
  judge_rates(one, data.frame(one[rate_key], estimate = estimate, mcse = mcse, count = count, n_success = R5), level)
}
verdicts <- function(rule, counts, ...) vapply(counts, function(x) rate(rule, x, ...)$verdict, "")
expect("rule 1: 320 rejections pass, 321 and 459 fail, 460 fail materially",
       identical(verdicts(1, c(0, 250, 320, 321, 459, 460, 5000)), c("passes", "passes", "passes", "fails", "fails", "fails materially", "fails materially")))
expect("rule 2: 4,680 coverages pass, 4,679 and 4,541 fail, 4,540 fail materially",
       identical(verdicts(2, c(5000, 4680, 4679, 4541, 4540)), c("passes", "passes", "fails", "fails", "fails materially")))
z_of <- function(z) rate(3, NA_real_, estimate = z * 0.044, mcse = 0.044)
expect("rule 3 fails by p < .05/C, not by the rounded 4.53: |z| = 4.525 passes, 4.526 and -4.526 fail, and none is material",
       identical(c(z_of(4.525)$verdict, z_of(4.526)$verdict, z_of(-4.526)$verdict, z_of(9)$verdict), c("passes", "fails", "fails", "fails")))
expect("z is the bias over its standard error, with its sign", near(c(z_of(4.526)$z, z_of(-4.526)$z), c(4.526, -4.526)) && is.na(rate(1, 250)$z))
expect("the thresholds are reported", identical(unname(unlist(rate(1, 250)[c("threshold", "threshold_material")])), c(321, 460)) &&
         identical(unname(unlist(rate(2, 4750)[c("threshold", "threshold_material")])), c(4679, 4540)) && near(z_of(0)$threshold, 4.5251, 5e-5))
expect("a rate that is not among the measures counts as failed, and is taken as material", {
  x <- judge_rates(data.frame(scenario = 1L, rule = 1:3, method = "M1", test = "AHT-I", measure = "missing", contrast = "x", comparison = ""),
                   data.frame(scenario = 1L, method = "M1", test = "AHT-I", measure = "other", contrast = "x", comparison = "", estimate = 0, mcse = 1,
                              count = 0, n_success = R5), alpha_family)
  all(x$verdict == "fails: not computed") && all(x$fails) && all(x$material) && !any(x$conservative) && all(x$first_protocol == "")
})
expect("every rate with 316 or more rejections is marked, those of 316 to 320 as failing the first protocol only",
       identical(vapply(c(315, 316, 320, 321, 460), function(x) rate(1, x)$first_protocol, ""),
                 c("", rep("fails the first protocol's threshold only", 2), rep("fails the first protocol's threshold and this one's", 2))) &&
         rate(1, 318, measure = "fwer_holm_control", test = "HC3")$first_protocol == "fails the first protocol's threshold only" &&
         rate(2, 4000)$first_protocol == "")
expect("marked conservatism: 79 rejections and not 80, 4,921 coverages and not 4,920, and never a Holm family",
       identical(c(rate(1, 79)$conservative, rate(1, 80)$conservative, rate(2, 4921)$conservative, rate(2, 4920)$conservative,
                   rate(1, 10, measure = "fwer_holm_control", test = "HC3")$conservative), c(TRUE, FALSE, TRUE, FALSE, FALSE)) &&
         rate(1, 0)$verdict == "passes")
expect("levels A to C: 313 rejections and 4,687 coverages are not flagged, 314 and 4,686 are",
       identical(c(rate(1, 313, level = alpha_supplementary)$fails, rate(1, 314, level = alpha_supplementary)$fails,
                   rate(2, 4687, level = alpha_supplementary)$fails, rate(2, 4686, level = alpha_supplementary)$fails), c(FALSE, TRUE, FALSE, TRUE)))

one_of_A <- function(rule, count) {
  one <- data.frame(scenario = 113L, rule = rule, method = "M1", test = "AHT-I", measure = c("type1_omnibus", "coverage")[rule], contrast = "x",
                    comparison = "", shipped = TRUE, stringsAsFactors = FALSE)
  flag_supplementary(one, data.frame(one[rate_key], estimate = count / R5, mcse = 0.003, count = count, n_success = R5))$flagged
}
expect("every one of them is flagged, not only one that would be material in the main grid",
       identical(vapply(c(313, 314, 459, 460, 5000), one_of_A, TRUE, rule = 1L), c(FALSE, TRUE, TRUE, TRUE, TRUE)) &&
         identical(vapply(c(4687, 4686, 4541, 4540, 0), one_of_A, TRUE, rule = 2L), c(FALSE, TRUE, TRUE, TRUE, TRUE)))

# ---- The choice of the test, the warning, and the consequences ------------------------------------------------

made <- function(...) {
  x <- data.frame(..., stringsAsFactors = FALSE)
  base <- data.frame(rule = 1L, role = "family", measure = "type1_omnibus", test = c("AHT-I", "AHT-G"), k = 3L, n = "10", estimate = 0.05,
                     fails = FALSE, material = FALSE, stringsAsFactors = FALSE)
  if (nrow(x)) for (i in seq_len(nrow(x))) {
    y <- base[1, ]
    y[names(x)] <- x[i, ]
    base <- rbind(base, y)
  }
  base
}
ships <- function(...) { x <- choose_test(made(...)); x$test[x$ships] }
expect("AHT-I ships without a material failure, also with a failure that is not material",
       ships() == "AHT-I" && ships(test = "AHT-I", fails = TRUE) == "AHT-I" && ships(test = "AHT-G", fails = TRUE, material = TRUE) == "AHT-I")
expect("AHT-G ships only if AHT-I fails materially and AHT-G does not", ships(test = "AHT-I", fails = TRUE, material = TRUE) == "AHT-G")
expect("if both fail materially, AHT-I ships", ships(test = c("AHT-I", "AHT-G"), fails = TRUE, material = TRUE) == "AHT-I" &&
         grepl("an amendment", choose_test(made(test = c("AHT-I", "AHT-G"), fails = TRUE, material = TRUE))$reason[1]))
expect("also if AHT-I has more of them than AHT-G",
       ships(test = c("AHT-I", "AHT-I", "AHT-I", "AHT-G"), fails = TRUE, material = TRUE) == "AHT-I")
expect("a material failure of a Holm family does not enter the choice",
       ships(test = "HC3", measure = "fwer_holm_control", fails = TRUE, material = TRUE) == "AHT-I")
warn <- function(k, n, test = "AHT-I") warning_rule(data.frame(k = as.integer(k), n = n, test = rep_len(test, length(k)), stringsAsFactors = FALSE))
star <- function(x) c(x$k_star, x$n_star)
expect("no warning without a material failure", all(is.na(star(warn(integer(), character())))) && grepl("^no warning", warn(integer(), character())$verdict))
expect("k* is the smallest number of treatments with a material failure, and n* the smallest size without one at and above it",
       identical(star(warn(3, "10")), c(3L, 25L)) && identical(star(warn(c(3, 2), c("10", "10"))), c(2L, 25L)) &&
         identical(star(warn(c(3, 3), c("10", "25"))), c(3L, 50L)) && identical(star(warn(3, "25")), c(3L, 50L)))
expect("n* stays provisional until sizes 15 and 20 are added", grepl("provisional until an amendment has added groups of 15 and 20", warn(3, "10")$verdict))
expect("a material failure confined to the sizes of Mai et al. adds no warning", all(is.na(star(warn(2, "mai")))) && grepl("unequal group sizes", warn(2, "mai")$verdict))
expect("a material failure with 50 per group alone adds no warning", all(is.na(star(warn(3, "50")))) && grepl("cause is investigated", warn(3, "50")$verdict))
expect("failures at the sizes of Mai et al. and with 50 per group, and nowhere else, add no warning, and the verdict names both limits",
       identical(warn(c(2, 3), c("mai", "50")), list(k_star = NA_integer_, n_star = NA_integer_, verdict = paste0(
         "no warning: the material failures are at the sizes of Mai et al. (2020), a stated limit that names unequal group sizes, ",
         "and with 50 per group, a stated limit whose cause is investigated"))))
expect("for a contrast that fails with 50 per group, and for no other failure, the verdict says that an amendment considers the BM contrasts", {
  says <- function(...) grepl("; for the contrasts, an amendment considers the BM contrasts$", warn(...)$verdict)
  says(3, "50", "HC3") && says(c(2, 3), c("mai", "50"), "HC3") && says(c(3, 3), c("10", "50"), c("AHT-I", "HC3")) && !says(3, "50") && !says(2, "mai", "HC3") &&
    !says(c(3, 3), c("10", "50"), c("HC3", "AHT-I")) && !says(3, "25", "HC3")
})
expect("with failures at 10 and at 50 no size meets n*'s definition", identical(star(warn(c(3, 3), c("10", "50"))), c(3L, NA)) && grepl("an amendment decides", warn(c(3, 3), c("10", "50"))$verdict))
expect("a failure at the sizes of Mai et al. counts for k* when it is not alone", identical(star(warn(c(2, 3), c("mai", "10"))), c(2L, 25L)))
leads <- function(x, shipped = "AHT-I") consequences(x, shipped)[-(1:2)]
expect("the tiers: stated limit, stated limit and warning, defect, and nothing for the test that does not ship",
       identical(leads(made(test = c("AHT-I", "HC3", "estimate", "AHT-G", "HC3"), rule = c(1L, 1L, 3L, 1L, 2L), fails = TRUE, material = c(FALSE, TRUE, FALSE, TRUE, FALSE))),
                 c("stated limit", "stated limit and classed warning", "defect", "none: the test does not ship", "stated limit")))
expect("a material failure with 50 per group, and one confined to unequal sizes, have their own",
       identical(leads(made(test = "AHT-I", n = c("50", "10"), fails = TRUE, material = TRUE)), c("stated limit without a warning; its cause is investigated", "stated limit and classed warning")) &&
         identical(leads(made(test = "HC3", n = "mai", rule = 2L, fails = TRUE, material = TRUE)), "stated limit that names unequal group sizes"))
expect("together they keep the two: neither raises a warning",
       identical(leads(made(test = "AHT-I", n = c("mai", "50"), fails = TRUE, material = TRUE)),
                 c("stated limit that names unequal group sizes", "stated limit without a warning; its cause is investigated")))
expect("a material failure at unequal sizes joins the warning that one with 10 or 25 per group raises",
       all(vapply(c("10", "25"), function(n) {
         identical(leads(made(test = "HC3", n = c("mai", n), rule = 2L, fails = TRUE, material = TRUE)), rep("stated limit and classed warning", 2))
       }, TRUE)))
expect("a material failure of a test that does not ship, or one that is not material, changes no other rate's consequence",
       identical(leads(made(test = c("HC3", "AHT-G", "AHT-I"), n = c("mai", "10", "10"), fails = TRUE, material = c(TRUE, TRUE, FALSE))),
                 c("stated limit that names unequal group sizes", "none: the test does not ship", "stated limit")))
expect("a contrast that fails materially with 50 per group leads to an amendment on the BM contrasts, an omnibus test does not",
       identical(leads(made(test = c("HC3", "HC3", "AHT-I"), n = "50", rule = c(1L, 2L, 1L), fails = TRUE, material = TRUE)),
                 paste0("stated limit without a warning; its cause is investigated", c(rep(", and an amendment considers the BM contrasts", 2), ""))))
expect("the BM contrasts' failures lead to nothing unless #116 changes the default",
       identical(leads(made(test = "BM", role = "BM verdict", rule = 2L, fails = TRUE, material = c(FALSE, TRUE))),
                 c("a stated limit, if #116 changes the default to the BM contrasts", "an amendment decides, if #116 changes the default to the BM contrasts")))

# ---- The tables of the verdicts, whole, at R = 5,000 ---------------------------------------------------------------

# Every rate that the rules check and every rate of levels A to C, with the
# counts of a calibrated analysis (250 rejections, 4,750 coverages, no bias)
# except those that `...` plants: each of them changes the first of the rates
# that its condition selects, as many as it has values.
plant_rates <- function(index, ...) {
  x <- data.frame(index[rate_key], scenarios[index$scenario, c("k", "n", "h")], rule = index$rule, stringsAsFactors = FALSE)
  x$count <- c(250, 4750, NA)[x$rule]
  x$z <- ifelse(x$rule == 3L, 0, NA)
  for (p in list(...)) {
    i <- which(p$where(x))[seq_along(p$values)]
    x[[if (x$rule[i[1L]] == 3L) "z" else "count"]][i] <- p$values
  }
  x$mcse <- 0.003
  x$estimate <- ifelse(x$rule == 3L, x$z * x$mcse, x$count / R5)
  x$n_success <- R5
  x
}
beside <- function(x) data.frame(scenarios[x$scenario, ], x[setdiff(names(x), "scenario")], row.names = NULL, stringsAsFactors = FALSE)
at <- function(values, test, measure, contrast = NULL, k = 3L, n = "10", h = c(1, 1.5)) {
  list(values = values, where = function(x) {
    x$test == test & x$measure %in% measure & x$k == k & x$n == n & x$h %in% h & (if (is.null(contrast)) TRUE else x$contrast == contrast)
  })
}
holm_treatment <- c("fwer_holm_control", "fwer_holm_pairwise")
judged_plants <- plant_rates(index, at(c(318, 330, 60), "AHT-I", "type1_omnibus"), at(c(470, 400, 320, 79, 78), "AHT-G", "type1_omnibus"),
                             at(c(316, 321, 459, 10), "HC3", holm_treatment), at(320, "HC3", "fwer_holm_pretest"),
                             at(c(4921, 4922, 5000, 4679), "HC3", "coverage", "Treatment | pretested"), at(4540, "HC3", "coverage", "Pretest main effect"),
                             at(c(4, -4), "estimate", "bias", "Pretest x Treatment"), at(-5, "estimate", "bias", "Pretest effect | control"),
                             at(c(317, 330, 340, 345), "BM", holm_treatment), at(c(4921, 4000, 4100, 4600), "BM", "coverage"))
levels_plants <- plant_rates(extra, at(c(240, 262), "AHT-I", "type1_omnibus", k = 2L, h = 2), at(c(230, 320), "AHT-I", "type1_omnibus", k = 2L, h = 4),
                             at(c(4686, 4800), "HC3", "coverage", n = "25", h = 4), at(c(400, 420), "current", "type1_omnibus", n = "25", h = 4),
                             at(500, "WJ", "type1_omnibus", h = 2), at(4000, "BM", "coverage", k = 4L, h = 1.5))
judged <- beside(judge_rates(index, judged_plants, alpha_family))
chosen <- choose_test(judged)
levels_table <- beside(flag_supplementary(extra, levels_plants))
expect("selection.csv, whole: the rates, the failures, and the highest rate of each candidate",
       identical(chosen, data.frame(test = c("AHT-I", "AHT-G"), rates = 448L, failing = c(1, 2), failing_materially = c(0, 1),
                                    highest_rate = c(330, 470) / R5, ships = c(TRUE, FALSE), reason = c("AHT-I has no material failure of rule 1", ""),
                                    stringsAsFactors = FALSE)))
# The expected table, a line for each row: rates, failing, failing
# materially, by the first protocol's threshold only, markedly conservative.
whole <- verdict_table(judged, chosen, "AHT-I", levels_table, data.frame(passed = rep(TRUE, 3)))$table
want <- list(
  list("1", "omnibus tests, AHT-I", c(448, 1, 0, 1, 1), "fails"),
  list("1", "omnibus tests, AHT-G", c(448, 2, 1, 1, 2), "fails materially"),
  list("1", "Holm families of the HC3 treatment contrasts", c(1428, 2, 0, 1, 0), "fails"),
  list("1", "Holm family of the treatments' pretest effects", c(168, 0, 0, 1, 0), "passes"),
  list("2", "HC3 intervals of the treatment contrasts", c(1904, 1, 0, 0, 3), "fails"),
  list("2", "HC3 intervals of the pretest effects", c(992, 1, 1, 0, 0), "fails materially"),
  list("3", "treatment contrasts", c(1904, 0, 0, 0, 0), "passes"),
  list("3", "pretest effects", c(992, 1, 0, 0, 0), "fails: a defect until explained"),
  list("1 to 3", "the shipped analysis", c(7836, 6, 1, 3, 4), "fails materially"),
  list("choice of the omnibus test", "AHT-I or AHT-G", rep(NA, 5), "AHT-I ships: AHT-I has no material failure of rule 1"),
  list("small-cell warning", "the shipped analysis", rep(NA, 5),
       "a warning with 3 or more treatments and any group below 25 analyzable participants, provisional until an amendment has added groups of 15 and 20"),
  list("1", "BM contrasts: Holm families (separate verdict)", c(1596, 3, 0, 1, 0), "fails"),
  list("2", "BM contrasts: intervals (separate verdict)", c(2896, 3, 2, 0, 1), "fails materially"),
  list("levels A, B, and C", "1224 rates of the shipped analysis", rep(NA, 5), "2 flagged at .05/1,224; described, not judged"),
  list("agreement checks", "3 comparisons", rep(NA, 5), "passed"))
column <- function(j) vapply(want, function(x) x[[j]], "")
number <- function(j) vapply(want, function(x) as.integer(x[[3L]][j]), 0L)
expect("verdicts.csv, whole: failures that are not material, those of the first protocol only, and marked conservatism",
       identical(whole, data.frame(rule = column(1L), applies_to = column(2L), rates = number(1L), failing = number(2L), failing_materially = number(3L),
                                   only_by_first_protocol = number(4L), markedly_conservative = number(5L), verdict = column(4L), stringsAsFactors = FALSE)))
ranges <- supplementary_ranges(levels_table)
expect("the ranges of levels A to C have a row for each level, size, spread, h, and kind of rate, with every rate in one", {
  cells <- unique(scenarios[scenarios$level != "main", c("level", "k", "n", "spread", "h")])
  each <- function(x) do.call(paste, x[c("level", "k", "n", "spread", "h")])
  nrow(cells) == 12L && nrow(ranges) == 12L * 12L && !anyDuplicated(ranges[1:7]) && all(table(factor(each(ranges), each(cells))) == 12L) &&
    sum(ranges$rates) == nrow(extra) && sum(ranges$rates[ranges$shipped]) == 1224L && identical(ranges$shipped, ranges$test %in% c("AHT-I", "HC3")) &&
    all(ranges$rates[ranges$test == "AHT-I"] == 14L)
})
expect("each with its own lowest and highest rate and its flags: h = 2 is apart from h = 4", {
  y <- ranges[ranges$lowest != ranges$highest | ranges$flagged > 0L, c("k", "n", "h", "test", "measure", "lowest", "highest", "flagged")]
  rest <- ranges[ranges$lowest == ranges$highest, ]
  rownames(y) <- NULL
  identical(y, data.frame(k = c(2L, 2L, 3L, 3L, 3L, 4L), n = c("10", "10", "10", "25", "25", "10"), h = c(2, 4, 2, 4, 4, 1.5),
                          test = c("AHT-I", "AHT-I", "WJ", "current", "HC3", "BM"), measure = c(rep("type1_omnibus", 4), "coverage", "coverage"),
                          lowest = c(240, 230, 250, 250, 4686, 4000) / R5, highest = c(262, 320, 500, 420, 4800, 4750) / R5,
                          flagged = c(0L, 1L, 1L, 2L, 1L, 1L), stringsAsFactors = FALSE)) &&
    nrow(rest) == 138L && all(rest$lowest == ifelse(rest$measure == "coverage", 0.95, 0.05))
})
expect("in the patterns a rate that was not computed counts as flagged", {
  x <- judged
  x$p_value[x$scenario == 1L & x$test == "AHT-I"][1L] <- NA
  y <- pattern_table(x)
  y$flagged[y$by == "all" & y$applies_to == "omnibus tests, AHT-I"] == 3L
})
expect("patterns.csv: the rates flagged at an unadjusted .05, for each kind of rate and by the number of treatments", {
  y <- pattern_table(judged)
  kinds <- data.frame(rule = c(1L, 1L, 1L, 1L, 2L, 2L, 3L),
                      applies_to = c("Holm families, BM", "Holm families, HC3", "omnibus tests, AHT-G", "omnibus tests, AHT-I", "intervals, BM",
                                     "intervals, HC3", "bias"), stringsAsFactors = FALSE)
  total <- c(1596L, 1596L, 448L, 448L, 2896L, 2896L, 2896L)
  planted <- c(4L, 4L, 3L, 2L, 3L, 2L, 3L)
  part <- function(by, value) {
    z <- y[y$by == by & y$value == value, ]
    z[match(paste(kinds$rule, kinds$applies_to), paste(z$rule, z$applies_to)), c("rates", "flagged", "expected")]
  }
  all_of <- part("all", "all")
  sum(y$by == "all") == 7L && identical(all_of$rates, total) && near(all_of$expected, total / 20) && identical(all_of$flagged, planted) &&
    identical(part("treatments", "3")$flagged, planted) && identical(part("treatments", "2")$flagged, rep(0L, 7))
})
expect("warnings.csv, whole: each class of warning with its source, by level and number of treatments", {
  y <- warning_table(data.frame(scenario = c(1L, 2L, 65L, 66L, 113L), rep = 1:5, type = "warning", class = c("a", agreement_warning_class, "a", "a", "b"),
                                message = c("m", "m", "m", "m2", "m"), count = c(4L, 1L, 2L, 5L, 3L), stringsAsFactors = FALSE), scenarios)
  z <- warning_table(data.frame(scenario = c(3L, 1L, 4L), class = c("a", "a", agreement_warning_class), message = "m", count = c(2L, 5L, 7L)), scenarios)
  identical(y, data.frame(level = c("main", "main", "main", "main", "A"), k = c(2L, 2L, 3L, 3L, 2L),
                          source = c("methods", "agreement checks", "methods", "methods", "methods"), class = c("a", agreement_warning_class, "a", "a", "b"),
                          message = c("m", "m", "m", "m2", "m"), replications = 1L, warnings = c(4, 1, 2, 5, 3), stringsAsFactors = FALSE)) &&
    identical(z[c("source", "replications", "warnings")], data.frame(source = c("methods", "agreement checks"), replications = 2:1, warnings = c(7, 7))) &&
    identical(names(warning_table(NULL, scenarios)), names(y)) && nrow(warning_table(NULL, scenarios)) == 0L
})

# ---- Known-answer tests of the measures ----------------------------------------------------------------------------

p <- matrix(c(.01, .03, .02, .04, .01, .3, .049, .049, .049, .013, .024, .049, .0166, .0167, .5, .0125, .02, .04), 3)
expect("Holm's procedure equals p.adjust(), ties included",
       identical(holm_rejects(p), apply(p, 2, function(x) stats::p.adjust(x, "holm") < alpha)))
q <- matrix((seq_len(6 * 500) * 0.754877666) %% 1, 6)^3
expect("and on 500 made-up families of six, and for families of one",
       identical(holm_rejects(q), apply(q, 2, function(x) stats::p.adjust(x, "holm") < alpha)) && identical(holm_rejects(q[1, , drop = FALSE]), q[1, , drop = FALSE] < alpha))
# Scenario 1 (two treatments, S0: every true value is 0) with four
# replications; every value is set by hand.
s1 <- scenarios[1, ]
lay <- layout_of(s1)
row_of <- function(method, test, contrast, comparison = NULL) {
  which(lay$method == method & lay$test == test & lay$contrast == contrast & (if (is.null(comparison)) TRUE else lay$comparison == comparison))
}
omni_row <- function(method, test, contrast) row_of(method, test, contrast)
blank <- function() list(estimate = matrix(0.5, nrow(lay), 4) + rep(c(-.1, .1, -.1, .1), each = nrow(lay)), std_error = matrix(1, nrow(lay), 4), p_value = matrix(0.5, nrow(lay), 4),
                         covered = matrix(1L, nrow(lay), 4), df = matrix(rep(c(20, 22, 24, 26), each = nrow(lay)), nrow(lay), 4))
v <- blank()
ate <- "ATE (avg over pretest)"
a <- row_of("M1", "HC3", ate)                       # T1 vs Control, T2 vs Control, T1 vs T2
v$estimate[a[1], ] <- c(1, 2, 3, 6)
v$std_error[a[1], ] <- c(1, 1, 2, 2)
v$covered[a[1], ] <- c(1L, 0L, 1L, 1L)
v$p_value[a, ] <- c(.02, .9, .9,  .03, .03, .9,  .01, .9, .9,  .9, .9, .01)
v$p_value[omni_row("M2", "AHT-I", "Condition | pretested"), ] <- c(.01, .04, .2, .049)
v$p_value[omni_row("M2", "AHT-G", "Condition | pretested"), ] <- c(.01, .06, .2, .051)
v$p_value[omni_row("M2", "WJ", "Condition | pretested"), ] <- 0
v$df[omni_row("M2", "AHT-I", "Condition | pretested"), ] <- 17
x <- scenario_measures(s1, v)
get <- function(measure, method, test, contrast, comparison = "", from = x) {
  from[from$measure == measure & from$method == method & from$test == test & from$contrast == contrast & from$comparison == comparison, ]
}
b <- get("bias", "M1", "estimate", ate, "T1 vs Control")
sd4 <- stats::sd(c(1, 2, 3, 6))
expect("bias 3 with MCSE sd/2, and the empirical standard error with MCSE sd/sqrt(6)",
       near(c(b$estimate, b$mcse), c(3, sd4 / 2)) && near(unlist(get("empirical_se", "M1", "estimate", ate, "T1 vs Control")[c("estimate", "mcse")]), c(sd4, sd4 / sqrt(6))))
expect("the mean model standard error 1.5 with its MCSE", near(unlist(get("model_se", "M1", "HC3", ate, "T1 vs Control")[c("estimate", "mcse")]), c(1.5, stats::sd(c(1, 1, 2, 2)) / 2)))
co <- get("coverage", "M1", "HC3", ate, "T1 vs Control")
expect("coverage 3 of 4 with MCSE sqrt(.75 x .25/4)", near(c(co$estimate, co$mcse, co$count), c(.75, sqrt(.75 * .25 / 4), 3)) && co$mcse_note == "")
expect("the per-comparison error rate counts p < .05", near(get("type1_unadjusted", "M1", "HC3", ate, "T1 vs Control")$estimate, .75))
# Holm against the control (two p-values): (.02, .9) rejects, (.03, .03)
# does not, (.01, .9) rejects, (.9, .9) does not. All pairs (three): .02 x 3
# and .03 x 3 are above .05; the third and fourth reject.
expect("familywise error against the control 2 of 4, and over all pairs 2 of 4",
       get("fwer_holm_control", "M1", "HC3", ate)$count == 2 && get("fwer_holm_pairwise", "M1", "HC3", ate)$count == 2)
v3 <- v
v3$p_value[a, 1] <- c(.01, .9, .9)
expect("all pairs: .01 x 3 is below .05", get("fwer_holm_pairwise", "M1", "HC3", ate, from = scenario_measures(s1, v3))$count == 3)
# In the first replication every comparison is rejected, in the third the
# first one, and in the fourth, over all pairs, the last one.
v6 <- v
v6$p_value[a, 1] <- .01
y6 <- scenario_measures(s1, v6)
expect("a replication with two or three wrong rejections in a family counts once",
       identical(c(get("fwer_holm_control", "M1", "HC3", ate, from = y6)$count, get("fwer_holm_pairwise", "M1", "HC3", ate, from = y6)$count), c(2, 3)))
# The family of the pretest effects has the two treatments. The control's
# effect and the main effect are rejected in three replications, in the first
# two of which no treatment's is: .03 x 2 is above .05, and .024 x 2, in the
# third, is below it. In the fourth both treatments' are rejected.
v7 <- v
v7$p_value[c(row_of("M2", "HC3", "Pretest effect | control"), row_of("M2", "HC3", "Pretest main effect")), ] <- rep(c(1e-9, 1e-9, .9, 1e-9), each = 2)
v7$p_value[row_of("M2", "HC3", "Pretest effect | treated"), ] <- c(.9, .9,  .03, .9,  .024, .9,  .01, .02)
y7 <- scenario_measures(s1, v7)
expect("the family of the pretest effects is that of the treatments, without the control's and the main effect",
       get("fwer_holm_pretest", "M2", "HC3", "Pretest effect | treated", from = y7)$count == 2 &&
         get("type1_unadjusted", "M2", "HC3", "Pretest effect | control", "Control", from = y7)$count == 3)
# M3's rows, whole. T1's contrast with the control has the values of M1's
# above; every other row is blank, with standard errors of 1, 1, 2, and 2.
v8 <- v
m3 <- which(lay$method == "M3" & lay$test == "conventional")
v8$std_error[m3, ] <- rep(c(1, 1, 2, 2), each = length(m3))
v8$covered[row_of("M3", "conventional", ate, "T1 vs Control"), ] <- c(1L, 0L, 1L, 1L)
v8$p_value[row_of("M3", "conventional", ate), ] <- v6$p_value[a, ]
v8$p_value[omni_row("M3", "classical", "Condition | pretested"), ] <- c(.01, .04, .2, .049)
expect("M3's contrasts and tests are all in the table, whole: 16 of each measure, 9 families, and 4 omnibus tests", {
  y <- scenario_measures(s1, v8)
  y <- y[y$method == "M3", c("test", "measure", "contrast", "comparison", "true_value", "estimate", "mcse", "count", "n_success")]
  rows <- lay[m3, ]
  first <- as.numeric(rows$contrast == ate & rows$comparison == "T1 vs Control")
  other <- as.numeric(rows$contrast == ate & rows$comparison != "T1 vs Control")
  part <- function(test, measure, contrast, comparison, count, estimate = count / 4, mcse = sqrt(estimate * (1 - estimate) / 4)) {
    data.frame(test = test, measure = measure, contrast = contrast, comparison = comparison, true_value = 0, estimate = estimate, mcse = mcse, count = count,
               n_success = 4, stringsAsFactors = FALSE)
  }
  is_ate <- as.numeric(contrasts_treatment == ate)
  hand <- rbind(part("conventional", "model_se", rows$contrast, rows$comparison, NA, 1.5, stats::sd(c(1, 1, 2, 2)) / 2),
                part("conventional", "coverage", rows$contrast, rows$comparison, 4 - first),
                part("conventional", "type1_unadjusted", rows$contrast, rows$comparison, 3 * first + 2 * other),
                part("conventional", "fwer_holm_control", contrasts_treatment, "", 2 * is_ate),
                part("conventional", "fwer_holm_pairwise", contrasts_treatment, "", 3 * is_ate),
                part("conventional", "fwer_holm_pretest", "Pretest effect | treated", "", 0),
                part("classical", "type1_omnibus", tests_omnibus, "", c(0, 0, 3, 0)))
  i <- match(do.call(paste, hand[1:4]), do.call(paste, y[1:4]))
  nrow(y) == 3L * 16L + 9L + 4L && !anyNA(i) && !anyDuplicated(i) && identical(is.na(y$count[i]), is.na(hand$count)) &&
    all(vapply(names(hand)[5:9], function(n) near(y[[n]][i][!is.na(hand[[n]])], hand[[n]][!is.na(hand[[n]])]), TRUE))
})
v9 <- v
v9$p_value[omni_row("M1", "AHT-I", "Condition | pretested"), ] <- .01
d9 <- get("type1_difference", "M1", "AHT-I minus AHT-G", "Condition | pretested", from = scenario_measures(s1, v9))
expect("two tests that differ in every replication: a difference of 1 with MCSE 0 and a note",
       near(c(d9$estimate, d9$mcse), c(1, 0)) && d9$mcse_note == "the two tests differ in every replication; MCSE 0")
d <- get("type1_difference", "M2", "AHT-I minus AHT-G", "Condition | pretested")
expect("AHT-I rejects 3 of 4 and AHT-G 1: a difference of .5 with a paired standard error",
       get("type1_omnibus", "M2", "AHT-I", "Condition | pretested")$count == 3 && get("type1_omnibus", "M2", "AHT-G", "Condition | pretested")$count == 1 &&
         near(c(d$estimate, d$mcse), c(.5, stats::sd(c(0, 1, 0, 1)) / 2)))
expect("notes where the MCSE is 0: no rejection, all rejections, no discordant pair, and fixed degrees of freedom",
       get("type1_omnibus", "M1", "AHT-I", "Condition | pretested")$mcse_note == "no replication rejected; MCSE 0" &&
         get("type1_omnibus", "M2", "WJ", "Condition | pretested")$mcse_note == "all 4 replications rejected; MCSE 0" &&
         get("type1_difference", "M1", "AHT-I minus AHT-G", "Condition | pretested")$mcse_note == "the two tests agree in every replication; MCSE 0" &&
         grepl("^the same in every replication", get("mean_df2", "M2", "AHT-I", "Condition | pretested")$mcse_note))
df <- get("mean_df2", "M1", "AHT-G", "Condition | pretested")
expect("mean degrees of freedom 23 with their MCSE", near(c(df$estimate, df$mcse), c(23, stats::sd(c(20, 22, 24, 26)) / 2)) && df$mcse_note == "")
s4 <- scenarios[main$scenario[main$effects == "S3" & main$k == 2][1], ]
y <- scenario_measures(s4, v)
expect("where the null hypothesis is false the rate is power, and it has no paired difference",
       nrow(get("type1_omnibus", "M2", "WJ", "Condition | pretested", from = y)) == 0L && get("power_omnibus", "M2", "WJ", "Condition | pretested", from = y)$count == 4 &&
         !any(y$measure == "type1_difference"))
# In S3 the true null hypotheses against the control are those of the second
# treatment. Its p-values are .9, .03, .9, and .9: with Holm's factor, none
# of its rejections stands, although the first treatment's do.
expect("only the true null hypotheses of a family count", get("fwer_holm_control", "M1", "HC3", ate, from = y)$count == 0)
v5 <- v
v5$p_value[a, 2] <- c(.02, .04, .9)
expect("a true null hypothesis is rejected at the full level once the false one is", get("fwer_holm_control", "M1", "HC3", ate, from = scenario_measures(s4, v5))$count == 1)
expect("bias is taken from the true value", near(get("bias", "M1", "estimate", ate, "T1 vs Control", from = y)$estimate, 3 - 7.5))

# ---- Reading the results --------------------------------------------------------------------------------------------------

fill_for <- function(s, reps) function(column, rows = rows_per_rep(s)) {
  r <- rep(reps, each = rows)
  i <- rep(seq_len(rows), length(reps))
  z <- (s$scenario * 0.5698402910 + r * 0.7548776662 + i * 0.6180339887 + column * 0.3247179572 + (r * i) * 0.0831904513) %% 1
  0.0005 + 0.999 * z
}
# A made-up run of `reps` replications of the scenarios `which`.
made_run <- function(which, reps) {
  part <- function(name) {
    out <- lapply(which, function(j) {
      s <- scenarios[j, ]
      x <- merge_test_pattern[[name]](s, seq_len(reps), fill_for(s, seq_len(reps)))
      if (name == "results") x <- data.frame(rep = rep(seq_len(reps), each = rows_per_rep(s)), x)
      data.frame(scenario = j, x, stringsAsFactors = FALSE)
    })
    data.frame(lapply(stats::setNames(names(out[[1]]), names(out[[1]])), function(n) unlist(lapply(out, `[[`, n))), stringsAsFactors = FALSE)
  }
  list(results = part("results"), agreement = part("agreement"), failures = part("failures"), scenarios = scenarios[which, ], preflight = merge_test_pattern$preflight())
}
summarize_run <- function(run, purpose) {
  summarize_ngroup(run$results, run$agreement, run$failures, run$scenarios, c(purpose = purpose), run$preflight)
}
small <- made_run(c(1L, 65L, 133L), 3L)
expect("the made-up rows have the columns and classes that a replication stores",
       identical(vapply(small$results, class, ""), c(scenario = "integer", rep = "integer", row = "integer", estimate = "numeric", std_error = "numeric",
                                                     p_value = "numeric", covered = "integer", df = "numeric")) &&
         identical(names(small$agreement), c("scenario", "rep", "item", "compared", "difference")))
expect("the number of replications comes from the rows", identical(count_reps(small$results, small$scenarios), 3L) &&
         fails_with(count_reps(small$results[-1, ], small$scenarios), "same number of replications"))
v2 <- scenario_values(small$results, 3 * 112, small$scenarios[2, ], 3L)
expect("a scenario's block is read as rows by replications", identical(dim(v2$p_value), c(177L, 3L)) &&
         identical(v2$p_value[, 2], small$results$p_value[small$results$scenario == 65L & small$results$rep == 2L]))
expect("a block that is not the scenario's stops the summary", fails_with(scenario_values(small$results, 3 * 112 - 1, small$scenarios[2, ], 3L), "does not have the rows of its layout"))
swapped <- small$results
swapped$rep[1:224] <- rep(2:1, each = 112L)
expect("and so do replications that are out of order", fails_with(scenario_values(swapped, 0, small$scenarios[1, ], 3L), "does not have the rows of its layout"))
expect("a value that is not finite stops the summary, in every column, and so does a coverage that is not 0 or 1", {
  damaged <- function(column, value) {
    x <- small$results
    x[[column]][5] <- value
    fails_with(scenario_values(x, 0, small$scenarios[1, ], 3L), "not finite")
  }
  all(vapply(c("estimate", "std_error", "p_value", "covered", "df"), damaged, TRUE, value = NA)) && damaged("df", Inf) && damaged("covered", 2L)
})

# Every measure of a scenario a second time, from the definitions in the
# protocol and amendment 2: one row after another, one replication after
# another, with p.adjust(). A rate has an event for each replication, a mean
# a value for each.
second_measures <- function(s, v) {
  l <- layout_of(s)
  R <- ncol(v$p_value)
  one <- function(method, test, measure, contrast, comparison, true_value, estimate, mcse, count = NA) {
    list(method = method, test = test, measure = measure, contrast = contrast, comparison = comparison, true_value = true_value, estimate = estimate,
         mcse = mcse, count = count, n_success = R)
  }
  rate <- function(..., event) one(..., estimate = mean(event), mcse = sqrt(mean(event) * (1 - mean(event)) / R), count = sum(event))
  average <- function(..., x) one(..., estimate = mean(x), mcse = stats::sd(x) / sqrt(R))
  m <- length(truths[[s$scenario]])
  truth <- c(rep(truths[[s$scenario]], 5L), rep(NA, nrow(l) - 5L * m))
  versus <- grepl("vs Control", l$comparison)
  no_effect <- function(contrast) all(truth[l$contrast == contrast & versus & l$kind == "treatment"] == 0)
  out <- list()
  for (j in which(l$kind != "omnibus")) {
    row <- function(f, test, measure, ...) f(l$method[j], test, measure, l$contrast[j], l$comparison[j], ...)
    x <- v$estimate[j, ]
    if (l$test[j] == "HC3") {
      out <- c(out, list(row(average, "estimate", "bias", truth[j], x = x - truth[j]),
                         row(one, "estimate", "empirical_se", truth[j], stats::sd(x), stats::sd(x) / sqrt(2 * (R - 1)))))
    }
    out <- c(out, list(row(average, l$test[j], "model_se", truth[j], x = v$std_error[j, ]),
                       row(rate, l$test[j], "coverage", truth[j], event = v$covered[j, ] == 1L)))
    if (truth[j] == 0) out <- c(out, list(row(rate, l$test[j], "type1_unadjusted", 0, event = v$p_value[j, ] < .05)))
  }
  for (set in unique(paste(l$method, l$test)[l$kind != "omnibus"])) {
    ours <- paste(l$method, l$test) == set
    families <- c(lapply(contrasts_treatment, function(x) list("fwer_holm_control", x, which(ours & l$contrast == x & versus))),
                  lapply(contrasts_treatment, function(x) list("fwer_holm_pairwise", x, which(ours & l$contrast == x))),
                  list(list("fwer_holm_pretest", "Pretest effect | treated", which(ours & l$contrast == "Pretest effect | treated"))))
    for (f in families) {
      i <- f[[3L]]
      if (!any(truth[i] == 0)) next
      event <- vapply(seq_len(R), function(r) any(stats::p.adjust(v$p_value[i, r], "holm")[truth[i] == 0] < .05), TRUE)
      out <- c(out, list(rate(l$method[i[1L]], l$test[i[1L]], f[[1L]], f[[2L]], "", 0, event = event)))
    }
  }
  for (j in which(l$kind == "omnibus")) {
    holds <- no_effect(contrasts_treatment[match(l$contrast[j], tests_omnibus)])
    out <- c(out, list(rate(l$method[j], l$test[j], if (holds) "type1_omnibus" else "power_omnibus", l$contrast[j], "", if (holds) 0 else NA,
                            event = v$p_value[j, ] < .05)))
    if (l$test[j] %in% c("AHT-I", "AHT-G")) out <- c(out, list(average(l$method[j], l$test[j], "mean_df2", l$contrast[j], "", NA, x = v$df[j, ])))
    if (holds && l$test[j] == "AHT-I") {
      g <- which(l$method == l$method[j] & l$test == "AHT-G" & l$contrast == l$contrast[j])
      out <- c(out, list(average(l$method[j], "AHT-I minus AHT-G", "type1_difference", l$contrast[j], "", NA,
                                 x = (v$p_value[j, ] < .05) - (v$p_value[g, ] < .05))))
    }
  }
  columns <- names(out[[1L]])
  data.frame(scenario = s$scenario, lapply(stats::setNames(columns, columns), function(n) unlist(lapply(out, `[[`, n))), stringsAsFactors = FALSE)
}
# Two treatments with S0 and S3, three with S0 to S3, and four, 40 made-up
# replications each. The p-values are made smaller, so that many
# replications have several rejections in one family.
again <- c(1L, which(scenarios$k == 2L & scenarios$effects == "S3")[1L],
           vapply(names(effects_list), function(e) which(scenarios$k == 3L & scenarios$effects == e)[1L], 0L), 133L)
expect("every measure of seven scenarios equals a second computation, row by row", all(vapply(again, function(j) {
  s <- scenarios[j, ]
  part <- made_run(j, 40L)$results
  part$p_value <- part$p_value^3
  v <- scenario_values(part, 0, s, 40L)
  x <- scenario_measures(s, v)
  y <- second_measures(s, v)
  i <- match(key_of(x), key_of(y))
  same <- function(n, tol) identical(is.na(x[[n]]), is.na(y[[n]][i])) && near(x[[n]][!is.na(x[[n]])], y[[n]][i][!is.na(x[[n]])], tol)
  nrow(x) == nrow(y) && !anyNA(i) && !anyDuplicated(i) && all(x$n_success == 40) && same("true_value", 0) && same("count", 0) &&
    same("estimate", 1e-12) && same("mcse", 1e-12)
}, TRUE)))

# ---- Agreement ---------------------------------------------------------------------------------------------------------------

t1 <- summarize_run(small, "test")
expect("a code-testing run gives the agreement checks and the run information only", identical(names(t1), c("agreement", "run-information")))
expect("so does the timing gate", identical(names(summarize_run(small, "gate")), c("agreement", "run-information")))
expect("every comparison is reported by level and number of treatments", nrow(t1$agreement) == 3L * nrow(agreement_items) && all(t1$agreement$passed) &&
         all(t1$agreement$replications == ifelse(t1$agreement$check == "2", 3L, 3L)) && all(t1$agreement$tolerance == 1e-8))
expect("the run information has C, the tolerance, and the two packages' versions",
       all(c("rates_checked", "agreement_tolerance", "clubSandwich_version", "sandwich_version", "agreement_checks") %in% t1$`run-information`$item) &&
         t1$`run-information`$value[t1$`run-information`$item == "rates_checked"] == "8284")
expect("and its first items, whole: C, .05/C, the 1,224, the tolerance, and the verdict of the checks", {
  y <- t1$`run-information`[1:5, ]
  identical(y$item, c("rates_checked", "level_of_each_test", "rates_of_levels_A_to_C", "agreement_tolerance", "agreement_checks")) &&
    near(as.numeric(y$value[1:4]) / c(8284, 0.05 / 8284, 1224, 1e-8), rep(1, 4)) && y$value[5] == "passed"
})
# finalize-results.R stops at an item that the study and the harness both
# write, after the summary, so the smoke mode does not meet it.
harness_items <- local({
  for (e in parse(file.path("tools", "sim", "finalize-results.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("<-")) && identical(e[[2]], as.name("values"))) return(setdiff(names(e[[3]]), ""))
  }
})
expect("the study writes no item of the run information that the harness writes",
       length(harness_items) > 40L && "scenarios" %in% harness_items && !any(t1$`run-information`$item %in% harness_items))
with_agreement <- function(change) { x <- small; x$agreement <- change(x$agreement); x }
plant <- function(value) with_agreement(function(a) { a$difference[a$scenario == 65L & a$rep == 2L & a$item == 5L] <- value; a })
expect("a difference of 1e-8 passes; one above it, or a missing one, stops a code-testing run",
       all(summarize_run(plant(1e-8), "test")$agreement$passed) && fails_with(summarize_run(plant(1.01e-8), "test"), "Agreement check failed") &&
         fails_with(summarize_run(plant(NA), "test"), "Agreement check failed") && fails_with(summarize_run(plant(Inf), "gate"), "Agreement check failed"))
expect("the largest difference and its scenario are reported", {
  y <- summarize_run(plant(3e-9), "test")$agreement
  i <- which(y$k == 3L)[5]
  near(y$largest_difference[i], 3e-9, 1e-20) && y$in_scenario[i] == 65L
})
drop_one <- with_agreement(function(a) a[!(a$scenario == 1L & a$rep == 3L & a$item == 112L), ])
fewer <- with_agreement(function(a) { a$compared[1] <- a$compared[1] - 1L; a })
more <- with_agreement(function(a) { a$compared[1] <- a$compared[1] + 1L; a })
twice <- with_agreement(function(a) rbind(a, a[1, ]))
expect("a comparison that is missing, of too few or too many values, or made twice fails",
       all(vapply(list(drop_one, fewer, more, twice), function(x) fails_with(summarize_run(x, "test"), "Agreement check failed"), TRUE)))
# The right number of comparisons, but that of replication 3 made on
# replication 2 a second time, or on one that the protocol does not name.
pair <- made_run(1:2, 3L)
expect("so does one made on another replication than planned, and the table names the scenario, as for the largest difference",
       all(vapply(c(2L, 4L, 0L), function(r) {
         x <- pair$agreement
         x$rep[x$scenario == 2L & x$rep == 3L & x$item == 112L] <- r
         x$difference[x$scenario == 2L & x$rep == 1L & x$item == 5L] <- 3e-9
         y <- agreement_summary(x, pair$scenarios, 3L)
         identical(which(!y$passed), 112L) && identical(y$detail, ifelse(y$passed, "", "not made as planned in scenario 2")) &&
           y$largest_difference[5] == 3e-9 && identical(y$in_scenario[5], 2L)
       }, TRUE)))
expect("a run without agreement rows, or without a passed preflight, stops",
       fails_with(summarize_run(with_agreement(function(a) a[0, ]), "test"), "no agreement rows") && {
         x <- small
         x$preflight$passed[2] <- FALSE
         y <- small
         y$preflight <- y$preflight[-1, ]
         fails_with(summarize_run(x, "test"), "preflight") && fails_with(summarize_run(y, "test"), "preflight")
       } && fails_with(summarize_ngroup(small$results, small$agreement, NULL, small$scenarios, c(purpose = "test")), "preflight"))
expect("the values compared: 12 or 16 effects with two treatments, 17 or 29 with three, and 22 or 46 with four",
       identical(vapply(2:4, function(k) item_counts(k)[c(1L, 13L)], integer(2)), matrix(c(12L, 16L, 17L, 29L, 22L, 46L), 2)) &&
         all(item_counts(3)[agreement_items$table == "omnibus" & agreement_items$check != "3"] == 4L) && all(item_counts(3)[agreement_items$check == "3"] == 2L))

# ---- A whole study run -----------------------------------------------------------------------------------------------------------

n_made <- 60L
run <- made_run(1:136, n_made)
expect("a study run needs every scenario", fails_with(summarize_run(small, "study"), "all 136 scenarios"))
# With 60 made-up replications and uniform p-values no rate may fail: the
# omnibus tests and families reject in 2 of 60, and one interval misses.
quiet <- function(run) {
  for (j in 1:136) {
    s <- scenarios[j, ]
    l <- layout_of(s)
    m <- nrow(l)
    i <- which(run$results$scenario == j)
    r <- run$results$rep[i]
    omni <- rep(l$kind == "omnibus", n_made)
    run$results$p_value[i] <- ifelse(r <= 2L & (omni | rep(l$comparison %in% c("T2 vs Control", "T2"), n_made)), 1e-4, 0.5)
    run$results$covered[i] <- ifelse(omni, NA_integer_, as.integer(r > 1L))
    truth <- rep(c(rep(truths[[j]], 5L), rep(1, sum(l$kind == "omnibus"))), n_made)
    run$results$estimate[i] <- truth + ifelse(r %% 2L == 0L, 1, -1) * 0.5
  }
  run
}
run <- quiet(run)
base <- summarize_run(run, "study")
expect("the tables of a study run", identical(names(base), c("agreement", "run-information", "performance", "decisions", "verdicts", "selection", "supplementary",
                                                             "supplementary-ranges", "patterns", "warnings", "scenarios")))
need <- c("scenario", "method", "contrast", "measure", "estimate", "mcse", "mcse_note", "n_success")
perf <- base$performance
expect("performance.csv has the harness's columns, and every row an MCSE above 0 or a note",
       all(need %in% names(perf)) && all((is.finite(perf$mcse) & perf$mcse > 0) | (nzchar(perf$mcse_note) & !is.na(perf$mcse_note))) &&
         !anyNA(perf[need]) && all(perf$n_success == n_made) && !anyDuplicated(key_of(perf)))
expect("and a note only where the MCSE is 0", all(nzchar(perf$mcse_note) == (perf$mcse == 0)))
dec <- base$decisions
expect("decisions.csv lists all 8,284 rates and the 4,492 of the BM contrasts, each with a verdict and its basis",
       nrow(dec) == 8284L + 4492L && sum(dec$role == "family") == 8284L && all(c("rule", "verdict") %in% names(dec)) && all(nzchar(dec$verdict)) &&
         all(is.finite(dec$threshold)) && all(is.finite(dec$p_value)))
expect("without a planted failure every rate passes, AHT-I ships, and nothing follows",
       all(dec$verdict == "passes") && all(dec$consequence == "") && base$selection$test[base$selection$ships] == "AHT-I" &&
         grepl("^no warning", base$verdicts$verdict[base$verdicts$rule == "small-cell warning"]) && !any(base$supplementary$flagged))
# With 60 replications the two levels have different thresholds.
expect("the main grid is judged at .05/C and levels A to C at .05/1,224", {
  limits <- function(x, level) {
    identical(x$threshold, ifelse(x$rule == 1L, smallest_above(n_made, 0.05, level), ifelse(x$rule == 2L, largest_below(n_made, 0.95, level), z_limit(level))))
  }
  limits(dec, alpha_family) && limits(base$supplementary, alpha_supplementary) &&
    smallest_above(n_made, 0.05, alpha_family) != smallest_above(n_made, 0.05, alpha_supplementary) &&
    largest_below(n_made, 0.95, alpha_family) != largest_below(n_made, 0.95, alpha_supplementary)
})
expect("the verdicts name every part of the rules with its number of rates",
       identical(base$verdicts$rates[1:9], c(448L, 448L, 1428L, 168L, 1904L, 992L, 1904L, 992L, 8284L - 448L)) &&
         identical(base$verdicts$rates[12:13], c(1596L, 2896L)))
expect("the scenario table and the warnings are written", nrow(base$scenarios) == 136L && setequal(base$warnings$source, c("agreement checks", "methods")) &&
         sum(base$warnings$replications) == 136L * n_made)
# The made-up run has one warning in each replication: the methods' in the
# odd ones and the agreement checks' in the even ones.
expect("warnings.csv of the made-up run, whole", {
  made_up <- "made up for tools/sim/merge-test.R"
  half <- rep(c(64, 48, 8, 8, 4, 4) * n_made / 2, each = 2L)
  identical(base$warnings, data.frame(level = rep(c("main", "main", "A", "A", "B", "C"), each = 2L), k = rep(c(2L, 3L, 2L, 3L, 2L, 4L), each = 2L),
                                      source = c("methods", "agreement checks"), class = c("made_up_warning", agreement_warning_class),
                                      message = c(made_up, paste("agreement check 2: made_up_warning:", made_up)), replications = as.integer(half),
                                      warnings = half, stringsAsFactors = FALSE))
})
expect("agreement.csv counts the scenarios, replications, and values of every comparison", {
  y <- base$agreement
  n <- c(`main 2` = 64, `main 3` = 48, `A 2` = 8, `A 3` = 8, `B 2` = 4, `C 4` = 4)[paste(y$level, y$k)]
  # 50 per group has more than 200 participants, and only the main grid has it.
  large <- c(`main 2` = 16, `main 3` = 16)[paste(y$level, y$k)]
  large[is.na(large)] <- 0
  reps <- ifelse(y$check == "2", 5 * n - 3 * large, ifelse(y$check == "3", 20 * n, 50 * n))
  each <- unlist(lapply(c(2L, 3L, 2L, 3L, 2L, 4L), item_counts))
  nrow(y) == 6L * nrow(agreement_items) && near(y$scenarios, n) && near(y$replications, reps) && near(y$values, reps * each) && all(y$detail == "")
})
expect("every row of a table has the factors of its scenario", all(vapply(c("performance", "decisions", "supplementary"), function(name) {
  y <- base[[name]]
  all(vapply(names(scenarios), function(f) identical(y[[f]], scenarios[[f]][y$scenario]), TRUE))
}, TRUE)) && identical(base$scenarios, scenarios))
expect("a rate has the same numbers in decisions.csv and supplementary.csv as in performance.csv", all(vapply(c("decisions", "supplementary"), function(name) {
  y <- base[[name]]
  i <- match(key_of(y), key_of(perf))
  !anyNA(i) && all(vapply(c("estimate", "mcse", "count", "n_success"), function(n) identical(y[[n]], perf[[n]][i]), TRUE))
}, TRUE)))
# Every rate of the made-up run is known: 2 of 60 omnibus tests, and 59 of
# 60 intervals.
expect("the rates of the made-up run", all(perf$count[perf$measure == "type1_omnibus"] == 2) && all(perf$count[perf$measure == "coverage"] == 59) &&
         all(perf$count[perf$measure == "fwer_holm_pretest"] == 2) && all(abs(perf$estimate[perf$measure == "bias"]) < 1e-12))
expect("the patterns compare each group with 5% of its rates", {
  y <- base$patterns
  all_of <- y[y$by == "all", ]
  near(all_of$expected, 0.05 * all_of$rates) && sum(all_of$rates) == nrow(dec) && all(y$flagged == 0L) &&
    setequal(y$by, c("all", "treatments", "group size", "test or contrast", "spread"))
})
expect("and by the factors that amendment 2 names, with every rate counted once by each", {
  y <- base$patterns
  s <- scenarios[dec$scenario, ]
  want <- list(treatments = as.character(s$k), `group size` = s$n, `test or contrast` = dec$contrast, spread = s$spread)
  setequal(want$spread, c("equal", "unequal")) && all(vapply(names(want), function(f) {
    counts <- tapply(y$rates[y$by == f], y$value[y$by == f], sum)
    theirs <- table(want[[f]])
    setequal(names(counts), names(theirs)) && all(counts[names(theirs)] == theirs)
  }, TRUE))
})
# A rejection in the first `reps` replications of the made-up run.
reject_all <- function(run, scenario, method, test, contrast, value = 1e-9, reps = n_made) {
  l <- layout_of(scenarios[scenario, ])
  hit <- l$row[l$method == method & l$test == test & l$contrast == contrast]
  run$results$p_value[run$results$scenario == scenario & run$results$row %in% hit & run$results$rep <= reps] <- value
  run
}
expect_only <- function(x, scenario, method, test, contrast) {
  i <- x$decisions$verdict != "passes"
  sum(i) >= 1L && all(x$decisions$scenario[i] == scenario & x$decisions$method[i] == method & x$decisions$test[i] == test & x$decisions$contrast[i] == contrast)
}
first3 <- which(scenarios$k == 3L & scenarios$n == "10" & scenarios$effects == "S0")[1]
one <- summarize_run(reject_all(run, first3, "M1", "AHT-I", "Condition | pretested"), "study")
expect("a planted material failure of AHT-I alone: AHT-G ships, and AHT-I's failure leads to nothing",
       expect_only(one, first3, "M1", "AHT-I", "Condition | pretested") && one$selection$test[one$selection$ships] == "AHT-G" &&
         one$decisions$consequence[one$decisions$verdict != "passes"] == "none: the test does not ship" &&
         grepl("^no warning", one$verdicts$verdict[one$verdicts$rule == "small-cell warning"]))
expect("and levels A to C mark AHT-G and the HC3 contrasts as the shipped analysis",
       sum(one$supplementary$shipped) == 1224L && setequal(one$supplementary$test[one$supplementary$shipped], c("AHT-G", "HC3")) &&
         setequal(base$supplementary$test[base$supplementary$shipped], c("AHT-I", "HC3")))
both <- summarize_run(reject_all(reject_all(run, first3, "M1", "AHT-I", "Condition | pretested"), first3, "M1", "AHT-G", "Condition | pretested"), "study")
expect("planted in both: AHT-I ships with a warning from three treatments and below 25 per group",
       both$selection$test[both$selection$ships] == "AHT-I" && setequal(both$decisions$consequence, c("", "stated limit and classed warning", "none: the test does not ship")) &&
         grepl("3 or more treatments and any group below 25", both$verdicts$verdict[both$verdicts$rule == "small-cell warning"]))
unpretested <- summarize_run(reject_all(run, first3, "M2", "AHT-I", "Condition | unpretested"), "study")
expect("the copy of an unpretested-only rate in M2 is reported and not judged", all(unpretested$decisions$verdict == "passes") &&
         max(unpretested$performance$estimate[unpretested$performance$measure == "type1_omnibus" & unpretested$performance$method == "M2"]) == 1)
missed <- run
l3 <- layout_of(scenarios[first3, ])
hit <- l3$row[l3$method == "M2" & l3$test == "BM" & l3$contrast == "Treatment | pretested" & l3$comparison == "T1 vs Control"]
missed$results$covered[missed$results$scenario == first3 & missed$results$row %in% hit] <- 0L
missed <- summarize_run(missed, "study")
expect("a planted failure of a BM interval changes the BM verdict alone",
       expect_only(missed, first3, "M2", "BM", "Treatment | pretested") && missed$verdicts$verdict[13] == "fails materially" && missed$verdicts$verdict[9] == "passes")
shifted <- run
i <- shifted$results$scenario == first3 & shifted$results$row %in% l3$row[l3$method == "M1" & l3$contrast == "Pretest main effect"]
shifted$results$estimate[i] <- shifted$results$estimate[i] + 1
shifted <- summarize_run(shifted, "study")
expect("a planted bias is a defect", expect_only(shifted, first3, "M1", "estimate", "Pretest main effect") &&
         shifted$decisions$consequence[shifted$decisions$verdict != "passes"] == "defect" && grepl("defect", shifted$verdicts$verdict[8]))
# Two limits that add no warning, in one run: no interval of a contrast holds
# its true value at the sizes of Mai et al., nor of another with 50 per group.
miss_all <- function(run, scenario, method, contrast, comparison) {
  l <- layout_of(scenarios[scenario, ])
  hit <- l$row[l$method == method & l$test == "HC3" & l$contrast == contrast & l$comparison == comparison]
  run$results$covered[run$results$scenario == scenario & run$results$row %in% hit] <- 0L
  run
}
at_mai <- which(scenarios$level == "main" & scenarios$n == "mai")[1]
at_50 <- which(scenarios$k == 3L & scenarios$n == "50")[1]
two <- summarize_run(miss_all(miss_all(run, at_mai, "M1", "Treatment | pretested", "T1 vs Control"), at_50, "M2", "Pretest x Treatment", "T2 vs Control"), "study")
expect("planted material failures at the sizes of Mai et al. and with 50 per group: two stated limits and no warning, in both tables", {
  y <- two$decisions[two$decisions$verdict != "passes", ]
  identical(y$scenario, c(at_mai, at_50)) && all(y$verdict == "fails materially") &&
    identical(y$consequence, c("stated limit that names unequal group sizes",
                               "stated limit without a warning; its cause is investigated, and an amendment considers the BM contrasts")) &&
    identical(two$verdicts$verdict[two$verdicts$rule == "small-cell warning"], paste0(
      "no warning: the material failures are at the sizes of Mai et al. (2020), a stated limit that names unequal group sizes, ",
      "and with 50 per group, a stated limit whose cause is investigated; for the contrasts, an amendment considers the BM contrasts"))
})
# The same for every set of sizes, planted in the decisions themselves, and
# for each kind of rate that can raise the warning. The two tables must tell
# the same story.
kinds <- list(omnibus = dec$test == "AHT-I", family = dec$test == "HC3" & dec$rule == 1L, interval = dec$test == "HC3" & dec$rule == 2L)
size_sets <- unlist(lapply(1:4, function(m) utils::combn(c("10", "25", "50", "mai"), m, simplify = FALSE)), recursive = FALSE)
tell <- function(kind, sizes) {
  x <- dec
  i <- vapply(sizes, function(n) which(kinds[[kind]] & x$n == n)[1L], 0L)
  x$fails <- x$material <- seq_len(nrow(x)) %in% i
  y <- verdict_table(x, base$selection, "AHT-I", base$supplementary, base$agreement)$table
  list(verdict = y$verdict[y$rule == "small-cell warning"], consequence = unname(consequences(x, "AHT-I")[i]))
}
expect("the verdict on the warning and the consequences agree for every set of sizes, for omnibus tests, Holm families, and intervals",
       length(size_sets) == 15L && all(vapply(names(kinds), function(kind) all(vapply(size_sets, function(sizes) {
         x <- tell(kind, sizes)
         warned <- any(c("10", "25") %in% sizes)
         bm <- if (kind == "omnibus") "" else ", and an amendment considers the BM contrasts"
         want <- c(`10` = "stated limit and classed warning", `25` = "stated limit and classed warning",
                   `50` = paste0("stated limit without a warning; its cause is investigated", bm),
                   mai = if (warned) "stated limit and classed warning" else "stated limit that names unequal group sizes")
         says <- function(pattern) grepl(pattern, x$verdict)
         identical(x$consequence, unname(want[sizes])) && says("^a warning") == warned && says("^no warning: the material failures are") != warned &&
           says("unequal group sizes") == ("mai" %in% sizes && !warned) && says("50 per group") == ("50" %in% sizes) &&
           says("considers the BM contrasts") == ("50" %in% sizes && kind != "omnibus")
       }, TRUE)), TRUE)))
# In one more run, three rates between the limits: 60 of 60 and 12 of 60
# rejections in level A, of which the second would not be material in the
# main grid, and 7 of 60 in the main grid, which passes rule 1 and is above
# the unadjusted .05.
unequal <- which(scenarios$k == 3L & scenarios$n == "10" & scenarios$effects == "S0" & scenarios$spread == "unequal")[1]
level_A <- reject_all(run, 113L, "M1", "AHT-I", "Condition | pretested")
level_A <- reject_all(level_A, 114L, "M2", "AHT-I", "Condition | pretested", reps = 12L)
level_A <- summarize_run(reject_all(level_A, unequal, "M1", "AHT-I", "Condition | unpretested", reps = 7L), "study")
expect("planted failures in level A are flagged, material or not, and not judged",
       all(level_A$decisions$verdict == "passes") && identical(level_A$supplementary$scenario[level_A$supplementary$flagged], c(113L, 114L)) &&
         identical(level_A$supplementary$count[level_A$supplementary$flagged], c(60, 12)) &&
         12 >= smallest_above(n_made, 0.05, alpha_supplementary) && 12 < smallest_above(n_made, 0.075, alpha_supplementary) &&
         sum(level_A$`supplementary-ranges`$flagged) == 2L && grepl("^2 flagged", level_A$verdicts$verdict[level_A$verdicts$rule == "levels A, B, and C"]))
expect("the patterns count a rate above the unadjusted .05 that passes its rule, once for each factor", {
  y <- level_A$patterns[level_A$patterns$flagged > 0L, ]
  identical(smallest_above(n_made, 0.05, 0.05), 7) && all(y$flagged == 1L) && all(y$applies_to == "omnibus tests, AHT-I") &&
    identical(stats::setNames(y$value, y$by), c(all = "all", treatments = "3", `group size` = "10", `test or contrast` = "Condition | unpretested", spread = "unequal"))
})
defect <- run
defect$agreement$difference[defect$agreement$scenario == 9L][1] <- 1e-6
defect <- summarize_run(defect, "study")
expect("a failed agreement check in a study run is reported as a defect, with the measures",
       sum(!defect$agreement$passed) == 1L && grepl("a defect", defect$verdicts$verdict[defect$verdicts$rule == "agreement checks"]) && nrow(defect$performance) == nrow(perf) &&
         defect$`run-information`$value[defect$`run-information`$item == "agreement_checks"] == "failed: see agreement.csv")
expect("no table's name is one that the harness reserves", !any(names(base) %in% sim_reserved_names) && all(grepl("^[a-z0-9][a-z0-9_-]*$", names(base))))

cat(sprintf("%d tests, %d failed\n", n_tests, length(test_failures)))
if (length(test_failures)) {
  cat(paste0("  FAILED: ", test_failures), sep = "\n")
  quit(save = "no", status = 1L)
}
