# Summaries for the second issue #45 simulation (several treatments): the
# agreement checks, and, in the study run only, the performance measures
# with their Monte Carlo standard errors (MCSEs), every checked rate with
# its p-values and verdict, the choice of the omnibus test, the consequences
# of each outcome, the supplementary levels, the patterns, the warnings, the
# scenario table, and the study's part of run-information.csv.
#
# Sourced by ngroup-simulation-2.R, whose constants, scenario table, layouts,
# and true values it uses; it defines constants and functions only. It is
# base R, because the harness does not load the package in its summary stage
# (tools/sim/contract.R).
#
# What may be reported depends on the run's purpose (amendment 2, "Run";
# amendment 3, "A timing gate"). In code-testing runs (purpose "test", which
# includes the smoke mode of tools/check-validation-scripts.R) and in the
# timing gate, summarize_ngroup() computes the agreement checks and the run
# information only, and stops if a check failed: no performance measure and
# no decision.
#
# The rules are those of amendment 2 on issue #45, "Decision rules". Every
# rate that they check is listed first, from the scenario table and the true
# values (rate_index()), and only then looked up among the measures, so that
# a rate that was not computed is seen, and counts as failed.
#
# Sources (APA 7):
# Bradley, J. V. (1978). Robustness? British Journal of Mathematical and
#   Statistical Psychology, 31(2), 144-152.
#   https://doi.org/10.1111/j.2044-8317.1978.tb00581.x
# Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#   Scandinavian Journal of Statistics, 6(2), 65-70.
#   https://www.jstor.org/stable/4615733
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086

# ---- Constants of the rules (amendment 2, "Decision rules") --------------------------------

# Every agreement check: "All comparisons must agree within 10^-8."
agreement_tolerance <- 1e-8
# One Bonferroni family over every rate that rules 1 to 3 check in the main
# grid. The summary recounts both numbers from the scenario table and stops
# if either differs.
family_C <- 8284L
family_counts <- c(`1` = 2492L, `2` = 2896L, `3` = 2896L)
alpha_family <- 0.05 / family_C
# The same rules applied to the BM contrasts, with a verdict of their own.
bm_counts <- c(`1` = 1596L, `2` = 2896L)
# The rates of the shipped analysis in levels A, B, and C, which are flagged
# at their own level and never judged.
supplementary_C <- 1224L
alpha_supplementary <- 0.05 / supplementary_C
# The first protocol adjusted rule 1 over its own 2,128 rates.
first_protocol_level <- 0.05 / 2128
# The nominal and the material limits (Bradley's, 1978, liberal criterion),
# and the limits of marked conservatism.
rates_error <- c(nominal = 0.05, material = 0.075, conservative = 0.025)
rates_coverage <- c(nominal = 0.95, material = 0.925, conservative = 0.975)

# One-sided exact binomial p-values: of "the rate is at most `rate`" for
# `count` or more in n, and of "the rate is at least `rate`" for `count` or
# fewer.
p_above <- function(count, n, rate) stats::pbinom(count - 1, n, rate, lower.tail = FALSE)
p_below <- function(count, n, rate) stats::pbinom(count, n, rate)
# The smallest count that p_above() puts below `level`, and the largest that
# p_below() puts below it.
smallest_above <- function(n, rate, level) stats::qbinom(level, n, rate, lower.tail = FALSE) + 1
largest_below <- function(n, rate, level) stats::qbinom(level, n, rate) - 1
# The limit of |z| of a two-sided z test.
z_limit <- function(level) stats::qnorm(level / 2, lower.tail = FALSE)

# Rows collected as lists of columns, each recycled to its row's longest,
# and bound once: a summary has tens of thousands of short pieces, for which
# data.frame() and rbind() are slow.
row_collector <- function() {
  pieces <- list()
  list(add = function(...) pieces[[length(pieces) + 1L]] <<- list(...),
       bind = function() {
         n <- vapply(pieces, function(x) max(lengths(x)), 0L)
         columns <- names(pieces[[1L]])
         out <- lapply(stats::setNames(columns, columns), function(column) {
           unlist(lapply(seq_along(pieces), function(i) rep_len(pieces[[i]][[column]], n[i])), use.names = FALSE)
         })
         data.frame(out, stringsAsFactors = FALSE)
       })
}

# ---- Reading the results ---------------------------------------------------------------------

# The number of replications, from the number of rows: the harness has
# already checked that every task has the plan's rows.
count_reps <- function(results, sc) {
  per_rep <- sum(vapply(seq_len(nrow(sc)), function(j) rows_per_rep(sc[j, , drop = FALSE]), 0L))
  reps <- if (is.null(results)) 0 else nrow(results) / per_rep
  if (reps < 1 || reps != round(reps)) stop("The results do not hold the same number of replications of every scenario.", call. = FALSE)
  as.integer(reps)
}

# One scenario's values as matrices with a row for each row of the layout
# and a column for each replication. The results are in the order of
# scenario and replication (tools/sim/contract.R); the block is read only if
# it holds this scenario's replications 1 to `reps`, each with the layout's
# rows in order. One scenario at a time keeps the memory small: a run has
# about 97 million rows.
scenario_values <- function(results, before, s, reps) {
  m <- rows_per_rep(s)
  i <- before + seq_len(m * reps)
  if (!all(results$scenario[i] == s$scenario) || !all(results$rep[i] == rep(seq_len(reps), each = m)) ||
      !all(results$row[i] == rep.int(seq_len(m), reps))) {
    stop("Scenario ", s$scenario, " does not have the rows of its layout for replications 1 to ", reps, ".", call. = FALSE)
  }
  v <- lapply(c(estimate = "estimate", std_error = "std_error", p_value = "p_value", covered = "covered", df = "df"),
              function(column) matrix(results[[column]][i], m))
  contrast <- layout_of(s)$kind != "omnibus"
  # replicate_ngroup() stops at a value that is not finite, so one here
  # means that the files are damaged.
  finite <- all(is.finite(v$estimate)) && all(is.finite(v$p_value)) && all(is.finite(v$df)) &&
    all(is.finite(v$std_error[contrast, ])) && all(v$covered[contrast, ] %in% 0:1)
  if (!finite) stop("Scenario ", s$scenario, " holds a value that is not finite.", call. = FALSE)
  v
}

# ---- Agreement ---------------------------------------------------------------------------------

# The number of values that a comparison covers with k treatments.
item_counts <- function(k) {
  pairs <- k * (k + 1) / 2
  effects <- ifelse(grepl("contrasts = \"control\"", agreement_items$against, fixed = TRUE), 4 * k, 4 * pairs) + k + 2
  as.integer(ifelse(agreement_items$table == "effects", effects, ifelse(agreement_items$check == "3", 2, 4)))
}

# agreement.csv: every comparison, over the scenarios of a level with the
# same number of treatments, with the largest absolute difference and its
# scenario. A comparison fails if a difference exceeds the tolerance or is
# not finite, or if it was not made on exactly the replications that
# amendment 2 names, with all its values.
agreement_summary <- function(agreement, sc, reps) {
  sizes <- vapply(seq_len(nrow(sc)), function(j) sum(cell_sizes(sc$k[j], sc$n[j])), 0L)
  where <- split(seq_len(NROW(agreement)), factor(agreement$scenario, sc$scenario))
  n_items <- nrow(agreement_items)
  per_scenario <- lapply(seq_len(nrow(sc)), function(j) {
    x <- lapply(agreement[c("rep", "item", "compared", "difference")], `[`, where[[j]])
    needed <- pmin(item_reps(sizes[j]), reps)
    values <- item_counts(sc$k[j])
    planned <- !duplicated(x$rep * n_items + x$item) & x$rep >= 1L & x$rep <= needed[x$item] & x$compared == values[x$item]
    made <- tabulate(x$item[planned], n_items) == needed & tabulate(x$item, n_items) == needed
    # The largest difference of each comparison; a missing one, or none, is
    # infinite.
    x$difference[is.na(x$difference)] <- Inf
    o <- order(x$item, x$difference)
    last <- cumsum(tabulate(x$item, n_items))
    worst <- ifelse(tabulate(x$item, n_items) > 0L, x$difference[o][pmax(last, 1L)], Inf)
    data.frame(agreement_items["item"], scenario = sc$scenario[j], level = sc$level[j], k = sc$k[j], replications = needed,
               compared = needed * values, made = made, difference = worst)
  })
  x <- do.call(rbind, per_scenario)
  groups <- unique(sc[c("level", "k")])
  out <- do.call(rbind, lapply(seq_len(nrow(groups)), function(g) {
    y <- x[x$level == groups$level[g] & x$k == groups$k[g], , drop = FALSE]
    at <- split(seq_len(nrow(y)), y$item)
    one <- function(f, kind) unname(vapply(at, f, kind))
    data.frame(level = groups$level[g], k = groups$k[g], agreement_items[c("check", "method", "against", "table", "quantity")],
               scenarios = lengths(at, use.names = FALSE), replications = one(function(i) sum(y$replications[i]), 0),
               values = one(function(i) sum(y$compared[i]), 0),
               largest_difference = one(function(i) max(y$difference[i]), 0),
               in_scenario = one(function(i) y$scenario[i][which.max(y$difference[i])], 0L), tolerance = agreement_tolerance,
               passed = one(function(i) all(y$made[i]) && max(y$difference[i]) <= agreement_tolerance, TRUE),
               detail = one(function(i) {
                 if (all(y$made[i])) "" else paste("not made as planned in scenario", y$scenario[i][!y$made[i]][1L])
               }, ""), stringsAsFactors = FALSE)
  }))
  rownames(out) <- NULL
  out
}

# The preflight ran before any task; its ten checks (preflight_ngroup())
# must all be there and have passed.
preflight_checks <- 10L
check_preflight <- function(preflight) {
  if (is.null(preflight) || nrow(preflight) != preflight_checks || !all(as.logical(preflight$passed) %in% TRUE)) {
    stop("The preflight does not have its ", preflight_checks, " checks, or one failed.", call. = FALSE)
  }
}

# ---- What the rules check ------------------------------------------------------------------------

# The four contrasts, in the fits where they are counted: the unpretested
# groups are fitted identically in M1 and M2, so what uses only them is
# judged in M1 alone (amendment 2, "Counted once").
counted_contrasts <- function(method) {
  if (method == "M1") contrasts_treatment else setdiff(contrasts_treatment, "Treatment | unpretested")
}
is_null <- function(truth) abs(truth) < 1e-12

# Every rate that rules 1 to 3 check in a scenario: for each fit, the
# omnibus tests whose null hypothesis holds, the Holm families with at least
# one true null hypothesis (each treatment against the control, all pairs,
# and the treatments' pretest effects), the coverage of each treatment's
# contrasts with the control and of each pretest effect, and their bias. A
# rate's `test` is the omnibus test, or the covariance set of a contrast.
rate_index <- function(s, omnibus = c("AHT-I", "AHT-G"), sets = c("HC3", "BM")) {
  rows <- contrast_rows(s$k)
  null <- is_null(truths[[s$scenario]])
  versus <- rows$b %in% 0L
  treated <- rows$contrast == "Pretest effect | treated"
  out <- row_collector()
  add <- function(rule, method, test, measure, contrast, comparison = "") {
    out$add(scenario = s$scenario, rule = rule, method = method, test = test, measure = measure, contrast = contrast, comparison = comparison)
  }
  for (m in c("M1", "M2")) {
    counted <- counted_contrasts(m)
    for (x in counted) {
      i <- rows$contrast == x
      if (all(null[i & versus])) for (test in omnibus) add(1L, m, test, "type1_omnibus", tests_omnibus[match(x, contrasts_treatment)])
      for (set in sets) {
        if (any(null[i & versus])) add(1L, m, set, "fwer_holm_control", x)
        if (any(null[i])) add(1L, m, set, "fwer_holm_pairwise", x)
      }
    }
    if (any(null[treated])) for (set in sets) add(1L, m, set, "fwer_holm_pretest", "Pretest effect | treated")
    i <- which((rows$contrast %in% counted & versus) | rows$kind == "pretest")
    for (set in sets) add(2L, m, set, "coverage", rows$contrast[i], rows$comparison[i])
    if ("HC3" %in% sets) add(3L, m, "estimate", "bias", rows$contrast[i], rows$comparison[i])
  }
  out$bind()
}

# The rates of the main grid, and whether each belongs to the family of
# 8,284 or to the separate verdict on the BM contrasts. It stops unless the
# counts are those of amendment 2.
judged_rates <- function(sc = scenarios) {
  main <- which(sc$level == "main")
  out <- do.call(rbind, lapply(main, function(j) rate_index(sc[j, , drop = FALSE])))
  out$role <- ifelse(out$test == "BM", "BM verdict", "family")
  found <- table(factor(out$rule, 1:3), factor(out$role, c("family", "BM verdict")))
  if (sum(found[, 1L]) != family_C || !all(found[, 1L] == family_counts) || !all(found[1:2, 2L] == bm_counts)) {
    stop("The rules check ", sum(found[, 1L]), " rates (", paste(found[, 1L], collapse = ", "), "), not amendment 2's 8,284 (",
         "2,492, 2,896, and 2,896), or the BM contrasts have other counts than 1,596 and 2,896.", call. = FALSE)
  }
  out
}

# The rates of levels A, B, and C: every omnibus test, and the familywise
# error and coverage of both sets of contrasts. `shipped` marks those of the
# shipped analysis, which must be 1,224.
supplementary_rates <- function(shipped, sc = scenarios) {
  levels <- which(sc$level != "main")
  out <- do.call(rbind, lapply(levels, function(j) {
    x <- rate_index(sc[j, , drop = FALSE], omnibus = c("current", "AHT-I", "AHT-G", "WJ"))
    x[x$rule != 3L & !(x$test == "WJ" & x$method == "M1"), , drop = FALSE]
  }))
  out$shipped <- out$test %in% c(shipped, "HC3")
  if (sum(out$shipped) != supplementary_C) {
    stop("The shipped analysis has ", sum(out$shipped), " rates in levels A, B, and C, not amendment 2's 1,224.", call. = FALSE)
  }
  out
}

# ---- Performance measures -----------------------------------------------------------------------

# Holm's (1979) procedure in every column of a matrix of p-values: TRUE
# where the adjusted p-value is below alpha.
holm_rejects <- function(p) {
  m <- nrow(p)
  o <- order(rep(seq_len(ncol(p)), each = m), p)
  adjusted <- matrix(p[o], m) * (m:1)
  for (i in seq_len(m)[-1L]) adjusted[i, ] <- pmax(adjusted[i, ], adjusted[i - 1L, ])
  out <- matrix(FALSE, m, ncol(p))
  out[o] <- adjusted < alpha
  out
}

# Every measure of one scenario (the protocol and amendment 2, "Performance
# measures"), with its MCSE (Morris et al., 2019), and a note where the MCSE
# is 0. `count` is the number of rejections or coverages. [Reading] As in the
# first study's files, the mean model standard error is given too, although
# the posted lists do not name it. Bias and the empirical standard error are
# the same for every covariance set, so their `test` is "estimate"; M3 has
# the estimates of M2.
scenario_measures <- function(s, v) {
  lay <- layout_of(s)
  R <- ncol(v$p_value)
  truth <- truths[[s$scenario]]
  rows <- contrast_rows(s$k)
  null <- is_null(truth)
  m <- nrow(rows)
  reject <- v$p_value < alpha
  out <- row_collector()
  add <- function(method, test, measure, contrast, comparison, estimate, mcse, note = "", count = NA_real_, true_value = NA_real_) {
    out$add(scenario = s$scenario, method = method, test = test, measure = measure, contrast = contrast, comparison = comparison,
            true_value = true_value, estimate = estimate, mcse = mcse, mcse_note = note, count = count, n_success = R)
  }
  # A share of the replications, whose MCSE is 0 only at 0 and at 1.
  share <- function(method, test, measure, contrast, comparison, count, event, true_value = NA_real_) {
    p <- count / R
    note <- ifelse(count == 0, paste0("no replication ", event, "; MCSE 0"),
                   ifelse(count == R, paste0("all ", R, " replications ", event, "; MCSE 0"), ""))
    add(method, test, measure, contrast, comparison, p, sqrt(p * (1 - p) / R), note, count, true_value)
  }
  row_sd <- function(x) sqrt(rowSums((x - rowMeans(x))^2) / (R - 1))
  start <- which(!duplicated(lay[c("method", "test")]) & lay$kind != "omnibus")
  for (first in start) {
    i <- first + seq_len(m) - 1L
    method <- lay$method[first]
    set <- lay$test[first]
    if (set == "HC3") {
      est <- v$estimate[i, , drop = FALSE]
      emp <- row_sd(est)
      add(method, "estimate", "bias", rows$contrast, rows$comparison, rowMeans(est) - truth, emp / sqrt(R), true_value = truth)
      add(method, "estimate", "empirical_se", rows$contrast, rows$comparison, emp, emp / sqrt(2 * (R - 1)), true_value = truth)
    }
    se <- v$std_error[i, , drop = FALSE]
    add(method, set, "model_se", rows$contrast, rows$comparison, rowMeans(se), row_sd(se) / sqrt(R), true_value = truth)
    share(method, set, "coverage", rows$contrast, rows$comparison, rowSums(v$covered[i, , drop = FALSE]),
          "had the true value in the interval", truth)
    if (any(null)) {
      share(method, set, "type1_unadjusted", rows$contrast[null], rows$comparison[null], rowSums(reject[i[null], , drop = FALSE]),
            "rejected", 0)
    }
    # The familywise error rate: the share of replications in which Holm's
    # procedure rejects at least one true null hypothesis of the family.
    family <- function(measure, contrast, member) {
      if (!any(null[member])) return(invisible())
      wrong <- holm_rejects(v$p_value[i[member], , drop = FALSE])[null[member], , drop = FALSE]
      share(method, set, measure, contrast, "", sum(colSums(wrong) > 0), "rejected", 0)
    }
    for (x in contrasts_treatment) {
      family("fwer_holm_control", x, which(rows$contrast == x & rows$b %in% 0L))
      family("fwer_holm_pairwise", x, which(rows$contrast == x))
    }
    family("fwer_holm_pretest", "Pretest effect | treated", which(rows$contrast == "Pretest effect | treated"))
  }
  null_omnibus <- vapply(contrasts_treatment, function(x) all(null[rows$contrast == x & rows$b %in% 0L]), TRUE)
  o <- lay[lay$kind == "omnibus", , drop = FALSE]
  holds <- null_omnibus[match(o$contrast, tests_omnibus)]
  share(o$method, o$test, ifelse(holds, "type1_omnibus", "power_omnibus"), o$contrast, "", rowSums(reject[o$row, , drop = FALSE]), "rejected",
        ifelse(holds, 0, NA_real_))
  # The mean denominator degrees of freedom of the two candidates. Without
  # the pretest AHT-I's depend on the group sizes alone.
  a <- o[o$test %in% c("AHT-I", "AHT-G"), , drop = FALSE]
  df <- v$df[a$row, , drop = FALSE]
  fixed <- apply(df, 1L, function(x) diff(range(x)) <= 1e-9 * abs(x[1L]))
  add(a$method, a$test, "mean_df2", a$contrast, "", rowMeans(df), ifelse(fixed, 0, row_sd(df) / sqrt(R)),
      ifelse(fixed, "the same in every replication, because it depends on the design alone; MCSE 0", ""))
  # AHT-I minus AHT-G, with a standard error from the paired replications.
  for (method in c("M1", "M2")) {
    x <- o[o$method == method & holds, , drop = FALSE]
    I <- x$row[x$test == "AHT-I"]
    if (!length(I)) next
    d <- reject[I, , drop = FALSE] - reject[x$row[x$test == "AHT-G"], , drop = FALSE]
    mcse <- row_sd(d) / sqrt(R)
    add(method, "AHT-I minus AHT-G", "type1_difference", lay$contrast[I], "", rowMeans(d), mcse,
        ifelse(mcse > 0, "", ifelse(rowSums(d != 0) == 0, "the two tests agree in every replication; MCSE 0",
                                    "the two tests differ in every replication; MCSE 0")))
  }
  out$bind()
}

# ---- The verdicts ---------------------------------------------------------------------------------

rate_key <- c("scenario", "method", "test", "measure", "contrast", "comparison")
key_of <- function(x) do.call(paste, c(unname(as.list(x[rate_key])), sep = "\r"))

# The measured value of each listed rate, and its tests at `level`. Rule 1
# and rule 2 are one-sided exact binomial tests; a failure is material if
# the same test against the material limit is also below the level. Rule 3 is
# a two-sided z test of the bias over its MCSE, at p < `level` and not at
# the rounded |z| > 4.53 of the posted table. `threshold` is the count, or
# the |z|, at which the rule fails. [Reading] A rate that is not among the
# measures "counts as failed" (amendment 2), and is taken as material here,
# the more cautious of the two readings.
judge_rates <- function(index, perf, level) {
  at <- match(key_of(index), key_of(perf))
  out <- data.frame(index, estimate = perf$estimate[at], mcse = perf$mcse[at], count = perf$count[at],
                    n_success = perf$n_success[at], stringsAsFactors = FALSE)
  error <- out$rule == 1L
  coverage <- out$rule == 2L
  bias <- out$rule == 3L
  z <- ifelse(bias, out$estimate / out$mcse, NA_real_)
  tested <- function(limit) {
    ifelse(error, p_above(out$count, out$n_success, rates_error[[limit]]),
           ifelse(coverage, p_below(out$count, out$n_success, rates_coverage[[limit]]), NA_real_))
  }
  threshold <- function(limit) {
    ifelse(error, smallest_above(out$n_success, rates_error[[limit]], level),
           ifelse(coverage, largest_below(out$n_success, rates_coverage[[limit]], level), NA_real_))
  }
  out$z <- z
  out$p_value <- ifelse(bias, 2 * stats::pnorm(-abs(z)), tested("nominal"))
  out$p_material <- tested("material")
  out$threshold <- ifelse(bias, z_limit(level), threshold("nominal"))
  out$threshold_material <- threshold("material")
  computed <- is.finite(out$p_value)
  out$fails <- !computed | out$p_value < level
  out$material <- !computed | (out$fails & !bias & (out$p_material < level) %in% TRUE)
  # Marked conservatism: omnibus tests and intervals only.
  out$conservative <- (out$measure == "type1_omnibus" & p_below(out$count, out$n_success, rates_error[["conservative"]]) < level) %in% TRUE |
    (coverage & p_above(out$count, out$n_success, rates_coverage[["conservative"]]) < level) %in% TRUE
  out$verdict <- ifelse(!computed, "fails: not computed", ifelse(out$material, "fails materially", ifelse(out$fails, "fails", "passes")))
  # Rule 1's rates against the first protocol's threshold.
  first <- error & computed & out$count >= smallest_above(out$n_success, rates_error[["nominal"]], first_protocol_level)
  out$first_protocol <- ifelse(!first, "", ifelse(out$fails, "fails the first protocol's threshold and this one's",
                                                  "fails the first protocol's threshold only"))
  out
}

# Which omnibus test ships (amendment 2): AHT-I, unless it has a material
# failure of rule 1 and AHT-G has none.
choose_test <- function(decisions) {
  candidates <- c("AHT-I", "AHT-G")
  x <- decisions[decisions$rule == 1L & decisions$measure == "type1_omnibus", , drop = FALSE]
  n <- function(what) vapply(candidates, function(t) sum(x[[what]][x$test == t]), 0)
  material <- n("material")
  ships <- if (material[["AHT-I"]] > 0 && material[["AHT-G"]] == 0) "AHT-G" else "AHT-I"
  why <- if (material[["AHT-I"]] == 0) "AHT-I has no material failure of rule 1"
         else if (ships == "AHT-G") "AHT-I has a material failure of rule 1 and AHT-G has none"
         else "both have material failures of rule 1: AHT-I ships with the consequences, and an amendment considers other tests"
  data.frame(test = candidates, rates = vapply(candidates, function(t) sum(x$test == t), 0L), failing = n("fails"),
             failing_materially = material, highest_rate = vapply(candidates, function(t) max(x$estimate[x$test == t]), 0),
             ships = candidates == ships, reason = ifelse(candidates == ships, why, ""), row.names = NULL, stringsAsFactors = FALSE)
}

# Whether a decision concerns the shipped analysis: the chosen omnibus test,
# the HC3 contrasts, and their estimates.
of_shipped <- function(x, shipped) x$role == "family" & x$test %in% c(shipped, "HC3", "estimate")

# The material failures of rules 1 and 2 in the shipped analysis, from which
# the warning and the consequences both follow.
shipped_material <- function(x, shipped) of_shipped(x, shipped) & x$material & x$rule != 3L

# Whether a material failure at the group size `n` raises the warning
# (amendment 2, "What each outcome leads to"). One with 50 per group "adds no
# warning", and one confined to the sizes of Mai et al. (2020) is a stated
# limit. [Reading] So failures at both, and at no other size, raise none.
raises_warning <- function(n) !n %in% c("50", "mai")

# For a contrast that fails materially with 50 per group, "the BM contrasts
# are then considered by amendment" (amendment 2). The HC3 contrasts are
# rule 1's Holm families and rule 2's intervals; an omnibus test is not one.
considers_bm <- function(x) x$n == "50" & x$test == "HC3"

# solomonR_small_cell_warning (amendment 2, "What each outcome leads to"),
# from the material failures of the shipped analysis. k* is the smallest
# number of treatments with one, and n* the smallest studied size at and
# above which there is none with equal groups. [Reading] If a size of 50
# fails, no studied size meets n*'s definition; the posted text adds no
# warning for that failure, so n* is then left to an amendment. n* is
# provisional in any case until sizes 15 and 20 have been run.
warning_rule <- function(material) {
  none <- list(k_star = NA_integer_, n_star = NA_integer_)
  if (!nrow(material)) return(c(none, verdict = "no warning: the shipped analysis has no material failure"))
  at_50 <- any(material$n == "50")
  bm <- if (any(considers_bm(material))) "; for the contrasts, an amendment considers the BM contrasts" else ""
  if (!any(raises_warning(material$n))) {
    mai <- if (any(material$n == "mai")) {
      paste(if (at_50) "at" else "confined to", "the sizes of Mai et al. (2020), a stated limit that names unequal group sizes")
    }
    limits <- c(mai, if (at_50) "with 50 per group, a stated limit whose cause is investigated")
    return(c(none, verdict = paste0("no warning: the material failures are ", paste(limits, collapse = ", and "), bm)))
  }
  k_star <- min(material$k)
  if (at_50) {
    return(list(k_star = k_star, n_star = NA_integer_,
                verdict = paste0("a warning, but n* is not defined, because 50 per group has a material failure too: an amendment decides", bm)))
  }
  n_star <- if (any(material$n == "25")) 50L else 25L
  list(k_star = k_star, n_star = n_star,
       verdict = paste0("a warning with ", k_star, " or more treatments and any group below ", n_star,
                        " analyzable participants, provisional until an amendment has added groups of 15 and 20"))
}

# What a failing rate leads to. A material failure at the sizes of Mai et al.
# (2020) is a stated limit of its own unless another one raises the warning
# (warning_rule()).
consequences <- function(decisions, shipped) {
  ours <- of_shipped(decisions, shipped)
  warned <- any(raises_warning(decisions$n[shipped_material(decisions, shipped)]))
  ifelse(!decisions$fails, "",
         ifelse(decisions$role == "BM verdict", ifelse(decisions$material, "an amendment decides, if #116 changes the default to the BM contrasts",
                                                       "a stated limit, if #116 changes the default to the BM contrasts"),
                ifelse(!ours, "none: the test does not ship",
                       ifelse(decisions$rule == 3L, "defect",
                              ifelse(!decisions$material, "stated limit",
                                     ifelse(decisions$n == "50",
                                            paste0("stated limit without a warning; its cause is investigated",
                                                   ifelse(considers_bm(decisions), ", and an amendment considers the BM contrasts", "")),
                                            ifelse(warned, "stated limit and classed warning",
                                                   "stated limit that names unequal group sizes")))))))
}

# The verdicts in one table: each rule and what it covers, the choice of the
# test, the warning, the BM contrasts, the supplementary levels, and the
# agreement checks.
verdict_table <- function(decisions, selection, shipped, supplementary, agreement) {
  row <- function(rule, applies_to, i, verdict = NULL, table = decisions) {
    x <- table[i, , drop = FALSE]
    if (is.null(verdict)) {
      verdict <- if (any(x$material)) "fails materially" else if (any(x$fails)) "fails" else "passes"
      if (identical(rule, "3") && any(x$fails)) verdict <- "fails: a defect until explained"
    }
    data.frame(rule = rule, applies_to = applies_to, rates = nrow(x), failing = sum(x$fails), failing_materially = sum(x$material),
               only_by_first_protocol = sum(x$first_protocol == "fails the first protocol's threshold only"),
               markedly_conservative = sum(x$conservative), verdict = verdict, stringsAsFactors = FALSE)
  }
  text <- function(rule, applies_to, verdict) {
    data.frame(rule = rule, applies_to = applies_to, rates = NA_integer_, failing = NA_integer_, failing_materially = NA_integer_,
               only_by_first_protocol = NA_integer_, markedly_conservative = NA_integer_, verdict = verdict, stringsAsFactors = FALSE)
  }
  d <- decisions
  fam <- d$role == "family"
  warn <- warning_rule(d[shipped_material(d, shipped), , drop = FALSE])
  flagged <- supplementary$shipped & supplementary$flagged
  out <- rbind(
    row("1", "omnibus tests, AHT-I", fam & d$test == "AHT-I"),
    row("1", "omnibus tests, AHT-G", fam & d$test == "AHT-G"),
    row("1", "Holm families of the HC3 treatment contrasts", fam & d$measure %in% c("fwer_holm_control", "fwer_holm_pairwise")),
    row("1", "Holm family of the treatments' pretest effects", fam & d$measure == "fwer_holm_pretest"),
    row("2", "HC3 intervals of the treatment contrasts", fam & d$rule == 2L & !d$contrast %in% contrasts_pretest),
    row("2", "HC3 intervals of the pretest effects", fam & d$rule == 2L & d$contrast %in% contrasts_pretest),
    row("3", "treatment contrasts", fam & d$rule == 3L & !d$contrast %in% contrasts_pretest),
    row("3", "pretest effects", fam & d$rule == 3L & d$contrast %in% contrasts_pretest),
    row("1 to 3", "the shipped analysis", of_shipped(d, shipped)),
    text("choice of the omnibus test", paste(selection$test, collapse = " or "),
         paste0(shipped, " ships: ", selection$reason[selection$ships])),
    text("small-cell warning", "the shipped analysis", warn$verdict),
    row("1", "BM contrasts: Holm families (separate verdict)", d$role == "BM verdict" & d$rule == 1L),
    row("2", "BM contrasts: intervals (separate verdict)", d$role == "BM verdict" & d$rule == 2L),
    text("levels A, B, and C", paste(sum(supplementary$shipped), "rates of the shipped analysis"),
         paste(sum(flagged), "flagged at .05/1,224; described, not judged")),
    text("agreement checks", paste(nrow(agreement), "comparisons"),
         if (all(agreement$passed)) "passed" else "failed: a defect; see agreement.csv"))
  rownames(out) <- NULL
  list(table = out, warning = warn)
}

# The supplementary levels (amendment 2, "Described, not judged"): a rate is
# flagged when the test of rule 1 or 2 has p < .05/1,224.
flag_supplementary <- function(index, perf) {
  x <- judge_rates(index, perf, alpha_supplementary)
  x$flagged <- x$fails
  x[c("scenario", "rule", "method", "test", "measure", "contrast", "comparison", "shipped", "estimate", "mcse", "count",
      "n_success", "p_value", "threshold", "flagged")]
}
# Their range by level, size, and spread, for each kind of rate.
supplementary_ranges <- function(x) {
  g <- x[c("level", "k", "n", "spread", "h", "test", "measure", "shipped")]
  id <- do.call(paste, c(unname(as.list(g)), sep = "\r"))
  at <- split(seq_len(nrow(x)), factor(id, unique(id)))
  first <- vapply(at, `[`, 0L, 1L)
  data.frame(g[first, ], rates = lengths(at), lowest = vapply(at, function(i) min(x$estimate[i]), 0),
             highest = vapply(at, function(i) max(x$estimate[i]), 0), flagged = vapply(at, function(i) sum(x$flagged[i]), 0L),
             row.names = NULL, stringsAsFactors = FALSE)
}

# Patterns (amendment 2, "Described, not judged"): for each rule and what it
# covers, the rates flagged at an unadjusted .05 against the 5% expected by
# chance, by number of treatments, group size, test or contrast, and spread.
pattern_table <- function(decisions) {
  covers <- ifelse(decisions$rule == 1L, ifelse(decisions$measure == "type1_omnibus", paste("omnibus tests,", decisions$test),
                                                paste("Holm families,", decisions$test)),
                   ifelse(decisions$rule == 2L, paste("intervals,", decisions$test), "bias"))
  by <- list(all = rep("all", nrow(decisions)), treatments = as.character(decisions$k), `group size` = decisions$n,
             `test or contrast` = decisions$contrast, spread = decisions$spread)
  flagged <- !is.finite(decisions$p_value) | decisions$p_value < 0.05
  out <- do.call(rbind, lapply(names(by), function(f) {
    id <- paste(decisions$rule, covers, by[[f]], sep = "\r")
    at <- split(seq_along(id), factor(id, unique(id)))
    first <- vapply(at, `[`, 0L, 1L)
    data.frame(rule = decisions$rule[first], applies_to = covers[first], by = f, value = by[[f]][first], rates = lengths(at),
               flagged = vapply(at, function(i) sum(flagged[i]), 0L), expected = 0.05 * lengths(at), row.names = NULL, stringsAsFactors = FALSE)
  }))
  out[order(out$rule, out$applies_to), ]
}

# The warnings that reached the harness, by where they came from.
warning_table <- function(failures, sc) {
  empty <- data.frame(level = character(), k = integer(), source = character(), class = character(), message = character(),
                      replications = integer(), warnings = integer(), stringsAsFactors = FALSE)
  if (is.null(failures) || !nrow(failures)) return(empty)
  j <- match(failures$scenario, sc$scenario)
  x <- data.frame(level = sc$level[j], k = sc$k[j],
                  source = ifelse(failures$class == agreement_warning_class, "agreement checks", "methods"),
                  class = failures$class, message = failures$message, count = failures$count, stringsAsFactors = FALSE)
  id <- do.call(paste, c(unname(as.list(x[1:5])), sep = "\r"))
  at <- split(seq_len(nrow(x)), factor(id, unique(id)))
  data.frame(x[vapply(at, `[`, 0L, 1L), 1:5], replications = lengths(at), warnings = vapply(at, function(i) sum(x$count[i]), 0),
             row.names = NULL, stringsAsFactors = FALSE)
}

# ---- Run information ---------------------------------------------------------------------------------

version_of <- function(pkg) if (requireNamespace(pkg, quietly = TRUE)) as.character(utils::packageVersion(pkg)) else "not installed"

# The study's items of run-information.csv. The harness adds its own,
# among them the number of scenarios, and refuses an item that both write.
run_information <- function(verdict) {
  packages <- c("clubSandwich", "sandwich")
  values <- c(rates_checked = family_C, level_of_each_test = format(alpha_family, digits = 15),
              rates_of_levels_A_to_C = supplementary_C, agreement_tolerance = agreement_tolerance,
              agreement_checks = verdict)
  data.frame(item = c(names(values), paste0(packages, "_version"), "summarize_sha256"),
             value = c(unname(values), vapply(packages, version_of, ""), sim_sha256_text(file.path(ng_dir, "ngroup-summarize-2.R"))),
             row.names = NULL, stringsAsFactors = FALSE)
}

# ---- The summary --------------------------------------------------------------------------------------

summarize_ngroup <- function(results, agreement, failures, scenarios, info, preflight = NULL) {
  study_run <- identical(info[["purpose"]], "study")
  sc <- scenarios
  check_preflight(preflight)
  # The recount of amendment 2, in every run, so that a code test meets it.
  index <- judged_rates()
  invisible(supplementary_rates("AHT-I"))
  reps <- count_reps(results, sc)
  if (is.null(agreement) || !nrow(agreement)) stop("The run has no agreement rows, so no check can be judged.", call. = FALSE)
  agree <- agreement_summary(agreement, sc, reps)
  bad <- agree[!agree$passed, , drop = FALSE]
  out <- list(agreement = agree, `run-information` = run_information(if (nrow(bad)) "failed: see agreement.csv" else "passed"))
  if (nrow(bad) && !study_run) {
    stop("Agreement check failed: ", paste(unique(paste0("check ", bad$check, ", ", bad$method, ", ", bad$table, " ", bad$quantity,
                                                       " (largest difference ", format(bad$largest_difference, digits = 3), ")")), collapse = "; "),
         ". A failed check is a defect: it is found and fixed before the run.", call. = FALSE)
  }
  # Outside the study run nothing else is computed.
  if (!study_run) return(out)
  if (!identical(sc$scenario, seq_len(136L))) stop("A study run has all 136 scenarios.", call. = FALSE)

  before <- c(0, cumsum(vapply(seq_len(nrow(sc)), function(j) rows_per_rep(sc[j, , drop = FALSE]), 0L) * as.numeric(reps)))
  measures <- do.call(rbind, lapply(seq_len(nrow(sc)), function(j) {
    s <- sc[j, , drop = FALSE]
    scenario_measures(s, scenario_values(results, before[j], s, reps))
  }))
  # The factors of its scenario beside every row; `n` is the group size.
  describe <- function(x) {
    out <- data.frame(sc[match(x$scenario, sc$scenario), ], x[setdiff(names(x), "scenario")], stringsAsFactors = FALSE)
    rownames(out) <- NULL
    out
  }
  decisions <- describe(judge_rates(index, measures, alpha_family))
  selection <- choose_test(decisions)
  shipped <- selection$test[selection$ships]
  decisions$consequence <- consequences(decisions, shipped)
  supplementary <- describe(flag_supplementary(supplementary_rates(shipped), measures))
  verdicts <- verdict_table(decisions, selection, shipped, supplementary, agree)

  out$performance <- describe(measures)
  out$decisions <- decisions[setdiff(names(decisions), c("fails", "material"))]
  out$verdicts <- verdicts$table
  out$selection <- selection
  out$supplementary <- supplementary
  out$`supplementary-ranges` <- supplementary_ranges(supplementary)
  out$patterns <- pattern_table(decisions)
  out$warnings <- warning_table(failures, sc)
  out$scenarios <- sc
  out
}
