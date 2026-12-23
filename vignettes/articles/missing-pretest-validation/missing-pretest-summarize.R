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
# agreement.csv is aggregated over the scenarios and contrasts (by check,
# outcome, method, quantity, scale, center, and tolerance), without the
# number of comparisons (a comparison is skipped where a fit failed, so a
# count could stand in for a count of failures) and without the differences
# of agreement check 7's second part (counts of failed resamples). A failed
# agreement check is a defect, and so is a check that a scenario never
# made, one made with a tolerance other than the protocol's, a verdict that
# the row's own values and the protocol's tolerance do not bear out, one
# made on replications other than those the protocol names, and check 5
# skipped where participants were kept: a code-testing run and the timing
# gate stop, and the study run marks every verdict of decisions.csv void.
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
# counts nothing. It returns the run-length encoding of the scenario column
# (as rle() gives it), with the number of replications of each scenario
# (`reps`), which the rest of the summary reuses rather than pass over the
# 2 x 10^8 rows of a study run again. It reads the rows in blocks: on the
# whole columns, rle() alone would make copies of 3 GB beside the 6 GB of
# the results.
check_results <- function(results, sc, block = 1e5) {
  n <- nrow(results)
  runs <- lapply(seq.int(1, by = block, length.out = ceiling(n / block)), function(from) {
    i <- seq.int(from, min(from + block - 1, n))
    bad <- which(!results$status[i] %in% status_codes)
    if (length(bad)) {
      i <- i[[bad[[1L]]]]
      stop("Status ", results$status[i], " in scenario ", results$scenario[i], ", replication ", results$rep[i],
           " is not one of the codes of replicate().", call. = FALSE)
    }
    rle(results$scenario[i])
  })
  # A scenario whose rows lie in two or more blocks is one run.
  values <- unlist(lapply(runs, `[[`, "values"))
  first <- c(TRUE, diff(values) != 0L)
  lengths <- tapply(unlist(lapply(runs, `[[`, "lengths")), cumsum(first), sum)
  r <- structure(list(lengths = as.integer(lengths), values = values[first]), class = "rle")
  if (anyDuplicated(r$values) || is.unsorted(r$values)) {
    stop("The results are not in the order of scenario and replication.", call. = FALSE)
  }
  n_rows <- vapply(r$values, function(s) length(layout_keys[[s]]), 0L)
  if (any(r$lengths %% n_rows != 0L)) stop("A scenario's results do not fill whole replications.", call. = FALSE)
  r$reps <- r$lengths %/% n_rows
  invisible(r)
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

# The replications on which the protocol makes each check: the first 20
# for checks 1, 2, and 6, and for checks 3 and 4 by the maintainer's
# decision of November 22, 2026 (see study_task_size in the script); the
# first 3 for check 5; task 1 (the plan's task size) for check 7.
agreement_allowed <- function(check, rep, task1) {
  n <- substr(check, 1L, 1L)
  (n %in% c("1", "2", "3", "4", "6") & rep <= check1_reps) | (n == "7" & rep <= task1) |
    (n == "5" & rep <= check5_reps)
}

# Each agreement row's verdict, computed again from its two values with the
# protocol's tolerance and form (protocol_tolerance()), so that the summary
# does not take a row's verdict on trust (a change that loosens a
# comparison where it is made, and leaves the protocol's tolerance in the
# row, is otherwise seen by no check). A compared row passes only if the
# script's verdict and this one both pass. Two missing values, or two
# infinities of the same sign, agree; otherwise the difference, relative
# for standard errors, must be within the tolerance. Check 7's refits
# compare O5's failed resamples with REF's one way, "O5's failed resamples
# exceed REF's by fewer than 50", so package - direct < 50. No check leaves
# a row uncompared when both its values are finite (check 4 where REF
# failed, check 5 without item 7d, and check 6 with an estimate that is not
# finite each have a missing or infinite value), so such a row fails. The
# columns `beyond` (the script passed a comparison that fails here) and
# `skipped` (a row not compared although both values are finite) say why.
agreement_verdicts <- function(agreement, sc) {
  if (is.null(agreement) || !nrow(agreement)) return(agreement)
  a <- agreement
  tol <- protocol_tolerance(a$check, sc$outcome[match(a$scenario, sc$scenario)], a$quantity)
  p <- as.numeric(a$package)
  q <- as.numeric(a$direct)
  d <- abs(p - q)
  rel <- a$quantity == "std_error"
  d[rel] <- d[rel] / abs(q[rel])
  ok <- (is.na(p) & is.na(q)) | (is.infinite(p) & is.infinite(q) & p == q) | (!is.na(d) & !is.na(tol) & d <= tol)
  ok[is.na(ok)] <- FALSE
  refits <- a$check == agreement_check_names[["c7r"]]
  ok[refits] <- (!is.na(p) & !is.na(q) & !is.na(tol) & p - q < tol)[refits]
  compared <- !is.na(a$passed)
  a$beyond <- compared & a$passed & !ok
  a$skipped <- !compared & is.finite(p) & is.finite(q)
  a$passed[compared] <- a$passed[compared] & ok[compared]
  a$passed[a$skipped] <- FALSE
  a
}

# The agreement rows on the replications the protocol names
# (agreement_allowed()), and, for check 7, in task 1 of each block B
# scenario, the first 20 replications of each set: those whose kept
# participants share an outcome (the first part, and the second part's
# separation half), and those with one or two kept participants (the drop
# half). A row on another replication is a fault of the script, which
# agreement_placement() reports as a failure.
agreement_select <- function(agreement, task1) {
  if (is.null(agreement) || !nrow(agreement)) return(agreement)
  a <- agreement
  n <- substr(a$check, 1L, 1L)
  keep <- n != "7" & agreement_allowed(a$check, a$rep, task1)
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

# The agreement groups (check, method, quantity, scale, center) that every
# scenario of a run produces whenever its fits succeed (protocol,
# "Agreement checks"). A comparison is skipped where a fit failed, so a
# group that a scenario never produced would otherwise pass silently; a
# group without a row in a scenario is therefore a failure. A group whose
# rows exist but were not compared (check 5 without a kept participant,
# check 6 with an estimate that is not finite) is reported as "not
# compared". Check 7's sets depend on the data and may be empty, so they
# are not required.
agreement_check_names <- c(c1 = "1. O5 package = direct", c2 = "2. identities", c3 = "3. Treatment | unpretested",
                           c4 = "4. no missing pretest", c5 = "5. arm check", c6 = "6. center B",
                           c7e = "7. separation, estimates", c7r = "7. separation, refits")
agreement_expected <- function(s) {
  g <- function(check, method, quantity, scale, center) {
    expand.grid(check = check, method = method, quantity = quantity, scale = scale, center = center,
                KEEP.OUT.ATTRS = FALSE, stringsAsFactors = FALSE)
  }
  ck <- as.list(agreement_check_names)
  se <- c("estimate", "std_error")
  out <- if (s$outcome == "gaussian") {
    rbind(g(ck$c1, "O5", se, "model", c("A", "B")),
          data.frame(check = ck$c2, method = c("O1", "O5", "O3"),
                     quantity = c("identity (ii)", "identity (iii)", "identity (i)"), scale = "model", center = "A",
                     stringsAsFactors = FALSE),
          g(ck$c3, c("O1", "O2", "O5"), se, "model", "A"))
  } else {
    rbind(g(ck$c1, "O5", se, c("difference", "ratio"), c("A", "B")),
          g(ck$c3, c("O1", "O2", "O5"), se, c("model", "difference", "ratio"), "A"))
  }
  out <- rbind(out, g(ck$c4, "REF", se, "model", "A"), g(ck$c5, "O5", c("t", "g", "p", "fisher_p"), "", ""))
  if (s$post != "none") out <- rbind(out, g(ck$c6, "O5", "estimate", "model", "B"))
  out
}

# The tolerance of each check as the protocol states it ("Agreement
# checks"), written here as numbers rather than taken from the script's
# constants, so that a check made with another tolerance, or with an
# absolute tolerance where the protocol's is relative, fails wherever the
# script uses it: absolute for estimates and the other quantities, relative
# for standard errors ("std_error"). Check 1: 1e-8 for estimates and 1e-6
# for standard errors on the identity link, 1e-6 for both in blocks B and
# C; check 2: 1e-8; check 3: 1e-10 in the gaussian blocks, 1e-6 in blocks
# B and C; checks 4 and 5: 1e-10; check 6: 1e-8; check 7: 1e-6 for the
# estimates, and the limit of 50 more failed resamples. NA for a check the
# protocol does not have.
protocol_tolerance <- function(check, outcome, quantity) {
  ck <- agreement_check_names
  gaussian <- outcome == "gaussian"
  out <- rep(NA_real_, length(check))
  out[check == ck[["c1"]]] <- ifelse(gaussian & quantity != "std_error", 1e-8, 1e-6)[check == ck[["c1"]]]
  out[check == ck[["c2"]]] <- 1e-8
  out[check == ck[["c3"]]] <- ifelse(gaussian, 1e-10, 1e-6)[check == ck[["c3"]]]
  out[check %in% ck[c("c4", "c5")]] <- 1e-10
  out[check == ck[["c6"]]] <- 1e-8
  out[check == ck[["c7e"]]] <- 1e-6
  out[check == ck[["c7r"]]] <- 50
  out
}

# A failed row of agreement.csv for a fault of the script found in the
# scenarios `scenarios`: by check and outcome with the scenarios named, or,
# in the study run, one row per scenario. It counts nothing.
agreement_fault <- function(check, scenarios, detail, sc, study_run) {
  outcome <- sc$outcome[match(scenarios, sc$scenario)]
  do.call(rbind, lapply(split(scenarios, factor(outcome, unique(outcome))), function(s0) {
    data.frame(check = check, outcome = sc$outcome[match(s0[1], sc$scenario)],
               scenario = if (study_run) s0 else NA_integer_, method = "", quantity = "", scale = "", center = "",
               max_diff = NA_real_, tolerance = NA_real_, passed = FALSE,
               comparisons = if (study_run) 0L else NA_integer_,
               detail = if (study_run) detail else paste0(detail, ": scenarios ", paste(s0, collapse = " ")),
               stringsAsFactors = FALSE)
  }))
}

# Where the checks were made (protocol, "Agreement checks" and "Tasks").
# agreement_select() keeps only the replications the protocol names, so two
# faults of the script would otherwise pass without a word: a check made
# on other replications (check 7 beyond the plan's task 1, as when the
# script does not read the plan's task size, or checks 3 and 4 beyond the
# first 20), and check 4 missing from one of the first 20 replications (as
# when checks 3 and 4 are made on fewer replications; replicate() gives
# check 4 a row on each of them, one that was not compared where REF
# itself failed). Each fault is a failed row of agreement.csv
# (agreement_fault()). It counts nothing. `run_reps` gives the
# replications of each scenario of `run_scenarios`.
agreement_placement <- function(agreement, task1, sc, study_run, run_scenarios = integer(), run_reps = integer()) {
  fault <- function(check, scenarios, detail) agreement_fault(check, scenarios, detail, sc, study_run)
  out <- list()
  has_rows <- !is.null(agreement) && nrow(agreement) > 0L
  if (has_rows) {
    off <- which(!agreement_allowed(agreement$check, agreement$rep, task1))
    for (ch in unique(agreement$check[off])) {
      n <- substr(ch, 1L, 1L)
      where <- if (n %in% c("1", "2", "3", "4", "6")) paste("the first", check1_reps) else if (n == "5")
        paste("the first", check5_reps) else paste0("task 1 (replications 1 to ", task1, ")")
      out[[length(out) + 1L]] <- fault(ch, sort(unique(agreement$scenario[off][agreement$check[off] == ch])),
                                       paste0("made on replications outside ", where, ", the replications the ",
                                              "protocol names for this check"))
    }
  }
  if (length(run_scenarios)) {
    i4 <- if (has_rows) which(agreement$check == agreement_check_names[["c4"]]) else integer()
    got <- split(agreement$rep[i4], factor(agreement$scenario[i4], levels = run_scenarios))
    short <- vapply(seq_along(run_scenarios), function(j) {
      !all(seq_len(min(check1_reps, run_reps[[j]])) %in% got[[j]])
    }, TRUE)
    if (any(short)) {
      out[[length(out) + 1L]] <- fault(agreement_check_names[["c4"]], run_scenarios[short],
                                       paste0("not made on every one of the first ", check1_reps,
                                              " replications (or to the last of the run)"))
    }
  }
  if (!length(out)) return(NULL)
  do.call(rbind, out)
}

# Agreement check 5 where participants were kept (protocol, "Agreement
# checks", check 5). check_solomon_missing() reports item 7d exactly when a
# pretested participant with a posttest has no pretest (its `any_kept`),
# and replicate() stores those participants' number by arm in the data
# rows "kept". So in each of the first 3 replications in which one was
# kept, check 5 must have rows and every one of them must have been
# compared. A replication without them is a fault (agreement_fault()): the
# check was skipped where the package should have reported item 7d, as
# when the script gives it the wrong pretests. Where no participant was
# kept, "not compared" is right and passes. This reads the kept counts of
# the first 3 replications from the results (the run's scenarios and
# replications in `rl`, from check_results()) and counts nothing. It is
# exact: it fails no scenario in which no participant was kept, so a study
# run, whose scenarios are judged one by one, gets no false defect from it,
# and it finds a fault confined to some scenarios (block T only, say),
# which a rule on the pooled groups of agreement.csv would miss.
agreement_check5_kept <- function(agreement, results, rl, sc, study_run) {
  if (is.null(results) || is.null(rl) || !length(rl$values)) return(NULL)
  c5 <- agreement_check_names[["c5"]]
  a5 <- if (is.null(agreement) || !nrow(agreement)) NULL else agreement[agreement$check == c5, c("scenario", "rep", "passed")]
  done <- if (is.null(a5) || !nrow(a5)) character() else {
    all_compared <- tapply(!is.na(a5$passed), paste(a5$scenario, a5$rep), all)
    names(all_compared)[all_compared]
  }
  ends <- cumsum(as.numeric(rl$lengths))
  short <- integer()
  for (j in seq_along(rl$values)) {
    s <- rl$values[[j]]
    lay <- layouts[[s]]
    k <- nrow(lay)
    kept_rows <- which(lay$method == "data" & lay$contrast == "kept")
    start <- ends[[j]] - rl$lengths[[j]]
    for (r in seq_len(min(check5_reps, rl$reps[[j]]))) {
      i <- start + (r - 1) * k + kept_rows
      if (!all(results$rep[i] == r) || !all(results$row[i] == kept_rows)) {
        stop("The results are not in the order of scenario, replication, and layout row.", call. = FALSE)
      }
      if (isTRUE(sum(results$estimate[i]) > 0) && !paste(s, r) %in% done) {
        short <- c(short, s)
        break
      }
    }
  }
  if (!length(short)) return(NULL)
  agreement_fault(c5, short, paste0("not compared in a replication of the first ", check5_reps,
                                    " in which participants were kept, where the package reports item 7d"),
                  sc, study_run)
}

# agreement.csv. The preflight's stops come first. In the study run, one
# row per scenario, check, method, quantity, scale, center, and tolerance,
# with the number of comparisons, whether all passed, and the largest
# difference (absolute, or relative for standard errors); outside it, one
# row per check, outcome, method, quantity, scale, center, and tolerance
# over all scenarios and contrasts, with the scenarios in which a
# comparison failed and no count. "Not compared" marks a group in which
# every comparison was skipped. A group whose tolerance, or its form
# (absolute or relative), is not the protocol's (protocol_tolerance())
# fails, and so does one whose largest difference exceeds the protocol's
# tolerance (each row's verdict having been computed again by
# agreement_verdicts()). Then the groups that a scenario of the run
# (`run_scenarios`) should have produced and did not (agreement_expected(),
# a failure); the faults of placement and of check 5 (`faults`, from
# agreement_placement() and agreement_check5_kept()); and, where block B is
# in the run, check 7's sets that no replication of task 1 met (reported,
# not a failure).
agreement_summary <- function(agreement, sc, preflight, study_run, run_scenarios = integer(), faults = NULL) {
  pre <- data.frame(check = paste("preflight:", preflight$check), outcome = "", scenario = NA_integer_, method = "",
                    quantity = "", scale = "", center = "", max_diff = NA_real_, tolerance = NA_real_,
                    passed = as.logical(preflight$passed), comparisons = NA_integer_, detail = preflight$detail,
                    stringsAsFactors = FALSE)
  parts <- list(pre)
  a <- agreement
  has_rows <- !is.null(a) && nrow(a) > 0L
  if (has_rows) {
    a$outcome <- sc$outcome[match(a$scenario, sc$scenario)]
    hide <- startsWith(a$check, "7. separation, refits")
    by <- if (study_run) list(a$scenario, a$check, a$method, a$quantity, a$scale, a$center, a$tolerance, a$relative) else
      list(a$check, a$outcome, a$method, a$quantity, a$scale, a$center, a$tolerance, a$relative)
    g <- interaction(by, drop = TRUE, lex.order = TRUE, sep = "\r")
    idx <- split(seq_len(nrow(a)), g)
    grp <- do.call(rbind, lapply(idx, function(i) {
      p <- a$passed[i]
      compared <- !is.na(p)
      d <- a$abs_diff[i]
      data.frame(
        check = a$check[i[1]], outcome = a$outcome[i[1]], scenario = if (study_run) a$scenario[i[1]] else NA_integer_,
        method = a$method[i[1]], quantity = a$quantity[i[1]], scale = a$scale[i[1]], center = a$center[i[1]],
        max_diff = if (hide[i[1]] && !study_run) NA_real_ else if (all(is.na(d))) NA_real_ else max(d, na.rm = TRUE),
        tolerance = a$tolerance[i[1]],
        passed = if (!any(compared)) NA else all(p[compared]),
        comparisons = if (study_run) sum(compared) else NA_integer_,
        detail = paste(c(if (!any(compared)) "not compared",
                         if (!study_run && any(p %in% FALSE)) paste("failed in scenarios",
                           paste(sort(unique(a$scenario[i][p %in% FALSE])), collapse = " ")),
                         if (hide[i[1]] && !study_run) "differences (counts of failed resamples) shown in the study run only",
                         if (any(a$relative[i])) "difference relative",
                         if (any(a$beyond[i] %in% TRUE))
                           "the script passed a comparison that fails with the protocol's tolerance",
                         if (any(a$skipped[i] %in% TRUE)) "a comparison was not made although both values are finite"),
                       collapse = "; "),
        relative = a$relative[i[1]],
        stringsAsFactors = FALSE)
    }))
    # The tolerance and its form, against the protocol's; and the largest
    # difference against the protocol's tolerance (but for check 7's
    # refits, whose limit is one-sided and whose rows agreement_verdicts()
    # judges: REF may fail more resamples than O5 by any number).
    want <- protocol_tolerance(grp$check, grp$outcome, grp$quantity)
    wrong <- is.na(want) | grp$tolerance != want | grp$relative != (grp$quantity == "std_error")
    wrong[is.na(wrong)] <- TRUE
    over <- !wrong & grp$check != agreement_check_names[["c7r"]] & !is.na(grp$max_diff) & grp$max_diff > want
    if (any(wrong | over)) {
      bad <- wrong | over
      grp$passed[bad] <- FALSE
      note <- ifelse(is.na(want[bad]), "a check the protocol does not have, or no tolerance",
                     paste0(ifelse(wrong[bad], "the tolerance is not the protocol's (",
                                   "the largest difference exceeds the protocol's tolerance ("),
                            vapply(want[bad], format, ""), ", ",
                            ifelse(grp$quantity[bad] == "std_error", "relative", "absolute"), ")"))
      grp$detail[bad] <- ifelse(nzchar(grp$detail[bad]), paste(grp$detail[bad], note, sep = "; "), note)
    }
    grp$relative <- NULL
    parts[[2L]] <- grp
  }
  key <- function(x) paste(x$scenario, x$check, x$method, x$quantity, x$scale, x$center, sep = "\r")
  run_sc <- sc[match(run_scenarios, sc$scenario), , drop = FALSE]
  # The groups present, with their scenarios: in the study run, the rows
  # just made (one per scenario and group), which spares a pass over its
  # millions of agreement rows; outside it, the agreement rows themselves.
  present <- if (!has_rows) NULL else if (study_run) parts[[2L]] else a
  if (nrow(run_sc)) {
    want <- do.call(rbind, lapply(seq_len(nrow(run_sc)), function(j) {
      data.frame(scenario = run_sc$scenario[j], outcome = run_sc$outcome[j], agreement_expected(run_sc[j, , drop = FALSE]),
                 stringsAsFactors = FALSE)
    }))
    gone <- want[!key(want) %in% (if (is.null(present)) character() else unique(key(present))), , drop = FALSE]
    if (nrow(gone)) {
      gk <- if (study_run) key(gone) else paste(gone$check, gone$outcome, gone$method, gone$quantity, gone$scale,
                                                gone$center, sep = "\r")
      parts[[length(parts) + 1L]] <- do.call(rbind, lapply(split(seq_len(nrow(gone)), factor(gk, unique(gk))), function(i) {
        data.frame(check = gone$check[i[1]], outcome = gone$outcome[i[1]],
                   scenario = if (study_run) gone$scenario[i[1]] else NA_integer_, method = gone$method[i[1]],
                   quantity = gone$quantity[i[1]], scale = gone$scale[i[1]], center = gone$center[i[1]],
                   max_diff = NA_real_, tolerance = NA_real_, passed = FALSE,
                   comparisons = if (study_run) 0L else NA_integer_,
                   detail = paste0("expected in every scenario, and no comparison was made (a fit failed in every ",
                                   "replication the check uses)",
                                   if (!study_run) paste0(": scenarios ", paste(sort(gone$scenario[i]), collapse = " "))),
                   stringsAsFactors = FALSE)
      }))
    }
    # Check 7's sets, in block B.
    b <- run_sc$scenario[run_sc$outcome == "binary"]
    if (length(b)) {
      sets <- data.frame(check = agreement_check_names[c("c7e", "c7r", "c7r")],
                         quantity = c("", "excess failed resamples (separation half)", "excess failed resamples (drop half)"),
                         label = c("the estimates", "the refits, separation half", "the refits, drop half"),
                         stringsAsFactors = FALSE)
      met <- function(j, scen) {
        if (is.null(present)) return(FALSE)
        in_set <- present$check == sets$check[j] & (!nzchar(sets$quantity[j]) | present$quantity == sets$quantity[j])
        any(in_set & present$scenario %in% scen)
      }
      for (j in seq_len(nrow(sets))) {
        groups <- if (study_run) as.list(b) else list(b)
        for (scen in groups) {
          if (met(j, scen)) next
          parts[[length(parts) + 1L]] <- data.frame(
            check = sets$check[j], outcome = "binary", scenario = if (study_run) scen else NA_integer_, method = "O5",
            quantity = sets$quantity[j], scale = "", center = "", max_diff = NA_real_, tolerance = NA_real_,
            passed = NA, comparisons = if (study_run) 0L else NA_integer_,
            detail = paste0("not compared: no replication of task 1 met the condition of ", sets$label[j]),
            stringsAsFactors = FALSE)
        }
      }
    }
  }
  if (!is.null(faults) && nrow(faults)) parts[[length(parts) + 1L]] <- faults
  out <- do.call(rbind, parts)
  rownames(out) <- NULL
  if (!study_run) out$comparisons <- NULL
  out
}

# ---- Run information ------------------------------------------------------------------

# The study's part of run-information.csv: what the protocol lists that the
# harness does not record itself ("Pinned version"): the versions of
# sandwich, clubSandwich, and withr, from the Version field only; and the
# constants of the rules and checks, with the replications of task 1 that
# carried check 7 in this run (the plan's task size: 500 in the study run,
# 25 in the timing gate; checks 1 to 4 and 6 are on the first 20).
version_of <- function(pkg) {
  v <- suppressWarnings(utils::packageDescription(pkg, fields = "Version"))
  if (is.null(v) || length(v) != 1L || is.na(v)) "not installed" else as.character(v)
}
run_information <- function(agreement_failed = FALSE, task1 = study_task_size) {
  data.frame(item = c(
    "sandwich_version", "clubSandwich_version", "withr_version", "bootstrap_resamples", "family_C_O5",
    "family_C_O3", "family_C_O5w_O5s", "family_C3_arm_check", "material_coverage", "material_margin",
    "r4_margin", "missing_documented", "missing_failure", "weight_switch", "check7_limit",
    "agreement_task1_replications", "agreement_checks", "summarize_sha256"),
    value = c(version_of("sandwich"), version_of("clubSandwich"), version_of("withr"), boot_R,
              family_C[["O5"]], family_C[["O3"]], family_C[["O5w_O5s"]], family_C3, material_coverage,
              material_margin, r4_margin, missing_documented, missing_failure, weight_switch, check7_limit,
              task1,
              if (agreement_failed) "failed: a defect, so the run is not used (decisions.csv is void)" else "passed",
              sim_sha256_text(file.path(mp_dir, "missing-pretest-summarize.R"))),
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
  if (s$k == 3L) return(unname(true_T_nonnull)[i])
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

# Row-wise counts, means, and standard deviations of the matrix `x` over
# the entries `m` flags (two passes, so that the deviations are taken from
# the mean).
row_stats <- function(x, m) {
  x0 <- x
  x0[!m] <- 0
  n <- rowSums(m)
  mean <- rowSums(x0) / n
  dev <- x - mean
  dev[!m] <- 0
  list(n = n, mean = mean, sd = sqrt(rowSums(dev^2) / (n - 1)))
}

# Jackknife MCSE (Efron & Stein, 1981, as #116 uses it), row by row, from
# the leave-one-out values `loo` of a statistic over the entries `m` flags.
row_jackknife <- function(loo, m) {
  n <- rowSums(m)
  s <- row_stats(loo, m)
  out <- sqrt((n - 1) / n * s$sd^2 * (n - 1))
  out[n < 2 | !is.finite(out)] <- NA_real_
  out
}

# The performance rows of one scenario (protocol, "Performance measures";
# Morris et al., 2019, Table 6), every method row at once: bias, paired
# bias against REF, empirical SE, model SE and its relative error (with
# jackknife MCSEs), coverage, the paired coverage difference against REF,
# the rejection rate at a true 0 and in each direction, power where the
# truth is not 0 (described), the replications with exactly one kept
# participant left out of the measures that need a standard error (O5, O5w,
# and O5s), and the share of replications in which the method failed.
# R_u: bias, paired bias, and the empirical SE use the replications in
# which neither the method nor REF failed; the measures that need a
# standard error also leave out the status "one".
scenario_measures <- function(s, v) {
  lay <- v$lay
  keys <- which(lay$method != "data" & !grepl("^bootstrap_", lay$inference))
  L <- lay[keys, , drop = FALSE]
  id <- function(x) paste(x$method, x$inference, x$scale, x$center, x$comparison, x$contrast, sep = "\r")
  jr <- match(id(transform(L, method = "REF")), id(lay))
  paired <- !is.na(jr) & L$method != "REF"
  theta <- vapply(seq_len(nrow(L)), function(i) truth_of(s, L$scale[i], L$comparison[i], L$contrast[i]), 0)
  st <- v$status[keys, , drop = FALSE]
  est <- v$estimate[keys, , drop = FALSE]
  se <- v$std_error[keys, , drop = FALSE]
  lo <- v$lo[keys, , drop = FALSE]
  hi <- v$hi[keys, , drop = FALSE]
  ref <- ifelse(is.na(jr), keys, jr)
  ok_m <- st == status_codes[["ok"]] | st == status_codes[["one"]]
  ok_r <- v$status[ref, , drop = FALSE] == status_codes[["ok"]]
  ok_r[!paired & L$method != "REF", ] <- TRUE
  ub <- ok_m & ok_r & is.finite(est)
  us <- ub & st == status_codes[["ok"]] & is.finite(se)
  out <- list()
  emit <- function(measure, value, mcse, n, note = "", keep = rep(TRUE, length(value))) {
    keep <- keep & !is.na(n)
    if (!any(keep)) return(invisible())
    note <- rep_len(note, length(value))
    bad <- !(is.finite(mcse) & mcse > 0)
    note[bad] <- ifelse(nzchar(note[bad]), paste0(note[bad], "; MCSE not above 0 or not defined"),
                        "MCSE not above 0 or not defined")
    out[[length(out) + 1L]] <<- data.frame(
      scenario = s$scenario, block = s$block, L[keep, c("method", "inference", "scale", "center", "comparison", "contrast")],
      measure = measure, estimate = as.numeric(value[keep]), mcse = as.numeric(mcse[keep]),
      mcse_note = note[keep], n_success = as.integer(n[keep]), stringsAsFactors = FALSE)
  }
  b <- row_stats(est, ub)
  nb <- b$n
  has_t <- is.finite(theta)
  emit("bias", b$mean - theta, b$sd / sqrt(nb), nb, keep = nb >= 2 & has_t)
  d <- est - v$estimate[ref, , drop = FALSE]
  pd <- row_stats(d, ub)
  emit("paired_bias", pd$mean, pd$sd / sqrt(nb), nb, keep = nb >= 2 & paired)
  emit("empirical_se", b$sd, b$sd / sqrt(2 * (nb - 1)), nb, keep = nb >= 2)
  # Model SE and its relative error, with jackknife MCSEs.
  ns <- rowSums(us)
  se2 <- se^2
  se2[!us] <- 0
  S <- rowSums(se2)
  ms <- sqrt(S / ns)
  loo_ms <- sqrt((S - se2) / (ns - 1))
  emit("model_se", ms, row_jackknife(loo_ms, us), ns, "jackknife MCSE", keep = ns >= 2)
  e0 <- est
  e0[!us] <- 0
  sx <- rowSums(e0)
  ctr <- sx / ns
  dev <- est - ctr
  dev[!us] <- 0
  sxx <- rowSums(dev^2)
  sd_s <- sqrt(sxx / (ns - 1))
  # Leave-one-out SD from the centered sums: sum of squares without i is
  # sxx - dev_i^2 - dev_i^2 / (ns - 1).
  loo_sd <- sqrt(pmax((sxx - dev^2 - dev^2 / (ns - 1)) / (ns - 2), 0))
  emit("model_se_relative_error", 100 * (ms / sd_s - 1), row_jackknife(100 * (loo_ms / loo_sd - 1), us), ns,
       "jackknife MCSE", keep = ns >= 3)
  # Coverage and the paired coverage difference.
  cov <- lo <= theta & theta <= hi
  cov[is.na(cov)] <- FALSE
  cc <- rowSums(cov & us) / ns
  emit("coverage", cc, sqrt(cc * (1 - cc) / ns), ns, keep = ns >= 2 & has_t)
  covR <- v$lo[ref, , drop = FALSE] <= theta & theta <= v$hi[ref, , drop = FALSE]
  covR[is.na(covR)] <- FALSE
  pcd <- row_stats((cov + 0) - (covR + 0), us)
  emit("paired_coverage_difference", pcd$mean, pcd$sd / sqrt(ns), ns, keep = ns >= 2 & has_t & paired)
  zero <- has_t & theta == 0
  rr <- 1 - cc
  emit("rejection_rate", rr, sqrt(rr * (1 - rr) / ns), ns, keep = ns >= 2 & zero)
  below <- rowSums((hi < 0) & us, na.rm = TRUE) / ns
  above <- rowSums((lo > 0) & us, na.rm = TRUE) / ns
  emit("rejection_below", below, sqrt(below * (1 - below) / ns), ns, keep = ns >= 2 & zero)
  emit("rejection_above", above, sqrt(above * (1 - above) / ns), ns, keep = ns >= 2 & zero)
  pw <- rowSums(((lo > 0) | (hi < 0)) & us, na.rm = TRUE) / ns
  emit("power", pw, sqrt(pw * (1 - pw) / ns), ns, "described", keep = ns >= 2 & has_t & !zero)
  # The replications with exactly one kept participant, and the failures.
  reps <- rep(ncol(st), nrow(st))
  emit("replications_exactly_one_kept", rowSums(st == status_codes[["one"]]), rep(NA_real_, nrow(st)), reps,
       "a count", keep = L$method %in% c("O5", "O5w", "O5s"))
  emit("failure_share", rowSums(!ok_m) / reps, rep(NA_real_, nrow(st)), reps,
       "share of replications in which the method failed")
  # Relative precision (aim A3): the comparator's empirical variance over
  # the method's, over the replications in which both succeeded, with the
  # MCSE 2 ratio sqrt((1 - rho^2) / (n - 1)) (Morris et al., 2019, Table 6).
  ok_p <- ok_m & is.finite(est)
  for (cm in if (s$outcome == "gaussian") c("O1", "O2", "O5w") else c("O1", "O2")) {
    jc <- match(id(transform(L, method = cm)), id(lay))
    use <- !is.na(jc) & L$method != cm
    if (!any(use)) next
    jj <- ifelse(use, jc, keys)
    u <- ok_p & (v$status[jj, , drop = FALSE] %in% status_codes[c("ok", "one")]) & is.finite(v$estimate[jj, , drop = FALSE])
    u <- matrix(u, nrow(st))
    a <- row_stats(est, u)
    bb <- row_stats(v$estimate[jj, , drop = FALSE], u)
    da <- est - a$mean
    db <- v$estimate[jj, , drop = FALSE] - bb$mean
    cr <- da * db
    cr[!u] <- 0
    rho <- rowSums(cr) / (a$n - 1) / (a$sd * bb$sd)
    ratio <- bb$sd^2 / a$sd^2
    emit(paste0("relative_precision_vs_", cm), ratio, 2 * ratio * sqrt(pmax(1 - rho^2, 0) / (a$n - 1)), a$n,
         "described", keep = use & a$n >= 3)
  }
  perf <- do.call(rbind, out)
  perf$judged <- FALSE
  jd <- judged(s, lay)[keys]
  perf$judged <- jd[match(id(perf), id(L))] & perf$measure %in% c("paired_bias", "coverage", "paired_coverage_difference",
                                                                 "failure_share", "bias", "empirical_se", "model_se",
                                                                 "model_se_relative_error", "rejection_rate",
                                                                 "replications_exactly_one_kept")
  # Failure counts by row, for the missing-estimate tiers and failures.csv.
  counts <- vapply(status_codes, function(code) rowSums(st == code), numeric(nrow(st)))
  counts <- matrix(counts, nrow(st))
  statuses <- apply(counts, 1, function(x) paste0(names(status_codes)[x > 0], ":", x[x > 0], collapse = ";"))
  fails <- data.frame(scenario = s$scenario, L[, c("method", "inference", "scale", "center", "comparison", "contrast")],
                      replications = ncol(st), failed = as.integer(rowSums(!ok_m)),
                      one = as.integer(rowSums(st == status_codes[["one"]])), statuses = statuses,
                      expected = NA_real_, expected_basis = "", stringsAsFactors = FALSE)
  list(perf = perf, fails = fails)
}

perf_row <- function(s, key, measure, estimate, mcse, n, note = "") {
  data.frame(scenario = s$scenario, block = s$block, method = key$method, inference = key$inference,
             scale = key$scale, center = key$center, comparison = key$comparison, contrast = key$contrast,
             measure = measure, estimate = as.numeric(estimate), mcse = as.numeric(mcse),
             mcse_note = if (is.finite(mcse) && mcse > 0) note else paste(c(note, "MCSE not above 0 or not defined"), collapse = if (nzchar(note)) "; " else ""),
             n_success = as.integer(n), stringsAsFactors = FALSE)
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
  # The inputs of the patterns (pattern_rows()).
  cols <- c("scenario", "block", "method", "inference", "scale", "comparison", "contrast")
  pat <- rbind(
    data.frame(test = "R1 paired bias", compared = FALSE, ct[, cols], p = ct$p_R1, stringsAsFactors = FALSE),
    data.frame(test = "R2 documented tier", compared = TRUE, ct[, cols], p = ct$p_R2_documented, stringsAsFactors = FALSE),
    data.frame(test = "missing estimates, documented tier", compared = TRUE, ct[, cols], p = ct$p_missing_documented,
               stringsAsFactors = FALSE),
    data.frame(test = "missing estimates, failure tier", compared = TRUE, ct[, cols], p = ct$p_missing_failure,
               stringsAsFactors = FALSE))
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
    pat <- rbind(pat, data.frame(test = "R3 arm check", compared = TRUE, scenario = r3$scenario, block = r3$block,
                                 method = "arm check", inference = "", scale = "", comparison = r3$comparison,
                                 contrast = "Welch t test", p = p3, stringsAsFactors = FALSE))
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
  rbind(dec, rules, pattern_rows(pat, sc))
}

# Patterns (protocol, "Missing estimates", last paragraph): for R2's
# documented tier, R3, and the two missing-estimate tiers, whose nulls lie
# at the boundary, the number of tests with p < .05 (unadjusted), compared
# with the 5% expected by chance; for R1, which tests against a tolerance,
# the number alone. By method and block: over the block's cells, by each
# level of each factor that varies in the block, and by contrast (with its
# comparison, inference, and scale), one factor at a time, as in #116's
# summary. Each row gives the tests (`cells`), the share with p < .05
# (`statistic`), and the level .05 at which they are counted (`threshold`);
# the verdict states the count, and the number expected by chance where it
# applies (not for R1). They are described, not judged.
pattern_factors <- c("n", "r", "share", "mech", "post", "effects")
pattern_rows <- function(tests, sc) {
  tests <- tests[!is.na(tests$p), , drop = FALSE]
  if (!nrow(tests)) return(NULL)
  s <- sc[match(tests$scenario, sc$scenario), , drop = FALSE]
  blank <- data.frame(inference = "", scale = "", comparison = "", contrast = "", stringsAsFactors = FALSE)
  one <- function(d, label, key) {
    flagged <- d$p < alpha_test
    cmp <- isTRUE(d$compared[1])
    data.frame(rule = paste("Patterns:", d$test[1]), family = "", scenario = NA_integer_, block = d$block[1],
               method = d$method[1], inference = key$inference, scale = key$scale, comparison = key$comparison,
               contrast = key$contrast, set = label, cells = nrow(d), statistic = mean(flagged), mcse = NA_real_,
               p_value = NA_real_, threshold = alpha_test,
               verdict = paste0("described: ", sum(flagged), " of ", nrow(d), " tests with p < .05 (unadjusted)",
                                if (cmp) paste0(", against ", format(alpha_test * nrow(d), digits = 4), " expected by chance")
                                else ", not compared with 5% (R1 tests against a tolerance)"),
               stringsAsFactors = FALSE)
  }
  out <- list()
  groups <- split(seq_len(nrow(tests)), list(tests$test, tests$method, tests$block), drop = TRUE, sep = "\r")
  for (i in groups) {
    d <- tests[i, , drop = FALSE]
    ds <- s[i, , drop = FALSE]
    out[[length(out) + 1L]] <- one(d, "all cells", blank)
    for (f in pattern_factors) {
      lev <- ds[[f]]
      if (all(is.na(lev)) || length(unique(lev[!is.na(lev)])) < 2L) next
      for (v in sort(unique(lev[!is.na(lev)]))) {
        out[[length(out) + 1L]] <- one(d[!is.na(lev) & lev == v, , drop = FALSE], paste0(f, " = ", v), blank)
      }
    }
    ck <- paste(d$inference, d$scale, d$comparison, d$contrast, sep = "\r")
    for (k in unique(ck)) {
      j <- which(ck == k)
      out[[length(out) + 1L]] <- one(d[j, , drop = FALSE], "by contrast",
                                     d[j[1], c("inference", "scale", "comparison", "contrast"), drop = FALSE])
    }
  }
  out <- do.call(rbind, out)
  rownames(out) <- NULL
  out
}

# ---- Failures and warnings (study run) ---------------------------------------------------

# The expected number of replications with exactly one kept participant
# (protocol, "Exactly one kept participant", the table): by posttest loss
# and mechanism at n = 50 per group and share .15, where the share .15
# cells of blocks B and C have the same rates for MCAR and P1; below
# 1.4e-6 per replication in every other cell.
one_kept_rates <- list(none = c(MCAR = 1.5e-6, MAR = 1.5e-6, P1 = 1.5e-6, L = 1.5e-6, PY = 1.5e-6),
                       S1 = c(MCAR = 2.8e-4, MAR = 1.7e-3, P1 = 0.012, L = 3.8e-3, PY = 2.8e-4))
expected_one_kept <- function(s, R) {
  rates <- one_kept_rates[[s$post]]
  if (s$n == 50L && isTRUE(all.equal(s$share, 0.15)) && !is.null(rates) && s$mech %in% names(rates)) {
    return(list(expected = R * rates[[s$mech]],
                basis = "the protocol's rate (n = 50 per group, share .15) times the replications"))
  }
  list(expected = NA_real_, basis = "below 1.4e-6 per replication (protocol, \"Exactly one kept participant\")")
}
# The expected number of replications whose kept participants share an
# outcome (protocol, "Separation in logistic fits", the table's first row
# for each share: block B, n = 50 per group, no effects; below 1e-4 at
# n = 200; not computed for non-null effects), and, in block C, the bound
# the protocol gives for kept participants who all have a count of 0.
shared_rates <- list("0.33" = c(none_MCAR = 3.0e-5, S1_MCAR = 2.5e-4, none_P1 = 0.002, S1_P1 = 0.023),
                     "0.15" = c(none_MCAR = 0.010, S1_MCAR = 0.026, none_P1 = 0.11, S1_P1 = 0.29))
expected_shared <- function(s, R) {
  if (s$outcome == "binary") {
    if (s$n == 200L) return(list(expected = NA_real_, basis = "below 1e-4 per replication at n = 200 (protocol)"))
    if (s$effects == "null") {
      rate <- shared_rates[[format(s$share, nsmall = 2)]][[paste(s$post, s$mech, sep = "_")]]
      return(list(expected = R * rate, basis = "the protocol's rate (n = 50 per group, no effects) times the replications"))
    }
    return(list(expected = NA_real_, basis = "not computed in the protocol for non-null effects"))
  }
  if (s$outcome == "count" && isTRUE(all.equal(s$share, 0.15)) && s$mech == "P1" && s$post == "S1") {
    return(list(expected = NA_real_, basis = "at most .0015 per replication (protocol; P1, S1, share .15)"))
  }
  list(expected = NA_real_, basis = "not computed in the protocol")
}

# failures.csv: by scenario, method, inference, scale, center, comparison,
# and contrast, the replications and the number with each status; by
# scenario, the replications with exactly one kept participant and, in
# blocks B and C, those whose kept participants share an outcome (block B)
# or all have a count of 0 (block C), each with the expected number where
# the protocol gives a rate (`expected`, and its basis); and the warnings
# counted by class, with any other warning that the harness recorded. The
# warnings of the agreement checks' own calls, which the script signals
# again under the class "missing_pretest_agreement_warning" (routed()), are
# reported apart, by check and original class, since no method of the
# replication raised them.
failures_table <- function(fail_rows, extra, failures) {
  out <- rbind(fail_rows, extra)
  if (!is.null(failures) && nrow(failures)) {
    f <- failures
    checks <- f$class == agreement_warning_class
    f$label <- f$class
    f$label[checks] <- sub("^(agreement check [^:]*: [^:]*):.*$", "\\1", f$message[checks])
    w <- stats::aggregate(count ~ scenario + label, data = f, FUN = sum)
    own <- startsWith(w$label, "agreement check ")
    out <- rbind(out, data.frame(scenario = w$scenario, method = "", inference = "", scale = "", center = "",
                                 comparison = w$label,
                                 contrast = ifelse(own, "warnings of the agreement checks' own calls, not of the methods",
                                                   "warnings recorded by the harness"),
                                 replications = NA_integer_, failed = as.integer(w$count), one = NA_integer_,
                                 statuses = "", expected = NA_real_, expected_basis = "", stringsAsFactors = FALSE))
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
  # The run's scenarios and their replications, from the one pass over the
  # results' scenario column that check_results() makes.
  rl <- if (is.null(results)) NULL else check_results(results, sc)
  task1 <- sim_whole(info[["task_size"]], 1L)
  if (is.na(task1)) stop("The plan's task size is not a whole number.", call. = FALSE)
  ag <- agreement_select(agreement_verdicts(agreement, sc), task1)
  run_scenarios <- if (is.null(rl)) integer() else rl$values
  faults <- rbind(agreement_placement(agreement, task1, sc, study_run, run_scenarios,
                                      if (is.null(rl)) integer() else rl$reps),
                  agreement_check5_kept(agreement, results, rl, sc, study_run))
  agreement_out <- agreement_summary(ag, sc, preflight, study_run, run_scenarios, faults)
  bad <- agreement_out[agreement_out$passed %in% FALSE, , drop = FALSE]
  out <- list(agreement = agreement_out,
              `run-information` = run_information(agreement_failed = nrow(bad) > 0L, task1 = task1))
  # A failed agreement check is a defect (protocol, "Decision rules", the
  # table, and "The timing gate"): a code-testing run and the timing gate
  # stop here, so that the gate's projection is not written; the study run
  # goes on so that its files show the defect, and every verdict of
  # decisions.csv is marked void below.
  if (nrow(bad) && purpose %in% c("test", "gate")) {
    stop("Agreement check failed: ", paste(unique(paste0(bad$check, " (", bad$outcome, ", ", bad$method, ", ",
                                                         bad$quantity, ", ", bad$scale, ", center ", bad$center, "): ",
                                                         bad$detail)), collapse = "; "),
         ". A failed agreement check is a defect; this ", purpose, " run is not used.", call. = FALSE)
  }
  # Outside the study run, nothing else is computed: no performance measure,
  # no decision, and no count of failures (protocol, "Order of work", step
  # 3; "The timing gate").
  if (!study_run) return(out)
  r <- rl
  ends <- cumsum(r$lengths)
  perf <- list()
  fail_rows <- list()
  extra <- list()
  arm <- list()
  for (j in seq_along(r$values)) {
    s <- sc[match(r$values[j], sc$scenario), , drop = FALSE]
    v <- scenario_values(results, ends[j] - r$lengths[j] + 1L, ends[j], s)
    lay <- v$lay
    m <- scenario_measures(s, v)
    perf[[length(perf) + 1L]] <- m$perf
    fail_rows[[length(fail_rows) + 1L]] <- m$fails
    kept_total <- Reduce(`+`, lapply(arm_labels(s$k), function(a) v$data_row("kept", a)))
    shared <- if (s$outcome == "binary") (v$data_row("kept_outcome_1") == kept_total | v$data_row("kept_outcome_0") == kept_total) & kept_total > 0
      else if (s$outcome == "count") v$data_row("kept_count_0") == kept_total & kept_total > 0 else rep(FALSE, v$reps)
    wl <- lay$method == "data" & lay$contrast == "warnings"
    e1 <- expected_one_kept(s, v$reps)
    es <- expected_shared(s, v$reps)
    bc <- s$outcome != "gaussian"
    extra[[length(extra) + 1L]] <- data.frame(
      scenario = s$scenario, method = "", inference = "", scale = "", center = "",
      comparison = c("", if (bc) "", lay$comparison[wl]),
      contrast = c("replications with exactly one kept participant",
                   if (bc) {
                     if (s$outcome == "count") "replications whose kept participants all have a count of 0" else
                       "replications whose kept participants share an outcome"
                   },
                   rep("warnings counted by class", sum(wl))),
      replications = v$reps,
      failed = c(sum(kept_total == 1), if (bc) sum(shared), rowSums(v$estimate[wl, , drop = FALSE])),
      one = NA_integer_, statuses = "",
      expected = c(e1$expected, if (bc) es$expected, rep(NA_real_, sum(wl))),
      expected_basis = c(e1$basis, if (bc) es$basis, rep("", sum(wl))), stringsAsFactors = FALSE)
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
  if (nrow(bad)) {
    out$decisions$verdict <- paste0("void (an agreement check failed; the run is not used): ", out$decisions$verdict)
  }
  out$failures <- failures_table(fails, do.call(rbind, extra), failures)
  out$scenarios <- sc
  out
}
