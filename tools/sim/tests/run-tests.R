# Tests of the harness's own checks (issue #117). Usage:
#
#   Rscript tools/sim/tests/run-tests.R [--only GROUPS] [--work DIR] [--run DIR] [--bash PATH]
#
# Each case builds its input in the work folder (default: a new temporary
# folder), runs one harness script in a new R process (or the workflow's
# "Check the inputs" step in bash), and compares the outcome with the one
# expected. The groups (--only takes a comma-separated list; default all):
#
#   results  check-results.R: the MCSE rule on performance.csv written by the
#            contract's own sim_write_csv() (a missing note, written as NA,
#            is no note), the basis of decisions.csv, the protocol flag and
#            purpose, the file names a protocol's gate or test may hold, and,
#            in any run, the refusal of every name the harness writes after
#            the check (by its message), also in another case
#            (Preflight.csv, LOGS/, timing/Jobs.csv, Timing/). Two cases
#            record the limit of the name rule: it reads names only, so a
#            measure under an allowed name passes (README, "Adding a study",
#            item 4).
#   scan     scan-addresses.R on folders built here around a placeholder
#            address at example.org, which is assembled at run time and
#            written only into the work folder. Every "f-" folder must fail,
#            every "c-" folder pass, and no promise may be evaluated.
#            Seventeen "f-" folders must fail by a named rule (a NUL byte, a
#            gzip or zlib header, bytes that are not valid UTF-8), among
#            them compressed text without a NUL byte, valid UTF-8 text
#            that starts with a zlib header, a zlib stream of stored
#            blocks under 78 01, a gzip header after a UTF-8 byte-order
#            mark, and the 7 zlib headers outside the zlib rule that
#            cannot start UTF-8 text (each of its 7 files by the UTF-8
#            rule); the "c-" folders include UTF-8 text with
#            the characters the package prints, a UTF-8 byte-order mark,
#            empty files, text that starts with "x" but not with a zlib
#            header, and text that starts with a zlib header that the scan
#            does not refuse ("HK", "(S", "x "). One case records the limit
#            that the README states: the same stored blocks under 48 4b
#            ("HK") pass. Two cases read the text (phrases, not their
#            truth): the README's "Safety" section and the scanner's header
#            must say that the other zlib headers are "not in the zlib
#            rule", and they and the scanner's row under the README's
#            "Files" must say that the gzip and zlib rule applies after a
#            UTF-8 byte-order mark too.
#   sizing   assign-chunks.R: the allowance (plan-info.csv's, whatever the
#            protocol flag; refused if absent, below 1, or not a number,
#            or if given as a fifth argument), the 2- and 4-hour limits, a
#            task cost of 0, seconds per cost that R reads as 0 or as
#            infinite, and, by the script's own message, numbers of chunks
#            or workers that are not whole numbers in digits (2.5, 1e2, 010,
#            99999999999, " 2") and seconds per cost not in the workflow's
#            form (0x10).
#   inputs   the workflow's "Check the inputs" step, read from
#            .github/workflows/simulation-run.yaml and run with bash (--bash,
#            or bash on the PATH; skipped without one), among them numbers
#            that bash's arithmetic would misread (beyond 64 bits, or with a
#            leading zero). Its outputs go to files in the work folder, never
#            to the job's own. The registry's required commits (full SHAs
#            separated by spaces; the smoke study requires one), and, with
#            git, the step "Check the package commit" on a repository made
#            here: a gate or study run needs a commit on master that includes
#            its row's required commits, and a smoke run checks neither.
#   contract contract.R through tests/synthetic-study.R, copied with the
#            contract under test into a package folder of its own and run
#            with Rscript: what the plan records (the SHA-256 of the files
#            the study sources, the same with CRLF or LF line ends; task
#            1's agreement cost; the gate's allowance; the scenarios of a
#            subset, with the full table's streams; a test's task size),
#            the refusals of whole numbers (a task size, the replications,
#            a scenario number of a list, the workers, the smoke mode's
#            replications, a plan's recorded reps and subset, and the
#            study's seeds and task sizes) by the contract's own message,
#            without an R warning, also beyond R's integers and with white
#            space around the digits, and a leading zero by a message that
#            names that rule;
#            sim_verify_plan() after a sourced file changed; and, with git,
#            the clean-checkout rule and the plan options
#            of a gate or study run, and the commit read only where the
#            package copy is the top level of its repository (#162): HEAD
#            there, and a given commit checked against it; for a copy
#            inside another repository, "unknown" (or a given commit,
#            unchecked) in a test plan, never the outer HEAD, its gate and
#            study plans refused, and a gate plan made at a top level
#            refused there in the run stage (sim_verify_plan()); a gate
#            plan refused in a repository with no commit, and both
#            refusals in one with SHA-256 names (where git can make one);
#            and GIT_DIR ignored; and
#            the gate's seconds per unit of cost (sim_gate_default() on
#            timings made up here); and the binding of the tasks' parts
#            (sim_part() and sim_in_order(), on parts made up here, against
#            rbind() and order()): plain columns, a factor, a date, a list,
#            absent and empty parts, rows out of order, a missing `rep`, no
#            column `rep`, and the refusals, by their messages, of columns
#            or classes that differ between tasks, of a column `scenario`,
#            and of a number of rows that is not the plan's; and, in a new
#            process with a limit on R's vector heap, pieces that fit once
#            and not twice, which can be bound only if each column's are
#            let go before the next is bound.
#   replay   merge-chunks.R's replay list (rules a to d) on task files made
#            up here: 6 tasks in 1, 2, and 3 chunks, with costs such that
#            rules c and d must fall back to the lowest- and highest-
#            numbered chunks once every chunk has been chosen, and ties
#            broken by task id; and the plan's reps, which merge-chunks.R
#            must read in digits (4.0, 04, 99999999999 refused by its
#            message).
#   finalize finalize-results.R on a run's folders made up here: the first
#            task's start and the last task's finish (the earliest and the
#            latest, not the first and last rows), NA without the task
#            times, the sourced files' SHA-256 (NA for a plan of contract
#            2), and the refusal (by its message) of a file the study wrote
#            under a name the harness writes, also when the plan has none
#            to copy, and of a logs/ folder, also in another case (by a
#            message that names the file as the study wrote it).
#   local    tools/sim/run-local.R in a package folder made here, with the
#            harness under test and the synthetic study as a second study
#            beside smoke (needs pkgload; skipped without it): a new run of
#            the synthetic study; --resume and --rerun-chunk without
#            --study, which take the run's study from its plan; a --study
#            that names another study, refused before anything runs or
#            changes, for a synthetic run and for a smoke run (a full copy of
#            the synthetic run with its plan's study made smoke); a new run
#            without --study, a smoke run; and --rerun-chunk's chunk number
#            in at most four digits, with or without leading zeros (0002 is
#            chunk 0002).
#   fullsize tools/sim/merge-test.R in a package folder made here, with the
#            harness under test, on tests/merge-test-study.R, a study that
#            runs no replication, and its pattern
#            tests/merge-test-pattern.R (needs R alone): what a run of 6
#            replications writes and records (the counts and the row
#            sizes; a plan and envelopes that cannot be taken for a run's;
#            the made-up values by their stated rule; no state of the
#            generator; the summary's files, named and deleted; the times,
#            and the memory by phase; the same files in a second run); the
#            run stage's refusal of that plan; the refusal by the summary
#            of task files that are not the plan's, each once, or whose
#            results have a row too few; the limit on R's vector heap
#            (a summary stopped in the study's summarize(), one stopped
#            while the task files are read and bound, each by R's message;
#            results that fit under the limit once but not twice, whose
#            summary must finish, which it does only if the results are
#            held once while they are bound; the same files under a larger
#            limit, with the heap in use when summarize() starts; and a
#            limit R cannot set); a summary that
#            completes under the limit while its process's largest
#            resident memory is above it (skipped where the system does
#            not give that memory); an error of the summary, with no time
#            or heap for the writing, a stop while the summary's files are
#            written, and a summary that draws a random number; the
#            refusals, each by the script's message, of a pattern that
#            draws a random number or sets a seed, of patterns with other
#            rows or columns than the study's, of agreement and warning
#            rows whose `rep` is not among the task's replications (also
#            when it is another task's) or not in their order, of the
#            options, and of a study script that does not end with
#            sim_main(study); valid agreement and warning rows accepted
#            and stored with their rep (in a scenario's later task, in a task's
#            later replications, several for one replication); the
#            pattern's place without --pattern; that a run changes no
#            file of the package copy; --task-file, for each of the three
#            parts; the "Check the inputs" step of
#            .github/workflows/simulation-merge-test.yaml, run with bash
#            (skipped without one); and, with git, the commit the record
#            gives and the run stage's refusal in a checkout.
#   merge    merge-chunks.R on tampered copies of a finished run's plan/ and
#            chunks/ (--run DIR: the folder of a tools/sim/run-local.R run,
#            or the merge job's workspace; skipped without it), and
#            scan-addresses.R on the run's own plan/, chunks/, merged/,
#            replay/, results/, and logs/ (those that exist), which must
#            pass.
#
# Messages are printed without their "::error::" or "::warning::" prefix, so
# that a workflow log shows no annotation for an expected refusal; the scan
# cases print no message at all. The exit status is 1 if any case ends
# otherwise than expected. One R process computes at a time: the script
# under test, while this one waits (and, in the local group, run-local.R
# between them).

local({
  file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE)[1])
  assign("harness", normalizePath(file.path(dirname(file), ".."), winslash = "/"), envir = globalenv())
})
source(file.path(harness, "harness-lib.R"))

all_groups <- c("results", "scan", "sizing", "inputs", "contract", "replay", "finalize", "local", "fullsize", "merge")
opts <- list(only = paste(all_groups, collapse = ","), work = "", run = "", bash = "")
args <- commandArgs(trailingOnly = TRUE)
i <- 1L
while (i <= length(args)) {
  name <- sub("^--", "", args[[i]])
  if (!name %in% names(opts) || i == length(args)) h_fail("Unknown option, or no value: ", args[[i]], ".")
  opts[[name]] <- args[[i + 1L]]
  i <- i + 2L
}
groups <- strsplit(opts$only, ",", fixed = TRUE)[[1]]
if (length(setdiff(groups, all_groups))) h_fail("Unknown group: ", paste(setdiff(groups, all_groups), collapse = ", "), ".")
work <- if (nzchar(opts$work)) opts$work else tempfile("sim-tests-")
if (dir.exists(work) && length(list.files(work, all.files = TRUE, no.. = TRUE))) {
  h_fail("The work folder ", work, " must be empty or absent.")
}
dir.create(work, recursive = TRUE, showWarnings = FALSE)
work <- normalizePath(work, winslash = "/")
rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
cat("Harness tests: ", paste(groups, collapse = ", "), "; work folder ", work, ".\n", sep = "")

run_r <- function(script, args) {
  out <- suppressWarnings(system2(rscript, shQuote(c(file.path(harness, script), args)), stdout = TRUE, stderr = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0L else as.integer(attr(out, "status")), out = out)
}
last_line <- function(out) {
  out <- out[nzchar(trimws(out)) & out != "Execution halted"]
  if (length(out)) out[[length(out)]] else ""
}
with_env <- function(vars, code) {
  old <- Sys.getenv(names(vars), unset = NA, names = TRUE)
  do.call(Sys.setenv, as.list(vars))
  on.exit(for (n in names(old)) {
    if (is.na(old[[n]])) Sys.unsetenv(n) else do.call(Sys.setenv, stats::setNames(list(old[[n]]), n))
  })
  code
}
# "refuse" only when the script's own check stops it, with its message
# `msg` and no R warning before it; an R error further on is not a refusal
# by the check.
refusal <- function(r, msg) {
  if (r$status == 0L) return("accept")
  if (!any(grepl(msg, r$out, fixed = TRUE))) return("R error")
  if (any(grepl("Warning message", r$out, fixed = TRUE))) "R warning" else "refuse"
}
# A script in a new R process, run from the folder `dir`, with none of the
# contract's settings (and none of the synthetic study's) but those `set`
# gives.
sim_vars <- c("SOLOMONR_SMOKE_DIR", "SOLOMONR_SMOKE_REPS", "SOLOMONR_SIM_ROLE", "SOLOMONR_SIM_SCRIPT",
              "SOLOMONR_SIM_STAGE", "SOLOMONR_SIM_PURPOSE", "SOLOMONR_SIM_DESIGN", "SOLOMONR_SIM_REPS",
              "SOLOMONR_SIM_PLAN", "SOLOMONR_SIM_SUBSET", "SOLOMONR_SIM_TASK_SIZE", "SOLOMONR_SIM_PACKAGE_SHA",
              "SOLOMONR_SIM_TASKS", "SOLOMONR_SIM_OUT", "SOLOMONR_SIM_IN", "SOLOMONR_SIM_WORKERS",
              "HARNESS_TEST_VARIANT", "HARNESS_TEST_VERIFY", "HARNESS_TEST_ROWS", "HARNESS_TEST_PATTERN", "GIT_DIR")
run_from <- function(dir, script, args = character(), set = character()) {
  vars <- union(sim_vars, names(set))
  old_env <- Sys.getenv(vars, unset = NA, names = TRUE)
  old_wd <- setwd(dir)
  on.exit({
    setwd(old_wd)
    for (v in vars) if (is.na(old_env[[v]])) Sys.unsetenv(v) else do.call(Sys.setenv, stats::setNames(list(old_env[[v]]), v))
  })
  Sys.unsetenv(vars)
  if (length(set)) do.call(Sys.setenv, as.list(set))
  out <- suppressWarnings(system2(rscript, shQuote(c(script, args)), stdout = TRUE, stderr = TRUE))
  list(status = if (is.null(attr(out, "status"))) 0L else as.integer(attr(out, "status")), out = out)
}
# The `run: |` block of the step `name` of a workflow, whose lines are `y`,
# written to the file `path`.
workflow_step <- function(y, name, path) {
  indent <- function(x) nchar(sub("^( *).*$", "\\1", x))
  start <- grep(paste0("^ *- name: ", name, " *$"), y)
  if (length(start) != 1L) h_fail("The workflow has no single step \"", name, "\".")
  at <- start + which(grepl("^ *run: [|] *$", y[-seq_len(start)]))[[1]]
  body <- character()
  for (k in seq(at + 1L, length(y))) {
    if (nzchar(trimws(y[[k]])) && indent(y[[k]]) <= indent(y[[at]])) break
    body <- c(body, y[[k]])
  }
  body <- substring(body, min(indent(body[nzchar(trimws(body))])) + 1L)
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  con <- file(path, open = "wb"); writeLines(body, con, sep = "\n"); close(con)
  path
}
outcomes <- list()
record <- function(group, label, expected, got, note = "") {
  ok <- identical(expected, got)
  outcomes[[length(outcomes) + 1L]] <<- data.frame(group = group, case = label, expected = expected, got = got,
                                                   ok = ok, stringsAsFactors = FALSE)
  note <- gsub("::(error|warning)::", "\\1: ", note)
  cat(sprintf("%-8s %-58s %-9s %s%s\n", group, label, got,
              if (ok) "ok" else paste0("NOT AS EXPECTED (", expected, ")"),
              if (nzchar(note)) paste0("  ", substr(note, 1, 160)) else ""))
}
skip <- function(group, why) cat(sprintf("%-8s skipped: %s\n", group, why))

# ---- results: check-results.R ------------------------------------------------

if ("results" %in% groups) local({
  contract <- new.env()
  sys.source(file.path(harness, "contract.R"), envir = contract)
  n <- 0L
  # A plan folder (plan-info.csv) and a results folder with agreement.csv
  # and the given files: data frames written by sim_write_csv(), .rds files
  # by saveRDS(), anything else as text.
  make <- function(protocol, purpose, design = "run", files = list(), agreement = TRUE) {
    n <<- n + 1L
    d <- file.path(work, "results", sprintf("r%02d", n))
    h_write_kv(c(contract = "2", protocol = protocol, purpose = purpose, design = design),
               file.path(d, "plan", "plan-info.csv"))
    res <- file.path(d, "results")
    dir.create(res, recursive = TRUE, showWarnings = FALSE)
    if (agreement) contract$sim_write_csv(data.frame(check = "a1", passed = TRUE), file.path(res, "agreement.csv"))
    for (nm in names(files)) {
      f <- file.path(res, nm)
      dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
      x <- files[[nm]]
      if (is.data.frame(x)) contract$sim_write_csv(x, f) else if (grepl("[.]rds$", nm)) saveRDS(x, f) else writeLines(x, f)
    }
    d
  }
  # With `msg`, "refuse" only by that message (refusal()).
  check <- function(label, d, purpose, flag, expected, msg = NULL) {
    r <- run_r("check-results.R", c(file.path(d, "results"), purpose, flag, file.path(d, "plan")))
    got <- if (is.null(msg)) { if (r$status == 0L) "accept" else "refuse" } else refusal(r, msg)
    record("results", label, expected, got, last_line(r$out))
  }
  perf <- function(mcse, note) {
    data.frame(scenario = 1L, method = "T0", contrast = "x", measure = "bias", estimate = 0.1,
               mcse = mcse, mcse_note = note, n_success = 20L, stringsAsFactors = FALSE)
  }
  mcse_cases <- list(
    list("MCSE NA, note NA (missing)", perf(NA_real_, NA_character_), "refuse"),
    list("MCSE 0, note NA", perf(0, NA_character_), "refuse"),
    list("MCSE NA, note empty", perf(NA_real_, ""), "refuse"),
    list("MCSE NA, note blanks", perf(NA_real_, "   "), "refuse"),
    list("MCSE NaN, note NA", perf(NaN, NA_character_), "refuse"),
    list("MCSE Inf, note NA", perf(Inf, NA_character_), "refuse"),
    list("MCSE -0.1, note NA", perf(-0.1, NA_character_), "refuse"),
    list("MCSE NA, note tab, NA, newline", perf(NA_real_, "\tNA\n"), "refuse"),
    list("MCSE NA, note as a factor NA", transform(perf(NA_real_, NA_character_), mcse_note = factor(NA_character_)), "refuse"),
    list("15 rows with an MCSE, 1 with neither", rbind(perf(0.01, "")[rep(1L, 15L), ], perf(NA_real_, NA_character_)), "refuse"),
    list("MCSE NA, note given", perf(NA_real_, "no replication succeeded"), "accept"),
    list("MCSE 0.01, note NA", perf(0.01, NA_character_), "accept"),
    list("performance.csv without mcse_note", perf(0.01, "x")[, -7], "refuse"))
  for (cs in mcse_cases) {
    check(cs[[1]], make("FALSE", "test", files = list(performance.csv = cs[[2]])), "test", "FALSE", cs[[3]])
  }
  dec <- function(...) data.frame(rule = "r1", verdict = "pass", ..., stringsAsFactors = FALSE)
  check("decisions.csv without mcse, threshold, or p_value",
        make("FALSE", "test", files = list(decisions.csv = dec())), "test", "FALSE", "refuse")
  check("decisions.csv with a row that gives no number",
        make("FALSE", "test", files = list(decisions.csv = rbind(dec(threshold = 0.1), dec(threshold = NA)))),
        "test", "FALSE", "refuse")
  check("decisions.csv with a basis in every row",
        make("FALSE", "test", files = list(decisions.csv = rbind(dec(threshold = 0.1, p_value = NA),
                                                                 dec(threshold = NA, p_value = 0.03)))),
        "test", "FALSE", "accept")
  check("no agreement.csv", make("FALSE", "test", agreement = FALSE), "test", "FALSE", "refuse")
  check("registry flag TRUE, plan flag FALSE", make("FALSE", "test"), "test", "TRUE", "refuse")
  check("registry flag \"yes\"", make("TRUE", "test"), "test", "yes", "refuse")
  check("purpose test, plan purpose gate", make("FALSE", "gate", "gate"), "test", "FALSE", "refuse")

  # A protocol's test or gate run: file names.
  allowed <-list(`run-information.csv` = data.frame(item = "permutations", value = "999"),
                  summary.rds = list(agreement = data.frame(check = "a1")),
                  `timing/task-times.csv` = data.frame(task_id = "s0001-t0001", elapsed = 1))
  extra <- function(...) c(allowed, list(...))
  check("protocol test: agreement, run information, timing", make("TRUE", "test", files = allowed), "test", "TRUE", "accept")
  # The names finalize-results.R and the workflow write after this check
  # (finding 2 of review 3): in the results at check time, only the study
  # can have written them, in any run.
  later <- list(manifest.csv = data.frame(task_id = "s0001-t0001"), completeness.csv = data.frame(x = 1),
                software.csv = data.frame(kind = "r", name = "version", value = "4.6.1"),
                replay.csv = data.frame(x = 1), preflight.csv = data.frame(check = "c", passed = TRUE),
                `logs/plan-log.txt` = "log", `logs/coverage.txt` = c("scenario,method,coverage", "1,T0,0.947"),
                `timing/jobs.csv` = data.frame(chunk = "0001"),
                `timing/plan-job.csv` = data.frame(item = "chunk", value = "plan"),
                `timing/merge-job.csv` = data.frame(item = "chunk", value = "merge"),
                `timing/rng-fingerprint.txt` = "fingerprint", `timing/sessionInfo-0001.txt` = "session")
  taken <- "under names that the harness writes after this check"
  for (nm in names(later)) {
    check(paste0("protocol test: ", nm, ", a harness name"), make("TRUE", "test", files = c(allowed, later[nm])),
          "test", "TRUE", "refuse", taken)
  }
  d <- make("TRUE", "test", files = allowed)
  dir.create(file.path(d, "results", "logs"))
  check("protocol test: an empty logs/ folder", d, "test", "TRUE", "refuse", taken)
  check("test run, not a protocol: preflight.csv", make("FALSE", "test", files = later["preflight.csv"]),
        "test", "FALSE", "refuse", taken)
  coverage <- c("scenario,method,coverage", "1,T0,0.947")
  check("review 3's case: preflight.csv and logs/coverage.txt of the study",
        make("TRUE", "test", files = extra(preflight.csv = coverage, `logs/coverage.txt` = coverage)),
        "test", "TRUE", "refuse", taken)
  check("protocol test: coverage.csv", make("TRUE", "test", files = extra(coverage.csv = data.frame(coverage = 0.9))),
        "test", "TRUE", "refuse")
  check("protocol test: performance.csv", make("TRUE", "test", files = extra(performance.csv = perf(0.01, ""))),
        "test", "TRUE", "refuse")
  check("protocol test: failures.csv", make("TRUE", "test", files = extra(failures.csv = data.frame(n = 1))),
        "test", "TRUE", "refuse")
  check("protocol test: timing/sub/x.csv", make("TRUE", "test", files = extra(`timing/sub/x.csv` = data.frame(x = 1))),
        "test", "TRUE", "refuse")
  check("protocol test: logs/rates.csv", make("TRUE", "test", files = extra(`logs/rates.csv` = data.frame(x = 1))),
        "test", "TRUE", "refuse")
  check("protocol gate with timing/gate-projection.csv",
        make("TRUE", "gate", "gate", files = extra(`timing/gate-projection.csv` = data.frame(reps = 100))),
        "gate", "TRUE", "accept")
  check("protocol gate without timing/gate-projection.csv", make("TRUE", "gate", "gate", files = allowed),
        "gate", "TRUE", "refuse")
  # The limit: names only (finding [10] of fix2, README item 4).
  check("limit, names only: timing/coverage.csv passes",
        make("TRUE", "test", files = extra(`timing/coverage.csv` = data.frame(coverage = 0.9))), "test", "TRUE", "accept")
  check("limit, names only: an agreement column coverage passes",
        make("TRUE", "test", files = extra(agreement.csv = data.frame(check = "a1", coverage_s1 = 0.9))),
        "test", "TRUE", "accept")
  # A protocol's study run.
  study_files <- list(performance.csv = perf(0.01, ""), decisions.csv = dec(threshold = 0.1),
                      `run-information.csv` = data.frame(item = "permutations", value = "999"))
  check("protocol study run: performance, decisions, run information",
        make("TRUE", "study", files = study_files), "study", "TRUE", "accept")
  check("protocol study run without decisions.csv",
        make("TRUE", "study", files = study_files[-2]), "study", "TRUE", "refuse")
  check("protocol study run: preflight.csv of the study",
        make("TRUE", "study", files = c(study_files, later["preflight.csv"])), "study", "TRUE", "refuse", taken)
  check("protocol study run: logs/coverage.txt of the study",
        make("TRUE", "study", files = c(study_files, later["logs/coverage.txt"])), "study", "TRUE", "refuse", taken)
  # The same names in another case (review round 1): a file system that
  # ignores case makes them the harness's files, and on one that does not
  # the results would hold both. Timing/ is timing/ spelled otherwise.
  variants <- c("Preflight.csv", "PREFLIGHT.CSV", "Manifest.csv", "replay.CSV", "LOGS/coverage.txt",
                "Logs/plan-log.txt", "timing/Jobs.csv", "timing/sessioninfo-0001.txt", "timing/sessionInfo-0001.TXT",
                "timing/RNG-fingerprint.txt", "Timing/coverage.csv")
  for (nm in variants) {
    check(paste0("protocol study run: ", nm, ", another case"),
          make("TRUE", "study", files = c(study_files, stats::setNames(list(coverage), nm))), "study", "TRUE", "refuse",
          taken)
  }
  check("protocol test: timing/Jobs.csv, another case",
        make("TRUE", "test", files = extra(`timing/Jobs.csv` = data.frame(chunk = "0001"))), "test", "TRUE", "refuse", taken)
  for (nm in c("Preflight.csv", "LOGS/coverage.txt")) {
    check(paste0("test run, not a protocol: ", nm, ", another case"),
          make("FALSE", "test", files = stats::setNames(list(coverage), nm)), "test", "FALSE", "refuse", taken)
  }
})

# ---- scan: scan-addresses.R --------------------------------------------------

# The cases are built at the top level, not in local(): a closure, formula,
# or environment made in a function would carry that function's frame,
# which holds the placeholder address, so that the clean cases would fail.
# The global environment is saved by reference, and the scan stops there.
if ("scan" %in% groups) {
  root <- file.path(work, "scan")
  dir.create(root, recursive = TRUE)
  marker <- file.path(work, "scan-promise-evaluated.txt")
  A <- paste0("someone", "@", "example", ".org")
  P <- paste0("someone", "%40", "example", ".org")
  case <- function(name) { d <- file.path(root, name); dir.create(d, recursive = TRUE); d }
  put <- function(d, f, txt) writeLines(txt, file.path(d, f), useBytes = TRUE)
  utf16 <- function(x, to) iconv(x, "UTF-8", to, toRaw = TRUE)[[1]]

  # Each of these must fail.
  put(case("f-01-text"), "a.txt", c("clean", paste("contact", A)))
  saveRDS(list(x = c("clean", A)), file.path(case("f-02-rds-value"), "a.rds"))
  put(case("f-03-file-name"), paste0("name-", A, ".txt"), "clean")
  d <- case("f-04-folder-name"); dir.create(file.path(d, paste0("dir-", A))); put(file.path(d, paste0("dir-", A)), "a.txt", "clean")
  con <- gzfile(file.path(case("f-05-gz"), "a.csv.gz"), "w"); writeLines(c("x", A), con); close(con)
  x <- A; save(x, file = file.path(case("f-06-rda"), "a.rda"))
  saveRDS(local({ secret <- A; function() 1 }), file.path(case("f-07-closure-environment"), "a.rds"))
  v <- c(1, 2); names(v) <- c("a", A)
  saveRDS(list(n = structure(1:2, extra = v)), file.path(case("f-08-numeric-attribute-names"), "a.rds"))
  writeBin(c(as.raw(c(0xff, 0xfe)), utf16(paste("contact", A), "UTF-16LE")), file.path(case("f-09-utf16le-bom"), "a.txt"))
  writeBin(utf16(A, "UTF-16LE"), file.path(case("f-10-utf16le-no-bom"), "a.txt"))
  writeBin(c(as.raw(c(0xfe, 0xff)), utf16("clean", "UTF-16BE")), file.path(case("f-11-utf16be-bom"), "a.txt"))
  put(case("f-12-percent-encoded"), "a.txt", paste("contact", P))
  put(case("f-13-percent-encoded-upper"), "a.txt", paste0("someone", "%40", "EXAMPLE", ".ORG"))
  put(case("f-14-percent-in-file-name"), paste0(P, ".txt"), "clean")
  writeBin(c(charToRaw("clean"), as.raw(0L), charToRaw("text")), file.path(case("f-15-nul-byte"), "a.txt"))
  saveRDS(list(model = local({ secret <- A; y ~ x })), file.path(case("f-16-formula-environment"), "a.rds"))
  outer_env <- new.env(parent = globalenv()); assign("secret", A, outer_env)
  g <- function() 1; environment(g) <- new.env(parent = outer_env)
  saveRDS(g, file.path(case("f-17-parent-environment"), "a.rds"))
  h <- function(x) function() x
  saveRDS(eval(bquote(h({ writeLines("evaluated", .(marker)); .(A) }))), file.path(case("f-18-argument-promise"), "a.rds"))
  e <- new.env(); eval(bquote(delayedAssign("p", .(A), assign.env = e)))
  g <- function() 1; environment(g) <- e; saveRDS(g, file.path(case("f-19-delayed-promise"), "a.rds"))
  e <- new.env(parent = globalenv()); makeActiveBinding("ab", eval(bquote(function() .(A))), e)
  saveRDS(list(e = e), file.path(case("f-20-active-binding"), "a.rds"))
  saveRDS(list(r = charToRaw(paste("x", A))), file.path(case("f-21-raw-vector"), "a.rds"))
  saveRDS(structure(1, info = list(list(note = A))), file.path(case("f-22-list-attribute"), "a.rds"))
  df <- data.frame(a = 1); names(df) <- A; saveRDS(df, file.path(case("f-23-column-name"), "a.rds"))
  saveRDS(factor(c("a", A)), file.path(case("f-24-factor-level"), "a.rds"))
  dots <- function(...) function() list(...)
  saveRDS(eval(bquote(dots(.(A)))), file.path(case("f-25-dots-promise"), "a.rds"))
  put(case("f-26-no-extension"), "README", "clean")
  writeLines("tmp", file.path(case("f-27-tmp-file"), "s0001-t0001.rds.tmp"))
  saveRDS(list(A), file.path(case("f-28-xz-rds"), "a.rds"), compress = "xz")
  saveRDS(list(A), file.path(case("f-29-bzip2-rds"), "a.rds"), compress = "bzip2")
  methods::setClass("SimTestHolder", methods::representation(s = "character"), where = globalenv())
  saveRDS(methods::new("SimTestHolder", s = A), file.path(case("f-30-s4-slot"), "a.rds"))
  deep <- A; for (k in 1:3000) deep <- list(deep); saveRDS(deep, file.path(case("f-31-deep-nesting"), "a.rds"))
  ex <- new.env(); eval(parse(text = paste0("f <- function() {\n  # ", A, "\n  1\n}"), keep.source = TRUE), envir = ex)
  saveRDS(ex$f, file.path(case("f-32-source-comment"), "a.rds"))
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw(A)), file.path(case("f-33-utf8-bom"), "a.txt"))
  saveRDS(data.frame(v = 1, row.names = A), file.path(case("f-34-row-names"), "a.rds"))
  saveRDS(stats::setNames(list(1), A), file.path(case("f-35-list-names"), "a.rds"))
  saveRDS(list(as.name(A)), file.path(case("f-36-symbol"), "a.rds"))
  saveRDS(as.expression(list(as.name("x"), A)), file.path(case("f-37-expression"), "a.rds"))
  # A short zlib stream (memCompress(type = "gzip")) that holds a NUL byte,
  # which fails it before the header rule.
  writeBin(memCompress(charToRaw(paste(rep(A, 3), collapse = " ")), "gzip"), file.path(case("f-38-nul-byte-in-zlib-text"), "a.txt"))
  put(case("f-39-hidden-file"), ".hidden.txt", A)
  put(case("f-40-upper-case-extension"), "A.TXT", A)
  writeBin(c(charToRaw("caf"), as.raw(0xe9), charToRaw(paste0(" ", A))), file.path(case("f-41-latin1-byte"), "a.txt"))
  e <- new.env(); assign(A, 1, envir = e); g <- function() 1; environment(g) <- e
  saveRDS(g, file.path(case("f-42-binding-name"), "a.rds"))
  g <- function(x) x; formals(g) <- list(x = A); environment(g) <- new.env()
  saveRDS(g, file.path(case("f-43-default-argument"), "a.rds"))
  k <- function(...) environment(); e <- eval(bquote(k(.(A))))
  g <- function() 1; environment(g) <- e; saveRDS(g, file.path(case("f-44-dots-environment"), "a.rds"))
  saveRDS(structure(list(1), comment = A), file.path(case("f-45-comment-attribute"), "a.rds"))
  saveRDS(list(z = 1i, env = list2env(list(k = list(deeper = A)))), file.path(case("f-46-environment-in-list"), "a.rds"))
  file.create(file.path(case("f-47-empty-rds"), "a.rds"))
  # Compressed text without a NUL byte (finding 3 of review 3): the first of
  # these zlib streams that holds no NUL byte and no UTF-16 byte-order mark
  # (k = 79 on R 4.6.1 for Windows: 367 bytes, 78 9c).
  set.seed(1)
  for (k in 1:300) {
    z <- memCompress(charToRaw(paste0(paste(sample(c(letters, " ", 0:9), 400 + k, TRUE), collapse = ""), " contact ", A)), "gzip")
    if (!any(z == as.raw(0L)) && !any(vapply(list(c(0xff, 0xfe), c(0xfe, 0xff)), function(b) identical(z[1:2], as.raw(b)), TRUE))) break
  }
  writeBin(z, file.path(case("f-48-zlib-text-without-nul"), "a.txt"))
  writeBin(c(as.raw(c(0x1f, 0x8b)), charToRaw("clean text")), file.path(case("f-49-gzip-header"), "a.txt"))
  # A real gzip file: its header holds NUL bytes (bytes 4 to 9), so the NUL
  # rule, which runs first, refuses it; f-49 tests the gzip-header rule.
  con <- gzfile(file.path(case("f-50-gzip-file-nul-in-header"), "a.txt"), "w"); writeLines(c("x", A), con); close(con)
  writeBin(c(as.raw(c(0x78, 0x01)), charToRaw("clean")), file.path(case("f-51-zlib-header-78-01"), "a.txt"))
  put(case("f-52-zlib-header-78-5e-text-x-caret"), "a.txt", "x^2 is the square of x")
  writeBin(c(as.raw(c(0x78, 0xda, 0x80)), charToRaw("clean")), file.path(case("f-53-zlib-header-78-da-valid-utf8"), "a.csv"))
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf, 0x78, 0x5e)), charToRaw("clean")), file.path(case("f-54-utf8-bom-then-zlib-header"), "a.json"))
  writeBin(c(charToRaw("caf"), as.raw(0xe9), charToRaw(" au lait")), file.path(case("f-55-not-utf8-latin1"), "a.txt"))
  writeBin(c(charToRaw("a,b\n1,"), as.raw(c(0xed, 0xa0, 0x80)), charToRaw("\n")), file.path(case("f-56-not-utf8-surrogate"), "a.csv"))
  writeBin(c(charToRaw("{\"a\": \""), as.raw(c(0xc0, 0xaf)), charToRaw("\"}")), file.path(case("f-57-not-utf8-overlong"), "a.json"))
  # The ends of the valid UTF-8 text that the zlib header 78 da refuses
  # (review round 2): "x" and U+06BF, and a UTF-8 byte-order mark, "x", and
  # U+0680. c-10 holds the characters next to them, which pass.
  writeBin(c(as.raw(c(0x78, 0xda, 0xbf)), charToRaw(" clean text\n")), file.path(case("f-58-zlib-header-78-da-x-u06bf"), "a.txt"))
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf, 0x78, 0xda, 0x80)), charToRaw(" clean text\n")),
           file.path(case("f-59-utf8-bom-then-x-u0680"), "a.csv"))
  # A zlib stream of two stored deflate blocks that split the address at
  # its "@" (review round 2): LEN 30 41 and NLEN cf be are valid UTF-8,
  # and k is the first number that makes every byte of the Adler-32 one of
  # 01 to 7f, so the stream is valid UTF-8 without a NUL byte. Under the
  # header 78 01 (f-60) the zlib rule must refuse it; under 48 4b ("HK", a
  # 4 KB window) it passes, the limit that the README's Safety section
  # states (the "limit:" case below).
  stored <- function(hdr) {
    n <- 0x4130
    at <- regexpr("@", A, fixed = TRUE)
    for (k in 0:5000) {
      p1 <- paste("note", k, "contact", substr(A, 1L, at - 1L))
      d1 <- charToRaw(paste0(strrep(" ", n - nchar(p1)), p1))
      p2 <- paste(substr(A, at, nchar(A)), "end")
      d2 <- charToRaw(paste0(p2, strrep(" ", n - nchar(p2))))
      v <- as.numeric(c(d1, d2))
      a1 <- (1 + sum(v)) %% 65521
      a2 <- (length(v) + sum(rev(seq_along(v)) * v)) %% 65521
      ad <- c(a2 %/% 256, a2 %% 256, a1 %/% 256, a1 %% 256)
      if (all(ad >= 1 & ad <= 127)) break
    }
    blk <- as.raw(c(0x30, 0x41, 0xcf, 0xbe))
    c(as.raw(hdr), as.raw(0x20), blk, d1, as.raw(0x21), blk, d2, as.raw(ad))
  }
  zs <- list(`78 01` = stored(c(0x78, 0x01)), `48 4b` = stored(c(0x48, 0x4b)))
  writeBin(zs[["78 01"]], file.path(case("f-60-stored-zlib-blocks-78-01"), "a.txt"))
  # The valid zlib headers without a preset dictionary (RFC 1950: CM 8,
  # CINFO 0 to 7, FDICT clear, CMF * 256 + FLG a multiple of 31) that the
  # zlib rule leaves out and whose second byte is a UTF-8 continuation byte
  # (80 to bf; review round 3). No valid UTF-8 text starts with one, so the
  # UTF-8 rule must refuse each of the 7 files (the README's count, under
  # "Safety").
  zl <- expand.grid(cmf = as.integer(0x08 + 16 * (0:7)), flg = 0:255)
  zl <- zl[bitwAnd(zl$flg, 0x20L) == 0L & (zl$cmf * 256L + zl$flg) %% 31L == 0L, ]
  zl <- zl[!(zl$cmf == 0x78 & zl$flg %in% c(0x01, 0x5e, 0x9c, 0xda)) & zl$flg >= 0x80 & zl$flg <= 0xbf, ]
  d <- case("f-61-zlib-headers-outside-the-rule-not-utf8")
  for (k in seq_len(nrow(zl))) {
    writeBin(c(as.raw(c(zl$cmf[[k]], zl$flg[[k]])), charToRaw(" clean text\n")),
             file.path(d, sprintf("z%02x%02x.txt", zl$cmf[[k]], zl$flg[[k]])))
  }
  # A UTF-8 byte-order mark, then a gzip header (review round 3): the
  # header rule reads past the mark, as f-54 and f-59 show for zlib
  # headers. These bytes are not valid UTF-8 either (8b is a continuation
  # byte), so only the message tells the two rules apart.
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf, 0x1f, 0x8b)), charToRaw("clean text\n")),
           file.path(case("f-62-utf8-bom-then-gzip-header"), "a.txt"))
  # The rule each of these must fail by (a part of its message); the other
  # "f-" folders need only fail.
  scan_rule <- c(`f-15-nul-byte` = "holds a NUL byte", `f-38-nul-byte-in-zlib-text` = "holds a NUL byte",
                 `f-50-gzip-file-nul-in-header` = "holds a NUL byte",
                 `f-48-zlib-text-without-nul` = "starts with a zlib header (78 9c)",
                 `f-49-gzip-header` = "starts with a gzip header (1f 8b)",
                 `f-51-zlib-header-78-01` = "starts with a zlib header (78 01)",
                 `f-52-zlib-header-78-5e-text-x-caret` = "starts with a zlib header (78 5e)",
                 `f-53-zlib-header-78-da-valid-utf8` = "starts with a zlib header (78 da)",
                 `f-54-utf8-bom-then-zlib-header` = "starts with a zlib header (78 5e)",
                 `f-55-not-utf8-latin1` = "is not valid UTF-8", `f-56-not-utf8-surrogate` = "is not valid UTF-8",
                 `f-57-not-utf8-overlong` = "is not valid UTF-8",
                 `f-58-zlib-header-78-da-x-u06bf` = "starts with a zlib header (78 da)",
                 `f-59-utf8-bom-then-x-u0680` = "starts with a zlib header (78 da)",
                 `f-60-stored-zlib-blocks-78-01` = "starts with a zlib header (78 01)",
                 `f-61-zlib-headers-outside-the-rule-not-utf8` = "is not valid UTF-8",
                 `f-62-utf8-bom-then-gzip-header` = "starts with a gzip header (1f 8b)")

  # Each of these must pass.
  put(case("c-01-plain"), "a.txt", c("pkgload@1.5.3", "cran::MASS@7.3-66", "x86_64-pc-linux-gnu",
                                     "JUhalt/solomonR/.github/workflows/simulation-run.yaml@refs/heads/master",
                                     "JUhalt/solomonR/.github/workflows/simulation-run.yaml@refs/pull/149/merge",
                                     "a@b", "an at sign @ alone", "1.5e-05"))
  e <- new.env(); eval(bquote(delayedAssign("q", writeLines("evaluated", .(marker)), assign.env = e)))
  g <- function() 1; environment(g) <- e; saveRDS(g, file.path(case("c-02-promise-not-evaluated"), "a.rds"))
  saveRDS(local({ dd <- data.frame(x = 1:20, y = (1:20)^1.1); stats::lm(y ~ x, data = dd) }),
          file.path(case("c-03-lm-fit"), "a.rds"))
  saveRDS(list(f = function(x) x + 1), file.path(case("c-04-closure-of-global"), "a.rds"))
  d <- case("c-05-mixed")
  saveRDS(list(f = function(x) x + 1, fo = y ~ x, df = data.frame(a = 1:3, b = letters[1:3]),
               e = local({ z <- 1; environment() })), file.path(d, "b.rds"))
  writeLines('["0001"]', file.path(d, "chunks.json"))
  utils::write.csv(data.frame(a = 1), file.path(d, "c.csv"), row.names = FALSE)
  # UTF-8 text with the characters the package prints (chi squared, Delta,
  # the en dash, the double dagger, accented letters) and a 4-byte character.
  d <- case("c-06-utf8-text")
  put(d, "a.txt", c("\u03c7\u00b2(1) = 3.84, p = .05", "\u0394 = 0.2 \u2013 0.5, \u03b7\u00b2 = .01",
                    "Note\u2021 caf\u00e9 \u00f8 \u017e \u0107", "\U0001F600 four bytes"))
  put(d, "b.csv", c("\"label\",\"value\"", "\"\u03c7\u00b2\",3.84", "\"\u0394\u2013\",0.2"))
  put(d, "c.json", "{\"label\": \"\u0394 \u2013 \u03b7\u00b2\"}")
  d <- case("c-07-utf8-bom")
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw("clean \u03c7\u00b2\n")), file.path(d, "a.txt"))
  writeBin(c(as.raw(c(0xef, 0xbb, 0xbf)), charToRaw("\"a\",\"b\"\n1,2\n")), file.path(d, "b.csv"))
  d <- case("c-08-empty-files")
  file.create(file.path(d, c("a.txt", "b.csv", "c.json")))
  # Text that starts with "x", but not with a zlib header.
  d <- case("c-09-text-starting-with-x")
  put(d, "a.csv", c("x,y", "1,2"))
  writeBin(charToRaw("x"), file.path(d, "b.txt"))
  put(d, "c.json", "x")
  # Valid UTF-8 text next to the starts that the zlib headers 78 01, 78 5e,
  # and 78 da refuse (review round 2): "x" and U+0002, "x]", "x_", "x" and
  # U+067F, and "x" and U+06C0. None of them is a zlib header.
  d <- case("c-10-text-next-to-the-zlib-headers")
  nxt <- list(a.txt = c(0x78, 0x02), b.txt = c(0x78, 0x5d), c.csv = c(0x78, 0x5f), d.txt = c(0x78, 0xd9, 0xbf),
              e.json = c(0x78, 0xdb, 0x80))
  for (fn in names(nxt)) writeBin(c(as.raw(nxt[[fn]]), charToRaw(" clean text\n")), file.path(d, fn))
  # Text that starts with a valid zlib header that the scan does not refuse
  # (review round 2): another window ("HK", "(S", "X" and a tab, "H" and a
  # carriage return, "(" and chi), or a preset dictionary ("x "). The
  # README states this limit and the reason.
  d <- case("c-11-text-starting-with-other-zlib-headers")
  put(d, "a.txt", c("HK clean text", "line 2"))
  put(d, "b.txt", "(S clean text)")
  put(d, "c.txt", c("X\tY", "1\t2"))
  writeBin(charToRaw("H\r\n1\r\n"), file.path(d, "d.csv"))
  put(d, "e.txt", "(\u03c7\u00b2 = 3.84)")
  put(d, "f.json", "x y")

  scan_out <- list()
  for (d in sort(list.dirs(root, recursive = FALSE))) {
    r <- run_r("scan-addresses.R", d)
    got <- if (r$status == 0L) "pass" else "fail"
    name <- basename(d)
    scan_out[[name]] <- r$out
    if (name %in% names(scan_rule) && got == "fail" && !any(grepl(scan_rule[[name]], r$out, fixed = TRUE))) {
      got <- "fail, another rule"
    }
    record("scan", name, if (startsWith(name, "c-")) "pass" else "fail", got)
  }
  # f-61's folder fails if one file does; each of its 7 must.
  record("scan", "f-61: each of the 7 files not valid UTF-8", "7 of 7",
         sprintf("%d of %d", sum(grepl("is not valid UTF-8", scan_out[["f-61-zlib-headers-outside-the-rule-not-utf8"]],
                                       fixed = TRUE)), nrow(zl)))
  r <- run_r("scan-addresses.R", file.path(root, "no-such-folder"))
  record("scan", "a missing path", "fail", if (r$status == 0L) "pass" else "fail")
  r <- run_r("scan-addresses.R", c(file.path(root, "c-01-plain"), file.path(root, "no-such-file.txt")))
  record("scan", "a clean folder and a missing file", "fail", if (r$status == 0L) "pass" else "fail")
  record("scan", "no promise evaluated by any scan", "no", if (file.exists(marker)) "yes" else "no")
  # The stored-block streams are what they are meant to be: valid UTF-8,
  # no NUL byte, and memDecompress() gives text with the address.
  built <- vapply(zs, function(b) {
    txt <- tryCatch(rawToChar(memDecompress(b, type = "gzip")), error = function(e) "")
    validUTF8(rawToChar(b)) && !any(b == as.raw(0L)) && grepl(A, txt, fixed = TRUE)
  }, TRUE)
  record("scan", "stored zlib blocks: valid UTF-8, no NUL, inflated address", "yes", if (all(built)) "yes" else "no")
  # The limit (README, Safety): under 48 4b the scan does not refuse the
  # stream. If it starts to, this case fails, and the README and the
  # scanner's header must say so.
  d <- file.path(work, "scan-limit", "zlib-48-4b")
  dir.create(d, recursive = TRUE)
  writeBin(zs[["48 4b"]], file.path(d, "a.txt"))
  r <- run_r("scan-addresses.R", d)
  record("scan", "limit: stored zlib blocks under 48 4b pass", "pass", if (r$status == 0L) "pass" else "fail")
  # The text (review round 3): what the README and the scanner's header say
  # of the scan's rules. These cases read phrases, not their truth; the
  # cases above test the code. The "Safety" section and the header must
  # say that the other zlib headers are "not in the zlib rule", and
  # neither that they are "not refused": the UTF-8 rule refuses 7 of them
  # (f-61). The gzip and zlib rule reads past a UTF-8 byte-order mark (f-54,
  # f-59, f-62), and the scanner's row under "Files", the "Safety" section,
  # and the header must say so where they name the rule.
  local({
    lines_of <- function(f) if (file.exists(f)) readLines(f, warn = FALSE) else character()
    flat <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))
    readme <- lines_of(file.path(harness, "README.md"))
    from <- match("## Safety", readme)
    to <- if (is.na(from)) NA else from + match(TRUE, startsWith(readme[-seq_len(from)], "## "))
    safety <- if (is.na(from)) "" else flat(readme[from:(if (is.na(to)) length(readme) else to - 1L)])
    scanner <- lines_of(file.path(harness, "scan-addresses.R"))
    header <- flat(sub("^#", "", scanner[seq_len(match(FALSE, startsWith(scanner, "#"), nomatch = length(scanner) + 1L) - 1L)]))
    other <- function(x) grepl("zlib headers [^.]*are not in the zlib rule", x) && !grepl("zlib headers [^.]*are not refused", x)
    record("scan", "text: other zlib headers \"not in the zlib rule\"", "yes",
           if (other(safety) && other(header)) "yes" else "no")
    bom <- "(after a UTF-8 byte-order mark, if it has one)"
    row <- flat(readme[startsWith(readme, "| `scan-addresses.R` |")])
    said <- c(grepl(paste("at its start", bom), row, fixed = TRUE),
              grepl(paste("starts", bom, "with a gzip header"), safety, fixed = TRUE),
              grepl(paste("starts", bom, "with `x^`"), safety, fixed = TRUE),
              grepl(paste("starts", bom, "with a gzip header"), header, fixed = TRUE),
              grepl(paste0("starts ", bom, " with \"x^\""), header, fixed = TRUE))
    record("scan", "text: the gzip and zlib rule after a byte-order mark", "yes", if (all(said)) "yes" else "no")
  })
  rm(A, P, deep, x, v, df, ex, outer_env, e, g, h, k, dots, z, con, scan_rule, nxt, fn, stored, zs, built, zl, scan_out)
}

# ---- sizing: assign-chunks.R -------------------------------------------------

if ("sizing" %in% groups) local({
  n <- 0L
  # A plan of one task; plan-info.csv as the contract writes it, with the
  # study's allowance (NA leaves the item out, as in a plan of contract 2).
  plan <- function(protocol, purpose, allowance, cost = "1") {
    n <<- n + 1L
    d <- file.path(work, "sizing", sprintf("p%02d", n))
    h_write_csv(data.frame(task_id = "s0001-t0001", kind = "replications", scenario = "1", task = "1", rep_from = "1",
                           rep_to = "1", seed = "1 2 3 4 5 6 7", rows_per_rep = "1", cost = cost),
                file.path(d, "tasks.csv"))
    info <- c(contract = "3", protocol = protocol, purpose = purpose)
    if (!is.na(allowance)) info <- c(info, allowance = allowance)
    h_write_kv(info, file.path(d, "plan-info.csv"))
    d
  }
  # One task of cost 1 on 4 workers: the hours without the allowance are
  # seconds per cost / 4 / 3600 (50400 is 3.5 hours, 25920 is 1.8, 21600 is 1.5).
  cases <- list(
    list("test run, allowance 1, 3.5 h", "FALSE", "test", "1", c("1", "50400", "4"), "warn"),
    list("test run, allowance 1, 1.8 h", "FALSE", "test", "1", c("1", "25920", "4"), "pass"),
    list("protocol study, allowance 1.3: 3.5 h x 1.3 = 4.55 h", "TRUE", "study", "1.3", c("1", "50400", "4"), "refuse"),
    list("protocol study, allowance 1.3: 1.8 h x 1.3 = 2.34 h", "TRUE", "study", "1.3", c("1", "25920", "4"), "warn"),
    list("protocol study, allowance 1.3: 1.5 h x 1.3 = 1.95 h", "TRUE", "study", "1.3", c("1", "21600", "4"), "pass"),
    list("protocol study whose gate's allowance is 1, 3.5 h", "TRUE", "study", "1", c("1", "50400", "4"), "warn"),
    list("test run, the plan's allowance 1.3, 3.5 h", "FALSE", "test", "1.3", c("1", "50400", "4"), "refuse"),
    list("the plan's allowance 1.25, 3.5 h x 1.25 = 4.375 h", "FALSE", "test", "1.25", c("1", "50400", "4"), "refuse"),
    list("the plan's allowance 0.9", "FALSE", "test", "0.9", c("1", "100", "4"), "refuse"),
    list("the plan's allowance not a number", "FALSE", "test", "x", c("1", "100", "4"), "refuse"),
    list("no allowance in plan-info.csv (contract 2)", "TRUE", "study", NA, c("1", "100", "4"), "refuse"),
    list("no allowance in plan-info.csv, no seconds per cost", "FALSE", "test", NA, "1", "refuse"),
    list("a fifth argument (the allowance is the plan's)", "FALSE", "test", "1", c("1", "100", "4", "1"), "refuse"),
    list("protocol study, seconds per cost 1.2e-05", "TRUE", "study", "1.3", c("1", "1.2e-05", "4"), "pass"),
    list("study, seconds per cost 0", "TRUE", "study", "1.3", c("1", "0", "4"), "refuse"),
    list("study, seconds per cost 1e-400 (R reads 0)", "TRUE", "study", "1.3", c("1", "1e-400", "4"), "refuse"),
    list("study, seconds per cost 1e400 (R reads Inf)", "TRUE", "study", "1.3", c("1", "1e400", "4"), "refuse"),
    list("test run, seconds per cost 1e400", "FALSE", "test", "1", c("1", "1e400", "4"), "refuse"),
    list("test run, seconds per cost 0", "FALSE", "test", "1", c("1", "0", "4"), "unchecked"),
    list("gate, seconds per cost 0", "TRUE", "gate", "1.3", c("1", "0", "4"), "unchecked"),
    list("study, no seconds per cost (as run-local.R)", "TRUE", "study", "1.3", "1", "unchecked"),
    list("0 chunks", "FALSE", "test", "1", "0", "refuse"),
    list("257 chunks", "FALSE", "test", "1", "257", "refuse"))
  for (cs in cases) {
    r <- run_r("assign-chunks.R", c(plan(cs[[2]], cs[[3]], cs[[4]]), cs[[5]]))
    got <- if (r$status != 0L) "refuse" else if (any(grepl("::warning::", r$out))) "warn" else
      if (any(grepl("not checked", r$out))) "unchecked" else "pass"
    record("sizing", cs[[1]], cs[[6]], got, last_line(r$out))
  }
  r <- run_r("assign-chunks.R", c(plan("FALSE", "test", "1", cost = "0"), "1"))
  record("sizing", "a task cost of 0", "refuse", if (r$status != 0L) "refuse" else "pass", last_line(r$out))
  # Whole numbers in digits, and seconds per cost in the workflow's form
  # (follow-up 4), by the script's own message and without an R warning.
  chunks_msg <- "The number of chunks must be a whole number from 1 to 256"
  workers_msg <- "The workers per chunk must be a whole number"
  number_cases <- list(
    list("2.5 chunks, which as.integer() reads as 2", "2.5", chunks_msg),
    list("1e2 chunks, which as.integer() reads as 100", "1e2", chunks_msg),
    list("010 chunks, a leading zero", "010", paste0(chunks_msg, ", in digits without a leading zero")),
    list("99999999999 chunks, beyond R's integers", "99999999999", chunks_msg),
    list("workers 2.5", c("1", "100", "2.5"), workers_msg),
    list("workers 0", c("1", "100", "0"), workers_msg),
    list("workers 04, a leading zero", c("1", "100", "04"), "in digits without a leading zero"),
    list("workers 99999999999", c("1", "100", "99999999999"), workers_msg),
    # White space around the digits (review round 1).
    list("\" 2\" chunks, a space before the digits", " 2", chunks_msg),
    list("workers \"4 \", a space after the digits", c("1", "100", "4 "), workers_msg),
    list("seconds per cost 0x10, which as.numeric() reads as 16", c("1", "0x10", "4"),
         "The seconds per cost must be a number in digits"))
  for (cs in number_cases) {
    r <- run_r("assign-chunks.R", c(plan("FALSE", "test", "1"), cs[[2]]))
    record("sizing", cs[[1]], "refuse", refusal(r, cs[[3]]), last_line(r$out))
  }
  # chunk-loads.csv: the hours without and with the plan's allowance.
  d <- plan("TRUE", "study", "1.3")
  r <- run_r("assign-chunks.R", c(d, "1", "21600", "4"))
  loads <- if (file.exists(file.path(d, "chunk-loads.csv"))) h_read_csv(file.path(d, "chunk-loads.csv")) else NULL
  ok <- !is.null(loads) && all(c("expected_hours", "allowance", "with_allowance") %in% names(loads)) &&
    identical(loads$allowance, "1.3") && abs(as.numeric(loads$with_allowance) - 1.95) < 1e-9 &&
    abs(as.numeric(loads$expected_hours) - 1.5) < 1e-9
  record("sizing", "chunk-loads.csv: 1.5 h, allowance 1.3, 1.95 h", "yes", if (ok) "yes" else "no", last_line(r$out))
})

# ---- inputs: the workflow's "Check the inputs" step --------------------------

if ("inputs" %in% groups) local({
  bash <- if (nzchar(opts$bash)) opts$bash else unname(Sys.which("bash"))
  # On Windows, System32's bash.exe starts WSL, not a bash of this machine.
  if (!nzchar(bash) || grepl("system32", bash, ignore.case = TRUE)) return(skip("inputs", "no bash (give --bash PATH)"))
  wf <- file.path(dirname(dirname(harness)), ".github", "workflows", "simulation-run.yaml")
  if (!file.exists(wf)) return(skip("inputs", paste("no workflow file at", wf)))
  y <- sub("\r$", "", readLines(wf, warn = FALSE))
  dir.create(file.path(work, "inputs"), recursive = TRUE)
  # The `run: |` block of the workflow's step `name`, written to `file` in
  # the work folder.
  step_file <- function(name, file) workflow_step(y, name, file.path(work, "inputs", file))
  step <- step_file("Check the inputs", "check-the-inputs.sh")
  base <- c(SIM_STUDY = "smoke", SIM_PACKAGE_SHA = "e13e8bbd9bbcb9408afd267bd633fb4ab4a09fe5", SIM_CHUNKS = "3",
            SIM_REPS = "20", SIM_SMOKE = "true", SIM_STAGE = "run", SIM_COST_SECONDS = "0", SIM_FAIL_ONCE = "false",
            SIM_SCENARIOS = "all", SIM_TASK_SIZE = "", GITHUB_REF = "refs/heads/master",
            GITHUB_OUTPUT = file.path(work, "inputs", "output.txt"), GITHUB_ENV = file.path(work, "inputs", "env.txt"))
  study <- c(SIM_SMOKE = "false", SIM_STAGE = "run")
  cases <- list(
    list("smoke, the defaults", c(), "accept"),
    list("smoke, reps 2", c(SIM_REPS = "2"), "accept"),
    list("smoke, reps 0", c(SIM_REPS = "0"), "refuse"),
    list("smoke, reps 21", c(SIM_REPS = "21"), "refuse"),
    list("chunks 1", c(SIM_CHUNKS = "1"), "accept"),
    list("chunks 0", c(SIM_CHUNKS = "0"), "refuse"),
    list("chunks 257", c(SIM_CHUNKS = "257"), "refuse"),
    list("chunks 2.5", c(SIM_CHUNKS = "2.5"), "refuse"),
    list("study key with a capital letter", c(SIM_STUDY = "Smoke"), "refuse"),
    list("package_sha of 7 characters", c(SIM_PACKAGE_SHA = "e13e8bb"), "refuse"),
    list("study, cost_seconds 0.00001234567891", c(study, SIM_COST_SECONDS = "0.00001234567891"), "accept"),
    list("study, cost_seconds 1.2e-05", c(study, SIM_COST_SECONDS = "1.2e-05"), "accept"),
    list("study, cost_seconds 1E5", c(study, SIM_COST_SECONDS = "1E5"), "accept"),
    list("study, cost_seconds 1e-400 (assign-chunks.R refuses it)", c(study, SIM_COST_SECONDS = "1e-400"), "accept"),
    list("study, cost_seconds 0e5", c(study, SIM_COST_SECONDS = "0e5"), "refuse"),
    list("study, cost_seconds 0", c(study, SIM_COST_SECONDS = "0"), "refuse"),
    list("study, cost_seconds 0.0", c(study, SIM_COST_SECONDS = "0.0"), "refuse"),
    list("study, cost_seconds abc", c(study, SIM_COST_SECONDS = "abc"), "refuse"),
    list("study, cost_seconds 1e", c(study, SIM_COST_SECONDS = "1e"), "refuse"),
    list("study from a branch", c(study, SIM_COST_SECONDS = "1", GITHUB_REF = "refs/heads/feature"), "refuse"),
    list("gate, cost_seconds 0", c(SIM_SMOKE = "false", SIM_STAGE = "gate"), "accept"),
    list("fail_once in a gate run", c(SIM_SMOKE = "false", SIM_STAGE = "gate", SIM_FAIL_ONCE = "true"), "refuse"),
    # The plan options (scenarios, task_size).
    list("smoke, scenarios fallback", c(SIM_SCENARIOS = "fallback"), "accept"),
    list("study, scenarios fallback", c(study, SIM_COST_SECONDS = "1", SIM_SCENARIOS = "fallback"), "accept"),
    list("gate, scenarios fallback", c(SIM_SMOKE = "false", SIM_STAGE = "gate", SIM_SCENARIOS = "fallback"), "refuse"),
    list("smoke gate, scenarios fallback", c(SIM_STAGE = "gate", SIM_SCENARIOS = "fallback"), "refuse"),
    list("scenarios uniform (not all or fallback)", c(SIM_SCENARIOS = "uniform"), "refuse"),
    list("scenarios \"1 3\" (a list is for run-local.R)", c(SIM_SCENARIOS = "1 3"), "refuse"),
    list("smoke, task_size 5", c(SIM_TASK_SIZE = "5"), "accept"),
    list("smoke, task_size 5 and scenarios fallback", c(SIM_TASK_SIZE = "5", SIM_SCENARIOS = "fallback"), "accept"),
    list("study, task_size 5", c(study, SIM_COST_SECONDS = "1", SIM_TASK_SIZE = "5"), "refuse"),
    list("gate, task_size 5", c(SIM_SMOKE = "false", SIM_STAGE = "gate", SIM_TASK_SIZE = "5"), "refuse"),
    list("smoke gate, task_size 5", c(SIM_STAGE = "gate", SIM_TASK_SIZE = "5"), "refuse"),
    list("smoke, task_size 0", c(SIM_TASK_SIZE = "0"), "refuse"),
    list("smoke, task_size 2.5", c(SIM_TASK_SIZE = "2.5"), "refuse"),
    list("smoke, task_size abc", c(SIM_TASK_SIZE = "abc"), "refuse"),
    list("smoke, task_size 99999999999 (the contract refuses it)", c(SIM_TASK_SIZE = "99999999999"), "accept"),
    list("smoke, task_size 05, a leading zero", c(SIM_TASK_SIZE = "05"), "refuse",
         "task_size must be a whole number of at least 1, without a leading zero"),
    # Numbers bash's arithmetic would misread (follow-up 4), refused by the
    # step's own message: it wraps beyond 64 bits and reads a leading 0 as
    # octal.
    list("chunks 18446744073709551619 (2^64 + 3, bash reads 3)", c(SIM_CHUNKS = "18446744073709551619"), "refuse",
         "chunks must be a whole number from 1 to 256"),
    list("chunks 010 (bash reads 8)", c(SIM_CHUNKS = "010"), "refuse",
         "chunks must be a whole number from 1 to 256, without a leading zero"),
    list("chunks 256", c(SIM_CHUNKS = "256"), "accept"),
    list("smoke, reps 18446744073709551626 (2^64 + 10, bash reads 10)", c(SIM_REPS = "18446744073709551626"), "refuse",
         "A smoke run has 2 to 20 replications"),
    list("smoke, reps 020 (bash reads 16)", c(SIM_REPS = "020"), "refuse", "reps must be a whole number"),
    list("smoke, reps 09 (not octal to bash)", c(SIM_REPS = "09"), "refuse", "reps must be a whole number"),
    list("study, reps 0", c(study, SIM_COST_SECONDS = "1", SIM_REPS = "0"), "refuse", "reps must be a whole number"),
    list("study, reps 99999999999 (the contract refuses it)", c(study, SIM_COST_SECONDS = "1", SIM_REPS = "99999999999"),
         "accept"))
  for (cs in cases) {
    vars <- base
    vars[names(cs[[2]])] <- cs[[2]]
    out <- with_env(vars, suppressWarnings(system2(bash, shQuote(step), stdout = TRUE, stderr = TRUE)))
    status <- if (is.null(attr(out, "status"))) 0L else as.integer(attr(out, "status"))
    # With a fourth element, "refuse" only by that message.
    got <- if (length(cs) >= 4L) refusal(list(status = status, out = out), cs[[4]]) else if (status == 0L) "accept" else "refuse"
    record("inputs", cs[[1]], cs[[3]], got, last_line(out))
  }

  # The registry's required commits, as the step "Check the package commit"
  # reads them: full SHAs separated by spaces, or none. The smoke study's
  # row requires one (#132's merge), so that a run of the smoke study with
  # smoke false takes the loop over them before a study's gate does.
  yes <- function(ok) if (isTRUE(ok)) "yes" else "no"
  registry <- h_read_csv(file.path(harness, "studies.csv"))
  shas <- "^([0-9a-f]{40}( [0-9a-f]{40})*)?$"
  record("inputs", "registry: required commits are full SHAs and spaces", "yes",
         yes("required_ancestors" %in% names(registry) && all(grepl(shas, registry$required_ancestors))),
         paste(registry$key, registry$required_ancestors, collapse = "; "))
  smoke_required <- strsplit(registry$required_ancestors[registry$key == "smoke"], " ", fixed = TRUE)
  smoke_required <- if (length(smoke_required) == 1L) smoke_required[[1]] else character()
  record("inputs", "registry: the smoke study requires a commit", "yes", yes(length(smoke_required) > 0L),
         paste(smoke_required, collapse = " "))

  # The step "Check the package commit" (Plan job), run with bash in a
  # folder made here: harness/tools/sim/studies.csv is the harness's
  # registry with two rows added, written with CRLF line ends as a checkout
  # on Windows has them (the step drops the CRs), and pkg/ is a git
  # repository whose master is refs/remotes/origin/master. A gate or study
  # run (smoke false) needs a commit on master that includes its row's
  # required commits; a smoke run, as every pull request's is, checks
  # neither. #132's merge, which the smoke study's row requires, is not in
  # this repository, so the loop must stop on it.
  git <- unname(Sys.which("git"))
  if (!nzchar(git)) return(skip("inputs", "no git on the PATH: the step \"Check the package commit\""))
  commit_step <- step_file("Check the package commit", "check-the-package-commit.sh")
  place <- file.path(work, "inputs", "commit")
  repo <- file.path(place, "pkg")
  dir.create(file.path(place, "harness", "tools", "sim"), recursive = TRUE)
  dir.create(repo)
  git_r <- function(...) {
    out <- suppressWarnings(system2(git, c("-C", shQuote(repo), ...), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(out, "status")) && attr(out, "status") != 0L) h_fail("git failed: ", paste(out, collapse = " "))
    as.vector(out)
  }
  made <- function(msg) {
    git_r("-c", "user.name=harness-test", "-c", "user.email=harness-test", "commit", "-q", "--allow-empty",
          "-m", shQuote(msg))
    git_r("rev-parse", "HEAD")
  }
  git_r("init", "-q")
  a <- made("a")
  b <- made("b")
  m <- made("master")
  git_r("update-ref", "refs/remotes/origin/master", m)
  git_r("checkout", "-q", "--detach", a)
  side <- made("off master")
  con <- file(file.path(place, "harness", "tools", "sim", "studies.csv"), open = "wb")
  writeLines(c(readLines(file.path(harness, "studies.csv"), warn = FALSE),
               paste0("two-required,117,s.R,p.csv,FALSE,", a, " ", b), "none-required,117,s.R,p.csv,FALSE,"),
             con, sep = "\r\n")
  close(con)
  run_commit <- function(study, sha, smoke) {
    git_r("checkout", "-q", "--detach", sha)
    old <- setwd(place)
    on.exit(setwd(old))
    out <- with_env(c(SIM_STUDY = study, SIM_PACKAGE_SHA = sha, SIM_SMOKE = smoke),
                    suppressWarnings(system2(bash, shQuote(commit_step), stdout = TRUE, stderr = TRUE)))
    list(status = if (is.null(attr(out, "status"))) 0L else as.integer(attr(out, "status")), out = out)
  }
  not_included <- "The commit does not include "
  cases <- list(
    list("commit: smoke study, a smoke run off master", "smoke", side, "true", "accept"),
    list("commit: smoke study, smoke false, its required commit", "smoke", m, "false", "refuse",
         paste0(not_included, smoke_required[1])),
    list("commit: two required commits, both included", "two-required", m, "false", "accept"),
    list("commit: two required commits, the second not included", "two-required", a, "false", "refuse",
         paste0(not_included, b)),
    list("commit: no required commit, a commit on master", "none-required", a, "false", "accept"),
    list("commit: a commit off master", "none-required", side, "false", "refuse", "is not on master"),
    list("commit: a study not in the registry", "absent", m, "false", "refuse", "is not in tools/sim/studies.csv"))
  for (cs in cases) {
    r <- run_commit(cs[[2]], cs[[3]], cs[[4]])
    got <- if (length(cs) >= 6L) refusal(r, cs[[6]]) else if (r$status == 0L) "accept" else "refuse"
    record("inputs", cs[[1]], cs[[5]], got, last_line(r$out))
  }
})

# ---- contract: contract.R on a synthetic study --------------------------------

if ("contract" %in% groups) local({
  root <- file.path(work, "contract")
  dir.create(root, recursive = TRUE)
  # A package folder: DESCRIPTION (name and version only), the contract
  # under test, the synthetic study, and the file it sources.
  pkg <- function(name, crlf = FALSE) {
    d <- file.path(root, name)
    dir.create(file.path(d, "tools", "sim"), recursive = TRUE)
    dir.create(file.path(d, "lib"))
    h_write_lines(c("Package: harnesstest", "Version: 1.0"), file.path(d, "DESCRIPTION"))
    file.copy(file.path(harness, "contract.R"), file.path(d, "tools", "sim", "contract.R"))
    file.copy(file.path(harness, "tests", "synthetic-study.R"), file.path(d, "study.R"))
    con <- file(file.path(d, "lib", "helper.R"), open = "wb")
    writeLines(c("# Sourced by the synthetic study.", "helper_value <- function() 1"), con,
               sep = if (crlf) "\r\n" else "\n")
    close(con)
    normalizePath(d, winslash = "/")
  }
  # The study script in a new R process, from the package folder, with only
  # the given settings. Unless `git` is TRUE, the folder is not the top
  # level of a git repository, so the contract does not use git there, and
  # GIT_DIR names a missing folder (the contract unsets GIT_DIR while git
  # runs; a case below checks that).
  run_study <- function(d, set, git = FALSE) {
    if (!git) set <- c(set, GIT_DIR = file.path(work, "no-repository-here"))
    run_from(d, file.path(d, "study.R"), set = set)
  }
  plan_vars <- function(plan_dir, purpose = "test", design = "run", reps = "4", ...) {
    c(SOLOMONR_SIM_STAGE = "plan", SOLOMONR_SIM_PURPOSE = purpose, SOLOMONR_SIM_DESIGN = design,
      SOLOMONR_SIM_REPS = reps, SOLOMONR_SIM_PLAN = plan_dir, ...)
  }
  verify_vars <- function(plan_dir) c(SOLOMONR_SIM_PLAN = plan_dir, HARNESS_TEST_VERIFY = "1")
  outcome <- function(r) if (r$status == 0L) "accept" else "refuse"
  item <- function(kv, name) if (name %in% names(kv)) kv[[name]] else NA_character_
  read_info <- function(plan_dir) {
    f <- file.path(plan_dir, "plan-info.csv")
    if (file.exists(f)) h_read_kv(f) else character()
  }
  yes <- function(ok) if (isTRUE(ok)) "yes" else "no"

  # The SHA-256 of the files the study sources (study$files), in the plan.
  p <- pkg("p")
  helper <- file.path(p, "lib", "helper.R")
  want <- paste0("lib/helper.R=", unname(tools::sha256sum(helper)))
  r <- run_study(p, plan_vars(file.path(p, "plan")))
  record("contract", "plan: files_sha256 is lib/helper.R=<its SHA-256>", "yes",
         yes(identical(item(read_info(file.path(p, "plan")), "files_sha256"), want)), last_line(r$out))
  q <- pkg("p-crlf", crlf = TRUE)
  r <- run_study(q, plan_vars(file.path(q, "plan")))
  record("contract", "plan: the same SHA-256 with CRLF line ends", "yes",
         yes(identical(item(read_info(file.path(q, "plan")), "files_sha256"), want)), last_line(r$out))
  r <- run_study(p, c(plan_vars(file.path(p, "plan-missing")), HARNESS_TEST_VARIANT = "missing-file"))
  record("contract", "plan: study$files names a file that does not exist", "refuse", outcome(r), last_line(r$out))
  r <- run_study(p, c(plan_vars(file.path(p, "plan-repeated")), HARNESS_TEST_VARIANT = "repeated-file"))
  record("contract", "plan: study$files lists a path twice", "refuse", outcome(r), last_line(r$out))
  r <- run_study(p, verify_vars(file.path(p, "plan")))
  record("contract", "verify: the plan, nothing changed", "accept", outcome(r), last_line(r$out))
  # A sourced file that differs from the plan's, as on a chunk or merge
  # machine whose checkout is not the plan's.
  kept <- readBin(helper, "raw", file.size(helper))
  cat("# changed after the plan\n", file = helper, append = TRUE)
  r <- run_study(p, verify_vars(file.path(p, "plan")))
  record("contract", "verify: the sourced file changed after the plan", "refuse", outcome(r), last_line(r$out))
  writeBin(kept, helper)

  # Job sizes: task 1 of a scenario carries the cost of its agreement checks
  # (study$agreement_cost(s) = 3 n, with cost(s, reps) = reps n, tasks of 2),
  # and the plan records the allowance of the study's gate.
  tasks <- if (file.exists(file.path(p, "plan", "tasks.csv"))) h_read_csv(file.path(p, "plan", "tasks.csv")) else NULL
  got <- if (is.null(tasks)) NA else tasks$cost[match(c("s0001-t0001", "s0001-t0002", "s0002-t0001", "s0002-t0002"),
                                                    tasks$task_id)]
  record("contract", "plan: task 1 costs 2n + 3n, task 2 costs 2n", "yes",
         yes(identical(got, c("50", "20", "100", "40"))), paste(got, collapse = " "))
  r <- run_study(p, c(plan_vars(file.path(p, "plan-negative")), HARNESS_TEST_VARIANT = "negative-agreement-cost"))
  record("contract", "plan: study$agreement_cost() gives -1", "refuse", outcome(r), last_line(r$out))
  r <- run_study(p, c(plan_vars(file.path(p, "plan-not-function")), HARNESS_TEST_VARIANT = "agreement-cost-not-a-function"))
  record("contract", "plan: study$agreement_cost is not a function", "refuse", outcome(r), last_line(r$out))
  record("contract", "plan: allowance is the gate's, 1.25", "yes",
         yes(identical(item(read_info(file.path(p, "plan")), "allowance"), "1.25")), "")
  r <- run_study(p, c(plan_vars(file.path(p, "plan-no-gate")), HARNESS_TEST_VARIANT = "no-gate"))
  record("contract", "plan: allowance 1 for a study without a gate", "yes",
         yes(identical(item(read_info(file.path(p, "plan-no-gate")), "allowance"), "1")), last_line(r$out))

  # The gate's seconds per unit of cost, on timings made up here: tasks of
  # 2 replications at 1e-5 s per unit of replication cost, and agreement
  # checks in task 1 at 0.2 s per unit of agreement cost.
  k <- new.env()
  sys.source(file.path(harness, "contract.R"), envir = k)
  sc <- data.frame(scenario = 1:2, n = c(10L, 20L))
  t0 <- as.POSIXct("2026-11-01 00:00:00", tz = "UTC")
  times <- data.frame(task_id = c("s0001-t0001", "s0001-t0002", "s0002-t0001", "s0002-t0002"),
                      scenario = c(1L, 1L, 2L, 2L), reps = 2L, started = k$sim_utc(t0 + 0:3),
                      finished = k$sim_utc(t0 + 1:4), job_started = k$sim_utc(t0),
                      replication_seconds = c(2, 2, 4, 4) * 1e-4, agreement_seconds = c(6, 0, 12, 0),
                      cost = c(20 + 30, 20, 40 + 60, 40), stringsAsFactors = FALSE)
  times$elapsed <- times$replication_seconds + times$agreement_seconds
  times$cpu <- times$elapsed
  gate <- list(reps = 4L, task_size = 2L, ladder = c(8L, 4L), divisor = 1, cap_hours = 1, allowance = 1.25,
               warmup_minutes = 0)
  # An item of gate-summary.csv as text ("NA" for a missing value, "absent"
  # without the item).
  value <- function(study, tm, name) {
    s <- tryCatch(k$sim_gate_default(study, tm, sc, c(purpose = "test"))$`gate-summary`, error = function(e) NULL)
    if (is.null(s) || !name %in% s$item) return("absent")
    x <- s$value[s$item == name]
    if (is.na(x)) "NA" else x
  }
  v <- value(list(gate = gate, agreement_cost = function(s) 3 * s$n), times, "seconds_per_cost")
  num <- function(x) suppressWarnings(as.numeric(x))
  record("contract", "gate: seconds per cost from replications alone", "yes",
         yes(!grepl("e", v, ignore.case = TRUE) && isTRUE(abs(num(v) - 1e-5) < 1e-15)), v)
  v <- value(list(gate = gate, agreement_cost = function(s) 3 * s$n), times, "agreement_seconds_per_cost")
  record("contract", "gate: agreement seconds per agreement cost, 0.2", "yes",
         yes(isTRUE(abs(num(v) - 0.2) < 1e-12)), v)
  # Without agreement_cost, the cost has no agreement part: worker seconds
  # over cost, (18 + 12e-4) / 120, and no agreement_seconds_per_cost.
  plain <- times
  plain$cost <- c(20, 20, 40, 40)
  v <- value(list(gate = gate), plain, "seconds_per_cost")
  w <- value(list(gate = gate), plain, "agreement_seconds_per_cost")
  record("contract", "gate without agreement_cost: worker seconds per cost", "yes",
         yes(isTRUE(abs(num(v) - (18 + 12e-4) / 120) < 1e-12) && identical(w, "NA")), paste(v, w))

  # Scenario subsets (SOLOMONR_SIM_SUBSET). The study's fallback keeps the
  # odd scenarios; a subset keeps the full table's streams.
  plan_tasks <- function(plan_dir) {
    f <- file.path(plan_dir, "tasks.csv")
    if (file.exists(f)) h_read_csv(f) else NULL
  }
  full <- plan_tasks(file.path(p, "plan"))
  subset_plan <- function(name, value, purpose = "test", design = "run", ...) {
    run_study(p, c(plan_vars(file.path(p, name), purpose = purpose, design = design, ...), SOLOMONR_SIM_SUBSET = value))
  }
  r <- subset_plan("plan-fallback", "fallback")
  fb <- plan_tasks(file.path(p, "plan-fallback"))
  info <- read_info(file.path(p, "plan-fallback"))
  record("contract", "plan: subset fallback keeps scenarios 1, 3, 5", "yes",
         yes(!is.null(fb) && identical(sort(unique(fb$scenario)), c("1", "3", "5")) &&
               identical(item(info, "subset"), "1 3 5") && identical(item(info, "n_scenarios"), "3")),
         last_line(r$out))
  ref <- if (is.null(full)) NULL else full[full$scenario %in% c("1", "3", "5"), , drop = FALSE]
  if (!is.null(ref)) rownames(ref) <- NULL
  record("contract", "plan: the fallback's tasks are the full table's rows", "yes",
         yes(!is.null(fb) && nrow(fb) == 6L && identical(fb, ref)), "")
  r <- subset_plan("plan-all", "all")
  record("contract", "plan: subset all", "yes", yes(identical(nrow(plan_tasks(file.path(p, "plan-all"))), 12L)),
         last_line(r$out))
  r <- subset_plan("plan-uniform", "uniform")
  record("contract", "plan: a subset name other than fallback (uniform)", "refuse", outcome(r), last_line(r$out))
  r <- subset_plan("plan-gate-design", "fallback", design = "gate")
  record("contract", "plan: fallback in a test of the gate's design", "refuse", outcome(r), last_line(r$out))
  r <- run_study(p, c(plan_vars(file.path(p, "plan-no-fallback")), SOLOMONR_SIM_SUBSET = "fallback",
                      HARNESS_TEST_VARIANT = "no-gate"))
  record("contract", "plan: fallback of a study without one", "refuse", outcome(r), last_line(r$out))
  r <- subset_plan("plan-list", "2, 4")
  lt <- plan_tasks(file.path(p, "plan-list"))
  record("contract", "plan: a test's list \"2, 4\"", "yes",
         yes(!is.null(lt) && identical(sort(unique(lt$scenario)), c("2", "4"))), last_line(r$out))
  r <- subset_plan("plan-list-9", "2 9")
  record("contract", "plan: a list with a scenario not in the table", "refuse", outcome(r), last_line(r$out))
  r <- subset_plan("plan-list-frac", "2.5")
  record("contract", "plan: a list with 2.5", "refuse", outcome(r), last_line(r$out))
  r <- subset_plan("plan-list-twice", "2 2")
  record("contract", "plan: a list with a scenario twice", "refuse", outcome(r), last_line(r$out))
  # A number of digits beyond R's integers: NA to as.integer().
  r <- subset_plan("plan-list-huge", "2 99999999999")
  record("contract", "plan: a list with 99999999999, beyond R's integers", "refuse",
         refusal(r, "SOLOMONR_SIM_SUBSET must be"), last_line(r$out))

  # A test's own task size (SOLOMONR_SIM_TASK_SIZE).
  size_plan <- function(name, value, purpose = "test", design = "run") {
    run_study(p, c(plan_vars(file.path(p, name), purpose = purpose, design = design), SOLOMONR_SIM_TASK_SIZE = value))
  }
  r <- size_plan("plan-size-1", "1")
  st <- plan_tasks(file.path(p, "plan-size-1"))
  info <- read_info(file.path(p, "plan-size-1"))
  record("contract", "plan: a test's task size 1, 4 tasks per scenario", "yes",
         yes(!is.null(st) && nrow(st) == 24L && identical(item(info, "task_size"), "1") &&
               identical(st$seed[st$task_id == "s0003-t0002"], full$seed[full$task_id == "s0003-t0002"])),
         last_line(r$out))
  r <- run_study(p, verify_vars(file.path(p, "plan-size-1")))
  record("contract", "verify: a plan with its own task size", "accept", outcome(r), last_line(r$out))
  r <- run_study(p, verify_vars(file.path(p, "plan-fallback")))
  record("contract", "verify: a plan of the fallback", "accept", outcome(r), last_line(r$out))
  # 2147483648 and 99999999999 fit the pattern of digits but not R's
  # integers: as.integer() alone gives NA, and the plan would stop with an
  # R error further on. 2147483647 is the largest task size (one task per
  # scenario).
  for (cs in list(list("0", "plan: task size 0"), list("2.5", "plan: task size 2.5"), list("x", "plan: task size x"),
                  list("2147483648", "plan: task size 2147483648, one above R's integers"),
                  list("99999999999", "plan: task size 99999999999, beyond R's integers"))) {
    r <- size_plan(paste0("plan-size-", cs[[1]]), cs[[1]])
    record("contract", cs[[2]], "refuse", refusal(r, "The task size must be a whole number"), last_line(r$out))
  }
  r <- size_plan("plan-size-max", "2147483647")
  st <- plan_tasks(file.path(p, "plan-size-max"))
  record("contract", "plan: task size 2147483647, 1 task per scenario", "yes",
         yes(!is.null(st) && nrow(st) == 6L && all(st$rep_to == "4") &&
               identical(item(read_info(file.path(p, "plan-size-max")), "task_size"), "2147483647")),
         last_line(r$out))
  r <- size_plan("plan-size-gate-design", "1", design = "gate")
  record("contract", "plan: a task size in a test of the gate's design", "refuse", outcome(r), last_line(r$out))

  # The other whole numbers the contract reads (follow-up 4), by its own
  # message and without an R warning: the replications, the workers, the
  # smoke mode's replications, a plan's recorded reps and subset, and the
  # study's seeds and sizes.
  for (cs in list(list("0", "plan: reps 0"), list("2.5", "plan: reps 2.5, which as.integer() reads as 2"),
                  list("1e1", "plan: reps 1e1, which as.integer() reads as 10"), list("x", "plan: reps x"),
                  list("2147483648", "plan: reps 2147483648, one above R's integers"),
                  list("99999999999", "plan: reps 99999999999, beyond R's integers"))) {
    r <- run_study(p, plan_vars(file.path(p, paste0("plan-reps-", cs[[1]])), reps = cs[[1]]))
    record("contract", cs[[2]], "refuse", refusal(r, "The number of replications must be a whole number"), last_line(r$out))
  }
  # White space around the digits (review round 1): the pattern alone
  # decides, as the contract's header says.
  for (cs in list(list("space-before", " 4", "plan: reps \" 4\", a space before the digits"),
                  list("space-after", "4 ", "plan: reps \"4 \", a space after the digits"))) {
    r <- run_study(p, plan_vars(file.path(p, paste0("plan-reps-", cs[[1]])), reps = cs[[2]]))
    record("contract", cs[[3]], "refuse", refusal(r, "The number of replications must be a whole number"), last_line(r$out))
  }
  r <- size_plan("plan-size-space-before", " 2")
  record("contract", "plan: task size \" 2\", a space before the digits", "refuse",
         refusal(r, "The task size must be a whole number"), last_line(r$out))
  tamper <- function(name, from, item, value) {
    d <- file.path(p, name)
    dir.create(d)
    file.copy(list.files(file.path(p, from), full.names = TRUE), d)
    kv <- h_read_kv(file.path(d, "plan-info.csv"))
    kv[[item]] <- value
    h_write_kv(kv, file.path(d, "plan-info.csv"))
    d
  }
  r <- run_study(p, verify_vars(tamper("plan-tampered-reps", "plan", "reps", "99999999999")))
  record("contract", "verify: a plan whose reps is 99999999999", "refuse",
         refusal(r, "The number of replications must be a whole number"), last_line(r$out))
  r <- run_study(p, verify_vars(tamper("plan-tampered-subset", "plan-fallback", "subset", "1 3 99999999999")))
  record("contract", "verify: a plan whose subset holds 99999999999", "refuse",
         refusal(r, "The plan's subset must be scenario numbers"), last_line(r$out))
  # A leading zero (review round 1): the message says what is wrong with a
  # value that is within the range, by the whole message.
  lead0 <- "in digits without a leading zero"
  r <- run_study(p, plan_vars(file.path(p, "plan-reps-leading-zero"), reps = "020"))
  record("contract", "plan: reps 020, a leading zero", "refuse",
         refusal(r, paste0("The number of replications must be a whole number from 1 to 2147483647, ", lead0, ".")),
         last_line(r$out))
  r <- size_plan("plan-size-leading-zero", "02")
  record("contract", "plan: task size 02, a leading zero", "refuse",
         refusal(r, paste0("The task size must be a whole number from 1 to 2147483647, ", lead0, ".")), last_line(r$out))
  r <- subset_plan("plan-list-leading-zero", "2 04")
  record("contract", "plan: a list with 04, a leading zero", "refuse",
         refusal(r, paste0("distinct scenario numbers of the table, ", lead0, ".")), last_line(r$out))
  r <- run_study(p, verify_vars(tamper("plan-tampered-subset-zero", "plan-fallback", "subset", "1 03 5")))
  record("contract", "verify: a plan whose subset holds 03", "refuse",
         refusal(r, paste0("The plan's subset must be scenario numbers from 1 to 2147483647, ", lead0, ", separated by spaces.")),
         last_line(r$out))
  # The run stage with no task to run: the workers are read first, and no
  # package is loaded and no worker started.
  no_tasks <- file.path(root, "no-tasks.txt")
  file.create(no_tasks)
  run_vars <- function(workers) {
    c(SOLOMONR_SIM_STAGE = "run", SOLOMONR_SIM_PLAN = file.path(p, "plan"), SOLOMONR_SIM_TASKS = no_tasks,
      SOLOMONR_SIM_OUT = file.path(root, paste0("run-workers-", workers)), SOLOMONR_SIM_WORKERS = workers)
  }
  r <- run_study(p, run_vars("0"))
  record("contract", "run: workers 0, no tasks", "accept", outcome(r), last_line(r$out))
  for (w in c("2.5", "-1", "x", "99999999999")) {
    r <- run_study(p, run_vars(w))
    record("contract", paste("run: workers", w), "refuse", refusal(r, "SOLOMONR_SIM_WORKERS must be a whole number"),
           last_line(r$out))
  }
  r <- run_study(p, run_vars("01"))
  record("contract", "run: workers 01, a leading zero", "refuse",
         refusal(r, paste0("SOLOMONR_SIM_WORKERS must be a whole number from 0 to 2147483647, ", lead0, ".")),
         last_line(r$out))
  for (v in c("2.5", "99999999999")) {
    r <- run_study(p, c(SOLOMONR_SMOKE_DIR = file.path(root, paste0("smoke-", v)), SOLOMONR_SMOKE_REPS = v))
    record("contract", paste("smoke mode: SOLOMONR_SMOKE_REPS", v), "refuse",
           refusal(r, "The number of replications must be a whole number"), last_line(r$out))
  }
  seeds_msg <- "The base seeds of study, gate, and test must be whole numbers"
  for (cs in list(list("seed-beyond-integers", "study: a test seed of 3e9, beyond R's integers", seeds_msg),
                  list("seed-fraction", "study: a test seed of 13.5", seeds_msg),
                  list("gate-seed-at-max", "study: a gate seed of 2147483647 (the gate orders with seed + 1)", seeds_msg),
                  list("task-size-fraction", "study: task_size 2.5", "`study$task_size` must be a whole number"),
                  list("gate-reps-beyond", "study: gate reps 3e9",
                       "`study$gate$reps` and `study$gate$task_size` must be whole numbers"))) {
    r <- run_study(p, c(plan_vars(file.path(p, paste0("plan-", cs[[1]]))), HARNESS_TEST_VARIANT = cs[[1]]))
    record("contract", cs[[2]], "refuse", refusal(r, cs[[3]]), last_line(r$out))
  }

  # A gate needs a clean checkout, the sourced files included.
  git <- unname(Sys.which("git"))
  if (!nzchar(git)) return(skip("contract", "no git on the PATH: the clean-checkout cases"))
  g <- pkg("p-git")
  git_c <- function(...) {
    out <- suppressWarnings(system2(git, c("-C", shQuote(g), ...), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(out, "status")) && attr(out, "status") != 0L) h_fail("git failed: ", paste(out, collapse = " "))
  }
  commit <- function(msg) {
    git_c("-c", "user.name=harness-test", "-c", "user.email=harness-test", "commit", "-q", "-m", shQuote(msg))
  }
  gate <- function(name) {
    run_study(g, plan_vars(file.path(root, "git-plans", name), purpose = "gate", design = "gate"), git = TRUE)
  }
  git_c("init", "-q")
  git_c("add", "DESCRIPTION", "study.R", "tools")
  commit("the study without its sourced file")
  r <- gate("untracked")
  record("contract", "gate plan: the sourced file untracked", "refuse", outcome(r), last_line(r$out))
  git_c("add", "lib")
  commit("the sourced file")
  r <- gate("clean")
  record("contract", "gate plan: a clean checkout", "accept", outcome(r), last_line(r$out))
  # The plan options outside a test, from the same clean checkout.
  study_plan <- function(name, ...) {
    run_study(g, c(plan_vars(file.path(root, "git-plans", name), purpose = "study", design = "run"), ...), git = TRUE)
  }
  r <- run_study(g, c(plan_vars(file.path(root, "git-plans", "gate-fallback"), purpose = "gate", design = "gate"),
                      SOLOMONR_SIM_SUBSET = "fallback"), git = TRUE)
  record("contract", "gate plan: subset fallback", "refuse", outcome(r), last_line(r$out))
  r <- study_plan("study-fallback", SOLOMONR_SIM_SUBSET = "fallback")
  info <- read_info(file.path(root, "git-plans", "study-fallback"))
  record("contract", "study plan: subset fallback, scenarios 1, 3, 5", "yes",
         yes(identical(item(info, "subset"), "1 3 5") && identical(item(info, "purpose"), "study")), last_line(r$out))
  r <- study_plan("study-list", SOLOMONR_SIM_SUBSET = "1 3")
  record("contract", "study plan: a list of scenarios", "refuse", outcome(r), last_line(r$out))
  r <- study_plan("study-task-size", SOLOMONR_SIM_TASK_SIZE = "1")
  record("contract", "study plan: a task size", "refuse", outcome(r), last_line(r$out))
  r <- run_study(g, c(plan_vars(file.path(root, "git-plans", "gate-task-size"), purpose = "gate", design = "gate"),
                      SOLOMONR_SIM_TASK_SIZE = "1"), git = TRUE)
  record("contract", "gate plan: a task size", "refuse", outcome(r), last_line(r$out))
  cat("# changed, not committed\n", file = file.path(g, "lib", "helper.R"), append = TRUE)
  r <- gate("changed")
  record("contract", "gate plan: the sourced file changed, not committed", "refuse", outcome(r), last_line(r$out))

  # The commit is read with git only where the package copy is the top
  # level of its repository (#162), the rule of validation_commit() in the
  # validation scripts (#152). The copy p-git is: its clean gate plan
  # recorded its HEAD, and a commit given in SOLOMONR_SIM_PACKAGE_SHA must
  # be that HEAD.
  git_at <- function(dir, ...) {
    out <- suppressWarnings(system2(git, c("-C", shQuote(dir), ...), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(out, "status")) && attr(out, "status") != 0L) h_fail("git failed: ", paste(out, collapse = " "))
    as.vector(out)
  }
  g_head <- git_at(g, "rev-parse", "HEAD")
  info <- read_info(file.path(root, "git-plans", "clean"))
  record("contract", "gate plan: a clean checkout records its HEAD, not dirty", "yes",
         yes(identical(item(info, "package_sha"), g_head) && identical(item(info, "package_dirty"), "FALSE")),
         item(info, "package_sha"))
  r <- run_study(g, c(plan_vars(file.path(root, "git-plans", "test-other-commit")),
                      SOLOMONR_SIM_PACKAGE_SHA = strrep("a", 40)), git = TRUE)
  record("contract", "test plan: a given commit that is not HEAD", "refuse",
         refusal(r, "SOLOMONR_SIM_PACKAGE_SHA is "), last_line(r$out))
  # A copy inside another repository and committed there, clean: git run
  # from the copy finds the outer repository, whose HEAD and status are not
  # the copy's. Its test plan records "unknown" and dirty NA, not the outer
  # HEAD; its gate and study plans are refused, even with the outer HEAD
  # given as the commit, which cannot be checked there.
  inner <- pkg(file.path("outer", "p-inner"))
  outer <- dirname(inner)
  git_at(outer, "init", "-q")
  git_at(outer, "add", ".")
  git_at(outer, "-c", "user.name=harness-test", "-c", "user.email=harness-test", "commit", "-q", "-m",
         shQuote("a package copy below the top level"))
  outer_head <- git_at(outer, "rev-parse", "HEAD")
  record("contract", "inner copy: git there reads the outer HEAD", "yes",
         yes(identical(git_at(inner, "rev-parse", "HEAD"), outer_head) && !identical(outer_head, g_head)), outer_head)
  plans <- file.path(root, "inner-plans")
  r <- run_study(inner, plan_vars(file.path(plans, "test")), git = TRUE)
  info <- read_info(file.path(plans, "test"))
  record("contract", "inner copy, test plan: package_sha unknown, dirty NA", "yes",
         yes(r$status == 0L && identical(item(info, "package_sha"), "unknown") &&
               identical(item(info, "package_dirty"), "NA")),
         paste(item(info, "package_sha"), item(info, "package_dirty")))
  unclean <- "needs a clean checkout of the pinned commit at the top level of its git repository"
  r <- run_study(inner, plan_vars(file.path(plans, "gate"), purpose = "gate", design = "gate"), git = TRUE)
  record("contract", "inner copy, gate plan", "refuse", refusal(r, unclean), last_line(r$out))
  r <- run_study(inner, plan_vars(file.path(plans, "study"), purpose = "study", design = "run"), git = TRUE)
  record("contract", "inner copy, study plan", "refuse", refusal(r, unclean), last_line(r$out))
  r <- run_study(inner, c(plan_vars(file.path(plans, "gate-given"), purpose = "gate", design = "gate"),
                          SOLOMONR_SIM_PACKAGE_SHA = outer_head), git = TRUE)
  record("contract", "inner copy, gate plan, the outer HEAD given", "refuse", refusal(r, unclean), last_line(r$out))
  # The limit the contract's comments state: where git cannot be used, a
  # given commit is not checked, and a test plan records it as given.
  r <- run_study(inner, c(plan_vars(file.path(plans, "test-given")), SOLOMONR_SIM_PACKAGE_SHA = strrep("a", 40)),
                 git = TRUE)
  v <- item(read_info(file.path(plans, "test-given")), "package_sha")
  record("contract", "limit: inner copy, test plan, a given commit unchecked", "yes",
         yes(identical(v, strrep("a", 40))), paste(v, last_line(r$out)))
  # GIT_DIR does not reach git: the copy p-git records its own HEAD even
  # with GIT_DIR set to the outer repository's.
  r <- run_study(g, c(plan_vars(file.path(root, "git-plans", "test-git-dir")), GIT_DIR = file.path(outer, ".git")),
                 git = TRUE)
  v <- item(read_info(file.path(root, "git-plans", "test-git-dir")), "package_sha")
  record("contract", "test plan, GIT_DIR naming another repository", "yes", yes(identical(v, g_head)), v)
  # The run stage checks a gate or study plan's commit again
  # (sim_verify_plan()). The clean gate plan of p-git, its commit given,
  # passes at p-git, once the change to its sourced file is undone. The copy
  # inside another repository holds the same files, but git cannot check the
  # given commit there, so the plan is refused, not taken as its own.
  git_at(g, "checkout", "-q", "--", "lib/helper.R")
  clean_gate <- file.path(root, "git-plans", "clean")
  r <- run_study(g, c(verify_vars(clean_gate), SOLOMONR_SIM_PACKAGE_SHA = g_head), git = TRUE)
  record("contract", "verify: a gate plan at the top level, its commit given", "accept", outcome(r), last_line(r$out))
  outside <- "needs a checkout of the pinned commit at the top level of its git repository"
  r <- run_study(inner, c(verify_vars(clean_gate), SOLOMONR_SIM_PACKAGE_SHA = g_head), git = TRUE)
  record("contract", "verify: inner copy, a gate plan, its commit given", "refuse", refusal(r, outside),
         last_line(r$out))
  # A top-level repository with no commit, and one that names its objects
  # by SHA-256: neither has a HEAD of 40 hex digits, so git is not used for
  # the copy there. A gate plan stops, whatever commit is given, and the
  # run stage refuses a gate plan made elsewhere.
  unborn <- pkg("p-unborn")
  git_at(unborn, "init", "-q")
  r <- run_study(unborn, c(plan_vars(file.path(root, "unborn-plans", "gate"), purpose = "gate", design = "gate"),
                           SOLOMONR_SIM_PACKAGE_SHA = g_head), git = TRUE)
  record("contract", "no commit yet, gate plan, a commit given", "refuse", refusal(r, unclean), last_line(r$out))
  s256 <- pkg("p-sha256")
  made <- suppressWarnings(system2(git, c("-C", shQuote(s256), "init", "-q", "--object-format=sha256"),
                                   stdout = TRUE, stderr = TRUE))
  if (!is.null(attr(made, "status"))) return(skip("contract", "this git makes no SHA-256 repository: its cases"))
  git_at(s256, "add", ".")
  git_at(s256, "-c", "user.name=harness-test", "-c", "user.email=harness-test", "commit", "-q", "-m",
         shQuote("a repository with SHA-256 names"))
  r <- run_study(s256, c(plan_vars(file.path(root, "sha256-plans", "gate"), purpose = "gate", design = "gate"),
                         SOLOMONR_SIM_PACKAGE_SHA = strrep("a", 40)), git = TRUE)
  record("contract", "SHA-256 repository, gate plan, any commit given", "refuse", refusal(r, unclean),
         last_line(r$out))
  r <- run_study(s256, c(verify_vars(clean_gate), SOLOMONR_SIM_PACKAGE_SHA = g_head), git = TRUE)
  record("contract", "verify: SHA-256 repository, a gate plan, its commit given", "refuse", refusal(r, outside),
         last_line(r$out))
})

# The binding of the tasks' parts: sim_part() on parts made up here, both
# with the rows the plan gives (the results: each column at its full length)
# and without (the agreement checks and the failures: the tasks' pieces),
# against the same rows bound by rbind() and sorted by order().
if ("contract" %in% groups) local({
  contract <- new.env()
  sys.source(file.path(harness, "contract.R"), envir = contract)
  scenario <- rep(1:2, each = 3L)
  # Task k of a scenario: replications 1 to 4, 5 to 8, or 9 and 10, with 3
  # rows each in scenario 1 and 5 in scenario 2; `f` changes the task.
  parts <- function(f = function(d, k) d) {
    lapply(seq_along(scenario), function(k) {
      reps <- list(1:4, 5:8, 9:10)[[(k - 1L) %% 3L + 1L]]
      rows <- c(3L, 5L)[[scenario[[k]]]]
      r <- rep(reps, each = rows)
      f(data.frame(rep = r, row = rep(seq_len(rows), length(reps)), status = c("ok", "error")[seq_along(r) %% 2L + 1L],
                   x = sin(100 * k + seq_along(r)), stringsAsFactors = FALSE), k)
    })
  }
  gather <- function(p, rows = NULL) {
    part <- contract$sim_part("results", length(p), rows)
    for (k in seq_along(p)) part$add(k, paste0("task-", k), p[[k]])
    part$bind(scenario)
  }
  counts <- function(p) vapply(p, function(x) if (is.null(x)) 0L else nrow(x), 0L)
  reference <- function(p) {
    has <- which(counts(p) > 0L)
    if (!length(has)) return(NULL)
    out <- do.call(rbind, lapply(has, function(k) cbind(scenario = scenario[[k]], p[[k]])))
    if (!is.null(out$rep)) out <- out[order(out$scenario, out$rep), ]
    rownames(out) <- NULL
    out
  }
  bound <- list(
    "plain columns, tasks of unequal size" = parts(),
    "missing values and a logical column" = parts(function(d, k) {
      d$x[2:3] <- c(NA, NaN); d$status[1] <- NA; d$flag <- d$x > 0; d }),
    "a factor whose levels differ between tasks, and a date" = parts(function(d, k) {
      d$f <- factor(paste0("level", d$rep)); d$day <- as.Date("2026-01-01") + d$rep; d }),
    "a list column" = parts(function(d, k) { d$l <- lapply(d$rep, seq_len); d }),
    "an absent part and an empty one" = parts(function(d, k) if (k == 1L) NULL else if (k == 5L) d[0L, ] else d),
    "no row in any task" = parts(function(d, k) if (k == 1L) NULL else d[0L, ]),
    "a task's rows in reverse" = parts(function(d, k) if (k == 2L) d[rev(seq_len(nrow(d))), ] else d),
    "a missing replication number" = parts(function(d, k) { if (k == 2L) d$rep[3] <- NA; d }),
    "tasks with the same replications" = parts(function(d, k) { d$rep <- (d$rep - 1L) %% 4L + 1L; d }),
    "no column of replications" = parts(function(d, k) d[-1L]))
  for (b in names(bound)) {
    p <- bound[[b]]
    want <- reference(p)
    same <- c(plan = identical(gather(p, counts(p)), want), pieces = identical(gather(p), want))
    record("contract", paste("bind:", b), "yes", if (all(same)) "yes" else "no", paste(names(same), same, collapse = " "))
  }
  stops <- function(p, rows = NULL) tryCatch({ gather(p, rows); "accept" }, error = conditionMessage)
  differ <- "The tasks' results differ in their columns or column classes."
  refused <- list(
    list("another class in one task", parts(function(d, k) { if (k == 4L) d$row <- as.numeric(d$row); d }), differ),
    list("another column name in one task", parts(function(d, k) { if (k == 6L) names(d)[4L] <- "y"; d }), differ),
    list("a column fewer in one task", parts(function(d, k) if (k == 3L) d[-4L] else d), differ),
    list("a column more in one task", parts(function(d, k) { if (k == 3L) d$more <- 1; d }), differ),
    list("a column named scenario", parts(function(d, k) { d$scenario <- 1L; d }),
         "The study's results may not have a column `scenario`."))
  for (b in refused) {
    got <- unique(c(stops(b[[2]], counts(b[[2]])), stops(b[[2]])))
    record("contract", paste("bind:", b[[1]]), "refuse", if (identical(got, b[[3]])) "refuse" else "another outcome",
           paste(got, collapse = " | "))
  }
  p <- parts()
  got <- stops(p, counts(p) + c(0L, 0L, 1L, 0L, 0L, 0L))
  record("contract", "bind: a task with a row fewer than the plan's", "refuse",
         if (identical(got, "Task task-3 has 6 rows of results, not the plan's 7.")) "refuse" else "another outcome", got)
  # The tasks' pieces (the agreement checks and the failures) are let go
  # one column at a time while they are bound. In a new process, 20 tasks
  # of 10^5 rows with 5 columns of 8 bytes: 76.3 Mb of pieces. Binding them
  # takes 99.2 Mb (the pieces, the scenario's 7.6, and one column more),
  # and 160.2 if a column's pieces stay until the end, so a limit of 125 Mb
  # tells the two apart: under a limit, R collects its garbage before it
  # gives up. The process then asks for more than the limit leaves beside
  # the 83.9 Mb bound, which must stop, so that a limit that is not in
  # force does not pass.
  d <- file.path(work, "contract-pieces")
  dir.create(d)
  writeLines(c(
    "contract <- new.env()",
    "sys.source(commandArgs(TRUE)[[1L]], envir = contract)",
    "limit <- suppressWarnings(mem.maxVSize(125))",
    "part <- contract$sim_part('agreement', 20L)",
    "for (k in 1:20) part$add(k, k, data.frame(rep = as.numeric(1:1e5), a = k + 0, b = k + 1, c = k + 2, d = k + 3))",
    "x <- part$bind(1:20)",
    "cat('limit', round(limit), 'bound', dim(x), sum(x$d), '\\n')",
    "cat(tryCatch({ more <- numeric(8e6); 'no limit' }, error = conditionMessage), '\\n')"),
    file.path(d, "pieces.R"))
  r <- run_from(d, "pieces.R", file.path(harness, "contract.R"))
  record("contract", "bind: each column's pieces let go before the next", "yes",
         if (r$status == 0L && "limit 125 bound 2000000 6 2.7e+07 " %in% r$out &&
               any(grepl("^vector memory limit of 125", r$out))) "yes" else "no", paste(r$out, collapse = " | "))
  # The order check reads the rows in blocks. Every block length from 1 to
  # the number of rows and one more, on rows in order and with one row
  # changed in turn: a smaller replication number, a missing one, and a
  # scenario out of order; against order() on the whole columns.
  s <- rep(1:3, c(4L, 6L, 3L))
  r <- c(1:4, 1:6, 1:3)
  wrong <- 0L
  tried <- 0L
  for (i in 0:length(s)) for (change in c("rep", "missing", "scenario")) {
    s1 <- s
    r1 <- r
    if (i > 0L) switch(change, rep = r1[i] <- 0L, missing = r1[i] <- NA, scenario = s1[i] <- 4L)
    want <- !anyNA(r1) && identical(order(s1, r1), seq_along(s1))
    for (block in seq_len(length(s) + 1L)) {
      tried <- tried + 1L
      wrong <- wrong + !identical(contract$sim_in_order(s1, r1, block), want)
    }
  }
  record("contract", "order check: the same in blocks of every length", "yes", if (wrong == 0L) "yes" else "no",
         paste(tried, "checks,", wrong, "wrong"))
})

# ---- replay: the replay list of merge-chunks.R ----------------------------------

if ("replay" %in% groups) local({
  root <- file.path(work, "replay")
  version <- h_contracts[[length(h_contracts)]]
  software <- data.frame(kind = "r", name = "version", value = "4.6.1", stringsAsFactors = FALSE)
  base <- list(contract = version, study = "synthetic", purpose = "test", design = "run",
               package_sha = strrep("0", 40), script_sha256 = "s", contract_sha256 = "c", files_sha256 = "")
  # Scenarios 1 to 3, two tasks of 2 replications each; task 1 of each
  # scenario costs 50, 40, and 30, the others 10, 5, and 5.
  tasks <- data.frame(
    task_id = c("s0001-t0001", "s0001-t0002", "s0002-t0001", "s0002-t0002", "s0003-t0001", "s0003-t0002"),
    kind = "replications", scenario = c("1", "1", "2", "2", "3", "3"), task = c("1", "2"),
    rep_from = c("1", "3"), rep_to = c("2", "4"), seed = "1 2 3 4 5 6 7", rows_per_rep = "1",
    cost = c("50", "10", "40", "5", "30", "5"), stringsAsFactors = FALSE)
  # A plan with these tasks in the given chunks, and their task files.
  make <- function(name, chunk, reps = "4") {
    d <- file.path(root, name)
    h_write_csv(tasks, file.path(d, "plan", "tasks.csv"))
    h_write_kv(c(unlist(base), reps = reps), file.path(d, "plan", "plan-info.csv"))
    h_write_csv(data.frame(task_id = tasks$task_id, chunk = chunk, stringsAsFactors = FALSE),
                file.path(d, "plan", "assignment.csv"))
    h_write_csv(software, file.path(d, "plan", "software.csv"))
    for (ch in unique(chunk)) {
      dir.create(file.path(d, "chunks", paste0("chunk-", ch), "tasks"), recursive = TRUE)
      h_write_csv(software, file.path(d, "chunks", paste0("chunk-", ch), "software.csv"))
    }
    for (i in seq_len(nrow(tasks))) {
      row <- tasks[i, , drop = FALSE]
      reps <- seq.int(as.integer(row$rep_from), as.integer(row$rep_to))
      saveRDS(list(envelope = c(base, list(task = h_task_row(row))),
                   results = data.frame(rep = reps, x = as.numeric(reps)), agreement = NULL, failures = NULL,
                   timing = list()),
              file.path(d, "chunks", paste0("chunk-", chunk[[i]]), "tasks", paste0(row$task_id, ".rds")))
    }
    d
  }
  cases <- list(
    # 1 chunk: c and d both from chunk 0001, the two tasks of cost 5 in
    # task-id order.
    list("1 chunk", rep("0001", 6), "a=s0001-t0001 b=s0002-t0001 c=s0002-t0002 d=s0003-t0002"),
    # 2 chunks, both chosen by a and b: c from chunk 0001 (its cheapest,
    # cost 10, though chunk 0002 has tasks of cost 5) and d from chunk 0002
    # (two of cost 5: the lower task id).
    list("2 chunks: c and d from chunks 0001 and 0002", c("0001", "0001", "0002", "0002", "0001", "0002"),
         "a=s0001-t0001 b=s0002-t0001 c=s0001-t0002 d=s0002-t0002"),
    # 3 chunks: c from 0003, the one not yet chosen; d then from 0003, the
    # highest-numbered (cost 30), not the cheapest task of the plan (cost 5,
    # in chunk 0001).
    list("3 chunks: d from chunk 0003 once all are chosen", c("0001", "0002", "0002", "0003", "0003", "0001"),
         "a=s0001-t0001 b=s0002-t0001 c=s0002-t0002 d=s0003-t0001"))
  for (k in seq_along(cases)) {
    cs <- cases[[k]]
    d <- make(sprintf("r%02d", k), cs[[2]])
    r <- run_r("merge-chunks.R", c(file.path(d, "plan"), file.path(d, "chunks"), file.path(d, "merged")))
    f <- file.path(d, "merged", "replay-source.csv")
    got <- if (r$status == 0L && file.exists(f)) {
      x <- h_read_csv(f)
      paste0(x$rule, "=", x$task_id, collapse = " ")
    } else "merge refused"
    record("replay", cs[[1]], "yes", if (identical(got, cs[[3]])) "yes" else "no", got)
  }
  # The plan's reps, read in digits (review round 1): as.integer() alone
  # reads "4.0" and "04" as 4, and a number beyond R's integers stops the
  # merge with an R error. Refused by merge-chunks.R's own message.
  for (v in c("4.0", "04", "99999999999")) {
    d <- make(paste0("reps-", v), rep("0001", 6), reps = v)
    r <- run_r("merge-chunks.R", c(file.path(d, "plan"), file.path(d, "chunks"), file.path(d, "merged")))
    record("replay", paste("merge: the plan's reps", v), "refuse",
           refusal(r, "The plan's reps must be a whole number from 1 to 2147483647, in digits without a leading zero."),
           last_line(r$out))
  }
})

# ---- finalize: finalize-results.R ----------------------------------------------

if ("finalize" %in% groups) local({
  root <- file.path(work, "finalize")
  # The folders of a finished run as finalize-results.R reads them: three
  # tasks, whose earliest start and latest finish are in neither the first
  # nor the last row of timing/task-times.csv.
  make <- function(name, times = TRUE, files_item = TRUE, preflight = FALSE) {
    d <- file.path(root, name)
    info <- c(contract = "3", study = "synthetic", issue = "117", protocol = "FALSE", purpose = "test",
              design = "run", base_seed = "13", rng_kind = "L'Ecuyer-CMRG", normal_kind = "Inversion",
              sample_kind = "Rejection", r_version = "4.6.1", reps = "4", task_size = "2", n_scenarios = "2",
              n_tasks = "3", subset = "", script_sha256 = "s", contract_sha256 = "c",
              files_sha256 = "lib/helper.R=abc", package = "harnesstest", package_version = "1.0",
              package_sha = strrep("0", 40), package_dirty = "NA", created_utc = "2026-11-01T00:00:00.000Z")
    if (!files_item) info <- info[names(info) != "files_sha256"]
    h_write_kv(info, file.path(d, "plan", "plan-info.csv"))
    if (preflight) h_write_csv(data.frame(check = "c1", passed = TRUE), file.path(d, "plan", "preflight.csv"))
    dir.create(file.path(d, "chunks", "chunk-0001"), recursive = TRUE)
    m <- file.path(d, "merged")
    h_write_csv(data.frame(task_id = "s0001-t0001", content_sha256 = "x"), file.path(m, "manifest.csv"))
    h_write_csv(data.frame(scenario = 1L), file.path(m, "completeness.csv"))
    h_write_csv(data.frame(kind = "r", name = "version", value = "4.6.1"), file.path(m, "software.csv"))
    h_write_csv(data.frame(task_id = "s0001-t0001", identical = TRUE, other_cpu = FALSE), file.path(m, "replay.csv"))
    h_write_csv(data.frame(chunk = "0001", workers = "0", image_os = "local", image_version = "local"),
                file.path(m, "jobs.csv"))
    dir.create(file.path(d, "results", "timing"), recursive = TRUE)
    if (times) {
      h_write_csv(data.frame(task_id = c("s0001-t0001", "s0001-t0002", "s0002-t0001"),
                             started = c("2026-11-01T00:00:05.000Z", "2026-11-01T00:00:01.500Z",
                                         "2026-11-01T00:00:03.000Z"),
                             finished = c("2026-11-01T00:00:09.000Z", "2026-11-01T00:00:04.000Z",
                                          "2026-11-01T00:00:12.250Z"),
                             elapsed = c(4, 2.5, 9.25), agreement_seconds = c(1, 0, 1)),
                  file.path(d, "results", "timing", "task-times.csv"))
    }
    d
  }
  finalize <- function(d) {
    r <- run_r("finalize-results.R", file.path(d, c("plan", "chunks", "merged", "results")))
    f <- file.path(d, "results", "run-information.csv")
    list(r = r, kv = if (r$status == 0L && file.exists(f)) h_read_kv(f) else character())
  }
  item <- function(kv, name) if (name %in% names(kv)) kv[[name]] else "absent"
  x <- finalize(make("f01"))
  v <- item(x$kv, "first_task_started_utc")
  record("finalize", "first_task_started_utc: the earliest start", "yes",
         if (identical(v, "2026-11-01T00:00:01.500Z")) "yes" else "no", v)
  v <- item(x$kv, "last_task_finished_utc")
  record("finalize", "last_task_finished_utc: the latest finish", "yes",
         if (identical(v, "2026-11-01T00:00:12.250Z")) "yes" else "no", v)
  v <- item(x$kv, "sourced_files_sha256")
  record("finalize", "sourced_files_sha256: the plan's files_sha256", "yes",
         if (identical(v, "lib/helper.R=abc")) "yes" else "no", v)
  x <- finalize(make("f02", times = FALSE))
  v <- paste(item(x$kv, "first_task_started_utc"), item(x$kv, "last_task_finished_utc"))
  record("finalize", "no timing/task-times.csv: both NA", "yes", if (identical(v, "NA NA")) "yes" else "no", v)
  x <- finalize(make("f03", files_item = FALSE))
  v <- item(x$kv, "sourced_files_sha256")
  record("finalize", "a plan without files_sha256 (contract 2): NA", "yes", if (identical(v, "NA")) "yes" else "no",
         paste(v, last_line(x$r$out)))
  # Files the study wrote under names the harness writes (finding 2 of
  # review 3), refused even when the harness has nothing to put there: this
  # plan has no preflight.csv, rng-fingerprint.txt, or job-info.csv.
  coverage <- c("scenario,method,coverage", "1,T0,0.947")
  study_wrote <- list(
    list("the study wrote preflight.csv, the plan has none", "f04", "preflight.csv", FALSE, "a name that the harness writes"),
    list("the study wrote preflight.csv, the plan has one", "f05", "preflight.csv", TRUE, "a name that the harness writes"),
    list("the study wrote timing/rng-fingerprint.txt, the plan has none", "f06", file.path("timing", "rng-fingerprint.txt"),
         FALSE, "a name that the harness writes"),
    list("the study wrote timing/plan-job.csv, the plan has no job-info.csv", "f07", file.path("timing", "plan-job.csv"),
         FALSE, "a name that the harness writes"),
    list("the study wrote logs/coverage.txt", "f08", file.path("logs", "coverage.txt"), FALSE,
         "a folder that the harness writes"))
  for (cs in study_wrote) {
    d <- make(cs[[2]], preflight = cs[[4]])
    f <- file.path(d, "results", cs[[3]])
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    writeLines(coverage, f)
    x <- finalize(d)
    record("finalize", cs[[1]], "refuse", refusal(x$r, cs[[5]]), last_line(x$r$out))
  }
  d <- make("f09")
  dir.create(file.path(d, "results", "logs"))
  x <- finalize(d)
  record("finalize", "the study wrote an empty logs/ folder", "refuse", refusal(x$r, "a folder that the harness writes"),
         last_line(x$r$out))
  x <- finalize(make("f10", preflight = TRUE))
  record("finalize", "the plan's preflight.csv is copied", "yes",
         if (x$r$status == 0L && file.exists(file.path(root, "f10", "results", "preflight.csv"))) "yes" else "no",
         last_line(x$r$out))
  # The same names in another case (review round 1), refused by a message
  # that names the file as the study wrote it.
  in_case <- list(
    list("the study wrote Preflight.csv, the plan has one", "f11", "Preflight.csv", TRUE,
         "/results/Preflight.csv, a name that the harness writes"),
    list("the study wrote timing/Jobs.csv", "f12", file.path("timing", "Jobs.csv"), FALSE,
         "/results/timing/Jobs.csv, a name that the harness writes"),
    list("the study wrote LOGS/coverage.txt", "f13", file.path("LOGS", "coverage.txt"), FALSE,
         "/results/LOGS, a folder that the harness writes"))
  for (cs in in_case) {
    d <- make(cs[[2]], preflight = cs[[4]])
    f <- file.path(d, "results", cs[[3]])
    dir.create(dirname(f), showWarnings = FALSE, recursive = TRUE)
    writeLines(coverage, f)
    x <- finalize(d)
    record("finalize", cs[[1]], "refuse", refusal(x$r, cs[[5]]), last_line(x$r$out))
  }
})

# ---- local: run-local.R's choice of the study ------------------------------------

if ("local" %in% groups) local({
  if (!requireNamespace("pkgload", quietly = TRUE)) {
    return(skip("local", "no pkgload (the synthetic study's tasks load their package folder with it)"))
  }
  root <- file.path(work, "local")
  # A package folder for run-local.R, which runs only where DESCRIPTION names
  # solomonR (this one holds no code): the harness under test in
  # tools/sim, with a registry row and pins for the synthetic study
  # (tests/synthetic-study.R), and the file that study sources.
  pkg <- file.path(root, "pkg")
  sim <- file.path(pkg, "tools", "sim")
  dir.create(sim, recursive = TRUE)
  dir.create(file.path(pkg, "lib"))
  h_write_lines(c("Package: solomonR", "Version: 0.0.0"), file.path(pkg, "DESCRIPTION"))
  h_write_lines(c("# Sourced by the synthetic study.", "helper_value <- function() 1"), file.path(pkg, "lib", "helper.R"))
  file.copy(list.files(harness, full.names = TRUE), sim, recursive = TRUE)
  cat("synthetic,117,tools/sim/tests/synthetic-study.R,tools/sim/tests/synthetic-pins.csv,FALSE,\n",
      file = file.path(sim, "studies.csv"), append = TRUE)
  h_write_csv(data.frame(kind = c("r", "libraries", "repos"), name = c("version", "blas", "snapshot"),
                         value = c(paste(R.version$major, R.version$minor, sep = "."), "any", "none")),
              file.path(sim, "tests", "synthetic-pins.csv"))
  # run-local.R from the package folder; git finds no repository there.
  run_local <- function(...) {
    run_from(pkg, file.path(sim, "run-local.R"), c(...), set = c(GIT_DIR = file.path(work, "no-repository-here")))
  }
  said <- function(r, txt) any(grepl(txt, r$out, fixed = TRUE))
  yes <- function(ok) if (isTRUE(ok)) "yes" else "no"
  # The entries of a folder and the MD5 of each file, to show that a refused
  # command changed nothing.
  listing <- function(d) {
    f <- sort(list.files(d, recursive = TRUE, all.files = TRUE, include.dirs = TRUE, no.. = TRUE))
    paste(f, ifelse(dir.exists(file.path(d, f)), "folder", unname(tools::md5sum(file.path(d, f)))))
  }
  mismatch <- "is a run of study"

  # A run of the synthetic study, a second study beside smoke.
  run <- file.path(root, "run")
  r <- run_local("--study", "synthetic", "--reps", "4", "--chunks", "2", "--out", run)
  info <- file.path(run, "results", "run-information.csv")
  ok <- r$status == 0L && file.exists(info) && identical(h_read_kv(info)[["study"]], "synthetic")
  record("local", "new run, --study synthetic: every stage passes", "yes", yes(ok), last_line(r$out))
  if (!ok) return(invisible())
  # A --study that names another study is refused before anything runs.
  before <- listing(run)
  r <- run_local("--out", run, "--resume", "--study", "smoke")
  record("local", "--resume --study smoke, a synthetic run: refused", "refuse", refusal(r, mismatch), last_line(r$out))
  r <- run_local("--out", run, "--rerun-chunk", "1", "--study", "smoke")
  record("local", "--rerun-chunk 1 --study smoke, a synthetic run: refused", "refuse", refusal(r, mismatch),
         last_line(r$out))
  record("local", "both refusals left the run's folder as it was", "yes", yes(identical(listing(run), before)), "")
  # Without --study, the run's own study: a chunk again, then a resume after
  # a task file was lost.
  r <- run_local("--out", run, "--rerun-chunk", "1")
  ok <- r$status == 0L && said(r, "== Study synthetic (tools/sim/tests/synthetic-study.R), from ") &&
    length(list.files(file.path(run, "rerun", "chunk-0001", "tasks"), pattern = "[.]rds$")) > 0L
  record("local", "--rerun-chunk 1 without --study: the plan's study, identical tasks", "yes", yes(ok), last_line(r$out))
  lost <- sort(list.files(file.path(run, "chunks", "chunk-0002", "tasks"), pattern = "[.]rds$", full.names = TRUE))[[1]]
  want <- h_content_sha256(readRDS(lost))
  unlink(lost)
  r <- run_local("--out", run, "--resume")
  resumes <- file.path(run, "chunks", "chunk-0002", "resumes.csv")
  ok <- r$status == 0L && said(r, "== Study synthetic (tools/sim/tests/synthetic-study.R), from ") &&
    file.exists(lost) && identical(h_content_sha256(readRDS(lost)), want) &&
    file.exists(resumes) && nrow(h_read_csv(resumes)) == 1L && file.exists(info)
  record("local", "--resume without --study: the plan's study, the lost task again identical", "yes", yes(ok),
         last_line(r$out))
  r <- run_local("--out", run, "--resume", "--study", "synthetic")
  record("local", "--resume --study synthetic, the plan's own study", "accept", if (r$status == 0L) "accept" else "refuse",
         last_line(r$out))
  # The chunk number as the folders name it (review round 1): 0002 is chunk
  # 0002; a number outside 1 to 256, or of more than four digits, or with
  # white space, is refused by the script's message.
  r <- run_local("--out", run, "--rerun-chunk", "0002")
  ok <- r$status == 0L && said(r, "== Chunk 0002 again") &&
    length(list.files(file.path(run, "rerun", "chunk-0002", "tasks"), pattern = "[.]rds$")) > 0L
  record("local", "--rerun-chunk 0002: chunk 0002 again, identical tasks", "yes", yes(ok), last_line(r$out))
  for (v in c("1.5", "99999999999", "0", "257", "00002", " 1")) {
    r <- run_local("--out", run, "--rerun-chunk", v)
    record("local", paste0("--rerun-chunk \"", v, "\""), "refuse",
           refusal(r, "--rerun-chunk takes a chunk number from 1 to 256, in at most four digits"), last_line(r$out))
  }
  # A smoke run (review round 1): a copy of every file of the synthetic
  # run, its plan's study item made smoke. Its software.csv and chunks are
  # there, so a --study synthetic that were not refused would resume or
  # rerun it and write into the folder.
  smoke <- file.path(root, "smoke-run")
  dir.create(smoke)
  file.copy(list.files(run, full.names = TRUE, all.files = TRUE, no.. = TRUE), smoke, recursive = TRUE)
  kv <- h_read_kv(file.path(smoke, "plan", "plan-info.csv"))
  kv[["study"]] <- "smoke"
  h_write_kv(kv, file.path(smoke, "plan", "plan-info.csv"))
  before <- listing(smoke)
  record("local", "the smoke run's copy holds software.csv and both chunks", "yes",
         yes(file.exists(file.path(smoke, "software.csv")) &&
               all(dir.exists(file.path(smoke, "chunks", c("chunk-0001", "chunk-0002"))))), "")
  r <- run_local("--out", smoke, "--resume", "--study", "synthetic")
  record("local", "--resume --study synthetic, a smoke run: refused", "refuse", refusal(r, mismatch), last_line(r$out))
  r <- run_local("--out", smoke, "--rerun-chunk", "1", "--study", "synthetic")
  record("local", "--rerun-chunk 1 --study synthetic, a smoke run: refused", "refuse", refusal(r, mismatch),
         last_line(r$out))
  record("local", "both refusals left the smoke run's folder as it was", "yes", yes(identical(listing(smoke), before)), "")
  # Without --study, the plan's study, smoke: its software check (the smoke
  # pins, which add a tool row) differs from this run's software.csv (the
  # synthetic pins'), or fails where the smoke study's packages differ
  # from its pins, so the resume stops there, before any chunk.
  r <- run_local("--out", smoke, "--resume")
  ok <- r$status != 0L && said(r, "== Study smoke (tools/sim/studies/smoke/smoke-simulation.R), from ") &&
    (said(r, "The software changed since the run started") || said(r, "Software failed")) && !said(r, "== Chunk")
  record("local", "--resume without --study, a smoke run: the smoke study, stopped by its software", "yes", yes(ok),
         last_line(r$out))
  # A new run without --study is a smoke run, as before (stopped here by its
  # folder, which is not empty).
  r <- run_local("--out", run)
  ok <- said(r, "== Study smoke (tools/sim/studies/smoke/smoke-simulation.R)") && !said(r, "smoke-simulation.R), from") &&
    said(r, "must be empty or absent")
  record("local", "a new run without --study: the smoke study", "yes", yes(ok), last_line(r$out))
  r <- run_local("--out", file.path(root, "nothing-here"), "--resume")
  record("local", "--resume of a folder without a plan", "refuse", refusal(r, "Nothing to resume"), last_line(r$out))
})

# ---- fullsize: merge-test.R on a study made for it ------------------------------

if ("fullsize" %in% groups) local({
  root <- file.path(work, "fullsize")
  yes <- function(ok) if (isTRUE(ok)) "yes" else "no"
  item <- function(kv, name) if (name %in% names(kv)) kv[[name]] else "absent"
  num <- function(kv, name) suppressWarnings(as.numeric(item(kv, name)))
  # A package folder for merge-test.R, which runs only where DESCRIPTION
  # names solomonR (this one holds no code): the harness under test in
  # tools/sim, with registry rows for tests/merge-test-study.R, for that
  # script under another key, and for tests/synthetic-study.R, which does
  # not end with sim_main(study). The study's pattern is also where
  # merge-test.R looks for it without --pattern,
  # tools/sim/merge-test/mergetest.R; the other key has none there.
  make_pkg <- function(name) {
    d <- file.path(root, name)
    sim <- file.path(d, "tools", "sim")
    dir.create(sim, recursive = TRUE)
    h_write_lines(c("Package: solomonR", "Version: 0.0.0"), file.path(d, "DESCRIPTION"))
    file.copy(list.files(harness, full.names = TRUE), sim, recursive = TRUE)
    file.copy(file.path(sim, "tests", "merge-test-pattern.R"), file.path(sim, "merge-test", "mergetest.R"))
    cat("mergetest,117,tools/sim/tests/merge-test-study.R,tools/sim/tests/synthetic-pins.csv,TRUE,\n",
        "otherkey,117,tools/sim/tests/merge-test-study.R,tools/sim/tests/synthetic-pins.csv,TRUE,\n",
        "synthetic,117,tools/sim/tests/synthetic-study.R,tools/sim/tests/synthetic-pins.csv,FALSE,\n",
        sep = "", file = file.path(sim, "studies.csv"), append = TRUE)
    normalizePath(d, winslash = "/")
  }
  pkg <- make_pkg("pkg")
  # The entries of a folder and the MD5 of each file, to show that
  # merge-test.R only reads the package copy.
  listing <- function(d) {
    f <- sort(list.files(d, recursive = TRUE, all.files = TRUE, include.dirs = TRUE, no.. = TRUE))
    paste(f, ifelse(dir.exists(file.path(d, f)), "folder", unname(tools::md5sum(file.path(d, f)))))
  }
  before <- listing(pkg)
  test_pattern <- "tools/sim/tests/merge-test-pattern.R"
  n <- 0L
  # merge-test.R of the package folder `from`, run from the folder `cwd`,
  # with a work and an out folder of its own; unless `git`, git finds no
  # repository there. `pattern` NULL leaves out --pattern. `...` are
  # further options (a later one replaces an earlier one).
  run_tool <- function(..., set = character(), study = "mergetest", reps = "6", from = pkg, cwd = from, git = FALSE,
                       pattern = test_pattern) {
    n <<- n + 1L
    d <- file.path(root, sprintf("t%02d", n))
    if (!git) set <- c(set, GIT_DIR = file.path(work, "no-repository-here"))
    r <- run_from(cwd, file.path(from, "tools", "sim", "merge-test.R"),
                  c("--study", study, "--reps", reps, "--chunks", "2", if (!is.null(pattern)) c("--pattern", pattern),
                    "--work", file.path(d, "work"), "--out", file.path(d, "out"), ...), set = set)
    f <- file.path(d, "out", "merge-test.csv")
    list(r = r, dir = d, kv = if (file.exists(f)) h_read_kv(f) else character())
  }
  task_file <- function(x, id) {
    list.files(file.path(x$dir, "work", "chunks"), pattern = paste0("^", id, "[.]rds$"), recursive = TRUE,
               full.names = TRUE)
  }
  task_files <- function(x) list.files(file.path(x$dir, "work", "chunks"), pattern = "[.]rds$", recursive = TRUE)

  # A run of 6 replications: 3 scenarios in tasks of 4 (2 tasks each), 2 rows
  # per replication, 3 in scenario 2; an agreement row in each scenario's
  # first 2 replications; one warning; one preflight row.
  a <- run_tool()
  ok <- a$r$status == 0L && identical(item(a$kv, "verdict"), "pass") && identical(item(a$kv, "summary"), "completed")
  record("fullsize", "the test study at R = 6: every step passes, verdict pass", "yes", yes(ok), last_line(a$r$out))
  if (!ok) return(invisible())
  got <- paste(item(a$kv, "scenarios"), item(a$kv, "tasks"), item(a$kv, "chunks"), item(a$kv, "task_files"),
               item(a$kv, "results_rows"), item(a$kv, "agreement_rows"), item(a$kv, "failures_rows"),
               item(a$kv, "preflight_rows"))
  record("fullsize", "record: 3 scenarios, 6 tasks, 2 chunks, 6 files; 42, 6, 1, and 1 rows", "yes",
         yes(identical(got, "3 6 2 6 42 6 1 1")), got)
  got <- paste(item(a$kv, "results_row_bytes"), item(a$kv, "agreement_row_bytes"), item(a$kv, "failures_row_bytes"))
  record("fullsize", "record: 44, 24, and 36 bytes a row of the bound parts", "yes",
         yes(identical(got, "44 24 36") &&
               identical(item(a$kv, "results_columns"),
                         "scenario:integer rep:integer label:character status:character x:numeric p:numeric count:integer")),
         got)
  # The plan cannot be taken for a run's: seeds of zeros, and "synthetic"
  # for the commit and the checksums.
  plan <- file.path(a$dir, "work", "plan")
  info <- h_read_kv(file.path(plan, "plan-info.csv"))
  marks <- c(purpose = "study", design = "run", base_seed = "none", package_sha = "synthetic",
             script_sha256 = "synthetic", contract_sha256 = "synthetic", files_sha256 = "synthetic", synthetic = "TRUE")
  record("fullsize", "plan: purpose study; no base seed; \"synthetic\" for commit and checksums", "yes",
         yes(identical(info[names(marks)], marks)), paste(info[names(marks)], collapse = " "))
  record("fullsize", "plan: every task's seed is seven zeros", "yes",
         yes(all(h_read_csv(file.path(plan, "tasks.csv"))$seed == "0 0 0 0 0 0 0")), "")
  t <- readRDS(task_file(a, "s0002-t0002"))
  record("fullsize", "task file: the plan's marks in the envelope, made-up times of 0", "yes",
         yes(identical(t$envelope$task$seed, integer(7)) && identical(t$envelope$package_sha, "synthetic") &&
               identical(t$envelope$purpose, "study") && identical(t$timing$elapsed, 0) &&
               identical(names(t), c("envelope", "results", "agreement", "failures", "timing"))), "")
  res <- t$results
  record("fullsize", "task s0002-t0002: replications 5 and 6, 3 rows each, `rep` in front", "yes",
         yes(identical(res$rep, rep(5:6, each = 3L)) &&
               identical(names(res), c("rep", "label", "status", "x", "p", "count"))), paste(names(res), collapse = " "))
  # fill(): the rule of merge-test.R's made_up(), written out again here.
  frac <- function(x) x - floor(x)
  rule <- function(scenario, reps, rows, column) {
    j <- rep(seq_len(rows), times = length(reps)) + rows * (column - 1)
    frac(rep(frac(reps * 0.6180339887498949), each = rows) * (2 * j + 1) + frac(scenario * 0.41421356237309515))
  }
  record("fullsize", "fill(): the stated rule, column by column, strictly between 0 and 1", "yes",
         yes(identical(res$p, rule(2, 5:6, 3, 2)) && identical(res$x, stats::qnorm(rule(2, 5:6, 3, 1))) &&
               all(res$p > 0 & res$p < 1)), "")
  readme <- sub("\r$", "", readLines(file.path(harness, "README.md"), warn = FALSE, encoding = "UTF-8"))
  record("fullsize", "text: the README gives the rule's two constants", "yes",
         yes(any(grepl("0.6180339887498949", readme, fixed = TRUE)) &&
               any(grepl("0.41421356237309515", readme, fixed = TRUE))), "")
  record("fullsize", "record: no generator state, parallel not loaded, in either process", "yes",
         yes(identical(unname(a$kv[c("task_files_random_state", "task_files_parallel_loaded", "summary_random_state",
                                     "summary_parallel_loaded")]), c("absent", "FALSE", "absent", "FALSE"))), "")
  # The summary of a study run was computed, its files named, and deleted.
  record("fullsize", "record: the summary's six files, measures and decisions among them", "yes",
         yes(identical(item(a$kv, "summary_files"),
                       "agreement.csv decisions.csv performance.csv run-information.csv summary.rds timing/task-times.csv")),
         item(a$kv, "summary_files"))
  record("fullsize", "the summary's folder is deleted; --out holds the record and three logs", "yes",
         yes(!dir.exists(file.path(a$dir, "work", "summary")) &&
               setequal(list.files(file.path(a$dir, "out"), recursive = TRUE),
                        c("assign-log.txt", "merge-log.txt", "merge-test.csv", "summarize-log.txt"))),
         paste(list.files(file.path(a$dir, "out"), recursive = TRUE), collapse = " "))
  times <- vapply(c("task_files_seconds", "merge_checks_seconds", "summary_seconds", "read_bind_seconds",
                    "summarize_seconds", "write_seconds"), function(k) num(a$kv, k), 0)
  record("fullsize", "record: six times, each a number of 0 or more", "yes",
         yes(all(is.finite(times)) && all(times >= 0)), paste(times, collapse = " "))
  heap <- vapply(c(start = "heap_start_mb", read = "heap_peak_read_bind_mb", at = "heap_at_summarize_mb",
                   summarize = "heap_peak_summarize_mb", write = "heap_peak_write_mb", peak = "heap_peak_mb"),
                 function(k) num(a$kv, k), 0)
  record("fullsize", "record: R's heap by phase; the largest is the largest phase's", "yes",
         yes(all(is.finite(heap)) && heap[["start"]] > 0 && heap[["read"]] >= heap[["at"]] &&
               heap[["peak"]] == max(heap[c("read", "summarize", "write")])), paste(heap, collapse = " "))
  src <- item(a$kv, "resident_source")
  res_mb <- num(a$kv, "resident_peak_mb")
  measured <- src %in% c("VmHWM of /proc/self/status", "peak working set (Windows)") && is.finite(res_mb) && res_mb > 0
  record("fullsize", "record: the largest resident memory, or that it is not available", "yes",
         yes(if (file.exists("/proc/self/status")) measured && identical(src, "VmHWM of /proc/self/status")
             else measured || (identical(src, "not available") && identical(item(a$kv, "resident_peak_mb"), "NA"))),
         paste(item(a$kv, "resident_peak_mb"), src))
  b <- run_tool()
  hashes <- function(x) {
    f <- file.path(x$dir, "work", "merged", "manifest.csv")
    if (file.exists(f)) h_read_csv(f)[c("task_id", "content_sha256", "file_sha256")] else NULL
  }
  record("fullsize", "a second run writes the same task files (content and file SHA-256)", "yes",
         yes(!is.null(hashes(a)) && identical(hashes(a), hashes(b))), last_line(b$r$out))
  record("fullsize", "the two runs changed no file of the package copy", "yes", yes(identical(listing(pkg), before)), "")
  # Without --pattern: tools/sim/merge-test/<study key>.R of the package copy.
  x <- run_tool(pattern = NULL)
  record("fullsize", "without --pattern: the package copy's merge-test/mergetest.R", "yes",
         yes(x$r$status == 0L && identical(item(x$kv, "pattern"), "tools/sim/merge-test/mergetest.R") &&
               identical(item(x$kv, "pattern_sha256"), item(a$kv, "pattern_sha256"))), item(x$kv, "pattern"))

  # The run stage refuses the plan: here, where git finds no repository, by
  # the rule of a study run's checkout (sim_verify_plan()).
  run_stage <- function(from, plan_dir, name, git = FALSE) {
    set <- c(SOLOMONR_SIM_STAGE = "run", SOLOMONR_SIM_PLAN = plan_dir,
             SOLOMONR_SIM_TASKS = file.path(plan_dir, "chunks", "chunk-0001.txt"),
             SOLOMONR_SIM_OUT = file.path(root, name), SOLOMONR_SIM_WORKERS = "0")
    if (!git) set <- c(set, GIT_DIR = file.path(work, "no-repository-here"))
    r <- run_from(from, file.path(from, "tools", "sim", "tests", "merge-test-study.R"), set = set)
    r$ran <- length(list.files(file.path(root, name), pattern = "[.]rds$", recursive = TRUE))
    r
  }
  r <- run_stage(pkg, plan, "run-stage")
  record("fullsize", "the run stage on the made-up plan, no repository", "refuse",
         refusal(r, "A study run needs a checkout of the pinned commit"), last_line(r$out))
  record("fullsize", "the run stage wrote no task file", "yes", yes(r$ran == 0L), "")

  # The summary's own check of the task files, which the merge job runs
  # after merge-chunks.R has checked them. `change` gives the files to read
  # from those of the first run; its changed files go to `d`.
  summarize_files <- function(name, change) {
    d <- file.path(root, paste0("summarize-", name))
    dir.create(d)
    f <- sort(list.files(file.path(a$dir, "work", "chunks"), pattern = "[.]rds$", recursive = TRUE, full.names = TRUE))
    writeLines(change(f, d), file.path(d, "files.txt"))
    run_from(pkg, file.path(pkg, "tools", "sim", "tests", "merge-test-study.R"),
             set = c(SOLOMONR_SIM_STAGE = "summarize", SOLOMONR_SIM_PLAN = plan, SOLOMONR_SIM_IN = file.path(d, "files.txt"),
                     SOLOMONR_SIM_OUT = file.path(d, "out"), GIT_DIR = file.path(work, "no-repository-here")))
  }
  changed <- function(f, d, fun) {
    t <- fun(readRDS(f))
    g <- file.path(d, "changed.rds")
    saveRDS(t, g)
    g
  }
  r <- summarize_files("as-they-are", function(f, d) rev(f))
  record("fullsize", "summary: the run's task files, in another order", "accept",
         if (r$status == 0L) "accept" else "refuse", last_line(r$out))
  each_once <- "The task files are not the plan's tasks, each once."
  for (cs in list(
    list("missing", "a task file missing", each_once, function(f, d) f[-3L]),
    list("twice", "a task file twice", each_once, function(f, d) c(f, f[[3L]])),
    list("unknown", "a task that is not the plan's", each_once, function(f, d) {
      c(f[-3L], changed(f[[3L]], d, function(t) { t$envelope$task$task_id <- "s0009-t0001"; t }))
    }),
    list("row-short", "results with a row fewer than the plan's", "Task s0001-t0001 has 7 rows of results, not the plan's 8.", function(f, d) {
      c(f[-1L], changed(f[[1L]], d, function(t) { t$results <- t$results[-1L, , drop = FALSE]; t }))
    }))) {
    r <- summarize_files(cs[[1L]], cs[[4L]])
    record("fullsize", paste("summary:", cs[[2L]]), "refuse", refusal(r, cs[[3L]]), last_line(r$out))
  }

  # The limit on R's vector heap. In summarize(): the study holds 320 Mb
  # at once under a limit of 0.1 GB (102.4 Mb).
  x <- run_tool("--limit-gb", "0.1", set = c(HARNESS_TEST_VARIANT = "large-summary"))
  record("fullsize", "limit 0.1 GB, summarize() holds 320 Mb: exit status 1, verdict fail", "yes",
         yes(x$r$status != 0L && identical(item(x$kv, "verdict"), "fail") &&
               identical(item(x$kv, "summary"), "stopped at the limit on R's vector heap")), last_line(x$r$out))
  record("fullsize", "that stop is in the study's summarize(), by R's message", "yes",
         yes(identical(item(x$kv, "summary_stopped_in"), "the study's summarize()") &&
               grepl("vector memory limit of 102.4 Mb reached", item(x$kv, "summary_message"), fixed = TRUE)),
         item(x$kv, "summary_message"))
  # After a stop in the study's summarize(): its time and its heap, and
  # none for the writing of the summary's files, which did not start.
  no_write <- function(kv) {
    identical(unname(kv[c("write_seconds", "heap_peak_write_mb")]), c("NA", "NA")) &&
      is.finite(num(kv, "summarize_seconds")) && is.finite(num(kv, "heap_peak_summarize_mb"))
  }
  phases <- function(kv) {
    paste(unname(kv[c("summarize_seconds", "heap_peak_summarize_mb", "write_seconds", "heap_peak_write_mb")]),
          collapse = " ")
  }
  record("fullsize", "after the stop at the limit: no time or heap for the writing", "yes", yes(no_write(x$kv)),
         phases(x$kv))
  record("fullsize", "the same summary under the default limit of 12 GB", "accept",
         if (run_tool(set = c(HARNESS_TEST_VARIANT = "large-summary"))$r$status == 0L) "accept" else "refuse", "")
  # While the task files are read and bound: 2,880,000 rows of 44 bytes
  # (120.8 Mb bound), in 18 tasks, of constants, which compress to almost
  # nothing.
  big <- function(rows) c(HARNESS_TEST_ROWS = rows, HARNESS_TEST_PATTERN = "constant")
  x <- run_tool("--limit-gb", "0.1", reps = "24", set = big("40000"))
  record("fullsize", "limit 0.1 GB, 120.8 Mb of results: stopped while reading and binding", "yes",
         yes(x$r$status != 0L && identical(item(x$kv, "summary"), "stopped at the limit on R's vector heap") &&
               identical(item(x$kv, "summary_stopped_in"), "reading and binding the task files") &&
               identical(item(x$kv, "heap_at_summarize_mb"), "NA")),
         paste(item(x$kv, "summary_stopped_in"), last_line(x$r$out)))
  # The results are held once. Half as many, 60.4 Mb bound, fit under a
  # limit of 0.12 GB (122.9 Mb) once, with what summarize() takes beside
  # them, but not twice: the summary finishes only if the tasks' rows are
  # not kept beside the bound results. Under a limit, R collects its
  # garbage before it gives up, so this shows the memory in use and not
  # what R would have collected. (The verdict is another matter: the
  # resident memory holds R itself, some tens of Mb.)
  x <- run_tool("--limit-gb", "0.12", reps = "24", set = big("20000"))
  record("fullsize", "limit 0.12 GB, 60.4 Mb of results, held once: completed", "yes",
         yes(identical(item(x$kv, "results_bound_mb"), "60.4") && identical(item(x$kv, "limit_set_mb"), "122.9") &&
               identical(item(x$kv, "summary"), "completed")),
         paste(item(x$kv, "summary"), item(x$kv, "summary_stopped_in"), item(x$kv, "heap_peak_read_bind_mb")))
  y <- run_tool("--limit-gb", "0.5", reps = "24", set = big("20000"))
  record("fullsize", "the same task files under a limit of 0.5 GB", "accept",
         if (y$r$status == 0L && identical(item(y$kv, "verdict"), "pass")) "accept" else "refuse", last_line(y$r$out))
  record("fullsize", "record: the limit asked for, and the limit R reports, 512.0 Mb", "yes",
         yes(identical(item(y$kv, "limit_mb"), "512.0") && identical(item(y$kv, "limit_set_mb"), "512.0")),
         paste(item(y$kv, "limit_mb"), item(y$kv, "limit_set_mb")))
  bound <- num(y$kv, "results_bound_mb")
  record("fullsize", "record: 1,440,000 result rows, 60.4 Mb bound", "yes",
         yes(identical(item(y$kv, "results_rows"), "1440000") && identical(item(y$kv, "results_bound_mb"), "60.4")),
         paste(item(y$kv, "results_rows"), item(y$kv, "results_bound_mb")))
  # The heap recorded when summarize() starts is the heap in use then: the
  # bound results are there, once, and nothing else of their size.
  over <- num(y$kv, "heap_at_summarize_mb") - num(y$kv, "heap_start_mb")
  record("fullsize", "heap when summarize() starts: the start plus the bound results", "yes",
         yes(over >= bound && over <= 1.25 * bound),
         paste(item(y$kv, "heap_start_mb"), item(y$kv, "heap_at_summarize_mb")))
  # A limit R cannot set (below the 64 Mb it reserves when it starts).
  x <- run_tool("--limit-gb", "0.01")
  record("fullsize", "limit 0.01 GB: R does not accept it, no summary, verdict fail", "yes",
         yes(x$r$status != 0L && identical(item(x$kv, "summary"), "not run: R did not accept the limit") &&
               identical(item(x$kv, "limit_set_mb"), "Inf") && identical(item(x$kv, "verdict"), "fail")),
         last_line(x$r$out))
  # An error of the summary that is not about memory, and a summary that
  # draws a random number, which is recorded.
  x <- run_tool(set = c(HARNESS_TEST_VARIANT = "summary-error"))
  record("fullsize", "summarize() stops with its own error: verdict fail, its message", "yes",
         yes(x$r$status != 0L && identical(item(x$kv, "summary"), "stopped by an error that is not about memory") &&
               identical(item(x$kv, "summary_message"), "The summary's own error.") &&
               identical(item(x$kv, "summary_stopped_in"), "the study's summarize()")), last_line(x$r$out))
  record("fullsize", "after the summary's own error: no time or heap for the writing", "yes", yes(no_write(x$kv)),
         phases(x$kv))
  # A stop after summarize() has returned, while the summary's files are
  # written: summarize() returns a name that the contract does not allow.
  x <- run_tool(set = c(HARNESS_TEST_VARIANT = "summary-bad-name"))
  record("fullsize", "a stop while the summary's files are written: that phase", "yes",
         yes(x$r$status != 0L && identical(item(x$kv, "summary"), "stopped by an error that is not about memory") &&
               identical(item(x$kv, "summary_stopped_in"), "writing the summary's files") &&
               grepl("Summary names not allowed: Not Allowed", item(x$kv, "summary_message"), fixed = TRUE) &&
               all(is.finite(c(num(x$kv, "summarize_seconds"), num(x$kv, "write_seconds"),
                               num(x$kv, "heap_peak_write_mb"))))),
         paste(item(x$kv, "summary_stopped_in"), phases(x$kv)))
  x <- run_tool(set = c(HARNESS_TEST_VARIANT = "summary-draws"))
  record("fullsize", "summarize() draws a random number: recorded, verdict pass", "yes",
         yes(x$r$status == 0L && identical(item(x$kv, "summary_random_state"), "present") &&
               identical(item(x$kv, "task_files_random_state"), "absent")), item(x$kv, "summary_random_state"))
  # The verdict's rule on resident memory: summarize() holds 4 million cons
  # cells (213.6 Mb), outside R's vector heap and so outside its limit of
  # 0.1 GB (102.4 Mb). The summary completes; the process's largest
  # resident memory is above the limit.
  if (!measured) {
    skip("fullsize", "no largest resident memory on this system: the verdict's rule for it")
  } else {
    x <- run_tool("--limit-gb", "0.1", set = c(HARNESS_TEST_VARIANT = "resident-memory"))
    record("fullsize", "summary completed, resident memory above 0.1 GB: fail", "yes",
           yes(x$r$status != 0L && identical(item(x$kv, "summary"), "completed") &&
                 num(x$kv, "resident_peak_mb") > 102.4 && identical(item(x$kv, "verdict"), "fail") &&
                 identical(item(x$kv, "verdict_reason"),
                           paste0("the summary's largest resident memory, ", item(x$kv, "resident_peak_mb"),
                                  " Mb, is above the limit of 102.4 Mb"))),
           item(x$kv, "verdict_reason"))
  }

  # Refusals, each by the script's own message; none leaves a record.
  refused <- function(label, msg, ...) {
    x <- run_tool(...)
    record("fullsize", label, "refuse", if (length(x$kv)) "a record" else refusal(x$r, msg), last_line(x$r$out))
    x
  }
  with_pattern <- function(v) c(HARNESS_TEST_PATTERN = v)
  x <- refused("pattern: results() draws a random number", "set a seed or drew a random number", set = with_pattern("draws"))
  record("fullsize", "after the refusal of the draw: nothing was merged or summarized", "yes",
         yes(!dir.exists(file.path(x$dir, "work", "merged")) && !dir.exists(file.path(x$dir, "work", "summary"))), "")
  refused("pattern: results() sets a seed", "set a seed or drew a random number", set = with_pattern("seed"))
  x <- refused("pattern: results() leaves out a row", "gave 7 rows in task s0001-t0001 instead of 8", set = with_pattern("short"))
  record("fullsize", "after the refusal of the short results: no task file was written", "yes",
         yes(!length(task_files(x))), "")
  refused("pattern: results() with a column `rep`", "may not have a column `rep`", set = with_pattern("rep-column"))
  refused("pattern: results() with a column `scenario`", "may not have a column `scenario`",
          set = with_pattern("scenario-column"))
  refused("pattern: another column class in scenario 2", "other columns or column classes in task s0002-t0001",
          set = with_pattern("other-classes"))
  refused("pattern: agreement() without `rep` in front", "need `rep` as their first column",
          set = with_pattern("agreement-rep"))
  rep_msg <- function(part, id) {
    paste0("The pattern's ", part, " need `rep` as their first column: whole numbers (integer) among the task's ",
           "replications, in their order (task ", id, ").")
  }
  refused("pattern: agreement() with a `rep` outside the task", rep_msg("agreement", "s0001-t0001"),
          set = with_pattern("agreement-rep-outside"))
  refused("pattern: agreement() rows out of the order of `rep`", rep_msg("agreement", "s0001-t0001"),
          set = with_pattern("agreement-rep-order"))
  refused("pattern: agreement() with `rep` as doubles", rep_msg("agreement", "s0001-t0001"),
          set = with_pattern("agreement-rep-double"))
  refused("pattern: failures() with a `rep` outside the task", rep_msg("failures", "s0003-t0001"),
          set = with_pattern("failures-rep-outside"))
  # A `rep` of the run that is another task's: replication 1 in a second
  # task, which holds replications 5 and 6 (a check against the run's
  # replications alone would accept it).
  refused("pattern: agreement() with a `rep` of another task", rep_msg("agreement", "s0001-t0002"),
          set = with_pattern("agreement-rep-task"))
  refused("pattern: failures() with a `rep` of another task", rep_msg("failures", "s0003-t0002"),
          set = with_pattern("failures-rep-task"))
  # Valid rows that the cases above do not give, which must be accepted and
  # stored with their rep: an agreement row for every replication (so rows in a
  # scenario's later task and in a task's later replications) and a second
  # one for each task's first, and two warnings in the last replication of
  # each of scenario 3's tasks (4 and 6).
  x <- run_tool(set = with_pattern("rep-spread"))
  record("fullsize", "pattern: valid rows in later tasks and replications, ties too: accepted", "yes",
         yes(x$r$status == 0L && identical(item(x$kv, "verdict"), "pass")), last_line(x$r$out))
  got <- paste(item(x$kv, "agreement_rows"), item(x$kv, "failures_rows"))
  record("fullsize", "that run's record: 24 agreement rows and 4 warnings", "yes", yes(identical(got, "24 4")), got)
  rep_of <- function(id, part) {
    f <- task_file(x, id)
    if (length(f) == 1L) readRDS(f)[[part]]$rep
  }
  got <- list(rep_of("s0001-t0001", "agreement"), rep_of("s0003-t0002", "agreement"),
              rep_of("s0003-t0001", "failures"), rep_of("s0003-t0002", "failures"))
  record("fullsize", "that run's task files: `rep` as the pattern gave it", "yes",
         yes(identical(got, list(c(1L, 1:4), c(5L, 5:6), c(4L, 4L), c(6L, 6L)))),
         paste(vapply(got, paste, "", collapse = ","), collapse = " "))
  refused("pattern: results() stops", "The pattern's results() stopped in task s0001-t0001: The pattern's own error.",
          set = with_pattern("stops"))
  for (v in c("no-results", "unknown-part", "not-a-list")) {
    refused(paste("pattern:", v), "merge_test_pattern must be a list of functions", set = with_pattern(v))
  }
  refused("--pattern names a file that does not exist", "has no pattern for this test: tools/sim/tests/absent.R is missing",
          pattern = "tools/sim/tests/absent.R")
  refused("without --pattern, a study that has none in merge-test/",
          "has no pattern for this test: tools/sim/merge-test/otherkey.R is missing", study = "otherkey", pattern = NULL)
  refused("a study that is not in the registry", "is not in tools/sim/studies.csv", study = "absent")
  refused("a registry key that is not the script's study", "defines study mergetest, not otherkey", study = "otherkey")
  refused("a script that does not end with sim_main(study)", "must end with the call sim_main(study)", study = "synthetic")
  for (v in c("0", "2.5", "020", "99999999999")) {
    refused(paste("--reps", v), "--reps must be a whole number from 1 to 2147483647", reps = v)
  }
  for (v in c("0", "257", "02")) refused(paste("--chunks", v), "--chunks must be a whole number from 1 to 256", "--chunks", v)
  for (v in c("0", "abc", "1e1", "-1")) {
    refused(paste("--limit-gb", v), "--limit-gb must be a number above 0", "--limit-gb", v)
  }
  refused("an option the script does not have", "Unknown option --purpose", "--purpose", "test")
  refused("--stage, which is for the script's own use", "--stage and --job are for this script's own use", "--stage", "plan")
  refused("from a folder that is not the package root", "Run this from the root of the solomonR package.",
          cwd = dirname(pkg))
  n <- n + 1L
  d <- file.path(root, sprintf("t%02d", n))
  dir.create(file.path(d, "out"), recursive = TRUE)
  writeLines("kept", file.path(d, "out", "notes.txt"))
  r <- run_from(pkg, file.path(pkg, "tools", "sim", "merge-test.R"),
                c("--study", "mergetest", "--reps", "6", "--pattern", test_pattern, "--work", file.path(d, "work"),
                  "--out", file.path(d, "out")), set = c(GIT_DIR = file.path(work, "no-repository-here")))
  record("fullsize", "an --out folder that is not empty", "refuse", refusal(r, "must be empty or absent"), last_line(r$out))

  # --task-file: the column names and classes of a task file. Scenario 3's
  # first task of run `a` has all three parts; the pattern's first task has
  # no warning.
  real <- task_file(a, "s0003-t0001")
  x <- run_tool("--task-file", real)
  record("fullsize", "--task-file with the pattern's columns: the record says what was compared", "yes",
         yes(x$r$status == 0L && identical(item(x$kv, "schema_check"), paste0(
           "results: the same 6 columns and classes; agreement: the same 3 columns and classes; ",
           "failures: not compared (none from the pattern in its first task) as s0003-t0001.rds"))),
         item(x$kv, "schema_check"))
  other <- file.path(root, "other-task.rds")
  t <- readRDS(real)
  t$results$count <- as.numeric(t$results$count)
  saveRDS(t, other)
  x <- refused("--task-file whose results have another column class",
               "do not have the columns and classes of the task file", "--task-file", other)
  record("fullsize", "after the refusal of the task file's class: no task file was written", "yes",
         yes(!length(task_files(x))), "")
  # The agreement rows and the warnings are compared too. With the pattern
  # warning-first, the pattern's first task has all three parts.
  t <- readRDS(real)
  t$agreement$abs_diff <- as.integer(t$agreement$abs_diff)
  saveRDS(t, other)
  refused("--task-file whose agreement has another column class",
          "The pattern's agreement do not have the columns and classes of the task file", "--task-file", other)
  x <- run_tool("--task-file", real, set = with_pattern("warning-first"))
  record("fullsize", "--task-file, all three parts in the first task: compared", "yes",
         yes(x$r$status == 0L && identical(item(x$kv, "failures_rows"), "3") &&
               identical(item(x$kv, "schema_check"), paste0(
                 "results: the same 6 columns and classes; agreement: the same 3 columns and classes; ",
                 "failures: the same 5 columns and classes as s0003-t0001.rds"))),
         item(x$kv, "schema_check"))
  t <- readRDS(real)
  t$failures$count <- as.numeric(t$failures$count)
  saveRDS(t, other)
  refused("--task-file whose warnings have another column class",
          "The pattern's failures do not have the columns and classes of the task file", "--task-file", other,
          set = with_pattern("warning-first"))
  refused("--task-file that does not exist", "does not exist", "--task-file", file.path(root, "absent.rds"))

  # The workflow's "Check the inputs" step, as in the group inputs.
  bash <- if (nzchar(opts$bash)) opts$bash else unname(Sys.which("bash"))
  wf <- file.path(dirname(dirname(harness)), ".github", "workflows", "simulation-merge-test.yaml")
  if (!nzchar(bash) || grepl("system32", bash, ignore.case = TRUE)) {
    skip("fullsize", "no bash (give --bash PATH): the workflow's check of the inputs")
  } else if (!file.exists(wf)) {
    skip("fullsize", paste("no workflow file at", wf))
  } else {
    step <- workflow_step(sub("\r$", "", readLines(wf, warn = FALSE)), "Check the inputs",
                          file.path(root, "check-the-inputs.sh"))
    base <- c(SIM_STUDY = "smoke", SIM_PACKAGE_SHA = "e13e8bbd9bbcb9408afd267bd633fb4ab4a09fe5", SIM_REPS = "100",
              SIM_CHUNKS = "3", SIM_LIMIT_GB = "12")
    cases <- list(
      list("workflow: the pull request's values", c(), "accept"),
      list("workflow: reps 5000, chunks 16", c(SIM_REPS = "5000", SIM_CHUNKS = "16"), "accept"),
      list("workflow: reps 0", c(SIM_REPS = "0"), "refuse", "reps must be a whole number"),
      list("workflow: reps 2.5", c(SIM_REPS = "2.5"), "refuse", "reps must be a whole number"),
      list("workflow: reps 05000, a leading zero", c(SIM_REPS = "05000"), "refuse", "reps must be a whole number"),
      list("workflow: reps 99999999999 (merge-test.R refuses it)", c(SIM_REPS = "99999999999"), "accept"),
      list("workflow: chunks 256", c(SIM_CHUNKS = "256"), "accept"),
      list("workflow: chunks 257", c(SIM_CHUNKS = "257"), "refuse", "chunks must be a whole number from 1 to 256"),
      list("workflow: chunks 010 (bash reads 8)", c(SIM_CHUNKS = "010"), "refuse",
           "chunks must be a whole number from 1 to 256, without a leading zero"),
      list("workflow: limit_gb 0.5", c(SIM_LIMIT_GB = "0.5"), "accept"),
      list("workflow: limit_gb 0", c(SIM_LIMIT_GB = "0"), "refuse", "limit_gb must be above 0"),
      list("workflow: limit_gb 0.0", c(SIM_LIMIT_GB = "0.0"), "refuse", "limit_gb must be above 0"),
      list("workflow: limit_gb 1e1", c(SIM_LIMIT_GB = "1e1"), "refuse", "limit_gb must be a number in digits"),
      list("workflow: limit_gb abc", c(SIM_LIMIT_GB = "abc"), "refuse", "limit_gb must be a number in digits"),
      list("workflow: study key with a capital letter", c(SIM_STUDY = "Smoke"), "refuse", "Bad study key."),
      list("workflow: package_sha of 7 characters", c(SIM_PACKAGE_SHA = "e13e8bb"), "refuse",
           "package_sha must be a full commit SHA."))
    for (cs in cases) {
      vars <- base
      vars[names(cs[[2]])] <- cs[[2]]
      out <- with_env(vars, suppressWarnings(system2(bash, shQuote(step), stdout = TRUE, stderr = TRUE)))
      status <- if (is.null(attr(out, "status"))) 0L else as.integer(attr(out, "status"))
      got <- if (length(cs) >= 4L) refusal(list(status = status, out = out), cs[[4]]) else if (status == 0L) "accept" else "refuse"
      record("fullsize", cs[[1]], cs[[3]], got, last_line(out))
    }
  }

  # With git: in a clean checkout, the record gives HEAD; a commit given
  # that is not HEAD is refused; and the run stage, which can read HEAD
  # there, refuses the made-up plan because nothing in it is the checkout's.
  git <- unname(Sys.which("git"))
  if (!nzchar(git)) return(skip("fullsize", "no git on the PATH: the cases of a checkout"))
  g <- make_pkg("pkg-git")
  git_c <- function(...) {
    out <- suppressWarnings(system2(git, c("-C", shQuote(g), ...), stdout = TRUE, stderr = TRUE))
    if (!is.null(attr(out, "status")) && attr(out, "status") != 0L) h_fail("git failed: ", paste(out, collapse = " "))
    as.vector(out)
  }
  git_c("init", "-q")
  git_c("add", "DESCRIPTION", "tools")
  git_c("-c", "user.name=harness-test", "-c", "user.email=harness-test", "commit", "-q", "-m", shQuote("the test study"))
  head <- git_c("rev-parse", "HEAD")
  x <- run_tool(from = g, git = TRUE)
  record("fullsize", "in a clean checkout: the record gives HEAD, not dirty", "yes",
         yes(x$r$status == 0L && identical(item(x$kv, "package_sha"), head) && identical(item(x$kv, "package_dirty"), "FALSE")),
         paste(item(x$kv, "package_sha"), item(x$kv, "package_dirty")))
  refused("in a checkout: a commit given that is not HEAD", "but the checkout is at", from = g, git = TRUE,
          set = c(SOLOMONR_SIM_PACKAGE_SHA = strrep("0", 40)))
  r <- run_stage(g, file.path(x$dir, "work", "plan"), "run-stage-git", git = TRUE)
  record("fullsize", "the run stage on the made-up plan, in a checkout", "refuse",
         refusal(r, "The plan does not match this checkout (tasks, script, contract_file, sourced_files, package)"),
         last_line(r$out))
  record("fullsize", "the run stage wrote no task file there either", "yes", yes(r$ran == 0L), "")
})

# ---- merge: merge-chunks.R on tampered copies ----------------------------------

if ("merge" %in% groups) {
  if (!nzchar(opts$run)) {
    skip("merge", "no --run folder (plan/ and chunks/ of a finished run)")
  } else local({
    run <- normalizePath(opts$run, winslash = "/", mustWork = TRUE)
    for (f in c("plan/tasks.csv", "plan/software.csv", "chunks")) {
      if (!file.exists(file.path(run, f))) h_fail("The --run folder lacks ", f, ".")
    }
    ids <- sort(h_read_csv(file.path(run, "plan", "tasks.csv"))$task_id)
    chunks <- sort(grep("^chunk-[0-9]{4}$", list.dirs(file.path(run, "chunks"), recursive = FALSE, full.names = FALSE),
                        value = TRUE))
    if (length(ids) < 9L || length(chunks) < 2L) h_fail("The --run folder needs at least 9 tasks in at least 2 chunks.")
    pick <- function(k) ids[[k]]
    # Another SHA-256 for each file of study$files (or for a file of none).
    other_hash <- function(x) {
      if (length(x) && nzchar(x)) gsub("=[0-9a-f]{64}", paste0("=", strrep("0", 64)), x)
      else paste0("lib/helper.R=", strrep("0", 64))
    }
    edit_info <- function(d, name, fun) {
      f <- file.path(d, "plan", "plan-info.csv")
      kv <- h_read_kv(f)
      kv[[name]] <- fun(if (name %in% names(kv)) kv[[name]] else "")
      h_write_kv(kv, f)
    }
    task_path <- function(d, id) {
      f <- list.files(file.path(d, "chunks"), pattern = paste0("^", id, "[.]rds$"), recursive = TRUE, full.names = TRUE)
      if (length(f) != 1L) h_fail("Task ", id, " is not once in the copy.")
      f
    }
    edit_task <- function(d, id, fun) { f <- task_path(d, id); saveRDS(fun(readRDS(f)), f, compress = "xz") }
    cases <- list(
      "the untampered copy" = function(d) NULL,
      "a results row with rep NA" = function(d) edit_task(d, pick(1), function(t) { t$results$rep[1] <- NA; t }),
      "an extra column in one task" = function(d) edit_task(d, pick(2), function(t) { t$results$extra <- 1; t }),
      "a results row dropped" = function(d) edit_task(d, pick(3), function(t) { t$results <- t$results[-1, , drop = FALSE]; t }),
      "a seed integer changed" = function(d) edit_task(d, pick(4), function(t) {
        t$envelope$task$seed[3] <- t$envelope$task$seed[3] + 1L; t }),
      "the package commit changed" = function(d) edit_task(d, pick(5), function(t) {
        t$envelope$package_sha <- strrep("0", 40); t }),
      "a task file missing" = function(d) unlink(task_path(d, pick(6))),
      "a task in two chunks" = function(d) {
        f <- task_path(d, pick(7))
        other <- setdiff(file.path(d, "chunks", chunks), dirname(dirname(f)))[[1]]
        file.copy(f, file.path(other, "tasks"))
      },
      "a stray file among the tasks" = function(d) writeLines("x", file.path(d, "chunks", chunks[[1]], "tasks", "notes.txt")),
      "another package version in one chunk's software.csv" = function(d) {
        f <- file.path(d, "chunks", chunks[[1]], "software.csv")
        s <- h_read_csv(f)
        row <- which(s$kind == "package")[[1]]
        s$value[row] <- paste0(s$value[row], ".9")
        h_write_csv(s, f)
      },
      "no plan/software.csv" = function(d) unlink(file.path(d, "plan", "software.csv")),
      "one chunk's files directly in chunks/" = function(d) {
        unlink(file.path(d, "chunks", chunks[-1]), recursive = TRUE)
        src <- file.path(d, "chunks", chunks[[1]])
        file.copy(list.files(src, full.names = TRUE), file.path(d, "chunks"), recursive = TRUE)
        unlink(src, recursive = TRUE)
      },
      # The sourced files' SHA-256 (study$files, contract 3).
      "an envelope without files_sha256" = function(d) edit_task(d, pick(8), function(t) {
        t$envelope$files_sha256 <- NULL; t }),
      "an envelope with another files_sha256" = function(d) edit_task(d, pick(9), function(t) {
        t$envelope$files_sha256 <- other_hash(t$envelope$files_sha256); t }),
      "plan-info's files_sha256 changed after the chunks ran" = function(d) edit_info(d, "files_sha256", other_hash),
      "a plan of contract 2" = function(d) edit_info(d, "contract", function(x) "2"),
      # The plan's reps, which merge-chunks.R reads in digits (review round 1).
      "plan-info's reps with \".0\" appended" = function(d) edit_info(d, "reps", function(x) paste0(x, ".0")))
    for (k in seq_along(cases)) {
      d <- file.path(work, "merge", sprintf("m%02d", k))
      dir.create(d, recursive = TRUE)
      file.copy(file.path(run, c("plan", "chunks")), d, recursive = TRUE)
      cases[[k]](d)
      r <- run_r("merge-chunks.R", c(file.path(d, "plan"), file.path(d, "chunks"), file.path(d, "merged")))
      record("merge", names(cases)[[k]], if (k == 1L) "accept" else "refuse", if (r$status == 0L) "accept" else "refuse",
             last_line(r$out))
    }
    # The address scan on the run's own folders, as they are: the harness's
    # files of a real run, its logs among them, must pass its rules.
    own <- file.path(run, c("plan", "chunks", "merged", "replay", "results", "logs"))
    r <- run_r("scan-addresses.R", own[dir.exists(own)])
    record("merge", paste("the address scan of the run's", paste(basename(own[dir.exists(own)]), collapse = ", ")),
           "pass", if (r$status == 0L) "pass" else "fail", last_line(r$out))
  })
}

# ---- Summary -------------------------------------------------------------------

res <- do.call(rbind, outcomes)
if (is.null(res)) {
  cat("No case ran.\n")
  quit(save = "no", status = 1L)
}
cat(sprintf("\n%d cases: %d as expected, %d not.\n", nrow(res), sum(res$ok), sum(!res$ok)))
if (!all(res$ok)) {
  for (k in which(!res$ok)) cat(sprintf("  %s: %s gave %s, not %s.\n", res$group[k], res$case[k], res$got[k], res$expected[k]))
  quit(save = "no", status = 1L)
}
