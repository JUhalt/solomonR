# Contract between a simulation study's script and the harness in tools/sim
# (issue #117; see tools/sim/README.md).
#
# A study script sources this file from the package checkout, so the package
# commit fixes the script, this file, the files the script sources
# (study$files, whose SHA-256 the plan and every task record), and therefore
# every random number a task draws. The harness
# (.github/workflows/simulation-run.yaml and the other scripts in tools/sim,
# which come from the workflow's own commit) passes no seed to the script,
# and its assignment of tasks to jobs draws no random number: it only says
# which tasks a process runs and where the files go, and it checks and
# merges what comes back. No random number that the harness draws reaches
# a task: sim_run_task() assigns each task's stream just before the task
# runs, which overwrites any earlier draw. Apart from the study's base
# seed, from which this file makes the tasks' streams (set.seed(base) in
# sim_streams()), the harness sets set.seed(116) for the RNG fingerprint
# (tools/sim/rng-fingerprint.R, run by the planning job, or by
# run-local.R), in a process of its own that runs no task, and this file
# sets, in a gate, the base seed + 1 for the order of its tasks (sim_run()).
# A study's own code may set others inside its tasks, such as the seeds of
# its agreement checks. The harness's own tests (tools/sim/tests/run-tests.R),
# which run in its pull requests only, draw their own.
#
# The script defines a list `study` (its fields are listed in
# sim_check_study() below), then calls sim_main(study). What sim_main() does
# is set by the environment:
#
#   SOLOMONR_SMOKE_DIR        Set by tools/check-validation-scripts.R. Plans,
#                             runs, and summarizes the study's smoke
#                             scenarios in that folder, in this process, with
#                             the code-testing seed and SOLOMONR_SMOKE_REPS
#                             replications (default 2). Takes precedence.
#   SOLOMONR_SIM_STAGE        plan, preflight, run, or summarize. Unset, the
#                             script stops: the single-machine route is
#                             tools/sim/run-local.R, which runs these stages
#                             with the harness's checks (design 1.4 had the
#                             script run everything in one process instead).
#   SOLOMONR_SIM_PURPOSE      test (default), gate, or study: which base seed
#                             the plan uses and what the summary may contain.
#   SOLOMONR_SIM_DESIGN       run (default) or gate: the gate's fixed size,
#                             its task size, and its timing projection.
#   SOLOMONR_SIM_REPS         Replications per scenario (a gate's size is
#                             fixed by the study; a test is at most 20).
#                             Read with sim_whole(), as are the task size,
#                             the workers, SOLOMONR_SMOKE_REPS, the scenario
#                             numbers of a subset, and plan-info.csv's reps,
#                             task_size, and subset: a whole number in
#                             digits without a leading zero or white space
#                             around them, within R's integers; anything
#                             else stops with the contract's message, which
#                             names the range and says "in digits without a
#                             leading zero". (A blank task size is the
#                             study's own.)
#   SOLOMONR_SIM_SUBSET       Plan stage: empty or "all" (every scenario),
#                             "fallback" (the scenarios study$gate$fallback()
#                             keeps: a study run after a gate that chose
#                             them, or a test of that plan; never a gate's
#                             design), or, in a test only, scenario numbers
#                             separated by spaces or commas. A subset keeps
#                             the full table's streams.
#   SOLOMONR_SIM_TASK_SIZE    Plan stage, test runs of design run only:
#                             replications per task instead of the study's,
#                             so that a test has several tasks per scenario.
#   SOLOMONR_SIM_PLAN         Folder of the plan files (written by plan).
#   SOLOMONR_SIM_TASKS        File with the ids of the tasks to run (run).
#   SOLOMONR_SIM_WORKERS      PSOCK workers (run), 0 or more; 0 runs the
#                             tasks in this process.
#   SOLOMONR_SIM_OUT          Output folder (run, summarize).
#   SOLOMONR_SIM_IN           File listing the task files (summarize).
#   SOLOMONR_SIM_PACKAGE_SHA  The package commit. Where git can be used for
#                             the package copy (the copy is the top level
#                             of its repository, and HEAD is a commit of
#                             40 hex digits), it must equal `git rev-parse
#                             HEAD`. Elsewhere a test run takes it
#                             unchecked, and a gate or study run stops in
#                             every stage that reads it (sim_git_head()).
#
# Seeds. Each scenario has its own L'Ecuyer-CMRG stream (L'Ecuyer et al.,
# 2002) under RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection"): scenario 1
# takes nextRNGStream() of the state that set.seed(base) leaves, scenario s
# the s-th stream, in the order of the scenario table; task k of a scenario
# takes the stream after k - 1 calls of nextRNGSubStream(). A task sets its
# substream at its start and draws only from it, so its output depends only
# on its row of the plan, the code, and the platform's arithmetic, never on
# the job, the worker, the order of the tasks, or how many jobs share the
# work. Every summary is computed from the replications in the order of
# scenario and replication number.
#
# Timing. A task records its start, its finish, its job's start (when the
# job's process began handing out tasks; it tells the tasks of one job from
# another's), and its worker seconds, split into agreement checks (the code
# the study wraps in sim_time_agreement()) and replications (the rest).
# Timing is the one part of a task file that may differ between two runs of
# the task; it is never hashed or summarized.
#
# Faults. A fit that fails is a result. Any other error in a replication
# stops the task: the task id, the replication, and the message are written
# to failed-tasks/<task id>.csv in the output folder, the job's other tasks
# are skipped, and the stage fails. The job is then run again once, on a
# new machine. A fault that recurs is a code fault, which needs a new
# commit, a new plan, and an amendment; a fault that does not recur is
# reported, and the rerun's output takes the place of the job's: a chunk's
# task files, or the merge job's replay, which is only compared with the
# chunks' (tools/sim/README.md, "Running in the cloud").
#
# Reference:
# L'Ecuyer, P., Simard, R., Chen, E. J., & Kelton, W. D. (2002). An
# object-oriented random-number package with many long streams and
# substreams. Operations Research, 50(6), 1073-1075.
# https://doi.org/10.1287/opre.50.6.1073.358
#
# R code in this file is ASCII. Nothing here reads DESCRIPTION beyond the
# Package and Version fields, or calls git log, Sys.getenv() without a name,
# or Sys.info().

sim_contract_version <- "3"

sim_setting <- function(name, default = "") {
  value <- Sys.getenv(name)
  if (nzchar(value)) value else default
}

sim_need <- function(name) {
  value <- Sys.getenv(name)
  if (!nzchar(value)) stop(name, " must be set for this stage.", call. = FALSE)
  value
}

sim_is_worker <- function() identical(Sys.getenv("SOLOMONR_SIM_ROLE"), "worker")

# A whole number of at least `lowest`, written in digits without a leading
# zero and within R's integers (to 2147483647), from a setting or a plan
# file; NA otherwise. as.integer() alone reads "2.5" as 2 and "1e2" as 100,
# and turns a longer number into NA with a warning. The pattern alone
# decides: " 5" (white space around the digits) is NA too.
sim_whole <- function(x, lowest = 1L) {
  if (length(x) != 1L || is.na(x)) return(NA_integer_)
  x <- as.character(x)
  v <- if (grepl("^(0|[1-9][0-9]*)$", x)) suppressWarnings(as.integer(x)) else NA_integer_
  if (is.na(v) || v < lowest) NA_integer_ else v
}

# TRUE if `x`, a value the study's script gives, is one whole number from
# `lowest` to `highest` (R's integers by default).
sim_is_whole <- function(x, lowest = 1, highest = .Machine$integer.max) {
  is.numeric(x) && length(x) == 1L && is.finite(x) && x == trunc(x) && x >= lowest && x <= highest
}

# CSV files with LF line ends on every platform, so that their bytes do not
# depend on where they were written.
sim_write_csv <- function(x, path) {
  dir.create(dirname(path), showWarnings = FALSE, recursive = TRUE)
  con <- file(path, open = "wb")
  on.exit(close(con))
  utils::write.table(x, con, sep = ",", qmethod = "double", row.names = FALSE,
                     col.names = TRUE, eol = "\n", na = "NA")
  invisible(path)
}

sim_read_csv <- function(path) {
  utils::read.csv(path, colClasses = "character", check.names = FALSE,
                  na.strings = character(0), stringsAsFactors = FALSE)
}

sim_write_kv <- function(values, path) {
  sim_write_csv(data.frame(item = names(values), value = unname(as.character(values)),
                           stringsAsFactors = FALSE), path)
}

sim_read_kv <- function(path) {
  x <- sim_read_csv(path)
  stats::setNames(x$value, x$item)
}

# SHA-256 of a text file with CR LF read as LF, which is how git stores it:
# the value is the same in a Windows working tree and a Linux checkout.
sim_sha256_text <- function(path) {
  bytes <- readBin(path, "raw", file.size(path))
  cr <- which(bytes == as.raw(13L))
  cr <- cr[cr < length(bytes) & bytes[cr + 1L] == as.raw(10L)]
  if (length(cr)) bytes <- bytes[-cr]
  unname(tools::sha256sum(bytes = bytes))
}

sim_utc <- function(time = Sys.time()) format(time, "%Y-%m-%dT%H:%M:%OS3Z", tz = "UTC")
sim_parse_utc <- function(x) as.POSIXct(x, format = "%Y-%m-%dT%H:%M:%OSZ", tz = "UTC")

# ---- Timing of agreement checks ------------------------------------------------

# The study wraps the code of its agreement checks in sim_time_agreement();
# the seconds are added to the current task's agreement time, and the rest
# of the task's time counts as replication time. Calls must not be nested.
sim_clock <- new.env(parent = emptyenv())
sim_clock$agreement <- 0

sim_time_agreement <- function(expr) {
  start <- proc.time()[["elapsed"]]
  on.exit(sim_clock$agreement <- sim_clock$agreement + (proc.time()[["elapsed"]] - start))
  force(expr)
}

# ---- The study's definition ----------------------------------------------------

# Required fields of `study`:
#   key              short name, as in tools/sim/studies.csv
#   issue            the issue that holds the protocol
#   protocol         TRUE for a validation protocol: then the summary of
#                    any purpose but "study" (smoke mode included) may hold
#                    only elements named agreement, run-information, and
#                    timing/<name>. Only the names are checked, not what
#                    the elements hold: that such a summary computes no
#                    performance measure, decision, or failure count rests
#                    on the study's summarize()
#   seeds            named integers: study, gate, test (base seeds)
#   scenarios        data frame; column `scenario` is 1, 2, ... in the order
#                    of the protocol's scenario table
#   task_size        replications per task in a run
#   rows_per_rep     function(s): rows that one replication of scenario row s
#                    stores
#   cost             function(s, reps): relative expected time of a task's
#                    replications, greater than 0 (used only to balance the
#                    jobs and to size them from the gate's seconds per unit
#                    of cost); task 1 of a scenario adds agreement_cost(s)
#                    if the study gives one
#   replicate        function(s, rep): one replication; draws only from the
#                    current RNG state and returns list(results = data frame
#                    of rows_per_rep(s) rows, agreement = data frame or NULL),
#                    with the same columns and column classes in every task.
#                    A fit that fails is a result (a row with its status); any
#                    other error stops the task. Agreement checks go inside
#                    sim_time_agreement().
#   summarize        function(results, agreement, failures, scenarios, info),
#                    or with a further argument `preflight` (the preflight's
#                    checks, or NULL): a named list of data frames, each
#                    written as <name>.csv;
#                    a name is lower case, may start with "timing/", and is
#                    not one the harness writes (sim_reserved_names). The
#                    element "run-information" (item, value) is the study's
#                    part of run-information.csv; the harness adds its own
#                    items and refuses a name that both write.
# Optional fields:
#   reps_allowed     values of R a study run may use (the protocol's list)
#   gate             list(reps, task_size, ladder, divisor, cap_hours,
#                    allowance, warmup_minutes, group, fallback,
#                    fallback_label, project): the timing gate; see
#                    sim_gate_default(). The plan records its allowance
#                    (1 without one), and assign-chunks.R sizes a run's
#                    jobs with it, the allowance with which the gate chose R
#   preflight        function(): data frame (check, passed, detail) of the
#                    protocol's stops before any task
#   smoke_scenarios  scenario numbers that the smoke mode runs
#   agreement_cost   function(s): the cost, in the units of cost(), of the
#                    agreement checks that task 1 of scenario row s carries
#                    (0 or more); it is added to that task's cost, and the
#                    gate's seconds per unit of cost then come from
#                    replication time alone
#   files            paths, relative to the package root, of the files the
#                    script sources besides this one; their SHA-256 is part
#                    of the plan and of every task's envelope, like the
#                    script's, and a gate or study run needs them committed
#   package_root     folder of the package (default ".")
sim_check_study <- function(study) {
  need <- c("key", "issue", "protocol", "seeds", "scenarios", "task_size",
            "rows_per_rep", "cost", "replicate", "summarize")
  missing <- setdiff(need, names(study))
  if (length(missing)) stop("`study` lacks: ", paste(missing, collapse = ", "), call. = FALSE)
  if (!is.logical(study$protocol) || length(study$protocol) != 1L || is.na(study$protocol)) {
    stop("`study$protocol` must be TRUE or FALSE.", call. = FALSE)
  }
  if (!all(c("study", "gate", "test") %in% names(study$seeds))) {
    stop("`study$seeds` needs the base seeds study, gate, and test.", call. = FALSE)
  }
  if (length(unique(study$seeds[c("study", "gate", "test")])) != 3L) {
    stop("The base seeds of study, gate, and test must differ.", call. = FALSE)
  }
  # set.seed() takes an integer, and a run of the gate's design orders its
  # tasks with set.seed(seed + 1).
  if (!all(vapply(c("study", "gate", "test"), function(p) sim_is_whole(study$seeds[[p]], -.Machine$integer.max,
                                                                      .Machine$integer.max - 1), TRUE))) {
    stop("The base seeds of study, gate, and test must be whole numbers from ", -.Machine$integer.max, " to ",
         .Machine$integer.max - 1L, ".", call. = FALSE)
  }
  if (!sim_is_whole(study$task_size)) {
    stop("`study$task_size` must be a whole number from 1 to ", .Machine$integer.max, ".", call. = FALSE)
  }
  if (!is.null(study$gate) && !(sim_is_whole(study$gate$reps) && sim_is_whole(study$gate$task_size))) {
    stop("`study$gate$reps` and `study$gate$task_size` must be whole numbers from 1 to ", .Machine$integer.max, ".",
         call. = FALSE)
  }
  sc <- study$scenarios
  if (!is.data.frame(sc) || !identical(sc$scenario, seq_len(nrow(sc)))) {
    stop("`study$scenarios$scenario` must be 1, 2, ... in table order.", call. = FALSE)
  }
  f <- study$files
  if (!is.null(f) && (!is.character(f) || anyNA(f) || any(!nzchar(f)) || anyDuplicated(f))) {
    stop("`study$files` must be distinct paths.", call. = FALSE)
  }
  if (!is.null(study$agreement_cost) && !is.function(study$agreement_cost)) {
    stop("`study$agreement_cost` must be a function.", call. = FALSE)
  }
  invisible(study)
}

# The allowance of the study's timing gate (1 without one): the factor on
# the gate's projection and, through plan-info.csv, on a run's job sizes.
sim_allowance <- function(study) if (is.null(study$gate$allowance)) 1 else as.numeric(study$gate$allowance)

# The cost of the agreement checks that task 1 of scenario row `s` carries
# (study$agreement_cost(), 0 without one).
sim_agreement_cost <- function(study, s) {
  if (!is.function(study$agreement_cost)) return(0)
  a <- as.numeric(study$agreement_cost(s))
  if (length(a) != 1L || !is.finite(a) || a < 0) {
    stop("study$agreement_cost() must give a number of 0 or more (scenario ", s$scenario, ").", call. = FALSE)
  }
  a
}

# Files the harness writes into the results folder; a study's summary may not
# use these names.
sim_reserved_names <- c("manifest", "completeness", "software", "replay", "preflight", "summary",
                        "timing/task-times", "timing/jobs", "timing/plan-job", "timing/merge-job",
                        "timing/gate-times", "timing/gate-projection", "timing/gate-summary",
                        "timing/rng-fingerprint")
# The files of the timing gate's projection (sim_gate_default() or the
# study's gate$project), written under timing/.
sim_gate_names <- c("gate-times", "gate-projection", "gate-summary")
# What a protocol's smoke, test, or gate summary may hold, besides timing/.
sim_test_summary_names <- c("agreement", "run-information")

# ---- Streams and the plan ------------------------------------------------------

sim_streams <- function(base_seed, n_scenarios, n_tasks) {
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(base_seed)
  stream <- get(".Random.seed", envir = globalenv())
  out <- vector("list", n_scenarios)
  for (s in seq_len(n_scenarios)) {
    stream <- parallel::nextRNGStream(stream)
    sub <- stream
    seeds <- vector("list", n_tasks)
    for (k in seq_len(n_tasks)) {
      seeds[[k]] <- sub
      sub <- parallel::nextRNGSubStream(sub)
    }
    out[[s]] <- seeds
  }
  out
}

# The size and seed of a plan, from its purpose and design. `reps` is text
# (a setting, or the plan's item); `task_size` (text; empty for the study's
# own) is for test runs of design run only.
sim_plan_spec <- function(study, purpose, design, reps, task_size = "") {
  if (!purpose %in% c("test", "gate", "study")) stop("Unknown purpose: ", purpose, call. = FALSE)
  if (!design %in% c("run", "gate")) stop("Unknown design: ", design, call. = FALSE)
  if (purpose == "gate" && design != "gate") stop("Purpose gate needs design gate.", call. = FALSE)
  if (purpose == "study" && design != "run") stop("Purpose study needs design run.", call. = FALSE)
  if (design == "gate" && is.null(study$gate)) stop("This study has no timing gate.", call. = FALSE)
  reps <- sim_whole(reps, 1L)
  # Refused for every purpose, though a gate then takes its own.
  if (is.na(reps)) {
    stop("The number of replications must be a whole number from 1 to ", .Machine$integer.max,
         ", in digits without a leading zero.", call. = FALSE)
  }
  if (design == "gate") {
    size <- as.integer(study$gate$task_size)
    reps <- if (purpose == "test") min(as.integer(study$gate$reps), reps) else as.integer(study$gate$reps)
  } else {
    size <- as.integer(study$task_size)
  }
  task_size <- if (is.null(task_size)) "" else as.character(task_size)
  if (length(task_size) != 1L || is.na(task_size)) stop("The task size must be one value.", call. = FALSE)
  # Empty or blank: the study's own. Otherwise digits only, with no white
  # space around them, and within R's integers: a longer number fits the
  # pattern but is NA to as.integer().
  if (nzchar(trimws(task_size))) {
    if (purpose != "test" || design != "run") {
      stop("Only a test run of design run may set its own task size.", call. = FALSE)
    }
    size <- sim_whole(task_size, 1L)
    if (is.na(size)) {
      stop("The task size must be a whole number from 1 to ", .Machine$integer.max,
           ", in digits without a leading zero.", call. = FALSE)
    }
  }
  # The protocols allow code-testing runs of at most 20 replications per
  # scenario, with seeds the study and the gate do not use.
  if (purpose == "test" && reps > 20L) stop("A test run has at most 20 replications.", call. = FALSE)
  if (purpose == "study" && !is.null(study$reps_allowed) && !reps %in% study$reps_allowed) {
    stop("R = ", reps, " is not one of the protocol's values: ",
         paste(study$reps_allowed, collapse = ", "), call. = FALSE)
  }
  list(purpose = purpose, design = design, reps = reps, size = size,
       base_seed = as.integer(study$seeds[[purpose]]))
}

# The scenarios a plan covers (SOLOMONR_SIM_SUBSET): NULL for all of them;
# "fallback" for those study$gate$fallback() keeps (the protocol's smaller
# design, for a study run after a gate that chose it, or a test of that
# plan; never a plan of the gate's design); or, in a test only, a list of
# scenario numbers. sim_plan() keeps the full table's streams for them.
sim_plan_subset <- function(study, spec, value) {
  value <- trimws(value)
  if (!nzchar(value) || identical(value, "all")) return(NULL)
  sc <- study$scenarios
  if (identical(value, "fallback")) {
    if (spec$design == "gate") stop("The timing gate runs every scenario.", call. = FALSE)
    if (is.null(study$gate) || !is.function(study$gate$fallback)) {
      stop("This study has no fallback.", call. = FALSE)
    }
    keep <- as.logical(study$gate$fallback(sc))
    if (length(keep) != nrow(sc) || anyNA(keep) || !any(keep)) {
      stop("study$gate$fallback() must keep some scenarios and say so for each.", call. = FALSE)
    }
    return(sc$scenario[keep])
  }
  if (spec$purpose != "test") stop("Only a test run may plan a list of scenarios.", call. = FALSE)
  tokens <- strsplit(value, "[ ,]+")[[1]]
  # A number beyond R's integers is NA, and refused below.
  s <- vapply(tokens, sim_whole, 0L, lowest = 1L, USE.NAMES = FALSE)
  if (!length(s) || anyNA(s) || anyDuplicated(s) || !all(s %in% sc$scenario)) {
    stop("SOLOMONR_SIM_SUBSET must be \"all\", \"fallback\", or distinct scenario numbers of the table, ",
         "in digits without a leading zero.",
         call. = FALSE)
  }
  sort(s)
}

sim_plan <- function(study, spec, subset = NULL) {
  sc <- study$scenarios
  n_tasks <- as.integer(ceiling(spec$reps / spec$size))
  streams <- sim_streams(spec$base_seed, nrow(sc), n_tasks)
  rows <- vector("list", nrow(sc) * n_tasks)
  i <- 0L
  for (s in seq_len(nrow(sc))) {
    for (k in seq_len(n_tasks)) {
      from <- (k - 1L) * spec$size + 1L
      to <- min(k * spec$size, spec$reps)
      cost <- as.numeric(study$cost(sc[s, , drop = FALSE], to - from + 1L))
      if (length(cost) != 1L || !is.finite(cost) || cost <= 0) {
        stop("study$cost() must give a number greater than 0 (scenario ", s, ").", call. = FALSE)
      }
      if (k == 1L) cost <- cost + sim_agreement_cost(study, sc[s, , drop = FALSE])
      i <- i + 1L
      rows[[i]] <- data.frame(
        task_id = sprintf("s%04d-t%04d", s, k), kind = "replications",
        scenario = s, task = k, rep_from = from, rep_to = to,
        seed = paste(streams[[s]][[k]], collapse = " "),
        rows_per_rep = as.integer(study$rows_per_rep(sc[s, , drop = FALSE])),
        cost = format(cost, digits = 15),
        stringsAsFactors = FALSE)
    }
  }
  tasks <- do.call(rbind, rows)
  # A subset keeps the seeds of the full table.
  if (!is.null(subset)) tasks <- tasks[tasks$scenario %in% subset, , drop = FALSE]
  rownames(tasks) <- NULL
  tasks[] <- lapply(tasks, as.character)
  tasks
}

# A task row as the run uses it and as its envelope records it.
sim_task_row <- function(row) {
  list(task_id = row$task_id, kind = row$kind,
       scenario = as.integer(row$scenario), task = as.integer(row$task),
       rep_from = as.integer(row$rep_from), rep_to = as.integer(row$rep_to),
       seed = as.integer(strsplit(row$seed, " ", fixed = TRUE)[[1]]),
       rows_per_rep = as.integer(row$rows_per_rep))
}

# ---- Where the code comes from -------------------------------------------------

sim_root <- function(study) if (is.null(study$package_root)) "." else study$package_root

sim_script_path <- function() {
  set <- Sys.getenv("SOLOMONR_SIM_SCRIPT")
  if (nzchar(set)) return(set)
  file <- sub("^--file=", "", grep("^--file=", commandArgs(FALSE), value = TRUE))
  if (length(file) != 1L) stop("Run the study script with Rscript.", call. = FALSE)
  file
}

sim_contract_path <- function(study) file.path(sim_root(study), "tools", "sim", "contract.R")

# The files the script sources besides this one (study$files), and their
# SHA-256 as one text, "path=sha256" separated by spaces ("" without any).
sim_files_paths <- function(study) {
  if (is.null(study$files)) character() else file.path(sim_root(study), study$files)
}
sim_files_sha256 <- function(study) {
  if (!length(study$files)) return("")
  paths <- sim_files_paths(study)
  absent <- study$files[!file.exists(paths)]
  if (length(absent)) stop("study$files names files that do not exist: ", paste(absent, collapse = ", "), call. = FALSE)
  paste0(study$files, "=", vapply(paths, sim_sha256_text, ""), collapse = " ")
}

# git, run in the folder `root`, with GIT_DIR and GIT_WORK_TREE unset while
# it runs, so that git looks for the repository from that folder alone, as
# validation_commit() does in the validation scripts (#152); its messages
# are discarded. NULL if git is not on the PATH or fails.
sim_git <- function(args, root) {
  if (!nzchar(Sys.which("git"))) return(NULL)
  saved <- Sys.getenv(c("GIT_DIR", "GIT_WORK_TREE"), unset = NA)
  Sys.unsetenv(names(saved))
  on.exit(if (any(!is.na(saved))) do.call(Sys.setenv, as.list(saved[!is.na(saved)])))
  out <- tryCatch(suppressWarnings(system2("git", c("-C", shQuote(root), args), stdout = TRUE, stderr = FALSE)),
                  error = function(e) NULL)
  status <- attr(out, "status")
  if (is.null(out) || (!is.null(status) && status != 0L)) return(NULL)
  out
}

# The package copy's folder, normalized, where the copy is the top level of
# its git repository: git is on the PATH, agrees to read the repository,
# and `git rev-parse --show-toplevel` is the copy's folder (case is ignored
# on Windows). NA otherwise: a copy without git metadata, and a copy
# unpacked inside another repository, whose HEAD and status are not the
# copy's. This is the rule of validation_commit() in the validation scripts
# (#152, #162).
sim_git_root <- function(study) {
  root <- normalizePath(sim_root(study), winslash = "/", mustWork = FALSE)
  top <- sim_git(c("rev-parse", "--show-toplevel"), root)
  if (length(top) != 1L || !nzchar(top)) return(NA_character_)
  top <- normalizePath(top, winslash = "/", mustWork = FALSE)
  same <- if (.Platform$OS.type == "windows") tolower(top) == tolower(root) else top == root
  if (same) root else NA_character_
}

# HEAD of the package copy where git can be used for it: the copy is the
# top level of its repository (sim_git_root()), and HEAD is a commit named
# by 40 hex digits, as in a repository on GitHub. NA otherwise, and so also
# in a repository with no commit, and in one that names its objects by
# SHA-256 (64 hex digits).
sim_git_head <- function(study, root = sim_git_root(study)) {
  head <- if (is.na(root)) NULL else sim_git(c("rev-parse", "--verify", "--quiet", "HEAD"), root)
  if (length(head) == 1L && grepl("^[0-9a-f]{40}$", head)) head else NA_character_
}

# The package commit. Where git can be used for the copy (sim_git_head() is
# not NA), it is HEAD, and a commit given in SOLOMONR_SIM_PACKAGE_SHA must
# equal it. Where git cannot be used, nothing is checked: a given commit is
# returned as given, and without one the commit is "unknown". A test run
# takes either. A gate or study run stops there in both stages that read
# the commit: the plan, in sim_write_plan(), which needs sim_dirty() to be
# FALSE, as it is only where git can be used; and the run, in
# sim_verify_plan(), which needs sim_git_head(). So every commit that a gate
# or study run records or compares has been checked against HEAD. In the
# workflow, every job's checkout is the top level of its repository.
sim_package_sha <- function(study) {
  given <- Sys.getenv("SOLOMONR_SIM_PACKAGE_SHA")
  head <- sim_git_head(study)
  if (nzchar(given)) {
    if (!is.na(head) && !identical(head, given)) {
      stop("SOLOMONR_SIM_PACKAGE_SHA is ", given, " but the checkout is at ", head, ".", call. = FALSE)
    }
    return(given)
  }
  if (is.na(head)) "unknown" else head
}

# The package's name and version, from those two fields of DESCRIPTION only.
sim_package_id <- function(study) {
  d <- read.dcf(file.path(sim_root(study), "DESCRIPTION"), fields = c("Package", "Version"))
  c(name = unname(d[1, "Package"]), version = unname(d[1, "Version"]))
}

# TRUE if a tracked file differs from the commit, or if the study script,
# this file, or a file the script sources is not part of the commit
# (untracked or changed); NA where git cannot be used for the package copy
# (sim_git_head()). The paths are made absolute here, since git runs in the
# copy's folder.
sim_dirty <- function(study, paths) {
  root <- sim_git_root(study)
  if (is.na(sim_git_head(study, root))) return(NA)
  paths <- normalizePath(paths, winslash = "/", mustWork = FALSE)
  tracked <- sim_git(c("status", "--porcelain", "--untracked-files=no"), root)
  own <- sim_git(c("status", "--porcelain", "--untracked-files=all", "--", shQuote(paths)), root)
  if (is.null(tracked) || is.null(own)) NA else length(tracked) > 0L || length(own) > 0L
}

# The package as the protocols load it, without the test helpers and without
# attaching testthat, so that a machine with testthat and one without load
# the same code. Returns the version of the loaded package.
sim_load_package <- function(study) {
  suppressMessages(pkgload::load_all(sim_root(study), helpers = FALSE, attach_testthat = FALSE,
                                     quiet = TRUE))
  as.character(utils::packageVersion(sim_package_id(study)[["name"]]))
}

# ---- Stage: plan ---------------------------------------------------------------

sim_write_plan <- function(study, spec, plan_dir, subset = NULL) {
  tasks <- sim_plan(study, spec, subset)
  sc <- study$scenarios
  if (!is.null(subset)) sc <- sc[sc$scenario %in% subset, , drop = FALSE]
  package_sha <- sim_package_sha(study)
  dirty <- sim_dirty(study, c(sim_script_path(), sim_contract_path(study), sim_files_paths(study)))
  # A gate and a study run use a commit as it is; only tests may run from a
  # working tree with changes. dirty is FALSE only where git can be used for
  # the package copy (sim_git_head()), and there sim_package_sha() has
  # checked a given commit against HEAD; elsewhere (no git, a copy that is
  # not the top level of its repository, a repository with no commit or
  # with SHA-256 names) a gate or study plan stops here.
  if (spec$purpose %in% c("study", "gate") && !identical(dirty, FALSE)) {
    stop("A ", spec$purpose, " run needs a clean checkout of the pinned commit at the top level of its ",
         "git repository, with a commit named by 40 hex digits.", call. = FALSE)
  }
  id <- sim_package_id(study)
  info <- c(
    contract = sim_contract_version, study = study$key, issue = study$issue,
    protocol = as.character(isTRUE(study$protocol)),
    purpose = spec$purpose, design = spec$design, base_seed = spec$base_seed,
    rng_kind = "L'Ecuyer-CMRG", normal_kind = "Inversion", sample_kind = "Rejection",
    r_version = as.character(getRversion()), reps = spec$reps, task_size = spec$size,
    n_scenarios = nrow(sc), n_tasks = nrow(tasks),
    subset = if (is.null(subset)) "" else paste(subset, collapse = " "),
    script_sha256 = sim_sha256_text(sim_script_path()),
    contract_sha256 = sim_sha256_text(sim_contract_path(study)),
    files_sha256 = sim_files_sha256(study),
    allowance = sim_allowance(study),
    package = id[["name"]], package_version = id[["version"]],
    package_sha = package_sha, package_dirty = as.character(dirty),
    created_utc = sim_utc())
  dir.create(plan_dir, showWarnings = FALSE, recursive = TRUE)
  sim_write_csv(tasks, file.path(plan_dir, "tasks.csv"))
  sim_write_csv(sc, file.path(plan_dir, "scenarios.csv"))
  sim_write_kv(info, file.path(plan_dir, "plan-info.csv"))
  message("Plan: ", nrow(tasks), " tasks, ", nrow(sc), " scenarios, R = ", spec$reps,
          ", purpose ", spec$purpose, ", design ", spec$design, ".")
  invisible(list(tasks = tasks, info = info))
}

sim_read_plan <- function(plan_dir) {
  list(tasks = sim_read_csv(file.path(plan_dir, "tasks.csv")),
       info = sim_read_kv(file.path(plan_dir, "plan-info.csv")))
}

# The scenarios of a plan's item subset (numbers separated by spaces, as
# sim_write_plan() writes them), or NULL for every scenario.
sim_recorded_subset <- function(info) {
  value <- info[["subset"]]
  if (!nzchar(value)) return(NULL)
  s <- vapply(strsplit(value, " ", fixed = TRUE)[[1]], sim_whole, 0L, lowest = 1L, USE.NAMES = FALSE)
  if (!length(s) || anyNA(s)) {
    stop("The plan's subset must be scenario numbers from 1 to ", .Machine$integer.max,
         ", in digits without a leading zero, separated by spaces.",
         call. = FALSE)
  }
  s
}

# The plan must be the one that this script, the files it sources, this
# contract, and this commit make; otherwise the tasks would run with seeds,
# or code, that the plan does not record.
sim_verify_plan <- function(study, plan) {
  info <- plan$info
  if (!identical(info[["contract"]], sim_contract_version)) {
    stop("The plan was made by contract ", info[["contract"]], ", this is contract ",
         sim_contract_version, ". Make the plan again from the same commit.", call. = FALSE)
  }
  # A test run of design run may have its own task size, which the plan
  # records; any other plan has the study's.
  own_size <- identical(info[["purpose"]], "test") && identical(info[["design"]], "run")
  spec <- sim_plan_spec(study, info[["purpose"]], info[["design"]], info[["reps"]],
                        task_size = if (own_size) info[["task_size"]] else "")
  # A gate or study plan's commit was checked against HEAD when the plan was
  # made (sim_write_plan()). Here it is checked again, which needs git for
  # the package copy too: elsewhere sim_package_sha() would return a given
  # commit unchecked, and the plan's commit would pass as this checkout's.
  if (spec$purpose %in% c("study", "gate") && is.na(sim_git_head(study))) {
    stop("A ", spec$purpose, " run needs a checkout of the pinned commit at the top level of its git ",
         "repository, with a commit named by 40 hex digits.", call. = FALSE)
  }
  fresh <- sim_plan(study, spec, sim_recorded_subset(info))
  checks <- c(
    study = identical(info[["study"]], study$key),
    tasks = identical(fresh[setdiff(names(fresh), "cost")], plan$tasks[setdiff(names(fresh), "cost")]),
    script = identical(info[["script_sha256"]], sim_sha256_text(sim_script_path())),
    contract_file = identical(info[["contract_sha256"]], sim_sha256_text(sim_contract_path(study))),
    sourced_files = identical(info[["files_sha256"]], sim_files_sha256(study)),
    package = identical(info[["package_sha"]], sim_package_sha(study)),
    package_version = identical(info[["package_version"]], sim_package_id(study)[["version"]]))
  if (!all(checks)) {
    stop("The plan does not match this checkout (", paste(names(checks)[!checks], collapse = ", "),
         "). Make the plan again from the same commit.", call. = FALSE)
  }
  invisible(spec)
}

# ---- Stage: preflight ----------------------------------------------------------

sim_preflight <- function(study, plan_dir) {
  if (!is.function(study$preflight)) {
    message("Preflight: the study defines no checks.")
    return(invisible(NULL))
  }
  sim_load_package(study)
  checks <- study$preflight()
  sim_write_csv(checks, file.path(plan_dir, "preflight.csv"))
  if (!all(as.logical(checks$passed))) {
    stop("Preflight failed: ", paste(checks$check[!as.logical(checks$passed)], collapse = "; "),
         call. = FALSE)
  }
  message("Preflight: ", nrow(checks), " checks passed.")
  invisible(checks)
}

# ---- Stage: run ----------------------------------------------------------------

sim_times_frame <- function(n = 0L) {
  data.frame(task_id = character(n), reps = integer(n), started = character(n),
             finished = character(n), job_started = character(n), elapsed = numeric(n),
             cpu = numeric(n), replication_seconds = numeric(n), agreement_seconds = numeric(n),
             pid = integer(n), skipped = logical(n), stringsAsFactors = FALSE)
}

# Records a fault: the task, the replication, and the message, in
# failed-tasks/ of the output folder, which also tells the job's other
# workers to skip their remaining tasks.
sim_record_fault <- function(job, rep, message) {
  dir.create(job$fail_dir, showWarnings = FALSE, recursive = TRUE)
  sim_write_csv(data.frame(task_id = job$row$task_id, scenario = job$row$scenario,
                           task = job$row$task, rep = rep, message = message,
                           time_utc = sim_utc(), stringsAsFactors = FALSE),
                file.path(job$fail_dir, paste0(job$row$task_id, ".csv")))
}

# One task, in the process that runs it (a worker, or the stage's process).
sim_run_task <- function(study, job) {
  row <- job$row
  if (dir.exists(job$fail_dir) && length(list.files(job$fail_dir))) {
    out <- sim_times_frame(1L)
    out$task_id <- row$task_id
    out$skipped <- TRUE
    return(out)
  }
  s <- study$scenarios[row$scenario, , drop = FALSE]
  started <- Sys.time()
  clock <- proc.time()
  sim_clock$agreement <- 0
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  assign(".Random.seed", row$seed, envir = globalenv())
  reps <- seq.int(row$rep_from, row$rep_to)
  results <- vector("list", length(reps))
  agreement <- list()
  failures <- list()
  for (i in seq_along(reps)) {
    r <- reps[[i]]
    warned <- list()
    out <- tryCatch(
      withCallingHandlers(
        study$replicate(s, r),
        warning = function(w) {
          key <- paste(class(w)[1L], substr(conditionMessage(w), 1L, 200L), sep = "\r")
          warned[[key]] <<- if (is.null(warned[[key]])) 1L else warned[[key]] + 1L
          invokeRestart("muffleWarning")
        }),
      error = function(e) {
        msg <- conditionMessage(e)
        sim_record_fault(job, r, msg)
        stop("Task ", row$task_id, ", replication ", r, ": ", msg, call. = FALSE)
      })
    x <- out$results
    if (!is.data.frame(x) || nrow(x) != row$rows_per_rep) {
      msg <- paste0("the study returned ", if (is.data.frame(x)) nrow(x) else "no", " rows instead of ",
                    row$rows_per_rep, ".")
      sim_record_fault(job, r, msg)
      stop("Task ", row$task_id, ", replication ", r, ": ", msg, call. = FALSE)
    }
    results[[i]] <- data.frame(rep = r, x, stringsAsFactors = FALSE, check.names = FALSE)
    if (is.data.frame(out$agreement) && nrow(out$agreement)) {
      agreement[[length(agreement) + 1L]] <-
        data.frame(rep = r, out$agreement, stringsAsFactors = FALSE, check.names = FALSE)
    }
    if (length(warned)) {
      parts <- strsplit(names(warned), "\r", fixed = TRUE)
      failures[[length(failures) + 1L]] <- data.frame(
        rep = r, type = "warning", class = vapply(parts, `[`, "", 1L),
        message = vapply(parts, function(p) if (length(p) > 1L) p[[2L]] else "", ""),
        count = unlist(warned, use.names = FALSE), stringsAsFactors = FALSE)
    }
  }
  bind <- function(x) if (length(x)) { y <- do.call(rbind, x); rownames(y) <- NULL; y } else NULL
  elapsed <- proc.time() - clock
  finished <- Sys.time()
  seconds <- unname(elapsed[["elapsed"]])
  agree <- min(sim_clock$agreement, seconds)
  task <- list(
    envelope = c(job$base, list(task = row)),
    results = bind(results), agreement = bind(agreement), failures = bind(failures),
    timing = list(started = sim_utc(started), finished = sim_utc(finished),
                  job_started = job$job_started, elapsed = seconds,
                  cpu = unname(elapsed[["user.self"]] + elapsed[["sys.self"]]),
                  replication_seconds = seconds - agree, agreement_seconds = agree,
                  pid = Sys.getpid()))
  file <- file.path(job$out, paste0(row$task_id, ".rds"))
  tmp <- paste0(file, ".tmp")
  saveRDS(task, tmp, compress = "xz")
  if (!file.rename(tmp, file)) stop("Could not write ", file, call. = FALSE)
  out <- sim_times_frame(1L)
  out$task_id <- row$task_id
  out$reps <- length(reps)
  out$started <- task$timing$started
  out$finished <- task$timing$finished
  out$job_started <- job$job_started
  out$elapsed <- seconds
  out$cpu <- task$timing$cpu
  out$replication_seconds <- seconds - agree
  out$agreement_seconds <- agree
  out$pid <- Sys.getpid()
  out
}

# Called on a worker through parLapplyLB(); `study` is the worker's own copy,
# made when the worker sourced the script.
sim_task_entry <- function(job) sim_run_task(get("study", envir = globalenv()), job)

sim_session_info <- function() utils::capture.output(print(utils::sessionInfo()))

sim_worker_init <- function(root, script) {
  setwd(root)
  Sys.setenv(SOLOMONR_SIM_ROLE = "worker", SOLOMONR_SIM_SCRIPT = script)
  source(script)
  as.character(utils::packageVersion(sim_package_id(get("study", envir = globalenv()))[["name"]]))
}

sim_run <- function(study, plan_dir, ids, out_dir, workers) {
  plan <- sim_read_plan(plan_dir)
  spec <- sim_verify_plan(study, plan)
  tasks <- plan$tasks[match(ids, plan$tasks$task_id), , drop = FALSE]
  if (anyNA(tasks$task_id)) stop("Task ids not in the plan: ", paste(ids[is.na(match(ids, plan$tasks$task_id))], collapse = ", "), call. = FALSE)
  if (anyDuplicated(ids)) stop("A task id is listed twice.", call. = FALSE)
  # The order cannot change a result: largest first in a run, random in a
  # gate, as the protocols say. The gate's order uses Mersenne-Twister with
  # seed (gate base seed + 1) in this process only, and leaves the tasks'
  # substreams alone.
  if (spec$design == "gate") {
    RNGkind("Mersenne-Twister", "Inversion", "Rejection")
    set.seed(spec$base_seed + 1L)
    tasks <- tasks[sample.int(nrow(tasks)), , drop = FALSE]
  } else {
    tasks <- tasks[order(-as.numeric(tasks$cost), tasks$task_id), , drop = FALSE]
  }
  base <- list(contract = sim_contract_version, study = study$key,
               purpose = spec$purpose, design = spec$design,
               package_sha = plan$info[["package_sha"]],
               script_sha256 = plan$info[["script_sha256"]],
               contract_sha256 = plan$info[["contract_sha256"]],
               files_sha256 = plan$info[["files_sha256"]])
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  out_dir <- normalizePath(out_dir, winslash = "/")
  task_dir <- file.path(out_dir, "tasks")
  dir.create(task_dir, showWarnings = FALSE, recursive = TRUE)
  fail_dir <- file.path(out_dir, "failed-tasks")
  if (dir.exists(fail_dir)) unlink(fail_dir, recursive = TRUE)
  want <- plan$info[["package_version"]]
  if (!nrow(tasks)) {
    sim_write_csv(sim_times_frame(0L), file.path(out_dir, "run-times.csv"))
    writeLines("No tasks.", file.path(out_dir, "session-info.txt"), useBytes = TRUE)
    message("Run: no tasks.")
    return(invisible(sim_times_frame(0L)))
  }
  message("Run: ", nrow(tasks), " tasks on ", if (workers > 0L) paste(workers, "workers") else "this process", ".")
  if (workers > 0L) {
    cl <- parallel::makePSOCKcluster(workers)
    on.exit(parallel::stopCluster(cl), add = TRUE)
    root <- normalizePath(sim_root(study), winslash = "/")
    script <- normalizePath(sim_script_path(), winslash = "/")
    loaded <- unlist(parallel::clusterCall(cl, sim_worker_init, root, script))
    session <- parallel::clusterCall(cl[1L], sim_session_info)[[1L]]
  } else {
    loaded <- sim_load_package(study)
    session <- sim_session_info()
  }
  if (!all(loaded == want)) {
    stop("The loaded package is version ", paste(unique(loaded), collapse = ", "), "; the plan has ",
         want, ".", call. = FALSE)
  }
  job_started <- sim_utc()
  jobs <- lapply(seq_len(nrow(tasks)), function(i) {
    list(row = sim_task_row(tasks[i, , drop = FALSE]), base = base, out = task_dir,
         fail_dir = fail_dir, job_started = job_started)
  })
  times <- tryCatch(
    if (workers > 0L) {
      parallel::parLapplyLB(cl, jobs, sim_task_entry, chunk.size = 1L)
    } else {
      lapply(jobs, function(job) sim_run_task(study, job))
    },
    error = function(e) {
      failed <- list.files(fail_dir, pattern = "[.]csv$", full.names = TRUE)
      what <- if (length(failed)) {
        f <- do.call(rbind, lapply(failed, sim_read_csv))
        paste0(f$task_id, " (replication ", f$rep, "): ", f$message, collapse = "; ")
      } else conditionMessage(e)
      writeLines(session, file.path(out_dir, "session-info.txt"), useBytes = TRUE)
      stop("Run stopped by a fault in ", what, ". The other tasks of this job were skipped; ",
           "see failed-tasks/. Run the job again once (on the runners, on a new machine). A fault ",
           "that recurs is a code fault, which needs a new commit, a new plan, and an amendment; a ",
           "fault that does not recur is reported, and the rerun's output takes the place of this ",
           "job's (tools/sim/README.md).", call. = FALSE)
    })
  times <- do.call(rbind, times)
  times <- times[order(times$task_id), , drop = FALSE]
  rownames(times) <- NULL
  sim_write_csv(times, file.path(out_dir, "run-times.csv"))
  writeLines(session, file.path(out_dir, "session-info.txt"), useBytes = TRUE)
  sim_write_kv(c(contract = sim_contract_version, tasks = nrow(times), workers = workers,
                 job_started = job_started, job_finished = sim_utc(),
                 package_version_loaded = paste(unique(loaded), collapse = " "),
                 loaded_with = "pkgload::load_all(helpers = FALSE, attach_testthat = FALSE)"),
               file.path(out_dir, "run-info.csv"))
  message("Run: done, ", round(sum(times$elapsed), 1), " worker seconds (",
          round(sum(times$agreement_seconds), 1), " in agreement checks).")
  invisible(times)
}

# ---- Stage: summarize ----------------------------------------------------------

# Gathers one part (results, agreement, or failures) of every task and binds
# it column by column, with the scenario in front. The tasks are numbered in
# the order of their ids, which is the order of scenario and replication
# (task k of a scenario holds the replications after those of task k - 1),
# with the rows of a replication in the order the study wrote them; the
# bound part is checked for that order, and sorted only if it is not in it.
#   add(k, id, x)   takes the part of task number k, or NULL, as its file is
#                   read;
#   bind(scenario)  gives the bound part (NULL without a row), from the
#                   scenario of each task, and lets go of what it held.
#
# Memory. The results of a run can take 6 GB (#142), so they are held once:
# `rows`, the number of rows of each task, which the plan gives for the
# results, sets the length of every column, and each task's values go into
# their place as its file is read. The most in use is then the bound
# results and the rows of one task. Two things are held as the tasks'
# pieces instead, and bound by c(), one column at a time, each column's
# pieces let go before the next is bound (the part and one more of its
# columns): the agreement checks and the failures, whose rows the plan does
# not give, and a column of the results that is a list or has attributes (a
# factor, a date). A caller that kept the tasks' data frames would hold the
# part twice.
sim_part <- function(part, n_tasks, rows = NULL) {
  end <- cumsum(as.numeric(rows))
  size <- integer(n_tasks)
  cols <- NULL
  classes <- NULL
  placed <- NULL
  columns <- NULL
  add <- function(k, id, x) {
    n <- if (is.data.frame(x)) nrow(x) else 0L
    if (!is.null(rows) && n != rows[[k]]) {
      stop("Task ", id, " has ", n, " rows of ", part, ", not the plan's ", rows[[k]], ".", call. = FALSE)
    }
    if (!n) return(invisible())
    if (is.null(cols)) {
      if ("scenario" %in% names(x)) stop("The study's ", part, " may not have a column `scenario`.", call. = FALSE)
      cols <<- names(x)
      classes <<- lapply(x, class)
      placed <<- vapply(x, function(v) !is.null(rows) && is.atomic(v) && is.null(attributes(v)), TRUE)
      columns <<- lapply(seq_along(cols), function(j) {
        if (placed[[j]]) vector(typeof(x[[j]]), end[[n_tasks]]) else vector("list", n_tasks)
      })
    } else if (!identical(names(x), cols) || !identical(lapply(x, class), classes)) {
      stop("The tasks' ", part, " differ in their columns or column classes.", call. = FALSE)
    }
    size[[k]] <<- n
    for (j in seq_along(cols)) {
      if (placed[[j]]) columns[[j]][seq.int(end[[k]] - n + 1, end[[k]])] <<- x[[j]] else columns[[j]][[k]] <<- x[[j]]
    }
    invisible()
  }
  bind <- function(scenario) {
    if (is.null(cols)) return(NULL)
    out <- vector("list", length(cols) + 1L)
    names(out) <- c("scenario", cols)
    out[[1L]] <- rep.int(as.integer(scenario), size)
    for (j in seq_along(cols)) {
      out[[j + 1L]] <- if (placed[[j]]) columns[[j]] else do.call(c, columns[[j]][size > 0L])
      columns[j] <<- list(NULL)
    }
    attr(out, "row.names") <- .set_row_names(sum(size))
    class(out) <- "data.frame"
    if (!sim_in_order(out$scenario, out$rep)) {
      out <- out[order(out$scenario, out$rep, seq_len(nrow(out))), , drop = FALSE]
      rownames(out) <- NULL
    }
    out
  }
  list(add = add, bind = bind)
}

# TRUE if rows are in the order of scenario and replication, with no missing
# number (and TRUE without a column of replications). They are read in
# blocks, each with the first row of the next, so that the check makes no
# copy of a whole column.
sim_in_order <- function(scenario, reps, block = 1e5) {
  n <- length(reps)
  for (from in seq.int(1, by = block, length.out = ceiling(n / block))) {
    i <- seq.int(from, min(from + block, n))
    s <- scenario[i]
    r <- as.numeric(reps[i])
    if (anyNA(s) || anyNA(r)) return(FALSE)
    step <- diff(s)
    if (any(step < 0L | (step == 0L & diff(r) < 0))) return(FALSE)
  }
  TRUE
}

sim_summarize <- function(study, plan_dir, files, out_dir) {
  plan <- sim_read_plan(plan_dir)
  info <- plan$info
  if (!identical(info[["contract"]], sim_contract_version)) {
    stop("The plan was made by contract ", info[["contract"]], ".", call. = FALSE)
  }
  n <- length(files)
  # The plan's tasks in the order of their ids, and the rows of each one's
  # results: the replications times the rows of each.
  tasks <- plan$tasks[order(plan$tasks$task_id), , drop = FALSE]
  rows <- (as.integer(tasks$rep_to) - as.integer(tasks$rep_from) + 1L) * as.integer(tasks$rows_per_rep)
  parts <- list(results = sim_part("results", nrow(tasks), rows), agreement = sim_part("agreement", nrow(tasks)),
                failures = sim_part("failures", nrow(tasks)))
  read <- logical(nrow(tasks))
  ids <- character(n)
  scen <- integer(n)
  times <- sim_times_frame(n)
  times$skipped <- NULL
  times$pid <- NULL
  times$scenario <- integer(n)
  # Each file is read once; its parts are gathered, and its timing is kept.
  for (i in seq_len(n)) {
    t <- readRDS(files[[i]])
    e <- t$envelope
    if (!identical(e$purpose, info[["purpose"]]) || !identical(e$study, study$key)) {
      stop("A task file belongs to another study or purpose.", call. = FALSE)
    }
    k <- match(e$task$task_id, tasks$task_id)
    if (is.na(k) || read[[k]]) stop("The task files are not the plan's tasks, each once.", call. = FALSE)
    read[[k]] <- TRUE
    ids[[i]] <- e$task$task_id
    scen[[i]] <- e$task$scenario
    for (p in names(parts)) parts[[p]]$add(k, ids[[i]], t[[p]])
    tm <- t$timing
    times$task_id[i] <- ids[[i]]
    times$scenario[i] <- scen[[i]]
    times$reps[i] <- e$task$rep_to - e$task$rep_from + 1L
    times$started[i] <- tm$started
    times$finished[i] <- tm$finished
    times$job_started[i] <- tm$job_started
    times$elapsed[i] <- tm$elapsed
    times$cpu[i] <- tm$cpu
    times$replication_seconds[i] <- tm$replication_seconds
    times$agreement_seconds[i] <- tm$agreement_seconds
    t <- NULL
  }
  if (!all(read)) stop("The task files are not the plan's tasks, each once.", call. = FALSE)
  o <- order(ids)
  times <- times[o, c("task_id", "scenario", "reps", "started", "finished", "job_started", "elapsed",
                      "cpu", "replication_seconds", "agreement_seconds"), drop = FALSE]
  rownames(times) <- NULL
  times$cost <- as.numeric(plan$tasks$cost[match(times$task_id, plan$tasks$task_id)])
  sc <- study$scenarios
  subset <- sim_recorded_subset(info)
  if (!is.null(subset)) sc <- sc[sc$scenario %in% subset, , drop = FALSE]
  results <- parts$results$bind(scen[o])
  agreement <- parts$agreement$bind(scen[o])
  failures <- parts$failures$bind(scen[o])
  parts <- NULL
  invisible(gc(verbose = FALSE))
  dir.create(out_dir, showWarnings = FALSE, recursive = TRUE)
  # The preflight's checks (a protocol's agreement checks that run before any
  # task) go to a summarize() that takes them, so that they can be reported
  # beside the others in agreement.csv.
  pre_file <- file.path(plan_dir, "preflight.csv")
  if ("preflight" %in% names(formals(study$summarize))) {
    summary <- study$summarize(results = results, agreement = agreement, failures = failures,
                               scenarios = sc, info = info,
                               preflight = if (file.exists(pre_file)) sim_read_csv(pre_file) else NULL)
  } else {
    summary <- study$summarize(results = results, agreement = agreement, failures = failures,
                               scenarios = sc, info = info)
  }
  if (!is.list(summary) || is.null(names(summary)) || any(!nzchar(names(summary))) ||
      anyDuplicated(names(summary))) {
    stop("study$summarize() must return a list of data frames with distinct names.", call. = FALSE)
  }
  bad <- names(summary)[!grepl("^(timing/)?[a-z0-9][a-z0-9_-]*$", names(summary)) |
                          names(summary) %in% sim_reserved_names]
  if (length(bad)) stop("Summary names not allowed: ", paste(bad, collapse = ", "), ".", call. = FALSE)
  if (isTRUE(study$protocol) && !identical(info[["purpose"]], "study")) {
    other <- names(summary)[!names(summary) %in% sim_test_summary_names & !grepl("^timing/", names(summary))]
    if (length(other)) {
      stop("A protocol's ", info[["purpose"]], " run may return only ",
           paste(sim_test_summary_names, collapse = ", "), ", and timing/ elements, not ",
           paste(other, collapse = ", "), ".", call. = FALSE)
    }
  }
  for (name in names(summary)) sim_write_csv(summary[[name]], file.path(out_dir, paste0(name, ".csv")))
  saveRDS(summary, file.path(out_dir, "summary.rds"))
  sim_write_csv(times, file.path(out_dir, "timing", "task-times.csv"))
  if (identical(info[["design"]], "gate")) {
    g <- study$gate
    gate <- if (is.function(g$project)) g$project(times = times, scenarios = sc, info = info)
            else sim_gate_default(study, times, sc, info)
    if (!is.list(gate) || is.null(names(gate)) || !"gate-projection" %in% names(gate)) {
      stop("The gate's projection must return a list with gate-projection.", call. = FALSE)
    }
    # Written as timing/<name>.csv: the summary's name rule, no file the
    # harness writes other than the gate's own, and none the summary wrote.
    gn <- names(gate)
    bad <- gn[!grepl("^[a-z0-9][a-z0-9_-]*$", gn) | duplicated(gn) |
                (paste0("timing/", gn) %in% sim_reserved_names & !gn %in% sim_gate_names) |
                paste0("timing/", gn) %in% names(summary)]
    if (length(bad)) stop("Gate projection names not allowed: ", paste(unique(bad), collapse = ", "), ".", call. = FALSE)
    for (name in gn) sim_write_csv(gate[[name]], file.path(out_dir, "timing", paste0(name, ".csv")))
  }
  message("Summarize: ", n, " tasks, ", if (is.null(results)) 0L else nrow(results),
          " rows; wrote ", paste0(names(summary), ".csv", collapse = ", "), ".")
  invisible(summary)
}

# ---- The timing gate -----------------------------------------------------------

# The gate's projection, as #116 posted it and amendment 2 restates it for
# the runners, with the study's constants:
#   - tasks that start at least `warmup_minutes` after the first task of
#     their job started (the earliest start among the tasks with the same
#     job start) are used; a group with no such task uses all of its tasks,
#     and says so;
#   - replication seconds are averaged per replication within each group of
#     scenarios that `group(scenarios)` defines (default: each scenario);
#   - the projection for R sums R times each scenario's group average over
#     the scenarios, adds the agreement checks' seconds once, and divides by
#     `divisor`; R is the largest value of `ladder` whose projection times
#     `allowance` is at most `cap_hours`;
#   - if none is, and `fallback(scenarios)` gives the scenarios to keep, the
#     same is done for those (labelled `fallback_label`); if that fails too,
#     the decision is "stop";
#   - gate-summary.csv also gives seconds_per_cost, the price of a unit of
#     cost with which a run's jobs are sized: replication seconds over the
#     replications' cost when the study gives agreement_cost(), worker
#     seconds over cost otherwise (tasks after the warm-up), and
#     agreement_seconds_per_cost.
# Every row is labelled with the purpose, so a test gate is never taken for
# a gate. A study whose rule differs gives `gate$project`, a function(times,
# scenarios, info) returning the same files (it may call this one); the names
# it returns follow the summary's rule and may not be those of a file the
# harness or the summary writes, except gate-times, gate-projection, and
# gate-summary.
sim_gate_default <- function(study, times, scenarios, info) {
  g <- study$gate
  warm <- if (is.null(g$warmup_minutes)) 0 else as.numeric(g$warmup_minutes)
  allowance <- sim_allowance(study)
  grp <- if (is.function(g$group)) as.character(g$group(scenarios)) else as.character(scenarios$scenario)
  if (length(grp) != nrow(scenarios) || anyNA(grp)) stop("gate$group() must label every scenario.", call. = FALSE)
  times$group <- grp[match(times$scenario, scenarios$scenario)]
  started <- as.numeric(sim_parse_utc(times$started))
  times$offset_seconds <- started - stats::ave(started, times$job_started, FUN = min)
  times$after_warmup <- times$offset_seconds >= warm * 60
  groups <- unique(grp)
  per <- do.call(rbind, lapply(groups, function(k) {
    x <- times[times$group == k, , drop = FALSE]
    use <- x[x$after_warmup, , drop = FALSE]
    applied <- nrow(use) > 0L
    if (!applied) use <- x
    data.frame(purpose = info[["purpose"]], group = k, scenarios = sum(grp == k), tasks = nrow(x),
               tasks_used = nrow(use), warmup_applied = applied, reps_used = sum(use$reps),
               replication_seconds_used = sum(use$replication_seconds),
               seconds_per_rep = sum(use$replication_seconds) / sum(use$reps),
               stringsAsFactors = FALSE)
  }))
  project <- function(keep, set) {
    spr <- per$seconds_per_rep[match(grp[keep], per$group)]
    agree <- sum(times$agreement_seconds[times$scenario %in% scenarios$scenario[keep]])
    hours <- vapply(g$ladder, function(R) (R * sum(spr) + agree) / g$divisor / 3600, 0)
    data.frame(purpose = info[["purpose"]], set = set, scenarios = sum(keep), R = g$ladder,
               replication_hours = hours - agree / g$divisor / 3600,
               agreement_hours = agree / g$divisor / 3600, projection_hours = hours,
               with_allowance = hours * allowance, cap_hours = g$cap_hours,
               within_cap = hours * allowance <= g$cap_hours, chosen = FALSE, stringsAsFactors = FALSE)
  }
  pick <- function(p) { if (any(p$within_cap)) p$chosen <- p$R == max(p$R[p$within_cap]); p }
  proj <- pick(project(rep(TRUE, nrow(scenarios)), "all"))
  decision <- if (any(proj$chosen)) "R chosen" else "none within the cap"
  if (!any(proj$chosen) && is.function(g$fallback)) {
    keep <- as.logical(g$fallback(scenarios))
    label <- if (is.null(g$fallback_label)) "fallback" else g$fallback_label
    more <- pick(project(keep, label))
    proj <- rbind(proj, more)
    decision <- if (any(more$chosen)) paste("R chosen after the fallback:", label) else "stop"
  } else if (!any(proj$chosen)) {
    decision <- "stop"
  }
  used <- times$after_warmup
  if (!any(used)) used <- rep(TRUE, nrow(times))
  # Seconds per unit of cost, which size a run's jobs (assign-chunks.R, with
  # the allowance). When the study prices its agreement checks apart
  # (study$agreement_cost(), part of the cost of each scenario's task 1),
  # they come from replication seconds over the replications' cost alone,
  # so that the gate's agreement checks, run in tasks of the gate's size, do
  # not inflate the price of a replication; agreement_seconds_per_cost (all
  # tasks) shows how well the agreement checks were priced. Otherwise they
  # are worker seconds over cost.
  if (is.function(study$agreement_cost)) {
    task_no <- as.integer(sub("^.*-t", "", times$task_id))
    rows <- match(times$scenario, scenarios$scenario)
    agree_cost <- vapply(seq_len(nrow(times)), function(i) {
      if (task_no[i] == 1L) sim_agreement_cost(study, scenarios[rows[i], , drop = FALSE]) else 0
    }, 0)
    spc <- sum(times$replication_seconds[used]) / sum((times$cost - agree_cost)[used])
    agree_spc <- if (sum(agree_cost) > 0) sum(times$agreement_seconds) / sum(agree_cost) else NA_real_
  } else {
    spc <- sum(times$elapsed[used]) / sum(times$cost[used])
    agree_spc <- NA_real_
  }
  # Fixed notation: the workflow's cost_seconds input takes the value as written.
  fixed <- function(x) if (is.na(x)) NA else format(x, scientific = FALSE, digits = 10)
  summary <- c(purpose = info[["purpose"]], tasks = nrow(times), warmup_minutes = warm,
               tasks_after_warmup = sum(times$after_warmup),
               agreement_seconds = format(sum(times$agreement_seconds), scientific = FALSE, digits = 10),
               divisor = g$divisor, allowance = allowance, cap_hours = g$cap_hours,
               decision = decision,
               chosen_R = if (any(proj$chosen)) proj$R[proj$chosen] else NA,
               chosen_set = if (any(proj$chosen)) proj$set[proj$chosen] else NA,
               seconds_per_cost = fixed(spc), agreement_seconds_per_cost = fixed(agree_spc))
  list(`gate-times` = per, `gate-projection` = proj,
       `gate-summary` = data.frame(item = names(summary), value = unname(as.character(summary)),
                                   stringsAsFactors = FALSE))
}

# ---- Smoke mode and dispatch ---------------------------------------------------

sim_smoke <- function(study, dir) {
  root <- file.path(dir, paste0("sim-", study$key))
  spec <- sim_plan_spec(study, "test", "run", sim_setting("SOLOMONR_SMOKE_REPS", "2"))
  plan_dir <- file.path(root, "plan")
  plan <- sim_write_plan(study, spec, plan_dir, subset = study$smoke_scenarios)
  sim_preflight(study, plan_dir)
  sim_run(study, plan_dir, plan$tasks$task_id, file.path(root, "run"), 0L)
  files <- list.files(file.path(root, "run", "tasks"), pattern = "[.]rds$", full.names = TRUE)
  sim_summarize(study, plan_dir, files, file.path(root, "results"))
}

sim_main <- function(study) {
  sim_check_study(study)
  if (sim_is_worker()) return(invisible(sim_load_package(study)))
  smoke_dir <- Sys.getenv("SOLOMONR_SMOKE_DIR")
  if (nzchar(smoke_dir)) return(invisible(sim_smoke(study, smoke_dir)))
  stage <- Sys.getenv("SOLOMONR_SIM_STAGE")
  plan_dir <- function() normalizePath(sim_need("SOLOMONR_SIM_PLAN"), winslash = "/", mustWork = FALSE)
  switch(stage,
    plan = {
      spec <- sim_plan_spec(study, sim_setting("SOLOMONR_SIM_PURPOSE", "test"),
                            sim_setting("SOLOMONR_SIM_DESIGN", "run"),
                            sim_setting("SOLOMONR_SIM_REPS", "2"),
                            task_size = sim_setting("SOLOMONR_SIM_TASK_SIZE", ""))
      subset <- sim_plan_subset(study, spec, sim_setting("SOLOMONR_SIM_SUBSET", ""))
      sim_write_plan(study, spec, plan_dir(), subset)
    },
    preflight = sim_preflight(study, plan_dir()),
    run = {
      ids <- readLines(sim_need("SOLOMONR_SIM_TASKS"), warn = FALSE)
      ids <- ids[nzchar(ids)]
      workers <- sim_whole(sim_setting("SOLOMONR_SIM_WORKERS", "0"), 0L)
      if (is.na(workers)) {
        stop("SOLOMONR_SIM_WORKERS must be a whole number from 0 to ", .Machine$integer.max,
             ", in digits without a leading zero.", call. = FALSE)
      }
      sim_run(study, plan_dir(), ids, sim_need("SOLOMONR_SIM_OUT"), workers)
    },
    summarize = {
      files <- readLines(sim_need("SOLOMONR_SIM_IN"), warn = FALSE)
      sim_summarize(study, plan_dir(), files[nzchar(files)], sim_need("SOLOMONR_SIM_OUT"))
    },
    stop("Set SOLOMONR_SIM_STAGE to plan, preflight, run, or summarize. To run a whole study on ",
         "one machine, use tools/sim/run-local.R (see tools/sim/README.md).", call. = FALSE))
  invisible(TRUE)
}
