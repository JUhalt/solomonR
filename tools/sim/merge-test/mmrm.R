# The pattern of the confirmatory study of fit_solomon_mmrm() (issue #57)
# for tools/sim/merge-test.R: the rows a study run stores, in their columns
# and classes, with made-up values. merge-test.R evaluates it after
# vignettes/articles/mmrm-validation/confirmatory/mmrm-confirmatory-simulation.R,
# whose objects it uses, so that the rows are built from what builds them in
# a run: the script's layouts (`layouts` for the results and
# `agreement_layouts` for the agreement checks), its status and structure
# codes, its true values, and the replications it runs. It draws no random
# number and runs no fit.
#
# Results. Every row that a run fills has the status "ok" (1); the rows of
# S2, S3, and M9 above replication 2,000 have the status "not_run" and no
# value, as in a run. An effect row's estimate is its true value plus a
# made-up number of at most 0.1 either way, its standard error lies between
# 0.05 and 0.1, and it has 50 degrees of freedom (the 22 rows of a method
# share a replication, and nothing else ties them). The data rows hold
# numbers of their own kind: the unstructured matrix for every fit, and the
# structure that comes first of the fallbacks for M9; one of the four
# optimizers; 0 or 1 warnings of each class; between half and all of a
# group's posttests observed; and a random-number generator that no fit
# moved. The numbers are no draws of the study's distributions, and the
# measures that the summary computes from them say nothing about any method.
#
# Agreement. Every comparison that agreement checks 1 to 4 make when every
# fit used the unstructured matrix, on the replications the protocol names,
# each with two equal values.
#
# Warnings. One row for every replication, which is more than a run is
# expected to store (a replication stores a row for each class and message
# of warning that reached the harness, and none when none did), so that the
# bound size is not understated. Every second one has the class under which
# the script records the warnings of the agreement checks' own calls, so
# that the summary takes both of its paths for warnings.
#
# Preflight. The table of plan/preflight.csv, which the summary requires,
# with its 10 checks, made up as passed. The preflight itself is not run: it
# draws data and calls the package's functions.

merge_test_pattern <- local({
  made_up <- "made up for tools/sim/merge-test.R"
  forced <- c("M9", "M9J")
  list(
    results = function(s, reps, fill) {
      lay <- layouts[[s$scenario]]
      k <- nrow(lay)
      n <- length(reps)
      row <- rep(seq_len(k), n)
      rep <- rep(reps, each = k)
      effect <- lay$type == "effect"
      key <- match(paste(lay$occasion, lay$contrast, sep = "\r"), estimand_key)
      middle <- ifelse(effect, true_values[key], 0)
      u1 <- fill(1L)
      u2 <- fill(2L)
      estimate <- middle[row] + 0.2 * (u1 - 0.5)
      std_error <- df <- rep(NA_real_, k * n)
      std_error[effect[row]] <- 0.05 + 0.05 * u2[effect[row]]
      df[effect[row]] <- 50
      set <- function(type, value) {
        i <- (lay$type == type)[row]
        estimate[i] <<- value[i]
      }
      set("structure", ifelse(lay$method %in% forced, structure_codes[["heterogeneous Toeplitz"]],
                              structure_codes[["unstructured"]])[row])
      set("optimizer", 1 + floor(4 * u1))
      set("warnings", floor(2 * u1))
      set("observed", floor(s$n * (0.5 + 0.5 * u1)))
      set("generator", rep(0, k * n))
      out <- data.frame(row = row, status = rep(status_codes[["ok"]], k * n), estimate = estimate, std_error = std_error,
                        df = df)
      # Every row of S2 and S3, and M9's rows, its data rows included.
      nothing <- rep > described_reps & (is.finite(scenario_limit(s)) | (lay$method %in% forced)[row])
      out$status[nothing] <- status_codes[["not_run"]]
      for (col in c("estimate", "std_error", "df")) out[[col]][nothing] <- NA_real_
      out
    },
    agreement = function(s, reps, fill) {
      first <- agreement_layouts[[s$scenario]]$first
      i <- lapply(reps, function(r) which(r <= first))
      if (!length(unlist(i))) return(NULL)
      value <- 0.5 + unlist(i) / 1000
      data.frame(rep = rep(reps, lengths(i)), item = unlist(i), made = TRUE, package = value, direct = value)
    },
    failures = function(s, reps, fill) {
      ours <- reps %% 2L == 0L
      data.frame(rep = reps, type = "warning", class = ifelse(ours, agreement_warning_class, "made_up_warning"),
                 message = ifelse(ours, paste("agreement check 1: made_up_warning:", made_up), made_up), count = 1L,
                 stringsAsFactors = FALSE)
    },
    preflight = function() {
      data.frame(check = paste("made up", seq_len(preflight_checks)), passed = TRUE, detail = made_up,
                 stringsAsFactors = FALSE)
    })
})
