# The pattern of the attrition study (issue #143) for
# tools/sim/merge-test.R: the rows a study run stores, in their columns and
# classes, with made-up values. merge-test.R evaluates it after
# vignettes/articles/attrition-validation/attrition-simulation.R, whose
# objects it uses, so that the rows are built from what builds them in a
# run: the script's layouts (`layouts` for the results and
# `agreement_layouts` for the agreement checks), its status codes, and its
# targets and true values. It draws no random number and runs no fit.
#
# Results. Every row has the status "ok" (1). An effect row's estimate is
# its target (its true value where the protocol gives no target) plus a
# made-up number of at most 0.1 either way, its standard error lies between
# 0.05 and 0.1, and its p-value and limits follow from them with 100
# degrees of freedom (the normal distribution in part D). The two rows of
# I-hat share an estimate, and I-delta's standard error is the larger. The
# data rows hold numbers of their own kind: the slope with a standard error,
# means and shifts, I in SD units, g, p-values between 0 and 1, completers
# between half and all of a group, and 0 or 1 warnings of each class. The
# numbers are no draws of the study's distributions, and the measures the
# summary computes from them say nothing about any method.
#
# Agreement. Every comparison that agreement checks 1 to 4 make when every
# fit succeeds, on the replications the protocol names, each with two equal
# values.
#
# Warnings. One row for every replication, which is more than a run is
# expected to store (a replication stores a row for each class and message
# of warning that reached the harness, and none when none did), so that the
# bound size is not understated. Every second one has the class under which
# the script records the warnings of the agreement checks' own calls, so
# that the summary takes both of its paths for warnings.
#
# Preflight. The table of plan/preflight.csv, which the summary requires,
# with its 140 checks (the protocol's 115 of the targets, 21 of the posted
# values, and 4 of the packages), made up as passed. The preflight itself is
# not run: it draws data and calls the package's functions.

merge_test_pattern <- local({
  made_up <- "made up for tools/sim/merge-test.R"
  cache <- new.env(parent = emptyenv())
  # A scenario's layout with the middle of each row's estimates.
  template <- function(s) {
    key <- as.character(s$scenario)
    if (is.null(cache[[key]])) {
      lay <- layouts[[s$scenario]]
      middle <- target_values(s)
      truth <- true_values(s, s$effects, lay)
      middle[is.na(middle)] <- truth[is.na(middle)]
      middle[is.na(middle)] <- 0
      # The I-delta row takes its numbers from the I-fixed row above it.
      from <- seq_len(nrow(lay))
      delta <- lay$interval == "I-delta"
      from[delta] <- from[delta] - 1L
      cache[[key]] <- list(lay = lay, middle = middle, from = from, delta = delta)
    }
    cache[[key]]
  }

  list(
    results = function(s, reps, fill) {
      t <- template(s)
      lay <- t$lay
      k <- nrow(lay)
      n <- length(reps)
      from <- rep(t$from, n) + rep((seq_len(n) - 1L) * k, each = k)
      u1 <- fill(1L)[from]
      u2 <- fill(2L)[from]
      effect <- rep(lay$type == "effect", n)
      bias <- rep(lay$type == "bias", n)
      what <- rep(ifelse(lay$type == "data", lay$contrast, ""), n)
      estimate <- rep(t$middle, n) + 0.2 * (u1 - 0.5)
      std_error <- (0.05 + 0.05 * u2) * ifelse(rep(t$delta, n), 1.1, 1)
      df <- p_value <- rep(NA_real_, k * n)
      df[effect] <- if (s$part == "D") Inf else 100
      p_value[effect] <- 2 * stats::pt(-abs(estimate[effect] / std_error[effect]), df[effect])
      half <- stats::qnorm(0.975) * std_error
      half[effect] <- stats::qt(0.975, df[effect]) * std_error[effect]
      low <- estimate - half
      high <- estimate + half
      data <- !effect & !bias
      low[data] <- high[data] <- NA_real_
      std_error[data & !what %in% c("slope", "shift")] <- NA_real_
      set <- function(names, value) {
        i <- data & what %in% names
        estimate[i] <<- value[i]
      }
      set("slope", s$rho + 0.2 * (u1 - 0.5))
      set(c("mean_analyzed", "mean_all", "shift", "bias_sd", "g"), 0.2 * (u1 - 0.5))
      set(c("loss_test_p", "equal_shifts_p"), u1)
      set("analyzed", floor(s$n * (0.5 + 0.5 * u1)))
      set("warnings", floor(2 * u1))
      data.frame(row = rep(seq_len(k), n), status = rep(status_codes[["ok"]], k * n), estimate = estimate,
                 std_error = std_error, df = df, p_value = p_value, conf_low = low, conf_high = high)
    },
    agreement = function(s, reps, fill) {
      made <- agreement_layouts[[s$scenario]]$made
      items <- function(r) {
        which(made == "every" | (made == "first 20" & r <= check3_reps) | (made == "first" & r == check4_rep))
      }
      i <- lapply(reps, items)
      value <- 0.5 + unlist(i) / 1000
      data.frame(rep = rep(reps, lengths(i)), item = unlist(i), made = TRUE, package = value, direct = value)
    },
    failures = function(s, reps, fill) {
      ours <- reps %% 2L == 0L
      data.frame(rep = reps, type = "warning", class = ifelse(ours, agreement_warning_class, "made_up_warning"),
                 message = ifelse(ours, paste("agreement check 3: made_up_warning:", made_up), made_up), count = 1L,
                 stringsAsFactors = FALSE)
    },
    preflight = function() {
      data.frame(check = c(paste("made up", seq_len(preflight_package_checks)),
                           paste("posted value: made up", seq_len(preflight_posted_checks)),
                           paste("target: made up", seq_len(preflight_target_checks))), passed = TRUE,
                 detail = made_up, stringsAsFactors = FALSE)
    })
})
