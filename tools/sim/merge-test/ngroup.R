# The pattern of the second several-treatment study (issue #45) for
# tools/sim/merge-test.R: the rows a study run stores, in their columns and
# classes, with made-up values. merge-test.R evaluates it after
# vignettes/articles/ngroup-validation/ngroup-simulation-2.R, whose objects
# it uses, so that the rows are built from what builds them in a run: the
# script's layouts, true values, and list of agreement comparisons. It draws
# no random number and runs no fit.
#
# Results. A contrast's estimate is its true value plus a made-up number of
# at most 1 point either way, its standard error lies between 2 and 3
# points, its interval holds the true value in about 95 of 100 rows, and its
# p-value is a made-up number of its own, the smaller the larger its true
# value. The covariance sets of one fit share the estimate, as they do in a
# run. An omnibus test has a made-up statistic, denominator degrees of
# freedom, and p-value. The numbers are no draws of the study's
# distributions, and the measures that the summary computes from them say
# nothing about any method.
#
# Agreement. Every comparison of checks 1 to 3, on the replications that
# amendment 2 on issue #45 names, with its number of values and a made-up
# difference below 1e-12.
#
# Warnings. One row for every replication, which is more than a run is
# expected to store (a replication stores a row for each class and message
# of warning that reached the harness, and none when none did), so that the
# bound size is not understated. Every second one has the class of the
# warnings of the agreement checks' own calls, so that the summary takes
# both of its paths.
#
# Preflight. A table of the columns of plan/preflight.csv, which the
# summary requires, with its number of checks, made up as passed.

merge_test_pattern <- local({
  made_up <- "made up for tools/sim/merge-test.R"
  list(
    results = function(s, reps, fill) {
      lay <- layout_of(s)
      m <- nrow(lay)
      n <- length(reps)
      contrast <- lay$kind != "omnibus"
      truth <- rep(NA_real_, m)
      truth[contrast] <- truths[[s$scenario]]
      # The first row with each row's estimate: the same contrast of the
      # first covariance set of the same fit, and of M2 for M3.
      fit <- ifelse(lay$method == "M3", "M2", lay$method)
      shared <- match(paste(fit, lay$contrast, lay$comparison), paste(lay$method, lay$contrast, lay$comparison))
      from <- rep(ifelse(contrast, shared, lay$row), n) + rep((seq_len(n) - 1L) * m, each = m)
      u <- fill(1L)[from]
      is_contrast <- rep(contrast, n)
      true_value <- rep(truth, n)
      estimate <- ifelse(is_contrast, true_value + 2 * (u - 0.5), 4 * u)
      std_error <- ifelse(is_contrast, 2 + fill(2L), NA_real_)
      p_value <- fill(3L)
      false_null <- is_contrast & !is.na(true_value) & abs(true_value) > 1e-12
      p_value[false_null] <- p_value[false_null]^4
      covered <- ifelse(is_contrast, as.integer(fill(4L) < 0.95), NA_integer_)
      # HC3 and conventional contrasts have the residual degrees of freedom.
      residual <- sum(cell_sizes(s$k, s$n)) - 2 * (s$k + 1) - (lay$method == "M1")
      df <- ifelse(rep(lay$test %in% c("HC3", "conventional", "current", "classical"), n), rep(residual, n), 10 + 50 * fill(5L))
      data.frame(row = rep(lay$row, n), estimate = estimate, std_error = std_error, p_value = p_value, covered = covered, df = df)
    },
    agreement = function(s, reps, fill) {
      N <- sum(cell_sizes(s$k, s$n))
      reps <- reps[reps <= max(item_reps(N))]
      if (!length(reps)) return(NULL)
      item <- lapply(reps, function(r) which(item_reps(N) >= r))
      i <- unlist(item)
      data.frame(rep = rep(reps, lengths(item)), item = i, compared = item_counts(s$k)[i], difference = i * 1e-15)
    },
    failures = function(s, reps, fill) {
      ours <- reps %% 2L == 0L
      data.frame(rep = reps, type = "warning", class = ifelse(ours, agreement_warning_class, "made_up_warning"),
                 message = ifelse(ours, paste("agreement check 2: made_up_warning:", made_up), made_up), count = 1L,
                 stringsAsFactors = FALSE)
    },
    preflight = function() {
      n <- 5L + length(unique(agreement_items$check))
      data.frame(check = paste("made up", seq_len(n)), passed = TRUE, detail = made_up, stringsAsFactors = FALSE)
    })
})
