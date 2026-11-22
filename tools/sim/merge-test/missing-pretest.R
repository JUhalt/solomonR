# The pattern of the missing-pretest study (issue #142) for
# tools/sim/merge-test.R: the rows a study run stores, in their columns and
# classes, with made-up values. merge-test.R evaluates it after
# vignettes/articles/missing-pretest-validation/missing-pretest-simulation.R,
# whose objects it uses, so that the rows are built from what builds them in
# a run: the script's layouts (`layouts`, one row per method row and data row
# of a scenario), its status codes, contrast_keys(), arm_comparisons(), and
# agreement_rows() for the agreement checks, with the script's tolerances. It
# draws no random number and runs no fit.
#
# Results. Every row has the status "ok" (1). The method rows have an
# estimate (the true value of the row, or 0 where the protocol gives none,
# plus a made-up number of at most 0.1 either way) and a standard error
# between 0.1 and 0.2; the bootstrap's percentile limits lie 0.2 to 0.3 below
# and above the true value, with no standard error. The data rows hold
# numbers of their own kind, also from fill() (tools/sim/merge-test.R): kept
# participants 1 to 6 in each arm, so that agreement check 5 is compared in
# every replication of the first 3 (the summary requires it where
# participants were kept); shares, centers, slopes, and r-hat between 0 and
# 1, so that O5s takes O5w in some replications and O5 in others; the arm
# check's t, p-values, and g; the residual degrees of freedom of the
# gaussian fits; and counts of kept outcomes, failed resamples, and
# warnings. The numbers are no draws of the study's distributions, and the
# measures the summary computes from them say nothing about any method.
#
# Agreement. The rows that agreement checks 1 to 7 make when every fit
# succeeds, with every comparison equal (0.5 against 0.5, or 5 failed
# resamples against 5): checks 1 to 4 and 6 in each of a scenario's first 20
# replications (the maintainer's decision of November 22, 2026, on checks 3
# and 4), check 5 in its first 3, and check 7, in block B, on every
# replication of task 1 (500), which is more than a run stores (check 7 is
# made only on the replications whose kept participants share an outcome or
# number one or two), so that the bound size is not understated. The rows of
# each check are those its function in the script writes, in its order of
# labels; check 4's contrasts are in the order of contrast_keys(), which may
# differ from the package's order of fit$effects, with the same rows.
#
# Warnings. One row for every replication, which is more than a run is
# expected to store (a replication stores a row for each class and message
# of warning that reached the harness, and none when none did), so that the
# bound size is not understated. Every second one has the class under which
# the script records the warnings of the agreement checks' own calls
# ("missing_pretest_agreement_warning"), so that the summary takes both of
# its paths for warnings.
#
# Preflight. The table of plan/preflight.csv, which the summary requires: the
# 17 stops of preflight_missing_pretest(), made up as passed. The preflight
# itself is not run: it calls the package's functions.

merge_test_pattern <- local({
  made_up <- "made up for tools/sim/merge-test.R"
  cache <- new.env(parent = emptyenv())

  # The agreement rows of one check, every comparison equal.
  equal <- function(check, method, quantity, tolerance, relative = FALSE, scale = "", center = "", comparison = "",
                    contrast = "") {
    n <- max(length(method), length(quantity), length(comparison), length(contrast))
    agreement_rows(check, method, quantity, rep(0.5, n), rep(0.5, n), tolerance, relative = relative, scale = scale,
                   center = center, comparison = comparison, contrast = contrast)
  }
  # The agreement rows of one replication of scenario `s`, by the
  # replications that carry them: the first 3, the first 20, and task 1.
  agreement_templates <- function(s) {
    k <- s$k
    gaussian <- s$outcome == "gaussian"
    keys <- contrast_keys(k)
    pre <- keys[keys$contrast %in% contrasts_pretest, , drop = FALSE]
    un <- keys[keys$contrast == contrasts_all[4], , drop = FALSE]
    nm <- agreement_check_names
    se_pair <- function(check, method, tol_est_q, tol_se_q, scale, center, k_rows) {
      rbind(equal(check, method, "estimate", tol_est_q, scale = scale, center = center,
                  comparison = k_rows$comparison, contrast = k_rows$contrast),
            equal(check, method, "std_error", tol_se_q, relative = TRUE, scale = scale, center = center,
                  comparison = k_rows$comparison, contrast = k_rows$contrast))
    }
    # Check 1 (check1_gaussian(), check1_marginal()).
    c1 <- if (gaussian) {
      rbind(se_pair(nm[["c1"]], "O5", tol_est, tol_se, "model", "A", keys),
            se_pair(nm[["c1"]], "O5", tol_est, tol_se, "model", "B", pre))
    } else {
      k2 <- contrast_keys(2L)
      do.call(rbind, lapply(c("A", "B"), function(center) {
        rows <- if (center == "A") k2 else k2[5:7, , drop = FALSE]
        do.call(rbind, lapply(c("difference", "ratio"), function(sc) se_pair(nm[["c1"]], "O5", tol_glm, tol_glm, sc, center, rows)))
      }))
    }
    # Check 2 (check2()): for each condition, O1, O5, and O3.
    c2 <- if (gaussian) {
      do.call(rbind, lapply(0:(k - 1L), function(j) {
        lab <- if (j == 0L) pre[pre$contrast == contrasts_pretest[1], , drop = FALSE] else
          pre[pre$contrast == contrasts_pretest[2] & (k == 2L | pre$comparison == as.character(j)), , drop = FALSE]
        equal(nm[["c2"]], c("O1", "O5", "O3"), c("identity (ii)", "identity (iii)", "identity (i)"), tol_identity,
              scale = "model", center = "A", comparison = lab$comparison, contrast = lab$contrast)
      }))
    }
    # Check 6 (check6()), where posttests are lost.
    c6 <- if (s$post != "none") {
      equal(nm[["c6"]], "O5", "estimate", tol_center, scale = "model", center = "B", comparison = pre$comparison,
            contrast = pre$contrast)
    }
    # Check 3 (check3()).
    sets <- if (gaussian) list(c("model")) else list("model", "difference", "ratio")
    c3 <- do.call(rbind, lapply(sets, function(sc) {
      do.call(rbind, lapply(c("O1", "O2", "O5"), function(m) {
        se_pair(nm[["c3"]], m, if (gaussian) tol_same else tol_glm, if (gaussian) tol_same else tol_glm, sc, "A", un)
      }))
    }))
    # Check 4 (check4()).
    c4 <- se_pair(nm[["c4"]], "REF", tol_same, tol_same, "model", "A", keys)
    # Check 5 (check5()).
    c5 <- do.call(rbind, lapply(arm_comparisons(k), function(cmp) {
      equal(nm[["c5"]], "O5", c("t", "g", "p", "fisher_p"), tol_same, comparison = cmp)
    }))
    # Check 7 (check7_estimates(), check7_refits()), block B.
    c7 <- if (s$outcome == "binary") {
      refits <- function(half) {
        agreement_rows(nm[["c7r"]], "O5", paste0("excess failed resamples (", half, " half)"), 5, 5, check7_limit,
                       passed = TRUE)
      }
      rbind(equal(nm[["c7e"]], "O5", "risk", tol_glm, contrast = c("t1p1", "t0p1", "t1p0", "t0p0")),
            equal(nm[["c7e"]], "O5", "estimate", tol_glm, scale = "difference", contrast = contrasts_all),
            equal(nm[["c7e"]], "O5", "estimate", tol_glm, scale = "ratio", contrast = contrasts_all),
            refits("separation"), refits("drop"))
    }
    first20 <- rbind(c1, c2, c6, c3, c4)
    list(first3 = rbind(first20, c5, c7), first20 = rbind(first20, c7), task1 = c7)
  }
  templates <- function(s) {
    key <- as.character(s$scenario)
    if (is.null(cache[[key]])) cache[[key]] <- agreement_templates(s)
    cache[[key]]
  }
  # The true value of each method row of a scenario's layout (0 where the
  # protocol gives none), and each row's kind.
  layout_values <- function(s) {
    key <- paste0("layout-", s$scenario)
    if (is.null(cache[[key]])) {
      lay <- layouts[[s$scenario]]
      method <- lay$method != "data"
      truth <- vapply(seq_len(nrow(lay)), function(i) {
        if (!method[i]) return(0)
        t <- truth_of(s, lay$scale[i], lay$comparison[i], lay$contrast[i])
        if (is.finite(t)) t else 0
      }, 0)
      cache[[key]] <- list(lay = lay, method = method, truth = truth)
    }
    cache[[key]]
  }

  list(
    results = function(s, reps, fill) {
      v <- layout_values(s)
      lay <- v$lay
      n <- length(reps)
      u1 <- fill(1L)
      u2 <- fill(2L)
      kind <- rep(ifelse(v$method, lay$inference, lay$contrast), n)
      estimate <- rep(v$truth, n) + 0.2 * (u1 - 0.5)
      std_error <- 0.1 + 0.1 * u2
      low <- kind == "bootstrap_low"
      high <- kind == "bootstrap_high"
      estimate[low] <- rep(v$truth, n)[low] - 0.2 - 0.1 * u1[low]
      estimate[high] <- rep(v$truth, n)[high] + 0.2 + 0.1 * u1[high]
      data <- !rep(v$method, n)
      std_error[low | high | data] <- NA_real_
      set <- function(names, value) {
        i <- data & kind %in% names
        estimate[i] <<- value[i]
      }
      set("kept", 1 + floor(6 * u1))
      set(c("arm_mean", "center_A", "center_B", "gamma_O5", "arm_g"), 0.2 * (u1 - 0.5))
      set(c("m_bar", "slope_O5", "r_hat", "arm_p", "arm_fisher_p"), u1)
      set("arm_t", stats::qnorm(u1))
      set("df", rep(2 * s$k * s$n - 8, length(u1)))
      set(c("kept_outcome_1", "kept_outcome_0", "kept_count_0", "refits_none_kept", "refits_shared_outcome"),
          floor(3 * u1))
      set("boot_failures", floor(20 * u1))
      set("warnings", floor(2 * u1))
      data.frame(row = rep(seq_len(nrow(lay)), n), status = rep(status_codes[["ok"]], nrow(lay) * n),
                 estimate = estimate, std_error = std_error)
    },
    agreement = function(s, reps, fill) {
      tm <- templates(s)
      rows <- lapply(reps, function(r) {
        x <- if (r <= check5_reps) tm$first3 else if (r <= check1_reps) tm$first20 else if (r <= study_task_size) tm$task1
        if (is.null(x)) NULL else data.frame(rep = r, x, stringsAsFactors = FALSE, check.names = FALSE)
      })
      rows <- rows[!vapply(rows, is.null, TRUE)]
      if (!length(rows)) return(NULL)
      out <- do.call(rbind, rows)
      out$tolerance <- as.numeric(out$tolerance)
      rownames(out) <- NULL
      out
    },
    failures = function(s, reps, fill) {
      ours <- reps %% 2L == 0L
      data.frame(rep = reps, type = "warning", class = ifelse(ours, agreement_warning_class, "made_up_warning"),
                 message = ifelse(ours, paste("agreement check 4: made_up_warning:", made_up), made_up), count = 1L,
                 stringsAsFactors = FALSE)
    },
    preflight = function() {
      truths <- expand.grid(sc = c("difference", "ratio"), post = c("none", "S1"), outcome = c("binary", "count"),
                            stringsAsFactors = FALSE)
      data.frame(check = c(
        "fit_solomon_glm() has missing_pretest with the values \"drop\" and \"indicator\"",
        "fit_solomon_glm()'s defaults are HC3 and pretest_center = \"analyzed\"",
        "missing_pretest = \"indicator\" keeps the participants without a pretest",
        "marginal_solomon()'s default for binary fits is the bootstrap with 999 resamples",
        "marginal_solomon()'s default for counts is the delta method",
        "check_solomon_missing() reports item 7d (the arm check)",
        paste0("true values, ", truths$outcome, ", ", truths$sc, ", posttest loss ", truths$post,
               ", within 1e-4 of the table"),
        "true values, gaussian H with S1 (0.3 + 0.2 x 0.3559 = 0.3712), within 1e-4 of the table",
        paste("true values, gaussian blocks (null, nonnull, and H; none and S1), derived from the generator's means,",
              "within 1e-4 of the table"),
        "true values, block T, nonnull (none and S1), derived from the generator's means, within 1e-4 of the list"),
        passed = TRUE, detail = made_up, stringsAsFactors = FALSE)
    })
})
