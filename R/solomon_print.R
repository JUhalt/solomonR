# ---- shared formatting helpers ----

p_fmt <- function(p) {
  ifelse(is.na(p), "NA",
         ifelse(p < .001, "<.001", sprintf("%.3f", p)))
}

estse_str <- function(est, se, digits = 3) {
  ifelse(
    is.na(se),
    sprintf("%.*f (NA)", digits, est),
    sprintf("%.*f (%.3f)", digits, est, se)
  )
}

# Describe the covariance estimator and reference distribution of a
# solomon_glm fit or its summary.
.solomon_vcov_label <- function(x, contrast = NULL) {

  if (identical(x$robust, "CR2")) {
    # The clusters of the participants in the model, counted at fit time.
    n_clusters <- x$n_clusters
    if (is.null(n_clusters)) {
      # objects saved by earlier versions
      n_clusters <- length(unique(stats::na.omit(x$cluster)))
    }
    return(sprintf(
      "CR2 cluster-robust (%d clusters); Satterthwaite t tests",
      n_clusters
    ))
  }

  estimator <- switch(
    x$robust,
    none = "model-based (conventional)",
    HC3 = "HC3 heteroskedasticity-consistent"
  )

  # With `contrast` the label is that of its rows. Under
  # `sensitization_contrast = "unadjusted"`, Pretest x Treatment has the
  # degrees of freedom of the model without the pretest (issue #143).
  df <- x$effects$df
  if (!is.null(df) && !is.null(contrast)) df <- df[x$effects$contrast %in% contrast]
  reference <- if (length(df) && all(is.finite(df))) {
    own <- if (is.null(contrast) && .unadjusted_primary(x)) {
      setdiff(df[x$effects$contrast %in% "Pretest x Treatment"], df[1])
    }
    sprintf("t tests (df = %s%s)", format(df[1]),
            if (length(own)) paste0("; Pretest x Treatment, ", format(own[1])) else "")
  } else {
    "normal-reference tests"
  }

  paste0(estimator, "; ", reference)
}

# Format degrees of freedom: whole numbers without decimals.
.df_fmt <- function(df) {
  ifelse(
    !is.finite(df),
    "Inf",
    ifelse(abs(df - round(df)) < 1e-8, sprintf("%.0f", df), sprintf("%.1f", df))
  )
}

# A model formula on one line. deparse() breaks a long formula into several
# lines and indents the continuation lines; trimming them leaves one space
# between terms.
.formula_line <- function(f) {
  paste(trimws(deparse(f, width.cutoff = 500L)), collapse = " ")
}

# Print the coefficient and key-contrast tables of a solomon_glm fit.
.solomon_glm_tables <- function(coefs, effects, digits = 3, conf_level = 0.95) {

  show_df <- "df" %in% names(effects) && any(is.finite(effects$df))
  stat_label <- if (show_df) "t" else "z"
  ci_label <- sprintf("%s%% CI", format(100 * conf_level))

  print_table <- function(tab, first_col, first_label, r2 = FALSE) {

    cols <- list(
      as.character(tab[[first_col]]),
      estse_str(tab$estimate, tab$std.error, digits),
      sprintf("%.2f", tab$statistic)
    )
    heads <- c(first_label, "Est (SE)", stat_label)

    if (show_df && "df" %in% names(tab)) {
      cols <- c(cols, list(.df_fmt(tab$df)))
      heads <- c(heads, "df")
    }

    cols <- c(cols, list(p_fmt(tab$p.value)))
    heads <- c(heads, "p")

    if (all(c("conf.low", "conf.high") %in% names(tab))) {
      cols <- c(cols, list(sprintf(
        "[%.*f, %.*f]", digits, tab$conf.low, digits, tab$conf.high
      )))
      heads <- c(heads, ci_label)
    }

    if (r2 && "r2" %in% names(tab)) {
      cols <- c(cols, list(ifelse(is.na(tab$r2), "", sprintf("%.3f", tab$r2))))
      heads <- c(heads, "Wald R2")
    }

    widths <- mapply(function(h, v) max(nchar(h), nchar(v)), heads, cols)
    left <- seq_along(heads) <= 2L

    print_row <- function(values) {
      cells <- ifelse(
        left,
        sprintf("%-*s", widths, values),
        sprintf("%*s", widths, values)
      )
      cat(paste(cells, collapse = "  "), "\n", sep = "")
    }

    print_row(heads)
    for (i in seq_len(nrow(tab))) {
      print_row(vapply(cols, `[`, character(1), i))
    }
  }

  print_table(coefs, "term", "Term")
  cat("\n")
  print_table(effects, "contrast", "Key contrasts", r2 = TRUE)
}

# The line on theta of a negative-binomial fit. Pretest x Treatment has the
# theta of the model without the pretest when that model gives it.
.theta_line <- function(x) {
  sprintf("Negative binomial (NB2): theta = %.3g (SE %.3g); alpha = 1/theta = %.3g%s\n",
          x$theta[["theta"]], x$theta[["std.error"]], x$theta[["alpha"]],
          if (.unadjusted_primary(x)) " (model with the pretest)" else "")
}

#' @export
print.solomon_glm <- function(x, digits = 3, ...) {
  # header + formula (without the environment garbage)
  f <- tryCatch(stats::formula(x$model), error = function(e) NULL)
  cat("Solomon GLM (unified model)\n")
  if (!is.null(f)) cat("Formula: ", .formula_line(f), "\n", sep = "")
  cat("Covariance: ", .solomon_vcov_label(x), "\n", sep = "")
  if (!is.null(x$theta)) {
    cat(.theta_line(x))
  }
  cat("\n")

  level <- if (is.null(x$conf_level)) 0.95 else x$conf_level
  .solomon_glm_tables(x$coefficients, x$effects, digits, level)

  cat(
    "\nWald R2: partial R-squared for conventional Gaussian OLS;\n",
    "a Wald-based descriptive approximation when robust covariance is used.\n",
    sep = ""
  )
  .glm_pretest_note(x, digits)
  .center_output(x, digits)
  # Pretest x Treatment adjusted and unadjusted for the pretest (issue #143).
  .sensitization_output(x, digits)
  # Pretested participants without a pretest (issue #142).
  .missing_pretest_output(x, digits)
  # Participants left out for a missing treatment or pretest assignment
  # (issue #213).
  .missing_assignment_output(x)
  # Participants left out for a missing covariate (issue #193).
  .missing_covariate_output(x)
  # Participants left out for a missing exposure (issue #206).
  .missing_exposure_output(x)
  invisible(x)
}

# The note on the pretest effects printed under a solomon_glm fit: where the
# pretest is centered, and, on a link other than the identity, that the
# pretest effects compare a fitted mean at the mean pretest with a marginal
# mean (issue #104). With pretest_center = "observed" it names that center
# (issue #135).
.glm_pretest_note <- function(x, digits = 3) {
  center <- .null_na(x$pretest_mean)
  if (!is.finite(center)) return(invisible(NULL))
  # With pretested participants kept without a pretest (issue #142), the
  # pretest effects are also standardized over them, and their standard
  # errors include the sampling variance of the share they make up.
  kept <- nzchar(.analyzed_with_pretest(x))
  at <- if (identical(x$pretest_center, "observed")) {
    "the mean of every observed pretest among the pretested participants"
  } else if (kept) {
    "the mean of the pretested participants analyzed with a pretest"
  } else {
    "the pretested participants' mean"
  }
  compare <- if (kept) {
    paste("The pretest effects compare pretested and unpretested participants at that score,",
          "standardized over the pretested participants with and without a pretest",
          "(pre_missing marks those without one); their standard errors include the sampling",
          "variance of the mean and of the share without a pretest, and the coefficient of",
          "pretested treats the mean as fixed.")
  } else {
    paste("The pretest effects compare pretested and unpretested participants at that score;",
          "their standard errors include the sampling variance of the mean, and the",
          "coefficient of pretested treats it as fixed.")
  }
  cat(.wrap_lines(sprintf(paste(
    "pre_obs: the pretest, centered at %s (%.*f).", compare
  ), at, digits, center)), "\n", sep = "")
  .link_pretest_note(x)
  invisible(NULL)
}

.link_pretest_note <- function(x) {
  link <- if (is.null(x$family)) "identity" else x$family$link
  if (is.finite(.null_na(x$pretest_mean)) && !identical(link, "identity")) {
    several <- inherits(x, "solomon_ngroup")
    # The pointer is given for the fits marginal_solomon() takes.
    pointer <- if (!.marginal_takes(x$family, x$robust)) {
      ""
    } else if (several) {
      .marginal_advice("estimates them from standardized means", x$family, x$robust, TRUE)
    } else {
      "; marginal_solomon() estimates them from standardized means."
    }
    cat(.wrap_lines(sprintf(paste0(
      "On the %s link, a fitted mean at the mean pretest is not the mean over the ",
      "pretests, so the pretest effects are not marginal effects%s%s"
    ), link, if (startsWith(pointer, ";")) "" else ".", pointer)), "\n", sep = "")
  }
  invisible(NULL)
}

#' @export
print.solomon_classic <- function(x, digits = 3, ...) {

  p_fmt <- function(p) {
    if (is.na(p)) {
      "NA"
    } else if (p < .001) {
      "<.001"
    } else {
      sprintf("%.3f", p)
    }
  }

  show_F <- function(letter) {

    z <- x$tests[[letter]]$result

    marker <- if (letter %in% x$path) {
      "[PATH]"
    } else {
      "      "
    }

    cat(
      sprintf(
        "%s Test %s: %-45s F(1, %.0f) = %.2f, p = %s\n",
        marker,
        letter,
        x$tests[[letter]]$label,
        z$df,
        z$F,
        p_fmt(z$p.value)
      )
    )
  }

  cat("Classic Solomon analysis (historical teaching workflow)\n")
  cat("-------------------------------------------------------\n")

  cat(
    sprintf(
      "Selected pretested-group method: Test %s (%s)\n",
      x$settings$selected_test,
      x$settings$pretested_test
    )
  )

  flow <- if (is.null(x$settings$flow)) "1988" else x$settings$flow
  cat(
    sprintf(
      "Historical decision path (%s flow): %s\n",
      flow,
      x$path_string
    )
  )
  allocation <- x$settings$alpha_allocation
  if (!is.null(allocation) && allocation != "none") {
    lv <- x$settings$alpha_levels
    cat(sprintf(
      "Alpha allocation (Sawilowsky, 1996, Table 4, %s): A = %s, %s = %s, H = %s, I = %s\n",
      allocation, format(lv[["A"]]), x$settings$selected_test, format(lv[["S"]]),
      format(lv[["H"]]), format(lv[["I"]])
    ))
  }
  cat("\n")

  cat("Historical Tests A-I\n")
  cat("--------------------\n")

  cat(
    "All tests are shown below. Tests marked [PATH] were reached by\n",
    "the historical decision sequence for these data.\n\n",
    sep = ""
  )

  show_F("A")
  show_F("B")
  show_F("C")
  show_F("D")
  show_F("E")
  show_F("F")
  show_F("G")

  h <- x$tests$H$result

  h_marker <- if ("H" %in% x$path) {
    "[PATH]"
  } else {
    "      "
  }

  cat(
    sprintf(
      "%s Test H: %-45s t(%.0f) = %.2f, p = %s\n",
      h_marker,
      x$tests$H$label,
      h$df,
      h$statistic,
      p_fmt(h$p.value)
    )
  )

  if (!is.null(x$tests$I$result)) {

    ii <- x$tests$I$result

    i_marker <- if ("I" %in% x$path) {
      "[PATH]"
    } else {
      "      "
    }

    cat(
      sprintf(
        "%s Test I: %-45s Z = %.2f, p = %s [%s]\n",
        i_marker,
        x$tests$I$label,
        ii$z,
        p_fmt(ii$p.value),
        ii$source
      )
    )
  }

  cat("\nHistorical interpretation\n")
  cat("-------------------------\n")
  cat(x$conclusion, "\n")

  if (!is.null(x$g_post)) {
    cat(
      sprintf(
        "\nGroups 3-4 effect size: Hedges g = %.3f, %s%% CI [%.3f, %.3f] (noncentral t)\n",
        x$g_post["g"],
        format(100 * (if (is.null(x$settings$conf_level)) 0.95 else x$settings$conf_level)),
        x$g_post["lower"],
        x$g_post["upper"]
      )
    )
  }

  if (!is.null(x$history) && nrow(x$history) > 0L) {
    cat("\nHistory/maturation check (historical; Mai et al., 2020)\n")
    for (i in seq_len(nrow(x$history))) {
      h <- x$history[i, ]
      cat(sprintf(
        "  %s: difference = %.*f, t(%.0f) = %.2f, p = %s\n",
        h$comparison, digits, h$estimate, h$df, h$statistic, p_fmt(h$p.value)
      ))
    }
  }

  # Participants left out for a missing treatment or pretest assignment
  # (issue #213).
  .missing_assignment_output(x)

  if (isTRUE(x$settings$combine_with_stouffer)) {
    cat(
      "\nCaution: Test I, the Walton Braver & Braver (1988) Stouffer combination, is\n",
      "reproduced for historical teaching and replication. Later simulation\n",
      "work (see Sawilowsky et al., 1994) raised concerns about Type I error\n",
      "for the conditional meta-analytic sequence; it is not the default\n",
      "modern inferential recommendation in solomonR.\n",
      sep = ""
    )
  }

  invisible(x)
}

#' @export
print.solomon_perm <- function(x, digits = 2, ...) {

  # "p < .001" or "p = .023", as the package's reports and plot_perm() give
  # it; the printout read "p = < .001" (row U4 of issue #198).
  format_p <- function(p) .apa_p(p, md = FALSE)

  cat("Solomon randomization test\n")
  cat("--------------------------\n")

  cat(
    sprintf(
      "Contrast: %s\n",
      x$contrast
    )
  )
  # The contrast of the model without the pretest, when it is primary
  # (issue #143). It is adjusted for any covariates, so it is not called
  # the 2 x 2 contrast.
  if (identical(x$sensitization_contrast, "unadjusted")) {
    cat("Pretest x Treatment: unadjusted for the pretest (sensitization_contrast =",
        "\"unadjusted\"),\nfrom the model without the pretest\n")
  }

  if (identical(x$level, "cluster")) {
    cat(sprintf("Permuted: whole clusters (%s)\n", x$design))
    cat(
      "Clusters (treated/control): ",
      paste(
        sprintf("%s %d/%d", x$clusters$stratum, x$clusters$treated, x$clusters$control),
        collapse = "; "
      ),
      "\n",
      sep = ""
    )
  }

  if (!is.null(x$estimate)) {
    cat(sprintf("Estimate: %.*f\n", digits, x$estimate))
  }

  if (identical(x$statistic, "difference")) {
    cat(sprintf("Observed statistic (the contrast itself): %.*f\n", digits, x$z_obs))
  } else {
    cat(
      sprintf(
        "Observed studentized statistic: z = %.*f\n",
        digits,
        x$z_obs
      )
    )
  }

  # An infinite observed statistic (issue #134): only infinite permuted
  # statistics count as at least as extreme. Where the outcome is at its
  # bound or separated, the maximum-likelihood estimate does not exist, and
  # the estimate printed is where the fit stopped.
  if (isTRUE(is.infinite(x$z_obs))) {
    if (identical(x$level, "cluster")) {
      cat(paste0(
        "  The observed statistic is infinite: the cluster scores are constant within each\n",
        "  arm the contrast compares, and the contrast is not zero.\n"
      ))
    } else {
      cat(paste0(
        "  The observed statistic is infinite: in an arm the contrast uses, the outcome is at\n",
        "  its bound (no events, or only events) or constant, or a covariate separates it. At\n",
        "  a bound or under separation, the estimate above is where the fit stopped.\n"
      ))
    }
  }

  cat(
    sprintf(
      "Permutation %s%s\n",
      format_p(x$p_perm),
      if (isTRUE(x$exact)) " (exact)" else ""
    )
  )

  if (isTRUE(x$exact)) {
    cat(
      sprintf(
        "All %s possible allocations used; smallest attainable %s\n",
        format(x$n_allocations, big.mark = ","),
        format_p(x$min_p)
      )
    )
  } else {
    # Infinite statistics count as used (issue #134, decision M7).
    cat(
      sprintf(
        "Permutations used: %d of %d\n",
        x$valid_reps,
        x$reps
      )
    )
  }

  # On the cluster path only constant arms give an infinite statistic.
  if (isTRUE(x$n_infinite > 0)) {
    cat(sprintf(
      "Infinite statistics (%s): %d, counted as at least as extreme\n",
      if (identical(x$level, "cluster")) "constant arms" else "emptied or constant arms, separation",
      x$n_infinite
    ))
  }
  if (isTRUE(x$n_left_out > 0)) {
    cat(sprintf(
      "Left out: %d permutation(s) under which the contrast is not estimable or the model could not be refitted\n",
      x$n_left_out
    ))
  }

  # z_perm has one entry per draw, NA for a labeling left out (issue #134).
  if (!is.null(x$z_perm)) {
    cat(
      sprintf(
        "Permutation distribution retained (%d draws); use plot_perm() to visualize it.\n",
        sum(!is.na(x$z_perm))
      )
    )
  }

  invisible(x)
}
