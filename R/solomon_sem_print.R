# The estimator that the prints of fit_solomon_sem() and
# fit_solomon_sem_latent() results show (issue #161), as the print of
# invariance_solomon() shows it: the stored name, in upper case and without
# names. A result of fit_solomon_sem() saved before it stored the name
# (issue #133) has none; the name is then read from the lavaan model `fit`,
# as report_solomon() reads it, when the result holds the model and lavaan
# is installed. NULL when neither gives a name, as for such a result fitted
# with another estimator, and the print then shows no estimator.
.sem_print_estimator <- function(estimator, fit) {
  if (is.null(estimator) && inherits(fit, "lavaan") && requireNamespace("lavaan", quietly = TRUE)) {
    estimator <- .sem_lavaan_estimator(fit)
  }
  if (!is.character(estimator) || length(estimator) != 1L || is.na(estimator)) return(NULL)
  toupper(unname(estimator))
}

# The fit lines that the print of the four-group model with equal_var = TRUE
# shows (issue #161): the test of the equal-variance constraint, scaled when
# the fit has a scaled test (MLR), and the SRMR without the mean residuals,
# read from the lavaan model as report_solomon() reads them (see
# .sem_constraint_sentence()), and no CFI or RMSEA. The stored `fitmeasures`
# are not shown: their SRMR counts the four mean residuals, which are 0, and
# all three indices are NA in some fits, where lavaan cannot compute its
# robust CFI. Without the model or without lavaan the test cannot be read,
# and the print says so. When lavaan cannot compute the test (very small
# groups under MLR), the print says so and still gives the SRMR, as the
# report does. `df` is the stored degrees of freedom; `p_fmt` formats the
# p-value as the rest of the print does, and the relation is written once,
# "p<.001" or "p=0.123", as the print of solomon_from_summary() writes it.
.sem_print_constraint <- function(fit, df, p_fmt) {
  if (!inherits(fit, "lavaan") || !requireNamespace("lavaan", quietly = TRUE)) {
    return(sprintf(paste0(
      "Fit: equal posttest variances, df=%s; the test of the constraint and the SRMR\n",
      "need lavaan and the lavaan model in `fit`.\n\n"
    ), .apa_df(df)))
  }
  scaled <- .sem_scaled(fit)
  m <- .sem_constraint_measures(fit, scaled)
  srmr <- if (is.na(m[["srmr"]])) "SRMR could not be computed" else sprintf("SRMR=%.3f", m[["srmr"]])
  test <- if (.sem_constraint_tested(m)) {
    p <- p_fmt(m[["pvalue"]])
    sprintf("test of the equal-variance constraint, %schi-square=%.2f, df=%s, %s",
            if (scaled) "scaled " else "", m[["chisq"]], .apa_df(m[["df"]]),
            if (startsWith(p, "<")) paste0("p", p) else paste0("p=", p))
  } else {
    sprintf("lavaan could not compute the %stest of the equal-variance constraint (df=%s)",
            if (scaled) "scaled " else "", .apa_df(df))
  }
  c(sprintf("Fit: %s; %s\n", test, srmr),
    "CFI and RMSEA are not shown for this model; see ?fit_solomon_sem.\n\n")
}

#' @export
print.solomon_sem <- function(x, digits = 3, ...) {

  p_fmt <- function(p) {
    if (is.na(p)) {
      "NA"
    } else if (p < .001) {
      "<.001"
    } else {
      sprintf("%.3f", p)
    }
  }

  level <- if (is.null(x$conf_level)) 0.95 else x$conf_level

  # ----------------------------------------------------------
  # Header
  # ----------------------------------------------------------

  if (identical(x$mode, "mean")) {
    cat("Solomon SEM (multi-group mean structure)\n")
  } else if (identical(x$mode, "ancova_pretested")) {
    cat("Solomon SEM (ANCOVA in pretested groups)\n")
  } else {
    cat("Solomon SEM\n")
  }
  # Taken with [[, since in a result without its model `x$fit` matches
  # `fitmeasures` partially.
  estimator <- .sem_print_estimator(x$estimator, x[["fit"]])
  if (!is.null(estimator)) cat(sprintf("Estimator: %s\n", estimator))
  cat(.sem_print_inference(x), "\n", sep = "")

  # ----------------------------------------------------------
  # Model fit
  # ----------------------------------------------------------

  fm <- x$fitmeasures

  if (!is.null(fm)) {

    df_fit <- unname(fm["df"])

    if (
      identical(x$mode, "mean") &&
      length(df_fit) == 1L &&
      is.finite(df_fit) &&
      df_fit == 0
    ) {

      cat(
        "Fit: saturated four-group mean structure (df = 0)\n",
        "Global CFI/RMSEA/SRMR are not diagnostic for this model.\n\n",
        sep = ""
      )

    } else if (
      identical(x$mode, "mean") &&
      length(df_fit) == 1L &&
      is.finite(df_fit) &&
      df_fit > 0
    ) {

      # The model with equal posttest variances (equal_var = TRUE): the test
      # of the constraint and the SRMR, as report_solomon() gives them, and
      # no CFI or RMSEA (issue #161).
      cat(.sem_print_constraint(x[["fit"]], df_fit, p_fmt), sep = "")

    } else {

      cat(
        sprintf(
          "Fit: CFI=%.3f, RMSEA=%.3f, SRMR=%.3f; df=%.0f\n\n",
          unname(fm["cfi"]),
          unname(fm["rmsea"]),
          unname(fm["srmr"]),
          df_fit
        )
      )
    }
  }

  # ----------------------------------------------------------
  # Key contrasts
  # ----------------------------------------------------------

  ef <- x$effects

  ef$`Est (SE)` <- sprintf(
    "%.*f (%.*f)",
    digits,
    ef$estimate,
    digits,
    ef$std.error
  )

  # The statistic is t, with its degrees of freedom in a column of their
  # own, or z with a normal reference, which has none (issue #117).
  t_tests <- !is.null(ef$df) && any(is.finite(ef$df))
  stat_label <- if (t_tests) "t" else "z"
  ef$stat <- sprintf("%.2f", ef$statistic)
  if (t_tests) {
    df_text <- c("df", .df_fmt(ef$df))
    stat_text <- c(stat_label, ef$stat)
    both <- sprintf("%*s  %*s", max(nchar(stat_text)), stat_text, max(nchar(df_text)), df_text)
    stat_label <- both[1]
    ef$stat <- both[-1]
  }

  ef$p <- vapply(
    ef$p.value,
    p_fmt,
    character(1)
  )

  has_ci <- all(c("conf.low", "conf.high") %in% names(ef))
  ci_label <- sprintf("%s%% CI", format(100 * level))

  ef$ci <- if (has_ci) {
    sprintf("[%.*f, %.*f]", digits, ef$conf.low, digits, ef$conf.high)
  } else {
    rep("", nrow(ef))
  }

  contrast_w <- max(
    nchar("Key contrasts"),
    nchar(ef$contrast)
  )

  est_w <- max(
    nchar("Est (SE)"),
    nchar(ef$`Est (SE)`)
  )

  stat_w <- max(
    nchar(stat_label),
    nchar(ef$stat)
  )

  p_w <- max(
    nchar("p"),
    nchar(ef$p)
  )

  ci_w <- max(
    if (has_ci) nchar(ci_label) else 0L,
    nchar(ef$ci)
  )

  cat(
    sprintf(
      "%-*s  %-*s  %*s  %*s  %*s\n",
      contrast_w,
      "Key contrasts",
      est_w,
      "Est (SE)",
      stat_w,
      stat_label,
      p_w,
      "p",
      ci_w,
      if (has_ci) ci_label else ""
    )
  )

  for (i in seq_len(nrow(ef))) {

    cat(
      sprintf(
        "%-*s  %-*s  %*s  %*s  %*s\n",
        contrast_w,
        ef$contrast[i],
        est_w,
        ef$`Est (SE)`[i],
        stat_w,
        ef$stat[i],
        p_w,
        ef$p[i],
        ci_w,
        ef$ci[i]
      )
    )
  }

  # Participants left out for a missing treatment or pretest assignment
  # (issue #213).
  .missing_assignment_output(x)
  invisible(x)
}
