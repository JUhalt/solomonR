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

  ef$z <- sprintf(
    "%.2f",
    ef$statistic
  )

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

  z_w <- max(
    nchar("z"),
    nchar(ef$z)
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
      z_w,
      "z",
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
        z_w,
        ef$z[i],
        p_w,
        ef$p[i],
        ci_w,
        ef$ci[i]
      )
    )
  }

  invisible(x)
}
