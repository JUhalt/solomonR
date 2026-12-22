#' Plot permutation distribution for a Solomon contrast
#'
#' `r lifecycle::badge("stable")`
#' Draws the permutation distribution of the test statistic with the
#' observed value marked. The subtitle reports the same p-value as
#' [perm_solomon()], to three decimals without the leading zero, or as
#' "p < .001", and says whether it came from every possible allocation or
#' from sampled permutations.
#'
#' @details
#' The p-value is the object's `p_perm`. An object without it is recounted
#' from `z_perm` by the rule of [perm_solomon()], with the tie window and the
#' unit's floor that the object records (`tie_tolerance` and `tie_scale`),
#' over the entries that are not `NA` (permutations left out): b / M when
#' every allocation was used, and (b + 1) / (m + 1) otherwise. An object
#' saved by solomonR 0.8.2 or earlier records neither and is recounted as
#' `plot_perm()` recounted it then: with a window of a relative 1e-10 and,
#' for the difference statistic, the largest permuted difference as the
#' unit, with no floor.
#'
#' Infinite statistics (an emptied or constant arm, or separation; at the
#' cluster level, constant arms) are counted in the p-value but cannot be
#' drawn. A caption says how many there are, and whether the observed
#' statistic is infinite, in which case no line marks it.
#'
#' @param perm An object returned by `perm_solomon(..., return_dist = TRUE)`.
#' @return A ggplot object
#' @examples
#' fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
#' perm <- perm_solomon(fit, reps = 199, seed = 1, return_dist = TRUE)
#' plot_perm(perm)
#' @export
plot_perm <- function(perm) {
  if (is.null(perm$z_perm) || is.null(perm$z_obs))
    stop("Please call perm_solomon(..., return_dist = TRUE) and pass that object here.")

  # z_perm has one entry per draw; NA marks a labeling left out (decision D16
  # of issue #134). Without a p-value, the object's own tie window and unit
  # floor (recorded by perm_solomon() since issue #134) and its form of p are
  # used, through the function perm_solomon() uses: b / M when every
  # allocation was used, otherwise (b + 1) / (m + 1). An object saved before
  # issue #134 records neither and gets the rule this function used then: a
  # window of 1e-10, and for a difference the largest permuted difference as
  # the unit, with no floor (`scale = 0`). A floor of 1 would count every
  # difference as tied with an observed one when the outcome's units make
  # them all small.
  kept <- !is.na(perm$z_perm)
  z_kept <- perm$z_perm[kept]
  p_value <- if (!is.null(perm$p_perm)) {
    perm$p_perm
  } else {
    .perm_p_value(z_kept, perm$z_obs[1], perm$statistic,
                  tol = if (is.null(perm$tie_tolerance)) 1e-10 else perm$tie_tolerance,
                  exact = isTRUE(perm$exact),
                  scale = if (is.null(perm$tie_scale)) 0 else perm$tie_scale)
  }

  title <- if (!is.null(perm$contrast)) {
    paste("Permutation test:", perm$contrast)
  } else {
    "Permutation test"
  }

  difference <- identical(perm$statistic, "difference")
  used <- if (isTRUE(perm$exact)) {
    sprintf("all %d allocations", length(z_kept))
  } else {
    sprintf("%d permutations", length(z_kept))
  }

  # Infinite statistics (an emptied or constant arm, or separation; on the
  # cluster path only constant arms) are counted in the p-value but cannot be
  # drawn; the caption says how many there are, and whether the observed one
  # is infinite.
  finite <- is.finite(z_kept)
  n_inf <- sum(!finite)
  why <- if (identical(perm$level, "cluster")) "constant arms" else "an emptied or constant arm, or separation"
  caption <- if (n_inf > 0 || !is.finite(perm$z_obs[1])) {
    paste0(
      n_inf, " of ", length(z_kept), " permuted statistics are infinite (", why, ") and are ",
      "counted, not drawn",
      if (!is.finite(perm$z_obs[1])) "; the observed statistic is infinite" else "", "."
    )
  }
  df <- data.frame(z = z_kept[finite])
  ggplot2::ggplot(df, ggplot2::aes(x = z)) +
    ggplot2::geom_histogram(bins = 40) +
    (if (is.finite(perm$z_obs[1])) ggplot2::geom_vline(xintercept = perm$z_obs[1], linetype = "dashed")) +
    ggplot2::labs(
      title = title,
      # A permutation p-value is never 0, so a p below .001 is given as
      # "p < .001", as the package's reports give it (W5 of issue #198).
      subtitle = sprintf(
        "Observed %s = %.2f, permutation %s (%s)",
        if (difference) "contrast" else "z", perm$z_obs[1], .apa_p(p_value, md = FALSE), used
      ),
      caption = caption,
      x = if (difference) "Contrast under permutation" else "Studentized statistic under permutation",
      y = "Count"
    ) +
    ggplot2::theme_minimal(base_size = 12)
}
