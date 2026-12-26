#' Compare Solomon analyses and their estimands
#'
#' `r lifecycle::badge("stable")`
#' Fits several Solomon analyses to the same data and lines up their estimates
#' of the four Solomon contrasts, so that differences in pretest adjustment,
#' variance assumptions, and reference distributions are visible side by side.
#' Stating the target quantity explicitly is what makes such comparisons
#' meaningful (Lundberg et al., 2021).
#'
#' @section Estimands:
#' Every row estimates one of four population contrasts in posttest means
#' (treatment minus control): the treatment effect among pretested
#' participants, the treatment effect among unpretested participants, their
#' difference (Pretest x Treatment, or sensitization), and their equal-weighted
#' average. In a randomized Solomon experiment with a continuous outcome, all
#' included estimators target these same contrasts. Pretest adjustment changes
#' precision rather than the target (Lin, 2013), and the variance assumptions
#' and reference distributions change the standard errors and intervals.
#'
#' Some algebraic identities make this concrete. The unified GLM, maximum
#' likelihood, classic Tests C and H, and the SEM mean structure give the same
#' estimate of the treatment effect among unpretested participants. The unified
#' GLM (with pretest scores), maximum likelihood, and classic Test E give the
#' same pretest-adjusted estimate among pretested participants. Their
#' uncertainty differs. The last identity needs a pretest score from every
#' pretested participant analyzed: the unified GLM keeps those with a
#' posttest but no pretest by default (`missing_pretest = "indicator"` in
#' [fit_solomon_glm()]), Test E leaves them out, and maximum likelihood is
#' not fitted.
#'
#' @section Not compared:
#' Analyses that do not estimate a raw-scale Solomon contrast are listed in
#' `not_compared` rather than aligned with the others:
#' - `perm_solomon()` is a randomization test of no treatment effect, not an
#'   interval estimator of the contrasts.
#' - Test I (Walton Braver & Braver, 1988) combines one-tailed p-values.
#' - `fit_solomon_sem_latent()` estimates contrasts on a latent-variable scale.
#' - Hedges' g from `fit_solomon_classic()` is a standardized mean difference.
#'
#' Unsupported: non-continuous outcomes, for which adjusted and unadjusted
#' estimators can target different noncollapsible quantities (Daniel et al.,
#' 2021), and clustered designs.
#'
#' @param y_post Numeric posttest scores (continuous).
#' @param treat Treatment indicator coded 0/1 (or logical). Designs with
#'   several treatments are not supported; see [fit_solomon_glm()].
#' @param pretested Pretest indicator coded 0/1 (or logical).
#' @param y_pre Optional numeric pretest scores. Maximum likelihood, the classic
#'   analyses, and the SEM ANCOVA require them.
#' @param methods Analyses to include: any of `"glm"` (unified GLM with HC3),
#'   `"ml"` (maximum likelihood; see [fit_solomon_ml()]), `"classic"`, and
#'   `"sem"` (requires the lavaan package). Maximum likelihood is reported
#'   twice: with its default Satterthwaite inference (Satterthwaite, 1946;
#'   Welch, 1947) and with van Engelenburg's (1999) large-sample Wald
#'   inference. So are the two SEM analyses: with the default Satterthwaite
#'   inference of [fit_solomon_sem()], which in the ANCOVA mode is that of
#'   Ozenne et al. (2020), and with lavaan's large-sample Wald inference.
#'   When a pretested participant has a posttest and no pretest, the SEM
#'   ANCOVA has only the Wald row, as [fit_solomon_sem()] says in a message.
#' @param conf_level Confidence level for intervals. Default is 0.95.
#' @param data Optional data frame. When supplied, the other data arguments
#'   are looked up in it first, as bare column names (`y_post = post`) or as
#'   strings (`y_post = "post"`).
#' @return An object of class `solomon_comparison`, a list with:
#'   - `results`: one row for each method and contrast, in the columns
#'     `method`, `contrast`, `estimate`, `std.error`, `statistic`, `df`
#'     (`Inf` for a normal reference distribution), `p.value`, `conf.low`,
#'     and `conf.high`, followed by the `adjustment`, the `variance`
#'     assumption, and the `reference` distribution of each method. The
#'     rows are the four treatment contrasts, `ATE (avg over pretest)`,
#'     `Pretest x Treatment`, `Treatment | pretested`, and
#'     `Treatment | unpretested`, for each method that estimates them. The
#'     table has no rows when every requested method was skipped.
#'   - `estimands`: the definition of each contrast (`contrast` and
#'     `definition`).
#'   - `not_compared`: the analyses left out, and why (`analysis` and
#'     `reason`).
#'   - `skipped`: the requested methods that could not be fitted, and why
#'     (`method` and `reason`).
#'   - `conf_level`: the confidence level of the intervals.
#'   - `n_missing_assignment`: the number of participants left out because
#'     `treat`, `pretested`, or both are missing, named as in
#'     [fit_solomon_glm()]. The function gives the classed warning
#'     `solomonR_missing_assignment_warning` when there are any.
#'   - `settings`: the methods requested, the confidence level, and whether
#'     pretest scores were supplied.
#'
#'   `results` has the columns and the labels of an effects table, and
#'   [`tidy()`][solomon_output] returns it. See [solomon_output] for the
#'   columns, the labels, and the parts of a result that are stable.
#' @references
#' Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from oranges:
#' Comparing noncollapsible effect estimators and their standard errors after
#' adjustment for different covariate sets. *Biometrical Journal, 63*(3),
#' 528–557. https://doi.org/10.1002/bimj.201900297
#'
#' Lin, W. (2013). Agnostic notes on regression adjustments to experimental
#' data: Reexamining Freedman's critique. *The Annals of Applied Statistics,
#' 7*(1), 295–318. https://doi.org/10.1214/12-AOAS583
#'
#' Lundberg, I., Johnson, R., & Stewart, B. M. (2021). What is your estimand?
#' Defining the target quantity connects statistical evidence to theory.
#' *American Sociological Review, 86*(3), 532–565.
#' https://doi.org/10.1177/00031224211004187
#'
#' Ozenne, B., Fisher, P. M., & Budtz-Jørgensen, E. (2020). Small sample
#' corrections for Wald tests in latent variable models. *Journal of the
#' Royal Statistical Society Series C: Applied Statistics, 69*(4), 841–861.
#' https://doi.org/10.1111/rssc.12414
#'
#' Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#' variance components. *Biometrics Bulletin, 2*(6), 110–114.
#' https://doi.org/10.2307/3002019
#'
#' van Engelenburg, G. (1999). *Statistical analysis for the Solomon four-group
#' design* (Research Report 99-06). University of Twente. ERIC.
#' https://eric.ed.gov/?id=ED435692
#'
#' Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of the
#' Solomon four-group design: A meta-analytic approach. *Psychological Bulletin,
#' 104*(1), 150–154. https://doi.org/10.1037/0033-2909.104.1.150
#'
#' Welch, B. L. (1947). The generalization of "Student's" problem when several
#' different population variances are involved. *Biometrika, 34*(1–2), 28–35.
#' https://doi.org/10.1093/biomet/34.1-2.28
#' @seealso [fit_solomon_glm()], [fit_solomon_ml()], [fit_solomon_classic()],
#'   [fit_solomon_sem()]
#' @examples
#' data(solomon_example)
#' with(
#'   solomon_example,
#'   compare_solomon_methods(
#'     y_post, treat, pretested, y_pre,
#'     methods = c("glm", "ml", "classic")
#'   )
#' )
#' @export
compare_solomon_methods <- function(
    y_post,
    treat,
    pretested,
    y_pre = NULL,
    methods = c("glm", "ml", "classic", "sem"),
    conf_level = 0.95,
    data = NULL
) {
  .solomon_data_args(
    data, c("y_post", "treat", "pretested", "y_pre"),
    environment(), parent.frame()
  )
  .stop_ngroup_unsupported(treat, "compare_solomon_methods")

  methods <- match.arg(methods, several.ok = TRUE)
  .check_conf_level(conf_level)

  treat <- .solomon_indicator(treat, "treat")
  pretested <- .solomon_indicator(pretested, "pretested")
  .solomon_check_lengths(
    y_post = y_post,
    treat = treat,
    pretested = pretested,
    y_pre = y_pre
  )

  if (!is.numeric(y_post)) {
    stop("`y_post` must be a numeric, continuous outcome.", call. = FALSE)
  }

  # The participants in no group, whom every method leaves out: said once,
  # here (issue #213). fit_solomon_ml(), which takes complete data, gets the
  # others, so that the methods compared analyze the same participants.
  missing_assignment <- .missing_assignment(treat, pretested)
  assigned <- !.unassigned(treat, pretested)

  contrast_levels <- c(
    "ATE (avg over pretest)",
    "Pretest x Treatment",
    "Treatment | pretested",
    "Treatment | unpretested"
  )

  rows <- list()
  skipped <- list()

  make_rows <- function(method, adjustment, variance, contrast, effects) {
    # Only the four treatment contrasts are compared; the effects tables of
    # the GLM, ML, and SEM fits also hold the pretest effects (issue #104).
    keep <- rep_len(contrast %in% contrast_levels, NROW(effects))
    effects <- effects[keep, , drop = FALSE]
    contrast <- rep_len(contrast, length(keep))[keep]
    data.frame(
      method = method,
      contrast = contrast,
      estimate = effects$estimate,
      std.error = effects$std.error,
      statistic = effects$statistic,
      df = effects$df,
      p.value = effects$p.value,
      conf.low = effects$conf.low,
      conf.high = effects$conf.high,
      adjustment = adjustment,
      variance = variance,
      stringsAsFactors = FALSE
    )
  }

  try_fit <- function(expr) {
    tryCatch(.assignment_warned(expr), error = function(e) e)
  }

  pretest_adjustment <- "pretest (pretested groups)"

  # ---- Unified GLM ----
  if ("glm" %in% methods) {
    fit <- try_fit(
      fit_solomon_glm(y_post, treat, pretested, y_pre, robust = "HC3", conf_level = conf_level)
    )
    if (inherits(fit, "error")) {
      skipped$glm <- conditionMessage(fit)
    } else {
      rows$glm <- make_rows(
        "Unified GLM (HC3)",
        if (is.null(y_pre)) "none" else pretest_adjustment,
        "common residual variance; HC3 robust",
        fit$effects$contrast,
        fit$effects
      )
    }
  }

  # ---- Maximum likelihood ----
  if ("ml" %in% methods) {
    if (is.null(y_pre)) {
      skipped$ml <- "Maximum likelihood requires pretest scores (`y_pre`)."
    } else {
      ml <- try_fit(
        fit_solomon_ml(y_post[assigned], treat[assigned], pretested[assigned], y_pre[assigned],
                       conf_level = conf_level, inference = "satterthwaite")
      )
      if (inherits(ml, "error")) {
        skipped$ml <- conditionMessage(ml)
      } else {
        rows$ml <- make_rows(
          "Maximum likelihood (Satterthwaite)",
          pretest_adjustment,
          paste(
            "separate residual variances by pretest condition; t with residual df,",
            "or Welch-Satterthwaite df for combined contrasts (Satterthwaite, 1946;",
            "Welch, 1947)"
          ),
          ml$effects$contrast,
          ml$effects
        )
        ml_wald <- try_fit(
          fit_solomon_ml(y_post[assigned], treat[assigned], pretested[assigned], y_pre[assigned],
                         conf_level = conf_level, inference = "wald")
        )
        if (!inherits(ml_wald, "error")) {
          rows$ml_wald <- make_rows(
            "Maximum likelihood (Wald)",
            pretest_adjustment,
            paste(
              "separate residual variances by pretest condition; large-sample Wald",
              "inference (van Engelenburg, 1999)"
            ),
            ml_wald$effects$contrast,
            ml_wald$effects
          )
        }
      }
    }
  }

  # ---- Classic Tests ----
  if ("classic" %in% methods) {
    if (is.null(y_pre)) {
      skipped$classic <- "The classic analysis requires pretest scores (`y_pre`)."
    } else {
      classic <- try_fit(
        fit_solomon_classic(
          y_post, treat, pretested, y_pre,
          stouffer = FALSE,
          conf_level = conf_level
        )
      )
      if (inherits(classic, "error")) {
        skipped$classic <- conditionMessage(classic)
      } else {
        map <- data.frame(
          test = c("D", "A", "B", "C", "E", "F", "H"),
          method = c(
            "Classic Test D", "Classic Test A", "Classic Test B", "Classic Test C",
            "Classic Test E (ANCOVA)", "Classic Test F (gain score)",
            "Classic Test H (posttest-only)"
          ),
          contrast = c(contrast_levels, contrast_levels[3], contrast_levels[3], contrast_levels[4]),
          adjustment = c(
            "none", "none", "none", "none",
            "pretest (pretested groups only)",
            "gain score (pretested groups only)",
            "none (unpretested groups only)"
          ),
          variance = c(
            rep("common residual variance; four-group model", 4),
            "common residual variance; pretested groups",
            "common residual variance; pretested groups",
            "common residual variance; unpretested groups"
          ),
          stringsAsFactors = FALSE
        )
        rows$classic <- do.call(rbind, lapply(seq_len(nrow(map)), function(i) {
          make_rows(
            map$method[i], map$adjustment[i], map$variance[i], map$contrast[i],
            classic$tests[[map$test[i]]]$result
          )
        }))
      }
    }
  }

  # ---- SEM ----
  if ("sem" %in% methods) {
    if (!requireNamespace("lavaan", quietly = TRUE)) {
      skipped$sem <- "The lavaan package is not installed."
    } else {
      sem <- try_fit(fit_solomon_sem(y_post, treat, pretested, conf_level = conf_level))
      if (inherits(sem, "error")) {
        skipped$sem <- conditionMessage(sem)
      } else {
        # The Wald rows come from the same lavaan fit (issue #117).
        rows$sem <- make_rows(
          "SEM mean structure (Satterthwaite)",
          "none",
          paste(
            "separate variances by cell; t with Welch-Satterthwaite df",
            "(Satterthwaite, 1946; Welch, 1947)"
          ),
          sem$effects$contrast,
          sem$effects
        )
        sem_wald <- .sem_effects(sem$fit, conf_level)
        rows$sem_wald <- make_rows(
          "SEM mean structure (Wald)",
          "none",
          "separate variances by cell; lavaan's large-sample Wald inference",
          sem_wald$contrast,
          sem_wald
        )
      }

      if (!is.null(y_pre)) {
        sem_ancova <- try_fit(
          fit_solomon_sem(y_post, treat, pretested, y_pre = y_pre, ancova = TRUE,
                          conf_level = conf_level)
        )
        # The corrections can be refused where the Wald test is not (issue
        # #117). The table then has the Wald row, and the reason for the other.
        if (inherits(sem_ancova, "solomonR_sem_satterthwaite_error")) {
          skipped$sem_ancova <- paste(
            conditionMessage(sem_ancova), "The table has that test, `SEM ANCOVA (Wald)`."
          )
          sem_ancova <- try_fit(
            fit_solomon_sem(y_post, treat, pretested, y_pre = y_pre, ancova = TRUE,
                            conf_level = conf_level, inference = "wald")
          )
        }
        if (inherits(sem_ancova, "error")) {
          skipped$sem_ancova <- conditionMessage(sem_ancova)
        } else {
          if (identical(sem_ancova$inference, "satterthwaite")) {
            rows$sem_ancova <- make_rows(
              "SEM ANCOVA (Satterthwaite)",
              "pretest (pretested groups only)",
              paste(
                "separate variances by treatment group; t with the small-sample",
                "corrections of Ozenne et al. (2020)"
              ),
              sem_ancova$effects$contrast,
              sem_ancova$effects
            )
          }
          sem_ancova_wald <- .sem_effects(sem_ancova$fit, conf_level)
          rows$sem_ancova_wald <- make_rows(
            "SEM ANCOVA (Wald)",
            "pretest (pretested groups only)",
            "separate variances by treatment group; lavaan's large-sample Wald inference",
            sem_ancova_wald$contrast,
            sem_ancova_wald
          )
        }
      }
    }
  }

  # With every requested method skipped, the table has its columns and no
  # rows, so that `results` is a table in every result and tidy() returns it.
  results <- if (length(rows)) {
    do.call(rbind, rows)
  } else {
    data.frame(
      method = character(), contrast = character(), estimate = numeric(),
      std.error = numeric(), statistic = numeric(), df = numeric(),
      p.value = numeric(), conf.low = numeric(), conf.high = numeric(),
      adjustment = character(), variance = character(), reference = character(),
      stringsAsFactors = FALSE
    )
  }

  if (nrow(results)) {
    results$reference <- ifelse(
      is.finite(results$df),
      paste0("t(", .df_fmt(results$df), ")"),
      "normal"
    )
    # The columns of an effects table (issue #110), indexed by the method,
    # and then the description of each method.
    results <- results[order(match(results$contrast, contrast_levels)), ]
    results <- .effects_table(results, keys = "method")
  }

  estimands <- data.frame(
    contrast = contrast_levels,
    definition = c(
      "Equal-weighted average of the treatment effects among pretested and unpretested participants.",
      "Treatment effect among pretested participants minus the treatment effect among unpretested participants (sensitization).",
      "Difference in mean posttest scores, treatment minus control, among pretested participants.",
      "Difference in mean posttest scores, treatment minus control, among unpretested participants."
    ),
    stringsAsFactors = FALSE
  )

  not_compared <- data.frame(
    analysis = c(
      "perm_solomon()",
      "Test I (Walton Braver & Braver, 1988)",
      "fit_solomon_sem_latent()",
      "Hedges' g (fit_solomon_classic())"
    ),
    reason = c(
      "A randomization test of no treatment effect; it gives no interval for the contrast.",
      "Combines one-tailed p-values from two tests; it does not estimate a contrast.",
      "Estimates contrasts on a latent-variable scale, not the observed posttest scale.",
      "A standardized mean difference, not a raw-scale contrast."
    ),
    stringsAsFactors = FALSE
  )

  skipped <- if (length(skipped)) {
    data.frame(method = names(skipped), reason = unlist(skipped, use.names = FALSE),
               stringsAsFactors = FALSE)
  } else {
    data.frame(method = character(), reason = character(), stringsAsFactors = FALSE)
  }

  structure(
    list(
      results = results,
      estimands = estimands,
      not_compared = not_compared,
      skipped = skipped,
      # At the top level, as in every result with a table of contrasts
      # (issue #110), and still in the settings.
      conf_level = conf_level,
      n_missing_assignment = missing_assignment,
      settings = list(methods = methods, conf_level = conf_level,
                      pretest_supplied = !is.null(y_pre))
    ),
    class = "solomon_comparison"
  )
}


#' @export
print.solomon_comparison <- function(x, digits = 3, ...) {

  level <- format(100 * x$settings$conf_level)

  cat("Solomon method comparison (continuous posttest; treatment minus control)\n")
  cat(.wrap_lines(paste(
    "All rows target the same population contrasts; they differ in pretest",
    "adjustment, variance assumptions, and reference distributions, which",
    "affect precision rather than the target."
  )), "\n", sep = "")

  # NROW() is 0 for a table with no rows and for the NULL that versions
  # before 1.0.0 stored when every method was skipped.
  if (NROW(x$results)) {
    for (contrast in unique(x$results$contrast)) {
      r <- x$results[x$results$contrast == contrast, ]
      table <- data.frame(
        Method = r$method,
        Estimate = sprintf("%.*f", digits, r$estimate),
        CI = sprintf("[%.*f, %.*f]", digits, r$conf.low, digits, r$conf.high),
        Reference = r$reference,
        p = p_fmt(r$p.value),
        stringsAsFactors = FALSE
      )
      names(table)[names(table) == "CI"] <- paste0(level, "% CI")
      cat("\n", contrast, "\n", sep = "")
      print(table, row.names = FALSE, right = FALSE)
    }

    method_notes <- unique(x$results[, c("method", "adjustment", "variance")])
    cat("\nMethods:\n")
    for (i in seq_len(nrow(method_notes))) {
      cat(
        .wrap_lines(
          paste0(
            "- ", method_notes$method[i], ": adjustment = ",
            method_notes$adjustment[i], "; ", method_notes$variance[i], "."
          ),
          exdent = 2
        ),
        "\n",
        sep = ""
      )
    }
  }

  if (nrow(x$skipped)) {
    cat("\nSkipped:\n")
    for (i in seq_len(nrow(x$skipped))) {
      cat(.wrap_lines(paste0("- ", x$skipped$method[i], ": ", x$skipped$reason[i]), exdent = 2), "\n", sep = "")
    }
  }

  .missing_assignment_output(x)

  cat("\nNot compared:\n")
  for (i in seq_len(nrow(x$not_compared))) {
    cat(.wrap_lines(paste0("- ", x$not_compared$analysis[i], ": ", x$not_compared$reason[i]), exdent = 2), "\n", sep = "")
  }

  invisible(x)
}
