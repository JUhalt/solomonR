# APA 7 results text with method-specific references (issue #52).

# ---- Reference registry ---------------------------------------------------------
#
# The references each exported analysis function rests on, as keys of
# .solomon_reference_text. report_solomon() cites these, plus the
# option-specific references of a particular fit. A unit test checks that
# every exported analysis function is registered here. fit_solomon_glm() has
# no core reference: Newman et al. (1990), whose model it fits when a pretest
# is supplied, is cited with the pretest adjustment (.glm_method_phrases()).
.solomon_function_refs <- list(
  fit_solomon_glm = character(0),
  fit_solomon_ml = "vanengelenburg1999",
  marginal_solomon = c("localio2007", "daniel2021"),
  perm_solomon = "phipson2010",
  equivalence_solomon = c("schuirmann1987", "lakens2017", "lakens2018"),
  fit_solomon_classic = "waltonbraver1988",
  fit_solomon_1949 = c("solomon1949", "campbell1966"),
  fisher_solomon = c("elkarkri2025b", "gelman2006"),
  stouffer_solomon = c("stouffer1949", "waltonbraver1988"),
  fit_solomon_sem = "rosseel2012",
  fit_solomon_sem_latent = c("rosseel2012", "meredith1993", "vandenberg2000"),
  invariance_solomon = c("rosseel2012", "meredith1993", "vandenberg2000", "satorra2001",
                         "chen2007"),
  solomon_from_summary = "waltonbraver1988",
  solomon_effect_sizes = c("morris2008", "hedges1981"),
  baseline_solomon = c("cumming2001", "kelley2007"),
  fit_solomon_mi = c("carpenter2023", "vanbuuren2018", "cro2019"),
  tipping_point_solomon = c("white2011", "little2012", "carpenter2023"),
  fit_solomon_mmrm = c("mallinckrodt2008", "laird1982", "sabanesbove2026"),
  fit_solomon_steyn = c("steyn2009", "waltonbraver1988", "scheffe1953")
)

# ---- What report_solomon() leaves out ----------------------------------------------
#
# Exported analysis functions whose results report_solomon() does not report,
# each with the reason (issue #111). ?report_solomon and the article "How to
# Cite solomonR and the Methods It Implements" list them, and a unit test
# checks that the result of every other analysis function has a handler in
# .report_handlers.
.report_exclusions <- c(
  stouffer_solomon = paste(
    "It combines the z statistics of tests computed elsewhere. Test I of the",
    "historical sequence, which is that combination, is reported with",
    "`fit_solomon_classic()`."
  ),
  solomon_effect_sizes = paste(
    "It computes effect sizes and their sampling variances to be combined in a",
    "meta-analysis of several studies, not the results of one study."
  )
)

# ---- Formatting helpers -----------------------------------------------------------

.apa_num <- function(x, digits) {
  out <- formatC(x, format = "f", digits = digits)
  sub("^-(0\\.?0*)$", "\\1", out)
}

# A number that cannot exceed 1 in absolute value, without the leading zero
# (APA 7): fit indexes and their changes. Three decimals by default, the
# precision of Chen's (2007) cutoffs for the change in fit.
.apa_unit <- function(x, digits = 3) {
  out <- formatC(x, format = "f", digits = digits)
  out <- sub("^(-?)0\\.", "\\1.", out)
  sub("^-(\\.0+)$", "\\1", out)
}

.apa_p <- function(p, md) {
  sym <- if (md) "*p*" else "p"
  if (is.na(p)) return(paste(sym, "= NA"))
  if (p < .001) return(paste(sym, "< .001"))
  paste(sym, "=", sub("^0", "", sprintf("%.3f", p)))
}

.apa_df <- function(df) {
  if (abs(df - round(df)) < 1e-8) format(round(df)) else sprintf("%.1f", df)
}

.apa_stat <- function(statistic, df, md, name = NULL, digits = 2) {
  if (is.null(name)) name <- if (is.finite(df)) "t" else "z"
  sym <- if (md) paste0("*", name, "*") else name
  if (name == "z" || !is.finite(df)) {
    sprintf("%s = %s", sym, .apa_num(statistic, digits))
  } else {
    sprintf("%s(%s) = %s", sym, .apa_df(df), .apa_num(statistic, digits))
  }
}

# An omnibus test: F(df1, df2) = x, or the chi-square statistic with df1
# degrees of freedom when `reference` is "chisq" (fixed dispersion).
.apa_omnibus <- function(statistic, df1, df2, reference, md, digits = 2) {
  if (identical(reference, "chisq")) {
    # Greek chi and a superscript two, as \u escapes (R code must be ASCII).
    sym <- if (md) "*\u03c7*\u00b2" else "\u03c7\u00b2"
    sprintf("%s(%s) = %s", sym, .apa_df(df1), .apa_num(statistic, digits))
  } else {
    sym <- if (md) "*F*" else "F"
    sprintf("%s(%s, %s) = %s", sym, .apa_df(df1), .apa_df(df2), .apa_num(statistic, digits))
  }
}

# Whole numbers below 10 as words, as APA style asks; larger ones as numerals.
.number_word <- function(n) {
  words <- c("one", "two", "three", "four", "five", "six", "seven", "eight", "nine")
  if (n >= 1 && n <= 9 && n == round(n)) words[n] else format(n)
}

.apa_ci <- function(lo, hi, level, digits) {
  sprintf("%s%% CI [%s, %s]", format(100 * level), .apa_num(lo, digits), .apa_num(hi, digits))
}

# Whether a row of an effects table has an estimate but no interval and no
# p-value (column `p`), as when its HC3 standard error is undefined because
# it depends on a participant whose leverage is 1 (issue #173). The report
# then gives the estimate with .no_inference_phrase in place of "CI [NA,
# NA], p = NA".
.no_inference <- function(r, p = "p.value") {
  values <- list(r$estimate, r$conf.low, r$conf.high, r[[p]])
  if (any(lengths(values) != 1L)) return(FALSE)
  is.finite(values[[1]]) && all(is.na(unlist(values[-1])))
}
.no_inference_phrase <- " (no interval or test is available)"

.capitalize <- function(x) paste0(toupper(substr(x, 1, 1)), substring(x, 2))

.contrast_phrase <- function(contrast) {
  phrase <- c(
    "ATE (avg over pretest)" = "the average treatment effect across pretest conditions",
    "Pretest x Treatment" = "the Pretest x Treatment interaction (pretest sensitization)",
    "Treatment | pretested" = "the treatment effect among pretested participants",
    "Treatment | unpretested" = "the treatment effect among unpretested participants",
    "Pretest effect | control" = "the pretest effect among control participants (pretested compared with unpretested)",
    "Pretest effect | treated" = "the pretest effect among treated participants (pretested compared with unpretested)",
    "Pretest main effect" = "the pretest main effect (pretested compared with unpretested participants, averaged over treatment and control)"
  )
  out <- phrase[contrast]
  ifelse(is.na(out), contrast, out)
}

# One sentence for the pretest effects of a four-group fit (issue #104): the
# rows "Pretest effect | control", "Pretest effect | treated", and "Pretest
# main effect" of `eff`. `center` is the mean pretest at which the pretested
# groups were compared (NA without a pretest covariate), and `pretest_center`
# names it (issue #135): the default, "analyzed", keeps the wording of
# earlier versions. `ratio` words the comparison for ratio scales. Returns
# character(0) when `eff` has no pretest effects.
.pretest_sentence <- function(eff, level, digits, md, center = NA_real_, ratio = FALSE,
                              prefix = "", pretest_center = NULL) {
  rows <- eff[match(.solomon_pretest_order, eff$contrast), , drop = FALSE]
  if (anyNA(rows$contrast)) return(character(0))
  part <- function(i, where = NULL) .effect_clause(rows[i, ], level, digits, md, where = where)
  versus <- if (ratio) {
    "pretested relative to unpretested participants"
  } else {
    "pretested minus unpretested participants"
  }
  at <- .pretest_at_phrase(center, digits, pretest_center)
  sprintf(
    "%s (%s%s) was %s, and %s; their average, the pretest main effect, was %s.",
    if (nzchar(prefix)) prefix else "The pretest effect", versus, at,
    part(1, "among control participants"), part(2, "among treated participants"), part(3)
  )
}

# "estimate where, CI, test, p" for one row of an effects table; `where`
# follows the estimate, as in "3.42 among control participants", `p` names
# the p-value column, and `p_label` follows it, as in "Holm-adjusted". A
# row without an interval or a p-value gives the estimate alone
# (.no_inference()).
.effect_clause <- function(r, level, digits, md, p = "p.value", p_label = NULL, where = NULL) {
  if (.no_inference(r, p)) {
    return(paste0(.apa_num(r$estimate, digits), if (!is.null(where)) paste0(" ", where),
                  .no_inference_phrase))
  }
  test <- if (!is.null(r$statistic) && is.finite(r$statistic)) {
    df <- if (!is.null(r$df)) r$df else Inf
    paste0(.apa_stat(r$statistic, df, md, NULL, digits), ", ")
  } else {
    ""
  }
  paste0(.apa_num(r$estimate, digits), if (!is.null(where)) paste0(" ", where), ", ",
         .apa_ci(r$conf.low, r$conf.high, level, digits), ", ", test, .apa_p(r[[p]], md),
         if (!is.null(p_label)) paste0(", ", p_label))
}

# Where the pretest effects of a report were evaluated, as in ", at the
# pretested participants' mean pretest score of 3.13": `center` is the mean
# (NA without a pretest covariate, giving ""), and `pretest_center` the
# center (issue #135; NULL for fits made before it, worded as the default).
.pretest_at_phrase <- function(center, digits, pretest_center = NULL) {
  if (!is.finite(center)) return("")
  if (identical(pretest_center, "observed")) {
    return(sprintf(", at the mean of every observed pretest score among the pretested participants, %s",
                   .apa_num(center, digits)))
  }
  sprintf(", at the pretested participants' mean pretest score of %s", .apa_num(center, digits))
}

# Treatment-contrast sentences followed by the pretest-effect sentence, for
# the effects table of a four-group fit.
.four_group_sentences <- function(eff, level, digits, md, center = NA_real_, ratio = FALSE,
                                  pretest_center = NULL) {
  treatment <- eff[!eff$contrast %in% .solomon_pretest_order, , drop = FALSE]
  c(.contrast_sentences(treatment, level, digits, md),
    .pretest_sentence(eff, level, digits, md, center, ratio, pretest_center = pretest_center))
}

# Who a comparison of a design with several treatments compares. A
# comparison of one condition with another (weights +1 and -1) reads "RP
# relative to Control"; any other set of weights is named, as in "the
# comparison Lecture". Without weights, a name of the form "A vs B" is read
# as A relative to B.
.comparison_clause <- function(comparison, weights = NULL) {
  if (!is.null(weights)) {
    plus <- names(weights)[weights == 1]
    minus <- names(weights)[weights == -1]
    if (length(plus) == 1L && length(minus) == 1L && sum(weights != 0) == 2L) {
      return(paste(plus, "relative to", minus))
    }
    return(paste("the comparison", comparison))
  }
  parts <- regmatches(comparison, regexec("^(.+?) vs (.+)$", comparison))[[1]]
  if (length(parts) == 3L) paste(parts[2], "relative to", parts[3]) else paste("the comparison", comparison)
}

# The nonzero weights of a comparison, as "RP = 0.5, GS = 0.5, Control = -1":
# the treatments first, then the control. `conditions` lists the control
# first.
.weights_phrase <- function(weights, conditions) {
  conditions <- as.character(conditions)
  v <- weights[c(conditions[-1], conditions[1])]
  v <- v[v != 0]
  paste(sprintf("%s = %s", names(v), trimws(formatC(v, digits = 3, format = "fg"))),
        collapse = ", ")
}

# .contrast_phrase() for one comparison of a design with several
# treatments. The phrases keep the words "treatment effect", which
# .nonrandom_wording() rewrites for nonrandomized designs.
.ngroup_contrast_phrase <- function(contrast, comparison, weights = NULL) {
  # The pretest effects are by condition: `comparison` names the condition.
  if (contrast %in% .solomon_pretest_order[1:2]) {
    return(sprintf("the pretest effect in the %s condition (pretested compared with unpretested)",
                   comparison))
  }
  if (identical(contrast, .solomon_pretest_order[3])) {
    return(paste("the pretest main effect (pretested compared with unpretested participants,",
                 "averaged over the conditions)"))
  }
  who <- .comparison_clause(comparison, weights)
  of <- if (startsWith(who, "the comparison")) paste("for", who) else paste("of", who)
  phrase <- switch(
    contrast,
    "ATE (avg over pretest)" = sprintf("the average treatment effect %s across pretest conditions", of),
    "Pretest x Treatment" = sprintf("the Pretest x Treatment interaction (pretest sensitization) for %s", who),
    "Treatment | pretested" = sprintf("the treatment effect %s among pretested participants", of),
    "Treatment | unpretested" = sprintf("the treatment effect %s among unpretested participants", of),
    sprintf("%s for %s", contrast, who)
  )
  phrase
}

# One sentence per contrast: estimate, interval, test.
.contrast_sentences <- function(eff, level, digits, md, stat_name = NULL, scale = "") {
  vapply(seq_len(nrow(eff)), function(i) {
    e <- eff[i, ]
    if (.no_inference(e)) {
      return(sprintf("%s was %s%s%s.", .capitalize(.contrast_phrase(e$contrast)),
                     .apa_num(e$estimate, digits), scale, .no_inference_phrase))
    }
    test <- if (!is.null(e$statistic) && is.finite(e$statistic)) {
      df <- if (!is.null(e$df)) e$df else Inf
      paste0(.apa_stat(e$statistic, df, md, stat_name, digits), ", ")
    } else {
      ""
    }
    sprintf("%s was %s%s, %s, %s%s.",
            .capitalize(.contrast_phrase(e$contrast)), .apa_num(e$estimate, digits), scale,
            .apa_ci(e$conf.low, e$conf.high, level, digits), test, .apa_p(e$p.value, md))
  }, "")
}

# Cell sizes in the order pretested treated, pretested control, unpretested
# treated, unpretested control.
#
# With `conditions` (the control first, then the treatments), `treat` holds
# each participant's condition and the 2(k + 1) counts follow the order of
# .solomon_cells(conditions): the pretested treatments, the pretested
# control, the unpretested treatments, and the unpretested control.
.cell_counts <- function(treat, pretested, conditions = NULL) {
  keep <- !is.na(treat) & !is.na(pretested)
  treat <- treat[keep]
  pretested <- pretested[keep]
  if (!is.null(conditions)) {
    cells <- .solomon_cells(conditions)
    treat <- as.character(treat)
    return(vapply(seq_len(nrow(cells)), function(i) {
      sum(treat == cells$treat[i] & pretested == cells$pretested[i])
    }, integer(1)))
  }
  # A treatment with more than two conditions would give zero counts below.
  if (!all(treat %in% c(0, 1))) {
    stop(
      "The four-group cell counts need a 0/1 treatment indicator; `treat` has the values ",
      paste(utils::head(unique(as.character(treat)), 5L), collapse = ", "), ".",
      call. = FALSE
    )
  }
  c(sum(treat == 1 & pretested == 1), sum(treat == 0 & pretested == 1),
    sum(treat == 1 & pretested == 0), sum(treat == 0 & pretested == 0))
}

# ---- Per-class reporting -----------------------------------------------------------

.report_parts <- function(fit, digits, md) {
  cls <- intersect(class(fit), names(.report_handlers))
  if (!length(cls)) {
    stop("report_solomon() does not support objects of class ",
         paste(class(fit), collapse = "/"), ". See ?report_solomon for the analyses it ",
         "reports and the results it leaves out on purpose.", call. = FALSE)
  }
  parts <- .report_handlers[[cls[1]]](fit, digits, md)
  # The numbers analyzed in the design statement come from the cell table that
  # the figures of the data read (row U1 of issue #198). For an MMRM they
  # differ from the handler's, which counts everyone in the data: a
  # participant without a posttest at any occasion is not analyzed
  # (?fit_solomon_mmrm). A result without a table keeps the handler's counts,
  # if it has any.
  if (!is.null(parts$cells)) {
    counted <- .solomon_cell_table(fit, adjusted = FALSE)$n_analyzed
    if (!is.null(counted)) parts$cells <- counted
  }
  parts
}

# The phrases that describe a fit_solomon_glm() model (the model, the
# pretest adjustment, the offset, the covariance estimator, and the scale of
# the contrasts) and the references they cite. Shared by the four-group and
# the N-group reports. Whether the fit has a pretest is asked of the fit
# (.has_pretest_column(); issue #174).
.glm_method_phrases <- function(fit) {
  fam <- fit$family$family
  link <- fit$family$link
  pre <- .has_pretest_column(fit, fit$data)
  exposure <- "log_exposure" %in% names(fit$data)
  refs <- character(0)

  model <- if (startsWith(fam, "Negative Binomial")) {
    refs <- c(refs, "venables2002", "cameron2013")
    "a negative-binomial (NB2) regression fitted by maximum likelihood (Venables & Ripley, 2002; Cameron & Trivedi, 2013)"
  } else if (fam == "poisson" && identical(link, "log")) {
    refs <- c(refs, "cameron2013")
    "a Poisson regression (Cameron & Trivedi, 2013)"
  } else if (fam == "binomial" && identical(link, "logit")) {
    "a logistic regression"
  } else if (fam == "gaussian" && identical(link, "identity")) {
    "a linear model"
  } else {
    name <- switch(fam, gaussian = "Gaussian", poisson = "Poisson", quasipoisson = "quasi-Poisson",
                   quasibinomial = "quasi-binomial", inverse.gaussian = "inverse Gaussian",
                   Gamma = "gamma", fam)
    sprintf("a generalized linear model with the %s family and the %s link", name, link)
  }
  # The scale of the contrasts (issue #114).
  scale_name <- .contrast_scale(fit$family)
  scale <- switch(
    scale_name,
    "outcome units" = "",
    "log odds ratio" = " Contrasts are on the log-odds scale (log odds ratios).",
    "log rate ratio" = " Contrasts are log rate ratios.",
    "log risk ratio" = " Contrasts are log risk ratios.",
    "log ratio of means" = " Contrasts are log ratios of means.",
    sprintf(" Contrasts are on the %s scale.", scale_name)
  )
  # On a link other than the identity, the pretest effects compare a fitted
  # mean at the mean pretest with a marginal mean (issue #104). That gap
  # needs no source; Daniel et al. (2021) are cited for the standardization
  # that estimates marginal effects.
  pretest_caution <- if (pre && !identical(link, "identity")) {
    sprintf(paste0(
      "On the %s scale, with the pretest as a covariate, the pretest effects compare ",
      "pretested participants at the mean pretest score with unpretested participants ",
      "as a whole, so they are not marginal pretest effects; marginal effects can be ",
      "estimated from standardized predictions (Daniel et al., 2021)."
    ), if (identical(link, "logit")) "log-odds" else paste(link, "link"))
  }

  covariance <- switch(
    fit$robust,
    HC3 = {
      refs <- c(refs, "mackinnon1985", "long2000")
      "HC3 heteroskedasticity-consistent standard errors (MacKinnon & White, 1985; Long & Ervin, 2000)"
    },
    CR2 = {
      refs <- c(refs, "bell2002", "pustejovsky2018")
      "CR2 cluster-robust standard errors with Satterthwaite degrees of freedom (Bell & McCaffrey, 2002; Pustejovsky & Tipton, 2018)"
    },
    "model-based standard errors"
  )
  covariates <- .covariate_names(fit$data, .fit_covariates(fit))
  covariate_text <- if (length(covariates)) {
    paste(if (length(covariates) == 1L) "the covariate" else "the covariates",
          .series_and(covariates))
  }
  adjust <- if (pre) {
    refs <- c(refs, "lin2013", "newman1990")
    paste0(", adjusting for the pretest score among pretested participants (Lin, 2013; ",
           "Newman et al., 1990)", if (length(covariates)) paste(" and for", covariate_text))
  } else if (length(covariates)) {
    paste(", adjusting for", covariate_text)
  } else {
    ""
  }
  if (pre && !identical(link, "identity")) refs <- c(refs, "daniel2021")

  list(
    model = model,
    adjust = adjust,
    exposure = if (exposure) " and the log of exposure as an offset" else "",
    covariance = covariance,
    scale = scale,
    pretest_caution = pretest_caution,
    # An omnibus test whose covariance matrix is singular lacks a statistic
    # for another reason than leverage (.omnibus_singular()).
    leverage = .hc3_leverage_sentence(
      fit$hc3_leverage, fit$effects,
      if (!is.null(fit$omnibus)) fit$omnibus[!.omnibus_singular(fit$omnibus), , drop = FALSE],
      .reported_other_center(fit), unadjusted = .unadjusted_inference_kept(fit)
    ),
    refs = refs
  )
}

# The names of the covariates of a fit of fit_solomon_glm(), one or several
# treatments: the columns of its data that are not the design's
# (.design_names()). In a fit with several treatments the treatment
# indicators and `condition` are the design's too, and a column `pre_obs`
# is a covariate in a fit without a pretest (.has_pretest_column()).
.fit_covariates <- function(fit) {
  design <- c(.design_names(fit), .missing_pretest_column,
              if (inherits(fit, "solomon_ngroup")) {
                c("condition", stats::na.omit(fit$conditions$term))
              })
  if (!.has_pretest_column(fit, fit$data)) design <- setdiff(design, "pre_obs")
  setdiff(names(fit$data), design)
}

# The names of the covariates in the columns `columns` of `data`, as the
# data name them. A matrix with several columns holds several covariates,
# named as glm() names their coefficients, so that a fit names them alike
# whether the matrix was given by its name or by its bare name.
.covariate_names <- function(data, columns) {
  as.character(unlist(lapply(columns, function(name) {
    x <- data[[name]]
    if (!is.matrix(x) || ncol(x) == 1L) return(name)
    paste0(name, if (is.null(colnames(x))) seq_len(ncol(x)) else colnames(x))
  })))
}

# The method's sentence on participants whose leverage is 1 under HC3
# (issue #173), from their row numbers `rows`: the estimates that depend on
# them have no HC3 standard error and are reported alone. NULL when there
# are none, or when none of the tables the report gives (`...`) has such an
# estimate (.lacks_inference()), as when only a covariate's coefficient,
# which the report does not give, depends on them. `unadjusted` is the
# sentence on the estimates of the model without the pretest
# (.unadjusted_inference_kept()), or NULL.
.hc3_leverage_sentence <- function(rows, ..., unadjusted = NULL) {
  if (!length(rows) || !any(vapply(list(...), .lacks_inference, logical(1)))) return(NULL)
  paste(c(sprintf(paste0(
    "HC3 standard errors are undefined for the estimates that depend on %s %s, ",
    "whose leverage is 1 (the model fits %s exactly), so those estimates are ",
    "reported without an interval or test."
  ), if (length(rows) == 1L) "participant" else "participants", .series_and(rows),
  if (length(rows) == 1L) "that participant" else "each of them"), unadjusted), collapse = " ")
}

# The sentence of a report whose fit has participants at leverage 1 on the
# Pretest x Treatment of the model without the pretest (issue #143), which
# the report gives as the primary contrast or beside it, and which keeps
# its inference when that model does not fit such a participant exactly.
# NULL when an estimate lacks it, and where the report does not give them.
.unadjusted_inference_kept <- function(fit) {
  sc <- fit$sensitization_check
  if (is.null(sc) || !sc$link %in% c("identity", "log")) return(NULL)
  e <- sc$estimates[sc$estimates$analysis == "unadjusted", , drop = FALSE]
  if (!all(is.finite(e$std.error))) return(NULL)
  one <- nrow(e) == 1L
  omnibus <- !is.null(fit$omnibus) && .unadjusted_primary(fit)
  sprintf(paste("The Pretest x Treatment interaction%s unadjusted for the pretest%s %s from the",
                "model without the pretest and %s reported with %s."),
          if (one) "" else "s",
          if (omnibus) " and the omnibus test of the Pretest x Condition interaction" else "",
          if (one && !omnibus) "comes" else "come", if (one && !omnibus) "is" else "are",
          if (one) "its interval and test" else "their intervals and tests")
}

# Whether the table `tab` that a report gives has an estimate without a
# standard error, or, for a table of tests, a test without a statistic.
.lacks_inference <- function(tab) {
  if (!is.data.frame(tab) || !nrow(tab)) return(FALSE)
  if (all(c("estimate", "std.error") %in% names(tab))) {
    return(any(is.finite(tab$estimate) & is.na(tab$std.error)))
  }
  "statistic" %in% names(tab) && any(is.na(tab$statistic))
}

# The pretest effects at both centers that a report gives (issue #135):
# NULL when the centers do not differ, or when a note says why the other
# center has no standard errors.
.reported_other_center <- function(fit) {
  s <- fit$pretest_sensitivity
  if (is.null(s) || !isTRUE(s$differ) || !is.null(s$note)) return(NULL)
  s$effects
}

# The rows of a fit_solomon_glm() data frame that entered the model.
.glm_rows_used <- function(fit) {
  used <- rep(TRUE, nrow(fit$data))
  if (!is.null(fit$model$na.action)) used[fit$model$na.action] <- FALSE
  used
}

.report_glm <- function(fit, digits, md) {
  p <- .glm_method_phrases(fit)

  method <- sprintf(
    "Posttest outcomes were analyzed with %s containing treatment, pretesting, and their interaction%s%s, with %s.%s",
    p$model, p$adjust, p$exposure, p$covariance, p$scale
  )
  # With `sensitization_contrast = "unadjusted"`, the Pretest x Treatment
  # that the results give first comes from the model without the pretest
  # (issue #143).
  method <- paste(c(method, p$leverage,
                    .report_sensitization_method(fit$sensitization_check)), collapse = " ")

  used <- .glm_rows_used(fit)

  # When the indicator of a missing pretest separates the outcome, the
  # pretest effects are infinite on the model's scale (issue #142): their
  # sentence, and the sentences on the two centers, are left out, and the
  # sentences on the participants without a pretest say so.
  separated <- .pretest_effects_separated(fit)
  effects <- if (separated) {
    fit$effects[!fit$effects$contrast %in% .solomon_pretest_order, , drop = FALSE]
  } else {
    fit$effects
  }

  sc <- fit$sensitization_check
  # Pretest x Treatment adjusted and unadjusted for the pretest (issue
  # #143).
  sensitization <- .report_sensitization_sentences(sc, fit$conf_level, digits, md,
                                                   dropped = .n_dropped_for_pretest(fit))
  list(
    method = method,
    results = c(
      .four_group_sentences(effects, fit$conf_level, digits, md, .null_na(fit$pretest_mean),
                            pretest_center = fit$pretest_center),
      sensitization,
      p$pretest_caution,
      # The two pretest centers and the attrition, when posttests are
      # missing (issue #135).
      if (!separated) .four_group_center_sentences(fit, digits, md),
      .attrition_sentences(.fit_attrition(fit), is.finite(.null_na(fit$pretest_mean)),
                           differ = isTRUE(fit$pretest_sensitivity$differ)),
      # The pretested participants without a pretest (issue #142).
      .fit_missing_pretest_sentences(fit, digits, md)
    ),
    table = .report_sensitization_table(fit$effects, sc),
    refs = c(p$refs, .missing_pretest_refs(fit), .missing_covariate_refs(fit),
             .report_sensitization_refs(sc, sensitization)),
    cells = .cell_counts(fit$data$treat[used], fit$data$pretested[used]),
    # The participants left out for a missing covariate (issue #193) or a
    # missing exposure (issue #206).
    left_out = c(.missing_covariate_sentence(fit), .missing_exposure_sentence(fit))
  )
}

# The design of a study with several treatments, for the design statement:
# the group labels in the order of .solomon_cells(conditions) and the
# sentence naming the design. `conditions` lists the control first.
.ngroup_design_parts <- function(conditions) {
  conditions <- as.character(conditions)
  control <- conditions[1]
  treatments <- conditions[-1]
  k <- length(treatments)
  cells <- .solomon_cells(conditions)
  list(
    groups = paste(ifelse(cells$pretested == 1L, "pretested", "unpretested"), cells$treat),
    design_text = sprintf(paste0(
      "The design was a Solomon N-group design, the extension of the four-group design ",
      "(Solomon, 1949) to several treatments (Steyn, 2009): %s treatment%s (%s) and a ",
      "control (%s), each with and without a pretest, giving %s groups"
    ), .number_word(k), if (k == 1L) "" else "s", .series_and(treatments), control,
    .number_word(2L * (k + 1L))),
    refs = "steyn2009"
  )
}

# The multiplicity statement of a design with several treatments: nothing
# for one comparison; otherwise whether, and how, the p-values of each
# contrast were adjusted across the `n_comp` comparisons. Returns the
# sentence, its references, and whether the p-values were adjusted.
.ngroup_multiplicity <- function(n_comp, adjust) {
  if (n_comp == 1L) {
    return(list(text = character(0), refs = character(0), adjusted = FALSE))
  }
  if (identical(adjust, "none")) {
    return(list(
      text = "The p-values and confidence intervals were not adjusted for multiple comparisons.",
      refs = character(0), adjusted = FALSE
    ))
  }
  list(
    text = sprintf(paste0(
      "Within each contrast, the p-values of the %s comparisons were adjusted with %s; ",
      "the confidence intervals were not adjusted."
    ), .number_word(n_comp), switch(
      adjust,
      holm = "Holm's (1979) procedure",
      bonferroni = "the Bonferroni procedure (see Holm, 1979)"
    )),
    refs = "holm1979",
    adjusted = TRUE
  )
}

# One results paragraph per comparison of a design with several treatments:
# each Solomon contrast with its estimate, confidence interval, test, and
# p-value, the adjusted p-value (labeled) when `adjusted`. `weights` holds
# one row of condition weights per comparison, or is NULL when every
# comparison is named "A vs B". The pretest effects are reported separately.
.ngroup_comparison_paragraphs <- function(effects, comparisons, weights, adjusted, adjust,
                                          conf_level, digits, md) {
  label <- if (adjusted) {
    switch(adjust, holm = "Holm-adjusted", bonferroni = "Bonferroni-adjusted")
  }
  vapply(comparisons, function(cmp) {
    rows <- effects[effects$comparison == cmp &
                      effects$contrast %in% .solomon_contrast_order, , drop = FALSE]
    w <- if (is.null(weights)) NULL else weights[cmp, ]
    sentences <- vapply(seq_len(nrow(rows)), function(i) {
      r <- rows[i, ]
      if (.no_inference(r)) {
        return(sprintf("%s was %s%s.", .capitalize(.ngroup_contrast_phrase(r$contrast, cmp, w)),
                       .apa_num(r$estimate, digits), .no_inference_phrase))
      }
      p_text <- if (adjusted) {
        paste0(.apa_p(r$p.adjusted, md), ", ", label)
      } else {
        .apa_p(r$p.value, md)
      }
      sprintf("%s was %s, %s, %s, %s.",
              .capitalize(.ngroup_contrast_phrase(r$contrast, cmp, w)),
              .apa_num(r$estimate, digits),
              .apa_ci(r$conf.low, r$conf.high, conf_level, digits),
              .apa_stat(r$statistic, r$df, md, NULL, digits), p_text)
    }, "")
    paste(sentences, collapse = " ")
  }, "", USE.NAMES = FALSE)
}

# Report for a design with several treatments (class solomon_ngroup).
.report_ngroup <- function(fit, digits, md) {
  p <- .glm_method_phrases(fit)
  conditions <- fit$conditions$condition[order(fit$conditions$role != "control")]
  control <- conditions[1]
  treatments <- conditions[-1]
  design <- .ngroup_design_parts(conditions)
  refs <- c(p$refs, design$refs)
  w <- fit$weights
  comparisons <- rownames(w)
  n_comp <- length(comparisons)
  om <- fit$omnibus

  # The comparisons: each treatment against the control, every pair of
  # conditions, or weights the user gave.
  known <- function(type) {
    ref <- .ngroup_weights(type, control, treatments)
    identical(dim(ref), dim(w)) && identical(rownames(ref), comparisons) &&
      isTRUE(all.equal(unname(ref), unname(w[, colnames(ref), drop = FALSE])))
  }
  compared <- if (known("control")) {
    sprintf("Each treatment was compared with the control (%s)", .series_and(comparisons))
  } else if (known("pairwise")) {
    sprintf("Every pair of conditions was compared (%s)", .series_and(comparisons))
  } else {
    # Weights the user gave: state them, so that each comparison can be
    # reproduced (the treatments first, then the control; zeros left out).
    weight_text <- vapply(comparisons, function(cmp) .weights_phrase(w[cmp, ], conditions), "")
    sprintf("The comparison%s %s %s defined by weights over the conditions (%s)",
            if (n_comp > 1L) "s" else "", .series_and(comparisons),
            if (n_comp > 1L) "were" else "was",
            if (n_comp > 1L) {
              paste(sprintf("%s: %s", comparisons, weight_text), collapse = "; ")
            } else {
              weight_text
            })
  }

  # The sentence names the AHT test on HC2 by the `method` column of the
  # omnibus table (issue #45, amendment 2). A fit made before the column
  # was added holds the former Wald tests and is reported as before.
  omnibus <- if (identical(fit$robust, "CR2")) {
    "Omnibus Wald tests, using the small-sample test of Pustejovsky and Tipton (2018) for CR2 covariance,"
  } else if (.omnibus_aht_hc2(om)) {
    refs <- c(refs, "pustejovsky2018", "mackinnon1985")
    "Omnibus Wald tests, using the small-sample test of Pustejovsky and Tipton (2018) with the HC2 covariance matrix (MacKinnon & White, 1985) and each participant as a cluster,"
  } else if (all(om$reference == "chisq")) {
    "Omnibus Wald chi-square tests"
  } else {
    "Omnibus Wald F tests"
  }

  mult <- .ngroup_multiplicity(n_comp, fit$adjust)
  refs <- c(refs, mult$refs)

  method <- paste(c(
    sprintf(
      "Posttest outcomes of the %s groups were analyzed jointly with %s containing an indicator for each treatment, pretesting, and their interactions%s%s, with %s.%s",
      .number_word(2L * (length(treatments) + 1L)), p$model, p$adjust, p$exposure,
      p$covariance, p$scale
    ),
    sprintf(paste0(
      "%s examined whether the differences between the conditions depended on pretesting ",
      "(the Pretest x Condition interaction) and whether the conditions differed when ",
      "averaged over pretest conditions."
    ), omnibus),
    sprintf("%s, and the Solomon contrasts were estimated for %s.", compared,
            if (n_comp > 1L) "each comparison" else "this comparison"),
    mult$text,
    p$leverage,
    .report_sensitization_method(fit$sensitization_check, omnibus = TRUE)
  ), collapse = " ")

  # Results: the omnibus tests of the interaction and of the conditions
  # averaged over pretest conditions, then each comparison's contrasts.
  om_sentence <- function(test) {
    r <- om[om$test == test, , drop = FALSE]
    # A test of a contrast whose HC3 standard error is undefined (issue
    # #173) has no statistic, nor has an AHT test whose covariance matrix
    # is singular (.aht_test()).
    if (.omnibus_singular(r)) {
      return("no result, as the covariance matrix of the contrasts it tests is singular")
    }
    if (is.na(r$statistic)) return("no result, as a standard error it needs is undefined")
    paste0(.apa_omnibus(r$statistic, r$df1, r$df2, r$reference, md, digits), ", ",
           .apa_p(r$p.value, md))
  }
  # With `sensitization_contrast = "unadjusted"`, the omnibus test of
  # Pretest x Condition is the model's without the pretest (issue #143).
  unadjusted <- identical(fit$sensitization_check$contrast, "unadjusted")
  results <- sprintf(
    "The omnibus test of the Pretest x Condition interaction (pretest sensitization)%s gave %s, and the omnibus test of the conditions, averaged over pretest conditions, gave %s.",
    if (unadjusted) ", unadjusted for the pretest," else "",
    om_sentence("Pretest x Condition"), om_sentence("Condition (avg over pretest)")
  )

  results <- c(results, .ngroup_comparison_paragraphs(
    fit$effects, comparisons, w, mult$adjusted, fit$adjust, fit$conf_level, digits, md
  ))

  # The pretest effect in each condition and averaged over the conditions
  # (issue #104); the treatments' pretest effects are adjusted across the
  # treatments.
  # When the indicator of a missing pretest separates the outcome, the
  # pretest effects are infinite on the model's scale (issue #142), and
  # their sentences are left out, as for four groups.
  separated <- .pretest_effects_separated(fit)
  pretest <- .ngroup_pretest_sentences(fit, digits, md)
  if (length(pretest$results) && !separated) {
    method <- paste(c(method, pretest$method), collapse = " ")
    results <- c(results, pretest$results, p$pretest_caution)
    refs <- c(refs, pretest$refs)
  }
  # The two pretest centers and the attrition, when posttests are missing
  # (issue #135), and the pretested participants without a pretest (issue
  # #142), at the end of the last paragraph.
  # Pretest x Treatment adjusted and unadjusted for the pretest, for each
  # comparison (issue #143).
  sc <- fit$sensitization_check
  sensitization <- .report_sensitization_sentences(sc, fit$conf_level, digits, md, function(r) {
    paste("for", .comparison_clause(r$comparison, w[r$comparison, ]))
  }, adjust = fit$adjust, dropped = .n_dropped_for_pretest(fit))
  added <- c(sensitization,
             if (!separated) .ngroup_center_sentences(fit, digits, md),
             .attrition_sentences(.fit_attrition(fit), is.finite(.null_na(fit$pretest_mean)),
                                  differ = isTRUE(fit$pretest_sensitivity$differ)),
             .fit_missing_pretest_sentences(fit, digits, md))
  if (length(added)) {
    results[length(results)] <- paste(c(results[length(results)], added), collapse = " ")
  }
  refs <- c(refs, .missing_pretest_refs(fit), .missing_covariate_refs(fit),
            .report_sensitization_refs(sc, sensitization))

  used <- .glm_rows_used(fit)

  list(
    method = method,
    results = results,
    table = .report_sensitization_table(fit$effects, sc, "comparison"),
    refs = refs,
    cells = .cell_counts(fit$data$condition[used], fit$data$pretested[used], conditions),
    groups = design$groups,
    design_text = design$design_text,
    # The participants left out for a missing covariate (issue #193) or a
    # missing exposure (issue #206).
    left_out = c(.missing_covariate_sentence(fit), .missing_exposure_sentence(fit))
  )
}

# The method sentence, the results sentence, and the references for the
# pretest effects of a design with several treatments (issue #104). Empty
# for fits made by earlier versions, which have no pretest rows.
.ngroup_pretest_sentences <- function(fit, digits, md) {
  e <- fit$effects
  rows <- e[e$contrast %in% .solomon_pretest_order, , drop = FALSE]
  if (!nrow(rows)) return(list(method = NULL, results = NULL, refs = NULL))
  level <- fit$conf_level
  adjusted <- fit$adjust != "none"
  label <- if (adjusted) switch(fit$adjust, holm = "Holm-adjusted", bonferroni = "Bonferroni-adjusted")
  by_condition <- rows[rows$contrast != .solomon_pretest_order[3], , drop = FALSE]
  clauses <- vapply(seq_len(nrow(by_condition)), function(i) {
    r <- by_condition[i, ]
    where <- sprintf("in the %s condition", r$comparison)
    if (adjusted && r$contrast == .solomon_pretest_order[2]) {
      .effect_clause(r, level, digits, md, "p.adjusted", label, where = where)
    } else {
      .effect_clause(r, level, digits, md, where = where)
    }
  }, "")
  n <- length(clauses)
  listed <- paste0(paste(clauses[-n], collapse = "; "), "; and ", clauses[n])
  main <- rows[rows$contrast == .solomon_pretest_order[3], , drop = FALSE]
  at <- .pretest_at_phrase(.null_na(fit$pretest_mean), digits, fit$pretest_center)
  k <- n - 1L
  list(
    method = if (adjusted) {
      sprintf(paste0(
        "The pretest effect was estimated in each condition, and the p-values of the %s ",
        "treatments' pretest effects were adjusted with %s."
      ), .number_word(k), switch(
        fit$adjust,
        holm = "Holm's (1979) procedure",
        bonferroni = "the Bonferroni procedure (see Holm, 1979)"
      ))
    } else {
      "The pretest effect was estimated in each condition."
    },
    results = sprintf(
      "The pretest effect (pretested minus unpretested participants%s) was %s. Averaged over the conditions, the pretest main effect was %s.",
      at, listed, .effect_clause(main, level, digits, md)
    ),
    refs = if (adjusted) "holm1979"
  )
}

.report_ml <- function(fit, digits, md) {
  satt <- identical(fit$inference, "satterthwaite")
  refs <- .solomon_function_refs$fit_solomon_ml
  if (satt) refs <- c(refs, "satterthwaite1946", "welch1947")
  method <- paste0(
    "The Solomon contrasts were estimated by full-information maximum likelihood, ",
    "treating the absent pretests as structurally missing",
    if (satt) {
      paste0(
        " (van Engelenburg, 1999). Standard errors used unbiased residual ",
        "variances within each pretest condition, with t tests on the residual ",
        "degrees of freedom for contrasts within one condition and on ",
        "Welch-Satterthwaite degrees of freedom for contrasts that combined the ",
        "conditions (Satterthwaite, 1946; Welch, 1947)."
      )
    } else {
      paste0(
        ", with standard errors from the observed information matrix and ",
        "large-sample Wald z tests (van Engelenburg, 1999)."
      )
    }
  )
  list(
    method = method,
    results = .four_group_sentences(fit$effects, fit$conf_level, digits, md,
                                    .null_na(fit$pretest_mean)),
    table = fit$effects,
    refs = refs,
    cells = .cell_counts(fit$data$treat, fit$data$pretested)
  )
}

.report_classic <- function(fit, digits, md) {
  flow <- if (is.null(fit$settings$flow)) "1988" else fit$settings$flow
  refs <- .solomon_function_refs$fit_solomon_classic
  method <- "The historical Tests A-I sequence was followed (Walton Braver & Braver, 1988)"
  if (flow == "1990") {
    refs <- c(refs, "braver1990")
    method <- paste0(method, ", as amended by Braver and Walton Braver (1990)")
  }
  if (flow == "1995") {
    refs <- c(refs, "sawilowsky1996")
    method <- paste0(method, ", as revised to omit Test D (Walton Braver & Braver, ",
                     "1995, as cited in Sawilowsky, 1996)")
  }
  allocation <- fit$settings$alpha_allocation
  if (!is.null(allocation) && allocation != "none") {
    refs <- c(refs, "sawilowsky1996")
    lv <- fit$settings$alpha_levels
    method <- paste0(method, sprintf(
      ", with the test-wise significance levels of Sawilowsky's (1996) Method %s under the %s robustness criterion (Test A at %s; Tests E, H, and I at %s)",
      substr(allocation, 7, 7), sub("^method[12]_", "", allocation),
      sub("^0", "", format(lv[["A"]])), sub("^0", "", format(lv[["S"]]))
    ))
  }
  method <- paste0(method, ".")

  label <- c(
    A = "Pretest x Treatment interaction (Test A)",
    B = "treatment effect among pretested groups (Test B)",
    C = "treatment effect among unpretested groups (Test C)",
    D = "treatment main effect (Test D)",
    E = "ANCOVA treatment effect in the pretested groups (Test E)",
    F = "gain-score treatment effect (Test F)",
    G = "Treatment x Time interaction (Test G)",
    H = "posttest-only treatment effect (Test H)"
  )
  results <- character(0)
  for (letter in intersect(fit$path, names(label))) {
    r <- fit$tests[[letter]]$result
    stat <- if (letter == "H") {
      .apa_stat(r$statistic, r$df, md, "t", digits)
    } else {
      sprintf("%s(1, %s) = %s", if (md) "*F*" else "F", .apa_df(r$df), .apa_num(r$F, digits))
    }
    results <- c(results, sprintf("The %s was %s, %s, %s.", label[[letter]],
                                  .apa_num(r$estimate, digits), stat, .apa_p(r$p.value, md)))
  }
  if ("E" %in% fit$path) refs <- c(refs, "huck1973")
  if ("I" %in% fit$path) {
    ii <- fit$tests$I$result
    refs <- c(refs, "stouffer1949", "sawilowsky1994")
    results <- c(results, sprintf(
      "Test I, the Stouffer combination (Stouffer et al., 1949; Walton Braver & Braver, 1988), gave %s, %s. The experiment-wise Type I error of this sequence exceeds its nominal level (Sawilowsky et al., 1994).",
      .apa_stat(ii$z, Inf, md, "z", digits), .apa_p(ii$p.value, md)
    ))
  }
  results <- c(results, sprintf(
    "The %s sequence ended at Test %s%s", flow, utils::tail(fit$path, 1),
    if (flow == "1990" && "I" %in% fit$path) {
      ", which the 1990 amendment regards as the most definitive test."
    } else {
      "."
    }
  ))

  if (!is.null(fit$history) && nrow(fit$history) > 0L) {
    refs <- c(refs, "campbell1966", "mai2020")
    h <- fit$history
    results <- c(results, sprintf(
      "In the history/maturation check (Campbell & Stanley, 1963/1966; Mai et al., 2020), the unpretested control posttest differed from the treated-group pretest by %s, %s, %s, and from the control-group pretest by %s, %s, %s.",
      .apa_num(h$estimate[1], digits), .apa_stat(h$statistic[1], h$df[1], md, "t", digits), .apa_p(h$p.value[1], md),
      .apa_num(h$estimate[2], digits), .apa_stat(h$statistic[2], h$df[2], md, "t", digits), .apa_p(h$p.value[2], md)
    ))
  }

  frame <- fit$tests$A$model$model
  # The rows of the fit's effects table for the tests on the path, in the
  # order of the path (issue #110). A fit made before 1.0.0 has no effects
  # table, and its report keeps the three columns it had.
  on_path <- fit$path[fit$path %in% names(label)]
  table <- if (is.data.frame(fit$effects)) {
    fit$effects[match(on_path, fit$effects$test), , drop = FALSE]
  } else {
    do.call(rbind, lapply(on_path, function(l) fit$tests[[l]]$result[, c("test", "estimate", "p.value")]))
  }
  rownames(table) <- NULL
  list(method = method, results = results, table = table, refs = refs,
       cells = .cell_counts(frame$treat, frame$pretested))
}

.report_perm <- function(fit, digits, md) {
  cluster <- identical(fit$level, "cluster")
  refs <- character(0)
  statistic <- if (identical(fit$statistic, "difference")) {
    # The difference statistic tests only the sharp null hypothesis (#113).
    refs <- c(refs, "romano1990")
    sprintf(paste0(
      "the difference between groups as the statistic (a test of the sharp null ",
      "hypothesis of no treatment effect %s; Romano, 1990)"
    ), if (cluster) "in any cluster" else "for any participant")
  } else {
    if (cluster) {
      refs <- c(refs, "wu2021")
      "a studentized statistic (Wu & Ding, 2021)"
    } else {
      refs <- c(refs, "diciccio2017", "wu2021")
      "a studentized statistic (DiCiccio & Romano, 2017; Wu & Ding, 2021)"
    }
  }
  allocations <- if (isTRUE(fit$exact)) {
    sprintf("all %s possible allocations", format(fit$n_allocations, big.mark = ","))
  } else {
    refs <- c(refs, "phipson2010")
    sprintf("%s random allocations (Phipson & Smyth, 2010)", format(fit$reps, big.mark = ","))
  }
  method <- if (cluster) {
    # Results made before `covariate_adjusted` was added do not say that a
    # model has neither a pretest nor covariates.
    plain <- identical(fit$covariate_adjusted, FALSE)
    refs <- c(refs, "gail1996", "hayes2017", if (!plain) "bennett2002")
    sprintf(
      "A cluster-level randomization test permuted the treatment labels of whole clusters (Gail et al., 1996; Hayes & Moulton, 2017), using %s, %s, and %s.",
      if (plain) "unweighted cluster summaries (Hayes & Moulton, 2017)" else
        "covariate-adjusted cluster summaries (Bennett et al., 2002)",
      statistic, allocations
    )
  } else {
    sprintf("A randomization test permuted treatment labels within pretest conditions, using %s and %s.",
            statistic, allocations)
  }
  # The model whose contrast was permuted, when it is not the fit's (issue
  # #143).
  unadjusted <- identical(fit$sensitization_contrast, "unadjusted")
  if (unadjusted) {
    method <- paste(method, "The Pretest x Treatment interaction tested was that of the model",
                    "without the pretest score, on the same participants.")
  }
  results <- sprintf("For %s%s, the estimate was %s, randomization %s.",
                     .contrast_phrase(fit$contrast),
                     if (unadjusted) ", unadjusted for the pretest" else "",
                     .apa_num(fit$estimate, digits), .apa_p(fit$p_perm, md))
  # An infinite observed statistic (issue #134): say why, and what the
  # p-value then counts. At a bound or under separation the estimate is
  # where the fit stopped.
  if (isTRUE(is.infinite(fit$z_obs))) {
    results <- paste(results, if (cluster) {
      paste0(
        "The observed statistic was infinite: the cluster scores were constant within each arm the ",
        "contrast compares, and the contrast was not zero. Only allocations whose statistic was also ",
        "infinite counted as at least as extreme."
      )
    } else {
      paste0(
        "The observed statistic was infinite: in an arm the contrast uses, the outcome was at its bound ",
        "(no events, or only events) or constant, or a covariate separated it. Only allocations whose ",
        "statistic was also infinite counted as at least as extreme; at a bound or under separation, the ",
        "estimate reported is where the model fit stopped."
      )
    })
  }
  list(method = method, results = results,
       table = data.frame(contrast = fit$contrast, estimate = fit$estimate, p.value = fit$p_perm),
       refs = refs, cells = NULL)
}

.report_marginal <- function(fit, digits, md) {
  if (identical(fit$method, "cluster_summary")) {
    method <- paste0(
      "Risk differences were estimated from unweighted cluster-level summaries (",
      fit$design, ") and compared with t intervals using separate variances and ",
      "Satterthwaite degrees of freedom (Hayes & Moulton, 2017)."
    )
    # The marginal reports give the interval and the p-value of each
    # contrast without its test statistic.
    e <- fit$effects
    e$statistic <- NA_real_
    results <- paste0("On the risk difference scale: ",
                      paste(.contrast_sentences(e, fit$conf_level, digits, md), collapse = " "))
    results <- c(results, .attrition_sentences(fit$attrition, FALSE, "Outcomes were missing"))
    return(list(method = method, results = results, table = fit$effects, refs = "hayes2017",
                cells = NULL))
  }
  count <- identical(fit$outcome, "count")
  refs <- .solomon_function_refs$marginal_solomon
  if (count) refs <- c(refs, "cameron2013")
  clustered <- !is.null(fit$effects$df) && any(is.finite(fit$effects$df))
  intervals <- if (identical(fit$method, "bootstrap")) {
    sprintf("percentile intervals from %d cell-stratified bootstrap resamples", fit$R)
  } else if (clustered) {
    refs <- c(refs, "bell2002", "pustejovsky2018")
    paste("delta-method intervals from CR2 cluster-robust standard errors, with t",
          "reference distributions using Satterthwaite degrees of freedom",
          "(Bell & McCaffrey, 2002; Pustejovsky & Tipton, 2018)")
  } else {
    "delta-method intervals"
  }
  method <- sprintf(
    "Marginal (standardized) %s were compared across the Solomon groups (Localio et al., 2007; Daniel et al., 2021)%s, with %s.",
    if (count) "rates" else "risks", if (count) " from the count model (Cameron & Trivedi, 2013)" else "",
    intervals
  )
  # The delta method under HC3 with participants at leverage 1 (issue #173).
  method <- paste(c(method, .hc3_leverage_sentence(fit$hc3_leverage, fit$effects)),
                  collapse = " ")
  results <- unlist(lapply(unique(fit$effects$scale), function(sc) {
    e <- fit$effects[fit$effects$scale == sc, ]
    # As above; for a ratio the statistic is on the log scale.
    e$statistic <- NA_real_
    ratio <- !grepl("difference", sc, fixed = TRUE)
    paste0("On the ", tolower(sc), " scale: ",
           paste(.four_group_sentences(e, fit$conf_level, digits, md, ratio = ratio),
                 collapse = " "))
  }))
  # The two standardizations of the pretested cells, when they differ
  # (issue #135); the note on the pretested participants left out of the
  # "observed" standardization, whether or not they differ (issue #171);
  # and the attrition whenever an outcome is missing.
  results <- c(results,
               # The unadjusted 2 x 2 contrasts (issue #143).
               .report_marginal_sensitization(fit, digits, md),
               .marginal_center_sentences(fit, digits),
               .attrition_sentences(fit$attrition, FALSE, "Outcomes were missing"),
               # The pretested participants without a pretest (issue #142).
               .marginal_missing_pretest_sentences(fit, digits, md))
  sc <- fit$sensitization_check
  table <- if (is.null(sc)) fit$effects else
    .report_add_rows(fit$effects, sc$estimates[sc$estimates$analysis == "unadjusted", ,
                                               drop = FALSE], "scale")
  list(method = method, results = results, table = table,
       refs = c(refs, .missing_pretest_refs(fit, marginal = TRUE)), cells = NULL)
}

.report_equivalence <- function(fit, digits, md) {
  # A test of one comparison of a design with several treatments carries
  # `comparison`, its `weights`, and the `conditions`.
  ngroup <- !is.null(fit$comparison)
  phrase <- if (ngroup) {
    .ngroup_contrast_phrase(fit$contrast, fit$comparison, fit$weights)
  } else {
    .contrast_phrase(fit$contrast)
  }
  # The scale of the bounds (issue #114); objects made by earlier versions
  # have none.
  on_scale <- if (is.null(fit$scale)) "" else paste0(" ", .scale_phrase(fit$scale))
  # The contrast tested, when it is that of the model without the pretest
  # (issue #143).
  unadjusted <- identical(fit$sensitization_contrast, "unadjusted")
  method <- sprintf(
    "Equivalence of %s%s was tested with two one-sided tests (Schuirmann, 1987; Lakens, 2017; Lakens et al., 2018) against bounds of [%s, %s]%s, using the standard error of the fitted model%s.",
    phrase, if (unadjusted) ", unadjusted for the pretest," else "",
    .apa_num(fit$bounds[1], digits), .apa_num(fit$bounds[2], digits), on_scale,
    if (unadjusted) " without the pretest score" else ""
  )
  results <- sprintf(
    "The estimate was %s, %s; the larger one-sided %s. %s",
    .apa_num(fit$estimate, digits), .apa_ci(fit$conf.low, fit$conf.high, fit$conf_level, digits),
    .apa_p(fit$p_equivalence, md), fit$interpretation
  )
  table <- data.frame(contrast = fit$contrast, estimate = fit$estimate,
                      p_equivalence = fit$p_equivalence, outcome = fit$outcome)
  out <- list(method = method, results = results, table = table,
              refs = .solomon_function_refs$equivalence_solomon, cells = NULL)
  if (ngroup) {
    conditions <- fit$conditions$condition[order(fit$conditions$role != "control")]
    design <- .ngroup_design_parts(conditions)
    # A comparison that is not one condition against another is named in
    # the text, so its weights are stated. A pretest effect is of a
    # condition and has no weights.
    pretest <- fit$contrast %in% .solomon_pretest_order
    defined <- if (!pretest &&
                   startsWith(.comparison_clause(fit$comparison, fit$weights), "the comparison")) {
      sprintf("The comparison %s was defined by weights over the conditions (%s).",
              fit$comparison, .weights_phrase(fit$weights, conditions))
    }
    out$method <- paste(c(
      method, defined,
      if (pretest) {
        "The test was not adjusted for the other conditions of the design."
      } else {
        "The test was not adjusted for the other comparisons of the design."
      }
    ), collapse = " ")
    out$table <- cbind(data.frame(comparison = fit$comparison), table)
    out$refs <- c(out$refs, design$refs)
    out$groups <- design$groups
    out$design_text <- design$design_text
  }
  out
}

.report_fisher <- function(fit, digits, md) {
  t <- fit$tests
  method <- paste(
    "Treatment was compared within each pretest condition with Fisher's exact test,",
    "following the historical categorical analysis of El Karkri et al. (2025b)."
  )
  where <- ifelse(t$condition == "Combined", "Across both pretest conditions",
                  paste("Among", tolower(t$condition), "participants"))
  results <- sprintf(
    "%s, the risk was %s with treatment and %s without, Fisher's exact %s.",
    where, .apa_num(t$risk_treatment, digits), .apa_num(t$risk_control, digits),
    vapply(t$fisher_p, .apa_p, "", md = md)
  )
  results <- c(results, paste(
    "A difference in significance between the pretest conditions is not itself a test of",
    "sensitization (Gelman & Stern, 2006)."
  ))
  cells <- c(t$n_treatment[1], t$n_control[1], t$n_treatment[2], t$n_control[2])
  list(method = method, results = results, table = t, refs = .solomon_function_refs$fisher_solomon,
       cells = cells)
}

.report_summary_fit <- function(fit, digits, md) {
  a <- fit$anova
  # The interaction was `Treatment x Pretest` before 1.0.0 (issue #110).
  # Nothing translates it, so a result saved by an earlier version is refused.
  if (!"Pretest x Treatment" %in% a$source) {
    stop("This result was made by an earlier version of solomonR, whose analysis of variance ",
         "named its interaction `Treatment x Pretest`. Run solomon_from_summary() again.",
         call. = FALSE)
  }
  f <- function(src) {
    r <- a[a$source == src, ]
    sprintf("%s(1, %s) = %s, %s", if (md) "*F*" else "F", .apa_df(fit$df_error),
            .apa_num(r$F, digits), .apa_p(r$p.value, md))
  }
  method <- paste(
    "The published cell statistics were reanalyzed with a two-way analysis of variance of the",
    "posttest (Type III sums of squares), the model behind Tests A-D (Walton Braver & Braver, 1988)."
  )
  results <- c(
    sprintf("The Pretest x Treatment interaction was %s.", f("Pretest x Treatment")),
    sprintf("The treatment main effect was %s, and the pretest main effect %s.", f("Treatment"), f("Pretest")),
    .contrast_sentences(fit$effects[fit$effects$test %in% c("B", "C"), ], fit$conf_level, digits, md)
  )
  list(method = method, results = results, table = fit$anova,
       refs = .solomon_function_refs$solomon_from_summary, cells = fit$cells$n)
}

# Report for the summary statistics of a design with several treatments
# (class solomon_summary_ngroup, issue #111): the omnibus F tests of the
# two-way analysis of variance, then the Holm-adjusted Solomon contrasts of
# each treatment against the control, worded as in .report_ngroup().
.report_summary_ngroup <- function(fit, digits, md) {
  conditions <- fit$conditions$condition[order(fit$conditions$role != "control")]
  design <- .ngroup_design_parts(conditions)
  comparisons <- unique(fit$effects$comparison)
  n_comp <- length(comparisons)
  mult <- .ngroup_multiplicity(n_comp, fit$adjust)
  a <- fit$anova
  omnibus <- function(src) {
    r <- a[a$source == src, , drop = FALSE]
    paste0(.apa_omnibus(r$F, r$df, fit$df_error, "F", md, digits), ", ", .apa_p(r$p.value, md))
  }
  method <- paste(c(
    sprintf(paste0(
      "The published cell statistics of the %s groups were reanalyzed with a two-way analysis ",
      "of variance of the posttest, Condition x Pretest, with Type III sums of squares and a ",
      "pooled error variance, which assumes equal variances in the groups."
    ), .number_word(nrow(fit$cells))),
    paste0(
      "Omnibus F tests examined whether the differences between the conditions depended on ",
      "pretesting (the Pretest x Condition interaction), whether the conditions differed when ",
      "averaged over pretest conditions, and whether pretesting had an effect when averaged ",
      "over the conditions."
    ),
    sprintf(paste0(
      "Each treatment was compared with the control (%s), and the Solomon contrasts were ",
      "estimated for %s with t tests on the pooled error variance."
    ), .series_and(comparisons), if (n_comp > 1L) "each comparison" else "this comparison"),
    mult$text
  ), collapse = " ")
  results <- c(
    sprintf(paste0(
      "The omnibus test of the Pretest x Condition interaction (pretest sensitization) gave %s; ",
      "the omnibus test of the conditions, averaged over pretest conditions, gave %s; and the ",
      "test of pretesting, averaged over the conditions, gave %s."
    ), omnibus("Pretest x Condition"), omnibus("Condition"), omnibus("Pretest")),
    .ngroup_comparison_paragraphs(fit$effects, comparisons, NULL, mult$adjusted, fit$adjust,
                                  fit$conf_level, digits, md)
  )
  list(
    method = method,
    results = results,
    table = fit$effects,
    refs = c(mult$refs, design$refs),
    cells = fit$cells$n,
    groups = design$groups,
    design_text = design$design_text
  )
}

.report_sem <- function(fit, digits, md) {
  .stop_former_sem_labels(fit$effects, "fit_solomon_sem")
  .need_lavaan()
  # The software and the estimator, as in the latent reports (issue #133).
  # The version and the degrees of freedom are read from the lavaan model,
  # and the estimator is checked against it. The model is taken with [[,
  # because in a result without it `fit$fit` matches `fitmeasures`
  # partially. Such a result is refused, not described from the stored
  # name, because without the model the report cannot tell whether the
  # test is scaled.
  fp <- fit[["fit"]]
  if (!inherits(fp, "lavaan")) {
    stop(paste(
      "report_solomon() needs the lavaan model that fit_solomon_sem() stores in `fit`:",
      "it reads the lavaan version and the degrees of freedom from it and checks the",
      "estimator against it. This result does not hold that model; fit it again with",
      "fit_solomon_sem()."
    ), call. = FALSE)
  }
  # Under Satterthwaite inference (issue #117) the standard errors are not
  # lavaan's, so the estimator is described without them.
  est <- .sem_estimator(fit$estimator, fp,
                        lavaan_se = identical(.sem_inference(fit), "wald"))
  refs <- c(.solomon_function_refs$fit_solomon_sem, est$refs)
  constraint <- NULL
  ancova <- identical(fit$mode, "ancova_pretested")
  model <- if (ancova) {
    a <- .sem_ancova_sentences(fit, fp)
    refs <- c(refs, a$refs)
    a$model
  } else if (isTRUE(as.numeric(lavaan::fitMeasures(fp, "df")) == 0)) {
    "A four-group mean-structure structural equation model estimated the posttest means of the Solomon groups; the model is saturated, so global fit is not reported."
  } else {
    # With equal_var = TRUE the four posttest variances are one parameter,
    # and the model has 3 degrees of freedom. Its fit is reported as the test
    # of that constraint and the SRMR, without the CFI and RMSEA (issue
    # #161); see .sem_constraint_sentence().
    refs <- c(refs, "kenny2015", "widaman2003", "shi2022", "maydeuolivares2017",
              "maydeuolivares2018", "hu1999", "shi2018")
    constraint <- .sem_constraint_sentence(fp, est$scaled, digits, md)
    "A four-group mean-structure structural equation model, with the posttest variances constrained to be equal across the groups, estimated the posttest means of the Solomon groups."
  }
  method <- paste(c(model, sprintf("It was fitted with %s by %s.", est$software, est$text),
                    if (ancova) a$data), collapse = " ")
  if (!is.null(constraint)) {
    method <- paste(
      method,
      "The model's chi-square test compares it with the same model with a separate posttest variance in each group, so it tests the equal-variance constraint.",
      "The CFI and RMSEA are not reported: with one observed variable, the CFI's baseline model is that model with separate variances, an improper comparison model (Widaman & Thompson, 2003), and the RMSEA is not recommended with so few degrees of freedom (Kenny et al., 2015).",
      "As Shi et al. (2022) do for models with free means, the SRMR counts only the residuals of the variances, since the four mean residuals are 0.",
      "It is therefore the mean, weighted by group size, of the absolute difference between each group's posttest variance and the common variance, relative to the group's variance.",
      "It is the sample SRMR, an overall effect size of the misfit (Maydeu-Olivares, 2017) that is biased upward, especially in small samples (Maydeu-Olivares et al., 2018; Shi et al., 2022).",
      "No cutoff is applied to it: the cutoffs of Hu and Bentler (1999) and Shi et al. (2018) come from studies of factor models."
    )
  }
  test <- .sem_test_sentence(fit, robust = est$scaled)
  refs <- c(refs, test$refs)
  method <- paste(method, test$text)
  eff <- as.data.frame(fit$effects)
  # The four-group model also gives the pretest effects, as differences
  # between group means (issue #110). The tests are t tests, or z tests
  # under Wald inference.
  list(method = method,
       results = c(constraint, .four_group_sentences(eff, fit$conf_level, digits, md)),
       table = eff, refs = refs, cells = NULL)
}

# The sentences on the ANCOVA mode of fit_solomon_sem() (issue #117), from
# its lavaan model `fp`: the `model`, which is generalized least squares with
# a residual variance for each group, and gives the estimate of the classical
# analysis of covariance only when the two are held equal; and, in `data`,
# what was done with the pretested participants who have one score only. Read
# from the model, so that a result saved by an earlier version, which does
# not store these facts, is described too.
.sem_ancova_sentences <- function(fit, fp) {
  pt <- lavaan::parTable(fp)
  variances <- pt$label[pt$op == "~~" & pt$lhs == "y_post" & pt$rhs == "y_post"]
  equal <- length(unique(variances)) == 1L && nzchar(variances[1])
  d <- do.call(rbind, .sem_group_data(fp))
  incomplete <- .sem_incomplete(d[, "y_post"], d[, "y_pre"])
  no_pre <- incomplete[["no_pretest"]]
  no_post <- incomplete[["no_posttest"]]
  model <- if (equal) {
    paste0(
      "A two-group structural equation model of the pretested groups, with the pretest as a ",
      "covariate and the posttest's residual variance held equal in the two groups, estimated ",
      "the treatment effect among pretested participants.",
      if (no_pre == 0L) {
        " Its estimate is that of the classical analysis of covariance (Huck & Sandler, 1973)."
      }
    )
  } else {
    paste(
      "A two-group structural equation model of the pretested groups, with the pretest as a",
      "covariate with a common slope and a separate residual variance of the posttest in each",
      "group (generalized least squares), estimated the treatment effect among pretested",
      "participants."
    )
  }
  satt <- identical(.sem_inference(fit), "satterthwaite")
  data <- c(
    if (no_pre > 0L) {
      sprintf(paste0(
        "The model kept %d pretested participant%s with a posttest and no pretest, by ",
        "full-information maximum likelihood, which assumes that the pretest is missing at ",
        "random (Rubin, 1976)."
      ), no_pre, if (no_pre == 1L) "" else "s")
    },
    if (satt && no_post > 0L) {
      sprintf(paste0(
        "The standard error and the degrees of freedom leave out %d pretested participant%s ",
        "with a pretest and no posttest, who %s not change the estimate."
      ), no_post, if (no_post == 1L) "" else "s", if (no_post == 1L) "does" else "do")
    }
  )
  list(model = model, data = data,
       refs = c(if (equal && no_pre == 0L) "huck1973", if (no_pre > 0L) "rubin1976"))
}

# The sentence that names the test of the contrasts of a result of
# fit_solomon_sem() (.sem_test()), with its sources (issue #117). `robust`
# says whether the estimator is MLR.
.sem_test_sentence <- function(fit, robust) {
  one <- identical(fit$mode, "ancova_pretested")
  switch(
    .sem_test(fit),
    wald = list(text = if (.sem_fell_back(fit)) {
      paste("The treatment effect was tested with a Wald z test, because the small-sample",
            "corrections that the analysis would otherwise use are not derived for",
            "participants without a pretest.")
    } else if (one) {
      "The treatment effect was tested with a Wald z test."
    } else {
      "The contrasts between the group means were tested with Wald z tests."
    }, refs = character(0)),
    welch = list(text = paste(
      "Standard errors used the unbiased variance of the posttest in each group, with t tests",
      "on Welch-Satterthwaite degrees of freedom (Satterthwaite, 1946; Welch, 1947)."
    ), refs = c("satterthwaite1946", "welch1947")),
    pooled = list(text = paste(
      "Standard errors used the pooled unbiased variance of the posttest, with t tests on the",
      "number of participants minus four degrees of freedom."
    ), refs = character(0)),
    ozenne = list(text = sprintf(paste(
      "The treatment effect was tested with a t test. Its %sstandard error and its degrees of",
      "freedom have the small-sample corrections of Ozenne et al. (2020), applied within each",
      "group."
    ), if (robust) "robust " else ""), refs = "ozenne2020"),
    ancova = list(text = paste(
      "The treatment effect was tested with the t test of that analysis, on the number of",
      "participants minus three degrees of freedom."
    ), refs = character(0)),
    hc2 = list(text = paste(
      "The treatment effect was tested with a t test. Its robust standard error has the",
      "small-sample correction of Ozenne et al. (2020), and its degrees of freedom are the",
      "number of participants minus three."
    ), refs = "ozenne2020")
  )
}

# The test of the equal-variance constraint of the four-group model of
# fit_solomon_sem(equal_var = TRUE) (issue #161), from the model's own
# chi-square test, scaled when the fit has a scaled test (MLR), and the SRMR.
#
# The model differs from the saturated model, which has a mean and a
# variance in each group, only by the constraint, so its chi-square is the
# likelihood ratio test of the constraint: twice the difference between the
# log-likelihoods of the two models. Under MLR its scaled chi-square equals
# the scaled difference test of the two fits (Satorra & Bentler, 2001),
# since the saturated model has no degrees of freedom; the tests of #161
# check both. The unscaled chi-square is not given under MLR, as the CFI and
# RMSEA, which .sem_fit_sentence() computes from it, are not given.
#
# Those two indices are left out. With one observed variable, lavaan's
# baseline model, which leaves the variance and the mean of each observed
# variable free in each group, is the saturated model itself, a model less
# restricted than this one; Widaman and Thompson (2003) call such a baseline
# an improper comparison model, whose incremental fit indices have no
# interpretation. lavaan's CFI is then 1 - max(chisq - df, 0) / max(chisq -
# df, 0), from the unscaled chi-square under either estimator: 0 whenever
# that chi-square exceeds its degrees of freedom and 1 otherwise. A modified
# null model (Widaman & Thompson, 2003) more restricted than this one would
# have to fix the common variance at an arbitrary value or restrict the four
# means; a CFI computed from the latter would depend on the group mean
# differences, while the test of the constraint does not depend on them. The
# RMSEA is defined for this model, but Kenny et al. (2015) found that, when
# the usual cutoff values are used, it too often indicates poor fit for a
# correctly specified model with few degrees of freedom and a small sample,
# and recommend not computing it for models with few degrees of freedom,
# especially with small samples; this model always has 3.
#
# The SRMR is given beside the test, as lavaan's srmr_bentler_nomean: the
# SRMR of the variances and covariances only, which Shi et al. (2022, note
# 4) use for models with a saturated mean structure. Each group's
# mean is free here, and with one observed variable its maximum likelihood
# estimate is the group's observed mean whatever the variance, so the four
# mean residuals are 0. lavaan's default SRMR counts them, which only
# divides the value by sqrt(2). lavaan combines the groups' SRMRs weighted
# by their sizes, so the SRMR is sum_g (n_g / N) |s2_g - v| / s2_g, with
# s2_g the variance of group g (divisor n_g) and v the common variance.
# lavaan's srmr_mplus standardizes each mean by the sample and by the model
# standard deviation, so its mean residuals are not 0 and change with the
# origin of the posttest scale; the correlation residuals (CRMR) do not
# exist with one variable. No cutoff is applied; see ?fit_solomon_sem. The
# SRMR is not bounded by 1 (the term of a group whose variance is a third of
# the common variance is 2), so it keeps its leading zero (APA 7), unlike
# the SRMR of the latent models.
#
# Only the test's own measures and the SRMR are asked of lavaan, each on its
# own, so the sentence is written also when lavaan cannot compute the fit
# indices. With full-information maximum likelihood, lavaan computes robust
# versions of the CFI whenever the CFI is asked for, and their correction
# for the baseline model divides by its 0 degrees of freedom; that fails in
# some fits under either estimator, and .sem_fit_measures() then stores NA
# for all three indices. The tests of #161 check one such fit. lavaan
# computed this SRMR in every fit checked for #161; if it cannot, the
# sentence says so rather than giving a number. With very small groups
# under MLR, lavaan can return NA for the scaled chi-square and its p-value
# (in the tests of #161, groups of 3 to 39 posttests); the sentence then
# says that lavaan could not compute the test, and still gives the SRMR.
.sem_constraint_sentence <- function(fit, scaled, digits, md) {
  m <- .sem_constraint_measures(fit, scaled)
  test <- paste0(if (scaled) "scaled " else "", "test of the equal-variance constraint")
  if (!.sem_constraint_tested(m)) {
    return(if (is.na(m[["srmr"]])) {
      sprintf("Neither the %s nor the SRMR could be computed by lavaan.", test)
    } else {
      sprintf("The %s could not be computed by lavaan; the SRMR was %s.", test,
              .apa_num(m[["srmr"]], 3))
    })
  }
  srmr <- if (is.na(m[["srmr"]])) {
    "lavaan could not compute the SRMR"
  } else {
    paste("the SRMR was", .apa_num(m[["srmr"]], 3))
  }
  sprintf("The test of the equal-variance constraint gave %s%s, %s; %s.",
          if (scaled) "a scaled " else "",
          .apa_omnibus(m[["chisq"]], m[["df"]], NA, "chisq", md, digits),
          .apa_p(m[["pvalue"]], md), srmr)
}

# Whether lavaan computed the test of the equal-variance constraint: its
# statistic, degrees of freedom, and p-value are all finite (issue #161).
.sem_constraint_tested <- function(m) all(is.finite(m[c("chisq", "df", "pvalue")]))

# The measures that the report and the print of the equal-variance model
# give (issue #161): its chi-square test, scaled when `scaled`, and the SRMR
# without the mean residuals, NA when lavaan cannot compute it.
.sem_constraint_measures <- function(fit, scaled) {
  what <- if (scaled) {
    c("chisq.scaled", "df.scaled", "pvalue.scaled")
  } else {
    c("chisq", "df", "pvalue")
  }
  fm <- lavaan::fitMeasures(fit, what)
  srmr <- tryCatch(as.numeric(.sem_srmr_nomean(fit))[1], error = function(e) NA_real_)
  c(chisq = fm[[what[1]]], df = fm[[what[2]]], pvalue = fm[[what[3]]],
    srmr = if (isTRUE(is.finite(srmr))) srmr else NA_real_)
}

.sem_srmr_nomean <- function(fit) lavaan::fitMeasures(fit, "srmr_bentler_nomean")

# ---- Latent SEM and measurement invariance (issue #112) ---------------------------
#
# What these reports give follows the reporting standards for structural
# equation models (Appelbaum et al., 2018, Table 7) and for measurement
# invariance (Putnick & Bornstein, 2016): the software and its version, the
# estimator, the handling of missing data, the group sizes, the
# identification of the latent scale, the global fit of each model, the
# difference tests between models with their criteria, and the parameters
# freed.

# The four Solomon groups as lavaan labels them in fit_solomon_sem_latent()
# and invariance_solomon().
.sem_group_names <- c(P1 = "pretested treated", P0 = "pretested control",
                      U1 = "unpretested treated", U0 = "unpretested control")

.need_lavaan <- function() {
  if (!requireNamespace("lavaan", quietly = TRUE)) {
    stop("Package 'lavaan' is needed to report this fit; please install.packages('lavaan').",
         call. = FALSE)
  }
}

# The numbers of participants in a multiple-group lavaan fit, in the order
# P1, P0, U1, U0 of .sem_group_names (the four-group order of the report).
.sem_group_sizes <- function(fit) {
  n <- lavaan::lavInspect(fit, "nobs")
  labels <- lavaan::lavInspect(fit, "group.label")
  as.integer(n[match(names(.sem_group_names), labels)])
}

# The software, the estimator, and its references for the method statement.
# `estimator` is the name the fit stores, "MLR" or "ML" (issue #133). A fit
# of fit_solomon_sem() made before it stored the name has none, and its
# estimator is read from lavaan's options. `scaled` says whether the fit has
# a scaled test statistic as well as the standard one, by the rule of
# .sem_scaled(). Only MLR, with its scaled test, and ML, without one, are
# described; any other fit, such as one saved by an earlier version with
# another estimator, is refused rather than described. A stored name may
# carry names of its own, as an earlier version kept them, so they are
# dropped before it is compared. `lavaan_se` is FALSE for a result whose
# standard errors are not lavaan's (issue #117); the text for MLR then names
# only its test statistic.
.sem_estimator <- function(estimator, fit, lavaan_se = TRUE) {
  version <- tryCatch(as.character(fit@version), error = function(e) "")
  software <- if (length(version) == 1L && nzchar(version)) {
    sprintf("lavaan (Version %s; Rosseel, 2012)", version)
  } else {
    "lavaan (Rosseel, 2012)"
  }
  scaled <- .sem_scaled(fit)
  est <- if (is.null(estimator)) .sem_lavaan_estimator(fit) else unname(toupper(estimator))
  if (!isTRUE(est %in% .sem_estimators) || scaled != identical(est, "MLR")) {
    stop(sprintf(paste0(
      "report_solomon() describes structural equation models fitted by MLR, with its scaled ",
      "test statistic, or by ML, without one, the estimators that solomonR's SEM functions ",
      "accept. This fit%s is neither; fit it again with estimator = \"MLR\" or \"ML\"."
    ), if (is.character(estimator) && length(estimator) == 1L) {
      sprintf(" (estimator = %s)", encodeString(unname(estimator), quote = "\""))
    } else ""), call. = FALSE)
  }
  if (est == "MLR") {
    text <- paste0(
      "maximum likelihood with ", if (lavaan_se) "Huber-White robust standard errors and ",
      "a scaled test statistic asymptotically equal to the Yuan-Bentler statistic ",
      "(MLR; Yuan & Bentler, 2000)"
    )
    refs <- "yuan2000"
  } else {
    text <- "maximum likelihood (ML)"
    refs <- character(0)
  }
  list(software = software, text = text, refs = refs, scaled = scaled)
}

# The estimator of a lavaan fit that does not store its name, from lavaan's
# options: "MLR" for maximum likelihood with Huber-White standard errors and
# the Yuan-Bentler test (Mplus variant), as lavaan sets MLR; "ML" for
# maximum likelihood with standard errors from the information matrix; and
# NA for anything else.
.sem_lavaan_estimator <- function(fit) {
  o <- lavaan::lavInspect(fit, "options")
  if (!identical(o$estimator, "ML")) return(NA_character_)
  if (identical(o$se, "robust.huber.white") && "yuan.bentler.mplus" %in% o$test) return("MLR")
  if (identical(o$se, "standard")) return("ML")
  NA_character_
}

# One sentence on the global fit of a lavaan model: the chi-square test, CFI,
# RMSEA, and SRMR. With a scaled test the chi-square is the scaled one; the
# CFI and RMSEA, as fit_solomon_sem_latent() stores and prints them, are
# those of the unscaled maximum likelihood chi-square, which is also given.
.sem_fit_sentence <- function(subject, fit, scaled, digits, md) {
  df <- unname(lavaan::fitMeasures(fit, "df"))
  if (isTRUE(df == 0)) {
    return(sprintf("%s has no degrees of freedom, so its global fit cannot be tested.", subject))
  }
  fm <- lavaan::fitMeasures(fit, c("chisq", "df", "pvalue", "cfi", "rmsea", "srmr",
                                   if (scaled) c("chisq.scaled", "df.scaled", "pvalue.scaled")))
  chi <- function(stat, d) .apa_omnibus(stat, d, NA, "chisq", md, digits)
  indexes <- sprintf("CFI = %s, RMSEA = %s, and SRMR = %s", .apa_unit(fm[["cfi"]]),
                     .apa_unit(fm[["rmsea"]]), .apa_unit(fm[["srmr"]]))
  if (scaled) {
    sprintf(
      "%s gave a scaled %s, %s, %s; the CFI and RMSEA are computed from the unscaled maximum likelihood %s.",
      subject, chi(fm[["chisq.scaled"]], fm[["df.scaled"]]), .apa_p(fm[["pvalue.scaled"]], md),
      indexes, chi(fm[["chisq"]], fm[["df"]])
    )
  } else {
    sprintf("%s gave %s, %s, %s.", subject, chi(fm[["chisq"]], fm[["df"]]),
            .apa_p(fm[["pvalue"]], md), indexes)
  }
}

# The equality classes of the parameters of a multiple-group lavaan
# parameter table, one per row (NA for rows that are not parameters).
# lavaan holds a parameter equal across groups by a label shared between
# groups or by an equality constraint ("==") between parameter labels; two
# rows are in one class when either links them.
.sem_equal_classes <- function(pt) {
  rows <- which(nzchar(pt$plabel))
  nodes <- pt$plabel[rows]
  parent <- stats::setNames(nodes, nodes)
  find <- function(x) {
    while (parent[[x]] != x) x <- parent[[x]]
    x
  }
  unite <- function(a, b) {
    ra <- find(a)
    rb <- find(b)
    if (ra != rb) parent[[rb]] <<- ra
  }
  labels <- pt$label[rows]
  for (l in unique(labels[nzchar(labels)])) {
    same <- nodes[labels == l]
    for (x in same[-1]) unite(same[1], x)
  }
  node_of <- function(x) {
    if (x %in% nodes) return(x)
    i <- which(labels == x)
    if (length(i)) nodes[i[1]] else NA_character_
  }
  for (i in which(pt$op == "==")) {
    a <- node_of(pt$lhs[i])
    b <- node_of(pt$rhs[i])
    if (!is.na(a) && !is.na(b)) unite(a, b)
  }
  out <- rep(NA_character_, nrow(pt))
  out[rows] <- vapply(nodes, find, "")
  out
}

# The loadings and intercepts that a fitted multiple-group model does not
# hold equal across its groups, read from its parameter table rather than
# from the options it was given (issue #112). `factors` maps each factor to
# its indicators, and `labels` are the group labels in the order of the
# table's groups. One row per such parameter: `status` is "separate" (free
# in every group, with no two groups equal), "marker" (fixed at `value` in
# the groups `fixed` and free in the others, as a freed marker loading is),
# or "partly" (equal in some groups only).
.sem_freed_pt <- function(pt, factors, labels) {
  cls <- .sem_equal_classes(pt)
  out <- list()
  for (f in names(factors)) {
    for (item in factors[[f]]) {
      for (type in c("loading", "intercept")) {
        rows <- if (type == "loading") {
          which(pt$op == "=~" & pt$lhs == f & pt$rhs == item & pt$group > 0L)
        } else {
          which(pt$op == "~1" & pt$lhs == item & pt$group > 0L)
        }
        if (!length(rows)) next
        fixed <- pt$free[rows] == 0L
        free_cls <- cls[rows][!fixed]
        status <- if (all(fixed)) {
          NA_character_
        } else if (any(fixed)) {
          "marker"
        } else if (length(unique(free_cls)) == 1L) {
          NA_character_
        } else if (length(unique(free_cls)) == length(free_cls)) {
          "separate"
        } else {
          "partly"
        }
        if (is.na(status)) next
        out[[length(out) + 1L]] <- data.frame(
          item = item, type = type, status = status,
          fixed = paste(labels[pt$group[rows][fixed]], collapse = ","),
          value = if (any(fixed)) pt$ustart[rows][fixed][1] else NA_real_,
          stringsAsFactors = FALSE
        )
      }
    }
  }
  if (!length(out)) {
    return(data.frame(item = character(0), type = character(0), status = character(0),
                      fixed = character(0), value = numeric(0), stringsAsFactors = FALSE))
  }
  do.call(rbind, out)
}

.sem_freed <- function(fit, factors) {
  .sem_freed_pt(lavaan::parTable(fit), factors, lavaan::lavInspect(fit, "group.label"))
}

# The groups `groups` (lavaan labels) of a model with groups `labels`, in
# words: "in the pretested treated group", or "in every group".
.sem_where <- function(groups, labels) {
  if (length(groups) == length(labels) && length(labels) > 1L) {
    return(if (length(labels) == 2L) "in both groups" else "in every group")
  }
  sprintf("in the %s group%s", .series_and(.sem_group_names[groups]),
          if (length(groups) > 1L) "s" else "")
}

# The freed parameters of .sem_freed() in words, as the parameters and what
# was done with them, joined by `link`: with link = "", "the intercept of y4
# was estimated separately in each group"; with link = ", which", "the
# intercept of y4, which was estimated separately in each group".
# Parameters treated alike are listed together.
.freed_phrases <- function(freed, labels, link = "") {
  if (!nrow(freed)) return(character(0))
  noun <- sprintf("the %s of %s", freed$type, freed$item)
  what <- vapply(seq_len(nrow(freed)), function(i) {
    switch(freed$status[i],
      separate = "estimated separately in each group",
      partly = "held equal in only some of the groups",
      marker = {
        fixed <- strsplit(freed$fixed[i], ",", fixed = TRUE)[[1]]
        others <- setdiff(labels, fixed)
        sprintf("fixed at %s %s to set the latent scale and estimated %s",
                format(freed$value[i]), .sem_where(fixed, labels),
                if (length(others) == 1L) {
                  sprintf("freely in the %s group", .sem_group_names[[others]])
                } else {
                  "separately in each of the other groups"
                })
      })
  }, "")
  vapply(unique(what), function(w) {
    nouns <- noun[what == w]
    sprintf("%s%s %s %s", .series_and(nouns), link, if (length(nouns) > 1L) "were" else "was", w)
  }, "", USE.NAMES = FALSE)
}

# ", except the intercept of y4, which was estimated separately in each
# group (partial invariance; Byrne et al., 1989)", or "" with nothing freed.
.freed_clause <- function(freed, labels) {
  phrases <- .freed_phrases(freed, labels, link = ", which")
  if (!length(phrases)) return("")
  sprintf(", except %s (partial invariance; Byrne et al., 1989)",
          paste(phrases, collapse = ", and "))
}

# How the scale of latent variable `factor` is set in a fitted model: its
# variance (or, for an outcome, its residual variance) fixed at 1, or a
# marker loading fixed at 1, with the groups where it is fixed.
.sem_scale <- function(pt, factor, labels) {
  var_fixed <- pt$op == "~~" & pt$lhs == factor & pt$rhs == factor & pt$free == 0L &
    pt$group > 0L
  if (any(var_fixed)) {
    return(list(type = "variance", groups = labels[sort(unique(pt$group[var_fixed]))]))
  }
  load_fixed <- pt$op == "=~" & pt$lhs == factor & pt$free == 0L & pt$group > 0L
  item <- pt$rhs[load_fixed][1]
  list(type = "marker", item = item,
       groups = labels[sort(unique(pt$group[load_fixed & pt$rhs == item]))])
}

# Each invariance criterion's decision: "supported scalar invariance",
# "supported only metric invariance", or no decision when a statistic was
# unavailable. `target` is "scalar" or "partial scalar".
.invariance_verdicts <- function(supported, target) {
  vapply(supported, function(level) {
    if (level == "undetermined") {
      "reached no decision, because a statistic could not be computed"
    } else if (level == target) {
      sprintf("supported %s invariance", target)
    } else {
      sprintf("supported only %s invariance", level)
    }
  }, "")
}

.chisq_criterion <- function(scaled) {
  if (scaled) {
    "the scaled chi-square difference test (Satorra & Bentler, 2001)"
  } else {
    "the chi-square difference test"
  }
}

# The method sentence on the invariance check of fit_solomon_sem_latent(),
# with its references. `n_items` is the number of posttest indicators; the
# check needs at least three. `freed` is .sem_freed() of the four-group
# model; whether the check freed the same parameters is read from the
# check's own scalar model.
.latent_check_sentence <- function(fit, n_items, freed) {
  inv <- fit$invariance
  if (is.null(inv)) {
    text <- if (n_items < 3L) {
      "Measurement invariance was not tested, because the test needs at least three indicators."
    } else {
      "Measurement invariance was not tested in this analysis."
    }
    return(list(text = text, refs = character(0)))
  }
  target <- if (is.null(inv$partial)) "scalar" else "partial scalar"
  verdict <- .invariance_verdicts(inv$supported, target)
  support <- inv$supported == target
  # Read from the check's fitted models, not from its stored flag (issue
  # #133); see .invariance_scaled().
  scaled <- .invariance_scaled(inv$fits)
  scalar <- inv$fits$scalar
  freed_check <- .sem_freed(scalar, stats::setNames(list(inv$items),
                                                    .sem_factor_name(scalar)))
  key <- function(x) sort(paste(x$type, x$item))
  freed_note <- if (!nrow(freed_check)) {
    if (nrow(freed)) ", with no parameters freed" else ""
  } else if (identical(key(freed_check), key(freed))) {
    ", with the same parameters freed"
  } else {
    sprintf(", with %s freed", .series_and(sprintf("the %s of %s", freed_check$type,
                                                   freed_check$item)))
  }
  tested <- sprintf(
    "Measurement invariance was tested by comparing configural, metric, and scalar models in sequence%s (Vandenberg & Lance, 2000)",
    freed_note
  )
  criteria <- if (identical(verdict[["chisq"]], verdict[["chen2007"]])) {
    sprintf("%s and the change in fit (Chen, 2007) both %s", .chisq_criterion(scaled),
            verdict[["chisq"]])
  } else {
    sprintf("%s %s, and the change in fit (Chen, 2007) %s", .chisq_criterion(scaled),
            verdict[["chisq"]], verdict[["chen2007"]])
  }
  text <- if (all(support)) {
    sprintf("%s; %s.", tested, criteria)
  } else {
    sprintf("%s: %s, so %s the %s invariance that the latent mean contrasts assume.",
            tested, criteria,
            if (any(support)) "only one criterion supported" else "neither criterion supported",
            target)
  }
  list(text = text, refs = c("chen2007", if (scaled) "satorra2001"))
}

# The factor of a one-factor lavaan model, such as the F of
# invariance_solomon().
.sem_factor_name <- function(fit) {
  pt <- lavaan::parTable(fit)
  unique(pt$lhs[pt$op == "=~"])[1]
}

# The identification of the latent ANCOVA of fit_solomon_sem_latent() and
# the unit of its adjusted effect, read from its parameter table `ptp`
# (groups `labels_pre`). `post_scale` and `labels` are the scale and group
# labels of the four-group model, whose contrasts may be in another unit.
# With std_lv = TRUE, lavaan fixes the latent pretest mean and variance and
# the residual variance of the latent posttest in the first group (P1), so
# the effect is in residual standard deviations of the latent posttest.
.ancova_identification <- function(ptp, labels_pre, post_scale, labels) {
  where <- function(g) .sem_where(g, labels_pre)
  pre_scale <- .sem_scale(ptp, "PRE", labels_pre)
  anc_scale <- .sem_scale(ptp, "POST", labels_pre)
  mean_fixed <- ptp$op == "~1" & ptp$lhs == "PRE" & ptp$free == 0L & ptp$group > 0L
  mean_groups <- labels_pre[sort(unique(ptp$group[mean_fixed]))]
  pre <- if (pre_scale$type == "variance" && setequal(pre_scale$groups, mean_groups)) {
    sprintf("the latent pretest mean at 0 and its variance at 1 %s", where(mean_groups))
  } else {
    c(if (length(mean_groups)) sprintf("the latent pretest mean at 0 %s", where(mean_groups)),
      if (pre_scale$type == "variance") {
        sprintf("the latent pretest variance at 1 %s", where(pre_scale$groups))
      } else {
        sprintf("the loading of %s at 1 %s", pre_scale$item, where(pre_scale$groups))
      })
  }
  post <- if (anc_scale$type == "variance") {
    sprintf("the residual variance of the latent posttest at 1 %s", where(anc_scale$groups))
  } else {
    sprintf("the loading of %s at 1 %s", anc_scale$item, where(anc_scale$groups))
  }
  fixed <- c(pre, post, "the latent posttest intercept at 0 in the pretested control group")
  unit <- if (anc_scale$type == "variance") {
    sprintf(paste0(
      "the adjusted effect is therefore in residual standard deviations of the latent posttest, ",
      "given the latent pretest, %s, not in the unit of the four-group contrasts"
    ), where(anc_scale$groups))
  } else {
    all_anc <- length(anc_scale$groups) == length(labels_pre)
    same <- post_scale$type == "marker" && identical(post_scale$item, anc_scale$item) &&
      (if (all_anc) length(post_scale$groups) == length(labels) else
        identical(sort(post_scale$groups), sort(anc_scale$groups)))
    sprintf("the adjusted effect is therefore on the scale of %s%s, %s",
            anc_scale$item, if (all_anc) "" else paste0(" ", where(anc_scale$groups)),
            if (same) "as are the four-group contrasts" else "not that of the four-group contrasts")
  }
  sprintf("For identification, the model fixed %s; %s.", .series_and(fixed), unit)
}

# Report for fit_solomon_sem_latent() (issue #112). The invariance sentence
# follows the fit's own constraints and check rather than asserting scalar
# invariance.
.report_sem_latent <- function(fit, digits, md) {
  .stop_former_sem_labels(fit$effects, "fit_solomon_sem_latent")
  .stop_former_sem_labels(fit$effects_pre, "fit_solomon_sem_latent")
  .need_lavaan()
  s <- fit$settings
  level <- .latent_conf_level(fit)
  fp <- fit$fit
  # A result without the four-group model, as when it was removed to make
  # the result smaller, or with something else in its place, stops here
  # with a message, as in .report_sem(); it failed inside lavaan before
  # (issue #161). `fit$fit` also finds a model stored under its former
  # name, `fit_post`.
  if (!inherits(fp, "lavaan")) {
    stop(paste(
      "report_solomon() needs the lavaan model that fit_solomon_sem_latent() stores in `fit`:",
      "it reads the lavaan version, the indicators and constraints, the group sizes, and the",
      "global fit from it and checks the estimator against it. This result does not hold that",
      "model; fit it again with fit_solomon_sem_latent()."
    ), call. = FALSE)
  }
  est <- .sem_estimator(s$estimator, fp)
  refs <- c(.solomon_function_refs$fit_solomon_sem_latent, est$refs)
  pt <- lavaan::parTable(fp)
  items <- unique(pt$rhs[pt$op == "=~" & pt$lhs == "POST"])

  # The latent scale, read from the fitted model: a latent variance fixed at
  # 1 (std_lv = TRUE fixes it in the first group only once the loadings are
  # equal) or a marker loading fixed at 1 (in the first group only when
  # partial_post frees it).
  labels <- lavaan::lavInspect(fp, "group.label")
  post_scale <- .sem_scale(pt, "POST", labels)
  all_groups <- length(post_scale$groups) == length(labels)
  scale <- if (post_scale$type == "variance") {
    if (all_groups) {
      "and the latent variance at 1 in every group"
    } else {
      sprintf("and the latent variance at 1 %s; the contrasts are therefore in standard deviations of the latent posttest in %s",
              .sem_where(post_scale$groups, labels),
              if (length(post_scale$groups) > 1L) "those groups" else "that group")
    }
  } else if (all_groups) {
    sprintf("and the loading of %s at 1, which puts the latent posttest on the scale of %s",
            post_scale$item, post_scale$item)
  } else {
    sprintf("and the loading of %s at 1 %s, which puts the latent posttest on the scale of %s in %s",
            post_scale$item, .sem_where(post_scale$groups, labels), post_scale$item,
            if (length(post_scale$groups) > 1L) "those groups" else "that group")
  }

  # The freed parameters come from the fitted model, not from the options,
  # so that the report states what lavaan estimated.
  freed_post <- .sem_freed(fp, list(POST = items))
  if (nrow(freed_post)) refs <- c(refs, "byrne1989")
  check <- .latent_check_sentence(fit, length(items), freed_post)
  refs <- c(refs, check$refs)

  method <- c(
    sprintf(paste0(
      "Latent posttest means were compared across the four Solomon groups in a multiple-group ",
      "structural equation model in which %s posttest indicators (%s) measured one latent ",
      "posttest, fitted with %s by %s, using full-information maximum likelihood for missing ",
      "indicator values."
    ), .number_word(length(items)), .series_and(items), est$software, est$text),
    sprintf(paste0(
      "The loadings and intercepts of the indicators were constrained to be equal across the ",
      "four groups, the scalar measurement invariance that latent mean comparisons require ",
      "(Meredith, 1993; Vandenberg & Lance, 2000)%s."
    ), .freed_clause(freed_post, labels)),
    sprintf(paste0(
      "For identification, the latent posttest mean of the unpretested control group was ",
      "fixed at 0, %s."
    ), scale),
    check$text,
    "The contrasts between latent means were tested with Wald z tests."
  )

  eff <- as.data.frame(fit$effects)
  # The treatment contrasts, then the pretest effects, which are differences
  # between latent means too (issue #110).
  treatment <- eff[!eff$contrast %in% .solomon_pretest_order, , drop = FALSE]
  results <- c(
    .sem_fit_sentence("The four-group model", fp, est$scaled, digits, md),
    paste(c(
      .contrast_sentences(treatment, level, digits, md, "z"),
      .pretest_sentence(eff, level, digits, md,
                        prefix = "The pretest effect on the latent posttest")
    ), collapse = " ")
  )

  if (!is.null(fit$fit_pre)) {
    refs <- c(refs, "huck1973")
    ptp <- lavaan::parTable(fit$fit_pre)
    labels_pre <- lavaan::lavInspect(fit$fit_pre, "group.label")
    pre_items <- unique(ptp$rhs[ptp$op == "=~" & ptp$lhs == "PRE"])
    freed_pre <- .sem_freed_pt(ptp, list(PRE = pre_items, POST = items), labels_pre)
    if (nrow(freed_pre)) refs <- c(refs, "byrne1989")
    method <- c(method, sprintf(paste0(
      "A latent analysis of covariance in the two pretested groups (Huck & Sandler, 1973) ",
      "regressed the latent posttest on a latent pretest measured by %s indicators (%s), with ",
      "a common slope. The loadings and intercepts of the pretest and posttest indicators were ",
      "constrained to be equal in the two groups%s. %s The invariance of this model was not tested."
    ), .number_word(length(pre_items)), .series_and(pre_items),
    .freed_clause(freed_pre, labels_pre), .ancova_identification(ptp, labels_pre, post_scale, labels)))
    e <- fit$effects_pre[fit$effects_pre$contrast == "Treatment | pretested", , drop = FALSE][1, ]
    results <- c(results, paste(
      .sem_fit_sentence("The latent analysis of covariance", fit$fit_pre, est$scaled, digits, md),
      sprintf(
        "In it, the treatment effect among pretested participants, adjusted for the latent pretest, was %s, %s, %s, %s.",
        .apa_num(e$estimate, digits), .apa_ci(e$conf.low, e$conf.high, level, digits),
        .apa_stat(e$statistic, Inf, md, "z", digits), .apa_p(e$p.value, md)
      )
    ))
  }

  list(method = paste(method, collapse = " "), results = results, table = eff, refs = refs,
       cells = .sem_group_sizes(fp))
}

# Report for invariance_solomon() (issue #112): the minimal information
# Putnick and Bornstein (2016) propose, namely the group sizes, the handling
# of missing data, the criteria, and each model's fit with the comparisons
# and decisions.
.report_invariance <- function(fit, digits, md) {
  .need_lavaan()
  configural <- fit$fits$configural
  est <- .sem_estimator(fit$estimator, configural)
  # Read from the fitted models, not from the stored flag (issue #133); see
  # .invariance_scaled().
  scaled_diff <- .invariance_scaled(fit$fits)
  partial <- fit$partial
  target <- if (is.null(partial)) "scalar" else "partial scalar"
  items <- fit$items
  cut <- fit$cutoffs
  # The freed parameters as the scalar model estimated them.
  scalar <- fit$fits$scalar
  freed <- .sem_freed(scalar, stats::setNames(list(items), .sem_factor_name(scalar)))
  labels <- lavaan::lavInspect(scalar, "group.label")
  refs <- c(.solomon_function_refs$invariance_solomon, est$refs,
            if (nrow(freed)) "byrne1989")
  if (!scaled_diff) refs <- setdiff(refs, "satorra2001")

  n_total <- sum(fit$sizes)
  equal <- length(unique(fit$sizes)) == 1L
  setting <- if (n_total > 300 && equal) {
    "for a total N above 300 with equal group sizes"
  } else if (n_total <= 300 && !equal) {
    "for a total N of 300 or less with unequal group sizes"
  } else {
    paste("for a total N of 300 or less with unequal group sizes, the smaller of",
          "Chen's two sets, as Chen gives none for these sample sizes")
  }

  method <- paste(c(
    sprintf(paste0(
      "Measurement invariance (Meredith, 1993) of %s indicators (%s) across the four Solomon ",
      "groups was tested with multiple-group confirmatory factor analyses, fitted with %s by ",
      "%s, using full-information maximum likelihood for missing values."
    ), .number_word(length(items)), .series_and(items), est$software, est$text),
    paste0(
      "Configural, metric (equal loadings), and scalar (equal loadings and intercepts) models ",
      "were fitted in sequence, and each was compared with the one before it (Vandenberg & ",
      "Lance, 2000)."
    ),
    if (nrow(freed)) {
      sprintf("In the metric and scalar models, %s (partial invariance; Byrne et al., 1989).",
              paste(.freed_phrases(freed, labels), collapse = ", and "))
    },
    sprintf(paste0(
      "Noninvariance was judged by %s at alpha = %s and by the change in fit: a drop in CFI of ",
      "at least %s together with a rise in RMSEA of at least %s or in SRMR of at least %s ",
      "(loadings) or %s (intercepts), the cutoffs of Chen (2007) %s."
    ), .chisq_criterion(scaled_diff), sub("^0", "", format(fit$alpha)), .apa_unit(cut$cfi),
    .apa_unit(cut$rmsea), .apa_unit(cut$srmr[["metric"]]), .apa_unit(cut$srmr[["scalar"]]),
    setting),
    if (est$scaled) {
      paste("Each model's chi-square test is the scaled one, given with the unscaled maximum",
            "likelihood chi-square, from which the CFI and RMSEA are computed.")
    }
  ), collapse = " ")

  # Each model's chi-square test with its p-value: under MLR, the scaled
  # statistic, as in the fit sentence of fit_solomon_sem_latent(), with the
  # unscaled one whose CFI and RMSEA are reported.
  m <- fit$models
  saturated <- m$df == 0
  test_stats <- function(i, what) {
    if (isTRUE(saturated[i])) return(stats::setNames(rep(NA_real_, length(what)), what))
    fm <- lavaan::fitMeasures(fit$fits[[m$model[i]]], what)
    stats::setNames(as.numeric(fm), what)
  }
  chi_cols <- c("pvalue", if (est$scaled) c("chisq.scaled", "df.scaled", "pvalue.scaled"))
  chisq_tests <- do.call(rbind, lapply(seq_len(nrow(m)), test_stats, what = chi_cols))
  chi_text <- function(stat, d) .apa_omnibus(stat, d, NA, "chisq", md, digits)
  model_phrase <- vapply(seq_len(nrow(m)), function(i) {
    if (isTRUE(saturated[i])) {
      return(sprintf("the %s model, with no degrees of freedom, fit exactly", m$model[i]))
    }
    test <- if (est$scaled) {
      sprintf("a scaled %s, %s (unscaled %s)",
              chi_text(chisq_tests[i, "chisq.scaled"], chisq_tests[i, "df.scaled"]),
              .apa_p(chisq_tests[i, "pvalue.scaled"], md), chi_text(m$chisq[i], m$df[i]))
    } else {
      sprintf("%s, %s", chi_text(m$chisq[i], m$df[i]), .apa_p(chisq_tests[i, "pvalue"], md))
    }
    sprintf("the %s model gave %s, CFI = %s, RMSEA = %s, and SRMR = %s", m$model[i], test,
            .apa_unit(m$cfi[i]), .apa_unit(m$rmsea[i]), .apa_unit(m$srmr[i]))
  }, "")
  models <- paste0(.capitalize(paste(model_phrase[-length(model_phrase)], collapse = "; ")),
                   "; and ", model_phrase[length(model_phrase)], ".")

  tt <- fit$tests
  step <- function(i, what) {
    chi <- if (is.na(tt$chisq_diff[i])) {
      sprintf("the %schi-square difference could not be computed", if (scaled_diff) "scaled " else "")
    } else {
      sprintf("%s\u0394%s, %s", if (scaled_diff) "a scaled " else "",
              .apa_omnibus(tt$chisq_diff[i], tt$df_diff[i], NA, "chisq", md, digits),
              .apa_p(tt$p.value[i], md))
    }
    sprintf("%s gave %s, \u0394CFI = %s, \u0394RMSEA = %s, and \u0394SRMR = %s", what, chi,
            .apa_unit(tt$delta_cfi[i]), .apa_unit(tt$delta_rmsea[i]), .apa_unit(tt$delta_srmr[i]))
  }
  steps <- paste0(
    step(1L, "Constraining the loadings to be equal (metric against configural)"), "; ",
    step(2L, "constraining the intercepts as well (scalar against metric)"), "."
  )

  verdict <- .invariance_verdicts(fit$supported, target)
  chisq_test <- if (scaled_diff) "The scaled chi-square difference test" else "The chi-square difference test"
  decisions <- if (identical(verdict[["chisq"]], verdict[["chen2007"]])) {
    sprintf("%s and the change in fit both %s.", chisq_test, verdict[["chisq"]])
  } else {
    sprintf("%s %s, and the change in fit %s.", chisq_test, verdict[["chisq"]],
            verdict[["chen2007"]])
  }

  na_row <- tt[1L, , drop = FALSE]
  na_row[] <- NA
  tests <- as.data.frame(chisq_tests)
  names(tests) <- sub(".", "_", names(tests), fixed = TRUE)
  table <- cbind(m[c("model", "chisq", "df")], tests, m[c("cfi", "rmsea", "srmr")],
                 compared_with = c(NA, "configural", "metric"),
                 rbind(na_row, tt)[, setdiff(names(tt), "comparison")])
  rownames(table) <- NULL

  list(method = method, results = c(models, steps, decisions), table = table, refs = refs,
       cells = .sem_group_sizes(configural))
}

# Baseline report for a design with several treatments: the pretests of
# each treatment's pretested group against those of the pretested control
# group (baseline_solomon() with `control`). As in the four-group report,
# the t tests are given only for groups not formed by random assignment
# (issue #192).
.report_baseline_ngroup <- function(fit, digits, md) {
  conditions <- fit$conditions$condition[order(fit$conditions$role != "control")]
  design <- .ngroup_design_parts(conditions)
  g <- fit$groups
  cmp <- fit[["comparisons"]]
  tested <- identical(.baseline_assignment(fit), "nonrandom")
  m_sym <- if (md) "*M*" else "M"
  sd_sym <- if (md) "*SD*" else "SD"
  method <- paste(
    "Baseline equivalence of the pretested arms was examined by comparing the pretest",
    "scores of each treatment's pretested group with those of the pretested control group,",
    "with Hedges's g and a noncentral-t interval (Cumming & Finch, 2001; Kelley, 2007).",
    "Each comparison used only the two groups it compared, and the",
    if (tested) "p-values" else "confidence intervals",
    "were not adjusted for the number of comparisons."
  )
  scores <- sprintf(
    "the %s group scored %s = %s (%s = %s)", sub("^Pretested, ", "", g$group),
    m_sym, .apa_num(g$mean, digits), sd_sym, .apa_num(g$sd, digits)
  )
  differences <- vapply(seq_len(nrow(cmp)), function(i) {
    r <- cmp[i, ]
    sprintf(
      "The difference of %s was %s, %s, %sg = %s, %s.",
      .comparison_clause(r$comparison), .apa_num(r$difference, digits),
      .apa_ci(r$conf.low, r$conf.high, fit$conf_level, digits),
      if (tested) .baseline_test(r, digits, md) else "",
      .apa_num(r[["g"]], digits), .apa_ci(r$g.low, r$g.high, fit$conf_level, digits)
    )
  }, "")
  list(
    method = method,
    results = c(
      sprintf("At pretest, %s.", .series_and(scores)),
      differences,
      "The unpretested arms have no pretest, so their baseline could not be checked."
    ),
    # The table holds the values that the sentences give.
    table = if (tested) cmp else cmp[setdiff(names(cmp), c("statistic", "df", "p.value"))],
    refs = c(.solomon_function_refs$baseline_solomon, design$refs),
    cells = NULL,
    groups = design$groups,
    design_text = design$design_text
  )
}

# The t test of a baseline difference, with the comma that follows it.
.baseline_test <- function(r, digits, md) {
  sprintf("%s, %s, ", .apa_stat(r$statistic, r$df, md, "t", digits), .apa_p(r$p.value, md))
}

.report_baseline <- function(fit, digits, md) {
  # A design with several treatments has one comparison for each treatment.
  # `[[` matches the name exactly; `$` would match it partially.
  if (!is.null(fit[["comparisons"]])) {
    return(.report_baseline_ngroup(fit, digits, md))
  }
  g <- fit$groups
  tested <- identical(.baseline_assignment(fit), "nonrandom")
  method <- paste(
    "Baseline equivalence of the pretested arms was examined by comparing their pretest",
    "scores, with Hedges's g and a noncentral-t interval (Cumming & Finch, 2001; Kelley, 2007)."
  )
  results <- c(
    sprintf(
      "At pretest, the treated group scored %s = %s (%s = %s) and the control group %s = %s (%s = %s), a difference of %s, %s, %sg = %s, %s.",
      if (md) "*M*" else "M", .apa_num(g$mean[1], digits), if (md) "*SD*" else "SD", .apa_num(g$sd[1], digits),
      if (md) "*M*" else "M", .apa_num(g$mean[2], digits), if (md) "*SD*" else "SD", .apa_num(g$sd[2], digits),
      .apa_num(fit$difference, digits), .apa_ci(fit$conf.low, fit$conf.high, fit$conf_level, digits),
      if (tested) .baseline_test(fit, digits, md) else "",
      .apa_num(fit$g, digits), .apa_ci(fit$g.low, fit$g.high, fit$conf_level, digits)
    ),
    "The unpretested arms have no pretest, so their baseline could not be checked."
  )
  list(method = method, results = results, table = fit$groups,
       refs = .solomon_function_refs$baseline_solomon, cells = NULL)
}

# "a", "a and b", or "a, b, and c".
.series_and <- function(x) {
  if (length(x) <= 1L) return(paste(x))
  if (length(x) == 2L) return(paste(x, collapse = " and "))
  paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
}

.mi_offset_phrase <- function(delta, digits) {
  groups <- .solomon_group_labels[delta != 0]
  values <- .apa_num(delta[delta != 0], digits)
  if (length(unique(values)) == 1L) {
    sprintf("%s in the %s group%s", values[1L], .series_and(groups),
            if (length(groups) > 1L) "s" else "")
  } else {
    paste(sprintf("%s in the %s group", values, groups), collapse = "; ")
  }
}

.mi_method <- function(x, pretest, robust, m) {
  missing <- sum(x$missing)
  total <- sum(x$n)
  sprintf(
    paste0(
      "Missing posttests (%d of %d, %.1f%%) were multiply imputed (m = %d) with a normal ",
      "linear regression fitted separately in each Solomon group%s (Carpenter et al., 2023). ",
      "Each completed data set was analyzed with a linear model containing treatment, pretesting, ",
      "and their interaction%s, with %s, and the estimates were combined with Rubin's rules, ",
      "using the small-sample degrees of freedom of Barnard and Rubin (1999, as cited in van Buuren, 2018)."
    ),
    missing, total, 100 * missing / total, m,
    if (pretest) ", on the pretest in the pretested groups" else "",
    if (pretest) ", adjusting for the pretest score among pretested participants (Lin, 2013; Newman et al., 1990)" else "",
    if (robust == "HC3") "HC3 heteroskedasticity-consistent standard errors" else "model-based standard errors"
  )
}

.report_mi <- function(fit, digits, md) {
  refs <- .solomon_function_refs$fit_solomon_mi
  method <- .mi_method(fit$missing, fit$pretest, fit$robust, fit$m)
  method <- paste(method, if (all(fit$delta == 0)) {
    "The imputations assumed the posttests were missing at random."
  } else {
    refs <- c(refs, "white2011")
    sprintf(paste0(
      "As a sensitivity analysis, the imputed posttests were shifted by %s, a delta-adjusted ",
      "pattern-mixture analysis (Carpenter et al., 2023; White et al., 2011)."
    ), .mi_offset_phrase(fit$delta, digits))
  })
  if (fit$robust == "HC3") refs <- c(refs, "mackinnon1985", "long2000")
  if (fit$pretest) refs <- c(refs, "lin2013", "newman1990")
  method <- paste(c(method, .hc3_leverage_sentence(fit$hc3_leverage, fit$effects)),
                  collapse = " ")
  list(
    method = method,
    results = .contrast_sentences(fit$effects, fit$conf_level, digits, md),
    table = fit$effects,
    refs = refs,
    cells = .cell_counts(fit$data$treat, fit$data$pretested)
  )
}

.report_tipping <- function(fit, digits, md) {
  refs <- c(.solomon_function_refs$tipping_point_solomon, "vanbuuren2018")
  if (fit$robust == "HC3") refs <- c(refs, "mackinnon1985", "long2000")
  r <- fit$results
  pretest <- isTRUE(fit$pretest)
  method <- paste(
    .mi_method(fit$missing, pretest, fit$robust, fit$m),
    sprintf(paste0(
      "In a tipping-point sensitivity analysis (White et al., 2011; Little et al., 2012), ",
      "the imputed posttests of the %s group%s were shifted by offsets from %s to %s ",
      "(%s to %s pooled within-group standard deviations of the observed posttests)."
    ), .series_and(fit$groups), if (length(fit$groups) > 1L) "s" else "",
    .apa_num(min(r$delta), digits), .apa_num(max(r$delta), digits),
    .apa_num(min(r$delta_sd), 2), .apa_num(max(r$delta_sd), 2))
  )
  base <- r[r$delta == 0, ]
  level <- 1 - fit$alpha
  results <- sprintf(
    "Assuming the posttests were missing at random, %s was %s, %s, %s.",
    .contrast_phrase(fit$contrast), .apa_num(base$estimate, digits),
    .apa_ci(base$conf.low, base$conf.high, level, digits), .apa_p(base$p.value, md)
  )
  sig <- if (md) "*p*" else "p"
  for (side in c("negative", "positive")) {
    tp <- fit$tipping[[side]]
    results <- c(results, if (is.na(tp)) {
      sprintf("Its statistical significance at alpha = %s did not change for any %s offset tried.",
              sub("^0", "", format(fit$alpha)), side)
    } else {
      row <- r[r$delta == tp, ]
      # Significant at both offsets: the estimate has the opposite sign.
      change <- if (base$significant && row$significant) {
        "It was statistically significant at alpha = %s with the opposite sign at an offset of %s (%s SD), where the estimate was %s, %s."
      } else {
        "Its statistical significance at alpha = %s changed at an offset of %s (%s SD), where the estimate was %s, %s."
      }
      sprintf(change, sub("^0", "", format(fit$alpha)), .apa_num(tp, digits),
              .apa_num(fit$tipping_sd[[side]], 2), .apa_num(row$estimate, digits),
              .apa_p(row$p.value, md))
    })
  }
  if (pretest) refs <- c(refs, "lin2013", "newman1990")
  list(
    method = method,
    results = results,
    table = r,
    refs = refs,
    cells = .cell_counts(fit$data$treat, fit$data$pretested)
  )
}

.report_mmrm <- function(fit, digits, md) {
  refs <- .solomon_function_refs$fit_solomon_mmrm
  kr <- fit$df_method == "kenward-roger"
  refs <- c(refs, if (kr) "fitzmaurice2011" else "satterthwaite1946")
  if (fit$pretest) refs <- c(refs, "lin2013", "newman1990")
  method <- paste0(
    "Posttest outcomes at ", length(fit$occasions), " occasions were analyzed with a mixed model ",
    "for repeated measures (Mallinckrodt et al., 2008) containing occasion, treatment, pretesting, ",
    "and all their interactions",
    if (fit$pretest) ", adjusting for the pretest score among pretested participants separately at each occasion (Lin, 2013; Newman et al., 1990)" else "",
    ", with ", if (fit$covariance == "unstructured") "an unstructured" else paste("a", fit$covariance),
    " within-participant covariance",
    if (fit$grouped) " estimated separately for pretested and unpretested participants" else "",
    " by restricted maximum likelihood (Laird & Ware, 1982). Tests used ",
    if (kr) "Kenward-Roger degrees of freedom (Kenward & Roger, 1997, as cited in Fitzmaurice et al., 2011)"
    else "Satterthwaite (1946) degrees of freedom",
    ". The model was fitted with the mmrm package (Sabanes Bove et al., 2026) and assumes that ",
    "missing posttests are missing at random",
    # With pretested participants who have no posttest at any occasion, the
    # pretest effects rest on the center's assumption instead (issue #135).
    if (isTRUE(fit$pretest_sensitivity$differ)) {
      ", except for the pretest effects, whose assumption is that of the pretest center (below)."
    } else {
      "."
    }
  )
  eff <- fit$effects
  results <- unlist(lapply(unique(eff$occasion), function(o) {
    e <- eff[eff$occasion == o, ]
    treatment <- e[!e$contrast %in% .solomon_pretest_order, , drop = FALSE]
    s <- .contrast_sentences(treatment, fit$conf_level, digits, md)
    change <- treatment$contrast == "Change in Pretest x Treatment"
    s[!change] <- paste0("At occasion ", o, ", ", sub("^(.)", "\\L\\1", s[!change], perl = TRUE))
    s[change] <- sub("^Change in Pretest x Treatment",
                     sprintf("The change in the Pretest x Treatment interaction from occasion %s to occasion %s",
                             fit$occasions[1], fit$occasions[length(fit$occasions)]), s[change])
    c(s, .pretest_sentence(e, fit$conf_level, digits, md, .null_na(fit$pretest_mean),
                           prefix = sprintf("At occasion %s, the pretest effect", o),
                           pretest_center = fit$pretest_center))
  }))
  # The two pretest centers and the attrition at the last occasion, when
  # posttests are missing (issue #135).
  # Pretest x Treatment adjusted and unadjusted for the pretest at each
  # occasion and its change (issue #143).
  sc <- fit$sensitization_check
  first <- fit$occasions[1]
  last <- fit$occasions[length(fit$occasions)]
  sensitization <- .report_sensitization_sentences(sc, fit$conf_level, digits, md, function(r) {
    if (r$contrast == "Change in Pretest x Treatment") {
      sprintf("for its change from occasion %s to occasion %s", first, last)
    } else {
      sprintf("at occasion %s", r$occasion)
    }
  }, dropped = .n_dropped_for_pretest(fit))
  results <- c(results, sensitization,
               .mmrm_center_sentences(fit, digits, md),
               .attrition_sentences(.mmrm_attrition(fit), is.finite(.null_na(fit$pretest_mean)),
                                    sprintf("At occasion %s%s, posttests were missing", last,
                                            .mmrm_excluded_phrase(fit, ", ")),
                                    differ = isTRUE(fit$pretest_sensitivity$differ)))
  # The participants analyzed: those with a posttest at some occasion and,
  # if pretested, a pretest. `fit$data` also holds those without any
  # posttest.
  analyzed <- unique(stats::model.frame(fit$model)[c("id", "treat", "pretested")])
  list(method = method, results = results, table = .report_sensitization_table(eff, sc, "occasion"),
       refs = c(refs, .report_sensitization_refs(sc, sensitization)),
       cells = .cell_counts(analyzed$treat, analyzed$pretested))
}

# Report for Solomon's (1949) improvement-score analysis (class
# solomon_1949, issue #111): his inferred pretest, the improvements, and the
# interaction I, with the fact that he gave no test for it. The three-group
# design has its own design statement and group labels.
.report_1949 <- function(fit, digits, md) {
  g <- fit$groups
  four <- identical(fit$design, "four-group")
  k <- nrow(g)
  I <- if (md) "*I*" else "I"
  d <- if (md) sprintf("*d*~%d~", seq_len(k)) else sprintf("d%d", seq_len(k))
  formula <- if (four) {
    sprintf("%s = %s - (%s + %s - %s)", I, d[1], d[2], d[3], d[4])
  } else {
    sprintf("%s = %s - (%s + %s)", I, d[1], d[2], d[3])
  }
  inferred <- if (identical(fit$inferred_method, "pooled")) {
    "the mean of the pooled pretested groups (Solomon, 1949, p. 141)"
  } else {
    "the average of the two pretested groups' pretest means, as in Solomon's tables"
  }
  method <- paste(
    sprintf("Solomon's (1949) improvement-score analysis of the %s design was reproduced.", fit$design),
    sprintf(paste0(
      "The pretest mean of %s was inferred as %s, and each group's ",
      "improvement was its posttest mean minus its observed or inferred pretest mean."
    ), if (four) "the unpretested groups" else "Control Group II", inferred),
    sprintf("The interaction is %s (Solomon, 1949, p. %d), where %s are the improvements of the experimental group and Control Groups %s.",
            formula, if (four) 147L else 143L, .series_and(d),
            if (four) "I, II, and III" else "I and II")
  )
  results <- c(
    sprintf("The inferred pretest mean was %s. The improvements were %s, and the interaction was %s = %s.",
            .apa_num(fit$inferred_pretest, digits),
            .series_and(sprintf("%s = %s", d, .apa_num(g$change, digits))), I,
            .apa_num(fit$I, digits)),
    if (four) {
      sprintf("The interaction equals the posttest interaction contrast, %s, less the pretest difference between the two pretested groups, %s.",
              .apa_num(fit$posttest_contrast, digits), .apa_num(fit$pretest_difference, digits))
    },
    # The attrition whenever a posttest is missing, and the two inferred
    # pretests when they differ (issue #135).
    .attrition_sentences(fit$attrition, FALSE),
    .solomon_1949_center_sentences(fit, digits, md),
    sprintf(paste0(
      "Solomon (1949) gave no standard error or test for %s and judged the interaction from ",
      "the variability of the scores (p. 144); Campbell and Stanley (1963/1966, p. 25) later ",
      "judged his gain-score analysis unacceptable."
    ), I)
  )
  out <- list(
    method = method,
    results = results,
    table = g,
    refs = .solomon_function_refs$fit_solomon_1949,
    cells = if (anyNA(g$n)) NULL else as.integer(g$n)
  )
  if (!four) {
    out$groups <- c("experimental", "Control I", "Control II")
    out$design_text <- paste(
      "The design was Solomon's (1949) three-group design: an experimental group and",
      "Control Group I, both pretested, and Control Group II, not pretested; the",
      "experimental group and Control Group II were trained"
    )
    # The design has one unpretested group, so it has no comparison of
    # unpretested groups to form a static-group comparison.
    out$baseline_text <- paste(
      "Baseline differences can be examined only between the experimental group and",
      "Control Group I, the two pretested groups; Control Group II has no baseline, so the",
      "pretest mean inferred for it assumes an equivalence of the groups that cannot be checked."
    )
  }
  out
}

# Reporting language for nonrandomized designs.
.nonrandom_wording <- function(x) {
  # A comparison of a design with several treatments names the conditions it
  # compares (see .ngroup_contrast_phrase()), which may both be treatments.
  x <- gsub("treatment effect (of|for) ", "difference \\1 ", x)
  x <- gsub("average treatment effect", "average treatment-control difference", x)
  x <- gsub("treatment effect", "treatment-control difference", x)
  x <- gsub("treatment main effect", "treatment-control main difference", x)
  x
}

# Reporting functions by result class. Each takes (fit, digits, md), where
# `md` is TRUE for markdown output, and returns a list with:
#   method       character: the sentences describing the analysis;
#   results      character: one element per paragraph of results;
#   table        data frame: the estimates reported;
#   refs         character: keys of .solomon_reference_text for every work
#                the method and results cite (report_solomon() adds
#                Solomon, 1949);
#   cells        integer counts analyzed per group, in the order of
#                `groups`, or NULL when the analysis has no group counts;
#   groups       optional character: the group labels for `cells` and for
#                `design$randomized` and `design$measurement`; NULL means
#                the four Solomon groups (pretested treatment, pretested
#                control, unpretested treatment, unpretested control);
#   design_text  optional character: the sentence naming the design,
#                without its final period; NULL means "The design was a
#                Solomon four-group design (Solomon, 1949)". For designs
#                with several treatments, .ngroup_design_parts(conditions)
#                gives `groups`, `design_text`, and its `refs`;
#   baseline_text optional character: for design$assignment = "nonrandom",
#                the sentence on which groups have a baseline; NULL means
#                the one for designs with pretested and unpretested arms,
#                whose unpretested arms form a static-group comparison;
#   left_out     optional character: sentences that follow the numbers
#                analyzed, on participants left out for a missing
#                covariate (issue #193) or a missing exposure (issue
#                #206); NULL for none. report_solomon() puts the sentence on
#                a missing treatment or pretest assignment (issue #213)
#                before them.
# The solomon_steyn handler is .report_steyn() in R/solomon_steyn.R; it is
# called through a wrapper because that file is collated after this one.
.report_handlers <- list(
  solomon_baseline = .report_baseline,
  solomon_glm = .report_glm,
  solomon_ngroup = .report_ngroup,
  solomon_steyn = function(fit, digits, md) .report_steyn(fit, digits, md),
  solomon_ml = .report_ml,
  solomon_classic = .report_classic,
  solomon_perm = .report_perm,
  solomon_marginal = .report_marginal,
  solomon_equivalence = .report_equivalence,
  solomon_fisher = .report_fisher,
  solomon_summary_fit = .report_summary_fit,
  solomon_summary_ngroup = .report_summary_ngroup,
  solomon_1949 = .report_1949,
  solomon_sem = .report_sem,
  solomon_sem_latent = .report_sem_latent,
  solomon_invariance = .report_invariance,
  solomon_mi = .report_mi,
  solomon_tipping = .report_tipping,
  solomon_mmrm = .report_mmrm
)

# ---- Design reporting ----------------------------------------------------------------

# `groups`, `design_text`, `baseline_text`, and `left_out` come from the
# report handler (see .report_handlers); NULL gives the four-group design.
.report_design <- function(cells, design, groups = NULL, design_text = NULL,
                           baseline_text = NULL, left_out = NULL) {
  four <- is.null(groups)
  if (four) {
    groups <- c("pretested treatment", "pretested control", "unpretested treatment",
                "unpretested control")
  }
  n_groups <- length(groups)
  series <- function(x) paste0(paste(x[-length(x)], collapse = ", "), ", and ", x[length(x)])
  out <- character(0)
  if (!is.null(design_text)) {
    out <- c(out, paste0(design_text, "."))
    if (!is.null(cells)) {
      out <- c(out, sprintf(
        "The numbers of participants analyzed in the %s groups were %s, respectively.",
        series(groups), series(cells)
      ))
    }
  } else if (!is.null(cells)) {
    out <- c(out, sprintf(
      "The design was a Solomon four-group design (Solomon, 1949), with %s participants analyzed in the %s groups, respectively.",
      series(cells), series(groups)
    ))
  } else {
    out <- c(out, "The design was a Solomon four-group design (Solomon, 1949).")
  }
  out <- c(out, left_out)
  if (!is.null(design$randomized)) {
    randomized <- design$randomized
    if (!is.numeric(randomized) || length(randomized) != n_groups) {
      stop(sprintf(
        "`design$randomized` must give the number assigned to each of the %s groups%s.",
        .number_word(n_groups), if (four) "" else paste0(", in the order ", series(groups))
      ), call. = FALSE)
    }
    if (is.null(cells)) {
      out <- c(out, sprintf("The numbers assigned were %s.", paste(randomized, collapse = ", ")))
    } else {
      lost <- 100 * (randomized - cells) / randomized
      out <- c(out, sprintf(
        "Of %s participants assigned to these groups, %s were analyzed (attrition of %s, respectively).",
        series(randomized), series(cells), series(sprintf("%.1f%%", lost))
      ))
    }
  }
  if (identical(design$assignment, "random")) {
    out <- c(out, sprintf("Participants were randomly assigned to the %s groups.",
                          .number_word(n_groups)))
  } else if (identical(design$assignment, "nonrandom")) {
    if (is.null(baseline_text)) {
      baseline_text <- paste(
        "Baseline differences can be examined only in the",
        "pretested arms; the unpretested arms, whose comparison isolates pretest",
        "sensitization, have no baseline and form a static-group comparison, whose",
        "groups cannot be shown to have been equivalent (Campbell & Stanley, 1963/1966)."
      )
    }
    out <- c(out, paste(
      "The groups were not formed by random assignment, so the contrasts below are",
      "differences between groups rather than treatment effects. Selection bias, the",
      "largest threat to internal validity in quasi-experimental research, and",
      "instrumentation are the threats most relevant to a nonrandomized Solomon design",
      "(Edmonds & Kennedy, 2017).", baseline_text
    ))
  }
  if (!is.null(design$plan)) {
    s <- design$plan$settings
    out <- c(out, sprintf(
      "The analysis followed an analysis plan dated %s, whose confirmatory contrast%s %s%s.",
      format(design$plan$date), if (length(s$confirmatory) > 1L) "s were" else " was",
      paste(.contrast_phrase(s$confirmatory), collapse = " and "),
      if (!is.null(s$primary_occasion)) sprintf(" at occasion %s", s$primary_occasion) else ""
    ))
  }
  if (!is.null(design$prespecified)) {
    out <- c(out, if (isTRUE(design$prespecified)) {
      "The analysis of pretest sensitization was pre-specified."
    } else {
      "The analysis of pretest sensitization was not pre-specified and is exploratory."
    })
  }
  if (!is.null(design$measurement)) {
    m <- as.character(design$measurement)
    out <- c(out, if (length(m) == 1L) {
      sprintf("Measurement: %s", m)
    } else if (length(m) == n_groups) {
      sprintf("Measurement by group: %s.", paste(sprintf("%s, %s", groups, m), collapse = "; "))
    } else {
      stop("`design$measurement` must be one description or one per group.", call. = FALSE)
    })
  }
  out
}

#' APA 7 results text for a Solomon analysis
#'
#' `r lifecycle::badge("stable")`
#' Turns a fitted Solomon analysis into APA 7 results sentences, a short
#' design statement, and the references for exactly the methods that analysis
#' used.
#'
#' @details
#' Supported objects come from [fit_solomon_glm()], [fit_solomon_ml()],
#' [fit_solomon_classic()], [fit_solomon_1949()], [perm_solomon()],
#' [marginal_solomon()], [equivalence_solomon()], [fisher_solomon()],
#' [solomon_from_summary()] (for four-group designs and for designs with
#' several treatments), [fit_solomon_sem()], [fit_solomon_sem_latent()],
#' [invariance_solomon()], [baseline_solomon()], [fit_solomon_mi()],
#' [tipping_point_solomon()], [fit_solomon_mmrm()], and [fit_solomon_steyn()].
#' The references depend
#' on the options the fit used: for example, a CR2 fit cites Bell and
#' McCaffrey (2002) and Pustejovsky and Tipton (2018), and the 1990 flow of
#' the classic analysis adds Braver and Walton Braver (1990). Every reference
#' matches the package's canonical APA 7 bibliography.
#'
#' **What the report leaves out.** Two analysis functions are not reported,
#' on purpose:
#'
#' - [stouffer_solomon()] combines the z statistics of tests computed
#'   elsewhere. Test I of the historical sequence, which is that
#'   combination, is reported with [fit_solomon_classic()].
#' - [solomon_effect_sizes()] computes effect sizes and their sampling
#'   variances to be combined in a meta-analysis of several studies, not the
#'   results of one study.
#'
#' Their help pages give the references for their methods. The design
#' checks ([validate_solomon()], [check_solomon_missing()], and
#' [check_solomon_assumptions()]), planning and power ([plan_solomon()],
#' [power_solomon()], and [analysis_plan_solomon()]), [simulate_solomon()],
#' and [compare_solomon_methods()] do not analyze a study's results and are
#' not reported either. Any other object is refused with an error.
#'
#' The design statement follows the MERIT recommendations on reporting
#' measurement in trials (French et al., 2021b): the numbers analyzed in each
#' group, attrition by group when `design$randomized` is given, whether the
#' sensitization analysis was pre-specified, and the measurement procedure
#' in each group (Recommendation 11 is to use identical measurement protocols
#' in all arms, p. 34).
#'
#' **Designs with several treatments.** For a [fit_solomon_glm()] fit with
#' `control` and three or more conditions (class `solomon_ngroup`), the
#' design statement names the treatments, the control, and the 2(k + 1)
#' groups of the design (Steyn, 2009), with the numbers analyzed in each.
#' The results give the omnibus tests of the Pretest x Condition interaction
#' and of the conditions averaged over pretest conditions, then the Solomon
#' contrasts of each comparison. The method names the omnibus test that the
#' fit computed, with its sources (see "Designs with several treatments" in
#' [fit_solomon_glm()]). The p-values of the contrasts are adjusted within
#' each contrast across the comparisons, by Holm's (1979) procedure unless
#' the fit chose another adjustment; the confidence intervals are not
#' adjusted. Comparisons defined by weights are reported with their weights. An
#' [equivalence_solomon()] test of one comparison and the
#' [baseline_solomon()] comparisons of such a design are reported with the
#' same design statement. So is a [solomon_from_summary()] analysis of the
#' design's cell statistics, whose results give the omnibus F tests of the
#' two-way analysis of variance (including the test of pretesting) and the
#' Holm-adjusted contrasts of each treatment against the control. solomonR
#' follows a pre-publication draft of Steyn (2009), which the author
#' provided; see [fit_solomon_steyn()].
#'
#' **Latent structural equation models.** For [fit_solomon_sem_latent()],
#' the report gives what the reporting standards for structural equation
#' models ask for (Appelbaum et al., 2018, Table 7): the software and its
#' version, the estimator, the handling of missing data, the numbers in each
#' group, how the latent scale was identified (the latent posttest mean of
#' the unpretested control group is fixed at 0, and a latent variance or a
#' marker loading is fixed at 1) and so the unit of the contrasts, the
#' chi-square test, the CFI, RMSEA, and SRMR, and any parameters freed for
#' partial invariance. The invariance statement follows the fit rather than
#' asserting scalar invariance: it states the constraints the model imposed,
#' names the loadings and intercepts the fitted model left free to differ
#' across groups (read from the model, not from `partial_post` and
#' `partial_pre`), and gives the result of the invariance check under each
#' criterion, including when the check did not support the invariance the
#' contrasts assume or was not run. For the latent analysis of covariance,
#' it states the constraints that identify that model and the unit of its
#' adjusted effect, which with `std_lv = TRUE` is a residual standard
#' deviation of the latent posttest, not the unit of the four-group
#' contrasts. With the default MLR estimator, the chi-square is the scaled
#' one, and the CFI and RMSEA are those of the unscaled maximum likelihood
#' chi-square, as the fit prints them; with ML, it is the maximum likelihood
#' chi-square. For [invariance_solomon()], the
#' report gives the minimal information Putnick and Bornstein (2016)
#' propose for invariance tests: the group sizes, the handling of missing
#' data, the criteria, and the fit of each model (its chi-square test, CFI,
#' RMSEA, and SRMR) with the comparisons and the decision under each
#' criterion. The reports of these functions and of [fit_solomon_sem()]
#' name the lavaan version and the estimator, MLR or ML, the two that the
#' functions accept; a fit with any other estimator, which an earlier
#' version could make, is refused. They read the version from the lavaan
#' models that the result stores and check the estimator against them, so
#' a result without those models cannot be reported. For
#' [fit_solomon_sem()] with `equal_var = TRUE`, the report gives the
#' chi-square test of the equal-variance constraint (scaled under MLR) and
#' the SRMR without the mean residuals, without a cutoff, and no CFI or
#' RMSEA; the help page of [fit_solomon_sem()] gives the reasons. The print
#' of the fit gives the same test and SRMR. The report of
#' [fit_solomon_sem()] names the test of the contrasts, which its `inference`
#' chooses, and for the ANCOVA mode whether the residual variances were held
#' equal and what was done with participants who have one score only.
#'
#' **Nonrandomized designs.** With `design$assignment = "nonrandom"`, the
#' results describe differences between groups rather than treatment
#' effects, and the design statement names the threats that random
#' assignment would otherwise control: selection bias, the largest threat to
#' internal validity in quasi-experimental research (Edmonds & Kennedy, 2017,
#' p. 7), and instrumentation, which with selection bias Edmonds and Kennedy
#' name as the threats most common in quasi-experimental Solomon designs
#' (p. 94). It adds that baseline differences can be examined only in the
#' pretested arms ([baseline_solomon()]): without random assignment the
#' unpretested arms form a static-group comparison, whose groups cannot be
#' shown to have been equivalent (Campbell & Stanley, 1963/1966, pp. 12,
#' 25). Solomon's three-group design ([fit_solomon_1949()]) has one
#' unpretested group and so no such comparison; its report says instead
#' that the pretest mean inferred for Control Group II assumes an
#' equivalence of the groups that cannot be checked. When a posttest is
#' missing and the Pretest x Treatment adjusted and unadjusted for the
#' pretest disagree (see "Which test is right" in [fit_solomon_glm()]), the
#' report says that the data cannot tell which test's assumption holds, even
#' when every unpretested participant has a posttest: a comparison of groups
#' without a pretest is open to selection bias and remains suspect without
#' random assignment (Campbell, 1957, p. 305).
#'
#' The report of a [baseline_solomon()] comparison gives the t test of the
#' pretest difference only when the comparison was made with `assignment =
#' "nonrandom"`; that help page gives the reason. If `design$assignment` is
#' given too, it must be the same, or the report stops with an error. A
#' comparison saved by an earlier version, which did not record the
#' assignment, gets the test only when `design$assignment` is `"nonrandom"`.
#'
#' **What the report does not decide.** It states results; it does not
#' interpret them. Whether the analysis was pre-specified must be supplied,
#' never inferred, and the choice of analysis, the reading of the results,
#' and the conclusions remain the researcher's responsibility.
#'
#' @param fit A fitted Solomon analysis (see Details).
#' @param design Optional list describing the design: `randomized`, the
#'   numbers assigned to the four groups (pretested treatment, pretested
#'   control, unpretested treatment, unpretested control); `prespecified`,
#'   `TRUE` or `FALSE` for whether the sensitization analysis was
#'   pre-specified; `plan`, the [analysis_plan_solomon()] result the study
#'   registered, which sets `prespecified` from the plan's confirmatory
#'   contrasts (the report of a fit of [fit_solomon_glm()], or of a test of
#'   its Pretest x Treatment by [perm_solomon()] or [equivalence_solomon()],
#'   stops when the plan's `sensitization_contrast` is not that of the
#'   fit); `measurement`, one description of the measurement
#'   procedure or one per group; and `assignment`, `"random"` or
#'   `"nonrandom"`. For a design with k treatments, `randomized` (and
#'   `measurement`, when given per group) has one entry for each of the
#'   2(k + 1) groups, in this order: the pretested treatments (in the order
#'   of the levels of `treat`), the pretested control, the unpretested
#'   treatments, and the unpretested control. For `mai2020`, that is
#'   pretested RP, pretested GS, pretested Control, unpretested RP,
#'   unpretested GS, and unpretested Control.
#' @param digits Decimal places for estimates and statistics. Default 2.
#' @param format `"text"` (default) or `"markdown"`, which italicizes
#'   statistical symbols.
#'
#' @return An object of class `solomon_report`, a list with:
#'   - `method`, `results`, and `design`: character vectors of sentences.
#'   - `table`: a data frame of the values that the sentences report. For
#'     most fits it is the `effects` table of the fit, with, for a fit with
#'     a pretest, a row for each contrast that the report gives beside it,
#'     such as `Pretest x Treatment, unadjusted` (issue #143), and for
#'     [fit_solomon_classic()] it is the rows of that table for the tests on
#'     the path. For the other results, such as [perm_solomon()],
#'     [equivalence_solomon()], and a four-group [solomon_from_summary()]
#'     result, its columns depend on the analysis. "Outside the contract" in
#'     [solomon_output] lists which results give which table.
#'   - `references`: the APA 7 reference entries, in APA order.
#'   - `format`: `"text"` or `"markdown"`.
#'
#'   To compute with the estimates, read them from the fit, with
#'   [`tidy()`][solomon_output], not from the sentences.
#'
#' @references
#' Appelbaum, M., Cooper, H., Kline, R. B., Mayo-Wilson, E., Nezu, A. M., &
#' Rao, S. M. (2018). Journal article reporting standards for quantitative
#' research in psychology: The APA Publications and Communications Board task
#' force report. *American Psychologist, 73*(1), 3–25.
#' https://doi.org/10.1037/amp0000191
#'
#' Campbell, D. T. (1957). Factors relevant to the validity of experiments in
#' social settings. *Psychological Bulletin, 54*(4), 297–312.
#' https://doi.org/10.1037/h0040950
#'
#' Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
#' quasi-experimental designs for research*. Rand McNally. (Original work
#' published 1963)
#'
#' Edmonds, W. A., & Kennedy, T. D. (2017). *An applied guide to research
#' designs: Quantitative, qualitative, and mixed methods* (2nd ed.). SAGE
#' Publications. https://doi.org/10.4135/9781071802779
#'
#' French, D. P., Miles, L. M., Elbourne, D., Farmer, A., Gulliford, M.,
#' Locock, L., Sutton, S., McCambridge, J., & MERIT Collaborative Group.
#' (2021b). Reducing bias in trials from reactions to measurement: The MERIT
#' study including developmental work and expert workshop. *Health Technology
#' Assessment, 25*(55), 1–72. https://doi.org/10.3310/hta25550
#'
#' Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#' *Scandinavian Journal of Statistics, 6*(2), 65–70.
#' https://www.jstor.org/stable/4615733
#'
#' Putnick, D. L., & Bornstein, M. H. (2016). Measurement invariance
#' conventions and reporting: The state of the art and future directions for
#' psychological research. *Developmental Review, 41*, 71–90.
#' https://doi.org/10.1016/j.dr.2016.06.004
#'
#' Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
#' this exemplary model? *Design Principles and Practices: An International
#' Journal—Annual Review, 3*(1), 383–394. https://doi.org/10.18848/1833-1874/CGP/v03i01/37588
#'
#' @examples
#' fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
#' report_solomon(fit, design = list(prespecified = TRUE))
#'
#' # A six-group design: two treatments and a control (Mai et al., 2020).
#' fit6 <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
#'                         control = "Control", data = mai2020)
#' report_solomon(fit6)
#'
#' @export
report_solomon <- function(fit, design = NULL, digits = 2, format = c("text", "markdown")) {
  format <- match.arg(format)
  if (!is.null(design) && !is.list(design)) {
    stop("`design` must be a list (see ?report_solomon).", call. = FALSE)
  }
  md <- format == "markdown"
  if (!is.null(design$plan)) {
    # Pre-specification comes from the plan itself, never from a guess.
    if (!inherits(design$plan, "solomon_analysis_plan")) {
      stop("`design$plan` must come from analysis_plan_solomon().", call. = FALSE)
    }
    planned <- "Pretest x Treatment" %in% design$plan$settings$confirmatory
    if (!is.null(design$prespecified) && !identical(isTRUE(design$prespecified), planned)) {
      stop("`design$prespecified` contradicts `design$plan`, in which the sensitization ",
           "analysis is ", if (planned) "confirmatory." else "exploratory.", call. = FALSE)
    }
    design$prespecified <- planned
  }
  .check_planned_sensitization(design$plan, fit)
  if (!is.null(design$assignment)) {
    if (length(design$assignment) != 1L ||
        !design$assignment %in% c("random", "nonrandom")) {
      stop("`design$assignment` must be \"random\" or \"nonrandom\".", call. = FALSE)
    }
    # The value alone, without a name or factor levels, because identical()
    # compares it below and in .report_design().
    design$assignment <- as.character(design$assignment)
  }
  if (inherits(fit, "solomon_baseline")) {
    # A baseline comparison records the assignment too (issue #192).
    fit$assignment <- .baseline_assignment(fit, design$assignment)
  }
  nonrandom <- identical(design$assignment, "nonrandom")
  if (nonrandom && !is.null(fit$sensitization_check)) {
    # What the adjusted and the unadjusted Pretest x Treatment assume depends
    # on the assignment (issue #143; .report_sensitization_sentences()).
    fit$sensitization_check$assignment <- "nonrandom"
  }
  parts <- .report_parts(fit, digits, md)
  if (nonrandom) {
    # Without random assignment, contrasts are differences between groups,
    # not treatment effects.
    parts$results <- .nonrandom_wording(parts$results)
    parts$method <- .nonrandom_wording(parts$method)
    parts$refs <- c(parts$refs, "campbell1966", "edmonds2017")
  }
  keys <- unique(c("solomon1949", parts$refs))
  refs <- .apa_sort(unname(.solomon_reference_text[keys]))
  refs <- if (md) gsub("(https?://[^ ]+)", "<\\1>", refs) else gsub("*", "", refs, fixed = TRUE)
  structure(
    list(
      method = parts$method,
      results = parts$results,
      # The participants left out for a missing treatment or pretest
      # assignment (issue #213), for every result that counts them, and
      # then those of the handler (a missing covariate or exposure).
      design = .report_design(parts$cells, design, parts$groups, parts$design_text,
                              parts$baseline_text,
                              c(.missing_assignment_sentence(fit), parts$left_out)),
      table = parts$table,
      references = refs,
      format = format
    ),
    class = "solomon_report"
  )
}

# Stop when the plan's primary Pretest x Treatment is not the fit's: a report
# would otherwise say that the analysis followed the plan (issue #143). A
# plan names it when it has `sensitization_contrast` and a pretest, and a
# fit of fit_solomon_glm() holds it, as does a test of that contrast by
# perm_solomon() or equivalence_solomon(). fit_solomon_mmrm() has no such
# choice: its report gives both contrasts, and the adjusted one fills its
# table; so does that of marginal_solomon(), with the standardized one.
.check_planned_sensitization <- function(plan, fit) {
  planned <- plan$settings$sensitization_contrast
  used <- if (inherits(fit, c("solomon_glm", "solomon_ngroup"))) {
    fit$sensitization_check$contrast
  } else if (inherits(fit, c("solomon_perm", "solomon_equivalence"))) {
    fit$sensitization_contrast
  }
  if (is.null(planned) || is.null(used) || identical(planned, used)) return(invisible(NULL))
  stop("`design$plan` names Pretest x Treatment ", planned, " for the pretest as the primary ",
       "contrast (sensitization_contrast = \"", planned, "\"), and `fit` gives it ", used,
       " for the pretest. Fit the model with the plan's `sensitization_contrast`.", call. = FALSE)
}

#' @export
print.solomon_report <- function(x, ...) {
  wrap <- function(s) cat(strwrap(paste(s, collapse = " "), width = 78), sep = "\n")
  wrap(x$design)
  cat("\n")
  wrap(x$method)
  cat("\n")
  for (r in x$results) {
    wrap(r)
  }
  cat("\nReferences\n\n")
  for (r in x$references) {
    cat(strwrap(r, width = 78, exdent = 4), sep = "\n")
    cat("\n")
  }
  invisible(x)
}
