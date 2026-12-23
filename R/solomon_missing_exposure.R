# Participants left out of fit_solomon_glm() because the exposure is
# missing (issue #206).
#
# The exposure is an offset of the model, and stats::glm() leaves out every
# row with a missing value, so a participant without one is not in the
# model. The fit says so as it does for a missing covariate (issue #193;
# R/solomon_missing_covariate.R): a classed warning,
# `solomonR_missing_exposure_warning`, raised with the other warnings about
# the data given, before any fit; the counts in the result,
# `n_missing_exposure` (by group) and `missing_exposure_also` (what else
# those participants lack); a block in the print; and a sentence in the
# design statement of report_solomon(). Nothing in the model changes, and
# no exposure is filled in.
#
# A participant whose condition or pretest indicator is missing is in no
# group. The model leaves them out too, whatever else they lack, with no
# warning that says so, and none of the counts below has them. A pretested
# one whose condition is missing is counted elsewhere: with a pretest, among
# the observed pretests and the pretested participants not analyzed
# (.pretest_centers()); without one, in the warning on missing pretests
# (.warn_missing_pretest()).
#
# Who is counted. Every participant left out who has the posttest, the
# condition, and the pretest indicator is counted once, by the first of
# these that applies, so that the numbers add up to the loss:
# 1. under missing_pretest = "drop", a pretested participant without a
#    pretest is counted with the missing pretests, whatever else is
#    missing, as in issue #193: those who lack only the pretest in
#    `n_missing_pretest`, those who lack a covariate as well in
#    `missing_pretest_covariate_rows`, and those who lack the exposure as
#    well, with a covariate or without, in `missing_pretest_exposure_rows`.
#    Observing the exposure would not bring them into the model;
# 2. a participant without the exposure is counted here, whether they lack
#    a covariate or not, and under "indicator", which would keep them
#    without a pretest, whether they lack the pretest or not;
# 3. the others lack a covariate, and are in `n_missing_covariate`, whose
#    rule (every other variable of the model is there) is that of #193.
# A participant who lacks the exposure and a covariate is counted with the
# exposure because the rule of `n_missing_covariate` leaves them out, and
# because a method that kept the participants without a covariate would not
# keep one whose exposure is unknown. A participant without a posttest is
# out whatever the exposure, and is not counted.
#
# What leaving them out assumes (a derivation). The model says that
# E(y | x, E) = E exp(x'b), with E the exposure. The score of each
# participant in the model is x (y - E exp(x'b)) times a function of x and
# E. If whether E is missing does not depend on y given x and E, the score
# keeps its mean of 0 among those who remain, and the estimates stay
# consistent. Whether it is missing may depend on E itself, as for a
# covariate.
#
# As there, a pretested participant who lacks both the pretest and the
# exposure gets a warning of their own, `solomonR_missing_pretest_exposure_warning`,
# which names them by their row numbers in the data.
# `missing_pretest_exposure_covariate` gives how many of them lack a
# covariate as well. Whoever lacks all three is in both numbers of
# `missing_exposure_also` under "indicator" and is counted with the exposure
# alone under "drop", so the texts give that number wherever it is not 0.

# The rows of the model data `df` left out because the exposure is missing
# (rule 2 above): complete in every other variable of the model but the
# covariates. Under "indicator" the pretest is set aside, since the
# indicator keeps a pretested participant without one. The offset is
# missing for an exposure of NA or NaN. NULL without an exposure.
.missing_exposure_rows <- function(df, covariates, missing_pretest) {
  if (!"log_exposure" %in% names(df)) return(NULL)
  ignore <- c("log_exposure", names(covariates),
              if (identical(missing_pretest, "indicator")) "pre_obs")
  others <- df[setdiff(names(df), ignore)]
  stats::complete.cases(others) & is.na(df$log_exposure)
}

# The rows of the model data `df` of the pretested participants who lack
# both the pretest and the exposure but have the posttest, the condition,
# and the pretest indicator, with every covariate or without. `pre_obs` is
# 0 for the unpretested (.missing_pretest_covariate_rows()). NULL without an
# exposure or without a pretest.
.missing_pretest_exposure_rows <- function(df, covariates) {
  if (!all(c("log_exposure", "pre_obs") %in% names(df))) return(NULL)
  others <- df[setdiff(names(df), c("log_exposure", "pre_obs", names(covariates)))]
  stats::complete.cases(others) & is.na(df$pre_obs) & is.na(df$log_exposure)
}

# What the participants `rows` without an exposure lack besides: a named
# integer vector, `pretest` and `covariate`, each with the number who lack
# it, and only those that someone lacks. One participant can be in both
# (`missing_pretest_exposure_covariate` of them).
.missing_exposure_also <- function(rows, df, covariates) {
  n <- c(
    pretest = if ("pre_obs" %in% names(df)) sum(rows & is.na(df$pre_obs)) else 0L,
    covariate = if (is.null(covariates)) 0L else sum(rows & !stats::complete.cases(covariates))
  )
  n[n > 0L]
}

# The counts of the participants left out for a missing exposure, from the
# model data `df`: `rows`, `by_group` (.left_out_by_group()), and `also`.
# All NULL without an exposure.
.missing_exposure_counts <- function(df, covariates, missing_pretest, condition, levels) {
  rows <- .missing_exposure_rows(df, covariates, missing_pretest)
  if (is.null(rows)) return(list(rows = NULL, by_group = NULL, also = NULL))
  list(rows = rows, by_group = .left_out_by_group(rows, condition, levels, df$pretested),
       also = .missing_exposure_also(rows, df, covariates))
}

# How many participants lack the pretest, the exposure, and a covariate, in
# a fit, its summary, or a marginal_solomon() result; 0 without an exposure
# or a pretest, where the element is NULL.
.n_lacks_all_three <- function(x) {
  n <- x$missing_pretest_exposure_covariate
  if (is.null(n)) 0L else n
}

# What the texts on the participants who lack the pretest and the exposure
# say after that number, in parentheses or after a comma, when any of them
# lack a covariate as well: "1 of them a covariate as well", or "and a
# covariate as well" when all do. NULL when none does.
.covariate_as_well <- function(x) {
  all_three <- .n_lacks_all_three(x)
  if (all_three == 0L) return(NULL)
  if (all_three == length(x$missing_pretest_exposure_rows)) return("and a covariate as well")
  sprintf("%d of them a covariate as well", all_three)
}

# How the numbers of `also`, of those who lack the pretest and of those who
# lack a covariate, overlap, when `all_three` of the participants lack both:
# "none", so that they can be added up; "all", the same participants; or
# "some".
.also_overlap <- function(also, all_three) {
  if (length(also) < 2L || all_three == 0L) "none" else if (all(also == all_three)) "all" else "some"
}

# "every other variable of the model", with what some of the participants
# without an exposure lack besides (`also`) excepted, as in "(but, for 1 of
# them, the pretest and, for 2 of them, a covariate)", and how many of them
# lack both (`all_three`). When there is only one participant (`k`), "but the
# pretest", "but a covariate", or "but the pretest and a covariate".
.every_other_but_exposure <- function(also, k, all_three = 0L) {
  what <- c(pretest = "the pretest", covariate = "a covariate")[names(also)]
  overlap <- .also_overlap(also, all_three)
  paste0("every other variable of the model", if (length(also) && k == 1L) {
    paste(" but", paste(what, collapse = " and "))
  } else if (overlap == "all") {
    sprintf(" (but, for %d of them, both the pretest and a covariate)", all_three)
  } else if (length(also)) {
    sprintf(" (but%s%s)", paste(sprintf(", for %d of them, %s", also, what), collapse = " and"),
            if (overlap == "some") sprintf("; for %d of these, both", all_three) else "")
  } else {
    ""
  })
}

# The sentence on what leaving them out assumes, shared by the warning, the
# print, and the report (the derivation above).
.missing_exposure_assumes <- paste(
  "Leaving them out assumes that whether the exposure is missing does not depend on the",
  "posttest, given the exposure and the other variables of the model."
)

# What the Pretest x Treatment of the model without the pretest assumes
# besides (`sensitization_contrast = "unadjusted"`; issue #143), as for a
# missing covariate. "" for any other fit.
.missing_exposure_unadjusted <- function(unadjusted) {
  if (!unadjusted) return("")
  paste(" For Pretest x Treatment, whose model has no pretest, it also assumes that whether the",
        "exposure is missing does not depend on the pretest.")
}

# The classed warning, from the counts of .missing_exposure_counts();
# `all_three` as in .every_other_but_exposure().
.warn_missing_exposure <- function(counts, unadjusted = FALSE, all_three = 0L) {
  k <- sum(counts$by_group)
  text <- paste0(
    k, " participant(s) who have a posttest and ",
    .every_other_but_exposure(counts$also, k, all_three),
    " are left out because the exposure is missing: ",
    .missing_covariate_groups(counts$by_group), ". ", .missing_exposure_assumes,
    .missing_exposure_unadjusted(unadjusted),
    if ("covariate" %in% names(counts$also)) {
      paste(" Those who lack a covariate as well are counted here, not among the participants",
            "left out for a missing covariate.")
    },
    " See \"Participants with a missing exposure\" in ?fit_solomon_glm."
  )
  warning(structure(
    class = c("solomonR_missing_exposure_warning", "warning", "condition"),
    list(message = text, call = NULL)
  ))
}

# The classed warning on the pretested participants who lack both the
# pretest and the exposure: their row numbers `rows`, their groups
# (`by_group`), how many of them lack a covariate as well (`covariate`),
# and which count takes them under the handling `handling`, as
# .warn_missing_pretest_covariate() words it.
.warn_missing_pretest_exposure <- function(rows, by_group, covariate, handling) {
  one <- length(rows) == 1L
  where <- if (identical(handling, "indicator")) {
    paste(
      "Under missing_pretest = \"indicator\", the missing pretest alone would not keep them",
      "out, so they are counted among the participants left out for a missing exposure, not",
      "among those the indicator keeps."
    )
  } else {
    paste(
      "Under missing_pretest = \"drop\", observing the exposure would not bring them into the",
      "model, so the warning on missing pretests counts them, and they are not counted among",
      "the participants left out for a missing exposure."
    )
  }
  text <- paste0(
    .participants_by_row(rows), if (one) " is" else " are",
    " missing both the pretest and the exposure",
    if (covariate > 0L) {
      if (one) ", and a covariate as well" else
        sprintf(" (and %d of them a covariate as well)", covariate)
    }, ": ", .missing_covariate_groups(by_group), ". ",
    if (one) "This participant has a posttest but is" else "They have a posttest but are",
    " left out of the model. ", where,
    " See \"Participants with a missing exposure\" in ?fit_solomon_glm."
  )
  warning(structure(
    class = c("solomonR_missing_pretest_exposure_warning", "warning", "condition"),
    list(message = text, call = NULL)
  ))
}

# The warnings of a fit on missing exposures, from its model data `df`, and
# what the result returns of them. `condition` gives each row's condition,
# as in `levels` (.left_out_by_group()). Shared by the four-group and the
# several-treatment paths.
.missing_exposure <- function(df, covariates, missing_pretest, condition, levels, unadjusted) {
  counts <- .missing_exposure_counts(df, covariates, missing_pretest, condition, levels)
  both <- .missing_pretest_exposure_rows(df, covariates)
  all_three <- if (is.null(both) || is.null(covariates)) 0L else
    sum(both & !stats::complete.cases(covariates))
  if (any(counts$rows)) .warn_missing_exposure(counts, unadjusted, all_three)
  if (any(both)) {
    .warn_missing_pretest_exposure(
      which(both), .left_out_by_group(both, condition, levels, df$pretested), all_three,
      missing_pretest
    )
  }
  list(n_missing_exposure = counts$by_group, missing_exposure_also = counts$also,
       missing_pretest_exposure_rows = if (!is.null(both)) which(both),
       missing_pretest_exposure_covariate = if (!is.null(both)) all_three)
}

# Whether a fit, or its summary, left out a participant for a missing
# exposure. FALSE for fits made before #206.
.has_missing_exposure <- function(x) isTRUE(sum(x$n_missing_exposure) > 0L)

# The printed block on those participants, as lines; character(0) when
# there is none.
.missing_exposure_block <- function(x) {
  if (!.has_missing_exposure(x)) return(character(0))
  k <- sum(x$n_missing_exposure)
  c("Participants left out for a missing exposure", strwrap(sprintf(paste(
    "%d participant%s who had a posttest and %s %s left out",
    "because the exposure was missing: %s. %s%s See \"Participants with a missing",
    "exposure\" in ?fit_solomon_glm."
  ), k, if (k == 1L) "" else "s",
  .every_other_but_exposure(x$missing_exposure_also, k, .n_lacks_all_three(x)),
  if (k == 1L) "was" else "were", .missing_covariate_groups(x$n_missing_exposure),
  .missing_exposure_assumes, .missing_exposure_unadjusted(.unadjusted_primary(x))),
  width = 80, indent = 2, exdent = 2))
}

# What a print method adds for those participants: the block, preceded by
# an empty line, or nothing.
.missing_exposure_output <- function(x) {
  block <- .missing_exposure_block(x)
  if (length(block)) cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}

# The sentences of the design statement of report_solomon() on those
# participants, after those on a missing covariate; NULL when there is
# none. Under missing_pretest = "drop", the pretested participants who
# lacked both the pretest and the exposure are in neither count, so they
# are named apart (.missing_covariate_sentence()), with the number who
# lacked a covariate as well.
.missing_exposure_sentence <- function(x) {
  both <- if (identical(x$missing_pretest, "drop")) length(x$missing_pretest_exposure_rows) else 0L
  as_well <- .covariate_as_well(x)
  apart <- if (both > 0L) {
    sprintf(paste("In addition, %d pretested participant%s who had a posttest but lacked both the",
                  "pretest and the exposure%s %s not analyzed."),
            both, if (both == 1L) "" else "s",
            if (is.null(as_well)) "" else sprintf(" (%s)", as_well),
            if (both == 1L) "was" else "were")
  }
  if (!.has_missing_exposure(x)) return(apart)
  k <- sum(x$n_missing_exposure)
  also <- x$missing_exposure_also
  what <- c(pretest = "the pretest", covariate = "a covariate")[names(also)]
  all_three <- .n_lacks_all_three(x)
  overlap <- .also_overlap(also, all_three)
  paste(c(sprintf(paste(
    "In addition, %d participant%s who had a posttest %s not analyzed because the exposure",
    "was missing%s: %s. %s%s"
  ), k, if (k == 1L) "" else "s", if (k == 1L) "was" else "were",
  if (length(also) && k == 1L) {
    sprintf(", and %s as well", paste(what, collapse = " and "))
  } else if (overlap == "all") {
    sprintf(" (%d also lacked both the pretest and a covariate)", all_three)
  } else if (length(also)) {
    sprintf(" (%s as well%s)", .series_and(sprintf("%d lacked %s", also, what)),
            if (overlap == "some") sprintf("; %d of these lacked both", all_three) else "")
  } else {
    ""
  },
  .missing_covariate_groups(x$n_missing_exposure), .missing_exposure_assumes,
  .missing_exposure_unadjusted(.unadjusted_primary(x))), apart), collapse = " ")
}
