# Participants left out of fit_solomon_glm() because a covariate is missing
# (issue #193).
#
# stats::glm() leaves out every row with a missing value, so a participant
# who lacks a covariate is not in the model. The fit says so as it does for
# a pretested participant without a pretest (.warn_missing_pretest()): a
# classed warning, `solomonR_missing_covariate_warning`, raised with the
# other warnings about the data given, before any fit; the counts in the
# result, `n_missing_covariate` (by group) and `missing_covariates` (by
# covariate); a block in the print; and a sentence in the design statement
# of report_solomon(). Nothing in the model changes.
#
# The participants counted are those whom only a covariate keeps out of the
# model, as `n_missing_pretest` counts those whom only the pretest keeps
# out (.missing_pretest_rows()): they have the posttest, the condition, the
# pretest indicator, the exposure, and a pretest if pretested, but lack at
# least one covariate. Under missing_pretest = "drop", a pretested
# participant who lacks both the pretest and a covariate would stay out of
# the model with the covariate, and is counted by the pretest's warning,
# not here; under "indicator", which would keep that participant, here.
# Leaving them out assumes that whether a covariate is missing does not
# depend on the posttest, given the model's other variables (Groenwold et
# al., 2012, p. 1266; Carpenter & Smuk, 2021, Table 2).
#
# The maintainer's decisions of 2026-12-21 on #193:
# - A pretested participant with a posttest who lacks both the pretest and
#   a covariate gets a warning of their own, which names them by their row
#   numbers in the data, under either handling:
#   `solomonR_missing_pretest_covariate_warning`, and the row numbers in
#   the result, `missing_pretest_covariate_rows`. The counts above do not
#   change, so no one is counted twice in them: under "drop" these
#   participants are in neither `n_missing_pretest` nor
#   `n_missing_covariate`, and under "indicator" in `n_missing_covariate`.
#   A class of its own, as the package gives one to each condition a
#   handler may want to catch (`solomonR_missing_pretest_separation_warning`
#   beside `solomonR_missing_pretest_warning`); under "drop" these
#   participants are not among those the warning on a missing covariate
#   counts.
# - In the four-group design the groups are named as in the design
#   statement of report_solomon(), "pretested treatment", "pretested
#   control", "unpretested treatment", and "unpretested control", whatever
#   the conditions are called: the two factors of the design, pretest and
#   treatment, each present or absent (Walton Braver & Braver, 1988,
#   p. 151). With several treatments the groups are named by the
#   conditions, as the design statement names them.

# The rows of the model data `df` left out only because a covariate is
# missing: complete in every other variable of the model and incomplete in
# `covariates`. Under "indicator" the pretest is set aside, since the
# indicator keeps a pretested participant without one. NULL without
# covariates.
.missing_covariate_rows <- function(df, covariates, missing_pretest) {
  if (is.null(covariates)) return(NULL)
  ignore <- c(names(covariates), if (identical(missing_pretest, "indicator")) "pre_obs")
  others <- df[setdiff(names(df), ignore)]
  stats::complete.cases(others) & !stats::complete.cases(covariates)
}

# The counts of those rows. `by_group`: a named integer vector, one element
# for each group, in the order of the design statement of report_solomon()
# (the pretested groups, then the unpretested, each with the conditions in
# the order of `levels`, the treatments before the control), named as
# "pretested treatment". `by_covariate`: the covariates that those
# participants lack, each with the number of them who lack it; empty when
# they lack none, so that the forms of `covariates` that the model takes
# alike (a matrix by its name or by its bare name) give the same result.
# Both NULL without covariates. `condition` gives each row's condition, as
# in `levels`.
.missing_covariate_counts <- function(rows, covariates, condition, levels, pretested) {
  if (is.null(rows)) return(list(by_group = NULL, by_covariate = NULL))
  by_group <- .left_out_by_group(rows, condition, levels, pretested)
  by_covariate <- vapply(seq_along(covariates), function(j) {
    sum(rows & !stats::complete.cases(covariates[j]))
  }, integer(1))
  names(by_covariate) <- names(covariates)
  list(by_group = by_group, by_covariate = by_covariate[by_covariate > 0L])
}

# The number of the participants `rows` in each group, as `by_group` above
# describes it. Shared with the counts of a missing exposure (issue #206).
.left_out_by_group <- function(rows, condition, levels, pretested) {
  cells <- expand.grid(condition = levels, pretested = c(1L, 0L), stringsAsFactors = FALSE)
  by_group <- vapply(seq_len(nrow(cells)), function(i) {
    sum(rows & condition %in% cells$condition[i] & pretested %in% cells$pretested[i])
  }, integer(1))
  names(by_group) <- paste(ifelse(cells$pretested == 1L, "pretested", "unpretested"),
                           cells$condition)
  by_group
}

# The covariates that those participants lack, as words: the name alone
# when one covariate is missing, and otherwise each with the number who
# lack it ("z for 2 and age for 1").
.missing_covariate_names <- function(by_covariate) {
  missing <- by_covariate[by_covariate > 0L]
  if (length(missing) == 1L) return(names(missing))
  .series_and(sprintf("%s for %d", names(missing), missing))
}

# The groups of those participants, as words ("1 in the pretested
# treatment group and 2 in the unpretested control group").
.missing_covariate_groups <- function(by_group) {
  n <- by_group[by_group > 0L]
  .series_and(sprintf("%d in the %s group", n, names(n)))
}

# The sentence on what leaving them out assumes, shared by the warning, the
# print, and the report.
.missing_covariate_assumes <- paste(
  "Leaving them out assumes that whether a covariate is missing does not depend on the",
  "posttest, given the other variables of the model (Groenwold et al., 2012)."
)

# What the Pretest x Treatment of the model without the pretest assumes
# besides (`sensitization_contrast = "unadjusted"`; issue #143): the pretest
# is not one of that model's variables. "" for any other fit.
.missing_covariate_unadjusted <- function(unadjusted) {
  if (!unadjusted) return("")
  paste(" For Pretest x Treatment, whose model has no pretest, it also assumes that whether a",
        "covariate is missing does not depend on the pretest.")
}

# How many of the participants left out for a missing covariate lack the
# pretest as well: `missing_pretest = "indicator"` counts those among them
# (`rows`, .missing_pretest_covariate_rows(); NULL without a pretest), and
# "drop" does not.
.n_lacks_both <- function(rows, handling) {
  if (identical(handling, "indicator")) length(rows) else 0L
}

# "every other variable of the model", with those who also lack the pretest
# (`n` of the `k` participants) excepted: "but the pretest" when there is
# only one participant.
.every_other_variable <- function(n, k) {
  paste0("every other variable of the model", if (n == 0L) {
    ""
  } else if (k == 1L) {
    " but the pretest"
  } else {
    sprintf(" (but, for %d of them, the pretest)", n)
  })
}

# The classed warning, from the counts of .missing_covariate_counts();
# `unadjusted` and `lacks_both` as in the two functions above.
.warn_missing_covariate <- function(counts, unadjusted = FALSE, lacks_both = 0L) {
  k <- sum(counts$by_group)
  text <- paste0(
    k, " participant(s) who have a posttest and ", .every_other_variable(lacks_both, k),
    " are left ",
    "out because a covariate is missing (", .missing_covariate_names(counts$by_covariate),
    "): ", .missing_covariate_groups(counts$by_group), ". ", .missing_covariate_assumes,
    .missing_covariate_unadjusted(unadjusted),
    " See \"Participants with a missing covariate\" in ?fit_solomon_glm."
  )
  warning(structure(
    class = c("solomonR_missing_covariate_warning", "warning", "condition"),
    list(message = text, call = NULL)
  ))
}

# The rows of the model data `df` of the pretested participants who lack
# both the pretest and a covariate but have every other variable of the
# model: the posttest, the condition, the pretest indicator, and the
# exposure (as .missing_covariate_rows() and .missing_pretest_rows() take
# them). `pre_obs` is 0 for the unpretested, so, with the pretest indicator
# recorded (it is among `others`), a missing `pre_obs` marks a pretested
# participant without a pretest. One logical value per row; NULL without
# covariates or without a pretest.
.missing_pretest_covariate_rows <- function(df, covariates) {
  if (is.null(covariates) || !"pre_obs" %in% names(df)) return(NULL)
  others <- df[setdiff(names(df), c(names(covariates), "pre_obs"))]
  stats::complete.cases(others) & is.na(df$pre_obs) & !stats::complete.cases(covariates)
}

# "Participant 5 (row number of the data)" or "Participants 5, 9 (row
# numbers of the data)", from the row numbers `rows`: the first 10, and the
# number of the others when there are more, as the warning of "HC3 at
# leverage 1" names participants (.warn_hc3_leverage()).
.participants_by_row <- function(rows) {
  one <- length(rows) == 1L
  shown <- if (length(rows) > 10L) {
    c(rows[1:10], sprintf("and %d more", length(rows) - 10L))
  } else {
    rows
  }
  paste0(if (one) "Participant " else "Participants ", paste(shown, collapse = ", "),
         if (one) " (row number of the data)" else " (row numbers of the data)")
}

# The classed warning on the pretested participants who lack both the
# pretest and a covariate (the maintainer's decision of 2026-12-21 on
# #193): their row numbers `rows`, the covariates they lack and their
# groups (`counts`, from .missing_covariate_counts() of those rows), and
# which count takes them under the handling `handling`.
.warn_missing_pretest_covariate <- function(rows, counts, handling) {
  one <- length(rows) == 1L
  where <- if (identical(handling, "indicator")) {
    paste(
      "Under missing_pretest = \"indicator\", observing the covariate would bring them into",
      "the model, so they are counted among the participants left out for a missing",
      "covariate, not among those the indicator keeps."
    )
  } else {
    paste(
      "Under missing_pretest = \"drop\", observing the covariate would not bring them into",
      "the model, so the warning on missing pretests counts them, and they are not counted",
      "among the participants left out for a missing covariate."
    )
  }
  text <- paste0(
    .participants_by_row(rows), if (one) " is" else " are",
    " missing both the pretest and a covariate (",
    .missing_covariate_names(counts$by_covariate), "): ",
    .missing_covariate_groups(counts$by_group), ". ",
    if (one) "This participant has a posttest but is" else "They have a posttest but are",
    " left out of the model. ", where,
    " See \"Participants with a missing covariate\" in ?fit_solomon_glm."
  )
  warning(structure(
    class = c("solomonR_missing_pretest_covariate_warning", "warning", "condition"),
    list(message = text, call = NULL)
  ))
}

# Whether a fit, or its summary, left out a participant for a missing
# covariate. FALSE for fits made before #193.
.has_missing_covariate <- function(x) isTRUE(sum(x$n_missing_covariate) > 0L)

# The printed block on those participants, as lines; character(0) when
# there is none.
.missing_covariate_block <- function(x) {
  if (!.has_missing_covariate(x)) return(character(0))
  k <- sum(x$n_missing_covariate)
  c("Participants left out for a missing covariate", strwrap(sprintf(paste(
    "%d participant%s who had a posttest and %s %s left out",
    "because a covariate was missing (%s): %s. %s%s See \"Participants with a missing",
    "covariate\" in ?fit_solomon_glm."
  ), k, if (k == 1L) "" else "s",
  .every_other_variable(.n_lacks_both(x$missing_pretest_covariate_rows, x$missing_pretest), k),
  if (k == 1L) "was" else "were", .missing_covariate_names(x$missing_covariates),
  .missing_covariate_groups(x$n_missing_covariate), .missing_covariate_assumes,
  .missing_covariate_unadjusted(.unadjusted_primary(x))),
  width = 80, indent = 2, exdent = 2))
}

# What a print method adds for those participants: the block, preceded by
# an empty line, or nothing.
.missing_covariate_output <- function(x) {
  block <- .missing_covariate_block(x)
  if (length(block)) cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}

# The sentences of the design statement of report_solomon() on those
# participants, after the numbers analyzed; NULL when there is none. The
# pretested participants who lacked both the pretest and a covariate are in
# neither count under missing_pretest = "drop", so they are named apart. Those
# who lacked the exposure as well are named in .missing_exposure_sentence(),
# so when there are any, the sentence says that the ones here had one (issue
# #206).
.missing_covariate_sentence <- function(x) {
  both <- if (identical(x$missing_pretest, "drop")) length(x$missing_pretest_covariate_rows) else 0L
  apart <- if (both > 0L) {
    sprintf(paste("In addition, %d pretested participant%s who had a posttest%s but lacked both the",
                  "pretest and a covariate %s not analyzed."),
            both, if (both == 1L) "" else "s",
            if (.n_lacks_all_three(x) > 0L) " and an exposure" else "",
            if (both == 1L) "was" else "were")
  }
  if (!.has_missing_covariate(x)) return(apart)
  k <- sum(x$n_missing_covariate)
  paste(c(sprintf(paste(
    "In addition, %d participant%s who had a posttest %s not analyzed because a covariate",
    "was missing (%s): %s. %s%s"
  ), k, if (k == 1L) "" else "s", if (k == 1L) "was" else "were",
  .missing_covariate_names(x$missing_covariates),
  .missing_covariate_groups(x$n_missing_covariate), .missing_covariate_assumes,
  .missing_covariate_unadjusted(.unadjusted_primary(x))), apart), collapse = " ")
}

# The reference of that sentence.
.missing_covariate_refs <- function(x) {
  if (.has_missing_covariate(x)) "groenwold2012" else character(0)
}
