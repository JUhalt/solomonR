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
  cells <- expand.grid(condition = levels, pretested = c(1L, 0L), stringsAsFactors = FALSE)
  by_group <- vapply(seq_len(nrow(cells)), function(i) {
    sum(rows & condition %in% cells$condition[i] & pretested %in% cells$pretested[i])
  }, integer(1))
  names(by_group) <- paste(ifelse(cells$pretested == 1L, "pretested", "unpretested"),
                           cells$condition)
  by_covariate <- vapply(seq_along(covariates), function(j) {
    sum(rows & !stats::complete.cases(covariates[j]))
  }, integer(1))
  names(by_covariate) <- names(covariates)
  list(by_group = by_group, by_covariate = by_covariate[by_covariate > 0L])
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

# The classed warning, from the counts of .missing_covariate_counts().
.warn_missing_covariate <- function(counts) {
  k <- sum(counts$by_group)
  text <- paste0(
    k, " participant(s) who have a posttest and every other variable of the model are left ",
    "out because a covariate is missing (", .missing_covariate_names(counts$by_covariate),
    "): ", .missing_covariate_groups(counts$by_group), ". ", .missing_covariate_assumes,
    " See \"Participants with a missing covariate\" in ?fit_solomon_glm."
  )
  warning(structure(
    class = c("solomonR_missing_covariate_warning", "warning", "condition"),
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
    "%d participant%s who had a posttest and every other variable of the model %s left out",
    "because a covariate was missing (%s): %s. %s See \"Participants with a missing",
    "covariate\" in ?fit_solomon_glm."
  ), k, if (k == 1L) "" else "s", if (k == 1L) "was" else "were",
  .missing_covariate_names(x$missing_covariates),
  .missing_covariate_groups(x$n_missing_covariate), .missing_covariate_assumes),
  width = 80, indent = 2, exdent = 2))
}

# What a print method adds for those participants: the block, preceded by
# an empty line, or nothing.
.missing_covariate_output <- function(x) {
  block <- .missing_covariate_block(x)
  if (length(block)) cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}

# The sentence of the design statement of report_solomon() on those
# participants, after the numbers analyzed; NULL when there is none.
.missing_covariate_sentence <- function(x) {
  if (!.has_missing_covariate(x)) return(NULL)
  k <- sum(x$n_missing_covariate)
  sprintf(paste(
    "In addition, %d participant%s who had a posttest %s not analyzed because a covariate",
    "was missing (%s): %s. %s"
  ), k, if (k == 1L) "" else "s", if (k == 1L) "was" else "were",
  .missing_covariate_names(x$missing_covariates),
  .missing_covariate_groups(x$n_missing_covariate), .missing_covariate_assumes)
}

# The reference of that sentence.
.missing_covariate_refs <- function(x) {
  if (.has_missing_covariate(x)) "groenwold2012" else character(0)
}
