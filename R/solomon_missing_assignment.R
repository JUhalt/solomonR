# Participants left out because `treat` or `pretested` is missing (issue
# #213).
#
# Both variables say which group of the design a participant is in, so one
# who lacks either belongs to no group, and every analysis leaves them out.
# The analyses say so as fit_solomon_glm() does for a missing covariate or a
# missing exposure (issues #193 and #206; R/solomon_missing_covariate.R and
# R/solomon_missing_exposure.R): a classed warning,
# `solomonR_missing_assignment_warning`; the counts in the result,
# `n_missing_assignment`; a block in the print; and a sentence in the design
# statement of report_solomon(). Nothing in an analysis changes. The print of
# fit_solomon_steyn() has a note of its own in place of the block, and
# check_solomon_missing() and validate_solomon() give the number in their own
# output, without the warning.
#
# Who is counted. Every participant without the condition or the pretest
# indicator, once, by which of the two is missing: only `treat`, only
# `pretested`, or both. They are counted whatever else they lack, the
# posttest included, unlike the participants without a covariate or an
# exposure: those without a posttest are in the table of missing posttests
# of their group, and these have no group. No other count of
# fit_solomon_glm() has them, so that the numbers add up to the loss. For
# the same reason they cannot be counted by group.
#
# The groups of a design are set by the researcher, so every participant has
# a condition and either was or was not to be pretested; the texts
# therefore ask for the data to be checked. CONSORT 2025 asks for the numbers
# assigned to each group and for the losses with their reasons (Hopewell et
# al., 2025, items 22a and 22b).
#
# What leaving them out assumes is what it assumes for a covariate: both are
# variables of the model, so the estimates stay consistent when whether one
# is missing does not depend on the posttest, given the model's variables
# (Groenwold et al., 2012, p. 1266).

# The participants in no group: one logical value for each value of `treat`
# (or of the condition) and `pretested`.
.unassigned <- function(treat, pretested) is.na(treat) | is.na(pretested)

# How many participants lack only `treat`, only `pretested`, or both: a named
# integer vector, zeros when both variables are complete.
.missing_assignment_counts <- function(treat, pretested) {
  no_treat <- is.na(treat)
  no_pretested <- is.na(pretested)
  c(treat = sum(no_treat & !no_pretested), pretested = sum(no_pretested & !no_treat),
    both = sum(no_treat & no_pretested))
}

# What they lack, as the clause after "because": the variable when all lack
# the same one, and otherwise both, with the number who lack each. `words`
# names the treatment condition and the pretest assignment; `is`, `are`, and
# `lack` (one participant and several) give the tense.
.missing_assignment_reason <- function(n, words, is = "was", are = "were",
                                       lack = c("lacked", "lacked")) {
  if (n[["treat"]] == sum(n)) return(sprintf("their %s %s missing", words[1], is))
  if (n[["pretested"]] == sum(n)) return(sprintf("their %s %s missing", words[2], is))
  if (n[["both"]] == sum(n)) {
    return(sprintf("their %s and %s %s missing", words[1], words[2], are))
  }
  some <- n[n > 0L]
  # An argument in backticks takes no article.
  only <- ifelse(startsWith(words, "`"), "only", "only the")
  lacked <- c(treat = paste(only[1], words[1]), pretested = paste(only[2], words[2]),
              both = "both")[names(some)]
  sprintf("their %s or %s %s missing (%s)", words[1], words[2], is,
          .series_and(sprintf("%d %s %s", some, ifelse(some == 1L, lack[1], lack[2]), lacked)))
}

.assignment_words <- c("treatment condition", "pretest assignment")

# The sentences shared by the warning, the print, and the report.
.missing_assignment_check <- paste(
  "The design sets both for every participant, so check the data against the assignment",
  "records."
)

.missing_assignment_assumes <- paste(
  "Leaving them out assumes that whether an assignment is missing does not depend on the",
  "posttest, given the other variables of the model."
)

# What the Pretest x Treatment of the model without the pretest assumes
# besides (`sensitization_contrast = "unadjusted"`; issue #143), as for a
# missing covariate. "" for any other fit.
.missing_assignment_unadjusted <- function(unadjusted) {
  if (!unadjusted) return("")
  paste(" For Pretest x Treatment, whose model has no pretest, it also assumes that whether an",
        "assignment is missing does not depend on the pretest.")
}

# The classed warning, from the counts `n` and the participants' row numbers
# `rows` (NULL when a participant has several rows). `model` is FALSE for a
# description or a test that has no model of the posttest, whose warning
# leaves out what the model assumes.
.warn_missing_assignment <- function(n, rows = NULL, unadjusted = FALSE, model = TRUE) {
  # The arguments are named as the user gave them.
  reason <- .missing_assignment_reason(n, c("`treat`", "`pretested`"), "is", "are",
                                       c("lacks", "lack"))
  text <- paste0(
    sum(n), " participant(s) are left out because ", reason,
    ", so they belong to no group of the design. ",
    if (!is.null(rows)) paste0("Check ", .lower_first(.participants_by_row(rows)), ": the") else "The",
    " design sets both for every participant.",
    if (model) paste0(" ", .missing_assignment_assumes, .missing_assignment_unadjusted(unadjusted)),
    " See \"Participants with a missing treatment or pretest assignment\" in ?fit_solomon_glm."
  )
  warning(structure(
    class = c("solomonR_missing_assignment_warning", "warning", "condition"),
    list(message = text, call = NULL)
  ))
}

.lower_first <- function(x) paste0(tolower(substr(x, 1L, 1L)), substring(x, 2L))

# Evaluates `expr` without the warning, for a function that has given it and
# calls another with the same data. The rows stay in the data, so that the
# row numbers in the other's warnings are those of the data given.
.assignment_warned <- function(expr) {
  withCallingHandlers(expr, solomonR_missing_assignment_warning = function(w) {
    invokeRestart("muffleWarning")
  })
}

# Warns when a participant lacks `treat` or `pretested`, and returns the
# counts for the result. Every analysis that takes one row for each
# participant calls it on the data given, before it fits anything.
.missing_assignment <- function(treat, pretested, unadjusted = FALSE, model = TRUE) {
  n <- .missing_assignment_counts(treat, pretested)
  if (sum(n) > 0L) {
    .warn_missing_assignment(n, which(.unassigned(treat, pretested)), unadjusted, model)
  }
  n
}

# The same for an analysis of the pretested groups alone, such as a baseline
# comparison: a participant known to be unpretested is not in it, whether
# their condition is recorded or not.
.missing_assignment_pretested <- function(treat, pretested, model = TRUE) {
  treat <- ifelse(pretested %in% 0L, 0L, ifelse(is.na(treat), NA_integer_, 0L))
  .missing_assignment(treat, pretested, model = model)
}

# Whether a result, or a fit's summary, left out a participant for a missing
# assignment. FALSE for results made before #213.
.has_missing_assignment <- function(x) isTRUE(sum(x$n_missing_assignment) > 0L)

# The printed block on those participants, as lines; character(0) when there
# is none. `model` as in .warn_missing_assignment().
.missing_assignment_block <- function(x, model = TRUE) {
  if (!.has_missing_assignment(x)) return(character(0))
  n <- x$n_missing_assignment
  k <- sum(n)
  c("Participants left out for a missing treatment or pretest assignment", strwrap(paste0(
    sprintf("%d participant%s %s left out because %s, so they belong to no group of the design. ",
            k, if (k == 1L) "" else "s", if (k == 1L) "was" else "were",
            .missing_assignment_reason(n, .assignment_words)),
    .missing_assignment_check,
    if (model) {
      paste0(" ", .missing_assignment_assumes,
             .missing_assignment_unadjusted(.unadjusted_primary(x)))
    },
    " See \"Participants with a missing treatment or pretest assignment\" in ?fit_solomon_glm."
  ), width = 80, indent = 2, exdent = 2))
}

# What a print method adds for those participants: the block, preceded by an
# empty line, or nothing.
.missing_assignment_output <- function(x, model = TRUE) {
  block <- .missing_assignment_block(x, model)
  if (length(block)) cat("\n", paste(block, collapse = "\n"), "\n", sep = "")
  invisible(NULL)
}

# The sentences of the design statement of report_solomon() on those
# participants, for every result that counts them; NULL when there is none.
# A baseline comparison has no model of the posttest, and so no assumption.
.missing_assignment_sentence <- function(x) {
  if (!.has_missing_assignment(x)) return(NULL)
  model <- !inherits(x, "solomon_baseline")
  n <- x$n_missing_assignment
  k <- sum(n)
  paste0(
    sprintf("Of the participants in the data, %d %s not analyzed because %s, so they belong to no group.",
            k, if (k == 1L) "was" else "were", .missing_assignment_reason(n, .assignment_words)),
    if (model) {
      paste0(" ", .missing_assignment_assumes,
             .missing_assignment_unadjusted(.unadjusted_primary(x)))
    }
  )
}
