# Issue #143 added the unadjusted Pretest x Treatment beside the adjusted
# one to printed output, reports, and check_solomon_missing(). Tests that
# compare output with that of earlier versions drop these additions first,
# and compare the rest unchanged.

# Printed output without the blocks of issue #143: each is an empty line,
# a line that begins with one of the blocks' titles, and the lines indented
# under it.
drop_sensitization_lines <- function(text) {
  titles <- c(
    "Pretest x Treatment with missing posttests (issue #143)",
    "Pretest x Treatment unadjusted for the pretest",
    "Pretest x Treatment and Treatment | pretested, standardized and unadjusted"
  )
  keep <- rep(TRUE, length(text))
  i <- 2L
  while (i <= length(text)) {
    if (any(startsWith(text[i], titles)) && identical(text[i - 1L], "")) {
      keep[c(i - 1L, i)] <- FALSE
      j <- i + 1L
      while (j <= length(text) && startsWith(text[j], "  ")) {
        keep[j] <- FALSE
        j <- j + 1L
      }
      i <- j
    } else {
      i <- i + 1L
    }
  }
  text[keep]
}

# Report sentences without those of issue #143. A sentence ends at a period
# followed by a capital letter or the end of the paragraph; the periods
# inside the numbers of a sentence ("p = .320", "1.00") are followed by a
# digit. Paragraphs left empty are removed.
drop_sensitization_sentences <- function(sentences) {
  end <- "[^\\n]*?\\.(?=\\s+[A-Z]|\\s*$)"
  patterns <- c(
    paste0("Unadjusted for the pretest \\([^)]*\\), the Pretest x Treatment interaction", end),
    paste0("Adjusted for the pretest, the Pretest x Treatment interaction", end),
    "These p-values are not adjusted for multiple comparisons\\.",
    paste0("The Pretest x Treatment interaction unadjusted for the pretest is not reported",
           end),
    paste0("From the observed (proportions|rates), unadjusted for the pretest", end),
    paste0("Whether the Pretest x Treatment interaction[^.]*? on the adjustment for the ",
           "pretest\\."),
    # The direction sentence of #143 names the adjustment for the pretest;
    # that of #135 for the risk ratio scale, which names the
    # standardization, is kept.
    paste0("The directions? of the Pretest x Treatment interaction[^.]*? depends? on the ",
           "adjustment for the pretest", end),
    paste0("No verdict on pretest sensitization follows from either test alone", end),
    # The end of the verdict sentence when no unpretested participant was
    # lost.
    paste0("No unpretested participant in the data lacks a posttest: if the data hold ",
           "everyone randomized to those groups, random assignment gives the adjusted test", end),
    # The method names the covariates since the text review of #143, a
    # correction of a sentence that earlier versions left incomplete.
    "(?<=Newman et al\\., 1990\\)) and for the covariates? .*?(?= and the log of exposure|, with )"
  )
  for (p in patterns) {
    lead <- if (startsWith(p, "(?<=")) "" else "\\s*"
    sentences <- gsub(paste0(lead, p), "", sentences, perl = TRUE)
  }
  sentences <- trimws(sentences)
  sentences[nzchar(sentences)]
}

# Printed output with the two sentences that the text review of #143
# corrected put back as earlier versions wrote them, so that every other
# line is compared as before. Each is found in the stored lines `ref`,
# written as the review has it, and must be in `got` in those words:
#
# - the check of the pretests by condition, which now says whose pretests it
#   compares, and, in a fit that keeps the participants without a pretest, is
#   no longer called a description, since what follows from it is printed
#   (issue #142); when it flags nothing, that is a sentence on what the test
#   does not show, which is taken out here;
# - the line on the default center, when a participant with a posttest was
#   left out for a missing covariate, so that those not analyzed are not
#   all dropouts.
corrected_text_as_master <- function(got, ref) {
  dropped <- any(grepl("were? dropped", ref)) || any(grepl("was dropped", ref))
  kept <- any(grepl("pre_missing", ref, fixed = TRUE))
  if (kept) {
    note <- strwrap(paste(
      "The observed pretests do not differ by Welch's test (p < .05 is the package's rule). That",
      "does not show that the loss did not depend on the condition, least of all in a small study."
    ), width = 80, indent = 2, exdent = 2)
    at <- match(note[1L], got)
    if (!is.na(at) && identical(got[at + seq_along(note) - 1L], note)) {
      got <- got[-(at + seq_along(note) - 1L)]
    }
  }
  corrections <- list(
    list(start = "^  Pretests missing: ", end = "check_solomon_missing\\.$", now = function(text) {
      text <- sub("^Pretests missing:", paste0(
        "Among the pretested participants analyzed", if (dropped) " and those dropped",
        ", pretests missing:"), text)
      if (kept) text <- sub("A description; see", "See", text, fixed = TRUE)
      gsub("mean observed pretest", "mean pretest", text, fixed = TRUE)
    }),
    list(start = "^  The default assumes that each unpretested group's dropouts",
         end = "assumes 0\\.$", now = function(text) {
      text <- sub("group's dropouts would", "group's participants not analyzed would", text)
      text <- sub("its completers, as the pretested dropouts' pretests predict", paste(
        "those analyzed, as the pretests of the pretested participants not analyzed predict"),
        text)
      text
    })
  )
  for (r in corrections) {
    from <- grep(r$start, ref)
    if (length(from) != 1L) next
    lines <- ref[from:(from + grep(r$end, ref[from:length(ref)])[1L] - 1L)]
    now <- strwrap(r$now(paste(trimws(lines), collapse = " ")), width = 80, indent = 2, exdent = 2)
    at <- match(now[1L], got)
    if (is.na(at) || !identical(got[at + seq_along(now) - 1L], now)) next
    got <- append(got[-(at + seq_along(now) - 1L)], lines, after = at - 1L)
  }
  got
}

# The output of missing_pretest_output() for a fit at the default center that
# keeps the participants without a pretest, without what issue #142 added on
# the pretest effects at the observed center: the printed lines from "The
# observed center also assumes" on, and the sentence of the report. Each is
# there once, in these words.
without_observed_caveat <- function(out) {
  once <- function(found) {
    expect_length(found, 1L)
    found[1L]
  }
  for (part in intersect(c("text", "summary"), names(out))) {
    lines <- out[[part]]
    from <- once(grep("^  The observed center also assumes pretests were missing", lines))
    to <- from + grep("case\\.$", lines[from:length(lines)])[1L] - 1L
    expect_match(paste(trimws(lines[from:to]), collapse = " "), paste0(
      "^The observed center also assumes pretests were missing completely at random among the ",
      "pretested participants\\. Even then each pretest effect in the \"observed\" column is .*, ",
      "because the [0-9]+ participants kept without a pretest \\(see below\\) stay at the analyzed ",
      "participants' mean \\(.*\\)\\. missing_pretest = \"drop\" is right in that case\\.$"))
    out[[part]] <- lines[-(from:to)]
  }
  at <- once(grep("^The mean of every observed pretest score also assumes that .*that case\\.$",
                  out$report$results))
  out$report$results <- out$report$results[-at]
  out
}

# A report's table without the rows of issue #143, the Pretest x Treatment
# that is not primary.
drop_sensitization_rows <- function(table) {
  if (!is.data.frame(table) || !"contrast" %in% names(table)) return(table)
  extra <- grepl(", (unadjusted|adjusted)$", table$contrast)
  if (!any(extra)) return(table)
  out <- table[!extra, , drop = FALSE]
  rownames(out) <- NULL
  out
}

# A check_solomon_missing() result without the elements of issue #143, and
# with the raw comparison only where earlier versions gave it (when the Wald
# test of equal shifts gave p < .05, or a pretested participant with a
# posttest lacked a pretest), so that it prints as they printed it.
as_master_check <- function(x) {
  if (!is.null(x$attrition)) {
    x$attrition <- x$attrition[setdiff(names(x$attrition), c("condition_p.value",
                                                             "condition_test"))]
  }
  kept <- !is.null(x$missing_pretest) && sum(x$missing_pretest$n_without_pretest) > 0L
  if (!isTRUE(x$selection_differ) && !kept) x$raw_pretest_effects <- NULL
  x[c("selection_by_arm", "selection_bias_reason", "covariates_by_condition",
      "raw_sensitization")] <- NULL
  x
}
