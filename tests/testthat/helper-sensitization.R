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
    paste0("Unadjusted for the pretest \\(the 2 x 2 analysis of the posttests\\), the Pretest ",
           "x Treatment interaction", end),
    paste0("Adjusted for the pretest, the Pretest x Treatment interaction", end),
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
    paste0("No verdict on pretest sensitization follows from either test alone", end)
  )
  for (p in patterns) sentences <- gsub(paste0("\\s*", p), "", sentences, perl = TRUE)
  sentences <- trimws(sentences)
  sentences[nzchar(sentences)]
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
