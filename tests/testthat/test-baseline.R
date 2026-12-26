# Baseline comparison and nonrandomized designs (#58).

test_that("baseline_solomon() agrees with a pooled t test and hedges_g_ci()", {
  d <- solomon_example
  b <- baseline_solomon(d$y_pre, d$treat, d$pretested)
  pre1 <- d$y_pre[d$pretested == 1 & d$treat == 1]
  pre0 <- d$y_pre[d$pretested == 1 & d$treat == 0]
  tt <- stats::t.test(pre1, pre0, var.equal = TRUE)
  g <- hedges_g_ci(mean(pre1), mean(pre0), stats::sd(pre1), stats::sd(pre0),
                   length(pre1), length(pre0))

  expect_equal(b$difference, mean(pre1) - mean(pre0))
  expect_equal(b$statistic, unname(tt$statistic), tolerance = 1e-10)
  expect_equal(b$p.value, tt$p.value, tolerance = 1e-10)
  expect_equal(c(b$conf.low, b$conf.high), tt$conf.int[1:2], tolerance = 1e-10)
  expect_equal(b$g, unname(g["g"]))
  expect_identical(b$source, "individual data")
  expect_output(print(b), "no pretest")
})

test_that("the El Karkri et al. (2025a) pretested classes differed at baseline", {
  pre <- elkarkri2025a[elkarkri2025a$pretested == 1, ]
  b <- baseline_solomon(n = pre$n, mean = pre$pre_mean, sd = pre$pre_sd)
  # Table 7 (p. 10): 9.61 against 7.86.
  expect_equal(b$difference, 1.75, tolerance = 1e-10)
  expect_gt(b$g, 0.5)
  expect_identical(b$source, "summary statistics")
})

test_that("baseline_solomon() checks its inputs", {
  expect_error(baseline_solomon(y_pre = 1:4), "are needed")
  expect_error(baseline_solomon(n = c(1, 5), mean = c(1, 2), sd = c(1, 1)), "at least two")
  expect_error(baseline_solomon(n = c(5, 5), mean = c(1, 2)), "Two pretested groups")
})

test_that("reports for nonrandomized designs speak of differences and name the threats", {
  d <- solomon_example
  fit <- fit_solomon_glm(d$y_post, d$treat, d$pretested, d$y_pre)
  nonrandom <- report_solomon(fit, design = list(assignment = "nonrandom"))
  random <- report_solomon(fit, design = list(assignment = "random"))

  expect_false(any(grepl("treatment effect", nonrandom$results)))
  expect_true(any(grepl("treatment-control difference", nonrandom$results)))
  expect_true(any(grepl("Selection bias", nonrandom$design)))
  expect_true(any(startsWith(nonrandom$references, "Edmonds")))
  expect_true(any(startsWith(nonrandom$references, "Campbell")))
  expect_true(any(grepl("static-group comparison", nonrandom$design)))
  expect_true(any(grepl("treatment effect", random$results)))
  expect_true(any(grepl("randomly assigned", random$design)))
  expect_false(any(startsWith(random$references, "Edmonds")))
  expect_error(report_solomon(fit, design = list(assignment = "maybe")), "must be")

  pre <- elkarkri2025a[elkarkri2025a$pretested == 1, ]
  rb <- report_solomon(baseline_solomon(n = pre$n, mean = pre$pre_mean, sd = pre$pre_sd))
  expect_match(rb$results[1], "a difference of 1.75")
  expect_true(any(startsWith(rb$references, "Kelley")))
})

# ---- `assignment` (#192) ----------------------------------------------------------

# One comparison for each input the function takes: one treatment and
# several, from individual data and from summary statistics. `f` is called
# with `assignment` when it is given, and without it otherwise.
assignment_cases <- list(
  one_data = function(...) {
    baseline_solomon(y_pre, treat, pretested, data = solomon_example, ...)
  },
  one_summary = function(...) {
    pre <- elkarkri2025a[elkarkri2025a$pretested == 1, ]
    baseline_solomon(n = pre$n, mean = pre$pre_mean, sd = pre$pre_sd, ...)
  },
  several_data = function(...) {
    baseline_solomon(pre_behavior, condition, pretested, control = "Control",
                     data = mai2020, ...)
  },
  several_summary = function(...) {
    baseline_solomon(n = c(GS = 20, Control = 21, RP = 22),
                     mean = c(GS = 3, Control = 2, RP = 1.5),
                     sd = c(GS = 1, Control = 1.5, RP = 2), control = "Control", ...)
  }
)

# What version 0.8.2.9000 printed and reported at commit 2775baf, before
# `assignment` existed. {t; p} marks what the default leaves out.
former_output <- list(
  one_data = list(
    print = c(
      "Baseline comparison of the pretested arms",
      "-----------------------------------------",
      "  Pretested, treatment   n = 30, M = 49.63, SD = 11.51",
      "  Pretested, control     n = 30, M = 49.57, SD = 10.03",
      "",
      "Difference: 0.07, 95% CI [-5.51, 5.64]{, t(58) = 0.02, p = .981}",
      "Hedges's g: 0.01, 95% CI [-0.50, 0.51] (noncentral t)"
    ),
    results = paste0(
      "At pretest, the treated group scored M = 49.63 (SD = 11.51) and the control group ",
      "M = 49.57 (SD = 10.03), a difference of 0.07, 95% CI [-5.51, 5.64]",
      "{, t(58) = 0.02, p = .981}, g = 0.01, 95% CI [-0.50, 0.51]."
    )
  ),
  one_summary = list(
    print = c(
      "Baseline comparison of the pretested arms",
      "-----------------------------------------",
      "  Pretested, treatment   n = 9, M = 9.61, SD = 2.67",
      "  Pretested, control     n = 25, M = 7.86, SD = 2.72",
      "",
      "Difference: 1.75, 95% CI [-0.39, 3.89]{, t(32) = 1.66, p = .106}",
      "Hedges's g: 0.63, 95% CI [-0.14, 1.42] (noncentral t)"
    ),
    results = paste0(
      "At pretest, the treated group scored M = 9.61 (SD = 2.67) and the control group ",
      "M = 7.86 (SD = 2.72), a difference of 1.75, 95% CI [-0.39, 3.89]",
      "{, t(32) = 1.66, p = .106}, g = 0.63, 95% CI [-0.14, 1.42]."
    )
  ),
  several_data = list(
    print = c(
      "Baseline comparison of the pretested arms",
      "-----------------------------------------",
      "Solomon N-group design: two treatments (RP, GS) and a control (Control), six groups",
      "",
      "  Pretested, RP          n = 35, M = 3.15, SD = 0.35",
      "  Pretested, GS          n = 33, M = 3.22, SD = 0.36",
      "  Pretested, Control     n = 50, M = 3.13, SD = 0.34",
      "",
      "RP vs Control",
      "  Difference: 0.02, 95% CI [-0.13, 0.17]{, t(83) = 0.26, p = .797}",
      "  Hedges's g: 0.06, 95% CI [-0.38, 0.49] (noncentral t)",
      "",
      "GS vs Control",
      "  Difference: 0.10, 95% CI [-0.06, 0.25]{, t(81) = 1.22, p = .225}",
      "  Hedges's g: 0.27, 95% CI [-0.17, 0.72] (noncentral t)"
    ),
    results = c(
      paste0("At pretest, the RP group scored M = 3.15 (SD = 0.35), the GS group scored ",
             "M = 3.22 (SD = 0.36), and the Control group scored M = 3.13 (SD = 0.34)."),
      paste0("The difference of RP relative to Control was 0.02, 95% CI [-0.13, 0.17]",
             "{, t(83) = 0.26, p = .797}, g = 0.06, 95% CI [-0.38, 0.49]."),
      paste0("The difference of GS relative to Control was 0.10, 95% CI [-0.06, 0.25]",
             "{, t(81) = 1.22, p = .225}, g = 0.27, 95% CI [-0.17, 0.72].")
    )
  ),
  several_summary = list(
    print = c(
      "Baseline comparison of the pretested arms",
      "-----------------------------------------",
      "Solomon N-group design: two treatments (GS, RP) and a control (Control), six groups",
      "",
      "  Pretested, GS          n = 20, M = 3.00, SD = 1.00",
      "  Pretested, RP          n = 22, M = 1.50, SD = 2.00",
      "  Pretested, Control     n = 21, M = 2.00, SD = 1.50",
      "",
      "GS vs Control",
      "  Difference: 1.00, 95% CI [0.19, 1.81]{, t(39) = 2.50, p = .017}",
      "  Hedges's g: 0.77, 95% CI [0.14, 1.41] (noncentral t)",
      "",
      "RP vs Control",
      "  Difference: -0.50, 95% CI [-1.59, 0.59]{, t(41) = -0.92, p = .361}",
      "  Hedges's g: -0.28, 95% CI [-0.88, 0.32] (noncentral t)"
    ),
    results = c(
      paste0("At pretest, the GS group scored M = 3.00 (SD = 1.00), the RP group scored ",
             "M = 1.50 (SD = 2.00), and the Control group scored M = 2.00 (SD = 1.50)."),
      paste0("The difference of GS relative to Control was 1.00, 95% CI [0.19, 1.81]",
             "{, t(39) = 2.50, p = .017}, g = 0.77, 95% CI [0.14, 1.41]."),
      paste0("The difference of RP relative to Control was -0.50, 95% CI [-1.59, 0.59]",
             "{, t(41) = -0.92, p = .361}, g = -0.28, 95% CI [-0.88, 0.32].")
    )
  )
)

# The lines and sentences of the same commit that give the comparisons, at
# `digits = 3` and `conf_level = 0.9`. The print has two decimals for t at
# every `digits`; the report follows `digits`.
former_precise <- list(
  one_data = list(
    print = c(
      "Difference: 0.067, 90% CI [-4.591, 4.724]{, t(58) = 0.02, p = .981}",
      "Hedges's g: 0.006, 90% CI [-0.419, 0.431] (noncentral t)"
    ),
    results = paste0(
      "At pretest, the treated group scored M = 49.633 (SD = 11.506) and the control group ",
      "M = 49.567 (SD = 10.026), a difference of 0.067, 90% CI [-4.591, 4.724]",
      "{, t(58) = 0.024, p = .981}, g = 0.006, 90% CI [-0.419, 0.431]."
    )
  ),
  one_summary = list(
    print = c(
      "Difference: 1.750, 90% CI [-0.033, 3.533]{, t(32) = 1.66, p = .106}",
      "Hedges's g: 0.631, 90% CI [-0.012, 1.294] (noncentral t)"
    ),
    results = paste0(
      "At pretest, the treated group scored M = 9.610 (SD = 2.670) and the control group ",
      "M = 7.860 (SD = 2.720), a difference of 1.750, 90% CI [-0.033, 3.533]",
      "{, t(32) = 1.663, p = .106}, g = 0.631, 90% CI [-0.012, 1.294]."
    )
  ),
  several_data = list(
    print = c(
      "  Difference: 0.020, 90% CI [-0.107, 0.146]{, t(83) = 0.26, p = .797}",
      "  Hedges's g: 0.056, 90% CI [-0.306, 0.419] (noncentral t)",
      "  Difference: 0.096, 90% CI [-0.035, 0.227]{, t(81) = 1.22, p = .225}",
      "  Hedges's g: 0.272, 90% CI [-0.097, 0.644] (noncentral t)"
    ),
    results = c(
      paste0("The difference of RP relative to Control was 0.020, 90% CI [-0.107, 0.146]",
             "{, t(83) = 0.257, p = .797}, g = 0.056, 90% CI [-0.306, 0.419]."),
      paste0("The difference of GS relative to Control was 0.096, 90% CI [-0.035, 0.227]",
             "{, t(81) = 1.223, p = .225}, g = 0.272, 90% CI [-0.097, 0.644].")
    )
  ),
  several_summary = list(
    print = c(
      "  Difference: 1.000, 90% CI [0.326, 1.674]{, t(39) = 2.50, p = .017}",
      "  Hedges's g: 0.766, 90% CI [0.242, 1.310] (noncentral t)",
      "  Difference: -0.500, 90% CI [-1.411, 0.411]{, t(41) = -0.92, p = .361}",
      "  Hedges's g: -0.277, 90% CI [-0.785, 0.224] (noncentral t)"
    ),
    results = c(
      paste0("The difference of GS relative to Control was 1.000, 90% CI [0.326, 1.674]",
             "{, t(39) = 2.498, p = .017}, g = 0.766, 90% CI [0.242, 1.310]."),
      paste0("The difference of RP relative to Control was -0.500, 90% CI [-1.411, 0.411]",
             "{, t(41) = -0.924, p = .361}, g = -0.277, 90% CI [-0.785, 0.224].")
    )
  )
)

# The former text with its marked tests, or without them.
former_text <- function(x, assignment) {
  if (assignment == "nonrandom") gsub("[{}]", "", x) else gsub("[{][^}]*[}]", "", x)
}

# The print and the report of a comparison: the former ones, or without
# their t tests and with intervals in place of p-values.
expected_output <- function(case, assignment) {
  tested <- assignment == "nonrandom"
  several <- startsWith(case, "several")
  list(
    print = c(
      former_text(former_output[[case]]$print, assignment),
      if (several && tested) {
        c("", "Each comparison uses the two groups it compares; the p-values are not",
          "adjusted for the number of comparisons.")
      } else if (several) {
        c("", "Each comparison uses the two groups it compares; the confidence intervals",
          "are not adjusted for the number of comparisons.")
      },
      "", "The unpretested arms have no pretest, so their baseline cannot be checked",
      "or adjusted for with the study's own data."
    ),
    method = if (several) {
      paste0(
        "Baseline equivalence of the pretested arms was examined by comparing the pretest ",
        "scores of each treatment's pretested group with those of the pretested control ",
        "group, with Hedges's g and a noncentral-t interval (Cumming & Finch, 2001; Kelley, ",
        "2007). Each comparison used only the two groups it compared, and the ",
        if (tested) "p-values" else "confidence intervals",
        " were not adjusted for the number of comparisons."
      )
    } else {
      paste0(
        "Baseline equivalence of the pretested arms was examined by comparing their pretest ",
        "scores, with Hedges's g and a noncentral-t interval (Cumming & Finch, 2001; Kelley, ",
        "2007)."
      )
    },
    results = c(
      former_text(former_output[[case]]$results, assignment),
      "The unpretested arms have no pretest, so their baseline could not be checked."
    )
  )
}

# A t statistic, its degrees of freedom, or a p-value, in text or Markdown.
test_pattern <- paste0(
  "(^|[^A-Za-z])[*]?t[*]?[(]|(^|[^A-Za-z])[*]?p[*]? ?[<=>]|",
  "p-value|p value|p[.]value|statistic|degrees of freedom|signific"
)
without_assignment <- function(b) {
  b$assignment <- NULL
  b
}

test_that("the default prints and reports the difference without a test (#192)", {
  for (case in names(assignment_cases)) {
    f <- assignment_cases[[case]]
    b <- f()
    expect_identical(b, f(assignment = "random"), info = case)
    expected <- expected_output(case, "random")

    out <- utils::capture.output(print(b))
    expect_identical(out, expected$print, info = case)
    r <- report_solomon(b)
    expect_identical(r$method, expected$method, info = case)
    expect_identical(r$results, expected$results, info = case)

    # Neither holds a test anywhere: at other digits, in Markdown, in the
    # printed report, or in its table.
    shown <- function(b) {
      md <- report_solomon(b, format = "markdown")
      r <- report_solomon(b, digits = 3)
      c(utils::capture.output(print(b, digits = 3)), md$method, md$results, md$design,
        utils::capture.output(print(r)), names(r$table))
    }
    expect_no_match(shown(b), test_pattern)
    expect_match(shown(b), "95% CI [", fixed = TRUE, all = FALSE)
    # The pattern finds the tests that `"nonrandom"` shows.
    expect_gte(sum(grepl(test_pattern, shown(f(assignment = "nonrandom")))), 3L)
  }
})

test_that("`assignment = \"nonrandom\"` prints and reports as before (#192)", {
  for (case in names(assignment_cases)) {
    b <- assignment_cases[[case]](assignment = "nonrandom")
    expected <- expected_output(case, "nonrandom")
    expect_identical(utils::capture.output(print(b)), expected$print, info = case)
    r <- report_solomon(b)
    expect_identical(r$method, expected$method, info = case)
    expect_identical(r$results, expected$results, info = case)
    md <- report_solomon(b, format = "markdown")
    expect_match(md$results, "\\*t\\*\\(\\d+\\) = -?[0-9.]+, \\*p\\* = \\.\\d{3}, g = ",
                 all = FALSE)
    expect_identical(r$table, if (is.null(b$comparisons)) b$groups else b$comparisons,
                     info = case)
  }
})

test_that("the output follows `digits` and `conf_level` under either assignment (#192)", {
  for (case in names(assignment_cases)) {
    for (assignment in c("random", "nonrandom")) {
      info <- paste(case, assignment)
      b <- assignment_cases[[case]](assignment = assignment, conf_level = 0.9)
      out <- utils::capture.output(print(b, digits = 3))
      expect_identical(grep("Difference:|Hedges's g:", out, value = TRUE),
                       former_text(former_precise[[case]]$print, assignment), info = info)
      results <- report_solomon(b, digits = 3)$results
      expect_identical(grep(" difference of ", results, value = TRUE, ignore.case = TRUE),
                       former_text(former_precise[[case]]$results, assignment), info = info)
    }
  }
})

test_that("`assignment` changes no stored result (#192)", {
  # The elements of a comparison before `assignment` was added.
  one <- c("groups", "difference", "std.error", "statistic", "df", "p.value", "conf.low",
           "conf.high", "g", "g.low", "g.high", "conf_level", "source")
  several <- c("groups", "comparisons", "conditions", "conf_level", "source")
  for (case in names(assignment_cases)) {
    f <- assignment_cases[[case]]
    random <- f()
    nonrandom <- f(assignment = "nonrandom")
    before <- if (startsWith(case, "several")) several else one
    # Individual data also count who has no group (issue #213).
    counts <- if (identical(random$source, "individual data")) "n_missing_assignment"
    expect_named(random, c(before, "assignment", counts))
    expect_identical(without_assignment(random), without_assignment(nonrandom), info = case)
    expect_identical(random$assignment, "random")
    expect_identical(nonrandom$assignment, "nonrandom")
    # A name of the value given is not kept.
    expect_identical(f(assignment = c(assignment = "nonrandom")), nonrandom, info = case)
  }

  # The test that the default leaves out of its output is still there.
  b <- assignment_cases$one_data()
  pre <- solomon_example[solomon_example$pretested == 1, ]
  tt <- stats::t.test(pre$y_pre[pre$treat == 1], pre$y_pre[pre$treat == 0], var.equal = TRUE)
  expect_equal(c(b$statistic, b$df, b$p.value),
               unname(c(tt$statistic, tt$parameter, tt$p.value)), tolerance = 1e-10)
  k <- assignment_cases$several_data()
  expect_named(
    k$comparisons,
    c("comparison", "difference", "std.error", "statistic", "df", "p.value", "conf.low",
      "conf.high", "g", "g.low", "g.high")
  )
  # The report's table holds what its sentences give.
  expect_identical(
    report_solomon(k)$table,
    k$comparisons[c("comparison", "difference", "std.error", "conf.low", "conf.high", "g",
                    "g.low", "g.high")]
  )

  # The new argument is last, so calls by position are unchanged.
  expect_identical(
    names(formals(baseline_solomon)),
    c("y_pre", "treat", "pretested", "n", "mean", "sd", "conf_level", "control", "data",
      "assignment")
  )
})

test_that("a baseline report cites the same works under either assignment (#192)", {
  for (case in names(assignment_cases)) {
    f <- assignment_cases[[case]]
    keys <- c("cumming2001", "kelley2007", "solomon1949",
              if (startsWith(case, "several")) "steyn2009")
    expected <- gsub("*", "", unname(.solomon_reference_text[keys]), fixed = TRUE)
    expect_identical(report_solomon(f())$references, expected, info = case)
    expect_identical(report_solomon(f(assignment = "nonrandom"))$references, expected,
                     info = case)
  }
})

test_that("an invalid `assignment` is refused by name (#192)", {
  message <- "`assignment` must be \"random\" or \"nonrandom\"."
  for (f in assignment_cases) {
    for (bad in list("randomized", "non", "Random", "", NA, NA_character_, NULL, TRUE, 1,
                     c("nonrandom", "random"), character(0), list("random"))) {
      expect_error(f(assignment = bad), message, fixed = TRUE)
    }
  }
})

test_that("an invalid `design$assignment` is refused by name (#192)", {
  message <- "`design$assignment` must be \"random\" or \"nonrandom\"."
  for (bad in list("randomized", NA, c("random", "nonrandom"), character(0))) {
    expect_error(
      report_solomon(assignment_cases$one_data(), design = list(assignment = bad)),
      message, fixed = TRUE
    )
  }
})

test_that("a baseline report and its design agree on the assignment (#192)", {
  f <- assignment_cases$one_data
  # The same assignment twice.
  r <- report_solomon(f(), design = list(assignment = "random"))
  expect_match(r$design, "Participants were randomly assigned", fixed = TRUE, all = FALSE)
  expect_no_match(r$results, test_pattern)
  r <- report_solomon(f(assignment = "nonrandom"), design = list(assignment = "nonrandom"))
  expect_match(r$design, "not formed by random assignment", fixed = TRUE, all = FALSE)
  expect_match(r$results[1], "t(58) = 0.02, p = .981", fixed = TRUE)

  # Two assignments that differ.
  expect_error(
    report_solomon(f(), design = list(assignment = "nonrandom")),
    "`design$assignment` is \"nonrandom\", but the baseline comparison was made with `assignment = \"random\"`",
    fixed = TRUE
  )
  expect_error(
    report_solomon(f(assignment = "nonrandom"), design = list(assignment = "random")),
    "`design$assignment` is \"random\", but the baseline comparison was made with `assignment = \"nonrandom\"`",
    fixed = TRUE
  )
  expect_error(report_solomon(f(), design = list(assignment = "maybe")), "must be")
})

test_that("a named or factor `design$assignment` is read by its value (#192)", {
  fits <- list(
    random = assignment_cases$one_data(),
    nonrandom = assignment_cases$one_data(assignment = "nonrandom"),
    # A comparison that does not record its assignment, and another analysis.
    stored = without_assignment(assignment_cases$several_data()),
    glm = with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  )
  report <- function(fit, value) report_solomon(fit, design = list(assignment = value))
  for (assignment in c("random", "nonrandom")) {
    other <- setdiff(c("random", "nonrandom"), assignment)
    for (k in setdiff(names(fits), other)) {
      expected <- report(fits[[k]], assignment)
      expect_match(
        expected$design,
        if (assignment == "random") "randomly assigned" else "not formed by random assignment",
        fixed = TRUE, all = FALSE
      )
      for (value in list(c(assignment = assignment), factor(assignment))) {
        expect_identical(report(fits[[k]], value), expected, info = paste(k, assignment))
      }
    }
  }
  expect_error(
    report(fits$random, c(assignment = "nonrandom")),
    "`design$assignment` is \"nonrandom\", but the baseline comparison was made with `assignment = \"random\"`",
    fixed = TRUE
  )
  expect_error(report(fits$random, factor("maybe")), "must be")
})

test_that("a comparison made by an earlier version is shown without a test (#192)", {
  for (case in names(assignment_cases)) {
    f <- assignment_cases[[case]]
    stored <- without_assignment(f())
    expect_identical(utils::capture.output(print(stored)),
                     expected_output(case, "random")$print, info = case)
    expect_identical(report_solomon(stored), report_solomon(f()), info = case)
    # The design can say what the comparison does not.
    for (assignment in c("random", "nonrandom")) {
      design <- list(assignment = assignment)
      expect_identical(report_solomon(stored, design = design),
                       report_solomon(f(assignment = assignment), design = design), info = case)
    }
    # Only an element of exactly this name records the assignment.
    stored$assignment_note <- "nonrandom"
    expect_identical(utils::capture.output(print(stored)),
                     expected_output(case, "random")$print, info = case)
  }
})

test_that("the help page says why the test is left out (#192)", {
  rd <- test_path("..", "..", "man", "baseline_solomon.Rd")
  skip_if_not(file.exists(rd), "the source man/ directory is not available")
  text <- paste(readLines(rd, encoding = "UTF-8"), collapse = " ")
  expect_match(text, "Hopewell et al. (2025, item 25) advise that such tests not be reported",
               fixed = TRUE)
  expect_match(text, "https://doi.org/10.1136/bmj-2024-081124", fixed = TRUE)
  expect_match(text, "It matters most when groups were not formed by random assignment",
               fixed = TRUE)
})
