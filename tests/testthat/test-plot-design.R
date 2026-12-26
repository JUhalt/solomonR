design_symbols <- function(p) {
  d <- p$data
  d <- d[order(d$group, d$step), ]
  split(d$symbol, d$group)
}

summary_layer <- function(p) {
  layers <- Filter(function(l) "text" %in% names(l$data), p$layers)
  if (length(layers) == 0L) return(NULL)
  d <- layers[[1]]$data
  # The first group first. The levels run from the bottom of the figure up;
  # by name, "Group 10" comes before "Group 1:" in the C collation.
  d[order(d$row, decreasing = TRUE), ]
}


test_that("the generic schematic follows Campbell and Stanley's notation", {

  p <- plot_solomon_design()
  expect_s3_class(p, "ggplot")
  expect_equal(nrow(p$data), 16L)

  dash <- intToUtf8(0x2014)
  symbols <- design_symbols(p)
  expect_equal(symbols[["1"]], c("R", "O", "X", "O"))
  expect_equal(symbols[["2"]], c("R", "O", dash, "O"))
  expect_equal(symbols[["3"]], c("R", dash, "X", "O"))
  expect_equal(symbols[["4"]], c("R", dash, dash, "O"))

  expect_equal(levels(p$data$step), c("Randomized", "Pretest", "Treatment", "Posttest"))
  expect_null(summary_layer(p))
  expect_null(p$labels$caption)
})


test_that("data label each group with its size and posttest mean", {

  p <- with(solomon_example, plot_solomon_design(y_post, treat, pretested))
  s <- summary_layer(p)

  expected <- stats::aggregate(y_post ~ treat + pretested, data = solomon_example,
                               FUN = function(v) c(n = length(v), mean = mean(v)))
  expect_equal(sort(s$n), sort(unname(expected$y_post[, "n"])))
  expect_equal(sort(s$mean), sort(unname(expected$y_post[, "mean"])))
  expect_true(all(s$status == "ok"))
  expect_null(p$labels$caption)

  g1 <- s[s$row == "Group 1: pretested, treatment", ]
  in_g1 <- solomon_example$treat == 1 & solomon_example$pretested == 1
  expect_equal(g1$mean, mean(solomon_example$y_post[in_g1]))
  expect_match(g1$text, sprintf("posttest mean %s", formatC(g1$mean, format = "f", digits = 2)))
})


test_that("a fitted model gives the same labels as the raw data", {

  fit <- with(solomon_example, fit_solomon_glm(y_post, treat, pretested, y_pre))
  from_fit <- summary_layer(plot_solomon_design(fit))
  from_data <- summary_layer(with(solomon_example, plot_solomon_design(y_post, treat, pretested)))
  expect_equal(from_fit$text, from_data$text)
})


test_that("empty and sparse groups are flagged rather than hidden", {

  d <- solomon_example
  d <- d[!(d$treat == 1 & d$pretested == 0), ]
  p <- with(d, plot_solomon_design(y_post, treat, pretested))
  s <- summary_layer(p)
  empty <- s[s$row == "Group 3: unpretested, treatment", ]
  expect_equal(empty$status, "empty")
  expect_equal(empty$text, "n = 0 (empty group)")
  expect_match(p$labels$caption, "Group 3: unpretested, treatment")

  d2 <- solomon_example
  g4 <- which(d2$treat == 0 & d2$pretested == 0)
  d2$y_post[g4[-1]] <- NA
  s2 <- summary_layer(with(d2, plot_solomon_design(y_post, treat, pretested)))
  sparse <- s2[s2$row == "Group 4: unpretested, control", ]
  expect_equal(sparse$status, "sparse")
  expect_match(sparse$text, "\\(sparse\\)")
})


test_that("the key, the caption, and the group summaries are set to fit (#108)", {

  dash <- intToUtf8(0x2014)
  p <- plot_solomon_design()
  # The notation on one line and the treatment on the next, as in the
  # figures of designs with several treatments.
  expect_equal(p$labels$subtitle,
               paste0("R = random assignment; O = observation; ", dash,
                      " = not given by design\nX = treatment"))
  expect_equal(p$theme$plot.title.position, "plot")
  expect_null(p$labels$caption)

  # The flagged groups and the rule each start a line; the rule is wrapped.
  d <- solomon_example[!(solomon_example$treat == 1 & solomon_example$pretested == 0), ]
  flagged <- with(d, plot_solomon_design(y_post, treat, pretested))
  expect_equal(
    strsplit(flagged$labels$caption, "\n", fixed = TRUE)[[1]],
    c("Flagged: Group 3: unpretested, treatment.",
      "At least two observed posttest scores per group are needed to estimate within-group",
      "variability.")
  )
  expect_equal(flagged$theme$plot.caption$hjust, 0)
  expect_equal(flagged$theme$plot.caption.position, "plot")

  # A group's size and its posttest mean are set on two lines.
  s <- summary_layer(with(solomon_example, plot_solomon_design(y_post, treat, pretested)))
  g1 <- s[s$row == "Group 1: pretested, treatment", ]
  expect_equal(g1$text, sprintf("n = %d\nposttest mean %s", g1$n,
                                formatC(g1$mean, format = "f", digits = 2)))
})


test_that("the group summaries take one line when the design has ten or more groups (#108)", {

  expect_equal(vapply(c(4L, 6L, 8L, 10L, 12L), .solomon_design_summary_lines, integer(1)),
               c(2L, 2L, 2L, 1L, 1L))

  k_data <- function(k) {
    d <- expand.grid(id = 1:5, condition = c("Control", paste0("T", seq_len(k))),
                     pretested = c(1, 0), stringsAsFactors = FALSE)
    d$y <- seq_len(nrow(d))
    d
  }
  # Group 1 (pretested, T1) holds rows 6 to 10 of the data: a mean of 8.
  eight <- summary_layer(plot_solomon_design(y, condition, pretested, control = "Control",
                                             data = k_data(3)))
  expect_equal(eight$text[eight$row == "Group 1: pretested, T1"], "n = 5\nposttest mean 8.00")
  ten <- summary_layer(plot_solomon_design(y, condition, pretested, control = "Control",
                                           data = k_data(4)))
  expect_equal(ten$text[ten$row == "Group 1: pretested, T1"], "n = 5; posttest mean 8.00")
  expect_false(any(grepl("\n", ten$text, fixed = TRUE)))

  # A sparse group keeps its flag on one line.
  d <- k_data(4)
  d$y[d$condition == "T2" & d$pretested == 0][-1] <- NA
  sparse <- summary_layer(plot_solomon_design(y, condition, pretested, control = "Control", data = d))
  expect_match(sparse$text[sparse$row == "Group 7: unpretested, T2"],
               "^n = 5; 1 posttest; mean [0-9.]+ \\(sparse\\)$")
})


test_that("the rows are drawn at the positions 1, 2, and so on, from the bottom (#108)", {

  p <- with(solomon_example, plot_solomon_design(y_post, treat, pretested))
  params <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  expect_equal(as.numeric(params$y$get_breaks()), 1:4)
  expect_equal(params$y$get_labels(), levels(p$data$row))
  expect_equal(levels(p$data$row)[c(1, 4)],
               c("Group 4: unpretested, control", "Group 1: pretested, treatment"))

  # The hidden secondary axis carries each group's summary in the row order.
  s <- summary_layer(p)
  expect_equal(params$y.sec$get_labels(), s$text[order(as.integer(s$row))])

  # A layer added by group label, as the help page shows, lands on its row.
  extra <- data.frame(step = "Posttest", label = "Group 1: pretested, treatment")
  q <- p + ggplot2::geom_point(
    data = extra, ggplot2::aes(x = step, y = match(label, levels(p$data$row))),
    inherit.aes = FALSE
  )
  added <- ggplot2::layer_data(q, length(q$layers))
  expect_equal(as.numeric(added$y), 4)
  expect_equal(as.numeric(added$x), 4)
})


test_that("incomplete or miscoded inputs are refused", {

  expect_error(plot_solomon_design(solomon_example$y_post), "`treat` and `pretested` are required")
  expect_error(
    with(solomon_example, plot_solomon_design(y_post, treat * 2, pretested)),
    "treat"
  )
})


# ---- Rows D1 to D3, U6, and U7 of issue #198 -----------------------------------

one_line <- function(text) gsub("\\s+", " ", text)

# The notes under the symbols, by step and group.
notes_of <- function(p) {
  d <- p$data[order(p$data$group), ]
  split(d$note, d$step)
}

# 16 classes of 8, four in each group.
design_clusters <- function() {
  withr::with_seed(1980340, {
    d <- expand.grid(i = 1:8, class = 1:16)
    d$treat <- as.integer(d$class %% 2 == 0)
    d$pretested <- as.integer(d$class <= 8)
    d$score <- round(stats::rnorm(nrow(d), 50, 8), 1)
    d$pass <- as.integer(d$score > 51)
    d
  })
}


test_that("each group's n and the n of its mean are given (row D1)", {

  d <- solomon_example
  d$age <- withr::with_seed(1980341, round(stats::rnorm(nrow(d), 40, 8)))
  d$y_post[c(1, 2, 31, 70)] <- NA
  d$y_pre[c(2, 3, 32)] <- NA
  d$age[c(5, 90)] <- NA
  for (handling in c("drop", "indicator")) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = age,
                                            missing_pretest = handling, data = d))
    p <- plot_solomon_design(fit)
    s <- summary_layer(p)
    # The counts that report_solomon() makes for a fit, without the shared
    # table, in the order of the groups.
    analyzed <- as.integer(.report_handlers$solomon_glm(fit, 2L, FALSE)$cells)
    expect_identical(s$n_observed, analyzed)
    expect_identical(s$n, rep(30L, 4))
    expect_identical(sub("\n.*", "", s$text),
                     c(sprintf("n = 30; %d analyzed", analyzed[1:3]), "n = 30"))
    used <- !is.na(d$y_post) & !is.na(d$age) &
      (handling == "indicator" | d$pretested == 0 | !is.na(d$y_pre))
    g1 <- d$treat == 1 & d$pretested == 1 & used
    expect_equal(s$mean[1], mean(d$y_post[g1]))
    # The pretested participants with a pretest, under their O.
    expect_identical(notes_of(p)$Pretest, c("28 of 30", "29 of 30", "", ""))
    expect_match(one_line(p$labels$caption), "Not analyzed by the model: 4 without a posttest",
                 fixed = TRUE)
    expect_identical(grepl("pretested without a pretest", p$labels$caption), handling == "drop")
  }

  # Data have no model: the posttests are counted.
  p <- plot_solomon_design(y_post, treat, pretested, data = d)
  s <- summary_layer(p)
  expect_identical(sub("\n.*", "", s$text),
                   c("n = 30; 28 posttests", "n = 30; 29 posttests", "n = 30; 29 posttests", "n = 30"))
  expect_match(p$labels$caption, "Not in the means: 4 without a posttest.", fixed = TRUE)
  expect_identical(unique(p$data$note), "")

  # The numbers of the record: mai2020.
  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                         control = "Control", data = mai2020)
  s <- summary_layer(plot_solomon_design(fit))
  expect_identical(s$n, c(35L, 33L, 50L, 31L, 27L, 35L))
  expect_identical(s$n_observed, c(24L, 23L, 27L, 22L, 15L, 22L))
})


test_that("designs of eight groups or more give the pretested in the caption (row D1)", {

  # In the first group 3 of 12 have no pretest and 2 others no posttest; in
  # the last pretested one, the control, 1 has no pretest.
  d <- withr::with_seed(1980301, {
    d <- expand.grid(i = 1:12, arm = c("A", "B", "C", "Control"), pretested = 1:0,
                     stringsAsFactors = FALSE)
    d$y <- stats::rnorm(nrow(d), 50, 10)
    d$x <- ifelse(d$pretested == 1, stats::rnorm(nrow(d), 50, 10), NA)
    d
  })
  pretested <- d$pretested == 1
  d$x[d$arm == "A" & pretested & d$i <= 3] <- NA
  d$y[d$arm == "A" & pretested & d$i > 10] <- NA
  d$x[d$arm == "Control" & pretested & d$i == 1] <- NA
  # The pretests are counted alike whether the participants without one are
  # kept, the default, or dropped; those analyzed are not.
  analyzed <- list(indicator = c(10L, 12L), drop = c(7L, 11L))
  for (handling in names(analyzed)) {
    fit <- suppressWarnings(fit_solomon_glm(y, arm, pretested, x, control = "Control", data = d,
                                            missing_pretest = handling))
    p <- plot_solomon_design(fit)
    expect_identical(unique(p$data$note), "")
    expect_identical(summary_layer(p)$n_observed[c(1, 4)], analyzed[[handling]])
    expect_match(one_line(p$labels$caption),
                 "With a pretest score: 9 of 12 in Group 1 and 11 of 12 in Group 4.", fixed = TRUE)
  }
})


test_that("the figures of the data show the same counts and means (row U1)", {
  skip_on_cran()

  d <- mai2020
  d$pre_behavior[c(2, 9, 40)] <- NA
  fits <- list(
    suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                     control = "Control", data = d, missing_pretest = "drop")),
    suppressWarnings(fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                                     control = "Control", data = d,
                                     missing_pretest = "indicator")),
    with(solomon_example, fit_solomon_ml(y_post, treat, pretested, y_pre)),
    fit_solomon_glm(y_post, treat, pretested, y_pre, data = solomon_example)
  )
  for (fit in fits) {
    cells <- .solomon_cell_table(fit)
    design <- summary_layer(plot_solomon_design(fit))
    means <- plot_solomon_means(fit)$data
    means <- means[match(paste(cells$treat, cells$pretested), paste(means$treat, means$pretested)), ]
    change <- plot_solomon_change(fit)$data
    change <- change[change$time == "Posttest", ]
    handler <- .report_handlers[[intersect(class(fit), names(.report_handlers))[1]]]
    expect_identical(as.integer(handler(fit, 2L, FALSE)$cells), cells$n_analyzed)
    for (n in list(design$n_observed, means$n, change$n)) {
      expect_identical(as.integer(n), cells$n_analyzed)
    }
    for (n in list(design$n, means$n_data, change$n_data)) expect_identical(n, cells$n)
    for (m in list(design$mean, means$mean, change$mean)) expect_equal(m, cells$mean)
  }

  # plot_solomon(), from data, agrees with them.
  d <- solomon_example
  d$y_post[c(1, 40, 41)] <- NA
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  base <- suppressWarnings(plot_solomon(d$y_post, d$treat, d$pretested))
  means <- plot_solomon_means(y_post, treat, pretested, data = d)$data
  at <- match(paste(base$treat, base$pretested), paste(means$treat, means$pretested))
  for (v in c("n", "mean", "lo", "hi")) expect_equal(base[[v]], means[[v]][at])
})


test_that("clusters are counted, and R says when they were assigned (row D2)", {
  skip_on_cran()

  d <- design_clusters()
  p <- plot_solomon_design(score, treat, pretested, data = d, cluster = class)
  s <- summary_layer(p)
  expect_identical(sub("\n.*", "", s$text), rep("4 clusters, n = 32", 4))
  expect_identical(notes_of(p)$Randomized, rep("(clusters)", 4))
  expect_match(one_line(p$labels$caption), "R (clusters): each cluster is in one group only",
               fixed = TRUE)
  fit <- fit_solomon_glm(score, treat, pretested, robust = "CR2", cluster = class, data = d)
  expect_equal(summary_layer(plot_solomon_design(fit)), s)

  # Some not analyzed.
  d$score[1:3] <- NA
  s <- summary_layer(plot_solomon_design(score, treat, pretested, data = d, cluster = class))
  expect_match(s$text[2], "^4 clusters, n = 32\n29 posttests, mean [0-9.]+$")

  # A cluster without a posttest was assigned too, and is counted here;
  # plot_solomon_means() counts the clusters in the mean.
  lost <- design_clusters()
  first <- which(lost$treat == 1 & lost$pretested == 1)
  lost$score[lost$class == lost$class[first[1]]] <- NA
  s <- summary_layer(plot_solomon_design(score, treat, pretested, data = lost, cluster = class))
  expect_match(s$text[1], "^4 clusters, n = 32\n24 posttests, mean ")
  means <- plot_solomon_means(score, treat, pretested, data = lost, cluster = class)$data
  expect_identical(means$clusters[means$treat == 1 & means$pretested == 1], 3L)

  # A participant with a posttest but no cluster ID is not in the mean, so the
  # n of the mean is not the number of posttests: 27 were called posttests
  # where 29 were observed.
  d$class[4:5] <- NA
  group <- d$treat == 0 & d$pretested == 1
  expect_identical(sum(!is.na(d$score[group])), 29L)
  p <- plot_solomon_design(score, treat, pretested, data = d, cluster = class)
  s <- summary_layer(p)
  used <- group & !is.na(d$score) & !is.na(d$class)
  expect_identical(s$text[2], sprintf("4 clusters, n = 32\nmean of 27: %.2f", mean(d$score[used])))
  expect_match(s$text[1], "^4 clusters, n = 32\nposttest mean ")
  expect_match(p$labels$caption, "Not in the means: 3 without a posttest and 2 without a cluster ID.",
               fixed = TRUE)
  expect_no_match(paste(s$text, ggplot2::get_alt_text(p), collapse = " "), "27 posttests")

  # A group whose posttests are observed and whose cluster IDs are missing: it
  # is flagged for what it lacks, not for the posttests that it has.
  # validate_solomon() does not call it sparse.
  rule <- "At least two observed posttest scores per group are needed"
  few <- "Fewer than two of the observed posttests are in the mean:"
  figure <- function(d) {
    p <- plot_solomon_design(score, treat, pretested, data = d, cluster = class)
    list(text = summary_layer(p)$text, status = summary_layer(p)$status,
         caption = one_line(p$labels$caption))
  }
  d <- design_clusters()
  first <- which(d$treat == 1 & d$pretested == 1)
  d$class[first] <- NA
  p <- figure(d)
  expect_identical(p$status, c("few", "ok", "ok", "ok"))
  expect_identical(p$text[1], "0 clusters, n = 32\nmean of 0: NA (flagged)")
  expect_match(p$caption, "^Flagged: Group 1: pretested, treatment. Fewer than two")
  expect_match(p$caption, paste(few, "0 of 32 in Group 1. Not in the means: 32 without a cluster ID."),
               fixed = TRUE)
  expect_no_match(p$caption, rule)
  checked <- suppressWarnings(validate_solomon(score, treat, pretested, cluster = class, data = d))
  expect_false("sparse_cell" %in% checked$issues$check)
  # One participant in the mean, of 20 posttests.
  d$class[first[1]] <- "a"
  d$score[first[-(1:20)]] <- NA
  p <- figure(d)
  expect_identical(p$status[1], "few")
  expect_match(p$caption, paste(few, "1 of 20 in Group 1."), fixed = TRUE)
  # One posttest: the rule of validate_solomon(). Both rules, each for its own.
  d$score[first[-1]] <- NA
  d$class[d$treat == 0 & d$pretested == 0] <- NA
  p <- figure(d)
  expect_identical(p$status, c("sparse", "ok", "ok", "few"))
  expect_match(p$caption, rule, fixed = TRUE)
  expect_match(p$caption, paste(few, "0 of 32 in Group 4."), fixed = TRUE)
  checked <- suppressWarnings(validate_solomon(score, treat, pretested, cluster = class, data = d))
  sparse <- checked$issues$message[checked$issues$check == "sparse_cell"]
  expect_match(sparse, "in: [^;]*\\. At least two per cell")
  # No cluster ID at all: nothing is said of the clusters.
  d <- design_clusters()
  d$class <- NA
  p <- figure(d)
  expect_match(p$caption, "0 of 32 in Group 1, 0 of 32 in Group 2, 0 of 32 in Group 3, and 0 of 32",
               fixed = TRUE)
  expect_no_match(p$caption, "whole clusters")
  # A fit that analyzed one participant of a group.
  d <- design_clusters()
  d$age <- replace(d$score, first[-1], NA)
  fit <- suppressWarnings(fit_solomon_glm(score, treat, pretested, covariates = age,
                                          robust = "none", data = d))
  p <- plot_solomon_design(fit)
  expect_identical(summary_layer(p)$status, c("few", "ok", "ok", "ok"))
  expect_match(one_line(p$labels$caption), paste(few, "1 of 32 in Group 1."), fixed = TRUE)

  # Participants assigned within clusters: the clusters were not assigned.
  d <- design_clusters()
  d$class <- rep(1:8, 16)
  within <- plot_solomon_design(score, treat, pretested, data = d, cluster = class)
  expect_identical(unique(within$data$note), "")
  expect_match(one_line(within$labels$caption), "whole clusters were not assigned to the groups",
               fixed = TRUE)

  # Clusters assigned to the treatment, with pretesting varied within them: no
  # note under R, and no claim that the clusters were not assigned at all.
  d$class <- paste(d$treat, rep(1:4, length.out = nrow(d)))
  expect_true(all(tapply(d$treat, d$class, function(v) length(unique(v))) == 1L))
  split <- plot_solomon_design(score, treat, pretested, data = d, cluster = class)
  expect_identical(unique(split$data$note), "")
  expect_match(one_line(split$labels$caption),
               "more than one group: whole clusters were not assigned to the groups", fixed = TRUE)

  # Eight groups or more have no room for a note; the caption says it.
  m <- expand.grid(i = 1:12, condition = c("Control", paste0("T", 1:3)), pretested = c(1, 0),
                   stringsAsFactors = FALSE)
  m$y <- seq_len(nrow(m))
  m$class <- paste(m$condition, m$pretested, m$i %% 3)
  eight <- plot_solomon_design(y, condition, pretested, control = "Control", data = m,
                               cluster = class)
  expect_identical(unique(eight$data$note), "")
  expect_match(eight$labels$caption, "^R: each cluster is in one group only")

  # Ten groups or more have one line, "11 of 12", which the caption explains.
  m <- expand.grid(i = 1:12, condition = c("Control", paste0("T", 1:4)), pretested = c(1, 0),
                   stringsAsFactors = FALSE)
  m$y <- seq_len(nrow(m))
  m$class <- paste(m$condition, m$pretested, m$i %% 3)
  ten <- function(data) {
    plot_solomon_design(y, condition, pretested, control = "Control", data = data, cluster = class)
  }
  expect_no_match(ten(m)$labels$caption, "in a row")
  m$y[13] <- NA
  expect_match(summary_layer(ten(m))$text[1], "^3 clusters, 11 of 12; mean ")
  expect_match(one_line(ten(m)$labels$caption),
               "\"11 of 12\" in a row: the participants in the mean, of those in the group.",
               fixed = TRUE)
})


test_that("cluster and id without the data they describe are refused", {

  expect_error(plot_solomon_design(cluster = 1:4), "`cluster` describes the rows of the data")
  expect_error(plot_solomon_design(treatments = 2, id = 1:4), "`id` describes the rows of the data")
  expect_error(plot_solomon_design(cluster = treat, data = solomon_example), "give `y_post`")
})


test_that("a 0/1 outcome is given as a proportion with its counts (row D3)", {

  d <- kvalem1996[rep(seq_len(nrow(kvalem1996)), kvalem1996$n), c("treat", "pretested")]
  d$used <- unlist(lapply(seq_len(nrow(kvalem1996)), function(i) {
    rep(1:0, c(kvalem1996$events[i], kvalem1996$n[i] - kvalem1996$events[i]))
  }))
  fit <- fit_solomon_glm(used, treat, pretested, family = stats::binomial(), data = d)
  s <- summary_layer(plot_solomon_design(fit))
  expect_identical(s$text[1], "n = 73\nproportion .70 (51/73)")
  for (i in 1:4) {
    row <- kvalem1996[kvalem1996$treat == c(1, 0, 1, 0)[i] &
                        kvalem1996$pretested == c(1, 1, 0, 0)[i], ]
    expect_match(s$text[i], sprintf("(%d/%d)", row$events, row$n), fixed = TRUE)
  }
  expect_equal(summary_layer(plot_solomon_design(used, treat, pretested, data = d)), s)
  d$used[1:3] <- NA
  p <- plot_solomon_design(used, treat, pretested, data = d)
  expect_match(p$labels$caption, "Not in the proportions: 3 without a posttest.", fixed = TRUE)
  # The denominator is the n of the proportion, not of the group.
  first <- d[d$treat == d$treat[1] & d$pretested == d$pretested[1], ]
  events <- sum(first$used, na.rm = TRUE)
  n <- sum(!is.na(first$used))
  expect_identical(n, nrow(first) - 3L)
  text <- summary_layer(p)$text
  expect_match(text[grepl("; ", text)],
               sprintf("proportion %s (%d/%d)", .prop(events / n), events, n), fixed = TRUE)
})


test_that("what a fit holds is refused beside it, and NULL is not given (rows N1, C5, and D3)", {
  skip_on_cran()

  d <- solomon_example
  d$class <- rep(1:12, 10)
  d$id <- seq_len(nrow(d))
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)
  holds <- c(treat = "holds the groups", pretested = "holds the groups",
             y_pre = "holds the pretest", cluster = "holds the clusters",
             id = "holds one row for each participant", data = "holds the data",
             control = "names the control")
  given <- list(treat = d$treat, pretested = d$pretested, y_pre = d$y_pre, cluster = d$class,
                id = d$id, data = d, control = "Control")
  for (draw in list(plot_solomon_design, plot_solomon_means, plot_solomon_change)) {
    drawn <- draw(fit)$data
    takes <- intersect(names(holds), names(formals(draw)))
    expect_gte(length(takes), 6L)
    for (a in takes) {
      # By position and as `fit`. NULL is the default, so it is not given:
      # `treat = NULL` was refused, and so was a wrapper that passes its own
      # defaults on.
      for (fitted in list(list(fit), list(fit = fit))) {
        expect_error(do.call(draw, c(fitted, given[a])),
                     paste0("The fit already ", holds[[a]], "; leave `", a, "` unset."), fixed = TRUE)
        expect_equal(do.call(draw, c(fitted, stats::setNames(list(NULL), a)))$data, drawn)
      }
    }
    wrapper <- function(y = NULL, g = NULL, p = NULL, fit = NULL, id = NULL, data = NULL) {
      draw(y, g, p, fit = fit, id = id, data = data)
    }
    expect_equal(wrapper(fit = fit)$data, drawn)
    # Names of columns, with and without `data`.
    expect_error(draw(fit, treat, pretested, data = d), "leave `treat` unset", fixed = TRUE)
    expect_error(draw(fit, no_such_column, pretested), "leave `treat` unset", fixed = TRUE)
  }
  # `fit` is the fourth argument of the design figure.
  expect_equal(plot_solomon_design(NULL, NULL, NULL, fit)$data, plot_solomon_design(fit)$data)
  # A wrapper without defaults, whose own arguments are left out.
  for (plot in list(plot_solomon_design, plot_solomon_means, plot_solomon_change)) {
    bare <- function(x, treat, pretested, ...) plot(x, treat, pretested, ...)
    expect_equal(ggplot2::get_alt_text(bare(fit)), ggplot2::get_alt_text(plot(fit)))
    expect_error(bare(fit, solomon_example$treat), "leave `treat` unset", fixed = TRUE)
  }
})


test_that("other results and long data are refused with the reason (row D3)", {

  summary_fit <- with(steyn2005, solomon_from_summary(
    n = n, mean = mean, sd = sd, treat = condition, pretested = pretested, control = "Control"
  ))
  expect_error(plot_solomon_design(summary_fit), "solomon_from_summary()", fixed = TRUE,
               class = "solomonR_figure_fit_error")
  classic <- with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre))
  expect_error(plot_solomon_design(classic), "class \"solomon_classic\"", fixed = TRUE,
               class = "solomonR_figure_fit_error")
  long <- rbind(solomon_example, solomon_example)
  long$id <- rep(seq_len(nrow(solomon_example)), 2)
  expect_error(plot_solomon_design(y_post, treat, pretested, data = long, id = id),
               class = "solomonR_long_data_error")
})


test_that("long names give way to the key's marks in designs of ten groups or more", {
  skip_on_cran()

  long <- c("Relapse prevention, weekly", "Goal setting with a coach", "Role play", "Leaflet")
  p <- plot_solomon_design(treatments = long)
  labels <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y$get_labels()
  expect_identical(rev(labels)[c(1, 2, 5, 6)],
                   c("Group 1: pretested, X1", "Group 2: pretested, X2",
                     "Group 5: pretested, control", "Group 6: unpretested, X1"))
  # The plot's data keep the names.
  expect_true("Group 1: pretested, Relapse prevention, weekly" %in% levels(p$data$row))
})


test_that("the alternative text gives every row and its numbers (row U6)", {

  fit <- fit_solomon_glm(post_behavior, condition, pretested, pre_behavior,
                         control = "Control", data = mai2020)
  alt <- ggplot2::get_alt_text(plot_solomon_design(fit))
  s <- summary_layer(plot_solomon_design(fit))
  for (i in seq_len(nrow(s))) {
    expect_match(alt, as.character(s$row[i]), fixed = TRUE)
    expect_match(alt, gsub("\n", "; ", s$text[i], fixed = TRUE), fixed = TRUE)
  }
  expect_match(alt, "The groups have 27 to 50 participants each.", fixed = TRUE)
  alt <- ggplot2::get_alt_text(plot_solomon_design())
  expect_match(alt, "Group 3: unpretested, treatment: R, none, X, O.", fixed = TRUE)
})
