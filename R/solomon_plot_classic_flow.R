# Historical Tests A-I decision path (issue #29).

# The tests of the sequence, one row for each box of the figure: the name of
# the test, and its estimand in the package's terms (.classic_test_contrasts;
# F3 of issue #198). Test I combines two z values and has no estimand of its
# own, so its box names what it combines. S is the test the analyst selects
# among E, F, and G.
.classic_flow_nodes <- function(selected = NULL, flow = "1988") {
  names <- c(
    A = "Test A: 2 x 2 ANOVA",
    B = "Test B",
    C = "Test C",
    D = "Test D: 2 x 2 ANOVA",
    S = if (is.null(selected)) "Test E / F / G" else sprintf("Test %s: %s", selected, c(
      E = "ANCOVA", F = "gain scores", G = "repeated measures"
    )[[selected]]),
    H = "Test H: posttest only",
    I = "Test I: Stouffer's z",
    Stop = "Stop: effect detected"
  )
  estimand <- c(
    .classic_test_contrasts[c("A", "B", "C", "D")],
    S = .classic_test_contrasts[["E"]], H = .classic_test_contrasts[["H"]],
    I = "Walton Braver & Braver (1988)", Stop = "No later test is run"
  )
  nodes <- data.frame(node = names(names), name = unname(names), estimand = unname(estimand[names(names)]),
                      stringsAsFactors = FALSE)
  # Positions: the row of the tree, and the center and the width of the box,
  # in inches of a figure 7 inches wide. The later tests are on the right,
  # Tests B and C side by side under Test A, and the exit between them.
  nodes$row <- c(1, 2, 2, 1, 2, 3, 4, 3)
  nodes$x <- c(1.93, 0.96, 2.90, rep(5.58, 4), 1.93)
  nodes$width <- c(2.4, 1.88, 1.88, rep(2.5, 4), 2.4)
  if (flow == "1995") {
    # The 1995 revision removed Test D; the later tests move up one row.
    nodes <- nodes[nodes$node != "D", ]
    later <- nodes$node %in% c("S", "H", "I")
    nodes$row[later] <- nodes$row[later] - 1
  }
  rownames(nodes) <- NULL
  nodes
}

# The arrows between the tests. In the 1990 amendment, once Tests A and D
# are nonsignificant every test through Test I is run (Braver & Walton
# Braver, 1990, p. 322). The 1995 revision removed Test D (Walton Braver &
# Braver, 1995, as cited in Sawilowsky, 1996, p. 2).
#
# The arrows to "Stop" (F2 of issue #198): in the 1988 sequence no further
# test is run after a significant Test D, selected test, or Test H (Walton
# Braver & Braver, 1988, Figure 1 and p. 152), in the 1995 revision after a
# significant selected test or Test H, and in the 1990 amendment only after
# a significant Test D. Test I is the last test, whatever its result, so no
# arrow leaves it.
.classic_flow_edges <- function(flow = "1988") {
  edge <- function(from, to, label) {
    data.frame(from = from, to = to, label = label, stringsAsFactors = FALSE)
  }
  after_d <- if (flow == "1990") "always" else "not significant"
  exits <- switch(flow, `1988` = c("D", "S", "H"), `1990` = "D", `1995` = c("S", "H"))
  rbind(
    edge("A", c("B", "C"), c("significant", "")),
    if (flow == "1995") {
      edge("A", "S", "not significant")
    } else {
      edge(c("A", "D"), c("D", "S"), "not significant")
    },
    edge(c("S", "H"), c("H", "I"), after_d),
    # One label serves the exits, which share their last stretch.
    edge(exits, "Stop", c(rep("", length(exits) - 1L), "significant"))
  )
}

# Experiment-wise Type I error rates of the sequences in the package's
# replication of the published studies (issue #51): the proportion of 20,000
# data sets with no effect in which any test reached was significant, for
# normal data, 30 participants per group, an uncorrelated pretest, Test E,
# and every test at .05 or at the levels of the alpha allocation. They are
# the rates of the article "Historical Tests: Replicating the Published Error
# Rates" (condition 1, two-tailed Test I, in its file performance.csv), which
# the tests compare with these. In the 1990 amendment the tests after a
# nonsignificant Test D are all run, so that any one of them is significant
# in exactly the data sets in which the 1988 sequence, which stops at the
# first, finds one.
.classic_replicated_error <- c(
  `1988` = 0.1371, `1990` = 0.1371, `1995` = 0.13475,
  method1_conservative = 0.05845, method1_liberal = 0.0788,
  method2_conservative = 0.0559, method2_liberal = 0.081
)

# A significance level or an error rate without its leading zero.
.classic_flow_level <- function(x) sub("^0", "", format(x))

# The test statistic of a box, as print() gives it: F for Tests A to G, t for
# Test H, and z for Test I.
.classic_flow_statistic <- function(letter, result) {
  if (is.null(result) || is.null(result$p.value)) return("")
  p <- .apa_p(as.numeric(result$p.value[1]), md = FALSE)
  value <- if (letter == "I") {
    sprintf("z = %s", .analysis_number(result$z[1]))
  } else if (letter == "H") {
    sprintf("t(%s) = %s", .apa_df(result$df[1]), .analysis_number(result$statistic[1]))
  } else {
    sprintf("F(1, %s) = %s", .apa_df(result$df[1]), .analysis_number(result$F[1]))
  }
  paste(value, p, sep = ", ")
}

#' Historical Solomon decision path
#'
#' `r lifecycle::badge("stable")`
#' Draws the conditional Tests A-I sequence implemented in
#' [fit_solomon_classic()] as a decision tree. Test A (the Pretest x Treatment
#' interaction) decides the branch. If it is significant, Tests B and C
#' examine the treatment effect within each pretest condition. If not, Test D
#' examines the treatment main effect, followed if necessary by the selected
#' pretested-groups test (E, F, or G), Test H, and finally Test I, the
#' Walton Braver and Braver (1988) Stouffer combination. In the original
#' 1988 sequence each of these is reached only if the one before it is
#' nonsignificant; in the 1990 amendment (Braver & Walton Braver, 1990), all
#' of them are run once Test D is nonsignificant. The 1995 revision removed
#' Test D (Walton Braver & Braver, 1995, as cited in Sawilowsky, 1996, p. 2).
#'
#' The arrows to "Stop: effect detected" mark the tests after which the
#' sequence ends when they are significant: Tests D, E (or F or G), and H in
#' the 1988 sequence, Tests E and H in the 1995 revision, and only Test D in
#' the 1990 amendment. Test I is the last test, whatever its result.
#'
#' Each box names a test and what it estimates, in the terms of
#' [fit_solomon_glm()]. Given a fitted classic analysis, the boxes of the tests
#' it visited are shaded, with thicker borders and arrows, and give the test
#' statistic, its degrees of freedom, and its p-value, following the fit's
#' recorded path exactly; the caption gives its conclusion. With an
#' `alpha_allocation`, each box also gives the significance level of its test.
#'
#' The caption gives the experiment-wise Type I error rate of the sequence
#' drawn: the probability that at least one of the tests run is significant
#' when there is no effect. The rates come from the package's replication of
#' the published studies, with normal data, 30 participants per group, Test E,
#' and every test at .05 or at the levels of the allocation (see "Error rates
#' and the published replication" in [fit_solomon_classic()]).
#'
#' The figure is laid out to be drawn at least 7 inches wide and 4.5 inches
#' high, as in the vignettes and on the package website; its caption and
#' subtitle are broken into lines for that width. Its alternative text
#' (`ggplot2::get_alt_text()`) describes the sequence and gives the numbers of
#' the tests visited.
#'
#' The figure is a teaching and replication aid, not a recommended workflow.
#' Sawilowsky et al. (1994) found that the conditional sequence ending in
#' Test I has an experiment-wise Type I error rate well above its nominal
#' level; see `vignette("solomon-methods")`.
#'
#' @param fit Optional fit from [fit_solomon_classic()]. Without one, the
#'   generic diagram is drawn.
#' @param flow Version of the sequence to draw when `fit` is not given:
#'   `"1988"`, `"1990"`, or `"1995"`. With a fit, the fit's own version is
#'   used.
#'
#' @return A ggplot object.
#'
#' @references
#' Braver, S. L., & Walton Braver, M. C. (1990). Meta-analysis for Solomon
#' four-group designs reconsidered: A reply to Sawilowsky and Markman.
#' *Perceptual and Motor Skills, 71*(1), 321–322.
#' https://doi.org/10.2466/pms.1990.71.1.321
#'
#' Sawilowsky, S. S. (1996, June 23). *Controlling experiment-wise Type I error
#' of meta-analysis in the Solomon four-group design* \[Paper presentation\].
#' First International Conference on Multiple Comparisons, Tel Aviv, Israel.
#' <https://digitalcommons.wayne.edu/coe_tbf/29/>
#'
#' Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
#' Meta-analysis and the Solomon four-group design. *The Journal of Experimental
#' Education, 62*(4), 361–376. https://doi.org/10.1080/00220973.1994.9944140
#'
#' Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of the
#' Solomon four-group design: A meta-analytic approach. *Psychological Bulletin,
#' 104*(1), 150–154. https://doi.org/10.1037/0033-2909.104.1.150
#'
#' @examples
#' plot_classic_flow()
#' classic <- with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre))
#' plot_classic_flow(classic)
#' plot_classic_flow(flow = "1990")
#' plot_classic_flow(flow = "1995")
#'
#' @export
plot_classic_flow <- function(fit = NULL, flow = c("1988", "1990", "1995")) {

  if (!is.null(fit) && !inherits(fit, "solomon_classic")) {
    stop("`fit` must come from fit_solomon_classic().", call. = FALSE)
  }

  flow <- if (!is.null(fit) && !is.null(fit$settings$flow)) fit$settings$flow else match.arg(flow)
  selected <- if (is.null(fit)) NULL else fit$settings$selected_test
  allocation <- if (is.null(fit) || is.null(fit$settings$alpha_allocation)) "none" else fit$settings$alpha_allocation
  nodes <- .classic_flow_nodes(selected, flow)
  edges <- .classic_flow_edges(flow)
  nodes$visited <- FALSE
  edges$visited <- FALSE
  nodes$statistic <- ""
  subtitle <- sprintf("Historical Tests A-I sequence (%s flow)", flow)

  if (!is.null(fit)) {
    path <- ifelse(fit$path %in% c("E", "F", "G"), "S", fit$path)
    # The path ends at "Stop" when its last test has an exit and is
    # significant at its own level.
    last <- utils::tail(path, 1L)
    level <- fit$settings$alpha_levels[last]
    if (is.null(level) || is.na(level)) level <- fit$settings$alpha
    letter <- function(node) if (node == "S") selected else node
    stopped <- paste(last, "Stop") %in% paste(edges$from, edges$to) &&
      isTRUE(as.numeric(fit$tests[[letter(last)]]$result$p.value[1]) < level)
    if (stopped) path <- c(path, "Stop")
    nodes$visited <- nodes$node %in% path
    nodes$statistic <- vapply(seq_len(nrow(nodes)), function(i) {
      node <- nodes$node[i]
      if (!nodes$visited[i] || node == "Stop") return("")
      .classic_flow_statistic(letter(node), fit$tests[[letter(node)]]$result)
    }, character(1))
    if (allocation != "none") {
      # Each test's own level (F1 of issue #198). Tests B and C are outside
      # the allocation and keep `alpha`.
      tested <- nodes$node != "Stop"
      nodes$name[tested] <- sprintf("%s (alpha = %s)", nodes$name[tested], vapply(
        fit$settings$alpha_levels[nodes$node[tested]], .classic_flow_level, character(1)
      ))
    }

    step_pairs <- if (length(path) > 1L) paste(utils::head(path, -1L), utils::tail(path, -1L)) else character()
    if (all(c("B", "C") %in% path)) step_pairs <- c(step_pairs, "A C")
    edges$visited <- paste(edges$from, edges$to) %in% step_pairs

    alpha_text <- if (allocation == "none") {
      sprintf("alpha = %s", .classic_flow_level(fit$settings$alpha))
    } else {
      sprintf("alpha allocation: Method %s, %s limit; Sawilowsky, 1996, Table 4",
              substr(allocation, 7, 7), sub("^method[12]_", "", allocation))
    }
    # The path is never broken across lines.
    subtitle <- .fill_figure_text(
      c(sprintf("Path taken (%s flow): %s", flow, fit$path_string), sprintf("(%s)", alpha_text)),
      .figure_subtitle_size
    )
  }
  nodes$label <- paste0(nodes$name, "\n", nodes$estimand,
                        ifelse(nzchar(nodes$statistic), paste0("\n", nodes$statistic), ""))
  caption <- .wrap_figure_text(.classic_flow_caption(fit, flow, allocation), .figure_caption_size)

  # The boxes and the arrows are laid out in inches on the panel left by the
  # subtitle and the caption in a figure 7 inches wide and 4.5 inches high,
  # and grow with a larger one.
  count_lines <- function(text) length(strsplit(text, "\n", fixed = TRUE)[[1]])
  height <- .classic_flow_panel_height(count_lines(subtitle), count_lines(caption))
  nodes <- .classic_flow_boxes(nodes, height)
  arrows <- .classic_flow_arrows(nodes, edges)
  labels <- arrows$labels

  ggplot2::ggplot() +
    # The path taken is drawn last, over the arrows that share a stretch
    # with it.
    ggplot2::geom_path(
      data = arrows$paths,
      ggplot2::aes(x = x, y = y, group = order, linewidth = visited),
      arrow = ggplot2::arrow(length = ggplot2::unit(0.15, "cm")), colour = "grey40"
    ) +
    ggplot2::geom_text(
      data = labels,
      ggplot2::aes(x = x, y = y, label = label, hjust = hjust, vjust = vjust),
      size = .classic_flow_edge_size, colour = "grey30"
    ) +
    ggplot2::geom_rect(
      data = nodes,
      ggplot2::aes(xmin = left, xmax = right, ymin = bottom, ymax = top, fill = visited,
                   linewidth = visited),
      colour = "black"
    ) +
    # A little above the middle, because the text is centered without the
    # descent of its last line.
    ggplot2::geom_text(
      data = nodes, ggplot2::aes(x = x, y = y + 0.015, label = label),
      size = .classic_flow_node_size, lineheight = .classic_flow_lineheight
    ) +
    ggplot2::scale_fill_manual(values = c(`TRUE` = "#cfe3f2", `FALSE` = "white"), guide = "none") +
    ggplot2::scale_linewidth_manual(values = c(`TRUE` = 0.9, `FALSE` = 0.4), guide = "none") +
    ggplot2::coord_cartesian(xlim = c(0, .classic_flow_panel_width), ylim = c(0, height),
                             expand = FALSE, clip = "off") +
    ggplot2::labs(title = "Historical Solomon decision path", subtitle = subtitle, caption = caption,
                  alt = .classic_flow_alt(fit, flow, nodes)) +
    ggplot2::theme_void(base_size = 12) +
    # theme_void() has no plot margins; these are the margins of the other
    # figures, so that the title and the caption do not touch the edges.
    ggplot2::theme(plot.margin = ggplot2::margin(5.5, 5.5, 5.5, 5.5)) +
    .analysis_text_theme()
}

# The fit's conclusion, with its p-values in the form the boxes give them. That
# of the 1990 version, a returned value, writes "p = 0.763" and could write
# "p = 0.000".
.classic_flow_conclusion <- function(fit) {
  text <- fit$conclusion
  for (letter in names(fit$tests)) {
    p <- as.numeric(fit$tests[[letter]]$result$p.value[1])
    if (length(p) && !is.na(p)) {
      text <- sub(sprintf("Test %s p = %.3f", letter, p), sprintf("Test %s %s", letter, .apa_p(p, md = FALSE)),
                  text, fixed = TRUE)
    }
  }
  text
}

# The caption: the fit's conclusion, the caution, and the experiment-wise
# error rate of the sequence drawn, with the conditions it holds for.
.classic_flow_caption <- function(fit, flow, allocation) {
  allocated <- allocation != "none"
  rate <- .classic_replicated_error[[if (allocated) allocation else flow]]
  c(
    if (!is.null(fit)) .classic_flow_conclusion(fit),
    paste(
      "Teaching and replication aid, not a recommended workflow: the conditional",
      "sequence ending in Test I inflates experiment-wise Type I error",
      "(Sawilowsky et al., 1994).",
      sprintf(
        "In the package's replication (no effect, normal data, 30 per group, Test E, %s), the rate was %s.",
        if (allocated) "this alpha allocation" else "alpha = .05",
        sub("^0", "", sprintf("%.3f", rate))
      )
    )
  )
}

# Text sizes, in millimetres, of the nodes and of the edge labels.
.classic_flow_node_size <- 3.2
.classic_flow_edge_size <- 3
.classic_flow_lineheight <- 0.95

# Width, in inches, of the panel of a figure 7 inches wide: the figure less
# its margins of 5.5 points on each side.
.classic_flow_panel_width <- 7 - 2 * 5.5 / 72.27

# Height, in inches, of the panel when the figure is drawn 4.5 inches high,
# the smallest height it is laid out for, with `subtitle_lines` lines of
# subtitle and `caption_lines` lines of caption. The title, the plot margins,
# and the space around the subtitle and the caption take 0.546 inches, and
# each line of the subtitle or the caption takes 1.08 times its point size
# (a line height of 0.9, in lines set 1.2 times the size of their text), as
# measured on the pdf() device.
.classic_flow_panel_height <- function(subtitle_lines, caption_lines, height = 4.5) {
  height - 0.546 -
    1.08 * (subtitle_lines * .figure_subtitle_size + caption_lines * .figure_caption_size) / 72
}

# The boxes, in inches, on a panel `height` inches high. Every box has room
# for the largest number of lines in the figure: 1.2 * (lines - 1) + 1.46
# times the size of its text, which is the lines, set 1.2 times the size of
# the text apart, with a padding of a quarter line above and below and room
# for the descent of the last line. The rows share the panel, less a small
# space below the subtitle and above the caption.
.classic_flow_boxes <- function(nodes, height) {
  lines <- max(lengths(strsplit(nodes$label, "\n", fixed = TRUE)))
  half <- (1.2 * (lines - 1) + 1.46) * .classic_flow_node_size * ggplot2::.pt / 72 / 2
  rows <- max(nodes$row)
  space <- c(top = 0.06, bottom = 0.03)
  nodes$y <- height - space[["top"]] - half -
    (nodes$row - 1) * (height - sum(space) - 2 * half) / (rows - 1)
  nodes$left <- nodes$x - nodes$width / 2
  nodes$right <- nodes$x + nodes$width / 2
  nodes$bottom <- nodes$y - half
  nodes$top <- nodes$y + half
  nodes
}

# The arrows as paths of points, and their labels. An arrow to the box below
# runs straight down, from the edge of one box to the edge of the next, which
# for Tests B and C lies under Test A. The arrow to the first test on the
# right runs across. The exits leave the boxes on the right by their left
# side, meet in one vertical line, and reach "Stop" by its right side. The
# labels stand beside the arrows, not on them.
.classic_flow_arrows <- function(nodes, edges) {
  at <- function(node, column) nodes[[column]][match(node, nodes$node)]
  bus <- (at("C", "right") + at("S", "left")) / 2
  stop_y <- at("Stop", "y")
  one <- function(i) {
    from <- edges$from[i]
    to <- edges$to[i]
    if (to == "Stop") {
      # Below the middle of the box, where the arrow from Test A arrives.
      first <- at(from, "row") == 1
      y <- at(from, "y") - if (first) (at(from, "top") - at(from, "bottom")) / 4 else 0
      points <- data.frame(x = c(at(from, "left"), bus, bus, at("Stop", "right")),
                           y = c(y, y, stop_y, stop_y))
      label <- data.frame(x = (at("Stop", "right") + bus) / 2, y = stop_y + 0.05, hjust = 0.5, vjust = 0)
    } else if (at(from, "row") == at(to, "row")) {
      points <- data.frame(x = c(at(from, "right"), at(to, "left")), y = at(from, "y"))
      label <- data.frame(x = mean(points$x), y = at(from, "y") + 0.05, hjust = 0.5, vjust = 0)
    } else {
      points <- data.frame(x = at(to, "x"), y = c(at(from, "bottom"), at(to, "top")))
      # One label serves the two arrows to Tests B and C, between them.
      label <- if (from == "A") {
        data.frame(x = at("A", "x"), y = mean(points$y), hjust = 0.5, vjust = 0.5)
      } else {
        data.frame(x = at(to, "x") + 0.1, y = mean(points$y), hjust = 0, vjust = 0.5)
      }
    }
    keys <- data.frame(from = from, to = to, visited = edges$visited[i])
    list(points = cbind(keys, order = i + edges$visited[i] * nrow(edges), points),
         label = cbind(keys, label = edges$label[i], label))
  }
  all <- lapply(seq_len(nrow(edges)), one)
  paths <- do.call(rbind, lapply(all, `[[`, "points"))
  labels <- do.call(rbind, lapply(all, `[[`, "label"))
  list(paths = paths[order(paths$order), ], labels = labels[nzchar(labels$label), ])
}

# The alternative text: the sequence, and with a fit the numbers of every
# test visited and the conclusion.
.classic_flow_alt <- function(fit, flow, nodes) {
  intro <- paste0(
    "Decision tree of the historical Tests A to I, ", flow, " version. If Test A, the Pretest x ",
    "Treatment interaction, is significant, Tests B and C follow; if not, ",
    switch(
      flow,
      `1988` = paste("Tests D, E (or F or G), H, and I follow, each run only if the one before it is",
                     "not significant. A significant Test D, E, or H ends the sequence with an effect detected."),
      `1990` = paste("Test D follows. A significant Test D ends the sequence with an effect detected;",
                     "otherwise Tests E (or F or G), H, and I are always run."),
      `1995` = paste("Tests E (or F or G), H, and I follow, each run only if the one before it is not",
                     "significant. A significant Test E or H ends the sequence with an effect detected.")
    )
  )
  if (is.null(fit)) return(intro)
  visited <- nodes[nodes$visited & nodes$node != "Stop", ]
  visited <- visited[order(match(visited$node, c("A", "B", "C", "D", "S", "H", "I"))), ]
  tests <- sprintf("%s, %s: %s", visited$name, visited$estimand, visited$statistic)
  paste(intro, "Highlighted path:", paste0(paste(tests, collapse = "; "), "."), .classic_flow_conclusion(fit))
}
