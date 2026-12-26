# Layout checks for the package's figures (issue #108).
#
# A figure is built on a pdf(NULL) device of the size at which the vignettes
# or the pkgdown site draw it. The pdf() device measures text with Helvetica
# metrics, which are the same on every platform. Text widths are multiplied
# by `font_allowance`, so that a figure that passes also fits in DejaVu Sans,
# the default sans-serif font on most Linux systems and on the pkgdown site,
# whose text is about 14% wider than Helvetica's.
font_allowance <- 1.15

# The size, in inches, at which pkgdown draws a figure by default: 7.29 by
# 4.51 inches (700 pixels at 96 dpi, with an aspect ratio of 0.618). The
# tests give the sizes of the vignette figures where they use them.
pkgdown_size <- c(700 / 96, 700 / 96 * 0.618047)

# Opens a pdf(NULL) device, closed when the calling function returns.
local_figure_device <- function(width, height, env = parent.frame()) {
  grDevices::pdf(NULL, width = width, height = height)
  device <- grDevices::dev.cur()
  withr::defer(grDevices::dev.off(device), envir = env)
}

# Expects that the pdf() device can write all text of `p` in ISO Latin 1, its
# default encoding on Linux and macOS; Windows has a larger one. With the
# variable set, as R CMD check --as-cran sets it, a character without a code is
# an error. R writes a hyphen for a minus sign and for an en dash, which is no
# loss.
expect_latin1_text <- function(p, size) {
  withr::local_envvar("_R_CHECK_MBCS_CONVERSION_FAILURE_" = "true")
  grDevices::pdf(NULL, width = size[1], height = size[2], encoding = "ISOLatin1.enc")
  device <- grDevices::dev.cur()
  # An error while drawing leaves the device locked, and closing it then warns.
  withr::defer(suppressWarnings(grDevices::dev.off(device)))
  lost <- tryCatch({
    suppressWarnings(grid::grid.draw(ggplot2::ggplotGrob(p)))
    NULL
  }, error = conditionMessage)
  expect(is.null(lost), paste("The pdf() device cannot write this figure's text in ISO Latin 1:", lost))
  invisible(p)
}

# Widths and heights, in inches, of the columns and rows of the gtable of a
# plot drawn `width` by `height` inches, with one panel or several.
figure_geometry <- function(g, width, height) {
  is_null <- function(u) {
    vapply(seq_along(u), function(i) identical(grid::unitType(u[i]), "null"), logical(1))
  }
  widths <- grid::convertWidth(g$widths, "in", valueOnly = TRUE)
  heights <- grid::convertHeight(g$heights, "in", valueOnly = TRUE)
  null_w <- is_null(g$widths)
  null_h <- is_null(g$heights)
  widths[null_w] <- (width - sum(widths[!null_w])) / sum(null_w)
  heights[null_h] <- (height - sum(heights[!null_h])) / sum(null_h)
  # The panels of a faceted plot are named "panel-1-1" and so on; their
  # extent is taken from the first to the last.
  panel <- g$layout[grepl("^panel", g$layout$name), ]
  list(widths = widths, heights = heights,
       panel_width = sum(widths[min(panel$l):max(panel$r)]),
       panel_height = sum(heights[min(panel$t):max(panel$b)]),
       panel_left = sum(widths[seq_len(min(panel$l) - 1L)]))
}

# Width, in inches, of a title, subtitle, or caption, and of the cell of the
# figure it is set in.
figure_text_room <- function(p, size, element = "caption") {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  i <- which(g$layout$name == element)
  geometry <- figure_geometry(g, size[1], size[2])
  c(text = grid::convertWidth(grid::grobWidth(g$grobs[[i]]), "in", valueOnly = TRUE),
    room = sum(geometry$widths[g$layout$l[i]:g$layout$r[i]]))
}

# Expects the title, subtitle, and caption of `p` to fit their cells at
# `size`, with the allowance for wider fonts.
expect_figure_text_fits <- function(p, size) {
  for (element in c("title", "subtitle", "caption")) {
    room <- figure_text_room(p, size, element)
    expect(
      room[["text"]] * font_allowance <= room[["room"]],
      sprintf("The %s is %.2f inches wide (%.2f with the allowance) but has %.2f inches at %.2f by %.2f inches.",
              element, room[["text"]], room[["text"]] * font_allowance, room[["room"]],
              size[1], size[2])
    )
  }
  invisible(p)
}

# The smallest distance, in inches, between the labels of neighboring rows on
# the y axis of any panel of `p` at `size`; below 0 they overlap. The height
# of a panel is its share of the free height, by its number of rows.
row_label_gap <- function(p, size) {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  free <- grid::unitType(g$heights) == "null"
  heights <- grid::convertHeight(g$heights, "in", valueOnly = TRUE)
  share <- ifelse(free, as.numeric(g$heights), 0) / sum(as.numeric(g$heights)[free])
  heights[free] <- (size[2] - sum(heights[!free])) * share[free]
  text_of <- function(grob) {
    if (inherits(grob, "text")) return(list(grob))
    unlist(lapply(c(grob$children, grob$grobs), text_of), recursive = FALSE)
  }
  gaps <- lapply(grep("^axis-l", g$layout$name), function(i) {
    text <- text_of(g$grobs[[i]])
    if (!length(text) || length(text[[1]]$label) < 2L) return(NULL)
    text <- text[[1]]
    row <- order(as.numeric(text$y))
    block <- text_extent(as.character(text$label), text$gp$fontsize, text$gp$lineheight)[2, row]
    diff(as.numeric(text$y)[row]) * heights[g$layout$t[i]] - (block[-1] + block[-length(block)]) / 2
  })
  min(unlist(gaps))
}

# Width and height, in inches, of text set at `fontsize` points.
text_extent <- function(label, fontsize, lineheight = 1.2) {
  vapply(label, function(l) {
    grob <- grid::textGrob(l, gp = grid::gpar(fontsize = fontsize, lineheight = lineheight))
    c(grid::convertWidth(grid::grobWidth(grob), "in", valueOnly = TRUE),
      grid::convertHeight(grid::grobHeight(grob), "in", valueOnly = TRUE))
  }, numeric(2), USE.NAMES = FALSE)
}

# The layout of plot_classic_flow() drawn at `size`, in inches from the bottom
# left of the panel: the boxes; the text set in them, with its extent for a
# wider font; the edge labels; and the points of the arrows.
classic_flow_layout <- function(p, size) {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  geometry <- figure_geometry(g, size[1], size[2])
  params <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  to_x <- function(x) (x - params$x.range[1]) / diff(params$x.range) * geometry$panel_width
  to_y <- function(y) (y - params$y.range[1]) / diff(params$y.range) * geometry$panel_height

  geoms <- vapply(p$layers, function(l) class(l$geom)[1], character(1))
  nodes <- p$layers[[which(geoms == "GeomRect")]]$data
  arrows <- p$layers[[which(geoms == "GeomPath")]]$data
  edges <- p$layers[[which(geoms == "GeomText")[1]]]$data

  node_boxes <- data.frame(
    node = nodes$node,
    left = to_x(nodes$left), right = to_x(nodes$right),
    bottom = to_y(nodes$bottom), top = to_y(nodes$top)
  )
  node_pt <- .classic_flow_node_size * ggplot2::.pt
  extent <- text_extent(nodes$label, node_pt, lineheight = .classic_flow_lineheight)
  # The height with the descent of the last line.
  node_text <- data.frame(node = nodes$node, width = extent[1, ] * font_allowance,
                          height = extent[2, ] + 0.25 * node_pt / 72)

  edge_extent <- text_extent(edges$label, .classic_flow_edge_size * ggplot2::.pt)
  edge_w <- edge_extent[1, ] * font_allowance
  edge_h <- edge_extent[2, ]
  edge_x <- to_x(edges$x)
  edge_y <- to_y(edges$y)
  edge_boxes <- data.frame(
    edge = paste(edges$from, edges$to),
    left = edge_x - edges$hjust * edge_w, right = edge_x + (1 - edges$hjust) * edge_w,
    bottom = edge_y - edges$vjust * edge_h, top = edge_y + (1 - edges$vjust) * edge_h
  )

  list(nodes = node_boxes, text = node_text, edges = edge_boxes,
       arrows = data.frame(from = arrows$from, to = arrows$to, x = to_x(arrows$x), y = to_y(arrows$y)),
       panel_left = geometry$panel_left, panel_width = geometry$panel_width,
       panel_height = geometry$panel_height, width = size[1])
}

# The rows of text of a faceted figure drawn at `size` whose neighbours could
# run into each other: the axis labels, the labels that a geom_text() layer
# puts under the groups, and the panel titles. One row for each label, with
# its `kind`, the `row` of panels it is in, its centre `x` in inches from the
# left of the figure, and its `width` in inches.
facet_text_layout <- function(p, size) {
  local_figure_device(size[1], size[2])
  built <- ggplot2::ggplot_build(p)
  g <- ggplot2::ggplotGrob(p)
  widths <- grid::convertWidth(g$widths, "in", valueOnly = TRUE)
  free <- vapply(seq_along(g$widths), function(i) {
    identical(grid::unitType(g$widths[i]), "null")
  }, logical(1))
  # Panels with space = "free_x" have widths in proportion to their scales.
  share <- as.numeric(g$widths[free])
  widths[free] <- (size[1] - sum(widths[!free])) * share / sum(share)
  columns <- sort(unique(g$layout$l[grepl("^panel", g$layout$name)]))

  layout <- built$layout$layout
  texts <- which(vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1)))
  out <- lapply(seq_len(nrow(layout)), function(i) {
    params <- built$layout$panel_params[[i]]
    column <- columns[layout$COL[i]]
    left <- sum(widths[seq_len(column - 1L)])
    place <- function(x) left + (x - params$x.range[1]) / diff(params$x.range) * widths[column]
    one <- function(kind, label, x, fontsize) {
      if (!length(label)) return(NULL)
      data.frame(kind = kind, row = layout$ROW[i], label = label, x = x,
                 width = text_extent(label, fontsize)[1, ], stringsAsFactors = FALSE)
    }
    # A break outside a panel's scale is NA; those of a discrete scale are
    # its labels.
    ticks <- params$x$get_labels()
    at <- params$x$get_breaks()
    at <- if (is.numeric(at)) as.numeric(at) else seq_along(ticks)
    shown <- !is.na(at)
    under <- do.call(rbind, lapply(texts, function(t) {
      d <- built$data[[t]]
      d <- d[d$PANEL == layout$PANEL[i], ]
      one(paste("layer", t), as.character(d$label), place(as.numeric(d$x)), d$size[1] * ggplot2::.pt)
    }))
    strip <- p$facet$params$labeller(layout[i, names(p$facet$params$facets %||% p$facet$params$cols),
                                            drop = FALSE])
    rbind(one("axis", ticks[shown], place(at[shown]), 9.6), under,
          one("title", unlist(strip), left + widths[column] / 2, 9.6))
  })
  do.call(rbind, out)
}

# Expects no two neighbouring labels of `p` at `size` to touch, with the
# allowance for wider fonts, and none to pass the edge of the figure.
expect_facet_text_apart <- function(p, size) {
  text <- facet_text_layout(p, size)
  for (set in split(text, list(text$kind, text$row), drop = TRUE)) {
    set <- set[order(set$x), ]
    half <- set$width * font_allowance / 2
    n <- nrow(set)
    gap <- if (n > 1L) (set$x - half)[-1] - (set$x + half)[-n] else Inf
    worst <- which.min(gap)
    expect(min(gap) > 0, sprintf("\"%s\" and \"%s\" are %.2f inches apart at %.2f by %.2f inches.",
                                 set$label[worst], set$label[worst + 1L], min(gap), size[1], size[2]))
    expect(max(set$x + half) <= size[1] && min(set$x - half) >= 0,
           sprintf("A label of the %s runs past the edge of the figure.", set$kind[1]))
  }
  invisible(p)
}

# Room, in inches, around the labels that the geom_text() layer of
# plot_solomon_means() or plot_solomon_change() puts under the groups, in a
# figure drawn at `size`: `below`, from the lowest line of a label to the edge
# of its panel, negative when the edge cuts it; and `above`, from the lowest
# score, limit, or mean of the figure to the highest label.
figure_label_room <- function(p, size) {
  local_figure_device(size[1], size[2])
  built <- ggplot2::ggplot_build(p)
  g <- ggplot2::ggplotGrob(p)
  panels <- g$layout[grepl("^panel", g$layout$name), ]
  height <- figure_geometry(g, size[1], size[2])$heights[panels$t[1]]
  range <- built$layout$panel_params[[1]]$y.range
  to_inches <- function(y) (y - range[1]) / diff(range) * height
  is_text <- vapply(p$layers, function(l) inherits(l$geom, "GeomText"), logical(1))
  labels <- built$data[[which(is_text)]]
  tall <- text_extent(labels$label, labels$size[1] * ggplot2::.pt, labels$lineheight[1])[2, ]
  marks <- unlist(lapply(built$data[!is_text], function(d) d[intersect(c("y", "ymin"), names(d))]))
  c(below = min(to_inches(labels$y) - tall),
    above = min(to_inches(min(marks, na.rm = TRUE)) - to_inches(labels$y)), panel = height)
}

# The layer of plot_solomon_design() that draws the group sizes and means.
design_summary_layer <- function(p) {
  Filter(function(l) "text" %in% names(l$data), p$layers)[[1]]
}

# Widths, in inches, that plot_solomon_design() sets aside to the right of
# the schematic and that its group sizes and means need, and the widths of
# the column headings and of a column of the schematic, with and without
# the allowance for wider fonts. With the allowance, every width that
# depends on the font is widened by it.
design_layout <- function(p, size) {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  geometry <- figure_geometry(g, size[1], size[2])
  right <- g$layout[g$layout$name == "axis-r", ]
  layer <- design_summary_layer(p)
  params <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  wide_panel <- size[1] - (size[1] - geometry$panel_width) * font_allowance
  headings <- text_extent(levels(p$data$step), 0.8 * 12)[1, ]
  list(
    reserved = sum(geometry$widths[right$l:right$r]),
    needed = max(text_extent(layer$data$text, layer$aes_params$size * ggplot2::.pt)[1, ]),
    headings = headings * font_allowance,
    column = wide_panel / diff(params$x.range),
    headings_pdf = headings,
    column_pdf = geometry$panel_width / diff(params$x.range)
  )
}

# Space, in inches, between neighbouring group summaries of
# plot_solomon_design() drawn at `size`, from the bottom of one to the top
# of the next, and the space between the lines of one summary: the distance
# from one line to the next less the height of a line. Each summary is
# centred on its row.
design_summary_spacing <- function(p, size) {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  geometry <- figure_geometry(g, size[1], size[2])
  layer <- design_summary_layer(p)
  s <- layer$data[order(as.integer(layer$data$row)), ]
  fontsize <- layer$aes_params$size * ggplot2::.pt
  # geom_text() sets lines 1.2 apart unless the layer says otherwise.
  lineheight <- if (is.null(layer$aes_params$lineheight)) 1.2 else layer$aes_params$lineheight
  params <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]
  pitch <- geometry$panel_height / diff(params$y.range)
  heights <- text_extent(s$text, fontsize, lineheight)[2, ]
  line <- text_extent("posttest mean 56.23", fontsize, lineheight)[2]
  list(between = pitch - (utils::head(heights, -1) + utils::tail(heights, -1)) / 2,
       within = lineheight * 1.2 * fontsize / 72 - line)
}

# The points of the participants in plot_solomon_means() and
# plot_solomon_change(), or, in the latter without the participants, those of
# the means: the data of the layers, whose shape is mapped, with the colour,
# the fill, the shape, and the place drawn. NULL when there are none. The
# filled and the open points are two layers.
drawn_points <- function(p) {
  k <- which(vapply(p$layers, function(l) {
    inherits(l$geom, "GeomPoint") && is.null(l$aes_params$shape)
  }, NA))
  do.call(rbind, lapply(k, function(i) {
    drawn <- ggplot2::layer_data(p, i)
    all <- cbind(p$layers[[i]]$data, drawn[c("colour", "fill", "shape")],
                 drawn_group = as.integer(drawn$group), drawn_panel = as.integer(drawn$PANEL),
                 drawn_x = as.numeric(drawn$x), drawn_y = drawn$y)
    all[!is.na(all$drawn_y), , drop = FALSE]
  }))
}

# The panels of plot_solomon_change() in the order drawn, by the name over
# each: "Pretested control".
strip_names <- function(p) {
  g <- ggplot2::ggplotGrob(p)
  strips <- which(grepl("^strip-t", g$layout$name))
  strips <- strips[order(g$layout$t[strips], g$layout$l[strips])]
  text <- vapply(strips, function(i) {
    paste(drawn_text(g$grobs[[i]])$label, collapse = " ")
  }, "")
  gsub("\\s+", " ", text[nzchar(text)])
}

# The keys of the legends of a figure that are points: the outline and the
# fill of each, as "#0072B2", in one data frame for each legend.
legend_points <- function(p) {
  hex <- function(col) grDevices::rgb(t(grDevices::col2rgb(col)), maxColorValue = 255)
  points <- function(grob) {
    if (inherits(grob, "points")) {
      return(data.frame(colour = hex(grob$gp$col), fill = hex(grob$gp$fill), shape = grob$pch))
    }
    children <- if (inherits(grob, "gtable")) grob$grobs else if (inherits(grob, "gTree")) grob$children
    do.call(rbind, lapply(children, points))
  }
  g <- ggplot2::ggplotGrob(p)
  boxes <- g$grobs[grepl("^guide-box", g$layout$name)]
  legends <- unlist(lapply(boxes, function(b) b$grobs[b$layout$name == "guides"]), recursive = FALSE)
  lapply(legends, points)
}

# Labels and colours of the text a gtable draws, from every text grob in it.
# A colour set on an enclosing grob is passed down to the grobs inside it.
drawn_text <- function(grob, col = "black") {
  if (!is.null(grob$gp$col)) {
    col <- grob$gp$col
  }
  if (inherits(grob, "text")) {
    labels <- as.character(grob$label)
    return(data.frame(label = labels, col = rep_len(col, length(labels)),
                      stringsAsFactors = FALSE))
  }
  children <- if (inherits(grob, "gtable")) grob$grobs else if (inherits(grob, "gTree")) grob$children else list()
  rows <- lapply(children, drawn_text, col = col)
  do.call(rbind, c(list(data.frame(label = character(), col = character(),
                                   stringsAsFactors = FALSE)), rows))
}

# Whether text in each colour can be seen: not NA, and not fully transparent.
visible_colour <- function(col) {
  !is.na(col) & grDevices::col2rgb(ifelse(is.na(col), "transparent", col), alpha = TRUE)["alpha", ] > 0
}

# Line grobs drawn in a cell of a gtable, such as axis ticks or an axis line.
drawn_lines <- function(grob) {
  if (inherits(grob, c("polyline", "segments", "lines"))) {
    return(1L)
  }
  children <- if (inherits(grob, "gtable")) grob$grobs else if (inherits(grob, "gTree")) grob$children else list()
  sum(vapply(children, drawn_lines, integer(1)))
}

# Height, in inches, of one panel of `p` drawn at `size`, and the distance
# between neighbouring labels of its y axis as a share of the line height of
# their text (1.2 times its size, 0.8 of the base size). Below 1 the labels
# touch or lie on top of each other, which a check of the width of the text
# does not see (review 2 of the analysis figures, issue #198).
panel_room <- function(p, size) {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  geometry <- figure_geometry(g, size[1], size[2])
  height <- geometry$heights[min(g$layout$t[grepl("^panel", g$layout$name)])]
  y <- ggplot2::ggplot_build(p)$layout$panel_params[[1]]$y
  breaks <- sort(y$get_breaks()[!is.na(y$get_breaks())])
  c(height = height, labels = min(diff(breaks)) / diff(y$continuous_range) * height / (1.2 * 0.8 * 12 / 72))
}

# Width, in inches, of the legends of a plot, and the width they can have
# inside the margins of the figure. A legend below the panels is centered on the
# cells it is set in, by default those of the panels, so that it reaches one
# edge of the figure before it is as wide as the figure.
legend_room <- function(p, size) {
  local_figure_device(size[1], size[2])
  g <- ggplot2::ggplotGrob(p)
  geometry <- figure_geometry(g, size[1], size[2])
  boxes <- which(grepl("^guide-box", g$layout$name))
  widths <- vapply(boxes, function(i) {
    grid::convertWidth(grid::grobWidth(g$grobs[[i]]), "in", valueOnly = TRUE)
  }, numeric(1))
  margins <- geometry$widths[c(1L, length(geometry$widths))]
  room <- size[1] - sum(margins)
  below <- g$layout[g$layout$name == "guide-box-bottom", ]
  if (nrow(below) == 1L && max(widths) > 0) {
    center <- sum(geometry$widths[seq_len(below$l - 1L)]) + sum(geometry$widths[below$l:below$r]) / 2
    room <- 2 * min(center - margins[1], size[1] - margins[2] - center)
  }
  c(legend = max(widths), room = room)
}

# Whether two sets of boxes, given as data frames with left, right, bottom,
# and top, overlap anywhere.
boxes_overlap <- function(a, b) {
  outer(a$left, b$right, "<") & outer(a$right, b$left, ">") &
    outer(a$bottom, b$top, "<") & outer(a$top, b$bottom, ">")
}
