# Figures that showed something false: W1-W8 of the figures record (#198).
# Each test fails on the code before the fix.

# ---- W1, W2: plot_solomon() labels -------------------------------------------

# The tick labels and the drawn means of plot_solomon(), captured from its
# calls to graphics::axis() and graphics::points().
solomon_ticks <- function(...) {
  drawn <- new.env()
  local_mocked_bindings(
    axis = function(side, at, labels, ...) {
      drawn$at <- at
      drawn$labels <- labels
    },
    points = function(x, y, ...) {
      drawn$x <- x
      drawn$y <- y
    },
    .package = "graphics"
  )
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  table <- suppressWarnings(plot_solomon(...))
  list(at = drawn$at, labels = drawn$labels,
       mean = drawn$y[match(drawn$at, drawn$x)], table = table)
}

test_that("each plot_solomon() tick label stands under its own cell's mean (W1)", {
  d <- solomon_example
  got <- solomon_ticks(d$y_post, d$treat, d$pretested)
  expect_setequal(got$labels, c("Pre:C", "Pre:T", "Un:C", "Un:T"))
  for (i in seq_along(got$labels)) {
    pre <- if (startsWith(got$labels[i], "Pre")) 1 else 0
    trt <- if (endsWith(got$labels[i], "T")) 1 else 0
    expect_equal(got$mean[i], mean(d$y_post[d$pretested == pre & d$treat == trt]),
                 label = got$labels[i])
  }
  # The pretested groups on the left, as in plot_solomon_means().
  expect_identical(got$labels[order(got$at)], c("Pre:C", "Pre:T", "Un:C", "Un:T"))
  # On solomon_example the unpretested control mean is 51.1: it is no longer
  # labelled "Pre:C".
  expect_false(isTRUE(all.equal(got$mean[got$labels == "Pre:C"], 51.1)))
})

test_that("plot_solomon() places a logical treat by its codes (W2)", {
  d <- solomon_example
  coded <- solomon_ticks(d$y_post, d$treat, d$pretested)
  logical <- solomon_ticks(d$y_post, d$treat == 1, d$pretested == 1)
  expect_identical(logical$labels, coded$labels)
  expect_identical(logical$mean, coded$mean)
})

test_that("plot_solomon() refuses a treat that is not coded 0/1 (W2)", {
  d <- solomon_example
  grDevices::pdf(NULL)
  on.exit(grDevices::dev.off(), add = TRUE)
  # A character treat whose treatment sorts first was drawn under "C".
  arm <- ifelse(d$treat == 1, "Active", "Waitlist")
  expect_error(suppressWarnings(plot_solomon(d$y_post, arm, d$pretested)),
               "`treat` must be a numeric 0/1")
  # A treat coded 1/2 was drawn as if 1 were the control.
  expect_error(suppressWarnings(plot_solomon(d$y_post, d$treat + 1, d$pretested)),
               "`treat` must be coded 0/1")
  expect_error(suppressWarnings(plot_solomon(d$y_post, d$treat, d$pretested + 1)),
               "`pretested` must be coded 0/1")
})
