geom_layers <- function(p, geom) {
  Filter(function(l) class(l$geom)[1] == geom, p$layers)
}


test_that("analytic curves equal the validated power benchmark at every point", {
  skip_on_cran()

  p <- plot_power_solomon(n = c(10, 20, 40, 80), delta = 0.4, sens = 0.2, rho = 0.5)
  curves <- p$data

  for (i in seq_len(nrow(curves))) {
    row <- curves[i, ]
    a <- .solomon_power_analytic(n = row$n, delta = 0.4, rho = 0.5, sens = 0.2)
    expect_equal(row$power, a$power[a$estimand == as.character(row$estimand)])
  }
  expect_equal(levels(curves$estimand),
               c("ATE (avg over pretest)", "Pretest x Treatment",
                 "Treatment | pretested", "Treatment | unpretested"))
  expect_match(p$labels$caption, "Normal-theory power")
})


test_that("planned designs are marked where plan_solomon() places them", {

  p <- plot_power_solomon(n = seq(10, 300, by = 10), delta = 0.4, sens = 0.2, rho = 0.5,
                          estimand = c("ate", "unpretested"))
  crosses <- geom_layers(p, "GeomPoint")
  planned <- crosses[[length(crosses)]]$data

  plan <- plan_solomon(power = 0.80, delta = 0.4, sens = 0.2, rho = 0.5,
                       estimand = c("ate", "unpretested"))
  expect_equal(planned$n, pmin(plan$n1, plan$n2, plan$n3, plan$n4))
  expect_true(all(planned$power == 0.80))
  expect_length(geom_layers(p, "GeomHline"), 1L)

  none <- plot_power_solomon(n = c(10, 20), delta = 0.4, target = NULL)
  expect_length(geom_layers(none, "GeomHline"), 0L)
})


test_that("one parameter may vary and is shown by colour", {

  p <- plot_power_solomon(n = c(20, 40), delta = 0.4, rho = c(0, 0.5, 0.8),
                          estimand = "pretested", target = NULL)
  expect_setequal(unique(p$data$series), format(c(0, 0.5, 0.8)))
  expect_equal(p$labels$colour, "rho")

  pretested <- p$data[p$data$n == 40, ]
  expect_true(all(diff(pretested$power[order(pretested$rho)]) > 0))

  expect_error(plot_power_solomon(delta = c(0.2, 0.4), rho = c(0, 0.5)),
               "At most one of delta, sens, and rho")
})


test_that("sensitization as large as the ATE has less power at every size", {

  p <- plot_power_solomon(n = seq(10, 200, by = 10), delta = 0.2, sens = 0.4,
                          estimand = c("ate", "sensitization"), target = NULL)
  d <- p$data
  ate <- d$power[d$estimand == "ATE (avg over pretest)"]
  sens <- d$power[d$estimand == "Pretest x Treatment"]
  expect_true(all(sens < ate))
})


test_that("simulated curves carry Monte Carlo bands", {
  skip_on_cran()

  p <- plot_power_solomon(n = c(15, 30), delta = 0.6, estimand = "ate",
                          method = "simulation", sims = 60, seed = 30, target = NULL)
  expect_length(geom_layers(p, "GeomRibbon"), 1L)
  expect_true(all(is.finite(p$data$mcse)))
  expect_match(p$labels$caption, "60 replications per point")

  again <- plot_power_solomon(n = c(15, 30), delta = 0.6, estimand = "ate",
                              method = "simulation", sims = 60, seed = 30, target = NULL)
  expect_equal(again$data, p$data)
})


test_that("invalid inputs are refused", {

  expect_error(plot_power_solomon(n = 10), "at least two whole numbers")
  expect_error(plot_power_solomon(n = c(10, 20.5)), "whole numbers")
  expect_error(plot_power_solomon(n = c(10, 20), target = 1), "target")
  expect_error(plot_power_solomon(n = c(10, 20), allocation = c(1, 0, 1, 1)), "allocation")
})


# ---- Issue #198 --------------------------------------------------------------

strips_of <- function(p) {
  g <- ggplot2::ggplot_build(p)$layout
  unlist(p$facet$params$labeller(g$layout["estimand"])[[1]], use.names = FALSE)
}

caption_of <- function(p) gsub("\n", " ", p$labels$caption)

test_that("a panel whose true effect is 0 is labelled a Type I error rate (W1)", {

  p <- plot_power_solomon(n = c(10, 40), delta = 0.3)
  expect_identical(strips_of(p), c(
    "ATE (avg over pretest)", "Pretest x Treatment\nType I error rate (true effect 0)",
    "Treatment | pretested", "Treatment | unpretested"
  ))
  # It is the level of the test at every size.
  zero <- p$data[p$data$estimand == "Pretest x Treatment", ]
  expect_equal(zero$power, c(0.05, 0.05), tolerance = 1e-6)
  expect_identical(p$labels$y, "Power, or\nType I error rate")
  expect_match(caption_of(p), "No design is planned for a true effect of 0.", fixed = TRUE)

  # The average effect is 0 when sensitization cancels it, for that curve only.
  p <- plot_power_solomon(n = c(10, 40), delta = 0.3, sens = c(-0.6, 0.2), estimand = c("ate", "pretested"))
  expect_identical(strips_of(p), c("ATE (avg over pretest)\nType I error rate at sens = \u22120.6 (effect 0)",
                                   "Treatment | pretested"))
  p <- plot_power_solomon(n = c(10, 40), delta = 0.3, sens = 0.2)
  expect_identical(strips_of(p), levels(p$data$estimand))
  expect_identical(p$labels$y, "Power")
  expect_no_match(p$labels$caption, "true effect", fixed = TRUE)
})


test_that("an effect or a value that is 0 but for rounding is 0 (W1)", {
  skip_on_cran()

  # delta + sens is -5.6e-17 at sens = -0.3.
  sens <- seq(-0.4, 0.4, by = 0.1)
  expect_false(0.3 + sens[2] == 0)
  p <- plot_power_solomon(n = c(10, 40), delta = 0.3, sens = sens, estimand = "pretested")
  expect_identical(strips_of(p), "Treatment | pretested\nType I error rate at sens = \u22120.3 (effect 0)")
  expect_match(p$labels$y, "Type I error rate", fixed = TRUE)
  expect_match(caption_of(p), "in the smallest cell, or a true effect of 0.", fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), "at sens = \u22120.3, the true effect is 0", fixed = TRUE)
  # The middle of this sequence is 5.6e-17, and that of `rho` too.
  delta <- seq(-0.3, 0.3, by = 0.1)
  expect_false(delta[4] == 0)
  p <- plot_power_solomon(n = c(10, 40), delta = delta, estimand = "ate")
  expect_identical(sort(unique(p$data$delta))[4], 0)
  expect_match(p$labels$subtitle, "delta = \u22120.3 to 0.3; sens = 0; rho = 0.5; sigma = 1", fixed = TRUE)
  expect_no_match(c(p$labels$subtitle, p$labels$caption, ggplot2::get_alt_text(p), unique(p$data$series)), "[0-9]e")
  expect_identical(sort(unique(plot_power_solomon(n = c(10, 40), rho = delta, estimand = "pretested")$data$rho))[4], 0)
  # Two values that differ only by rounding are one curve.
  p <- plot_power_solomon(n = c(10, 40), delta = c(0.3, 0.1 + 0.2), estimand = "ate")
  expect_identical(unique(p$data$series), "all")
})


test_that("values that agree to seven digits are two curves, named apart (W3)", {

  # They stopped with ggplot2's "factor level [2] is duplicated" (review 2).
  p <- plot_power_solomon(n = c(10, 40), delta = c(0.3, 0.30000001), estimand = "ate")
  expect_no_error(ggplot2::ggplot_build(p))
  expect_identical(unique(p$data$series), c("0.30000000", "0.30000001"))
  expect_match(p$labels$subtitle, "delta = 0.3, 0.30000001; sens", fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), "at delta = 0.3, power .*; at delta = 0.30000001, power ")
  expect_identical(.power_value(c(1 / 3, 2)), c("0.333333", "2"))
  expect_identical(.power_value(0.3, c(0.3, 0.30000001)), "0.3")
})


# A stand-in for the simulations of power_solomon(), which take seconds each:
# the normal-theory power of a design with `more` participants more per cell,
# by default two fewer. It keeps the arguments it is called with in `calls`.
fake_power <- function(calls, more = -2L) {
  function(n, delta, rho, sens, sigma, sims, stouffer, alpha, seed) {
    calls$sims <- c(calls$sims, sims)
    calls$seed <- c(calls$seed, seed)
    a <- .solomon_power_analytic(n = n + more, delta = delta, rho = rho, sens = sens, sigma = sigma, alpha = alpha)
    data.frame(test = "GLM (HC3, t)", estimand = a$estimand, power = a$power,
               mcse = sqrt(a$power * (1 - a$power) / sims))
  }
}

test_that("the planned designs use the method of the curves (W3)", {

  crosses <- function(method, ...) {
    p <- plot_power_solomon(n = c(10, 40), delta = 0.6, estimand = c("ate", "pretested"), method = method, ...)
    utils::tail(geom_layers(p, "GeomPoint"), 1)[[1]]$data$n
  }
  analytic <- plan_solomon(delta = 0.6, estimand = c("ate", "pretested"))$n1
  expect_identical(crosses("analytic"), analytic)
  # A simulation that finds less power gives larger designs, and the crosses
  # are those: two more per cell with the stand-in. Every simulation has the
  # `sims` and the `seed` of the call.
  calls <- new.env()
  local_mocked_bindings(power_solomon = fake_power(calls))
  expect_identical(crosses("simulation", sims = 150, seed = 1980019), analytic + 2L)
  expect_gt(length(calls$sims), 2L)
  expect_true(all(calls$sims == 150) && all(calls$seed == 1980019))
  # Without a target, only the curves are simulated.
  calls <- new.env()
  local_mocked_bindings(power_solomon = fake_power(calls))
  plot_power_solomon(n = c(10, 40), delta = 0.6, method = "simulation", sims = 150, target = NULL)
  expect_length(calls$sims, 2L)
})


test_that("the subtitle gives sigma and the effects in standard deviations (W3)", {

  subtitle <- function(...) {
    gsub("\n", "; ", plot_power_solomon(n = c(10, 20), ..., estimand = "ate", target = NULL)$labels$subtitle)
  }
  expect_identical(subtitle(delta = 5, sens = -2, rho = 0.6, sigma = 10),
                   "delta = 5 (0.5 SD); sens = \u22122 (\u22120.2 SD); rho = 0.6; sigma = 10")
  expect_identical(subtitle(delta = c(6, 3), sigma = 12),
                   "delta = 3, 6 (0.25, 0.5 SD); sens = 0; rho = 0.5; sigma = 12")
  # Of three or more values the ends; the key has them all.
  expect_identical(subtitle(delta = 5, sens = c(4, -2, 1), sigma = 10),
                   "delta = 5 (0.5 SD); sens = \u22122 to 4 (\u22120.2 to 0.4 SD); rho = 0.5; sigma = 10")
  expect_identical(subtitle(delta = 0.3, rho = c(0, 0.5, 0.8)), "delta = 0.3; sens = 0; rho = 0 to 0.8; sigma = 1")
  # With sigma = 1 the effects are in standard deviations already.
  expect_identical(subtitle(delta = 0.3, sens = 0.2), "delta = 0.3; sens = 0.2; rho = 0.5; sigma = 1")
})


test_that("the caption says which targets are not reached (W3)", {
  skip_on_cran()

  p <- plot_power_solomon(n = c(10, 20), delta = 0.1, target = 0.9)
  expect_match(caption_of(p), paste(
    "Target of .90 not reached with up to 20 in the smallest cell: ATE (avg over pretest);",
    "Treatment | pretested; Treatment | unpretested."), fixed = TRUE)
  expect_no_match(p$labels$caption, "Crosses", fixed = TRUE)
  expect_length(geom_layers(p, "GeomPoint"), 1L)

  # With several curves in a panel the caption says what a curve without a
  # cross means; the crosses drawn are the designs plan_solomon() finds.
  p <- plot_power_solomon(n = c(10, 60), delta = 0.6, rho = c(0, 0.9), estimand = c("ate", "pretested"))
  plan <- lapply(c(0, 0.9), function(rho) {
    plan_solomon(delta = 0.6, rho = rho, estimand = c("ate", "pretested"), max_n = 60)
  })
  expect_true(all(!is.na(plan[[1]]$n1)))
  expect_no_match(p$labels$caption, "not reached|No cross")
  crossed <- "Crosses: smallest designs reaching the target of .80, from plan_solomon()."
  p <- plot_power_solomon(n = c(10, 40), delta = 0.6, rho = c(0, 0.9), estimand = c("ate", "pretested"))
  expect_match(caption_of(p), paste(crossed, "No cross: target not reached with up to 40 in the smallest cell."),
               fixed = TRUE)
  expect_length(utils::tail(geom_layers(p, "GeomPoint"), 1)[[1]]$data$n, 3L)
  expect_match(ggplot2::get_alt_text(p), paste0("Treatment [|] pretested: at rho = 0, power goes from [.0-9]+ at 10 ",
                                                "to [.0-9]+ at 40, without reaching .80;"))
  # Without the target, a true effect of 0, or both.
  p <- plot_power_solomon(n = c(10, 40), delta = c(0, 0.7), estimand = "ate")
  expect_match(caption_of(p), paste(crossed, "No cross: a true effect of 0."), fixed = TRUE)
  p <- plot_power_solomon(n = c(10, 40), delta = c(0, 0.1, 0.7), estimand = "ate")
  expect_match(caption_of(p), paste(
    crossed, "No cross: target not reached with up to 40 in the smallest cell, or a true effect of 0."), fixed = TRUE)
  # No curve has a cross.
  p <- plot_power_solomon(n = c(10, 40), delta = c(0, 0.1, 0.2), estimand = "ate")
  expect_match(caption_of(p), paste("Target of .80 not reached with up to 40 in the smallest cell by any curve.",
                                    "No design is planned for a true effect of 0."), fixed = TRUE)
  expect_no_match(p$labels$caption, "cross:|Crosses")
  p <- plot_power_solomon(n = c(10, 40), rho = c(0, 0.5), estimand = "sensitization")
  expect_match(caption_of(p), "other. No design is planned for a true effect of 0.", fixed = TRUE)
  expect_no_match(p$labels$caption, "Target|cross")
})


test_that("a simulated curve above the target is not said to miss it (W3)", {
  skip_on_cran()

  # Normal theory needs 20 per cell for the average effect. The stand-in finds
  # more power than normal theory: .85 at 19, where no design is planned.
  expect_identical(plan_solomon(delta = 0.6, estimand = "ate")$n1, 20L)
  local_mocked_bindings(power_solomon = fake_power(new.env(), more = 3L))
  p <- plot_power_solomon(n = c(12, 19), delta = 0.6, estimand = c("ate", "unpretested"), method = "simulation",
                          sims = 100, seed = 1980161)
  d <- p$data[p$data$n == 19, ]
  expect_identical(d$power >= 0.80, c(TRUE, FALSE))
  expect_length(geom_layers(p, "GeomPoint"), 1L)
  expect_match(caption_of(p), paste(
    "No design planned with up to 19 in the smallest cell, although the simulated power reaches .80 at a size",
    "plotted: ATE (avg over pretest). plan_solomon() starts its search at the normal-theory design and considers",
    "none smaller."), fixed = TRUE)
  expect_match(caption_of(p), "Target of .80 not reached with up to 19 in the smallest cell: Treatment | unpretested.",
               fixed = TRUE)
  alt <- ggplot2::get_alt_text(p)
  expect_match(alt, sprintf("ATE (avg over pretest): power goes from %s at 12 to %s at 19, reaching .80 at 19, but no",
                            .power_rate(p$data$power[1]), .power_rate(d$power[1])), fixed = TRUE)
  expect_match(alt, "Treatment | unpretested: power goes from [.0-9]+ at 12 to [.0-9]+ at 19, without reaching .80")
  expect_figure_text_fits(p, c(7, 4.5))
  # A cross on such a curve is not called the smallest design: at 19 the curve
  # is above the target already.
  p <- plot_power_solomon(n = c(19, 40), delta = 0.6, estimand = "ate", method = "simulation", sims = 100,
                          seed = 1980161)
  expect_identical(geom_layers(p, "GeomPoint")[[2]]$data$n, 20L)
  expect_no_match(p$labels$caption, "smallest designs", fixed = TRUE)
  expect_match(caption_of(p), paste("Crosses: designs from plan_solomon() whose simulated power reaches the target of",
                                    ".80; its search starts at the normal-theory design."), fixed = TRUE)
  expect_match(ggplot2::get_alt_text(p), "and the design planned for .80 has 20.", fixed = TRUE)
  # Several curves: with a cross on one of them, and with none.
  several <- function(...) {
    plot_power_solomon(..., estimand = "ate", method = "simulation", sims = 100, seed = 1980161)
  }
  p <- several(n = c(12, 19), delta = c(0, 0.6, 0.9))
  expect_match(caption_of(p), paste(
    "Crosses: designs from plan_solomon() whose simulated power reaches the target of .80. No cross: no such design",
    "with up to 19 in the smallest cell, or a true effect of 0. Such a curve can reach .80 at sizes below the",
    "normal-theory design, where the search starts."), fixed = TRUE)
  p <- several(n = c(12, 19), delta = c(0.1, 0.6))
  expect_match(caption_of(p), paste(
    "No design planned with up to 19 in the smallest cell, although a simulated curve reaches .80 at a size plotted.",
    "plan_solomon() starts its search at the normal-theory design and considers none smaller."), fixed = TRUE)
  expect_no_match(p$labels$caption, "cross|Crosses|not reached")
  # No curve reaches the target: nothing is said of the search.
  p <- several(n = c(12, 19), delta = c(0.1, 0.9))
  expect_match(p$labels$caption, "No cross: no such design with up to 19 in the smallest cell.$")
})


test_that("the target is printed as given, and a rate on its other side is not rounded onto it (W3)", {
  skip_on_cran()

  expect_identical(.power_target(0.8), ".80")
  for (target in c(0.825, 0.975, 0.995, 0.999)) {
    p <- plot_power_solomon(n = c(10, 400), delta = 0.5, estimand = c("ate", "unpretested"), target = target)
    text <- sub("^0", "", format(target))
    expect_match(caption_of(p), sprintf("reaching the target of %s, from", text), fixed = TRUE)
    expect_match(ggplot2::get_alt_text(p), sprintf("and reaches %s at ", text), fixed = TRUE)
    p <- plot_power_solomon(n = c(10, 20), delta = 0.5, estimand = "unpretested", target = target)
    expect_match(caption_of(p), sprintf("Target of %s not reached", text), fixed = TRUE)
    expect_match(ggplot2::get_alt_text(p), sprintf("without reaching %s.", text), fixed = TRUE)
  }
  # The power at 44 is .7973.
  p <- plot_power_solomon(n = c(10, 44), delta = 0.602, estimand = "unpretested")
  expect_equal(max(p$data$power), 0.7973, tolerance = 1e-4)
  expect_match(ggplot2::get_alt_text(p), "to .797 at 44, without reaching .80.", fixed = TRUE)
  expect_identical(.power_rate(c(0.7973, 0.80, 0.8025, 0.996), 0.80), c(".797", ".80", ".80", "> .99"))
})


test_that("the curves are drawn on a fine grid, with points at the sizes asked for (W3)", {
  skip_on_cran()

  p <- plot_power_solomon(n = c(10, 60, 400), delta = 0.4, sens = 0.2)
  expect_identical(sort(unique(p$data$n)), c(10L, 60L, 400L))
  line <- geom_layers(p, "GeomLine")[[1]]$data
  sizes <- sort(unique(line$n))
  expect_true(all(c(10, 60, 400) %in% sizes) && length(sizes) >= 200)
  one <- line[line$estimand == "Pretest x Treatment", ]
  for (i in c(2, 50, 150)) {
    a <- .solomon_power_analytic(n = one$n[i], delta = 0.4, rho = 0.5, sens = 0.2)
    expect_equal(one$power[i], a$power[a$estimand == "Pretest x Treatment"])
  }
  # Every whole number in a short range.
  p <- plot_power_solomon(n = c(10, 60), delta = 0.4)
  expect_setequal(geom_layers(p, "GeomLine")[[1]]$data$n, 10:60)
  # A cross lies on its curve: the power there reaches the target, and at one
  # participant fewer it does not.
  cross <- utils::tail(geom_layers(plot_power_solomon(n = c(10, 60), delta = 0.6, estimand = "ate"), "GeomPoint"), 1)[[1]]$data
  power_at <- function(k) .solomon_power_analytic(n = k, delta = 0.6, rho = 0.5, sens = 0)$power[1]
  expect_true(power_at(cross$n) >= 0.80 && power_at(cross$n - 1) < 0.80)
  # So does one to the left of every size asked for.
  p <- plot_power_solomon(n = c(40, 100), delta = 0.6, estimand = "ate")
  expect_identical(geom_layers(p, "GeomPoint")[[2]]$data$n, cross$n)
  line <- geom_layers(p, "GeomLine")[[1]]$data
  expect_setequal(line$n, cross$n:100)
  expect_identical(unique(p$data$n), c(40L, 100L))
})


test_that("no curve is broken where the power is close to 1 (W3)", {
  skip_on_cran()

  # The two tails can add up to a hair more than 1, which the axis from 0 to 1
  # leaves out.
  sizes <- unique(round(seq(200, 5000, length.out = 200)))
  power <- unlist(lapply(sizes, function(k) .solomon_power_analytic(n = k, delta = 0.5, rho = 0.5, sens = 0.25)$power))
  expect_true(all(power <= 1) && any(power > 1 - 1e-12))
  p <- plot_power_solomon(n = c(500, 2000), delta = 0.5, sens = 0.25)
  local_figure_device(7, 4.5)
  expect_no_warning(ggplot2::ggplotGrob(p))
  built <- ggplot2::ggplot_build(p)$data
  for (geom in c("GeomLine", "GeomPoint")) {
    i <- which(vapply(p$layers, function(l) class(l$geom)[1], character(1)) == geom)[1]
    expect_false(anyNA(built[[i]]$y))
  }
})


test_that("inputs that would draw nothing or a base R error are refused by name (W3)", {

  expect_error(plot_power_solomon(n = c(10, 10)), "not all the same")
  expect_error(plot_power_solomon(plan_solomon(delta = 0.4)), "`n` must be a vector of cell sizes")
  expect_error(plot_power_solomon(n = c(10, 20), rho = 1), "strictly between -1 and 1")
  expect_error(plot_power_solomon(n = c(10, 20), rho = c(0, -1), target = NULL), "strictly between -1 and 1")
  expect_error(plot_power_solomon(n = c(10, 20), target = c(0.8, 0.9)), "target must be a single number")
  expect_error(plot_power_solomon(n = c(10, 20), alpha = c(0.05, 0.01)), "alpha must be a single number")
  expect_error(plot_power_solomon(n = c(10, 20), sigma = 0), "sigma must be a single positive number")
  expect_error(plot_power_solomon(n = c(10, 20), delta = "large"), "delta must be one or more finite numbers")
  expect_error(plot_power_solomon(n = c(10, 20), delta = NA_real_), "delta must be one or more finite numbers")
  expect_error(plot_power_solomon(n = c(10, 20), method = "simulation", sims = 0), "sims must be a single positive")
  # Replications play no part in the analytic curves.
  expect_no_error(plot_power_solomon(n = c(10, 20), sims = 0))
  # A repeated value is one curve, not two.
  expect_identical(unique(plot_power_solomon(n = c(10, 20), delta = c(0.3, 0.3))$data$series), "all")
})


test_that("the curves of a varying parameter differ in line type and shape, not only in colour (U2)", {
  skip_on_cran()

  p <- plot_power_solomon(n = c(10, 40), delta = c(-0.4, 0.2, 10), estimand = "ate")
  built <- ggplot2::ggplot_build(p)$data
  drawn <- function(geom) built[[which(vapply(p$layers, function(l) class(l$geom)[1], character(1)) == geom)[1]]]
  expect_length(unique(drawn("GeomLine")$linetype), 3L)
  expect_length(unique(drawn("GeomPoint")$shape), 3L)
  # In the colors of the other figures.
  expect_setequal(drawn("GeomLine")$colour, unname(.solomon_palette(c("a", "b", "c"))))
  simulated <- plot_power_solomon(n = c(10, 20), delta = c(0.2, 0.8), estimand = "ate",
                                  method = "simulation", sims = 10, seed = 1980610)
  band <- ggplot2::layer_data(simulated, which(vapply(simulated$layers, function(l) class(l$geom)[1], "") == "GeomRibbon"))
  expect_setequal(band$fill, unname(.solomon_palette(c("a", "b"))))
  # In the order of the values, with a true minus sign.
  local_figure_device(7, 5)
  keys <- drawn_text(ggplot2::ggplotGrob(p))$label
  expect_identical(intersect(keys, c("\u22120.4", "0.2", "10.0")), c("\u22120.4", "0.2", "10.0"))
  expect_identical(p$labels$shape, "delta")
})


test_that("the caption says when curves hide one another", {
  skip_on_cran()

  same <- "Curves with the same power lie on top of each other."
  # The unpretested effect depends on neither sens nor rho.
  for (target in list(0.80, NULL)) {
    p <- plot_power_solomon(n = c(10, 40), delta = 0.4, rho = c(0, 0.8), target = target)
    d <- p$data[p$data$estimand == "Treatment | unpretested", ]
    expect_equal(d$power[d$rho == 0], d$power[d$rho == 0.8])
    expect_match(p$labels$caption, same, fixed = TRUE)
  }
  p <- plot_power_solomon(n = c(10, 40), delta = 0.4, rho = c(0, 0.8), estimand = c("ate", "pretested"))
  expect_no_match(p$labels$caption, same, fixed = TRUE)
  expect_no_match(plot_power_solomon(n = c(10, 40), delta = 0.4)$labels$caption, same, fixed = TRUE)
})


test_that("the text of the power figure fits, and its alt text gives the numbers (U3, U6)", {
  skip_on_cran()

  local_mocked_bindings(power_solomon = fake_power(new.env()))
  figures <- list(
    plot_power_solomon(),
    plot_power_solomon(n = c(10, 20), delta = 0.1, target = 0.9, allocation = c(1, 1, 2.5, 2.5)),
    plot_power_solomon(n = seq(10, 40, 10), delta = c(0.2, 0.35, 0.5, 0.8)),
    plot_power_solomon(n = c(10, 30), delta = 0.3, sens = c(-0.6, 0, 0.6), sigma = 12.5),
    plot_power_solomon(n = c(10, 20), delta = 0.6, method = "simulation", sims = 20, seed = 1980018),
    # Many values, and a panel low enough for the title of the y axis to reach
    # the subtitle.
    plot_power_solomon(n = c(10, 40), delta = 0.3, sens = seq(-0.4, 0.4, by = 0.1), estimand = "pretested"),
    plot_power_solomon(n = c(10, 40), delta = 0.3, sens = seq(0.01, 0.15, by = 0.01), estimand = "sensitization")
  )
  for (p in figures) {
    expect_figure_text_fits(p, c(7, 4.5))
    # The title of each panel fits its panel.
    local({
      local_figure_device(7, 4.5)
      panels <- if (nlevels(p$data$estimand) > 1L) 2 else 1
      wide <- text_extent(strips_of(p), 0.8 * 12)[1, ] * font_allowance
      g <- ggplot2::ggplotGrob(p)
      geometry <- figure_geometry(g, 7, 4.5)
      expect_lt(max(wide), geometry$panel_width / panels)
      # The title of the y axis, centred on the panels, ends below the
      # subtitle.
      tall <- max(text_extent(strsplit(p$labels$y, "\n")[[1]], 12)[1, ]) * font_allowance
      above <- (g$layout$t[g$layout$name == "subtitle"] + 1L):(min(g$layout$t[grepl("^panel", g$layout$name)]) - 1L)
      expect_lt((tall - geometry$panel_height) / 2, sum(geometry$heights[above]))
    })
    alt <- ggplot2::get_alt_text(p)
    d <- p$data[p$data$n %in% range(p$data$n), ]
    target <- unique(c(geom_layers(p, "GeomHline")[[1]]$data$yintercept))
    for (x in unique(d$power)) expect_match(alt, .power_rate(x, target), fixed = TRUE)
    points <- geom_layers(p, "GeomPoint")
    if (length(points) > 1L) {
      for (k in points[[2]]$data$n) expect_match(alt, sprintf("reaches .80 at %d", k), fixed = TRUE)
    }
    for (label in levels(p$data$estimand)) expect_match(alt, paste0(label, ": "), fixed = TRUE)
  }
  expect_figure_text_fits(figures[[3]], pkgdown_size)
  expect_match(ggplot2::get_alt_text(figures[[1]]),
               "Pretest x Treatment: the true effect is 0 and the Type I error rate is .05", fixed = TRUE)
  expect_match(ggplot2::get_alt_text(figures[[2]]), "without reaching .90", fixed = TRUE)
})


test_that("the panels keep their height, however many values a parameter has (U3)", {
  skip_on_cran()

  # With the default four estimands, text that grew with the values left .36
  # inches for a panel with three values of `sens`, .12 with five, and none
  # with nine (review 2).
  local_mocked_bindings(power_solomon = fake_power(new.env(), more = 3L))
  short <- c(10, 40)
  low <- list(
    one = plot_power_solomon(n = short),
    three = plot_power_solomon(n = short, sens = c(-0.2, 0, 0.2)),
    nine = plot_power_solomon(n = short, delta = 0.6, sens = seq(-0.8, 0.8, by = 0.2)),
    ten = plot_power_solomon(n = short, delta = 0.6, rho = seq(0, 0.9, by = 0.1)),
    zero = plot_power_solomon(n = short, delta = seq(-0.9, 0.9, by = 0.3))
  )
  # Drawn at least 5 inches high, as the help page says.
  high <- list(
    units = plot_power_solomon(n = short, delta = 3.75, sens = seq(-10, 10, by = 2.5), rho = 0.65, sigma = 12.5),
    # Eleven values around 0: a second row in the key and a second line in
    # the title of the panel whose true effect is 0 for one of them.
    around_zero = plot_power_solomon(n = short, sens = seq(-0.5, 0.5, by = 0.1)),
    simulated = plot_power_solomon(n = c(12, 19), delta = 0.6, method = "simulation", sims = 500, seed = 1980193),
    several = plot_power_solomon(n = c(12, 19), delta = c(-0.6, 0, 0.6, 0.9), allocation = c(1, 1, 1.5, 1.5),
                                 method = "simulation", sims = 500, seed = 1980193)
  )
  readable <- function(p, size) {
    room <- panel_room(p, size)
    expect_gte(room[["height"]], 0.7)
    expect_gte(room[["labels"]], 1)
  }
  for (p in low) readable(p, c(7, 4.5))
  for (p in high) readable(p, c(7, 5))
  for (p in list(low$nine, high$units, high$simulated, high$several)) expect_figure_text_fits(p, c(7, 4.5))
  # The number of lines does not depend on the number of values.
  lines <- function(p) lengths(strsplit(c(p$labels$subtitle, p$labels$caption), "\n"))
  for (name in c("nine", "zero")) expect_identical(lines(low[[name]]), lines(low$three))
  # The key gives every value, in no more rows than it needs, and fits the
  # figure in DejaVu Sans too, whose digits and minus sign are wider than the
  # allowance for prose.
  many <- list(
    fifteen = plot_power_solomon(n = short, sens = seq(0.01, 0.15, by = 0.01), estimand = "sensitization"),
    wide = plot_power_solomon(n = short, delta = c(-123.45, seq(0, 500, by = 100)), sigma = 100, estimand = "ate")
  )
  rows <- c(three = 1, nine = 1, ten = 1, units = 2, fifteen = 2, wide = 2)
  for (name in names(rows)) {
    p <- c(low, high, many)[[name]]
    keys <- p$scales$get_scales("colour")$labels
    expect_length(keys, length(unique(p$data$series)))
    expect_equal(.power_key_rows(keys, p$labels$colour), rows[[name]])
    room <- legend_room(p, c(7, 4.5))
    local({
      local_figure_device(7, 4.5)
      dejavu <- function(x) {
        minus <- startsWith(x, "\u2212")
        (0.838 * minus + 0.318 * grepl(".", x, fixed = TRUE) + 0.636 * nchar(gsub("[^0-9]", "", x))) * 9.6 / 72
      }
      wider <- max(dejavu(keys)) - max(text_extent(keys, 9.6)[1, ])
      title <- text_extent(p$labels$colour, 12)[1, ] * (font_allowance - 1)
      expect_gt(wider, 0)
      expect_lte(room[["legend"]] + wider * ceiling(length(keys) / rows[[name]]) + title, room[["room"]])
    })
  }
})
