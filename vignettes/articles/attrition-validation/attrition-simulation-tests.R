# Unit tests of the issue #143 simulation script (attrition-simulation.R)
# against the posted protocol: its constants, seeds, gate, and costs; its
# scenario table, against the protocol's table built again row by row; its
# data generation against the protocol's own code on the same stream; the
# true values, targets, and posted numbers; the 115 checks of the preflight
# and whether a wrong target fails one; the arguments of every package call
# of the methods; the study's own decomposition, I, and both intervals
# against other formulas; the statuses of failed fits; where each agreement
# check is made, what it compares, and whether a wrong value of the package
# shows; and the registration (tools/sim/studies.csv, the workflows, and the
# pins). Run from the package root:
#
#   Rscript vignettes/articles/attrition-validation/attrition-simulation-tests.R
#
# The package is not loaded: its functions are replaced by stand-ins, either
# ones that return their arguments, or a small least-squares fit written
# here with base R (mini_fit()), so no method of the package is fitted. The
# data are fixed numbers, save in two places: the test of the generator
# draws one data set per scenario from seed 20261222 (L'Ecuyer-CMRG), and
# the test of the preflight 2,000 participants per group for each family
# from the preflight's own seeds (1433001 to 1433015), whose verdicts it
# does not use. Both lie outside the study's streams; nothing is estimated
# from a scenario, and no measure is computed.
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it, and it writes no file. It stops with
# status 1 if any test fails.

# The study script's definitions, without its final sim_main() call.
at_file <- function(name) file.path("vignettes", "articles", "attrition-validation", name)
local({
  for (e in parse(at_file("attrition-simulation.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("sim_main"))) next
    eval(e, globalenv())
  }
})
test_failures <- character()
n_tests <- 0L
expect <- function(name, ok) {
  n_tests <<- n_tests + 1L
  ok <- tryCatch(isTRUE(ok), error = function(e) { message(name, ": ", conditionMessage(e)); FALSE })
  if (!ok) test_failures <<- c(test_failures, name)
  invisible(ok)
}
near <- function(a, b, tol = 1e-12) length(a) == length(b) && isTRUE(all(abs(a - b) <= tol))
fails_with <- function(expr, pattern) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  inherits(e, "error") && grepl(pattern, conditionMessage(e), fixed = TRUE)
}

# ---- Constants, seeds, the gate, and the costs -------------------------------------------------

expect("the study's key, issue, and protocol flag",
       identical(study$key, "attrition") && identical(study$issue, 143L) && isTRUE(study$protocol))
expect("seeds: study 1430143, gate 1431000, code testing 1432000 (\"Seeds\")",
       identical(study$seeds, c(study = 1430143L, gate = 1431000L, test = 1432000L)))
expect("tasks of 250 replications; R from 2,000 to 5,000",
       identical(study$task_size, 250L) && identical(study$reps_allowed, c(2000L, 3000L, 4000L, 5000L)))
expect("the gate as posted, grouped by scenario (the harness's default), without a fallback",
       identical(study$gate, list(reps = 100L, task_size = 25L, ladder = c(5000L, 4000L, 3000L, 2000L), divisor = 1024,
                                  cap_hours = 4, allowance = 1.3, warmup_minutes = 5)))
expect("the relative costs 1, 1.25, 20, and 3 per replication",
       identical(vapply(c(1L, 31L, 39L, 43L), function(i) study$cost(scenarios[i, ], 250L), 0), 250 * c(1, 1.25, 20, 3)))
expect("the agreement checks' cost: 20 refits of both methods in parts A to C, none in part D",
       identical(vapply(c(1L, 31L, 39L, 43L), function(i) study$agreement_cost(scenarios[i, ]), 0), c(20.5, 25, 400, 0)))
expect("the rate of loss at random is E[logistic(-1 - 1.5 Z)] to six decimals",
       near(q0, integrate(function(z) dnorm(z) / (1 + exp(1 + 1.5 * z)), -Inf, Inf, rel.tol = 1e-12)$value, 5e-7))
expect("part C's slope factor .8 and phi .5; part D's threshold; the 1.959964 of both intervals",
       identical(rho2_factor, 0.8) && identical(phi, 0.5) && near(binary_threshold, 0.5244005, 1e-7) && near(z_95, 1.959964, 5e-7))
expect("check 3 on the first 20 replications, check 4 on the first",
       identical(check3_reps, 20L) && identical(check4_rep, 1L))

# ---- The scenario table (protocol, "Scenarios") --------------------------------------------------

posted <- local({
  rows <- list()
  add <- function(part, mech, n, rho, effects, k) {
    rows[[length(rows) + 1L]] <<- data.frame(part = part, mech = mech, n = n, rho = rho, effects = effects, k = k,
                                             stringsAsFactors = FALSE)
  }
  four <- function(part, mech, k = 1L) for (n in c(50L, 200L)) for (rho in c(.5, .8)) add(part, mech, n, rho, "E0", k)
  for (m in c("M0", "M1", "M2", "M3", "M4", "M5")) four("A", m)
  add("A", "M6", 50L, .5, "E0", 1L)
  add("A", "M6", 200L, .5, "E0", 1L)
  four("A", "M7")
  four("B", "T2a", 2L)
  four("B", "T2b", 2L)
  four("C", "M2")
  for (n in c(50L, 200L)) for (rho in c(.5, .8)) for (e in c("E0", "E1")) add("D", "M2", n, rho, e, 1L)
  do.call(rbind, rows)
})
expect("the scenario table equals the protocol's, built again row by row",
       identical(scenarios$scenario, 1:50) &&
         all(vapply(names(posted), function(v) identical(scenarios[[v]], posted[[v]]), TRUE)))
at_scenarios <- function(m, part = "A") scenarios$scenario[scenarios$mech == m & scenarios$part == part]
expect("the scenario numbers that the protocol gives for each mechanism",
       identical(lapply(c("M0", "M1", "M2", "M3", "M4", "M5", "M6", "M7"), at_scenarios),
                 list(1:4, 5:8, 9:12, 13:16, 17:20, 21:24, 25:26, 27:30)) &&
         identical(at_scenarios("T2a", "B"), 31:34) && identical(at_scenarios("T2b", "B"), 35:38) &&
         identical(at_scenarios("M2", "C"), 39:42) && identical(at_scenarios("M2", "D"), 43:50))
expect("the smoke scenarios cover every part, and M3, M5, M6, and M7",
       identical(sort(unique(scenarios$part[smoke_scenarios])), c("A", "B", "C", "D")) &&
         all(c("M3", "M5", "M6", "M7") %in% scenarios$mech[smoke_scenarios]) && !anyDuplicated(smoke_scenarios))

# ---- Data generation against the protocol's code -----------------------------------------------------

# The protocol's code ("Data-generating mechanisms"), as posted.
gen <- local({
  lg <- function(x) 1 / (1 + exp(-x))
  q0 <- 0.329261
  function(n, rho, mech, k = 1, eff = c(delta = 0, sens = 0, pre = 0)) {
    conds <- if (k == 1) c("T", "C") else c("T1", "T2", "C")
    d <- expand.grid(id = seq_len(n), cond = conds, pretested = c(1L, 0L),
                     stringsAsFactors = FALSE)
    N <- nrow(d); tr <- d$cond != "C"; P <- d$pretested
    A <- rnorm(N); u <- rnorm(N); e <- rnorm(N); l <- runif(N)
    if (mech == "M6") {
      x  <- sqrt(0.5) * A + sqrt(0.5) * u
      y0 <- (rho / sqrt(0.5)) * A + sqrt(1 - 2 * rho^2) * e
    } else {
      x  <- A
      y0 <- rho * A + sqrt(1 - rho^2) * e
    }
    mu <- eff[["delta"]] * tr + eff[["sens"]] * tr * P + eff[["pre"]] * P
    p_loss <- switch(mech,
      M0 = rep(q0, N),
      M1 = lg(-1 - 1.5 * A),
      M2 = ifelse(tr, q0, lg(-1 - 1.5 * A)),
      M3 = ifelse(tr, lg(-1 + 1.5 * A), lg(-1 - 1.5 * A)),
      M4 = ifelse(tr, 0.45, lg(-1 - 1.5 * A)),
      M5 = ifelse(!tr & P == 1L, lg(-1 - 1.5 * A), q0),
      M6 = ifelse(tr, q0, lg(-1 - 1.5 * A)),
      M7 = ifelse(tr, q0, lg(-1 - 1.5 * (mu + y0))),
      T2a = ifelse(tr, q0, lg(-1 - 1.5 * A)),
      T2b = ifelse(d$cond == "T2", q0, lg(-1 - 1.5 * A)))
    lost <- l < p_loss
    d$treat <- if (k == 1) as.integer(tr) else d$cond
    d$y_pre <- ifelse(P == 1L, x, NA)
    d$y_post <- ifelse(lost, NA, mu + y0)
    # Not in the protocol's code, but in its text: what parts C and D need.
    d$A <- A; d$e <- e; d$y0 <- y0; d$mu <- mu; d$lost <- lost
    d
  }
})
same_data <- vapply(seq_len(nrow(scenarios)), function(i) {
  s <- scenarios[i, ]
  RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
  set.seed(20261222 + i)
  ours <- scenario_data(s)
  end <- .Random.seed
  set.seed(20261222 + i)
  eff <- if (s$effects == "E1") c(delta = 0.3, sens = 0.3, pre = 0) else c(delta = 0, sens = 0, pre = 0)
  theirs <- gen(s$n, s$rho, s$mech, k = s$k, eff = eff)
  ok <- all(vapply(c("cond", "pretested", "treat", "y_pre", "y_post"), function(v) identical(ours[[v]], theirs[[v]]), TRUE))
  if (s$part == "C") {
    # "Part C: two posttest occasions": e2 (normal) and l2 (uniform) follow.
    e2 <- rnorm(nrow(theirs))
    l2 <- runif(nrow(theirs))
    r2 <- 0.8 * s$rho
    y2 <- theirs$mu + r2 * theirs$A + sqrt(1 - r2^2) * (0.5 * theirs$e + sqrt(1 - 0.5^2) * e2)
    y1 <- theirs$mu + theirs$y0
    gone <- theirs$lost | l2 < 1 / (1 + exp(1.5 + (y1 - theirs$mu)))
    ok <- ok && near(ours$y2_post[!gone], y2[!gone], 1e-14) && all(is.na(ours$y2_post) == gone)
  }
  if (s$part == "D") ok <- ok && identical(ours$yb, ifelse(theirs$lost, NA, as.integer(theirs$mu + theirs$y0 > qnorm(.7))))
  ok && identical(end, .Random.seed)
}, TRUE)
expect("the data of every scenario equal the protocol's code on the same stream, with the same draws used", all(same_data))
long <- to_long(data.frame(id = 1:3, treat = c(1L, 0L, 1L), pretested = c(1L, 1L, 0L), y_pre = c(1, 2, NA), y_post = c(3, NA, 5),
                           y2_post = c(NA, NA, 6)))
expect("part C's long data keep a row for every participant and occasion",
       nrow(long) == 6L && identical(long$y_post, c(3, NA, 5, NA, NA, 6)) && identical(long$occasion, rep(1:2, each = 3L)) &&
         identical(long$id, rep(1:3, 2L)) && identical(long$y_pre, rep(c(1, 2, NA), 2L)))

# ---- True values and targets --------------------------------------------------------------------------------

truth_table <- list(E0 = rep(0, 8), E1 = c(0.45, 0.3, 0.6, 0.3, 0, 0.3, 0.15, 0))
all8 <- data.frame(contrast = c(contrasts_all, contrast_change), comparison = "", stringsAsFactors = FALSE)
expect("true values: the protocol's table of the contrasts under E0 and E1",
       near(true_values(scenarios[1, ], "E0", all8), truth_table$E0) && near(true_values(scenarios[1, ], "E1", all8), truth_table$E1) &&
         near(true_values(scenarios[39, ], "E1", all8), truth_table$E1))
expect("true values: 0.2 for the main effect with two treatments, the rest as with one",
       near(true_values(scenarios[31, ], "E1", all8), c(0.45, 0.3, 0.6, 0.3, 0, 0.3, 0.2, 0)))
expect("true values: part D's risk differences, 0 under E0",
       near(true_values(scenarios[43, ], "E0", all8), rep(0, 8)) &&
         near(true_values(scenarios[44, ], "E1", all8)[2:6], c(0.1189, 0.2301, 0.1112, 0, 0.1189), 5e-5) &&
         near(true_values(scenarios[44, ], "E1", all8)[c(1, 7)], c((0.2301 + 0.1112) / 2, 0.1189 / 2), 1e-4))

posted_checks <- posted_target_checks()
expect("every posted number of the targets is met by the integrated ones", all(posted_checks$passed) && nrow(posted_checks) == 21L)
# The targets in closed form (protocol, "The target of each estimator"),
# from s and the retention rates alone, at both values of rho.
s0 <- 0.355935
r0 <- 0.670739
row_of <- function(s, method, contrast, center = "", comparison = "", occasion = "") {
  l <- layouts[[s$scenario]]
  which(l$method == method & l$contrast == contrast & l$center == center & l$comparison == comparison & l$occasion == occasion)[1L]
}
closed_form <- vapply(which(scenarios$part == "A" & !scenarios$mech %in% c("M6", "M7")), function(i) {
  s <- scenarios[i, ]
  shifts <- list(M0 = c(0, 0, 0, 0), M1 = c(s0, s0, s0, s0), M2 = c(0, s0, 0, s0), M3 = c(-s0, s0, -s0, s0), M4 = c(0, s0, 0, s0),
                 M5 = c(0, s0, 0, 0))[[s$mech]]
  rT <- if (s$mech == "M4") 0.55 else r0
  tp <- shifts[1]; cp <- shifts[2]; tu <- shifts[3]; cu <- shifts[4]
  center <- (rT * tp + r0 * cp) / (rT + r0)
  want <- s$rho * c(-(tu - cu), (tp - cp) - (tu - cu), 0, tp - cp, tu - cu, center - cu, center - tu,
                    center - (cu + tu) / 2, cp - cu, tp - tu, -(tp - cp))
  got <- target_values(s)[c(row_of(s, "MA", contrasts_all[2]), row_of(s, "MU", contrasts_all[2]), row_of(s, "MA", contrasts_all[3]),
                            row_of(s, "MU", contrasts_all[3]), row_of(s, "MA", contrasts_all[4]),
                            row_of(s, "MA", contrasts_all[5], "analyzed"), row_of(s, "MA", contrasts_all[6], "analyzed"),
                            row_of(s, "MA", contrasts_all[7], "analyzed"), row_of(s, "MU", contrasts_all[5], "raw"),
                            row_of(s, "MU", contrasts_all[6], "raw"), row_of(s, "MA", bias_label))]
  near(got, want, 2e-6)
}, TRUE)
expect("the targets of M0 to M5 equal the protocol's closed forms at both values of rho", all(closed_form))
given <- function(i) { x <- target_values(scenarios[i, ]); x[!is.na(x)] }
expect("the targets at rho = .8 are 1.6 times those at .5 in M2, M3, M4, M5, T2a, and T2b, but not in M7",
       all(vapply(c(9, 13, 17, 21, 31, 35), function(i) near(given(i + 1), 1.6 * given(i), 1e-6), TRUE)) &&
         !near(given(28), 1.6 * given(27), 1e-3))
expect("I-hat has one target for both of its intervals", all(vapply(which(scenarios$part != "D"), function(i) {
  l <- layouts[[i]]
  x <- target_values(scenarios[i, ])
  identical(x[l$interval == "I-fixed"], x[l$interval == "I-delta"]) && !anyNA(x[l$type == "bias"])
}, TRUE)))
expect("part C's terms do not depend on the grid (step 0.02 against 0.05)",
       near(unlist(occasion2_limits(.5)), unlist(occasion2_limits(.5, step = 0.02)), 1e-9) &&
         near(unlist(occasion2_limits(.8)), unlist(occasion2_limits(.8, step = 0.02)), 1e-9))
# The protocol's text gives 22.2% for the treated groups; the integral is
# 0.22147, which popvalues143.out prints as 0.2215 (in the study's list of
# questions: a rounding of a rounded number; no code uses it).
expect("part C's loss at occasion 2: 0.2215 of the treated, 19.4% and 17.7% of the controls",
       near(1 - occasion2_limits(.5)$retention2, c(0.194, 0.2215), 5e-4) && near(1 - occasion2_limits(.8)$retention2, c(0.177, 0.2215), 5e-4) &&
         near(1 - occasion2_limits(.5)$retention2[[2]],
              integrate(function(z) dnorm(z) / (1 + exp(1.5 + z)), -Inf, Inf, rel.tol = 1e-12)$value, 1e-9))
expect("part D: the targets of the unadjusted contrasts are the completers' risk differences",
       near(target_values(scenarios[44, ])[row_of(scenarios[44, ], "MU", contrasts_all[3])], (1 - pnorm(qnorm(.7) - .6)) - 0.3598, 5e-5) &&
         near(target_values(scenarios[44, ])[row_of(scenarios[44, ], "MU", contrasts_all[2])], 0.1189, 5e-5) &&
         all(is.na(target_values(scenarios[44, ])[layouts[[44]]$method == "MA"])))

# ---- The preflight check of the targets --------------------------------------------------------------------------

expect("15 families in the protocol's order with seeds 1433001 to 1433015",
       identical(preflight_families$seed, 1433001:1433015) &&
         identical(preflight_families$mech, c("M0", "M1", "M2", "M3", "M4", "M5", "M6", "M7", "T2a", "T2b", "M2", "M7", "M2", "M2", "M2")) &&
         identical(preflight_families$part, c(rep("A", 8), "B", "B", "C", "A", "D", "D", "C")) &&
         identical(preflight_families$rho, c(rep(.5, 11), .8, .5, .8, .8)))
expect("10^6 participants per group and 4 standard errors", identical(preflight_n, 1e6) && identical(preflight_limit, 4))
small <- do.call(rbind, lapply(1:15, function(i) preflight_family(preflight_families[i, ], n = 2000)))
kind_of <- sub("^.*: ([^:,]*)(,.*)?$", "\\1", small$check)
expect("115 checks: 64 retention rates, 32 mean pretests, 8 retentions at occasion 2, 8 risks, 3 slopes",
       nrow(small) == 115L && !anyDuplicated(small$check) &&
         identical(as.integer(table(kind_of)[c("retention", "completers' mean pretest", "retention at occasion 2", "completers' risk",
                                              "completers' pooled slope")]), c(64L, 32L, 8L, 8L, 3L)))
wrong <- local({
  keep <- completer_moments
  completer_moments <<- function(rule, rho) { x <- keep(rule, rho); if (rule == "low") x[["x"]] <- 0; x }
  environment(population)$cache <- new.env(parent = emptyenv())
  on.exit({ completer_moments <<- keep; environment(population)$cache <- new.env(parent = emptyenv()) })
  preflight_family(preflight_families[3, ], n = 2000)
})
expect("a wrong target (the controls' mean pretest taken as 0) fails its check, and only that",
       identical(wrong$check[!wrong$passed], "target: part A, M2, rho 0.5: completers' mean pretest, control pretested"))

# ---- Layouts -------------------------------------------------------------------------------------------------------

rows_by_part <- tapply(vapply(layouts, nrow, 0L), scenarios$part, unique)
expect("rows per replication: 38, 62, 61, and 41 in parts A to D, the same in every scenario of a part",
       identical(as.integer(unlist(rows_by_part)), c(38L, 62L, 61L, 41L)))
expect("no row twice in a layout, and none in an agreement layout",
       all(vapply(layout_keys, anyDuplicated, 0L) == 0L) && all(vapply(agreement_keys, anyDuplicated, 0L) == 0L))
count_checks <- function(i) as.integer(table(factor(agreement_layouts[[i]]$check, check_names)))
expect("the comparisons of each check: part A 1, 27, 54, 2; part B 2, 52, 89, 0; part C 0, 60, 112, 0; part D 0, 19, 0, 0",
       identical(lapply(c(1L, 31L, 39L, 43L), count_checks),
                 list(c(1L, 27L, 54L, 2L), c(2L, 52L, 89L, 0L), c(0L, 60L, 112L, 0L), c(0L, 19L, 0L, 0L))))

# ---- The package calls ---------------------------------------------------------------------------------------------

calls <- list()
recorder <- function(name) function(...) {
  calls[[length(calls) + 1L]] <<- list(call = sub("^[^(]*", name, paste(deparse(sys.call(), width.cutoff = 500L), collapse = "")), args = list(data = tryCatch(eval(sys.call()$data, parent.frame()), error = function(e) NULL)))
  structure(list(), class = name)
}
fit_solomon_glm <- recorder("fit_solomon_glm")
fit_solomon_mmrm <- recorder("fit_solomon_mmrm")
marginal_solomon <- recorder("marginal_solomon")
call_of <- function(part, m, d) { calls <<- list(); pkg_fits[[part]][[m]](d); vapply(calls, `[[`, "", "call") }
d0 <- fixed_data()
d0$yb <- as.integer(d0$y_post > 0)
expect("MA and MU of part A as the protocol writes them",
       identical(call_of("A", "MA", d0), "fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)") &&
         identical(call_of("A", "MU", d0), "fit_solomon_glm(y_post, treat, pretested, data = d)") && identical(calls[[1]]$args$data, d0))
expect("part B adds control = \"C\"",
       identical(call_of("B", "MA", d0), "fit_solomon_glm(y_post, treat, pretested, y_pre, control = \"C\", data = d)") &&
         identical(call_of("B", "MU", d0), "fit_solomon_glm(y_post, treat, pretested, control = \"C\", data = d)"))
expect("part C calls fit_solomon_mmrm() on the long data with and without y_pre",
       identical(call_of("C", "MA", d0), "fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)") &&
         identical(calls[[1]]$args$data, to_long(d0)) &&
         identical(call_of("C", "MU", d0), "fit_solomon_mmrm(y_post, treat, pretested, id, occasion, data = long)") &&
         identical(calls[[1]]$args$data, to_long(d0)))
expect("part D calls the logit fit and marginal_solomon() on the risk difference with the delta method",
       identical(call_of("D", "MA", d0), c("fit_solomon_glm(yb, treat, pretested, y_pre, family = binomial(), data = d)",
                                           "marginal_solomon(fit, scale = \"difference\", method = \"delta\")")) &&
         identical(call_of("D", "MU", d0), c("fit_solomon_glm(yb, treat, pretested, family = binomial(), data = d)",
                                             "marginal_solomon(fit, scale = \"difference\", method = \"delta\")")))

# ---- A least-squares fit in base R, in the form of the package's result ------------------------------------------------

# The cell-means model with one pretest slope, HC3, for the four-group
# design; the new element from other formulas than the script's: the slope
# and its variance from the regression itself, and the shift's variance
# from the expanded square of its influence function.
hc3 <- function(X, y) {
  XtX <- solve(crossprod(X))
  beta <- drop(XtX %*% crossprod(X, y))
  h <- rowSums((X %*% XtX) * X)
  u <- drop(y - X %*% beta) / (1 - h)
  list(beta = beta, V = XtX %*% crossprod(X * u) %*% XtX, df = nrow(X) - ncol(X))
}
labels7 <- contrasts_all
contrast_matrix <- function(center) {
  # Cells: treated pretested, control pretested, treated, control; slope.
  L <- rbind(c(.5, -.5, .5, -.5, 0), c(1, -1, -1, 1, 0), c(1, -1, 0, 0, 0), c(0, 0, 1, -1, 0), c(0, 1, 0, -1, center),
             c(1, 0, -1, 0, center), c(.5, .5, -.5, -.5, center))
  L
}
table_of <- function(f, L, labels = labels7) {
  est <- drop(L %*% f$beta)
  se <- sqrt(diag(L %*% f$V %*% t(L)))
  q <- qt(.975, f$df)
  data.frame(contrast = labels, estimate = est, std.error = se, statistic = est / se, df = f$df, p.value = 2 * pt(-abs(est / se), f$df),
             conf.low = est - q * se, conf.high = est + q * se, stringsAsFactors = FALSE)
}
mini_fit <- function(d, adjusted, element = TRUE) {
  k <- !is.na(d$y_post)
  g <- d[k, ]
  cells <- cbind(g$treat == 1 & g$pretested == 1, g$treat == 0 & g$pretested == 1, g$treat == 1 & g$pretested == 0,
                 g$treat == 0 & g$pretested == 0) + 0
  y <- g$y_post
  if (!adjusted) {
    f <- hc3(cells, y)
    return(list(effects = table_of(f, contrast_matrix(0)[, 1:4]), coefficients = data.frame(term = "a", estimate = 0, std.error = 1)))
  }
  x0 <- ifelse(g$pretested == 1, g$y_pre, 0)
  f <- hc3(cbind(cells, x0), y)
  center <- mean(g$y_pre[g$pretested == 1])
  center_all <- mean(d$y_pre[d$pretested == 1])
  pre <- function(center, name) data.frame(center = name, table_of(f, contrast_matrix(center))[5:7, ], stringsAsFactors = FALSE)
  out <- list(effects = table_of(f, contrast_matrix(center)),
              coefficients = data.frame(term = c("a", "pre_obs"), estimate = c(0, f$beta[5]), std.error = c(1, sqrt(f$V[5, 5]))),
              pretest_sensitivity = list(effects = rbind(pre(center, "analyzed"), pre(center_all, "observed"))))
  if (!element) return(out)
  U <- mini_fit(d, FALSE)
  arm <- function(t) {
    i <- d$pretested == 1 & d$treat == t
    x <- d$y_pre[i]; r <- !is.na(d$y_post[i]); N <- length(x); n <- sum(r); m <- mean(x[r]); a <- mean(x)
    ss <- (N / n)^2 * sum((x[r] - m)^2) - 2 * (N / n) * sum((x[r] - m) * (x[r] - a)) + sum((x - a)^2)
    c(all = a, with = m, shift = m - a, se = sqrt(ss / (N * (N - 1))), n = n, v = var(x[r]))
  }
  T1 <- arm(1); C0 <- arm(0)
  b <- unname(f$beta[5]); vb <- f$V[5, 5]
  sel <- T1[["shift"]] - C0[["shift"]]
  I <- -b * sel
  v1 <- b^2 * (T1[["se"]]^2 + C0[["se"]]^2)
  v2 <- v1 + sel^2 * vb
  rows <- lapply(1:4, function(j) y[cells[, j] == 1])
  sd_y <- sqrt(sum(vapply(rows, function(v) sum((v - mean(v))^2), 0)) / (length(y) - 4))
  sp <- sqrt(((T1[["n"]] - 1) * T1[["v"]] + (C0[["n"]] - 1) * C0[["v"]]) / (T1[["n"]] + C0[["n"]] - 2))
  est <- function(e, a) data.frame(comparison = "treatment vs control", analysis = a, e$effects[2:3, ], stringsAsFactors = FALSE)
  complete <- all(!is.na(d$y_post[d$pretested == 1]))
  na <- function(v) if (complete) NA_real_ else v
  out$sensitization_check <- list(
    contrast = "adjusted", estimates = rbind(est(out, "adjusted"), est(U, "unadjusted")),
    gap = data.frame(comparison = "treatment vs control", gap = out$effects$estimate[2] - U$effects$estimate[2], slope = b,
                     randomization = T1[["all"]] - C0[["all"]], selection = na(sel), bias = na(I), bias_se_fixed = na(sqrt(v1)),
                     bias_conf_low_fixed = na(I - qnorm(.975) * sqrt(v1)), bias_conf_high_fixed = na(I + qnorm(.975) * sqrt(v1)),
                     bias_se_delta = na(sqrt(v2)), bias_conf_low_delta = na(I - qnorm(.975) * sqrt(v2)),
                     bias_conf_high_delta = na(I + qnorm(.975) * sqrt(v2)), bias_sd = na(I / sd_y),
                     g = (1 - 3 / (4 * (T1[["n"]] + C0[["n"]]) - 9)) * (T1[["with"]] - C0[["with"]]) / sp, stringsAsFactors = FALSE),
    arms = data.frame(condition = c("control", "treatment"), shift = c(C0[["shift"]], T1[["shift"]]), shift_se = c(C0[["se"]], T1[["se"]]),
                      stringsAsFactors = FALSE),
    tests = list(loss_by_condition = c(p.value = 0.3), equal_shifts = c(statistic = 1, df = 1, p.value = 0.4)),
    bias_reason = if (complete) "no_pretested_dropouts" else NA_character_)
  out
}
real_fits <- pkg_fits
use_mini <- function() {
  pkg_fits <<- real_fits
  pkg_fits$A$MA <<- function(d) mini_fit(d, TRUE)
  pkg_fits$A$MU <<- function(d) mini_fit(d, FALSE)
}
use_mini()
s9 <- scenarios[9, ]
s9$n <- 12L
MA <- mini_fit(d0, TRUE)
MU <- mini_fit(d0, FALSE)
own <- own_decomposition(d0, s9, MA, MU)
g0 <- MA$sensitization_check$gap
expect("own decomposition: the shifts and their standard errors",
       near(own$arms$shift, MA$sensitization_check$arms$shift) && near(own$arms$shift_se, MA$sensitization_check$arms$shift_se))
expect("own decomposition: the slope and V_b come from MA's covariance",
       near(own$slopes$slope, MA$coefficients$estimate[2]) && near(own$slopes$variance, MA$coefficients$std.error[2]^2))
expect("own decomposition: gap, parts, I, both standard errors and intervals, I in SDs, and g",
       near(unlist(own$bias[c("gap", "bias", "se_fixed", "low_fixed", "high_fixed", "se_delta", "low_delta", "high_delta", "bias_sd")]),
            unlist(g0[c("gap", "bias", "bias_se_fixed", "bias_conf_low_fixed", "bias_conf_high_fixed", "bias_se_delta",
                        "bias_conf_low_delta", "bias_conf_high_delta", "bias_sd")])) &&
         near(c(own$cmp$randomization, own$cmp$selection, own$cmp$g), c(g0$randomization, g0$selection, g0$g)))
expect("own decomposition: I-delta is wider than I-fixed, and the identity of the gap holds",
       own$bias$se_delta > own$bias$se_fixed && near(own$bias$gap, -own$slopes$slope * own$cmp$difference) &&
         near(own$bias$gap, own$bias$bias - own$slopes$slope * own$cmp$randomization))
# Two treatments: a data set with a third arm; each comparison is the
# one-treatment decomposition of its two arms, with the common slope.
d3 <- rbind(transform(d0, cond = ifelse(treat == 1, "T1", "C")), transform(d0[d0$treat == 1, ], cond = "T2", y_pre = 1.3 * y_pre + .1))
s31 <- scenarios[31, ]
o3 <- own_decomposition(d3, s31, list(coefficients = data.frame(term = "pre_obs", estimate = .7, std.error = .2),
                                      effects = data.frame(comparison = c("T1 vs C", "T2 vs C"), contrast = contrast_pxt, estimate = c(1, 2))),
                        list(effects = data.frame(comparison = c("T1 vs C", "T2 vs C"), contrast = contrast_pxt, estimate = c(.5, .7))))
expect("own decomposition with two treatments: arms C, T1, T2; each treatment against C",
       identical(o3$arms$arm, c("C", "T1", "T2")) && near(o3$bias$gap, c(.5, 1.3)) &&
         near(o3$bias$bias, -.7 * (o3$arms$shift[2:3] - o3$arms$shift[1])) && near(o3$arms$shift[3], 1.3 * o3$arms$shift[2]) &&
         near(o3$bias$se_delta^2, .7^2 * (o3$arms$shift_se[2:3]^2 + o3$arms$shift_se[1]^2) + o3$cmp$selection^2 * .2^2))

# ---- Values and statuses -------------------------------------------------------------------------------------------------

v1 <- effect_values(MA, "MA", s9)
expect("MA's rows: seven contrasts at the default center and three at the observed center",
       nrow(v1) == 10L && near(v1$estimate[1:7], MA$effects$estimate) && near(v1$estimate[8:10], MA$pretest_sensitivity$effects$estimate[4:6]) &&
         near(v1$p_value[1:7], MA$effects$p.value) && all(v1$status == "ok"))
expect("statuses: no finite estimate, standard error, or df, or a standard error of 0, is undefined",
       identical(status_of(c(1, NA, 1, 1, 1), c(1, 1, NA, 0, 1), c(5, 5, 5, 5, Inf), TRUE), c("ok", rep("undefined", 4))) &&
         identical(status_of(1, 1, Inf, FALSE), "ok"))
stopped <- effect_values(simpleError("The model did not converge with any covariance structure."), "MA", s9)
expect("statuses: a fit that stops is an error, and one without a converged structure not converged",
       all(stopped$status == "not_converged") && all(effect_values(simpleError("other"), "MU", s9)$status == "error") &&
         all(bias_values(NULL, simpleError("other"), s9)$status == "error") && nrow(stopped) == 10L)
bv <- bias_values(own, MA, s9)
expect("I-hat's two rows hold I-fixed and I-delta",
       near(bv$estimate, rep(own$bias$bias, 2)) && near(bv$std_error, c(own$bias$se_fixed, own$bias$se_delta)) &&
         near(bv$conf_low, c(own$bias$low_fixed, own$bias$low_delta)) && near(bv$conf_high, c(own$bias$high_fixed, own$bias$high_delta)))
no_variance <- MA
no_variance$coefficients$std.error[2] <- NA
expect("with V_b undefined both intervals are undefined, as #173's rule makes them in the package",
       all(bias_values(own_decomposition(d0, s9, no_variance, MU), no_variance, s9)$status == "undefined"))

# ---- Agreement checks 1 and 2: every value of the package is compared ------------------------------------------------------

vals <- list(MA = effect_values(MA, "MA", s9), MU = effect_values(MU, "MU", s9))
base_pairs <- checks_every(d0, s9, MA, MU, vals, own)
every9 <- agreement_layouts[[9]]$made == "every"
expect("checks 1 and 2 give every comparison of the layout, all equal on the fixed data",
       setequal(agreement_key(base_pairs), agreement_keys[[9]][every9]) && nrow(base_pairs) == sum(every9) &&
         max(abs(base_pairs$package - base_pairs$direct)) < 1e-12)
changed <- function(edit) {
  x <- MA
  x$sensitization_check <- edit(x$sensitization_check)
  p <- checks_every(d0, s9, x, MU, vals, own)
  p$quantity[abs(p$package - p$direct) > 1e-9]
}
gap_columns <- c(gap = "gap", slope = "slope", randomization = "randomization", selection = "selection", bias = "I",
                 bias_se_fixed = "I SE fixed", bias_conf_low_fixed = "I low fixed", bias_conf_high_fixed = "I high fixed",
                 bias_se_delta = "I SE delta", bias_conf_low_delta = "I low delta", bias_conf_high_delta = "I high delta",
                 bias_sd = "I in SDs", g = "g")
expect("a wrong value in any column of the element's gap table shows in its own comparison",
       all(vapply(names(gap_columns), function(col) {
         identical(changed(function(e) { e$gap[[col]] <- e$gap[[col]] + 1e-6; e }), gap_columns[[col]])
       }, TRUE)))
expect("a wrong shift, its standard error, or a row of the estimates shows",
       identical(changed(function(e) { e$arms$shift[2] <- 0; e }), "shift") &&
         identical(changed(function(e) { e$arms$shift_se[1] <- 0; e }), "shift SE") &&
         all(vapply(list(c("estimate", "estimate"), c("std.error", "std_error"), c("p.value", "p_value"), c("conf.low", "conf_low"),
                         c("conf.high", "conf_high")), function(p) {
           all(vapply(c(1L, 3L), function(row) identical(changed(function(e) { e$estimates[[p[1]]][row] <- 9; e }), p[2]), TRUE))
         }, TRUE)))
expect("the identity is computed from the gap, b, and the completers' difference",
       { o <- own; o$cmp$difference <- o$cmp$difference + 1e-3
         p <- checks_every(d0, s9, MA, MU, vals, o)
         identical(p$check[abs(p$package - p$direct) > 1e-9], check_names[["c1"]]) })
expect("without MU only MA's comparisons are made; without MA none",
       { p <- checks_every(d0, s9, MA, simpleError("x"), vals, own)
         all(agreement_layouts[[9]]$needs[match(agreement_key(p), agreement_keys[[9]])] == "MA") } &&
         is.null(checks_every(d0, s9, simpleError("x"), MU, vals, own)))
# Part D: the element's rows against the marginal effects and the observed
# proportions. As in the package, MU's estimates are those of a converged
# logit fit, here 2e-9 from the proportions, and the element's unadjusted
# rows are the proportions' contrasts with MU's standard errors.
s43 <- scenarios[43, ]
p4 <- function(t, r) mean(d0$yb[d0$treat == t & d0$pretested == r], na.rm = TRUE)
prop <- c((p4(1, 1) - p4(0, 1)) - (p4(1, 0) - p4(0, 0)), p4(1, 1) - p4(0, 1))
normal_rows <- function(rows, value) {
  z <- value / rows$std.error
  transform(rows, estimate = value, statistic = z, df = Inf, p.value = 2 * (1 - pnorm(abs(z))),
            conf.low = value - 1.959963984540054 * std.error, conf.high = value + 1.959963984540054 * std.error)
}
marginal <- list(effects = transform(MA$effects, scale = "Risk difference"), pretest_sensitivity = MA$pretest_sensitivity,
                 sensitization_check = list(estimates = rbind(
                   data.frame(scale = "Risk difference", analysis = "standardized", MA$effects[2:3, ]),
                   data.frame(scale = "Risk difference", analysis = "unadjusted", normal_rows(MU$effects[2:3, ], prop))),
                   arms = MA$sensitization_check$arms, tests = MA$sensitization_check$tests))
D <- list(fit = MA, marginal = marginal)
converged <- MU$effects
converged[2:3, ] <- normal_rows(MU$effects[2:3, ], prop + 2e-9)
DU <- list(fit = MU, marginal = list(effects = transform(converged, scale = "Risk difference")))
vD <- list(MA = effect_values(D, "MA", s43), MU = effect_values(DU, "MU", s43))
pD <- checks_every(d0, s43, D, DU, vD, own)
at_D <- function(quantity, method = "MU", side = "direct") pD[[side]][pD$quantity == quantity & pD$method == method]
# The names of the comparisons of MU's own values, written out.
own_D <- c("MU's own estimate = observed proportions", "MU's own p_value = proportions and MU's std_error",
           "MU's own conf_low = proportions and MU's std_error", "MU's own conf_high = proportions and MU's std_error")
expect("part D's comparisons: the standardized row, both unadjusted rows, and the shifts, all equal, and MU's own four values",
       setequal(agreement_key(pD), agreement_keys[[43]]) && nrow(pD) == 19L &&
         max(abs(pD$package - pD$direct)[!pD$quantity %in% own_D]) < 1e-12)
expect("part D: MU's own values come last, so the other comparisons keep the numbers under which they are stored",
       all(vapply(43:50, function(i) {
         l <- agreement_layouts[[i]]
         five <- c("estimate", "std_error", "p_value", "conf_low", "conf_high")
         identical(l$quantity, c(five, rep("observed proportions", 2), five[-1], "shift", "shift", "shift SE", "shift SE", own_D)) &&
           identical(l$method, rep(c("MA", "MU", "", "MU"), c(5, 6, 4, 4)))
       }, TRUE)))
expect("part D: MU's stored estimate, p-value, and limits, 2e-9 from the proportions, against what these and MU's standard error give",
       { se <- MU$effects$std.error[2]
         near(vapply(own_D, at_D, 0, side = "package"), unlist(converged[2, c("estimate", "p.value", "conf.low", "conf.high")])) &&
           near(vapply(own_D, at_D, 0), c(prop[1], 2 * pnorm(-abs(prop[1] / se)), prop[1] - 1.959963984540054 * se, prop[1] + 1.959963984540054 * se)) &&
           near(at_D(own_D[1], side = "package") - at_D(own_D[1]), 2e-9, 1e-15) })
expect("part D: MU's own values need MU alone, and only Pretest x Treatment has them: the raw pretest effects have no second computation",
       { l <- agreement_layouts[[43]]
         all(l$needs[l$quantity %in% own_D] == "MU") && all(l$contrast[l$quantity %in% own_D] == contrast_pxt) &&
           !any(l$contrast %in% contrasts_pretest) })
expect("part D: the unadjusted row is compared with the proportions and with what they and MU's standard error give",
       near(at_D("observed proportions"), prop) && near(at_D("std_error"), MU$effects$std.error[2]) &&
         near(at_D("p_value"), 2 * pnorm(-abs(prop[1] / MU$effects$std.error[2]))) &&
         near(c(at_D("conf_low"), at_D("conf_high")), prop[1] + c(-1, 1) * qnorm(.975) * MU$effects$std.error[2]))
expect("part D: a wrong value in any field of the rows compared, or in a shift, shows in its own comparison",
       { wrong_D <- function(edit) {
           x <- D
           x$marginal$sensitization_check <- edit(x$marginal$sensitization_check)
           p <- checks_every(d0, s43, x, DU, vD, own)
           paste(p$method, p$quantity)[abs(p$package - p$direct) > protocol_tolerance(p, "D")]
         }
         fields <- c(std.error = "std_error", p.value = "p_value", conf.low = "conf_low", conf.high = "conf_high")
         one_row <- function(row, col) wrong_D(function(e) { e$estimates[[col]][row] <- e$estimates[[col]][row] + 1.3e-10; e })
         all(vapply(names(fields), function(col) identical(one_row(3L, col), paste("MU", fields[[col]])), TRUE)) &&
           all(vapply(c("estimate", names(fields)), function(col) identical(one_row(1L, col), paste("MA", c(estimate = "estimate", fields)[[col]])), TRUE)) &&
           identical(one_row(3L, "estimate"), "MU observed proportions") && identical(one_row(4L, "estimate"), "MU observed proportions") &&
           identical(wrong_D(function(e) { e$arms$shift[1] <- 0; e }), " shift") &&
           identical(wrong_D(function(e) { e$arms$shift_se[2] <- 0; e }), " shift SE") })
expect("part D: without MU the standard error and what follows from it are not compared, the proportions are",
       { p <- checks_every(d0, s43, D, simpleError("x"), vD, own)
         identical(sort(agreement_key(p)), sort(agreement_keys[[43]][agreement_layouts[[43]]$needs == "MA"])) && nrow(p) == 11L })
expect("part D: without MA, MU's own values are still compared, and nothing else; without both, nothing",
       { p <- checks_every(d0, s43, simpleError("x"), DU, vD, own)
         identical(p$quantity, own_D) && identical(p$direct, unname(vapply(own_D, at_D, 0))) } &&
         is.null(checks_every(d0, s43, simpleError("x"), simpleError("x"), vD, own)))

# ---- Agreement checks 3 and 4 ------------------------------------------------------------------------------------------------

p3 <- check_equivariance(d0, s9, MA, MU, vals)
expect("check 3 gives every comparison of the layout, and holds for a least-squares fit",
       setequal(agreement_key(p3), agreement_keys[[9]][agreement_layouts[[9]]$made == "first 20"]) &&
         !anyDuplicated(agreement_key(p3)) && max(abs(p3$package - p3$direct)) < 1e-12)
expect("check 3 expects each estimate to move by its true value under E1",
       near(p3$direct[p3$quantity == "estimate" & p3$method == "MU"], truth_table$E1[1:7]) &&
         near(p3$direct[p3$quantity == "estimate" & p3$method == "MA"], c(truth_table$E1[1:7], truth_table$E1[5:7])))
pkg_fits$A$MA <- function(d) mini_fit(transform(d, y_post = y_post * 1.001), TRUE)
pq <- check_equivariance(d0, s9, MA, MU, vals)
expect("check 3 sees a fit that is not equivariant, and one that stops at the refit",
       any(abs(pq$package - pq$direct)[pq$method == "MA"] > 1e-6) &&
         { pkg_fits$A$MA <- function(d) stop("no"); q <- check_equivariance(d0, s9, MA, MU, vals)
           all(is.na(q$package[q$method == "MA" | q$quantity %in% c("I", "shift")])) && !anyNA(q$direct) })
use_mini()
p4a <- check_no_dropouts(d0, s9, MA)
expect("check 4: without the pretested dropouts' rows the element gives no I, and says why",
       identical(p4a$package, c(0, 1)) && identical(p4a$direct, c(0, 1)))
pkg_fits$A$MA <- function(d) { x <- mini_fit(d, TRUE); x$sensitization_check$gap$bias <- 0; x$sensitization_check$bias_reason <- NA; x }
expect("check 4 sees an I that is given, and a reason that is not", identical(check_no_dropouts(d0, s9, MA)$package, c(1, 0)))
use_mini()
expect("check 4 is not made where no pretested participant was lost",
       is.null(check_no_dropouts(d0[!(d0$pretested == 1 & is.na(d0$y_post)), ], s9, MA)))

# ---- One replication -----------------------------------------------------------------------------------------------------------

RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(20261222)
scenario_data <- function(s) if (s$part == "A") d0 else stop("not used here")
one <- replicate_attrition(s9, 1L)
twenty <- replicate_attrition(s9, 20L)
later <- replicate_attrition(s9, 21L)
lay9 <- agreement_layouts[[9]]
expect("a replication fills its layout, in order, with the statuses' codes",
       identical(one$results$row, 1:38) && all(one$results$status == 1L) && identical(names(one$results), c("row", "status", value_columns)))
expect("check 4 is made in replication 1, check 3 in replications 1 to 20, checks 1 and 2 in every one",
       identical(one$agreement$item, seq_len(nrow(lay9))) && identical(twenty$agreement$item, which(lay9$made != "first")) &&
         identical(later$agreement$item, which(lay9$made == "every")) && all(one$agreement$made, twenty$agreement$made, later$agreement$made))
changed_g <- MA
changed_g$sensitization_check$gap$g <- 7
pkg_fits$A$MA <- function(d) changed_g
expect("g is the new element's (\"Descriptive quantities, from the new element\")",
       { r <- replicate_attrition(s9, 21L)$results
         identical(r$estimate[layouts[[9]]$type == "data" & layouts[[9]]$contrast == "g"], 7) })
use_mini()
expect("g of the element's table: by comparison with two treatments, the first occasion's in part C, none where MA failed",
       identical(element_g(list(gap = data.frame(comparison = c("T2 vs C", "T1 vs C"), g = c(2, 1))), scenarios[31, ]), c(1, 2)) &&
         identical(element_g(list(gap = data.frame(occasion = c("1", "2"), comparison = "treatment vs control", g = 3)), scenarios[39, ]), 3) &&
         identical(element_g(NULL, scenarios[31, ]), c(NA_real_, NA_real_)))
dr <- function(x, contrast, comparison = "") {
  x$results$estimate[layouts[[9]]$type == "data" & layouts[[9]]$contrast == contrast & layouts[[9]]$comparison == comparison]
}
expect("the stored quantities: b, the means, the shifts, I in SDs, g, the tests, and the completers",
       near(dr(one, "slope"), own$slopes$slope) && near(dr(one, "mean_all", "treatment"), mean(d0$y_pre[d0$cond == "T" & d0$pretested == 1])) &&
         near(dr(one, "mean_analyzed", "control"), mean(d0$y_pre[d0$cond == "C" & d0$pretested == 1 & !is.na(d0$y_post)])) &&
         near(dr(one, "shift", "control"), own$arms$shift[1]) && near(dr(one, "bias_sd"), own$bias$bias_sd) && near(dr(one, "g"), own$cmp$g) &&
         identical(c(dr(one, "loss_test_p"), dr(one, "equal_shifts_p")), c(.3, .4)) &&
         identical(vapply(group_labels(s9), function(g) dr(one, "analyzed", g), 0, USE.NAMES = FALSE),
                   as.numeric(c(sum(!is.na(d0$y_post[d0$cond == "C" & d0$pretested == 1])), sum(!is.na(d0$y_post[d0$cond == "C" & d0$pretested == 0])),
                                sum(!is.na(d0$y_post[d0$cond == "T" & d0$pretested == 1])), sum(!is.na(d0$y_post[d0$cond == "T" & d0$pretested == 0]))))))
pkg_fits$A$MA <- function(d) stop("made to stop")
lost <- replicate_attrition(s9, 1L)
ly <- layouts[[9]]
expect("a fit that stops is a failed method, I-hat with it, and leaves MU's values; its comparisons are not made",
       all(lost$results$status[ly$method == "MA" & ly$type != "data"] == 3L) && all(lost$results$status[ly$method == "MU"] == 1L) &&
         identical(lost$agreement$made, !grepl("MA", lay9$needs, fixed = TRUE)))
expect("check 2 compares MU's rows with the element of MA's result, so they need both fits",
       all(lay9$needs[lay9$check == check_names[["c2"]] & lay9$method == "MU"] == "MA MU") &&
         all(lay9$needs[lay9$check == check_names[["c3"]] & lay9$method == "MU"] == "MU"))
pkg_fits$A$MA <- function(d) { stats::runif(1); mini_fit(d, TRUE) }
expect("a fit that moves the task's random-number stream stops the task", fails_with(replicate_attrition(s9, 21L), "moved the task's random-number stream"))
pkg_fits$A$MA <- function(d) {
  warning("a plain warning")
  warning(structure(class = c("solomonR_hc3_leverage_warning", "warning", "condition"), list(message = "leverage", call = NULL)))
  mini_fit(d, TRUE)
}
warned <- replicate_attrition(s9, 21L)
w_row <- function(class) warned$results$estimate[ly$method == "MA" & ly$contrast == "warnings" & ly$comparison == class]
expect("warnings of the known classes are muffled and counted in the rows",
       identical(w_row("simpleWarning"), 1) && identical(w_row("solomonR_hc3_leverage_warning"), 1))
heard <- list()
invisible(withCallingHandlers(replicate_attrition(s9, 1L), warning = function(w) { heard[[length(heard) + 1L]] <<- w; invokeRestart("muffleWarning") }))
expect("the warnings of checks 3 and 4 reach the harness under their own class, with the check and their class",
       length(heard) == 4L && all(vapply(heard, inherits, TRUE, agreement_warning_class)) &&
         identical(vapply(heard, conditionMessage, ""), c("agreement check 3: simpleWarning: a plain warning",
                                                          "agreement check 3: solomonR_hc3_leverage_warning: leverage",
                                                          "agreement check 4: simpleWarning: a plain warning",
                                                          "agreement check 4: solomonR_hc3_leverage_warning: leverage")))
pkg_fits$A$MA <- function(d) { warning(structure(class = c("another_warning", "warning", "condition"), list(message = "x", call = NULL))); mini_fit(d, TRUE) }
other <- character()
invisible(withCallingHandlers(replicate_attrition(s9, 21L), warning = function(w) { other <<- c(other, class(w)[1]); invokeRestart("muffleWarning") }))
expect("a warning of another class is left to the harness", identical(other, "another_warning"))
use_mini()
pkg_fits$D$MA <- function(d) D
pkg_fits$D$MU <- function(d) DU
in_part_A <- scenario_data
scenario_data <- function(s) if (s$part == "D") d0 else in_part_A(s)
s43$n <- 12L
rD <- replicate_attrition(s43, 1L)
expect("a replication of part D fills its layouts, and stores the study's own g, which the element does not give",
       identical(rD$results$row, 1:41) && identical(rD$agreement$item, 1:19) && all(rD$agreement$made) &&
         near(rD$results$estimate[layouts[[43]]$contrast == "g"], own_decomposition(d0, s43, D, DU)$cmp$g))
# Errors planted in MU's own result: the names of the comparisons that the
# summary then fails, through a whole replication and its stored rows.
failed_D <- function(columns = character(), by = 0, contrast = contrast_pxt, MA_of = function(d) D) {
  x <- DU
  i <- x$marginal$effects$contrast == contrast
  for (col in columns) x$marginal$effects[[col]][i] <- x$marginal$effects[[col]][i] + by
  pkg_fits$D$MA <<- MA_of
  pkg_fits$D$MU <<- function(d) x
  r <- replicate_attrition(s43, 1L)
  stored <- data.frame(scenario = 43L, rep = 1L, r$results)
  it <- agreement_items(data.frame(rep = 1L, r$agreement), s43, scenario_values(stored, 1L, nrow(stored), s43))
  it$quantity[it$beyond | it$skipped | it$misplaced | it$never]
}
own_columns <- c("estimate", "p.value", "conf.low", "conf.high")
expect("part D: MU's own values 2e-9 from the proportions fail no comparison", length(failed_D()) == 0L)
expect("part D: 0.01 planted in MU's estimate fails its own comparison, and no other",
       identical(failed_D("estimate", 0.01), own_D[1]) && identical(failed_D("estimate", -0.01), own_D[1]))
expect("part D: a p-value or a limit of MU off by more than 1e-6 fails its own comparison, and so does the estimate",
       all(vapply(1:4, function(j) identical(failed_D(own_columns[j], 1.1e-6), own_D[j]) && identical(failed_D(own_columns[j], -1.1e-6), own_D[j]), TRUE)))
expect("part D: a difference of 1e-7 in any of MU's own values, or in all four, passes",
       all(vapply(own_columns, function(col) length(failed_D(col, 1e-7)) == 0L && length(failed_D(col, -1e-7)) == 0L, TRUE)) &&
         length(failed_D(own_columns, 1e-7)) == 0L)
expect("part D: an error in MU's raw pretest effects is seen by no comparison (check 2 names them in no part)",
       length(failed_D(own_columns, 0.01, contrasts_pretest[1])) == 0L && length(failed_D(own_columns, 0.01, contrasts_pretest[2])) == 0L)
expect("part D: where MA stops, MU's own values are compared, and 0.01 in the estimate still fails",
       length(failed_D(MA_of = function(d) stop("made to stop"))) == 0L &&
         identical(failed_D("estimate", 0.01, MA_of = function(d) stop("made to stop")), own_D[1]))
scenario_data <- in_part_A
use_mini()
sim_clock$agreement <- 0
invisible(replicate_attrition(s9, 21L))
expect("checks 1 and 2 are not on the agreement clock, which the gate adds once", identical(sim_clock$agreement, 0))

# ---- Registration (protocol, "Platform") ---------------------------------------------------------------------------------------

studies <- utils::read.csv(file.path("tools", "sim", "studies.csv"), colClasses = "character")
own_row <- studies[studies$key == study$key, ]
expect("tools/sim/studies.csv: one row, issue 143, a protocol, this script and these pins",
       nrow(own_row) == 1L && identical(own_row$issue, "143") && identical(own_row$protocol, "TRUE") &&
         identical(own_row$script, at_file("attrition-simulation.R")) && identical(own_row$pins, at_file("run-pins.csv")))
expect("the required ancestors include the merge of the implementing pull request (#201) and the reference commit",
       all(c("e33adfb557159f3cba3833a9a9b86e54736c0195", "941eb7721b7a19c3c97d91aaebb3667e28c2564c") %in%
             strsplit(own_row$required_ancestors, " ", fixed = TRUE)[[1]]))
if (dir.exists(file.path(".github", "workflows"))) {
  options_of <- function(file) {
    x <- grep("options: \\[smoke", readLines(file.path(".github", "workflows", file), warn = FALSE), value = TRUE)
    trimws(strsplit(gsub("^.*\\[|\\].*$", "", x), ",", fixed = TRUE)[[1]])
  }
  expect("the key is among the workflows' study options",
         study$key %in% options_of("simulation-run.yaml") && study$key %in% options_of("simulation-merge-test.yaml"))
}
pins <- utils::read.csv(at_file("run-pins.csv"), colClasses = "character")
pin <- function(kind, name) pins$value[pins$kind == kind & pins$name == name]
expect("the pins: R 4.6.1 with its library's checksum, the dated snapshot, the reference BLAS, mmrm 0.3.19",
       identical(pin("r", "version"), "4.6.1") && nchar(pin("r", "libR_sha256")) == 64L && grepl("/2026-10-30$", pin("repos", "snapshot")) &&
         identical(pin("libraries", "blas"), "reference") && identical(pin("package", "mmrm"), "0.3.19") &&
         identical(pin("install", "extra"), "any::pkgload any::mmrm"))

cat(sprintf("%d tests, %d failed\n", n_tests, length(test_failures)))
if (length(test_failures)) {
  cat(paste0("  FAILED: ", test_failures), sep = "\n")
  quit(save = "no", status = 1L)
}
