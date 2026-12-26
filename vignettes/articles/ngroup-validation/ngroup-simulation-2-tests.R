# Unit tests of the second issue #45 simulation script
# (ngroup-simulation-2.R): its scenarios, data, true values, layouts, and
# methods against known answers, its agreement checks and its preflight
# against planted errors, and its registration. Run from the package root:
#
#   Rscript vignettes/articles/ngroup-validation/ngroup-simulation-2-tests.R
#
# The known answers come from the first study's script, from amendment 2 on
# issue #45, from base R (lm(), oneway.test()), and from published formulas.
# The package is not loaded: a stand-in for fit_solomon_glm() gives tables
# with a known error in one place. The comparison with the package itself is
# the study's agreement checks and its preflight.
#
# Seeds: 9452010 (the data of both scripts, compared draw by draw) and
# 9452011 (one replication), of the block that the protocol keeps for checks
# outside the harness (9452002 to 9452099). No statistic of a method is
# summarized over data sets.
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it, and it writes no file. It stops with
# status 1 if any test fails.

at_file <- function(name) file.path("vignettes", "articles", "ngroup-validation", name)
local({
  for (e in parse(at_file("ngroup-simulation-2.R"))) {
    if (is.call(e) && identical(e[[1]], as.name("sim_main"))) next
    eval(e, globalenv())
  }
})
# The first study's scenario table, group sizes, data, and true values: the
# assignments of its script that define them, and nothing else of it.
first <- new.env(parent = globalenv())
for (e in parse(at_file("ngroup-simulation.R"))) {
  if (is.call(e) && identical(e[[1]], as.name("<-")) &&
      (is.name(e[[2]]) && as.character(e[[2]]) %in% c("effects", "scenarios", "cell_sizes", "design_of", "simulate_data", "types", "truth_pair",
                                                      "pairs_of", "pair_names") || identical(e[[2]], quote(scenarios$scenario)))) eval(e, first)
}
test_failures <- character()
n_tests <- 0L
expect <- function(name, ok) {
  n_tests <<- n_tests + 1L
  ok <- tryCatch(isTRUE(ok), error = function(e) { message(name, ": ", conditionMessage(e)); FALSE })
  if (!ok) test_failures <<- c(test_failures, name)
  invisible(ok)
}
near <- function(a, b, tol = 1e-10) length(a) == length(b) && isTRUE(all(abs(a - b) <= tol))
fails_with <- function(expr, pattern) {
  e <- tryCatch({ force(expr); NULL }, error = function(e) e)
  inherits(e, "error") && grepl(pattern, conditionMessage(e), fixed = TRUE)
}
one <- function(j) scenarios[j, , drop = FALSE]

# ---- Scenarios (the protocol; amendment 2, "Data-generating mechanisms") ---------------------------------

main <- scenarios[scenarios$level == "main", ]
old <- first$scenarios
expect("scenarios 1 to 112 are the first study's, in its order",
       identical(main$scenario, 1:112) && identical(old$scenario, 1:112) && all(main$k == old$k) && identical(main$n, old$n) && all(main$rho == old$rho) &&
         identical(main$spread, old$spread) && identical(main$effects, old$effects) && all(main$h == ifelse(old$spread == "unequal", 1.5, 1)))
expect("scenario 1: two treatments, 10 per group, rho .3, equal, S0; 65 is the first with three",
       identical(unlist(one(1L)[c("n", "spread", "effects")], use.names = FALSE), c("10", "equal", "S0")) && one(1L)$k == 2L && one(1L)$rho == 0.3 &&
         which(scenarios$k == 3L)[1L] == 65L)
A <- scenarios[scenarios$level == "A", ]
expect("level A, 113 to 128: treatments, then 10 or 25 per group, then h of 2 or 4, then rho",
       identical(A$scenario, 113:128) && identical(A$k, rep(2:3, each = 8L)) && identical(A$n, rep(rep(c("10", "25"), each = 4L), 2L)) &&
         identical(A$h, rep(rep(c(2, 4), each = 2L), 4L)) && identical(A$rho, rep(c(0.3, 0.7), 8L)))
B <- scenarios[scenarios$level == "B", ]
expect("level B, 129 to 132: two treatments, the sizes of Mai et al., h, then rho",
       identical(B$scenario, 129:132) && all(B$k == 2L & B$n == "mai") && identical(B$h, c(2, 2, 4, 4)) && identical(B$rho, rep(c(0.3, 0.7), 2L)))
C <- scenarios[scenarios$level == "C", ]
expect("level C, 133 to 136: four treatments, 10 per group, equal then 1.5 in the first treatment's groups, then rho",
       identical(C$scenario, 133:136) && all(C$k == 4L & C$n == "10") && identical(C$h, c(1, 1, 1.5, 1.5)) && identical(C$rho, rep(c(0.3, 0.7), 2L)))
expect("the supplementary levels have no effects", all(scenarios$effects[113:136] == "S0"))
expect("the spreads: the first treatment, every treatment, the second treatment, and never the control",
       identical(spread_of(main[main$spread == "unequal", ][1L, ]), c(1, 1.5, 1)) && identical(spread_of(one(115L)), c(1, 4, 4)) &&
         identical(spread_of(one(121L)), c(1, 2, 2, 2)) && identical(spread_of(one(131L)), c(1, 1, 4)) && identical(spread_of(one(135L)), c(1, 1.5, 1, 1, 1)) &&
         identical(spread_of(one(133L)), rep(1, 5L)))
expect("the smoke scenarios have every number of treatments and every level",
       setequal(scenarios$k[smoke_scenarios], 2:4) && setequal(scenarios$level[smoke_scenarios], names(level_counts)))

# ---- Designs and data --------------------------------------------------------------------------------------------

mai <- designs[["2 mai"]]
expect("the sizes of Mai et al.: pretested 24, 23, 27 and unpretested 22, 15, 22 (T1, T2, control)",
       identical(c(table(mai$condition, mai$pretested)[c("1", "2", "0"), c("1", "0")]), c(24L, 23L, 27L, 22L, 15L, 22L)) && mai$N == 133L)
expect("the smallest group of level B is the second treatment's unpretested group", mai$sizes[5] == min(mai$sizes) && sum(mai$condition == 2 & mai$pretested == 0) == 15L)
expect("the participants are in the first study's order", all(vapply(seq_len(nrow(old)), function(j) {
  a <- designs[[design_key(old$k[j], old$n[j])]]
  b <- first$design_of(old$k[j], old$n[j])
  identical(as.integer(a$condition), as.integer(b$cond)) && all(a$pretested == b$pretested)
}, TRUE)))
set.seed(9452010, kind = "Mersenne-Twister", normal.kind = "Inversion", sample.kind = "Rejection")
same <- vapply(1:112, function(j) {
  state <- .Random.seed
  a <- simulate_data(designs[[design_key(scenarios$k[j], scenarios$n[j])]], one(j))
  after <- .Random.seed
  assign(".Random.seed", state, envir = globalenv())
  b <- first$simulate_data(first$design_of(old$k[j], old$n[j]), old[j, ])
  identical(a$y, b$y) && identical(a$x, b$pre) && identical(after, .Random.seed)
}, TRUE)
expect("one data set of each of the 112 scenarios is the first script's, draw by draw", all(same))
expect("a data set takes N draws of x and then N of the residual", {
  s <- one(131L)
  state <- .Random.seed
  d <- simulate_data(mai, s)
  assign(".Random.seed", state, envir = globalenv())
  x <- stats::rnorm(133L)
  e <- stats::rnorm(133L)
  near(d$x, 50 + 10 * x) && near(d$y, 50 + 10 * (0.3 * x + sqrt(1 - 0.09) * ifelse(mai$condition == 2, 4, 1) * e))
})

# ---- True values and contrasts --------------------------------------------------------------------------------------

rows3 <- contrast_rows(3)
expect("the pairs, in the package's order", identical(pair_names(3), c("T1 vs Control", "T2 vs Control", "T3 vs Control", "T1 vs T2", "T1 vs T3", "T2 vs T3")) &&
         identical(pair_names(2), first$pair_names(2)) && identical(pair_names(3), first$pair_names(3)))
expect("the true values of the treatment contrasts are the first script's", all(vapply(1:112, function(j) {
  k <- old$k[j]
  theirs <- unlist(lapply(1:4, function(t) vapply(first$pairs_of(k), function(p) first$truth_pair(old[j, ], k, p[1], p[2])[t], 0)))
  near(truths[[j]][seq_along(theirs)], theirs)
}, TRUE)))
pretest_truth <- function(effects, k) {
  j <- main$scenario[main$effects == effects & main$k == k][1L]
  truths[[j]][contrast_rows(k)$kind == "pretest"]
}
expect("the pretest effects' true values (amendment 2, \"Estimands\"), by control, treatments, and main effect",
       near(pretest_truth("S0", 2), rep(0, 4)) && near(pretest_truth("S1", 3), rep(5, 5)) && near(pretest_truth("S2", 2), rep(0, 4)) &&
         near(pretest_truth("S3", 2), c(0, 5, 0, 5 / 3)) && near(pretest_truth("S3", 3), c(0, 5, 0, 0, 5 / 4)))
# A group's mean in the model without the pretest: the intercept, its
# treatment, and with a pretest the pretested term and their product.
expect("the weights give the contrasts of the group means", all(vapply(2:4, function(k) {
  b <- sqrt(seq_len(2 * (k + 1)) * 7) %% 3
  unpretested <- b[1] + c(0, b[2:(k + 1)])
  pretested <- unpretested + b[k + 2] + c(0, b[k + 2 + seq_len(k)])
  r <- contrast_rows(k)
  want <- vapply(seq_len(nrow(r)), function(i) {
    a <- r$a[i] + 1
    z <- r$b[i] + 1
    P <- pretested
    U <- unpretested
    switch(r$contrast[i],
           "ATE (avg over pretest)" = (P[a] - P[z] + U[a] - U[z]) / 2, "Pretest x Treatment" = (P[a] - P[z]) - (U[a] - U[z]),
           "Treatment | pretested" = P[a] - P[z], "Treatment | unpretested" = U[a] - U[z],
           "Pretest main effect" = mean(P - U), P[a] - U[a])
  }, 0)
  L1 <- contrast_matrix(r, k, TRUE)
  near(drop(contrast_matrix(r, k, FALSE) %*% b), want) && all(L1[, k + 3] == 0) && near(L1[, -(k + 3)], contrast_matrix(r, k, FALSE)) &&
    all(vapply(1:4, function(t) near(group_hypotheses(k)[[t]] %*% c(pretested[-1], pretested[1], unpretested[-1], unpretested[1]),
                                     want[r$kind == "treatment" & r$contrast == contrasts_treatment[t] & r$b == 0]), TRUE))
}, TRUE)))
expect("each omnibus test takes the k comparisons with the control on its contrast",
       identical(designs[["3 10"]]$omnibus, list(1:3, 7:9, 13:15, 19:21)) && all(rows3$contrast[13:15] == "Treatment | pretested"))

# ---- Layouts ----------------------------------------------------------------------------------------------------------

expect("a replication stores 112, 177, and 262 rows with two, three, and four treatments",
       identical(vapply(layouts, nrow, 0L), c(`2` = 112L, `3` = 177L, `4` = 262L)) && sum(5000 * vapply(1:136, function(j) rows_per_rep(one(j)), 0L)) == 97360000)
expect("each row is one method's test of one contrast, once",
       all(vapply(layouts, function(l) !anyDuplicated(l[c("method", "test", "contrast", "comparison")]) && identical(l$row, seq_len(nrow(l))), TRUE)))
expect("the Welch-James test is in M2 only, and M3 has the conventional covariance and the classical F test",
       identical(unique(layouts[["2"]]$method[layouts[["2"]]$test == "WJ"]), "M2") && setequal(layouts[["3"]]$test[layouts[["3"]]$method == "M3"], c("conventional", "classical")))

# ---- The methods against known answers ---------------------------------------------------------------------------------------

d3 <- fixed_data(3)
des <- d3$des
y <- d3$d$y
x <- d3$d$x
a <- analyze(des, y, x)
dat <- data.frame(y = y, x = ifelse(des$pretested == 1, x - mean(x[des$pretested == 1]), 0), g = factor(des$group),
                  cond = factor(des$condition), P = des$pretested)
m1 <- stats::lm(y ~ cond * P + x, dat)
m2 <- stats::lm(y ~ cond * P, dat)
row3 <- function(contrast, comparison) which(rows3$contrast == contrast & rows3$comparison == comparison)
expect("the estimates of M1 and M2 are those of lm()",
       near(a$contrasts[["M1 HC3"]]$estimate[c(row3("Treatment | unpretested", "T2 vs Control"), row3("Pretest effect | control", "Control"))], coef(m1)[c("cond2", "P")]) &&
         near(a$contrasts[["M2 BM"]]$estimate[c(row3("Pretest x Treatment", "T3 vs Control"), row3("Pretest effect | control", "Control"))], coef(m2)[c("cond3:P", "P")]))
expect("the covariance sets of a fit share its estimates, and M3 has those of M2",
       identical(a$contrasts[["M1 HC3"]]$estimate, a$contrasts[["M1 BM"]]$estimate) && identical(a$contrasts[["M2 HC3"]]$estimate, a$contrasts[["M3 conventional"]]$estimate))
gm <- tapply(y, dat$g, mean)
gv <- tapply(y, dat$g, stats::var)
n <- des$sizes
i <- row3("Treatment | pretested", "T1 vs Control")
expect("without a pretest HC2 gives each mean's variance as s^2/n and HC3 as s^2/(n - 1)",
       near(a$contrasts[["M2 BM"]]$std_error[i], sqrt(gv[[1]] / 12 + gv[[4]] / 12)) && near(a$contrasts[["M2 HC3"]]$std_error[i], sqrt(gv[[1]] / 11 + gv[[4]] / 11)))
expect("Bell and McCaffrey's degrees of freedom for two groups of equal size are 2(n - 1)", near(a$contrasts[["M2 BM"]]$df[i], 22))
expect("the conventional standard errors and p-values are those of lm()", {
  s <- summary(m2)$coefficients["cond2", ]
  j <- row3("Treatment | unpretested", "T2 vs Control")
  near(unlist(a$contrasts[["M3 conventional"]][j, c("std_error", "statistic", "p_value")]), s[2:4]) && a$contrasts[["M3 conventional"]]$df[j] == 88
})
expect("the 95% limits are those of confint(), and in every set a true value at a limit has p = .05", {
  j <- row3("Treatment | unpretested", "T2 vs Control")
  near(unlist(a$contrasts[["M3 conventional"]][j, c("conf_low", "conf_high")]), stats::confint(m2)["cond2", ]) &&
    all(vapply(a$contrasts, function(z) {
      p_at <- function(value) 2 * stats::pt(-abs(z$estimate - value) / z$std_error, z$df)
      all(z$conf_low < z$estimate & z$estimate < z$conf_high) && near(p_at(z$conf_low), rep(.05, nrow(z))) && near(p_at(z$conf_high), rep(.05, nrow(z)))
    }, TRUE))
})
expect("the classical F test of the interaction is the analysis of variance's",
       near(a$omnibus[["M3 classical"]][c("statistic", "p_value"), 2], unlist(stats::anova(m2)["cond:P", c("F value", "Pr(>F)")])))
# AHT-I in M2 with n per group: the degrees of freedom of a conditional test
# (amendment 2, "Limits the literature shows"): (k + 1)^2 (n - 1)/(2k) - k + 1.
aht_df2 <- function(k, n) {
  des <- design_of(k, as.character(n))
  z <- sin(seq_len(des$N)) * 10
  analyze(des, z, z)$omnibus[["M2 AHT-I"]]["df2", 3:4]
}
expect("AHT-I's denominator is 22 with three treatments and 10 per group, 6 with 4, and 3.3 with 3",
       near(c(aht_df2(3, 10), aht_df2(3, 4)), c(22, 22, 6, 6)) && near(round(aht_df2(3, 3), 1), c(3.3, 3.3)) && near(aht_df2(2, 25), rep(9 * 24 / 4 - 1, 2)))
# AHT-G in M2 is Zhang's (2013) test: d = q(q + 1)/(2 sum_g delta_g^2/(n_g - 1)),
# the quantity A of the Welch-James test on the same statistic.
by_hand <- function(L) {
  q <- nrow(L)
  V <- L %*% diag(gv / n) %*% t(L)
  Q <- drop(t(L %*% gm) %*% solve(V) %*% (L %*% gm))
  delta <- diag(diag(gv / n) %*% t(L) %*% solve(V) %*% L)
  A <- sum(delta^2 / (n - 1))
  list(Q = Q, A = A, d = q * (q + 1) / (2 * A), q = q)
}
expect("AHT-G without a pretest is Zhang's (2013) test", all(vapply(1:4, function(t) {
  h <- by_hand(des$L_group[[t]])
  near(a$omnibus[["M2 AHT-G"]][c("statistic", "df2"), t], c(h$Q * (h$d - h$q + 1) / (h$d * h$q), h$d - h$q + 1))
}, TRUE)))
expect("AHT-I uses the same statistic Q without a pretest", all(vapply(1:4, function(t) {
  f <- a$omnibus[["M2 AHT-I"]][, t]
  eta <- f[["df2"]] + 2
  near(f[["statistic"]] * eta * 3 / f[["df2"]], by_hand(des$L_group[[t]])$Q)
}, TRUE)))
# Agreement check 3 compares the two conditional tests alone, so the averaged
# and the interaction test are computed here by hand too (Johansen, 1980).
expect("the Welch-James tests of all four hypotheses are Johansen's with the same Q and A", all(vapply(1:4, function(t) {
  h <- by_hand(des$L_group[[t]])
  statistic <- h$Q / (h$q + 2 * h$A - 6 * h$A / (h$q + 2))
  df2 <- h$q * (h$q + 2) / (3 * h$A)
  near(a$omnibus[["M2 WJ"]][c("statistic", "df1", "df2", "p_value"), t], c(statistic, h$q, df2, stats::pf(statistic, h$q, df2, lower.tail = FALSE)))
}, TRUE)))
expect("the Welch-James test of a one-way layout is oneway.test()", all(vapply(1:2, function(j) {
  w <- stats::oneway.test(y ~ cond, dat[dat$P == 2 - j, ], var.equal = FALSE)
  near(a$omnibus[["M2 WJ"]][, 2 + j], c(w$statistic, w$parameter, w$p.value))
}, TRUE)))
# With one constraint AHT-I is the t test with Bell and McCaffrey's degrees
# of freedom, and AHT-G with the identity as its working variances is AHT-I.
f1 <- direct_fit(des, y, x, TRUE)
Msq <- (diag(des$N) - f1$H)^2
w <- f1$e^2 / (1 - f1$h)
q1 <- vapply(1:24, function(j) aht_test(f1$estimate[j], f1$C[, j, drop = FALSE], w, rep(1, des$N), 1 / sqrt(1 - f1$h), Msq), numeric(4))
expect("with one constraint AHT-I is the BM contrast's t test, with the pretest too",
       near(q1["statistic", ], a$contrasts[["M1 BM"]]$statistic[1:24]^2) && near(q1["df2", ], a$contrasts[["M1 BM"]]$df[1:24]) && near(q1["p_value", ], a$contrasts[["M1 BM"]]$p_value[1:24]))
expect("M* is (I - H) Phi (I - H), computed in full", {
  g <- aht_g(f1, des)
  phi <- g$phi
  M <- (diag(des$N) - f1$H) %*% diag(phi) %*% (diag(des$N) - f1$H)
  o <- des$omnibus[[1]]
  near(phi, stats::ave(w, des$group)) && near(aht_test(f1$estimate[o], f1$C[, o], f1$e^2 * phi / diag(M), phi, sqrt(phi / diag(M)), M^2), g$tests[, 1])
})
expect("the working variances of AHT-G without a pretest are the groups' sample variances", near(a$phi$M2, gv[des$group]))
# What uses only the unpretested groups is the same in both fits, except for
# the residual degrees of freedom of HC3 (amendment 2, "Counted once").
u <- rows3$contrast == "Treatment | unpretested"
expect("the unpretested-only quantities are the same with and without the pretest",
       near(a$contrasts[["M1 BM"]][u, "p_value"], a$contrasts[["M2 BM"]][u, "p_value"]) && near(a$omnibus[["M1 AHT-I"]][, 4], a$omnibus[["M2 AHT-I"]][, 4]) &&
         near(a$omnibus[["M1 AHT-G"]][, 4], a$omnibus[["M2 AHT-G"]][, 4]) && near(a$contrasts[["M1 HC3"]]$std_error[u], a$contrasts[["M2 HC3"]]$std_error[u]) &&
         all(a$contrasts[["M2 HC3"]]$df - a$contrasts[["M1 HC3"]]$df == 1))
# The variance of the mean pretest in M1's pretest effects: with every
# influence written out, the HC3 variance is a sum of squares. For the
# pretest main effect the covariance term is 0 with equal groups, so the
# effects of single conditions are the ones that test it.
j <- which(rows3$kind == "pretest")
dev <- des$pretested * (x - mean(x[des$pretested == 1]))
np <- sum(des$pretested)
slope <- coef(m1)[["x"]]
of_mean <- slope^2 * stats::var(x[des$pretested == 1]) / np
crossed <- 2 * slope * des$N / (des$N - 1) * colSums(f1$C[, j] * f1$e * dev / np)
of_contrast <- colSums(f1$C[, j]^2 * w) + crossed
expect("a pretest effect of M1 adds the mean pretest's part to its variance, and a treatment contrast nothing",
       near(a$contrasts[["M1 HC3"]]$std_error[j], sqrt(colSums((f1$C[, j] * f1$e / (1 - f1$h) + slope * dev / (np - 1))^2))) &&
         near(a$contrasts[["M1 BM"]]$std_error[j], sqrt(of_contrast + of_mean)) && any(abs(crossed) > 0.01 * of_contrast) &&
         all(f1$center$slope[rows3$kind == "treatment"] == 0) && near(f1$center$slope[j], rep(slope, 5)))
expect("its Bell-McCaffrey degrees of freedom combine the contrast's and the mean pretest's by Satterthwaite's formula", {
  alone <- vapply(j, function(i) aht_test(f1$estimate[i], f1$C[, i, drop = FALSE], w, rep(1, des$N), 1 / sqrt(1 - f1$h), Msq)[["df2"]], 0)
  near(a$contrasts[["M1 BM"]]$df[j], (of_contrast + of_mean)^2 / (of_contrast^2 / alone + of_mean^2 / (np - 1))) && all(abs(a$contrasts[["M1 BM"]]$df[j] - alone) > 0.01)
})

# ---- What a replication returns ---------------------------------------------------------------------------------------------

l3 <- layouts[["3"]]
r <- result_rows(a, l3, rep(0, nrow(rows3)))
at <- function(method, test, contrast, comparison) which(l3$method == method & l3$test == test & l3$contrast == contrast & l3$comparison == comparison)
expect("each value is in its row of the layout", all(vapply(c("M1 HC3", "M1 BM", "M2 HC3", "M2 BM", "M3 conventional"), function(set) {
  s <- strsplit(set, " ")[[1]]
  j <- at(s[1], s[2], "Pretest x Treatment", "T1 vs T3")
  z <- a$contrasts[[set]][row3("Pretest x Treatment", "T1 vs T3"), ]
  identical(c(r$estimate[j], r$std_error[j], r$p_value[j], r$df[j]), c(z$estimate, z$std_error, z$p_value, z$df))
}, TRUE)) && all(vapply(names(a$omnibus), function(set) {
  s <- strsplit(set, " ")[[1]]
  j <- at(s[1], s[2], "Condition | pretested", "All treatments vs Control")
  identical(unname(c(r$estimate[j], r$p_value[j], r$df[j])), unname(a$omnibus[[set]][c("statistic", "p_value", "df2"), 3]))
}, TRUE)))
expect("an interval holds the true value when it lies within the limits, the limits included", {
  z <- a$contrasts[["M1 HC3"]]
  one_row <- function(truth) result_rows(a, l3, truth)$covered[seq_len(nrow(rows3))]
  all(one_row(z$conf_low) == 1L) && all(one_row(z$conf_high) == 1L) && all(one_row(z$conf_low - 1e-9) == 0L) && all(one_row(z$conf_high + 1e-9) == 0L)
})
bad <- a
bad$omnibus[["M2 WJ"]]["p_value", 2] <- NaN
expect("a value that is not finite stops the replication and names its row", fails_with(result_rows(bad, l3, rep(0, nrow(rows3))), "1 statistics are not finite, the first: M2 WJ Pretest x Condition"))

# ---- The agreement checks (amendment 2, "Agreement checks") ---------------------------------------------------------------------

expect("check 1 has 50 replications, check 3 has 20, and check 2 has 5, or 2 with more than 200 participants",
       identical(unique(item_reps(200)[agreement_items$check == "2"]), 5L) && identical(unique(item_reps(300)[agreement_items$check == "2"]), 2L) &&
         all(item_reps(300)[agreement_items$check == "3"] == 20L) && all(item_reps(300)[grepl("^1", agreement_items$check)] == 50L))
expect("so 50 per group is the size with 2", identical(unique(scenarios$n[vapply(1:136, function(j) check2_reps(sum(cell_sizes(scenarios$k[j], scenarios$n[j]))) == 2L, TRUE)]), "50"))
expect("check 1 compares the eight columns of every effects row and the four numbers of every omnibus row, for M1 and M2, with both calls",
       sum(agreement_items$check == "1") == 48L && all(table(agreement_items$method[agreement_items$check == "1"]) == 24L) &&
         identical(sort(unique(agreement_items$quantity[agreement_items$check == "1" & agreement_items$table == "effects"])), sort(quantities_effects)))
expect("Holm's adjustment: within each contrast over the k comparisons or all pairs, over the treatments' pretest effects, and none for the other two", {
  z <- a$contrasts[["M1 HC3"]]
  own <- own_effects(des, z, "control")
  all_pairs <- own_effects(des, z, "pairwise")
  i <- rows3$contrast == "Pretest x Treatment"
  t <- rows3$contrast == "Pretest effect | treated"
  nrow(own) == 17L && nrow(all_pairs) == 29L && identical(own$p.adjusted[own$contrast == "Pretest x Treatment"], stats::p.adjust(z$p_value[i][1:3], "holm")) &&
    identical(all_pairs$p.adjusted[all_pairs$contrast == "Pretest x Treatment"], stats::p.adjust(z$p_value[i], "holm")) &&
    identical(own$p.adjusted[own$contrast == "Pretest effect | treated"], stats::p.adjust(z$p_value[t], "holm")) &&
    identical(own$p.adjusted[own$contrast == "Pretest main effect"], z$p_value[rows3$contrast == "Pretest main effect"])
})
tab <- data.frame(contrast = c("a", "b"), comparison = "x", estimate = 1:2 / 2, p.value = c(.1, .2))
cmp <- function(package, own = tab) unname(compare_tables(package, own, c("contrast", "comparison"), c("estimate", "p.value")))
expect("tables are matched by their labels and their columns by name", identical(cmp(tab[2:1, c("p.value", "comparison", "contrast", "estimate")]), c(0, 0)))
expect("a lost row, a row too many, a doubled row, a lost column, and a missing value are infinite differences",
       identical(cmp(tab[1, ]), c(Inf, Inf)) && identical(cmp(rbind(tab, transform(tab[1, ], contrast = "c"))), c(Inf, Inf)) && identical(cmp(tab[c(1, 2, 2), ]), c(Inf, Inf)) &&
         identical(cmp(tab[c("contrast", "comparison", "estimate")]), c(0, Inf)) && identical(cmp(transform(tab, p.value = c(NA, .2))), c(0, Inf)))
expect("the largest absolute difference is kept", near(cmp(transform(tab, estimate = estimate + c(1e-9, -3e-9))), c(3e-9, 0), 1e-15))
# A stand-in for the package: its tables are the direct computation's, in
# another order and with the package's column names, and `error` adds 1e-6 to
# one number of one call.
error <- list(call = "", table = "", quantity = "")
fit_solomon_glm <- function(y_post, treat, pretested, y_pre, control, robust, contrasts, cluster) {
  stopifnot(identical(control, "Control"), identical(treat, des$label), identical(y_post, y), is.null(cluster) != (robust == "CR2"),
            is.null(y_pre) || (all(is.na(y_pre) == (pretested == 0)) && identical(y_pre[pretested == 1], x[pretested == 1])))
  m <- if (robust == "none") "M3" else if (is.null(y_pre)) "M2" else "M1"
  set <- c(HC3 = "HC3", CR2 = "BM", none = "conventional")[[robust]]
  effects <- own_effects(des, a$contrasts[[paste(m, set)]], contrasts)
  omnibus <- own_omnibus(a$omnibus[[paste(m, if (robust == "none") "classical" else "AHT-I")]])
  if (identical(error$call, paste(m, robust, contrasts))) {
    if (error$table == "effects") effects[[error$quantity]][5] <- effects[[error$quantity]][5] + 1e-6 else omnibus[[error$quantity]][2] <- omnibus[[error$quantity]][2] + 1e-6
  }
  list(effects = effects[rev(seq_len(nrow(effects))), ], omnibus = omnibus[c(3, 1, 4, 2), ])
}
check_now <- function(rep) agreement_rows(des, d3$d, a, rep)
g1 <- check_now(1L)
expect("replication 1 makes every comparison, and all agree with sandwich, clubSandwich, and oneway.test()",
       identical(g1$item, agreement_items$item) && all(g1$difference <= agreement_tolerance) && identical(g1$compared, item_counts(3)))
expect("replications 6, 21, and 51 make fewer: without check 2, then without check 3, then none",
       identical(unique(agreement_items$check[check_now(6L)$item]), c("1", "1, current test", "1, M3", "3")) &&
         identical(unique(agreement_items$check[check_now(21L)$item]), c("1", "1, current test", "1, M3")) && nrow(check_now(51L)) == 0L)
planted <- expand.grid(call = c("M1 HC3 control", "M1 HC3 pairwise", "M2 HC3 control", "M2 HC3 pairwise", "M3 none control", "M3 none pairwise", "M1 CR2 pairwise", "M2 CR2 pairwise"),
                       at = seq_len(12), stringsAsFactors = FALSE)
# Check 2 calls clubSandwich, which is slow: the first and the last quantity
# of each table.
planted <- planted[!grepl("CR2", planted$call) | planted$at %in% c(1, 8, 9, 12), ]
seen <- vapply(seq_len(nrow(planted)), function(i) {
  q <- planted$at[i]
  error <<- list(call = planted$call[i], table = if (q <= 8) "effects" else "omnibus", quantity = c(quantities_effects, quantities_omnibus)[q])
  s <- strsplit(planted$call[i], " ")[[1]]
  z <- check_now(if (s[2] == "CR2") 1L else 21L)       # check 2 is made in the first replications only
  hit <- z$item[z$difference > agreement_tolerance]
  length(hit) == 1L && agreement_items$method[hit] == s[1] && agreement_items$table[hit] == error$table && agreement_items$quantity[hit] == error$quantity &&
    grepl(paste0("contrasts = \"", s[3], "\""), agreement_items$against[hit], fixed = TRUE) && (s[2] == "CR2") == grepl("CR2", agreement_items$against[hit], fixed = TRUE)
}, TRUE)
error <- list(call = "", table = "", quantity = "")
expect("an error of 1e-6 in the package's tables, 80 of them planted one at a time, is found, in its own comparison", all(seen))
wrong <- function(name, column, test) {
  b <- a
  b$omnibus[[name]][column, test] <- b$omnibus[[name]][column, test] * (1 + 1e-6)
  z <- agreement_rows(des, d3$d, b, 1L)
  agreement_items[z$item[z$difference > agreement_tolerance], c("check", "method", "quantity")]
}
expect("an error in this script's current test, AHT-G, or Welch-James test is found",
       identical(unname(unlist(wrong("M1 current", "statistic", 2))), c("1, current test", "M1", "statistic")) &&
         identical(unname(unlist(wrong("M2 AHT-G", "df2", 3))), c("2", "M2", "df2")) && identical(unname(unlist(wrong("M2 WJ", "p_value", 4))), c("3", "M2", "p.value")))
quiet_fit <- fit_solomon_glm
fit_solomon_glm <- function(...) { warning("a plain warning"); quiet_fit(...) }
heard <- list()
invisible(withCallingHandlers(check_now(21L), warning = function(w) { heard[[length(heard) + 1L]] <<- w; invokeRestart("muffleWarning") }))
expect("a warning of the package's calls reaches the harness under the checks' own class",
       length(heard) == 6L && all(vapply(heard, inherits, TRUE, agreement_warning_class)) && conditionMessage(heard[[1]]) == "agreement check 1: simpleWarning: a plain warning")
fit_solomon_glm <- quiet_fit

# ---- The preflight (amendment 3, "Stops before any task") -----------------------------------------------------------------------

# Stand-ins again: the package's tables are the direct computation's on the
# preflight's own data, and every agreement comparison has a difference of
# 0. Each error is planted alone, and must fail its own check alone.
two <- fixed_data(2)
package_tables <- local({
  z <- analyze(two$des, two$d$y, two$d$x)
  list(effects = own_effects(two$des, z$contrasts[["M1 HC3"]], "control"),
       omnibus = data.frame(own_omnibus(z$omnibus[["M1 AHT-I"]]), reference = "F", method = "AHT, HC2 (Pustejovsky & Tipton, 2018)", stringsAsFactors = FALSE))
})
kept <- list(fit = fit_solomon_glm, rows = agreement_rows, scenarios = scenarios)
preflight_with <- function(change = identity, robust = c("HC3", "none", "CR2"), item = 0L, k = 4L, difference = 1.01e-8, table = kept$scenarios) {
  fit_solomon_glm <<- function(...) change(package_tables)
  formals(fit_solomon_glm) <<- c(formals(fit_solomon_glm), list(robust = robust))
  agreement_rows <<- function(des, d, a, rep) {
    data.frame(item = agreement_items$item, compared = 1L, difference = ifelse(agreement_items$item == item & des$k == k, difference, 0))
  }
  scenarios <<- table
  on.exit({
    fit_solomon_glm <<- kept$fit
    agreement_rows <<- kept$rows
    scenarios <<- kept$scenarios
  })
  preflight_ngroup()
}
failed_checks <- function(...) which(!preflight_with(...)$passed)
expect("the preflight makes its ten checks, and all pass without an error", {
  x <- preflight_with()
  nrow(x) == 10L && nrow(x) == preflight_checks && all(x$passed) && identical(names(x), c("check", "passed", "detail"))
})
expect("another default of `robust`, another omnibus test, a lost column, and a lost or renamed row or quantity of the effects each fail their check",
       identical(failed_checks(robust = c("none", "HC3")), 1L) && identical(failed_checks(function(x) { x$omnibus$method[4] <- "Wald"; x }), 2L) &&
         identical(failed_checks(function(x) { x$omnibus$reference <- NULL; x }), 3L) && identical(failed_checks(function(x) { x$effects <- x$effects[-1, ]; x }), 4L) &&
         identical(failed_checks(function(x) { x$effects$comparison[1] <- "T9 vs Control"; x }), 4L) && identical(failed_checks(function(x) { x$effects$p.adjusted <- NULL; x }), 4L))
expect("a difference above 1e-8 in any agreement check, with two, three, or four treatments, fails that check, and one of 1e-8 passes", {
  first_item <- match(unique(agreement_items$check), agreement_items$check)
  length(first_item) == 5L && all(vapply(2:4, function(k) identical(vapply(first_item, function(i) failed_checks(item = i, k = k), 0L), 5:9), TRUE)) &&
    !length(failed_checks(item = 1L, difference = 1e-8)) && identical(failed_checks(item = 1L, difference = Inf), 5L)
})
expect("a scenario table without all 136 scenarios fails the last check", identical(failed_checks(table = scenarios[-136, ]), 10L))
expect("the stand-ins are gone", identical(fit_solomon_glm, kept$fit) && identical(agreement_rows, kept$rows) && identical(scenarios, kept$scenarios))

# ---- One replication through the study's own function ---------------------------------------------------------------------------

set.seed(9452011, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
sim_clock$agreement <- 0
z <- replicate_ngroup(one(65L), 51L)
expect("a replication after the 50th stores its 177 rows and no agreement rows",
       identical(names(z$results), c("row", "estimate", "std_error", "p_value", "covered", "df")) && identical(z$results$row, 1:177) && is.null(z$agreement) &&
         identical(sim_clock$agreement, 0) && identical(unname(vapply(z$results, typeof, "")), c("integer", "double", "double", "double", "integer", "double")))
# The checks of replication 50, with a stand-in that takes a tenth of a
# second, on the same data set as before.
set.seed(9452011, kind = "L'Ecuyer-CMRG", normal.kind = "Inversion", sample.kind = "Rejection")
agreement_rows <- function(des, d, a, rep) { Sys.sleep(0.1); data.frame(item = 1L, compared = rep, difference = 0) }
timed <- replicate_ngroup(one(65L), 50L)
agreement_rows <- kept$rows
expect("the 50th replication makes its checks, and their time goes to the agreement clock, which the gate's projection counts once",
       identical(timed$agreement$compared, 50L) && identical(timed$results, z$results) && sim_clock$agreement > 0.05)

# ---- Registration (amendment 2, "Random numbers" and "Run"; amendment 3) ----------------------------------------------------------

expect("the seeds: study 4520117, gate 9451000 (order 9451001), and code tests 9452000", identical(study$seeds, c(study = 4520117L, gate = 9451000L, test = 9452000L)))
expect("a protocol of issue 45, with 5,000 replications in substreams of 500",
       identical(study$key, "ngroup") && identical(study$issue, 45L) && isTRUE(study$protocol) && identical(study$reps_allowed, 5000L) && identical(study$task_size, 500L))
expect("the gate: 100 replications in tasks of 50, R = 5,000 alone, 1,024 workers, 4 hours, 1.3, 2 minutes, no fallback",
       identical(gate_constants[c("reps", "task_size", "ladder", "divisor", "cap_hours", "allowance", "warmup_minutes")],
                 list(reps = 100L, task_size = 50L, ladder = 5000L, divisor = 1024, cap_hours = 4, allowance = 1.3, warmup_minutes = 2)) && is.null(gate_constants$fallback))
expect("the gate's groups are level, treatments, and sizes", identical(gate_constants$group(scenarios[c(1, 65, 113, 129, 133), ]), c("main 2 10", "main 3 10", "A 2 10", "B 2 mai", "C 4 10")))
expect("every scenario has a cost for its replications and for its checks",
       all(vapply(1:136, function(j) is.finite(study$cost(one(j), 500L)) && study$cost(one(j), 500L) > 0 && study$agreement_cost(one(j)) > 0, TRUE)))
expect("the contract accepts the study", identical(sim_check_study(study), study) && file.exists(study$files))
studies <- utils::read.csv(file.path("tools", "sim", "studies.csv"), colClasses = "character")
own_row <- studies[studies$key == study$key, ]
expect("tools/sim/studies.csv: one row, issue 45, a protocol, this script and these pins, and the merge that brought AHT-I (#196)",
       nrow(own_row) == 1L && identical(own_row$issue, "45") && identical(own_row$protocol, "TRUE") && identical(own_row$script, at_file("ngroup-simulation-2.R")) &&
         identical(own_row$pins, at_file("run-pins.csv")) && "903c66c6cd65debfcadd5bc2cc8d0c6205ac09ff" %in% strsplit(own_row$required_ancestors, " ", fixed = TRUE)[[1]])
if (dir.exists(file.path(".github", "workflows"))) {
  options_of <- function(file) {
    z <- grep("options: \\[smoke", readLines(file.path(".github", "workflows", file), warn = FALSE), value = TRUE)
    trimws(strsplit(gsub("^.*\\[|\\].*$", "", z), ",", fixed = TRUE)[[1]])
  }
  expect("the key is among the workflows' study options", study$key %in% options_of("simulation-run.yaml") && study$key %in% options_of("simulation-merge-test.yaml"))
}
pins <- utils::read.csv(at_file("run-pins.csv"), colClasses = "character")
pin <- function(kind, name) pins$value[pins$kind == kind & pins$name == name]
expect("the pins: R 4.6.1 with its library's checksum, the dated snapshot, the reference BLAS, clubSandwich 0.7.0, sandwich 3.1-3",
       identical(pin("r", "version"), "4.6.1") && nchar(pin("r", "libR_sha256")) == 64L && grepl("/2026-10-30$", pin("repos", "snapshot")) &&
         identical(pin("libraries", "blas"), "reference") && identical(pin("package", "clubSandwich"), "0.7.0") && identical(pin("package", "sandwich"), "3.1-3"))
imports <- trimws(sub("[(].*$", "", strsplit(read.dcf("DESCRIPTION", fields = "Imports")[1, 1], ",")[[1]]))
# The packages that come with R have its version.
with_r <- rownames(utils::installed.packages(priority = "base"))
expect("every package that solomonR imports is pinned, but for those that come with R, and pkgload",
       setequal(c(setdiff(imports, with_r), "pkgload"), pins$name[pins$kind == "package"]))

cat(sprintf("%d tests, %d failed\n", n_tests, length(test_failures)))
if (length(test_failures)) {
  cat(paste0("  FAILED: ", test_failures), sep = "\n")
  quit(save = "no", status = 1L)
}
