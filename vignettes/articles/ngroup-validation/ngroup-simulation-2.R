# Second simulation study for issue #45: the omnibus tests, the contrasts,
# and the pretest effects of Solomon designs with several treatments, with
# the small-sample omnibus test that fit_solomon_glm() now gives.
#
# Protocol (ADEMP; Morris et al., 2019), posted on issue #45 before any run:
# - the protocol,
#   https://github.com/JUhalt/solomonR/issues/45#issuecomment-5950791880
# - amendment 2, which fixes the tests, the scenarios, and the rules of this
#   study, https://github.com/JUhalt/solomonR/issues/45#issuecomment-6077905092
# - amendment 3 (the platform and the timing gate), posted before the gate.
# Where this script and the posted texts differ, the posted texts win. The
# readings that the scripts had to make are marked "[Reading]" where they
# are made and are listed in the study's pull request.
#
# The first study's script is ngroup-simulation.R; its data-generating
# mechanism and the numbers of its 112 scenarios are kept here.
#
# Run it through the simulation harness (tools/sim; issue #117), from the
# root of a checkout of the pinned commit, for example a code-testing run:
#
#   Rscript tools/sim/run-local.R --study ngroup --purpose test --reps 2 --out <empty folder>
#
# or on GitHub Actions with the workflow simulation-run (study "ngroup");
# see tools/sim/README.md. The harness writes the plan (one task per scenario
# and block of 500 replications, with its L'Ecuyer-CMRG substream; L'Ecuyer
# et al., 2002), runs the preflight before any task (study$preflight), runs
# the tasks, checks and merges them, and only then calls the summary in
# ngroup-summarize-2.R. A code-testing run or the timing gate writes
# agreement.csv and run-information.csv only, and computes no performance
# measure and no decision.
#
# Smoke mode (issue #140): with SOLOMONR_SMOKE_DIR set, the contract plans,
# runs, and summarizes the scenarios in `smoke_scenarios` in that folder, in
# this process, with SOLOMONR_SMOKE_REPS replications (default 2), the
# code-testing base seed, the preflight, and every agreement check; it stops
# if an agreement check fails. tools/check-validation-scripts.R runs it.
#
# ADEMP in brief (the posted texts have the details):
# - Aims: whether the joint model of fit_solomon_glm(control = ), with the
#   small-sample omnibus test, controls the error of its omnibus tests and
#   of its Holm (1979) families, and gives unbiased contrasts and pretest
#   effects with nominal coverage; and which of two candidate omnibus tests
#   ships.
# - Data: 136 scenarios. The main grid, 1 to 112, is the first study's and
#   is the only part that is judged. Levels A (113 to 128, a control group
#   less variable than the treatments), B (129 to 132, the larger spread in
#   the smallest group), and C (133 to 136, four treatments) are described.
# - Estimands: four contrasts of every pair of conditions, the pretest
#   effects among controls, among each treatment's participants, and
#   averaged over the conditions, and four omnibus hypotheses.
# - Methods: M1, with the pretest adjustment, and M2, without it, each with
#   the HC3 contrasts and the BM contrasts, and with the current omnibus
#   test, AHT-I, and AHT-G; the Welch-James test in M2; and M3, M2 with the
#   conventional covariance.
# - Performance: Type I error, familywise error, coverage, bias, empirical
#   and model standard errors, power, and degrees of freedom, each with its
#   Monte Carlo standard error; rules 1 to 3 (ngroup-summarize-2.R).
#
# References (APA 7):
# Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard errors
#   for linear regression with multi-stage samples. Survey Methodology,
#   28(2), 169-181.
# Holm, S. (1979). A simple sequentially rejective multiple test procedure.
#   Scandinavian Journal of Statistics, 6(2), 65-70.
#   https://www.jstor.org/stable/4615733
# Johansen, S. (1980). The Welch-James approximation to the distribution of
#   the residual sum of squares in a weighted linear regression. Biometrika,
#   67(1), 85-92. https://doi.org/10.1093/biomet/67.1.85
# L'Ecuyer, P., Simard, R., Chen, E. J., & Kelton, W. D. (2002). An
#   object-oriented random-number package with many long streams and
#   substreams. Operations Research, 50(6), 1073-1075.
#   https://doi.org/10.1287/opre.50.6.1073.358
# MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
#   covariance matrix estimators with improved finite sample properties.
#   Journal of Econometrics, 29(3), 305-325.
#   https://doi.org/10.1016/0304-4076(85)90158-7
# Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness
#   of transfer interventions using Solomon four-group designs. Education
#   Sciences, 10(4), Article 92. https://doi.org/10.3390/educsci10040092
# Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
#   studies to evaluate statistical methods. Statistics in Medicine, 38(11),
#   2074-2102. https://doi.org/10.1002/sim.8086
# Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
#   cluster-robust variance estimation and hypothesis testing in fixed
#   effects models. Journal of Business & Economic Statistics, 36(4),
#   672-683. https://doi.org/10.1080/07350015.2016.1247004
# Satterthwaite, F. E. (1946). An approximate distribution of estimates of
#   variance components. Biometrics Bulletin, 2(6), 110-114.
#   https://doi.org/10.2307/3002019
# Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation. The
#   American Statistician, 56(1), 29-38.
#   https://doi.org/10.1198/000313002753631330
# Villacorta, P. J. (2017). The welchADF package for robust hypothesis
#   testing in unbalanced multivariate mixed models with heteroscedastic and
#   non-normal data. The R Journal, 9(2), 309-328.
#   https://doi.org/10.32614/RJ-2017-049
# Zhang, J.-T. (2013). Tests of linear hypotheses in the ANOVA under
#   heteroscedasticity. International Journal of Advanced Statistics and
#   Probability, 1(2), 9-24. https://doi.org/10.14419/ijasp.v1i2.908

source(file.path("tools", "sim", "contract.R"))

ng_dir <- file.path("vignettes", "articles", "ngroup-validation")

# ---- Constants of the protocol -------------------------------------------------------

alpha <- 0.05                  # the level of every test and family, and of 95% intervals
study_task_size <- 500L        # the substreams of the protocol
check1_reps <- 50L             # agreement check 1: the first 50 replications
check3_reps <- 20L             # agreement check 3: the first 20 replications

# The four contrasts between two conditions, the three pretest effects, and
# the four omnibus tests, with the package's labels. The omnibus test in
# place t compares every treatment with the control on the contrast in
# place t.
contrasts_treatment <- c("ATE (avg over pretest)", "Pretest x Treatment", "Treatment | pretested",
                         "Treatment | unpretested")
contrasts_pretest <- c("Pretest effect | control", "Pretest effect | treated", "Pretest main effect")
tests_omnibus <- c("Condition (avg over pretest)", "Pretest x Condition", "Condition | pretested",
                   "Condition | unpretested")

# ---- Scenarios -----------------------------------------------------------------------

# The effects of the protocol, in points (the SD is 10): the pretest effect,
# each treatment's effect, and its sensitization.
effects_list <- list(
  S0 = list(pre = 0, delta = function(k) rep(0, k), sens = function(k) rep(0, k)),
  S1 = list(pre = 5, delta = function(k) rep(0, k), sens = function(k) rep(0, k)),
  S2 = list(pre = 0, delta = function(k) rep(5, k), sens = function(k) rep(0, k)),
  S3 = list(pre = 0, delta = function(k) c(5, rep(0, k - 1)), sens = function(k) c(5, rep(0, k - 1)))
)

# The scenario table, in the order that fixes the scenarios' streams: the
# main grid as ngroup-simulation.R numbers it (1 to 112), then levels A, B,
# and C of amendment 2. Within a level the slowest factor comes first:
# treatments, group size, h, and rho in level A; h, then rho, in levels B
# and C. Amendment 2 fixes the order of the levels and not the order within
# one; amendment 3, item 5, states this one. `spread` names the groups whose
# residual SD is `h` times the others' (spread_of()); "unequal" is the first
# study's name for the first treatment's groups.
build_scenarios <- function() {
  main <- do.call(rbind, lapply(2:3, function(k) {
    expand.grid(k = k, n = c("10", "25", "50", if (k == 2) "mai"), rho = c(0.3, 0.7),
                spread = c("equal", "unequal"), effects = names(effects_list), stringsAsFactors = FALSE)
  }))
  main$level <- "main"
  main$h <- ifelse(main$spread == "equal", 1, 1.5)
  A <- expand.grid(rho = c(0.3, 0.7), h = c(2, 4), n = c("10", "25"), k = 2:3, stringsAsFactors = FALSE)
  A$level <- "A"
  A$spread <- "every treatment"
  B <- expand.grid(rho = c(0.3, 0.7), h = c(2, 4), n = "mai", k = 2L, stringsAsFactors = FALSE)
  B$level <- "B"
  B$spread <- "second treatment"
  C <- expand.grid(rho = c(0.3, 0.7), h = c(1, 1.5), n = "10", k = 4L, stringsAsFactors = FALSE)
  C$level <- "C"
  C$spread <- ifelse(C$h == 1, "equal", "unequal")
  A$effects <- B$effects <- C$effects <- "S0"
  cols <- c("level", "k", "n", "rho", "spread", "h", "effects")
  sc <- rbind(main[cols], A[cols], B[cols], C[cols])
  sc$k <- as.integer(sc$k)
  rownames(sc) <- NULL
  data.frame(scenario = seq_len(nrow(sc)), sc, stringsAsFactors = FALSE)
}
scenarios <- build_scenarios()
level_counts <- c(main = 112L, A = 16L, B = 4L, C = 4L)
if (nrow(scenarios) != 136L ||
    !identical(as.integer(table(factor(scenarios$level, names(level_counts)))), unname(level_counts))) {
  stop("The scenario table does not have the protocol's 112 scenarios and 24 supplementary ones.", call. = FALSE)
}
# The first scenario of the main grid with two treatments and with three,
# and the first of each supplementary level (so each number of treatments
# and each level).
smoke_scenarios <- c(1L, 65L, 113L, 129L, 133L)

# ---- Designs -------------------------------------------------------------------------

# Group sizes in the order pretested treatments, pretested control,
# unpretested treatments, unpretested control, as in the first study. "mai"
# are the posttest counts of Mai et al. (2020).
cell_sizes <- function(k, n) {
  if (n == "mai") return(c(24L, 23L, 27L, 22L, 15L, 22L))
  rep(as.integer(n), 2L * (k + 1L))
}

# The pairs of conditions in the package's order: each treatment against the
# control (condition 0), then each pair of treatments.
pairs_of <- function(k) c(lapply(seq_len(k), function(j) c(j, 0L)), utils::combn(seq_len(k), 2, simplify = FALSE))
condition_name <- function(j) ifelse(j == 0, "Control", paste0("T", j))
pair_names <- function(k) vapply(pairs_of(k), function(p) paste(condition_name(p), collapse = " vs "), "")

# The rows of one covariance set's contrasts, for k treatments: the four
# contrasts of every pair of conditions, then the pretest effects. `a` and
# `b` are the pair's conditions, and `a` the condition of a pretest effect.
contrast_rows <- function(k) {
  p <- do.call(rbind, pairs_of(k))
  np <- nrow(p)
  rbind(
    data.frame(kind = "treatment", contrast = rep(contrasts_treatment, each = np), comparison = rep(pair_names(k), 4L),
               a = rep(p[, 1], 4L), b = rep(p[, 2], 4L), stringsAsFactors = FALSE),
    data.frame(kind = "pretest", contrast = contrasts_pretest[c(1L, rep(2L, k), 3L)],
               comparison = c("Control", condition_name(seq_len(k)), "All conditions"),
               a = c(0L, seq_len(k), NA), b = NA_integer_, stringsAsFactors = FALSE))
}

# The weights of those rows on the coefficients: the intercept, a treatment
# indicator for each treatment, pretested, with `adjusted` the pretest, and
# the products of treatment and pretested. The rows of an omnibus hypothesis
# are the k comparisons with the control on its contrast.
contrast_matrix <- function(rows, k, adjusted) {
  main <- 1L + seq_len(k)
  pretested <- k + 2L
  product <- pretested + adjusted + seq_len(k)
  L <- matrix(0, nrow(rows), 2L * (k + 1L) + adjusted)
  for (i in seq_len(nrow(rows))) {
    if (rows$kind[i] == "treatment") {
      w <- switch(match(rows$contrast[i], contrasts_treatment), c(1, 0.5), c(0, 1), c(1, 1), c(1, 0))
      for (side in 1:2) {
        j <- if (side == 1L) rows$a[i] else rows$b[i]
        if (j > 0L) {
          sign <- if (side == 1L) 1 else -1
          L[i, main[j]] <- L[i, main[j]] + sign * w[1]
          L[i, product[j]] <- L[i, product[j]] + sign * w[2]
        }
      }
    } else {
      L[i, pretested] <- 1
      if (is.na(rows$a[i])) L[i, product] <- 1 / (k + 1) else if (rows$a[i] > 0L) L[i, product[rows$a[i]]] <- 1
    }
  }
  L
}

# The four omnibus hypotheses on the group means of M2, one row for each
# treatment against the control, the groups in the order of cell_sizes().
group_hypotheses <- function(k) {
  each <- cbind(diag(k), -1)                      # treatments 1 to k, then the control
  list(cbind(each, each) / 2, cbind(each, -each), cbind(each, 0 * each), cbind(0 * each, each))
}

# What does not change within a scenario's design, for k treatments and the
# sizes n.
design_of <- function(k, n) {
  sizes <- cell_sizes(k, n)
  group <- rep(seq_along(sizes), times = sizes)
  condition <- rep(c(seq_len(k), 0L), 2L)[group]
  pretested <- rep(c(1, 0), each = k + 1L)[group]
  rows <- contrast_rows(k)
  list(k = k, sizes = sizes, N = sum(sizes), group = group, condition = condition, pretested = pretested,
       treatment = vapply(seq_len(k), function(j) as.numeric(condition == j), numeric(sum(sizes))),
       label = condition_name(condition), rows = rows,
       omnibus = lapply(seq_along(tests_omnibus), function(t) {
         which(rows$kind == "treatment" & rows$contrast == contrasts_treatment[t] & rows$b == 0L)
       }),
       L = list(M1 = contrast_matrix(rows, k, TRUE), M2 = contrast_matrix(rows, k, FALSE)),
       L_group = group_hypotheses(k))
}
design_key <- function(k, n) paste(k, n)
designs <- local({
  cells <- unique(scenarios[c("k", "n")])
  stats::setNames(lapply(seq_len(nrow(cells)), function(i) design_of(cells$k[i], cells$n[i])),
                  design_key(cells$k, cells$n))
})

# ---- What a replication stores -------------------------------------------------------

# One row for each contrast of each fit and covariance set, and for each
# omnibus test of each fit. `method` is the fit and `test` the covariance
# set of a contrast ("HC3", "BM", "conventional") or the omnibus test
# ("current", "AHT-I", "AHT-G", "WJ", "classical"). The tasks store the
# row's number only.
build_layout <- function(k) {
  rows <- contrast_rows(k)
  sets <- list(c("M1", "HC3"), c("M1", "BM"), c("M2", "HC3"), c("M2", "BM"), c("M3", "conventional"))
  contrasts <- do.call(rbind, lapply(sets, function(x) data.frame(method = x[1], test = x[2], rows, stringsAsFactors = FALSE)))
  tests <- list(M1 = c("current", "AHT-I", "AHT-G"), M2 = c("current", "AHT-I", "AHT-G", "WJ"), M3 = "classical")
  omnibus <- do.call(rbind, lapply(names(tests), function(m) {
    data.frame(method = m, test = rep(tests[[m]], each = 4L), kind = "omnibus", contrast = rep(tests_omnibus, length(tests[[m]])),
               comparison = "All treatments vs Control", a = NA_integer_, b = NA_integer_, stringsAsFactors = FALSE)
  }))
  out <- rbind(contrasts, omnibus)
  data.frame(row = seq_len(nrow(out)), out, stringsAsFactors = FALSE)
}
layouts <- stats::setNames(lapply(2:4, build_layout), 2:4)
layout_of <- function(s) layouts[[as.character(s$k)]]
rows_per_rep <- function(s) nrow(layout_of(s))

# ---- Data and true values ----------------------------------------------------------------

# The residual SD of each condition's groups, relative to an SD of 1: the
# control first, then treatments 1 to k.
spread_of <- function(s) {
  h <- rep(1, s$k + 1L)
  who <- switch(s$spread, "equal" = integer(), "unequal" = 1L, "second treatment" = 2L,
                "every treatment" = seq_len(s$k), stop("Unknown spread: ", s$spread, call. = FALSE))
  h[who + 1L] <- s$h
  h
}

# One data set (protocol, "Data-generating mechanisms"): N standard normal
# draws of x, then N of the residual, in the order of the design's rows, as
# in ngroup-simulation.R. The pretest is drawn for everyone and used for the
# pretested participants only.
simulate_data <- function(des, s) {
  e <- effects_list[[s$effects]]
  j <- des$condition + 1L
  delta <- c(0, e$delta(s$k))[j]
  sens <- c(0, e$sens(s$k))[j]
  x <- stats::rnorm(des$N)
  u <- stats::rnorm(des$N)
  y <- 50 + e$pre * des$pretested + delta + sens * des$pretested +
    10 * (s$rho * x + sqrt(1 - s$rho^2) * spread_of(s)[j] * u)
  list(y = y, x = 50 + 10 * x)
}

# The true value of every contrast row (protocol, "Estimands"; amendment 2,
# "Estimands").
true_values <- function(s, rows = designs[[design_key(s$k, s$n)]]$rows) {
  e <- effects_list[[s$effects]]
  delta <- c(0, e$delta(s$k))
  sens <- c(0, e$sens(s$k))
  vapply(seq_len(nrow(rows)), function(i) {
    a <- rows$a[i] + 1L
    if (rows$kind[i] == "pretest") return(e$pre + if (is.na(a)) sum(sens) / (s$k + 1) else sens[a])
    d <- delta[a] - delta[rows$b[i] + 1L]
    dd <- sens[a] - sens[rows$b[i] + 1L]
    switch(match(rows$contrast[i], contrasts_treatment), d + dd / 2, dd, d + dd, d)
  }, 0)
}
truths <- lapply(seq_len(nrow(scenarios)), function(i) true_values(scenarios[i, ]))

# ---- The methods, computed directly (amendment 2, "Methods") ------------------------------

# The names are amendment 2's. "Current" is the omnibus test that the
# package gave when amendment 2 was posted, the HC3 Wald statistic over k on
# F(k, N - p); since #196 the package gives AHT-I.
#
# Every method is computed here from its formula, without the package. The
# package computes AHT-I in a closed form without an N x N matrix; here it
# is the double sum of Pustejovsky and Tipton's (2018) Equations 10, 12, and
# 13, so that agreement check 1 compares two computations.

# The least-squares fit: with `adjusted`, the pretest enters centered at the
# mean pretest of the pretested participants, and is 0 for the others.
direct_fit <- function(des, y, x, adjusted) {
  P <- des$pretested
  center <- if (adjusted) mean(x[P == 1])
  X <- cbind(1, des$treatment, P, if (adjusted) P * (x - center), des$treatment * P)
  XtXi <- solve(crossprod(X))
  XB <- X %*% XtXi
  b <- drop(crossprod(XB, y))
  H <- tcrossprod(XB, X)
  L <- des$L[[if (adjusted) "M1" else "M2"]]
  f <- list(X = X, XB = XB, e = y - drop(X %*% b), H = H, h = diag(H), L = L, C = tcrossprod(XB, L),
            estimate = drop(L %*% b), df = des$N - ncol(X), center = NULL)
  # The variance of the mean pretest enters the pretest effects of M1
  # (Stefanski & Boos, 2002): a pretest effect moves by the pretest's slope
  # for each point that the mean moves. `slope` is that movement for each
  # contrast (0 for the contrasts between conditions).
  if (adjusted) {
    f$center <- list(slope = L[, des$k + 2L] * b[des$k + 3L], deviation = P * (x - center), n = sum(P))
  }
  f
}

# The tests of the contrasts from their estimates, standard errors, and
# degrees of freedom.
t_tests <- function(estimate, std_error, df) {
  statistic <- estimate / std_error
  half <- stats::qt(1 - alpha / 2, df) * std_error
  data.frame(estimate = estimate, std_error = std_error, statistic = statistic, df = df,
             p_value = 2 * stats::pt(-abs(statistic), df), conf_low = estimate - half, conf_high = estimate + half)
}

# HC3 standard errors (MacKinnon & White, 1985) with the residual degrees of
# freedom. Each participant's influence on a pretest effect of M1 is the sum
# of the influence on the contrast and that on the mean pretest.
hc3_contrasts <- function(f) {
  influence <- f$C * (f$e / (1 - f$h))
  if (!is.null(f$center)) influence <- influence + outer(f$center$deviation / (f$center$n - 1), f$center$slope)
  t_tests(f$estimate, sqrt(colSums(influence^2)), rep(f$df, length(f$estimate)))
}

# HC2 standard errors (MacKinnon & White, 1985) with the degrees of freedom
# of Bell and McCaffrey (2002): eta of AHT-I for one constraint,
# 1 / sum_ij (a_i a_j m_ij)^2. The pretest effects of M1 add the variance of
# the mean pretest, s^2/n with n - 1 degrees of freedom, combined with the
# contrast's by Satterthwaite's (1946) formula, and the covariance of the
# two, with the factor N/(N - 1) of the package's CR2 fits.
bm_contrasts <- function(f, M2) {
  variance <- colSums(f$C^2 * (f$e^2 / (1 - f$h)))
  a2 <- f$C^2 / (1 - f$h)
  a2 <- a2 / rep(colSums(f$C^2), each = nrow(a2))
  df <- 1 / colSums(a2 * (M2 %*% a2))
  if (!is.null(f$center)) {
    i <- which(f$center$slope != 0)
    n <- f$center$n
    N <- length(f$e)
    slope <- f$center$slope[i]
    cross <- N / (N - 1) * colSums(f$C[, i, drop = FALSE] * (f$e * f$center$deviation / n))
    of_contrast <- variance[i] + 2 * slope * cross
    of_mean <- slope^2 * sum(f$center$deviation^2) / (n - 1) / n
    kept <- pmax(of_contrast, 0)
    variance[i] <- of_contrast + of_mean
    df[i] <- (kept + of_mean)^2 / (kept^2 / df[i] + of_mean^2 / (n - 1))
  }
  t_tests(f$estimate, sqrt(variance), df)
}

# An F test: the statistic, the two degrees of freedom, and the p-value.
f_test <- function(statistic, df1, df2) {
  c(statistic = statistic, df1 = df1, df2 = df2, p_value = stats::pf(statistic, df1, df2, lower.tail = FALSE))
}
wald <- function(estimate, V) drop(crossprod(estimate, solve(V, estimate)))

# The approximate Hotelling T-squared test (Pustejovsky & Tipton, 2018, Eqs.
# 10, 12, and 13) for clusters of one participant. `C` has a row c_i for
# each participant and a column for each constraint; the covariance matrix is
# sum_i c_i c_i' `weight`_i, G = sum_i c_i c_i' `phi`_i, a_i = G^(-1/2) c_i
# `scale`_i, and `M2` holds the squared elements of (I - H) Phi (I - H).
aht_test <- function(estimate, C, weight, phi, scale, M2) {
  q <- length(estimate)
  G <- eigen(crossprod(C * phi, C), symmetric = TRUE)
  root <- G$vectors %*% (t(G$vectors) / sqrt(G$values))
  A <- (C * scale) %*% root
  eta <- q * (q + 1) / (2 * sum(tcrossprod(A)^2 * M2))
  Q <- wald(estimate, crossprod(C * weight, C))
  f_test(Q * (eta - q + 1) / (eta * q), q, eta - q + 1)
}

# The four AHT-I tests: the identity working model.
aht_i <- function(f, des, M2) {
  vapply(des$omnibus, function(i) {
    aht_test(f$estimate[i], f$C[, i, drop = FALSE], f$e^2 / (1 - f$h), rep(1, des$N), 1 / sqrt(1 - f$h), M2)
  }, numeric(4L))
}

# The four AHT-G tests: the working variance of every participant in a group
# is the group's mean of e_i^2/(1 - h_i), and the covariance matrix is the
# CR2 estimator for that working model. M* = (I - H) Phi (I - H) is written
# out as Phi - H Phi - Phi H + H Phi H, with H Phi H = X (X'X)^(-1) (X' Phi X)
# (X'X)^(-1) X', so that no product of two N x N matrices is needed.
aht_g <- function(f, des) {
  phi <- (rowsum(f$e^2 / (1 - f$h), des$group)[, 1] / des$sizes)[des$group]
  HP <- f$H * rep(phi, each = des$N)
  M <- tcrossprod(f$XB %*% crossprod(f$X * phi, f$X), f$XB) - HP - t(HP)
  diag(M) <- diag(M) + phi
  m <- diag(M)
  M2 <- M^2
  list(tests = vapply(des$omnibus, function(i) {
    aht_test(f$estimate[i], f$C[, i, drop = FALSE], f$e^2 * phi / m, phi, sqrt(phi / m), M2)
  }, numeric(4L)), phi = phi)
}

# The Welch-James test (Johansen, 1980, as Villacorta, 2017, Eq. 5, gives it
# for one outcome), on the group means of M2.
welch_james <- function(des, y) {
  n <- des$sizes
  m <- rowsum(y, des$group)[, 1] / n
  v <- rowsum((y - m[des$group])^2, des$group)[, 1] / (n - 1) / n
  vapply(des$L_group, function(L) {
    q <- nrow(L)
    V <- tcrossprod(L * rep(v, each = q), L)
    delta <- v * colSums(L * solve(V, L))
    A <- sum(delta^2 / (n - 1))
    f_test(wald(drop(L %*% m), V) / (q + 2 * A - 6 * A / (q + 2)), q, q * (q + 2) / (3 * A))
  }, numeric(4L))
}

# The Wald statistic over the number of constraints on F(k, N - p): the
# current test, from the HC3 covariance, and the classical F test of M3.
wald_f <- function(f, des, covariance) {
  vapply(des$omnibus, function(i) f_test(wald(f$estimate[i], covariance(i)) / des$k, des$k, f$df), numeric(4L))
}

# Every method on one data set. `contrasts` holds the tests of the contrasts
# and `omnibus` those of the four hypotheses (one column each) by fit and
# set, in the order of the layout.
analyze <- function(des, y, x) {
  contrasts <- omnibus <- list()
  phi <- list()
  for (m in c("M1", "M2")) {
    f <- direct_fit(des, y, x, adjusted = m == "M1")
    M2 <- -f$H
    diag(M2) <- diag(M2) + 1
    M2 <- M2^2
    contrasts[[paste(m, "HC3")]] <- hc3_contrasts(f)
    contrasts[[paste(m, "BM")]] <- bm_contrasts(f, M2)
    hc3 <- f$C * (f$e / (1 - f$h))
    omnibus[[paste(m, "current")]] <- wald_f(f, des, function(i) crossprod(hc3[, i, drop = FALSE]))
    omnibus[[paste(m, "AHT-I")]] <- aht_i(f, des, M2)
    g <- aht_g(f, des)
    omnibus[[paste(m, "AHT-G")]] <- g$tests
    phi[[m]] <- g$phi
  }
  omnibus[["M2 WJ"]] <- welch_james(des, y)
  # M3: the fit of M2 with the conventional covariance.
  s2 <- sum(f$e^2) / f$df
  contrasts[["M3 conventional"]] <- t_tests(f$estimate, sqrt(s2 * colSums(f$C^2)), rep(f$df, length(f$estimate)))
  omnibus[["M3 classical"]] <- wald_f(f, des, function(i) s2 * crossprod(f$C[, i, drop = FALSE]))
  list(contrasts = contrasts, omnibus = omnibus, phi = phi)
}

# ---- One replication ---------------------------------------------------------------------

# The rows of a replication: for a contrast its estimate, standard error,
# p-value, whether its 95% interval holds the true value, and its degrees of
# freedom; for an omnibus test the F statistic (`estimate`), the p-value, and
# the denominator degrees of freedom. A value that is not finite stops the
# task (amendment 2, "Failures"): it is reported and never dropped.
result_rows <- function(a, layout, truth) {
  contrasts <- do.call(rbind, unname(a$contrasts))
  omnibus <- do.call(cbind, unname(a$omnibus))
  sets <- length(a$contrasts)
  out <- data.frame(
    row = layout$row,
    estimate = c(contrasts$estimate, omnibus["statistic", ]),
    std_error = c(contrasts$std_error, rep(NA_real_, ncol(omnibus))),
    p_value = c(contrasts$p_value, omnibus["p_value", ]),
    covered = c(as.integer(contrasts$conf_low <= rep(truth, sets) & rep(truth, sets) <= contrasts$conf_high),
                rep(NA_integer_, ncol(omnibus))),
    df = c(contrasts$df, omnibus["df2", ]))
  omni <- layout$kind == "omnibus"
  bad <- !is.finite(out$estimate) | !is.finite(out$p_value) | !is.finite(out$df) |
    (!omni & (!is.finite(out$std_error) | is.na(out$covered)))
  if (any(bad)) {
    x <- layout[which(bad)[1L], ]
    stop(sum(bad), " statistics are not finite, the first: ", paste(x$method, x$test, x$contrast, x$comparison), ".", call. = FALSE)
  }
  out
}

replicate_ngroup <- function(s, rep) {
  des <- designs[[design_key(s$k, s$n)]]
  d <- simulate_data(des, s)
  a <- analyze(des, d$y, d$x)
  results <- result_rows(a, layout_of(s), truths[[s$scenario]])
  agreement <- if (rep <= check1_reps) sim_time_agreement(agreement_rows(des, d, a, rep))
  list(results = results, agreement = agreement)
}

# ---- Agreement checks (amendment 2, "Agreement checks") -------------------------------------

quantities_effects <- c("estimate", "std.error", "statistic", "df", "p.value", "conf.low", "conf.high", "p.adjusted")
quantities_omnibus <- c("statistic", "df1", "df2", "p.value")

# Every comparison that a replication may make. Checks 1 to 3 are those of
# amendment 2. [Reading] Amendment 2 also says that "every method is
# computed directly and checked against the package and against
# clubSandwich", but its three checks leave out two methods: the current
# omnibus test, which the package no longer gives, and M3. So check 1's
# replications also compare the current test with one built on
# sandwich::vcovHC(), and M3 with fit_solomon_glm(robust = "none")
# ("1, current test" and "1, M3"). Check 3 names only the conditional tests
# of WJ, a benchmark that is never judged; the unit tests compute all four of
# its tests by hand.
glm_label <- function(pairs, robust = NULL) {
  paste0("fit_solomon_glm(", if (!is.null(robust)) paste0("robust = \"", robust, "\", "), "contrasts = \"", pairs, "\")")
}
hc3_label <- "sandwich::vcovHC(type = \"HC3\")"
htz_label <- "clubSandwich::Wald_test(test = \"HTZ\") with a target"
welch_label <- "stats::oneway.test(var.equal = FALSE)"
agreement_items <- local({
  block <- function(check, method, against, tables) {
    data.frame(check = check, method = method, against = against, table = rep(names(tables), lengths(tables)),
               quantity = unlist(tables, use.names = FALSE), stringsAsFactors = FALSE)
  }
  both <- list(effects = quantities_effects, omnibus = quantities_omnibus)
  over <- function(x, f) do.call(rbind, lapply(x, f))
  fits <- c("M1", "M2")
  pairs <- c("control", "pairwise")
  items <- rbind(
    over(fits, function(m) over(pairs, function(x) block("1", m, glm_label(x), both))),
    over(fits, function(m) block("1, current test", m, hc3_label, list(omnibus = c("statistic", "p.value")))),
    over(pairs, function(x) block("1, M3", "M3", glm_label(x, "none"), both)),
    over(fits, function(m) rbind(block("2", m, glm_label("pairwise", "CR2"), both),
                                 block("2", m, htz_label, list(omnibus = quantities_omnibus)))),
    block("3", "M2", welch_label, list(omnibus = quantities_omnibus)))
  data.frame(item = seq_len(nrow(items)), items, stringsAsFactors = FALSE)
})

# The replications of each check: the first 50; the first 5, or the first 2
# with more than 200 participants (50 per group); and the first 20.
check2_reps <- function(N) if (N <= 200) 5L else 2L
item_reps <- function(N) {
  ifelse(agreement_items$check == "2", check2_reps(N), ifelse(agreement_items$check == "3", check3_reps, check1_reps))
}

# The package's warnings in the checks' own calls reach the harness under
# their own class, so that the summary can tell them from a warning of the
# methods.
agreement_warning_class <- "ngroup_agreement_warning"
package_call <- function(check, expr) {
  withCallingHandlers(expr, warning = function(w) {
    warning(structure(class = c(agreement_warning_class, "warning", "condition"),
                      list(message = paste0("agreement check ", check, ": ", class(w)[1L], ": ", conditionMessage(w)), call = NULL)))
    invokeRestart("muffleWarning")
  })
}

# The largest absolute difference of two sets of numbers; infinite when one
# has a missing or infinite value, or when their lengths differ.
largest_difference <- function(a, b) {
  if (is.null(a) || !is.numeric(a) || length(a) != length(b) || !length(a)) return(Inf)
  d <- abs(a - b)
  if (all(is.finite(d))) max(d) else Inf
}

# A table of the package against the direct computation, rows matched by
# their labels and columns by their names. A row that is in one of the two
# only gives an infinite difference for every quantity.
compare_tables <- function(package, own, key, quantities) {
  id <- function(x) do.call(paste, c(unname(as.list(x[key])), sep = "\r"))
  a <- if (all(key %in% names(package))) id(package) else character()
  b <- id(own)
  same <- !anyDuplicated(a) && setequal(a, b)
  vapply(quantities, function(q) if (same) largest_difference(package[[q]][match(b, a)], own[[q]]) else Inf, 0)
}

# The direct computation of one covariance set as the package tabulates it:
# the pairs that `pairs` names, with Holm's (1979) adjustment within each of
# the four contrasts, the pretest effects of the treatments adjusted over the
# treatments, and the other two pretest effects as they are.
own_effects <- function(des, tests, pairs) {
  rows <- des$rows
  keep <- rows$kind == "pretest" | pairs == "pairwise" | rows$b %in% 0L
  out <- data.frame(contrast = rows$contrast, comparison = rows$comparison, estimate = tests$estimate, std.error = tests$std_error,
                    statistic = tests$statistic, df = tests$df, p.value = tests$p_value, conf.low = tests$conf_low,
                    conf.high = tests$conf_high, stringsAsFactors = FALSE)[keep, ]
  out$p.adjusted <- stats::ave(out$p.value, out$contrast, FUN = function(p) stats::p.adjust(p, "holm"))
  out
}
own_omnibus <- function(tests, which = seq_along(tests_omnibus)) {
  data.frame(test = tests_omnibus[which], statistic = tests["statistic", which], df1 = tests["df1", which],
             df2 = tests["df2", which], p.value = tests["p_value", which], stringsAsFactors = FALSE)
}

# The comparisons of one replication: for each, the number of values
# compared and the largest absolute difference.
agreement_rows <- function(des, d, a, rep) {
  use <- item_reps(des$N) >= rep
  out <- rep_len(NA_real_, nrow(agreement_items))
  counted <- integer(nrow(agreement_items))
  put <- function(check, method, against, table, differences, n) {
    i <- which(agreement_items$check == check & agreement_items$method == method & agreement_items$table == table &
                 agreement_items$against == against)
    if (length(i) != length(differences)) stop("The comparisons of check ", check, " are not those of agreement_items.", call. = FALSE)
    out[i] <<- differences
    counted[i] <<- as.integer(n)
  }
  y_pre <- ifelse(des$pretested == 1, d$x, NA)
  id <- seq_len(des$N)
  glm_fit <- function(check, method, robust, pairs) {
    package_call(check, fit_solomon_glm(
      y_post = d$y, treat = des$label, pretested = des$pretested, y_pre = if (method == "M1") y_pre,
      control = "Control", robust = robust, contrasts = pairs, cluster = if (robust == "CR2") id))
  }
  against_glm <- function(check, method, robust, pairs, against, effects, omnibus) {
    fit <- glm_fit(check, method, robust, pairs)
    own <- own_effects(des, effects, pairs)
    put(check, method, against, "effects", compare_tables(fit$effects, own, c("contrast", "comparison"), quantities_effects), nrow(own))
    put(check, method, against, "omnibus", compare_tables(fit$omnibus, own_omnibus(omnibus), "test", quantities_omnibus), 4L)
  }
  # The least-squares fit of base R, on this script's model matrix.
  lm_fit <- function(method) {
    X <- direct_fit(des, d$y, d$x, method == "M1")$X
    colnames(X) <- paste0("b", seq_len(ncol(X)))
    stats::lm(d$y ~ 0 + X)
  }
  if (rep <= check1_reps) {
    for (pairs in c("control", "pairwise")) {
      for (m in c("M1", "M2")) {
        against_glm("1", m, "HC3", pairs, glm_label(pairs), a$contrasts[[paste(m, "HC3")]], a$omnibus[[paste(m, "AHT-I")]])
      }
      against_glm("1, M3", "M3", "none", pairs, glm_label(pairs, "none"), a$contrasts[["M3 conventional"]],
                  a$omnibus[["M3 classical"]])
    }
    for (m in c("M1", "M2")) {
      fit <- lm_fit(m)
      V <- sandwich::vcovHC(fit, type = "HC3")
      theirs <- vapply(des$omnibus, function(i) {
        L <- des$L[[m]][i, , drop = FALSE]
        f_test(wald(drop(L %*% stats::coef(fit)), L %*% V %*% t(L)) / des$k, des$k, stats::df.residual(fit))
      }, numeric(4L))
      put("1, current test", m, hc3_label, "omnibus",
          compare_tables(own_omnibus(theirs), own_omnibus(a$omnibus[[paste(m, "current")]]), "test", c("statistic", "p.value")), 4L)
    }
  }
  if (rep <= check2_reps(des$N)) {
    for (m in c("M1", "M2")) {
      against_glm("2", m, "CR2", "pairwise", glm_label("pairwise", "CR2"), a$contrasts[[paste(m, "BM")]],
                  a$omnibus[[paste(m, "AHT-I")]])
      fit <- lm_fit(m)
      V <- package_call("2", clubSandwich::vcovCR(fit, cluster = id, type = "CR2", target = a$phi[[m]]))
      theirs <- vapply(des$omnibus, function(i) {
        w <- package_call("2", clubSandwich::Wald_test(fit, constraints = des$L[[m]][i, , drop = FALSE], vcov = V, test = "HTZ"))
        c(statistic = w$Fstat, df1 = w$df_num, df2 = w$df_denom, p_value = w$p_val)
      }, numeric(4L))
      put("2", m, htz_label, "omnibus",
          compare_tables(own_omnibus(theirs), own_omnibus(a$omnibus[[paste(m, "AHT-G")]]), "test", quantities_omnibus), 4L)
    }
  }
  if (rep <= check3_reps) {
    theirs <- vapply(1:0, function(p) {
      i <- des$pretested == p
      w <- stats::oneway.test(y ~ g, data = data.frame(y = d$y[i], g = factor(des$condition[i])), var.equal = FALSE)
      c(statistic = w$statistic[[1L]], df1 = w$parameter[[1L]], df2 = w$parameter[[2L]], p_value = w$p.value)
    }, numeric(4L))
    own <- own_omnibus(a$omnibus[["M2 WJ"]], 3:4)
    colnames(theirs) <- NULL
    package <- data.frame(test = tests_omnibus[3:4], statistic = theirs[1L, ], df1 = theirs[2L, ], df2 = theirs[3L, ],
                          p.value = theirs[4L, ], stringsAsFactors = FALSE)
    put("3", "M2", welch_label, "omnibus", compare_tables(package, own, "test", quantities_omnibus), 2L)
  }
  data.frame(item = agreement_items$item[use], compared = counted[use], difference = out[use])
}

# ---- Preflight (amendment 3, "Stops before any task") ------------------------------------------

# A fixed data set without random numbers, 12 participants per group, whose
# groups differ in their means and spreads.
fixed_data <- function(k) {
  des <- design_of(k, "12")
  i <- seq_len(des$N)
  x <- 50 + 10 * sin(1.7 * i)
  y <- 50 + 0.6 * (x - 50) + 2 * des$condition + des$pretested + (6 + des$condition) * cos(2.3 * i + 0.4 * i^1.5)
  list(des = des, d = list(y = y, x = x))
}

preflight_ngroup <- function() {
  rows <- list()
  add <- function(check, passed, detail) {
    rows[[length(rows) + 1L]] <<- data.frame(check = check, passed = isTRUE(passed), detail = detail, stringsAsFactors = FALSE)
  }
  default <- eval(formals(fit_solomon_glm)$robust)[1L]
  add("the default of `robust` in fit_solomon_glm() is \"HC3\"", identical(default, "HC3"), paste0("\"", default, "\""))
  fixed <- lapply(2:4, fixed_data)
  des <- fixed[[1L]]$des
  d <- fixed[[1L]]$d
  fit <- suppressWarnings(fit_solomon_glm(y_post = d$y, treat = des$label, pretested = des$pretested,
                                          y_pre = ifelse(des$pretested == 1, d$x, NA), control = "Control"))
  aht <- "AHT, HC2 (Pustejovsky & Tipton, 2018)"
  add("the omnibus tests of a Gaussian fit with the identity link are AHT-I", identical(fit$omnibus$method, rep(aht, 4L)),
      paste(unique(fit$omnibus$method), collapse = "; "))
  need <- c("test", "statistic", "df1", "df2", "p.value", "reference", "method")
  add("the omnibus table has its columns", all(need %in% names(fit$omnibus)), paste(names(fit$omnibus), collapse = " "))
  own <- des$rows[des$rows$kind == "pretest" | des$rows$b %in% 0L, ]
  label <- function(x) paste(x$comparison, x$contrast)
  add("the effects table has the rows and columns that agreement check 1 compares",
      setequal(label(fit$effects), label(own)) && all(quantities_effects %in% names(fit$effects)),
      paste(nrow(fit$effects), "rows"))
  # Checks 1 to 3 on the fixed data, once for each number of treatments.
  found <- lapply(fixed, function(x) suppressWarnings(agreement_rows(x$des, x$d, analyze(x$des, x$d$y, x$d$x), 1L)))
  for (check in unique(agreement_items$check)) {
    i <- which(agreement_items$check == check)
    worst <- vapply(found, function(x) max(x$difference[match(i, x$item)]), 0)
    add(paste0("agreement check ", check, " on fixed data with two, three, and four treatments"), all(worst <= agreement_tolerance),
        paste("largest differences", paste(format(worst, digits = 2), collapse = ", ")))
  }
  add("the scenario table has 136 scenarios, 112 of them in the main grid",
      nrow(scenarios) == 136L && sum(scenarios$level == "main") == 112L,
      paste(nrow(scenarios), "scenarios,", sum(scenarios$level == "main"), "in the main grid"))
  do.call(rbind, rows)
}

# ---- The timing gate and the costs (amendment 3) ---------------------------------------------------

# 100 replications of every scenario in tasks of 50 from base seed 9451000,
# with the agreement checks in task 1; times averaged by level, number of
# treatments, and group sizes over the tasks that start at least 2 minutes
# after the first task of their job; the projection for R = 5,000, which the
# gate does not choose, divided by 1,024 (the workers of 256 jobs) and times
# 1.3, is at most 4 hours, or the run does not start. There is no fallback.
gate_constants <- list(reps = 100L, task_size = 50L, ladder = 5000L, divisor = 1024, cap_hours = 4, allowance = 1.3,
                       warmup_minutes = 2, group = function(sc) paste(sc$level, sc$k, sc$n))

# The relative cost of a replication and of a scenario's agreement checks,
# in units of a replication of scenario 1, from the CPU seconds of one
# process on a laptop (seed 9452003; 0.033 seconds a unit). They only
# balance the jobs and, with the gate's seconds per unit of cost, size them;
# they change no result.
cost_table <- data.frame(k = c(2L, 2L, 2L, 2L, 3L, 3L, 3L, 4L), n = c("10", "25", "50", "mai", "10", "25", "50", "10"),
                         replication = c(1, 1.5, 2.7, 1.2, 1.1, 1.6, 4.4, 1.3),
                         agreement = c(1500, 2600, 3000, 2700, 2200, 4100, 5000, 3100), stringsAsFactors = FALSE)
cost_of <- function(s, what) cost_table[[what]][cost_table$k == s$k & cost_table$n == s$n]
cost_ngroup <- function(s, reps) reps * cost_of(s, "replication")
agreement_cost_ngroup <- function(s) cost_of(s, "agreement")

# ---- The study --------------------------------------------------------------------------------

source(file.path(ng_dir, "ngroup-summarize-2.R"))

study <- list(
  key = "ngroup", issue = 45L, protocol = TRUE,
  seeds = c(study = 4520117L, gate = 9451000L, test = 9452000L),
  scenarios = scenarios,
  task_size = study_task_size,
  reps_allowed = 5000L,
  gate = gate_constants,
  rows_per_rep = rows_per_rep,
  cost = cost_ngroup,
  agreement_cost = agreement_cost_ngroup,
  replicate = replicate_ngroup,
  preflight = preflight_ngroup,
  summarize = summarize_ngroup,
  smoke_scenarios = smoke_scenarios,
  # ngroup-summarize-2.R is sourced above; its SHA-256 is part of the plan
  # and of every task's envelope.
  files = file.path(ng_dir, "ngroup-summarize-2.R"))

sim_main(study)
