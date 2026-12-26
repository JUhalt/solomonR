# Unit tests of the confirmatory study's script for fit_solomon_mmrm()
# (issue #57; mmrm-confirmatory-simulation.R and mmrm-confirmatory-m6.R)
# against the posted protocol: its constants, seeds, gate, and costs; its
# scenario table, against the protocol's levels written out again; its data
# generation against the protocol's own code on the same stream; the
# dropout intercepts and the posted shares of posttests observed; the true
# values and the 22 contrasts; the arguments of every call; M6 against a
# dense-matrix likelihood and a numerical Hessian; the stop on the version
# of mmrm, which must fail closed; what a replication stores when a fit
# fails, falls back, or warns; what each agreement check compares, and
# whether a wrong value shows; and the registration (tools/sim/studies.csv,
# the workflows, and the pins). Run from the package root:
#
#   Rscript vignettes/articles/mmrm-validation/confirmatory/mmrm-confirmatory-simulation-tests.R
#
# Neither the package nor mmrm is loaded. Their functions are replaced by
# stand-ins: ones that return their arguments, and a generalized
# least-squares fit with fixed covariance matrices (fake_fit()), so no
# mixed model is fitted. The data are fixed numbers, save in the test of the
# generator, which draws one data set per scenario from the study's
# code-testing seed, 5711900, and estimates nothing from it.
#
# tools/check-validation-scripts.R runs every .R file of this folder; this
# one has nothing to scale down, so SOLOMONR_SMOKE_DIR and
# SOLOMONR_SMOKE_REPS do not change it. It writes only in R's temporary
# folder. It stops with status 1 if any test fails.

# The study script's definitions, without its final sim_main() call.
at_file <- function(name) file.path("vignettes", "articles", "mmrm-validation", "confirmatory", name)
local({
  for (e in parse(at_file("mmrm-confirmatory-simulation.R"))) {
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
# Evaluates an expression with other definitions of the script's functions.
with_stand_ins <- function(stand_ins, expr) {
  old <- mget(names(stand_ins), envir = globalenv(), ifnotfound = list(NULL))
  on.exit(for (f in names(old)) if (is.null(old[[f]])) rm(list = f, envir = globalenv()) else assign(f, old[[f]], envir = globalenv()))
  for (f in names(stand_ins)) assign(f, stand_ins[[f]], envir = globalenv())
  force(expr)
}

# ---- Constants, seeds, the gate, and the costs --------------------------------------------------

expect("the study's key, issue, and protocol flag", identical(study$key, "mmrm") && identical(study$issue, 57L) && isTRUE(study$protocol))
expect("seeds: study 570117, gate 5711800, code testing 5711900, the fixed data set 5711910",
       identical(study$seeds, c(study = 570117L, gate = 5711800L, test = 5711900L)) && identical(preflight_seed, 5711910L))
expect("tasks of 500 replications; R from 3,000 to 8,000",
       identical(study$task_size, 500L) && identical(study$reps_allowed, c(3000L, 4000L, 5000L, 6000L, 8000L)))
expect("the gate: 400 replications in tasks of 50, the ladder, 1,024 workers, 4 hours, 30%, 5 minutes, no fallback",
       identical(study$gate[names(gate_constants)], list(reps = 400L, task_size = 50L, ladder = c(8000L, 6000L, 5000L, 4000L, 3000L), divisor = 1024,
                                                         cap_hours = 4, allowance = 1.3, warmup_minutes = 5)) && is.null(study$gate$fallback))
expect("the data constants of the protocol",
       identical(sds, c(1, 1, 1.2, 1.4)) && identical(delta, c(.5, .4, .3)) && identical(sens, c(.3, .15, .05)) && identical(pre, c(.25, .2, .12)) &&
         identical(first_missing, c(control = .05, treatment = .10)) &&
         identical(rate, list(moderate = c(control = .08, treatment = .12), heavy = c(control = .20, treatment = .30))))
expect("mmrm 0.3.18; S2, S3, and M9 to replication 2,000; check 4 on the first 3 replications, check 3 on the first 20",
       identical(mmrm_version, "0.3.18") && identical(described_reps, 2000L) && identical(check4_reps, 3L) && identical(check3_reps, 20L))
expect("every replication and every scenario's agreement checks have a cost above 0, proportional to the replications",
       all(vapply(1:28, function(i) study$cost(scenarios[i, ], 1L) > 0 && study$agreement_cost(scenarios[i, ]) > 0 &&
                    near(study$cost(scenarios[i, ], 500L), 500 * study$cost(scenarios[i, ], 1L), 1e-9), TRUE)))

# ---- The scenario table (protocol, "Scenarios"; its order, platform amendment, item 8) -------------

expect("scenarios 1 to 20: the group size as the slower factor, missingness as the faster",
       identical(scenarios$scenario, 1:28) && all(scenarios$level[1:20] == "main grid") &&
         identical(scenarios$n[1:20], rep(c(10L, 20L, 30L, 60L, 120L), each = 4)) &&
         identical(scenarios$missing[1:20], rep(c("none", "mcar", "mar_moderate", "mar_heavy"), 5)) &&
         identical(scenarios$rates[1:4], c("none", "heavy", "moderate", "heavy")) && identical(scenarios$odds[1:4], c(1, 1, 2, 2)))
expect("S1: odds 4 at 20, 60, 120; S2: h = 2 at 20, 60, 120; S3: the other correlations at 10 and 20; heavy rates",
       identical(scenarios$level[21:28], rep(c("S1", "S2", "S3"), c(3, 3, 2))) && identical(scenarios$n[21:28], c(20L, 60L, 120L, 20L, 60L, 120L, 10L, 20L)) &&
         identical(scenarios$odds[21:28], c(4, 4, 4, 2, 2, 2, 2, 2)) && identical(scenarios$h, c(rep(1, 23), 2, 2, 2, 1, 1)) &&
         all(scenarios$rates[21:28] == "heavy") && identical(scenarios$corr, rep(c("main", "S3"), c(26, 2))))
expect("the correlations: .6 to the lag; S3's as posted, with smallest eigenvalue 0.19",
       near(correlations$main, outer(0:3, 0:3, function(i, j) .6^abs(i - j))) &&
         identical(correlations$S3[1, 2:4], c(.5, .4, .4)) && identical(correlations$S3[cbind(c(2, 3, 2), c(3, 4, 4))], c(.4, .8, .5)) &&
         isSymmetric(correlations$S3) && near(min(eigen(correlations$S3)$values), .19, .005))
expect("the smoke scenarios together run every method and make every agreement check, on every method that it needs, and include S3",
       { runs <- function(i) unlist(lapply(i, function(j) methods_of(scenarios[j, ])))
         made <- function(i) unlist(lapply(i, function(j) paste(agreement_layouts[[j]]$check, agreement_layouts[[j]]$needs)))
         setequal(runs(smoke_scenarios), runs(1:28)) && setequal(made(smoke_scenarios), made(1:28)) && length(unique(made(1:28))) == 8L &&
           "S3" %in% scenarios$level[smoke_scenarios] && !anyDuplicated(smoke_scenarios) })
runs_in <- function(m) which(vapply(1:28, function(i) m %in% methods_of(scenarios[i, ]), TRUE))
expect("the methods' scenarios: M1 and M2 everywhere; M7 and M8 in the main grid; M6 there and in S1",
       identical(runs_in("M1"), 1:28) && identical(runs_in("M2"), 1:28) && identical(runs_in("M7"), 1:20) && identical(runs_in("M8"), 1:20) &&
         identical(runs_in("M6"), 1:23))
expect("M4 in the MAR scenarios with 30, 60, and 120; M9 at 10 and 20 with MCAR or MAR heavy, and in S3; M10 and M11 in S2",
       identical(runs_in("M4"), c(11L, 12L, 15L, 16L, 19L, 20L)) && identical(runs_in("M9"), c(2L, 4L, 6L, 8L, 27L, 28L)) &&
         identical(runs_in("M9J"), runs_in("M9")) && identical(runs_in("M10"), 24:26) && identical(runs_in("M10O"), 24:26) && identical(runs_in("M11"), 24:26))
expect("the judged methods: 23 scenarios of M1 and M2, 20 of M7 and M8, none in S2 and S3",
       identical(as.integer(table(unlist(lapply(1:28, function(i) judged_methods_of(scenarios[i, ]))))[c("M1", "M2", "M7", "M8")]), c(23L, 23L, 20L, 20L)))

# ---- Data generation against the protocol's code ------------------------------------------------------

# The posted code ("Data-generating mechanisms"), with `a` as its text defines it.
posted_data <- function(n, corr, mechanism, level, odds, h) {
  a <- if (mechanism != "none") {
    sapply(rate[[level]], function(p) {
      uniroot(function(a) integrate(function(z) plogis(a + log(odds) * z) * dnorm(z), -Inf, Inf, rel.tol = 1e-10)$value - p, c(-12, 12), tol = 1e-12)$root
    })
  }
  g         <- rep(1:4, each = n)
  treat     <- c(1, 0, 1, 0)[g]
  pretested <- c(1, 1, 0, 0)[g]
  arm       <- ifelse(treat == 1, "treatment", "control")
  z <- MASS::mvrnorm(4 * n, rep(0, 4), diag(sds) %*% corr %*% diag(sds))
  b <- corr[2:4, 1] * sds[2:4]
  z[, 2:4] <- outer(z[, 1], b) + (z[, 2:4] - outer(z[, 1], b)) * ifelse(treat == 1, h, 1)
  sd_arm <- function(t) sqrt(b[t]^2 + ifelse(treat == 1, h, 1)^2 * (sds[t + 1]^2 - b[t]^2))
  mu <- sapply(1:3, function(t) pre[t] * pretested + delta[t] * treat + sens[t] * treat * pretested)
  y  <- mu + z[, 2:4]
  last <- rep(3L, 4 * n)
  if (mechanism != "none") {
    last[runif(4 * n) < first_missing[arm]] <- 0L
    for (t in 1:2) {
      zt <- (y[, t] - mu[, t]) / sd_arm(t)
      p  <- plogis(a[arm] + log(odds) * zt)
      last[last == 3L & runif(4 * n) < p] <- t
    }
  }
  list(y = y, y_pre = ifelse(pretested == 1, z[, 1], NA), last = last, treat = treat, pretested = pretested)
}
RNGkind("L'Ecuyer-CMRG", "Inversion", "Rejection")
set.seed(5711900)
stream <- .Random.seed
same_data <- vapply(1:28, function(i) {
  s <- scenarios[i, ]
  .Random.seed <<- stream
  ours <- scenario_data(s)
  after <- .Random.seed
  .Random.seed <<- stream
  theirs <- posted_data(s$n, correlations[[s$corr]], s$missing, s$rates, s$odds, s$h)
  same <- identical(.Random.seed, after) && all(vapply(names(theirs), function(v) isTRUE(all.equal(ours[[v]], theirs[[v]], tolerance = 1e-14)), TRUE))
  stream <<- parallel::nextRNGStream(stream)
  same
}, TRUE)
expect("the data of every scenario equal the protocol's code on the same stream, with the same draws used", all(same_data))
.Random.seed <- stream
d <- scenario_data(scenarios[23, ])
long <- to_long(d)
expect("the long data: a row for every participant and occasion, NA where a posttest is missing, the pretest in every row",
       nrow(long) == 3L * length(d$last) && identical(is.na(long$y_post), as.vector(outer(d$last, 1:3, `<`))) &&
         identical(names(long), c("id", "occasion", "treat", "pretested", "y_pre", "y_post")) && identical(long$y_pre, rep(d$y_pre, 3)) &&
         identical(long$id, rep(seq_along(d$last), 3)) && any(d$last == 0L))
expect("without the group means: the observed posttests less the true means",
       { bare <- to_long(d, shifted = FALSE); mu <- pre[long$occasion] * long$pretested + delta[long$occasion] * long$treat + sens[long$occasion] * long$treat * long$pretested
         identical(is.na(bare$y_post), is.na(long$y_post)) && near(na.omit(long$y_post - bare$y_post), mu[!is.na(long$y_post)], 1e-12) })
expect("the center: the pretested participants with a posttest at any occasion, each once",
       { x <- d$y_pre[d$pretested == 1 & d$last > 0]; cc <- center_of(d)
         near(c(cc$mean, cc$variance, cc$df), c(mean(x), var(x) / length(x), length(x) - 1)) && length(x) < 2 * 120 })
expect("the data for M9 to M11: the observed rows, centered at that mean, 0 for the unpretested, and 2 or 4 groups of matrices",
       { o <- prepare_observed(d); o4 <- prepare_observed(d, four = TRUE); kept <- !is.na(long$y_post)
         nrow(o) == sum(kept) && near(o$pre_obs, ifelse(long$pretested == 1, long$y_pre - center_of(d)$mean, 0)[kept]) && nlevels(o$pgrp) == 2L &&
           nlevels(o4$pgrp) == 4L && identical(levels(o$occ), occasions) && is.factor(o$id) && identical(o[names(o) != "pgrp"], o4[names(o4) != "pgrp"]) })

# The dropout intercepts, and the shares of posttests observed at the last
# occasion that "Size" gives, by summing over a fine grid of the first two
# posttests' scores (correlation .6 between them, within an arm).
expect("the intercept with odds 1 is the logit of the rate", near(intercepts("heavy", 1), qlogis(rate$heavy), 1e-9))
expect("the intercepts average to the rates",
       all(vapply(c(2, 4), function(o) near(vapply(intercepts("heavy", o), function(a) sum(plogis(a + log(o) * qnorm(ppoints(20001))) / 20001), 0),
                                            rate$heavy, 1e-6), TRUE)))
last_share <- function(rates, odds, arm) {
  a <- intercepts(rates, odds)[[arm]]
  z <- seq(-7, 7, length.out = 281)
  w <- dnorm(z) * diff(z)[1]
  stay <- function(z) 1 - plogis(a + log(odds) * z)
  second <- vapply(z, function(z1) sum(dnorm(z, .6 * z1, .8) * diff(z)[1] * stay(z)), 0)
  (1 - first_missing[[arm]]) * sum(w * stay(z) * second)
}
expect("the shares of a treated group observed at the last occasion: .441, .700, .451, and .468 in S1",
       near(c(last_share("heavy", 1, "treatment"), last_share("moderate", 2, "treatment"), last_share("heavy", 2, "treatment"), last_share("heavy", 4, "treatment")),
            c(.441, .700, .451, .468), 5e-4) &&
         identical(scenarios$last_share[1:4], c(1, .441, .700, .451)) && identical(unique(scenarios$last_share[21:23]), .468) && all(is.na(scenarios$last_share[24:28])))

# ---- Estimands ------------------------------------------------------------------------------------------

cell_mean <- function(t, tr, p) pre[t] * p + delta[t] * tr + sens[t] * tr * p
from_means <- function(t) {
  a <- cell_mean(t, 1, 1); b <- cell_mean(t, 0, 1); c <- cell_mean(t, 1, 0); d <- cell_mean(t, 0, 0)
  c(`ATE (avg over pretest)` = (a - b + c - d) / 2, `Pretest x Treatment` = a - b - c + d, `Treatment | pretested` = a - b, `Treatment | unpretested` = c - d,
    `Pretest effect | control` = b - d, `Pretest effect | treated` = a - c, `Pretest main effect` = (a - c + b - d) / 2)
}
expect("22 estimands: seven at each occasion, and the change in Pretest x Treatment from the first to the last",
       nrow(estimands) == 22L && identical(estimands$occasion, c(rep(occasions, each = 7), "3 vs 1")) && !anyDuplicated(estimand_key) &&
         identical(estimands$contrast[1:7], names(from_means(1))) && estimands$contrast[22] == "Change in Pretest x Treatment" && sum(is_pretest) == 9L)
expect("the true values are the contrasts of the group means", near(true_values, c(from_means(1), from_means(2), from_means(3), sens[3] - sens[1])))

# The contrasts' weights against R's own coding of the model.
cells <- expand.grid(occ = factor(1:3), treat = 0:1, pretested = 0:1)
cells$pre_obs <- 0
X_cells <- model.matrix(~ occ * treat * pretested + occ:pre_obs, cells)
row_of <- function(t, tr, p) X_cells[cells$occ == t & cells$treat == tr & cells$pretested == p, ]
weights_of <- function(t) {
  a <- row_of(t, 1, 1); b <- row_of(t, 0, 1); c <- row_of(t, 1, 0); d <- row_of(t, 0, 0)
  rbind((a - b + c - d) / 2, a - b - c + d, a - b, c - d, b - d, a - c, (a - c + b - d) / 2)
}
L_true <- rbind(weights_of(1), weights_of(2), weights_of(3), weights_of(3)[2, ] - weights_of(1)[2, ])
expect("the weights of the 22 contrasts, with and without the pretest in the model",
       near(contrast_weights(colnames(X_cells)), L_true) &&
         near(contrast_weights(colnames(X_cells)[!grepl("pre_obs", colnames(X_cells))]), L_true[, !grepl("pre_obs", colnames(X_cells))]))
expect("other names of the fixed effects stop", fails_with(contrast_weights(sub("treat", "T", colnames(X_cells))), "treatment coding"))
V <- crossprod(matrix(sin(1:225), 15)) / 15
expect("the variance of a contrast", near(contrast_variance(L_true, V), diag(L_true %*% V %*% t(L_true)), 1e-10))
expect("the variance of the mean pretest is added to the nine pretest effects, with Welch-Satterthwaite degrees of freedom",
       { v <- 1:22 / 100; f <- 10 + 1:22; sl <- c(`1` = .5, `2` = .8, `3` = -.4); a <- add_center(v, f, sl, list(variance = .02, df = 37))
         extra <- ifelse(is_pretest, sl[pmin(3, (seq_len(22) - 1) %/% 7 + 1)]^2 * .02, 0)
         near(a$std_error, sqrt(v + extra)) && near(a$df[is_pretest], ((v + extra)^2 / (v^2 / f + extra^2 / 37))[is_pretest], 1e-10) &&
           identical(a$df[!is_pretest], as.numeric(f)[!is_pretest]) && is.null(add_center(v, NULL, sl, list(variance = .02, df = 37))$df) })

# ---- The calls of the package ------------------------------------------------------------------------------

echo <- function(...) as.list(match.call(expand.dots = TRUE))[-1]
calls <- with_stand_ins(list(fit_solomon_mmrm = echo, fit_solomon_glm = echo), list(M1 = call_M1(long), M2 = call_M2(long), M7 = call_M7(long), M8 = call_M8(long), M4 = call_M4(long)))
arguments <- function(x) paste(paste0(names(x), ifelse(nzchar(names(x)), " = ", "")), vapply(x, function(v) paste(deparse(v), collapse = ""), ""), sep = "", collapse = ", ")
expect("M1 and M2 as the protocol writes them",
       identical(arguments(calls$M1), "y_post, treat, pretested, id, occasion, y_pre, data = long") &&
         identical(arguments(calls$M2), "y_post, treat, pretested, id, occasion, y_pre, df = \"satterthwaite\", data = long"))
expect("M7 and M8 are the same without y_pre",
       identical(arguments(calls$M7), "y_post, treat, pretested, id, occasion, data = long") &&
         identical(arguments(calls$M8), "y_post, treat, pretested, id, occasion, df = \"satterthwaite\", data = long"))
expect("M4 is fit_solomon_glm() at its defaults", identical(arguments(calls$M4), "y_post, treat, pretested, y_pre, data = one"))
internal <- with_stand_ins(list(package_internal = function(name) function(observed, occasions, pre, grouped, df, conf_level, center, ...) {
  list(name = name, n = nrow(observed), k = nlevels(observed$pgrp), occasions = occasions, pre = pre, grouped = grouped, df = df, conf_level = conf_level, center = center, more = list(...))
}), list(plain = call_internal(d), forced = call_internal(d, structures = "x"), ten = call_internal(d, four = TRUE), jack = call_internal(d, df = "satterthwaite", vcov = "Empirical-Jackknife")))
expect("the internal fit gets the pretest, grouped matrices, the 95% level, and the center's variance and degrees of freedom",
       with(internal$plain, name == ".mmrm_fit_contrasts" && pre && grouped && df == "kenward-roger" && conf_level == .95 && identical(center, center_of(d)[c("variance", "df")]) &&
              identical(occasions, c("1", "2", "3")) && k == 2L && !length(more)))
# The degrees of freedom of the jackknife covariance, against the product
# with the whole block-diagonal matrix, as mmrm makes it.
made <- list(G = matrix(sin(1:(7 * 4 * 5) * 1.7) + cos((1:(7 * 4 * 5))^1.3), 7), L = rbind(c(1, -1, 0, 0.5), c(0, 0, 2, 0), c(.3, .2, .1, -.4)))
whole <- apply(made$L, 1, function(v) {
  C <- matrix(0, 5, 20)
  for (j in 1:5) C[j, 4 * (j - 1) + 1:4] <- v
  M <- crossprod(tcrossprod(made$G, C))
  sum(diag(M))^2 / sum(M^2)
})
expect("jackknife_df() equals the product with mmrm's block-diagonal matrix", near(jackknife_df(made$G, made$L), whole, 1e-12) && length(unique(round(whole, 6))) == 3L)
expect("jackknife_df() stops without mmrm's matrix, or with one that does not fit", fails_with(jackknife_df(NULL, made$L), "is not there") && fails_with(jackknife_df(made$G[, -1], made$L), "is not there"))
# call_jackknife() with made-up fits: which structures it fits, which it
# keeps, and where its numbers come from.
fake_fit <- function(aic) {
  beta <- stats::setNames(sin(1:15), colnames(X_cells))
  structure(list(beta_est = beta, beta_vcov_adj = diag(1:15) / 100, beta_vcov = diag(15), empirical_g_mat = matrix(cos(1:(3 * 15 * 4)), 3), aic = aic), class = "fake_mmrm")
}
AIC.fake_mmrm <- function(object, ...) object$aic
registerS3method("AIC", "fake_mmrm", AIC.fake_mmrm, envir = asNamespace("stats"))
jack <- function(answers, structures = NULL) {
  fitted_types <- NULL
  value <- with_stand_ins(list(
    package_internal = function(name) c(toeph = "heterogeneous Toeplitz", ar1h = "heterogeneous AR(1)", csh = "heterogeneous compound symmetry"),
    jackknife_model = function(observed, structure) { fitted_types <<- c(fitted_types, structure); if (!is.na(answers[structure])) fake_fit(answers[[structure]]) }),
    tryCatch(call_jackknife(d, structures), error = function(e) conditionMessage(e)))
  list(fitted = fitted_types, value = value)
}
all_types <- c("toeph", "ar1h", "csh")
x <- jack(c(us = 9, toeph = 1))
expect("M11 keeps the unstructured fit and fits nothing else", identical(x$fitted, "us") && x$value$covariance == "unstructured")
x <- jack(c(toeph = 5, ar1h = 3, csh = 4))
expect("without it, the converged fallback with the smallest AIC", identical(x$fitted, c("us", all_types)) && x$value$covariance == "heterogeneous AR(1)")
x <- jack(c(toeph = 5, csh = 4))
expect("a fallback that did not converge is passed over", identical(x$fitted, c("us", all_types)) && x$value$covariance == "heterogeneous compound symmetry")
expect("no structure converged: an error that counts as not converged",
       { x <- jack(c(none = 1)); is.character(x$value) && failure_status(simpleError(x$value)) == "not_converged" })
x <- jack(c(us = 1, toeph = 5), "toeph")
expect("M9J fits the structure it is given, and no other", identical(x$fitted, "toeph") && x$value$covariance == "heterogeneous Toeplitz")
expect("its estimates, jackknife covariance, and degrees of freedom, with the center's variance added to the pretest effects",
       { L <- contrast_weights(colnames(X_cells)); b <- sin(1:15); v <- rowSums((L %*% (diag(1:15) / 100)) * L); df <- jackknife_df(fake_fit(1)$empirical_g_mat, L)
         center <- center_of(d); slope <- b[match(paste0("occ", 1:3, ":pre_obs"), colnames(X_cells))]; e <- x$value$effects
         extra <- ifelse(is_pretest, rep(c(slope, 0), c(7, 7, 7, 1))^2 * center$variance, 0)
         near(e$estimate, drop(L %*% b)) && near(e$std.error, sqrt(v + extra)) && any(extra > 0) &&
           near(e$df, ifelse(is_pretest, (v + extra)^2 / (v^2 / df + extra^2 / center$df), df), 1e-9) })
expect("M9's structures, M10's four matrices, and the jackknife with Satterthwaite",
       identical(internal$forced$more, list(structures = "x")) && internal$ten$k == 4L && identical(internal$jack$more, list(vcov = "Empirical-Jackknife")) && internal$jack$df == "satterthwaite")

# ---- M6 (mmrm-confirmatory-m6.R) on made-up data --------------------------------------------------------------

# An object with the parts of an mmrm fit that M6 reads: 9 participants in
# each of k groups, three visit patterns, 4 fixed effects.
made_fit <- function(k) {
  n <- 9L * k
  visits <- rep(list(1:3, 1:2, c(1L, 3L)), length.out = n)
  id <- rep(seq_len(n), lengths(visits))
  visit <- unlist(visits)
  group <- rep(seq_len(k), each = 9L)
  X <- cbind(1, visit == 2, sin(id), cos(3 * id + visit))
  colnames(X) <- c("a", "b", "c", "d")
  y <- drop(X %*% c(1, .5, -.3, .2)) + sin(7 * id) + .6 * cos(11 * id + 5 * visit)
  sigma <- lapply(seq_len(k), function(g) { m <- matrix(c(1, .5, .3, .5, 1.2, .4, .3, .4, .9), 3) * (1 + .2 * g); dimnames(m) <- list(1:3, 1:3); m })
  names(sigma) <- paste0("g", seq_len(k))
  list(beta_est = c(a = .9, b = .6, c = -.2, d = .25), cov = if (k > 1L) sigma else sigma[[1L]],
       tmb_data = list(cov_type = "us", weights_vector = rep(1, length(y)), x_matrix = X, y_vector = y, coordinates = cbind(visit - 1L),
                       subject_zero_inds = which(!duplicated(id)) - 1L, subject_n_visits = lengths(visits), n_visits = 3L, n_groups = k,
                       subject_groups = factor(paste0("g", group))), id = id, visit = visit, group = group)
}
for (k in c(2L, 4L)) {
  f <- made_fit(k)
  design <- m6_design(f)
  X <- f$tmb_data$x_matrix
  y <- f$tmb_data$y_vector
  # The covariance of all the observations as one matrix.
  big <- matrix(0, length(y), length(y))
  for (i in unique(f$id)) { r <- which(f$id == i); big[r, r] <- f$cov[[f$group[i]]][f$visit[r], f$visit[r]] }
  W <- solve(big)
  A <- crossprod(X, W %*% X)
  r <- y - X %*% f$beta_est
  dense <- -.5 * (determinant(big)$modulus + sum(r * (W %*% r)) + determinant(A)$modulus + (length(y) - 4) * log(2 * pi))
  expect(paste("M6, k =", k, ": the restricted log-likelihood equals the one from the whole covariance matrix"),
         near(m6_loglik(design, design$beta, design$sigma), as.numeric(dense), 1e-9))
  info <- m6_information(design)
  par <- c(design$beta, m6_theta(design$sigma))
  H <- optimHess(par, function(x) -m6_loglik(design, x[1:4], m6_sigma(x[-(1:4)], 3L)), control = list(ndeps = rep(1e-4, length(par))))
  ours <- rbind(cbind(info$beta, info$cross), cbind(t(info$cross), info$theta))
  expect(paste("M6, k =", k, ": every second derivative equals the numerical one"), nrow(H) == 4L + 6L * k && near(ours, H, 2e-4 * max(abs(H))))
  V6 <- m6_covariance(design)
  expect(paste("M6, k =", k, ": the covariance is the fixed effects' block of the inverse, and the usual one (X'V^-1 X)^-1"),
         near(V6$observed, solve(ours)[1:4, 1:4], 1e-10) && near(V6$usual, solve(A), 1e-10) && identical(rownames(V6$observed), names(f$beta_est)))
}
expect("theta and the matrices it stands for", { s2 <- design$sigma; identical(m6_sigma(m6_theta(s2), 3L), s2) && length(m6_theta(s2)) == 24L })
expect("M6 is NA, and stops nothing, where a covariance matrix or X'V^-1 X has no inverse",
       { bad <- design; bad$sigma[[2]][1, 1] <- -1; flat <- f; flat$tmb_data$x_matrix[, "c"] <- 0
         none <- function(V) identical(dim(V$observed), c(4L, 4L)) && all(is.na(V$observed)) && all(is.na(V$usual)) && identical(rownames(V$observed), names(f$beta_est))
         none(m6_covariance(bad)) && none(m6_covariance(m6_design(flat))) })
# A matrix whose smallest eigenvalue is 1e-4, so that the Hessian's steps
# leave the positive definite matrices: the analytic information is there,
# the numerical one is not.
edge <- f
edge$cov[[1]] <- tcrossprod(c(1, .8, .6)) + diag(1e-4, 3)
edge$beta_vcov <- diag(4)
expect("a numerical Hessian that cannot be computed is NA, so that check 4 fails and the task does not stop",
       { p <- check_hessian(edge); all(is.finite(p$package)) && all(is.na(p$direct[1:4])) && p$direct[5] == 0 && length(p$direct) == 5L })
expect("an error of the likelihood itself still stops", fails_with(m6_covariance_numeric({ long_beta <- design; long_beta$beta <- c(design$beta, 1); long_beta }), "non-conformable"))
expect("M6 refuses another structure than the unstructured", fails_with(m6_design({ f$tmb_data$cov_type <- "toeph"; f }), "unstructured"))

# ---- The version of mmrm, and the run's purpose -------------------------------------------------------------------

expect("only 0.3.18 passes, except in the smoke mode",
       all(vapply(c("test", "gate", "study", "unknown"), function(p) mmrm_version_ok("0.3.18", p) && !mmrm_version_ok("0.3.19", p) && !mmrm_version_ok("0.3.17", p), TRUE)) &&
         mmrm_version_ok("0.3.19", "smoke"))
purpose_with <- function(...) {
  vars <- c(SOLOMONR_SIM_PLAN = "", SOLOMONR_SMOKE_DIR = "", SOLOMONR_SIM_STAGE = "")
  vars[...names()] <- unlist(list(...))
  old <- Sys.getenv(names(vars))
  on.exit(do.call(Sys.setenv, as.list(old)))
  do.call(Sys.setenv, as.list(vars))
  run_purpose()
}
plan_with <- function(purpose) {
  dir <- tempfile("plan-")
  dir.create(dir)
  write.csv(data.frame(item = c("study", "purpose"), value = c("mmrm", purpose)), file.path(dir, "plan-info.csv"), row.names = FALSE)
  dir
}
expect("the purpose is the plan's",
       all(vapply(c("test", "gate", "study"), function(p) identical(purpose_with(SOLOMONR_SIM_PLAN = plan_with(p), SOLOMONR_SIM_STAGE = "run"), p), TRUE)))
expect("a stage of the harness is never taken for the smoke mode",
       identical(purpose_with(SOLOMONR_SIM_PLAN = plan_with("gate"), SOLOMONR_SIM_STAGE = "run", SOLOMONR_SMOKE_DIR = "x"), "gate"))
expect("the smoke mode, and neither", identical(purpose_with(SOLOMONR_SMOKE_DIR = "x"), "smoke") && identical(purpose_with(), "unknown"))
expect("a plan with another purpose, or none, stops",
       fails_with(purpose_with(SOLOMONR_SIM_PLAN = plan_with("other"), SOLOMONR_SIM_STAGE = "run"), "purpose cannot be read") &&
         inherits(tryCatch(suppressWarnings(purpose_with(SOLOMONR_SIM_PLAN = tempfile(), SOLOMONR_SIM_STAGE = "run")), error = identity), "error"))
loading <- function(version, purpose) {
  with_stand_ins(list(isNamespaceLoaded = function(name) FALSE, loadNamespace = function(package) warning("built with another Matrix"),
                      getNamespaceVersion = function(ns) c(version = version), this_run = function() purpose), load_mmrm())
}
expect("every process that runs a task stops at another version, before any fit",
       all(vapply(c("test", "gate", "study", "unknown"), function(p) fails_with(loading("0.3.19", p), "needs mmrm 0.3.18; this process has 0.3.19"), TRUE)))
expect("at 0.3.18, and in the smoke mode, loading mmrm returns its warnings and signals none",
       identical(loading("0.3.18", "study"), "built with another Matrix") && identical(loading("0.3.19", "smoke"), "built with another Matrix"))

# ---- What a replication stores -------------------------------------------------------------------------------------

expect("the rows of a scenario: 22 for each method (21 for M4), and its data rows, none twice",
       all(vapply(1:28, function(i) { l <- layouts[[i]]; m <- methods_of(scenarios[i, ])
         !anyDuplicated(l) && identical(as.integer(table(factor(l$method[l$type == "effect"], m))), ifelse(m == "M4", 21L, 22L)) &&
           identical(study$rows_per_rep(scenarios[i, ]), nrow(l)) && sum(l$type == "observed") == 12L && sum(l$type == "generator") == 1L }, TRUE)))

# A stand-in for the package's fit: generalized least squares with a fixed
# covariance matrix for each group of matrices. Its Kenward-Roger table has
# 40 degrees of freedom and its Satterthwaite table the same (as the package
# gives for one contrast), its pretest effects take the variance of the
# mean pretest as the package adds it, and `covariance` is what it is told.
flat_sigma <- matrix(c(1, .5, .3, .5, 1.2, .4, .3, .4, .9), 3)
gls <- function(o, pretest, center, structure = "unstructured") {
  X <- model.matrix(if (pretest) ~ occ * treat * pretested + occ:pre_obs else ~ occ * treat * pretested, o)
  o$visit <- as.integer(o$occ)
  at <- order(o$pgrp, o$id, o$visit)
  o <- o[at, ]
  X <- X[at, ]
  W <- matrix(0, nrow(o), nrow(o))
  for (r in split(seq_len(nrow(o)), factor(o$id, unique(o$id)))) W[r, r] <- solve(flat_sigma[o$visit[r], o$visit[r]])
  V <- solve(crossprod(X, W %*% X))
  beta <- drop(V %*% crossprod(X, W %*% o$y))
  first <- !duplicated(o$id)
  L <- contrast_weights(names(beta))
  slopes <- if (pretest) stats::setNames(beta[grep("pre_obs", names(beta))], 1:3)
  v <- contrast_variance(L, V)
  df <- rep(40, 22)
  if (pretest) { a <- add_center(v, df, slopes, center); v <- a$std_error^2; df <- a$df }
  model <- list(beta_est = beta, beta_vcov = V, beta_vcov_adj = V, optimizer = "BFGS",
                cov = stats::setNames(rep(list(flat_sigma), nlevels(o$pgrp)), levels(o$pgrp)),
                tmb_data = list(cov_type = "us", weights_vector = rep(1, nrow(o)), x_matrix = X, y_vector = o$y, coordinates = cbind(o$visit - 1L),
                                subject_zero_inds = which(first) - 1L, subject_n_visits = rle(as.integer(o$id))$lengths, n_visits = 3L,
                                n_groups = nlevels(o$pgrp), subject_groups = o$pgrp[first]))
  list(effects = data.frame(estimands, estimate = drop(L %*% beta), std.error = sqrt(v), df = df), covariance = structure, model = model, slopes = slopes,
       pretest_slope = slopes, pretest = pretest)
}
data_of <- function(long) {
  p <- long$pretested == 1
  x <- tapply(long$y_pre[p & !is.na(long$y_post)], long$id[p & !is.na(long$y_post)], mean)
  o <- data.frame(y = long$y_post, treat = long$treat, pretested = long$pretested, occ = factor(long$occasion), id = factor(long$id),
                  pre_obs = ifelse(p, long$y_pre - mean(x), 0), pgrp = factor(p))
  list(o = o[!is.na(o$y), ], center = list(variance = var(x) / length(x), df = length(x) - 1))
}
# `behave` changes what one option of the function does: its structure, an
# error, a warning, or a fault in its numbers.
log_calls <- NULL
stand_ins <- function(behave = list()) {
  answer <- function(key, fit) {
    log_calls <<- c(log_calls, key)
    b <- behave[[key]]
    if (!is.null(b$draw)) stats::runif(1)
    if (!is.null(b$warn)) for (cl in b$warn) warning(structure(class = c(cl, "warning", "condition"), list(message = "made up", call = NULL)))
    if (!is.null(b$stop)) stop(b$stop, call. = FALSE)
    if (!is.null(b$structure)) fit$covariance <- b$structure
    if (!is.null(b$change)) fit <- b$change(fit)
    fit
  }
  list(
    fit_solomon_mmrm = function(y_post, treat, pretested, id, occasion, y_pre, df = "kenward-roger", data) {
      pretest <- !missing(y_pre)
      key <- if (pretest) c("M1", "M2")[1 + (df == "satterthwaite")] else c("M7", "M8")[1 + (df == "satterthwaite")]
      x <- data_of(data)
      fit <- gls(x$o, pretest, x$center)
      fit$sensitization_check <- if (pretest) list(comparator_covariance = "unstructured")
      answer(key, fit)
    },
    fit_solomon_glm = function(y_post, treat, pretested, y_pre, data) {
      fit <- lm(y_post ~ treat * pretested + I(ifelse(pretested == 1, y_pre - mean(y_pre, na.rm = TRUE), 0)), data)
      answer("M4", list(effects = data.frame(contrast = contrasts_all, estimate = 1:7 / 10, std.error = 0.1, df = fit$df.residual)))
    },
    package_internal = function(name) {
      if (name == ".mmrm_fallbacks") return(c(toeph = "heterogeneous Toeplitz", ar1h = "heterogeneous AR(1)", csh = "heterogeneous compound symmetry"))
      function(observed, occasions, pre, grouped, df, conf_level, center, structures = NULL, vcov = NULL) {
        key <- if (nlevels(observed$pgrp) == 4L) "M10" else "M9"
        answer(key, gls(observed, TRUE, center, if (key == "M9") "heterogeneous AR(1)" else "unstructured"))
      }
    },
    call_jackknife = function(d, structures = NULL) {
      key <- if (is.null(structures)) "M11" else "M9J"
      answer(key, gls(prepare_observed(d), TRUE, center_of(d)[c("variance", "df")], if (identical(structures, "ar1h")) "heterogeneous AR(1)" else "unstructured"))
    },
    load_mmrm = function() character(), one_df = function(model, weights) 40, this_run = function() "test")
}
# One replication of scenario `i` from a fixed state of the generator, with
# the agreement checks' numerical Hessian left out unless it is wanted.
one_rep <- function(i, rep = 500L, behave = list(), purpose = "test", more = list()) {
  .Random.seed <<- stream
  log_calls <<- NULL
  s <- stand_ins(behave)
  s$this_run <- function() purpose
  s$check_hessian <- function(model) { V <- m6_covariance(m6_design(model)); pair(c(diag(V$observed), max(abs(V$usual - model$beta_vcov))), c(diag(V$observed), 0)) }
  s[names(more)] <- more
  out <- with_stand_ins(s, replicate_mmrm(scenarios[i, ], rep))
  out$state <- .Random.seed
  out$calls <- log_calls
  out
}
rows_for <- function(i, method, type = "effect") layouts[[i]]$method == method & layouts[[i]]$type == type
code <- function(name) status_codes[[name]]

plain <- one_rep(8)
r <- plain$results
expect("a replication's rows: the layout's, in order, with the same columns and classes",
       identical(r$row, seq_len(nrow(layouts[[8]]))) && identical(vapply(r, class, ""), c(row = "integer", status = "integer", estimate = "numeric", std_error = "numeric", df = "numeric")))
expect("scenario 8 calls M1 and M7 once, M9 and its refit, and neither M2 nor M8", identical(plain$calls, c("M1", "M7", "M9", "M9J")))
expect("M2 from the stored fit equals the function called with its other option, all 22 rows; M8 too",
       { x <- one_rep(8, behave = list(M1 = list(structure = "heterogeneous Toeplitz"), M7 = list(structure = "heterogeneous Toeplitz")))
         identical(x$calls, c("M1", "M2", "M7", "M8", "M9", "M9J")) &&
           all(vapply(c("M2", "M8"), function(m) near(as.matrix(r[rows_for(8, m), 3:5]), as.matrix(x$results[rows_for(8, m), 3:5]), 1e-10), TRUE)) })
expect("every value is there, with the status ok", all(r$status[layouts[[8]]$type == "effect"] == code("ok")) && !anyNA(r$estimate[layouts[[8]]$type == "effect"]))
expect("M6 has M1's estimates and degrees of freedom and its own standard errors",
       identical(r$estimate[rows_for(8, "M6")], r$estimate[rows_for(8, "M1")]) && identical(r$df[rows_for(8, "M6")], r$df[rows_for(8, "M1")]) &&
         any(abs(r$std_error[rows_for(8, "M6")] - r$std_error[rows_for(8, "M1")]) > 1e-6))
expect("the structures: M1, M7 unstructured; the extra fit apart; M9's the one chosen, and its refit's the same",
       identical(r$estimate[vapply(c("M1", "M1 comparator", "M7", "M9", "M9J"), function(m) which(rows_for(8, m, "structure")), 1L)], c(1, 1, 1, 3, 3)))
expect("the posttests observed in each group and occasion",
       { .Random.seed <<- stream; x <- scenario_data(scenarios[8, ])
         near(r$estimate[layouts[[8]]$type == "observed"], as.vector(vapply(1:3, function(t) tabulate(x$group[x$last >= t], 4), integer(4)))) })
expect("the optimizer is recorded in the study run only",
       { l <- layouts[[8]]; o <- l$type == "optimizer"; st <- one_rep(8, purpose = "study")$results
         all(r$status[o] == code("not_recorded")) && all(is.na(r$estimate[o])) &&
           identical(st$estimate[o & l$method == "M1"], 2) && st$status[o & l$method == "M2"] == code("missing") && !any(st$status == code("not_recorded")) &&
           all(vapply(c("gate", "smoke", "unknown"), function(p) all(one_rep(8, purpose = p)$results$status[o] == code("not_recorded")), TRUE)) })
expect("no agreement rows after the last replication that has any", is.null(plain$agreement) && !is.null(one_rep(8, 100L)$agreement) && is.null(one_rep(8, 101L)$agreement))

x <- one_rep(8, behave = list(M1 = list(stop = "The model did not converge under any structure.")))$results
expect("a stopped M1: no_converged rows, M2 called and stored, M6 without a value, no comparator",
       all(x$status[rows_for(8, "M1")] == code("not_converged")) && all(x$status[rows_for(8, "M2")] == code("ok")) &&
         all(x$status[rows_for(8, "M6")] == code("not_unstructured")) && x$status[rows_for(8, "M1 comparator", "structure")] == code("missing") &&
         x$estimate[rows_for(8, "M1", "structure")] == 0)
x <- one_rep(8, behave = list(M1 = list(structure = "heterogeneous Toeplitz")))$results
expect("an M1 that fell back keeps its own values, and M6 is not computed for it",
       all(x$status[rows_for(8, "M1")] == code("ok")) && x$estimate[rows_for(8, "M1", "structure")] == 2 &&
         all(x$status[rows_for(8, "M6")] == code("not_unstructured")) && all(is.na(x$std_error[rows_for(8, "M6")])))
x <- one_rep(8, behave = list(M7 = list(stop = "another error")))$results
expect("another error has its own status, and does not touch M1", all(x$status[rows_for(8, "M7")] == code("error")) && identical(x[rows_for(8, "M1"), ], r[rows_for(8, "M1"), ]))
x <- one_rep(8, behave = list(M1 = list(change = function(f) { f$effects$std.error[4] <- 0; f$effects$df[9] <- NaN; f })))$results
expect("a standard error of 0 or degrees of freedom that are not finite are undefined",
       identical(which(x$status[rows_for(8, "M1")] == code("undefined")), c(4L, 9L)))
x <- one_rep(8, behave = list(M1 = list(change = function(f) { f$model$cov[[1]][1, 1] <- -1; f })))$results
expect("an M6 whose matrices have no inverse is undefined, a failed fit of M6 alone, and M1's rows are unchanged",
       all(x$status[rows_for(8, "M6")] == code("undefined")) && all(is.na(x$std_error[rows_for(8, "M6")])) && code("undefined") %in% failed_codes &&
         identical(x[!rows_for(8, "M6"), ], r[!rows_for(8, "M6"), ]))
x <- one_rep(8, behave = list(M1 = list(change = function(f) { f$sensitization_check <- list(comparator_error = "did not converge"); f })))$results
expect("a failed extra fit (#143) is stored apart, and M1's rows are unchanged",
       x$estimate[rows_for(8, "M1 comparator", "structure")] == 0 && identical(x[rows_for(8, "M1"), ], r[rows_for(8, "M1"), ]))
warned <- one_rep(8, behave = list(M1 = list(warn = c("simpleWarning", "solomonR_mmrm_fallback_warning", "solomonR_mmrm_fallback_warning"))))$results
expect("known warnings are counted for their method and muffled",
       { l <- layouts[[8]]; w <- l$type == "warnings"
         identical(warned$estimate[w & l$method == "M1"][match(c("simpleWarning", "solomonR_mmrm_fallback_warning"), l$contrast[w & l$method == "M1"])], c(1, 2)) &&
           all(warned$estimate[w & l$method != "M1"] == 0) })
expect("a warning of another class reaches the harness",
       { got <- character(); withCallingHandlers(one_rep(8, behave = list(M7 = list(warn = "other_warning"))), warning = function(w) { got <<- c(got, class(w)[1]); invokeRestart("muffleWarning") })
         identical(got, "other_warning") })
moved <- one_rep(8, behave = list(M9 = list(draw = TRUE)))
expect("a fit that draws a random number is recorded, and the state after the draws is restored",
       moved$results$estimate[rows_for(8, "data", "generator")] == 1 && r$estimate[rows_for(8, "data", "generator")] == 0 && identical(moved$state, plain$state))

above <- one_rep(8, 2001L)
expect("above replication 2,000 of a main-grid scenario, M9's rows are not run and the others are",
       { l <- layouts[[8]]; m9 <- l$method %in% c("M9", "M9J"); all(above$results$status[m9] == code("not_run")) && !any(above$results$status[!m9] == code("not_run")) &&
           identical(above$calls, c("M1", "M7")) && all(one_rep(8, 2000L)$results$status[m9 & l$type == "effect"] == code("ok")) })
expect("above it S2 and S3 draw nothing and fit nothing",
       all(vapply(c(24L, 27L), function(i) { x <- one_rep(i, 2001L); all(x$results$status == code("not_run")) && is.null(x$calls) && identical(x$state, stream) &&
         is.null(x$agreement) && !any(one_rep(i, 2000L)$results$status == code("not_run")) }, TRUE)))
x <- one_rep(16)
expect("M4: three fits, one for each occasion, on the participants observed there",
       identical(x$calls, c("M1", "M7", "M4", "M4", "M4")) && all(x$results$status[rows_for(16, "M4")] == code("ok")) &&
         { .Random.seed <<- stream; dd <- scenario_data(scenarios[16, ]); near(unique(x$results$df[rows_for(16, "M4")]), vapply(1:3, function(t) sum(dd$last >= t), 0) - 5) })
x <- one_rep(25)
expect("S2: M10 with four matrices, its observed-information standard errors, and M11",
       identical(x$calls, c("M1", "M10", "M11")) && all(x$results$status[rows_for(25, "M10O")] == code("ok")) &&
         identical(x$results$estimate[rows_for(25, "M10O")], x$results$estimate[rows_for(25, "M10")]))
x <- one_rep(25, behave = list(M10 = list(structure = "heterogeneous Toeplitz"), M11 = list(structure = "heterogeneous Toeplitz")))$results
expect("an M10 whose four matrices did not converge is a failed fit of M10; M11's fallback is M11's",
       all(x$status[rows_for(25, "M10")] == code("not_converged")) && all(x$status[rows_for(25, "M10O")] == code("not_unstructured")) &&
         x$estimate[rows_for(25, "M10", "structure")] == 2 && all(x$status[rows_for(25, "M11")] == code("ok")))

# ---- The agreement checks ----------------------------------------------------------------------------------------------

rows_of <- function(i) { l <- agreement_layouts[[i]]; table(factor(substr(l$check, 1, 1), 1:4), factor(l$needs, c("M1", "M7", "M10"))) }
expect("the comparisons of a main-grid scenario: 80 and 66 for M1 and M7 each, 54 and 22 of complete data, 16 of the Hessian",
       identical(as.integer(rows_of(1)), c(80L, 66L, 33L, 16L, 80L, 66L, 22L, 0L, 0L, 0L, 0L, 0L)) &&
         identical(as.integer(rows_of(8)), c(80L, 66L, 0L, 16L, 80L, 66L, 0L, 0L, 0L, 0L, 0L, 0L)))
expect("S1 has checks 1, 2, and 4 of M1; S2 check 4 on M10; S3 checks 1 and 2 only",
       identical(as.integer(rows_of(21))[1:4], c(80L, 66L, 0L, 16L)) && identical(as.integer(rows_of(24)), c(80L, 66L, 0L, 0L, rep(0L, 7), 16L)) &&
         identical(as.integer(rows_of(27)), c(80L, 66L, rep(0L, 10))))
expect("checks 1 and 2 on the first 100 replications at 10 and 20 per group and the first 20 above; check 3 on 20; check 4 on 3",
       all(vapply(1:28, function(i) { l <- agreement_layouts[[i]]; k <- substr(l$check, 1, 1)
         identical(unique(l$first[k %in% 1:2]), if (scenarios$n[i] <= 20) 100L else 20L) && all(l$first[k == 3] == 20L) && all(l$first[k == 4] == 3L) &&
           any(k == 3) == (scenarios$missing[i] == "none") }, TRUE)))
tolerances <- function(check, quantity) { l <- agreement_layouts[[1]]; unique(l[substr(l$check, 1, 1) == check & l$quantity == quantity, c("tolerance", "relative")]) }
expect("the tolerances of the protocol, with those that its fifth amendment changes in checks 2 and 3",
       all(mapply(function(ch, q, t, rel) { x <- tolerances(ch, q); nrow(x) == 1L && x$tolerance == t && x$relative == rel },
                  c(1, 1, 1, 1, 2, 2, 2, 3, 3, 3, 4, 4),
                  c("estimate", "std_error", "df", "df = M1's", "estimate", "std_error", "df", "estimate", "std_error", "df", "variance", "usual covariance"),
                  c(1e-6, 1e-6, 1e-6, 1e-6, 1e-3, 1e-3, 1e-3, 1e-5, 1e-3, 1e-3, 1e-4, 1e-8), c(TRUE, TRUE, TRUE, TRUE, FALSE, TRUE, TRUE, FALSE, TRUE, TRUE, TRUE, FALSE))))
beyond <- function(i, rep, behave = list(), more = list()) {
  a <- one_rep(i, rep, behave, more = more)$agreement
  l <- agreement_layouts[[i]][a$item, ]
  d <- abs(a$package - a$direct)
  bad <- !(d <= l$tolerance * ifelse(l$relative, abs(a$direct), 1)) & a$made
  sort(unique(paste(substr(l$check, 1, 1), l$method, l$quantity)[bad]))
}
expect("with a stand-in that is right, checks 1, 2, and 4 agree, on every replication they need",
       length(beyond(8, 3L)) == 0L && length(beyond(8, 100L)) == 0L && length(beyond(25, 3L)) == 0L &&
         identical(sort(unique(substr(agreement_layouts[[8]]$check[one_rep(8, 3L)$agreement$item], 1, 1))), c("1", "2", "4")) &&
         identical(sort(unique(substr(agreement_layouts[[8]]$check[one_rep(8, 4L)$agreement$item], 1, 1))), c("1", "2")))
expect("the checks call the other option on the data, and the same call on the data without the group means",
       identical(one_rep(8, 50L)$calls, c("M1", "M7", "M9", "M9J", "M2", "M8", "M1", "M7")))
expect("a wrong standard error of the function's Satterthwaite option shows in check 1",
       identical(beyond(8, 50L, list(M2 = list(change = function(f) { f$effects$std.error[5] <- f$effects$std.error[5] * (1 + 1e-5); f }))), "1 M2 std_error"))
expect("degrees of freedom that differ between the options show in check 1, twice for a treatment contrast",
       identical(beyond(8, 50L, list(M8 = list(change = function(f) { f$effects$df[2] <- 41; f }))), c("1 M8 df", "1 M8 df = M7's")))
expect("another structure of the Satterthwaite option shows in check 1",
       identical(beyond(8, 50L, list(M2 = list(structure = "heterogeneous Toeplitz"))), "1 M2 structure"))
# The two calls differ in the group means alone, so a change that depends on
# the estimates makes them differ. Where the other option gets the same
# change, check 1 agrees, and only check 2 can show it. The differences are
# above 0.001, the tolerance.
scaled <- list(change = function(f) { f$effects$estimate[1] <- f$effects$estimate[1] * 1.01; f })
expect("an estimate that depends on the group means other than through them shows in check 2, with and without the pretest",
       identical(beyond(8, 50L, list(M7 = scaled)), c("1 M8 estimate", "2 M7 estimate")) &&
         identical(beyond(8, 50L, list(M7 = scaled, M8 = scaled)), "2 M7 estimate") &&
         identical(beyond(8, 50L, list(M1 = scaled, M2 = scaled)), "2 M1 estimate"))
with_means <- function(column) function(f) { f$effects[[column]][2] <- f$effects[[column]][2] * (1 + abs(f$effects$estimate[1]) / 100); f }
expect("standard errors or degrees of freedom that depend on the group means show in check 2, with and without the pretest",
       identical(beyond(8, 50L, list(M7 = list(change = with_means("df")), M8 = list(change = with_means("df")))), "2 M7 df") &&
         identical(beyond(8, 50L, list(M1 = list(change = with_means("df")), M2 = list(change = with_means("df")))), "2 M1 df") &&
         "2 M7 std_error" %in% beyond(8, 50L, list(M7 = list(change = with_means("std.error")))))
expect("a wrong M6 shows in check 4", identical(beyond(8, 1L, more = list(check_hessian = function(model) pair(c(rep(1, 15), 0), c(rep(1.001, 15), 0)))), "4 M6 variance"))
# Check 3 on complete data: the direct side is the script's own; the package
# side is the stand-in's, whose estimates are those of fit_solomon_glm() in
# neither check nor package, so only the direct side is checked here.
expect("check 3: M1's 21 estimates against fit_solomon_glm(), and the simple effects' standard errors and degrees of freedom against lm()",
       { .Random.seed <<- stream; dd <- scenario_data(scenarios[5, ]); f <- list(estimate = 1:22, std_error = 101:122, df = 201:222)
         p <- with_stand_ins(stand_ins(), check_complete(dd, scenarios[5, ], f))
         one <- data.frame(y = dd$y[, 2], treat = dd$treat, x = dd$y_pre, p = dd$pretested)
         se <- function(m) summary(m)$coefficients["treat", 2]
         simple <- c(3L, 4L, 10L, 11L, 17L, 18L)
         near(p$package, c(1:21, 100 + simple, 200 + simple)) && near(p$direct[1:21], rep(1:7 / 10, 3)) &&
           near(p$direct[24:25], c(se(lm(y ~ treat + x, one[one$p == 1, ])), se(lm(y ~ treat, one[one$p == 0, ])))) && near(p$direct[28:33], rep(c(37, 38), 3)) })
expect("check 3 without the pretest: every one of M7's 22 degrees of freedom against 4n - 4",
       { a <- one_rep(1, 2L)$agreement; l <- agreement_layouts[[1]][a$item, ]; k <- substr(l$check, 1, 1) == "3" & l$needs == "M7"; sum(k) == 22L && all(a$direct[k] == 36) })
expect("a comparison whose fit stopped is stored as not made; checks 1 and 4 also where the fit fell back",
       { made <- function(b) { a <- one_rep(8, 3L, list(M1 = b))$agreement; l <- agreement_layouts[[8]][a$item, ]; tapply(a$made, paste(substr(l$check, 1, 1), l$needs), all) }
         identical(as.vector(made(list(stop = "x"))[c("1 M1", "2 M1", "4 M1", "1 M7", "2 M7")]), c(FALSE, FALSE, FALSE, TRUE, TRUE)) &&
           identical(as.vector(made(list(structure = "heterogeneous Toeplitz"))[c("1 M1", "2 M1", "4 M1")]), c(FALSE, TRUE, FALSE)) })
expect("the warnings of the checks' own calls come back under their own class, with the check and the class in the message",
       { got <- list()
         withCallingHandlers(one_rep(21, 50L, list(M2 = list(warn = "simpleWarning"))), warning = function(w) { got <<- c(got, list(w)); invokeRestart("muffleWarning") })
         length(got) == 1L && identical(class(got[[1]])[1], agreement_warning_class) && identical(conditionMessage(got[[1]]), "agreement check 1: simpleWarning: made up") })
expect("the state after the draws is restored after the checks too",
       identical(one_rep(8, 3L, list(M2 = list(draw = TRUE)))$state, plain$state))

# ---- The gate's projection (platform amendment, items 4 and 12) ------------------------------------------------------------

paid <- paid_replications(scenarios, 8000)
share <- cost_of_methods(c("M9", "M9J"), 20) / cost_of_methods(methods_of(scenarios[8, ]), 20)
expect("S2 and S3 pay for 2,000 replications, M9's scenarios for M9's share at 2,000, the others for R",
       identical(paid[24:28], rep(2000, 5)) && all(paid[c(1, 3, 5, 7, 9:23)] == 8000) && near(paid[8], 8000 * (1 - share) + 2000 * share) && share > 0 && share < 1 &&
         identical(paid_replications(scenarios, 1000), rep(1000, 28)))
times <- data.frame(task_id = sprintf("s%04d-t%04d", 1:28, 1L), scenario = 1:28, reps = 50L, started = "2000-01-01T00:10:00.000Z", finished = "2000-01-01T00:20:00.000Z",
                    job_started = "2000-01-01T00:00:00.000Z", elapsed = 110, cpu = 100, replication_seconds = 100, agreement_seconds = 10, cost = 1000)
info <- c(purpose = "test")
g <- project_mmrm(times, scenarios, info)
p <- g$`gate-projection`
hours <- function(R) (sum(paid_replications(scenarios, R)) * 2 + 280) / 3600
expect("the three readings of the projection",
       identical(names(g), c("gate-times", "gate-projection", "gate-summary")) && nrow(p) == 15L &&
         near(p$projection_hours[p$set == "runner worker-hours"], vapply(c(8000, 6000, 5000, 4000, 3000), hours, 0), 1e-9) &&
         near(p$projection_hours[p$set == "decides R"], vapply(c(8000, 6000, 5000, 4000, 3000), hours, 0) / 1024, 1e-9) &&
         near(p$with_allowance[startsWith(p$set, "posted rule")][1], 1.3 * hours(8000) / 10, 1e-9) && all(p$purpose == "test"))
item <- function(g, name) g$`gate-summary`$value[g$`gate-summary`$item == name]
expect("R is the largest that fits 1,024 workers in 4 hours with 30%", item(g, "chosen_R") == "8000" && item(g, "decision") == "R chosen" && sum(p$chosen) == 1L && p$set[p$chosen] == "decides R")
slow <- function(k) project_mmrm(transform(times, replication_seconds = 100 * k), scenarios, info)
k6 <- 4 * 1024 * 3600 / 1.3 / (2 * sum(paid_replications(scenarios, 6000)))
expect("a slower gate lowers R, and one too slow for 3,000 stops",
       item(slow(k6 * .999), "chosen_R") == "6000" && item(slow(k6 * 1.001), "chosen_R") == "5000" && item(slow(1e4), "decision") == "stop" && is.na(item(slow(1e4), "chosen_R")))

# ---- Registration (tools/sim/README.md, "Adding a study") ----------------------------------------------------------------------

studies <- utils::read.csv(file.path("tools", "sim", "studies.csv"), colClasses = "character")
own_row <- studies[studies$key == study$key, ]
expect("tools/sim/studies.csv: one row, issue 57, a protocol, this script and these pins",
       nrow(own_row) == 1L && identical(own_row$issue, "57") && identical(own_row$protocol, "TRUE") &&
         identical(own_row$script, at_file("mmrm-confirmatory-simulation.R")) && identical(own_row$pins, at_file("run-pins.csv")))
expect("the required merges: #110, #135, #137, #153, #172, the internal arguments (#186), and #143 (#201)",
       all(c("a6c771a8ddae2514bd24c5bc0c76eacf54cdef16", "d4465779d696327378d5546cd105d5a0a05b1704", "23ce059e48b76725c75024ff7af20154747567ba",
             "2ddbc9f6a5d6a49e4d4db64cf87e548afc62ce02", "70022ef29915c0206ea2732d93567764a864454e", "55125595239edd0e42dd1be595154563f76beaec",
             "e33adfb557159f3cba3833a9a9b86e54736c0195") %in% strsplit(own_row$required_ancestors, " ", fixed = TRUE)[[1]]))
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
expect("the pins: R 4.6.1 with its library's checksum, the snapshot of October 5, 2026, the reference BLAS, mmrm 0.3.18",
       identical(pin("r", "version"), "4.6.1") && nchar(pin("r", "libR_sha256")) == 64L && grepl("/2026-10-05$", pin("repos", "snapshot")) &&
         identical(pin("libraries", "blas"), "reference") && identical(pin("package", "mmrm"), mmrm_version) && identical(pin("install", "extra"), "any::pkgload any::mmrm"))
imports <- local({
  x <- unname(read.dcf("DESCRIPTION", fields = "Imports")[1, 1])
  trimws(gsub("\\(.*?\\)", "", strsplit(gsub("\n", " ", x), ",", fixed = TRUE)[[1]]))
})
base_packages <- c("stats", "utils", "methods", "grDevices", "graphics", "parallel", "tools", "splines", "stats4")
expect("the pins name every Import of the package, and mmrm's own TMB and Matrix",
       all(c(setdiff(imports, base_packages), "TMB", "Matrix") %in% pins$name[pins$kind == "package"]))
expect("the study's sourced files are part of the plan", identical(basename(study$files), c("mmrm-confirmatory-m6.R", "mmrm-confirmatory-summarize.R")))

cat(sprintf("%d tests, %d failed\n", n_tests, length(test_failures)))
if (length(test_failures)) {
  cat(paste0("  FAILED: ", test_failures), sep = "\n")
  quit(save = "no", status = 1L)
}
