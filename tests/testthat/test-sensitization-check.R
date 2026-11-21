# Pretest x Treatment adjusted and unadjusted for the pretest (issue #143;
# the decision record posted there, sections 5 and 6). The tests use small
# fixed data sets; none is a simulation study.

# Four groups, posttests lost by baseline in the control arm and at random
# in the treated arm, so that the arms' selection differs. `missing_pre`
# pretested participants with a posttest lose their pretest.
sens_data <- function(n = 60, seed = 20261121, missing_pre = 0L) {
  set.seed(seed)
  d <- expand.grid(id = seq_len(n), pretested = c(1L, 0L), treat = c(1L, 0L))
  z <- stats::rnorm(nrow(d))
  d$y_pre <- ifelse(d$pretested == 1L, round(50 + 10 * z, 2), NA)
  d$y_post <- round(50 + 2 * d$treat + 5 * z + stats::rnorm(nrow(d), sd = 8), 2)
  lost <- stats::runif(nrow(d)) < ifelse(d$treat == 0L, stats::plogis(-1 - 1.5 * z), 0.3)
  d$y_post[lost] <- NA
  if (missing_pre > 0L) {
    d$y_pre[which(d$pretested == 1L & !lost)[seq_len(missing_pre)]] <- NA
  }
  d
}

# Six groups: two treatments and a control, with the control arm losing by
# baseline.
sens_data6 <- function(n = 40, seed = 20261122) {
  set.seed(seed)
  d <- expand.grid(id = seq_len(n), pretested = c(1L, 0L), condition = c("C", "A", "B"),
                   stringsAsFactors = FALSE)
  z <- stats::rnorm(nrow(d))
  d$y_pre <- ifelse(d$pretested == 1L, round(z, 3), NA)
  d$y_post <- round(0.3 * (d$condition != "C") + 0.5 * z + stats::rnorm(nrow(d)), 3)
  lost <- stats::runif(nrow(d)) <
    ifelse(d$condition == "C", stats::plogis(-1 - 1.5 * z), ifelse(d$condition == "A", 0.3, 0.2))
  d$y_post[lost] <- NA
  d
}

# The data set of the decision record's example (part A of its draft
# checks, seed 20261106; final/scripts143/example143.R in the project's
# records): 200 per group, loss by baseline in both control groups and at
# random, at the same rate, in both treated groups.
sens_record_data <- function() {
  set.seed(20261106)
  grp <- expand.grid(P = c(1, 0), T = c(1, 0))
  d <- do.call(rbind, lapply(seq_len(nrow(grp)), function(i) {
    data.frame(P = grp$P[i], T = grp$T[i], id = seq_len(200))
  }))
  d$z <- stats::rnorm(nrow(d))
  d$x <- d$z
  d$y <- 0.5 * d$z + sqrt(1 - 0.5^2) * stats::rnorm(nrow(d))
  p_sel <- stats::plogis(-1 - 1.5 * d$z)
  rate <- mean(p_sel[d$T == 0])
  p_loss <- ifelse(d$T == 0, p_sel, rate)
  d$lost <- stats::rbinom(nrow(d), 1, p_loss) == 1
  d$x[d$P == 0] <- NA
  d$y_post <- ifelse(d$lost, NA, d$y)
  d
}

# The selection shift of one arm and its influence-function standard error
# (Stefanski & Boos, 2002), computed by hand: `x` every observed pretest of
# the arm, `kept` those analyzed.
hand_shift <- function(x, kept) {
  N <- length(x)
  n <- sum(kept)
  infl <- kept * (x - mean(x[kept])) * N / n - (x - mean(x))
  c(shift = mean(x[kept]) - mean(x), se = sqrt(sum(infl^2) / (N * (N - 1))))
}

# A contrast of an lm() fit with its HC3 standard error, t interval, and
# p-value.
hand_contrast <- function(fit, L, level = 0.95) {
  V <- sandwich::vcovHC(fit, type = "HC3")
  est <- sum(L * stats::coef(fit))
  se <- sqrt(as.numeric(t(L) %*% V %*% L))
  df <- stats::df.residual(fit)
  q <- stats::qt(1 - (1 - level) / 2, df)
  c(estimate = est, std.error = se, df = df, p.value = 2 * stats::pt(-abs(est / se), df),
    conf.low = est - q * se, conf.high = est + q * se)
}

test_that("the gap equals -b times the completers' pretest difference under \"drop\" and \"indicator\"", {
  d <- sens_data()
  for (handling in c("drop", "indicator")) {
    fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d, missing_pretest = handling)
    g <- fit$sensitization_check$gap
    analyzed <- !is.na(d$y_post) & d$pretested == 1L
    xbar_t <- mean(d$y_pre[analyzed & d$treat == 1L])
    xbar_c <- mean(d$y_pre[analyzed & d$treat == 0L])
    expect_lte(abs(g$gap + g$slope * (xbar_t - xbar_c)), 1e-8)
    expect_lte(abs(g$pretest_difference - (g$randomization + g$selection)), 1e-12)
    expect_true(is.na(g$indicator_part))
  }
})

test_that("with pretested participants kept by the indicator, the gap takes the form of #142's identity", {
  d <- sens_data(missing_pre = 6L)
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                                          missing_pretest = "indicator"))
  sc <- fit$sensitization_check
  g <- sc$gap
  analyzed <- !is.na(d$y_post) & d$pretested == 1L
  share <- function(t) mean(!is.na(d$y_pre[analyzed & d$treat == t]))
  xbar <- function(t) mean(d$y_pre[analyzed & d$treat == t], na.rm = TRUE)
  center <- fit$pretest_mean
  gamma <- stats::coef(lm(y_post ~ treat * pretested + pre_c + miss,
                          data = transform(d[!is.na(d$y_post), ],
                                           pre_c = ifelse(pretested == 1L & !is.na(y_pre),
                                                          y_pre - center, 0),
                                           miss = as.integer(pretested == 1L & is.na(y_pre)))))
  b <- gamma[["pre_c"]]
  form <- -b * (share(1L) * (xbar(1L) - center) - share(0L) * (xbar(0L) - center)) +
    gamma[["miss"]] * ((1 - share(0L)) - (1 - share(1L)))
  expect_lte(abs(g$gap - form), 1e-8)
  expect_lte(abs(g$gap - (-g$slope * g$pretest_difference + g$indicator_part)), 1e-10)
  expect_identical(sc$bias_reason, "indicator")
  expect_true(is.na(g$bias) && is.na(g$randomization) && is.na(g$bias_se_fixed))
  text <- .sensitization_block(fit)
  expect_true(any(grepl("gamma x (share without a pretest, control - treated)", text, fixed = TRUE)))
  expect_true(any(grepl("so it is not given", text, fixed = TRUE)))
  # Under "drop" the same data give the plain identity over those with a
  # pretest.
  drop <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  gd <- drop$sensitization_check$gap
  keep <- analyzed & !is.na(d$y_pre)
  expect_lte(abs(gd$gap + gd$slope * (mean(d$y_pre[keep & d$treat == 1L]) -
                                       mean(d$y_pre[keep & d$treat == 0L]))), 1e-8)
})

test_that("the element agrees with lm(), sandwich, and the shifts computed by hand", {
  d <- sens_data()
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)
  sc <- fit$sensitization_check
  cc <- d[!is.na(d$y_post), ]
  center <- mean(cc$y_pre[cc$pretested == 1L])
  cc$pre_c <- ifelse(cc$pretested == 1L, cc$y_pre - center, 0)
  ma <- lm(y_post ~ treat * pretested + pre_c, data = cc)
  mu <- lm(y_post ~ treat * pretested, data = cc)
  L_ma <- c(0, 0, 0, 0, 1)
  L_mu <- c(0, 0, 0, 1)
  a <- hand_contrast(ma, L_ma)
  u <- hand_contrast(mu, L_mu)
  e <- sc$estimates
  for (name in names(a)) {
    expect_equal(e[[name]][e$analysis == "adjusted"], unname(a[[name]]), tolerance = 1e-10)
    expect_equal(e[[name]][e$analysis == "unadjusted"], unname(u[[name]]), tolerance = 1e-10)
  }
  expect_identical(e$primary, c(TRUE, FALSE))
  # The unadjusted row is that of the fit without the pretest.
  without <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_equal(unlist(e[2, .solomon_effect_columns[-1]]),
               unlist(without$effects[2, .solomon_effect_columns[-1]]), tolerance = 1e-12)

  g <- sc$gap
  b <- stats::coef(ma)[["pre_c"]]
  vb <- sandwich::vcovHC(ma, type = "HC3")["pre_c", "pre_c"]
  expect_equal(g$slope, b, tolerance = 1e-10)
  expect_equal(g$slope_se, sqrt(vb), tolerance = 1e-10)
  pre <- d$pretested == 1L
  st <- hand_shift(d$y_pre[pre & d$treat == 1L], !is.na(d$y_post[pre & d$treat == 1L]))
  sc0 <- hand_shift(d$y_pre[pre & d$treat == 0L], !is.na(d$y_post[pre & d$treat == 0L]))
  expect_equal(sc$arms$shift, unname(c(sc0[["shift"]], st[["shift"]])), tolerance = 1e-10)
  expect_equal(sc$arms$shift_se, unname(c(sc0[["se"]], st[["se"]])), tolerance = 1e-10)
  selection <- st[["shift"]] - sc0[["shift"]]
  randomization <- mean(d$y_pre[pre & d$treat == 1L]) - mean(d$y_pre[pre & d$treat == 0L])
  expect_equal(g$selection, selection, tolerance = 1e-10)
  expect_equal(g$randomization, randomization, tolerance = 1e-10)
  bias <- -b * selection
  se_fixed <- abs(b) * sqrt(st[["se"]]^2 + sc0[["se"]]^2)
  se_delta <- sqrt(se_fixed^2 + selection^2 * vb)
  z <- stats::qnorm(0.975)
  expect_equal(g$bias, bias, tolerance = 1e-10)
  expect_equal(g$bias_se_fixed, se_fixed, tolerance = 1e-10)
  expect_equal(g$bias_se_delta, se_delta, tolerance = 1e-10)
  expect_equal(c(g$bias_conf_low_fixed, g$bias_conf_high_fixed),
               bias + c(-1, 1) * z * se_fixed, tolerance = 1e-10)
  expect_equal(c(g$bias_conf_low_delta, g$bias_conf_high_delta),
               bias + c(-1, 1) * z * se_delta, tolerance = 1e-10)
  expect_equal(g$sd_posttest, stats::sigma(mu), tolerance = 1e-10)
  expect_equal(g$bias_sd, bias / stats::sigma(mu), tolerance = 1e-10)
  xa <- cc$y_pre[cc$pretested == 1L & cc$treat == 1L]
  xc <- cc$y_pre[cc$pretested == 1L & cc$treat == 0L]
  sp <- sqrt(((length(xa) - 1) * var(xa) + (length(xc) - 1) * var(xc)) /
               (length(xa) + length(xc) - 2))
  hedges <- (1 - 3 / (4 * (length(xa) + length(xc)) - 9)) * (mean(xa) - mean(xc)) / sp
  expect_equal(g$g, hedges, tolerance = 1e-10)
  # The descriptive tests.
  lost <- is.na(d$y_post)
  expect_equal(sc$tests$loss_by_condition[["p.value"]],
               stats::fisher.test(table(d$treat, lost))$p.value, tolerance = 1e-12)
  expect_equal(sc$tests$equal_shifts[["statistic"]],
               (st[["shift"]] - sc0[["shift"]])^2 / (st[["se"]]^2 + sc0[["se"]]^2),
               tolerance = 1e-10)
  # The raw pretest effects are those of the fit without the pretest.
  expect_equal(sc$raw_pretest_effects$estimate,
               without$effects$estimate[5:7], tolerance = 1e-12)
  expect_true(sc$missing)
  expect_null(sc$bias_reason)
})

test_that("the print gives the decision record's example", {
  d <- sens_record_data()
  fit <- fit_solomon_glm(y_post, T, P, x, data = d)
  block <- .sensitization_block(fit)
  # The record's example, from final/scripts143/example143.R. The fit's
  # own interval for the adjusted contrast uses the t reference of the
  # effects table, so its upper limit prints 0.59, where the record's
  # script, with the normal reference, gave 0.58 (0.5854 and 0.5846).
  expect_identical(block[1:6], c(
    "Pretest x Treatment with missing posttests (issue #143)",
    "                           estimate   95% CI (HC3, the fit's covariance)",
    "  Adjusted (primary)           0.27   [-0.05, 0.59]",
    "  Unadjusted 2 x 2             0.17   [-0.16, 0.50]",
    "  Difference 0.10 = -b x (completers' mean pretest, treated - control)",
    "                  = -0.38 x (-0.26)."
  ))
  text <- gsub("\\s+", " ", paste(block[-(1:6)], collapse = " "))
  expect_match(text, paste("The pretest difference -0.26 is 0.02 from randomization and -0.28",
                           "from selection by arm (selection shift 0.05 in the treated arm,",
                           "0.33 in the control arm)."), fixed = TRUE)
  expect_match(text, paste("If both pretest conditions lost alike within each treatment arm,",
                           "the adjusted test is off by 0.11, 0.11 outcome SD (95% CI for this",
                           "bias, treating b as fixed: 0.05 to 0.16); the What Works",
                           "Clearinghouse (2022, p. 40) counts 0.05 SD of attrition bias as",
                           "high."), fixed = TRUE)
  expect_match(text, "The data cannot tell which holds (Campbell, 1957, p. 305).", fixed = TRUE)
  g <- fit$sensitization_check$gap
  # The record's I-delta interval, 0.04 to 0.17.
  expect_identical(round(c(g$bias_conf_low_delta, g$bias_conf_high_delta), 2), c(0.04, 0.17))
  expect_identical(round(c(g$bias, g$bias_se_fixed, g$bias_se_delta), 4),
                   c(0.1059, 0.0275, 0.0315))
  # The printed interval is the one .sensitization_interval names.
  expect_identical(.sensitization_interval, "fixed")
  # The block follows the pretest-center block in the print.
  printed <- utils::capture.output(print(fit))
  expect_gt(match(block[1], printed), match("Missing posttests and the pretest effects", printed))
  summary_printed <- utils::capture.output(print(summary(fit)))
  expect_true(all(block %in% summary_printed))
})

test_that("with every posttest observed, one sentence gives both contrasts", {
  d <- sens_data()
  set.seed(20261123)
  d$y_post[is.na(d$y_post)] <- round(stats::rnorm(sum(is.na(d$y_post)), 50, 10), 2)
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)
  block <- .sensitization_block(fit)
  expect_true(startsWith(block[1], "Pretest x Treatment unadjusted for the pretest"))
  expect_false(any(grepl("Difference", block)))
  expect_false(fit$sensitization_check$missing)
  # No selection: I is 0 with no sampling error.
  expect_identical(fit$sensitization_check$gap$selection, 0)
})

test_that("without the pretested dropouts' rows, the element gives no I and says why", {
  d <- sens_record_data()
  d <- d[!(d$P == 1 & d$lost), ]
  fit <- fit_solomon_glm(y_post, T, P, x, data = d)
  sc <- fit$sensitization_check
  expect_identical(sc$bias_reason, "no_pretested_dropouts")
  g <- sc$gap
  expect_true(all(is.na(unlist(g[c("bias", "bias_se_fixed", "bias_se_delta", "selection",
                                   "randomization", "bias_conf_low_fixed",
                                   "bias_conf_low_delta")]))))
  # The identity still holds.
  analyzed <- !is.na(d$y_post) & d$P == 1
  expect_lte(abs(g$gap + g$slope * (mean(d$x[analyzed & d$T == 1]) -
                                     mean(d$x[analyzed & d$T == 0]))), 1e-8)
  text <- paste(.sensitization_block(fit), collapse = " ")
  expect_match(text, "No pretested participant without a posttest is in the data", fixed = TRUE)
  expect_match(text, "Keep a row for every randomized participant", fixed = TRUE)
  expect_no_match(text, "off by")
})

test_that("several treatments give each comparison's gap and I against the control", {
  d <- sens_data6()
  fit <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d)
  sc <- fit$sensitization_check
  expect_identical(sc$gap$comparison, c("A vs C", "B vs C"))
  cc <- d[!is.na(d$y_post), ]
  center <- mean(cc$y_pre[cc$pretested == 1L])
  cc$pre_c <- ifelse(cc$pretested == 1L, cc$y_pre - center, 0)
  cc$tA <- as.integer(cc$condition == "A")
  cc$tB <- as.integer(cc$condition == "B")
  ma <- lm(y_post ~ (tA + tB) * pretested + pre_c, data = cc)
  mu <- lm(y_post ~ (tA + tB) * pretested, data = cc)
  b <- stats::coef(ma)[["pre_c"]]
  pre <- d$pretested == 1L
  shift <- function(l) hand_shift(d$y_pre[pre & d$condition == l],
                                  !is.na(d$y_post[pre & d$condition == l]))
  s <- lapply(c(C = "C", A = "A", B = "B"), shift)
  for (k in c("A", "B")) {
    r <- sc$gap[sc$gap$comparison == paste(k, "vs C"), ]
    term <- paste0("t", k, ":pretested")
    expect_equal(r$gap, stats::coef(ma)[[term]] - stats::coef(mu)[[term]], tolerance = 1e-10)
    xbar <- function(l) mean(cc$y_pre[cc$pretested == 1L & cc$condition == l])
    expect_lte(abs(r$gap + b * (xbar(k) - xbar("C"))), 1e-8)
    expect_equal(r$bias, -b * (s[[k]][["shift"]] - s$C[["shift"]]), tolerance = 1e-10)
    expect_equal(r$bias_se_fixed, abs(b) * sqrt(s[[k]][["se"]]^2 + s$C[["se"]]^2),
                 tolerance = 1e-10)
    u <- sc$estimates[sc$estimates$comparison == paste(k, "vs C") &
                        sc$estimates$analysis == "unadjusted", ]
    expect_equal(u$estimate, stats::coef(mu)[[term]], tolerance = 1e-10)
  }
  text <- paste(.sensitization_block(fit), collapse = " ")
  expect_match(text, "A vs C: difference", fixed = TRUE)
  expect_match(text, "for B vs C", fixed = TRUE)
  # With "unadjusted", the Pretest x Treatment rows, their adjusted
  # p-values, and the omnibus test of Pretest x Condition are those of the
  # fit without the pretest on the same participants.
  un <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d,
                        sensitization_contrast = "unadjusted")
  without <- fit_solomon_glm(y_post, condition, pretested, control = "C", data = d)
  pxt <- un$effects$contrast == "Pretest x Treatment"
  expect_equal(un$effects[pxt, c(.solomon_effect_columns[-1], "p.adjusted")],
               without$effects[without$effects$contrast == "Pretest x Treatment",
                               c(.solomon_effect_columns[-1], "p.adjusted")],
               tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(un$omnibus[2, ], without$omnibus[2, ], tolerance = 1e-12, ignore_attr = TRUE)
  expect_equal(un$effects[!pxt, ], fit$effects[!pxt, ], ignore_attr = TRUE)
  expect_identical(un$sensitization_check$contrast, "unadjusted")
})

test_that("sensitization_contrast = \"unadjusted\" fills the row of effects and says so", {
  d <- sens_data()
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)
  un <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                        sensitization_contrast = "unadjusted")
  without <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_equal(un$effects[2, ], without$effects[2, ], tolerance = 1e-12, ignore_attr = TRUE)
  expect_identical(un$effects[-2, ], fit$effects[-2, ])
  expect_identical(un$coefficients, fit$coefficients)
  expect_identical(un$sensitization_check$estimates$primary, c(FALSE, TRUE))
  text <- gsub("\\s+", " ", paste(.sensitization_block(un), collapse = " "))
  expect_match(text, "Unadjusted 2 x 2 (primary)", fixed = TRUE)
  expect_match(text, "it is not the difference of the pretest effects at the center", fixed = TRUE)
  expect_match(text, "difference of the raw pretest effects", fixed = TRUE)
  # perm_solomon(), equivalence_solomon(), and plot_sensitization() use and
  # name it.
  p <- perm_solomon(un, "Pretest x Treatment", reps = 49, seed = 20261124)
  q <- perm_solomon(without, "Pretest x Treatment", reps = 49, seed = 20261124)
  expect_identical(p$sensitization_contrast, "unadjusted")
  expect_equal(p$estimate, q$estimate, tolerance = 1e-12)
  expect_identical(p$p_perm, q$p_perm)
  expect_true(any(grepl("unadjusted 2 x 2 contrast", utils::capture.output(print(p)))))
  e <- equivalence_solomon(un, bounds = 5, contrast = "Pretest x Treatment")
  expect_identical(e$sensitization_contrast, "unadjusted")
  expect_equal(e$estimate, without$effects$estimate[2], tolerance = 1e-12)
  expect_true(any(grepl("unadjusted 2 x 2", utils::capture.output(print(e)), fixed = TRUE)))
  plot <- plot_sensitization(un)
  expect_match(plot$labels$caption, "the means are not adjusted for the pretest", fixed = TRUE)
  expect_match(plot$labels$subtitle,
               formatC(without$effects$estimate[2], format = "f", digits = 2), fixed = TRUE)
})

test_that("under CR2 the bias is printed without an interval, and both intervals are NA", {
  d <- sens_data()
  d$site <- rep(seq_len(24), length.out = nrow(d))
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d, robust = "CR2",
                         cluster = site)
  sc <- fit$sensitization_check
  expect_identical(sc$interval_reason, "CR2")
  expect_true(is.finite(sc$gap$bias))
  expect_true(all(is.na(unlist(sc$gap[c("bias_se_fixed", "bias_se_delta",
                                        "bias_conf_low_fixed", "bias_conf_high_delta")]))))
  without <- fit_solomon_glm(y_post, treat, pretested, data = d, robust = "CR2", cluster = site)
  expect_equal(unlist(sc$estimates[2, .solomon_effect_columns[-1]]),
               unlist(without$effects[2, .solomon_effect_columns[-1]]), tolerance = 1e-10)
  text <- paste(.sensitization_block(fit), collapse = " ")
  expect_match(text, "no interval: the fit is clustered", fixed = TRUE)
})

test_that("under HC3 both intervals are NA when b's standard error is undefined", {
  d <- sens_data(n = 20)
  # The pretest varies within the pretested groups only through one
  # participant, who is then at leverage 1 (issue #173).
  d$y_pre[d$pretested == 1L] <- 50
  first <- which(d$pretested == 1L & !is.na(d$y_post))[1]
  d$y_pre[first] <- 60
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  g <- fit$sensitization_check$gap
  expect_true(is.na(g$slope_se))
  expect_true(all(is.na(unlist(g[c("bias_se_fixed", "bias_se_delta", "bias_conf_low_fixed",
                                   "bias_conf_low_delta")]))))
  expect_true(is.finite(g$bias))
})

test_that("outside the linear model the two estimates come without the gap", {
  d <- sens_data()
  # Outcomes that depend weakly on the pretest, so that the identity links
  # keep every fitted mean inside its range.
  set.seed(20261128)
  pz <- ifelse(is.na(d$y_pre), 0, (d$y_pre - 50) / 100)
  d$passed <- ifelse(is.na(d$y_post), NA,
                     stats::rbinom(nrow(d), 1, 0.35 + 0.1 * d$treat + 0.5 * pz))
  d$count <- ifelse(is.na(d$y_post), NA, stats::rpois(nrow(d), 20 + 2 * d$treat + 10 * pz))
  for (family in list(stats::binomial("identity"), stats::poisson("identity"),
                      stats::poisson())) {
    fit <- suppressWarnings(fit_solomon_glm(
      if (family$family == "binomial") passed else count, treat, pretested, y_pre,
      data = d, family = family))
    sc <- fit$sensitization_check
    expect_null(sc$gap)
    expect_identical(sc$bias_reason, "link")
    text <- paste(trimws(.sensitization_block(fit)), collapse = " ")
    expect_match(text, "the identity that splits it holds for the linear model only", fixed = TRUE)
    expect_no_match(text, "Difference")
    if (family$link == "log") expect_match(text, "(log scale)", fixed = TRUE)
    un <- suppressWarnings(fit_solomon_glm(
      if (family$family == "binomial") passed else count, treat, pretested, y_pre,
      data = d, family = family, sensitization_contrast = "unadjusted"))
    expect_identical(un$sensitization_check$contrast, "unadjusted")
  }
  logit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, data = d,
                                            family = stats::binomial()))
  text <- paste(.sensitization_block(logit), collapse = " ")
  expect_match(text, "not given on the logit link", fixed = TRUE)
  expect_match(text, "marginal_solomon()", fixed = TRUE)
  expect_error(fit_solomon_glm(passed, treat, pretested, y_pre, data = d,
                               family = stats::binomial(), sensitization_contrast = "unadjusted"),
               class = "solomonR_sensitization_contrast_error")
  expect_error(fit_solomon_glm(passed, treat, pretested, y_pre, data = d,
                               family = stats::binomial(), sensitization_contrast = "unadjusted"),
               "marginal_solomon()", fixed = TRUE)
})

test_that("with covariates the gap is exact and neither the split nor I is given", {
  d <- sens_data()
  set.seed(20261125)
  d$age <- round(stats::rnorm(nrow(d), 30, 5))
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = "age", data = d)
  sc <- fit$sensitization_check
  expect_identical(sc$bias_reason, "covariates")
  g <- sc$gap
  cc <- d[!is.na(d$y_post), ]
  cc$pre_c <- ifelse(cc$pretested == 1L, cc$y_pre - fit$pretest_mean, 0)
  delta <- stats::coef(lm(pre_c ~ treat * pretested + age, data = cc))[["treat:pretested"]]
  expect_equal(g$pretest_difference, delta, tolerance = 1e-10)
  expect_lte(abs(g$gap + g$slope * g$pretest_difference), 1e-8)
  expect_true(is.na(g$bias) && is.na(g$selection))
  expect_match(paste(.sensitization_block(fit), collapse = " "),
               "derived for the model without covariates", fixed = TRUE)
})

test_that("the comparator's warnings are given once, with the fit's", {
  w1 <- simpleWarning("fitted probabilities numerically 0 or 1 occurred")
  w2 <- simpleWarning("algorithm did not converge")
  merged <- .merge_warnings(list(w1), list(w1, w2, w2))
  expect_identical(vapply(merged, conditionMessage, ""),
                   c("fitted probabilities numerically 0 or 1 occurred",
                     "algorithm did not converge"))
})

test_that("fit_solomon_mmrm() gives both contrasts and I_t at each occasion", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  fit <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
  sc <- fit$sensitization_check
  analyzed_ids <- unique(long$id[!is.na(long$y_post)])
  without <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion,
                              data = long[long$id %in% analyzed_ids, ])
  rows <- without$effects$contrast %in% c("Pretest x Treatment", "Change in Pretest x Treatment")
  u <- sc$estimates[sc$estimates$analysis == "unadjusted", ]
  ref <- without$effects[rows, ]
  ref <- ref[match(paste(u$occasion, u$contrast), paste(ref$occasion, ref$contrast)), ]
  expect_equal(u$estimate, ref$estimate, tolerance = 1e-6)
  expect_equal(u$std.error, ref$std.error, tolerance = 1e-6)
  a <- sc$estimates[sc$estimates$analysis == "adjusted", ]
  ref_a <- fit$effects[match(paste(a$occasion, a$contrast),
                             paste(fit$effects$occasion, fit$effects$contrast)), ]
  expect_equal(a$estimate, ref_a$estimate)
  # The shifts by who the fit excludes, the slopes, and I_t.
  person <- long[!duplicated(long$id), ]
  pre <- person$pretested == 1L
  shift <- function(t) hand_shift(person$y_pre[pre & person$treat == t],
                                  person$id[pre & person$treat == t] %in% analyzed_ids)
  st <- shift(1L)
  s0 <- shift(0L)
  expect_equal(sc$arms$shift, unname(c(s0[["shift"]], st[["shift"]])), tolerance = 1e-10)
  expect_equal(sc$gap$slope, unname(fit$pretest_slope), tolerance = 1e-8)
  selection <- st[["shift"]] - s0[["shift"]]
  expect_equal(sc$gap$bias, -unname(fit$pretest_slope) * selection, tolerance = 1e-8)
  se_fixed <- abs(sc$gap$slope) * sqrt(st[["se"]]^2 + s0[["se"]]^2)
  expect_equal(sc$gap$bias_se_fixed, se_fixed, tolerance = 1e-8)
  expect_equal(sc$gap$bias_se_delta, sqrt(se_fixed^2 + selection^2 * sc$gap$slope_se^2),
               tolerance = 1e-10)
  expect_true(all(sc$gap$slope_se > 0))
  expect_equal(sc$gap$gap, a$estimate[a$contrast == "Pretest x Treatment"] -
                 u$estimate[u$contrast == "Pretest x Treatment"], tolerance = 1e-10)
  printed <- utils::capture.output(print(fit))
  expect_true("Pretest x Treatment with missing posttests (issue #143)" %in% printed)
  expect_true(any(grepl("with intermittent loss these are approximate", printed)))
  r <- report_solomon(fit)
  expect_true(any(grepl("Pretest x Treatment, unadjusted", r$table$contrast, fixed = TRUE)))
  expect_true(any(grepl("for its change from occasion 1 to occasion 2", r$results, fixed = TRUE)))
})

test_that("marginal_solomon() gives the unadjusted 2 x 2 contrasts of the observed proportions", {
  d <- sens_data(n = 100)
  d$passed <- as.integer(d$y_post > 52)
  fit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, data = d,
                                          family = stats::binomial()))
  m <- marginal_solomon(fit, scale = "difference", method = "delta")
  sc <- m$sensitization_check
  u <- sc$estimates[sc$estimates$analysis == "unadjusted", ]
  p <- tapply(d$passed, list(d$pretested, d$treat), mean, na.rm = TRUE)
  expect_equal(u$estimate[u$contrast == "Pretest x Treatment"],
               (p["1", "1"] - p["1", "0"]) - (p["0", "1"] - p["0", "0"]), tolerance = 1e-10)
  expect_equal(u$estimate[u$contrast == "Treatment | pretested"], p["1", "1"] - p["1", "0"],
               tolerance = 1e-10)
  without <- marginal_solomon(suppressWarnings(fit_solomon_glm(
    passed, treat, pretested, data = d, family = stats::binomial())),
    scale = "difference", method = "delta")
  w <- without$effects[match(u$contrast, without$effects$contrast), ]
  expect_equal(u$std.error, w$std.error, tolerance = 1e-10)
  s <- sc$estimates[sc$estimates$analysis == "standardized", ]
  expect_equal(s$estimate, m$effects$estimate[match(s$contrast, m$effects$contrast)])
  printed <- utils::capture.output(print(m))
  expect_true(any(grepl("standardized and unadjusted (issue #143)", printed, fixed = TRUE)))
  expect_true(any(grepl("No bias of the adjusted contrasts is given", printed, fixed = TRUE)))
  r <- report_solomon(m)
  expect_true(any(grepl("From the observed proportions, unadjusted for the pretest",
                        r$results, fixed = TRUE)))
  expect_true("Pretest x Treatment, unadjusted" %in% r$table$contrast)
})

test_that("check_solomon_missing() gives the selection by arm, the raw contrast, and the new items", {
  d <- sens_data()
  set.seed(20261126)
  d$age <- round(stats::rnorm(nrow(d), 30, 5))
  x <- check_solomon_missing(y_post, treat, pretested, y_pre, data = d, covariates = "age")
  lost <- is.na(d$y_post)
  # Item 1: Fisher's test of loss by condition.
  expect_equal(x$attrition$condition_p.value,
               stats::fisher.test(table(d$treat, lost))$p.value, tolerance = 1e-12)
  expect_identical(x$attrition$condition_test, "exact")
  # Item 3: the selection by arm and I, from the HC3 fit without covariates.
  fit <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d)
  g <- fit$sensitization_check$gap
  s <- x$selection_by_arm
  expect_equal(s$bias, g$bias, tolerance = 1e-12)
  expect_equal(s$bias_conf_low_fixed, g$bias_conf_low_fixed, tolerance = 1e-12)
  pre <- d$pretested == 1L
  xa <- d$y_pre[pre & d$treat == 1L]
  xc <- d$y_pre[pre & d$treat == 0L]
  sp <- sqrt(((length(xa) - 1) * var(xa) + (length(xc) - 1) * var(xc)) /
               (length(xa) + length(xc) - 2))
  expect_equal(s$selection_sd, g$selection / sp, tolerance = 1e-12)
  expect_identical(s$g_band, if (abs(g$g) <= 0.05) "0.05 or less" else
    if (abs(g$g) <= 0.25) "above 0.05 to 0.25" else "above 0.25")
  # The raw Pretest x Treatment beside the adjusted one.
  rs <- x$raw_sensitization
  expect_identical(rs$analysis, c("adjusted", "raw"))
  without <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_equal(rs$estimate, c(fit$effects$estimate[2], without$effects$estimate[2]),
               tolerance = 1e-12)
  # Item 6 by condition.
  cv <- x$covariates_by_condition$age
  kept <- !lost
  m1 <- mean(d$age[kept & pre & d$treat == 1L])
  m0 <- mean(d$age[kept & pre & d$treat == 0L])
  expect_equal(cv$mean[cv$pretested == 1L], c(m0, m1), tolerance = 1e-12)
  expect_true(is.finite(cv$g[cv$pretested == 1L & cv$condition == "treatment"]))
  printed <- utils::capture.output(print(x))
  text <- gsub("\\s+", " ", paste(printed, collapse = " "))
  expect_match(text, "Fisher's exact test of loss by condition", fixed = TRUE)
  expect_match(text, "Selection by arm, the difference of the selection shifts", fixed = TRUE)
  expect_match(text, "These are descriptions: no test decides what is shown.", fixed = TRUE)
  expect_match(text, "Pretest x Treatment, raw", fixed = TRUE)
  expect_match(text, "and neither can their selection by arm", fixed = TRUE)
  expect_match(text, "Among those with a posttest, by condition:", fixed = TRUE)
})

test_that("check_solomon_missing() gives the raw comparison whenever a posttest is missing", {
  # Loss at random in every group: the Wald test of equal shifts, which
  # gated the raw comparison before #143, has no reason to reject.
  set.seed(20261127)
  d <- expand.grid(id = seq_len(40), pretested = c(1L, 0L), treat = c(1L, 0L))
  d$y_pre <- ifelse(d$pretested == 1L, round(stats::rnorm(nrow(d), 50, 10), 1), NA)
  d$y_post <- round(stats::rnorm(nrow(d), 50, 10), 1)
  d$y_post[seq(3, nrow(d), by = 7)] <- NA
  x <- check_solomon_missing(y_post, treat, pretested, y_pre, data = d)
  expect_false(isTRUE(x$selection_differ))
  expect_false(is.null(x$raw_pretest_effects))
  expect_false(is.null(x$raw_sensitization))
  # With the pretested dropouts' rows removed, the selection is not
  # estimable, and the print says so.
  d2 <- d[!(d$pretested == 1L & is.na(d$y_post)), ]
  x2 <- check_solomon_missing(y_post, treat, pretested, y_pre, data = d2)
  expect_identical(x2$selection_bias_reason, "no_pretested_dropouts")
  expect_true(any(grepl("Selection by arm: no pretested participant without a posttest",
                        utils::capture.output(print(x2)), fixed = TRUE)))
})

test_that("report_solomon() gives both contrasts and no verdict when they disagree", {
  d <- sens_record_data()
  fit <- fit_solomon_glm(y_post, T, P, x, data = d)
  r <- report_solomon(fit)
  expect_identical(r$table$contrast[2:3], c("Pretest x Treatment",
                                            "Pretest x Treatment, unadjusted"))
  expect_equal(r$table$estimate[3], fit$sensitization_check$estimates$estimate[2])
  expect_true(any(grepl(
    "Unadjusted for the pretest (the 2 x 2 analysis of the posttests), the Pretest x Treatment interaction was 0.17",
    r$results, fixed = TRUE)))
  # Both intervals include 0 and the signs agree here: no disagreement.
  expect_false(any(grepl("No verdict on pretest sensitization", r$results, fixed = TRUE)))
  # A disagreement: the adjusted interval excludes 0, the unadjusted does not.
  sc <- fit$sensitization_check
  sc$estimates$conf.low[1] <- 0.01
  text <- .report_sensitization_sentences(sc, 0.95, 2, FALSE)
  expect_true(any(grepl(paste("Whether the Pretest x Treatment interaction differs from zero",
                              "therefore depends on the adjustment for the pretest."),
                        text, fixed = TRUE)))
  expect_true(any(grepl("No verdict on pretest sensitization follows from either test alone",
                        text, fixed = TRUE)))
  # With every posttest observed, no disagreement sentence is given.
  sc$missing <- FALSE
  expect_length(.report_sensitization_sentences(sc, 0.95, 2, FALSE), 1L)
  # On the logit link, the report says why no unadjusted contrast is given.
  d$passed <- as.integer(d$y_post > 0)
  logit <- suppressWarnings(fit_solomon_glm(passed, T, P, x, data = d,
                                            family = stats::binomial()))
  rl <- report_solomon(logit)
  expect_false(any(grepl("unadjusted", rl$table$contrast)))
  expect_true(any(grepl("is not reported on the logit link", rl$results, fixed = TRUE)))
})

test_that("analysis_plan_solomon() states which Pretest x Treatment is primary", {
  p <- analysis_plan_solomon()
  text <- paste(p$text, collapse = "\n")
  expect_match(text, "**Which Pretest x Treatment is primary.** The Pretest x Treatment contrast adjusted for the pretest is primary", fixed = TRUE)
  expect_match(text, "The choice is made before the data are seen", fixed = TRUE)
  expect_match(text, "groups = 4)` (experimental)", fixed = TRUE)
  expect_identical(p$settings$sensitization_contrast, "adjusted")
  u <- analysis_plan_solomon(sensitization_contrast = "unadjusted")
  utext <- paste(u$text, collapse = "\n")
  expect_match(utext, "fit_solomon_glm(y_post, treat, pretested, y_pre, sensitization_contrast = \"unadjusted\")", fixed = TRUE)
  expect_match(utext, "unadjusted for the pretest, the 2 x 2 analysis of the posttests, is primary",
               fixed = TRUE)
  expect_no_match(utext, "groups = 4)` (experimental)", fixed = TRUE)
  expect_match(utext, "What Works Clearinghouse. (2022).", fixed = TRUE)
  expect_match(utext, "International Conference on Harmonisation", fixed = TRUE)
})

test_that("with the default, every element of the base's results is unchanged", {
  # fixtures/sensitization-base.rds holds results computed by the base of
  # the implementing pull request (c1df6f8), before sensitization_contrast
  # and sensitization_check were added; fixtures/sensitization-base.R made
  # it and defines the calls. Every element that the base returned must be
  # the same, with the default and with sensitization_contrast =
  # "adjusted": identical() on the platform that made the file, and within
  # the fits' tolerance elsewhere.
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  stored <- readRDS(test_path("fixtures", "sensitization-base.rds"))
  same_platform <- identical(stored$platform, sensitization_base_platform())
  tolerance <- function(name) {
    if (grepl("negative binomial|mmrm", name)) 1e-5
    else if (grepl("binomial|poisson|marginal", name)) 1e-6
    else 1e-8
  }
  runs <- list(default = list(), adjusted = list(sensitization_contrast = "adjusted"))
  for (run in names(runs)) {
    now <- suppressWarnings(sensitization_base_results(stored$data, runs[[run]]))
    if (!requireNamespace("mmrm", quietly = TRUE)) {
      stored$results <- stored$results[!startsWith(names(stored$results), "mmrm")]
    }
    expect_setequal(names(now), names(stored$results))
    expect_gte(length(now), 150L)
    for (name in names(stored$results)) {
      for (part in names(stored$results[[name]])) {
        ref <- stored$results[[name]][[part]]
        got <- now[[name]][[part]]
        info <- paste(run, name, part)
        if (same_platform || part == "warnings") {
          expect_identical(got, ref, info = info)
        } else {
          expect_equal(got, ref, tolerance = tolerance(name), info = info)
        }
      }
    }
  }
})

test_that("fits saved by the base print, summarize, report, tidy, and plot as before", {
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  stored <- readRDS(test_path("fixtures", "sensitization-base.rds"))
  # Identical on the platform that made the fixture; elsewhere, numbers
  # recomputed from the stored fits may differ in the last digits, so they
  # are compared within the tolerances of the test above, as for the saved
  # fits of #142.
  same_platform <- identical(stored$platform, sensitization_base_platform())
  tolerance <- function(name) if (name %in% c("logit", "marginal")) 1e-6 else 1e-8
  expect_named(stored$objects, c("glm", "glm_indicator", "logit", "ngroup", "marginal"))
  for (name in names(stored$objects)) {
    x <- stored$objects[[name]]
    expect_null(x$sensitization_check)
    now <- suppressWarnings(missing_pretest_output(x))
    ref <- stored$objects_output[[name]]
    expect_named(now, names(ref))
    for (part in names(ref)) {
      if (same_platform) {
        expect_identical(now[[part]], ref[[part]], info = paste(name, part))
      } else {
        expect_equal(now[[part]], ref[[part]], tolerance = tolerance(name),
                     info = paste(name, part))
      }
    }
  }
})
