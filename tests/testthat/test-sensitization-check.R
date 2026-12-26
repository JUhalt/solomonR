# Pretest x Treatment adjusted and unadjusted for the pretest (issue #143;
# the decision record posted there, sections 5 and 6). The tests use small
# fixed data sets; none is a simulation study.

# Printed output, or lines, as one line of text.
flat <- function(x) gsub("\\s+", " ", paste(x, collapse = " "))
flat_print <- function(x) flat(utils::capture.output(print(x)))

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
  drop <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                                           missing_pretest = "drop"))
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
  # After the table come the losses by group, by arm, and by pretest
  # condition, which the record's table of what is reported asks of the
  # print (section 5), and then the record's lines.
  expect_identical(block[1:4], c(
    "Pretest x Treatment with missing posttests (issue #143)",
    "                           estimate   95% CI (HC3, the fit's covariance)",
    "  Adjusted (primary)           0.27   [-0.05, 0.59]",
    "  Unadjusted 2 x 2             0.17   [-0.16, 0.50]"
  ))
  at <- match("  Difference 0.10 = -b x (completers' mean pretest, treated - control)", block)
  expect_identical(block[at + 1L], "                  = -0.38 x (-0.26).")
  losses <- trimws(gsub("\\s+", " ", paste(block[5:(at - 1L)], collapse = " ")))
  lost <- is.na(d$y_post)
  count <- function(rows) sprintf("%d of %d (%s%%)", sum(lost & rows), sum(rows),
                                  formatC(100 * mean(lost[rows]), format = "f", digits = 0))
  expect_identical(losses, sprintf(paste(
    "Posttests missing by group: pretested treated %s, pretested control %s, unpretested",
    "treated %s, unpretested control %s; by treatment arm: treated %s, control %s; by pretest",
    "condition: pretested %s, unpretested %s."),
    count(d$P == 1 & d$T == 1), count(d$P == 1 & d$T == 0), count(d$P == 0 & d$T == 1),
    count(d$P == 0 & d$T == 0), count(d$T == 1), count(d$T == 0), count(d$P == 1),
    count(d$P == 0)))
  expect_identical(fit$sensitization_check$groups$posttest_missing,
                   c(sum(lost & d$P == 1 & d$T == 0), sum(lost & d$P == 0 & d$T == 0),
                     sum(lost & d$P == 1 & d$T == 1), sum(lost & d$P == 0 & d$T == 1)))
  text <- gsub("\\s+", " ", paste(block[-(1:(at + 1L))], collapse = " "))
  expect_match(text, paste("The pretest difference -0.26 is 0.02 from randomization and -0.28",
                           "from selection by arm (selection shift 0.05 in the treated arm,",
                           "0.33 in the control arm)."), fixed = TRUE)
  expect_match(text, paste("If both pretest conditions lost alike within each treatment arm,",
                           "the adjusted test is off by 0.11, 0.11 outcome SD; the What Works",
                           "Clearinghouse (2022, p. 40) counts 0.05 SD of attrition bias as",
                           "high."), fixed = TRUE)
  expect_match(text, "The data cannot tell which holds (Campbell, 1957, p. 305).", fixed = TRUE)
  g <- fit$sensitization_check$gap
  # The record's I-delta interval, 0.04 to 0.17.
  expect_identical(round(c(g$bias_conf_low_delta, g$bias_conf_high_delta), 2), c(0.04, 0.17))
  expect_identical(round(c(g$bias, g$bias_se_fixed, g$bias_se_delta), 4),
                   c(0.1059, 0.0275, 0.0315))
  # The study of issue #143 found neither interval good enough to print
  # (rule D6 of its protocol).
  expect_identical(.sensitization_interval, "none")
  expect_identical(.sensitization_interval_mmrm, "none")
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
  skip_on_cran()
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
  expect_equal(un$effects[!pxt, ], fit$effects[!pxt, ], ignore_attr = TRUE)
  expect_identical(un$sensitization_check$contrast, "unadjusted")
  # The omnibus row is computed by the rule of the fit's own tests (#45):
  # the AHT test on HC2 under HC3 with the identity link, the AHT test of
  # clubSandwich under CR2, and the model-based F test without robust
  # covariance, each named in `method`; so the print keeps the heading of
  # the AHT tests where every test is one. The other rows are the fit's.
  d$site <- rep(seq_len(nrow(d) / 4), each = 4)
  for (robust in c("HC3", "CR2", "none")) {
    info <- robust
    args <- list(y_post = d$y_post, treat = d$condition, pretested = d$pretested,
                 control = "C", robust = robust, cluster = if (robust == "CR2") d$site)
    un <- do.call(fit_solomon_glm, c(args, list(y_pre = d$y_pre,
                                                sensitization_contrast = "unadjusted")))
    adjusted <- do.call(fit_solomon_glm, c(args, list(y_pre = d$y_pre)))
    without <- do.call(fit_solomon_glm, args)
    num <- c("statistic", "df1", "df2", "p.value")
    expect_identical(names(un$omnibus), names(without$omnibus), info = info)
    expect_equal(un$omnibus[2, num], without$omnibus[2, num], tolerance = 1e-10,
                 ignore_attr = TRUE, info = info)
    expect_identical(un$omnibus[2, c("test", "reference", "method")],
                     without$omnibus[2, c("test", "reference", "method")], info = info)
    expect_identical(un$omnibus[-2, ], adjusted$omnibus[-2, ], info = info)
    expect_identical(un$omnibus$method, rep(.omnibus_methods[[switch(
      robust, HC3 = "aht_hc2", CR2 = "aht_cr2", none = "f_model")]], 4L), info = info)
    expect_identical(aht_heading %in% utils::capture.output(print(un)), robust != "none",
                     info = info)
  }
  # Under HC3, a family other than the Gaussian, or a link other than the
  # identity, takes the Wald test of the fit's own rule: on chi-square with
  # a fixed dispersion (Poisson), on F with the residual degrees of freedom
  # otherwise (Gamma, log link).
  d$count <- ifelse(is.na(d$y_post), NA, round(exp(1 + d$y_post / 2)))
  d$positive <- exp(d$y_post)
  families <- list(
    list(y = "count", family = stats::poisson(), method = "wald_chisq_hc3"),
    list(y = "positive", family = stats::Gamma(link = "log"), method = "wald_f_hc3")
  )
  for (case in families) {
    info <- case$family$family
    args <- list(y_post = d[[case$y]], treat = d$condition, pretested = d$pretested,
                 control = "C", family = case$family)
    un <- do.call(fit_solomon_glm, c(args, list(y_pre = d$y_pre,
                                                sensitization_contrast = "unadjusted")))
    without <- do.call(fit_solomon_glm, args)
    expect_equal(un$omnibus[2, num], without$omnibus[2, num], tolerance = 1e-10,
                 ignore_attr = TRUE, info = info)
    expect_identical(un$omnibus[2, c("test", "reference", "method")],
                     without$omnibus[2, c("test", "reference", "method")], info = info)
    expect_identical(un$omnibus$method, rep(.omnibus_methods[[case$method]], 4L), info = info)
  }
  # With pretested participants who lack a pretest, left out by "drop", the
  # row is that of the fit without `y_pre` on the participants the fit
  # analyzed, not on every row.
  dm <- d
  dm$y_pre[which(dm$pretested == 1L & !is.na(dm$y_post))[c(1, 5, 9, 30)]] <- NA
  un <- suppressWarnings(fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C",
                                         data = dm, sensitization_contrast = "unadjusted",
                                         missing_pretest = "drop"))
  analyzed <- !(dm$pretested == 1L & is.na(dm$y_pre))
  without <- fit_solomon_glm(y_post, condition, pretested, control = "C", data = dm[analyzed, ])
  expect_equal(un$omnibus[2, num], without$omnibus[2, num], tolerance = 1e-10,
               ignore_attr = TRUE)
  expect_identical(un$omnibus$method[2], .omnibus_methods[["aht_hc2"]])
  every_row <- fit_solomon_glm(y_post, condition, pretested, control = "C", data = dm)
  expect_gt(abs(un$omnibus$statistic[2] - every_row$omnibus$statistic[2]), 1e-3)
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
  expect_match(flat_print(p), paste("Pretest x Treatment: unadjusted for the pretest",
                                    "(sensitization_contrast = \"unadjusted\"), from the model",
                                    "without the pretest"), fixed = TRUE)
  e <- equivalence_solomon(un, bounds = 5, contrast = "Pretest x Treatment")
  expect_identical(e$sensitization_contrast, "unadjusted")
  expect_equal(e$estimate, without$effects$estimate[2], tolerance = 1e-12)
  expect_match(flat_print(e), paste("Pretest x Treatment, unadjusted for the pretest",
                                    "(sensitization_contrast = \"unadjusted\")"), fixed = TRUE)
  plot <- plot_sensitization(un)
  expect_match(flat(plot$labels$caption), "the means are not adjusted for the pretest", fixed = TRUE)
  # The figures write a true minus sign (#198, U7).
  expect_match(gsub("\u2212", "-", plot$labels$subtitle, fixed = TRUE),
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
  # No fit prints an interval for I, so the print gives no reason that
  # holds for clustered fits only.
  expect_no_match(paste(.sensitization_block(fit), collapse = " "), "no interval", fixed = TRUE)
  local_mocked_bindings(.sensitization_interval = "fixed")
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
  expect_match(flat(.sensitization_block(fit)), "derived for the model without covariates",
               fixed = TRUE)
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
  skip_on_cran()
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
  expect_match(flat(printed), "with intermittent loss these are approximate", fixed = TRUE)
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
  # The closing sentence names the two premises it weighs.
  expect_match(gsub("\\s+", " ", paste(printed, collapse = " ")), paste(
    "The standardized contrasts assume that the unpretested groups' completers are balanced on",
    "baseline, and the unadjusted ones that both pretest conditions lost alike within each arm;",
    "the data cannot tell which holds (Campbell, 1957, p. 305)."), fixed = TRUE)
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
  skip_on_cran()
  # fixtures/sensitization-base.rds holds results computed by the base of
  # the implementing pull request (f20dc5a), before sensitization_contrast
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
        # #198 added a column to the data of an MMRM fit: whether each
        # participant was analyzed. The base's columns are compared.
        if (startsWith(name, "mmrm") && part == "data") {
          expect_identical(setdiff(names(got), names(ref)), "analyzed", info = info)
          got <- got[names(ref)]
        }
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
  skip_on_cran()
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
    # The fit that keeps the participants without a pretest now says that
    # they put the pretest effects at the observed center off (issue #142).
    if (name == "glm_indicator") now <- without_observed_caveat(now)
    # The words of the caption of plot_sensitization() changed with issue #198.
    ref <- lapply(stored$objects_output[[name]], sensitization_caption_facts)
    now <- lapply(now, sensitization_caption_facts)
    expect_named(now, names(ref))
    for (part in names(ref)) {
      # The text review of #143 corrected a sentence that the base printed.
      if (is.character(ref[[part]])) {
        now[[part]] <- corrected_text_as_master(now[[part]], ref[[part]])
      }
      if (same_platform) {
        expect_identical(now[[part]], ref[[part]], info = paste(name, part))
      } else {
        expect_equal(now[[part]], ref[[part]], tolerance = tolerance(name),
                     info = paste(name, part))
      }
    }
  }
})

# ---- Further cases, each of which fails without the code it checks -------------

test_that("an arm whose pretested dropouts all lack a pretest gives no shift, no split, and no I", {
  d <- sens_data()
  lost <- is.na(d$y_post)
  flat <- function(block) gsub("\\s+", " ", paste(block, collapse = " "))
  # In both arms, every pretested participant without a posttest lacks a
  # pretest: the shifts, computed from those analyzed alone, would be 0.
  d1 <- d
  d1$y_pre[d1$pretested == 1L & lost] <- NA
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d1))
  sc <- fit$sensitization_check
  expect_identical(sc$bias_reason, "dropouts_without_pretest")
  expect_true(all(is.na(c(sc$arms$shift, sc$arms$shift_se))))
  g <- sc$gap
  expect_true(all(is.na(unlist(g[c("randomization", "selection", "bias", "bias_se_fixed",
                                   "bias_se_delta", "bias_conf_low_fixed",
                                   "bias_conf_high_delta", "bias_sd")]))))
  analyzed <- !lost & d1$pretested == 1L & !is.na(d1$y_pre)
  xbar <- function(t) mean(d1$y_pre[analyzed & d1$treat == t])
  expect_lte(abs(g$gap + g$slope * (xbar(1L) - xbar(0L))), 1e-8)
  text <- flat(.sensitization_block(fit))
  expect_match(text, paste("Every pretested participant without a posttest in the treated arm",
                           "and the control arm lacks a pretest"), fixed = TRUE)
  expect_no_match(text, "off by")
  expect_no_match(text, "-0.00", fixed = TRUE)
  # check_solomon_missing() withholds the selection by arm and I too.
  x <- suppressWarnings(check_solomon_missing(y_post, treat, pretested, y_pre, data = d1))
  expect_identical(x$selection_bias_reason, "dropouts_without_pretest")
  expect_true(is.na(x$selection_by_arm$bias) && is.na(x$selection_by_arm$selection))
  printed <- flat(utils::capture.output(print(x)))
  expect_match(printed, "selection not estimable, because in an arm compared every pretested",
               fixed = TRUE)
  expect_no_match(printed, "adjusted test off by", fixed = TRUE)
  # Only the control arm's dropouts lack a pretest: the treated arm's shift
  # is still estimated, and I is not given.
  d2 <- d
  d2$y_pre[d2$pretested == 1L & lost & d2$treat == 0L] <- NA
  sc2 <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre,
                                          data = d2))$sensitization_check
  expect_identical(sc2$bias_reason, "dropouts_without_pretest")
  expect_identical(is.na(sc2$arms$shift), c(TRUE, FALSE))
  treated <- d2$pretested == 1L & d2$treat == 1L
  expect_equal(sc2$arms$shift[2], unname(hand_shift(d2$y_pre[treated], !lost[treated])[["shift"]]),
               tolerance = 1e-12)
  expect_true(is.na(sc2$gap$bias))
  # Several treatments: only the comparison with that arm loses its I.
  d6 <- sens_data6()
  lost6 <- is.na(d6$y_post)
  ref <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C",
                         data = d6)$sensitization_check$gap
  d6$y_pre[d6$pretested == 1L & lost6 & d6$condition == "A"] <- NA
  fit6 <- suppressWarnings(fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C",
                                           data = d6))
  g6 <- fit6$sensitization_check$gap
  expect_identical(fit6$sensitization_check$bias_reason, "dropouts_without_pretest")
  expect_true(is.na(g6$bias[1]) && is.na(g6$randomization[1]))
  expect_identical(g6[2, c("selection", "bias", "bias_se_fixed", "bias_se_delta")],
                   ref[2, c("selection", "bias", "bias_se_fixed", "bias_se_delta")])
  text6 <- flat(.sensitization_block(fit6))
  expect_match(text6, "without a posttest in A lacks a pretest", fixed = TRUE)
  expect_match(text6, "for the comparisons with it", fixed = TRUE)
  expect_match(text6, paste("the adjusted test is off by", formatC(ref$bias[2], format = "f",
                                                                    digits = 2), "for B vs C"),
               fixed = TRUE)
  expect_no_match(text6, "for A vs C (", fixed = TRUE)
})

test_that("a number that rounds to 0 prints without its sign", {
  expect_identical(.sens_num(c(-7e-18, -0.004, -0.006, 0.004, NA, Inf), 2),
                   c("0.00", "0.00", "-0.01", "0.00", "NA", "NA"))
  expect_identical(.sens_num(-1e-9, 1), "0.0")
})

test_that("a print that gives an interval for I says why it is missing", {
  skip_on_cran()
  # The prints give none, by rule D6; one that gave one would say why not.
  local_mocked_bindings(.sensitization_interval = "fixed", .sensitization_interval_mmrm = "fixed")
  # Every pretested control participant keeps the posttest, and only one of
  # them has a pretest: that arm's shift is 0 with no standard error, while
  # b's standard error is defined.
  d <- sens_data(n = 20)
  control <- which(d$pretested == 1L & d$treat == 0L)
  d$y_post[control[is.na(d$y_post[control])]] <- 50
  d$y_pre[control[-1]] <- NA
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                                          robust = "none", missing_pretest = "drop"))
  g <- fit$sensitization_check$gap
  expect_true(is.finite(g$slope_se) && is.finite(g$bias) && is.na(g$bias_conf_low_fixed))
  text <- gsub("\\s+", " ", paste(.sensitization_block(fit), collapse = " "))
  expect_match(text, paste("no interval: a selection shift has no standard error, because an",
                           "arm has a single observed pretest"), fixed = TRUE)
  expect_no_match(text, "standard error of b is undefined", fixed = TRUE)
  # When b's standard error is undefined, the print says so (issue #173).
  d <- sens_data(n = 20)
  d$y_pre[d$pretested == 1L] <- 50
  d$y_pre[which(d$pretested == 1L & !is.na(d$y_post))[1]] <- 60
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  text <- gsub("\\s+", " ", paste(.sensitization_block(fit), collapse = " "))
  expect_match(text, "no interval: the standard error of b is undefined", fixed = TRUE)
  # fit_solomon_mmrm() gives the reason as well, where it gave none.
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  mm <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
  mm$sensitization_check$gap[1, c("slope_se", "bias_conf_low_fixed", "bias_conf_high_fixed")] <- NA
  text <- gsub("\\s+", " ", paste(.mmrm_sensitization_block(mm), collapse = " "))
  expect_match(text, "at occasion 1 (", fixed = TRUE)
  expect_match(text, "no interval: the standard error of b is undefined", fixed = TRUE)
})

test_that("links other than the identity, log, and logit links are named without odds ratios", {
  d <- sens_data()
  set.seed(20261129)
  pz <- ifelse(is.na(d$y_pre), 0, (d$y_pre - 50) / 100)
  d$passed <- ifelse(is.na(d$y_post), NA, stats::rbinom(nrow(d), 1, 0.4 + 0.1 * d$treat + pz))
  d$count <- ifelse(is.na(d$y_post), NA, stats::rpois(nrow(d), 20 + 2 * d$treat + 10 * pz))
  for (family in list(stats::binomial("probit"), stats::binomial("cloglog"),
                      stats::poisson("sqrt"))) {
    fit <- suppressWarnings(fit_solomon_glm(
      if (family$family == "binomial") passed else count, treat, pretested, y_pre,
      data = d, family = family))
    sc <- fit$sensitization_check
    print_text <- gsub("\\s+", " ", paste(.sensitization_block(fit), collapse = " "))
    report_text <- paste(.report_sensitization_sentences(sc, 0.95, 2, FALSE), collapse = " ")
    for (text in c(print_text, report_text)) {
      expect_match(text, paste0("on the ", family$link, " link"), fixed = TRUE)
      expect_match(text, "whenever the pretest predicts the outcome (Daniel et al., 2021)",
                   fixed = TRUE)
      expect_no_match(text, "odds ratio", fixed = TRUE)
      if (family$family == "binomial") {
        expect_match(text, "marginal_solomon(), on a fit with the logit link", fixed = TRUE)
      } else {
        expect_no_match(text, "marginal_solomon", fixed = TRUE)
        expect_no_match(text, "risk scale", fixed = TRUE)
      }
    }
    expect_error(suppressWarnings(fit_solomon_glm(
      if (family$family == "binomial") passed else count, treat, pretested, y_pre,
      data = d, family = family, sensitization_contrast = "unadjusted")),
      class = "solomonR_sensitization_contrast_error")
  }
})

test_that("the prints give I without an interval, and one line for each function switches it (rule D6)", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  mm <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
  d <- sens_record_data()
  fit <- fit_solomon_glm(y_post, T, P, x, data = d)
  chk <- check_solomon_missing(y_post, T, P, x, data = d)
  flat <- function(lines) gsub("\\s+", " ", paste(lines, collapse = " "))
  shown <- function() {
    c(glm = flat(.sensitization_block(fit)), check = flat(.selection_by_arm_lines(chk)),
      mmrm = flat(.mmrm_sensitization_block(mm)))
  }
  fixed <- "treating b as fixed"
  delta <- "with b's sampling variance"
  g <- fit$sensitization_check$gap
  default <- shown()
  for (part in names(default)) {
    # I is there, and nothing of an interval for it.
    expect_match(default[[part]], "the adjusted test is off by|bias", info = part)
    for (text in c(fixed, delta, "no interval", "CI for this bias", "CI treating")) {
      expect_no_match(default[[part]], text, fixed = TRUE)
    }
  }
  expect_match(default[["glm"]], sprintf("is off by %.2f, %.2f outcome SD; the What Works",
                                         g$bias, g$bias_sd), fixed = TRUE)
  # Both intervals stay in the result.
  stored <- c("bias_conf_low_fixed", "bias_conf_high_fixed", "bias_conf_low_delta",
              "bias_conf_high_delta")
  expect_true(all(is.finite(unlist(g[stored]))))
  expect_true(all(is.finite(unlist(mm$sensitization_check$gap[stored]))))
  local_mocked_bindings(.sensitization_interval = "fixed", .sensitization_interval_mmrm = "fixed")
  for (text in shown()) expect_match(text, fixed, fixed = TRUE)
  local({
    local_mocked_bindings(.sensitization_interval_mmrm = "delta")
    now <- shown()
    expect_match(now[["mmrm"]], delta, fixed = TRUE)
    expect_match(now[["glm"]], fixed, fixed = TRUE)
    expect_match(now[["check"]], fixed, fixed = TRUE)
  })
  local({
    local_mocked_bindings(.sensitization_interval = "delta")
    now <- shown()
    g <- fit$sensitization_check$gap
    expect_match(now[["glm"]], sprintf("%s: %s to %s", delta,
                                       formatC(g$bias_conf_low_delta, format = "f", digits = 2),
                                       formatC(g$bias_conf_high_delta, format = "f", digits = 2)),
                 fixed = TRUE)
    expect_match(now[["check"]], delta, fixed = TRUE)
    expect_match(now[["mmrm"]], fixed, fixed = TRUE)
    expect_no_match(now[["mmrm"]], delta, fixed = TRUE)
  })
})

test_that("fit_solomon_mmrm() gives the split, g, counts, and tests, and withholds I_t without the dropouts' pretests", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  fit <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)
  sc <- fit$sensitization_check
  g <- sc$gap
  # b_t's standard error from the model's covariance, independently.
  V <- stats::vcov(fit$model)
  slope_terms <- grep("pre_obs", rownames(V), value = TRUE)
  expect_length(slope_terms, length(fit$occasions))
  expect_equal(g$slope_se, unname(sqrt(diag(V)[slope_terms])), tolerance = 1e-10)
  # The split of the completers' pretest difference, g, the counts, and
  # the tests, by hand.
  person <- long[!duplicated(long$id), ]
  any_post <- as.vector(tapply(!is.na(long$y_post), long$id, any)[as.character(person$id)])
  pre <- person$pretested == 1L
  completers <- function(t) person$y_pre[pre & person$treat == t & any_post]
  everyone <- function(t) person$y_pre[pre & person$treat == t]
  k <- length(fit$occasions)
  expect_equal(g$pretest_difference, rep(mean(completers(1L)) - mean(completers(0L)), k),
               tolerance = 1e-12)
  expect_equal(g$randomization, rep(mean(everyone(1L)) - mean(everyone(0L)), k),
               tolerance = 1e-12)
  expect_equal(g$randomization + g$selection, g$pretest_difference, tolerance = 1e-12)
  a <- completers(1L)
  b <- completers(0L)
  hg <- hedges_g_ci(mean(a), mean(b), stats::sd(a), stats::sd(b), length(a), length(b))
  expect_equal(g$g, rep(hg[["g"]], k), tolerance = 1e-12)
  expect_equal(g$g_conf_low, rep(hg[["lower"]], k), tolerance = 1e-12)
  cells <- expand.grid(pretested = c(1L, 0L), treat = c(0L, 1L))
  expect_identical(sc$groups$n, vapply(seq_len(4), function(i) {
    sum(person$pretested == cells$pretested[i] & person$treat == cells$treat[i])
  }, integer(1)))
  expect_identical(sc$groups$posttest_missing, vapply(seq_len(4), function(i) {
    sum(!any_post & person$pretested == cells$pretested[i] & person$treat == cells$treat[i])
  }, integer(1)))
  expect_equal(sc$tests$loss_by_condition[["p.value"]],
               stats::fisher.test(table(person$treat, !any_post))$p.value, tolerance = 1e-12)
  expect_equal(sc$tests$equal_shifts[["statistic"]],
               unname(diff(sc$arms$shift)^2 / sum(sc$arms$shift_se^2)), tolerance = 1e-10)
  printed <- gsub("\\s+", " ", paste(utils::capture.output(print(fit)), collapse = " "))
  expect_match(printed, sprintf(
    "Participants without any posttest by group: pretested treated %d of %d",
    sum(!any_post & pre & person$treat == 1L), sum(pre & person$treat == 1L)), fixed = TRUE)
  # Without the pretested dropouts' rows (agreement check 4): no I_t, and
  # the print says why.
  dropped <- person$id[pre & !any_post]
  expect_gt(length(dropped), 0L)
  expect_true(any(!any_post & !pre))
  no_rows <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                              data = long[!long$id %in% dropped, ])
  sc0 <- no_rows$sensitization_check
  expect_identical(sc0$bias_reason, "no_pretested_dropouts")
  expect_true(all(is.na(unlist(sc0$gap[c("selection", "randomization", "bias",
                                         "bias_se_fixed", "bias_se_delta")]))))
  text0 <- gsub("\\s+", " ", paste(.mmrm_sensitization_block(no_rows), collapse = " "))
  expect_match(text0, "No pretested participant without any posttest is in the data", fixed = TRUE)
  expect_no_match(text0, "off by")
  # The pretested dropouts' pretests missing: no I_t either, rather than 0.
  blank <- long
  blank$y_pre[blank$id %in% dropped] <- NA
  sc1 <- suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                                           data = blank))$sensitization_check
  expect_identical(sc1$bias_reason, "dropouts_without_pretest")
  expect_true(all(is.na(c(sc1$arms$shift, sc1$gap$bias))))
  expect_identical(sc1$groups$n, sc$groups$n)
})

test_that("losses are printed by group, by arm, and by pretest condition with several treatments", {
  d <- sens_data6()
  fit <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d)
  block <- .sensitization_block(fit)
  text <- gsub("\\s+", " ", paste(block, collapse = " "))
  lost <- is.na(d$y_post)
  count <- function(rows) sprintf("%d of %d (%s%%)", sum(lost & rows), sum(rows),
                                  formatC(100 * mean(lost[rows]), format = "f", digits = 0))
  expect_match(text, sprintf(
    "by treatment arm: A %s, B %s, C %s; by pretest condition: pretested %s, unpretested %s.",
    count(d$condition == "A"), count(d$condition == "B"), count(d$condition == "C"),
    count(d$pretested == 1L), count(d$pretested == 0L)), fixed = TRUE)
  expect_match(text, sprintf("Posttests missing by group: pretested A %s,",
                             count(d$pretested == 1L & d$condition == "A")), fixed = TRUE)
  # print.solomon_ngroup() gives the block.
  printed <- utils::capture.output(print(fit))
  expect_true(all(block %in% printed))
  d$site <- rep(seq_len(24), length.out = nrow(d))
  cr2 <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d,
                         robust = "CR2", cluster = site)
  # No print gives an interval for I, and none says why (rule D6). One that
  # gave them would give the reason for a clustered fit once.
  expect_no_match(paste(.sensitization_block(cr2), collapse = " "), "no interval", fixed = TRUE)
  local_mocked_bindings(.sensitization_interval = "fixed")
  text <- gsub("\\s+", " ", paste(.sensitization_block(cr2), collapse = " "))
  expect_identical(lengths(regmatches(text, gregexpr("no interval: the fit is clustered", text,
                                                     fixed = TRUE))), 1L)
  expect_match(text, "for A vs C", fixed = TRUE)
  expect_match(text, "for B vs C", fixed = TRUE)
})

test_that("check_solomon_missing() says which participants each row of the raw block uses", {
  d <- sens_data(missing_pre = 3L)
  x <- suppressWarnings(check_solomon_missing(y_post, treat, pretested, y_pre, data = d))
  printed <- gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
  expect_match(printed, paste("Raw comparison (HC3; 95% CI): the raw rows from a fit without the",
                              "pretest, on every participant with a posttest; the rows adjusted",
                              "for the pretest from a fit with it:"), fixed = TRUE)
  expect_match(printed, paste("The fit with the pretest is the default one, which keeps the 3",
                              "pretested participants with a posttest but no pretest, as the raw",
                              "rows do."), fixed = TRUE)
  # Both rows keep them, as the default fit does; the unadjusted contrast of
  # the fit with missing_pretest = "drop" does not. (All three are in one
  # group, so the adjusted contrast is the same under either.)
  without <- fit_solomon_glm(y_post, treat, pretested, data = d)
  estimates <- function(...) {
    fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d, ...))
    fit$sensitization_check$estimates$estimate
  }
  rs <- x$raw_sensitization
  expect_equal(rs$estimate[rs$analysis == "raw"], without$effects$estimate[2], tolerance = 1e-12)
  expect_equal(rs$estimate, estimates(), tolerance = 1e-12)
  expect_gt(abs(rs$estimate - estimates(missing_pretest = "drop"))[rs$analysis == "raw"], 0.01)
  # With no such participant, no note.
  x0 <- check_solomon_missing(y_post, treat, pretested, y_pre, data = sens_data())
  expect_no_match(paste(utils::capture.output(print(x0)), collapse = " "),
                  "The fit with the pretest", fixed = TRUE)
})

test_that("the comparator's own warnings are given, once", {
  d <- sens_data()
  fit_model <- .fit_model
  local_mocked_bindings(.fit_model = function(fml, data, family, negbin, ...) {
    if (!"pre_obs" %in% all.vars(fml)) {
      warning("A warning of the model without the pretest only.", call. = FALSE)
    }
    fit_model(fml, data, family, negbin, ...)
  })
  messages <- character(0)
  withCallingHandlers(
    fit_solomon_glm(y_post, treat, pretested, y_pre, data = d),
    warning = function(w) {
      messages <<- c(messages, conditionMessage(w))
      invokeRestart("muffleWarning")
    }
  )
  expect_identical(sum(messages == "A warning of the model without the pretest only."), 1L)
})

test_that("the comparator's contrast has no HC3 standard error when it depends on a participant at leverage 1", {
  # A covariate that is not 0 for one pretested treated participant only,
  # in a group of two: both members of the group are then at leverage 1,
  # and Pretest x Treatment depends on one of them, in the fit and in its
  # comparator (issue #173).
  d <- sens_data(n = 20)
  d <- d[!(d$pretested == 1L & d$treat == 1L) | seq_len(nrow(d)) %in%
           which(d$pretested == 1L & d$treat == 1L & !is.na(d$y_post))[1:2], ]
  d$z <- 0
  d$z[which(d$pretested == 1L & d$treat == 1L)[2]] <- 1
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, covariates = "z",
                                          data = d))
  e <- fit$sensitization_check$estimates
  expect_identical(e$std.error[e$analysis == "adjusted"], NA_real_)
  expect_identical(e$std.error[e$analysis == "unadjusted"], NA_real_)
  expect_true(is.finite(e$estimate[e$analysis == "unadjusted"]))
  without <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, covariates = "z",
                                              data = d[!is.na(d$y_pre) | d$pretested == 0L, ]))
  expect_identical(without$effects$std.error[2], NA_real_)
})

test_that("the comparator's omnibus test is withheld when it depends on a participant at leverage 1", {
  # As above, with two treatments: the unadjusted Pretest x Condition row
  # has no statistic or p-value, as in the fit without `y_pre` (issue
  # #173), under the AHT test on HC2 and under the Wald F test.
  d <- sens_data6(n = 20)
  analyzed_a <- which(d$pretested == 1L & d$condition == "A" & !is.na(d$y_post))
  d <- d[!(d$pretested == 1L & d$condition == "A") | seq_len(nrow(d)) %in% analyzed_a[1:2], ]
  d$z <- 0
  d$z[which(d$pretested == 1L & d$condition == "A")[2]] <- 1
  d$positive <- exp(d$y_post / 2)
  cases <- list(
    list(y = "y_post", family = stats::gaussian(), method = "aht_hc2"),
    list(y = "positive", family = stats::Gamma(link = "log"), method = "wald_f_hc3")
  )
  for (case in cases) {
    info <- case$family$family
    args <- list(y_post = d[[case$y]], treat = d$condition, pretested = d$pretested,
                 covariates = d["z"], control = "C", family = case$family)
    un <- suppressWarnings(do.call(fit_solomon_glm, c(args, list(
      y_pre = d$y_pre, sensitization_contrast = "unadjusted"))))
    without <- suppressWarnings(do.call(fit_solomon_glm, args))
    expect_identical(un$omnibus$test[2], "Pretest x Condition", info = info)
    expect_identical(un$omnibus$method[2], .omnibus_methods[[case$method]], info = info)
    expect_true(is.na(un$omnibus$statistic[2]), info = info)
    expect_true(is.na(un$omnibus$p.value[2]), info = info)
    num <- c("statistic", "df1", "df2", "p.value")
    expect_equal(un$omnibus[2, num], without$omnibus[2, num], tolerance = 1e-10,
                 ignore_attr = TRUE, info = info)
    # The test that no participant at leverage 1 enters is still given.
    expect_true(is.finite(un$omnibus$p.value[4]), info = info)
  }
})

test_that("the small-group warning names the unadjusted Pretest x Condition by its own counts", {
  # Six per group. Two pretested participants under A have no pretest: the
  # adjusted tests count four there, fewer than five, while the unadjusted
  # Pretest x Condition analyzes all six.
  set.seed(1439103)
  d <- expand.grid(id = seq_len(6), pretested = c(1L, 0L), condition = c("C", "A", "B"),
                   stringsAsFactors = FALSE)
  d$y_pre <- ifelse(d$pretested == 1L, round(stats::rnorm(nrow(d)), 3), NA)
  d$y_post <- round(stats::rnorm(nrow(d)), 3)
  d$y_pre[which(d$pretested == 1L & d$condition == "A")[1:2]] <- NA
  small_warning <- function(d, ...) {
    found <- character()
    withCallingHandlers(
      fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d,
                      missing_pretest = "indicator", ...),
      warning = function(w) {
        if (inherits(w, "solomonR_small_df_warning")) found <<- c(found, conditionMessage(w))
        invokeRestart("muffleWarning")
      }
    )
    found
  }
  adjusted <- small_warning(d)
  expect_length(adjusted, 1L)
  expect_match(adjusted, "Pretested, A (4)", fixed = TRUE)
  expect_match(adjusted, "Pretest x Condition", fixed = TRUE)
  unadjusted <- small_warning(d, sensitization_contrast = "unadjusted")
  expect_length(unadjusted, 1L)
  expect_match(unadjusted, "Pretested, A (4)", fixed = TRUE)
  expect_match(unadjusted, "Condition (avg over pretest)", fixed = TRUE)
  expect_match(unadjusted, "Condition | pretested", fixed = TRUE)
  # The test is not named among those that compare the small group, and the
  # note on who is counted excepts it.
  expect_match(unadjusted, paste("The tests that compare them: Condition (avg over pretest);",
                                 "Condition | pretested."), fixed = TRUE)
  expect_match(unadjusted, paste("are not counted (except for Pretest x Condition, whose model",
                                 "has no pretest and uses them)."), fixed = TRUE)
  expect_match(adjusted, "are not counted. ", fixed = TRUE)
  # A group that is small with everyone counted is small for that test too.
  d <- d[-which(d$pretested == 1L & d$condition == "A")[5:6], ]
  expect_match(small_warning(d, sensitization_contrast = "unadjusted"), "Pretest x Condition",
               fixed = TRUE)
})

test_that("only the #143 direction sentence is dropped from reports compared with master's", {
  kept <- paste("The directions of the Pretest x Treatment interaction on the risk ratio scale",
                "and the odds ratio scale depend on the standardization.")
  expect_identical(drop_sensitization_sentences(kept), kept)
  expect_identical(drop_sensitization_sentences(paste(
    "First. The direction of the Pretest x Treatment interaction depends on the adjustment for",
    "the pretest; its 95% confidence interval includes 0 with and without it. Last.")),
    "First. Last.")
})

test_that("fit_solomon_mmrm() gives no I_t when the long data lack the rows of those without any posttest", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  any_post <- tapply(!is.na(long$y_post), long$id, any)
  none <- as.integer(names(any_post)[!any_post])
  expect_gt(length(none), 0L)
  # Long data that hold only the observed posttests, and long data without
  # every row of the participants who lack every posttest: in both, no
  # participant without any posttest is in the data, while a posttest is
  # missing at the second occasion.
  for (data in list(long[!is.na(long$y_post), ], long[!long$id %in% none, ])) {
    fit <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = data)
    sc <- fit$sensitization_check
    expect_true(sc$missing)
    expect_identical(sc$bias_reason, "no_pretested_dropouts")
    expect_true(all(is.na(c(sc$arms$shift, sc$arms$shift_se))))
    expect_true(all(is.na(unlist(sc$gap[c("randomization", "selection", "bias", "bias_sd",
                                          "bias_se_fixed", "bias_conf_low_fixed",
                                          "bias_conf_high_fixed", "bias_se_delta",
                                          "bias_conf_low_delta", "bias_conf_high_delta")]))))
    # The contrasts, the gap, and the slopes are still given.
    expect_true(all(is.finite(sc$gap$gap)))
    expect_true(all(is.finite(sc$gap$slope)))
    block <- .mmrm_sensitization_block(fit)
    text <- gsub("\\s+", " ", paste(block, collapse = " "))
    expect_match(text, paste("No pretested participant without any posttest is in the data,",
                             "while posttests are missing. Such participants' rows may have",
                             "been removed, as they are when the long data hold only the",
                             "observed posttests"), fixed = TRUE)
    expect_no_match(text, "off by")
    expect_no_match(text, "Selection shift of the pretested arms")
    expect_no_match(text, "\\bNA\\b")
    expect_true(all(block %in% utils::capture.output(print(fit))))
  }
  # With every row kept, the shifts and I_t are given.
  full <- fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                           data = long)$sensitization_check
  expect_null(full$bias_reason)
  expect_true(all(is.finite(full$gap$bias)))
})

test_that("fit_solomon_mmrm() gives I_t = 0 on complete long data and withholds it under intermittent loss", {
  skip_if_not_installed("mmrm")
  # Two occasions, 25 participants per group, every posttest observed.
  set.seed(1439102)
  p <- expand.grid(id = seq_len(25), pretested = c(1L, 0L), treat = c(1L, 0L))
  p$id <- seq_len(nrow(p))
  z <- stats::rnorm(nrow(p))
  p$y_pre <- ifelse(p$pretested == 1L, round(50 + 10 * z, 2), NA)
  long <- p[rep(seq_len(nrow(p)), each = 2), ]
  long$occasion <- rep(1:2, nrow(p))
  long$y_post <- round(50 + 2 * long$treat + 5 * rep(z, each = 2) + long$occasion +
                         stats::rnorm(nrow(long), sd = 6), 2)
  rownames(long) <- NULL
  fit_check <- function(data) {
    fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                     data = data)$sensitization_check
  }
  # Complete data: nothing is missing, no reason is given, and the shifts
  # and I_t are exactly 0 at each occasion.
  sc <- fit_check(long)
  expect_false(sc$missing)
  expect_null(sc$bias_reason)
  expect_identical(sc$arms$shift, c(0, 0))
  expect_identical(sc$gap$bias, c(0, 0))
  # Posttests missing at the first occasion only, in both pretested arms,
  # so that everyone has a posttest at some occasion: with every row kept,
  # and with the observed rows only, I_t is withheld at each occasion (the
  # last occasion is complete, so judging loss there alone would give 0).
  lost1 <- long$occasion == 1L & long$pretested == 1L & long$id %% 4L == 0L
  expect_gt(sum(lost1 & long$treat == 1L), 0L)
  expect_gt(sum(lost1 & long$treat == 0L), 0L)
  intermittent <- long
  intermittent$y_post[lost1] <- NA
  for (data in list(intermittent, intermittent[!lost1, ])) {
    sc <- fit_check(data)
    expect_true(sc$missing)
    expect_identical(sc$bias_reason, "no_pretested_dropouts")
    expect_true(all(is.na(c(sc$arms$shift, sc$gap$bias, sc$gap$bias_conf_low_fixed,
                            sc$gap$bias_conf_high_fixed))))
    expect_true(all(is.finite(sc$gap$gap)))
  }
})

test_that("fit_solomon_mmrm() counts the participants it leaves out for a missing pretest", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  person <- long[!duplicated(long$id), ]
  any_post <- as.vector(tapply(!is.na(long$y_post), long$id, any)[as.character(person$id)])
  pre <- person$pretested == 1L
  # One pretested participant with a posttest in each arm loses the pretest.
  blank <- c(person$id[which(pre & any_post & person$treat == 1L)[1]],
             person$id[which(pre & any_post & person$treat == 0L)[1]])
  long$y_pre[long$id %in% blank] <- NA
  fit <- suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                                           data = long))
  sc <- fit$sensitization_check
  has_pre <- !person$id %in% blank
  cells <- expand.grid(pretested = c(1L, 0L), treat = c(0L, 1L))
  by_cell <- function(rows) {
    vapply(seq_len(4), function(i) {
      sum(rows & person$pretested == cells$pretested[i] & person$treat == cells$treat[i])
    }, integer(1))
  }
  expect_identical(sc$groups$n, by_cell(rep(TRUE, nrow(person))))
  # The model analyzes the participants with a posttest and, if pretested,
  # a pretest; a participant without any posttest is missing whether or not
  # they have a pretest.
  expect_identical(sc$groups$analyzed, by_cell(any_post & (!pre | has_pre)))
  expect_identical(sc$groups$posttest_missing, by_cell(!any_post))
  expect_equal(sc$tests$loss_by_condition[["p.value"]],
               stats::fisher.test(table(person$treat, !any_post))$p.value, tolerance = 1e-12)
  # The pooled within-cell SD of each occasion's posttests, among the
  # participants the model analyzes.
  used <- long[!is.na(long$y_post) & !long$id %in% blank, ]
  pooled <- vapply(fit$occasions, function(t) {
    r <- used[used$occasion == t, ]
    cell <- paste(r$treat, r$pretested)
    sqrt(sum(tapply(r$y_post, cell, function(v) sum((v - mean(v))^2))) /
           (nrow(r) - length(unique(cell))))
  }, numeric(1))
  expect_equal(sc$gap$sd_posttest, unname(pooled), tolerance = 1e-12)
  expect_gt(abs(diff(pooled)), 1e-3)
  expect_equal(sc$gap$bias_sd, sc$gap$bias / unname(pooled), tolerance = 1e-12)
})

test_that("an arm that keeps a pretest for one of its pretested dropouts keeps its shift", {
  d <- sens_data()
  lost <- is.na(d$y_post)
  dropouts <- which(d$pretested == 1L & d$treat == 0L & lost)
  expect_gt(length(dropouts), 1L)
  d$y_pre[dropouts[-1]] <- NA
  fit <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  sc <- fit$sensitization_check
  expect_null(sc$bias_reason)
  arm <- d$pretested == 1L & d$treat == 0L & !is.na(d$y_pre)
  hand <- hand_shift(d$y_pre[arm], !lost[arm])
  expect_equal(sc$arms$shift[1], hand[["shift"]], tolerance = 1e-12)
  expect_equal(sc$arms$shift_se[1], hand[["se"]], tolerance = 1e-12)
  expect_true(is.finite(sc$gap$bias))
})

test_that("the logit link's print and report say that the odds ratio is noncollapsible", {
  d <- sens_data()
  set.seed(20261129)
  d$passed <- ifelse(is.na(d$y_post), NA, as.integer(d$y_post > 50))
  logit <- suppressWarnings(fit_solomon_glm(passed, treat, pretested, y_pre, data = d,
                                            family = stats::binomial()))
  text <- gsub("\\s+", " ", paste(.sensitization_block(logit), collapse = " "))
  expect_match(text, paste("Pretest x Treatment unadjusted for the pretest: not given on the",
                           "logit link, where the adjusted and unadjusted contrasts estimate",
                           "different quantities, because the odds ratio is noncollapsible",
                           "(Daniel et al., 2021). marginal_solomon() gives both on its",
                           "scales."), fixed = TRUE)
  r <- report_solomon(logit)
  expect_true(any(grepl(paste("where the adjusted and unadjusted log odds ratios estimate",
                              "different quantities (Daniel et al., 2021)"),
                        r$results, fixed = TRUE)))
})

test_that("check_solomon_missing() bands the completers' pretest g at 0.05 and 0.25", {
  # Fixed pretests: in each pretested arm 16 completers and 4 dropouts, the
  # treated completers' pretests shifted by `shift` from the control's.
  band_of <- function(shift) {
    base <- c(1:16, 2, 6, 10, 14)
    d <- data.frame(treat = rep(c(1L, 0L), each = 40),
                    pretested = rep(rep(c(1L, 0L), each = 20), 2))
    d$y_pre <- ifelse(d$pretested == 1L, base + shift * (d$treat == 1L), NA)
    d$y_post <- rep(c(3, 7, 1, 9, 4, 6, 2, 8, 5, 5, 0, 10, 3, 7, 4, 6, NA, NA, NA, NA), 4)
    x <- suppressWarnings(check_solomon_missing(y_post, treat, pretested, y_pre, data = d))
    x$selection_by_arm[c("g", "g_band")]
  }
  low <- band_of(0.15)
  middle <- band_of(0.37)
  high <- band_of(1.5)
  expect_lt(abs(low$g), 0.05)
  expect_identical(low$g_band, "0.05 or less")
  expect_gt(abs(middle$g), 0.05)
  expect_lt(abs(middle$g), 0.1)
  expect_identical(middle$g_band, "above 0.05 to 0.25")
  expect_gt(abs(high$g), 0.25)
  expect_identical(high$g_band, "above 0.25")
})

test_that("with the unadjusted contrast primary, the report says which Pretest x Treatment it gives", {
  d <- sens_data()
  un <- fit_solomon_glm(y_post, treat, pretested, y_pre, data = d,
                        sensitization_contrast = "unadjusted")
  r <- report_solomon(un)
  expect_match(r$method, paste("The Pretest x Treatment interaction named as primary came from",
                               "the same model without the pretest score, fitted to the same",
                               "participants (the unadjusted 2 x 2 analysis of the posttests);",
                               "the interaction adjusted for the pretest is reported beside it",
                               "(Moher et al., 2010, item 18)."), fixed = TRUE)
  results <- paste(r$results, collapse = " ")
  expect_match(results, paste("The Pretest x Treatment interaction reported above is the",
                              "unadjusted contrast, so it is not the difference between the",
                              "treatment effects with and without a pretest or between the",
                              "pretest effects, which come from the model adjusted for the",
                              "pretest. Adjusted for the pretest, the Pretest x Treatment",
                              "interaction was"), fixed = TRUE)
  # The default says neither.
  r0 <- report_solomon(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
  expect_no_match(r0$method, "named as primary", fixed = TRUE)
  expect_no_match(paste(r0$results, collapse = " "), "reported above is the unadjusted",
                  fixed = TRUE)
  # A four-group fit has no omnibus test, so its print does not speak of one.
  text4 <- gsub("\\s+", " ", paste(utils::capture.output(print(un)), collapse = " "))
  expect_match(text4, "Pretest x Treatment", fixed = TRUE)
  expect_no_match(text4, "omnibus", ignore.case = TRUE)
  # Several treatments: the omnibus test of Pretest x Condition is the
  # unadjusted model's, and the report and the print say so.
  d6 <- sens_data6()
  un6 <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d6,
                         sensitization_contrast = "unadjusted")
  r6 <- report_solomon(un6)
  expect_match(r6$method, paste("The Pretest x Treatment interactions named as primary, and the",
                                "omnibus test of the Pretest x Condition interaction, came from",
                                "the same model without the pretest score"), fixed = TRUE)
  expect_match(r6$results[1], paste("The omnibus test of the Pretest x Condition interaction",
                                    "(pretest sensitization), unadjusted for the pretest, gave"),
               fixed = TRUE)
  expect_match(paste(r6$results, collapse = " "),
               "The Pretest x Treatment interactions reported above are the unadjusted contrasts",
               fixed = TRUE)
  # The omnibus sentence quotes the AHT test on HC2 of the model without the
  # pretest, with its degrees of freedom (not the residual ones), as the fit
  # without `y_pre` on the same participants gives it; the method names
  # that test.
  w6 <- fit_solomon_glm(y_post, condition, pretested, control = "C", data = d6)
  om <- w6$omnibus[w6$omnibus$test == "Pretest x Condition", ]
  expect_identical(om$method, .omnibus_methods[["aht_hc2"]])
  expect_gt(abs(om$df2 - stats::df.residual(w6$model)), 1)
  expect_match(r6$results[1], paste0("unadjusted for the pretest, gave ",
                                     .apa_omnibus(om$statistic, om$df1, om$df2, "F", FALSE),
                                     ", "), fixed = TRUE)
  expect_match(r6$method, "with the HC2 covariance matrix (MacKinnon & White, 1985)",
               fixed = TRUE)
  text <- gsub("\\s+", " ", paste(utils::capture.output(print(un6)), collapse = " "))
  expect_match(text, "The omnibus test of Pretest x Condition is the unadjusted model's as well.",
               fixed = TRUE)
  r60 <- report_solomon(fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C",
                                        data = d6))
  expect_match(r60$results[1], paste("The omnibus test of the Pretest x Condition interaction",
                                     "(pretest sensitization) gave"), fixed = TRUE)
  # One comparison of several treatments: its omnibus test is the
  # unadjusted model's too.
  w1 <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d6,
                        sensitization_contrast = "unadjusted",
                        contrasts = list("T vs C" = c(C = -1, A = 0.5, B = 0.5)))
  expect_match(report_solomon(w1)$method, paste(
    "The Pretest x Treatment interaction named as primary, and the omnibus test of the",
    "Pretest x Condition interaction, came from the same model without the pretest score"),
    fixed = TRUE)
})

test_that("without the pretested dropouts' rows, the print says those rows may have been removed", {
  d <- sens_record_data()
  d <- d[!(d$P == 1 & d$lost), ]
  fit <- fit_solomon_glm(y_post, T, P, x, data = d)
  text <- gsub("\\s+", " ", paste(.sensitization_block(fit), collapse = " "))
  expect_match(text, paste("The pretested dropouts' rows may have been removed, so the",
                           "selection by arm cannot be estimated, and neither it nor the bias",
                           "it implies is given."), fixed = TRUE)
  x <- check_solomon_missing(y_post, T, P, x, data = d)
  text <- gsub("\\s+", " ", paste(utils::capture.output(print(x)), collapse = " "))
  expect_match(text, paste("The pretested dropouts' rows may have been removed, so the",
                           "selection by arm cannot be estimated"), fixed = TRUE)
})

# ---- What the sentences say under either contrast --------------------------------
#
# Many sentences were written for the pretest-adjusted Pretest x Treatment and
# are false for the row that sensitization_contrast = "unadjusted" gives. The
# tests below check the sentences as corrected, against numbers where they
# state numbers.

# Small groups with a covariate `z`, a count, and an exposure; no value is
# missing until a test removes it.
text_data <- function(n = 12, seed = 1439131, conditions = c("0", "1")) {
  set.seed(seed)
  d <- expand.grid(id = seq_len(n), pretested = c(1L, 0L), condition = conditions,
                   stringsAsFactors = FALSE)
  d$treat <- as.integer(d$condition == conditions[2])
  base <- stats::rnorm(nrow(d))
  d$z <- round(0.6 * base + 0.8 * stats::rnorm(nrow(d)), 3)
  d$y_pre <- ifelse(d$pretested == 1L, round(base, 3), NA)
  d$y_post <- round(0.6 * base + 0.3 * d$z + stats::rnorm(nrow(d)), 3)
  d$count <- stats::rpois(nrow(d), exp(0.6 + 0.4 * base))
  d$days <- round(stats::runif(nrow(d), 5, 15), 1)
  d
}

# The rows of a group of text_data(), to remove values from.
in_group <- function(d, pretested, treat) which(d$pretested == pretested & d$treat == treat)

# A fit of text_data() with the unadjusted contrast primary, unless `...`
# says otherwise, with the messages of its warnings.
text_fit <- function(d, ..., sensitization_contrast = "unadjusted", missing_pretest = "drop") {
  told <- character()
  fit <- withCallingHandlers(
    fit_solomon_glm(..., treat = treat, pretested = pretested, y_pre = y_pre, data = d,
                    sensitization_contrast = sensitization_contrast,
                    missing_pretest = missing_pretest),
    warning = function(w) {
      told <<- c(told, stats::setNames(conditionMessage(w), class(w)[1L]))
      invokeRestart("muffleWarning")
    }
  )
  list(fit = fit, told = told)
}

contrast_row <- function(fit, name) fit$effects[fit$effects$contrast == name, ]

test_that("two arms whose pretests do not vary do not stop the fit or the check", {
  # The pooled SD is 0, so Hedges' g is infinite and has no interval; the
  # search for its limits did not end.
  expect_identical(.ncp_t_limits(Inf, 10, 0.95), c(lower = NA_real_, upper = NA_real_))
  # An undefined t stays an error, by which fit_solomon_steyn() knows that
  # the tests of a group of one cannot be computed.
  expect_error(.ncp_t_limits(NaN, 10, 0.95))
  d <- text_data(n = 8, conditions = c("Control", "A", "B"))
  d$y_pre[d$pretested == 1L & d$condition == "Control"] <- 3
  d$y_pre[d$pretested == 1L & d$condition == "B"] <- 2
  fit <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "Control", data = d)
  gap <- fit$sensitization_check$gap
  expect_identical(is.finite(gap$g), c(TRUE, FALSE))
  expect_true(all(is.na(c(gap$g_conf_low[2], gap$g_conf_high[2]))))
  d <- text_data(n = 8)
  d$y_pre[d$pretested == 1L] <- ifelse(d$treat[d$pretested == 1L] == 1L, 2, 3)
  d$y_pre[in_group(d, 1L, 1L)[1]] <- NA
  d$y_pre[in_group(d, 1L, 0L)[1]] <- NA
  x <- check_solomon_missing(y_post, treat, pretested, y_pre, data = d)
  expect_s3_class(x, "solomon_missing")
})

test_that("with a covariate the comparator is not called the 2 x 2 analysis or its effects raw", {
  d <- text_data()
  d$y_post[c(in_group(d, 1L, 1L)[1:2], in_group(d, 0L, 1L)[1:3], in_group(d, 0L, 0L)[1])] <- NA
  un <- text_fit(d, y_post, covariates = "z")$fit
  sc <- un$sensitization_check
  # The row is adjusted for z: it is not the contrast of the cell means.
  kept <- d[!is.na(d$y_post), ]
  hand <- stats::lm(y_post ~ treat * pretested + z, data = kept)
  row <- contrast_row(un, "Pretest x Treatment")
  expect_equal(row$estimate, stats::coef(hand)[["treat:pretested"]], tolerance = 1e-10)
  means <- tapply(kept$y_post, list(kept$pretested, kept$treat), mean)
  expect_gt(abs(row$estimate - (means["1", "1"] - means["1", "0"] - means["0", "1"] +
                                  means["0", "0"])), 0.01)
  effects <- stats::coef(hand)[["pretested"]] + c(0, stats::coef(hand)[["treat:pretested"]])
  expect_equal(sc$raw_pretest_effects$estimate[1:2], effects, tolerance = 1e-10)
  text <- flat_print(un)
  expect_match(text, "Unadjusted for the pretest (primary)", fixed = TRUE)
  expect_match(text, paste("It is the difference of the pretest effects of the model without the",
                           "pretest, pretested minus unpretested participants, adjusted for the",
                           "covariate (95% CI): control",
                           formatC(effects[1], format = "f", digits = 2)), fixed = TRUE)
  expect_no_match(text, "2 x 2|raw pretest effects")
  # The pretest term is a coefficient of a regression with z.
  kept$pre_c <- ifelse(kept$pretested == 1L, kept$y_pre - un$pretest_mean, 0)
  term <- stats::coef(stats::lm(pre_c ~ treat * pretested + z, data = kept))[["treat:pretested"]]
  expect_equal(sc$gap$pretest_difference, term, tolerance = 1e-10)
  expect_match(text, "= -b x (pretest term)", fixed = TRUE)
  expect_match(text, paste("The pretest term is the Pretest x Treatment coefficient of a",
                           "regression of the centered pretest (0 for the unpretested) on the",
                           "terms of the model without the pretest, the covariate included."),
               fixed = TRUE)
  r <- report_solomon(un)
  expect_match(r$method, "(adjusted for the covariate but not for the pretest)", fixed = TRUE)
  expect_no_match(r$method, "2 x 2")
  # The default names the comparator so as well, and the fit without z keeps
  # the 2 x 2 contrast and the raw effects.
  default <- text_fit(d, y_post, covariates = "z", sensitization_contrast = "adjusted")$fit
  expect_match(flat(report_solomon(default)$results),
               "Unadjusted for the pretest (adjusted for the covariate), the", fixed = TRUE)
  plain <- text_fit(d, y_post)$fit
  expect_match(flat_print(plain), "Unadjusted 2 x 2 (primary)", fixed = TRUE)
  expect_match(flat_print(plain), paste("the difference of the raw pretest effects, pretested",
                                        "minus unpretested posttest means"), fixed = TRUE)
})

test_that("the comparator of several treatments is the analysis by condition and pretest", {
  d <- text_data(conditions = c("C", "A", "B"))
  d$y_post[c(1:2, 14, 27, 40:42, 55, 66:67)] <- NA
  weights <- list("A vs C" = c(A = 1, C = -1), "A and B vs C" = c(A = 0.5, B = 0.5, C = -1))
  un <- fit_solomon_glm(count, condition, pretested, y_pre, control = "C", data = d,
                        family = stats::poisson(), exposure = days, contrasts = weights,
                        sensitization_contrast = "unadjusted")
  sc <- un$sensitization_check
  row <- un$effects[un$effects$contrast == "Pretest x Treatment", ]
  # The second comparison weights three conditions, so its row is a weighted
  # sum of the conditions' pretest effects, the log ratios of the rates.
  used <- !is.na(d$count)
  rates <- tapply(d$count[used], list(d$pretested[used], d$condition[used]), sum) /
    tapply(d$days[used], list(d$pretested[used], d$condition[used]), sum)
  log_ratio <- log(rates["1", ] / rates["0", ])
  expect_equal(row$estimate[2], sum(log_ratio[c("A", "B", "C")] * c(0.5, 0.5, -1)),
               tolerance = 1e-6)
  d$count[is.na(d$y_post)] <- NA
  un <- suppressWarnings(fit_solomon_glm(
    count, condition, pretested, y_pre, control = "C", data = d, family = stats::poisson(),
    exposure = days, contrasts = weights, sensitization_contrast = "unadjusted"))
  text <- flat_print(un)
  expect_match(text, paste("It is the comparison's weighted sum of the raw pretest effects, the",
                           "log ratios of the pretested to the unpretested posttest rates"),
               fixed = TRUE)
  expect_match(text, paste("marginal_solomon() estimates them from standardized means; it takes",
                           "the fit of a four-group design, so subset the data to one treatment",
                           "and the control first."), fixed = TRUE)
  r <- report_solomon(un)
  expect_match(r$method, "(the unadjusted analysis of the posttests by condition and pretest)",
               fixed = TRUE)
  # The contrasts that are not primary have no adjusted p-values, and the
  # report, whose method adjusts those of each contrast, says so.
  adjusted <- un$sensitization_check$estimates
  adjusted <- adjusted[adjusted$analysis == "adjusted", ]
  expect_match(flat(r$results), .apa_p(adjusted$p.value[1], FALSE), fixed = TRUE)
  expect_match(flat(r$results), "These p-values are not adjusted for multiple comparisons.",
               fixed = TRUE)
  none <- suppressWarnings(fit_solomon_glm(
    count, condition, pretested, y_pre, control = "C", data = d, family = stats::poisson(),
    exposure = days, contrasts = weights, sensitization_contrast = "unadjusted",
    adjust = "none"))
  expect_no_match(flat(report_solomon(none)$results), "not adjusted for multiple comparisons")
})

test_that("dropping participants without a pretest is said to bear on the unadjusted contrast", {
  d <- text_data(n = 14)
  dropped <- c(in_group(d, 1L, 1L)[1:3], in_group(d, 1L, 0L)[1:2])
  d$y_pre[dropped] <- NA
  d$y_post[in_group(d, 0L, 1L)[1:2]] <- NA
  cell_contrast <- function(rows) {
    m <- tapply(d$y_post[rows], list(d$pretested[rows], d$treat[rows]), mean, na.rm = TRUE)
    m["1", "1"] - m["1", "0"] - m["0", "1"] + m["0", "0"]
  }
  every <- seq_len(nrow(d))
  drop <- text_fit(d, y_post)
  kept <- text_fit(d, y_post, missing_pretest = "indicator")
  # Dropping them changes the unadjusted contrast, and the indicator gives
  # that of everyone with a posttest.
  estimate <- function(x) contrast_row(x$fit, "Pretest x Treatment")$estimate
  expect_equal(estimate(drop), cell_contrast(setdiff(every, dropped)), tolerance = 1e-10)
  expect_equal(estimate(kept), cell_contrast(every), tolerance = 1e-10)
  expect_gt(abs(estimate(drop) - estimate(kept)), 0.01)
  text <- flat_print(drop$fit)
  expect_match(text, paste("For the pretest effects and the unadjusted Pretest x Treatment,",
                           "dropping them assumes"), fixed = TRUE)
  expect_match(text, paste("The unadjusted test assumes that both pretest conditions lost alike",
                           "within each treatment arm, and that the 5 participants dropped for a",
                           "missing pretest would have had the same mean posttest as the others",
                           "of their pretested group; the adjusted test"), fixed = TRUE)
  r <- report_solomon(drop$fit)
  expect_match(flat(r$results), paste("For the pretest effects and for the unadjusted Pretest x",
                                      "Treatment interaction, that assumes"), fixed = TRUE)
  expect_match(r$method, paste("(the unadjusted 2 x 2 analysis of the posttests, among the",
                               "participants analyzed)"), fixed = TRUE)
  # Kept, they are in the unadjusted contrast with no assumption on the lost
  # pretests, in the warning, the print, and the report.
  expect_match(kept$told[["solomonR_missing_pretest_warning"]],
               "; Pretest x Treatment, from the model without the pretest, does not need this",
               fixed = TRUE)
  expect_match(flat_print(kept$fit), paste(
    "This assumes that losing the pretest did not depend on the treatment condition. Pretest x",
    "Treatment, from the model without the pretest, uses their posttests and does not need",
    "this assumption."), fixed = TRUE)
  r <- report_solomon(kept$fit)
  expect_match(flat(r$results), paste("the Pretest x Treatment interaction, from the model",
                                      "without the pretest score, used their posttests and does",
                                      "not need this assumption."), fixed = TRUE)
  expect_match(r$method, paste("came from the same model without the pretest score and without",
                               "the indicator of a missing pretest, fitted to the same",
                               "participants (the unadjusted 2 x 2 analysis of the posttests);"),
               fixed = TRUE)
  # The default says none of it of its adjusted row.
  for (handling in c("drop", "indicator")) {
    fit <- text_fit(d, y_post, missing_pretest = handling, sensitization_contrast = "adjusted")
    said <- c(fit$told, flat_print(fit$fit), flat(report_solomon(fit$fit)$results))
    expect_no_match(said, "does not need this|and (for )?the unadjusted Pretest x Treatment")
  }
})

test_that("with one participant kept without a pretest, Pretest x Treatment is excepted", {
  d <- text_data()
  one <- in_group(d, 1L, 1L)[1]
  d$y_pre[one] <- NA
  d$y_post[in_group(d, 0L, 0L)[1]] <- NA
  drop <- text_fit(d, y_post)$fit
  kept <- text_fit(d, y_post, missing_pretest = "indicator")$fit
  same <- c("ATE (avg over pretest)", "Treatment | pretested", "Treatment | unpretested")
  for (name in same) {
    expect_equal(contrast_row(kept, name)$estimate, contrast_row(drop, name)$estimate,
                 tolerance = 1e-10)
  }
  expect_gt(abs(contrast_row(kept, "Pretest x Treatment")$estimate -
                  contrast_row(drop, "Pretest x Treatment")$estimate), 0.01)
  text <- flat_print(kept)
  expect_match(text, paste("(except Pretest x Treatment, whose model has no indicator and uses",
                           "that participant's posttest)"), fixed = TRUE)
  expect_match(flat_print(drop), paste("(except Pretest x Treatment, whose model has no pretest",
                                       "and would then use that participant's posttest)"),
               fixed = TRUE)
  expect_match(flat(report_solomon(kept)$results), paste(
    "the treatment contrasts equal those of the analysis that excludes the participant, except",
    "the Pretest x Treatment interaction, whose model has no indicator and used that",
    "participant's posttest."), fixed = TRUE)
  default <- text_fit(d, y_post, missing_pretest = "indicator",
                      sensitization_contrast = "adjusted")$fit
  expect_no_match(c(flat_print(default), flat(report_solomon(default)$results)), "except")
  # On the log link, a pretest effect moves by the indicator's mean times the
  # difference on the log scale between the posttest and its prediction.
  drop <- text_fit(d, count, family = stats::poisson())$fit
  kept <- text_fit(d, count, family = stats::poisson(), missing_pretest = "indicator")$fit
  b <- stats::coef(drop$model)
  eta <- sum(b[c("(Intercept)", "treat", "pretested", "treat:pretested")])
  moved <- contrast_row(kept, "Pretest effect | treated")$estimate -
    contrast_row(drop, "Pretest effect | treated")$estimate
  expect_equal(moved, kept$missing_pretest_share * (log(d$count[one]) - eta), tolerance = 1e-5)
  expect_match(flat_print(kept), paste(
    "by the indicator's mean times the difference, on the log scale, between the participant's",
    "posttest and its prediction from the others."), fixed = TRUE)
})

test_that("the leverage warning and report keep the unadjusted contrast's inference apart", {
  # The data of issue #173, in which one pretested participant has leverage 1
  # because of the pretest.
  d <- data.frame(
    y_post = c(3, 5, 2, 4, 1, 6, 2, 7, 4, 5, 1, 3), treat = rep(c(1, 1, 1, 0, 0, 0), 2),
    pretested = rep(c(1, 0), each = 6), y_pre = c(1, 1, 5, 2, 2, 2, rep(NA, 6)))
  un <- text_fit(d, y_post)
  row <- contrast_row(un$fit, "Pretest x Treatment")
  hand <- hand_contrast(stats::lm(y_post ~ treat * pretested, data = d), c(0, 0, 0, 1))
  expect_equal(row$estimate, -5 / 3, tolerance = 1e-10)
  expect_equal(row$std.error, hand[["std.error"]], tolerance = 1e-10)
  expect_true(is.na(contrast_row(un$fit, "Treatment | pretested")$std.error))
  expect_match(un$told[["solomonR_hc3_leverage_warning"]], paste(
    "keep theirs, and so does Pretest x Treatment, from the model without the pretest, where no",
    "leverage is 1."), fixed = TRUE)
  kept <- paste("The Pretest x Treatment interaction unadjusted for the pretest comes from the",
                "model without the pretest and is reported with its interval and test.")
  expect_match(report_solomon(un$fit)$method, kept, fixed = TRUE)
  # The report of the default gives that contrast as well.
  default <- text_fit(d, y_post, sensitization_contrast = "adjusted")
  expect_true(is.na(contrast_row(default$fit, "Pretest x Treatment")$std.error))
  expect_match(report_solomon(default$fit)$method, kept, fixed = TRUE)
  expect_no_match(default$told[["solomonR_hc3_leverage_warning"]], "and so does")
})

test_that("the text on a missing covariate says what the model without the pretest assumes", {
  d <- text_data(n = 14)
  d$z[c(in_group(d, 1L, 1L)[1:2], in_group(d, 0L, 0L)[3])] <- NA
  also <- paste("For Pretest x Treatment, whose model has no pretest, it also assumes that whether",
                "a covariate is missing does not depend on the pretest.")
  un <- text_fit(d, y_post, covariates = "z")
  expect_match(un$told[["solomonR_missing_covariate_warning"]], also, fixed = TRUE)
  expect_match(flat_print(un$fit), also, fixed = TRUE)
  expect_match(flat(report_solomon(un$fit)$design), also, fixed = TRUE)
  default <- text_fit(d, y_post, covariates = "z", sensitization_contrast = "adjusted")
  expect_no_match(c(default$told, flat_print(default$fit),
                    flat(report_solomon(default$fit)$design)), also, fixed = TRUE)
  # Two of three pretested participants without a pretest also lack z. Only
  # one has "every other variable of the model"; the report of "drop" names
  # the two apart, and those of "indicator" are counted with the covariate.
  both <- in_group(d, 1L, 1L)[1:2]
  d$y_pre[c(both, in_group(d, 1L, 0L)[1])] <- NA
  drop <- text_fit(d, y_post, covariates = "z")
  expect_identical(sort(drop$fit$missing_pretest_covariate_rows), sort(both))
  design <- flat(report_solomon(drop$fit)$design)
  expect_match(design, paste("1 participant who had a posttest was not analyzed because a",
                             "covariate was missing (z)"), fixed = TRUE)
  expect_match(design, paste("2 pretested participants who had a posttest but lacked both the",
                             "pretest and a covariate were not analyzed."), fixed = TRUE)
  expect_match(flat(report_solomon(drop$fit)$results),
               paste("were excluded from the model (1: 1 in the control condition; and 2 who",
                     "also lacked a covariate)"), fixed = TRUE)
  # Everyone left out is accounted for.
  expect_identical(nrow(d) - stats::nobs(drop$fit$model), 1L + 1L + 2L)
  expect_match(drop$told[["solomonR_missing_pretest_warning"]], paste(
    "missing_pretest = \"indicator\" keeps those who have a posttest and every other variable of",
    "the model."), fixed = TRUE)
  kept <- text_fit(d, y_post, covariates = "z", missing_pretest = "indicator")
  expect_identical(nrow(d) - stats::nobs(kept$fit$model), 3L)
  for (said in list(kept$told[["solomonR_missing_covariate_warning"]], flat_print(kept$fit))) {
    expect_match(said, "every other variable of the model (but, for 2 of them, the pretest)",
                 fixed = TRUE)
  }
  expect_no_match(flat(report_solomon(kept$fit)$design), "lacked both")
})

test_that("with the indicator and a covariate, both terms of the gap are coefficients", {
  d <- text_data(n = 16)
  d$y_pre[c(in_group(d, 1L, 1L)[1:3], in_group(d, 1L, 0L)[1:2])] <- NA
  d$y_post[c(in_group(d, 0L, 1L)[1:2], in_group(d, 1L, 0L)[6])] <- NA
  fit <- text_fit(d, y_post, covariates = "z", missing_pretest = "indicator")$fit
  g <- fit$sensitization_check$gap
  cc <- d[!is.na(d$y_post), ]
  cc$miss <- as.integer(cc$pretested == 1L & is.na(cc$y_pre))
  cc$pre_c <- ifelse(cc$pretested == 1L & !is.na(cc$y_pre), cc$y_pre - fit$pretest_mean, 0)
  term <- function(y) {
    stats::coef(stats::lm(stats::reformulate("treat * pretested + z", y), cc))[["treat:pretested"]]
  }
  gamma <- stats::coef(fit$model)[["pre_missing"]]
  expect_equal(g$pretest_difference, term("pre_c"), tolerance = 1e-10)
  expect_equal(g$indicator_part, -gamma * term("miss"), tolerance = 1e-10)
  expect_equal(g$gap, -g$slope * term("pre_c") - gamma * term("miss"), tolerance = 1e-8)
  text <- flat_print(fit)
  expect_match(text, "= -b x (pretest term) - gamma x (indicator term)", fixed = TRUE)
  expect_match(text, paste("the pretest term and the indicator term are the Pretest x Treatment",
                           "coefficients of regressions of the centered pretest (0 for those",
                           "without one) and of pre_missing on the terms of the model without",
                           "the pretest, the covariate included"), fixed = TRUE)
})

test_that("marginal_solomon() is named only for the fits it takes", {
  skip_on_cran()
  # The rule of the pointers against what the function accepts.
  d <- text_data(n = 16)
  d$passed <- as.integer(d$y_post > 0)
  d$site <- factor(paste(d$pretested, d$treat, d$id %% 4L))
  d$y_pre[in_group(d, 1L, 1L)[1:2]] <- NA
  cases <- list(
    list(y = "passed", family = stats::binomial(), robust = "HC3"),
    list(y = "passed", family = stats::binomial("probit"), robust = "HC3"),
    list(y = "count", family = stats::poisson(), robust = "HC3"),
    list(y = "count", family = stats::poisson(), robust = "CR2"),
    list(y = "count", family = stats::quasipoisson(), robust = "HC3")
  )
  taken <- vapply(cases, function(case) {
    fit <- suppressWarnings(fit_solomon_glm(
      d[[case$y]], d$treat, d$pretested, d$y_pre, family = case$family, robust = case$robust,
      cluster = if (case$robust == "CR2") d$site, missing_pretest = "indicator"))
    accepted <- !inherits(try(suppressWarnings(marginal_solomon(fit)), silent = TRUE), "try-error")
    info <- paste(case$family$family, case$family$link, case$robust)
    expect_identical(.marginal_takes(fit$family, fit$robust), accepted, info = info)
    note <- flat(utils::capture.output(.link_pretest_note(fit)))
    expect_identical(grepl("marginal_solomon()", note, fixed = TRUE), accepted, info = info)
    accepted
  }, NA)
  expect_identical(taken, c(TRUE, FALSE, TRUE, FALSE, FALSE))
  # The pointer after separated outcomes, for one treatment and for several.
  one <- .warn_indicator_separation
  said <- function(...) conditionMessage(tryCatch(one(2L, -1L, ...), warning = identity))
  expect_match(said(stats::poisson(), "HC3"), "marginal_solomon() estimates", fixed = TRUE)
  expect_no_match(said(stats::poisson(), "CR2"), "marginal_solomon")
  expect_match(said(stats::poisson(), "HC3", several = TRUE),
               "it takes the fit of a four-group design", fixed = TRUE)
})

test_that("the degrees of freedom and theta named are those of the row they describe", {
  skip_on_cran()
  d <- text_data(n = 14)
  d$y_post[c(3, 20, 33)] <- NA
  un <- text_fit(d, y_post)$fit
  row <- contrast_row(un, "Pretest x Treatment")
  expect_identical(row$df, un$effects$df[1] + 1)
  label <- sprintf("t tests (df = %d; Pretest x Treatment, %d)", un$effects$df[1], row$df)
  expect_match(flat_print(un), label, fixed = TRUE)
  expect_match(flat_print(summary(un)), label, fixed = TRUE)
  expect_match(flat_print(text_fit(d, y_post, sensitization_contrast = "adjusted")$fit),
               sprintf("t tests (df = %d)", un$effects$df[1]), fixed = TRUE)
  e <- equivalence_solomon(un, bounds = 1)
  expect_identical(e$df, row$df)
  expect_match(e$inference, sprintf("t tests (df = %d)", row$df), fixed = TRUE)
  ate <- equivalence_solomon(un, bounds = 1, contrast = "ATE (avg over pretest)")
  expect_match(ate$inference, sprintf("t tests (df = %d)", un$effects$df[1]), fixed = TRUE)
  # The contrast is drawn beside the treatment effects of the other model.
  p <- plot_solomon_effects(un)
  expect_match(flat(p$labels$caption), paste(
    "Pretest x Treatment comes from the model without the pretest (sensitization_contrast =",
    "\"unadjusted\"), so it is not the difference between the two treatment effects drawn."),
    fixed = TRUE)
  expect_gt(abs(row$estimate - (contrast_row(un, "Treatment | pretested")$estimate -
                                  contrast_row(un, "Treatment | unpretested")$estimate)), 0.01)
  default <- text_fit(d, y_post, sensitization_contrast = "adjusted")$fit
  expect_no_match(plot_solomon_effects(default)$labels$caption, "without the pretest")
  expect_equal(contrast_row(default, "Pretest x Treatment")$estimate,
               contrast_row(default, "Treatment | pretested")$estimate -
                 contrast_row(default, "Treatment | unpretested")$estimate, tolerance = 1e-10)
  d6 <- sens_data6()
  un6 <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C", data = d6,
                         sensitization_contrast = "unadjusted")
  expect_match(flat(plot_solomon_effects(un6)$labels$caption),
               "Pretest x Treatment comes from the model without the pretest", fixed = TRUE)
  # Theta is that of the model with the pretest.
  set.seed(1439133)
  d <- text_data(n = 60)
  d$count <- stats::rnbinom(nrow(d), size = 1.5, mu = exp(1 + 0.8 * ifelse(
    is.na(d$y_pre), stats::rnorm(nrow(d)), d$y_pre)))
  nb <- text_fit(d, count, family = "negative_binomial")$fit
  expect_gt(abs(nb$theta[["theta"]] - .unadjusted_refit(nb)$theta[["theta"]]), 0.01)
  expect_match(flat_print(nb), "(model with the pretest)", fixed = TRUE)
  nb0 <- text_fit(d, count, family = "negative_binomial", sensitization_contrast = "adjusted")$fit
  expect_no_match(flat_print(nb0), "(model with the pretest)", fixed = TRUE)
})

test_that("the checks of the pretests and of the default center say who is compared", {
  d <- text_data(n = 20)
  lost <- c(in_group(d, 1L, 1L)[1:4], in_group(d, 1L, 0L)[1:2])
  d$y_pre[lost] <- NA
  check <- function(handling) flat_print(text_fit(d, y_post, missing_pretest = handling)$fit)
  # 2 of 20 and 4 of 20: the dropped are in the shares and are not analyzed.
  shares <- "pretests missing: control 10.0%, treatment 20.0%"
  expect_match(check("drop"), paste("Among the pretested participants analyzed and those",
                                    "dropped,", shares), fixed = TRUE)
  expect_match(check("indicator"), paste("Among the pretested participants analyzed,", shares),
               fixed = TRUE)
  expect_match(check("drop"), "; mean pretest ", fixed = TRUE)
  # An unpretested participant with a posttest and no covariate is not
  # analyzed and is not a dropout.
  d <- text_data(n = 20)
  d$y_post[c(in_group(d, 1L, 1L)[1:3], in_group(d, 0L, 1L)[1:2])] <- NA
  expect_match(check("drop"), "each unpretested group's dropouts would have scored",
               fixed = TRUE)
  d$z[in_group(d, 0L, 0L)[1:3]] <- NA
  fit <- text_fit(d, y_post, covariates = "z")$fit
  delta <- fit$pretest_sensitivity$delta
  expect_equal(delta$m0, c(3, 2) / 20, tolerance = 1e-12)
  text <- flat_print(fit)
  expect_match(text, "each unpretested group's participants not analyzed would have scored",
               fixed = TRUE)
  expect_match(text, paste("those analyzed, as the pretests of the pretested participants not",
                           "analyzed predict for them"), fixed = TRUE)
  expect_no_match(text, "group's dropouts")
})

test_that("with no unpretested loss, the text does not say the data cannot tell which holds", {
  # Only pretested treated participants with a high pretest lose the
  # posttest. The unpretested groups are complete, so random assignment
  # balances them, and the unadjusted contrast is the one that moves.
  set.seed(1439134)
  d <- expand.grid(id = seq_len(2000), pretested = c(1L, 0L), treat = c(1L, 0L))
  base <- stats::rnorm(nrow(d))
  d$y_pre <- ifelse(d$pretested == 1L, base, NA)
  d$y_post <- 0.25 * d$pretested * d$treat + 1.2 * base + stats::rnorm(nrow(d))
  d$y_post[d$pretested == 1L & d$treat == 1L & base > 0.3] <- NA
  e <- text_fit(d, y_post)$fit$sensitization_check$estimates
  expect_lt(abs(e$estimate[e$analysis == "adjusted"] - 0.25), 0.15)
  expect_lt(e$estimate[e$analysis == "unadjusted"], 0)
  small <- d[d$id <= 200, ]
  text <- paste("No unpretested participant in the data lacks a posttest: if the data hold",
                "everyone randomized to those groups, random assignment gives the adjusted test",
                "that balance; it also assumes that the pretested groups' losses depended at most",
                "on the pretest and the arm, and the assumption of the unadjusted test holds only",
                "if those losses were unrelated to baseline.")
  for (primary in c("adjusted", "unadjusted")) {
    fit <- text_fit(small, y_post, sensitization_contrast = primary)$fit
    expect_true(fit$sensitization_check$unpretested_complete)
    block <- flat(.sensitization_block(fit))
    expect_match(block, text, fixed = TRUE)
    expect_no_match(block, "cannot tell")
    results <- flat(report_solomon(fit)$results)
    expect_match(results, "No verdict on pretest sensitization follows", fixed = TRUE)
    expect_match(results, text, fixed = TRUE)
  }
  small$y_post[small$pretested == 0L][1] <- NA
  fit <- text_fit(small, y_post)$fit
  expect_match(flat(.sensitization_block(fit)),
               "The data cannot tell which holds (Campbell, 1957, p. 305).", fixed = TRUE)
})

test_that("with no unpretested loss, the text names what else the model accounts for", {
  given <- function(adjusted, unadjusted) {
    paste0("pretested groups' losses depended at most on ", adjusted, ", and the assumption of the ",
           unadjusted)
  }
  only_pretested_lost <- function(d) {
    d$y_post[d$pretested == 0L & is.na(d$y_post)] <- 0
    d$count[d$pretested == 0L & is.na(d$count)] <- 1
    d
  }
  d <- text_data(n = 30)
  d$count <- pmax(0, round(2 + d$y_post))
  d$y_post[which(d$pretested == 1L)[1:6]] <- NA
  d$count[is.na(d$y_post)] <- NA
  d <- only_pretested_lost(d)
  d$days <- rep(c(5, 10), length.out = nrow(d))
  d$v <- rep(c(0, 1, 0.5), length.out = nrow(d))
  one <- text_fit(d, y_post, covariates = "z")$fit
  expect_match(flat(.sensitization_block(one)), given("the pretest, the covariate, and the arm", paste(
    "unadjusted test holds only if those losses were unrelated to baseline, given the",
    "covariate.")), fixed = TRUE)
  two <- text_fit(d, y_post, covariates = c("z", "v"))$fit
  expect_match(flat(.sensitization_block(two)), given("the pretest, the covariates, and the arm", paste(
    "unadjusted test holds only if those losses were unrelated to baseline, given the",
    "covariates.")), fixed = TRUE)
  # The unadjusted contrasts of marginal_solomon() are those of the observed
  # rates, which adjust for no covariate.
  rate <- text_fit(d, count, covariates = "z", family = stats::poisson(), exposure = days)$fit
  expect_match(flat(.sensitization_block(rate)),
               given("the pretest, the covariate, the exposure, and the arm", paste(
                 "unadjusted test holds only if those losses were unrelated to baseline, given",
                 "the covariate.")), fixed = TRUE)
  marginal <- suppressWarnings(marginal_solomon(rate, method = "delta"))
  expect_match(flat_print(marginal), given("the pretest, the covariate, the exposure, and the arm",
    "unadjusted ones holds only if those losses were unrelated to baseline. See"), fixed = TRUE)

  # In the mixed model, losses may depend on the posttests observed.
  skip_if_not_installed("mmrm")
  long <- rbind(transform(d, id = seq_len(nrow(d)), occasion = 1L),
                transform(d, id = seq_len(nrow(d)), occasion = 2L, y_post = y_post + z / 2))
  long$y_post[long$occasion == 2L & long$pretested == 1L & long$id %% 7 == 0] <- NA
  mixed <- suppressWarnings(
    fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long))
  expect_null(mixed$sensitization_check$family)
  expect_match(flat_print(mixed), given("the pretest, the observed posttests, and the arm", paste(
    "unadjusted test holds only if those losses were unrelated to baseline, given the observed",
    "posttests.")), fixed = TRUE)
})

test_that("the report cites and pre-specifies only what it states", {
  d <- text_data(n = 14)
  cited <- function(r, key) any(grepl(key, r$references, fixed = TRUE))
  # Complete data: no disagreement is stated, so Campbell (1957) is not
  # cited, and Moher et al. (2010) only where the method cites it.
  for (primary in c("adjusted", "unadjusted")) {
    r <- report_solomon(text_fit(d, y_post, sensitization_contrast = primary)$fit)
    said <- flat(c(r$design, r$method, r$results))
    expect_identical(cited(r, "Campbell, D. T. (1957)"), grepl("Campbell, 1957", said))
    expect_identical(cited(r, "Moher, D."), grepl("Moher et al., 2010", said))
    expect_identical(cited(r, "Moher, D."), primary == "unadjusted")
  }
  # The plan's primary contrast has to be the fit's.
  plan <- analysis_plan_solomon(sensitization_contrast = "unadjusted")
  un <- text_fit(d, y_post)$fit
  default <- text_fit(d, y_post, sensitization_contrast = "adjusted")$fit
  expect_match(flat(report_solomon(un, design = list(plan = plan))$design),
               "The analysis followed an analysis plan", fixed = TRUE)
  expect_error(report_solomon(default, design = list(plan = plan)),
               "names Pretest x Treatment unadjusted for the pretest as the primary", fixed = TRUE)
  expect_error(report_solomon(un, design = list(plan = analysis_plan_solomon())),
               "Fit the model with the plan's `sensitization_contrast`", fixed = TRUE)
  expect_error(report_solomon(equivalence_solomon(default, bounds = 1),
                              design = list(plan = plan)),
               "names Pretest x Treatment unadjusted", fixed = TRUE)
  # Only the unpretested groups lose posttests, but the centers differ
  # because pretested participants lack the covariate.
  d$y_post[in_group(d, 0L, 1L)[1:3]] <- NA
  same <- text_fit(d, y_post, covariates = "z")$fit
  expect_match(flat(report_solomon(same)$results),
               "lost posttests, so the two pretest centers coincide; those losses", fixed = TRUE)
  d$z[in_group(d, 1L, 1L)[order(d$y_pre[in_group(d, 1L, 1L)])[1:3]]] <- NA
  moved <- text_fit(d, y_post, covariates = "z")$fit
  expect_gt(abs(moved$pretest_mean_analyzed - moved$pretest_mean_observed), 0.05)
  results <- flat(report_solomon(moved)$results)
  expect_match(results, "Only the unpretested groups lost posttests; those losses", fixed = TRUE)
  expect_no_match(results, "coincide")
})

test_that("the report names the covariates and the model's family and link", {
  d <- text_data(n = 16)
  d$group <- factor(rep(c("a", "b"), length.out = nrow(d)))
  d$positive <- exp(d$y_post / 4)
  d$passed <- as.integer(d$y_post > 0)
  method <- function(...) {
    report_solomon(text_fit(d, ..., sensitization_contrast = "adjusted")$fit)$method
  }
  expect_match(method(y_post, covariates = "z"), paste(
    "with a linear model containing treatment, pretesting, and their interaction, adjusting for",
    "the pretest score among pretested participants (Lin, 2013; Newman et al., 1990) and for the",
    "covariate z, with HC3"), fixed = TRUE)
  expect_match(method(y_post, covariates = c("z", "group")), "and for the covariates z and group,",
               fixed = TRUE)
  expect_match(method(y_post), "(Lin, 2013; Newman et al., 1990), with HC3", fixed = TRUE)
  without <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, covariates = "z",
                                              data = d))
  expect_match(report_solomon(without)$method, ", adjusting for the covariate z, with",
               fixed = TRUE)
  expect_match(method(positive, family = stats::Gamma("log")),
               "with a generalized linear model with the gamma family and the log link",
               fixed = TRUE)
  expect_match(method(count, family = stats::quasipoisson()),
               "with a generalized linear model with the quasi-Poisson family and the log link",
               fixed = TRUE)
  expect_match(method(positive, family = stats::gaussian("log")),
               "with a generalized linear model with the Gaussian family and the log link",
               fixed = TRUE)
  expect_match(method(passed, family = stats::binomial("probit")),
               "with a generalized linear model with the binomial family and the probit link",
               fixed = TRUE)
  expect_match(method(passed, family = stats::binomial()), "with a logistic regression",
               fixed = TRUE)
  expect_match(method(count, family = stats::poisson()), "with a Poisson regression",
               fixed = TRUE)
})

test_that("a plan with the unadjusted contrast primary keeps the other contrasts' text apart", {
  un <- analysis_plan_solomon(sensitization_contrast = "unadjusted")
  text <- flat(un$text)
  expect_match(text, "Three of the four Solomon contrasts,", fixed = TRUE)
  expect_match(text, paste("The fourth, Pretest x Treatment, is estimated with the same model",
                           "without the pretest, on the same participants, with HC3 standard",
                           "errors."), fixed = TRUE)
  expect_match(text, paste("H2 is tested with the unadjusted Pretest x Treatment contrast, from",
                           "the model without the pretest, two-sided"), fixed = TRUE)
  expect_match(text, paste("For the treatment effects and the adjusted Pretest x Treatment",
                           "contrast, missing posttests are missing at random"), fixed = TRUE)
  expect_match(text, paste("The primary Pretest x Treatment contrast, unadjusted for the pretest,",
                           "does not rest on that assumption but on the one stated with it",
                           "above. Multiple imputation with the pretest estimates the adjusted",
                           "contrast."), fixed = TRUE)
  expect_match(flat(analysis_plan_solomon(sensitization_contrast = "unadjusted",
                                          missing_pretest = "drop")$text),
               paste("For the pretest effects and the unadjusted Pretest x Treatment",
                     "contrast, that assumes"), fixed = TRUE)
  expect_match(text, paste("the offset at which the conclusion on the average treatment effect,",
                           "or on the adjusted Pretest x Treatment contrast reported beside the",
                           "primary one, changes"), fixed = TRUE)
  expect_match(text, paste("the departure from missing at random that bears on the adjusted",
                           "Pretest x Treatment contrast, which is reported beside the primary",
                           "one."), fixed = TRUE)
  expect_match(text, paste("**Sensitivity analysis for the primary Pretest x Treatment",
                           "contrast.** ["), fixed = TRUE)
  expect_no_match(text, "from the same model|The four Solomon contrasts are estimated")
  expect_match(flat(analysis_plan_solomon(sensitization_contrast = "unadjusted",
                                          missing_pretest = "indicator")$text),
               paste("The unadjusted Pretest x Treatment contrast, whose model has no pretest,",
                     "does not need that assumption."), fixed = TRUE)
  for (kind in c("larger_pretested", "smaller_pretested")) {
    expect_match(flat(analysis_plan_solomon(sensitization = kind,
                                            sensitization_contrast = "unadjusted")$text),
                 "contrast, from the model without the pretest, one-sided at", fixed = TRUE)
  }
  expect_match(flat(analysis_plan_solomon(sensitization = "equivalence", equivalence_bound = 2,
                                          sensitization_contrast = "unadjusted")$text),
               paste("two one-sided tests of the unadjusted Pretest x Treatment contrast, from",
                     "the model without the pretest, against -2 and 2"), fixed = TRUE)
  # With several occasions the comparator is a mixed model, which uses the
  # other occasions and is not the 2 x 2 analysis.
  long <- flat(analysis_plan_solomon(sensitization_contrast = "unadjusted", occasions = 3)$text)
  expect_match(long, paste("The Pretest x Treatment contrast unadjusted for the pretest, from the",
                           "mixed model without the pretest, is primary"), fixed = TRUE)
  expect_match(long, paste("The unadjusted Pretest x Treatment contrasts come from the same model",
                           "without the pretest, with one covariance for all four groups"),
               fixed = TRUE)
  expect_no_match(long, "2 x 2 analysis")
  expect_no_match(flat(analysis_plan_solomon(occasions = 3)$text), "2 x 2 contrast")
  # The default keeps its text.
  text <- flat(analysis_plan_solomon()$text)
  expect_match(text, "The four Solomon contrasts are estimated with one linear model",
               fixed = TRUE)
  expect_match(text, "H2 is tested with the Pretest x Treatment contrast from the same model,",
               fixed = TRUE)
  expect_match(text, "For the treatment contrasts, missing posttests are missing at random",
               fixed = TRUE)
  expect_match(text, "the offset at which each confirmatory conclusion changes", fixed = TRUE)
})

test_that("the plan's assumptions are those of the contrast it names", {
  # Posttests of the pretested lost by the pretest, by a different rule in
  # each arm: missing at random given group and pretest. The adjusted
  # contrast is near its true value, 0, and the unadjusted one is not, so
  # that assumption is not the unadjusted contrast's.
  set.seed(1439135)
  d <- expand.grid(id = seq_len(4000), pretested = c(1L, 0L), treat = c(1L, 0L))
  base <- stats::rnorm(nrow(d))
  d$y_pre <- ifelse(d$pretested == 1L, base, NA)
  d$y_post <- 0.6 * base + stats::rnorm(nrow(d))
  lost <- stats::runif(nrow(d)) < stats::plogis(-1 + ifelse(d$treat == 1L, 1.5, -1.5) * base)
  d$y_post[d$pretested == 1L & lost] <- NA
  e <- text_fit(d, y_post)$fit$sensitization_check$estimates
  expect_lt(abs(e$estimate[e$analysis == "adjusted"]), 0.15)
  expect_gt(abs(e$estimate[e$analysis == "unadjusted"]), 0.3)
})

test_that("marginal_solomon() says what its unadjusted contrasts leave out", {
  d <- text_data(n = 24)
  d$count[c(in_group(d, 1L, 1L)[1:2], in_group(d, 0L, 0L)[1:3])] <- NA
  un <- text_fit(d, count, family = stats::poisson(), covariates = "z")$fit
  m <- marginal_solomon(un, method = "delta")
  e <- m$sensitization_check$estimates
  ratio <- e$estimate[e$analysis == "unadjusted" & e$contrast == "Pretest x Treatment" &
                        grepl("ratio", e$scale, ignore.case = TRUE)]
  # They are the observed rates' and not the fit's, which keeps z.
  rate <- tapply(d$count, list(d$pretested, d$treat), mean, na.rm = TRUE)
  expect_equal(ratio, rate["1", "1"] * rate["0", "0"] / (rate["1", "0"] * rate["0", "1"]),
               tolerance = 1e-6)
  row <- contrast_row(un, "Pretest x Treatment")
  expect_gt(abs(log(ratio) - row$estimate), 0.01)
  text <- flat_print(m)
  expect_match(text, paste("with delta-method standard errors from the fit without the pretest",
                           "and the covariate. The standardized contrasts are adjusted for the",
                           "covariate as well, and so is the unadjusted Pretest x Treatment of",
                           "fit_solomon_glm()."), fixed = TRUE)
  expect_match(text, paste("The fit's primary Pretest x Treatment is the unadjusted contrast",
                           "(sensitization_contrast = \"unadjusted\"); the main table of this",
                           "result gives the standardized one."), fixed = TRUE)
  r <- report_solomon(m)
  expect_match(flat(r$results), "From the observed rates, unadjusted for the pretest and the covariate,",
               fixed = TRUE)
  expect_match(flat(r$results), paste(
    "The analysis named the Pretest x Treatment interaction unadjusted for the pretest as",
    "primary; the interaction reported before these is standardized over the pretest."),
    fixed = TRUE)
  expect_false(any(grepl("^Moher", r$references)))
  # The default, without a covariate, says neither. Without other
  # covariates, three rate ratios agree with the coefficients (the help
  # page), and the average treatment effect's does not.
  fit <- text_fit(d, count, family = stats::poisson(), sensitization_contrast = "adjusted")$fit
  m <- marginal_solomon(fit, method = "delta")
  expect_no_match(c(flat_print(m), flat(report_solomon(m)$results)),
                  "as primary|primary Pretest x Treatment|the covariate")
  ratios <- m$effects[grepl("ratio", m$effects$scale, ignore.case = TRUE), ]
  marginal <- function(name) log(ratios$estimate[ratios$contrast == name])
  for (name in c("Treatment | pretested", "Treatment | unpretested", "Pretest x Treatment")) {
    expect_equal(marginal(name), contrast_row(fit, name)$estimate, tolerance = 1e-5)
  }
  expect_gt(abs(marginal("ATE (avg over pretest)") -
                  contrast_row(fit, "ATE (avg over pretest)")$estimate), 1e-4)
})

test_that("fit_solomon_mmrm() says who is analyzed and what its comparator is", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  person <- long[!duplicated(long$id), ]
  any_post <- as.vector(tapply(!is.na(long$y_post), long$id, any)[as.character(person$id)])
  # Two pretested participants with a posttest lose the pretest, one of whom
  # has no posttest at the last occasion.
  mixed <- function(data) {
    suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = data,
                                      df = "satterthwaite"))
  }
  blank <- person$id[person$pretested == 1L & any_post][1:2]
  lost <- long
  lost$y_pre[lost$id %in% blank] <- NA
  fit <- mixed(lost)
  sc <- fit$sensitization_check
  r <- report_solomon(fit)
  # The design statement counts the participants in the model.
  cell <- function(pretested, treat) {
    sum(any_post & person$pretested == pretested & person$treat == treat &
          !person$id %in% blank)
  }
  analyzed <- c(cell(1L, 1L), cell(1L, 0L), cell(0L, 1L), cell(0L, 0L))
  # Some of those who are not excluded have no posttest.
  expect_lt(sum(analyzed), sum(!person$id %in% blank))
  expect_match(flat(r$design), sprintf("with %d, %d, %d, and %d participants analyzed",
                                       analyzed[1], analyzed[2], analyzed[3], analyzed[4]),
               fixed = TRUE)
  # The share without a posttest at the last occasion leaves out the two.
  last <- fit$occasions[length(fit$occasions)]
  pre <- long[long$occasion == last & long$pretested == 1L & !long$id %in% blank, ]
  text <- flat_print(fit)
  expect_match(text, sprintf(paste("Posttests missing at occasion %s among the participants not",
                                   "excluded for a missing pretest: pretested %.1f%%"), last,
                             100 * mean(is.na(pre$y_post))), fixed = TRUE)
  expect_match(flat(r$results), sprintf(paste(
    "At occasion %s, among the participants not excluded for a missing pretest, posttests were",
    "missing for %.1f%% of the pretested"), last, 100 * mean(is.na(pre$y_post))), fixed = TRUE)
  whole <- mixed(long)
  expect_no_match(c(flat_print(whole), flat(report_solomon(whole)$results)),
                  "not excluded for a missing pretest")
  # The bias is minus the slope times the selection by arm.
  shift <- sc$arms$shift
  expect_equal(sc$gap$bias, -sc$gap$slope * (shift[2] - shift[1]), tolerance = 1e-10)
  expect_match(text, paste("minus each occasion's pretest slope times the selection by arm (the",
                           "treated arm's shift minus the control arm's)"), fixed = TRUE)
  # The comparator is a mixed model and not the 2 x 2 of an occasion's means.
  expect_match(flat(r$results), paste(
    "Unadjusted for the pretest (the same mixed model without the pretest, with one covariance",
    "for all four groups), the Pretest x Treatment interaction"), fixed = TRUE)
  now <- long[long$occasion == last & !is.na(long$y_post) & !long$id %in% blank, ]
  m <- tapply(now$y_post, list(now$pretested, now$treat), mean)
  u <- sc$estimates[sc$estimates$analysis == "unadjusted" & sc$estimates$occasion == last &
                      sc$estimates$contrast == "Pretest x Treatment", ]
  expect_gt(abs(u$estimate - (m["1", "1"] - m["1", "0"] - m["0", "1"] + m["0", "0"])), 0.01)
})

test_that("check_solomon_missing() says which fit's unadjusted contrast leaves participants out", {
  d <- sens_data(missing_pre = 3L)
  x <- suppressWarnings(check_solomon_missing(y_post, treat, pretested, y_pre, data = d))
  raw <- x$raw_sensitization$estimate[x$raw_sensitization$analysis == "raw"]
  unadjusted <- function(handling) {
    e <- text_fit(d, y_post, missing_pretest = handling)$fit$sensitization_check$estimates
    e$estimate[e$analysis == "unadjusted"]
  }
  expect_gt(abs(unadjusted("drop") - raw), 0.01)
  expect_equal(unadjusted("indicator"), raw, tolerance = 1e-12)
  expect_match(flat_print(x), paste(
    "The fit with the pretest is the default one, which keeps the 3 pretested participants with a",
    "posttest but no pretest, as the raw rows do. With missing_pretest = \"drop\" they are left",
    "out, also of the unadjusted contrast that fit_solomon_glm() prints, which can then differ",
    "from the raw row here."), fixed = TRUE)
})

test_that("results of the unadjusted contrast name it in their reports and figures", {
  skip_on_cran()
  d <- text_data(n = 14)
  gone <- in_group(d, 1L, 1L)[1:3]
  d$y_pre[gone] <- NA
  un <- text_fit(d, y_post)$fit
  default <- text_fit(d, y_post, sensitization_contrast = "adjusted")$fit
  # The reports of a randomization test and of an equivalence test.
  p <- perm_solomon(un, "Pretest x Treatment", reps = 49, seed = 1439136)
  r <- report_solomon(p)
  expect_match(r$method, paste("The Pretest x Treatment interaction tested was that of the model",
                               "without the pretest score, on the same participants."),
               fixed = TRUE)
  expect_match(flat(r$results), ", unadjusted for the pretest, the estimate was", fixed = TRUE)
  e <- report_solomon(equivalence_solomon(un, bounds = 1))
  expect_match(e$method, ", unadjusted for the pretest, was tested with two one-sided tests",
               fixed = TRUE)
  expect_match(e$method, "the standard error of the fitted model without the pretest score.",
               fixed = TRUE)
  others <- list(
    report_solomon(equivalence_solomon(un, bounds = 1, contrast = "ATE (avg over pretest)")),
    report_solomon(perm_solomon(un, "ATE (avg over pretest)", reps = 49, seed = 1439136)),
    report_solomon(equivalence_solomon(default, bounds = 1)),
    report_solomon(perm_solomon(default, "Pretest x Treatment", reps = 49, seed = 1439136)))
  for (r in others) expect_no_match(flat(c(r$method, r$results)), "unadjusted|without the pretest")
  # The figure draws the means of the participants analyzed, which without
  # covariates are adjusted for nothing.
  plot <- plot_sensitization(un)
  caption <- flat(plot$labels$caption)
  expect_identical(plot$labels$y, "Posttest mean")
  expect_match(caption, "Pretest x Treatment: unadjusted for the pretest", fixed = TRUE)
  expect_match(plot$labels$subtitle, "^Pretest x Treatment, unadjusted: ")
  observed <- cross_layers(plot)[[1]]$data
  expect_equal(sort(observed$y), sort(plot$data$estimate), tolerance = 1e-8)
  analyzed <- d[!seq_len(nrow(d)) %in% gone, ]
  means <- tapply(analyzed$y_post, list(analyzed$pretested, analyzed$treat), mean)
  drawn <- plot$data
  number <- vapply(drawn, is.numeric, NA)
  expect_true(any(vapply(drawn[number], function(v) {
    length(v) == 4L && isTRUE(all.equal(sort(v), sort(as.vector(means)), tolerance = 1e-8))
  }, NA)))
  adjusted <- plot_sensitization(default)
  expect_identical(adjusted$labels$y, "Adjusted posttest mean")
  expect_length(cross_layers(adjusted), 1L)
  expect_match(adjusted$labels$subtitle, "^Pretest x Treatment: ")
  with_z <- plot_sensitization(text_fit(d, y_post, covariates = "z")$fit)
  expect_identical(with_z$labels$y, "Adjusted posttest mean")
  expect_match(flat(with_z$labels$caption), "Pretest x Treatment: unadjusted for the pretest",
               fixed = TRUE)
  count <- text_fit(d, count, family = stats::poisson())$fit
  expect_identical(plot_sensitization(count)$labels$y, "Mean (log link scale)")
  plain <- fit_solomon_glm(y_post, treat, pretested, data = d)
  expect_identical(plot_sensitization(plain)$labels$y, "Posttest mean")
  # The link, not the family, decides the scale (W3 of issue #198), for the
  # model without the pretest too, with one treatment and with several.
  positive <- transform(d, y_up = y_post - min(y_post, na.rm = TRUE) + 5)
  log_link <- text_fit(positive, y_up, family = stats::gaussian(link = "log"))$fit
  log_plot <- plot_sensitization(log_link)
  expect_identical(log_plot$labels$y, "Mean (log link scale)")
  expect_length(cross_layers(log_plot), 0L)
  positive6 <- transform(sens_data6(), y_up = y_post - min(y_post, na.rm = TRUE) + 5)
  log6 <- fit_solomon_glm(y_up, condition, pretested, y_pre, control = "C", data = positive6,
                          family = stats::gaussian(link = "log"),
                          sensitization_contrast = "unadjusted")
  expect_identical(plot_sensitization(log6)$labels$y, "Mean (log link scale)")
  un6 <- fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C",
                         data = sens_data6(), sensitization_contrast = "unadjusted")
  plot6 <- plot_sensitization(un6)
  expect_identical(plot6$labels$y, "Posttest mean")
  expect_equal(sort(cross_layers(plot6)[[1]]$data$y), sort(plot6$data$estimate), tolerance = 1e-8)
})

test_that("a cluster test on a model that adjusts for nothing reports unweighted summaries", {
  set.seed(1439137)
  d <- expand.grid(id = seq_len(5), cluster = seq_len(16))
  d$treat <- as.integer(d$cluster %% 2 == 0)
  d$pretested <- as.integer(d$cluster <= 8)
  base <- stats::rnorm(nrow(d))
  d$y_pre <- ifelse(d$pretested == 1L, round(base, 3), NA)
  d$y_post <- round(0.5 * base + stats::rnorm(nrow(d)), 3)
  fit <- function(primary) {
    suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d, robust = "CR2",
                                     cluster = cluster, sensitization_contrast = primary))
  }
  test <- function(x) perm_solomon(x, "Pretest x Treatment", reps = 49, seed = 1439138)
  p <- test(fit("unadjusted"))
  means <- tapply(d$y_post, d$cluster, mean)
  key <- d[!duplicated(d$cluster), ]
  by_group <- tapply(means, list(key$pretested, key$treat), mean)
  expect_equal(p$estimate, by_group["1", "1"] - by_group["1", "0"] - by_group["0", "1"] +
                 by_group["0", "0"], tolerance = 1e-10)
  expect_false(p$covariate_adjusted)
  r <- report_solomon(p)
  expect_match(r$method, "using unweighted cluster summaries (Hayes & Moulton, 2017)",
               fixed = TRUE)
  expect_no_match(flat(c(r$method, r$references)), "Bennett|covariate-adjusted")
  p <- test(fit("adjusted"))
  expect_null(p$covariate_adjusted)
  expect_match(report_solomon(p)$method,
               "using covariate-adjusted cluster summaries (Bennett et al., 2002)", fixed = TRUE)
})

# text_data() with overdispersed counts, for negative-binomial fits.
negbin_data <- function(n = 16, seed = 1439161, exposure = FALSE) {
  d <- text_data(n = n, seed = seed)
  base <- ifelse(is.na(d$y_pre), 0, d$y_pre)
  if (!exposure) d$days <- 1
  d$count <- stats::rnbinom(nrow(d), mu = d$days * exp(0.7 + 0.4 * base), size = 1.4)
  d
}

test_that("the report of a randomization test stops when the plan names the other contrast", {
  d <- text_data(n = 10)
  plan <- list(unadjusted = analysis_plan_solomon(sensitization_contrast = "unadjusted"),
               adjusted = analysis_plan_solomon())
  set.seed(1439162)
  clustered <- expand.grid(id = seq_len(5), cluster = seq_len(16))
  clustered$treat <- as.integer(clustered$cluster %% 2 == 0)
  clustered$pretested <- as.integer(clustered$cluster <= 8)
  base <- stats::rnorm(nrow(clustered))
  clustered$y_pre <- ifelse(clustered$pretested == 1L, round(base, 3), NA)
  clustered$y_post <- round(0.5 * base + stats::rnorm(nrow(clustered)), 3)
  test <- function(fit, contrast = "Pretest x Treatment") {
    suppressWarnings(perm_solomon(fit, contrast, reps = 49, seed = 1439163))
  }
  for (primary in names(plan)) {
    other <- setdiff(names(plan), primary)
    fits <- list(
      text_fit(d, y_post, sensitization_contrast = primary)$fit,
      text_fit(clustered, y_post, robust = "CR2", cluster = cluster,
               sensitization_contrast = primary)$fit
    )
    for (fit in fits) {
      p <- test(fit)
      # The estimate is that of the contrast the result names.
      e <- fit$sensitization_check$estimates
      if (is.null(fit$cluster)) {
        expect_equal(p$estimate, e$estimate[e$analysis == primary], tolerance = 1e-8)
      }
      expect_identical(p$sensitization_contrast, primary)
      expect_match(flat(report_solomon(p, design = list(plan = plan[[primary]]))$design),
                   "The analysis followed an analysis plan", fixed = TRUE)
      expect_error(report_solomon(p, design = list(plan = plan[[other]])),
                   sprintf("names Pretest x Treatment %s for the pretest as the primary", other),
                   fixed = TRUE)
      # A test of another contrast, which does not depend on the choice.
      ate <- test(fit, "ATE (avg over pretest)")
      expect_null(ate$sensitization_contrast)
      expect_s3_class(report_solomon(ate, design = list(plan = plan[[other]])), "solomon_report")
    }
  }
  # A fit without a pretest has no such choice.
  plain <- test(fit_solomon_glm(y_post, treat, pretested, data = d))
  expect_false("sensitization_contrast" %in% names(plain))
  expect_s3_class(report_solomon(plain, design = list(plan = plan$adjusted)), "solomon_report")
})

test_that("with one participant kept, a negative-binomial fit estimates theta again", {
  d <- negbin_data()
  one <- in_group(d, 1L, 1L)[which(d$count[in_group(d, 1L, 1L)] > 0)[1]]
  d$y_pre[one] <- NA
  nb <- function(handling, primary) {
    text_fit(d, count, family = "negative_binomial", missing_pretest = handling,
             sensitization_contrast = primary)$fit
  }
  drop <- nb("drop", "adjusted")
  kept <- nb("indicator", "adjusted")
  expect_gt(abs(kept$theta[["theta"]] - drop$theta[["theta"]]), 0.01)
  for (name in c("Treatment | pretested", "Pretest x Treatment")) {
    expect_gt(abs(contrast_row(kept, name)$estimate - contrast_row(drop, name)$estimate), 1e-4)
  }
  # With theta held at one value the indicator leaves the others alone.
  held <- MASS::negative.binomial(drop$theta[["theta"]])
  slope <- function(fit) {
    stats::coef(stats::glm(stats::formula(fit$model), family = held, data = fit$data,
                           control = stats::glm.control(epsilon = 1e-12)))[["treat:pretested"]]
  }
  expect_equal(slope(kept), slope(drop), tolerance = 1e-6)
  same <- "treatment contrasts equal those|gives the same treatment contrasts|equal those of the"
  for (primary in c("adjusted", "unadjusted")) {
    kept <- nb("indicator", primary)
    drop <- nb("drop", primary)
    text <- c(flat_print(kept), flat_print(summary(kept)))
    expect_match(text, paste(
      "With one such participant, the indicator fits that participant exactly, but theta is",
      "estimated again with that participant in the model, so the treatment contrasts need not",
      "equal those of missing_pretest = \"drop\""), fixed = TRUE)
    expect_no_match(text, "by the indicator's mean times")
    dropped <- flat_print(drop)
    expect_match(dropped, paste(
      "With one such participant, missing_pretest = \"indicator\" estimates theta again with that",
      "participant in the model, so it need not give the same treatment contrasts"), fixed = TRUE)
    expect_match(dropped, "Its pretest effects differ by the difference shown", fixed = TRUE)
    results <- flat(report_solomon(kept)$results)
    expect_match(results, paste(
      "but theta was estimated again with that participant in the model, so the treatment",
      "contrasts need not equal those of the analysis that excludes the participant"),
      fixed = TRUE)
    expect_no_match(gsub("need not equal those", "", c(text, dropped, results), fixed = TRUE), same)
    # Only the unadjusted Pretest x Treatment has a model of its own.
    own <- "; the model of (the )?Pretest x Treatment( interaction)? has no (indicator|pretest)"
    expect_identical(grepl(own, c(text, dropped, results)), rep(primary == "unadjusted", 4))
  }
})

test_that("a theta that was given is kept in every refit, and is not said to be estimated", {
  d <- negbin_data()
  one <- in_group(d, 1L, 1L)[which(d$count[in_group(d, 1L, 1L)] > 0)[1]]
  d$y_pre[one] <- NA
  d$w <- as.numeric(seq_len(nrow(d)) %% 3 == 0)
  # A theta far from the one that the data estimate.
  given <- MASS::negative.binomial(0.3)
  fit <- function(...) text_fit(d, count, family = given, ...)$fit
  drop <- fit(missing_pretest = "drop")
  kept <- fit(missing_pretest = "indicator")
  expect_null(kept$theta)
  # One participant kept: the treatment contrasts equal those of "drop".
  treatment <- c("ATE (avg over pretest)", "Treatment | pretested", "Treatment | unpretested")
  for (name in treatment) {
    expect_equal(contrast_row(kept, name)$estimate, contrast_row(drop, name)$estimate,
                 tolerance = 1e-6, info = name)
  }
  texts <- c(flat_print(kept), flat_print(summary(kept)), flat_print(drop),
             flat(report_solomon(kept)$results))
  expect_no_match(texts, "theta")
  expect_match(texts[1], "treatment contrasts equal those of missing_pretest = \"drop\"", fixed = TRUE)
  expect_match(texts[2], "treatment contrasts equal those of missing_pretest = \"drop\"", fixed = TRUE)
  expect_match(texts[4], "treatment contrasts equal those of the analysis that excludes", fixed = TRUE)
  # The summary of a fit that estimated theta says so (tested above).

  # The refits with a covariate, where theta changes the estimates.
  un <- fit(covariates = "w")
  refit <- .unadjusted_refit(un)
  for (column in c("estimate", "std.error")) {
    expect_equal(contrast_row(refit, "Pretest x Treatment")[[column]],
                 contrast_row(un, "Pretest x Treatment")[[column]], tolerance = 1e-6, info = column)
  }
  # marginal_solomon(): without covariates its log rate ratio for the
  # pretested is a coefficient of the model, with that standard error.
  for (robust in c("HC3", "none")) {
    whole <- fit(missing_pretest = "drop", robust = robust)
    ratio <- suppressWarnings(marginal_solomon(whole, method = "delta"))$effects
    ratio <- ratio[ratio$scale == "Rate ratio" & ratio$contrast == "Treatment | pretested", ]
    expect_equal(ratio$std.error, contrast_row(whole, "Treatment | pretested")$std.error,
                 tolerance = 1e-4, info = robust)
  }
  # Its pretest effects under the other handling are those of that fit.
  marginal <- function(handling) {
    suppressWarnings(marginal_solomon(fit(covariates = "w", missing_pretest = handling),
                                      method = "delta"))
  }
  other <- marginal("drop")$missing_pretest_sensitivity$effects
  own <- marginal("indicator")$effects
  own <- own[match(paste(other$scale, other$contrast), paste(own$scale, own$contrast)), ]
  expect_equal(other$kept, own$estimate, tolerance = 1e-6)
  # The observed rates' standard errors under model-based covariance, with
  # no dispersion estimated (issue #205).
  plain <- suppressWarnings(fit_solomon_glm(count, treat, pretested, y_pre, family = given,
                                            robust = "none", data = d))
  unadjusted <- suppressWarnings(marginal_solomon(plain, method = "delta"))$sensitization_check
  row <- unadjusted$estimates
  row <- row[row$analysis == "unadjusted" & row$scale == "Rate ratio" &
               row$contrast == "Treatment | pretested", ]
  used <- d[!is.na(d$count) & !(d$pretested == 1L & is.na(d$y_pre)), ]
  cells <- stats::glm(count ~ treat * pretested, family = given, data = used)
  weights <- c(0, 1, 0, 1)
  expect_equal(log(row$estimate), sum(weights * stats::coef(cells)), tolerance = 1e-6)
  expect_equal(row$std.error,
               sqrt(drop(weights %*% stats::vcov(cells, dispersion = 1) %*% weights)),
               tolerance = 1e-6)
})

test_that("the default figure keeps a theta that was given when a participant is at leverage 1", {
  # The one pretested participant kept without a pretest is at leverage 1,
  # so under HC3 the figure takes its standard errors from the model made
  # again (.glm_linear_combination()). By hand: glm() with the theta given,
  # and HC3 over the others, because that participant's residual is 0.
  by_hand <- function(d, conditions, theta) {
    d$condition <- factor(d$condition, levels = conditions)
    d$kept <- as.numeric(d$pretested == 1L & is.na(d$y_pre))
    d$pre <- ifelse(is.na(d$y_pre), 0, d$y_pre - mean(d$y_pre, na.rm = TRUE))
    model <- stats::glm(count ~ condition * pretested + pre + kept + z, data = d,
                        family = MASS::negative.binomial(theta),
                        control = stats::glm.control(epsilon = 1e-14, maxit = 100))
    X <- stats::model.matrix(model)
    h <- stats::hatvalues(model)
    ok <- h < 1 - 1e-8
    expect_identical(sum(!ok), 1L)
    score <- X * stats::residuals(model, "working") * model$weights
    bread <- summary(model)$cov.unscaled
    V <- bread %*% crossprod(score[ok, ] / (1 - h[ok])) %*% bread
    L <- matrix(0, length(conditions), ncol(X), dimnames = list(conditions, colnames(X)))
    L[, "(Intercept)"] <- 1
    L[, "z"] <- mean(d$z)
    for (k in conditions[-1]) L[k, paste0("condition", k)] <- 1
    data.frame(estimate = drop(L %*% stats::coef(model)),
               std.error = sqrt(rowSums((L %*% V) * L)))
  }
  data <- function(conditions) {
    d <- text_data(n = 20, seed = 1439110, conditions = conditions)
    set.seed(1439111)
    d$count <- stats::rnbinom(nrow(d), mu = exp(0.8 + 0.4 * d$z), size = 1.4)
    d$y_pre[which(d$pretested == 1L & d$count > 0)[1]] <- NA
    d
  }
  one <- data(c("0", "1"))
  several <- data(c("C", "A", "B"))
  for (theta in c(0.3, 5)) {
    family <- MASS::negative.binomial(theta)
    fits <- suppressWarnings(list(
      fit_solomon_glm(count, treat, pretested, y_pre, covariates = "z", family = family,
                      missing_pretest = "indicator", data = one),
      fit_solomon_glm(count, condition, pretested, y_pre, covariates = "z", family = family,
                      missing_pretest = "indicator", control = "C", data = several)
    ))
    expected <- list(by_hand(one, c("0", "1"), theta), by_hand(several, c("C", "A", "B"), theta))
    for (i in 1:2) {
      expect_length(fits[[i]]$hc3_leverage, 1L)
      drawn <- as.data.frame(suppressWarnings(plot_sensitization(fits[[i]]))$data)
      drawn <- drawn[drawn$pretested == 0L, ]
      drawn <- drawn[match(rownames(expected[[i]]), as.character(drawn$treat)), ]
      for (column in c("estimate", "std.error")) {
        expect_equal(drawn[[column]], expected[[i]][[column]], tolerance = 1e-4,
                     info = paste(column, theta, i))
      }
      expect_equal(drawn$conf.high - drawn$estimate,
                   stats::qnorm(0.975) * expected[[i]]$std.error, tolerance = 1e-4)
    }
  }
})

test_that("a negative-binomial fit with an exposure is not said to give the observed rates", {
  d <- negbin_data(seed = 1439166, exposure = TRUE)
  d$count[in_group(d, 0L, 1L)[1:2]] <- NA
  used <- d[!is.na(d$count), ]
  rate <- tapply(used$count, list(used$pretested, used$treat), sum) /
    tapply(used$days, list(used$pretested, used$treat), sum)
  observed <- unname(log(rate["1", ] / rate["0", ]))
  raw <- function(fit) fit$sensitization_check$raw_pretest_effects$estimate[1:2]
  said <- "the raw pretest effects, the log ratios of the pretested to the unpretested posttest"
  model <- paste("the pretest effects of the model without the pretest, the log ratios of the",
                 "pretested to the unpretested posttest rates that it estimates, which with an",
                 "exposure need not equal the observed rates (95% CI)")
  other <- paste("With an exposure, the rates that this model estimates need not equal the",
                 "observed ones, so the unadjusted Pretest x Treatment of fit_solomon_glm() can",
                 "differ from the one here.")
  nb <- text_fit(d, count, family = "negative_binomial", exposure = days)$fit
  expect_gt(max(abs(raw(nb) - observed)), 0.01)
  expect_match(flat_print(nb), model, fixed = TRUE)
  expect_no_match(flat_print(nb), "raw pretest effects")
  # marginal_solomon() gives the observed rates' contrast, and says so.
  m <- marginal_solomon(nb, method = "delta")
  e <- m$sensitization_check$estimates
  ratio <- e$estimate[e$analysis == "unadjusted" & e$contrast == "Pretest x Treatment" &
                        grepl("ratio", e$scale, ignore.case = TRUE)]
  expect_equal(log(ratio), observed[2] - observed[1], tolerance = 1e-10)
  expect_gt(abs(log(ratio) - contrast_row(nb, "Pretest x Treatment")$estimate), 0.01)
  expect_match(flat_print(m), other, fixed = TRUE)
  # A Poisson fit gives the observed rates, and without an exposure the
  # negative-binomial fit gives the observed means.
  poisson <- text_fit(d, count, family = stats::poisson(), exposure = days)$fit
  expect_equal(raw(poisson), observed, tolerance = 1e-6)
  expect_match(flat_print(poisson), paste(said, "rates (95% CI)"), fixed = TRUE)
  expect_no_match(flat_print(marginal_solomon(poisson, method = "delta")), "need not equal")
  means <- tapply(used$count, list(used$pretested, used$treat), mean)
  plain <- text_fit(d, count, family = "negative_binomial")$fit
  expect_equal(raw(plain), unname(log(means["1", ] / means["0", ])), tolerance = 1e-6)
  expect_match(flat_print(plain), paste(said, "means (95% CI)"), fixed = TRUE)
  expect_no_match(flat_print(marginal_solomon(plain, method = "delta")), "need not equal")
  # With a covariate the effects are ratios of rates too, and adjusted.
  adjusted <- text_fit(d, count, family = "negative_binomial", exposure = days,
                       covariates = "z")$fit
  expect_match(flat_print(adjusted), paste("the log ratios of the pretested to the unpretested",
                                           "participants' rates, adjusted for the covariate"),
               fixed = TRUE)
})

test_that("marginal_solomon() says what its unadjusted contrasts assume of those dropped", {
  d <- text_data(n = 24, seed = 1439134)
  d$passed <- as.integer(d$y_post > 0.2)
  dropped <- c(in_group(d, 1L, 1L)[1:3], in_group(d, 1L, 0L)[1])
  d$y_pre[dropped] <- NA
  d$passed[in_group(d, 0L, 1L)[1:2]] <- NA
  marginal <- function(data, handling = "drop", ...) {
    fit <- text_fit(data, passed, family = stats::binomial(), missing_pretest = handling,
                    sensitization_contrast = "adjusted", ...)$fit
    marginal_solomon(fit, scale = "difference", method = "delta")
  }
  estimate <- function(m) {
    e <- m$sensitization_check$estimates
    e$estimate[e$analysis == "unadjusted" & e$contrast == "Pretest x Treatment"]
  }
  by_hand <- function(rows) {
    p <- tapply(d$passed[rows], list(d$pretested[rows], d$treat[rows]), mean, na.rm = TRUE)
    p["1", "1"] - p["1", "0"] - p["0", "1"] + p["0", "0"]
  }
  every <- seq_len(nrow(d))
  m <- marginal(d)
  kept <- marginal(d, "indicator")
  # The four are out of the unadjusted contrasts too.
  expect_equal(estimate(m), by_hand(setdiff(every, dropped)), tolerance = 1e-10)
  expect_equal(estimate(kept), by_hand(every), tolerance = 1e-10)
  expect_gt(abs(estimate(m) - estimate(kept)), 0.01)
  text <- flat_print(m)
  expect_match(text, paste(
    "the unadjusted ones that both pretest conditions lost alike within each arm, and that the 4",
    "participants dropped for a missing pretest would have had the same mean outcome as the",
    "others of their pretested group; the data cannot tell which holds"), fixed = TRUE)
  expect_match(text, paste("For the pretest effects and the unadjusted contrasts, dropping them",
                           "assumes that, in each pretested group, they would have had the same",
                           "mean outcome as those with a pretest."), fixed = TRUE)
  expect_match(flat(report_solomon(m)$results), paste(
    "For the pretest effects and for the contrasts unadjusted for the pretest, that assumes"),
    fixed = TRUE)
  expect_no_match(flat_print(kept), "dropped for a missing pretest|dropping them")
  # One who lacks a covariate as well is dropped all the same.
  d$z[dropped[4]] <- NA
  both <- marginal(d, covariates = "z")
  expect_match(flat_print(both), paste(
    "3 pretested participants had an outcome but no pretest (0 control, 3 treatment) and were",
    "dropped (missing_pretest = \"drop\"), as was 1 more who also lacked a covariate."),
    fixed = TRUE)
  expect_match(flat_print(both), "and that the 4 participants dropped for a missing pretest",
               fixed = TRUE)
})

# `fit` with unadjusted Pretest x Treatment estimates of the opposite sign to
# the adjusted ones, so that its report has the sentences on a disagreement.
disagreeing <- function(fit) {
  e <- fit$sensitization_check$estimates
  e$estimate[e$analysis == "unadjusted"] <- -e$estimate[e$analysis == "adjusted"]
  fit$sensitization_check$estimates <- e
  fit
}

test_that("fit_solomon_mmrm() says what its unadjusted contrast assumes of those excluded", {
  skip_if_not_installed("mmrm")
  source(test_path("fixtures", "missing-pretest-master.R"), local = TRUE)
  source(test_path("fixtures", "sensitization-base.R"), local = TRUE)
  long <- sensitization_base_data()$long
  person <- long[!duplicated(long$id), ]
  any_post <- as.vector(tapply(!is.na(long$y_post), long$id, any)[as.character(person$id)])
  mixed <- function(data) {
    suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = data,
                                      df = "satterthwaite"))
  }
  # Three with a posttest lose the pretest, and one without any posttest,
  # who is in neither model whatever the pretest.
  blank <- c(person$id[person$pretested == 1L & any_post][1:3],
             person$id[person$pretested == 1L & !any_post][1])
  lost <- long
  lost$y_pre[lost$id %in% blank] <- NA
  fit <- mixed(lost)
  expect_identical(fit$excluded, 4L)
  unadjusted <- function(fit) {
    e <- fit$sensitization_check$estimates
    e$estimate[e$analysis == "unadjusted"]
  }
  whole <- mixed(long)
  expect_gt(max(abs(unadjusted(fit) - unadjusted(whole))), 0.01)
  text <- flat_print(fit)
  expect_match(text, paste("Excluding them assumes, for the pretest effects and the unadjusted",
                           "Pretest x Treatment, that in each pretested group they would have had",
                           "the same mean posttest as those with a pretest"), fixed = TRUE)
  clause <- paste("and that the 3 participants dropped for a missing pretest would have had the",
                  "same mean posttest as the others of their pretested group; the")
  expect_match(text, clause, fixed = TRUE)
  expect_no_match(flat_print(whole), "for a missing pretest")
  # The report states the assumption where the two contrasts disagree.
  expect_match(flat(report_solomon(disagreeing(fit))$results), clause, fixed = TRUE)
})

test_that("the participants dropped for a missing pretest include those who lack a covariate", {
  d <- text_data(n = 16)
  only <- c(in_group(d, 1L, 1L)[1:2], in_group(d, 1L, 0L)[1])
  both <- c(in_group(d, 1L, 1L)[3], in_group(d, 1L, 0L)[2])
  d$y_pre[c(only, both)] <- NA
  d$z[both] <- NA
  d$y_post[in_group(d, 0L, 1L)[1:2]] <- NA
  for (primary in c("adjusted", "unadjusted")) {
    fit <- text_fit(d, y_post, covariates = "z", sensitization_contrast = primary)
    expect_match(fit$told[["solomonR_missing_pretest_warning"]], "^5 pretested participant")
    fit <- fit$fit
    expect_identical(sum(fit$n_missing_pretest), 3L)
    for (text in c(flat_print(fit), flat_print(summary(fit)))) {
      expect_match(text, paste(
        "3 pretested participants had a posttest but no pretest (1 control, 2 treatment) and were",
        "dropped (missing_pretest = \"drop\"), as were 2 more who also lacked a covariate."),
        fixed = TRUE)
      expect_match(text, "the 3 who lacked only the pretest would be", fixed = TRUE)
      expect_match(text, paste("and that the 5 participants dropped for a missing pretest would",
                               "have had the same mean posttest"), fixed = TRUE)
      expect_match(text, paste("Among the pretested participants analyzed and the 3 who lacked",
                               "only the pretest, pretests missing:"), fixed = TRUE)
    }
    # The arm check counts the three and those analyzed.
    analyzed <- d$pretested == 1L & !is.na(d$y_pre) & !is.na(d$z)
    expect_equal(fit$missing_pretest_arm_check$share_treatment,
                 2 / (2 + sum(analyzed & d$treat == 1L)), tolerance = 1e-12)
    expect_match(flat(report_solomon(fit)$results), paste(
      "(3: 1 in the control condition and 2 in the treatment condition; and 2 who also lacked a",
      "covariate)"), fixed = TRUE)
    # The report's sentence on what the unadjusted test assumes.
    expect_match(flat(report_solomon(disagreeing(fit))$results), paste(
      "within each arm, and that the 5 participants dropped for a missing pretest would have had",
      "the same mean posttest as the others of their pretested group; the data cannot tell"),
      fixed = TRUE)
  }
  # With several treatments as well.
  d6 <- text_data(n = 10, conditions = c("C", "A", "B"))
  d6$y_pre[which(d6$pretested == 1L)[c(1, 12, 13)]] <- NA
  d6$y_post[which(d6$pretested == 0L)[1:2]] <- NA
  fit6 <- suppressWarnings(fit_solomon_glm(y_post, condition, pretested, y_pre, control = "C",
                                           data = d6, missing_pretest = "drop"))
  clause <- "and that the 3 participants dropped for a missing pretest would have had"
  expect_match(flat_print(fit6), clause, fixed = TRUE)
  expect_match(flat(report_solomon(disagreeing(fit6))$results), clause, fixed = TRUE)
  # No one lacks only the pretest.
  d$y_pre[only] <- 0
  fit <- text_fit(d, y_post, covariates = "z")$fit
  expect_match(flat_print(fit), paste(
    "Pretested participants without a pretest 2 pretested participants had a posttest but lacked",
    "both the pretest and a covariate and were dropped (missing_pretest = \"drop\"). For the",
    "pretest effects and the unadjusted Pretest x Treatment, dropping them assumes that, in each",
    "pretested group, they would have had the same mean posttest as those with a pretest.",
    "missing_pretest = \"indicator\" would not keep them, because they lack a covariate."),
    fixed = TRUE)
  expect_match(flat_print(fit), "and that the 2 participants dropped for a missing pretest",
               fixed = TRUE)
  # Under "indicator" the covariate keeps them out, and the block on the
  # covariate names them.
  kept <- flat_print(text_fit(d, y_post, covariates = "z", missing_pretest = "indicator")$fit)
  expect_no_match(kept, "dropped for a missing pretest|Pretested participants without a pretest")
  expect_match(kept, "(but, for 2 of them, the pretest)", fixed = TRUE)
})

test_that("with complete unpretested groups, the adjusted test still assumes something", {
  # Treated pretested participants are lost by a trait that the pretest
  # measures poorly: no unpretested participant is lost, and the adjusted
  # contrast is off all the same.
  set.seed(1439165)
  d <- expand.grid(id = seq_len(4000), pretested = c(1L, 0L), treat = c(1L, 0L))
  trait <- stats::rnorm(nrow(d))
  d$y_pre <- ifelse(d$pretested == 1L, 0.4 * trait + stats::rnorm(nrow(d)), NA)
  d$y_post <- trait + stats::rnorm(nrow(d))
  d$y_post[d$pretested == 1L & d$treat == 1L & trait > 0.5] <- NA
  e <- text_fit(d, y_post)$fit$sensitization_check$estimates
  expect_lt(e$conf.high[e$analysis == "adjusted"], -0.1)
})

test_that("losses by a covariate related to the pretest bias the adjusted contrast", {
  # The model has one slope for the covariate. One related to the pretest
  # has another slope given the pretest than without it, so losses that
  # depend on it, in a randomized design with complete unpretested groups,
  # are not adjusted for correctly, until it has its own slope in the
  # pretested groups. Unrelated to the pretest, it has one slope.
  estimates <- vapply(c(related = 0.7, unrelated = 0), function(rho) {
    set.seed(1439121)
    d <- expand.grid(id = seq_len(4000), pretested = c(1L, 0L), treat = c(1L, 0L))
    base <- stats::rnorm(nrow(d))
    d$z <- rho * base + sqrt(1 - rho^2) * stats::rnorm(nrow(d))
    d$y_pre <- ifelse(d$pretested == 1L, base, NA)
    d$y_post <- base + 0.3 * d$z + stats::rnorm(nrow(d), sd = 0.6)
    d$y_post[d$pretested == 1L & d$treat == 1L & d$z > 0] <- NA
    e <- text_fit(d, y_post, covariates = "z")$fit$sensitization_check$estimates
    d$pre <- ifelse(d$pretested == 1L, d$y_pre, 0)
    own <- stats::lm(y_post ~ treat * pretested + pre + z + z:pretested, data = d)
    c(e$estimate[e$analysis == "adjusted"], e$conf.low[e$analysis == "adjusted"],
      stats::coef(own)[["treat:pretested"]])
  }, numeric(3))
  expect_gt(estimates[2, "related"], 0.1)
  expect_lt(abs(estimates[1, "unrelated"]), 0.08)
  expect_lt(max(abs(estimates[3, ])), 0.08)
})

test_that("without random assignment, complete unpretested groups are not said to be balanced", {
  skip_on_cran()
  d <- text_data(n = 14, seed = 1439112)
  d$y_post[which(d$pretested == 1L)[1:4]] <- NA
  report <- function(fit, ...) {
    flat(suppressWarnings(report_solomon(fit, design = list(...)))$results)
  }
  # `given`: the covariates, which both models hold.
  premises <- function(adjusts = "the pretest accounts", given = NULL) {
    paste0(
      "No verdict on pretest sensitization follows from either test alone: the adjusted test ",
      "assumes that the unpretested groups' completers are balanced on baseline",
      if (!is.null(given)) paste0(", given ", given, ","), " and that ", adjusts,
      " for whatever else the pretested groups' completers differed in on baseline, and the ",
      "unadjusted test that, within each arm, the completers of both pretest conditions are alike ",
      "on baseline", if (!is.null(given)) paste0(", given ", given))
  }
  mixed_model <- paste(
    "In both tests, the mixed model accounts for differences between the completers that come",
    "from losses depending only on the observed posttests, so neither assumption is about these.")
  ending <- "data cannot tell which holds (Campbell, 1957, p. 305)."
  randomized <- "random assignment gives the adjusted test that balance"
  same_losses <- paste(
    "the unpretested groups' completers are balanced on baseline, and the unadjusted test that",
    "both pretest conditions lost the same kinds of participants within each arm")
  six <- text_data(n = 10, seed = 1439113, conditions = c("C", "A", "B"))
  six$y_post[which(six$pretested == 1L)[1:3]] <- NA
  fits <- list(
    one = disagreeing(text_fit(d, y_post, covariates = "z")$fit),
    several = disagreeing(suppressWarnings(fit_solomon_glm(y_post, condition, pretested, y_pre,
                                                           control = "C", data = six)))
  )
  if (requireNamespace("mmrm", quietly = TRUE)) {
    long <- rbind(transform(d, id = seq_len(nrow(d)), occasion = 1L),
                  transform(d, id = seq_len(nrow(d)), occasion = 2L, y_post = y_post + z / 2))
    fits$mixed <- disagreeing(suppressWarnings(
      fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long)))
  }
  for (name in names(fits)) {
    fit <- fits[[name]]
    expect_true(fit$sensitization_check$unpretested_complete)
    text <- report(fit, assignment = "nonrandom")
    expected <- if (name == "one") {
      premises("the pretest and the covariate account", "the covariate")
    } else {
      premises()
    }
    expect_match(text, paste0(expected, ", and the ", ending,
                              if (name == "mixed") paste0(" ", mixed_model)),
                 fixed = TRUE, info = name)
    expect_identical(grepl(mixed_model, text, fixed = TRUE), name == "mixed")
    expect_no_match(text, "random assignment|randomized")
    expect_no_match(text, same_losses, fixed = TRUE)
    r <- suppressWarnings(report_solomon(fit, design = list(assignment = "nonrandom")))
    expect_true(any(startsWith(r$references, "Campbell, D. T. (1957)")))
    # A randomized design, and one whose assignment is not given, as before.
    for (text in list(report(fit, assignment = "random"), report(fit))) {
      expect_match(text, same_losses, fixed = TRUE, info = name)
      expect_match(text, randomized, fixed = TRUE, info = name)
      expect_no_match(text, "for whatever else", fixed = TRUE)
      expect_no_match(text, mixed_model, fixed = TRUE)
    }
  }
  # With an exposure and two covariates.
  d$z2 <- rev(d$z)
  d$count[is.na(d$y_post)] <- NA
  rates <- disagreeing(text_fit(d, count, covariates = c("z", "z2"), exposure = "days",
                                family = stats::quasipoisson())$fit)
  expect_match(report(rates, assignment = "nonrandom"), paste0(
    premises("the pretest, the covariates, and the exposure account", "the covariates"),
    ", and the ", ending), fixed = TRUE)
  # With participants dropped for a missing pretest, whom the unadjusted
  # test assumes to be like the others.
  d$y_pre[which(d$pretested == 1L)[5:6]] <- NA
  dropped <- disagreeing(text_fit(d, y_post)$fit)
  expect_match(report(dropped, assignment = "nonrandom"), paste0(
    premises(), ", and that the 2 participants dropped for a missing pretest would have had the same ",
    "mean posttest as the others of their pretested group; the ", ending), fixed = TRUE)
  # With posttests missing in the unpretested groups as well.
  d$y_post[which(d$pretested == 0L)[1]] <- NA
  d$y_pre[d$pretested == 1L & is.na(d$y_pre)] <- 0
  lost <- disagreeing(text_fit(d, y_post)$fit)
  expect_match(report(lost, assignment = "nonrandom"), paste0(premises(), ", and the ", ending),
               fixed = TRUE)
  expect_match(report(lost), paste0(same_losses, ", and the ", ending), fixed = TRUE)
})

test_that("a difference in a covariate unrelated to the pretest biases neither contrast", {
  # Without random assignment, the treated groups start higher on the
  # covariate, the pretested one by 0.5 and the unpretested one by 1, and
  # every group loses posttests at random. The completers differ on the
  # covariate, and both models adjust for it. The adjusted contrast also
  # needs a covariate with the same slope with and without the pretest, as
  # this one has, because it is unrelated to the pretest.
  set.seed(1439123)
  d <- expand.grid(id = seq_len(4000), pretested = c(1L, 0L), treat = c(1L, 0L))
  base <- stats::rnorm(nrow(d))
  d$z <- stats::rnorm(nrow(d)) + d$treat * ifelse(d$pretested == 1L, 0.5, 1)
  d$y_pre <- ifelse(d$pretested == 1L, base, NA)
  d$y_post <- 0.6 * base + 0.6 * d$z + stats::rnorm(nrow(d), sd = 0.6)
  d$y_post[stats::runif(nrow(d)) < 0.2] <- NA
  contrasts <- function(...) text_fit(d, y_post, ...)$fit$sensitization_check$estimates$estimate
  expect_lt(max(abs(contrasts(covariates = "z"))), 0.08)
  expect_lt(max(contrasts()), -0.2)
})

test_that("the mixed model accounts for losses by the observed posttests, and not for more", {
  skip_on_cran()
  skip_if_not_installed("mmrm")
  # No effects. In `lost`, treated pretested participants with a high first
  # posttest have no second one: the second posttest's completers differ,
  # and neither contrast at that occasion does. In `start`, nobody is lost
  # but one, and the pretested treated group starts 0.8 higher on what the
  # posttests measure, of which the pretest shows half: the first posttest
  # shows the difference too, and the model does not adjust for it.
  second <- function(kind) {
    set.seed(1439124)
    d <- expand.grid(id = seq_len(500), pretested = c(1L, 0L), treat = c(1L, 0L))
    d$id <- seq_len(nrow(d))
    group <- d$pretested == 1L & d$treat == 1L
    trait <- stats::rnorm(nrow(d)) + if (kind == "start") 0.8 * group else 0
    d$y_pre <- ifelse(d$pretested == 1L, trait + stats::rnorm(nrow(d)), NA)
    first <- trait + stats::rnorm(nrow(d), sd = 0.5)
    later <- trait + stats::rnorm(nrow(d), sd = 0.5)
    later[if (kind == "start") which(group)[1] else which(group & first > 0.3)] <- NA
    completers <- mean(trait[group & !is.na(later)]) -
      mean(trait[d$pretested == 0L & d$treat == 1L])
    long <- rbind(transform(d, occasion = 1L, y_post = first),
                  transform(d, occasion = 2L, y_post = later))
    e <- suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre,
                                           data = long))$sensitization_check$estimates
    e <- e[e$contrast == "Pretest x Treatment" & e$occasion == 2L, ]
    c(completers = completers, stats::setNames(e$estimate, e$analysis))
  }
  lost <- second("lost")
  expect_lt(lost[["completers"]], -0.4)
  expect_lt(abs(lost[["adjusted"]]), 0.2)
  expect_lt(abs(lost[["unadjusted"]]), 0.2)
  start <- second("start")
  expect_gt(start[["adjusted"]], 0.2)
  expect_gt(start[["unadjusted"]], 0.5)
})

test_that("without random assignment, equal losses do not protect the unadjusted contrast", {
  # The pretested treated group started 0.5 SD higher. Every group loses
  # posttests at random, so both pretest conditions of each arm lose the
  # same kinds of participants, and nothing sensitizes.
  set.seed(1439114)
  d <- expand.grid(id = seq_len(3000), pretested = c(1L, 0L), treat = c(1L, 0L))
  base <- stats::rnorm(nrow(d)) + 0.5 * d$treat * d$pretested
  d$y_pre <- ifelse(d$pretested == 1L, base, NA)
  d$y_post <- 0.8 * base + stats::rnorm(nrow(d), sd = 0.6)
  d$y_post[stats::runif(nrow(d)) < 0.2] <- NA
  e <- text_fit(d, y_post)$fit$sensitization_check$estimates
  expect_gt(e$conf.low[e$analysis == "unadjusted"], 0.2)
  expect_lt(abs(e$estimate[e$analysis == "adjusted"]), 0.1)
})

test_that("without random assignment, a fallible pretest does not protect the adjusted contrast", {
  # The pretested treated group started d = 0.5 higher on a trait on which
  # the posttest rises by g = 0.8, the pretest has reliability r = 0.5, and
  # the unpretested groups are alike. Without losses, the adjusted contrast
  # is off by g (1 - r) d = 0.2.
  set.seed(1439122)
  d <- expand.grid(id = seq_len(4000), pretested = c(1L, 0L), treat = c(1L, 0L))
  trait <- stats::rnorm(nrow(d)) + 0.5 * d$treat * d$pretested
  d$y_pre <- ifelse(d$pretested == 1L, trait + stats::rnorm(nrow(d)), NA)
  d$y_post <- 0.8 * trait + stats::rnorm(nrow(d), sd = 0.6)
  e <- text_fit(d, y_post)$fit$sensitization_check$estimates
  e <- e[e$analysis == "adjusted", ]
  expect_gt(e$conf.low, 0.1)
  expect_lt(abs(e$estimate - 0.2), 4 * e$std.error)
})

test_that("the help pages say what holds for the unadjusted contrast", {
  help_text <- function(topic) {
    path <- test_path("..", "..", "man", paste0(topic, ".Rd"))
    rd <- if (file.exists(path)) {
      tools::parse_Rd(path)
    } else {
      tools::Rd_db("solomonR")[[paste0(topic, ".Rd")]]
    }
    gsub("\\s+", " ", paste(unlist(rd), collapse = ""))
  }
  stated <- list(
    fit_solomon_glm = c(
      "which uses the posttests of everyone kept: they are all counted for that test",
      "whose model has no indicator and uses that participant's posttest), and each pretest",
      "For the unadjusted Pretest x Treatment (see",
      "so it needs no assumption about the lost pretests.",
      "also assumes that whether a covariate is missing does not depend on the pretest.",
      "The unadjusted Pretest x Treatment does not have this problem",
      "follow the leverages of the model they come from",
      "Pretest x Treatment is no longer the difference of the two treatment effects beside it",
      "with one pretest slope b and no covariates,",
      "the print of a fit on the identity or the log link also gives",
      "the factors of -b and -gamma are the Pretest x Treatment coefficients",
      "The treatment contrasts and the adjusted Pretest x Treatment are the coefficients",
      "It is not the pretest effect on their mean posttest",
      "on the identity and the log link, printed.",
      "(without covariates, the 2 x 2 analysis of the posttests)",
      "on the log link, log ratios of the means or, with an exposure, of the rates.",
      "and the rates it estimates need not equal the observed ones.",
      "between that participant's posttest and what the \"drop\" fit predicts for them",
      "A fit with family = \"negative_binomial\" is the exception: it estimates theta again",
      "participant in the model, so its treatment contrasts need not equal those",
      "covariates and exposure as well if each covariate has the same slope in the pretested",
      "to account for whatever else the pretested arms differed in from the start.",
      "equal losses are not enough: it is unbiased when the completers of both pretest"
    ),
    marginal_solomon = c(
      "so without other covariates the rate ratios of Treatment | pretested",
      "is another contrast, because its model keeps them.",
      "So it is for a negative-binomial fit with an exposure",
      "the unadjusted contrasts also assume that these would have had the same mean outcome"),
    fit_solomon_mmrm = "so the unadjusted contrast also assumes that they would have had the same",
    equivalence_solomon = "all three are those of the model without the pretest)",
    perm_solomon = c("at that of the model without the pretest)",
                     "which contrast was tested, \"adjusted\" or \"unadjusted\""),
    plot_sensitization = c(
      "without covariates or an exposure its means are the observed means",
      "That model has no pretest and no indicator, so what is said above",
      "distribution of the model whose means are drawn"),
    plot_solomon_effects = "so it is not the difference between the two treatment effects drawn",
    solomon_output = c("so it is not the difference of the two rows below",
                       "added rows: those of the contrasts adjusted and unadjusted"),
    report_solomon = c("a row for each contrast that the report gives beside it",
                       "stops when the plan's sensitization_contrast is not that of the fit)",
                       "assumption holds, even when every unpretested participant has a posttest:"),
    check_solomon_missing = c(
      "That fit has missing_pretest = \"drop\", because the bias is derived for",
      "With missing_pretest = \"drop\" they are left out, also of the unadjusted contrast that"),
    analysis_plan_solomon = c("is not that of an unadjusted Pretest x Treatment",
                              "leaves a place for an analysis of that contrast's own assumption")
  )
  for (topic in names(stated)) {
    text <- help_text(topic)
    for (sentence in stated[[topic]]) expect_match(text, sentence, fixed = TRUE, info = topic)
  }
})
