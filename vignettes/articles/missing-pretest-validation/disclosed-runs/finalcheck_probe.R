# finalcheck_probe.R (run as fc_probe.R) -- independent final check of the #142 premise revision.
# Package probe (not the #142/#143 study) at master e97bdc2, installed from a
# fresh git archive into a private library. Written independently of
# premise_probe_lib.R.
#
# Seeds: 1449191 (share .15 stream) and 1449192 (share .33 stream), each one
# stream for data search and the bootstraps (marginal_solomon(seed = NULL)).
#
# Usage: Rscript finalcheck_probe.R <lib> <seed> <share> <out.csv>
args <- commandArgs(TRUE)
.libPaths(c(args[1], .libPaths()))
suppressPackageStartupMessages(library(solomonR))
stopifnot(as.character(packageVersion("solomonR")) == "0.8.2.9000")
ns <- asNamespace("solomonR")
seed <- as.integer(args[2]); share <- as.numeric(args[3]); out_csv <- args[4]

# Block B mechanism: binary, null, P1 pretest loss, S1 posttest loss, n = 50.
gen <- function(n = 50) {
  pretested <- rep(c(1L, 0L, 1L, 0L), each = n)
  treat <- rep(c(0L, 0L, 1L, 1L), each = n)
  N <- 4 * n
  x <- rnorm(N)
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  lost_pre <- pretested == 1L & runif(N) < plogis(a - 1.5 * x)
  lost_post <- runif(N) < plogis(-1 - 1.5 * x)
  y <- rbinom(N, 1, plogis(-1.0184 + x))
  kept <- pretested == 1L & lost_pre & !lost_post
  with_pre <- pretested == 1L & !lost_pre & !lost_post
  center <- mean(x[with_pre])
  y_pre <- ifelse(pretested == 1L & !lost_pre, x, NA_real_)
  y_pre[kept] <- center
  data.frame(treat, pretested, x, y, y_post = ifelse(lost_post, NA, y), y_pre,
             m = as.numeric(kept), kept, with_pre, center)
}
classify <- function(d) {
  k <- sum(d$kept); k1 <- sum(d$y[d$kept])
  if (k == 0) return("k0")
  if (k == 1) return("k1")
  if (k == 2) return(if (k1 == 1) "k2mixed" else "k2same")
  if (k1 == 0 || k1 == k) return("share3")
  j <- min(k1, k - k1)
  if (j <= 2) paste0("j", j) else "j3plus"
}
targets <- if (share == 0.15) c(share3 = 4, k1 = 1, k2mixed = 1, k2same = 1, j1 = 3, j2 = 1) else
  c(share3 = 2, j1 = 2, j2 = 1)

# Risks of the limiting model from the raw data: kept participants at their
# outcome; the others by glm(y ~ treat * pretested + pre_obs) without them.
risk_contr <- function(r) {
  c(ate = (r[1] + r[3]) / 2 - (r[2] + r[4]) / 2, pxt = (r[1] - r[2]) - (r[3] - r[4]),
    tp = r[1] - r[2], tu = r[3] - r[4], pc = r[2] - r[4], pt = r[1] - r[3],
    pm = (r[1] + r[2]) / 2 - (r[3] + r[4]) / 2)
}
limit_main <- function(d) {
  a <- d[!is.na(d$y_post), ]
  a$pre_obs <- ifelse(a$pretested == 1L, a$y_pre - a$center[1], 0)
  o <- a[!a$kept, ]
  g <- glm(y ~ treat * pretested + pre_obs, family = binomial(), data = o,
           control = glm.control(epsilon = 1e-14, maxit = 100))
  rk <- function(t) {
    nd <- a; nd$treat <- t
    r <- predict(g, newdata = nd, type = "response")
    r[a$kept] <- a$y[a$kept]
    r
  }
  r1 <- rk(1L); r0 <- rk(0L); pre <- a$pretested == 1L
  c(t1p1 = mean(r1[pre]), t0p1 = mean(r0[pre]), t1p0 = mean(r1[!pre]), t0p0 = mean(r0[!pre]))
}
# The same limit for one refit, from its design (kept rows: m column > 0).
limit_call <- function(X, y) {
  kr <- X[, "m"] > 0
  Xo <- X[!kr, colnames(X) != "m", drop = FALSE]
  f <- glm.fit(Xo, y[!kr], family = binomial(), control = glm.control(epsilon = 1e-14, maxit = 100))
  risks_from(f$coefficients, X[, colnames(X) != "m", drop = FALSE], kr, unique(y[kr]))
}
risks_from <- function(b, X, kr = NULL, yk = NULL) {
  bt <- b[["treat"]]; btp <- b[["treat:pretested"]]
  base <- drop(X %*% b) - X[, "treat"] * bt - X[, "treat:pretested"] * btp
  pre <- X[, "pretested"] == 1
  r1 <- plogis(base + bt + btp * pre); r0 <- plogis(base)
  if (!is.null(kr)) { r1[kr] <- yk; r0[kr] <- yk }
  c(t1p1 = mean(r1[pre]), t0p1 = mean(r0[pre]), t1p0 = mean(r1[!pre]), t0p0 = mean(r0[!pre]))
}

set.seed(seed)
got <- setNames(integer(length(targets)), names(targets))
rows <- list(); draws <- 0L
while (any(got < targets)) {
  d <- gen(); draws <- draws + 1L
  cl <- classify(d)
  if (!cl %in% names(targets) || got[[cl]] >= targets[[cl]]) next
  got[[cl]] <- got[[cl]] + 1L
  fit <- suppressWarnings(fit_solomon_glm(d$y_post, d$treat, d$pretested, y_pre = d$y_pre,
                                          covariates = data.frame(m = d$m), family = binomial()))
  # The main fit's kept participants: distance of their fitted risk from the outcome.
  mf <- fit$model
  mm <- stats::model.frame(mf)
  kept_m <- mm$m > 0.5
  kept_dist <- if (any(kept_m)) max(abs(fitted(mf)[kept_m] - mf$y[kept_m])) else NA
  # Record every refit.
  rec <- new.env(); rec$calls <- list()
  assign(".fc_rec", rec, envir = globalenv())
  suppressMessages(trace(".logistic_irls", where = ns, print = FALSE,
    tracer = quote(assign("cur", list(X = X, y = y), envir = get(".fc_rec", envir = globalenv()))),
    exit = quote({ .r <- get(".fc_rec", envir = globalenv())
      .r$calls[[length(.r$calls) + 1L]] <- c(.r$cur, list(res = returnValue())) })))
  msg <- NULL
  t0 <- proc.time()[["elapsed"]]
  mg <- withCallingHandlers(marginal_solomon(fit, scale = c("difference", "ratio"), seed = NULL),
    warning = function(w) { msg <<- c(msg, conditionMessage(w)); invokeRestart("muffleWarning") })
  el <- proc.time()[["elapsed"]] - t0
  suppressMessages(untrace(".logistic_irls", where = ns))
  calls <- rec$calls; rm(".fc_rec", envir = globalenv())
  st <- vapply(calls, function(cc) {
    r <- cc$res
    if (!is.null(r$fitted.values) && any(r$fitted.values < 1e-8 | r$fitted.values > 1 - 1e-8)) "risk"
    else if (!isTRUE(r$converged)) r$reason else "ok"
  }, "")
  has_m <- vapply(calls, function(cc) "m" %in% colnames(cc$X), TRUE)
  sep_m <- vapply(seq_along(calls), function(i) {
    if (!has_m[i]) return(NA)
    kr <- calls[[i]]$X[, "m"] > 0
    any(kr) && length(unique(calls[[i]]$y[kr])) == 1L
  }, NA)
  # Separated refits that converged (accepted or failed by the 1e-8 check): distance to the limit.
  lim_d <- rep(NA_real_, length(calls)); lim_lr <- lim_d
  for (i in which(sep_m %in% TRUE)) {
    r <- calls[[i]]$res
    if (!isTRUE(r$converged) || is.null(r$coefficients)) next
    Xi <- calls[[i]]$X
    kr <- Xi[, "m"] > 0
    rl <- limit_call(Xi, calls[[i]]$y)
    rf <- risks_from(r$coefficients, Xi)
    lim_d[i] <- max(abs(risk_contr(rf) - risk_contr(rl)))
    lim_lr[i] <- max(abs(risk_contr(log(rf)) - risk_contr(log(rl)))[c("tp", "tu", "pc", "pt")])
  }
  n_sep_cells <- 999L - length(calls) + sum(st == "maxit" & !has_m[-1][seq_along(st)] %in% FALSE) * 0L
  reasons <- table(factor(st, levels = c("ok", "risk", "rank", "maxit")))
  withheld <- all(is.na(mg$effects$conf.low))
  main_dev <- NA
  if (cl %in% c("share3", "k1", "k2same")) {
    rl <- limit_main(d)
    main_dev <- max(abs(risk_contr(unname(mg$risks$risk)) - risk_contr(rl)))
  }
  rows[[length(rows) + 1L]] <- data.frame(
    seed = seed, share = share, draw = draws, class = cl, k = sum(d$kept), k1 = sum(d$y[d$kept]),
    calls = length(calls), separated_cells = 999L - length(calls),
    ok = reasons[["ok"]], risk = reasons[["risk"]], rank = reasons[["rank"]], maxit = reasons[["maxit"]],
    failures_pkg = mg$failures, withheld = withheld,
    sep_refits = sum(sep_m %in% TRUE), sep_failed = sum(sep_m %in% TRUE & st != "ok"),
    sep_failed_share = if (any(sep_m %in% TRUE)) mean(st[sep_m %in% TRUE] != "ok") else NA,
    max_lim_diff_accepted = suppressWarnings(max(lim_d[sep_m %in% TRUE & st == "ok"], na.rm = TRUE)),
    max_lim_diff_failed = suppressWarnings(max(lim_d[sep_m %in% TRUE & st == "risk"], na.rm = TRUE)),
    max_lim_lr_accepted = suppressWarnings(max(lim_lr[sep_m %in% TRUE & st == "ok"], na.rm = TRUE)),
    kept_dist_main = kept_dist, main_vs_limit = main_dev, seconds = round(el, 1),
    msg_counts = if (is.null(msg)) "" else gsub(".*Of these, ([^.]*)\\..*", "\\1", msg[1]))
  print(rows[[length(rows)]][, 1:22], digits = 3)
  flush.console()
}
res <- do.call(rbind, rows)
write.csv(res, out_csv, row.names = FALSE)
cat("Data sets drawn:", draws, "\n")
