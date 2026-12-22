# Package probes for the premise of #142's separation text (not the #142/#143
# study). Shared code: data, the hand-made O5 layout, one probed bootstrap,
# and the limiting model.
#
# Run against an export of master e97bdc2 (git archive), installed into a
# private library:
#   R CMD INSTALL --no-docs --no-multiarch --library=<lib> <export>
# The scripts take <lib> as their first argument.
#
# O5 is emulated as decision-142, section 5, specifies the layout: the kept
# participants (pretested, with a posttest, without a pretest) get the
# pretest set to the center, so that their centered pretest (pre_obs) is 0,
# and an indicator column equal to 1 for them and 0 for everyone else. The
# package does not implement O5 yet, so the indicator is passed as a
# covariate named `m`. The center is the mean of the observed pretests among
# the analyzed pretested participants; adding values equal to that mean
# leaves the package's own center (`.pretest_center()`) unchanged.
#
# Seeds: only 1449001-1449199, logged in probe-seeds.md beside this file.

premise_setup <- function(lib) {
  .libPaths(c(lib, .libPaths()))
  suppressPackageStartupMessages(library(solomonR))
  stopifnot(as.character(utils::packageVersion("solomonR")) == "0.8.2.9000")
  invisible(asNamespace("solomonR"))
}

# One data set from the protocol's block B mechanism (binary outcome, null
# effects, pretest loss P1 at the given share, posttest loss S1), n per group.
# The order of the draws is the probe's own.
gen_base <- function(n = 50, share = 0.15) {
  cells <- expand.grid(pretested = c(1L, 0L), cond = 0:1)
  g <- rep(seq_len(nrow(cells)), each = n)
  pretested <- cells$pretested[g]
  treat <- as.integer(cells$cond[g] > 0)
  N <- length(g)
  x <- rnorm(N)
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  p_pre <- plogis(a - 1.5 * x)
  lost_pre <- pretested == 1L & runif(N) < p_pre
  lost_post <- runif(N) < plogis(-1 - 1.5 * x)
  y <- rbinom(N, 1, plogis(-1.0184 + x))
  data.frame(treat, pretested, x, p_pre, lost_pre, lost_post, y)
}

# Force exactly k kept participants, ceiling(k/2) in the control arm and the
# rest in the treated arm, chosen among the pretested participants with a
# posttest with probability proportional to the P1 loss probability; every
# other pretested participant keeps the pretest. `pattern` sets the kept
# participants' outcomes (control arm first, then treated):
#   all0, all1: all share the outcome 0 or 1;
#   mixed: alternating 1, 0, 1, ... (ceiling(k/2) events);
#   one1: exactly one event (in the control arm), the rest 0;
#   two1: exactly two events, one in each arm, the rest 0.
make_case <- function(base, k, pattern) {
  d <- base
  kc <- ceiling(k / 2); kt <- k - kc
  pick <- function(arm, size) {
    cand <- which(d$pretested == 1L & d$treat == arm & !d$lost_post)
    if (size == 0) return(integer(0))
    cand[sample.int(length(cand), size, prob = d$p_pre[cand])]
  }
  kept <- c(pick(0L, kc), pick(1L, kt))
  d$kept <- FALSE
  d$kept[kept] <- TRUE
  yk <- switch(pattern,
    all0 = rep(0L, k), all1 = rep(1L, k),
    mixed = rep_len(c(1L, 0L), k),
    one1 = c(1L, rep(0L, k - 1L)),
    two1 = c(1L, rep(0L, kc - 1L), 1L, rep(0L, kt - 1L)))
  d$y[kept] <- yk
  d$y_post <- ifelse(d$lost_post, NA_integer_, d$y)
  analyzed_with_pre <- d$pretested == 1L & !d$lost_post & !d$kept
  center <- mean(d$x[analyzed_with_pre])
  d$y_pre <- ifelse(d$pretested == 1L, d$x, NA_real_)
  d$y_pre[d$kept] <- center
  d$m <- as.numeric(d$kept)
  attr(d, "center") <- center
  d
}

# The O5 layout of a data set as drawn (no forcing): the kept participants
# are the pretested participants with a posttest whose pretest was lost.
make_real <- function(base) {
  d <- base
  d$kept <- d$pretested == 1L & d$lost_pre & !d$lost_post
  d$y_post <- ifelse(d$lost_post, NA_integer_, d$y)
  analyzed_with_pre <- d$pretested == 1L & !d$lost_post & !d$lost_pre
  center <- mean(d$x[analyzed_with_pre])
  d$y_pre <- ifelse(d$pretested == 1L & !d$lost_pre, d$x, NA_real_)
  d$y_pre[d$kept] <- center
  d$m <- as.numeric(d$kept)
  attr(d, "center") <- center
  d
}

# The probe of one data set: the O5 fit, marginal_solomon()'s bootstrap with
# its every refit recorded through trace(), and the resamples reproduced from
# the same seed (withr::with_seed(), as the package draws them).
probe_one <- function(d, seed, R = 999L, scale = c("difference", "ratio")) {
  ns <- asNamespace("solomonR")
  warn_fit <- character(0)
  fit <- withCallingHandlers(
    fit_solomon_glm(d$y_post, d$treat, d$pretested, y_pre = d$y_pre,
                    covariates = data.frame(m = d$m), family = stats::binomial()),
    warning = function(w) { warn_fit <<- c(warn_fit, conditionMessage(w)); invokeRestart("muffleWarning") })
  # The model the bootstrap refits, as marginal_solomon() builds it.
  model <- if (!is.null(fit$covariate_scaling)) ns$.standardized_model(fit) else fit$model
  b <- if (!is.null(fit$covariate_scaling)) fit$covariate_scaling$coefficients else stats::coef(fit$model)
  X <- stats::model.matrix(model)
  y <- model$y
  mcol <- which(colnames(X) == "m")
  kept_rows <- X[, mcol] > 0
  stopifnot(sum(kept_rows) == sum(d$kept))
  # The kept participants sit at the center: their centered pretest is 0.
  pre_obs_kept <- if (any(kept_rows)) max(abs(X[kept_rows, "pre_obs"])) else NA_real_
  mu_main <- stats::plogis(drop(X %*% b))

  # Record every call of .logistic_irls().
  rec <- new.env()
  rec$calls <- list()
  assign(".premise_rec", rec, envir = globalenv())
  suppressMessages(trace(".logistic_irls", where = ns, print = FALSE,
    tracer = quote(assign("cur", list(X = X, y = y), envir = get(".premise_rec", envir = globalenv()))),
    exit = quote({
      .r <- get(".premise_rec", envir = globalenv())
      .r$calls[[length(.r$calls) + 1L]] <- c(.r$cur, list(res = returnValue()))
    })))
  warn_mg <- character(0)
  # With seed = NULL the bootstrap draws from the session's stream; its
  # state before and after is kept, so that the resamples can be
  # reproduced and checked to use exactly the same draws.
  state0 <- if (is.null(seed)) get(".Random.seed", envir = globalenv()) else NULL
  mg <- withCallingHandlers(
    marginal_solomon(fit, scale = scale, R = R, seed = seed),
    warning = function(w) { warn_mg <<- c(warn_mg, conditionMessage(w)); invokeRestart("muffleWarning") })
  state1 <- if (is.null(seed)) get(".Random.seed", envir = globalenv()) else NULL
  suppressMessages(untrace(".logistic_irls", where = ns))
  calls <- rec$calls
  rm(".premise_rec", envir = globalenv())

  # The resamples, reproduced.
  treat <- as.integer(X[, "treat"]); pretested <- as.integer(X[, "pretested"])
  cells <- split(seq_along(y), interaction(treat, pretested, drop = TRUE))
  sizes <- lengths(cells); ends <- cumsum(sizes)
  draw <- function() lapply(seq_len(R), function(i) {
    unlist(lapply(cells, function(rows) rows[sample.int(length(rows), replace = TRUE)]), use.names = FALSE)
  })
  if (is.null(seed)) {
    assign(".Random.seed", state0, envir = globalenv())
    idx_all <- draw()
    stopifnot(identical(get(".Random.seed", envir = globalenv()), state1))
  } else {
    idx_all <- withr::with_seed(seed, draw())
  }

  n_est <- length(mg$effects$estimate)
  boot <- matrix(NA_real_, R, n_est)
  out <- data.frame(i = seq_len(R), status = NA_character_, k_drawn = NA_integer_,
                    kept_events = NA_integer_, sep_m = NA, iter = NA_integer_,
                    kept_dist = NA_real_, min_tail = NA_real_,
                    lim_diff = NA_real_, lim_logratio = NA_real_, risk_kind = NA_character_,
                    stringsAsFactors = FALSE)
  cell_sep <- vapply(idx_all, function(idx) {
    events <- diff(c(0, cumsum(y[idx])[ends]))
    any(events == 0 | events == sizes)
  }, TRUE)
  same_X <- function(call_j, idx) {
    call_j <= length(calls) && identical(dim(calls[[call_j]]$X), dim(X[idx, , drop = FALSE])) &&
      max(abs(calls[[call_j]]$X - X[idx, , drop = FALSE])) == 0
  }
  n_maxit <- 0L
  j <- 0L
  for (i in seq_len(R)) {
    idx <- idx_all[[i]]
    kd <- sum(kept_rows[idx]); ke <- sum(y[idx][kept_rows[idx]])
    out$k_drawn[i] <- kd; out$kept_events[i] <- ke
    out$sep_m[i] <- kd > 0 && (ke == 0 || ke == kd)
    if (cell_sep[i]) { out$status[i] <- "separated"; next }
    j <- j + 1L
    stopifnot(same_X(j, idx))
    cl <- calls[[j]]
    res <- cl$res
    if (identical(res$reason, "maxit")) {
      # The refit in the orthonormal basis follows, unless the rank check
      # failed the resample; the next call then belongs to the next resample.
      n_maxit <- n_maxit + 1L
      nxt <- which(!cell_sep & seq_len(R) > i)[1]
      if (j < length(calls) && !(is.finite(nxt) && same_X(j + 1L, idx_all[[nxt]]))) {
        j <- j + 1L; res <- calls[[j]]$res
      } else {
        res <- list(converged = FALSE, reason = "rank")
      }
    }
    fv <- res$fitted.values
    if (!is.null(fv) && ns$.degenerate_risk(fv)) {
      out$status[i] <- "risk"; out$risk_kind[i] <- "fitted risk within 1e-8"
    } else if (!isTRUE(res$converged)) {
      out$status[i] <- res$reason
      if (identical(res$reason, "risk")) out$risk_kind[i] <- "inside the refit"
    } else {
      out$status[i] <- "ok"
      boot[i, ] <- ns$.marginal_all(res$coefficients, cl$X, pretested[idx], scale)
    }
    if (!is.null(fv)) {
      out$iter[i] <- if (is.null(res$iter)) NA_integer_ else res$iter
      out$min_tail[i] <- min(pmin(fv, 1 - fv))
      if (kd > 0) {
        kr <- kept_rows[idx]
        out$kept_dist[i] <- max(abs(fv[kr] - y[idx][kr]))
      }
      # Every converged refit separated in the indicator, accepted or failed
      # by the 1e-8 check, against the limiting model.
      if (isTRUE(out$sep_m[i]) && isTRUE(res$converged) && !is.null(res$coefficients)) {
        lim <- limit_contrasts(cl$X, y[idx], pretested[idx], mcol, scale)
        diffs <- ns$.marginal_all(res$coefficients, cl$X, pretested[idx], scale) - lim
        is_diff <- rep(scale, each = n_est / length(scale)) == "difference"
        out$lim_diff[i] <- max(abs(diffs[is_diff]), na.rm = TRUE)
        out$lim_logratio[i] <- if (any(!is_diff)) max(abs(diffs[!is_diff]), na.rm = TRUE) else NA
      }
    }
  }
  stopifnot(j == length(calls))
  failed <- out$status != "ok"
  se_rep <- apply(boot[!failed, , drop = FALSE], 2, stats::sd, na.rm = TRUE)

  # The main estimate against the limiting model, when the data set itself is
  # separated in the indicator (every kept participant shares an outcome).
  main_lim <- c(diff = NA_real_, logratio = NA_real_)
  ky <- y[kept_rows]
  if (any(kept_rows) && (all(ky == 0) || all(ky == 1))) {
    lim <- limit_contrasts(X, y, pretested, mcol, scale)
    est <- ns$.marginal_all(b, X, pretested, scale)
    is_diff <- rep(scale, each = n_est / length(scale)) == "difference"
    main_lim <- c(diff = max(abs(est - lim)[is_diff], na.rm = TRUE),
                  logratio = max(abs(est - lim)[!is_diff], na.rm = TRUE))
  }
  list(
    fit = fit, mg = mg, per_resample = out, boot = boot,
    failures_pkg = mg$failures, failures_rep = sum(failed),
    se_pkg = mg$effects$std.error, se_rep = se_rep,
    withheld = all(is.na(mg$effects$conf.low)),
    kept_main = if (any(kept_rows)) max(abs(mu_main[kept_rows] - y[kept_rows])) else NA_real_,
    main_lim = main_lim,
    n_cells = c(nC = sum(pretested == 1 & treat == 0), nT = sum(pretested == 1 & treat == 1)),
    pre_obs_kept = pre_obs_kept, n_maxit = n_maxit,
    deviance = -2 * sum(y * log(mu_main) + (1 - y) * log1p(-mu_main)),
    warn_fit = warn_fit, warn_mg = warn_mg
  )
}

# The limiting model of a design separated in the indicator: the kept rows
# (indicator > 0) take their shared outcome as their risk under either
# treatment; the other rows are fitted without the indicator (glm.fit with a
# tight tolerance). The contrasts follow marginal_solomon()'s standardization
# (.marginal_contrasts() on the four standardized risks).
limit_contrasts <- function(X, y, pretested, mcol, scale) {
  ns <- asNamespace("solomonR")
  kr <- X[, mcol] > 0
  yk <- unique(y[kr]); stopifnot(length(yk) == 1L)
  Xo <- X[!kr, -mcol, drop = FALSE]
  f <- stats::glm.fit(Xo, y[!kr], family = stats::binomial(),
                      control = stats::glm.control(epsilon = 1e-14, maxit = 100))
  bo <- f$coefficients
  Xn <- X[, -mcol, drop = FALSE]
  b_t <- bo[["treat"]]; b_tp <- bo[["treat:pretested"]]
  base <- drop(Xn %*% bo) - Xn[, "treat"] * b_t - Xn[, "treat:pretested"] * b_tp
  pre <- pretested == 1L
  risk_at <- function(t) {
    r <- stats::plogis(base + t * b_t + t * b_tp * pre)
    r[kr] <- yk
    r
  }
  r1 <- risk_at(1); r0 <- risk_at(0)
  r <- c(t1p1 = mean(r1[pre]), t0p1 = mean(r0[pre]), t1p0 = mean(r1[!pre]), t0p0 = mean(r0[!pre]))
  unlist(lapply(scale, function(s) ns$.marginal_contrasts(r, s)), use.names = FALSE)
}
