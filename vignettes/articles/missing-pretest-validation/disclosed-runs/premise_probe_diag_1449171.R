# Diagnostic rerun of one data set of premise_probe_strata.R (seed 1449171,
# share .15, k = 6, one kept participant with outcome 1): which row reaches
# the 1e-8 limit in the separated refits that fail. Same data and resamples
# as the strata run; no new random numbers.
# Usage: Rscript premise_probe_diag_1449171.R <lib> <dir of premise_probe_lib.R>
args <- commandArgs(TRUE)
source(file.path(args[2], "premise_probe_lib.R"))
ns <- premise_setup(args[1])
s <- 1449171L
set.seed(s); invisible(runif(2e5))
repeat {
  base <- gen_base(50, 0.15)
  kept <- base$pretested == 1L & base$lost_pre & !base$lost_post
  K1 <- sum(base$y[kept]); K0 <- sum(kept) - K1
  if (min(K1, K0) == 1 && K1 + K0 >= 3) break
}
d <- make_real(base)
fit <- suppressWarnings(fit_solomon_glm(d$y_post, d$treat, d$pretested, y_pre = d$y_pre,
                       covariates = data.frame(m = d$m), family = binomial()))
model <- ns$.standardized_model(fit); b <- fit$covariate_scaling$coefficients
X <- model.matrix(model); y <- model$y
cat("coefficients of the main fit (standardized):\n"); print(signif(b, 4))
treat <- X[, "treat"]; pre <- X[, "pretested"]
cells <- split(seq_along(y), interaction(treat, pre, drop = TRUE)); ends <- cumsum(lengths(cells))
idx_all <- withr::with_seed(s, lapply(1:999, function(i)
  unlist(lapply(cells, function(r) r[sample.int(length(r), replace = TRUE)]), use.names = FALSE)))
kr <- X[, "m"] > 0
shown <- 0
for (i in 1:999) {
  idx <- idx_all[[i]]
  ev <- diff(c(0, cumsum(y[idx])[ends])); if (any(ev == 0 | ev == lengths(cells))) next
  kd <- sum(kr[idx]); ke <- sum(y[idx][kr[idx]])
  if (!(kd > 0 && (ke == 0 || ke == kd))) next
  r <- ns$.logistic_irls(X[idx, ], y[idx], start = b)
  if (is.null(r$fitted.values) || !ns$.degenerate_risk(r$fitted.values)) next
  fv <- r$fitted.values; w <- which.min(pmin(fv, 1 - fv))
  row <- idx[w]
  cat(sprintf("\nresample %d: kept drawn %d, converged %s at iteration %s; smallest tail %.2e at a %s row (treat %d, pretested %d, pre_obs %.3f, y %d); kept rows' largest distance %.2e\n",
              i, kd, r$converged, r$iter, min(pmin(fv, 1 - fv)), if (kr[row]) "kept" else "non-kept",
              X[row, "treat"], X[row, "pretested"], X[row, "pre_obs"], y[row], max(abs(fv[kr[idx]] - y[idx][kr[idx]]))))
  cat("refit coefficients:\n"); print(signif(r$coefficients, 4))
  cell_rows <- idx[X[idx, "treat"] == X[row, "treat"] & X[idx, "pretested"] == 1 & !kr[idx]]
  cat("that pretested cell's non-kept rows: pre_obs of events", paste(sort(round(unique(X[cell_rows[y[cell_rows] == 1], "pre_obs"]), 2)), collapse = " "),
      "\n  pre_obs of non-events", paste(sort(round(unique(X[cell_rows[y[cell_rows] == 0], "pre_obs"]), 2)), collapse = " "), "\n")
  shown <- shown + 1; if (shown == 3) break
}
