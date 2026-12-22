# Diagnostic, deterministic (no random numbers): where does the recheck's
# check3 refit with 12 kept rows fail? Instrumented copy of .logistic_irls()
# from the e97bdc2 export. The data are the recheck's own construction
# (sep_irls_check3.R, in a temporary working folder).
# Usage: Rscript premise_diag_recheck_check3.R <dir holding lib/, the e97bdc2 install>
args <- commandArgs(TRUE); D <- args[1]
.libPaths(c(file.path(D, "lib"), .libPaths()))
irls <- get(".logistic_irls", asNamespace("solomonR"))
dg <- get(".degenerate_risk", asNamespace("solomonR"))
trace_irls <- function(X, y, start, epsilon = 1e-8, maxit = 25L) {
  events <- y == 1
  deviance <- function(mu) -2 * (sum(log(mu[events])) + sum(log1p(-mu[!events])))
  b <- start; eta <- drop(X %*% b); mu <- plogis(eta); dev <- deviance(mu)
  cat(sprintf("start: dev %.6f, min mu %.3e, max mu %.6f\n", dev, min(mu), max(mu)))
  for (iter in seq_len(maxit)) {
    w <- mu * (1 - mu); z <- eta + (y - mu) / w
    if (!all(is.finite(z))) { cat("iter", iter, ": z not finite\n"); return(invisible()) }
    root <- sqrt(w); q <- qr(root * X, tol = 1e-11)
    if (q$rank < ncol(X)) { cat("iter", iter, ": weighted rank", q$rank, "; degenerate", dg(mu), "\n"); return(invisible()) }
    b <- qr.coef(q, root * z); eta <- drop(X %*% b); mu <- plogis(eta); dev_new <- deviance(mu)
    cat(sprintf("iter %2d: dev %.10f, rel change %.3e, gamma %.4f, min mu %.3e\n", iter, dev_new,
                abs(dev_new - dev) / (abs(dev_new) + 0.1), b[6], min(mu)))
    if (abs(dev_new - dev) / (abs(dev_new) + 0.1) < epsilon) { cat("converged\n"); return(invisible()) }
    dev <- dev_new
  }
}
phi <- (sqrt(5) - 1) / 2
build <- function(m_cell, k_arm, kept_y_fun) {
  out <- list(); s <- 0
  for (tr in 0:1) for (pt in 1:0) {
    kk <- if (pt == 1) k_arm[tr + 1] else 0
    nz <- m_cell - kk
    x <- qnorm((seq_len(nz) - 0.5) / nz)
    u <- ((seq_len(nz) + s) * phi) %% 1; s <- s + nz
    y <- as.integer(u < plogis(-1.0184 + x))
    d <- data.frame(treat = tr, pre = pt, z = if (pt == 1) x else 0, m = 0, y = y)
    if (kk > 0) d <- rbind(d, data.frame(treat = tr, pre = 1, z = 0, m = 1, y = kept_y_fun(kk, tr)))
    out[[length(out) + 1]] <- d
  }
  do.call(rbind, out)
}
X_of <- function(d) cbind(1, d$treat, d$pre, d$treat * d$pre, d$z, d$m)
for (k in c(4, 6)) {
  cat("==== cell 33, kept", 2 * k, "\n")
  d0 <- build(33, c(k, k), function(kk, tr) if (tr == 0) c(1L, rep(0L, kk - 1)) else rep(0L, kk))
  st <- suppressWarnings(coef(glm(y ~ treat * pre + z + m, binomial, data = d0)))
  d1 <- build(33, c(k, k), function(kk, tr) rep(0L, kk))
  trace_irls(X_of(d1), d1$y, unname(st))
  r <- irls(X_of(d1), d1$y, unname(st)); cat("package:", isTRUE(r$converged), r$reason, "\n")
}
