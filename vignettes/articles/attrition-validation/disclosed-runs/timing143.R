# Timing only, before the #143 protocol is posted: no performance measure is
# computed. Package: git archive of origin/master 70022ef, pkgload::load_all().
# Seeds 1439001 to 1439004, which the study does not use.
suppressMessages(pkgload::load_all(commandArgs(trailingOnly = TRUE)[[1]], quiet = TRUE))
lg <- function(x) 1 / (1 + exp(-x))
gen <- function(n, rho, k = 1) {
  conds <- c("C", paste0("T", seq_len(k)))
  g <- expand.grid(i = seq_len(n), cond = conds, pretested = c(1L, 0L), stringsAsFactors = FALSE)
  z <- rnorm(nrow(g))
  trt <- g$cond != "C"
  y <- rho * z + sqrt(1 - rho^2) * rnorm(nrow(g))
  lost <- ifelse(trt, runif(nrow(g)) < 0.329261, runif(nrow(g)) < lg(-1 - 1.5 * z))
  y[lost] <- NA
  data.frame(cond = g$cond, treat = as.integer(trt), pretested = g$pretested,
             y_pre = ifelse(g$pretested == 1L, z, NA), y_post = y, z = z)
}
tm <- function(expr, reps) { t0 <- proc.time()[["elapsed"]]; for (i in seq_len(reps)) force(expr()); (proc.time()[["elapsed"]] - t0) / reps }
out <- list()
set.seed(1439001)
for (n in c(50, 200)) {
  d <- gen(n, 0.5)
  out[[sprintf("glm 1T n=%d, two fits", n)]] <- tm(function() {
    a <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, y_pre, data = d))
    u <- suppressWarnings(fit_solomon_glm(y_post, treat, pretested, data = d[!(d$pretested == 1 & is.na(d$y_pre)), ]))
  }, 40)
  out[[sprintf("data generation n=%d", n)]] <- tm(function() gen(n, 0.5), 200)
}
set.seed(1439002)
for (n in c(50, 200)) {
  d <- gen(n, 0.5, k = 2)
  out[[sprintf("glm 2T n=%d, two fits", n)]] <- tm(function() {
    a <- suppressWarnings(fit_solomon_glm(y_post, cond, pretested, y_pre, control = "C", data = d))
    u <- suppressWarnings(fit_solomon_glm(y_post, cond, pretested, control = "C", data = d))
  }, 20)
}
set.seed(1439003)
for (n in c(50, 200)) {
  d <- gen(n, 0.5)
  d$id <- seq_len(nrow(d))
  y2 <- 0.4 * d$z + sqrt(1 - 0.16) * rnorm(nrow(d))
  y2[is.na(d$y_post) | runif(nrow(d)) < lg(-1.5 - d$y_post)] <- NA
  long <- rbind(transform(d, occasion = 1), transform(d, occasion = 2, y_post = y2))
  out[[sprintf("mmrm n=%d, two fits", n)]] <- tm(function() {
    a <- suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, y_pre, data = long))
    u <- suppressWarnings(fit_solomon_mmrm(y_post, treat, pretested, id, occasion, data = long))
  }, 4)
}
set.seed(1439004)
for (n in c(50, 200)) {
  d <- gen(n, 0.5)
  d$yb <- ifelse(is.na(d$y_post), NA, as.integer(d$y_post > qnorm(0.7)))
  out[[sprintf("binary n=%d, two fits and two marginal (delta)", n)]] <- tm(function() {
    a <- suppressWarnings(fit_solomon_glm(yb, treat, pretested, y_pre, family = binomial(), data = d))
    u <- suppressWarnings(fit_solomon_glm(yb, treat, pretested, family = binomial(), data = d))
    ma <- suppressWarnings(marginal_solomon(a, scale = "difference", method = "delta"))
    mu <- suppressWarnings(marginal_solomon(u, scale = "difference", method = "delta"))
  }, 10)
}
res <- data.frame(step = names(out), seconds = round(unlist(out), 4), row.names = NULL)
print(res)
cat("R", as.character(getRversion()), "; mmrm", as.character(packageVersion("mmrm")), "; cores", parallel::detectCores(), "\n")
