# Timing run for the #142 protocol's compute estimate. Not part of the study:
# it computes no bias, coverage, or rejection rate, only run times.
# Seeds 1421901 (four groups) and 1421902 (other families), outside the
# study's seeds. Uses the package at origin/master 70022ef (git archive).
args <- commandArgs(TRUE)
src <- args[1]; out <- args[2]
suppressMessages(pkgload::load_all(src, quiet = TRUE, export_all = FALSE))
gen <- function(n, k = 2L, family = "gaussian", r = 0.5) {
  g <- expand.grid(i = seq_len(n), pretested = 0:1, cond = seq_len(k) - 1L)
  x <- rnorm(nrow(g))
  lost_pre <- g$pretested == 1 & runif(nrow(g)) < plogis(-1 - 1.5 * x)
  eta <- r * x
  y <- switch(family,
    gaussian = eta + sqrt(1 - r^2) * rnorm(nrow(g)),
    binomial = rbinom(nrow(g), 1, plogis(qlogis(0.3) + x)),
    poisson = rpois(nrow(g), exp(log(3) + 0.3 * x - 0.045)))
  data.frame(y = y, treat = if (k == 2L) g$cond else factor(g$cond), pretested = g$pretested,
             pre_full = ifelse(g$pretested == 1, x, NA),
             pre_obs = ifelse(g$pretested == 1 & !lost_pre, x, NA))
}
tm <- function(expr_fun, reps) {
  t0 <- proc.time()[["elapsed"]]
  for (i in seq_len(reps)) suppressWarnings(expr_fun())
  1000 * (proc.time()[["elapsed"]] - t0) / reps
}
res <- list()
set.seed(1421901)
for (n in c(50L, 200L)) {
  d <- gen(n)
  res[[length(res) + 1]] <- data.frame(n = n, step = c(
    "fit_solomon_glm, gaussian, y_pre with missing (drop)",
    "fit_solomon_glm, gaussian, full y_pre (reference)",
    "fit_solomon_glm, gaussian, no y_pre",
    "lm + sandwich HC3 (direct fit)",
    "data generation"),
    ms = c(
      tm(function() fit_solomon_glm(d$y, d$treat, d$pretested, d$pre_obs), 60),
      tm(function() fit_solomon_glm(d$y, d$treat, d$pretested, d$pre_full), 60),
      tm(function() fit_solomon_glm(d$y, d$treat, d$pretested), 60),
      tm(function() { dd <- d; dd$m <- as.numeric(dd$pretested == 1 & is.na(dd$pre_obs));
        dd$x <- ifelse(dd$pretested == 1 & !is.na(dd$pre_obs), dd$pre_obs, 0)
        f <- lm(y ~ treat * pretested + x + m, dd); sandwich::vcovHC(f, type = "HC3") }, 60),
      tm(function() gen(n), 60)))
}
set.seed(1421902)
for (n in c(50L, 200L)) {
  db <- gen(n, family = "binomial"); dp <- gen(n, family = "poisson"); d6 <- gen(n, k = 3L)
  res[[length(res) + 1]] <- data.frame(n = n, step = c(
    "fit_solomon_glm binomial + marginal_solomon (difference)",
    "fit_solomon_glm poisson + marginal_solomon (difference)",
    "fit_solomon_glm, two treatments, y_pre with missing"),
    ms = c(
      tm(function() marginal_solomon(fit_solomon_glm(db$y, db$treat, db$pretested, db$pre_obs,
                                                     family = binomial())), 20),
      tm(function() marginal_solomon(fit_solomon_glm(dp$y, dp$treat, dp$pretested, dp$pre_obs,
                                                     family = poisson())), 20),
      tm(function() fit_solomon_glm(d6$y, d6$treat, d6$pretested, d6$pre_obs, control = "0"), 40)))
}
res <- do.call(rbind, res)
res$ms <- round(res$ms, 1)
write.csv(res, out, row.names = FALSE)
print(res)
cat(R.version.string, "\n")
