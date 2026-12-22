# Family size, thresholds and operating characteristics of the #143 rules.
# Exact binomial and normal calculations only; no random numbers.
bias <- c(A = 24 * 11 + 2 * 5 + 4 * 5, B = 8 * 20, C = 4 * 12, D = 8 * 3)
level <- c(A = 4 * (10 + 10 + 5 + 5 + 4 + 4) + 2 * 3 + 4 * 3, B = 4 * (9 + 12), C = 4 * 5, D = 0)
cover <- c(A = 24 * 2, B = 8 * 2 * 2, C = 4 * 2 * 2, D = 0)
C <- sum(bias) + sum(level) + sum(cover)
cat("bias", bias, "=", sum(bias), "\nlevel", level, "=", sum(level), "\ncoverage", cover, "=", sum(cover), "\nC =", C, "\n")
a <- 0.05 / C
cat(sprintf("per-test level .05/C = %.3g; two-sided z = %.3f; one-sided z = %.3f\n", a, qnorm(1 - a / 2), qnorm(1 - a)))
thr <- function(R, p0) { k <- 0:R; min(k[pbinom(k - 1, R, p0, lower.tail = FALSE) < a]) }  # smallest k with P(X >= k) < a
for (R in c(5000, 4000, 3000, 2000)) {
  kf <- thr(R, 0.05); km <- thr(R, 0.075)
  pf <- function(p) pbinom(kf - 1, R, p, lower.tail = FALSE)
  pm <- function(p) pbinom(km - 1, R, p, lower.tail = FALSE)
  zb <- qnorm(1 - a / 2)
  cat(sprintf("R %d: MCSE(.05) %.4f; fails at >= %.4f [P(fail) .055 %.3f, .06 %.3f, .065 %.3f, .07 %.3f, .075 %.3f]; material at >= %.4f [P(mat) .09 %.3f, .10 %.3f]; bias of 0.1 empirical SE flagged with P %.3f\n",
              R, sqrt(.05 * .95 / R), kf / R, pf(.055), pf(.06), pf(.065), pf(.07), pf(.075), km / R, pm(.09), pm(.10),
              pnorm(0.1 * sqrt(R) - zb) + pnorm(-0.1 * sqrt(R) - zb)))
}
# Bias tiers on the outcome scale: empirical SE of Pretest x Treatment
# (unadjusted, about 33% lost): sqrt(4 / (0.67 n)); adjusted about sqrt(1 - rho^2 / 2) times.
zb <- qnorm(1 - a / 2); zm <- qnorm(1 - a)
for (R in c(5000, 2000)) for (n in c(50, 200)) {
  se <- sqrt(4 / (0.6707 * n)); m <- se / sqrt(R)
  cat(sprintf("R %d n %d: empirical SE %.3f, MCSE %.4f; departs (50%% power) at %.3f; material (50%%) at %.3f, (95%%) at %.3f\n",
              R, n, se, m, zb * m, 0.02 + zm * m, 0.02 + (zm + 1.645) * m))
}
# Binary risk differences, p near .3 in each group
for (R in c(5000, 2000)) for (n in c(50, 200)) {
  se <- sqrt(4 * 0.21 / (0.6707 * n)); m <- se / sqrt(R)
  cat(sprintf("binary R %d n %d: empirical SE %.3f, MCSE %.4f; departs at %.4f; material (50%%) at %.4f (tolerance %.4f)\n",
              R, n, se, m, zb * m, 0.02 * sqrt(0.21) + zm * m, 0.02 * sqrt(0.21)))
}
cat(sprintf("Morris et al. (2019, eq. 1): replications for an MCSE of 0.005 at coverage .95: %.0f\n", 0.95 * 0.05 / 0.005^2))
