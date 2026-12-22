# Arithmetic for the #142 protocol: intercepts, true values, thresholds.
# No simulation and no random numbers.
f <- function(x) formatC(x, format = "f", digits = 4)
cat("== Loss intercepts: E[plogis(a - 1.5 V)] = s, V ~ N(0, 1)\n")
share <- function(a) integrate(function(v) plogis(a - 1.5 * v) * dnorm(v), -Inf, Inf, rel.tol = 1e-12)$value
for (s in c(0.15, 0.33)) {
  a <- uniroot(function(a) share(a) - s, c(-10, 5), tol = 1e-12)$root
  cat("share", s, ": a =", f(a), "\n")
}
cat("P1 at a = -1 (the issue's check):", f(share(-1)), "\n")
cat("== Posttest loss S1/S2: plogis(-1 - 1.5 X)\n")
p_obs <- integrate(function(x) (1 - plogis(-1 - 1.5 * x)) * dnorm(x), -Inf, Inf, rel.tol = 1e-12)$value
mu_obs <- integrate(function(x) x * (1 - plogis(-1 - 1.5 * x)) * dnorm(x), -Inf, Inf, rel.tol = 1e-12)$value / p_obs
cat("share lost:", f(1 - p_obs), " E[X | posttest observed]:", f(mu_obs), "\n")
cat("H under S1: T|pre = T|unpre = ATE =", f(0.3 + 0.2 * mu_obs), "\n")
cat("== Binary: base risk .3 in the control unpretested group, beta = 1\n")
w_none <- function(x) dnorm(x)
w_s1 <- function(x) (1 - plogis(-1 - 1.5 * x)) * dnorm(x) / p_obs
risk <- function(eta0, beta, w, link = plogis) integrate(function(x) link(eta0 + beta * x) * w(x), -12, 12, rel.tol = 1e-12)$value
b0 <- uniroot(function(b) risk(b, 1, w_none) - 0.3, c(-5, 5), tol = 1e-12)$root
cat("beta0 =", f(b0), "(qlogis(.3) =", f(qlogis(.3)), ")\n")
contr <- function(m) {  # m: named cell means pt, pc, ut, uc
  c(`ATE` = ((m["pt"] - m["pc"]) + (m["ut"] - m["uc"])) / 2,
    `Pretest x Treatment` = (m["pt"] - m["pc"]) - (m["ut"] - m["uc"]),
    `Treatment | pretested` = m["pt"] - m["pc"], `Treatment | unpretested` = m["ut"] - m["uc"],
    `Pretest effect | control` = m["pc"] - m["uc"], `Pretest effect | treated` = m["pt"] - m["ut"],
    `Pretest main effect` = ((m["pc"] - m["uc"]) + (m["pt"] - m["ut"])) / 2)
}
ratio <- function(m) {
  # As .marginal_contrasts() (R/solomon_marginal.R, lines 230-245) on the log scale.
  c(`ATE` = log((m["pt"] + m["ut"]) / 2) - log((m["pc"] + m["uc"]) / 2), `Pretest x Treatment` = log(m["pt"] / m["pc"]) - log(m["ut"] / m["uc"]),
    `Treatment | pretested` = log(m["pt"] / m["pc"]), `Treatment | unpretested` = log(m["ut"] / m["uc"]),
    `Pretest effect | control` = log(m["pc"] / m["uc"]), `Pretest effect | treated` = log(m["pt"] / m["ut"]),
    `Pretest main effect` = log((m["pt"] + m["pc"]) / 2) - log((m["ut"] + m["uc"]) / 2))
}
cells <- function(eta0, beta, d, p, s, w, link) {
  c(pt = risk(eta0 + d + p + s, beta, w, link), pc = risk(eta0 + p, beta, w, link),
    ut = risk(eta0 + d, beta, w, link), uc = risk(eta0, beta, w, link))
}
show <- function(label, m) {
  m0 <- m; m <- unname(m); names(m) <- names(m0)
  cat(label, "cells:", paste(names(m), f(m), collapse = " "), "\n")
  dd <- unname(contr(m)); rr <- unname(ratio(m))
  labs <- c("ATE", "Pretest x Treatment", "Treatment | pretested", "Treatment | unpretested",
            "Pretest effect | control", "Pretest effect | treated", "Pretest main effect")
  for (k in seq_along(labs)) cat(sprintf("  %-26s diff %s  log-ratio %s\n", labs[k], f(dd[k]), f(rr[k])))
}
for (post in c("none", "S1")) {
  w <- if (post == "none") w_none else w_s1
  show(paste("binary null", post), cells(b0, 1, 0, 0, 0, w, plogis))
  show(paste("binary non-null", post), cells(b0, 1, 0.5, 0.25, 0.25, w, plogis))
}
cat("binary outcome SD at .3:", f(sqrt(.21)), " tolerance 0.02 SD:", f(0.02 * sqrt(.21)), "\n")
cat("== Count: mean 3 in the control unpretested group, beta = 0.3\n")
b0c <- log(3) - 0.3^2 / 2
cat("beta0 =", f(b0c), "\n")
for (post in c("none", "S1")) {
  w <- if (post == "none") w_none else w_s1
  show(paste("count null", post), cells(b0c, 0.3, 0, 0, 0, w, exp))
  show(paste("count non-null", post), cells(b0c, 0.3, 0.2, 0.1, 0.1, w, exp))
}
v_count <- 3 + 9 * (exp(0.09) - 1)
cat("count SD in the control unpretested group:", f(sqrt(v_count)), " tolerance:", f(0.02 * sqrt(v_count)), "\n")

cat("== Multiplicity and thresholds\n")
R <- 5000
C_O5 <- c(R1 = 360 * 6 + 48 * 10 + 32 * 12, R2 = 360 * 6 + 48 * 10 + 32 * 12,
          R4 = 6 * 18 * 2 + 10 * 2 + 24 * 2)
C <- sum(C_O5)
alpha <- 0.05 / C
z <- qnorm(1 - alpha)
cat("C per method:", C, paste(names(C_O5), C_O5, collapse = " "), " alpha/C:", signif(alpha, 3), " z*:", f(z), "\n")
k_cov <- qbinom(1 - alpha, R, 0.05) + 1  # misses >= k_cov fails: P(X >= k) <= alpha
while (pbinom(k_cov - 1, R, 0.05, lower.tail = FALSE) > alpha) k_cov <- k_cov + 1
while (pbinom(k_cov - 2, R, 0.05, lower.tail = FALSE) <= alpha) k_cov <- k_cov - 1
cat("R2(i): fails if misses >=", k_cov, "of", R, "-> coverage <=", f(1 - k_cov / R),
    " P(fail | true .95):", signif(pbinom(k_cov - 1, R, .05, lower.tail = FALSE), 3), "\n")
for (cv in c(.945, .94, .935, .93, .925)) cat("  P(fail | true coverage", cv, ") =",
  f(pbinom(k_cov - 1, R, 1 - cv, lower.tail = FALSE)), "\n")
for (Rr in c(4000, 3000)) {
  k <- 1; while (pbinom(k - 1, Rr, 0.05, lower.tail = FALSE) > alpha) k <- k + 1
  cat("  at R =", Rr, ": fails if coverage <=", f(1 - k / Rr), "; P(fail | .945) =",
      f(pbinom(k - 1, Rr, .055, lower.tail = FALSE)), "; P(fail | .94) =",
      f(pbinom(k - 1, Rr, .06, lower.tail = FALSE)), "; P(fail | .935) =",
      f(pbinom(k - 1, Rr, .065, lower.tail = FALSE)), "; P(fail | .93) =", f(pbinom(k - 1, Rr, .07, lower.tail = FALSE)), "\n")
}
cat("coverage MCSE at .95: R=5000", f(sqrt(.95 * .05 / 5000)), " R=4000", f(sqrt(.95 * .05 / 4000)),
    " R=3000", f(sqrt(.95 * .05 / 3000)), " R=2000", f(sqrt(.95 * .05 / 2000)), "\n")
cat("R1: a cell fails when |d| > 0.02 + z* MCSE(d):\n")
for (sdd in c(0.02, 0.05, 0.10, 0.15)) {
  m <- sdd / sqrt(R)
  thr <- 0.02 + z * m
  pf <- function(b) pnorm((b - thr) / m) + pnorm((-b - thr) / m)
  cat(sprintf("  SD(d) %.2f: MCSE %.4f, threshold %.4f; P(fail | bias .025) %.3f, | .03 %.3f, | .04 %.3f\n",
              sdd, m, thr, pf(.025), pf(.03), pf(.04)))
}
cat("R4: mean over K cells; MCSE of the mean = sqrt(sum MCSE_k^2)/K\n")
for (K in c(72, 120, 180, 360)) for (m in c(0.0014)) {
  mm <- m / sqrt(K); cat(sprintf("  K %d, cell MCSE %.4f: mean MCSE %.5f; bias fails above %.4f\n", K, m, mm, 0.005 + z * mm))
}
for (K in c(72, 120, 180, 360)) for (pd in c(0.02, 0.05)) {
  m <- sqrt(pd / R); mm <- m / sqrt(K)
  cat(sprintf("  K %d, discordance %.2f: cell MCSE %.4f, mean MCSE %.5f; coverage difference fails below %.4f\n",
              K, pd, m, mm, -(0.005 + z * mm)))
}
cat("R3 (arm check): family size and thresholds\n")
C3 <- 360 + 4 + 48 * 2
a3 <- 0.05 / C3
k3 <- 1; while (pbinom(k3 - 1, R, 0.05, lower.tail = FALSE) > a3) k3 <- k3 + 1
cat("  C3 =", C3, " alpha/C3 =", signif(a3, 3), " fails if rejections >=", k3, "of", R, "(rate", f(k3 / R), ")",
    " P(fail | .06):", f(pbinom(k3 - 1, R, .06, lower.tail = FALSE)), " | .065:", f(pbinom(k3 - 1, R, .065, lower.tail = FALSE)), "\n")
cat("Missing estimates: more than 1% of", R, "is more than", 0.01 * R, "\n")
cat("k = 1 kept participant: P at n = 50 per group, share .15 (100 pretested):",
    signif(dbinom(1, 100, .15), 3), "; share .33:", signif(dbinom(1, 100, .33), 3), "\n")
