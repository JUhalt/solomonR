# Independent arithmetic for the review of the #142 protocol (November 15, 2026).
# Numerical integration and closed forms only. No random numbers, no simulation.
E <- function(f) integrate(function(v) f(v) * dnorm(v), -12, 12, rel.tol = 1e-10,
                           subdivisions = 2000L)$value
lose <- function(a, d) plogis(a - 1.5 * d)
pobs <- function(x) plogis(1 + 1.5 * x)
cat("== 1. Loss intercepts, S1, outcome SDs\n")
for (s in c(.15, .33)) cat("share", s, "a =", uniroot(function(a) E(function(v) lose(a, v)) - s,
                                                       c(-6, 2), tol = 1e-12)$root, "\n")
cat("S1 share lost:", 1 - E(pobs), "  mean X among observed:", E(function(v) v * pobs(v)) / E(pobs), "\n")
cat("H, S1 truth:", 0.3 + 0.2 * E(function(v) v * pobs(v)) / E(pobs), "\n")
cat("binary base risk:", E(function(v) plogis(-1.0184 + v)), " SD:", sqrt(.3 * .7), "\n")
mu <- function(v) exp(1.0536 + 0.3 * v)
m1 <- E(mu); vm <- E(function(v) mu(v)^2) - m1^2
cat("count mean:", m1, " SD with baseline:", sqrt(m1 + vm), " SD sqrt(3):", sqrt(3),
    " tolerances:", 0.02 * sqrt(m1 + vm), 0.02 * sqrt(3), "\n")

cat("\n== 2. Critical values\n")
for (C in c(6332, 5516, 460, 3024, 2160)) cat("C", C, " z* =", round(qnorm(1 - .05 / C), 3), "\n")

cat("\n== 3. R3 at C3 = 460, R = 5,000\n")
a3 <- .05 / 460; R <- 5000
k3 <- 0; while (pbinom(k3 - 1, R, .05, lower.tail = FALSE) >= a3) k3 <- k3 + 1
cat("fails at >=", k3, " (rate", k3 / R, ") size", signif(pbinom(k3 - 1, R, .05, lower.tail = FALSE), 3),
    " P(fail | .06)", round(pbinom(k3 - 1, R, .06, lower.tail = FALSE), 3),
    " P(fail | .065)", round(pbinom(k3 - 1, R, .065, lower.tail = FALSE), 3), "\n")

cat("\n== 4. The adopted R4 count rule, with the pairing to REF\n")
# Normal approximation to the two cell coverages (method, REF), equal true coverage cv,
# discordance delta (share of replications in which exactly one interval covers).
count_rule <- function(cv, delta, R = 5000, K = 360, cut = .94) {
  v <- cv * (1 - cv) / R; vd <- delta / R
  rho <- (2 * v - vd) / (2 * v)
  t <- (cut - cv) / sqrt(v)
  # P(method < cut, REF >= cut)
  p <- integrate(function(x) dnorm(x) * pnorm((t - rho * x) / sqrt(1 - rho^2), lower.tail = FALSE),
                 -Inf, t)$value
  pref <- pnorm(t, lower.tail = FALSE)
  c(rho = rho, p_cell = p, expected = K * p, P_fail = 1 - pbinom(1, K, p),
    unpaired_expected = K * pnorm(t))
}
for (d in c(.01, .02, .05)) print(round(count_rule(.945, d), 4))
print(round(count_rule(.95, .02), 5))

cat("\n== 5. R4 thresholds (paired bias, paired coverage)\n")
for (z in c(2.58, 4.317)) for (K in c(360, 72)) {
  cat(sprintf("z %.2f K %3d: bias limit %.5f; coverage limit (delta .02) %.5f, (delta .05) %.5f\n", z, K,
              0.005 + z * 0.0014 / sqrt(K), 0.005 + z * sqrt(.02 / 5000) / sqrt(K),
              0.005 + z * sqrt(.05 / 5000) / sqrt(K)))
}

cat("\n== 6. Missing-estimate tests outside C: worst-case added familywise error\n")
cat("3,024 tests at .05/6,332 with every true share at .05:", 3024 * .05 / 6332, "\n")

cat("\n== 7. Separation in logistic and Poisson fits with the indicator\n")
# P(the kept participants all share one outcome), so that the indicator's
# coefficient has no finite maximum-likelihood estimate (Albert & Anderson, 1984).
sep_prob <- function(a1, a0, N) {      # a1 = P(kept & Y = 1), a0 = P(kept & Y = 0), N pretested
  c(all0 = (1 - a1)^N - (1 - a0 - a1)^N, all1 = (1 - a0)^N - (1 - a0 - a1)^N)
}
risk <- function(v, eff = 0) plogis(-1.0184 + v + eff)
for (share in c(.33, .15)) {
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  for (mech in c("MCAR", "P1")) for (post in c("none", "S1")) {
    l <- if (mech == "MCAR") function(v) rep(share, length(v)) else function(v) lose(a, v)
    w <- if (post == "none") function(v) rep(1, length(v)) else pobs
    a1 <- E(function(v) l(v) * w(v) * risk(v)); a0 <- E(function(v) l(v) * w(v) * (1 - risk(v)))
    c1 <- E(function(v) l(v) * w(v) * exp(-mu(v)))   # count: kept with Y = 0
    k  <- E(function(v) l(v) * w(v))
    sb <- sep_prob(a1, a0, 100); sc <- (1 - (k - c1))^100 - (1 - k)^100
    cat(sprintf("share %.2f %-4s %-4s n 50 (100 pretested), null: binary P(all kept same outcome) %.2e; count P(all kept zero) %.2e; E[kept] %.1f\n",
                share, mech, post, sum(sb), sc, 100 * k))
  }
}
cat("Small binary studies, risk .3, loss at random:\n")
for (s in list(c(40, .05), c(40, .10), c(100, .02), c(100, .05), c(60, .10))) {
  N <- s[1]; q <- s[2]; sb <- sep_prob(q * .3, q * .7, N)
  cat(sprintf("  %3d pretested, %.0f%% missing: P(k >= 1 and all kept share an outcome) %.3f; P(k = 1) %.3f\n",
              N, 100 * q, sum(sb), dbinom(1, N, q)))
}

cat("\n== 8. Exactly one kept participant in the smallest gaussian cell (check)\n")
q <- E(function(v) lose(-2.3707, v) * pobs(v)); cat("P1 + S1, n 50, share .15: q =", q,
  " P(k = 1) =", 100 * q * (1 - q)^99, "\n")

cat("\n== 9. Arm check under P1T\n")
keep <- function(x) 1 - lose(-0.9954, x)
m <- E(function(x) x * keep(x)) / E(keep); v2 <- E(function(x) x^2 * keep(x)) / E(keep)
s1 <- sqrt(v2 - m^2); g <- m / sqrt((s1^2 + 1) / 2)
for (n in c(50, 200)) { npa <- n * 0.67
  ncp <- m / sqrt(s1^2 / npa + 1 / npa); df <- 2 * npa - 2
  cat(sprintf("n %d: %.0f per arm, mean %.3f, g %.3f, approximate power %.2f\n", n, npa, m, g,
              pt(qt(.975, df), df, ncp, lower.tail = FALSE) + pt(-qt(.975, df), df, ncp)))
}
