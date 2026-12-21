# Arithmetic added to the #142 protocol on revision (November 9, 2026).
# No simulation and no random numbers. Run with R 4.6.1:
#   Rscript protocol142_arith2.R > protocol142_arith2_output.txt
# Parts:
#   1. How often exactly one pretested participant has a posttest and no
#      pretest ("exactly one kept"), by mechanism, share, n and posttest loss.
#   2. The two tiers of R2: the documented-limitation test (coverage below .95)
#      and the material test (coverage below .925), at R = 5,000, 4,000, 3,000.
#   3. A method whose coverage is .945 in every cell, like REF's: the chance of
#      any R2 failure under the adopted outline's rule and under the revision.
#   4. The test-based missing-estimate tiers (share <= .01 and <= .05).
#   5. The limit of O5's center (mean of the observed pretests) under P1.
#   6. Exactly one missing pretest in small studies (binomial).
E <- function(f) integrate(function(v) f(v) * dnorm(v), -12, 12, rel.tol = 1e-10,
                           subdivisions = 2000L)$value
a_of <- c("0.15" = -2.3707, "0.33" = -0.9954)
p_obs <- function(x) plogis(1 + 1.5 * x)            # posttest observed under S1
lose <- function(a, d) plogis(a - 1.5 * d)            # pretest lost, drive d

cat("== 1. Exactly one kept participant\n")
cat("q = P(a pretested participant has a posttest and no pretest).\n")
cat("P1 = P(exactly one among the 2n pretested) = 2n q (1 - q)^(2n - 1).\n")
kept_q <- function(mech, share, post) {
  a <- a_of[[as.character(share)]]
  w <- if (post == "none") function(x) rep(1, length(x)) else p_obs
  switch(mech,
    MCAR = share * E(w),
    P1   = E(function(x) lose(a, x) * w(x)),
    # W = .5 x + sqrt(.75) e: E[lose(a, W) | x]
    MAR  = E(function(x) w(x) * vapply(x, function(xx)
             E(function(u) lose(a, 0.5 * xx + sqrt(0.75) * u)), 0)),
    # x = sqrt(.5) A + sqrt(.5) e, drive A: E over A of lose(a, A) E[w(x) | A]
    L    = E(function(A) lose(a, A) * vapply(A, function(aa)
             E(function(u) w(sqrt(0.5) * aa + sqrt(0.5) * u)), 0)),
    # drive = the posttest residual, independent of x
    PY   = E(function(v) lose(a, v)) * E(w))
}
R <- 5000
for (share in c(0.15, 0.33)) for (n in c(50, 200)) {
  for (post in c("none", "S1")) for (mech in c("MCAR", "MAR", "P1", "L", "PY")) {
    q <- kept_q(mech, share, post); N <- 2 * n
    p1 <- N * q * (1 - q)^(N - 1)
    cat(sprintf("share %.2f  n %3d  %-4s  %-4s  q = %.4f  P1 = %.2e  per 5,000 = %8.3f  P(> 50 of 5,000) = %.3f\n",
                share, n, post, mech, q, p1, R * p1, pbinom(50, R, p1, lower.tail = FALSE)))
  }
}
# Block R: n = 50 or 200, rates .10/.20 (share .15) or .22/.44 (share .33), no posttest lost.
for (n in c(50, 200)) for (rates in list(c(.10, .20), c(.22, .44))) {
  p1 <- dbinom(1, n, rates[1]) * dbinom(0, n, rates[2]) + dbinom(0, n, rates[1]) * dbinom(1, n, rates[2])
  cat(sprintf("block R  n %3d  rates %.2f/%.2f  P1 = %.2e\n", n, rates[1], rates[2], p1))
}
# Block T: k = 3, share .33, n = 50: 150 pretested, worst case MCAR + S1.
q <- kept_q("MCAR", 0.33, "S1"); cat(sprintf("block T  n 50  MCAR S1  P1 = %.2e\n", 150 * q * (1 - q)^149))
q <- kept_q("P1", 0.33, "S1");   cat(sprintf("block T  n 50  P1 S1    P1 = %.2e\n", 150 * q * (1 - q)^149))

cat("\n== 2. R2 tiers (one-sided exact binomial tests at .05/C)\n")
thr <- function(R, p0, C) {           # largest count k with P(X <= k | p0) <= .05/C
  a <- 0.05 / C; k <- qbinom(a, R, p0)
  while (pbinom(k, R, p0) > a) k <- k - 1
  k
}
for (C in c(6332, 5516)) for (Rr in c(5000, 4000, 3000)) {
  kd <- thr(Rr, 0.95, C); km <- thr(Rr, 0.925, C)
  cat(sprintf("C %d  R %d | documented when covered <= %d (coverage %.4f); size %.1e; P at .945 %.4f, .94 %.3f, .935 %.3f, .93 %.3f\n",
              C, Rr, kd, kd / Rr, pbinom(kd, Rr, .95), pbinom(kd, Rr, .945), pbinom(kd, Rr, .94),
              pbinom(kd, Rr, .935), pbinom(kd, Rr, .93)))
  cat(sprintf("               | material test when covered <= %d (coverage %.4f); size %.1e; P at .925 %.1e, .92 %.3f, .915 %.3f, .91 %.3f, .90 %.3f\n",
              km, km / Rr, pbinom(km, Rr, .925), pbinom(km, Rr, .925), pbinom(km, Rr, .92),
              pbinom(km, Rr, .915), pbinom(km, Rr, .91), pbinom(km, Rr, .90)))
}
# The paired part of the material test: z = (REF - method - .025) / MCSE(d) > z*.
zs <- qnorm(1 - 0.05 / 6332)
cat(sprintf("z* = %.3f. Paired part: with a discordance of 5%% between the two intervals,\n", zs))
for (gap in c(0.03, 0.035, 0.04, 0.05)) {
  disc <- 0.05; sdd <- sqrt(disc - gap^2); m <- sdd / sqrt(5000)
  cat(sprintf("  true gap %.3f: MCSE(d) %.4f, P(paired part fails) %.3f\n", gap, m,
              pnorm((gap - 0.025) / m - zs)))
}

cat("\n== 3. Coverage .945 in every cell, as REF's\n")
for (Rr in c(5000, 3000)) {
  # Adopted outline: Holm over the R2 tests; the first critical value, about 4.07 for 2,160 tests,
  # sets the chance of the first rejection. One rejection fails the method.
  kH <- thr(Rr, 0.95, 2160); pH <- pbinom(kH, Rr, .945)
  kd <- thr(Rr, 0.95, 6332); pd <- pbinom(kd, Rr, .945)
  km <- thr(Rr, 0.925, 6332); pm <- pbinom(km, Rr, .945)
  cat(sprintf("R %d: outline (Holm, first step .05/2160): per test %.4f; P(any of 2,160) %.3f (REF also failing a cell is rare)\n",
              Rr, pH, 1 - (1 - pH)^2160))
  cat(sprintf("        protocol as first written (.05/6332 against .95): per test %.4f; P(any of 2,640) %.3f\n",
              pd, 1 - (1 - pd)^2640))
  cat(sprintf("        revision: documented limitations expected %.1f of 2,640; P(any material) <= %.1e\n",
              2640 * pd, 2640 * pm))
}

cat("\n== 4. Missing-estimate tiers (failures counted per scenario and contrast)\n")
thr_up <- function(R, p0, C) {        # smallest count k with P(X >= k | p0) < .05/C
  a <- 0.05 / C; k <- qbinom(1 - a, R, p0)
  while (pbinom(k - 1, R, p0, lower.tail = FALSE) >= a) k <- k + 1
  while (k > 0 && pbinom(k - 2, R, p0, lower.tail = FALSE) < a) k <- k - 1
  k
}
for (C in c(6332, 5516)) for (Rr in c(5000, 4000, 3000)) {
  k1 <- thr_up(Rr, 0.01, C); k5 <- thr_up(Rr, 0.05, C)
  cat(sprintf("C %d  R %d: documented at >= %d failures (%.4f), material at >= %d (%.4f); P(material | .05) %.1e; P(material | .065) %.2f, .07 %.2f\n",
              C, Rr, k1, k1 / Rr, k5, k5 / Rr, pbinom(k5 - 1, Rr, .05, lower.tail = FALSE),
              pbinom(k5 - 1, Rr, .065, lower.tail = FALSE), pbinom(k5 - 1, Rr, .07, lower.tail = FALSE)))
}
k1 <- thr_up(5000, 0.01, 6332)
cat(sprintf("If the exactly-one replications of P1 + S1 (n 50, share .15) were counted as failures: P(documented) %.3f, P(material) %.1e\n",
            pbinom(k1 - 1, 5000, 60 / 5000, lower.tail = FALSE),
            pbinom(thr_up(5000, 0.05, 6332) - 1, 5000, 60 / 5000, lower.tail = FALSE)))

cat("\n== 5. O5's center under P1 (mean of the observed pretests), no posttest lost\n")
for (share in c(0.15, 0.33)) {
  a <- a_of[[as.character(share)]]
  keep <- function(x) 1 - lose(a, x)
  cat(sprintf("share %.2f: E[X | pretest observed] = %.4f (REF's center: 0)\n", share,
              E(function(x) x * keep(x)) / E(keep)))
}

cat("\n== 6. Exactly one missing pretest in small studies\n")
for (s in list(c(40, 0.05), c(100, 0.02), c(40, 0.10), c(60, 0.05))) {
  cat(sprintf("%3d pretested, %.0f%% missing: P(exactly one) = %.3f\n", s[1], 100 * s[2],
              dbinom(1, s[1], s[2])))
}
