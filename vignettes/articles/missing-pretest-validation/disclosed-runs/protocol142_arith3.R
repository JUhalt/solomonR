# Arithmetic for the #142 texts after the maintainer's answers of November 15, 2026
# (Q1 A: Holm inside one family per method, O5s judged with O5w; Q2 A: share .15
# at n = 50 added to blocks B and C). No simulation and no random numbers.
# Run with R 4.6.1:  Rscript protocol142_arith3.R > protocol142_arith3_output.txt
# Parts:
#   1. Family sizes and critical values.
#   2. R2's two tiers for each family, at R = 5,000, 4,000 and 3,000.
#   3. The paired part of R2's material test; one cell at .91 with REF at .95.
#   4. A method whose coverage is .945 in every cell, like REF's.
#   5. What R1 detects; R4's limits.
#   6. Missing-estimate tiers for each family; their effect on the family-wise error.
#   7. The outline's test at .948 (the package's complete-data check).
#   8. Compute with the 16 added cells.

cat("== 1. Family sizes and critical values\n")
R1_O5 <- 360 * 6 + 48 * 10 + 48 * 12          # blocks G, T, and B + C (48 cells, 12 contrasts)
R4_O5 <- 6 * 18 * 2 + 10 * 2 + 2 * 12 * 2      # G: 18 sets x 6 contrasts x 2; T: 10 x 2; B, C: 2 families x 12 x 2
C_O5 <- 2 * R1_O5 + R4_O5
R1_G_T <- 360 * 6 + 48 * 10
C_O3 <- 2 * R1_G_T + (6 * 18 * 2 + 10 * 2)
C_W <- 2 * C_O3                                # O5w and O5s in one family
Cs <- c(O5 = C_O5, O3 = C_O3, `O5w+O5s` = C_W)
for (k in names(Cs)) cat(sprintf("%-8s C = %5d  level %.2e  z* = %.3f\n", k, Cs[[k]], .05 / Cs[[k]], qnorm(1 - .05 / Cs[[k]])))
cat(sprintf("O5: R1 %d, R2 %d, R4 %d\n", R1_O5, R1_O5, R4_O5))
cat(sprintf("Outline (a Holm family per rule): first critical value for R1 with %d tests %.3f; with 3,024 %.3f; with 2,160 %.3f\n",
            R1_O5, qnorm(1 - .05 / R1_O5), qnorm(1 - .05 / 3024), qnorm(1 - .05 / 2160)))
cat(sprintf("R3 (C3 = 460): z = %.3f\n", qnorm(1 - .05 / 460)))

thr_lo <- function(R, p0, C) {       # largest count k with P(X <= k | p0) <= .05/C
  a <- 0.05 / C; k <- qbinom(a, R, p0)
  while (pbinom(k, R, p0) > a) k <- k - 1
  while (pbinom(k + 1, R, p0) <= a) k <- k + 1
  k
}
cat("\n== 2. R2 tiers (one-sided exact binomial tests at .05/C)\n")
for (k in names(Cs)) for (Rr in c(5000, 4000, 3000)) {
  C <- Cs[[k]]; kd <- thr_lo(Rr, 0.95, C); km <- thr_lo(Rr, 0.925, C)
  cat(sprintf("%-8s R %d | documented when coverage <= %.4f; size %.1e; P at .945 %.3f, .94 %.3f, .935 %.3f, .93 %.3f\n",
              k, Rr, kd / Rr, pbinom(kd, Rr, .95), pbinom(kd, Rr, .945), pbinom(kd, Rr, .94), pbinom(kd, Rr, .935), pbinom(kd, Rr, .93)))
  cat(sprintf("%-8s        | material test when coverage <= %.4f; size %.1e; P at .92 %.3f, .915 %.3f, .91 %.3f, .90 %.3f\n",
              "", km / Rr, pbinom(km, Rr, .925), pbinom(km, Rr, .92), pbinom(km, Rr, .915), pbinom(km, Rr, .91), pbinom(km, Rr, .90)))
}

cat("\n== 3. The paired part of the material test, z = (REF - method - .025)/MCSE(d) > z*\n")
for (k in names(Cs)) {
  zs <- qnorm(1 - .05 / Cs[[k]])
  out <- sapply(c(.03, .035, .04, .05), function(gap) {
    m <- sqrt(.05 - gap^2) / sqrt(5000); pnorm((gap - .025) / m - zs) })
  cat(sprintf("%-8s discordance .05, R 5000: P(paired part met) at gaps .03 %.3f, .035 %.3f, .04 %.3f, .05 %.3f\n", k, out[1], out[2], out[3], out[4]))
}
km <- thr_lo(5000, .925, C_O5)
cat(sprintf("One cell at .91, REF at .95, R 5000, O5: the binomial part alone is met with P %.3f (an upper bound for the cell)\n",
            pbinom(km, 5000, .91)))

cat("\n== 4. Coverage .945 in every cell, as REF's (2,640 R2 tests of blocks G and T)\n")
for (Rr in c(5000, 3000)) {
  kd <- thr_lo(Rr, .95, C_O5); km <- thr_lo(Rr, .925, C_O5)
  pd <- pbinom(kd, Rr, .945); pm <- pbinom(km, Rr, .945)
  kA <- thr_lo(Rr, .95, 2160); pA <- pbinom(kA, Rr, .945)
  cat(sprintf("R %d: documented limitations expected %.1f of 2,640; P(any material) <= %.1e; outline (first step .05/2160 against .95): P(any of 2,160) %.3f\n",
              Rr, 2640 * pd, 2640 * pm, 1 - (1 - pA)^2160))
}

cat("\n== 5. R1 and R4 at z* for O5\n")
z <- qnorm(1 - .05 / C_O5); R <- 5000
for (sdd in c(.05, .10, .15)) {
  m <- sdd / sqrt(R); th <- .02 + z * m
  pf <- function(b) pnorm((b - th) / m) + pnorm((-b - th) / m)
  cat(sprintf("SD(d) %.2f: MCSE %.4f, fails above %.4f; P(fail | .025) %.3f, .03 %.3f, .04 %.3f\n", sdd, m, th, pf(.025), pf(.03), pf(.04)))
}
for (zz in c(2.58, z)) for (K in c(360, 72)) {
  cat(sprintf("z %.3f K %3d: bias limit %.5f; coverage limit (discordance .02) %.5f, (.05) %.5f\n", zz, K,
              .005 + zz * .0014 / sqrt(K), .005 + zz * sqrt(.02 / R) / sqrt(K), .005 + zz * sqrt(.05 / R) / sqrt(K)))
}
a3 <- .05 / 460; k3 <- 0; while (pbinom(k3 - 1, R, .05, lower.tail = FALSE) >= a3) k3 <- k3 + 1
cat(sprintf("R3 unchanged: fails at >= %d of 5,000; P(fail | .06) %.3f, .065 %.3f\n", k3,
            pbinom(k3 - 1, R, .06, lower.tail = FALSE), pbinom(k3 - 1, R, .065, lower.tail = FALSE)))

cat("\n== 6. Missing-estimate tiers (per method, scenario and judged contrast)\n")
thr_up <- function(R, p0, C) { a <- .05 / C; k <- 0; while (pbinom(k - 1, R, p0, lower.tail = FALSE) >= a) k <- k + 1; k }
for (k in names(Cs)) {
  s <- sapply(c(5000, 4000, 3000), function(Rr) sprintf("%d/%d", thr_up(Rr, .01, Cs[[k]]), thr_up(Rr, .05, Cs[[k]])))
  k5 <- thr_up(5000, .05, Cs[[k]])
  cat(sprintf("%-8s documented/failure at R 5000, 4000, 3000: %s; P(failure | .065) %.2f, .07 %.2f\n", k, paste(s, collapse = ", "),
              pbinom(k5 - 1, 5000, .065, lower.tail = FALSE), pbinom(k5 - 1, 5000, .07, lower.tail = FALSE)))
}
nt <- c(O5 = R1_O5, O3 = R1_G_T, `O5w+O5s` = 2 * R1_G_T)
for (k in names(Cs)) cat(sprintf("%-8s %d missing-estimate tests at .05/%d, every true share .05: adds at most %.4f\n",
                                 k, nt[[k]], Cs[[k]], nt[[k]] * .05 / Cs[[k]]))

cat("\n== 7. The outline's R2 test (against .95, first Holm step) at a true coverage of .948\n")
for (n in c(2160, 3024, R1_O5)) {
  kA <- thr_lo(5000, .95, n); p <- pbinom(kA, 5000, .948)
  cat(sprintf("%d tests: per test %.5f; P(any fails) %.2f\n", n, p, 1 - (1 - p)^n))
}

cat("\n== 8. Compute (timing142_output.csv, seconds per replication as the protocol's table)\n")
add_B <- 8 * 5000 * 3.5 / 3600; add_C <- 8 * 5000 * 0.25 / 3600
cat(sprintf("8 added cells of block B at n = 50 (3.5 s): %.1f worker-hours; of block C (0.25 s): %.1f; together %.1f\n", add_B, add_C, add_B + add_C))
tot <- 210 + add_B + add_C
cat(sprintf("All: about %.0f; with 20%% and the 1.3 allowance: %.0f at R = 5,000 and %.0f at R = 3,000; over 64 workers %.1f hours\n",
            tot, tot * 1.2 * 1.3, tot * 1.2 * 1.3 * 0.6, tot * 1.2 * 1.3 / 64))
cat(sprintf("Block B: about %.0f worker-hours, share %.2f; block C about %.0f\n", 109 + add_B, (109 + add_B) / tot, 6 + add_C))

cat("\n== 9. Separation at n = 200 per group (400 pretested), no effects (review142_arith.R gives n = 50)\n")
E <- function(f) integrate(function(v) f(v) * dnorm(v), -12, 12, rel.tol = 1e-10, subdivisions = 2000L)$value
lose <- function(a, d) plogis(a - 1.5 * d); pobs <- function(x) plogis(1 + 1.5 * x)
risk <- function(v) plogis(-1.0184 + v)
for (mech in c("MCAR", "P1")) for (post in c("none", "S1")) {
  a <- -0.9954; share <- .33; N <- 400
  l <- if (mech == "MCAR") function(v) rep(share, length(v)) else function(v) lose(a, v)
  w <- if (post == "none") function(v) rep(1, length(v)) else pobs
  a1 <- E(function(v) l(v) * w(v) * risk(v)); a0 <- E(function(v) l(v) * w(v) * (1 - risk(v)))
  all_same <- (1 - a1)^N + (1 - a0)^N - 2 * (1 - a0 - a1)^N
  le2 <- pbinom(2, N, a1) + pbinom(2, N, a0)
  cat(sprintf("share .33 %-4s %-4s n 200: P(kept share an outcome) %.1e; P(two or fewer of one outcome) <= %.1e\n", mech, post, all_same, le2))
}
