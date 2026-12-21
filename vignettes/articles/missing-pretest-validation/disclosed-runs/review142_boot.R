# Block B (binary): how often O5's kept participants have two or fewer of one
# outcome, so that more than 10% of bootstrap resamples would contain none of
# them (or none at all) and marginal_solomon() would withhold the interval
# (R/solomon_marginal.R at 70022ef: lines 1531, 1602-1603; a resample with no
# kept participant has an all-zero indicator column, and one whose kept
# participants share an outcome drives their fitted risks below 1e-8).
# Closed forms and numerical integration only. No random numbers.
E <- function(f) integrate(function(v) f(v) * dnorm(v), -12, 12, rel.tol = 1e-10,
                           subdivisions = 2000L)$value
lose <- function(a, d) plogis(a - 1.5 * d)
pobs <- function(x) plogis(1 + 1.5 * x)
# Resampling within a cell of N analyzed participants, k of a kind: P(none drawn) = (1 - k/N)^N.
cat("P(no draw of k in a cell of 33):", sapply(1:4, function(k) round((1 - k / 33)^33, 3)), "\n")
cat("P(no draw of k in a cell of 50):", sapply(1:4, function(k) round((1 - k / 50)^50, 3)), "\n")
risk <- function(v, eff) plogis(-1.0184 + v + eff)
# Per pretested arm (50 pretested): eff = 0.25 (control pretested) and 0.5 + 0.25 + 0.25 (treated) under nonnull.
for (share in c(.33, .15)) {
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  for (mech in c("MCAR", "P1")) for (post in c("none", "S1")) for (eff in c("null", "nonnull")) {
    l <- if (mech == "MCAR") function(v) rep(share, length(v)) else function(v) lose(a, v)
    w <- if (post == "none") function(v) rep(1, length(v)) else pobs
    effs <- if (eff == "null") c(0, 0) else c(0.25, 1.0)
    # m1, m0: kept participants with Y = 1 and Y = 0, summed over the two pretested arms (50 each),
    # independent Poisson-binomial; computed exactly by convolving the two arms' multinomials.
    pmf_arm <- function(e) {
      a1 <- E(function(v) l(v) * w(v) * risk(v, e)); a0 <- E(function(v) l(v) * w(v) * (1 - risk(v, e)))
      M <- matrix(0, 51, 51)                     # M[i + 1, j + 1] = P(m1 = i, m0 = j) in one arm
      for (i in 0:50) for (j in 0:(50 - i)) M[i + 1, j + 1] <- dmultinom(c(i, j, 50 - i - j), prob = c(a1, a0, 1 - a1 - a0))
      M
    }
    A <- pmf_arm(effs[1]); B <- pmf_arm(effs[2])
    # P(min(m1, m0) <= 2) with m = sum over arms
    P <- matrix(0, 101, 101)
    for (i in 0:50) for (j in 0:50) if (A[i + 1, j + 1] > 1e-15) P[(i:(i + 50)) + 1, (j:(j + 50)) + 1] <- P[(i:(i + 50)) + 1, (j:(j + 50)) + 1] + A[i + 1, j + 1] * B
    m1 <- row(P) - 1; m0 <- col(P) - 1
    cat(sprintf("share %.2f %-4s %-4s %-7s n 50: E[kept] %.1f, E[kept with Y = 1] %.1f; P(min(m1, m0) <= 2) = %.3f; P(<= 1) = %.3f\n",
                share, mech, post, eff, sum((m1 + m0) * P), sum(m1 * P), sum(P[pmin(m1, m0) <= 2]), sum(P[pmin(m1, m0) <= 1])))
  }
}
