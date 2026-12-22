# protocol142_arith4.R -- agreement check 7, second part (November 15, 2026).
# Closed-form binomial arithmetic and numerical integration only. No random numbers.
#
# The check: on block B data sets in which two or fewer of O5's kept participants have one
# of the outcomes, O5's failed bootstrap resamples (of 999) exceed REF's by fewer than 50.
#
# With the refit rule, O5 and REF analyze the same participants in the same strata
# (treatment x pretest condition), so both fail a resample only when a resampled cell has
# one outcome. Without the rule, a resample that leaves out the one or two kept participants
# with the minority outcome has a separated indicator and fails.

B <- 999   # resamples, the default R of marginal_solomon()
L <- 50    # the check's limit on O5's failed resamples minus REF's
a0 <- -1.0184   # binary intercept: risk .3 in the control unpretested group

pS1 <- integrate(function(x) dnorm(x) * (1 - plogis(-1 - 1.5 * x)), -Inf, Inf, rel.tol = 1e-12)$value
rS1 <- integrate(function(x) dnorm(x) * plogis(a0 + x) * (1 - plogis(-1 - 1.5 * x)),
                 -Inf, Inf, rel.tol = 1e-12)$value / pS1
r0 <- integrate(function(x) dnorm(x) * plogis(a0 + x), -Inf, Inf, rel.tol = 1e-12)$value
cat(sprintf("Share with a posttest under S1 %.4f; null risk among them %.4f; with no posttest loss %.4f\n",
            pS1, rS1, r0))

# 1. How often a resampled cell has one outcome (the failures that the rule leaves).
cell_any <- function(nc, p) {   # P(at least one of B resamples of the cell has one outcome)
  e <- 0:nc; q <- ((nc - e) / nc)^nc + (e / nc)^nc
  sum(dbinom(e, nc, p) * (1 - (1 - q)^B))
}
c0 <- cell_any(50, r0)
cS1 <- sum(sapply(1:50, function(m) dbinom(m, 50, pS1) * cell_any(m, rS1)))
cat(sprintf("Data sets with at least one such resample (4 cells, null, n = 50): none %.3f; S1 %.3f\n",
            1 - (1 - c0)^4, 1 - (1 - cS1)^4))
cat(sprintf("  so a check of 'no failed resample' over 20 such data sets would fail by chance with probability %.2f (none) and %.2f (S1)\n",
            1 - (1 - c0)^80, 1 - (1 - cS1)^80))

# 2. False defects with the rule: P(X - Y >= L) for X, Y independent Binomial(B, p).
pdiff <- function(p) {
  f <- dbinom(0:B, B, p); Fy <- cumsum(f); s <- 0
  for (x in L:B) s <- s + f[x + 1] * Fy[x - L + 1]
  s
}
cat(sprintf("P(O5 - REF >= 50 | p): p = .02 %.1e; .05 %.1e; .13 %.1e; .36 %.1e; .5 %.1e\n",
            pdiff(.02), pdiff(.05), pdiff(.13), pdiff(.36), pdiff(.5)))
# Per data set: each of 4 cells at the lowest (null control) risk, p = that cell's q plus .02
# for the other three cells (an allowance well above their usual sum).
false_defect <- function(nc_probs, risk) {
  s <- 0
  for (m in seq_along(nc_probs)) if (nc_probs[m] > 1e-12) {
    e <- 0:m; q <- ((m - e) / m)^m + (e / m)^m; w <- nc_probs[m] * dbinom(e, m, risk)
    keep <- w > 1e-14
    s <- s + sum(w[keep] * sapply(pmin(q[keep] + .02, 1), pdiff))
  }
  4 * s
}
f0 <- false_defect(c(rep(0, 49), 1), r0)
f1 <- false_defect(dbinom(1:50, 50, pS1), rS1)
cat(sprintf("P(false defect) per data set: none %.1e; S1 %.1e; over 300 data sets, all S1: %.1e\n",
            f0, f1, 1 - (1 - f1)^300))

# 3. Without the rule: share of resamples that leave out the minority kept participants.
for (m in c(20, 33, 50))
  cat(sprintf("Cell of %d: one minority participant %.3f; two in one cell %.3f; one in each of two cells %.3f\n",
              m, (1 - 1 / m)^m, (1 - 2 / m)^m, ((1 - 1 / m)^m)^2))
miss <- function(p5, pr) {   # P(X5 - XR < L)
  f5 <- dbinom(0:B, B, p5); Fr <- cumsum(dbinom(0:B, B, pr)); s <- 0
  for (x in 0:B) { t <- x - L; s <- s + f5[x + 1] * (if (t < 0) 1 else 1 - Fr[t + 1]) }
  s
}
cat(sprintf("P(the check passes without the rule), O5 share .12, REF share .02: %.1e\n", miss(.12, .02)))
