# Expected coverage of the b-fixed interval for I (I-fixed), by the asymptotic
# formulas of popvalues143.R, for one treatment (part A) and two treatments
# (part B, b pooled over the three pretested arms), and the chance that rule C
# flags it at each tier. Adapted from the independent checker's d6_partB.R
# (November 9, 2026). Exact normal and binomial calculations; no random numbers.
r <- 0.670739; s <- 0.355935; v <- 0.761973      # from popvalues143.out
vif <- function(vw, rr) vw / rr - 2 * vw + 1       # variance factor of a shift
Vsel <- vif(v, r); Vm <- vif(1, r)
# Selective arm: shift s, completers' variance v. Random-loss arm: shift 0, variance 1.
cover <- function(rho, Vk, VC, dk, sum_rv) {
  a <- rho^2 * (Vk + VC); b <- dk^2 * (1 - rho^2) / sum_rv
  k <- sqrt(a / (a + b)); c(ratio = k, coverage = 2 * pnorm(1.959964 * k) - 1)
}
C <- 896; alpha <- 0.05 / C
thr <- function(R, p0) { k <- 0:R; min(k[pbinom(k - 1, R, p0, lower.tail = FALSE) < alpha]) }
p_tier <- function(miss, R, p0) pbinom(thr(R, p0) - 1, R, miss, lower.tail = FALSE)
cases <- function(rho) list(
  "A: M2 or M5"   = cover(rho, Vm, Vsel, s, r * (1 + v)),
  "A: M3"         = cover(rho, Vsel, Vsel, 2 * s, r * (v + v)),
  "A: M4"         = cover(rho, vif(1, 0.55), Vsel, s, 0.55 * 1 + r * v),
  "B: T2a, each"  = cover(rho, Vm, Vsel, s, r * (1 + 1 + v)),
  "B: T2b, T2-C"  = cover(rho, Vm, Vsel, s, r * (1 + v + v)))
for (rho in c(0.5, 0.8)) for (nm in names(cases(rho))) {
  x <- cases(rho)[[nm]]; miss <- 1 - x[["coverage"]]
  cat(sprintf("rho %.1f %-14s SE ratio %.3f coverage %.3f | P(departs) R=5000 %.3f, 2000 %.3f | P(material) R=5000 %.3f, 2000 %.3f\n",
              rho, nm, x[["ratio"]], x[["coverage"]], p_tier(miss, 5000, 0.05), p_tier(miss, 2000, 0.05),
              p_tier(miss, 5000, 0.075), p_tier(miss, 2000, 0.075)))
}
