# finalcheck_rates.R -- independent recomputation for the final check of the premise revision (no random numbers).
# Independent recomputation (no random numbers) of the class probabilities
# and the withheld rate, P1 or MCAR, S1 or none, n = 50, null. Totals over
# the 100 pretested participants are multinomial (arms iid under null).
qs <- function(share, mech, post) {
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  f <- function(g) integrate(function(x) dnorm(x) * g(x), -Inf, Inf, rel.tol = 1e-12)$value
  pp <- if (mech == "MCAR") function(x) share + 0*x else function(x) plogis(a - 1.5 * x)
  po <- if (post == "none") function(x) 1 + 0*x else function(x) plogis(1 + 1.5 * x)
  c(q1 = f(function(x) pp(x) * po(x) * plogis(-1.0184 + x)),
    q0 = f(function(x) pp(x) * po(x) * plogis(1.0184 - x)))
}
cls <- function(share, mech, post, N = 100) {
  q <- qs(share, mech, post)
  g <- expand.grid(k1 = 0:N, k0 = 0:N); g <- g[g$k1 + g$k0 <= N, ]
  g$p <- exp(lgamma(N + 1) - lgamma(g$k1 + 1) - lgamma(g$k0 + 1) - lgamma(N - g$k1 - g$k0 + 1) +
             g$k1 * log(q[1]) + g$k0 * log(q[2]) + (N - g$k1 - g$k0) * log(1 - sum(q)))
  g$k <- g$k1 + g$k0; g$j <- pmin(g$k1, g$k0)
  s <- function(cond) sum(g$p[cond])
  c(kept_per = sum(q), Ek = N * sum(q),
    k1 = s(g$k == 1), k2same = s(g$k == 2 & g$j == 0), k2mixed = s(g$k == 2 & g$j == 1),
    share3 = s(g$k >= 3 & g$j == 0), j1 = s(g$k >= 3 & g$j == 1), j2 = s(g$k >= 3 & g$j == 2),
    j3 = s(g$k >= 3 & g$j >= 3), share_any = s(g$k >= 1 & g$j == 0), small = s(g$k >= 1 & g$k <= 2),
    twofewer = s(g$k >= 1 & g$j <= 2))
}
for (cc in list(c(.15, "P1", "S1"), c(.33, "P1", "S1"), c(.15, "MCAR", "S1"), c(.15, "P1", "none"),
                c(.15, "MCAR", "none"), c(.33, "P1", "none"), c(.33, "MCAR", "S1"), c(.33, "MCAR", "none"))) {
  r <- cls(as.numeric(cc[1]), cc[2], cc[3])
  cat(sprintf("share %s %s %s: ", cc[1], cc[2], cc[3])); print(signif(r, 4))
  if (cc[2] == "P1" && cc[3] == "S1") {
    w <- function(pj1, pj2) r[["k1"]] + r[["k2same"]] + .998 * r[["k2mixed"]] + r[["share3"]] +
      pj1 * r[["j1"]] + pj2 * r[["j2"]]
    if (cc[1] == ".15" || cc[1] == "0.15") {
      cat("withheld est", w(3/75, 1/50), "low", w(binom.test(3, 75)$conf.int[1], binom.test(1, 50)$conf.int[1]),
          "high", w(binom.test(3, 75)$conf.int[2], binom.test(1, 50)$conf.int[2]), "\n")
    } else {
      cat("withheld est", w(28/80, 11/70), "low", w(binom.test(28, 80)$conf.int[1], binom.test(11, 70)$conf.int[1]),
          "high", w(binom.test(28, 80)$conf.int[2], binom.test(11, 70)$conf.int[2]), "\n")
      cat("share of withheld from sharing:", (r[["share_any"]]) / w(28/80, 11/70), "\n")
    }
  }
}
# Failure tier: P(Bin(5000, p) >= 320)
for (p in c(.0587, .0807, .3054, .3211)) cat(p, pbinom(319, 5000, p, lower.tail = FALSE), "\n")
# k = 2 mixed: rank-failure share, both kept in one arm of 33 or one in each.
for (n in c(33, 50)) cat(n, (1 - 2/n)^n, ((1 - 1/n)^n)^2, (1 - 1/n)^n, "\n")
