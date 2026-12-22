# finalcheck_fd_joint.R -- final check of the premise revision: the false-defect bound of agreement check 7 (no random numbers).
# Check of premise_check7_redesign.R's false-defect bound: it sums each arm's
# P(Bin(999, extra_arm) >= 50). Here the two arms' extras are added in one
# binomial (a true upper bound on the union), with extras rounded up to a grid.
phi_int <- function(f) integrate(function(x) dnorm(x) * f(x), -Inf, Inf, rel.tol = 1e-12)$value
probs <- function(share, mech, post) {
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  pp <- if (mech == "MCAR") function(x) share + 0 * x else function(x) plogis(a - 1.5 * x)
  po <- if (post == "none") function(x) 1 + 0 * x else function(x) 1 - plogis(-1 - 1.5 * x)
  py <- function(x) plogis(-1.0184 + x)
  q <- c(q1 = phi_int(function(x) po(x) * pp(x) * py(x)), q0 = phi_int(function(x) po(x) * pp(x) * (1 - py(x))),
         a1 = phi_int(function(x) po(x) * (1 - pp(x)) * py(x)), a0 = phi_int(function(x) po(x) * (1 - pp(x)) * (1 - py(x))))
  c(q, qn = max(1 - sum(q), 0))
}
arm <- function(q, n = 50, cut = 1e-16) {
  s <- expand.grid(k1 = 0:n, k0 = 0:n, a1 = 0:n, a0 = 0:n)
  s <- s[s$k1 + s$k0 + s$a1 + s$a0 <= n, ]
  r <- n - s$k1 - s$k0 - s$a1 - s$a0
  rest <- if (q[["qn"]] > 0) r * log(q[["qn"]]) else ifelse(r == 0, 0, -Inf)
  s$p <- exp(lgamma(n + 1) - lgamma(s$k1 + 1) - lgamma(s$k0 + 1) - lgamma(s$a1 + 1) - lgamma(s$a0 + 1) -
             lgamma(r + 1) + s$k1 * log(q[["q1"]]) + s$k0 * log(q[["q0"]]) + s$a1 * log(q[["a1"]]) +
             s$a0 * log(q[["a0"]]) + rest)
  s <- s[s$p > cut, ]; s$n <- s$k1 + s$k0 + s$a1 + s$a0
  s$extra <- 0; ok <- s$n > 0
  s$extra[ok] <- with(s[ok, ], (1 - (a1 + k0) / n)^n - (1 - (a1 + k0 + k1) / n)^n)
  s
}
grid <- c(0, 10^seq(-8, 0, length.out = 801))
up <- function(e) grid[findInterval(e, grid, left.open = TRUE) + 1L]
cells <- expand.grid(post = c("none", "S1"), mech = c("MCAR", "P1"), share = c(0.15, 0.33), stringsAsFactors = FALSE)
for (i in seq_len(nrow(cells))) {
  cc <- cells[i, ]; st <- arm(probs(cc$share, cc$mech, cc$post))
  st$eu <- up(pmin(st$extra, 1))
  ag <- aggregate(p ~ k1 + k0 + eu, data = st, FUN = sum)
  # keep only (k1, k0) <= 40 for pairing feasibility of the selected sets
  res <- c(share = 0, small = 0, fd_share = 0, fd_small = 0, fd_share_sep = 0, fd_small_sep = 0)
  ksum <- ag$k1 + ag$k0
  A <- ag[ksum <= 2 | ag$k1 == 0 | ag$k0 == 0, ]   # arms that can be part of a selected data set
  tail_p <- function(e) pbinom(49, 999, pmin(e, 1), lower.tail = FALSE)
  for (a in seq_len(nrow(A))) {
    B <- A
    K1 <- A$k1[a] + B$k1; K0 <- A$k0[a] + B$k0; K <- K1 + K0
    P <- A$p[a] * B$p
    sh <- K >= 1 & (K1 == 0 | K0 == 0); sm <- K >= 1 & K <= 2
    joint <- tail_p(A$eu[a] + B$eu); sep <- tail_p(A$eu[a]) + tail_p(B$eu)
    res <- res + c(sum(P[sh]), sum(P[sm]), sum((P * joint)[sh]), sum((P * joint)[sm]),
                   sum((P * sep)[sh]), sum((P * sep)[sm]))
  }
  cat(sprintf("%.2f %-4s %-4s  P(share) %.4g  P(small) %.4g | fd|share joint %.3g (sum-of-arms %.3g) | fd|small joint %.3g (sum-of-arms %.3g)\n",
              cc$share, cc$mech, cc$post, res[1], res[2], res[3] / res[1], res[5] / res[1], res[4] / max(res[2], 1e-300), res[6] / max(res[2], 1e-300)))
}
