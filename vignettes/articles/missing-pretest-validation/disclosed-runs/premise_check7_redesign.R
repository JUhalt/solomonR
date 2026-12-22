# premise_check7_redesign.R -- agreement check 7 of the #142 protocol, as
# redesigned after the package probes of November 15, 2026.
# Exact enumeration and numerical integration. No random numbers.
#
# The redesigned check has three parts, each on the first 20 qualifying
# replications of task 1 (500 replications) of every block B scenario:
#   1. the estimates, on data sets with at least one kept participant, all of
#      whom share an outcome ("sharing");
#   2. the separation half of the refit rule, on the same data sets:
#      O5's failed resamples minus REF's below 50;
#   3. the drop half, on data sets with one or two kept participants: the same
#      limit.
# This script gives, for the eight null cells of block B at n = 50:
#   - how often each part has a replication to act on;
#   - how often a missing half passes;
#   - a bound on one source of false defects that protocol142_arith4.R does
#     not include: with the rule, a resample whose kept participants share
#     outcome 1 refits the others without them, and a pretested cell whose
#     others then hold no event has one outcome there, which REF's resample
#     of the same cell does not (derivation; the refit then fails).
#
# Usage: Rscript premise_check7_redesign.R

phi_int <- function(f) stats::integrate(function(x) stats::dnorm(x) * f(x), -Inf, Inf,
                                         rel.tol = 1e-12)$value
probs <- function(share, mech, post) {
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  pp <- if (mech == "MCAR") function(x) share + 0 * x else function(x) plogis(a - 1.5 * x)
  po <- if (post == "none") function(x) 1 + 0 * x else function(x) 1 - plogis(-1 - 1.5 * x)
  py <- function(x) plogis(-1.0184 + x)
  q1 <- phi_int(function(x) po(x) * pp(x) * py(x))
  q0 <- phi_int(function(x) po(x) * pp(x) * (1 - py(x)))
  a1 <- phi_int(function(x) po(x) * (1 - pp(x)) * py(x))
  a0 <- phi_int(function(x) po(x) * (1 - pp(x)) * (1 - py(x)))
  c(q1 = q1, q0 = q0, a1 = a1, a0 = a0, qn = max(1 - q1 - q0 - a1 - a0, 0))
}

# One pretested arm of 50: states (k1, k0, a1, a0), multinomial.
arm_states <- function(q, n = 50, cut = 1e-16) {
  s <- expand.grid(k1 = 0:n, k0 = 0:n, a1 = 0:n, a0 = 0:n)
  s <- s[s$k1 + s$k0 + s$a1 + s$a0 <= n, ]
  r <- n - s$k1 - s$k0 - s$a1 - s$a0
  rest <- if (q[["qn"]] > 0) r * log(q[["qn"]]) else ifelse(r == 0, 0, -Inf)
  lp <- lgamma(n + 1) - lgamma(s$k1 + 1) - lgamma(s$k0 + 1) - lgamma(s$a1 + 1) -
    lgamma(s$a0 + 1) - lgamma(r + 1) + s$k1 * log(q[["q1"]]) + s$k0 * log(q[["q0"]]) +
    s$a1 * log(q[["a1"]]) + s$a0 * log(q[["a0"]]) + rest
  s$p <- exp(lp)
  s <- s[s$p > cut, ]
  s$n <- s$k1 + s$k0 + s$a1 + s$a0
  s
}

B <- 999; L <- 50; task <- 500
cells <- expand.grid(post = c("none", "S1"), mech = c("MCAR", "P1"), share = c(0.15, 0.33),
                     stringsAsFactors = FALSE)
out <- NULL
for (i in seq_len(nrow(cells))) {
  cc <- cells[i, ]
  q <- probs(cc$share, cc$mech, cc$post)
  st <- arm_states(q)
  st$k <- st$k1 + st$k0
  # Extra share of O5's resamples that fail, with the rule, in an arm: no
  # event of the participants with a pretest drawn, no kept participant
  # with outcome 0 drawn, and at least one with outcome 1 drawn (resampling
  # n from the cell of n). The other arm's kept participants with outcome 0
  # must not be drawn either; that factor is left out, so this is an upper
  # bound.
  ok <- st$n > 0
  st$extra <- 0
  st$extra[ok] <- with(st[ok, ], (1 - (a1 + k0) / n)^n - (1 - (a1 + k0 + k1) / n)^n)
  st$pfd <- vapply(st$extra, function(e) stats::pbinom(L - 1, B, e, lower.tail = FALSE), 0)
  # Pair the two arms through their (k1, k0) margins. The bound on the
  # false-defect probability is the sum over the two arms, so it needs only
  # each arm's mass and pfd-weighted mass by (k1, k0).
  km <- max(st$k1, st$k0) + 1
  fk1 <- factor(st$k1, levels = 0:(km - 1)); fk0 <- factor(st$k0, levels = 0:(km - 1))
  M <- tapply(st$p, list(fk1, fk0), sum); M[is.na(M)] <- 0
  F <- tapply(st$p * st$pfd, list(fk1, fk0), sum); F[is.na(F)] <- 0
  g <- expand.grid(k1a = 0:(km - 1), k0a = 0:(km - 1), k1b = 0:(km - 1), k0b = 0:(km - 1))
  ma <- M[cbind(g$k1a + 1, g$k0a + 1)]; mb <- M[cbind(g$k1b + 1, g$k0b + 1)]
  fa <- F[cbind(g$k1a + 1, g$k0a + 1)]; fb <- F[cbind(g$k1b + 1, g$k0b + 1)]
  K <- g$k1a + g$k0a + g$k1b + g$k0b; K1 <- g$k1a + g$k1b; K0 <- g$k0a + g$k0b
  share_ds <- K >= 1 & (K1 == 0 | K0 == 0)
  small <- K >= 1 & K <= 2
  P <- ma * mb; FDw <- fa * mb + ma * fb
  mass <- sum(P)
  p_share <- sum(P[share_ds]); p_small <- sum(P[small])
  fd_all <- sum(FDw); fd_share <- sum(FDw[share_ds]); fd_small <- sum(FDw[small])
  out <- rbind(out, data.frame(
    share = cc$share, mech = cc$mech, post = cc$post, mass = mass,
    p_share = p_share, p_small = p_small,
    exp_share_task = task * p_share, exp_small_task = task * p_small,
    p_any_share_task = 1 - (1 - p_share)^task, p_any_small_task = 1 - (1 - p_small)^task,
    fd_given_share = if (p_share > 0) fd_share / p_share else NA,
    fd_given_small = if (p_small > 0) fd_small / p_small else NA,
    fd_any_dataset = fd_all
  ))
}
op <- options(width = 200, digits = 4)
print(out, row.names = FALSE)
cat("\nA missing drop half passes only if no block B scenario's task 1 has a data set with one or two kept\n",
    "participants (each such data set shows it: about 37% or 13% of resamples draw no kept participant).\n",
    "Null cells only (non-null cells have the same distribution of k, which effects do not change):\n", sep = "")
cat(sprintf("  P(no such data set in any null cell) = %.1e; with the non-null cells as well = %.1e\n",
            prod(1 - out$p_any_small_task), prod(1 - out$p_any_small_task)^2))
cat(sprintf("A missing separation half passes only if no null cell's task 1 has a sharing data set: %.1e\n",
            prod(1 - out$p_any_share_task)))
# False defects from the extra source, over the replications the check uses:
# up to 20 per part per scenario (null cells; the non-null cells were not computed).
n2 <- pmin(20, out$exp_share_task); n3 <- pmin(20, out$exp_small_task)
fd_total <- sum(n2 * out$fd_given_share, na.rm = TRUE) + sum(n3 * out$fd_given_small, na.rm = TRUE)
cat(sprintf("Extra-source false defects over the null cells' parts 2 and 3 (expected count, an upper bound): %.2e\n",
            fd_total))
cat(sprintf("protocol142_arith4.R's source (about 1.1e-6 per S1 data set, 3.4e-8 with no posttest loss) over the same replications: %.2e\n",
            sum((n2 + n3) * ifelse(out$post == "S1", 1.1e-6, 3.4e-8))))
options(op)
