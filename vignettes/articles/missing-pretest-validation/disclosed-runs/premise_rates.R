# How often marginal_solomon()'s bootstrap at master e97bdc2 would withhold
# O5's interval in the protocol's binary cells (block B: n = 50 per group,
# no effects), and what agreement check 7's second part would detect.
# Exact enumeration with no random numbers, plus the withheld shares that
# the package probes measured in the strata the code alone does not settle.
#
# The data: each pretested participant is, independently, kept with outcome
# 1 (posttest, no pretest, Y = 1), kept with outcome 0, analyzed with a
# pretest, or not analyzed (no posttest). Their probabilities come from the
# protocol's mechanism by numerical integration over the baseline
# (stats::integrate, relative tolerance 1e-12). Each pretested arm of 50 is a
# multinomial draw; the two arms are independent. k is the number kept.
#
# The bootstrap: 999 resamples, drawn within the four Solomon cells; the
# interval is withheld when 100 or more fail (more than 10% of 999; lines
# 1606-1607 of R/solomon_marginal.R at e97bdc2). A resample fails when
#   - it draws no kept participant: the indicator column is all 0 and the
#     refit fails as "rank" (probability: the product over the two arms of
#     (1 - k_arm / n_arm)^n_arm, n_arm the arm's analyzed participants);
#   - it draws kept participants who all share an outcome (separated in the
#     indicator) and the refit fails as "risk". In a data set that is itself
#     separated, the refit starts from the main fit, already near the limit,
#     and fails in most resamples; the smallest share seen in any such data
#     set of the probes (r_sep) is used. In a data set that is not
#     separated, the probes show that the share depends on the data set, not
#     only on the number j of kept rows drawn, so the withheld share of each
#     such stratum is taken from the probes of data sets as drawn
#     (premise_probe_strata.R, premise_probe_strata2.R). A model that uses
#     only the pooled share by j (r_mix(j), from premise_probe_grid.R) is
#     printed beside it; it ignores how data sets differ;
#   - a refit that is not separated in the indicator fails: r_other, as
#     measured in grids A and B.
# A resampled Solomon cell with one outcome ("separated") is left out: it
# needs a cell of about 33 with almost no events or almost all events (the
# probes saw 0 to 5 per 999 in most data sets), and REF has it too.
#
# Usage: Rscript premise_rates.R <dir with the probes' CSV files>
args <- commandArgs(TRUE)
rec <- args[1]

phi_int <- function(f) stats::integrate(function(x) stats::dnorm(x) * f(x), -Inf, Inf,
                                         rel.tol = 1e-12)$value
probs <- function(share, mech, post) {
  a <- c("0.15" = -2.3707, "0.33" = -0.9954)[[as.character(share)]]
  pp <- if (mech == "MCAR") function(x) share + 0 * x else function(x) plogis(a - 1.5 * x)
  po <- if (post == "none") function(x) 1 + 0 * x else function(x) 1 - plogis(-1 - 1.5 * x)
  py <- function(x) plogis(-1.0184 + x)
  q1 <- phi_int(function(x) po(x) * pp(x) * py(x))
  q0 <- phi_int(function(x) po(x) * pp(x) * (1 - py(x)))
  qa <- phi_int(function(x) po(x) * (1 - pp(x)))
  c(q1 = q1, q0 = q0, qa = qa, qn = 1 - q1 - q0 - qa)
}

# The states of one pretested arm of 50: (k1, k0, a) with their probability.
arm_states <- function(q, n = 50, cut = 1e-15) {
  s <- expand.grid(k1 = 0:n, k0 = 0:n, a = 0:n)
  s <- s[s$k1 + s$k0 + s$a <= n, ]
  r <- n - s$k1 - s$k0 - s$a
  qn <- max(q[["qn"]], 0)                # 0 with no posttest loss
  rest <- if (qn > 0) r * log(qn) else ifelse(r == 0, 0, -Inf)
  lp <- lgamma(n + 1) - lgamma(s$k1 + 1) - lgamma(s$k0 + 1) - lgamma(s$a + 1) - lgamma(r + 1) +
    s$k1 * log(q[["q1"]]) + s$k0 * log(q[["q0"]]) + s$a * log(q[["qa"]]) + rest
  s$p <- exp(lp)
  s <- s[s$p > cut & (s$k1 + s$k0 + s$a) > 0, ]
  s$n <- s$k1 + s$k0 + s$a
  s
}

# The failure rates measured by the probes of grids A and B.
by_k <- utils::read.csv(file.path(rec, "premise_probe_grid_sepm_by_kdrawn_exact.csv"))
ds <- utils::read.csv(file.path(rec, "premise_probe_grid_datasets.csv"))
sepd <- ds[ds$pattern %in% c("all0", "all1"), ]
r_sep <- min(sepd$sep_m_risk / sepd$sep_m)
mix_rows <- by_k[by_k$start == "data set not separated", ]
J <- 100
# r_mix(j): the failed share among the probes' resamples with j kept rows
# drawn, pooled over neighbouring j until at least 40 resamples; carried
# beyond the largest j probed.
r_mix <- local({
  n <- r <- numeric(J)
  n[mix_rows$k_drawn] <- mix_rows$n
  r[mix_rows$k_drawn] <- mix_rows$risk
  out <- rep(NA_real_, J)
  last <- max(mix_rows$k_drawn)
  for (j in seq_len(last)) {
    w <- 0
    repeat {
      lo <- max(1, j - w); hi <- min(last, j + w)
      if (sum(n[lo:hi]) >= 40 || (lo == 1 && hi == last)) break
      w <- w + 1
    }
    out[j] <- sum(r[lo:hi]) / sum(n[lo:hi])
  }
  out[(last + 1):J] <- out[last]
  out
})
rmix0 <- c(0, r_mix)                     # index j + 1, j = 0..J
other <- ds[!(ds$pattern %in% c("all0", "all1")), ]
r_other <- sum(other$n_risk + other$n_maxit - other$sep_m_risk) /
  sum(other$n_ok + other$n_risk + other$n_maxit - other$sep_m)

# D[s, j + 1] = P(no kept participant of the other outcome drawn and j of
# this outcome drawn) in an arm in state s, j = 0..J: a multinomial of n
# draws over (this outcome, the other, the rest).
draw_matrix <- function(k_this, k_other, n) {
  j <- 0:J
  t(vapply(seq_along(n), function(s) {
    rest <- n[s] - k_this[s] - k_other[s]
    if (k_this[s] == 0) return(c((1 - k_other[s] / n[s])^n[s], rep(0, J)))
    if (rest == 0) return(as.numeric(j == n[s]) * (k_this[s] / n[s])^n[s])
    out <- exp(lchoose(n[s], j) + j * log(k_this[s] / n[s]) + (n[s] - j) * log(rest / n[s]))
    out[j > n[s]] <- 0
    out
  }, numeric(J + 1)))
}
# Hankel matrix H[l + 1, i + 1] = r_mix(i + l): the separated refits'
# failure probability for i kept rows drawn in one arm and l in the other.
H <- outer(0:J, 0:J, function(l, i) rmix0[pmin(i + l, J) + 1])

withheld_rate <- function(share, mech, post, R = 999, limit = 100) {
  q <- probs(share, mech, post)
  st <- arm_states(q)
  st$k <- st$k1 + st$k0
  st$rank <- (1 - st$k / st$n)^st$n
  st$no1 <- (1 - st$k1 / st$n)^st$n
  st$no0 <- (1 - st$k0 / st$n)^st$n
  D0 <- draw_matrix(st$k0, st$k1, st$n)  # only outcome-0 kept drawn
  D1 <- draw_matrix(st$k1, st$k0, st$n)  # only outcome-1 kept drawn
  stopifnot(max(abs(rowSums(D0) - st$no1)) < 1e-10, max(abs(rowSums(D1) - st$no0)) < 1e-10)
  # Classes of data sets, by k and the kept outcomes. "same": every kept
  # participant has the same outcome (the data set is separated in the
  # indicator). j: how many hold the rarer outcome when both occur.
  cls <- c("k1", "k2_same", "k2_mixed", "same_k3", "j1", "j2", "j3")
  acc <- matrix(0, length(cls), 5, dimnames = list(cls, c("p", "withheld_model", "det_none_model",
                                                           "det_drop", "det_sep_model")))
  probk <- withk <- numeric(101)
  mass <- 0
  for (i in seq_len(nrow(st))) {
    a <- st[i, ]
    pk <- a$p * st$p
    K1 <- a$k1 + st$k1; K0 <- a$k0 + st$k0; K <- K1 + K0
    p_rank <- a$rank * st$rank
    same <- K > 0 & (K1 == 0 | K0 == 0)
    mixed <- K1 > 0 & K0 > 0
    sep0 <- a$no1 * st$no1 - p_rank
    sep1 <- a$no0 * st$no0 - p_rank
    sepfail <- drop(D0 %*% (H %*% D0[i, ])) + drop(D1 %*% (H %*% D1[i, ]))
    pfail <- ifelse(same, p_rank + (1 - p_rank) * r_sep,
                    p_rank + sepfail + (1 - p_rank - sep0 - sep1) * r_other)
    pw <- ifelse(K == 0, 0, stats::pbinom(limit - 1, R, pmin(pfail, 1), lower.tail = FALSE))
    # Agreement check 7, second part: a replication shows a defect when
    # O5's failed resamples exceed REF's by 50 or more. REF fails only where
    # a resampled cell has one outcome, and O5 fails there too, so the
    # difference is O5's other failures. Three defects: the whole rule
    # missing (the package at e97bdc2), only its drop-the-indicator half
    # missing, only its separation half missing.
    det_none <- stats::pbinom(49, R, pmin(pfail, 1), lower.tail = FALSE)
    det_drop <- stats::pbinom(49, R, pmin(p_rank + (1 - p_rank) * r_other, 1), lower.tail = FALSE)
    pf_sep <- ifelse(same, (1 - p_rank) * r_sep, sepfail + (1 - p_rank - sep0 - sep1) * r_other)
    det_sep <- stats::pbinom(49, R, pmin(pf_sep, 1), lower.tail = FALSE)
    jm <- pmin(K1, K0)
    member <- list(k1 = K == 1, k2_same = K == 2 & same, k2_mixed = K == 2 & mixed,
                   same_k3 = K >= 3 & same, j1 = K >= 3 & mixed & jm == 1,
                   j2 = K >= 3 & mixed & jm == 2, j3 = K >= 3 & mixed & jm >= 3)
    for (cl in cls) {
      m <- member[[cl]]
      acc[cl, ] <- acc[cl, ] + c(sum(pk[m]), sum((pk * pw)[m]), sum((pk * det_none)[m]),
                                 sum((pk * det_drop)[m]), sum((pk * det_sep)[m]))
    }
    mass <- mass + sum(pk)
    a2 <- rowsum(cbind(pk, pk * pw), K)
    pos <- as.integer(rownames(a2)) + 1L
    probk[pos] <- probk[pos] + a2[, 1]
    withk[pos] <- withk[pos] + a2[, 2]
  }
  list(q = q, mass = mass, acc = acc, probk = probk, withk = withk, states = nrow(st))
}

# The strata measured directly by the probes: data sets as drawn, with at
# least 3 kept participants and both outcomes, by j.
read_if <- function(f) if (file.exists(f)) utils::read.csv(f, colClasses = c(grid = "character")) else NULL
probes <- do.call(rbind, lapply(c("premise_probe_strata_datasets.csv", "premise_probe_strata2_1449187.csv",
                                  "premise_probe_strata2_1449188.csv", "premise_probe_strata2_1449189.csv"),
                                function(f) {
  v <- read_if(file.path(rec, f))
  if (is.null(v)) return(NULL)
  v[, c("grid", "share", "j", "k", "failures_pkg", "n_cellsep", "sep_m_risk", "withheld")]
}))
stratum <- function(share, j) {
  v <- probes[abs(probes$share - share) < 1e-9 & probes$j == j, ]
  n <- nrow(v)
  if (!n) return(NULL)
  ci <- function(x) stats::binom.test(sum(x), n)$conf.int
  w <- v$withheld; dn <- (v$failures_pkg - v$n_cellsep) >= 50; ds <- v$sep_m_risk >= 50
  list(n = n, grids = paste(sort(unique(v$grid)), collapse = ""),
       withheld = c(x = sum(w), est = mean(w), ci(w)), det_none = c(x = sum(dn), est = mean(dn), ci(dn)),
       det_sep = c(x = sum(ds), est = mean(ds), ci(ds)))
}

cat("Measured by the probes: r_sep =", signif(r_sep, 4),
    "(smallest failed share of separated refits in a separated data set); r_other =", signif(r_other, 4), "\n")
cat("r_mix(j), the failed share of separated refits by kept rows drawn, pooled over the data sets of grids A and B (j = 1..40):\n")
print(round(r_mix[1:40], 3))
cat("\nThe recheck's figure: P(1 <= k <= 2), k ~ Bin(100, .0610):",
    signif(sum(stats::dbinom(1:2, 100, 0.0610)), 4), "\n")

for (share in c(0.15, 0.33)) for (cell in list(c("P1", "S1"), c("P1", "none"), c("MCAR", "S1"), c("MCAR", "none"))) {
  t0 <- Sys.time()
  w <- withheld_rate(share, cell[1], cell[2])
  A <- w$acc
  qk <- w$q[["q1"]] + w$q[["q0"]]
  main <- identical(cell, c("P1", "S1"))
  cat(sprintf("\n== share %.2f, %s, posttest loss %s, n = 50, null ==\n", share, cell[1], cell[2]))
  cat(sprintf("P(kept) per pretested participant %.4f (outcome 1 among the kept %.3f); E[k] = %.2f; probability enumerated %.10f (%d states per arm)\n",
              qk, w$q[["q1"]] / qk, 100 * qk, w$mass, w$states))
  same_any <- A["k1", "p"] + A["k2_same", "p"] + A["same_k3", "p"]
  cat(sprintf("P(1 <= k <= 2) = %.4f; P(k >= 1, all kept share an outcome) = %.4f; P(k >= 1, two or fewer hold one outcome) = %.4f\n",
              sum(w$probk[2:3]), same_any, sum(A[c("k1", "k2_same", "k2_mixed", "same_k3", "j1", "j2"), "p"])))
  cat("  class               P(class)   P(withheld | class)\n")
  settled <- 0
  for (cl in c("k1", "k2_same", "k2_mixed", "same_k3")) {
    cat(sprintf("  %-18s %8.4f   %.4f (the code)\n", cl, A[cl, "p"], A[cl, "withheld_model"] / A[cl, "p"]))
    settled <- settled + A[cl, "withheld_model"]
  }
  est <- lo <- hi <- settled
  for (j in 1:3) {
    cl <- paste0("j", j)
    s <- if (main) stratum(share, j) else NULL
    model <- A[cl, "withheld_model"] / A[cl, "p"]
    if (!is.null(s)) {
      cat(sprintf("  %-18s %8.4f   %.4f (probes: %d of %d data sets, grids %s; 95%% CI %.3f to %.3f); r_mix model %.4f\n",
                  cl, A[cl, "p"], s$withheld[["est"]], as.integer(s$withheld[["x"]]), s$n, s$grids,
                  s$withheld[3], s$withheld[4], model))
      est <- est + A[cl, "p"] * s$withheld[["est"]]
      # For j >= 3 the interval uses the estimate, not the stratum's 95%
      # interval: there the resamples separated in the indicator are at most
      # about 5% (no rarer-outcome participant drawn, (1 - 3/33)^33 = .043),
      # so only failures of other refits could reach 100.
      if (j < 3) {
        lo <- lo + A[cl, "p"] * s$withheld[3]; hi <- hi + A[cl, "p"] * s$withheld[4]
      } else {
        lo <- lo + A[cl, "p"] * s$withheld[["est"]]; hi <- hi + A[cl, "p"] * s$withheld[["est"]]
      }
    } else {
      cat(sprintf("  %-18s %8.4f   r_mix model %.4f (not probed directly)\n", cl, A[cl, "p"], model))
      est <- est + A[cl, "withheld_model"]; lo <- lo + A[cl, "withheld_model"]; hi <- hi + A[cl, "withheld_model"]
    }
  }
  cat(sprintf("  Settled by the code (k = 1 or 2, or all sharing): %.4f\n", settled))
  cat(sprintf("  P(interval withheld) = %.4f (%.4f to %.4f from the 95%% intervals of strata j = 1 and 2)%s\n",
              est, lo, hi, if (main) "" else "; strata j = 1, 2, 3 from the r_mix model only"))
  cat(sprintf("  P(interval withheld) by the r_mix model alone = %.4f\n", sum(A[, "withheld_model"])))
  # The protocol's tiers for missing estimates at R = 5,000 replications:
  # a documented limitation at 84 or more, a failure of the cell at 320 or
  # more (protocol-142.md, change 4).
  tier <- function(rate) c(doc = stats::pbinom(83, 5000, rate, lower.tail = FALSE),
                           fail = stats::pbinom(319, 5000, rate, lower.tail = FALSE))
  cat(sprintf("  Without a refit rule, at R = 5,000: P(84 or more withheld) = %.3g; P(320 or more) = %.3g (%.3g to %.3g over the interval above)\n",
              tier(est)[["doc"]], tier(est)[["fail"]], tier(lo)[["fail"]], tier(hi)[["fail"]]))
  ks <- 0:12
  cat("  k:                     ", sprintf("%6d", ks), "\n")
  cat("  P(k):                  ", sprintf("%.4f", w$probk[ks + 1]), "\n")
  cat("  P(withheld | k), model:", sprintf("%.4f", ifelse(w$probk[ks + 1] > 0, w$withk[ks + 1] / w$probk[ks + 1], NA)), "\n")

  # Agreement check 7, second part.
  pop <- c("k1", "k2_same", "k2_mixed", "same_k3", "j1", "j2")
  P <- sum(A[pop, "p"])
  dn <- sum(A[c("k1", "k2_same", "k2_mixed", "same_k3"), "det_none_model"])
  dsep <- sum(A[c("k1", "k2_same", "k2_mixed", "same_k3"), "det_sep_model"])
  for (j in 1:2) {
    cl <- paste0("j", j)
    s <- if (main) stratum(share, j) else NULL
    dn <- dn + if (!is.null(s)) A[cl, "p"] * s$det_none[["est"]] else A[cl, "det_none_model"]
    dsep <- dsep + if (!is.null(s)) A[cl, "p"] * s$det_sep[["est"]] else A[cl, "det_sep_model"]
  }
  dd <- sum(A[pop, "det_drop"])
  d <- c(none = dn, drop = dd, sep = dsep) / P
  cat(sprintf("  Check 7, second part: its replications are %.4f of all; %.3f of them have all kept sharing an outcome; %.3f have k <= 2.\n",
              P, sum(A[c("k1", "k2_same", "same_k3"), "p"]) / P, sum(A[c("k1", "k2_same", "k2_mixed"), "p"]) / P))
  cat(sprintf("  Per replication, a defect shows (O5's failures, less those of a one-outcome cell, >= 50) with probability: whole rule missing %.3f; drop half missing %.3f; separation half missing %.3f\n",
              d[["none"]], d[["drop"]], d[["sep"]]))
  cat(sprintf("  A defect passes 20 such replications with probability: whole rule missing %.1e; drop half missing %.1e; separation half missing %.1e\n",
              (1 - d[["none"]])^20, (1 - d[["drop"]])^20, (1 - d[["sep"]])^20))
  cat("  (", format(round(as.numeric(difftime(Sys.time(), t0, units = "secs")), 1)), "s)\n")
}
