# Population values for the #143 protocol, by numerical integration.
# No random numbers are drawn.
lg <- function(x) 1 / (1 + exp(-x))
alpha <- -1; lam <- 1.5
# loss probability P(R = 0 | z) = lg(alpha - lam * z) for "by baseline, low scores lost"
ret <- function(z, sgn = 1) 1 - lg(alpha - sgn * lam * z)  # retention
E <- function(f) integrate(function(z) f(z) * dnorm(z), -Inf, Inf, rel.tol = 1e-12)$value
r <- E(function(z) ret(z))               # retention
q <- 1 - r                                # loss rate
s <- E(function(z) z * ret(z)) / r        # completers' mean baseline (shift)
v <- E(function(z) z^2 * ret(z)) / r - s^2 # completers' baseline variance
cat(sprintf("loss rate q = %.6f, retention r = %.6f\nshift s = %.6f, completers' variance v = %.6f\n", q, r, s, v))
# with sgn = -1 (high scores lost): shift -s, same r and v by symmetry
s_neg <- E(function(z) z * ret(z, -1)) / E(function(z) ret(z, -1))
cat(sprintf("shift with the opposite sign: %.6f\n", s_neg))

# Influence-function variance of a shift estimate, per pretested participant:
# Var(IF) = v_w / r - 2 v_w + 1 (unit-variance pretest); MCAR: (1 - r) / r.
vif <- function(vw, rr) vw / rr - 2 * vw + 1
V_sel <- vif(v, r); V_mcar <- vif(1, r); V_mcar45 <- vif(1, 0.55)
cat(sprintf("Var(IF): selected %.5f, MCAR(r) %.5f, MCAR(.55) %.5f\n", V_sel, V_mcar, V_mcar45))

# Predicted biases (probability limits) for the one-treatment mechanisms.
# Each mechanism: shifts sTP, sCP (pretested arms), sTU, sCU (unpretested),
# retention rT, rC of the pretested arms, and per-arm completers' variances.
mech <- list(
  M0 = c(sTP = 0, sCP = 0, sTU = 0, sCU = 0, rT = r, rC = r, vT = 1, vC = 1, VT = V_mcar, VC = V_mcar),
  M1 = c(sTP = s, sCP = s, sTU = s, sCU = s, rT = r, rC = r, vT = v, vC = v, VT = V_sel, VC = V_sel),
  M2 = c(sTP = 0, sCP = s, sTU = 0, sCU = s, rT = r, rC = r, vT = 1, vC = v, VT = V_mcar, VC = V_sel),
  M3 = c(sTP = -s, sCP = s, sTU = -s, sCU = s, rT = r, rC = r, vT = v, vC = v, VT = V_sel, VC = V_sel),
  M4 = c(sTP = 0, sCP = s, sTU = 0, sCU = s, rT = 0.55, rC = r, vT = 1, vC = v, VT = V_mcar45, VC = V_sel),
  M5 = c(sTP = 0, sCP = s, sTU = 0, sCU = 0, rT = r, rC = r, vT = 1, vC = v, VT = V_mcar, VC = V_sel)
)
pred <- function(m, rho) {
  with(as.list(m), {
    cstar <- (rT * sTP + rC * sCP) / (rT + rC)
    c(I = -rho * (sTP - sCP),
      PxT_adj = -rho * (sTU - sCU),
      PxT_unadj = rho * ((sTP - sCP) - (sTU - sCU)),
      Tpre_adj = 0,
      Tpre_unadj = rho * (sTP - sCP),
      Tun = rho * (sTU - sCU),
      PEc_def = rho * (cstar - sCU),
      PEt_def = rho * (cstar - sTU),
      PEm_def = rho * (cstar - (sTU + sCU) / 2),
      PEc_raw = rho * (sCP - sCU),
      PEt_raw = rho * (sTP - sTU))
  })
}
for (rho in c(0.5, 0.8)) {
  cat(sprintf("\nrho = %.1f\n", rho))
  print(round(t(sapply(mech, pred, rho = rho)), 4))
}

# Expected SD of I-hat, and the b-fixed SE, per n (participants per group):
# Var = b^2 (VT + VC) / n + (sT - sC)^2 (1 - rho^2) / (n (rT vT + rC vC)).
cat("\nExpected ratio of the b-fixed SE to the SD of I-hat, and normal-interval coverage\n")
for (nm in names(mech)) for (rho in c(0.5, 0.8)) {
  m <- as.list(mech[[nm]])
  a <- rho^2 * (m$VT + m$VC)
  b <- (m$sTP - m$sCP)^2 * (1 - rho^2) / (m$rT * m$vT + m$rC * m$vC)
  k <- sqrt(a / (a + b))
  cat(sprintf("%s rho %.1f: ratio %.3f, coverage %.3f (same at every n)\n", nm, rho, k, 2 * pnorm(1.96 * k) - 1))
}

# Two treatments, default center pools three pretested arms.
cat("\nTwo treatments (rho = 0.5; multiply by rho / 0.5 for 0.8)\n")
tt <- list(
  `2T-a` = c(sC = s, s1 = 0, s2 = 0),
  `2T-b` = c(sC = s, s1 = s, s2 = 0))
for (nm in names(tt)) {
  x <- as.list(tt[[nm]]); rho <- 0.5
  cstar <- (x$sC + x$s1 + x$s2) / 3
  out <- c(I1 = -rho * (x$s1 - x$sC), I2 = -rho * (x$s2 - x$sC),
           PxT1_adj = -rho * (x$s1 - x$sC), PxT2_adj = -rho * (x$s2 - x$sC),
           Tun1 = rho * (x$s1 - x$sC), Tun2 = rho * (x$s2 - x$sC),
           Tpre1_unadj = rho * (x$s1 - x$sC), Tpre2_unadj = rho * (x$s2 - x$sC),
           PEc_def = rho * (cstar - x$sC), PE1_def = rho * (cstar - x$s1), PE2_def = rho * (cstar - x$s2),
           PEm_def = rho * (cstar - (x$sC + x$s1 + x$s2) / 3))
  cat(nm, "\n"); print(round(out, 4))
}

# M6: loss by the latent attribute A in the control groups, pretest reliability .5,
# rho = .5: X = sqrt(.5) A + sqrt(.5) u, Y = sqrt(.5) A + sqrt(.5) e (control SD 1).
sA <- s; vA <- v
cat(sprintf("\nM6: E[X | kept] = %.4f; completers' Var(X) = %.4f\n", sqrt(.5) * sA, 0.5 * vA + 0.5))
bG2 <- (0.5 * vA) / (0.5 * vA + 0.5)
bpool <- (r * 0.5 * 1 + r * 0.5 * vA) / (r * 1 + r * (0.5 * vA + 0.5))
cat(sprintf("M6: completers' slope in the control arm %.4f; pooled slope %.4f\n", bG2, bpool))
cat(sprintf("M6: population I = %.4f; minus the Treatment | unpretested bias = %.4f (the unpretested control completers' mean posttest %.4f)\n",
            -bpool * (0 - sqrt(.5) * sA), sqrt(.5) * sA, sqrt(.5) * sA))
# The adjusted Treatment | pretested in M6: G2 completers' E[Y | X] is not rho X.
# Adjusted T|pret bias = -(E[Y2|kept] - bpool * E[X2|kept]) + 0 = -(sqrt(.5) sA - bpool sqrt(.5) sA)
cat(sprintf("M6: adjusted T|pret bias = %.4f; adjusted PxT bias = %.4f\n",
            -(sqrt(.5) * sA - bpool * sqrt(.5) * sA), -(sqrt(.5) * sA - bpool * sqrt(.5) * sA) + sqrt(.5) * sA))

# M7: loss by the posttest Y (control SD 1) in the control groups.
for (rho in c(0.5, 0.8)) {
  # Y kept with shift s, Var v; X | Y ~ N(rho Y, 1 - rho^2)
  EX <- rho * s; VX <- rho^2 * v + 1 - rho^2; CXY <- rho * v
  bC <- CXY / VX
  bp <- (r * rho + r * CXY) / (r * 1 + r * VX)
  Tpre_adj <- -(s - bp * EX)
  cat(sprintf("M7 rho %.1f: E[X|kept] %.4f, pooled slope %.4f, I %.4f, adj T|pret bias %.4f, adj PxT bias %.4f\n",
              rho, EX, bp, -bp * (0 - EX), Tpre_adj, Tpre_adj + s))
}

# Binary outcome: Y = 1{Y* > tau}, tau = qnorm(.7); latent effects E1: delta = .3, sens = .3.
tau <- qnorm(0.7)
for (rho in c(0.5, 0.8)) for (eff in c("E0", "E1")) {
  mu <- if (eff == "E0") c(0, 0, 0, 0) else c(0.6, 0, 0.3, 0)  # G1..G4
  p <- 1 - pnorm(tau - mu)
  truth <- c(PxT = (p[1] - p[2]) - (p[3] - p[4]), Tpre = p[1] - p[2], Tun = p[3] - p[4],
             PEc = p[2] - p[4], PEt = p[1] - p[3])
  pc <- E(function(z) (1 - pnorm((tau - rho * z) / sqrt(1 - rho^2))) * ret(z)) / r  # control completers
  cat(sprintf("binary rho %.1f %s: truth PxT %.4f Tpre %.4f Tun %.4f PEc %.4f PEt %.4f; control completers' risk %.4f (full .3); unadjusted Tpre bias %.4f, Tun bias %.4f\n",
              rho, eff, truth[1], truth[2], truth[3], truth[4], truth[5], pc, -(pc - 0.3), -(pc - 0.3)))
}

# MMRM: occasion-2 loss among those with Y1, P = lg(-1.5 - (Y1 - mu1)).
for (rho in c(0.5, 0.8)) {
  # random-loss groups: Y1 - mu1 ~ N(0, 1)
  q2r <- E(function(w) lg(-1.5 - w))
  # control groups selected on z: Y1 - mu1 = rho z + sqrt(1 - rho^2) e
  q2c <- integrate(function(z) sapply(z, function(zz) integrate(function(e) lg(-1.5 - rho * zz - sqrt(1 - rho^2) * e) * dnorm(e), -Inf, Inf)$value) * ret(z) * dnorm(z), -Inf, Inf)$value / r
  cat(sprintf("MMRM rho %.1f: occasion-2 loss among those observed at occasion 1: %.4f (random-loss groups), %.4f (control groups); I1 = %.4f, I2 = %.4f, change %.4f\n",
              rho, q2r, q2c, rho * s, 0.8 * rho * s, -0.2 * rho * s))
}
