# Part C of the #143 protocol: the large-sample (ML) limit of the occasion-2
# means of fit_solomon_mmrm() in the two arms that share a covariance without
# a pretest to condition on (the unpretested arms in the fit with y_pre; both
# pairs in the fit without it), under M2 before occasion 1 and MAR loss at
# occasion 2. With two occasions, monotone loss, cell means free and one
# covariance per pair, the ML estimate factorizes:
#   mu2_g = ybar2_g(observed twice) + beta_pool * (mu1_g - ybar1_g(observed twice)),
# with beta_pool the pooled within-arm slope of Y2 on Y1 among those observed
# twice. Adapted from the independent checker's partC_mmrm_limit.R
# (November 9, 2026), with the treated arm weighted by its occasion-1
# retention 1 - q0 (the checker weighted it by 1; the result moves by 0.0001).
# Grid integration over (A, e); no random numbers.
lg <- function(x) 1 / (1 + exp(-x))
q0 <- 0.329261
h <- 0.01
g <- seq(-8, 8, by = h)
w1 <- dnorm(g) * h
A <- rep(g, times = length(g)); E <- rep(g, each = length(g))
W <- rep(w1, times = length(g)) * rep(w1, each = length(g))
for (rho in c(0.5, 0.8)) {
  rho2 <- 0.8 * rho; phi <- 0.5
  y1 <- rho * A + sqrt(1 - rho^2) * E
  ey2 <- rho2 * A + sqrt(1 - rho2^2) * phi * E   # E[Y2 | A, e]; the rest is independent noise
  arm <- function(r1) {
    p2 <- 1 - lg(-1.5 - y1)                       # mu1 = 0 in every arm under E0
    w <- W * r1
    m1 <- sum(w * y1) / sum(w); target <- sum(w * ey2) / sum(w)
    w2 <- w * p2; n2 <- sum(w2)
    a1 <- sum(w2 * y1) / n2; a2 <- sum(w2 * ey2) / n2
    vy1 <- sum(w2 * (y1 - a1)^2) / n2
    cy <- sum(w2 * (y1 - a1) * (ey2 - a2)) / n2
    list(m1 = m1, target = target, a1 = a1, a2 = a2, vy1 = vy1, cy = cy, n2 = n2, slope = cy / vy1)
  }
  ctrl <- arm(1 - lg(-1 - 1.5 * A))                # control: lost by baseline
  trt <- arm(rep(1 - q0, length(A)))               # treated: lost at random, rate q0
  bpool <- (ctrl$n2 * ctrl$cy + trt$n2 * trt$cy) / (ctrl$n2 * ctrl$vy1 + trt$n2 * trt$vy1)
  mu2 <- function(a) a$a2 + bpool * (a$m1 - a$a1)
  own <- function(a) a$a2 + a$slope * (a$m1 - a$a1)
  bc <- mu2(ctrl) - ctrl$target; bt <- mu2(trt) - trt$target
  cat(sprintf(paste0("rho %.1f: slope of Y2 on Y1 among those observed twice: control %.4f, treated %.4f, pooled %.4f\n",
                     "  control: target %.5f, limit %.5f (off by %+.5f; with its own slope %+.5f)\n",
                     "  treated: target %.5f, limit %.5f (off by %+.5f; with its own slope %+.5f)\n",
                     "  Treatment | unpretested at occasion 2: limit minus target %+.5f\n",
                     "  adjusted Pretest x Treatment and its change, occasion 2: %+.5f\n"),
              rho, ctrl$slope, trt$slope, bpool, ctrl$target, mu2(ctrl), bc, own(ctrl) - ctrl$target,
              trt$target, mu2(trt), bt, own(trt) - trt$target, bt - bc, -(bt - bc)))
}
