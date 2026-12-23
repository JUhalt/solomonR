# Arithmetic for the #143 texts after the maintainer's answers of November 15, 2026
# (Q4 A: D7 test-based as #116 Amendment 2, item 11; fixes 19 and 21 of the memo).
# Exact binomial and normal calculations only; no random numbers.
# Run with R 4.6.1:  Rscript answers143.R > answers143.out
C <- 896; a <- 0.05 / C
thr_up <- function(R, p0) { k <- 0; while (pbinom(k - 1, R, p0, lower.tail = FALSE) >= a) k <- k + 1; k }
cat("== D7, test-based: smallest count of failed replications with p < .05/C\n")
for (R in c(5000, 4000, 3000, 2000)) {
  k1 <- thr_up(R, .01); k5 <- thr_up(R, .05)
  cat(sprintf("R %d: documented at >= %d (share %.4f), material at >= %d (share %.4f); P(material | .05) %.1e; P(material | .065) %.2f, .07 %.2f; P(documented | .01) %.1e, .02 %.2f\n",
              R, k1, k1 / R, k5, k5 / R, pbinom(k5 - 1, R, .05, lower.tail = FALSE),
              pbinom(k5 - 1, R, .065, lower.tail = FALSE), pbinom(k5 - 1, R, .07, lower.tail = FALSE),
              pbinom(k1 - 1, R, .01, lower.tail = FALSE), pbinom(k1 - 1, R, .02, lower.tail = FALSE)))
}
cat(sprintf("D7 as posted, true share .01, R 5000: P(observed share > .01) = %.3f\n", pbinom(50, 5000, .01, lower.tail = FALSE)))
# Fit-failure tests per tier: one per method and scenario.
# Parts A and B: MA and MU (38 scenarios); part C: the two mixed models (4); part D: the two binary fits with marginal_solomon() (8).
n_tests <- 2 * 38 + 2 * 4 + 2 * 8
cat(sprintf("Fit-failure tests per tier: %d; if no true share exceeds .05, P(any material fit failure) <= %.4f; with the family's .05: %.4f\n",
            n_tests, n_tests * a, .05 + n_tests * a))

cat("\n== Preflight with part C at rho = .8 added (15 families)\n")
checks <- 13 * 6 + 18 + 2 * 4 + 8 + 3
p1 <- 2 * pnorm(-4)
cat(sprintf("checks %d; per check %.2e; P(any false stop) %.4f (bound %.4f)\n", checks, p1, 1 - (1 - p1)^checks, checks * p1))
cat(sprintf("before: 105 checks, P %.4f\n", 1 - (1 - p1)^105))

cat("\n== Part C projection at R = 5,000 (timing143.out: both mixed models 1.4675 s at n = 50, 0.6150 s at n = 200)\n")
h50 <- 4 * 5000 * 1.4675 / 3600; h200 <- 4 * 5000 * 0.6150 / 3600
mix <- 5000 * (2 * 1.4675 + 2 * 0.6150) / 3600
cat(sprintf("all four scenarios at the n = 200 time %.1f h, at the n = 50 time %.1f h; actual mix %.1f h\n", h200, h50, mix))
cat(sprintf("with a third mixed model (the comparator inside fit_solomon_mmrm()), taken at half the two fits' time: %.1f h\n", 1.5 * mix))
A <- 30 * 5000 * 0.08 / 3600; B <- 8 * 5000 * 0.10 / 3600
D <- 5000 * (4 * 0.2370 + 4 * 0.1250) / 3600
tot <- A + B + 1.5 * mix + D
cat(sprintf("part A %.1f, part B %.1f, part C %.1f, part D %.1f (actual mix); total %.1f single-process laptop hours\n", A, B, 1.5 * mix, D, tot))
cat(sprintf("runner worker-hours at 0.5 to 1 times a busy laptop worker (3 to 5 times single-process): %.0f to %.0f; with 1.3: %.0f to %.0f; over 64 workers %.1f h at most\n",
            tot * 3 * 0.5, tot * 5, tot * 3 * 0.5 * 1.3, tot * 5 * 1.3, tot * 5 * 1.3 / 64))
