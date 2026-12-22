# Package probes (not the #142/#143 study): how often marginal_solomon()'s
# bootstrap at master e97bdc2 withholds O5's interval in data sets drawn
# from the protocol's mechanism (binary, null, P1, S1, n = 50 per group)
# whose kept participants have both outcomes, with the rarer outcome held by
# one or two of them (j = 1 or 2) and at least 3 kept. These are the strata
# whose withholding the code alone does not settle (premise_rates.R).
#
# Each probe draws data sets until one falls in its stratum. To keep the
# data's random numbers apart from the bootstrap's (marginal_solomon() draws
# its resamples from the start of the same seed's stream, about 132,000
# uniforms), 200,000 uniforms are discarded after set.seed() and before the
# first data set.
#
# Grid C, share .33: j = 1, 40 data sets (seeds 1449092-1449131); j = 2,
#   30 data sets (seeds 1449132-1449161).
# Grid D, share .15: j = 1, 15 data sets (seeds 1449162-1449176); j = 2,
#   10 data sets (seeds 1449177-1449186).
#
# Usage: Rscript premise_probe_strata.R <lib> <dir of premise_probe_lib.R> <scratch dir>
args <- commandArgs(TRUE)
source(file.path(args[2], "premise_probe_lib.R"))
premise_setup(args[1])
out_dir <- args[3]; rec_dir <- args[2]

plan <- rbind(
  data.frame(grid = "C", share = 0.33, j = 1L, seed = 1449092L + 0:39),
  data.frame(grid = "C", share = 0.33, j = 2L, seed = 1449132L + 0:29),
  data.frame(grid = "D", share = 0.15, j = 1L, seed = 1449162L + 0:14),
  data.frame(grid = "D", share = 0.15, j = 2L, seed = 1449177L + 0:9)
)
stopifnot(!anyDuplicated(plan$seed), min(plan$seed) == 1449092L, max(plan$seed) == 1449186L)

rows <- list(); resamples <- list()
for (g in seq_len(nrow(plan))) {
  s <- plan$seed[g]
  set.seed(s)
  invisible(runif(2e5))
  tries <- 0L
  repeat {
    tries <- tries + 1L
    base <- gen_base(50, plan$share[g])
    kept <- base$pretested == 1L & base$lost_pre & !base$lost_post
    K1 <- sum(base$y[kept]); K0 <- sum(kept) - K1
    if (min(K1, K0) == plan$j[g] && K1 + K0 >= 3) break
  }
  d <- make_real(base)
  p <- probe_one(d, s)
  pr <- p$per_resample
  sep <- pr$sep_m & pr$status != "separated"
  rows[[g]] <- data.frame(
    grid = plan$grid[g], share = plan$share[g], j = plan$j[g], seed = s, tries = tries,
    k = K1 + K0, K1 = K1, K0 = K0, kC = sum(kept & base$treat == 0), kT = sum(kept & base$treat == 1),
    nC = p$n_cells[["nC"]], nT = p$n_cells[["nT"]], deviance = round(p$deviance, 2),
    failures_pkg = p$failures_pkg, failures_rep = p$failures_rep, withheld = p$withheld,
    n_rank = sum(pr$status == "rank"), n_risk = sum(pr$status == "risk"),
    n_cellsep = sum(pr$status == "separated"), sep_m = sum(sep),
    sep_m_risk = sum(sep & pr$status == "risk"), pre_obs_kept = p$pre_obs_kept,
    ok_lim_diff_max = if (any(sep & pr$status == "ok")) signif(max(pr$lim_diff[sep & pr$status == "ok"]), 3) else NA,
    stringsAsFactors = FALSE)
  pr$seed <- s; resamples[[g]] <- pr
  stopifnot(p$failures_pkg == p$failures_rep, p$pre_obs_kept < 1e-12)
  cat(sprintf("%s share %.2f j %d seed %d (tries %3d): k %2d (%d with the rarer outcome; %d control, %d treated), failures %3d (rank %3d, risk %3d, cell %2d), separated refits %3d of which failed %3d, withheld %s\n",
              plan$grid[g], plan$share[g], plan$j[g], s, tries, K1 + K0, plan$j[g],
              rows[[g]]$kC, rows[[g]]$kT, p$failures_pkg, rows[[g]]$n_rank, rows[[g]]$n_risk,
              rows[[g]]$n_cellsep, rows[[g]]$sep_m, rows[[g]]$sep_m_risk, p$withheld))
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(rec_dir, "premise_probe_strata_datasets.csv"), row.names = FALSE)
saveRDS(do.call(rbind, resamples), file.path(out_dir, "premise_probe_strata_resamples.rds"))

cat("\n== Withheld share by stratum, with exact (Clopper-Pearson) 95% intervals ==\n")
for (key in split(res, list(res$share, res$j), drop = TRUE)) {
  x <- sum(key$withheld); n <- nrow(key)
  ci <- stats::binom.test(x, n)$conf.int
  cat(sprintf("share %.2f, j = %d: %d of %d withheld (%.3f; 95%% CI %.3f to %.3f); k from %d to %d (median %g)\n",
              key$share[1], key$j[1], x, n, x / n, ci[1], ci[2], min(key$k), max(key$k), stats::median(key$k)))
  print(table(k = key$k, withheld = key$withheld))
}
cat("\nAccepted separated refits against the limiting model, largest |difference| (risk difference):",
    signif(max(res$ok_lim_diff_max, na.rm = TRUE), 3), "\n")
cat("Failures replicated in all", nrow(res), "data sets:", all(res$failures_pkg == res$failures_rep), "\n")
