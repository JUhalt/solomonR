# Package probes (not the #142/#143 study): more data sets in the strata of
# premise_probe_strata.R, and the stratum it left out. Data sets as drawn
# from the protocol's mechanism (binary, null, P1, S1, n = 50 per group),
# kept until one falls in its stratum: at least 3 kept participants with
# both outcomes, the rarer one held by exactly 1, exactly 2, or 3 or more.
#
# One seed per run gives one stream: the data sets and their bootstraps
# (marginal_solomon(seed = NULL)) draw from it in turn. The probe checks
# that its copy of each bootstrap's resamples uses exactly the draws the
# package used (premise_probe_lib.R, probe_one()).
#
# Seed 1449187 (grid E): share .15, j = 1: 60 data sets, then j = 2: 40.
# Seed 1449188 (grid E): share .33, j = 1: 40 data sets, then j = 2: 40.
# Seed 1449189 (grid F): j >= 3: share .33, 40 data sets, then share .15, 30.
#
# Usage: Rscript premise_probe_strata2.R <lib> <dir of premise_probe_lib.R> <scratch dir> <seed>
args <- commandArgs(TRUE)
source(file.path(args[2], "premise_probe_lib.R"))
premise_setup(args[1])
out_dir <- args[3]; rec_dir <- args[2]
seed <- as.integer(args[4])
plan <- switch(as.character(seed),
  "1449187" = data.frame(grid = "E", share = 0.15, j = c(1L, 2L), n = c(60L, 40L)),
  "1449188" = data.frame(grid = "E", share = 0.33, j = c(1L, 2L), n = c(40L, 40L)),
  "1449189" = data.frame(grid = "F", share = c(0.33, 0.15), j = 3L, n = c(40L, 30L)),
  stop("seed not in this script's plan"))

in_stratum <- function(K1, K0, j) {
  K1 + K0 >= 3 && K1 > 0 && K0 > 0 && (if (j >= 3) min(K1, K0) >= 3 else min(K1, K0) == j)
}
set.seed(seed)
rows <- list(); g <- 0L
for (pl in seq_len(nrow(plan))) for (rep in seq_len(plan$n[pl])) {
  g <- g + 1L
  tries <- 0L
  repeat {
    tries <- tries + 1L
    base <- gen_base(50, plan$share[pl])
    kept <- base$pretested == 1L & base$lost_pre & !base$lost_post
    K1 <- sum(base$y[kept]); K0 <- sum(kept) - K1
    if (in_stratum(K1, K0, plan$j[pl])) break
  }
  d <- make_real(base)
  p <- probe_one(d, NULL)
  pr <- p$per_resample
  sep <- pr$sep_m & pr$status != "separated"
  rows[[g]] <- data.frame(
    grid = plan$grid[pl], share = plan$share[pl], j = plan$j[pl], seed = seed, index = g, tries = tries,
    k = K1 + K0, K1 = K1, K0 = K0, kC = sum(kept & base$treat == 0), kT = sum(kept & base$treat == 1),
    nC = p$n_cells[["nC"]], nT = p$n_cells[["nT"]], deviance = round(p$deviance, 2),
    failures_pkg = p$failures_pkg, failures_rep = p$failures_rep, withheld = p$withheld,
    n_rank = sum(pr$status == "rank"), n_risk = sum(pr$status == "risk"),
    n_cellsep = sum(pr$status == "separated"), sep_m = sum(sep),
    sep_m_risk = sum(sep & pr$status == "risk"), pre_obs_kept = p$pre_obs_kept,
    ok_lim_diff_max = if (any(sep & pr$status == "ok")) signif(max(pr$lim_diff[sep & pr$status == "ok"]), 3) else NA,
    stringsAsFactors = FALSE)
  stopifnot(p$failures_pkg == p$failures_rep, p$pre_obs_kept < 1e-12)
  cat(sprintf("%s share %.2f j %s #%3d (tries %3d): k %2d (K1 %d, K0 %d; %d control, %d treated), failures %3d (rank %3d, risk %3d, cell %2d), separated refits %3d of which failed %3d, withheld %s\n",
              plan$grid[pl], plan$share[pl], if (plan$j[pl] >= 3) ">=3" else plan$j[pl], g, tries, K1 + K0, K1, K0,
              rows[[g]]$kC, rows[[g]]$kT, p$failures_pkg, rows[[g]]$n_rank, rows[[g]]$n_risk,
              rows[[g]]$n_cellsep, rows[[g]]$sep_m, rows[[g]]$sep_m_risk, p$withheld))
}
res <- do.call(rbind, rows)
utils::write.csv(res, file.path(rec_dir, sprintf("premise_probe_strata2_%d.csv", seed)), row.names = FALSE)
cat("\n== Withheld share by stratum, with exact (Clopper-Pearson) 95% intervals ==\n")
for (key in split(res, list(res$share, res$j), drop = TRUE)) {
  x <- sum(key$withheld); n <- nrow(key)
  ci <- stats::binom.test(x, n)$conf.int
  cat(sprintf("share %.2f, j %s: %d of %d withheld (%.3f; 95%% CI %.3f to %.3f); k from %d to %d (median %g); 50 or more failures in %d\n",
              key$share[1], if (key$j[1] >= 3) ">= 3" else paste("=", key$j[1]), x, n, x / n, ci[1], ci[2],
              min(key$k), max(key$k), stats::median(key$k), sum(key$failures_pkg >= 50)))
}
cat("Failures replicated in all", nrow(res), "data sets:", all(res$failures_pkg == res$failures_rep), "\n")
