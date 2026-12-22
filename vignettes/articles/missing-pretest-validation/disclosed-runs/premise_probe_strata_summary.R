# Summary of the stratum probes (grids C to F) pooled; no random numbers.
# Usage: Rscript premise_probe_strata_summary.R <dir with the probes' CSV files>
rec <- commandArgs(TRUE)[1]
files <- c("premise_probe_strata_datasets.csv", "premise_probe_strata2_1449187.csv",
           "premise_probe_strata2_1449188.csv", "premise_probe_strata2_1449189.csv")
v <- do.call(rbind, lapply(files, function(f) {
  x <- utils::read.csv(file.path(rec, f), colClasses = c(grid = "character"))
  x[, c("grid", "share", "j", "k", "kC", "kT", "failures_pkg", "n_rank", "n_risk", "n_cellsep",
        "sep_m", "sep_m_risk", "withheld", "ok_lim_diff_max", "failures_rep")]
}))
cat("data sets:", nrow(v), "; failures replicated in all:", all(v$failures_pkg == v$failures_rep), "\n\n")
for (key in split(v, list(v$share, v$j), drop = TRUE)) {
  x <- sum(key$withheld); n <- nrow(key); ci <- stats::binom.test(x, n)$conf.int
  cat(sprintf("share %.2f, j %s: %d of %d withheld (%.3f; 95%% CI %.3f to %.3f), grids %s; k %d to %d; failures (excluding one-outcome cells) >= 50 in %d; failed separated refits >= 50 in %d; largest failure count %d\n",
              key$share[1], if (key$j[1] >= 3) ">= 3" else paste("=", key$j[1]), x, n, x / n, ci[1], ci[2],
              paste(sort(unique(key$grid)), collapse = ""), min(key$k), max(key$k),
              sum(key$failures_pkg - key$n_cellsep >= 50), sum(key$sep_m_risk >= 50), max(key$failures_pkg)))
  if (key$j[1] < 3) {
    key$band <- cut(key$k, c(2, 6, 9, 12, 15, 18, 30))
    print(stats::aggregate(cbind(n = 1, withheld = key$withheld) ~ band, data = key, FUN = sum))
  }
}
cat("\nFailed share of separated refits per data set, by stratum (quartiles):\n")
v$share_failed <- v$sep_m_risk / v$sep_m
print(stats::aggregate(share_failed ~ share + j, data = v, FUN = function(z) round(stats::quantile(z, c(0, .25, .5, .75, 1)), 3)))
cat("\nAccepted separated refits against the limiting model, largest |difference| (risk difference):",
    signif(max(v$ok_lim_diff_max, na.rm = TRUE), 3), "\n")
