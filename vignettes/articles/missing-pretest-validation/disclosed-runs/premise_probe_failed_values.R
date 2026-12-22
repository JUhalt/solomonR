# Package probes (not the #142/#143 study): the values of the refits that
# marginal_solomon() fails by its 1e-8 check, against the limiting model.
# Reruns 15 data sets of premise_probe_grid.R with their own seeds (the same
# data and resamples): the separated data sets of grid A, replicate 1 of
# each k and outcome (seeds 1449001, 1449004, 1449007, 1449010, 1449016,
# 1449019, 1449028, 1449031, 1449040, 1449043, 1449052, 1449055), and
# three data sets of grid B with one event (k = 16, 20, 24; seeds 1449068,
# 1449072, 1449076).
#
# Usage: Rscript premise_probe_failed_values.R <lib> <dir of premise_probe_lib.R>
args <- commandArgs(TRUE)
source(file.path(args[2], "premise_probe_lib.R"))
premise_setup(args[1])
runs <- data.frame(
  seed = c(1449001L, 1449004L, 1449007L, 1449010L, 1449016L, 1449019L, 1449028L, 1449031L,
           1449040L, 1449043L, 1449052L, 1449055L, 1449068L, 1449072L, 1449076L),
  k = c(1, 1, 2, 2, 3, 3, 5, 5, 10, 10, 16, 16, 16, 20, 24),
  pattern = c(rep(c("all0", "all1"), 6), "one1", "one1", "one1"),
  stringsAsFactors = FALSE)
out <- list()
for (g in seq_len(nrow(runs))) {
  s <- runs$seed[g]
  set.seed(s)
  base <- gen_base(50, 0.15)
  d <- make_case(base, runs$k[g], runs$pattern[g])
  p <- probe_one(d, s)
  pr <- p$per_resample
  conv <- pr$sep_m & !is.na(pr$lim_diff)
  f <- conv & pr$status == "risk"; a <- conv & pr$status == "ok"
  out[[g]] <- data.frame(
    seed = s, k = runs$k[g], pattern = runs$pattern[g], failures = p$failures_pkg,
    failed_by_check = sum(f),
    failed_dist_min = if (any(f)) signif(min(pr$kept_dist[f]), 3) else NA,
    failed_dist_max = if (any(f)) signif(max(pr$kept_dist[f]), 3) else NA,
    failed_lim_diff_max = if (any(f)) signif(max(pr$lim_diff[f]), 3) else NA,
    failed_lim_logratio_max = if (any(f)) signif(max(pr$lim_logratio[f], na.rm = TRUE), 3) else NA,
    accepted = sum(a),
    accepted_lim_diff_max = if (any(a)) signif(max(pr$lim_diff[a]), 3) else NA,
    accepted_lim_logratio_max = if (any(a)) signif(max(pr$lim_logratio[a], na.rm = TRUE), 3) else NA,
    stringsAsFactors = FALSE)
  stopifnot(p$failures_pkg == p$failures_rep)
}
res <- do.call(rbind, out)
print(res, row.names = FALSE)
cat("\nRefits failed by the 1e-8 check:", sum(res$failed_by_check),
    "; their kept participants' fitted risks lie", signif(min(res$failed_dist_min, na.rm = TRUE), 3), "to",
    signif(max(res$failed_dist_max, na.rm = TRUE), 3), "from the shared outcome\n")
cat("Largest |refit - limiting model| among them: risk difference", signif(max(res$failed_lim_diff_max, na.rm = TRUE), 3),
    "; log risk ratio", signif(max(res$failed_lim_logratio_max, na.rm = TRUE), 3), "\n")
cat("Among the accepted ones:", sum(res$accepted), "; risk difference", signif(max(res$accepted_lim_diff_max, na.rm = TRUE), 3),
    "; log risk ratio", signif(max(res$accepted_lim_logratio_max, na.rm = TRUE), 3), "\n")
