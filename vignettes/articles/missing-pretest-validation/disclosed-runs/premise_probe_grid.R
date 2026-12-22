# Package probes (not the #142/#143 study): marginal_solomon()'s bootstrap at
# master e97bdc2 on logistic Solomon data with the O5 layout made by hand.
# n = 50 per group; the protocol's block B mechanism (P1 at share .15, S1,
# null) gives the data, and the kept count and the kept outcomes are then
# set (premise_probe_lib.R, make_case()). R = 999 resamples.
#
# Grid A: k = 1, 2, 3, 5, 10, 16 kept participants; outcomes all 0, all 1,
#   mixed (k >= 2) and exactly one event (k >= 3); 3 data sets each.
#   Seeds 1449001-1449063.
# Grid B: the refit's stop for larger kept counts when the data set is not
#   separated: one event (k = 12, 16, 20, 24) and two events (k = 16, 20,
#   24); 4 data sets each. Seeds 1449064-1449091.
#
# Usage: Rscript premise_probe_grid.R <lib> <dir of premise_probe_lib.R> <scratch dir>
args <- commandArgs(TRUE)
source(file.path(args[2], "premise_probe_lib.R"))
premise_setup(args[1])
out_dir <- args[3]
rec_dir <- args[2]

grid_a <- do.call(rbind, lapply(c(1, 2, 3, 5, 10, 16), function(k) {
  pats <- c("all0", "all1", if (k >= 2) "mixed", if (k >= 3) "one1")
  expand.grid(k = k, pattern = pats, rep = 1:3, stringsAsFactors = FALSE)
}))
grid_a <- grid_a[order(grid_a$k, match(grid_a$pattern, c("all0", "all1", "mixed", "one1")), grid_a$rep), ]
grid_a$grid <- "A"
grid_b <- rbind(expand.grid(k = c(12, 16, 20, 24), pattern = "one1", rep = 1:4, stringsAsFactors = FALSE),
                expand.grid(k = c(16, 20, 24), pattern = "two1", rep = 1:4, stringsAsFactors = FALSE))
grid_b <- grid_b[order(grid_b$pattern, grid_b$k, grid_b$rep), ]
grid_b$grid <- "B"
grid <- rbind(grid_a, grid_b)
grid$seed <- 1449000L + seq_len(nrow(grid))
stopifnot(nrow(grid_a) == 63, nrow(grid_b) == 28, max(grid$seed) == 1449091L)

rows <- list(); resamples <- list()
for (g in seq_len(nrow(grid))) {
  s <- grid$seed[g]
  set.seed(s)
  base <- gen_base(50, 0.15)
  d <- make_case(base, grid$k[g], grid$pattern[g])
  p <- probe_one(d, s)
  pr <- p$per_resample
  sep <- pr$sep_m & pr$status != "separated"
  ok_sep <- sep & pr$status == "ok"
  rows[[g]] <- data.frame(
    grid = grid$grid[g], seed = s, k = grid$k[g], pattern = grid$pattern[g], rep = grid$rep[g],
    nC = p$n_cells[["nC"]], nT = p$n_cells[["nT"]], deviance = round(p$deviance, 2),
    kept_main_dist = signif(p$kept_main, 3),
    main_vs_limit_diff = signif(p$main_lim[["diff"]], 3),
    main_vs_limit_logratio = signif(p$main_lim[["logratio"]], 3),
    failures_pkg = p$failures_pkg, failures_rep = p$failures_rep,
    se_match = if (all(is.na(p$se_pkg))) NA else max(abs(p$se_pkg - p$se_rep), na.rm = TRUE) < 1e-12,
    withheld = p$withheld,
    n_ok = sum(pr$status == "ok"), n_rank = sum(pr$status == "rank"),
    n_risk = sum(pr$status == "risk"), n_cellsep = sum(pr$status == "separated"),
    n_maxit = sum(pr$status == "maxit"),
    n_risk_inside = sum(pr$status == "risk" & pr$risk_kind %in% "inside the refit", na.rm = TRUE),
    sep_m = sum(sep), sep_m_ok = sum(ok_sep), sep_m_risk = sum(sep & pr$status == "risk"),
    ok_kept_dist_min = if (any(ok_sep)) signif(min(pr$kept_dist[ok_sep]), 3) else NA,
    ok_kept_dist_med = if (any(ok_sep)) signif(stats::median(pr$kept_dist[ok_sep]), 3) else NA,
    ok_kept_dist_max = if (any(ok_sep)) signif(max(pr$kept_dist[ok_sep]), 3) else NA,
    ok_lim_diff_max = if (any(ok_sep)) signif(max(pr$lim_diff[ok_sep]), 3) else NA,
    ok_lim_logratio_max = if (any(ok_sep)) signif(max(pr$lim_logratio[ok_sep], na.rm = TRUE), 3) else NA,
    sep_iter_med = if (any(sep)) stats::median(pr$iter[sep], na.rm = TRUE) else NA,
    pre_obs_kept = p$pre_obs_kept, maxit_calls = p$n_maxit,
    stringsAsFactors = FALSE)
  pr$seed <- s; pr$k <- grid$k[g]; pr$pattern <- grid$pattern[g]
  pr$start <- if (grid$pattern[g] %in% c("all0", "all1")) "separated data set" else "data set not separated"
  resamples[[g]] <- pr
  stopifnot(p$failures_pkg == p$failures_rep)
  cat(sprintf("%s seed %d k %2d %-5s rep %d: failures %3d (rank %3d, risk %3d, cell %d), sep_m %3d (ok %3d, risk %3d), withheld %s\n",
              grid$grid[g], s, grid$k[g], grid$pattern[g], grid$rep[g], p$failures_pkg,
              rows[[g]]$n_rank, rows[[g]]$n_risk, rows[[g]]$n_cellsep, rows[[g]]$sep_m,
              rows[[g]]$sep_m_ok, rows[[g]]$sep_m_risk, p$withheld))
}
res <- do.call(rbind, rows)
all_pr <- do.call(rbind, resamples)
utils::write.csv(res, file.path(rec_dir, "premise_probe_grid_datasets.csv"), row.names = FALSE)
saveRDS(all_pr, file.path(out_dir, "premise_probe_grid_resamples.rds"))

# The resamples separated in the indicator (at least one kept participant
# drawn, all with one outcome), by how the data set itself stood and by the
# number of kept rows drawn: how many were accepted and how many failed.
sep <- all_pr[all_pr$sep_m & all_pr$status != "separated", ]
sep$k_band <- cut(sep$k_drawn, c(0, 2, 5, 9, 12, 14, 16, 18, 20, 23, 26, 30, 40, 80))
tab <- stats::aggregate(cbind(n = 1, ok = sep$status == "ok", risk = sep$status == "risk",
                              risk_inside = sep$status == "risk" & sep$risk_kind %in% "inside the refit") ~
                          start + k_band, data = sep, FUN = sum)
tab$share_failed <- round(tab$risk / tab$n, 3)
utils::write.csv(tab, file.path(rec_dir, "premise_probe_grid_sepm_by_kdrawn.csv"), row.names = FALSE)
by_k <- stats::aggregate(cbind(n = 1, risk = sep$status == "risk") ~ start + k_drawn, data = sep, FUN = sum)
utils::write.csv(by_k, file.path(rec_dir, "premise_probe_grid_sepm_by_kdrawn_exact.csv"), row.names = FALSE)

cat("\n== Data sets: withheld by k and pattern (grid A and B) ==\n")
print(stats::aggregate(cbind(withheld, failures_pkg) ~ grid + k + pattern, data = res, FUN = function(v) paste(v, collapse = "/")))
cat("\n== Resamples separated in the indicator, by start and kept rows drawn ==\n")
print(tab, row.names = FALSE)
cat("\n== Accepted refits separated in the indicator ==\n")
oks <- sep[sep$status == "ok", ]
cat("count", nrow(oks), "\n")
cat("largest distance of a kept participant's fitted risk from the shared outcome:", signif(max(oks$kept_dist), 3),
    "; smallest:", signif(min(oks$kept_dist), 3), "\n")
cat("largest |package - limiting model|, risk-difference scale:", signif(max(oks$lim_diff), 3),
    "; log risk-ratio scale:", signif(max(oks$lim_logratio, na.rm = TRUE), 3), "\n")
cat("iterations, accepted, by start:\n"); print(table(oks$start, oks$iter))
cat("\n== Failed refits separated in the indicator ==\n")
rk <- sep[sep$status == "risk", ]
cat("count", nrow(rk), "; failed inside the refit (no fitted values):", sum(rk$risk_kind %in% "inside the refit"), "\n")
cat("iterations, failed by the 1e-8 check, by start:\n"); print(table(rk$start, rk$iter, useNA = "ifany"))
cat("\n== Agreement of the replication with the package ==\n")
cat("failures equal in all", nrow(res), "data sets:", all(res$failures_pkg == res$failures_rep), "\n")
cat("bootstrap SEs equal (where defined):", all(res$se_match, na.rm = TRUE), "in", sum(!is.na(res$se_match)), "data sets\n")
cat("kept participants' centered pretest is 0 in every data set:", all(res$pre_obs_kept < 1e-12), "\n")
cat("maxit calls:", sum(res$maxit_calls), "\n")
cat("\n== Main estimates of separated data sets against the limiting model ==\n")
sepd <- res[res$pattern %in% c("all0", "all1"), ]
cat("largest kept fitted-risk distance from the shared outcome in the main fit:", signif(max(sepd$kept_main_dist), 3), "\n")
cat("largest |estimate - limit|: risk difference", signif(max(sepd$main_vs_limit_diff), 3),
    "; log risk ratio", signif(max(sepd$main_vs_limit_logratio), 3), "\n")
