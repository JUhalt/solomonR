# Test of the probe code on one data set. Seed 1449190 (probe-seeds.md).
# Usage: Rscript premise_probe_debug.R <lib> <dir of premise_probe_lib.R>
args <- commandArgs(TRUE)
source(file.path(args[2], "premise_probe_lib.R"))
premise_setup(args[1])
seed <- 1449190L
set.seed(seed)
base <- gen_base(50, 0.15)
d <- make_case(base, 3, "all0")
p <- probe_one(d, seed)
cat("failures package", p$failures_pkg, "replicated", p$failures_rep, "withheld", p$withheld, "\n")
cat("max |SE package - SE replicated|", max(abs(p$se_pkg - p$se_rep), na.rm = TRUE), "\n")
print(table(p$per_resample$status, p$per_resample$sep_m, useNA = "ifany"))
cat("kept main distance to limit", p$kept_main, " main vs limit", p$main_lim, "\n")
cat("pre_obs of kept", p$pre_obs_kept, " maxit", p$n_maxit, " cells", p$n_cells, " deviance", p$deviance, "\n")
pr <- p$per_resample
print(summary(pr$kept_dist[pr$status == "ok" & pr$sep_m]))
print(summary(pr$lim_diff[pr$status == "ok" & pr$sep_m]))
print(table(pr$iter[pr$sep_m], pr$status[pr$sep_m]))
print(head(pr[pr$status == "risk", ], 5))
cat("warnings fit:", p$warn_fit, "\nwarnings mg:", p$warn_mg, "\n")
