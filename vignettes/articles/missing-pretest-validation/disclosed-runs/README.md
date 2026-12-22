# The disclosed runs of the #142 protocol

These are the files that the protocol posted on issue #142 discloses and says go into the study's folder with its pull request ("Replications and compute" and "Disclosed runs"). They are the scripts that ran, with the outputs they wrote, copied from the project's records. They were edited only to remove text that names or points to a private working folder. No code, number, or output was changed. The edits:

- `finalcheck_probe.R`, line 1, a comment: the folder in which the script ran (under the name `fc_probe.R`) was removed.
- `probe-seeds.md`, line 24: the name of the folder that held the private library was removed.
- `premise-measurements.md`, line 24: the folder that held the private library was removed.
- `premise-measurements.md`, line 185: the name of the folder that held the per-resample records was replaced by "a temporary working folder".
- `premise_diag_recheck_check3.R`, line 4, a comment: the name of the folder that held `sep_irls_check3.R` was removed, and "in a temporary working folder" was added after the file's name.

They are not part of the study, and `tools/check-validation-scripts.R` does not run them: it skips this folder. The arithmetic scripts draw no random numbers. The probe scripts that use the package load it at `e97bdc2`, installed in a private library that an argument names (the library's folder, or, for `premise_diag_recheck_check3.R`, the folder that holds it as `lib/`), and those that draw random numbers use the seeds in `probe-seeds.md`. The timing runs load the package at `70022ef` with `pkgload::load_all()` from a `git archive` copy of its source given as an argument, and use the protocol's timing seeds, 1421901 and 1421902.

The files:

- The protocol's arithmetic: `protocol142_arith.R` to `protocol142_arith4.R`, with their outputs.
- The rates of withheld intervals and agreement check 7's redesign: `premise_rates.R` and `premise_check7_redesign.R`, with their outputs.
- The timing runs (seeds 1421901 and 1421902): `timing142.R` and `timing142_output.csv`.
- The independent review of November 15, 2026: `review142_arith.R` and `review142_boot.R`, with their outputs.
- The package probes of November 15, 2026 (seeds 1449001 to 1449190): `premise_probe_lib.R`, `premise_probe_debug.R`, `premise_probe_grid.R`, `premise_probe_failed_values.R`, `premise_probe_diag_1449171.R`, `premise_diag_recheck_check3.R`, `premise_probe_strata.R`, `premise_probe_strata2.R`, and `premise_probe_strata_summary.R`, with their outputs; the write-up `premise-measurements.md`; and the seeds, `probe-seeds.md`.
- The independent check of the corrected text (seeds 1449191 and 1449192): `finalcheck_probe.R`, `finalcheck_rates.R`, and `finalcheck_fd_joint.R`, with their outputs.

Not here: the per-resample records (`premise_probe_grid_resamples.rds` and `premise_probe_strata_resamples.rds`), which were not kept; `sep_irls_check.R` and `sep_irls_check3.R`, the recheck's scripts (`premise-measurements.md` quotes the first, and `premise_diag_recheck_check3.R` builds the second's data again), which are not in the project's records; and the script of the issue's check of 400 data sets, which the protocol says was kept nowhere.
