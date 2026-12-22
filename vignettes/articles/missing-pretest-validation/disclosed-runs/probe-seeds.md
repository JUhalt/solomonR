# Seeds of the package probes for #142's separation premise

These probes are not the #142/#143 study. They test what `marginal_solomon()` does at master `e97bdc2`. Their block is 1449001 to 1449199. No seed outside it was used. In grids A to D and the debug run, each seed is used twice in one probe: by `set.seed()` before the data are drawn, and as `marginal_solomon(seed = )` for the bootstrap. In grids E and F, one seed starts one stream for many probes (see their rows).

| Seeds | Script | What |
|---|---|---|
| 1449001–1449063 | `premise_probe_grid.R`, grid A | 63 data sets: k = 1, 2, 3, 5, 10, 16 kept participants; outcomes all 0, all 1, mixed (k ≥ 2), one event (k ≥ 3); 3 data sets each, in the order of the script's grid. |
| 1449064–1449091 | `premise_probe_grid.R`, grid B | 28 data sets: one event at k = 12, 16, 20, 24 and two events at k = 16, 20, 24; 4 data sets each. |
| 1449092–1449131 | `premise_probe_strata.R`, grid C | 40 data sets as drawn at share .33 (P1, S1, null), kept participants with both outcomes, the rarer one held by exactly 1, at least 3 kept. |
| 1449132–1449161 | `premise_probe_strata.R`, grid C | 30 data sets likewise, the rarer outcome held by exactly 2. |
| 1449162–1449176 | `premise_probe_strata.R`, grid D | 15 data sets at share .15, the rarer outcome held by exactly 1, at least 3 kept. |
| 1449177–1449186 | `premise_probe_strata.R`, grid D | 10 data sets at share .15, the rarer outcome held by exactly 2. |
| 1449187 | `premise_probe_strata2.R`, grid E | One stream: 60 data sets at share .15 with the rarer outcome held by exactly 1 (at least 3 kept), then 40 held by exactly 2. Each bootstrap draws from the same stream (`seed = NULL`). |
| 1449188 | `premise_probe_strata2.R`, grid E | One stream: 40 data sets at share .33, rarer outcome held by exactly 1, then 40 by exactly 2. |
| 1449189 | `premise_probe_strata2.R`, grid F | One stream: 40 data sets at share .33 with the rarer outcome held by 3 or more, then 30 at share .15. |
| 1449190 | `premise_probe_debug.R` | A test of the probe code on one data set (k = 3, all 0). |
| 1449171 (reused) | `premise_probe_diag_1449171.R` | A rerun of one data set of grid D, with its own seed, so the same data and resamples, to find which row fails the 1e-8 check. No new random numbers. |
| 1449001, 1449004, 1449007, 1449010, 1449016, 1449019, 1449028, 1449031, 1449040, 1449043, 1449052, 1449055, 1449068, 1449072, 1449076 (reused) | `premise_probe_failed_values.R` | Reruns of 15 data sets of grids A and B with their own seeds, so the same data and resamples, to compare the refits that fail by the 1e-8 check with the limiting model. No new random numbers. |

In grids C and D each seed draws data sets until one falls in its stratum. 200,000 uniforms are discarded after `set.seed()` first, so that the data's random numbers do not overlap the bootstrap's, which start at the beginning of the same seed's stream. Grids A and B did not do this: there, the first few resamples' indices reuse the uniforms that drew the data. That affects at most the first 10 or so of 999 resamples.

Seeds 1449191–1449199 were not used by these probes.

**Added by the independent final check of the premise revision (November 15, 2026).** The checker's own probe code (`finalcheck_probe.R` beside this file, written apart from `premise_probe_lib.R`; outputs `finalcheck_probe_<seed>.csv` and `_output.txt`), at master `e97bdc2` from a fresh `git archive` export installed in a private library, not the #142/#143 study. Each seed starts one stream with `set.seed()`; the stream draws data sets as drawn (P1, S1, null, n = 50) until each wanted kind is found, and each bootstrap draws from the same stream (`marginal_solomon(seed = NULL)`).

| Seeds | Script | What |
|---|---|---|
| 1449191 | `finalcheck_probe.R`, share .15 | One stream, 339 data sets drawn, 11 probed: 4 whose kept participants all share an outcome (k = 4, 7, 7, 8), k = 2 with one outcome, k = 1, k = 2 with both outcomes, 3 with the rarer outcome held by 1 (k = 3, 7, 8) and 1 held by 2 (k = 5). |
| 1449192 | `finalcheck_probe.R`, share .33 | One stream, 158 data sets drawn, 5 probed: 2 sharing (k = 6, 11), 2 with the rarer outcome held by 1 (k = 16, 21) and 1 held by 2 (k = 9). |

Seeds 1449193–1449199 were not used.
