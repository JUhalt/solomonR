# Premise measurements: `marginal_solomon()`'s bootstrap under separation of the indicator (#142)

*November 15, 2026. Package probes at master `e97bdc2`. These are not the #142/#143 study. No text was posted, committed or pushed.*

## Why this was measured

The final recheck of `decision-142.md` and `protocol-142.md` said that their separation text rests on a false premise. Its claim: at master, a bootstrap refit whose kept participants all share one outcome usually converges and counts as "ok", and the interval is withheld essentially only when one or two participants are kept. On that basis it put the withheld rate at share .15 (P1, S1, n = 50, null) at P(1 ≤ k ≤ 2) = .051, and called the texts' 28% and 89%, the rationale for the 16 added cells, and check 7's second part wrong.

The recheck tested refits through `.logistic_irls()` alone, each started from a fit whose kept participants had both outcomes. The probes below run `marginal_solomon()` itself, on data sets of every kind.

## The facts, in short

1. **The recheck's premise holds only for data sets whose kept participants have both outcomes.** When every kept participant in the data set has the same outcome, the data set itself is separated in the indicator. Then nearly every bootstrap refit fails as "risk", and the interval is withheld. This held in all 36 such data sets probed, for k = 1, 2, 3, 5, 10 and 16, with outcome 0 and with outcome 1.
2. **The cause is where the refits start.** Each refit starts from the main fit's coefficients (line 1525). In a separated data set, the main fit has already stopped near the limit: its kept participants' fitted risks lie 1e-8 to 5e-7 from their outcome. The refit then needs only 3 to 5 iterations for the other coefficients, and each one moves the kept participants' risk about e times closer to the outcome. It stops below 1e-8, and line 1535 fails it. At least 93% of these refits failed in 34 of the 36 data sets, and at least 62% in every one.
3. **In data sets whose kept participants have both outcomes, separated resamples usually converge and count as "ok", as the recheck said.** They start from a finite indicator coefficient and take 11 to 16 iterations. But the share that fails grows with the number of kept rows drawn: about 1% at 3 to 5, 8% at 6 to 9, 15% at 10 to 12, 44% at 15 to 16, 68% at 19 to 20, and 80% to 96% beyond. It also varies a lot from one data set to another. The 1e-8 check reads the smallest fitted risk, while the deviance rule follows the kept rows' total. When the two arms' kept participants sit at different fitted risks, the lower arm crosses 1e-8 first.
4. **The values are right; the classification is the defect.** Accepted refits that are separated in the indicator equal the limiting model (the kept participants at their shared outcome, the rest fitted without the indicator) within 2.9e-7 on the risk-difference scale and 1.3e-6 on the log risk-ratio scale. The refits failed by the 1e-8 check are just as close: within 2.9e-8 and 2.8e-7. The main estimate of a separated data set is within 9.1e-9 and 3.8e-8. So the code already reaches the decision record's limit; it then discards most of the refits that reach it. The other defect is real too: a resample with no kept participant fails as "rank", in a share of about e^−k of resamples.
5. **The withheld rate at share .15 (P1, S1, n = 50, null) is about .32 (.31 to .37), not .051 and not .89.** Data sets whose kept participants all share an outcome give .290. Two kept with both outcomes give .012. Data sets with three or more kept and both outcomes give .019. The recheck's .051 is P(1 ≤ k ≤ 2), which misses the sharing data sets with k ≥ 3 (.252).
6. **At share .33 it is about .08 (.06 to .11), not .28.** Sharing data sets give .023. The rest comes from data sets with many kept, of whom one or two hold the rarer outcome. Their withheld shares in the probes were .35 (28 of 80) and .16 (11 of 70).
7. **So the 16 added cells answer a real problem, and the texts' conclusion stands on corrected rates.** Without a refit rule, O5 at share .15 would reach the failure tier for missing estimates (320 or more of 5,000 replications) with certainty. At share .33 it would reach it with probability near 1 at the estimate (.06 at the lower end of its interval).
8. **Check 7's second part detects a missing separation half through the sharing data sets.** At share .15 (P1, S1), a missing whole rule shows in a given replication of the check with probability .41, and passes 20 replications with probability 3.1e-5. A missing separation half alone: .36 and 1.2e-4. A missing drop half alone: .086 and .17, because only 5.7% of the check's replications have k ≤ 2. At share .33, a missing rule or separation half passes with probability about 2e-8; a missing drop half cannot show there, and it changes nothing there either.

## How it was measured

- **Package.** `git archive` of `e97bdc2` (PR #180 merged), installed into a private library. `R/solomon_marginal.R` differs from `70022ef` in code only where `.has_pretest_column()` replaces three checks for `"pre_obs"`; the bootstrap is unchanged. Line numbers below are those of `e97bdc2`. At `70022ef` each of them is 4 lower (for example, 1535 was 1531).
- **O5, by hand.** The package does not implement O5 yet. As `decision-142.md`, section 5, specifies the layout, each kept participant (pretested, with a posttest, without a pretest) gets the pretest set to the center, and an indicator column is 1 for them and 0 for everyone else. The center is the mean of the observed pretests among the analyzed pretested participants, so the package's own center does not move, and the kept participants' centered pretest is exactly 0 (checked in every data set). The indicator is passed as a covariate `m`. The package standardizes it. The refits' fitted values are the same in exact arithmetic either way, because Newton's method gives the same fitted values for any invertible recombination of the design's columns.
- **Data.** The protocol's block B mechanism: binary outcome with logit P(Y = 1) = −1.0184 + X, null effects, P1 pretest loss, S1 posttest loss, n = 50 per group. Grids A and B then set the number kept and their outcomes; grids C to F take data sets as drawn, kept until one falls in the stratum wanted.
- **Bootstrap.** `marginal_solomon(fit, scale = c("difference", "ratio"))`, the default: 999 resamples, `pretest_center = "analyzed"`. Every call of `.logistic_irls()` was recorded through `trace()`. The resamples were drawn again from the same seed and matched to the calls. The copy agreed with the package in all 436 data sets on the number of failures. In grids A and B it also gave the same bootstrap standard errors, within 1e-12, in the 61 data sets where they exist.
- **The limiting model.** For a resample whose kept rows all share an outcome: those rows get that outcome as their risk under either treatment; the other rows are fitted without the indicator (`glm.fit`, tolerance 1e-14); the four risks are standardized as the package does.
- **Seeds.** 1449001–1449190, as logged in `probe-seeds.md`. The rates use no random numbers.

## 1. What the code does (`R/solomon_marginal.R` at `e97bdc2`)

- **Before a refit** (lines 1557 and 1587): a resample in which a Solomon cell has only events or only non-events fails as "separated". Separation in the indicator does not trigger this, because the kept participants are only part of their cell.
- **The refit** (`.logistic_irls()`, lines 530–563) starts from the main fit's coefficients `b` (line 1525). It takes full Newton steps and stops when the deviance changes by less than 1e-8 in relative terms (line 556). It fails as "rank" when the weighted design loses rank and the design itself is not of full rank (lines 546–548). That is what happens when a resample draws no kept participant: the indicator column is then constant.
- **After the refit** (line 1535): a refit with any fitted risk within 1e-8 of 0 or 1 fails as "risk", even when it converged.
- **The interval** is withheld when more than 10% of the 999 resamples fail, that is 100 or more (lines 1606–1607).

## 2. The probes by kept count and outcomes (grids A and B)

Failures of 999 resamples, per data set (3 data sets each in grid A, 4 in grid B). "Withheld" counts the data sets whose interval was withheld.

| k | All 0 | All 1 | Mixed (half events) | One event | Two events |
|---|---|---|---|---|---|
| 1 | 999, 999, 896; 3 of 3 | 999, 999, 764; 3 of 3 | – | – | – |
| 2 | 970, 950, 999; 3 of 3 | 999, 956, 944; 3 of 3 | 134, 126, 127; 3 of 3 | – | – |
| 3 | 999 (all three); 3 of 3 | 999 (all three); 3 of 3 | 30, 41, 58; 0 | 49, 56, 37; 0 | – |
| 5 | 999 (all three); 3 of 3 | 999 (all three); 3 of 3 | 6, 8, 10; 0 | 16, 7, 30; 0 | – |
| 10 | 999 (all three); 3 of 3 | 999 (all three); 3 of 3 | 1, 0, 1; 0 | 12, 29, 43; 0 | – |
| 12 | – | – | – | 60, 104, 34, 16; 1 of 4 | – |
| 16 | 999 (all three); 3 of 3 | 999 (all three); 3 of 3 | 0, 1, 0; 0 | 89, 78, 70 (A); 290, 56, 68, 265 (B); 2 of 7 | 47, 63, 58, 78; 0 |
| 20 | – | – | – | 258, 315, 224, 281; 4 of 4 | 114, 121, 98, 99; 2 of 4 |
| 24 | – | – | – | 225, 225, 330, 330; 4 of 4 | 112, 102, 125, 141; 4 of 4 |

- **Sharing data sets.** The "rank" failures were about e^−k of the resamples (351–378 at k = 1, 122–146 at k = 2, 41–59 at k = 3). Nearly all the others failed as "risk".
- **Mixed, k = 2.** Only the "rank" failures (126–134), so the interval was withheld. From k = 3 on, the mixed data sets were not withheld.
- **One or two events among many kept.** The resamples that leave out the event holders are separated. Their failures grow with k, as fact 3 says.

## 3. Why the start matters

**Sharing data sets.** The failed refits stopped after 3 iterations (6,101 refits), 4 (23,069), 5 (2,662) or 6 to 10 (210). The main fit had already put the kept participants 1e-8 to 5e-7 from their outcome (9.7e-9 to 4.7e-7 in the 36 data sets). From there, the few iterations that the other coefficients need push the kept risks below 1e-8. Only at k ≤ 2 did some refits stop above it (514 in all, each at iteration 3).

**Data sets with both outcomes.** A separated resample starts from a finite indicator coefficient. Each step then moves that coefficient by about −1, and the refit stops by the deviance rule after 11 to 16 iterations. The recheck's formula puts the stop at a fitted risk of about 1e-8 × deviance / (3.4 × kept rows), within a factor of e. That is above 1e-8 for up to about 15 kept rows drawn, at the probes' deviances of 123 to 191. The probes show failures well below 15 rows too. A rerun of one data set (seed 1449171: share .15, k = 6) shows why. The row that crossed 1e-8 was a kept participant in the treated arm, at 1.7e-9 to 5.5e-9, while the kept rows' largest distance from the outcome was 2.5e-8 to 7.8e-8. In those refits, the pretested treatment effect at the center was −1.9 to −2.7 on the logit scale (`premise_probe_diag_1449171_output.txt`). The deviance rule follows the sum over the kept rows; the 1e-8 check reads the smallest. Per data set, the failed share of separated refits ranged from 0 to .54 (share .15, one event holder) and from .006 to .95 (share .33).

## 4. The values against the limiting model

| Refits separated in the indicator | Number | Largest \|refit − limit\|, risk difference | Largest, log risk ratio |
|---|---|---|---|
| Accepted, grids A and B | 11,082 | 1.4e-7 | 1.3e-6 |
| Accepted, grids C to F | 62,524 | 2.9e-7 | not recorded |
| Failed by the 1e-8 check (15 reruns) | 11,540 | 2.9e-8 | 2.8e-7 |
| Main estimate, sharing data sets | 36 | 9.1e-9 | 3.8e-8 |

- Accepted refits put the kept participants 1.0e-8 to 4.8e-7 from their outcome; the failed ones 4.4e-12 to 6.0e-8.
- **Answer to the question.** Under separation, an accepted near-limit refit gives the limiting answer: the decision record's rule (kept participants at their outcome, the rest refitted without them), to within about 1e-7 on the risk-difference scale and 1e-6 on the log-ratio scale. That is not a defect. The defect is the line between accepted and failed: line 1535 fails refits that are as close to the same limit, and which ones it fails depends on the start, the number of kept rows drawn and how the kept participants split across the arms. The "rank" failure of a resample with no kept participant is a second defect. The decision record's rule fixes both: its separation half sets these refits to the limit they already approach, and its drop half refits a resample with no kept participant without the indicator.
- Whether a bootstrap built from these limits gives intervals with the right coverage was not measured. That is the study's question (aim A6).
- The first part of check 7 compares the package's estimate with the limit within 1e-6. At `e97bdc2` the main estimate already meets that.

## 5. How often the interval is withheld (`premise_rates.R`)

The data-set distribution is exact: each pretested participant is kept with outcome 1, kept with outcome 0, analyzed with a pretest, or not analyzed, with probabilities integrated over the baseline; each pretested arm of 50 is a multinomial draw. A resample with no kept participant fails with probability ∏ over the arms of (1 − k_arm/n_arm)^n_arm. Each class of data set then gets its withheld probability:

- k = 1, k = 2, and sharing data sets: from the code and these failure rates (the "rank" share and, for sharing data sets, at least 62% of separated refits failing). These are withheld with probability 1 to 4 decimals, except k = 2 with both outcomes, where it is P(Bin(999, ≈ .13) ≥ 100) = .998.
- Data sets with both outcomes and k ≥ 3: by how many hold the rarer outcome (j). Their withheld share comes from the probes of data sets as drawn (grids C to F). For j ≥ 3, at most about 5% of resamples are separated in the indicator, and 0 of 70 data sets were withheld (the largest count was 41).

**P1, S1, n = 50 per group, no effects.**

| Class of data set | Share .15: P(class) | P(withheld \| class) | Share .33: P(class) | P(withheld \| class) |
|---|---|---|---|---|
| k = 0 (O5 is the "drop" fit) | .0018 | 0 | < .0001 | 0 |
| k = 1 | .0120 | 1.000 | < .0001 | 1.000 |
| k = 2, both kept share an outcome | .0261 | 1.000 | < .0001 | 1.000 |
| k = 2, both outcomes | .0125 | .998 | < .0001 | .998 |
| k ≥ 3, all kept share an outcome | .2517 | 1.000 | .0231 | 1.000 |
| k ≥ 3, rarer outcome held by 1 | .3585 | .040 (3 of 75; .008 to .112) | .0888 | .350 (28 of 80; .247 to .465) |
| k ≥ 3, rarer outcome held by 2 | .2268 | .020 (1 of 50; .001 to .106) | .1688 | .157 (11 of 70; .081 to .264) |
| k ≥ 3, rarer outcome held by 3 or more | .1106 | 0 (0 of 30) | .7194 | 0 (0 of 40) |
| **All data sets** | 1 | **.321 (.305 to .367)** | 1 | **.081 (.059 to .109)** |

- The intervals in the last row come from the binomial intervals of the two probed strata (j = 1 and 2).
- Kept per pretested participant: .0610 at share .15 (E[k] = 6.1) and .1596 at share .33 (E[k] = 16.0). These and the class probabilities reproduce the protocol's table: "all kept share an outcome" .29 and .023, "two or fewer have one of the outcomes" .89 and .28.
- Withheld by k at share .15 (classes combined, mixed strata by the cruder model): 1.00 at k = 1, .999 at k = 2, .51 at k = 3, .40 at k = 4, .32 at k = 5, .26 at k = 6, .16 at k = 8, .10 at k = 10. At k ≥ 3, nearly all of it is the sharing data sets.

**Check 7, second part.** Its replications have at least one kept participant and two or fewer with one of the outcomes. The table's classes give how often a defect would show in one of them (O5's failures, less those of a one-outcome cell, 50 or more; the classes probed directly use the probes' counts).

| Defect | Share .15: shows per replication | passes 20 | Share .33: shows per replication | passes 20 |
|---|---|---|---|---|
| Whole rule missing (the package at `e97bdc2`) | .405 | 3.1e-5 | .589 | 1.9e-8 |
| Separation half missing | .364 | 1.2e-4 | .581 | 2.7e-8 |
| Drop half missing | .086 | .17 | .000 | 1 |

- At share .15, the check's replications are .89 of all; 33% of them are sharing data sets and 5.7% have k ≤ 2. At share .33 they are .28 of all; 8% are sharing data sets and none has k ≤ 2.
- A missing drop half can only show where a resample can miss every kept participant, which needs a small k. At share .33 that never happens, so the half also changes nothing there.

**The other cells of block B at n = 50 (null).** Not asked for, and rougher: the part settled by the code is exact, but the mixed strata use the pooled model only.

| Share | Cell | All kept share an outcome (withheld) | Withheld, all data sets (rough) |
|---|---|---|---|
| .15 | P1, no posttest loss | .111 | .246 |
| .15 | MCAR, S1 | .026 | .028 |
| .15 | MCAR, no posttest loss | .010 | .024 |
| .33 | P1, no posttest loss | .002 | .056 |
| .33 | MCAR, S1 | .0002 | .002 |
| .33 | MCAR, no posttest loss | < .0001 | .002 |

## 6. What this means for the statements

This section states facts only. How the texts should change is for the drafter and the maintainer.

**`decision-142.md`, section 5, "The bootstrap's refits, and separation".**

- "counts two kinds of refit as failed": true as far as it goes. The code also fails a resample with a one-outcome cell before any refit ("separated", lines 1557 and 1587), and a refit that does not converge in 25 iterations ("maxit"). No probe met "maxit".
- "With the indicator, both happen often": true. "Rank" takes about e^−k of the resamples. "Risk" takes nearly every resample of a sharing data set, and a share of the separated resamples of other data sets that grows with the kept rows drawn.
- "has no finite estimate for the indicator": true of the maximum-likelihood fit. The refit does not run off, though: it stops near the limit by its deviance rule. Line 1535 then decides whether it counts.
- "withheld in about 28% ... at share .33, and in about 89% at share .15": false. The rates are about .08 (.06 to .11) and .32 (.31 to .37). 28% and 89% are the rates of data sets in which two or fewer kept participants have one of the outcomes. That is not what withholds the interval. What does is mainly a data set whose kept participants all share an outcome (.023 and .29), then k = 2, then some data sets with many kept and one or two holding the rarer outcome.
- The rule itself: both halves answer measured failures. The separation half answers the sharing data sets and the separated resamples that cross 1e-8. The drop half answers the "rank" failures at small k.
- "checks that the refits use this rule by comparing the failed resamples with the reference arm's": true for the separation half and for the whole rule (section 5 above, check 7). Weak for the drop half alone at share .15 (it passes 20 replications with probability .17); not possible at share .33, where the half has no effect.

**`protocol-142.md`, agreement check 7, "Why the second part works".**

- "a resample that leaves out those one or two participants has a separated indicator": true.
- "Then at least about 12% of O5's resamples fail": true when k ≤ 2 (the "rank" failures alone are about 13% or more). False for k ≥ 3 with both outcomes: one event among five kept gave 7 to 30 failures of 999; two events among 16 to 24 kept gave 47 to 141.
- "and all of them when the kept participants share an outcome": true in substance. At least 93% failed in 34 of the 36 such data sets, and at least 62% in every one.
- "A missing rule passes with probability about 2 × 10⁻⁶": the measured values are 3.1e-5 at share .15 and 1.9e-8 at share .33, for 20 replications of the check (P1, S1). Other cells were not computed with the probes.
- The recheck's objection, that counting failures "cannot show whether the rule is used" for the separation half, is false for sharing data sets. Without the half, nearly every resample there fails; with it, none need fail.

**`protocol-142.md`, "Separation in logistic fits", and change 10.**

- "With the indicator that happens often": true.
- "In the second kind of data set, more than 10% of the resamples need the refit rule. Without it, the interval would be withheld there": partly false. The first kind (all kept share an outcome) is withheld every time. The second kind is withheld when k ≤ 2, and otherwise only sometimes: .04 and .02 of such data sets at share .15, .35 and .16 at share .33 (one or two holding the rarer outcome).
- "Why it matters ... about 28% ... O5 would then fail those cells under 'Missing estimates' ... D2 would keep 'drop'": the rate is about 8% at share .33, not 28%. At that rate O5 would still reach the failure tier (320 of 5,000) with probability near 1 at the estimate. At share .15, about 32%, it would reach it surely. So the stated consequence holds, on corrected rates.
- Change 10, "D2 for logistic fits would likely keep 'drop'" without the rule: supported, as above.
- The 16 added cells (share .15, n = 50) are where the sharing data sets are common (.29 under P1 and S1). For block B's 8 cells, the rationale holds. Block C's 8 cells use the delta method only, so the bootstrap's withholding does not apply to them; these probes did not measure them.

**The recheck (`waxxl8gnl.output`, key "142").**

- Root cause: right for separated resamples of data sets with both outcomes and few kept rows drawn. Wrong for sharing data sets, which are the larger source of withheld intervals. Its deterministic refits each started from a fit whose kept participants had both outcomes (`sep_irls_check.R`: "kept participants with both outcomes ... so the MLE exists").
- Its check3 failures at 12 kept rows were a different event: the refit ran off from its start and failed inside `.logistic_irls()` (deviance 167, then 299, then 468, then a non-finite working response; `premise_diag_recheck_check3_output.txt`). That came from its built data, not from the stop rule.
- Item 1: ".051, not .89": the true value is .32. Both .051 and .89 are wrong.
- Item 2: right that "at least about 12%" fails for k ≥ 3; wrong that failure counts cannot show the separation half.
- Item 3: "a withheld rate of about .051 would meet the documented tier but almost never the failure tier": the rate is .32 at share .15, so the failure tier is certain without the rule.

**`#143` texts.** These measurements do not touch the three #143 findings. One fact bears on the pinned-version finding: between `70022ef` and `e97bdc2`, `R/solomon_marginal.R` changes in code only where `.has_pretest_column()` replaces three checks for `"pre_obs"`.

## 7. Limits

- The probes are few: 91 data sets with set outcomes and 345 as drawn. The strata's withheld shares carry the binomial intervals shown.
- O5 is emulated by a covariate. The implementing pull request may name or scale the indicator differently. The refits' path does not change in exact arithmetic, but the rounding can.
- The probe-based rates are for P1, S1 and null effects at n = 50. The other cells use a cruder model for the mixed strata (the pooled failed share by kept rows drawn), which ignores how data sets differ and understates the withheld share; at share .15 and .33 with P1 and S1 it gave .303 and .068 against the probe-based .321 and .081. In the cells without posttest loss its threshold is also too low, because their deviances are larger, so those values are rougher still.
- Resamples with a one-outcome cell ("separated") were left out of the rates. REF has them too, and the probes saw 0 to 5 per 999 in most data sets (up to 42 in one).
- Grids A and B drew the bootstrap from the start of the same seed's stream as the data. That ties at most the first 10 or so resamples to the data's draws. Grids C to F avoided it.

## Files (beside this one)

- `premise_probe_lib.R`: shared code (data, the O5 layout, the probed bootstrap, the limiting model). It gained `make_real()`, the `seed = NULL` mode, and the limit comparison for failed refits after grids A and B ran; none of these changes what those grids report.
- `premise_probe_debug.R`, `premise_probe_debug_output.txt`: a first test (seed 1449190).
- `premise_probe_grid.R`, `premise_probe_grid_output.txt`, `premise_probe_grid_datasets.csv`, `premise_probe_grid_sepm_by_kdrawn.csv`, `premise_probe_grid_sepm_by_kdrawn_exact.csv`: grids A and B.
- `premise_probe_failed_values.R`, `premise_probe_failed_values_output.txt`: the refits failed by the 1e-8 check against the limit.
- `premise_probe_diag_1449171.R`, `premise_probe_diag_1449171_output.txt`: which row crosses 1e-8 in a data set with both outcomes.
- `premise_diag_recheck_check3.R`, `premise_diag_recheck_check3_output.txt`: why the recheck's built refit with 12 kept rows failed (no random numbers).
- `premise_probe_strata.R`, `premise_probe_strata_output.txt`, `premise_probe_strata_datasets.csv`: grids C and D.
- `premise_probe_strata2.R`, `premise_probe_strata2_<seed>_output.txt`, `premise_probe_strata2_<seed>.csv` (seeds 1449187–1449189): grids E and F.
- `premise_probe_strata_summary.R`, `premise_probe_strata_summary_output.txt`: the strata pooled.
- `premise_rates.R`, `premise_rates_output.txt`: the rates and check 7.
- `probe-seeds.md`: the seeds.
- The per-resample records (`premise_probe_grid_resamples.rds`, `premise_probe_strata_resamples.rds`) and the export are in a temporary working folder, which is purged after about two weeks.
