# The disclosed checks of the #57 protocol

The protocol of the confirmatory study of `fit_solomon_mmrm()` (issue #57) names every check of the function that was run while it was written, and says that the scripts and outputs go here. This folder holds those that are kept. None of them is part of the study or evidence under its rules, and `tools/check-validation-scripts.R` does not run them: it skips this folder.

## Kept

- `pretest-center-check-553ca52.R` and `.csv`: the check on the branch `fix/135-pretest-center` at 553ca52, October 9, 2026 (fourth amendment, change 6). That branch is not on GitHub. Its design C and the designs F1 and F2 of its addendum fit `fit_solomon_mmrm()` with missing posttests (seeds `13500000 + 100000 * s + r`, s = 31 to 36, 54, and 55). The pretest effects there are at that branch's only center, the mean of every observed pretest, which is not the center that the study judges. The files are those of the branch, renamed.
- `pretest-center-check-145.R` and `.csv`: copies of `tools/pretest-center-check.R` and `.csv` as merged in PR #145. Part 5 fits `fit_solomon_mmrm()` at two occasions (1,500 per group, 40 data sets per scenario, `set.seed(1354)`). It was run twice on October 31, 2026, with the same results.
- `pretest-effect-se-check.R` and `.csv`: copies of `tools/pretest-effect-se-check.R` and `.csv` (issue #104). Their MMRM rows (60 per group, complete data, 1,000 replications, seeds 700001 to 701000) are the third amendment's "MMRM rows". One line differs from the file in `tools/`: line 9 gave the path of a private working folder, which is now the script's third argument.

No other code, number, or output was changed.

## Not recovered

The scripts below ran in temporary folders that no longer exist. The project's records were searched for them on December 24, 2026, by their seeds and by the commit they used. What the protocol says about each is all that is known. They were not written or run again, because a new run would add a look at the function that the protocol does not name.

- The third amendment's checks of October 9, 2026: the formula checks on three data sets of 4,000 per group (seeds 5711701 to 5711703); the checks on one data set of 12 per group, complete and with dropout (5711711 and 5711712); the checks made during its review (5719901 to 5719904) and its revision (5712101, 5712111, and 5712121). None simulated a rejection rate, a coverage, or a bias.
- The observation of October 9, 2026 (4,000 replications at 0e139b6), which repeats design F1 of the check above with other seeds. Its results are in its comment on issue #57.
- The reviewer's run of a design like F2 (2,000 replications), named in the addendum of the check above.
- The check behind the caution of the decision record on issue #135, whose script the fourth amendment already calls lost.
