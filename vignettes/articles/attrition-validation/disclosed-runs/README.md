# The scripts behind the #143 protocol

These are the scripts behind the numbers of the protocol posted on issue #143, with the outputs they wrote. The protocol names them in its References and says that they go into the repository with the study's pull request. They are copies from the project's records. One line was edited, to remove the path of a private working folder:

- `timing143.R`, line 4: the folder that held the package's source, in the call of `pkgload::load_all()`, is now the script's argument.

No other code, number, or output was changed.

They are not part of the study, and `tools/check-validation-scripts.R` does not run them: it skips this folder. Only `timing143.R` draws random numbers and uses the package. It loads the package at `70022ef` from a `git archive` copy of its source, uses seeds 1439001 to 1439004, and records times only. Its data generator is a shorter one than the protocol's, with the same loss at random and by baseline. No script computes a rejection rate, a bias, or a coverage from simulated data.

The files, each `.R` with its `.out`:

- `popvalues143`: the shift s, the retention rate, and the completers' baseline variance; the predicted biases of every mechanism; the slopes and I of M6 and M7; the completers' risks and the true values of part D; the loss at occasion 2 of part C; and the expected ratio of the standard error of I-fixed to the SD of I-hat, by integration.
- `d6coverage143`: the expected coverage of I-fixed and what rule D6 would then conclude, by integration and exact binomial calculation.
- `partC143`: the terms of the shared covariance in the targets of part C at occasion 2, by integration over a grid.
- `rules143`: what the rules can detect at each number of replications, by exact binomial and normal calculation.
- `timing143`: the timing runs of November 9, 2026.
- `answers143`: what the maintainer's answers of November 15, 2026, change: rule D7's thresholds, the bound on a false stop when the targets are checked against data, and the projection of the run's time.

The study's own scripts compute the targets again with their own code. `attrition-simulation-tests.R` compares them with the protocol's closed forms, and `attrition-simulation.R` compares them, before any task of a run, with the posted numbers and with data.
