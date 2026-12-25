# The study of pretested participants without a pretest (issue #142)

The scripts and results behind the article "Missing pretests: validating the
default" (`../missing-pretest-validation.Rmd`). The protocol and its three
amendments are on [issue #142](https://github.com/JUhalt/solomonR/issues/142).

**Read `deviations.csv` with the results.** It has two departures of the run
from the protocol's text (1 and 2), an expectation of the protocol that did
not hold (3), and a pattern that no rule catches (4), with the values that the
text gives beside those of the run. No verdict changes. The run's files and
its two scripts are left as they were: `run-information.csv` records the
scripts' SHA-256 (line ends as LF).

| File | What it holds |
|---|---|
| `missing-pretest-simulation.R`, `missing-pretest-summarize.R` | The study's scripts, as run |
| `missing-pretest-simulation-tests.R`, `missing-pretest-summarize-tests.R` | Their unit tests |
| `run-pins.csv` | The software the run had to use |
| `performance.csv.gz` | Every scenario, method, center, contrast, and measure, with its Monte Carlo standard error (359,720 rows) |
| `decisions.csv` | Every test, with its statistic, p-value, threshold, and verdict; the decision rules; and the patterns |
| `agreement.csv` | The agreement checks 1 to 7, by scenario, and the preflight |
| `failures.csv` | Replications by status; data sets with exactly one kept participant, or whose kept participants share an outcome; warnings by class |
| `scenarios.csv` | The 472 scenarios |
| `deviations.csv`, `missing-pretest-deviations.R` | The departures and the other two points above, and the script that makes the file |
| `run-information.csv`, `software.csv`, `preflight.csv`, `completeness.csv`, `replay.csv`, `logs/`, `timing/` | The harness's records of the run (`tools/sim/README.md`) |
| `manifest.csv` | The SHA-256 of each of the 4,720 task files, which are archived outside the repository |
| `timing/gate/` | The timing gate of December 23, 2026: its log, times, projection, and records, apart from the run's |
| `disclosed-runs/` | What was run before the protocol was posted, with its own README |

`performance.csv.gz` is the run's `performance.csv` (47 MB) compressed with
gzip, and nothing else. Its uncompressed SHA-256 is
`2802f4d799dec2f766befa547d511edcaef68a649b6e7352aef37f38de702a33`. In R:

```r
performance <- read.csv(gzfile("performance.csv.gz"))
```

The run's `summary.rds` is not here. It holds six of these tables (agreement,
decisions, failures, performance, run information, and scenarios) as R
objects.
