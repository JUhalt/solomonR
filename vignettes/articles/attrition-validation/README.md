# The study of Pretest x Treatment when treatment changes who drops out (issue #143)

The scripts and results behind the article "Attrition by Treatment Arm:
Validating the Report of Pretest x Treatment" (`../attrition-validation.Rmd`).
The protocol and its two amendments are on
[issue #143](https://github.com/JUhalt/solomonR/issues/143#issuecomment-7054236914).
The run is [51810219367](https://github.com/JUhalt/solomonR/actions/runs/51810219367)
of December 25, 2026: 50 scenarios, 5,000 replications each, with the package
at `8c3e6e622728c9d18365a3e006b185230a45db5d`.

The run's files and its two scripts are left as they were.

| File | What it holds |
|---|---|
| `attrition-simulation.R`, `attrition-summarize.R` | The study's scripts, as run |
| `attrition-simulation-tests.R`, `attrition-summarize-tests.R` | Their unit tests |
| `run-pins.csv` | The software the run had to use |
| `performance.csv` | Every scenario, method, quantity, and measure, with its Monte Carlo standard error (7,732 rows) |
| `decisions.csv` | Every test, with its statistic, p-values, threshold, and verdict; the decision rules D1 to D8; and the patterns |
| `agreement.csv` | The agreement checks 1 to 4, by scenario, and the preflight |
| `failures.csv` | Replications by status, failed fits, and warnings by class |
| `scenarios.csv` | The 50 scenarios |
| `run-information.csv`, `software.csv`, `preflight.csv`, `completeness.csv`, `replay.csv`, `logs/`, `timing/` | The harness's records of the run (`tools/sim/README.md`) |
| `manifest.csv` | The SHA-256 of each of the 1,000 task files, which are not in the repository |
| `timing/gate/` | The timing gate of December 25, 2026 ([run 51802156577](https://github.com/JUhalt/solomonR/actions/runs/51802156577)): its log, times, projection, and records, apart from the run's |
| `disclosed-runs/` | What was run before the protocol was posted, with its own README |

## How to read `decisions.csv`

- **Rule C's statistic** is the share of intervals that miss the population
  bias I. The coverage is 1 minus that share.
- **"Methods."** `MA` is the analysis with the pretest (`y_pre`), `MU` the
  analysis without it. I belongs to `MA`, whose pretest slope it uses.
- **The row of rule D1** reads "agreement check  failed in part " in its
  column `detail`. No agreement check failed. The script writes that text also
  when its list of failed checks is empty. The verdict, "not triggered", and
  the count, 0, are right.

## Checksums

SHA-256, with line ends as LF, as the repository stores the files:

| File | SHA-256 |
|---|---|
| `attrition-simulation.R` | `2140837af53b608a916ac9a2637cd482fef7241fd71dd227b81fda7f0b674c94` |
| `attrition-summarize.R` | `c3a1450da22bd8cd109502ace1592b6d1735aab588a45c5745bb5a5335e7a12a` |
| `performance.csv` | `ea023ffb85c48dcf9ff469b99a92df18e1c16838f1fa0bc3125d378f4fe2a841` |
| `decisions.csv` | `a7da3d1ad690f163308de865d5e109198cb30f44dba8eecc6fb175ba4102d893` |
| `agreement.csv` | `baac561df44ac18a17cef55a0120d0c1e6325d7ae4cd29b289ffc6f54938cc30` |
| `failures.csv` | `12055eb31eff93dc0c1cbd5cddcbd7a4c04cb1d94f49a69b9acbb7f27b740823` |
| `manifest.csv` | `daa3008f794fd1748b645a01290603155ffcc675ba1699e091c428e685bb4cdb` |

The two scripts' checksums are those that `run-information.csv` records. The
run's `summary.rds` is not here. It holds six of these tables (agreement,
decisions, failures, performance, scenarios, and the study's part of the run
information) as R objects.
