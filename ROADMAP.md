# solomonR Roadmap

`solomonR` aims to provide a comprehensive R ecosystem for the Solomon
four-group design: preserving its methodological history, supporting
teaching and replication, and providing defensible modern analysis,
visualization, design-planning, and reporting tools.

Sources cited in this roadmap are listed in APA Style (7th ed.) on the
[References](https://juhalt.github.io/solomonR/articles/references.html)
page of the package site.

The roadmap distinguishes historically important methods from
contemporary recommendations and from new extensions introduced by
`solomonR`.

The primary audience is graduate students (Master’s and doctoral) and
applied researchers who need to plan, analyze, interpret, and report a
Solomon four-group study. Every procedure should be traceable to
published methodology or clearly labeled as a `solomonR`-specific
extension.

**Distribution:** releases are published on
[R-universe](https://juhalt.r-universe.dev/solomonR). CRAN submission is
planned for v1.0.0.

------------------------------------------------------------------------

## Guiding principles

1.  **Preserve the history**
    - Reproduce the major historical approaches faithfully.
    - Identify which procedures are historical rather than currently
      recommended.
    - Preserve methodological debates, including the Walton Braver &
      Braver / Sawilowsky et al. meta-analytic controversy.
2.  **Teach the design**
    - Make the logic of the Solomon four-group design visible.
    - Provide readable summaries, decision pathways, diagrams, and
      worked examples.
    - Explain what each analysis estimates and why.
3.  **Support modern inference**
    - Prefer clearly defined estimands and unified models.
    - Support robust and randomization-based inference.
    - Add Solomon-specific maximum-likelihood modeling.
4.  **Extend the design**
    - Support latent-variable SEM, clustered/longitudinal designs,
      generalized outcomes, and other modern extensions where justified.
5.  **Validate before expanding**
    - New methods require mathematical or simulation-based tests.
    - Package checks should remain clean.
    - Historical fidelity and statistical correctness take priority over
      feature count.

------------------------------------------------------------------------

# Release plan

## v0.2.0 - Core Solomon toolkit (completed)

**Status:** Released August 30, 2026

**Goal:** First public, usable release.

### Modern observed-variable analysis

Unified GLM

HC3 robust inference

CR2 cluster-robust covariance option

Treatment effect among pretested participants

Treatment effect among unpretested participants

Pretest x Treatment sensitization contrast

Equal-weighted average treatment effect

Known-estimand unit tests

### Randomization / permutation inference

Stratified treatment-label permutation

Studentized permutation statistic

Finite-Monte-Carlo p-value correction

Permutation distribution plot

Unit tests

### Historical / teaching analysis

Reconstruct full historical Solomon Test A-I workflow

Test A: Pretest x Treatment

Tests B/C: Simple-effect follow-ups

Test D: Treatment main effect

Test E: ANCOVA

Test F: Gain-score analysis

Test G: Repeated-measures alternative

Test H: Posttest-only comparison

Test I: Stouffer meta-analytic combination

Clearly label historically proposed vs currently recommended procedures

Correct directional Stouffer implementation

Document later Type I error critiques

### Diagnostics and effect sizes

Brown-Forsythe checks

ANCOVA slope-homogeneity check

Cell normality summaries

Hedges g for posttest-only comparison

Correct / rename Wald-derived R-squared effect size Broader
confidence-interval consistency was deferred to v0.3; see
[\#8](https://github.com/JUhalt/solomonR/issues/8).

### SEM

Observed mean-structure SEM

Latent POST SEM

Optional latent PRE -\> POST model in pretested groups

Measurement-invariance options

Add SEM unit tests Expanded method-positioning documentation was
deferred to v0.3; see
[\#9](https://github.com/JUhalt/solomonR/issues/9).

### Package quality

testthat infrastructure

pkgdown infrastructure

bundled demo data

print / summary methods

`R CMD check`: 0 errors, 0 warnings, 0 notes

Public GitHub repository

GitHub release

Public pkgdown site

Installation instructions

R-universe distribution

------------------------------------------------------------------------

## v0.3.0 - Modern Solomon methods (completed)

**Status:** Released September 15, 2026 — [v0.3.0
milestone](https://github.com/JUhalt/solomonR/milestone/1).

**Goal:** Make solomonR a modern analysis toolkit rather than only an
implementation of historical workflows.

Already delivered in v0.2.0:
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md).
Simulation validation and a small-sample inference option are added in
v0.3.0 ([\#10](https://github.com/JUhalt/solomonR/issues/10),
[\#22](https://github.com/JUhalt/solomonR/issues/22)). -
Solomon-specific maximum-likelihood regression - Based on van
Engelenburg (1999) - Structural pretest missingness handled explicitly -
Known-result tests plus a pre-specified simulation study (84 scenarios,
2,000 replications each).

Sensitization equivalence testing —
[\#4](https://github.com/JUhalt/solomonR/issues/4)

- CI-based / TOST-style inference
- User-specified smallest effect size of interest
- Distinguish “no significant sensitization” from evidence of negligible
  sensitization

[`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
— [\#5](https://github.com/JUhalt/solomonR/issues/5)

- Verify all four cells
- Inspect group sizes
- Validate coding
- Detect expected structural pretest missingness
- Detect unexpected missingness
- Identify sparse / empty cells

[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
— [\#6](https://github.com/JUhalt/solomonR/issues/6)

- Distinguish structural from incidental missingness
- Prevent inappropriate imputation of deliberately absent pretests

[`compare_solomon_methods()`](https://juhalt.github.io/solomonR/reference/compare_solomon_methods.md)
— [\#7](https://github.com/JUhalt/solomonR/issues/7)

- Side-by-side classic, GLM, ML, permutation, and SEM results
- Explicitly identify differing estimands

Add confidence intervals consistently across release-defining effect
summaries, with literature-based reference distributions and an HC3
default — [\#8](https://github.com/JUhalt/solomonR/issues/8).

Expand documentation distinguishing established Solomon methodology,
contemporary recommendations, and solomonR-specific extensions —
[\#9](https://github.com/JUhalt/solomonR/issues/9).

Broaden ML simulation validation —
[\#10](https://github.com/JUhalt/solomonR/issues/10). Point estimates
validated; default Wald intervals too narrow in small samples (extended
for \#22).

Small-sample inference option for
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
with a warning below 40 participants per cell —
[\#22](https://github.com/JUhalt/solomonR/issues/22). Calibrated at
every cell size studied. It later became the default, and the warning
was removed — [\#115](https://github.com/JUhalt/solomonR/issues/115).

Reconcile release documentation, licensing and distribution —
[\#12](https://github.com/JUhalt/solomonR/issues/12). Released September
15, 2026; R-universe serves 0.3.0 under GPL-3.

### Correctness (September 2026 review)

Satterthwaite small-sample tests for CR2 contrasts —
[\#14](https://github.com/JUhalt/solomonR/issues/14).

Refuse individual-level permutation of clustered fits —
[\#15](https://github.com/JUhalt/solomonR/issues/15).

Identify the latent Solomon mean structure —
[\#16](https://github.com/JUhalt/solomonR/issues/16).

Interim
[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
safeguards (experimental warning, corrected simulator details); the
validated rebuild remains in v0.4.0 —
[\#18](https://github.com/JUhalt/solomonR/issues/18).

### Documentation for the intended audience

Getting-started guide for graduate students and applied researchers,
moved forward from v0.6.0 —
[\#17](https://github.com/JUhalt/solomonR/issues/17).

Documented primary teaching data set `solomon_example`, with
`solomon_demo` kept as a second example —
[\#21](https://github.com/JUhalt/solomonR/issues/21).

------------------------------------------------------------------------

## v0.4.0 - Design planning and visualization (completed)

**Status:** Released September 25, 2026 — [v0.4.0
milestone](https://github.com/JUhalt/solomonR/milestone/2).

**Goal:** Make the design easy to understand visually and useful before
data collection begins.

### Visualization

[`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
— [\#25](https://github.com/JUhalt/solomonR/issues/25)

- Solomon four-group design schematic
- Optional cell N / means

[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
— [\#26](https://github.com/JUhalt/solomonR/issues/26)

- Treatment x Pretest interaction visualization
- Direct graphical representation of sensitization

[`plot_solomon_effects()`](https://juhalt.github.io/solomonR/reference/plot_solomon_effects.md)
— [\#27](https://github.com/JUhalt/solomonR/issues/27)

- Forest plot of ATE, simple treatment effects, and sensitization

[`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
— [\#28](https://github.com/JUhalt/solomonR/issues/28)

- Pre/post trajectories for pretested groups

[`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md)
— [\#29](https://github.com/JUhalt/solomonR/issues/29)

- Historical decision tree
- Optionally highlight the path taken by a fitted dataset

[`plot_power_solomon()`](https://juhalt.github.io/solomonR/reference/plot_power_solomon.md)
— [\#30](https://github.com/JUhalt/solomonR/issues/30)

- Power curves / surfaces across N, effect size, rho, and sensitization

### Design planning

Rebuild and validate
[`power_solomon()`](https://juhalt.github.io/solomonR/reference/power_solomon.md)
— [\#18](https://github.com/JUhalt/solomonR/issues/18)

- Corrected data-generating mechanism, with rejection rates and Monte
  Carlo standard errors per estimand
- Validation protocol and amendment posted on the issue before
  implementation
- 126 scenarios and 315,000 replications: exact agreement with the
  analytic benchmark for the 2x2 ANOVA interaction, nominal size for
  Test I under the complete null, and no fit failures; GLM rejection
  rates are conservative with small cells, following HC3

[`plan_solomon()`](https://juhalt.github.io/solomonR/reference/plan_solomon.md)
— [\#24](https://github.com/JUhalt/solomonR/issues/24)

- Smallest design reaching a target power for each Solomon estimand
- Four-cell allocation, including unequal allocation
- Exact analytic search, or simulation of the package’s own GLM test for
  small designs

### Evidence and reporting

Reproducible simulation benchmark reports with Monte Carlo uncertainty —
[\#11](https://github.com/JUhalt/solomonR/issues/11). The “Validation
Evidence” article and its shared `studies.csv` and `benchmarks.csv`
tables

------------------------------------------------------------------------

## v0.5.0 to v0.8.0: one release

The work for v0.5.0 through v0.8.0, and the stable interface and the
first CRAN-readiness changes planned for v0.9.0, was reviewed as a stack
of pull requests, merged on October 2 and 3, 2026, and released together
as solomonR 0.8.0 on October 3, 2026. Versions 0.5.0, 0.6.0, and 0.7.0
were not released separately. Each item below names its pull requests. A
patch, 0.8.1 (October 4, 2026), fixed wrong contrasts in the SEM
functions with some row orders
([\#119](https://github.com/JUhalt/solomonR/issues/119)). A second
patch, 0.8.2 (October 9, 2026), fixed permutation p-values that were too
small when permutations tie with the observed statistic
([\#131](https://github.com/JUhalt/solomonR/issues/131)).

------------------------------------------------------------------------

## v0.5.0 - Extended outcomes and designs (completed)

**Status:** Released October 3, 2026, in solomonR 0.8.0 — [v0.5.0
milestone](https://github.com/JUhalt/solomonR/milestone/3).

**Goal:** Extend the Solomon estimands beyond continuous outcomes and
two conditions, and make clustered designs safe to analyze.

Verified APA 7 attribution (DOIs, the Walton Braver & Braver correction,
a canonical bibliography page) and roadmap alignment —
[\#42](https://github.com/JUhalt/solomonR/issues/42); merged in [PR
\#59](https://github.com/JUhalt/solomonR/pull/59)

Binary outcomes — [\#43](https://github.com/JUhalt/solomonR/issues/43);
merged in [PR \#61](https://github.com/JUhalt/solomonR/pull/61)

- Risk difference, risk ratio, and odds ratio for each Solomon contrast
- The historical chi-square and Fisher path (El Karkri et al., 2025b)
- Published example: Kvalem et al. (1996)

Count outcomes — [\#44](https://github.com/JUhalt/solomonR/issues/44);
merged in [PR \#63](https://github.com/JUhalt/solomonR/pull/63)

- Robust Poisson models, rate ratios and rate differences, exposure
  offsets
- Negative-binomial option for strongly overdispersed counts —
  [\#62](https://github.com/JUhalt/solomonR/issues/62); merged in [PR
  \#66](https://github.com/JUhalt/solomonR/pull/66)

Solomon N-group designs: more than two conditions —
[\#45](https://github.com/JUhalt/solomonR/issues/45); merged in [PR
\#95](https://github.com/JUhalt/solomonR/pull/95), [PR
\#97](https://github.com/JUhalt/solomonR/pull/97), and [PR
\#98](https://github.com/JUhalt/solomonR/pull/98)

- One model with planned contrasts in place of overlapping four-group
  analyses (Edmonds & Kennedy, 2017; Mai et al., 2020):
  `fit_solomon_glm(control = , contrasts = )`
- Its first simulation study is reported. The analysis is experimental:
  the pre-specified rule for error control was not met for two of the
  omnibus tests that it then computed, with three treatments and 10
  participants per group. A small-sample test (Pustejovsky & Tipton,
  2018. has replaced them, under an amendment posted on \#45; its
        simulation study has not yet run
        ([\#117](https://github.com/JUhalt/solomonR/issues/117))
- Steyn’s (2009) sequence of tests,
  [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md),
  and the `steyn2005` data (Steyn, 2005)
- Steyn (2009) was read in a pre-publication draft, dated March 2, 2009,
  which the author provided. The published article was not available for
  comparison, so
  [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
  follows the draft. It is stable, and its help page lists each choice
  the draft leaves open

Clustered designs

- Detect designs that confound clusters with conditions —
  [\#46](https://github.com/JUhalt/solomonR/issues/46); merged in [PR
  \#60](https://github.com/JUhalt/solomonR/pull/60)
- Cluster-level randomization inference —
  [\#19](https://github.com/JUhalt/solomonR/issues/19); merged in [PR
  \#65](https://github.com/JUhalt/solomonR/pull/65)

[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
for
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
fits — [\#47](https://github.com/JUhalt/solomonR/issues/47); merged in
[PR \#60](https://github.com/JUhalt/solomonR/pull/60)

------------------------------------------------------------------------

## v0.6.0 - Teaching and reporting (completed)

**Status:** Released October 3, 2026, in solomonR 0.8.0 — [v0.6.0
milestone](https://github.com/JUhalt/solomonR/milestone/4).

**Goal:** Organize the package around the path a researcher follows —
decide, plan, analyze, report, synthesize — with historical and
contemporary methods clearly separated at every step.

**Decide**

Article: Should I use a Solomon design? —
[\#48](https://github.com/JUhalt/solomonR/issues/48); merged in [PR
\#76](https://github.com/JUhalt/solomonR/pull/76)

**Plan**

Planning article with literature-based planning values —
[\#49](https://github.com/JUhalt/solomonR/issues/49); merged in [PR
\#69](https://github.com/JUhalt/solomonR/pull/69)

**Analyze**

History article and versioned historical decision flows (1988, 1990,
1995) — [\#50](https://github.com/JUhalt/solomonR/issues/50); merged in
[PR \#67](https://github.com/JUhalt/solomonR/pull/67) and [PR
\#76](https://github.com/JUhalt/solomonR/pull/76)

Replication study of the published error rates of the historical test
sequence: Tests A–H and the flow logic agree for normal data, but the
published Test I rates, and Test A for uniform and gamma data, were not
reproduced — [\#51](https://github.com/JUhalt/solomonR/issues/51);
merged in [PR \#76](https://github.com/JUhalt/solomonR/pull/76)

SEM and latent-variable article, and measurement invariance —
[\#55](https://github.com/JUhalt/solomonR/issues/55); merged in [PR
\#70](https://github.com/JUhalt/solomonR/pull/70) and [PR
\#75](https://github.com/JUhalt/solomonR/pull/75)

**Report**

[`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md):
APA 7 results text with method-specific references —
[\#52](https://github.com/JUhalt/solomonR/issues/52); merged in [PR
\#71](https://github.com/JUhalt/solomonR/pull/71)

**Synthesize**

Reanalysis from summary statistics and meta-analytic effect sizes —
[\#53](https://github.com/JUhalt/solomonR/issues/53); merged in [PR
\#68](https://github.com/JUhalt/solomonR/pull/68)

**Throughout**

Worked examples with published Solomon data —
[\#54](https://github.com/JUhalt/solomonR/issues/54); merged in [PR
\#72](https://github.com/JUhalt/solomonR/pull/72) and [PR
\#86](https://github.com/JUhalt/solomonR/pull/86)

Site and core vignettes organized around the path —
[\#56](https://github.com/JUhalt/solomonR/issues/56); merged in [PR
\#77](https://github.com/JUhalt/solomonR/pull/77)

The earlier v0.6 items are covered as follows: the introductory,
historical, and modern-analysis vignettes and the method-selection guide
by \#56; the planning vignette by \#49; the single worked example by
\#54; the historical timeline and decision tree by \#50; the APA-style
reporting helper by \#52; and the SEM vignette by \#55.

------------------------------------------------------------------------

## v0.7.0 - Longitudinal, quasi-experimental, and clustered extensions (completed)

**Status:** Released October 3, 2026, in solomonR 0.8.0 — [v0.7.0
milestone](https://github.com/JUhalt/solomonR/milestone/6).

Longitudinal Solomon designs: Treatment x Pretest x Time —
[\#57](https://github.com/JUhalt/solomonR/issues/57); merged in [PR
\#94](https://github.com/JUhalt/solomonR/pull/94) and [PR
\#99](https://github.com/JUhalt/solomonR/pull/99). Its simulation study
is reported; the function stays experimental because the pre-specified
rule for the default degrees of freedom was not met

- A worked example reproduces the published analyses of Jordaan (2014),
  a Solomon study with three posttest occasions, from its group
  statistics (`jordaan2014`).
- The protocol, its two amendments, and the sources read are on the
  issue.

Quasi-experimental Solomon designs, with the loss of causal warrant made
explicit — [\#58](https://github.com/JUhalt/solomonR/issues/58); merged
in [PR \#73](https://github.com/JUhalt/solomonR/pull/73)

Marginal risk and rate contrasts for clustered Solomon designs —
[\#64](https://github.com/JUhalt/solomonR/issues/64); merged in [PR
\#74](https://github.com/JUhalt/solomonR/pull/74)

------------------------------------------------------------------------

## v0.8.0 - Methodological feature freeze (completed)

**Status:** Released October 3, 2026, in solomonR 0.8.0 — [v0.8.0
milestone](https://github.com/JUhalt/solomonR/milestone/7).

**Goal:** Complete the historical record from Solomon (1949) onward, the
teaching toolkit, and the research workflow for new studies; audit
coverage of the published methodology; and freeze the analyses intended
for the v1.0 paper.

**History**

Solomon’s (1949) original analysis and data —
[\#78](https://github.com/JUhalt/solomonR/issues/78); merged in [PR
\#87](https://github.com/JUhalt/solomonR/pull/87)

**Teaching**

Simulated data with known effects and classroom exercises —
[\#79](https://github.com/JUhalt/solomonR/issues/79); merged in [PR
\#88](https://github.com/JUhalt/solomonR/pull/88)

**Coverage**

Literature coverage audit before the feature freeze —
[\#80](https://github.com/JUhalt/solomonR/issues/80); merged in [PR
\#89](https://github.com/JUhalt/solomonR/pull/89)

- Every source identified in the audit has been read, Steyn (2009) in a
  pre-publication draft that the author provided. The further sources
  that Steyn (2009) names were then read where a copy could be obtained
  ([\#96](https://github.com/JUhalt/solomonR/issues/96)).

**Research workflow**

Analysis plan and study template for new Solomon studies —
[\#81](https://github.com/JUhalt/solomonR/issues/81); merged in [PR
\#93](https://github.com/JUhalt/solomonR/pull/93)

Sensitivity analysis for missing posttests —
[\#82](https://github.com/JUhalt/solomonR/issues/82); merged in [PR
\#92](https://github.com/JUhalt/solomonR/pull/92) and [PR
\#97](https://github.com/JUhalt/solomonR/pull/97). Its simulation study
is reported; the functions stay experimental because the pre-specified
rule for validation was not met

At the freeze, the simulation conditions, the worked example, and the
validation of every primary estimand and inferential procedure are
final, and drafting of the companion manuscript begins.

------------------------------------------------------------------------

## v0.9.0 - Release candidate

**Status:** Active development — [v0.9.0
milestone](https://github.com/JUhalt/solomonR/milestone/8).

0.9.0 is the release candidate. It is released on R-universe only, after
every open item under “Audit before the release” below, the robustness
study ([\#116](https://github.com/JUhalt/solomonR/issues/116)), the
validation runs of
[\#117](https://github.com/JUhalt/solomonR/issues/117), and
[\#84](https://github.com/JUhalt/solomonR/issues/84), so that v1.0.0
changes no default and no result. Those issues are on the v0.9.0
milestone.

Stable public API: consistent argument names and lifecycle labels —
[\#83](https://github.com/JUhalt/solomonR/issues/83); merged in [PR
\#91](https://github.com/JUhalt/solomonR/pull/91)

- `y_post` and `y_pre` everywhere, `fit` for fitted models, one order
  for the planning arguments, an optional `data` argument, one posttest
  plot
  ([`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)),
  and a lifecycle badge on every function. Former names still work, with
  a warning, through v1.x, when the arguments that follow a former
  argument name are also named.

CRAN pre-submission readiness —
[\#84](https://github.com/JUhalt/solomonR/issues/84)

- Examples for every exported function and the CRAN form of the
  package’s references were released in 0.8.0 ([PR
  \#90](https://github.com/JUhalt/solomonR/pull/90), [PR
  \#98](https://github.com/JUhalt/solomonR/pull/98)).
- broom and dplyr leave Imports, with every result unchanged ([PR
  \#153](https://github.com/JUhalt/solomonR/pull/153)).
- Nothing is submitted without the maintainer’s sign-off.

The validation studies run on GitHub-hosted runners, under each
protocol’s platform amendment posted before its run — harness merged in
[PR \#149](https://github.com/JUhalt/solomonR/pull/149)
([\#116](https://github.com/JUhalt/solomonR/issues/116),
[\#117](https://github.com/JUhalt/solomonR/issues/117))

Complete reproducible simulations, and manuscript tables and figures.

A public preprint when appropriate.

------------------------------------------------------------------------

# v1.0.0 - Stable comprehensive release

**Milestone:** [v1.0.0](https://github.com/JUhalt/solomonR/milestone/5).
Distribution remains R-universe until this release.

v1.0.0 is the release in which `solomonR` captures the published
methodology for the Solomon four-group design to date: its history,
contemporary analysis, extensions, planning, and reporting, each traced
to its source. The release, and any CRAN submission, wait for the
maintainer’s sign-off
([\#85](https://github.com/JUhalt/solomonR/issues/85)).

Requirements, with their status:

Stable public API —
[\#83](https://github.com/JUhalt/solomonR/issues/83); merged in [PR
\#91](https://github.com/JUhalt/solomonR/pull/91)

Historical workflow checked against published results —
[\#51](https://github.com/JUhalt/solomonR/issues/51), merged in [PR
\#76](https://github.com/JUhalt/solomonR/pull/76);
[\#109](https://github.com/JUhalt/solomonR/issues/109), merged in [PR
\#126](https://github.com/JUhalt/solomonR/pull/126)

- The computations reproduce. Tests A, D, E, H, and I and the 1988 path
  reproduce the worked example of Walton Braver and Braver (1988,
  p. 153; `waltonbraver1988`). Tests E and H reproduce the
  counterexample of Sawilowsky and Markman (1988, ERIC ED316556), and
  Test A from its summary statistics matches Braver and Walton Braver
  (1990, p. 322).
- The Monte Carlo rates reproduce only in part. The published Type I
  error tables were not reproduced as a whole (the Test I rates, and
  Test A for uniform and gamma data), so the flows are not described as
  validated; see “Historical Tests: Replicating the Published Error
  Rates”.

GLM and ML estimands validated

Satterthwaite inference by default in
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
since the package’s validation found the former Wald default liberal in
small samples — [\#115](https://github.com/JUhalt/solomonR/issues/115)

Randomization inference validated, including cluster-level designs —
[\#19](https://github.com/JUhalt/solomonR/issues/19); merged in [PR
\#65](https://github.com/JUhalt/solomonR/pull/65)

Power and sample-size planning validated

Core visualizations complete

SEM pathway documented and tested —
[\#55](https://github.com/JUhalt/solomonR/issues/55); merged in [PR
\#75](https://github.com/JUhalt/solomonR/pull/75)

Published Solomon methodology covered (v0.5.0–v0.8.0), checked source by
source in the coverage article —
[\#80](https://github.com/JUhalt/solomonR/issues/80)

The further sources that Steyn (2009) names, read and added where they
bear on the design —
[\#96](https://github.com/JUhalt/solomonR/issues/96); merged in [PR
\#102](https://github.com/JUhalt/solomonR/pull/102) and [PR
\#103](https://github.com/JUhalt/solomonR/pull/103)

- Kerlinger’s textbook and Steyn’s (2001) thesis are recorded in the
  coverage article as named but not read.

Strong automated test suite

Clean R CMD check

Cross-platform CI checks (Windows, macOS, and Ubuntu release, oldrel,
and devel)

Public documentation website

CRAN-ready package —
[\#84](https://github.com/JUhalt/solomonR/issues/84)

Reproducible manuscript examples and simulations

Companion methodological/software manuscript

Release archived, and CRAN submission after sign-off —
[\#85](https://github.com/JUhalt/solomonR/issues/85)

Publication acceptance is not required before the v1.0 release.

## Audit before the release

On October 3, 2026, the package was audited against the aim above. The
maintainer decided to fix every gap the audit found, to leave no
function experimental at 1.0, and to run a robustness study before the
release is tagged. The open items are on the v0.9.0 milestone, so that
0.9.0 is the release candidate. The items, with their status, and those
found since the audit:

**Estimates and their sources**

The pretest (testing) effect as named contrasts, with the pretest
centered at the pretested participants’ mean —
[\#104](https://github.com/JUhalt/solomonR/issues/104); merged in [PR
\#121](https://github.com/JUhalt/solomonR/pull/121)

The unified model credited to Newman et al. (1990), with Williams and
Newman (1982) — [\#105](https://github.com/JUhalt/solomonR/issues/105);
merged in [PR \#126](https://github.com/JUhalt/solomonR/pull/126)

Dukes et al. (1995) cited as the published latent-variable precedent —
[\#106](https://github.com/JUhalt/solomonR/issues/106); merged in [PR
\#126](https://github.com/JUhalt/solomonR/pull/126)

The worked example of Walton Braver and Braver (1988) bundled and
reproduced — [\#109](https://github.com/JUhalt/solomonR/issues/109);
merged in [PR \#126](https://github.com/JUhalt/solomonR/pull/126)

The pretest center when posttests are missing: the analyzed center stays
the default, for reasons set out in a decision record, and the observed
center is offered and printed beside it —
[\#135](https://github.com/JUhalt/solomonR/issues/135); merged in [PR
\#145](https://github.com/JUhalt/solomonR/pull/145)

Pretested participants without a pretest:
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
keeps them by default in linear, logistic, and Poisson fits, as its
validation study decided, and
[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
and
[`fit_solomon_mi()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mi.md)
still leave them out —
[\#142](https://github.com/JUhalt/solomonR/issues/142)

Pretest × Treatment when attrition differs between the treatment arms —
[\#143](https://github.com/JUhalt/solomonR/issues/143); merged in [PR
\#225](https://github.com/JUhalt/solomonR/pull/225)

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with a covariate far from zero, or on a scale far from 1 —
[\#137](https://github.com/JUhalt/solomonR/issues/137); merged in [PR
\#151](https://github.com/JUhalt/solomonR/pull/151)

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
drops, without saying so, a covariate given as a vector or a matrix —
[\#146](https://github.com/JUhalt/solomonR/issues/146); merged in [PR
\#155](https://github.com/JUhalt/solomonR/pull/155)

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
leaves out a participant with a missing covariate without saying so —
[\#193](https://github.com/JUhalt/solomonR/issues/193); merged in [PR
\#200](https://github.com/JUhalt/solomonR/pull/200)

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
leaves out a participant with a missing exposure without saying so —
[\#206](https://github.com/JUhalt/solomonR/issues/206); merged in [PR
\#208](https://github.com/JUhalt/solomonR/pull/208)

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
and
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
code a factor covariate by the contrasts option in force when they refit
the model, not as the fit coded it —
[\#168](https://github.com/JUhalt/solomonR/issues/168); merged in [PR
\#169](https://github.com/JUhalt/solomonR/pull/169)

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
and
[`plot_sensitization()`](https://juhalt.github.io/solomonR/reference/plot_sensitization.md)
code a character covariate by the collation in force when they run, not
the fit’s — [\#170](https://github.com/JUhalt/solomonR/issues/170);
merged in [PR \#181](https://github.com/JUhalt/solomonR/pull/181)

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
stops when a covariate level occurs only among pretested participants
with a pretest who are outside the model —
[\#171](https://github.com/JUhalt/solomonR/issues/171); merged in [PR
\#178](https://github.com/JUhalt/solomonR/pull/178)

[`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
with an ordered occasion factor —
[\#172](https://github.com/JUhalt/solomonR/issues/172); merged in [PR
\#177](https://github.com/JUhalt/solomonR/pull/177)

A covariate named `pre_obs` in a fit without a pretest, or named
`condition`, taken for the pretest or the condition —
[\#174](https://github.com/JUhalt/solomonR/issues/174); merged in [PR
\#180](https://github.com/JUhalt/solomonR/pull/180)

**Figures and reports**

The interval of the equivalence test drawn in the forest plot —
[\#107](https://github.com/JUhalt/solomonR/issues/107); merged in [PR
\#121](https://github.com/JUhalt/solomonR/pull/121)

Figure text that fits the figure —
[\#108](https://github.com/JUhalt/solomonR/issues/108); merged in [PR
\#123](https://github.com/JUhalt/solomonR/pull/123)

A report for every analysis —
[\#111](https://github.com/JUhalt/solomonR/issues/111); merged in [PR
\#122](https://github.com/JUhalt/solomonR/pull/122)

Latent-variable reports that follow the fit’s own invariance result —
[\#112](https://github.com/JUhalt/solomonR/issues/112); merged in [PR
\#122](https://github.com/JUhalt/solomonR/pull/122)

Contrasts on a link scale named by that scale —
[\#114](https://github.com/JUhalt/solomonR/issues/114); merged in [PR
\#121](https://github.com/JUhalt/solomonR/pull/121)

Reference lists that follow the session’s collation, as `.apa_sort()`
orders with [`order()`](https://rdrr.io/r/base/order.html) —
[\#191](https://github.com/JUhalt/solomonR/issues/191); merged in [PR
\#195](https://github.com/JUhalt/solomonR/pull/195)

Figures that fit the design, built to a decision record: the
participants beside every contrast in one new figure, and the faults of
the other figures corrected —
[\#198](https://github.com/JUhalt/solomonR/issues/198); merged in [PR
\#203](https://github.com/JUhalt/solomonR/pull/203), [PR
\#207](https://github.com/JUhalt/solomonR/pull/207), [PR
\#211](https://github.com/JUhalt/solomonR/pull/211), and [PR
\#217](https://github.com/JUhalt/solomonR/pull/217)

**Inference**

A warning when the difference statistic of the permutation test is used
with unequal arms —
[\#113](https://github.com/JUhalt/solomonR/issues/113); merged in [PR
\#122](https://github.com/JUhalt/solomonR/pull/122)

Satterthwaite inference by default in
[`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md)
— [\#115](https://github.com/JUhalt/solomonR/issues/115); merged in [PR
\#124](https://github.com/JUhalt/solomonR/pull/124)

[`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
without a significance test of the baseline difference after random
assignment (`assignment =`) —
[\#192](https://github.com/JUhalt/solomonR/issues/192); merged in [PR
\#204](https://github.com/JUhalt/solomonR/pull/204)

Permutations tied with the observed statistic counted exactly in
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
— [\#131](https://github.com/JUhalt/solomonR/issues/131); merged in [PR
\#132](https://github.com/JUhalt/solomonR/pull/132), released in 0.8.2

[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md):
ties with a covariate in iterated models, and degenerate labelings —
[\#134](https://github.com/JUhalt/solomonR/issues/134); merged in [PR
\#185](https://github.com/JUhalt/solomonR/pull/185)

[`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md):
a logistic bootstrap that can lose every resample on an ill-conditioned
design, and blames sparse cells; and, in
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
the convergence warning that can come with the error for exactly
collinear covariates, and which fit `model$converged` describes —
[\#154](https://github.com/JUhalt/solomonR/issues/154); merged in [PR
\#165](https://github.com/JUhalt/solomonR/pull/165)

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with HC3 when a participant has leverage 1: an internal error, undefined
or rounding-dependent standard errors, and a refusal for a group of one
without a class —
[\#173](https://github.com/JUhalt/solomonR/issues/173); merged in [PR
\#176](https://github.com/JUhalt/solomonR/pull/176)

[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
with model-based standard errors and a negative-binomial family whose
theta is given: the dispersion is estimated, but the tests are normal —
[\#205](https://github.com/JUhalt/solomonR/issues/205); merged in [PR
\#224](https://github.com/JUhalt/solomonR/pull/224)

Robustness study of the recommended inference, under a protocol posted
before any run — [\#116](https://github.com/JUhalt/solomonR/issues/116)

**Interface**

One output vocabulary across the fitted objects —
[\#110](https://github.com/JUhalt/solomonR/issues/110); merged in [PR
\#141](https://github.com/JUhalt/solomonR/pull/141)

The SEM functions accept only the estimators they can fit and describe —
[\#133](https://github.com/JUhalt/solomonR/issues/133); merged in [PR
\#157](https://github.com/JUhalt/solomonR/pull/157)

No experimental functions: each one implemented to its literature and
held to a validation rule posted in advance —
[\#117](https://github.com/JUhalt/solomonR/issues/117)

**Reproducibility**

The validation scripts rerun against the current package, each with a
smoke mode that a GitHub Actions workflow runs —
[\#140](https://github.com/JUhalt/solomonR/issues/140); merged in [PR
\#144](https://github.com/JUhalt/solomonR/pull/144)

The validation scripts run from a downloaded copy of the repository,
outside a git clone —
[\#152](https://github.com/JUhalt/solomonR/issues/152); merged in [PR
\#156](https://github.com/JUhalt/solomonR/pull/156)

Follow-ups to [\#152](https://github.com/JUhalt/solomonR/issues/152): in
the simulation harness, the validation scripts’ check that the package
copy is the top level of a git repository, due before the robustness
study’s timing run; on the Validation Evidence page, a note on studies
run through the harness, and one on GitHub’s ZIP files if they keep the
commit; and a CI run of one script from a downloaded copy —
[\#162](https://github.com/JUhalt/solomonR/issues/162). The harness
check merged in [PR \#164](https://github.com/JUhalt/solomonR/pull/164);
the note on GitHub’s ZIP files (on November 7, 2026, they kept the
commit) and the CI run merged in [PR
\#167](https://github.com/JUhalt/solomonR/pull/167). Open: the note on
studies run through the harness, when the robustness study joins the
page.

A seeded cluster permutation test in
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md),
and the simulated p-value of
[`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
that change with the session’s collation —
[\#179](https://github.com/JUhalt/solomonR/issues/179); merged in [PR
\#182](https://github.com/JUhalt/solomonR/pull/182)

An empty cluster ID (`""`), which CR2 fits of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
accepted and on which
[`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
then stopped with an internal error —
[\#183](https://github.com/JUhalt/solomonR/issues/183); merged in [PR
\#184](https://github.com/JUhalt/solomonR/pull/184)

# Later / exploratory

These are intentionally outside the initial release path. Proposals
become release commitments only when their scope and acceptance criteria
are agreed in a linked issue and assigned to a milestone.

- Bayesian Solomon modeling —
  [\#118](https://github.com/JUhalt/solomonR/issues/118), on the
  [Post-1.0 milestone](https://github.com/JUhalt/solomonR/milestone/9)
- Precision planning by the a priori procedure (APP), to be built with
  the Bayesian extension —
  [\#147](https://github.com/JUhalt/solomonR/issues/147), on the
  [Post-1.0 milestone](https://github.com/JUhalt/solomonR/milestone/9)
- Rank-based / nonparametric unified methods: aligned-rank or
  permutation approaches only, since rank-transform tests are unsuitable
  for interactions (Sawilowsky, 2000)
- Multivariate outcomes
- Latent change-score Solomon models
- Optimal allocation algorithms
- Shiny teaching / design application
