# References and the Solomon Literature

solomonR attributes every procedure it implements to its published
source. The article “Coverage of the Published Methodology” maps each
work on the Solomon design to what the package does with it. This page
is the package’s canonical reference list: each reference in the help
pages and articles is written exactly as it appears here, in APA Style
(7th ed.), with DOIs verified against Crossref.

The first list is the literature on the Solomon design itself, each
entry followed by a note on what the work contributes and where solomonR
uses it. The second list holds the general methods references cited in
the documentation. To cite solomonR, run `citation("solomonR")`, and
cite the methods you used from the lists below.

## The Solomon design literature

Bracht, G. H., & Glass, G. V. (1968). The external validity of
experiments. *American Educational Research Journal, 5*(4), 437–474.
<https://doi.org/10.3102/00028312005004437>

> Lists pretest sensitization, posttest sensitization, and the
> interaction of time of measurement and treatment among the threats to
> external validity (p. 439), and reviews the evidence on pretest
> sensitization (pp. 460–463): the effect is most likely when the
> outcome is a self-report of personality, attitude, or opinion, and the
> evidence for achievement is inconclusive (p. 463). *In solomonR:* the
> history article and the coverage article
> ([\#80](https://github.com/JUhalt/solomonR/issues/80)).

Braver, S. L., & Walton Braver, M. C. (1990). Meta-analysis for Solomon
four-group designs reconsidered: A reply to Sawilowsky and Markman.
*Perceptual and Motor Skills, 71*(1), 321–322.
<https://doi.org/10.2466/pms.1990.71.1.321>

> The authors’ reply to Sawilowsky and Markman (1990a). It amends the
> 1988 decision flow: once Tests A and D are nonsignificant, all tests
> through Test I are carried out. *In solomonR:* the 1990 flow version,
> `fit_solomon_classic(flow = "1990")` and
> `plot_classic_flow(flow = "1990")`
> ([\#50](https://github.com/JUhalt/solomonR/issues/50)).

Campbell, D. T. (1957). Factors relevant to the validity of experiments
in social settings. *Psychological Bulletin, 54*(4), 297–312.
<https://doi.org/10.1037/h0040950>

> Describes the interaction of testing and treatment as a sensitization
> that limits generalization to unpretested populations (p. 302), and
> calls the Solomon design “the new ideal design for social scientists”
> (p. 303). It rejects the gain-score analysis with an inferred pretest,
> which restricts the degrees of freedom and violates independence, and
> recommends a two-by-two analysis of variance of the four posttests,
> with a t test of the unpretested control posttest against the pretests
> for history and maturation (p. 303). *In solomonR:* the first
> statement of Tests A–D and of the history check of
> [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md);
> the history article.

Campbell, D. T., & Stanley, J. C. (1966). *Experimental and
quasi-experimental designs for research*. Rand McNally. (Original work
published 1963)

> Places the Solomon design among the true experimental designs (pp. 13,
> 24), names the interaction of testing and treatment as a threat to
> external validity (p. 18), and recommends a 2 x 2 analysis of posttest
> scores, followed by ANCOVA of the pretested groups when the effects of
> pretesting are negligible (p. 25). Comparing the unpretested control
> posttest with the pretests estimates the combined effect of maturation
> and history (p. 25). Without randomization, a comparison of groups
> measured only after the treatment is a static-group comparison, whose
> groups cannot be certified equivalent (p. 12). The design estimates
> the main effect of testing as well as its interaction with the
> treatment (p. 25). Page numbers refer to the 1966 book. *In solomonR:*
> Tests A–D and the history check of
> [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md);
> [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md);
> the caveat on the unpretested arms of nonrandomized designs in
> [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
> and
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> ([\#58](https://github.com/JUhalt/solomonR/issues/58)); the pretest
> effects of the effects tables
> ([\#104](https://github.com/JUhalt/solomonR/issues/104)).

Dukes, R. L., Ullman, J. B., & Stein, J. A. (1995). An evaluation of
D.A.R.E. (Drug Abuse Resistance Education), using a Solomon four-group
design with latent variables. *Evaluation Review, 19*(4), 409–435.
<https://doi.org/10.1177/0193841X9501900404>

> A Solomon evaluation of a school drug-prevention program, with
> classroom means as the unit of analysis (440 classrooms; pp. 412–413,
> 417). About half the schools received the program, and half the
> classes in program and control schools were randomly assigned to take
> a pretest (p. 412). Four latent outcomes were compared in multisample
> structural equation models, fitted as three two-group comparisons
> rather than one four-group model: the pretested control’s pretest
> against the unpretested control’s posttest, for maturation, and the
> program against the control within the pretested and within the
> unpretested groups (p. 420). Each comparison tested equal factor
> loadings by chi-square difference tests and then compared latent means
> with the indicators’ means held equal, a constraint imposed rather
> than tested (pp. 420–426). The abstract calls the pretest reactive for
> one outcome, resistance to peer pressure (p. 409). The text judges
> this by comparing the two program comparisons, describes a pretesting
> difference unrelated to the program, and reports no test of the
> pretest-by-program interaction (p. 426). *In solomonR:* a published
> precedent for the latent-variable analysis of the design, discussed in
> the SEM article.
> [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
> fits all four groups in one model with an identified latent mean
> structure ([\#16](https://github.com/JUhalt/solomonR/issues/16)), so
> the sensitization contrast has its own test, and
> [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md)
> extends the loading tests to configural, metric, and scalar tests
> across all four groups
> ([\#55](https://github.com/JUhalt/solomonR/issues/55)). The pretest
> main effect the authors describe (p. 426) is estimated as a contrast
> in the effects tables of
> [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md)
> and
> [`fit_solomon_sem_latent()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem_latent.md)
> ([\#110](https://github.com/JUhalt/solomonR/issues/110)). Three
> further elements of the authors’ analyses are planned
> ([\#117](https://github.com/JUhalt/solomonR/issues/117)): a latent
> maturation contrast (pp. 420–422), the latent pretest difference
> between the pretested groups as a baseline check (p. 423; Table 4,
> p. 425), and a standardized latent contrast using the pooled latent
> standard deviation (p. 426).

Edmonds, W. A., & Kennedy, T. D. (2017). *An applied guide to research
designs: Quantitative, qualitative, and mixed methods* (2nd ed.). SAGE
Publications. <https://doi.org/10.4135/9781071802779>

> Chapter 6 (pp. 93–101) describes Solomon four-, six-, and eight-group
> designs with published examples, and treats nonrandomized designs and
> their threats, selection bias above all (pp. 7–8, 94). *In solomonR:*
> [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md),
> the nonrandomized wording and threats paragraph of
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> ([\#58](https://github.com/JUhalt/solomonR/issues/58)), and designs
> with several treatments in `fit_solomon_glm(control = )`
> ([\#45](https://github.com/JUhalt/solomonR/issues/45)).

El Karkri, M., Quesada, A., & Romero-Ariza, M. (2025a). The dual impact
of pretest sensitisation and the cognitive acceleration through science
education programme in the Solomon four-group design. *Brain Sciences,
16*(1), Article 64. <https://doi.org/10.3390/brainsci16010064>

> A recent classroom Solomon study that reports full cell statistics and
> a sensitization effect, with one intact class per condition. *In
> solomonR:* the data set `elkarkri2025a`, the known-result test and
> example of
> [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md),
> the pretest imbalance example of
> [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md)
> ([\#58](https://github.com/JUhalt/solomonR/issues/58)), and an example
> of the class–condition confounding that
> [`validate_solomon()`](https://juhalt.github.io/solomonR/reference/validate_solomon.md)
> detects ([\#46](https://github.com/JUhalt/solomonR/issues/46),
> [\#53](https://github.com/JUhalt/solomonR/issues/53)).

El Karkri, M., Quesada, A., & Romero-Ariza, M. (2025b). Methodological
aspects of the Solomon four-group design: Detecting pre-test
sensitisation and analysing qualitative and quantitative variables in
education research. *Review of Education, 13*(1), Article e70050.
<https://doi.org/10.1002/rev3.70050>

> A methodological guide to detecting pretest sensitization, including
> categorical outcomes. *In solomonR:*
> [`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md),
> the historical categorical path for binary outcomes.

Entwisle, D. R. (1961). Interactive effects of pretesting. *Educational
and Psychological Measurement, 21*(3), 607–620.
<https://doi.org/10.1177/001316446102100307>

> Two fourth-grade training experiments in which pretested and
> unpretested pupils were paired on sex and IQ. They found no overall
> pretest effect but a Pretesting x IQ x Sex interaction (pp. 612–613),
> and suggest that pretest effects depend on participants’
> characteristics (p. 614) and may fade with time (p. 610). *In
> solomonR:* the history article.

French, D. P., Miles, L. M., Elbourne, D., Farmer, A., Gulliford, M.,
Locock, L., Sutton, S., McCambridge, J., & MERIT Collaborative Group.
(2021a). Reducing bias in trials due to reactions to measurement:
Experts produced recommendations informed by evidence. *Journal of
Clinical Epidemiology, 139*, 130–139.
<https://doi.org/10.1016/j.jclinepi.2021.06.028>

> The MERIT recommendations for recognizing and reducing bias from
> measurement reactivity in trials, including when a Solomon design is
> warranted. *In solomonR:* the decision article “Should I Use a Solomon
> Design?” and the history article
> ([\#48](https://github.com/JUhalt/solomonR/issues/48)).

French, D. P., Miles, L. M., Elbourne, D., Farmer, A., Gulliford, M.,
Locock, L., Sutton, S., McCambridge, J., & MERIT Collaborative Group.
(2021b). Reducing bias in trials from reactions to measurement: The
MERIT study including developmental work and expert workshop. *Health
Technology Assessment, 25*(55), 1–72. <https://doi.org/10.3310/hta25550>

> The full MERIT report, with the evidence behind the recommendations
> and a worked Solomon example with a binary outcome. *In solomonR:* the
> measurement items of
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md),
> and the reporting, decision, and history articles
> ([\#48](https://github.com/JUhalt/solomonR/issues/48),
> [\#52](https://github.com/JUhalt/solomonR/issues/52)).

Huck, S. W., & Sandler, H. M. (1973). A note on the Solomon 4-group
design: Appropriate statistical analyses. *The Journal of Experimental
Education, 42*(2), 54–55.
<https://doi.org/10.1080/00220973.1973.11011460>

> Argues that the ANCOVA on the pretested groups remains valid when
> pretesting has a main effect, and that a significant interaction calls
> for a posttest t test on the unpretested groups, whose result
> generalizes to an unpretested population. *In solomonR:* Tests E and H
> of
> [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md).

Jordaan, J. (2014). *The development and evaluation of a life skills
programme for young adult prisoners* \[Doctoral thesis, University of
the Free State\]. KovsieScholar. <https://hdl.handle.net/11660/832>

> A randomized Solomon four-group design with three posttest occasions:
> after a six-month program for young adult male offenders, and 3 and 6
> months later (pp. 86–87, 98). Each occasion was analyzed separately by
> the sequence of Walton Braver and Braver (1988). Of the nine Pretest x
> Treatment interactions on the Coping Strategy Indicator, two were
> significant, one after the program and one 6 months later (Tables
> 7.4–7.19, pp. 113–127). *In solomonR:* the data set `jordaan2014`,
> whose published analyses are reproduced, and the article “Worked
> Example: Repeated Posttests”
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Kvalem, I. L., Sundet, J. M., Rivø, K. I., Eilertsen, D. E., &
Bakketeig, L. S. (1996). The effect of sex education on adolescents’ use
of condoms: Applying the Solomon four-group design. *Health Education
Quarterly, 23*(1), 34–47. <https://doi.org/10.1177/109019819602300103>

> A cluster-randomized school trial in which the intervention appeared
> to work only in combination with the pretest. *In solomonR:* the data
> set `kvalem1996`, the known-result tests of
> [`fisher_solomon()`](https://juhalt.github.io/solomonR/reference/fisher_solomon.md)
> and
> [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md),
> and the unbalanced allocation (30 intervention and 94 control classes)
> in the simulation study of cluster-level
> [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
> ([\#19](https://github.com/JUhalt/solomonR/issues/19)).

Lana, R. E. (1959). Pretest-treatment interaction effects in attitudinal
studies. *Psychological Bulletin, 56*(4), 293–300.
<https://doi.org/10.1037/h0044646>

> An experiment with the Solomon design on attitudes toward vivisection
> that found no pretest-by-treatment interaction (pp. 297–298), and a
> review of attitude studies that had not controlled for one
> (pp. 293–294). *In solomonR:* the data set `lana1959`, whose published
> analysis of variance (Table 3, p. 297)
> [`solomon_from_summary()`](https://juhalt.github.io/solomonR/reference/solomon_from_summary.md)
> reproduces; the history article.

Lana, R. E. (2009). Pretest sensitization. In R. Rosenthal & R. L.
Rosnow, *Artifacts in behavioral research: Robert Rosenthal and Ralph L.
Rosnow’s classic books* (pp. 93–109). Oxford University Press.
<https://doi.org/10.1093/acprof:oso/9780195385540.003.0004> (Original
work published 1969)

> A review of the pretest-sensitization literature to 1969. The
> four-group design is analyzed as a two-by-two analysis of variance of
> the posttests (pp. 99–100). Pretests that involve learning or recall
> did sensitize, in either direction (pp. 101–103). An “overwhelming
> lack” of sensitization was found when the pretest measures existing
> attitudes or opinions (pp. 103–104), a conclusion at odds with Bracht
> and Glass (1968, p. 463). *In solomonR:* the history article and the
> coverage article.

Lessac, M. S., & Solomon, R. L. (1969). Effects of early isolation on
the later adaptive behavior of beagles: A methodological demonstration.
*Developmental Psychology, 1*(1), 14–25.
<https://doi.org/10.1037/h0026778>

> The full report of Lessac’s (1965) dissertation experiment, which
> Solomon and Lessac (1968, p. 149) had summarized as an application of
> the four-group design. One beagle from each of six litters was placed
> in each group; the two isolated groups spent a year in solid-walled
> cages from 12 weeks of age, and one isolated and one control group
> were pretested (pp. 15–16). Analyses of variance of the posttests
> tested isolation, pretesting, and their interaction, and Mann–Whitney
> U tests compared posttests with the pretests of the pretested groups,
> usually combined (pp. 18–22). Because the adult controls matched the
> puppies’ pretests on all but one test, the isolates’ deficits were
> read as a loss of existing abilities, not a failure to develop
> (p. 23). The pretest protected the isolates’ avoidance learning
> (pp. 21–23) but deepened their impairment when the runway’s start box
> was rotated (pp. 19, 24). Steyn and Mynhardt (2008, p. 567) cite it
> for the design. *In solomonR:* the history article
> ([\#96](https://github.com/JUhalt/solomonR/issues/96)).

Mai, N. N., Takahashi, Y., & Oo, M. M. (2020). Testing the effectiveness
of transfer interventions using Solomon four-group designs. *Education
Sciences, 10*(4), Article 92. <https://doi.org/10.3390/educsci10040092>

> A randomized six-group Solomon design (two interventions and a
> control) with published individual-level data. *In solomonR:* the
> `mai2020` data (CC BY 4.0) and the worked-example article, which
> reproduce its Tables 4, 5, and 7; the history/maturation check of
> [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
> which follows its comparisons of O6 with O1 and O3; the six-group
> example of `fit_solomon_glm(control = )` and of the article “Designs
> With Several Treatments”
> ([\#45](https://github.com/JUhalt/solomonR/issues/45)).

McCambridge, J., Butor-Bhavsar, K., Witton, J., & Elbourne, D. (2011).
Can research assessments themselves cause bias in behaviour change
trials? A systematic review of evidence from Solomon 4-group studies.
*PLoS ONE, 6*(10), Article e25223.
<https://doi.org/10.1371/journal.pone.0025223>

> A systematic review of Solomon studies with behavioral outcomes,
> finding too little high-quality evidence to settle whether assessment
> effects bias trials. *In solomonR:* the getting-started guide, the
> planning article, and the decision article.

McCarthy, A. M., & Tucker, M. L. (2002). Encouraging community service
through service learning. *Journal of Management Education, 26*(6),
629–647. <https://doi.org/10.1177/1052562902238322>

> A nonrandomized Solomon eight-group design crossing two interventions
> with pretesting. *In solomonR:* the planned comparisons of
> `fit_solomon_glm(control = , contrasts = )` and the factorial example
> in “Designs With Several Treatments”
> ([\#45](https://github.com/JUhalt/solomonR/issues/45)).

Morris, S. B. (2008). Estimating effect sizes from
pretest-posttest-control group designs. *Organizational Research
Methods, 11*(2), 364–386. <https://doi.org/10.1177/1094428106291059>

> Compares effect sizes for pretest–posttest–control designs and
> recommends the pooled-pretest-SD estimator. *In solomonR:* d_(ppc2)
> and its variance for the pretested pair in
> [`solomon_effect_sizes()`](https://juhalt.github.io/solomonR/reference/solomon_effect_sizes.md),
> tested against the paper’s worked example and theoretical variances
> ([\#53](https://github.com/JUhalt/solomonR/issues/53)).

Newman, I., Benz, C., & Williams, J. D. (1990). Alternatives in
analyzing the Solomon four group design. *Multiple Linear Regression
Viewpoints, 17*(2), 91–103.
<https://ojs.lib.ua.edu/glmj/article/view/125>

> Fits one regression to the posttests of all four groups, with an
> indicator for each group and the pretest as a covariate, coded 0 for
> participants who were not pretested (Table 1, p. 95; equation 7,
> p. 98). The authors call it a pseudo-analysis of covariance (pp. 94,
> 98). Because each group keeps its own mean, the pretest slope is the
> one estimated within the pretested groups, and the unpretested groups’
> means are not adjusted (p. 98). The authors caution against
> adjustments that mechanically treat unpretested participants as having
> a pretest score of zero (p. 98). Treatment, pretesting, and the
> interaction are tested as restrictions on the group coefficients, the
> interaction as b1 = b3 + b2 − b4 (pp. 98–99), against the pooled error
> of all four groups (Table 3, p. 100), and the pretested groups’
> adjusted means are taken at their pooled pretest mean (p. 101). A 2 x
> 2 analysis of variance of the posttests is given for comparison (Table
> 2, p. 97). *In solomonR:* the model of
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
> which reparameterizes equation 7. With `robust = "none"`, the
> package’s known-result test reproduces the paper’s pretest slope
> (.55264, p. 98), its within-groups sum of squares (62.39), and its
> tests of the treatment (F = 21.01) and of the interaction (F = 0.21,
> printed as .22) (Table 3, p. 100)
> ([\#105](https://github.com/JUhalt/solomonR/issues/105)).

Sawilowsky, S. S. (1996, June 23). *Controlling experiment-wise Type I
error of meta-analysis in the Solomon four-group design* \[Paper
presentation\]. First International Conference on Multiple Comparisons,
Tel Aviv, Israel. <https://digitalcommons.wayne.edu/coe_tbf/29/>

> Extends the Type I error evidence on the historical test sequence to
> nonnormal data, reports the 1995 revision that removed Test D (p. 2),
> and proposes alpha allocations to control the error rate (Table 4).
> *In solomonR:* `fit_solomon_classic(flow = "1995")`, the
> `alpha_allocation` option, and the replication study
> ([\#50](https://github.com/JUhalt/solomonR/issues/50),
> [\#51](https://github.com/JUhalt/solomonR/issues/51)).

Sawilowsky, S. S. (2000). Review of the rank transform in designed
experiments. *Perceptual and Motor Skills, 90*(2), 489–497.
<https://doi.org/10.2466/pms.2000.90.2.489>

> Documents the failure of rank-transform tests for interactions. *In
> solomonR:* why the package has no rank-transform test for
> sensitization; its distribution-free option is randomization inference
> ([`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)).

Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
Meta-analysis and the Solomon four-group design. *The Journal of
Experimental Education, 62*(4), 361–376.
<https://doi.org/10.1080/00220973.1994.9944140>

> A Monte Carlo study showing inflated experiment-wise Type I error for
> the meta-analytic test sequence. *In solomonR:* the caution printed
> with Test I, the methods guide, and the replication of its Table 2 in
> “Historical Tests: Replicating the Published Error Rates”
> ([\#51](https://github.com/JUhalt/solomonR/issues/51)).

Sawilowsky, S. S., & Markman, B. S. (1988). *Another look at the power
of meta-analysis in the Solomon four-group design* (ED316556). ERIC.
<https://eric.ed.gov/?id=ED316556>

> A manuscript with the same title as Sawilowsky and Markman (1990a),
> read in place of the published article, which was not available. It
> gives fabricated raw scores for 14 participants per group (Table 2,
> p. 7) for which Test H is significant, t(26) = 2.07, p = .048 (Table
> 5, p. 10), and Test E is not (Table 4, p. 9), and Test I, as the
> authors compute it, is not significant (pp. 3–4). They judge their
> Test I one-tailed (pp. 3–4). The manuscript does not describe how it
> was computed; its z values (1.98 and .08) correspond to halving each
> two-sided p-value without regard to the sign of Test E’s effect, which
> is negative in these data. The error entry of their analysis of
> covariance, 1200.04 (Table 4, p. 9), is a misprint: it is neither the
> error mean square (45.93) nor the error sum of squares (1148.14) of
> their scores. *In solomonR:* the known-result test of
> [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
> which reproduces Tests E and H from the scores, and the worked
> examples in the historical-analysis vignette
> ([\#109](https://github.com/JUhalt/solomonR/issues/109)).

Sawilowsky, S. S., & Markman, B. S. (1990a). Another look at the power
of meta-analysis in the Solomon four-group design. *Perceptual and Motor
Skills, 71*(1), 177–178. <https://doi.org/10.2466/pms.1990.71.1.177>

> A counterexample in which Test I misses an effect that a constituent
> test detects. *In solomonR:* the history article and the
> historical-analysis vignette
> ([\#50](https://github.com/JUhalt/solomonR/issues/50)).

Sawilowsky, S. S., & Markman, B. S. (1990b). Rejoinder to Braver and
Walton Braver. *Perceptual and Motor Skills, 71*(2), 424–426.
<https://doi.org/10.2466/pms.1990.71.2.424>

> Continues the exchange and calls for systematic study of the
> procedure. *In solomonR:* the history article
> ([\#50](https://github.com/JUhalt/solomonR/issues/50)).

Solomon, R. L. (1949). An extension of control group design.
*Psychological Bulletin, 46*(2), 137–150.
<https://doi.org/10.1037/h0062958>

> Introduces the four-group design to separate pretest effects from
> treatment effects, first as a three-group design (pp. 141–145) and
> then, for field studies exposed to outside events, with a fourth group
> (pp. 146–148). *In solomonR:* the design itself; every estimand; the
> rationale of the history/maturation check; his own analysis,
> [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md),
> and his spelling data, `solomon1949`.

Solomon, R. L., & Lessac, M. S. (1968). A control group design for
experimental studies of developmental processes. *Psychological
Bulletin, 70*(3, Pt. 1), 145–150. <https://doi.org/10.1037/h0026147>

> Applies the four-group design to isolation and enrichment studies of
> development. The combined pretest mean of the pretested groups serves
> as the best estimate for the unpretested groups, to judge whether they
> improved or deteriorated, and the design is treated as a two-by-two
> factorial whose interaction is a difference of differences
> (pp. 146–147). *In solomonR:* the inferred pretest of
> [`fit_solomon_1949()`](https://juhalt.github.io/solomonR/reference/fit_solomon_1949.md);
> the mean pretest at which the pretest effects of
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
> [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
> and
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
> compare the pretested and unpretested groups, and the standardization
> of
> [`marginal_solomon()`](https://juhalt.github.io/solomonR/reference/marginal_solomon.md)
> ([\#104](https://github.com/JUhalt/solomonR/issues/104)); the history
> article.

Steyn, R. (2005). *Self-evaluasie en die vorming van
selfdoeltreffendheidspersepsies* \[Self-evaluation and the forming of
self-efficacy perceptions\] \[Doctoral thesis, University of South
Africa\]. Unisa Institutional Repository.
<https://hdl.handle.net/10500/1745>

> The eight-group study that Steyn (2009) describes: three treatments
> and a control, each with and without a pretest, with 1,723 police
> trainees (pp. 103–106). Existing classes were allocated to the eight
> groups, not at random (pp. 105–106). It was analyzed as overlapping
> four-group designs by the sequence of Walton Braver and Braver (1988),
> then by a one-way analysis of variance of the eight posttests with
> Scheffé tests (pp. 151–153), the method of Scheffé (1953); because the
> test is particularly strict, the significance level was set at .05
> (p. 151). The thesis is in Afrikaans; Steyn and Mynhardt (2008) report
> the study in English. *In solomonR:* the data set `steyn2005`, whose
> published analyses of variance and Scheffé tests are reproduced from
> its group statistics; the default post hoc tests of
> [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md).

Steyn, R. (2009). Re-designing the Solomon four-group: Can we improve on
this exemplary model? *Design Principles and Practices: An International
Journal—Annual Review, 3*(1), 383–394.
<https://doi.org/10.18848/1833-1874/CGP/v03i01/37588>

> Extends the four-group design to k interventions, each given with and
> without a pretest, alongside a pretested and an unpretested control
> group: 2(k + 1) groups, six for two interventions and eight for three.
> It sets out a sequence of checks of internal validity (equivalence
> after randomization, history and maturation, the testing effect, the
> pretest-intervention interaction, test-retest reliability and
> instrumentation, regression to the mean, and attrition), followed by
> tests of the interventions’ effects. Edmonds and Kennedy (2017) cite
> it for analyses of four-, six-, and eight-group designs. solomonR
> follows a pre-publication draft of the article, dated March 2, 2009,
> which the author provided (R. Steyn, personal communication, September
> 30, 2026); the published article was not available for comparison. *In
> solomonR:* the design of `fit_solomon_glm(control = )` and
> [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
> ([\#45](https://github.com/JUhalt/solomonR/issues/45)).

Steyn, R., & Mynhardt, J. (2008). Factors that influence the forming of
self-evaluation and self-efficacy perceptions. *South African Journal of
Psychology, 38*(3), 563–573.
<https://doi.org/10.1177/008124630803800310>

> The English report of the eight-group study in Steyn (2005): three
> treatments, each given with and without a pretest, a pretested and an
> unpretested control group, and 1,723 police trainees (pp. 566–567). It
> says that the participants were allocated to the groups at random
> (pp. 566–567) and does not mention the existing classes that the
> thesis describes. Each treatment was analyzed with the two control
> groups by a 2 x 2 analysis of variance of the posttests, through Step
> 2 of the sequence of Walton Braver and Braver (1988), at the .01 level
> (p. 568). No pretest-by-intervention interaction was significant, and
> the pretest main effect of the test-only treatment (p = .033) was
> judged not significant (pp. 568–569). It does not report the eight
> groups’ means or the one-way analysis of the eight posttests. *In
> solomonR:* the English source cited in
> [`?steyn2005`](https://juhalt.github.io/solomonR/reference/steyn2005.md),
> whose group statistics reproduce its 2 x 2 analyses within rounding;
> for the Norms treatment its means and standard deviation follow Table
> 5.45 of the thesis
> ([\#96](https://github.com/JUhalt/solomonR/issues/96)).

van Engelenburg, G. (1999). *Statistical analysis for the Solomon
four-group design* (Research Report 99-06). University of Twente. ERIC.
<https://eric.ed.gov/?id=ED435692>

> Proposes full-information maximum likelihood for the Solomon design,
> treating the absent pretests as structurally missing. *In solomonR:*
> [`fit_solomon_ml()`](https://juhalt.github.io/solomonR/reference/fit_solomon_ml.md),
> whose `inference = "wald"` is the large-sample Wald inference of this
> report. The default is Satterthwaite inference, which was calibrated
> in small samples where the Wald intervals were too narrow
> ([\#115](https://github.com/JUhalt/solomonR/issues/115)).

Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of
the Solomon four-group design: A meta-analytic approach. *Psychological
Bulletin, 104*(1), 150–154.
<https://doi.org/10.1037/0033-2909.104.1.150>

> Proposes the Test A–I decision flow ending in a meta-analytic
> combination of the pretested and unpretested comparisons, with a
> worked example on hypothetical data (Tables 3–5, p. 153). *In
> solomonR:*
> [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md),
> [`plot_classic_flow()`](https://juhalt.github.io/solomonR/reference/plot_classic_flow.md),
> and
> [`stouffer_solomon()`](https://juhalt.github.io/solomonR/reference/stouffer_solomon.md);
> step 4 of
> [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md);
> the data set `waltonbraver1988`, whose worked example the package
> reproduces ([\#109](https://github.com/JUhalt/solomonR/issues/109)).

Williams, J. D., & Newman, I. (1982). Using linear models to
simultaneously analyze a Solomon four group design. *Multiple Linear
Regression Viewpoints, 11*(3), 77–90.
<https://ojs.lib.ua.edu/glmj/article/view/68>

> Answers Campbell and Stanley’s statement that no single statistical
> procedure uses all six sets of observations (quoted on p. 77) with one
> regression on six group indicators: the pretest and posttest scores of
> the pretested groups enter as separate groups, beside the posttests of
> the unpretested groups (pp. 83–84). Person vectors are excluded
> (p. 83), so each participant’s pretest and posttest enter as
> independent scores. Hypotheses are restrictions on the coefficients,
> with the design read as a one-way layout of six groups or as a
> three-way layout of treatment, pretesting, and pretest versus posttest
> with two empty cells (pp. 83–89; Table 4, p. 89). The paper first
> analyzes its example, with five participants per group (Table 1,
> p. 79), in two parts: a t test of the unpretested groups, and an
> analysis of covariance and a repeated-measures analysis of the
> pretested groups (pp. 79–83). The authors credit the idea of a single
> analysis to a 1980 conference paper by Newman, Benz, and Williams
> (pp. 78, 90), and caution that it may prove no more satisfactory than
> analyses that split the data in two (p. 78). The paper was presented
> at the 1982 meeting of the American Educational Research Association
> and, as the journal notes, was not refereed (p. 77). It cites Campbell
> and Stanley’s statement to p. 24 of the 1966 book, where it is on
> p. 25. *In solomonR:* the history article
> ([\#105](https://github.com/JUhalt/solomonR/issues/105)).

Willson, V. L., & Putnam, R. R. (1982). A meta-analysis of pretest
sensitization effects in experimental design. *American Educational
Research Journal, 19*(2), 249–258.
<https://doi.org/10.3102/00028312019002249>

> A meta-analysis of pretest effects and pretest-by-treatment
> interactions. *In solomonR:* the planning values in the article
> “Planning a Solomon Study”
> ([\#49](https://github.com/JUhalt/solomonR/issues/49)).

## Methods references

Albert, A., & Anderson, J. A. (1984). On the existence of maximum
likelihood estimates in logistic regression models. *Biometrika, 71*(1),
1–10. <https://doi.org/10.1093/biomet/71.1.1>

Appelbaum, M., Cooper, H., Kline, R. B., Mayo-Wilson, E., Nezu, A. M., &
Rao, S. M. (2018). Journal article reporting standards for quantitative
research in psychology: The APA Publications and Communications Board
task force report. *American Psychologist, 73*(1), 3–25.
<https://doi.org/10.1037/amp0000191>

> The Journal Article Reporting Standards of the American Psychological
> Association for quantitative research (JARS-Quant). Their table for
> structural equation modeling (Table 7) asks for the software and its
> version, the estimation method, the handling of missing data, the
> basis of identification, global fit statistics, the difference tests
> between models, and the parameters fixed or freed. *In solomonR:* what
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> gives for latent structural equation models and measurement invariance
> tests ([\#112](https://github.com/JUhalt/solomonR/issues/112)).

Arnau, J., Bono, R., Blanca, M. J., & Bendayan, R. (2012). Using the
linear mixed model to analyze nonnormal data distributions in
longitudinal designs. *Behavior Research Methods, 44*(4), 1224–1238.
<https://doi.org/10.3758/s13428-012-0196-y>

> A simulation of the linear mixed model with the Kenward-Roger method
> in designs with three groups, four to eight occasions, and 30 to 42
> participants. The tests held their Type I error rate less often with
> log-normal outcomes than with normal ones, most of all the test of the
> effect of time; outcomes with slight skewness behaved like normal ones
> (pp. 1231–1235). *In solomonR:* the limit that the help page of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
> states for outcomes that are not normal
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Bell, M. L., Kenward, M. G., Fairclough, D. L., & Horton, N. J. (2013).
Differential dropout and bias in randomised controlled trials: When it
matters and when it may not. *BMJ, 346*, Article e8668.
<https://doi.org/10.1136/bmj.e8668>

> Shows that equal dropout rates do not imply unbiased estimates, and
> that unequal rates do not imply bias (p. 1). *In solomonR:* the
> statement that equal loss rates do not show equal selection, in
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
> and
> [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md)
> ([\#143](https://github.com/JUhalt/solomonR/issues/143)).

Bell, R. M., & McCaffrey, D. F. (2002). Bias reduction in standard
errors for linear regression with multi-stage samples. *Survey
Methodology, 28*(2), 169–181.

Bennett, S., Parpia, T., Hayes, R., & Cousens, S. (2002). Methods for
the analysis of incidence rates in cluster randomized trials.
*International Journal of Epidemiology, 31*(4), 839–846.
<https://doi.org/10.1093/ije/31.4.839>

Breheny, P., & Burchett, W. (2017). Visualization of regression models
using visreg. *The R Journal, 9*(2), 56–71.
<https://doi.org/10.32614/RJ-2017-046>

Brown, M. B., & Forsythe, A. B. (1974). Robust tests for the equality of
variances. *Journal of the American Statistical Association, 69*(346),
364–367. <https://doi.org/10.1080/01621459.1974.10482955>

Byrne, B. M., Shavelson, R. J., & Muthén, B. (1989). Testing for the
equivalence of factor covariance and mean structures: The issue of
partial measurement invariance. *Psychological Bulletin, 105*(3),
456–466. <https://doi.org/10.1037/0033-2909.105.3.456>

Calin-Jageman, R. (2026). *esci: Estimation statistics with confidence
intervals* (Version 1.0.10) \[R package\].
<https://doi.org/10.32614/CRAN.package.esci>

Cameron, A. C., & Trivedi, P. K. (2013). *Regression analysis of count
data* (2nd ed.). Cambridge University Press.
<https://doi.org/10.1017/CBO9781139013567>

Campbell, M. K., Piaggio, G., Elbourne, D. R., Altman, D. G., & CONSORT
Group. (2012). Consort 2010 statement: Extension to cluster randomised
trials. *BMJ, 345*, Article e5661. <https://doi.org/10.1136/bmj.e5661>

> Asks reports of cluster randomized trials for the numbers of clusters
> as well as of participants in each group. *In solomonR:* the labels of
> [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
> for data with clusters
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Carpenter, J. R., Bartlett, J. W., Morris, T. P., Wood, A. M.,
Quartagno, M., & Kenward, M. G. (2023). *Multiple imputation and its
application* (2nd ed.). Wiley. <https://doi.org/10.1002/9781119756118>

Carpenter, J. R., & Kenward, M. G. (2007). *Missing data in randomised
controlled trials: A practical guide*. Health Technology Assessment
Methodology Programme.
<https://researchonline.lshtm.ac.uk/id/eprint/4018500>

Carpenter, J. R., & Smuk, M. (2021). Missing data: A statistical
framework for practice. *Biometrical Journal, 63*(5), 915–947.
<https://doi.org/10.1002/bimj.202000196>

Chan, A.-W., Tetzlaff, J. M., Altman, D. G., Laupacis, A., Gøtzsche, P.
C., Krleža-Jerić, K., Hróbjartsson, A., Mann, H., Dickersin, K., Berlin,
J. A., Doré, C. J., Parulekar, W. R., Summerskill, W. S. M., Groves, T.,
Schulz, K. F., Sox, H. C., Rockhold, F. W., Rennie, D., & Moher, D.
(2013). SPIRIT 2013 statement: Defining standard protocol items for
clinical trials. *Annals of Internal Medicine, 158*(3), 200–207.
<https://doi.org/10.7326/0003-4819-158-3-201302050-00583>

Chen, F. F. (2007). Sensitivity of goodness of fit indexes to lack of
measurement invariance. *Structural Equation Modeling: A
Multidisciplinary Journal, 14*(3), 464–504.
<https://doi.org/10.1080/10705510701301834>

Cheung, G. W., & Rensvold, R. B. (2002). Evaluating goodness-of-fit
indexes for testing measurement invariance. *Structural Equation
Modeling: A Multidisciplinary Journal, 9*(2), 233–255.
<https://doi.org/10.1207/S15328007SEM0902_5>

Cro, S., Carpenter, J. R., & Kenward, M. G. (2019). Information-anchored
sensitivity analysis: Theory and application. *Journal of the Royal
Statistical Society Series A: Statistics in Society, 182*(2), 623–645.
<https://doi.org/10.1111/rssa.12423>

Cumming, G., Fidler, F., & Vaux, D. L. (2007). Error bars in
experimental biology. *The Journal of Cell Biology, 177*(1), 7–11.
<https://doi.org/10.1083/jcb.200611141>

> Eight rules of advice on error bars, among them: say what they are and
> give n (Rules 1 and 2), and do not read the change within a group from
> the intervals of its repeated measures (Rule 8). *In solomonR:* the
> captions of the figures of the data, and the sentence of
> [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
> that its intervals are not for the change
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Cumming, G., & Finch, S. (2001). A primer on the understanding, use, and
calculation of confidence intervals that are based on central and
noncentral distributions. *Educational and Psychological Measurement,
61*(4), 532–574. <https://doi.org/10.1177/00131640121971374>

Daniel, R., Zhang, J., & Farewell, D. (2021). Making apples from
oranges: Comparing noncollapsible effect estimators and their standard
errors after adjustment for different covariate sets. *Biometrical
Journal, 63*(3), 528–557. <https://doi.org/10.1002/bimj.201900297>

DiCiccio, C. J., & Romano, J. P. (2017). Robust permutation tests for
correlation and regression coefficients. *Journal of the American
Statistical Association, 112*(519), 1211–1220.
<https://doi.org/10.1080/01621459.2016.1202117>

European Medicines Agency. (2015). *Guideline on adjustment for baseline
covariates in clinical trials* (EMA/CHMP/295050/2013).
<https://www.ema.europa.eu/en/documents/scientific-guideline/guideline-adjustment-baseline-covariates-clinical-trials_en.pdf>

> Asks that adjusted and unadjusted estimates be compared in linear
> models and that strong discrepancies be discussed (sec. 7.5, p. 11).
> *In solomonR:* the unadjusted Pretest x Treatment printed beside the
> adjusted one, and the gap between them, in
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
> ([\#143](https://github.com/JUhalt/solomonR/issues/143)).

Fan, W. (2006). *Robust means modeling: An alternative to hypothesis
testing of mean equality in the between-subjects design under variance
heterogeneity and nonnormality* \[Doctoral dissertation, University of
Maryland, College Park\]. Digital Repository at the University of
Maryland. <https://hdl.handle.net/1903/3786>

> Gives the name robust means modeling to a model of one observed
> variable with a mean and a variance in each group, and tests the
> equality of the means by the model’s chi-square (pp. 15–20). *In
> solomonR:* the four-group model of
> [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
> which tests the Solomon contrasts instead
> ([\#117](https://github.com/JUhalt/solomonR/issues/117)).

Fitzmaurice, G. M., Laird, N. M., & Ware, J. H. (2011). *Applied
longitudinal analysis* (2nd ed.). Wiley.
<https://doi.org/10.1002/9781119513469>

Fox, J., & Weisberg, S. (2018). Visualizing fit and lack of fit in
complex regression models with predictor effect plots and partial
residuals. *Journal of Statistical Software, 87*(9), 1–27.
<https://doi.org/10.18637/jss.v087.i09>

Gail, M. H., Mark, S. D., Carroll, R. J., Green, S. B., & Pee, D.
(1996). On design considerations and randomization-based inference for
community intervention trials. *Statistics in Medicine, 15*(11),
1069–1092.
<https://doi.org/10.1002/(SICI)1097-0258(19960615)15:11%3C1069::AID-SIM220%3E3.0.CO;2-Q>

Gelman, A., & Stern, H. (2006). The difference between “significant” and
“not significant” is not itself statistically significant. *The American
Statistician, 60*(4), 328–331.
<https://doi.org/10.1198/000313006X152649>

Geyer, C. J. (2009). Likelihood inference in exponential families and
directions of recession. *Electronic Journal of Statistics, 3*, 259–289.
<https://doi.org/10.1214/08-EJS349>

> Shows that when the maximum-likelihood estimate does not exist,
> inference can use the limiting model along the directions of
> recession. *In solomonR:* the value
> [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
> gives a permutation with a degenerate cell that the contrast does not
> use ([\#134](https://github.com/JUhalt/solomonR/issues/134)).

GitHub. (n.d.). *Downloading source code archives*. GitHub Docs.
Retrieved November 7, 2026, from
<https://docs.github.com/en/repositories/working-with-files/using-files/downloading-source-code-archives>

Git Project. (n.d.). *git-archive*. Git documentation. Retrieved
November 7, 2026, from <https://git-scm.com/docs/git-archive>

Golub, G. (1965). Numerical methods for solving linear least squares
problems. *Numerische Mathematik, 7*(3), 206–216.
<https://doi.org/10.1007/BF01436075>

Gomez, E. V., Schaalje, G. B., & Fellingham, G. W. (2005). Performance
of the Kenward–Roger method when the covariance structure is selected
using AIC and BIC. *Communications in Statistics - Simulation and
Computation, 34*(2), 377–392. <https://doi.org/10.1081/SAC-200055719>

> A simulation of tests of fixed effects with the Kenward-Roger
> adjustment under 15 covariance structures. When the structure was
> chosen by AIC or BIC, the Type I error rates were always above their
> nominal level, and the criteria seldom chose the true structure. Only
> the abstract was read. *In solomonR:* the caution on the help page of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
> about its fallback structure, which is chosen by AIC
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Gosho, M., & Maruo, K. (2018). Effect of heteroscedasticity between
treatment groups on mixed-effects models for repeated measures.
*Pharmaceutical Statistics, 17*(5), 578–592.
<https://doi.org/10.1002/pst.1872>

> Simulations of the mixed model for repeated measures with one
> unstructured covariance matrix for both treatment groups and the
> Kenward-Roger method. Intervals for the treatment effect covered too
> rarely when the group with more dropout had the larger variance, and
> the estimate was biased as well when the groups’ correlations also
> differed. The covariance estimator of Mancl and DeRouen did better in
> the first case, and a matrix for each group in the second. Only the
> abstract was read. *In solomonR:* the limit, on the help page of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
> that the two arms of a pretest condition share one covariance matrix
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Graham, J. W., Taylor, B. J., Olchowski, A. E., & Cumsille, P. E.
(2006). Planned missing data designs in psychological research.
*Psychological Methods, 11*(4), 323–343.
<https://doi.org/10.1037/1082-989X.11.4.323>

Green, P. J. (1984). Iteratively reweighted least squares for maximum
likelihood estimation, and some robust and resistant alternatives.
*Journal of the Royal Statistical Society: Series B (Methodological),
46*(2), 149–170. <https://doi.org/10.1111/j.2517-6161.1984.tb01288.x>

Groenwold, R. H. H., Moons, K. G. M., & Vandenbroucke, J. P. (2014).
Randomized trials with missing outcome data: How to analyze and what to
report. *Canadian Medical Association Journal, 186*(15), 1153–1157.
<https://doi.org/10.1503/cmaj.131353>

> Recommends reporting the baseline characteristics of the participants
> analyzed in each arm. *In solomonR:* the covariates of
> [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
> by pretest condition
> ([\#135](https://github.com/JUhalt/solomonR/issues/135)).

Groenwold, R. H. H., White, I. R., Donders, A. R. T., Carpenter, J. R.,
Altman, D. G., & Moons, K. G. M. (2012). Missing covariate data in
clinical research: When and when not to use the missing-indicator method
for analysis. *Canadian Medical Association Journal, 184*(11),
1265–1269. <https://doi.org/10.1503/cmaj.110977>

Hayes, A. F., & Cai, L. (2007). Using heteroskedasticity-consistent
standard error estimators in OLS regression: An introduction and
software implementation. *Behavior Research Methods, 39*(4), 709–722.
<https://doi.org/10.3758/BF03192961>

Hayes, R. J., & Moulton, L. H. (2017). *Cluster randomised trials* (2nd
ed.). Chapman and Hall/CRC. <https://doi.org/10.4324/9781315370286>

Hedges, L. V. (1981). Distribution theory for Glass’s estimator of
effect size and related estimators. *Journal of Educational Statistics,
6*(2), 107–128. <https://doi.org/10.3102/10769986006002107>

Heer, J., & Bostock, M. (2010). Crowdsourcing graphical perception:
Using Mechanical Turk to assess visualization design. In *Proceedings of
the SIGCHI Conference on Human Factors in Computing Systems*
(pp. 203–212). Association for Computing Machinery.
<https://doi.org/10.1145/1753326.1753357>

Henry, L., & Wickham, H. (2026). *lifecycle: Manage the life cycle of
your package functions* (Version 1.0.5) \[R package\].
<https://doi.org/10.32614/CRAN.package.lifecycle>

Higham, N. J. (2002). *Accuracy and stability of numerical algorithms*
(2nd ed.). Society for Industrial and Applied Mathematics.
<https://doi.org/10.1137/1.9780898718027>

Ho, J. W., Lian, K. S., Castillo, A. R., Wang, Z., Liao, J. Y., Low, F.,
& Tumkaya, T. (2025). *dabestr: Data analysis using bootstrap-coupled
estimation* (Version 2025.3.15) \[R package\].
<https://doi.org/10.32614/CRAN.package.dabestr>

Holm, S. (1979). A simple sequentially rejective multiple test
procedure. *Scandinavian Journal of Statistics, 6*(2), 65–70.
<https://www.jstor.org/stable/4615733>

> A sequentially rejective form of the Bonferroni test that controls the
> familywise error rate “for any combination of true hypotheses”
> (p. 65); it also describes the classical Bonferroni test. *In
> solomonR:* the default adjustment for families of comparisons in
> designs with several treatments, `fit_solomon_glm(adjust = )`, and the
> post hoc tests of
> [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md)
> ([\#45](https://github.com/JUhalt/solomonR/issues/45)).

Hopewell, S., Chan, A.-W., Collins, G. S., Hróbjartsson, A., Moher, D.,
Schulz, K. F., Tunn, R., Aggarwal, R., Berkwits, M., Berlin, J. A.,
Bhandari, N., Butcher, N. J., Campbell, M. K., Chidebe, R. C. W.,
Elbourne, D., Farmer, A., Fergusson, D. A., Golub, R. M., Goodman, S.
N., . . . Boutron, I. (2025). CONSORT 2025 explanation and elaboration:
Updated guideline for reporting randomised trials. *BMJ, 389*, Article
e081124. <https://doi.org/10.1136/bmj-2024-081124>

> Advises against significance tests of baseline differences in a
> randomized trial (item 25), and asks for the number of participants
> analyzed in each group (item 26). *In solomonR:*
> [`baseline_solomon()`](https://juhalt.github.io/solomonR/reference/baseline_solomon.md),
> whose default, `assignment = "random"`, prints and reports no test
> ([\#192](https://github.com/JUhalt/solomonR/issues/192)); the counts
> of
> [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
> item 7a.

Hu, L.-t., & Bentler, P. M. (1999). Cutoff criteria for fit indexes in
covariance structure analysis: Conventional criteria versus new
alternatives. *Structural Equation Modeling: A Multidisciplinary
Journal, 6*(1), 1–55. <https://doi.org/10.1080/10705519909540118>

> A simulation of factor models, with misspecified factor covariances or
> loadings, that proposed cutoff values for fit indices, among them a
> value close to .08 for the SRMR. Only the abstract was read. *In
> solomonR:* the SRMR of `fit_solomon_sem(equal_var = TRUE)`, a model
> with no factor, is reported without a cutoff
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Imbens, G. W., & Kolesár, M. (2016). Robust standard errors in small
samples: Some practical advice. *The Review of Economics and Statistics,
98*(4), 701–712. <https://doi.org/10.1162/REST_a_00552>

International Conference on Harmonisation of Technical Requirements for
Registration of Pharmaceuticals for Human Use. (1998). *ICH harmonised
tripartite guideline: Statistical principles for clinical trials E9*.
<https://database.ich.org/sites/default/files/E9_Guideline.pdf>

> Advises nominating the unadjusted analysis for primary attention when
> the value of an adjustment is in doubt (sec. 5.7, p. 26). *In
> solomonR:* the plan template’s advice on `sensitization_contrast` in
> [`analysis_plan_solomon()`](https://juhalt.github.io/solomonR/reference/analysis_plan_solomon.md)
> ([\#143](https://github.com/JUhalt/solomonR/issues/143)).

Kayembe, M. T., Jolani, S., Tan, F. E. S., & van Breukelen, G. J. P.
(2020). Imputation of missing covariate in randomized controlled trials
with a continuous outcome: Scoping review and new results.
*Pharmaceutical Statistics, 19*(6), 840–860.
<https://doi.org/10.1002/pst.2041>

Kelley, K. (2007). Confidence intervals for standardized effect sizes:
Theory, application, and implementation. *Journal of Statistical
Software, 20*(8), 1–24. <https://doi.org/10.18637/jss.v020.i08>

Kenny, D. A., Kaniskan, B., & McCoach, D. B. (2015). The performance of
RMSEA in models with small degrees of freedom. *Sociological Methods &
Research, 44*(3), 486–507. <https://doi.org/10.1177/0049124114543236>

> A theoretical analysis and a simulation of correctly specified models
> with few degrees of freedom: when the usual cutoff values were used
> with small samples, the RMSEA too often indicated poor fit. The
> authors recommend not computing the RMSEA for models with few degrees
> of freedom, especially with small samples, and estimating instead the
> parameters that the model leaves out. Only the abstract was read. *In
> solomonR:* the report of `fit_solomon_sem(equal_var = TRUE)`, whose
> model has 3 degrees of freedom, gives no RMSEA
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Kenward, M. G., & Molenberghs, G. (1998). Likelihood based frequentist
inference when data are missing at random. *Statistical Science, 13*(3),
236–247. <https://doi.org/10.1214/ss/1028905886>

> Which parts of likelihood-based inference depend on how the data came
> to be missing. When missingness depends on the observed outcomes, the
> mean and the covariance parameters of the normal model are no longer
> orthogonal (p. 242); the expected information matrix as it is usually
> computed is then biased, and the observed information matrix is
> recommended (pp. 238–239, 247). *In solomonR:* the limit that the help
> page of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
> states for the standard errors of the pretest effects under dropout
> that depends on scores, and the note that the printed fit carries
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Laird, N. M., & Ware, J. H. (1982). Random-effects models for
longitudinal data. *Biometrics, 38*(4), 963–974.
<https://doi.org/10.2307/2529876>

Lakens, D. (2017). Equivalence tests: A practical primer for t tests,
correlations, and meta-analyses. *Social Psychological and Personality
Science, 8*(4), 355–362. <https://doi.org/10.1177/1948550617697177>

Lakens, D., Scheel, A. M., & Isager, P. M. (2018). Equivalence testing
for psychological research: A tutorial. *Advances in Methods and
Practices in Psychological Science, 1*(2), 259–269.
<https://doi.org/10.1177/2515245918770963>

Lee, D. S. (2005). *Training, wages, and sample selection: Estimating
sharp bounds on treatment effects* (NBER Working Paper No. 11721).
National Bureau of Economic Research. <https://doi.org/10.3386/w11721>

> In a randomized experiment with equal selection rates, compares the
> baseline characteristics of the participants observed in the two arms
> as a limited test of selection bias in the difference in means (Remark
> 4, p. 16). *In solomonR:* the covariates of
> [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
> by pretest condition
> ([\#135](https://github.com/JUhalt/solomonR/issues/135)).

Liang, K.-Y., & Zeger, S. L. (1986). Longitudinal data analysis using
generalized linear models. *Biometrika, 73*(1), 13–22.
<https://doi.org/10.1093/biomet/73.1.13>

Lin, W. (2013). Agnostic notes on regression adjustments to experimental
data: Reexamining Freedman’s critique. *The Annals of Applied
Statistics, 7*(1), 295–318. <https://doi.org/10.1214/12-AOAS583>

Little, R. J., D’Agostino, R., Cohen, M. L., Dickersin, K., Emerson, S.
S., Farrar, J. T., Frangakis, C., Hogan, J. W., Molenberghs, G., Murphy,
S. A., Neaton, J. D., Rotnitzky, A., Scharfstein, D., Shih, W. J.,
Siegel, J. P., & Stern, H. (2012). The prevention and treatment of
missing data in clinical trials. *The New England Journal of Medicine,
367*(14), 1355–1360. <https://doi.org/10.1056/NEJMsr1203730>

Little, R. J. A., & Rubin, D. B. (2019). *Statistical analysis with
missing data* (3rd ed.). Wiley. <https://doi.org/10.1002/9781119482260>

Localio, A. R., Margolis, D. J., & Berlin, J. A. (2007). Relative risks
and confidence intervals were easily computed indirectly from
multivariable logistic regression. *Journal of Clinical Epidemiology,
60*(9), 874–882. <https://doi.org/10.1016/j.jclinepi.2006.12.001>

Long, J. S., & Ervin, L. H. (2000). Using heteroscedasticity consistent
standard errors in the linear regression model. *The American
Statistician, 54*(3), 217–224.
<https://doi.org/10.1080/00031305.2000.10474549>

Lüdecke, D. (2018). ggeffects: Tidy data frames of marginal effects from
regression models. *Journal of Open Source Software, 3*(26), Article
772. <https://doi.org/10.21105/joss.00772>

Lundberg, I., Johnson, R., & Stewart, B. M. (2021). What is your
estimand? Defining the target quantity connects statistical evidence to
theory. *American Sociological Review, 86*(3), 532–565.
<https://doi.org/10.1177/00031224211004187>

Lundgard, A., & Satyanarayan, A. (2022). Accessible visualization via
natural language descriptions: A four-level model of semantic content.
*IEEE Transactions on Visualization and Computer Graphics, 28*(1),
1073–1083. <https://doi.org/10.1109/TVCG.2021.3114770>

> In a study with 30 blind and 90 sighted readers, the blind readers
> ranked descriptions of a chart’s statistics and of its trends as the
> most useful. *In solomonR:* the alternative text of the figures of the
> data, which gives every estimate and one sentence on the pattern
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

MacKinnon, J. G., & White, H. (1985). Some heteroskedasticity-consistent
covariance matrix estimators with improved finite sample properties.
*Journal of Econometrics, 29*(3), 305–325.
<https://doi.org/10.1016/0304-4076(85)90158-7>

Mallinckrodt, C. H., Lane, P. W., Schnell, D., Peng, Y., & Mancuso, J.
P. (2008). Recommendations for the primary analysis of continuous
endpoints in longitudinal clinical trials. *Drug Information Journal,
42*(4), 303–319. <https://doi.org/10.1177/009286150804200402>

Marschner, I. C. (2011). glm2: Fitting generalized linear models with
convergence problems. *The R Journal, 3*(2), 12–15.
<https://doi.org/10.32614/RJ-2011-012>

Maruo, K., Ishii, R., Yamaguchi, Y., Doi, M., & Gosho, M. (2020). A note
on the bias of standard errors when orthogonality of mean and variance
parameters is not satisfied in the mixed model for repeated measures
analysis. *Statistics in Medicine, 39*(9), 1264–1274.
<https://doi.org/10.1002/sim.8474>

> Simulations of a trial with two arms of 200 participants, three
> occasions, and dropout that depended on the previous outcome. The
> standard error that takes the mean and covariance parameters to be
> orthogonal, as standard software does, was 3.8% to 5.1% too small with
> 20% of the last outcomes missing and 13.4% to 16.7% too small with
> 40%, when each arm had its own unstructured matrix. With one matrix
> for both arms, where that model was correct, it was between 0.1% too
> large and 1.7% too small (Table 1). Read in the accepted manuscript.
> *In solomonR:* the size and the direction of the limit that the help
> page of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
> states for the pretest effects, which compare groups whose covariance
> matrices are estimated separately
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Mavridis, D., White, I. R., Higgins, J. P. T., Cipriani, A., & Salanti,
G. (2015). Allowing for uncertainty due to missing continuous outcome
data in pairwise and network meta-analysis. *Statistics in Medicine,
34*(5), 721–741. <https://doi.org/10.1002/sim.6365>

> Parameterizes a departure from missing at random by the difference
> between the mean outcome of the participants with a missing outcome
> and that of those observed, in each arm (secs. 1–2). *In solomonR:*
> the delta line of
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md),
> the offset at which the observed pretest center gives the default’s
> pretest effect
> ([\#135](https://github.com/JUhalt/solomonR/issues/135)).

Maydeu-Olivares, A. (2017). Assessing the size of model misfit in
structural equation models. *Psychometrika, 82*(3), 533–558.
<https://doi.org/10.1007/s11336-016-9552-7>

> Treats the standardized residual covariances as standardized effect
> sizes of the misfit of a structural equation model, summarized by the
> SRMR as an overall effect size of the misfit, and gives the
> statistical theory for its confidence intervals and tests of close
> fit. Only the abstract was read. *In solomonR:* the SRMR that
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> and the print give for `fit_solomon_sem(equal_var = TRUE)` is
> described as an overall effect size of the misfit
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Maydeu-Olivares, A., Shi, D., & Rosseel, Y. (2018). Assessing fit in
structural equation models: A Monte-Carlo evaluation of RMSEA versus
SRMR confidence intervals and tests of close fit. *Structural Equation
Modeling: A Multidisciplinary Journal, 25*(3), 389–402.
<https://doi.org/10.1080/10705511.2017.1389611>

> A simulation of confidence intervals and tests of close fit based on
> the RMSEA and on the SRMR, in models with 10 to 60 observed variables;
> those based on the SRMR were generally accurate. In the supplementary
> tables, the sample SRMR, labeled the biased SRMR, lies above the
> population value in every condition, more so in small samples. Only
> the abstract and the supplementary tables were read. *In solomonR:*
> the SRMR that
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> and the print give for `fit_solomon_sem(equal_var = TRUE)` is the
> sample SRMR, which the help page describes with its bias
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Meredith, W. (1993). Measurement invariance, factor analysis and
factorial invariance. *Psychometrika, 58*(4), 525–543.
<https://doi.org/10.1007/BF02294825>

Moher, D., Hopewell, S., Schulz, K. F., Montori, V., Gøtzsche, P. C.,
Devereaux, P. J., Elbourne, D., Egger, M., & Altman, D. G. (2010).
CONSORT 2010 explanation and elaboration: Updated guidelines for
reporting parallel group randomised trials. *BMJ, 340*, Article c869.
<https://doi.org/10.1136/bmj.c869>

Morris, T. P., Walker, A. S., Williamson, E. J., & White, I. R. (2022).
Planning a method for covariate adjustment in individually randomised
trials: A practical guide. *Trials, 23*, Article 328.
<https://doi.org/10.1186/s13063-022-06097-z>

Morris, T. P., White, I. R., & Crowther, M. J. (2019). Using simulation
studies to evaluate statistical methods. *Statistics in Medicine,
38*(11), 2074–2102. <https://doi.org/10.1002/sim.8086>

Murphy, K. R., & Myors, B. (1999). Testing the hypothesis that
treatments have negligible effects: Minimum-effect tests in the general
linear model. *Journal of Applied Psychology, 84*(2), 234–248.
<https://doi.org/10.1037/0021-9010.84.2.234>

National Research Council. (2010). *The prevention and treatment of
missing data in clinical trials*. The National Academies Press.
<https://doi.org/10.17226/12955>

> Recommends that the missing-data assumption be stated in advance and
> that a sensitivity analysis be reported with the main result
> (Recommendation 9, p. 4, and Recommendation 15, p. 106), and gives the
> delta parameterization of departures from missing at random, by arm
> (pp. 88–89). *In solomonR:* the choice of the pretest center and the
> delta line of
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
> ([\#135](https://github.com/JUhalt/solomonR/issues/135)).

Nieuwenhuis, S., Forstmann, B. U., & Wagenmakers, E.-J. (2011).
Erroneous analyses of interactions in neuroscience: A problem of
significance. *Nature Neuroscience, 14*(9), 1105–1107.
<https://doi.org/10.1038/nn.2886>

Nosek, B. A., Ebersole, C. R., DeHaven, A. C., & Mellor, D. T. (2018).
The preregistration revolution. *Proceedings of the National Academy of
Sciences, 115*(11), 2600–2606. <https://doi.org/10.1073/pnas.1708274114>

Okabe, M., & Ito, K. (2008). *Color universal design (CUD): How to make
figures and presentations that are friendly to colorblind people*.
J\*Fly. <https://jfly.uni-koeln.de/color/>

> A set of colors chosen to be told apart by readers with color vision
> deficiencies. *In solomonR:* the colors of the conditions and of the
> curves in the figures
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Ozenne, B., Fisher, P. M., & Budtz-Jørgensen, E. (2020). Small sample
corrections for Wald tests in latent variable models. *Journal of the
Royal Statistical Society Series C: Applied Statistics, 69*(4), 841–861.
<https://doi.org/10.1111/rssc.12414>

> Corrects the variances, the robust standard errors, and the degrees of
> freedom of Wald tests in latent variable models for the size of the
> sample (read in the authors’ preprint,
> <https://arxiv.org/abs/2002.02272>). *In solomonR:* the default
> inference of the ANCOVA mode of
> [`fit_solomon_sem()`](https://juhalt.github.io/solomonR/reference/fit_solomon_sem.md),
> with the corrections applied within each group
> ([\#117](https://github.com/JUhalt/solomonR/issues/117)).

Payton, M. E., Greenstone, M. H., & Schenker, N. (2003). Overlapping
confidence intervals or standard error intervals: What do they mean in
terms of statistical significance? *Journal of Insect Science, 3*,
Article 34. <https://doi.org/10.1093/jis/3.1.34>

> Judging a difference by whether two 95% intervals overlap is a far
> more conservative test than one at the .05 level. *In solomonR:* the
> subtitle of
> [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md),
> which says that its intervals test no contrast
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Peebles, D., & Ali, N. (2015). Expert interpretation of bar and line
graphs: The role of graphicacy in reducing the effect of graph format.
*Frontiers in Psychology, 6*, Article 1673.
<https://doi.org/10.3389/fpsyg.2015.01673>

Phipson, B., & Smyth, G. K. (2010). Permutation p-values should never be
zero: Calculating exact p-values when permutations are randomly drawn.
*Statistical Applications in Genetics and Molecular Biology, 9*(1),
Article 39. <https://doi.org/10.2202/1544-6115.1585>

Pustejovsky, J. E., & Tipton, E. (2018). Small-sample methods for
cluster-robust variance estimation and hypothesis testing in fixed
effects models. *Journal of Business & Economic Statistics, 36*(4),
672–683. <https://doi.org/10.1080/07350015.2016.1247004>

Putnick, D. L., & Bornstein, M. H. (2016). Measurement invariance
conventions and reporting: The state of the art and future directions
for psychological research. *Developmental Review, 41*, 71–90.
<https://doi.org/10.1016/j.dr.2016.06.004>

> A review of the measurement invariance tests in 126 articles published
> over one year (2013–2014). For reporting, it proposes the sample
> sizes, the handling of missing data, the number and sizes of the
> groups, the fit criteria, and a table of the models with their degrees
> of freedom, fit statistics, comparisons, difference tests, and
> decisions. *In solomonR:* the report
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> writes for
> [`invariance_solomon()`](https://juhalt.github.io/solomonR/reference/invariance_solomon.md),
> and the invariance statement of its latent structural equation model
> reports ([\#112](https://github.com/JUhalt/solomonR/issues/112)).

Rajh-Weber, H., Huber, S. E., & Arendasy, M. (2025). A practice-oriented
guide to statistical inference in linear modeling for non-normal or
heteroskedastic error distributions. *Behavior Research Methods,
57*(12), Article 338. <https://doi.org/10.3758/s13428-025-02801-4>

Romano, J. P. (1990). On the behavior of randomization tests without a
group invariance assumption. *Journal of the American Statistical
Association, 85*(411), 686–692.
<https://doi.org/10.1080/01621459.1990.10474928>

> A randomization test is exact when the distribution of the data is
> unchanged by the permutations, as under the sharp null hypothesis.
> Without that group invariance, a permutation test of a difference in
> means keeps its level for the hypothesis of equal means, even
> asymptotically, only when the samples are equal in size or the
> variances are equal. *In solomonR:* the warning of
> `perm_solomon(statistic = "difference")` when treated and control
> participants differ in number within a pretest condition, and the
> wording of
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> for that statistic
> ([\#113](https://github.com/JUhalt/solomonR/issues/113)).

Rosseel, Y. (2012). lavaan: An R package for structural equation
modeling. *Journal of Statistical Software, 48*(2), 1–36.
<https://doi.org/10.18637/jss.v048.i02>

Rubin, D. B. (1976). Inference and missing data. *Biometrika, 63*(3),
581–592. <https://doi.org/10.1093/biomet/63.3.581>

Sabanes Bove, D., Li, L., Dedic, J., Kelkhoff, D., Kunzmann, K., Lang,
B. M., Stock, C., Wang, Y., James, D., Sidi, J., Leibovitz, D., Sjoberg,
D. D., Krieger, N. I., Panagos, A., & Jones, J. (2026). *mmrm: Mixed
models for repeated measures* (Version 0.3.18) \[R package\].
<https://doi.org/10.32614/CRAN.package.mmrm>

SAS Institute Inc. (2009). *SAS/STAT 9.2 user’s guide* (2nd ed.).
<https://support.sas.com/documentation/cdl/en/statug/63033/HTML/default/statug_mixed_sect015.htm>

> The page on the MODEL statement of PROC MIXED. For covariance
> structures with nonzero second derivatives with respect to their
> parameters, among them the heterogeneous AR(1), heterogeneous compound
> symmetry, and heterogeneous Toeplitz structures, the Kenward-Roger
> adjustment includes a second-order term, which can shrink the standard
> errors and is not invariant to the parameterization; the FIRSTORDER
> option leaves it out. *In solomonR:* the description, on the help page
> of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md),
> of the inference after a fallback
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Satorra, A., & Bentler, P. M. (2001). A scaled difference chi-square
test statistic for moment structure analysis. *Psychometrika, 66*(4),
507–514. <https://doi.org/10.1007/BF02296192>

Satterthwaite, F. E. (1946). An approximate distribution of estimates of
variance components. *Biometrics Bulletin, 2*(6), 110–114.
<https://doi.org/10.2307/3002019>

Scheffé, H. (1953). A method for judging all contrasts in the analysis
of variance. *Biometrika, 40*(1–2), 87–104.
<https://doi.org/10.1093/biomet/40.1-2.87>

> Simultaneous intervals for every contrast among k means: the estimate
> plus or minus S standard errors, where S² is k − 1 times the upper α
> point of F on k − 1 and ν degrees of freedom. All the intervals hold
> together with probability 1 − α, including contrasts suggested by the
> data (pp. 87–89). A contrast is significant when its estimate exceeds
> S standard errors in absolute value, and the F test rejects exactly
> when some contrast is significant (pp. 87, 95–96). The means may rest
> on unequal numbers of observations (pp. 87, 96–98). When only the
> differences between pairs of equally precise means are of interest,
> Scheffé recommends Tukey’s method, whose intervals are shorter
> (pp. 89, 92–93, 96–97). Crossref gives the pages as 87–110; the
> printed article ends on p. 104. *In solomonR:* the default post hoc
> tests of
> [`fit_solomon_steyn()`](https://juhalt.github.io/solomonR/reference/fit_solomon_steyn.md),
> the Scheffé tests that Steyn (2005) used
> ([\#96](https://github.com/JUhalt/solomonR/issues/96)).

Schuirmann, D. J. (1987). A comparison of the two one-sided tests
procedure and the power approach for assessing the equivalence of
average bioavailability. *Journal of Pharmacokinetics and
Biopharmaceutics, 15*(6), 657–680. <https://doi.org/10.1007/BF01068419>

Schulz, K. F., Altman, D. G., Moher, D., & CONSORT Group. (2010).
CONSORT 2010 statement: Updated guidelines for reporting parallel group
randomised trials. *BMJ, 340*, Article c332.
<https://doi.org/10.1136/bmj.c332>

> Asks for the numbers assigned and analyzed in each group. *In
> solomonR:* the labels of
> [`plot_solomon_design()`](https://juhalt.github.io/solomonR/reference/plot_solomon_design.md)
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Seaman, S., Galati, J., Jackson, D., & Carlin, J. (2013). What is meant
by “missing at random”? *Statistical Science, 28*(2), 257–268.
<https://doi.org/10.1214/13-STS415>

> Sets out the definitions of missing at random that the literature
> uses. *In solomonR:* its Definition 3 is cited for the assumption of
> the observed pretest center of
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
> in the pretested groups, a mapping that is the package’s inference
> ([\#135](https://github.com/JUhalt/solomonR/issues/135)).

Shi, D., DiStefano, C., Maydeu-Olivares, A., & Lee, T. (2022).
Evaluating SEM model fit with small degrees of freedom. *Multivariate
Behavioral Research, 57*(2–3), 179–207.
<https://doi.org/10.1080/00273171.2020.1868965>

> A simulation of factor models with few degrees of freedom: the
> population SRMR and CFI depend less on the degrees of freedom than the
> RMSEA, and the authors recommend relying more on the SRMR and CFI in
> such models. For models with a saturated mean structure, they compute
> the SRMR from the residual variances and covariances only, following,
> they write, LISREL, EQS, and lavaan, and note that Mplus by default
> counts the means as well (note 4). lavaan’s default SRMR, however,
> counts the mean residuals when the model has a mean structure; its
> `srmr_bentler_nomean` does not. The sample SRMR was biased, and an
> asymptotically unbiased estimate came closer to the population value
> in small samples. They describe the cutoffs that Shi et al. (2018)
> proposed, which scale with the indicators’ average communality, and
> give SRMR ≤ .08 (Hu & Bentler, 1999) as the most common criterion. The
> accepted manuscript was read where it treats the SRMR. *In solomonR:*
> the SRMR of `fit_solomon_sem(equal_var = TRUE)` leaves out the four
> mean residuals, which are 0, and is reported without a cutoff
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Shi, D., Maydeu-Olivares, A., & DiStefano, C. (2018). The relationship
between the standardized root mean square residual and model
misspecification in factor analysis models. *Multivariate Behavioral
Research, 53*(5), 676–694.
<https://doi.org/10.1080/00273171.2018.1476221>

> Relates the population SRMR to misspecifications of factor analysis
> models and proposes reference values for close fit, SRMR ≤ .05 times
> the average R² of the indicators, and for acceptable fit, .10 times
> that average, each used together with a limit on the largest absolute
> standardized residual covariance (.10 and .15). Only the abstract was
> read. *In solomonR:* the SRMR of `fit_solomon_sem(equal_var = TRUE)`,
> a model with no factor, is reported without these cutoffs
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Skene, S. S., & Kenward, M. G. (2010). The analysis of very small
samples of repeated measurements I: An adjusted sandwich estimator.
*Statistics in Medicine, 29*(27), 2825–2837.
<https://doi.org/10.1002/sim.4073>

> With 10 participants in two groups and five occasions, AIC chose the
> true covariance structure, when it was simpler than the unstructured
> one, in 27% to 73% of complete samples and in 20% to 66% of samples
> with dropouts (Table II). Read in the accepted manuscript. *In
> solomonR:* the caution on the help page of
> [`fit_solomon_mmrm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_mmrm.md)
> about its fallback structure, which is chosen by AIC
> ([\#57](https://github.com/JUhalt/solomonR/issues/57)).

Stadler, K., & Kotze, M. E. (2006). The influence of a ropes course
development programme on the self-concept and self-efficacy of young
career officers. *SA Journal of Industrial Psychology, 32*(1), 25–32.
<https://doi.org/10.4102/sajip.v32i1.225>

> Not a study of the Solomon design: two pretested groups from two
> institutions, each selected at random within its institution, were
> measured before a three-day ropes course, on its last day, and 8 weeks
> later, in a design the authors call quasi-experimental (pp. 25, 27).
> It is the only published account found of Steyn’s (2001) doctoral
> study of an outdoor experiential learning program with members of the
> Public Order Police, which used “a four-group design with a pre-,
> post- and post-post test” (p. 27). *In solomonR:* the coverage
> article, which records Steyn (2001) as not read
> ([\#96](https://github.com/JUhalt/solomonR/issues/96)).

Stefanski, L. A., & Boos, D. D. (2002). The calculus of M-estimation.
*The American Statistician, 56*(1), 29–38.
<https://doi.org/10.1198/000313002753631330>

Steiger, J. H. (2004). Beyond the F test: Effect size confidence
intervals and tests of close fit in the analysis of variance and
contrast analysis. *Psychological Methods, 9*(2), 164–182.
<https://doi.org/10.1037/1082-989X.9.2.164>

Stouffer, S. A., Suchman, E. A., DeVinney, L. C., Star, S. A., &
Williams, R. M., Jr. (1949). *The American soldier: Adjustment during
army life* (Vol. 1). Princeton University Press.

Strassburger, K., & Bretz, F. (2008). Compatible simultaneous lower
confidence bounds for the Holm procedure and other Bonferroni-based
closed tests. *Statistics in Medicine, 27*(24), 4914–4927.
<https://doi.org/10.1002/sim.3338>

Tierney, N., & Cook, D. (2023). Expanding tidy data principles to
facilitate missing data exploration, visualization and assessment of
imputations. *Journal of Statistical Software, 105*(7), 1–31.
<https://doi.org/10.18637/jss.v105.i07>

> Draws missing values below the observed ones, 10% under the minimum,
> so that they are seen (pp. 2 and 7). *In solomonR:* the band of
> missing scores in
> [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Tipton, E. (2015). Small sample adjustments for robust variance
estimation with meta-regression. *Psychological Methods, 20*(3),
375–393. <https://doi.org/10.1037/met0000011>

Trafimow, D. (2017). Using the coefficient of confidence to make the
philosophical switch from a posteriori to a priori inferential
statistics. *Educational and Psychological Measurement, 77*(5), 831–854.
<https://doi.org/10.1177/0013164416667977>

> The first a priori procedure (APP), as Trafimow et al. (2020, p. 186)
> describe it: before the data, the sample size that puts a sample mean
> within a chosen fraction *f* of a standard deviation of the population
> mean with probability *c* (worked examples, p. 839). *In solomonR:*
> described in “Planning a Solomon Study” and not implemented; the
> proposal is [\#147](https://github.com/JUhalt/solomonR/issues/147).

Trafimow, D., & MacDonald, J. A. (2017). Performing inferential
statistics prior to data collection. *Educational and Psychological
Measurement, 77*(2), 204–219. <https://doi.org/10.1177/0013164416659745>

Trafimow, D., Tong, T., Wang, T., Choy, S. T. B., Hu, L., Chen, X.,
Wang, C., & Wang, Z. (2024). Improving inferential analyses predata and
postdata. *Psychological Methods*. Advance online publication.
<https://doi.org/10.1037/met0000697>

Trafimow, D., Wang, C., & Wang, T. (2020). Making the a priori procedure
work for differences between means. *Educational and Psychological
Measurement, 80*(1), 186–198. <https://doi.org/10.1177/0013164419847509>

Van Breukelen, G. J. P. (2006). ANCOVA versus change from baseline had
more power in randomized studies and more bias in nonrandomized studies.
*Journal of Clinical Epidemiology, 59*(9), 920–925.
<https://doi.org/10.1016/j.jclinepi.2006.02.007>

van Buuren, S. (2018). *Flexible imputation of missing data* (2nd ed.).
CRC Press. <https://doi.org/10.1201/9780429492259>

Vandenberg, R. J., & Lance, C. E. (2000). A review and synthesis of the
measurement invariance literature: Suggestions, practices, and
recommendations for organizational research. *Organizational Research
Methods, 3*(1), 4–70. <https://doi.org/10.1177/109442810031002>

van ’t Veer, A. E., & Giner-Sorolla, R. (2016). Pre-registration in
social psychology—A discussion and suggested template. *Journal of
Experimental Social Psychology, 67*, 2–12.
<https://doi.org/10.1016/j.jesp.2016.03.004>

Venables, W. N., & Ripley, B. D. (2002). *Modern applied statistics with
S* (4th ed.). Springer. <https://doi.org/10.1007/978-0-387-21706-2>

Weissgerber, T. L., Milic, N. M., Winham, S. J., & Garovic, V. D.
(2015). Beyond bar and line graphs: Time for a new data presentation
paradigm. *PLOS Biology, 13*(4), Article e1002128.
<https://doi.org/10.1371/journal.pbio.1002128>

> A review of 703 articles in physiology, with the advice to show the
> data points, above all in small samples, because different data can
> have the same means and error bars. *In solomonR:* the participants’
> scores, drawn by default in
> [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
> and
> [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Welch, B. L. (1947). The generalization of “Student’s” problem when
several different population variances are involved. *Biometrika,
34*(1–2), 28–35. <https://doi.org/10.1093/biomet/34.1-2.28>

What Works Clearinghouse. (2022). *What Works Clearinghouse procedures
and standards handbook, version 5.0* (WWC 2022008REV). U.S. Department
of Education, Institute of Education Sciences, National Center for
Education Evaluation and Regional Assistance.
<https://ies.ed.gov/ncee/wwc/Handbooks>

> Defines overall attrition and differential attrition between the
> groups compared (p. 40). *In solomonR:* the attrition checks of
> [`check_solomon_missing()`](https://juhalt.github.io/solomonR/reference/check_solomon_missing.md),
> between the pretest conditions and between the conditions
> ([\#135](https://github.com/JUhalt/solomonR/issues/135)).

White, I. R., Horton, N. J., Carpenter, J., & Pocock, S. J. (2011).
Strategy for intention to treat analysis in randomised trials with
missing outcome data. *BMJ, 342*, Article d40.
<https://doi.org/10.1136/bmj.d40>

White, I. R., & Thompson, S. G. (2005). Adjusting for partially missing
baseline measurements in randomized trials. *Statistics in Medicine,
24*(7), 993–1007. <https://doi.org/10.1002/sim.1981>

Widaman, K. F., & Thompson, J. S. (2003). On specifying the null model
for incremental fit indices in structural equation modeling.
*Psychological Methods, 8*(1), 16–37.
<https://doi.org/10.1037/1082-989X.8.1.16>

> Incremental fit indices compare a model with a null model, and the
> standard null model leaves the variance (and the mean) of each
> observed variable unconstrained. For many models that null model is an
> improper comparison model, and the indices then have no
> interpretation. Only the abstract was read. *In solomonR:* the report
> of `fit_solomon_sem(equal_var = TRUE)` gives no CFI: with one observed
> variable, that null model is the saturated model, which is less
> restricted than the model it would be compared with, so the CFI is 0
> or 1 by construction
> ([\#161](https://github.com/JUhalt/solomonR/issues/161)).

Wilson, E. B. (1927). Probable inference, the law of succession, and
statistical inference. *Journal of the American Statistical Association,
22*(158), 209–212. <https://doi.org/10.1080/01621459.1927.10502953>

> The score interval for a proportion. *In solomonR:* the intervals of
> [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
> and
> [`plot_solomon_change()`](https://juhalt.github.io/solomonR/reference/plot_solomon_change.md)
> for an outcome scored 0/1, which stay within 0 and 1
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

World Wide Web Consortium. (2024). *Web content accessibility guidelines
(WCAG) 2.2* (W3C Recommendation). <https://www.w3.org/TR/WCAG22/>

> Success criterion 1.4.1: color is not the only visual means of
> conveying information. *In solomonR:* each condition of the figures of
> the data has a shape as well as a color
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Wu, J., & Ding, P. (2021). Randomization tests for weak null hypotheses
in randomized experiments. *Journal of the American Statistical
Association, 116*(536), 1898–1913.
<https://doi.org/10.1080/01621459.2020.1750415>

Yuan, K.-H., & Bentler, P. M. (2000). Three likelihood-based methods for
mean and covariance structure analysis with nonnormal missing data.
*Sociological Methodology, 30*(1), 165–200.
<https://doi.org/10.1111/0081-1750.00078>

> Maximum likelihood estimation with incomplete, nonnormal data, with
> robust standard errors and a rescaled test statistic. lavaan’s MLR
> estimator, the default of the latent SEM functions, gives Huber-White
> standard errors and a scaled statistic asymptotically equal to the
> Yuan-Bentler statistic. *In solomonR:* how
> [`report_solomon()`](https://juhalt.github.io/solomonR/reference/report_solomon.md)
> describes the MLR estimator and its scaled chi-square
> ([\#112](https://github.com/JUhalt/solomonR/issues/112)).

Zeileis, A. (2006). Object-oriented computation of sandwich estimators.
*Journal of Statistical Software, 16*(9), 1–16.
<https://doi.org/10.18637/jss.v016.i09>

> How the sandwich package computes heteroscedasticity-consistent
> covariances, for generalized linear models among others. *In
> solomonR:* the HC3 variance that
> [`perm_solomon()`](https://juhalt.github.io/solomonR/reference/perm_solomon.md)
> computes for each permutation, at the exact estimate
> ([\#134](https://github.com/JUhalt/solomonR/issues/134)).

Zhang, J.-T. (2013). Tests of linear hypotheses in the ANOVA under
heteroscedasticity. *International Journal of Advanced Statistics and
Probability, 1*(2), 9–24. <https://doi.org/10.14419/ijasp.v1i2.908>

> For tests of several group means under unequal variances, approximates
> the distribution of the Wald-type statistic by Hotelling’s T-squared
> distribution. The first two moments of that reference distribution
> exist only with more than 4 denominator degrees of freedom, which
> holds for any variances when the smallest group has more than 3 + 4 /
> (q + 1) participants, for a hypothesis with q constraints (Remarks
> 2.3, 2.16, and 2.17). *In solomonR:* the classed warning
> `solomonR_small_df_warning` that
> [`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md)
> gives for the small-sample omnibus tests of a design with several
> treatments ([\#45](https://github.com/JUhalt/solomonR/issues/45)).

Zhang, S., Heck, P. R., Meyer, M. N., Chabris, C. F., Goldstein, D. G.,
& Hofman, J. M. (2023). An illusion of predictability in scientific
results: Even experts confuse inferential uncertainty and outcome
variability. *Proceedings of the National Academy of Sciences, 120*(33),
Article e2302491120. <https://doi.org/10.1073/pnas.2302491120>

> Three experiments, in which medical providers, data scientists, and
> faculty who saw only standard errors overestimated effects. In the
> second and third, data scientists and faculty who also saw the
> individual scores gave estimates closer to the truth. *In solomonR:*
> the participants’ scores, drawn by default in
> [`plot_solomon_means()`](https://juhalt.github.io/solomonR/reference/plot_solomon_means.md)
> ([\#198](https://github.com/JUhalt/solomonR/issues/198)).

Zhao, A., & Ding, P. (2024). To adjust or not to adjust? Estimating the
average treatment effect in randomized experiments with missing
covariates. *Journal of the American Statistical Association, 119*(545),
450–460. <https://doi.org/10.1080/01621459.2022.2123814>

Zimmerman, D. W. (2004). A note on preliminary tests of equality of
variances. *British Journal of Mathematical and Statistical Psychology,
57*(1), 173–181. <https://doi.org/10.1348/000711004849222>
