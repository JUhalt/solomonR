# Historical Solomon decision path

**\[stable\]** Draws the conditional Tests A-I sequence implemented in
[`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)
as a decision tree. Test A (the Pretest x Treatment interaction) decides
the branch. If it is significant, Tests B and C examine the treatment
effect within each pretest condition. If not, Test D examines the
treatment main effect, followed if necessary by the selected
pretested-groups test (E, F, or G), Test H, and finally Test I, the
Walton Braver and Braver (1988) Stouffer combination. In the original
1988 sequence each of these is reached only if the one before it is
nonsignificant; in the 1990 amendment (Braver & Walton Braver, 1990),
all of them are run once Test D is nonsignificant. The 1995 revision
removed Test D (Walton Braver & Braver, 1995, as cited in Sawilowsky,
1996, p. 2).

## Usage

``` r
plot_classic_flow(fit = NULL, flow = c("1988", "1990", "1995"))
```

## Arguments

- fit:

  Optional fit from
  [`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md).
  Without one, the generic diagram is drawn.

- flow:

  Version of the sequence to draw when `fit` is not given: `"1988"`,
  `"1990"`, or `"1995"`. With a fit, the fit's own version is used.

## Value

A ggplot object.

## Details

The arrows to "Stop: effect detected" mark the tests after which the
sequence ends when they are significant: Tests D, E (or F or G), and H
in the 1988 sequence, Tests E and H in the 1995 revision, and only Test
D in the 1990 amendment. Test I is the last test, whatever its result.

Each box names a test and what it estimates, in the terms of
[`fit_solomon_glm()`](https://juhalt.github.io/solomonR/reference/fit_solomon_glm.md).
Given a fitted classic analysis, the boxes of the tests it visited are
shaded, with thicker borders and arrows, and give the test statistic,
its degrees of freedom, and its p-value, following the fit's recorded
path exactly; the caption gives its conclusion. With an
`alpha_allocation`, each box also gives the significance level of its
test.

The caption gives the experiment-wise Type I error rate of the sequence
drawn: the probability that at least one of the tests run is significant
when there is no effect. The rates come from the package's replication
of the published studies, with normal data, 30 participants per group,
Test E, and every test at .05 or at the levels of the allocation (see
"Error rates and the published replication" in
[`fit_solomon_classic()`](https://juhalt.github.io/solomonR/reference/fit_solomon_classic.md)).

The figure is laid out to be drawn at least 7 inches wide and 4.5 inches
high, as in the vignettes and on the package website; its caption and
subtitle are broken into lines for that width. Its alternative text
([`ggplot2::get_alt_text()`](https://ggplot2.tidyverse.org/reference/get_alt_text.html))
describes the sequence and gives the numbers of the tests visited.

The figure is a teaching and replication aid, not a recommended
workflow. Sawilowsky et al. (1994) found that the conditional sequence
ending in Test I has an experiment-wise Type I error rate well above its
nominal level; see
[`vignette("solomon-methods")`](https://juhalt.github.io/solomonR/articles/solomon-methods.md).

## References

Braver, S. L., & Walton Braver, M. C. (1990). Meta-analysis for Solomon
four-group designs reconsidered: A reply to Sawilowsky and Markman.
*Perceptual and Motor Skills, 71*(1), 321–322.
https://doi.org/10.2466/pms.1990.71.1.321

Sawilowsky, S. S. (1996, June 23). *Controlling experiment-wise Type I
error of meta-analysis in the Solomon four-group design* \[Paper
presentation\]. First International Conference on Multiple Comparisons,
Tel Aviv, Israel. <https://digitalcommons.wayne.edu/coe_tbf/29/>

Sawilowsky, S. S., Kelley, D. L., Blair, R. C., & Markman, B. S. (1994).
Meta-analysis and the Solomon four-group design. *The Journal of
Experimental Education, 62*(4), 361–376.
https://doi.org/10.1080/00220973.1994.9944140

Walton Braver, M. C., & Braver, S. L. (1988). Statistical treatment of
the Solomon four-group design: A meta-analytic approach. *Psychological
Bulletin, 104*(1), 150–154. https://doi.org/10.1037/0033-2909.104.1.150

## Examples

``` r
plot_classic_flow()

classic <- with(solomon_example, fit_solomon_classic(y_post, treat, pretested, y_pre))
plot_classic_flow(classic)

plot_classic_flow(flow = "1990")

plot_classic_flow(flow = "1995")

```
