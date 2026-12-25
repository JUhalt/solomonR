# Departures of the issue #142 study from its protocol, found after the run
# by two independent recomputations from the task files. Run from the
# package root:
#
#   Rscript vignettes/articles/missing-pretest-validation/missing-pretest-deviations.R
#
# The run's files (performance.csv.gz, decisions.csv, failures.csv, and the
# others) are committed as the run wrote them, and so are the two scripts,
# whose checksums run-information.csv records. The protocol says how a
# departure is handled: "Changes made after the run are reported as
# deviations in the results comment and the article." This script writes
# deviations.csv next to itself: what the run's files give, beside what the
# protocol's text gives. It draws no random number and does not load the
# package. Nothing in it changes a verdict.
#
# The rows, by the column `deviation`:
#   1. R4's margin for the mean paired bias, 0.005, was applied as it stands
#      to risk and rate differences (12 of O5's 284 R4 tests). The protocol
#      gives it "in the units of R1's tolerance: ... the outcome's SD for
#      risk and rate differences": 0.005 x 0.458 = 0.00229 for risks and
#      0.005 x 1.962 = 0.00981 for rates.
#   2. In block C (counts), the replications with exactly one kept
#      participant were counted as failures of the contrasts other than the
#      pretest effects whose delta-method standard error the HC3 rule of
#      issue #173 makes NA (16 judged cells in 4 scenarios). By the protocol
#      they "are not counted as failures for any contrast whose standard
#      error the rule makes NA", and they enter bias and paired bias.
#   3. An expectation stated before the run, not a rule: that with pretests
#      lost at random in block S, O5 would be "close to unbiased" at center
#      B. It is not. REF and O1 are.
#   4. A pattern that no rule catches, which the protocol asks to be stated:
#      the number of block B's coverages below .95 at an unadjusted .05.
#
# The columns `run` and `protocol` give the quantity named in `quantity` as
# the run's files have it and as the protocol's text gives it (for rows 3
# and 4, what it led one to expect); `statistic` is the value that a rule
# tested; `mcse_run` and `mcse_protocol` are Monte Carlo standard errors.

dir <- file.path("vignettes", "articles", "missing-pretest-validation")
read_file <- function(name) utils::read.csv(file.path(dir, name), stringsAsFactors = FALSE)
decisions <- read_file("decisions.csv")
failures <- read_file("failures.csv")
performance <- utils::read.csv(gzfile(file.path(dir, "performance.csv.gz")), stringsAsFactors = FALSE)

C <- 6716                       # O5's family (protocol, "Multiplicity")
first_step <- 0.05 / C          # the level that decides whether a method fails
outcome_sd <- c(B = 0.458, C = 1.962)  # control unpretested group (protocol, "Tolerances")

row_of <- function(deviation, quantity, d, run, protocol, statistic = NA_real_, mcse_run = NA_real_,
                   mcse_protocol = mcse_run, p_run = NA_real_, p_protocol = NA_real_, verdict_run = "",
                   verdict_protocol = "", center = "A", cells = 1L, note = "") {
  data.frame(deviation = deviation, quantity = quantity, scenario = d$scenario, block = d$block, method = d$method,
             inference = d$inference, scale = d$scale, center = center, contrast = d$contrast, cells = cells,
             statistic = statistic, run = run, protocol = protocol, mcse_run = mcse_run, mcse_protocol = mcse_protocol,
             p_run = p_run, p_protocol = p_protocol, verdict_run = verdict_run, verdict_protocol = verdict_protocol,
             note = note, stringsAsFactors = FALSE)
}

# ---- 1. R4's margin on the difference scale -------------------------------------------------

r4 <- decisions[decisions$rule == "R4 bias" & decisions$block %in% c("B", "C") & decisions$scale == "difference", ]
margin <- 0.005 * outcome_sd[r4$block]
p_r4 <- stats::pnorm((abs(r4$statistic) - margin) / r4$mcse, lower.tail = FALSE)
dev1 <- row_of(1L, "R4's margin for the mean paired bias", r4, run = r4$threshold, protocol = unname(margin),
               statistic = r4$statistic, mcse_run = r4$mcse, p_run = r4$p_value, p_protocol = p_r4,
               verdict_run = r4$verdict, verdict_protocol = ifelse(p_r4 < first_step, "fail", "pass"),
               cells = r4$cells, note = "0.005 of the outcome's SD in the protocol; 0.005 as it stands in the run")

# ---- 2. Exactly one kept participant in block C ---------------------------------------------

# From the run's archived task files (their SHA-256 is in manifest.csv): in
# these 16 cells every failed replication has exactly one kept participant
# and a finite estimate. `all_mean` and `all_mcse` are the mean of O5 minus
# REF, and its Monte Carlo standard error, over all 5,000 replications, those
# included, as the protocol's measures would have them.
raw <- utils::read.csv(text = "
scenario,scale,contrast,one,all_mean,all_mcse
451,difference,ATE (avg over pretest),1,0.00139380315777072,0.000766424308671632
451,difference,Pretest x Treatment,1,0.00278760632721413,0.00153284861703819
451,difference,Treatment | pretested,1,0.00278760632137778,0.00153284861719073
451,ratio,ATE (avg over pretest),1,0.000437963270390837,0.000231739596050772
452,difference,ATE (avg over pretest),2,-0.000724848213266562,0.000955690272323939
452,difference,Pretest x Treatment,2,-0.00144969647669753,0.00191138054516478
452,difference,Treatment | pretested,2,-0.00144969645161533,0.00191138054490633
452,ratio,ATE (avg over pretest),2,-0.000200317727010058,0.000239222263553351
455,difference,ATE (avg over pretest),58,-0.000951102993230441,0.000470913600375435
455,difference,Pretest x Treatment,58,-0.00190220598720184,0.00094182720062786
455,difference,Treatment | pretested,58,-0.00190220598683136,0.000941827200689365
455,ratio,ATE (avg over pretest),58,-0.000283175822531624,0.000142830432439025
456,difference,ATE (avg over pretest),47,-0.00123635365364416,0.000560336535884701
456,difference,Pretest x Treatment,47,-0.0024727073788326,0.00112067307182003
456,difference,Treatment | pretested,47,-0.00247270734306046,0.00112067307179472
456,ratio,ATE (avg over pretest),47,-0.000315402164859081,0.000140764255733151
", stringsAsFactors = FALSE)

judged_c <- failures$method == "O5" & failures$inference == "delta" & failures$center == "A" &
  failures$contrast != "Treatment | unpretested" & failures$scenario %in% 433:456
cells <- failures[judged_c & failures$failed > 0, ]
key <- function(d) paste(d$scenario, d$scale, d$contrast, sep = "\r")
# The raw counts must be those of failures.csv, cell by cell, and no other
# judged cell of block C may hold a failure.
stopifnot(nrow(cells) == 16L, setequal(key(cells), key(raw)),
          identical(as.integer(cells$failed), as.integer(raw$one[match(key(cells), key(raw))])),
          all(cells$statuses == sprintf("ok:%d;undefined:%d", cells$replications - cells$failed, cells$failed)))
raw <- raw[match(key(cells), key(raw)), ]
cells$block <- "C"
documented <- function(x, n) stats::pbinom(x - 1, n, 0.01, lower.tail = FALSE)
r1 <- decisions[decisions$rule == "R1 paired bias" & decisions$method == "O5" & decisions$block == "C", ]
r1 <- r1[match(key(cells), key(r1)), ]
p_r1 <- stats::pnorm((abs(raw$all_mean) - r1$threshold) / raw$all_mcse, lower.tail = FALSE)
missing <- decisions[decisions$rule == "Missing estimates" & decisions$method == "O5" & decisions$block == "C", ]
missing <- missing[match(key(cells), key(missing)), ]
# failures.csv counts every data set with exactly one kept participant. In
# scenario 455 that is 62: in 4 of them that participant's count is 0, the
# indicator's coefficient is infinite, and the standard error is finite (seen
# in the task files), so they are not among the 58.
data_sets <- failures[failures$contrast == "replications with exactly one kept participant", ]
data_sets <- data_sets$failed[match(cells$scenario, data_sets$scenario)]
stopifnot(data_sets >= raw$one)
dev2 <- rbind(
  row_of(2L, "failures", cells, run = cells$failed, protocol = 0, cells = 1L,
         p_run = documented(cells$failed, cells$replications), p_protocol = documented(0, cells$replications),
         verdict_run = missing$verdict, verdict_protocol = "pass",
         note = "p: the documented tier, share of failures at most .01; it starts at 84 failures"),
  row_of(2L, "replications with exactly one kept participant and no standard error", cells, run = cells$one,
         protocol = raw$one,
         note = paste0("counted apart, not as failures, in the protocol",
                       ifelse(data_sets > raw$one,
                              sprintf("; %d data sets have exactly one kept participant, and in the other %d that participant's count is 0 and the standard error is finite",
                                      data_sets, data_sets - raw$one), ""))),
  row_of(2L, "paired bias (R1)", cells, run = r1$statistic, protocol = raw$all_mean, mcse_run = r1$mcse,
         mcse_protocol = raw$all_mcse, p_run = r1$p_value, p_protocol = p_r1, verdict_run = r1$verdict,
         verdict_protocol = ifelse(p_r1 < first_step, "fail", "pass"),
         note = "over the replications not counted as failures"))

# ---- 3. The expectation for center B in block S -----------------------------------------------

b <- performance[performance$block == "S" & performance$scenario %in% c(469, 471) & performance$center == "B" &
                   performance$measure == "bias" & performance$method %in% c("REF", "O1", "O5") &
                   performance$contrast == "Pretest main effect", ]
dev3 <- row_of(3L, "bias at center B, pretests lost at random", b, run = b$estimate, protocol = 0, mcse_run = b$mcse,
               mcse_protocol = NA_real_, center = "B",
               note = paste0("expected in the protocol: \"close to unbiased for REF, O1 and O5\"; r = ",
                             ifelse(b$scenario == 469, ".5", ".9")))

# ---- 4. Block B's coverage --------------------------------------------------------------------

cv <- performance[performance$block == "B" & performance$inference == "bootstrap" & performance$center == "A" &
                    performance$measure == "coverage" & performance$contrast != "Treatment | unpretested", ]
below <- stats::pbinom(round(cv$estimate * cv$n_success), cv$n_success, 0.95) < 0.05
dev4 <- do.call(rbind, lapply(c("O5", "REF"), function(m) {
  k <- cv$method == m
  d <- data.frame(scenario = NA_integer_, block = "B", method = m, inference = "bootstrap", scale = "", contrast = "",
                  stringsAsFactors = FALSE)
  row_of(4L, "coverages below .95 at an unadjusted .05", d, run = sum(below[k]), protocol = 0.05 * sum(k),
         statistic = mean(cv$estimate[k]), cells = sum(k),
         note = "protocol: the number expected by chance; statistic: the mean coverage")
}))
pattern <- decisions[decisions$rule == "Patterns: R2 documented tier" & decisions$block == "B" &
                       decisions$set == "all cells", ]
stopifnot(dev4$cells == 288L, all.equal(dev4$run[dev4$method == "O5"], pattern$statistic * pattern$cells))

# ---- Write, or, in smoke mode, compare ----------------------------------------------------------

deviations <- rbind(dev1, dev2, dev3, dev4)
rownames(deviations) <- NULL
# No verdict changes; the results comment and the article say so.
stopifnot(identical(deviations$verdict_run, deviations$verdict_protocol))

# Smoke mode (issue #140): with SOLOMONR_SMOKE_DIR set, the script writes
# its table under that folder and stops unless it equals the committed one.
# tools/check-validation-scripts.R runs it.
smoke <- Sys.getenv("SOLOMONR_SMOKE_DIR")
out <- if (nzchar(smoke)) file.path(smoke, "missing-pretest-validation") else dir
dir.create(out, recursive = TRUE, showWarnings = FALSE)
utils::write.csv(deviations, file.path(out, "deviations.csv"), row.names = FALSE, na = "")
cat("Wrote", nrow(deviations), "rows\n")
if (nzchar(smoke)) {
  same <- all.equal(utils::read.csv(file.path(out, "deviations.csv"), stringsAsFactors = FALSE),
                    read_file("deviations.csv"), tolerance = 1e-8)
  if (!isTRUE(same)) stop("The table differs from the committed one: ", paste(same, collapse = "; "), call. = FALSE)
}
