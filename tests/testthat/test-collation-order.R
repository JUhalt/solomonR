# Seeded results that do not depend on the collation in force (issue
# #179). perm_solomon() with a clustered fit takes the clusters, and
# check_solomon_missing() the levels of a covariate, in the C locale's
# order, so that a seed draws the same random numbers for the same
# clusters or tables in every session.
#
# solomonR's tests run under testthat's second edition, where test_that()
# leaves the collation as the session has it. A test shows the problem
# only under a collation that sorts the test values differently from C:
# the session's own, or, where the session already sorts them as C does
# (as under C.UTF-8, the locale of many Linux machines), an English
# collation, chosen by collation_unlike_c(). A test that needs such a
# collation is skipped when none is available.
#
# The tests of accented text check that the values come back as the data
# have them. The last two tests run such text in a second R process: one
# started with LC_ALL=C, whose native encoding is not UTF-8, and one whose
# native encoding is a single-byte code page, such as Windows-1252. They
# are skipped on CRAN and where such a session cannot be started.

# The collations tried after the session's: names of English collations
# on Linux, macOS, and Windows.
collation_candidates <- c("en_US.UTF-8", "en_US.utf8", "en_GB.UTF-8",
                          "English_United States.utf8", "English_United States.1252")

# A collation under which sort() orders `x` differently from the C locale:
# the session's own, or else the first of `collation_candidates` that is
# available and does. NULL when there is none.
collation_unlike_c <- function(x) {
  c_order <- sort(x, method = "radix")
  for (loc in unique(c(Sys.getlocale("LC_COLLATE"), collation_candidates))) {
    differs <- tryCatch(
      suppressWarnings(withr::with_collate(loc, !identical(sort(x), c_order))),
      error = function(e) FALSE
    )
    if (isTRUE(differs)) return(loc)
  }
  NULL
}

# `expr` under the collation `loc`, or under the session's when `loc` is
# NULL.
in_collation <- function(loc, expr) {
  if (is.null(loc)) expr else withr::with_collate(loc, expr)
}

# Cluster IDs that start with lower-case and capital letters: north01,
# South02, west03, north04, .... The C locale sorts the capitals first
# (South02, ..., north01, ..., west03, ...); an English collation sorts
# north01, ..., South02, ..., west03, ....
mixed_ids <- function(k) {
  sprintf("%s%02d", c("west", "north", "South")[seq_len(k) %% 3 + 1], seq_len(k))
}

# Zero-padded labels in the C locale's order of `ids`, which every
# collation sorts the same way.
c_order_labels <- function(ids) {
  sprintf("id%02d", match(ids, sort(unique(ids), method = "radix")))
}

# Clustered data with the cluster IDs `ids`. Design "A" assigns whole
# clusters to the four Solomon groups; design "B" assigns treatment to
# clusters and pretesting to participants within them.
collation_data <- function(design = c("A", "B"), ids = mixed_ids(40), seed = 579) {
  design <- match.arg(design)
  withr::with_seed(seed, {
    k <- length(ids)
    size <- sample(4:8, k, replace = TRUE)
    id <- rep(seq_len(k), size)
    if (design == "A") {
      group <- rep(1:4, length.out = k)
      treat <- c(1, 0, 1, 0)[group][id]
      pretested <- c(1, 1, 0, 0)[group][id]
    } else {
      treat <- rep(c(1, 0), length.out = k)[id]
      pretested <- unlist(lapply(size, function(m) sample(rep(0:1, length.out = m))))
    }
    x <- stats::rnorm(length(id))
    y <- 0.1 * treat + 0.4 * pretested * x + stats::rnorm(k, 0, 0.5)[id] +
      stats::rnorm(length(id))
    data.frame(y, treat, pretested, y_pre = ifelse(pretested == 1, x, NA), cluster = ids[id])
  })
}

collation_fit <- function(d) {
  suppressWarnings(fit_solomon_glm(
    d$y, d$treat, d$pretested, d$y_pre, robust = "CR2", cluster = d$cluster
  ))
}

collation_perm <- function(fit, contrast = "ATE (avg over pretest)", reps = 199, ...) {
  perm_solomon(fit, contrast, reps = reps, seed = 4179, return_dist = TRUE, ...)
}

test_that("a seeded cluster test is the same under any collation (#179)", {
  for (design in c("A", "B")) {
    d <- collation_data(design)
    loc <- collation_unlike_c(unique(d$cluster))
    skip_if(is.null(loc), "No collation available sorts the cluster IDs differently from C.")
    fit <- collation_fit(d)
    contrasts <- if (design == "A") {
      c("ATE (avg over pretest)", "Treatment | pretested")
    } else {
      c("ATE (avg over pretest)", "Pretest x Treatment")
    }
    for (contrast in contrasts) {
      for (statistic in c("studentized", "difference")) {
        a <- withr::with_collate(loc, collation_perm(fit, contrast, statistic = statistic))
        b <- withr::with_collate("C", collation_perm(fit, contrast, statistic = statistic))
        expect_false(a$exact)
        expect_gt(a$n_allocations, 199)
        expect_identical(a, b)
      }
    }
  }
})

test_that("cluster IDs give the result of zero-padded labels in their C order (#179)", {
  skip_on_cran()
  # The labels sort the same way in every collation, and the IDs are now
  # taken in the C order, so neither result depends on the collation. A
  # factor cluster is taken by its labels, not by its level order.
  for (design in c("A", "B")) {
    d <- collation_data(design)
    labeled <- d
    labeled$cluster <- c_order_labels(d$cluster)
    as_factor <- d
    as_factor$cluster <- factor(d$cluster, levels = unique(d$cluster))
    loc <- collation_unlike_c(unique(d$cluster))
    fit <- collation_fit(d)
    fit_labeled <- collation_fit(labeled)
    fit_factor <- collation_fit(as_factor)
    for (statistic in c("studentized", "difference")) {
      a <- in_collation(loc, collation_perm(fit, statistic = statistic))
      expect_false(a$exact)
      expect_identical(a, in_collation(loc, collation_perm(fit_labeled, statistic = statistic)))
      expect_identical(in_collation(loc, collation_perm(fit_factor, statistic = statistic)), a)
    }
  }
})

test_that("the order of the rows does not change a seeded cluster test (#179)", {
  for (design in c("A", "B")) {
    d <- collation_data(design)
    shuffled <- d[withr::with_seed(2179, sample(nrow(d))), ]
    a <- collation_perm(collation_fit(d))
    b <- collation_perm(collation_fit(shuffled))
    # The Stage 1 model is fitted to the rows in another order, so the
    # scores, and the statistics, agree to rounding error.
    expect_identical(a$p_perm, b$p_perm)
    expect_equal(b, a, tolerance = 1e-10)
  }
})

test_that("a cluster test that uses every allocation is the same under any collation (#179)", {
  # 4 clusters per Solomon group: 70 allocations within the pretested
  # condition, all of them used. The p-value never depended on the
  # collation; the order of z_perm did.
  d <- collation_data("A", ids = mixed_ids(16))
  loc <- collation_unlike_c(unique(d$cluster))
  skip_if(is.null(loc), "No collation available sorts the cluster IDs differently from C.")
  fit <- collation_fit(d)
  a <- withr::with_collate(loc, collation_perm(fit, "Treatment | pretested"))
  b <- withr::with_collate("C", collation_perm(fit, "Treatment | pretested"))
  expect_true(a$exact)
  expect_identical(a$n_allocations, 70)
  expect_identical(a, b)
})

test_that("seeded cluster p-values for IDs sorted alike in every collation are unchanged (#179)", {
  # IDs such as c1, c2, ..., which every collation sorts the same way, give
  # the p-values of solomonR before issue #179 (commit 70022ef), under the
  # session's collation and under C.
  fit_a <- collation_fit(collation_data("A", ids = paste0("c", 1:40)))
  fit_b <- collation_fit(collation_data("B", ids = paste0("k", 1:40)))
  fit_exact <- collation_fit(collation_data("A", ids = paste0("c", 1:16)))
  p <- function(fit, contrast, statistic) {
    collation_perm(fit, contrast, statistic = statistic)$p_perm
  }

  for (loc in c(Sys.getlocale("LC_COLLATE"), "C")) {
    withr::with_collate(loc, {
      # 199 random allocations: p = (count + 1) / 200.
      expect_equal(p(fit_a, "ATE (avg over pretest)", "studentized"), 53 / 200)
      expect_equal(p(fit_a, "ATE (avg over pretest)", "difference"), 57 / 200)
      expect_equal(p(fit_a, "Treatment | pretested", "studentized"), 158 / 200)
      expect_equal(p(fit_b, "ATE (avg over pretest)", "studentized"), 85 / 200)
      expect_equal(p(fit_b, "Pretest x Treatment", "difference"), 79 / 200)

      # Every one of the 70 allocations.
      exact <- collation_perm(fit_exact, "Treatment | pretested")
      expect_true(exact$exact)
      expect_equal(exact$p_perm, 50 / 70)
      expect_equal(exact$min_p, 2 / 70)
    })
  }
})

# Data for check_solomon_missing() with a covariate of three levels that
# start with lower-case and capital letters, and posttests missing more
# often at one of them (the example of issue #179).
collation_missing_data <- function(seed = 4040) {
  withr::with_seed(seed, {
    g4 <- rep(1:4, each = 60)
    d <- data.frame(treat = c(1, 0, 1, 0)[g4], pretested = c(1, 1, 0, 0)[g4])
    d$site <- sample(c("north", "South", "west"), 240, replace = TRUE)
    d$y_pre <- ifelse(d$pretested == 1, stats::rnorm(240), NA)
    d$y_post <- stats::rnorm(240)
    d$y_post[stats::runif(240) < stats::plogis(-1.5 + 0.5 * (d$site == "west"))] <- NA
    d
  })
}

test_that("check_solomon_missing() lists levels in the C order under any collation (#179)", {
  skip_on_cran()
  d <- collation_missing_data()
  loc <- collation_unlike_c(unique(d$site))
  skip_if(is.null(loc), "No collation available sorts the levels differently from C.")
  table_for <- function(site, collation) {
    withr::with_collate(collation, check_solomon_missing(
      d$y_post, d$treat, d$pretested, d$y_pre, covariates = data.frame(site = site)
    ))$covariates$site
  }
  as_factor <- factor(d$site, levels = c("west", "South", "north"))

  a <- table_for(d$site, loc)
  expect_identical(a, table_for(d$site, "C"))
  expect_identical(table_for(as_factor, loc), a)
  expect_identical(table_for(as_factor, "C"), a)
  expect_identical(a$level, rep(c("South", "north", "west"), 2))
  expect_identical(a$test, rep("simulated", 6))
  # The simulated p-values (pretested, then unpretested) are those that
  # solomonR gave under the C collation before issue #179 (commit 70022ef):
  # (1 + tables at least as extreme) / (10,000 + 1).
  expect_equal(a$p.value[c(1, 4)], c(2540, 4906) / 10001)
  # The printed summary lists the levels in the same order.
  out <- withr::with_collate(loc, capture.output(print(check_solomon_missing(
    d$y_post, d$treat, d$pretested, d$y_pre, covariates = data.frame(site = d$site)
  ))))
  expect_match(paste(out, collapse = " "), "South,\\s+\\S+\\s+north,\\s+and\\s+\\S+\\s+west")
})

# The covariate table of check_solomon_missing() for the covariate `site`
# with the data `d`, under the collation `loc` (the session's when NULL).
missing_table <- function(d, site, loc) {
  in_collation(loc, check_solomon_missing(
    d$y_post, d$treat, d$pretested, d$y_pre, covariates = data.frame(site = site)
  ))$covariates$site
}

test_that("check_solomon_missing() lists two levels in the C order too (#179)", {
  # With two levels, the p-value comes from the exact test, which draws no
  # random numbers; the rows are listed in the C order all the same.
  d <- collation_missing_data()
  two <- ifelse(d$site == "west", "north", d$site)
  loc <- collation_unlike_c(unique(two))
  skip_if(is.null(loc), "No collation available sorts the levels differently from C.")
  a <- missing_table(d, two, loc)
  expect_identical(a$level, rep(c("South", "north"), 2))
  expect_identical(a$test, rep("exact", 4))
  expect_identical(missing_table(d, two, "C"), a)
})

# Names that start with an accented letter, a capital, and a lower-case
# letter: école01, Lac02, parc03, école04, .... The C locale sorts the
# capitals first, then the lower-case letters, then the accented ones
# (Lac02, ..., parc03, ..., école01, ...); an English collation sorts
# école01, ..., Lac02, ..., parc03, ....
accented_ids <- function(k) {
  sprintf("%s%02d", c("parc", "\u00e9cole", "Lac")[seq_len(k) %% 3 + 1], seq_len(k))
}

# `x` marked as being in the native encoding, as read.csv() returns
# accented text from a UTF-8 file.
as_read_csv <- function(x) {
  Encoding(x) <- "unknown"
  x
}

# TRUE when `a` and `b` hold the same strings byte for byte, with the same
# encoding marks. identical() and == take the same letter in two encodings
# as equal, so they cannot show that a value was converted.
same_strings <- function(a, b) {
  identical(lapply(a, charToRaw), lapply(b, charToRaw)) && identical(Encoding(a), Encoding(b))
}

test_that("the C order takes text in any encoding marking and keeps it as it is (#179)", {
  # école, parc, Lac, Zoo, and Àrles, whose C order is Lac, Zoo, parc,
  # Àrles, école.
  utf8 <- c("\u00e9cole", "parc", NA, "Lac", "parc", "Zoo", "\u00c0rles")
  c_order <- c(4, 6, 2, 7, 1)
  for (x in list(utf8, iconv(utf8, "UTF-8", "latin1"), as_read_csv(utf8))) {
    s <- solomonR:::.sort_c(x)
    # The values come back with the bytes and the marks they have in `x`.
    expect_true(same_strings(s, x[c_order]))
    expect_identical(as.integer(factor(x, levels = s)), c(5L, 3L, NA, 1L, 3L, 2L, 4L))
  }
  expect_true(same_strings(solomonR:::.sort_c(factor(utf8, levels = rev(utf8[c_order]))),
                           utf8[c_order]))

  # The same letter marked as Latin-1 and as UTF-8 is one value, as for ==,
  # and comes back as it first appears.
  e_utf8 <- "\u00e9"
  e_latin1 <- iconv(e_utf8, "UTF-8", "latin1")
  expect_true(same_strings(solomonR:::.sort_c(c(e_latin1, "z", e_utf8)), c("z", e_latin1)))
  expect_true(same_strings(solomonR:::.sort_c(c(e_utf8, "z", e_latin1)), c("z", e_utf8)))
  # The bytes of é in UTF-8 marked as Latin-1 are another text, Ã©, which
  # comes first in the order of the code points.
  a_latin1 <- e_utf8
  Encoding(a_latin1) <- "latin1"
  expect_true(same_strings(solomonR:::.sort_c(c(e_utf8, a_latin1)), c(a_latin1, e_utf8)))
  expect_true(same_strings(solomonR:::.sort_c(c(a_latin1, e_utf8)), c(a_latin1, e_utf8)))
  # The same bytes marked as native and as UTF-8 are one value where ==
  # takes them as one (in a UTF-8 session), and two otherwise, the one
  # marked UTF-8 first.
  e_native <- as_read_csv(e_utf8)
  for (x in list(c(e_native, e_utf8), c(e_utf8, e_native))) {
    s <- solomonR:::.sort_c(x)
    expect_true(same_strings(s, if (e_native == e_utf8) x[1] else c(e_utf8, e_native)))
    expect_false(anyNA(factor(x, levels = s)))
  }
  # Each byte is written as two digits, a byte below 0x10 too, so that a
  # tab (09) comes before a space (20), as in the C order.
  tab <- "a\tb"
  expect_identical(solomonR:::.hex_bytes(c(tab, "", "a b")), c("610962", "", "612062"))
  expect_identical(solomonR:::.sort_c(c("a b", tab)), c(tab, "a b"))
})

test_that("accented cluster IDs as read.csv() returns them are taken in the C order (#179)", {
  skip_on_cran()
  # The comparisons with the same text marked as UTF-8 hold where R takes
  # the two as the same text, in a UTF-8 session. The last test runs such
  # IDs in a session whose native encoding is not UTF-8.
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "The session's locale is not UTF-8.")
  for (design in c("A", "B")) {
    d <- collation_data(design, ids = accented_ids(40))
    native <- d
    native$cluster <- as_read_csv(d$cluster)
    labeled <- d
    labeled$cluster <- c_order_labels(d$cluster)
    loc <- collation_unlike_c(unique(d$cluster))
    fit_native <- collation_fit(native)
    a <- in_collation(loc, collation_perm(fit_native))
    expect_false(a$exact)
    expect_identical(withr::with_collate("C", collation_perm(fit_native)), a)
    expect_identical(in_collation(loc, collation_perm(collation_fit(d))), a)
    expect_identical(in_collation(loc, collation_perm(collation_fit(labeled))), a)
  }
})

# The sites école, Lac, and parc in place of north, South, and west in
# collation_missing_data().
accented_sites <- function(site) {
  unname(c(north = "\u00e9cole", South = "Lac", west = "parc")[site])
}

test_that("accented levels as read.csv() returns them are listed in the C order (#179)", {
  # As in the test of accented cluster IDs, a UTF-8 session is needed.
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "The session's locale is not UTF-8.")
  d <- collation_missing_data()
  # école, Lac, and parc, whose C order is Lac, parc, école; the labels L1,
  # L2, L3 sort that way in every collation.
  accented <- accented_sites(d$site)
  plain <- unname(c(north = "L3", South = "L1", west = "L2")[d$site])
  loc <- collation_unlike_c(unique(accented))
  a <- missing_table(d, as_read_csv(accented), loc)
  expect_identical(a$level, rep(c("Lac", "parc", "\u00e9cole"), 2))
  expect_true(same_strings(a$level, as_read_csv(rep(c("Lac", "parc", "\u00e9cole"), 2))))
  expect_identical(missing_table(d, as_read_csv(accented), "C"), a)
  expect_identical(missing_table(d, accented, loc), a)
  b <- missing_table(d, plain, loc)
  expect_identical(a[names(a) != "level"], b[names(b) != "level"])
})

# A binary outcome with a pretest and a character covariate, the site
# (Montréal, Québec, or Laval). Three pretested participants with a
# pretest have no outcome: two from sites that no participant in the model
# comes from (Évry and Sept-Îles), and one from Montréal, which the model
# has.
marginal_sites_data <- function() {
  withr::with_seed(1179, {
    g4 <- rep(1:4, each = 60)
    d <- data.frame(treat = c(1, 0, 1, 0)[g4], pretested = c(1, 1, 0, 0)[g4])
    d$site <- sample(c("Montr\u00e9al", "Qu\u00e9bec", "Laval"), 240, replace = TRUE)
    d$y_pre <- ifelse(d$pretested == 1, stats::rnorm(240), NA)
    d$y <- stats::rbinom(240, 1, stats::plogis(0.3 * d$treat + 0.5 * ifelse(d$pretested == 1, d$y_pre, 0)))
    d$site[1:3] <- c("\u00c9vry", "Sept-\u00celes", "Montr\u00e9al")
    d$y[1:3] <- NA
    d
  })
}

# The fit of the data `d` with the covariate `site`.
marginal_sites_fit <- function(d, site) {
  suppressWarnings(
    fit_solomon_glm(d$y, d$treat, d$pretested, d$y_pre, covariates = data.frame(site = site),
                    family = stats::binomial()),
    classes = "solomonR_noncollapsible_warning"
  )
}

# marginal_solomon() at the "observed" center for the data `d` with the
# covariate `site`, or for the fit `fit`.
marginal_sites <- function(d, site, fit = marginal_sites_fit(d, site)) {
  marginal_solomon(fit, method = "delta", pretest_center = "observed")
}

# `fit` with its covariate `name` stored as character, in its data and in
# its model frame, as fit_solomon_glm() stored a character covariate before
# issue #170 (as as_old_fit() in test-collation.R does).
stored_as_character <- function(fit, name) {
  frame_terms <- attr(fit$model$model, "terms")
  fit$data[[name]] <- as.character(fit$data[[name]])
  if (is.data.frame(fit$model$data)) {
    fit$model$data[[name]] <- as.character(fit$model$data[[name]])
  }
  fit$model$model[[name]] <- as.character(fit$model$model[[name]])
  attr(fit$model$terms, "dataClasses")[[name]] <- "character"
  attr(frame_terms, "dataClasses")[[name]] <- "character"
  attr(fit$model$model, "terms") <- frame_terms
  fit
}

# The counts of marginal_sites() for marginal_sites_data(): the participant
# from Montréal outside the model is standardized over, and the two from
# Évry and Sept-Îles are left out.
marginal_sites_counts <- c(analyzed = 117L, observed = 118L, no_outcome = 1L,
                           missing_covariate = 0L, unseen_level = 2L)

test_that("marginal_solomon() takes accented levels as read.csv() returns them (#179)", {
  skip_on_cran()
  # As in the test of accented cluster IDs, a UTF-8 session is needed.
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "The session's locale is not UTF-8.")
  d <- marginal_sites_data()
  fit <- marginal_sites_fit(d, as_read_csv(d$site))
  m <- marginal_sites(fit = fit)
  expect_identical(m, marginal_sites(d, d$site))
  expect_identical(m$standardized, marginal_sites_counts)
  # The fit stores the sites as a factor, with its levels in the order of
  # this session's collation (#170), and the note names the two levels the
  # model does not have in that order.
  unseen <- intersect(levels(fit$data$site), c("\u00c9vry", "Sept-\u00celes"))
  expect_length(unseen, 2L)
  expect_match(m$pretest_sensitivity$note, "leaves out 2 who", fixed = TRUE)
  expect_match(m$pretest_sensitivity$note, paste0("(site: ", paste(unseen, collapse = ", "), ")"),
               fixed = TRUE)
  # A fit that stores the sites as character, as fits made before #170 did,
  # takes them as the data have them too: it does not stop, it gives the
  # same results, and its note names those levels in the C order.
  old_fit <- stored_as_character(fit, "site")
  expect_identical(class(old_fit$data$site), "character")
  old <- marginal_sites(fit = old_fit)
  expect_identical(old$standardized, marginal_sites_counts)
  expect_equal(old$effects, m$effects, tolerance = 1e-12)
  expect_match(old$pretest_sensitivity$note, "(site: Sept-\u00celes, \u00c9vry)", fixed = TRUE)
})

# Cluster IDs that start with Zoo, parc, école, Lac, and Àrles, whose C
# order is Lac, Zoo, parc, Àrles, école. Converted through a native
# encoding that is not UTF-8, such IDs can lose their accented letters or
# be cut short, so that distinct IDs merge.
five_kinds_ids <- function(k) {
  sprintf("%s%02d", c("Zoo", "parc", "\u00e9cole", "Lac", "\u00c0rles")[seq_len(k) %% 5 + 1],
          seq_len(k))
}

# Each string as the hexadecimal digits of its bytes, which pass between
# sessions with different native encodings unchanged.
to_hex <- function(x) {
  vapply(x, function(s) paste(as.character(charToRaw(s)), collapse = ""), character(1),
         USE.NAMES = FALSE)
}

# What kind of session a second R process is, found there before the
# package is loaded: whether its native encoding is UTF-8 or takes several
# bytes to a character, and whether R takes e acute in that encoding (the
# byte e9 in Windows-1252 and in Latin-1) and in UTF-8 as the same text.
session_facts <- function() {
  e_utf8 <- rawToChar(as.raw(c(0xc3, 0xa9)))
  Encoding(e_utf8) <- "UTF-8"
  e_native <- rawToChar(as.raw(0xe9))
  list(utf8 = isTRUE(l10n_info()[["UTF-8"]]), mbcs = isTRUE(l10n_info()[["MBCS"]]),
       code_page = isTRUE(e_native == e_utf8))
}

# Runs `checks(input)` in a second R process started with the environment
# variables `env`, with the package as this session has it: loaded from its
# source by devtools::test(), or installed, under R CMD check. The process
# saves session_facts() before it loads the package. Returns those facts
# (NULL when the process did not start), whether it loaded the package,
# the result of the checks (NULL when they did not finish), and what the
# process printed.
run_in_new_session <- function(env, checks, input) {
  rscript <- file.path(R.home("bin"), if (.Platform$OS.type == "windows") "Rscript.exe" else "Rscript")
  path <- getNamespaceInfo(asNamespace("solomonR"), "path")
  dir <- withr::local_tempdir()
  files <- file.path(dir, c("input.rds", "facts.rds", "loaded.rds", "result.rds", "checks.R"))
  saveRDS(input, files[1])
  load <- if (file.exists(file.path(path, "R", "solomon_inputs.R"))) {
    sprintf("suppressMessages(pkgload::load_all(%s, quiet = TRUE, helpers = FALSE))", deparse(path))
  } else {
    sprintf("suppressPackageStartupMessages(library(solomonR, lib.loc = %s))", deparse(dirname(path)))
  }
  writeLines(c(
    sprintf(".libPaths(%s)", paste(deparse(.libPaths()), collapse = " ")),
    "files <- commandArgs(TRUE)",
    paste("facts <-", paste(deparse(session_facts), collapse = "\n")),
    "saveRDS(facts(), files[2])",
    load,
    "saveRDS(TRUE, files[3])",
    paste("checks <-", paste(deparse(checks), collapse = "\n")),
    "saveRDS(checks(readRDS(files[1])), files[4])"
  ), files[5])
  output <- if (file.exists(rscript)) {
    withr::with_envvar(c(env, R_TESTS = NA), suppressWarnings(system2(
      rscript, c("--vanilla", shQuote(files[5]), shQuote(files[1:4])), stdout = TRUE, stderr = TRUE
    )))
  }
  list(facts = if (file.exists(files[2])) readRDS(files[2]), loaded = file.exists(files[3]),
       result = if (file.exists(files[4])) readRDS(files[4]), output = output)
}

# The result of the checks of run_in_new_session(), or NULL after a failure
# that shows what the process printed, when it could not load the package
# or stopped. `session` names the session, for the message.
checks_result <- function(run, session) {
  if (!run$loaded) {
    fail(paste(c(paste0("A session started with ", session, " could not load solomonR:"),
                 run$output), collapse = "\n"))
  } else if (is.null(run$result)) {
    fail(paste(c(paste0("The session started with ", session, " stopped:"), run$output),
               collapse = "\n"))
  }
  run$result
}

# The checks that the test after them runs in a session started with
# LC_ALL=C, whose native encoding is not UTF-8. The accented text reaches it
# as the hexadecimal digits of its bytes in UTF-8, and is rebuilt there as
# those bytes marked as native, which is how read.csv() returns a UTF-8
# file's text in such a session. It goes back in the same way, so that
# nothing is converted between the two sessions.
non_utf8_checks <- function(input) {
  from_hex <- function(h) {
    vapply(h, function(s) {
      rawToChar(as.raw(strtoi(substring(s, seq(1, nchar(s), 2), seq(2, nchar(s), 2)), 16L)))
    }, character(1), USE.NAMES = FALSE)
  }
  to_hex <- function(x) {
    vapply(x, function(s) paste(as.character(charToRaw(s)), collapse = ""), character(1),
           USE.NAMES = FALSE)
  }
  sorted <- function(x) {
    s <- solomonR:::.sort_c(x)
    list(hex = to_hex(s), marks = Encoding(s))
  }
  marked <- function(h, mark) {
    x <- from_hex(h)
    Encoding(x) <- mark
    x
  }
  perm <- function(d, cluster) {
    fit <- suppressWarnings(solomonR::fit_solomon_glm(
      d$y, d$treat, d$pretested, d$y_pre, robust = "CR2", cluster = cluster
    ))
    solomonR::perm_solomon(fit, "ATE (avg over pretest)", reps = 199, seed = 4179,
                           return_dist = TRUE)
  }
  out <- list()
  out$sort_c <- sorted(from_hex(input$ids))
  # The same IDs marked as UTF-8, as packages that read files as UTF-8
  # mark their text, and, in their Latin-1 bytes, marked as Latin-1.
  out$utf8 <- sorted(marked(input$ids, "UTF-8"))
  out$latin1 <- sorted(marked(input$ids_latin1, "latin1"))
  # The bytes of e acute in UTF-8, marked as native and as UTF-8.
  native <- from_hex("c3a9")
  utf8 <- marked("c3a9", "UTF-8")
  out$ties <- list(equal = native == utf8, sorted = lapply(
    list(c(native, utf8), c(utf8, native)), sorted
  ))
  out$perm <- lapply(input$cluster_data, function(d) {
    list(ids = perm(d, from_hex(d$cluster)), labels = perm(d, d$label))
  })
  m <- input$missing_data
  tab <- solomonR::check_solomon_missing(
    m$y_post, m$treat, m$pretested, m$y_pre, covariates = data.frame(site = from_hex(m$site))
  )$covariates$site
  out$missing <- list(level = to_hex(tab$level), marks = Encoding(tab$level),
                      rest = tab[names(tab) != "level"])
  g <- input$marginal_data
  fit <- suppressWarnings(solomonR::fit_solomon_glm(
    g$y, g$treat, g$pretested, g$y_pre, covariates = data.frame(site = from_hex(g$site)),
    family = stats::binomial()
  ))
  mg <- solomonR::marginal_solomon(fit, method = "delta", pretest_center = "observed")
  out$marginal <- list(
    standardized = mg$standardized,
    note = grepl(from_hex(input$note), mg$pretest_sensitivity$note, fixed = TRUE, useBytes = TRUE),
    effects = Filter(is.numeric, mg$effects)
  )
  out
}

test_that("accented text keeps its values in a session whose encoding is not UTF-8 (#179)", {
  # Such a session (one started with LC_ALL=C, for instance) gets text read
  # from a UTF-8 file with read.csv() as UTF-8 bytes marked as native.
  # Converting it to UTF-8 there would alter it. The results must be those
  # of this session, which must be a UTF-8 one. Text marked as UTF-8 or as
  # Latin-1 must come in the C order there too, with the accented letters
  # after the others.
  skip_on_cran()
  skip_if_not(isTRUE(l10n_info()[["UTF-8"]]), "The session's locale is not UTF-8.")

  ids <- five_kinds_ids(40)
  cluster_data <- lapply(c(A = "A", B = "B"), function(design) {
    d <- collation_data(design, ids = ids)
    d$label <- c_order_labels(d$cluster)
    d
  })
  missing <- collation_missing_data()
  missing$site <- accented_sites(missing$site)
  marginal <- marginal_sites_data()
  hexed <- function(d, column) {
    d[[column]] <- to_hex(d[[column]])
    d
  }
  input <- list(
    ids = to_hex(unique(ids)), ids_latin1 = to_hex(iconv(unique(ids), "UTF-8", "latin1")),
    cluster_data = lapply(cluster_data, hexed, "cluster"),
    missing_data = hexed(missing, "site"), marginal_data = hexed(marginal, "site"),
    note = to_hex("(site: Sept-\u00celes, \u00c9vry)")
  )
  run <- run_in_new_session(c(LC_ALL = "C"), non_utf8_checks, input)
  skip_if(is.null(run$facts), "R could not be started with LC_ALL=C.")
  skip_if(run$facts$utf8, "A session started with LC_ALL=C is a UTF-8 session here.")
  res <- checks_result(run, "LC_ALL=C")
  if (!is.null(res)) {
    # .sort_c() returns the IDs with their own bytes and mark, in the C
    # order, as text marked as native, as UTF-8, and as Latin-1.
    in_c_order <- sort(unique(ids), method = "radix")
    expect_identical(res$sort_c$hex, to_hex(in_c_order))
    expect_identical(res$sort_c$marks, rep("unknown", 40))
    expect_identical(res$utf8, list(hex = to_hex(in_c_order), marks = Encoding(in_c_order)))
    latin1 <- iconv(in_c_order, "UTF-8", "latin1")
    expect_identical(res$latin1, list(hex = to_hex(latin1), marks = Encoding(latin1)))
    # The same bytes marked as native and as UTF-8 are two values where ==
    # takes them as two, as it does in a C session, the one marked UTF-8
    # first whichever comes first.
    for (sorted in res$ties$sorted) {
      if (res$ties$equal) {
        expect_length(sorted$hex, 1L)
      } else {
        expect_identical(sorted, list(hex = c("c3a9", "c3a9"), marks = c("UTF-8", "unknown")))
      }
    }
    # perm_solomon() gives the result of zero-padded labels in the C order
    # of the IDs in that session, and the p-value of this session, with
    # statistics equal to rounding error.
    for (design in c("A", "B")) {
      r <- res$perm[[design]]
      expect_identical(r$ids, r$labels)
      here <- collation_perm(collation_fit(cluster_data[[design]]))
      expect_identical(r$ids$p_perm, here$p_perm)
      expect_equal(r$ids, here, tolerance = 1e-10)
    }
    # check_solomon_missing() lists the data's own levels in the C order,
    # with the table of this session.
    expect_identical(res$missing$level, to_hex(rep(c("Lac", "parc", "\u00e9cole"), 2)))
    expect_identical(res$missing$marks, rep("unknown", 6))
    here <- missing_table(missing, missing$site, NULL)
    expect_identical(res$missing$rest, here[names(here) != "level"])
    # marginal_solomon() standardizes over the participant from Montréal
    # and names the two levels the model does not have.
    expect_identical(res$marginal$standardized, marginal_sites_counts)
    expect_true(res$marginal$note)
    expect_equal(res$marginal$effects, Filter(is.numeric, marginal_sites(marginal, marginal$site)$effects),
                 tolerance = 1e-10)
  }
})

# Locales whose native encoding is a single-byte code page in which e acute
# is the byte e9 and A umlaut the byte c4 (Windows-1252 and Latin-1), by
# their names on Windows, macOS, and Linux.
code_page_locales <- c("English_United States.1252", "en_US.ISO8859-1", "en_US.iso88591",
                       "en_US.ISO-8859-1", "en_GB.ISO8859-1", "en_GB.iso88591",
                       "fr_FR.ISO8859-1", "fr_FR.iso88591", "de_DE.ISO8859-1", "de_DE.iso88591")

# TRUE when this session can take `loc` as its collation, a sign that the
# locale is installed.
locale_available <- function(loc) {
  old <- Sys.getlocale("LC_COLLATE")
  on.exit(Sys.setlocale("LC_COLLATE", old))
  nzchar(suppressWarnings(Sys.setlocale("LC_COLLATE", loc)))
}

# The checks that the last test runs in a session whose native encoding is
# such a code page. The data's text reaches it as the hexadecimal digits of
# its bytes, in the code page and in UTF-8, and is rebuilt there with the
# marks that the test gives it; the levels go back in UTF-8 in the same
# way.
code_page_checks <- function(input) {
  from_hex <- function(h) {
    vapply(h, function(s) {
      rawToChar(as.raw(strtoi(substring(s, seq(1, nchar(s), 2), seq(2, nchar(s), 2)), 16L)))
    }, character(1), USE.NAMES = FALSE)
  }
  to_hex <- function(x) {
    vapply(x, function(s) paste(as.character(charToRaw(s)), collapse = ""), character(1),
           USE.NAMES = FALSE)
  }
  marked <- function(h, mark) {
    x <- from_hex(h)
    Encoding(x) <- mark
    x
  }
  sorted <- function(x) {
    s <- solomonR:::.sort_c(x)
    list(hex = to_hex(s), marks = Encoding(s))
  }
  perm <- function(d, cluster) {
    fit <- suppressWarnings(solomonR::fit_solomon_glm(
      d$y, d$treat, d$pretested, d$y_pre, robust = "CR2", cluster = cluster
    ))
    solomonR::perm_solomon(fit, "ATE (avg over pretest)", reps = 199, seed = 4179,
                           return_dist = TRUE)
  }
  out <- list()
  # e acute in the code page, in UTF-8, and in Latin-1, and A umlaut in the
  # code page.
  e_native <- marked("e9", "unknown")
  e_utf8 <- marked("c3a9", "UTF-8")
  e_latin1 <- marked("e9", "latin1")
  a_native <- marked("c4", "unknown")
  out$sort_c <- lapply(list(c(e_native, e_utf8, a_native), c(e_utf8, e_native, a_native),
                            c(a_native, e_native, e_latin1), c(a_native, e_latin1, e_native)),
                       sorted)
  # A grave in the code page (c0), in UTF-8 (c3 80), and in Latin-1 (c0,
  # which is c3 80 in UTF-8), and A acute in the code page (c1).
  grave_native <- marked("c0", "unknown")
  grave_utf8 <- marked("c380", "UTF-8")
  grave_latin1 <- marked("c0", "latin1")
  acute_native <- marked("c1", "unknown")
  out$first_bytes <- lapply(list(c(grave_utf8, acute_native, grave_native),
                                 c(grave_native, acute_native, grave_utf8),
                                 c(grave_latin1, acute_native, grave_native)),
                            sorted)
  # The bytes of e acute in UTF-8 marked as native, which is other text in
  # the code page, and marked as UTF-8, sorted under this session's
  # collation, that of the code page's locale.
  tie_native <- marked("c3a9", "unknown")
  tie_utf8 <- marked("c3a9", "UTF-8")
  out$ties <- list(equal = tie_native == tie_utf8, sorted = lapply(
    list(c(tie_native, tie_utf8), c(tie_utf8, tie_native)), sorted
  ))
  # The clusters, as the IDs' order in UTF-8, and perm_solomon(), with the
  # rows as built and in reverse order, and with zero-padded labels.
  out$perm <- lapply(input$cluster_data, function(d) {
    cluster <- marked(d$cluster, "unknown")
    cluster[d$first] <- marked(d$cluster_utf8[d$first], "UTF-8")
    back <- rev(seq_len(nrow(d)))
    list(
      levels = lapply(list(cluster, cluster[back]), function(x) {
        to_hex(enc2utf8(solomonR:::.sort_c(x)))
      }),
      as_built = perm(d, cluster), reversed = perm(d[back, ], cluster[back]),
      labels = perm(d, d$label)
    )
  })
  m <- input$missing_data
  site <- marked(m$site, "unknown")
  site[m$first] <- marked(m$site_utf8[m$first], "UTF-8")
  out$missing <- lapply(list(as_built = seq_len(nrow(m)), reversed = rev(seq_len(nrow(m)))),
                        function(rows) {
    tab <- solomonR::check_solomon_missing(
      m$y_post[rows], m$treat[rows], m$pretested[rows], m$y_pre[rows],
      covariates = data.frame(site = site[rows])
    )$covariates$site
    list(level = to_hex(enc2utf8(tab$level)), rest = tab[names(tab) != "level"])
  })
  out
}

test_that("the order of the rows does not matter in a single-byte code page (#179)", {
  # In a session whose native encoding is Windows-1252 (as under R 4.1 on
  # Windows) or Latin-1, é is the byte e9 and Ä the byte c4 in that
  # encoding, and R takes é in the code page and é marked as UTF-8 (c3 a9)
  # or as Latin-1 as one value. A value is placed by the smallest key among
  # the forms in which it appears, so école, which one row of each cluster
  # or site has in UTF-8, comes before Ärles (c4) whichever of its forms
  # comes first in the data. À, whose form in the code page (c0) comes
  # before its form in UTF-8 (c3 80), is placed by the former. The same
  # bytes marked as native and as UTF-8 are two values there, which the
  # marks order, not the session's collation. The test is skipped on CRAN
  # and where no such session can be started.
  skip_on_cran()
  loc <- Find(locale_available, code_page_locales)
  skip_if(is.null(loc), "No locale with such a code page is available.")

  # Cluster IDs Ärles01, école02, Ärles03, ...; in each école cluster, the
  # first row has the ID in UTF-8 and the others in the code page.
  ids <- sprintf("%s%02d", c("\u00e9cole", "\u00c4rles")[seq_len(40) %% 2 + 1], seq_len(40))
  in_order <- c(ids[startsWith(ids, "\u00e9")], ids[startsWith(ids, "\u00c4")])
  cluster_data <- lapply(c(A = "A", B = "B"), function(design) {
    d <- collation_data(design, ids = ids)
    d$first <- !duplicated(d$cluster) & startsWith(d$cluster, "\u00e9")
    d$label <- sprintf("id%02d", match(d$cluster, in_order))
    d$cluster_utf8 <- to_hex(d$cluster)
    d$cluster <- to_hex(iconv(d$cluster, "UTF-8", "latin1"))
    d
  })
  # The sites école, Ärles, and Lac; the first row from école has it in
  # UTF-8.
  missing <- collation_missing_data()
  site <- unname(c(north = "\u00e9cole", South = "\u00c4rles", west = "Lac")[missing$site])
  missing$first <- seq_along(site) == match("\u00e9cole", site)
  missing$site_utf8 <- to_hex(site)
  missing$site <- to_hex(iconv(site, "UTF-8", "latin1"))

  session <- paste0("LC_ALL=", loc)
  run <- run_in_new_session(c(LC_ALL = loc), code_page_checks,
                            list(cluster_data = cluster_data, missing_data = missing))
  skip_if(is.null(run$facts), paste0("R could not be started with ", session, "."))
  skip_if(run$facts$utf8 || run$facts$mbcs || !run$facts$code_page,
          paste0("A session started with ", session, " does not have such a code page."))
  res <- checks_result(run, session)
  if (!is.null(res)) {
    # é, then Ä, each as it first appears, whichever form of é comes first.
    expect_identical(res$sort_c, list(
      list(hex = c("e9", "c4"), marks = c("unknown", "unknown")),
      list(hex = c("c3a9", "c4"), marks = c("UTF-8", "unknown")),
      list(hex = c("e9", "c4"), marks = c("unknown", "unknown")),
      list(hex = c("e9", "c4"), marks = c("latin1", "unknown"))
    ))
    # À, then Á (c1), each as it first appears: À is placed by its form in
    # the code page (c0), whose bytes come before those of its form in
    # UTF-8 (c3 80), whichever of its forms comes first and whatever its
    # marks.
    expect_identical(res$first_bytes, list(
      list(hex = c("c380", "c1"), marks = c("UTF-8", "unknown")),
      list(hex = c("c0", "c1"), marks = c("unknown", "unknown")),
      list(hex = c("c0", "c1"), marks = c("latin1", "unknown"))
    ))
    # The same bytes marked as native and as UTF-8 are two values there, the
    # one marked UTF-8 first whichever comes first. The collation of the
    # code page's locale (unlike C, on Windows, for instance) does not
    # decide it.
    expect_false(res$ties$equal)
    for (sorted in res$ties$sorted) {
      expect_identical(sorted, list(hex = c("c3a9", "c3a9"), marks = c("UTF-8", "unknown")))
    }
    # The clusters come in the order école02, ..., école40, Ärles01, ...,
    # with the rows as built and reversed, and perm_solomon() gives the
    # result of the labels, with the same p-value when the rows are
    # reversed and statistics equal to rounding error.
    for (design in c("A", "B")) {
      r <- res$perm[[design]]
      for (levels in r$levels) expect_identical(levels, to_hex(in_order))
      expect_false(r$as_built$exact)
      expect_identical(r$as_built, r$labels)
      expect_identical(r$reversed$p_perm, r$as_built$p_perm)
      expect_equal(r$reversed, r$as_built, tolerance = 1e-10)
    }
    # check_solomon_missing() lists Lac, école, Ärles, with the same table
    # for the rows as built and reversed.
    expect_identical(res$missing$as_built$level, to_hex(rep(c("Lac", "\u00e9cole", "\u00c4rles"), 2)))
    expect_identical(res$missing$reversed, res$missing$as_built)
  }
})
