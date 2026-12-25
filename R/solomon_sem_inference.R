# Satterthwaite inference for the contrasts of fit_solomon_sem() (issue #117).
#
# lavaan's tests are z tests, whose standard errors use the maximum
# likelihood variances, with divisor n. The functions below give each
# contrast an unbiased or corrected variance and a t reference instead. The
# definitions are those of the protocol posted on issue #117. Everything is
# computed from the lavaan fit alone: its data, its group labels, and its
# estimates, which are not re-estimated.

# The seven contrasts as weights on the posttest means of the four groups
# (rows as in .sem_defined_names).
.sem_contrast_weights <- rbind(
  "ATE (avg over pretest)" = c(P1 = 0.5, P0 = -0.5, U1 = 0.5, U0 = -0.5),
  "Pretest x Treatment" = c(1, -1, -1, 1),
  "Treatment | pretested" = c(1, -1, 0, 0),
  "Treatment | unpretested" = c(0, 0, 1, -1),
  "Pretest effect | control" = c(0, 1, 0, -1),
  "Pretest effect | treated" = c(1, 0, -1, 0),
  "Pretest main effect" = c(0.5, 0.5, -0.5, -0.5)
)

# The standard errors and degrees of freedom of the contrasts of the lavaan
# fit `fit` of fit_solomon_sem(), one per name in `contrast`, under
# Satterthwaite inference. The ANCOVA mode is recognized by its pretest.
# `estimator` ("MLR" or "ML") and `equal_var` are those of the fit.
.sem_satterthwaite <- function(fit, contrast, estimator, equal_var) {
  if ("y_pre" %in% lavaan::lavNames(fit, "ov")) {
    d <- .sem_complete_cases(fit)
    out <- .sem_ancova_satterthwaite(d$y, d$x, d$group, .sem_ancova_coef(fit), estimator, equal_var)
    return(list(std.error = out$std.error, df = out$df))
  }
  .sem_mean_satterthwaite(
    lapply(.sem_group_data(fit), function(g) .present(g[, "y_post"])),
    .sem_contrast_weights[contrast, , drop = FALSE],
    pooled = identical(estimator, "ML") && isTRUE(equal_var)
  )
}

.present <- function(x) x[!is.na(x)]

# The data of a lavaan fit, a matrix for each group, named by the group.
.sem_group_data <- function(fit) {
  d <- lavaan::lavInspect(fit, "data")
  names(d) <- lavaan::lavInspect(fit, "group.label")
  d
}

# The participants of the ANCOVA fit with both scores: the posttests `y`, the
# pretests `x` as lavaan had them (centered), and the `group`.
.sem_complete_cases <- function(fit) {
  d <- .sem_group_data(fit)
  group <- rep(names(d), vapply(d, nrow, 1L))
  d <- do.call(rbind, d)
  both <- !is.na(d[, "y_post"]) & !is.na(d[, "y_pre"])
  list(y = unname(d[both, "y_post"]), x = unname(d[both, "y_pre"]), group = group[both])
}

# The adjusted means and the common slope of the ANCOVA fit.
.sem_ancova_coef <- function(fit) {
  pt <- lavaan::parTable(fit)
  labels <- c("mu_P1", "mu_P0", "beta_pre")
  stats::setNames(pt$est[match(labels, pt$label)], labels)
}

# The four-group model. `y` lists the posttests of the groups and `weights`
# holds a contrast in each row, with a column for each group.
#
# Each group mean has the variance s_g^2 / n_g, with s_g^2 the unbiased
# variance (divisor n_g - 1), and each contrast has Welch-Satterthwaite
# degrees of freedom (Satterthwaite, 1946; Welch, 1947), so a contrast of two
# groups is t.test(var.equal = FALSE). With `pooled`, for maximum likelihood
# with equal variances, the variance is the pooled one, with N - 4 degrees of
# freedom, and the test is the exact t test of that model.
.sem_mean_satterthwaite <- function(y, weights, pooled = FALSE) {
  n <- lengths(y)[colnames(weights)]
  s2 <- vapply(y, stats::var, 0)[colnames(weights)]
  df <- rep(sum(n - 1), nrow(weights))
  if (pooled) s2[] <- sum((n - 1) * s2) / sum(n - 1)
  parts <- sweep(weights^2, 2, s2 / n, "*")
  if (!pooled) df <- apply(parts, 1, .welch_df, df = n - 1)
  list(std.error = unname(sqrt(rowSums(parts))), df = unname(df))
}

# The ANCOVA mode: the treatment effect in the pretested groups, the first
# adjusted mean minus the second, from the participants with both scores.
#
# The model is generalized least squares with a residual variance for each
# group and a common slope. The small-sample corrections are those of
# Ozenne et al. (2020), as the protocol on issue #117 states them for each
# group. With x_i a participant's row of the design (the two groups and the
# pretest), W the inverse residual variances, V = (X'WX)^-1, and the leverage
# h_ii = x_i'V x_i / sigma_g^2:
#
# - the corrected variances solve sigma_g^2 = sum(e_i^2) / (n_g - sum(h_ii)),
#   the sums over group g, by fixed-point iteration, with the residuals e_i
#   at lavaan's estimates;
# - n_g - sum(h_ii) is the group's effective sample size;
# - under ML the variance of the contrast is c'Vc, and under MLR it is the
#   sandwich sum((a_i / sigma_g^2)^2 e_i^2 / (1 - h_ii)), with a = XVc;
# - in both cases df = v^2 / sum(v_g^2 / n_g^c), the delta method for v = c'Vc
#   with Var(sigma_g^2) = 2 sigma_g^4 / n_g^c, where v_g is group g's part of
#   v and n_g^c its effective sample size.
#
# With `equal_var` the two groups share one variance, which makes both
# formulas those of ordinary least squares with n - 3 degrees of freedom:
# under ML the classical analysis of covariance, and under MLR its HC2
# standard error. The protocol states no inference for that last case
# (MLR with equal variances): the reading here is that of the study's plan,
# listed for the maintainer on issue #117.
#
# The pretest is standardized for the arithmetic only: the contrast's
# variance and degrees of freedom do not depend on its center or its unit.
.sem_ancova_satterthwaite <- function(y, x, group, coef, estimator, equal_var,
                                      tol = 1e-12, max_iter = 500L) {
  treated <- group == "P1"
  e2 <- (y - ifelse(treated, coef[["mu_P1"]], coef[["mu_P0"]]) - coef[["beta_pre"]] * x)^2
  if (!isTRUE(stats::sd(x) > 0)) {
    .stop_sem_satterthwaite("the pretest does not vary among the participants with both scores")
  }
  X <- cbind(P1 = as.numeric(treated), P0 = as.numeric(!treated),
             y_pre = (x - mean(x)) / stats::sd(x))
  contrast <- c(1, -1, 0)
  # The variance of each participant: one for each group, or a common one.
  part <- if (isTRUE(equal_var)) rep(1L, length(y)) else ifelse(treated, 1L, 2L)
  sums <- function(z) as.numeric(rowsum(z, part))
  n <- sums(rep(1, length(y)))
  rss <- sums(e2)

  at <- function(sigma2) {
    w <- 1 / sigma2[part]
    V <- tryCatch(chol2inv(chol(crossprod(X * sqrt(w)))), error = function(e) NULL)
    if (is.null(V) || !all(is.finite(V))) {
      .stop_sem_satterthwaite(paste(
        "the slope of the pretest cannot be estimated from the participants with both",
        "scores, because the pretest does not vary within the groups"
      ))
    }
    hat <- rowSums((X %*% V) * X) * w
    n_c <- n - sums(hat)
    if (!all(n_c > 1 - .hc3_leverage_limit)) {
      .stop_sem_satterthwaite(paste(
        "a group's effective sample size, its number of participants with both scores less",
        "the sum of their leverages, is not above 0, so the group's variance cannot be estimated"
      ))
    }
    list(V = V, w = w, hat = hat, n_c = n_c)
  }

  sigma2 <- rss / n
  converged <- FALSE
  for (i in seq_len(max_iter)) {
    if (!all(is.finite(sigma2) & sigma2 > 0)) {
      .stop_sem_satterthwaite("the model fits a group exactly, so its residual variance is 0")
    }
    new <- rss / at(sigma2)$n_c
    converged <- max(abs(new / sigma2 - 1)) < tol
    sigma2 <- new
    if (converged) break
  }
  if (!converged) {
    .stop_sem_satterthwaite(sprintf(
      "the corrected residual variances did not converge in %d iterations", max_iter
    ))
  }

  s <- at(sigma2)
  a2 <- drop(X %*% (s$V %*% contrast))^2
  v_part <- sums(a2 * s$w)
  v <- sum(v_part)
  df <- v^2 / sum(v_part^2 / s$n_c)
  if (identical(estimator, "MLR")) {
    if (any(s$hat > .hc3_leverage_limit)) {
      .stop_sem_satterthwaite(paste(
        "a participant's leverage is 1, so the model fits that participant exactly and the",
        "corrected robust standard error is undefined"
      ))
    }
    v <- sum(a2 * s$w^2 * e2 / (1 - s$hat))
  }
  list(std.error = sqrt(v), df = df, sigma2 = sigma2, n_c = s$n_c, iterations = i)
}

# The refusal of Satterthwaite inference in the ANCOVA mode when a group has
# too little information for it.
.stop_sem_satterthwaite <- function(reason) {
  stop(structure(
    class = c("solomonR_sem_satterthwaite_error", "error", "condition"),
    list(message = paste0(
      "Satterthwaite inference cannot be computed for the ANCOVA mode: ", reason, ". ",
      "`inference = \"wald\"` gives lavaan's large-sample z test, whose error rates in groups ",
      "this small are not known."
    ), call = NULL)
  ))
}

# Stops before the fit when a group cannot give a variance: lavaan needs at
# least two participants in each group whose posttests, and in the ANCOVA
# mode whose pretests, differ, and it stops otherwise with a message about
# its own data. `values` lists the scores by their name in the message.
.check_sem_groups <- function(values, group) {
  for (what in names(values)) {
    distinct <- tapply(values[[what]], group, function(v) length(unique(.present(v))),
                       default = 0L)
    few <- names(distinct)[distinct < 2L]
    if (length(few)) {
      stop(sprintf(paste0(
        "fit_solomon_sem() estimates the variance of the %s in each group, so each group ",
        "needs at least two participants whose %ss differ. This is not so in the %s group%s; ",
        "see validate_solomon()."
      ), what, what, .series_and(.sem_group_names[few]), if (length(few) > 1L) "s" else ""),
      call. = FALSE)
    }
  }
}

.sem_group_names <- c(P1 = "pretested treatment", P0 = "pretested control",
                      U1 = "unpretested treatment", U0 = "unpretested control")

# The pretested participants in the ANCOVA mode with one of the two scores:
# `no_pretest` have a posttest and no pretest, and `no_posttest` have a
# pretest and no posttest.
.sem_incomplete <- function(y_post, y_pre) {
  c(no_pretest = sum(!is.na(y_post) & is.na(y_pre)),
    no_posttest = sum(is.na(y_post) & !is.na(y_pre)))
}

# The inference that the ANCOVA mode can give with these participants, and
# the classed messages that say what was done with them. Full-information
# maximum likelihood keeps a participant without a pretest, for whom the
# corrections of Ozenne et al. (2020) have no derivation, so the inference is
# then lavaan's Wald inference. A participant without a posttest adds nothing
# to the contrast, and the Satterthwaite computation leaves them out.
.sem_ancova_inference <- function(inference, incomplete, n_complete) {
  no_pre <- incomplete[["no_pretest"]]
  no_post <- incomplete[["no_posttest"]]
  satt <- identical(inference, "satterthwaite")
  if (no_pre > 0L) {
    .sem_message("solomonR_sem_fiml_message", paste0(
      if (no_pre == 1L) {
        "1 pretested participant has a posttest and no pretest. Full-information maximum "
      } else {
        sprintf(paste("%d pretested participants have a posttest and no pretest.",
                      "Full-information maximum "), no_pre)
      },
      "likelihood keeps ", if (no_pre == 1L) "this participant" else "them",
      " in the ANCOVA mode, which assumes that the pretest is missing at random. See ",
      "\"Missing pretests\" in ?fit_solomon_sem."
    ))
    if (satt) {
      .sem_message("solomonR_sem_wald_fallback_message", paste0(
        "The inference is therefore lavaan's Wald inference (z tests; `df` is Inf), as with ",
        "`inference = \"wald\"`: Satterthwaite inference is not derived for incomplete ",
        "pretests. For Satterthwaite inference, analyze the participants with both scores."
      ))
    }
    return("wald")
  }
  if (satt && no_post > 0L) {
    .sem_message("solomonR_sem_complete_cases_message", sprintf(paste0(
      "%s a pretest and no posttest. The Satterthwaite inference is computed from the %d ",
      "participants with both scores; the pretest%s of the other%s do%s not change the ",
      "estimated treatment effect."
    ), if (no_post == 1L) "1 pretested participant has" else
      sprintf("%d pretested participants have", no_post),
    n_complete, if (no_post == 1L) "" else "s", if (no_post == 1L) "" else "s",
    if (no_post == 1L) "es" else ""))
  }
  inference
}

.sem_message <- function(class, text) {
  message(structure(
    class = c(class, "message", "condition"),
    list(message = paste0(text, "\n"), call = NULL)
  ))
}

# The inference that a result of fit_solomon_sem() holds. A result saved
# before the argument existed holds lavaan's Wald inference.
.sem_inference <- function(fit) {
  if (is.null(fit[["inference"]])) "wald" else fit[["inference"]]
}

# Whether Satterthwaite inference was asked for and Wald inference was
# given, because the ANCOVA mode kept participants without a pretest.
.sem_fell_back <- function(fit) {
  identical(.sem_inference(fit), "wald") && identical(fit[["inference_requested"]], "satterthwaite")
}

# Which test a result of fit_solomon_sem() holds: "wald" for lavaan's z test;
# in the four-group model "welch", or "pooled" for maximum likelihood with
# equal variances; and in the ANCOVA mode "ozenne" for the corrections of
# Ozenne et al. (2020), "ancova" for maximum likelihood with equal variances,
# which is the classical analysis of covariance, and "hc2" for MLR with equal
# variances. The print, the report, and the figures name the test from it.
.sem_test <- function(fit) {
  if (!identical(.sem_inference(fit), "satterthwaite")) return("wald")
  # Without a stored name, the estimator is that of the lavaan fit.
  estimator <- fit[["estimator"]]
  if (is.null(estimator) && !is.null(fit[["fit"]])) {
    estimator <- .sem_lavaan_estimator(fit[["fit"]])
  }
  ml <- identical(estimator, "ML")
  equal <- isTRUE(fit$equal_var)
  if (identical(fit$mode, "ancova_pretested")) {
    if (!equal) "ozenne" else if (ml) "ancova" else "hc2"
  } else if (equal && ml) {
    "pooled"
  } else {
    "welch"
  }
}

# The inference as the caption of a figure names it.
.sem_inference_label <- function(fit) {
  paste("structural equation model;", switch(
    .sem_test(fit),
    wald = "lavaan Wald inference",
    welch = "Satterthwaite inference (Satterthwaite, 1946; Welch, 1947)",
    pooled = "t tests on the pooled variance",
    ozenne = "Satterthwaite inference (Ozenne et al., 2020)",
    ancova = "t test of the analysis of covariance",
    hc2 = "t test with an HC2-type standard error"
  ))
}

# The line of the print that names the inference.
.sem_print_inference <- function(fit) {
  text <- switch(
    .sem_test(fit),
    wald = "Wald (lavaan; large-sample normal reference)",
    welch = paste("Satterthwaite (Satterthwaite, 1946; Welch, 1947; unbiased variance in each",
                  "group)"),
    pooled = "Satterthwaite; with equal variances, t tests on the pooled variance",
    ozenne = "Satterthwaite (Ozenne et al., 2020; small-sample corrections in each group)",
    ancova = "Satterthwaite; with equal variances, the t test of the analysis of covariance",
    hc2 = "Satterthwaite; with equal variances, a t test with an HC2-type standard error"
  )
  if (.sem_fell_back(fit)) {
    text <- paste0(text, ", not the Satterthwaite inference asked for: the model keeps ",
                   "pretested participants without a pretest")
  }
  .wrap_lines(paste("Inference:", text), exdent = 2)
}
