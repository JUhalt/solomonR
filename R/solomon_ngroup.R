# Solomon N-group designs (issue #45): k treatments and a control, each with
# and without a pretest, giving 2(k + 1) groups (Steyn, 2009). The joint
# model of fit_solomon_glm() is fitted with one indicator per treatment, and
# the four Solomon contrasts are estimated for each comparison, with
# omnibus tests (the small-sample tests of Pustejovsky and Tipton, 2018,
# for the linear model with HC3 standard errors; see the omnibus block of
# .fit_solomon_ngroup()) and a multiplicity adjustment within each family
# of comparisons (Holm, 1979, by default).

# Classify the treatment argument of a fitting function.
#
# A 0/1 (or logical) indicator, or a factor or character vector with two
# conditions, describes a four-group design: `k = 1` and `treat` is returned
# as a 0/1 integer with NA kept. A factor or character vector with three or
# more conditions describes an N-group design: `k` treatments and the
# control named by `control`, with `condition` a factor whose first level
# is the control.
.solomon_conditions <- function(treat, control = NULL) {

  if (is.factor(treat) || is.character(treat)) {
    f <- droplevels(as.factor(treat))
    lev <- levels(f)

    if (length(lev) < 2L) {
      stop(
        "`treat` must contain at least two conditions; it contains ",
        if (length(lev)) paste0("only ", dQuote(lev, FALSE)) else "none",
        ".",
        call. = FALSE
      )
    }

    if (is.null(control)) {
      stop(
        "`treat` has the conditions ", paste(dQuote(lev, FALSE), collapse = ", "),
        ". Name the control condition with `control`.",
        call. = FALSE
      )
    }

    if (!is.atomic(control) || length(control) != 1L || is.na(control) ||
        !as.character(control) %in% lev) {
      stop(
        "`control` must be one of the conditions of `treat`: ",
        paste(dQuote(lev, FALSE), collapse = ", "), ".",
        call. = FALSE
      )
    }

    control <- as.character(control)
    treatments <- setdiff(lev, control)

    if (length(treatments) == 1L) {
      return(list(
        k = 1L,
        treat = as.integer(f != control),
        control = control,
        treatments = treatments
      ))
    }

    return(list(
      k = length(treatments),
      condition = factor(as.character(f), levels = c(control, treatments)),
      control = control,
      treatments = treatments
    ))
  }

  if (!is.null(control) &&
      !(is.atomic(control) && length(control) == 1L && !is.na(control) &&
        isTRUE(suppressWarnings(as.numeric(control)) == 0))) {
    stop(
      "With a 0/1 `treat`, the control condition is 0; leave `control` unset.",
      call. = FALSE
    )
  }

  if (is.numeric(treat) && length(unique(stats::na.omit(treat))) > 2L) {
    stop(
      "`treat` has more than two values. For a design with several ",
      "treatments, give `treat` as a factor or character vector and name ",
      "the control condition with `control`.",
      call. = FALSE
    )
  }

  list(k = 1L, treat = .solomon_indicator(treat, "treat"))
}


# Stop with a clear message when a function that analyzes four-group
# designs receives a treatment with more than two conditions.
.stop_ngroup_unsupported <- function(treat, fun) {
  if ((is.factor(treat) || is.character(treat)) &&
      length(unique(stats::na.omit(as.character(treat)))) > 2L) {
    stop(structure(
      class = c("solomonR_ngroup_unsupported", "error", "condition"),
      list(
        message = paste0(
          "`", fun, "()` analyzes a Solomon four-group design: one treatment ",
          "and a control, each with and without a pretest. `treat` has ",
          length(unique(stats::na.omit(as.character(treat)))), " conditions. ",
          "Use `fit_solomon_glm(..., control = )` for designs with several ",
          "treatments, or analyze one treatment and the control at a time."
        ),
        call = NULL
      )
    ))
  }
  invisible(NULL)
}


# Comparison weights over the conditions (control first).
#
# `contrasts` is "control" (each treatment against the control), "pairwise"
# (every pair of conditions), or a named list of weight vectors named by
# condition. Each set of weights must sum to zero. Returns a matrix with one
# row per comparison and one column per condition.
.ngroup_weights <- function(contrasts, control, treatments) {

  lev <- c(control, treatments)
  unit <- function(plus, minus) {
    w <- stats::setNames(numeric(length(lev)), lev)
    w[plus] <- 1
    w[minus] <- -1
    w
  }

  if (is.character(contrasts)) {
    contrasts <- match.arg(contrasts, c("control", "pairwise"))
    rows <- lapply(treatments, function(t) unit(t, control))
    names(rows) <- paste(treatments, "vs", control)
    if (contrasts == "pairwise") {
      pairs <- utils::combn(treatments, 2L, simplify = FALSE)
      extra <- lapply(pairs, function(p) unit(p[1], p[2]))
      names(extra) <- vapply(pairs, function(p) paste(p[1], "vs", p[2]), character(1))
      rows <- c(rows, extra)
    }
    return(do.call(rbind, rows))
  }

  if (!is.list(contrasts) || !length(contrasts) || is.null(names(contrasts)) ||
      any(!nzchar(names(contrasts))) || anyDuplicated(names(contrasts))) {
    stop(
      "`contrasts` must be \"control\", \"pairwise\", or a list of weight ",
      "vectors with unique names, one per comparison.",
      call. = FALSE
    )
  }

  rows <- lapply(names(contrasts), function(nm) {
    w <- contrasts[[nm]]
    if (!is.numeric(w) || is.null(names(w)) || any(!is.finite(w))) {
      stop(
        "Contrast ", dQuote(nm, FALSE), " must be a numeric vector named by ",
        "condition, for example c(", deparse(treatments[1]), " = 1, ",
        deparse(control), " = -1).",
        call. = FALSE
      )
    }
    unknown <- setdiff(names(w), lev)
    if (length(unknown)) {
      stop(
        "Contrast ", dQuote(nm, FALSE), " names conditions not in `treat`: ",
        paste(dQuote(unknown, FALSE), collapse = ", "), ".",
        call. = FALSE
      )
    }
    if (anyDuplicated(names(w))) {
      stop("Contrast ", dQuote(nm, FALSE), " names a condition twice.", call. = FALSE)
    }
    full <- stats::setNames(numeric(length(lev)), lev)
    full[names(w)] <- w
    if (all(full == 0)) {
      stop("Contrast ", dQuote(nm, FALSE), " has no nonzero weights.", call. = FALSE)
    }
    if (abs(sum(full)) > 1e-8) {
      stop(
        "The weights of contrast ", dQuote(nm, FALSE), " sum to ",
        format(sum(full)), "; the weights of a comparison must sum to zero.",
        call. = FALSE
      )
    }
    full
  })
  names(rows) <- names(contrasts)
  do.call(rbind, rows)
}


# The names of the Solomon groups flagged by `sel`, as "Pretested, RP":
# `counts` is the table of analyzable participants, with one row per
# condition and the columns "1" (pretested) and "0" (unpretested).
.group_names <- function(counts, sel) {
  at <- which(sel, arr.ind = TRUE)
  sprintf(
    "%s, %s", c("1" = "Pretested", "0" = "Unpretested")[colnames(counts)[at[, 2]]],
    rownames(counts)[at[, 1]]
  )
}

# Stop when a coefficient of the fitted model is inestimable: an empty
# group, or a term collinear with the others. `empty` names the groups
# without an analyzable participant (.group_names()). Used by the four-group
# and the several-treatment paths of fit_solomon_glm(). With `noise`, the
# rounding error of each entry of the model matrix (.representation_error()),
# a term that is collinear with the others but for that error is collinear
# too (.collinear_positions()); `covariates` names the covariates' terms,
# which are checked last. The collinear columns are found and named by
# position, and only the pretest's own column (.pretest_column()) is
# called the pretest: the indicator of a factor's level can be named
# `pre_obs` too, as that of the level `_obs` of a factor `pre` is, in a
# model with a pretest or without one (issue #174).
.stop_inestimable <- function(fit, empty, noise = NULL, covariates = character()) {
  aliased <- which(is.na(stats::coef(fit)))
  if (!length(aliased) && !is.null(noise)) {
    aliased <- .collinear_positions(fit, noise, covariates)
  }
  if (!length(aliased)) return(invisible(NULL))
  if (length(empty)) {
    stop(
      "The model cannot be estimated because these groups have no analyzable ",
      "participants: ", paste(empty, collapse = "; "), ".",
      call. = FALSE
    )
  }
  terms <- names(stats::coef(fit))[aliased]
  terms[aliased %in% .pretest_column(fit)] <- "pre_obs (the pretest, `y_pre`)"
  stop(
    "The model cannot be estimated because these terms are collinear with ",
    "other terms of the model: ", paste(terms, collapse = ", "),
    ". A covariate or pretest that is constant, or that repeats another ",
    "term, causes this.",
    if (.repeats_indicator(fit)) {
      paste0(" One of the other terms is ", .missing_pretest_column, ", which marks the ",
             "pretested participants kept without a pretest (`missing_pretest = \"indicator\"`): ",
             "a factor level that only they have repeats it. `missing_pretest = \"drop\"` leaves ",
             "them out, and the level with them.")
    },
    call. = FALSE
  )
}

# Whether the indicator of a missing pretest is one of the terms that make
# the model `fit` collinear (issue #142): its column is a combination of the
# others, so the design keeps its rank without it. FALSE for a model without
# the indicator and for one of full rank. The column is found from its term,
# as .pretest_column() finds the pretest's.
.repeats_indicator <- function(fit) {
  term <- match(.missing_pretest_column, attr(stats::terms(fit), "term.labels"))
  if (is.na(term)) return(FALSE)
  X <- stats::model.matrix(fit)
  rank <- qr(X)$rank
  rank < ncol(X) && qr(X[, attr(X, "assign") != term, drop = FALSE])$rank == rank
}

# Under missing_pretest = "indicator", stop when a pretested group has
# participants in the model but none with a pretest (issue #142). The
# indicator then equals that group's column, or, when another pretested
# group has participants of both kinds, the group's pretest effect rests
# on the indicator's coefficient alone, estimated in the other groups.
# "drop" leaves such a group empty and stops in .stop_inestimable(); this
# stops as it does, naming the pretested groups that "drop" would leave
# empty. `counts` is the table of analyzable participants (.group_names())
# and `with_pretest` the same table of those with a pretest, or without
# one in an unpretested group. Pretested groups with no participant at
# all, and no other, are left to .stop_inestimable().
.stop_no_pretest <- function(counts, with_pretest) {
  none <- with_pretest == 0
  none[, colnames(counts) != "1"] <- FALSE
  if (!any(none & counts > 0)) return(invisible(NULL))
  stop(
    "The model cannot be fitted with `missing_pretest = \"indicator\"` ",
    "because these groups have no analyzable participants with a pretest: ",
    paste(.group_names(counts, none), collapse = "; "), ". Each pretested ",
    "group needs at least one, as it does with \"drop\".",
    call. = FALSE
  )
}

# The position of the pretest's column among the coefficients of `model`,
# a model of fit_solomon_glm(), or NA without a pretest. It is found from
# the pretest's term, `pre_obs`, as .scaled_columns() finds a column, not
# from the column's name, which the indicator of the level `_obs` of a
# factor `pre` shares (issue #174). No covariate can be named pre_obs
# (.solomon_reserved_names), so the term is the pretest's alone.
.pretest_column <- function(model) {
  term <- match("pre_obs", attr(stats::terms(model), "term.labels"))
  match(term, attr(stats::model.matrix(model), "assign"))
}

# The rounding error that each entry of the model matrix of the
# standardized model `fit` carries from the values the model was given, for
# .collinear_positions() (#137). `given` is the model as given, `scaling`
# comes from .covariate_scaling(), and `center` is the mean the pretest was
# centered at, NA without a pretest. A value x is stored with an error of up
# to |x| eps / 2, with eps = .Machine$double.eps, and a covariate computed
# from others, such as a time of testing that is the time of enrollment plus
# a delay, carries the errors of that computation, of the same order.
# Standardizing a covariate divides that error by the covariate's standard
# deviation and adds an error of its own, of up to the standardized value
# times eps / 2, and dividing the pretest by a power of two is exact. The
# error of entry (i, j) is therefore taken to be
#   eps (|x_ij| / s_j + |z_ij|),
# with x_ij the value as given, s_j the number column j was divided by (1
# for a column that is not standardized), and z_ij the value in `fit`. The
# pretest enters centered, but it was stored before centering, so its x_ij
# is the pretest as given, the centered value plus the center, in the
# pretested rows; the 0 of the unpretested rows is exact. The intercept,
# the treatment and pretest indicators, their interactions, and the
# indicators of factors hold 0s and 1s, exactly, and get eps (|x| + |z|)
# too. Returns a matrix of the dimensions of the model matrix.
.representation_error <- function(fit, given, scaling, center = NA_real_) {
  Z <- stats::model.matrix(fit)
  X <- stats::model.matrix(given)
  s <- rep(1, ncol(Z))
  if (length(scaling$means)) {
    columns <- .scaled_columns(fit, scaling)
    s[columns] <- scaling$scales
    if ("pre_obs" %in% names(columns) && is.finite(center)) {
      j <- columns[["pre_obs"]]
      X[, j] <- X[, j] + center * X[, match("pretested", colnames(X))]
    }
  }
  .Machine$double.eps * (sweep(abs(X), 2L, s, "/") + abs(Z))
}

# The terms of the standardized model `fit` that are collinear with the
# other terms but for the rounding error of the values the model was given
# (issue #137), from `noise`, the error of each entry of its model matrix
# (.representation_error()).
#
# Terms that are exactly collinear in the data as given, sum_j c_j x_j = 0
# with the intercept among the x_j, satisfy it once stored only up to their
# rounding errors: sum_j c_j x_j = r, with |r_i| <= sum_j |c_j| e_ij for the
# errors e_ij of the entries. Standardizing changes the units of the terms,
# not the relation. Regressed on the other terms, as glm()'s QR
# decomposition does in the metric of the fit's weights (the working
# weights, times the prior weights), a term k of the relation then has a
# residual of at most || r || / |c_k|, and its coefficients are those of
# the relation, b_kj = -c_j / c_k. So its residual is at most
#   B_k = || e_k + sum_j |b_kj| e_j ||,
# the rounding error the regression carries into term k from the terms it
# is regressed on: in the units of the terms as given, with coefficients
# beta_kj, entry i is eps (|x_ik| + sum_j |beta_kj| |x_ij|) / s_k, which
# grows with the coefficients and so with the spreads of the far terms
# relative to term k's own. A tolerance relative to each term's own spread,
# the same for every term, missed a time of testing that is the time of
# enrollment plus a delay, with the times as dates in seconds: the error of
# the times reached the delay amplified by their spreads relative to its
# spread, 1,200 times its own, and the fit went on to meaningless standard
# errors. A single tolerance large enough to cover that amplification
# would instead stop nearly collinear covariates near zero whenever another
# covariate lies far from zero, though glm() and master fit them.
#
# Centering a column at its weighted mean and multiplying it by the root
# of the weights round each entry too, by up to eps / 2 of the result
# each; the rounding of the root itself scales a whole row, which keeps a
# relation. So the error of entry (i, j) of the weighted, centered design,
# a_ij, is taken to be the representation error, weighted, plus eps |a_ij|.
#
# The residual must not carry a larger error of its own. The QR
# decomposition leaves the residual of term k in R_kk, but Householder QR
# is only backward stable: its R is the exact one of columns perturbed by
# a multiple of eps times their norms (Higham, 2002, chap. 19), and the
# perturbation reaches term k through the same coefficients, by up to
# about eps (||a_k|| + sum_j |b_kj| ||a_j||) times a factor that grows with
# the size of the design. A covariate that is twice the pretest indicator
# less 0.00111 times a covariate with a spread of 0.0057 (and 0.000174
# times a treatment indicator) gives that covariate coefficients of up to
# 3e5 in the standardized units, and in six groups of 51 its exact relation
# had an R_kk of 1.06 times 4 B_k, so that it went unnoticed until the
# omnibus test found its covariance singular. Adding a bound on that
# rounding, sqrt(m k) eps (||a_k|| + sum_j |b_kj| ||a_j||) for m rows and
# k columns, as ab2ddc1 did, stopped nested near-collinearity near zero
# that glm() and master fit at full rank, such as z2 = z1 + 1e-6 e1 and
# z3 = e1 + 1e-8 e2, whose coefficients sum to about 2e6: the residual of
# z3, 1.06e-8 of its norm, was within that bound, 6.9e-8, though it was
# three times 4 B_k, 3.4e-9. The residual is therefore computed from the
# stored columns rather than read from R_kk. The coefficients that the
# decomposition gives are refined three times (Higham, 2002, chap. 20):
# the residual a_k - sum_j b_kj a_j is accumulated in twice the working
# precision and rounded once (.accurate_residual(); Ogita, Rump, & Oishi,
# 2005), the least-squares correction for it is solved with the same
# decomposition, and the coefficients are updated. Each step multiplies
# the error of the coefficients by about eps times the condition number of
# the terms before k, which are not collinear, having been checked. What
# is left of the final residual in the span of those terms is removed, so
# that the residual is that of the stored values, to about eps times that
# condition number of its own size, without the decomposition's rounding.
# That rounding moves R_kk by at most a small multiple of m k eps
# (||a_k|| + sum_j |b_kj| ||a_j||) (Higham, 2002, Theorem 19.4), taken as
# 10 m k eps; a term whose R_kk exceeds its bound by more is not collinear
# and needs no refinement, which most terms of most designs do not.
#
# Each term is therefore compared with its own bound: it is taken to be
# collinear with the terms before it when its residual, in the metric of
# the weights and with each column but the intercept centered at its
# weighted mean, is at most 4 B_k, or at most 1e-11 of its norm, the
# tolerance of glm(). The bound holds with the coefficients of an exact
# relation, and the regression's coefficients equal them to within the
# relation's own rounding error; the margin of 4 covers errors several
# times eps / 2 per entry, as computed covariates carry. A term that is not
# collinear is stopped only if its residual is within the bound or the
# tolerance. A covariate far from zero that is unrelated to the term
# enters its regression with a coefficient near zero and adds nothing to
# the bound. Near zero, where |x_ij| / s_j is about |z_ij|, B_k is about
# 3 eps (||a_k|| + sum_j |b_kj| ||a_j||): below glm()'s tolerance, which
# then decides as in master, for a covariate that nearly repeats another
# or a combination of others with coefficients of order 1, such as a pair
# or a copy in single precision; above it once the coefficients sum to
# more than about 10^3.5, as in nested near-collinearity, where a residual
# within the bound cannot be told from that of an exact relation between
# rounded values, and stops the fit though glm() fits it.
#
# The terms are checked in turn, each regressed on those before it, with
# the covariates (the terms named in `covariates`) after the treatment and
# pretest terms, so that a relation is found at its last term in that order
# whatever the order of the covariates; a term found collinear is left out
# and the rest are checked again. Returns the positions of the collinear
# terms' columns, in the order of the model, or an empty vector: two
# columns can share a name, as the pretest and the indicator of the level
# `_obs` of a factor `pre` do (.stop_inestimable(), issue #174). The check
# itself is .collinear_columns(), on the model matrix, the fit's weights,
# and the position of the intercept, so that marginal_solomon() can apply
# it to the rows of a bootstrap resample (issue #154).
.collinear_positions <- function(fit, noise, covariates = character(), margin = 4,
                                 floor = 1e-11) {
  X <- stats::model.matrix(fit)
  w <- fit$weights
  if (is.null(w) || length(w) != nrow(X)) w <- rep(1, nrow(X))
  labels <- attr(stats::terms(fit), "term.labels")
  last <- attr(X, "assign") %in% match(covariates, labels)
  intercept <- match(0L, attr(X, "assign"))
  .collinear_columns(X, w, noise, last, intercept, margin, floor)
}

# The names of the columns that .collinear_positions() finds, in the order
# of the model, or an empty vector. Only the tests call it.
.collinear_terms <- function(fit, noise, covariates = character(), margin = 4, floor = 1e-11) {
  colnames(stats::model.matrix(fit))[.collinear_positions(fit, noise, covariates, margin, floor)]
}

# The check of .collinear_positions() on a design matrix `X`: `w` holds the
# weights of its rows, `noise` the rounding error of each entry
# (.representation_error()), `last` flags the covariates' columns, which
# are checked last, and `intercept` is the position of the intercept's
# column. Rows with a weight of zero are left out. Returns the positions of
# the collinear columns, in the order of `X`, or an empty vector.
.collinear_columns <- function(X, w, noise, last, intercept, margin = 4, floor = 1e-11) {
  order <- c(which(!last), which(last))
  keep <- w > 0
  A <- X[keep, order, drop = FALSE]
  E <- noise[keep, order, drop = FALSE]
  w <- w[keep]
  j <- order != intercept
  A[, j] <- sweep(A[, j, drop = FALSE], 2L, colSums(w * A[, j, drop = FALSE]) / sum(w))
  A <- sqrt(w) * A
  E <- sqrt(w) * E + .Machine$double.eps * abs(A)
  # The first term, in this order, collinear with the terms before it; NA
  # for none. qr() with a tolerance of 0 keeps the columns in order, so
  # that the first k - 1 columns of its Q span the terms before term k.
  first <- function(A, E) {
    qa <- qr(A, tol = 0)
    R <- qr.R(qa)
    m <- nrow(A)
    norms <- sqrt(colSums(A^2))
    for (k in seq_len(ncol(A))[-1L]) {
      before <- seq_len(k - 1L)
      Rk <- R[before, before, drop = FALSE]
      Ak <- A[, before, drop = FALSE]
      b <- backsolve(Rk, R[before, k])
      bound <- function(b) {
        carried <- sqrt(sum((E[, k] + drop(E[, before, drop = FALSE] %*% abs(b)))^2))
        max(margin * carried, floor * norms[k])
      }
      rounding <- 10 * m * k * .Machine$double.eps * (norms[k] + sum(abs(b) * norms[before]))
      screen <- abs(R[k, k]) - rounding - bound(b)
      if (is.finite(screen) && screen > 0) next
      for (step in 1:3) {
        r <- .accurate_residual(A[, k], Ak, b)
        b <- b + backsolve(Rk, qr.qty(qa, r)[before])
      }
      r <- .accurate_residual(A[, k], Ak, b)
      r <- r - qr.qy(qa, c(qr.qty(qa, r)[before], numeric(m - k + 1L)))
      residual <- sqrt(sum(r^2))
      limit <- bound(b)
      if (!is.finite(residual) || !is.finite(limit) || residual <= limit) return(k)
    }
    NA_integer_
  }
  active <- seq_len(ncol(A))
  found <- integer()
  repeat {
    k <- first(A[, active, drop = FALSE], E[, active, drop = FALSE])
    if (is.na(k)) break
    found <- c(found, active[k])
    active <- active[-k]
  }
  sort(order[found])
}

# a - A b for a vector `a`, a matrix `A`, and coefficients `b`, accumulated
# in twice the working precision and rounded once, so that it is accurate to
# about .Machine$double.eps of its own size however much its terms cancel:
# each product is split exactly into its rounded value and its error
# (Dekker's product, with Veltkamp's split by 2^27 + 1), each sum likewise
# (Knuth's two-sum), and the errors are summed apart, as the algorithm Dot2
# of Ogita, Rump, and Oishi (2005) does. Used by .collinear_columns().
.accurate_residual <- function(a, A, b) {
  split <- function(x) {
    y <- 134217729 * x
    high <- y - (y - x)
    list(high = high, low = x - high)
  }
  s <- a
  error <- numeric(length(a))
  for (j in seq_along(b)) {
    x <- A[, j]
    y <- -b[[j]]
    p <- x * y
    xs <- split(x)
    ys <- split(y)
    p_error <- ((xs$high * ys$high - p) + xs$high * ys$low + xs$low * ys$high) +
      xs$low * ys$low
    t <- s + p
    z <- t - s
    s_error <- (s - (t - z)) + (p - z)
    s <- t
    error <- error + (s_error + p_error)
  }
  s + error
}

# Fit the joint model of an N-group design. Called by fit_solomon_glm()
# after its arguments have been resolved; `cond` comes from
# .solomon_conditions(). `pretest_center` is the center of the pretest
# (issue #135), and `missing_pretest` the handling of the pretested
# participants without a pretest (issue #142), as in the four-group model;
# fit_solomon_glm() has resolved its default.
.fit_solomon_ngroup <- function(y_post, cond, pretested, y_pre, covariates,
                                robust, cluster, family, negbin, conf_level,
                                exposure, contrasts, adjust, call,
                                pretest_center = "analyzed", missing_pretest,
                                sensitization_contrast = "adjusted") {

  # Whether Pretest x Treatment comes from the model without the pretest,
  # as in the four-group model (issue #143).
  unadjusted <- !is.null(y_pre) && sensitization_contrast == "unadjusted"
  pretested <- .solomon_indicator(pretested, "pretested")

  .solomon_check_lengths(
    y_post = y_post,
    treat = cond$condition,
    pretested = pretested,
    y_pre = y_pre,
    covariates = covariates,
    cluster = cluster,
    exposure = exposure
  )

  k <- cond$k
  lev <- c(cond$control, cond$treatments)
  terms <- make.names(paste0("treat_", cond$treatments), unique = TRUE)
  weights <- .ngroup_weights(contrasts, cond$control, cond$treatments)

  # Participants in no group, as in the four-group model (issue #213).
  missing_assignment <- .missing_assignment(cond$condition, pretested, unadjusted)

  df <- data.frame(
    y = y_post,
    condition = cond$condition,
    pretested = pretested
  )
  for (j in seq_len(k)) {
    df[[terms[j]]] <- as.integer(cond$condition == cond$treatments[j])
  }

  if (!is.null(y_pre)) {

    no_pretest <- !is.na(cond$condition) & pretested %in% 1L & is.na(y_pre)
    n_incidental <- sum(no_pretest)

    # The warning names the handling (issue #142).
    if (n_incidental > 0L) {
      .warn_missing_pretest(
        n_incidental, sum(no_pretest & !is.na(y_post)),
        .n_missing_pretest_kept(pretested, y_pre,
                                list(y_post, cond$condition, covariates, exposure)),
        missing_pretest, unadjusted
      )
    }

    if (any(pretested == 0L & !is.na(y_pre), na.rm = TRUE)) {
      warning(
        "Observed `y_pre` values were supplied for unpretested ",
        "participants; these values are ignored.",
        call. = FALSE
      )
    }

    df$pre_obs <- ifelse(df$pretested == 1, y_pre, 0)
  }

  if (!is.null(covariates)) {
    .solomon_check_covariates(covariates, names(df))
    df <- cbind(df, covariates)
    # A character covariate is stored as a factor, as in the four-group
    # model (issue #170; .character_covariates_as_factors()).
    df <- .character_covariates_as_factors(df, names(covariates))
  }

  rhs <- c(
    sprintf("(%s) * pretested", paste(terms, collapse = " + ")),
    if (!is.null(y_pre)) "pre_obs" else NULL,
    if (!is.null(covariates)) .formula_names(names(covariates)) else NULL
  )
  if (!is.null(exposure)) {
    if (!is.numeric(exposure) || any(exposure <= 0, na.rm = TRUE)) {
      stop("`exposure` must contain positive numbers.", call. = FALSE)
    }
    if (!identical(family$link, "log")) {
      stop("`exposure` requires a log-link family, such as poisson().", call. = FALSE)
    }
    df$log_exposure <- log(exposure)
    rhs <- c(rhs, "offset(log_exposure)")
  }

  # Participants whom only a missing covariate keeps out of the model, and
  # pretested participants who lack both the pretest and a covariate, as
  # in the four-group model (issue #193). The groups are named by the
  # conditions, as in the design statement of report_solomon().
  missing_covariate <- .missing_covariate_counts(
    .missing_covariate_rows(df, covariates, missing_pretest), covariates,
    as.character(df$condition), c(cond$treatments, cond$control), df$pretested
  )
  lacks_both <- .missing_pretest_covariate_rows(df, covariates)
  if (.has_missing_covariate(list(n_missing_covariate = missing_covariate$by_group))) {
    .warn_missing_covariate(missing_covariate, unadjusted,
                            .n_lacks_both(if (!is.null(lacks_both)) which(lacks_both),
                                          missing_pretest))
  }
  if (any(lacks_both)) {
    .warn_missing_pretest_covariate(
      which(lacks_both),
      .missing_covariate_counts(lacks_both, covariates, as.character(df$condition),
                                c(cond$treatments, cond$control), df$pretested),
      missing_pretest
    )
  }
  # Participants left out because the exposure is missing (issue #206).
  missing_exposure <- .missing_exposure(df, covariates, missing_pretest,
                                        as.character(df$condition),
                                        c(cond$treatments, cond$control), unadjusted)

  # Pretested participants with a posttest and no pretest (issue #142), as
  # in the four-group model: with missing_pretest = "indicator" the model
  # gains the indicator that marks them, common to all the conditions, and
  # with no such participant it is the model of "drop". `fml_other` is the
  # model of the handling not in use.
  kept <- .missing_pretest_rows(df)
  indicator <- missing_pretest == "indicator" && any(kept)
  fml_other <- NULL
  if (any(kept)) {
    rhs_indicator <- append(rhs, .missing_pretest_column, after = match("pre_obs", rhs))
    fml_other <- stats::as.formula(
      paste("y ~", paste(if (indicator) rhs else rhs_indicator, collapse = " + "))
    )
    if (indicator) rhs <- rhs_indicator
  }
  fml <- stats::as.formula(paste("y ~", paste(rhs, collapse = " + ")))

  # Center the pretest at its mean among the pretested participants in the
  # model, as in the four-group model (issue #104), or at the mean of every
  # observed pretest among the pretested participants (issue #135). Either
  # center pools the pretested participants of every condition, and is
  # taken from observed pretests only (issue #142).
  pretest_mean <- NA_real_
  centers <- c(analyzed = NA_real_, observed = NA_real_)
  if (!is.null(y_pre)) {
    centers <- .pretest_centers(df)
    pretest_mean <- centers[[pretest_center]]
    df$pre_obs <- ifelse(df$pretested == 1, df$pre_obs - pretest_mean, 0)
  }

  # The missing-indicator method (Groenwold et al., 2012): the participants
  # kept without a pretest get a centered pretest of 0 and the indicator.
  if (indicator) {
    df$pre_obs[kept] <- 0
    df <- .add_missing_indicator(df, kept)
  }

  # The model as given, and the model refitted with the numeric covariates
  # standardized and the pretest scaled, which the inference comes from and
  # which gives the warnings, as in the four-group model (issue #137).
  # Its warnings are given only once the checks below let the fit go ahead
  # (issue #154).
  standardize <- .standardizes(df, names(covariates))
  held <- .record_warnings(.fit_model(fml, df, family, negbin, quiet = standardize))
  fit <- held$value
  used <- rep(TRUE, nrow(df))
  if (!is.null(fit$na.action)) used[fit$na.action] <- FALSE
  fit_given <- fit
  scaling <- .covariate_scaling(df, names(covariates), used, if (indicator) kept)
  if (standardize) {
    held <- .record_warnings(.fit_model(fml, scaling$data, family, negbin))
    fit <- held$value
  }
  if (negbin) family <- stats::family(fit)

  # Analyzable participants (the rows the model kept) in each of the
  # 2(k + 1) groups, and the same table without the participants that
  # missing_pretest = "indicator" keeps without a pretest (issue #142),
  # which is the table of "drop".
  counts <- table(
    factor(df$condition[used], levels = lev),
    factor(df$pretested[used], levels = c(1L, 0L))
  )
  with_pretest <- table(
    factor(df$condition[used & !kept], levels = lev),
    factor(df$pretested[used & !kept], levels = c(1L, 0L))
  )

  # An empty group, or a term collinear with the others, leaves a
  # coefficient inestimable, in the model as given or standardized, the
  # latter checked as well for terms collinear but for the rounding error of
  # the values given, as in the four-group model (.collinear_positions()).
  # Under the indicator, a pretested group whose participants all lack a
  # pretest stops first, as in the four-group model (.stop_no_pretest()).
  if (indicator) .stop_no_pretest(counts, with_pretest)
  .stop_inestimable(fit_given, .group_names(counts, counts == 0))
  .stop_inestimable(fit, .group_names(counts, counts == 0),
                    noise = .representation_error(fit, fit_given, scaling, pretest_mean),
                    covariates = .formula_names(names(covariates)))

  # A group with one participant is fitted exactly: its hat value is 1, and
  # HC3 divides the squared residual by (1 - h)^2. The error has the class
  # `solomonR_hc3_singleton_error` (issue #173).
  if (robust == "HC3" && any(counts == 1)) {
    .stop_hc3_singleton(.group_names(counts, counts == 1), ngroup = TRUE)
  }

  # With a pretest, the unadjusted comparator, as in the four-group model
  # (issue #143): its warnings are held with the fit's.
  cmp <- NULL
  if (!is.null(y_pre)) {
    cmp <- .sensitization_comparator(
      stats::as.formula(paste("y ~", paste(setdiff(rhs, c("pre_obs", .missing_pretest_column)),
                                           collapse = " + "))),
      scaling$data, used, family, negbin, robust, cluster, .numeric_covariates(scaling)
    )
    .stop_comparator_failed(cmp, sensitization_contrast)
  }

  # `held` is removed once its warnings are given, as in the four-group
  # model, so that serialize() does not save the model fit twice.
  .signal_warnings(.merge_warnings(held$warnings, cmp$warnings))
  rm(held)
  if (!is.null(y_pre) && !stats::family(fit)$link %in% c("identity", "log")) {
    .warn_noncollapsible(stats::family(fit)$link, ngroup = TRUE)
  }

  # Separation by the indicator, as in the four-group model (issue #142;
  # .fit_separation()).
  separation <- 0L
  separated_by <- sum(kept)
  if (indicator) {
    by_indicator <- .fit_separation(fit, kept[used])
    if (!by_indicator$finite) .stop_infinite_indicator(sum(kept[used]), stats::family(fit))
    separation <- by_indicator$direction
    separated_by <- sum(by_indicator$rows)
    if (separation != 0L) {
      .warn_indicator_separation(sum(kept), separation, stats::family(fit), robust,
                                 several = TRUE, n = separated_by)
    }
  }

  # Robust covariance, as in the four-group model: with a numeric covariate,
  # from the standardized model's QR decomposition (.hc3_vcov(),
  # .cr2_basis()). Under HC3, the estimates that depend on a participant at
  # leverage 1 are reported with NA, with a classed warning, as in the
  # four-group model (issue #173).
  fit_cr <- fit
  n_clusters <- NULL
  cr2_basis <- NULL
  hc3 <- NULL
  numeric_covariates <- .numeric_covariates(scaling)
  if (robust == "HC3") {
    hc3 <- .hc3_leverage(fit, used)
    vcovM <- if (numeric_covariates || !is.null(hc3)) {
      .hc3_vcov(fit)
    } else {
      sandwich::vcovHC(fit, type = "HC3")
    }
    # A single participant kept without a pretest is at leverage 1; with
    # several kept the indicator alone fits none of them exactly, and the
    # pretest is not a cause when every participant at leverage 1 lacks
    # one, as in the four-group model (issue #142).
    if (!is.null(hc3) && !(separation != 0L && all(kept[hc3$rows]))) {
      .warn_hc3_leverage(hc3$rows, pretest = !is.null(y_pre) && !all(kept[hc3$rows]),
                         covariates = !is.null(covariates),
                         indicator = indicator && sum(kept) == 1L && any(kept[hc3$rows]),
                         unadjusted = if (unadjusted && is.null(cmp$hc3)) {
                           "Pretest x Treatment and the omnibus test of Pretest x Condition"
                         })
    }
  } else if (robust == "CR2") {
    if (is.null(cluster)) stop("CR2 requested but 'cluster' is NULL.", call. = FALSE)

    cluster_fit <- cluster[used]
    # A missing or empty cluster ID stops, as in the four-group model
    # (issue #183).
    .check_cluster_ids(cluster_fit)
    # The clusters the CR2 covariance is computed from; `cluster` keeps one
    # value per input row.
    n_clusters <- length(unique(cluster_fit))
    single <- .cluster_structure(
      df$condition[used], df$pretested[used], cluster_fit,
      cells = .solomon_cells(lev)
    )$single_cluster
    if (length(single)) {
      .stop_confounded_clusters(single)
    }

    fit_cr <- stats::glm(fml, data = scaling$data[used, , drop = FALSE], family = family)
    if (numeric_covariates) cr2_basis <- .cr2_basis(fit_cr, cluster_fit)
    vcovM <- if (is.null(cr2_basis)) {
      clubSandwich::vcovCR(fit_cr, cluster = cluster_fit, type = "CR2")
    } else {
      .cr2_standardized_vcov(cr2_basis, names(stats::coef(fit_cr)))
    }
  } else {
    vcovM <- .model_vcov(fit)
  }

  # The sampling variance of the mean pretest at which the pretest effects
  # are evaluated, as in the four-group model (issues #104 and #135), and the
  # other center's, when the two differ, for `pretest_sensitivity`, in the
  # units of the scaled pretest of `fit`.
  center <- NULL
  center_other <- NULL
  center_note <- NULL
  parts <- NULL
  differ <- FALSE
  # With the indicator (issue #142), the terms of the center and of the
  # indicator's mean (.indicator_terms()).
  kept_terms <- NULL
  if (!is.null(y_pre)) {
    both <- if (indicator) {
      kept_terms <- .indicator_terms(scaling$data, y_pre, kept, used,
                                     if (robust == "CR2") fit_cr else fit, robust, cluster,
                                     if (robust == "CR2") cluster_fit, pretest_center, centers,
                                     .pretest_scale(scaling))
    } else {
      .center_terms_both(scaling$data, y_pre, used, if (robust == "CR2") fit_cr else fit,
                         robust, cluster, if (robust == "CR2") cluster_fit, pretest_center)
    }
    center <- both$center
    center_other <- both$other
    center_note <- both$note
    parts <- both$parts
    differ <- both$differ
  }

  dispersion_fixed <- .fixed_dispersion(stats::family(fit))
  df_model <- if (dispersion_fixed) Inf else stats::df.residual(fit)

  coefficients <- .coefficient_table(fit, fit_cr, vcovM, scaling, robust, df_model, conf_level,
                                     cr2_basis, hc3)
  if (separation != 0L) coefficients <- .separated_coefficients(coefficients, separation)

  cf <- stats::coef(fit)
  cn <- names(cf)

  # The pretest effects also carry the variance of the mean pretest at which
  # they are evaluated (.center_adjusted()); `terms` is that mean's
  # .center_terms(), of the center used or of the other center. A contrast
  # that depends on a participant at leverage 1 has no HC3 standard error
  # (issue #173).
  # With the indicator (issue #142), as in the four-group model: the
  # contrast of a pretest effect holds the indicator's mean on the
  # indicator's coefficient, its variance gains the terms of both means,
  # and under separation it is plus or minus infinity.
  lin_contrast <- function(L, terms = center) {
    Lm <- matrix(L, nrow = 1)
    est <- as.numeric(Lm %*% cf)
    dfc <- if (robust == "CR2") .cr2_df(Lm, fit_cr, vcovM, cr2_basis) else df_model
    adj <- if (indicator) {
      .indicator_adjusted(L, vcovM, terms, robust, dfc)
    } else {
      .center_adjusted(L, cf, vcovM, terms, robust, dfc)
    }
    if (.hc3_undefined(hc3, L)) adj[c("variance", "added")] <- list(NA_real_, NA_real_)
    if (separation != 0L && L[[.missing_pretest_column]] != 0) {
      est <- sign(L[[.missing_pretest_column]]) * separation * Inf
      adj[c("variance", "added")] <- list(NA_real_, NA_real_)
    }
    se  <- sqrt(adj$variance)
    dfc <- adj$df
    z   <- est / se
    p   <- 2 * stats::pt(-abs(z), df = dfc)
    ci  <- .wald_ci(est, se, dfc, conf_level)
    c(estimate = est, std.error = se, statistic = z, p.value = p, df = dfc,
      conf.low = unname(ci[, "conf.low"]), conf.high = unname(ci[, "conf.high"]),
      added = adj$added)
  }

  # The four Solomon contrasts of a comparison with weights w over the
  # conditions. The control's coefficients are zero, so only the treatment
  # weights enter:
  #   unpretested: sum_j w_j b_j
  #   sensitization: sum_j w_j b_{j:pretested}
  #   pretested: the two together; average: unpretested + sensitization / 2.
  contrast_rows <- function(w) {
    main <- stats::setNames(numeric(length(cn)), cn)
    inter <- main
    main[terms] <- w[cond$treatments]
    inter[paste0(terms, ":pretested")] <- w[cond$treatments]
    list(
      "ATE (avg over pretest)" = main + 0.5 * inter,
      "Pretest x Treatment" = inter,
      "Treatment | pretested" = main + inter,
      "Treatment | unpretested" = main
    )
  }
  types <- c("ATE (avg over pretest)", "Pretest x Treatment",
             "Treatment | pretested", "Treatment | unpretested")

  conventional <- robust == "none"
  L_by_comparison <- lapply(seq_len(nrow(weights)), function(r) contrast_rows(weights[r, ]))

  effect_row <- function(L, comparison, contrast) {
    est <- lin_contrast(L)
    r2 <- contrast_r2_ci(fit, L, vcovM, conf_level, conventional,
                         added_variance = est[["added"]])
    data.frame(
      comparison = comparison,
      contrast = contrast,
      estimate = unname(est["estimate"]),
      std.error = unname(est["std.error"]),
      statistic = unname(est["statistic"]),
      df = unname(est["df"]),
      p.value = unname(est["p.value"]),
      conf.low = unname(est["conf.low"]),
      conf.high = unname(est["conf.high"]),
      r2 = r2$r2,
      r2_lo = r2$r2_lo,
      r2_hi = r2$r2_hi,
      stringsAsFactors = FALSE
    )
  }

  effects <- do.call(rbind, lapply(types, function(type) {
    rows <- lapply(seq_len(nrow(weights)), function(r) {
      effect_row(L_by_comparison[[r]][[type]], rownames(weights)[r], type)
    })
    block <- do.call(rbind, rows)
    # A comparison without a p-value, as when its HC3 standard error is
    # undefined (issue #173), still counts among the comparisons; the
    # default n of p.adjust() would leave it out.
    block$p.adjusted <- stats::p.adjust(block$p.value, method = adjust,
                                        n = length(block$p.value))
    block
  }))

  # The pretest effect in each condition (issue #104): pretested minus
  # unpretested participants with the centered pretest at zero. The
  # control's is the pretesting coefficient, and a treatment's adds that
  # treatment's interaction with pretesting. The main effect weights the
  # k + 1 conditions equally. The treatments' pretest effects are adjusted
  # across the treatments, like each contrast across the comparisons.
  base <- stats::setNames(numeric(length(cn)), cn)
  base["pretested"] <- 1
  L_pretest <- c(
    list(base),
    lapply(terms, function(term) {
      L <- base
      L[paste0(term, ":pretested")] <- 1
      L
    }),
    list(replace(base, paste0(terms, ":pretested"), 1 / (k + 1)))
  )
  # With the indicator (issue #142), each pretest effect is evaluated at the
  # indicator's mean among the pretested participants in the model, as in
  # the four-group model; `L_design` keeps the contrasts over the treatment
  # and pretest terms, which the other handling's model shares.
  L_design <- L_pretest
  if (indicator) {
    L_pretest <- lapply(L_design, function(L) {
      L[[.missing_pretest_column]] <- L[["pretested"]] * kept_terms$m
      L
    })
  }
  pretest_block <- do.call(rbind, Map(
    effect_row, L_pretest,
    c(cond$control, cond$treatments, "All conditions"),
    c(.solomon_pretest_order[1], rep(.solomon_pretest_order[2], k), .solomon_pretest_order[3])
  ))
  treated <- pretest_block$contrast == .solomon_pretest_order[2]
  pretest_block$p.adjusted <- pretest_block$p.value
  pretest_block$p.adjusted[treated] <- stats::p.adjust(pretest_block$p.value[treated],
                                                       method = adjust, n = sum(treated))
  effects <- rbind(effects, pretest_block)
  # The adjusted p-values follow the columns that every effects table has
  # (issue #110).
  effects <- effects[, c("comparison", .solomon_effect_columns, "p.adjusted",
                         "r2", "r2_lo", "r2_hi")]
  effects <- .effects_table(effects, keys = "comparison")

  # The adjusted and unadjusted Pretest x Treatment of each comparison, as
  # in the four-group model (issue #143). With `sensitization_contrast =
  # "unadjusted"`, the comparator's fill the rows of `effects`, adjusted
  # across the comparisons as the rows they replace.
  adjusted_rows <- NULL
  unadjusted_rows <- NULL
  L_cmp <- NULL
  if (!is.null(y_pre)) {
    keep_terms <- .comparator_terms(cn)
    L_cmp <- lapply(L_by_comparison, function(Ls) Ls[["Pretest x Treatment"]][keep_terms])
    at_int <- which(effects$contrast == "Pretest x Treatment")
    adjusted_rows <- effects[at_int, .solomon_effect_columns, drop = FALSE]
    unadjusted_rows <- .comparator_rows(cmp, L_cmp, "Pretest x Treatment", robust, conf_level)
    if (sensitization_contrast == "unadjusted") {
      for (r in seq_along(at_int)) {
        effects[at_int[r], ] <- .unadjusted_effect_row(effects[at_int[r], ], cmp, L_cmp[[r]],
                                                       robust, conf_level)
      }
      effects$p.adjusted[at_int] <- stats::p.adjust(effects$p.value[at_int], method = adjust,
                                                    n = length(at_int))
    }
  }

  # The pretest effects at both centers (issue #135), computed for the
  # other center by shifting the contrasts, as in the four-group model: the
  # shift in the units of the scaled pretest, the slope in those of the
  # pretest as given.
  sensitivity <- NULL
  if (!is.null(y_pre)) {
    pretest_labels <- c(cond$control, cond$treatments, "All conditions")
    pretest_types <- c(.solomon_pretest_order[1], rep(.solomon_pretest_order[2], k),
                       .solomon_pretest_order[3])
    columns <- c("comparison", .solomon_effect_columns, "p.adjusted")
    used_rows <- effects[effects$contrast %in% .solomon_pretest_order, columns, drop = FALSE]
    other_rows <- NULL
    # With the indicator (issue #142), a pretest effect moves by the slope
    # times the share with a pretest, `gap`, for each unit the center
    # moves, as in the four-group model.
    gap <- if (indicator) kept_terms$p else 1
    if (differ) {
      shift <- (centers[[.other_center(pretest_center)]] - pretest_mean) / .pretest_scale(scaling)
      if (indicator) shift <- shift * gap
      other_rows <- .other_center_rows(
        L_pretest, pretest_types, shift,
        function(L) lin_contrast(L, center_other), comparison = pretest_labels,
        no_se = !is.null(center_note)
      )
      other_treated <- other_rows$contrast == .solomon_pretest_order[2]
      other_rows$p.adjusted <- other_rows$p.value
      other_rows$p.adjusted[other_treated] <- stats::p.adjust(other_rows$p.value[other_treated],
                                                              method = adjust,
                                                              n = sum(other_treated))
      other_rows <- other_rows[, columns]
    }
    identity <- identical(stats::family(fit)$link, "identity")
    slope <- cf[["pre_obs"]] / .pretest_scale(scaling)
    sensitivity <- .pretest_sensitivity(
      used_rows, other_rows, pretest_center, "comparison", parts, centers, slope, identity,
      .pretest_attrition(as.character(df$condition), lev, df$pretested, df$y, used,
                         if (indicator) slope * gap else slope, centers, identity),
      note = center_note
    )
    if (separation != 0L) sensitivity <- .separated_sensitivity(sensitivity, slope * gap, centers)
  }

  # The pretested participants without a pretest (issue #142), as in the
  # four-group model: how many there are, the pretest effects with them
  # kept and dropped, and the arm check of each treatment against the
  # control.
  missing <- .missing_pretest_elements(missing_pretest)
  if (!is.null(y_pre)) {
    pretest_rows <- effects$contrast %in% .solomon_pretest_order
    used_estimates <- effects$estimate[pretest_rows]
    other_estimates <- NULL
    direction <- separation
    if (any(kept)) {
      other <- .other_handling_estimates(fml_other, scaling$data, family, negbin, kept,
                                         if (indicator) "drop" else "indicator", L_design)
      other_estimates <- other$estimates
      if (!indicator) {
        direction <- other$direction
        separated_by <- other$n
      }
    }
    missing <- .missing_pretest_elements(
      missing_pretest, kept, (used & df$pretested %in% 1L) | kept,
      as.character(df$condition), lev, df$y, y_pre,
      data.frame(comparison = effects$comparison[pretest_rows],
                 contrast = effects$contrast[pretest_rows], stringsAsFactors = FALSE),
      kept_estimates = if (indicator) used_estimates else other_estimates,
      dropped_estimates = if (indicator) other_estimates else used_estimates,
      direction = direction, separated_by = separated_by
    )
  }

  if (robust == "CR2") {
    small_df <- .below_4_df(effects$df)
    if (any(small_df)) {
      .warn_cr2_small_df(
        paste0(effects$comparison[small_df], ": ", effects$contrast[small_df]),
        effects$df[small_df]
      )
    }
  }

  # Omnibus tests that all conditions are equal on each contrast type: k
  # constraints, one per treatment against the control, each computed by
  # .omnibus_row(), whose `method` names the test of each row
  # (.omnibus_methods): the AHT test on HC2 under HC3 with a Gaussian
  # family and the identity link (issue #45, amendment 2), the Wald test
  # under HC3 otherwise and with model-based covariance, and the AHT test of
  # clubSandwich under CR2.
  basis <- lapply(cond$treatments, function(t) {
    w <- stats::setNames(numeric(length(lev)), lev)
    w[t] <- 1
    w[cond$control] <- -1
    contrast_rows(w)
  })
  omnibus_labels <- c(
    "ATE (avg over pretest)" = "Condition (avg over pretest)",
    "Pretest x Treatment" = "Pretest x Condition",
    "Treatment | pretested" = "Condition | pretested",
    "Treatment | unpretested" = "Condition | unpretested"
  )
  aht <- robust == "HC3" && .aht_family(stats::family(fit))
  omnibus <- do.call(rbind, lapply(types, function(type) {
    L <- do.call(rbind, lapply(basis, `[[`, type))
    .omnibus_row(omnibus_labels[[type]], fit, L, robust, vcovM, hc3, df_model, fit_cr,
                 cr2_basis)
  }))
  rownames(omnibus) <- NULL
  # With `sensitization_contrast = "unadjusted"`, the omnibus test of
  # Pretest x Condition is the comparator's, computed by the same rule as
  # the fit's own tests, so that it is the test of fit_solomon_glm()
  # without `y_pre` on the same participants (issue #143). Its warnings,
  # that it is singular or has few degrees of freedom, are given below with
  # the fit's.
  if (!is.null(y_pre) && sensitization_contrast == "unadjusted") {
    keep_terms <- .comparator_terms(cn)
    L <- do.call(rbind, lapply(basis, function(b) b[["Pretest x Treatment"]][keep_terms]))
    at_om <- omnibus$test == omnibus_labels[["Pretest x Treatment"]]
    omnibus[at_om, ] <- .omnibus_row(omnibus_labels[["Pretest x Treatment"]], cmp$fit, L,
                                     robust, cmp$V, cmp$hc3, cmp$df_model, cmp$fit_cr,
                                     cmp$cr2_basis)
  }

  # Pretest x Treatment adjusted and unadjusted for the pretest, with the
  # gap, its split, and the bias I of each comparison for the linear
  # model, as in the four-group model (issue #143; .sensitization_check()).
  sensitization_check <- NULL
  if (!is.null(y_pre)) {
    keep_terms <- .comparator_terms(cn)
    sensitization_check <- .sensitization_check(
      sensitization_contrast, adjusted_rows, unadjusted_rows, weights, lev,
      as.character(df$condition), df, used, kept, indicator, y_pre, fit, vcovM, hc3, scaling,
      cmp, L_cmp, pretest_mean, robust, conf_level, names(covariates),
      .comparator_rows(cmp, lapply(L_design, function(L) L[keep_terms]),
                       c(.solomon_pretest_order[1], rep(.solomon_pretest_order[2], k),
                         .solomon_pretest_order[3]), robust, conf_level,
                       keys = list(comparison = c(cond$control, cond$treatments,
                                                  "All conditions")))
    )
  }
  # The comparator is removed, as in the four-group model.
  rm(cmp)

  # An AHT test on HC2 whose L V L' is singular to working precision has
  # no statistic (.aht_singular()); a classed warning names it.
  singular <- .omnibus_singular(omnibus)
  if (any(singular)) .warn_aht_singular(omnibus$test[singular])

  # The classed warning of the AHT tests (issue #45, amendment 2): a test
  # with 4 or fewer denominator degrees of freedom, under HC3 or CR2, and,
  # where the AHT test on HC2 is computed, a group that a test compares
  # with 3 + 4 / (k + 1) or fewer analyzable participants (Zhang, 2013):
  # fewer than 5 with two or three treatments, and fewer than 4 with more.
  # Pretest x Condition and Condition (avg over pretest) compare all
  # 2(k + 1) groups, Condition | pretested the pretested groups, and
  # Condition | unpretested the unpretested groups. Both conditions depend
  # on the group sizes and the covariates, not on the outcomes.
  # In a pretested group, only the participants with a pretest are counted
  # (issue #142), so "indicator" names the same groups as "drop" does on
  # the same data. This and what follows hold for the tests of the fit's own
  # model; the last paragraph is on Pretest x Condition when it is not one
  # of them. Two or more kept without a pretest inform the contrasts
  # of the groups' means: through the shared coefficient of the indicator
  # when they lie in several groups, and through the covariates' slopes
  # when the model has covariates. When only one is kept, or they all lie
  # in one group and the model has no covariates, they inform none: the
  # model's column space splits into that of "drop", on the other
  # participants, and the indicator, on them, so the contrasts tested,
  # their HC2 covariance, and the hat values of the others are those of
  # "drop", and so are the AHT tests (a derivation, checked in
  # test-ngroup-aht.R). Otherwise the tests can differ from those of
  # "drop", and so can those with 4 or fewer denominator degrees of freedom.
  # With `sensitization_contrast = "unadjusted"`, Pretest x Condition is the
  # comparator's test, whose model has no pretest and which therefore uses
  # every participant kept: it can differ from that of "drop" however many
  # are kept, and it is named only when a group is small with those counted
  # too (issue #143).
  if (aht || robust == "CR2") {
    few_df <- is.finite(omnibus$df2) & omnibus$df2 <= 4
    need <- as.integer(floor(3 + 4 / (k + 1))) + 1L
    small <- aht & with_pretest < need
    small_pxt <- if (sensitization_contrast == "unadjusted") small & counts < need else small
    if (any(few_df) || any(small)) {
      .warn_aht_small_df(
        tests = omnibus$test[few_df], df2 = omnibus$df2[few_df],
        groups = .group_names(with_pretest, small), sizes = with_pretest[small],
        need = need,
        compared = unname(omnibus_labels[c(
          any(small), any(small_pxt), any(small[, "1"]), any(small[, "0"])
        )]),
        uncounted = any(small & counts > with_pretest),
        clustered = robust == "CR2",
        unadjusted = unadjusted
      )
    }
  }

  # The dispersion and theta come from the fit the inference came from, as
  # in the four-group model.
  dispersion <- if (dispersion_fixed) {
    sum(stats::residuals(fit, type = "pearson")^2, na.rm = TRUE) / stats::df.residual(fit)
  } else {
    NA_real_
  }

  out <- list(
    model = fit_given,
    coefficients = coefficients$table,
    effects = effects,
    omnibus = omnibus,
    conditions = data.frame(
      condition = lev,
      role = c("control", rep("treatment", k)),
      term = c(NA_character_, terms),
      stringsAsFactors = FALSE
    ),
    weights = weights,
    adjust = adjust,
    dispersion = dispersion,
    theta = if (negbin) c(theta = fit$theta, std.error = fit$SE.theta, alpha = 1 / fit$theta),
    vcov = coefficients$vcov,
    covariate_scaling = .covariate_scaling_element(scaling, fit, .hc3_mark(vcovM, hc3)),
    data = df,
    pretest_mean = pretest_mean,
    pretest_center = pretest_center,
    pretest_mean_analyzed = centers[["analyzed"]],
    pretest_mean_observed = centers[["observed"]],
    pretest_n = parts$n,
    pretest_sensitivity = sensitivity,
    missing_pretest = missing$missing_pretest,
    n_missing_pretest = missing$n_missing_pretest,
    missing_pretest_share = missing$missing_pretest_share,
    missing_pretest_sensitivity = missing$missing_pretest_sensitivity,
    missing_pretest_arm_check = missing$missing_pretest_arm_check,
    n_missing_assignment = missing_assignment,
    n_missing_covariate = missing_covariate$by_group,
    missing_covariates = missing_covariate$by_covariate,
    missing_pretest_covariate_rows = if (!is.null(lacks_both)) which(lacks_both),
    n_missing_exposure = missing_exposure$n_missing_exposure,
    missing_exposure_also = missing_exposure$missing_exposure_also,
    missing_pretest_exposure_rows = missing_exposure$missing_pretest_exposure_rows,
    missing_pretest_exposure_covariate = missing_exposure$missing_pretest_exposure_covariate,
    robust = robust,
    hc3_leverage = if (robust == "HC3") if (is.null(hc3)) integer() else hc3$rows,
    family = family,
    cluster = cluster,
    n_clusters = n_clusters,
    conf_level = conf_level,
    call = call
  )
  if (!is.null(sensitization_check)) out$sensitization_check <- sensitization_check

  class(out) <- "solomon_ngroup"

  out
}


# Name of a multiplicity adjustment for printing and reporting.
.adjust_label <- function(adjust) {
  switch(
    adjust,
    holm = "Holm's (1979) procedure",
    bonferroni = "the Bonferroni procedure",
    none = "none"
  )
}


# Print a data frame of formatted columns with a header row.
.print_columns <- function(heads, cols, left = 1L) {
  widths <- mapply(function(h, v) max(nchar(h), nchar(v)), heads, cols)
  is_left <- seq_along(heads) <= left
  print_row <- function(values) {
    cells <- ifelse(
      is_left,
      sprintf("%-*s", widths, values),
      sprintf("%*s", widths, values)
    )
    cat(paste(cells, collapse = "  "), "\n", sep = "")
  }
  print_row(heads)
  for (i in seq_along(cols[[1]])) {
    print_row(vapply(cols, `[`, character(1), i))
  }
}


#' @export
print.solomon_ngroup <- function(x, digits = 3, ...) {

  cond <- x$conditions
  k <- sum(cond$role == "treatment")
  treatments <- cond$condition[cond$role == "treatment"]
  control <- cond$condition[cond$role == "control"]

  cat("Solomon GLM (unified model), N-group design\n")
  cat(sprintf(
    "Conditions: %s; control: %s. With and without a pretest: %d groups.\n",
    paste(treatments, collapse = ", "), control, 2L * (k + 1L)
  ))
  f <- tryCatch(stats::formula(x$model), error = function(e) NULL)
  if (!is.null(f)) cat("Formula: ", .formula_line(f), "\n", sep = "")
  cat("Covariance: ", .solomon_vcov_label(x), "\n", sep = "")
  if (!is.null(x$theta)) {
    cat(.theta_line(x))
  }

  level <- if (is.null(x$conf_level)) 0.95 else x$conf_level
  ci_label <- sprintf("%s%% CI", format(100 * level))
  show_df <- any(is.finite(x$effects$df))

  # The heading names the AHT tests by the `method` column of the table. A
  # fit made before the column was added holds the former tests, and its
  # heading is the one it was printed with (issue #45, amendment 2). An AHT
  # test that is undefined at leverage 1 has no denominator degrees of
  # freedom (issue #173).
  om <- x$omnibus
  cat(if (.omnibus_aht(om)) {
    "\nOmnibus tests (small-sample AHT tests; Pustejovsky & Tipton, 2018)\n"
  } else {
    "\nOmnibus tests\n"
  })
  df2 <- ifelse(is.na(om$df2), "NA", .df_fmt(om$df2))
  stat <- ifelse(om$reference == "F",
                 sprintf("F(%s, %s) = %.2f", .df_fmt(om$df1), df2, om$statistic),
                 sprintf("chi2(%s) = %.2f", .df_fmt(om$df1), om$statistic))
  .print_columns(c("Test", "Statistic", "p"), list(om$test, stat, p_fmt(om$p.value)))
  # An AHT test whose covariance matrix is singular has no statistic. The
  # line keeps the name of each test whole (.wrap_words()).
  singular <- .omnibus_singular(om)
  if (any(singular)) {
    tests <- om$test[singular]
    cat(.wrap_words(c(
      "No", "statistic", "for", paste0(tests, ifelse(seq_along(tests) < length(tests), ";", ":")),
      strsplit(paste(
        "the HC2 covariance matrix of the contrasts tested is singular, as when the outcome",
        "does not vary within enough of the groups compared. See ?fit_solomon_glm."
      ), " ", fixed = TRUE)[[1]]
    )), "\n", sep = "")
  }

  adj <- .adjust_label(x$adjust)
  cat("\nContrasts\n")
  e <- x$effects
  # The treatment contrasts are adjusted across the comparisons, so with one
  # comparison they are not adjusted; the treatments' pretest effects are
  # adjusted across the k >= 2 treatments. Older fits have no pretest rows.
  n_comp <- length(unique(e$comparison[e$contrast %in% .solomon_contrast_order]))
  pretest_rows <- any(e$contrast %in% .solomon_pretest_order)
  show_adj <- x$adjust != "none" && (n_comp > 1L || pretest_rows)
  heads <- c("Comparison", "Contrast", "Est (SE)", if (show_df) "t" else "z")
  cols <- list(e$comparison, e$contrast, estse_str(e$estimate, e$std.error, digits),
               sprintf("%.2f", e$statistic))
  if (show_df) {
    heads <- c(heads, "df")
    cols <- c(cols, list(.df_fmt(e$df)))
  }
  heads <- c(heads, "p", if (show_adj) "p adj.", ci_label)
  cols <- c(
    cols,
    list(p_fmt(e$p.value)),
    if (show_adj) list(p_fmt(e$p.adjusted)),
    list(sprintf("[%.*f, %.*f]", digits, e$conf.low, digits, e$conf.high))
  )
  .print_columns(heads, cols, left = 2L)

  if (!show_adj) {
    cat(if (n_comp == 1L) {
      "\nWith one comparison, the p-values need no adjustment for multiple comparisons.\n"
    } else {
      "\nNo adjustment for multiple comparisons.\n"
    })
  } else {
    cat(if (n_comp == 1L) {
      "\nWith one comparison, the treatment contrasts need no adjustment for multiple comparisons.\n"
    } else {
      sprintf("\np adj.: adjusted by %s within each contrast, across the %d comparisons.\n",
              adj, n_comp)
    })
    if (pretest_rows) {
      cat(sprintf("%s of the treatments' pretest effects: adjusted by %s across the %d treatments.\n",
                  "p adj.", adj, k))
    }
    cat("Confidence intervals are not adjusted.\n")
  }
  if (pretest_rows) {
    cat(if (!is.finite(.null_na(x$pretest_mean))) {
      "Pretest effects: pretested minus unpretested participants in each condition.\n"
    } else if (nzchar(.analyzed_with_pretest(x))) {
      # With pretested participants kept without a pretest (issue #142), the
      # pretest effects are also standardized over them, and their standard
      # errors include the sampling variance of the share they make up, as
      # in the four-group print.
      paste0(.wrap_lines(sprintf(paste(
        "Pretest effects: pretested minus unpretested participants in each condition,",
        "at %s (%.*f), standardized over the pretested participants with and without a",
        "pretest (pre_missing marks those without one), with standard errors that include",
        "the sampling variance of that mean and of the share without a pretest."
      ), if (identical(x$pretest_center, "observed")) {
        "the mean of every observed pretest among the pretested participants"
      } else {
        "the mean pretest of the pretested participants analyzed with a pretest"
      }, digits, x$pretest_mean)), "\n")
    } else if (identical(x$pretest_center, "observed")) {
      paste0(.wrap_lines(sprintf(paste(
        "Pretest effects: pretested minus unpretested participants in each condition,",
        "at the mean of every observed pretest among the pretested participants (%.*f),",
        "with standard errors that include the sampling variance of that mean."
      ), digits, x$pretest_mean)), "\n")
    } else {
      sprintf(paste0(
        "Pretest effects: pretested minus unpretested participants in each condition,\n",
        "at the pretested participants' mean pretest (%.*f), with standard errors\n",
        "that include the sampling variance of that mean.\n"
      ), digits, x$pretest_mean)
    })
    .link_pretest_note(x)
  }
  # The two pretest centers when posttests are missing (issue #135).
  .center_output(x, digits)
  # Pretest x Treatment adjusted and unadjusted for the pretest (issue #143).
  .sensitization_output(x, digits)
  # Pretested participants without a pretest (issue #142).
  .missing_pretest_output(x, digits)
  # Participants left out for a missing treatment or pretest assignment
  # (issue #213).
  .missing_assignment_output(x)
  # Participants left out for a missing covariate (issue #193).
  .missing_covariate_output(x)
  # Participants left out for a missing exposure (issue #206).
  .missing_exposure_output(x)
  cat(.ngroup_lifecycle_note(x), sep = "\n")
  invisible(x)
}

# The lifecycle label of the analysis of designs with several treatments.
# The protocol of its first simulation study (issue #45) required the
# printed output to say that the analysis is experimental and to name the
# scenarios that failed the rule for error control. That study judged the
# omnibus tests that Gaussian fits with the identity link and HC3 gave
# then: the HC3 Wald statistic over k, on F(k, N - p). Amendment 2 replaced
# them by the AHT test (.aht_test()), whose study has not yet run, so the
# note of a fit `x` made since, whose omnibus table has the `method`
# column, says which tests the study judged and that such fits no longer
# give them. A fit made before holds the former tests and keeps the note it
# was printed with, which describes them.
.ngroup_lifecycle_note <- function(x = NULL) {
  if (is.null(x$omnibus$method)) {
    return(c(
      "",
      "Experimental: in the package's simulation study (issue #45), the omnibus",
      "tests of Condition | pretested and Condition | unpretested rejected in up",
      "to 6.9% of replications at the .05 level with three treatments and 10",
      "participants per group. No other test, and no family of adjusted",
      "comparisons, failed the study's rule. See ?fit_solomon_glm."
    ))
  }
  c(
    "",
    "Experimental: the package's first simulation study (issue #45) judged the",
    "omnibus tests that Gaussian fits with the identity link and robust = \"HC3\"",
    "gave then, Wald F tests on the HC3 covariance. With three treatments and",
    "10 participants per group, those tests of Condition | pretested and",
    "Condition | unpretested rejected in up to 6.9% of replications at the .05",
    "level. No other test, and no family of adjusted comparisons, failed the",
    "study's rule. Such fits now give small-sample AHT tests (Pustejovsky &",
    "Tipton, 2018), whose simulation study has not yet run. See",
    "?fit_solomon_glm."
  )
}


#' @export
summary.solomon_ngroup <- function(object, ...) {
  object
}
