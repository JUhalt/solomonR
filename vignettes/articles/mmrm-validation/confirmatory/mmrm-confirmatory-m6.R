# Method M6 of the confirmatory study of fit_solomon_mmrm() (issue #57,
# third amendment, "Methods"): standard errors of the fixed effects of a
# mixed model for repeated measures from the observed information of the
# restricted log-likelihood,
#
#   l_R(beta, theta) = l_M(beta, theta) - (1/2) log |X' V(theta)^-1 X|,
#
# in the fixed effects beta and the elements theta of the k unstructured
# covariance matrices, at the REML estimates. The usual covariance of the
# estimates, (X' V^-1 X)^-1, treats beta and theta as orthogonal, which they
# are not when dropout depends on observed outcomes (Kenward & Molenberghs,
# 1998, p. 242). M6 is the naive variance without that assumption for REML
# (Maruo et al., 2020, pp. 5-6). k is 2 in the main grid and level S1 (one
# matrix for each pretest condition) and 4 for method M10 in level S2 (one
# for each group).
#
# Sourced by mmrm-confirmatory-simulation.R; it defines functions only, in
# base R. They read the design from the object that mmrm::mmrm() returns
# (its elements tmb_data, beta_est, and cov), and use none of mmrm's
# derivatives.
#
# Derivation. For participant i let W_i be the inverse of V_i, the rows and
# columns of the matrix of i's group at i's observed occasions, r_i = y_i -
# X_i beta, and u_i = W_i r_i. An element theta_j is the covariance of
# occasions a <= b in one group; E_j is the derivative of V_i with respect
# to it, with a 1 in the cells (a, b) and (b, a) and 0 elsewhere (0 for a
# participant of another group, or one not observed at both occasions).
# With dW_i/dtheta_j = -W_i E_j W_i, A = X'WX, and A_j = X'W E_j W X = -dA/dtheta_j
# (sums over the participants), the negative second derivatives are:
#
#   beta, beta':        A
#   beta, theta_j:      sum_i X_i' W_i E_j u_i
#   theta_j, theta_l:   sum_i [u_i' E_l W_i E_j u_i - (1/2) tr(W_i E_l W_i E_j)]
#                       + tr(A^-1 X'W E_l W E_j W X) - (1/2) tr(A^-1 A_l A^-1 A_j)
#
# The first two lines and the first sum are those of l_M; the last two
# terms come from the penalty -(1/2) log |A|. The covariance of the fixed
# effects is the block of the inverse of this matrix that belongs to beta.
# Agreement check 4 of the study compares it with a numerical Hessian of
# the same log-likelihood, and mmrm-confirmatory-simulation-tests.R does so
# on made-up data with k = 2 and k = 4.
#
# References (APA 7):
# Kenward, M. G., & Molenberghs, G. (1998). Likelihood based frequentist
#   inference when data are missing at random. Statistical Science, 13(3),
#   236-247. https://doi.org/10.1214/ss/1028905886
# Maruo, K., Ishii, R., Yamaguchi, Y., Doi, M., & Gosho, M. (2020). A note
#   on the bias of standard errors when orthogonality of mean and variance
#   parameters is not satisfied in the mixed model for repeated measures
#   analysis. Statistics in Medicine, 39(9), 1264-1274.
#   https://doi.org/10.1002/sim.8474

# The elements (a, b), a <= b, of an m x m covariance matrix, in the order
# in which theta holds them: (1,1), (1,2), (2,2), (1,3), ...
m6_elements <- function(m) list(a = sequence(seq_len(m)), b = rep(seq_len(m), seq_len(m)))

# The design of a fit with unstructured covariance matrices. The
# participants of one group who were observed at the same occasions form a
# set, whose W_i are equal, so that every sum over them is a matrix product:
# for each set, its group, its occasions, the rows of X at each occasion
# (`X`, one matrix for each occasion, a row for each participant), the same
# rows with the occasions one below the other (`stacked`), the products
# X_a' X_b of every two occasions a and b (`products`, one column for each
# pair), so that the numerical Hessian need not form them again, and the
# posttests (`y`, a row for each participant, a column for each occasion).
m6_design <- function(fit) {
  d <- fit$tmb_data
  if (!identical(d$cov_type, "us")) stop("M6 needs unstructured covariance matrices.", call. = FALSE)
  if (any(d$weights_vector != 1)) stop("M6 is written for a fit without weights.", call. = FALSE)
  first <- d$subject_zero_inds + 1L
  n_i <- d$subject_n_visits
  visit <- as.integer(d$coordinates[, 1L]) + 1L
  group <- if (d$n_groups > 1L) as.integer(d$subject_groups) else rep(1L, length(first))
  occasions <- lapply(seq_along(first), function(i) visit[first[[i]] + seq_len(n_i[[i]]) - 1L])
  key <- paste(group, vapply(occasions, paste, "", collapse = " "))
  sets <- lapply(unique(key), function(k) {
    i <- which(key == k)
    v <- occasions[[i[[1L]]]]
    rows <- lapply(seq_along(v), function(a) first[i] + a - 1L)
    X <- lapply(rows, function(r) unname(d$x_matrix[r, , drop = FALSE]))
    pairs <- expand.grid(a = seq_along(v), b = seq_along(v))
    list(group = group[[i[[1L]]]], occasions = v, X = X, stacked = do.call(rbind, X),
         products = mapply(function(a, b) c(crossprod(X[[a]], X[[b]])), pairs$a, pairs$b),
         y = matrix(unlist(lapply(rows, function(r) d$y_vector[r])), length(i)))
  })
  sigma <- if (d$n_groups > 1L) unname(fit$cov)[order(match(names(fit$cov), levels(d$subject_groups)))] else list(fit$cov)
  list(sets = sets, n_occasions = d$n_visits, beta = unname(fit$beta_est), sigma = lapply(sigma, unname),
       names = names(fit$beta_est))
}

# theta: the elements of the k matrices, one matrix after the other, and
# the matrices that a theta stands for.
m6_theta <- function(sigma) {
  e <- m6_elements(nrow(sigma[[1L]]))
  unlist(lapply(sigma, function(s) s[cbind(e$a, e$b)]))
}
m6_sigma <- function(theta, m) {
  e <- m6_elements(m)
  q <- length(e$a)
  # The place in theta of each cell of a matrix.
  at <- matrix(0L, m, m)
  at[cbind(e$a, e$b)] <- at[cbind(e$b, e$a)] <- seq_len(q)
  lapply(seq_len(length(theta) / q), function(g) matrix(theta[(g - 1L) * q + at], m, m))
}

# The restricted log-likelihood, with its constant. -Inf where a matrix is
# not positive definite.
m6_loglik <- function(design, beta, sigma) {
  p <- length(beta)
  A <- numeric(p^2)
  value <- 0
  n_obs <- 0
  for (s in design$sets) {
    R <- tryCatch(chol(sigma[[s$group]][s$occasions, s$occasions, drop = FALSE]), error = function(e) NULL)
    if (is.null(R)) return(-Inf)
    W <- chol2inv(R)
    r <- s$y - matrix(s$stacked %*% beta, nrow(s$y))
    value <- value - nrow(s$y) * sum(log(diag(R))) - 0.5 * sum((r %*% W) * r)
    n_obs <- n_obs + length(s$y)
    A <- A + s$products %*% c(W)
  }
  log_det <- as.numeric(determinant(matrix(A, p), logarithm = TRUE)$modulus)
  value - 0.5 * log_det - 0.5 * (n_obs - p) * log(2 * pi)
}

# The inverse of a covariance matrix or of A, and NULL where it is not
# positive definite. Only the factorization's error is caught: any other
# is a fault of the code, and stops the task.
m6_inverse <- function(x) {
  R <- tryCatch(chol(x), error = function(e) NULL)
  if (is.null(R)) NULL else chol2inv(R)
}

# The negative Hessian of the restricted log-likelihood at (beta, sigma), in
# its blocks: `beta` (A), `cross` (beta by theta), and `theta`. NULL where
# the inverse of a covariance matrix, or of A, does not exist.
m6_information <- function(design, beta = design$beta, sigma = design$sigma) {
  p <- length(beta)
  m <- design$n_occasions
  e <- m6_elements(m)
  q <- length(e$a)
  n_theta <- q * length(sigma)
  A <- matrix(0, p, p)
  cross <- matrix(0, p, n_theta)
  theta <- matrix(0, n_theta, n_theta)
  A_j <- rep(list(matrix(0, p, p)), n_theta)
  # First pass: the inverse matrices, u, and P = W X, and A with its
  # derivatives and the cross block.
  sets <- lapply(design$sets, function(s) {
    v <- s$occasions
    W <- m6_inverse(sigma[[s$group]][v, v, drop = FALSE])
    if (is.null(W)) return(NULL)
    r <- s$y - matrix(s$stacked %*% beta, nrow(s$y))
    P <- lapply(seq_along(v), function(a) Reduce(`+`, lapply(seq_along(v), function(b) W[a, b] * s$X[[b]])))
    # The elements that these participants bear on: both occasions observed.
    j <- which(e$a %in% v & e$b %in% v)
    list(n = nrow(s$y), W = W, u = r %*% W, P = P, X = s$X, j = j, at = (s$group - 1L) * q + j,
         a = match(e$a[j], v), b = match(e$b[j], v))
  })
  if (any(vapply(sets, is.null, TRUE))) return(NULL)
  for (s in sets) {
    for (a in seq_along(s$P)) A <- A + crossprod(s$X[[a]], s$P[[a]])
    for (i in seq_along(s$j)) {
      a <- s$a[[i]]
      b <- s$b[[i]]
      t <- s$at[[i]]
      if (a == b) {
        A_j[[t]] <- A_j[[t]] + crossprod(s$P[[a]])
        cross[, t] <- cross[, t] + crossprod(s$P[[a]], s$u[, a])
      } else {
        both <- crossprod(s$P[[a]], s$P[[b]])
        A_j[[t]] <- A_j[[t]] + both + t(both)
        cross[, t] <- cross[, t] + crossprod(s$P[[a]], s$u[, b]) + crossprod(s$P[[b]], s$u[, a])
      }
    }
  }
  A <- (A + t(A)) / 2
  A_inverse <- m6_inverse(A)
  if (is.null(A_inverse)) return(NULL)
  # Second pass: the block of theta, whose terms within a participant are 0
  # for two elements of different groups.
  for (s in sets) {
    k <- length(s$P)
    E <- lapply(seq_along(s$j), function(i) {
      x <- matrix(0, k, k)
      x[s$a[[i]], s$b[[i]]] <- x[s$b[[i]], s$a[[i]]] <- 1
      x
    })
    # H = sum_i W_i X_i A^-1 X_i' W_i, over the participants of the set.
    PA <- lapply(s$P, function(x) x %*% A_inverse)
    H <- matrix(0, k, k)
    for (a in seq_len(k)) for (b in seq_len(k)) H[a, b] <- sum(PA[[a]] * s$P[[b]])
    U <- crossprod(s$u)
    for (i in seq_along(s$j)) for (l in seq_len(i)) {
      WE <- E[[l]] %*% s$W %*% E[[i]]
      # sum_i u_i' E_l W E_j u_i = tr(E_l W E_j U), and tr(A^-1 X'W E_l W E_j
      # W X) = tr(E_l W E_j H); U and H are symmetric.
      value <- sum(WE * (U + H)) - 0.5 * s$n * sum((s$W %*% E[[l]]) * t(s$W %*% E[[i]]))
      theta[s$at[[i]], s$at[[l]]] <- theta[s$at[[i]], s$at[[l]]] + value
    }
  }
  half <- lapply(A_j, function(x) A_inverse %*% x)
  for (i in seq_len(n_theta)) for (l in seq_len(i)) {
    theta[i, l] <- theta[i, l] - 0.5 * sum(half[[i]] * t(half[[l]]))
    theta[l, i] <- theta[i, l]
  }
  list(beta = A, cross = cross, theta = theta, usual = A_inverse)
}

# The covariance of the fixed effects: the usual one, (X'V^-1 X)^-1, and
# M6's, the block of the inverse of the observed information. NA where an
# inverse does not exist, so that the study's rows are undefined.
m6_covariance <- function(design) {
  name <- function(x) { dimnames(x) <- list(design$names, design$names); x }
  i <- m6_information(design)
  if (is.null(i)) {
    none <- name(matrix(NA_real_, length(design$beta), length(design$beta)))
    return(list(usual = none, observed = none))
  }
  G <- i$usual %*% i$cross
  schur <- i$theta - crossprod(i$cross, G)
  inner <- tryCatch(solve(schur), error = function(e) NULL)
  observed <- if (is.null(inner)) i$usual * NA_real_ else i$usual + G %*% inner %*% t(G)
  list(usual = name(i$usual), observed = name((observed + t(observed)) / 2))
}

# The same block from a numerical Hessian of m6_loglik() (agreement check
# 4: stats::optimHess() with steps of 1e-4). NA where it has no inverse, or
# where optimHess() stops because a step leaves the region in which the
# covariance matrices are positive definite. The likelihood is computed once
# before, outside of the tryCatch(), so that a fault in it is not taken for
# that.
m6_covariance_numeric <- function(design, step = 1e-4) {
  p <- length(design$beta)
  m <- design$n_occasions
  par <- c(design$beta, m6_theta(design$sigma))
  value <- function(x) -m6_loglik(design, x[seq_len(p)], m6_sigma(x[-seq_len(p)], m))
  q <- length(par)
  value(par)
  inverse <- tryCatch(solve(stats::optimHess(par, value, control = list(ndeps = rep(step, q)))),
                      error = function(e) matrix(NA_real_, q, q))
  out <- inverse[seq_len(p), seq_len(p), drop = FALSE]
  dimnames(out) <- list(design$names, design$names)
  out
}
