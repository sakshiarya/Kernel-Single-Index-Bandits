# ============================================================
# Helper functions for Kernel Single-Index Bandits (K-SIEGE)
#
# Includes:
#   * basic linear-algebra utilities,
#   * signed normalization of Stein moment estimators,
#   * score functions for the context distribution,
#   * exact inverse-propensity weighting,
#   * epsilon-greedy action selection,
#   * kernel matrices and kernel derivatives,
#   * weighted kernel ridge regression,
#   * regularized inverse directions used in link inference.
# ============================================================

##---------------- Linear algebra helpers --------------------##
# Enforce numerical symmetry for matrices that are theoretically symmetric.
symmetrize <- function(A) {
  (A + t(A)) / 2
}


# Solve A x = b when A is theoretically positive semidefinite.
# A Cholesky solve is used when possible. If Cholesky fails because of
# numerical singularity, an eigenvalue-based generalized inverse is used,
# discarding eigenvalues below the specified tolerance.
solve_psd <- function(A, b, ridge = 0, tol = 1e-10) {
  A <- symmetrize(A)
  if (ridge > 0) A <- A + ridge * diag(nrow(A))
  
  out <- tryCatch({
    R <- chol(A)
    backsolve(R, forwardsolve(t(R), b))
  }, error = function(e) NULL)
  
  if (!is.null(out)) return(out)
  
  ee <- eigen(A, symmetric = TRUE)
  cutoff <- tol * max(1, max(abs(ee$values)))
  inv_vals <- ifelse(ee$values > cutoff, 1 / ee$values, 0)
  ee$vectors %*% (inv_vals * crossprod(ee$vectors, b))
}


# Moore--Penrose inverse of a symmetric positive-semidefinite matrix.
# Used for Wald inference on the normalized index, whose covariance is
# singular in the radial direction and has rank at most d - 1.
mp_inverse_psd <- function(A, tol = 1e-10) {
  A <- symmetrize(A)
  ee <- eigen(A, symmetric = TRUE)
  cutoff <- tol * max(1, max(abs(ee$values)))
  inv_vals <- ifelse(ee$values > cutoff, 1 / ee$values, 0)
  ee$vectors %*% diag(inv_vals, length(inv_vals)) %*% t(ee$vectors)
}


##------------ Sign convention and normalization ----------------- ##
# Normalize a vector to unit Euclidean norm and impose the identifying
# convention beta[1] > 0.
canonicalize_beta_first <- function(beta, tol = 1e-12) {
  beta <- as.numeric(beta)
  nrm <- sqrt(sum(beta^2))
  if (!is.finite(nrm) || nrm <= tol) {
    stop("Cannot normalize beta: norm is zero or non-finite.")
  }
  beta <- beta / nrm
  if (abs(beta[1]) <= tol) {
    stop("The first coordinate is too close to zero for the paper's sign convention.")
  }
  if (beta[1] < 0) beta <- -beta
  beta
}

# Convert a Stein moment estimate m_hat into the identified index estimate
#beta_hat = sign(m_hat[1]) * m_hat / ||m_hat||_2,
# so that ||beta_hat||_2 = 1 and beta_hat[1] > 0.
signed_normalize_moment <- function(m, tol = 1e-12) {
  m <- as.numeric(m)
  nrm <- sqrt(sum(m^2))
  if (!is.finite(nrm) || nrm <= tol) {
    stop("Cannot normalize the Stein moment: ||m_hat|| is zero or non-finite.")
  }
  if (abs(m[1]) <= tol) {
    stop("The first Stein-moment coordinate is too close to zero for signed normalization.")
  }
  sign(m[1]) * m / nrm
}

# Jacobian of the signed-normalization map
# m -> sign(m[1]) * m / ||m||_2,
# evaluated away from m[1] = 0. Used in the delta-method covariance
# for the index estimator.
normalization_jacobian <- function(m, tol = 1e-12) {
  m <- as.numeric(m)
  nrm <- sqrt(sum(m^2))
  if (!is.finite(nrm) || nrm <= tol) {
    stop("Cannot compute J(m): ||m|| is zero or non-finite.")
  }
  if (abs(m[1]) <= tol) {
    stop("Cannot compute J(m): first coordinate is too close to zero.")
  }
  d <- length(m)
  sign(m[1]) / nrm * (diag(d) - tcrossprod(m) / sum(m^2))
}


## ---------- Score functions ----------  ##

# Known score function for X ~ N(mu, Sigma):
# S(x) = -grad log p(x) = Sigma^{-1}(x - mu).
# The returned function accepts a matrix whose rows are context vectors.
make_gaussian_score <- function(mu, Sigma) {
  mu <- as.numeric(mu)
  Sigma <- as.matrix(Sigma)
  d <- length(mu)
  stopifnot(nrow(Sigma) == d, ncol(Sigma) == d)
  
  Sigma_inv <- solve(Sigma)
  
  function(X) {
    X <- as.matrix(X)
    if (ncol(X) != d) stop("X and the Gaussian score have incompatible dimensions.")
    Xc <- sweep(X, 2, mu, "-")
    Xc %*% Sigma_inv
  }
}

# ------------------------------------------------------------
# Compact (ball) context design used in the revised simulations
# ------------------------------------------------------------
#
# Z has density proportional to (1 - ||z||^2)^phi on the unit ball of R^d,
# which is the design of Lemma S.6 in the Supplement.  The contexts are
#
#   X = r Z R,
#
# where r = sqrt(d + 2 phi + 2) makes Cov(r Z) = I_d and R is an upper
# triangular matrix with R^T R = Sigma_X (R = I_d in the main study).
# Thus X has mean zero and covariance Sigma_X, as in the earlier Gaussian
# design, but it has compact support and its density
#
#   p(x) proportional to {1 - x^T Sigma_X^{-1} x / r^2}^phi
#
# vanishes on the boundary, as Proposition 1 requires.  Rescaling the unit
# ball by r is equivalent to using the Gaussian kernel with bandwidth 1/r on
# the unit ball, so Lemma S.6 applies unchanged.

ball_radius <- function(d, phi) {
  sqrt(d + 2 * phi + 2)
}

# Draw n contexts: Z = sqrt(B) * direction, with B ~ Beta(d/2, phi + 1)
# and the direction uniform on the unit sphere.
sample_ball_contexts <- function(n, d, phi, Sigma_X = diag(d)) {
  r <- ball_radius(d, phi)
  G <- matrix(stats::rnorm(n * d), nrow = n, ncol = d)
  G <- G / sqrt(rowSums(G^2))
  Z <- G * sqrt(stats::rbeta(n, d / 2, phi + 1))
  (r * Z) %*% chol(Sigma_X)
}

# Known score of the ball design:
#   S(x) = -grad log p(x) = 2 phi Sigma_X^{-1} x / (r^2 - x^T Sigma_X^{-1} x).
make_ball_score <- function(d, phi, Sigma_X = diag(d)) {
  r <- ball_radius(d, phi)
  Sigma_inv <- solve(Sigma_X)
  function(X) {
    X <- as.matrix(X)
    if (ncol(X) != d) stop("X and the ball-design score have incompatible dimensions.")
    XS <- X %*% Sigma_inv
    qf <- rowSums(XS * X)
    if (any(qf >= r^2)) stop("A context lies outside the support of the ball design.")
    XS * (2 * phi / (r^2 - qf))
  }
}

# Retained only as a practical sensitivity option.  The revised theory used
# for the main simulations treats S(X) as known; using this plug-in score adds
# another nuisance-estimation layer not represented in the stated CLTs.
score_normal_empirical <- function(X, ridge = 1e-6) {
  X <- as.matrix(X)
  n <- nrow(X)
  d <- ncol(X)
  if (n <= 1) stop("At least two contexts are needed to estimate a Gaussian score.")
  mu_hat <- colMeans(X)
  Xc <- sweep(X, 2, mu_hat, "-")
  Sigma_hat <- crossprod(Xc) / (n - 1) + ridge * diag(d)
  list(
    score = Xc %*% solve(Sigma_hat),
    mu = mu_hat,
    Sigma = Sigma_hat
  )
}

## ---------- Exact IPW helper ---------- ##

# Compute the exact inverse-propensity weight I(A_s = i) / p_{s,i}.
# Division is performed only for observations at which arm i was selected.
# No propensity clipping is applied.
exact_ipw <- function(arm, probs_i, arm_id) {
  arm <- as.integer(arm)
  probs_i <- as.numeric(probs_i)
  if (length(arm) != length(probs_i)) stop("arm and probs_i must have the same length.")
  
  out <- numeric(length(arm))
  idx <- which(arm == arm_id)
  if (length(idx) && any(!is.finite(probs_i[idx]) | probs_i[idx] <= 0)) {
    stop("Selected observations must have strictly positive recorded propensities.")
  }
  out[idx] <- 1 / probs_i[idx]
  out
}

## ---------- epsilon-greedy ---------- ##
# Epsilon-greedy action selection.
# The greedy arm receives probability 1 - eps, while the remaining
# L - 1 arms each receive probability eps / (L - 1).
# Ties among greedy arms are broken uniformly at random.
pick_arm_eps <- function(vals, eps) {
  vals <- as.numeric(vals)
  L <- length(vals)
  if (L < 2L) return(list(arm = 1L, p_arm = 1, greedy = 1L, probs = 1))
  if (!is.finite(eps) || eps <= 0 || eps >= 1) {
    stop("eps must lie strictly between 0 and 1.")
  }
  
  ties <- which(vals == max(vals))
  greedy <- if (length(ties) > 1L) sample(ties, 1L) else ties
  probs <- rep(eps / (L - 1), L)
  probs[greedy] <- 1 - eps
  a <- sample.int(L, 1L, prob = probs)
  list(arm = a, p_arm = probs[a], greedy = greedy, probs = probs)
}

# ============================================================
# Kernels and partial derivatives
#
# Throughout this section:
#   d1 denotes differentiation with respect to the FIRST kernel argument,
#       d1 K(x,y) = partial K(x,y) / partial x,
#   d2 denotes differentiation with respect to the SECOND kernel argument,
#       d2 K(x,y) = partial K(x,y) / partial y.
#
# Thus, d1 and d2 refer to the differentiated ARGUMENT, not to
# first and second derivatives.
# ============================================================

rbf_kernel_matrix <- function(x, y = x, sigma = 1) {
  if (!is.finite(sigma) || sigma <= 0) stop("RBF bandwidth sigma must be positive.")
  D2 <- outer(as.numeric(x), as.numeric(y), "-")^2
  exp(-D2 / (2 * sigma^2))
}

# Derivative with respect to the FIRST argument:
# d/dx K(x,y) = -(x-y)/sigma^2 K(x,y).
rbf_kernel_d1_matrix <- function(x, y = x, sigma = 1) {
  x <- as.numeric(x); y <- as.numeric(y)
  K <- rbf_kernel_matrix(x, y, sigma)
  -(outer(x, y, "-")) / sigma^2 * K
}

# Derivative with respect to the SECOND argument.  This evaluates dot K_u(z)
# when dot K_u = d/du K(.,u).
rbf_kernel_d2_matrix <- function(x, y = x, sigma = 1) {
  -rbf_kernel_d1_matrix(x, y, sigma)
}

matern_kernel_matrix <- function(x, y = x, l = 1, v = 2.5) {
  if (!is.finite(l) || l <= 0) stop("Matern lengthscale l must be positive.")
  x <- as.numeric(x); y <- as.numeric(y)
  r <- abs(outer(x, y, "-"))
  
  if (abs(v - 1.5) < 1e-12) {
    a <- sqrt(3) / l
    (1 + a * r) * exp(-a * r)
  } else if (abs(v - 2.5) < 1e-12) {
    a <- sqrt(5) / l
    (1 + a * r + (a^2 / 3) * r^2) * exp(-a * r)
  } else {
    stop("Derivative-enabled inference currently supports Matern v = 1.5 or 2.5 only.")
  }
}

# Derivative with respect to the FIRST argument for stationary Matern 3/2 or 5/2.
matern_kernel_d1_matrix <- function(x, y = x, l = 1, v = 2.5) {
  x <- as.numeric(x); y <- as.numeric(y)
  delta <- outer(x, y, "-")
  r <- abs(delta)
  
  if (abs(v - 1.5) < 1e-12) {
    a <- sqrt(3) / l
    -(a^2) * delta * exp(-a * r)
  } else if (abs(v - 2.5) < 1e-12) {
    a <- sqrt(5) / l
    -(a^2 / 3) * delta * (1 + a * r) * exp(-a * r)
  } else {
    stop("Derivative-enabled inference currently supports Matern v = 1.5 or 2.5 only.")
  }
}

matern_kernel_d2_matrix <- function(x, y = x, l = 1, v = 2.5) {
  -matern_kernel_d1_matrix(x, y, l, v)
}

kernel_matrix_1d <- function(x, y = x,
                             kernel = c("RBF_Gauss", "matern"),
                             sigma = 1, l = 1, v = 2.5) {
  kernel <- match.arg(kernel)
  if (kernel == "RBF_Gauss") {
    rbf_kernel_matrix(x, y, sigma)
  } else {
    matern_kernel_matrix(x, y, l, v)
  }
}

kernel_d1_matrix_1d <- function(x, y = x,
                                kernel = c("RBF_Gauss", "matern"),
                                sigma = 1, l = 1, v = 2.5) {
  kernel <- match.arg(kernel)
  if (kernel == "RBF_Gauss") {
    rbf_kernel_d1_matrix(x, y, sigma)
  } else {
    matern_kernel_d1_matrix(x, y, l, v)
  }
}

kernel_d2_matrix_1d <- function(x, y = x,
                                kernel = c("RBF_Gauss", "matern"),
                                sigma = 1, l = 1, v = 2.5) {
  kernel <- match.arg(kernel)
  if (kernel == "RBF_Gauss") {
    rbf_kernel_d2_matrix(x, y, sigma)
  } else {
    matern_kernel_d2_matrix(x, y, l, v)
  }
}

# Select the RBF bandwidth. With adaptive = FALSE, use fixed_sigma.
# With adaptive = TRUE, use the median nonzero pairwise distance among
# the supplied index values, bounded below by min_sigma.
# Main simulations use a fixed bandwidth.
choose_bandwidth <- function(u, adaptive = FALSE, fixed_sigma = 1,
                             min_sigma = 1e-6) {
  if (!adaptive) return(fixed_sigma)
  u <- as.numeric(u)
  if (length(u) <= 1L) return(fixed_sigma)
  dd <- as.numeric(stats::dist(u))
  dd <- dd[is.finite(dd) & dd > 0]
  if (!length(dd)) return(fixed_sigma)
  max(stats::median(dd), min_sigma)
}

# ============================================================
# Feasible weighted KRR fit
# ============================================================

# Fits (1/t) sum_s I(A_s=i)/p_{s,i} {Y_s-f(U_s)}^2 + lambda ||f||_K^2
# using only the observations selected for arm i.  The normalization remains
# 1/t, so the finite-dimensional system contains t * lambda, not n_i * lambda.
fit_feasible_krr_arm <- function(X, y, arm, prob_mat, arm_id, t,
                                 beta_hat, lambda_t,
                                 kernel = c("RBF_Gauss", "matern"),
                                 adaptive_bandwidth = FALSE,
                                 sigma = 1, l = 1, v = 2.5,
                                 numerical_ridge = 1e-10) {
  kernel <- match.arg(kernel)
  X <- as.matrix(X)
  stopifnot(t <= nrow(X), t <= length(y), t <= length(arm), t <= nrow(prob_mat))
  
  idx <- which(arm[seq_len(t)] == arm_id)
  if (!length(idx)) stop("No observations for arm ", arm_id, " by time ", t, ".")
  
  p <- prob_mat[idx, arm_id]
  if (any(!is.finite(p) | p <= 0)) stop("Selected arm observations have invalid propensities.")
  w <- 1 / p
  
  X_active <- X[idx, , drop = FALSE]
  y_active <- y[idx]
  u <- as.numeric(X_active %*% beta_hat)
  
  sigma_used <- if (kernel == "RBF_Gauss") {
    choose_bandwidth(u, adaptive_bandwidth, sigma)
  } else {
    NA_real_
  }
  
  K <- kernel_matrix_1d(u, u, kernel, sigma_used, l, v)
  q <- sqrt(w)
  
  # Symmetric equivalent of (W K + t lambda I) alpha = W y:
  # Let W = diag(1 / p) and Q = W^{1/2}. Solve the symmetric system
  #(Q K Q + t lambda_t I) gamma = Q y,
  # and recover the representer coefficients as alpha = Q gamma.
  # Since Q is diagonal, Q K Q = K * outer(q, q).
  H <- K * outer(q, q) + t * lambda_t * diag(length(idx))
  gamma <- as.numeric(solve_psd(H, q * y_active, ridge = numerical_ridge))
  alpha <- q * gamma
  
  fitted_active <- as.numeric(K %*% alpha)
  residual_active <- y_active - fitted_active
  
  list(
    arm_id = arm_id,
    t = t,
    idx = idx,
    p = p,
    w = w,
    X_active = X_active,
    y_active = y_active,
    u = u,
    K = K,
    alpha = alpha,
    fitted_active = fitted_active,
    residual_active = residual_active,
    beta_hat = as.numeric(beta_hat),
    lambda_t = lambda_t,
    kernel = kernel,
    sigma = sigma_used,
    l = l,
    v = v,
    adaptive_bandwidth = adaptive_bandwidth
  )
}

# Evaluate a fitted KRR function at new scalar index values.
# If derivative = TRUE, evaluate its derivative with respect to the
# new index argument: f_hat'(u) = sum_j alpha_j * partial_1 K(u, u_j).
predict_krr_fit <- function(fit, u_new, derivative = FALSE) {
  u_new <- as.numeric(u_new)
  if (!derivative) {
    Knew <- kernel_matrix_1d(u_new, fit$u,
                             fit$kernel, fit$sigma, fit$l, fit$v)
  } else {
    Knew <- kernel_d1_matrix_1d(u_new, fit$u,
                                fit$kernel, fit$sigma, fit$l, fit$v)
  }
  as.numeric(Knew %*% fit$alpha)
}

# Compute the empirical regularized inverse direction
#  v_x = A_hat^{-1} K_{u_x},
# evaluated at the active index observations. This quantity enters the
# influence function for pointwise link inference.
# At the active observations, v solves 
# lambda_t v(z)  + (1/t) sum_r w_r v(U_r) K(z,U_r) = K(z,u_x).
# The weighted system is solved in symmetric form using Q = W^{1/2}.
regularized_inverse_direction <- function(fit, u_x, numerical_ridge = 1e-10) {
  k_active <- as.numeric(kernel_matrix_1d(
    fit$u, u_x, fit$kernel, fit$sigma, fit$l, fit$v
  ))
  
  q <- sqrt(fit$w)
  H <- fit$K * outer(q, q) + fit$t * fit$lambda_t * diag(length(q))
  
  # If z = Q v_active, then
  # (Q K Q + t lambda I) z = t Q k_x.
  z <- as.numeric(solve_psd(
    H,
    fit$t * q * k_active,
    ridge = numerical_ridge
  ))
  v_active <- z / q
  
  # Differentiate the operator identity
  # lambda v(z) + t^{-1} sum_r w_r v(U_r) K(z,U_r) = K(z,u_x).
  D1_active <- kernel_d1_matrix_1d(
    fit$u, fit$u, fit$kernel, fit$sigma, fit$l, fit$v
  )
  d1_to_x <- as.numeric(kernel_d1_matrix_1d(
    fit$u, u_x, fit$kernel, fit$sigma, fit$l, fit$v
  ))
  
  # Differentiate the empirical operator equation with respect to its
  # evaluation argument z:
  # lambda_t v'(z) + (1/t) sum_r w_r v(U_r) partial_1 K(z,U_r) = partial_1 K(z,u_x).
  # Evaluate this identity at the active index observations.
  vprime_active <- (
    d1_to_x - as.numeric(D1_active %*% (fit$w * v_active)) / fit$t
  ) / fit$lambda_t
  
  # Value of v_x at u_x, which equals ||A_hat^{-1/2} K_{u_x}||_K^2:
  # lambda v(u_x) = K(u_x,u_x) - (1/t) sum_r w_r v(U_r) K(u_x,U_r).
  k_xx <- as.numeric(kernel_matrix_1d(
    u_x, u_x, fit$kernel, fit$sigma, fit$l, fit$v
  ))
  v_at_x <- (k_xx - sum(fit$w * v_active * k_active) / fit$t) / fit$lambda_t

  list(
    u_x = as.numeric(u_x),
    k_active = k_active,
    v_active = v_active,
    vprime_active = vprime_active,
    v_at_x = v_at_x
  )
}

# Plug-in effective dimension N_hat(lambda) = tr{Sigma_hat (Sigma_hat + lambda I)^{-1}},
# where Sigma_hat = t^{-1} sum_s I(A_s=i)/p_{s,i} K_{U_s} (x) K_{U_s}.
# The nonzero eigenvalues of Sigma_hat are those of t^{-1} Q K Q.
effective_dimension_hat <- function(fit) {
  q <- sqrt(fit$w)
  mu <- eigen(fit$K * outer(q, q) / fit$t, symmetric = TRUE,
              only.values = TRUE)$values
  mu <- pmax(mu, 0)
  sum(mu / (mu + fit$lambda_t))
}
