# ============================================================
# Inference for the revised Kernel Single-Index Bandit
# ============================================================
#
# Implements:
#   1. Stein-moment / tangent-space Wald inference for beta_i;
#   2. feasible pointwise KRR inference at a fixed original context x,
#      including BOTH the KRR influence and the generated-index
#      first-stage influence from the current paper draft;
#   3. diagnostic decomposition of the feasible link variance into
#         Omega_KRR + Omega_beta + 2 Omega_cross;
#   4. a plug-in diagnostic for the remainder condition of Corollary 2,
#         N_i(lambda) lambda^{-a} {1 + ||A_i(lambda)^{-1/2} K_{u_x}||^2}
#           / (t^{1-rho} Omega^x);
#   5. simulation-only fully oracle-index KRR diagnostics using
#      beta_true in both the oracle point estimator and its variance.
#
# No propensity clipping is used.
#
# IMPORTANT:
#   The variance decomposition, remainder-scale, oracle-index KRR,
#   and generated-index linearization quantities below are diagnostics
#   only. They do not alter the feasible confidence intervals.
# ============================================================


# ------------------------------------------------------------
# 1. Index estimation and tangent-space inference
# ------------------------------------------------------------

index_inference_at_t <- function(
    X, y, arm, prob_mat,
    arm_id, t, rho, score_fun,
    level = 0.95,
    beta_true = NULL,
    mp_tol = 1e-10
) {
  
  X <- as.matrix(X)
  d <- ncol(X)
  
  if (t > nrow(X)) {
    stop("t exceeds the available sample size.")
  }
  
  if (rho < 0 || rho >= 1) {
    stop("rho must satisfy 0 <= rho < 1.")
  }
  
  # ----------------------------------------------------------
  # Stein scores W_s = S(X_s)
  # ----------------------------------------------------------
  
  scores <- as.matrix(
    score_fun(X[seq_len(t), , drop = FALSE])
  )
  
  if (!all(dim(scores) == c(t, d))) {
    stop("score_fun(X[1:t,]) must return a t x d matrix.")
  }
  
  # ----------------------------------------------------------
  # Exact inverse-propensity weights
  # ----------------------------------------------------------
  
  ipw <- exact_ipw(
    arm = arm[seq_len(t)],
    probs_i = prob_mat[seq_len(t), arm_id],
    arm_id = arm_id
  )
  
  # ----------------------------------------------------------
  # Stein moment estimator
  # Psi_{s,i} = I(A_s=i)/p_{s,i} W_s Y_s,
  # m_hat = t^{-1} sum_s Psi_{s,i}.
  # ----------------------------------------------------------
  Psi <- scores * (ipw * y[seq_len(t)])
  m_hat <- colMeans(Psi)
  beta_hat <- signed_normalize_moment(m_hat)
  
  # ----------------------------------------------------------
  # Feasible covariance of the Stein moment
  # Vhat_{m,t,i}= t^{-1-rho} sum_s (Psi_s-m_hat)(Psi_s-m_hat)^T.
  # ----------------------------------------------------------
  
  Psi_centered <- sweep(Psi, 2, m_hat,"-")
  V_m_hat <- crossprod(Psi_centered) /t^(1 + rho)
  V_m_hat <- symmetrize(V_m_hat)
  
  # ----------------------------------------------------------
  # Delta-method covariance after signed normalization
  # Dhat = J(m_hat) Vhat_m J(m_hat)^T.
  # ----------------------------------------------------------
  J_hat <- normalization_jacobian(m_hat)
  D_hat <- J_hat %*% V_m_hat %*% t(J_hat)
  D_hat <- symmetrize(D_hat)
  D_dagger <- mp_inverse_psd(D_hat,tol = mp_tol)
  eig_D <- eigen(D_hat,symmetric = TRUE,only.values = TRUE)$values
  rank_D <- sum(eig_D > mp_tol * max(1, max(abs(eig_D))))
  
  out <- list(
    arm_id = arm_id,
    t = t,
    rho = rho,
    m_hat = m_hat,
    beta_hat = beta_hat,
    scores = scores,
    ipw = ipw,
    Psi = Psi,
    V_m_hat = V_m_hat,
    J_hat = J_hat,
    D_hat = D_hat,
    D_dagger = D_dagger,
    rank_D = rank_D
  )
  
  # ----------------------------------------------------------
  # Optional Monte Carlo evaluation of the tangent-space Wald
  # confidence region at the true beta.
  # ----------------------------------------------------------
  
  if (!is.null(beta_true)) {
    beta0 <- canonicalize_beta_first(beta_true)
    delta <- beta_hat - beta0
    stat <- as.numeric(t^(1 - rho)*crossprod(delta,D_dagger %*% delta))
    # The theoretical Wald reference distribution has d - 1 degrees
    # of freedom. rank_D is retained only as a numerical diagnostic.
    df <- d - 1L
    crit <- stats::qchisq(level, df = df)
    
    out$beta_true <- beta0
    out$wald_stat <- stat
    out$wald_df <- df
    out$wald_crit <- crit
    out$joint_cover <- is.finite(stat) && stat <= crit
  }
  
  # ----------------------------------------------------------
  # Coordinatewise intervals are diagnostics only.
  #
  # The joint Wald confidence region above is the inferential
  # object reported in the paper.
  # ----------------------------------------------------------
  zcrit <- stats::qnorm(1 - (1 - level)/2)
  se_coord <- t^(-(1 - rho) / 2) * sqrt(pmax(diag(D_hat), 0))
  out$coord_se <- se_coord
  out$coord_ci <- cbind(
    lower = beta_hat - zcrit * se_coord,
    upper = beta_hat + zcrit * se_coord
  )
  out
}


beta_wald_stat <- function(theta, index_inf) {
  theta <- canonicalize_beta_first(theta)
  delta <- index_inf$beta_hat - theta
  as.numeric(index_inf$t^(1 - index_inf$rho) *
      crossprod(delta, index_inf$D_dagger %*% delta))
}


beta_in_wald_region <- function(theta, index_inf, level = 0.95) {
  stat <- beta_wald_stat(theta,index_inf)
  crit <- stats::qchisq(level,df = length(index_inf$beta_hat) - 1L)
  is.finite(stat) && stat <= crit
}


# ------------------------------------------------------------
# 2. Feasible pointwise inference for f_i(x^T beta_i)
# ------------------------------------------------------------
#
# The empirical feasible influence is
#d_hat^x_s = residual_s * v_hat_x(U_s) + C_hat^x{J(m_hat) W_s Y_s},
#
# and the observed IPW influence is
#   R_hat_s = I(A_s=i)/p_{s,i} * d_hat^x_s.
#
# The feasible covariance is
#
#   Omega_hat = t^{-1-rho} sum_s (R_hat_s - Rbar)^2.
#
# We additionally decompose
# R_hat_s = R_KRR,s + R_beta,s
# and therefore
# Omega_hat = Omega_KRR + Omega_beta + 2 Omega_cross.
# This decomposition is diagnostic only and leaves the original
# confidence interval unchanged.
#
#
# C_hat^x b  = (B_hat b)(u_hat_x) + f_hat'(u_hat_x) x^T b.
#
# Rather than explicitly constructing B_hat as an RKHS-valued map,
# we use
# (B_hat b)(u_hat_x) = c_B^T b,
#
# where
# c_B = t^{-1} sum_s w_s X_s {residual_s v_x'(U_s) - f_hat'(U_s) v_x(U_s)}.
# ------------------------------------------------------------

link_inference_fixed_context <- function(
    X, y, arm, prob_mat,
    arm_id, t, x,
    rho, lambda_t, score_fun,
    level = 0.95,
    kernel = c("RBF_Gauss", "matern"),
    adaptive_bandwidth = FALSE,
    sigma = 1, l = 1, v = 2.5,
    beta_true = NULL,
    f_true_x = NULL,
    numerical_ridge = 1e-10,
    feature_exponent = 0.1
) {
  
  kernel <- match.arg(kernel)
  
  X <- as.matrix(X)
  x <- as.numeric(x)
  
  d <- ncol(X)
  
  if (length(x) != d) {
    stop("x has the wrong dimension.")
  }
  
  if (t > nrow(X)) {
    stop("t exceeds the available sample size.")
  }
  
  if (rho < 0 || rho >= 1) {
    stop("rho must satisfy 0 <= rho < 1.")
  }
  
  if (!is.finite(lambda_t) || lambda_t <= 0) {
    stop("lambda_t must be positive.")
  }
  
  if (adaptive_bandwidth) {
    warning(
      "The current feasible derivative CLT treats the kernel bandwidth as fixed. ",
      "With adaptive_bandwidth=TRUE, derivatives below condition on the fitted ",
      "bandwidth and do not differentiate the bandwidth-selection rule."
    )
  }
  
  # ----------------------------------------------------------
  # Step 1:
  # Revised Stein index estimator and J(m_hat).
  # ----------------------------------------------------------
  
  idx_inf <- index_inference_at_t(
    X = X,
    y = y,
    arm = arm,
    prob_mat = prob_mat,
    arm_id = arm_id,
    t = t,
    rho = rho,
    score_fun = score_fun,
    level = level,
    beta_true = beta_true
  )
  
  beta_hat <- idx_inf$beta_hat
  J_hat <- idx_inf$J_hat
  
  # ----------------------------------------------------------
  # Step 2:
  # Feasible IPW-KRR using generated covariates
  # U_hat_s = X_s^T beta_hat.
  # ----------------------------------------------------------
  
  fit <- fit_feasible_krr_arm(
    X = X,
    y = y,
    arm = arm,
    prob_mat = prob_mat,
    arm_id = arm_id,
    t = t,
    beta_hat = beta_hat,
    lambda_t = lambda_t,
    kernel = kernel,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma = sigma,
    l = l,
    v = v,
    numerical_ridge = numerical_ridge
  )
  
  # Generated evaluation point:
  #u_hat_x = x^T beta_hat.
  
  u_x_hat <- sum(x * beta_hat)
  fhat_x <- predict_krr_fit(fit, u_x_hat)
  fprime_x <- predict_krr_fit(fit, u_x_hat,derivative = TRUE)
  
  # ----------------------------------------------------------
  # f_hat'(U_s) at active observations.
  # ----------------------------------------------------------
  
  D1_K <- kernel_d1_matrix_1d(fit$u,fit$u,fit$kernel,fit$sigma,fit$l,fit$v)
  fprime_active <- as.numeric(D1_K %*% fit$alpha)
  
  # ----------------------------------------------------------
  # Step 3:
  # v_hat_x = A_hat^{-1} K_{u_hat_x}
  # and its derivative v_hat_x'.
  # ----------------------------------------------------------
  
  vx <- regularized_inverse_direction(
    fit = fit,
    u_x = u_x_hat,
    numerical_ridge = numerical_ridge
  )
  
  # ----------------------------------------------------------
  # Step 4:
  # Scalar representation of
  #
  #   (B_hat b)(u_hat_x) = c_B^T b.
  # ----------------------------------------------------------
  
  bracket <- fit$residual_active * vx$vprime_active - fprime_active *vx$v_active
  
  c_B <- colSums(fit$X_active *(fit$w * bracket)) / t
  
  # Moving-evaluation contribution:
  #
  #   C_hat^x b = c_B^T b + f_hat'(u_hat_x) x^T b = c_x^T b.
  
  c_x <- c_B + as.numeric(fprime_x) * x
  
  # ----------------------------------------------------------
  # Step 4b:
  # Fully oracle-index KRR diagnostics for simulation only.
  #
  # When beta_true is supplied, we fit exactly the same weighted
  # KRR estimator using the true projected covariates
  #
  #   U_s = X_s^T beta_true.
  #
  # We then construct the oracle point estimator and its own
  # pointwise influence variance. Thus both the numerator and
  # denominator of oracle_z use the oracle index.
  #
  # We also compare the actual feasible-versus-oracle difference
  # with the first-order generated-index approximation.
  #
  # None of these quantities enters the feasible estimator,
  # standard error, or confidence interval.
  # ----------------------------------------------------------
  
  oracle_fhat_x <- NA_real_
  oracle_Omega <- NA_real_
  oracle_se <- NA_real_
  oracle_z <- NA_real_
  
  delta_actual <- NA_real_
  delta_linear <- NA_real_
  linearization_error <- NA_real_
  
  if (!is.null(beta_true)) {
    beta0 <- canonicalize_beta_first(beta_true)
    
    # --------------------------------------------------------
    # Fully oracle KRR fit.
    # --------------------------------------------------------
    
    oracle_fit <-
      fit_feasible_krr_arm(
        X = X,
        y = y,
        arm = arm,
        prob_mat = prob_mat,
        arm_id = arm_id,
        t = t,
        beta_hat = beta0,
        lambda_t = lambda_t,
        kernel = kernel,
        adaptive_bandwidth = adaptive_bandwidth,
        sigma = sigma,
        l = l,
        v = v,
        numerical_ridge = numerical_ridge
      )
    
    u_x_oracle <-
      sum(
        x * beta0
      )
    
    oracle_fhat_x <- predict_krr_fit(oracle_fit, u_x_oracle)
    
    # --------------------------------------------------------
    # Oracle regularized inverse direction
    #
    #   v_x^or = A_or^{-1} K_{u_x}.
    # --------------------------------------------------------
    
    oracle_vx <- regularized_inverse_direction(
        fit = oracle_fit,
        u_x = u_x_oracle,
        numerical_ridge = numerical_ridge
      )
    
    # --------------------------------------------------------
    # Fully oracle KRR influence
    #
    #   d_s^or  = residual_s^or v_x^or(U_s^or).
    #
    # Observed IPW influence:
    #
    #   R_s^or = I(A_s=i)/p_{s,i} d_s^or.
    # --------------------------------------------------------
    
    oracle_krr_influence <- oracle_fit$residual_active *  oracle_vx$v_active
    
    oracle_R <- numeric(t)
    
    oracle_R[oracle_fit$idx] <- oracle_fit$w * oracle_krr_influence
    
    oracle_R_centered <- oracle_R - mean(oracle_R)
    
    oracle_Omega <-  sum(oracle_R_centered^2) / t^(1 + rho)
    
    oracle_Omega <-  max(as.numeric(oracle_Omega),0)
    
    oracle_se <- t^(-(1 - rho) / 2) * sqrt(oracle_Omega)
    
    # --------------------------------------------------------
    # Fully oracle studentized statistic.
    # --------------------------------------------------------
    
    oracle_z <- if (
      !is.null(f_true_x) &&
      is.finite(oracle_se) &&
      oracle_se > 0
    ) {
      (
        as.numeric(oracle_fhat_x) -
          as.numeric(f_true_x)
      ) /
        oracle_se
    } else {
      NA_real_
    }
    
    # --------------------------------------------------------
    # Generated-index linearization diagnostic.
    #
    # Delta_actual
    #   = fhat_feasible(x^T beta_hat) - fhat_oracle(x^T beta_true).
    #
    # Delta_linear
    #   = c_x^T(beta_hat-beta_true).
    # --------------------------------------------------------
    
    delta_actual <- as.numeric(fhat_x) - as.numeric(oracle_fhat_x)
    
    beta_difference <- beta_hat - beta0
    
    delta_linear <- as.numeric(crossprod(c_x, beta_difference))
    
    linearization_error <- delta_actual - delta_linear
  }
  
  # ----------------------------------------------------------
  # Step 5:
  # Construct the two components of the feasible influence.
  # ----------------------------------------------------------
  
  # W_s for active observations.
  
  score_active <- idx_inf$scores[fit$idx,,drop = FALSE]
  
  # Rows equal
  #   {J(m_hat) W_s Y_s}^T.
  
  index_if_no_ipw <- (score_active * fit$y_active) %*% t(J_hat)
  
  # Generated-index component:
  # C_hat^x {J(m_hat) W_s Y_s}.
  
  generated_term <- as.numeric(index_if_no_ipw %*% c_x)
  
  # KRR component of the feasible influence:
  #   residual_s * v_hat_x(U_s).
  
  oracle_krr_term <- fit$residual_active * vx$v_active
  
  # Combined influence before the outer IPW factor.
  
  d_active <- oracle_krr_term + generated_term
  
  # ----------------------------------------------------------
  # Step 5b:
  # Observed IPW influence and exact variance decomposition.
  # ----------------------------------------------------------
  
  # Full observed influence:
  #
  #   R_s = I(A_s=i)/p_{s,i}{d_KRR,s + d_beta,s}.
  
  R <- numeric(t)
  
  R[fit$idx] <- fit$w * d_active
  
  # Separate observed components.
  
  R_krr <- numeric(t)
  R_beta <- numeric(t)
  
  R_krr[fit$idx] <- fit$w *oracle_krr_term
  
  R_beta[fit$idx] <- fit$w * generated_term
  
  # Algebraic identity check:
  #   R = R_KRR + R_beta.
  
  reconstruction_error <- max(abs(R -(R_krr + R_beta)))
  
  if (
    !is.finite(reconstruction_error) ||
    reconstruction_error > 1e-8
  ) {
    warning(
      "R does not numerically equal R_krr + R_beta. ",
      "Maximum discrepancy = ",
      reconstruction_error
    )
  }
  
  # ----------------------------------------------------------
  # Center the total influence and each component separately.
  # ----------------------------------------------------------
  
  R_bar <- mean(R)
  R_krr_bar <- mean(R_krr)
  R_beta_bar <- mean(R_beta)
  R_centered <- R - R_bar
  R_krr_centered <- R_krr - R_krr_bar
  R_beta_centered <- R_beta - R_beta_bar
  
  # ----------------------------------------------------------
  # Exact decomposition:
  #
  # Omega_total = Omega_KRR + Omega_beta + 2 Omega_cross.
  # ----------------------------------------------------------
  
  scale_Omega <- t^(1 + rho)
  
  Omega_krr <- sum(R_krr_centered^2) / scale_Omega
  
  Omega_beta <-  sum(R_beta_centered^2) /scale_Omega
  
  Omega_cross <- sum(R_krr_centered * R_beta_centered) /scale_Omega
  
  Omega_from_parts <- Omega_krr + Omega_beta +  2 * Omega_cross
  
  Omega_hat_x <- sum(R_centered^2) /scale_Omega
  
  decomposition_error <- as.numeric(Omega_hat_x - Omega_from_parts)
  
  if (
    !isTRUE(
      all.equal(
        as.numeric(Omega_hat_x),
        as.numeric(Omega_from_parts),
        tolerance = 1e-8
      )
    )
  ) {
    warning(
      "Variance decomposition does not match total Omega. ",
      "Difference = ",
      decomposition_error
    )
  }
  
  Omega_hat_x <-  max(as.numeric(Omega_hat_x),0)
  
  # ----------------------------------------------------------
  # Diagnostic correlation between the two observed influence
  # components.
  #
  # A correlation near -1 can indicate strong cancellation.
  # ----------------------------------------------------------
  
  sd_R_krr <- stats::sd(R_krr)
  sd_R_beta <- stats::sd(R_beta)
  
  influence_cor <- if (
    is.finite(sd_R_krr) &&
    is.finite(sd_R_beta) &&
    sd_R_krr > 0 &&
    sd_R_beta > 0
  ) {
    stats::cor(
      R_krr,
      R_beta
    )
  } else {
    NA_real_
  }
  
  # ----------------------------------------------------------
  # Fraction of the sum of the two marginal variance
  # components remaining after inclusion of the cross term.
  #
  # Values much smaller than 1 indicate strong cancellation.
  # ----------------------------------------------------------
  
  marginal_variance_sum <- Omega_krr + Omega_beta
  
  cancellation_ratio <- if (
    is.finite(marginal_variance_sum) &&
    marginal_variance_sum > 0
  ) {
    Omega_hat_x /
      marginal_variance_sum
  } else {
    NA_real_
  }
  
  # ----------------------------------------------------------
  # Remainder-condition diagnostic (Corollary 2).
  #
  # Corollary 2 requires
  #
  #   N_i(lambda_t) lambda_t^{-a} {1 + ||A_i(lambda_t)^{-1/2} K_{u_x}||_K^2}
  #     / (t^{1-rho} Omega^x_{i,lambda_t})  -> 0,
  #
  # where a is the exponent of Assumption 4 (any a in (0,1] for the ball
  # design and the Gaussian kernel, Lemma S.6).  We report its plug-in
  # analogue, with N_hat(lambda_t) = tr{Sigma_hat (Sigma_hat + lambda_t I)^{-1}}
  # and ||A_hat^{-1/2} K_{u_hat_x}||_K^2 = v_hat_x(u_hat_x).
  #
  # IMPORTANT:
  # This is NOT an estimated remainder; it is the scale that the
  # condition requires to be small.
  # ----------------------------------------------------------
  
  N_hat <- effective_dimension_hat(fit)
  
  remainder_scale <- if (
    is.finite(Omega_hat_x) &&
    Omega_hat_x > 0
  ) {
    N_hat * lambda_t^(-feature_exponent) *
      (1 + max(vx$v_at_x, 0)) /
      (t^(1 - rho) * Omega_hat_x)
  } else {
    Inf
  }
  
  # ----------------------------------------------------------
  # Step 6:
  # Studentized fixed-context confidence interval.
  # ----------------------------------------------------------
  
  zcrit <- stats::qnorm(
    1 - (1 - level) / 2
  )
  
  se_x <- t^(-(1 - rho) / 2) * sqrt(Omega_hat_x)
  
  # ----------------------------------------------------------
  # Compare the observed generated-index linearization error
  # with the inferential standard-error scale.
  #
  # Simulation diagnostic only.
  # ----------------------------------------------------------
  
  standardized_linearization_error <- if (
    is.finite(linearization_error) &&
    is.finite(se_x) &&
    se_x > 0
  ) {
    linearization_error / se_x
  } else {
    NA_real_
  }
  
  ci <- c(
    lower =
      as.numeric(fhat_x) -
      zcrit * se_x,
    
    upper =
      as.numeric(fhat_x) +
      zcrit * se_x
  )
  
  # ----------------------------------------------------------
  # Output
  # ----------------------------------------------------------
  
  out <- list(
    arm_id = arm_id,
    t = t,
    rho = rho,
    lambda_t = lambda_t,
    level = level,
    
    x = x,
    u_x_hat = u_x_hat,
    
    fhat_x = as.numeric(fhat_x),
    fprime_x = as.numeric(fprime_x),
    
    Omega_hat_x = Omega_hat_x,
    se_x = se_x,
    ci = ci,
    
    index = idx_inf,
    krr_fit = fit,
    
    v_x_active = vx$v_active,
    vprime_x_active = vx$vprime_active,
    
    c_B = c_B,
    c_x = c_x,
    
    # Fully oracle-index KRR diagnostics
    oracle_fhat_x = as.numeric(oracle_fhat_x),
    oracle_Omega = as.numeric(oracle_Omega),
    oracle_se = as.numeric(oracle_se),
    oracle_z = as.numeric(oracle_z),
    
    # Generated-index linearization diagnostics
    delta_actual = as.numeric(delta_actual),
    delta_linear = as.numeric(delta_linear),
    linearization_error = as.numeric(linearization_error),
    standardized_linearization_error =
      as.numeric(standardized_linearization_error),
    
    # Feasible influence components
    oracle_krr_term = oracle_krr_term,
    generated_index_term = generated_term,
    d_active = d_active,
    
    R = R,
    R_bar = R_bar,
    
    # Variance-decomposition diagnostics
    R_krr = R_krr,
    R_beta = R_beta,
    
    R_krr_bar = R_krr_bar,
    R_beta_bar = R_beta_bar,
    
    Omega_krr = as.numeric(Omega_krr),
    Omega_beta = as.numeric(Omega_beta),
    Omega_cross = as.numeric(Omega_cross),
    Omega_from_parts = as.numeric(Omega_from_parts),
    
    influence_cor = influence_cor,
    cancellation_ratio = as.numeric(cancellation_ratio),
    
    reconstruction_error = as.numeric(reconstruction_error),
    decomposition_error = as.numeric(decomposition_error),
    
    # Remainder-condition diagnostic (Corollary 2)
    remainder_scale = as.numeric(remainder_scale),
    effective_dim = as.numeric(N_hat),
    feature_exponent = feature_exponent
  )
  
  # ----------------------------------------------------------
  # Optional Monte Carlo evaluation against the true target.
  # ----------------------------------------------------------
  
  if (!is.null(f_true_x)) {
    
    out$f_true_x <-
      as.numeric(f_true_x)
    
    out$covered <-
      out$f_true_x >= ci[1] &&
      out$f_true_x <= ci[2]
    
    if (
      is.finite(se_x) &&
      se_x > 0
    ) {
      out$z_value <-
        (out$fhat_x -
           out$f_true_x) /
        se_x
    } else {
      out$z_value <- NA_real_
    }
  }
  
  out
}


# ------------------------------------------------------------
# 3. Future-context inference
# ------------------------------------------------------------
#
# In the simulation design, X_{t+1} is independent of F_t.
# We therefore set
#
#   x = X_{t+1}
#
# and target
#
#   f_i(X_{t+1}^T beta_i).
# ------------------------------------------------------------

link_inference_future_context <- function(
    X, y, arm, prob_mat,
    arm_id, t,
    rho, lambda_t, score_fun,
    level = 0.95,
    kernel = c("RBF_Gauss", "matern"),
    adaptive_bandwidth = FALSE,
    sigma = 1, l = 1, v = 2.5,
    beta_true = NULL,
    f_true_next = NULL,
    numerical_ridge = 1e-10,
    feature_exponent = 0.1
) {
  
  if (t + 1L > nrow(X)) {
    stop("X_{t+1} is not available.")
  }
  
  link_inference_fixed_context(
    X = X,
    y = y,
    arm = arm,
    prob_mat = prob_mat,
    arm_id = arm_id,
    t = t,
    x = X[t + 1L, ],
    rho = rho,
    lambda_t = lambda_t,
    score_fun = score_fun,
    level = level,
    kernel = kernel,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma = sigma,
    l = l,
    v = v,
    beta_true = beta_true,
    f_true_x = f_true_next,
    numerical_ridge = numerical_ridge,
    feature_exponent = feature_exponent
  )
}


# ------------------------------------------------------------
# 4. Optional fixed-u pointwise CI
# ------------------------------------------------------------
#
# This targets f_i(u) for a fixed scalar u.
#
# Since the evaluation point does not move with beta_hat,
# C_hat(u) contains only the B_hat contribution and not
#
#   f_hat'(u) x^T b.
#
# The same variance decomposition is included here for
# diagnostic consistency.
# ------------------------------------------------------------

link_inference_fixed_u <- function(
    X, y, arm, prob_mat,
    arm_id, t, u,
    rho, lambda_t, score_fun,
    level = 0.95,
    kernel = c("RBF_Gauss", "matern"),
    adaptive_bandwidth = FALSE,
    sigma = 1, l = 1, v = 2.5,
    f_true_u = NULL,
    numerical_ridge = 1e-10,
    feature_exponent = 0.1
) {
  
  kernel <- match.arg(kernel)
  
  X <- as.matrix(X)
  
  if (t > nrow(X)) {
    stop("t exceeds the available sample size.")
  }
  
  if (rho < 0 || rho >= 1) {
    stop("rho must satisfy 0 <= rho < 1.")
  }
  
  if (!is.finite(lambda_t) || lambda_t <= 0) {
    stop("lambda_t must be positive.")
  }
  
  if (adaptive_bandwidth) {
    warning(
      "The current feasible derivative CLT treats the kernel bandwidth as fixed. ",
      "With adaptive_bandwidth=TRUE, derivatives below condition on the fitted ",
      "bandwidth and do not differentiate the bandwidth-selection rule."
    )
  }
  
  # ----------------------------------------------------------
  # Index estimator
  # ----------------------------------------------------------
  
  idx_inf <- index_inference_at_t(
    X = X,
    y = y,
    arm = arm,
    prob_mat = prob_mat,
    arm_id = arm_id,
    t = t,
    rho = rho,
    score_fun = score_fun,
    level = level
  )
  
  # ----------------------------------------------------------
  # Feasible KRR
  # ----------------------------------------------------------
  
  fit <- fit_feasible_krr_arm(
    X = X,
    y = y,
    arm = arm,
    prob_mat = prob_mat,
    arm_id = arm_id,
    t = t,
    beta_hat = idx_inf$beta_hat,
    lambda_t = lambda_t,
    kernel = kernel,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma = sigma,
    l = l,
    v = v,
    numerical_ridge = numerical_ridge
  )
  
  fhat_u <- predict_krr_fit(
    fit,
    u
  )
  
  # ----------------------------------------------------------
  # f_hat'(U_s) at active observations.
  # ----------------------------------------------------------
  
  D1_K <- kernel_d1_matrix_1d(
    fit$u,
    fit$u,
    fit$kernel,
    fit$sigma,
    fit$l,
    fit$v
  )
  
  fprime_active <-
    as.numeric(
      D1_K %*%
        fit$alpha
    )
  
  # ----------------------------------------------------------
  # Regularized inverse direction at fixed u.
  # ----------------------------------------------------------
  
  vu <- regularized_inverse_direction(
    fit = fit,
    u_x = u,
    numerical_ridge = numerical_ridge
  )
  
  # ----------------------------------------------------------
  # B_hat contribution
  # ----------------------------------------------------------
  
  bracket <-
    fit$residual_active *
    vu$vprime_active -
    fprime_active *
    vu$v_active
  
  c_B <- colSums(
    fit$X_active *
      (fit$w * bracket)
  ) / t
  
  # ----------------------------------------------------------
  # Influence components
  # ----------------------------------------------------------
  
  score_active <-
    idx_inf$scores[
      fit$idx,
      ,
      drop = FALSE
    ]
  
  index_if_no_ipw <-
    (score_active * fit$y_active) %*%
    t(idx_inf$J_hat)
  
  generated_term <-
    as.numeric(
      index_if_no_ipw %*%
        c_B
    )
  
  oracle_krr_term <-
    fit$residual_active *
    vu$v_active
  
  d_active <-
    oracle_krr_term +
    generated_term
  
  # ----------------------------------------------------------
  # Observed IPW influence
  # ----------------------------------------------------------
  
  R <- numeric(t)
  R_krr <- numeric(t)
  R_beta <- numeric(t)
  
  R[fit$idx] <-
    fit$w *
    d_active
  
  R_krr[fit$idx] <-
    fit$w *
    oracle_krr_term
  
  R_beta[fit$idx] <-
    fit$w *
    generated_term
  
  reconstruction_error <-
    max(
      abs(
        R -
          (R_krr + R_beta)
      )
    )
  
  if (
    !is.finite(reconstruction_error) ||
    reconstruction_error > 1e-8
  ) {
    warning(
      "R does not numerically equal R_krr + R_beta. ",
      "Maximum discrepancy = ",
      reconstruction_error
    )
  }
  
  # ----------------------------------------------------------
  # Centered variance decomposition
  # ----------------------------------------------------------
  
  R_bar <- mean(R)
  R_krr_bar <- mean(R_krr)
  R_beta_bar <- mean(R_beta)
  
  R_centered <-  R - R_bar
  
  R_krr_centered <- R_krr - R_krr_bar
  
  R_beta_centered <- R_beta - R_beta_bar
  
  scale_Omega <- t^(1 + rho)
  
  Omega_krr <-  sum(R_krr_centered^2) /scale_Omega
  
  Omega_beta <- sum(R_beta_centered^2) /scale_Omega
  
  Omega_cross <- sum(R_krr_centered * R_beta_centered) /scale_Omega
  
  Omega_from_parts <- Omega_krr +  Omega_beta + 2 * Omega_cross
  
  Omega_hat <- sum(R_centered^2) /scale_Omega
  
  decomposition_error <-
    as.numeric(
      Omega_hat -
        Omega_from_parts
    )
  
  if (
    !isTRUE(
      all.equal(
        as.numeric(Omega_hat),
        as.numeric(Omega_from_parts),
        tolerance = 1e-8
      )
    )
  ) {
    warning(
      "Variance decomposition does not match total Omega. ",
      "Difference = ",
      decomposition_error
    )
  }
  
  Omega_hat <-
    max(
      as.numeric(Omega_hat),
      0
    )
  
  # ----------------------------------------------------------
  # Diagnostic correlation and cancellation
  # ----------------------------------------------------------
  
  sd_R_krr <- stats::sd(R_krr)
  sd_R_beta <- stats::sd(R_beta)
  
  influence_cor <- if (
    is.finite(sd_R_krr) &&
    is.finite(sd_R_beta) &&
    sd_R_krr > 0 &&
    sd_R_beta > 0
  ) {
    stats::cor(
      R_krr,
      R_beta
    )
  } else {
    NA_real_
  }
  
  marginal_variance_sum <-
    Omega_krr +
    Omega_beta
  
  cancellation_ratio <- if (
    is.finite(marginal_variance_sum) &&
    marginal_variance_sum > 0
  ) {
    Omega_hat /
      marginal_variance_sum
  } else {
    NA_real_
  }
  
  # ----------------------------------------------------------
  # Remainder-condition diagnostic: plug-in analogue of (C7) with
  # G = (K_u),
  #   N_i(lambda_t) lambda_t^{-a} ||A_i(lambda_t)^{-1/2} K_u||_K^2
  #     / (t^{1-rho} Omega_{i,lambda_t}(u)).
  # Not an estimated remainder.
  # ----------------------------------------------------------
  
  N_hat <- effective_dimension_hat(fit)
  
  remainder_scale <- if (
    is.finite(Omega_hat) &&
    Omega_hat > 0
  ) {
    N_hat * lambda_t^(-feature_exponent) * max(vu$v_at_x, 0) /
      (t^(1 - rho) * Omega_hat)
  } else {
    Inf
  }
  
  # ----------------------------------------------------------
  # Fixed-u confidence interval
  # ----------------------------------------------------------
  
  zcrit <- stats::qnorm(
    1 - (1 - level) / 2
  )
  
  se <- t^(-(1 - rho) / 2) *sqrt(Omega_hat)
  
  ci <- c(
    lower =
      as.numeric(fhat_u) -
      zcrit * se,
    
    upper =
      as.numeric(fhat_u) +
      zcrit * se
  )
  
  # ----------------------------------------------------------
  # Output
  # ----------------------------------------------------------
  
  out <- list(
    arm_id = arm_id,
    t = t,
    rho = rho,
    lambda_t = lambda_t,
    u = u,
    
    fhat_u = as.numeric(fhat_u),
    
    Omega_hat = Omega_hat,
    se = se,
    ci = ci,
    
    c_B = c_B,
    
    oracle_krr_term = oracle_krr_term,
    generated_index_term = generated_term,
    d_active = d_active,
    
    R = R,
    R_bar = R_bar,
    
    R_krr = R_krr,
    R_beta = R_beta,
    
    Omega_krr = as.numeric(Omega_krr),
    Omega_beta = as.numeric(Omega_beta),
    Omega_cross = as.numeric(Omega_cross),
    Omega_from_parts = as.numeric(Omega_from_parts),
    
    influence_cor = influence_cor,
    cancellation_ratio = as.numeric(cancellation_ratio),
    
    reconstruction_error = as.numeric(reconstruction_error),
    decomposition_error = as.numeric(decomposition_error),
    
    remainder_scale = as.numeric(remainder_scale),
    
    index = idx_inf,
    krr_fit = fit
  )
  
  if (!is.null(f_true_u)) {
    
    out$f_true_u <-
      as.numeric(f_true_u)
    
    out$covered <-
      out$f_true_u >= ci[1] &&
      out$f_true_u <= ci[2]
    
    if (
      is.finite(se) &&
      se > 0
    ) {
      out$z_value <-
        (out$fhat_u -
           out$f_true_u) /
        se
    } else {
      out$z_value <- NA_real_
    }
  }
  
  out
}