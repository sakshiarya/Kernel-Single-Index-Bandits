# ============================================================
# Kernel Single-Index Bandit (K-SIEGE) with epsilon-greedy allocation
# ============================================================
#
# At time t, the algorithm estimates
#
# m_hat_{i,t} = t^{-1} sum_{s=1}^t I(A_s=i)/p_{s,i} S(X_s) Y_s,
#
# and
#
# beta_hat_{i,t} = sign(m_hat_{i,t,1}) m_hat_{i,t} / ||m_hat_{i,t}||_2.
#
# It then fits the feasible IPW-KRR estimator using the projected
# indices U_hat_{s,i,t} = X_s^T beta_hat_{i,t}, predicts the reward
# at X_{t+1}, and selects A_{t+1} using epsilon-greedy allocation.
#
# Inference is implemented separately in inference_functions.R and
# is not used by the policy.
# ============================================================

kernel_egreedy_single_index <- function(
    X, T, arms, prob, lam_krr, sig, T0,
    score_fun,
    mu_func, beta_true, init_params, data_setting, setting = 3,
    kernel = c("RBF_Gauss", "matern"),
    adaptive_bandwidth = FALSE,
    sigma_kernel = 1, l = 1, v = 2.5,
    deterministic_warm_start = FALSE,
    verbose = FALSE
) {
  kernel <- match.arg(kernel)
  X <- as.matrix(X)
  
  stopifnot(nrow(X) >= T, T0 >= arms, arms >= 2)
  if (!is.function(prob)) stop("'prob' must be a function of t.")
  if (!is.function(lam_krr)) {
    lam_value <- lam_krr
    lam_krr <- function(t) lam_value
  }
  if (!is.function(score_fun)) stop("score_fun must be a function returning S(X) row-wise.")
  
  if (adaptive_bandwidth) {
    warning(
      "adaptive_bandwidth=TRUE is a practical option. The current derivative-based ",
      "link CLT treats the kernel (including its bandwidth) as fixed. For a literal ",
      "implementation of the stated inference theorem, use adaptive_bandwidth=FALSE."
    )
  }
  
  d <- ncol(X)
  y <- rep(NA_real_, T)
  arm_path <- rep(NA_integer_, T)
  prob_mat <- matrix(0, T, arms)
  fhat <- matrix(NA_real_, T, arms)
  ftrue <- matrix(NA_real_, T, arms)
  regret <- rep(0, T)
  avg_regret <- rep(0, T)
  
  m_hat_path <- lapply(seq_len(arms), function(i) matrix(NA_real_, T, d))
  beta_hat_path <- lapply(seq_len(arms), function(i) matrix(NA_real_, T, d))
  
  ## ---------- Warm start ---------- ##
  # Main simulations use uniform randomized allocation during the first T0
  # rounds, so p_{t,i} = 1 / L for every arm. The deterministic option is
  # retained only as an implementation option and is not used in the paper.
  for (tt in seq_len(T0)) {
    if (deterministic_warm_start) {
      a <- ((tt - 1L) %% arms) + 1L
      probs <- rep(0, arms)
      probs[a] <- 1
    } else {
      probs <- rep(1 / arms, arms)
      a <- sample.int(arms, 1L, prob = probs)
    }
    
    arm_path[tt] <- a
    prob_mat[tt, ] <- probs
    
    mu <- mu_func(
      X[tt, ], beta_true[[a]], setting,
      init_params[[a]], a, data_setting
    )
    y[tt] <- mu + stats::rnorm(1, 0, sig)
    
    for (i in seq_len(arms)) {
      ftrue[tt, i] <- mu_func(
        X[tt, ], beta_true[[i]], setting,
        init_params[[i]], i, data_setting
      )
    }

    # Regret R_t includes the warm-start rounds (Section 6).
    inst_regret <- max(ftrue[tt, ]) - ftrue[tt, a]
    regret[tt] <- (if (tt > 1L) regret[tt - 1L] else 0) + inst_regret
    avg_regret[tt] <- regret[tt] / tt
  }
  
  # ---------- Main sequential loop ----------
  for (tt in T0:(T - 1L)) {
    if (verbose && tt %% 50L == 0L) message("Iteration: ", tt)
    
    scores <- as.matrix(score_fun(X[seq_len(tt), , drop = FALSE]))
    if (!all(dim(scores) == c(tt, d))) {
      stop("score_fun(X[1:t,]) must return a t x d matrix.")
    }
    
    # 1. Revised Stein-moment index estimator for every arm.
    for (i in seq_len(arms)) {
      ipw <- exact_ipw(
        arm = arm_path[seq_len(tt)],
        probs_i = prob_mat[seq_len(tt), i],
        arm_id = i
      )
      
      Psi <- scores * (ipw * y[seq_len(tt)])
      m_hat <- colMeans(Psi)
      beta_hat <- signed_normalize_moment(m_hat)
      
      m_hat_path[[i]][tt, ] <- m_hat
      beta_hat_path[[i]][tt, ] <- beta_hat
    }
    
    # 2. Feasible IPW-KRR prediction for X_{t+1}.
    vals <- numeric(arms)
    for (i in seq_len(arms)) {
      beta_hat <- beta_hat_path[[i]][tt, ]
      lambda_t <- lam_krr(tt)
      if (!is.finite(lambda_t) || lambda_t <= 0) stop("lam_krr(t) must be positive.")
      
      fit <- fit_feasible_krr_arm(
        X = X,
        y = y,
        arm = arm_path,
        prob_mat = prob_mat,
        arm_id = i,
        t = tt,
        beta_hat = beta_hat,
        lambda_t = lambda_t,
        kernel = kernel,
        adaptive_bandwidth = adaptive_bandwidth,
        sigma = sigma_kernel,
        l = l,
        v = v
      )
      
      u_new <- sum(X[tt + 1L, ] * beta_hat)
      vals[i] <- predict_krr_fit(fit, u_new)
      
      fhat[tt + 1L, i] <- vals[i]
      ftrue[tt + 1L, i] <- mu_func(
        X[tt + 1L, ], beta_true[[i]], setting,
        init_params[[i]], i, data_setting
      )
    }
    
    # 3. epsilon-greedy allocation.
    eps <- prob(tt + 1L)
    sel <- pick_arm_eps(vals, eps)
    a_next <- sel$arm
    arm_path[tt + 1L] <- a_next
    prob_mat[tt + 1L, ] <- sel$probs
    
    y[tt + 1L] <- ftrue[tt + 1L, a_next] + stats::rnorm(1, 0, sig)
    
    best <- max(ftrue[tt + 1L, ])
    inst_regret <- best - ftrue[tt + 1L, a_next]
    regret[tt + 1L] <- regret[tt] + inst_regret
    avg_regret[tt + 1L] <- regret[tt + 1L] / (tt + 1L)
  }
  
  list(
    X = X,
    y = y,
    arm = arm_path,
    probs = prob_mat,
    fhat = fhat,
    ftrue = ftrue,
    m_hat_path = m_hat_path,
    beta_hat_path = beta_hat_path,
    regret = regret,
    avg_regret = avg_regret,
    T0 = T0,
    arms = arms,
    kernel = kernel,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma_kernel = sigma_kernel,
    l = l,
    v = v
  )
}
