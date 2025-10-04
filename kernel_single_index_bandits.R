#Proposed algorithm:
kernel_egreedy_single_index_qv <- function(
    X,                      # T times d contexts
    T, arms,                # horizon, number of arms L
    prob,                   # function t -> epsilon_t in (0,1)
    lam_krr, lam_beta,      # t -> lambda_t (KRR)  and t -> lambda_{beta,t} (in theory this is 0)
    sig, T0,                # noise sd, warm-start (T0 >= L)
    mu_func,                # noiseless mean function
    beta_true, init_params, data_setting, setting = 3,
    kernel = c("RBF_Gauss","matern"),
    adap_bandwidth = TRUE, l = 1, v = 2.5, gam = NULL,
    deterministic_forced = TRUE,
    ## Inference controls
    alpha_rate = 0.5,                   # alpha in theorem
    prob_floor = 1e-3,                  # clip propensities
    infer_times = NULL                  # vector of t at which to compute QV
) {
  kernel <- match.arg(kernel)                    # match inputted kernel name
  stopifnot(nrow(X) >= T, T0 >= arms)
  if (!is.function(prob)) stop("'prob' must be a function of t.")
  lamK <- if (is.function(lam_krr)) lam_krr else function(t) lam_krr
  lamB <- if (is.function(lam_beta)) lam_beta else function(t) lam_beta
  
  #Initialize:
  d <- ncol(X)
  y <- rep(NA_real_, T)
  arm_select <- rep(NA_integer_, T)
  prob_mat <- matrix(NA_real_, T, arms)              # only filled for pulled arm
  fhat  <- matrix(NA_real_, T, arms)
  ftrue <- matrix(NA_real_, T, arms)
  regret <- avg_regret <- rep(0, T)
  
  # paths we store
  beta_hat_path      <- lapply(1:arms, function(i) matrix(NA_real_, T, d))  # normalized dir
  beta_hat_raw_path  <- lapply(1:arms, function(i) matrix(NA_real_, T, d))  # raŵ dir
  
  ## ---------- forced warm-start ----------
  for (t in 1:T0) {
    a <- ((t - 1) %% arms) + 1
    arm_select[t] <- a
    prob_mat[t, a] <- if (deterministic_forced) 1 else 1/arms
    mu <- mu_func(X[t, ], beta_true[[a]], setting, init_params[[a]], a, data_setting)
    ftrue[t, a] <- mu
    y[t] <- mu + stats::rnorm(1, 0, sig)
  }
  for (t in 1:T0) {
    for (i in 1:arms){
      if (is.na(ftrue[t, i]))
        ftrue[t, i] <- mu_func(X[t, ], beta_true[[i]], setting, init_params[[i]], i, data_setting)
    }
  }
  
  ## ---------- main loop ----------
  for (t in T0:(T - 1)) {
    # (1) score matrix up to time t
    U <- score_normal(X[1:t, , drop = FALSE])$U
    
    # (2) hat{\beta}_i via IPW ridge in score space
    for (i in 1:arms) {
      w_i <- ifelse(arm_select[1:t] == i, 1 / pmax(prob_mat[1:t, i], prob_floor), 0)
      A <- (t(U) %*% (U * w_i)) / t + lamB(t) * diag(d)
      # A <- A + 1e-8 * diag(d)
      b <- drop(t(U) %*% (y[1:t] * w_i)) / t
      
      beta_raw <- tryCatch(solve(A, b), error = function(e) MASS::ginv(A) %*% b)   # <--- raw \hat{\beta}
      beta_hat_raw_path[[i]][t, ] <- as.numeric(beta_raw)                           # <-- store raw
      
      # normalize direction & fix sign (for prediction on z = x^T beta/||beta||)
      beta_i <- beta_raw
      nrm <- sqrt(sum(beta_i^2))
      if (nrm > 0) beta_i <- beta_i / nrm
      jnz <- which(abs(beta_i) > 1e-8)[1]
      if (!is.na(jnz) && beta_i[jnz] < 0) beta_i <- -beta_i
      
      beta_hat_path[[i]][t, ] <- as.numeric(beta_i)                                 # <-- store normalized
    }
    
    # (3) per-arm IPW-KRR at x_{t+1} on z_i = x^T beta_i (normalized direction)
    vals <- numeric(arms)
    for (i in 1:arms) {
      beta_i <- beta_hat_path[[i]][t, ]
      z_hist <- as.numeric(X[1:t, , drop = FALSE] %*% beta_i)
      z_new  <- as.numeric(X[t + 1, ] %*% beta_i)
      
      if (kernel == "RBF_Gauss") {
        sigma <- if (adap_bandwidth) {
          pw <- dist(z_hist, diag = FALSE, upper = FALSE)
          if (length(pw)) stats::median(as.numeric(pw)) else 1
        } else { if (is.null(gam)) stop("Provide 'gam' when adap_bandwidth=FALSE.") ; gam }
        K  <- outer(z_hist, z_hist, function(a, b) k1d_rbf(a, b, sigma))
        kx <- vapply(z_hist, function(a) k1d_rbf(a, z_new, sigma), numeric(1))
      } else {
        K  <- outer(z_hist, z_hist, function(a, b) k1d_matern(a, b, l = l, v = v))
        kx <- vapply(z_hist, function(a) k1d_matern(a, z_new, l = l, v = v), numeric(1))
      }
      
      w_i <- ifelse(arm_select[1:t] == i, 1 / pmax(prob_mat[1:t, i], prob_floor), 0)
      W   <- diag(w_i, t)
      A   <- W %*% K + lamK(t) * t * diag(t)
      A   <- A + 1e-8 * diag(t)
      alpha <- tryCatch(solve(A, W %*% y[1:t]), error = function(e) MASS::ginv(A) %*% (W %*% y[1:t]))
      vals[i] <- drop(crossprod(kx, alpha))         # IPWKR estimator
      
      ftrue[t + 1, i] <- mu_func(X[t + 1, ], beta_true[[i]], setting, init_params[[i]], i, data_setting)
      fhat [t + 1, i] <- vals[i]
    }
    
    # (4) epsilon-greedy choose a_{t+1}; log actual propensity for pulled arm
    eps <- prob(t + 1)
    sel <- pick_arm_eps(vals, eps)
    a_t1 <- sel$arm
    arm_select[t + 1] <- a_t1
    prob_mat[t + 1, a_t1] <- sel$p_arm
    
    # (5) observe reward
    y[t + 1] <- ftrue[t + 1, arm_select[t + 1]] + stats::rnorm(1, 0, sig)
    
    # (6) regret
    best <- max(ftrue[t + 1, ])
    regret[t + 1] <- regret[t] + (best - ftrue[t + 1, arm_select[t + 1]])
    avg_regret[t + 1] <- regret[t + 1] / (t + 1)
  }
  
  ## ---------- Parametric inference: QV covariance & studentized stats ----------
  if (is.null(infer_times)) infer_times = round(seq(50, T - 1, length.out = 9)) #checkpoints for inference + final
  infer_times <- sort(unique(infer_times[infer_times >= T0 & infer_times <= T]))
  
  V_qv <- vector("list", arms)
  Z_qv <- vector("list", arms)
  for (i in 1:arms) {
    V_qv[[i]] <- list(); Z_qv[[i]] <- list()
    for (tt in infer_times) {
      beta_it <- beta_hat_raw_path[[i]][tt, ]                     # <-- use raw index at time t
      if (anyNA(beta_it) || !all(is.finite(beta_it))) next
      V <- qv_cov_for_arm(X, y, arm_select, prob_mat, i, tt, beta_hat_it = beta_it,
                          lam_beta_t = lamB(tt), alpha_rate = alpha_rate,
                          prob_floor = prob_floor)
      V <- (V + t(V)) / 2
      V_chol <- tryCatch(chol(V), error = function(e) NULL)
      delta <- tt^alpha_rate * (beta_it - if (!is.null(beta_true)) beta_true[[i]] else rep(0, length(beta_it)))
      z <- if (!is.null(V_chol)) backsolve(V_chol, delta, transpose = TRUE) else MASS::ginv(V) %*% delta
      V_qv[[i]][[as.character(tt)]] <- V
      Z_qv[[i]][[as.character(tt)]] <- as.numeric(z)
    }
  }
  
  list(
    regret = regret, avg_regret = avg_regret,
    arm = arm_select, probs = prob_mat,
    fhat = fhat, ftrue = ftrue,
    beta_hat_path = beta_hat_path,             # normalized direction (unit, sign-fixed)
    beta_hat_raw_path = beta_hat_raw_path,     # <--  raw direction
    V_qv = V_qv,            # per-arm, per-time QV covariance matrices
    Z_qv = Z_qv             # studentized vectors ~ N(0, I_d) under CLT
  )
}
