# Proposed algorithm with QV-based inference
kernel_egreedy_single_index_qv <- function(
    X,                      # T x d contexts
    T, arms,                # horizon, number of arms L
    prob,                   # function t -> epsilon_t in (0,1)
    lam_krr, lam_beta,      # t -> lambda_t (KRR) and t -> lambda_{beta,t}
    sig, T0,                # noise sd, warm-start (T0 >= L)
    mu_func,                # noiseless mean function
    beta_true, init_params, data_setting, setting = 3,
    kernel = c("RBF_Gauss","matern"),
    adap_bandwidth = TRUE, l = 1, v = 2.5, gam = NULL,
    deterministic_forced = TRUE,
    ## Inference controls
    alpha_rate = 0.5,                   # alpha in CLT
    prob_floor = 0.05,                  # ↑ more conservative
    infer_times = NULL,                  # t's for QV checkpoints
    gamma_rate = 0.25,                 # power rate in CLT
    zeta = 0.3,                   # KRR regularization schedule: lambda_t = t^{-zeta}
    rho = 1,                      # eigenvalue decay rate (e.g. RKHS smoothness)
    gamma_AS = 0.25                       #e-value decay rate A&S
) {
  kernel <- match.arg(kernel)
  stopifnot(nrow(X) >= T, T0 >= arms)
  if (!is.function(prob)) stop("'prob' must be a function of t.")
  lamK <- if (is.function(lam_krr)) lam_krr else function(t) lam_krr
  lamB <- if (is.function(lam_beta)) lam_beta else function(t) lam_beta
  
  d <- ncol(X)
  y <- rep(NA_real_, T)
  arm_select <- rep(NA_integer_, T)
  prob_mat <- matrix(NA_real_, T, arms)
  fhat  <- matrix(NA_real_, T, arms)
  ftrue <- matrix(NA_real_, T, arms)
  regret <- avg_regret <- rep(0, T)
  
  beta_hat_path      <- lapply(1:arms, function(i) matrix(NA_real_, T, d))  # normalized
  beta_hat_raw_path  <- lapply(1:arms, function(i) matrix(NA_real_, T, d))  # raw
  
  ## ---------- forced warm-start ----------
  for (t in 1:T0) {
    a <- ((t - 1) %% arms) + 1
    arm_select[t] <- a
    prob_mat[t, ] <- rep(0, arms)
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
    if (t %% 10 == 0) {
      cat("Iteration:", t, "\n")
    }
    # (1) score matrix up to time t
    U <- score_normal(X[1:t, , drop = FALSE], ridge = 1e-6)$U
    if ((t %in% infer_times)) {
      if (!exists("score_mats")) score_mats <- list()
      score_mats[[as.character(t)]] <- U
    }
    # (2)̂\hat{beta} _i via IPW ridge in score space (raw & normalized)
    for (i in 1:arms) {
      w_i <- ifelse(arm_select[1:t] == i, 1 / pmax(prob_mat[1:t, i], prob_floor), 0)
      A <- (t(U) %*% (U * w_i)) / t + lamB(t) * diag(d)
      A <- A + 1e-8 * diag(d)                                                   #small ridge to stabilize raw beta estimates.
      b <- drop(t(U) %*% (y[1:t] * w_i)) / t
      
      beta_raw <- tryCatch(solve(A, b), error = function(e) MASS::ginv(A) %*% b)
      beta_hat_raw_path[[i]][t, ] <- as.numeric(beta_raw)
      
      beta_i <- beta_raw
      nrm <- sqrt(sum(beta_i^2))
      if (nrm > 0) beta_i <- beta_i / nrm
      jnz <- which(abs(beta_i) > 1e-8)[1]
      if (!is.na(jnz) && beta_i[jnz] < 0) beta_i <- -beta_i
      beta_hat_path[[i]][t, ] <- as.numeric(beta_i)
    }
    
    # (3) per-arm IPW-KRR prediction at x_{t+1}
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
      A <- (w_i * K) + lamK(t) * t * diag(t) + 1e-8 * diag(t)
      A   <- A + 1e-8 * diag(t)
      rhs <- w_i * y[1:t]  # No need for W
      
      L <- tryCatch(chol(A), error = function(e) NULL)
      if (!is.null(L)) {
        z <- forwardsolve(t(L), rhs)
        alpha <- backsolve(L, z)
      } else {
        # Fallback: add larger ridge and retry Cholesky before using a solver
        A_eps <- A + 1e-6 * diag(t)
        L2 <- tryCatch(chol(A_eps), error = function(e) NULL)
        if (!is.null(L2)) {
          z <- forwardsolve(t(L2), rhs)
          alpha <- backsolve(L2, z)
        } else {
          # Final fallback: use QR-based least squares (fast and stable)
          alpha <- qr.solve(A_eps, rhs)
        }
      }
      vals[i] <- drop(crossprod(kx, alpha))
      
      ftrue[t + 1, i] <- mu_func(X[t + 1, ], beta_true[[i]], setting, init_params[[i]], i, data_setting)
      fhat [t + 1, i] <- vals[i]
    }
    
    # (4) epsilon-greedy choose a_{t+1}; log propensities for all arms
    eps <- prob(t + 1)
    sel <- pick_arm_eps(vals, eps)
    a_t1 <- sel$arm
    arm_select[t + 1] <- a_t1
    prob_mat[t + 1, ] <- sel$probs          # store the whole probability vector; previously stored only pulled arm’s probability.
    y[t + 1] <- ftrue[t + 1, a_t1] + stats::rnorm(1, 0, sig)
    
    # (5) regret
    best <- max(ftrue[t + 1, ])
    regret[t + 1] <- regret[t] + (best - ftrue[t + 1, a_t1])
    avg_regret[t + 1] <- regret[t + 1] / (t + 1)
  }
  
  ## ---------- QV covariance & studentized stats ----------
  if (is.null(infer_times)) infer_times = round(seq(max(150, T0 + 10), T - 1, length.out = 8))  #Inference times start later; ensures CLT approximation has kicked in.
  infer_times <- sort(unique(infer_times[infer_times >= T0 & infer_times <= T]))
  
  V_qv <- vector("list", arms)
  Z_qv <- vector("list", arms)
  ## ---------- Nonparametric CLT: RKHS directional inference ----------
  V_np <- vector("list", arms)
  Z_np <- vector("list", arms)
  CI_np <- vector("list", arms)
  CI_np_AS <- vector("list", arms)   # Arya & Sriperumbudur pointwise CI
  
  ## constants for A&S (can tune)
  eta   <- 0.05          # 1 - confidence level
  #kappa <- 1.0           # kernel bound (often ≤ 1)
  alpha_margin <- 1.0    # margin exponent α
  bar_C <- 1.0           # margin constant
  A1 <- bar_C^(-1 / alpha_margin) *
    integrate(function(x) 1 / (1 + x^alpha_margin),
              lower = 0, upper = 100)$value
  C0 <- sqrt(sig^2 * (arms - 1) * A1)
  C1 <- 1.0              # smoothness term (‖\Sigma^{-gamma} f‖_H)
  C_max <- max(C0, C1)
  exponent_AS <- (gamma_AS * alpha_margin) / (2 * gamma_AS * alpha_margin + alpha_margin + 1)
  
  for (i in 1:arms) {
    V_qv[[i]] <- list(); Z_qv[[i]] <- list();   V_np[[i]] <- list()
    Z_np[[i]] <- list(); CI_np[[i]] <- list()
    for (tt in infer_times) {
      kappa <- max(diag(K))  # tight kernel bound for this arm
      beta_it <- beta_hat_raw_path[[i]][tt, ]
      if (anyNA(beta_it) || !all(is.finite(beta_it))) next
      V <- qv_cov_for_arm(X, y, arm_select, prob_mat, i, tt, beta_hat_it = beta_it,
                          lam_beta_t = lamB(tt), alpha_rate = alpha_rate,
                          prob_floor = prob_floor, ridge_eps = 5e-8, fs_correction = TRUE)
      V <- (V + t(V)) / 2
      V_chol <- tryCatch(chol(V), error = function(e) NULL)
      delta <- tt^alpha_rate * (beta_it - if (!is.null(beta_true)) beta_true[[i]] else rep(0, length(beta_it)))
      z <- if (!is.null(V_chol)) backsolve(V_chol, delta, transpose = TRUE) else MASS::ginv(V) %*% delta
      V_qv[[i]][[as.character(tt)]] <- V
      Z_qv[[i]][[as.character(tt)]] <- as.numeric(z)
      
      # Normalized betahat
      beta_it_norm1 <- beta_hat_path[[i]][tt, ]
      
      # Projected z-coords: historical and evaluation
      z_hist <- as.numeric(X[1:tt, ] %*%  beta_it_norm1)
      z_eval <- as.numeric(X[tt + 1, ] %*%  beta_it_norm1)
      
      
      # Kernel vector for direction g = k(., U_next)
      kx <- if (kernel == "RBF_Gauss") {
        sigma <- if (adap_bandwidth) {
          dists <- dist(z_hist, diag = FALSE, upper = FALSE)
          if (length(dists)) stats::median(as.numeric(dists)) else 1
        } else {
          if (is.null(gam)) stop("Provide 'gam' if adap_bandwidth = FALSE."); gam
        }
        vapply(z_hist, function(z) k1d_rbf(z, z_eval, sigma), numeric(1))
      } else {
        vapply(z_hist, function(z) k1d_matern(z, z_eval, l = l, v = v), numeric(1))
      }
      
      cat("Length of kx:", length(kx), "\n")
      
      # 3. Directional variance: D^2_t(x) = <k_x, V k_x>
      kx_mat <- matrix(kx, ncol = 1)
      # 1. Evaluate RKHS covariance estimator via IPW residuals
      V_k <- np_cov_for_arm(
        X = X, y = y, arm_select = arm_select, prob_mat = prob_mat,
        T0 = T0,
        i = i, t = tt,
        beta_hat_it = beta_it_norm1,
        lambda_t = lamK(tt),
        gamma_rate = gamma_rate,  
        prob_floor = prob_floor,
        fitted_vals = fhat[1:tt, i],
        ridge_eps = 1e-3,
        fs_correction = TRUE,
        kernel = kernel,
        adap_bandwidth = adap_bandwidth,
        l = l, v = v, gam = gam
      )
      
      D_hat_sq <- as.numeric(t(kx_mat) %*% V_k %*% kx_mat)
      D_hat <- pmax(sqrt(pmax(D_hat_sq, 0)),0)
      
      # 4. fhat(x) and true function
      fhat_xt <- fhat[tt + 1, i]
      ftrue_xt <- mu_func(X[tt + 1, ], beta_true[[i]], setting, init_params[[i]], i, data_setting)
      
      # 5. Confidence interval and z-value
      scale <- tt^gamma_rate
      z_alpha <- qnorm(1 - 0.05 / 2)
      ci_lo <- fhat_xt - z_alpha * D_hat / scale
      ci_hi <- fhat_xt + z_alpha * D_hat / scale
      Zval <- scale * (fhat_xt - ftrue_xt) / D_hat
      
      # 6. Store outputs
      V_np[[i]][[as.character(tt)]] <- D_hat_sq
      Z_np[[i]][[as.character(tt)]] <- Zval
      CI_np[[i]][[as.character(tt)]] <- c(ci_lo, ci_hi)
      
      # ==========================================================
      # Arya & Sriperumbudur (2023) pointwise CI (CI_np_AS)
      # ==========================================================
      # empirical r_t ≈ (1/t^2) Σ E[1/p_{s,i}(U_s)]
      r_t_emp <- mean(1 / pmax(prob_mat[1:tt, i], prob_floor)) / tt
      
      # half-width per Theorem (uniform → pointwise)
      hw_AS <- 2 * sqrt(2) * kappa * C_max *
        (2 * r_t_emp / eta)^exponent_AS
      
      ci_lo_AS <- fhat_xt - hw_AS
      ci_hi_AS <- fhat_xt + hw_AS
      
      CI_np_AS[[i]][[as.character(tt)]] <- c(ci_lo_AS, ci_hi_AS)
    }
  }
  
  list(
    regret = regret, avg_regret = avg_regret,
    arm = arm_select, probs = prob_mat,
    fhat = fhat, ftrue = ftrue,
    beta_hat_path = beta_hat_path,
    beta_hat_raw_path = beta_hat_raw_path,
    V_qv = V_qv, Z_qv = Z_qv, 
    V_np = V_np, Z_np = Z_np, CI_np  = CI_np,
    CI_np_AS = CI_np_AS        # Arya & Sriperumbudur CI
  )
}

