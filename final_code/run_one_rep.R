one_rep <- function(rep, X = NULL) {
  set.seed(123 + rep)
  if (is.null(X)) {
    X <- matrix(rnorm(T * d), nrow = T, ncol = d)
  }
  
  out <- kernel_egreedy_single_index_qv(
    X = X, T = T, arms = L,
    prob = eps_sched, lam_krr = lamK, lam_beta = lamB,
    sig = sig, T0 = T0,
    mu_func = mu_func, beta_true = beta_true, init_params = init_params,
    data_setting = data_setting, setting = 3,
    kernel = kernel_name, adap_bandwidth = adap_bw,
    l = l_matern, v = v_matern, gam = gam_fixed,
    alpha_rate = alpha_rate, infer_times = infer_ts,
    prob_floor = 0.15, gamma_rate = 0.5, zeta = zeta, rho = 1,
    gamma_AS = 0.25
  )
  
  # Storage per arm
  init_mat <- function() matrix(NA_real_, nrow = length(infer_ts), ncol = L)
  init_list <- function() vector("list", L)
  
  coverage_qv  <- init_mat()
  coverage_np  <- init_mat()
  coverage_as  <- init_mat()
  Z_vals_np    <- init_mat()
  D_sq_vals    <- init_mat()
  ftrue_mat <- matrix(NA_real_, nrow = length(infer_ts), ncol = L)
  fhat_mat     <- matrix(NA_real_, nrow = length(infer_ts), ncol = L)
  CI_np_list   <- init_list()
  CI_as_list   <- init_list()
  
  for (i in seq_len(L)) {
    CI_np_list[[i]] <- vector("list", length(infer_ts))
    CI_as_list[[i]] <- vector("list", length(infer_ts))
  }
  
  for (j in seq_along(infer_ts)) {
    t_inf <- infer_ts[j]
    t_str <- as.character(t_inf)
    
    for (i in seq_len(L)) {
      # Store fitted and true values
      ftrue_mat[j, i] <- out$ftrue[t_inf + 1, i]
      fhat_mat[j, i]  <- out$fhat[t_inf + 1, i]
      
      # (1) Directional CLT: Parametric
      result_qv <- coverage_direction_qv(
        out, arm = i, t = t_inf,
        beta_true = beta_true,
        alpha_rate = alpha_rate,
        level = 0.95
      )
      coverage_qv[j, i] <- as.integer(result_qv$joint_cover)
      
      # (2) Directional CLT: Nonparametric RKHS
      Z_val <- out$Z_np[[i]][[t_str]]
      Z_vals_np[j, i] <- if (!is.null(Z_val)) Z_val else NA_real_
      
      D_val <- out$V_np[[i]][[t_str]]
      D_sq_vals[j, i] <- if (!is.null(D_val)) max(D_val, 1e-3) else NA_real_
      
      ci_np <- out$CI_np[[i]][[t_str]]
      if (!is.null(ci_np)) {
        CI_np_list[[i]][[j]] <- ci_np
        coverage_np[j, i] <- as.integer(
          ftrue_mat[j, i] >= ci_np[1] && ftrue_mat[j, i] <= ci_np[2]
        )
      }
      
      # (3) Pointwise CI: Arya & Sriperumbudur (2023)
      ci_as <- out$CI_np_AS[[i]][[t_str]]
      if (!is.null(ci_as)) {
        CI_as_list[[i]][[j]] <- ci_as
        coverage_as[j, i] <- as.integer(
          ftrue_mat[j, i] >= ci_as[1] && ftrue_mat[j, i] <= ci_as[2]
        )
      }
    }
  }
  
  list(
    regret        = out$regret,
    coverage_qv   = coverage_qv,
    coverage_np   = coverage_np,
    coverage_as   = coverage_as,
    Z_vals_np     = Z_vals_np,
    D_sq_vals     = D_sq_vals,
    CI_np_list    = CI_np_list,
    CI_as_list    = CI_as_list,
    ftrue_mat     = ftrue_mat,
    fhat_mat      = fhat_mat
  )
}




 