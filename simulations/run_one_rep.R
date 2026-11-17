# ============================================================
# One Monte Carlo replication for K-SIEGE
# ============================================================
#
# Runs the bandit algorithm and evaluates index and link inference
# at the specified inference times. In addition to the main
# inferential outputs, the function stores simulation diagnostics
# for the feasible variance decomposition, oracle-index KRR, and
# generated-index linearization.
#
# Oracle quantities use the true index parameters only for
# simulation diagnostics and do not enter the proposed estimator,
# standard error, or confidence interval.
# ============================================================

run_one_rep <- function(
    rep_id,
    T, T0, d, L, sig,
    beta_true,
    mu_func, init_params, data_setting,
    eps_sched, lamK,
    rho,
    score_fun,
    infer_times,
    kernel_name = "RBF_Gauss",
    adaptive_bandwidth = FALSE,
    sigma_kernel = 1,
    l_matern = 1,
    v_matern = 2.5,
    level = 0.95,
    X = NULL,
    deterministic_warm_start = FALSE,
    context_sampler = NULL,
    feature_exponent = 0.1
) {
  
  # ----------------------------------------------------------
  # Replication-specific seed
  # ----------------------------------------------------------
  
  set.seed(1000 + rep_id)
  
  # ----------------------------------------------------------
  # Generate contexts if not supplied
  # ----------------------------------------------------------
  
  # context_sampler(n) returns an n x d matrix of i.i.d. contexts; the
  # revised simulations use the ball design (sample_ball_contexts).
  # Without a sampler, N(0, I_d) contexts are drawn as before.
  if (is.null(X)) {
    X <- if (is.null(context_sampler)) {
      matrix(
        stats::rnorm(T * d),
        nrow = T,
        ncol = d
      )
    } else {
      as.matrix(context_sampler(T))
    }
  }
  
  # ----------------------------------------------------------
  # Run the bandit algorithm
  # ----------------------------------------------------------
  
  out <- kernel_egreedy_single_index(
    X = X,
    T = T,
    arms = L,
    prob = eps_sched,
    lam_krr = lamK,
    sig = sig,
    T0 = T0,
    score_fun = score_fun,
    mu_func = mu_func,
    beta_true = beta_true,
    init_params = init_params,
    data_setting = data_setting,
    setting = 3,
    kernel = kernel_name,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma_kernel = sigma_kernel,
    l = l_matern,
    v = v_matern,
    deterministic_warm_start = deterministic_warm_start,
    verbose = FALSE
  )
  
  # ----------------------------------------------------------
  # Storage
  # ----------------------------------------------------------
  
  n_times <- length(infer_times)
  
  # Index inference
  
  index_cover <- matrix(
    NA_integer_,
    nrow = n_times,
    ncol = L
  )
  
  index_wald <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  beta_error <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  # Link inference
  
  link_cover <- matrix(
    NA_integer_,
    nrow = n_times,
    ncol = L
  )
  
  link_z <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  link_se <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  fhat_next <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  ftrue_next <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  link_ci <- lapply(
    seq_len(L),
    function(i) vector("list", n_times)
  )
  
  # ----------------------------------------------------------
  # Variance-decomposition diagnostics
  # ----------------------------------------------------------
  
  Omega_krr <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  Omega_beta <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  Omega_cross <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  Omega_total <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  cancellation_ratio <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  influence_cor <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  remainder_scale <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  reconstruction_error <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  decomposition_error <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  # ----------------------------------------------------------
  # Oracle generated-index diagnostics
  # ----------------------------------------------------------
  
  oracle_fhat <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  delta_actual <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  delta_linear <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  linearization_error <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  standardized_linearization_error <- matrix(
    NA_real_,
    nrow = n_times,
    ncol = L
  )
  
  oracle_Omega <- matrix(NA_real_, nrow = n_times, ncol = L)
  oracle_se <- matrix(NA_real_, nrow = n_times, ncol = L)
  oracle_z <- matrix(NA_real_, nrow = n_times, ncol = L)
  
  # ----------------------------------------------------------
  # Inference at requested times
  # ----------------------------------------------------------
  
  for (jj in seq_along(infer_times)) {
    
    tt <- infer_times[jj]
    
    for (i in seq_len(L)) {
      
      # ------------------------------------------------------
      # Index inference
      # ------------------------------------------------------
      
      idx_inf <- index_inference_at_t(
        X = X,
        y = out$y,
        arm = out$arm,
        prob_mat = out$probs,
        arm_id = i,
        t = tt,
        rho = rho,
        score_fun = score_fun,
        level = level,
        beta_true = beta_true[[i]]
      )
      
      index_cover[jj, i] <-
        as.integer(
          idx_inf$joint_cover
        )
      
      index_wald[jj, i] <-
        idx_inf$wald_stat
      
      beta_error[jj, i] <-
        sqrt(
          sum(
            (
              idx_inf$beta_hat -
                canonicalize_beta_first(
                  beta_true[[i]]
                )
            )^2
          )
        )
      
      # ------------------------------------------------------
      # True future-context target
      #
      #   f_i(X_{t+1}^T beta_i).
      # ------------------------------------------------------
      
      f0 <- mu_func(
        X[tt + 1L, ],
        beta_true[[i]],
        3,
        init_params[[i]],
        i,
        data_setting
      )
      
      # ------------------------------------------------------
      # Feasible link inference
      # ------------------------------------------------------
      
      link_inf <- link_inference_future_context(
        X = X,
        y = out$y,
        arm = out$arm,
        prob_mat = out$probs,
        arm_id = i,
        t = tt,
        rho = rho,
        lambda_t = lamK(tt),
        score_fun = score_fun,
        level = level,
        kernel = kernel_name,
        adaptive_bandwidth = adaptive_bandwidth,
        sigma = sigma_kernel,
        l = l_matern,
        v = v_matern,
        beta_true = beta_true[[i]],
        f_true_next = f0,
        feature_exponent = feature_exponent
      )
      
      # ------------------------------------------------------
      # Main link-inference outputs
      # ------------------------------------------------------
      
      link_cover[jj, i] <-
        as.integer(
          link_inf$covered
        )
      
      link_z[jj, i] <-
        link_inf$z_value
      
      link_se[jj, i] <-
        link_inf$se_x
      
      fhat_next[jj, i] <-
        link_inf$fhat_x
      
      ftrue_next[jj, i] <-
        f0
      
      link_ci[[i]][[jj]] <-
        link_inf$ci
      
      # ------------------------------------------------------
      # Variance-decomposition diagnostics
      # ------------------------------------------------------
      
      Omega_krr[jj, i] <-
        link_inf$Omega_krr
      
      Omega_beta[jj, i] <-
        link_inf$Omega_beta
      
      Omega_cross[jj, i] <-
        link_inf$Omega_cross
      
      Omega_total[jj, i] <-
        link_inf$Omega_hat_x
      
      cancellation_ratio[jj, i] <-
        link_inf$cancellation_ratio
      
      influence_cor[jj, i] <-
        link_inf$influence_cor
      
      remainder_scale[jj, i] <-
        link_inf$remainder_scale
      
      reconstruction_error[jj, i] <-
        link_inf$reconstruction_error
      
      decomposition_error[jj, i] <-
        link_inf$decomposition_error
      
      # ------------------------------------------------------
      # Oracle generated-index diagnostics
      #
      # These quantities are available because beta_true is
      # supplied to link_inference_future_context().
      # ------------------------------------------------------
      
      oracle_fhat[jj, i] <-
        link_inf$oracle_fhat_x
      
      oracle_Omega[jj, i] <- link_inf$oracle_Omega
      oracle_se[jj, i] <- link_inf$oracle_se
      oracle_z[jj, i] <- link_inf$oracle_z
      
      delta_actual[jj, i] <-
        link_inf$delta_actual
      
      delta_linear[jj, i] <-
        link_inf$delta_linear
      
      linearization_error[jj, i] <-
        link_inf$linearization_error
      
      standardized_linearization_error[jj, i] <-
        link_inf$standardized_linearization_error
    }
  }
  
  # ----------------------------------------------------------
  # Return all outputs
  # ----------------------------------------------------------
  
  list(
    bandit = out,
    infer_times = infer_times,
    
    # Index inference
    index_cover = index_cover,
    index_wald = index_wald,
    beta_error = beta_error,
    
    # Link inference
    link_cover = link_cover,
    link_z = link_z,
    link_se = link_se,
    link_ci = link_ci,
    fhat_next = fhat_next,
    ftrue_next = ftrue_next,
    
    # Variance-decomposition diagnostics
    Omega_krr = Omega_krr,
    Omega_beta = Omega_beta,
    Omega_cross = Omega_cross,
    Omega_total = Omega_total,
    cancellation_ratio = cancellation_ratio,
    influence_cor = influence_cor,
    remainder_scale = remainder_scale,
    reconstruction_error = reconstruction_error,
    decomposition_error = decomposition_error,
    
    # Oracle generated-index diagnostics
    oracle_fhat = oracle_fhat,
    delta_actual = delta_actual,
    delta_linear = delta_linear,
    linearization_error = linearization_error,
    standardized_linearization_error =
      standardized_linearization_error,
    oracle_Omega = oracle_Omega,
    oracle_se = oracle_se,
    oracle_z = oracle_z
  )
}