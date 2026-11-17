# ============================================================
# K-SIEGE Monte Carlo simulation functions
# ============================================================
#
# Provides utilities for:
#   * Monte Carlo summaries and Wilson coverage intervals,
#   * IPW effective sample size,
#   * the simulation design (ball contexts, links in the range of Sigma_i),
#   * collection and summarization of inference results,
#   * collection and summarization of regret,
#   * running a complete Monte Carlo experiment.
#
# Source before use:
#   helper_functions.R
#   ksiege.R
#   inference_functions.R
#   run_one_rep.R
# ============================================================

safe_mean <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  mean(x)
}

safe_sd <- function(x) {
  x <- x[is.finite(x)]
  if (length(x) < 2L) return(NA_real_)
  stats::sd(x)
}

safe_median <- function(x) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  stats::median(x)
}

safe_quantile <- function(x, p) {
  x <- x[is.finite(x)]
  if (!length(x)) return(NA_real_)
  unname(stats::quantile(x, p, names = FALSE))
}

# Wilson score interval for Monte Carlo coverage.#
# x is a vector of 0/1 (or FALSE/TRUE) coverage indicators across
# Monte Carlo replications. The returned estimate is the empirical
# coverage probability, while lower and upper give a Wilson confidence
# interval for the Monte Carlo coverage probability. These intervals
# are used for the error bars in the coverage plots.
wilson_interval <- function(x, level = 0.95) {
  x <- x[!is.na(x)]
  n <- length(x)
  if (!n) return(c(estimate = NA_real_, lower = NA_real_, upper = NA_real_))
  phat <- mean(x)
  z <- stats::qnorm(1 - (1 - level) / 2)
  den <- 1 + z^2 / n
  ctr <- (phat + z^2 / (2 * n)) / den
  half <- z * sqrt(phat * (1 - phat) / n + z^2 / (4 * n^2)) / den
  c(estimate = phat, lower = max(0, ctr - half), upper = min(1, ctr + half))
}

ipw_effective_n <- function(arm, prob_mat, arm_id, t) {
  I_i <- as.numeric(arm[1:t] == arm_id)
  p_i <- prob_mat[1:t, arm_id]
  keep <- I_i == 1
  if (!any(keep)) return(0)
  w <- 1 / p_i[keep]
  denom <- sum(w^2)
  if (!is.finite(denom) || denom <= 0) return(NA_real_)
  sum(w)^2 / denom
}

make_default_beta <- function(L = 2, d = 2, seed = 14, min_first = 0.5) {
  set.seed(seed)
  rand_unit_first_positive <- function(d) {
    repeat {
      b <- canonicalize_beta_first(stats::rnorm(d))
      if (b[1] >= min_first) return(b)
    }
  }
  lapply(seq_len(L), function(i) rand_unit_first_positive(d))
}

make_default_reward_model <- function(L = 2) {
  if (L != 2L) stop("The current default reward model is defined for L = 2 only.")
  g1 <- function(z, mu1 = 0.6, a = 0.4, k = 1.0) mu1 + a * tanh(k * z)
  g2 <- function(z, mu2 = 0.4, a = 0.4, k = 1.0) mu2 - a * tanh(k * z)
  data_setting <- list()
  data_setting[[3]] <- function(beta, x, a) {
    z <- sum(beta * x)
    if (a == 1) g1(z) else g2(z)
  }
  mu_func <- function(x, beta, setting, init_params, a, data_setting) {
    stopifnot(setting == 3)
    data_setting[[3]](beta, x, a)
  }
  list(mu_func = mu_func, data_setting = data_setting,
       init_params = replicate(L, list(), simplify = FALSE))
}

# ------------------------------------------------------------
# Reward model of the revised simulations: links in the range of Sigma_i
# ------------------------------------------------------------
#
# The earlier links 0.6 +/- 0.4 tanh(u) are not in the Gaussian RKHS, so
# (M4) and (D1) fail for them.  Here the links satisfy (D1) with tau = 1:
#
#   f_i = Sigma_i f~_i,   f~_i = sum_j c_{ij} K(., z_j),
#
# that is, f_i(u) = E{ K(u, U_i) f~_i(U_i) } with U_i = X^T beta_i, where K
# is the Gaussian kernel used by the estimator.  Under the ball design,
# U_i = s_i r W with s_i = (beta_i^T Sigma_X beta_i)^{1/2} and W having
# density proportional to (1 - w^2)^{phi + (d - 1)/2} on [-1, 1], so the
# expectation is a one-dimensional integral; it is computed by
# Gauss--Legendre quadrature.  The default coefficients were obtained once
# by fitting f_i to the earlier tanh links over the index distribution of
# the isotropic design and rounding, so the new links stay close to the
# old ones on the bulk of the index distribution (|u| <= 1.5).

gauss_legendre <- function(n) {
  k <- seq_len(n - 1L)
  b <- k / sqrt(4 * k^2 - 1)
  J <- matrix(0, n, n)
  J[cbind(k, k + 1L)] <- b
  J[cbind(k + 1L, k)] <- b
  e <- eigen(J, symmetric = TRUE)
  list(x = e$values, w = 2 * e$vectors[1, ]^2)
}

make_source_link_reward_model <- function(
    beta_true, d, phi, Sigma_X = diag(d),
    centers = c(-2, 0, 2),
    coefs = list(c(1.7, -1.0, 5.6), c(4.4, -0.6, 0.5)),
    sigma_kernel = 1, n_quad = 400L) {

  L <- length(beta_true)
  if (length(coefs) != L) stop("Provide one coefficient vector per arm.")
  r <- ball_radius(d, phi)
  kap <- phi + (d - 1) / 2
  gl <- gauss_legendre(n_quad)

  links <- vector("list", L)
  link_derivs <- vector("list", L)
  index_scale <- numeric(L)

  for (i in seq_len(L)) {
    b <- canonicalize_beta_first(beta_true[[i]])
    index_scale[i] <- sqrt(as.numeric(t(b) %*% Sigma_X %*% b))
    half <- index_scale[i] * r
    nodes <- half * gl$x
    wq <- gl$w * (1 - gl$x^2)^kap
    wq <- wq / sum(wq)
    ftilde_nodes <- as.numeric(
      rbf_kernel_matrix(nodes, centers, sigma_kernel) %*% coefs[[i]]
    )
    bvec <- wq * ftilde_nodes
    links[[i]] <- local({
      nodes <- nodes; bvec <- bvec
      function(u) as.numeric(rbf_kernel_matrix(u, nodes, sigma_kernel) %*% bvec)
    })
    link_derivs[[i]] <- local({
      nodes <- nodes; bvec <- bvec
      function(u) as.numeric(rbf_kernel_d1_matrix(u, nodes, sigma_kernel) %*% bvec)
    })
  }

  data_setting <- list()
  data_setting[[3]] <- function(beta, x, a) links[[a]](sum(beta * x))
  mu_func <- function(x, beta, setting, init_params, a, data_setting) {
    stopifnot(setting == 3)
    data_setting[[3]](beta, x, a)
  }

  list(
    mu_func = mu_func,
    data_setting = data_setting,
    init_params = replicate(L, list(), simplify = FALSE),
    links = links,
    link_derivs = link_derivs,
    info = list(
      type = "source_condition_tau1",
      centers = centers, coefs = coefs, sigma_kernel = sigma_kernel,
      phi = phi, radius = r, index_scale = index_scale,
      index_half_width = index_scale * r
    )
  )
}

collect_inference_long <- function(results, infer_times, beta_true, L) {
  out <- list(); kk <- 0L
  for (b in seq_along(results)) {
    rr <- results[[b]]
    if (is.null(rr) || !is.null(rr$error)) next
    for (jj in seq_along(infer_times)) {
      tt <- infer_times[jj]
      for (i in seq_len(L)) {
        kk <- kk + 1L
        link_error <- rr$fhat_next[jj, i] - rr$ftrue_next[jj, i]
        oracle_error <- rr$oracle_fhat[jj, i] - rr$ftrue_next[jj, i]
        bhat <- rr$bandit$beta_hat_path[[i]][tt, ]
        btrue <- canonicalize_beta_first(beta_true[[i]])
        inner <- sum(bhat * btrue)
        inner <- max(-1, min(1, inner))
        angle_error <- acos(inner) * 180 / pi
        ci_now <- rr$link_ci[[i]][[jj]]
        ci_length <- if (length(ci_now) >= 2L && all(is.finite(ci_now[1:2]))) diff(range(ci_now[1:2])) else NA_real_
        out[[kk]] <- data.frame(
          rep = b, time = tt, arm = i,
          index_cover = rr$index_cover[jj, i],
          index_wald = rr$index_wald[jj, i],
          beta_error = rr$beta_error[jj, i],
          angle_error = angle_error,
          link_cover = rr$link_cover[jj, i],
          link_z = rr$link_z[jj, i], link_se = rr$link_se[jj, i],
          ci_length = ci_length,
          fhat = rr$fhat_next[jj, i], ftrue = rr$ftrue_next[jj, i],
          arm_optimal = as.integer(rr$ftrue_next[jj, i] >= max(rr$ftrue_next[jj, ])),
          link_error = link_error, link_sq_error = link_error^2,
          oracle_fhat = rr$oracle_fhat[jj, i], oracle_error = oracle_error,
          oracle_Omega = rr$oracle_Omega[jj, i], oracle_se = rr$oracle_se[jj, i],
          oracle_z = rr$oracle_z[jj, i],
          delta_actual = rr$delta_actual[jj, i], delta_linear = rr$delta_linear[jj, i],
          linearization_error = rr$linearization_error[jj, i],
          standardized_linearization_error = rr$standardized_linearization_error[jj, i],
          Omega_krr = rr$Omega_krr[jj, i], Omega_beta = rr$Omega_beta[jj, i],
          Omega_cross = rr$Omega_cross[jj, i], Omega_total = rr$Omega_total[jj, i],
          cancellation_ratio = rr$cancellation_ratio[jj, i],
          influence_cor = rr$influence_cor[jj, i], remainder_scale = rr$remainder_scale[jj, i],
          reconstruction_error = rr$reconstruction_error[jj, i],
          decomposition_error = rr$decomposition_error[jj, i],
          n_arm = rr$n_arm[jj, i], effective_n = rr$effective_n[jj, i]
        )
      }
    }
  }
  if (!length(out)) stop("No successful Monte Carlo replications were available to summarize.")
  do.call(rbind, out)
}

summarize_inference <- function(mc_long, level = 0.95) {
  spl <- split(mc_long, list(mc_long$time, mc_long$arm), drop = TRUE)
  ans <- lapply(spl, function(dd) {
    iw <- wilson_interval(dd$index_cover, level)
    lw <- wilson_interval(dd$link_cover, level)
    data.frame(
      time = dd$time[1], arm = dd$arm[1], n_rep = nrow(dd),
      index_coverage = iw["estimate"], index_cover_lo = iw["lower"], index_cover_hi = iw["upper"],
      mean_index_wald = safe_mean(dd$index_wald), median_beta_error = safe_median(dd$beta_error),
      rmse_beta = sqrt(safe_mean(dd$beta_error^2)), median_angle_error = safe_median(dd$angle_error),
      link_coverage = lw["estimate"], link_cover_lo = lw["lower"], link_cover_hi = lw["upper"],
      mean_link_z = safe_mean(dd$link_z), sd_link_z = safe_sd(dd$link_z),
      link_rmse = sqrt(safe_mean(dd$link_sq_error)), mean_link_se = safe_mean(dd$link_se),
      mean_ci_length = safe_mean(dd$ci_length), mean_link_error = safe_mean(dd$link_error),
      mean_n_arm = safe_mean(dd$n_arm), mean_effective_n = safe_mean(dd$effective_n)
    )
  })
  z <- do.call(rbind, ans)
  z <- z[order(z$time, z$arm), ]; row.names(z) <- NULL
  z
}

collect_regret <- function(results, T) {
  out <- lapply(seq_along(results), function(b) {
    rr <- results[[b]]
    if (is.null(rr) || !is.null(rr$error)) return(NULL)
    data.frame(rep = b, time = seq_len(T), regret = rr$bandit$regret,
               avg_regret = rr$bandit$avg_regret)
  })
  do.call(rbind, out)
}

summarize_regret <- function(regret_long) {
  spl <- split(regret_long, regret_long$time)
  out <- lapply(spl, function(dd) data.frame(
    time = dd$time[1],
    median_avg_regret = safe_median(dd$avg_regret),
    q25_avg_regret = safe_quantile(dd$avg_regret, .25),
    q75_avg_regret = safe_quantile(dd$avg_regret, .75),
    mean_avg_regret = safe_mean(dd$avg_regret),
    median_regret = safe_median(dd$regret)
  ))
  z <- do.call(rbind, out); row.names(z) <- NULL; z
}

run_mc_experiment <- function(
    B = 50, T = 1000, T0 = 50, d = 2, L = 2, sig = 0.1, level = 0.95,
    infer_times = round(seq(200, T - 1, length.out = 8)),
    rho = 0.30, eps_const = 0.40, c_lambda = 0.10, gamma = 0.70,
    phi = 4, Sigma_X = diag(d),
    beta_true = NULL, beta_seed = 14, beta_min_first = 0.5,
    kernel_name = "RBF_Gauss", adaptive_bandwidth = FALSE,
    sigma_kernel = 1, l_matern = 1, v_matern = 2.5,
    deterministic_warm_start = FALSE,
    checkpoint_every = 10, experiment_name = "diagnostic",
    output_dir = "results", save_results = TRUE, verbose = TRUE) {
  
  if (!exists("run_one_rep")) stop("Source run_one_rep.R before calling run_mc_experiment().")
  if (!exists("make_ball_score")) stop("Source helper_functions.R before calling run_mc_experiment().")
  
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  if (is.null(beta_true)) beta_true <- make_default_beta(L, d, beta_seed, beta_min_first)
  reward <- make_source_link_reward_model(beta_true, d, phi, Sigma_X,
                                          sigma_kernel = sigma_kernel)
  score_fun <- make_ball_score(d, phi, Sigma_X)
  context_sampler <- function(n) sample_ball_contexts(n, d, phi, Sigma_X)
  # Ridge schedule of Proposition 5: lambda_t = c_lambda t^{-gamma(1-rho)}.
  nu <- gamma * (1 - rho)
  eps_sched <- function(t) eps_const * t^(-rho)
  lamK <- function(t) c_lambda * t^(-nu)
  
  tag <- sprintf("%s_T%d_B%d_rho%03d_gam%03d", experiment_name, T, B,
                 round(100 * rho), round(100 * gamma))
  checkpoint_file <- file.path(output_dir, paste0(tag, "_checkpoint.rds"))
  final_file <- file.path(output_dir, paste0(tag, ".rds"))
  summary_file <- file.path(output_dir, paste0(tag, "_summary.csv"))
  
  settings <- list(experiment_name = experiment_name, B = B, T = T, T0 = T0,
                   d = d, L = L, sig = sig, level = level, infer_times = infer_times,
                   rho = rho, eps_const = eps_const, c_lambda = c_lambda,
                   gamma = gamma, nu = nu, phi = phi, Sigma_X = Sigma_X,
                   reward_info = reward$info,
                   beta_true = beta_true, beta_seed = beta_seed, beta_min_first = beta_min_first,
                   kernel_name = kernel_name, adaptive_bandwidth = adaptive_bandwidth,
                   sigma_kernel = sigma_kernel, l_matern = l_matern, v_matern = v_matern,
                   deterministic_warm_start = deterministic_warm_start)
  
  results <- vector("list", B); start_time <- Sys.time()
  for (b in seq_len(B)) {
    if (verbose) { cat(sprintf("[%s] replication %d of %d ... ", experiment_name, b, B)); flush.console() }
    rep_start <- Sys.time()
    ans <- tryCatch(run_one_rep(
      rep_id = b, T = T, T0 = T0, d = d, L = L, sig = sig,
      beta_true = beta_true, mu_func = reward$mu_func,
      init_params = reward$init_params, data_setting = reward$data_setting,
      eps_sched = eps_sched, lamK = lamK, rho = rho, score_fun = score_fun,
      infer_times = infer_times, kernel_name = kernel_name,
      adaptive_bandwidth = adaptive_bandwidth, sigma_kernel = sigma_kernel,
      l_matern = l_matern, v_matern = v_matern, level = level,
      deterministic_warm_start = deterministic_warm_start,
      context_sampler = context_sampler), error = function(e) e)
    
    if (inherits(ans, "error")) {
      if (verbose) cat("FAILED\n")
      results[[b]] <- list(error = conditionMessage(ans))
    } else {
      ess <- matrix(NA_real_, length(infer_times), L)
      n_arm <- matrix(NA_integer_, length(infer_times), L)
      for (jj in seq_along(infer_times)) for (i in seq_len(L)) {
        tt <- infer_times[jj]
        n_arm[jj, i] <- sum(ans$bandit$arm[1:tt] == i)
        ess[jj, i] <- ipw_effective_n(ans$bandit$arm, ans$bandit$probs, i, tt)
      }
      ans$effective_n <- ess; ans$n_arm <- n_arm; results[[b]] <- ans
      if (verbose) cat(sprintf("done (%.1f sec)\n", as.numeric(difftime(Sys.time(), rep_start, units = "secs"))))
    }
    if (save_results && (b %% checkpoint_every == 0L || b == B))
      saveRDS(list(completed = b, results = results, settings = settings), checkpoint_file)
  }
  
  mc_long <- collect_inference_long(results, infer_times, beta_true, L)
  mc_summary <- summarize_inference(mc_long, level)
  regret_long <- collect_regret(results, T)
  regret_summary <- summarize_regret(regret_long)
  obj <- list(settings = settings, results = results, long = mc_long, summary = mc_summary,
              regret_long = regret_long, regret_summary = regret_summary,
              elapsed_minutes = as.numeric(difftime(Sys.time(), start_time, units = "mins")))
  if (save_results) {
    saveRDS(obj, final_file)
    utils::write.csv(mc_summary, summary_file, row.names = FALSE)
    if (file.exists(checkpoint_file)) file.remove(checkpoint_file)
  }
  if (verbose) {
    cat("\nSaved:", final_file, "\n")
    print(mc_summary, row.names = FALSE)
  }
  obj
}
