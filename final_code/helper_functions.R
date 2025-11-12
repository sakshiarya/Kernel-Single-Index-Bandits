suppressPackageStartupMessages({ library(MASS) })

## ---------- kernels ----------
k1d_rbf <- function(a, b, sigma) exp( - ((a - b)^2) / (2 * sigma^2) )

rbf_kernel_matrix <- function(x, y = x, sigma) {
  D2 <- outer(x, y, "-")^2
  exp(-D2 / (2 * sigma^2))
}

rbf_kernel_vector <- function(x, x_new, sigma) {
  exp(-(x - x_new)^2 / (2 * sigma^2))
}

k1d_matern <- function(a, b, l = 1, v = 2.5) {
  r <- abs(a - b); if (r == 0) return(1)
  c <- sqrt(2 * v) * (r / l)
  (2^(1 - v) / gamma(v)) * (c^v) * besselK(c, v)
}


## Faster matern kernel implementation
matern_kernel_1d <- function(x, y = x, l = 1, v = 2.5) {
  r <- abs(outer(x, y, "-"))
  
  if (v == 1.5) {
    sqrt3 <- sqrt(3)
    k <- (1 + sqrt3 * r / l) * exp(-sqrt3 * r / l)
  } else if (v == 2.5) {
    sqrt5 <- sqrt(5)
    k <- (1 + sqrt5 * r / l + 5 * r^2 / (3 * l^2)) * exp(-sqrt5 * r / l)
  } else {
    # General nu fallback (slow!)
    c <- sqrt(2 * v) * r / l
    k <- (2^(1 - v) / gamma(v)) * (c^v) * besselK(c, v)
    k[c == 0] <- 1  # handle 0-distance case
  }
  
  return(k)
}
## ---------- Gaussian score: S(x) = Sigma^{-1}(x - μ) ----------
score_normal <- function(X, ridge = 1e-6) {
  t <- nrow(X)
  d <- ncol(X)
  
  # Mean and centered design matrix
  mu_hat <- colMeans(X)
  X_centered <- sweep(X, 2, mu_hat)
  
  # Regularized covariance
  Sigma_hat <- crossprod(X_centered) / (t-1) + ridge * diag(d)
  
  # Cholesky decomposition
  L <- tryCatch(chol(Sigma_hat), error = function(e) NULL)
  
  if (is.null(L)) {
    # Fallback to pseudo-inverse if Cholesky fails
    Sigma_inv <- MASS::ginv(Sigma_hat)
    U <- X_centered %*% Sigma_inv
  } else {
    # Solve Sigma^{-1} X_centeredᵗ using L
    # U = X_centered %*% Sigma_hat^{-1} = (L^{-1} X_centeredᵗ)ᵗ
    tmp <- forwardsolve(t(L), t(X_centered))  # Lᵗ z = X_centeredᵗ
    U <- t(backsolve(L, tmp))                # L y = z
  }
  
  return(list(
    U = U,
    mu = mu_hat,
    Sigma = Sigma_hat
  ))
}

## ---------- epsilon-greedy with proper tie-breaking ----------
pick_arm_eps <- function(vals, eps) {
  L <- length(vals)
  ties <- which(vals == max(vals))
  greedy <- if (length(ties) > 1) sample(ties, 1) else ties
  probs <- rep(eps/(L-1), L); probs[greedy] <- 1 - eps
  a <- sample.int(L, 1, prob = probs)
  list(arm = a, p_arm = probs[a], greedy = greedy, probs = probs)
}

## ---------- Quadratic-variation covariance at time t for arm i ----------
## Returns V_t that estimates Var( t^{alpha} (beta_hat_raw - beta) ).
qv_cov_for_arm <- function(
    X, y, arm_select, prob_mat, i, t, beta_hat_it,
    lam_beta_t, alpha_rate, prob_floor = 0.1,             # prevents extreme weights. more conservative
    ridge_eps = 5e-2, fs_correction = TRUE                 # slightly larger ridge stabilizers
) {
  d <- ncol(X)
  
  # Score (feature) matrix W_s up to time t
  U <- score_normal(X[1:t, , drop = FALSE])$U
  
  # IPS weights for arm i (clip propensities)
  w <- ifelse(arm_select[1:t] == i,
              1 / pmax(prob_mat[1:t, i], prob_floor),
              0)
  
  # Weighted Gram estimate and its (regularized) inverse
  Gamma_hat <- (t(U) %*% (U * w)) / t + lam_beta_t * diag(d)
  if (ridge_eps > 0) Gamma_hat <- Gamma_hat + ridge_eps * diag(d)
  Ginv <- tryCatch(solve(Gamma_hat), error = function(e) MASS::ginv(Gamma_hat))
  
  # Residuals with the raw β̂_t
  res <- as.numeric(y[1:t] - U %*% beta_hat_it)
  
  # Influence accumulator (QV)
  scale <- t^(alpha_rate - 1)       # correct CLT scaling for t^alpha
  V <- matrix(0, d, d)
  for (s in 1:t) {
    if (w[s] == 0) next
    v   <- w[s] * U[s, ] * res[s]                # ξ_s = w U ε
    psi <- scale * drop(Ginv %*% v)              # ψ_s for QV
    V   <- V + tcrossprod(psi)
  }
  
  # Symmetrize + small ridge
  V <- (V + t(V)) / 2
  if (fs_correction && t > d) {
    V <- (t / (t - d)) * V                       # Finite-sample correction in Quad variation
  }
  V + 1e-10 * diag(d)                            # Guard against degenerate covariance
}

### ---------- Coverage for the raw beta (optional) ----------
coverage_raw_qv <- function(out, arm, t, beta_true,
                            alpha_rate = 0.5, level = 0.95,
                            ridge = 1e-8) {
  b_raw <- out$beta_hat_raw_path[[arm]][t, ]
  if (anyNA(b_raw) || !all(is.finite(b_raw))) stop("NA/Inf in beta_hat_raw.")
  b0 <- beta_true[[arm]]
  if (length(b0) != length(b_raw)) stop("Mismatch in dimensions.")
  
  Vqv <- out$V_qv[[arm]][[as.character(t)]]
  if (is.null(Vqv)) stop("QV covariance not found at time t.")
  Vqv <- (Vqv + t(Vqv)) / 2 + ridge * diag(nrow(Vqv))  # stabilize
  
  ## IMPORTANT: Vqv already targets Var(t^alpha (β̂ - β)),
  ## so Var(β̂) ≈ Vqv / t^(2 α). Keep as-is:
  V_beta <- Vqv / (t^(2 * alpha_rate))
  
  delta <- b_raw - b0
  stat <- as.numeric(t(delta) %*% MASS::ginv(V_beta) %*% delta)
  df <- length(b0)
  crit <- qchisq(level, df = df)
  pval <- 1 - pchisq(stat, df = df)
  joint_cover <- is.finite(stat) && (stat <= crit)
  
  zcrit <- qnorm(1 - (1 - level)/2)
  se <- sqrt(pmax(diag(V_beta), 0))
  ci_lo <- b_raw - zcrit * se
  ci_hi <- b_raw + zcrit * se
  coord_cover <- (b0 >= ci_lo) & (b0 <= ci_hi)
  
  list(
    level = level,
    joint_cover = joint_cover,
    joint_stat = stat,
    joint_df = df,
    joint_crit = crit,
    joint_pval = pval,
    coord_cover = coord_cover,
    mean_ci_length = mean(2 * zcrit * se),
    se = se,
    V_beta = V_beta,
    b_hat = b_raw,
    b_true = b0
  )
}

## ---------- Coverage for the direction (unit vector on S^{d-1}) ----------
coverage_direction_qv <- function(out, arm, t, beta_true,
                                  alpha_rate = 0.5, level = 0.95) {
  d <- ncol(out$beta_hat_raw_path[[arm]])
  
  # raw and normalized estimate
  b_raw <- out$beta_hat_raw_path[[arm]][t, ]
  if (anyNA(b_raw) || !all(is.finite(b_raw))) {
    stop("RAW beta at time t is NA/Inf.")
  }
  nb <- sqrt(sum(b_raw^2));  if (nb == 0) stop("||beta_raw|| = 0 at time t.")
  b_dir <- b_raw / nb
  
  # truth (sign-aligned)
  b0_dir <- beta_true[[arm]] / sqrt(sum(beta_true[[arm]]^2))
  if (sum(b0_dir * b_dir) < 0) b0_dir <- -b0_dir
  
  # QV covariance for RAW beta, then delta to direction
  Vqv <- out$V_qv[[arm]][[as.character(t)]]
  if (is.null(Vqv)) stop("QV covariance not found at time t.")
  Vqv <- (Vqv + t(Vqv)) / 2
  
  # Var(β̂_raw) ≈ Vqv / t^(2 α)
  Vbeta <- Vqv / (t^(2 * alpha_rate))
  
  # J = (I - b_dir b_dir^T) / ||β̂_raw||
  J    <- (diag(d) - tcrossprod(b_dir)) / nb
  Vdir <- J %*% Vbeta %*% t(J); Vdir <- (Vdir + t(Vdir)) / 2
  
  # Joint χ^2 test in tangent space (d - 1 dof)
  b0_raw <- nb * b0_dir
  u      <- J %*% (b_raw - b0_raw)
  Vinv   <- tryCatch(solve(Vdir), error = function(e) MASS::ginv(Vdir))
  stat   <- drop(t(u) %*% Vinv %*% u)
  df     <- d - 1
  crit   <- qchisq(level, df = df)
  joint_cover <- is.finite(stat) && (stat <= crit)
  pval        <- 1 - pchisq(stat, df = df)
  
  # Coordinate-wise Wald CIs for the direction
  zcrit <- qnorm(1 - (1 - level)/2)
  se    <- sqrt(pmax(diag(Vdir), 0))
  ci_lo <- b_dir - zcrit * se
  ci_hi <- b_dir + zcrit * se
  coord_cover <- (b0_dir >= ci_lo) & (b0_dir <= ci_hi)
  
  ang <- acos(pmin(1, abs(sum(b0_dir * b_dir))))
  
  list(
    level = level,
    joint_cover = joint_cover,
    joint_stat = stat,
    joint_df = df,
    joint_crit = crit,
    joint_pval = pval,
    coord_cover = coord_cover,
    mean_ci_length = mean(2 * zcrit * se),
    se = se,
    angle_error = ang,
    Vdir = Vdir,
    b_hat_dir = b_dir,
    b_true_dir = b0_dir
  )
}





#### Nonparametric covariance matric V_t:
invert_matrix_stable <- function(A, eps = 1e-4, rank_k = NULL, verbose = TRUE) {
  t <- nrow(A)
  
  # (1) Try Cholesky-based inverse
  invA <- tryCatch({
    L <- chol(A)
    z <- forwardsolve(t(L), diag(t))
    invA_chol <- backsolve(L, z)
    
    if (verbose) message("[INFO] Used Cholesky-based inverse.")
    return(invA_chol)
  }, error = function(e) {
    if (verbose) message("[WARN] A is not PD; using eigendecomposition fallback.")
    
    # (2) Eigendecomposition
    A_reg <- A + eps * diag(t)
    eig <- eigen(A_reg, symmetric = TRUE)
    
    # Diagnostics
    evalues <- eig$values
    effective_rank <- sum(evalues > 1e-5)
    if (verbose) {
      message("[INFO] Trace(A): ", sum(evalues))
      message("[INFO] Min eig: ", min(evalues), ", Max eig: ", max(evalues))
      message("[INFO] Condition number: ", max(evalues) / max(min(evalues), 1e-12))
      message("[INFO] Effective rank (>1e-5): ", effective_rank)
    }
    
    # (3) Optionally truncate to top-k components
    if (!is.null(rank_k)) {
      idx <- order(evalues, decreasing = TRUE)[1:rank_k]
      if (verbose) message("[INFO] Truncating to top ", rank_k, " eigenvalues.")
      
      Dinv_trunc <- diag(1 / evalues[idx])
      V_trunc <- eig$vectors[, idx, drop = FALSE]
      return(V_trunc %*% Dinv_trunc %*% t(V_trunc))
    }
    
    # (4) Full regularized inverse
    Dinv <- diag(1 / evalues)
    return(eig$vectors %*% Dinv %*% t(eig$vectors))
  })
  
  return(invA)
}


# Computing covariance for the nonparametric directional CLT:
np_cov_for_arm <- function(
    X, y, arm_select, prob_mat, i, t,
    beta_hat_it,
    lambda_t,
    T0 = T0,
    gamma_rate = 0.25,
    prob_floor = 0.05,
    fitted_vals = NULL,         # <- reuse precomputed fhat if available
    ridge_eps = 5e-2,
    fs_correction = TRUE,
    kernel = c("RBF_Gauss", "matern"),
    adap_bandwidth = TRUE,
    l = 1, v = 2.5, gam = NULL,
    truncate = FALSE,
    truncate_mode = c("rank", "energy"),
    top_k = 20,
    energy_threshold = 0.95,
    trace_match = TRUE
) {
  kernel <- match.arg(kernel)
  stopifnot(nrow(X) >= t, length(y) >= t)
  
  # --- (A) Index variable: z_hist = X_t * beta_hat_it
  z_hist <- as.numeric(X[1:t, , drop = FALSE] %*% beta_hat_it)
  z_hist <- scale(z_hist, center = TRUE, scale = TRUE)
  z_hist <- as.numeric(z_hist)
  
  # --- (B) Kernel Gram matrix
  if (kernel == "RBF_Gauss") {
    sigma <- if (adap_bandwidth) {
      pw <- as.numeric(stats::dist(z_hist, diag = FALSE, upper = FALSE))
      if (length(pw) > 0) stats::median(pw) else 1
    } else {
      if (is.null(gam)) stop("Provide 'gam' when adap_bandwidth=FALSE.")
      gam
    }
    K <- outer(z_hist, z_hist, function(a, b) k1d_rbf(a, b, sigma))
  } else {
    K <- outer(z_hist, z_hist, function(a, b) k1d_matern(a, b, l = l, v = v))
  }
  stopifnot(is.matrix(K), nrow(K) == length(z_hist))
  
  # --- (C) IPW weights
  w <- ifelse(arm_select[1:t] == i, 1 / pmax(prob_mat[1:t, i], prob_floor), 0)
  if (all(w == 0)) {
    warning("No samples for arm ", i, " up to t = ", t)
    return(matrix(NA_real_, t, t))
  }
  w <- w / max(w, na.rm = TRUE)
  
  # --- (D) Use fitted values if provided; else compute internally
  if (!is.null(fitted_vals)) {
    fhat_vec <- fitted_vals
  } else {
    Lambda_K <- K * matrix(rep(w, each = t), nrow = t, byrow = TRUE)
    A_imp <- Lambda_K + (t * lambda_t) * diag(t)
    rhs_imp <- w * y[1:t]
    alpha_imp <- tryCatch({
      L <- chol(A_imp)
      z <- forwardsolve(t(L), rhs_imp)
      backsolve(L, z)
    }, error = function(e) qr.solve(A_imp + 1e-6 * diag(t), rhs_imp))
    fhat_vec <- as.numeric(K %*% alpha_imp)
  }
  
  # --- (E) Residuals and adjusted sample size
  idx <- (T0 + 1):t
  n_t <- length(idx)
  resid <- y[idx] - fhat_vec[idx]
  print(summary(resid))
  if (anyNA(resid)) stop("NA in residuals at t = ", t)
  
  # --- (F) Build covariance term (only using post-warm-start residuals)
  v_diag <- rep(0, t)
  v_diag[idx] <- w[idx] * (resid^2)
  print(dim(K)); print(length(v_diag))
  temp <- matrix(rep(v_diag, each = t), nrow = t, byrow = TRUE)
  V_inner <- K * temp
  V_hat <- (1 / n_t) * (K %*% V_inner)
  
  # --- (G) Covariance operator A_hat = Sigma_hat + lambda I
  W_mat <- matrix(rep(w, each = t), nrow = t, byrow = TRUE)
  Sigma_hat <- (1 / n_t) * (K %*% (K * W_mat))
  A_hat <- (Sigma_hat + lambda_t * diag(t))
  A_hat <- (A_hat + t(A_hat)) / 2
  
  # --- (H) Invert A_hat
  Ainv <- invert_matrix_stable(A_hat, eps = 1e-3)
  check_identity <- A_hat %*% Ainv
  cat("max(abs(I - A*Ainv)) =", max(abs(diag(nrow(A_hat)) - check_identity)), "\n")
  print(paste0("summary=",summary(diag(Ainv %*% V_hat))))
  
  V_final <- (n_t)^(2 * gamma_rate - 2) * (Ainv %*% V_hat %*% Ainv)
  V_final <- (V_final + t(V_final)) / 2
  
  # --- (I) Project to PSD cone and optionally truncate
  eig <- eigen(V_final, symmetric = TRUE)
  eigvals <- eig$values
  print(summary(eigvals))
  effective_rank <- sum(eigvals > ridge_eps)
  trace_total <- sum(eigvals)
  
  if (truncate) {
    if (truncate_mode == "rank") {
      k <- min(top_k, length(eigvals))
      eigvals[(k + 1):length(eigvals)] <- 0
    } else if (truncate_mode == "energy") {
      cumsum_vals <- cumsum(eigvals)
      k <- which(cumsum_vals / trace_total >= energy_threshold)[1]
      eigvals[(k + 1):length(eigvals)] <- 0
    }
  }
  
  # Reconstruct truncated matrix
  V_final <- eig$vectors %*% diag(eigvals) %*% t(eig$vectors)
  
  # Optional finite-sample correction
  if (isTRUE(fs_correction) && n_t > ncol(X)) {
    V_final <- (n_t / (n_t - ncol(X))) * V_final
  }
  
  # Optional trace matching
  if (isTRUE(trace_match)) {
    V_final <- V_final * (sum(diag(V_hat)) / sum(diag(V_final)))
  }
  
  return(V_final)
}
