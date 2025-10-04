suppressPackageStartupMessages({ library(MASS) })

## ---------- utilities ----------
k1d_rbf <- function(a, b, sigma) exp( - ((a - b)^2) / (2 * sigma^2) )

k1d_matern <- function(a, b, l = 1, v = 2.5) {
  r <- abs(a - b); if (r == 0) return(1)
  c <- sqrt(2 * v) * (r / l)
  (2^(1 - v) / gamma(v)) * (c^v) * besselK(c, v)
}

## Gaussian score: S(x) = Sigma^{-1}(x - μ)
score_normal <- function(X) {
  mu <- colMeans(X)
  S  <- stats::cov(X)
  d  <- ncol(X)
  S  <- S + 1e-8 * diag(d)                  # jitter
  Sinv <- tryCatch(solve(S), error = function(e) MASS::ginv(S))
  U <- sweep(X, 2, mu, FUN = "-") %*% Sinv
  list(U = U, mu = mu, Sinv = Sinv)
}

## epsilon-greedy with proper tie-breaking; returns selected arm and its prob
pick_arm_eps <- function(vals, eps) {
  L <- length(vals)
  ties <- which(vals == max(vals))
  greedy <- if (length(ties) > 1) sample(ties, 1) else ties
  probs <- rep(eps/(L-1), L); probs[greedy] <- 1 - eps #epsilon-greedy step
  a <- sample.int(L, 1, prob = probs)
  list(arm = a, p_arm = probs[a], greedy = greedy)
}



## ---------- Quadratic-variation covariance at time t for one arm ----------
## \hat V_t 
qv_cov_for_arm <- function(
    X, y, arm_select, prob_mat, i, t, beta_hat_it,
    lam_beta_t, alpha_rate, prob_floor = 1e-3, ridge_eps = 1e-8
) {
  d <- ncol(X)
  
  # Score (feature) matrix W_s up to time t
  U <- score_normal(X[1:t, , drop = FALSE])$U
  
  # IPS weights for arm i
  w <- ifelse(arm_select[1:t] == i,
              1 / pmax(prob_mat[1:t, i], prob_floor),
              0)
  
  # Weighted Gram estimate and its (regularized) inverse
  Gamma_hat <- (t(U) %*% (U * w)) / t + lam_beta_t * diag(d)
  if (ridge_eps > 0) Gamma_hat <- Gamma_hat + ridge_eps * diag(d)
  Ginv <- tryCatch(solve(Gamma_hat), error = function(e) MASS::ginv(Gamma_hat))
  
  # Residuals with the **raw** β̂_t (not normalized)
  res <- as.numeric(y[1:t] - U %*% beta_hat_it)
  
  # Quadratic-variation accumulation
  scale <- t^(alpha_rate - 1)
  V <- matrix(0, d, d)
  for (s in 1:t) {
    if (w[s] == 0) next
    v   <- w[s] * U[s, ] * res[s]      # W_s * (Y_s - W_s^T β̂_t), weighted
    psi <- scale * drop(Ginv %*% v)
    V   <- V + tcrossprod(psi)
  }
  
  # Symmetrize + tiny ridge for numerical stability
  V <- (V + t(V)) / 2
  V + 1e-10 * diag(d)
}


### Functions to check for coverage (both for raw betas and for directions (normalized))
# Coverage with raw betahats:
coverage_raw_qv <- function(out, arm, t, beta_true,
                            alpha_rate = 0.5, level = 0.95,
                            ridge = 1e-8) {
  # Get raw beta and check it's valid
  b_raw <- out$beta_hat_raw_path[[arm]][t, ]
  if (anyNA(b_raw) || !all(is.finite(b_raw))) stop("NA/Inf in beta_hat_raw.")
  
  # Get true beta
  b0 <- beta_true[[arm]]
  if (length(b0) != length(b_raw)) stop("Mismatch in dimensions.")
  
  # QV covariance for raw beta at time t
  Vqv <- out$V_qv[[arm]][[as.character(t)]]
  if (is.null(Vqv)) stop("QV covariance not found at time t.")
  Vqv <- (Vqv + t(Vqv)) / 2 + ridge * diag(nrow(Vqv))  # stabilize
  V_beta <- Vqv / (t^(2 * alpha_rate))                 # scaled covariance
  
  # Wald-style chi^2 test
  delta <- b_raw - b0
  stat <- as.numeric(t(delta) %*% MASS::ginv(V_beta) %*% delta)
  df <- length(b0)
  crit <- qchisq(level, df = df)
  pval <- 1 - pchisq(stat, df = df)
  joint_cover <- is.finite(stat) && (stat <= crit)
  
  # Coordinate-wise intervals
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

## Modified test
# Coverage for the **direction** using QV covariance and the correct delta method.
# Expects your 'out' object from kernel_egreedy_single_index_qv() that returns:
#   - out$beta_hat_raw_path
#   - out$V_qv  (with out$V_qv[[arm]][[as.character(t)]])
coverage_direction_qv <- function(out, arm, t, beta_true,
                                  alpha_rate = 0.5, level = 0.95) {
  d <- ncol(out$beta_hat_raw_path[[arm]])  # infer d from stored path
  
  # --- pull RAW and DIRECTION beta at time t ---
  b_raw <- out$beta_hat_raw_path[[arm]][t, ]
  if (anyNA(b_raw) || !all(is.finite(b_raw))) {
    stop("RAW beta at time t is NA/Inf. Ensure 't' is in infer_times and finalize-at-T ran.")
  }
  nb <- sqrt(sum(b_raw^2));  if (nb == 0) stop("||beta_raw|| = 0 at time t.")
  b_dir <- b_raw / nb
  
  # --- truth (align sign with estimate to resolve the +- ambiguity) ---
  b0_dir <- beta_true[[arm]] / sqrt(sum(beta_true[[arm]]^2))
  if (sum(b0_dir * b_dir) < 0) b0_dir <- -b0_dir  # align sign
  
  # --- QV covariance for RAW beta, then delta to direction space ---
  Vqv   <- out$V_qv[[arm]][[as.character(t)]]
  if (is.null(Vqv)) stop("QV covariance not found at time t; include 't' in infer_times in the run.")
  Vqv   <- (Vqv + t(Vqv)) / 2
  Vbeta <- Vqv / (t^(2 * alpha_rate))   # Var(β̂_raw)
  
  # Jacobian J = (I - b_dir b_dir^T) / ||\hat{beta}_raw||  (critical ||\hat{\beta}|| factor!)
  J    <- (diag(d) - tcrossprod(b_dir)) / nb
  Vdir <- J %*% Vbeta %*% t(J); Vdir <- (Vdir + t(Vdir)) / 2
  
  # --- joint (elliptical) test in tangent space (d-1 dof) ---
  b0_raw <- nb * b0_dir
  u      <- J %*% (b_raw - b0_raw)
  Vinv   <- tryCatch(solve(Vdir), error = function(e) MASS::ginv(Vdir))
  stat   <- drop(t(u) %*% Vinv %*% u)
  df     <- d - 1
  crit   <- qchisq(level, df = df)
  joint_cover <- stat <= crit
  pval        <- 1 - pchisq(stat, df = df)
  
  # --- coordinate-wise Wald CIs in direction coords ---
  zcrit <- qnorm(1 - (1 - level)/2)
  se    <- sqrt(pmax(diag(Vdir), 0))
  ci_lo <- b_dir - zcrit * se
  ci_hi <- b_dir + zcrit * se
  coord_cover <- (b0_dir >= ci_lo) & (b0_dir <= ci_hi)
  
  # angle error (sign-invariant)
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
