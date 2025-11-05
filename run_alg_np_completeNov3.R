rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
source("helper_functions_np_complete_Nov3.R")
source("kernel_single_index_bandits_np_complete.R")
library(ggplot2)
library(profvis)
## =========================================================
## ============ PROBLEM SPECIFICATION ======================
## =========================================================
set.seed(14)

d   <- 2
T   <- 1000               # a bit larger horizon => better CLT accuracy
L <- arms  <- 2
T0  <- 100                 # slightly longer warm start (forces balance)
sig <- 0.01

rand_unit <- function(d) { b <- rnorm(d); b / sqrt(sum(b^2)) }
beta_true <- list(rand_unit(d), rand_unit(d))

## single-index links
g1 <- function(z, mu1 = 0.6, a = 0.4, k = 1.0) mu1 + a * tanh(k * z)
g2 <- function(z, mu2 = 0.4, a = 0.4, k = 1.0) mu2 - a * tanh(k * z)

data_setting <- vector("list", 3)
data_setting[[3]] <- function(beta, x, a) {
  z <- sum(beta * x)
  if (a == 1) g1(z) else g2(z)
}

mu_func <- function(x, beta, setting, init_params, a, data_setting) {
  stopifnot(setting == 3)
  data_setting[[3]](beta, x, a)
}

init_params <- replicate(L, list(), simplify = FALSE)

## contexts X ~ N(0, I_d)
X <- matrix(rnorm(T * d), nrow = T, ncol = d)

# Quick visualization (optional)
# z1 <- X %*% beta_true[[1]]; z2 <- X %*% beta_true[[2]]
# plot(z1, g1(z1), col="blue", pch=16, cex=0.6)
# points(z2, g2(z2), col="red", pch=16, cex=0.6)

## kernel + schedules
kernel_name <- "RBF_Gauss"
adap_bw     <- TRUE
l_matern    <- 1
v_matern    <- 2.5
gam_fixed   <- NULL

## Exploration and regularization
eps_sched <- function(t) {                       # more exploration early & a floor
  val <- 0.25 * t^(-0.15)
  max(0.12, min(0.35, val))                      # eps_t ∈ [0.12, 0.35]
}
#lamK      <- function(t) 1e-3                    # KRR ridge
lamB      <- function(t) 2e-3                    # beta ridge (slightly higher than before)
# Regularization schedule (e.g., for zeta = 0.3)
zeta <- 0.5
lamK <- function(t) t^(-zeta)
#lamB <- function(t) t^(-0.3)                              # e.g., same or different
alpha_rate <- 0.5
infer_ts   <- round(seq(200, T-1, length.out = 8))  # start inference later

library(MASS)
N <- 4    # number of Monte Carlo repetitions
set.seed(123)

regret_mat   <- matrix(NA_real_, nrow = T, ncol = N)
coverage_mat <- matrix(NA_integer_, nrow = length(infer_ts), ncol = N)

library(parallel)

# Total number of cores to use
n_cores <- detectCores(logical = FALSE) - 1  # leave 1 core free
n_cores <- 4
# Function to run 1 simulation rep
one_rep <- function(rep) {
  set.seed(123 + rep)  # ensure reproducibility
  
  X <- matrix(rnorm(T * d), nrow = T, ncol = d)
  
  out <- kernel_egreedy_single_index_qv(
    X = X, T = T, arms = L,
    prob = eps_sched, lam_krr = lamK, lam_beta = lamB,
    sig = sig, T0 = T0,
    mu_func = mu_func, beta_true = beta_true, init_params = init_params,
    data_setting = data_setting, setting = 3,
    kernel = kernel_name, adap_bandwidth = adap_bw,
    l = l_matern, v = v_matern, gam = gam_fixed,
    alpha_rate = alpha_rate, infer_times = infer_ts,
    prob_floor = 0.05, gamma_rate = 0.5, zeta = zeta, rho = 1,
    gamma_AS = 0.25
  )
  
  ## Initialize storage
  cover_vec_qv <- integer(length(infer_ts))
  cover_vec_np <- integer(length(infer_ts))
  cover_vec_as <- integer(length(infer_ts))
  
  Z_vals_np <- numeric(length(infer_ts))
  D_sq_vals <- numeric(length(infer_ts))
  ftrue_vec <- numeric(length(infer_ts))
  fhat_vec  <- numeric(length(infer_ts))
  
  for (j in seq_along(infer_ts)) {
    t_inf <- infer_ts[j]
    t_str <- as.character(t_inf)
    
    # Store true and fitted values
    ftrue_vec[j] <- out$ftrue[t_inf + 1, 1]
    fhat_vec[j]  <- out$fhat[t_inf + 1, 1]
    
    ## (1) Parametric directional CLT
    result_qv <- coverage_direction_qv(out, arm = 1, t = t_inf,
                                       beta_true = beta_true,
                                       alpha_rate = alpha_rate,
                                       level = 0.95)
    cover_vec_qv[j] <- as.integer(result_qv$joint_cover)
    
    ## (2) Nonparametric RKHS directional CLT
    Zval <- out$Z_np[[1]][[t_str]]
    Z_vals_np[j] <- if (!is.null(Zval)) Zval else NA_real_
    
    D_sq <- out$V_np[[1]][[t_str]]
    D_sq_vals[j] <- if (!is.null(D_sq)) max(D_sq, 0) else NA_real_
    
    ci_np <- out$CI_np[[1]][[t_str]]
    ftrue_xt <- out$ftrue[t_inf + 1, 1]
    if (!is.null(ci_np)) {
      cover_vec_np[j] <- as.integer(ftrue_xt >= ci_np[1] && ftrue_xt <= ci_np[2])
    }
    
    ## (3) Arya & Sriperumbudur (2023)
    ci_as <- out$CI_np_AS[[1]][[t_str]]
    if (!is.null(ci_as)) {
      cover_vec_as[j] <- as.integer(ftrue_xt >= ci_as[1] && ftrue_xt <= ci_as[2])
    }
  }
  
  list(
    regret       = out$regret,
    coverage_qv  = cover_vec_qv,
    coverage_np  = cover_vec_np,
    coverage_as  = cover_vec_as,
    Z_vals_np    = Z_vals_np,
    D_sq_vals    = D_sq_vals,
    ftrue_vec    = ftrue_vec,
    fhat_vec     = fhat_vec
  )
}

# Run all reps in parallel
system.time({
  rep_outputs <- mclapply(1:N, one_rep, mc.cores = n_cores)
})

# Diagnostics
D_sq_mat <- do.call(rbind, lapply(rep_outputs, function(x) x$D_sq_vals))
Z_mat    <- do.call(rbind, lapply(rep_outputs, function(x) x$Z_vals_np))

boxplot(D_sq_mat, names = infer_ts, main = expression(hat(D)^2), ylab = expression(hat(D)^2))
boxplot(Z_mat, names = infer_ts, main = "Z-values across reps", ylab = "Z-value")

plot(infer_ts, colMeans(D_sq_mat, na.rm = TRUE), type = "b", pch = 19,
     ylab = expression(hat(D)^2), xlab = "Time", main = "Mean Directional Variance over Time")


coverage_qv_mat <- do.call(rbind, lapply(rep_outputs, function(x) x$coverage_qv))
coverage_np_mat <- do.call(rbind, lapply(rep_outputs, function(x) x$coverage_np))
coverage_as_mat <- do.call(rbind, lapply(rep_outputs, function(x) x$coverage_as))

mean_coverage_qv <- colMeans(coverage_qv_mat)
mean_coverage_np <- colMeans(coverage_np_mat)
mean_coverage_as <- colMeans(coverage_as_mat)




