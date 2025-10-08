rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
# Load helper and algorithm scripts
source("helper_functions.R")
source("kernel_single_index_bandits.R")

## =========================================================
## ============ YOUR PROBLEM SPECIFICATION =================
## =========================================================
set.seed(14)

d   <- 2
T   <- 1000
L <- arms  <- 2
T0  <- 30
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

################### Optional: check if the functions are reasonably separated ########################
# --- project onto single-index directions ---
z1 <- X %*% beta_true[[1]]
z2 <- X %*% beta_true[[2]]

# --- evaluate reward functions ---
mu1_vals <- g1(z1)
mu2_vals <- g2(z2)

# --- visualize both ---
plot(z1, mu1_vals, col = "blue", pch = 16, cex = 0.6,
     xlab = expression(x %*% beta[1]), ylab = expression(mu(x)),
     main = "True Reward Functions vs Projected Covariates",
     xlim = range(c(z1, z2)), ylim = range(c(mu1_vals, mu2_vals)))
points(z2, mu2_vals, col = "red", pch = 16, cex = 0.6)
legend("bottomright", legend = c("Arm 1: g1(z)", "Arm 2: g2(z)"),
       col = c("blue", "red"), pch = 16)

#######################################################################################################


## kernel + schedules
kernel_name <- "RBF_Gauss"      # or "matern"
adap_bw     <- TRUE
l_matern    <- 1
v_matern    <- 2.5
gam_fixed   <- NULL

## Your example schedules (feel free to swap in prob <- function(t) t^(-1/2))
eps_sched <- function(t) min(0.25, 0.15 * t^(-0.2))    # epsilon_t
lamK      <- function(t) 1e-3                          # lambda_t for KRR
lamB      <- function(t) 1e-3                          # lambda_{beta,t}

alpha_rate <- 0.5                                      # alpha in theorem
infer_ts   <- round(seq(50,T-1,length.out = 9))  

library(MASS)
N <- 20    # number of Monte Carlo repetitions
set.seed(123)

regret_mat <- matrix(NA_real_, nrow = T, ncol = N)
coverage_mat <- matrix(NA_integer_, nrow = length(infer_ts), ncol = N)

for (rep in 1:N) {
  print(rep)
  ## Generate new covariates X ~ N(0, I_d)
  X <- matrix(rnorm(T * d), nrow = T, ncol = d)
  
  ## Run the algorithm
  out <- kernel_egreedy_single_index_qv(
    X = X, T = T, arms = L,
    prob = eps_sched, lam_krr = lamK, lam_beta = lamB,
    sig = sig, T0 = T0,
    mu_func = mu_func, beta_true = beta_true, init_params = init_params,
    data_setting = data_setting, setting = 3,
    kernel = kernel_name, adap_bandwidth = adap_bw,
    l = l_matern, v = v_matern, gam = gam_fixed,
    alpha_rate = alpha_rate, infer_times = infer_ts
  )
  
  ## Regret
  regret_mat[, rep] <- out$regret
  
  ## Coverage at selected t for arm 1
  for (j in seq_along(infer_ts)) {
    t_inf <- infer_ts[j]
    result <- coverage_direction_qv(out, arm = 1, t = t_inf,
                                    beta_true = beta_true,
                                    alpha_rate = alpha_rate,
                                    level = 0.95)
    coverage_mat[j, rep] <- result$joint_cover
  }
}

## regret plot
regret_mean <- rowMeans(regret_mat)
regret_se   <- apply(regret_mat, 1, sd) / sqrt(N)

plot(1:T, regret_mean, type = "l", lwd = 2, col = "blue",
     ylim = range(c(regret_mean - 2 * regret_se, regret_mean + 2 * regret_se)),
     xlab = "Time", ylab = "Cumulative Regret", main = "Average Regret ± 2 SE")
lines(1:T, regret_mean + 2 * regret_se, col = "blue", lty = 2)
lines(1:T, regret_mean - 2 * regret_se, col = "blue", lty = 2)

## Empirical coverage
coverage_prob <- rowMeans(coverage_mat)
coverage_df <- data.frame(
  t = infer_ts,
  coverage = coverage_prob
)

print(coverage_df)

# Optional: plot
plot(coverage_df$t, coverage_df$coverage, type = "b", pch = 19, ylim = c(0,1),
     xlab = "Time t", ylab = "Coverage Probability", main = "Empirical Coverage (Arm 1)")
abline(h = 0.95, col = "red", lty = 2)

