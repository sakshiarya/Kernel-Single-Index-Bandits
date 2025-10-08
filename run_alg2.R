rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))
source("helper_functions2.R")
source("kernel_single_index_bandits2.R")
library(ggplot2)

## =========================================================
## ============ PROBLEM SPECIFICATION ======================
## =========================================================
set.seed(14)

d   <- 2
T   <- 1500               # a bit larger horizon => better CLT accuracy
L <- arms  <- 2
T0  <- 50                 # slightly longer warm start (forces balance)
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
lamK      <- function(t) 1e-3                    # KRR ridge
lamB      <- function(t) 2e-3                    # beta ridge (slightly higher than before)

alpha_rate <- 0.5
infer_ts   <- round(seq(200, T-1, length.out = 8))  # start inference later

library(MASS)
N <- 80     # number of Monte Carlo repetitions
set.seed(123)

regret_mat   <- matrix(NA_real_, nrow = T, ncol = N)
coverage_mat <- matrix(NA_integer_, nrow = length(infer_ts), ncol = N)

for (rep in 1:N) {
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
    prob_floor = 0.05                              # ↑ consistent with QV code
  )
  
  regret_mat[, rep] <- out$regret
  
  ## Coverage at selected t for arm 1 (joint χ^2 in tangent space)
  for (j in seq_along(infer_ts)) {
    t_inf <- infer_ts[j]
    result <- coverage_direction_qv(out, arm = 1, t = t_inf,
                                    beta_true = beta_true,
                                    alpha_rate = alpha_rate,
                                    level = 0.95)
    coverage_mat[j, rep] <- as.integer(result$joint_cover)
  }
}

## regret plot
regret_mean <- rowMeans(regret_mat)
regret_se   <- apply(regret_mat, 1, sd) / sqrt(N)

## Empirical coverage
coverage_prob <- rowMeans(coverage_mat)
coverage_df <- data.frame(
  t = infer_ts,
  coverage = coverage_prob
)



load("regret_mean.Rda")
load("regret_se.Rda")
load("coverage_df.Rda")
library(ggplot2)

## --- Regret plot (mean ± 2 SE) ---
df_regret <- data.frame(
  t   = 1:T,
  mean = regret_mean,
  lo   = regret_mean - 2 * regret_se,
  hi   = regret_mean + 2 * regret_se
)

p_regret <- ggplot(df_regret, aes(x = t, y = mean)) +
  geom_ribbon(aes(ymin = lo, ymax = hi), alpha = 0.25) +
  geom_line(size = .5) +
  labs(
    title = "Average Cumulative Regret \u00B1 2 SE",
    x = "Time",
    y = "Cumulative Regret"
  ) +
  theme_minimal(base_size = 12)

print(p_regret)

## --- Coverage plot (with nominal 0.95 line) ---
# coverage_df must have columns: t, coverage
p_cov <- ggplot(coverage_df, aes(x = t, y = coverage)) +
  geom_hline(yintercept = 0.95, linetype = 2, color = 'red') +
  geom_point(size = 2) +
  geom_line() +
  scale_y_continuous(limits = c(0, 1)) +
  labs(
    title = "Empirical Coverage (Arm 1)",
    x = "Time t",
    y = "Coverage Probability"
  ) +
  theme_minimal(base_size = 12)

print(p_cov)
ggsave("regret_mean_ci.png", p_regret, width = 7, height = 4, dpi = 300)
ggsave("coverage_probability.png", p_cov, width = 7, height = 4, dpi = 300)
