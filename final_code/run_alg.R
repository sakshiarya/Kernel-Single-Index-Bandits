rm(list = ls())
setwd(dirname(rstudioapi::getActiveDocumentContext()$path))

source("helper_functions.R")
source("kernel_single_index.R")

library(ggplot2)
library(parallel)

## ====== Global Settings ======
set.seed(14)
d <- 2; T <- 1000; T0 <- 50; L <- 2; sig <- 0.1
infer_ts <- round(seq(200, T-1, length.out = 8))
N <- 4  # reps

# True index coefficients per arm
rand_unit <- function(d) { b <- rnorm(d); b / sqrt(sum(b^2)) }
beta_true <- lapply(1:L, function(i) rand_unit(d))

## ====== Data Generating Process ======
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
init_params <- replicate(L, list(), simplify = FALSE)

## ====== Kernel & Bandit Settings ======
kernel_name <- "RBF_Gauss"
adap_bw <- TRUE; l_matern <- 1; v_matern <- 2.5; gam_fixed <- 2
zeta <- 0.05
lamK <- function(t) t^(-zeta)
lamB <- function(t) 2e-3
eps_sched <- function(t) max(0.12, min(0.35, 0.25 * t^(-0.15)))
alpha_rate <- 0.5

## ====== Monte Carlo Simulations ======
source("run_one_rep.R")  # we'll define one_rep() cleanly there

n_cores <- 4
system.time({
  rep_outputs <- mclapply(1:N, one_rep, mc.cores = n_cores)
})



plot_rep_CIs <- function(rep_output, rep_id = 1, infer_ts, arm_labels = c("Arm 1", "Arm 2")) {
  library(ggplot2)
  library(dplyr)
  library(tidyr)
  
  # Extract components
  ftrue <- rep_output$ftrue_mat
  CI_np <- rep_output$CI_np_list
  CI_as <- rep_output$CI_as_list
  
  # Build data frame for both arms
  df_all <- do.call(rbind, lapply(seq_along(arm_labels), function(i) {
    data.frame(
      time = infer_ts,
      ftrue = ftrue[, i],
      ci_np_lower = sapply(CI_np[[i]], `[`, 1),
      ci_np_upper = sapply(CI_np[[i]], `[`, 2),
      ci_as_lower = sapply(CI_as[[i]], `[`, 1),
      ci_as_upper = sapply(CI_as[[i]], `[`, 2),
      arm = arm_labels[i]
    )
  }))
  
  # Plot with ggplot
  ggplot(df_all, aes(x = time)) +
    geom_ribbon(aes(ymin = ci_as_lower, ymax = ci_as_upper, fill = "A&S 2023 CI"), alpha = 0.3) +
    geom_ribbon(aes(ymin = ci_np_lower, ymax = ci_np_upper, fill = "RKHS CLT CI"), alpha = 0.4) +
    geom_line(aes(y = ftrue, color = "True f(x)"), linetype = "dashed", size = 1) +
    geom_point(aes(y = ftrue, color = "True f(x)"), size = 2) +
    facet_wrap(~arm, scales = "free_y") +
    scale_fill_manual(name = "Confidence Interval", values = c("A&S 2023 CI" = "orange", "RKHS CLT CI" = "darkgreen")) +
    scale_color_manual(name = "Function", values = c("True f(x)" = "black")) +
    labs(title = paste("Confidence Intervals vs True Function (Rep", rep_id, ")"),
         x = "Inference Time", y = "Function Value") +
    theme_minimal() +
    theme(plot.title = element_text(hjust = 0.5),
          legend.position = "bottom")
}


i <- 1  # which replication to plot
plot_rep_CIs(rep_outputs[[i]], rep_id = i, infer_ts = infer_ts)


## Coverage
# Extract coverage for each method (returns list of matrices, one per rep)
coverage_np_list <- lapply(rep_outputs, function(x) x$coverage_np)
coverage_as_list <- lapply(rep_outputs, function(x) x$coverage_as)

library(abind)

# Stack as 3D arrays: [inference time, arm, replication]
coverage_np_arr <- abind::abind(coverage_np_list, along = 3)
coverage_as_arr <- abind::abind(coverage_as_list, along = 3)

# Mean over reps (3rd dimension), for each [t, arm]
mean_coverage_np_by_time <- apply(coverage_np_arr, c(1,2), mean, na.rm = TRUE)
mean_coverage_as_by_time <- apply(coverage_as_arr, c(1,2), mean, na.rm = TRUE)

# Alternatively, overall mean coverage per arm (averaged over time and reps)
mean_coverage_np_per_arm <- apply(coverage_np_arr, 2, mean, na.rm = TRUE)
mean_coverage_as_per_arm <- apply(coverage_as_arr, 2, mean, na.rm = TRUE)

matplot(infer_ts, mean_coverage_np_by_time, type = "b", pch = 1:L,
        col = c("blue", "red"), lty = 1, ylim = c(0,1),
        ylab = "Mean Coverage (RKHS CI)", xlab = "Inference Time")
legend("bottomright", legend = paste("Arm", 1:L), col = c("blue", "red"), pch = 1:L)


## Plotting directional variances:
# Stack all D_sq_vals per arm across repetitions
D_mat_arm1 <- do.call(rbind, lapply(rep_outputs, function(x) x$D_sq_vals[, 1]))
D_mat_arm2 <- do.call(rbind, lapply(rep_outputs, function(x) x$D_sq_vals[, 2]))


plot(infer_ts, colMeans(D_mat_arm1, na.rm = TRUE), type = "b", pch = 19,
     ylab = expression(hat(D)^2), xlab = "Inference Time", col = "blue",
     ylim = range(c(D_mat_arm1, D_mat_arm2), na.rm = TRUE),
     main = expression(paste("Directional Variance ", hat(D)^2, " over Time")))
lines(infer_ts, colMeans(D_mat_arm2, na.rm = TRUE), type = "b", pch = 17, col = "red")
legend("topright", legend = c("Arm 1", "Arm 2"), col = c("blue", "red"), pch = c(19, 17))


