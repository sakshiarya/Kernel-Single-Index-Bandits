# Run from rice_application project root. Requires ggplot2, dplyr, tidyr.
# This script only reads existing inference results; it does not refit K-SIEGE.
# Ratios are computed within replication BEFORE taking medians/IQRs.
if (!dir.exists("results/fixed_index")) stop("Missing results/fixed_index")

# ============================================================
# Rice Classification: Fixed-index inference at u = 0
#
# Script: plot_rice_fixed_index_inference.R
# Run:    Rscript fixed_index/summarize_and_plot_fixed_index.R
#
# Target:
#   f_i(0), i = 1, 2
#
# This differs from fixed-context inference for
#   m_i(x0) = f_i(beta_i^T x0).
#
# Inputs:
#   results/fixed_index/rice_inference_*.rds
#   results/classification/rice_rep_001.rds  (optional diagnostic)
#
# The inference results are generated separately using
#   fixed_index/run_fixed_index_inference.R
#
# Outputs:
#   figures/fixed_index/rice_inference_all.csv
#   figures/fixed_index/rice_inference_summary.csv
#   figures/fixed_index/rice_inference_extra_summary.csv
#   figures/fixed_index/rice_covariance_decomposition_summary.csv
#
#   figures/fixed_index/rice_ci_width.pdf
#   figures/fixed_index/rice_covariance_decomposition.pdf
#   figures/fixed_index/rice_projected_covariates.pdf
#
# Figures summarize 100 randomized replications.
# Shaded regions are across-replication IQRs, not
# confidence bands.
#
# No bandit fitting or inference calculations are
# performed in this script.
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)

# ------------------------------------------------------------
# 1. Load completed fixed-index inference results
# ------------------------------------------------------------

indir <- "results/fixed_index"
outdir <- "figures/fixed_index"

dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(
  indir,
  pattern = "^rice_inference_[0-9]+\\.rds$",
  full.names = TRUE
)

if (!length(files)) {
  stop("No fixed-index inference files found in ", indir)
}

objects <- lapply(files, readRDS)

# Verify that every file uses the same fixed index u = 0.
if (!all(vapply(objects, function(z) {
  isTRUE(all.equal(as.numeric(z$u), 0))
}, logical(1)))) {
  stop("Not all inference files use u = 0.")
}

dat <- bind_rows(lapply(objects, `[[`, "results"))
rm(objects)

# Check replication identifiers and evaluation points.
stopifnot(
  all(dat$u == 0),
  !anyDuplicated(dat[c("rep_id", "arm", "t")])
)

n_reps <- n_distinct(dat$rep_id)

message("Completed replications: ", n_reps)

if (n_reps != 100L) {
  warning("Expected 100 replications; found ", n_reps)
}

# Verify that every observed arm/time combination has
# the same number of completed replications.
counts <- dat %>%
  count(arm, t, name = "n_reps")


if (any(counts$n_reps != n_reps)) {
  warning("Some arm/time combinations have missing replications.")
}

# ------------------------------------------------------------
# 2. Verify the estimated covariance decomposition
#
# Omega_joint = Omega_krr + Omega_beta + 2*Omega_cross
# ------------------------------------------------------------

decomp_error <- max(
  abs(dat$Omega_joint -
        dat$Omega_krr -
        dat$Omega_beta -
        2 * dat$Omega_cross),
  na.rm = TRUE
)

message(
  "Maximum covariance decomposition discrepancy: ",
  signif(decomp_error, 4)
)

if (!is.finite(decomp_error) || decomp_error > 1e-7) {
  stop("Covariance decomposition check failed.")
}

# ------------------------------------------------------------
# 3. Calculate normalized variance contributions
#
# The cross-covariance contribution includes the factor 2.
# The three shares sum to 1 for each replication.
#
# Their separately computed medians need not sum to 1.
# ------------------------------------------------------------

dat <- dat %>%
  mutate(
    arm = factor(
      arm,
      levels = c(1, 2),
      labels = c("Arm 1", "Arm 2")
    ),
    se_ratio = if_else(
      se_krr_only > 0,
      se_joint / se_krr_only,
      NA_real_
    ),
    share_krr = if_else(
      Omega_joint > 0,
      Omega_krr / Omega_joint,
      NA_real_
    ),
    share_beta = if_else(
      Omega_joint > 0,
      Omega_beta / Omega_joint,
      NA_real_
    ),
    share_cross = if_else(
      Omega_joint > 0,
      2 * Omega_cross / Omega_joint,
      NA_real_
    )
  )

write.csv(
  dat,
  file.path(outdir, "rice_inference_all.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 4. Summarize point estimates and confidence intervals
#
# Each confidence interval is a pointwise 95% interval
# for f_i(0), calculated within a single replication.
#
# The IQRs below describe variability across the 100
# randomized replications.
# ------------------------------------------------------------

summ <- dat %>%
  group_by(arm, t) %>%
  summarise(
    n_reps = n(),
    
    mean_fhat = mean(fhat, na.rm = TRUE),
    sd_fhat = sd(fhat, na.rm = TRUE),
    
    median_width = median(width, na.rm = TRUE),
    q25_width = unname(quantile(width, .25, na.rm = TRUE)),
    q75_width = unname(quantile(width, .75, na.rm = TRUE)),
    
    median_se_joint = median(se_joint, na.rm = TRUE),
    median_se_krr_only = median(se_krr_only, na.rm = TRUE),
    
    median_se_ratio = median(se_ratio, na.rm = TRUE),
    q25_se_ratio = unname(quantile(se_ratio, .25, na.rm = TRUE)),
    q75_se_ratio = unname(quantile(se_ratio, .75, na.rm = TRUE)),
    
    median_share_krr = median(share_krr, na.rm = TRUE),
    median_share_beta = median(share_beta, na.rm = TRUE),
    median_share_cross = median(share_cross, na.rm = TRUE),
    
    median_influence_cor = median(influence_cor, na.rm = TRUE),
    prop_se_ratio_below_one = mean(se_ratio < 1, na.rm = TRUE),
    
    .groups = "drop"
  ) %>%
  arrange(arm, t)

write.csv(
  summ,
  file.path(outdir, "rice_inference_summary.csv"),
  row.names = FALSE
)

# Retain the earlier filename for supplementary diagnostics.
write.csv(
  summ,
  file.path(outdir, "rice_inference_extra_summary.csv"),
  row.names = FALSE
)

print(summ, n = Inf, width = Inf)

# ------------------------------------------------------------
# 5. Common plotting settings
# ------------------------------------------------------------

time_breaks <- sort(unique(summ$t))

common_theme <- theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

# ------------------------------------------------------------
# 6. Figure 1: Pointwise 95% CI widths at u = 0
#
# Solid curves: median interval width across replications.
# Shaded regions: IQR of interval widths.
# ------------------------------------------------------------

p_width <- ggplot(
  summ,
  aes(t, median_width, color = arm, fill = arm)
) +
  geom_ribbon(
    aes(ymin = q25_width, ymax = q75_width),
    alpha = 0.15,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 2) +
  scale_x_log10(breaks = time_breaks) +
  labs(
    x = "Number of observations",
    y = "Pointwise 95% CI width",
    color = NULL,
    fill = NULL
  ) +
  common_theme

ggsave(
  file.path(outdir, "rice_ci_width.pdf"),
  p_width,
  width = 7,
  height = 4.5
)

# ------------------------------------------------------------
# 7. Figure 2: Joint covariance decomposition at u = 0
#
# For each replication:
#
#   Omega_joint = Omega_krr + Omega_beta + 2*Omega_cross
#
# We plot each component divided by Omega_joint.
# Curves show medians; ribbons show IQRs.
# ------------------------------------------------------------

cov_long <- dat %>%
  select(
    rep_id, arm, t,
    share_krr, share_beta, share_cross
  ) %>%
  pivot_longer(
    cols = starts_with("share_"),
    names_to = "component",
    values_to = "share"
  ) %>%
  mutate(
    component = factor(
      component,
      levels = c(
        "share_krr",
        "share_beta",
        "share_cross"
      ),
      labels = c(
        "KRR",
        "Index estimation",
        "Cross-covariance"
      )
    )
  )

cov_summ <- cov_long %>%
  group_by(arm, t, component) %>%
  summarise(
    median_share = median(share, na.rm = TRUE),
    q25 = unname(quantile(share, .25, na.rm = TRUE)),
    q75 = unname(quantile(share, .75, na.rm = TRUE)),
    .groups = "drop"
  )

write.csv(
  cov_summ,
  file.path(outdir, "rice_covariance_decomposition_summary.csv"),
  row.names = FALSE
)

p_cov <- ggplot(
  cov_summ,
  aes(t, median_share, color = component, fill = component)
) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_ribbon(
    aes(ymin = q25, ymax = q75),
    alpha = 0.12,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  geom_point(size = 1.8) +
  facet_wrap(~arm, nrow = 1) +
  scale_x_log10(breaks = time_breaks) +
  labs(
    x = "Number of observations",
    y = "Component / joint variance",
    color = NULL,
    fill = NULL
  ) +
  common_theme

ggsave(
  file.path(outdir, "rice_covariance_decomposition.pdf"),
  p_cov,
  width = 10,
  height = 4.5
)

# ------------------------------------------------------------
# 8. Optional diagnostic: Support around u = 0
#
# For one replication, plot the empirical distributions
# of the projected covariates beta_hat_i^T X.
#
# The red vertical line marks u = 0.
#
# This is a descriptive support diagnostic, not an
# inferential confidence interval.
# ------------------------------------------------------------

rep_file <- "results/classification/rice_rep_001.rds"

if (file.exists(rep_file)) {
  
  res <- readRDS(rep_file)
  fit <- res$fit
  X <- as.matrix(fit$X)
  
  # Extract the final finite index direction for each arm.
  get_final_beta <- function(beta_path) {
    B <- as.matrix(beta_path)
    valid <- which(rowSums(is.finite(B)) == ncol(B))
    
    if (!length(valid)) {
      stop("No finite index estimate found.")
    }
    
    beta <- as.numeric(B[max(valid), ])
    beta / sqrt(sum(beta^2))
  }
  
  beta_hat <- lapply(
    fit$beta_hat_path,
    get_final_beta
  )
  
  pdf(
    file.path(outdir, "rice_projected_covariates.pdf"),
    width = 9,
    height = 4
  )
  
  par(mfrow = c(1, 2), mar = c(4, 4, 2, 1))
  
  for (i in 1:2) {
    
    u <- drop(X %*% beta_hat[[i]])
    
    hist(
      u,
      breaks = 30,
      probability = TRUE,
      main = paste("Arm", i),
      xlab = "Projected covariate",
      col = "gray85",
      border = "white"
    )
    
    abline(v = 0, col = "red", lwd = 2)
  }
  
  dev.off()
  
  message("Saved projected-covariate diagnostic.")
  
} else {
  
  message(
    "Skipping projected-covariate diagnostic: ",
    rep_file, " not found."
  )
}

# ------------------------------------------------------------
# 9. Report final-time results for manuscript
# ------------------------------------------------------------

final_t <- max(summ$t)

message("\nFixed-index inference at u = 0, t = ", final_t)

print(
  summ %>%
    filter(t == final_t) %>%
    select(
      arm, mean_fhat, median_width,
      median_se_ratio,
      median_share_krr,
      median_share_beta,
      median_share_cross
    ),
  width = Inf
)

message("\nFigures and summaries saved in: ", outdir)


 

