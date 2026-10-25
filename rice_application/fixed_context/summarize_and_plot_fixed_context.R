# ============================================================
# Rice: aggregate fixed-context inference and generate figures
# Run from project root: Rscript fixed_context/summarize_and_plot_fixed_context.R
# Requires completed results/fixed_context/rice_fixed_context_###.rds files.
# This file intentionally excludes index-loading and coordinate-wise Wald
# diagnostics; those belong in the diagnostics/ stage.
# Does NOT recompute inference.
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)

outdir <- "figures/fixed_context"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)
files <- list.files("results/fixed_context",
                    pattern = "^rice_fixed_context_[0-9]+\\.rds$", full.names = TRUE)
if (!length(files)) stop("No fixed-context inference files found.")

# Check each replication's stored evaluation profile is identical.
objects <- lapply(files, readRDS)
reference_x0 <- as.numeric(objects[[1]]$x0)
if (!all(vapply(objects, function(z) isTRUE(all.equal(as.numeric(z$x0), reference_x0)), logical(1)))) {
  stop("The stored evaluation contexts differ across replications.")
}
dat <- bind_rows(lapply(objects, `[[`, "results"))
rm(objects)
if (anyDuplicated(dat[c("rep_id", "arm", "t")])) stop("Duplicate replication/arm/time rows.")
message("Completed replications: ", n_distinct(dat$rep_id))
if (n_distinct(dat$rep_id) != 100L) warning("Fewer than 100 replications are available.")

# Check the decomposition before normalizing its components.
err <- max(abs(dat$Omega_joint - dat$Omega_krr - dat$Omega_beta -
               2 * dat$Omega_cross), na.rm = TRUE)
message("Maximum covariance identity discrepancy: ", signif(err, 4))
if (!is.finite(err) || err > 1e-7) stop("Variance decomposition check failed.")

dat <- dat %>% mutate(
  arm = factor(arm, levels = c(1, 2), labels = c("Arm 1", "Arm 2")),
  se_ratio = if_else(se_krr_only > 0, se_joint / se_krr_only, NA_real_),
  share_krr = if_else(Omega_joint > 0, Omega_krr / Omega_joint, NA_real_),
  share_beta = if_else(Omega_joint > 0, Omega_beta / Omega_joint, NA_real_),
  share_cross = if_else(Omega_joint > 0, 2 * Omega_cross / Omega_joint, NA_real_)
)
write.csv(dat, file.path(outdir, "rice_context_all.csv"), row.names = FALSE)

summ <- dat %>% group_by(arm, t) %>% summarise(
  n_reps = n(), mean_mhat = mean(mhat_x, na.rm = TRUE),
  sd_mhat = sd(mhat_x, na.rm = TRUE),
  q25_mhat = unname(quantile(mhat_x, .25, na.rm = TRUE)),
  q75_mhat = unname(quantile(mhat_x, .75, na.rm = TRUE)),
  median_width = median(width, na.rm = TRUE),
  q25_width = unname(quantile(width, .25, na.rm = TRUE)),
  q75_width = unname(quantile(width, .75, na.rm = TRUE)),
  median_se = median(se_joint, na.rm = TRUE),
  median_se_ratio = median(se_ratio, na.rm = TRUE), .groups = "drop"
)
write.csv(summ, file.path(outdir, "rice_context_summary.csv"), row.names = FALSE)
print(summ, n = Inf)

breaks <- sort(unique(summ$t))
common_theme <- theme_bw(base_size = 12) +
  theme(legend.position = "top", panel.grid.minor = element_blank())

# Figure 1: mean estimated m_i(x0); ribbon = IQR of point estimates
# across permutations, NOT a 95% confidence band.
p_est <- ggplot(summ, aes(t, mean_mhat, color = arm, fill = arm)) +
  geom_ribbon(aes(ymin = q25_mhat, ymax = q75_mhat), alpha = .15, color = NA) +
  geom_line(linewidth = .9) + geom_point(size = 2) +
  scale_x_log10(breaks = breaks) +
  labs(x = "Number of observations", y = "Estimated conditional mean reward",
       color = NULL, fill = NULL) + common_theme
ggsave(file.path(outdir, "rice_context_estimates.pdf"), p_est, width = 7, height = 4.5)

# Figure 2: median width of the *individual pointwise 95% CIs*;
# ribbon = IQR of these widths across replications.
p_width <- ggplot(summ, aes(t, median_width, color = arm, fill = arm)) +
  geom_ribbon(aes(ymin = q25_width, ymax = q75_width), alpha = .15, color = NA) +
  geom_line(linewidth = .9) + geom_point(size = 2) +
  scale_x_log10(breaks = breaks) +
  labs(x = "Number of observations", y = "Pointwise 95% CI width",
       color = NULL, fill = NULL) + common_theme
ggsave(file.path(outdir, "rice_context_ci_width.pdf"), p_width, width = 7, height = 4.5)

# Figure 3: normalized variance components; cross term is 2*Omega_cross.
# Separate component medians need not sum to one.
cov_long <- dat %>%
  select(rep_id, arm, t, share_krr, share_beta, share_cross) %>%
  pivot_longer(starts_with("share_"), names_to = "component", values_to = "share") %>%
  mutate(component = factor(component,
    levels = c("share_krr", "share_beta", "share_cross"),
    labels = c("KRR", "Index estimation", "Cross-covariance")))
cov_summ <- cov_long %>% group_by(arm, t, component) %>% summarise(
  median_share = median(share, na.rm = TRUE),
  q25 = unname(quantile(share, .25, na.rm = TRUE)),
  q75 = unname(quantile(share, .75, na.rm = TRUE)), .groups = "drop")
write.csv(cov_summ, file.path(outdir, "rice_context_covariance_summary.csv"), row.names = FALSE)
p_cov <- ggplot(cov_summ, aes(t, median_share, color = component, fill = component)) +
  geom_hline(yintercept = 0, linetype = "dashed", color = "gray50") +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = .12, color = NA) +
  geom_line(linewidth = .9) + geom_point(size = 1.8) +
  facet_wrap(~arm, nrow = 1) + scale_x_log10(breaks = breaks) +
  labs(x = "Number of observations", y = "Component / joint variance",
       color = NULL, fill = NULL) + common_theme
ggsave(file.path(outdir, "rice_context_covariance.pdf"), p_cov, width = 10, height = 4.5)

# Optional: show a *single run's* actual fixed-horizon CIs, rather
# than treating across-replication IQRs as inferential intervals.
example_id <- min(dat$rep_id)
one <- dat %>% filter(rep_id == example_id)
p_one <- ggplot(one, aes(t, mhat_x, color = arm, fill = arm)) +
  geom_ribbon(aes(ymin = lower, ymax = upper), alpha = .15, color = NA) +
  geom_line(linewidth = .9) + geom_point(size = 2) +
  scale_x_log10(breaks = breaks) +
  labs(x = "Number of observations", y = "Conditional mean reward and 95% CI",
       color = NULL, fill = NULL) + common_theme
ggsave(file.path(outdir, "rice_context_single_run_ci.pdf"), p_one, width = 7, height = 4.5)
message("Inference figures and CSV summaries saved in ", outdir)



