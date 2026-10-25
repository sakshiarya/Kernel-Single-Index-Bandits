# ============================================================
# Rice: Online classification accuracy with Monte Carlo errors
#
# Run from project root: Rscript diagnostics/plot_classification.R
#
# Reads all rice_results/rice_rep_###.rds files.
#
# Produces:
#   1. Mean cumulative accuracy with 95% Monte Carlo error bands
#   2. Mean cumulative classification errors
#   3. Mean excess errors relative to online majority baseline
#
# Monte Carlo errors reflect variability across randomized
# replications of the same Rice dataset, not sampling uncertainty
# for the underlying population.
# ============================================================

library(ggplot2)
library(dplyr)

outdir <- "figures/diagnostics"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

files <- list.files(
  "results/classification",
  pattern = "^rice_rep_[0-9]+\\.rds$",
  full.names = TRUE
)

if (!length(files)) stop("No saved Rice bandit replications found.")

# ------------------------------------------------------------
# 1. Read all replications and reconstruct classification labels
# ------------------------------------------------------------

# Knowing the predicted class and the binary correctness reward
# determines the true class. This reconstruction is used only
# for evaluation and the online majority-class comparator.

rows <- lapply(files, function(f) {
  
  fit <- readRDS(f)$fit
  
  y <- as.numeric(fit$y)
  arm <- as.integer(fit$arm)
  
  if (length(y) != length(arm) || !length(y) ||
      anyNA(y) || anyNA(arm) ||
      !all(y %in% c(0, 1)) ||
      !all(arm %in% c(1L, 2L))) {
    stop("Expected binary rewards and predictions in: ", f)
  }
  
  n <- length(y)
  t <- seq_len(n)
  
  # Recover true class from chosen prediction and observed reward.
  true_class <- ifelse(y == 1, arm, 3L - arm)
  
  # Online majority baseline:
  # Predict the majority class among previous observations.
  # Ties, including the first round, are resolved in favor of class 1.
  
  prev_1 <- c(0L, head(cumsum(true_class == 1L), -1L))
  prev_2 <- c(0L, head(cumsum(true_class == 2L), -1L))
  
  majority_pred <- ifelse(prev_2 > prev_1, 2L, 1L)
  baseline_correct <- as.integer(majority_pred == true_class)
  
  data.frame(
    rep_id = as.integer(sub(".*rice_rep_([0-9]+)\\.rds$", "\\1", f)),
    t = t,
    cumulative_accuracy = cumsum(y) / t,
    cumulative_errors = cumsum(1 - y),
    baseline_accuracy = cumsum(baseline_correct) / t,
    baseline_errors = cumsum(1 - baseline_correct),
    excess_errors_vs_baseline = cumsum(baseline_correct - y)
  )
})

dat <- bind_rows(rows)

if (anyDuplicated(dat[c("rep_id", "t")])) {
  stop("Duplicate replication/time rows.")
}

R <- n_distinct(dat$rep_id)

message("Loaded replications: ", R)

if (R != 100L) {
  warning("Expected 100 replications, but found ", R)
}

# Save replication-level data for diagnostics.
write.csv(
  dat,
  file.path(outdir, "rice_learning_all.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 2. Summarize performance across replications
# ------------------------------------------------------------

summ <- dat %>%
  group_by(t) %>%
  summarise(
    n_reps = n(),
    
    # K-SIEGE cumulative accuracy
    mean_accuracy = mean(cumulative_accuracy),
    sd_accuracy = sd(cumulative_accuracy),
    mcse_accuracy = sd_accuracy / sqrt(n_reps),
    q25_accuracy = unname(quantile(cumulative_accuracy, .25)),
    q75_accuracy = unname(quantile(cumulative_accuracy, .75)),
    
    # Online majority baseline
    mean_baseline = mean(baseline_accuracy),
    sd_baseline = sd(baseline_accuracy),
    mcse_baseline = sd_baseline / sqrt(n_reps),
    q25_baseline = unname(quantile(baseline_accuracy, .25)),
    q75_baseline = unname(quantile(baseline_accuracy, .75)),
    
    # Cumulative classification errors
    mean_errors = mean(cumulative_errors),
    sd_errors = sd(cumulative_errors),
    mcse_errors = sd_errors / sqrt(n_reps),
    q25_errors = unname(quantile(cumulative_errors, .25)),
    q75_errors = unname(quantile(cumulative_errors, .75)),
    
    # Excess errors relative to online majority baseline
    mean_excess_errors = mean(excess_errors_vs_baseline),
    sd_excess = sd(excess_errors_vs_baseline),
    mcse_excess = sd_excess / sqrt(n_reps),
    q25_excess = unname(quantile(excess_errors_vs_baseline, .25)),
    q75_excess = unname(quantile(excess_errors_vs_baseline, .75)),
    
    .groups = "drop"
  )

# Add pointwise 95% Monte Carlo error intervals.
summ <- summ %>%
  mutate(
    lower_accuracy = pmax(0, mean_accuracy - 1.96 * mcse_accuracy),
    upper_accuracy = pmin(1, mean_accuracy + 1.96 * mcse_accuracy),
    
    lower_baseline = pmax(0, mean_baseline - 1.96 * mcse_baseline),
    upper_baseline = pmin(1, mean_baseline + 1.96 * mcse_baseline),
    
    lower_errors = mean_errors - 1.96 * mcse_errors,
    upper_errors = mean_errors + 1.96 * mcse_errors,
    
    lower_excess = mean_excess_errors - 1.96 * mcse_excess,
    upper_excess = mean_excess_errors + 1.96 * mcse_excess
  )

write.csv(
  summ,
  file.path(outdir, "rice_learning_summary.csv"),
  row.names = FALSE
)

# ------------------------------------------------------------
# 3. Common plotting theme
# ------------------------------------------------------------

common_theme <- theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank()
  )

# ============================================================
# Figure 1: Mean cumulative accuracy with Monte Carlo errors
# ============================================================

acc_long <- bind_rows(
  transmute(
    summ,
    t,
    method = "K-SIEGE",
    mean = mean_accuracy,
    lower = lower_accuracy,
    upper = upper_accuracy
  ),
  transmute(
    summ,
    t,
    method = "Online majority",
    mean = mean_baseline,
    lower = lower_baseline,
    upper = upper_baseline
  )
)

acc_long$method <- factor(
  acc_long$method,
  levels = c("K-SIEGE", "Online majority")
)

p_acc <- ggplot(
  acc_long,
  aes(x = t, y = mean, color = method, fill = method)
) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    alpha = 0.20,
    color = NA
  ) +
  geom_line(linewidth = 0.9) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Number of observations",
    y = "Mean cumulative classification accuracy",
    color = NULL,
    fill = NULL
  ) +
  common_theme

ggsave(
  file.path(outdir, "rice_classification_accuracy_mc.pdf"),
  p_acc, width = 7, height = 4.5
)

# ============================================================
# Figure 2: Mean cumulative classification errors
# ============================================================

# These are realized classification errors, not contextual
# pseudo-regret as defined in the theoretical analysis.

p_err <- ggplot(summ, aes(x = t, y = mean_errors)) +
  geom_ribbon(
    aes(ymin = lower_errors, ymax = upper_errors),
    alpha = 0.20
  ) +
  geom_line(linewidth = 0.9) +
  labs(
    x = "Number of observations",
    y = "Mean cumulative classification errors"
  ) +
  common_theme

ggsave(
  file.path(outdir, "rice_cumulative_errors_mc.pdf"),
  p_err, width = 7, height = 4.5
)

# ============================================================
# Figure 3: Excess errors relative to online majority baseline
# ============================================================

# Negative values indicate that K-SIEGE makes fewer errors
# than the online majority baseline.

p_excess <- ggplot(summ, aes(x = t, y = mean_excess_errors)) +
  geom_hline(
    yintercept = 0,
    linetype = "dashed",
    color = "gray50"
  ) +
  geom_ribbon(
    aes(ymin = lower_excess, ymax = upper_excess),
    alpha = 0.20
  ) +
  geom_line(linewidth = 0.9) +
  labs(
    x = "Number of observations",
    y = "Mean excess errors vs online majority baseline"
  ) +
  common_theme

ggsave(
  file.path(outdir, "rice_excess_errors_vs_majority_mc.pdf"),
  p_excess, width = 7, height = 4.5
)

# ------------------------------------------------------------
# 4. Print final-time results
# ------------------------------------------------------------

final <- summ %>% filter(t == max(t))

cat("\nFinal-time classification results:\n")

print(
  final %>%
    select(
      t, n_reps,
      mean_accuracy, sd_accuracy, mcse_accuracy,
      mean_baseline, sd_baseline, mcse_baseline,
      mean_errors, mean_excess_errors
    ),
  width = Inf
)

message("\nLearning figures and CSV summaries saved in ", outdir)

# ============================================================
# Mean cumulative classification accuracy across 100 reps
# with pointwise 95% Monte Carlo error bands
# ============================================================

library(dplyr)
library(ggplot2)

outdir <- "figures/diagnostics"
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)

# 'dat' is the replication-level data frame from the existing script,
# containing rep_id, t, and cumulative_accuracy.

acc_summ <- dat %>%
  group_by(t) %>%
  summarise(
    n_reps = n_distinct(rep_id),
    mean_accuracy = mean(cumulative_accuracy),
    sd_accuracy = sd(cumulative_accuracy),
    mcse = sd_accuracy / sqrt(n_reps),
    lower = pmax(0, mean_accuracy - 1.96 * mcse),
    upper = pmin(1, mean_accuracy + 1.96 * mcse),
    .groups = "drop"
  )

stopifnot(all(acc_summ$n_reps == 100))

write.csv(
  acc_summ,
  file.path(outdir, "rice_accuracy_mc_summary.csv"),
  row.names = FALSE
)

p_acc <- ggplot(acc_summ, aes(x = t, y = mean_accuracy)) +
  geom_ribbon(
    aes(ymin = lower, ymax = upper),
    fill = "steelblue",
    alpha = 0.25
  ) +
  geom_line(color = "steelblue4", linewidth = 0.9) +
  coord_cartesian(ylim = c(0, 1)) +
  labs(
    x = "Number of observations",
    y = "Mean cumulative classification accuracy"
  ) +
  theme_bw(base_size = 12) +
  theme(panel.grid.minor = element_blank())

ggsave(
  file.path(outdir, "rice_classification_accuracy_mc.pdf"),
  p_acc, width = 7, height = 4.5
)

print(p_acc)




