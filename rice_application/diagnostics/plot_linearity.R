# ============================================================
# Rice Classification: Linearity condition diagnostics
#
# Publication-ready supplementary figures
#
# Run:
#   Rscript diagnostics/plot_linearity.R
#
# Requires:
#   results/classification/rice_rep_001.rds
#
# No K-SIEGE rerun is required.
# ============================================================

library(ggplot2)
library(dplyr)
library(tidyr)
if (!requireNamespace("patchwork", quietly=TRUE)) stop("Install patchwork before running this script.")
library(patchwork)

# ------------------------------------------------------------
# 1. Settings
# ------------------------------------------------------------

rep_id <- 1

outdir <- "figures/diagnostics"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

infile <- file.path(
  "results/classification",
  sprintf("rice_rep_%03d.rds", rep_id)
)

if (!file.exists(infile)) {
  stop("Saved replication not found: ", infile)
}

# ------------------------------------------------------------
# 2. Load saved K-SIEGE results
# ------------------------------------------------------------

res <- readRDS(infile)
fit <- res$fit

X <- as.matrix(fit$X)
Sigma <- cov(X)

features <- c(
  "Area", "Perimeter", "MajorAxisLength", "MinorAxisLength",
  "Eccentricity", "ConvexArea", "Extent"
)

colnames(X) <- features

# ------------------------------------------------------------
# 3. Extract final available index estimates
# ------------------------------------------------------------

get_final_beta <- function(beta_path) {
  
  valid <- which(
    rowSums(is.finite(beta_path)) == ncol(beta_path)
  )
  
  if (!length(valid)) {
    stop("No valid index estimates found.")
  }
  
  beta <- as.numeric(beta_path[max(valid), ])
  
  beta / sqrt(sum(beta^2))
}

beta1 <- get_final_beta(fit$beta_hat_path[[1]])
beta2 <- get_final_beta(fit$beta_hat_path[[2]])

cat("Final estimated index directions:\n")
print(rbind(Arm1 = beta1, Arm2 = beta2))

# ------------------------------------------------------------
# 4. Construct linearity diagnostic data
# ------------------------------------------------------------

make_linearity_data <- function(
    X, beta, Sigma, arm,
    span = 0.75,
    trim = 0.025,
    grid_n = 200
) {
  
  d <- ncol(X)
  
  mu <- colMeans(X)
  Xc <- sweep(X, 2, mu, "-")
  
  # Estimated index
  U <- as.numeric(Xc %*% beta)
  
  # Linear conditional mean implied by the covariance
  slope <- as.numeric(Sigma %*% beta) /
    as.numeric(t(beta) %*% Sigma %*% beta)
  
  # Central 95% of the projected covariates
  u_lim <- quantile(U, c(trim, 1 - trim))
  
  u_grid <- seq(
    u_lim[1],
    u_lim[2],
    length.out = grid_n
  )
  
  result <- vector("list", d)
  
  for (j in seq_len(d)) {
    
    # Nonparametric conditional mean estimate
    smooth <- loess(
      Xc[, j] ~ U,
      span = span,
      degree = 1
    )
    
    smooth_hat <- predict(
      smooth,
      newdata = data.frame(U = u_grid)
    )
    
    # Linear reference
    linear_hat <- slope[j] * u_grid
    
    result[[j]] <- data.frame(
      arm = paste("Arm", arm),
      feature = colnames(X)[j],
      u = u_grid,
      loess = smooth_hat,
      linear = linear_hat
    )
  }
  
  bind_rows(result)
}

diag1 <- make_linearity_data(
  X, beta1, Sigma, arm = 1
)

diag2 <- make_linearity_data(
  X, beta2, Sigma, arm = 2
)

diag_all <- bind_rows(diag1, diag2)

# ------------------------------------------------------------
# 5. Convert to long format
# ------------------------------------------------------------

plot_dat <- diag_all %>%
  pivot_longer(
    cols = c(loess, linear),
    names_to = "method",
    values_to = "conditional_mean"
  ) %>%
  mutate(
    method = factor(
      method,
      levels = c("loess", "linear"),
      labels = c("LOESS", "Linearity condition")
    ),
    feature = factor(feature, levels = features)
  )

# ------------------------------------------------------------
# 6. Plotting function
# ------------------------------------------------------------

plot_arm <- function(arm_name) {
  
  dat_arm <- plot_dat %>%
    filter(arm == arm_name)
  
  ggplot(
    dat_arm,
    aes(
      x = u,
      y = conditional_mean,
      color = method,
      linetype = method
    )
  ) +
    geom_line(linewidth = 0.85, na.rm = TRUE) +
    facet_wrap(
      ~ feature,
      ncol = 4,
      scales = "free_y"
    ) +
    scale_color_manual(
      values = c(
        "LOESS" = "black",
        "Linearity condition" = "#C44E52"
      )
    ) +
    scale_linetype_manual(
      values = c(
        "LOESS" = "solid",
        "Linearity condition" = "dashed"
      )
    ) +
    labs(
      x = "Estimated index",
      y = "Conditional mean",
      color = NULL,
      linetype = NULL
    ) +
    theme_bw(base_size = 11) +
    theme(
      strip.background = element_rect(
        fill = "gray95",
        color = "gray70"
      ),
      strip.text = element_text(
        size = 10,
        face = "bold"
      ),
      legend.position = "bottom",
      legend.text = element_text(size = 10),
      axis.title = element_text(size = 11),
      panel.grid.minor = element_blank()
    )
}

p1 <- plot_arm("Arm 1")
p2 <- plot_arm("Arm 2")

# ------------------------------------------------------------
# 7. Save separate arm-specific figures
# ------------------------------------------------------------

ggsave(
  file.path(outdir, "rice_linearity_arm1.pdf"),
  p1,
  width = 10,
  height = 5.5
)

ggsave(
  file.path(outdir, "rice_linearity_arm2.pdf"),
  p2,
  width = 10,
  height = 5.5
)

# ------------------------------------------------------------
# 8. Save combined two-arm figure
# ------------------------------------------------------------

p_combined <- p1 / p2 +
  plot_layout(guides = "collect") &
  theme(legend.position = "bottom")

ggsave(
  file.path(outdir, "rice_linearity_diagnostics.pdf"),
  p_combined,
  width = 10,
  height = 11
)

# ------------------------------------------------------------
# 9. Save diagnostic data
# ------------------------------------------------------------

write.csv(
  diag_all,
  file.path(outdir, "rice_linearity_diagnostics.csv"),
  row.names = FALSE
)

message("Linearity diagnostic figures saved in ", outdir)