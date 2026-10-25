# ============================================================
# Rice Classification: Coordinate-wise Wald confidence intervals
# T = 3809, representative replication
#
# Requires the existing functions:
#   index_inference_at_t()
#   make_gaussian_score()
#   get_final_beta()
#
# Also requires the helper functions called internally by
# index_inference_at_t(), including:
#   exact_ipw(), signed_normalize_moment(),
#   normalization_jacobian(), symmetrize(),
#   mp_inverse_psd()
# ============================================================

library(dplyr)
library(ggplot2)

# The original manuscript plotting script explicitly overrides its
# data-driven representative-run calculation and uses replication 63.
# Retain that choice for figure reproducibility.
selected_rep <- 63L

source("R/helper_functions.R")
source("R/inference_functions.R")

# ------------------------------------------------------------
# 1. Load saved Rice replication
# ------------------------------------------------------------

res <- readRDS(
  sprintf("results/classification/rice_rep_%03d.rds", selected_rep)
)
fit <- res$fit

X <- as.matrix(fit$X)
y <- fit$y
arm <- fit$arm
prob_mat <- as.matrix(fit$probs)

TT <- nrow(X) - 1L
d <- ncol(X)

features <- c(
  "Area", "Perimeter", "MajorAxisLength",
  "MinorAxisLength", "Eccentricity",
  "ConvexArea", "Extent"
)

stopifnot(
  TT == 3809-1,
  d == length(features),
  length(y) == TT+1,
  length(arm) == TT+1,
  nrow(prob_mat) == TT+1,
  ncol(prob_mat) == 2,
  all(is.finite(prob_mat)),
  all(prob_mat > 0),
  all(abs(rowSums(prob_mat) - 1) < 1e-8)
)

# ------------------------------------------------------------
# 2. Gaussian working score
# ------------------------------------------------------------

Sigma <- cov(X)

score_fun <- make_gaussian_score(
  rep(0, d),
  Sigma
)

# ------------------------------------------------------------
# 3. Inference settings
# ------------------------------------------------------------

rho <- 0.3
level <- 0.95

# ------------------------------------------------------------
# 4. Coordinate-wise Wald confidence intervals
# ------------------------------------------------------------

ci_rows <- lapply(1:2, function(i) {
  
  inf <- index_inference_at_t(
    X = X,
    y = y,
    arm = arm,
    prob_mat = prob_mat,
    arm_id = i,
    t = TT,
    rho = rho,
    score_fun = score_fun,
    level = level
  )
  
  data.frame(
    arm = paste("Arm", i),
    feature = features,
    estimate = as.numeric(inf$beta_hat),
    se = as.numeric(inf$coord_se),
    lower = as.numeric(inf$coord_ci[, "lower"]),
    upper = as.numeric(inf$coord_ci[, "upper"])
  )
})

ci_dat <- bind_rows(ci_rows)

print(ci_dat)

# ------------------------------------------------------------
# 5. Check against saved index directions
# ------------------------------------------------------------

get_final_beta <- function(beta_path) {
  
  beta_path <- as.matrix(beta_path)
  
  valid <- which(
    rowSums(is.finite(beta_path)) == ncol(beta_path)
  )
  
  if (!length(valid)) {
    stop("No valid index estimates in beta_hat_path.")
  }
  
  beta <- as.numeric(beta_path[max(valid), ])
  
  beta / sqrt(sum(beta^2))
}

for (i in 1:2) {
  
  beta_saved <- get_final_beta(
    fit$beta_hat_path[[i]]
  )
  
  beta_inference <- ci_dat$estimate[
    ci_dat$arm == paste("Arm", i)
  ]
  
  cat(
    "Arm", i,
    "| Maximum absolute difference:",
    max(abs(beta_saved - beta_inference)),
    "\n"
  )
}

# ------------------------------------------------------------
# 6. Prepare plotting data
# ------------------------------------------------------------

feature_order <- rev(features)

plot_dat <- ci_dat %>%
  mutate(
    feature = factor(feature, levels = feature_order),
    arm = factor(arm, levels = c("Arm 1", "Arm 2"))
  )

# ------------------------------------------------------------
# 7. Plot coordinate-wise Wald confidence intervals
# ------------------------------------------------------------

p_wald <- ggplot(
  plot_dat,
  aes(x = estimate, y = feature)
) +
  geom_vline(
    xintercept = 0,
    linetype = "dashed",
    color = "gray60",
    linewidth = 0.5
  ) +
  geom_segment(
    aes(
      x = lower,
      xend = upper,
      y = feature,
      yend = feature
    ),
    linewidth = 0.7,
    color = "#377EB8"
  ) +
  geom_point(
    size = 2.2,
    color = "#1F4E79"
  ) +
  facet_wrap(
    ~arm,
    ncol = 2
  ) +
  labs(
    x = "Estimated index coordinate and 95% Wald CI",
    y = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    strip.background = element_rect(
      fill = "gray95",
      color = "gray75"
    ),
    strip.text = element_text(face = "bold"),
    axis.text.y = element_text(size = 10),
    axis.title.x = element_text(size = 12)
  )

print(p_wald)

# ------------------------------------------------------------
# 8. Save PDF and numerical results
# ------------------------------------------------------------

dir.create(
  "figures/diagnostics",
  recursive = TRUE,
  showWarnings = FALSE
)

ggsave(
  filename = "figures/diagnostics/rice_directional_wald_ci.pdf",
  plot = p_wald,
  width = 9,
  height = 4.5
)

write.csv(
  ci_dat,
  "results/diagnostics/rice_directional_wald_ci.csv",
  row.names = FALSE
)


