# ============================================================
# Rice: Final index loadings across 100 replications
# ============================================================

library(dplyr)
library(ggplot2)

dir.create("figures/diagnostics", recursive=TRUE, showWarnings=FALSE)
files <- list.files(
  "results/classification",
  pattern = "^rice_rep_[0-9]+\\.rds$",
  full.names = TRUE
)

features <- c(
  "Area", "Perimeter", "MajorAxisLength", "MinorAxisLength",
  "Eccentricity", "ConvexArea", "Extent"
)

get_final_beta <- function(beta_path) {
  valid <- which(rowSums(is.finite(beta_path)) == ncol(beta_path))
  if (!length(valid)) stop("No valid index estimates.")
  beta <- as.numeric(beta_path[max(valid), ])
  beta / sqrt(sum(beta^2))
}

rows <- lapply(files, function(f) {
  res <- readRDS(f)
  fit <- res$fit
  
  rep_id <- as.integer(
    sub(".*rice_rep_([0-9]+)\\.rds$", "\\1", f)
  )
  
  bind_rows(lapply(1:2, function(i) {
    beta <- get_final_beta(fit$beta_hat_path[[i]])
    
    data.frame(
      rep_id = rep_id,
      arm = paste("Arm", i),
      feature = features,
      loading = beta,
      abs_loading = abs(beta)
    )
  }))
})

loadings <- bind_rows(rows)

summary_loadings <- loadings %>%
  group_by(arm, feature) %>%
  summarise(
    mean_loading = mean(loading),
    mean_abs_loading = mean(abs_loading),
    sd_loading = sd(loading),
    .groups = "drop"
  ) %>%
  arrange(arm, desc(mean_abs_loading))

print(summary_loadings, n = Inf)


# ============================================================
# Rice: Distribution of absolute index loadings
# Across 100 replications at T = 3809
# ============================================================

library(ggplot2)
library(dplyr)

outdir <- "figures/diagnostics"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

# 'loadings' was created in the previous code and contains:
# rep_id, arm, feature, loading, abs_loading

# ------------------------------------------------------------
# 1. Order features by average absolute loading
# ------------------------------------------------------------

feature_order <- loadings %>%
  group_by(feature) %>%
  summarise(
    mean_abs = mean(abs_loading),
    .groups = "drop"
  ) %>%
  arrange(mean_abs) %>%
  pull(feature)

plot_dat <- loadings %>%
  mutate(
    feature = factor(feature, levels = feature_order),
    arm = factor(arm, levels = c("Arm 1", "Arm 2"))
  )

# ------------------------------------------------------------
# 2. Plot absolute loadings
# ------------------------------------------------------------

p_loadings <- ggplot(
  plot_dat,
  aes(x = abs_loading, y = feature, fill = arm)
) +
  geom_boxplot(
    position = position_dodge(width = 0.75),
    width = 0.6,
    linewidth = 0.4,
    outlier.size = 0.7,
    outlier.alpha = 0.4
  ) +
  scale_fill_manual(
    values = c(
      "Arm 1" = "#377EB8",
      "Arm 2" = "#E41A1C"
    )
  ) +
  labs(
    x = "Absolute index loading",
    y = NULL,
    fill = NULL
  ) +
  theme_bw(base_size = 12) +
  theme(
    legend.position = "top",
    panel.grid.minor = element_blank(),
    panel.grid.major.y = element_blank(),
    axis.text.y = element_text(size = 11),
    axis.title.x = element_text(size = 12)
  )

# ------------------------------------------------------------
# 3. Save publication-ready PDF
# ------------------------------------------------------------

ggsave(
  file.path(outdir, "rice_absolute_loadings_boxplot.pdf"),
  p_loadings,
  width = 7,
  height = 4.5
)

print(p_loadings)

write.csv(loadings, "results/diagnostics/rice_index_loadings_all.csv", row.names=FALSE)
write.csv(summary_loadings, "results/diagnostics/rice_index_loadings_summary.csv", row.names=FALSE)
