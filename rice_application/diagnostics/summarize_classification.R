# ============================================================
# Summarize Rice Classification Replications
# ============================================================

input_dir <- "results/classification"
outdir <- "results/diagnostics"
dir.create(outdir, recursive=TRUE, showWarnings=FALSE)

files <- file.path(
  input_dir,
  sprintf("rice_rep_%03d.rds", 1:100)
)

completed <- file.exists(files)

cat("Completed replications:", sum(completed), "/ 100\n")

if (!all(completed)) {
  warning("Some replications are missing.")
}

fits <- lapply(files[completed], readRDS)

results <- data.frame(
  rep_id = sapply(fits, function(x) x$rep_id),
  overall_accuracy = sapply(fits, function(x) x$overall_accuracy),
  post_accuracy = sapply(fits, function(x) x$post_accuracy),
  runtime_minutes = sapply(fits, function(x) x$runtime_minutes)
)

results <- results[order(results$rep_id), ]

print(summary(results))

cat("\nPost-initialization accuracy:\n")

print(c(
  mean = mean(results$post_accuracy),
  median = median(results$post_accuracy),
  sd = sd(results$post_accuracy),
  q25 = unname(quantile(results$post_accuracy, 0.25)),
  q75 = unname(quantile(results$post_accuracy, 0.75))
))

write.csv(
  results,
  file.path(outdir, "rice_accuracy_summary.csv"),
  row.names = FALSE
)

# Extract trajectories
post_accuracy_mat <- do.call(
  rbind,
  lapply(fits, function(x) x$fit$post_accuracy)
)

mistakes_mat <- do.call(
  rbind,
  lapply(fits, function(x) x$fit$mistakes)
)

saveRDS(
  list(
    results = results,
    post_accuracy_mat = post_accuracy_mat,
    mistakes_mat = mistakes_mat,
    T0 = 100
  ),
  file.path(outdir, "rice_100reps_summary.rds")
)