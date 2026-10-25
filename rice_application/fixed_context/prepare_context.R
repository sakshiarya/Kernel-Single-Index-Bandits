# Create the shared evaluation context once, before parallel SLURM jobs.
# Matches the original selection in run_fixed_context_inference.R:
# standardized observation nearest the full-sample mean, from replication 1.
# The selected observation is invariant to row permutation when distances are unique.
if (!file.exists('results/classification/rice_rep_001.rds')) {
  stop('Missing results/classification/rice_rep_001.rds')
}
out <- 'results/fixed_context/evaluation_context.rds'
dir.create(dirname(out), recursive = TRUE, showWarnings = FALSE)
first <- readRDS('results/classification/rice_rep_001.rds')
X <- as.matrix(first$fit$X)
stopifnot(ncol(X) == 7L, nrow(X) == 3809L)
xbar <- colMeans(X)
x0 <- as.numeric(X[which.min(rowSums(sweep(X, 2L, xbar, '-')^2)), ])
if (file.exists(out)) {
  old <- as.numeric(readRDS(out))
  if (!isTRUE(all.equal(old, x0, tolerance = 1e-12))) {
    stop('Existing x0 differs from reconstructed x0. Inspect before proceeding.')
  }
  message('Existing evaluation context verified: ', out)
} else {
  saveRDS(x0, out)
  message('Saved evaluation context: ', out)
}
