# Rice application: retrospective fixed-index inference at u = 0.
# Run from the rice_application project root:
#   Rscript fixed_index/run_fixed_index_inference.R 1
# Requires a completed classification replication with the same ID.
# This computes f_i(0), not f_i(beta_i^T x0).
# Horizons include t=3809: the final observed reward is included in
# retrospective inference, unlike the last online decision estimator (t=3808).
# Do not change seeds or classification trajectories in this postprocessing.
if (!file.exists("R/helper_functions.R"))
  stop("Run from the rice_application project root")

# Post-processing inference for one completed Rice K-SIEGE replication.
# Usage: Rscript run_rice_inference.R 1
# Run from the directory containing helper_functions.R and inference_functions.R.
args <- commandArgs(trailingOnly = TRUE)
if (length(args) != 1L || is.na(suppressWarnings(as.integer(args[1]))))
  stop('Usage: Rscript run_rice_inference.R REP_ID')
rep_id <- as.integer(args[1])
source('R/helper_functions.R')
source('R/inference_functions.R')

infile <- file.path('results/classification', sprintf('rice_rep_%03d.rds', rep_id))
if (!file.exists(infile)) stop('Missing replication: ', infile)
res <- readRDS(infile)
fit <- res$fit
stopifnot(is.matrix(fit$X), is.matrix(fit$probs),
          length(fit$y) == nrow(fit$X), length(fit$arm) == nrow(fit$X))

# Same working score as in the bandit experiment. The full X is available
# transductively and its covariance is invariant to the permutation.
X <- fit$X
score_fun <- make_gaussian_score(rep(0, ncol(X)), cov(X))
T_eval <- c(100L, 200L, 300L, 500L, 750L, 1000L, 1500L, 2500L, 3809L)
T_eval <- T_eval[T_eval <= nrow(X)]
rho <- 0.3
lambda_fun <- function(t) 0.1 * t^(-0.5)

# Fixed scalar evaluation point across time and replications.
# Standardized features make u=0 a natural initial choice; inspect its support.
u_eval <- 0
outdir <- 'results/fixed_index'
dir.create(outdir, showWarnings = FALSE, recursive = TRUE)
outfile <- file.path(outdir, sprintf('rice_inference_%03d.rds', rep_id))
if (file.exists(outfile)) {
  cat('Already exists:', outfile, '\n')
  quit(save = 'no')
}

rows <- list()
k <- 0L
for (tt in T_eval) {
  for (i in 1:2) {
    cat(sprintf('rep=%d t=%d arm=%d\n', rep_id, tt, i))
    ans <- link_inference_fixed_u(
      X = X, y = fit$y, arm = fit$arm, prob_mat = fit$probs,
      arm_id = i, t = tt, u = u_eval, rho = rho,
      lambda_t = lambda_fun(tt), score_fun = score_fun,
      level = 0.95, kernel = 'RBF_Gauss',
      adaptive_bandwidth = FALSE, sigma = 1
    )
    k <- k + 1L
    rows[[k]] <- data.frame(
      rep_id = rep_id, t = tt, arm = i, u = u_eval,
      fhat = ans$fhat_u, se_joint = ans$se,
      lower = unname(ans$ci['lower']), upper = unname(ans$ci['upper']),
      width = diff(unname(ans$ci)),
      Omega_joint = ans$Omega_hat,
      Omega_krr = ans$Omega_krr,
      Omega_beta = ans$Omega_beta,
      Omega_cross = ans$Omega_cross,
      se_krr_only = tt^(-(1-rho)/2) * sqrt(max(ans$Omega_krr, 0)),
      influence_cor = ans$influence_cor,
      cancellation_ratio = ans$cancellation_ratio,
      remainder_scale = ans$remainder_scale
    )
  }
}
result <- do.call(rbind, rows)
saveRDS(list(rep_id = rep_id, times = T_eval, u = u_eval, results = result), outfile)
cat('Saved', outfile, '\n')
print(result[, c('t', 'arm', 'fhat', 'se_joint', 'lower', 'upper')], row.names = FALSE)
