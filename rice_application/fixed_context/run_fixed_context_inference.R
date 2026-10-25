# ============================================================
# Rice: fixed-original-context joint inference
# Retrospective inference for f_i(beta_i^T x0), both arms.
# The evaluation point x0 is fixed once and shared across replications.
# The final inference horizon t=3809 includes the last observed reward.
# Run from project root: Rscript fixed_context/run_fixed_context_inference.R [rep_id]
# No argument processes replications 1:100, skipping saved files.
# Requires R/helper_functions.R, R/inference_functions.R, and
# results/classification/rice_rep_###.rds.
# ============================================================

if (!file.exists("R/helper_functions.R")) stop("Run from rice_application project root")
source("R/helper_functions.R")
source("R/inference_functions.R")
if (!exists("link_inference_fixed_context", mode = "function")) {
  stop("Cannot find link_inference_fixed_context in the sourced inference files.")
}

outdir <- "results/fixed_context"
context_file <- "results/fixed_context/evaluation_context.rds"
dir.create(outdir, recursive = TRUE, showWarnings = FALSE)

T_eval <- c(100L, 200L, 300L, 500L, 750L, 1000L, 1500L, 2500L, 3809L)
rho <- 0.3
lambda_fun <- function(t) 0.1 * t^(-0.5)

# The common evaluation context is prepared separately, before parallel jobs.
# Never initialize or overwrite it inside an inference replication.
if (!file.exists(context_file)) {
  stop("Missing ", context_file,
       ". Run: Rscript fixed_context/prepare_context.R before inference.")
}
x0 <- as.numeric(readRDS(context_file))
if (length(x0) != 7L || any(!is.finite(x0))) {
  stop("Invalid evaluation context in ", context_file)
}

run_one_rep <- function(rep_id) {
  infile <- file.path("results/classification", sprintf("rice_rep_%03d.rds", rep_id))
  outfile <- file.path(outdir, sprintf("rice_fixed_context_%03d.rds", rep_id))
  if (file.exists(outfile)) {
    message("Skipping existing result: ", outfile)
    return(invisible(NULL))
  }
  if (!file.exists(infile)) stop("Missing bandit replication: ", infile)

  fit <- readRDS(infile)$fit
  X <- fit$X
  stopifnot(is.matrix(X), ncol(X) == length(x0),
            length(fit$y) == nrow(X), length(fit$arm) == nrow(X),
            is.matrix(fit$probs), nrow(fit$probs) == nrow(X),
            ncol(fit$probs) >= 2L, max(T_eval) <= nrow(X))

  # Gaussian working score for standardized X. It is estimated
  # using all contexts and treated as fixed by the inference routine.
  # Thus this real-data analysis is illustrative, not a coverage study.
  score_fun <- make_gaussian_score(rep(0, ncol(X)), cov(X))
  rows <- vector("list", length(T_eval) * 2L)
  k <- 0L

  for (tt in T_eval) {
    for (i in 1:2) {
      message(sprintf("rep=%03d, t=%d, arm=%d", rep_id, tt, i))
      ans <- link_inference_fixed_context(
        X = X, y = fit$y, arm = fit$arm, prob_mat = fit$probs,
        arm_id = i, t = tt, x = x0, rho = rho,
        lambda_t = lambda_fun(tt), score_fun = score_fun,
        level = 0.95, kernel = "RBF_Gauss",
        adaptive_bandwidth = FALSE, sigma = 1
      )
      k <- k + 1L
      rows[[k]] <- data.frame(
        rep_id = rep_id, t = tt, arm = i,
        u_x_hat = ans$u_x_hat, mhat_x = ans$fhat_x,
        se_joint = ans$se_x,
        lower = unname(ans$ci["lower"]), upper = unname(ans$ci["upper"]),
        width = unname(ans$ci["upper"] - ans$ci["lower"]),
        Omega_joint = ans$Omega_hat_x, Omega_krr = ans$Omega_krr,
        Omega_beta = ans$Omega_beta, Omega_cross = ans$Omega_cross,
        se_krr_only = tt^(-(1-rho)/2) * sqrt(max(ans$Omega_krr, 0)),
        influence_cor = ans$influence_cor,
        cancellation_ratio = ans$cancellation_ratio,
        remainder_scale = ans$remainder_scale
      )
      rm(ans)
      gc(verbose = FALSE)
    }
  }
  # Save only after the whole replication succeeds.
  saveRDS(list(rep_id = rep_id, times = T_eval, x0 = x0,
               results = do.call(rbind, rows)), outfile)
  message("Saved: ", outfile)
  invisible(NULL)
}

args <- commandArgs(trailingOnly = TRUE)
if (length(args) > 1L) stop("Usage: Rscript run_rice_fixed_context_inference.R [rep_id]")
if (length(args) == 1L) {
  ids <- suppressWarnings(as.integer(args))
  if (is.na(ids) || ids < 1L || ids > 100L) stop("rep_id must be 1,...,100")
} else {
  ids <- 1:100
}
for (rep_id in ids) {
  run_one_rep(rep_id)
  gc(verbose = FALSE)
}
