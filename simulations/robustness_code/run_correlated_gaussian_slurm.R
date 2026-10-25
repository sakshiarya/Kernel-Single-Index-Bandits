# ============================================================
# Correlated-Gaussian robustness simulation for K-SIEGE
#
# Contexts:
#   X_t ~ N(0, Sigma_X),
#
# where
#
#   Sigma_X = [ 1.0  0.5
#               0.5  1.0 ].
#
# The corresponding Gaussian score is
#
#   S(x) = Sigma_X^{-1} x.
#
# We use the representative tuning configuration
#   (rho, nu) = (0.30, 0.50).
#
# One SLURM task runs 10 Monte Carlo replications.
#
# Usage:
#   Rscript robustness_code/run_correlated_gaussian_slurm.R <block_id>
#
# block 1  -> replications 20001--20010
# block 2  -> replications 20011--20020
# ...
# block 50 -> replications 20491--20500
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1L) {
  stop(
    "Usage: Rscript robustness_code/run_correlated_gaussian_slurm.R <block_id>"
  )
}

block_id <- as.integer(args[1])

if (!is.finite(block_id) ||
    block_id < 1L ||
    block_id > 50L) {
  
  stop(
    "block_id must be an integer between 1 and 50."
  )
}


# ============================================================
# Source K-SIEGE functions
# ============================================================

source("helper_functions.R")
source("ksiege.R")
source("inference_functions.R")
source("run_one_rep.R")
source("simulation_functions.R")


# ============================================================
# Common simulation settings
# ============================================================

T <- 1000L
T0 <- 50L
d <- 2L
L <- 2L

sig <- 0.1
level <- 0.95

infer_times <- round(
  seq(
    200,
    T - 1L,
    length.out = 8
  )
)

eps_const <- 0.40
c_lambda <- 0.10

kernel_name <- "RBF_Gauss"
adaptive_bandwidth <- FALSE
sigma_kernel <- 1
l_matern <- 1
v_matern <- 2.5

deterministic_warm_start <- FALSE


# ============================================================
# Population reward model
# ============================================================

beta_true <- make_default_beta(
  L = L,
  d = d,
  seed = 14,
  min_first = 0.5
)

reward <- make_default_reward_model(L)


# ============================================================
# Correlated Gaussian context distribution
# ============================================================

mu_X <- rep(0, d)

Sigma_X <- matrix(
  c(
    1.0, 0.5,
    0.5, 1.0
  ),
  nrow = d,
  byrow = TRUE
)

# For X ~ N(mu_X, Sigma_X),
#
#   S(x) = Sigma_X^{-1}(x - mu_X).
#
# Since mu_X = 0 here, S(x) = Sigma_X^{-1} x.

score_fun <- make_gaussian_score(
  mu_X,
  Sigma_X
)

# If Z ~ N(0, I_d) and R^T R = Sigma_X, then
#
#   X = Z R
#
# has covariance Sigma_X.

chol_Sigma_X <- chol(Sigma_X)


# ============================================================
# Representative tuning configuration
# ============================================================

rho <- 0.30
nu <- 0.50

eps_sched <- function(t) {
  eps_const * t^(-rho)
}

lamK <- function(t) {
  c_lambda * t^(-nu)
}


# ============================================================
# Run one replication
# ============================================================

run_correlated_rep <- function(rep_id) {
  
  # ----------------------------------------------------------
  # Generate the correlated Gaussian context sequence.
  #
  # We use the same replication ID to seed the complete
  # replication reproducibly.
  # ----------------------------------------------------------
  
  set.seed(50000 + rep_id)
  
  Z <- matrix(
    rnorm(T * d),
    nrow = T,
    ncol = d
  )
  
  X <- Z %*% chol_Sigma_X
  
  
  # ----------------------------------------------------------
  # Run K-SIEGE using the supplied context sequence and the
  # exact score of the correlated Gaussian distribution.
  # ----------------------------------------------------------
  
  ans <- run_one_rep(
    rep_id = rep_id,
    T = T,
    T0 = T0,
    d = d,
    L = L,
    sig = sig,
    beta_true = beta_true,
    mu_func = reward$mu_func,
    init_params = reward$init_params,
    data_setting = reward$data_setting,
    eps_sched = eps_sched,
    lamK = lamK,
    rho = rho,
    score_fun = score_fun,
    infer_times = infer_times,
    kernel_name = kernel_name,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma_kernel = sigma_kernel,
    l_matern = l_matern,
    v_matern = v_matern,
    level = level,
    deterministic_warm_start = deterministic_warm_start,
    X = X
  )
  
  
  # ----------------------------------------------------------
  # Attach arm counts and IPW effective sample sizes.
  # ----------------------------------------------------------
  
  ess <- matrix(
    NA_real_,
    nrow = length(infer_times),
    ncol = L
  )
  
  n_arm <- matrix(
    NA_integer_,
    nrow = length(infer_times),
    ncol = L
  )
  
  for (jj in seq_along(infer_times)) {
    
    tt <- infer_times[jj]
    
    for (i in seq_len(L)) {
      
      n_arm[jj, i] <- sum(
        ans$bandit$arm[1:tt] == i
      )
      
      ess[jj, i] <- ipw_effective_n(
        ans$bandit$arm,
        ans$bandit$probs,
        i,
        tt
      )
    }
  }
  
  ans$effective_n <- ess
  ans$n_arm <- n_arm
  
  ans
}


# ============================================================
# Replications belonging to this block
# ============================================================

reps_per_block <- 10L

# Use a different replication-number range from the main
# experiment so that the output files and random streams are
# clearly separated.
seed_offset <- 20000L

first_rep <-
  seed_offset +
  (block_id - 1L) * reps_per_block +
  1L

last_rep <-
  first_rep +
  reps_per_block -
  1L

rep_ids <- first_rep:last_rep
cat("rep_ids:", paste(rep_ids, collapse = ", "), "\n")
cat(
  sprintf(
    "Starting correlated-Gaussian block %d: replications %d--%d\n",
    block_id,
    first_rep,
    last_rep
  )
)

flush.console()


# ============================================================
# Output directory
# ============================================================

output_dir <-
  "robustness_code/simulation_output/correlated_gaussian_reps"

dir.create(
  output_dir,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Run the 10 replications sequentially
# ============================================================

for (rep_id in rep_ids) {
  
  cat("\n")
  cat(
    "====================================================\n"
  )
  
  cat(
    sprintf(
      "Correlated-Gaussian replication %d\n",
      rep_id
    )
  )
  
  cat(
    "====================================================\n"
  )
  
  flush.console()
  
  
  cat(
    sprintf(
      "[rep %d] rho=%.2f, nu=%.2f ... ",
      rep_id,
      rho,
      nu
    )
  )
  
  flush.console()
  
  t0 <- Sys.time()
  
  
  result <- tryCatch(
    
    run_correlated_rep(
      rep_id = rep_id
    ),
    
    error = function(e) {
      list(
        error = conditionMessage(e)
      )
    }
  )
  
  
  if (!is.null(result$error)) {
    
    cat(
      "FAILED:",
      result$error,
      "\n"
    )
    
  } else {
    
    cat(
      sprintf(
        "done (%.1f sec)\n",
        as.numeric(
          difftime(
            Sys.time(),
            t0,
            units = "secs"
          )
        )
      )
    )
  }
  
  
  # ----------------------------------------------------------
  # Save each replication separately.
  # ----------------------------------------------------------
  
  settings <- list(
    rep_id = rep_id,
    block_id = block_id,
    T = T,
    T0 = T0,
    d = d,
    L = L,
    sig = sig,
    level = level,
    infer_times = infer_times,
    eps_const = eps_const,
    c_lambda = c_lambda,
    rho = rho,
    nu = nu,
    beta_true = beta_true,
    mu_X = mu_X,
    Sigma_X = Sigma_X,
    kernel_name = kernel_name,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma_kernel = sigma_kernel,
    l_matern = l_matern,
    v_matern = v_matern,
    deterministic_warm_start =
      deterministic_warm_start
  )
  
  
  outfile <- file.path(
    output_dir,
    sprintf(
      "correlated_gaussian_rep_%05d.rds",
      rep_id
    )
  )
  
  
  saveRDS(
    list(
      rep_id = rep_id,
      settings = settings,
      result = result
    ),
    outfile
  )
  
  
  cat(
    "Saved:",
    outfile,
    "\n"
  )
  
  flush.console()
}


cat(
  sprintf(
    "\nCompleted correlated-Gaussian block %d: replications %d--%d\n",
    block_id,
    first_rep,
    last_rep
  )
)