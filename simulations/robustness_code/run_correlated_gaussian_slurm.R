# ============================================================
# Correlated-covariate robustness simulation for K-SIEGE
#
# Contexts: the elliptical version of the ball design of the main
# study,
#
#   X_t = r Z_t R,   R^T R = Sigma_X,   Sigma_X = [ 1.0  0.5
#                                                   0.5  1.0 ],
#
# where Z_t has density proportional to (1 - ||z||^2)^phi on the unit
# ball and r = sqrt(d + 2 phi + 2).  Thus X_t has mean zero and
# covariance Sigma_X, as in the earlier correlated Gaussian design, and
# density proportional to {1 - x^T Sigma_X^{-1} x / r^2}^phi with score
#
#   S(x) = 2 phi Sigma_X^{-1} x / (r^2 - x^T Sigma_X^{-1} x).
#
# The links are f_i = Sigma_i f~_i with the same f~_i as in the main
# study; since Sigma_i depends on the index distribution, which now
# differs between arms, the links differ slightly from the main study.
# The design is not spherically symmetric, which is the point of this
# robustness check.  (File and folder names keep "gaussian" for
# continuity with the earlier version.)
#
# We use the representative tuning configuration
#   (rho, gamma) = (0.30, 0.70),  lambda_t = c_lambda t^{-gamma(1-rho)}.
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
#
# Optional environment variables: KSIEGE_T [1000],
# KSIEGE_REPS_PER_BLOCK [10], KSIEGE_CORR_OUTPUT_DIR
# [robustness_code/simulation_output/correlated_gaussian_reps].
# ============================================================

args <- commandArgs(trailingOnly = TRUE)

if (length(args) < 1L) {
  stop(
    "Usage: Rscript robustness_code/run_correlated_gaussian_slurm.R <block_id>"
  )
}

block_id <- as.integer(args[1])

env_int <- function(name, default) {
  v <- Sys.getenv(name, "")
  if (nzchar(v)) as.integer(v) else as.integer(default)
}

reps_per_block <- env_int("KSIEGE_REPS_PER_BLOCK", 10L)
n_blocks <- ceiling(500 / reps_per_block)

if (!is.finite(block_id) ||
    block_id < 1L ||
    block_id > n_blocks) {
  stop(
    "block_id must be an integer between 1 and ", n_blocks, "."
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

T <- env_int("KSIEGE_T", 1000L)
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
phi <- 4
feature_exponent <- 0.10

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

# Known score of the elliptical ball design.
score_fun <- make_ball_score(d, phi, Sigma_X)

# Links f_i = Sigma_i f~_i under this design.
reward <- make_source_link_reward_model(
  beta_true = beta_true,
  d = d,
  phi = phi,
  Sigma_X = Sigma_X,
  sigma_kernel = sigma_kernel
)


# ============================================================
# Representative tuning configuration
# ============================================================

rho <- 0.30
gamma <- 0.70
nu <- gamma * (1 - rho)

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
  
  X <- sample_ball_contexts(T, d, phi, Sigma_X)
  
  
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
    X = X,
    feature_exponent = feature_exponent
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

# Use a different replication-number range from the main
# experiment so that the output files and random streams are
# clearly separated.
seed_offset <- 20000L

first_rep <-
  seed_offset +
  (block_id - 1L) * reps_per_block +
  1L

last_rep <- min(
  first_rep + reps_per_block - 1L,
  seed_offset + 500L
)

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

output_dir <- Sys.getenv(
  "KSIEGE_CORR_OUTPUT_DIR",
  "robustness_code/simulation_output/correlated_gaussian_reps"
)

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
      "[rep %d] rho=%.2f, gamma=%.2f (nu=%.3f) ... ",
      rep_id,
      rho,
      gamma,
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
    gamma = gamma,
    nu = nu,
    feature_exponent = feature_exponent,
    design = "elliptical_ball",
    phi = phi,
    reward_info = reward$info,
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