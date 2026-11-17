# ============================================================
# Main K-SIEGE Monte Carlo simulation (revised design)
#
# One SLURM task runs 10 Monte Carlo replications for each of
# the four (rho, gamma) configurations.  The configurations run in
# parallel when the task has several cores (SLURM_CPUS_PER_TASK).
#
# Usage:
#   Rscript run_main_simulations.R <block_id>
#
# block 1  -> replications 10001--10010
# block 2  -> replications 10011--10020
# ...
# block 50 -> replications 10491--10500
#
# Optional environment variables (defaults in brackets):
#   KSIEGE_T               horizon T [1000]
#   KSIEGE_REPS_PER_BLOCK  replications per block [10]
#   KSIEGE_OUTPUT_DIR      output folder [simulation_output/main_reps]
#   KSIEGE_SETTINGS        comma-separated subset of setting names [all]
#
# Changes from the earlier design (so that every assumption of the
# revised paper holds; see README.md):
#   * contexts: ball design with phi = 4 (Lemma S.6), standardized to
#     mean zero and identity covariance, with its known score;
#   * links: f_i = Sigma_i f~_i with f~_i in the Gaussian RKHS, so that
#     (M4) and (D1) hold with tau = 1;
#   * ridge: lambda_t = c_lambda t^{-gamma(1-rho)} (Proposition 5), with
#     gamma = 0.70 inside the range 1/2 < gamma < 1/(3a) and gamma = 0.40
#     below it as a contrast;
#   * an extra configuration with constant exploration, rho = 0.
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript run_main_simulations.R <block_id>")
}

block_id <- as.integer(args[1])

env_int <- function(name, default) {
  v <- Sys.getenv(name, "")
  if (nzchar(v)) as.integer(v) else as.integer(default)
}

reps_per_block <- env_int("KSIEGE_REPS_PER_BLOCK", 10L)
n_blocks <- ceiling(500 / reps_per_block)

if (!is.finite(block_id) || block_id < 1L || block_id > n_blocks) {
  stop("block_id must be an integer between 1 and ", n_blocks, ".")
}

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

# Ball design: density proportional to (1 - ||z||^2)^phi on the unit ball,
# rescaled to identity covariance.  phi = 4 exceeds q_0 - 1, and the score
# has finite moments of every order below phi + 1 = 5.
phi <- 4

sig <- 0.1
level <- 0.95

infer_times <- round(seq(200, T - 1L, length.out = 8))

eps_const <- 0.40   # epsilon_t = (L - 1) c_p t^{-rho} with c_p = 0.40
c_lambda <- 0.10

# Exponent a of Assumption 4, used only in the remainder diagnostic.  For
# the ball design and the Gaussian kernel every a in (0, 1] is admissible
# (Lemma S.6).
feature_exponent <- 0.10

kernel_name <- "RBF_Gauss"
adaptive_bandwidth <- FALSE
sigma_kernel <- 1
l_matern <- 1
v_matern <- 2.5

deterministic_warm_start <- FALSE


# ============================================================
# Population model
# ============================================================

beta_true <- make_default_beta(
  L = L,
  d = d,
  seed = 14,
  min_first = 0.5
)

reward <- make_source_link_reward_model(
  beta_true = beta_true,
  d = d,
  phi = phi,
  Sigma_X = diag(d),
  sigma_kernel = sigma_kernel
)

score_fun <- make_ball_score(d, phi, diag(d))

context_sampler <- function(n) {
  sample_ball_contexts(n, d, phi, diag(d))
}


# ============================================================
# Four configurations
#
#   exploration comparison (gamma = 0.70): rho = 0, 0.20, 0.30;
#   regularization comparison (rho = 0.30): gamma = 0.40, 0.70.
#
# nu = gamma (1 - rho) is the exponent of lambda_t = c_lambda t^{-nu}.
# gamma = 0.70 gives nu = 0.49 at rho = 0.30 and gamma = 0.40 gives
# nu = 0.28, close to the earlier nu = 0.50 and 0.30.
# ============================================================

settings_grid <- data.frame(
  setting = c(
    "rho000_gam070",
    "rho020_gam070",
    "rho030_gam070",
    "rho030_gam040"
  ),
  rho = c(
    0.00,
    0.20,
    0.30,
    0.30
  ),
  gamma = c(
    0.70,
    0.70,
    0.70,
    0.40
  ),
  stringsAsFactors = FALSE
)

settings_grid$nu <- settings_grid$gamma * (1 - settings_grid$rho)

only <- Sys.getenv("KSIEGE_SETTINGS", "")
if (nzchar(only)) {
  keep <- trimws(strsplit(only, ",")[[1]])
  if (!all(keep %in% settings_grid$setting)) {
    stop("Unknown setting in KSIEGE_SETTINGS: ", only)
  }
  settings_grid <- settings_grid[settings_grid$setting %in% keep, ]
}


# ============================================================
# Run one setting for one replication
# ============================================================

run_one_setting <- function(rep_id, rho, gamma) {
  
  nu <- gamma * (1 - rho)
  
  eps_sched <- function(t) {
    eps_const * t^(-rho)
  }
  
  lamK <- function(t) {
    c_lambda * t^(-nu)
  }
  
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
    context_sampler = context_sampler,
    feature_exponent = feature_exponent
  )
  
  # Attach arm counts and IPW effective sample sizes.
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

seed_offset <- 10000L

first_rep <- seed_offset + (block_id - 1L) * reps_per_block + 1L
last_rep  <- min(first_rep + reps_per_block - 1L, seed_offset + 500L)

rep_ids <- first_rep:last_rep

cat(sprintf(
  "Starting block %d: replications %d--%d\n",
  block_id,
  first_rep,
  last_rep
))

flush.console()


# ============================================================
# Output directory
# ============================================================

output_dir <- Sys.getenv("KSIEGE_OUTPUT_DIR", "simulation_output/main_reps")

n_cores <- max(1L, env_int("SLURM_CPUS_PER_TASK", 1L))
n_cores <- min(n_cores, nrow(settings_grid))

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
  cat("====================================================\n")
  cat(sprintf("Final replication %d\n", rep_id))
  cat("====================================================\n")
  
  flush.console()
  
  run_setting_j <- function(j) {
    
    ss <- settings_grid[j, ]
    t0 <- Sys.time()
    
    res <- tryCatch(
      run_one_setting(
        rep_id = rep_id,
        rho = ss$rho,
        gamma = ss$gamma
      ),
      error = function(e) {
        list(error = conditionMessage(e))
      }
    )
    
    res$elapsed_sec <- as.numeric(
      difftime(Sys.time(), t0, units = "secs")
    )
    res
  }
  
  # The configurations are independent; with several cores they run in
  # parallel (forked processes).  Each replication sets its own seed inside
  # run_one_rep(), so results do not depend on the number of cores.
  results <- if (n_cores > 1L) {
    parallel::mclapply(
      seq_len(nrow(settings_grid)),
      run_setting_j,
      mc.cores = n_cores,
      mc.preschedule = FALSE
    )
  } else {
    lapply(seq_len(nrow(settings_grid)), run_setting_j)
  }
  
  names(results) <- settings_grid$setting
  
  for (j in seq_len(nrow(settings_grid))) {
    
    ss <- settings_grid[j, ]
    rr <- results[[j]]
    
    if (!is.list(rr)) {
      results[[j]] <- rr <- list(error = paste("worker failed:", as.character(rr)))
    }
    
    cat(sprintf(
      "[rep %d] %s: rho=%.2f, gamma=%.2f (nu=%.3f) ... ",
      rep_id, ss$setting, ss$rho, ss$gamma, ss$nu
    ))
    
    if (!is.null(rr$error)) {
      cat("FAILED:", rr$error, "\n")
    } else {
      cat(sprintf("done (%.1f sec)\n", rr$elapsed_sec))
    }
  }
  
  flush.console()
  
  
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
    feature_exponent = feature_exponent,
    design = "ball",
    phi = phi,
    Sigma_X = diag(d),
    reward_info = reward$info,
    beta_true = beta_true,
    kernel_name = kernel_name,
    adaptive_bandwidth = adaptive_bandwidth,
    sigma_kernel = sigma_kernel,
    deterministic_warm_start = deterministic_warm_start,
    settings_grid = settings_grid
  )
  
  outfile <- file.path(
    output_dir,
    sprintf(
      "main_rep_%05d.rds",
      rep_id
    )
  )
  
  saveRDS(
    list(
      rep_id = rep_id,
      settings = settings,
      results = results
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


cat(sprintf(
  "\nCompleted block %d: replications %d--%d\n",
  block_id,
  first_rep,
  last_rep
))