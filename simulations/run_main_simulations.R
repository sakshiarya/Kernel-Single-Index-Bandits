# ============================================================
# Main K-SIEGE Monte Carlo simulation
#
# One SLURM task runs 10 Monte Carlo replications for each of
# the three (rho, nu) configurations.
#
# Usage:
#   Rscript run_main_simulations.R <block_id>
#
# block 1  -> replications 10001--10010
# block 2  -> replications 10011--10020
# ...
# block 50 -> replications 10491--10500
# ============================================================

args <- commandArgs(trailingOnly = TRUE)
if (length(args) < 1L) {
  stop("Usage: Rscript run_main_simulations.R <block_id>")
}

block_id <- as.integer(args[1])

if (!is.finite(block_id) || block_id < 1L || block_id > 50L) {
  stop("block_id must be an integer between 1 and 50.")
}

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

infer_times <- round(seq(200, T - 1L, length.out = 8))

eps_const <- 0.40
c_lambda <- 0.10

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

reward <- make_default_reward_model(L)

mu_X <- rep(0, d)
Sigma_X <- diag(d)

score_fun <- make_gaussian_score(mu_X, Sigma_X)


# ============================================================
# Three final configurations
# ============================================================

settings_grid <- data.frame(
  setting = c(
    "rho020_nu050",
    "rho030_nu050",
    "rho030_nu030"
  ),
  rho = c(
    0.20,
    0.30,
    0.30
  ),
  nu = c(
    0.50,
    0.50,
    0.30
  ),
  stringsAsFactors = FALSE
)


# ============================================================
# Run one setting for one replication
# ============================================================

run_one_setting <- function(rep_id, rho, nu) {
  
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
    deterministic_warm_start = deterministic_warm_start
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

reps_per_block <- 10L
seed_offset <- 10000L

first_rep <- seed_offset + (block_id - 1L) * reps_per_block + 1L
last_rep  <- first_rep + reps_per_block - 1L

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

output_dir <- "simulation_output/main_reps"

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
  
  results <- vector(
    "list",
    nrow(settings_grid)
  )
  
  names(results) <- settings_grid$setting
  
  
  for (j in seq_len(nrow(settings_grid))) {
    
    ss <- settings_grid[j, ]
    
    cat(sprintf(
      "[rep %d] %s: rho=%.2f, nu=%.2f ... ",
      rep_id,
      ss$setting,
      ss$rho,
      ss$nu
    ))
    
    flush.console()
    
    t0 <- Sys.time()
    
    results[[j]] <- tryCatch(
      
      run_one_setting(
        rep_id = rep_id,
        rho = ss$rho,
        nu = ss$nu
      ),
      
      error = function(e) {
        list(error = conditionMessage(e))
      }
    )
    
    
    if (!is.null(results[[j]]$error)) {
      
      cat(
        "FAILED:",
        results[[j]]$error,
        "\n"
      )
      
    } else {
      
      cat(sprintf(
        "done (%.1f sec)\n",
        as.numeric(
          difftime(
            Sys.time(),
            t0,
            units = "secs"
          )
        )
      ))
    }
    
    flush.console()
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