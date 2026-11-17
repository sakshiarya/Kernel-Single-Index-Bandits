# ============================================================
# Combine K-SIEGE correlated-covariate robustness replications
# (elliptical ball design; file names keep "gaussian" for continuity)
# Run from the project root (where simulation_functions.R lives).
# ============================================================

source("helper_functions.R")
source("simulation_functions.R")

rep_dir <- Sys.getenv(
  "KSIEGE_CORR_OUTPUT_DIR",
  "robustness_code/simulation_output/correlated_gaussian_reps"
)
out_dir <- "robustness_code/simulation_output"
dir.create(out_dir, recursive = TRUE, showWarnings = FALSE)

# All available replications (500 for the full run).
rep_ids <- sort(as.integer(sub(
  "^correlated_gaussian_rep_([0-9]+)\\.rds$", "\\1",
  list.files(rep_dir, pattern = "^correlated_gaussian_rep_[0-9]+\\.rds$")
)))
if (!length(rep_ids)) stop("No replication files found in ", rep_dir)
files <- file.path(rep_dir, sprintf("correlated_gaussian_rep_%05d.rds", rep_ids))
missing <- files[!file.exists(files)]
if (length(missing)) stop("Missing ", length(missing), " replication files; first: ", missing[1])

raw <- lapply(files, readRDS)
actual_ids <- vapply(raw, function(z) as.integer(z$rep_id), integer(1))
if (!identical(actual_ids, as.integer(rep_ids))) stop("Replication IDs do not match filenames/order.")

settings0 <- raw[[1]]$settings
settings_fields <- c("T", "T0", "d", "L", "sig", "level", "infer_times",
                     "eps_const", "c_lambda", "rho", "gamma", "nu", "beta_true",
                     "mu_X", "Sigma_X", "kernel_name", "adaptive_bandwidth",
                     "sigma_kernel", "l_matern", "v_matern", "deterministic_warm_start")
for (b in seq_along(raw)) {
  s <- raw[[b]]$settings
  bad <- settings_fields[!vapply(settings_fields, function(k) isTRUE(all.equal(s[[k]], settings0[[k]])), logical(1))]
  if (length(bad)) stop("Settings differ for rep ", rep_ids[b], ": ", paste(bad, collapse = ", "))
  rr <- raw[[b]]$result
  if (is.null(rr) || !is.null(rr$error)) stop("Missing/failed result for rep ", rep_ids[b], ": ", rr$error)
  if (!identical(as.numeric(rr$infer_times), as.numeric(settings0$infer_times)))
    stop("Inference times differ for rep ", rep_ids[b])
}
if (length(rep_ids) != 500L) warning("Combining ", length(rep_ids), " replications (500 expected for the full run).")
stopifnot(settings0$rho == 0.3, settings0$gamma == 0.7)

# ============================================================
# Correct regret to include initialization rounds
# ============================================================

correct_regret <- function(res) {
  
  out <- res$bandit
  
  ftrue <- out$ftrue
  arm <- out$arm
  
  TT <- nrow(ftrue)
  
  if (length(arm) != TT) {
    stop("Mismatch between arm trajectory and ftrue.")
  }
  
  inst_regret <- apply(ftrue, 1, max) -
    ftrue[cbind(seq_len(TT), arm)]
  
  res$bandit$regret <- cumsum(inst_regret)
  
  res$bandit$avg_regret <-
    res$bandit$regret / seq_len(TT)
  
  return(res)
}

results <- lapply(
  raw,
  function(z) {
    res <- z$result
    correct_regret(res)
  }
)

mc_long <- collect_inference_long(results, settings0$infer_times, settings0$beta_true, settings0$L)
mc_long$rep <- rep_ids[mc_long$rep]
mc_summary <- summarize_inference(mc_long, settings0$level)

regret_long <- collect_regret(results, settings0$T)
regret_long$rep <- rep_ids[regret_long$rep]
regret_summary <- summarize_regret(regret_long)

settings <- settings0
settings$B <- length(results)
settings$experiment_name <- "correlated_rho030_gam070"
settings$rep_ids <- rep_ids

# Same object layout as each element of main_simulation_all.rds.
correlated_run <- list(
  settings = settings,
  results = results,
  long = mc_long,
  summary = mc_summary,
  regret_long = regret_long,
  regret_summary = regret_summary
)

saveRDS(correlated_run, file.path(out_dir, "correlated_gaussian_all.rds"))
write.csv(mc_summary, file.path(out_dir, "correlated_gaussian_summary.csv"), row.names = FALSE)
last_time <- max(mc_summary$time)
final <- mc_summary[mc_summary$time == last_time, , drop = FALSE]
write.csv(final, file.path(out_dir, "correlated_gaussian_final.csv"), row.names = FALSE)
write.csv(regret_summary, file.path(out_dir, "correlated_gaussian_regret_summary.csv"), row.names = FALSE)

cat("Combined", length(results), "replications; IDs", min(rep_ids), "through", max(rep_ids), "\n")
cat("Final inference time:", last_time, "\n")
print(final, row.names = FALSE)
cat("\nSaved:", file.path(out_dir, "correlated_gaussian_all.rds"), "\n")

