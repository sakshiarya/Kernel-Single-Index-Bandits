# ============================================================
# Combine main K-SIEGE Monte Carlo simulations
# ============================================================
#
# Reads the completed replication files, constructs the
# setting-specific Monte Carlo objects, summarizes estimation,
# inference, and regret, and computes additional simulation
# diagnostics.
#
# Main configurations, lambda_t = c_lambda t^{-gamma(1-rho)}:
#   (rho, gamma) = (0.00, 0.70)
#   (rho, gamma) = (0.20, 0.70)
#   (rho, gamma) = (0.30, 0.70)
#   (rho, gamma) = (0.30, 0.40)
# ============================================================

source("helper_functions.R")
source("simulation_functions.R")
source("plot_simulation_results.R")


# ============================================================
# Read completed replication files
# ============================================================

rep_dir <- Sys.getenv("KSIEGE_OUTPUT_DIR", "simulation_output/main_reps")

files <- sort(list.files(
  rep_dir,
  pattern = "^main_rep_[0-9]+\\.rds$",
  full.names = TRUE
))

if (length(files) == 0L) {
  stop("No main_rep_*.rds files found in ", rep_dir)
}

raw <- lapply(files, readRDS)

rep_ids <- vapply(
  raw,
  function(z) z$rep_id,
  integer(1)
)

if (anyDuplicated(rep_ids)) {
  stop("Duplicate replication IDs found.")
}

ord <- order(rep_ids)

raw <- raw[ord]
rep_ids <- rep_ids[ord]


# ============================================================
# Common settings
# ============================================================

settings0 <- raw[[1]]$settings

grid <- settings0$settings_grid
T <- settings0$T
L <- settings0$L
infer_times <- settings0$infer_times
beta_true <- settings0$beta_true
level <- settings0$level


# Check that all replication files used the same configurations.
for (z in raw) {
  
  if (!identical(
    z$settings$settings_grid,
    grid
  )) {
    stop(
      "The settings grid differs across replication files."
    )
  }
}


# ============================================================
# Check for failed settings
# ============================================================

failed <- list()

for (b in seq_along(raw)) {
  
  for (nm in grid$setting) {
    
    rr <- raw[[b]]$results[[nm]]
    
    if (
      is.null(rr) ||
      (!is.null(rr$error))
    ) {
      
      failed[[length(failed) + 1L]] <- data.frame(
        rep_id = rep_ids[b],
        setting = nm,
        error = if (
          is.null(rr)
        ) {
          "missing result"
        } else {
          rr$error
        },
        stringsAsFactors = FALSE
      )
    }
  }
}

if (length(failed) > 0L) {
  
  failed_df <- do.call(
    rbind,
    failed
  )
  
  cat("\nWARNING: failed simulation settings found:\n")
  print(
    failed_df,
    row.names = FALSE
  )
  
  write.csv(
    failed_df,
    "simulation_output/main_failed_runs.csv",
    row.names = FALSE
  )
  
  stop(
    "Some simulation settings failed. ",
    "Inspect main_failed_runs.csv before combining."
  )
}
# ============================================================
# Correct cumulative regret to include initialization rounds
# ============================================================

correct_regret <- function(res) {
  
  out <- res$bandit
  
  ftrue <- out$ftrue
  arm <- out$arm
  
  TT <- nrow(ftrue)
  
  if (length(arm) != TT) {
    stop("Mismatch between arm trajectory and ftrue.")
  }
  
  # Instantaneous regret at every round, including warm start
  inst_regret <- apply(ftrue, 1, max) -
    ftrue[cbind(seq_len(TT), arm)]
  
  # Cumulative regret
  res$bandit$regret <- cumsum(inst_regret)
  
  # Average cumulative regret
  res$bandit$avg_regret <-
    res$bandit$regret / seq_len(TT)
  
  return(res)
}

# ============================================================
# Build one Monte Carlo object for one setting
# ============================================================

build_object <- function(setting_name) {
  
  j <- match(
    setting_name,
    grid$setting
  )
  
  if (is.na(j)) {
    stop(
      "Unknown setting: ",
      setting_name
    )
  }
  
  
  # results <- lapply(
  #   raw,
  #   function(z) z$results[[setting_name]]
  # )
  results <- lapply(
    raw,
    function(z) {
      res <- z$results[[setting_name]]
      correct_regret(res)
    }
  )
  
  # ----------------------------------------------------------
  # Inference summaries
  # ----------------------------------------------------------
  
  mc_long <- collect_inference_long(
    results = results,
    infer_times = infer_times,
    beta_true = beta_true,
    L = L
  )
  
  
  # Replace internal 1,...,B replication labels with the
  # actual SLURM replication IDs.
  if (
    !is.null(mc_long) &&
    nrow(mc_long) > 0L &&
    "rep" %in% names(mc_long)
  ) {
    
    mc_long$rep <- rep_ids[
      mc_long$rep
    ]
  }
  
  
  mc_summary <- summarize_inference(
    mc_long,
    level
  )
  
  
  # ----------------------------------------------------------
  # Regret summaries
  # ----------------------------------------------------------
  
  regret_long <- collect_regret(
    results,
    T
  )
  
  
  if (
    !is.null(regret_long) &&
    nrow(regret_long) > 0L
  ) {
    
    regret_long$rep <- rep_ids[
      regret_long$rep
    ]
  }
  
  
  regret_summary <- summarize_regret(
    regret_long
  )
  
  
  # ----------------------------------------------------------
  # Settings attached to this object
  # ----------------------------------------------------------
  
  ss <- grid[j, ]
  
  settings <- settings0
  
  settings$B <- length(results)
  settings$rho <- ss$rho
  settings$gamma <- ss$gamma
  settings$nu <- ss$nu
  settings$experiment_name <- ss$setting
  
  
  list(
    settings = settings,
    results = results,
    long = mc_long,
    summary = mc_summary,
    regret_long = regret_long,
    regret_summary = regret_summary
  )
}


# ============================================================
# Build the main simulation objects
# ============================================================

objects <- setNames(
  lapply(
    grid$setting,
    build_object
  ),
  grid$setting
)


main_runs <- objects


# ============================================================
# Output directories
# ============================================================

root <- "simulation_output"

fig_root <- file.path(
  root,
  "main_figures"
)

dir.create(
  fig_root,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Save combined objects
# ============================================================

saveRDS(
  main_runs,
  file.path(
    root,
    "main_simulation_all.rds"
  )
)


# ============================================================
# Individual plots for each setting
# ============================================================

for (nm in names(main_runs)) {
  
  make_all_plots(
    main_runs[[nm]],
    file.path(
      fig_root,
      nm
    )
  )
}


# ============================================================
# Controlled comparison 1:
# exploration effect
#
# Same gamma = 0.70
# rho = 0, 0.20, 0.30
# ============================================================

exploration_runs <- main_runs[intersect(
  c("rho000_gam070", "rho020_gam070", "rho030_gam070"),
  names(main_runs)
)]

make_sensitivity_plots(
  exploration_runs,
  "rho",
  file.path(
    fig_root,
    "exploration_comparison"
  )
)


# ============================================================
# Controlled comparison 2:
# regularization effect
#
# Same rho = 0.30
# gamma = 0.40 (below the range of Proposition 5) versus 0.70
# ============================================================

ridge_runs <- main_runs[intersect(
  c("rho030_gam040", "rho030_gam070"),
  names(main_runs)
)]

make_sensitivity_plots(
  ridge_runs,
  "gamma",
  file.path(
    fig_root,
    "ridge_comparison"
  )
)


# ============================================================
# Combined summaries
# ============================================================

main_summary <- do.call(
  rbind,
  lapply(
    names(main_runs),
    function(nm) {
      
      z <- main_runs[[nm]]$summary
      
      z$setting <- nm
      z$rho <- main_runs[[nm]]$settings$rho
      z$gamma <- main_runs[[nm]]$settings$gamma
      z$nu <- main_runs[[nm]]$settings$nu
      
      z
    }
  )
)

row.names(main_summary) <- NULL


write.csv(
  main_summary,
  file.path(
    root,
    "main_simulation_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Final-time summary
# ============================================================

last_time <- max(
  main_summary$time
)

main_final <- main_summary[
  main_summary$time == last_time,
]

write.csv(
  main_final,
  file.path(
    root,
    "main_simulation_final.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Regret summary for all settings
# ============================================================

regret_summary_all <- do.call(
  rbind,
  lapply(
    names(main_runs),
    function(nm) {
      
      z <- main_runs[[nm]]$regret_summary
      
      z$setting <- nm
      z$rho <- main_runs[[nm]]$settings$rho
      z$gamma <- main_runs[[nm]]$settings$gamma
      z$nu <- main_runs[[nm]]$settings$nu
      
      z
    }
  )
)

row.names(regret_summary_all) <- NULL


write.csv(
  regret_summary_all,
  file.path(
    root,
    "main_regret_summary.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Console summary
# ============================================================

cat(
  "\nSuccessfully combined",
  length(raw),
  "final Monte Carlo replications.\n"
)

cat(
  "Replication IDs:",
  min(rep_ids),
  "to",
  max(rep_ids),
  "\n"
)

cat(
  "Final inference time:",
  last_time,
  "\n\n"
)

cat("Final-time simulation summary:\n")

print(
  main_final,
  row.names = FALSE
)


# ============================================================
# Diagnose extreme studentized statistics at final time
# ============================================================

diagnose_extremes <- function(obj, top_n = 5) {
  
  z <- obj$long
  tt <- max(z$time)
  z <- z[z$time == tt, ]
  
  cat("\n====================================================\n")
  cat("Extreme-value diagnostics\n")
  cat("Setting:", obj$settings$experiment_name, "\n")
  cat("rho =", obj$settings$rho,
      ", gamma =", obj$settings$gamma,
      ", t =", tt, "\n")
  cat("====================================================\n")
  
  
  for (i in sort(unique(z$arm))) {
    
    zz <- z[z$arm == i, ]
    
    cat("\n------------------------------\n")
    cat("ARM", i, "\n")
    cat("------------------------------\n")
    
    
    # ========================================================
    # Extreme link Z statistics
    # ========================================================
    
    ind_z <- order(
      abs(zz$link_z),
      decreasing = TRUE,
      na.last = NA
    )
    
    ind_z <- head(ind_z, top_n)
    
    link_out <- zz[
      ind_z,
      c(
        "rep",
        "link_z",
        "fhat",
        "ftrue",
        "link_error",
        "link_se",
        "Omega_total",
        "n_arm",
        "effective_n",
        "delta_actual",
        "delta_linear",
        "standardized_linearization_error",
        "Omega_krr",
        "Omega_beta",
        "Omega_cross",
        "cancellation_ratio",
        "influence_cor"
      ),
      drop = FALSE
    ]
    
    cat("\nLargest |link Z|:\n")
    print(link_out, row.names = FALSE)
    
    
    # ========================================================
    # Extreme index Wald statistics
    # ========================================================
    
    ind_w <- order(
      zz$index_wald,
      decreasing = TRUE,
      na.last = NA
    )
    
    ind_w <- head(ind_w, top_n)
    
    index_out <- zz[
      ind_w,
      c(
        "rep",
        "index_wald",
        "beta_error",
        "angle_error",
        "index_cover",
        "n_arm",
        "effective_n"
      ),
      drop = FALSE
    ]
    
    cat("\nLargest index Wald statistics:\n")
    print(index_out, row.names = FALSE)
  }
  
  invisible(NULL)
}



sink("simulation_output/extreme_diagnostics_rho030_gam070.txt")

diagnose_extremes(
  main_runs[["rho030_gam070"]],
  top_n = 5
)

sink()

# ============================================================
# Generated-index linearization remainder diagnostics
# ============================================================

summarize_linearization_remainder <- function(obj) {
  
  z <- obj$long
  
  out <- do.call(
    rbind,
    lapply(
      split(z, list(z$time, z$arm), drop = TRUE),
      function(zz) {
        
        x <- zz$standardized_linearization_error
        x <- x[is.finite(x)]
        ax <- abs(x)
        
        data.frame(
          time = zz$time[1],
          arm = zz$arm[1],
          n = length(x),
          median_abs_std_lin_error =
            if (length(x) > 0L) median(ax) else NA_real_,
          q90_abs_std_lin_error =
            if (length(x) > 0L) {
              as.numeric(quantile(ax, 0.90, names = FALSE))
            } else {
              NA_real_
            },
          q95_abs_std_lin_error =
            if (length(x) > 0L) {
              as.numeric(quantile(ax, 0.95, names = FALSE))
            } else {
              NA_real_
            },
          rms_std_lin_error =
            if (length(x) > 0L) {
              sqrt(mean(x^2))
            } else {
              NA_real_
            },
          stringsAsFactors = FALSE
        )
      }
    )
  )
  
  row.names(out) <- NULL
  out[order(out$time, out$arm), ]
}


# ============================================================
# Summarize all settings
# ============================================================

remainder_summary <- do.call(
  rbind,
  lapply(
    names(main_runs),
    function(nm) {
      
      z <- summarize_linearization_remainder(
        main_runs[[nm]]
      )
      
      z$setting <- nm
      z$rho <- main_runs[[nm]]$settings$rho
      z$gamma <- main_runs[[nm]]$settings$gamma
      z$nu <- main_runs[[nm]]$settings$nu
      
      z
    }
  )
)

row.names(remainder_summary) <- NULL


# ============================================================
# Final-time remainder summary
# ============================================================

remainder_final <- remainder_summary[
  remainder_summary$time == max(remainder_summary$time),
]


# ============================================================
# Save results
# ============================================================

write.csv(
  remainder_summary,
  file.path(
    root,
    "main_linearization_remainder_summary.csv"
  ),
  row.names = FALSE
)

write.csv(
  remainder_final,
  file.path(
    root,
    "main_linearization_remainder_final.csv"
  ),
  row.names = FALSE
)


# ============================================================
# Print final-time results
# ============================================================

cat("\nFinal-time linearization remainder diagnostics:\n")

print(
  remainder_final[
    ,
    c(
      "setting",
      "rho",
      "gamma",
      "arm",
      "n",
      "median_abs_std_lin_error",
      "q90_abs_std_lin_error",
      "q95_abs_std_lin_error",
      "rms_std_lin_error"
    )
  ],
  row.names = FALSE
)



remainder_tab <- remainder_final[
  ,
  c(
    "rho",
    "gamma",
    "arm",
    "median_abs_std_lin_error",
    "q90_abs_std_lin_error",
    "q95_abs_std_lin_error",
    "rms_std_lin_error"
  )
]

names(remainder_tab) <- c(
  "$\\rho$",
  "$\\gamma$",
  "Arm",
  "Median",
  "90th pct.",
  "95th pct.",
  "RMS"
)

if (requireNamespace("xtable", quietly = TRUE)) print(
  xtable::xtable(
    remainder_tab,
    digits = c(0, 2, 2, 0, 3, 3, 3, 3)
  ),
  include.rownames = FALSE,
  booktabs = TRUE,
  sanitize.text.function = identity
)

# ============================================================
# Link-function confidence interval diagnostics
# Final inference horizon
# ============================================================

make_link_diagnostic_table <- function(main_runs) {
  
  zcrit <- qnorm(0.975)
  
  results <- lapply(names(main_runs), function(nm) {
    
    obj <- main_runs[[nm]]
    
    # Final inference time
    dat <- obj$long
    tt <- max(dat$time)
    dat <- dat[dat$time == tt, , drop = FALSE]
    
    rho <- obj$settings$rho
    gamma <- obj$settings$gamma
    
    # Summarize separately for each arm
    arm_results <- lapply(split(dat, dat$arm), function(z) {
      
      # Valid inference quantities
      valid <- is.finite(z$link_error) &
        is.finite(z$link_se) &
        z$link_se > 0 &
        is.finite(z$link_z) &
        is.finite(z$oracle_z) &
        is.finite(z$standardized_linearization_error) &
        !is.na(z$link_cover)
      
      n_failed <- sum(!valid)
      
      z <- z[valid, , drop = FALSE]
      
      if (nrow(z) == 0) {
        stop("No valid replications for setting ", nm)
      }
      
      # Feasible confidence interval coverage
      cover <- abs(z$link_z) <= zcrit
      miss  <- !cover
      
      # Oracle-index confidence interval coverage
      oracle_cover <- abs(z$oracle_z) <= zcrit
      
      # Standardized generated-index linearization error
      rem <- z$standardized_linearization_error
      
      data.frame(
        rho = rho,
        gamma = gamma,
        arm = z$arm[1],
        
        n_valid = nrow(z),
        n_failed = n_failed,
        n_miss = sum(miss),
        
        feasible_coverage = mean(cover),
        oracle_coverage = mean(oracle_cover),
        
        bias = mean(z$link_error),
        mc_sd = sd(z$link_error),
        mean_se = mean(z$link_se),
        
        rem_cover = if (any(cover)) {
          median(abs(rem[cover]))
        } else {
          NA_real_
        },
        
        rem_miss = if (any(miss)) {
          median(abs(rem[miss]))
        } else {
          NA_real_
        }
      )
    })
    
    do.call(rbind, arm_results)
  })
  
  out <- do.call(rbind, results)
  
  rownames(out) <- NULL
  
  out <- out[
    order(out$rho, out$gamma, out$arm),
    ,
    drop = FALSE
  ]
  
  out
}


# ============================================================
# Run diagnostics
# ============================================================

link_diagnostics <- make_link_diagnostic_table(main_runs)

print(
  link_diagnostics,
  row.names = FALSE,
  digits = 4
)


# ============================================================
# Link coverage at points where arm i is / is not optimal
#
# Proposition 5 proves the variance lower bound for rho > 0 only where
# arm i is not optimal with probability bounded below, so we report the
# future-context coverage separately by whether arm i is optimal at
# X_{t+1}.
# ============================================================

coverage_by_optimality <- do.call(rbind, lapply(names(main_runs), function(nm) {
  z <- main_runs[[nm]]$long
  z <- z[z$time == max(z$time) & !is.na(z$link_cover), ]
  out <- aggregate(
    link_cover ~ arm + arm_optimal,
    data = z,
    FUN = function(x) c(coverage = mean(x), n = length(x))
  )
  out <- data.frame(
    setting = nm,
    rho = main_runs[[nm]]$settings$rho,
    gamma = main_runs[[nm]]$settings$gamma,
    arm = out$arm,
    arm_optimal = out$arm_optimal,
    coverage = out$link_cover[, "coverage"],
    n = out$link_cover[, "n"]
  )
  out
}))

print(coverage_by_optimality, row.names = FALSE, digits = 3)

write.csv(
  coverage_by_optimality,
  file.path(root, "main_link_coverage_by_optimality.csv"),
  row.names = FALSE
)

# ============================================================
# Save complete diagnostic results
# ============================================================

write.csv(
  link_diagnostics,
  file.path(root, "main_link_diagnostics.csv"),
  row.names = FALSE
)


# ============================================================
# Create compact table for manuscript/supplement
# ============================================================

paper_table <- data.frame(
  `$(\\rho,\\gamma)$` = sprintf(
    "$(%.1f,%.1f)$",
    link_diagnostics$rho,
    link_diagnostics$gamma
  ),
  
  Arm = link_diagnostics$arm,
  
  `Feasible cov.` = sprintf(
    "%.3f",
    link_diagnostics$feasible_coverage
  ),
  
  `Oracle cov.` = sprintf(
    "%.3f",
    link_diagnostics$oracle_coverage
  ),
  
  Bias = sprintf(
    "%.4f",
    link_diagnostics$bias
  ),
  
  `MC SD` = sprintf(
    "%.4f",
    link_diagnostics$mc_sd
  ),
  
  `Mean SE` = sprintf(
    "%.4f",
    link_diagnostics$mean_se
  ),
  
  `Rem. (cover)` = sprintf(
    "%.3f",
    link_diagnostics$rem_cover
  ),
  
  `Rem. (miss)` = sprintf(
    "%.3f",
    link_diagnostics$rem_miss
  ),
  
  check.names = FALSE
)

print(paper_table, row.names = FALSE)


# ============================================================
# Export LaTeX table
# ============================================================

if (requireNamespace("knitr", quietly = TRUE)) {
  
  latex_table <- knitr::kable(
    paper_table,
    format = "latex",
    booktabs = TRUE,
    escape = FALSE,
    row.names = FALSE,
    caption = paste(
      "Finite-sample diagnostics for nominal 95\\%",
      "link-function confidence intervals at the final",
      sprintf("inference horizon, based on %d Monte Carlo replications.", length(raw)),
      "Oracle coverage is computed using the true index",
      "in both the KRR estimator and its variance estimator.",
      "Bias, MC SD, and Mean SE refer to the feasible estimator.",
      "Rem. (cover) and Rem. (miss) denote the median absolute",
      "standardized generated-index linearization errors",
      "among covering and missed intervals, respectively."
    ),
    label = "link_inference_diagnostics"
  )
  
  cat(latex_table)
  
  writeLines(
    latex_table,
    file.path(root, "main_link_diagnostics.tex")
  )
  
}





