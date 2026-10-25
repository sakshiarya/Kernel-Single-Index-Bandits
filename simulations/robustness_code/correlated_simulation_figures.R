# ============================================================
# Correlated-Gaussian K-SIEGE figures
# Reuses the same aggregation and paper-style plotting conventions
# as main_simulation_figures.R, without its hard-coded tuning panels.
# Run from the project root after combine_correlated_simulations.R.
# ============================================================

if (!requireNamespace("ggplot2", quietly = TRUE)) stop("Install ggplot2 first.")
library(ggplot2)

out_dir <- "robustness_code/simulation_output"
fig_dir <- file.path(out_dir, "correlated_gaussian_figures")
dir.create(fig_dir, recursive = TRUE, showWarnings = FALSE)

obj <- readRDS(file.path(out_dir, "correlated_gaussian_all.rds"))

# Optional: overlay the matching isotropic run if already combined.
iso_file <- "simulation_output/main_simulation_all.rds"
iso <- NULL
if (file.exists(iso_file)) {
  main_runs <- readRDS(iso_file)
  iso <- main_runs[["rho030_nu050"]]
  if (is.null(iso)) warning("Isotropic rho030_nu050 setting missing; drawing correlated-only figures.")
} else {
  message("No isotropic combined RDS found; drawing correlated-only figures.")
}

# Same theme, PDF dimensions, and nominal coverage reference as the
# original publication-ready main_simulation_figures.R.
theme_ksiege <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(panel.grid.minor = element_blank(),
          panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
          panel.border = element_rect(linewidth = 0.5, colour = "black"),
          strip.background = element_blank(),
          strip.text = element_text(face = "bold", size = base_size),
          axis.title = element_text(size = base_size),
          axis.text = element_text(size = base_size - 1),
          legend.position = "bottom", legend.title = element_blank(),
          legend.key.width = grid::unit(1.5, "cm"),
          plot.margin = margin(5.5, 8, 5.5, 5.5))
}

runs <- list("Correlated Gaussian" = obj)
if (!is.null(iso)) runs <- c(list("Isotropic Gaussian" = iso), runs)
labels <- names(runs)

get_summary <- function(which = c("summary", "regret_summary")) {
  which <- match.arg(which)
  z <- do.call(rbind, lapply(seq_along(runs), function(i) {
    a <- runs[[i]][[which]]
    a$design <- labels[i]
    a
  }))
  z$design <- factor(z$design, levels = labels)
  if ("arm" %in% names(z))
    z$arm_label <- factor(z$arm, levels = c(1, 2), labels = c("Arm 1", "Arm 2"))
  rownames(z) <- NULL
  z
}

s <- get_summary("summary")
r <- get_summary("regret_summary")

save_plot <- function(p, filename) {
  
  outfile <- file.path(fig_dir, filename)
  
  grDevices::pdf(
    file = outfile,
    width = 6.5,
    height = 3.6,
    useDingbats = FALSE
  )
  
  print(p)
  
  grDevices::dev.off()
  
  cat("Saved:", outfile, "\n")
}

metric_plot <- function(metric, ylab, filename, nominal = NULL,
                        lower = NULL, upper = NULL) {
  p <- ggplot(s, aes(x = time, y = .data[[metric]], colour = design,
                     linetype = design, group = design))
  if (!is.null(nominal))
    p <- p + geom_hline(yintercept = nominal, linewidth = 0.55,
                        linetype = "dotted", colour = "black")
  if (!is.null(lower) && !is.null(upper))
    p <- p + geom_errorbar(aes(ymin = .data[[lower]], ymax = .data[[upper]]),
                           width = 8, linewidth = 0.30, alpha = 0.60)
  p <- p + geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    facet_wrap(~ arm_label, nrow = 1) + labs(x = "Time", y = ylab) + theme_ksiege()
  save_plot(p, filename)
}

metric_plot("median_angle_error", "Median angular error (degrees)", "index_angle.pdf")
metric_plot("rmse_beta", "Index RMSE", "index_rmse.pdf")
metric_plot("index_coverage", "Empirical index coverage", "index_coverage.pdf",
            nominal = obj$settings$level, lower = "index_cover_lo", upper = "index_cover_hi")
metric_plot("link_rmse", "Future-context RMSE", "link_rmse.pdf")
metric_plot("link_coverage", "Empirical link coverage", "link_coverage.pdf",
            nominal = obj$settings$level, lower = "link_cover_lo", upper = "link_cover_hi")
metric_plot("mean_effective_n", "Mean effective sample size", "effective_sample_size.pdf")
metric_plot("mean_ci_length", "Mean link CI length", "link_ci_length.pdf")
metric_plot("sd_link_z", "SD of link Z", "link_z_sd.pdf", nominal = 1)

p_regret <- ggplot(r, aes(x = time, y = median_avg_regret, colour = design,
                         linetype = design, fill = design, group = design)) +
  geom_ribbon(aes(ymin = q25_avg_regret, ymax = q75_avg_regret),
              alpha = 0.10, colour = NA) +
  geom_line(linewidth = 0.8) +
  labs(x = "Time", y = "Average cumulative regret") + theme_ksiege()
save_plot(p_regret, "average_regret.pdf")

# Final-time QQ plots (one arm per file), same reference distributions
# as the original base-R simulation plotting helpers.
for (a in seq_len(obj$settings$L)) {
  for (kind in c("link_z", "index_wald")) {
    p <- ggplot()
    for (i in seq_along(runs)) {
      zz <- runs[[i]]$long
      tt <- max(zz$time)
      x <- zz[zz$time == tt & zz$arm == a, kind]
      x <- sort(x[is.finite(x)])
      if (!length(x)) next
      theory <- if (kind == "link_z") qnorm(ppoints(length(x))) else
        qchisq(ppoints(length(x)), df = runs[[i]]$settings$d - 1)
      dat <- data.frame(theoretical = theory, observed = x, design = labels[i])
      p <- p + geom_point(data = dat, aes(x = theoretical, y = observed,
                                          colour = design), size = 0.8, alpha = 0.6)
    }
    p <- p + geom_abline(intercept = 0, slope = 1, linetype = "dashed") +
      labs(x = if (kind == "link_z") "Normal quantiles" else "Chi-square quantiles",
           y = "Observed quantiles", title = sprintf("%s: Arm %d", kind, a)) + theme_ksiege()
    save_plot(p, sprintf("%s_qq_arm%d.pdf", kind, a))
  }
}

cat("Saved figures to:", fig_dir, "\n")
if (!is.null(iso)) cat("Plots compare correlated and isotropic Gaussian runs.\n")
