# ============================================================
# General diagnostic plots for K-SIEGE simulations
# ============================================================
#
# This file contains general-purpose plotting functions for
# inspecting the Monte Carlo simulation results. These plots are
# useful for simulation diagnostics but are not required to
# reproduce the figures reported in the main paper.
#
# The publication figures used in the paper and Appendix are
# generated separately in:
#
#   make_simulation_figures.R
#
# Each figure produced here is saved as a separate PDF.
# ============================================================

arm_lty <- function(L) seq_len(L)

plot_regret <- function(obj, file) {
  z <- obj$regret_summary
  grDevices::pdf(file, width = 6, height = 4.5)
  plot(z$time, z$median_avg_regret, type = "n", xlab = "Time", ylab = "Average regret")
  polygon(c(z$time, rev(z$time)), c(z$q25_avg_regret, rev(z$q75_avg_regret)), border = NA)
  lines(z$time, z$median_avg_regret, lwd = 2)
  grDevices::dev.off()
}

plot_metric_by_arm <- function(obj, y, file, ylab, nominal = NULL, ylim = NULL) {
  z <- obj$summary; arms <- sort(unique(z$arm)); lt <- arm_lty(length(arms))
  if (is.null(ylim)) ylim <- range(z[[y]], finite = TRUE)
  grDevices::pdf(file, width = 6, height = 4.5)
  plot(range(z$time), ylim, type = "n", xlab = "Time", ylab = ylab)
  if (!is.null(nominal)) abline(h = nominal, lty = 3)
  for (k in seq_along(arms)) {
    zz <- z[z$arm == arms[k], ]
    lines(zz$time, zz[[y]], type = "b", pch = k, lty = lt[k], lwd = 1.5)
  }
  legend("topright", legend = paste("Arm", arms), lty = lt, pch = seq_along(arms), bty = "n")
  grDevices::dev.off()
}

plot_coverage <- function(obj, type = c("link", "index"), file) {
  type <- match.arg(type); z <- obj$summary; arms <- sort(unique(z$arm)); lt <- arm_lty(length(arms))
  yy <- paste0(type, "_coverage"); lo <- paste0(type, "_cover_lo"); hi <- paste0(type, "_cover_hi")
  grDevices::pdf(file, width = 6, height = 4.5)
  plot(range(z$time), c(0, 1), type = "n", xlab = "Time", ylab = "Empirical coverage")
  abline(h = obj$settings$level, lty = 3)
  for (k in seq_along(arms)) {
    zz <- z[z$arm == arms[k], ]
    arrows(zz$time, zz[[lo]], zz$time, zz[[hi]], angle = 90, code = 3, length = .03)
    lines(zz$time, zz[[yy]], type = "b", pch = k, lty = lt[k], lwd = 1.5)
  }
  legend("bottomright", legend = paste("Arm", arms), lty = lt, pch = seq_along(arms), bty = "n")
  grDevices::dev.off()
}

# Separate QQ files by arm avoids multi-panel figures.
plot_link_z_qq_arm <- function(obj, arm_id, file, time = max(obj$long$time)) {
  z <- obj$long$link_z[obj$long$time == time & obj$long$arm == arm_id]
  z <- z[is.finite(z)]
  grDevices::pdf(file, width = 5, height = 5)
  stats::qqnorm(z, main = sprintf("Link Z: arm %d, t = %d", arm_id, time), xlab = "Normal quantiles", ylab = "Observed quantiles")
  stats::qqline(z)
  grDevices::dev.off()
}

plot_index_wald_qq_arm <- function(obj, arm_id, file, time = max(obj$long$time)) {
  z <- obj$long$index_wald[obj$long$time == time & obj$long$arm == arm_id]
  z <- sort(z[is.finite(z)]); n <- length(z); df <- obj$settings$d - 1
  theo <- stats::qchisq(stats::ppoints(n), df = df)
  grDevices::pdf(file, width = 5, height = 5)
  plot(theo, z, xlab = sprintf("Chi-square(%d) quantiles", df), ylab = "Observed Wald quantiles",
       main = sprintf("Index Wald: arm %d, t = %d", arm_id, time))
  abline(0, 1, lty = 2)
  grDevices::dev.off()
}

make_all_plots <- function(obj, output_dir) {
  dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  plot_regret(obj, file.path(output_dir, "regret_average.pdf"))
  plot_metric_by_arm(obj, "median_angle_error", file.path(output_dir, "index_angle_error.pdf"), "Median angular error (degrees)")
  plot_metric_by_arm(obj, "rmse_beta", file.path(output_dir, "index_rmse.pdf"), "Index RMSE")
  plot_coverage(obj, "index", file.path(output_dir, "index_coverage.pdf"))
  plot_coverage(obj, "link", file.path(output_dir, "link_coverage.pdf"))
  plot_metric_by_arm(obj, "link_rmse", file.path(output_dir, "link_rmse.pdf"), "Future-context RMSE")
  plot_metric_by_arm(obj, "mean_ci_length", file.path(output_dir, "link_ci_length.pdf"), "Mean CI length")
  plot_metric_by_arm(obj, "mean_effective_n", file.path(output_dir, "effective_sample_size.pdf"), "Mean effective sample size")
  plot_metric_by_arm(obj, "sd_link_z", file.path(output_dir, "link_z_sd.pdf"), "SD of link Z", nominal = 1)
  for (i in seq_len(obj$settings$L)) {
    plot_link_z_qq_arm(obj, i, file.path(output_dir, sprintf("link_z_qq_arm%d.pdf", i)))
    plot_index_wald_qq_arm(obj, i, file.path(output_dir, sprintf("index_wald_qq_arm%d.pdf", i)))
  }
  invisible(output_dir)
}

combine_sensitivity_summary <- function(objects, parameter) {
  stopifnot(parameter %in% c("rho", "gamma", "nu"))
  out <- lapply(objects, function(obj) {
    z <- obj$summary
    z$rho <- obj$settings$rho; z$gamma <- obj$settings$gamma; z$nu <- obj$settings$nu
    z
  })
  do.call(rbind, out)
}

plot_sensitivity_final <- function(objects, parameter = c("rho", "gamma", "nu"), metric,
                                   file, ylab, nominal = NULL) {
  parameter <- match.arg(parameter)
  z <- combine_sensitivity_summary(objects, parameter)
  z <- z[z$time == max(z$time), ]
  vals <- sort(unique(z[[parameter]])); arms <- sort(unique(z$arm)); lt <- arm_lty(length(arms))
  grDevices::pdf(file, width = 6, height = 4.5)
  plot(range(vals), range(z[[metric]], finite = TRUE), type = "n", xlab = parameter, ylab = ylab)
  if (!is.null(nominal)) abline(h = nominal, lty = 3)
  for (k in seq_along(arms)) {
    zz <- z[z$arm == arms[k], ]; zz <- zz[order(zz[[parameter]]), ]
    lines(zz[[parameter]], zz[[metric]], type = "b", pch = k, lty = lt[k], lwd = 1.5)
  }
  legend("topright", legend = paste("Arm", arms), lty = lt, pch = seq_along(arms), bty = "n")
  grDevices::dev.off()
}

make_sensitivity_plots <- function(objects, parameter = c("rho", "gamma", "nu"), output_dir) {
  parameter <- match.arg(parameter); dir.create(output_dir, recursive = TRUE, showWarnings = FALSE)
  plot_sensitivity_final(objects, parameter, "link_coverage", file.path(output_dir, "link_coverage_final.pdf"), "Final-time link coverage", .95)
  plot_sensitivity_final(objects, parameter, "sd_link_z", file.path(output_dir, "link_z_sd_final.pdf"), "Final-time SD of link Z", 1)
  plot_sensitivity_final(objects, parameter, "link_rmse", file.path(output_dir, "link_rmse_final.pdf"), "Final-time future-context RMSE")
  plot_sensitivity_final(objects, parameter, "mean_ci_length", file.path(output_dir, "link_ci_length_final.pdf"), "Final-time mean CI length")
  plot_sensitivity_final(objects, parameter, "index_coverage", file.path(output_dir, "index_coverage_final.pdf"), "Final-time index coverage", .95)
  plot_sensitivity_final(objects, parameter, "rmse_beta", file.path(output_dir, "index_rmse_final.pdf"), "Final-time index RMSE")
  plot_sensitivity_final(objects, parameter, "mean_effective_n", file.path(output_dir, "effective_n_final.pdf"), "Final-time effective sample size")
  invisible(output_dir)
}
