# ============================================================
# K-SIEGE: correlated Gaussian robustness figures (ggplot2)
# Matches theme, facets, ribbons, point/line sizes and PDF dimensions
# of main_simulation_figures(1).R.
# Run from the project root after combine_correlated_simulations.R.
# ============================================================

library(ggplot2)

out_dir <- "robustness_code/simulation_output"
fig_root <- file.path(out_dir, "correlated_gaussian_figures")
dir.create(fig_root, recursive = TRUE, showWarnings = FALSE)

correlated <- readRDS(file.path(out_dir, "correlated_gaussian_all.rds"))

# Optional matched isotropic setting; adjust this path if needed.
iso_path <- "simulation_output/main_simulation_all.rds"
isotropic <- NULL
if (file.exists(iso_path)) {
  main_runs <- readRDS(iso_path)
  isotropic <- main_runs[["rho030_gam070"]]
  if (is.null(isotropic)) warning("Matching isotropic setting not found; plotting correlated only.")
}

runs <- list("Correlated" = correlated)
if (!is.null(isotropic)) runs <- list("Isotropic" = isotropic,
                                     "Correlated" = correlated)
design_levels <- names(runs)

# Identical to the original publication-ready theme.
theme_ksiege <- function(base_size = 11) {
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(linewidth = 0.25, colour = "grey90"),
      panel.border = element_rect(linewidth = 0.5, colour = "black"),
      strip.background = element_blank(),
      strip.text = element_text(face = "bold", size = base_size),
      axis.title = element_text(size = base_size),
      axis.text = element_text(size = base_size - 1),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.key.width = grid::unit(1.5, "cm"),
      plot.margin = margin(5.5, 8, 5.5, 5.5)
    )
}

save_plot <- function(p, filename) {
  ggplot2::ggsave(
    filename = file.path(fig_root, filename),
    plot = p,
    device = "pdf",  # change to grDevices::cairo_pdf if supported on your system
    width = 6.5, height = 3.6, units = "in", useDingbats = FALSE
  )
  message("Saved: ", filename)
}

bind_run_data <- function(component) {
  out <- do.call(rbind, lapply(seq_along(runs), function(j) {
    x <- runs[[j]][[component]]
    if (is.null(x)) stop("Missing component: ", component, " in ", design_levels[j])
    x$design <- design_levels[j]
    x
  }))
  out$design <- factor(out$design, levels = design_levels)
  if ("arm" %in% names(out)) {
    out$arm_label <- factor(out$arm, levels = c(1, 2), labels = c("Arm 1", "Arm 2"))
  }
  rownames(out) <- NULL
  out
}

s <- bind_run_data("summary")
reg <- bind_run_data("regret_summary")

# ------------------------------------------------------------
# Index angular error: median and interquartile ribbon, as in
# plot_index_angle_gg() in the original main simulation script.
# ------------------------------------------------------------
angle_one <- function(obj, label) {
  x <- obj$long
  x <- x[is.finite(x$angle_error), c("time", "arm", "angle_error"), drop = FALSE]
  if (!nrow(x)) stop("No finite angle_error observations for ", label)
  med <- aggregate(angle_error ~ time + arm, x, median)
  q25 <- aggregate(angle_error ~ time + arm, x,
                   function(v) unname(quantile(v, 0.25)))
  q75 <- aggregate(angle_error ~ time + arm, x,
                   function(v) unname(quantile(v, 0.75)))
  names(med)[3] <- "median"
  names(q25)[3] <- "q25"
  names(q75)[3] <- "q75"
  y <- merge(merge(med, q25, by = c("time", "arm")), q75, by = c("time", "arm"))
  y$design <- label
  y
}
angle_data <- do.call(rbind, Map(angle_one, runs, design_levels))
angle_data$design <- factor(angle_data$design, levels = design_levels)
angle_data$arm_label <- factor(angle_data$arm, levels = c(1, 2), labels = c("Arm 1", "Arm 2"))

p_index_angle <- ggplot(angle_data, aes(x = time, y = median, group = design,
                                        colour = design, linetype = design, fill = design)) +
  geom_ribbon(aes(ymin = q25, ymax = q75), alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
  facet_wrap(~ arm_label, nrow = 1) +
  labs(x = "Time", y = "Angular error (degrees)") + theme_ksiege()
save_plot(p_index_angle, "index_angle.pdf")

# ------------------------------------------------------------
# Coverage plots: nominal reference + Wilson confidence bars,
# matching the original plot_index_coverage_gg() styling.
# ------------------------------------------------------------
plot_coverage <- function(y, lo, hi, ylabel, filename) {
  stopifnot(all(c(y, lo, hi) %in% names(s)))
  z <- s
  z$metric <- z[[y]]
  z$lower <- z[[lo]]
  z$upper <- z[[hi]]
  p <- ggplot(z, aes(x = time, y = metric, group = design,
                     colour = design, linetype = design)) +
    geom_hline(yintercept = 0.95, linewidth = 0.55,
               linetype = "dotted", colour = "black") +
    geom_errorbar(aes(ymin = lower, ymax = upper), width = 8,
                  linewidth = 0.30, alpha = 0.60) +
    geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    facet_wrap(~ arm_label, nrow = 1) +
    coord_cartesian(ylim = c(min(0.85, floor(20 * min(z$lower, na.rm = TRUE)) / 20), 1.00)) +
    scale_y_continuous(breaks = seq(0, 1.00, by = 0.05)) +
    labs(x = "Time", y = ylabel) + theme_ksiege()
  save_plot(p, filename)
}
plot_coverage("index_coverage", "index_cover_lo", "index_cover_hi",
              "Empirical coverage", "index_coverage.pdf")
plot_coverage("link_coverage", "link_cover_lo", "link_cover_hi",
              "Empirical coverage", "link_coverage.pdf")

# ------------------------------------------------------------
# Remaining metric plots: same two-arm faceting, line and point
# sizes, legend placement and theme as original figures.
# ------------------------------------------------------------
plot_metric <- function(column, ylabel, filename, reference = NULL) {
  if (!column %in% names(s)) stop("Column not found in summary: ", column)
  z <- s
  z$metric <- z[[column]]
  p <- ggplot(z, aes(x = time, y = metric, group = design,
                     colour = design, linetype = design))
  if (!is.null(reference)) {
    p <- p + geom_hline(yintercept = reference, linewidth = 0.55,
                        linetype = "dotted", colour = "black")
  }
  p <- p + geom_line(linewidth = 0.8) + geom_point(size = 1.5) +
    facet_wrap(~ arm_label, nrow = 1) +
    labs(x = "Time", y = ylabel) + theme_ksiege()
  save_plot(p, filename)
}
plot_metric("rmse_beta", "Index RMSE", "index_rmse.pdf")
plot_metric("link_rmse", "Link RMSE", "link_rmse.pdf")
plot_metric("mean_effective_n", "Effective sample size", "effective_sample_size.pdf")
plot_metric("mean_ci_length", "Mean link CI length", "link_ci_length.pdf")
plot_metric("sd_link_z", "SD of link Z", "link_z_sd.pdf", reference = 1)

# ------------------------------------------------------------
# Average regret: median with interquartile ribbon, same visual
# conventions as the original main simulation regret figure.
# ------------------------------------------------------------
needed <- c("time", "median_avg_regret", "q25_avg_regret", "q75_avg_regret")
if (!all(needed %in% names(reg))) stop("Unexpected regret_summary columns: ",
                                      paste(setdiff(needed, names(reg)), collapse = ", "))
p_regret <- ggplot(reg, aes(x = time, y = median_avg_regret, group = design,
                            colour = design, linetype = design, fill = design)) +
  geom_ribbon(aes(ymin = q25_avg_regret, ymax = q75_avg_regret),
              alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  labs(x = "Time", y = "Average cumulative regret") + theme_ksiege()
save_plot(p_regret, "average_regret.pdf")

# ------------------------------------------------------------
# QQ plots: original two-arm faceting, point size and dashed 45
# degree line. One file per design to preserve original format.
# ------------------------------------------------------------
prepare_qq <- function(obj, kind) {
  z <- obj$long
  z <- z[z$time == max(z$time) & is.finite(z[[kind]]), , drop = FALSE]
  zz <- do.call(rbind, lapply(sort(unique(z$arm)), function(a) {
    observed <- sort(z[z$arm == a, kind])
    n <- length(observed)
    theoretical <- if (kind == "link_z") qnorm(ppoints(n)) else
      qchisq(ppoints(n), df = obj$settings$d - 1)
    data.frame(theoretical = theoretical, observed = observed, arm = a)
  }))
  zz$arm_label <- factor(zz$arm, levels = c(1, 2), labels = c("Arm 1", "Arm 2"))
  zz
}

plot_qq <- function(obj, kind) {
  z <- prepare_qq(obj, kind)
  p <- ggplot(z, aes(x = theoretical, y = observed)) +
    geom_abline(intercept = 0, slope = 1, linetype = "dashed", linewidth = 0.6) +
    geom_point(size = 1.25, alpha = 0.70) +
    facet_wrap(~ arm_label, nrow = 1, scales = "free") + theme_ksiege() +
    theme(legend.position = "none")
  if (kind == "link_z") {
    p + labs(x = "Theoretical standard-normal quantiles", y = "Empirical quantiles")
  } else {
    p + labs(x = expression("Theoretical " * chi^2[d-1] * " quantiles"),
             y = "Empirical Wald-statistic quantiles")
  }
}
for (label in design_levels) {
  suffix <- if (label == "Isotropic") "isotropic" else "correlated"
  save_plot(plot_qq(runs[[label]], "index_wald"), paste0("index_wald_qq_", suffix, ".pdf"))
  save_plot(plot_qq(runs[[label]], "link_z"), paste0("link_z_qq_", suffix, ".pdf"))
}

message("All figures saved under: ", fig_root)



needed <- c("time", "median_avg_regret", "q25_avg_regret", "q75_avg_regret")
if (!all(needed %in% names(reg))) stop("Unexpected regret_summary columns: ",
                                       paste(setdiff(needed, names(reg)), collapse = ", "))

p_regret <- ggplot(reg, aes(x = time, y = median_avg_regret, group = design,
                            colour = design, linetype = design, fill = design)) +
  geom_ribbon(aes(ymin = q25_avg_regret, ymax = q75_avg_regret),
              alpha = 0.12, colour = NA) +
  geom_line(linewidth = 0.8) +
  labs(x = "Time", y = "Post-initialization average regret") +
  theme_ksiege()

save_plot(p_regret, "average_regret_post.pdf")
