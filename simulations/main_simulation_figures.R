# ============================================================
# Publication-ready K-SIEGE simulation figures
# Run from the project root. Requires ggplot2 and dplyr.
# ============================================================

library(ggplot2)

# The link-function figure rebuilds the reward model from the saved settings.
source("helper_functions.R")
source("simulation_functions.R")

# ============================================================
# Load simulation results
# ============================================================

root <- "simulation_output"

main_runs <- readRDS(
  file.path(
    root,
    "main_simulation_all.rds"
  )
)

fig_root <- file.path(
  root,
  "main_figures_ggplot"
)

dir.create(
  fig_root,
  recursive = TRUE,
  showWarnings = FALSE
)


# ============================================================
# Common paper theme
# ============================================================

theme_ksiege <- function(base_size = 11) {
  
  theme_bw(base_size = base_size) +
    theme(
      panel.grid.minor = element_blank(),
      panel.grid.major = element_line(
        linewidth = 0.25,
        colour = "grey90"
      ),
      panel.border = element_rect(
        linewidth = 0.5,
        colour = "black"
      ),
      strip.background = element_blank(),
      strip.text = element_text(
        face = "bold",
        size = base_size
      ),
      axis.title = element_text(
        size = base_size
      ),
      axis.text = element_text(
        size = base_size - 1
      ),
      legend.position = "bottom",
      legend.title = element_blank(),
      legend.key.width = grid::unit(
        1.5,
        "cm"
      ),
      plot.margin = margin(
        5.5,
        8,
        5.5,
        5.5
      )
    )
}


# ============================================================
# Prepare exploration-comparison summary data
# ============================================================

prepare_exploration_data <- function(...) {
  
  z <- do.call(rbind, lapply(list(...), function(obj) {
    zz <- obj$summary
    zz$rho <- obj$settings$rho
    zz
  }))
  
  z$rho_label <- factor(
    sprintf(
      "rho == %.2f",
      z$rho
    ),
    levels = sprintf("rho == %.2f", sort(unique(z$rho)))
  )
  
  z$arm_label <- factor(
    z$arm,
    levels = c(1, 2),
    labels = c(
      "Arm 1",
      "Arm 2"
    )
  )
  
  z <- z[
    order(
      z$rho,
      z$arm,
      z$time
    ),
  ]
  
  row.names(z) <- NULL
  
  z
}


# ============================================================
# Prepare angular-error data
# ============================================================

prepare_angle_data <- function(...) {
  
  get_one <- function(obj) {
    
    z <- obj$long
    
    # Keep finite angular errors only.
    z <- z[
      is.finite(z$angle_error),
      ,
      drop = FALSE
    ]
    
    
    # --------------------------------------------------------
    # Median
    # --------------------------------------------------------
    
    med <- aggregate(
      angle_error ~ time + arm,
      data = z,
      FUN = median
    )
    
    names(med)[3] <- "median"
    
    
    # --------------------------------------------------------
    # 25th percentile
    # --------------------------------------------------------
    
    q25 <- aggregate(
      angle_error ~ time + arm,
      data = z,
      FUN = function(x) {
        as.numeric(
          quantile(
            x,
            probs = 0.25,
            names = FALSE
          )
        )
      }
    )
    
    names(q25)[3] <- "q25"
    
    
    # --------------------------------------------------------
    # 75th percentile
    # --------------------------------------------------------
    
    q75 <- aggregate(
      angle_error ~ time + arm,
      data = z,
      FUN = function(x) {
        as.numeric(
          quantile(
            x,
            probs = 0.75,
            names = FALSE
          )
        )
      }
    )
    
    names(q75)[3] <- "q75"
    
    
    # --------------------------------------------------------
    # Combine summaries
    # --------------------------------------------------------
    
    out <- merge(
      med,
      q25,
      by = c(
        "time",
        "arm"
      )
    )
    
    out <- merge(
      out,
      q75,
      by = c(
        "time",
        "arm"
      )
    )
    
    out$rho <- obj$settings$rho
    
    out
  }
  
  
  z <- do.call(rbind, lapply(list(...), get_one))
  
  
  z$rho_label <- factor(
    sprintf(
      "rho == %.2f",
      z$rho
    ),
    levels = sprintf("rho == %.2f", sort(unique(z$rho)))
  )
  
  
  z$arm_label <- factor(
    z$arm,
    levels = c(1, 2),
    labels = c(
      "Arm 1",
      "Arm 2"
    )
  )
  
  
  z <- z[
    order(
      z$rho,
      z$arm,
      z$time
    ),
  ]
  
  row.names(z) <- NULL
  
  z
}


# ============================================================
# Figure 1: Index angular error
# ============================================================

plot_index_angle_gg <- function(...) {
  
  z <- prepare_angle_data(...)
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = median,
      group = rho_label,
      colour = rho_label,
      linetype = rho_label,
      fill = rho_label
    )
  ) +
    
    # Interquartile range across Monte Carlo replications.
    geom_ribbon(
      aes(
        ymin = q25,
        ymax = q75
      ),
      alpha = 0.12,
      colour = NA
    ) +
    
    # Median angular error.
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 1.5
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1
    ) +
    
    scale_colour_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_fill_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_linetype_discrete(
      labels = scales::label_parse()
    ) +
    
    labs(
      x = "Time",
      y = "Angular error (degrees)"
    ) +
    
    theme_ksiege()
}


# ============================================================
# Figure 2: Index Wald coverage
# ============================================================

plot_index_coverage_gg <- function(...) {
  
  z <- prepare_exploration_data(...)
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = index_coverage,
      group = rho_label,
      colour = rho_label,
      linetype = rho_label
    )
  ) +
    
    # Nominal 95% coverage.
    geom_hline(
      yintercept = 0.95,
      linewidth = 0.55,
      linetype = "dotted",
      colour = "black"
    ) +
    
    # Monte Carlo Wilson intervals for empirical coverage.
    geom_errorbar(
      aes(
        ymin = index_cover_lo,
        ymax = index_cover_hi
      ),
      width = 8,
      linewidth = 0.30,
      alpha = 0.60
    ) +
    
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 1.5
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1
    ) +
    
    scale_colour_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_linetype_discrete(
      labels = scales::label_parse()
    ) +
    
    coord_cartesian(
      ylim = c(
        min(0.85, floor(20 * min(z$index_cover_lo, na.rm = TRUE)) / 20),
        1.00
      )
    ) +
    scale_y_continuous(
      breaks = seq(0, 1, by = 0.05)
    ) +
    
    labs(
      x = "Time",
      y = "Empirical coverage"
    ) +
    
    theme_ksiege()
}


# ============================================================
# Create figures
# ============================================================

p_index_angle <- plot_index_angle_gg(
  main_runs[["rho000_gam070"]],
  main_runs[["rho020_gam070"]],
  main_runs[["rho030_gam070"]]
)

p_index_coverage <- plot_index_coverage_gg(
  main_runs[["rho000_gam070"]],
  main_runs[["rho020_gam070"]],
  main_runs[["rho030_gam070"]]
)


# ============================================================
# Save figures separately
# ============================================================

ggsave(
  filename = file.path(
    fig_root,
    "index_angle_exploration.pdf"
  ),
  plot = p_index_angle,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)


ggsave(
  filename = file.path(
    fig_root,
    "index_coverage_exploration.pdf"
  ),
  plot = p_index_coverage,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)


# ============================================================
# Link-function figures:
# regularization comparison
#
# rho = 0.30 fixed
# gamma = 0.40 (below the range of Proposition 5) versus 0.70
# ============================================================


prepare_regularization_data <- function(...) {
  
  get_one <- function(obj) {
    
    z <- obj$summary
    
    z$gamma <- obj$settings$gamma
    
    z
  }
  
  
  z <- do.call(rbind, lapply(list(...), get_one))
  
  
  z$gamma_label <- factor(
    sprintf("gamma == %.2f", z$gamma),
    levels = sprintf("gamma == %.2f", sort(unique(z$gamma)))
  )
  
  
  z$arm_label <- factor(
    z$arm,
    levels = c(1, 2),
    labels = c(
      "Arm 1",
      "Arm 2"
    )
  )
  
  
  z <- z[
    order(
      z$gamma,
      z$arm,
      z$time
    ),
  ]
  
  row.names(z) <- NULL
  
  z
}


# ============================================================
# Link RMSE
# ============================================================

plot_link_rmse_gg <- function(...) {
  
  z <- prepare_regularization_data(...)
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = link_rmse,
      group = gamma_label,
      colour = gamma_label,
      linetype = gamma_label
    )
  ) +
    
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 1.5
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1
    ) +
    
    scale_colour_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_linetype_discrete(
      labels = scales::label_parse()
    ) +
    
    labs(
      x = "Time",
      y = "Future-context RMSE",
      colour = NULL,
      linetype = NULL
    ) +
    
    theme_ksiege()
}


# ============================================================
# Link coverage
# ============================================================

plot_link_coverage_gg <- function(...) {
  
  z <- prepare_regularization_data(...)
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = link_coverage,
      group = gamma_label,
      colour = gamma_label,
      linetype = gamma_label
    )
  ) +
    
    geom_hline(
      yintercept = 0.95,
      linetype = "dotted",
      linewidth = 0.55
    ) +
    
    geom_errorbar(
      aes(
        ymin = link_cover_lo,
        ymax = link_cover_hi
      ),
      width = 8,
      linewidth = 0.30,
      alpha = 0.60
    ) +
    
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 1.5
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1
    ) +
    
    scale_colour_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_linetype_discrete(
      labels = scales::label_parse()
    ) +
    
    coord_cartesian(
      ylim = c(
        min(0.75, floor(20 * min(z$link_cover_lo, na.rm = TRUE)) / 20),
        1.00
      )
    ) +
    
    labs(
      x = "Time",
      y = "Empirical coverage",
      colour = NULL,
      linetype = NULL
    ) +
    
    theme_ksiege()
}


# ============================================================
# Create figures
# ============================================================

p_link_rmse <- plot_link_rmse_gg(
  main_runs[["rho030_gam040"]],
  main_runs[["rho030_gam070"]]
)


p_link_coverage <- plot_link_coverage_gg(
  main_runs[["rho030_gam040"]],
  main_runs[["rho030_gam070"]]
)


# ============================================================
# Save separately
# ============================================================

ggsave(
  filename = file.path(
    fig_root,
    "link_rmse_regularization.pdf"
  ),
  plot = p_link_rmse,
  device = "pdf",
  width = 6.5,
  height = 3.6,
  units = "in"
)


ggsave(
  filename = file.path(
    fig_root,
    "link_coverage_regularization.pdf"
  ),
  plot = p_link_coverage,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)



####################################################################################################
#################################### Plots for the Appendix ########################################
# ============================================================
# Prepare effective-sample-size data
# ============================================================

prepare_ess_data <- function(...) {
  
  get_one <- function(obj) {
    
    z <- obj$long
    
    z <- z[
      is.finite(z$effective_n),
      ,
      drop = FALSE
    ]
    
    
    # Median
    med <- aggregate(
      effective_n ~ time + arm,
      data = z,
      FUN = median
    )
    
    names(med)[3] <- "median"
    
    
    # 25th percentile
    q25 <- aggregate(
      effective_n ~ time + arm,
      data = z,
      FUN = function(x) {
        as.numeric(
          quantile(
            x,
            probs = 0.25,
            names = FALSE
          )
        )
      }
    )
    
    names(q25)[3] <- "q25"
    
    
    # 75th percentile
    q75 <- aggregate(
      effective_n ~ time + arm,
      data = z,
      FUN = function(x) {
        as.numeric(
          quantile(
            x,
            probs = 0.75,
            names = FALSE
          )
        )
      }
    )
    
    names(q75)[3] <- "q75"
    
    
    # Combine
    out <- merge(
      med,
      q25,
      by = c("time", "arm")
    )
    
    out <- merge(
      out,
      q75,
      by = c("time", "arm")
    )
    
    out$rho <- obj$settings$rho
    
    out
  }
  
  
  z <- do.call(rbind, lapply(list(...), get_one))
  
  
  z$rho_label <- factor(
    sprintf(
      "rho == %.2f",
      z$rho
    ),
    levels = sprintf("rho == %.2f", sort(unique(z$rho)))
  )
  
  
  z$arm_label <- factor(
    z$arm,
    levels = c(1, 2),
    labels = c(
      "Arm 1",
      "Arm 2"
    )
  )
  
  
  z <- z[
    order(
      z$rho,
      z$arm,
      z$time
    ),
  ]
  
  row.names(z) <- NULL
  
  z
}


# ============================================================
# Effective-sample-size figure
# ============================================================

plot_ess_gg <- function(...) {
  
  z <- prepare_ess_data(...)
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = median,
      group = rho_label,
      colour = rho_label,
      linetype = rho_label,
      fill = rho_label
    )
  ) +
    
    geom_ribbon(
      aes(
        ymin = q25,
        ymax = q75
      ),
      alpha = 0.12,
      colour = NA
    ) +
    
    geom_line(
      linewidth = 0.8
    ) +
    
    geom_point(
      size = 1.5
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1
    ) +
    
    scale_colour_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_fill_discrete(
      labels = scales::label_parse()
    ) +
    
    scale_linetype_discrete(
      labels = scales::label_parse()
    ) +
    
    labs(
      x = "Time",
      y = "Effective sample size"
    ) +
    
    theme_ksiege()
}


p_ess <- plot_ess_gg(
  main_runs[["rho000_gam070"]],
  main_runs[["rho020_gam070"]],
  main_runs[["rho030_gam070"]]
)


ggsave(
  filename = file.path(
    fig_root,
    "effective_sample_size_exploration.pdf"
  ),
  plot = p_ess,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)



# ============================================================
# Prepare final-time Wald QQ data
# ============================================================

prepare_wald_qq_data <- function(obj) {
  
  z <- obj$long
  
  tt <- max(
    z$time,
    na.rm = TRUE
  )
  
  z <- z[
    z$time == tt &
      is.finite(z$index_wald),
    ,
    drop = FALSE
  ]
  
  
  out <- do.call(
    rbind,
    lapply(
      sort(unique(z$arm)),
      function(i) {
        
        zz <- z[
          z$arm == i,
          ,
          drop = FALSE
        ]
        
        observed <- sort(
          zz$index_wald
        )
        
        n <- length(observed)
        
        theoretical <- qchisq(
          ppoints(n),
          df = obj$settings$d - 1
        )
        
        data.frame(
          theoretical = theoretical,
          observed = observed,
          arm = i
        )
      }
    )
  )
  
  
  out$arm_label <- factor(
    out$arm,
    levels = c(1, 2),
    labels = c(
      "Arm 1",
      "Arm 2"
    )
  )
  
  out
}


# ============================================================
# Final-time Wald QQ figure
# ============================================================

plot_wald_qq_gg <- function(obj) {
  
  z <- prepare_wald_qq_data(obj)
  
  ggplot(
    z,
    aes(
      x = theoretical,
      y = observed
    )
  ) +
    
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      linewidth = 0.6
    ) +
    
    geom_point(
      size = 1.25,
      alpha = 0.70
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1,
      scales = "free"
    ) +
    labs(
      x = expression(
        "Theoretical " * chi^2[d-1] * " quantiles"
      ),
      y = "Empirical Wald-statistic quantiles"
    ) +
    theme_ksiege() +
    theme(
      legend.position = "none"
    )
}


# ============================================================
# Create and save Wald QQ figures, one per exploration schedule
# ============================================================

for (nm in intersect(
  c("rho000_gam070", "rho020_gam070", "rho030_gam070"),
  names(main_runs)
)) {
  ggsave(
    filename = file.path(
      fig_root,
      sprintf("index_wald_qq_rho%03d.pdf",
              round(100 * main_runs[[nm]]$settings$rho))
    ),
    plot = plot_wald_qq_gg(main_runs[[nm]]),
    device = grDevices::cairo_pdf,
    width = 6.5,
    height = 3.6,
    units = "in"
  )
}


# ============================================================
# Link Z QQ plots at final inference time
# ============================================================

prepare_link_qq_data <- function(obj) {
  
  z <- obj$long
  
  tt <- max(z$time, na.rm = TRUE)
  
  z <- z[
    z$time == tt &
      is.finite(z$link_z),
    ,
    drop = FALSE
  ]
  
  out <- do.call(
    rbind,
    lapply(
      sort(unique(z$arm)),
      function(i) {
        
        zz <- z[
          z$arm == i,
          ,
          drop = FALSE
        ]
        
        observed <- sort(zz$link_z)
        n <- length(observed)
        
        theoretical <- qnorm(
          ppoints(n)
        )
        
        data.frame(
          theoretical = theoretical,
          observed = observed,
          arm = i
        )
      }
    )
  )
  
  out$arm_label <- factor(
    out$arm,
    levels = c(1, 2),
    labels = c("Arm 1", "Arm 2")
  )
  
  out
}


plot_link_qq_gg <- function(obj) {
  
  z <- prepare_link_qq_data(obj)
  
  ggplot(
    z,
    aes(
      x = theoretical,
      y = observed
    )
  ) +
    
    geom_abline(
      intercept = 0,
      slope = 1,
      linetype = "dashed",
      linewidth = 0.6
    ) +
    
    geom_point(
      size = 1.25,
      alpha = 0.70
    ) +
    
    facet_wrap(
      ~ arm_label,
      nrow = 1,
      scales = "free"
    ) +
    
    labs(
      x = "Theoretical standard-normal quantiles",
      y = "Empirical quantiles"
    ) +
    
    theme_ksiege() +
    
    theme(
      legend.position = "none"
    )
}


# ============================================================
# Link Z QQ figures, one per regularization schedule (rho = 0.30)
# ============================================================

for (nm in intersect(c("rho030_gam040", "rho030_gam070"), names(main_runs))) {
  ggsave(
    file.path(
      fig_root,
      sprintf("link_z_qq_gam%03d.pdf",
              round(100 * main_runs[[nm]]$settings$gamma))
    ),
    plot_link_qq_gg(main_runs[[nm]]),
    device = grDevices::cairo_pdf,
    width = 6.5,
    height = 3.6,
    units = "in"
  )
}

z_extreme <- main_runs[["rho030_gam070"]]$long |>
  dplyr::filter(
    time == max(time),
    abs(link_z) > 5
  ) |>
  dplyr::select(
    rep,
    arm,
    link_z,
    link_error,
    link_se,
    beta_error,
    angle_error,
    n_arm,
    effective_n,
    delta_actual,
    delta_linear,
    linearization_error,
    standardized_linearization_error,
    Omega_krr,
    Omega_beta,
    Omega_cross,
    Omega_total
  ) |>
  dplyr::arrange(dplyr::desc(abs(link_z)))

z_extreme


library(ggplot2)
library(dplyr)

# ============================================================
# Prepare regret data (all configurations)
# ============================================================

regret_plot_data <- bind_rows(lapply(names(main_runs), function(nm) {
  main_runs[[nm]]$regret_summary |>
    mutate(
      setting_id = nm,
      rho = main_runs[[nm]]$settings$rho,
      gamma = main_runs[[nm]]$settings$gamma
    )
}))

setting_levels <- names(main_runs)[order(
  sapply(main_runs, function(o) o$settings$rho),
  -sapply(main_runs, function(o) o$settings$gamma)
)]

regret_plot_data$setting_id <- factor(
  regret_plot_data$setting_id,
  levels = setting_levels,
  labels = sapply(setting_levels, function(nm) sprintf(
    "\u03c1 = %.2f, \u03b3 = %.2f",
    main_runs[[nm]]$settings$rho,
    main_runs[[nm]]$settings$gamma
  ))
)

# ============================================================
# Plot
# ============================================================

p_regret <- ggplot(
  regret_plot_data,
  aes(
    x = time,
    y = median_avg_regret,
    color = setting_id,
    linetype = setting_id,
    fill = setting_id
  )
) +
  geom_ribbon(
    aes(
      ymin = q25_avg_regret,
      ymax = q75_avg_regret
    ),
    alpha = 0.10,
    color = NA
  ) +
  geom_line(linewidth = 0.8) +
  labs(
    x = "Time",
    y = "Average cumulative regret",
    color = NULL,
    linetype = NULL,
    fill = NULL
  ) +
  theme_ksiege() +
  theme(
    legend.position = "bottom",
    legend.box = "horizontal"
  ) +
  guides(
    color = guide_legend(nrow = 2),
    linetype = guide_legend(nrow = 2),
    fill = guide_legend(nrow = 2)
  )


ggsave(
  file.path(
    fig_root,
    "average_regret_tuning.pdf"
  ),
  plot = p_regret,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)


# ============================================================
# Link functions f_1 and f_2 (Figure S.1)
#
# f_i = Sigma_i f~_i, rebuilt from the coefficients saved with the
# replications, and plotted over the support of the index.
# ============================================================

s0 <- main_runs[[1]]$settings
reward_plot <- make_source_link_reward_model(
  beta_true = s0$beta_true,
  d = s0$d,
  phi = s0$phi,
  Sigma_X = s0$Sigma_X,
  centers = s0$reward_info$centers,
  coefs = s0$reward_info$coefs,
  sigma_kernel = s0$reward_info$sigma_kernel
)

link_plot_data <- do.call(rbind, lapply(seq_len(s0$L), function(i) {
  half <- reward_plot$info$index_half_width[i]
  u <- seq(-half, half, length.out = 401)
  data.frame(u = u, value = reward_plot$links[[i]](u),
             arm = sprintf("f[%d]", i))
}))

p_links <- ggplot(
  link_plot_data,
  aes(x = u, y = value, colour = arm, linetype = arm)
) +
  geom_line(linewidth = 0.8) +
  scale_colour_discrete(labels = scales::label_parse()) +
  scale_linetype_discrete(labels = scales::label_parse()) +
  labs(x = expression(u), y = "Link function") +
  theme_ksiege()

ggsave(
  file.path(fig_root, "link_functions.pdf"),
  plot = p_links,
  device = grDevices::cairo_pdf,
  width = 5,
  height = 3.6,
  units = "in"
)
