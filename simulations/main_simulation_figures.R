# ============================================================
# Publication-ready K-SIEGE simulation figures
# Run from the project root. Requires ggplot2 and dplyr.
# ============================================================

library(ggplot2)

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

prepare_exploration_data <- function(
    obj_rho020,
    obj_rho030
) {
  
  z1 <- obj_rho020$summary
  z1$rho <- obj_rho020$settings$rho
  
  z2 <- obj_rho030$summary
  z2$rho <- obj_rho030$settings$rho
  
  z <- rbind(
    z1,
    z2
  )
  
  z$rho_label <- factor(
    sprintf(
      "rho == %.2f",
      z$rho
    ),
    levels = c(
      "rho == 0.20",
      "rho == 0.30"
    )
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

prepare_angle_data <- function(
    obj_rho020,
    obj_rho030
) {
  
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
  
  
  z <- rbind(
    get_one(obj_rho020),
    get_one(obj_rho030)
  )
  
  
  z$rho_label <- factor(
    sprintf(
      "rho == %.2f",
      z$rho
    ),
    levels = c(
      "rho == 0.20",
      "rho == 0.30"
    )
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

plot_index_angle_gg <- function(
    obj_rho020,
    obj_rho030
) {
  
  z <- prepare_angle_data(
    obj_rho020,
    obj_rho030
  )
  
  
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

plot_index_coverage_gg <- function(
    obj_rho020,
    obj_rho030
) {
  
  z <- prepare_exploration_data(
    obj_rho020,
    obj_rho030
  )
  
  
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
        0.85,
        1.00
      )
    ) +
    
    scale_y_continuous(
      breaks = seq(
        0.85,
        1.00,
        by = 0.05
      )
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
  main_runs[["rho020_nu050"]],
  main_runs[["rho030_nu050"]]
)

p_index_coverage <- plot_index_coverage_gg(
  main_runs[["rho020_nu050"]],
  main_runs[["rho030_nu050"]]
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
# nu = 0.30 versus 0.50
# ============================================================


prepare_regularization_data <- function(
    obj_nu030,
    obj_nu050
) {
  
  get_one <- function(obj) {
    
    z <- obj$summary
    
    z$nu <- obj$settings$nu
    
    z
  }
  
  
  z <- rbind(
    get_one(obj_nu030),
    get_one(obj_nu050)
  )
  
  
  z$nu_label <- factor(
    sprintf(
      "nu == %.2f",
      z$nu
    ),
    levels = c(
      "nu == 0.30",
      "nu == 0.50"
    )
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
      z$nu,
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

plot_link_rmse_gg <- function(
    obj_nu030,
    obj_nu050
) {
  
  z <- prepare_regularization_data(
    obj_nu030,
    obj_nu050
  )
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = link_rmse,
      group = nu_label,
      colour = nu_label,
      linetype = nu_label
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

plot_link_coverage_gg <- function(
    obj_nu030,
    obj_nu050
) {
  
  z <- prepare_regularization_data(
    obj_nu030,
    obj_nu050
  )
  
  
  ggplot(
    z,
    aes(
      x = time,
      y = link_coverage,
      group = nu_label,
      colour = nu_label,
      linetype = nu_label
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
      ylim = c(0.75, 1.00)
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
  main_runs[["rho030_nu030"]],
  main_runs[["rho030_nu050"]]
)


p_link_coverage <- plot_link_coverage_gg(
  main_runs[["rho030_nu030"]],
  main_runs[["rho030_nu050"]]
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

prepare_ess_data <- function(
    obj_rho020,
    obj_rho030
) {
  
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
  
  
  z <- rbind(
    get_one(obj_rho020),
    get_one(obj_rho030)
  )
  
  
  z$rho_label <- factor(
    sprintf(
      "rho == %.2f",
      z$rho
    ),
    levels = c(
      "rho == 0.20",
      "rho == 0.30"
    )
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

plot_ess_gg <- function(
    obj_rho020,
    obj_rho030
) {
  
  z <- prepare_ess_data(
    obj_rho020,
    obj_rho030
  )
  
  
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
  main_runs[["rho020_nu050"]],
  main_runs[["rho030_nu050"]]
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
# Create QQ figures
# ============================================================

p_wald_qq_rho020 <- plot_wald_qq_gg(
  main_runs[["rho020_nu050"]]
)

p_wald_qq_rho030 <- plot_wald_qq_gg(
  main_runs[["rho030_nu050"]]
)


# ============================================================
# Save QQ figures
# ============================================================

ggsave(
  filename = file.path(
    fig_root,
    "index_wald_qq_rho020.pdf"
  ),
  plot = p_wald_qq_rho020,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)


ggsave(
  filename = file.path(
    fig_root,
    "index_wald_qq_rho030.pdf"
  ),
  plot = p_wald_qq_rho030,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)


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


p_link_qq_nu030 <- plot_link_qq_gg(
  main_runs[["rho030_nu030"]]
)

p_link_qq_nu050 <- plot_link_qq_gg(
  main_runs[["rho030_nu050"]]
)


ggsave(
  file.path(
    fig_root,
    "link_z_qq_nu030.pdf"
  ),
  p_link_qq_nu030,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)

z_extreme <- main_runs[["rho030_nu050"]]$long |>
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

ggsave(
  file.path(
    fig_root,
    "link_z_qq_nu050.pdf"
  ),
  p_link_qq_nu050,
  device = grDevices::cairo_pdf,
  width = 6.5,
  height = 3.6,
  units = "in"
)



library(ggplot2)
library(dplyr)

# ============================================================
# Prepare regret data
# ============================================================

regret_plot_data <- bind_rows(
  main_runs[["rho020_nu050"]]$regret_summary |>
    mutate(setting_id = "rho020_nu050"),
  
  main_runs[["rho030_nu050"]]$regret_summary |>
    mutate(setting_id = "rho030_nu050"),
  
  main_runs[["rho030_nu030"]]$regret_summary |>
    mutate(setting_id = "rho030_nu030")
)

regret_plot_data$setting_id <- factor(
  regret_plot_data$setting_id,
  levels = c(
    "rho020_nu050",
    "rho030_nu050",
    "rho030_nu030"
  ),
  labels = c(
    "\u03c1 = 0.20, \u03bd = 0.50",
    "\u03c1 = 0.30, \u03bd = 0.50",
    "\u03c1 = 0.30, \u03bd = 0.30"
  )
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


