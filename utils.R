# ----- Init Functions ----
# Model G
inits_fn <- function() {
  init_list <- list(
    alpha = as.numeric(mvtnorm::rmvnorm(
      1,
      matrix(alpha_hat, ncol = 1),
      sigma = 0.1 * diag(dim_0)
    )),
    #alpha = rnorm(P_fixed, alpha_hat[-1], 0.1),
    beta = as.numeric(mvtnorm::rmvnorm(
      1,
      matrix(beta_hat, ncol = 1),
      sigma = 0.1 * diag(P)
    )),

    # Subject-level random effects
    #z_theta = rnorm(n_subjects, 0, 1),

    # Always include log_sigma and log_sigma_theta
    log_sigma = rnorm(1, constants_list$mu_sigma, sd = constants_list$nu_sigma),
    log_sigma_theta = rnorm(
      n_ROI,
      constants_list$mu_sigma_theta,
      sd = constants_list$nu_sigma_theta
    ),

    # Smoothing parameter
    log_tau = rnorm(1, constants_list$mu_tau, sd = 0.1)
  )
  
  # Add random slope REs if needed
  if (RE_slopes) {
    init_list$z_delta <- rnorm(n_subjects, 0, 1)
    init_list$log_sigma_delta <- rnorm(1, sigma_hat_delta, sd = constants_list$nu_sigma_delta)
  }
  
  # Add ROI-specific REs if hemisphere is set
  theta <- matrix(NA, nrow = n_subjects, ncol = n_ROI)
  if (!is.na(hemisphere)) {
    init_list$phi <- rnorm(n_ROI, 0, 0.1)
    init_list$log_sigma_phi <- rnorm(1, constants_list$mu_sigma_phi, sd = constants_list$nu_sigma_phi)
    
    for (r in 1:n_ROI) {
      for(i in 1:n_subjects) {
        theta[i, r] <- rnorm(1, mean = init_list$phi[r], sd = exp(init_list$log_sigma_theta[r]))
      }
    }
  } else {
    for (r in 1:n_ROI) {
      for(i in 1:n_subjects) {
        theta[i, r] <- rnorm(1, mean = 0, sd = exp(init_list$log_sigma_theta[r]))
      }
    }
  }
  
  init_list$theta <- theta
  
  
  return(init_list)
}

# ---------- Coda to Long df ----------
mcmc_to_long <- function(mcmc_list, keep = NULL, extra_thin = 1L) {
  stopifnot(inherits(mcmc_list, "mcmc.list"))
  if (!requireNamespace("data.table", quietly = TRUE)) {
    stop("Please install data.table for a memory-efficient reshape.")
  }
  DTs <- vector("list", length(mcmc_list))
  
  for (ch in seq_along(mcmc_list)) {
    m <- mcmc_list[[ch]]
    mcpar <- attr(m, "mcpar")  # c(start, end, thin)
    iters <- seq.int(from = mcpar[1], to = mcpar[2], by = mcpar[3] * extra_thin)
    
    # subset cols EARLY (before copying)
    M <- if (is.null(keep)) {
      as.matrix(m)[seq_along(iters) * extra_thin, , drop = FALSE]
    } else {
      sel <- match(keep, colnames(m))
      sel <- sel[!is.na(sel)]
      as.matrix(m)[seq_along(iters) * extra_thin, sel, drop = FALSE]
    }
    
    DT <- data.table::as.data.table(M)                      # cheap wrapper
    DT[, iteration := iters]                                # append without copying columns
    DT[, chain := as.integer(ch)]
    # melt in place
    DT <- data.table::melt(DT, id.vars = c("iteration","chain"),
                           variable.name = "parameter", value.name = "value")
    DTs[[ch]] <- DT
  }
  out <- data.table::rbindlist(DTs, use.names = TRUE, fill = FALSE)
  # keep your factor levels if you like
  if (!is.null(keep)) out[, parameter := factor(as.character(parameter), levels = keep)]
  out[]
}

#----- Traceplots -----
plot_traceplot <- function(parameters, title = "Trace plots with true values") {
  # subset factors to requested parameters
  params_use <- intersect(parameters, levels(samples_long$parameter))
  df_samp <- dplyr::filter(samples_long, parameter %in% params_use) %>%
    mutate(chain = factor(chain))
  df_ci   <- dplyr::filter(CI_df,        parameter %in% params_use)
  df_true <- dplyr::filter(truth_df,     parameter %in% params_use)
  
  df_samp$parameter <- factor(df_samp$parameter, levels = params_use)
  df_ci$parameter   <- factor(df_ci$parameter,   levels = params_use)
  df_true$parameter <- factor(df_true$parameter, levels = params_use)
  
  p <- ggplot(df_samp, aes(iteration, value, color = chain, group = chain)) +
    # 95% band (behind lines)
    geom_rect(
      data = df_ci,
      aes(xmin = -Inf, xmax = Inf, ymin = q025, ymax = q975, fill = capture_truth),
      inherit.aes = FALSE, alpha = 0.3, color = NA
    ) +
    # 50% band (behind lines)
    geom_rect(
      data = df_ci,
      aes(xmin = -Inf, xmax = Inf, ymin = q25, ymax = q75, fill = capture_truth),
      inherit.aes = FALSE, alpha = 0.3, color = NA
    ) +
    # true value (solid)
    geom_hline(
      data = df_true, 
      aes(yintercept = true),
      linetype = 1, linewidth = 0.7, color = "black"
    ) +
    # true value (solid)
    geom_hline(
      data = df_ci, 
      aes(yintercept = q975),
      linetype = 2, linewidth = 0.5, color = "black"
    ) +
    # true value (solid)
    geom_hline(
      data = df_ci, 
      aes(yintercept = q025),
      linetype = 2, linewidth = 0.5, color = "black"
    ) +
    geom_line(alpha = 1, linewidth = 0.1) +
    { if (exists("burn_iter") && !is.na(burn_iter)) geom_vline(xintercept = burn_iter, linetype = 2, linewidth = 0.7) } +
    facet_wrap(
      ~ parameter, scales = "free_y", ncol = 3,
      labeller = labeller(parameter = as_labeller(params_labels, label_parsed))
    ) +
    labs(x = "Iteration", y = "Value", color = "Chain", title = title) +
    scale_color_manual(
      values = c(`1` = "black", `2` = "steelblue4", `3` = "darkorchid4"),
      name = NULL
    ) +
    scale_fill_manual(
      values = c(`TRUE` = "darkgreen", `FALSE` = "darkred"),
      labels = c(`TRUE` = "CI contains truth", `FALSE` = "CI misses truth"),
      name = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom",
          strip.text = element_text(size = 23)) +
    guides(color = guide_legend(override.aes = list(linewidth = 1.5)))
  p
}

#----- Densities -----
plot_densities <- function(parameters, title = "Pooled posterior densities with true values") {
  # subset factors to requested parameters
  params_use <- intersect(parameters, levels(samples_long$parameter))
  df_samp <- dplyr::filter(samples_long, parameter %in% params_use)
  df_den  <- dplyr::filter(dens_df,        parameter %in% params_use)
  df_true <- dplyr::filter(truth_df,       parameter %in% params_use)
  
  df_samp$parameter <- factor(df_samp$parameter, levels = params_use)
  df_den$parameter  <- factor(df_den$parameter,  levels = params_use)
  df_true$parameter <- factor(df_true$parameter, levels = params_use)
  
  ggplot(df_samp, aes(value)) +
    geom_density(alpha = 1) +                       # no color/fill by chain → pooled density
    # 95% band (lighter)
    geom_area(
      data = dplyr::filter(df_den, x >= q025 & x <= q975),
      aes(x, y, fill = capture_truth),
      inherit.aes = FALSE, alpha = 0.3, color = NA
    ) +
    # 50% band (darker)
    geom_area(
      data = dplyr::filter(df_den, x >= q25 & x <= q75),
      aes(x, y, fill = capture_truth),
      inherit.aes = FALSE, alpha = 0.3, color = NA
    ) +
    # true value
    geom_vline(
      data = df_true, aes(xintercept = true),
      linetype = 2, linewidth = 0.4
    ) +
    facet_wrap(
      ~ parameter, scales = "free", ncol = 3,
      labeller = labeller(parameter = as_labeller(params_labels, label_parsed))
    ) +
    labs(x = "Value", y = "Density", title = title) +
    scale_fill_manual(
      values = c(`TRUE` = "darkgreen", `FALSE` = "darkred"),
      labels = c(`TRUE` = "CI contains truth", `FALSE` = "CI misses truth"),
      name = NULL
    ) +
    theme_bw(base_size = 10) +
    theme(legend.position = "bottom",
          strip.text = element_text(size = 23))
}
