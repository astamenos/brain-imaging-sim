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

# Combine into mcmc.list for diagnostics
samples <- coda::mcmc.list(samples_list)
rm(samples_list)

# Check convergence
params <- c(params_alpha, params_beta, params_varcomp)
gelman_rubin <- coda::gelman.diag(samples[,params], 
                                  multivariate = T)
print(gelman_rubin)
print(coda::effectiveSize(samples[, params]))

# Plot traceplots
samples_long <- mcmc_to_long(samples, keep = params)

# Convert to original scale
samples_long <- samples_long %>%
  mutate(value = if_else(parameter == 'alpha[1]', 
                         hCT_scale*value+hCT_center,
                         hCT_scale*value))

# Truth
params_truth <- c(
  tau          = tau_true,
  sigma        = sigma_true,
  sigma_theta  = sigma_theta_true,
  sigma_delta  = NA,   # include only if RE_slopes=TRUE
  sigma_phi    = sigma_phi_true     # include only if hemisphere not NA
)

params_labels <- c(
  tau         = "tau",
  sigma       = "sigma",
  sigma_theta = "sigma[theta]",
  sigma_delta = "sigma[delta]",
  sigma_phi   = "sigma[phi]"
)

labels_alpha <- setNames(paste0("alpha[", 0:(dim_0-1), "]"), params_alpha)
labels_beta <- setNames(paste0("beta[", 1:P, "]"), params_beta)
params_coeffs <- c(labels_alpha, labels_beta)
params_labels <- c(params_coeffs, params_labels)
samples_long$parameter <- factor(samples_long$parameter, levels = params)

# True values for regression coefficients
if (exists("beta_true")) {
  names(beta_true) <- params_beta
  params_truth <- c(beta_true[params_beta], params_truth)
}

if (exists("alpha_true")) {
  names(alpha_true) <- params_alpha
  params_truth <- c(alpha_true[params_alpha[1]],
                    alpha_true[params_alpha[-1]],
                    params_truth)
}

# add per-ROI sigma_theta labels, e.g. sigma[theta[1]], sigma[theta[2]], …
st_names <- grep("^sigma_theta\\[\\d+\\]$", unique(samples_long$parameter), value = TRUE)
st_idx   <- as.integer(sub("^sigma_theta\\[(\\d+)\\]$", "\\1", st_names))

# --- ADDED: if per-ROI components exist, replace scalar entries in params_truth/labels with vectorized ones
if (length(st_names) > 0) {
  # --- ADDED: remove the scalar placeholders; we will re-add vectorized truths & labels keyed by sampler names
  params_truth <- params_truth[setdiff(names(params_truth), "sigma_theta")]
  params_labels <- params_labels[setdiff(names(params_labels), "sigma_theta")]
  
  # --- ADDED: add per-ROI truths, broadcasting a scalar if needed
  if (length(sigma_theta_true) == 1L) {
    params_truth <- c(params_truth,
                      setNames(rep(sigma_theta_true, length(st_names)),
                               st_names)
    )
  } else {
    stopifnot(length(sigma_theta_true) >= max(st_idx))
    params_truth <- c(params_truth,
                      setNames((sigma_theta_true[st_idx]),
                               st_names)
    )
  }
  
  # --- ADDED: add corresponding labels, e.g., "sigma[theta[3]]" mapped to "sigma_theta[3]"
  params_labels <- c(params_labels,
                     setNames(paste0("sigma[theta[", st_idx, "]]"),
                              st_names)
  )
}

# --- ADDED: rebuild the unified parameter order to include sigma_theta[i] panels
params_all <- union(params, names(params_labels))

# --- ADDED: re-align factor levels once, using the unified set
samples_long$parameter <- factor(samples_long$parameter, levels = params_all)

# --- ADDED: rebuild truth_df against the unified levels to avoid stray "NA" facets or missing vlines
truth_df <- tibble::enframe(params_truth, name = "parameter", value = "true") %>%
  dplyr::semi_join(tibble::tibble(parameter = params_all), by = "parameter") %>%
  dplyr::mutate(parameter = factor(parameter, levels = params_all))

# --- ADDED: final labeler using your labels plus the per-ROI sigma_theta labels
lab_fun <- labeller(parameter = as_labeller(params_labels, label_parsed))

# Keep only truths that appear in monitors
truth_df <- tibble::enframe(params_truth, name = "parameter", value = "true") %>%
  dplyr::semi_join(tibble::tibble(parameter = params), by = "parameter") %>%
  dplyr::mutate(parameter = factor(parameter, levels = params))
samples_long$parameter <- factor(samples_long$parameter,
                                 levels = names(params_labels))
truth_df$parameter   <- factor(truth_df$parameter,
                               levels = names(params_labels))
lab_fun <- labeller(parameter = as_labeller(params_labels, label_parsed))

# Summaries for pooled posterior CIs per parameter
CI_df <- samples_long %>%
  group_by(parameter) %>%
  summarize(
    q025 = quantile(value, 0.025),
    q25  = quantile(value, 0.25),
    q50  = median(value),
    q75  = quantile(value, 0.75),
    q975 = quantile(value, 0.975),
    .groups = "drop"
  ) %>%
  # add x-span for trace ribbons
  mutate(
    xmin_trace = min(samples_long$iteration),
    xmax_trace = max(samples_long$iteration)
  ) %>%
  left_join(truth_df, by = "parameter") %>%
  mutate(
    capture_truth = if_else(true >= q025 & true <= q975, T, F)
  )

# Compute pooled density curves per parameter
dens_df <- samples_long %>%
  group_by(parameter) %>%
  do({
    dd <- density(.$value, adjust = 1.2)
    tibble(x = dd$x, y = dd$y)
  }) %>%
  left_join(CI_df, by = "parameter")

# optional burn-in marker (set to NA to hide)
burn_iter <- NA_integer_  # e.g., burn_iter <- 8000
