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

#----- Spline Basis Extractor -----
extract_spline_basis <- function(sc, BC_grid = NULL, bs = NULL, alpha_names = NULL) {
  stopifnot(inherits(sc, 'gam.prefit') || inherits(sc, 'gam'))
  
  # Design matrix and penalty info
  X <- sc$X
  S_list <- sc$S
  S_full <- Matrix::bdiag(S_list)
  
  # Identify which columns in X correspond to smooth terms
  # Drop fixed effects and random effect terms (like subject)
  if (is.null(alpha_names)) {
    alpha_names <- attr(sc$terms, 'term.labels')
    alpha_names <- c('(Intercept)', alpha_names[grepl('male|_sc', alpha_names)])
  }
  
  drop_pattern <- paste(alpha_names, collapse = '|')
  all_colnames <- colnames(X)
  keep_cols <- !grepl(drop_pattern, all_colnames)
  
  
  # Subset design matrix
  B <- X[, keep_cols, drop = FALSE]
  P <- ncol(B)
  colnames(B) <- paste0('b', str_pad(seq_len(P), 
                                     if_else(P < 100, 2, 3), 
                                     pad = 0))
  
  # Align S_full with smooth terms only
  # Total number of cols in X may exceed S_full due to intercept, fixed effects, etc.
  n_X <- ncol(X)
  n_S <- ncol(S_full)
  
  # Only the **last n_S** columns in X contribute to S_full
  #start_idx <- n_X - n_S + 1
  X_smooth_colnames <- colnames(B)
  
  # Now apply keep_cols to these smooth-only columns
  smooth_keep_cols <- !grepl(drop_pattern, X_smooth_colnames)
  S <- as.matrix(S_full[smooth_keep_cols, smooth_keep_cols, drop = FALSE])
  
  # Residualize B against fixed effects
  fixed_formula <- reformulate(termlabels = alpha_names[-1], response = NULL)
  X <- model.matrix(fixed_formula, data = sc$mf)
  Q <- qr.Q(qr(X))
  QB <- crossprod(Q, B)
  B_tilde <- B - Q %*% QB
  
  # Prediction basis 
  B_list <- lapply(sc$smooth, mgcv::PredictMat, data = BC_grid)
  B_pred <- do.call(cbind, B_list)
  colnames(B_pred) <- paste0('b', str_pad(seq_len(P), 
                                          if_else(P < 100, 2, 3), 
                                          pad = 0))
  
  X_pred <- model.matrix(as.formula(paste0('~ 1 + ', paste0(fixed_covars, collapse = ' + ')))
                         , data = BC_grid)
  
  Q_pred <- qr.Q(qr(X_pred))
  QB_pred <- crossprod(Q_pred, B_pred)
  B_tilde_pred <- B_pred - Q_pred %*% QB_pred
  
  temp <- list(
    X = X,
    X_pred = X_pred,
    B = B_tilde,
    B_pred = B_tilde_pred,
    S = S,
    P_fixed = ncol(X),
    P = ncol(B)
  )
  
  return(temp)
}

#----- Stratified basis plot -----
build_by_ranges <- function(sc, data_plot, stratify_by = NULL) {
  stopifnot(inherits(sc, 'gam') || inherits(sc, 'gam.prefit'))
  
  # PredictMat per smooth, then stitch into the same column order as your B_pred
  B_list   <- lapply(sc$smooth, mgcv::PredictMat, data = data_plot)
  n_per_sm <- vapply(B_list, ncol, 0L)
  offset   <- c(0L, head(cumsum(n_per_sm), -1L))  # starting col index (0-based) per smooth
  
  # (Columns for the full smooth part are: do.call(cbind, B_list))
  # Helper: list stratum levels for a smooth if it uses a factor-by
  
  by_levels_of <- function(sm) {
    if (!is.null(stratify_by) && isTRUE(sm$by == stratify_by)) {
      # mgcv stores factor-by levels here (when factor 'by' is used)
      if (!is.null(sm$by.level)) return(sm$by.level)
      if (!is.null(sm$by.levels)) return(sm$by.levels)
    }
    NULL
  }
  
  # For each smooth, find which columns belong to each stratum block
  res <- lapply(seq_along(sc$smooth), function(i) {
    sm      <- sc$smooth[[i]]
    Bi      <- B_list[[i]]
    start_i <- offset[i] + 1L
    end_i   <- offset[i] + n_per_sm[i]
    levs <- by_levels_of(sm)
    
    if (is.null(levs)) {
      # Single (global) smooth block
      data.frame(
        smooth  = i,
        stratum = if (is.null(sm$by) || sm$by %in% c('', 'NA')) 'global' else sm$by,
        start   = start_i,
        end     = end_i,
        stringsAsFactors = FALSE
      )
    } else {
      # Factor-by smooth: detect per-level column groups by nonzero pattern
      byvec <- data_plot[[stratify_by]]
      stopifnot(is.factor(byvec) || is.character(byvec))
      byvec <- as.character(byvec)
      
      # For each level, find columns that are active (nonzero for rows in that level)
      out <- lapply(levs, function(L) {
        rows_L <- which(byvec == L)
        if (length(rows_L) == 0) {
          # No rows for this level in data_plot → zero-width block (skip)
          return(NULL)
        }
        col_on <- which(colSums(abs(Bi[rows_L, , drop = FALSE])) > 0)
        
        if (length(col_on) == 0) return(NULL)
        # Map to global B_pred columns (relative to cbind(B_list))
        gcols <- start_i + col_on - 1L
        
        data.frame(
          smooth  = i,
          stratum = L,
          start   = min(gcols),
          end     = max(gcols),
          stringsAsFactors = FALSE
        )
      })
      do.call(rbind, Filter(Negate(is.null), out))
    }
  })
  
  by_ranges <- do.call(rbind, res)
  rownames(by_ranges) <- NULL
  by_ranges[order(by_ranges$start), ]
}

#----- Sampler Function -----
BC_sample <- function(subj_model='G', data_list=NULL, 
                      constants_list=NULL, inits_fn=NULL, 
                      n_iter=5000, thin = 1, n_burnin=0, n_chains=1,
                      adapt_interval = 100, propCov_alpha = NULL, 
                      propCov_beta = NULL, chain_id=1) {
  #p()
  # Set the seed
  #set.seed(chain_id)
  
  # Show progress for just the 1st chain
  show_progress <- (chain_id == 1)
  
  # Save to file
  inits <- inits_fn()
  #saveRDS(inits, file = paste0('inits_chain_', chain_id, '.rds'))
  
  if (missing(propCov_alpha)) propCov_alpha <- diag(P_fixed)
  if (missing(propCov_beta)) propCov_beta <- diag(P)
  
  # Build model 
  model <- nimbleModel(model_code,
                       data = data_list,
                       constants = constants_list,
                       inits = inits)
  
  config <- configureMCMC(model)
  
  ##----- Samplers -----
  # Block-sample alpha
  config$removeSampler('alpha')
  config$addSampler('alpha', type = 'RW_block', 
                    control = list(adaptive = TRUE, propCov = propCov_alpha, 
                                   adaptInterval = adapt_interval))
  
  # Block-sample beta
  config$removeSampler('beta')
  config$addSampler('beta', type = 'RW_block', 
                    control = list(adaptive = TRUE, 
                                   blockSize = K-1, 
                                   propCov = propCov_beta, 
                                   adaptInterval = adapt_interval))
  
  # Block-sample theta
  #config$removeSampler('z_theta')
  #config$addSampler('z_theta', type = 'RW_block',
  #                  control = list(blockSize = 10, adaptive = TRUE, adaptInterval = adapt_interval))
  
  # Block-sample RE variance components
  vc_targets <- c('log_sigma_theta')
  if(RE_slopes) vc_targets <- c(vc_targets, 'log_sigma_delta')
  config$removeSampler(vc_targets)
  config$addSampler(vc_targets, type = 'RW_block', 
                    control = list(adaptive = TRUE, adaptInterval = adapt_interval))
  
  # Optionally add ROI RE sampler if needed
  if(!is.na(hemisphere)) {
    #config$removeSampler('z_phi')
    #config$addSampler('z_phi', type = 'RW_block',
    #                  control = list(adaptive = TRUE, adaptInterval = adapt_interval))
    config$removeSampler('log_sigma_phi')
    config$addSampler('log_sigma_phi', type = 'RW_block',
                      control = list(adaptive = TRUE, adaptInterval = adapt_interval))
  }
  
  ##----- Monitors -----
  config$resetMonitors()
  config$addMonitors(c('alpha', 'beta', 'tau', 'sigma', 'sigma_theta'))  # Always tracked
  
  if (subj_model == 'G') {
    monitors <- c('eta_pred')
    if (RE_slopes) monitors <- c(monitors, 'sigma_delta')
    if (!is.na(hemisphere)) monitors <- c(monitors, 'sigma_phi')
    config$addMonitors(monitors)
  } else if (subj_model == 'GS') {
    config$removeSampler('beta_subj')
    config$addSampler('beta_subj', type = 'RW_block', 
                      control = list(adaptive = TRUE, adaptInterval = 500))
    config$addMonitors(c('beta', 'beta_subj', 'sigma', 'tau', 'tau_subj'))
  }
  
  # Compiling
  mcmc <- buildMCMC(config)
  compiled <- compileNimble(model, mcmc, showCompilerOutput = TRUE)
  
  # Running one chain
  samples_list <- runMCMC(compiled$mcmc,
                          nburnin = n_burnin,
                          niter = n_iter,
                          thin = thin,
                          nchains = n_chains,
                          samplesAsCodaMCMC = TRUE,
                          #progressBar = show_progress,
                          inits = inits)
  
  return(samples_list)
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

#----- Brain Chart Plot -----
BC_plot <- function(BC, df, subj_display, subtitles,
                    lobe_display = NULL,
                    subj_model = 'G',
                    facet_by = c('sex', 'subject', 'site', 'ROI', 'ROI_grid', 'lobe'), 
                    include_ribbon = F,
                    include_obs = T,
                    title = 'Subject-Specific Median Predicted Harmonized Global CT Curves',
                    subtitle_index = 1) {
  
  #if(missing(lobe_display)) ROI_display <- 'mean'
  # Determine ROI_display safely
  ROI_display <- 'mean'
  size <- 0.5
  if (!is.na(hemisphere) && !is.null(lobe_display)) {
    ROI_matches <- ROI_lobe %>% 
      filter(lobe == lobe_display) %>% 
      pull(ROI)
    if (length(ROI_matches) > 0) {
      ROI_display <- ROI_matches
    }
    size <- 0.3
  }
  
  facet_by <- match.arg(facet_by)
  
  col_med <- paste0(subj_model, '_mu_mean')
  col_L  <- paste0(subj_model, '_mu_L')
  col_U  <- paste0(subj_model, '_mu_U')
  
  # Plot
  p <- ggplot(filter(BC, subject %in% subj_display, 
                     ROI %in% ROI_display
                     ), aes(x = age)) +
    geom_line(aes_string(y = col_med, color = 'as.factor(sex)', group = 'as.factor(subject)'),
              alpha = 1, linewidth = size) +
    scale_discrete_manual(values = c('M' = 'steelblue', 'F' = 'darkred'),
                          labels = c('F', 'M'),
                          aesthetics = c('colour', 'fill')) +
    labs(x = 'Age', y = 'CT', color = 'Sex',
         title = title,
         subtitle = subtitles[subtitle_index])
  
  # Optional ribbon
  if (include_ribbon && all(c(col_L, col_U) %in% names(BC))) {
    p <- p + geom_ribbon(
      data = filter(BC, subject %in% subj_display, 
                    ROI %in% ROI_display
      ),
      aes_string(ymin = col_L, ymax = col_U, fill = 'sex', group = 'subject'),
      alpha = 0.4
    )
  }
  
  # Optional observed
  if (include_obs) {
    p <- p +
      geom_point(data = filter(df, subject %in% subj_display, 
                               ROI %in% ROI_display
                               ), 
                 aes(y = hCT), alpha = 0.5, size = size) +
      geom_line(data = filter(df, subject %in% subj_display, 
                              ROI %in% ROI_display
                              ), 
                aes(y = hCT, group = subject), alpha = 0.5, linewidth = size)

  }
  
  # Facet
  p <- p + {
    if (facet_by == 'sex') {
      facet_wrap(~sex)
    } else if (facet_by == 'site') {
      facet_wrap(~site)
    } else if (facet_by == 'ROI') {
      facet_wrap(~ROI)
    } else if (facet_by == 'subject') {
      facet_wrap(~subject)
    } else {
      facet_grid(subject~ROI)
    }
  }
  
  # Theme
  p <- p + {
    if (facet_by == 'sex') {
      theme_minimal() +
        theme(strip.text = element_text(size = 20, face = 'bold'),
              panel.grid = element_blank(),
              legend.title = element_text(size = 18, face = 'bold'),
              legend.text = element_text(size = 16))
    } else {
      theme_bw()
    }
  }
  
  return(p)
}

# ----- Pred Functions ----
# Create grid
sim_subj <- function(X, age_range) {
  X_new <- X %>%
    select(site, subject, ROI, sex) %>%
    distinct() %>%
    arrange(site, subject, ROI)
  
  X_new <- expand_grid(X_new, age=age_range)
  
  return(X_new)
}

##----- Create grid -----
grid_pred <- function(X, age_range) {
  X_new <- X %>%
    select(site, subject, ROI, sex) %>%
    distinct() %>%
    arrange(site, subject, ROI)
  
  X_new <- expand_grid(X_new, age=age_range)
  
  return(X_new)
}

##----- Predict -----
BC_pred <- function(b, X_grid, link='identity') {
  if(log_trans) {
    y_hat <-  exp(predict(b, newdata = X_grid, type = 'response'))
  } else {
    y_hat <-  predict(b, newdata = X_grid, type = 'response')
  }
  
  return(as.vector(y_hat))
}
