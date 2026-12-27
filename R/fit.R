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

# Initial values from the model's own design
fit <- lme4::lmer(
  hCT_sc ~ 0 + X + B + (1 | ROI) + (1 | ROI:subject),
  data = sim_df
)
coefs     <- unname(lme4::fixef(fit))
alpha_hat <- coefs[1:dim_0]
beta_hat  <- coefs[dim_0 + 1:P]

propCov_beta <- diag(P)
dimnames(propCov_beta) <- rep(list(paste0("beta[", 1:P, "]")), 2)

vc  <- as.data.frame(lme4::VarCorr(fit))
sds <- setNames(vc$sdcor, vc$grp)
sigma_hat       <- sds[["Residual"]]
sigma_hat_theta <- sds[["ROI:subject"]]
sigma_hat_phi   <- max(sds[["ROI"]], 0.01)
tau_hat <- sqrt(drop(t(beta_hat) %*% S %*% beta_hat) / P)

# Model code
sim_code_ROI <- nimbleCode({
  # Likelihood
  for (j in 1:N) {
    # Outcome
    y[j] ~ dnorm(eta[j], sd = sigma)
    
    # Smooth of age
    s_age[j] <- inprod(B[j, 1:P], beta[1:P])
    
    if(RE_slopes) {
      # Linear predictor
      eta[j] <- inprod(X[j, 1:dim_0], alpha[1:dim_0]) +
        s_age[j] +
        theta[subj[j],ROI[j]] +          
        delta[subj[j],ROI[j]] * age[j]        
    } else {
      # Linear predictor
      eta[j] <- inprod(X[j, 1:dim_0], alpha[1:dim_0]) +
        s_age[j] +
        theta[subj[j], ROI[j]]
    }
    
    # Prediction
    eta_pred[j] <- eta[j]
  }
  
  # Spatial RE
  phi[1:n_ROI] ~ dcar_normal(adj[1:L], weights[1:L], num[1:n_ROI], 
                             pow(sigma_phi, -2), zero_mean = 1)
  

  # Subject×ROI intercepts and their variances
  for (r in 1:n_ROI) {
    rho[r] <- lambda + phi[r]
    # 
    for (i in 1:n_subjects) {
      theta[i, r] ~ dnorm(rho[r], sd = sigma_theta[r])
    }
    
    #
    log_sigma_theta[r] ~ dnorm(mu_sigma_theta, sd = nu_sigma_theta)
    sigma_theta[r] <- exp(log_sigma_theta[r])
  }

  # Subject slopes: define ONCE per (i,r) only if RE_slopes is on
  if (RE_slopes) {
    for (r in 1:n_ROI) {
      #
      log_sigma_delta[r] ~ dnorm(mu_sigma_delta, sd = nu_sigma_delta)
      sigma_delta[r] <- exp(log_sigma_delta[r])
      
      #
      for (i in 1:n_subjects) {
        delta[i, r] ~ dnorm(0, sd = sigma_delta[r])
      }
    }
  }
  
  # Variance for ROI
  log_sigma_phi ~ dnorm(mu_sigma_phi, sd = nu_sigma_phi)
  sigma_phi <- exp(log_sigma_phi)
    
  # Intercept
  lambda <- 0
  for(p in 1:dim_0) alpha[p] ~ dnorm(0, sd = nu_alpha)
  
  # Smoother
  Omega_beta[1:P, 1:P] <- (1/tau^2) * S[1:P, 1:P]
  beta[1:P] ~ dmnorm(mean = zero_vec[1:P],
                     prec = Omega_beta[1:P, 1:P])
  
  # Variance for age smoother
  log_tau ~ dnorm(mu_tau, sd = nu_tau)
  tau <- exp(log_tau)
  
  ###----- Error variance -----
  log_sigma ~ dnorm(mu_sigma, sd = nu_sigma)
  sigma <- exp(log_sigma)
})


##----- Constants & Data -----
# Default Constants
constants_list <- list(
  RE_slopes = as.integer(RE_slopes)[1],
  N = nrow(sim_df),
  zero_vec = rep(0, P),
  dim_0 = dim_0,
  P = as.integer(P),
  n_subjects = as.integer(n_subjects),
  subj = sim_df$subject,
  nu_alpha = 10,
  mu_sigma = log(sigma_hat),
  nu_sigma = 1,
  mu_sigma_theta = as.numeric(log(sigma_hat_theta)),
  nu_sigma_theta = 1,
  mu_tau = as.numeric(log(tau_hat)),
  nu_tau = 1
)

# Default Data
data_list <- list(
  y = as.numeric(sim_df$hCT_sc),
  X = as.matrix(X),
  age = sim_df$age_sc,
  B = B,
  S = S 
)

# Random slopes
if(RE_slopes) {
  constants_list$mu_sigma_delta <- log(sigma_hat_RE[2])
  constants_list$nu_sigma_delta <- 0.5
  
  data_list$age <- sim_df$age_sc
}

# ROI-specific constants
if(!is.na(hemisphere)) {
  constants_list$mu_sigma_phi <- as.numeric(log(sigma_hat_phi))
  constants_list$nu_sigma_phi <- 1
  constants_list$n_ROI <- as.integer(n_ROI)
  constants_list$adj <- as.numeric(wb_sub$temporal$adj)
  constants_list$weights <- wb_sub$temporal$weights
  constants_list$num <- wb_sub$temporal$num
  constants_list$L <- length(wb_sub$temporal$adj)
  constants_list$ROI <- as.integer(sim_df$ROI)
}

#
sim_code <- if (!is.na(hemisphere)) sim_code_ROI else sim_code_global
cluster_export <- c('hemisphere', 'lobe_model', 'stratify_by', 'RE_slopes',
                    'subj_model',
                    'sim_code', 'data_list', 'constants_list', 'inits_fn',
                    'propCov_beta',
                    'alpha_hat', 'beta_hat', 'sigma_hat', 'sigma_hat_theta',
                    'K', 'dim_0', 'P', 'n_subjects', 'n_ROI', 'n_lobes',
                    'n_iter',  'n_burnin', 'thin', 'adapt_interval',
                    'monitors'
)


# Track parameters
params_alpha <- paste0('alpha[', 1:dim_0, ']')
params_beta <- paste0('beta[', 1:P, ']')
params_preds <- paste0('eta_pred[', 1:constants_list$N, ']')
params_varcomp <- c('tau', 'sigma')  # always included

# Add RE slope variance component if needed
if(RE_slopes) {
  params_varcomp <- c(params_varcomp, 'sigma_delta')
}

# Add spatial variance component if hemisphere is specified
if(!is.na(hemisphere)) {
  cluster_export <- c(cluster_export, 'sigma_hat_phi')
  params_varcomp <- c(params_varcomp, #paste0('sigma_phi[', 1:n_lobes, ']')
                      'sigma_phi'
  )
}

params_varcomp <- c(params_varcomp, paste0('sigma_theta[', 1:n_ROI, ']'))

monitors <- c('alpha', 'beta', 'tau', 'sigma', 'sigma_theta')
if (RE_slopes) monitors <- c(monitors, 'sigma_delta')
if (!is.na(hemisphere)) monitors <- c(monitors, 'sigma_phi')

# ----- Fitting -----
# Create parallel cluster
cl <- makeCluster(n_chains)

# Export necessary objects to each worker
clusterExport(cl, cluster_export)

# Load nimble on workers
clusterEvalQ(cl, {
  library(nimble)
  nimbleOptions(verbose = F)
})

##----- Sampler -----
samples_list <- pbapply::pblapply(1:n_chains,function(chain_id) {
  # Set the seed
  set.seed(chain_id)
  
  # Save to file
  inits <- inits_fn()
  
  # Build model 
  model <- nimbleModel(sim_code,
                       data = data_list,
                       constants = constants_list,
                       inits = inits)
  
  config <- configureMCMC(model, multivariateNodesAsScalars = T)
  
  ##----- Samplers -----
  # Block-sample alpha
  
  # Block-sample beta
  config$removeSamplers('beta')
  config$addSampler(target = paste0("beta[", 1:P, "]"), type = 'RW_block',
                    control = list(adaptive = TRUE,
                                   propCov = propCov_beta,
                                   adaptInterval = adapt_interval))
  
  # Block-sample RE variance components
  vc_targets <- c('log_sigma_theta')
  if(RE_slopes) vc_targets <- c(vc_targets, 'log_sigma_delta')
  config$removeSamplers(vc_targets)
  config$addSampler(target = paste0('log_sigma_theta[', 1:n_ROI, ']'), 
                    type = 'RW_block', 
                    control = list(adaptive = TRUE, 
                                   adaptInterval = adapt_interval))
  
  # Optionally add ROI RE sampler if needed
  if(!is.na(hemisphere)) {
    ## Remove any conjugate sampler it attached for phi

    ## Add the dedicated non-conjugate CAR sampler


    config$removeSamplers('log_sigma_phi')
    config$addSampler('log_sigma_phi', type = 'RW_block',
                      control = list(adaptive = TRUE, 
                                     adaptInterval = adapt_interval))
  }
  
  ##----- Monitors -----
  config$resetMonitors()
  config$addMonitors(monitors)  # Always tracked
  
  if (subj_model == 'G') {
    monitors <- c('eta_pred')
  } else if (subj_model == 'GS') {
    config$removeSamplers('beta_subj')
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
                          nchains = 1,
                          samplesAsCodaMCMC = TRUE,
                          inits = inits)
  
}, cl = cl)

stopCluster(cl)
