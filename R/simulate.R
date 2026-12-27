simulate_CT <- function(n_subjects=n_subjects, n_timepoints=n_timepoints, n_ROI=n_ROI, age_range=age_range) {
  
  # Simulate ages
  subject <- 1:n_subjects
  ROI <- 1:n_ROI
  eventname <- 1:n_timepoints
  df <- tidyr::expand_grid(
    subject   = subject,
    ROI       = ROI,
    eventname = eventname
  ) %>%
    mutate(lobe = case_when(ROI %in% 1:3 ~ 1,
                            ROI %in% 4:6 ~ 2,
                            ROI %in% 7:9 ~ 3))

  age_grid <- seq(age_range[1], age_range[2], by = grid_increm)

  subj_time_age <- tidyr::expand_grid(
    subject   = 1:n_subjects,
    eventname = 1:n_timepoints
  ) %>%
  group_by(subject) %>%
  mutate(age = sort(sample(age_grid, n_timepoints, replace = FALSE))) %>%
  ungroup()

  df <- df %>% left_join(subj_time_age, by = c("subject", "eventname"))
  age <- df$age
  df$age_sc <- age_sc <- as.numeric(scale(age))
  N <- nrow(df)
  
  # Subject-level ROI effects: theta_{i,r} ~ N(phi_r, sigma_theta_true)
  z <- matrix(mvtnorm::rmvnorm(1, sigma = diag(n_ROI)), nrow = n_ROI)
  
  D_l <- diag(wb_sub$temporal$num)  
  Q_l <- pow(sigma_phi_true, -2)*(D_l - W_l$temporal)
  
  L_l <- chol(Q_l + epsilon_ridge*diag(n_ROI))
  phi <- backsolve(L_l, z)
  phi <- as.numeric(phi - mean(phi))
  
  theta <- matrix(NA, nrow = n_subjects, ncol = n_ROI)
  delta <- matrix(NA, nrow = n_subjects, ncol = n_ROI)
  for (r in 1:n_ROI) {
    theta[, r] <- rnorm(n_subjects, mean = phi[r], sd = sigma_theta_true[r])
    delta[, r] <- rnorm(n_subjects, mean = 0, sd = sigma_delta_true)
  }
  
  # Expand to full vector
  phi_vec <- rep(rep(phi, each = n_timepoints), n_subjects)   # ROI-level mean, repeated
  theta_vec <- theta[cbind(df$subject, df$ROI)]            # subject x ROI effect
  delta_vec <- delta[cbind(df$subject, df$ROI)]            # subject x ROI effect
  epsilon <- rnorm(n_subjects * n_timepoints * n_ROI, sd = sigma_true)
  
  # Basis construction
  sc   <- smoothCon(s(age_sc, bs="ps", k=K, m=c(d,M)),
                  data = df,
                  absorb.cons = absorb_con)[[1]]

  # Dimensions
  dim_0 <- sc$null.space.dim
  dim_sm <- P <- sc$rank
  dim_bs <- sc$bs.dim
  
  # Penalty matrix
  S <- sc$S[[1]]
  E <- eigen(S)
  eigen_vals <- E$values
  idx_sm <- which(eigen_vals > epsilon_ridge)
  S_0 <- S[-idx_sm, -idx_sm,drop=FALSE]
  S  <- S[idx_sm, idx_sm, drop=FALSE]
  
  # Design matrices
  X <- sc$X
  X_0 <- if(dim_0>0) X[,-idx_sm,drop=FALSE] else NULL
  X_P <- X[,idx_sm,drop=FALSE]
  
  if(!is.na(stratify_by)) {
    L <- length(unique(as.vector(df[,stratify_by])[[1]]))
    S <- kronecker(diag(L), S)
    
    B <- matrix(0, nrow = N, ncol = L * dim_sm) 
    # Loop using the integer index to assign X_P blocks
    for (l in 1:L) {
    
      # Identify rows belonging to the current level 'l'
      row_indices <- which(df$lobe == l)
      
      # Skip level if no observations belong to it (e.g., if L includes an unused level)
      if (length(row_indices) == 0) { next }
      
      # Define the column span for the l-th smooth function
      col_span <- ( (l - 1) * dim_sm + 1 ) : ( l * dim_sm )
      
      # Assign the relevant rows of X_P directly to the correct block of B
      B[row_indices, col_span] <- X_P[row_indices, ]
    }

  }
  S_inv <- solve(S)
  S_0_inv <- solve(S_0)

  # Adjust dim(NS) for bookkeeping purposes in NIMBLE
  if(absorb_con == T) {
    dim_0 <- dim_0 + 1
    X_0 <- cbind(1, X_0)
  }
  
  # True spline coefficients
  alpha_true <- matrix(alpha_true, ncol = 1)
  beta_true <- t(mvtnorm::rmvnorm(n = 1, sigma = (tau_true^2)*S_inv))

  # Dimensions of spline components
  cat(sprintf("\n--- k=%i, m=c(%i,%i) ---\n", K, d, M))
  cat("dim N(S):", dim_0, "\n")
  cat("X_0 dim:", if (is.null(X_0)) "NULL" else paste(dim(X_0), collapse=" x "), "\n")
  cat("B=X_P  dim:", if (is.null(X_P)) "NULL" else paste(dim(B), collapse=" x "), "\n")
  cat("length(S):", length(S), "; S[[1]] dim:", paste(dim(S), collapse=" x "), "\n")
  
  # True smoother (sign flip ensure decreasing smoother as age increases)
  smooth_age <- as.vector(X_0 %*% alpha_true + B %*% beta_true)
  
  # Simulated (untransformed) hCT
  hCT <-
    smooth_age + theta_vec + #delta_vec*age + 
    epsilon
  
  df <- cbind(df, data.frame(hCT, smooth_age))
  
  smoother <- df %>%
    group_by(ROI, age) %>%
    summarise(smooth_age = mean(smooth_age), .groups = "drop")
  
  return(list(sc = sc,
              sim_df = df,
              smoother = smoother,
              beta_true = beta_true,
              X = X_0,
              B = B,
              S = S,
              dim_0 = dim_0,
              P = dim_sm,
              L = L,
              idx_sm = idx_sm))
}

#
sim_list <- simulate_CT(n_subjects, n_timepoints, n_ROI, age_range)
sc <- sim_list$sc
B <- sim_list$B
X <- sim_list$X
S <- sim_list$S
dim_0 <- sim_list$dim_0
P <- ncol(B)   # all lobes (L x per-lobe P)
dim_bs <- dim_0 + P
L <- sim_list$L
idx_sm <- sim_list$idx_sm

# 
sim_df <- sim_list$sim_df
smoother <- sim_list$smoother
sim_df$hCT_sc <- scale(sim_df$hCT)
hCT_center <- attr(sim_df$hCT_sc, 'scaled:center')
hCT_scale <- attr(sim_df$hCT_sc, 'scaled:scale')
sim_df$hCT_sc <- as.numeric(sim_df$hCT_sc)

beta_true <- sim_list$beta_true
rm(sim_list)

# Plot of simulated trajectories
plt <- ggplot(sim_df) +
  facet_wrap(~ROI) +
  geom_line(aes(x=age, y=hCT, group=subject), alpha = transpar) +
  geom_point(aes(x=age, y=hCT, group=subject), alpha = transpar, size = 0.3) +
  geom_line(data = smoother,
            aes(x=age, y=smooth_age), 
            linewidth = 1.3, alpha = 1, color = 'darkgreen') +
  theme_bw() +
  labs(x = "Age", y = "hCT", title = "Simulated CT Trajectories")
print(plt)
