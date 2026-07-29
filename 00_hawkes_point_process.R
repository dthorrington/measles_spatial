# ==============================================================================
# Spatio-Temporal Hawkes Process Pipeline for Measles Notifications
# Framework: spatstat (Spatial Infra) + stpp (Space-Time Point Process Analysis)
# ==============================================================================

# ------------------------------------------------------------------------------
# 1. Dependencies & Environment Setup
# ------------------------------------------------------------------------------
library(spatstat)
library(stpp)
library(sf)
library(tidyverse)
library(lubridate)

# ------------------------------------------------------------------------------
# 2. Data Formatting & Spatial-Temporal Objects
# ------------------------------------------------------------------------------
# Input data structure: data.frame with columns (x, y, t)
# x, y: Projected coordinates (e.g., UTM in metres or kilometres)
# t: Time in days from observation origin t_0

set.seed(42)
n_obs <- 300
observation_window <- owin(xrange = c(0, 100), yrange = c(0, 100))
time_span <- c(0, 365) # 1-year surveillance window

# Synthetic example dataset representing cases
measles_data <- data.frame(
  x = runif(n_obs, 10, 90),
  y = runif(n_obs, 10, 90),
  t = sort(runif(n_obs, 0, 365))
)

# Convert to spatstat ppp object (2D spatial point pattern with time marks)
measles_ppp <- ppp(
  x = measles_data$x,
  y = measles_data$y,
  window = observation_window,
  marks = measles_data$t
)

# Convert to stpp 3dpoints object for space-time diagnostic routines
measles_stpp <- as.3dpoints(measles_data$x, measles_data$y, measles_data$t)

# ------------------------------------------------------------------------------
# 3. Background Spatial Intensity Estimation (\mu(x,y))
# ------------------------------------------------------------------------------
# Non-parametric estimation of spatial baseline risk using adaptive/fixed 2D 
# kernel density smoothing on historical cases or population density.

spatial_kernel <- density.ppp(measles_ppp, sigma = bw.diggle(measles_ppp), positive = TRUE)
bg_spatial_im <- as.im(spatial_kernel)

# Normalise spatial density over study region S
bg_spatial_norm <- bg_spatial_im / integral(bg_spatial_im)

# Interpolation helper for spatial lookup
eval_bg_spatial <- function(x_vec, y_vec) {
  safelookup(bg_spatial_norm, ppp(x_vec, y_vec, window = observation_window))
}

# ------------------------------------------------------------------------------
# 4. Hawkes Conditional Intensity & Exact Log-Likelihood Function
# ------------------------------------------------------------------------------
# Parameter vector (log-transformed for unconstrained optimization):
# theta = c(log_mu0, log_alpha, log_beta, log_sigma)
# mu0   : Background intensity scalar
# alpha : Self-excitation magnitude / jump size
# beta  : Temporal decay rate (days^-1)
# sigma : Spatial kernel bandwidth (spatial distance units)

hawkes_neg_loglik <- function(theta, data, window, t_lim) {
  mu0   <- exp(theta[1])
  alpha <- exp(theta[2])
  beta  <- exp(theta[3])
  sigma <- exp(theta[4])
  
  n <- nrow(data)
  x <- data$x
  y <- data$y
  t <- data$t
  
  # Baseline spatial contribution at case coordinates
  mu_i <- mu0 * eval_bg_spatial(x, y)
  
  # Calculate conditional intensity \lambda(t_i, x_i, y_i)
  lambda_i <- numeric(n)
  
  for (i in 1:n) {
    if (i == 1) {
      lambda_i[1] <- mu_i[1]
    } else {
      # Antecedent events j < i
      dt <- t[i] - t[1:(i - 1)]
      dx <- x[i] - x[1:(i - 1)]
      dy <- y[i] - y[1:(i - 1)]
      
      # Exponential temporal trigger kernel
      g_t <- beta * exp(-beta * dt)
      
      # 2D Isotropic Gaussian spatial trigger kernel
      f_xy <- (1 / (2 * pi * sigma^2)) * exp(-(dx^2 + dy^2) / (2 * sigma^2))
      
      # Superposition of self-exciting offspring
      lambda_i[i] <- mu_i[i] + alpha * sum(g_t * f_xy)
    }
  }
  
  # Sum of log-intensities
  log_intensity_sum <- sum(log(pmax(lambda_i, 1e-12)))
  
  # Integrated intensity \int_0^T \int_S \lambda(t, x, y) dx dy dt
  int_background <- mu0 * (t_lim[2] - t_lim[1])
  int_trigger    <- alpha * sum(1 - exp(-beta * (t_lim[2] - t)))
  
  integrated_intensity <- int_background + int_trigger
  
  # Negative log-likelihood
  return(-(log_intensity_sum - integrated_intensity))
}

# ------------------------------------------------------------------------------
# 5. Model Calibration via Maximum Likelihood Estimation (MLE)
# ------------------------------------------------------------------------------
initial_theta <- c(
  log_mu0   = log(0.2), 
  log_alpha = log(0.4), 
  log_beta  = log(1 / 14), # ~14-day temporal decay constant
  log_sigma = log(10.0)    # 10km spatial kernel radius
)

fit <- optim(
  par = initial_theta,
  fn = hawkes_neg_loglik,
  data = measles_data,
  window = observation_window,
  t_lim = time_span,
  method = "L-BFGS-B",
  control = list(trace = 1, maxit = 300)
)

# Extract estimated parameters
mle_params <- exp(fit$par)
names(mle_params) <- c("mu0", "alpha", "beta", "sigma")
print(mle_params)

# Calculate Branching Ratio (\eta)
# \eta = \alpha represents the average number of secondary cases generated per primary case
branching_ratio <- mle_params["alpha"]
cat("Estimated Branching Ratio (\\eta):", round(branching_ratio, 3), "\n")

# ------------------------------------------------------------------------------
# 6. Spatio-Temporal Diagnostics & Second-Order Analysis (stpp)
# ------------------------------------------------------------------------------
# Define s.region as a 2-column matrix of bounding box vertices
s_region_matrix <- matrix(
  c(
    observation_window$xrange[1], observation_window$yrange[1],
    observation_window$xrange[2], observation_window$yrange[1],
    observation_window$xrange[2], observation_window$yrange[2],
    observation_window$xrange[1], observation_window$yrange[2],
    observation_window$xrange[1], observation_window$yrange[1]
  ),
  ncol = 2, 
  byrow = TRUE
)

# Estimate the Space-Time Inhomogeneous K-function (STIKhat)
stik_analysis <- STIKhat(
  xyt = measles_stpp,
  s.region = s_region_matrix,
  t.region = time_span,
  lambda = eval_bg_spatial(measles_data$x, measles_data$y) * mle_params["mu0"]
)

# Plot space-time inhomogeneous K-function using stpp's dedicated plotK function
plotK(stik_analysis)