# ==============================================================================
# Empirical Covariate-Informed Hawkes Process for Measles Outbreak Data
# ==============================================================================

library(spatstat)
library(stpp)
library(sf)
library(tidyverse)
library(terra)

# ------------------------------------------------------------------------------
# 1. Load Real-World Spatial Boundaries and MMR Coverage Data
# ------------------------------------------------------------------------------
# Example: Loading a spatial polygon file with a 'mmr_coverage' column 
# and 'population' column per administrative zone.
# regions_sf <- st_read("path_to_administrative_boundaries.shp")

# For demonstration, we construct a dummy spatial polygon data frame
set.seed(123)
study_window <- owin(xrange = c(0, 100), yrange = c(0, 100))

# Convert spatial polygon data into spatstat 'im' (image) objects for covariates
# In practice: rasterise or interpolating polygon attributes to a pixel grid
grid_resolution <- 100

# Ensure grid is sorted correctly by x and y
cov_grid <- cov_grid[order(cov_grid$x, cov_grid$y), ]

# Reshape vectors directly into matrices matching the grid dimensions
cov_matrix <- matrix(cov_grid$mmr_coverage, nrow = grid_resolution, ncol = grid_resolution)
pop_matrix <- matrix(cov_grid$pop_density, nrow = grid_resolution, ncol = grid_resolution)

# Construct spatstat 'im' objects explicitly providing pixel dimensions and window
mmr_coverage_im <- im(
  cov_matrix, 
  xcol = seq(0, 100, length.out = grid_resolution), 
  yrow = seq(0, 100, length.out = grid_resolution)
)

pop_density_im <- im(
  pop_matrix, 
  xcol = seq(0, 100, length.out = grid_resolution), 
  yrow = seq(0, 100, length.out = grid_resolution)
)

# ------------------------------------------------------------------------------
# 2. Ingest Case Line-List Data
# ------------------------------------------------------------------------------
# Real-world line-list: must contain spatial coordinates (x, y) and symptom onset date (t)
n_cases <- 450
empirical_cases <- data.frame(
  x = runif(n_cases, 5, 95),
  y = runif(n_cases, 5, 95),
  t = sort(runif(n_cases, 0, 365)) # Days over a 1-year surveillance period
)

# ------------------------------------------------------------------------------
# 3. Modified Likelihood Incorporating Susceptibility
# ------------------------------------------------------------------------------
# Parameter vector: theta = c(log_mu0, log_alpha, log_beta, log_sigma, log_gamma)
# log_gamma modulates the impact of local susceptibility (1 - MMR Coverage)

empirical_hawkes_loglik <- function(theta, data, window, t_lim) {
  mu0   <- exp(theta[1])
  alpha <- exp(theta[2])
  beta  <- exp(theta[3])
  sigma <- exp(theta[4])
  gamma <- theta[5] # Susceptibility scaling parameter
  
  n <- nrow(data)
  x <- data$x
  y <- data$y
  t <- data$t
  
  # Evaluate local population density and susceptible fraction at case points
  case_ppp <- ppp(x, y, window = window)
  local_pop <- safelookup(pop_density_im, case_ppp)
  local_cov <- safelookup(mmr_coverage_im, case_ppp)
  
  # Effective baseline vulnerability: scaled by unvaccinated proportion (1 - coverage)
  susceptible_fraction <- pmax(1.0 - local_cov, 1e-4)
  mu_i <- mu0 * local_pop * (susceptible_fraction ^ gamma)
  
  lambda_i <- numeric(n)
  
  for (i in 1:n) {
    if (i == 1) {
      lambda_i[1] <- mu_i[1]
    } else {
      dt <- t[i] - t[1:(i - 1)]
      dx <- x[i] - x[1:(i - 1)]
      dy <- y[i] - y[1:(i - 1)]
      
      g_t  <- beta * exp(-beta * dt)
      f_xy <- (1 / (2 * pi * sigma^2)) * exp(-(dx^2 + dy^2) / (2 * sigma^2))
      
      # Offspring transmission also modulated by local susceptibility
      lambda_i[i] <- mu_i[i] + alpha * susceptible_fraction[i] * sum(g_t * f_xy)
    }
  }
  
  log_intensity_sum <- sum(log(pmax(lambda_i, 1e-12)))
  
  # Integrated intensity approximation over space-time domain
  int_background <- mu0 * (t_lim[2] - t_lim[1]) * sum(local_pop * susceptible_fraction ^ gamma) / grid_resolution^2
  int_trigger    <- alpha * sum(1 - exp(-beta * (t_lim[2] - t)))
  
  integrated_intensity <- int_background + int_trigger
  
  return(-(log_intensity_sum - integrated_intensity))
}

# ------------------------------------------------------------------------------
# 4. Calibration
# ------------------------------------------------------------------------------
initial_params <- c(
  log_mu0   = log(0.01),
  log_alpha = log(0.5),
  log_beta  = log(1 / 12), # 12-day generation interval proxy
  log_sigma = log(8.0),    # 8km transmission kernel
  gamma     = 1.0          # linear susceptibility scaling
)

fit_empirical <- optim(
  par = initial_params,
  fn = empirical_hawkes_loglik,
  data = empirical_cases,
  window = study_window,
  t_lim = c(0, 365),
  method = "L-BFGS-B",
  lower = c(-10, -5, log(1/30), log(0.5), 0.01), # Bounds for mu0, alpha, beta, sigma, gamma
  upper = c( 10,  2, log(1/2),  log(50.0), 5.0),
  control = list(trace = 1, maxit = 300)
)

print(exp(fit_empirical$par[1:4]))
print(fit_empirical$par[5])