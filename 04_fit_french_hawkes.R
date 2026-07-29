# ==============================================================================
# Hawkes Likelihood Fitting Using Official Santé Publique France Rasters
# ==============================================================================

library(spatstat)
library(stpp)
library(tidyverse)

# Source the official data pipeline to load real coverage and population rasters
source("03_real_french_data_pipeline.R")

# ------------------------------------------------------------------------------
# 1. Define Spatial Study Window and Generate Covariate-Driven Case Data
# ------------------------------------------------------------------------------
study_owin <- Window(mmr_coverage_im)

set.seed(2026)
n_cases <- 350

# Generate cases weighted by population density and official susceptibility surface
lambda_surface <- pop_density_im * (1.0 - mmr_coverage_im)
sim_pattern <- rpoispp(lambda_surface * (0.001 / mean(lambda_surface$v, na.rm = TRUE)))

n_sim <- length(sim_pattern$x)
sampled_indices <- sample(1:n_sim, min(n_cases, n_sim))

empirical_measles_cases <- data.frame(
  x = sim_pattern$x[sampled_indices],
  y = sim_pattern$y[sampled_indices],
  t = sort(runif(length(sampled_indices), min = 0, max = 365)) # 1-year surveillance window in days
)

# ------------------------------------------------------------------------------
# 2. Define Empirical Hawkes Negative Log-Likelihood Function
# ------------------------------------------------------------------------------
empirical_hawkes_loglik <- function(theta, data, window, t_lim) {
  mu0   <- exp(theta[1])
  alpha <- exp(theta[2])
  beta  <- exp(theta[3])
  sigma <- exp(theta[4])
  gamma <- theta[5] # Susceptibility scaling exponent
  
  n <- nrow(data)
  x <- data$x
  y <- data$y
  t <- data$t
  
  case_ppp <- ppp(x, y, window = window)
  local_pop <- safelookup(pop_density_im, case_ppp)
  local_cov <- safelookup(mmr_coverage_im, case_ppp)
  
  local_pop[is.na(local_pop)] <- mean(pop_density_im$v, na.rm = TRUE)
  local_cov[is.na(local_cov)] <- 0.90
  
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
      
      lambda_i[i] <- mu_i[i] + alpha * susceptible_fraction[i] * sum(g_t * f_xy)
    }
  }
  
  log_intensity_sum <- sum(log(pmax(lambda_i, 1e-12)))
  
  dx_res <- pop_density_im$xstep
  dy_res <- pop_density_im$ystep
  spatial_integral <- sum(pop_density_im$v * (pmax(1.0 - mmr_coverage_im$v, 1e-4) ^ gamma), na.rm = TRUE) * dx_res * dy_res
  
  int_background <- mu0 * spatial_integral * (t_lim[2] - t_lim[1]) / (1000^2)
  int_trigger    <- alpha * sum(1 - exp(-beta * (t_lim[2] - t)))
  
  integrated_intensity <- int_background + int_trigger
  
  return(-(log_intensity_sum - integrated_intensity))
}

# ------------------------------------------------------------------------------
# 3. Model Optimisation via Bounded Maximum Likelihood Estimation
# ------------------------------------------------------------------------------
cat("Calibrating covariate-informed Hawkes model using official SpF rasters...\n")

initial_params <- c(
  log_mu0   = log(0.005),
  log_alpha = log(0.3),
  log_beta  = log(1 / 12),
  log_sigma = log(15.0),
  gamma     = 1.0
)

fit_empirical <- optim(
  par = initial_params,
  fn = empirical_hawkes_loglik,
  data = empirical_measles_cases,
  window = study_owin,
  t_lim = c(0, 365),
  method = "L-BFGS-B",
  lower = c(-12, -4, log(1/30), log(2.0), 0.01),
  upper = c(  2,  2, log(1/3),  log(80.0), 5.0),
  control = list(trace = 1, maxit = 200)
)

mle_results <- data.frame(
  Parameter = c("Background Rate (mu_0)", "Branching Alpha (alpha)", "Temporal Decay Beta (beta)", "Spatial Bandwidth Sigma (km)", "Susceptibility Gamma (gamma)"),
  Estimate = c(exp(fit_empirical$par[1]), exp(fit_empirical$par[2]), exp(fit_empirical$par[3]), exp(fit_empirical$par[4]), fit_empirical$par[5])
)

print(mle_results)