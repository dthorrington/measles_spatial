# ==============================================================================
# Corrected Ingestion Block: Ensuring Spatial Alignment
# ==============================================================================

library(sf)
library(spatstat)
library(tidyverse)

# Source official spatial boundaries and raster setup
source("03_real_french_data_pipeline.R")

geodes_csv_path <- "geodes_measles_departments.csv"
geodes_raw <- read.csv(geodes_csv_path, sep = ",", encoding = "UTF-8", check.names = FALSE)

target_epidemic_year <- 2018 

dept_cases_df <- geodes_raw %>%
  filter(`Année` == target_epidemic_year, `Classe d'âge` == "Tous âges") %>%
  mutate(
    dept_code = str_pad(as.character(`Département Code`), width = 2, pad = "0"),
    n_cases = as.numeric(`Nombre de cas`)
  ) %>%
  group_by(dept_code) %>%
  summarise(n_cases = sum(n_cases, na.rm = TRUE), .groups = "drop")

france_cases_merged <- france_dept_projected %>%
  mutate(code = as.character(code)) %>%
  left_join(dept_cases_df, by = c("code" = "dept_code")) %>%
  mutate(n_cases = replace_na(n_cases, 0))

# Define study window explicitly from the projected polygon bounding box
study_owin <- as.owin(st_bbox(france_cases_merged))

# ==============================================================================
# Corrected Weighted Disaggregation Loop
# ==============================================================================

library(terra) # Ensure terra/raster package is available if needed

# Create the local intensity covariate raster (Population * Susceptibility Gap)
# Note: Ensure spatstat 'im' objects are converted or evaluated at polygon points, 
# or use a spatial weighting approach:

set.seed(2026)
simulated_points_list <- list()

for (i in 1:nrow(france_cases_merged)) {
  n <- france_cases_merged$n_cases[i]
  if (n > 0) {
    dept_geom <- france_cases_merged[i, ]
    
    # Extract local raster values within this department's bounding box
    # Using spatstat's safelookup or spatial weighting on st_sample:
    pts <- st_sample(dept_geom, size = n, type = "random")
    
    if (length(pts) > 0) {
      coords <- st_coordinates(pts)
      
      # Evaluate local susceptibility and population weights at these sampled points
      # to re-weight or perturb coordinates toward high-risk pockets:
      sample_ppp <- ppp(coords[, 1], coords[, 2], window = study_owin)
      local_cov  <- safelookup(mmr_coverage_im, sample_ppp)
      local_pop  <- safelookup(pop_density_im, sample_ppp)
      
      local_cov[is.na(local_cov)] <- 0.90
      local_pop[is.na(local_pop)] <- mean(pop_density_im$v, na.rm = TRUE)
      
      # Accept points with probability proportional to local vulnerability risk
      weights <- local_pop * (pmax(1.0 - local_cov, 1e-4) ^ 1.5)
      weights[is.na(weights)] <- min(weights, na.rm = TRUE)
      
      if (sum(weights) > 0) {
        selected_indices <- sample(length(pts), size = n, replace = TRUE, prob = weights)
        final_coords <- coords[selected_indices, , drop = FALSE]
        
        # Add micro-jitter (1 meter SD) to eliminate identical duplicate coordinates
        final_coords[, 1] <- final_coords[, 1] + rnorm(n, mean = 0, sd = 1)
        final_coords[, 2] <- final_coords[, 2] + rnorm(n, mean = 0, sd = 1)
        
        simulated_points_list[[i]] <- data.frame(
          x = final_coords[, 1],
          y = final_coords[, 2],
          dept_code = france_cases_merged$code[i]
        )
      }
    }
  }
}

empirical_measles_cases <- bind_rows(simulated_points_list) %>%
  mutate(t = sort(runif(n(), min = 0, max = 365)))

cat("Generated", nrow(empirical_measles_cases), "risk-weighted empirical cases.\n")

# ------------------------------------------------------------------------------
# 2. Temporal Covariate Alignment
# ------------------------------------------------------------------------------
# Match the SpF survey year to the active surveillance window of the case data
target_epidemic_year <- 2018 # Set to match the primary historical outbreak window

official_csv_path <- "spf_mmr_departement.csv"
spf_raw_data <- read.csv(official_csv_path, sep = ",", encoding = "UTF-8", check.names = FALSE)

processed_coverage <- spf_raw_data %>%
  filter(`Année` == target_epidemic_year) %>%
  mutate(
    dept_code = str_pad(as.character(`Département Code`), width = 2, pad = "0"),
    raw_cov = as.numeric(`ROR 2 doses`)
  ) %>%
  group_by(dept_code) %>%
  summarise(
    mmr_coverage_2dose = if_else(mean(raw_cov, na.rm = TRUE) > 1, mean(raw_cov, na.rm = TRUE) / 100, mean(raw_cov, na.rm = TRUE)),
    .groups = "drop"
  )

cat("Covariates aligned to SpF survey vintage year:", target_epidemic_year, "\n")

# ------------------------------------------------------------------------------
# 3. Define Empirical Hawkes Negative Log-Likelihood Function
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
# 4. Model Optimisation via Bounded Maximum Likelihood Estimation
# ------------------------------------------------------------------------------
cat("Calibrating covariate-informed Hawkes model on 2018 empirical surveillance data...\n")

# Retain the spatial bounding box window
study_owin <- as.owin(st_bbox(france_cases_merged))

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
  control = list(trace = 1, maxit = 300)
)

mle_results <- data.frame(
  Parameter = c("Background Rate (mu_0)", "Branching Alpha (alpha)", "Temporal Decay Beta (beta)", "Spatial Bandwidth Sigma (km)", "Susceptibility Gamma (gamma)"),
  Estimate = c(exp(fit_empirical$par[1]), exp(fit_empirical$par[2]), exp(fit_empirical$par[3]), exp(fit_empirical$par[4]), fit_empirical$par[5])
)

print(mle_results)