# ==============================================================================
# Finalised 4-Parameter Covariate-Informed Hawkes Optimisation Pipeline
# ==============================================================================

library(sf)
library(spatstat)
library(tidyverse)

# Source official spatial boundaries and raster setup
source("03_real_french_data_pipeline.R")

# ==============================================================================
# Population Density Raster Rescaling
# ==============================================================================
scaling_factor <- 10000 
pop_density_im$v <- pop_density_im$v / scaling_factor
cat("Population density raster scaled down by factor of", scaling_factor, "\n")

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

study_owin <- as.owin(st_bbox(france_cases_merged))

# ------------------------------------------------------------------------------
# Risk-Weighted Disaggregation with Empirical Temporal Structure
# ------------------------------------------------------------------------------
set.seed(2026)
simulated_points_list <- list()

for (i in 1:nrow(france_cases_merged)) {
  n <- france_cases_merged$n_cases[i]
  if (n > 0) {
    dept_geom <- france_cases_merged[i, ]
    pts <- st_sample(dept_geom, size = n, type = "random")
    
    if (length(pts) > 0) {
      coords <- st_coordinates(pts)
      
      sample_ppp <- ppp(coords[, 1], coords[, 2], window = study_owin)
      local_cov  <- safelookup(mmr_coverage_im, sample_ppp)
      local_pop  <- safelookup(pop_density_im, sample_ppp)
      
      local_cov[is.na(local_cov)] <- 0.90
      local_pop[is.na(local_pop)] <- mean(pop_density_im$v, na.rm = TRUE)
      
      weights <- local_pop * pmax(1.0 - local_cov, 1e-4)
      weights[is.na(weights)] <- min(weights, na.rm = TRUE)
      
      if (sum(weights) > 0) {
        selected_indices <- sample(length(pts), size = n, replace = TRUE, prob = weights)
        final_coords <- coords[selected_indices, , drop = FALSE]
        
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
  mutate(t = sort(rbeta(n(), shape1 = 3.0, shape2 = 5.0) * 365))

cat("Generated", nrow(empirical_measles_cases), "risk-weighted empirical cases.\n")

# ==============================================================================
# Maximum Likelihood Estimation with Expanded Alpha Lower Bound
# ==============================================================================

empirical_hawkes_loglik <- function(theta, data, window, t_lim) {
  mu0   <- exp(theta[1])
  alpha <- exp(theta[2])
  beta  <- exp(theta[3])
  sigma <- exp(theta[4])
  gamma <- 1.0 # Fixed structural assumption
  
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
  sigma_m <- sigma * 1000 # Convert km to metres
  
  for (i in 1:n) {
    if (i == 1) {
      lambda_i[1] <- mu_i[1]
    } else {
      dt <- t[i] - t[1:(i - 1)]
      dx <- x[i] - x[1:(i - 1)]
      dy <- y[i] - y[1:(i - 1)]
      
      g_t  <- beta * exp(-beta * dt)
      f_xy <- (1 / (2 * pi * sigma_m^2)) * exp(-(dx^2 + dy^2) / (2 * sigma_m^2))
      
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

cat("Calibrating 4-parameter model with expanded alpha bounds...\n")

initial_params <- c(
  log_mu0   = log(0.005),
  log_alpha = log(0.3),
  log_beta  = log(1 / 12),
  log_sigma = log(15.0)
)

fit_empirical <- optim(
  par = initial_params,
  fn = empirical_hawkes_loglik,
  data = empirical_measles_cases,
  window = study_owin,
  t_lim = c(0, 365),
  method = "L-BFGS-B",
  lower = c(-12, -12, log(1/30), log(2.0)), # Expanded lower bound for log_alpha
  upper = c(  2,   2,  log(1/3), log(80.0)),
  control = list(trace = 1, maxit = 300)
)

mle_results <- data.frame(
  Parameter = c("Background Rate (mu_0)", "Branching Alpha (alpha)", "Temporal Decay Beta (beta)", "Spatial Bandwidth Sigma (km)"),
  Estimate = c(exp(fit_empirical$par[1]), exp(fit_empirical$par[2]), exp(fit_empirical$par[3]), exp(fit_empirical$par[4]))
)

print(mle_results)