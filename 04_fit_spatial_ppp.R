# ==============================================================================
# Purely Spatial Covariate-Informed Point Process Model Pipeline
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

study_owin <- as.owin(st_bbox(france_cases_merged))

# Scale down population density to balance numerical optimization scale
scaling_factor <- 10000 
pop_density_im$v <- pop_density_im$v / scaling_factor

# ------------------------------------------------------------------------------
# Risk-Weighted Spatial Disaggregation (Spatial Coordinates Only)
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

spatial_measles_cases <- bind_rows(simulated_points_list)
cat("Generated", nrow(spatial_measles_cases), "spatial risk-weighted cases.\n")

# ------------------------------------------------------------------------------
# Spatial Poisson Point Process Negative Log-Likelihood Function
# ------------------------------------------------------------------------------
spatial_ppp_loglik <- function(theta, data, window) {
  mu0   <- exp(theta[1])
  gamma <- 1.0 # Fixed linear susceptibility assumption
  
  n <- nrow(data)
  x <- data$x
  y <- data$y
  
  case_ppp <- ppp(x, y, window = window)
  local_pop <- safelookup(pop_density_im, case_ppp)
  local_cov <- safelookup(mmr_coverage_im, case_ppp)
  
  local_pop[is.na(local_pop)] <- mean(pop_density_im$v, na.rm = TRUE)
  local_cov[is.na(local_cov)] <- 0.90
  
  susceptible_fraction <- pmax(1.0 - local_cov, 1e-4)
  lambda_spatial <- mu0 * local_pop * (susceptible_fraction ^ gamma)
  
  log_intensity_sum <- sum(log(pmax(lambda_spatial, 1e-12)))
  
  dx_res <- pop_density_im$xstep
  dy_res <- pop_density_im$ystep
  spatial_integral <- sum(pop_density_im$v * (pmax(1.0 - mmr_coverage_im$v, 1e-4) ^ gamma), na.rm = TRUE) * dx_res * dy_res
  
  integrated_intensity <- mu0 * spatial_integral / (1000^2)
  
  return(-(log_intensity_sum - integrated_intensity))
}

cat("Calibrating spatial Poisson point process model...\n")

initial_params <- c(log_mu0 = log(0.01))

fit_spatial <- optim(
  par = initial_params,
  fn = spatial_ppp_loglik,
  data = spatial_measles_cases,
  window = study_owin,
  method = "L-BFGS-B",
  lower = c(-15),
  upper = c(5),
  control = list(trace = 1, maxit = 200)
)

spatial_results <- data.frame(
  Parameter = "Baseline Spatial Rate (mu_0)",
  Estimate = exp(fit_spatial$par[1])
)

print(spatial_results)