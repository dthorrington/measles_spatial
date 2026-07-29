# ==============================================================================
# Profile Likelihood Analysis for Susceptibility Exponent (gamma)
# ==============================================================================

library(sf)
library(spatstat)
library(tidyverse)
library(ggplot2)

# Define modified likelihood function accepting a fixed gamma parameter
profile_hawkes_loglik <- function(theta, fixed_gamma, data, window, t_lim) {
  mu0   <- exp(theta[1])
  alpha <- exp(theta[2])
  beta  <- exp(theta[3])
  sigma <- exp(theta[4])
  gamma <- fixed_gamma
  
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

# Define grid of gamma values to test
gamma_grid <- seq(0.1, 3.0, by = 0.2)
profile_results <- data.frame(
  gamma = gamma_grid, 
  neg_loglik = NA_real_, 
  converged = NA
)

study_owin <- as.owin(st_bbox(france_cases_merged))
initial_params <- c(
  log_mu0   = log(0.005),
  log_alpha = log(0.3),
  log_beta  = log(1 / 12),
  log_sigma = log(15.0)
)

cat("Running profile likelihood grid search across gamma values...\n")

for (k in seq_along(gamma_grid)) {
  g_val <- gamma_grid[k]
  cat("Evaluating fixed gamma =", g_val, "\n")
  
  fit_profile <- tryCatch({
    optim(
      par = initial_params,
      fn = profile_hawkes_loglik,
      fixed_gamma = g_val,
      data = empirical_measles_cases,
      window = study_owin,
      t_lim = c(0, 365),
      method = "L-BFGS-B",
      lower = c(-12, -4, log(1/30), log(2.0)),
      upper = c(  2,  2, log(1/3),  log(80.0)),
      control = list(maxit = 200)
    )
  }, error = function(e) NULL)
  
  if (!is.null(fit_profile)) {
    profile_results$neg_loglik[k] <- fit_profile$value
    profile_results$converged[k] <- (fit_profile$convergence == 0)
  }
}

# Generate profile log-likelihood visualization
p_profile <- ggplot(profile_results, aes(x = gamma, y = -neg_loglik)) +
  geom_line(color = "#2b5c8f", linewidth = 1) +
  geom_point(aes(color = converged), size = 2) +
  scale_color_manual(values = c("TRUE" = "#2b5c8f", "FALSE" = "#d95f02")) +
  theme_minimal() +
  labs(
    title = "Profile Log-Likelihood Curve for Susceptibility Exponent (gamma)",
    subtitle = "Constrained maximum log-likelihood across a fixed grid of gamma",
    x = "Susceptibility Exponent (gamma)",
    y = "Profile Log-Likelihood",
    color = "Converged",
    caption = "Source: Departmental Surveillance Pipeline"
  ) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "bottom")

print(p_profile)
ggsave("gamma_profile_likelihood.png", plot = p_profile, width = 8, height = 5, dpi = 300)