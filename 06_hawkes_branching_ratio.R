# ==============================================================================
# Hawkes Branching Ratio and Background vs. Triggered Attribution
# ==============================================================================

library(tidyverse)

# Extract optimal parameters
theta_opt <- fit_empirical$par
mu0_est   <- exp(theta_opt[1])
alpha_est <- exp(theta_opt[2])
beta_est  <- exp(theta_opt[3])
sigma_est <- exp(theta_opt[4])

n <- nrow(empirical_measles_cases)
x <- empirical_measles_cases$x
y <- empirical_measles_cases$y
t <- empirical_measles_cases$t

case_ppp <- ppp(x, y, window = study_owin)
local_pop <- safelookup(pop_density_im, case_ppp)
local_cov <- safelookup(mmr_coverage_im, case_ppp)

local_pop[is.na(local_pop)] <- mean(pop_density_im$v, na.rm = TRUE)
local_cov[is.na(local_cov)] <- 0.90

susceptible_fraction <- pmax(1.0 - local_cov, 1e-4)
mu_i <- mu0_est * local_pop * susceptible_fraction

background_prob <- numeric(n)
triggered_prob  <- numeric(n)

for (i in 1:n) {
  if (i == 1) {
    lambda_i <- mu_i[1]
    background_prob[1] <- 1.0
    triggered_prob[1]  <- 0.0
  } else {
    dt <- t[i] - t[1:(i - 1)]
    dx <- x[i] - x[1:(i - 1)]
    dy <- y[i] - y[1:(i - 1)]
    
    g_t  <- beta_est * exp(-beta_est * dt)
    f_xy <- (1 / (2 * pi * sigma_est^2)) * exp(-(dx^2 + dy^2) / (2 * sigma_est^2))
    
    trigger_sum <- alpha_est * susceptible_fraction[i] * sum(g_t * f_xy)
    lambda_i <- mu_i[i] + trigger_sum
    
    background_prob[i] <- mu_i[i] / lambda_i
    triggered_prob[i]  <- trigger_sum / lambda_i
  }
}

attribution_summary <- data.frame(
  Component = c("Background (Exogenous)", "Triggered (Endogenous)"),
  Mean_Probability = c(mean(background_prob), mean(triggered_prob)),
  Percentage = c(mean(background_prob) * 100, mean(triggered_prob) * 100)
)

print(attribution_summary)

# Calculate overall branching ratio (expected secondary cases per case)
# For an exponential temporal kernel, the expected branching ratio is alpha / beta
branching_ratio <- alpha_est / beta_est
cat(sprintf("\nEstimated Branching Ratio (alpha / beta): %.4f\n", branching_ratio))