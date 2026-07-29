# ==============================================================================
# Hawkes Model Residual Diagnostics and Goodness-of-Fit
# ==============================================================================

library(tidyverse)
library(ggplot2)

# Extract optimal parameters from fitted model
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

# Re-calculate fitted conditional intensities for all events
lambda_fitted <- numeric(n)
for (i in 1:n) {
  if (i == 1) {
    lambda_fitted[1] <- mu_i[1]
  } else {
    dt <- t[i] - t[1:(i - 1)]
    dx <- x[i] - x[1:(i - 1)]
    dy <- y[i] - y[1:(i - 1)]
    
    g_t  <- beta_est * exp(-beta_est * dt)
    f_xy <- (1 / (2 * pi * sigma_est^2)) * exp(-(dx^2 + dy^2) / (2 * sigma_est^2))
    
    lambda_fitted[i] <- mu_i[i] + alpha_est * susceptible_fraction[i] * sum(g_t * f_xy)
  }
}

diagnostic_df <- empirical_measles_cases %>%
  mutate(
    fitted_intensity = lambda_fitted,
    residual = 1 / fitted_intensity
  )

# Temporal Residual Plot (Cumulative Compensator check)
p_diag <- ggplot(diagnostic_df, aes(x = t, y = fitted_intensity)) +
  geom_point(alpha = 0.4, color = "#2b5c8f", size = 1) +
  theme_minimal() +
  labs(
    title = "Fitted Conditional Intensity Across Surveillance Period",
    subtitle = "Event-level intensity ($\\lambda_i$) over 2018 epidemic timeline",
    x = "Day of Year",
    y = "Conditional Intensity",
    caption = "Source: Calibrated Hawkes Model Diagnostics"
  ) +
  theme(plot.title = element_text(face = "bold", size = 11))

print(p_diag)
ggsave("hawkes_intensity_diagnostics.png", plot = p_diag, width = 8, height = 5, dpi = 300)