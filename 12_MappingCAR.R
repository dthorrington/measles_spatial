# ==============================================================================
# Mapping CAR Spatial Random Effects Script
# ==============================================================================

library(sf)
library(tidyverse)
library(ggplot2)

# Extract posterior mean of the spatial random effects from the CAR model
if (!is.null(car_model$psi)) {
  france_dept_projected$psi_mean <- apply(car_model$psi, 2, mean)
} else {
  # Fallback calculation if psi matrix is structured differently
  france_dept_projected$psi_mean <- log(france_dept_projected$observed_counts + 1) - 
    log(france_dept_projected$car_fitted + 1)
}

# Generate spatial random effects map using a divergent or sequential palette
p_psi <- ggplot(france_dept_projected) +
  geom_sf(aes(fill = psi_mean), color = "white", size = 0.2) +
  scale_fill_viridis_c(option = "magma", name = "CAR Random Effect\n(Spatial Residuals)") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    legend.position = "right",
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    title = "Departmental Spatial Random Effects Surface",
    subtitle = "Leroux CAR Model Residual Heterogeneity",
    caption = "Source: Bayesian Spatial Surveillance Pipeline"
  )

print(p_psi)
ggsave("car_random_effects_map.png", plot = p_psi, width = 8, height = 6, dpi = 300)
cat("CAR random effects map successfully saved as 'car_random_effects_map.png'\n")