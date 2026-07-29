# ==============================================================================
# Model Performance and Spatial Diagnostic Comparison
# ==============================================================================

library(sf)
library(spdep)
library(tidyverse)
library(MASS)
library(CARBayes)

# 1. Fit baseline Poisson model to ensure all three models are available for comparison
poisson_model <- glm(
  observed_counts ~ log(pop_density) + coverage + offset(log(area_km2)),
  family = poisson,
  data = france_dept_projected
)

# Calculate Poisson Pearson residuals and Moran's I
france_dept_projected$pois_pearson_res <- residuals(poisson_model, type = "pearson")
pois_moran <- spdep::moran.test(france_dept_projected$pois_pearson_res, lw, zero.policy = TRUE)

# 2. Extract Goodness-of-Fit Metrics
# Frequentist Models (AIC)
pois_aic <- AIC(poisson_model)
pois_loglik <- as.numeric(logLik(poisson_model))

nb_aic <- AIC(nb_model)
nb_loglik <- as.numeric(logLik(nb_model))

# Bayesian Spatial Model (DIC / WAIC)
car_dic <- car_model$modelfit["DIC"]
car_waic <- car_model$modelfit["WAIC"]
car_loglik <- car_model$modelfit["LogLikelihood"]

# 3. Construct Comparative Data Frame
model_comparison <- data.frame(
  Model_Specification = c("Poisson GLM", "Negative Binomial GLM", "Leroux CAR (Bayesian)"),
  Log_Likelihood = round(c(pois_loglik, nb_loglik, car_loglik), 2),
  Information_Criterion = round(c(pois_aic, nb_aic, car_dic), 2), # AIC for GLMs, DIC for CAR
  Criterion_Type = c("AIC", "AIC", "DIC"),
  Residual_Morans_I = round(c(pois_moran$estimate[1], nb_moran$estimate[1], car_moran$estimate[1]), 3),
  Morans_p_value = signif(c(pois_moran$p.value, nb_moran$p.value, car_moran$p.value), 3)
)

print(model_comparison)
write.csv(model_comparison, "model_comparison_results.csv", row.names = FALSE)