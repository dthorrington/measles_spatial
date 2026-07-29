# ==============================================================================
# Conditional Autoregressive (CAR) Spatial Model Script (Corrected)
# ==============================================================================

library(sf)
library(spdep)
library(tidyverse)
library(CARBayes)

# 1. Ensure departmental data, observed counts, and offsets are loaded
if (!exists("france_dept_projected")) {
  source("09_NegBin.R")
}

# Ensure area_km2 and modeling variables are strictly numeric vectors
france_dept_projected$area_km2 <- as.numeric(st_area(france_dept_projected)) / 1e6
france_dept_projected$observed_counts <- as.numeric(unlist(france_dept_projected$observed_counts))
france_dept_projected$pop_density <- as.numeric(unlist(france_dept_projected$pop_density))
france_dept_projected$coverage <- as.numeric(unlist(france_dept_projected$coverage))

# 2. Construct binary adjacency matrix for CAR model from spatial neighbors
nb <- poly2nb(france_dept_projected)
W <- nb2mat(nb, style = "B", zero.policy = TRUE)

# 3. Fit the Leroux CAR model using MCMC
set.seed(42)
car_model <- CARBayes::S.CARleroux(
  formula = observed_counts ~ log(pop_density) + coverage + offset(log(area_km2)),
  family = "poisson",
  data = france_dept_projected,
  W = W,
  burnin = 20000,
  n.sample = 100000,
  thin = 10
)

print(car_model)

# 4. Extract fitted values and compute residuals for spatial diagnostics
france_dept_projected$car_fitted <- car_model$fitted.values
france_dept_projected$car_pearson_res <- (france_dept_projected$observed_counts - france_dept_projected$car_fitted) / 
  sqrt(pmax(france_dept_projected$car_fitted, 1e-6))

# 5. Re-test spatial autocorrelation on CAR model residuals
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)
car_moran <- spdep::moran.test(france_dept_projected$car_pearson_res, lw, zero.policy = TRUE)
print(car_moran)