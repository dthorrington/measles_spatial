# ==============================================================================
# Post-Processing: Residual Diagnostics and Spatial Autocorrelation
# ==============================================================================

library(sf)
library(spdep)
library(tidyverse)

# 1. Ensure departmental predictions and point cases are loaded
source("05_plot_spatial_ppp.R")

# 2. Aggregate observed point cases to departmental polygons
cases_sf <- st_as_sf(spatial_measles_cases, coords = c("x", "y"), crs = st_crs(france_dept_projected))
dep_id_col <- grep("code|dep|insee", names(france_dept_projected), ignore.case = TRUE, value = TRUE)[1]

joined_cases <- st_join(france_dept_projected, cases_sf, join = st_intersects)

observed_counts <- joined_cases %>%
  st_drop_geometry() %>%
  group_by(.data[[dep_id_col]]) %>%
  summarise(observed_cases = n(), .groups = "drop")

france_dept_projected <- france_dept_projected %>%
  left_join(observed_counts, by = dep_id_col) %>%
  mutate(observed_cases = replace_na(observed_cases, 0))

# 3. Compute expected cases and standardized Pearson residuals
department_area_km2 <- as.numeric(st_area(france_dept_projected)) / 1e6
france_dept_projected$expected_cases <- france_dept_projected$predicted_intensity * department_area_km2

france_dept_projected$pearson_res <- (france_dept_projected$observed_cases - france_dept_projected$expected_cases) / 
  sqrt(pmax(france_dept_projected$expected_cases, 1e-6))

# 4. Construct spatial weights matrix and execute Moran's I test
nb <- poly2nb(france_dept_projected)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

moran_res <- moran.test(france_dept_projected$pearson_res, lw, zero.policy = TRUE)
print(moran_res)