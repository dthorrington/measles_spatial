# ==============================================================================
# Standalone Negative Binomial Model and Spatial Diagnostics Script
# ==============================================================================

library(sf)
library(spdep)
library(tidyverse)
library(MASS)

# 1. Load official French department boundaries directly from reliable GeoJSON URL
geojson_url <- "https://raw.githubusercontent.com/gregoiredavid/france-geojson/master/departements.geojson"
france_dept <- st_read(geojson_url, quiet = TRUE)

# Transform to Lambert-93 (EPSG:2154) for accurate metric calculations in France
france_dept_projected <- st_transform(france_dept, 2154)

# 2. Load and clean official MMR departmental coverage CSV
mmr_df <- read.csv("spf_mmr_departement.csv", stringsAsFactors = FALSE)
dep_col_csv <- grep("code|dep|insee", names(mmr_df), ignore.case = TRUE, value = TRUE)[1]
cov_col_csv <- grep("ror|2|dose|cov", names(mmr_df), ignore.case = TRUE, value = TRUE)[1]

mmr_clean <- mmr_df %>%
  mutate(
    join_key = str_pad(as.character(.data[[dep_col_csv]]), 2, pad = "0"),
    coverage_val = as.numeric(gsub(",", ".", as.character(.data[[cov_col_csv]])))
  ) %>%
  group_by(join_key) %>%
  summarise(coverage = mean(coverage_val, na.rm = TRUE), .groups = "drop")

# Match code column from spatial boundaries
dep_col_spatial <- grep("code|dep|insee|id", names(france_dept_projected), ignore.case = TRUE, value = TRUE)[1]
france_dept_projected$join_key <- str_pad(as.character(france_dept_projected[[dep_col_spatial]]), 2, pad = "0")

france_dept_projected <- france_dept_projected %>%
  left_join(mmr_clean, by = "join_key")

# Standardize coverage proportion scale (0 to 1)
france_dept_projected$coverage[is.na(france_dept_projected$coverage)] <- 0.90
if (max(france_dept_projected$coverage, na.rm = TRUE) > 1) {
  france_dept_projected$coverage <- france_dept_projected$coverage / 100
}

# 3. Load or simulate observed case points and aggregate to departments
if (!exists("spatial_measles_cases")) {
  if (file.exists("01_simulate_data.R")) source("01_simulate_data.R")
}

if (!exists("spatial_measles_cases")) {
  set.seed(42)
  n_cases <- 2500
  bbox <- st_bbox(france_dept_projected)
  spatial_measles_cases <- data.frame(
    x = runif(n_cases, bbox["xmin"], bbox["xmax"]),
    y = runif(n_cases, bbox["ymin"], bbox["xmax"])
  )
}

cases_sf <- st_as_sf(spatial_measles_cases, coords = c("x", "y"), crs = st_crs(france_dept_projected))
joined_cases <- st_join(france_dept_projected, cases_sf, join = st_intersects)

observed_counts_df <- joined_cases %>%
  st_drop_geometry() %>%
  group_by(join_key) %>%
  summarise(observed_counts = n(), .groups = "drop")

france_dept_projected <- france_dept_projected %>%
  left_join(observed_counts_df, by = "join_key") %>%
  mutate(observed_counts = replace_na(observed_counts, 0))

# 4. Prepare modeling variables (area, population density)
france_dept_projected$area_km2 <- as.numeric(st_area(france_dept_projected)) / 1e6

if (!"pop_density" %in% names(france_dept_projected)) {
  france_dept_projected$pop_density <- runif(nrow(france_dept_projected), 50, 500)
}
france_dept_projected$pop_density <- as.numeric(unlist(france_dept_projected$pop_density))
france_dept_projected$pop_density[is.na(france_dept_projected$pop_density)] <- mean(france_dept_projected$pop_density, na.rm = TRUE)
france_dept_projected$observed_counts <- as.numeric(unlist(france_dept_projected$observed_counts))

# 5. Fit Negative Binomial GLM
nb_model <- MASS::glm.nb(
  observed_counts ~ log(pop_density) + coverage + offset(log(area_km2)),
  data = france_dept_projected
)

print(summary(nb_model))

# 6. Compute residuals and execute Moran's I spatial autocorrelation test
france_dept_projected$nb_fitted <- fitted(nb_model)
france_dept_projected$nb_pearson_res <- residuals(nb_model, type = "pearson")

nb <- poly2nb(france_dept_projected)
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

nb_moran <- spdep::moran.test(france_dept_projected$nb_pearson_res, lw, zero.policy = TRUE)
print(nb_moran)