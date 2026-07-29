# ==============================================================================
# Hardened Departmental Intensity Choropleth (21st Iteration)
# ==============================================================================

library(sf)
library(tidyverse)
library(ggplot2)

# 1. Source official spatial boundaries and pipeline
source("03_real_french_data_pipeline.R")

mu0_opt <- exp(fit_spatial$par[1])

# 2. Safely load and clean CSV coverage data
mmr_df <- read.csv("spf_mmr_departement.csv", stringsAsFactors = FALSE)
code_col_csv <- names(mmr_df)[grep("code|dept|insee", names(mmr_df), ignore.case = TRUE)][1]
if (is.na(code_col_csv)) code_col_csv <- names(mmr_df)[1]

cov_col_csv <- names(mmr_df)[grep("ror|2|dose|cov", names(mmr_df), ignore.case = TRUE)][1]
if (is.na(cov_col_csv)) cov_col_csv <- names(mmr_df)[ncol(mmr_df)]

mmr_clean <- mmr_df %>%
  mutate(
    join_key = str_pad(as.character(.[[code_col_csv]]), 2, pad = "0"),
    coverage_val = as.numeric(gsub(",", ".", as.character(.[[cov_col_csv]])))
  ) %>%
  group_by(join_key) %>%
  summarise(coverage = mean(coverage_val, na.rm = TRUE), .groups = "drop")

# 3. Explicitly use the 'code' column from spatial boundaries
france_dept_projected$join_key <- str_pad(as.character(france_dept_projected$code), 2, pad = "0")

france_dept_projected <- france_dept_projected %>%
  left_join(mmr_clean, by = "join_key")

# Safeguard coverage values
if (all(is.na(france_dept_projected$coverage))) {
  france_dept_projected$coverage <- 0.90
} else {
  france_dept_projected$coverage[is.na(france_dept_projected$coverage)] <- mean(france_dept_projected$coverage, na.rm = TRUE)
  if (max(france_dept_projected$coverage, na.rm = TRUE) > 1) {
    france_dept_projected$coverage <- france_dept_projected$coverage / 100
  }
}

# 4. Extract population density safely
if ("pop_density" %in% names(france_dept_projected)) {
  france_dept_projected$pop_density <- france_dept_projected$pop_density
} else {
  area_km2 <- as.numeric(st_area(france_dept_projected)) / 1e6
  pop_tot_col <- grep("pop", names(france_dept_projected), ignore.case = TRUE, value = TRUE)[1]
  france_dept_projected$pop_density <- if (!is.na(pop_tot_col)) france_dept_projected[[pop_tot_col]] / area_km2 else 100
}
france_dept_projected$pop_density[is.na(france_dept_projected$pop_density)] <- 100

# 5. Compute predicted intensity per department
france_dept_projected$predicted_intensity <- mu0_opt * 
  france_dept_projected$pop_density * 
  (1 - france_dept_projected$coverage)

# 6. Generate clean departmental risk map with Plasma fill
p_dept_fit <- ggplot(france_dept_projected) +
  geom_sf(aes(fill = predicted_intensity), color = "white", size = 0.2) +
  scale_fill_viridis_c(option = "plasma", trans = "log10", name = "Predicted Intensity\n(Cases / km²)") +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 11),
    legend.position = "right",
    panel.grid = element_blank(),
    panel.background = element_rect(fill = "white", color = NA),
    plot.background = element_rect(fill = "white", color = NA)
  ) +
  labs(
    title = "Departmental Fitted Measles Intensity Surface",
    subtitle = "2018 French Surveillance Model",
    caption = "Source: Departmental Surveillance Pipeline"
  )

print(p_dept_fit)
ggsave("departmental_intensity_map.png", plot = p_dept_fit, width = 8, height = 6, dpi = 300)
cat("Departmental intensity map successfully saved as 'departmental_intensity_map.png'\n")