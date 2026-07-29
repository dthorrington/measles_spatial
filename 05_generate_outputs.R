# ==============================================================================
# Generation of Departmental MMR Coverage Map and Summary Table
# ==============================================================================

library(ggplot2)
library(sf)
library(tidyverse)

# Ensure the spatial pipeline has been run and france_dept_merged is loaded
if (!exists("france_dept_merged")) {
  source("03_real_french_data_pipeline.R")
}

# ------------------------------------------------------------------------------
# 1. Choropleth Map of Departmental 2-Dose MMR Coverage
# ------------------------------------------------------------------------------
cat("Generating departmental MMR coverage choropleth map...\n")

mmr_map <- ggplot(france_dept_merged) +
  geom_sf(aes(fill = mmr_coverage_2dose), color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(
    option = "plasma", 
    name = "2-Dose MMR\nCoverage",
    labels = scales::percent_format(accuracy = 1),
    limits = c(0.70, 1.0)
  ) +
  theme_minimal() +
  labs(
    title = "Sub-National 2-Dose MMR Vaccination Coverage by Department",
    subtitle = "Metropolitan France (Official Santé Publique France Baseline)",
    caption = "Source: Santé Publique France departmental surveillance data"
  ) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 12)
  )

print(mmr_map)

# Save high-resolution map to file
ggsave("france_mmr_coverage_map.png", plot = mmr_map, width = 8, height = 7, dpi = 300)
cat("Map successfully rendered and saved to 'france_mmr_coverage_map.png'.\n")

# ------------------------------------------------------------------------------
# 2. Tabular Summary of Departmental Coverage
# ------------------------------------------------------------------------------
cat("Constructing departmental summary table...\n")

coverage_summary_table <- france_dept_merged %>%
  st_drop_geometry() %>%
  select(
    Code = code, 
    Department = nom, 
    `MMR Coverage (2nd Dose)` = mmr_coverage_2dose, 
    `Population Density (per km²)` = population_density
  ) %>%
  mutate(
    `MMR Coverage (2nd Dose)` = round(`MMR Coverage (2nd Dose)`, 4),
    `Population Density (per km²)` = round(`Population Density (per km²)`, 1)
  ) %>%
  arrange(`MMR Coverage (2nd Dose)`)

# Print the 10 departments with the lowest coverage to the console
cat("\n--- 10 Departments with Lowest 2-Dose MMR Coverage ---\n")
print(head(coverage_summary_table, 10))

# Export full table to CSV
write.csv(coverage_summary_table, "french_departmental_mmr_summary.csv", row.names = FALSE)
cat("\nFull summary table exported to 'french_departmental_mmr_summary.csv'.\n")