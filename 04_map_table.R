library(ggplot2)
library(sf)

# Render choropleth map using the merged spatial data frame
ggplot(france_dept_merged) +
  geom_sf(aes(fill = mmr_coverage_2dose), color = "white", linewidth = 0.2) +
  scale_fill_viridis_c(
    option = "plasma", 
    name = "2-Dose MMR\nCoverage",
    labels = scales::percent_format(accuracy = 1)
  ) +
  theme_minimal() +
  labs(
    title = "Sub-National MMR Vaccination Coverage by Department",
    subtitle = "Metropolitan France",
    caption = "Source: Departmental baseline surveillance and administrative rasters"
  ) +
  theme(
    axis.text = element_blank(),
    axis.ticks = element_blank(),
    panel.grid = element_blank(),
    plot.title = element_text(face = "bold", size = 12)
  )



library(tidyverse)

# Construct a clean departmental summary table sorted by coverage ascending
coverage_table <- france_dept_merged %>%
  st_drop_geometry() %>%
  select(
    Code = code, 
    Department = nom, 
    `MMR Coverage (2nd Dose)` = mmr_coverage_2dose, 
    `Population Density (per km²)` = population_density
  ) %>%
  mutate(`MMR Coverage (2nd Dose)` = round(`MMR Coverage (2nd Dose)`, 4)) %>%
  arrange(`MMR Coverage (2nd Dose)`)

# Display the 10 departments with the lowest coverage (susceptibility pockets)
cat("--- 10 Departments with Lowest MMR Coverage ---\n")
print(head(coverage_table, 10))

# Display the full table structure or write to CSV if required for inspection
# write.csv(coverage_table, "french_departmental_mmr_coverage.csv", row.names = FALSE)