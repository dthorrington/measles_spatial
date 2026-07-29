# ==============================================================================
# Exploratory Data Analysis of Geodes Measles Dataset (2005-2024)
# ==============================================================================

library(ggplot2)
library(tidyverse)

geodes_csv_path <- "geodes_measles_departments.csv"

if (!file.exists(geodes_csv_path)) {
  stop(paste("File '", geodes_csv_path, "' not found in working directory.", sep = ""))
}

geodes_data <- read.csv(geodes_csv_path, sep = ",", encoding = "UTF-8", check.names = FALSE)

# Standardise and parse columns
df_clean <- geodes_data %>%
  mutate(
    Year = as.numeric(`Année`),
    Cases = as.numeric(`Nombre de cas`),
    Rate = as.numeric(`Taux de notification des cas de rougeole`),
    Age_Group = `Classe d'âge`,
    Department = `Département`,
    Dept_Code = str_pad(as.character(`Département Code`), width = 2, pad = "0")
  ) %>%
  filter(!is.na(Year))

# Separate total summary rows from age-bracket rows to prevent double-counting
df_totals <- df_clean %>% filter(Age_Group == "Tous âges")
df_ages   <- df_clean %>% filter(Age_Group != "Tous âges")

# ------------------------------------------------------------------------------
# 1. National Annual Trend (2005-2024) - Using "Tous âges"
# ------------------------------------------------------------------------------
national_trend <- df_totals %>%
  group_by(Year) %>%
  summarise(Total_Cases = sum(Cases, na.rm = TRUE), .groups = "drop")

p1 <- ggplot(national_trend, aes(x = Year, y = Total_Cases)) +
  geom_line(color = "#2b5c8f", linewidth = 1) +
  geom_point(color = "#2b5c8f", size = 2) +
  scale_y_continuous(labels = scales::comma_format()) +
  theme_minimal() +
  labs(
    title = "National Measles Notification Trends in France (2005–2024)",
    subtitle = "Annual aggregate total reported cases",
    x = "Year",
    y = "Total Cases",
    caption = "Source: Santé Publique France (Geodes)"
  ) +
  theme(plot.title = element_text(face = "bold", size = 11))

ggsave("geodes_national_trend.png", plot = p1, width = 8, height = 5, dpi = 300)

# ------------------------------------------------------------------------------
# 2. Age-Stratified Distribution Over Time (Excluding "Tous âges")
# ------------------------------------------------------------------------------
age_trend <- df_ages %>%
  group_by(Year, Age_Group) %>%
  summarise(Total_Cases = sum(Cases, na.rm = TRUE), .groups = "drop")

p2 <- ggplot(age_trend, aes(x = Year, y = Total_Cases, fill = Age_Group)) +
  geom_bar(stat = "identity", position = "stack") +
  scale_y_continuous(labels = scales::comma_format()) +
  theme_minimal() +
  labs(
    title = "Measles Notifications by Age Group (2005–2024)",
    subtitle = "Annual breakdown across demographic classes (excluding total aggregate)",
    x = "Year",
    y = "Cases",
    fill = "Age Group",
    caption = "Source: Santé Publique France (Geodes)"
  ) +
  theme(plot.title = element_text(face = "bold", size = 11), legend.position = "bottom")

ggsave("geodes_age_distribution.png", plot = p2, width = 8, height = 6, dpi = 300)

# ------------------------------------------------------------------------------
# 3. Top 10 Departments by Total Cumulative Cases (2005-2024) - Using "Tous âges"
# ------------------------------------------------------------------------------
top_departments <- df_totals %>%
  group_by(Department, Dept_Code) %>%
  summarise(Cumulative_Cases = sum(Cases, na.rm = TRUE), .groups = "drop") %>%
  arrange(desc(Cumulative_Cases)) %>%
  slice_head(n = 10)

p3 <- ggplot(top_departments, aes(x = reorder(Department, Cumulative_Cases), y = Cumulative_Cases)) +
  geom_col(fill = "#d95f02") +
  coord_flip() +
  scale_y_continuous(labels = scales::comma_format()) +
  theme_minimal() +
  labs(
    title = "Top 10 Departments by Cumulative Measles Cases (2005–2024)",
    subtitle = "Total reported notifications over the full surveillance period",
    x = "Department",
    y = "Cumulative Cases",
    caption = "Source: Santé Publique France (Geodes)"
  ) +
  theme(plot.title = element_text(face = "bold", size = 11))

ggsave("geodes_top_departments.png", plot = p3, width = 8, height = 5, dpi = 300)