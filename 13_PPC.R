# ==============================================================================
# Refactored Posterior Predictive Check Script (ggplot2)
# ==============================================================================

library(ggplot2)

set.seed(42)
n_sims <- 1000
obs_counts <- france_dept_projected$observed_counts
fitted_vals <- car_model$fitted.values

# Simulate replicate counts from posterior fitted values
rep_counts <- replicate(n_sims, rpois(length(fitted_vals), lambda = fitted_vals))

# Calculate test statistic (maximum count per dataset)
obs_max <- max(obs_counts)
rep_max <- apply(rep_counts, 2, max)
bayesian_p_value <- mean(rep_max >= obs_max)

# Construct data frame for ggplot
ppc_df <- data.frame(rep_max = rep_max)

# Generate clean, non-overlapping plot
p_ppc <- ggplot(ppc_df, aes(x = rep_max)) +
  geom_histogram(bins = 30, fill = "steelblue", color = "white", alpha = 0.85) +
  geom_vline(xintercept = obs_max, color = "darkred", linetype = "dashed", linewidth = 1.2) +
  theme_minimal(base_size = 12) +
  theme(
    plot.title = element_text(face = "bold", size = 13, hjust = 0, margin = margin(b = 5)),
    plot.subtitle = element_text(size = 10, color = "grey30", margin = margin(b = 15)),
    panel.grid.minor = element_blank(),
    plot.caption = element_text(size = 9, color = "grey40", hjust = 0, margin = margin(t = 10))
  ) +
  labs(
    title = "Posterior Predictive Check",
    subtitle = paste0("Distribution of Maximum Departmental Cases (Bayesian p-value = ", round(bayesian_p_value, 3), ")"),
    x = "Maximum Count in Replicate Datasets",
    y = "Frequency",
    caption = "Note: Dashed vertical red line represents the observed maximum departmental case count."
  )

print(p_ppc)
ggsave("posterior_predictive_check.png", plot = p_ppc, width = 8, height = 5, dpi = 300)
cat("Refactored posterior predictive check plot successfully saved as 'posterior_predictive_check.png'\n")