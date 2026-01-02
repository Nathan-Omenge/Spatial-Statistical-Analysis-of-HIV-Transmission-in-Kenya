# ==============================================================================
# Statistical Modelling Assignment 2: Kenya HIV Spatial Analysis
# Task 2: Exploratory Spatial Data Analysis (ESDA)
# Author: Nathan Orang'o
# Date: 2025-12-01
# ==============================================================================

# Load required libraries =====================================================
library(ggplot2)
library(spdep)
library(sf)
library(viridis)

# Load processed data =========================================================
# Load the merged spatial dataset from previous step
load("data/processed/kenya_hiv_spatial_merged.RData")

# Choropleth Map of HIV Incidence ============================================

# Create choropleth map showing estimated new HIV infections
hiv_incidence_map <- ggplot(merged) +
  geom_sf(aes(fill = estimated_new_infections),
          colour = "black", size = 0.25) +
  scale_fill_viridis_c(
    option = "magma",
    direction = -1,
    na.value = "grey90"
  ) +
  labs(
    title = "Estimated New HIV Infections Across Kenyan Counties",
    fill = "New Infections"
  ) +
  theme_minimal()

# Display the map
print(hiv_incidence_map)

# Save the map
ggsave("outputs/plots/choropleth_hiv_incidence.png",
       plot = hiv_incidence_map,
       width = 8, height = 6, dpi = 300)

# Create Spatial Weights Matrix ==============================================

# Create spatial neighbors list using polygon contiguity
nb <- spdep::poly2nb(merged)
print(nb)

# Create spatial weights matrix (row-standardized)
lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)
print(lw)

# Global Spatial Autocorrelation Analysis ===================================

# Compute Global Moran's I statistic for HIV incidence
moran_inc <- spdep::moran.test(
  merged$estimated_new_infections,
  lw,
  zero.policy = TRUE
)

# Display results
print("=== GLOBAL MORAN'S I RESULTS ===")
print(moran_inc)

# Extract key statistics
moran_statistic <- moran_inc$estimate[1]
moran_pvalue <- moran_inc$p.value

cat("\nGlobal Moran's I Summary:\n")
cat("Moran's I:", round(moran_statistic, 4), "\n")
cat("P-value:", round(moran_pvalue, 4), "\n")
cat("Interpretation:", ifelse(moran_pvalue < 0.05, "Significant spatial autocorrelation", "No significant spatial autocorrelation"), "\n")

# Local Spatial Autocorrelation Analysis ====================================

# Compute Local Moran's I (LISA)
local_moran <- spdep::localmoran(
  merged$estimated_new_infections,
  lw,
  zero.policy = TRUE
)

# Add LISA results to the merged dataset
merged$local_I <- local_moran[, 1]  # Local Moran's I values
merged$local_p <- local_moran[, 5]  # p-values

# Compute mean incidence for cluster classification
mean_inc <- mean(merged$estimated_new_infections, na.rm = TRUE)
cat("\nMean HIV incidence:", round(mean_inc, 2), "\n")

# Classify LISA clusters
merged$cluster_type <- dplyr::case_when(
  merged$estimated_new_infections > mean_inc & merged$local_I > 0 ~ "High-High",
  merged$estimated_new_infections < mean_inc & merged$local_I > 0 ~ "Low-Low",
  merged$estimated_new_infections > mean_inc & merged$local_I < 0 ~ "High-Low",
  merged$estimated_new_infections < mean_inc & merged$local_I < 0 ~ "Low-High",
  TRUE ~ "Not Significant"
)

# LISA Cluster Summary ======================================================

# Display cluster distribution
cluster_table <- table(merged$cluster_type)
print("=== LISA CLUSTER DISTRIBUTION ===")
print(cluster_table)

# Calculate percentages
cluster_percentages <- round(prop.table(cluster_table) * 100, 1)
print("\nCluster Percentages:")
print(cluster_percentages)

# LISA Cluster Map ===========================================================

# Define colors for LISA cluster types
lisa_colors <- c(
  "High-High" = "red",
  "Low-Low" = "blue", 
  "High-Low" = "orange",
  "Low-High" = "lightblue",
  "Not Significant" = "grey80"
)

# Create LISA cluster map
lisa_map <- ggplot(merged) +
  geom_sf(aes(fill = cluster_type), color = "black", size = 0.25) +
  scale_fill_manual(values = lisa_colors, na.value = "grey90") +
  labs(
    title = "LISA Cluster Map for Estimated New HIV Infections",
    fill = "LISA Cluster Type"
  ) +
  theme_minimal()

# Display the LISA map
print(lisa_map)

# Save LISA map
ggsave("outputs/plots/lisa_cluster_map.png",
       plot = lisa_map,
       width = 8, height = 6, dpi = 300)

# Summary of Spatial Analysis ===============================================

cat("\n=== SPATIAL ANALYSIS SUMMARY ===\n")
cat("1. GLOBAL SPATIAL AUTOCORRELATION:\n")
cat("   Moran's I:", round(moran_statistic, 4), "\n")
cat("   P-value:", round(moran_pvalue, 4), "\n")
cat("   Result:", ifelse(moran_pvalue < 0.05, "Significant clustering", "Random spatial pattern"), "\n\n")

cat("2. LOCAL SPATIAL CLUSTERS:\n")
for(cluster in names(cluster_table)) {
  cat("  ", cluster, ":", cluster_table[cluster], "counties (", cluster_percentages[cluster], "%)\n")
}

cat("\n3. INTERPRETATION:\n")
if(moran_pvalue >= 0.05) {
  cat("   - No significant global spatial clustering of HIV incidence\n")
  cat("   - Local clusters may still exist despite global randomness\n")
} else {
  cat("   - Significant spatial clustering detected\n")
  cat("   - HIV incidence shows spatial dependence patterns\n")
}

cat("   - High-High clusters: HIV hotspots (high incidence surrounded by high)\n")
cat("   - Low-Low clusters: HIV coldspots (low incidence surrounded by low)\n")
cat("   - High-Low & Low-High: Spatial outliers\n")

# Save updated dataset with LISA results
save(merged, file = "data/processed/kenya_hiv_spatial_with_lisa.RData")

cat("\n=== EXPLORATORY SPATIAL ANALYSIS COMPLETED ===\n")