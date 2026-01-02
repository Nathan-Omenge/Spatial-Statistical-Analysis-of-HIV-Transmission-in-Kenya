# ==============================================================================
# Kenya HIV Spatial Analysis
# Task 1: Data Preparation & Description
# Author: Nathan Orang'o
# Date: 2025-12-01
# ==============================================================================

# Load required libraries =====================================================
library(tidyverse)
library(sf)
library(spdep)
library(tmap)
library(broom)
library(spatialreg)
library(dplyr)
library(geodata)

# Data Loading ================================================================

# Load the HIV dataset
# Note: Update this path to match your data location
df <- read.csv("/Users/nathanomenge/Desktop/Kenya-HIV-Spatial-Analysis/data/raw/kenya_hiv_spatial_simulated_56k (1).csv")

# Initial data exploration
head(df)
str(df)
summary(df)

# Inspect column names to identify key variables
names(df)

# Kenya Counties Shapefile ===================================================

# Download Kenya counties shapefile from GADM
kenya_shp <- geodata::gadm("Kenya", level = 1, path = tempdir())

# Initial inspection of shapefile
plot(kenya_shp["NAME_1"])
head(kenya_shp)

# Convert SpatVector to sf object for easier handling
library(sf)
library(terra)
kenya_sf <- st_as_sf(kenya_shp)

# Rename the county column for consistency
kenya_sf <- kenya_sf %>% rename(county = NAME_1)
head(kenya_sf)

# Standardize county names for proper matching
df$county <- stringr::str_to_title(df$county)
head(df)

# Data Aggregation to County Level ===========================================

# Aggregate HIV dataset to county level
# Calculate summary statistics for each county
county_data <- df %>%
  group_by(county) %>%
  summarise(
    estimated_new_infections = sum(estimated_new_infections, na.rm = TRUE),
    hiv_prevalence_prop = mean(hiv_prevalence_prop, na.rm = TRUE),
    poverty_index = mean(poverty_index, na.rm = TRUE),
    population_density = mean(population_density, na.rm = TRUE),
    education_index = mean(education_index, na.rm = TRUE),
    youth_unemployment_rate = mean(youth_unemployment_rate, na.rm = TRUE),
    urbanization_rate = mean(urbanization_rate, na.rm = TRUE),
    art_coverage = mean(art_coverage, na.rm = TRUE),
    male_circumcision_rate = mean(male_circumcision_rate, na.rm = TRUE),
    risk_behaviour_index = mean(risk_behaviour_index, na.rm = TRUE)
  )

# Check aggregated data
head(county_data)
nrow(county_data)

# Merge Spatial and HIV Data =================================================

# Merge aggregated HIV data with Kenya county shapefile
merged <- kenya_sf %>%
  left_join(county_data, by = "county")

# Verify the merge
nrow(merged)
head(merged)

# Verify variables of importance exist
names(merged)
str(merged$estimated_new_infections)

# Save processed data ========================================================

# Save merged dataset for use in subsequent analyses
save(merged, file = "data/processed/kenya_hiv_spatial_merged.RData")

# Optional: Save as different formats
# write_sf(merged, "data/processed/kenya_hiv_spatial_merged.shp")
# saveRDS(merged, "data/processed/kenya_hiv_spatial_merged.rds")

cat("Data preparation completed successfully!\n")
cat("Merged dataset contains", nrow(merged), "counties\n")
cat("Key outcome variable: estimated_new_infections\n")
cat("Spatial data ready for analysis\n")