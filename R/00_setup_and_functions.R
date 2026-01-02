# ==============================================================================
# Statistical Modelling Assignment 2: Kenya HIV Spatial Analysis
# Setup Script and Utility Functions
# Author: Nathan Orang'o
# Date: 2025-12-01
# ==============================================================================

# Package Installation and Loading ===========================================

# Function to install and load required packages
install_and_load_packages <- function(packages) {
  for(package in packages) {
    if(!require(package, character.only = TRUE, quietly = TRUE)) {
      install.packages(package, dependencies = TRUE)
      library(package, character.only = TRUE)
    }
  }
  cat("All packages loaded successfully!\n")
}

# Required packages for spatial analysis
required_packages <- c(
  "tidyverse",    # Data manipulation and visualization
  "sf",           # Simple features for spatial data
  "spdep",        # Spatial dependence analysis  
  "tmap",         # Thematic mapping
  "spatialreg",   # Spatial regression models
  "geodata",      # Geographic data access
  "ggplot2",      # Grammar of graphics
  "viridis",      # Color palettes
  "broom",        # Model tidying
  "knitr",        # Report generation
  "corrplot"      # Correlation plots
)

# Install and load all packages
install_and_load_packages(required_packages)

# Project Setup Functions ====================================================

# Function to create project directory structure
setup_project_dirs <- function(base_dir = ".") {
  dirs_to_create <- c(
    "data/raw",
    "data/processed", 
    "outputs/plots",
    "outputs/models",
    "outputs/tables",
    "docs"
  )
  
  for(dir in dirs_to_create) {
    dir_path <- file.path(base_dir, dir)
    if(!dir.exists(dir_path)) {
      dir.create(dir_path, recursive = TRUE)
      cat("Created directory:", dir_path, "\n")
    }
  }
  cat("Project directory structure ready!\n")
}

# Data Processing Utility Functions ==========================================

# Function to standardize county names
standardize_county_names <- function(df, county_col = "county") {
  df[[county_col]] <- stringr::str_to_title(df[[county_col]])
  df[[county_col]] <- stringr::str_trim(df[[county_col]])
  return(df)
}

# Function to aggregate HIV data by county
aggregate_hiv_data <- function(df, group_var = "county") {
  aggregated <- df %>%
    group_by(!!sym(group_var)) %>%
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
      risk_behaviour_index = mean(risk_behaviour_index, na.rm = TRUE),
      .groups = 'drop'
    )
  
  return(aggregated)
}

# Spatial Analysis Utility Functions =========================================

# Function to create spatial weights matrix
create_spatial_weights <- function(sf_object, style = "W") {
  # Create neighbors list
  nb <- spdep::poly2nb(sf_object)
  
  # Create weights matrix
  lw <- spdep::nb2listw(nb, style = style, zero.policy = TRUE)
  
  # Print summary
  cat("Spatial weights matrix created:\n")
  cat("Number of regions:", nb$n, "\n")
  cat("Number of links:", sum(lengths(nb)), "\n")
  cat("Average number of neighbors:", mean(lengths(nb)), "\n")
  
  return(list(neighbors = nb, weights = lw))
}

# Function to compute global Moran's I with interpretation
compute_global_morans_i <- function(variable, weights, alternative = "greater") {
  moran_test <- spdep::moran.test(variable, weights, 
                                  zero.policy = TRUE, 
                                  alternative = alternative)
  
  # Extract key statistics
  moran_i <- moran_test$estimate[1]
  p_value <- moran_test$p.value
  
  # Interpretation
  interpretation <- case_when(
    p_value >= 0.05 ~ "No significant spatial autocorrelation",
    moran_i > 0 ~ "Significant positive spatial autocorrelation (clustering)",
    moran_i < 0 ~ "Significant negative spatial autocorrelation (dispersion)",
    TRUE ~ "Inconclusive"
  )
  
  cat("Global Moran's I Results:\n")
  cat("Moran's I:", round(moran_i, 4), "\n")
  cat("P-value:", round(p_value, 4), "\n")
  cat("Interpretation:", interpretation, "\n\n")
  
  return(list(
    moran_i = moran_i,
    p_value = p_value,
    interpretation = interpretation,
    full_test = moran_test
  ))
}

# Function to classify LISA clusters
classify_lisa_clusters <- function(variable, local_moran_i, significance_level = 0.05) {
  mean_var <- mean(variable, na.rm = TRUE)
  
  cluster_type <- case_when(
    variable > mean_var & local_moran_i > 0 ~ "High-High",
    variable < mean_var & local_moran_i > 0 ~ "Low-Low", 
    variable > mean_var & local_moran_i < 0 ~ "High-Low",
    variable < mean_var & local_moran_i < 0 ~ "Low-High",
    TRUE ~ "Not Significant"
  )
  
  return(cluster_type)
}

# Mapping Utility Functions ==================================================

# Function to create standardized choropleth map
create_choropleth_map <- function(sf_data, fill_var, title, 
                                  palette = "viridis", direction = 1) {
  ggplot(sf_data) +
    geom_sf(aes(fill = !!sym(fill_var)), color = "white", size = 0.2) +
    scale_fill_viridis_c(option = palette, direction = direction, na.value = "grey90") +
    labs(title = title, fill = str_to_title(str_replace_all(fill_var, "_", " "))) +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "bottom",
      legend.key.width = unit(1.5, "cm")
    )
}

# Function to create LISA cluster map
create_lisa_map <- function(sf_data, cluster_var = "cluster_type", title) {
  # Define standard LISA colors
  lisa_colors <- c(
    "High-High" = "#d7191c",      # Red
    "Low-Low" = "#2c7bb6",        # Blue
    "High-Low" = "#fdae61",       # Orange 
    "Low-High" = "#abd9e9",       # Light blue
    "Not Significant" = "#f7f7f7" # Light grey
  )
  
  ggplot(sf_data) +
    geom_sf(aes(fill = !!sym(cluster_var)), color = "white", size = 0.2) +
    scale_fill_manual(values = lisa_colors, na.value = "grey90") +
    labs(title = title, fill = "LISA Cluster Type") +
    theme_void() +
    theme(
      plot.title = element_text(hjust = 0.5, size = 14, face = "bold"),
      legend.position = "bottom"
    )
}

# Model Utility Functions ====================================================

# Function to compare multiple models using AIC
compare_models <- function(..., model_names = NULL) {
  models <- list(...)
  
  if(is.null(model_names)) {
    model_names <- paste0("Model_", 1:length(models))
  }
  
  comparison <- data.frame(
    Model = model_names,
    AIC = sapply(models, AIC),
    LogLik = sapply(models, function(x) as.numeric(logLik(x)))
  )
  
  comparison$Delta_AIC <- comparison$AIC - min(comparison$AIC)
  comparison <- comparison[order(comparison$AIC), ]
  
  cat("Model Comparison (ordered by AIC):\n")
  print(comparison)
  
  return(comparison)
}

# Function to extract and format model coefficients
extract_model_coefficients <- function(model, model_type = "ols") {
  if(model_type == "ols") {
    coefs <- summary(model)$coefficients
  } else if(model_type %in% c("slm", "sem")) {
    coefs <- summary(model)$Coef
  }
  
  coef_df <- data.frame(
    Variable = rownames(coefs),
    Estimate = coefs[, 1],
    Std_Error = coefs[, 2],
    P_Value = coefs[, ncol(coefs)],
    Significant = coefs[, ncol(coefs)] < 0.05
  )
  
  return(coef_df)
}

# Reporting Functions ========================================================

# Function to generate analysis summary
generate_summary_report <- function(data, results_list) {
  cat("=== KENYA HIV SPATIAL ANALYSIS SUMMARY ===\n\n")
  
  cat("1. DATA OVERVIEW:\n")
  cat("   - Number of counties:", nrow(data), "\n")
  cat("   - Mean HIV incidence:", round(mean(data$estimated_new_infections, na.rm = TRUE), 2), "\n")
  cat("   - Range:", round(min(data$estimated_new_infections, na.rm = TRUE), 2), 
      "to", round(max(data$estimated_new_infections, na.rm = TRUE), 2), "\n\n")
  
  if("global_moran" %in% names(results_list)) {
    cat("2. GLOBAL SPATIAL AUTOCORRELATION:\n")
    cat("   - Moran's I:", round(results_list$global_moran$moran_i, 4), "\n")
    cat("   - P-value:", round(results_list$global_moran$p_value, 4), "\n")
    cat("   - Interpretation:", results_list$global_moran$interpretation, "\n\n")
  }
  
  if("lisa_clusters" %in% names(results_list)) {
    cat("3. LOCAL SPATIAL CLUSTERS:\n")
    cluster_counts <- table(data$cluster_type)
    for(cluster in names(cluster_counts)) {
      cat("   -", cluster, ":", cluster_counts[cluster], "counties\n")
    }
    cat("\n")
  }
  
  if("best_model" %in% names(results_list)) {
    cat("4. BEST MODEL:", results_list$best_model, "\n")
  }
}

# Project Configuration =======================================================

# Set global options
options(stringsAsFactors = FALSE)
options(scipen = 999)  # Disable scientific notation

# Create color palette for consistent plotting
project_colors <- list(
  primary = "#2c7bb6",
  secondary = "#d7191c", 
  accent = "#fdae61",
  neutral = "#f7f7f7",
  success = "#2ca02c",
  warning = "#ff7f0e"
)

cat("=== SETUP AND UTILITY FUNCTIONS LOADED ===\n")
cat("Available functions:\n")
cat("- install_and_load_packages()\n")
cat("- setup_project_dirs()\n") 
cat("- standardize_county_names()\n")
cat("- aggregate_hiv_data()\n")
cat("- create_spatial_weights()\n")
cat("- compute_global_morans_i()\n")
cat("- classify_lisa_clusters()\n")
cat("- create_choropleth_map()\n")
cat("- create_lisa_map()\n")
cat("- compare_models()\n")
cat("- extract_model_coefficients()\n")
cat("- generate_summary_report()\n\n")
cat("Ready for spatial analysis!\n")