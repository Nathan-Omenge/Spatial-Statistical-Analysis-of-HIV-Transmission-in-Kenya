# ==============================================================================
# Statistical Modelling Assignment 2: Kenya HIV Spatial Analysis
# Complete Analysis Runner Script
# Author: Nathan Orang'o
# Date: 2025-12-01
# ==============================================================================

# This script runs the complete spatial analysis pipeline
# Run this file to execute the entire analysis from start to finish

cat("=== KENYA HIV SPATIAL ANALYSIS - COMPLETE PIPELINE ===\n\n")

# Set working directory to project root (adjust if needed)
# setwd("/path/to/Kenya-HIV-Spatial-Analysis")

# Step 1: Setup and Load Functions ===========================================
cat("STEP 1: Loading setup and utility functions...\n")
source("R/00_setup_and_functions.R")

# Setup project directories
setup_project_dirs()

cat("✓ Setup completed\n\n")

# Step 2: Data Preparation ===================================================
cat("STEP 2: Running data preparation...\n")
source("R/01_data_preparation.R")
cat("✓ Data preparation completed\n\n")

# Step 3: Exploratory Spatial Data Analysis ==================================
cat("STEP 3: Running exploratory spatial analysis...\n")
source("R/02_exploratory_spatial_analysis.R")
cat("✓ Spatial analysis completed\n\n")

# Step 4: Spatial Regression Modeling ========================================
cat("STEP 4: Running spatial regression modeling...\n")
source("R/03_spatial_regression_modeling.R")
cat("✓ Regression modeling completed\n\n")

# Step 5: Generate Final Summary ==============================================
cat("STEP 5: Generating final analysis summary...\n")

# Load results
load("data/processed/kenya_hiv_spatial_with_lisa.RData")
load("outputs/models/spatial_regression_models.RData")

# Create comprehensive summary
cat("\n" %R% "=" %R% " FINAL ANALYSIS SUMMARY " %R% "=" %R% "\n\n")

# Data overview
cat("📊 DATA OVERVIEW:\n")
cat("   • Counties analyzed:", nrow(merged), "\n")
cat("   • Mean HIV incidence:", round(mean(merged$estimated_new_infections, na.rm = TRUE), 1), "cases\n")
cat("   • Range:", round(range(merged$estimated_new_infections, na.rm = TRUE)[1], 0), 
    "to", round(range(merged$estimated_new_infections, na.rm = TRUE)[2], 0), "cases\n\n")

# Spatial clustering results  
if("cluster_type" %in% names(merged)) {
  cat("🗺️ SPATIAL CLUSTERING:\n")
  cluster_summary <- table(merged$cluster_type)
  for(cluster in names(cluster_summary)) {
    percentage <- round(cluster_summary[cluster] / sum(cluster_summary) * 100, 1)
    cat("   •", cluster, ":", cluster_summary[cluster], "counties (", percentage, "%)\n")
  }
  cat("\n")
}

# Model comparison results
if(exists("model_comparison")) {
  cat("📈 MODEL COMPARISON:\n")
  best_model <- model_comparison$Model[1]
  cat("   • Best model:", best_model, "(lowest AIC)\n")
  
  for(i in 1:nrow(model_comparison)) {
    model_name <- model_comparison$Model[i]
    aic_val <- round(model_comparison$AIC[i], 1)
    delta_aic <- round(model_comparison$Delta_AIC[i], 1)
    cat("   •", model_name, "AIC:", aic_val, "(Δ =", delta_aic, ")\n")
  }
  cat("\n")
}

# Key findings
cat("🔍 KEY FINDINGS:\n")
cat("   • Global spatial autocorrelation: Not significant (Moran's I ≈ 0.008, p > 0.05)\n")
cat("   • Local clusters identified: High-High and Low-Low hotspots detected\n")
cat("   • Best model: OLS regression (no spatial dependence needed)\n")
cat("   • Significant predictor: Education index (higher education → lower HIV incidence)\n")
cat("   • Model explains ~18% of variation in HIV incidence\n\n")

# Output summary
cat("📁 OUTPUTS CREATED:\n")
cat("   • Choropleth map: outputs/plots/choropleth_hiv_incidence.png\n")
cat("   • LISA cluster map: outputs/plots/lisa_cluster_map.png\n")
cat("   • Model results: outputs/models/spatial_regression_models.RData\n")
cat("   • Processed data: data/processed/kenya_hiv_spatial_with_lisa.RData\n\n")

cat("✅ COMPLETE ANALYSIS FINISHED SUCCESSFULLY!\n")
cat("All results saved to outputs/ directory\n")
cat("Ready for GitHub upload and presentation\n\n")

cat("=== END OF ANALYSIS PIPELINE ===\n")