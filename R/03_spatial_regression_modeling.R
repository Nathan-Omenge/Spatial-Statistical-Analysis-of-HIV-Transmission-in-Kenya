# ==============================================================================
# Statistical Modelling Assignment 2: Kenya HIV Spatial Analysis  
# Task 3: Spatial Regression Modelling
# Author: Nathan Orang'o
# Date: 2025-12-01
# ==============================================================================

# Load required libraries =====================================================
library(spatialreg)
library(spdep)
library(broom)

# Load processed data ========================================================
load("data/processed/kenya_hiv_spatial_with_lisa.RData")

# Extract spatial weights from previous analysis
nb <- spdep::poly2nb(merged)
lw <- spdep::nb2listw(nb, style = "W", zero.policy = TRUE)

# Non-Spatial OLS Regression =================================================

cat("=== FITTING NON-SPATIAL OLS MODEL ===\n")

# Fit ordinary least squares regression
ols_model <- lm(
  estimated_new_infections ~ 
    poverty_index + 
    population_density + 
    education_index,
  data = merged
)

# Display OLS results
print(summary(ols_model))

# Extract key OLS statistics
ols_summary <- summary(ols_model)
ols_rsquared <- ols_summary$r.squared
ols_adj_rsquared <- ols_summary$adj.r.squared
ols_fstat <- ols_summary$fstatistic[1]
ols_pvalue <- pf(ols_fstat, ols_summary$fstatistic[2], ols_summary$fstatistic[3], lower.tail = FALSE)

cat("\n=== OLS MODEL SUMMARY ===\n")
cat("R-squared:", round(ols_rsquared, 4), "\n")
cat("Adjusted R-squared:", round(ols_adj_rsquared, 4), "\n")
cat("F-statistic:", round(ols_fstat, 4), "\n")
cat("Model p-value:", round(ols_pvalue, 4), "\n")
cat("AIC:", round(AIC(ols_model), 4), "\n")

# Test for Spatial Autocorrelation in OLS Residuals =========================

cat("\n=== TESTING OLS RESIDUALS FOR SPATIAL AUTOCORRELATION ===\n")

# Extract residuals
ols_residuals <- residuals(ols_model)

# Moran's I test on residuals
moran_res <- spdep::moran.test(
  ols_residuals,
  lw,
  zero.policy = TRUE
)

print(moran_res)

# Interpretation of residual autocorrelation
residual_moran_i <- moran_res$estimate[1]
residual_pvalue <- moran_res$p.value

cat("\n=== RESIDUAL AUTOCORRELATION SUMMARY ===\n")
cat("Moran's I (residuals):", round(residual_moran_i, 4), "\n")
cat("P-value:", round(residual_pvalue, 4), "\n")
cat("Interpretation:", ifelse(residual_pvalue < 0.05, 
                             "Spatial autocorrelation in residuals - spatial models needed",
                             "No spatial autocorrelation in residuals - OLS adequate"), "\n")

# Spatial Lag Model (SLM) ====================================================

cat("\n=== FITTING SPATIAL LAG MODEL (SLM) ===\n")

# Fit Spatial Lag Model
slm_model <- spatialreg::lagsarlm(
  estimated_new_infections ~ poverty_index + population_density + education_index,
  data = merged,
  listw = lw,
  zero.policy = TRUE
)

# Display SLM results
print(summary(slm_model))

# Extract SLM statistics
slm_rho <- slm_model$rho
slm_rho_pvalue <- summary(slm_model)$Coef[nrow(summary(slm_model)$Coef), 4]
slm_aic <- AIC(slm_model)
slm_loglik <- logLik(slm_model)[1]

cat("\n=== SLM MODEL SUMMARY ===\n")
cat("Spatial parameter (Rho):", round(slm_rho, 4), "\n")
cat("Rho p-value:", round(slm_rho_pvalue, 4), "\n")
cat("AIC:", round(slm_aic, 4), "\n")
cat("Log-likelihood:", round(slm_loglik, 4), "\n")

# Spatial Error Model (SEM) ==================================================

cat("\n=== FITTING SPATIAL ERROR MODEL (SEM) ===\n")

# Fit Spatial Error Model
sem_model <- spatialreg::errorsarlm(
  estimated_new_infections ~ poverty_index + population_density + education_index,
  data = merged,
  listw = lw,
  zero.policy = TRUE
)

# Display SEM results
print(summary(sem_model))

# Extract SEM statistics
sem_lambda <- sem_model$lambda
sem_lambda_pvalue <- summary(sem_model)$Coef[nrow(summary(sem_model)$Coef), 4]
sem_aic <- AIC(sem_model)
sem_loglik <- logLik(sem_model)[1]

cat("\n=== SEM MODEL SUMMARY ===\n")
cat("Spatial parameter (Lambda):", round(sem_lambda, 4), "\n")
cat("Lambda p-value:", round(sem_lambda_pvalue, 4), "\n")
cat("AIC:", round(sem_aic, 4), "\n")
cat("Log-likelihood:", round(sem_loglik, 4), "\n")

# Model Comparison ===========================================================

cat("\n=== MODEL COMPARISON ===\n")

# Compare AICs
model_comparison <- data.frame(
  Model = c("OLS", "SLM", "SEM"),
  AIC = c(AIC(ols_model), AIC(slm_model), AIC(sem_model)),
  LogLikelihood = c(logLik(ols_model)[1], logLik(slm_model)[1], logLik(sem_model)[1])
)

model_comparison$Delta_AIC <- model_comparison$AIC - min(model_comparison$AIC)
model_comparison <- model_comparison[order(model_comparison$AIC), ]

print(model_comparison)

# Determine best model
best_model <- model_comparison$Model[1]
cat("\nBest model (lowest AIC):", best_model, "\n")

# Model Selection Summary ===================================================

cat("\n=== MODEL SELECTION SUMMARY ===\n")

if(residual_pvalue >= 0.05) {
  cat("1. RESIDUAL DIAGNOSTICS:\n")
  cat("   - No spatial autocorrelation in OLS residuals\n")
  cat("   - OLS assumptions satisfied\n")
  cat("   - Spatial models may not be necessary\n\n")
}

cat("2. SPATIAL PARAMETERS:\n")
cat("   - SLM Rho (spatial lag):", round(slm_rho, 4), "(p =", round(slm_rho_pvalue, 4), ")\n")
cat("   - SEM Lambda (spatial error):", round(sem_lambda, 4), "(p =", round(sem_lambda_pvalue, 4), ")\n")

if(slm_rho_pvalue >= 0.05 && sem_lambda_pvalue >= 0.05) {
  cat("   - Both spatial parameters non-significant\n")
  cat("   - No evidence of spatial dependence\n\n")
}

cat("3. MODEL FIT COMPARISON:\n")
for(i in 1:nrow(model_comparison)) {
  cat("   -", model_comparison$Model[i], "AIC:", round(model_comparison$AIC[i], 2), 
      "(Δ =", round(model_comparison$Delta_AIC[i], 2), ")\n")
}

cat("\n4. CONCLUSION:\n")
if(best_model == "OLS") {
  cat("   - OLS provides the best fit\n")
  cat("   - No spatial dependence detected\n")
  cat("   - Simpler model preferred\n")
} else {
  cat("   - Spatial model (", best_model, ") provides better fit\n")
  cat("   - Evidence of spatial dependence\n")
  cat("   - Complex spatial structure present\n")
}

# Coefficient Interpretation =================================================

cat("\n=== COEFFICIENT INTERPRETATION (BEST MODEL:", best_model, ") ===\n")

if(best_model == "OLS") {
  model_coefs <- summary(ols_model)$coefficients
} else if(best_model == "SLM") {
  model_coefs <- summary(slm_model)$Coef
} else {
  model_coefs <- summary(sem_model)$Coef
}

cat("\nSignificant predictors (p < 0.05):\n")
sig_predictors <- rownames(model_coefs)[model_coefs[, 4] < 0.05]
for(pred in sig_predictors) {
  if(pred != "(Intercept)") {
    coef_val <- model_coefs[pred, 1]
    pval <- model_coefs[pred, 4]
    direction <- ifelse(coef_val > 0, "increases", "decreases")
    cat("  -", pred, ":", direction, "HIV incidence (β =", round(coef_val, 2), ", p =", round(pval, 4), ")\n")
  }
}

# Save Model Results =========================================================

# Save all models for later use
save(ols_model, slm_model, sem_model, model_comparison, 
     file = "outputs/models/spatial_regression_models.RData")

# Create summary results table
results_summary <- list(
  best_model = best_model,
  residual_autocorrelation = residual_pvalue < 0.05,
  spatial_dependence = (slm_rho_pvalue < 0.05) | (sem_lambda_pvalue < 0.05),
  model_comparison = model_comparison,
  significant_predictors = sig_predictors
)

saveRDS(results_summary, "outputs/models/modeling_summary.rds")

cat("\n=== SPATIAL REGRESSION MODELING COMPLETED ===\n")
cat("Results saved to outputs/models/\n")