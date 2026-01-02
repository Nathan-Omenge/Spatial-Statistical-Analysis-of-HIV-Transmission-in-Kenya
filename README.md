# Kenya HIV Spatial Analysis

A comprehensive spatial statistical analysis of HIV infection patterns across Kenyan counties using exploratory spatial data analysis (ESDA) and spatial regression modeling.

## Project Overview

This project examines the spatial distribution of HIV infections in Kenya and investigates the relationship between socioeconomic factors and HIV incidence patterns. The analysis employs spatial statistical methods to identify clustering patterns and assess spatial dependence in HIV data.

## Research Objectives

1. **Data Preparation & Description**: Process and merge HIV surveillance data with Kenya county shapefiles
2. **Exploratory Spatial Data Analysis (ESDA)**: 
   - Create choropleth maps of HIV incidence
   - Compute global and local Moran's I statistics
   - Identify spatial clusters using LISA analysis
3. **Spatial Regression Modeling**: 
   - Fit OLS, Spatial Lag Model (SLM), and Spatial Error Model (SEM)
   - Compare model performance and assess spatial dependence

## Key Findings

- **Spatial Pattern**: No significant global spatial autocorrelation in HIV incidence (Moran's I = 0.0075, p = 0.363)
- **LISA Clusters**: Identified distinct spatial clusters:
  - 13 High-High clusters (high incidence surrounded by high incidence)
  - 13 Low-Low clusters (low incidence surrounded by low incidence)
  - 8 High-Low outliers
  - 13 Low-High outliers
- **Predictors**: Education index significantly associated with lower HIV incidence (β = -2892.6, p = 0.032)
- **Model Selection**: OLS regression provided the best fit (AIC = 812.24) with no evidence of spatial dependence in residuals

## Data Sources

- **HIV Data**: Kenya HIV spatial dataset with county-level metrics including:
  - Estimated new infections
  - HIV prevalence proportions
  - Socioeconomic indicators (poverty, education, urbanization)
  - Demographic factors (population density, youth unemployment)

- **Spatial Data**: Kenya county boundaries from GADM (Global Administrative Areas)

## Methodology

### Spatial Analysis Workflow
1. **Data Integration**: Merge HIV surveillance data with administrative boundaries
2. **Spatial Weights**: Create spatial neighborhood matrix using polygon contiguity
3. **Global Autocorrelation**: Test for overall spatial clustering using Moran's I
4. **Local Autocorrelation**: Identify local clusters using Local Indicators of Spatial Association (LISA)
5. **Regression Modeling**: Compare non-spatial (OLS) vs spatial models (SLM/SEM)

### Statistical Methods
- **Moran's I**: Global and local spatial autocorrelation
- **LISA Analysis**: Hot spots, cold spots, and spatial outliers
- **Spatial Regression**: Lag and error models to account for spatial dependence
- **Model Comparison**: AIC-based selection and residual diagnostics

## Repository Structure

```
├── README.md                 # This file
├── data/                     # Data directory
│   ├── raw/                  # Original datasets
│   └── processed/            # Cleaned and merged data
├── R/                        # R scripts
│   ├── 01_data_preparation.R # Data loading and cleaning
│   ├── 02_spatial_analysis.R # ESDA and visualization
│   └── 03_spatial_models.R   # Regression modeling
├── outputs/                  # Results and outputs
│   ├── plots/               # Maps and visualizations
│   └── models/              # Model results and diagnostics
└── docs/                    # Documentation and reports
    └── analysis_report.pdf  # Detailed analysis report
```

## Requirements

### R Packages
```r
library(tidyverse)    # Data manipulation and visualization
library(sf)           # Spatial data handling
library(spdep)        # Spatial dependence analysis
library(tmap)         # Thematic mapping
library(spatialreg)   # Spatial regression models
library(geodata)      # Geographic data access
library(ggplot2)      # Advanced plotting
```

## Key Results

### Spatial Clustering
- **Global Moran's I**: 0.0075 (p = 0.363) - No significant spatial autocorrelation
- **LISA Clusters**: 47 counties classified into spatial cluster types
- **Hot Spots**: Counties with high HIV incidence surrounded by similar counties
- **Cold Spots**: Counties with low HIV incidence in low-incidence neighborhoods

### Predictive Modeling
- **Education Effect**: Higher education index associated with significantly fewer HIV infections
- **Model Performance**: OLS regression outperformed spatial models (lower AIC)
- **Spatial Independence**: No residual spatial autocorrelation detected

## Usage

1. **Data Preparation**: Run `01_data_preparation.R` to load and process datasets
2. **Spatial Analysis**: Execute `02_spatial_analysis.R` for ESDA and mapping
3. **Modeling**: Run `03_spatial_models.R` for regression analysis and model comparison

## Author

**Nathan Orang'o**  
Statistical Modelling Assignment 2  
December 1, 2025

## License

This project is for academic purposes as part of a statistical modeling course.