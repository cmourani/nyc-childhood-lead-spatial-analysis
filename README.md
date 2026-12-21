# Spatial Epidemiology of Childhood Lead Exposure in New York City

## Project Overview

This project investigates the spatial distribution of elevated childhood blood lead levels (BLLs) in New York City and their associations with industrial lead emissions, housing characteristics, socioeconomic vulnerability, and lead service line infrastructure.

The analysis integrates environmental, demographic, infrastructural, and public health surveillance data across 188 Neighborhood Tabulation Areas (NTAs) using spatial data engineering, exploratory spatial statistics, and Bayesian hierarchical modeling.

The project aims to demonstrate how spatial epidemiology can inform geographically targeted environmental health investigations, childhood lead poisoning prevention, and public health resource allocation.

## Research Objectives

- Characterize the geographic distribution of elevated childhood BLL rates.
- Identify statistically significant spatial clusters of elevated BLL rates.
- Develop distance-decay indices representing potential industrial lead exposure.
- Evaluate associations between industrial emissions and elevated BLL rates while adjusting for established neighborhood-level risk factors.
- Quantify residual spatial heterogeneity using Bayesian hierarchical spatial regression.
- Identify geographic priorities for environmental health interventions.

## Data Sources

| Dataset | Source | Reference Year |
|---|---|---|
| Childhood blood lead levels | NYC DOHMH Healthy Homes Program via NYC DOHMH Environment and Health Data Portal| 2019 |
| Industrial lead emissions | US EPA Toxics Release Inventory (TRI) | 2019 |
| Housing and socioeconomic characteristics | American Community Survey, 5-year estimates | 2016–2020 |
| Population counts | US Decennial Census | 2020 |
| Lead service line infrastructure | NYC Department of Environmental Protection via NYC Open Data | 2026 |
| Neighborhood Tabulation Area boundaries | NYC Department of City Planning | 2010 |
| Census tract boundaries | US Census Bureau TIGER/Line | 2020 |

## Analytical Methodology

### Spatial Data Engineering

- Coordinate reference system harmonization (EPSG:5070)
- Spatial intersections and geographic crosswalks
- Area-weighted interpolation of census characteristics
- Population-weighted aggregation of industrial exposure indices
- Distance-decay exposure modeling at 500 m, 1 km, and 2 km
- Spatial joins and neighborhood-level infrastructure aggregation

### Exploratory Spatial Data Analysis

- Exploratory data visualization and thematic mapping
- Spearman correlation analysis
- Queen's contiguity spatial weights matrices
- Global Moran's I
- Local Indicators of Spatial Association (LISA)
- False discovery rate correction for local spatial statistics

### Statistical and Bayesian Spatial Modeling

- Poisson and negative binomial regression
- Overdispersion and multicollinearity diagnostics
- Bayesian hierarchical spatial regression using the Besag–York–Mollié 2 (BYM2) model
- Integrated nested Laplace approximation (INLA)
- Posterior rate ratios and credible intervals
- Residual spatial autocorrelation diagnostics
- Neighborhood random-effect mapping
- Exposure distance sensitivity analysis

## Key Findings

Elevated childhood BLL rates exhibited significant positive spatial autocorrelation across New York City, with significant High-High clusters concentrated in Brooklyn.

The preferred BYM2 Poisson model estimated the following adjusted associations per one-standard-deviation increase in each predictor:

| Predictor | Adjusted Rate Ratio | 95% Credible Interval |
|---|---:|---:|
| Industrial emissions index (500 m, log-transformed) | 1.055 | 1.004–1.108 |
| Housing built before 1960 | 1.160 | 1.064–1.266 |
| Poverty | 1.262 | 1.138–1.400 |
| Homeownership | 0.990 | 0.883–1.113 |
| Lead-related service line prevalence | 1.180 | 1.090–1.276 |

The spatial model identified 25 neighborhoods with elevated residual rate ratios and eight neighborhoods with reduced residual rate ratios based on pointwise 95% posterior credible intervals.

Persistent residual elevations were observed in parts of northern, central, and southern Brooklyn, Staten Island's North Shore, and several neighborhoods in Queens.

Associations with industrial emissions were sensitive to the selected exposure distance and spatial model specification. The industrial emissions index should therefore be interpreted as a contextual indicator of potential environmental hazards rather than a direct measure of individual lead exposure.

## Public Health Implications

The findings demonstrate the potential value of integrating spatial modeling into routine environmental health surveillance to support:

- Geographically targeted lead hazard investigations
- Preventive housing inspections and remediation
- Environmental monitoring of historically industrial neighborhoods
- Lead service line replacement prioritization
- Childhood lead screening and community outreach
- Identification of persistent and unexplained geographic disparities

## Software and Technical Environment

The analysis was conducted in R using RStudio.

| Application | Key R Packages |
|---|---|
| Spatial data engineering | sf, tidycensus, tigris |
| Data management | dplyr, tidyr, purrr, tibble |
| Spatial statistics | spdep |
| Frequentist regression | glmmTMB, performance |
| Bayesian spatial modeling | INLA |
| Data visualization | ggplot2, corrplot |
| Cartography | tmap |
| API data acquisition | httr |

Underlying geospatial libraries include GDAL, GEOS, and PROJ.

## Repository Contents

| File | Description |
|---|---|
| `nyc_lead_spatial_analysis.R` | Complete analytical workflow |
| `session_info.txt` | R version, operating system information, and loaded package versions |
| `geospatial_library_versions.txt` | Underlying geospatial library versions |
| `README.md` | Project overview and technical documentation |

## Reproducibility

This repository includes publicly available source datasets, processed analytical data, and the R code used to conduct the analysis.

The data/raw/ directory contains source data snapshots used in the study, subject to file size and redistribution constraints. The data/processed/ directory contains the final NTA-level analytical dataset in both spatial (GeoPackage) and non-spatial (CSV) formats.

Researchers interested in reproducing the statistical models and spatial diagnostics without repeating the data engineering workflow may use the processed NTA-level analytical dataset.

R and package versions are documented in session_info.txt. Underlying geospatial library versions, including GDAL, GEOS, and PROJ, are documented in geospatial_library_versions.txt.

## Limitations

- Ecological study design and limitations on individual-level inference
- Simplified distance-decay exposure modeling
