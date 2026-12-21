# Data Documentation

This directory contains publicly available source data snapshots and processed analytical datasets used in the spatial epidemiological analysis of childhood lead exposure in New York City.

## Raw Data Inventory

| Filename | Source | Reference Year | Geographic Resolution |
|---|---|---|---|
| `NYC EH Data Portal - Elevated Blood Lead Levels (Under Age 6) by NTA (Filtered).csv` | NYC DOHMH Healthy Homes Program via the Environment and Health Data Portal | 2019 | NTA |
| `TRI.csv` | US EPA Toxics Release Inventory | 2019 | Facility |
| `acs_2020.csv` | American Community Survey, 5-year estimates | 2016–2020 | Census tract |
| `census_population_2020.csv` | US Decennial Census | 2020 | Census tract |
| `census_tracts_2020.gpkg` | US Census Bureau TIGER/Line | 2020 | Census tract |
| `nynta2010.shp` and associated files | NYC Department of City Planning | 2010 | NTA |
| `Lead_Service_Line.geojson` (not included) | NYC Department of Environmental Protection via NYC Open Data | 2026 | Building lot |

Census data and census tract boundaries were retrieved programmatically using the `tidycensus` and `tigris` R packages and exported as local data snapshots.

## External Data Requirements

### Lead Service Line Infrastructure

The original lead service line dataset is approximately 551 MiB and is not included in this repository due to file size constraints.

- **Source:** NYC Department of Environmental Protection via NYC Open Data
- **Reference year:** 2026
- **Format:** GeoJSON
- **Download URL:** https://data.cityofnewyork.us/Environment/Lead-Service-Line-Location-Coordinates/jqfp-uff7/about_data
- **Expected filename:** `Lead_Service_Line.geojson`
- **Expected location:** `data/raw/Lead_Service_Line.geojson`

To reproduce the complete spatial data engineering workflow, download the dataset in GeoJSON format and place it in the specified directory.

Because the source inventory may be updated over time, subsequent downloads may differ from the snapshot used in this analysis.

An aggregated NTA-level lead service line dataset is provided in the processed data directory as an alternative for reproducing the neighborhood-level analysis.

## Processed Data Inventory

| Filename | Description |
|---|---|
| `final_nta_data.gpkg` | Final spatial analytical dataset with NTA polygon geometries in EPSG:5070 |
| `final_nta_data.csv` | Non-spatial version of the final analytical dataset |
| `lead_service_lines_nta_2026.csv` | Aggregated neighborhood-level lead service line counts and prevalence estimates |

The final analytical datasets integrate childhood blood lead surveillance, industrial emissions indices, housing characteristics, socioeconomic indicators, and lead service line infrastructure.

## Lead Service Line Variable Definitions

| Variable | Definition |
|---|---|
| `confirmed_lead_count` | Number of confirmed lead service line records |
| `galvanized_count` | Number of galvanized service line records requiring replacement |
| `lead_related_count` | Combined confirmed lead and galvanized service line records |
| `eligible_count` | Number of lead-related and non-lead records, excluding unknown and non-applicable records |
| `lead_service_line_pct` | Percentage of eligible service line records classified as lead-related |

## Data Considerations

The datasets have different temporal and geographic resolutions. Spatial harmonization and aggregation procedures are documented in the analytical R script.

The 2026 lead service line inventory is used as a proxy for neighborhood infrastructure conditions during the 2019 childhood BLL surveillance period. This temporal mismatch is acknowledged as a study limitation.

All childhood blood lead surveillance data included in this repository are publicly available, geographically aggregated data.
