
# Load the libraries
library(sf)
library(spdep)
library(tmap) 
library(dplyr)
library(spData)
library(sp)
library(readr)
library(spdep)
library(tidyverse)
library(tidycensus)
library(gstat)

################DETERMINE SPATIAL AUTOCORRREALTION OF BLOOD LEAD LEVELS BLL

nta <- st_read("~/data/nynta2010_26c")

# Load the blood lead level dataset
bll <- read.csv("~/data/NYC EH Data Portal - Elevated Blood Lead Levels (Under Age 6) by NTA (Filtered).csv")
  
#merge datasets                             
bll_nta <- merge( 
  nta,
  bll,
  by.x = "NTAName",
  by.y = "Geography"
)


# Check number of matched areas
nrow(bll_nta)

#unmatched areas. ##Not concerning
setdiff(nta$NTAName, bll$Geography)


# Check the number of missing blood lead values
sum(is.na(bll_nta$Geography))


# Convert to sp object
bll_sf <- sf::st_as_sf(bll_nta)

#get rid of commas, rename variables
bll_sf$Number_tested <- as.numeric(gsub(",", "", bll_sf$Average.annual.number.tested))
bll_sf$Number_elevated <- bll_sf$Average.number

# Identify neighboring NTAs
nta_nb <- poly2nb(bll_sf, queen = TRUE)

# Create row-standardized spatial weights
nta_lw <- nb2listw(nta_nb, style = "W", zero.policy = TRUE)


moran.test(
  bll_sf$Rate.per.1000,
  nta_lw,
  zero.policy = TRUE
)


# Monte Carlo test for spatial autocorrelation
set.seed(123)
moran.mc(
  bll_sf$Rate.per.1000,
  listw = nta_lw,
  nsim = 999,
  zero.policy = TRUE
)



# Create the Moran Scatter Plot
moran.plot(bll_sf$Rate.per.1000,
           listw = nta_lw,
           zero.policy = TRUE,
           xlab = "Blood Lead Level",
           ylab = "Spatially Lagged Blood Lead Level",
           main = "Moran Plot for Blood Lead Level") 

# Calculate Local Moran's I
local_m <- localmoran(bll_sf$Rate.per.1000, listw = nta_lw, zero.policy = TRUE)

# View the first few rows of the results
head(local_m)

# Adjust p-values using False Discovery Rate (FDR)
local_m_p_adj <- p.adjust(local_m[, 5], method = "fdr")

# Get the Moran Plot quadrant for each location
quadrant <- attr(local_m, "quadr")[, "pysal"]

# Set significance level
p_cutoff <- 0.05

# Create cluster classification column
bll_sf$cluster <- "Not Significant"

# Classify significant clusters and outliers
bll_sf$cluster[quadrant == "High-High" & local_m_p_adj < p_cutoff] <- "High-High"

bll_sf$cluster[quadrant == "Low-Low" & local_m_p_adj < p_cutoff] <- "Low-Low"

bll_sf$cluster[quadrant == "High-Low" & local_m_p_adj < p_cutoff] <- "High-Low"

bll_sf$cluster[quadrant == "Low-High" & local_m_p_adj < p_cutoff] <- "Low-High"

# Convert cluster column to factor
bll_sf$cluster <- factor(
  bll_sf$cluster,
  levels = c("High-High", "Low-Low", "High-Low",
             "Low-High", "Not Significant")
)

# Define color palette
map_colors <- c(
  "High-High" = "#D7191C",
  "Low-Low" = "#2C7BB6",
  "High-Low" = "#FDAE61",
  "Low-High" = "#ABD9E9",
  "Not Significant" = "grey90"
)

# Create LISA cluster map
tm_shape(bll_sf) +
  tm_polygons(
    fill = "cluster",
    fill.scale = tm_scale_categorical(values = map_colors),
    fill.legend = tm_legend(title = "LISA Cluster")
  ) +
  tm_title("Elevated Blood Lead Level Clusters", size = 1.1) +
  tm_layout(
    legend.position = c("right", "top")
  )



#CRS to be used for all analysis
bll_sf <- st_transform(bll_sf, 5070) #12.19 changing from nta to sf


############################## LOAD IN EMISSION DATA 

tri <- read.csv("~/data/TRI.csv")

# Convert TRI facility coordinates to points
tri_sf <- st_as_sf(
  tri,
  coords = c("Longitude", "Latitude"),
  crs = 4326
)

tri_sf <- st_transform(tri_sf, 5070)


tri_sf$Air_Releases_lb <-  tri_sf$Air.Releases..lb.

# Retain facilities with non-zero airborne lead emissions
tri_active <- tri_sf %>%
  filter(Air_Releases_lb > 0)

############################################### LOAD LEAD SERVICE LINE DATA


library(tigris)
library(sf)
library(dplyr)
library(ggplot2)


dep_lead <- st_read("~/data/Lead_Service_Line.geojson")

# Inspect columns
names(dep_lead)

# Inspect material classifications
dep_lead %>%
  st_drop_geometry() %>%
  count(material, sort = TRUE)

#Get centroids for BBL
dep_centroids <- dep_lead %>%
  select(objectid, material, record_ty, geometry) %>%
  st_transform(5070) %>%
  st_centroid()

dep_nta <- st_join(
  dep_centroids,
  bll_sf %>%  
    select(NTACode),
  join = st_within,
  left = TRUE
)



# Extract records not assigned to an NTA
dep_unassigned <- dep_nta %>%
  filter(is.na(NTACode))


# Find nearest NTA for each unassigned record
nearest_nta <- st_nearest_feature(
  dep_unassigned,
  bll_sf #12.19 changed
)

# Assign the corresponding NTA code
dep_unassigned$NTACode <- bll_sf$NTACode[nearest_nta] #12.19 changed


dep_nta <- bind_rows(
  dep_nta %>% filter(!is.na(NTACode)),
  dep_unassigned
)

dep_nta_summary <- dep_nta %>%
  st_drop_geometry() %>%
  group_by(NTACode) %>%
  summarise(
    confirmed_lead_count = sum(material == "Lead", na.rm = TRUE),
    non_lead_count = sum(material == "Non-Lead", na.rm = TRUE),
    unknown_count = sum(material == "Unknown - Lead Status Unknown", na.rm = TRUE),
    non_applicable_count = sum(material == "Non-Applicable", na.rm = TRUE),
    galvanized_count = sum(
      material == "Galvanized Service Line Requiring Replacement",
      na.rm = TRUE
    ),
    .groups = "drop"
  ) %>%
  mutate(
    lead_related_count = confirmed_lead_count + galvanized_count,
    eligible_count = lead_related_count + non_lead_count,
    lead_service_line_pct = 
      lead_related_count / eligible_count * 100
  )

#################### LOAD ACS DATA

census_api_key("YOUR API HERE", install = TRUE) 
#file.edit("~/.Renviron")


acs_data <- get_acs(
  geography = "tract",
  state = "NY",
  county = c("005", "047", "061", "081", "085"),
  year = 2020,
  survey = "acs5",
  variables = c(
    #Total occupied housing units	
   "S2504_C01_001E",
   
    #counts of occupied housing tenure 
    "S2504_C01_013E", #1960–1979
    "S2504_C01_014E", #1940–1959
    "S2504_C01_015E", #1939 or earlier
    
    #percentage occupied housing tenure 
    "S2504_C02_013E", #1961-1980
    "S2504_C02_014E", #1941-19860
    "S2504_C02_015E", #pre 1940
   
  
    "B17001_001E",  # poverty universe
    "B17001_002E",   # population below poverty
   
    "B25003_001E", #total occupied units
    "B25003_002E" #owner occupied units
  ),
  output = "wide"
)



acs_data <- acs_data %>%
  mutate(
    total_housing_units = S2504_C01_001E,
    housing_pre1980_count = 
      S2504_C01_013E +
      S2504_C01_014E +
      S2504_C01_015E,
    
   # pct_housing_pre1980 =
    #  S2504_C02_013E +
    #  S2504_C02_014E +
     # S2504_C02_015E,
    
    housing_pre1960_count = 
      S2504_C01_014E +
      S2504_C01_015E,
    
    #pct_housing_pre1960 =
      #S2504_C02_014E +
      #S2504_C02_015E,
    
    poverty_universe = B17001_001E,
    poverty_count = B17001_002E,

    total_occupied_units = B25003_001E,
    owner_occupied_units = B25003_002E,
    
   # homeownership_rate =
   #   (B25003_002E / B25003_001E) * 100
  )

population <- get_decennial(
  geography = "tract",
  state = "NY",
  county = c("005", "047", "061", "081", "085"),
  variables = "P1_001N",
  year = 2020,
  sumfile = "pl"
)

population <- population %>%
  select(GEOID, population = value)

census_data <- acs_data %>%
  left_join(population, by = "GEOID") %>%
  select(
    GEOID,
    NAME,
    population,
    total_housing_units,
    housing_pre1980_count,
    housing_pre1960_count,
    poverty_universe,
    poverty_count,
    total_occupied_units ,
    owner_occupied_units
  )



# Download 2020 census tract boundaries for New York
tract_boundaries <- tracts(
  state = "NY",
  year = 2020,
  cb = FALSE
)

census_sf <- tract_boundaries %>%
  left_join(census_data, by = "GEOID")


# Transform census_data to a projected CRS in meters
census_sf <- st_transform(census_sf, 5070)

# Create representative points within each tract
tract_points <- st_point_on_surface(census_sf)

# Calculate distances (meters)
dist_matrix <- st_distance(tract_points, tri_active)

# Convert to a numeric matrix
dist_m <- units::drop_units(dist_matrix)

# Check dimensions
dim(dist_m)

# Airborne lead emissions
emissions <- tri_active$Air.Releases..lb.

# Function to calculate distance-decay exposure
calc_exposure <- function(radius) {
  weights <- exp(-dist_m / radius) # Calculate exponential decay weights
  weights[dist_m > radius] <- 0 # Exclude facilities outside the specified radius
  exposure <- as.numeric(weights %*% emissions)  # Multiply weights by emissions and sum across facilities
  return(exposure)
}

tract_exposure <- census_sf %>%
  st_drop_geometry() %>%
  transmute(
    GEOID,
    exposure_500m = calc_exposure(500),
    exposure_1km  = calc_exposure(1000),
    exposure_2km  = calc_exposure(2000)
  )

summary(tract_exposure)

# Identify NTAs with the highest estimated exposure
tract_exposure %>%
  arrange(desc(exposure_1km)) %>%
  select(GEOID, exposure_500m,
         exposure_1km, exposure_2km) %>%
  head(10)

# Join census data to emissions exposure at tract level
census_exposure_sf <- census_sf %>%
  left_join(tract_exposure, by = "GEOID") %>%
  filter(!is.na(population))


#################################### SPATIAL INTERPOLATION, 2020 TRACT to 2010 NTA

# Calculate original tract area
census_exposure_sf$tract_area <-
  as.numeric(st_area(census_exposure_sf))

# create intersection
tract_nta <- st_intersection(
  census_exposure_sf,
  bll_sf #12.19 changed
)

# Calculate intersection area
tract_nta$intersection_area <-
  as.numeric(st_area(tract_nta))

################################## ALLOCATE TRACT DATA to NTA, AREA WEIGHTED

TRACT_NTA_INTERSECTION <- tract_nta %>%
  mutate(
    # Area allocation weight
    area_proportion = intersection_area / tract_area,
    
    # Population
    allocated_population = population * area_proportion,
    
    # Housing counts
    allocated_housing_pre1980_count =
      housing_pre1980_count * area_proportion,
    
    allocated_housing_pre1960_count =
      housing_pre1960_count * area_proportion,
    
    allocated_total_housing_units =
      total_housing_units * area_proportion,
    
    # Poverty counts
    allocated_below_poverty_count =
      poverty_count * area_proportion,
    
    allocated_poverty_universe =
      poverty_universe * area_proportion,
    
    # Housing tenure counts
    allocated_owner_occupied_units =
      owner_occupied_units * area_proportion,
    
    allocated_occupied_housing_units =
      total_occupied_units * area_proportion
  )

NTA_CENSUS_EXPOSURE <- TRACT_NTA_INTERSECTION %>%
  st_drop_geometry() %>%
  group_by(NTACode) %>%
  summarise(
    
    # Population
    total_population = sum(allocated_population, na.rm = TRUE),
    
    # TRI exposure (population-weighted)
    exposure_500m = weighted.mean(
      exposure_500m, allocated_population, na.rm = TRUE
    ),
    
    exposure_1km = weighted.mean(
      exposure_1km, allocated_population, na.rm = TRUE
    ),
    
    exposure_2km = weighted.mean(
      exposure_2km, allocated_population, na.rm = TRUE
    ),
    
    # Housing counts
    housing_pre1980_count =
      sum(allocated_housing_pre1980_count, na.rm = TRUE),
    
    housing_pre1960_count =
      sum(allocated_housing_pre1960_count, na.rm = TRUE),
    
    total_housing_units =
      sum(allocated_total_housing_units, na.rm = TRUE),
    
    # Poverty counts
    below_poverty_count =
      sum(allocated_below_poverty_count, na.rm = TRUE),
    
    poverty_universe =
      sum(allocated_poverty_universe, na.rm = TRUE),
    
    # Housing tenure counts
    owner_occupied_units =
      sum(allocated_owner_occupied_units, na.rm = TRUE),
    
    occupied_housing_units =
      sum(allocated_occupied_housing_units, na.rm = TRUE),
    
    .groups = "drop"
  )

############################ CALCULATE PERCENTS FOR FINAL NTA DATASET
###calculate percentages
NTA_CENSUS_EXPOSURE <- NTA_CENSUS_EXPOSURE %>%
  mutate(
    
    # Older housing
    pct_housing_pre1980 =
      housing_pre1980_count / total_housing_units * 100,
    
    pct_housing_pre1960 =
      housing_pre1960_count / total_housing_units * 100,
    
    # Poverty
    pct_poverty =
      below_poverty_count / poverty_universe * 100,
    
    # Homeownership
    homeownership_rate =
      owner_occupied_units / occupied_housing_units * 100
  )

# Inspect exposure estimates
summary(NTA_CENSUS_EXPOSURE)

#join NTA level exposure to bll data
final_data <- bll_sf %>% #12.19 changed
  left_join(NTA_CENSUS_EXPOSURE, by = "NTACode")

############################# ADD LEAD SERVICE LINE DATA
final_data <- final_data %>%
  left_join(dep_nta_summary, by = "NTACode") %>%
  mutate(
    across(
      c(confirmed_lead_count, non_lead_count, unknown_count,
        non_applicable_count, galvanized_count, lead_related_count,
        eligible_count),
      ~ replace_na(.x, 0)
    )
  )

final_data %>%
  st_drop_geometry() %>%
  select(
    NTAName, confirmed_lead_count, galvanized_count,
    lead_related_count, eligible_count, lead_service_line_pct
  ) %>%
  arrange(desc(lead_service_line_pct)) %>%
  head()
################################## DATA CHECKS

# Check dimensions
dim(final_data)

# Check missing values
colSums(is.na(st_drop_geometry(final_data)))

# Check summary statistics
summary(st_drop_geometry(final_data))

# Check for impossible percentages
final_data %>%
  st_drop_geometry() %>%
  summarise(
    max_pre1980 = max(pct_housing_pre1980, na.rm = TRUE),
    max_pre1960 = max(pct_housing_pre1960, na.rm = TRUE),
    max_poverty = max(pct_poverty, na.rm = TRUE),
    max_homeownership = max(homeownership_rate, na.rm = TRUE)
  )

###########. EDA

library(tidyverse)

eda_data <- final_data %>%
  st_drop_geometry() %>%
  select(
    NTACode,
    NTAName,
    Number_elevated,
    Number_tested,
    Rate.per.1000,
    total_population,
    exposure_500m,
    exposure_1km,
    exposure_2km,
    pct_housing_pre1980,
    pct_housing_pre1960,
    pct_poverty,
    homeownership_rate,
    lead_service_line_pct
  )

missing_summary <- eda_data %>%
  summarise(
    across(
      everything(),
      ~ sum(is.na(.))
    )
  ) %>%
  pivot_longer(
    everything(),
    names_to = "Variable",
    values_to = "Missing_Count"
  ) %>%
  mutate(
    Missing_Pct = Missing_Count / nrow(eda_data) * 100
  ) %>%
  arrange(desc(Missing_Count))

print(missing_summary, n = Inf)

eda_data %>%
  count(NTACode) %>%
  filter(n > 1)

# Invalid geometries
sum(!st_is_valid(final_data), na.rm = TRUE)

# Empty geometries
sum(st_is_empty(final_data))

# Coordinate reference system
st_crs(final_data)

# Number of unique NTAs
n_distinct(final_data$NTACode)

# Number of records
nrow(final_data)

library(psych)

descriptive_stats <- eda_data %>%
  select(where(is.numeric)) %>%
  psych::describe()

descriptive_stats

##########histograms
eda_data %>%
  select(where(is.numeric)) %>%
  pivot_longer(
    everything(),
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  ggplot(aes(x = Value)) +
  geom_histogram(
    bins = 25,
    fill = "steelblue",
    color = "white"
  ) +
  facet_wrap(
    ~ Variable,
    scales = "free",
    ncol = 3
  ) +
  labs(
    title = "Distribution of Analytical Variables",
    x = NULL,
    y = "Number of NTAs"
  ) +
  theme_minimal()


########### thematic maps of explantary variables

library(sf)
library(dplyr)
library(tmap)

tmap_mode("plot")

# Common classification breaks
exposure_breaks <- c(
  0, 0.01, 0.1, 0.5, 1, 5, 10, 30
)

# Function to create exposure maps
make_exposure_map <- function(variable, title) {
  
  tm_shape(final_data) +
    tm_polygons(
      fill = variable,
      fill.scale = tm_scale_intervals(
        breaks = exposure_breaks,
        values = "brewer.YlOrRd"
      ),
      fill.legend = tm_legend(
        title = "Exposure index"
      ),
      col = "grey60",
      lwd = 0.3
    ) +
    tm_title(title) +
    tm_layout(
      frame = FALSE,
      legend.outside = TRUE
    )
}

# Create individual maps
map_500m <- make_exposure_map(
  "exposure_500m", "A. Exposure score at 500 m"
)

map_1km <- make_exposure_map(
  "exposure_1km", "B. Exposure score at 1 km"
)

map_2km <- make_exposure_map(
  "exposure_2km", "C. Exposure score at 2 km"
)

# Combine maps
fig3 <- tmap_arrange(
  map_500m,
  map_1km,
  map_2km,
  ncol = 3
)

fig3

make_covariate_map <- function(
    variable, title, legend_title, palette, breaks
) {
  
  tm_shape(final_data) +
    tm_polygons(
      fill = variable,
      fill.scale = tm_scale_intervals(
        breaks = breaks,
        values = palette
      ),
      fill.legend = tm_legend(
        title = legend_title
      ),
      col = "grey60",
      lwd = 0.3
    ) +
    tm_title(title) +
    tm_layout(
      frame = FALSE,
      legend.outside = TRUE
    )
}

map_housing <- make_covariate_map(
  variable = "pct_housing_pre1960",
  title = "A. Housing built before 1960",
  legend_title = "Housing units (%)",
  palette = "brewer.Oranges",
  breaks = c(0, 20, 40, 60, 80, 100)
)

map_housing

map_poverty <- make_covariate_map(
  variable = "pct_poverty",
  title = "B. Population below poverty level",
  legend_title = "Population (%)",
  palette = "brewer.Purples",
  breaks = c(0, 10, 20, 30, 40, 60)
)

map_poverty

map_homeownership <- make_covariate_map(
  variable = "homeownership_rate",
  title = "C. Homeownership",
  legend_title = "Occupied housing units (%)",
  palette = "brewer.Blues",
  breaks = c(0, 20, 40, 60, 80, 100)
)

map_homeownership

map_leadsl <- make_covariate_map(
  variable = "lead_service_line_pct",
  title = "D. Lead service line prevalence",
  legend_title = "Eligible service lines (%)",
  palette = "brewer.Reds",
  breaks = c(0, 10, 20, 30, 40, 50)
)

map_leadsl

fig4 <- tmap_arrange(
  map_housing,
  map_poverty,
  map_homeownership,
  map_leadsl,
  ncol = 2,
  nrow = 2
)

fig4

## modify final dataset to include leg transformed exposure scores, minimze influence of large values
# Log-transformed and standardized exposure
final_data$exposure_500m_log <- log1p(final_data$exposure_500m)
final_data$exposure_500m_log_z <- as.numeric(scale(final_data$exposure_500m_log))

final_data$exposure_1km_log <- log1p(final_data$exposure_1km)
final_data$exposure_1km_log_z <- as.numeric(scale(final_data$exposure_1km_log))

final_data$exposure_2km_log <- log1p(final_data$exposure_2km)
final_data$exposure_2km_log_z <- as.numeric(scale(final_data$exposure_2km_log))


####focus on exposure scores
final_data %>%
  select(
    exposure_500m_log,
    exposure_1km_log,
    exposure_2km_log
  ) %>%
  st_drop_geometry() %>%
  pivot_longer(
    everything(),
    names_to = "Distance",
    values_to = "Exposure"
  ) %>%
  ggplot(aes(x = Exposure)) +
  geom_histogram(
    bins = 30,
    fill = "steelblue",
    color = "white"
  ) +
  facet_wrap(~ Distance, scales = "free") +
  theme_minimal()



library(corrplot)

cor_data <- eda_data %>%
  select(
    Rate.per.1000,
    exposure_500m,
    exposure_1km,
    exposure_2km,
    pct_housing_pre1980,
    pct_housing_pre1960,
    pct_poverty,
    homeownership_rate,
    lead_service_line_pct
  )

cor_matrix <- cor(
  cor_data,
  use = "pairwise.complete.obs",
  method = "spearman"
)

round(cor_matrix, 2)

corrplot(
  cor_matrix,
  method = "color",
  type = "upper",
  addCoef.col = "black",
  tl.col = "black",
  tl.srt = 45,
  number.cex = 0.7,
  diag = FALSE
)

high_cor <- as.data.frame(
  as.table(cor_matrix)
) %>%
  rename(
    Variable_1 = Var1,
    Variable_2 = Var2,
    Correlation = Freq
  ) %>%
  filter(
    as.character(Variable_1) <
      as.character(Variable_2),
    abs(Correlation) >= 0.7
  ) %>%
  arrange(desc(abs(Correlation)))

high_cor


m_nb_500m <- glmmTMB(
  Number_elevated ~
    exposure_500m +
    pct_housing_pre1960 +
    pct_poverty +
    homeownership_rate +
    lead_service_line_pct +
    offset(log(Number_tested)),
  family = nbinom2,
  data = eda_data
)

check_collinearity(m_nb_1km)
###################### COMPARE POISSON AND NB MODELS
library(glmmTMB)
library(performance)
library(see)

m_pois_500 <- glmmTMB(
  round(Number_elevated) ~ 
    exposure_500m_log +
    pct_housing_pre1960 +
    pct_poverty +
    homeownership_rate +
    lead_service_line_pct +
    offset(log(Number_tested)),
  family = poisson(link = "log"),
  data = final_data
)


#check overdispersion 
check_overdispersion(m_pois_500)


#######decide to use negative binomial because Poisson is overdispersed

#########################SENSITIVITY ANALYSIS

#confirmed 1960 is a better variable to use than 1980

#negative binomial 
m_nb_base <- glmmTMB(
  Number_elevated ~
    exposure_500m_log + #test with exposure_1km and exposure_2km also
    offset(log(Number_tested)),
  family = nbinom2(link = "log"),
  data = final_data
)


#negative binomial 
m_nb_500 <- glmmTMB(
  Number_elevated ~
    exposure_500m_log +
    pct_housing_pre1960 + #tested with pre-1980 housing as well, 1960 was a better predictor 
    pct_poverty +
    homeownership_rate +
    lead_service_line_pct +
    offset(log(Number_tested)),
  family = nbinom2(link = "log"),
  data = final_data
)

m_nb_1<- glmmTMB(
  Number_elevated ~
    exposure_1km_log +
    pct_housing_pre1960 +
    pct_poverty +
    homeownership_rate +
    lead_service_line_pct +
    offset(log(Number_tested)),
  family = nbinom2(link = "log"),
  data = final_data
)


m_nb_2<- glmmTMB(
  Number_elevated ~
    exposure_2km_log +
    pct_housing_pre1960 +
    pct_poverty +
    homeownership_rate +
    lead_service_line_pct +
    offset(log(Number_tested)),
  family = nbinom2(link = "log"),
  data = final_data
)

#compare models
AIC(m_nb_500,m_nb_1,m_nb_2)



summary(m_nb_500)
summary(m_nb_1)
summary(m_nb_2)


# Create queen contiguity neighbors
nb <- poly2nb(final_data, queen = TRUE)

# Create spatial weights
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)

resid_pois <- residuals(
  m_pois_500, type = "pearson"
)

resid_nb <- residuals(
  m_nb_500, type = "pearson"
)


moran_pois <- moran.test(
  resid_pois,
  lw,
  zero.policy = TRUE
)

moran_nb <- moran.test(
  resid_nb,
  lw,
  zero.policy = TRUE
)

moran_pois
moran_nb

frequentist_comparison <- tibble(
  Model = c("Poisson", "Negative Binomial"),
  AIC = c(
    AIC(m_pois_500),
    AIC(m_nb_500)
  ),
  Morans_I = c(
    unname(moran_pois$estimate[1]),
    unname(moran_nb$estimate[1])
  ),
  P_value = c(
    moran_pois$p.value,
    moran_nb$p.value
  )
) %>%
  mutate(
    Delta_AIC = AIC - min(AIC)
  ) %>%
  select(
    Model, AIC, Delta_AIC,
    Morans_I, P_value
  )

frequentist_comparison_formatted <-
  frequentist_comparison %>%
  mutate(
    AIC = round(AIC, 2),
    Delta_AIC = round(Delta_AIC, 2),
    Morans_I = round(Morans_I, 3),
    P_value = ifelse(
      P_value < 0.001,
      "<0.001",
      sprintf("%.3f", P_value)
    )
  )


print(frequentist_comparison_formatted, width = Inf)

final_model <- m_nb_500  # log transformed exposure performs best


#################### TEST FOR REMAINING AUTOCORRELATION
# Extract model residuals
final_data$residuals_500m <- residuals(m_nb_500, type = "pearson")
final_data$residuals_1km <- residuals(m_nb_1, type = "pearson")
final_data$residuals_1km_lean <- residuals(m_nb_1_lean, type = "pearson")
final_data$residuals_2km <- residuals(m_nb_2, type = "pearson")

final_data$residuals_final <- residuals(final_model, type = "pearson")

# Create queen contiguity neighbors
nb <- poly2nb(final_data, queen = TRUE)

# Create spatial weights
lw <- nb2listw(nb, style = "W", zero.policy = TRUE)


# Global Moran's I
moran.test(
  final_data$residuals_500m,
  lw,
  zero.policy = TRUE
)

moran.plot(
  final_data$residuals_500m,
  lw,
  zero.policy = TRUE
)


########################################### LISA for RESIDUALS

# Calculate Local Moran's I
residual_local_m <- localmoran(final_data$residuals_final, listw = lw, zero.policy = TRUE)

# View the first few rows of the results
head(residual_local_m)

# Adjust p-values using False Discovery Rate (FDR)
res_local_m_p_adj <- p.adjust(residual_local_m[, 5], method = "fdr")

# Get the Moran Plot quadrant for each location
quadrant <- attr(residual_local_m, "quadr")[, "pysal"]

# Set significance level
p_cutoff <- 0.05

# Create cluster classification column
final_data$cluster <- "Not Significant"

# Classify significant clusters and outliers
final_data$cluster[quadrant == "High-High" & res_local_m_p_adj < p_cutoff] <- "High-High"

final_data$cluster[quadrant == "Low-Low" & res_local_m_p_adj < p_cutoff] <- "Low-Low"

final_data$cluster[quadrant == "High-Low" & res_local_m_p_adj < p_cutoff] <- "High-Low"

final_data$cluster[quadrant == "Low-High" & res_local_m_p_adj < p_cutoff] <- "Low-High"

# Convert cluster column to factor
final_data$cluster <- factor(
  final_data$cluster,
  levels = c("High-High", "Low-Low", "High-Low",
             "Low-High", "Not Significant")
)

# Define color palette
map_colors <- c(
  "High-High" = "#D7191C",
  "Low-Low" = "#2C7BB6",
  "High-Low" = "#FDAE61",
  "Low-High" = "#ABD9E9",
  "Not Significant" = "grey90"
)

# Create LISA cluster map
tm_shape(final_data) +
  tm_polygons(
    fill = "cluster",
    fill.scale = tm_scale_categorical(values = map_colors),
    fill.legend = tm_legend(title = "LISA Cluster")
  ) +
  tm_title("BLL Clusters", size = 1.1) +
  tm_layout(
    legend.position = c("right", "top")
  )

#######residuals not distributed around 0
plot(
  fitted(final_model),
  residuals(final_model, type = "pearson"),
  xlab = "Fitted values",
  ylab = "Pearson residuals"
)

abline(h = 0, lty = 2)

summary(residuals(final_model, type = "pearson"))




##############Create cloropleth of BLL

library(viridis)
library(ggspatial)

# Create map
bll_map <- ggplot(final_data) +
  geom_sf(
    aes(fill = Rate.per.1000),
    color = "white",
    linewidth = 0.15
  ) +
  scale_fill_gradientn(
    colours = c(
      "#FFF7EC",
      "#FDD49E",
      "#FC8D59",
      "#D7301F",
      "#7F0000"
    ),
    name = "BLL rate\nper 1,000",
    na.value = "grey90"
  ) +
  labs(
    title = "Childhood Blood Lead Levels Across NYC",
    subtitle = "Rate of elevated childhood blood lead levels",
    caption = "Source: NYC Healthy Homes childhood blood lead surveillance data"
  ) +
  coord_sf(datum = NA) +
  theme_void() +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      color = "#292524"
    ),
    plot.subtitle = element_text(
      size = 10,
      color = "#57534E"
    ),
    plot.caption = element_text(
      size = 8,
      color = "#78716C"
    ),
    legend.position = "right",
    legend.title = element_text(size = 9, face = "bold"),
    legend.text = element_text(size = 8),
    plot.background = element_rect(
      fill = "#FFFEFA",
      color = NA
    ),
    panel.background = element_rect(
      fill = "#FFFEFA",
      color = NA
    ),
    plot.margin = margin(15, 15, 15, 15)
  )

bll_map

# Export high-resolution map
ggsave(
  "NYC_BLL_Choropleth.png",
  bll_map,
  width = 10,
  height = 9,
  dpi = 300,
  bg = "#FFFEFA"
)


################reisudal mapping

library(tmap)

tmap_mode("plot")

residual_map <- tm_shape(final_data) +
  tm_polygons(
    fill = "residuals_final",
    fill.scale = tm_scale_intervals(
      style = "pretty",
      midpoint = 0,
      values = "-RdBu"
    ),
    fill.legend = tm_legend(
      title = "Model residuals",
      position = tm_pos_out("right", "center")
    ),
    col = "white",
    lwd = 0.4
  ) +
  tm_layout(
    title = "Spatial Distribution of Model Residuals",
    title.position = tm_pos_in("center", "top"),
    title.size = 1.2,
    bg.color = "#FFFEFA",
    frame = FALSE,
    legend.title.size = 0.9,
    legend.text.size = 0.8,
    inner.margins = c(0.03, 0.03, 0.03, 0.03)
  )

residual_map

###################### TRI map 

library(sf)
library(ggplot2)
library(dplyr)

library(classInt)

jenks <- classIntervals(
  tri_active$Air.Releases..lb.,
  n = 4,
  style = "jenks"
)


jenks_labels <- paste0(
  round(jenks$brks[-length(jenks$brks)], 0),
  "–",
  round(jenks$brks[-1], 0)
)

tri_map <- ggplot() +
  geom_sf(
    data = final_data,
    fill = "#F1EEE8",
    color = "white",
    linewidth = 0.2
  ) +
  geom_sf(
    data = tri_active,
    aes(
      size = cut(
        Air.Releases..lb.,
        breaks = jenks$brks,
        include.lowest = TRUE,
        labels = jenks_labels
      )
      ,
      fill = cut(
        Air.Releases..lb.,
        breaks = jenks$brks,
        include.lowest = TRUE,
        labels = jenks_labels
      )
    ),
    shape = 21,
    color = "white",
    stroke = 0.7,
    alpha = 0.95
  ) +
  scale_size_manual(
    values = c(3.5, 4.5, 5.5, 7.5),
    name = "Lead emissions (lb/year)",
  )+
  scale_fill_manual(
    values = c(
      "#F4A6B8",
      "#D9365B",
      "#A9153D",
      "#650D2B"
    ),
    name = "Lead emissions (lb/year)",
  ) +

  labs(
    title = "Industrial Air Lead Emissions Across NYC",
    subtitle = "EPA Toxic Release Inventory facilities",
    caption = "Source: EPA Toxic Release Inventory"
  ) +
  coord_sf(datum = NA) +
  theme_void() +
  theme(
    plot.title = element_text(
      size = 18,
      face = "bold",
      color = "#292524"
    ),
    plot.subtitle = element_text(
      size = 10,
      color = "#57534E"
    ),
    legend.position = "right",
    legend.title = element_text(face = "bold"),
    plot.background = element_rect(
      fill = "#FFFEFA",
      color = NA
    ),
    panel.background = element_rect(
      fill = "#FFFEFA",
      color = NA
    )
  )

tri_map


##############coefficient plot: 

library(broom.mixed)
library(dplyr)
library(ggplot2)


coef_nb <- tidy(
  final_model,
  effects = "fixed",
  component = "cond"
) %>%
  filter(term != "(Intercept)") %>%
  mutate(
    RR = exp(estimate),
    lower = exp(estimate - 1.96 * std.error),
    upper = exp(estimate + 1.96 * std.error),
    significant = p.value < 0.05,
    term = recode(
      term,
      exposure_1km = "Industrial lead exposure (1 km)", #change if choosing different final model
      pct_housing_pre1960 = "Housing built before 1960 (%)",
      pct_poverty = "Poverty (%)",
      homeownership_rate = "Homeownership (%)",
      lead_service_line_pct = "Lead-related service lines (%)"
    ),
    term = factor(term, levels = rev(term))
  )

coef_plot <- ggplot(coef_nb, aes(x = RR, y = term)) +
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  geom_errorbar(
    aes(
      xmin = lower,
      xmax = upper,
      color = significant
    ),
    orientation = "y",
    width = 0.15,
    linewidth = 0.9
  ) +
  geom_point(
    aes(color = significant),
    size = 4
  ) +
  geom_text(
    aes(
      x = max(upper) + 0.008,
      label = sprintf(
        "%.3f (%.3f–%.3f)",
        RR, lower, upper
      )
    ),
    hjust = 0,
    size = 3.8,
    color = "#292524"
  ) +
  scale_color_manual(
    values = c(
      "FALSE" = "#B8A6AC",
      "TRUE" = "#9B2945"
    ),
    guide = "none"
  ) +
  scale_x_log10(
    breaks = c(0.98, 1.00, 1.02, 1.04, 1.06, 1.08),
    expand = expansion(mult = c(0.05, 0.65))
  ) +
  labs(
    title = "Factors Associated with Elevated Blood Lead Levels",
    subtitle = "Negative binomial regression | 2 km exposure model",
    x = "Adjusted rate ratio (95% CI)",
    y = NULL,
    caption = paste(
      "Rate ratios per one-percentage-point increase for percentage-based predictors",
      "and per one-unit increase in industrial exposure score.",
      "Muted points indicate p ≥ 0.05.",
      sep = "\n"
    )
  ) +
  theme_minimal(base_size = 13) +
  theme(
    plot.title = element_text(
      face = "bold",
      size = 18,
      color = "#292524"
    ),
    plot.subtitle = element_text(
      size = 11,
      color = "#57534E"
    ),
    panel.grid.major.y = element_blank(),
    panel.grid.minor = element_blank(),
    axis.text.y = element_text(
      color = "#292524",
      size = 11
    ),
    plot.caption = element_text(
      color = "grey40",
      size = 9,
      hjust = 0
    ),
    plot.background = element_rect(
      fill = "#FFFEFA",
      color = NA
    )
  )

coef_plot

######################  Bayesian negative binomial regression with a BYM2 spatial random effect
# ============================================================
# PREPARE DATA FOR BAYESIAN SPATIAL REGRESSION
# ============================================================

library(INLA)
library(sf)
library(spdep)
library(dplyr)
library(tidyr)
library(ggplot2)
library(tmap)

# Select outcome, denominator, geographic identifiers,
# and explanatory variables
bym_sf <- final_data %>%
  select(
    NTACode,
    NTAName,
    Number_elevated,
    Number_tested,
    exposure_1km,
    exposure_1km_log,
    exposure_500m,
    exposure_500m_log,
    exposure_2km,
    exposure_2km_log,
    pct_housing_pre1960,
    pct_poverty,
    homeownership_rate,
    lead_service_line_pct
  ) 
  

# ============================================================
# STANDARDIZE CONTINUOUS PREDICTORS
# ============================================================

# Center predictors at zero and scale to unit variance
# Coefficients represent associations per 1 SD increase
bym_sf <- bym_sf %>%
  mutate(
    across(
      c(
        exposure_500m_log,
        exposure_1km_log,
        exposure_2km_log,
        pct_housing_pre1960,
        pct_poverty,
        homeownership_rate,
        lead_service_line_pct
      ),
      ~ as.numeric(scale(.)),
      .names = "{.col}_z"
    )
  )

# Check standardized predictors for non-finite values
# This also detects predictors with zero variance
stopifnot(
  all(
    is.finite(
      as.matrix(
        bym_sf %>%
          st_drop_geometry() %>%
          select(ends_with("_z"))
      )
    )
  )
)


# ============================================================
# CONSTRUCT SPATIAL NEIGHBORHOOD STRUCTURE
# ============================================================

# Define neighbors using queen contiguity:
# NTAs sharing a boundary or vertex are considered neighbors
nta_nb <- poly2nb(
  bym_sf,
  queen = TRUE,
  row.names = as.character(bym_sf$NTACode)
)


# ============================================================
# CREATE SPATIAL WEIGHTS FOR RESIDUAL DIAGNOSTICS
# ============================================================

# Create row-standardized weights using the same
# neighborhood structure as the BYM2 models
bym_lw <- nb2listw(
  nta_nb,
  style = "W",
  zero.policy = TRUE
)


# ============================================================
# CREATE INLA ADJACENCY GRAPH
# ============================================================

# Export neighborhood relationships to INLA graph format
nb2INLA(
  file = "nta_adjacency.graph",
  nb = nta_nb
)

# Import adjacency graph for BYM2 spatial random effects
nta_graph <- inla.read.graph("nta_adjacency.graph")

# Assign sequential spatial identifiers corresponding
# to node positions in the INLA adjacency graph
bym_sf$spatial_id <- seq_len(nrow(bym_sf))

# Remove geometry to create the INLA modeling dataset
bym_data <- bym_sf %>%
  st_drop_geometry()


# ============================================================
# BAYESIAN SPATIAL COUNT REGRESSION
# ============================================================

# Non-spatial model formula (fixed effects only)
# Used for both Poisson and negative binomial regression
formula_nb <- Number_elevated ~
  exposure_500m_log_z +
  pct_housing_pre1960_z +
  pct_poverty_z +
  homeownership_rate_z +
  lead_service_line_pct_z

# Spatial model formula
# Retain the same fixed effects and add a BYM2 random effect
formula_bym2 <- update(
  formula_nb,
  . ~ . + f(
    spatial_id,
    model = "bym2",
    graph = nta_graph,
    
    # Scale spatial variance for interpretability
    scale.model = TRUE,
    
    # Apply identifiability constraints
    constr = TRUE,
    
    # Account for disconnected spatial components
    adjust.for.con.comp = TRUE,
    
    # Specify penalized complexity (PC) priors
    hyper = list(
      
      # Prior on overall random-effect precision
      # P(random-effect SD > 1) = 0.01
      prec = list(
        prior = "pc.prec",
        param = c(1, 0.01)
      ),
      
      # Prior on spatial mixing parameter (Phi)
      phi = list(
        prior = "pc",
        param = c(0.5, 0.5)
      )
    )
  )
)

# ============================================================
# FIT BAYESIAN MODELS USING INLA
# ============================================================

# Create a reusable function to fit models with consistent
# data, offset, fixed-effect priors, and evaluation criteria
fit_inla <- function(formula, family) {
  
  inla(
    formula,
    family = family,
    data = bym_data,
    
    # Number tested: equivalent to a log-denominator offset
    E = bym_data$Number_tested,
    
    # Standard normal priors for fixed-effect slopes
    control.fixed = list(mean = 0, prec = 1),
    
    # Compute posterior fitted values
    control.predictor = list(compute = TRUE),
    
    # Compute model evaluation metrics and retain
    # configurations for subsequent posterior sampling
    control.compute = list(
      dic = TRUE,
      waic = TRUE,
      cpo = TRUE,
      config = TRUE
    )
  )
}

# Fit non-spatial Poisson and negative binomial models
m_pois_inla <- fit_inla(formula_nb, "poisson")
m_nb_inla <- fit_inla(formula_nb, "nbinomial")

# Fit spatial BYM2 Poisson and negative binomial models
m_bym2_pois <- fit_inla(formula_bym2, "poisson")
m_bym2_nb <- fit_inla(formula_bym2, "nbinomial")

# Review model summaries
summary(m_pois_inla)
summary(m_nb_inla)
summary(m_bym2_pois)
summary(m_bym2_nb)

# Store models in a named list for subsequent comparisons
models <- list(
  "Non-spatial Poisson" = m_pois_inla,
  "Non-spatial NB" = m_nb_inla,
  "BYM2 Poisson" = m_bym2_pois,
  "BYM2 NB" = m_bym2_nb
)


# ============================================================
# CALCULATE PREDICTED COUNTS AND RESIDUALS
# ============================================================

# Confirm that spatial and non-spatial datasets are aligned
stopifnot(
  nrow(bym_sf) == nrow(bym_data),
  identical(
    as.character(bym_sf$NTACode),
    as.character(bym_data$NTACode)
  ),
  identical(
    as.character(bym_sf$NTACode),
    attr(bym_lw$neighbours, "region.id")
  ),
  all(is.finite(bym_sf$Number_tested)),
  all(bym_sf$Number_tested > 0)
)

# INLA returns fitted rates when using the E argument.
# Multiply fitted rates by the number tested to obtain
# posterior mean predicted counts.

bym_sf <- bym_sf %>%
  mutate(
    # Predicted counts for each model
    predicted_pois =
      m_pois_inla$summary.fitted.values$mean * Number_tested,
    
    predicted_nb =
      m_nb_inla$summary.fitted.values$mean * Number_tested,
    
    predicted_bym2_pois =
      m_bym2_pois$summary.fitted.values$mean * Number_tested,
    
    predicted_bym2_nb =
      m_bym2_nb$summary.fitted.values$mean * Number_tested,
    
    # Raw residuals: observed counts minus predicted counts
    residual_pois = Number_elevated - predicted_pois,
    residual_nb = Number_elevated - predicted_nb,
    residual_bym2_pois = Number_elevated - predicted_bym2_pois,
    residual_bym2_nb = Number_elevated - predicted_bym2_nb,
    
    # Pearson residuals for Poisson models
    # Standardize residuals by conditional outcome SD
    pearson_pois = residual_pois / sqrt(predicted_pois),
    pearson_bym2_pois =
      residual_bym2_pois / sqrt(predicted_bym2_pois)
  )

# Verify that predicted and observed counts are comparable
bym_sf %>%
  st_drop_geometry() %>%
  select(
    NTAName,
    Number_elevated,
    starts_with("predicted_")
  ) %>%
  head(10)

# Compare the number of NTAs
nrow(bym_sf)
length(bym_lw$neighbours)

# Compare the first 10 identifiers
head(bym_sf$NTACode, 10)
head(attr(bym_lw$neighbours, "region.id"), 10)

# Check whether both objects contain the same NTAs,
# regardless of their ordering
setequal(
  as.character(bym_sf$NTACode),
  attr(bym_lw$neighbours, "region.id")
)


# ============================================================
# RESIDUAL SPATIAL AUTOCORRELATION
# ============================================================

# Create a reusable function to calculate Global Moran's I
# Positive values indicate clustering of similar residuals
get_moran <- function(residuals) {
  
  result <- moran.test(
    residuals,
    bym_lw,
    zero.policy = TRUE
  )
  
  # Extract the observed statistic and p-value
  tibble(
    Morans_I = unname(result$estimate[1]),
    Expected_I = unname(result$estimate[2]),
    P_value = result$p.value
  )
}

# Store raw residual vectors using consistent model names
residuals_list <- list(
  "Non-spatial Poisson" = bym_sf$residual_pois,
  "Non-spatial NB" = bym_sf$residual_nb,
  "BYM2 Poisson" = bym_sf$residual_bym2_pois,
  "BYM2 NB" = bym_sf$residual_bym2_nb
)

# Calculate Moran's I for all four models
moran_comparison <- purrr::imap_dfr(
  residuals_list,
  ~ get_moran(.x) %>% mutate(Model = .y)
) %>%
  select(Model, everything())

# View residual spatial autocorrelation results
moran_comparison

# Additional diagnostic: Moran's I of Pearson residuals
# for the preferred BYM2 Poisson model
get_moran(bym_sf$pearson_bym2_pois)

# ============================================================
# MODEL PERFORMANCE AND SPATIAL DIAGNOSTICS
# ============================================================

# Extract WAIC and DIC from all four fitted models
model_comparison <- purrr::imap_dfr(
  models,
  ~ tibble(
    Model = .y,
    WAIC = .x$waic$waic,
    DIC = .x$dic$dic
  )
) %>%
  
  # Calculate differences relative to the best-fitting model
  mutate(
    Delta_WAIC = WAIC - min(WAIC),
    Delta_DIC = DIC - min(DIC)
  ) %>%
  
  # Incorporate residual spatial autocorrelation diagnostics
  left_join(moran_comparison, by = "Model") %>%
  
  # Rank models by WAIC (lower is preferred)
  arrange(WAIC)

# Display combined model comparison table
model_comparison

# ============================================================
# COMPARE POSTERIOR FIXED-EFFECT ESTIMATES
# ============================================================

# Create function to extract posterior rate ratios
# and 95% credible intervals from INLA models
extract_rr <- function(model) {
  
  model$summary.fixed %>%
    as.data.frame() %>%
    tibble::rownames_to_column("Variable") %>%
    transmute(
      Variable,
      
      # Posterior mean on the log-rate scale
      Beta = mean,
      
      # Posterior median on the rate-ratio scale
      RR = exp(`0.5quant`),
      
      # Transform credible interval to rate-ratio scale
      Lower_CrI = exp(`0.025quant`),
      Upper_CrI = exp(`0.975quant`),
      
      # Estimated percentage change in elevated BLL rate
      Percent_Change = (RR - 1) * 100
    )
}

# Extract fixed effects from all four models
coefficient_comparison <- purrr::imap_dfr(
  models,
  ~ extract_rr(.x) %>% mutate(Model = .y)
) %>%
  select(Model, everything())

# Compare TRI exposure associations across models
coefficient_comparison %>%
  filter(Variable == "exposure_500m_z")

# Examine all fixed effects for the preferred model
coefficient_comparison %>%
  filter(Model == "BYM2 Poisson")


# ============================================================
# FOREST PLOT OF POSTERIOR RATE RATIOS
# ============================================================

# Create readable variable labels and remove the intercept
coefficient_comparison %>%
  filter(Variable != "(Intercept)") %>%
  mutate(
    Variable = recode(
      Variable,
      exposure_500m_log_z = "TRI exposure (500 m)",
      pct_housing_pre1960_z = "Housing built before 1960",
      pct_poverty_z = "Poverty",
      homeownership_rate_z = "Homeownership",
      lead_service_line_pct_z = "Lead service lines"
    )
  ) %>%
  
  # Plot rate ratios and credible intervals by model
  ggplot(aes(x = RR, y = Variable, color = Model)) +
  
  # Reference line indicating no association
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  # Plot 95% credible intervals
  geom_errorbar(
    aes(xmin = Lower_CrI, xmax = Upper_CrI),
    orientation = "y",
    width = 0.15,
    position = position_dodge(width = 0.6)
  ) +
  
  # Plot posterior median rate ratios
  geom_point(
    size = 2.5,
    position = position_dodge(width = 0.6)
  ) +
  
  # Apply logarithmic scale to rate ratios
  scale_x_log10() +
  
  labs(
    title = "Comparison of Bayesian Count Regression Models",
    subtitle = "Spatial and non-spatial model specifications",
    x = "Rate Ratio per 1 SD Increase (95% CrI)",
    y = NULL,
    color = "Model"
  ) +
  theme_minimal() +
  theme(legend.position = "bottom")

# ============================================================
# BYM2 SPATIAL HYPERPARAMETERS
# ============================================================

# Compare spatial hyperparameters between BYM2 models
# Phi: proportion of random-effect variance that is spatial
# Precision: inverse of overall random-effect variance
m_bym2_pois$summary.hyperpar
m_bym2_nb$summary.hyperpar

# Calculate posterior probability of a positive association
# between TRI exposure and elevated BLL in the BYM2 Poisson model
prob_positive <- 1 - inla.pmarginal(
  0,
  m_bym2_pois$marginals.fixed$exposure_500m_log_z
)

prob_positive


# Extract posterior summaries of combined BYM2 random effects
# The first n entries correspond to the combined neighborhood effects
spatial_effects <- m_bym2_pois$summary.random$spatial_id %>%
  as.data.frame() %>%
  slice_head(n = nrow(bym_sf)) %>%
  transmute(
    spatial_id = ID,
    spatial_effect = mean,
    residual_RR = exp(`0.5quant`),
    lower_CrI = exp(`0.025quant`),
    upper_CrI = exp(`0.975quant`)
  )

# Confirm spatial identifiers are aligned
stopifnot(
  identical(
    as.integer(spatial_effects$spatial_id),
    as.integer(bym_sf$spatial_id)
  )
)

# Join posterior random effects to NTA geometries
bym_map <- bym_sf %>%
  left_join(spatial_effects, by = "spatial_id")

# Map residual relative rates
map_residual_rr <- tm_shape(bym_map) +
  tm_polygons(
    fill = "residual_RR",
    fill.scale = tm_scale_intervals(
      breaks = c(0, 0.5, 0.75, 0.9, 1,
                 1.1, 1.25, 1.5, Inf),
      values = "brewer.RdBu",
      midpoint = 1
    ),
    fill.legend = tm_legend(
      title = "Residual Relative Rate"
    ),
    col = "grey60",
    lwd = 0.4
  ) +
  tm_title("BYM2 Neighborhood Random Effects") +
  tm_layout(frame = FALSE)


#########mapping uncertainty
# Classify neighborhoods based on posterior credible intervals
# Classify neighborhood random effects using 95% CrIs
bym_map <- bym_map %>%
  mutate(
    residual_class = case_when(
      lower_CrI > 1 ~ "Elevated",
      upper_CrI < 1 ~ "Reduced",
      TRUE ~ "Uncertain"
    ),
    residual_class = factor(
      residual_class,
      levels = c("Reduced", "Uncertain", "Elevated")
    )
  )

# Map posterior credible interval classifications
map_residual_class <- tm_shape(bym_map) +
  tm_polygons(
    fill = "residual_class",
    fill.scale = tm_scale_categorical(
      values = c(
        "Reduced" = "#2166AC",
        "Uncertain" = "#D9D9D9",
        "Elevated" = "#B2182B"
      )
    ),
    fill.legend = tm_legend(
      title = "Posterior Classification"
    ),
    col = "grey60",
    lwd = 0.4
  ) +
  tm_title("BYM2 Neighborhood Random Effects: 95% CrI") +
  tm_layout(frame = FALSE)

map_residual_class

# Summarize neighborhood classifications
bym_map %>%
  st_drop_geometry() %>%
  count(residual_class) %>%
  mutate(percent = round(100 * n / sum(n), 1))

##combine both plots
fig11 <- tmap_arrange(
  map_residual_rr +
    tm_title("A. Posterior median residual rate ratios"),
  
  map_residual_class +
    tm_title("B. Credible interval classification"),
  
  ncol = 2,
  nrow = 1
)

fig11

#compare to LISA

lisa_comparison <- bym_map %>%
  st_drop_geometry() %>%
  left_join(
    bll_sf %>%
      st_drop_geometry() %>%
      select(NTACode, cluster, Rate.per.1000),
    by = "NTACode"
  ) %>%
  filter(
    !is.na(cluster),
    cluster != "Not Significant"
  ) %>%
  select(
    NTAName,
    Rate.per.1000,
    cluster,
    residual_RR,
    lower_CrI,
    upper_CrI,
    residual_class
  )

print(as_tibble(lisa_comparison), n = Inf)

bym_map %>%
  st_drop_geometry() %>%
  filter(residual_class != "Uncertain") %>%
  select(
    NTACode,
    NTAName,
    residual_class,
    residual_RR,
    lower_CrI,
    upper_CrI
  ) %>%
  arrange(residual_class, desc(residual_RR)) %>%
  as_tibble() %>%
  print(n = Inf)
# ============================================================
# PREPARE DATA FOR EXPOSURE DISTANCE SENSITIVITY ANALYSIS
# ============================================================

# Remove geometry for INLA modeling
sens_data <- bym_sf %>%
  st_drop_geometry()

# ============================================================
# CREATE FUNCTION FOR SENSITIVITY MODELS
# ============================================================

fit_sensitivity <- function(exposure_var, spatial = FALSE) {
  
  # Construct the fixed-effects regression formula
  # All covariates remain constant across specifications
  model_formula <- reformulate(
    termlabels = c(
      exposure_var,
      "pct_housing_pre1960_z",
      "pct_poverty_z",
      "homeownership_rate_z",
      "lead_service_line_pct_z"
    ),
    response = "Number_elevated"
  )
  
  # Add BYM2 random effects for spatial models
  if (spatial) {
    
    model_formula <- update(
      model_formula,
      . ~ . + f(
        spatial_id,
        model = "bym2",
        graph = nta_graph,
        scale.model = TRUE,
        constr = TRUE,
        adjust.for.con.comp = TRUE,
        hyper = list(
          prec = list(
            prior = "pc.prec",
            param = c(1, 0.01)
          ),
          phi = list(
            prior = "pc",
            param = c(0.5, 0.5)
          )
        )
      )
    )
  }
  
  # Select likelihood based on model specification
  # Spatial: Poisson
  # Non-spatial: Negative binomial
  model_family <- if (spatial) "poisson" else "nbinomial"
  
  # Fit Bayesian regression model using INLA
  inla(
    model_formula,
    family = model_family,
    data = sens_data,
    
    # Number of children tested as the exposure denominator
    E = sens_data$Number_tested,
    
    # Retain existing fixed-effect priors
    control.fixed = list(
      mean = 0,
      prec = 1
    ),
    
    # Calculate posterior fitted values
    control.predictor = list(compute = TRUE),
    
    # Calculate model comparison and diagnostic statistics
    control.compute = list(
      dic = TRUE,
      waic = TRUE,
      cpo = TRUE,
      config = TRUE
    )
  )
}

# ============================================================
# FIT EXPOSURE DISTANCE SENSITIVITY MODELS
# ============================================================

# Non-spatial negative binomial models
m_nb_500m <- fit_sensitivity(
  "exposure_500m_log_z",
  spatial = FALSE
)

m_nb_2km <- fit_sensitivity(
  "exposure_2km_log_z",
  spatial = FALSE
)

# Bayesian BYM2 Poisson models
m_bym2_pois_500m <- fit_sensitivity(
  "exposure_500m_log_z",
  spatial = TRUE
)

m_bym2_pois_2km <- fit_sensitivity(
  "exposure_2km_log_z",
  spatial = TRUE
)

# Store all six models, including existing 1 km models
sensitivity_models <- list(
  "NB_500m" = m_nb_500m,
  "NB_1km" = m_nb_inla,
  "NB_2km" = m_nb_2km,
  "BYM2_500m" = m_bym2_pois_500m,
  "BYM2_1km" = m_bym2_pois,
  "BYM2_2km" = m_bym2_pois_2km
)

# ============================================================
# EXTRACT SENSITIVITY ANALYSIS RESULTS
# ============================================================

extract_sensitivity <- function(model, model_name) {
  
  # Identify exposure distance from model name
  distance <- sub(".*_", "", model_name)
  
  # Identify standardized exposure variable
  exposure_var <- paste0("exposure_", distance, "_log_z")
  
  # Identify model specification
  model_type <- if (grepl("^BYM2", model_name)) {
    "BYM2 Poisson"
  } else {
    "Non-spatial NB"
  }
  
  # Extract posterior summary for exposure coefficient
  coef <- model$summary.fixed[exposure_var, ]
  
  # Calculate posterior median rate ratio
  rr <- exp(coef[["0.5quant"]])
  
  # Calculate posterior probability of a positive association
  prob_positive <- 1 - inla.pmarginal(
    0,
    model$marginals.fixed[[exposure_var]]
  )
  
  # Convert fitted rates to predicted counts
  predicted_counts <-
    model$summary.fitted.values$mean *
    sens_data$Number_tested
  
  # Calculate raw count residuals
  residuals <-
    sens_data$Number_elevated - predicted_counts
  
  # Assess residual spatial autocorrelation
  # Use existing Bayesian-specific spatial weights
  moran <- moran.test(
    residuals,
    bym_lw,
    zero.policy = TRUE
  )
  
  # Return model results
  tibble(
    Model = model_type,
    Distance = distance,
    Beta = coef$mean,
    RR = rr,
    Lower_CrI = exp(coef[["0.025quant"]]),
    Upper_CrI = exp(coef[["0.975quant"]]),
    Percent_Change = (rr - 1) * 100,
    Prob_Positive = prob_positive,
    WAIC = model$waic$waic,
    DIC = model$dic$dic,
    Morans_I = unname(moran$estimate[1]),
    P_value = moran$p.value
  )
}

# Apply extraction function to all six models
sensitivity_results <- purrr::imap_dfr(
  sensitivity_models,
  ~ extract_sensitivity(.x, .y)
) %>%
  
  # Set logical ordering of exposure distances
  mutate(
    Distance = factor(
      Distance,
      levels = c("500m", "1km", "2km")
    )
  ) %>%
  
  # Calculate differences from best-performing model
  mutate(
    Delta_WAIC = WAIC - min(WAIC),
    Delta_DIC = DIC - min(DIC)
  ) %>%
  
  # Organize results by exposure distance and model
  arrange(Distance, Model)

# Display complete results
print(sensitivity_results, width = Inf)

# ============================================================
# FORMAT SENSITIVITY ANALYSIS RESULTS TABLE
# ============================================================

sensitivity_table <- sensitivity_results %>%
  mutate(
    
    # Combine rate ratio and credible interval
    `RR (95% CrI)` = sprintf(
      "%.3f (%.3f–%.3f)",
      RR,
      Lower_CrI,
      Upper_CrI
    ),
    
    # Format estimated percentage change
    `Percent Change` = sprintf(
      "%.1f%%",
      Percent_Change
    ),
    
    # Format posterior probability
    `P(Beta > 0)` = sprintf(
      "%.1f%%",
      Prob_Positive * 100
    ),
    
    # Round model performance statistics
    across(
      c(WAIC, DIC, Delta_WAIC),
      ~ round(., 1)
    ),
    
    # Round spatial autocorrelation statistic
    Morans_I = round(Morans_I, 3),
    
    # Format Moran's I p-value
    P_value = format.pval(
      P_value,
      digits = 3,
      eps = 0.001
    )
  ) %>%
  
  # Retain relevant reporting columns
  select(
    Distance,
    Model,
    `RR (95% CrI)`,
    `Percent Change`,
    `P(Beta > 0)`,
    WAIC,
    Delta_WAIC,
    Morans_I,
    P_value
  )

# View formatted results
print(sensitivity_table, width = Inf)

# Export results for reporting
write.csv(
  sensitivity_table,
  "exposure_sensitivity_results.csv",
  row.names = FALSE
)

# ============================================================
# FOREST PLOT OF EXPOSURE SENSITIVITY RESULTS
# ============================================================

sensitivity_plot <- sensitivity_results %>%
  
  # Set readable exposure distance labels
  mutate(
    Distance = factor(
      Distance,
      levels = c("2km", "1km", "500m"),
      labels = c("2 km", "1 km", "500 m")
    )
  ) %>%
  
  # Plot rate ratios by exposure distance and model
  ggplot(
    aes(
      x = RR,
      y = Distance,
      color = Model
    )
  ) +
  
  # Reference line indicating no association
  geom_vline(
    xintercept = 1,
    linetype = "dashed",
    color = "grey50"
  ) +
  
  # Plot 95% posterior credible intervals
  geom_errorbar(
    aes(
      xmin = Lower_CrI,
      xmax = Upper_CrI
    ),
    orientation = "y",
    width = 0.15,
    position = position_dodge(width = 0.5)
  ) +
  
  # Plot posterior median rate ratios
  geom_point(
    size = 3,
    position = position_dodge(width = 0.5)
  ) +
  
  # Use logarithmic rate-ratio scale
  scale_x_log10() +
  
  # Assign consistent model colors
  scale_color_manual(
    values = c(
      "Non-spatial NB" = "#D95F02",
      "BYM2 Poisson" = "#2166AC"
    )
  ) +
  
  # Add descriptive labels
  labs(
    title = "Sensitivity of TRI Exposure Associations",
    subtitle = "Comparison across exposure distances and spatial specifications",
    x = "Rate Ratio per 1 SD Increase (95% CrI)",
    y = "Exposure Distance",
    color = "Model"
  ) +
  
  theme_minimal() +
  theme(
    legend.position = "bottom",
    panel.grid.minor = element_blank()
  )

# Display plot
sensitivity_plot

# Export high-resolution figure
ggsave(
  "exposure_sensitivity_forest_plot.png",
  sensitivity_plot,
  width = 8,
  height = 5,
  dpi = 300
)

########################## transformed variable summary 
library(dplyr)
library(tidyr)
library(e1071)

transformed_summary <- sens_data %>%
  select(
    exposure_500m_log_z,
    exposure_1km_log_z,
    exposure_2km_log_z,
    pct_housing_pre1960_z,
    pct_poverty_z,
    homeownership_rate_z,
    lead_service_line_pct_z
  ) %>%
  pivot_longer(
    cols = everything(),
    names_to = "Variable",
    values_to = "Value"
  ) %>%
  group_by(Variable) %>%
  summarise(
    Mean = mean(Value, na.rm = TRUE),
    Median = median(Value, na.rm = TRUE),
    Min = min(Value, na.rm = TRUE),
    Max = max(Value, na.rm = TRUE),
    SD = sd(Value, na.rm = TRUE),
    Skewness = e1071::skewness(
      Value, na.rm = TRUE, type = 2
    ),
    .groups = "drop"
  ) %>%
  mutate(across(where(is.numeric), ~ round(.x, 3)))

print(transformed_summary, n = Inf)

