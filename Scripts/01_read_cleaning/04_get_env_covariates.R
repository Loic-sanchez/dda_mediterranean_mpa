# -------------------------------------------------------------------------------------
# Environmental Covariates Extraction and Processing
# -------------------------------------------------------------------------------------
# This R script is designed to extract and process environmental covariates necessary for further analyses.
# It involves several steps, including importing various environmental datasets, 
# and performing raster-based operations to derive useful environmental covariates. These covariates include 
# bathymetry, habitat types, human impacts, protection status, and various oceanographic parameters. 
# The final output is a comprehensive set of raster layers that represent these covariates, which will be 
# used for further analysis.

#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: Load pre-existing RData files and raster files that contain the initial datasets needed for analysis.
#
#      3. (R)  Bathymetry: Import and process bathymetric data to create a raster layer representing ocean depth.
#
#      4. (R)  Habitats:
#              - Process habitat data to classify and aggregate different habitat types into meaningful categories.
#              - Generate raster layers for the most prevalent habitat types and calculate their proportions.
#
#      5. (R)  Human Impacts:
#              - Import data related to human impacts such as coastal constructions, professional fishing, and urbanization.
#              - Process and save this information in raster format.
#
#      6. (R)  Protection Status:
#              - Load and process data on marine protected areas (MPAs) and their protection status.
#              - Rasterize this data and calculate indices of protection.
#
#      7. (R)  Stacking Environmental Rasters: Combine all processed raster layers 
#              into a single raster stack, including environmental covariates and sampling data.
#
#      8. (R)  Correlation Analysis: Check correlations between different environmental variables
#              and perform ANOVA tests to assess relationships.


#      1. (R)  Libraries ----

library(dplyr)
library(terra)
library(readxl)
library(corrplot)
library(RColorBrewer)
library(rstatix)
library(tidyr)

#      2. (R)  Data Loading ----

load("Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata")

r <- terra::rast("Outputs/r.tif") # template SpatRaster

# filepath human impacts data
filepath_hfs <- "Data/human_impact/107543.tif"

# filepath biocenoses data
filepath_bioce <- "Data/Biocenose_donia/bioc_2023_medfr_100m_2154.tif"

# import protection status data
amp <- read_excel("Data/MetaData_AMP.xlsx", skip = 1)

#      3. (R)  Bathymetry ----

# Import data
med_ext <- ext(r)

bath <- marmap::getNOAA.bathy(lon1 = med_ext[1], lon2 = med_ext[2],
                              lat1 = med_ext[3], lat2 = med_ext[4],resolution=3)

# Convert them into a raster file (class SpatRaster)
r_bath <- terra::rast(marmap::as.raster(bath),
                      xmin = med_ext[1], xmax = med_ext[2],
                      ymin = med_ext[3], ymax = med_ext[4])

names(r_bath) <- "bathy"
r_bath <- ifel(r_bath$bathy > 0, 0, r_bath)
r_bath <- r_bath %>%
  project(r)

writeRaster(r_bath, file = "Outputs/01_read_cleaning/r_bath.tif", overwrite = TRUE)

# 3bis : T° and Chlo

r_temp <- terra::rast("Data/SST_MED_SST_L4_NRT_OBSERVATIONS_010_004_c_V2_analysed_sst_2.00E-10.00E_41.00N-44.00N_2017-01-01-2023-01-31.nc") 
r_temp = terra::project(r_temp, r, "average") 
r_temp <- app(r_temp, fun = mean, na.rm = TRUE)
r_temp <- focal(r_temp, w = matrix(1, 3, 3), fun = mean, na.rm = TRUE, na.policy = "only")
r_temp = r_temp - 273.15 
terra::plot(r_temp)

# 

r_chlo <- terra::rast("Data/cmems_obs-oc_med_bgc-plankton_my_l4-gapfree-multi-1km_P1D_CHL_2.01E-9.99E_41.00N-44.00N_2017-01-01-2023-12-31.nc")
r_chlo = terra::project(r_chlo, r, "average")
r_chlo <- app(r_chlo, fun = mean, na.rm = TRUE)
terra::plot(r_chlo)

# Sampling effort 

pts <- vect(metadata_clean, geom = c("longitude_start_DD", "latitude_start_DD"), crs = crs(r))
sampling_intensity <- rasterize(pts, r, fun = "count", background = 0)
plot(sampling_intensity)

#      4. (R)  Habitats ----

# (biocénoses Donia)

# Convert them into a raster file (class SpatRaster)

r_bioce <- terra::rast(filepath_bioce) %>% as.factor() %>% segregate()

names(r_bioce) <-  c("Association rhodolithes", "Association matte morte P.oceanica",
                     "Coralligene","P.oceanica","Roche du large", "Algues infralittorales",
                     "Galets infralittoraux","fonds meubles circalittoraux",
                     "Fonds meubles infralittoraux", "Habitats artificiels",
                     "Herbiers Cymodocess", "Zone bathyale","Herbier mixte", "Z.noltei")

r_bioce <- project(r_bioce, r, "sum") # project to r which has a lower resolution. The function "sum" compute ...

r_bioce$meadow_p = r_bioce$P.oceanica
r_bioce$meadow_c = r_bioce$`Herbiers Cymodocess`

r_bioce$soft_bottom <- app(r_bioce[[names(r_bioce) %in% c("fonds meubles circalittoraux","Fonds meubles infralittoraux")]], fun = "sum")

# r_bioce$caillou <- app(r_bioce[[names(r_bioce) %in% c("Roche du large","Galets infralittoraux")]], fun = "sum")

r_bioce$coralligenous <- app(r_bioce[[names(r_bioce) %in% c("Association rhodolithes","Coralligene")]], fun = "sum")

r_bioce <- r_bioce[[!(names(r_bioce) %in% c("P.oceanica",
                                            "Herbiers Cymodocess",
                                            "Herbier mixte",
                                            "Z.noltei",
                                            "fonds meubles circalittoraux", 
                                            "Roche du large",
                                            "Galets infralittoraux", 
                                            "Zone bathyale",
                                            "Fonds meubles infralittoraux",
                                            "Association rhodolithes",
                                            "Coralligene"))]]

names(r_bioce)

## main biocenose in a cell ----

fun <- function(i) { i / sum(i) } # function to compute proportion of each habitats in the new cells (with lower resolution)

r_bioce <- app(r_bioce, fun = fun)

r_max_bioce <- which.max(r_bioce)
names(r_max_bioce) <- "max_bioce"

values(r_max_bioce) <- case_when(values(r_max_bioce)== 1 ~ "Association matte morte P.oceanica",
                                values(r_max_bioce)== 3 ~ "Algues infralittorales",
                                values(r_max_bioce) == 6 ~ "zone bathyale",
                                values(r_max_bioce) == 7 ~ "meadow",
                                values(r_max_bioce) == 8 ~ "soft bottom",
                                values(r_max_bioce) == 9 ~ "corralligenous")

# save into a raster file (class SpatRaster)
writeRaster(r_max_bioce, file = "Outputs/01_read_cleaning/r_max_bioce.tif", overwrite = TRUE)

## number of biocenoses per cell ----

fun1 <- function(i) {sum(i !=0)}

r_n_bioce <- app(r_bioce, fun1)

names(r_n_bioce) <- "n_bioce"

# save into a raster file (class SpatRaster)
writeRaster(r_n_bioce, file = "Outputs/01_read_cleaning/r_n_bioce.tif", overwrite = TRUE)

#      5. (R)  Human Impacts  ----

# Convert them into a raster file (class SpatRaster)
r_hfs <- terra::rast(filepath_hfs) %>% project(r, method = "average")
r_hfs <- subset(r_hfs, c("coastal_constructions","professional_fishing","urbanization","marine_traffic"))

# save a raster file (class SpatRaster)
writeRaster(r_hfs, file = "Outputs/01_read_cleaning/r_hfs.tif", overwrite = TRUE)

#      6. (R)  Protection status ----

amp <- amp %>% dplyr::select(spygen_code,Index_MPA_num,protection,dist_min_fully_protected_MPA,Birthyear) 

amp <- left_join(amp, metadata_clean %>% select(longitude_start_DD, latitude_start_DD,spygen_code), by = "spygen_code") %>%
  select(-spygen_code)

colnames(amp) <- c("index_amp","protection","dist_min_fully_protected","Birthyear","x","y")

r_amp_protection <- terra::rasterize(cbind(amp$x, amp$y), # seem to need a matrix rather than a data frame
                 r,  # template SpatRaster
                 values = amp$protection, 
                 fun = "max", 
                 background = 0)

r_amp_index <- terra::rasterize(cbind( amp$x, amp$y), # seem to need a matrix rather than a data frame
                          r,  # template SpatRaster
                          values = amp$index_amp, 
                          fun = "mean", 
                          background = 0)

names(r_amp_index) <- "mpa_index"

writeRaster(r_amp_index, file = "Outputs/01_read_cleaning/r_amp_index.tif", overwrite = TRUE)

#      7. (R)  Stack all environmental rasters ----

# r_list <- list(r_bath, r_max_bioce, r_n_bioce, r_hfs, r_amp_index) # write all the SpatRasters in a list
# 
# r_ENV <- rast(r_list) # Create a large SpatRaster from the list : each layer is a covariate
# 
# edna_sampling <- data.frame(x = as.numeric(metadata_clean$longitude_start_DD), 
#                             y = as.numeric(metadata_clean$latitude_start_DD))
# 
# p_edna_sampling <- terra::vect(edna_sampling,
#                                crs = "EPSG:4326", geom = c("x","y"))
# 
# r_edna_sampling <- terra::rasterize(p_edna_sampling, r, background = 0)
# 
# r_ENV <- rast(list(r_ENV, r_edna_sampling))
# 
# r_ENV <- ifel(r_ENV$last == 0, NA, r_ENV) 
# 
# r_ENV <- r_ENV %>% subset(names(r_ENV)[1:8])
# 
# r_ENV$max_bioce <- droplevels(r_ENV$max_bioce)
# 
# writeRaster(r_ENV, file = "Rdata/r_ENV.tif", overwrite = TRUE)
# 
# df_ENV <- as.data.frame(r_ENV, cells = TRUE)

#      7BIS. (R)  Stack all environmental rasters ----

r_dead_matte = r_bioce$`Association matte morte P.oceanica`
r_algae = r_bioce$`Algues infralittorales`
r_meadow_p = r_bioce$meadow_p
r_meadow_c = r_bioce$meadow_c
r_soft = r_bioce$soft_bottom
r_cora = r_bioce$coralligenous
r_artif = r_bioce$`Habitats artificiels`
names(r_temp) = "Temperature" 
# names(r_chlo) = "Chlorophyll"
r_dna_effort = sampling_intensity

r_list <- list(r_bath, 
               r_dead_matte,
               r_algae,
               r_meadow_p,
               r_artif,
               r_meadow_c,
               r_soft,
               r_cora,
               r_n_bioce,
               r_hfs, 
               r_amp_index,
               r_temp, 
               r_dna_effort) # write all the SpatRasters in a list

r_ENV <- rast(r_list) # Create a large SpatRaster from the list : each layer is a covariate

edna_sampling <- data.frame(x = as.numeric(metadata_clean$longitude_start_DD), 
                            y = as.numeric(metadata_clean$latitude_start_DD))

p_edna_sampling <- terra::vect(edna_sampling,
                               crs = "EPSG:4326", geom = c("x","y"))

r_edna_sampling <- terra::rasterize(p_edna_sampling, r, background = 0)

r_ENV <- rast(list(r_ENV, r_edna_sampling))

r_ENV <- ifel(r_ENV$last == 0, NA, r_ENV) 

r_ENV <- r_ENV %>% subset(names(r_ENV)[1:16])

# r_ENV$max_bioce <- droplevels(r_ENV$max_bioce)

writeRaster(r_ENV, file = "Outputs/r_ENV.tif", overwrite = TRUE)

df_ENV <- as.data.frame(r_ENV, cells = TRUE, xy = T)
hist(rowSums(df_ENV[, 5:9]))

#      8. (R)  Correlation Analysis ----

## Continuous variables / Continuous variables ----
df_ENV_cont <- df_ENV[,c(4:19)]

M_ENV <- cor(df_ENV_cont, use = "na.or.complete")
corrplot(M_ENV, type="upper", order="hclust",
         col=brewer.pal(n=8, name="RdYlBu"))

#      9. (R)  Saving Outputs ----

save(df_ENV, file = "Outputs/01_read_cleaning/04_get_env_covariates.Rdata")