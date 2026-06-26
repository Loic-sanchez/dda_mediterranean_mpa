# -------------------------------------------------------------------------------------
# Script for Downloading and Cleaning Species Occurrence Data from GBIF
# -------------------------------------------------------------------------------------
# This script downloads and processes occurrence data from the Global Biodiversity 
# Information Facility (GBIF) for a list of species and families previously detected 
# through environmental DNA (eDNA) analysis. The objective is to extract spatially 
# referenced occurrence data for the Mediterranean Sea region, focusing on specific 
# criteria such as geographic extent and depth.


#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: The species list and family list derived from the eDNA dataset 
#              are loaded. These species and families are used to query GBIF for occurrence data.
#
#      3. (R)  Downloading Species Data: Occurrence data for the species list is retrieved from 
#              GBIF using the `occ_data()` function from the `rgbif` package. The data is filtered 
#              based on specific criteria, including human observations, occurrence, living specimen 
#              records, and a specified depth range (0-50 meters).
#
#      4. (R)  Processing the Downloaded Data: The occurrence data for each species is extracted, 
#              cleaned, and organized into a combined data frame. Species data with no records 
#              are removed. The process is repeated for the family-level occurrence data.
#
#      5. (R) Data Visualization: A basic map is generated using the `maps` package to visualize 
#             the occurrence points for each species. The map helps identify patterns in species 
#             distributions and highlights possible data issues, such as regularly spaced points 
#             that may represent survey grid centroids rather than exact sightings.
#
#      6. (R) Saving Outputs



#      1. (R)  Libraries ----

library(dplyr)
library(rgbif)
library(maps)
library(terra)


#      2. (R)  Data Loading ----

load("Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata")

r <- rast("Outputs/r.tif")

#      3. (R)  Downloading GBIF Data ----

## Species occurrences ----

# download GBIF occurrence data for these species; this may take a long time if there are many data points!

keys <- sapply(species_list, function(sp) name_backbone(name = sp)$usageKey)

download <- occ_download(
  pred_and(
    pred_in("taxonKey", keys),             # safer than scientificName
    pred("hasCoordinate", TRUE),
    pred_in("basisOfRecord", c("HUMAN_OBSERVATION","OCCURRENCE","LIVING_SPECIMEN",
                               "MACHINE_OBSERVATION","OBSERVATION")),
    pred_gte("year", 2018),
    pred_lte("year", 2023),
    pred_gte("depth", 0),
    pred_lte("depth", 50),
    pred_gte("decimalLongitude", 2),
    pred_lte("decimalLongitude", 10),
    pred_gte("decimalLatitude", 41),
    pred_lte("decimalLatitude", 44)
  )
)

occ_download_meta(download)  # see if it’s finished
occ_download_get(download, overwrite = TRUE) %>%
  occ_download_import() -> gbif_data


## Family occurrences ----

family_keys <- sapply(family_list, function(fam) {
  name_backbone(name = fam, rank = "family")$usageKey
})

# Submit download

download_fam <- occ_download(
  pred_and(
    pred_in("taxonKey", family_keys),
    pred("hasCoordinate", TRUE),
    pred_in("basisOfRecord", c("HUMAN_OBSERVATION","OCCURRENCE",
                               "LIVING_SPECIMEN","MACHINE_OBSERVATION","OBSERVATION")),
    pred_gte("year", 2018),
    pred_lte("year", 2023),
    pred_gte("depth", 0),
    pred_lte("depth", 50),
    pred_gte("decimalLongitude", 2),
    pred_lte("decimalLongitude", 10),
    pred_gte("decimalLatitude", 41),
    pred_lte("decimalLatitude", 44)
  )
)

# Check status
occ_download_meta(download_fam)

# When it's finished:
occ_download_get(download_fam, overwrite = TRUE) %>%
  occ_download_import() -> gbif_data_fam


#      4. (R)  Processing the Downloaded Data ----

## Species occurrences ----

# # create and fill a list with only the 'data' section for each species:

gbif_occ_sp <- gbif_data[ , c( 
                              "species",
                              "decimalLongitude", 
                              "decimalLatitude", 
                              "occurrenceStatus", 
                              "depth")]

gbif_occ_sp <- subset(gbif_occ_sp, species %in% species_list)

## Family occurrences ----

# create and fill a list with only the 'data' section for each family:

gbif_occ_fam <- gbif_data_fam[ , c("family",
                              "decimalLongitude", 
                              "decimalLatitude", 
                              "occurrenceStatus", 
                              "depth")]
gbif_occ_fam <- subset(gbif_occ_fam, family %in% family_list)

gbif_occ_sp <- subset(gbif_occ_sp, occurrenceStatus == "PRESENT")
gbif_occ_fam <- subset(gbif_occ_fam, occurrenceStatus == "PRESENT")

#      5. (R) Saving Outputs ----

save(gbif_occ_sp, gbif_occ_fam, file = "Outputs/01_read_cleaning/02_get_gbif_occ.Rdata")
