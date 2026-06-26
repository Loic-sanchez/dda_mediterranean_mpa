# -------------------------------------------------------------------------------------
# Creation of Presence-Absence Matrices for Species and Family
# -------------------------------------------------------------------------------------
# This R script is designed to create presence-absence matrices for species and families based on 
# eDNA and GBIF data. The script processes data to generate raster layers and dataframes that indicate 
# the presence or absence of different taxa across the study area.
  
#-------------- INDEX
  
#      1. (R)  Libraries
#
#      2. (R)  Data Loading: 
#              - Load pre-processed data files that contain species occurrence data from eDNA and GBIF sources.
#              - Load a template SpatRaster which will be used for raster operations.
#
#      3. (R)  Function to Make Presence/Absence Raster & Dataframe from eDNA and GBIF data:
#              - Define a function (`r_prab_fct`) to create presence-absence rasters and dataframes for species and families.
#              - The function takes lists of taxa, eDNA data, and GBIF occurrence data as inputs and processes them to 
#              generate rasters indicating the presence (1) or absence (0) of each taxon.
#              - The function also combines eDNA and GBIF data, rasterizes the presence/absence information, and 
#              converts it into a dataframe.
#
#      4. (R)  SPECIES presence/absence :
#              - Use the function defined in step 3 to generate presence-absence data specifically for species.
#              - Save the resulting rasters and dataframes for species presence/absence.
#
#      5. (R)  FAMILY presence/absence :
#              - Similarly, use the function to create presence-absence data for families.
#              - Save the resulting rasters and dataframes for family presence/absence.
#
#      6. (R)  Saving Outputs: Save all generated presence-absence rasters and 
#              dataframes into a single RData file for future analysis.
  
  
#      1. (R) Libraries ---- 

library(dplyr)
library(terra)

#      2. (R)  Data Loading ----

load("Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata")
load("Outputs/01_read_cleaning/02_get_gbif_occ.Rdata")

r <- rast("Outputs/r.tif") # template SpatRaster

r_prab_fct <- function(taxo_list, m_edna_prab, list_occ){
  
  edna_sampling <- data.frame(code = rownames(m_edna_prab), sampling = 1, 
                              x = as.numeric(metadata_clean$longitude_start_DD), y = as.numeric(metadata_clean$latitude_start_DD))%>%
    dplyr::select(x,y)
  p_edna_sampling <- terra::vect(edna_sampling,
                                 crs = "EPSG:4326", geom = c("x","y"))
  r_edna_sampling <- terra::rasterize(p_edna_sampling, r, background = 0)
  
  xy_edna <- c()
  for (i in 1:length(taxo_list)){
    xy_edna_1 <- data.frame(code = rownames(m_edna_prab), prab = m_edna_prab[,taxo_list[i]], 
                            x = as.numeric(metadata_clean$longitude_start_DD), y = as.numeric(metadata_clean$latitude_start_DD),
                            taxo = taxo_list[i])%>%
      mutate(type = "edna") %>%
      filter(prab == 1) %>%
      dplyr::select(x,y, taxo, type)
    xy_edna <- rbind(xy_edna,xy_edna_1)
  }
  
  
  xy_gbif <- data.frame(
    x = list_occ$decimalLongitude,
    y = list_occ$decimalLatitude,
    taxo = list_occ[[1]],
    type = "gbif"
  )
  
  xy <- rbind(xy_edna, xy_gbif)
  xy <- split(xy, xy$taxo)
  
  list_r_prab <- c()
  for (i in 1:length(xy)){
    p <- terra::vect(as.data.frame(xy[i]),
                     crs = "EPSG:4326", geom = c(paste0(sub(" ",".",names(xy[i])),".x"),paste0(sub(" ",".",names(xy[i])),".y")))
    r1 <- terra::rasterize(p, r, background = 0)
    list_r_prab <- c(list_r_prab, r1)
    names(list_r_prab)[i] <- gsub(" ", "_", names(xy)[i])
  } 
  
  r_all <- rast(list_r_prab)
  r_all <- rast(list(r_all, r_edna_sampling))
  r_all <- ifel(r_all$last == 0, 0, r_all)
  
  # transform raster into a dataframe
  
  df_prab <- as.data.frame(r_all, cells=TRUE, xy =TRUE)
  
  m_prab <- as.matrix(df_prab)
  rownames(m_prab) <- m_prab[,1]
  m_prab <- m_prab[,-(1:3)]
  m_prab <- m_prab[,colnames(m_prab) != "last"] 
  m_prab <- m_prab[rowSums(m_prab) >= 1,]  
  
  return(list(list_r_prab, r_all, df_prab, m_prab))
}

# Without GBIF 

r_prab_fct <- function(taxo_list, m_edna_prab){
  
  edna_sampling <- data.frame(code = rownames(m_edna_prab), sampling = 1, 
                              x = as.numeric(metadata_clean$longitude_start_DD), y = as.numeric(metadata_clean$latitude_start_DD))%>%
    dplyr::select(x,y)
  p_edna_sampling <- terra::vect(edna_sampling,
                                 crs = "EPSG:4326", geom = c("x","y"))
  r_edna_sampling <- terra::rasterize(p_edna_sampling, r, background = 0)
  
  xy_edna <- c()
  for (i in 1:length(taxo_list)){
    xy_edna_1 <- data.frame(code = rownames(m_edna_prab), prab = m_edna_prab[,taxo_list[i]], 
                            x = as.numeric(metadata_clean$longitude_start_DD), y = as.numeric(metadata_clean$latitude_start_DD),
                            taxo = taxo_list[i])%>%
      mutate(type = "edna") %>%
      filter(prab == 1) %>%
      dplyr::select(x,y, taxo, type)
    xy_edna <- rbind(xy_edna,xy_edna_1)
  }
  
  xy <- rbind(xy_edna)
  xy <- split(xy, xy$taxo)
  
  list_r_prab <- c()
  for (i in 1:length(xy)){
    p <- terra::vect(as.data.frame(xy[i]),
                     crs = "EPSG:4326", geom = c(paste0(sub(" ",".",names(xy[i])),".x"),paste0(sub(" ",".",names(xy[i])),".y")))
    r1 <- terra::rasterize(p, r, background = 0)
    list_r_prab <- c(list_r_prab, r1)
    names(list_r_prab)[i] <- gsub(" ", "_", names(xy)[i])
  } 
  
  r_all <- rast(list_r_prab)
  r_all <- rast(list(r_all, r_edna_sampling))
  r_all <- ifel(r_all$last == 0, 0, r_all)
  
  # transform raster into a dataframe
  
  df_prab <- as.data.frame(r_all, cells=TRUE, xy =TRUE)
  
  m_prab <- as.matrix(df_prab)
  rownames(m_prab) <- m_prab[,1]
  m_prab <- m_prab[,-(1:3)]
  m_prab <- m_prab[,colnames(m_prab) != "last"] 
  m_prab <- m_prab[rowSums(m_prab) >= 1,]  
  
  return(list(list_r_prab, r_all, df_prab, m_prab))
}

#      4. (R)  SPECIES presence/absence ----

prab_sp <- r_prab_fct(species_list, m_edna_prab_sp, gbif_occ_sp)
prab_sp <- r_prab_fct(species_list, m_edna_prab_sp)

list_r_prab_sp <- prab_sp[[1]]
r_all_sp <- prab_sp[[2]]
writeRaster(r_all_sp, "Outputs/r_all_sp.tif", overwrite = TRUE)
df_prab_sp <- prab_sp[[3]] 
m_prab_sp <- prab_sp[[4]]

#      5. (R)  FAMILY presence/absence ----

prab_fam <- r_prab_fct(family_list, m_edna_prab_fam, gbif_occ_fam)
prab_fam <- r_prab_fct(family_list, m_edna_prab_fam)

list_r_prab_fam <- prab_fam[[1]]
r_all_fam <- prab_fam[[2]]
df_prab_fam <- prab_fam[[3]]
m_prab_fam <- prab_fam[[4]]
m_prab_fam <- m_prab_fam[,colnames(m_prab_fam) != "last"]

#      6. (R)  Saving Outputs ----

save(list_r_prab_sp , r_all_sp , df_prab_sp , m_prab_sp,
     list_r_prab_fam , r_all_fam , df_prab_fam , m_prab_fam,
     file = "Outputs/02_analysis/01_prab_matrix.Rdata")
