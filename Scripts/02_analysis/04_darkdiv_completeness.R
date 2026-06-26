# -------------------------------------------------------------------------------------
# Dark diversity and Completeness Index Calculation ----
# -------------------------------------------------------------------------------------
# This R script calculates the dark diversity and completeness index for species, families, 
# and functional groups based on presence-absence matrices and suitability data.
  
#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Load data: Load pre-computed data files containing presence-absence matrices, species-to-functional groups mappings, 
#              and suitability matrices.
#      3. (R)  Extract the coordinates of raster cells: Extract coordinates and cell IDs from the presence-absence data to facilitate spatial analysis.
#
#      4. (R)  Function to compute observed diversity, dark diversity and completeness index
#
#      5. (R)  SPECIES dark diversity & completeness
#
#      6. (R)  FAMILY dark diversity & completeness
#
#      7. (R)  FUNCTION dark diversity & completeness
#
#      8. (R)  Writing summary table
#
#      9. (R)  Saving Outputs
  
  
#      1. (R) Libraries ----               

library(dplyr)
library(terra)
library(tidyverse)
library(grid)
library(gridExtra)
library(grDevices)
library(forcats)

#      2. (R) Load data ---- 

load("Outputs/02_analysis/01_prab_matrix.Rdata")
load("Outputs/02_analysis/02_sp_to_FE.Rdata")
load("Outputs/02_analysis/03_suit_matrix.Rdata")

#      3. (R) Extract the coordinates of raster cells ---- 

xy_cells <- df_prab_sp %>% dplyr::select(cell, x, y)

#      4. (R) Function to compute observed diversity, dark diversity and completeness index ----

DD_completeness <- function(df_suit, m_prab){
  
  DD <- df_suit 
  DD$cell = as.numeric(rownames(DD))
  
  DD$dark_div = rowSums(df_suit[, -length(df_suit)], na.rm = T)
  DD$obs_div = rowSums(m_prab, na.rm = TRUE)
  
  DD <- DD %>% dplyr::select(cell,dark_div,obs_div)
  
  DD$completeness <- log(DD$obs_div/(DD$dark_div))
  
  DD <- left_join(DD, xy_cells, by = "cell") %>% 
    dplyr::select(-cell) %>%
    base::as.matrix()
  
  return(DD)
}

# DD_sp <- DD_completeness(df_suit_sp, m_prab_sp)
# DD_sp[4,]

#      5. (R) SPECIES dark diversity & completeness ----

DD_sp <- DD_completeness(df_suit_sp, m_prab_sp)

# Create rasters for each value column separately

r_value1_sp <- terra::rast(DD_sp[, c(4, 5, 1)], crs = "EPSG:4326", type = "xyz")
r_value2_sp <- terra::rast(DD_sp[, c(4, 5, 2)], crs = "EPSG:4326", type = "xyz")
r_value3_sp <- terra::rast(DD_sp[, c(4, 5, 3)], crs = "EPSG:4326", type = "xyz")

r_stack_sp <- c(r_value1_sp, r_value2_sp, r_value3_sp)
names(r_stack_sp) <- c("dark", "obs", "comp")

terra::plot(r_stack_sp)

#      6. (R) FAMILY dark diversity & completeness ----

DD_fam <- DD_completeness(df_suit_fam, m_prab_fam)

# Create rasters for each value column separately
r_value1_fam <- terra::rast(DD_fam[, c(4, 5, 1)], crs = "EPSG:4326", type = "xyz")
r_value2_fam <- terra::rast(DD_fam[, c(4, 5, 2)], crs = "EPSG:4326", type = "xyz")
r_value3_fam <- terra::rast(DD_fam[, c(4, 5, 3)], crs = "EPSG:4326", type = "xyz")

r_stack_fam <- c(r_value1_fam, r_value2_fam, r_value3_fam)
names(r_stack_fam) <- c("dark", "obs", "comp")

terra::plot(r_stack_fam)

#      7. (R) FUNCTION dark diversity & completeness ----

DD_func <- DD_completeness(df_suit_func, m_prab_func)
DD_func[, 4:5] = DD_fam[, 4:5]

# Create rasters for each value column separately
r_value1_func <- terra::rast(DD_func[, c(4, 5, 1)], crs = "EPSG:4326", type = "xyz")
r_value2_func <- terra::rast(DD_func[, c(4, 5, 2)], crs = "EPSG:4326", type = "xyz")
r_value3_func <- terra::rast(DD_func[, c(4, 5, 3)], crs = "EPSG:4326", type = "xyz")

r_stack_func <- c(r_value1_func, r_value2_func, r_value3_func)
names(r_stack_func) <- c("dark", "obs", "comp")

terra::plot(r_stack_func)

#      9. (R) Saving Outputs ----

writeRaster(r_stack_sp, "Outputs/02_analysis/r_DD_sp.tif",overwrite=TRUE)
writeRaster(r_stack_fam, "Outputs/02_analysis/r_DD_fam.tif", overwrite=TRUE)
writeRaster(r_stack_func, "Outputs/02_analysis/r_DD_func.tif", overwrite=TRUE)

save(DD_sp, DD_fam, DD_func, summary_table,
       file = "Outputs/02_analysis/04_darkdiv_completeness.Rdata")

#### Lolo plot div ####

library(ggplot2)
library(reshape2)  # For reshaping the data
library(forcats)

# Reshape data to long format
DD_sp_long <- reshape2::melt(as.data.frame(DD_sp[, 1:3]), 
                          id.vars = NULL,
                          variable.name = "Metric",
                          value.name = "Value") |> 
  mutate(scale = "Species")

DD_fam_long <- reshape2::melt(as.data.frame(DD_fam[, 1:3]), 
                             id.vars = NULL,
                             variable.name = "Metric",
                             value.name = "Value") |> 
  mutate(scale = "Family")

DD_func_long <- reshape2::melt(as.data.frame(DD_func[, 1:3]), 
                              id.vars = NULL,
                              variable.name = "Metric",
                              value.name = "Value") |> 
  mutate(scale = "Functional entities")

DD_all = rbind(DD_sp_long, DD_fam_long, DD_func_long) 

DD_all$Metric = fct_recode(DD_all$Metric, 
                           "Dark diversity" = "dark_div",
                           "Observed diversity" = "obs_div", 
                           "Completeness" = "completeness")

DD_all$Metric = factor(DD_all$Metric, levels=c("Observed diversity", "Dark diversity", "Completeness"))

#### Plot maps ####

cor(values(r_stack_sp$obs), values(r_stack_sp$comp), use = "complete.obs")
cor(values(r_stack_fam$dark), values(r_stack_fam$obs), use = "complete.obs")
cor(values(r_stack_fam$comp), values(r_stack_sp$comp), use = "complete.obs")

# Sampling effort is biasing all these estimates so:

# Family and functional dimensions are not usable in this framework