################
# Sampling Map #
################

library(rnaturalearth)
library(rnaturalearthdata)
library(ggplot2)
library(sf)
library(terra)
library(ggspatial)
library(grid)


# Define spatial extent ----

med_ext <- ext(2,10,41,44) # define the spatial extent of the study area


# Create an empty raster with the spatial extent, projection and resolution, using terra::rast ----


r <- terra::rast(xmin = med_ext[1], ymin = med_ext[3], xmax = med_ext[2], ymax = med_ext[4], 
                 crs = "EPSG:4326", resolution = 0.05, vals = 0)

world <- ne_countries(scale = "large", returnclass = "sf") %>% 
  st_transform(4326)

# Import and clean metadata ----

high_dda_points <- data.frame(cell = as.double(site_high_dda$subject2))
high_dda_points <- left_join(high_dda_points, df_prab_sp %>% select(cell,x,y), by = "cell")

high_dda_points <- st_as_sf(high_dda_points, coords = c("x", "y"), 
                            crs = 4326, agr = "constant")

low_dda_points <- data.frame(cell = as.double(site_low_dda$cell))
low_dda_points <- left_join(low_dda_points, df_ENV, by = "cell")

low_dda_points <- st_as_sf(low_dda_points, coords = c("x", "y"), 
                            crs = 4326, agr = "constant")

grob <- grobTree(textGrob("Mediterranean Sea", x=0.35,  y=0.4, hjust=0,
                          gp=gpar(col="grey", fontsize=16, fontface="italic")))
# Function to plot observed diversity ----

dda_map <- ggplot(data = world)+
  geom_sf(color = "white", fill = "lightgrey") +
  geom_sf(data = high_dda_points, size = 4, shape = 23, color = "white", fill = "red") +
  geom_sf(data = low_dda_points, size = 4, shape = 23, color = "white", fill = "mediumseagreen") +
  coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
  #geom_sf(data = med, color = "black", fill = "grey")+
  labs(y= "", x = "")+
  theme_minimal()+
  annotation_scale() +
  annotation_custom(grob) +
  annotation_north_arrow(location = "bl", which_north = "true", 
                         height = unit(1, "cm"), width = unit(1, "cm"),
                         pad_x = unit(0.6, "in"), pad_y = unit(0.3, "in"),
                         style = north_arrow_fancy_orienteering)+
  theme(#title = element_text(size = 12),
    panel.border = element_rect(colour = "darkgrey", fill=NA, size=1),
    panel.grid = element_blank())
dda_map

ggsave(edna_map, file = "Plots/edna_map.tiff", device = "tiff", width = 6, height = 3.5)


