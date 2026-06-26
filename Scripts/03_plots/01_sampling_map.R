# Sampling Map ----

#-------------- INDEX

#      1. (R)  Libraries
#      2. (R)  Data Loading
#      3. (R)  Compute species suitability matrix
#      4. (R)  Retrieve coordinates 
#      5. (R)  Compute function suitability matrix
#      6. (R)  Save


#      1. (R) Libraries ----  

library(rnaturalearth)
library(rnaturalearthdata)
library(ggplot2)
library(sf)
library(terra)
library(ggspatial)
library(grid)


#      2. (R)  Data Loading ----

load("Outputs/01_read_cleaning/01_get_sp_edna_data.Rdata") # just to get "metadata_clean"

r <- terra::rast("Outputs/r.tif") # template SpatRaster

world <- ne_countries(scale = "large", returnclass = "sf") %>% 
  st_transform(4326)

# Retrieve coordinates ----

sampling_points <- st_as_sf(metadata_clean, coords = c("longitude_start_DD", "latitude_start_DD"), 
                  crs = 4326, agr = "constant")

grob <- grobTree(textGrob("Mediterranean Sea", x=0.35,  y=0.4, hjust=0,
                          gp=gpar(col="darkgrey", fontsize=16, fontface="italic")))

# Function to plot observed diversity ----
# 
# edna_map <- ggplot(data = world)+
#   geom_sf(color = "white", fill = "lightgrey") +
#   geom_sf(data = sampling_points, size = 1, shape = 23, color = "white", fill = "mediumseagreen") +
#   coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
#   #geom_sf(data = med, color = "black", fill = "grey")+
#   labs(y= "", x = "")+
#   theme_minimal()+
#   annotation_scale() +
#   annotation_custom(grob) +
#   annotation_north_arrow(location = "bl", which_north = "true", 
#                          height = unit(1, "cm"), width = unit(1, "cm"),
#                          pad_x = unit(0.6, "in"), pad_y = unit(0.3, "in"),
#                          style = north_arrow_fancy_orienteering)+
#   theme(#title = element_text(size = 12),
#     panel.border = element_rect(colour = "darkgrey", fill=NA, size=1),
#     panel.grid = element_blank())
# edna_map
# 
# ggsave(edna_map, file = "Outputs/03_plots/edna_map.tiff", device = "tiff", width = 6, height = 3.5)
# ggsave(edna_map, file = "Outputs/03_plots/edna_map.jpg", device = "jpg", width = 6, height = 3.5)


# edna_map_jdd <- ggplot(data = world)+
#   geom_sf(color = "white", fill = "lightgrey") +
#   geom_sf(data = sampling_points, size = 3, shape = 21, color = "white", fill = "purple") +
#   coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
#   #geom_sf(data = med, color = "black", fill = "grey")+
#   labs(y= "", x = "")+
#   theme_minimal()+
#   annotation_scale() +
#   annotation_custom(grob) +
#   theme(#title = element_text(size = 12),
#     panel.border = element_rect(colour = "darkgrey", fill=NA, size=1),
#     panel.grid = element_blank(),
#     axis.text = element_blank())
# edna_map_jdd
# ggsave(edna_map_jdd, file = "Plots/edna_map_jdd.tiff", device = "tiff", width = 6, height = 3.5)

# gbif_map_jdd <- ggplot(data = world)+
#   geom_sf(color = "white", fill = "lightgrey") +
#   geom_point(data = gbif_occ_sp, aes(x = decimalLongitude, y = decimalLatitude),
#              size = 1, shape = 21, color = "white", fill = "mediumseagreen") +
#   coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
#   #geom_sf(data = med, color = "black", fill = "grey")+
#   labs(y= "", x = "")+
#   theme_minimal()+
#   annotation_scale() +
#   annotation_custom(grob) +
#   theme(#title = element_text(size = 12),
#     panel.border = element_rect(colour = "darkgrey", fill=NA, size=1),
#     panel.grid = element_blank(),
#     axis.text = element_blank())
# gbif_map_jdd
# ggplotly()

#### Lolo proposal ####

library(ggOceanMaps)  # Optional for ocean background
library(ggplot2)
library(sf)
library(ggspatial)
library(rnaturalearth)
library(rnaturalearthhires)
library(rnaturalearthdata)
library(patchwork)
library(terra)
library(grid)

# Load high-resolution world map
world <- ne_countries(scale = "large", returnclass = "sf")
world = rnaturalearthhires::countries10 %>% 
  st_transform(4326)

sampling_points = metadata_clean %>% 
  dplyr::left_join(amp %>% 
                     dplyr::select(spygen_code, 
                                   Index_MPA_num, 
                                   dist_min_fully_protected_MPA), 
                   by = "spygen_code") %>% 
  dplyr::mutate(full = ifelse(dist_min_fully_protected_MPA == 0, "Full", "Unprotected"))

sampling_points <- st_as_sf(sampling_points, coords = c("longitude_start_DD", "latitude_start_DD"), 
                            crs = 4326,
                            agr = "constant") 

r <- terra::rast("Outputs/r.tif") # template SpatRaster
xlim_vals <- ext(r)[1:2]  
ylim_vals <- ext(r)[3:4]  

grob <- grobTree(textGrob("Mediterranean Sea", x=0.35,  y=0.4, hjust=0,
                          gp=gpar(col="#7c888c", fontsize=10, fontface="italic")))

edna_map = ggplot() +
  geom_sf(data = world, fill = "#7c888c", color = "#2A2A2A", linewidth = 0.4, alpha = 0.9) +
  geom_sf(data = sampling_points %>% dplyr::filter(full == "Unprotected"), 
          # aes(fill = full), 
          size = 1.25, shape = 21, 
          fill = "#ff882f",
          # color = "#d06c1b",
          stroke = 0.3, 
          alpha = 1, 
          na.rm = TRUE) +
  geom_sf(data = sampling_points %>% dplyr::filter(full == "Full"), 
          # aes(fill = full), 
          size = 1.25, shape = 21, 
          fill = "#2fa6ff",
          # color = "#d06c1b",
          stroke = 0.3, 
          alpha = 1, 
          na.rm = TRUE) +
  annotation_scale(line_width = 0.75,
                   text_col = "white",  
                   line_col = "white",
                   height = unit(0.1, "cm")) +
  annotation_custom(grob) +
  annotation_north_arrow(location = "tr", 
                         which_north = "true", 
                         height = unit(1, "cm"), 
                         width = unit(1, "cm"),
                         pad_x = unit(0.25, "cm"),
                         pad_y = unit(0.25, "cm"),
                         style = north_arrow_fancy_orienteering) +
  coord_sf(xlim = c(2, 10.5), ylim = c(41,44.5), expand = FALSE) +
  theme(
    # legend.position = "none",  # Hide legend
    panel.background = element_rect(fill = "#101b1e", 
                                    color = NA,
                                    size = 1), # Dark background
    plot.background = element_rect(fill = "white", 
                                   color = NA),  
    panel.border = element_rect(colour = "black",
                                fill = NA,
                                linewidth = 1),
    panel.grid = element_blank(),  # Remove grid lines
    axis.text = element_text(color = "black", size = 5),  # Keep axis text visible
    axis.ticks = element_line(color = "black", linewidth = 0.1),
    plot.margin = margin(l = 10, t = 10, b = 10, r = 10)) 

# ggsave(edna_map, file = "Outputs/03_plots/edna_map_lolo.tiff", device = "tiff", width = 6, height = 3.5)
ggsave(edna_map, file = "Outputs/03_plots/edna_map_lolo.jpg", device = "jpg", width = 6, height = 3.5)

# Ajouter encart #

xlim_vals <- ext(r)[1:2]
ylim_vals <- ext(r)[3:4]

france = ggplot() +
  geom_sf(
    data = world,
    fill = "#7c888c",
    color = "#2A2A2A",
    alpha = 0.9,
    linewidth = 0.4
  ) +
  coord_sf(xlim = c(-20, 20),
           ylim = c(35, 60),
           expand = FALSE) +
  geom_rect(
    aes(
      xmin = 2,
      xmax = 10,
      ymin = 41,
      ymax = 44
    ),
    color = "#fb882a",
    fill = NA,
    linewidth = 1
  ) +
  theme(
    legend.position = "none",
    # Hide legend
    panel.background = element_rect(
      fill = "#101b1e",
      color = NA,
      size = 1
    ),
    # Dark background
    # plot.background = element_rect(fill = "white", color = NA),
    panel.border = element_rect(
      colour = "black",
      fill = NA,
      linewidth = 1
    ),
    panel.grid = element_blank(),
    # Remove grid lines
    axis.text = element_blank(),
    # Keep axis text visible
    axis.ticks = element_blank(),
    plot.margin = margin(0, 0, 0, 0, "pt"),
    plot.background = element_rect(
      colour = "black",
      fill = NA,
      size = 1
    )
  )

ggsave(france, file = "Outputs/03_plots/france.jpg", device = "jpg", width = 2.5, height = 2.315)
# 
# library(magick)
# 
# inser <- cowplot::ggdraw() +
#   cowplot::draw_image("Outputs/03_plots/france.jpg")+
#   theme(plot.margin = unit(c(0,0,0,0), 'cm'))
# 
# edna_map +
#   annotation_custom(ggplotGrob(inser),
#                     xmin = 8,
#                     xmax = 10,
#                     ymin = 41,
#                     ymax = 44)
# 
# ggsave(inseted, file = "Outputs/03_plots/inset_map_lolo.jpg", device = "jpg", width = 6, height = 3.5)
# 
# gg_inset_map1 = ggdraw() +
#   draw_plot(edna_map) +
#   draw_plot(france, x = 0.7, y = 0.7, width = 0.2, height = 0.2)
