# -------------------------------------------------------------------------------------
# Script for Plotting Observed Diversity, Dark Diversity, and Completeness Index Maps
# -------------------------------------------------------------------------------------
# This script generates spatial visualizations of Observed Diversity, Dark Diversity, 
# and the Completeness Index. These maps provide insights into biodiversity patterns
# across different taxonomic and functional levels (species, families, and functional entities).


#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: loads raster data for observed diversity, dark diversity, 
#              and completeness index for species, families, and functional entities. These raster 
#              layers represent diversity metrics across spatial cells.
#
#      3. (R)  Custom Plotting Functions: Three main functions (`plot_obs_div`, `plot_dark_div`, 
#              and `plot_completeness`) are defined to create visualizations for each diversity 
#              measure. Each function generates a map using `ggplot2`, with a gradient color scheme 
#              ranging from low to high values.
#
#      4. (R)  Species-Level Visualizations: Creates and saves maps for observed 
#              species diversity, dark species diversity, and the completeness index. Additionally, 
#              a summary plot combining all three metrics is generated.
#
#      5. (R)  Family-Level Visualizations: Similarly, maps for family-level observed diversity, 
#              dark diversity, and completeness index are created and saved. A summary plot for 
#              families is also generated.
#
#      6. (R)  Functional Entities Visualizations: The same process is repeated for functional entities (FE), 
#              generating visualizations for the three metrics and combining them into a summary plot.
#
#      7. (R)  Combined Visualization: In the final step, a large composite plot is generated, 
#              combining the diversity and completeness maps for species, families, and functional 
#              entities in one visual. This provides a comprehensive view of biodiversity patterns 
#              across different biological levels.
#
#      8. (R)  Saving Outputs: All maps and summary plots are saved in TIFF format, ensuring high-quality 
#              visualizations for reporting and analysis purposes.



#      1. (R) Libraries ----  

library(ggplot2)
library(ggpubr)
library(sf)
library(rnaturalearth)
library(rnaturalearthdata)
library(rnaturalearthhires)
library(tidyterra)
library(terra)
library(patchwork)

#      2. (R)  Load data ----

load(here::here("Outputs", "02_analysis", "04_darkdiv_completeness.Rdata"))
r <- terra::rast("Outputs/r.tif")
r_DD_sp <- terra::rast("Outputs/02_analysis/r_DD_sp.tif")
r_DD_fam <- terra::rast("Outputs/02_analysis/r_DD_fam.tif")
r_DD_func <- terra::rast("Outputs/02_analysis/r_DD_func.tif")

#      3. (R)  Custom Plotting Functions ----

## Observed Diversity ----

plot_obs_div <- function(r_DD, level){
  
  mid <- median(values(r_DD$obs_div)[!(is.na(values(r_DD$obs_div)))])
  
  world <- ne_countries(scale = "large", returnclass = "sf") %>% 
    st_transform(4326)
  
  obs_div <- ggplot(world)+
    geom_spatraster(data = r_DD$obs_div)+
    scale_fill_gradient2(midpoint = mid, low = "darkred", mid = "lightgreen",
                         high = "darkgreen", space = "Lab", na.value = "white")+
    geom_sf(color = "white", fill = "grey", alpha = 0.5) +
    coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
    #geom_sf(data = med, color = "black", fill = "grey")+
    labs(y= "", x = ""
         #, title = paste("Observed", level, "diversity")
         )+
    ggspatial::annotation_scale(
      location = "tr",
      bar_cols = c("grey60", "white"),
      text_family = "ArcherPro Book"
    ) +
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      pad_x = unit(0.4, "in"), pad_y = unit(0.4, "in"),
      style = ggspatial::north_arrow_nautical(
        fill = c("grey40", "white"),
        line_col = "grey20",
        text_family = "ArcherPro Book"
      )
    )+
    theme_minimal()+
    theme(#title = element_text(size = 12),
          legend.position = "inside",
          legend.position.inside = c(0.4, 0.2), 
          legend.direction = "horizontal",
          legend.key.size = unit(1, 'cm'),
          legend.title = element_text(size=20, vjust = 0.5),
          legend.text = element_text(size=15),
          axis.line = element_blank(),
          axis.text = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA),
          panel.background = element_blank())
  return(obs_div)
}


## Dark Diversity ----

plot_dark_div <- function(r_DD, level) {
  mid <- median(values(r_DD$dark_div)[!(is.na(values(r_DD$dark_div)))])
  dark_div <- ggplot2::ggplot(world)+
    geom_spatraster(data = r_DD$dark_div)+
    scale_fill_gradient2(midpoint = mid, low = "darkred", mid = "lightgreen",
                         high = "darkgreen", space = "Lab", na.value = "white")+
    geom_sf(color = "white", fill = "grey", alpha = 0.5) +
    coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
    #geom_sf(data = med, color = "black", fill = "grey")+
    labs(y= "", x = "" #, title = paste(level, "Dark diversity")
         )+
    ggspatial::annotation_scale(
      location = "tr",
      bar_cols = c("grey60", "white"),
      text_family = "ArcherPro Book"
    ) +
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      pad_x = unit(0.4, "in"), pad_y = unit(0.4, "in"),
      style = ggspatial::north_arrow_nautical(
        fill = c("grey40", "white"),
        line_col = "grey20",
        text_family = "ArcherPro Book"
      )
    )+
    theme_minimal()+
    theme(#title = element_text(size = 12),
          #panel.border = element_rect(colour = "black", fill=NA, size=1),
          legend.position = "inside",
          legend.position.inside = c(0.4, 0.2), 
          legend.direction = "horizontal",
          legend.key.size = unit(1, 'cm'),
          legend.title = element_text(size=20, vjust = 0.5),
          legend.text = element_text(size=15),
          axis.line = element_blank(),
          axis.text = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA),
          panel.background = element_blank())
  return(dark_div)
}

## Completeness Index ----

plot_completeness <- function(r_DD, level){
  mid <- median(values(r_DD$completeness)[!(is.na(values(r_DD$completeness)))])
  completeness <- ggplot2::ggplot(world)+
    geom_spatraster(data = r_DD$completeness)+
    scale_fill_gradient2(midpoint = mid, low = "darkred", mid = "lightgreen",
                         high = "darkgreen", space = "Lab", na.value = "white")+
    geom_sf(color = "white", fill = "grey", alpha = 0.5) +
    coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+  #geom_sf(data = med, color = "black", fill = "grey")+
    labs(y= "", x = ""#, title = paste(level, "Completeness Index")
         )+
    ggspatial::annotation_scale(
      location = "tr",
      bar_cols = c("grey60", "white"),
      text_family = "ArcherPro Book"
    ) +
    ggspatial::annotation_north_arrow(
      location = "tr", which_north = "true",
      pad_x = unit(0.4, "in"), pad_y = unit(0.4, "in"),
      style = ggspatial::north_arrow_nautical(
        fill = c("grey40", "white"),
        line_col = "grey20",
        text_family = "ArcherPro Book"
      )
    )+
    theme_minimal()+
    theme(#title = element_text(size = 16),
          #panel.border = element_rect(colour = "black", fill=NA, size=1),
          legend.position = "inside",
          legend.position.inside = c(0.4, 0.2), 
          legend.direction = "horizontal",
          legend.key.size = unit(1, 'cm'),
          legend.title = element_text(size=20, vjust = 0.5),
          legend.text = element_text(size=15),
          axis.line = element_blank(),
          axis.text = element_blank(),
          panel.grid.major = element_blank(),
          panel.grid.minor = element_blank(),
          panel.border = element_rect(fill = NA),
          panel.background = element_blank())
  return(completeness)
}


#      4. (R)  Species-Level Visualizations ----

sp_obs_map <- plot_obs_div(r_DD_sp, "Species") %>% annotate_figure(top = text_grob("Observed diversity", size = 20, hjust = 0.5))
sp_DD_map <- plot_dark_div(r_DD_sp, "Species") %>% annotate_figure(top = text_grob("Dark diversity", size = 20, hjust = 0.5)) 
sp_completeness <- plot_completeness(r_DD_sp, "Species") %>% annotate_figure(top = text_grob("Completeness Index", size = 20, hjust = 0.5))

sp_summary_plot <- ggarrange(sp_obs_map + theme(axis.text.x = element_blank()), 
                             sp_DD_map + theme(axis.text.x = element_blank()) , 
                             sp_completeness,
                             ncol = 1, nrow = 3, align = "hv")

sp_summary_plot <- annotate_figure(sp_summary_plot, fig.lab = "(a) Species", fig.lab.pos = "top.left",
                                   fig.lab.size = 20, fig.lab.face = "bold")



#      5. (R)  Family-Level Visualizations ----

fam_obs_map <- plot_obs_div(r_DD_fam, "Family") %>% annotate_figure(top = text_grob("Observed diversity", size = 20, hjust = 0.5))
fam_DD_map <- plot_dark_div(r_DD_fam, "Family")  %>% annotate_figure(top = text_grob("Dark diversity", size = 20, hjust = 0.5))
fam_completeness <- plot_completeness(r_DD_fam, "Family")  %>% annotate_figure(top = text_grob("Completeness Index", size = 20, hjust = 0.5))

fam_summary_plot <- ggarrange(fam_obs_map + theme(axis.text = element_blank()),
                              fam_DD_map + theme(axis.text = element_blank()),
                              fam_completeness + theme(axis.text.y = element_blank()),
                              nrow = 3, ncol = 1, align = "hv")
                                                                     
fam_summary_plot <- annotate_figure(fam_summary_plot, fig.lab = "(b) Families", fig.lab.pos = "top.left",
                                    fig.lab.size = 20, fig.lab.face = "bold")


#      6. (R)  Functional Entities Visualizations ----

func_obs_map <- plot_obs_div(r_DD_func, "Functional")%>% annotate_figure(top = text_grob("Observed diversity", size = 20, hjust = 0.5))
func_DD_map <- plot_dark_div(r_DD_func, "Functional")%>% annotate_figure(top = text_grob("Dark diversity", size = 20, hjust = 0.5))
func_completeness_map <- plot_completeness(r_DD_func, "Functional")%>% annotate_figure(top = text_grob("Completeness Index", size = 20, hjust = 0.5))


func_summary_plot <- ggarrange(func_obs_map + theme(axis.text = element_blank()), 
                               func_DD_map + theme(axis.text = element_blank()),
                               func_completeness_map + theme(axis.text.y = element_blank()),
                               ncol = 1, nrow = 3, align = "hv")

func_summary_plot <- annotate_figure(func_summary_plot,  fig.lab = "(c) Functional entities", fig.lab.pos = "top.left",
                                     fig.lab.size = 20, fig.lab.face = "bold")


#      7. (R)  Combined Visualization ----

row1 <- ggplot() + annotate(geom = 'text', x=1, y=1, label="Observed diversity", angle = 90, size = 8) + theme_void() 

row2 <- ggplot() + annotate(geom = 'text', x=1, y=1, label="Dark diversity",angle = 90, size = 8) + theme_void() 

row3 <- ggplot() + annotate(geom = 'text', x=1, y=1, label="Completeness Index",angle = 90, size = 8) + theme_void() 

col1 <- ggplot() + annotate(geom = 'text', x=1, y=1, label="Species", size = 8) + theme_void() 

col2 <- ggplot() + annotate(geom = 'text', x=1, y=1, label="Families", size = 8) + theme_void() 

col3 <- ggplot() + annotate(geom = 'text', x=1, y=1, label="Functions", size = 8) + theme_void() 

plotlist <- list(a = row1, b = row2, c = row3, d = col1, e= col2, f=col3,
                 g=sp_obs_map + theme(axis.text.x = element_blank()),
                 h=fam_obs_map + theme(axis.text = element_blank()),
                 i = func_obs_map + theme(axis.text = element_blank()),
                 j = sp_DD_map + theme(axis.text.x = element_blank()),
                 k = fam_DD_map + theme(axis.text = element_blank()),
                 l = func_DD_map + theme(axis.text = element_blank()),
                 m = sp_completeness , 
                 n= fam_completeness + theme(axis.text.y = element_blank()),
                 o = func_completeness_map + theme(axis.text.y = element_blank()))

layoutplot <- "
#dddeeefff
aggghhhiii
aggghhhiii
bjjjkkklll
bjjjkkklll
cmmmnnnooo
cmmmnnnooo
"

main_summary_plot <- wrap_plots(plotlist, design = layoutplot)
main_summary_plot

#      8. (R)  Saving Outputs ----

ggsave("Outputs/03_plots/sp_obs_map.tiff", sp_obs_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/sp_DD_map.tiff", sp_DD_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/sp_completeness_map.tiff", sp_completeness, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/sp_summary_plot.tiff", sp_summary_plot, device = "tiff", width = 10, height = 10)

ggsave("Outputs/03_plots/fam_obs_map.tiff", fam_obs_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/fam_DD_map.tiff", fam_DD_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/fam_completeness_map.tiff", fam_completeness, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/fam_summary_plot.tiff", fam_summary_plot, device = "tiff", width = 10, height = 10)

ggsave("Outputs/03_plots/func_obs_map.tiff", func_obs_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/func_DD_map.tiff", func_DD_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/func_completeness_map.tiff", func_completeness_map, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/func_summary_plot.tiff",func_summary_plot, device = "tiff", width = 12, height = 10)

ggsave(main_summary_plot, filename = "Plots/main_summary_plot.tiff", device = "tiff", width = 45, height = 29, units = "cm", dpi = "retina")
