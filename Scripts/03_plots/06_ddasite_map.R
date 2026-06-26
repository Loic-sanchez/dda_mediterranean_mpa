# -------------------------------------------------------------------------
# Script for Visualizing Dark Diversity Affinity across Sites (DDA - site)
# -------------------------------------------------------------------------

#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data loading: The JAGS model and species-site occurrence matrix are
#      loaded, along with a spatial raster used as a geographic template 
#      for the maps.
#
#      3. (R)  Data preparation: Posterior samples from the model are merged and 
#      filtered to retain only the DDA-site variables. The data is then 
#      converted into appropriate R objects (mcmc, data.frame) for plotting. 
#      Basic statistics (mean, credible intervals) are calculated for each site.
#
#      4. (R)  Plot factorplot for dda-site: A factor plot is generated to visualize the DDA scores for each site,
#      with credible intervals shown as horizontal lines.
#
#      5. (R)  Plot dda_site map: Geographic maps are produced to show the spatial distribution of sites 
#      based on their DDA scores, highlighting sites with significantly high 
#      or low scores.
#
#      6. (R)  Saving plots: The generated plots are saved in TIFF format for use in 
#      reports or presentations.


#      1. (R) Libraries ---- 

library(ggplot2)
library(stats)
library(rjags)
library(ggpubr)


#      2. (R)  Data loading ----

load("Outputs/02_analysis/06_dda_model_lolo.Rdata")
load("Outputs/02_analysis/01_prab_matrix.Rdata")

r <- terra::rast("Outputs/r.tif") # load empty raster with: resolution(0.05 x 0.05), extent (2, 10, 41, 44), coordinates reference (EPSG:4326)

#      3. (R)  Data preparation ----

fa.fit <- rbind(posterior.samples[[1]],posterior.samples[[2]],posterior.samples[[3]]) # merge 3 sampling chains together
fa.fit<- fa.fit[,grepl("^dda_site", colnames(fa.fit))] # keep dda_site variables only
fa.fit<- fa.fit[,grepl("site", colnames(fa.fit))] # keep dda_site variables only

colnames(fa.fit) <- rownames(m_prab_sp) 

fa.mcmc <- as.mcmc(fa.fit) # convert to mcmc object
fa.mat <- as.matrix(fa.mcmc) # convert to matrix
fa.dat <- as.data.frame(fa.mat) # convert to data.frame

## name your predicted factor latent.mean, and the CI between latent.lower and latent.upper ----

latent.mean <- apply(fa.dat, 2, mean)
latent.lower <- apply(fa.dat, 2, function(x) quantile(x, probs = c(0.025)))
latent.upper <- apply(fa.dat, 2, function(x) quantile(x, probs = c(0.975)))
subject <- colnames(fa.dat)

dat <- data.frame(latent.mean, latent.lower, latent.upper, subject)
dat$cell <- as.double(rownames(m_prab_sp))

plot.dat<- dat

## order the data by the factor scores, for better visualization ----

plot.dat <- plot.dat[order(plot.dat$latent.mean), ]

## order the observation IDs as well (seems redundant, but is necessary) ----

plot.dat$subject2 <- reorder(plot.dat$subject, plot.dat$latent.mean)

## define range of the scores, for the axis limits in the plot ----

rg <- diff(range(c(plot.dat$latent.upper, plot.dat$latent.lower)))

#      4. (R)  Plot factorplot for dda-site ----

factorplot_dda_site <- ggplot(plot.dat, aes(x = latent.mean, y = subject2)) + 
  geom_point() + 
  geom_segment(aes(x = latent.lower, xend = latent.upper, y = subject2, yend = subject2))
factorplot_dda_site <- factorplot_dda_site + xlab("Site dark diversity affinitiny") + ylab("") + theme_bw()
factorplot_dda_site <- factorplot_dda_site + theme(axis.ticks = element_blank(), 
                                 axis.text.y = element_text(gsub("_"," ",rownames(plot.dat)), size = 4))
factorplot_dda_site
ggplotly()


#      5. (R)  Plot dda_site map ----

## retrieve cell coordinates ----
xy_cells <- df_prab_sp |> select(cell, x, y)

dat <- left_join(xy_cells,
                 dat, 
                 by = "cell")

r_dat <- rast(dat %>% select(x,y,latent.mean),crs = "EPSG:4326", type = "xyz")

world <- ne_countries(scale = "large", returnclass = "sf") %>% 
  st_transform(4326)

mid <- median(values(r_dat$latent.mean)[!(is.na(values(r_dat$latent.mean)))])


## map for all sites ----

dda_site_plot <- ggplot(world)+
  geom_spatraster(data = r_dat$latent.mean)+
  scale_fill_gradient2(midpoint = mid, low = "darkgreen",mid = 'lightgreen',
                       high = "darkred", space = "Lab", na.value = "white")+
  geom_sf(color = "white", fill = "grey", alpha = 0.5) +
  coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
  #geom_sf(data = med, color = "black", fill = "grey")+
  labs(y= "", x = "", fill = "dda-site" 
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
    panel.border = element_rect(fil = NA),
    panel.background = element_blank())

dda_site_plot


## map for sites with significant dda_site ----

site_high_dda <- plot.dat %>% filter(latent.lower >= 0.5)
site_low_dda <- plot.dat %>% filter(latent.upper <= 0.5)

dat_sign <- dat %>% filter(latent.lower >= 0.5 | latent.upper <= 0.5)
r_dat_sign <- rast(dat_sign %>% select(x,y,latent.mean),crs = "EPSG:4326", type = "xyz")
dda_site_plot_sign <- ggplot(world)+
  geom_spatraster(data = r_dat_sign$latent.mean)+
  scale_fill_gradient2(midpoint = mid, low = "darkgreen",mid = 'lightgreen',
                       high = "darkred", space = "Lab", na.value = "white")+
  geom_sf(color = "white", fill = "grey", alpha = 0.5) +
  coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
  #geom_sf(data = med, color = "black", fill = "grey")+
  labs(y= "", x = "", fill = "dda-site" 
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
    panel.border = element_rect(fil = NA),
    panel.background = element_blank())

dda_site_plot_sign

## make one big plot for all dda_site & significant dda_site ----

figure_6_main <- ggarrange(dda_site_plot, dda_site_plot_sign, nrow = 2, labels = c("(a)","(b)"), font.label = list(size = 30, face = "bold"))


#      6. (R)  Saving plots ----

ggsave(factorplot_dda_site, file = "dotplot_dda_site.tiff", device = "tiff", height = 25, width = 10, units = "cm")
ggsave("Outputs/03_plots/dda_site_plot.tiff", dda_site_plot, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/dda_site_plot_sign.tiff", dda_site_plot_sign, device = "tiff", width = 12, height = 7)
ggsave("Outputs/03_plots/figure_6_main.tiff", figure_6_main, device = "tiff", width = 12, height = 15)
