### map for BN----

dda_site_plot_bn <- ggplot(world)+
  geom_spatraster(data = r_dat$latent.mean)+
  scale_fill_gradient2(midpoint = mid, low = "white",
                       high = "red", space = "Lab", na.value = "lightblue")+
  geom_sf(color = "black", fill = "white", alpha = 0.7) +
  coord_sf(xlim = ext(r)[1:2], ylim = ext(r)[3:4], expand = FALSE)+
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
  theme(
    legend.position = "inside",
    legend.position.inside = c(0.4, 0.2), 
    legend.direction = "horizontal",
    legend.key.size = unit(1, 'cm'),
    legend.title = element_blank(),
    legend.text = element_blank(),
    axis.line = element_blank(),
    axis.text = element_blank(),
    panel.border = element_rect(color = "black", fill = NA)
  )
dda_site_plot_bn

ggsave("Plots/dda_site_plot_bn.tiff", dda_site_plot_bn, device = "tiff", width = 10, height = 5)

