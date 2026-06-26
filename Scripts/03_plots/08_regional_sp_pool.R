~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~
# Plot family proportion         #
~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~~

#-------------- INDEX

#      1. (R)  Libraries
#      2. (R)  Load data 
#      3. (R)  Plot family proportion
#      4. (R)  Save plot

#      1. (R)  Libraries ----
  
library(ggplot2)
library(plotly)

#      2. (R)  Load data ---- 
  
load("Outputs/02_analysis/08_regional_sp_pool.Rdata")

#      4. (R)  Plot family proportion ----

plot_count_fam <- ggplot(count_fam, aes(x=reorder(family, prop), y = prop)) + 
  geom_bar(stat="identity", position =  position_dodge2(width = 0.5, preserve = "single")) +
  theme_bw() +
  labs(x="Family", y="Proportion")+
  theme(axis.text.x=element_text(angle = 0, hjust = 0),
        axis.text = element_text(size = 20),
        axis.title = element_text(size = 20),
        legend.position = "none", 
        legend.text = element_text(size = 20),
        legend.title = element_text(size = 20))+
  coord_flip()

plot_count_fam
ggplotly()

#      5. (R)  Save plot ----

ggsave(plot_count_fam, device = "tiff", file = "Outputs/03_plots/plot_count_fam.tiff", height = 18, width = 10)
