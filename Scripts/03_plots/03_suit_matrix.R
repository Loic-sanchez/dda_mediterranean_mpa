# -------------------------------------------------------------------------------------
# Script for Plotting Suitability Matrices for Species, Family, and Functional Entities
# -------------------------------------------------------------------------------------
# This script visualizes site-specific suitability matrices. It generates heatmaps 
# that represent the suitability of different species, families, and functional
# entities across cells (=sites).


#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: The script starts by loading the suitability matrix data. These 
#              matrices contain suitability values for different biological levels (species, family, 
#              and functional entities) across sites.
#
#      3. (R)  Plotting Function: A function (`heatmap_suit`) is defined to create heatmaps. This 
#              function reshapes the suitability matrix and plots the values using a color gradient 
#              (from light blue to red), where red indicates higher suitability.
#
#      4. (R)  Plot SPECIES, FAMILY & FUNCTION Suitability Matrices: Visualizes the suitability matrix 
#              for species, families & functional entities
#
#      5. (R)  Saving Outputs: All heatmaps are saved in TIFF format, with each one tailored for 
#              species, family, and functional entities, making them easy to interpret and use for 
#              further analysis.


#      1. (R) Libraries ----               

library(dplyr)
library(ggplot2)


#      2. (R) Data Loading ---- 

load("Outputs/02_analysis/03_suit_matrix.Rdata")


#      3. (R) Plotting Function ---- 

heatmap_suit <- function(df_suit,xlabel){
  df_suit_2 <- reshape2::melt(df_suit, id = c("cell")) %>% arrange(value)
  df_suit_2 <- df_suit_2 %>% 
    mutate(variable=factor(variable, 
                           levels=unique(df_suit_2$variable[order(df_suit_2$value, df_suit_2$cell)])))
  df_suit_2 <- df_suit_2 %>% mutate(variable = factor(variable, levels = colnames(df_suit)[-1]))
  ggplot(df_suit_2, aes(x = variable, y = as.character(cell))) + 
    geom_raster(aes(fill=value)) + 
    scale_fill_gradient(low="lightblue", high="red") +
    labs(x= xlabel, y="Cells", title="Suitability matrix") +
    theme_bw() + theme(axis.text.x=element_text(size=10, angle=45,hjust = 1),
                       axis.text.y=element_text(size=10),
                       axis.title.x = element_text(size=14, face = "bold"),
                       axis.title.y = element_text(size=14, face = "bold"),
                       plot.title=element_text(size=16, face = "bold"),
                       legend.text = element_text(size=13),
                       legend.title = element_text(size=13, face = "bold"))
}
                         

#      4. (R)  Plot SPECIES, FAMILY & FUNCTION Suitability Matrices ----

heatmap_suit_sp <- heatmap_suit(df_suit_sp, "Species")  
heatmap_suit_fam <- heatmap_suit(df_suit_fam, "Family")
heatmap_suit_func <- heatmap_suit(df_suit_func, "Functional entities") 


#      5. (R) Saving Outputs ---- 

ggsave(filename = "Plots/heatmap_suit_sp.tiff", heatmap_suit_sp, device = "tiff", height = 30, width = 30)
ggsave(filename = "Plots/heatmap_suit_fam.tiff", heatmap_suit_fam, device = "tiff", height = 30, width = 30)
ggsave(filename = "Plots/heatmap_suit_func.tiff", heatmap_suit_func, device = "tiff", height = 30, width = 30)
