# -------------------------------------------------------------------------
# Script for Plotting Species-Level Dark Diversity Affinity (DDA) Posterior Distributions
# -------------------------------------------------------------------------
# This script generates visualizations of the posterior distributions of species-level
# Dark Diversity Affinity (DDA-sp) based on Bayesian model outputs.
#
# 
#-------------- INDEX

#      1. (R)  Libraries
#
#      2. (R)  Data Loading: The script loads the DDA model's posterior samples and any
#              necessary species metadata (e.g., IUCN categories). 
#
#      3. (R)  Data Preparation: Posterior samples for species-level DDA are filtered, processed, 
#              and converted into appropriate data structures (e.g., mcmc, data frame) for visualization. 
#              The mean, lower, and upper credible intervals are computed for each species.
#
#      4. (R)  Plot & save factorplot for dda-sp of all species: A factor plot is generated to show species-level DDA scores along with their
#              credible intervals. This plot highlights the IUCN conservation status of species.
#
#      5. (R)  Plot & save factorplot for high dda-sp: A separate plot is created to highlight species with high DDA-sp scores.
#
#      6. (R)  Plot & save factorplot for low dda-sp: A separate plot is created to highlight species with low DDA-sp scores.


#      1. (R) Libraries ---- 

library(lattice)
library(ggplot2)
library(stats)
library(worrms)
library(readr)
library(mcmcr)

#      2. (R)  Data Loading ----

load("Outputs/02_analysis/06_dda_model.Rdata")


#      3. (R)  Data Preparation ----

fa.fit <- rbind(posterior.samples[[1]],posterior.samples[[2]],posterior.samples[[3]])
fa.fit <- fa.fit[,grepl("^dda_sp", colnames(fa.fit))] # keep only dda species variables
colnames(fa.fit) <- unique(species_name) 

fa.mcmc <- as.mcmc(fa.fit) # convert to mcmc object
fa.mat <- as.matrix(fa.mcmc) # convert to matrix
fa.dat <- as.data.frame(fa.mat) # convert to dataframe

#fa.dat <- fa.dat[, -1]

## name your predicted factor latent.mean, and the CI between latent.lower and latent.upper ----
latent.mean <- apply(fa.dat, 2, mean)
latent.lower <- apply(fa.dat, 2, function(x) quantile(x, probs = c(0.025)))
latent.upper <- apply(fa.dat, 2, function(x) quantile(x, probs = c(0.975)))
subject <- colnames(fa.dat)

plot.dat <- data.frame(latent.mean, latent.lower, latent.upper, subject)


## retrieve iucn status ----

for (i in 1:nrow(plot.dat)){
  plot.dat$class[i] <- as.data.frame(wm_records_names(rownames(plot.dat)[i]))$class
}
iucn <- read_delim("iucn.csv", delim = ";", 
                   escape_double = FALSE, trim_ws = TRUE)
iucn <- iucn %>% select(species,iucn_all)
colnames(iucn) <- c("subject","category")  
plot.dat <- left_join(plot.dat,iucn, by = "subject")
plot.dat$subject <- gsub("_", " ",plot.dat$subject)


## order the data by the factor scores, for better visualization ----

plot.dat <- plot.dat[order(plot.dat$latent.mean), ]


## order the observation IDs as well (seems redundant, but is necessary) ----

plot.dat$subject2 <- reorder(plot.dat$subject, plot.dat$latent.mean)


## define range of the scores, for the axis limits in the plot ----

rg <- diff(range(c(plot.dat$latent.upper, plot.dat$latent.lower)))


## define IUCN palette ----

cols <- c("CR" = iucn_palette("CR"), "EN" = iucn_palette("EN"), "VU" = iucn_palette("VU"),
          "NT" = iucn_palette("NT"), "LC" = iucn_palette("LC"), "DD"= iucn_palette("DD"))

#      4. (R)  Plot & save factorplot for dda-sp of all species ----

factorplot <- ggplot(plot.dat, aes(x = latent.mean, y = subject2)) + 
  geom_point(aes(color = category)) +
  scale_color_manual(values = cols)+
  geom_segment(aes(x = latent.lower, xend = latent.upper, y = subject2, yend = subject2,color = category))+ 
  scale_color_manual(values = cols)+
  xlab("Species dark diversity affinitiny") + ylab("") + theme_bw() +
  theme(axis.ticks = element_blank(), 
                                 axis.text.y = element_text(size = 4, face = "italic"),
                                 panel.grid = element_blank()) +
  geom_rect(aes(xmin = 0.5, xmax = 1.1, ymin = 188-33, ymax = 188),
            alpha = 1/5,
            colour = "red", fill = NA, linewidth = 1)+
  geom_rect(aes(xmin = 0, xmax = 0.5, ymin = 0, ymax = 27),
            alpha = 1/5,
            colour = "green", fill = NA, linewidth = 1)
factorplot

## save plot ----
ggsave(factorplot, file = "Outputs/03_plots/dotplot_dda_sp.tiff", device = "tiff", height = 25, width = 10, units = "cm")


#      5. (R)  Plot & save factorplot for high dda-sp ----

sp_high_dda <- plot.dat %>% filter(latent.lower >= 0.5)
factorplot_high <- ggplot(sp_high_dda, aes(x = latent.mean, y = subject2)) + 
  geom_point(aes(color = category)) +
  scale_color_manual(values = cols)+
  geom_segment(aes(x = latent.lower, xend = latent.upper, y = subject2, yend = subject2,color = category))+ 
  scale_color_manual(values = cols)+
  xlab("Species dark diversity affinitiny") +
  ylab("") + theme_bw()+
  theme(axis.ticks = element_blank(), 
                                 axis.text.y = element_text(size = 7, face = "italic"),
        panel.grid = element_blank())
factorplot_high

## save plot ----
ggsave(factorplot_high, file = "Outputs/03_plots/dotplot_dda_sp_high.tiff", device = "tiff", height = 10, width = 10, units = "cm")


#      6. (R)  Plot & save factorplot for low dda-sp ----

sp_low_dda <- plot.dat %>% filter(latent.upper <= 0.5)
factorplot_low <- ggplot(sp_low_dda, aes(x = latent.mean, y = subject2)) + 
  geom_point(aes(color = category)) +
  scale_color_manual(values = cols)+
  geom_segment(aes(x = latent.lower, xend = latent.upper, y = subject2, yend = subject2,color = category))+ 
  scale_color_manual(values = cols)+
  xlab("Species dark diversity affinitiny") +
  ylab("") + theme_bw()+
  theme(axis.ticks = element_blank(), 
        axis.text.y = element_text(size = 7, face = "italic"),
        panel.grid = element_blank())
factorplot_low

## save plot ----
ggsave(factorplot_low, file = "Outputs/03_plots/dotplot_dda_sp_low.tiff", device = "tiff", height = 10, width = 10, units = "cm")

