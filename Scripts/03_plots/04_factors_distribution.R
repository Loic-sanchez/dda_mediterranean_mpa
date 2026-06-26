# -------------------------------------------------------------------------------------
# Script for Plotting Posterior Distributions of Site Characteristics and Species Traits
# -------------------------------------------------------------------------------------
#  

#-------------- INDEX

#      1. (R)  Libraries
#      2. (R)  Data Loading: The script loads the posterior samples from the site-species unified DDA model results. 
#
#      3. (R)  Chain merging: It combines three separate sampling chains into a single dataset for 
#              posterior analysis.
#
#      4. (R)  Posterior Distribution Calculation: Posterior distributions are calculated for both 
#              site-specific characteristics (e.g., bathymetry, fishing impact) and species traits 
#              (e.g., body size, behavior). Confidence intervals (90%) are computed for each factor.
#
#      5. (R)  Plotting Distribution: The posterior distributions are visualized using density plots for both 
#              site characteristics and species traits. Factors that differ significantly from zero 
#              are highlighted in the plots, allowing for a clear interpretation of model results.
#
#      6. (R)  Composite Plot: A combined plot is created that displays both species traits and site 
#              characteristics together for comparative analysis.
#
#      7. (R)  Saving Outputs: All individual and combined plots are saved in TIFF format for future use.


#      1. (R) Libraries ----  

library(dplyr)
library(ggplot2)

#      2. (R)  Data Loading ----

load("Outputs/02_analysis/06_dda_dna_all_sp_nothresh_norarity.Rdata") # model results

#      3. (R)  Chain merging ----

chain_1 <- as.data.frame(unclass(posterior.samples[[1]]))
chain_2 <- as.data.frame(unclass(posterior.samples[[2]]))
chain_3 <- as.data.frame(unclass(posterior.samples[[3]]))

samples <- rbind(chain_1, chain_2, chain_3)

#      4. (R)  Posterior Distribution Calculation ----

## site characteristics ----

a_site <- data.frame(value = as.numeric(samples$a_site), param = 'Intercept', category = 'Intercept',
                          ci_90_low = quantile(samples$a_site, probs = c(0.025)),
                          ci_90_high = (quantile(samples$a_site, probs = c(.975))))

b1_site <- data.frame(value = as.numeric(samples$b1_site), param = 'Bathymetry', category = 'Bathymetry',
                           ci_90_low = quantile(samples$b1_site, probs = c(0.025)),
                           ci_90_high = (quantile(samples$b1_site, probs = c(.975))))

b2_site <- data.frame(value = as.numeric(samples$b2_site), param = 'Rock', category = 'Rock',
                      ci_90_low = quantile(samples$b2_site, probs = c(0.025)),
                      ci_90_high = (quantile(samples$b2_site, probs = c(.975))))

b3_site <- data.frame(value = as.numeric(samples$b3_site), param = 'Dead mattes', category = 'dead_mattes',
                           ci_90_low = quantile(samples$b3_site, probs = c(0.025)),
                           ci_90_high = (quantile(samples$b3_site, probs = c(.975))))

b4_site <- data.frame(value = as.numeric(samples$b4_site), param = 'Posidonia meadows', category = 'meadow_pg',
                             ci_90_low = quantile(samples$b4_site, probs = c(0.025)),
                             ci_90_high = (quantile(samples$b4_site, probs = c(.975))))

b5_site <- data.frame(value = as.numeric(samples$b5_site), param = 'Coralligenous', category ='coralligenous',
                             ci_90_low = quantile(samples$b5_site, probs = c(0.025)),
                             ci_90_high = (quantile(samples$b5_site, probs = c(.975))))

b6_site <- data.frame(value = as.numeric(samples$b6_site), param = 'Professional fishing',category ='Professional fishing', 
                             ci_90_low = quantile(samples$b6_site, probs = c(0.025)),
                             ci_90_high = (quantile(samples$b6_site, probs = c(.975))))

b7_site <- data.frame(value = as.numeric(samples$b7_site), param = 'Urbanization',category ='Urbanization', 
                           ci_90_low = quantile(samples$b7_site, probs = c(0.025)),
                           ci_90_high = (quantile(samples$b7_site, probs = c(.975))))

b8_site <- data.frame(value = as.numeric(samples$b8_site), param = 'Marine traffic', category ='Marine Traffic',
                           ci_90_low = quantile(samples$b8_site, probs = c(0.025)),
                           ci_90_high = (quantile(samples$b8_site, probs = c(.975))))

b9_site <- data.frame(value = as.numeric(samples$b9_site), param = 'MPA Index', category ='MPA Index',
                           ci_90_low = quantile(samples$b9_site, probs = c(0.025)),
                           ci_90_high = (quantile(samples$b9_site, probs = c(.975))))

b10_site <- data.frame(value = as.numeric(samples$b10_site), param = 'Number of habitats', category ='Number of habitats',
                       ci_90_low = quantile(samples$b10_site, probs = c(0.025)),
                       ci_90_high = (quantile(samples$b10_site, probs = c(.975))))

b11_site <- data.frame(value = as.numeric(samples$b11_site), param = 'Artificial habitats', category ='Artificial habitats',
                       ci_90_low = quantile(samples$b11_site, probs = c(0.025)),
                       ci_90_high = (quantile(samples$b11_site, probs = c(.975))))

b12_site <- data.frame(value = as.numeric(samples$b12_site), param = 'Cymodocea meadows', category ='meadow_c',
                       ci_90_low = quantile(samples$b12_site, probs = c(0.025)),
                       ci_90_high = (quantile(samples$b12_site, probs = c(.975))))

b13_site <- data.frame(value = as.numeric(samples$b13_site), param = 'Temperature', category ='Temperature',
                       ci_90_low = quantile(samples$b13_site, probs = c(0.025)),
                       ci_90_high = (quantile(samples$b13_site, probs = c(.975))))

b14_site <- data.frame(value = as.numeric(samples$b14_site), param = 'Sampling effort', category = 'Sampling effort',
                       ci_90_low = quantile(samples$b14_site, probs = c(0.025)),
                       ci_90_high = (quantile(samples$b14_site, probs = c(.975))))

# site_res <- rbind(a_site_M1_9, b1_site_M1_9, b2_site_M1_9,
#                        b3_site_M1_9_1, b3_site_M1_9_2, b3_site_M1_9_3, b3_site_M1_9_4,b3_site_M1_9_5,
#                        b4_site_M1_9, b5_site_M1_9, b6_site_M1_9, b7_site_M1_9)

site_res <- rbind(a_site, 
                  b1_site, 
                  b2_site,
                  b3_site, 
                  b4_site, 
                  b5_site, 
                  b6_site,
                  b7_site,
                  b8_site, 
                  b9_site, 
                  b10_site,
                  b11_site,
                  b12_site,
                  b13_site,
                  b14_site)

site_res$param_f = factor(site_res$param, levels=c('Intercept',
                                                   'Bathymetry',
                                                   'Rock', 
                                                   "Dead mattes",
                                                   "Posidonia meadows",
                                                   "Coralligenous",
                                                   'Professional fishing',
                                                   'Urbanization',
                                                   'Marine traffic',
                                                   'MPA Index',
                                                   'Number of habitats',
                                                   'Artificial habitats',
                                                   'Cymodocea meadows',
                                                   'Temperature', 
                                                   'Chlorophyll',
                                                   'Sampling effort'))


## species traits ----

a_sp <- data.frame(value = as.numeric(samples$a_sp), param = 'Intercept', category = 'Intercept',
                        ci_90_low = quantile(samples$a_sp, probs = c(0.025)),
                        ci_90_high = (quantile(samples$a_sp, probs = c(.975))))
b1_sp <- data.frame(value = as.numeric(samples$b1_sp), param = 'Body size', category = 'Body size',
                         ci_90_low = quantile(samples$b1_sp, probs = c(0.025)),
                         ci_90_high = (quantile(samples$b1_sp, probs = c(.975))))
b2_sp <- data.frame(value = as.numeric(samples$b2_sp), param = 'Trophic level',category = "Trophic level", 
                         ci_90_low = quantile(samples$b2_sp, probs = c(0.025)),
                         ci_90_high = (quantile(samples$b2_sp, probs = c(.975))))
b3_sp_1 <- data.frame(value = as.numeric(samples$"b3_sp[1]"), param = 'Behavior', category ='Both', 
                           ci_90_low = quantile(samples$"b3_sp[1]", probs = c(0.025)),
                           ci_90_high = (quantile(samples$"b3_sp[1]", probs = c(.975))))
b3_sp_2 <- data.frame(value = as.numeric(samples$"b3_sp[2]"), param = 'Behavior', category ='Gregarious', 
                           ci_90_low = quantile(samples$"b3_sp[2]", probs = c(0.025)),
                           ci_90_high = (quantile(samples$"b3_sp[2]", probs = c(.975))))
b3_sp_3 <- data.frame(value = as.numeric(samples$"b3_sp[3]"), param = 'Behavior', category = 'Solitary', 
                           ci_90_low = quantile(samples$"b3_sp[3]", probs = c(0.025)),
                           ci_90_high = (quantile(samples$"b3_sp[3]", probs = c(.975))))
b4_sp_1 <- data.frame(value = as.numeric(samples$"b4_sp[1]"), param = 'Vertical position', category = 'Pelagic', 
                           ci_90_low = quantile(samples$"b4_sp[1]", probs = c(0.025)),
                           ci_90_high = quantile(samples$"b4_sp[1]", probs = c(.975)))
b4_sp_2 <- data.frame(value = as.numeric(samples$"b4_sp[2]"), param = 'Vertical position', category = 'Benthic', 
                           ci_90_low = quantile(samples$"b4_sp[2]", probs = c(0.025)),
                           ci_90_high = quantile(samples$"b4_sp[2]", probs = c(.975)))
b4_sp_3 <- data.frame(value = as.numeric(samples$"b4_sp[3]"), param = 'Vertical position', category = 'Demersal', 
                           ci_90_low = quantile(samples$"b4_sp[3]", probs = c(0.025)),
                           ci_90_high = quantile(samples$"b4_sp[3]", probs = c(.975)))
b5_sp_1 <- data.frame(value = as.numeric(samples$"b5_sp[1]"), param = 'Eggs vertical position', category = 'Bearer', 
                           ci_90_low = quantile(samples$"b5_sp[1]", probs = c(0.025)),
                           ci_90_high = quantile(samples$"b5_sp[1]", probs = c(.975)))
b5_sp_2 <- data.frame(value = as.numeric(samples$"b5_sp[2]"), param = 'Eggs vertical position', category = 'Demersal Eggs', 
                           ci_90_low = quantile(samples$"b5_sp[2]", probs = c(0.025)),
                           ci_90_high = quantile(samples$"b5_sp[2]", probs = c(.975)))
b5_sp_3 <- data.frame(value = as.numeric(samples$"b5_sp[3]"), param = 'Eggs vertical position', category = 'Pelagic Eggs', 
                           ci_90_low = quantile(samples$"b5_sp[3]", probs = c(0.025)),
                           ci_90_high = quantile(samples$"b5_sp[3]", probs = c(.975)))
b6_sp <- data.frame(value = as.numeric(samples$b6_sp), param = 'Climate Vulnerability',category = "Climate Vulnerability", 
                    ci_90_low = quantile(samples$b6_sp, probs = c(0.025)),
                    ci_90_high = (quantile(samples$b6_sp, probs = c(.975))))
b7_sp <- data.frame(value = as.numeric(samples$b7_sp), param = 'Dispersal',category = "Dispersal", 
                    ci_90_low = quantile(samples$b7_sp, probs = c(0.025)),
                    ci_90_high = (quantile(samples$b7_sp, probs = c(.975))))
# b8_sp <- data.frame(value = as.numeric(samples$b8_sp), param = 'Commonness',category = "Commonness", 
#                     ci_90_low = quantile(samples$b8_sp, probs = c(0.025)),
#                     ci_90_high = (quantile(samples$b8_sp, probs = c(.975))))

sp_res <- rbind(a_sp,b1_sp,b2_sp,b3_sp_1,b3_sp_2,b3_sp_3, b4_sp_1,
                     b4_sp_2, b4_sp_3, b5_sp_1, b5_sp_2, b5_sp_3, b6_sp, b7_sp)

sp_res$param_f = factor(sp_res$param, 
                        levels=c('Intercept',
                                 'Body size',
                                 'Trophic level',
                                 'Behavior',
                                 'Vertical position',
                                 'Eggs vertical position', 
                                 "Climate Vulnerability", "Dispersal"))


#      5. (R)  Plotting Distribution ----

palette = c("#29bad6", "#f2efea", "#d62828")

## site characteristics ----
# 
# site_res <- rbind(a_site, 
#                   b1_site, 
#                   b2_site,
#                   b3_site, 
#                   b4_site, 
#                   b5_site, 
#                   b6_site,
#                   b7_site,
#                   b8_site, 
#                   b9_site, 
#                   b10_site)
# 
# site_res$param[site_res$param == "Number of habitats"] = "Habitat diversity"
# 
# site_res$param_f = factor(site_res$param, levels=c('Intercept',
#                                                    'Bathymetry',
#                                                    'Rock', 
#                                                    "Dead mattes",
#                                                    "Meadow", 
#                                                    "Coralligenous",
#                                                    "Soft bottom",
#                                                    'Professional fishing',
#                                                    'Urbanization',
#                                                    'Marine traffic',
#                                                    'MPA Index',
#                                                    'Habitat diversity'))


site_res = site_res |> 
  filter(param != "Intercept") |> 
  mutate(signif = ifelse(ci_90_low > 0, "Positive", 
                         ifelse(ci_90_high < 0, "Negative", "None"))) |> 
  rename(Coefficient = "value") |> 
  group_by(param) |> 
  mutate(median_abs = abs(median(Coefficient))) |> 
  mutate(median = (median(Coefficient))) |> 
  ungroup()

max_median = max(site_res$median_abs, na.rm = TRUE)

site_res <- site_res %>%
  mutate(alpha_value = scales::rescale(median_abs, to = c(0, 1))) # Adjust range as needed

# Pour site_res
site_res <- site_res %>%
  mutate(alpha_value = scales::rescale(median_abs, to = c(0.4, 1)))

# palette = c("#eac435", "#f2efea", "#048ba8")

site_res$param_f <- forcats::fct_reorder(site_res$param_f, site_res$Coefficient, .fun = median)
lim = range(site_res$median, na.rm = TRUE)

site_fact_plot = ggplot(site_res) +
  ggridges::geom_density_ridges(aes(x = Coefficient,
                                    y = param_f,
                                    fill = median,
                                    alpha = alpha_value),
                                # alpha = 0.8, 
                                scale = 2,
                                # bandwidth = 0.05,
                                show.legend = F
  ) +
  scale_y_discrete(limits = rev) + 
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
  geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
  # scale_fill_manual(values = palette) +
  scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024"),
                       values = scales::rescale(c(lim[1], -0.1, 0, 0.1, lim[2])),
                       oob = scales::squish) +
  scale_alpha_continuous(range = c(0, 1)) + # Ensure alpha is mapped correctly
  theme(axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        # panel.grid.major = element_line(color = "grey"),
        panel.background = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = 20),
        axis.title.x = element_text(size = 16, hjust = 0.45, vjust = -0.5)) +
  xlim(lim[1]*1.1, 0.8) +
  labs(x = "")

site_fact_plot_nosamp = ggplot(site_res %>% dplyr::filter(param != "Sampling effort")) +
  ggridges::geom_density_ridges(aes(x = Coefficient,
                                    y = param_f,
                                    fill = median,
                                    alpha = alpha_value),
                                # alpha = 0.8, 
                                scale = 2,
                                # bandwidth = 0.05,
                                show.legend = F
  ) +
  scale_y_discrete(limits = rev) + 
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
  geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
  # scale_fill_manual(values = palette) +
  scale_x_continuous(breaks = c(-1, 0, 1)) +
  scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024"),
                       values = scales::rescale(c(-1, -0.1, 0, 0.1, 0.7)),
                       oob = scales::squish) +
  scale_alpha_continuous(range = c(0, 1)) + # Ensure alpha is mapped correctly
  theme(axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        # panel.grid.major = element_line(color = "grey"),
        panel.background = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = 20),
        axis.title.x = element_text(size = 16, hjust = 0.45, vjust = -0.5)) +
  # xlim(-1, 1) +
  labs(x = "")

# ggsave(site_fact_plot,
#        filename = here::here("Outputs",
#                          "03_plots",
#                          "fig_s1.jpg"),
#                          height = 10,
#                          width = 10)

## species traits ----

sp_res <- rbind(a_sp,b1_sp,b2_sp,b3_sp_1,b3_sp_2,b3_sp_3, b4_sp_1,
                b4_sp_2, b4_sp_3, b5_sp_1, b5_sp_2, b5_sp_3, b6_sp, b7_sp, b8_sp)

sp_res$category[sp_res$category == "Gregarious"] = "Gregarious"
sp_res$category[sp_res$category == "Bearer"] = "Egg bearer"
sp_res$category[sp_res$category == "Pelagic"] = "Pelagic life"
sp_res$category[sp_res$category == "Benthic"] = "Benthic life"
sp_res$category[sp_res$category == "Demersal"] = "Demersal life"
sp_res$category[sp_res$category == "Both"] = "Gregarious & solitary"
sp_res$category[sp_res$category == "Pelagic Eggs"] = "Pelagic eggs"
sp_res$category[sp_res$category == "Demersal Eggs"] = "Demersal eggs"

sp_res$param_f = factor(sp_res$param, 
                        levels=c('Intercept',
                                 'Body size',
                                 'Trophic level',
                                 'Behavior',
                                 'Vertical position',
                                 'Eggs vertical position', 
                                 "Climate Vulnerability", 
                                 "Commonness", "Dispersal"))

sp_res = sp_res |> 
  filter(param != "Intercept") |> 
  mutate(signif = ifelse(ci_90_low > 0, "Positive", 
                         ifelse(ci_90_high < 0, "Negative", "None"))) |> 
  rename(Coefficient = "value") |> 
  mutate(param_category = ifelse(param_f %in% c("Behavior", 
                                                "Vertical position", 
                                                "Eggs vertical position"),
                                 category, 
                                 as.character(param_f))) |> 
  group_by(param_category) |> 
  mutate(median_abs = abs(median(Coefficient))) |> 
  mutate(median = median(Coefficient)) |> 
  ungroup()

max_median = max(sp_res$median_abs, na.rm = TRUE)

# sp_res <- sp_res %>%
#   mutate(alpha_value = scales::rescale(median_abs, to = c(0, 1))) # Adjust range as needed

# palette = c("#003049", "#f2efea", "#d62828")

sp_res$param_category <- forcats::fct_reorder(sp_res$param_category, sp_res$Coefficient, .fun = median)

sp_fact_plots = ggplot(sp_res) +
  ggridges::geom_density_ridges(aes(x = Coefficient,
                                    y = param_category,
                                    fill = median,
                                    alpha = alpha_value),
                                scale = 2,
                                # bandwidth = 0.05,
                                show.legend = F
  ) +
  scale_y_discrete(limits = rev) + 
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
  geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
  # scale_fill_manual(values = palette) +
  scale_alpha_continuous(range = c(0, 1)) + # Ensure alpha is mapped correctly
  # scale_fill_gradientn(colors = c("#008080", "#70a494", "#b4c8a8", "#f6edbd", "#edbb8a", "#de8a5a", "#ca562c")) +
  scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024")) +
  theme(axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        # panel.grid.major = element_line(color = "grey"),
        panel.background = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = 20),
        axis.title.x = element_text(size = 16, hjust = 0.45, vjust = -0.5)) +
  xlim(-1.45, 1.8) +
  labs(x = "")

ggsave(sp_fact_plots, 
       filename = here::here("Outputs", 
                             "03_plots", 
                             "sp_fact_plots.jpg"), 
       height = 10, 
       width = 10)

factor_distrib = cowplot::plot_grid(sp_fact_plots, site_fact_plot)


#      6. (R)  Composite Plot ----

coef_density <- ggpubr::ggarrange(p_sp, p_site, nrow = 1, ncol = 2, align = "hv")

#      7. (R)  Saving Outputs ----

ggsave(p_sp, filename = "Outputs/03_plots/coef_density_sp.tiff", device = "tiff", units = "cm", width = 12, height = 9)
ggsave(p_site, filename = "Outputs/03_plots/coef_density_site.tiff", device = "tiff", units = "cm", width = 12, height = 9)
ggsave(coef_density, filename = "Outputs/03_plots/coef_density_sp_site.tiff", device = "tiff", units = "cm", width = 30, height = 17)

# Avengers, assemble

# Pour sp_res
sp_res <- sp_res %>%
  mutate(alpha_value = scales::rescale(median_abs, to = c(0.4, 1)))

# Séparer sp_res en deux groupes
sp_res_quanti <- sp_res |> 
  filter(param_f %in% c("Body size", "Trophic level", 
                        "Climate Vulnerability", "Commonness", "Dispersal"))

sp_res_categ <- sp_res |> 
  filter(param_f %in% c("Behavior", "Vertical position", "Eggs vertical position"))

lim = range(sp_res_quanti$median, na.rm = TRUE)

# Plot espèces quantitatifs
sp_fact_plot_quanti = ggplot(sp_res_quanti) +
  ggridges::geom_density_ridges(aes(x = Coefficient,
                                    y = param_category,
                                    fill = median,
                                    alpha = alpha_value),
                                scale = 2,
                                show.legend = F) +
  scale_y_discrete(limits = rev) + 
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
  geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
  scale_alpha_continuous(range = c(0, 1)) +
  scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024"),
                       values = scales::rescale(c(lim[1], -0.1, 0, 0.1, lim[2]))) +
  theme(axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = 20),
        axis.title.x = element_text(size = 16, hjust = 0.45, vjust = -0.5)) +
  coord_cartesian(xlim = c(-2, 1.5)) +  # ← remplace xlim()
  labs(x = "")

library(ggh4x)

# Pour sp_res
sp_res <- sp_res %>%
  mutate(alpha_value = scales::rescale(median_abs, to = c(0.4, 1)))

# Créer un axe y hiérarchique avec interaction()
sp_res_categ <- sp_res_categ |> 
  mutate(axis_y = interaction(param_category, param_f, sep = ":"))

# L'ordre des niveaux
sp_res_categ$axis_y <- forcats::fct_reorder(sp_res_categ$axis_y, 
                                            sp_res_categ$Coefficient, 
                                            .fun = median)

lim = range(sp_res_categ$median)

sp_fact_plot_categ = ggplot(sp_res_categ) +
    ggridges::geom_density_ridges(aes(x = Coefficient,
                                      y = param_category,
                                      fill = median,
                                      alpha = alpha_value),
                                  scale = 2,
                                  show.legend = F) +
    scale_y_discrete(limits = rev) + 
    geom_vline(xintercept = 0, linetype = 2) +
    geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
    geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
    scale_alpha_continuous(range = c(0, 1)) +
    scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024"),
                       values = scales::rescale(c(lim[1], -0.1, 0, 0.1, lim[2]))) +
    facet_wrap(~ param_f, ncol = 1, scales = "free_y") +  # un subplot par trait
    theme(axis.title.y = element_blank(),
          panel.grid.minor = element_blank(),
          panel.background = element_blank(),
          axis.ticks = element_blank(),
          axis.text = element_text(size = 20),
          strip.text = element_text(size = 14, face = "bold"),  # titre des facettes
          strip.background = element_blank(),
          axis.title.x = element_text(size = 16, hjust = 0.45, vjust = -0.5)) +
  coord_cartesian(xlim = c(-1.5, 1.5)) +  # ← remplace xlim()
  labs(x = "")

sp_column = cowplot::plot_grid(
  sp_fact_plot_quanti,
  sp_fact_plot_categ,
  ncol = 1,
  align = "v",
  rel_heights = c(0.5, 1)  # categ plus haut car facettes
)

aligned <- cowplot::align_plots(
  sp_fact_plot_quanti,
  sp_fact_plot_categ,
  align = "v",
  axis = "lr"  # aligne les bords gauche ET droit
)

sp_column <- cowplot::plot_grid(
  aligned[[1]],
  aligned[[2]],
  ncol = 1,
  rel_heights = c(0.5, 1)
)

lim = range(sp_res_quanti$median, na.rm = TRUE)

sp_fact_plot_quanti = ggplot(sp_res_quanti) +
  ggridges::geom_density_ridges(aes(x = Coefficient,
                                    y = param_category,
                                    fill = median,
                                    alpha = alpha_value),
                                scale = 2,
                                show.legend = F) +
  scale_y_discrete(limits = rev) + 
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
  geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
  scale_alpha_continuous(range = c(0, 1)) +
  scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024"),
                       values = scales::rescale(c(lim[1], -0.1, 0, 0.1, lim[2]))) +
  theme(axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        axis.ticks = element_blank(),
        axis.text = element_text(size = 20),
        axis.title.x = element_text(size = 16, hjust = 0.45, vjust = -0.5)) +
  coord_cartesian(xlim = c(-1.2, 1.5)) +
  labs(x = "")

lim = range(sp_res_categ$median)
label_df <- sp_res_categ %>%
  distinct(param_f)  

sp_fact_plot_categ = ggplot(sp_res_categ) +
  ggridges::geom_density_ridges(aes(x = Coefficient,
                                    y = param_category,
                                    fill = median,
                                    alpha = alpha_value),
                                scale = 2,
                                show.legend = F) +
  scale_y_discrete(limits = rev) + 
  geom_vline(xintercept = 0, linetype = 2) +
  geom_vline(xintercept = -1, linetype = 1, alpha = 0.2) +
  geom_vline(xintercept = 1, linetype = 1, alpha = 0.2) +
  scale_alpha_continuous(range = c(0, 1)) +
  scale_fill_gradientn(colors = c("#111e48", "white", "#bc0024"),
                       values = scales::rescale(c(lim[1], -0.1, 0, 0.1, lim[2]))) +
  facet_wrap(~ param_f, ncol = 1, scales = "free_y") +
  theme(axis.title.y = element_blank(),
        panel.grid.minor = element_blank(),
        panel.background = element_blank(),
        panel.spacing = unit(2, "lines"),
        axis.ticks = element_blank(),
        strip.placement = "above",
        axis.text = element_text(size = 20),
        strip.text = element_text(size = 18, face = "bold", vjust = 2.2, hjust = 0.57),
        strip.background = element_blank(),
        axis.title.x = element_text(size = 14, hjust = 0.45, vjust = 0)) +
  coord_cartesian(xlim = c(-1.2, 1.5)) +  # même xlim que quanti !
  labs(x = "")  

# Assemblage avec alignement des axes
aligned <- cowplot::align_plots(
  sp_fact_plot_quanti,
  sp_fact_plot_categ,
  align = "v",
  axis = "lr"
)

sp_column <- cowplot::plot_grid(
  aligned[[1]],
  aligned[[2]],
  ncol = 1,
  rel_heights = c(0.5, 1)
)

factor_distrib = cowplot::plot_grid(sp_column, site_fact_plot_nosamp)

ggsave(factor_distrib, 
       filename = here::here("Outputs", 
                             "03_plots", 
                             "factor_distrib.jpg"),
       width = 20, 
       height = 10)

